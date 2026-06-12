/**
 * @file sgs_2.cpp
 * @brief MPI-parallelized Sequential Gaussian Simulation (SGS) Implementation
 * 
 * This implementation provides a hybrid MPI+OpenMP parallelization strategy:
 * 
 * LEVEL 1 (MPI): Distribution of simulations across machines
 * - Each MPI process receives a subset of the total simulations to compute
 * - Simulations are independent, so no communication is needed during computation
 * - Results are gathered at the end
 * 
 * LEVEL 2 (OpenMP): Parallel precomputation within each simulation
 * - The visit order is determined at the start (random shuffle)
 * - Knowing the visit order, we can precompute kriging matrices in parallel
 * - The key insight: position-dependent operations (neighbor search, matrix build)
 *   can be done ahead of time, while value-dependent operations (estimation) 
 *   must be sequential
 * - We use a lookahead buffer: while sequentially estimating node i, 
 *   we precompute matrices for nodes i+1 to i+lookahead in parallel
 *
 * Available interfaces:
 * - `parallel_sgs_mpi` (point-based): Accepts `krigCenter` as `std::vector<point3d>`
 *   and arrays of sample coordinates and values. Used for point-cloud simulations.
 * - `parallel_sgs_mpi` (mesh-based): Template version that uses `cinolib` mesh
 *   and polygon centroids as kriging centers; supports optional back-normal-score transform.
 * - `parallel_sgs_mpi_simple`: A simplified mesh-based version that returns the
 *   raw simulated values and does not apply the back-transform.
 */

#include "sgs_2.h"
#include "normal_score.h"
#include "hermite_polynomials.h"
#include "../geostats_inline.h"
#include "stats.h"

#ifdef _OPENMP
#include <omp.h>
#endif

#include <iostream>
#include <map>
#include <memory>
#include <cmath>
#include <queue>
#include <atomic>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <algorithm>
#include <fstream>
#include <iomanip>

#ifdef GEOSTATSLIB_USES_MPI
#include <mpi.h>
#endif

#ifdef GEOSTATSLIB_USES_ARMADILLO

//============================================================================
// MPI Utility Functions
//============================================================================

namespace {
    bool mpi_initialized_by_us = false;
}

//============================================================================
// Grid detection and spiral neighbor search helpers
//============================================================================

static inline double relative_err(double a, double b) {
    if (b == 0.0) return (a == 0.0) ? 0.0 : 1.0;
    return std::abs((a - b) / b);
}

bool detect_regular_grid(const std::vector<point3d> &centers, GridIndex &out, double tol) {
    out = GridIndex();
    if (centers.empty()) return false;

    // Collect unique x,y,z
    std::vector<double> xs, ys, zs;
    xs.reserve(centers.size()); ys.reserve(centers.size()); zs.reserve(centers.size());
    for (const auto &p : centers) { xs.push_back(p.get(0)); ys.push_back(p.get(1)); zs.push_back(p.get(2)); }
    std::sort(xs.begin(), xs.end()); xs.erase(std::unique(xs.begin(), xs.end()), xs.end());
    std::sort(ys.begin(), ys.end()); ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
    std::sort(zs.begin(), zs.end()); zs.erase(std::unique(zs.begin(), zs.end()), zs.end());

    // Must have at least one coordinate per axis
    if (xs.empty() || ys.empty() || zs.empty()) return false;

    // Compute expected spacing per axis
    auto compute_spacing_ok = [&](const std::vector<double> &v)->bool{
        if (v.size() <= 1) return true; // single coordinate ok
        double expected = (v.back() - v.front()) / static_cast<double>(v.size() - 1);
        if (expected == 0.0) return false;
        for (size_t i = 1; i < v.size(); ++i) {
            double s = v[i] - v[i-1];
            if (relative_err(s, expected) > tol) return false;
        }
        return true;
    };

    if (!compute_spacing_ok(xs) || !compute_spacing_ok(ys) || !compute_spacing_ok(zs)) return false;

    // Determine grid sizes
    size_t nx = xs.size();
    size_t ny = ys.size();
    size_t nz = zs.size();

    // Build mapping index->node id (flat index) initialized to -1
    size_t total = nx * ny * nz;
    std::vector<int> idx_map(total, -1);
    std::vector<int> node_to_idx(centers.size(), -1);

    // Helper: find nearest index in sorted array
    auto find_idx = [&](const std::vector<double> &arr, double v)->int {
        auto it = std::lower_bound(arr.begin(), arr.end(), v);
        if (it == arr.end()) --it;
        int idx = static_cast<int>(std::distance(arr.begin(), it));
        // adjust if two are closer
        if (idx + 1 < (int)arr.size()) {
            double d0 = std::abs(arr[idx] - v);
            double d1 = std::abs(arr[idx+1] - v);
            if (d1 < d0) ++idx;
        }
        return idx;
    };

    for (size_t nid = 0; nid < centers.size(); ++nid) {
        int ix = find_idx(xs, centers[nid].get(0));
        int iy = find_idx(ys, centers[nid].get(1));
        int iz = find_idx(zs, centers[nid].get(2));
        size_t flat = ix + iy * nx + iz * nx * ny;
        if (idx_map[flat] != -1) {
            // two points map to same grid cell -> invalid
            return false;
        }
        idx_map[flat] = (int)nid;
        node_to_idx[nid] = (int)flat;
    }

    out.is_valid = true;
    out.nx = nx; out.ny = ny; out.nz = nz;
    out.xs = std::move(xs); out.ys = std::move(ys); out.zs = std::move(zs);
    out.idx_to_node = std::move(idx_map);
    out.node_to_idx = std::move(node_to_idx);
    return true;
}

std::vector<int> spiral_neighbors(const GridIndex &grid, int center_local_id, uint max_neighbors) {
    std::vector<int> out;
    if (!grid.is_valid) return out;
    if (center_local_id < 0 || (size_t)center_local_id >= grid.node_to_idx.size()) return out;
    int flat = grid.node_to_idx[center_local_id];
    if (flat < 0) return out;
    auto idx_to_triple = [&](int f, int &ix, int &iy, int &iz){
        ix = f % (int)grid.nx;
        iy = (f / (int)grid.nx) % (int)grid.ny;
        iz = f / (int)(grid.nx * grid.ny);
    };

    int ix0, iy0, iz0; idx_to_triple(flat, ix0, iy0, iz0);

    if (max_neighbors == 0) return out;

    // collect neighbors in increasing chebyshev radius, within bounds
    int maxR = std::max({(int)grid.nx, (int)grid.ny, (int)grid.nz});
    for (int r = 0; r < maxR && out.size() < max_neighbors; ++r) {
        for (int dz = -r; dz <= r && out.size() < max_neighbors; ++dz) {
            for (int dy = -r; dy <= r && out.size() < max_neighbors; ++dy) {
                for (int dx = -r; dx <= r && out.size() < max_neighbors; ++dx) {
                    if (std::max(std::abs(dx), std::max(std::abs(dy), std::abs(dz))) != r) continue;
                    int ix = ix0 + dx, iy = iy0 + dy, iz = iz0 + dz;
                    if (ix < 0 || ix >= (int)grid.nx || iy < 0 || iy >= (int)grid.ny || iz < 0 || iz >= (int)grid.nz) continue;
                    int f = ix + iy * (int)grid.nx + iz * (int)(grid.nx * grid.ny);
                    int nid = grid.idx_to_node[f];
                    if (nid >= 0 && nid != center_local_id) out.push_back(nid);
                }
            }
        }
    }
    return out;
}

#if 0
// NOTE: Documentation block above the function, kept as comment for clarity.
// sgs_mpi_init
// - If MPI is enabled (compile-time), this will call MPI_Init if MPI
//   is not yet initialized. If this function starts MPI, it will also mark
//   `mpi_initialized_by_us = true` so `sgs_mpi_finalize()` can safely call
//   MPI_Finalize() later.
// - Returns the process rank (or 0 if MPI is not enabled).
// - The function does not throw exceptions and returns a simple `int` rank.
// - Precondition: argc/argv pointers may be NULL in some usage patterns; most
//   MPI implementations accept NULL but the caller should pass real arguments
//   when available.
// - Thread-safety: This function is not thread safe; call it once during
//   application initialization, ideally from the main thread.
#endif
GEOSTATS_INLINE
int sgs_mpi_init(int *argc, char ***argv) {
#ifdef GEOSTATSLIB_USES_MPI
    int initialized;
    MPI_Initialized(&initialized);
    if (!initialized) {
        MPI_Init(argc, argv);
        mpi_initialized_by_us = true;
    }
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    return rank;
#else
    return 0;
#endif
}

#if 0
// sgs_mpi_finalize
// - Finalize MPI only if we initialized it via `sgs_mpi_init`.
// - Safety: avoids calling MPI_Finalize when an external application
//   manages MPI lifecycle.
// - Thread-safety: Should be called by the same thread that invoked `sgs_mpi_init`.
#endif
GEOSTATS_INLINE
void sgs_mpi_finalize() {
#ifdef GEOSTATSLIB_USES_MPI
    if (mpi_initialized_by_us) {
        MPI_Finalize();
    }
#endif
}

/*
 * sgs_mpi_rank
 * - Returns MPI rank for the calling process.
 * - If MPI is not available, returns 0.
 */
GEOSTATS_INLINE
int sgs_mpi_rank() {
#ifdef GEOSTATSLIB_USES_MPI
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    return rank;
#else
    return 0;
#endif
}

/*
 * sgs_mpi_size
 * - Returns the number of processes in MPI_COMM_WORLD.
 * - If MPI is not available, returns 1.
 */
GEOSTATS_INLINE
int sgs_mpi_size() {
#ifdef GEOSTATSLIB_USES_MPI
    int size;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    return size;
#else
    return 1;
#endif
}

/*
 * sgs_mpi_gather_results
 *
 * Purpose:
 *   Collect local simulations (vector of simulations, each a vector of `point3d`) from
 *   all MPI processes to the `root` ranking process. To keep the MPI data
 *   contiguous, the function serializes each `point3d` as {x,y,z,value[0]} and
 *   uses MPI_Gatherv to handle variable number of simulations per process.
 *
 * Inputs:
 *   - local_results: vector of simulations computed by the current process
 *   - root: root MPI rank to receive data (default 0)
 *
 * Outputs:
 *   - all_results: filled at `root` with all collected simulations in order of
 *                  process ranks and local simulation order.
 *
 * Preconditions:
 *   - Each simulation in `local_results` must have same number of nodes.
 *   - point3d values are serialized as 4 doubles per point.
 */
GEOSTATS_INLINE
void sgs_mpi_gather_results(
    const std::vector<std::vector<point3d>> &local_results,
    std::vector<std::vector<point3d>> &all_results,
    int root)
{
#ifdef GEOSTATSLIB_USES_MPI
    int rank = sgs_mpi_rank();
    int size = sgs_mpi_size();
    
    // Gather number of simulations from each process
    int local_count = static_cast<int>(local_results.size());
    std::vector<int> all_counts(size);
    MPI_Gather(&local_count, 1, MPI_INT, all_counts.data(), 1, MPI_INT, root, MPI_COMM_WORLD);
    
    if (local_results.empty()) {
        if (rank == root) {
            // Calculate total and allocate
            int total = 0;
            for (int c : all_counts) total += c;
            all_results.resize(total);
        }
        return;
    }
    
    // Get number of nodes per simulation
    int n_nodes = static_cast<int>(local_results[0].size());
    
    // Pack local results into a flat array.
    // The chosen serialization is double-precision and the layout for each
    // point is: [x,y,z,value]. This simplifies communication and avoids
    // sending complex objects through MPI.
    // Each point3d has 3 coords + values, we serialize x, y, z, value[0]
    int values_per_point = 4;
    int local_data_size = local_count * n_nodes * values_per_point;
    std::vector<double> local_flat(local_data_size);
    
    int idx = 0;
    for (const auto &sim : local_results) {
        for (const auto &pt : sim) {
            local_flat[idx++] = pt.get(0);
            local_flat[idx++] = pt.get(1);
            local_flat[idx++] = pt.get(2);
            local_flat[idx++] = pt.get_value(0);
        }
    }
    
    // Calculate displacements and receive counts for MPI_Gatherv. Note that
    // these counts are expressed in number of doubles (not number of points).
    std::vector<int> recv_counts(size);
    std::vector<int> displs(size);
    int total_recv = 0;
    
    if (rank == root) {
        for (int i = 0; i < size; ++i) {
            recv_counts[i] = all_counts[i] * n_nodes * values_per_point;
            displs[i] = total_recv;
            total_recv += recv_counts[i];
        }
    }
    
    // Gather all data
    std::vector<double> all_flat;
    if (rank == root) {
        all_flat.resize(total_recv);
    }
    
    MPI_Gatherv(local_flat.data(), local_data_size, MPI_DOUBLE,
                all_flat.data(), recv_counts.data(), displs.data(), MPI_DOUBLE,
                root, MPI_COMM_WORLD);
    
    // Unpack the flattened buffer back into `point3d` objects at the root
    // process. We read `values_per_point` doubles per point and reconstruct
    // the geometry and stored value.
    if (rank == root) {
        int total_sims = 0;
        for (int c : all_counts) total_sims += c;
        all_results.resize(total_sims);
        
        idx = 0;
        for (int s = 0; s < total_sims; ++s) {
            all_results[s].resize(n_nodes);
            for (int n = 0; n < n_nodes; ++n) {
                all_results[s][n] = point3d({all_flat[idx], all_flat[idx+1], all_flat[idx+2]},
                                            {all_flat[idx+3]});
                idx += 4;
            }
        }
    }
#else
    // Without MPI, just copy
    all_results = local_results;
#endif
}

//============================================================================
// Kriging Precomputation
//============================================================================

/*
 * KrigingPrecomputeManager
 * -----------------------
 * Small producer-consumer manager used to buffer precomputed kriging results
 * prior to sequential estimation.
 *
 * API:
 * - push(item): push a KrigingPrecomputed (move) into the queue. Blocks if
 *   queue is full.
 * - pop(item): pop an item into `item`. Returns false when the manager is
 *   done and the queue is empty.
 * - set_done(): mark the manager as finished (wake up any waiting threads).
 * - is_done(): returns true if `set_done()` was called and the queue is empty.
 * - get_max_queue_size(): returns the queue capacity used for flow control.
 *
 * Notes:
 * - The manager is thread-safe. `push` and `pop` are meant to be used by
 *   different threads (producer/consumer).
 * - The class is intentionally minimal; calls block (via condition_variable)
 *   to limit memory usage and provide backpressure.
 */
/*
 * precompute_kriging_node
 * -----------------------
 * Compute all geometry-dependent kriging quantities for a single node.
 *
 * Inputs:
 * - center_OK: the point at which we compute the kriging system
 * - inputData: vector of conditioning points (may be empty)
 * - alreadySim: map of indices -> point3d for points already simulated (used as neighbors)
 * - input_tree: KD-tree built on `inputData` for fast neighbor queries
 * - sim_tree: KD-tree built on already simulated points (may be empty)
 * - covar: covariance model used to compute C and D
 * - n_input_data / n_simulated_data: numbers of neighbors to use
 * - search_scale / search_by_octant: control search volume / method
 * - distance_cutoff: radius under which an observed sample is considered "inside" the cell
 * - rotmat: anisotropy rotation matrix
 *
 * Output:
 * - A KrigingPrecomputed populated with neighbors, solved weights (if possible),
 *   and kriging variance. Field `is_computed` signals completion.
 *
 * Thread-safety and side effects:
 * - This function does NOT modify `input_tree` or `sim_tree`.
 * - It reads `alreadySim` but does not mutate it. The caller must ensure that
 *   there are no concurrent writers to the `alreadySim` container or to the
 *   KD-trees when calling in parallel.
 */
GEOSTATS_INLINE
KrigingPrecomputed precompute_kriging_node(
    const point3d &center_OK,
    uint center_local_id,
    const std::vector<point3d> &inputData,
    const std::map<uint, point3d> &alreadySim,
    tree3d &input_tree,
    tree3d &sim_tree,
    covariance &covar,
    uint n_input_data,
    uint n_simulated_data,
    double search_scale,
    bool search_by_octant,
    double distance_cutoff,
    const std::vector<std::vector<double>> &rotmat,
    const GridIndex *grid)
    // Note: last argument for compatibility in header (grid parameter is declared
    // but defaulted there). To avoid changing too many call sites we keep nullptr
    // as default here and overload usage in callers.
{
    KrigingPrecomputed result;
    result.data_inside_cell = false;
    result.is_singular = false;
    result.data_mean = 0.0;
    result.OK_var = 1.0;
    
    std::vector<point3d> near;
    std::vector<double> dists;
    
    // Search for nearby input data points
    if (inputData.size() > 0) {
#ifdef GEOSTATLIB_USES_FLANN
        if (search_by_octant)
            near = get_nearest_by_octanct(input_tree, center_OK, covar.v.get_maxrange(), 
                                          covar.v, n_input_data, n_input_data * 8, search_scale);
        else
            near = input_tree.range_search(center_OK, search_scale * covar.v.get_maxrange(), 
                                           dists, 8 * n_input_data);
#else
        near = get_nearest_by_octanct(input_tree, center_OK,
                                      search_scale * covar.v.get_maxrange(), covar.v, n_input_data / 4);
#endif
    }
    
    // Check if data is inside this cell
    int ndata_inside = 0;
    double data_sum = 0.0;
    for (size_t i = 0; i < near.size(); i++) {
        if (dist(center_OK, near[i]) < distance_cutoff) {
            data_sum += near[i].get_value(0);
            result.data_inside_cell = true;
            ndata_inside++;
        }
    }
    
    if (ndata_inside > 0) {
        result.data_mean = data_sum / ndata_inside;
        result.OK_var = 0.0;
        result.is_computed = true;
        return result;
    }
    
    // Add already simulated points to neighbors
    if (alreadySim.size() <= n_simulated_data) {
        for (const auto &p : alreadySim) {
            if (!isDistanceVectorGreaterThanAxis(
                    search_scale * covar.v.get_maxrange(), 
                    search_scale * covar.v.get_minrange(),
                    search_scale * covar.v.get_zrange(), 
                    rotmat,
                    p.second.get(0), p.second.get(1), p.second.get(2),
                    center_OK.get(0), center_OK.get(1), center_OK.get(2))) {
                near.push_back(p.second);
            }
        }
    } else {
        std::vector<point3d> n;
        // If we have a grid structure and we can use it, query neighbors via spiral
        if (grid && grid->is_valid) {
            std::vector<int> cand = spiral_neighbors(*grid, (int)center_local_id, n_simulated_data);
            for (int nid : cand) {
                auto it = alreadySim.find(nid);
                if (it != alreadySim.end()) {
                    const point3d &p = it->second;
                    if (!isDistanceVectorGreaterThanAxis(
                            search_scale * covar.v.get_maxrange(), 
                            search_scale * covar.v.get_minrange(),
                            search_scale * covar.v.get_zrange(), 
                            rotmat,
                            p.get(0), p.get(1), p.get(2),
                            center_OK.get(0), center_OK.get(1), center_OK.get(2))) {
                        near.push_back(p);
                    }
                }
            }
        } else {
            if (search_by_octant) {
                n = get_nearest_by_octanct(sim_tree, center_OK, search_scale * covar.v.get_maxrange(), covar.v, (int)n_simulated_data);
            } else {
                n = sim_tree.range_search(center_OK, search_scale * covar.v.get_maxrange());
            }
            
            for (const point3d &p : n) {
                if (!isDistanceVectorGreaterThanAxis(
                        search_scale * covar.v.get_maxrange(), 
                        search_scale * covar.v.get_minrange(),
                        search_scale * covar.v.get_zrange(), 
                        rotmat,
                        p.get(0), p.get(1), p.get(2),
                        center_OK.get(0), center_OK.get(1), center_OK.get(2))) {
                    near.push_back(p);
                }
            }
        }
    }
    
    result.neighbors = near;
    
    // Handle case with too few neighbors
    if (alreadySim.size() + near.size() <= 2) {
        result.OK_var = 1.0;
        result.is_singular = false;
        result.is_computed = true;
        return result;
    }
    
    // Build and solve kriging system
    if (near.size() > 2) {
        // Remove near-duplicate points that would make C singular
        // Only remove near-identical duplicates (avoid throwing away valid close neighbors)
        remove_near_duplicates(near, 1e-10 * covar.v.get_maxrange());
    }
    if (near.size() > 2) {
        // Enough neighbors for kriging; build covariance matrix C between neighbors
        result.C = build_C(near, covar);
        double cond_num = arma::cond(result.C);
        
        if (cond_num < 1e12) {
            // Matrix is well-conditioned; proceed with direct solve
            result.D = build_D(near, center_OK, covar);
            
            {
                vec tmp;
                if (!safe_solve(tmp, result.C, result.D)) {
                    std::cerr << "ERROR solving kriging system" << std::endl;
                    result.is_singular = true;
                } else {
                    result.weights = tmp;
                    result.OK_var = OK_variance(result.weights, result.D, covar.v.sill + covar.v.nugget);
                    result.is_singular = false;
                }
            }
        } else {
            // Low determinant: matrix could be singular or ill-conditioned.
            // Try to detect singular systems using rank and to solve with
            // a refined solver if necessary.
            result.D = build_D(near, center_OK, covar);
            mat joined_CD = arma::join_rows(result.C, result.D);
            
            if (arma::rank(result.C) != arma::rank(joined_CD)) {
                result.is_singular = true;
                std::cerr << "SINGULAR kriging system" << std::endl;
            } else {
                {
                    vec tmp;
                    if (!safe_solve(tmp, result.C, result.D)) {
                        std::cerr << "Could not solve linear system" << std::endl;
                        result.is_singular = true;
                    } else {
                        result.weights = tmp;
                        result.OK_var = OK_variance(result.weights, result.D, covar.v.sill + covar.v.nugget);
                        result.is_singular = false;
                    }
                }
            }
        }
    } else {
        result.OK_var = 1.0;
    }
    
    if (result.OK_var < 0) {
        result.OK_var = 1.0;
    }
    
    result.is_computed = true;
    return result;
}

//============================================================================
// Single SGS with Parallel Kriging Precomputation
//============================================================================

/**
 * @brief Structure to manage asynchronous kriging precomputation
 * 
 * This class implements a producer-consumer pattern where:
 * - A background thread (producer) precomputes kriging matrices ahead
 * - The main thread (consumer) uses the results for sequential estimation
 */
class KrigingPrecomputeManager {
private:
    std::queue<KrigingPrecomputed> ready_queue;
    std::mutex queue_mutex;
    std::condition_variable cv_ready;
    std::condition_variable cv_space;
    
    std::atomic<bool> done{false};
    std::atomic<uint> next_to_compute{0};
    
    const uint max_queue_size;
    const uint n_centers;
    
public:
    KrigingPrecomputeManager(uint max_size, uint total_nodes)
        : max_queue_size(max_size), n_centers(total_nodes) {}
    
    void push(KrigingPrecomputed &&item) {
        // Push a precomputed kriging item into the queue; blocks when the
        // queue reaches `max_queue_size`. Use move semantics to avoid copying
        // large matrices.
        std::unique_lock<std::mutex> lock(queue_mutex);
        cv_space.wait(lock, [this]{ return ready_queue.size() < max_queue_size || done; });
        if (!done) {
            ready_queue.push(std::move(item));
            cv_ready.notify_one();
        }
    }
    
    bool pop(KrigingPrecomputed &item) {
        // Pop a precomputed item; this will block until an item is available
        // or `done` is set. Returns false if the queue is empty and `done` is true.
        std::unique_lock<std::mutex> lock(queue_mutex);
        cv_ready.wait(lock, [this]{ return !ready_queue.empty() || done; });
        if (ready_queue.empty()) return false;
        item = std::move(ready_queue.front());
        ready_queue.pop();
        cv_space.notify_one();
        return true;
    }
    
    void set_done() {
        done = true;
        cv_ready.notify_all();
        cv_space.notify_all();
    }
    
    bool is_done() const { return done && ready_queue.empty(); }
    uint get_max_queue_size() const { return max_queue_size; }
};

/**
 * @brief Worker function for parallel kriging computation with lookahead
 * 
 * This function computes kriging matrices for multiple future nodes in parallel.
 * The key insight is that while the VALUES depend on previously simulated points,
 * the STRUCTURE of the kriging system (which neighbors to use, matrix structure)
 * depends only on POSITIONS, which are known in advance.
 * 
 * For each future node, we:
 * 1. Determine neighbors based on current state (input data + simulated so far)
 * 2. Build C matrix (depends only on neighbor positions)
 * 3. Build D vector (depends only on positions)
 * 4. Compute weights C^-1 * D
 * 5. Store neighbor indices so we can update values later
 */
/*
 * compute_kriging_batch
 * - Compute precomputation for nodes [start_idx, end_idx) of the visit order.
 * - The results are written into `precomputed` at the corresponding indices.
 * - This function is intended to be called inside an OpenMP parallel region.
 *
 * Important notes:
 * - `alreadySim` must be consistent with the simulated state at the time
 *   precomputation is performed. If `alreadySim` changes concurrently, the
 *   caller must ensure proper synchronization.
 */
void compute_kriging_batch(
    std::vector<KrigingPrecomputed> &precomputed,
    const std::vector<point3d> &krigCenter,
    const std::vector<uint32_t> &centerIndex,
    const std::vector<point3d> &inputData,
    const std::map<uint, point3d> &alreadySim,
    tree3d &input_tree,
    tree3d &sim_tree,
    covariance &covar,
    uint n_input_data,
    uint n_simulated_data,
    double search_scale,
    bool search_by_octant,
    double distance_cutoff,
    const std::vector<std::vector<double>> &rotmat,
    uint start_idx,
    uint end_idx,
    uint n_centers,
    const GridIndex *grid = nullptr)
{
    uint local_end = std::min(end_idx, n_centers);
    // precondition: precomputed.size() >= end_idx
    #pragma omp parallel for schedule(dynamic)
    for (uint i = start_idx; i < local_end; ++i) {
        uint local_id = centerIndex[i];
        const point3d &center = krigCenter[local_id];
        
        precomputed[i] = precompute_kriging_node(
            center, local_id, inputData, alreadySim,
            input_tree, sim_tree, covar,
            n_input_data, n_simulated_data,
            search_scale, search_by_octant,
            distance_cutoff, rotmat, grid
        );
        precomputed[i].local_id = local_id;
        precomputed[i].node_index = i;
    }
}

/**
 * @brief Producer thread function for async kriging computation
 * 
 * Runs in background, computing kriging matrices ahead of the main estimation loop.
 */
/*
 * kriging_producer_thread
 * - Runs as a background thread to produce KrigingPrecomputed items ahead
 *   of the main estimation loop.
 * - The producer will attempt to compute precomputations in batches of
 *   `batch_size` nodes; if OpenMP is enabled, it will use OpenMP to parallelize
 *   the precomputation within this thread (multi-threaded CPU usage within
 *   one process).
 *
 * Threading contract and safety:
 * - `alreadySim` is passed by reference and may be read while `sim_tree`
 *   and `input_tree` remain unchanged by other threads. If other threads
 *   modify these structures concurrently, the caller must provide synchronization.
 */
void kriging_producer_thread(
    KrigingPrecomputeManager &manager,
    const std::vector<point3d> &krigCenter,
    const std::vector<uint32_t> &centerIndex,
    const std::vector<point3d> &inputData,
    std::map<uint, point3d> &alreadySim,
    tree3d &input_tree,
    tree3d &sim_tree,
    covariance &covar,
    uint n_input_data,
    uint n_simulated_data,
    double search_scale,
    bool search_by_octant,
    double distance_cutoff,
    const std::vector<std::vector<double>> &rotmat,
    uint n_centers,
    std::atomic<uint> &current_processed,
    const GridIndex *grid = nullptr)
{
#ifdef _OPENMP
    uint batch_size = omp_get_max_threads();
#else
    uint batch_size = 1;
#endif
    
    for (uint start = 0; start < n_centers; start += batch_size) {
        uint end = std::min(start + batch_size, n_centers);
        
        // Wait until the main thread has processed enough nodes
        // We want to stay ahead by lookahead nodes
        while (start > current_processed.load() + manager.get_max_queue_size() && !manager.is_done()) {
            std::this_thread::sleep_for(std::chrono::microseconds(100));
        }
        
        // Compute a batch in parallel
        std::vector<KrigingPrecomputed> batch(end - start);
        
        #pragma omp parallel for schedule(dynamic)
        for (uint i = start; i < end; ++i) {
            uint local_id = centerIndex[i];
            const point3d &center = krigCenter[local_id];
            
            batch[i - start] = precompute_kriging_node(
                center, local_id, inputData, alreadySim,
                input_tree, sim_tree, covar,
                n_input_data, n_simulated_data,
                search_scale, search_by_octant,
                distance_cutoff, rotmat, grid
            );
            batch[i - start].local_id = local_id;
            batch[i - start].node_index = i;
        }
        
        // Push to queue
        for (auto &item : batch) {
            manager.push(std::move(item));
        }
    }
    
    manager.set_done();
}

/**
 * @brief Optimized single SGS realization with parallel kriging computation
 * 
 * STRATEGIA DI PARALLELIZZAZIONE:
 * 
 * In una SGS tradizionale, per ogni nodo:
 * 1. Trova i vicini (input + già simulati)
 * 2. Costruisci matrice C (covarianza vicini-vicini)
 * 3. Costruisci vettore D (covarianza vicini-punto)
 * 4. Risolvi sistema C * w = D per trovare i pesi
 * 5. Calcola media = sum(w_i * z_i) dove z_i sono i valori dei vicini
 * 6. Calcola varianza
 * 7. Simula valore dalla distribuzione N(media, varianza)
 * 
 * OSSERVAZIONE CHIAVE:
 * - Passi 1-4 dipendono solo dalle POSIZIONI (e quali nodi sono già stati simulati)
 * - Passo 5 richiede i VALORI dei vicini
 * - Passo 7 deve essere sequenziale
 * 
 * NUOVA STRATEGIA (Lookahead con aggiornamento valori):
 * 1. Determina l'ordine di visita casuale
 * 2. Per un batch di nodi futuri, in parallelo:
 *    - Trova i vicini (considerando quali nodi SARANNO stati simulati)
 *    - Calcola C, D, pesi w
 *    - Memorizza gli INDICI dei vicini
 * 3. Sequenzialmente:
 *    - Per ogni nodo, usa i pesi precalcolati
 *    - Leggi i valori ATTUALI dei vicini (alcuni simulati nel frattempo)
 *    - Calcola media e simula valore
 * 
 * Questo funziona perché i pesi NON dipendono dai valori, solo dalla geometria!
 */
/*
 * singlesGs_parallel
 * ------------------
 * Perform a single sequential Gaussian simulation (SGS) realization with
 * optional lookahead precomputation for improved performance.
 *
 * PARALLELIZATION STRATEGY (Lookahead + Precomputation):
 * 
 * The key insight is that kriging weights depend ONLY on geometry (positions),
 * not on the actual values. Therefore:
 * 
 * 1. A producer thread precomputes kriging matrices (C, D, weights) for future
 *    nodes in the visit order, working ahead of the main estimation loop.
 * 
 * 2. The consumer (main thread) sequentially:
 *    - Retrieves precomputed results from the queue
 *    - Updates the kriging mean using CURRENT neighbor values
 *    - Draws from the conditional distribution
 *    - Updates the simulated values map
 * 
 * This allows the expensive matrix operations to be parallelized (OpenMP within
 * the producer batch) while maintaining the sequential nature of value estimation.
 *
 * IMPORTANT: The precomputed weights are valid because they depend only on
 * neighbor positions. The mean calculation uses the precomputed weights but
 * reads the current values from the simulated points vector.
 *
 * Inputs:
 * - krigCenter: vector of simulation nodes (modified in-place to store simulation values)
 * - inputData: conditioning data (point3d with values)
 * - covar: covariance model
 * - run_id: identifier of this realization (affects random seed)
 * - n_input_data: number of conditioning data neighbors to consider
 * - n_simulated_data: number of simulated neighbors to include
 * - search_scale: search radius multiplier
 * - search_by_octant: use octant search or not
 * - distance_cutoff: threshold to check if a conditioning point falls inside the cell
 * - seed: base seed (use a distinct seed per simulation)
 * - lookahead: number of nodes to precompute ahead (enables parallel precomputation)
 *
 * Output:
 * - krigCenter: all points updated with simulated values (value[0])
 * - The function also writes per-node statistics into an output file
 *   named `output_mpi_<run_id>.dat`.
 *
 * Concurrency notes:
 * - When lookahead > 0, a producer thread precomputes kriging in the background.
 * - The producer uses alreadySim snapshot at precomputation time.
 * - The consumer re-reads neighbor values to account for updates.
 */
GEOSTATS_INLINE
void singlesGs_parallel(
    std::vector<point3d> &krigCenter,
    std::vector<point3d> inputData,
    covariance covar,
    uint run_id,
    uint n_input_data,
    uint n_simulated_data,
    double search_scale,
    bool search_by_octant,
    const double distance_cutoff,
    const uint seed,
    const uint lookahead,
    const GridIndex *grid)
{
    const uint n_centers = krigCenter.size();
    
    if (n_centers == 0) {
        std::cerr << "Error: No centers to simulate" << std::endl;
        return;
    }
    
    // Create visit order (shuffle indices)
    std::vector<uint32_t> centerIndex(n_centers);
    for (uint32_t i = 0; i < n_centers; i++) {
        centerIndex[i] = i;
    }
    
    unsigned local_seed = seed + run_id;
    std::mt19937 rng(local_seed);
    std::shuffle(centerIndex.begin(), centerIndex.end(), rng);
    
    // Setup rotation matrix for anisotropic search
    auto rotmat = rotationMatrix(covar.v.get_roll(), covar.v.get_pitch(), covar.v.get_azimuth());
    
    // Random number generator for value simulation
    std::default_random_engine gen(local_seed);
    std::normal_distribution<double> distribution(0, 1);
    
    // Build KD-tree for input data (only if we have data)
    std::unique_ptr<tree3d> input_tree_ptr;
    if (inputData.size() > 0) {
        input_tree_ptr = std::make_unique<tree3d>(inputData.begin(), inputData.end());
    }

    // If a precomputed grid is passed, use it for optimized neighbor search.
    bool use_grid_search = (grid && grid->is_valid);
    
    // Track already simulated points - we'll build incrementally
    // In sequential mode: single-threaded access
    // In batch mode: read-only during parallel precomputation, write during sequential estimation
    std::vector<point3d> simulated_points;
    simulated_points.reserve(n_centers);
    
    // Statistics
    std::vector<double> values(n_centers);
    double mean_sum = 0.0;
    int count = 0;
    
    // Output file
    std::ofstream outdata;
    outdata.open("output_mpi_" + std::to_string(run_id) + ".dat");
    
    // Determine effective lookahead (0 = sequential mode, >0 = parallel precomputation)
    uint effective_lookahead = lookahead;
    
    // NOTE: The batch parallel mode with OpenMP can cause memory issues with
    // some armadillo/BLAS configurations. Use lookahead=0 (sequential mode) for
    // maximum stability. The parallel mode can provide speedups but requires
    // thread-safe BLAS libraries (e.g., OpenBLAS with threading enabled).
    //
    // Sequential mode (lookahead=0) is always stable.
    // Batch parallel mode (lookahead>0) requires thread-safe BLAS.
    
    // =========================================================================
    // MODE 1: Sequential (no lookahead) - simpler and more stable
    // =========================================================================
    if (effective_lookahead == 0) {
        std::cout << "*** Starting SGS run " << run_id << " (sequential mode)" << std::endl;
        
        // Map for quick lookup of simulated nodes by local_id (used if grid search active)
        std::map<uint, point3d> simulated_map;

        for (uint cid = 0; cid < n_centers; ++cid) {
            uint local_id = centerIndex[cid];
            point3d *center_OK = &krigCenter[local_id];
            
            double OK_mean = 0.0;
            double OK_var = 1.0;
            bool data_inside_cell = false;
            bool is_singular = false;
            
            std::vector<point3d> near;
            
            // Search for nearby input data points
            if (input_tree_ptr) {
                try {
                    near = input_tree_ptr->range_search(*center_OK, search_scale * covar.v.get_maxrange());
                } catch (...) {
                    // Continue without neighbors
                }
            }
            
            // Check if input data is inside the cell
            int ndata_inside = 0;
            double data_mean = 0.0;
            for (size_t i = 0; i < near.size(); i++) {
                if (dist(*center_OK, near[i]) < distance_cutoff) {
                    data_mean += near[i].get_value(0);
                    data_inside_cell = true;
                    ndata_inside++;
                }
            }
            
            if (ndata_inside > 0) {
                OK_mean = data_mean / ndata_inside;
                OK_var = 0.0;
                center_OK->set_value(0, OK_mean);
            }
            else {
                // Add simulated neighbors
                if (use_grid_search) {
                    std::vector<int> cand = spiral_neighbors(*grid, (int)local_id, n_simulated_data);
                    for (int nid : cand) {
                        auto it = simulated_map.find((uint)nid);
                        if (it != simulated_map.end()) {
                            const point3d &sp = it->second;
                            double d = dist(*center_OK, sp);
                            if (d < search_scale * covar.v.get_maxrange()) {
                                if (!isDistanceVectorGreaterThanAxis(
                                        search_scale * covar.v.get_maxrange(), 
                                        search_scale * covar.v.get_minrange(),
                                        search_scale * covar.v.get_zrange(), 
                                        rotmat,
                                        sp.get(0), sp.get(1), sp.get(2),
                                        center_OK->get(0), center_OK->get(1), center_OK->get(2))) {
                                    near.push_back(sp);
                                }
                            }
                        }
                    }
                } else {
                    for (const point3d &sp : simulated_points) {
                        double d = dist(*center_OK, sp);
                        if (d < search_scale * covar.v.get_maxrange()) {
                            if (!isDistanceVectorGreaterThanAxis(
                                    search_scale * covar.v.get_maxrange(), 
                                    search_scale * covar.v.get_minrange(),
                                    search_scale * covar.v.get_zrange(), 
                                    rotmat,
                                    sp.get(0), sp.get(1), sp.get(2),
                                    center_OK->get(0), center_OK->get(1), center_OK->get(2))) {
                                near.push_back(sp);
                            }
                        }
                    }
                }
                
                // Limit neighbors
                if (near.size() > (n_input_data + n_simulated_data) * 8) {
                    std::sort(near.begin(), near.end(), [&center_OK](const point3d &a, const point3d &b) {
                        return dist(*center_OK, a) < dist(*center_OK, b);
                    });
                    near.resize((n_input_data + n_simulated_data) * 8);
                }
                
                if (near.size() <= 2) {
                    OK_mean = 0.0;
                    OK_var = 1.0;
                    center_OK->set_value(0, distribution(gen));
                }
                else {
                    try {
                        // Remove near-duplicate points that would make C singular
                        // Only remove near-identical duplicates (avoid throwing away valid close neighbors)
                        remove_near_duplicates(near, 1e-10 * covar.v.get_maxrange());
                        if (near.size() <= 2) {
                            is_singular = true;
                        } else {
                        arma::mat C = build_C(near, covar);
                        double cond_num = arma::cond(C);
                        arma::vec D = build_D(near, *center_OK, covar);
                        arma::vec weights;
                        
                        if (cond_num < 1e12) {
                            if (solve(weights, C, D)) {
                                OK_mean = 0.0;
                                for (size_t j = 0; j < near.size() && j < weights.n_elem - 1; ++j) {
                                    OK_mean += weights(j) * near[j].get_value(0);
                                }
                                OK_var = OK_variance(weights, D, covar.v.sill + covar.v.nugget);
                                if (OK_var < 0) OK_var = 0.01;
                            } else {
                                is_singular = true;
                            }
                        } else {
                            if (solve(weights, C, D, solve_opts::refine)) {
                                OK_mean = 0.0;
                                for (size_t j = 0; j < near.size() && j < weights.n_elem - 1; ++j) {
                                    OK_mean += weights(j) * near[j].get_value(0);
                                }
                                OK_var = OK_variance(weights, D, covar.v.sill + covar.v.nugget);
                                if (OK_var < 0) OK_var = 0.01;
                            } else {
                                is_singular = true;
                            }
                        }
                        } // end else (near.size() > 2 after dedup)
                    } catch (...) {
                        is_singular = true;
                    }
                    
                    if (is_singular) {
                        OK_mean = 0.0;
                        OK_var = 1.0;
                    }
                    
                    if (!std::isnan(OK_mean) && OK_var > 0) {
                        std::normal_distribution<double> cond_dist(OK_mean, std::sqrt(OK_var));
                        center_OK->set_value(0, cond_dist(gen));
                    } else {
                        center_OK->set_value(0, distribution(gen));
                    }
                }
            }
            
            simulated_points.push_back(*center_OK);
            simulated_map[local_id] = *center_OK;
            mean_sum += center_OK->get_value(0);
            values[count] = center_OK->get_value(0);
            count++;
            
            outdata << std::setprecision(8) << std::fixed 
                    << center_OK->get_value(0) << ";" << OK_mean << ";" << OK_var << std::endl;
            
            if (count % 10000 == 0) {
                std::cout << "Simulated nodes: " << count << " / " << n_centers 
                          << " Run: " << run_id << " Mean: " << mean_sum / count << std::endl;
            }
        }
    }
    // =========================================================================
    // MODE 2: Batch parallel precomputation with value update
    // =========================================================================
    // Strategy: For each batch of nodes:
    // 1. PARALLEL: Precompute kriging matrices and solve for weights
    //    (each thread works on independent data)
    // 2. SEQUENTIAL: For each node in batch:
    //    - Re-read neighbor values (some may have been updated within batch)
    //    - Compute mean using precomputed weights
    //    - Draw value from conditional distribution
    //    - Add to simulated points
    //
    // To avoid armadillo thread-safety issues, we use a simplified precomputation
    // structure that stores only std::vector<double> for weights.
    else {
        std::cout << "*** Starting SGS run " << run_id << " (batch parallel mode, batch_size=" 
                  << effective_lookahead << ")" << std::endl;
        
        // Structure for batch precomputation (avoids armadillo in shared data)
        struct BatchResult {
            uint node_index;
            uint local_id;
            std::vector<point3d> neighbors;  // Copy of neighbors used
            std::vector<double> weights;     // Kriging weights (std::vector, not arma::vec)
            double OK_var;
            bool is_singular;
            bool data_inside_cell;
            double data_mean;
            
            BatchResult() : node_index(0), local_id(0), OK_var(1.0),
                           is_singular(false), data_inside_cell(false), data_mean(0.0) {}
        };
        
        for (uint batch_start = 0; batch_start < n_centers; batch_start += effective_lookahead) {
            uint batch_end = std::min(batch_start + effective_lookahead, n_centers);
            uint batch_size = batch_end - batch_start;
            
            // Take snapshot of simulated points at batch start
            std::vector<point3d> sim_snapshot = simulated_points;
            // Build a map of already simulated node id -> point for faster lookup
            std::map<uint, point3d> alreadySimSnapshot;
            for (uint j = 0; j < batch_start; ++j) {
                uint prev_local_id = centerIndex[j];
                alreadySimSnapshot[prev_local_id] = krigCenter[prev_local_id];
            }
            
            // =====================================================================
            // Phase 1: Parallel precomputation of kriging for this batch
            // =====================================================================
            std::vector<BatchResult> batch(batch_size);
            
            #pragma omp parallel for schedule(dynamic)
            for (uint i = 0; i < batch_size; ++i) {
                uint cid = batch_start + i;
                uint local_id = centerIndex[cid];
                const point3d &center = krigCenter[local_id];
                
                BatchResult &result = batch[i];
                result.node_index = cid;
                result.local_id = local_id;
                result.is_singular = false;
                result.data_inside_cell = false;
                result.data_mean = 0.0;
                result.OK_var = 1.0;
                
                // Search for nearby input data
                std::vector<point3d> near;
                if (input_tree_ptr) {
                    try {
                        near = input_tree_ptr->range_search(center, 
                            search_scale * covar.v.get_maxrange());
                    } catch (...) {}
                }
                
                // Check if data inside cell
                int ndata_inside = 0;
                double data_mean_local = 0.0;
                for (const point3d &n : near) {
                    if (dist(center, n) < distance_cutoff) {
                        data_mean_local += n.get_value(0);
                        ndata_inside++;
                    }
                }
                
                if (ndata_inside > 0) {
                    result.data_inside_cell = true;
                    result.data_mean = data_mean_local / ndata_inside;
                    result.OK_var = 0.0;
                    continue;
                }
                
                // Add simulated neighbors from snapshot (thread-safe read)
                if (use_grid_search) {
                    std::vector<int> cand = spiral_neighbors(*grid, (int)local_id, n_simulated_data);
                    for (int nid : cand) {
                        auto it = alreadySimSnapshot.find((uint)nid);
                        if (it != alreadySimSnapshot.end()) {
                            const point3d &sp = it->second;
                            double d = dist(center, sp);
                            if (d < search_scale * covar.v.get_maxrange()) {
                                if (!isDistanceVectorGreaterThanAxis(
                                        search_scale * covar.v.get_maxrange(), 
                                        search_scale * covar.v.get_minrange(),
                                        search_scale * covar.v.get_zrange(), 
                                        rotmat,
                                        sp.get(0), sp.get(1), sp.get(2),
                                        center.get(0), center.get(1), center.get(2))) {
                                    near.push_back(sp);
                                }
                            }
                        }
                    }
                } else {
                    for (const point3d &sp : sim_snapshot) {
                        double d = dist(center, sp);
                        if (d < search_scale * covar.v.get_maxrange()) {
                            if (!isDistanceVectorGreaterThanAxis(
                                    search_scale * covar.v.get_maxrange(), 
                                    search_scale * covar.v.get_minrange(),
                                    search_scale * covar.v.get_zrange(), 
                                    rotmat,
                                    sp.get(0), sp.get(1), sp.get(2),
                                    center.get(0), center.get(1), center.get(2))) {
                                near.push_back(sp);
                            }
                        }
                    }
                }
                
                // Limit neighbors
                if (near.size() > (n_input_data + n_simulated_data) * 8) {
                    std::sort(near.begin(), near.end(), [&center](const point3d &a, const point3d &b) {
                        return dist(center, a) < dist(center, b);
                    });
                    near.resize((n_input_data + n_simulated_data) * 8);
                }
                
                result.neighbors = near;
                
                if (near.size() <= 2) {
                    result.is_singular = true;
                    continue;
                }
                
                // Build and solve kriging system (thread-local armadillo objects)
                try {
                    // Remove near-duplicate points that would make C singular
                    // Only remove near-identical duplicates (avoid throwing away valid close neighbors)
                    remove_near_duplicates(near, 1e-10 * covar.v.get_maxrange());
                    if (near.size() <= 2) {
                        result.is_singular = true;
                    } else {
                    arma::mat C = build_C(near, covar);
                    double cond_num = arma::cond(C);
                    arma::vec D = build_D(near, center, covar);
                    arma::vec w;
                    
                    bool solved = false;
                    if (cond_num < 1e12) {
                        solved = solve(w, C, D);
                    } else {
                        solved = solve(w, C, D, solve_opts::refine);
                    }
                    
                    if (solved) {
                        // Copy weights to std::vector (avoid armadillo in shared struct)
                        result.weights.resize(w.n_elem);
                        for (size_t j = 0; j < w.n_elem; ++j) {
                            result.weights[j] = w(j);
                        }
                        result.OK_var = OK_variance(w, D, covar.v.sill + covar.v.nugget);
                        if (result.OK_var < 0) result.OK_var = 0.01;
                        result.is_singular = false;
                    } else {
                        result.is_singular = true;
                    }
                    } // end else (near.size() > 2 after dedup)
                } catch (...) {
                    result.is_singular = true;
                }
            }
            
            // =====================================================================
            // Phase 2: Sequential estimation using precomputed results
            // =====================================================================
            for (uint i = 0; i < batch_size; ++i) {
                BatchResult &precomp = batch[i];
                uint local_id = precomp.local_id;
                point3d *center_OK = &krigCenter[local_id];
                
                double OK_mean = 0.0;
                double OK_var = precomp.OK_var;
                
                if (precomp.data_inside_cell) {
                    OK_mean = precomp.data_mean;
                    OK_var = 0.0;
                    center_OK->set_value(0, OK_mean);
                }
                else if (precomp.is_singular || precomp.neighbors.size() <= 2) {
                    OK_mean = 0.0;
                    OK_var = 1.0;
                    center_OK->set_value(0, distribution(gen));
                }
                else {
                    // Use precomputed weights with CURRENT neighbor values
                    OK_mean = 0.0;
                    const std::vector<double> &weights = precomp.weights;
                    const std::vector<point3d> &neighbors = precomp.neighbors;
                    
                    for (size_t j = 0; j < neighbors.size() && j < weights.size() - 1; ++j) {
                        const point3d &n = neighbors[j];
                        double value = n.get_value(0);
                        
                        // Check if this neighbor was updated in this batch
                        for (size_t si = batch_start; si < simulated_points.size(); ++si) {
                            const point3d &sim = simulated_points[si];
                            if (std::abs(sim.get(0) - n.get(0)) < 1e-10 &&
                                std::abs(sim.get(1) - n.get(1)) < 1e-10 &&
                                std::abs(sim.get(2) - n.get(2)) < 1e-10) {
                                value = sim.get_value(0);
                                break;
                            }
                        }
                        
                        OK_mean += weights[j] * value;
                    }
                    
                    if (!std::isnan(OK_mean) && OK_var > 0) {
                        std::normal_distribution<double> cond_dist(OK_mean, std::sqrt(OK_var));
                        center_OK->set_value(0, cond_dist(gen));
                    } else {
                        center_OK->set_value(0, distribution(gen));
                    }
                }
                
                simulated_points.push_back(*center_OK);
                
                mean_sum += center_OK->get_value(0);
                values[count] = center_OK->get_value(0);
                count++;
                
                outdata << std::setprecision(8) << std::fixed 
                        << center_OK->get_value(0) << ";" << OK_mean << ";" << OK_var << std::endl;
            }
            
            if (count % 10000 == 0 || batch_end == n_centers) {
                std::cout << "Simulated nodes: " << count << " / " << n_centers 
                          << " Run: " << run_id << " Mean: " << mean_sum / count << std::endl;
            }
        }
    }
    
    outdata.close();
    
    std::cout << "Simulation " << run_id << " complete. Mean: " << mean_sum / count << std::endl;
    summary(values);
}

//============================================================================
// Main MPI-Parallelized SGS Function
//============================================================================

/*
 * parallel_sgs_mpi
 * ----------------
 * Top-level MPI-enabled driver for SGS.
 *
 * Behavior:
 * - Divide `max_iters` simulations across MPI ranks (nearly equal distribution).
 * - Each process receives `my_count` local simulations and runs them locally
 *   by invoking `singlesGs_parallel` for each realization.
 * - Gather results back to root and compute E-type map (mean and variance)
 *   across all simulations.
 *
 * Notes on inputs/outputs and performance:
 * - `krigCenter` is passed by value and copied for each local simulation; the
 *   function is intentionally making local copies so that each simulation can
 *   modify the nodes independently.
 * - If MPI is not present, the function executes in-process and returns the
 *   same `SGSResults_MPI` structure where mpi_rank=0 and mpi_size=1.
 */
GEOSTATS_INLINE
SGSResults_MPI parallel_sgs_mpi(
    std::vector<point3d> krigCenter,
    const std::vector<double> &samples_values,
    const std::vector<double> &samples_x,
    const std::vector<double> &samples_y,
    const std::vector<double> &samples_z,
    Variogram &vario,
    const uint max_iters,
    const uint n_input_data,
    const uint n_simulated_data,
    const double search_scale,
    const bool search_by_octant,
    const uint seed,
    const uint lookahead)
{
    SGSResults_MPI results;
    
#ifdef GEOSTATSLIB_USES_MPI
    results.mpi_rank = sgs_mpi_rank();
    results.mpi_size = sgs_mpi_size();
#else
    results.mpi_rank = 0;
    results.mpi_size = 1;
#endif
    
    std::cout << "Starting MPI-parallelized SGS on rank " << results.mpi_rank 
              << " of " << results.mpi_size << std::endl;
    
    // Clean input data from duplicates
    std::vector<point3d> input_data_cleaned;
    for (uint i = 0; i < samples_values.size(); i++) {
        point3d pt({samples_x[i], samples_y[i], samples_z[i]}, {samples_values[i]});
        
        bool is_duplicate = false;
        for (const point3d &existing : input_data_cleaned) {
            if (dist(pt, existing) < 1e-10) {
                is_duplicate = true;
                break;
            }
        }
        
        if (!is_duplicate) {
            input_data_cleaned.push_back(pt);
        }
    }
    
    // Determine which simulations this process handles (divide N sims across ranks)
    uint sims_per_proc = max_iters / results.mpi_size;
    uint remainder = max_iters % results.mpi_size;
    
    uint my_start, my_count;
    // Slightly uneven distribution if `max_iters` is not divisible by `mpi_size`.
    if (static_cast<uint>(results.mpi_rank) < remainder) {
        my_count = sims_per_proc + 1;
        my_start = results.mpi_rank * my_count;
    } else {
        my_count = sims_per_proc;
        my_start = remainder * (sims_per_proc + 1) + (results.mpi_rank - remainder) * sims_per_proc;
    }
    
    std::cout << "Rank " << results.mpi_rank << " processing simulations " 
              << my_start << " to " << (my_start + my_count - 1) << std::endl;
    
    // Create covariance object
    covariance covar(vario);
    // Detect if krigCenter is a regular grid so we can pass GridIndex once per process
    GridIndex gridIndex;
    bool use_grid_search_top = detect_regular_grid(krigCenter, gridIndex, 1e-6);
    if (use_grid_search_top) {
        std::cout << "Top-level: detected grid for krigCenter (nx=" << gridIndex.nx << ", ny=" << gridIndex.ny << ", nz=" << gridIndex.nz << ")" << std::endl;
    }
    
    // Storage for local results
    std::vector<std::vector<point3d>> local_results(my_count);
    
    // Initialize all simulation copies
    for (uint i = 0; i < my_count; ++i) {
        local_results[i] = krigCenter;
    }
    
    // Run simulations for this process
    // Note: the `local_results` vector contains a local copy of `krigCenter` for
    // each simulation. Each `singlesGs_parallel` call modifies its own copy in-place.
    // Note: We could further parallelize with OpenMP here if desired
    for (uint i = 0; i < my_count; ++i) {
        uint global_sim_id = my_start + i;
        
        singlesGs_parallel(
            local_results[i],
            input_data_cleaned,
            covar,
            global_sim_id,
            n_input_data,
            n_simulated_data,
            search_scale,
            search_by_octant,
            1.0,  // distance_cutoff
            seed + global_sim_id,
            lookahead
            , use_grid_search_top ? &gridIndex : nullptr
        );
    }
    
    // Gather results from all processes and reconstruct the global simulation
    // matrix at `root` (0). This uses `sgs_mpi_gather_results` implemented above.
    std::vector<std::vector<point3d>> all_results;
    sgs_mpi_gather_results(local_results, all_results, 0);
    
    // Compute summary statistics at root
    if (results.mpi_rank == 0) {
        uint n_nodes = krigCenter.size();
        results.mean_estimates.resize(n_nodes, 0.0);
        results.uncertainties.resize(n_nodes, 0.0);
        results.all_estimates.resize(max_iters);
        results.all_variances.resize(max_iters);
        
        // Collect all estimates
        for (uint sim = 0; sim < max_iters; ++sim) {
            results.all_estimates[sim].resize(n_nodes);
            for (uint node = 0; node < n_nodes; ++node) {
                double val = all_results[sim][node].get_value(0);
                results.all_estimates[sim][node] = val;
                results.mean_estimates[node] += val;
            }
        }
        
        // Compute means
        for (uint node = 0; node < n_nodes; ++node) {
            results.mean_estimates[node] /= max_iters;
        }
        
        // Compute variances
        for (uint sim = 0; sim < max_iters; ++sim) {
            for (uint node = 0; node < n_nodes; ++node) {
                double diff = results.all_estimates[sim][node] - results.mean_estimates[node];
                results.uncertainties[node] += diff * diff;
            }
        }
        
        for (uint node = 0; node < n_nodes; ++node) {
            results.uncertainties[node] /= max_iters;
        }
        
        std::cout << "SGS complete. " << max_iters << " simulations processed." << std::endl;
    }
    
#ifdef GEOSTATSLIB_USES_MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif
    
    return results;
}

#endif // GEOSTATSLIB_USES_ARMADILLO

//============================================================================
// Mesh-based SGS with MPI (cinolib)
//============================================================================

#if defined(GEOSTATSLIB_USES_ARMADILLO) && defined(GEOSTATSLIB_USES_CINOLIB)

template<class M, class V, class E, class P>
GEOSTATS_INLINE
/*
 * parallel_sgs_mpi (mesh version)
 * - Compute SGS realizations using mesh polygon centroids as kriging centers.
 * - Each MPI process handles a subset of `max_iters` and results are gathered
 *   at the root process. If `do_back_normal_score` is true, a back-transform
 *   to original support is performed.
 */
SGSResults_MPI parallel_sgs_mpi(
    const cinolib::AbstractMesh<M,V,E,P> &mesh,
    const std::vector<double> &samples_values,
    const std::vector<double> &samples_x,
    const std::vector<double> &samples_y,
    const std::vector<double> &samples_z,
    const Variogram &vario,
    const uint max_iters,
    const normalscore &gaussian_samples,
    bool do_back_normal_score,
    std::string type_extraction,
    const double min_extr,
    const double max_extr,
    const uint n_input_data,
    const uint n_simulated_data,
    const double search_scale,
    const bool search_by_octant,
    const uint seed,
    const uint lookahead)
{
    cinolib::Profiler profiler;
    profiler.push("MPI PARALLEL SGS");
    
    SGSResults_MPI results;
    
#ifdef GEOSTATSLIB_USES_MPI
    results.mpi_rank = sgs_mpi_rank();
    results.mpi_size = sgs_mpi_size();
#else
    results.mpi_rank = 0;
    results.mpi_size = 1;
#endif
    
    std::cout << "Starting MPI-parallelized SGS on mesh (rank " << results.mpi_rank 
              << " of " << results.mpi_size << ")" << std::endl;
    
    // Clean input data from duplicates
    std::vector<point3d> cloud;
    for (uint i = 0; i < samples_values.size(); i++) {
        point3d pt({samples_x[i], samples_y[i], samples_z[i]}, {samples_values[i]});
        
        bool is_duplicate = false;
        for (const point3d &existing : cloud) {
            if (dist(pt, existing) < 0.05) {
                is_duplicate = true;
                break;
            }
        }
        
        if (!is_duplicate) {
            cloud.push_back(pt);
        }
    }
    
    // Create kriging centers from mesh poly centroids
    covariance covar = covariance(vario);
    std::vector<point3d> krigCenter(mesh.num_polys());
    
    #pragma omp parallel for
    for (uint pid = 0; pid < mesh.num_polys(); pid++) {
        cinolib::vec3d center = mesh.poly_centroid(pid);
        point3d center_OK({center.x(), center.y(), center.z()}, {0.0});
        krigCenter[pid] = center_OK;
    }
    // Detect grid on krigCenter to avoid repeated detection per simulation
    GridIndex gridIndex;
    bool use_grid_search_top = detect_regular_grid(krigCenter, gridIndex, 1e-6);
    if (use_grid_search_top) {
        std::cout << "Top-level: detected grid for mesh krigCenter (simple) (nx=" << gridIndex.nx << ", ny=" << gridIndex.ny << ", nz=" << gridIndex.nz << ")" << std::endl;
    }
    // (already detected above)
    
    // Determine which simulations this process handles
    uint sims_per_proc = max_iters / results.mpi_size;
    uint remainder = max_iters % results.mpi_size;
    
    uint my_start, my_count;
    if (static_cast<uint>(results.mpi_rank) < remainder) {
        my_count = sims_per_proc + 1;
        my_start = results.mpi_rank * my_count;
    } else {
        my_count = sims_per_proc;
        my_start = remainder * (sims_per_proc + 1) + (results.mpi_rank - remainder) * sims_per_proc;
    }
    
    std::cout << "Rank " << results.mpi_rank << " processing simulations " 
              << my_start << " to " << (my_start + my_count - 1) << std::endl;
    
    // Storage for local results
    std::vector<std::vector<point3d>> local_results(my_count);
    
    // Initialize all simulation copies
    for (uint i = 0; i < my_count; ++i) {
        local_results[i] = krigCenter;
    }
    
    // Run simulations for this process
    for (uint i = 0; i < my_count; ++i) {
        uint global_sim_id = my_start + i;
        
        singlesGs_parallel(
            local_results[i],
            cloud,
            covar,
            global_sim_id,
            n_input_data,
            n_simulated_data,
            search_scale,
            search_by_octant,
            mesh.edge_avg_length(),
            seed + global_sim_id,
            lookahead
            , use_grid_search_top ? &gridIndex : nullptr
        );
    }
    
    // Gather results from all processes
    std::vector<std::vector<point3d>> all_results;
    sgs_mpi_gather_results(local_results, all_results, 0);
    
    // Process results and apply back normal score at root
    if (results.mpi_rank == 0) {
        uint n_nodes = krigCenter.size();
        results.mean_estimates.resize(n_nodes, 0.0);
        results.uncertainties.resize(n_nodes, 0.0);
        results.all_estimates.resize(max_iters);
        
        std::vector<std::vector<double>> back_transformed(max_iters);
        
        std::ofstream sgs_output("sgs_output_data_mpi");
        std::ofstream back_data("back_transf_data_mpi");
        
        for (uint sim = 0; sim < max_iters; ++sim) {
            std::vector<double> sim_values(n_nodes);
            
            for (uint node = 0; node < n_nodes; ++node) {
                sim_values[node] = all_results[sim][node].get_value(0);
                sgs_output << sim_values[node] << "\n";
            }
            
            // Apply back normal score transform if requested
            if (do_back_normal_score) {
                back_transformed[sim] = back_normal_score(sim_values, gaussian_samples, 
                                                          type_extraction, min_extr, max_extr);
                std::cout << "Back Normal Score Transformation for sim " << sim << " COMPLETED." << std::endl;
            } else {
                back_transformed[sim] = sim_values;
            }
            
            results.all_estimates[sim] = back_transformed[sim];
            
            for (uint node = 0; node < n_nodes; ++node) {
                results.mean_estimates[node] += back_transformed[sim][node];
                back_data << back_transformed[sim][node] << "\n";
            }
        }
        
        sgs_output.close();
        back_data.close();
        
        // Compute means
        for (uint node = 0; node < n_nodes; ++node) {
            results.mean_estimates[node] /= max_iters;
        }
        
        // Compute variances
        for (uint sim = 0; sim < max_iters; ++sim) {
            for (uint node = 0; node < n_nodes; ++node) {
                double diff = back_transformed[sim][node] - results.mean_estimates[node];
                results.uncertainties[node] += diff * diff;
            }
        }
        
        for (uint node = 0; node < n_nodes; ++node) {
            results.uncertainties[node] /= max_iters;
        }
        
        std::cout << "MPI SGS complete. " << max_iters << " simulations processed." << std::endl;
    }
    
#ifdef GEOSTATSLIB_USES_MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif
    
    profiler.pop("MPI PARALLEL SGS");
    
    return results;
}

template<class M, class V, class E, class P>
GEOSTATS_INLINE
/*
 * parallel_sgs_mpi_simple
 * - A simplified mesh-based MPI implementation that runs SGS for each poly
 *   centroid and returns the flat list of simulations at the root.
 * - Does not perform back-normal-score transformation.
 */
std::vector<std::vector<point3d>> parallel_sgs_mpi_simple(
    const cinolib::AbstractMesh<M,V,E,P> &mesh,
    const std::vector<double> &samples_values,
    const std::vector<double> &samples_x,
    const std::vector<double> &samples_y,
    const std::vector<double> &samples_z,
    Variogram &vario,
    const uint max_iters,
    const uint n_input_data,
    const uint n_simulated_data,
    const double search_scale,
    const bool search_by_octant,
    const uint seed,
    const uint lookahead)
{
    cinolib::Profiler profiler;
    profiler.push("MPI PARALLEL SGS SIMPLE");
    
    int mpi_rank = 0, mpi_size = 1;
    
#ifdef GEOSTATSLIB_USES_MPI
    mpi_rank = sgs_mpi_rank();
    mpi_size = sgs_mpi_size();
#endif
    
    std::cout << "Starting simple MPI-parallelized SGS on mesh (rank " << mpi_rank 
              << " of " << mpi_size << ")" << std::endl;
    
    // Clean input data
    std::vector<point3d> cloud;
    for (uint i = 0; i < samples_values.size(); i++) {
        point3d pt({samples_x[i], samples_y[i], samples_z[i]}, {samples_values[i]});
        
        bool is_duplicate = false;
        for (const point3d &existing : cloud) {
            if (dist(pt, existing) < 0.05) {
                is_duplicate = true;
                break;
            }
        }
        
        if (!is_duplicate) {
            cloud.push_back(pt);
        }
    }
    
    // Create kriging centers from mesh poly centroids
    covariance covar = covariance(vario);
    std::vector<point3d> krigCenter(mesh.num_polys());
    
    #pragma omp parallel for
    for (uint pid = 0; pid < mesh.num_polys(); pid++) {
        cinolib::vec3d center = mesh.poly_centroid(pid);
        point3d center_OK({center.x(), center.y(), center.z()}, {0.0});
        krigCenter[pid] = center_OK;
    }
    
    // Determine simulations for this process
    uint sims_per_proc = max_iters / mpi_size;
    uint remainder = max_iters % mpi_size;
    
    uint my_start, my_count;
    if (static_cast<uint>(mpi_rank) < remainder) {
        my_count = sims_per_proc + 1;
        my_start = mpi_rank * my_count;
    } else {
        my_count = sims_per_proc;
        my_start = remainder * (sims_per_proc + 1) + (mpi_rank - remainder) * sims_per_proc;
    }
    
    // Storage for local results
    std::vector<std::vector<point3d>> local_results(my_count);
    
    for (uint i = 0; i < my_count; ++i) {
        local_results[i] = krigCenter;
    }
    
    // Run simulations
    for (uint i = 0; i < my_count; ++i) {
        uint global_sim_id = my_start + i;
        
        singlesGs_parallel(
            local_results[i],
            cloud,
            covar,
            global_sim_id,
            n_input_data,
            n_simulated_data,
            search_scale,
            search_by_octant,
            mesh.edge_avg_length(),
            seed + global_sim_id,
            lookahead
            , use_grid_search_top ? &gridIndex : nullptr
        );
    }
    
    // Gather results
    std::vector<std::vector<point3d>> all_results;
    sgs_mpi_gather_results(local_results, all_results, 0);
    
    // Output files
    if (mpi_rank == 0) {
        for (uint j = 0; j < max_iters; ++j) {
            std::string filename = "sgs_output_mpi_" + std::to_string(j) + ".dat";
            std::ofstream out(filename);
            
            for (uint i = 0; i < krigCenter.size(); ++i) {
                out << all_results[j][i].get_value(0) << "\n";
            }
            out.close();
        }
    }
    
#ifdef GEOSTATSLIB_USES_MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif
    
    profiler.pop("MPI PARALLEL SGS SIMPLE");
    
    return all_results;
}

#endif // GEOSTATSLIB_USES_ARMADILLO && GEOSTATSLIB_USES_CINOLIB
