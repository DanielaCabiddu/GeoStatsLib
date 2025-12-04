#ifndef SGS_2_H
#define SGS_2_H

/**
 * @file sgs_2.h
 * @brief MPI-parallelized Sequential Gaussian Simulation (SGS)
 * 
 * This file provides a hybrid MPI(+OpenMP) implementation of Sequential Gaussian Simulation.
 * 
 * PARALLELIZATION STRATEGY:
 * 
 * Level 1 - MPI (Stable and Recommended):
 * - Each simulation realization is distributed to different MPI processes
 * - Near-linear speedup with number of processes
 * - Fully thread-safe, no memory issues
 * 
 * Level 2 - OpenMP Batch Precomputation (Experimental):
 * - Within each simulation, kriging matrices can be precomputed in parallel
 * - Controlled by the `lookahead` parameter:
 *   - lookahead=0: Sequential mode (stable, recommended)
 *   - lookahead>0: Batch parallel mode (requires thread-safe BLAS)
 * 
 * The key insight is that kriging weights depend only on GEOMETRY (positions),
 * not on VALUES. So we can:
 * 1. Precompute matrices (C, D, weights) for a batch of future nodes in parallel
 * 2. Sequentially estimate values using precomputed weights with current neighbor values
 * 
 * IMPORTANT: The batch parallel mode (lookahead>0) may cause memory issues with
 * some armadillo/BLAS configurations. Use lookahead=0 for maximum stability.
 *
 * Available public interfaces:
 * - `parallel_sgs_mpi` (point-based): uses `krigCenter` + arrays of samples
 * - `parallel_sgs_mpi` (mesh-based): templated version that accepts a cinolib mesh
 * - `singlesGs_parallel`: single realization runner used by the above
 * 
 * Typical usage with MPI:
 * @code
 * sgs_mpi_init(&argc, &argv);
 * SGSResults_MPI results = parallel_sgs_mpi(nodes, values, x, y, z, vario,
 *                                           num_sims, n_input, n_sim, scale,
 *                                           by_octant, seed, 0);  // lookahead=0
 * sgs_mpi_finalize();
 * @endcode
 */

#ifdef _OPENMP
#include <omp.h>
#endif

#include "data_structures.h"
#include "ordinary_kriging.h"
#include "normal_score.h"
#include "hermite_polynomials.h"
#include "utils/geom_utils.h"

#ifdef GEOSTATSLIB_USES_CINOLIB
#include <cinolib/meshes/abstract_mesh.h>
#include <cinolib/profiler.h>
#endif

#ifdef GEOSTATSLIB_USES_MPI
#include <mpi.h>
#endif

#ifdef GEOSTATSLIB_USES_ARMADILLO
#define ARMA_DONT_PRINT_ERRORS
#define ARMA_NO_DEBUG
#define ARMA_WARN_LEVEL 0
#include <armadillo>
using namespace arma;
#endif

#include <random>
#include <vector>
#include <queue>
#include <atomic>
#include <thread>
#include <mutex>
#include <condition_variable>

/**
 * @brief Structure to hold precomputed kriging data for a single node
 */
/**
 * @struct KrigingPrecomputed
 * @brief Holds precomputed kriging matrices and metadata for one kriging node.
 *
 * This data structure contains everything needed to perform the value estimation
 * for a single node once the neighbor positions are fixed.
 * - `node_index` and `local_id` identify the node in the global ordering and
 *   in the local krigCenter vector respectively.
 * - `neighbors` lists the `point3d` objects used in the kriging system (input + simulated).
 * - `C`, `D`, and `weights` store the kriging system (matrices/vectors) and the solved weights.
 * - `OK_var` is the kriging variance for the node computed using `weights` and `D`.
 * - `is_singular` is set if the linear system is singular (or could not be solved).
 * - `data_inside_cell` and `data_mean` are used when local conditioning data is inside the cell
 *   and no kriging is needed (values can be set deterministically).
 * - `is_computed` marks that the precomputation step finished successfully.
 *
 * Notes on thread-safety and usage:
 * - Instances of this struct are used as value-objects and passed via move semantics
 *   between threads (producer/consumer). Keep copies local when modifying.
 */
struct KrigingPrecomputed {
    uint node_index;                    // Index of the node in the visit order
    uint local_id;                      // Original index in krigCenter
    std::vector<point3d> neighbors;     // Combined input data + simulated neighbors
    arma::mat C;                        // Covariance matrix
    arma::vec D;                        // Covariance vector
    arma::vec weights;                  // Kriging weights (C^-1 * D)
    double OK_var;                      // Kriging variance
    bool is_singular;                   // Whether the system was singular
    bool data_inside_cell;              // Whether input data is inside the cell
    double data_mean;                   // Mean of data inside cell (if any)
    bool is_computed;                   // Flag to indicate computation is done
    
    KrigingPrecomputed() : node_index(0), local_id(0), OK_var(1.0), 
                          is_singular(false), data_inside_cell(false), 
                          data_mean(0.0), is_computed(false) {}
};

/**
 * @struct GridIndex
 * @brief Helper to detect regular grids among krigCenter points and
 *        perform index-based neighbor search using an incremental spiral.
 *
 * This structure stores the unique sorted X/Y/Z coordinates and a mapping
 * from 3D grid indices to node ids. It also includes helper functions for
 * detecting if the input centers are on a regular grid and for querying
 * neighbor node ids in a spiral order centered at a given node.
 */
struct GridIndex {
    bool is_valid;
    size_t nx, ny, nz;
    std::vector<double> xs, ys, zs; // unique coordinates
    std::vector<int> idx_to_node; // mapping from i + j*nx + k*nx*ny to node id (-1 if empty)
    std::vector<int> node_to_idx; // mapping from node id to flat grid index

    GridIndex(): is_valid(false), nx(0), ny(0), nz(0) {}
};

/**
 * @brief Try to detect a regular grid from a set of centers.
 * @param centers The input kriging centers.
 * @param out GridIndex output (filled if detection ok)
 * @param tol Relative tolerance used to accept spacing.
 * @return true if centers form a regular cartesian grid within tolerance.
 */
bool detect_regular_grid(const std::vector<point3d> &centers, GridIndex &out, double tol = 1e-6);

/**
 * @brief Return neighbor node ids (krigCenter indices) around `center_local_id`
 *        following an incremental spiral order until `max_neighbors` are collected.
 *
 * Note: returned ids may include -1 entries if the grid cell is empty.
 */
std::vector<int> spiral_neighbors(const GridIndex &grid, int center_local_id, uint max_neighbors);


/**
 * @brief Results structure for MPI-parallelized SGS
 */
/**
 * @struct SGSResults_MPI
 * @brief Aggregates the output of MPI-parallelized SGS across simulations and nodes.
 *
 * Storage layout conventions:
 * - `all_estimates[sim_id][node_id]` contains the simulated value for a specific
 *   simulation and node index.
 * - `all_variances` mirrors `all_estimates` but stores the kriging variance for each point.
 * - `mean_estimates[node_id]` is the E-type mean across all simulations for the given node.
 * - `uncertainties[node_id]` is the variance across simulations for the node (ensemble variance).
 * - `mpi_rank` and `mpi_size` are set when MPI is enabled.
 */
struct SGSResults_MPI {
    std::vector<std::vector<double>> all_estimates;    // [simulation][node] estimates
    std::vector<std::vector<double>> all_variances;    // [simulation][node] variances  
    std::vector<double> mean_estimates;                // E-type estimate per node
    std::vector<double> uncertainties;                 // Variance across simulations per node
    int mpi_rank;
    int mpi_size;
};

#ifdef GEOSTATSLIB_USES_ARMADILLO

/**
 * @brief MPI-parallelized SGS distributing simulations across MPI processes
 * 
 * Each MPI process handles a subset of simulations. Within each simulation,
 * kriging computations can optionally be parallelized with OpenMP.
 * 
 * @param krigCenter Points to be simulated
 * @param samples_values Input sample values
 * @param samples_x Input sample X coordinates
 * @param samples_y Input sample Y coordinates
 * @param samples_z Input sample Z coordinates
 * @param vario Variogram model
 * @param max_iters Total number of simulation realizations
 * @param n_input_data Number of input data points to use per kriging
 * @param n_simulated_data Number of simulated points to use per kriging
 * @param search_scale Scale factor for search neighborhood
 * @param search_by_octant Whether to search by octant
 * @param seed Base random seed
 * @param lookahead Batch size for parallel precomputation:
 *                  - 0: Sequential mode (stable, recommended)
 *                  - >0: Batch parallel mode (requires thread-safe BLAS)
 * @return SGSResults_MPI containing the collected simulation results on the
 *         root process (rank 0). If called without MPI, the function simply
 *         runs the simulations in-process and returns the results.
 */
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
    const bool search_by_octant = true,
    const uint seed = 1,
    const uint lookahead = 64
);

/**
 * @brief Single SGS realization with parallel kriging computation
 * 
 * This function performs a single SGS realization where:
 * 1. Visit order is determined randomly at the start
 * 2. A producer thread finds neighbors and enqueues work items
 * 3. Consumer threads compute C, D, C^-1, and weights in parallel
 * 4. The main sequential loop uses precomputed results to estimate values
 * 
 * @param krigCenter Points to simulate (modified in place with simulated values)
 * @param inputData Input conditioning data
 * @param covar Covariance model
 * @param run_id Simulation run identifier
 * @param n_input_data Number of input data neighbors
 * @param n_simulated_data Number of simulated data neighbors
 * @param search_scale Search neighborhood scale factor
 * @param search_by_octant Whether to use octant-based search
 * @param distance_cutoff Distance threshold for data inside cell
 * @param seed Random seed for this realization
 * @param lookahead Number of nodes to precompute ahead
 *
 * GRID-OPTIMIZED SEARCH
 * - If `krigCenter` is a regular grid (detected automatically), the
 *   implementation optionally uses a fast index-based neighbor search
 *   using grid indices and an incremental spiral rather than KD-trees.
 * - This can significantly speed up neighbor lookup when centroids are
 *   arranged on a cartesian grid and reduces memory/compute overhead of KD-trees.
 */
void singlesGs_parallel(
    std::vector<point3d> &krigCenter,
    std::vector<point3d> inputData,
    covariance covar,
    uint run_id,
    uint n_input_data,
    uint n_simulated_data,
    double search_scale,
    bool search_by_octant,
    const double distance_cutoff = 1.0,
    const uint seed = 1,
    const uint lookahead = 64,
    const GridIndex *grid = nullptr
);

/**
 * @brief Precompute kriging matrices for a single node
 * 
 * Given the current state (which nodes have been simulated), compute:
 * - Neighbor search (input data + already simulated)
 * - Covariance matrix C
 * - Covariance vector D
 * - Solve for weights
 * - Compute kriging variance
 * 
 * @param center_OK The point being estimated
 * @param inputData Input conditioning data
 * @param alreadySim Map of already simulated points
 * @param input_tree KD-tree for input data
 * @param sim_tree KD-tree for simulated data
 * @param covar Covariance model
 * @param n_input_data Number of input neighbors to use
 * @param n_simulated_data Number of simulated neighbors to use
 * @param search_scale Search scale factor
 * @param search_by_octant Use octant-based search
 * @param distance_cutoff Distance for data inside cell
 * @param rotmat Rotation matrix for anisotropic search
 * @return KrigingPrecomputed structure with all matrices and results.
 *
 * Note: Caller is responsible for ensuring that `input_tree` and `sim_tree`
 *       are valid KD-tree instances. The function does not modify those trees.
 */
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
    const std::vector<std::vector<double>> &rotmat
    , const GridIndex *grid = nullptr
);

/**
 * @brief Initialize MPI for SGS computations
 * @param argc Command line argument count
 * @param argv Command line arguments
 * @return MPI rank of this process
 */
int sgs_mpi_init(int *argc, char ***argv);

/**
 * @brief Finalize MPI
 */
void sgs_mpi_finalize();

/**
 * @brief Get MPI rank
 * @return Current process rank
 */
int sgs_mpi_rank();

/**
 * @brief Get MPI world size
 * @return Number of MPI processes
 */
int sgs_mpi_size();

/**
 * @brief Gather all simulation results to root process
 * @param local_results Results from this process
 * @param all_results Output: all results gathered at root
 * @param root Root process rank (default 0)
 */
void sgs_mpi_gather_results(
    const std::vector<std::vector<point3d>> &local_results,
    std::vector<std::vector<point3d>> &all_results,
    int root = 0
);

#endif // GEOSTATSLIB_USES_ARMADILLO

//============================================================================
// Mesh-based SGS with MPI (requires cinolib)
//============================================================================

#if defined(GEOSTATSLIB_USES_ARMADILLO) && defined(GEOSTATSLIB_USES_CINOLIB)

/**
 * @brief MPI-parallelized SGS on a mesh with back normal score transform
 * 
 * @tparam M Mesh attributes type
 * @tparam V Vertex attributes type
 * @tparam E Edge attributes type
 * @tparam P Polygon/polyhedra attributes type
 * @param mesh The mesh on which to perform simulation
 * @param samples_values Input sample values
 * @param samples_x Input sample X coordinates
 * @param samples_y Input sample Y coordinates
 * @param samples_z Input sample Z coordinates
 * @param vario Variogram model
 * @param max_iters Total number of simulations
 * @param gaussian_samples Normal score transform object
 * @param do_back_normal_score Whether to apply back transform
 * @param type_extraction Extraction type for back transform
 * @param min_extr Minimum extraction value
 * @param max_extr Maximum extraction value
 * @param n_input_data Number of input data neighbors
 * @param n_simulated_data Number of simulated neighbors
 * @param search_scale Search scale factor
 * @param search_by_octant Use octant-based search
 * @param seed Base random seed
 * @param lookahead Lookahead buffer size for parallel computation
 * @return SGSResults_MPI with all simulation results
 */
template<class M, class V, class E, class P>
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
    const bool search_by_octant = true,
    const uint seed = 1,
    const uint lookahead = 64
);

/**
 * @brief MPI-parallelized SGS on a mesh (simple version without back transform)
 */
template<class M, class V, class E, class P>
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
    const bool search_by_octant = true,
    const uint seed = 1,
    const uint lookahead = 64
);

#endif // GEOSTATSLIB_USES_ARMADILLO && GEOSTATSLIB_USES_CINOLIB

#ifndef STATIC_GEOSTATSLIB
#include "sgs_2.cpp"
#endif

#endif // SGS_2_H
