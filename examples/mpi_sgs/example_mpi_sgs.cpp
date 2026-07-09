/**
 * @file example_mpi_sgs.cpp
 * @brief Example showing how to use the MPI-parallelized SGS
 * 
 * Compile WITHOUT MPI (single process, for testing):
 *   clang++ -O2 -std=c++17 -I../../include -DGEOSTATSLIB_USES_ARMADILLO \
 *           example_mpi_sgs.cpp -o example_mpi_sgs -larmadillo
 * 
 * Compile WITH MPI:
 *   mpicxx -O2 -std=c++17 -fopenmp -I../../include \
 *          -DGEOSTATSLIB_USES_MPI -DGEOSTATSLIB_USES_ARMADILLO \
 *          example_mpi_sgs.cpp -o example_mpi_sgs -larmadillo
 * 
 * Run single process:
 *   ./example_mpi_sgs
 * 
 * Run with multiple processes:
 *   mpirun -np 4 ./example_mpi_sgs
 */

#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <chrono>

// Define what libraries to use
// Comment out GEOSTATSLIB_USES_MPI if you don't have MPI installed
// #define GEOSTATSLIB_USES_MPI
#define GEOSTATSLIB_USES_ARMADILLO

#include "geostatslib/statistics/sgs_2.h"

int main(int argc, char* argv[])
{
    // Initialize MPI (if enabled)
    int rank = 0, size = 1;
    
#ifdef GEOSTATSLIB_USES_MPI
    rank = sgs_mpi_init(&argc, &argv);
    size = sgs_mpi_size();
#endif
    
    if (rank == 0) {
        std::cout << "========================================" << std::endl;
        std::cout << "Sequential Gaussian Simulation Example" << std::endl;
#ifdef GEOSTATSLIB_USES_MPI
        std::cout << "Mode: MPI Parallel" << std::endl;
        std::cout << "Number of MPI processes: " << size << std::endl;
#else
        std::cout << "Mode: Single Process" << std::endl;
#endif
        std::cout << "========================================" << std::endl;
    }
    
    // Create synthetic input data
    std::vector<double> samples_x, samples_y, samples_z, samples_values;
    
    // Generate some sample points
    std::mt19937 rng(42);
    std::uniform_real_distribution<double> pos_dist(0, 100);
    std::normal_distribution<double> val_dist(10, 3);
    
    int n_samples = 25;
    for (int i = 0; i < n_samples; ++i) {
        samples_x.push_back(pos_dist(rng));
        samples_y.push_back(pos_dist(rng));
        samples_z.push_back(0);  // 2D for simplicity
        samples_values.push_back(val_dist(rng));
    }
    
    // Create grid of simulation nodes (smaller for testing)
    std::vector<point3d> krigCenter;
    double grid_spacing = 2.0;  // Coarser grid for faster testing
    
    for (double x = 0; x <= 100; x += grid_spacing) {
        for (double y = 0; y <= 100; y += grid_spacing) {
            point3d pt({x, y, 0}, {0.0});
            krigCenter.push_back(pt);
        }
    }
    
    if (rank == 0) {
        std::cout << "Number of conditioning samples: " << n_samples << std::endl;
        std::cout << "Number of simulation nodes: " << krigCenter.size() << std::endl;
    }
    
    // Setup variogram
    Variogram vario;
    vario.set_range(20.0);          // Range
    vario.sill = 0.8;               // Sill (variance)
    vario.nugget = 0.2;             // Nugget effect
    vario.type = SPHERIC;           // Spherical variogram
    
    // SGS parameters
    uint max_iters = 10;            // Number of simulations (small for testing)
    uint n_input_data = 8;          // Input data neighbors
    uint n_simulated_data = 4;      // Simulated data neighbors
    double search_scale = 1.4;      // Search radius multiplier
    bool search_by_octant = false;  // Simpler search
    uint seed = 12345;
    uint lookahead = 128;             // Use 0 for sequential mode (stable), 
                                    // >0 for batch parallel mode (requires thread-safe BLAS)
    
    if (rank == 0) {
        std::cout << "\nSimulation parameters:" << std::endl;
        std::cout << "  Total simulations: " << max_iters << std::endl;
        std::cout << "\nVariogram:" << std::endl;
        std::cout << "  Type: Spherical" << std::endl;
        std::cout << "  Range: " << vario.get_maxrange() << std::endl;
        std::cout << "  Sill: " << vario.sill << std::endl;
        std::cout << "  Nugget: " << vario.nugget << std::endl;
        std::cout << "\n*** Starting SGS ***" << std::endl;
    }
    
    // Measure time
    auto start_time = std::chrono::high_resolution_clock::now();
    
    // Run MPI-parallelized SGS
    SGSResults_MPI results = parallel_sgs_mpi(
        krigCenter,
        samples_values,
        samples_x, samples_y, samples_z,
        vario,
        max_iters,
        n_input_data,
        n_simulated_data,
        search_scale,
        search_by_octant,
        seed,
        lookahead
    );
    
    auto end_time = std::chrono::high_resolution_clock::now();
    double elapsed = std::chrono::duration<double>(end_time - start_time).count();
    
    // Print results at root
    if (rank == 0) {
        std::cout << "\n========================================" << std::endl;
        std::cout << "RESULTS" << std::endl;
        std::cout << "========================================" << std::endl;
        std::cout << "Total execution time: " << elapsed << " seconds" << std::endl;
        std::cout << "Time per simulation: " << elapsed / max_iters << " seconds" << std::endl;
        
        // Statistics
        double global_mean = 0, global_var = 0;
        for (size_t i = 0; i < results.mean_estimates.size(); ++i) {
            global_mean += results.mean_estimates[i];
            global_var += results.uncertainties[i];
        }
        
        if (!results.mean_estimates.empty()) {
            global_mean /= results.mean_estimates.size();
            global_var /= results.uncertainties.size();
            
            std::cout << "\nGlobal statistics:" << std::endl;
            std::cout << "  Mean of E-type estimates: " << global_mean << std::endl;
            std::cout << "  Mean uncertainty: " << global_var << std::endl;
            
            // Write E-type map
            std::ofstream etype_file("etype_result.dat");
            for (size_t i = 0; i < results.mean_estimates.size(); ++i) {
                etype_file << krigCenter[i].get(0) << " " 
                           << krigCenter[i].get(1) << " " 
                           << krigCenter[i].get(2) << " "
                           << results.mean_estimates[i] << " "
                           << results.uncertainties[i] << std::endl;
            }
            etype_file.close();
            
            std::cout << "\nE-type map written to: etype_result.dat" << std::endl;
        }
    }
    
    // Finalize MPI
#ifdef GEOSTATSLIB_USES_MPI
    sgs_mpi_finalize();
#endif
    
    return 0;
}
