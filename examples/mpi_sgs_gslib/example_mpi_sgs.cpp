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
/*
 * This example was updated to read the GSLIB dataset used in
 * `Examples/sGs_example/main.cpp` (data.dat) and to perform the same
 * preprocessing steps (declustering, normal-score transform, variogram fitting).
 * It keeps the MPI/OpenMP parallelism implemented by `parallel_sgs_mpi`.
 */

#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <chrono>
#include <string>
#include <fstream>

// Define what libraries to use
// Comment out GEOSTATSLIB_USES_MPI if you don't have MPI installed
// #define GEOSTATSLIB_USES_MPI
#define GEOSTATSLIB_USES_ARMADILLO

#include "geostatslib/statistics/sgs_2.h"
#include "geostatslib/statistics/decluster.h"
#include "geostatslib/statistics/normal_score.h"
#include "geostatslib/statistics/variogram.h"
#include "utils/point.h"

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
    
    // Load GSLIB data file (same dataset used by sGs_example/main.cpp)
    std::vector<double> samples_x, samples_y, samples_z, samples_values;

    std::string inputFile = "data.dat";
    std::ifstream ifile(inputFile);
    // Try alternate path used by sGs_example
    if (!ifile.is_open()) {
        inputFile = "../sGs_example/Data/data.dat";
        ifile.open(inputFile);
    }
    // Try another common location
    if (!ifile.is_open()) {
        inputFile = "../sGs_example/data.dat";
        ifile.open(inputFile);
    }
    // Not found, fallback to synthetic generation (match previous behavior in this file)
    if (!ifile.is_open()) {
        if (rank == 0)
            std::cout << "Warning: data.dat not found; falling back to synthetic data generation." << std::endl;
        std::mt19937 rng(42);
        std::uniform_real_distribution<double> pos_dist(0, 100);
        std::normal_distribution<double> val_dist(10, 3);
        int n_synth = 30;
        for (int i = 0; i < n_synth; ++i) {
            samples_x.push_back(pos_dist(rng));
            samples_y.push_back(pos_dist(rng));
            samples_z.push_back(0);
            samples_values.push_back(val_dist(rng));
        }
    }

    double x,y,v,s;
    if (ifile.is_open()) {
        while (ifile >> x >> y >> v >> s) {
            samples_x.push_back(x);
            samples_y.push_back(y);
            samples_z.push_back(0.0);   // dataset is 2D for this example
            samples_values.push_back(v);
        }
        ifile.close();
    }
    
    ifile.close();

    int n_samples = static_cast<int>(samples_values.size());
    
    // Create grid of simulation nodes similar to Examples/sGs_example/main.cpp
    uint n_cells_x = 50;
    uint n_cells_y = 50;
    std::vector<point3d> krigCenter(n_cells_x * n_cells_y);

    for (uint i = 0; i< n_cells_y; i++) {
        for (uint j = 0; j< n_cells_x; j++) {
            krigCenter.at(i*n_cells_x + j) = point3d({static_cast<double>(i + 0.5) , static_cast<double>(j + 0.5), 0.0 });
        }
    }
    
    if (rank == 0) {
        std::cout << "Number of conditioning samples: " << n_samples << std::endl;
        std::cout << "Number of simulation nodes: " << krigCenter.size() << std::endl;
        std::cout << "Using input file: " << inputFile << std::endl;
    }
    
    // Preprocessing: declustering, normal score and variogram fit (same scheme as sGs_example/main.cpp)
    vector<double> weight = decluster2d(samples_x, samples_y, 2, 5);
    normalscore gaussian_samples = normal_score(samples_values, weight);

    double range_precision = 5;
    exp_variog exp_variogram = experimental_variogram_with_variable_lag(gaussian_samples.values,
                                                             samples_x,
                                                             samples_y,
                                                             samples_z, 5);
    uint variogram_clean_parameter = 10;
    exp_variogram = clean_experimental_variogram(exp_variogram, variogram_clean_parameter);
    variogram fitted_variogram = fit_variogram3 (exp_variogram, range_precision);

    variogram_type vtype;
    if (fitted_variogram.type.compare("Sph") == 0)
        vtype = variogram_type::SPHERIC;
    else if (fitted_variogram.type.compare("Gau") == 0)
        vtype = variogram_type::GAUSSIAN;
    else if (fitted_variogram.type.compare("Exp") == 0)
        vtype = variogram_type::EXPONENTIAL;
    else if (fitted_variogram.type.compare("Lin") == 0)
        vtype = variogram_type::LINEAR;
    else
        vtype = variogram_type::DEFAULT;

    Variogram vario;
    vario.nugget = fitted_variogram.nugget;
    vario.sill = fitted_variogram.sill;
    vario.set_range (fitted_variogram.range); //set_range(max,min)
    vario.set_azimuth(0); //for directional variogram
    vario.type = vtype;
    
    // SGS parameters
    uint max_iters = 10;            // Number of simulations (small for testing)
    uint n_input_data = 8;          // Input data neighbors
    uint n_simulated_data = 4;      // Simulated data neighbors
    double search_scale = 1.4;      // Search radius multiplier
    bool search_by_octant = true;  // Simpler search
    uint seed = 42;
    uint lookahead = 0;             // Use 0 for sequential mode (stable), 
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
    
    // Run MPI-parallelized SGS (normal-score domain)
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
    
    // Postprocess: back-transform simulations to original support and print results at root
    if (rank == 0) {
        // Back-transform each simulation realization using gaussian_samples
        std::vector<std::vector<double>> back_transformed(max_iters);
        for (uint sim = 0; sim < max_iters; ++sim) {
            back_transformed[sim] = back_normal_score(results.all_estimates[sim], gaussian_samples, "none", 0, 23);
        }

        // Compute mean and variance in original support
        std::vector<double> mean_trans(krigCenter.size(), 0.0);
        std::vector<double> var_trans(krigCenter.size(), 0.0);
        for (uint sim = 0; sim < max_iters; ++sim) {
            for (size_t node = 0; node < krigCenter.size(); ++node) {
                mean_trans[node] += back_transformed[sim][node];
            }
        }
        for (size_t node = 0; node < krigCenter.size(); ++node) {
            mean_trans[node] /= max_iters;
        }
        for (uint sim = 0; sim < max_iters; ++sim) {
            for (size_t node = 0; node < krigCenter.size(); ++node) {
                double d = back_transformed[sim][node] - mean_trans[node];
                var_trans[node] += d * d;
            }
        }
        for (size_t node = 0; node < krigCenter.size(); ++node) {
            var_trans[node] /= max_iters;
        }
        std::cout << "\n========================================" << std::endl;
        std::cout << "RESULTS" << std::endl;
        std::cout << "========================================" << std::endl;
        std::cout << "Total execution time: " << elapsed << " seconds" << std::endl;
        std::cout << "Time per simulation: " << elapsed / max_iters << " seconds" << std::endl;
        
        // Statistics
        double global_mean = 0, global_var = 0;
        for (size_t i = 0; i < mean_trans.size(); ++i) {
            global_mean += mean_trans[i];
            global_var += var_trans[i];
        }
        
        if (!results.mean_estimates.empty()) {
            global_mean /= results.mean_estimates.size();
            global_var /= results.uncertainties.size();
            
            std::cout << "\nGlobal statistics:" << std::endl;
            std::cout << "  Mean of E-type estimates: " << global_mean << std::endl;
            std::cout << "  Mean uncertainty: " << global_var << std::endl;
            
            // Write E-type map (original support)
            std::ofstream etype_file("etype_result.dat");
            for (size_t i = 0; i < mean_trans.size(); ++i) {
                etype_file << krigCenter[i].get(0) << " " 
                           << krigCenter[i].get(1) << " " 
                           << krigCenter[i].get(2) << " "
                           << mean_trans[i] << " "
                           << var_trans[i] << std::endl;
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
