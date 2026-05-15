#ifndef SGS_H
#define SGS_H

#include "omp.h"
#include "data_structures.h"
#include "ordinary_kriging.h"
#include "normal_score.h"
#include "hermite_polynomials.h"
#include "utils/geom_utils.h"

#ifdef GEOSTATSLIB_USES_CINOLIB
#include <cinolib/meshes/abstract_mesh.h>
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









#ifdef GEOSTATSLIB_USES_CINOLIB
template<class M, // mesh attributes
         class V, // vert attributes
         class E, // edge attributes
         class P> // polygon/polyhedra attributes
SGSResults parallel_sgs (const cinolib::AbstractMesh<M,V,E,P> &mesh,
                        const std::vector<double> &samples_values,
                        const std::vector<double> &samples_x,
                        const std::vector<double> &samples_y,
                        const std::vector<double> &samples_z,
                        const double range,
                        const double sill,
                        const double nugget,
                        const variogram_type &type,
                        const uint max_iters,
                        const normalscore &gaussian_samples);



///
/// \brief parallel_sgs2
/// \param mesh
/// \param samples_values
/// \param samples_x
/// \param samples_y
/// \param samples_z
/// \param range
/// \param sill
/// \param nugget
/// \param type
/// \param max_iters
/// \param gaussian_samples
/// \return
///
template<class M, // mesh attributes
         class V, // vert attributes
         class E, // edge attributes
         class P> // polygon/polyhedra attributes
SGSResults parallel_sgs2 (const cinolib::AbstractMesh<M,V,E,P> &mesh,
                         const std::vector<double> &samples_values,
                         const std::vector<double> &samples_x,
                         const std::vector<double> &samples_y,
                         const std::vector<double> &samples_z,
                         const double range,
                         const double sill,
                         const double nugget,
                         const variogram_type &type,
                         const uint max_iters,
                         const normalscore &gaussian_samples,
                         const uint n_input_data,
                         const uint n_simulated_data,
                         const double search_scale,
                         const bool search_by_octant = true,
                         const uint seed = 1
                         );
///
/// \brief parallel_sgs2
/// \abstract this function takes variogram parameters individually (range,sill, nugget, type). Only omnidirectional variogram
/// \param mesh
/// \param samples_values
/// \param samples_x
/// \param samples_y
/// \param samples_z
/// \param range
/// \param sill
/// \param nugget
/// \param type
/// \param max_iters
/// \return a vector(size num of sim) of point3d vectors (size number of mesh elements)
///
template<class M, // mesh attributes
         class V, // vert attributes
         class E, // edge attributes
         class P> // polygon/polyhedra attributes
std::vector<std::vector<point3d>> parallel_sgs2 (const cinolib::AbstractMesh<M,V,E,P> &mesh,
                         const std::vector<double> &samples_values,
                         const std::vector<double> &samples_x,
                         const std::vector<double> &samples_y,
                         const std::vector<double> &samples_z,
                         const double range,
                         const double sill,
                         const double nugget,
                         const variogram_type &type,
                         const uint max_iters,
                         const uint n_input_data,
                         const uint n_simulated_data,
                         const double search_scale,
                         const bool search_by_octant = true,
                         const uint seed = 1


                         );


///
/// \brief parallel_sgs2
/// \abstract this funtion take directional variogram
/// \param mesh
/// \param samples_values
/// \param samples_x
/// \param samples_y
/// \param samples_z
/// \param vario
/// \param max_iters
/// \return a vector(size num of sim) of point3d vectors (size number of mesh elements)
///
template<class M, // mesh attributes
         class V, // vert attributes
         class E, // edge attributes
         class P> // polygon/polyhedra attributes
std::vector<std::vector<point3d>> parallel_sgs2 (const cinolib::AbstractMesh<M,V,E,P> &mesh,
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
                                                const uint seed =1
                                                );

template<class M, // mesh attributes
         class V, // vert attributes
         class E, // edge attributes
         class P> // polygon/polyhedra attributes
SGSResults parallel_sgs2 (const cinolib::AbstractMesh<M,V,E,P> &mesh,
                                                const std::vector<double> &samples_values,
                                                const std::vector<double> &samples_x,
                                                const std::vector<double> &samples_y,
                                                const std::vector<double> &samples_z,
                                                Variogram &vario,
                                                const uint max_iters,
                                                const normalscore &gaussian_samples,
                                                const uint n_input_data = 4,

                         const uint n_simulated_data = 3,
                         const bool search_by_octant = true,
                                                const uint seed = 1
                                                );



//Funzione aggiunta
///
/// \brief parallel_sgs2
/// \abstract This function runs sGs taking variogram parameters individually (range,sill, nugget, type). Only omnidirectional variogram
/// \param mesh
/// \param samples_values
/// \param samples_x
/// \param samples_y
/// \param samples_z
/// \param range
/// \param sill
/// \param nugget
/// \param type
/// \param max_iters
/// \param gaussian_samples
/// \param do_back_normal_score
/// \param type_extraction
/// \param min_extr
/// \param max_extr
/// \param n_input_data
/// \param n_simulated_data
/// \return
///

template<class M, // mesh attributes
         class V, // vert attributes
         class E, // edge attributes
         class P> // polygon/polyhedra attributes
SGSResults parallel_sgs2(const cinolib::AbstractMesh<M, V, E, P> &mesh,
                  const std::vector<double> &samples_values,
                  const std::vector<double> &samples_x,
                  const std::vector<double> &samples_y,
                  const std::vector<double> &samples_z,
                  const double range,
                  const double sill,
                  const double nugget,
                  const variogram_type &type,
                  const uint max_iters,
                  const normalscore &gaussian_samples,
                  bool do_back_normal_score,
                  std::string type_extraction,
                  const double min_extr,
                  const double max_extr,
                         const uint n_input_data,
                         const uint n_simulated_data = 5,
                         const bool search_by_octant = true,
                         const uint seed = 1
                         );


///
/// \brief parallel_sgs2
/// \abstract This parallel_sgs2 runs the sGs using a Variogram passed as parameter; directional variogram allowed
/// \param mesh
/// \param samples_values
/// \param samples_x
/// \param samples_y
/// \param samples_z
/// \param vario
/// \param max_iters
/// \param gaussian_samples
/// \param do_back_normal_score
/// \param type_extraction
/// \param min_extr
/// \param max_extr
/// \param n_input_data
/// \param n_simulated_data
/// \return
///


template<class M, // mesh attributes
         class V, // vert attributes
         class E, // edge attributes
         class P> // polygon/polyhedra attributes
SGSResults parallel_sgs2(const cinolib::AbstractMesh<M, V, E, P> &mesh,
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
                         const uint seed = 1);

template<class M,
         class V,
         class E,
         class P>
SGSResults parallel_sgs2(const cinolib::AbstractMesh<M, V, E, P> &mesh,
                         const std::vector<double> &samples_values,
                         const std::vector<double> &samples_x,
                         const std::vector<double> &samples_y,
                         const std::vector<double> &samples_z,
                         const variogram &vario,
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
                         const uint seed = 1);



/**
 * @brief Performs parallel sequential Gaussian simulation (SGS) on a set of points.
 *
 * This function performs parallel SGS on a set of points using variogram-based covariance.
 * It cleans the input data from duplicated values, initializes the results, and performs
 * the simulation in parallel using OpenMP.
 *
 * @param krigCenter A vector of points representing the kriging center.
 * @param samples_values A vector of sample values.
 * @param samples_x A vector of x-coordinates of the samples.
 * @param samples_y A vector of y-coordinates of the samples.
 * @param samples_z A vector of z-coordinates of the samples.
 * @param vario A reference to a Variogram object used for covariance calculation.
 * @param max_iters The maximum number of iterations for the simulation.
 * @param n_input_data The number of input data points.
 * @param n_simulated_data The number of simulated data points.
 * @param search_scale The scale used for the search neighborhood.
 * @param search_by_octant A boolean indicating whether to search by octant.
 * @param seed The seed for random number generation.
 * @return A vector of vectors of points representing the simulation results for each iteration.
 */
std::vector<std::vector<point3d>> parallel_sgs2(std::vector<point3d> krigCenter, const std::vector<double> &samples_values,
                                                const std::vector<double> &samples_x, const std::vector<double> &samples_y, const std::vector<double> &samples_z,
                                                Variogram &vario, const uint max_iters,
                                                const uint n_input_data, const uint n_simulated_data,
                                                const double search_scale,
                                                const bool search_by_octant,
                                                const uint seed = 1);

///
/// \brief multimesh_sGs
/// \param mesh
/// \param first_set_id
/// \param second_set_id
///

template<class M, // mesh attributes
         class V, // vert attributes
         class E, // edge attributes
         class P> // polygon/polyhedra attributes
void multimesh_sGs(const cinolib::AbstractMesh<M, V, E, P> &mesh,std::vector<uint> &first_set_id, std::vector<uint> &second_set_id);

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


#endif

#if defined(GEOSTATSLIB_USES_PCL) && defined(GEOSTATSLIB_USES_ARMADILLO) && defined(GEOSTATSLIB_USES_CINOLIB)

template<class M, // mesh attributes
         class V, // vert attributes
         class E, // edge attributes
         class P> // polygon/polyhedra attributes
void singlesGs(const uint n_centers,
               std::vector<pcl::PointXYZI> &krigCenter,
               const cinolib::AbstractMesh<M, V, E, P> &mesh,
               pcl::PointCloud<pcl::PointXYZI>::Ptr &inputData,
               covariance covar,
               bool all_data = false, uint n_input_data = 12, uint n_simulated_data=6);

#endif

#if defined(GEOSTATSLIB_USES_ARMADILLO) && defined(GEOSTATSLIB_USES_CINOLIB)
///
/// \brief singlesGs
/// \abstract single run of sequential Gaussian simulation.
/// \param n_centers number of the points to be simulated
/// \param krigCenter points
/// \param mesh
/// \param inputData
/// \param covar
/// \param n_input_data number of input data for each octant
/// \param n_simulated_data
/// \param search_scale
///

template<class M, // mesh attributes
         class V, // vert attributes
         class E, // edge attributes
         class P> // polygon/polyhedra attributes
void singlesGs(const uint n_centers,
               std::vector<point3d> &krigCenter,
               const cinolib::AbstractMesh<M,V,E,P> &mesh,
               std::vector<point3d> &inputData,
               covariance covar,
               uint run_id,
               uint n_input_data , uint n_simulated_data, double search_scale,
               bool search_by_octant,                const uint  s = 1);
#endif

#if defined(GEOSTATSLIB_USES_ARMADILLO)
void singlesGs(std::vector<point3d> &krigCenter,
               std::vector<point3d> inputData,
               covariance covar,
               uint run_id,
               uint n_input_data , uint n_simulated_data, double search_scale,
               bool search_by_octant, const double distance_cutoff = 1,   const uint  s = 1);

#endif


#if defined(GEOSTATSLIB_USES_ARMADILLO) && !defined(GEOSTATSLIB_USES_CINOLIB)
SGSResults parallel_sgs (const  vector<point3d> &centers,
                         const std::vector<double> &samples_values,
                         const std::vector<double> &samples_x,
                         const std::vector<double> &samples_y,
                         const std::vector<double> &samples_z,
                         const Variogram v,
                         const uint max_iters,
                         const normalscore &gaussian_samples);

void singlesGs(std::vector<point3d> &krigCenter,
               std::vector<point3d> inputData,
               covariance covar, std::default_random_engine &g,
               std::vector<uint> first_set, std::vector<uint> remaining_set, uint n_input_data = 10, uint n_simulated_data = 3);

#endif
void multimesh_sGs(std::vector<point3d> &krigCenter, std::vector<uint> &first_set_id, std::vector<uint> &second_set_id);


#ifndef STATIC_GEOSTATSLIB
#include "sgs.cpp"
#endif

#endif
