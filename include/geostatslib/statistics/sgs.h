#ifndef SGS_H
#define SGS_H

#include "omp.h"
#include "data_structures.h"
#include "ordinary_kriging.h"
#include "normal_score.h"
#include "hermite_polynomials.h"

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

#ifdef GEOSTATSLIB_USES_PCL
#include <pcl/point_types.h>
#include <pcl/point_cloud.h>
#include <pcl/kdtree/kdtree_flann.h>
#endif

#include <random>
#include <vector>

#include "utils/kdtree.h"
#include "utils/point.h"

typedef point__<double, 3,1> point3d;
typedef kdtree<double, 3,1> tree3d;
//#endif

typedef struct
{
    std::vector<double> estimates;
    std::vector<double> uncertainties;
}
SGSResults;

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
                         const normalscore &gaussian_samples);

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
                         );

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
                                                );

//Funzione aggiunta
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
                  const double max_extr);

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
template<class M, // mesh attributes
         class V, // vert attributes
         class E, // edge attributes
         class P> // polygon/polyhedra attributes
void singlesGs(const uint n_centers,
               std::vector<point3d> &krigCenter,
               const cinolib::AbstractMesh<M,V,E,P> &mesh,
               std::vector<point3d> &inputData,
               covariance covar,
               bool all_data = false, uint n_input_data = 12, uint n_simulated_data = 6);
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
               std::vector<point3d> &inputData,
               covariance covar, std::default_random_engine &g,
               bool all_data = false, uint n_input_data = 10, uint n_simulated_data = 3);

#endif

#ifndef STATIC_GEOSTATSLIB
#include "sgs.cpp"
#endif

#endif
