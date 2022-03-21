#ifndef SGS_H
#define SGS_H

#include "data_structures.h"
#include "simple_kriging.h"
#include "normal_score.h"
#include "hermite_polynomials.h"

#include <cinolib/meshes/abstract_mesh.h>

#ifdef GEOSTATSLIB_USES_ARMADILLO
#define ARMA_DONT_PRINT_ERRORS
#define ARMA_NO_DEBUG
#define ARMA_WARN_LEVEL 0
#include <armadillo>
using namespace arma;
#endif

#ifdef
#include <pcl/point_types.h>
#include <pcl/point_cloud.h>
#include <pcl/kdtree/kdtree_flann.h>
#endif

#include <random>
#include <vector>

#ifndef GEOSTATSLIB_USES_PCL
#include "utils/kdtree.h"
#include "utils/point.h"

typedef point<double, 3,1> point3d;
typedef kdtree<double, 3,1> tree3d;
#endif

typedef struct
{
    std::vector<double> estimates;
    std::vector<double> uncertainties;
}
SGSResults;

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

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

#if defined(GEOSTATSLIB_USES_PCL) && defined(GEOSTATSLIB_USES_ARMADILLO)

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

#if defined(GEOSTATSLIB_USES_ARMADILLO)
void singlesGs(const uint n_centers,
               std::vector<point3d> &krigCenter,
               const cinolib::AbstractMesh<M,V,E,P> &mesh,
               std<point3d> &inputData,
               covariance covar,
               bool all_data, uint n_input_data, uint n_simulated_data)
#endif 

#ifndef STATIC_GEOSTATSLIB
#include "sgs.cpp"
#endif

#endif
