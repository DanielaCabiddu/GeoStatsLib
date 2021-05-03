#ifndef SGS_H
#define SGS_H

#include "data_structures.h"

#include <cinolib/meshes/abstract_mesh.h>

#ifdef GEOSTATSLIB_USES_ARMADILLO
#include <armadillo>
using namespace arma;
#endif

#include <pcl/point_types.h>
#include <pcl/point_cloud.h>
#include <pcl/kdtree/kdtree_flann.h>
#include <random>
#include <vector>

typedef struct
{
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    double val = 0.0;
}
InputData;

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
                         const uint max_iters);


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
                  bool all_data = false, uint n_input_data = 10, uint n_simulated_data=6);

  vec build_D(const pcl::PointCloud<pcl::PointXYZI> &list, const pcl::PointXYZI &ptbe, const covariance &covar) ;
  mat build_C(const pcl::PointCloud<pcl::PointXYZI> &list, covariance& covar);

  double OK_combiner(const vec &pesi, const pcl::PointCloud<pcl::PointXYZI> &list);
  double OK_combiner(mat C, mat Ci, vec D, const pcl::PointCloud<pcl::PointXYZI> &list);

  vec solveTria(mat C, vec D, int neq);

#endif

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


#ifdef GEOSTATSLIB_USES_ARMADILLO

    double OK_variance(const vec &pesi, const vec &D);

#endif

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

#ifdef GEOSTATSLIB_USES_PCL

    pcl::PointCloud<pcl::PointXYZI>::Ptr kdtree_XYZI(const pcl::KdTreeFLANN<pcl::PointXYZI> &kdtree, pcl::PointCloud<pcl::PointXYZI>::Ptr cloud, int K, const pcl::PointXYZI &center_OK);
    double dist(const pcl::PointXYZI &P2, const pcl::PointXYZI &P1);

#endif

#ifndef STATIC_GEOSTATSLIB
#include "sgs.cpp"
#endif

#endif
