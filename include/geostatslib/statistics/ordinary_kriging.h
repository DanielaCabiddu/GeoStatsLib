#ifndef OK_H
#define OK_H

#include "data_structures.h"

#ifdef GEOSTATSLIB_USES_ARMADILLO
#include <armadillo>
using namespace arma;
#endif

#include <pcl/point_types.h>
#include <pcl/point_cloud.h>
#include <pcl/kdtree/kdtree_flann.h>

#include "utils/kdtree.h"
#include "utils/point.h"

#include <vector>

typedef struct
{
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    double val = 0.0;
}
InputData;

typedef point<double, 3,1> point3d;
typedef kdtree<double, 3,1> tree3d;

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

#if defined(GEOSTATSLIB_USES_PCL) && defined(GEOSTATSLIB_USES_ARMADILLO)

void ordinary_kriging(const uint n_centers,
                      std::vector<point3d> &krigCenter,
                      std::vector<point3d> &inputData,
                      covariance covar,
                      std::vector<double> &variance,
                      bool all_data = false, uint n_input_data = 10);   //without pcl

void ordinary_kriging(const uint n_centers,
                      std::vector<point3d> &krigCenter,
                      pcl::PointCloud<point3d>::Ptr &inputData,
                      covariance covar,
                      std::vector<double> &variance,
                      bool all_data = false, uint n_input_data = 10); //ordinary kriging returning the variances in the same order of krigCenter


void ordinary_kriging(const uint n_centers,
                      std::vector<pcl::PointXYZI> &krigCenter,
                      pcl::PointCloud<pcl::PointXYZI>::Ptr &inputData,
                      covariance covar,
                      bool all_data = false, uint n_input_data = 10);

void ordinary_kriging(const uint n_centers,
                      std::vector<pcl::PointXYZI> &krigCenter,
                      pcl::PointCloud<pcl::PointXYZI>::Ptr &inputData,
                      covariance covar,
                      std::vector<double> &variance,
                      bool all_data = false, uint n_input_data = 10); //ordinary kriging returning the variances in the same order of krigCenter


vec build_D(const pcl::PointCloud<pcl::PointXYZI> &list, const pcl::PointXYZI &ptbe, const covariance &covar) ; //pcl
vec build_D(const std::vector<point3d> &list, const point3d &ptbe, const covariance &covar); // without pcl

mat build_C(const pcl::PointCloud<pcl::PointXYZI> &list, covariance& covar);
mat build_C(const std::vector<point3d> & list, covariance &covar); //without pcl


double OK_combiner(const vec &pesi, const pcl::PointCloud<pcl::PointXYZI> &list);
double OK_combiner(mat C, mat Ci, vec D, const pcl::PointCloud<pcl::PointXYZI> &list);
double OK_combiner(const vec &pesi, std::vector<point3d> &list); //without pcl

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
double dist(const point3d &P2, const point3d &P1);

#endif

#ifndef STATIC_GEOSTATSLIB
#include "ordinary_kriging.cpp"
#endif

#endif
