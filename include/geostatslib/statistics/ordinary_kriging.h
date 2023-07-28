#ifndef OK_H
#define OK_H

#include "data_structures.h"

#ifdef GEOSTATSLIB_USES_ARMADILLO
#include <armadillo>
using namespace arma;
#endif


#ifdef GEOSTATSLIB_USES_PCL
#include <pcl/point_types.h>
#include <pcl/point_cloud.h>
#include <pcl/kdtree/kdtree_flann.h>
#endif

//#ifndef GEOSTATSLIB_USES_PCL
//#include "utils/kdtree.h"
//#include "utils/point.h"
//#endif
#ifndef GEOSTATSLIB_USES_PCL
//typedef point__<double,3,1> point3d;
//typedef kdtree<double,3,1> tree3d;
#include <utils/geom_utils.h>
#endif

#include <vector>

typedef struct
{
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    double val = 0.0;
}
InputData;



//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

#if defined(GEOSTATSLIB_USES_PCL) && defined(GEOSTATSLIB_USES_ARMADILLO)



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

mat build_C(const pcl::PointCloud<pcl::PointXYZI> &list, covariance& covar);



double OK_combiner(const vec &pesi, const pcl::PointCloud<pcl::PointXYZI> &list);
double OK_combiner(mat C, mat Ci, vec D, const pcl::PointCloud<pcl::PointXYZI> &list);


vec solveTria(mat C, vec D, int neq);

#endif

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


#ifdef GEOSTATSLIB_USES_ARMADILLO

double OK_variance(const vec &pesi, const vec &D, double cov0 = 1);

#endif

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

#ifdef GEOSTATSLIB_USES_PCL

pcl::PointCloud<pcl::PointXYZI>::Ptr kdtree_XYZI(const pcl::KdTreeFLANN<pcl::PointXYZI> &kdtree, pcl::PointCloud<pcl::PointXYZI>::Ptr cloud, int K, const pcl::PointXYZI &center_OK);
double dist(const pcl::PointXYZI &P2, const pcl::PointXYZI &P1);


#endif

#ifndef GEOSTATSLIB_USES_PCL
double dist(const point3d &P2, const point3d &P1);

mat build_C(const std::vector<point3d> & list, covariance &covar); //without pcl
vec build_D(const std::vector<point3d> &list, const point3d &ptbe, const covariance &covar); // without pcl
bool check_coherence(arma::vec &pesi, const arma::vec &D);


double OK_combiner(const vec &pesi, std::vector<point3d> &list); //without pcl
void ordinary_kriging(const uint n_centers,
                      std::vector<point3d> &krigCenter,
                      std::vector<point3d> &inputData,
                      covariance covar, double max_search_radii,
                      uint n_input_data = 10, bool all_data = false);   //without pcl

void ordinary_kriging(const uint n_centers, std::vector<point3d> &krigCenter, std::vector<point3d> &inputData,
                      covariance covar, std::vector<double> &variance,
                      double max_search_radii,
                      uint n_input_data = 10, bool all_data = false);

bool compute_ordinary_kriging(const point3d &p,std::vector<point3d> nearest, covariance &covar, double &estimate, double &kr_variance);

#endif
#ifdef GEOSTATSLIB_USES_PCL
void ordinary_kriging(const uint n_centers,
                      std::vector<pcl::PointXYZI> &krigCenter,
                      std::vector<pcl::PointXYZI> &inputData,
                      covariance covar,
                      std::vector<double> &variance,
                      bool all_data = false, uint n_input_data = 10); //ordinary kriging returning the variances in the same order of krigCenter


#endif

#ifndef STATIC_GEOSTATSLIB
#include "ordinary_kriging.cpp"
#endif

#endif
