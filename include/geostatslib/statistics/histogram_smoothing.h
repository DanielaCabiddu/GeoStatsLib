#ifndef HISTOGRAM_SMOOTHING_H
#define HISTOGRAM_SMOOTHING_H

#include <iostream>
#include <vector>
#include <algorithm>
#include <math.h>
#include <random>

using namespace std;

struct HistSmoothOptions
{
    double zmin = 0.0;
    double zmax = 0.0;
    uint num_elements = 100;
    uint max_iterations = 10000;
    int ltail = 2;
    int utail = 2;
    double ltpar = 1.0;
    double utpar = 1.5;
    bool preserve_moments = true;
};


double compute_cdf(vector<double> &z, double value );

double compute_cdf(vector<double> &z, vector<double> &p, double value );

vector<double> compute_cdf(vector<double> &z, vector<double> values );

vector<double> compute_cdf(vector<double> &z, vector<double> &p, vector<double> values );

double compute_var(vector<double> &z, vector<double> &p, double mean);

double compute_mean(vector<double> &z, vector<double> *p = nullptr);

double get_sq_differences_bv(vector<double> v1, vector<double> v2);

///
/// \brief obj_function
/// \param zt
/// \param z
/// \param p
/// \return
///

double obj_function(vector<double> &zt, vector<double> &z, vector<double> &p);
double obj_function(vector<double> &zt, vector<double> &weight, vector<double> &z, vector<double> &p);


///
/// \brief hist_smooth
/// \abstract
/// \param data the input vector with original data
/// \param z    the smoothed data vector
/// \param p    the smoothed distribution (probability)
/// \param num_element  the number of elements desired in the smoothed distribution
///


void hist_smooth(std::vector<double> data, std::vector<double> &z, std::vector<double> &p, uint num_elements=100);

vector<double> hist_smooth(std::vector<double> data,
                           std::vector<double> weight,
                           std::vector<double> &z,
                           std::vector<double> &p,
                           const HistSmoothOptions &options);

///
/// \brief hist_smooth
/// \param data
/// \param weight
/// \param z
/// \param p
/// \param min
/// \param max
/// \param num_elements
/// \param max_iterations
/// \return
///

vector<double> hist_smooth(std::vector<double> data, std::vector<double> weight, std::vector<double> &z, std::vector<double> &p,
                 double min, double max, uint num_elements=100, uint max_iterations = 10000);


#ifndef STATIC_GEOSTATSLIB
#include "histogram_smoothing.cpp"
#endif

#endif // HISTOGRAM_SMOOTHING_H
