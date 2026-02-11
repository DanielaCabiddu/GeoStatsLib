#ifndef VARIOGRAM_H
#define VARIOGRAM_H

#include <string>
#include <vector>
#include <limits>
#include <cmath>

using namespace std;

typedef struct {

    vector<uint> N;
    vector<double> h;
    vector<double> gamma;

} exp_variog;

typedef struct {

    vector<uint> N;
    vector<double> h;
    vector<double> cov;

} exp_covar;

typedef struct {

    vector<vector<uint>> N;
    vector<vector<double>> h;
    vector<vector<double>> gamma;

} dir_exp_variog;

typedef struct {

public:
    double nugget = 0.0;
    double sill = 1.0;
    double range = 0.0;
    double range_min = 0.0;
    double range_max = 0.0;
    double azimuth = 0.0;
    string type;

    double get_degrees( double rad)
    {
        const double halfC = M_PI / 180;

        return rad / halfC;
    }

    double get_radians( double deg)
    {
        const double halfC = M_PI / 180;

        return deg * halfC;
    }

    void set_range(double r){
        range_min = range_max = range = r;
    }

    void set_range(double r_min, double r_max){
        range_min = r_min;
        range_max = r_max;
    }

    void set_azimuth(double a_deg)
    {

        azimuth = get_radians( a_deg );
    }

    double get_range (double azmth_rad) const
    {
        double bck_rotation = azmth_rad - azimuth;

        double x = range_max * cos(bck_rotation);
        double y = range_min * sin(bck_rotation);


        return sqrt((x * x) + (y * y));
    }

    double get_maxrange () const { return this->range_max; }

    double get_azimuth ()
    {
        return get_degrees( azimuth );
    }


} variogram;

exp_covar experimental_covariance(const vector<double> & values,
                                  const vector<double> & coord_x,
                                  const vector<double> & coord_y,
                                  const vector<double> & coord_z);


exp_variog experimental_variogram(const vector<double> & values,
                                      const vector<double> & coord_x,
                                      const vector<double> & coord_y,
                                      const vector<double> & coord_z);
                                      
exp_variog experimental_variogram_memory_optimization(const vector<double> & values,
                                  const vector<double> & coord_x,
                                  const vector<double> & coord_y,
                                  const vector<double> & coord_z,
                                  const uint n_points);

exp_variog experimental_variogram_with_variable_lag(const vector<double> & values,
                                                    const vector<double> & coord_x,
                                                    const vector<double> & coord_y,
                                                    const vector<double> & coord_z,
                                                    const double & percent = 10);

exp_variog experimental_variogram_with_variable_lag_setSeq(const vector<double> & values,
                                                           const vector<double> & coord_x,
                                                           const vector<double> & coord_y,
                                                           const vector<double> & coord_z,
                                                           const double & percent,
                                                           const uint & setSeq=15);

dir_exp_variog directional_experimental_variogram_2D(const vector<double> & values,
                                              const vector<double> & coord_x,
                                              const vector<double> & coord_y,
                                              //const vector<double> & coord_z,
                                              uint  n_directions,
                                              const double & degree_step, const double & degree_tolerance);

exp_variog experimental_variogram_with_variable_lag_geodetic_distance(const vector<double> & values,
                                                                      const double & percent,
                                                                      const vector<double> &geodetic_distance);

exp_variog clean_experimental_variogram (const exp_variog &ev, const uint min_npoints);

variogram fit_variogram(const exp_variog & ev);

variogram fit_variogram2(const exp_variog & ev);

variogram fit_variogram3(const exp_variog & ev, const double &range_precision);

variogram fit_variogram3(const exp_variog & ev, const double &range_precision, const double &gradient_weight);

variogram fit_covariance_model(const exp_variog &ev);

double fit_covariance_at_h(const exp_covar &ec , double h);

vector<variogram> fit_directional_variogram(const dir_exp_variog &dev,
                                            const double & degree_step, const double & degree_tolerance,
                                            const double &range_precision);
                                            
double give_gamma_from_lag(const variogram & v, const double & h);

double give_cov_from_lag(const variogram & v, const double & h);


#ifndef STATIC_GEOSTATSLIB
#include "variogram.cpp"
#endif

#endif // VARIOGRAM_H
