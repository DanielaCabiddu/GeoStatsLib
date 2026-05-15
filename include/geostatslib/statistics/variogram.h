#ifndef VARIOGRAM_H
#define VARIOGRAM_H

#include <string>
#include <vector>
#include <limits>
#include <cmath>

using namespace std;

enum variogram_type : int {
    GAUSSIAN,
    LINEAR,
    EXPONENTIAL,
    SPHERIC,
    DEFAULT
};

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
    double sill = 0.0;
    double range = 0.0;
    double range_min = 0.0;
    double range_max = 0.0;
    double anisotropy_ratio = 1.0;
    double azimuth = 0.0;
    string type;

    double get_degrees(double rad) const
    {
        const double halfC = M_PI / 180;

        return rad / halfC;
    }

    double get_radians(double deg) const
    {
        const double halfC = M_PI / 180;

        return deg * halfC;
    }

    void set_range(double r)
    {
        range_min = range_max = range = r;
        anisotropy_ratio = 1.0;
    }

    void set_range(double r_min, double r_max)
    {
        range_min = r_min;
        range_max = r_max;
        range = r_max;
        anisotropy_ratio = (r_max > 0.0) ? (r_min / r_max) : 1.0;
    }

    void set_azimuth(double a_deg)
    {
        azimuth = get_radians(a_deg);
    }

    double get_range(double azmth_rad) const
    {
        double bck_rotation = azmth_rad - azimuth;

        double x = range_max * cos(bck_rotation);
        double y = range_min * sin(bck_rotation);

        return sqrt((x * x) + (y * y));
    }

    double get_maxrange() const { return range_max; }

    double get_azimuth() const
    {
        return get_degrees(azimuth);
    }

} variogram_structure;

typedef struct {

public:
    double nugget = 0.0;
    double sill = 1.0;
    double range = 0.0;
    double range_min = 0.0;
    double range_max = 0.0;
    double azimuth = 0.0;
    string type;
    vector<variogram_structure> structures;

    double get_degrees(double rad) const
    {
        const double halfC = M_PI / 180;

        return rad / halfC;
    }

    double get_radians(double deg) const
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
        range = r_max;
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

    bool has_nested_structures() const
    {
        return !structures.empty();
    }

    double total_partial_sill() const
    {
        if (structures.empty())
            return sill;

        double total = 0.0;
        for (size_t i = 0; i < structures.size(); ++i)
            total += structures.at(i).sill;

        return total;
    }

    double total_sill() const
    {
        return nugget + total_partial_sill();
    }

    void clear_structures()
    {
        structures.clear();
    }

    void add_structure(const string &model_type,
                       const double partial_sill,
                       const double major_range,
                       const double anisotropy_ratio_value = 1.0,
                       const double azimuth_deg = 0.0)
    {
        variogram_structure component;
        const double ratio = (anisotropy_ratio_value > 0.0) ? anisotropy_ratio_value : 1.0;
        const double max_component_range = (major_range > 0.0) ? major_range : 0.0;

        component.sill = partial_sill;
        component.type = model_type;
        component.set_range(max_component_range * ratio, max_component_range);
        component.set_azimuth(azimuth_deg);

        structures.push_back(component);
        sync_legacy_fields();
    }

    void sync_legacy_fields()
    {
        if (structures.empty())
            return;

        sill = 0.0;
        size_t dominant_index = 0;

        for (size_t i = 0; i < structures.size(); ++i)
        {
            sill += structures.at(i).sill;
            if (structures.at(i).sill > structures.at(dominant_index).sill)
                dominant_index = i;
        }

        const variogram_structure &dominant = structures.at(dominant_index);
        range = dominant.range;
        range_min = dominant.range_min;
        range_max = dominant.range_max;
        azimuth = dominant.azimuth;
        type = dominant.type;
    }

    double get_maxrange () const
    {
        if (structures.empty())
            return this->range_max;

        double max_range_value = 0.0;
        for (size_t i = 0; i < structures.size(); ++i)
        {
            if (structures.at(i).range_max > max_range_value)
                max_range_value = structures.at(i).range_max;
        }

        return max_range_value;
    }

    double get_azimuth () const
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

// Advanced nested fitting API used to replace fitvario calls in MUSE main.
variogram fit_variogram_nested_auto(const exp_variog &ev,
                                    const double &range_precision,
                                    const double &nugget_precision,
                                    bool is_print = false,
                                    const uint nested_structure_count = 0);

variogram fit_variogram_nested_fixed_model(const exp_variog &ev,
                                           const double &range_precision,
                                           const double &nugget_precision,
                                           variogram_type model_type,
                                           bool is_print = false,
                                           const uint nested_structure_count = 0);

variogram fit_variogram_nested_fixed_nugget(const exp_variog &ev,
                                            const double &range_precision,
                                            const double &nugget,
                                            bool is_print = false,
                                            const uint nested_structure_count = 0);

variogram fit_variogram_nested_fixed_model_nugget(const exp_variog &ev,
                                                  const double &range_precision,
                                                  variogram_type model_type,
                                                  const double &nugget,
                                                  bool is_print = false,
                                                  const uint nested_structure_count = 0);

vector<variogram> fit_directional_variogram_nested_fixed_model_nugget(const std::vector<exp_variog> &dev,
                                                                       const std::vector<double> &directions,
                                                                       const double &range_precision,
                                                                       variogram_type model_type,
                                                                       const double &nugget,
                                                                       bool is_print = false,
                                                                       const uint nested_structure_count = 2);

vector<variogram> fit_directional_variogram_nested_fixed_nugget(const std::vector<exp_variog> &dev,
                                                                const std::vector<double> &directions,
                                                                const double &degree_tolerance,
                                                                const double &range_precision,
                                                                const double &nugget,
                                                                bool is_print = false,
                                                                const uint nested_structure_count = 2);

vector<variogram> fit_directional_variogram_nested_model_weighted(const std::vector<exp_variog> &dev,
                                                                  const std::vector<double> &directions,
                                                                  const double &degree_tolerance,
                                                                  const double &range_precision,
                                                                  const double &nugget_precision,
                                                                  variogram_type model_type,
                                                                  const std::vector<double> &weight,
                                                                  bool is_print = false,
                                                                  const uint nested_structure_count = 2);

vector<variogram> fit_directional_variogram_nested_auto_weighted(const std::vector<exp_variog> &dev,
                                                                 const std::vector<double> &directions,
                                                                 const double &degree_tolerance,
                                                                 const double &range_precision,
                                                                 const double &nugget_precision,
                                                                 const std::vector<double> &weight,
                                                                 bool is_print = false,
                                                                 const uint nested_structure_count = 2);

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
