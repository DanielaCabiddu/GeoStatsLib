#include "histogram_smoothing.h"
#include <chrono>
#include "stats.h"
#include <numeric>
#include <limits>

// This file contains various statistical methods for histogram smoothing, including CDF computations and objective functions.

namespace
{
struct WeightedSample
{
    double value;
    double weight;
};

static inline double clamp_probability(const double p)
{
    const double eps = 1e-10;
    if (p < eps) return eps;
    if (p > 1.0 - eps) return 1.0 - eps;
    return p;
}

static inline void normalize_weights(vector<double> &w)
{
    if (w.empty()) return;

    double sumw = 0.0;
    for (double &x : w)
    {
        if (x < 0.0) x = 0.0;
        sumw += x;
    }

    if (sumw <= 0.0)
    {
        const double u = 1.0 / static_cast<double>(w.size());
        for (double &x : w) x = u;
        return;
    }

    for (double &x : w) x /= sumw;
}

static inline vector<WeightedSample> sort_weighted_samples(const vector<double> &data, vector<double> w)
{
    normalize_weights(w);

    vector<WeightedSample> s(data.size());
    for (size_t i = 0; i < data.size(); ++i)
        s[i] = {data[i], w[i]};

    std::sort(s.begin(), s.end(), [](const WeightedSample &a, const WeightedSample &b)
    {
        return a.value < b.value;
    });

    return s;
}

static inline void compute_plotting_positions(const vector<WeightedSample> &s,
                                              vector<double> &x_sorted,
                                              vector<double> &p_sorted,
                                              double &target_mean,
                                              double &target_var)
{
    x_sorted.resize(s.size());
    p_sorted.resize(s.size());

    double cum = 0.0;
    target_mean = 0.0;

    for (size_t i = 0; i < s.size(); ++i)
    {
        const double old_cum = cum;
        cum += s[i].weight;

        x_sorted[i] = s[i].value;
        p_sorted[i] = clamp_probability(0.5 * (old_cum + cum));
        target_mean += s[i].value * s[i].weight;
    }

    target_var = 0.0;
    for (size_t i = 0; i < s.size(); ++i)
    {
        const double d = s[i].value - target_mean;
        target_var += s[i].weight * d * d;
    }
}

static inline double linear_interp(double x0, double y0, double x1, double y1, double x)
{
    if (x1 <= x0) return y0;
    const double t = (x - x0) / (x1 - x0);
    return y0 + t * (y1 - y0);
}

static inline double empirical_body_cdf(const vector<double> &x_sorted,
                                        const vector<double> &p_sorted,
                                        const double x)
{
    if (x <= x_sorted.front()) return p_sorted.front();
    if (x >= x_sorted.back()) return p_sorted.back();

    auto it = std::upper_bound(x_sorted.begin(), x_sorted.end(), x);
    size_t hi = static_cast<size_t>(std::distance(x_sorted.begin(), it));
    size_t lo = hi - 1;

    return linear_interp(x_sorted[lo], p_sorted[lo], x_sorted[hi], p_sorted[hi], x);
}

static inline double gslib_tail_cdf(const double x,
                                    const vector<double> &x_sorted,
                                    const vector<double> &p_sorted,
                                    const HistSmoothOptions &opt)
{
    const double xmin = x_sorted.front();
    const double xmax = x_sorted.back();
    const double pmin = p_sorted.front();
    const double pmax = p_sorted.back();

    if (x <= xmin)
    {
        const double zmin = std::min(opt.zmin, xmin);
        if (xmin <= zmin) return 0.0;

        double t = (x - zmin) / (xmin - zmin);
        if (t < 0.0) t = 0.0;
        if (t > 1.0) t = 1.0;

        if (opt.ltail == 1)
            return pmin * t;

        const double ltpar = std::max(0.05, opt.ltpar);
        return pmin * std::pow(t, ltpar);
    }

    if (x >= xmax)
    {
        const double zmax = std::max(opt.zmax, xmax);
        if (zmax <= xmax) return 1.0;

        double t = (zmax - x) / (zmax - xmax);
        if (t < 0.0) t = 0.0;
        if (t > 1.0) t = 1.0;

        const double exceed0 = std::max(0.0, 1.0 - pmax);

        if (opt.utail == 1)
            return 1.0 - exceed0 * t;

        const double utpar = std::max(0.05, opt.utpar);
        return 1.0 - exceed0 * std::pow(t, utpar);
    }

    return empirical_body_cdf(x_sorted, p_sorted, x);
}

static inline void enforce_monotone_cdf(vector<double> &cdf)
{
    if (cdf.empty()) return;

    cdf.front() = clamp_probability(cdf.front());
    for (size_t i = 1; i < cdf.size(); ++i)
    {
        cdf[i] = std::max(cdf[i], cdf[i - 1]);
        cdf[i] = clamp_probability(cdf[i]);
    }

    cdf.back() = clamp_probability(cdf.back());
}

static inline void moment_match_z_grid(vector<double> &z,
                                       const vector<double> &cdf,
                                       const double target_mean,
                                       const double target_var,
                                       const double zmin,
                                       const double zmax)
{
    if (z.size() < 2 || cdf.size() != z.size()) return;

    vector<double> prob(z.size(), 0.0);
    prob[0] = cdf[0];
    for (size_t i = 1; i < z.size(); ++i)
        prob[i] = std::max(0.0, cdf[i] - cdf[i - 1]);

    double mass = std::accumulate(prob.begin(), prob.end(), 0.0);
    if (mass <= 0.0) return;
    for (double &q : prob) q /= mass;

    double mu = 0.0;
    for (size_t i = 0; i < z.size(); ++i) mu += z[i] * prob[i];

    double var = 0.0;
    for (size_t i = 0; i < z.size(); ++i)
    {
        const double d = z[i] - mu;
        var += prob[i] * d * d;
    }

    if (var <= 1e-16) return;

    const double scale = std::sqrt(std::max(0.0, target_var) / var);
    const double shift = target_mean - scale * mu;

    for (size_t i = 0; i < z.size(); ++i)
    {
        z[i] = scale * z[i] + shift;
        if (z[i] < zmin) z[i] = zmin;
        if (z[i] > zmax) z[i] = zmax;
    }

    for (size_t i = 1; i < z.size(); ++i)
        if (z[i] < z[i - 1])
            z[i] = z[i - 1];
}
}

double compute_cdf(vector<double> &z, double value )
{
    // Sort the data and accumulate probabilities until the value threshold is reached
    uint i = 0;
    const double p = 1/z.size();
    uint index = 0;
    double cdf = 0.0;
    sort(z.begin(),z.end());
    if (value > z.at(z.size()-1))
    {
        cdf = 1;
        return cdf;
    }
    else
    {
        while (z.at(i) <= value)
        {

            cdf = cdf + p;
            i = i + 1;
        }
        return cdf;
    }

}

// Overloaded function that computes the CDF using explicit probability weights
double compute_cdf(vector<double> &z, vector<double> &p, double value )
{
    // Sort both data and corresponding probabilities, then sum up weights up to the threshold
    uint i = 0;

    uint index = 0;
    double cdf = 0.0;

    vector<double> z_sorted(z.size());
    vector<double> p_sorted(z.size());


    vector<int> index_order = order(z);

    int j=0;
    for(int i:index_order)
    {
        z_sorted.at(i) = z.at(j);
        p_sorted.at(i) = p.at(j);
        j++;
    }


    if (value > z_sorted.at(z.size()-1))
    {
        cdf = 1;
        return cdf;
    }
    else
    {
        while (z_sorted.at(i) <= value)
        {

            cdf = cdf + p_sorted.at(i);
            i = i + 1;
        }
        return cdf;
    }

}

// Function that returns a vector of CDFs for multiple input values (uniform probabilities)
vector<double> compute_cdf(vector<double> &z, vector<double> values )
{
    // Loop through the given values and compute the CDF for each one
    vector<double> result;
    for(double v : values)
    {
        result.push_back( compute_cdf(z,v) );
    }

    return result;
}

// Overloaded function that returns a vector of CDFs for multiple values, using weights
vector<double> compute_cdf(vector<double> &z, vector<double> &p, vector<double> values )
{
    // Loop through the given values and compute the CDF with weighted probabilities
    vector<double> result;
    for(double v : values)
    {
        result.push_back( compute_cdf(z,p,v) );
    }

    return result;
}

// Computes variance based on weighted or unweighted data
double compute_var(vector<double> &z, vector<double> &p, double mean)
{
    // Sum of squared deviations from the mean, scaled by probability
    double var = 0;
    for (int i = 0; i< z.size(); i++)
    {
        var = var + (p.at(i)*pow(z[i] - mean, 2));
    }
    return var;
}

// Computes mean; handles both standard mean and weighted mean
double compute_mean(vector<double> &z, vector<double> *p)
{
    // Either compute the weighted sum or the simple average of the data
    double mean = 0;
    if(p != nullptr){

        for(int i = 0; i < z.size(); i++)
        {
            mean = mean + (z.at(i)*p->at(i));
        }
    }
    else
    {
        for(int i = 0; i < z.size(); i++)
        {
            mean = mean + (z.at(i));
        }

        mean = mean/z.size();
    }
    return mean;
}

// Computes the sum of squared differences between two vectors of the same size
double get_sq_differences_bv(vector<double> v1, vector<double> v2)
{
    // Verify length match and accumulate squared differences
    if( !(v1.size() == v2.size()) ){
        cerr<<"ERROR - different vectors size - can not compute difference element by element";
        exit(999);
    }
    vector <double> results(v1.size());
    for(int j=0; j<v1.size(); j++)
    {
        results.at(j) = pow(v1.at(j) - v2.at(j), 2);
    }
    return std::accumulate(results.begin(), results.end(),0);

}

// Objective function that compares the CDFs and means of two distributions
double obj_function(vector<double> &zt, vector<double> &z, vector<double> &p)
{
    // Generates quantiles, computes differences in CDF and mean, then returns a combined score
    double min = *min_element(zt.begin(),zt.end());
    double max = *max_element(zt.begin(),zt.end());

    vector<double> step_q(10);
    step_q.at(0) = min + ((max - min)/(step_q.size()+1));
    for(uint i = 1; i< step_q.size(); i++)
    {
        step_q.at(i) = step_q.at(i-1) + ((max - min)/(step_q.size()+1));
    }

    vector<double> qt         = compute_cdf(zt, step_q);

    vector<double> initial_qi = compute_cdf(z,p, step_q);

    double initial_av         = compute_mean(z, &p);
    double at                 = compute_mean(zt);
    double da                 = pow(initial_av - at, 2);
    double dq                 = get_sq_differences_bv(initial_qi,qt);

    //double      dv = np.sqrt(abs(compute_var(zi,pi,initial_av) - np.var(target)));

    return (2*dq) + da;
}

// Overloaded objective function allowing a weight vector for the target data
double obj_function(vector<double> &zt, vector<double> &weight, vector<double> &z, vector<double> &p)
{
    // Similar to the previous function but uses a custom weight to compute the target CDF and mean
    double min = *min_element(zt.begin(),zt.end());
    double max = *max_element(zt.begin(),zt.end());

    vector<double> step_q(10);
    step_q.at(0) = min + ((max - min)/(step_q.size()+1));
    for(uint i = 1; i< step_q.size(); i++)
    {
        step_q.at(i) = step_q.at(i-1) + ((max - min)/(step_q.size()+1));
    }

    vector<double> qt         = compute_cdf(zt,weight, step_q);

    vector<double> initial_qi = compute_cdf(z,p, step_q);

    double initial_av         = compute_mean(z, &p);
    double at                 = compute_mean(zt, &weight);
    double da                 = pow(initial_av - at, 2);
    double dq                 = get_sq_differences_bv(initial_qi,qt);

    //double      dv = np.sqrt(abs(compute_var(zi,pi,initial_av) - np.var(target)));

    return (2*dq) + da;
}

///
/// \brief hist_smooth
/// \param data
/// \param z
/// \param p
/// \param num_elements
/// \abstract
///

// Main histogram smoothing function that tries to adjust probabilities to fit the data distribution
void hist_smooth(std::vector<double> data, std::vector<double> &z, std::vector<double> &p, uint num_elements)
{
    vector<double> weight(data.size(), data.empty() ? 0.0 : 1.0 / static_cast<double>(data.size()));
    HistSmoothOptions options;
    if (!data.empty())
    {
        options.zmin = *std::min_element(data.begin(), data.end());
        options.zmax = *std::max_element(data.begin(), data.end());
    }
    options.num_elements = num_elements;
    options.max_iterations = 20000;

    (void)hist_smooth(data, weight, z, p, options);

    if (!p.empty())
    {
        vector<double> cdf(p.size(), 0.0);
        cdf[0] = p[0];
        for (size_t i = 1; i < p.size(); ++i) cdf[i] = cdf[i - 1] + p[i];

        if (cdf.back() > 0.0)
            for (size_t i = 0; i < p.size(); ++i)
                p[i] = cdf[i] / cdf.back();
    }


}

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
///

// Overloaded histogram smoothing function that supports a custom weight vector and iteration limit
/**
 * @brief Smooths a histogram using a weighted target distribution and iterative refinement.
 *
 * This function refines the probability distribution with respect to the weighted target,
 * updating until the maximum number of iterations or convergence is reached.
 *
 * @param data A vector of doubles representing the data to be smoothed.
 * @param weight A vector of doubles representing the weights associated with the data.
 * @param z A reference to a vector of doubles that will be filled with the bin centers.
 * @param p A reference to a vector of doubles that will be filled with the probability distribution.
 * @param min The minimum value of the data range.
 * @param max The maximum value of the data range.
 * @param num_elements The number of elements (bins) in the histogram.
 * @param max_iterations The maximum number of iterations for the refinement process.
 * @return A vector of doubles representing the smoothed histogram values.
 */
vector<double> hist_smooth(std::vector<double> data, std::vector<double> weight, std::vector<double> &z, std::vector<double> &p,
                           double min,double max, uint num_elements, uint max_iterations)
{
    HistSmoothOptions options;
    options.zmin = min;
    options.zmax = max;
    options.num_elements = num_elements;
    options.max_iterations = max_iterations;
    return hist_smooth(data, weight, z, p, options);
}

vector<double> hist_smooth(std::vector<double> data,
                           std::vector<double> weight,
                           std::vector<double> &z,
                           std::vector<double> &p,
                           const HistSmoothOptions &options)
{
    z.clear();
    p.clear();

    if (data.empty())
        return {};

    if (weight.size() != data.size())
        weight.assign(data.size(), 1.0 / static_cast<double>(data.size()));

    vector<WeightedSample> sorted_samples = sort_weighted_samples(data, weight);

    vector<double> x_sorted;
    vector<double> p_sorted;
    double target_mean = 0.0;
    double target_var = 0.0;
    compute_plotting_positions(sorted_samples, x_sorted, p_sorted, target_mean, target_var);

    HistSmoothOptions opt = options;
    if (opt.num_elements < 3) opt.num_elements = 3;

    const double data_min = x_sorted.front();
    const double data_max = x_sorted.back();
    if (opt.zmin >= opt.zmax)
    {
        opt.zmin = data_min;
        opt.zmax = data_max;
    }

    opt.zmin = std::min(opt.zmin, data_min);
    opt.zmax = std::max(opt.zmax, data_max);

    z.resize(opt.num_elements);
    const double dz = (opt.zmax - opt.zmin) / static_cast<double>(opt.num_elements - 1);
    for (uint i = 0; i < opt.num_elements; ++i)
        z[i] = opt.zmin + static_cast<double>(i) * dz;

    vector<double> cdf_grid(opt.num_elements, 0.0);
    for (uint i = 0; i < opt.num_elements; ++i)
        cdf_grid[i] = gslib_tail_cdf(z[i], x_sorted, p_sorted, opt);

    enforce_monotone_cdf(cdf_grid);

    if (opt.preserve_moments)
    {
        moment_match_z_grid(z, cdf_grid, target_mean, target_var, opt.zmin, opt.zmax);
        for (uint i = 0; i < opt.num_elements; ++i)
            cdf_grid[i] = gslib_tail_cdf(z[i], x_sorted, p_sorted, opt);
        enforce_monotone_cdf(cdf_grid);
    }

    p.resize(opt.num_elements, 0.0);
    p[0] = cdf_grid[0];
    for (size_t i = 1; i < cdf_grid.size(); ++i)
        p[i] = std::max(0.0, cdf_grid[i] - cdf_grid[i - 1]);

    double mass = std::accumulate(p.begin(), p.end(), 0.0);
    if (mass > 0.0)
        for (double &q : p) q /= mass;

    vector<double> smoothed_cdf_sorted(data.size(), 0.5);
    for (size_t i = 0; i < x_sorted.size(); ++i)
    {
        const double xi = x_sorted[i];

        auto it = std::upper_bound(z.begin(), z.end(), xi);
        if (it == z.begin())
        {
            smoothed_cdf_sorted[i] = clamp_probability(cdf_grid.front());
        }
        else if (it == z.end())
        {
            smoothed_cdf_sorted[i] = clamp_probability(cdf_grid.back());
        }
        else
        {
            const size_t hi = static_cast<size_t>(std::distance(z.begin(), it));
            const size_t lo = hi - 1;
            smoothed_cdf_sorted[i] = clamp_probability(
                linear_interp(z[lo], cdf_grid[lo], z[hi], cdf_grid[hi], xi));
        }
    }

    enforce_monotone_cdf(smoothed_cdf_sorted);
    return smoothed_cdf_sorted;
}
