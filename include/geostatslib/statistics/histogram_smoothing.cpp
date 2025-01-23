#include "histogram_smoothing.h"
#include <chrono>
#include "stats.h"

// This file contains various statistical methods for histogram smoothing, including CDF computations and objective functions.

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
    // Iteratively adjust probability values based on random indices to reduce the objective function
    double min = *min_element(data.begin(),data.end());
    double max = *max_element(data.begin(),data.end());

    double step = (max - min) / num_elements;
    double p_step = 1.0 / num_elements;


    p.clear();
    p.resize(100,p_step);
    z.clear();
    z.resize(100,min);



    for(uint i=1; i < z.size(); i++)
    {
        z.at(i) = z.at(i - 1) + step;
    }

    double target = obj_function(data,z,p);

    uint max_iter = 20000;
    uint i = 0;
    std::default_random_engine generator;
    std::uniform_int_distribution<int> i_distribution(0,p.size()-1);
    std::uniform_real_distribution<double> f_distribution(0.0,1.0);

    while (target > 0.009 && i< max_iter)
    {
        uint k = i_distribution(generator);
        uint j = i_distribution(generator);
        double pk = p[k];
        double pj = p[j];

        double prand = f_distribution(generator);
        if (pk < pj)
            prand = 0.1 * prand * pk;
        else
            prand = 0.1 * prand * pj;

        p[k] = p.at(k) + prand;
        p[j] = p.at(j) - prand;

        double obj = obj_function(data,z,p);
        if  (target <= obj)
        {
            p.at(k) = pk;
            p.at(j) = pj;
        }
        else
        {
            target = obj;

        }
        i=i+1;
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
    // Refine the probability distribution with respect to the weighted target, updating until max iterations or convergence
    unsigned seed1 = std::chrono::system_clock::now().time_since_epoch().count();

    num_elements += 2;

    vector<double> c(num_elements,0);
    double step = (max - min) / (num_elements-1);
    double p_step = 1.0 / num_elements;


    p.clear();
    p.resize(num_elements,p_step);

    z.clear();
    z.resize(num_elements,min);



    for(uint i=1; i < z.size(); i++)
    {
        z.at(i) = z.at(i - 1) + step;
    }


    double target = obj_function(data,weight,z,p);

    uint max_iter = max_iterations;
    uint iter = 0;
    std::default_random_engine generator(seed1);
    std::uniform_int_distribution<int> i_distribution(0,p.size()-1);
    std::uniform_real_distribution<double> f_distribution(0.0,1.0);
    try
    {
        while (iter< max_iter)
        {
            uint k = i_distribution(generator);
            uint j = i_distribution(generator);
            double pk = p[k];
            double pj = p[j];

            double prand = f_distribution(generator);
            if (pk < pj)
                prand = 0.1 * prand * pk;
            else
                prand = 0.1 * prand * pj;

            p[k] = p.at(k) + prand;
            p[j] = p.at(j) - prand;

            double obj = obj_function(data,weight,z,p);
            if  (target <= obj)
            {
                p.at(k) = pk;
                p.at(j) = pj;
            }
            else
            {


                target = obj;
                //std::cout<<"Target: "<<target<<" iterations: "<<i<<endl;
            }
            iter=iter+1;
        }

        c.at(0) = 0;//p.at(0);
        for(uint i=1; i<p.size();i++)
            c.at(i) = c.at(i-1) + p.at(i);
        c.at(c.size()-1) = 1;
    }
    catch(std::exception e)
    {
        cout<<e.what()<<endl;
    }


    vector<double> return_values(data.size());
    try {
        for(uint i=0; i<data.size(); i++)
        {
            double v=data.at(i);
            uint j=1;
            while(j<z.size()-1 && v > z.at(j) )
            {

                j++;
            }

            return_values.at(i) =  c.at(j) - c.at(j-1) ;
        //    return_values.at(i) = c.at(j-1) + (( v - z.at(j-1) ) / (z.at(j) - z.at(j - 1))) * (c.at(j) - c.at(j-1)) ;
        }
    } catch (std::exception e) {
        cerr<<"histsmth 2 "<<e.what()<<endl;
    }


    return return_values;
}
