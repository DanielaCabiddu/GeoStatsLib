#include <iostream>
#include <vector>
#include <algorithm>
#include <math.h>
#include <random>

using namespace std;


double compute_cdf(vector<double> &z, double value )
{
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

double compute_cdf(vector<double> &z, vector<double> &p, double value )
{
    uint i = 0;
    const double p_step = 1/z.size();
    uint index = 0;
    double cdf = 0.0;
    if (value > z.at(z.size()-1))
    {
        cdf = 1;
        return cdf;
    }
    else
    {
        while (z.at(i) <= value)
        {

            cdf = cdf + p.at(i);
            i = i + 1;
        }
        return cdf;
    }

}

vector<double> compute_cdf(vector<double> &z, vector<double> values )
{
    vector<double> result;
    for(double v : values)
    {
        result.push_back( compute_cdf(z,v) );
    }

    return result;
}

vector<double> compute_cdf(vector<double> &z, vector<double> &p, vector<double> values )
{
    vector<double> result;
    for(double v : values)
    {
        result.push_back( compute_cdf(z,p,v) );
    }

    return result;
}


double compute_var(vector<double> &z, vector<double> &p, double mean)
{
    double var = 0;
    for (int i = 0; i< z.size(); i++)
    {
        var = var + (p.at(i)*pow(z[i] - mean, 2));
    }
    return var;
}

double compute_mean(vector<double> &z, vector<double> *p = nullptr)
{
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

double get_sq_differences_bv(vector<double> v1, vector<double> v2)
{
    if( ! v1.size() == v2.size() ){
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

double obj_function(vector<double> &zt, vector<double> &z, vector<double> &p)
{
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

///
/// \brief hist_smooth
/// \param data
/// \param z
/// \param p
///


void hist_smooth(std::vector<double> data, std::vector<double> &z, std::vector<double> &p)
{
    double min = *min_element(data.begin(),data.end());
    double max = *max_element(data.begin(),data.end());
    min = 5;
    max = 20;
    double step = (max - min) / 100;
    double p_step = 1.0 /100.0;


    p.clear();
    p.resize(100,p_step);
    z.clear();
    z.resize(100,min);



    for(uint i=1; i < z.size(); i++)
    {
        z.at(i) = z.at(i - 1) + step;
    }

    double target = obj_function(data,z,p);

    uint max_iter = 40000;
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

int main()
{
    vector<double> data(38);
    vector<double> p,z;

    std::default_random_engine generator;

    std::uniform_real_distribution<double> f_distribution(5.0,20.0);

    for(int i=0; i < data.size(); i++)
        data.at(i) = f_distribution(generator);

    hist_smooth(data,z,p);


    return 0;
}
