#include "stats.h"

#include "../geostats_inline.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <math.h>
#include <numeric>
#include <random>
#include <vector>

using namespace std;

GEOSTATS_INLINE
    double mean(const vector<double> & values)
{
    double sum = accumulate(values.begin(), values.end(),0.0);
    return sum / values.size();
}

GEOSTATS_INLINE
    double variance(const vector<double> & values)
{
    vector<double> centered(values);
    vector<double> quad(values);

    double media= mean(values);
    for(unsigned int i = 0; i < values.size(); i++)
    {
        centered[i] = values[i] - media;
        quad[i] = centered[i]*centered[i];
    }
    double sum = accumulate(quad.begin(), quad.end(),0.0);
    return sum / (values.size()-1);
}

GEOSTATS_INLINE
    double stdev(const vector<double> & values)
{
    double stand=sqrt(variance(values));

    return stand;
}

GEOSTATS_INLINE
    double median(const vector<double> & values)
{
    double median;

    vector<double> v = values;

    sort(v.begin(), v.end());

    if (v.size() % 2 == 0)
        median= (v[v.size()/2 - 1] + v[v.size()/2]) / 2 ;

    else
        median = v[v.size()/2];

    return median;
}

GEOSTATS_INLINE
    double mean(const vector<double> & values, const vector<double> & weight)
{
    double sum_weight =accumulate(weight.begin(), weight.end(),0.0);
    double sum =0;
    for(uint i=0; i<values.size();i++)
    {
        sum += values.at(i)*weight.at(i);
    }
    return sum / sum_weight;
}

GEOSTATS_INLINE
    void summary(const vector<double> & values)
{
    //cout<<"###################################"<<endl;
    //cout<<"              SUMMARY              "<<endl;
    //cout<<"###################################"<<endl;
    cout<<"N "<<values.size()<<endl;
    cout<<"Media "<<mean(values)<<endl;
    cout<<"Varianza "<<variance(values)<<endl;
    //cout<<"Dev. std "<<stdev(values)<<endl;
    cout<<"Min "<< * min_element(values.begin(),values.end()) <<endl;
    cout<<"Max "<<* max_element(values.begin(),values.end())<<endl;
    cout<<"###################################"<<endl;
}


GEOSTATS_INLINE
    vector<double> normal_random_values_input()
{
    double m;
    double v;
    double n;

    cout<<"Quanti numeri vuoi genererare?"<<endl;
    cin>>n ;
    cout<<"Inserisci la media della distribuzione Normale"<<endl;
    cin>>m ;
    cout<<"Inserisci la varianza della distribuzione Normale"<<endl;
    cin>>v ;

    default_random_engine generator;
    normal_distribution<double> distribution(m,v);

    vector<double> x;
    for (int i=0; i<n; ++i) {
        double number = distribution(generator);
        x.push_back(number);
        cout<<number<<endl;
    }
    return x;
}



GEOSTATS_INLINE
    vector<double> normal_random_values(const int &n, const double &m, const double &v)
{
    default_random_engine generator;
    normal_distribution<double> distribution(m,v);

    vector<double> x;
    for (int i=0; i<n; ++i) {
        double number = distribution(generator);
        x.push_back(number);
        cout<<number<<endl;
    }
    return x;
}


GEOSTATS_INLINE
    double normal_random_value(const double &m, const double &v)
{
    default_random_engine generator;
    normal_distribution<double> distribution(m,v);

    generator.seed(rand());

    double number = distribution(generator);

    return number;
}



GEOSTATS_INLINE
    double NormalCDF(double value)
{
    return 0.5 * erfc(-value * M_SQRT1_2);
}


GEOSTATS_INLINE
    double RationalApproximation(double t)
{
    // Abramowitz and Stegun formula 26.2.23.
    // The absolute value of the error should be less than 4.5 e-4.
    double c[] = {2.515517, 0.802853, 0.010328};
    double d[] = {1.432788, 0.189269, 0.001308};
    return t - ((c[2]*t + c[1])*t + c[0]) /
                   (((d[2]*t + d[1])*t + d[0])*t + 1.0);
}

GEOSTATS_INLINE
    double NormalCDFInverse(double p)
{
    // See article above for explanation of this section.
    if (p < 0.5)
    {
        // F^-1(p) = - G^-1(p)
        return -RationalApproximation( sqrt(-2.0*log(p)) );
    }
    else
    {
        // F^-1(p) = G^-1(1-p)
        return RationalApproximation( sqrt(-2.0*log(1-p)) );
    }
}


GEOSTATS_INLINE
    vector<int> order(const vector<double> & d)
{
    vector<int> ordered(d.size());
    for(unsigned int i=0; i<d.size();i++)
    {
        int count=0;
        for(unsigned int j=0; j<d.size();j++)
        {
            count += (d[i]>d[j]);

            if(i>j & d[i]==d[j]) count+=1;
        }
        ordered[i]=count;
    }

    return ordered;

}


GEOSTATS_INLINE
    vector<double> interpolin(const vector<double> & x, const vector<double> & y, const vector<double> & new_points)
{
    // x sono i valori che seguono una distribuzione normale
    // y sono i valori nella scala originale
    // new_points sono i valori stimati, sulla scalla normale
    // val saranno i valori stimati su scala originale
    // x sono i valori che seguono una distribuzione normale
    // y sono i valori nella scala originale
    // new_points sono i valori stimati, sulla scalla normale
    // val saranno i valori stimati, su scala originale
    // x sono i valori che seguono una distribuzione normale
    // y sono i valori nella scala originale
    // new_points sono i valori stimati, sulla scalla normale
    // val saranno i valori stimati, su scala originale
    vector<double> val(new_points);

    if (x.empty() || y.empty() || x.size() != y.size())
        return val;

    std::vector<std::pair<double,double>> xy(x.size());
    for (size_t i = 0; i < x.size(); ++i)
        xy[i] = std::make_pair(x[i], y[i]);

    std::sort(xy.begin(), xy.end(), [](const std::pair<double,double> &a, const std::pair<double,double> &b)
    {
        return a.first < b.first;
    });

    std::vector<double> x_copy(x.size());
    std::vector<double> y_copy(y.size());
    for (size_t i = 0; i < xy.size(); ++i)
    {
        x_copy[i] = xy[i].first;
        y_copy[i] = xy[i].second;
    }

    const double min_x = x_copy.front();
    const double max_x = x_copy.back();

    for(unsigned int i=0; i<new_points.size(); i++)
    {
        // In realtà non serve fare i controlli sugli estremi perchè per come sono costruiti x e y
        // l'interpolazione viene corretta lo stesso dato che i primi elementi dei vettori sono duplicati.
        // Da controllare che forse si può togliere anche il sort per lo stesso motivo

        if(new_points[i] <= min_x)
        {
            val[i] = y_copy.front();
        }
        else if(new_points[i] >= max_x)
        {
            val[i] = y_copy.back();
        }
        else
        {
            auto hi_it = std::upper_bound(x_copy.begin(), x_copy.end(), new_points[i]);
            size_t hi = static_cast<size_t>(std::distance(x_copy.begin(), hi_it));
            size_t lo = (hi == 0) ? 0 : hi - 1;

            if (hi >= x_copy.size())
            {
                val[i] = y_copy.back();
            }
            else
            {
                const double dx = x_copy[hi] - x_copy[lo];
                if (dx <= 0.0)
                    val[i] = y_copy[lo];
                else
                    val[i] = y_copy[lo] + (y_copy[hi] - y_copy[lo]) * ((new_points[i] - x_copy[lo]) / dx);
            }
        }
    }

    return val;

}

GEOSTATS_INLINE
double gauss_inv(double p)
{
    double lim = 1.0e-10,
        p0 = -0.322232431088,
        p1 = -1.0,
        p2 = -0.342242088547,
        p3 = -0.0204231210245,
        p4 = -0.0000453642210148,
        q0 = 0.0993484626060,
        q1 = 0.588581570495,
        q2 = 0.531103462366,
        q3 = 0.103537752850,
        q4 = 0.0038560700634;


    double xp = 0.0;



    if (p < lim)
        return -9999L;

    double pp   = p;
    if (p > 0.5)
    {
        pp = 1 - pp;
        xp   = 0.0;
    }
    if( p == 0.5)
        return xp;

    double y  = sqrt(log(1.0/(pp*pp)));
    xp = y + ((((y*p4+p3)*y+p2)*y+p1)*y+p0) / ((((y*q4+q3)*y+q2)*y+q1)*y+q0);
    if (p == pp)
        xp = -xp;
    return xp;


}
