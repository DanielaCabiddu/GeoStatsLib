#include <iostream>
#include <vector>
#include <algorithm>
#include <math.h>
#include <random>

#include "geostatslib/statistics/histogram_smoothing.h"
#include "geostatslib/statistics/normal_score.h"

using namespace std;


int main()
{
    vector<double> data(38);
    vector<double> p,z,weight(data.size(),1/data.size());


    std::default_random_engine generator;

    std::uniform_real_distribution<double> f_distribution(0.0,20.0);

    for(int i=0; i < data.size(); i++)
        data.at(i) = f_distribution(generator);

    double min = *min_element(data.begin(),data.end());
    double max = *max_element(data.begin(),data.end());


    vector<double> smoothed_cdf = hist_smooth(data,weight,z,p,min,max,200,5000);

    normalscore ns = normal_score(data, smoothed_cdf,true);


    return 0;
}
