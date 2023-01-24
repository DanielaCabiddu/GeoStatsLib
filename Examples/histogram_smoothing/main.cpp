#include <iostream>
#include <vector>
#include <algorithm>
#include <math.h>
#include <random>

#include "geostatslib/statistics/histogram_smoothing.h"

using namespace std;


int main()
{
    vector<double> data(38);
    vector<double> p,z,weight(data.size(),100);

    std::default_random_engine generator;

    std::uniform_real_distribution<double> f_distribution(5.0,20.0);

    for(int i=0; i < data.size(); i++)
        data.at(i) = f_distribution(generator);

    hist_smooth(data,weight,z,p,5,20,100,1000);


    return 0;
}
