#include <iostream>
#include <vector>
#include <random>
#include "geostatslib/statistics/histogram_smoothing.h"

using namespace std;

int main()
{
    std::vector<double> data(38);
    std::vector<double> p,z;

    std::default_random_engine generator;

    std::uniform_real_distribution<double> f_distribution(5.0,20.0);

    for(int i=0; i < data.size(); i++)
        data.at(i) = f_distribution(generator);

    hist_smooth(data,z,p);


    return 0;
}
