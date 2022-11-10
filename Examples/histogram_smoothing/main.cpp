#include <iostream>
#include <vector>
#include <random>
#include <chrono>
#include "geostatslib/statistics/histogram_smoothing.h"

using namespace std;

int main()
{
    std::vector<double> data(35);
     std::vector<double> w(35);
    std::vector<double> p,z;

    // obtain a seed from the system clock:
      unsigned seed1 = std::chrono::system_clock::now().time_since_epoch().count();

    std::default_random_engine generator(seed1);

    std::uniform_real_distribution<double> f_distribution(5.0,20.0);
    std::uniform_real_distribution<double> w_distribution(0.1,1.0);

    for(int i=0; i < data.size(); i++)
    {
        data.at(i) = f_distribution(generator);
        w.at(i) = w_distribution(generator);

    }
    double sum = std::accumulate(w.begin(),w.end(),0.0);
    for(int i=0; i < data.size(); i++)
    {
        w.at(i) = w.at(i)/sum;

    }

    hist_smooth(data,w,z,p,4,21);
    uint j=0;
    for(double d: data)
    {
        if(d == z.at(0))
        {
            std::cout<< d << " " << p.at(0) << std::endl;
            continue;
        }
        for(uint i = 1; i<z.size(); i++){


            if(d < z.at(i)){
                double dz = z.at(i)-z.at(i-1);
                dz = (d-z.at(i-1))/dz;
                std::cout<< d << " " << w.at(j) <<" " << dz*p.at(i) << std::endl;
                break;
            }

        }
        j++;

    }


    return 0;
}
