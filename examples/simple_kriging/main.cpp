#include "iostream"
#include "geostatslib/statistics/simple_kriging.h"
#include <geostatslib/statistics/data_structures.h>
#include <vector>

using namespace std;

/*
 *  Simple kriging example
 *  data from "An introduction to applied Geostatistics" Isaaks - Srivastava
 *  pages 291-295
 *
 */


int main()
{
    
    vector<double> samples_values {477,696,227,646,606,791,783};
    vector<double> samples_x {61,63,64,68,71,73,75};
    vector<double> samples_y {139,140,129,128,140,141,128};
    vector<double> samples_z {0,0,0,0,0,0,0};


    vector<point3d> c_OK;
    c_OK.push_back(point3d({65,137,0}));
    vector<point3d> input_pt;

    // results.at(pid) = (center_OK);



    for (uint i = 0; i < samples_values.size(); i++)
    {
        //        if (samples_values.at(i) > DBL_MIN)
        //        {

        input_pt.push_back(point3d({samples_x.at(i),samples_y.at(i),samples_z.at(i)},{samples_values.at(i)}));
       
    }

    Variogram vario;

    vario.nugget = 0.0;
    vario.sill = 10;
    vario.set_range(10);

    vario.type = EXPONENTIAL;

    covariance covar = covariance(vario);

    vector<double> variance;

    simple_kriging(c_OK.size(),
                     c_OK,
                     input_pt,
                     covar,
                     variance,
                     false, 30);


    return 0;
}
