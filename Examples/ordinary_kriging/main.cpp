#include "iostream"
#include "geostatslib/statistics/ordinary_kriging.h"
#include <geostatslib/statistics/data_structures.h>
#include <vector>

using namespace std;

/*
 *  Ordinary kriging example
 *  data from "An introduction to applied Geostatistics" Isaaks - Srivastava
 *  pages 291-295
 *
 */


int main()
{
    pcl::PointCloud<pcl::PointXYZI>::Ptr input(new pcl::PointCloud<pcl::PointXYZI>); //pointcloud of input data (e.g. measured concentration)

    vector<double> samples_values {477,696,227,646,606,791,783};
    vector<double> samples_x {61,63,64,68,71,73,75};
    vector<double> samples_y {139,140,129,128,140,141,128};
    vector<double> samples_z {0,0,0,0,0,0,0};

    pcl::PointXYZI kriging_center;
    kriging_center.x = 65;
    kriging_center.y = 137;
    kriging_center.z = 0;

    std::vector<pcl::PointXYZI> center_OK(1);     //  Points to be estimated
    center_OK.at(0) = kriging_center;



    // results.at(pid) = (center_OK);



    for (uint i = 0; i < samples_values.size(); i++)
    {
        //        if (samples_values.at(i) > DBL_MIN)
        //        {
        pcl::PointXYZI inputData;
        inputData.x = samples_x.at(i);
        inputData.y = samples_y.at(i);
        inputData.z = samples_z.at(i);
        inputData.intensity = samples_values.at(i);

        bool is_the_same = false;
        for (pcl::PointCloud<pcl::PointXYZI>::iterator it = input->begin(); it < input->end(); ++it)
        {

            pcl::PointXYZI pt = (pcl::PointXYZI)*it;

            if (dist(pt, inputData) == 0)   //looking for duplicated data
                is_the_same = true;
        }

        if (!is_the_same){
            input->points.push_back(inputData);

        }
    }

    Variogram vario;

    vario.nugget = 0.0;
    vario.sill = 10;
    vario.range = 10;

    vario.type = EXPONENTIAL;

    covariance covar = covariance(vario);

    ordinary_kriging(center_OK.size(),
                     center_OK,
                     input,
                     covar,
                     false, 10);


    return 0;
}
