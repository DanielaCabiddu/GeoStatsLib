#include <iostream>
#include <fstream>
#include "geostatslib/statistics/sgs.h"
#include "geostatslib/statistics/decluster.h"
#include "geostatslib/statistics/normal_score.h"
#include "utils/point.h"

using namespace std;


int main()
{

    uint n_cells_x = 50;
    uint n_cells_y = 50;
    vector<point3d> centri(n_cells_x * n_cells_y);
    double range_precision = 5;

    string inputFile = "data.dat";

    vector<double> samples_values;
    vector<double> samples_x;
    vector<double> samples_y;
    vector<double> samples_z;

    ///
    /// Load samples
    ///

    ifstream ifile;
    ifile.open(inputFile);

    double x,y,v,s;
    while (ifile >> x >> y >> v
           >> s)
    {
        samples_x.push_back(x);
        samples_y.push_back(y);
        samples_z.push_back(0);
        samples_values.push_back(v);
    }

    ///
    /// Build grid
    ///

    for(uint i = 0; i< n_cells_y; i++)
    {
        for(uint j = 0; j< n_cells_x; j++)
        {
         //   point3d p = point3d({static_cast<double>(i) , static_cast<double>(j), 0.0 });

            centri.at(i*n_cells_x + j) = point3d({static_cast<double>(i + 0.5) , static_cast<double>(j + 0.5), 0.0 });
        }
    }

    vector<double> weight = decluster2d(samples_x, samples_y, 2, 5);

    // Data Normal Score
    //normalscore gaussian_samples = normal_score (synchronized_samples);

    normalscore gaussian_samples = normal_score (samples_values, weight);

    exp_variog exp_variogram = experimental_variogram_with_variable_lag(gaussian_samples.values,
                                                             samples_x,
                                                             samples_y,
                                                             samples_z, 5);
    uint variogram_clean_parameter = 10;
    exp_variogram = clean_experimental_variogram (exp_variogram, variogram_clean_parameter);


    variogram fitted_variogram = fit_variogram3 (exp_variogram, range_precision);

    variogram_type vtype;

    if (fitted_variogram.type.compare("Sph") == 0)
        vtype = variogram_type::SPHERIC;
    else
        if (fitted_variogram.type.compare("Gau") == 0)
            vtype = variogram_type::GAUSSIAN;
        else
            if (fitted_variogram.type.compare("Exp") == 0)
                vtype = variogram_type::EXPONENTIAL;
            else
                if (fitted_variogram.type.compare("Lin") == 0)
                    vtype = variogram_type::LINEAR;
                else
                    vtype = variogram_type::DEFAULT;


    Variogram vario;

    vario.nugget = fitted_variogram.nugget;
    vario.sill = fitted_variogram.sill;
    vario.set_range (fitted_variogram.range); //set_range(max,min)
    vario.set_azimuth(0); //for directional variogram
    vario.type = vtype;



    parallel_sgs(centri, samples_values ,samples_x, samples_y, samples_z, 
        vario, 50, gaussian_samples);

    cout << "Hello World!" << endl;
    return 0;
}
