#include <iostream>
#include <fstream>
#include <vector>

#include "geostatslib/statistics/indicator_kriging.h"
#include "utils/geom_utils.h"
#include "utils/point.h"

using namespace std;

int main()
{
    uint n_cells_x = 50;
    uint n_cells_y = 50;
    vector<point3d> centri(n_cells_x * n_cells_y), data;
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

    double x,y,v,s,c;
    while (ifile >> x >> y >> v
           >> s>> c)
    {
        samples_x.push_back(x);
        samples_y.push_back(y);
        samples_z.push_back(0);
        samples_values.push_back(v);
        data.push_back(point3d({x,y,0}, {v}));
    }
    ifile.close();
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

    uint num_of_classes = 6;
    vector<int> classes = {0,1,2,3,4,5};
    vector<Variogram> varios(num_of_classes);
    for(int i = 0; i< num_of_classes; i++)
    {
        Variogram v;
        v.set_range(10);
        v.nugget = 0.1;
        v.sill = 0.9;
        varios.at(i) = v;
    }

    indicator_kriging(centri, data, classes,varios);

    cout << "Hello World!" << endl;
    return 0;
}
