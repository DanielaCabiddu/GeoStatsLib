#include <iostream>
#include <fstream>
#include <vector>

//#include "geostatslib/statistics/indicator_kriging.h"
#include "geostatslib/statistics/sis.h"
#include "utils/geom_utils.h"
#include "utils/point.h"

using namespace std;

int main()
{
    uint n_cells_x = 100;
    uint n_cells_y = 100;
    double cell_size = 1;
    vector<point3d> centri(n_cells_x * n_cells_y), data;
    double range_precision = 5;

    string inputFile = "test.dat";

    vector<double> samples_values;
    vector<double> samples_x;
    vector<double> samples_y;
    vector<double> samples_z;

    ///
    /// Load samples
    ///

    ifstream ifile;
    ifile.open(inputFile);

    double x,y,z,var,s,c;
    while (ifile >> x >> y >> z>>var)
    {
        samples_x.push_back(x);
        samples_y.push_back(y);
        samples_z.push_back(1);
        samples_values.push_back(var);
        cout << x << " " << y << " " << z <<" " << var << endl;
        data.push_back(point3d({x,y,1}, {var}));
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

            centri.at(i*n_cells_x + j) = point3d({static_cast<double>(i*cell_size + cell_size/2) , static_cast<double>(j*cell_size + cell_size/2.0), 1.00 });
        }
    }

    uint num_of_classes = 4;
    vector<int> classes = {1,2,3,4};
    vector<Variogram> varios(num_of_classes);

        Variogram v;
        v.set_range(26);
        v.nugget = 0.005;
        v.sill = 0.23;
        v.type = SPHERIC;
        v.set_azimuth(45);
        varios.at(0) = v;
        v.set_range(31);
        v.nugget = 0.005;
        v.sill = 0.24;
        v.type = SPHERIC;
        varios.at(1) = v;
        v.set_range(26);
        v.nugget = 0.05;
        v.sill = 0.24;
        v.type = SPHERIC;
        v.set_azimuth(45);
        varios.at(2) = v;
        v.set_range(23.8);
        v.nugget = 0.05;
        v.sill = 0.27; //1.27
        v.set_azimuth(45);
        v.type = SPHERIC;
        varios.at(3) = v;




        parallel_sis(centri, data, classes, varios, 15, 4, 3,0.75);


    ofstream myfile;
    myfile.open ("ik_example.dat");
    for(point3d c: centri){
        myfile << c.get(0) <<" "<<c.get(1) <<" "<<c.get(2) <<" "<<c.get_value(0) <<endl;
    }

    myfile.close();

    return 0;
}
