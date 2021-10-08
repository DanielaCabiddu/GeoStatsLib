#ifndef DECLUSTER_H
#define DECLUSTER_H

#include "vector"
using namespace std;

template<typename T>                                                      //default argument
std::vector<std::vector<std::vector<T>>> make_3d_vector(int nz, int ny, int nx, T value = T{})
{
    return std::vector<std::vector<std::vector<T>>>(nz, std::vector<std::vector<T>>(ny, std::vector<T>(nx, value)));
}
template<typename T>                                                      //default argument
std::vector<std::vector<T>> make_2d_vector(int ny, int nx, T value = T{})
{
    return std::vector<std::vector<T>>(ny, std::vector<T>(nx, value));
}


vector<double> decluster3d(vector<double> &samples_x,
               vector<double> &samples_y,
               vector<double> &samples_z,
               double cell_size_xy,
               double cell_size_z,
               uint n_step_xy, uint n_step_z);

vector<double> decluster2d(vector<double> &samples_x,
                         vector<double> &samples_y,
                         double cell_size_xy,
                         uint n_step_xy);



#ifndef STATIC_GEOSTATSLIB
#include "decluster.cpp"
#endif


#endif // DECLUSTER_H
