#ifndef DD_H
#define DD_H

#include <string>
#include<vector>
#include<limits>

#include "geostatslib/statistics/data_structures.h"
#include "geostatslib/statistics/variogram.h"

using namespace std;

//vector<double> sobol_sequence(const vector<double> & tet, const unsigned int & n,
//                              const bool & BB = 0, double width=1, double height=1, double depth=1);

vector<double> sobol_sequence(const vector<double> & tet, const unsigned int & n,
                              const bool & BB, double range_width, double range_height, double range_depth,
                              double min_width, double min_height, double min_depth);

void sobol_sequence2(const string & filename, const unsigned int & n, const unsigned int & dim=1,
                    const bool & BB = 0, double width=1, double height=1, double depth=1);

vector<double> sobol_sequence_in_teth(const vector<double> & sobol_seq , const unsigned int & n_sobol, const vector<double> & tet);

unsigned int num_points_are_in_teth2(double tet[12] , const string &filename , const unsigned int & n_sobol);

bool point_is_in_teth(const vector<double> & tet , double x , double y , double z);

bool point_is_in_teth2(double tet[12] , double x , double y , double z);

double determinant(int n, double mat[10][10]);

vector<double> test(const vector<double> & tet, const uint & n_sobol, const uint & index_fixed_vertex);

vector<double> test2(const vector<double> & tet, const uint & n_sobol, const uint & index_fixed_vertex);

vector<double> direct_sobol_sequence_on_tet (const unsigned int & n_sobol, const vector<double> & tet);

vector<double> direct_sobol_sequence_on_tet_TURK (const unsigned int & n_sobol, const vector<double> & tet);

vector<double> golden_ratio_sequence_3D(const uint & n, const vector<double> & tet);

vector<double> golden_ratio_sequence_3D_TURK(const uint & n, const vector<double> & tet);

vector<double> discrepancy_on_cube_sobol(const uint & n_sobol);

vector<double> dispersion_on_cube_sobol(const uint & n_sobol);

vector<vector<double>> discrepancies_on_cube_sobol(const uint & n_sobol);

vector<double> discrepancy_on_cube_GR(const uint & n_GR);

vector<double> dispersion_on_cube_GR(const uint & n_GR);

vector<vector<double>> discrepancies_on_cube_GR(const uint & n_GR);

vector<double> discrepancy_on_cube_random(const uint & n);

vector<double> dispersion_on_cube_random(const uint & n_GR);

vector<vector<double>> discrepancies_on_cube_random(const uint & n);

vector<double> discrepancy_on_tet_sobol(const vector<double> & tet, const uint & n_sobol, const uint & index_fixed_vertex);

vector<double> discrepancy_on_tet_sobol_with_TURK(const vector<double> & tet, const uint & n_sobol, const uint & index_fixed_vertex);

vector<double> dispersion_on_tet_sobol_with_TURK(const vector<double> & tet, const uint & n_sobol);

vector<double> discrepancy_on_tet_GR(const vector<double> & tet, const uint & n_GR, const uint & index_fixed_vertex);

vector<double> discrepancy_on_tet_GR_with_TURK(const vector<double> & tet, const uint & n_GR, const uint & index_fixed_vertex);

vector<double> dispersion_on_tet_GR_with_TURK(const vector<double> & tet, const uint & n_GR);

vector<double> discrepancy_on_tet_random(const vector<double> & tet, const uint & n, const uint & index_fixed_vertex);

vector<double> discrepancy_on_tet_random_with_TURK(const vector<double> & tet, const uint & n, const uint & index_fixed_vertex);

vector<double> dispersion_on_tet_random_with_TURK(const vector<double> & tet, const uint & n);

vector<vector<double>> discrepancy_on_tet_sobol2(const vector<double> & tet, const uint & n_sobol, const uint & index_fixed_vertex);

vector<vector<double>> discrepancy_on_tet_sobol_with_TURK_point_is_vertex(const vector<double> & tet, const uint & n_sobol, const uint & index_fixed_vertex);

vector<vector<double>> discrepancy_on_tet_GR2(const vector<double> & tet, const uint & n_GR, const uint & index_fixed_vertex);

vector<vector<double>> discrepancy_on_tet_GR_with_TURK_point_is_vertex(const vector<double> & tet, const uint & n_sobol, const uint & index_fixed_vertex);

vector<vector<double>> discrepancy_on_tet_random2(const vector<double> & tet, const uint & n, const uint & index_fixed_vertex);

vector<vector<double>> discrepancy_on_tet_random_with_TURK_point_is_vertex(const vector<double> & tet, const uint & n, const uint & index_fixed_vertex);

double volume_of_tet(const vector<double> & v1, const vector<double> & v2, const vector<double> & v3, const vector<double> & v4);

vector<double> subtract(vector<double> a, vector<double> b);

double determinant_3x3(vector<double> a, vector<double> b, vector<double> c);

vector<double> regular_sequence(const int & interval, const vector<double> & tet);

void regular_sequence2(const string & filename, const int & n, const int & ng);

vector<double> CVT_sequence(const vector<double> & tet, const unsigned int & n, const int & it_max, const int & it_fixed);

vector<double> discrepancy_on_tet_CVT(const vector<double> & tet, const uint & n_cvt, const uint & index_fixed_vertex);

vector<double> discrepancy_on_tet_CVT_with_TURK(const vector<double> & tet, const uint & n_cvt, const uint & index_fixed_vertex);

vector<vector<double>> discrepancy_on_tet_CVT2(const vector<double> & tet, const uint & n_cvt, const uint & index_fixed_vertex);

vector<vector<double>> discrepancy_on_tet_CVT_with_TURK_point_is_vertex(const vector<double> & tet, const uint & n_cvt, const uint & index_fixed_vertex);

vector<double> from_cartesian_to_barycentric(const double & x, const double & y , const double & z, const vector<double> & tet);

void getCofactor_3x3(double A[3][3], double temp[3][3], int p, int q, int n);

int determinant2(double A[3][3], int n);

void adjoint_3x3(double A[3][3], double adj[3][3]);

bool inverse(double A[3][3], double inverse[3][3]);

void CVT_sequence2(const string & filename, const unsigned int & n, const unsigned int & ng);

vector<double> random_sequence(const vector<double> & tet , const uint & n);

vector<double> random_sequence_with_TURK(const vector<double> & tet , const uint & n);

void random_sequence2(const string & filename, const unsigned int & n, const unsigned int & ng);

void generate_tetrahedron(double tet[], const bool & userr);

uint how_many_points_by_volume(vector<double> dispersions, const double & threshold, const double & max_num_points);

vector<uint> multi_how_many_points_by_volume(vector<vector<double>> dispersions, const double & threshold, const double & max_num_points);

vector<uint> multi_how_many_points_by_volume_multi_threshold(vector<vector<double>> dispersions, const vector<double> & threshold, const double & max_num_points);

double selecting_threshold_dispersion(const vector<double> & tet, const double & constant);

double covariance_block_to_block(const exp_covar & exp_covariance, vector<double> discretization);

double block_to_block_variance(const variogram & vario, vector<double> discretization);

double change_of_support_coeff2(const string & filename,  const unsigned int & n, const unsigned int & dim, double tg[]);

double DGM1(const vector<double> & hermite_coeff, const double & cov_block_to_block);

double DGM2(const variogram & vario, vector<double> discretization);




#ifndef STATIC_GEOSTATSLIB
#include "DD.cpp"
#endif


#endif // DD_H
