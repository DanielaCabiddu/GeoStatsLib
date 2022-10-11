#ifndef STATS_H
#define STATS_H

#include<vector>
using namespace std;

double mean(const vector<double> & values);

double variance(const vector<double> & values);

double stdev(const vector<double> & values);

double median(const vector<double> & values);

double mean(const vector<double> & values, const vector<double> & weight);

void summary(const vector<double> & values);

double NormalCDF(double value);

vector<double> normal_random_values_input();

vector<double> normal_random_values(const int & n, const double & m, const double & v);

double normal_random_value(const double &m, const double &v);

double RationalApproximation(double t);

double NormalCDFInverse(double p);

vector<int> order(const vector<double> & d);

vector<double> interpolin(const vector<double> & x, const vector<double> & y, const vector<double> & new_points );

double gauss_inv(double p);

#ifndef STATIC_GEOSTATSLIB
#include "stats.cpp"
#endif

#endif // STATS_H


