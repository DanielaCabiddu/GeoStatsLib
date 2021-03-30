#ifndef HERMITE_POLYNOMIALS_H
#define HERMITE_POLYNOMIALS_H

#include <limits>
#include <string>
#include <vector>

using namespace std;


vector<double> normal_density(const vector<double> & input);

vector<double> hermite_polynomial(const vector<double> & values, const unsigned int p, const bool & noprint=false);

vector<double> hermite_coefficients(const vector<double> & values_original,
                                    const vector<double> & values_transformed,
                                    const unsigned int & p);

#ifndef STATIC_GEOSTATSLIB
#include "hermite_polynomials.cpp"
#endif

#endif // HERMITE_POLYNOMIALS_H
