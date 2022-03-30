#ifndef NORMAL_SCORE_H
#define NORMAL_SCORE_H

#include <float.h>
#include <limits>
#include <string>
#include <vector>

using namespace std;

typedef struct {

    vector<double> values; ///// they follow the gaussian distribution
    vector<double> x;
    vector<double> nsco;

} normalscore;

normalscore normal_score(const vector<double> & input);

normalscore normal_score(const vector<double> & input, const vector<double> & weight);

vector<double> back_normal_score(const vector<double> & scores, const normalscore & ns,
				 const string & type_extrapolation = "none", 
				 const double & min_value=std::numeric_limits<double>::max(), 
				 const double & max_value=std::numeric_limits<double>::max());


#ifndef STATIC_GEOSTATSLIB
#include "normal_score.cpp"
#endif

#endif // NORMAL_SCORE_H
