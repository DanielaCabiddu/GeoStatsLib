#ifndef INDICATOR_KRIGING_H
#define INDICATOR_KRIGING_H

//#include "ordinary_kriging.h"
#include "simple_kriging.h"
//#include "utils/geom_utils.h"

///
/// \brief indicator_kriging
/// \abstract
/// \param nodes vector of the location [point3d] where the variable will be estimated; estimated values will stored in the value field of the point3d struct
/// \param input_data vector [point3d] of input data
/// \param categories vector of categories as in input data
/// \param variograms vector of variograms: one for each category
/// \param n_input_data vector number of nearest point will be used in kriging
/// \param search_radius_scale scale factor that multiplies the range of the variogram to define the search radius
/// \author Simone Pittaluga
///


void indicator_kriging(std::vector<point3d> &nodes,
                      std::vector<point3d> &input_data,
                      const std::vector<int> categories,
                      const std::vector<Variogram> variograms, const uint n_input_data = 4, bool use_octant_search = true, double search_radius_scale = 2.
                     );

#ifndef STATIC_GEOSTATSLIB
#include "indicator_kriging.cpp"
#endif

#endif // INDICATOR_KRIGING_H
