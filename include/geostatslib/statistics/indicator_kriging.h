#ifndef INDICATOR_KRIGING_H
#define INDICATOR_KRIGING_H

#include "ordinary_kriging.h"

void indicator_kriging(std::vector<point3d> &nodes,
                      std::vector<point3d> &input_data,
                      const std::vector<int> categories,
                      const std::vector<Variogram> variograms, const uint n_input_data = 10, double search_radius_scale = 1.1
                     );

#ifndef STATIC_GEOSTATSLIB
#include "indicator_kriging.cpp"
#endif

#endif // INDICATOR_KRIGING_H
