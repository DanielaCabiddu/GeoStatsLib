#ifndef INDICATOR_KRIGING_H
#define INDICATOR_KRIGING_H

#ifndef GEOSTATSLIB_USES_PCL
#include "utils/kdtree.h"
#include "utils/point.h"
#endif

#include <vector>

typedef struct
{
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    double val = 0.0;
}
InputData;

#ifndef GEOSTATSLIB_USES_PCL
typedef point__<double,3,1> point3d;
typedef kdtree<double,3,1> tree3d;
#endif



#endif // INDICATOR_KRIGING_H
