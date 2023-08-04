#include "sis.h"

#include "../geostats_inline.h"
#include "stats.h"


#ifdef GEOSTATSLIB_USES_CINOLIB
#include <cinolib/profiler.h>
#include <cinolib/meshes/abstract_mesh.h>
#endif

#include <omp.h>

#include <iostream>
#include <map>
#include <queue>

