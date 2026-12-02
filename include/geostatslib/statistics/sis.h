#ifndef SIS_H
#define SIS_H
#include "omp.h"
#include "data_structures.h"
#include "normal_score.h"
#include "hermite_polynomials.h"
#include "utils/geom_utils.h"

//#include "simple_kriging.h"
#include "ordinary_kriging.h"

#ifdef GEOSTATSLIB_USES_CINOLIB
#include <cinolib/meshes/abstract_mesh.h>
#endif

#ifdef GEOSTATSLIB_USES_ARMADILLO
#define ARMA_DONT_PRINT_ERRORS
#define ARMA_NO_DEBUG
#include <armadillo>
using namespace arma;
#endif

#include <random>
#include <vector>


///
/// \brief definition of some constants
///
const double NO_ESTIMATE = std::numeric_limits<double>::max() ;
const double pdf_epsilon = 1E-10;


void parallel_sis(std::vector<point3d> &nodes,
                       std::vector<point3d> &input_data,
                       const std::vector<int> categories,
                       const std::vector<Variogram> variograms, const uint n_sim = 10,
                       const uint n_input_data = 4, const uint n_simulated_data = 3, double search_radius_scale = 1.6,
                       unsigned seed_base = 12345
                       );


#ifdef GEOSTATSLIB_USES_CINOLIB
template <class M, // mesh attributes
         class V, // vert attributes
         class E, // edge attributes
         class P> // polygon/polyhedra attributes
void parallel_sis(std::vector<point3d> &nodes,
                  const cinolib::AbstractMesh<M, V, E, P> &mesh,
                  std::vector<point3d> &input_data,
                  const std::vector<int> categories,
                  const std::vector<Variogram> variograms, const uint n_sim = 10,
                  const uint n_input_data = 4, const uint n_simulated_data = 3, double search_radius_scale = 1.6,
                  unsigned seed_base = 12345,
                  const std::string &realization_prefix = "",
                  double neigh_filter = 1.0
                  );
#endif

#ifndef STATIC_GEOSTATSLIB
#include "sis.cpp"
#endif


#endif // SIS_H
