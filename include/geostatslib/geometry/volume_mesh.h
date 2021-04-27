#ifndef VOLUME_MESH_H
#define VOLUME_MESH_H

#include <cinolib/meshes/drawable_polyhedralmesh.h>
//#include "../external/cinolib/include/cinolib/meshes/drawable_hexmesh.h"
//#include "../external/cinolib/include/cinolib/meshes/drawable_tetmesh.h"
#include <cinolib/meshes/mesh_attributes.h>

#include <bitset>
#include <float.h>
#include <vector>

namespace MATRAC
{

typedef struct
{
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    double value;
}
Evaluated_Values;

typedef struct
{
    cinolib::Color color = cinolib::Color::WHITE();
    int    label   = -1;
    bool   visible = true;
    float  quality = 0.0;
    bool   marked  = false;
    std::bitset<8> flags;

    double uncertainty = 0.0;
    double estimated = DBL_MAX;
    double reality = 0.0;

    std::vector<Evaluated_Values> evaluated;
}
Polyhedron_std_attributes;

//typedef struct
//{
//    std::string filename;
//}
//Mesh_std_attributes;

typedef cinolib::Mesh_std_attributes M; // default template arguments
typedef cinolib::Vert_std_attributes V;
typedef cinolib::Edge_std_attributes E;
typedef cinolib::Polygon_std_attributes F;
typedef Polyhedron_std_attributes P;

typedef cinolib::DrawablePolyhedralmesh<M,V,E,F,P> VolumeMesh;

////////// Methods to access/edit VolumeMesh
void add_evaluated_value_to_cell (const uint pid, const Evaluated_Values &val, VolumeMesh &m);
void set_estimated_value_to_cell (const uint pid, const double &val, VolumeMesh &m);
void set_uncertainty_value_to_cell (const uint pid, const double &val, VolumeMesh &m);

double get_estimated_value_from_cell (const uint pid, VolumeMesh &m);
double get_uncertainty_value_from_cell (const uint pid, VolumeMesh &m);

double cell_volume (const uint pid, VolumeMesh &m);

bool cell_has_point (const uint pid, const cinolib::vec3d &pp, const VolumeMesh &m);

bool point_is_same_side(const cinolib::vec3d v1,
                        const cinolib::vec3d v2,
                        const cinolib::vec3d v3,
                        const cinolib::vec3d v4,
                        const cinolib::vec3d p);
}

#ifndef STATIC_GEOSTATSLIB
#include "volume_mesh.cpp"
#endif

#endif //  VOLUME_MESH_H
