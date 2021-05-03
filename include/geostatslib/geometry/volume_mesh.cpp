#include "volume_mesh.h"

#include "../geostats_inline.h"

#include <cinolib/quality_hex.h>
#include <cinolib/quality_tet.h>

namespace MATRAC
{

GEOSTATS_INLINE
void add_evaluated_value_to_cell (const uint pid, const Evaluated_Values &val, VolumeMesh &m)
{
    m.poly_data(pid).evaluated.push_back(val);
}

GEOSTATS_INLINE
bool cell_has_point (const uint pid, const cinolib::vec3d &p, const VolumeMesh &m)
{
    if (m.poly_is_hexahedron(pid))
    {
        double min_x = DBL_MAX;
        double min_y = DBL_MAX;
        double min_z = DBL_MAX;

        double max_x = -DBL_MAX;
        double max_y = -DBL_MAX;
        double max_z = -DBL_MAX;

        for (const cinolib::vec3d vert : m.poly_verts(pid))
        {
            if (vert.x() < min_x) min_x = vert.x();
            if (vert.y() < min_y) min_y = vert.y();
            if (vert.z() < min_z) min_z = vert.z();

            if (vert.x() > max_x) max_x = vert.x();
            if (vert.y() > max_y) max_y = vert.y();
            if (vert.z() > max_z) max_z = vert.z();
        }

        if (p.dist(m.poly_centroid(pid)) < cinolib::vec3d (min_x, min_y, min_z).dist(cinolib::vec3d (max_x, max_y, max_z)))
            return true;

        return false;

//        if (p.x() >= min_x && p.y() >= min_y && p.z() >= min_z &&
//                p.x() <= max_x && p.y() <= max_y && p.z() <= max_z)
//            return true;

//        return false;
    }
    else
    if (m.poly_is_tetrahedron(pid))
    {
        cinolib::vec3d v1 = m.vert(m.adj_p2v(pid).at(0));
        cinolib::vec3d v2 = m.vert(m.adj_p2v(pid).at(1));
        cinolib::vec3d v3 = m.vert(m.adj_p2v(pid).at(2));
        cinolib::vec3d v4 = m.vert(m.adj_p2v(pid).at(3));

        return point_is_same_side(v1, v2, v3, v4, p) &&
                   point_is_same_side(v2, v3, v4, v1, p) &&
                   point_is_same_side(v3, v4, v1, v2, p) &&
                   point_is_same_side(v4, v1, v2, v3, p);
    }
    else
    {
        assert ("Invalid mesh type");
    }

    return true;
}

GEOSTATS_INLINE
double cell_volume (const uint pid, VolumeMesh &m)
{
    if (m.poly_is_hexahedron(pid))
    {
        return hex_unsigned_volume(m.poly_vert(pid,0),
                                   m.poly_vert(pid,1),
                                   m.poly_vert(pid,2),
                                   m.poly_vert(pid,3),
                                   m.poly_vert(pid,4),
                                   m.poly_vert(pid,5),
                                   m.poly_vert(pid,6),
                                   m.poly_vert(pid,7));
    }
    else
    if (m.poly_is_tetrahedron(pid))
    {
        return tet_unsigned_volume(m.poly_vert(pid,0),
                                   m.poly_vert(pid,1),
                                   m.poly_vert(pid,2),
                                   m.poly_vert(pid,3));
    }
    else
    {
        assert ("Invalid polyhedral type");
    }
}

GEOSTATS_INLINE
void set_estimated_value_to_cell (const uint pid, const double &val, VolumeMesh &m)
{
    m.poly_data(pid).estimated = val;
}

GEOSTATS_INLINE
void set_uncertainty_value_to_cell (const uint pid, const double &val, VolumeMesh &m)
{
    m.poly_data(pid).uncertainty = val;
}

GEOSTATS_INLINE
double get_estimated_value_from_cell (const uint pid, VolumeMesh &m)
{
    return m.poly_data(pid).estimated;
}

GEOSTATS_INLINE
double get_uncertainty_value_from_cell (const uint pid, VolumeMesh &m)
{
    return m.poly_data(pid).uncertainty;
}

GEOSTATS_INLINE
bool point_is_same_side(const cinolib::vec3d v1,
                        const cinolib::vec3d v2,
                        const cinolib::vec3d v3,
                        const cinolib::vec3d v4,
                        const cinolib::vec3d p)
{
    cinolib::vec3d normal = (v2 - v1).cross(v3 - v1);
    double dotV4 = normal.dot(v4 - v1);
    double dotP = normal.dot(p - v1);

    return (std::signbit(dotV4) == std::signbit(dotP));
}


}
