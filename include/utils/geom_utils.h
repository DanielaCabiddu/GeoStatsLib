#ifndef GEOM_UTILS_H
#define GEOM_UTILS_H

#include "kdtree.h"
#include "point.h"
#include <vector>
typedef point__<double, 3,1> point3d;
typedef kdtree<double, 3,1> tree3d;


///
/// \brief get_octant
/// \param pt1
/// \param pt2
/// \return the number of the octant where the point pt2 belong to
///

int get_octant(point3d pt1, point3d pt2)
{
    double d0 = pt1.get(0) - pt2.get(0);
    double d1 = pt1.get(1) - pt2.get(1);
    double d2 = pt1.get(2) - pt2.get(2);

    if(d0 >= 0 && d1 >= 0 && d2 >= 0 )
        return 0;
    if(d0 >= 0 && d1 < 0 && d2 >= 0 )
        return 1;
    if(d0 < 0 && d1 < 0 && d2 >= 0 )
        return 2;
    if(d0 < 0 && d1 >= 0 && d2 >= 0 )
        return 3;
    if(d0 >= 0 && d1 >= 0 && d2 < 0 )
        return 4;
    if(d0 >= 0 && d1 < 0 && d2 < 0 )
        return 5;
    if(d0 < 0 && d1 < 0 && d2 < 0 )
        return 6;
    if(d0 < 0 && d1 >= 0 && d2 < 0 )
        return 7;

}

///
/// \brief get_nearest_by_octanct
/// \param tree
/// \param pt
/// \param range
/// \param num_per_octanct
/// \return
///
std::vector<point3d> get_nearest_by_octanct(tree3d &tree, point3d pt, double range, int num_per_octanct = 4)
{
    std::vector<point3d> nearest_points = tree.range_search(pt,range);
    std::vector<std::vector<point3d>> points_by_octant (8);

    for( int n = nearest_points.size()-1; n >= 0; n--){
        int oct = get_octant(pt,nearest_points.at(n));
        if( points_by_octant.at(oct).size() < num_per_octanct)
            points_by_octant.at(oct).push_back(nearest_points.at(n));

    }

    nearest_points.clear();
    for(std::vector<point3d> v:points_by_octant)
        for(point3d p:v){
            nearest_points.push_back( p );
        }

    return nearest_points;
}




#endif // GEOM_UTILS_H
