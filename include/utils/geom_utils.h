#ifndef GEOM_UTILS_H
#define GEOM_UTILS_H

#ifdef GEOSTATLIB_USES_FLANN
#include "nn_search.h"
#endif
//#include "nano_nn_search.h"
#include "kdtree.h"

#include "point.h"
#include "geostatslib/statistics/data_structures.h"
#include <vector>
typedef point__<double, 3,1> point3d;

#ifdef GEOSTATLIB_USES_FLANN
typedef nn_search<double,3,1> nn_search3d;
//typedef nano_nn_search<double,3,1> nano_nn_search3d;
#endif
typedef kdtree<double, 3,1> tree3d;

///
/// \brief dist
/// \param P2
/// \param P1
/// \return
///
double dist(const point3d &P2, const point3d &P1)
{
    // Point P1 = N1.location();

    double h = sqrt(pow(P1.get(0) - P2.get(0), 2) + pow(P1.get(1) - P2.get(1), 2) + pow(P1.get(2) - P2.get(2), 2));

    return h;
}


///
/// \brief get_octant
/// \param pt1
/// \param pt2
/// \return the number of the octant where the point pt2 belong to
///

int get_octant(point3d &pt1, point3d &pt2)
{
    double d0 = pt1.get(0) - pt2.get(0);
    double d1 = pt1.get(1) - pt2.get(1);
    double d2 = pt1.get(2) - pt2.get(2);

    if(d0 >= 0 && d1 >= 0 && d2 >= 0 )
        return 0;
    if(d0 >= 0 && d1 < 0 && d2 >= 0 )
        return 1;
    if(d0 >= 0 && d1 >= 0 && d2 < 0 )
        return 4;
    if(d0 >= 0 && d1 < 0 && d2 < 0 )
        return 5;
    if(d0 < 0 && d1 < 0 && d2 >= 0 )
        return 2;
    if(d0 < 0 && d1 >= 0 && d2 >= 0 )
        return 3;
    if(d0 < 0 && d1 < 0 && d2 < 0 )
        return 6;
    if(d0 < 0 && d1 >= 0 && d2 < 0 )
        return 7;

    return INT_MAX;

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

    std::vector<std::vector<point3d>>().swap(points_by_octant);
    return nearest_points;
}

double get_search_radius(const double P1x, const double P1y, const double P1z,
                         const double P2x, const double P2y, const double P2z,
                         double azimuth,double max_search_r,double min_search_r)
{
    azimuth = (azimuth/180)*M_PI;

    //double e = 2.71828182846f;
    double h = sqrt( pow(P1x - P2x, 2) + pow(P1y - P2y, 2) + pow(P1z - P2z, 2) );

    double dx = P2x - P1x;
    double dy = P2y - P1y;
    double dz = P2z - P1z;

    double v1 = atan2( dx, dy ); // versore
    double phi = 0;
    if(h > 0)
        phi = asin(dz / h);


    double bck_rotation = v1 - azimuth;

    phi = phi + M_PI/2.0;

    double x = max_search_r * cos( bck_rotation ) * sin( phi );
    double y = min_search_r * sin( bck_rotation ) * sin( phi );
    double z = 0 * cos( phi );

    return sqrt((x * x) + (y * y) + (z * z));

}


#ifdef GEOSTATLIB_USES_FLANN
///
/// \brief get_nearest_by_octanct
/// \param tree
/// \param pt
/// \param range
/// \param v
/// \param num_per_octanct
/// \param max_NN_searched
/// \return
///
std::vector<point3d> get_nearest_by_octanct(nn_search3d &tree, point3d &pt, double range, Variogram v,
                                            int num_per_octanct = 4, unsigned int max_NN_searched = 40, double search_scale = 1.5)
{

   
    std::vector<double> dists;
    dists.reserve(max_NN_searched);
    // std::vector<std::vector<double>> rotmat;


    // rotmat = std::vector<std::vector<double>>(3,std::vector<double>(3));
    double ang1 = v.get_azimuth(), ang2 = v.get_roll(), ang3 = v.get_pitch(), anis1 = v.get_minrange()/v.get_maxrange() , anis2 = v.get_zrange() / v.get_maxrange();

    auto rotmat = rotationMatrix(v.get_roll(), v.get_pitch(), v.get_azimuth());
    std::vector<point3d> nearest_points = tree.range_search(pt,search_scale * range,dists,max_NN_searched);
    //   std::vector<point3d> nearest_points = tree.k_nearest(pt,range);

    
    
    std::vector<std::vector<point3d>> points_by_octant (8);
    /*
    for(int i= nearest_points.size()-1; i>0;i--)
    {
        if( sqrt(dists.at(i)) > get_search_radius(pt.get(0),pt.get(1),pt.get(2),
                                                               nearest_points.at(i).get(0),
                                                               nearest_points.at(i).get(1),
                                                               nearest_points.at(i).get(2),
                                                               v.get_azimuth(),
                                                               v.get_maxrange(),
                                                               v.get_minrange()) )
        {


            nearest_points.erase(nearest_points.begin() + i);
        }
    }
*/


    size_t is_full = points_by_octant.size();
    std::vector<bool> not_have_enough_samples(points_by_octant.size(),true);
    for( int n = 0; n < nearest_points.size(); n++){
        int oct = get_octant(pt,nearest_points.at(n));
        if(not_have_enough_samples.at(oct))
        {
            if( points_by_octant.at(oct).size() < num_per_octanct
                &&
                !isDistanceVectorGreaterThanAxis(search_scale*v.get_maxrange(), search_scale*v.get_minrange(), search_scale*v.get_zrange(),
                                                 rotmat,
                                                 pt.get(0), pt.get(1), pt.get(2),
                                                 nearest_points.at(n).get(0), nearest_points.at(n).get(1), nearest_points.at(n).get(2)
                                                 ))
                // sqdist(nearest_points.at(n).get(0), nearest_points.at(n).get(1), nearest_points.at(n).get(2),
                //                                                             pt.get(0), pt.get(1), pt.get(2), rotmat) < dists.at(n)*dists.at(n))
                points_by_octant.at(oct).push_back(nearest_points.at(n));
            else if(points_by_octant.at(oct).size() >= num_per_octanct)
            {
                is_full--;
                not_have_enough_samples.at(oct) = false;
            }
        }
        if(is_full<=0) break;
    }


    nearest_points.clear();

    for(std::vector<point3d> &v:points_by_octant)
        for(point3d p:v)
        {

            nearest_points.push_back( p );
        }
    //dists.clear();
    std::vector<double>().swap(dists);
    std::vector<std::vector<point3d>>().swap(points_by_octant);
    return nearest_points;
}
#endif


/*
///
/// \brief get_nearest_by_octanct
/// \param tree
/// \param pt
/// \param range
/// \param num_per_octanct
/// \return
///
std::vector<point3d> get_nearest_by_octanct(nano_nn_search3d &tree, point3d pt, double range, Variogram v, int num_per_octanct = 4)
{
    std::vector<double> dists;
    std::vector<point3d> nearest_points = tree.range_search(pt,range,dists);
    std::vector<std::vector<point3d>> points_by_octant (8);

    for(int i= nearest_points.size()-1; i>0;i--)
    {
        if( sqrt(dists.at(i)) > get_search_radius(pt.get(0),pt.get(1),pt.get(2),
                                                  nearest_points.at(i).get(0),
                                                  nearest_points.at(i).get(1),
                                                  nearest_points.at(i).get(2),
                                                  v.get_azimuth(),
                                                  v.get_maxrange(),
                                                  v.get_minrange()) )
        {


            nearest_points.erase(nearest_points.begin() + i);
        }
    }
    size_t is_full = points_by_octant.size();
    std::vector<bool> not_have_enough_samples(points_by_octant.size(),true);
    for( int n = 0; n < nearest_points.size(); n++){
        int oct = get_octant(pt,nearest_points.at(n));
        if(not_have_enough_samples.at(oct))
        {
            if( points_by_octant.at(oct).size() < num_per_octanct)
                points_by_octant.at(oct).push_back(nearest_points.at(n));
            else
            {
                is_full--;
                not_have_enough_samples.at(oct) = false;
            }
        }
        if(is_full<=0) break;
    }


    nearest_points.clear();
    for(std::vector<point3d> v:points_by_octant)
        for(point3d p:v){
            nearest_points.push_back( p );
        }

    return nearest_points;
}
*/

#endif // GEOM_UTILS_H
