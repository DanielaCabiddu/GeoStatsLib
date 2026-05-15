#ifndef STATISTICS_DATA_STRUCTURES_HPP
#define STATISTICS_DATA_STRUCTURES_HPP

#define _USE_MATH_DEFINES
#include <algorithm>
#include <cmath>
#include <math.h>
#include <iostream>
#include <vector>

#include "variogram.h"


const double DEG2RAD = 3.141592654 / 180.0;
const double EPSILON = 1.0e-20;

typedef struct
{
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    double val = 0.0;
}
InputData;

//Set rotation matrix for variogram

inline void setrot(double ang1, double ang2, double ang3, double anis1, double anis2,
            std::vector<std::vector<double>>& rotmat) {
    double afac1, afac2, sina, sinb, sint, cosa, cosb, cost;

    if (ang1 >= 0.0 && ang1 < (270)) {
        double alpha = (90 - ang1) * DEG2RAD;
        double beta = -1.0 * ang2 * DEG2RAD;
        double theta = ang3 * DEG2RAD;

        sina = sin(alpha);
        sinb = sin(beta);
        sint = sin(theta);
        cosa = cos(alpha);
        cosb = cos(beta);
        cost = cos(theta);

        afac1 = 1.0 / std::max(anis1, EPSILON);
        afac2 = 1.0 / std::max(anis2, EPSILON);

        rotmat[0][0] = cosb * cosa;
        rotmat[0][1] = cosb * sina;
        rotmat[0][2] = -sinb;
        rotmat[1][0] = afac1 * (-cost * sina + sint * sinb * cosa);
        rotmat[1][1] = afac1 * (cost * cosa + sint * sinb * sina);
        rotmat[1][2] = afac1 * (sint * cosb);
        rotmat[2][0] = afac2 * (sint * sina + cost * sinb * cosa);
        rotmat[2][1] = afac2 * (-sint * cosa + cost * sinb * sina);
        rotmat[2][2] = afac2 * (cost * cosb);
    }
}

inline double sqdist(double x1, double y1, double z1, double x2, double y2, double z2, std::vector<std::vector<double>> rotmat) {
    // Declare local variables
    double dx, dy, dz;
    double sqdist = 0.0;

    // Compute component distance vectors
    dx = x1 - x2;
    dy = y1 - y2;
    dz = z1 - z2;


    // Calculate the squared distance accounting for the anisotropy and rotation
    for (int i = 0; i < 3; ++i) {
        double cont = rotmat[i][0] * dx + rotmat[i][1] * dy + rotmat[i][2] * dz;
        sqdist += cont * cont;
    }

    return sqdist;
}

// Rotazione e distanza per anisotropia


// Calcola la matrice di rotazione da un angolo di rotazione
/**
 * Calculates the rotation matrix based on the given roll, pitch, and azimuth angles.
 *
 * @param roll The roll angle in degrees.
 * @param pitch The pitch angle in degrees.
 * @param azimuth The azimuth angle in degrees.
 * @return The rotation matrix as a 3x3 array of doubles.
 */
inline std::vector<std::vector<double>> rotationMatrix(double roll, double pitch, double azimuth)
{
    // Converti l'azimuth in senso orario dal nord
    azimuth = 90 - azimuth;
    azimuth = azimuth * M_PI / 180.0;
    roll = roll * M_PI / 180.0;
    pitch = pitch * M_PI / 180.0;

    // Calcola i coseni e i seni degli angoli di rotazione
    double cr = std::cos(roll), sr = std::sin(roll);
    double cp = std::cos(pitch), sp = std::sin(pitch);
    double ca = std::cos(azimuth), sa = std::sin(azimuth);

    // Calcola la matrice di rotazione
    return {{
        {{ca*cp, ca*sp*sr - sa*cr, ca*sp*cr + sa*sr}},
        {{sa*cp, sa*sp*sr + ca*cr, sa*sp*cr - ca*sr}},
        {{-sp,   cp*sr,            cp*cr}}
    }};
}

// Applica una matrice di rotazione a una direzione
inline std::vector<double> rotateDirection(const std::vector<std::vector<double>>& rotmat, double u, double v, double w) {
    return {{
        rotmat[0][0]*u + rotmat[0][1]*v + rotmat[0][2]*w,
        rotmat[1][0]*u + rotmat[1][1]*v + rotmat[1][2]*w,
        rotmat[2][0]*u + rotmat[2][1]*v + rotmat[2][2]*w
    }};
}

// Calcola la lunghezza dell'asse di un elissoide in una direzione arbitraria

inline double axisLength(double a, double b, double c, double u, double v, double w)
{

    double uu = atan2(w, sqrt(pow(u, 2) + pow(v, 2)));
    double vv = atan2(v, u);

    // Calcola l'equazione parametrica dell'ellissoide restituendo x, y, z dei punti sull'ellissoide
    double x = a * cos(uu) * cos(vv);
    double y = b * cos(uu) * sin(vv);
    double z = c * sin(uu);

    return std::sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2));
}

// Calcola il vettore distanza tra due punti
inline std::vector<double> distanceVector(double x1, double y1, double z1, double x2, double y2, double z2) {
    return {{x2 - x1, y2 - y1, z2 - z1}};
}

// Verifica se il vettore distanza è maggiore dell'asse dell'elissoide passante per i due punti
/**
 * Determines whether the distance vector between two points is greater than the axis length.
 *
 * @param a The first component of the ellipsoid axis.
 * @param b The second component of the ellipsoid axis.
 * @param c The third component of the ellipsoid axis.
 * @param rotmat The rotation matrix used to transform the distance vector.
 * @param x1 The x-coordinate of the first point.
 * @param y1 The y-coordinate of the first point.
 * @param z1 The z-coordinate of the first point.
 * @param x2 The x-coordinate of the second point.
 * @param y2 The y-coordinate of the second point.
 * @param z2 The z-coordinate of the second point.
 * @return True if the distance vector is greater than the axis length, false otherwise.
 */
inline bool isDistanceVectorGreaterThanAxis(double a, double b, double c, const std::vector<std::vector<double>>& rotmat, double x1, double y1, double z1, double x2, double y2, double z2)
{

    std::vector<double> distVec = distanceVector(x1, y1, z1, x2, y2, z2);
    double u = atan2(distVec[2], sqrt(pow(distVec[0], 2) + pow(distVec[1], 2)));
    double v = atan2(distVec[1], distVec[0]);
    double vdeg = v * 180.0 / M_PI;
    double udeg = u * 180.0 / M_PI;

    std::vector<double> direction = {cos(u) * cos(v), cos(u) * sin(v), sin(u)};
    auto dir = rotateDirection(rotmat, direction[0], direction[1], direction[2]);
    //
    double dist = std::sqrt(pow(x1-x2,2) + pow(y1-y2,2) + pow(z1-z2,2));
    double axis_len = axisLength(a, b, c, dir[0], dir[1], dir[2]);

    return dist > axis_len;
}


struct Variogram
{
public:
    double nugget = 0.0;
    double sill = 0.0;
    variogram_type type = SPHERIC;

    // Optional multi-structure (nested) representation. When non-empty, the
    // covariance constructor below switches to the nested evaluation path so
    // that all structures contribute to kriging/simulation. The legacy fields
    // (nugget, sill, range_*, azimuth, roll, pitch) are still used to
    // describe the search neighborhood ellipsoid.
    std::vector<variogram_structure> nested_structures;

    bool has_nested_structures() const { return !nested_structures.empty(); }

    double get_degrees( double rad)
    {
        const double halfC = M_PI / 180;

        return rad / halfC;
    }

    double get_radians( double deg)
    {
        const double halfC = M_PI / 180;

        return deg * halfC;
    }


private:
    double range = 0.0;
    double range_min = 0.0;
    double range_max = 0.0;
    double range_z = 0.0;
    double azimuth = 0.0;
    double roll = 0.0, pitch = 0.0;



public:
    void set_range(double r){
        range_z = range_min = range_max = range = r;


    }

    void set_range(double r_min, double r_max){
        range_min = r_min;
        range_max = r_max;
        range_z = r_min;
    }

    void set_range(double r_min, double r_max, double r_z){
        range_min = r_min;
        range_max = r_max;
        range_z = r_z;
    }

    void set_azimuth(double a_deg)
    {
        azimuth = get_radians( a_deg );
    }

    void set_roll(double a_deg)
    {
        roll = get_radians( a_deg );
    }

    void set_pitch(double a_deg)
    {
        pitch = get_radians( a_deg );
    }


 /*   double get_range (double azmth_rad, double phi_rad = 0) const
    {
        double bck_rotation = azmth_rad - azimuth;

        phi_rad = phi_rad + M_PI/2.0;

        double x = range_max * cos( bck_rotation ) * sin( phi_rad );
        double y = range_min * sin( bck_rotation ) * sin( phi_rad );
        double z = range_z * cos( phi_rad );

        return sqrt((x * x) + (y * y) + (z * z));
    }*/

    double get_maxrange () const { return this->range_max; }
    double get_minrange () const { return this->range_min; }
    double get_zrange () const { return this->range_z; }


    double get_azimuth ()
    {

        return get_degrees( azimuth );
    }

    double get_roll ()
    {
        return get_degrees( roll );
    }

    double get_pitch ()
    {
        return get_degrees( pitch );
    }
};

struct Variogram_3D
{
    double nugget = 0.0;
    double sill = 0.0;
    double range_min = 0.0;
    double range_max = 0.0;
    double range_med = 0.0;
    double azimuth = 0.0;
    double roll = 0.0;
    double dip = 0.0;
    variogram_type type = EXPONENTIAL;
};




class covariance
{
public:
    Variogram v;
    variogram nested_v;
    bool use_nested_variogram = false;
    std::vector<std::vector<double>> rotmat;

   // Variogram_2D v2;
    covariance();

    covariance(Variogram vario)
    {
        rotmat = std::vector<std::vector<double>>(3,std::vector<double>(3));
        v = vario;
        double ang1 = v.get_azimuth(), ang2 = v.get_roll(), ang3 = v.get_pitch(), anis1 = v.get_minrange()/v.get_maxrange() , anis2 = v.get_zrange() / v.get_maxrange() ;

        setrot(ang1, ang2, ang3, anis1, anis2, rotmat);

        // If the legacy variogram carries nested structures, mirror them into
        // the multi-structure representation so kriging/simulation evaluate
        // the full nested model via nested_covariance().
        if (vario.has_nested_structures())
        {
            nested_v = variogram();
            nested_v.clear_structures();
            nested_v.nugget = vario.nugget;
            nested_v.structures = vario.nested_structures;
            nested_v.sync_legacy_fields();
            use_nested_variogram = true;
        }
    }

    covariance(const variogram &vario)
    {
        rotmat = std::vector<std::vector<double>>(3, std::vector<double>(3, 0.0));
        nested_v = vario;
        use_nested_variogram = true;

        v.nugget = nested_v.nugget;
        v.sill = nested_v.total_partial_sill();
        v.type = DEFAULT;

        double max_search_range = std::max(nested_v.range_max, nested_v.range);
        double min_search_range = max_search_range;
        double azimuth_deg = 0.0;

        if (nested_v.has_nested_structures())
        {
            if (nested_v.structures.size() == 1)
            {
                const variogram_structure &component = nested_v.structures.front();
                max_search_range = std::max(component.range_max, component.range);
                min_search_range = (component.range_min > 0.0) ? component.range_min : max_search_range;
                azimuth_deg = component.get_azimuth();

                if (component.type == "Sph") v.type = SPHERIC;
                else if (component.type == "Gau") v.type = GAUSSIAN;
                else if (component.type == "Exp") v.type = EXPONENTIAL;
            }

            for (size_t i = 0; i < nested_v.structures.size(); ++i)
            {
                const variogram_structure &component = nested_v.structures.at(i);
                max_search_range = std::max(max_search_range,
                                            std::max(component.range_max, component.range));
            }
        }

        if (max_search_range <= EPSILON)
            max_search_range = 1.0;
        if (min_search_range <= EPSILON)
            min_search_range = max_search_range;

        // SGS still uses covar.v for search neighborhood and kriging variance.
        // If there is only one fitted structure, reuse its actual ellipse; otherwise use
        // a conservative isotropic envelope spanning the nested model.
        if (nested_v.has_nested_structures() && nested_v.structures.size() == 1)
            v.set_range(min_search_range, max_search_range, max_search_range);
        else
            v.set_range(max_search_range, max_search_range, max_search_range);

        v.set_azimuth(azimuth_deg);
        v.set_roll(0.0);
        v.set_pitch(0.0);

        rotmat[0][0] = 1.0;
        rotmat[1][1] = 1.0;
        rotmat[2][2] = 1.0;
    }

   // covariance(Variogram_2D vario) { v2 = vario; }

    void calculateVersor(double azimuth, double roll, double pitch, std::vector<double> &versor) const
    {
        // Convert angles from degrees to radians
        double azimuthRad = azimuth * M_PI / 180.0;
        double rollRad = roll * M_PI / 180.0;
        double pitchRad = pitch * M_PI / 180.0;

        // Calculate the versor components
        versor[0] = std::cos(azimuthRad) * std::cos(pitchRad);
        versor[1] = std::sin(azimuthRad) * std::cos(pitchRad);
        versor[2] = std::sin(pitchRad);

        // Rotate the versor by the roll angle
        double cosRoll = std::cos(rollRad);
        double sinRoll = std::sin(rollRad);

        double tempX = versor[0];
        double tempY = cosRoll * versor[1] - sinRoll * versor[2];
        double tempZ = sinRoll * versor[1] + cosRoll * versor[2];

        // Update the versor with the final result
        versor[0] = tempX;
        versor[1] = tempY;
        versor[2] = tempZ;
    }

    inline double nested_structure_covariance(const variogram_structure &component,
                                              const double P1x,
                                              const double P1y,
                                              const double P1z,
                                              const double P2x,
                                              const double P2y,
                                              const double P2z) const
    {
        const double max_range = std::max(component.range_max, EPSILON);
        const double min_range = (component.range_min > 0.0) ? component.range_min : max_range;
        const double anis1 = min_range / max_range;

        std::vector<std::vector<double>> component_rot(3, std::vector<double>(3, 0.0));
        setrot(component.get_azimuth(), 0.0, 0.0, anis1, 1.0, component_rot);

        const double h = std::sqrt(std::max(0.0,
                                            sqdist(P1x, P1y, P1z,
                                                   P2x, P2y, P2z,
                                                   component_rot)));

        if (component.type == "Sph")
        {
            if (h <= 0.0)
                return component.sill;
            if (h >= max_range)
                return 0.0;

            const double ratio = h / max_range;
            return component.sill * (1.0 - (1.5 * ratio) + (0.5 * ratio * ratio * ratio));
        }

        if (component.type == "Gau")
            return component.sill * std::exp(-(h * h) / (max_range * max_range));

        return component.sill * std::exp(-(h / max_range));
    }

    inline double nested_covariance(const double P1x,
                                    const double P1y,
                                    const double P1z,
                                    const double P2x,
                                    const double P2y,
                                    const double P2z) const
    {
        const double dx = P1x - P2x;
        const double dy = P1y - P2y;
        const double dz = P1z - P2z;
        const double euclidean_distance = std::sqrt((dx * dx) + (dy * dy) + (dz * dz));

        if (!nested_v.has_nested_structures())
        {
            if (euclidean_distance <= EPSILON)
                return nested_v.total_sill();

            return give_cov_from_lag(nested_v, euclidean_distance);
        }

        if (euclidean_distance <= EPSILON)
            return nested_v.total_sill();

        double cov = 0.0;
        for (size_t i = 0; i < nested_v.structures.size(); ++i)
            cov += nested_structure_covariance(nested_v.structures.at(i),
                                               P1x, P1y, P1z,
                                               P2x, P2y, P2z);

        return cov;
    }

    inline double operator()(const double P1x, const double P1y, const double P1z,
                             const double P2x, const double P2y, const double P2z) const
    {
        if (use_nested_variogram)
            return nested_covariance(P1x, P1y, P1z, P2x, P2y, P2z);

        double e = 2.71828182846f;
        double h = sqdist(P1x, P1y, P1z, P2x, P2y, P2z, rotmat);


        //   cout<<h<<" "<<c * exp(-3.0*(double)(pow(h, 2) / pow(a, 2)))<<endl;
        //   return c * exp(-3 * h / a);

        double a = v.get_maxrange();
        double c = v.sill;
        double c0 = v.nugget;


        switch(v.type)
        {
        case variogram_type::SPHERIC:
        {
            // NOTE: here h is the (possibly anisotropic) *squared* distance
            // returned by sqdist(). Use the actual distance for the spherical model.
            const double hdist = std::sqrt(std::max(0.0, h));

            if (hdist <= 0.0) return c + c0;
            if (a <= 0.0)     return 0.0;
            if (hdist >= a)   return 0.0;

            const double r = hdist / a;
            const double shape = 1.0 - 1.5 * r + 0.5 * r * r * r;
            return c * shape;

            break;
        }
        case variogram_type::EXPONENTIAL:
        {
            double cov = 0.0;
            double esp = - (abs(h) / a);
            cov =  exp(esp);
            if(h == 0)
                return c * cov;
            else
                return c * cov + c0;
            break;
        }
        case variogram_type::GAUSSIAN:
        {
            double cov = 0.0;
            double esp = - 1*(pow(h, 2) / pow( a, 2));

            cov =  1 - pow(e, esp);
            //    cov = 1 - exp(esp);
            return c * cov + c0;

            break;
        }
        case variogram_type::LINEAR:
        {
            double cov = 0.0;
            cov =  h / a;
            return c * cov + c0;
            break;
        }
        default:
        {
            double cov = 0.0;
            double esp = - (pow(h, 1) / pow(3 * a, 1));
            cov =  1 - pow(e, esp);
            return c * cov + c0;
            break;
        }
        }

    }

    inline double operator()(double h, double azimuth = 0, double roll = 0, double pitch = 0) const
    {
        if (use_nested_variogram)
        {
            std::vector<double> vers(3);
            calculateVersor(azimuth, roll, pitch, vers);
            return nested_covariance(0.0, 0.0, 0.0,
                                     h * vers[0], h * vers[1], h * vers[2]);
        }

        double e = 2.71828182846f;
        std::vector<double> vers(3);
        calculateVersor(azimuth,roll,pitch,vers);
        h = h * sqdist(vers[0],vers[1],vers[2],0,0,0,rotmat);


        double a = v.get_maxrange();//v.get_range(azimuth, roll, pitch);
        double c = v.sill;
        double c0 = v.nugget;

        //   cout<<h<<" "<<c * exp(-3.0*(double)(pow(h, 2) / pow(a, 2)))<<endl;
        //   return c * exp(-3 * h / a);


        switch(v.type)
        {
        case variogram_type::SPHERIC:
        {
            // In this overload h is scaled by sqdist(), so treat it as a squared distance.
            const double hdist = std::sqrt(std::max(0.0, h));

            if (hdist <= 0.0) return c + c0;
            if (a <= 0.0)     return 0.0;
            if (hdist >= a)   return 0.0;

            const double r = hdist / a;
            const double shape = 1.0 - 1.5 * r + 0.5 * r * r * r;
            return c * shape;

            break;
        }
        case variogram_type::EXPONENTIAL:
        {
            double cov = 0.0;
            double esp = - (1*h / a);
            cov =   pow(e, esp);
            return c * cov ;
            break;
        }
        case variogram_type::GAUSSIAN:
        {
            double cov = 0.0;
            double esp = - 1*(pow(h, 2) / pow( a, 2));

            cov =  pow(e, esp);
            //    cov = 1 - exp(esp);
            return c * cov ;

            break;
        }
        case variogram_type::LINEAR:
        {
            double cov = 0.0;
            cov =  h / a;
            return c * cov + c0;
            break;
        }
        default:
        {
            double cov = 0.0;
            double esp = - (pow(h, 1) / pow(3 * a, 1));
            cov =  1 - pow(e, esp);
            return c * cov + c0;
            break;
        }
        }

    }


    inline double getCov (const double P1x, const double P1y, const double P1z,
                          const double P2x, const double P2y, const double P2z)
    {
        if (use_nested_variogram)
            return nested_covariance(P1x, P1y, P1z, P2x, P2y, P2z);

        double e = 2.71828182846f;

        int MAXROT = 1;


        // Calculate squared distance
        double distance = sqdist(P1x, P1y, P1z, P2x, P2y, P2z, rotmat);


        double h = sqrt(distance);

        //double h = sqrt(pow(P1x - P2x, 2) + pow(P1y - P2y, 2) + pow(P1z - P2z, 2));

        double a = v.get_maxrange();
        //double a = v.get_range(azimuth, phi);
        double c = v.sill;
        double c0 = v.nugget;
        //rotmat->resize(0);
        //   cout<<h<<" "<<c * exp(-3.0*(double)(pow(h, 2) / pow(a, 2)))<<endl;
        //   return c * exp(-3 * h / a);


        switch(v.type)
        {
        case variogram_type::SPHERIC:
        {
            // Spherical covariance model consistent with the fitted variogram:
            // gamma(h)=c0 + c*(1.5 r - 0.5 r^3) for 0<h<a, gamma(h)=c0+c for h>=a
            // => C(h)=c*(1 - 1.5 r + 0.5 r^3) for 0<h<a, C(h)=0 for h>=a,
            // and C(0)=c0+c (nugget on the diagonal only).
            if (h <= 0.0) return c + c0;
            if (a <= 0.0) return 0.0;
            if (h >= a)   return 0.0;

            const double r = h / a;
            const double shape = 1.0 - 1.5 * r + 0.5 * r * r * r;
            return c * shape;

            break;

        }
        case variogram_type::EXPONENTIAL:
        {
            double cov = 1.0;
            double esp = -1.*(h/a);

            cov =   c * exp(esp);
            if(h==0)
                return c + c0 ;
            return (cov);
            break;
        }
        case variogram_type::GAUSSIAN:
        {
            double cov = 1.0;
            double esp = -1.0 * (3 * pow(h, 2) / pow( a, 2));
            cov =  c * exp(esp) ;
            if(h==0)
                return c + c0;
            return (cov);

            break;
        }
        case variogram_type::LINEAR:
        {
            double cov = 0.0;
            cov =  h / a;
            return c * cov + c0;
            break;
        }
        default:
        {
            double cov = 1.0;
            double esp = - (h / a);
            cov =   c * exp(esp);
            if(h==0)
                return c+c0/*+c0*/;
            return (cov);
            break;
        }
        }
        return 0;
    }
};


typedef struct
{
    std::vector<double> estimates;
    std::vector<double> uncertainties;
}
SGSResults;

#endif // STATISTICS_DATA_STRUCTURES_HPP
