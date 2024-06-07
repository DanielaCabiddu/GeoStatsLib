#ifndef STATISTICS_DATA_STRUCTURES_HPP
#define STATISTICS_DATA_STRUCTURES_HPP

#include <cmath>
#include <iostream>
#include <vector>


const double DEG2RAD = 3.141592654 / 180.0;
const double EPSILON = 1.0e-20;

enum variogram_type{
    GAUSSIAN,
    LINEAR,
    EXPONENTIAL,
    SPHERIC,
    DEFAULT
};


typedef struct
{
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    double val = 0.0;
}
InputData;

//Set rotation matrix for variogram

void setrot(double ang1, double ang2, double ang3, double anis1, double anis2,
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

double sqdist(double x1, double y1, double z1, double x2, double y2, double z2, std::vector<std::vector<double>> rotmat) {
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
std::vector<std::vector<double>> rotationMatrix(double roll, double pitch, double azimuth)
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
std::vector<double> rotateDirection(const std::vector<std::vector<double>>& rotmat, double u, double v, double w) {
    return {{
        rotmat[0][0]*u + rotmat[0][1]*v + rotmat[0][2]*w,
        rotmat[1][0]*u + rotmat[1][1]*v + rotmat[1][2]*w,
        rotmat[2][0]*u + rotmat[2][1]*v + rotmat[2][2]*w
    }};
}

// Calcola la lunghezza dell'asse di un elissoide in una direzione arbitraria
double axisLength(double a, double b, double c, double u, double v, double w)
{
    double denominator = (u*u)/(a*a) + (v*v)/(b*b) + (w*w)/(c*c);
    return std::sqrt(1 / denominator);
}

// Calcola il vettore distanza tra due punti
std::vector<double> distanceVector(double x1, double y1, double z1, double x2, double y2, double z2) {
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
bool isDistanceVectorGreaterThanAxis(double a, double b, double c, const std::vector<std::vector<double>>& rotmat, double x1, double y1, double z1, double x2, double y2, double z2)
{
    auto distVec = distanceVector(x1, y1, z1, x2, y2, z2);
    auto dir = rotateDirection(rotmat, distVec[0], distVec[1], distVec[2]);
    double dist = std::sqrt(dir[0]*dir[0] + dir[1]*dir[1] + dir[2]*dir[2]);
    double axis_len = axisLength(a, b, c, dir[0], dir[1], dir[2]);
    return dist > axis_len;
}


struct Variogram
{
public:
    double nugget = 0.0;
    double sill = 0.0;
    variogram_type type = SPHERIC;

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
    std::vector<std::vector<double>> rotmat;

   // Variogram_2D v2;
    covariance();

    covariance(Variogram vario)
    {
        rotmat = std::vector<std::vector<double>>(3,std::vector<double>(3));
        v = vario;
        double ang1 = v.get_azimuth(), ang2 = v.get_roll(), ang3 = v.get_pitch(), anis1 = v.get_minrange()/v.get_maxrange() , anis2 = v.get_zrange() / v.get_maxrange() ;

        setrot(ang1, ang2, ang3, anis1, anis2, rotmat);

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

    inline double operator()(const double P1x, const double P1y, const double P1z,
                             const double P2x, const double P2y, const double P2z) const
    {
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
            double cov = 0.0;
            if(h<a)
            {
                double esp = ((3.0 * h) / (2.0 *a)) - (0.5 * pow(h/a, 3));
                cov = 1-esp;
            }
            else
                cov = 0;
            if(h==0.0)
                return c + c0 ;
            else
                return c * cov;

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
            double cov = 0.0;
            if(h<a)
            {
                double esp = ((3.0 * h) / (2.0 *a)) - (0.5 * pow(h/a, 3));
                cov = esp;
            }
            else
                cov = 0;

            return c - cov;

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
        double e = 2.71828182846f;

        int MAXROT = 1; // Set your desired size here
      //  std::vector<std::vector<double>> rotmat( 3, std::vector<double>(3));

        // Now `rotmat` is a 3D vector with size 1x3x3, initialized with zeros.
        // You can pass `rotmat` to your `setrot` function.

        // Example usage of setrot function:

       // setrot(ang1, ang2, ang3, anis1, anis2, rotmat);

      //  double x1 =  18.221   , y1 = -6.744, z1 = 0.5;
      //  double x2 = 18.0865, y2 =  -6.28878, z2 = 0.5;

        // Calculate squared distance
        double distance = sqdist(P1x, P1y, P1z, P2x, P2y, P2z, rotmat);

        // Output the squared distance
        //std::cout << "Squared Distance: " << distance << std::endl;

        double h = sqrt(distance);

        //double h = sqrt(pow(P1x - P2x, 2) + pow(P1y - P2y, 2) + pow(P1z - P2z, 2));

        double dx = P2x - P1x;
        double dy = P2y - P1y;
        double dz = P2z - P1z;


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
            double cov = 1.0;
            if(h<a)
            {
                double esp = ((3.0 * h) / (2.0 *a)) - (0.5 * pow(h/a, 3));
                cov = c-esp;
            }
            else
                cov = c;
            if(h==0.0)
                return c + c0;
            else
                return c ;

            break;

        }
        case variogram_type::EXPONENTIAL:
        {
            double cov = 1.0;
            double esp = -3.*(h/a);

            cov =   c * exp(esp);
            if(h==0)
                return c +c0;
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
