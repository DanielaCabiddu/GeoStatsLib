#ifndef STATISTICS_DATA_STRUCTURES_HPP
#define STATISTICS_DATA_STRUCTURES_HPP

#include <cmath>
#include <iostream>
#include <vector>

enum variogram_type{
    GAUSSIAN,
    LINEAR,
    EXPONENTIAL,
    SPHERIC,
    DEFAULT
};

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



public:
    void set_range(double r){
        range_z = range_min = range_max = range = r;
    }

    void set_range(double r_min, double r_max){
        range_min = r_min;
        range_max = r_max;
        range_z = 0;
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

    double get_range (double azmth_rad, double phi_rad = 0) const
    {
        double bck_rotation = azmth_rad - azimuth;

        phi_rad = phi_rad + M_PI/2.0;

        double x = range_max * cos( bck_rotation ) * sin( phi_rad );
        double y = range_min * sin( bck_rotation ) * sin( phi_rad );
        double z = range_z * cos( phi_rad );

        return sqrt((x * x) + (y * y) + (z * z));
    }

    double get_maxrange () const { return this->range_max; }
    double get_minrange () const { return this->range_min; }

    double get_azimuth ()
    {
        return get_degrees( azimuth );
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
    double dip = 0.0;
    variogram_type type = SPHERIC;
};




class covariance
{
public:
    Variogram v;
   // Variogram_2D v2;
    covariance();

    covariance(Variogram vario) { v = vario; }

   // covariance(Variogram_2D vario) { v2 = vario; }

    inline double operator()(const double P1x, const double P1y, const double P1z,
                             const double P2x, const double P2y, const double P2z) const
    {
        double e = 2.71828182846f;
        double h = sqrt( pow(P1x - P2x, 2) + pow(P1y - P2y, 2) + pow(P1z - P2z, 2) );

        double dx = P2x - P1x;
        double dy = P2y - P1y;
        double dz = P2z - P1z;

        double azimuth = atan2( dx, dy ); // versore
        double phi = 0;
        if(h > 0)
            phi = asin(dz / h);
        double a = v.get_range( azimuth, phi );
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
                cov = 1-esp;
            }
            else
                cov = 0;
            if(h==0.0)
                return c * cov + c0 ;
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

    inline double operator()(double h, double azimuth = 0, double phi = 0) const
    {
        double e = 2.71828182846f;
        //  double h = sqrt(pow(P1.x - P2.x, 2) + pow(P1.y - P2.y, 2) + pow(P1.z - P2.z, 2));

        double a = v.get_range(azimuth, phi);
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
                cov = 1.0;

            return c * cov + c0;

            break;
        }
        case variogram_type::EXPONENTIAL:
        {
            double cov = 0.0;
            double esp = - (1*h / a);
            cov =  1 - pow(e, esp);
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


    inline double getCov (const double P1x, const double P1y, const double P1z,
                          const double P2x, const double P2y, const double P2z) const
    {
        double e = 2.71828182846f;
        double h = sqrt(pow(P1x - P2x, 2) + pow(P1y - P2y, 2) + pow(P1z - P2z, 2));

        double dx = P2x - P1x;
        double dy = P2y - P1y;
        double dz = P2z - P1z;

        double azimuth = atan2( dx, dy ); // versore
        double phi = 0;
        if(h > 0)
            phi = asin(dz / h);

        double a = v.get_range(azimuth, phi);
        double c = v.sill;
        double c0 = v.nugget;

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
                cov = 1-esp;
            }
            else
                cov = 0;
            if(h==0.0)
                return 1 ;
            else
                return c * cov;

            break;

        }
        case variogram_type::EXPONENTIAL:
        {
            double cov = 1.0;
            double esp = - (3 * h / a);
            cov =   c * exp(esp);
            if(h==0)
                return 1;
            return (cov);
            break;
        }
        case variogram_type::GAUSSIAN:
        {
            double cov = 0.0;
            double esp = -1.0 * (3 * pow(h, 2) / pow( a, 2));
            cov =  c * exp(esp) ;
            if(h==0)
                return 1;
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
                return 1/*+c0*/;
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
