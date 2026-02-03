#include "stats.h"
#include "variogram.h"

#include <algorithm>
#include <cfloat>    // per DBL_MAX
#include <cmath>
#include <iomanip>
#include <iostream>
#include <math.h>
#include <numeric>
#include <random>
#include <vector>

#define _USE_MATH_DEFINES

using namespace std;

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////

GEOSTATS_INLINE
exp_covar experimental_covariance(const vector<double> & values,
                                  const vector<double> & coord_x,
                                  const vector<double> & coord_y,
                                  const vector<double> & coord_z)
{


    exp_covar ec;

    const unsigned int dim_dati = values.size();

    vector<double> mat_covar (dim_dati*dim_dati);
    vector<double> mat_distance (dim_dati*dim_dati);

    int dim = values.size()*(values.size()-1)/2;

    vector<double> covar(dim);
    vector<double> dist(dim);

    double media = mean(values);


    int count=0;
    for(unsigned int i = 0; i < values.size(); i++)
    {
        for(unsigned int j = 0; j < values.size(); j++)
        {
            mat_covar[i*dim_dati+j]=(values[i]-media)*(values[j]-media);

            mat_distance[i*dim_dati+j]=sqrt((coord_x[i]-coord_x[j])*(coord_x[i]-coord_x[j])+
                                            (coord_y[i]-coord_y[j])*(coord_y[i]-coord_y[j]) +
                                            (coord_z[i]-coord_z[j])*(coord_z[i]-coord_z[j]));

            if(mat_distance[i*dim_dati+j]<1)
                mat_distance[i*dim_dati+j]=0;
            //se la distanza tra due punti è inferiore a 1 metro allora
            //i punti sono considerati a distanza 0

            if(mat_covar[i*dim_dati+j]<0.0001)
                mat_covar[i*dim_dati+j]=0.0001;

            if(i<j)
            {
                covar[count]=mat_covar[i*dim_dati+j];
                dist[count]=mat_distance[i*dim_dati+j];
                count+=1;
            }
        }
    }

    // COVARIANZA SPERIMENTALE

    // raggruppiamo i punti sul variogramma in modo da avere 15 coppie (distanza;cov)
    double tolerance = ((* max_element(dist.begin(),dist.end()) -
                         * min_element(dist.begin(),dist.end()))
                        /(15-1))/2;

    vector<double> seq(16);
    seq[0]=0;

    for(unsigned int j = 1; j < seq.size(); j++)
    {
        seq[j]=seq[j-1]+2*tolerance;
    }

    vector<double> e_covar_discretized(15);
    vector<uint> N_h(15);

    cout<<endl;
    cout<<"#####################################"<<endl;
    cout<<"###### EXPERIMENTAL COVARIANCE ######"<<endl;
    cout<<"#####################################"<<endl;
    for(unsigned int j = 1; j < seq.size(); j++)
    {
        vector<double> covar_discretized;
        N_h[j-1]=0;

        for(unsigned int i = 0; i < dist.size(); i++)
        {

            if(dist[i] >= (seq[j-1]-tolerance) & dist[i] < (seq[j]-tolerance))
            {
                //cout<<"variog  "<<i<<"  "<<variog[i]<<" ; "<<endl;
                N_h.at(j-1)+=1;
                covar_discretized.push_back(covar[i]);
            }
        }

        if (covar_discretized.size()>0)
            e_covar_discretized.at(j-1) = mean(covar_discretized);
        else
            e_covar_discretized.at(j-1)=0;

        cout<<N_h.at(j-1) <<" ; "<<seq.at(j-1)<<" ; "<<e_covar_discretized.at(j-1)<<endl;
    }
    cout<<"####################################"<<endl;
    cout<<"####################################"<<endl;
    cout<<endl;

    ec.N = N_h;
    ec.h = seq;
    ec.cov = e_covar_discretized;

    return ec;
}


// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////

GEOSTATS_INLINE
exp_variog experimental_variogram(const vector<double> & values,
                                  const vector<double> & coord_x,
                                  const vector<double> & coord_y,
                                  const vector<double> & coord_z)
{


    exp_variog ev;

    const unsigned int dim_dati = values.size();

    vector<double> mat_variog (dim_dati*dim_dati);
    vector<double> mat_distance (dim_dati*dim_dati);

    int dim = values.size()*(values.size()-1)/2;

    vector<double> variog(dim);
    vector<double> dist(dim);

    //cout<<"grandezza matrice: "<<values.size()<<endl;

    int count=0;
    for(unsigned int i = 0; i < values.size(); i++)
    {
        for(unsigned int j = 0; j < values.size(); j++)
        {
            mat_variog[i*dim_dati+j]=(values[i]-values[j])*(values[i]-values[j])/2;

            mat_distance[i*dim_dati+j]=sqrt((coord_x[i]-coord_x[j])*(coord_x[i]-coord_x[j])+
                                            (coord_y[i]-coord_y[j])*(coord_y[i]-coord_y[j]) +
                                            (coord_z[i]-coord_z[j])*(coord_z[i]-coord_z[j]));

            if(mat_distance[i*dim_dati+j]<1)mat_distance[i*dim_dati+j]=0;
            //se la distanza tra due punti è inferiore a 1 metro allora
            //i punti sono considerati a distanza 0

            if(mat_variog[i*dim_dati+j]<0.0001)mat_variog[i*dim_dati+j]=0.0001;

            if(i<j)
            {
                variog[count]=mat_variog[i*dim_dati+j];
                dist[count]=mat_distance[i*dim_dati+j];
                count+=1;
            }
        }
    }


    // VISUALIZZAZIONE MATRICI DELLE DISTANZE E DI COVARIANZA//
    /*
 cout<<endl;
 cout<<"#############################"<<endl;
 cout<<"DISTANZE TRA COPPIE DI PUNTI "<<dist.size()<<endl;
 cout<<"#############################"<<endl;
 for(unsigned int i = 0; i < dist.size(); i++)
 {cout<<dist[i]<<" , ";}
 cout<<endl;
 cout<<endl;
 cout<<"###########################################"<<endl;
 cout<<"COVARIANZA/VARIOGRAMMA TRA COPPIE DI PUNTI "<< variog.size()<<endl;
 cout<<"###########################################"<<endl;
 for(unsigned int i = 0; i < variog.size(); i++)
 {cout<<variog[i]<<" , ";}
 cout<<endl;

// per comunicare con R devo stare attenta agli e-005, che ho risolto mettendo dei threshold

 cout<<endl;
 cout<<"########"<<endl;
 cout<<" Gamma"<<endl;
 cout<<"########"<<endl;
 for(unsigned int i = 0; i < values.size(); i++)
 {
     for(unsigned int j = 0; j < values.size(); j++)
     {
         if(j==0) cout<<endl;
         cout<<mat_variog[i][j]<<"  ";
     }
 }
 cout<<endl;
 cout<<endl;
 cout<<"########"<<endl;
 cout<<"Distance"<<endl;
 cout<<"########"<<endl;
 for(unsigned int i = 0; i < values.size(); i++)
 {
     for(unsigned int j = 0; j < values.size(); j++)
     {
         if(j==0) cout<<endl;
         cout<<mat_distance[i][j]<<"  ";
     }
 }
 cout<<endl;
*/


    // VARIOGRAMMA SPERIMENTALE

    // raggruppiamo i punti sul variogramma in modo da avere 15 punti (distanza;gamma)

    double tolerance = ((* max_element(dist.begin(),dist.end()) -
                         * min_element(dist.begin(),dist.end()))
                        /(15-1))/2;

    //cout<<"tolerance: "<<tolerance<<endl;
    //se tolerance fosse diverso man mano che le distanze aumentano
    //diventerebbe un vettore lungo 15-1

    vector<double> seq(16);
    seq[0]=0;

    for(unsigned int j = 1; j < seq.size(); j++)
    {
        seq[j]=seq[j-1]+2*tolerance;
        //cout<<"SEQ: "<<seq[j]<<endl;
    }

    vector<double> e_variog_discretized(15);
    vector<uint> N_h(15);
    cout<<endl;
    cout<<"####################################"<<endl;
    cout<<"###### EXPERIMENTAL VARIOGRAM ######"<<endl;
    cout<<"####################################"<<endl;
    for(unsigned int j = 1; j < seq.size(); j++)
    {
        vector<double> variog_discretized;
        N_h[j-1]=0;

        for(unsigned int i = 0; i < dist.size(); i++)
        {

            if(dist[i] >= (seq[j-1]-tolerance) & dist[i] < (seq[j]-tolerance))
            {
                //cout<<"variog  "<<i<<"  "<<variog[i]<<" ; "<<endl;
                N_h[j-1]+=1;
                variog_discretized.push_back(variog[i]);
                //per accellerare potrei pensare poi di togliere da dist tutte
                //le distanze per cui entra in questo if perchè poi nei giri dopo
                //non servono più e questo aumenterebbe notevolmente la velocità
                //di esecuzione
            }
        }
        //e_variog_discretized[j-1] = mean(variog_discretized);
        if (variog_discretized.size()>0)
            e_variog_discretized[j-1] = mean(variog_discretized);
        else
            e_variog_discretized[j-1]=0;

        cout<<N_h[j-1] <<" ; "<<seq[j-1]<<" ; "<<e_variog_discretized[j-1]<<endl;
    }
    cout<<"####################################"<<endl;
    cout<<"####################################"<<endl;
    cout<<endl;

    ev.N = N_h;
    ev.h = seq;
    ev.gamma = e_variog_discretized;

    return ev;
}

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////

GEOSTATS_INLINE
exp_variog experimental_variogram_memory_optimization(const vector<double> & values,
                                  const vector<double> & coord_x,
                                  const vector<double> & coord_y,
                                  const vector<double> & coord_z,
                                  const uint n_points)
{


    exp_variog ev;

//    const unsigned int dim_dati = values.size();

//    vector<double> mat_variog (dim_dati*dim_dati);
//    vector<double> mat_distance (dim_dati*dim_dati);

//    uint dim = values.size()*(values.size()-1)/2;

//    vector<double> variog(dim);
//    vector<double> dist(dim);

    //cout<<"grandezza matrice: "<<values.size()<<endl;

    double min_dist =  DBL_MAX;
    double max_dist = -DBL_MAX;

//    int count=0;
    for(unsigned int i = 0; i < values.size(); i++)
    {
        for(unsigned int j = i+1; j < values.size(); j++)
        {
            //mat_variog[i*dim_dati+j]=
//            double mv = (values[i]-values[j])*(values[i]-values[j])/2;

            //mat_distance[i*dim_dati+j]=
            double md = sqrt((coord_x[i]-coord_x[j])*(coord_x[i]-coord_x[j])+
                                            (coord_y[i]-coord_y[j])*(coord_y[i]-coord_y[j]) +
                                            (coord_z[i]-coord_z[j])*(coord_z[i]-coord_z[j]));

            if(md<1) md=0;
            //se la distanza tra due punti è inferiore a 1 metro allora
            //i punti sono considerati a distanza 0

//            if(mv<0.0001) mv=0.0001;

            if (md < min_dist) min_dist = md;
            if (md > max_dist) max_dist = md;

//            if(i<j)
//            {
//                variog[count]=mv;
//                dist[count]=md;
//                count+=1;
//            }
        }
    }


    // VISUALIZZAZIONE MATRICI DELLE DISTANZE E DI COVARIANZA//
    /*
 cout<<endl;
 cout<<"#############################"<<endl;
 cout<<"DISTANZE TRA COPPIE DI PUNTI "<<dist.size()<<endl;
 cout<<"#############################"<<endl;
 for(unsigned int i = 0; i < dist.size(); i++)
 {cout<<dist[i]<<" , ";}
 cout<<endl;
 cout<<endl;
 cout<<"###########################################"<<endl;
 cout<<"COVARIANZA/VARIOGRAMMA TRA COPPIE DI PUNTI "<< variog.size()<<endl;
 cout<<"###########################################"<<endl;
 for(unsigned int i = 0; i < variog.size(); i++)
 {cout<<variog[i]<<" , ";}
 cout<<endl;

// per comunicare con R devo stare attenta agli e-005, che ho risolto mettendo dei threshold

 cout<<endl;
 cout<<"########"<<endl;
 cout<<" Gamma"<<endl;
 cout<<"########"<<endl;
 for(unsigned int i = 0; i < values.size(); i++)
 {
     for(unsigned int j = 0; j < values.size(); j++)
     {
         if(j==0) cout<<endl;
         cout<<mat_variog[i][j]<<"  ";
     }
 }
 cout<<endl;
 cout<<endl;
 cout<<"########"<<endl;
 cout<<"Distance"<<endl;
 cout<<"########"<<endl;
 for(unsigned int i = 0; i < values.size(); i++)
 {
     for(unsigned int j = 0; j < values.size(); j++)
     {
         if(j==0) cout<<endl;
         cout<<mat_distance[i][j]<<"  ";
     }
 }
 cout<<endl;
*/


    // VARIOGRAMMA SPERIMENTALE

    // raggruppiamo i punti sul variogramma in modo da avere 15 punti (distanza;gamma)

    double tolerance = ((max_dist - min_dist) / (n_points-1))/2;

    std::cout << "Tolerance: " << tolerance << std::endl;

    //cout<<"tolerance: "<<tolerance<<endl;
    //se tolerance fosse diverso man mano che le distanze aumentano
    //diventerebbe un vettore lungo 15-1

//    vector<double> seq(16);
    ev.h.resize(n_points+1);
    ev.h[0]=0;

    for(unsigned int j = 1; j < ev.h.size(); j++)
    {
        ev.h[j]=ev.h[j-1]+2*tolerance;
        //cout<<"SEQ: "<<seq[j]<<endl;
    }

//    vector<double> e_variog_discretized(15);
//    vector<uint> N_h(15);
    ev.N.resize(n_points, 0.0);
    ev.gamma.resize(n_points);

    cout<<endl;

//#pragma omp parallel for
//    for(unsigned int j = 1; j < ev.h.size(); j++)
//    {
//        vector<double> variog_discretized;
    std::vector<double> sum (ev.h.size(), 0.0);
//        ev.N[j-1]=0;

//        for(unsigned int i = 0; i < dim/*dist.size()*/; i++)
    for(unsigned int row = 0; row < values.size(); row++)
    {
        if (row % 5000 == 0)
            std::cout << "Processing row " << row << "\\" << values.size() <<std::endl;

        for(unsigned int col = row+1; col < values.size(); col++)
        {
            double md = sqrt((coord_x[row]-coord_x[col])*(coord_x[row]-coord_x[col])+
                             (coord_y[row]-coord_y[col])*(coord_y[row]-coord_y[col]) +
                             (coord_z[row]-coord_z[col])*(coord_z[row]-coord_z[col]));

            if(md<1) md=0;

            for(unsigned int j = 1; j < ev.h.size(); j++)
            {
                if(/*dist[i]*/md >= (ev.h[j-1]-tolerance) && /*dist[i]*/md < (ev.h[j]-tolerance))
                {
                    //cout<<"variog  "<<i<<"  "<<variog[i]<<" ; "<<endl;
                    ev.N[j-1]+=1;

                    double mv = (values[row]-values[col])*(values[row]-values[col])/2;
                    if(mv<0.0001) mv=0.0001;

                    sum.at(j-1) += mv;

//                    variog_discretized.push_back(/*variog[i]*/mv);
                }
            }
        }
    }

    cout<<endl;

    cout<<"####################################"<<endl;
    cout<<"###### EXPERIMENTAL VARIOGRAM ######"<<endl;
    cout<<"####################################"<<endl;

    for(unsigned int j = 1; j < ev.h.size(); j++)
    {
        //e_variog_discretized[j-1] = mean(variog_discretized);
        if (ev.N[j-1]>0)
            ev.gamma[j-1] = sum.at(j-1) / ev.N[j-1];
        else
            ev.gamma[j-1]=0;

    //        std::vector<double>().swap(variog_discretized);

        cout<<ev.N[j-1] <<" ; "<<ev.h[j-1]<<" ; "<<ev.gamma[j-1]<<endl;
    }

    cout<<"####################################"<<endl;
    cout<<"####################################"<<endl;
    cout<<endl;

    return ev;
}

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////

GEOSTATS_INLINE
exp_variog clean_experimental_variogram (const exp_variog &ev, const uint min_npoints)
{
    double c=0, b=0;
    uint ntot=0;

    exp_variog clean_ev;

    for(unsigned int l = 0; l < ev.N.size(); l++)
    {
        if(l==0)  //NUGGET
        {
           clean_ev.N.push_back(ev.N[l]);
           clean_ev.h.push_back(ev.h[l]);
           clean_ev.gamma.push_back(ev.gamma[l]);
        }
        else
        {
            ntot = ntot + ev.N[l];

            if(ntot<min_npoints)
            {
                c = c + ev.gamma[l]*ev.N[l];
                b = b + ev.h[l]*ev.N[l];
            }
            else
            {
                clean_ev.N.push_back(ntot);
                //clean_ev.h.push_back(ev.h[l]);
                clean_ev.h.push_back((b + ev.h[l]*ev.N[l]) / ntot);
                clean_ev.gamma.push_back((c + ev.gamma[l]*ev.N[l]) / ntot);
                ntot = 0;
                c = 0;
                b = 0;
            }
        }
    }


    cout<<endl;
    cout<<"##############################################"<<endl;
    cout<<"###### EXPERIMENTAL VARIOGRAM (cleaned) ######"<<endl;
    cout<<"##############################################"<<endl;
    for(uint j=0;j<clean_ev.N.size();j++)
    cout<<clean_ev.N[j] <<" ; "<<clean_ev.h[j]<<" ; "<<clean_ev.gamma[j]<<endl;
    cout<<"##############################################"<<endl;
    cout<<"##############################################"<<endl;
    cout<<endl;

    return clean_ev;
}

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////

GEOSTATS_INLINE
exp_variog experimental_variogram_with_variable_lag(const vector<double> & values,
                                                    const vector<double> & coord_x,
                                                    const vector<double> & coord_y,
                                                    const vector<double> & coord_z,
                                                    const double & percent)
{


    exp_variog ev;

    const unsigned int dim_dati = values.size();

    vector<double> mat_variog (dim_dati*dim_dati);
    vector<double> mat_distance (dim_dati*dim_dati);

    int dim = values.size()*(values.size()-1)/2;

    vector<double> variog(dim);
    vector<double> dist(dim);

    //cout<<"grandezza matrice: "<<values.size()<<endl;

    int count=0;
    for(unsigned int i = 0; i < values.size(); i++)
    {
        for(unsigned int j = 0; j < values.size(); j++)
        {
            mat_variog[i*dim_dati+j]=(values[i]-values[j])*(values[i]-values[j])/2;

            mat_distance[i*dim_dati+j]=sqrt((coord_x[i]-coord_x[j])*(coord_x[i]-coord_x[j])+
                                            (coord_y[i]-coord_y[j])*(coord_y[i]-coord_y[j]) +
                                            (coord_z[i]-coord_z[j])*(coord_z[i]-coord_z[j]));

            if(mat_distance[i*dim_dati+j]<1)mat_distance[i*dim_dati+j]=0;
            //se la distanza tra due punti è inferiore a 1 metro allora
            //i punti sono considerati a distanza 0

            if(mat_variog[i*dim_dati+j]<0.0001)mat_variog[i*dim_dati+j]=0.0001;

            if(i<j)
            {
                variog[count]=mat_variog[i*dim_dati+j];
                dist[count]=mat_distance[i*dim_dati+j];
                count+=1;
            }
        }
    }

    // VARIOGRAMMA SPERIMENTALE

    // raggruppiamo i punti sul variogramma in modo da avere 15 punti (distanza;gamma)

    double tolerance = ((* max_element(dist.begin(),dist.end()) -
                         * min_element(dist.begin(),dist.end()))
                        /(15-1))/2;

     //cout<<"tolerance: "<<tolerance<<endl;

    vector<double> tol(15);

    tol[0]=tolerance/4;

     //cout<<"tolerance/2: "<<tol[0]<<endl;

    for(uint i=1;i<tol.size(); i++)
    {
        tol[i] = tol[i-1] * (1+percent/100 + i*0.0125);
        //cout<<"tol[ "<<i<<" ]"<<tol[i]<<endl;
    }


    //se tolerance fosse diverso man mano che le distanze aumentano
    //diventerebbe un vettore lungo 15-1

    vector<double> seq(16);
    seq[0]=0;
    seq[15]=* max_element(dist.begin(),dist.end());

    for(unsigned int j = 1; j < (seq.size()-1); j++)
    {
        seq[j]=seq[j-1]+ tol[j-1] + tol[j];

        if(seq[j]>* max_element(dist.begin(),dist.end()))
            seq[j] = * max_element(dist.begin(),dist.end());
        //cout<<"SEQ: "<<seq[j]<<endl;
    }

    // PROPOSTA MARINO: il primo lag invece che essere a 0 è ad h/2
    //seq[0]=seq[1]/2;

    vector<double> e_variog_discretized(15);
    vector<uint> N_h(15);
    cout<<endl;
    cout<<"####################################"<<endl;
    cout<<"###### EXPERIMENTAL VARIOGRAM ######"<<endl;
    cout<<"####################################"<<endl;
    for(unsigned int j = 1; j < seq.size(); j++)
    {
        vector<double> variog_discretized;
        N_h[j-1]=0;

        for(unsigned int i = 0; i < dist.size(); i++)
        {
            if(j==seq.size()-1)
            {
                //cout<<"dist  "<<i<<"  "<<dist[i]<<" ; "<<endl;
                if(dist[i] >= (seq[j-1]-tol[j-1]) & dist[i] <= seq.at(seq.size()-1))
                {
                    //cout<<"Da "<<(seq[j-1]-tol[j-1])<<" a "<<(seq[j-1]+tol[j-1])<<endl;
                    N_h[j-1]+=1;
                    variog_discretized.push_back(variog[i]);
                }
            }

            else
            {
                if(dist[i] >= (seq[j-1]-tol[j-1]) & dist[i] < (seq[j-1]+tol[j-1]))
                {
                    //cout<<"Da "<<(seq[j-1]-tol[j-1])<<" a "<<(seq[j-1]+tol[j-1])<<endl;
                    N_h[j-1]+=1;
                    variog_discretized.push_back(variog[i]);
                }
            }

        }

        if (variog_discretized.size()>0)
            e_variog_discretized[j-1] = mean(variog_discretized);
        else
            e_variog_discretized[j-1]=0;

        cout<<N_h[j-1] <<" ; "<<seq[j-1]<<" ; "<<e_variog_discretized[j-1]<<endl;
    }
    cout<<"####################################"<<endl;
    cout<<"####################################"<<endl;
    cout<<endl;

    ev.N = N_h;
    ev.h = seq;
    ev.gamma = e_variog_discretized;

    return ev;
}


// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////



// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
GEOSTATS_INLINE
exp_variog experimental_variogram_with_variable_lag_setSeq(const vector<double> & values,
                                                           const vector<double> & coord_x,
                                                           const vector<double> & coord_y,
                                                           const vector<double> & coord_z,
                                                           const double & percent,
                                                           const uint & setSeq)
{


    exp_variog ev;

    const unsigned int dim_dati = values.size();

    vector<double> mat_variog (dim_dati*dim_dati);
    vector<double> mat_distance (dim_dati*dim_dati);

    int dim = values.size()*(values.size()-1)/2;

    vector<double> variog(dim);
    vector<double> dist(dim);

    //cout<<"grandezza matrice: "<<values.size()<<endl;

    int count=0;
    for(unsigned int i = 0; i < values.size(); i++)
    {
        for(unsigned int j = 0; j < values.size(); j++)
        {
            mat_variog[i*dim_dati+j]=(values[i]-values[j])*(values[i]-values[j])/2;

            mat_distance[i*dim_dati+j]=sqrt((coord_x[i]-coord_x[j])*(coord_x[i]-coord_x[j])+
                                            (coord_y[i]-coord_y[j])*(coord_y[i]-coord_y[j]) +
                                            (coord_z[i]-coord_z[j])*(coord_z[i]-coord_z[j]));

            if(mat_distance[i*dim_dati+j]<1)mat_distance[i*dim_dati+j]=0;
            //se la distanza tra due punti è inferiore a 1 metro allora
            //i punti sono considerati a distanza 0

            if(mat_variog[i*dim_dati+j]<0.0001)mat_variog[i*dim_dati+j]=0.0001;

            if(i<j)
            {
                variog[count]=mat_variog[i*dim_dati+j];
                dist[count]=mat_distance[i*dim_dati+j];
                count+=1;
            }
        }
    }

    // VARIOGRAMMA SPERIMENTALE

    // raggruppiamo i punti sul variogramma in modo da avere setSeq punti (distanza;gamma)

    double tolerance = ((* max_element(dist.begin(),dist.end()) -
                         * min_element(dist.begin(),dist.end()))
                        /(setSeq-1))/2;

     //cout<<"tolerance: "<<tolerance<<endl;

    vector<double> tol(setSeq);

    tol[0]=tolerance/2;

     //cout<<"tolerance/2: "<<tol[0]<<endl;

    for(uint i=1;i<tol.size(); i++)
    {
        tol[i] = tol[i-1] * (1+percent/100 + i*0.0125);
        //cout<<"tol[ "<<i<<" ]"<<tol[i]<<endl;
    }

    vector<double> seq(setSeq+1);
    seq[0]=0;
    seq[setSeq]=* max_element(dist.begin(),dist.end());

    for(unsigned int j = 1; j < (seq.size()-1); j++)
    {
        seq[j]=seq[j-1]+ tol[j-1] + tol[j];

        if(seq[j]>* max_element(dist.begin(),dist.end()))
            seq[j] = * max_element(dist.begin(),dist.end());
        //cout<<"SEQ: "<<seq[j]<<endl;
    }

    // PROPOSTA MARINO: il primo lag invece che essere a 0 è ad h/2
    //seq[0]=seq[1]/2;

    vector<double> e_variog_discretized(setSeq);
    vector<uint> N_h(setSeq);
    cout<<endl;
    cout<<"####################################"<<endl;
    cout<<"###### EXPERIMENTAL VARIOGRAM ######"<<endl;
    cout<<"####################################"<<endl;
    for(unsigned int j = 1; j < seq.size(); j++)
    {
        vector<double> variog_discretized;
        N_h[j-1]=0;

        for(unsigned int i = 0; i < dist.size(); i++)
        {
            if(j==seq.size()-1)
            {
                //cout<<"dist  "<<i<<"  "<<dist[i]<<" ; "<<endl;
                if(dist[i] >= (seq[j-1]-tol[j-1]) & dist[i] <= seq.at(seq.size()-1))
                {
                    //cout<<"Da "<<(seq[j-1]-tol[j-1])<<" a "<<(seq[j-1]+tol[j-1])<<endl;
                    N_h[j-1]+=1;
                    variog_discretized.push_back(variog[i]);
                }
            }

            else
            {
                if(dist[i] >= (seq[j-1]-tol[j-1]) & dist[i] < (seq[j-1]+tol[j-1]))
                {
                    //cout<<"Da "<<(seq[j-1]-tol[j-1])<<" a "<<(seq[j-1]+tol[j-1])<<endl;
                    N_h[j-1]+=1;
                    variog_discretized.push_back(variog[i]);
                }
            }

        }

        if (variog_discretized.size()>0)
            e_variog_discretized[j-1] = mean(variog_discretized);
        else
            e_variog_discretized[j-1]=0;

        cout<<N_h[j-1] <<" ; "<<seq[j-1]<<" ; "<<e_variog_discretized[j-1]<<endl;
    }
    cout<<"####################################"<<endl;
    cout<<"####################################"<<endl;
    cout<<endl;

    ev.N = N_h;
    ev.h = seq;
    ev.gamma = e_variog_discretized;

    return ev;
}

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////




// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////

GEOSTATS_INLINE
exp_variog experimental_variogram_with_variable_lag_geodetic_distance(const vector<double> & values,
                                                                      const double & percent,
                                                                      const vector<double> &geodetic_distance)

{
    exp_variog ev;

    int dim = values.size()*(values.size()-1)/2;
    vector<double> variog(dim);

    int count=0;
    for(unsigned int i = 0; i < values.size(); i++)
    {
        for(unsigned int j = 0; j < i; j++)
        {
            variog[count]=(values[i]-values[j])*(values[i]-values[j])/2;

            if(variog[count]<0.0001)
                variog[count]=0.0001;

            count+=1;
        }
    }

    /*int count=0;
    for(unsigned int i = 0; i < values.size(); i++)
    {
        for(unsigned int j = 0; j < values.size(); j++)
        {
            mat_variog[i*dim_dati+j]=(values[i]-values[j])*(values[i]-values[j])/2;

            if(mat_variog[i*dim_dati+j]<0.0001)mat_variog[i*dim_dati+j]=0.0001;

            if(j<i)
            {
                variog[count]=mat_variog[i*dim_dati+j];
                count+=1;
            }
        }
    }*/


    // VARIOGRAMMA SPERIMENTALE

    // raggruppiamo i punti sul variogramma in modo da avere 15 punti (distanza;gamma)

    double tolerance = ((* max_element(geodetic_distance.begin(),geodetic_distance.end()) -
                         * min_element(geodetic_distance.begin(),geodetic_distance.end()))
                        /(15-1))/2;

    //cout<<"tolerance: "<<tolerance<<endl;

    vector<double> tol(15);

    tol[0]=tolerance/4;

    for(uint i=1;i<tol.size(); i++)
    {
        tol[i] = tol[i-1] * (1+percent/100 + i*0.0125);
        //cout<<"tol["<<i<<"] = "<<tol[i]<<" ; ";
    }


    vector<double> seq(16);
    seq[0]=0;
    seq[15]=* max_element(geodetic_distance.begin(),geodetic_distance.end());

    for(unsigned int j = 1; j < (seq.size()-1); j++)
    {
        seq[j]=seq[j-1]+ tol[j-1] + tol[j];

        if(seq[j]>* max_element(geodetic_distance.begin(),geodetic_distance.end()))
            seq[j] = * max_element(geodetic_distance.begin(),geodetic_distance.end());
    }

    // PROPOSTA MARINO: il primo lag invece che essere a 0 è ad h/2
    // seq[0]=seq[1]/2;

    vector<double> e_variog_discretized(15);
    vector<uint> N_h(15);
    cout<<endl;
    cout<<"####################################"<<endl;
    cout<<"###### EXPERIMENTAL VARIOGRAM ######"<<endl;
    cout<<"####################################"<<endl;
    for(unsigned int j = 1; j < seq.size(); j++)
    {
        vector<double> variog_discretized;
        N_h[j-1]=0;

        for(unsigned int i = 0; i < geodetic_distance.size(); i++)
        {
            if(j==seq.size()-1)
            {
                if(geodetic_distance[i] >= (seq[j-1]-tol[j-1]) & geodetic_distance[i] <= seq.at(seq.size()-1))
                {
                    N_h[j-1]+=1;
                    variog_discretized.push_back(variog[i]);
                }
            }

            else
            {
                if(geodetic_distance[i] >= (seq[j-1]-tol[j-1]) & geodetic_distance[i] < (seq[j-1]+tol[j-1]))
                {
                    N_h[j-1]+=1;
                    variog_discretized.push_back(variog[i]);
                }
            }

        }

        if (variog_discretized.size()>0)
            e_variog_discretized[j-1] = mean(variog_discretized);
        else
            e_variog_discretized[j-1]=0;

        cout<<N_h[j-1] <<" ; "<<seq[j-1]<<" ; "<<e_variog_discretized[j-1]<<endl;
    }
    cout<<"####################################"<<endl;
    cout<<"####################################"<<endl;
    cout<<endl;

    ev.N = N_h;
    ev.h = seq;
    ev.gamma = e_variog_discretized;

    return ev;
}


// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////


GEOSTATS_INLINE
dir_exp_variog directional_experimental_variogram_2D(const vector<double> & values,
                                              const vector<double> & coord_x,
                                              const vector<double> & coord_y,
                                              //const vector<double> & coord_z,
                                              uint n_directions,      // n_directions between 0 and 180 degree
                                              const double & degree_step, const double & degree_tolerance)
{

    uint is_n_direction=0;    // parametro da modificare nel caso si voglia usare n_directions (=1) oppure degree_step e degree_tolerance (=0)

    dir_exp_variog dev;

    uint DD=2;

    const unsigned int dim_dati = values.size();

    vector<double> mat_variog (dim_dati*dim_dati);
    vector<double> mat_distance (dim_dati*dim_dati);

    vector<vector<double>> mat_directions;
    mat_directions.resize(DD,vector<double>(dim_dati*dim_dati));
    vector<double> mat_directions_degree (dim_dati*dim_dati);
    //vector<uint> mat_directions_class (dim_dati*dim_dati);  // i valori di mat_directions_class potranno essere da 0 a (n_directions-1)

    int dim = values.size()*(values.size()-1)/2;

    vector<double> variog;
    vector<double> dist;

    vector<uint> dir_class;     // i valori di dir potranno essere da 0 a (n_directions-1)


    vector<double> seq;

    if(is_n_direction==1)
    {
        seq.resize(n_directions+1);
        seq[0]=0;
        seq[n_directions]=180;
         for (uint i=1;i<seq.size()-1;i++)
         {
             seq[i] = seq[i-1] + 180 / n_directions ;
         }
    }

    else
    {
        n_directions = 180/degree_step;
        seq.resize(n_directions+1);

        seq[0]=0;
        for(uint i=1; i<seq.size();i++)
        {
            seq[i]= seq[i-1]+degree_step;
            //cout<<seq[i]<<endl;
        }
    }

    for(unsigned int i = 0; i < values.size(); i++)
    {
        for(unsigned int j = 0; j < values.size(); j++)
        {
            mat_variog[i*dim_dati+j]=(values[i]-values[j])*(values[i]-values[j])/2;

            mat_distance[i*dim_dati+j]=sqrt(pow((coord_x[i]-coord_x[j]),2)+
                                            pow((coord_y[i]-coord_y[j]),2)
                                            //+pow((coord_z[i]-coord_z[j]),2)
                                            );

            if(mat_distance[i*dim_dati+j]>1)
            {
                mat_directions.at(0)[i*dim_dati+j] = (coord_x[i]-coord_x[j]) / mat_distance[i*dim_dati+j];    // ##########################################################
                mat_directions.at(1)[i*dim_dati+j] = (coord_y[i]-coord_y[j]) / mat_distance[i*dim_dati+j];    // ##########################################################
                //mat_directions.at(2)[i*dim_dati+j] = (coord_z[i]-coord_z[j]) / mat_distance[i*dim_dati+j];    // ##########################################################

                double norma = pow(mat_directions.at(0).at(i*dim_dati+j),2)
                               + pow(mat_directions.at(1).at(i*dim_dati+j),2)
                               //+ pow(mat_directions.at(2).at(i*dim_dati+j),2)
                               ; // in teoria dovrebbe venire uno visto che il vettore viene normalizzato

                double coseno = ( (mat_directions.at(0).at(i*dim_dati+j) * 1) +
                                  (mat_directions.at(1).at(i*dim_dati+j) * 0)
                                  //+(mat_directions.at(2).at(i*dim_dati+j) * 0)
                                  )
                        / ( 1 * std::sqrt(norma));

               // mat_directions_degree[i*dim_dati+j]= acos(coseno) * 180 / M_PI ;
                mat_directions_degree[i*dim_dati+j]= 90 - (atan2((mat_directions.at(1).at(i*dim_dati+j)), (mat_directions.at(0).at(i*dim_dati+j)) ) * 180 / M_PI) ;


                //cout<<"l'angolo di "<<i*dim_dati+j<<" = "<<mat_directions_degree[i*dim_dati+j]<<endl;
            }


            if(mat_distance[i*dim_dati+j]<1)
            //se la distanza tra due punti è inferiore a 1 metro allora
            //i punti sono considerati a distanza 0
            {
              mat_distance[i*dim_dati+j]=0;
              mat_directions_degree[i*dim_dati+j]=0;
            }

            if(mat_variog[i*dim_dati+j]<0.0001) mat_variog[i*dim_dati+j]=0.0001;

            if(i<j)
            {
                variog.push_back(mat_variog[i*dim_dati+j]);
                dist.push_back(mat_distance[i*dim_dati+j]);

                if(is_n_direction==1)
                {
                    for(uint k=0; k<seq.size()-1;k++)
                    {
                        if(mat_directions_degree[i*dim_dati+j]>seq[k] & mat_directions_degree[i*dim_dati+j]< seq[k+1])
                        {
                            dir_class.push_back(k);    // #####################################################
                            //cout<<"(i,j) = ("<<i<<","<<j<<") ... "<<"classe K ="<< k<<endl;
                        }
                    }
                }

                if(is_n_direction==0)
                {
                    for(uint k=0; k<seq.size();k++)
                    {
                        if(k==0 || k==seq.size()-1)
                        {
                            if(mat_directions_degree[i*dim_dati+j]>seq[k]-degree_tolerance & mat_directions_degree[i*dim_dati+j]< seq[k]+degree_tolerance)
                            {
                                dir_class.push_back(0);
                            }
                        }

                      /*  if(k==seq.size()-1)
                        {
                            //in questo modo attribuisce la stessa classe alle coppie di punti tra 0 e degree_tolerance e tra 180 meno degree_tolerance
                            //in modo che questi ultimi siano lo "specchio" di quelli che hanno direzione 0 meno degree_tolerance
                            //che essendo in i<j non vengono presi
                            if(mat_directions_degree[i*dim_dati+j] > seq[k]-degree_tolerance & mat_directions_degree[i*dim_dati+j] < seq[k]+degree_tolerance)
                            {
                                dir_class.push_back(0);
                            }

                        }*/
                        else
                        {
                            if(k==3)
                                k=3;
                            if(mat_directions_degree[i*dim_dati+j] > seq[k] - degree_tolerance & mat_directions_degree[i*dim_dati+j] < seq[k] + degree_tolerance)
                            {
                                dir_class.push_back(k);
                                //cout<<"(i,j) = ("<<i<<","<<j<<") ... "<<"classe K ="<< k<<endl;
                            }
                        }
                    }
                }
            }
        }
    }

    /*
    for(uint i=0;i<variog.size();i++)
    {
        cout<<"i..."<<i<<" of "<<variog.size()<<"...variog..."<<variog[i]<<"...dist..."<<dist[i]<<"...dir class..."<<dir_class[i]<<endl;
    }
    */

    vector<vector<double>> dir_e_variog_discretized;
    dir_e_variog_discretized.resize(n_directions,vector<double>(15));

    vector<vector<uint>> N_h_dir;
    N_h_dir.resize(n_directions,vector<uint>(15));

    vector<vector<double>> seq_dir;
    seq_dir.resize(n_directions,vector<double>(16));

    mat_variog.clear();
    mat_directions.clear();
    mat_variog.clear();


    for(uint k=0; k< n_directions; k++)
    {
        vector<double> dist_k;
        vector<double> variog_k;

        for(uint i = 0; i < dist.size(); i++)
        {
            if(dir_class[i]==k)
            {
                //cout<<"Class..."<<dir_class[i]<<"..."<<i<<endl;
                dist_k.push_back(dist[i]);
                variog_k.push_back(variog[i]);
            }
        }

        if(dist_k.size()<10)
        {
            cout<<"Not enough pairs of points available for direction "<<k<<"...size..."<<dist_k.size()<<endl;

            for(uint j=0;j<15;j++)
            {
                seq_dir.at(k).at(j) = 9999;
                N_h_dir.at(k).at(j) = 9999;
                dir_e_variog_discretized.at(k).at(j) = 9999;
            }
        }

        else
        {
            double tolerance = ((* max_element(dist_k.begin(),dist_k.end()) -
                                 * min_element(dist_k.begin(),dist_k.end()))
                                /(15-1))/2;

            seq_dir.at(k).at(0) = 0;

            for(unsigned int j = 1; j < seq_dir.at(k).size(); j++)
            {
                seq_dir.at(k).at(j) = seq_dir.at(k).at(j-1) + 2*tolerance;
            }

            cout<<endl;
            cout<<"################################################"<<endl;
            cout<<"###### DIRECTIONAL EXPERIMENTAL VARIOGRAM ######"<<endl;
            if(is_n_direction==1)
                cout<<"########### Direction: "<<seq[k]<<" - "<<seq[k+1]<<" ###########"<<endl;
            else
                cout<<"########### Direction: "<<seq[k]<<" +/- "<<degree_tolerance<<" ############"<<endl;
            cout<<"################################################"<<endl;

            for(unsigned int j = 1; j < seq_dir.at(k).size(); j++)
            {
                vector<double> variog_discretized;
                N_h_dir.at(k).at(j-1) = 0;

                for(unsigned int i = 0; i < dist_k.size(); i++)
                {
                    if(dist_k[i] >= (seq_dir.at(k).at(j-1) - tolerance) & dist_k[i] < (seq_dir.at(k).at(j) - tolerance))
                    {
                        N_h_dir.at(k).at(j-1)+=1;
                        variog_discretized.push_back(variog_k[i]);
                    }
                }
                //dir_e_variog_discretized.at(k).at(j-1) = mean(variog_discretized);
                if (variog_discretized.size()>0)
                    dir_e_variog_discretized.at(k)[j-1] = mean(variog_discretized);
                else
                    dir_e_variog_discretized.at(k)[j-1]=0;

                cout<<N_h_dir.at(k).at(j-1) <<" ; "<<seq_dir.at(k).at(j-1)<<" ; "<<dir_e_variog_discretized.at(k).at(j-1)<<endl;
            }
            cout<<"####################################"<<endl;
            cout<<"####################################"<<endl;
            cout<<endl;
        }


    }

    // sarebbe carino farci un clean dei nan quando il codice funzionerà (per i problemi di memoria??)

    dev.N = N_h_dir;
    dev.h = seq_dir;
    dev.gamma = dir_e_variog_discretized;


    dist.clear();

    return dev;
}

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////

GEOSTATS_INLINE
//variogram fit_variogram(const vector<double> & vario, const vector<double> & h)
variogram fit_variogram(const exp_variog & ev)
{
    variogram res;   // questa è la struttura che viene restituita da questa funzione
    // è composta da 3 double: sill,range,nugget
    //               1 string: modello

    double sill;
    double nugget=ev.gamma[0];
    double range;

    //vector<string> types={"Sph","Gau","Exp","Lin"};
    vector<string> types={"Sph","Gau","Exp"};


    vector<double>  out(ev.h.size());   // sono i valori calcolati sulla funzione con quel sill, range e nugget

    double c = 1;   //quasi mai =1 nello sperimentale

    sill = c - nugget;     //oppure c=1 e quindi sill=1-nugget (da rivedere)

    for(unsigned int i=0; i<out.size(); i++)
    {
        out[i]=c;    // c corrisponde all'asintoto del variogramma, quindi inizializzo out con quello e poi eventualmente per i valori di h minori di range lo cambio
    }

    // Per trovare il valore del range
    for(unsigned int i=0; i<ev.gamma.size(); i++)
    {
        if(ev.gamma[i]>sill)           // da rivedere nel caso i valori di vario non fossero crescenti come comportarsi
        {
            range=ev.h[i];
            break;
        }
    }

    // CRITERIO DI SELEZIONE MIGLIOR FITTING : MSE

    vector<double> mse(types.size());

    // Inizializzo a 0 i mean square error per ciascuno type model (lineare, sferico, gaussiano. esponenziale)
    for(uint i=0 ; i < mse.size() ; i++)
    {
        mse.at(i)=0;
    }

    for(unsigned int j=0; j<types.size();j++)
    {
        //LINEARE
        /*
            if(types[j] == "Lin")
            {
                for(unsigned int i=0; i<ev.h.size(); i++)
                {
                if(ev.h[i]<=range)
                    out[i]= c * (ev.h[i] / range);    //out[h <= range] <- c * (h[h <= range] / range)

                // Visualizzare out
                //cout<<"outLin"<<i<<": "<<out[i]<<endl;
                }
            }*/

        //SFERICO
        if(types[j] == "Sph")
        {
            for(unsigned int i=0; i<ev.h.size(); i++)
            {
                if(ev.h[i]<=range)
                    out[i]= nugget + sill * ((3 * ev.h[i]) / (2 * range) - 1 / 2 * pow(ev.h[i] / range,3));     //out[h <= range] <- nugget + sill * ((3 * h[h <= range]) / (2 * range) - 1 / 2 * (h[h <= range] / range)^3)

                // Visualizzare out
                //cout<<"outSph"<<i<<": "<<out[i]<<endl;
            }
        }

        //GAUSSIANO
        if(types[j] == "Gau")
        {
            for(unsigned int i=0; i<ev.h.size(); i++)
            {
                if(ev.h[i]<=range)
                    out[i]= nugget + sill * ( 1 - exp(-(pow(ev.h[i],2)/pow(range,2))));     //out[h <= range] <- nugget + sill * ( 1 - exp(- ( (h[h <= range])^2 / range^2 ) ) )

                // Visualizzare out
                //cout<<"outGau"<<i<<": "<<out[i]<<endl;
            }
        }

        //EXPONENZIALE
        if(types[j] == "Exp")
        {
            for(unsigned int i=0; i<ev.h.size(); i++)
            {
                if(ev.h[i]<=range)
                    out[i]= nugget + sill * ( 1 - exp(-(ev.h[i]/range)));     //out[h <= range] <- nugget + sill * (1 - (exp(- ( h[h <= range] / range ) ) ))
                //out[i]= c * ( 1 - 0.5 * (-(ev.h[i]/range)));  // ho trovato anche questa espressione, ma sul webster c'è quella sopra

                // Visualizzare out
                //cout<<"outExp"<<i<<": "<<out[i]<<endl;
            }
        }

        for(unsigned int i=0; i<out.size(); i++)
        {
            // PESIAMO rispetto alla distanza il mse in modo che sia più importante fittare meglio
            // la funzione per coppie di punti più vicine rispetto a quelle più lontane
            // inoltre il peso dipende anche dal numero di coppie di punti che hanno contribuito al calcolo di gamma

            // https://stats.stackexchange.com/questions/99944/weights-in-the-fit-variogram-method-of-gstat
            // dove PEBESMA dice:
            // "The intuition behind it is that estimates with more point pairs (= more data) get more weight,
            // and that estimates at smaller lags get more weight (focus on behavior near origin)."
            // ed anche:
            // "The default method uses weights Nh/h2 with Nh the number of point pairs and h the distance.
            // This criterion is not supported by theory, but by practice. "

            mse[j] += pow((out[i]-ev.gamma[i]),2) * (ev.N[i] / pow((ev.h[i]+1),2));
        }
    }

    // Visualizzare variogramma sperimentale
    /*
      cout<<endl;
      for(unsigned int j=0; j<vario.size(); j++)
      {
          cout<<"vario"<<j<<": "<<vario[j]<<endl;
      }
      */

    // Visualizzare i mean square errors
    cout<<"###################"<<endl;
    cout<<"MSE (Sph)"<<": "<<mse[0]<<endl;
    cout<<"MSE (Gau)"<<": "<<mse[1]<<endl;
    cout<<"MSE (Exp)"<<": "<<mse[2]<<endl;
    //cout<<"MSE (Lin)"<<": "<<mse[4]<<endl;
    cout<<"###################"<<endl;

    res.sill=sill;
    res.type=types[static_cast<unsigned int>( min_element(mse.begin(),mse.end())- mse.begin())];
    res.range=range;
    res.nugget=nugget;

    cout<<endl;
    cout<<"####################################"<<endl;
    cout<<"###### FITTED VARIOGRAM MODEL ######"<<endl;
    cout<<"####################################"<<endl;
    cout<<"Model Type: "<<res.type<<endl;
    cout<<"Sill: "<<res.sill<<endl;
    cout<<"Nugget: "<<res.nugget<<endl;
    cout<<"Range: "<<res.range<<endl;
    cout<<"####################################"<<endl;
    cout<<"####################################"<<endl;
    cout<<endl;

    return res;
}

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////


GEOSTATS_INLINE
variogram fit_variogram2(const exp_variog &ev)
{
    variogram res;   // questa è la struttura che viene restituita da questa funzione
    // è composta da 3 double: sill,range,nugget
    //               1 string: modello

    double sill;
    double nugget=0;
    double range;
    double max_range=ev.h.at(ev.h.size()-1);
    double min_range=ev.h.at(1);
    double best_mse = DBL_MAX;
    double best_s = 0;
    double best_r = 0;
    uint best_str =0;


    //vector<string> types={"Sph","Gau","Exp","Lin"};
    vector<string> types={"Sph","Gau","Exp"};


    vector<double>  out(ev.h.size()-2);   // sono i valori calcolati sulla funzione con quel sill, range e nugget

    double c =0;

    for(unsigned int i=0; i<ev.gamma.size(); i++)
    {
        if(!isnan(ev.gamma[i]) &&  ev.gamma[i]<1)           // da rivedere nel caso i valori di vario non fossero crescenti come comportarsi
        {
            nugget=ev.gamma[i];
            break;
        }
    }
/*
    for(unsigned int i=0; i<ev.gamma.size(); i++)
    {
        if(ev.gamma[i]>c)           // da rivedere nel caso i valori di vario non fossero crescenti come comportarsi
        {
            c=ev.gamma[i];
        }
    }*/

    c=1;
    sill = c - nugget;     //oppure c=1 e quindi sill=1-nugget (da rivedere)

    for(unsigned int i=0; i<out.size(); i++)
    {
        out[i]=c;    // c corrisponde all'asintoto del variogramma, quindi inizializzo out con quello e poi eventualmente per i valori di h minori di range lo cambio
    }

    // Per trovare il valore del range

    // CRITERIO DI SELEZIONE MIGLIOR FITTING : MSE

    vector<double> mse(types.size());

    // Inizializzo a 0 i mean square error per ciascuno type model (lineare, sferico, gaussiano. esponenziale)
    for(uint i=0 ; i < mse.size() ; i++)
    {
        mse.at(i)=0;
    }

    for(unsigned int j=0; j<types.size();j++)
    {
        //LINEARE
        /*
            if(types[j] == "Lin")
            {
                for(unsigned int i=0; i<ev.h.size(); i++)
                {
                if(ev.h[i]<=range)
                    out[i]= c * (ev.h[i] / range);    //out[h <= range] <- c * (h[h <= range] / range)

                // Visualizzare out
                //cout<<"outLin"<<i<<": "<<out[i]<<endl;
                }
            }*/


        //SFERICO
        if(types[j] == "Sph")
        {

            for(double r = min_range; r<max_range; r= r + (max_range/10.0))
            {
               double s=sill;
                //for(double s = 0; s<sill; s=s+(sill/10.0))
                //{
                    for(unsigned int i=1; i<(ev.h.size()-1); i++)
                    {
                        if(ev.h[i]<=r && ev.h[i]>0)
                            out[i-1]=  (s+nugget) * ( (3 * ev.h[i]) / (2 * r) - 0.5 * pow(ev.h[i] / r,3) );     //out[h <= range] <- c * ((3 * h[h <= range]) / (2 * range) - 1 / 2 * (h[h <= range] / range)^3)

                        else {
                            out[i-1]=  s+nugget;
                        }
                    }
                    double last_mse_j = mse.at(j);
                    mse[j] =0;
                    int count =0;

                    int countGT1 = 0;

                    for(unsigned int i=0; i<out.size(); i++)
                    {
                        // PESIAMO rispetto alla distanza il mse in modo che sia più importante fittare meglio
                        // la funzione per coppie di punti più vicine rispetto a quelle più lontane
                        // inoltre il peso dipende anche dal numero di coppie di punti che hanno contribuito al calcolo di gamma

                        // https://stats.stackexchange.com/questions/99944/weights-in-the-fit-variogram-method-of-gstat
                        // dove PEBESMA dice:
                        // "The intuition behind it is that estimates with more point pairs (= more data) get more weight,
                        // and that estimates at smaller lags get more weight (focus on behavior near origin)."
                        // ed anche:
                        // "The default method uses weights Nh/h2 with Nh the number of point pairs and h the distance.
                        // This criterion is not supported by theory, but by practice. "

                        if(ev.gamma.at(i+1)<=1 && countGT1<3)
                        {
                            count++;
                            mse[j] += pow((out[i]-ev.gamma[i+1]),2) * (ev.N[i+1] / pow((ev.h[i+1]),2));

                            //cout<<" j "<<j<< " mse: "<<mse[j]<<" out: "<<out[i]<<" gamma: "<<ev.gamma[i+1]<<" n: "<<ev.N[i+1]<<" h: "<<ev.h[i+1]<<endl;
                        }
                        else
                            countGT1++;
                    }

                    mse[j]=mse[j]/count;

                    //cout<<"prima dell'if..."<<best_mse<<"..."<<mse.at(j)<<"..."<<count<<endl;
                    if(best_mse > mse[j]){
                        best_mse=mse[j];
                        //cout<<"SFERICO...BEST MSE for "<<j<<"..."<<best_mse<<"...";
                        best_s = s;
                        best_r = r;
                        best_str = j;
                    }
                    else mse[j] = last_mse_j;


               // }


            }

            // Visualizzare out
            //cout<<"outSph"<<i<<": "<<out[i]<<endl;
        }


        //GAUSSIANO
        if(types[j] == "Gau")
        {
            for(double r = min_range; r<max_range; r= r + (max_range/10.0))
            {
                double s=sill;
                //for(double s = 0; s<sill; s=s+(sill/100))
                //{
                    for(unsigned int i=1; i<(ev.h.size()-1); i++)
                    {
                        if(ev.h[i]<=r && ev.h[i]>0)
                            out[i-1]=  out[i-1]= (s+nugget) * ( 1 - exp(-1*(pow(ev.h[i],2)/pow(r,2))));

                        else {
                            out[i-1]=  s+nugget;
                        }

                        //out[i-1]= (s+nugget) * ( 1 - exp(-1*(pow(ev.h[i],2)/pow(r,2))));     //out[h <= range] <- c * ( 1 - exp(- ( (h[h <= range])^2 / range^2 ) ) )

                        // Visualizzare out
                        //cout<<"outGau"<<i<<": "<<out[i]<<endl;
                    }

                    double last_mse_j = mse.at(j);
                    mse.at(j) =0;
                    int count=0;
                    int countGT1 = 0;
                    for(unsigned int i=0; i<out.size(); i++)
                    {

                        if(ev.gamma.at(i+1)<=1 && countGT1<3)
                        {
                            count++;
                            mse[j] += pow((out[i]-ev.gamma[i+1]),2) * (ev.N[i+1] / pow((ev.h[i+1]),2));
                            //cout<<" j "<<j<<" mse: "<<mse[j]<<" out: "<<out[i]<<" gamma: "<<ev.gamma[i+1]<<" n: "<<ev.N[i+1]<<" h: "<<ev.h[i+1]<<endl;
                        }
                        else
                            countGT1++;
                    }

                    mse[j]=mse[j]/count;

                    //cout<<"prima dell'if..."<<best_mse<<"..."<<mse.at(j)<<"..."<<count<<endl;
                    if(best_mse > mse.at(j))
                    {
                        best_mse=mse[j];
                        //cout<<"Gaussian...BEST MSE for "<<j<<"..."<<best_mse<<"...";
                        best_s = s;
                        best_r = r;
                        best_str = j;
                    }
                    else mse[j] = last_mse_j;


                }


            //}

            // Visualizzare out
            //cout<<"outSph"<<i<<": "<<out[i]<<endl;
        }


        //EXPONENZIALE
        if(types[j] == "Exp")
        {
            for(double r = min_range; r<max_range; r= r + (max_range/10.0))
            {
               double s=sill;

                    for(unsigned int i=1; i<(ev.h.size()-1); i++)
                    {
                        if(ev.h[i]<=r && ev.h[i]>0)
                            out[i-1]=  out[i-1]= (s+nugget) * ( 1 - exp(-(ev.h[i]/r)));

                        else {
                            out[i-1]=  s+nugget;
                        }

                        //out[i-1]= (s+nugget) * ( 1 - exp(-(ev.h[i]/r)));     //out[h <= range] <- c * (1 - (exp(- ( h[h <= range] / range ) ) ))
                        //out[i]= c * ( 1 - 0.5 * (-(ev.h[i]/range)));  // ho trovato anche questa espressione, ma sul webster c'è quella sopra

                        // Visualizzare out
                        //cout<<"outExp"<<i<<": "<<out[i]<<endl;
                    }

                    mse[j] =0;
                    int count =0;
                    int countGT1 = 0;
                    for(unsigned int i=0; i<out.size(); i++)
                    {

                        if(ev.gamma.at(i+1)<=1 && countGT1<3)
                        {
                            count++;
                            mse[j] += pow((out[i]-ev.gamma[i+1]),2) * (ev.N[i+1] / pow((ev.h[i+1]),2));

                        }
                        else
                            countGT1++;
                    }

                    double last_mse_j = mse.at(j);
                    mse[j]=mse[j]/count;

                    if(best_mse > mse[j]){
                        best_mse=mse[j];
                        //cout<<"BEST MSE for "<<j<<"..."<<best_mse<<"...";
                        best_s = s;
                        best_r = r;
                        best_str = j;
                    }
                    else mse[j] = last_mse_j;

            }
        }

    }


    // Visualizzare variogramma sperimentale
    /*
      cout<<endl;
      for(unsigned int j=0; j<vario.size(); j++)
      {
          cout<<"vario"<<j<<": "<<vario[j]<<endl;
      }
      */



    res.sill=best_s;
    res.type= types[best_str];
    res.range=best_r;
    res.nugget=nugget;

    cout<<endl;
    cout<<"####################################"<<endl;
    cout<<"###### FITTED VARIOGRAM MODEL ######"<<endl;
    cout<<"####################################"<<endl;
    cout<<"Model Type: "<<res.type<<endl;
    cout<<"Sill: "<<res.sill<<endl;
    cout<<"Nugget: "<<res.nugget<<endl;
    cout<<"Range: "<<res.range<<endl;
    cout<<"####################################"<<endl;
    cout<<"####################################"<<endl;
    cout<<endl;

    return res;
}


// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////

GEOSTATS_INLINE
variogram fit_variogram3(const exp_variog &ev, const double &range_precision)
{
    variogram res;   // questa è la struttura che viene restituita da questa funzione
                     // è composta da 3 double: sill,range,nugget
                     //               1 string: modello

    vector<string> types={"Sph","Gau","Exp"};

    double nugget = ev.gamma.at(0);
    double sill = 1 - nugget;     //oppure c=1 e quindi sill=1-nugget (da rivedere)
    double c=sill;
    double c0=nugget;

    double range;

    double max_range=ev.h.at(ev.h.size()-1);
    double min_range=ev.h.at(1);
    double best_mse = DBL_MAX;
    double best_r = 0;
    uint best_str =0;

    vector<double> out(ev.gamma.size()-1);
    for(unsigned int i=0; i<out.size(); i++)
        out.at(i)=1;    // c corrisponde all'asintoto del variogramma, quindi inizializzo out con quello e poi eventualmente per i valori di h minori di range lo cambio

    // Per trovare il valore del range
    // CRITERIO DI SELEZIONE MIGLIOR FITTING : MSE

    vector<double> mse(types.size());

    // Inizializzo a 0 i mean square error per ciascuno type model (sferico, gaussiano. esponenziale)
    for(uint i=0 ; i < mse.size() ; i++)
        mse.at(i)=0;

    for(unsigned int j=0; j<types.size();j++)
    {
        //SFERICO
        if(types.at(j) == "Sph")
        {   
            //cout<<"SFERICO"<<endl;
            for(double r = min_range; r<max_range; r = r + max_range/range_precision)
            {
               for(unsigned int i=1; i<ev.gamma.size(); i++)
               {
                   if(ev.h.at(i)<=r && ev.h.at(i)>0)
                       out.at(i-1) = c * ( (3 * ev.h.at(i)) / (2 * r) - 0.5 * pow(ev.h.at(i) / r , 3) ) + c0;     //out[h <= range] <- c * ((3 * h[h <= range]) / (2 * range) - 1 / 2 * (h[h <= range] / range)^3)
                   else
                       out.at(i-1) =  c + c0;
               }
               double last_mse_j = mse.at(j);
               mse.at(j) = 0;
               int count = 0;

               int countGT1 = 0;

               for(unsigned int i=0; i<out.size(); i++)
               {
                   if(ev.gamma.at(i+1)<=1 && countGT1<3)
                   {
                       count++;
                       mse.at(j) += pow((out.at(i) - ev.gamma.at(i+1)),2) * (ev.N.at(i+1) / pow((ev.h.at(i+1)),1));
                       //cout<<" j "<<j<< " mse: "<<mse[j]<<" out: "<<out[i]<<" gamma: "<<ev.gamma[i+1]<<" n: "<<ev.N[i+1]<<" h: "<<ev.h[i+1]<<endl;
                   }
                   else
                       countGT1++;
               }

               //mse.at(j)=mse.at(j)/count;

               mse.at(j)=mse.at(j);

               if(best_mse > mse[j])
               {
                   best_mse=mse[j];
                   //cout<<"SFERICO...BEST MSE for "<<j<<"..."<<best_mse<<"...con range = "<<r<<endl;
                   best_r = r;
                   best_str = j;
               }
               else
                   mse[j] = last_mse_j;
            }
            // Visualizzare out
            //cout<<"outSph"<<i<<": "<<out[i]<<endl;
        }

        //GAUSSIANO
        if(types.at(j) == "Gau")
        {
            //cout<<"GAUSSIAN"<<endl;
            for(double r = min_range; r<max_range; r = r + max_range/range_precision)
            {
               for(unsigned int i=1; i<ev.gamma.size(); i++)
               {
                   if(ev.h.at(i)<=r && ev.h.at(i)>0)
                       out.at(i-1) = c * ( 1 - exp(-1*(pow(ev.h.at(i),2)/pow(r,2)))) + c0;
                   else
                       out.at(i-1) =  c +c0 ;
               }
               double last_mse_j = mse.at(j);
               mse.at(j) = 0;
               int count = 0;

               int countGT1 = 0;

               for(unsigned int i=0; i<out.size(); i++)
               {
                   // PESIAMO rispetto alla distanza il mse in modo che sia più importante fittare meglio
                   // la funzione per coppie di punti più vicine rispetto a quelle più lontane
                   // inoltre il peso dipende anche dal numero di coppie di punti che hanno contribuito al calcolo di gamma

                   // https://stats.stackexchange.com/questions/99944/weights-in-the-fit-variogram-method-of-gstat
                   // dove PEBESMA dice:
                   // "The intuition behind it is that estimates with more point pairs (= more data) get more weight,
                   // and that estimates at smaller lags get more weight (focus on behavior near origin)."
                   // ed anche:
                   // "The default method uses weights Nh/h2 with Nh the number of point pairs and h the distance.
                   // This criterion is not supported by theory, but by practice. "

                   if(ev.gamma.at(i+1)<=1 && countGT1<3)
                   {
                       count++;
                       mse.at(j) += pow((out.at(i) - ev.gamma.at(i+1)),2) * (ev.N.at(i+1) / pow((ev.h.at(i+1)),1));
                       //cout<<" j "<<j<< " mse: "<<mse[j]<<" out: "<<out[i]<<" gamma: "<<ev.gamma[i+1]<<" n: "<<ev.N[i+1]<<" h: "<<ev.h[i+1]<<endl;
                   }
                   else
                       countGT1++;
               }

               //mse.at(j)=mse.at(j)/count;

               mse.at(j)=mse.at(j);

               //cout<<"prima dell'if..."<<best_mse<<"..."<<mse.at(j)<<"..."<<count<<endl;
               if(best_mse > mse.at(j))
               {
                   best_mse=mse.at(j);
                   //cout<<"GAUSSIANO...BEST MSE for "<<j<<"..."<<best_mse<<"...con range = "<<r<<endl;
                   best_r = r;
                   best_str = j;
               }
               else
                   mse.at(j) = last_mse_j;
            }
            // Visualizzare out
            //cout<<"outSph"<<i<<": "<<out[i]<<endl;
        }

        //EXPONENZIALE
        if(types.at(j) == "Exp")
        {
            //cout<<"EXPONENTIAL"<<endl;
            for(double r = min_range; r<max_range; r = r + max_range/range_precision)
            {
                for(unsigned int i=1; i<ev.gamma.size(); i++)
               {
                   if(ev.h.at(i)<=r && ev.h.at(i)>0)
                       out.at(i-1) =  c * ( 1 - exp(-(ev.h.at(i)/r))) + c0;
                   else
                       out.at(i-1) =  c+c0;
               }
               double last_mse_j = mse.at(j);
               mse.at(j) = 0;
               int count = 0;

               int countGT1 = 0;

               for(unsigned int i=0; i<out.size(); i++)
               {
                   // PESIAMO rispetto alla distanza il mse in modo che sia più importante fittare meglio
                   // la funzione per coppie di punti più vicine rispetto a quelle più lontane
                   // inoltre il peso dipende anche dal numero di coppie di punti che hanno contribuito al calcolo di gamma

                   // https://stats.stackexchange.com/questions/99944/weights-in-the-fit-variogram-method-of-gstat
                   // dove PEBESMA dice:
                   // "The intuition behind it is that estimates with more point pairs (= more data) get more weight,
                   // and that estimates at smaller lags get more weight (focus on behavior near origin)."
                   // ed anche:
                   // "The default method uses weights Nh/h2 with Nh the number of point pairs and h the distance.
                   // This criterion is not supported by theory, but by practice. "

                   if(ev.gamma.at(i+1)<=1 && countGT1<3)
                   {
                       count++;
                       mse.at(j) += pow((out.at(i) - ev.gamma.at(i+1)),2) * (ev.N.at(i+1) / pow((ev.h.at(i+1)),1));
                       //cout<<" j "<<j<< " mse: "<<mse[j]<<" out: "<<out[i]<<" gamma: "<<ev.gamma[i+1]<<" n: "<<ev.N[i+1]<<" h: "<<ev.h[i+1]<<endl;
                   }
                   else
                       countGT1++;
               }

               //mse.at(j)=mse.at(j)/count;
               //mse.at(j)=mse.at(j);

               //cout<<"prima dell'if..."<<best_mse<<"..."<<mse.at(j)<<"..."<<count<<endl;
               if(best_mse > mse[j])
               {
                   best_mse=mse[j];
                   //cout<<"ESPONENZIALE...BEST MSE for "<<j<<"..."<<best_mse<<"... con range = "<<r<<endl;
                   best_r = r;
                   best_str = j;
               }
               else
                   mse[j] = last_mse_j;
            }
            // Visualizzare out
            //cout<<"outSph"<<i<<": "<<out[i]<<endl;
        }
    }

    res.sill = sill;
    res.type = types.at(best_str);
    res.range = best_r;
    res.nugget = nugget;

    cout<<endl;
    cout<<"####################################"<<endl;
    cout<<"###### FITTED VARIOGRAM MODEL ######"<<endl;
    cout<<"####################################"<<endl;
    cout<<"Model Type: "<<res.type<<endl;
    cout<<"Sill: "<<res.sill<<endl;
    cout<<"Nugget: "<<res.nugget<<endl;
    cout<<"Range: "<<res.range<<endl;
    cout<<"####################################"<<endl;
    cout<<"####################################"<<endl;
    cout<<endl;

    return res;
}

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////



GEOSTATS_INLINE
vector<variogram> fit_directional_variogram(const dir_exp_variog &dev,const double & degree_step, const double & degree_tolerance, const double &range_precision)
{
    vector<variogram> res_k (dev.N.size());

    // per ogni variogramma sperimentale direzionale bisogna fittare una funzione

    uint n_directions = dev.N.size();

    uint is_n_direction=0;    // parametro da modificare nel caso si voglia usare n_directions (=1) oppure degree_step e degree_tolerance (=0)
    vector<double> seq;

    if(is_n_direction==1)
    {
        seq.resize(n_directions+1);
        seq[0]=0;
        seq[n_directions]=180;
         for (uint i=1;i<seq.size()-1;i++)
         {
             seq[i] = seq[i-1] + 180 / n_directions ;
         }
    }

    else
    {
        n_directions = 180/degree_step;
        seq.resize(n_directions+1);

        seq[0]=0;
        for(uint i=1; i<seq.size();i++)
        {
            seq[i]= seq[i-1]+degree_step;
        }
    }

    for(uint k = 0; k< n_directions; k++)
    {
        if(dev.N.at(k).at(0)== 9999)
        {
            cout<<"NO FITTING is available for direction..."<<k<<endl;

            res_k.at(k).sill = 9999;
            res_k.at(k).range = 9999;
            res_k.at(k).nugget = 9999;
            res_k.at(k).type = "none";
            //cout<<"Variogram of direction "<<k<<": SILL..."<<res_k.at(k).sill<< " RANGE..."<<res_k.at(k).range<<" NUGGET..."<<res_k.at(k).nugget<<" MODEL..."<<res_k.at(k).type<<endl;
        }

        else
        {
            exp_variog ev_k;
            ev_k.N = dev.N.at(k);
            ev_k.h = dev.h.at(k);
            ev_k.gamma = dev.gamma.at(k);

            cout<<endl;
            if(is_n_direction==1)
                cout<<"########### Direction: "<<seq[k]<<" - "<<seq[k+1]<<" ##########"<<endl;
            else
                cout<<"###### Direction: "<<seq[k]<<" +/- "<<degree_tolerance<<" ######"<<endl;

            for(uint l=0; l<ev_k.N.size();l++)
                cout<<" N : "<<ev_k.N.at(l)<<"  h : "<<ev_k.h.at(l)<<"  gam :  "<<ev_k.gamma.at(l)<<endl;
            res_k.at(k) = fit_variogram3(ev_k, range_precision);
            cout<<"Variogram of direction "<<k<<": SILL..."<<res_k.at(k).sill<< "RANGE..."<<res_k.at(k).range<<"NUGGET..."<<res_k.at(k).nugget<<"MODEL..."<<res_k.at(k).type<<endl;
            cout<<"####################################"<<endl;
            cout<<endl;
        }
    }

    //ora che sono stati stimati i singoli valori di range sill e nugget, la funzione ritorna questi
    //valori pronti per essere elaborati da un'altra funzione che si occuperà di disegnare l'ellisse

    return res_k;
}

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////


// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
GEOSTATS_INLINE
variogram fit_covariance_model(const exp_covar &ec, const double &variance_data)
{
    variogram res;

    vector<string> types={"Sph","Gau","Exp"};

    double nugget = ec.cov.at(0);
    double sill = variance_data - nugget;     //oppure c=1 e quindi sill=1-nugget (da rivedere)
    double c=sill;
    double c0=nugget;

    double range;

    double max_range=ec.h.at(ec.h.size()-1);
    double min_range=ec.h.at(1);
    double best_mse = DBL_MAX;
    double best_r = 0;
    uint best_str =0;

    vector<double> out(ec.cov.size()-1);
    for(unsigned int i=0; i<out.size(); i++)
        out.at(i)=1;


    // CRITERIO DI SELEZIONE MIGLIOR FITTING : MSE

    vector<double> mse(types.size());

    // Inizializzo a 0 i mean square error per ciascuno type model (sferico, gaussiano. esponenziale)
    for(uint i=0 ; i < mse.size() ; i++)
        mse.at(i)=0;

    for(unsigned int j=0; j<types.size();j++)
    {
        //SFERICO
        if(types.at(j) == "Sph")
        {
            //cout<<"SFERICO"<<endl;
            for(double r = min_range; r<max_range; r = r + max_range/100.0)
            {
                //cout<<"############"<<endl;
                //cout<<"r = "<<r<<endl;
                //cout<<"############"<<endl;
               for(unsigned int i=1; i<ec.cov.size(); i++)
               {
                   if(ec.h.at(i)<=r && ec.h.at(i)>0)
                       out.at(i-1) = variance_data  - ( c * ( (3 * ec.h.at(i)) / (2 * r) - 0.5 * pow(ec.h.at(i) / r , 3) ) + c0 );     //out[h <= range] <- c * ((3 * h[h <= range]) / (2 * range) - 1 / 2 * (h[h <= range] / range)^3)
                   else
                       out.at(i-1) =  c + c0;
               }
               double last_mse_j = mse.at(j);
               mse.at(j) = 0;
               int count = 0;

               int countGT1 = 0;

               for(unsigned int i=0; i<out.size(); i++)
               {
                   if(ec.cov.at(i+1)<=variance_data && countGT1<3)
                   {
                       count++;
                       mse.at(j) += pow((out.at(i) - ec.cov.at(i+1)),2) * (ec.N.at(i+1) / pow((ec.h.at(i+1)),1));
                       //cout<<" j "<<j<< " mse: "<<mse[j]<<" out: "<<out[i]<<" gamma: "<<ec.cov[i+1]<<" n: "<<ec.N[i+1]<<" h: "<<ec.h[i+1]<<endl;
                   }
                   else
                       countGT1++;
               }

               //mse.at(j)=mse.at(j)/count;

               mse.at(j)=mse.at(j);

               if(best_mse > mse[j])
               {
                   best_mse=mse[j];
                   //cout<<"SFERICO...BEST MSE for "<<j<<"..."<<best_mse<<"...con range = "<<r<<endl;
                   best_r = r;
                   best_str = j;
               }
               else
                   mse[j] = last_mse_j;
            }
            // Visualizzare out
            //cout<<"outSph"<<i<<": "<<out[i]<<endl;
        }

        //GAUSSIANO
        if(types.at(j) == "Gau")
        {
            //cout<<"GAUSSIAN"<<endl;
            for(double r = min_range; r<max_range; r = r + max_range/100.0)
            {
                //cout<<"############"<<endl;
                //cout<<"r = "<<r<<endl;
                //cout<<"############"<<endl;
               for(unsigned int i=1; i<ec.cov.size(); i++)
               {
                   if(ec.h.at(i)<=r && ec.h.at(i)>0)
                       out.at(i-1) = variance_data  - ( c * ( 1 - exp(-1*(pow(ec.h.at(i),2)/pow(r,2)))) + c0 );
                   else
                       out.at(i-1) =  c +c0 ;
               }
               double last_mse_j = mse.at(j);
               mse.at(j) = 0;
               int count = 0;

               int countGT1 = 0;

               for(unsigned int i=0; i<out.size(); i++)
               {
                   if(ec.cov.at(i+1)<=variance_data && countGT1<3)
                   {
                       count++;
                       mse.at(j) += pow((out.at(i) - ec.cov.at(i+1)),2) * (ec.N.at(i+1) / pow((ec.h.at(i+1)),1));
                       //cout<<" j "<<j<< " mse: "<<mse[j]<<" out: "<<out[i]<<" gamma: "<<ec.cov[i+1]<<" n: "<<ec.N[i+1]<<" h: "<<ec.h[i+1]<<endl;
                   }
                   else
                       countGT1++;
               }

               mse.at(j)=mse.at(j);

               //cout<<"prima dell'if..."<<best_mse<<"..."<<mse.at(j)<<"..."<<count<<endl;
               if(best_mse > mse.at(j))
               {
                   best_mse=mse.at(j);
                   //cout<<"GAUSSIANO...BEST MSE for "<<j<<"..."<<best_mse<<"...con range = "<<r<<endl;
                   best_r = r;
                   best_str = j;
               }
               else
                   mse.at(j) = last_mse_j;
            }
            // Visualizzare out
            //cout<<"outSph"<<i<<": "<<out[i]<<endl;
        }

        //EXPONENZIALE
        if(types.at(j) == "Exp")
        {
            //cout<<"EXPONENTIAL"<<endl;
            for(double r = min_range; r<max_range; r = r + max_range/100.0)
            {
                //cout<<"############"<<endl;
                //cout<<"r = "<<r<<endl;
                //cout<<"############"<<endl;
                for(unsigned int i=1; i<ec.cov.size(); i++)
               {
                   if(ec.h.at(i)<=r && ec.h.at(i)>0)
                       out.at(i-1) = variance_data  - ( c * ( 1 - exp(-(ec.h.at(i)/r))) + c0);
                   else
                       out.at(i-1) =  c+c0;
               }
               double last_mse_j = mse.at(j);
               mse.at(j) = 0;
               int count = 0;

               int countGT1 = 0;

               for(unsigned int i=0; i<out.size(); i++)
               {
                   if(ec.cov.at(i+1)<=variance_data && countGT1<3)
                   {
                       count++;
                       mse.at(j) += pow((out.at(i) - ec.cov.at(i+1)),2) * (ec.N.at(i+1) / pow((ec.h.at(i+1)),1));
                       //cout<<" j "<<j<< " mse: "<<mse[j]<<" out: "<<out[i]<<" gamma: "<<ec.cov[i+1]<<" n: "<<ec.N[i+1]<<" h: "<<ec.h[i+1]<<endl;
                   }
                   else
                       countGT1++;
               }

               //cout<<"prima dell'if..."<<best_mse<<"..."<<mse.at(j)<<"..."<<count<<endl;
               if(best_mse > mse[j])
               {
                   best_mse=mse[j];
                   //cout<<"ESPONENZIALE...BEST MSE for "<<j<<"..."<<best_mse<<"... con range = "<<r<<endl;
                   best_r = r;
                   best_str = j;
               }
               else
                   mse[j] = last_mse_j;
            }
            // Visualizzare out
            //cout<<"outSph"<<i<<": "<<out[i]<<endl;
        }
    }

    res.sill = sill;
    res.type = types.at(best_str);
    res.range = best_r;
    res.nugget = nugget;

    cout<<endl;
    cout<<"#####################################"<<endl;
    cout<<"###### FITTED COVARIANCE MODEL ######"<<endl;
    cout<<"#####################################"<<endl;
    cout<<"Model Type: "<<res.type<<endl;
    cout<<"Sill: "<<res.sill<<endl;
    cout<<"Nugget: "<<res.nugget<<endl;
    cout<<"Range: "<<res.range<<endl;
    cout<<"####################################"<<endl;
    cout<<"####################################"<<endl;
    cout<<endl;

    return res;
}
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////





// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
GEOSTATS_INLINE
double fit_covariance_at_h(const exp_covar &ec , double h)
{
    double cov_at_h;
    for(uint i=0; i< (ec.N.size()-1); i++)
    {
        if(ec.h.at(i)<h & ec.h.at(i+1)>h)
        {
            cov_at_h= ec.cov.at(i) + ( ( ( ec.cov.at(i+1) - ec.cov.at(i) ) / (ec.h.at(i+1) - ec.h.at(i) ) ) * (h - ec.h.at(i) ) );
            //cout<<"cov_at_h= "<<cov_at_h<<"   at h "<<h<<endl;
            //cout<<"ec.cov.at(i) = "<<ec.cov.at(i)<<endl;
            //cout<<"ec.cov.at(i+1) = "<<ec.cov.at(i+1)<<endl;
            //cout<<"ec.h.at(i) = "<<ec.h.at(i)<<endl;
            //cout<<"ec.h.at(i+1) = "<<ec.h.at(i+1)<<endl;
        }
    }
    return cov_at_h;
}

GEOSTATS_INLINE
double give_gamma_from_lag(const variogram & v, const double & h)
{
    //SFERICO
    if(v.type == "Sph")
    {
        if(h<=v.range)
            return (v.sill * ( (3 * h) / (2 * v.range) - 0.5 * pow(h / v.range , 3) ) + v.nugget);
        else
            return (v.sill+v.nugget);

        //return (v.sill+v.nugget) * ((3 * h) / (2 * v.range) - 1 / 2.0 * pow(h / v.range,3));
        //return v.sill;
    }


    //GAUSSIANO
    if(v.type == "Gau")
    {
        if(h<=v.range)
            return (v.sill * ( 1 - exp(-1*(pow(h,2)/pow(v.range,2)))) + v.nugget);
        else
            return (v.sill+v.nugget);

        //return (v.sill+v.nugget) * ( 1 - exp(-(pow(h,2)/pow(v.range,2))));
        //return v.sill;
    }


    //EXPONENZIALE
    if(v.type == "Exp")
    {
        if(h<=v.range)
            return (v.sill * ( 1 - exp(-(h/v.range))) + v.nugget);
        else
            return (v.sill+v.nugget);

        //return v.sill;
        //return (v.sill+v.nugget)  * ( 1 - exp(-(h/v.range)));
    }
}


GEOSTATS_INLINE
double give_cov_from_lag(const variogram & v, const double & h)
{
    double result;
    double value_variog = give_gamma_from_lag(v,h);

    result=(v.sill + v.nugget) - value_variog;

    return result;

}


// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
