#include<math.h>
#include<vector>
#include<numeric>
#include<cmath>
#include<iostream>
#include<algorithm>
#include<random>


#include "hermite_polynomials.h"

#include "normal_score.h"
#include "variogram.h"
//#include <stats.h>

using namespace std;




// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> normal_density(const vector<double> & input)
{
    vector<double> res(input.size());
    for(unsigned int i=0;i<res.size();i++)
    {
        res[i]= 1/sqrt(2*M_PI)* exp(-(input[i]*input[i])/2) ;
    }
    return(res);
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////




// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> hermite_polynomial(const vector<double> & values, const unsigned int p, const bool & noprint)
{
    vector<double> res(values.size()*(p+1));

    if(noprint==false){
    cout<<"##############################################"<<endl;
    cout<<"##############################################"<<endl;
    cout<<"HERMITE POLYNOMIAL VALUES UP TO THE DEGREE "<<p<<endl;
    cout<<"##############################################"<<endl;
    cout<<"##############################################"<<endl;}

    for(unsigned int j=0;j<(p+1);j++)
    {
        if(noprint==false)
        cout<<"ordine p = "<<j<<"   ->   ";

        for(unsigned int i=0;i<values.size();i++)
        {
            if(j==0)
            {
                res[j*values.size()+i]=1;
            }
            if(j==1)
            {
                res[j*values.size()+i]=-values[i];
            }
            if(j>1)
            {
               res[j*values.size()+i]=(-1/(sqrt(j))) * values[i] * res[(j-1)*values.size() + i] -
                                      (sqrt((static_cast<double>(j-1))/j))*res[(j-2)*values.size()+i];
            }

            // Per la visualizzazione
            if(noprint==false)
            {
            cout<<res[j*values.size()+i]<<" ";
            if(i==values.size()-1){cout<<endl;}
            }
        }
    }

    return(res);
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////




// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> hermite_coefficients(const vector<double> & values_original,
                                    const vector<double> & values_transformed,
                                    const unsigned int & p)
{
    vector<double> f((p+1));

    f.at(0) = mean(values_original);

    vector <double> F (values_original.size()*(p+1));

    vector <double>  g = normal_density(values_transformed);

    unsigned int k=1;
    for(unsigned int j=1; j<p+1; j++)
    {
      //cout<<"###########################################"<<endl;
      vector <double>  herm_poly =  hermite_polynomial(values_transformed,j-1, true);
      //cout<<"###########################################"<<endl;
      for(unsigned int i=1; i<values_original.size(); i++)
      {
        //cout<<"values_original[i-1]-values_original[i]"<<values_original[i-1]-values_original[i]<<endl;
        F[j*values_original.size()+i] = (values_original[i-1]-values_original[i])
                                        *(1/sqrt(j))
                                        * herm_poly[(j-1)*values_transformed.size()+i]
                                        * g[i];

        f[k]+=F[j*values_original.size()+i];

        if(i==values_original.size()-1)
            k+=1;
       }
    }

    cout<<endl;
    cout<<"################################"<<endl;
    cout<<"################################"<<endl;
    cout<<"HERMITE COEFFICIENT OF ORDER "<<p<<endl;
    cout<<"################################"<<endl;
    cout<<"################################"<<endl;
    for(unsigned int i=0;i<f.size();i++)
        cout<<"f_"<<i<<" = "<<f[i]<<endl;
    cout<<"################################"<<endl;
    cout<<"################################"<<endl;
    cout<<"################################"<<endl;
    cout<<"################################"<<endl;
    return f;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////



// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> block_hermite_coefficients(const vector<double> & coeff_hermite,
                                    const double & r_i,
                                    const unsigned int & p)
{
    vector<double> f((p+1));

    for(uint i=0 ; i< f.size();i++)
        f[i]=coeff_hermite[i]*pow(r_i,i);

    return f;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> back_transform_with_hermite(const vector<double> & coeff_hermite,
                                           const unsigned int & p,
                                           const vector<double> & r_i,
                                           const vector<double> & y)
{
    vector<double> z(y.size());
    vector<double> y2(y.size());

    for(uint i=0;i<y.size(); i++)
    {
        y2[i] = y[i] / r_i[i];               // DGM-2 ... potrebbe anche essere messo fuori da questa funzione
    }

    //y2[0]=2.5;
    //y2[1]=-2.5;
    //vector<double> poly_hermite =hermite_polynomial(y2, p, true);
    vector<double> poly_hermite =hermite_polynomial(y, p, true);


    for(uint i=0; i< y2.size(); i++)
    //for(uint i=0; i< 2; i++)
    {
        z[i]=0;

        for(uint j=0; j<p; j++)
        {
            z[i] = z[i] + coeff_hermite[j] * pow(r_i[i],j) * poly_hermite[i + y.size()*j];
            //z[i] = z[i] + coeff_hermite[j] * poly_hermite[i + y2.size()*j];

            cout<<"(i,j): ("<<i<<","<<j<<") ... y[i] =  "<<y[i]<<" ... z[i] = "<<z[i]<<"...coeff_hermite[j]: "<<coeff_hermite[j]<<"...pow(r_i[i],j): "<<pow(r_i[i],j)<<"...poly_hermite[i + y.size()*j]: "<<poly_hermite[i + y.size()*j]<<endl;


            //cout<<"i="<<i<<" , j="<<j<<"  (i + y2.size()*j) "<<i + y2.size()*j<<endl;
            //cout<<"z[i]="<<z[i]<<" ---coeff_hermite[j]"<<coeff_hermite[j]<<" ---poly_hermite[i + y2.size()*j]="<<poly_hermite[i + y2.size()*j]<<endl;
        }

        //cout<<i<<"...back transformed hermite..."<<z[i]<<" ...y2[i]... "<<y2[i]<<"..."<<y[i]<<"..."<<r_i[i]<<endl;
        //cout<<"#######################################################################"<<endl;
    }
    return z;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
