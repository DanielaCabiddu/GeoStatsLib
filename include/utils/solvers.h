#ifndef SOLVERS_H
#define SOLVERS_H
#include <armadillo>
#include "geostatslib/geostats_inline.h"

GEOSTATS_INLINE
vec solveTria(mat C, vec D, int neq)
{

    std::vector<double> a,r;

    int row = C.n_rows;

    for (int rs = 0; rs<row; rs++) {
        for (int c =0 ; c<=rs ; c++) {
            a.push_back( C(rs,c) );
            // cout<<"a "<<C(rs,c)<<endl;
        }
        r.push_back(D(rs));
    }


    int nsb = 1;
    int nright = 1;


    vec s(neq);

    int ij = 0;

    double tol   = 0.1e-15;
    int ising = 0;
    int nn    = neq*(neq+1)/2;
    int nm    = nsb*neq;
    int m1    = neq -1;
    int kk    = 0;

    for (int k = 1; k<=m1; k++)
    {
        kk=kk+k;
        double ak = a[kk-1];

        if(abs(ak) < tol)
        {
            ising=k;
            for(double v:a){
                cerr << v <<endl;
            }
            cerr << "Error "<< ak << endl;
            return 0;
        }
        //     cout << "ak" <<ak<<endl;
        int km1=k-1;
        for (int iv = 1; iv <=nright; iv++)
        {
            int nm1=nm*(iv-1);
            int ii = static_cast<int>(kk+nn*(iv-1));

            double piv= 1.0 / a[ii-1];
            int lp=0;
            for (int i=k; i<=m1; i++)
            {
                int ll=ii;
                ii=ii+i;
                double ap=a[ii-1]*piv;

                lp = lp+1;
                ij= ii - km1;
                for (int j = i; j<=m1; j++)
                {
                    ij=ij+j;
                    ll=ll+j;
                    a[ij-1] = a[ij-1] - ap*a[ll-1];



                }
                for (int llb = k; llb <= nm; llb=llb+neq)
                {
                    int ind = llb + lp + nm1;
                    int ll1 = llb + nm1;
                    r[ind-1] = r[ind-1] - ap * r[ll1-1];
                }
            }
        }
    }


    // Error checking - singular matrix:

    int ijm=static_cast<int> (ij-nn*(nright-1));
    if(abs( a[ijm-1] ) < tol)
    {
        ising=neq;
        cerr << "error singular matrix" << endl;
        return 0;
    }

    for (int iv = 1;iv<=nright; iv++)
    {

        int nm1 = nm * (iv-1);
        int ij= static_cast<int>(ijm+nn*(iv-1));
        double piv=1.0 / a[ij-1];
        for (int llb = neq; llb <= nm; llb=llb+neq)
        {
            int ll1=llb+nm1;
            s.at(ll1-1) = r.at(ll1-1) * piv;
        }
        int i=neq;
        kk = ij;
        for (int ii = 1; ii <= m1; ii++)
        {
            kk= kk - i;
            piv = 1.0 / a[kk-1];
            i=i - 1;
            for (int llb = i; llb<= nm; llb= llb + neq)
            {
                int ll1=llb + nm1;
                int ind = ll1;
                double ap = r[ind-1];
                ij = kk;
                for (int j = i; j <= m1; j++)
                {
                    ij = ij+j;
                    ind=ind+1;
                    ap=ap - a[ij-1] * s[ind-1];
                }
                s[ll1-1]= ap * piv;
            }
        }

    }
    return s;
}

#endif // SOLVERS_H
