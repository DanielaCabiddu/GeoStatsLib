#ifndef SOLVERS_H
#define SOLVERS_H
#include <armadillo>
#include "geostatslib/geostats_inline.h"

GEOSTATS_INLINE
vec solveTria(const mat &C, const vec &D, int neq) {
    // Prova a usare il solutore di Armadillo per matrici triangolari
    /*if (C.is_trimatl()) {
        try {
            return solve(trimatl(C), D);
        } catch(...) {
            // Continua con l'implementazione manuale se Armadillo fallisce
        }
    }*/

    // Preallocazione dei vettori con dimensione esatta
    std::vector<double> a;
    std::vector<double> r;
    a.reserve(neq*(neq+1)/2);
    r.reserve(neq);

    // Conversione efficiente
    for (int rs = 0; rs < neq; rs++) {
        for (int c = 0; c <= rs; c++) {
            a.push_back(C(rs, c));
        }
        r.push_back(D(rs));
    }

    const int nsb = 1;
    const int nright = 1;
    const double tol = 1.0e-15;

    vec s(neq);

    int nn = neq * (neq + 1) / 2;
    int nm = nsb * neq;
    int m1 = neq - 1;
    int kk = 0;
    int ij = 0;

    // Fase di decomposizione
    for (int k = 1; k <= m1; k++) {
        kk += k;
        double ak = a[kk - 1];

        // Gestione errore più efficiente
        if (std::abs(ak) < tol) {
            std::cerr << "Matrice singolare a k=" << k << ", pivot=" << ak << std::endl;
            return vec();
        }

        int km1 = k - 1;
        for (int iv = 1; iv <= nright; iv++) {
            int nm1 = nm * (iv - 1);
            int ii = kk + nn * (iv - 1);

            double piv = 1.0 / a[ii - 1];
            int lp = 0;

            for (int i = k; i <= m1; i++) {
                int ll = ii;
                ii += i;
                double ap = a[ii - 1] * piv;

                lp++;
                ij = ii - km1;

                // Cicli ottimizzati
                for (int j = i; j <= m1; j++) {
                    ij += j;
                    ll += j;
                    a[ij - 1] -= ap * a[ll - 1];
                }

                for (int llb = k; llb <= nm; llb += neq) {
                    int ind = llb + lp + nm1;
                    int ll1 = llb + nm1;
                    r[ind - 1] -= ap * r[ll1 - 1];
                }
            }
        }
    }

    // Controllo matrice singolare
    int ijm = ij - nn * (nright - 1);
    if (std::abs(a[ijm - 1]) < tol) {
        std::cerr << "Matrice singolare nell'ultimo elemento" << std::endl;
        return vec();
    }

    // Fase di sostituzione all'indietro
    for (int iv = 1; iv <= nright; iv++) {
        int nm1 = nm * (iv - 1);
        ij = ijm + nn * (iv - 1);
        double piv = 1.0 / a[ij - 1];

        for (int llb = neq; llb <= nm; llb += neq) {
            int ll1 = llb + nm1;
            s(ll1 - 1) = r[ll1 - 1] * piv;
        }

        int i = neq;
        kk = ij;

        for (int ii = 1; ii <= m1; ii++) {
            kk -= i;
            piv = 1.0 / a[kk - 1];
            i--;

            for (int llb = i; llb <= nm; llb += neq) {
                int ll1 = llb + nm1;
                int ind = ll1;
                double ap = r[ind - 1];
                ij = kk;

                for (int j = i; j <= m1; j++) {
                    ij += j;
                    ind++;
                    ap -= a[ij - 1] * s(ind - 1);
                }

                s(ll1 - 1) = ap * piv;
            }
        }
    }
    //delocate the vectors
    std::vector<double>().swap(a);
    std::vector<double>().swap(r);

    return s;
}

// "Safe" solve: try arma::solve and fall back to pseudo-inverse if matrix is ill-conditioned
GEOSTATS_INLINE
bool safe_solve(arma::vec &x, const arma::mat &C, const arma::vec &D)
{
    try {
        // quick guard
        if (C.n_rows == 0 || C.n_cols == 0) {
            return false;
        }

        // compute condition number via SVD
        double cnd = 0.0;
        {
            arma::vec s;
            arma::mat U, V;
            if (arma::svd(U, s, V, C)) {
                if (s.n_elem > 0) {
                    double smax = s.max();
                    double smin = s.min();
                    if (smin == 0.0) cnd = std::numeric_limits<double>::infinity();
                    else cnd = smax / smin;
                }
            }
        }

        // if well-conditioned, use regular solve
        if (std::isfinite(cnd) && cnd < 1e12) {
            bool solved = arma::solve(x, C, D);
            if (solved)
                return true;
        }

        // fallback: try refined solve
        if (arma::solve(x, C, D, arma::solve_opts::refine)) {
            return true;
        }

        // last resort: use pseudo-inverse (pinv)
        x = arma::pinv(C) * D;
        return true;
    } catch (...) {
        // if anything fails, return false
        return false;
    }
}

#endif // SOLVERS_H
