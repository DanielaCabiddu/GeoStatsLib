#ifndef TETRAHEDRON_GRID_H
#define TETRAHEDRON_GRID_H

#include <string>

using namespace std;

int i4_max ( int i1, int i2 );
int i4_min ( int i1, int i2 );
void r83vec_print_part ( int n, double a[], int max_print, string title );
void r8mat_print ( int m, int n, double a[], string title );
void r8mat_print_some ( int m, int n, double a[], int ilo, int jlo, int ihi,
  int jhi, string title );
void r8mat_write ( string output_filename, int m, int n, double table[] );
double *tetrahedron_grid ( int n, double t[], int ng );
double *tetrahedron_grid_random ( int n, double t[], int ng );
double double_rand(double min,double max);
int tetrahedron_grid_count ( int n );
void timestamp ( );


#ifndef STATIC_LIB
#include "tetrahedron_grid.cpp"
#endif

#endif
