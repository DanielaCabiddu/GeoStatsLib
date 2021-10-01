#include<math.h>
#include<vector>
#include<numeric>
#include<cmath>
#include<iostream>
#include<algorithm>
#include<random>

// EXTERNAL LIBRARY
#include "../../../external/sobol_code/sobol_lib.hpp"
#include "../../../external/tetrahedron_grid/tetrahedron_grid.hpp"
#include "../../../external/CVT/CVT_lib.h"

#include "../../../external/LBFGSpp-master/include/LBFGS.h"
#include "../../../external/LBFGSpp-master/include/LBFGSB.h"
#include "../../../external/LBFGSpp-master/include/LBFGSpp/Param.h"
#include "../../../external/LBFGSpp-master/DGM1_function.cpp"


#include "hermite_polynomials.h"
#include "normal_score.h"
#include "variogram.h"
//#include <stats.h>

#include "DD.h"

using namespace std;




// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> sobol_sequence(const vector<double> & tet, const unsigned int & n,
                              const bool & BB = 0, double range_width=1, double range_height=1, double range_depth=1,
                              double min_width=0, double min_height=0, double min_depth=0)
{
    vector<double> out;

# define DIM_MAX 3
    int dim_num = DIM_MAX;

    int j;
    float r[DIM_MAX];
    int seed=0;
    int seed_in;
    int seed_out;

    if( BB == 0)     // se non viene specificata la Bounding Box il default è il cubo unitario. Questo pezzo di codice potrebbe essere superfluo
    {
        range_width = 1;
        range_height = 1;
        range_depth = 1;

        min_width = 0;
        min_height = 0;
        min_depth = 0;
    }


    string filename = "prova_sobol_10.xyz";
    ofstream fileoutput;
    fileoutput.open ( filename.c_str ( ) );


  for ( unsigned int i = 0; i <= n; i++ )
  {
    seed_in = seed;
    i4_sobol ( dim_num, &seed, r );
    seed_out = seed;

    //cout<<"---i = "<<i<<" ---r[0]..."<<r[0]<<"...r[1]: "<<r[1]<<"...r[2]..."<<r[2]<<endl;

      for ( j = 0; j < dim_num; j++ )
      {
          // Rescaled cubes to represent the Bounding Box of teth
          if(j==0)
              r[j] = min_width + range_width * r[j];
          if(j==1)
              r[j] = min_height + range_height * r[j];
          if(j==2)
              r[j] = min_depth + range_depth * r[j];


          fileoutput << setprecision(8) << r[j] <<" ";

          out.push_back(r[j]);
      }

      fileoutput << "\n";

      //cout<<"---i = "<<i<<" ---r[0]..."<<r[0]<<"...r[1]: "<<r[1]<<"...r[2]..."<<r[2]<<" DOPO"<<endl;

  }

  fileoutput.close ( );

  return out;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
void sobol_sequence2(const string & filename, const unsigned int & n, const unsigned int & dim ,
                    const bool & BB, double width, double height, double depth)
{

# define DIM_MAX dim

    int dim_num = DIM_MAX;
    //unsigned int n=1000;
    int j;
    float r[DIM_MAX];
    int seed=0;
    int seed_in;
    int seed_out;

    if( BB == 0)     // se non viene specificata la Bounding Box il default è il cubo unitario. Questo pezzo di codice potrebbe essere superfluo
    {
        width = 1;
        height = 1;
        depth = 1;
    }

    ofstream output;
  //
  //  Open the file.
  //
    output.open ( filename.c_str ( ) );

    if ( !output )
    {
      cerr << "\n";
      cerr << "  Could not open the output file.\n";
      exit ( 1 );
    }

  //cout << "\n";
  //cout << "  Using dimension DIM_NUM =   " << dim_num << "\n";
  //cout << "\n";

  for ( unsigned int i = 0; i <= n; i++ )
  {
    seed_in = seed;
    i4_sobol ( dim_num, &seed, r );
    seed_out = seed;

    //cout << setw(6) << seed_in << "  "
    //     << setw(6) << seed_out << "  ";
      for ( j = 0; j < dim_num; j++ )
      {
          // Rescaled cubes to represent the Bounding Box of teth
          if(BB == 1)
          {
              if(j==0)
                  r[j] = width * r[j];
              if(j==1)
                  r[j] = height * r[j];
              if(j==2)
                  r[j] = depth * r[j];
          }

         // cout << setw(14) << r[j] << "  ";
        //
        //  Write the data.
        //
         output << setprecision(8) << r[j] <<" ";

      }
      //cout << "\n";
      output << "\n";
  }
  //
  //  Close the file.
  //
    output.close ( );

    //cout<<"ho creato il file ... "<<filename<<endl;

}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
bool point_is_in_teth(const vector<double> & tet , double x , double y , double z)
{
    bool ret=0;

    // RIFERIMENTO: http://steve.hollasch.net/cgindex/geometry/ptintet.html
    double mat0[10][10];
    double mat1[10][10];
    double mat2[10][10];
    double mat3[10][10];
    double mat4[10][10];

    int dim_matrix=4;

    //MATRICE 0
    mat0[0][0]=tet[0];
    mat0[0][1]=tet[1];
    mat0[0][2]=tet[2];
    mat0[0][3]=1;
    mat0[1][0]=tet[3];
    mat0[1][1]=tet[4];
    mat0[1][2]=tet[5];
    mat0[1][3]=1;
    mat0[2][0]=tet[6];
    mat0[2][1]=tet[7];
    mat0[2][2]=tet[8];
    mat0[2][3]=1;
    mat0[3][0]=tet[9];
    mat0[3][1]=tet[10];
    mat0[3][2]=tet[11];
    mat0[3][3]=1;

/*
    cout<<"MATRICE 0"<<endl;
    for(int i=0;i<4;i++)
        for(int j=0;j<4;j++)
        {
            cout<<mat0[i][j]<<" ";
            if(j==3) cout<<endl;
        }
    cout<<"determinant 0 ... "<<determinant(dim_matrix, mat0)<<endl;
*/

    //MATRICE 1
    mat1[0][0]=x;
    mat1[0][1]=y;
    mat1[0][2]=z;
    mat1[0][3]=1;
    mat1[1][0]=tet[3];
    mat1[1][1]=tet[4];
    mat1[1][2]=tet[5];
    mat1[1][3]=1;
    mat1[2][0]=tet[6];
    mat1[2][1]=tet[7];
    mat1[2][2]=tet[8];
    mat1[2][3]=1;
    mat1[3][0]=tet[9];
    mat1[3][1]=tet[10];
    mat1[3][2]=tet[11];
    mat1[3][3]=1;


/*
    cout<<"MATRICE 1"<<endl;
    for(int i=0;i<4;i++)
        for(int j=0;j<4;j++)
        {
            cout<<mat1[i][j]<<" ";
            if(j==3) cout<<endl;
        }
    cout<<"determinant 1 ... "<<determinant(dim_matrix, mat1)<<endl;
*/


    //MATRICE 2
    mat2[0][0]=tet[0];
    mat2[0][1]=tet[1];
    mat2[0][2]=tet[2];
    mat2[0][3]=1;
    mat2[1][0]=x;
    mat2[1][1]=y;
    mat2[1][2]=z;
    mat2[1][3]=1;
    mat2[2][0]=tet[6];
    mat2[2][1]=tet[7];
    mat2[2][2]=tet[8];
    mat2[2][3]=1;
    mat2[3][0]=tet[9];
    mat2[3][1]=tet[10];
    mat2[3][2]=tet[11];
    mat2[3][3]=1;

/*
    cout<<"MATRICE 2"<<endl;
    for(int i=0;i<4;i++)
        for(int j=0;j<4;j++)
        {
            cout<<mat2[i][j]<<" ";
            if(j==3) cout<<endl;
        }
    cout<<"determinant 2 ... "<<determinant(dim_matrix, mat2)<<endl;
*/


    //MATRICE 3
    mat3[0][0]=tet[0];
    mat3[0][1]=tet[1];
    mat3[0][2]=tet[2];
    mat3[0][3]=1;
    mat3[1][0]=tet[3];
    mat3[1][1]=tet[4];
    mat3[1][2]=tet[5];
    mat3[1][3]=1;
    mat3[2][0]=x;
    mat3[2][1]=y;
    mat3[2][2]=z;
    mat3[2][3]=1;
    mat3[3][0]=tet[9];
    mat3[3][1]=tet[10];
    mat3[3][2]=tet[11];
    mat3[3][3]=1;

/*
    cout<<"MATRICE 3"<<endl;
    for(int i=0;i<4;i++)
        for(int j=0;j<4;j++)
        {
            cout<<mat3[i][j]<<" ";
            if(j==3) cout<<endl;
        }
    cout<<"determinant 3 ... "<<determinant(dim_matrix, mat3)<<endl;
*/


    //MATRICE 4
    mat4[0][0]=tet[0];
    mat4[0][1]=tet[1];
    mat4[0][2]=tet[2];
    mat4[0][3]=1;
    mat4[1][0]=tet[3];
    mat4[1][1]=tet[4];
    mat4[1][2]=tet[5];
    mat4[1][3]=1;
    mat4[2][0]=tet[6];
    mat4[2][1]=tet[7];
    mat4[2][2]=tet[8];
    mat4[2][3]=1;
    mat4[3][0]=x;
    mat4[3][1]=y;
    mat4[3][2]=z;
    mat4[3][3]=1;

/*
    cout<<"MATRICE 4"<<endl;
    for(int i=0;i<4;i++)
        for(int j=0;j<4;j++)
        {
            cout<<mat4[i][j]<<" ";
            if(j==3) cout<<endl;
        }
    cout<<"determinant 4 ... "<<determinant(dim_matrix, mat4)<<endl;
*/

    //cout<<"punto: ("<<x<<","<<y<<","<<z<<")"<<endl;
    //cout<<"tet: "<<tet[0]<<","<<tet[1]<<","<<tet[2]<<","<<endl<<tet[3]<<","<<tet[4]<<","<<tet[5]<<","<<endl<<tet[6]<<","<<tet[7]<<","<<tet[8]<<","<<endl<<tet[9]<<","<<tet[10]<<","<<tet[11]<<endl;

    vector<double> det(5);

    det[0] = determinant(dim_matrix, mat0);
    det[1] = determinant(dim_matrix, mat1);
    det[2] = determinant(dim_matrix, mat2);
    det[3] = determinant(dim_matrix, mat3);
    det[4] = determinant(dim_matrix, mat4);

    //for(unsigned int i = 0; i<5;i++)
    //    cout<<"determinante "<<i<<" ... "<<det[i]<<endl;

    if(det[0] <= 0.00000001 && det[0] >= -0.00000001)
        det[0]=0;
    if(det[1] <= 0.00000001 && det[1] >= -0.00000001)
        det[1]=0;
    if(det[2] <= 0.00000001 && det[2] >= -0.00000001)
        det[2]=0;
    if(det[3] <= 0.00000001 && det[3] >= -0.00000001)
        det[3]=0;
    if(det[4] <= 0.00000001 && det[4] >= -0.00000001)
        det[4]=0;

    if(det[0]==0)
    {
        //cout<<"Tetraedro degenere"<<endl;
        return 0;
    }
    if(det[1]== 0 || det[2]== 0 || det[3]== 0 || det[4]== 0)
    {
        //cout<<"Point P lies on one boundary (boundary i being that boundary formed by the three points other than Vi)"<<endl;
    }

    //for(unsigned int i = 0; i<5;i++)
    //    cout<<"determinante "<<i<<" ... "<<det[i]<<endl;

    //double b1 = det[1]/det[0];
    //double b2 = det[2]/det[0];
    //double b3 = det[3]/det[0];
    //double b4 = det[4]/det[0];  // barycentric coordinates


    if(det[0]*det[1]>= 0 && det[0]*det[2]>= 0 && det[0]*det[3]>= 0 && det[0]*det[4]>= 0)
    //if( b1>0 || b2>0  || b3>0  || b4>0 )
    {
        ret =  1;
        /*cout<<"il punto: ("<<x<<","<<y<<","<<z<<") è DENTRO al tet: "<<endl;
        cout<<tet[0]<<","<<tet[1]<<","<<tet[2]<<","<<endl
                   <<tet[3]<<","<<tet[4]<<","<<tet[5]<<","<<endl
                  <<tet[6]<<","<<tet[7]<<","<<tet[8]<<","<<endl
                 <<tet[9]<<","<<tet[10]<<","<<tet[11]<<endl;*/
        //cout<<"il punto è dentroooooooooooooooooooooooooooooooooooooooooooo"<<endl;
    }

    return ret;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
bool point_is_in_teth2(double tet[12] , double x , double y , double z)
{
    bool ret=1;

    // RIFERIMENTO: http://steve.hollasch.net/cgindex/geometry/ptintet.html
    double mat0[10][10];
    double mat1[10][10];
    double mat2[10][10];
    double mat3[10][10];
    double mat4[10][10];

    int dim_matrix=4;

    //MATRICE 0
    mat0[0][0]=tet[0];
    mat0[0][1]=tet[1];
    mat0[0][2]=tet[2];
    mat0[0][3]=1;
    mat0[1][0]=tet[3];
    mat0[1][1]=tet[4];
    mat0[1][2]=tet[5];
    mat0[1][3]=1;
    mat0[2][0]=tet[5];
    mat0[2][1]=tet[7];
    mat0[2][2]=tet[8];
    mat0[2][3]=1;
    mat0[3][0]=tet[9];
    mat0[3][1]=tet[10];
    mat0[3][2]=tet[11];
    mat0[3][3]=1;

    /*
    cout<<"MATRICE 0"<<endl;
    for(int i=0;i<4;i++)
        for(int j=0;j<4;j++)
        {
            cout<<mat0[i][j]<<" ";
            if(j==3) cout<<endl;
        }
*/

    //MATRICE 1
    mat1[0][0]=x;
    mat1[0][1]=y;
    mat1[0][2]=z;
    mat1[0][3]=1;
    mat1[1][0]=tet[3];
    mat1[1][1]=tet[4];
    mat1[1][2]=tet[5];
    mat1[1][3]=1;
    mat1[2][0]=tet[5];
    mat1[2][1]=tet[7];
    mat1[2][2]=tet[8];
    mat1[2][3]=1;
    mat1[3][0]=tet[9];
    mat1[3][1]=tet[10];
    mat1[3][2]=tet[11];
    mat1[3][3]=1;

    /*
    cout<<"MATRICE 1"<<endl;
    for(int i=0;i<4;i++)
        for(int j=0;j<4;j++)
        {
            cout<<mat1[i][j]<<" ";
            if(j==3) cout<<endl;
        }
*/

    //MATRICE 2
    mat2[0][0]=tet[0];
    mat2[0][1]=tet[1];
    mat2[0][2]=tet[2];
    mat2[0][3]=1;
    mat2[1][0]=x;
    mat2[1][1]=y;
    mat2[1][2]=z;
    mat2[1][3]=1;
    mat2[2][0]=tet[5];
    mat2[2][1]=tet[7];
    mat2[2][2]=tet[8];
    mat2[2][3]=1;
    mat2[3][0]=tet[9];
    mat2[3][1]=tet[10];
    mat2[3][2]=tet[11];
    mat2[3][3]=1;

/*
    cout<<"MATRICE 2"<<endl;
    for(int i=0;i<4;i++)
        for(int j=0;j<4;j++)
        {
            cout<<mat2[i][j]<<" ";
            if(j==3) cout<<endl;
        }
*/

    //MATRICE 3
    mat3[0][0]=tet[0];
    mat3[0][1]=tet[1];
    mat3[0][2]=tet[2];
    mat3[0][3]=1;
    mat3[1][0]=tet[3];
    mat3[1][1]=tet[4];
    mat3[1][2]=tet[5];
    mat3[1][3]=1;
    mat3[2][0]=x;
    mat3[2][1]=y;
    mat3[2][2]=z;
    mat3[2][3]=1;
    mat3[3][0]=tet[9];
    mat3[3][1]=tet[10];
    mat3[3][2]=tet[11];
    mat3[3][3]=1;

    /*
    cout<<"MATRICE 3"<<endl;
    for(int i=0;i<4;i++)
        for(int j=0;j<4;j++)
        {
            cout<<mat3[i][j]<<" ";
            if(j==3) cout<<endl;
        }
*/

    //MATRICE 4
    mat4[0][0]=tet[0];
    mat4[0][1]=tet[1];
    mat4[0][2]=tet[2];
    mat4[0][3]=1;
    mat4[1][0]=tet[3];
    mat4[1][1]=tet[4];
    mat4[1][2]=tet[5];
    mat4[1][3]=1;
    mat4[2][0]=tet[5];
    mat4[2][1]=tet[7];
    mat4[2][2]=tet[8];
    mat4[2][3]=1;
    mat4[3][0]=x;
    mat4[3][1]=y;
    mat4[3][2]=z;
    mat4[3][3]=1;

    /*
    cout<<"MATRICE 4"<<endl;
    for(int i=0;i<4;i++)
        for(int j=0;j<4;j++)
        {
            cout<<mat4[i][j]<<" ";
            if(j==3) cout<<endl;
        }
*/

    vector<double> det(5);

    det[0] = determinant(dim_matrix, mat0);
    det[1] = determinant(dim_matrix, mat1);
    det[2] = determinant(dim_matrix, mat2);
    det[3] = determinant(dim_matrix, mat3);
    det[4] = determinant(dim_matrix, mat4);

    //for(unsigned int i = 0; i<5;i++)
    //cout<<"determinante "<<i<<" ... "<<det[i]<<endl;


    if(det[0]*det[1]< 0 || det[0]*det[2]< 0 || det[0]*det[3]< 0 || det[0]*det[4]< 0)
    {
        ret =  0;
    }

    return ret;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> sobol_sequence_in_teth(const vector<double> & sobol_seq , const unsigned int & n_sobol, const vector<double> & tet)
{
    unsigned int dim = 3;

    vector<bool> check(n_sobol);
    unsigned int h=0;

    vector<double> sobol_seq_resized;


    for(unsigned int i=0; i<n_sobol; i++)
    {
        //cout<<"Controllo se il punto "<<sobol_seq[h]<<" "<< sobol_seq[h+1]<<" "<< sobol_seq[h+2]<<" e' dentro al Tetraedro..."<<endl;

        check[i] = point_is_in_teth(tet, sobol_seq[h], sobol_seq[h+1],sobol_seq[h+2]);

        if(check[i]==1)
        {
            //cout<<"IL PUNTO E' DENTRO AL TET..."<<endl;
            sobol_seq_resized.push_back(sobol_seq[h]);
            sobol_seq_resized.push_back(sobol_seq[h+1]);
            sobol_seq_resized.push_back(sobol_seq[h+2]);
        }
        h+=3;
    }

    return sobol_seq_resized;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
unsigned int num_points_are_in_teth2(double tet[12] , const string & filename, const unsigned int & n_sobol)
{
    unsigned int dim = 3;
    double points[n_sobol*dim];

    unsigned int how_many=0;

    // leggere da file

    ifstream in_file;

    in_file.open(filename);

    unsigned int k=0;

    if(in_file.is_open())
    {
        double x,y,z;

        while (in_file >> x >> y >> z)
        {
            points[k] = x;
            points[k+1]= y;
            points[k+2] = z;

            k+=3;
        }
    }

    vector<bool> check(n_sobol);
    unsigned int h=0;

    string filename_resized = "Sobol_sequence_in_teth.xyz";
    ofstream output;
  //
  //  Open the file.
  //
    output.open ( filename_resized.c_str ( ) );

    if ( !output )
    {
      cerr << "\n";
      cerr << "  Could not open the output file.\n";
      exit ( 1 );
    }


    for(unsigned int i=0; i<n_sobol; i++)
    {
        //cout<<"Controllo se il punto "<<points[h]<<" "<< points[h+1]<<" "<< points[h+2]<<" e' dentro al Tetraedro...";

        check[i] = point_is_in_teth2(tet, points[h], points[h+1],points[h+2]);

        if(check[i]==1)
        {
            //cout<<"IL PUNTO E' DENTRO AL TET...scrivo su file...";
            how_many++;
            //
            //  scrivi su file il punto.
            //
             output << points[h]<<" "<< points[h+1]<<" "<< points[h+2]<<"\n";
        }

        //cout<<endl;

        h+=3;
    }

    //
    //  Close the file.
    //
      output.close ( );

      //
      //cout<<"ho creato il file ... "<<filename_resized<<endl;

    // creare un file di output con i soli punti dentro il tetraedro
      return how_many;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
double determinant(int dim_matrix, double mat[10][10])
{
    double submat[10][10];
    double d=0;

    if (dim_matrix == 2)
        return ((mat[0][0] * mat[1][1]) - (mat[1][0] * mat[0][1]));
    else
    {
        for (int c = 0; c < dim_matrix; c++)
        {
            int subi = 0; //submatrix's i value
            for (int i = 1; i < dim_matrix; i++)
            {
                int subj = 0;
                for (int j = 0; j < dim_matrix; j++)
                {
                    if (j == c)
                        continue;
                    submat[subi][subj] = mat[i][j];
                    subj++;
                }
                subi++;

            }
            d = d + (pow(-1, c) * mat[0][c] * determinant(dim_matrix - 1, submat));
        }
    }
    return d;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> direct_sobol_sequence_on_tet (const unsigned int & n_sobol, const vector<double> & tet)
{
    vector<double> ret(3*n_sobol);

    //cout<<"############### DIRECT SOBOL ON TET ##############"<<endl;

# define DIM_MAX 3
    int dim_num = DIM_MAX;

    float r[DIM_MAX];

    int seed=0;
    int seed_in;
    int seed_out;

    vector<double> test;


    // SCRITTURA FILE
    string filename = "New_sobol.xyz";
    ofstream output;
    output.open ( filename.c_str ( ) );
    if ( !output.is_open() )
    {
      cerr << "\n";
      cerr << "  Could not open the output file.\n";
      exit ( 1 );
    }

    uint npunti=0;
    for ( unsigned int i = 0; i < (3*n_sobol); i+=3 )
    {
        //cout<<i<<endl;
        seed_in = seed;
        i4_sobol ( dim_num, &seed, r );
        seed_out = seed;

        double s = r[0];
        double t = r[1];
        double u = r[2];

        //cout<<"r..."<<r[0]<<"..."<<r[1]<<"..."<<r[2]<<endl;

        if(s+t>1.0)                    // cut'n fold the cube into a prism
        {
            s = 1.0 - s;
            t = 1.0 - t;
        }

        if(t+u>1.0)                    // cut'n fold the prism into a tetrahedron
        {
            double tmp = u;
            u = 1.0 - s - t;
            t = 1.0 - tmp;
        }

        else if(s+t+u>1.0)
        {
            double tmp = u;
            u = s + t + u - 1.0;
            s = 1 - t - tmp;
        }

        double a = 1-s-t-u;                    // a,s,t,u are the barycentric coordinates of the random point.

        ret[i] = tet[0]*a + tet[3]*s + tet[6]*t + tet[9]*u;
        ret[i+1] = tet[1]*a + tet[4]*s + tet[7]*t + tet[10]*u;
        ret[i+2] = tet[2]*a + tet[5]*s + tet[8]*t + tet[11]*u;

        //cout<<"ret..."<<ret[i]<<"..."<<ret[i+1]<<"..."<<ret[i+2]<<endl;

        npunti+= point_is_in_teth(tet, ret[i], ret[i+1],ret[i+2]);

        output << setprecision(8) <<ret[i]<<" "<<ret[i+1]<<" "<<ret[i+2]<< "\n";
    }

    output.close ( );

    //cout<<"<<npunt<<n_sobol<<:  "<<npunti<<"..."<<n_sobol<<endl;
    //if(npunti==n_sobol)
    //    cout<<"tutti i punti generati con il sobol diretto sul tet ricadono dentro il tet..."<<endl;

    return ret;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> direct_sobol_sequence_on_tet_TURK (const unsigned int & n_sobol, const vector<double> & tet)
{
    vector<double> ret(3*n_sobol);

    //cout<<"############### DIRECT SOBOL ON TET ##############"<<endl;

# define DIM_MAX 3
    int dim_num = DIM_MAX;

    float r[DIM_MAX];

    int seed=0;
    int seed_in;
    int seed_out;

    vector<double> test;


    // SCRITTURA FILE
    string filename = "New_sobol.xyz";
    ofstream output;
    output.open ( filename.c_str ( ) );
    if ( !output.is_open() )
    {
      cerr << "\n";
      cerr << "  Could not open the output file.\n";
      exit ( 1 );
    }

    uint npunti=0;
    for ( unsigned int i = 0; i < (3*n_sobol); i+=3 )
    {
        //cout<<i<<endl;
        seed_in = seed;
        i4_sobol ( dim_num, &seed, r );
        seed_out = seed;

        double s = r[0];
        double t = r[1];
        double u = r[2];

        t = sqrt(t);
        u = cbrt(u);

        double a = (1-t)*u;
        double b = (1-s)*t*u;
        double c = s*t*u;
        double d = 1-u;

        ret[i] = tet[0]*d + tet[3]*a + tet[6]*b + tet[9]*c;
        ret[i+1] = tet[1]*d + tet[4]*a + tet[7]*b + tet[10]*c;
        ret[i+2] = tet[2]*d + tet[5]*a + tet[8]*b + tet[11]*c;

        //cout<<"ret..."<<ret[i]<<"..."<<ret[i+1]<<"..."<<ret[i+2]<<endl;

        npunti+= point_is_in_teth(tet, ret[i], ret[i+1],ret[i+2]);

        output << setprecision(8) <<ret[i]<<" "<<ret[i+1]<<" "<<ret[i+2]<< "\n";
    }

    output.close ( );

    //cout<<"<<npunt<<n_sobol<<:  "<<npunti<<"..."<<n_sobol<<endl;
    //if(npunti==n_sobol)
    //    cout<<"tutti i punti generati con il sobol diretto sul tet ricadono dentro il tet..."<<endl;

    return ret;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> golden_ratio_sequence_3D(const uint & n, const vector<double> & tet)
{
    vector<double> ret(3*n);

    vector<double> x(n);
    vector<double> y(n);
    vector<double> z(n);

    double g = 1.22074408460575947536;
    double a1 = 1.0/g;
    double a2 = 1.0/(g*g);
    double a3 = 1.0/(g*g*g);

    //cout<<"a1 = "<<a1<<"... a2 = "<<a2<<"... a3 = "<<a3<<endl;

    for(uint i=0; i<n;i++)
    {
        x.at(i) = std::fmod((0.5+a1*i),1);
        //x[i] = (0.5+a1*i) %1;
        y.at(i) = std::fmod((0.5+a2*i),1);
        //y[i] = (0.5+a2*i) %1;
        z.at(i) = std::fmod((0.5+a3*i),1);
        //z[i] = (0.5+a3*i) %1;

        //cout<<"x[i] = "<<x.at(i)<<"... y[i] = "<<y.at(i)<<"... z[i] = "<<z.at(i)<<endl;
    }

    /*
    // SCRITTURA FILE
    string filename = "Golden_ratio_seq.xyz";
    ofstream output;
    output.open ( filename.c_str ( ) );

    if ( !output.is_open() )
    {
      cerr << "\n";
      cerr << "  Could not open the output file.\n";
      exit ( 1 );
    }*/

    uint npunti=0;
    uint k=0;
    for ( unsigned int i = 0; i < 3*n; i+=3 )
    {
        double s = x.at(k);
        double t = y.at(k);
        double u = z.at(k);

        if(s+t>1.0)                    // cut'n fold the cube into a prism
        {
            s = 1.0 - s;
            t = 1.0 - t;
        }

        if(t+u>1.0)                    // cut'n fold the prism into a tetrahedron
        {
            double tmp = u;
            u = 1.0 - s - t;
            t = 1.0 - tmp;
        }

        else if(s+t+u>1.0)
        {
            double tmp = u;
            u = s + t + u - 1.0;
            s = 1 - t - tmp;
        }

        double a = 1-s-t-u;                    // a,s,t,u are the barycentric coordinates of the random point.

        ret.at(i) = tet.at(0)*a + tet.at(3)*s + tet.at(6)*t + tet.at(9)*u;
        ret.at(i+1) = tet.at(1)*a + tet.at(4)*s + tet.at(7)*t + tet.at(10)*u;
        ret.at(i+2) = tet.at(2)*a + tet.at(5)*s + tet.at(8)*t + tet.at(11)*u;

        //cout<<"ret..."<<ret[i]<<"..."<<ret[i+1]<<"..."<<ret[i+2]<<endl;

        npunti+= point_is_in_teth(tet, ret.at(i), ret.at(i+1),ret.at(i+2));

        //output << setprecision(8) <<ret[i]<<" "<<ret[i+1]<<" "<<ret[i+2]<< "\n";

        k++;
    }

    //output.close ( );

    return ret;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> golden_ratio_sequence_3D_TURK(const uint & n, const vector<double> & tet)
{
    vector<double> ret(3*n);

    vector<double> x(n);
    vector<double> y(n);
    vector<double> z(n);

    double g = 1.22074408460575947536;
    double a1 = 1.0/g;
    double a2 = 1.0/(g*g);
    double a3 = 1.0/(g*g*g);

    //cout<<"a1 = "<<a1<<"... a2 = "<<a2<<"... a3 = "<<a3<<endl;

    for(uint i=0; i<n;i++)
    {
        x.at(i) = std::fmod((0.5+a1*i),1);
        //x[i] = (0.5+a1*i) %1;
        y.at(i) = std::fmod((0.5+a2*i),1);
        //y[i] = (0.5+a2*i) %1;
        z.at(i) = std::fmod((0.5+a3*i),1);
        //z[i] = (0.5+a3*i) %1;

        //cout<<"x[i] = "<<x.at(i)<<"... y[i] = "<<y.at(i)<<"... z[i] = "<<z.at(i)<<endl;
    }


    // SCRITTURA FILE
    string filename = "Golden_ratio_seq.xyz";
    ofstream output;
    output.open ( filename.c_str ( ) );

    if ( !output.is_open() )
    {
      cerr << "\n";
      cerr << "  Could not open the output file.\n";
      exit ( 1 );
    }

    uint npunti=0;
    uint k=0;
    for ( unsigned int i = 0; i < 3*n; i+=3 )
    {
        double s = x[k];
        double t = y[k];
        double u = z[k];

        t = sqrt(t);
        u = cbrt(u);

        double a = (1-t)*u;
        double b = (1-s)*t*u;
        double c = s*t*u;
        double d = 1-u;

        ret.at(i)= tet[0]*d + tet[3]*a + tet[6]*b + tet[9]*c;
        ret.at(i+1) = tet[1]*d + tet[4]*a + tet[7]*b + tet[10]*c;
        ret.at(i+2)  = tet[2]*d + tet[5]*a + tet[8]*b + tet[11]*c;

        //cout<<"ret..."<<ret[i]<<"..."<<ret[i+1]<<"..."<<ret[i+2]<<endl;

        npunti+= point_is_in_teth(tet, ret.at(i), ret.at(i+1),ret.at(i+2));

        output << setprecision(8) <<ret[i]<<" "<<ret[i+1]<<" "<<ret[i+2]<< "\n";

        k++;
    }

    output.close ( );

    return ret;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> discrepancy_on_cube_sobol(const uint & n_sobol)
{
    vector<double> discrepancy;

    vector<double> volume_of_sub_cube(n_sobol);

    vector<uint> how_many_points(n_sobol);

    for(uint i=0;i<n_sobol;i++)
        how_many_points[i]=0;

    double vol_of_unit_cube = 1;

//cout<<"############### DIRECT SOBOL ON TET ##############"<<endl;
    vector<double> sequence(3*n_sobol);

# define DIM_MAX 3
    int dim_num = DIM_MAX;

    float r[DIM_MAX];

    int seed=0;
    int seed_in;
    int seed_out;

    for ( unsigned int i = 0; i < (3*n_sobol); i+=3 )
    {
        seed_in = seed;
        i4_sobol ( dim_num, &seed, r );
        seed_out = seed;

        sequence[i] = r[0];
        sequence[i+1] = r[1];
        sequence[i+2] = r[2];
    }

    uint k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=0 & sequence[j] <= l1 &
                sequence[j+1] >=0 & sequence[j+1] <= l2 &
                sequence[j+2] >=0 & sequence[j+2] <= l3)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points[k] += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cube[k]=l1*l2*l3;

        k++;
    }

    // Discrepanza come sup: per ogni punto della sequenza che crea un subtet prendo il sup di:
    // (|how_many_points[k] - num_sobol * volume_of_sub_tet|):
    for(uint i = 0; i< how_many_points.size(); i++)
    {
        if(volume_of_sub_cube[i]!=0) //cubi degeneri
        {
            discrepancy.push_back(abs(how_many_points[i] - n_sobol * (volume_of_sub_cube[i]/vol_of_unit_cube)));
            //cout<<"discrepanza_sobol sul cubo = "<<discrepancy[i]<<
            //      "...how_many_points[i] ="<<how_many_points[i]<<
            //      "...volume_of_sub_tet[i]="<<volume_of_sub_cube[i]<<endl;
        }
    }
/*
    uint kk=0;
    for(uint i = 0; i< n_sobol; i++)
    {
        if(volume_of_sub_cube[i]>0)
        {
            cout<<"Discrep_sobol_CUBE = "<<discrepancy[kk]<<
                  " ... how_many_points[i] ="<<how_many_points[i]<<
                  " ... PREVISTI: "<<n_sobol * (volume_of_sub_cube[i]/vol_of_unit_cube)<<
                  " ... n_sobol = "<<n_sobol<<
                  " ... volume_of_sub_cube[i]="<<volume_of_sub_cube[i]<<
                  " ... vol_of_unit_cube= "<<vol_of_unit_cube<<endl;
            kk++;
        }
    }*/

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> dispersion_on_cube_sobol(const uint & n_sobol)
{
    vector<double> dispersion;

    vector<vector<double>> distances(n_sobol);

//cout<<"############### DIRECT SOBOL ON TET ##############"<<endl;
    vector<double> sequence(3*n_sobol);

# define DIM_MAX 3
    int dim_num = DIM_MAX;

    float r[DIM_MAX];

    int seed=0;
    int seed_in;
    int seed_out;

    for ( unsigned int i = 0; i < (3*n_sobol); i+=3 )
    {
        seed_in = seed;
        i4_sobol ( dim_num, &seed, r );
        seed_out = seed;

        sequence[i] = r[0];
        sequence[i+1] = r[1];
        sequence[i+2] = r[2];
    }

    uint k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if(i!=j)
            {
                distances.at(k).push_back(sqrt(pow(sequence.at(i)-sequence.at(j),2) +
                                               pow(sequence.at(i+1)-sequence.at(j+1),2) +
                                               pow(sequence.at(i+2)-sequence.at(j+2),2) ));
            }
        }
        k++;
    }

    // Dispersione:
    double minimum_distance=0;
    for(uint i = 0; i< n_sobol; i++)
    {
        minimum_distance = *min_element(distances.at(i).begin(),distances.at(i).end());
        dispersion.push_back(minimum_distance);
    }


    //for(uint i = 0; i< dispersion.size(); i++)
        //cout<<"dispersion..."<<dispersion[i]<<endl;


    return dispersion;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<vector<double>> discrepancies_on_cube_sobol(const uint & n_sobol)
{
    cout<<"SOBOL"<<endl;
    vector<vector<double>> discrepancies(8);

    //vector<vector<double>> volume_of_sub_cubes(n_sobol);
    vector<vector<double>> volume_of_sub_cubes(8, vector<double>(n_sobol));

    vector<vector<double>> how_many_points(8, vector<double>(n_sobol));

    for(uint j=0;j<8;j++)
        for(uint i=0;i<n_sobol;i++)
            how_many_points.at(j).at(i)=0;

    double vol_of_unit_cube = 1;

//cout<<"############### DIRECT SOBOL ON TET ##############"<<endl;
    vector<double> sequence(3*n_sobol);

# define DIM_MAX 3
    int dim_num = DIM_MAX;

    float r[DIM_MAX];

    int seed=0;
    int seed_in;
    int seed_out;

    for ( unsigned int i = 0; i < (3*n_sobol); i+=3 )
    {
        seed_in = seed;
        i4_sobol ( dim_num, &seed, r );
        seed_out = seed;

        sequence[i] = r[0];
        sequence[i+1] = r[1];
        sequence[i+2] = r[2];
    }


    // VERTICE 0,0,0
    uint k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=0 & sequence[j] <= l1 &
                sequence[j+1] >=0 & sequence[j+1] <= l2 &
                sequence[j+2] >=0 & sequence[j+2] <= l3)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(0).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points.at(0)[k]<<endl;

        volume_of_sub_cubes.at(0).at(k) = l1*l2*l3;
        k++;
    }

    // VERTICE 1,0,0
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=l1 & sequence[j] <= 1 &
                sequence[j+1] >=0 & sequence[j+1] <= l2 &
                sequence[j+2] >=0 & sequence[j+2] <= l3)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(1).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(1).at(k) = (1-l1)*l2*l3;
        k++;
    }

    // VERTICE 0,1,0
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=0 & sequence[j] <= l1 &
                sequence[j+1] >=l2 & sequence[j+1] <= 1 &
                sequence[j+2] >=0 & sequence[j+2] <= l3)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(2).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(2).at(k) = l1*(1-l2)*l3;
        k++;
    }

    // VERTICE 0,0,1
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=0 & sequence[j] <= l1 &
                sequence[j+1] >=0 & sequence[j+1] <= l2 &
                sequence[j+2] >=l3 & sequence[j+2] <= 1)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(3).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(3).at(k) = l1*l2*(1-l3);
        k++;
    }

    // VERTICE 1,1,0
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=l1 & sequence[j] <= 1 &
                sequence[j+1] >=l2 & sequence[j+1] <= 1 &
                sequence[j+2] >=0 & sequence[j+2] <= l3)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(4).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(4).at(k) = (1-l1)*(1-l2)*l3;
        k++;
    }

    // VERTICE 1,0,1
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=l1 & sequence[j] <= 1 &
                sequence[j+1] >=0 & sequence[j+1] <= l2 &
                sequence[j+2] >=l3 & sequence[j+2] <= 1)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(5).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(5).at(k) = (1-l1)*l2*(1-l3);
        k++;
    }

    // VERTICE 0,1,1
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=0 & sequence[j] <= l1 &
                sequence[j+1] >=l2 & sequence[j+1] <= 1 &
                sequence[j+2] >=l3 & sequence[j+2] <= 1)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(6).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(6).at(k) = l1*(1-l2)*(1-l3);
        k++;
    }

    // VERTICE 1,1,1
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=l1 & sequence[j] <= 1 &
                sequence[j+1] >=l2 & sequence[j+1] <= 1 &
                sequence[j+2] >=l3 & sequence[j+2] <= 1)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(7).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(7).at(k) = (1-l1)*(1-l2)*(1-l3);
        k++;
    }

    // Discrepanza come sup: per ogni punto della sequenza che crea un subtet prendo il sup di:
    // (|how_many_points[k] - num_sobol * volume_of_sub_tet|):
    for(uint j=0;j<8;j++)
    {
        for(uint i = 0; i< how_many_points.at(j).size(); i++)
        {
            if(volume_of_sub_cubes.at(j)[i]!=0) //cubi degeneri
            {
                discrepancies.at(j).push_back(abs(how_many_points.at(j).at(i) - n_sobol * (volume_of_sub_cubes.at(j).at(i)/vol_of_unit_cube)));
                //cout<<"discrepanza_sobol sul cubo = "<<discrepancy[i]<<
                //      "...how_many_points[i] ="<<how_many_points[i]<<
                //      "...volume_of_sub_tet[i]="<<volume_of_sub_cube[i]<<endl;
            }
        }

    }

 /*   for(uint j=0;j<8;j++)
    {

        cout<<" vertex = "<<j<<" #####################################################"<<endl;
        uint kk=0;
        for(uint i = 0; i< n_sobol; i++)
        {
            if(volume_of_sub_cubes.at(j).at(i)>0)
            {
                cout<<"Discrep_sobol_CUBE = "<<discrepancies.at(j)[kk]<<
                      " ... how_many_points[i] ="<<how_many_points.at(j)[i]<<
                      " ... PREVISTI: "<<n_sobol * (volume_of_sub_cubes.at(j)[i]/vol_of_unit_cube)<<
                      " ... n_sobol = "<<n_sobol<<
                      " ... volume_of_sub_cube[i]="<<volume_of_sub_cubes.at(j)[i]<<
                      " ... vol_of_unit_cube= "<<vol_of_unit_cube<<endl;
                kk++;
            }
        }
    }*/


    return discrepancies;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> discrepancy_on_cube_GR(const uint & n_GR)
{
    vector<double> discrepancy;

    vector<double> volume_of_sub_cube(n_GR);

    vector<uint> how_many_points(n_GR);

    for(uint i=0;i<n_GR;i++)
        how_many_points[i]=0;

    double vol_of_unit_cube = 1;

    vector<double> sequence(3*n_GR);

    double g = 1.22074408460575947536;
    double a1 = 1.0/g;
    double a2 = 1.0/(g*g);
    double a3 = 1.0/(g*g*g);

    for(uint i=0; i<(3*n_GR);i+=3)
    {
        sequence[i] = std::fmod((0.5+a1*i),1);
        sequence[i+1] = std::fmod((0.5+a2*i),1);
        sequence[i+2] = std::fmod((0.5+a3*i),1);
        //cout<<"sequence GR on cube "<<sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<endl;
    }

    uint k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=0 & sequence[j] <= l1 &
                sequence[j+1] >=0 & sequence[j+1] <= l2 &
                sequence[j+2] >=0 & sequence[j+2] <= l3)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points[k] += 1;
            }
        }

        volume_of_sub_cube[k]=l1*l2*l3;

        //cout<<"Quanti punti stanno nel subcube "<<k<<"..."<<how_many_points[k]<<", me ne aspettavo "<<n_GR*volume_of_sub_cube[k]<<endl;

        k++;
    }

    // Discrepanza come sup: per ogni punto della sequenza che crea un subtet prendo il sup di:
    // (|how_many_points[k] - num_sobol * volume_of_sub_cube|):
    for(uint i = 0; i< how_many_points.size(); i++)
    {
        if(volume_of_sub_cube[i]!=0) //cubi degeneri
        {
            discrepancy.push_back( abs(how_many_points[i] - n_GR * (volume_of_sub_cube[i]/vol_of_unit_cube)));
            //cout<<"discrepanza_sobol sul cubo = "<<discrepancy[i]<<
            //      "...how_many_points[i] ="<<how_many_points[i]<<
            //      "...volume_of_sub_tet[i]="<<volume_of_sub_cube[i]<<endl;
        }
    }
/*
    uint kk=0;
    for(uint i = 0; i< n_GR; i++)
    {
        if(volume_of_sub_cube[i]>0)
        {
            cout<<"Discrep_GR_CUBE = "<<discrepancy[kk]<<
                  " ... how_many_points[i] ="<<how_many_points[i]<<
                  " ... PREVISTI: "<<n_GR * (volume_of_sub_cube[i]/vol_of_unit_cube)<<
                  " ... n_GR = "<<n_GR<<
                  " ... volume_of_sub_cube[i]="<<volume_of_sub_cube[i]<<
                  " ... vol_of_unit_cube= "<<vol_of_unit_cube<<endl;
            kk++;
        }
    }*/

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> dispersion_on_cube_GR(const uint & n_GR)
{
    vector<double> dispersion;

    vector<vector<double>> distances(n_GR);


    vector<double> sequence(3*n_GR);

    double g = 1.22074408460575947536;
    double a1 = 1.0/g;
    double a2 = 1.0/(g*g);
    double a3 = 1.0/(g*g*g);

    for(uint i=0; i<(3*n_GR);i+=3)
    {
        sequence[i] = std::fmod((0.5+a1*i),1);
        sequence[i+1] = std::fmod((0.5+a2*i),1);
        sequence[i+2] = std::fmod((0.5+a3*i),1);
        //cout<<"sequence GR on cube "<<sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<endl;
    }

    uint k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if(i!=j)
            {
                distances.at(k).push_back(sqrt(pow(sequence.at(i)-sequence.at(j),2) +
                                               pow(sequence.at(i+1)-sequence.at(j+1),2) +
                                               pow(sequence.at(i+2)-sequence.at(j+2),2) ));
            }
        }
        k++;
    }

    // Dispersione:
    double minimum_distance=0;
    for(uint i = 0; i< n_GR; i++)
    {
        minimum_distance = *min_element(distances.at(i).begin(),distances.at(i).end());
        dispersion.push_back(minimum_distance);
    }


    //for(uint i = 0; i< dispersion.size(); i++)
        //cout<<"dispersion..."<<dispersion[i]<<endl;


    return dispersion;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<vector<double>> discrepancies_on_cube_GR(const uint & n_GR)
{
    vector<vector<double>> discrepancies(8);

    //vector<vector<double>> volume_of_sub_cubes(n_sobol);
    vector<vector<double>> volume_of_sub_cubes(8, vector<double>(n_GR));

    vector<vector<double>> how_many_points(8, vector<double>(n_GR));

    for(uint j=0;j<8;j++)
        for(uint i=0;i<n_GR;i++)
            how_many_points.at(j).at(i)=0;

    double vol_of_unit_cube = 1;

    vector<double> sequence(3*n_GR);

    double g = 1.22074408460575947536;
    double a1 = 1.0/g;
    double a2 = 1.0/(g*g);
    double a3 = 1.0/(g*g*g);

    for(uint i=0; i<(3*n_GR);i+=3)
    {
        sequence[i] = std::fmod((0.5+a1*i),1);
        sequence[i+1] = std::fmod((0.5+a2*i),1);
        sequence[i+2] = std::fmod((0.5+a3*i),1);
        //cout<<"sequence GR on cube "<<sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<endl;
    }


    // VERTICE 0,0,0
    uint k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=0 & sequence[j] <= l1 &
                sequence[j+1] >=0 & sequence[j+1] <= l2 &
                sequence[j+2] >=0 & sequence[j+2] <= l3)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(0).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points.at(0)[k]<<endl;

        volume_of_sub_cubes.at(0).at(k) = l1*l2*l3;
        k++;
    }

    // VERTICE 1,0,0
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=l1 & sequence[j] <= 1 &
                sequence[j+1] >=0 & sequence[j+1] <= l2 &
                sequence[j+2] >=0 & sequence[j+2] <= l3)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(1).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(1).at(k) = (1-l1)*l2*l3;
        k++;
    }

    // VERTICE 0,1,0
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=0 & sequence[j] <= l1 &
                sequence[j+1] >=l2 & sequence[j+1] <= 1 &
                sequence[j+2] >=0 & sequence[j+2] <= l3)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(2).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(2).at(k) = l1*(1-l2)*l3;
        k++;
    }

    // VERTICE 0,0,1
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=0 & sequence[j] <= l1 &
                sequence[j+1] >=0 & sequence[j+1] <= l2 &
                sequence[j+2] >=l3 & sequence[j+2] <= 1)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(3).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(3).at(k) = l1*l2*(1-l3);
        k++;
    }

    // VERTICE 1,1,0
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=l1 & sequence[j] <= 1 &
                sequence[j+1] >=l2 & sequence[j+1] <= 1 &
                sequence[j+2] >=0 & sequence[j+2] <= l3)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(4).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(4).at(k) = (1-l1)*(1-l2)*l3;
        k++;
    }

    // VERTICE 1,0,1
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=l1 & sequence[j] <= 1 &
                sequence[j+1] >=0 & sequence[j+1] <= l2 &
                sequence[j+2] >=l3 & sequence[j+2] <= 1)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(5).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(5).at(k) = (1-l1)*l2*(1-l3);
        k++;
    }

    // VERTICE 0,1,1
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=0 & sequence[j] <= l1 &
                sequence[j+1] >=l2 & sequence[j+1] <= 1 &
                sequence[j+2] >=l3 & sequence[j+2] <= 1)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(6).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(6).at(k) = l1*(1-l2)*(1-l3);
        k++;
    }

    // VERTICE 1,1,1
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=l1 & sequence[j] <= 1 &
                sequence[j+1] >=l2 & sequence[j+1] <= 1 &
                sequence[j+2] >=l3 & sequence[j+2] <= 1)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(7).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(7).at(k) = (1-l1)*(1-l2)*(1-l3);
        k++;
    }

    // Discrepanza come sup: per ogni punto della sequenza che crea un subtet prendo il sup di:
    // (|how_many_points[k] - num_sobol * volume_of_sub_tet|):
    for(uint j=0;j<8;j++)
    {
        for(uint i = 0; i< how_many_points.at(j).size(); i++)
        {
            if(volume_of_sub_cubes.at(j)[i]!=0) //cubi degeneri
            {
                discrepancies.at(j).push_back(abs(how_many_points.at(j).at(i) - n_GR * (volume_of_sub_cubes.at(j).at(i)/vol_of_unit_cube)));
                //cout<<"discrepanza_sobol sul cubo = "<<discrepancy[i]<<
                //      "...how_many_points[i] ="<<how_many_points[i]<<
                //      "...volume_of_sub_tet[i]="<<volume_of_sub_cube[i]<<endl;
            }
        }

    }

 /*   for(uint j=0;j<8;j++)
    {

        cout<<" vertex = "<<j<<" #####################################################"<<endl;
        uint kk=0;
        for(uint i = 0; i< n_GR; i++)
        {
            if(volume_of_sub_cubes.at(j).at(i)>0)
            {
                cout<<"Discrep_sobol_CUBE = "<<discrepancies.at(j)[kk]<<
                      " ... how_many_points[i] ="<<how_many_points.at(j)[i]<<
                      " ... PREVISTI: "<<n_GR * (volume_of_sub_cubes.at(j)[i]/vol_of_unit_cube)<<
                      " ... n_GR = "<<n_GR<<
                      " ... volume_of_sub_cube[i]="<<volume_of_sub_cubes.at(j)[i]<<
                      " ... vol_of_unit_cube= "<<vol_of_unit_cube<<endl;
                kk++;
            }
        }
    }*/


    return discrepancies;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> discrepancy_on_cube_random(const uint & n)
{
    vector<double> discrepancy;

    vector<double> volume_of_sub_cube(n);

    vector<uint> how_many_points(n);

    for(uint i=0;i<n;i++)
        how_many_points[i]=0;

    double vol_of_unit_cube = 1;

//cout<<"############### RANDOM on cube ##############"<<endl;
    vector<double> sequence(3*n);

    for ( unsigned int i = 0; i < (3*n); i+=3 )
    {
        double s = double_rand(0,1);
        double t = double_rand(0,1);
        double u = double_rand(0,1);

        sequence[i] = s;
        sequence[i+1] = t;
        sequence[i+2] = u;
    }

    uint k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=0 & sequence[j] <= l1 &
                sequence[j+1] >=0 & sequence[j+1] <= l2 &
                sequence[j+2] >=0 & sequence[j+2] <= l3)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points[k] += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cube[k]=l1*l2*l3;

        k++;
    }

    // Discrepanza come sup: per ogni punto della sequenza che crea un subtet prendo il sup di:
    // (|how_many_points[k] - num_sobol * volume_of_sub_tet|):
    for(uint i = 0; i< how_many_points.size(); i++)
    {
        if(volume_of_sub_cube[i]!=0) //cubi degeneri
        {
            discrepancy.push_back(abs(how_many_points[i] - n * (volume_of_sub_cube[i]/vol_of_unit_cube)));
            //cout<<"discrepanza_sobol sul cubo = "<<discrepancy[i]<<
            //      "...how_many_points[i] ="<<how_many_points[i]<<
            //      "...volume_of_sub_tet[i]="<<volume_of_sub_cube[i]<<endl;
        }
    }

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> dispersion_on_cube_random(const uint & n)
{
    vector<double> dispersion;

    vector<vector<double>> distances(n);

    //cout<<"############### RANDOM on cube ##############"<<endl;
        vector<double> sequence(3*n);

        for ( unsigned int i = 0; i < (3*n); i+=3 )
        {
            double s = double_rand(0,1);
            double t = double_rand(0,1);
            double u = double_rand(0,1);

            sequence[i] = s;
            sequence[i+1] = t;
            sequence[i+2] = u;
        }

    uint k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if(i!=j)
            {
                distances.at(k).push_back(sqrt(pow(sequence.at(i)-sequence.at(j),2) +
                                               pow(sequence.at(i+1)-sequence.at(j+1),2) +
                                               pow(sequence.at(i+2)-sequence.at(j+2),2) ));
            }
        }
        k++;
    }

    // Dispersione:
    double minimum_distance=0;
    for(uint i = 0; i< n; i++)
    {
        minimum_distance = *min_element(distances.at(i).begin(),distances.at(i).end());
        dispersion.push_back(minimum_distance);
    }


    //for(uint i = 0; i< dispersion.size(); i++)
        //cout<<"dispersion..."<<dispersion[i]<<endl;


    return dispersion;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<vector<double>> discrepancies_on_cube_random(const uint & n)
{
    vector<vector<double>> discrepancies(8);

    //vector<vector<double>> volume_of_sub_cubes(n);
    vector<vector<double>> volume_of_sub_cubes(8, vector<double>(n));

    vector<vector<double>> how_many_points(8, vector<double>(n));

    for(uint j=0;j<8;j++)
        for(uint i=0;i<n;i++)
            how_many_points.at(j).at(i)=0;

    double vol_of_unit_cube = 1;

    //cout<<"############### RANDOM on cube ##############"<<endl;
        vector<double> sequence(3*n);

        for ( unsigned int i = 0; i < (3*n); i+=3 )
        {
            double s = double_rand(0,1);
            double t = double_rand(0,1);
            double u = double_rand(0,1);

            sequence[i] = s;
            sequence[i+1] = t;
            sequence[i+2] = u;
        }


    // VERTICE 0,0,0
    uint k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=0 & sequence[j] <= l1 &
                sequence[j+1] >=0 & sequence[j+1] <= l2 &
                sequence[j+2] >=0 & sequence[j+2] <= l3)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(0).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points.at(0)[k]<<endl;

        volume_of_sub_cubes.at(0).at(k) = l1*l2*l3;
        k++;
    }

    // VERTICE 1,0,0
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=l1 & sequence[j] <= 1 &
                sequence[j+1] >=0 & sequence[j+1] <= l2 &
                sequence[j+2] >=0 & sequence[j+2] <= l3)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(1).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(1).at(k) = (1-l1)*l2*l3;
        k++;
    }

    // VERTICE 0,1,0
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=0 & sequence[j] <= l1 &
                sequence[j+1] >=l2 & sequence[j+1] <= 1 &
                sequence[j+2] >=0 & sequence[j+2] <= l3)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(2).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(2).at(k) = l1*(1-l2)*l3;
        k++;
    }

    // VERTICE 0,0,1
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=0 & sequence[j] <= l1 &
                sequence[j+1] >=0 & sequence[j+1] <= l2 &
                sequence[j+2] >=l3 & sequence[j+2] <= 1)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(3).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(3).at(k) = l1*l2*(1-l3);
        k++;
    }

    // VERTICE 1,1,0
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=l1 & sequence[j] <= 1 &
                sequence[j+1] >=l2 & sequence[j+1] <= 1 &
                sequence[j+2] >=0 & sequence[j+2] <= l3)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(4).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(4).at(k) = (1-l1)*(1-l2)*l3;
        k++;
    }

    // VERTICE 1,0,1
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=l1 & sequence[j] <= 1 &
                sequence[j+1] >=0 & sequence[j+1] <= l2 &
                sequence[j+2] >=l3 & sequence[j+2] <= 1)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(5).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(5).at(k) = (1-l1)*l2*(1-l3);
        k++;
    }

    // VERTICE 0,1,1
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=0 & sequence[j] <= l1 &
                sequence[j+1] >=l2 & sequence[j+1] <= 1 &
                sequence[j+2] >=l3 & sequence[j+2] <= 1)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(6).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(6).at(k) = l1*(1-l2)*(1-l3);
        k++;
    }

    // VERTICE 1,1,1
    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        // Costruzione del sotto rettangolo
        double l1 = sequence[i];
        double l2 = sequence[i+1];
        double l3 = sequence[i+2];

        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if( sequence[j] >=l1 & sequence[j] <= 1 &
                sequence[j+1] >=l2 & sequence[j+1] <= 1 &
                sequence[j+2] >=l3 & sequence[j+2] <= 1)
            {
                //cout<<"il punto ( "<<sequence[j]<<" , "<<sequence[j+1]<<" , "<<sequence[j+2]<<") è dentro al sotto cubo con lati [ "
                //    <<l1<<" , "<<l2<<" , "<<l3<<" ]"<<endl;
                how_many_points.at(7).at(k) += 1;
            }
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;

        volume_of_sub_cubes.at(7).at(k) = (1-l1)*(1-l2)*(1-l3);
        k++;
    }


    // Discrepanza come sup: per ogni punto della sequenza che crea un subtet prendo il sup di:
    // (|how_many_points[k] - num_sobol * volume_of_sub_tet|):
    for(uint j=0;j<8;j++)
    {
        for(uint i = 0; i< how_many_points.at(j).size(); i++)
        {
            if(volume_of_sub_cubes.at(j)[i]!=0) //cubi degeneri
            {
                discrepancies.at(j).push_back(abs(how_many_points.at(j).at(i) - n * (volume_of_sub_cubes.at(j).at(i)/vol_of_unit_cube)));
                //cout<<"discrepanza_sobol sul cubo = "<<discrepancy[i]<<
                //      "...how_many_points[i] ="<<how_many_points[i]<<
                //      "...volume_of_sub_tet[i]="<<volume_of_sub_cube[i]<<endl;
            }
        }

    }

    for(uint j=0;j<8;j++)
    {

        cout<<" vertex = "<<j<<" #####################################################"<<endl;
        uint kk=0;
        for(uint i = 0; i< n; i++)
        {
            if(volume_of_sub_cubes.at(j).at(i)>0)
            {
                cout<<"Discrep_sobol_CUBE = "<<discrepancies.at(j)[kk]<<
                      " ... how_many_points[i] ="<<how_many_points.at(j)[i]<<
                      " ... PREVISTI: "<<n * (volume_of_sub_cubes.at(j)[i]/vol_of_unit_cube)<<
                      " ... n = "<<n<<
                      " ... volume_of_sub_cube[i]="<<volume_of_sub_cubes.at(j)[i]<<
                      " ... vol_of_unit_cube= "<<vol_of_unit_cube<<endl;
                kk++;
            }
        }
    }


    return discrepancies;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> discrepancy_on_tet_sobol(const vector<double> & tet, const uint & n_sobol, const uint & index_fixed_vertex)
{
    vector<double> discrepancy;

    vector<double> subtet_bar(16);

    vector<double> volume_of_sub_tet(n_sobol);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    vector<uint> how_many_points(n_sobol);

    for(uint i=0;i<n_sobol;i++)
        how_many_points[i]=0;

    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

//cout<<"############### DIRECT SOBOL ON TET ##############"<<endl;
    vector<double> sequence(3*n_sobol);

# define DIM_MAX 3
    int dim_num = DIM_MAX;

    float r[DIM_MAX];

    int seed=0;
    int seed_in;
    int seed_out;

    vector<double> test;

    string filename = "prova_sobol_discrepancy.xyz";
    ofstream fileoutput;
    fileoutput.open ( filename.c_str ( ) );

    //uint npunti=0;
    for ( unsigned int i = 0; i < (3*n_sobol); i+=3 )
    {
        seed_in = seed;
        i4_sobol ( dim_num, &seed, r );
        seed_out = seed;

        double s = r[0];
        double t = r[1];
        double u = r[2];
        //cout<<"---i = "<<i<<" ---r[0]..."<<r[0]<<"...r[1]: "<<r[1]<<"...r[2]..."<<r[2]<<endl;

        if(s+t>1.0)                    // cut'n fold the cube into a prism
        {
            s = 1.0 - s;
            t = 1.0 - t;
        }

        if(t+u>1.0)                    // cut'n fold the prism into a tetrahedron
        {
            double tmp = u;
            u = 1.0 - s - t;
            t = 1.0 - tmp;
        }

        else if(s+t+u>1.0)
        {
            double tmp = u;
            u = s + t + u - 1.0;
            s = 1 - t - tmp;
        }

        double a = 1-s-t-u;                    // a,s,t,u are the barycentric coordinates of the random point.

        coord_bar.push_back(a);
        coord_bar.push_back(s);
        coord_bar.push_back(t);
        coord_bar.push_back(u);

        sequence[i] = tet[0]*a + tet[3]*s + tet[6]*t + tet[9]*u;
        sequence[i+1] = tet[1]*a + tet[4]*s + tet[7]*t + tet[10]*u;
        sequence[i+2] = tet[2]*a + tet[5]*s + tet[8]*t + tet[11]*u;

        //npunti+= point_is_in_teth(tet, sequence[i], sequence[i+1],sequence[i+2]);

        fileoutput << setprecision(8) << sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<"\n";
    }

    fileoutput.close();

    uint k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    //for(uint i = 12; i< 13; i+=4)
    {
        //cout<<"punto della sequenza "<<i<<"..."<<coord_bar[i]<<","<<coord_bar[i+1]<<","<<coord_bar[i+2]<<","<<coord_bar[i+3]<<endl;
        vector<double> subtet_cart;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];
        // a,s,t,u are the barycentric coordinates of the random point.
        //cout<<"(a,s,t,u)...("<<a<<","<<s<<","<<t<<","<<u<<")"<<endl;

        //subtet_bar[4]= a;
        //subtet_bar[5]= s;
        //subtet_bar[6]= t;
        //subtet_bar[7]= u;
        //invece che su un vertice il punto della sequenza lo facciamo giacere sulla faccia

        if(index_fixed_vertex==0)
        {
            subtet_bar[0]= 1;               // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= a;
            subtet_bar[5]= 0;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-a;

            subtet_bar[8]= a;
            subtet_bar[9]= 1-a;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= a;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-a;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,1,0,0) in coordinate baricentriche
            subtet_bar[1]= 1;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= s;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-s;

            subtet_bar[8]= 1-s;
            subtet_bar[9]= s;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= s;
            subtet_bar[14]= 1-s;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,1,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 1;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= 0;
            subtet_bar[6]= t;
            subtet_bar[7]= 1-t;

            subtet_bar[8]= 1-t;
            subtet_bar[9]= 0;
            subtet_bar[10]= t;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= 1-t;
            subtet_bar[14]= t;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,0,1) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 1;

            subtet_bar[4]= 0;
            subtet_bar[5]= 1-u;
            subtet_bar[6]= 0;
            subtet_bar[7]= u;

            subtet_bar[8]= 1-u;
            subtet_bar[9]= 0;
            subtet_bar[10]= 0;
            subtet_bar[11]= u;

            subtet_bar[12]= 0;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-u;
            subtet_bar[15]= u;
        }

        vert0[0] = tet[0]*subtet_bar[0] + tet[3]*subtet_bar[1] + tet[6]*subtet_bar[2] + tet[9]*subtet_bar[3];
        vert0[1] = tet[1]*subtet_bar[0] + tet[4]*subtet_bar[1] + tet[7]*subtet_bar[2] + tet[10]*subtet_bar[3];
        vert0[2] = tet[2]*subtet_bar[0] + tet[5]*subtet_bar[1] + tet[8]*subtet_bar[2] + tet[11]*subtet_bar[3];

        vert1[0] = tet[0]*subtet_bar[4] + tet[3]*subtet_bar[5] + tet[6]*subtet_bar[6] + tet[9]*subtet_bar[7];
        vert1[1] = tet[1]*subtet_bar[4] + tet[4]*subtet_bar[5] + tet[7]*subtet_bar[6] + tet[10]*subtet_bar[7];
        vert1[2] = tet[2]*subtet_bar[4] + tet[5]*subtet_bar[5] + tet[8]*subtet_bar[6] + tet[11]*subtet_bar[7];

        vert2[0]=tet[0]*subtet_bar[8] + tet[3]*subtet_bar[9] + tet[6]*subtet_bar[10] + tet[9]*subtet_bar[11];
        vert2[1]=tet[1]*subtet_bar[8] + tet[4]*subtet_bar[9] + tet[7]*subtet_bar[10] + tet[10]*subtet_bar[11];
        vert2[2]=tet[2]*subtet_bar[8] + tet[5]*subtet_bar[9] + tet[8]*subtet_bar[10] + tet[11]*subtet_bar[11];

        vert3[0]=tet[0]*subtet_bar[12] + tet[3]*subtet_bar[13] + tet[6]*subtet_bar[14] + tet[9]*subtet_bar[15];
        vert3[1]=tet[1]*subtet_bar[12] + tet[4]*subtet_bar[13] + tet[7]*subtet_bar[14] + tet[10]*subtet_bar[15];
        vert3[2]=tet[2]*subtet_bar[12] + tet[5]*subtet_bar[13] + tet[8]*subtet_bar[14] + tet[11]*subtet_bar[15];

        subtet_cart.insert(subtet_cart.end(), vert0.begin(),vert0.end());
        subtet_cart.insert(subtet_cart.end(), vert1.begin(),vert1.end());
        subtet_cart.insert(subtet_cart.end(), vert2.begin(),vert2.end());
        subtet_cart.insert(subtet_cart.end(), vert3.begin(),vert3.end());

        // Calcolo il volume del subtet in coordinate cartesiane: subtet_cart:
        volume_of_sub_tet[k] = volume_of_tet(vert0,vert1,vert2,vert3);

        /*
        cout<<"...subtet..."<<subtet_cart.size()<<endl;
        for(uint j=0;j<subtet_cart.size();j++)
            cout<<subtet_cart[j]<<endl;
        cout<<"#############"<<endl;*/

        //ora devo verificare quanti (e quali?) punti in coordinate cart che sono in sequence stanno dentro al tet subtet_cart
        //cout<<"TET: "<<endl<<subtet_cart[0]<<","<<subtet_cart[1]<<","<<subtet_cart[2]<<","<<endl<<subtet_cart[3]<<","<<subtet_cart[4]<<","<<subtet_cart[5]<<","<<endl<<subtet_cart[6]<<","<<subtet_cart[7]<<","<<subtet_cart[8]<<","<<endl<<subtet_cart[9]<<","<<subtet_cart[10]<<","<<subtet_cart[11]<<endl;
        for(uint j=0 ; j<sequence.size() ; j+=3)
        {
            //cout<<point_is_in_teth(subtet_cart, sequence[j], sequence[j+1], sequence[j+2])<<endl;
            how_many_points[k] += point_is_in_teth(subtet_cart, sequence[j], sequence[j+1], sequence[j+2]);
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;
        k++;
    }

    // ora si dovrebbe calcolare la discrepanza come sup: per ogni punto della sequenza che crea un subtet prendo il sup di:
    // (how_many_points[k] - num_sobol * volume_of_sub_tet):
    for(uint i = 0; i< how_many_points.size(); i++)
    {
        if(volume_of_sub_tet[i]!=0) //cubi degeneri
        {
            discrepancy.push_back( abs(how_many_points[i] - n_sobol * (volume_of_sub_tet[i]/vol_of_tet)));   // il -1 serve per eliminare dal conteggio il vertice
            //cout<<"discrepanza_sobol = "<<discrepancy[i]<<"...how_many_points[i] ="<<how_many_points[i]<<"...volume_of_sub_tet[i]="<<volume_of_sub_tet[i]<<endl;
        }
    }

    /*
    uint kk=0;
    for(uint i = 0; i< n_sobol; i++)
    {
        if(volume_of_sub_tet[i]>0)
        {
            cout<<"Discrep_sobol = "<<discrepancy[kk]<<
                  " ...how_many_points[i] ="<<how_many_points[i]<<
                  " ... PREVISTI: "<<n_sobol * (volume_of_sub_tet[i]/vol_of_tet)<<
                  " ... n_sobol = "<<n_sobol<<
                  " ... volume_of_sub_tet[i]="<<volume_of_sub_tet[i]<<
                  " ... vol_of_tet= "<<vol_of_tet<<endl;
            kk++;
        }
    }*/

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> discrepancy_on_tet_sobol_with_TURK(const vector<double> & tet, const uint & n_sobol, const uint & index_fixed_vertex)
{
    vector<double> discrepancy;

    vector<double> subtet_bar(16);

    vector<double> volume_of_sub_tet(n_sobol);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    vector<uint> how_many_points(n_sobol);

    for(uint i=0;i<n_sobol;i++)
        how_many_points[i]=0;

    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

//cout<<"############### DIRECT SOBOL ON TET ##############"<<endl;
    vector<double> sequence(3*n_sobol);

# define DIM_MAX 3
    int dim_num = DIM_MAX;

    float r[DIM_MAX];

    int seed=0;
    int seed_in;
    int seed_out;

    vector<double> test;

    string filename = "prova_sobol_discrepancy_with_TURK.xyz";
    ofstream fileoutput;
    fileoutput.open ( filename.c_str ( ) );

    //uint npunti=0;
    for ( unsigned int i = 0; i < (3*n_sobol); i+=3 )
    {
        seed_in = seed;
        i4_sobol ( dim_num, &seed, r );
        seed_out = seed;

        double s = r[0];
        double t = r[1];
        double u = r[2];

        t = sqrt(t);
        u = cbrt(u);

        double a = (1-t)*u;
        double b = (1-s)*t*u;
        double c = s*t*u;
        double d = 1-u;

        sequence[i] = tet[0]*d + tet[3]*a + tet[6]*b + tet[9]*c;
        sequence[i+1] = tet[1]*d + tet[4]*a + tet[7]*b + tet[10]*c;
        sequence[i+2] = tet[2]*d + tet[5]*a + tet[8]*b + tet[11]*c;

        coord_bar.push_back(d);
        coord_bar.push_back(a);
        coord_bar.push_back(b);
        coord_bar.push_back(c);

        //npunti+= point_is_in_teth(tet, sequence[i], sequence[i+1],sequence[i+2]);

        fileoutput << setprecision(8) << sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<"\n";
    }

    fileoutput.close();

    uint k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    //for(uint i = 12; i< 13; i+=4)
    {
        //cout<<"punto della sequenza "<<i<<"..."<<coord_bar[i]<<","<<coord_bar[i+1]<<","<<coord_bar[i+2]<<","<<coord_bar[i+3]<<endl;
        vector<double> subtet_cart;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];
        // a,s,t,u are the barycentric coordinates of the random point.
        //cout<<"(a,s,t,u)...("<<a<<","<<s<<","<<t<<","<<u<<")"<<endl;

        //subtet_bar[4]= a;
        //subtet_bar[5]= s;
        //subtet_bar[6]= t;
        //subtet_bar[7]= u;
        //invece che su un vertice il punto della sequenza lo facciamo giacere sulla faccia

        if(index_fixed_vertex==0)
        {
            subtet_bar[0]= 1;               // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= a;
            subtet_bar[5]= 0;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-a;

            subtet_bar[8]= a;
            subtet_bar[9]= 1-a;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= a;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-a;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,1,0,0) in coordinate baricentriche
            subtet_bar[1]= 1;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= s;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-s;

            subtet_bar[8]= 1-s;
            subtet_bar[9]= s;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= s;
            subtet_bar[14]= 1-s;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,1,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 1;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= 0;
            subtet_bar[6]= t;
            subtet_bar[7]= 1-t;

            subtet_bar[8]= 1-t;
            subtet_bar[9]= 0;
            subtet_bar[10]= t;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= 1-t;
            subtet_bar[14]= t;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,0,1) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 1;

            subtet_bar[4]= 0;
            subtet_bar[5]= 1-u;
            subtet_bar[6]= 0;
            subtet_bar[7]= u;

            subtet_bar[8]= 1-u;
            subtet_bar[9]= 0;
            subtet_bar[10]= 0;
            subtet_bar[11]= u;

            subtet_bar[12]= 0;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-u;
            subtet_bar[15]= u;
        }

        vert0[0] = tet[0]*subtet_bar[0] + tet[3]*subtet_bar[1] + tet[6]*subtet_bar[2] + tet[9]*subtet_bar[3];
        vert0[1] = tet[1]*subtet_bar[0] + tet[4]*subtet_bar[1] + tet[7]*subtet_bar[2] + tet[10]*subtet_bar[3];
        vert0[2] = tet[2]*subtet_bar[0] + tet[5]*subtet_bar[1] + tet[8]*subtet_bar[2] + tet[11]*subtet_bar[3];

        vert1[0] = tet[0]*subtet_bar[4] + tet[3]*subtet_bar[5] + tet[6]*subtet_bar[6] + tet[9]*subtet_bar[7];
        vert1[1] = tet[1]*subtet_bar[4] + tet[4]*subtet_bar[5] + tet[7]*subtet_bar[6] + tet[10]*subtet_bar[7];
        vert1[2] = tet[2]*subtet_bar[4] + tet[5]*subtet_bar[5] + tet[8]*subtet_bar[6] + tet[11]*subtet_bar[7];

        vert2[0]=tet[0]*subtet_bar[8] + tet[3]*subtet_bar[9] + tet[6]*subtet_bar[10] + tet[9]*subtet_bar[11];
        vert2[1]=tet[1]*subtet_bar[8] + tet[4]*subtet_bar[9] + tet[7]*subtet_bar[10] + tet[10]*subtet_bar[11];
        vert2[2]=tet[2]*subtet_bar[8] + tet[5]*subtet_bar[9] + tet[8]*subtet_bar[10] + tet[11]*subtet_bar[11];

        vert3[0]=tet[0]*subtet_bar[12] + tet[3]*subtet_bar[13] + tet[6]*subtet_bar[14] + tet[9]*subtet_bar[15];
        vert3[1]=tet[1]*subtet_bar[12] + tet[4]*subtet_bar[13] + tet[7]*subtet_bar[14] + tet[10]*subtet_bar[15];
        vert3[2]=tet[2]*subtet_bar[12] + tet[5]*subtet_bar[13] + tet[8]*subtet_bar[14] + tet[11]*subtet_bar[15];

        subtet_cart.insert(subtet_cart.end(), vert0.begin(),vert0.end());
        subtet_cart.insert(subtet_cart.end(), vert1.begin(),vert1.end());
        subtet_cart.insert(subtet_cart.end(), vert2.begin(),vert2.end());
        subtet_cart.insert(subtet_cart.end(), vert3.begin(),vert3.end());

        // Calcolo il volume del subtet in coordinate cartesiane: subtet_cart:
        volume_of_sub_tet[k] = volume_of_tet(vert0,vert1,vert2,vert3);

        /*if(i==20)
        {
            cout<<"...subtet..."<<subtet_cart.size()<<endl;
            for(uint j=0;j<subtet_cart.size();j++)
                cout<<subtet_cart[j]<<endl;
            cout<<"#############"<<endl;
        }*/

        //ora devo verificare quanti (e quali?) punti in coordinate cart che sono in sequence stanno dentro al tet subtet_cart
        //cout<<"TET: "<<endl<<subtet_cart[0]<<","<<subtet_cart[1]<<","<<subtet_cart[2]<<","<<endl<<subtet_cart[3]<<","<<subtet_cart[4]<<","<<subtet_cart[5]<<","<<endl<<subtet_cart[6]<<","<<subtet_cart[7]<<","<<subtet_cart[8]<<","<<endl<<subtet_cart[9]<<","<<subtet_cart[10]<<","<<subtet_cart[11]<<endl;
        for(uint j=0 ; j<sequence.size() ; j+=3)
        {
            //cout<<point_is_in_teth(subtet_cart, sequence[j], sequence[j+1], sequence[j+2])<<endl;
            how_many_points[k] += point_is_in_teth(subtet_cart, sequence[j], sequence[j+1], sequence[j+2]);
        }
        k++;
    }

    // ora si dovrebbe calcolare la discrepanza come sup: per ogni punto della sequenza che crea un subtet prendo il sup di:
    // (how_many_points[k] - num_sobol * volume_of_sub_tet):
    for(uint i = 0; i< how_many_points.size(); i++)
    {
        if(volume_of_sub_tet[i]!=0) //cubi non degeneri
        {
            discrepancy.push_back( abs(how_many_points[i] - n_sobol * (volume_of_sub_tet[i]/vol_of_tet)));   // il -1 serve per eliminare dal conteggio il vertice
        }
    }
/*
    uint kk=0;
    for(uint i = 0; i< n_sobol; i++)
    {
        if(volume_of_sub_tet[i]>0)
        {
            cout<<"discrepanza_sobol = "<<discrepancy[kk]<<
                  " ... how_many_points[i] ="<<how_many_points[i]<<
                  " ... PREVISTI: "<<n_sobol * (volume_of_sub_tet[i]/vol_of_tet)<<
                  " ... n_sobol = "<<n_sobol<<
                  " ... volume_of_sub_tet[i]="<<volume_of_sub_tet[i]<<
                  " ... vol_of_tet= "<<vol_of_tet<<endl;
            kk++;
        }
    }*/

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> dispersion_on_tet_sobol_with_TURK(const vector<double> & tet, const uint & n_sobol)
{
    vector<double> dispersion;

    vector<vector<double>> distances(n_sobol);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

//cout<<"############### DIRECT SOBOL ON TET ##############"<<endl;
    vector<double> sequence(3*n_sobol);

# define DIM_MAX 3
    int dim_num = DIM_MAX;

    float r[DIM_MAX];

    int seed=0;
    int seed_in;
    int seed_out;

    for ( unsigned int i = 0; i < (3*n_sobol); i+=3 )
    {
        seed_in = seed;
        i4_sobol ( dim_num, &seed, r );
        seed_out = seed;

        double s = r[0];
        double t = r[1];
        double u = r[2];

        t = sqrt(t);
        u = cbrt(u);

        double a = (1-t)*u;
        double b = (1-s)*t*u;
        double c = s*t*u;
        double d = 1-u;

        sequence[i] = tet[0]*d + tet[3]*a + tet[6]*b + tet[9]*c;
        sequence[i+1] = tet[1]*d + tet[4]*a + tet[7]*b + tet[10]*c;
        sequence[i+2] = tet[2]*d + tet[5]*a + tet[8]*b + tet[11]*c;

    }

    uint k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if(i!=j)
            {
                distances.at(k).push_back(sqrt(pow(sequence.at(i)-sequence.at(j),2) +
                                               pow(sequence.at(i+1)-sequence.at(j+1),2) +
                                               pow(sequence.at(i+2)-sequence.at(j+2),2) ));
            }
        }
        k++;
    }

    // Dispersione:
    double minimum_distance=0;
    for(uint i = 0; i< n_sobol; i++)
    {
        minimum_distance = *min_element(distances.at(i).begin(),distances.at(i).end());
        dispersion.push_back(minimum_distance);
    }


    //for(uint i = 0; i< dispersion.size(); i++)
        //cout<<"dispersion..."<<dispersion[i]<<endl;

    return dispersion;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> test2(const vector<double> & tet, const uint & n_sobol, const uint & index_fixed_vertex)
{
    vector<double> discrepancy_cube;
    vector<double> discrepancy_tet;

    vector<double> subtet_bar(16);

    vector<double> volume_of_sub_cube(n_sobol);
    vector<double> volume_of_sub_tet(n_sobol);

    vector<uint> how_many_points_cube(n_sobol);
    vector<uint> how_many_points_tet(n_sobol);

    for(uint i=0;i<n_sobol;i++)
        how_many_points_tet[i]=0;

    for(uint i=0;i<n_sobol;i++)
        how_many_points_cube[i]=0;

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    double vol_of_unit_cube = 1;
    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);


//cout<<"############### DIRECT SOBOL ON TET ##############"<<endl;
    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    vector<double> sequence_cube(3*n_sobol);
    vector<double> sequence_tet(3*n_sobol);

# define DIM_MAX 3
    int dim_num = DIM_MAX;

    float r[DIM_MAX];

    int seed=0;
    int seed_in;
    int seed_out;

    for ( unsigned int i = 0; i < (3*n_sobol); i+=3 )
    {
        seed_in = seed;
        i4_sobol ( dim_num, &seed, r );
        seed_out = seed;

        sequence_cube[i] = r[0];
        sequence_cube[i+1] = r[1];
        sequence_cube[i+2] = r[2];

        double s = r[0];
        double t = r[1];
        double u = r[2];

        t = sqrt(t);
        u = cbrt(u);

        double a = (1-t)*u;
        double b = (1-s)*t*u;
        double c = s*t*u;
        double d = 1-u;

        sequence_tet[i] = tet[0]*d + tet[3]*a + tet[6]*b + tet[9]*c;
        sequence_tet[i+1] = tet[1]*d + tet[4]*a + tet[7]*b + tet[10]*c;
        sequence_tet[i+2] = tet[2]*d + tet[5]*a + tet[8]*b + tet[11]*c;

        coord_bar.push_back(d);
        coord_bar.push_back(a);
        coord_bar.push_back(b);
        coord_bar.push_back(c);
    }

    uint k=0;
    for(uint i = 0; i< sequence_cube.size(); i+=3)
    {
        double l1 = sequence_cube[i];
        double l2 = sequence_cube[i+1];
        double l3 = sequence_cube[i+2];

        for(uint j = 0; j< sequence_cube.size(); j+=3)
        {
            if( sequence_cube[j] >=0 && sequence_cube[j] <= l1 &&
                sequence_cube[j+1] >=0 && sequence_cube[j+1] <= l2 &&
                sequence_cube[j+2] >=0 && sequence_cube[j+2] <= l3)
            {
                how_many_points_cube[k] += 1;
            }
        }
        volume_of_sub_cube[k]=l1*l2*l3;
        k++;
    }

    for(uint i = 0; i< how_many_points_cube.size(); i++)
    {
        if(volume_of_sub_cube[i]!=0) //cubi degeneri
        {
            discrepancy_cube.push_back(abs(how_many_points_cube[i] - n_sobol * (volume_of_sub_cube[i]/vol_of_unit_cube)));
        }
    }

    // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    {
        vector<double> subtet_cart;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];

        if(index_fixed_vertex==0)
        {
            subtet_bar[0]= 1;               // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= a;
            subtet_bar[5]= 0;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-a;

            subtet_bar[8]= a;
            subtet_bar[9]= 1-a;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= a;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-a;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,1,0,0) in coordinate baricentriche
            subtet_bar[1]= 1;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= s;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-s;

            subtet_bar[8]= 1-s;
            subtet_bar[9]= s;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= s;
            subtet_bar[14]= 1-s;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,1,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 1;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= 0;
            subtet_bar[6]= t;
            subtet_bar[7]= 1-t;

            subtet_bar[8]= 1-t;
            subtet_bar[9]= 0;
            subtet_bar[10]= t;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= 1-t;
            subtet_bar[14]= t;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,0,1) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 1;

            subtet_bar[4]= 0;
            subtet_bar[5]= 1-u;
            subtet_bar[6]= 0;
            subtet_bar[7]= u;

            subtet_bar[8]= 1-u;
            subtet_bar[9]= 0;
            subtet_bar[10]= 0;
            subtet_bar[11]= u;

            subtet_bar[12]= 0;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-u;
            subtet_bar[15]= u;
        }

        vert0[0] = tet[0]*subtet_bar[0] + tet[3]*subtet_bar[1] + tet[6]*subtet_bar[2] + tet[9]*subtet_bar[3];
        vert0[1] = tet[1]*subtet_bar[0] + tet[4]*subtet_bar[1] + tet[7]*subtet_bar[2] + tet[10]*subtet_bar[3];
        vert0[2] = tet[2]*subtet_bar[0] + tet[5]*subtet_bar[1] + tet[8]*subtet_bar[2] + tet[11]*subtet_bar[3];

        vert1[0] = tet[0]*subtet_bar[4] + tet[3]*subtet_bar[5] + tet[6]*subtet_bar[6] + tet[9]*subtet_bar[7];
        vert1[1] = tet[1]*subtet_bar[4] + tet[4]*subtet_bar[5] + tet[7]*subtet_bar[6] + tet[10]*subtet_bar[7];
        vert1[2] = tet[2]*subtet_bar[4] + tet[5]*subtet_bar[5] + tet[8]*subtet_bar[6] + tet[11]*subtet_bar[7];

        vert2[0]=tet[0]*subtet_bar[8] + tet[3]*subtet_bar[9] + tet[6]*subtet_bar[10] + tet[9]*subtet_bar[11];
        vert2[1]=tet[1]*subtet_bar[8] + tet[4]*subtet_bar[9] + tet[7]*subtet_bar[10] + tet[10]*subtet_bar[11];
        vert2[2]=tet[2]*subtet_bar[8] + tet[5]*subtet_bar[9] + tet[8]*subtet_bar[10] + tet[11]*subtet_bar[11];

        vert3[0]=tet[0]*subtet_bar[12] + tet[3]*subtet_bar[13] + tet[6]*subtet_bar[14] + tet[9]*subtet_bar[15];
        vert3[1]=tet[1]*subtet_bar[12] + tet[4]*subtet_bar[13] + tet[7]*subtet_bar[14] + tet[10]*subtet_bar[15];
        vert3[2]=tet[2]*subtet_bar[12] + tet[5]*subtet_bar[13] + tet[8]*subtet_bar[14] + tet[11]*subtet_bar[15];

        subtet_cart.insert(subtet_cart.end(), vert0.begin(),vert0.end());
        subtet_cart.insert(subtet_cart.end(), vert1.begin(),vert1.end());
        subtet_cart.insert(subtet_cart.end(), vert2.begin(),vert2.end());
        subtet_cart.insert(subtet_cart.end(), vert3.begin(),vert3.end());

        volume_of_sub_tet[k] = volume_of_tet(vert0,vert1,vert2,vert3);

        for(uint j=0 ; j<sequence_tet.size() ; j+=3)
        {
            how_many_points_tet[k] += point_is_in_teth(subtet_cart, sequence_tet[j], sequence_tet[j+1], sequence_tet[j+2]);
        }
        k++;
    }

    for(uint i = 0; i< how_many_points_tet.size(); i++)
    {
        if(volume_of_sub_tet[i]!=0) //cubi non degeneri
        {
            discrepancy_tet.push_back( abs(how_many_points_tet[i] - n_sobol * (volume_of_sub_tet[i]/vol_of_tet)));   // il -1 serve per eliminare dal conteggio il vertice
        }
    }

    // CONFRONTO

    uint kk=0;
    for(uint i=0; i< n_sobol; i++)
    {
        if(volume_of_sub_tet[i]>0 && volume_of_sub_cube[i]>0)
        {
            cout<<"point of sequence number "<<i<<endl;
            cout<<"NEL CUBO:   how_many_points_cube = "<<how_many_points_cube[i]<<" ;ne prevedo : "<<n_sobol * (volume_of_sub_cube[i]/vol_of_unit_cube)<<" ; volume_of_sub_cube = "<<volume_of_sub_cube[i]<<" ; il rapporto è "<<(volume_of_sub_cube[i]/vol_of_unit_cube)<<" ; il valore di discrepanza è "<<discrepancy_cube[kk]<<endl;
            cout<<"NEL  TET:   how_many_points_tet = "<<how_many_points_tet[i]<<" ; ne prevedo : "<<n_sobol * (volume_of_sub_tet[i]/vol_of_tet)<<" ; volume_of_sub_tet = "<<volume_of_sub_tet[i]<<" ; il rapporto è "<<(volume_of_sub_tet[i]/vol_of_tet)<<" ; il valore di discrepanza è "<<discrepancy_tet[kk]<<endl;
            cout<<"#####################################################################################################################################################"<<endl;
        kk++;
        }
    }

    vector<double> verifica(discrepancy_cube.size());
    vector<double> verifica2(discrepancy_cube.size());
    kk=0;
    for(uint i=0; i< n_sobol; i++)
    {
        if(volume_of_sub_tet[i]>0 && volume_of_sub_cube[i]>0)
        {
        verifica[kk]= discrepancy_cube[kk]/(discrepancy_tet[kk]+0.1);
        verifica2[kk]= volume_of_sub_cube[i] / ((volume_of_sub_tet[i]/vol_of_tet));
        //cout<<"ver = "<<verifica[kk]<<"  cube= "<<discrepancy_cube[kk]<<"  tet= "<<discrepancy_tet[kk]<<endl;
        cout<<"ver2 = "<<verifica2[kk]<<"  cube= "<<volume_of_sub_cube[i]<<"  tet= "<<(volume_of_sub_tet[i]/vol_of_tet)<<endl;
        kk++;
        }
    }
    cout<<endl;
    cout<<"#####################################################################################################"<<endl;
    cout<<"In media il rapporto tra il volume del sub-cube e sub-tet (con vertice di origine "<<index_fixed_vertex<<") è ... "<<mean(verifica2)<<endl;
    cout<<"In media il rapporto di discrepanza tra cubo e tet (con vertice di origine "<<index_fixed_vertex<<") è ... "<<mean(verifica)<<endl;
    cout<<"#####################################################################################################"<<endl;
    cout<<endl;

    return discrepancy_tet;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> test(const vector<double> & tet, const uint & n_sobol, const uint & index_fixed_vertex)
{
    cout<<endl;
    cout<<"INIZIA IL TEST SUL TET IRREGOLARE...."<<endl;

    cout<<"il tet è "<<endl;
    uint count=1;
    for(double te:tet)
    {
        cout<<te<<" ";
        if(count%3==0)
        {
            cout<<endl;
        }
        count++;
    }

    vector<double> discrepancy;

    vector<double> subtet_bar(16);

    vector<double> volume_of_sub_tet(n_sobol);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    vector<uint> how_many_points(n_sobol);

    for(uint i=0;i<n_sobol;i++)
        how_many_points[i]=0;

    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

//cout<<"############### DIRECT SOBOL ON TET ##############"<<endl;
    vector<double> sequence(3*n_sobol);

# define DIM_MAX 3
    int dim_num = DIM_MAX;

    //float r[21];
    float r[DIM_MAX];

    int seed=0;
    int seed_in;
    int seed_out;

    vector<double> test;

    string filename = "prova_sobol_discrepancy_with_TURK.xyz";
    ofstream fileoutput;
    fileoutput.open ( filename.c_str ( ) );

    /*
    r[0]=0.5;r[1]=0.5;r[2]=0.5;
    r[3]=0.25;r[4]=0.5;r[5]=0.5;
    r[6]=0.75;r[7]=0.5;r[8]=0.5;
    r[9]=0.5;r[10]=0.5;r[11]=0.25;
    r[12]=0.5;r[13]=0.5;r[14]=0.75;
    r[15]=0.5;r[16]=0.25;r[17]=0.5;
    r[18]=0.5;r[19]=0.75;r[20]=0.5;
    uint ff=0;
    */

    for ( unsigned int i = 0; i < (3*n_sobol); i+=3 )
    {
        seed_in = seed;
        i4_sobol ( dim_num, &seed, r );
        seed_out = seed;

        //double s = r[ff];
        //double t = r[ff+1];
        //double u = r[ff+2];

        double s = r[0];
        double t = r[1];
        double u = r[2];

        t = sqrt(t);
        u = cbrt(u);

        double a = (1-t)*u;
        double b = (1-s)*t*u;
        double c = s*t*u;
        double d = 1-u;

        sequence[i] = tet[0]*d + tet[3]*a + tet[6]*b + tet[9]*c;
        sequence[i+1] = tet[1]*d + tet[4]*a + tet[7]*b + tet[10]*c;
        sequence[i+2] = tet[2]*d + tet[5]*a + tet[8]*b + tet[11]*c;

        //cout<<"LE COORDINATE BARICENTRICHE DI ("<<r[ff]<<" , "<<r[ff+1]<<" , "<<r[ff+2]<<") SONO : "<<d<<" "<< a<<" "<< b<<" "<< c<<" "<<endl;
        cout<<"LE COORDINATE BARICENTRICHE DI ("<<r[0]<<" , "<<r[1]<<" , "<<r[2]<<") SONO : "<<d<<" "<< a<<" "<< b<<" "<< c<<" "<<endl;

        cout<< "LE COORDINATE CARTESIANE SONO "<<sequence[i]<<" "<<sequence[i+1]<<" "<<sequence[i+2]<<endl;

        coord_bar.push_back(d);
        coord_bar.push_back(a);
        coord_bar.push_back(b);
        coord_bar.push_back(c);

        //npunti+= point_is_in_teth(tet, sequence[i], sequence[i+1],sequence[i+2]);

        fileoutput << setprecision(8) << sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<"\n";

        //ff+=3;
    }

    fileoutput.close();

    uint k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    //for(uint i = 12; i< 13; i+=4)
    {
        //cout<<"punto della sequenza "<<i<<"..."<<coord_bar[i]<<","<<coord_bar[i+1]<<","<<coord_bar[i+2]<<","<<coord_bar[i+3]<<endl;
        vector<double> subtet_cart;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];
        // a,s,t,u are the barycentric coordinates of the random point.
        //cout<<"(a,s,t,u)...("<<a<<","<<s<<","<<t<<","<<u<<")"<<endl;

        //subtet_bar[4]= a;
        //subtet_bar[5]= s;
        //subtet_bar[6]= t;
        //subtet_bar[7]= u;
        //invece che su un vertice il punto della sequenza lo facciamo giacere sulla faccia

        if(index_fixed_vertex==0)
        {
            subtet_bar[0]= 1;               // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= a;
            subtet_bar[5]= 0;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-a;

            subtet_bar[8]= a;
            subtet_bar[9]= 1-a;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= a;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-a;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,1,0,0) in coordinate baricentriche
            subtet_bar[1]= 1;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= s;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-s;

            subtet_bar[8]= 1-s;
            subtet_bar[9]= s;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= s;
            subtet_bar[14]= 1-s;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,1,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 1;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= 0;
            subtet_bar[6]= t;
            subtet_bar[7]= 1-t;

            subtet_bar[8]= 1-t;
            subtet_bar[9]= 0;
            subtet_bar[10]= t;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= 1-t;
            subtet_bar[14]= t;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,0,1) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 1;

            subtet_bar[4]= 0;
            subtet_bar[5]= 1-u;
            subtet_bar[6]= 0;
            subtet_bar[7]= u;

            subtet_bar[8]= 1-u;
            subtet_bar[9]= 0;
            subtet_bar[10]= 0;
            subtet_bar[11]= u;

            subtet_bar[12]= 0;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-u;
            subtet_bar[15]= u;
        }

        vert0[0] = tet[0]*subtet_bar[0] + tet[3]*subtet_bar[1] + tet[6]*subtet_bar[2] + tet[9]*subtet_bar[3];
        vert0[1] = tet[1]*subtet_bar[0] + tet[4]*subtet_bar[1] + tet[7]*subtet_bar[2] + tet[10]*subtet_bar[3];
        vert0[2] = tet[2]*subtet_bar[0] + tet[5]*subtet_bar[1] + tet[8]*subtet_bar[2] + tet[11]*subtet_bar[3];

        vert1[0] = tet[0]*subtet_bar[4] + tet[3]*subtet_bar[5] + tet[6]*subtet_bar[6] + tet[9]*subtet_bar[7];
        vert1[1] = tet[1]*subtet_bar[4] + tet[4]*subtet_bar[5] + tet[7]*subtet_bar[6] + tet[10]*subtet_bar[7];
        vert1[2] = tet[2]*subtet_bar[4] + tet[5]*subtet_bar[5] + tet[8]*subtet_bar[6] + tet[11]*subtet_bar[7];

        vert2[0]=tet[0]*subtet_bar[8] + tet[3]*subtet_bar[9] + tet[6]*subtet_bar[10] + tet[9]*subtet_bar[11];
        vert2[1]=tet[1]*subtet_bar[8] + tet[4]*subtet_bar[9] + tet[7]*subtet_bar[10] + tet[10]*subtet_bar[11];
        vert2[2]=tet[2]*subtet_bar[8] + tet[5]*subtet_bar[9] + tet[8]*subtet_bar[10] + tet[11]*subtet_bar[11];

        vert3[0]=tet[0]*subtet_bar[12] + tet[3]*subtet_bar[13] + tet[6]*subtet_bar[14] + tet[9]*subtet_bar[15];
        vert3[1]=tet[1]*subtet_bar[12] + tet[4]*subtet_bar[13] + tet[7]*subtet_bar[14] + tet[10]*subtet_bar[15];
        vert3[2]=tet[2]*subtet_bar[12] + tet[5]*subtet_bar[13] + tet[8]*subtet_bar[14] + tet[11]*subtet_bar[15];

        subtet_cart.insert(subtet_cart.end(), vert0.begin(),vert0.end());
        subtet_cart.insert(subtet_cart.end(), vert1.begin(),vert1.end());
        subtet_cart.insert(subtet_cart.end(), vert2.begin(),vert2.end());
        subtet_cart.insert(subtet_cart.end(), vert3.begin(),vert3.end());

        // Calcolo il volume del subtet in coordinate cartesiane: subtet_cart:
        volume_of_sub_tet[k] = volume_of_tet(vert0,vert1,vert2,vert3);

        /*if(i==20)
        {
            cout<<"...subtet..."<<subtet_cart.size()<<endl;
            for(uint j=0;j<subtet_cart.size();j++)
                cout<<subtet_cart[j]<<endl;
            cout<<"#############"<<endl;
        }*/

        //ora devo verificare quanti (e quali?) punti in coordinate cart che sono in sequence stanno dentro al tet subtet_cart
        //cout<<"TET: "<<endl<<subtet_cart[0]<<","<<subtet_cart[1]<<","<<subtet_cart[2]<<","<<endl<<subtet_cart[3]<<","<<subtet_cart[4]<<","<<subtet_cart[5]<<","<<endl<<subtet_cart[6]<<","<<subtet_cart[7]<<","<<subtet_cart[8]<<","<<endl<<subtet_cart[9]<<","<<subtet_cart[10]<<","<<subtet_cart[11]<<endl;
        for(uint j=0 ; j<sequence.size() ; j+=3)
        {
            //cout<<point_is_in_teth(subtet_cart, sequence[j], sequence[j+1], sequence[j+2])<<endl;
            how_many_points[k] += point_is_in_teth(subtet_cart, sequence[j], sequence[j+1], sequence[j+2]);
        }
        k++;
    }

    // ora si dovrebbe calcolare la discrepanza come sup: per ogni punto della sequenza che crea un subtet prendo il sup di:
    // (how_many_points[k] - num_sobol * volume_of_sub_tet):
    for(uint i = 0; i< how_many_points.size(); i++)
    {
        if(volume_of_sub_tet[i]!=0) //cubi non degeneri
        {
            discrepancy.push_back( abs(how_many_points[i] - n_sobol * (volume_of_sub_tet[i]/vol_of_tet)));   // il -1 serve per eliminare dal conteggio il vertice
        }
    }
/*
    uint kk=0;
    for(uint i = 0; i< n_sobol; i++)
    {
        if(volume_of_sub_tet[i]>0)
        {
            cout<<"discrepanza_sobol = "<<discrepancy[kk]<<
                  " ... how_many_points[i] ="<<how_many_points[i]<<
                  " ... PREVISTI: "<<n_sobol * (volume_of_sub_tet[i]/vol_of_tet)<<
                  " ... n_sobol = "<<n_sobol<<
                  " ... volume_of_sub_tet[i]="<<volume_of_sub_tet[i]<<
                  " ... vol_of_tet= "<<vol_of_tet<<endl;
            kk++;
        }
    }*/

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> discrepancy_on_tet_GR(const vector<double> & tet, const uint & n_GR, const uint & index_fixed_vertex)
{
    vector<double> discrepancy;

    vector<double> subtet_bar(16);
    subtet_bar[0]= 1;               // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
    subtet_bar[1]= 0;
    subtet_bar[2]= 0;
    subtet_bar[3]= 0;

    vector<double> volume_of_sub_tet(n_GR);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];


    vector<uint> how_many_points(n_GR);

    for(uint i=0;i<n_GR;i++)
        how_many_points[i]=0;

    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

//cout<<"############### GOLDEN RATIO ON TET ##############"<<endl;
    vector<double> sequence(3*n_GR);

# define DIM_MAX 3
    int dim_num = DIM_MAX;

    float r[DIM_MAX];

    int seed=0;
    int seed_in;
    int seed_out;

    vector<double> test;

    vector<double> x(n_GR);
    vector<double> y(n_GR);
    vector<double> z(n_GR);

    string filename = "prova_GR_discrepancy.xyz";
    ofstream fileoutput;
    fileoutput.open ( filename.c_str ( ) );

    double g = 1.22074408460575947536;
    double a1 = 1.0/g;
    double a2 = 1.0/(g*g);
    double a3 = 1.0/(g*g*g);

    for(uint i=0; i<n_GR;i++)
    {
        x[i] = std::fmod((0.5+a1*i),1);
        y[i] = std::fmod((0.5+a2*i),1);
        z[i] = std::fmod((0.5+a3*i),1);
    }

    uint npunti=0;
    uint k=0;
    for ( unsigned int i = 0; i < 3*n_GR; i+=3 )
    {
        double s = x[k];
        double t = y[k];
        double u = z[k];

        if(s+t>1.0)                    // cut'n fold the cube into a prism
        {
            s = 1.0 - s;
            t = 1.0 - t;
        }

        if(t+u>1.0)                    // cut'n fold the prism into a tetrahedron
        {
            double tmp = u;
            u = 1.0 - s - t;
            t = 1.0 - tmp;
        }

        else if(s+t+u>1.0)
        {
            double tmp = u;
            u = s + t + u - 1.0;
            s = 1 - t - tmp;
        }

        double a = 1-s-t-u;                    // a,s,t,u are the barycentric coordinates of the random point.

        coord_bar.push_back(a);
        coord_bar.push_back(s);
        coord_bar.push_back(t);
        coord_bar.push_back(u);

        sequence[i] = tet[0]*a + tet[3]*s + tet[6]*t + tet[9]*u;
        sequence[i+1] = tet[1]*a + tet[4]*s + tet[7]*t + tet[10]*u;
        sequence[i+2] = tet[2]*a + tet[5]*s + tet[8]*t + tet[11]*u;

        //npunti+= point_is_in_teth(tet, ret[i], ret[i+1],ret[i+2]);

        fileoutput << setprecision(8) << sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<"\n";

        k++;
    }

    fileoutput.close();

    k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    //for(uint i = 12; i< 13; i+=4)
    {
        //cout<<"punto della sequenza "<<i<<"..."<<coord_bar[i]<<","<<coord_bar[i+1]<<","<<coord_bar[i+2]<<","<<coord_bar[i+3]<<endl;
        vector<double> subtet_cart;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];
        // a,s,t,u are the barycentric coordinates of the random point.
        //cout<<"(a,s,t,u)...("<<a<<","<<s<<","<<t<<","<<u<<")"<<endl;

        //subtet_bar[4]= a;
        //subtet_bar[5]= s;
        //subtet_bar[6]= t;
        //subtet_bar[7]= u;
        //invece che su un vertice il punto della sequenza lo facciamo giacere sulla faccia

        if(index_fixed_vertex==0)
        {
            subtet_bar[0]= 1;               // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= a;
            subtet_bar[5]= 0;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-a;

            subtet_bar[8]= a;
            subtet_bar[9]= 1-a;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= a;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-a;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,1,0,0) in coordinate baricentriche
            subtet_bar[1]= 1;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= s;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-s;

            subtet_bar[8]= 1-s;
            subtet_bar[9]= s;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= s;
            subtet_bar[14]= 1-s;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,1,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 1;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= 0;
            subtet_bar[6]= t;
            subtet_bar[7]= 1-t;

            subtet_bar[8]= 1-t;
            subtet_bar[9]= 0;
            subtet_bar[10]= t;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= 1-t;
            subtet_bar[14]= t;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,0,1) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 1;

            subtet_bar[4]= 0;
            subtet_bar[5]= 1-u;
            subtet_bar[6]= 0;
            subtet_bar[7]= u;

            subtet_bar[8]= 1-u;
            subtet_bar[9]= 0;
            subtet_bar[10]= 0;
            subtet_bar[11]= u;

            subtet_bar[12]= 0;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-u;
            subtet_bar[15]= u;
        }

        vert0[0] = tet[0]*subtet_bar[0] + tet[3]*subtet_bar[1] + tet[6]*subtet_bar[2] + tet[9]*subtet_bar[3];
        vert0[1] = tet[1]*subtet_bar[0] + tet[4]*subtet_bar[1] + tet[7]*subtet_bar[2] + tet[10]*subtet_bar[3];
        vert0[2] = tet[2]*subtet_bar[0] + tet[5]*subtet_bar[1] + tet[8]*subtet_bar[2] + tet[11]*subtet_bar[3];

        vert1[0] = tet[0]*subtet_bar[4] + tet[3]*subtet_bar[5] + tet[6]*subtet_bar[6] + tet[9]*subtet_bar[7];
        vert1[1] = tet[1]*subtet_bar[4] + tet[4]*subtet_bar[5] + tet[7]*subtet_bar[6] + tet[10]*subtet_bar[7];
        vert1[2] = tet[2]*subtet_bar[4] + tet[5]*subtet_bar[5] + tet[8]*subtet_bar[6] + tet[11]*subtet_bar[7];

        vert2[0]=tet[0]*subtet_bar[8] + tet[3]*subtet_bar[9] + tet[6]*subtet_bar[10] + tet[9]*subtet_bar[11];
        vert2[1]=tet[1]*subtet_bar[8] + tet[4]*subtet_bar[9] + tet[7]*subtet_bar[10] + tet[10]*subtet_bar[11];
        vert2[2]=tet[2]*subtet_bar[8] + tet[5]*subtet_bar[9] + tet[8]*subtet_bar[10] + tet[11]*subtet_bar[11];

        vert3[0]=tet[0]*subtet_bar[12] + tet[3]*subtet_bar[13] + tet[6]*subtet_bar[14] + tet[9]*subtet_bar[15];
        vert3[1]=tet[1]*subtet_bar[12] + tet[4]*subtet_bar[13] + tet[7]*subtet_bar[14] + tet[10]*subtet_bar[15];
        vert3[2]=tet[2]*subtet_bar[12] + tet[5]*subtet_bar[13] + tet[8]*subtet_bar[14] + tet[11]*subtet_bar[15];


        subtet_cart.insert(subtet_cart.end(), vert0.begin(),vert0.end());
        subtet_cart.insert(subtet_cart.end(), vert1.begin(),vert1.end());
        subtet_cart.insert(subtet_cart.end(), vert2.begin(),vert2.end());
        subtet_cart.insert(subtet_cart.end(), vert3.begin(),vert3.end());

        // Calcolo il volume del subtet in coordinate cartesiane: subtet_cart:
        volume_of_sub_tet[k] = volume_of_tet(vert0,vert1,vert2,vert3);

        /*
        cout<<"...subtet..."<<subtet_cart.size()<<endl;
        for(uint j=0;j<subtet_cart.size();j++)
            cout<<subtet_cart[j]<<endl;
        cout<<"#############"<<endl;*/

        //ora devo verificare quanti (e quali?) punti in coordinate cart che sono in sequence stanno dentro al tet subtet_cart
        //cout<<"TET: "<<endl<<subtet_cart[0]<<","<<subtet_cart[1]<<","<<subtet_cart[2]<<","<<endl<<subtet_cart[3]<<","<<subtet_cart[4]<<","<<subtet_cart[5]<<","<<endl<<subtet_cart[6]<<","<<subtet_cart[7]<<","<<subtet_cart[8]<<","<<endl<<subtet_cart[9]<<","<<subtet_cart[10]<<","<<subtet_cart[11]<<endl;
        for(uint j=0 ; j<sequence.size() ; j+=3)
        {
            //cout<<point_is_in_teth(subtet_cart, sequence[j], sequence[j+1], sequence[j+2])<<endl;
            how_many_points[k] += point_is_in_teth(subtet_cart, sequence[j], sequence[j+1], sequence[j+2]);
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;
        k++;
    }

    // ora si dovrebbe calcolare la discrepanza come sup: per ogni punto della sequenza che crea un subtet prendo il sup di:
    // (how_many_points[k] - n_GR * volume_of_sub_tet):
    for(uint i = 0; i< how_many_points.size(); i++)
    {
        if(volume_of_sub_tet[i]!=0) //cubi degeneri
        {
            discrepancy.push_back( abs(how_many_points[i] - n_GR * (volume_of_sub_tet[i]/vol_of_tet)));
            //discrepancy.push_back(how_many_points[i]-1) - n_GR * volume_of_sub_tet[i]);   // il -1 serve per eliminare dal conteggio il vertice
            //cout<<"discrepanza_GR = "<<discrepancy[i]<<"...how_many_points[i] ="<<how_many_points[i]<<"...volume_of_sub_tet[i]="<<volume_of_sub_tet[i]<<endl;
        }
    }
/*
    uint kk=0;
    for(uint i = 0; i< n_GR; i++)
    {
        if(volume_of_sub_tet[i]>0)
        {
            cout<<"Discrep_GR = "<<discrepancy[kk]<<
                  " ... how_many_points[i] ="<<how_many_points[i]<<
                  " ... PREVISTI: "<<n_GR * (volume_of_sub_tet[i]/vol_of_tet)<<
                  " ... n_GR = "<<n_GR<<
                  " ... volume_of_sub_tet[i]="<<volume_of_sub_tet[i]<<
                  " ... vol_of_tet= "<<vol_of_tet<<endl;
            kk++;
        }
    }*/

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> discrepancy_on_tet_GR_with_TURK(const vector<double> & tet, const uint & n_GR, const uint & index_fixed_vertex)
{
    vector<double> discrepancy;

    vector<double> subtet_bar(16);
    subtet_bar[0]= 1;               // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
    subtet_bar[1]= 0;
    subtet_bar[2]= 0;
    subtet_bar[3]= 0;

    vector<double> volume_of_sub_tet(n_GR);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];


    vector<uint> how_many_points(n_GR);

    for(uint i=0;i<n_GR;i++)
        how_many_points[i]=0;

    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

//cout<<"############### GOLDEN RATIO ON TET ##############"<<endl;
    vector<double> sequence(3*n_GR);

# define DIM_MAX 3
    int dim_num = DIM_MAX;

    float r[DIM_MAX];

    int seed=0;
    int seed_in;
    int seed_out;

    vector<double> test;

    vector<double> x(n_GR);
    vector<double> y(n_GR);
    vector<double> z(n_GR);

    string filename = "prova_GR_discrepancy_with_TURK.xyz";
    ofstream fileoutput;
    fileoutput.open ( filename.c_str ( ) );

    double g = 1.22074408460575947536;
    double a1 = 1.0/g;
    double a2 = 1.0/(g*g);
    double a3 = 1.0/(g*g*g);

    for(uint i=0; i<n_GR;i++)
    {
        x[i] = std::fmod((0.5+a1*i),1);
        y[i] = std::fmod((0.5+a2*i),1);
        z[i] = std::fmod((0.5+a3*i),1);
    }

    uint npunti=0;
    uint k=0;
    for ( unsigned int i = 0; i < 3*n_GR; i+=3 )
    {
        double s = x[k];
        double t = y[k];
        double u = z[k];

        t = sqrt(t);
        u = cbrt(u);

        double a = (1-t)*u;
        double b = (1-s)*t*u;
        double c = s*t*u;
        double d = 1-u;

        sequence[i] = tet[0]*d + tet[3]*a + tet[6]*b + tet[9]*c;
        sequence[i+1] = tet[1]*d + tet[4]*a + tet[7]*b + tet[10]*c;
        sequence[i+2] = tet[2]*d + tet[5]*a + tet[8]*b + tet[11]*c;

        coord_bar.push_back(d);
        coord_bar.push_back(a);
        coord_bar.push_back(b);
        coord_bar.push_back(c);

        //npunti+= point_is_in_teth(tet, ret[i], ret[i+1],ret[i+2]);

        fileoutput << setprecision(8) << sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<"\n";

        k++;
    }

    fileoutput.close();

    k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    //for(uint i = 12; i< 13; i+=4)
    {
        //cout<<"punto della sequenza "<<i<<"..."<<coord_bar[i]<<","<<coord_bar[i+1]<<","<<coord_bar[i+2]<<","<<coord_bar[i+3]<<endl;
        vector<double> subtet_cart;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];
        // a,s,t,u are the barycentric coordinates of the random point.
        //cout<<"(a,s,t,u)...("<<a<<","<<s<<","<<t<<","<<u<<")"<<endl;

        //subtet_bar[4]= a;
        //subtet_bar[5]= s;
        //subtet_bar[6]= t;
        //subtet_bar[7]= u;
        //invece che su un vertice il punto della sequenza lo facciamo giacere sulla faccia

        if(index_fixed_vertex==0)
        {
            subtet_bar[0]= 1;               // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= a;
            subtet_bar[5]= 0;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-a;

            subtet_bar[8]= a;
            subtet_bar[9]= 1-a;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= a;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-a;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,1,0,0) in coordinate baricentriche
            subtet_bar[1]= 1;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= s;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-s;

            subtet_bar[8]= 1-s;
            subtet_bar[9]= s;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= s;
            subtet_bar[14]= 1-s;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,1,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 1;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= 0;
            subtet_bar[6]= t;
            subtet_bar[7]= 1-t;

            subtet_bar[8]= 1-t;
            subtet_bar[9]= 0;
            subtet_bar[10]= t;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= 1-t;
            subtet_bar[14]= t;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,0,1) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 1;

            subtet_bar[4]= 0;
            subtet_bar[5]= 1-u;
            subtet_bar[6]= 0;
            subtet_bar[7]= u;

            subtet_bar[8]= 1-u;
            subtet_bar[9]= 0;
            subtet_bar[10]= 0;
            subtet_bar[11]= u;

            subtet_bar[12]= 0;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-u;
            subtet_bar[15]= u;
        }

        vert0[0] = tet[0]*subtet_bar[0] + tet[3]*subtet_bar[1] + tet[6]*subtet_bar[2] + tet[9]*subtet_bar[3];
        vert0[1] = tet[1]*subtet_bar[0] + tet[4]*subtet_bar[1] + tet[7]*subtet_bar[2] + tet[10]*subtet_bar[3];
        vert0[2] = tet[2]*subtet_bar[0] + tet[5]*subtet_bar[1] + tet[8]*subtet_bar[2] + tet[11]*subtet_bar[3];

        vert1[0] = tet[0]*subtet_bar[4] + tet[3]*subtet_bar[5] + tet[6]*subtet_bar[6] + tet[9]*subtet_bar[7];
        vert1[1] = tet[1]*subtet_bar[4] + tet[4]*subtet_bar[5] + tet[7]*subtet_bar[6] + tet[10]*subtet_bar[7];
        vert1[2] = tet[2]*subtet_bar[4] + tet[5]*subtet_bar[5] + tet[8]*subtet_bar[6] + tet[11]*subtet_bar[7];

        vert2[0]=tet[0]*subtet_bar[8] + tet[3]*subtet_bar[9] + tet[6]*subtet_bar[10] + tet[9]*subtet_bar[11];
        vert2[1]=tet[1]*subtet_bar[8] + tet[4]*subtet_bar[9] + tet[7]*subtet_bar[10] + tet[10]*subtet_bar[11];
        vert2[2]=tet[2]*subtet_bar[8] + tet[5]*subtet_bar[9] + tet[8]*subtet_bar[10] + tet[11]*subtet_bar[11];

        vert3[0]=tet[0]*subtet_bar[12] + tet[3]*subtet_bar[13] + tet[6]*subtet_bar[14] + tet[9]*subtet_bar[15];
        vert3[1]=tet[1]*subtet_bar[12] + tet[4]*subtet_bar[13] + tet[7]*subtet_bar[14] + tet[10]*subtet_bar[15];
        vert3[2]=tet[2]*subtet_bar[12] + tet[5]*subtet_bar[13] + tet[8]*subtet_bar[14] + tet[11]*subtet_bar[15];


        subtet_cart.insert(subtet_cart.end(), vert0.begin(),vert0.end());
        subtet_cart.insert(subtet_cart.end(), vert1.begin(),vert1.end());
        subtet_cart.insert(subtet_cart.end(), vert2.begin(),vert2.end());
        subtet_cart.insert(subtet_cart.end(), vert3.begin(),vert3.end());

        // Calcolo il volume del subtet in coordinate cartesiane: subtet_cart:
        volume_of_sub_tet[k] = volume_of_tet(vert0,vert1,vert2,vert3);

        /*
        cout<<"...subtet..."<<subtet_cart.size()<<endl;
        for(uint j=0;j<subtet_cart.size();j++)
            cout<<subtet_cart[j]<<endl;
        cout<<"#############"<<endl;*/

        //ora devo verificare quanti (e quali?) punti in coordinate cart che sono in sequence stanno dentro al tet subtet_cart
        //cout<<"TET: "<<endl<<subtet_cart[0]<<","<<subtet_cart[1]<<","<<subtet_cart[2]<<","<<endl<<subtet_cart[3]<<","<<subtet_cart[4]<<","<<subtet_cart[5]<<","<<endl<<subtet_cart[6]<<","<<subtet_cart[7]<<","<<subtet_cart[8]<<","<<endl<<subtet_cart[9]<<","<<subtet_cart[10]<<","<<subtet_cart[11]<<endl;
        for(uint j=0 ; j<sequence.size() ; j+=3)
        {
            //cout<<point_is_in_teth(subtet_cart, sequence[j], sequence[j+1], sequence[j+2])<<endl;
            how_many_points[k] += point_is_in_teth(subtet_cart, sequence[j], sequence[j+1], sequence[j+2]);
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;
        k++;
    }

    // ora si dovrebbe calcolare la discrepanza come sup: per ogni punto della sequenza che crea un subtet prendo il sup di:
    // (how_many_points[k] - n_GR * volume_of_sub_tet):
    for(uint i = 0; i< how_many_points.size(); i++)
    {
        if(volume_of_sub_tet[i]!=0) //cubi degeneri
        {
            discrepancy.push_back( abs(how_many_points[i] - n_GR * (volume_of_sub_tet[i]/vol_of_tet)));
            //discrepancy.push_back(how_many_points[i]-1) - n_GR * volume_of_sub_tet[i]);   // il -1 serve per eliminare dal conteggio il vertice
            //cout<<"discrepanza_GR = "<<discrepancy[i]<<"...how_many_points[i] ="<<how_many_points[i]<<"...volume_of_sub_tet[i]="<<volume_of_sub_tet[i]<<endl;
        }
    }
/*
    uint kk=0;
    for(uint i = 0; i< n_GR; i++)
    {
        if(volume_of_sub_tet[i]>0)
        {
            cout<<"Discrep_GR = "<<discrepancy[kk]<<
                  " ... how_many_points[i] ="<<how_many_points[i]<<
                  " ... PREVISTI: "<<n_GR * (volume_of_sub_tet[i]/vol_of_tet)<<
                  " ... n_GR = "<<n_GR<<
                  " ... volume_of_sub_tet[i]="<<volume_of_sub_tet[i]<<
                  " ... vol_of_tet= "<<vol_of_tet<<endl;
            kk++;
        }
    }*/

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> dispersion_on_tet_GR_with_TURK(const vector<double> & tet, const uint & n_GR)
{
    vector<double> dispersion;

    vector<vector<double>> distances(n_GR);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

    vector<double> sequence(3*n_GR);

# define DIM_MAX 3
    int dim_num = DIM_MAX;

    float r[DIM_MAX];

    int seed=0;
    int seed_in;
    int seed_out;

    vector<double> x(n_GR);
    vector<double> y(n_GR);
    vector<double> z(n_GR);

    double g = 1.22074408460575947536;
    double a1 = 1.0/g;
    double a2 = 1.0/(g*g);
    double a3 = 1.0/(g*g*g);

    for(uint i=0; i<n_GR;i++)
    {
        x[i] = std::fmod((0.5+a1*i),1);
        y[i] = std::fmod((0.5+a2*i),1);
        z[i] = std::fmod((0.5+a3*i),1);
    }

    uint npunti=0;
    uint k=0;
    for ( unsigned int i = 0; i < 3*n_GR; i+=3 )
    {
        double s = x[k];
        double t = y[k];
        double u = z[k];

        t = sqrt(t);
        u = cbrt(u);

        double a = (1-t)*u;
        double b = (1-s)*t*u;
        double c = s*t*u;
        double d = 1-u;

        sequence[i] = tet[0]*d + tet[3]*a + tet[6]*b + tet[9]*c;
        sequence[i+1] = tet[1]*d + tet[4]*a + tet[7]*b + tet[10]*c;
        sequence[i+2] = tet[2]*d + tet[5]*a + tet[8]*b + tet[11]*c;

        k++;
    }

    k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if(i!=j)
            {
                distances.at(k).push_back(sqrt(pow(sequence.at(i)-sequence.at(j),2) +
                                               pow(sequence.at(i+1)-sequence.at(j+1),2) +
                                               pow(sequence.at(i+2)-sequence.at(j+2),2) ));
            }
        }
        k++;
    }

    // Dispersione:
    double minimum_distance=0;
    for(uint i = 0; i< n_GR; i++)
    {
        minimum_distance = *min_element(distances.at(i).begin(),distances.at(i).end());
        dispersion.push_back(minimum_distance);
    }


    //for(uint i = 0; i< dispersion.size(); i++)
        //cout<<"dispersion..."<<dispersion[i]<<endl;

    return dispersion;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> discrepancy_on_tet_random(const vector<double> & tet, const uint & n, const uint & index_fixed_vertex)
{
    vector<double> discrepancy;

    vector<double> subtet_bar(16);
    subtet_bar[0]= 1;               // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
    subtet_bar[1]= 0;
    subtet_bar[2]= 0;
    subtet_bar[3]= 0;

    vector<double> volume_of_sub_tet(n);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    vector<uint> how_many_points(n);

    for(uint i=0;i<n;i++)
        how_many_points[i]=0;

    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

//cout<<"############### RANDOM SEQUENCE ON TET ##############"<<endl;
    vector<double> sequence(3*n);

    string filename = "prova_random_discrepancy.xyz";
    ofstream fileoutput;
    fileoutput.open ( filename.c_str ( ) );

    for(unsigned int i = 0; i < (n*3) ; i+=3)
    {
        double s = double_rand(0,1);
        double t = double_rand(0,1);
        double u = double_rand(0,1);

        if(s+t>1.0)                    // cut'n fold the cube into a prism
        {
            s = 1.0 - s;
            t = 1.0 - t;
        }
        if(t+u>1.0)                    // cut'n fold the prism into a tetrahedron
        {
            double tmp = u;
            u = 1.0 - s - t;
            t = 1.0 - tmp;
        }
        else if(s+t+u>1.0)
        {
            double tmp = u;
            u = s + t + u - 1.0;
            s = 1 - t - tmp;
        }
        double a = 1-s-t-u;                    // a,s,t,u are the barycentric coordinates of the random point.

        coord_bar.push_back(a);
        coord_bar.push_back(s);
        coord_bar.push_back(t);
        coord_bar.push_back(u);

        sequence[i] = tet[0]*a + tet[3]*s + tet[6]*t + tet[9]*u;
        sequence[i+1] = tet[1]*a + tet[4]*s + tet[7]*t + tet[10]*u;
        sequence[i+2] = tet[2]*a + tet[5]*s + tet[8]*t + tet[11]*u;

        fileoutput << setprecision(8) << sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<"\n";
    }

    fileoutput.close();

    uint k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    //for(uint i = 12; i< 13; i+=4)
    {
        //cout<<"punto della sequenza "<<i<<"..."<<coord_bar[i]<<","<<coord_bar[i+1]<<","<<coord_bar[i+2]<<","<<coord_bar[i+3]<<endl;
        vector<double> subtet_cart;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];
        // a,s,t,u are the barycentric coordinates of the random point.
        //cout<<"(a,s,t,u)...("<<a<<","<<s<<","<<t<<","<<u<<")"<<endl;

        //subtet_bar[4]= a;
        //subtet_bar[5]= s;
        //subtet_bar[6]= t;
        //subtet_bar[7]= u;
        //invece che su un vertice il punto della sequenza lo facciamo giacere sulla faccia

        if(index_fixed_vertex==0)
        {
            subtet_bar[0]= 1;               // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= a;
            subtet_bar[5]= 0;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-a;

            subtet_bar[8]= a;
            subtet_bar[9]= 1-a;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= a;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-a;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,1,0,0) in coordinate baricentriche
            subtet_bar[1]= 1;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= s;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-s;

            subtet_bar[8]= 1-s;
            subtet_bar[9]= s;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= s;
            subtet_bar[14]= 1-s;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,1,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 1;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= 0;
            subtet_bar[6]= t;
            subtet_bar[7]= 1-t;

            subtet_bar[8]= 1-t;
            subtet_bar[9]= 0;
            subtet_bar[10]= t;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= 1-t;
            subtet_bar[14]= t;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,0,1) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 1;

            subtet_bar[4]= 0;
            subtet_bar[5]= 1-u;
            subtet_bar[6]= 0;
            subtet_bar[7]= u;

            subtet_bar[8]= 1-u;
            subtet_bar[9]= 0;
            subtet_bar[10]= 0;
            subtet_bar[11]= u;

            subtet_bar[12]= 0;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-u;
            subtet_bar[15]= u;
        }

        vert0[0] = tet[0]*subtet_bar[0] + tet[3]*subtet_bar[1] + tet[6]*subtet_bar[2] + tet[9]*subtet_bar[3];
        vert0[1] = tet[1]*subtet_bar[0] + tet[4]*subtet_bar[1] + tet[7]*subtet_bar[2] + tet[10]*subtet_bar[3];
        vert0[2] = tet[2]*subtet_bar[0] + tet[5]*subtet_bar[1] + tet[8]*subtet_bar[2] + tet[11]*subtet_bar[3];

        vert1[0] = tet[0]*subtet_bar[4] + tet[3]*subtet_bar[5] + tet[6]*subtet_bar[6] + tet[9]*subtet_bar[7];
        vert1[1] = tet[1]*subtet_bar[4] + tet[4]*subtet_bar[5] + tet[7]*subtet_bar[6] + tet[10]*subtet_bar[7];
        vert1[2] = tet[2]*subtet_bar[4] + tet[5]*subtet_bar[5] + tet[8]*subtet_bar[6] + tet[11]*subtet_bar[7];

        vert2[0]=tet[0]*subtet_bar[8] + tet[3]*subtet_bar[9] + tet[6]*subtet_bar[10] + tet[9]*subtet_bar[11];
        vert2[1]=tet[1]*subtet_bar[8] + tet[4]*subtet_bar[9] + tet[7]*subtet_bar[10] + tet[10]*subtet_bar[11];
        vert2[2]=tet[2]*subtet_bar[8] + tet[5]*subtet_bar[9] + tet[8]*subtet_bar[10] + tet[11]*subtet_bar[11];

        vert3[0]=tet[0]*subtet_bar[12] + tet[3]*subtet_bar[13] + tet[6]*subtet_bar[14] + tet[9]*subtet_bar[15];
        vert3[1]=tet[1]*subtet_bar[12] + tet[4]*subtet_bar[13] + tet[7]*subtet_bar[14] + tet[10]*subtet_bar[15];
        vert3[2]=tet[2]*subtet_bar[12] + tet[5]*subtet_bar[13] + tet[8]*subtet_bar[14] + tet[11]*subtet_bar[15];


        subtet_cart.insert(subtet_cart.end(), vert0.begin(),vert0.end());
        subtet_cart.insert(subtet_cart.end(), vert1.begin(),vert1.end());
        subtet_cart.insert(subtet_cart.end(), vert2.begin(),vert2.end());
        subtet_cart.insert(subtet_cart.end(), vert3.begin(),vert3.end());

        // Calcolo il volume del subtet in coordinate cartesiane: subtet_cart:
        volume_of_sub_tet[k] = volume_of_tet(vert0,vert1,vert2,vert3);

        /*
        cout<<"...subtet..."<<subtet_cart.size()<<endl;
        for(uint j=0;j<subtet_cart.size();j++)
            cout<<subtet_cart[j]<<endl;
        cout<<"#############"<<endl;*/

        //ora devo verificare quanti (e quali?) punti in coordinate cart che sono in sequence stanno dentro al tet subtet_cart
        //cout<<"TET: "<<endl<<subtet_cart[0]<<","<<subtet_cart[1]<<","<<subtet_cart[2]<<","<<endl<<subtet_cart[3]<<","<<subtet_cart[4]<<","<<subtet_cart[5]<<","<<endl<<subtet_cart[6]<<","<<subtet_cart[7]<<","<<subtet_cart[8]<<","<<endl<<subtet_cart[9]<<","<<subtet_cart[10]<<","<<subtet_cart[11]<<endl;
        for(uint j=0 ; j<sequence.size() ; j+=3)
        {
            //cout<<point_is_in_teth(subtet_cart, sequence[j], sequence[j+1], sequence[j+2])<<endl;
            how_many_points[k] += point_is_in_teth(subtet_cart, sequence[j], sequence[j+1], sequence[j+2]);
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;
        k++;
    }

    // ora si dovrebbe calcolare la discrepanza come sup: per ogni punto della sequenza che crea un subtet prendo il sup di:
    // (how_many_points[k] - num_sobol * volume_of_sub_tet):
    for(uint i = 0; i< how_many_points.size(); i++)
    {
        if(volume_of_sub_tet[i]!=0) //cubi degeneri
        {
            discrepancy.push_back( abs(how_many_points[i] - n* (volume_of_sub_tet[i]/vol_of_tet)));
            //discrepancy[i] = (how_many_points[i]-1) - n * volume_of_sub_tet[i];   // il -1 serve per eliminare dal conteggio il vertice
            //cout<<"discrepanza_sobol = "<<discrepancy[i]<<"...how_many_points[i] ="<<how_many_points[i]<<"...volume_of_sub_tet[i]="<<volume_of_sub_tet[i]<<endl;
        }
    }

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> discrepancy_on_tet_random_with_TURK(const vector<double> & tet, const uint & n, const uint & index_fixed_vertex)
{
    vector<double> discrepancy;

    vector<double> subtet_bar(16);
    subtet_bar[0]= 1;               // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
    subtet_bar[1]= 0;
    subtet_bar[2]= 0;
    subtet_bar[3]= 0;

    vector<double> volume_of_sub_tet(n);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    vector<uint> how_many_points(n);

    for(uint i=0;i<n;i++)
        how_many_points[i]=0;

    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

//cout<<"############### RANDOM SEQUENCE ON TET ##############"<<endl;
    vector<double> sequence(3*n);

    string filename = "prova_random_discrepancy.xyz";
    ofstream fileoutput;
    fileoutput.open ( filename.c_str ( ) );

    for(unsigned int i = 0; i < (n*3) ; i+=3)
    {
        double s = double_rand(0,1);
        double t = double_rand(0,1);
        double u = double_rand(0,1);

        t = sqrt(t);
        u = cbrt(u);

        double a = (1-t)*u;
        double b = (1-s)*t*u;
        double c = s*t*u;
        double d = 1-u;

        sequence[i] = tet[0]*d + tet[3]*a + tet[6]*b + tet[9]*c;
        sequence[i+1] = tet[1]*d + tet[4]*a + tet[7]*b + tet[10]*c;
        sequence[i+2] = tet[2]*d + tet[5]*a + tet[8]*b + tet[11]*c;

        coord_bar.push_back(d);
        coord_bar.push_back(a);
        coord_bar.push_back(b);
        coord_bar.push_back(c);

        fileoutput << setprecision(8) << sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<"\n";
    }

    fileoutput.close();

    uint k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    //for(uint i = 12; i< 13; i+=4)
    {
        //cout<<"punto della sequenza "<<i<<"..."<<coord_bar[i]<<","<<coord_bar[i+1]<<","<<coord_bar[i+2]<<","<<coord_bar[i+3]<<endl;
        vector<double> subtet_cart;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];
        // a,s,t,u are the barycentric coordinates of the random point.
        //cout<<"(a,s,t,u)...("<<a<<","<<s<<","<<t<<","<<u<<")"<<endl;

        //subtet_bar[4]= a;
        //subtet_bar[5]= s;
        //subtet_bar[6]= t;
        //subtet_bar[7]= u;
        //invece che su un vertice il punto della sequenza lo facciamo giacere sulla faccia

        if(index_fixed_vertex==0)
        {
            subtet_bar[0]= 1;               // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= a;
            subtet_bar[5]= 0;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-a;

            subtet_bar[8]= a;
            subtet_bar[9]= 1-a;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= a;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-a;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,1,0,0) in coordinate baricentriche
            subtet_bar[1]= 1;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= s;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-s;

            subtet_bar[8]= 1-s;
            subtet_bar[9]= s;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= s;
            subtet_bar[14]= 1-s;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,1,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 1;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= 0;
            subtet_bar[6]= t;
            subtet_bar[7]= 1-t;

            subtet_bar[8]= 1-t;
            subtet_bar[9]= 0;
            subtet_bar[10]= t;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= 1-t;
            subtet_bar[14]= t;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,0,1) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 1;

            subtet_bar[4]= 0;
            subtet_bar[5]= 1-u;
            subtet_bar[6]= 0;
            subtet_bar[7]= u;

            subtet_bar[8]= 1-u;
            subtet_bar[9]= 0;
            subtet_bar[10]= 0;
            subtet_bar[11]= u;

            subtet_bar[12]= 0;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-u;
            subtet_bar[15]= u;
        }

        vert0[0] = tet[0]*subtet_bar[0] + tet[3]*subtet_bar[1] + tet[6]*subtet_bar[2] + tet[9]*subtet_bar[3];
        vert0[1] = tet[1]*subtet_bar[0] + tet[4]*subtet_bar[1] + tet[7]*subtet_bar[2] + tet[10]*subtet_bar[3];
        vert0[2] = tet[2]*subtet_bar[0] + tet[5]*subtet_bar[1] + tet[8]*subtet_bar[2] + tet[11]*subtet_bar[3];

        vert1[0] = tet[0]*subtet_bar[4] + tet[3]*subtet_bar[5] + tet[6]*subtet_bar[6] + tet[9]*subtet_bar[7];
        vert1[1] = tet[1]*subtet_bar[4] + tet[4]*subtet_bar[5] + tet[7]*subtet_bar[6] + tet[10]*subtet_bar[7];
        vert1[2] = tet[2]*subtet_bar[4] + tet[5]*subtet_bar[5] + tet[8]*subtet_bar[6] + tet[11]*subtet_bar[7];

        vert2[0]=tet[0]*subtet_bar[8] + tet[3]*subtet_bar[9] + tet[6]*subtet_bar[10] + tet[9]*subtet_bar[11];
        vert2[1]=tet[1]*subtet_bar[8] + tet[4]*subtet_bar[9] + tet[7]*subtet_bar[10] + tet[10]*subtet_bar[11];
        vert2[2]=tet[2]*subtet_bar[8] + tet[5]*subtet_bar[9] + tet[8]*subtet_bar[10] + tet[11]*subtet_bar[11];

        vert3[0]=tet[0]*subtet_bar[12] + tet[3]*subtet_bar[13] + tet[6]*subtet_bar[14] + tet[9]*subtet_bar[15];
        vert3[1]=tet[1]*subtet_bar[12] + tet[4]*subtet_bar[13] + tet[7]*subtet_bar[14] + tet[10]*subtet_bar[15];
        vert3[2]=tet[2]*subtet_bar[12] + tet[5]*subtet_bar[13] + tet[8]*subtet_bar[14] + tet[11]*subtet_bar[15];


        subtet_cart.insert(subtet_cart.end(), vert0.begin(),vert0.end());
        subtet_cart.insert(subtet_cart.end(), vert1.begin(),vert1.end());
        subtet_cart.insert(subtet_cart.end(), vert2.begin(),vert2.end());
        subtet_cart.insert(subtet_cart.end(), vert3.begin(),vert3.end());

        // Calcolo il volume del subtet in coordinate cartesiane: subtet_cart:
        volume_of_sub_tet[k] = volume_of_tet(vert0,vert1,vert2,vert3);

        /*
        cout<<"...subtet..."<<subtet_cart.size()<<endl;
        for(uint j=0;j<subtet_cart.size();j++)
            cout<<subtet_cart[j]<<endl;
        cout<<"#############"<<endl;*/

        //ora devo verificare quanti (e quali?) punti in coordinate cart che sono in sequence stanno dentro al tet subtet_cart
        //cout<<"TET: "<<endl<<subtet_cart[0]<<","<<subtet_cart[1]<<","<<subtet_cart[2]<<","<<endl<<subtet_cart[3]<<","<<subtet_cart[4]<<","<<subtet_cart[5]<<","<<endl<<subtet_cart[6]<<","<<subtet_cart[7]<<","<<subtet_cart[8]<<","<<endl<<subtet_cart[9]<<","<<subtet_cart[10]<<","<<subtet_cart[11]<<endl;
        for(uint j=0 ; j<sequence.size() ; j+=3)
        {
            //cout<<point_is_in_teth(subtet_cart, sequence[j], sequence[j+1], sequence[j+2])<<endl;
            how_many_points[k] += point_is_in_teth(subtet_cart, sequence[j], sequence[j+1], sequence[j+2]);
        }
        //cout<<"Quanti punti stanno nel subtet "<<k<<"..."<<how_many_points[k]<<endl;
        k++;
    }

    // ora si dovrebbe calcolare la discrepanza come sup: per ogni punto della sequenza che crea un subtet prendo il sup di:
    // (how_many_points[k] - num_sobol * volume_of_sub_tet):
    for(uint i = 0; i< how_many_points.size(); i++)
    {
        if(volume_of_sub_tet[i]!=0) //cubi degeneri
        {
            discrepancy.push_back( abs(how_many_points[i] - n* (volume_of_sub_tet[i]/vol_of_tet)));
            //discrepancy[i] = (how_many_points[i]-1) - n * volume_of_sub_tet[i];   // il -1 serve per eliminare dal conteggio il vertice
            //cout<<"discrepanza_sobol = "<<discrepancy[i]<<"...how_many_points[i] ="<<how_many_points[i]<<"...volume_of_sub_tet[i]="<<volume_of_sub_tet[i]<<endl;
        }
    }

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> dispersion_on_tet_random_with_TURK(const vector<double> & tet, const uint & n)
{
    vector<double> dispersion;

    vector<vector<double>> distances(n);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);


    //cout<<"############### RANDOM SEQUENCE ON TET ##############"<<endl;
        vector<double> sequence(3*n);

        for(unsigned int i = 0; i < (n*3) ; i+=3)
        {
            double s = double_rand(0,1);
            double t = double_rand(0,1);
            double u = double_rand(0,1);

            t = sqrt(t);
            u = cbrt(u);

            double a = (1-t)*u;
            double b = (1-s)*t*u;
            double c = s*t*u;
            double d = 1-u;

            sequence[i] = tet[0]*d + tet[3]*a + tet[6]*b + tet[9]*c;
            sequence[i+1] = tet[1]*d + tet[4]*a + tet[7]*b + tet[10]*c;
            sequence[i+2] = tet[2]*d + tet[5]*a + tet[8]*b + tet[11]*c;

            //cout<<"SEQUENZA..."<< sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<endl;
        }

    uint k=0;
    for(uint i = 0; i< sequence.size(); i+=3)
    {
        for(uint j = 0; j< sequence.size(); j+=3)
        {
            if(i!=j)
            {
                distances.at(k).push_back(sqrt(pow(sequence.at(i)-sequence.at(j),2) +
                                               pow(sequence.at(i+1)-sequence.at(j+1),2) +
                                               pow(sequence.at(i+2)-sequence.at(j+2),2) ));
            }
        }
        k++;
    }

    // Dispersione:
    double minimum_distance=0;
    for(uint i = 0; i< n; i++)
    {
        minimum_distance = *min_element(distances.at(i).begin(),distances.at(i).end());
        dispersion.push_back(minimum_distance);
    }


    //for(uint i = 0; i< dispersion.size(); i++)
        //cout<<"dispersion..."<<dispersion[i]<<endl;

    return dispersion;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<vector<double>> discrepancy_on_tet_sobol2(const vector<double> & tet, const uint & n_sobol, const uint & index_fixed_vertex)
{
    vector<vector<double>> discrepancy(3);

    vector<double> subtet_bar1(16);
    vector<double> subtet_bar2(16);
    vector<double> subtet_bar3(16);

    vector<double> volume_of_sub_tet_1(n_sobol);
    vector<double> volume_of_sub_tet_2(n_sobol);
    vector<double> volume_of_sub_tet_3(n_sobol);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    vector<uint> how_many_points(n_sobol);

    for(uint i=0;i<n_sobol;i++)
        how_many_points[i]=0;

    vector<uint> how_many_points_1 = how_many_points;
    vector<uint> how_many_points_2 = how_many_points;
    vector<uint> how_many_points_3 = how_many_points;

    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

//cout<<"############### DIRECT SOBOL ON TET ##############"<<endl;
    vector<double> sequence(3*n_sobol);

# define DIM_MAX 3
    int dim_num = DIM_MAX;

    float r[DIM_MAX];

    int seed=0;
    int seed_in;
    int seed_out;

    vector<double> test;

    string filename = "prova_sobol_discrepancy.xyz";
    ofstream fileoutput;
    fileoutput.open ( filename.c_str ( ) );

    for ( unsigned int i = 0; i < (3*n_sobol); i+=3 )
    {
        seed_in = seed;
        i4_sobol ( dim_num, &seed, r );
        seed_out = seed;

        double s = r[0];
        double t = r[1];
        double u = r[2];

        if(s+t>1.0)                    // cut'n fold the cube into a prism
        {
            s = 1.0 - s;
            t = 1.0 - t;
        }

        if(t+u>1.0)                    // cut'n fold the prism into a tetrahedron
        {
            double tmp = u;
            u = 1.0 - s - t;
            t = 1.0 - tmp;
        }

        else if(s+t+u>1.0)
        {
            double tmp = u;
            u = s + t + u - 1.0;
            s = 1 - t - tmp;
        }

        double a = 1-s-t-u;                    // a,s,t,u are the barycentric coordinates of the random point.

        coord_bar.push_back(a);
        coord_bar.push_back(s);
        coord_bar.push_back(t);
        coord_bar.push_back(u);

        sequence[i] = tet[0]*a + tet[3]*s + tet[6]*t + tet[9]*u;
        sequence[i+1] = tet[1]*a + tet[4]*s + tet[7]*t + tet[10]*u;
        sequence[i+2] = tet[2]*a + tet[5]*s + tet[8]*t + tet[11]*u;

        fileoutput << setprecision(8) << sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<"\n";
    }

    fileoutput.close();

    uint k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    {
        vector<double> subtet_cart_1;
        vector<double> subtet_cart_2;
        vector<double> subtet_cart_3;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];

        if(index_fixed_vertex==0)
        {
            subtet_bar1[0]= 1;    subtet_bar2[0]= 1;    subtet_bar3[0]= 1;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= a;    subtet_bar2[8]= a;    subtet_bar3[8]= a;
            subtet_bar1[9]= 1-a;  subtet_bar2[9]= 1-a;  subtet_bar3[9]= 0;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 1-a;

            subtet_bar1[12]= a;   subtet_bar2[12]= a;   subtet_bar3[12]= a;
            subtet_bar1[13]= 0;   subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= 1-a; subtet_bar2[14]= 0;   subtet_bar3[14]= 1-a;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-a; subtet_bar3[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (0,1,0,0) in coordinate baricentriche
            subtet_bar1[1]= 1;    subtet_bar2[1]= 1;    subtet_bar3[1]= 1;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-s;  subtet_bar2[8]= 1-s;  subtet_bar3[8]= 0;
            subtet_bar1[9]= s;    subtet_bar2[9]= s;    subtet_bar3[9]= s;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 1-s;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= s;   subtet_bar2[13]= s;   subtet_bar3[13]= s;
            subtet_bar1[14]= 1-s; subtet_bar2[14]= 0;   subtet_bar3[14]= 1-s;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-s; subtet_bar3[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (0,0,1,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 1;    subtet_bar2[2]= 1;    subtet_bar3[2]= 1;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-t;  subtet_bar2[8]= 1-t;  subtet_bar3[8]= 0;
            subtet_bar1[9]= 0;    subtet_bar2[9]= 0;    subtet_bar3[9]= 1-t;
            subtet_bar1[10]= t;   subtet_bar2[10]= t;   subtet_bar3[10]= t;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 0;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= 1-t; subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= t;   subtet_bar2[14]= t;   subtet_bar3[14]= t;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-t; subtet_bar3[15]= 1-t;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (0,0,0,1) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 1;    subtet_bar2[3]= 1;    subtet_bar3[3]= 1;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-u;  subtet_bar2[8]= 1-u;  subtet_bar3[8]= 0;
            subtet_bar1[9]= 0;    subtet_bar2[9]= 0;    subtet_bar3[9]= 1-u;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= u;   subtet_bar2[11]= u;   subtet_bar3[11]= u;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= 1-u; subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= 0;   subtet_bar2[14]= 1-u; subtet_bar3[14]= 1-u;
            subtet_bar1[15]= u;   subtet_bar2[15]= u;   subtet_bar3[15]= u;
        }
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_1=vert0; vector<double> vert1_1=vert1; vector<double> vert2_1=vert2; vector<double> vert3_1=vert3;
        vert0_1[0] = tet[0]*subtet_bar1[0] + tet[3]*subtet_bar1[1] + tet[6]*subtet_bar1[2] + tet[9]*subtet_bar1[3];
        vert0_1[1] = tet[1]*subtet_bar1[0] + tet[4]*subtet_bar1[1] + tet[7]*subtet_bar1[2] + tet[10]*subtet_bar1[3];
        vert0_1[2] = tet[2]*subtet_bar1[0] + tet[5]*subtet_bar1[1] + tet[8]*subtet_bar1[2] + tet[11]*subtet_bar1[3];
        vert1_1[0] = tet[0]*subtet_bar1[4] + tet[3]*subtet_bar1[5] + tet[6]*subtet_bar1[6] + tet[9]*subtet_bar1[7];
        vert1_1[1] = tet[1]*subtet_bar1[4] + tet[4]*subtet_bar1[5] + tet[7]*subtet_bar1[6] + tet[10]*subtet_bar1[7];
        vert1_1[2] = tet[2]*subtet_bar1[4] + tet[5]*subtet_bar1[5] + tet[8]*subtet_bar1[6] + tet[11]*subtet_bar1[7];
        vert2_1[0] = tet[0]*subtet_bar1[8] + tet[3]*subtet_bar1[9] + tet[6]*subtet_bar1[10] + tet[9]*subtet_bar1[11];
        vert2_1[1] = tet[1]*subtet_bar1[8] + tet[4]*subtet_bar1[9] + tet[7]*subtet_bar1[10] + tet[10]*subtet_bar1[11];
        vert2_1[2] = tet[2]*subtet_bar1[8] + tet[5]*subtet_bar1[9] + tet[8]*subtet_bar1[10] + tet[11]*subtet_bar1[11];
        vert3_1[0] = tet[0]*subtet_bar1[12] + tet[3]*subtet_bar1[13] + tet[6]*subtet_bar1[14] + tet[9]*subtet_bar1[15];
        vert3_1[1] = tet[1]*subtet_bar1[12] + tet[4]*subtet_bar1[13] + tet[7]*subtet_bar1[14] + tet[10]*subtet_bar1[15];
        vert3_1[2] = tet[2]*subtet_bar1[12] + tet[5]*subtet_bar1[13] + tet[8]*subtet_bar1[14] + tet[11]*subtet_bar1[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_2=vert0; vector<double> vert1_2=vert1; vector<double> vert2_2=vert2; vector<double> vert3_2=vert3;
        vert0_2[0] = tet[0]*subtet_bar2[0] + tet[3]*subtet_bar2[1] + tet[6]*subtet_bar2[2] + tet[9]*subtet_bar2[3];
        vert0_2[1] = tet[1]*subtet_bar2[0] + tet[4]*subtet_bar2[1] + tet[7]*subtet_bar2[2] + tet[10]*subtet_bar2[3];
        vert0_2[2] = tet[2]*subtet_bar2[0] + tet[5]*subtet_bar2[1] + tet[8]*subtet_bar2[2] + tet[11]*subtet_bar2[3];
        vert1_2[0] = tet[0]*subtet_bar2[4] + tet[3]*subtet_bar2[5] + tet[6]*subtet_bar2[6] + tet[9]*subtet_bar2[7];
        vert1_2[1] = tet[1]*subtet_bar2[4] + tet[4]*subtet_bar2[5] + tet[7]*subtet_bar2[6] + tet[10]*subtet_bar2[7];
        vert1_2[2] = tet[2]*subtet_bar2[4] + tet[5]*subtet_bar2[5] + tet[8]*subtet_bar2[6] + tet[11]*subtet_bar2[7];
        vert2_2[0] = tet[0]*subtet_bar2[8] + tet[3]*subtet_bar2[9] + tet[6]*subtet_bar2[10] + tet[9]*subtet_bar2[11];
        vert2_2[1] = tet[1]*subtet_bar2[8] + tet[4]*subtet_bar2[9] + tet[7]*subtet_bar2[10] + tet[10]*subtet_bar2[11];
        vert2_2[2] = tet[2]*subtet_bar2[8] + tet[5]*subtet_bar2[9] + tet[8]*subtet_bar2[10] + tet[11]*subtet_bar2[11];
        vert3_2[0] = tet[0]*subtet_bar2[12] + tet[3]*subtet_bar2[13] + tet[6]*subtet_bar2[14] + tet[9]*subtet_bar2[15];
        vert3_2[1] = tet[1]*subtet_bar2[12] + tet[4]*subtet_bar2[13] + tet[7]*subtet_bar2[14] + tet[10]*subtet_bar2[15];
        vert3_2[2] = tet[2]*subtet_bar2[12] + tet[5]*subtet_bar2[13] + tet[8]*subtet_bar2[14] + tet[11]*subtet_bar2[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_3=vert0; vector<double> vert1_3=vert1; vector<double> vert2_3=vert2; vector<double> vert3_3=vert3;
        vert0_3[0] = tet[0]*subtet_bar3[0] + tet[3]*subtet_bar3[1] + tet[6]*subtet_bar3[2] + tet[9]*subtet_bar3[3];
        vert0_3[1] = tet[1]*subtet_bar3[0] + tet[4]*subtet_bar3[1] + tet[7]*subtet_bar3[2] + tet[10]*subtet_bar3[3];
        vert0_3[2] = tet[2]*subtet_bar3[0] + tet[5]*subtet_bar3[1] + tet[8]*subtet_bar3[2] + tet[11]*subtet_bar3[3];
        vert1_3[0] = tet[0]*subtet_bar3[4] + tet[3]*subtet_bar3[5] + tet[6]*subtet_bar3[6] + tet[9]*subtet_bar3[7];
        vert1_3[1] = tet[1]*subtet_bar3[4] + tet[4]*subtet_bar3[5] + tet[7]*subtet_bar3[6] + tet[10]*subtet_bar3[7];
        vert1_3[2] = tet[2]*subtet_bar3[4] + tet[5]*subtet_bar3[5] + tet[8]*subtet_bar3[6] + tet[11]*subtet_bar3[7];
        vert2_3[0] = tet[0]*subtet_bar3[8] + tet[3]*subtet_bar3[9] + tet[6]*subtet_bar3[10] + tet[9]*subtet_bar3[11];
        vert2_3[1] = tet[1]*subtet_bar3[8] + tet[4]*subtet_bar3[9] + tet[7]*subtet_bar3[10] + tet[10]*subtet_bar3[11];
        vert2_3[2] = tet[2]*subtet_bar3[8] + tet[5]*subtet_bar3[9] + tet[8]*subtet_bar3[10] + tet[11]*subtet_bar3[11];
        vert3_3[0] = tet[0]*subtet_bar3[12] + tet[3]*subtet_bar3[13] + tet[6]*subtet_bar3[14] + tet[9]*subtet_bar3[15];
        vert3_3[1] = tet[1]*subtet_bar3[12] + tet[4]*subtet_bar3[13] + tet[7]*subtet_bar3[14] + tet[10]*subtet_bar3[15];
        vert3_3[2] = tet[2]*subtet_bar3[12] + tet[5]*subtet_bar3[13] + tet[8]*subtet_bar3[14] + tet[11]*subtet_bar3[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

        subtet_cart_1.insert(subtet_cart_1.end(), vert0_1.begin(),vert0_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert1_1.begin(),vert1_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert2_1.begin(),vert2_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert3_1.begin(),vert3_1.end());
        // //////////////////////////////////////////////////////////////////////
        subtet_cart_2.insert(subtet_cart_2.end(), vert0_2.begin(),vert0_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert1_2.begin(),vert1_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert2_2.begin(),vert2_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert3_2.begin(),vert3_2.end());
        // ///////////////////////////////////////////////////////////////////////
        subtet_cart_3.insert(subtet_cart_3.end(), vert0_3.begin(),vert0_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert1_3.begin(),vert1_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert2_3.begin(),vert2_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert3_3.begin(),vert3_3.end());

        // Calcolo il volume del subtet in coordinate cartesiane: subtet_cart:
        volume_of_sub_tet_1[k] = volume_of_tet(vert0_1,vert1_1,vert2_1,vert3_1);
        volume_of_sub_tet_2[k] = volume_of_tet(vert0_2,vert1_2,vert2_2,vert3_2);
        volume_of_sub_tet_3[k] = volume_of_tet(vert0_3,vert1_3,vert2_3,vert3_3);

        for(uint j=0 ; j<sequence.size() ; j+=3)
        {
            how_many_points_1[k] += point_is_in_teth(subtet_cart_1, sequence[j], sequence[j+1], sequence[j+2]);
            how_many_points_2[k] += point_is_in_teth(subtet_cart_2, sequence[j], sequence[j+1], sequence[j+2]);
            how_many_points_3[k] += point_is_in_teth(subtet_cart_3, sequence[j], sequence[j+1], sequence[j+2]);
        }
        k++;
    }

    for(uint i = 0; i< how_many_points_1.size(); i++)
   {
        if(volume_of_sub_tet_1[i]!=0) //cubi degeneri
        {
           discrepancy.at(0).push_back(abs(how_many_points_1[i] - n_sobol * (volume_of_sub_tet_1[i]/vol_of_tet)));
        }
        if(volume_of_sub_tet_2[i]!=0) //cubi degeneri
        {
           discrepancy.at(1).push_back(abs(how_many_points_2[i] - n_sobol * (volume_of_sub_tet_2[i]/vol_of_tet)));
        }
        if(volume_of_sub_tet_3[i]!=0) //cubi degeneri
        {
           discrepancy.at(2).push_back(abs(how_many_points_3[i] - n_sobol * (volume_of_sub_tet_3[i]/vol_of_tet)));
        }

           //cout<<"discrepanza_sobol 1 : "<<discrepancy.at(0)[i]<<"...how_many_points_1[i] ="<<how_many_points_1[i]<<"...volume_of_sub_tet_1[i]="<<volume_of_sub_tet_1[i]<<endl;
           //cout<<"discrepanza_sobol 2 : "<<discrepancy.at(1)[i]<<"...how_many_points_2[i] ="<<how_many_points_2[i]<<"...volume_of_sub_tet_2[i]="<<volume_of_sub_tet_2[i]<<endl;
           //cout<<"discrepanza_sobol 3 : "<<discrepancy.at(2)[i]<<"...how_many_points_3[i] ="<<how_many_points_3[i]<<"...volume_of_sub_tet_3[i]="<<volume_of_sub_tet_3[i]<<endl;
    }

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<vector<double>> discrepancy_on_tet_sobol_with_TURK_point_is_vertex(const vector<double> & tet, const uint & n_sobol, const uint & index_fixed_vertex)
{
    vector<vector<double>> discrepancy(3);

    vector<double> subtet_bar1(16);
    vector<double> subtet_bar2(16);
    vector<double> subtet_bar3(16);

    vector<double> volume_of_sub_tet_1(n_sobol);
    vector<double> volume_of_sub_tet_2(n_sobol);
    vector<double> volume_of_sub_tet_3(n_sobol);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    vector<uint> how_many_points(n_sobol);

    for(uint i=0;i<n_sobol;i++)
        how_many_points[i]=0;

    vector<uint> how_many_points_1 = how_many_points;
    vector<uint> how_many_points_2 = how_many_points;
    vector<uint> how_many_points_3 = how_many_points;

    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

//cout<<"############### DIRECT SOBOL ON TET ##############"<<endl;
    vector<double> sequence(3*n_sobol);

# define DIM_MAX 3
    int dim_num = DIM_MAX;

    float r[DIM_MAX];

    int seed=0;
    int seed_in;
    int seed_out;

    vector<double> test;

    string filename = "prova_sobol_discrepancy.xyz";
    ofstream fileoutput;
    fileoutput.open ( filename.c_str ( ) );

    for ( unsigned int i = 0; i < (3*n_sobol); i+=3 )
    {
        seed_in = seed;
        i4_sobol ( dim_num, &seed, r );
        seed_out = seed;

        double s = r[0];
        double t = r[1];
        double u = r[2];

        t = sqrt(t);
        u = cbrt(u);

        double a = (1-t)*u;
        double b = (1-s)*t*u;
        double c = s*t*u;
        double d = 1-u;

        sequence[i] = tet[0]*d + tet[3]*a + tet[6]*b + tet[9]*c;
        sequence[i+1] = tet[1]*d + tet[4]*a + tet[7]*b + tet[10]*c;
        sequence[i+2] = tet[2]*d + tet[5]*a + tet[8]*b + tet[11]*c;

        coord_bar.push_back(d);
        coord_bar.push_back(a);
        coord_bar.push_back(b);
        coord_bar.push_back(c);

        fileoutput << setprecision(8) << sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<"\n";
    }

    fileoutput.close();

    uint k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    {
        vector<double> subtet_cart_1;
        vector<double> subtet_cart_2;
        vector<double> subtet_cart_3;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];

        if(index_fixed_vertex==0)
        {
            subtet_bar1[0]= 1;    subtet_bar2[0]= 1;    subtet_bar3[0]= 1;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= a;    subtet_bar2[8]= a;    subtet_bar3[8]= a;
            subtet_bar1[9]= 1-a;  subtet_bar2[9]= 1-a;  subtet_bar3[9]= 0;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 1-a;

            subtet_bar1[12]= a;   subtet_bar2[12]= a;   subtet_bar3[12]= a;
            subtet_bar1[13]= 0;   subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= 1-a; subtet_bar2[14]= 0;   subtet_bar3[14]= 1-a;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-a; subtet_bar3[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 1;    subtet_bar2[1]= 1;    subtet_bar3[1]= 1;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-s;  subtet_bar2[8]= 1-s;  subtet_bar3[8]= 0;
            subtet_bar1[9]= s;    subtet_bar2[9]= s;    subtet_bar3[9]= s;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 1-s;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= s;   subtet_bar2[13]= s;   subtet_bar3[13]= s;
            subtet_bar1[14]= 1-s; subtet_bar2[14]= 0;   subtet_bar3[14]= 1-s;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-s; subtet_bar3[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 1;    subtet_bar2[2]= 1;    subtet_bar3[2]= 1;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-t;  subtet_bar2[8]= 1-t;  subtet_bar3[8]= 0;
            subtet_bar1[9]= 0;    subtet_bar2[9]= 0;    subtet_bar3[9]= 1-t;
            subtet_bar1[10]= t;   subtet_bar2[10]= t;   subtet_bar3[10]= t;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 0;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= 1-t; subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= t;   subtet_bar2[14]= t;   subtet_bar3[14]= t;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-t; subtet_bar3[15]= 1-t;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 1;    subtet_bar2[3]= 1;    subtet_bar3[3]= 1;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-u;  subtet_bar2[8]= 1-u;  subtet_bar3[8]= 0;
            subtet_bar1[9]= 0;    subtet_bar2[9]= 0;    subtet_bar3[9]= 1-u;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= u;   subtet_bar2[11]= u;   subtet_bar3[11]= u;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= 1-u; subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= 0;   subtet_bar2[14]= 1-u; subtet_bar3[14]= 1-u;
            subtet_bar1[15]= u;   subtet_bar2[15]= u;   subtet_bar3[15]= u;
        }
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_1=vert0; vector<double> vert1_1=vert1; vector<double> vert2_1=vert2; vector<double> vert3_1=vert3;
        vert0_1[0] = tet[0]*subtet_bar1[0] + tet[3]*subtet_bar1[1] + tet[6]*subtet_bar1[2] + tet[9]*subtet_bar1[3];
        vert0_1[1] = tet[1]*subtet_bar1[0] + tet[4]*subtet_bar1[1] + tet[7]*subtet_bar1[2] + tet[10]*subtet_bar1[3];
        vert0_1[2] = tet[2]*subtet_bar1[0] + tet[5]*subtet_bar1[1] + tet[8]*subtet_bar1[2] + tet[11]*subtet_bar1[3];
        vert1_1[0] = tet[0]*subtet_bar1[4] + tet[3]*subtet_bar1[5] + tet[6]*subtet_bar1[6] + tet[9]*subtet_bar1[7];
        vert1_1[1] = tet[1]*subtet_bar1[4] + tet[4]*subtet_bar1[5] + tet[7]*subtet_bar1[6] + tet[10]*subtet_bar1[7];
        vert1_1[2] = tet[2]*subtet_bar1[4] + tet[5]*subtet_bar1[5] + tet[8]*subtet_bar1[6] + tet[11]*subtet_bar1[7];
        vert2_1[0] = tet[0]*subtet_bar1[8] + tet[3]*subtet_bar1[9] + tet[6]*subtet_bar1[10] + tet[9]*subtet_bar1[11];
        vert2_1[1] = tet[1]*subtet_bar1[8] + tet[4]*subtet_bar1[9] + tet[7]*subtet_bar1[10] + tet[10]*subtet_bar1[11];
        vert2_1[2] = tet[2]*subtet_bar1[8] + tet[5]*subtet_bar1[9] + tet[8]*subtet_bar1[10] + tet[11]*subtet_bar1[11];
        vert3_1[0] = tet[0]*subtet_bar1[12] + tet[3]*subtet_bar1[13] + tet[6]*subtet_bar1[14] + tet[9]*subtet_bar1[15];
        vert3_1[1] = tet[1]*subtet_bar1[12] + tet[4]*subtet_bar1[13] + tet[7]*subtet_bar1[14] + tet[10]*subtet_bar1[15];
        vert3_1[2] = tet[2]*subtet_bar1[12] + tet[5]*subtet_bar1[13] + tet[8]*subtet_bar1[14] + tet[11]*subtet_bar1[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_2=vert0; vector<double> vert1_2=vert1; vector<double> vert2_2=vert2; vector<double> vert3_2=vert3;
        vert0_2[0] = tet[0]*subtet_bar2[0] + tet[3]*subtet_bar2[1] + tet[6]*subtet_bar2[2] + tet[9]*subtet_bar2[3];
        vert0_2[1] = tet[1]*subtet_bar2[0] + tet[4]*subtet_bar2[1] + tet[7]*subtet_bar2[2] + tet[10]*subtet_bar2[3];
        vert0_2[2] = tet[2]*subtet_bar2[0] + tet[5]*subtet_bar2[1] + tet[8]*subtet_bar2[2] + tet[11]*subtet_bar2[3];
        vert1_2[0] = tet[0]*subtet_bar2[4] + tet[3]*subtet_bar2[5] + tet[6]*subtet_bar2[6] + tet[9]*subtet_bar2[7];
        vert1_2[1] = tet[1]*subtet_bar2[4] + tet[4]*subtet_bar2[5] + tet[7]*subtet_bar2[6] + tet[10]*subtet_bar2[7];
        vert1_2[2] = tet[2]*subtet_bar2[4] + tet[5]*subtet_bar2[5] + tet[8]*subtet_bar2[6] + tet[11]*subtet_bar2[7];
        vert2_2[0] = tet[0]*subtet_bar2[8] + tet[3]*subtet_bar2[9] + tet[6]*subtet_bar2[10] + tet[9]*subtet_bar2[11];
        vert2_2[1] = tet[1]*subtet_bar2[8] + tet[4]*subtet_bar2[9] + tet[7]*subtet_bar2[10] + tet[10]*subtet_bar2[11];
        vert2_2[2] = tet[2]*subtet_bar2[8] + tet[5]*subtet_bar2[9] + tet[8]*subtet_bar2[10] + tet[11]*subtet_bar2[11];
        vert3_2[0] = tet[0]*subtet_bar2[12] + tet[3]*subtet_bar2[13] + tet[6]*subtet_bar2[14] + tet[9]*subtet_bar2[15];
        vert3_2[1] = tet[1]*subtet_bar2[12] + tet[4]*subtet_bar2[13] + tet[7]*subtet_bar2[14] + tet[10]*subtet_bar2[15];
        vert3_2[2] = tet[2]*subtet_bar2[12] + tet[5]*subtet_bar2[13] + tet[8]*subtet_bar2[14] + tet[11]*subtet_bar2[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_3=vert0; vector<double> vert1_3=vert1; vector<double> vert2_3=vert2; vector<double> vert3_3=vert3;
        vert0_3[0] = tet[0]*subtet_bar3[0] + tet[3]*subtet_bar3[1] + tet[6]*subtet_bar3[2] + tet[9]*subtet_bar3[3];
        vert0_3[1] = tet[1]*subtet_bar3[0] + tet[4]*subtet_bar3[1] + tet[7]*subtet_bar3[2] + tet[10]*subtet_bar3[3];
        vert0_3[2] = tet[2]*subtet_bar3[0] + tet[5]*subtet_bar3[1] + tet[8]*subtet_bar3[2] + tet[11]*subtet_bar3[3];
        vert1_3[0] = tet[0]*subtet_bar3[4] + tet[3]*subtet_bar3[5] + tet[6]*subtet_bar3[6] + tet[9]*subtet_bar3[7];
        vert1_3[1] = tet[1]*subtet_bar3[4] + tet[4]*subtet_bar3[5] + tet[7]*subtet_bar3[6] + tet[10]*subtet_bar3[7];
        vert1_3[2] = tet[2]*subtet_bar3[4] + tet[5]*subtet_bar3[5] + tet[8]*subtet_bar3[6] + tet[11]*subtet_bar3[7];
        vert2_3[0] = tet[0]*subtet_bar3[8] + tet[3]*subtet_bar3[9] + tet[6]*subtet_bar3[10] + tet[9]*subtet_bar3[11];
        vert2_3[1] = tet[1]*subtet_bar3[8] + tet[4]*subtet_bar3[9] + tet[7]*subtet_bar3[10] + tet[10]*subtet_bar3[11];
        vert2_3[2] = tet[2]*subtet_bar3[8] + tet[5]*subtet_bar3[9] + tet[8]*subtet_bar3[10] + tet[11]*subtet_bar3[11];
        vert3_3[0] = tet[0]*subtet_bar3[12] + tet[3]*subtet_bar3[13] + tet[6]*subtet_bar3[14] + tet[9]*subtet_bar3[15];
        vert3_3[1] = tet[1]*subtet_bar3[12] + tet[4]*subtet_bar3[13] + tet[7]*subtet_bar3[14] + tet[10]*subtet_bar3[15];
        vert3_3[2] = tet[2]*subtet_bar3[12] + tet[5]*subtet_bar3[13] + tet[8]*subtet_bar3[14] + tet[11]*subtet_bar3[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

        subtet_cart_1.insert(subtet_cart_1.end(), vert0_1.begin(),vert0_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert1_1.begin(),vert1_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert2_1.begin(),vert2_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert3_1.begin(),vert3_1.end());
        // //////////////////////////////////////////////////////////////////////
        subtet_cart_2.insert(subtet_cart_2.end(), vert0_2.begin(),vert0_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert1_2.begin(),vert1_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert2_2.begin(),vert2_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert3_2.begin(),vert3_2.end());
        // ///////////////////////////////////////////////////////////////////////
        subtet_cart_3.insert(subtet_cart_3.end(), vert0_3.begin(),vert0_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert1_3.begin(),vert1_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert2_3.begin(),vert2_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert3_3.begin(),vert3_3.end());

        // Calcolo il volume del subtet in coordinate cartesiane: subtet_cart:
        volume_of_sub_tet_1[k] = volume_of_tet(vert0_1,vert1_1,vert2_1,vert3_1);
        volume_of_sub_tet_2[k] = volume_of_tet(vert0_2,vert1_2,vert2_2,vert3_2);
        volume_of_sub_tet_3[k] = volume_of_tet(vert0_3,vert1_3,vert2_3,vert3_3);

        for(uint j=0 ; j<sequence.size() ; j+=3)
        {
            how_many_points_1[k] += point_is_in_teth(subtet_cart_1, sequence[j], sequence[j+1], sequence[j+2]);
            how_many_points_2[k] += point_is_in_teth(subtet_cart_2, sequence[j], sequence[j+1], sequence[j+2]);
            how_many_points_3[k] += point_is_in_teth(subtet_cart_3, sequence[j], sequence[j+1], sequence[j+2]);
        }
        k++;
    }

    for(uint i = 0; i< how_many_points_1.size(); i++)
   {
        if(volume_of_sub_tet_1[i]!=0) //cubi degeneri
        {
           discrepancy.at(0).push_back(abs(how_many_points_1[i] - n_sobol * (volume_of_sub_tet_1[i]/vol_of_tet)));
        }
        if(volume_of_sub_tet_2[i]!=0) //cubi degeneri
        {
           discrepancy.at(1).push_back(abs(how_many_points_2[i] - n_sobol * (volume_of_sub_tet_2[i]/vol_of_tet)));
        }
        if(volume_of_sub_tet_3[i]!=0) //cubi degeneri
        {
           discrepancy.at(2).push_back(abs(how_many_points_3[i] - n_sobol * (volume_of_sub_tet_3[i]/vol_of_tet)));
        }

           //cout<<"discrepanza_sobol 1 : "<<discrepancy.at(0)[i]<<"...how_many_points_1[i] ="<<how_many_points_1[i]<<"...volume_of_sub_tet_1[i]="<<volume_of_sub_tet_1[i]<<endl;
           //cout<<"discrepanza_sobol 2 : "<<discrepancy.at(1)[i]<<"...how_many_points_2[i] ="<<how_many_points_2[i]<<"...volume_of_sub_tet_2[i]="<<volume_of_sub_tet_2[i]<<endl;
           //cout<<"discrepanza_sobol 3 : "<<discrepancy.at(2)[i]<<"...how_many_points_3[i] ="<<how_many_points_3[i]<<"...volume_of_sub_tet_3[i]="<<volume_of_sub_tet_3[i]<<endl;
    }

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<vector<double>> discrepancy_on_tet_GR2(const vector<double> & tet, const uint & n_GR, const uint & index_fixed_vertex)
{
    vector<vector<double>> discrepancy(3);

    vector<double> subtet_bar1(16);
    vector<double> subtet_bar2(16);
    vector<double> subtet_bar3(16);

    vector<double> volume_of_sub_tet_1(n_GR);
    vector<double> volume_of_sub_tet_2(n_GR);
    vector<double> volume_of_sub_tet_3(n_GR);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    vector<uint> how_many_points(n_GR);

    for(uint i=0;i<n_GR;i++)
        how_many_points[i]=0;

    vector<uint> how_many_points_1 = how_many_points;
    vector<uint> how_many_points_2 = how_many_points;
    vector<uint> how_many_points_3 = how_many_points;

    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

    //cout<<"############### GOLDEN RATIO ON TET ##############"<<endl;
        vector<double> sequence(3*n_GR);

    # define DIM_MAX 3
        int dim_num = DIM_MAX;

        float r[DIM_MAX];

        int seed=0;
        int seed_in;
        int seed_out;

        vector<double> test;

        vector<double> x(n_GR);
        vector<double> y(n_GR);
        vector<double> z(n_GR);

        string filename = "prova_GR_discrepancy.xyz";
        ofstream fileoutput;
        fileoutput.open ( filename.c_str ( ) );

        double g = 1.22074408460575947536;
        double a1 = 1.0/g;
        double a2 = 1.0/(g*g);
        double a3 = 1.0/(g*g*g);

        for(uint i=0; i<n_GR;i++)
        {
            x[i] = std::fmod((0.5+a1*i),1);
            y[i] = std::fmod((0.5+a2*i),1);
            z[i] = std::fmod((0.5+a3*i),1);
        }

        uint npunti=0;
        uint k=0;
        for ( unsigned int i = 0; i < 3*n_GR; i+=3 )
        {
            double s = x[k];
            double t = y[k];
            double u = z[k];

            if(s+t>1.0)                    // cut'n fold the cube into a prism
            {
                s = 1.0 - s;
                t = 1.0 - t;
            }

            if(t+u>1.0)                    // cut'n fold the prism into a tetrahedron
            {
                double tmp = u;
                u = 1.0 - s - t;
                t = 1.0 - tmp;
            }

            else if(s+t+u>1.0)
            {
                double tmp = u;
                u = s + t + u - 1.0;
                s = 1 - t - tmp;
            }

            double a = 1-s-t-u;                    // a,s,t,u are the barycentric coordinates of the random point.

            coord_bar.push_back(a);
            coord_bar.push_back(s);
            coord_bar.push_back(t);
            coord_bar.push_back(u);

            sequence[i] = tet[0]*a + tet[3]*s + tet[6]*t + tet[9]*u;
            sequence[i+1] = tet[1]*a + tet[4]*s + tet[7]*t + tet[10]*u;
            sequence[i+2] = tet[2]*a + tet[5]*s + tet[8]*t + tet[11]*u;

            //npunti+= point_is_in_teth(tet, ret[i], ret[i+1],ret[i+2]);

            fileoutput << setprecision(8) << sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<"\n";

            k++;
        }

        fileoutput.close();

    k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    {
        vector<double> subtet_cart_1;
        vector<double> subtet_cart_2;
        vector<double> subtet_cart_3;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];

        if(index_fixed_vertex==0)
        {
            subtet_bar1[0]= 1;    subtet_bar2[0]= 1;    subtet_bar3[0]= 1;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= a;    subtet_bar2[8]= a;    subtet_bar3[8]= a;
            subtet_bar1[9]= 1-a;  subtet_bar2[9]= 1-a;  subtet_bar3[9]= 0;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 1-a;

            subtet_bar1[12]= a;   subtet_bar2[12]= a;   subtet_bar3[12]= a;
            subtet_bar1[13]= 0;   subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= 1-a; subtet_bar2[14]= 0;   subtet_bar3[14]= 1-a;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-a; subtet_bar3[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 1;    subtet_bar2[1]= 1;    subtet_bar3[1]= 1;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-s;  subtet_bar2[8]= 1-s;  subtet_bar3[8]= 0;
            subtet_bar1[9]= s;    subtet_bar2[9]= s;    subtet_bar3[9]= s;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 1-s;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= s;   subtet_bar2[13]= s;   subtet_bar3[13]= s;
            subtet_bar1[14]= 1-s; subtet_bar2[14]= 0;   subtet_bar3[14]= 1-s;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-s; subtet_bar3[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 1;    subtet_bar2[2]= 1;    subtet_bar3[2]= 1;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-t;  subtet_bar2[8]= 1-t;  subtet_bar3[8]= 0;
            subtet_bar1[9]= 0;    subtet_bar2[9]= 0;    subtet_bar3[9]= 1-t;
            subtet_bar1[10]= t;   subtet_bar2[10]= t;   subtet_bar3[10]= t;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 0;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= 1-t; subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= t;   subtet_bar2[14]= t;   subtet_bar3[14]= t;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-t; subtet_bar3[15]= 1-t;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 1;    subtet_bar2[3]= 1;    subtet_bar3[3]= 1;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-u;  subtet_bar2[8]= 1-u;  subtet_bar3[8]= 0;
            subtet_bar1[9]= 0;    subtet_bar2[9]= 0;    subtet_bar3[9]= 1-u;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= u;   subtet_bar2[11]= u;   subtet_bar3[11]= u;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= 1-u; subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= 0;   subtet_bar2[14]= 1-u; subtet_bar3[14]= 1-u;
            subtet_bar1[15]= u;   subtet_bar2[15]= u;   subtet_bar3[15]= u;
        }
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_1=vert0; vector<double> vert1_1=vert1; vector<double> vert2_1=vert2; vector<double> vert3_1=vert3;
        vert0_1[0] = tet[0]*subtet_bar1[0] + tet[3]*subtet_bar1[1] + tet[6]*subtet_bar1[2] + tet[9]*subtet_bar1[3];
        vert0_1[1] = tet[1]*subtet_bar1[0] + tet[4]*subtet_bar1[1] + tet[7]*subtet_bar1[2] + tet[10]*subtet_bar1[3];
        vert0_1[2] = tet[2]*subtet_bar1[0] + tet[5]*subtet_bar1[1] + tet[8]*subtet_bar1[2] + tet[11]*subtet_bar1[3];
        vert1_1[0] = tet[0]*subtet_bar1[4] + tet[3]*subtet_bar1[5] + tet[6]*subtet_bar1[6] + tet[9]*subtet_bar1[7];
        vert1_1[1] = tet[1]*subtet_bar1[4] + tet[4]*subtet_bar1[5] + tet[7]*subtet_bar1[6] + tet[10]*subtet_bar1[7];
        vert1_1[2] = tet[2]*subtet_bar1[4] + tet[5]*subtet_bar1[5] + tet[8]*subtet_bar1[6] + tet[11]*subtet_bar1[7];
        vert2_1[0] = tet[0]*subtet_bar1[8] + tet[3]*subtet_bar1[9] + tet[6]*subtet_bar1[10] + tet[9]*subtet_bar1[11];
        vert2_1[1] = tet[1]*subtet_bar1[8] + tet[4]*subtet_bar1[9] + tet[7]*subtet_bar1[10] + tet[10]*subtet_bar1[11];
        vert2_1[2] = tet[2]*subtet_bar1[8] + tet[5]*subtet_bar1[9] + tet[8]*subtet_bar1[10] + tet[11]*subtet_bar1[11];
        vert3_1[0] = tet[0]*subtet_bar1[12] + tet[3]*subtet_bar1[13] + tet[6]*subtet_bar1[14] + tet[9]*subtet_bar1[15];
        vert3_1[1] = tet[1]*subtet_bar1[12] + tet[4]*subtet_bar1[13] + tet[7]*subtet_bar1[14] + tet[10]*subtet_bar1[15];
        vert3_1[2] = tet[2]*subtet_bar1[12] + tet[5]*subtet_bar1[13] + tet[8]*subtet_bar1[14] + tet[11]*subtet_bar1[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_2=vert0; vector<double> vert1_2=vert1; vector<double> vert2_2=vert2; vector<double> vert3_2=vert3;
        vert0_2[0] = tet[0]*subtet_bar2[0] + tet[3]*subtet_bar2[1] + tet[6]*subtet_bar2[2] + tet[9]*subtet_bar2[3];
        vert0_2[1] = tet[1]*subtet_bar2[0] + tet[4]*subtet_bar2[1] + tet[7]*subtet_bar2[2] + tet[10]*subtet_bar2[3];
        vert0_2[2] = tet[2]*subtet_bar2[0] + tet[5]*subtet_bar2[1] + tet[8]*subtet_bar2[2] + tet[11]*subtet_bar2[3];
        vert1_2[0] = tet[0]*subtet_bar2[4] + tet[3]*subtet_bar2[5] + tet[6]*subtet_bar2[6] + tet[9]*subtet_bar2[7];
        vert1_2[1] = tet[1]*subtet_bar2[4] + tet[4]*subtet_bar2[5] + tet[7]*subtet_bar2[6] + tet[10]*subtet_bar2[7];
        vert1_2[2] = tet[2]*subtet_bar2[4] + tet[5]*subtet_bar2[5] + tet[8]*subtet_bar2[6] + tet[11]*subtet_bar2[7];
        vert2_2[0] = tet[0]*subtet_bar2[8] + tet[3]*subtet_bar2[9] + tet[6]*subtet_bar2[10] + tet[9]*subtet_bar2[11];
        vert2_2[1] = tet[1]*subtet_bar2[8] + tet[4]*subtet_bar2[9] + tet[7]*subtet_bar2[10] + tet[10]*subtet_bar2[11];
        vert2_2[2] = tet[2]*subtet_bar2[8] + tet[5]*subtet_bar2[9] + tet[8]*subtet_bar2[10] + tet[11]*subtet_bar2[11];
        vert3_2[0] = tet[0]*subtet_bar2[12] + tet[3]*subtet_bar2[13] + tet[6]*subtet_bar2[14] + tet[9]*subtet_bar2[15];
        vert3_2[1] = tet[1]*subtet_bar2[12] + tet[4]*subtet_bar2[13] + tet[7]*subtet_bar2[14] + tet[10]*subtet_bar2[15];
        vert3_2[2] = tet[2]*subtet_bar2[12] + tet[5]*subtet_bar2[13] + tet[8]*subtet_bar2[14] + tet[11]*subtet_bar2[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_3=vert0; vector<double> vert1_3=vert1; vector<double> vert2_3=vert2; vector<double> vert3_3=vert3;
        vert0_3[0] = tet[0]*subtet_bar3[0] + tet[3]*subtet_bar3[1] + tet[6]*subtet_bar3[2] + tet[9]*subtet_bar3[3];
        vert0_3[1] = tet[1]*subtet_bar3[0] + tet[4]*subtet_bar3[1] + tet[7]*subtet_bar3[2] + tet[10]*subtet_bar3[3];
        vert0_3[2] = tet[2]*subtet_bar3[0] + tet[5]*subtet_bar3[1] + tet[8]*subtet_bar3[2] + tet[11]*subtet_bar3[3];
        vert1_3[0] = tet[0]*subtet_bar3[4] + tet[3]*subtet_bar3[5] + tet[6]*subtet_bar3[6] + tet[9]*subtet_bar3[7];
        vert1_3[1] = tet[1]*subtet_bar3[4] + tet[4]*subtet_bar3[5] + tet[7]*subtet_bar3[6] + tet[10]*subtet_bar3[7];
        vert1_3[2] = tet[2]*subtet_bar3[4] + tet[5]*subtet_bar3[5] + tet[8]*subtet_bar3[6] + tet[11]*subtet_bar3[7];
        vert2_3[0] = tet[0]*subtet_bar3[8] + tet[3]*subtet_bar3[9] + tet[6]*subtet_bar3[10] + tet[9]*subtet_bar3[11];
        vert2_3[1] = tet[1]*subtet_bar3[8] + tet[4]*subtet_bar3[9] + tet[7]*subtet_bar3[10] + tet[10]*subtet_bar3[11];
        vert2_3[2] = tet[2]*subtet_bar3[8] + tet[5]*subtet_bar3[9] + tet[8]*subtet_bar3[10] + tet[11]*subtet_bar3[11];
        vert3_3[0] = tet[0]*subtet_bar3[12] + tet[3]*subtet_bar3[13] + tet[6]*subtet_bar3[14] + tet[9]*subtet_bar3[15];
        vert3_3[1] = tet[1]*subtet_bar3[12] + tet[4]*subtet_bar3[13] + tet[7]*subtet_bar3[14] + tet[10]*subtet_bar3[15];
        vert3_3[2] = tet[2]*subtet_bar3[12] + tet[5]*subtet_bar3[13] + tet[8]*subtet_bar3[14] + tet[11]*subtet_bar3[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

        subtet_cart_1.insert(subtet_cart_1.end(), vert0_1.begin(),vert0_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert1_1.begin(),vert1_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert2_1.begin(),vert2_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert3_1.begin(),vert3_1.end());
        // //////////////////////////////////////////////////////////////////////
        subtet_cart_2.insert(subtet_cart_2.end(), vert0_2.begin(),vert0_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert1_2.begin(),vert1_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert2_2.begin(),vert2_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert3_2.begin(),vert3_2.end());
        // ///////////////////////////////////////////////////////////////////////
        subtet_cart_3.insert(subtet_cart_3.end(), vert0_3.begin(),vert0_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert1_3.begin(),vert1_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert2_3.begin(),vert2_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert3_3.begin(),vert3_3.end());

        // Calcolo il volume del subtet in coordinate cartesiane: subtet_cart:
        volume_of_sub_tet_1[k] = volume_of_tet(vert0_1,vert1_1,vert2_1,vert3_1);
        volume_of_sub_tet_2[k] = volume_of_tet(vert0_2,vert1_2,vert2_2,vert3_2);
        volume_of_sub_tet_3[k] = volume_of_tet(vert0_3,vert1_3,vert2_3,vert3_3);

        for(uint j=0 ; j<sequence.size() ; j+=3)
        {
            how_many_points_1[k] += point_is_in_teth(subtet_cart_1, sequence[j], sequence[j+1], sequence[j+2]);
            how_many_points_2[k] += point_is_in_teth(subtet_cart_2, sequence[j], sequence[j+1], sequence[j+2]);
            how_many_points_3[k] += point_is_in_teth(subtet_cart_3, sequence[j], sequence[j+1], sequence[j+2]);
        }
        k++;
    }

    for(uint i = 0; i< how_many_points_1.size(); i++)
   {
        if(volume_of_sub_tet_1[i]!=0) //cubi degeneri
        {
            discrepancy.at(0).push_back(abs(how_many_points_1[i] - n_GR * (volume_of_sub_tet_1[i]/vol_of_tet)));
        }
        if(volume_of_sub_tet_2[i]!=0) //cubi degeneri
        {
            discrepancy.at(1).push_back(abs(how_many_points_2[i] - n_GR * (volume_of_sub_tet_2[i]/vol_of_tet)));
        }
        if(volume_of_sub_tet_3[i]!=0) //cubi degeneri
        {
            discrepancy.at(2).push_back(abs(how_many_points_3[i] - n_GR * (volume_of_sub_tet_3[i]/vol_of_tet)));
        }
    }

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<vector<double>> discrepancy_on_tet_GR_with_TURK_point_is_vertex(const vector<double> & tet, const uint & n_GR, const uint & index_fixed_vertex)
{
    vector<vector<double>> discrepancy(3);

    vector<double> subtet_bar1(16);
    vector<double> subtet_bar2(16);
    vector<double> subtet_bar3(16);

    vector<double> volume_of_sub_tet_1(n_GR);
    vector<double> volume_of_sub_tet_2(n_GR);
    vector<double> volume_of_sub_tet_3(n_GR);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    vector<uint> how_many_points(n_GR);

    for(uint i=0;i<n_GR;i++)
        how_many_points[i]=0;

    vector<uint> how_many_points_1 = how_many_points;
    vector<uint> how_many_points_2 = how_many_points;
    vector<uint> how_many_points_3 = how_many_points;

    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

    //cout<<"############### GOLDEN RATIO ON TET ##############"<<endl;
        vector<double> sequence(3*n_GR);

    # define DIM_MAX 3
        int dim_num = DIM_MAX;

        float r[DIM_MAX];

        int seed=0;
        int seed_in;
        int seed_out;

        vector<double> test;

        vector<double> x(n_GR);
        vector<double> y(n_GR);
        vector<double> z(n_GR);

        string filename = "prova_GR_discrepancy.xyz";
        ofstream fileoutput;
        fileoutput.open ( filename.c_str ( ) );

        double g = 1.22074408460575947536;
        double a1 = 1.0/g;
        double a2 = 1.0/(g*g);
        double a3 = 1.0/(g*g*g);

        for(uint i=0; i<n_GR;i++)
        {
            x[i] = std::fmod((0.5+a1*i),1);
            y[i] = std::fmod((0.5+a2*i),1);
            z[i] = std::fmod((0.5+a3*i),1);
        }

        uint npunti=0;
        uint k=0;
        for ( unsigned int i = 0; i < 3*n_GR; i+=3 )
        {
            double s = x[k];
            double t = y[k];
            double u = z[k];

            t = sqrt(t);
            u = cbrt(u);

            double a = (1-t)*u;
            double b = (1-s)*t*u;
            double c = s*t*u;
            double d = 1-u;

            sequence[i] = tet[0]*d + tet[3]*a + tet[6]*b + tet[9]*c;
            sequence[i+1] = tet[1]*d + tet[4]*a + tet[7]*b + tet[10]*c;
            sequence[i+2] = tet[2]*d + tet[5]*a + tet[8]*b + tet[11]*c;

            coord_bar.push_back(d);
            coord_bar.push_back(a);
            coord_bar.push_back(b);
            coord_bar.push_back(c);

            //npunti+= point_is_in_teth(tet, ret[i], ret[i+1],ret[i+2]);

            fileoutput << setprecision(8) << sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<"\n";

            k++;
        }

        fileoutput.close();

    k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    {
        vector<double> subtet_cart_1;
        vector<double> subtet_cart_2;
        vector<double> subtet_cart_3;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];

        if(index_fixed_vertex==0)
        {
            subtet_bar1[0]= 1;    subtet_bar2[0]= 1;    subtet_bar3[0]= 1;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= a;    subtet_bar2[8]= a;    subtet_bar3[8]= a;
            subtet_bar1[9]= 1-a;  subtet_bar2[9]= 1-a;  subtet_bar3[9]= 0;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 1-a;

            subtet_bar1[12]= a;   subtet_bar2[12]= a;   subtet_bar3[12]= a;
            subtet_bar1[13]= 0;   subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= 1-a; subtet_bar2[14]= 0;   subtet_bar3[14]= 1-a;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-a; subtet_bar3[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 1;    subtet_bar2[1]= 1;    subtet_bar3[1]= 1;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-s;  subtet_bar2[8]= 1-s;  subtet_bar3[8]= 0;
            subtet_bar1[9]= s;    subtet_bar2[9]= s;    subtet_bar3[9]= s;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 1-s;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= s;   subtet_bar2[13]= s;   subtet_bar3[13]= s;
            subtet_bar1[14]= 1-s; subtet_bar2[14]= 0;   subtet_bar3[14]= 1-s;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-s; subtet_bar3[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 1;    subtet_bar2[2]= 1;    subtet_bar3[2]= 1;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-t;  subtet_bar2[8]= 1-t;  subtet_bar3[8]= 0;
            subtet_bar1[9]= 0;    subtet_bar2[9]= 0;    subtet_bar3[9]= 1-t;
            subtet_bar1[10]= t;   subtet_bar2[10]= t;   subtet_bar3[10]= t;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 0;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= 1-t; subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= t;   subtet_bar2[14]= t;   subtet_bar3[14]= t;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-t; subtet_bar3[15]= 1-t;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 1;    subtet_bar2[3]= 1;    subtet_bar3[3]= 1;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-u;  subtet_bar2[8]= 1-u;  subtet_bar3[8]= 0;
            subtet_bar1[9]= 0;    subtet_bar2[9]= 0;    subtet_bar3[9]= 1-u;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= u;   subtet_bar2[11]= u;   subtet_bar3[11]= u;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= 1-u; subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= 0;   subtet_bar2[14]= 1-u; subtet_bar3[14]= 1-u;
            subtet_bar1[15]= u;   subtet_bar2[15]= u;   subtet_bar3[15]= u;
        }
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_1=vert0; vector<double> vert1_1=vert1; vector<double> vert2_1=vert2; vector<double> vert3_1=vert3;
        vert0_1[0] = tet[0]*subtet_bar1[0] + tet[3]*subtet_bar1[1] + tet[6]*subtet_bar1[2] + tet[9]*subtet_bar1[3];
        vert0_1[1] = tet[1]*subtet_bar1[0] + tet[4]*subtet_bar1[1] + tet[7]*subtet_bar1[2] + tet[10]*subtet_bar1[3];
        vert0_1[2] = tet[2]*subtet_bar1[0] + tet[5]*subtet_bar1[1] + tet[8]*subtet_bar1[2] + tet[11]*subtet_bar1[3];
        vert1_1[0] = tet[0]*subtet_bar1[4] + tet[3]*subtet_bar1[5] + tet[6]*subtet_bar1[6] + tet[9]*subtet_bar1[7];
        vert1_1[1] = tet[1]*subtet_bar1[4] + tet[4]*subtet_bar1[5] + tet[7]*subtet_bar1[6] + tet[10]*subtet_bar1[7];
        vert1_1[2] = tet[2]*subtet_bar1[4] + tet[5]*subtet_bar1[5] + tet[8]*subtet_bar1[6] + tet[11]*subtet_bar1[7];
        vert2_1[0] = tet[0]*subtet_bar1[8] + tet[3]*subtet_bar1[9] + tet[6]*subtet_bar1[10] + tet[9]*subtet_bar1[11];
        vert2_1[1] = tet[1]*subtet_bar1[8] + tet[4]*subtet_bar1[9] + tet[7]*subtet_bar1[10] + tet[10]*subtet_bar1[11];
        vert2_1[2] = tet[2]*subtet_bar1[8] + tet[5]*subtet_bar1[9] + tet[8]*subtet_bar1[10] + tet[11]*subtet_bar1[11];
        vert3_1[0] = tet[0]*subtet_bar1[12] + tet[3]*subtet_bar1[13] + tet[6]*subtet_bar1[14] + tet[9]*subtet_bar1[15];
        vert3_1[1] = tet[1]*subtet_bar1[12] + tet[4]*subtet_bar1[13] + tet[7]*subtet_bar1[14] + tet[10]*subtet_bar1[15];
        vert3_1[2] = tet[2]*subtet_bar1[12] + tet[5]*subtet_bar1[13] + tet[8]*subtet_bar1[14] + tet[11]*subtet_bar1[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_2=vert0; vector<double> vert1_2=vert1; vector<double> vert2_2=vert2; vector<double> vert3_2=vert3;
        vert0_2[0] = tet[0]*subtet_bar2[0] + tet[3]*subtet_bar2[1] + tet[6]*subtet_bar2[2] + tet[9]*subtet_bar2[3];
        vert0_2[1] = tet[1]*subtet_bar2[0] + tet[4]*subtet_bar2[1] + tet[7]*subtet_bar2[2] + tet[10]*subtet_bar2[3];
        vert0_2[2] = tet[2]*subtet_bar2[0] + tet[5]*subtet_bar2[1] + tet[8]*subtet_bar2[2] + tet[11]*subtet_bar2[3];
        vert1_2[0] = tet[0]*subtet_bar2[4] + tet[3]*subtet_bar2[5] + tet[6]*subtet_bar2[6] + tet[9]*subtet_bar2[7];
        vert1_2[1] = tet[1]*subtet_bar2[4] + tet[4]*subtet_bar2[5] + tet[7]*subtet_bar2[6] + tet[10]*subtet_bar2[7];
        vert1_2[2] = tet[2]*subtet_bar2[4] + tet[5]*subtet_bar2[5] + tet[8]*subtet_bar2[6] + tet[11]*subtet_bar2[7];
        vert2_2[0] = tet[0]*subtet_bar2[8] + tet[3]*subtet_bar2[9] + tet[6]*subtet_bar2[10] + tet[9]*subtet_bar2[11];
        vert2_2[1] = tet[1]*subtet_bar2[8] + tet[4]*subtet_bar2[9] + tet[7]*subtet_bar2[10] + tet[10]*subtet_bar2[11];
        vert2_2[2] = tet[2]*subtet_bar2[8] + tet[5]*subtet_bar2[9] + tet[8]*subtet_bar2[10] + tet[11]*subtet_bar2[11];
        vert3_2[0] = tet[0]*subtet_bar2[12] + tet[3]*subtet_bar2[13] + tet[6]*subtet_bar2[14] + tet[9]*subtet_bar2[15];
        vert3_2[1] = tet[1]*subtet_bar2[12] + tet[4]*subtet_bar2[13] + tet[7]*subtet_bar2[14] + tet[10]*subtet_bar2[15];
        vert3_2[2] = tet[2]*subtet_bar2[12] + tet[5]*subtet_bar2[13] + tet[8]*subtet_bar2[14] + tet[11]*subtet_bar2[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_3=vert0; vector<double> vert1_3=vert1; vector<double> vert2_3=vert2; vector<double> vert3_3=vert3;
        vert0_3[0] = tet[0]*subtet_bar3[0] + tet[3]*subtet_bar3[1] + tet[6]*subtet_bar3[2] + tet[9]*subtet_bar3[3];
        vert0_3[1] = tet[1]*subtet_bar3[0] + tet[4]*subtet_bar3[1] + tet[7]*subtet_bar3[2] + tet[10]*subtet_bar3[3];
        vert0_3[2] = tet[2]*subtet_bar3[0] + tet[5]*subtet_bar3[1] + tet[8]*subtet_bar3[2] + tet[11]*subtet_bar3[3];
        vert1_3[0] = tet[0]*subtet_bar3[4] + tet[3]*subtet_bar3[5] + tet[6]*subtet_bar3[6] + tet[9]*subtet_bar3[7];
        vert1_3[1] = tet[1]*subtet_bar3[4] + tet[4]*subtet_bar3[5] + tet[7]*subtet_bar3[6] + tet[10]*subtet_bar3[7];
        vert1_3[2] = tet[2]*subtet_bar3[4] + tet[5]*subtet_bar3[5] + tet[8]*subtet_bar3[6] + tet[11]*subtet_bar3[7];
        vert2_3[0] = tet[0]*subtet_bar3[8] + tet[3]*subtet_bar3[9] + tet[6]*subtet_bar3[10] + tet[9]*subtet_bar3[11];
        vert2_3[1] = tet[1]*subtet_bar3[8] + tet[4]*subtet_bar3[9] + tet[7]*subtet_bar3[10] + tet[10]*subtet_bar3[11];
        vert2_3[2] = tet[2]*subtet_bar3[8] + tet[5]*subtet_bar3[9] + tet[8]*subtet_bar3[10] + tet[11]*subtet_bar3[11];
        vert3_3[0] = tet[0]*subtet_bar3[12] + tet[3]*subtet_bar3[13] + tet[6]*subtet_bar3[14] + tet[9]*subtet_bar3[15];
        vert3_3[1] = tet[1]*subtet_bar3[12] + tet[4]*subtet_bar3[13] + tet[7]*subtet_bar3[14] + tet[10]*subtet_bar3[15];
        vert3_3[2] = tet[2]*subtet_bar3[12] + tet[5]*subtet_bar3[13] + tet[8]*subtet_bar3[14] + tet[11]*subtet_bar3[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

        subtet_cart_1.insert(subtet_cart_1.end(), vert0_1.begin(),vert0_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert1_1.begin(),vert1_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert2_1.begin(),vert2_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert3_1.begin(),vert3_1.end());
        // //////////////////////////////////////////////////////////////////////
        subtet_cart_2.insert(subtet_cart_2.end(), vert0_2.begin(),vert0_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert1_2.begin(),vert1_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert2_2.begin(),vert2_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert3_2.begin(),vert3_2.end());
        // ///////////////////////////////////////////////////////////////////////
        subtet_cart_3.insert(subtet_cart_3.end(), vert0_3.begin(),vert0_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert1_3.begin(),vert1_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert2_3.begin(),vert2_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert3_3.begin(),vert3_3.end());

        // Calcolo il volume del subtet in coordinate cartesiane: subtet_cart:
        volume_of_sub_tet_1[k] = volume_of_tet(vert0_1,vert1_1,vert2_1,vert3_1);
        volume_of_sub_tet_2[k] = volume_of_tet(vert0_2,vert1_2,vert2_2,vert3_2);
        volume_of_sub_tet_3[k] = volume_of_tet(vert0_3,vert1_3,vert2_3,vert3_3);

        for(uint j=0 ; j<sequence.size() ; j+=3)
        {
            how_many_points_1[k] += point_is_in_teth(subtet_cart_1, sequence[j], sequence[j+1], sequence[j+2]);
            how_many_points_2[k] += point_is_in_teth(subtet_cart_2, sequence[j], sequence[j+1], sequence[j+2]);
            how_many_points_3[k] += point_is_in_teth(subtet_cart_3, sequence[j], sequence[j+1], sequence[j+2]);
        }
        k++;
    }

    for(uint i = 0; i< how_many_points_1.size(); i++)
   {
        if(volume_of_sub_tet_1[i]!=0) //cubi degeneri
        {
            discrepancy.at(0).push_back(abs(how_many_points_1[i] - n_GR * (volume_of_sub_tet_1[i]/vol_of_tet)));
        }
        if(volume_of_sub_tet_2[i]!=0) //cubi degeneri
        {
            discrepancy.at(1).push_back(abs(how_many_points_2[i] - n_GR * (volume_of_sub_tet_2[i]/vol_of_tet)));
        }
        if(volume_of_sub_tet_3[i]!=0) //cubi degeneri
        {
            discrepancy.at(2).push_back(abs(how_many_points_3[i] - n_GR * (volume_of_sub_tet_3[i]/vol_of_tet)));
        }
    }

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<vector<double>> discrepancy_on_tet_random2(const vector<double> & tet, const uint & n, const uint & index_fixed_vertex)
{
    vector<vector<double>> discrepancy(3);

    vector<double> subtet_bar1(16);
    vector<double> subtet_bar2(16);
    vector<double> subtet_bar3(16);

    vector<double> volume_of_sub_tet_1(n);
    vector<double> volume_of_sub_tet_2(n);
    vector<double> volume_of_sub_tet_3(n);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    vector<uint> how_many_points(n);

    for(uint i=0;i<n;i++)
        how_many_points[i]=0;

    vector<uint> how_many_points_1 = how_many_points;
    vector<uint> how_many_points_2 = how_many_points;
    vector<uint> how_many_points_3 = how_many_points;

    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

    //cout<<"############### RANDOM SEQUENCE ON TET ##############"<<endl;
        vector<double> sequence(3*n);

        string filename = "prova_random_discrepancy.xyz";
        ofstream fileoutput;
        fileoutput.open ( filename.c_str ( ) );

        for(unsigned int i = 0; i < (n*3) ; i+=3)
        {
            double s = double_rand(0,1);
            double t = double_rand(0,1);
            double u = double_rand(0,1);

            if(s+t>1.0)                    // cut'n fold the cube into a prism
            {
                s = 1.0 - s;
                t = 1.0 - t;
            }
            if(t+u>1.0)                    // cut'n fold the prism into a tetrahedron
            {
                double tmp = u;
                u = 1.0 - s - t;
                t = 1.0 - tmp;
            }
            else if(s+t+u>1.0)
            {
                double tmp = u;
                u = s + t + u - 1.0;
                s = 1 - t - tmp;
            }
            double a = 1-s-t-u;                    // a,s,t,u are the barycentric coordinates of the random point.

            coord_bar.push_back(a);
            coord_bar.push_back(s);
            coord_bar.push_back(t);
            coord_bar.push_back(u);

            sequence[i] = tet[0]*a + tet[3]*s + tet[6]*t + tet[9]*u;
            sequence[i+1] = tet[1]*a + tet[4]*s + tet[7]*t + tet[10]*u;
            sequence[i+2] = tet[2]*a + tet[5]*s + tet[8]*t + tet[11]*u;

            fileoutput << setprecision(8) << sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<"\n";
        }

        fileoutput.close();

    uint k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    {
        vector<double> subtet_cart_1;
        vector<double> subtet_cart_2;
        vector<double> subtet_cart_3;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];

        if(index_fixed_vertex==0)
        {
            subtet_bar1[0]= 1;    subtet_bar2[0]= 1;    subtet_bar3[0]= 1;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= a;    subtet_bar2[8]= a;    subtet_bar3[8]= a;
            subtet_bar1[9]= 1-a;  subtet_bar2[9]= 1-a;  subtet_bar3[9]= 0;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 1-a;

            subtet_bar1[12]= a;   subtet_bar2[12]= a;   subtet_bar3[12]= a;
            subtet_bar1[13]= 0;   subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= 1-a; subtet_bar2[14]= 0;   subtet_bar3[14]= 1-a;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-a; subtet_bar3[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 1;    subtet_bar2[1]= 1;    subtet_bar3[1]= 1;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-s;  subtet_bar2[8]= 1-s;  subtet_bar3[8]= 0;
            subtet_bar1[9]= s;    subtet_bar2[9]= s;    subtet_bar3[9]= s;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 1-s;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= s;   subtet_bar2[13]= s;   subtet_bar3[13]= s;
            subtet_bar1[14]= 1-s; subtet_bar2[14]= 0;   subtet_bar3[14]= 1-s;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-s; subtet_bar3[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 1;    subtet_bar2[2]= 1;    subtet_bar3[2]= 1;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-t;  subtet_bar2[8]= 1-t;  subtet_bar3[8]= 0;
            subtet_bar1[9]= 0;    subtet_bar2[9]= 0;    subtet_bar3[9]= 1-t;
            subtet_bar1[10]= t;   subtet_bar2[10]= t;   subtet_bar3[10]= t;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 0;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= 1-t; subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= t;   subtet_bar2[14]= t;   subtet_bar3[14]= t;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-t; subtet_bar3[15]= 1-t;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 1;    subtet_bar2[3]= 1;    subtet_bar3[3]= 1;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-u;  subtet_bar2[8]= 1-u;  subtet_bar3[8]= 0;
            subtet_bar1[9]= 0;    subtet_bar2[9]= 0;    subtet_bar3[9]= 1-u;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= u;   subtet_bar2[11]= u;   subtet_bar3[11]= u;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= 1-u; subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= 0;   subtet_bar2[14]= 1-u; subtet_bar3[14]= 1-u;
            subtet_bar1[15]= u;   subtet_bar2[15]= u;   subtet_bar3[15]= u;
        }
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_1=vert0; vector<double> vert1_1=vert1; vector<double> vert2_1=vert2; vector<double> vert3_1=vert3;
        vert0_1[0] = tet[0]*subtet_bar1[0] + tet[3]*subtet_bar1[1] + tet[6]*subtet_bar1[2] + tet[9]*subtet_bar1[3];
        vert0_1[1] = tet[1]*subtet_bar1[0] + tet[4]*subtet_bar1[1] + tet[7]*subtet_bar1[2] + tet[10]*subtet_bar1[3];
        vert0_1[2] = tet[2]*subtet_bar1[0] + tet[5]*subtet_bar1[1] + tet[8]*subtet_bar1[2] + tet[11]*subtet_bar1[3];
        vert1_1[0] = tet[0]*subtet_bar1[4] + tet[3]*subtet_bar1[5] + tet[6]*subtet_bar1[6] + tet[9]*subtet_bar1[7];
        vert1_1[1] = tet[1]*subtet_bar1[4] + tet[4]*subtet_bar1[5] + tet[7]*subtet_bar1[6] + tet[10]*subtet_bar1[7];
        vert1_1[2] = tet[2]*subtet_bar1[4] + tet[5]*subtet_bar1[5] + tet[8]*subtet_bar1[6] + tet[11]*subtet_bar1[7];
        vert2_1[0] = tet[0]*subtet_bar1[8] + tet[3]*subtet_bar1[9] + tet[6]*subtet_bar1[10] + tet[9]*subtet_bar1[11];
        vert2_1[1] = tet[1]*subtet_bar1[8] + tet[4]*subtet_bar1[9] + tet[7]*subtet_bar1[10] + tet[10]*subtet_bar1[11];
        vert2_1[2] = tet[2]*subtet_bar1[8] + tet[5]*subtet_bar1[9] + tet[8]*subtet_bar1[10] + tet[11]*subtet_bar1[11];
        vert3_1[0] = tet[0]*subtet_bar1[12] + tet[3]*subtet_bar1[13] + tet[6]*subtet_bar1[14] + tet[9]*subtet_bar1[15];
        vert3_1[1] = tet[1]*subtet_bar1[12] + tet[4]*subtet_bar1[13] + tet[7]*subtet_bar1[14] + tet[10]*subtet_bar1[15];
        vert3_1[2] = tet[2]*subtet_bar1[12] + tet[5]*subtet_bar1[13] + tet[8]*subtet_bar1[14] + tet[11]*subtet_bar1[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_2=vert0; vector<double> vert1_2=vert1; vector<double> vert2_2=vert2; vector<double> vert3_2=vert3;
        vert0_2[0] = tet[0]*subtet_bar2[0] + tet[3]*subtet_bar2[1] + tet[6]*subtet_bar2[2] + tet[9]*subtet_bar2[3];
        vert0_2[1] = tet[1]*subtet_bar2[0] + tet[4]*subtet_bar2[1] + tet[7]*subtet_bar2[2] + tet[10]*subtet_bar2[3];
        vert0_2[2] = tet[2]*subtet_bar2[0] + tet[5]*subtet_bar2[1] + tet[8]*subtet_bar2[2] + tet[11]*subtet_bar2[3];
        vert1_2[0] = tet[0]*subtet_bar2[4] + tet[3]*subtet_bar2[5] + tet[6]*subtet_bar2[6] + tet[9]*subtet_bar2[7];
        vert1_2[1] = tet[1]*subtet_bar2[4] + tet[4]*subtet_bar2[5] + tet[7]*subtet_bar2[6] + tet[10]*subtet_bar2[7];
        vert1_2[2] = tet[2]*subtet_bar2[4] + tet[5]*subtet_bar2[5] + tet[8]*subtet_bar2[6] + tet[11]*subtet_bar2[7];
        vert2_2[0] = tet[0]*subtet_bar2[8] + tet[3]*subtet_bar2[9] + tet[6]*subtet_bar2[10] + tet[9]*subtet_bar2[11];
        vert2_2[1] = tet[1]*subtet_bar2[8] + tet[4]*subtet_bar2[9] + tet[7]*subtet_bar2[10] + tet[10]*subtet_bar2[11];
        vert2_2[2] = tet[2]*subtet_bar2[8] + tet[5]*subtet_bar2[9] + tet[8]*subtet_bar2[10] + tet[11]*subtet_bar2[11];
        vert3_2[0] = tet[0]*subtet_bar2[12] + tet[3]*subtet_bar2[13] + tet[6]*subtet_bar2[14] + tet[9]*subtet_bar2[15];
        vert3_2[1] = tet[1]*subtet_bar2[12] + tet[4]*subtet_bar2[13] + tet[7]*subtet_bar2[14] + tet[10]*subtet_bar2[15];
        vert3_2[2] = tet[2]*subtet_bar2[12] + tet[5]*subtet_bar2[13] + tet[8]*subtet_bar2[14] + tet[11]*subtet_bar2[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_3=vert0; vector<double> vert1_3=vert1; vector<double> vert2_3=vert2; vector<double> vert3_3=vert3;
        vert0_3[0] = tet[0]*subtet_bar3[0] + tet[3]*subtet_bar3[1] + tet[6]*subtet_bar3[2] + tet[9]*subtet_bar3[3];
        vert0_3[1] = tet[1]*subtet_bar3[0] + tet[4]*subtet_bar3[1] + tet[7]*subtet_bar3[2] + tet[10]*subtet_bar3[3];
        vert0_3[2] = tet[2]*subtet_bar3[0] + tet[5]*subtet_bar3[1] + tet[8]*subtet_bar3[2] + tet[11]*subtet_bar3[3];
        vert1_3[0] = tet[0]*subtet_bar3[4] + tet[3]*subtet_bar3[5] + tet[6]*subtet_bar3[6] + tet[9]*subtet_bar3[7];
        vert1_3[1] = tet[1]*subtet_bar3[4] + tet[4]*subtet_bar3[5] + tet[7]*subtet_bar3[6] + tet[10]*subtet_bar3[7];
        vert1_3[2] = tet[2]*subtet_bar3[4] + tet[5]*subtet_bar3[5] + tet[8]*subtet_bar3[6] + tet[11]*subtet_bar3[7];
        vert2_3[0] = tet[0]*subtet_bar3[8] + tet[3]*subtet_bar3[9] + tet[6]*subtet_bar3[10] + tet[9]*subtet_bar3[11];
        vert2_3[1] = tet[1]*subtet_bar3[8] + tet[4]*subtet_bar3[9] + tet[7]*subtet_bar3[10] + tet[10]*subtet_bar3[11];
        vert2_3[2] = tet[2]*subtet_bar3[8] + tet[5]*subtet_bar3[9] + tet[8]*subtet_bar3[10] + tet[11]*subtet_bar3[11];
        vert3_3[0] = tet[0]*subtet_bar3[12] + tet[3]*subtet_bar3[13] + tet[6]*subtet_bar3[14] + tet[9]*subtet_bar3[15];
        vert3_3[1] = tet[1]*subtet_bar3[12] + tet[4]*subtet_bar3[13] + tet[7]*subtet_bar3[14] + tet[10]*subtet_bar3[15];
        vert3_3[2] = tet[2]*subtet_bar3[12] + tet[5]*subtet_bar3[13] + tet[8]*subtet_bar3[14] + tet[11]*subtet_bar3[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

        subtet_cart_1.insert(subtet_cart_1.end(), vert0_1.begin(),vert0_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert1_1.begin(),vert1_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert2_1.begin(),vert2_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert3_1.begin(),vert3_1.end());
        // //////////////////////////////////////////////////////////////////////
        subtet_cart_2.insert(subtet_cart_2.end(), vert0_2.begin(),vert0_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert1_2.begin(),vert1_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert2_2.begin(),vert2_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert3_2.begin(),vert3_2.end());
        // ///////////////////////////////////////////////////////////////////////
        subtet_cart_3.insert(subtet_cart_3.end(), vert0_3.begin(),vert0_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert1_3.begin(),vert1_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert2_3.begin(),vert2_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert3_3.begin(),vert3_3.end());

        // Calcolo il volume del subtet in coordinate cartesiane: subtet_cart:
        volume_of_sub_tet_1[k] = volume_of_tet(vert0_1,vert1_1,vert2_1,vert3_1);
        volume_of_sub_tet_2[k] = volume_of_tet(vert0_2,vert1_2,vert2_2,vert3_2);
        volume_of_sub_tet_3[k] = volume_of_tet(vert0_3,vert1_3,vert2_3,vert3_3);

        for(uint j=0 ; j<sequence.size() ; j+=3)
        {
            how_many_points_1[k] += point_is_in_teth(subtet_cart_1, sequence[j], sequence[j+1], sequence[j+2]);
            how_many_points_2[k] += point_is_in_teth(subtet_cart_2, sequence[j], sequence[j+1], sequence[j+2]);
            how_many_points_3[k] += point_is_in_teth(subtet_cart_3, sequence[j], sequence[j+1], sequence[j+2]);
        }
        k++;
    }

    for(uint i = 0; i< how_many_points_1.size(); i++)
   {
        if(volume_of_sub_tet_1[i]!=0) //cubi degeneri
        {
            discrepancy.at(0).push_back(abs(how_many_points_1[i] - n * (volume_of_sub_tet_1[i]/vol_of_tet)));
        }
        if(volume_of_sub_tet_2[i]!=0) //cubi degeneri
        {
            discrepancy.at(1).push_back(abs(how_many_points_2[i] - n * (volume_of_sub_tet_2[i]/vol_of_tet)));
        }
        if(volume_of_sub_tet_3[i]!=0) //cubi degeneri
        {
            discrepancy.at(2).push_back(abs(how_many_points_3[i] - n * (volume_of_sub_tet_3[i]/vol_of_tet)));
        }
    }

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<vector<double>> discrepancy_on_tet_random_with_TURK_point_is_vertex(const vector<double> & tet, const uint & n, const uint & index_fixed_vertex)
{
    vector<vector<double>> discrepancy(3);

    vector<double> subtet_bar1(16);
    vector<double> subtet_bar2(16);
    vector<double> subtet_bar3(16);

    vector<double> volume_of_sub_tet_1(n);
    vector<double> volume_of_sub_tet_2(n);
    vector<double> volume_of_sub_tet_3(n);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    vector<uint> how_many_points(n);

    for(uint i=0;i<n;i++)
        how_many_points[i]=0;

    vector<uint> how_many_points_1 = how_many_points;
    vector<uint> how_many_points_2 = how_many_points;
    vector<uint> how_many_points_3 = how_many_points;

    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

    //cout<<"############### RANDOM SEQUENCE ON TET ##############"<<endl;
        vector<double> sequence(3*n);

        string filename = "prova_random_discrepancy.xyz";
        ofstream fileoutput;
        fileoutput.open ( filename.c_str ( ) );

        for(unsigned int i = 0; i < (n*3) ; i+=3)
        {
            double s = double_rand(0,1);
            double t = double_rand(0,1);
            double u = double_rand(0,1);

            t = sqrt(t);
            u = cbrt(u);


            double a = (1-t)*u;
            double b = (1-s)*t*u;
            double c = s*t*u;
            double d = 1-u;

            sequence[i] = tet[0]*d + tet[3]*a + tet[6]*b + tet[9]*c;
            sequence[i+1] = tet[1]*d + tet[4]*a + tet[7]*b + tet[10]*c;
            sequence[i+2] = tet[2]*d + tet[5]*a + tet[8]*b + tet[11]*c;

            coord_bar.push_back(d);
            coord_bar.push_back(a);
            coord_bar.push_back(b);
            coord_bar.push_back(c);

            fileoutput << setprecision(8) << sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<"\n";
        }

        fileoutput.close();

    uint k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    {
        vector<double> subtet_cart_1;
        vector<double> subtet_cart_2;
        vector<double> subtet_cart_3;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];

        if(index_fixed_vertex==0)
        {
            subtet_bar1[0]= 1;    subtet_bar2[0]= 1;    subtet_bar3[0]= 1;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= a;    subtet_bar2[8]= a;    subtet_bar3[8]= a;
            subtet_bar1[9]= 1-a;  subtet_bar2[9]= 1-a;  subtet_bar3[9]= 0;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 1-a;

            subtet_bar1[12]= a;   subtet_bar2[12]= a;   subtet_bar3[12]= a;
            subtet_bar1[13]= 0;   subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= 1-a; subtet_bar2[14]= 0;   subtet_bar3[14]= 1-a;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-a; subtet_bar3[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 1;    subtet_bar2[1]= 1;    subtet_bar3[1]= 1;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-s;  subtet_bar2[8]= 1-s;  subtet_bar3[8]= 0;
            subtet_bar1[9]= s;    subtet_bar2[9]= s;    subtet_bar3[9]= s;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 1-s;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= s;   subtet_bar2[13]= s;   subtet_bar3[13]= s;
            subtet_bar1[14]= 1-s; subtet_bar2[14]= 0;   subtet_bar3[14]= 1-s;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-s; subtet_bar3[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 1;    subtet_bar2[2]= 1;    subtet_bar3[2]= 1;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-t;  subtet_bar2[8]= 1-t;  subtet_bar3[8]= 0;
            subtet_bar1[9]= 0;    subtet_bar2[9]= 0;    subtet_bar3[9]= 1-t;
            subtet_bar1[10]= t;   subtet_bar2[10]= t;   subtet_bar3[10]= t;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 0;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= 1-t; subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= t;   subtet_bar2[14]= t;   subtet_bar3[14]= t;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-t; subtet_bar3[15]= 1-t;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 1;    subtet_bar2[3]= 1;    subtet_bar3[3]= 1;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-u;  subtet_bar2[8]= 1-u;  subtet_bar3[8]= 0;
            subtet_bar1[9]= 0;    subtet_bar2[9]= 0;    subtet_bar3[9]= 1-u;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= u;   subtet_bar2[11]= u;   subtet_bar3[11]= u;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= 1-u; subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= 0;   subtet_bar2[14]= 1-u; subtet_bar3[14]= 1-u;
            subtet_bar1[15]= u;   subtet_bar2[15]= u;   subtet_bar3[15]= u;
        }
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_1=vert0; vector<double> vert1_1=vert1; vector<double> vert2_1=vert2; vector<double> vert3_1=vert3;
        vert0_1[0] = tet[0]*subtet_bar1[0] + tet[3]*subtet_bar1[1] + tet[6]*subtet_bar1[2] + tet[9]*subtet_bar1[3];
        vert0_1[1] = tet[1]*subtet_bar1[0] + tet[4]*subtet_bar1[1] + tet[7]*subtet_bar1[2] + tet[10]*subtet_bar1[3];
        vert0_1[2] = tet[2]*subtet_bar1[0] + tet[5]*subtet_bar1[1] + tet[8]*subtet_bar1[2] + tet[11]*subtet_bar1[3];
        vert1_1[0] = tet[0]*subtet_bar1[4] + tet[3]*subtet_bar1[5] + tet[6]*subtet_bar1[6] + tet[9]*subtet_bar1[7];
        vert1_1[1] = tet[1]*subtet_bar1[4] + tet[4]*subtet_bar1[5] + tet[7]*subtet_bar1[6] + tet[10]*subtet_bar1[7];
        vert1_1[2] = tet[2]*subtet_bar1[4] + tet[5]*subtet_bar1[5] + tet[8]*subtet_bar1[6] + tet[11]*subtet_bar1[7];
        vert2_1[0] = tet[0]*subtet_bar1[8] + tet[3]*subtet_bar1[9] + tet[6]*subtet_bar1[10] + tet[9]*subtet_bar1[11];
        vert2_1[1] = tet[1]*subtet_bar1[8] + tet[4]*subtet_bar1[9] + tet[7]*subtet_bar1[10] + tet[10]*subtet_bar1[11];
        vert2_1[2] = tet[2]*subtet_bar1[8] + tet[5]*subtet_bar1[9] + tet[8]*subtet_bar1[10] + tet[11]*subtet_bar1[11];
        vert3_1[0] = tet[0]*subtet_bar1[12] + tet[3]*subtet_bar1[13] + tet[6]*subtet_bar1[14] + tet[9]*subtet_bar1[15];
        vert3_1[1] = tet[1]*subtet_bar1[12] + tet[4]*subtet_bar1[13] + tet[7]*subtet_bar1[14] + tet[10]*subtet_bar1[15];
        vert3_1[2] = tet[2]*subtet_bar1[12] + tet[5]*subtet_bar1[13] + tet[8]*subtet_bar1[14] + tet[11]*subtet_bar1[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_2=vert0; vector<double> vert1_2=vert1; vector<double> vert2_2=vert2; vector<double> vert3_2=vert3;
        vert0_2[0] = tet[0]*subtet_bar2[0] + tet[3]*subtet_bar2[1] + tet[6]*subtet_bar2[2] + tet[9]*subtet_bar2[3];
        vert0_2[1] = tet[1]*subtet_bar2[0] + tet[4]*subtet_bar2[1] + tet[7]*subtet_bar2[2] + tet[10]*subtet_bar2[3];
        vert0_2[2] = tet[2]*subtet_bar2[0] + tet[5]*subtet_bar2[1] + tet[8]*subtet_bar2[2] + tet[11]*subtet_bar2[3];
        vert1_2[0] = tet[0]*subtet_bar2[4] + tet[3]*subtet_bar2[5] + tet[6]*subtet_bar2[6] + tet[9]*subtet_bar2[7];
        vert1_2[1] = tet[1]*subtet_bar2[4] + tet[4]*subtet_bar2[5] + tet[7]*subtet_bar2[6] + tet[10]*subtet_bar2[7];
        vert1_2[2] = tet[2]*subtet_bar2[4] + tet[5]*subtet_bar2[5] + tet[8]*subtet_bar2[6] + tet[11]*subtet_bar2[7];
        vert2_2[0] = tet[0]*subtet_bar2[8] + tet[3]*subtet_bar2[9] + tet[6]*subtet_bar2[10] + tet[9]*subtet_bar2[11];
        vert2_2[1] = tet[1]*subtet_bar2[8] + tet[4]*subtet_bar2[9] + tet[7]*subtet_bar2[10] + tet[10]*subtet_bar2[11];
        vert2_2[2] = tet[2]*subtet_bar2[8] + tet[5]*subtet_bar2[9] + tet[8]*subtet_bar2[10] + tet[11]*subtet_bar2[11];
        vert3_2[0] = tet[0]*subtet_bar2[12] + tet[3]*subtet_bar2[13] + tet[6]*subtet_bar2[14] + tet[9]*subtet_bar2[15];
        vert3_2[1] = tet[1]*subtet_bar2[12] + tet[4]*subtet_bar2[13] + tet[7]*subtet_bar2[14] + tet[10]*subtet_bar2[15];
        vert3_2[2] = tet[2]*subtet_bar2[12] + tet[5]*subtet_bar2[13] + tet[8]*subtet_bar2[14] + tet[11]*subtet_bar2[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_3=vert0; vector<double> vert1_3=vert1; vector<double> vert2_3=vert2; vector<double> vert3_3=vert3;
        vert0_3[0] = tet[0]*subtet_bar3[0] + tet[3]*subtet_bar3[1] + tet[6]*subtet_bar3[2] + tet[9]*subtet_bar3[3];
        vert0_3[1] = tet[1]*subtet_bar3[0] + tet[4]*subtet_bar3[1] + tet[7]*subtet_bar3[2] + tet[10]*subtet_bar3[3];
        vert0_3[2] = tet[2]*subtet_bar3[0] + tet[5]*subtet_bar3[1] + tet[8]*subtet_bar3[2] + tet[11]*subtet_bar3[3];
        vert1_3[0] = tet[0]*subtet_bar3[4] + tet[3]*subtet_bar3[5] + tet[6]*subtet_bar3[6] + tet[9]*subtet_bar3[7];
        vert1_3[1] = tet[1]*subtet_bar3[4] + tet[4]*subtet_bar3[5] + tet[7]*subtet_bar3[6] + tet[10]*subtet_bar3[7];
        vert1_3[2] = tet[2]*subtet_bar3[4] + tet[5]*subtet_bar3[5] + tet[8]*subtet_bar3[6] + tet[11]*subtet_bar3[7];
        vert2_3[0] = tet[0]*subtet_bar3[8] + tet[3]*subtet_bar3[9] + tet[6]*subtet_bar3[10] + tet[9]*subtet_bar3[11];
        vert2_3[1] = tet[1]*subtet_bar3[8] + tet[4]*subtet_bar3[9] + tet[7]*subtet_bar3[10] + tet[10]*subtet_bar3[11];
        vert2_3[2] = tet[2]*subtet_bar3[8] + tet[5]*subtet_bar3[9] + tet[8]*subtet_bar3[10] + tet[11]*subtet_bar3[11];
        vert3_3[0] = tet[0]*subtet_bar3[12] + tet[3]*subtet_bar3[13] + tet[6]*subtet_bar3[14] + tet[9]*subtet_bar3[15];
        vert3_3[1] = tet[1]*subtet_bar3[12] + tet[4]*subtet_bar3[13] + tet[7]*subtet_bar3[14] + tet[10]*subtet_bar3[15];
        vert3_3[2] = tet[2]*subtet_bar3[12] + tet[5]*subtet_bar3[13] + tet[8]*subtet_bar3[14] + tet[11]*subtet_bar3[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

        subtet_cart_1.insert(subtet_cart_1.end(), vert0_1.begin(),vert0_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert1_1.begin(),vert1_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert2_1.begin(),vert2_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert3_1.begin(),vert3_1.end());
        // //////////////////////////////////////////////////////////////////////
        subtet_cart_2.insert(subtet_cart_2.end(), vert0_2.begin(),vert0_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert1_2.begin(),vert1_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert2_2.begin(),vert2_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert3_2.begin(),vert3_2.end());
        // ///////////////////////////////////////////////////////////////////////
        subtet_cart_3.insert(subtet_cart_3.end(), vert0_3.begin(),vert0_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert1_3.begin(),vert1_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert2_3.begin(),vert2_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert3_3.begin(),vert3_3.end());

        // Calcolo il volume del subtet in coordinate cartesiane: subtet_cart:
        volume_of_sub_tet_1[k] = volume_of_tet(vert0_1,vert1_1,vert2_1,vert3_1);
        volume_of_sub_tet_2[k] = volume_of_tet(vert0_2,vert1_2,vert2_2,vert3_2);
        volume_of_sub_tet_3[k] = volume_of_tet(vert0_3,vert1_3,vert2_3,vert3_3);

        for(uint j=0 ; j<sequence.size() ; j+=3)
        {
            how_many_points_1[k] += point_is_in_teth(subtet_cart_1, sequence[j], sequence[j+1], sequence[j+2]);
            how_many_points_2[k] += point_is_in_teth(subtet_cart_2, sequence[j], sequence[j+1], sequence[j+2]);
            how_many_points_3[k] += point_is_in_teth(subtet_cart_3, sequence[j], sequence[j+1], sequence[j+2]);
        }
        k++;
    }

    for(uint i = 0; i< how_many_points_1.size(); i++)
   {
        if(volume_of_sub_tet_1[i]!=0) //cubi degeneri
        {
            discrepancy.at(0).push_back(abs(how_many_points_1[i] - n * (volume_of_sub_tet_1[i]/vol_of_tet)));
        }
        if(volume_of_sub_tet_2[i]!=0) //cubi degeneri
        {
            discrepancy.at(1).push_back(abs(how_many_points_2[i] - n * (volume_of_sub_tet_2[i]/vol_of_tet)));
        }
        if(volume_of_sub_tet_3[i]!=0) //cubi degeneri
        {
            discrepancy.at(2).push_back(abs(how_many_points_3[i] - n * (volume_of_sub_tet_3[i]/vol_of_tet)));
        }
    }

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
double volume_of_tet(const vector<double> & v1,
                     const vector<double> & v2,
                     const vector<double> & v3,
                     const vector<double> & v4)
{
    double vol;
    vector<double> s1 = subtract(v1,v2);
    vector<double> s2 = subtract(v2,v3);
    vector<double> s3 = subtract(v3,v4);

    double det = determinant_3x3(s1, s2, s3);
    vol = abs(det)/6;

    return vol;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
double determinant_3x3(vector<double> a, vector<double> b, vector<double> c)
{
    double m[3][3];

    m[0][0]=a[0];
    m[0][1]=a[1];
    m[0][2]=a[2];
    m[1][0]=b[0];
    m[1][1]=b[1];
    m[1][2]=b[2];
    m[2][0]=c[0];
    m[2][1]=c[1];
    m[2][2]=c[2];

    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) -
            m[1][0] * (m[0][1] * m[2][2] - m[0][2] * m[2][1]) +
            m[2][0] * (m[0][1] * m[1][2] - m[0][2] * m[1][1]));

}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> subtract(vector<double> a, vector<double> b)
{
    vector<double> ret(3);
    ret[0] = a[0] - b[0];
    ret[1] = a[1] - b[1];
    ret[2] = a[2] - b[2];
    return ret;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> regular_sequence(const int & interval, const vector<double> & tet)
{

    vector<double> out;

    int ng = tetrahedron_grid_count(interval);

    double t[12];
    double *tg;

    for(uint i=0; i< tet.size(); i++)
    {
        t[i] = tet[i];
    }

    tg = tetrahedron_grid (interval, t, ng);

    for(uint i=0; i< 3*ng; i++)
    {
        out.push_back(tg[i]);
    }

    return out;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
void regular_sequence2(const string & filename, const int & n, const int & ng)
{
    double t[12]={0,0,0,0,0,0,0,0,0,0,0,0};
    bool userr;

    //cout<<"Do you want to define a new teth? (0-No ; 1-Yes)"<<endl;
    //cin>>userr;
    userr=0;

    generate_tetrahedron(t, userr);

    double *tg;

    /*
    cout << "\n";
    cout << "TEST01:\n";
    cout << "  TETRAHEDRON_GRID can define a tetrahedral grid\n";
    cout << "  with N+1 points on a side, based on any tetrahedron.\n";

    //n = 10;
    cout << "  N = " << n << "\n";
    cout << "  NG = " << ng << "\n";
    */

    //r8mat_print ( 3, 4, t, "  Tetrahedron vertices:" );

    tg = tetrahedron_grid ( n, t, ng );

    //r83vec_print_part ( ng, tg, 20, "  Part of the grid point array:" );

    //r8mat_write ( filename, 3, ng, tg );

    ofstream outfile (filename);

    for (unsigned int i=0; i < 3*ng; i+=3)
        outfile << tg[i] << " " << tg[i+1] << " " << tg[i+2] << endl;

    outfile.close();

    //cout << "\n";
    //cout << "  Data written to the file \"" << filename << "\".\n";

    delete [] tg;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> CVT_sequence(const vector<double> & tet, const unsigned int & n, const int & it_max=100, const int & it_fixed=500)
{
    vector<double> out;

    //    n: the number of Voronoi cells.
    uint dim = 3;         //    dim: the spatial dimension.

    int batch = 1000;       //sets the maximum number of sample points generated at one time.

    int init = 3;
    //    INIT, specifies how the initial points are to be initialized.
    //    -1, 'RANDOM', using C++ RANDOM function;
    //     0, 'UNIFORM', using a simple uniform RNG;
    //     1, 'HALTON', from a Halton sequence;
    //     2, 'GRID', points from a grid;
    //     3, 'USER', call "user" routine;
    //     4, points are already initialized on input.

    int sample = 3;
    //    int SAMPLE, specifies how the sampling is done.
    //    -1, 'RANDOM', using C++ RANDOM function;
    //     0, 'UNIFORM', using a simple uniform RNG;
    //     1, 'HALTON', from a Halton sequence;
    //     2, 'GRID', points from a grid;
    //     3, 'USER', call "user" routine.

    int sample_num = n;     // the number of sample points.
    //int it_max =100;       // the maximum number of iterations.
    //int it_fixed =500;     //   the maximum number of iterations to take with a fixed set of sample points
    int seed;              // Input/output, int *SEED, the random number seed.
    double r[dim*n];        // Input/output, double R[DIM_NUM*N], the Voronoi cell generators.  On output, these have been modified
    int it_num;            // Output, int *IT_NUM, the number of iterations taken.  Generally, this will be equal to IT_MAX, unless the iteration tolerance was satisfied early.
    double it_diff;        // Output, double *IT_DIFF, the L2 norm of the difference between the iterates.
    double energy;         // Output, double *ENERGY,  the discrete "energy", divided by the number of sample points.

    double t[12];

    for(uint i=0; i< tet.size(); i++)
    {
        t[i] = tet[i];
    }

    cvt(dim,n,batch,init,sample,sample_num,it_max,it_fixed,&seed,r, &it_num, &it_diff, &energy, t);

    for(uint i=0; i< dim*n; i++)
    {
        out.push_back(r[i]);
    }

    return out;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> discrepancy_on_tet_CVT(const vector<double> & tet, const uint & n_cvt, const uint & index_fixed_vertex)
{
    vector<double> discrepancy;

    vector<double> subtet_bar(16);

    vector<double> volume_of_sub_tet(n_cvt);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    vector<uint> how_many_points(n_cvt);

    for(uint i=0;i<n_cvt;i++)
        how_many_points[i]=0;

    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

//cout<<"############### CVT ON TET ##############"<<endl;

    vector<double> sequence(3*n_cvt);

    string filename = "prova_cvt_discrepancy.xyz";
    ofstream fileoutput;
    fileoutput.open ( filename.c_str ( ) );

    uint dim = 3;         //    dim: the spatial dimension.
    int batch = 1000;       //sets the maximum number of sample points generated at one time.
    int init = 3;
    //    INIT, specifies how the initial points are to be initialized.
    //    -1, 'RANDOM', using C++ RANDOM function;
    //     0, 'UNIFORM', using a simple uniform RNG;
    //     1, 'HALTON', from a Halton sequence;
    //     2, 'GRID', points from a grid;
    //     3, 'USER', call "user" routine;
    //     4, points are already initialized on input.
    int sample = 3;
    //    int SAMPLE, specifies how the sampling is done.
    //    -1, 'RANDOM', using C++ RANDOM function;
    //     0, 'UNIFORM', using a simple uniform RNG;
    //     1, 'HALTON', from a Halton sequence;
    //     2, 'GRID', points from a grid;
    //     3, 'USER', call "user" routine.
    int sample_num = n_cvt;     // the number of sample points.
    int it_max =100;       // the maximum number of iterations.
    int it_fixed =500;     //   the maximum number of iterations to take with a fixed set of sample points
    int seed=1234;              // Input/output, int *SEED, the random number seed.
    double r[dim*n_cvt];        // Input/output, double R[DIM_NUM*N], the Voronoi cell generators.  On output, these have been modified
    int it_num;            // Output, int *IT_NUM, the number of iterations taken.  Generally, this will be equal to IT_MAX, unless the iteration tolerance was satisfied early.
    double it_diff;        // Output, double *IT_DIFF, the L2 norm of the difference between the iterates.
    double energy;         // Output, double *ENERGY,  the discrete "energy", divided by the number of sample points.

    double t[12];

    for(uint i=0; i< tet.size(); i++)
    {
        t[i] = tet[i];
    }

    cvt(dim,n_cvt,batch,init,sample,sample_num,it_max,it_fixed,&seed,r, &it_num, &it_diff, &energy, t);

    for(uint i=0; i< 3*n_cvt; i+=3)
    {
        sequence[i] = r[i];
        sequence[i+1] = r[i+1];
        sequence[i+2] = r[i+2];

        vector<double> temp = from_cartesian_to_barycentric(sequence[i],sequence[i+1],sequence[i+2], tet);

        coord_bar.push_back(temp[0]);
        coord_bar.push_back(temp[1]);
        coord_bar.push_back(temp[2]);
        coord_bar.push_back(temp[3]);

        fileoutput << setprecision(8) << sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<"\n";
    }
    fileoutput.close();


// CONTROLLO SE LE COORDINATE BARICENTRICHE CALCOLATE A PARTIRE DA QUELLE CARTESIANE SONO SENSATE
/*    vector<double> have_sense(3*n_cvt);

    string filename_test = "have_sense.xyz";
    ofstream fileoutput_tets;
    fileoutput_tets.open ( filename_test.c_str ( ) );

    uint l=0;
    for(unsigned int i = 0; i < (n_cvt*3) ; i+=3)
    {
        double aa = coord_bar[l];
        double bb = coord_bar[l+1];
        double cc = coord_bar[l+2];
        double dd = coord_bar[l+3];

        have_sense[i] = tet[0]*aa + tet[3]*bb + tet[6]*cc + tet[9]*dd;
        have_sense[i+1] = tet[1]*aa + tet[4]*bb + tet[7]*cc + tet[10]*dd;
        have_sense[i+2] = tet[2]*aa + tet[5]*bb + tet[8]*cc + tet[11]*dd;

        fileoutput_tets << setprecision(8) << have_sense[i] <<" "<<have_sense[i+1]<<" "<<have_sense[i+2]<<"\n";

        l+=4;
    }

    fileoutput_tets.close();
    */
// IN have_sense VENGONO GLI STESSI PUNTI DI sequence ... OTTIMO

    uint k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    {
        vector<double> subtet_cart;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];

        if(index_fixed_vertex==0)
        {
            subtet_bar[0]= 1;               // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= a;
            subtet_bar[5]= 0;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-a;

            subtet_bar[8]= a;
            subtet_bar[9]= 1-a;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= a;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-a;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,1,0,0) in coordinate baricentriche
            subtet_bar[1]= 1;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= s;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-s;

            subtet_bar[8]= 1-s;
            subtet_bar[9]= s;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= s;
            subtet_bar[14]= 1-s;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,1,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 1;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= 0;
            subtet_bar[6]= t;
            subtet_bar[7]= 1-t;

            subtet_bar[8]= 1-t;
            subtet_bar[9]= 0;
            subtet_bar[10]= t;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= 1-t;
            subtet_bar[14]= t;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,0,1) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 1;

            subtet_bar[4]= 0;
            subtet_bar[5]= 1-u;
            subtet_bar[6]= 0;
            subtet_bar[7]= u;

            subtet_bar[8]= 1-u;
            subtet_bar[9]= 0;
            subtet_bar[10]= 0;
            subtet_bar[11]= u;

            subtet_bar[12]= 0;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-u;
            subtet_bar[15]= u;
        }

        vert0[0] = tet[0]*subtet_bar[0] + tet[3]*subtet_bar[1] + tet[6]*subtet_bar[2] + tet[9]*subtet_bar[3];
        vert0[1] = tet[1]*subtet_bar[0] + tet[4]*subtet_bar[1] + tet[7]*subtet_bar[2] + tet[10]*subtet_bar[3];
        vert0[2] = tet[2]*subtet_bar[0] + tet[5]*subtet_bar[1] + tet[8]*subtet_bar[2] + tet[11]*subtet_bar[3];

        vert1[0] = tet[0]*subtet_bar[4] + tet[3]*subtet_bar[5] + tet[6]*subtet_bar[6] + tet[9]*subtet_bar[7];
        vert1[1] = tet[1]*subtet_bar[4] + tet[4]*subtet_bar[5] + tet[7]*subtet_bar[6] + tet[10]*subtet_bar[7];
        vert1[2] = tet[2]*subtet_bar[4] + tet[5]*subtet_bar[5] + tet[8]*subtet_bar[6] + tet[11]*subtet_bar[7];

        vert2[0]=tet[0]*subtet_bar[8] + tet[3]*subtet_bar[9] + tet[6]*subtet_bar[10] + tet[9]*subtet_bar[11];
        vert2[1]=tet[1]*subtet_bar[8] + tet[4]*subtet_bar[9] + tet[7]*subtet_bar[10] + tet[10]*subtet_bar[11];
        vert2[2]=tet[2]*subtet_bar[8] + tet[5]*subtet_bar[9] + tet[8]*subtet_bar[10] + tet[11]*subtet_bar[11];

        vert3[0]=tet[0]*subtet_bar[12] + tet[3]*subtet_bar[13] + tet[6]*subtet_bar[14] + tet[9]*subtet_bar[15];
        vert3[1]=tet[1]*subtet_bar[12] + tet[4]*subtet_bar[13] + tet[7]*subtet_bar[14] + tet[10]*subtet_bar[15];
        vert3[2]=tet[2]*subtet_bar[12] + tet[5]*subtet_bar[13] + tet[8]*subtet_bar[14] + tet[11]*subtet_bar[15];

        subtet_cart.insert(subtet_cart.end(), vert0.begin(),vert0.end());
        subtet_cart.insert(subtet_cart.end(), vert1.begin(),vert1.end());
        subtet_cart.insert(subtet_cart.end(), vert2.begin(),vert2.end());
        subtet_cart.insert(subtet_cart.end(), vert3.begin(),vert3.end());

        // Calcolo il volume del subtet in coordinate cartesiane: subtet_cart:
        volume_of_sub_tet[k] = volume_of_tet(vert0,vert1,vert2,vert3);

        //ora devo verificare quanti (e quali?) punti in coordinate cart che sono in sequence stanno dentro al tet subtet_cart
        //cout<<"TET: "<<endl<<subtet_cart[0]<<","<<subtet_cart[1]<<","<<subtet_cart[2]<<","<<endl<<subtet_cart[3]<<","<<subtet_cart[4]<<","<<subtet_cart[5]<<","<<endl<<subtet_cart[6]<<","<<subtet_cart[7]<<","<<subtet_cart[8]<<","<<endl<<subtet_cart[9]<<","<<subtet_cart[10]<<","<<subtet_cart[11]<<endl;
        for(uint j=0 ; j<sequence.size() ; j+=3)
        {
            how_many_points[k] += point_is_in_teth(subtet_cart, sequence[j], sequence[j+1], sequence[j+2]);
        }
        k++;
    }

    // ora si dovrebbe calcolare la discrepanza come sup: per ogni punto della sequenza che crea un subtet prendo il sup di:
    // (how_many_points[k] - num_sobol * volume_of_sub_tet):
    for(uint i = 0; i< how_many_points.size(); i++)
    {
        if(volume_of_sub_tet[i]!=0) //cubi degeneri
        {
            discrepancy.push_back( abs(how_many_points[i] - n_cvt * (volume_of_sub_tet[i]/vol_of_tet)));   // il -1 serve per eliminare dal conteggio il vertice
            //cout<<"discrepanza_CVT = "<<discrepancy[i]<<"...how_many_points[i] ="<<how_many_points[i]<<"...volume_of_sub_tet[i]="<<volume_of_sub_tet[i]<<endl;
        }
    }

    /*
    uint kk=0;
    for(uint i = 0; i< n_cvt; i++)
    {
        if(volume_of_sub_tet[i]>0)
        {
            cout<<"discrepanza_sobol = "<<discrepancy[kk]<<
                  " ... how_many_points[i] ="<<how_many_points[i]<<
                  " ... PREVISTI: "<<n_cvt * (volume_of_sub_tet[i]/vol_of_tet)<<
                  " ... n_CVT = "<<n_cvt<<
                  " ... volume_of_sub_tet[i]="<<volume_of_sub_tet[i]<<
                  " ... vol_of_tet= "<<vol_of_tet<<endl;
            kk++;
        }
    }*/

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> discrepancy_on_tet_CVT_with_TURK(const vector<double> & tet, const uint & n_cvt, const uint & index_fixed_vertex)
{
    vector<double> discrepancy;

    vector<double> subtet_bar(16);

    vector<double> volume_of_sub_tet(n_cvt);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    vector<uint> how_many_points(n_cvt);

    for(uint i=0;i<n_cvt;i++)
        how_many_points[i]=0;

    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

//cout<<"############### CVT ON TET ##############"<<endl;

    vector<double> sequence(3*n_cvt);

    string filename = "prova_cvt_discrepancy_with_TURK.xyz";
    ofstream fileoutput;
    fileoutput.open ( filename.c_str ( ) );

    uint dim = 3;         //    dim: the spatial dimension.
    int batch = 1000;       //sets the maximum number of sample points generated at one time.
    int init = 3;
    //    INIT, specifies how the initial points are to be initialized.
    //    -1, 'RANDOM', using C++ RANDOM function;
    //     0, 'UNIFORM', using a simple uniform RNG;
    //     1, 'HALTON', from a Halton sequence;
    //     2, 'GRID', points from a grid;
    //     3, 'USER', call "user" routine;
    //     4, points are already initialized on input.
    int sample = 3;
    //    int SAMPLE, specifies how the sampling is done.
    //    -1, 'RANDOM', using C++ RANDOM function;
    //     0, 'UNIFORM', using a simple uniform RNG;
    //     1, 'HALTON', from a Halton sequence;
    //     2, 'GRID', points from a grid;
    //     3, 'USER', call "user" routine.
    int sample_num = n_cvt;     // the number of sample points.
    int it_max =100;       // the maximum number of iterations.
    int it_fixed =500;     //   the maximum number of iterations to take with a fixed set of sample points
    int seed=1234;              // Input/output, int *SEED, the random number seed.
    double r[dim*n_cvt];        // Input/output, double R[DIM_NUM*N], the Voronoi cell generators.  On output, these have been modified
    int it_num;            // Output, int *IT_NUM, the number of iterations taken.  Generally, this will be equal to IT_MAX, unless the iteration tolerance was satisfied early.
    double it_diff;        // Output, double *IT_DIFF, the L2 norm of the difference between the iterates.
    double energy;         // Output, double *ENERGY,  the discrete "energy", divided by the number of sample points.

    double t[12];

    for(uint i=0; i< tet.size(); i++)
    {
        t[i] = tet[i];
    }

    cvt2(dim,n_cvt,batch,init,sample,sample_num,it_max,it_fixed,&seed,r, &it_num, &it_diff, &energy, t);

    for(uint i=0; i< 3*n_cvt; i+=3)
    {
        sequence[i] = r[i];
        sequence[i+1] = r[i+1];
        sequence[i+2] = r[i+2];

        vector<double> temp = from_cartesian_to_barycentric(sequence[i],sequence[i+1],sequence[i+2], tet);

        coord_bar.push_back(temp[0]);
        coord_bar.push_back(temp[1]);
        coord_bar.push_back(temp[2]);
        coord_bar.push_back(temp[3]);

        fileoutput << setprecision(8) << sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<"\n";
    }
    fileoutput.close();


// CONTROLLO SE LE COORDINATE BARICENTRICHE CALCOLATE A PARTIRE DA QUELLE CARTESIANE SONO SENSATE
    vector<double> have_sense(3*n_cvt);

    string filename_test = "have_sense.xyz";
    ofstream fileoutput_tets;
    fileoutput_tets.open ( filename_test.c_str ( ) );

    uint l=0;
    for(unsigned int i = 0; i < (n_cvt*3) ; i+=3)
    {
        double aa = coord_bar[l];
        double bb = coord_bar[l+1];
        double cc = coord_bar[l+2];
        double dd = coord_bar[l+3];

        have_sense[i] = tet[0]*aa + tet[3]*bb + tet[6]*cc + tet[9]*dd;
        have_sense[i+1] = tet[1]*aa + tet[4]*bb + tet[7]*cc + tet[10]*dd;
        have_sense[i+2] = tet[2]*aa + tet[5]*bb + tet[8]*cc + tet[11]*dd;

        fileoutput_tets << setprecision(8) << have_sense[i] <<" "<<have_sense[i+1]<<" "<<have_sense[i+2]<<"\n";

        l+=4;
    }

    fileoutput_tets.close();

// IN have_sense VENGONO GLI STESSI PUNTI DI sequence ... OTTIMO

    uint k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    {
        vector<double> subtet_cart;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];

        if(index_fixed_vertex==0)
        {
            subtet_bar[0]= 1;               // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= a;
            subtet_bar[5]= 0;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-a;

            subtet_bar[8]= a;
            subtet_bar[9]= 1-a;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= a;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-a;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,1,0,0) in coordinate baricentriche
            subtet_bar[1]= 1;
            subtet_bar[2]= 0;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= s;
            subtet_bar[6]= 0;
            subtet_bar[7]= 1-s;

            subtet_bar[8]= 1-s;
            subtet_bar[9]= s;
            subtet_bar[10]= 0;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= s;
            subtet_bar[14]= 1-s;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,1,0) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 1;
            subtet_bar[3]= 0;

            subtet_bar[4]= 0;
            subtet_bar[5]= 0;
            subtet_bar[6]= t;
            subtet_bar[7]= 1-t;

            subtet_bar[8]= 1-t;
            subtet_bar[9]= 0;
            subtet_bar[10]= t;
            subtet_bar[11]= 0;

            subtet_bar[12]= 0;
            subtet_bar[13]= 1-t;
            subtet_bar[14]= t;
            subtet_bar[15]= 0;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar[0]= 0;               // fissiamo il vertice (0,0,0,1) in coordinate baricentriche
            subtet_bar[1]= 0;
            subtet_bar[2]= 0;
            subtet_bar[3]= 1;

            subtet_bar[4]= 0;
            subtet_bar[5]= 1-u;
            subtet_bar[6]= 0;
            subtet_bar[7]= u;

            subtet_bar[8]= 1-u;
            subtet_bar[9]= 0;
            subtet_bar[10]= 0;
            subtet_bar[11]= u;

            subtet_bar[12]= 0;
            subtet_bar[13]= 0;
            subtet_bar[14]= 1-u;
            subtet_bar[15]= u;
        }

        vert0[0] = tet[0]*subtet_bar[0] + tet[3]*subtet_bar[1] + tet[6]*subtet_bar[2] + tet[9]*subtet_bar[3];
        vert0[1] = tet[1]*subtet_bar[0] + tet[4]*subtet_bar[1] + tet[7]*subtet_bar[2] + tet[10]*subtet_bar[3];
        vert0[2] = tet[2]*subtet_bar[0] + tet[5]*subtet_bar[1] + tet[8]*subtet_bar[2] + tet[11]*subtet_bar[3];

        vert1[0] = tet[0]*subtet_bar[4] + tet[3]*subtet_bar[5] + tet[6]*subtet_bar[6] + tet[9]*subtet_bar[7];
        vert1[1] = tet[1]*subtet_bar[4] + tet[4]*subtet_bar[5] + tet[7]*subtet_bar[6] + tet[10]*subtet_bar[7];
        vert1[2] = tet[2]*subtet_bar[4] + tet[5]*subtet_bar[5] + tet[8]*subtet_bar[6] + tet[11]*subtet_bar[7];

        vert2[0]=tet[0]*subtet_bar[8] + tet[3]*subtet_bar[9] + tet[6]*subtet_bar[10] + tet[9]*subtet_bar[11];
        vert2[1]=tet[1]*subtet_bar[8] + tet[4]*subtet_bar[9] + tet[7]*subtet_bar[10] + tet[10]*subtet_bar[11];
        vert2[2]=tet[2]*subtet_bar[8] + tet[5]*subtet_bar[9] + tet[8]*subtet_bar[10] + tet[11]*subtet_bar[11];

        vert3[0]=tet[0]*subtet_bar[12] + tet[3]*subtet_bar[13] + tet[6]*subtet_bar[14] + tet[9]*subtet_bar[15];
        vert3[1]=tet[1]*subtet_bar[12] + tet[4]*subtet_bar[13] + tet[7]*subtet_bar[14] + tet[10]*subtet_bar[15];
        vert3[2]=tet[2]*subtet_bar[12] + tet[5]*subtet_bar[13] + tet[8]*subtet_bar[14] + tet[11]*subtet_bar[15];

        subtet_cart.insert(subtet_cart.end(), vert0.begin(),vert0.end());
        subtet_cart.insert(subtet_cart.end(), vert1.begin(),vert1.end());
        subtet_cart.insert(subtet_cart.end(), vert2.begin(),vert2.end());
        subtet_cart.insert(subtet_cart.end(), vert3.begin(),vert3.end());

        // Calcolo il volume del subtet in coordinate cartesiane: subtet_cart:
        volume_of_sub_tet[k] = volume_of_tet(vert0,vert1,vert2,vert3);

        //ora devo verificare quanti (e quali?) punti in coordinate cart che sono in sequence stanno dentro al tet subtet_cart
        //cout<<"TET: "<<endl<<subtet_cart[0]<<","<<subtet_cart[1]<<","<<subtet_cart[2]<<","<<endl<<subtet_cart[3]<<","<<subtet_cart[4]<<","<<subtet_cart[5]<<","<<endl<<subtet_cart[6]<<","<<subtet_cart[7]<<","<<subtet_cart[8]<<","<<endl<<subtet_cart[9]<<","<<subtet_cart[10]<<","<<subtet_cart[11]<<endl;
        for(uint j=0 ; j<sequence.size() ; j+=3)
        {
            how_many_points[k] += point_is_in_teth(subtet_cart, sequence[j], sequence[j+1], sequence[j+2]);
        }
        k++;
    }

    // ora si dovrebbe calcolare la discrepanza come sup: per ogni punto della sequenza che crea un subtet prendo il sup di:
    // (how_many_points[k] - num_sobol * volume_of_sub_tet):
    for(uint i = 0; i< how_many_points.size(); i++)
    {
        if(volume_of_sub_tet[i]!=0) //cubi degeneri
        {
            discrepancy.push_back( abs(how_many_points[i] - n_cvt * (volume_of_sub_tet[i]/vol_of_tet)));   // il -1 serve per eliminare dal conteggio il vertice
            //cout<<"discrepanza_CVT = "<<discrepancy[i]<<"...how_many_points[i] ="<<how_many_points[i]<<"...volume_of_sub_tet[i]="<<volume_of_sub_tet[i]<<endl;
        }
    }

    /*
    uint kk=0;
    for(uint i = 0; i< n_cvt; i++)
    {
        if(volume_of_sub_tet[i]>0)
        {
            cout<<"discrepanza_sobol = "<<discrepancy[kk]<<
                  " ... how_many_points[i] ="<<how_many_points[i]<<
                  " ... PREVISTI: "<<n_cvt * (volume_of_sub_tet[i]/vol_of_tet)<<
                  " ... n_CVT = "<<n_cvt<<
                  " ... volume_of_sub_tet[i]="<<volume_of_sub_tet[i]<<
                  " ... vol_of_tet= "<<vol_of_tet<<endl;
            kk++;
        }
    }*/

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<vector<double>> discrepancy_on_tet_CVT_with_TURK_point_is_vertex(const vector<double> & tet, const uint & n_cvt, const uint & index_fixed_vertex)
{
    vector<vector<double>> discrepancy(3);

    vector<double> subtet_bar1(16);
    vector<double> subtet_bar2(16);
    vector<double> subtet_bar3(16);

    vector<double> volume_of_sub_tet_1(n_cvt);
    vector<double> volume_of_sub_tet_2(n_cvt);
    vector<double> volume_of_sub_tet_3(n_cvt);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    vector<uint> how_many_points(n_cvt);

    for(uint i=0;i<n_cvt;i++)
        how_many_points[i]=0;

    vector<uint> how_many_points_1 = how_many_points;
    vector<uint> how_many_points_2 = how_many_points;
    vector<uint> how_many_points_3 = how_many_points;

    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

    //cout<<"############### CVT SEQUENCE ON TET ##############"<<endl;

    vector<double> sequence(3*n_cvt);

    string filename = "prova_cvt_discrepancy2_with_TURK.xyz";
    ofstream fileoutput;
    fileoutput.open ( filename.c_str ( ) );

    uint dim = 3;         //    dim: the spatial dimension.
    int batch = 1000;       //sets the maximum number of sample points generated at one time.
    int init = 3;
    //    INIT, specifies how the initial points are to be initialized.
    //    -1, 'RANDOM', using C++ RANDOM function;
    //     0, 'UNIFORM', using a simple uniform RNG;
    //     1, 'HALTON', from a Halton sequence;
    //     2, 'GRID', points from a grid;
    //     3, 'USER', call "user" routine;
    //     4, points are already initialized on input.
    int sample = 3;
    //    int SAMPLE, specifies how the sampling is done.
    //    -1, 'RANDOM', using C++ RANDOM function;
    //     0, 'UNIFORM', using a simple uniform RNG;
    //     1, 'HALTON', from a Halton sequence;
    //     2, 'GRID', points from a grid;
    //     3, 'USER', call "user" routine.
    int sample_num = n_cvt;     // the number of sample points.
    int it_max =100;       // the maximum number of iterations.
    int it_fixed =500;     //   the maximum number of iterations to take with a fixed set of sample points
    int seed=1234;              // Input/output, int *SEED, the random number seed.
    double r[dim*n_cvt];        // Input/output, double R[DIM_NUM*N], the Voronoi cell generators.  On output, these have been modified
    int it_num;            // Output, int *IT_NUM, the number of iterations taken.  Generally, this will be equal to IT_MAX, unless the iteration tolerance was satisfied early.
    double it_diff;        // Output, double *IT_DIFF, the L2 norm of the difference between the iterates.
    double energy;         // Output, double *ENERGY,  the discrete "energy", divided by the number of sample points.

    double t[12];

    for(uint i=0; i< tet.size(); i++)
    {
        t[i] = tet[i];
    }

    cvt2(dim,n_cvt,batch,init,sample,sample_num,it_max,it_fixed,&seed,r, &it_num, &it_diff, &energy, t);

    for(uint i=0; i< 3*n_cvt; i+=3)
    {
        sequence[i] = r[i];
        sequence[i+1] = r[i+1];
        sequence[i+2] = r[i+2];

        vector<double> temp = from_cartesian_to_barycentric(sequence[i],sequence[i+1],sequence[i+2],tet);

        coord_bar.push_back(temp[0]);
        coord_bar.push_back(temp[1]);
        coord_bar.push_back(temp[2]);
        coord_bar.push_back(temp[3]);

        fileoutput << setprecision(8) << sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<"\n";
    }
    fileoutput.close();



    uint k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    {
        vector<double> subtet_cart_1;
        vector<double> subtet_cart_2;
        vector<double> subtet_cart_3;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];

        if(index_fixed_vertex==0)
        {
            subtet_bar1[0]= 1;    subtet_bar2[0]= 1;    subtet_bar3[0]= 1;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= a;    subtet_bar2[8]= a;    subtet_bar3[8]= a;
            subtet_bar1[9]= 1-a;  subtet_bar2[9]= 1-a;  subtet_bar3[9]= 0;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 1-a;

            subtet_bar1[12]= a;   subtet_bar2[12]= a;   subtet_bar3[12]= a;
            subtet_bar1[13]= 0;   subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= 1-a; subtet_bar2[14]= 0;   subtet_bar3[14]= 1-a;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-a; subtet_bar3[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 1;    subtet_bar2[1]= 1;    subtet_bar3[1]= 1;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-s;  subtet_bar2[8]= 1-s;  subtet_bar3[8]= 0;
            subtet_bar1[9]= s;    subtet_bar2[9]= s;    subtet_bar3[9]= s;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 1-s;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= s;   subtet_bar2[13]= s;   subtet_bar3[13]= s;
            subtet_bar1[14]= 1-s; subtet_bar2[14]= 0;   subtet_bar3[14]= 1-s;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-s; subtet_bar3[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 1;    subtet_bar2[2]= 1;    subtet_bar3[2]= 1;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-t;  subtet_bar2[8]= 1-t;  subtet_bar3[8]= 0;
            subtet_bar1[9]= 0;    subtet_bar2[9]= 0;    subtet_bar3[9]= 1-t;
            subtet_bar1[10]= t;   subtet_bar2[10]= t;   subtet_bar3[10]= t;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 0;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= 1-t; subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= t;   subtet_bar2[14]= t;   subtet_bar3[14]= t;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-t; subtet_bar3[15]= 1-t;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 1;    subtet_bar2[3]= 1;    subtet_bar3[3]= 1;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-u;  subtet_bar2[8]= 1-u;  subtet_bar3[8]= 0;
            subtet_bar1[9]= 0;    subtet_bar2[9]= 0;    subtet_bar3[9]= 1-u;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= u;   subtet_bar2[11]= u;   subtet_bar3[11]= u;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= 1-u; subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= 0;   subtet_bar2[14]= 1-u; subtet_bar3[14]= 1-u;
            subtet_bar1[15]= u;   subtet_bar2[15]= u;   subtet_bar3[15]= u;
        }
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_1=vert0; vector<double> vert1_1=vert1; vector<double> vert2_1=vert2; vector<double> vert3_1=vert3;
        vert0_1[0] = tet[0]*subtet_bar1[0] + tet[3]*subtet_bar1[1] + tet[6]*subtet_bar1[2] + tet[9]*subtet_bar1[3];
        vert0_1[1] = tet[1]*subtet_bar1[0] + tet[4]*subtet_bar1[1] + tet[7]*subtet_bar1[2] + tet[10]*subtet_bar1[3];
        vert0_1[2] = tet[2]*subtet_bar1[0] + tet[5]*subtet_bar1[1] + tet[8]*subtet_bar1[2] + tet[11]*subtet_bar1[3];
        vert1_1[0] = tet[0]*subtet_bar1[4] + tet[3]*subtet_bar1[5] + tet[6]*subtet_bar1[6] + tet[9]*subtet_bar1[7];
        vert1_1[1] = tet[1]*subtet_bar1[4] + tet[4]*subtet_bar1[5] + tet[7]*subtet_bar1[6] + tet[10]*subtet_bar1[7];
        vert1_1[2] = tet[2]*subtet_bar1[4] + tet[5]*subtet_bar1[5] + tet[8]*subtet_bar1[6] + tet[11]*subtet_bar1[7];
        vert2_1[0] = tet[0]*subtet_bar1[8] + tet[3]*subtet_bar1[9] + tet[6]*subtet_bar1[10] + tet[9]*subtet_bar1[11];
        vert2_1[1] = tet[1]*subtet_bar1[8] + tet[4]*subtet_bar1[9] + tet[7]*subtet_bar1[10] + tet[10]*subtet_bar1[11];
        vert2_1[2] = tet[2]*subtet_bar1[8] + tet[5]*subtet_bar1[9] + tet[8]*subtet_bar1[10] + tet[11]*subtet_bar1[11];
        vert3_1[0] = tet[0]*subtet_bar1[12] + tet[3]*subtet_bar1[13] + tet[6]*subtet_bar1[14] + tet[9]*subtet_bar1[15];
        vert3_1[1] = tet[1]*subtet_bar1[12] + tet[4]*subtet_bar1[13] + tet[7]*subtet_bar1[14] + tet[10]*subtet_bar1[15];
        vert3_1[2] = tet[2]*subtet_bar1[12] + tet[5]*subtet_bar1[13] + tet[8]*subtet_bar1[14] + tet[11]*subtet_bar1[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_2=vert0; vector<double> vert1_2=vert1; vector<double> vert2_2=vert2; vector<double> vert3_2=vert3;
        vert0_2[0] = tet[0]*subtet_bar2[0] + tet[3]*subtet_bar2[1] + tet[6]*subtet_bar2[2] + tet[9]*subtet_bar2[3];
        vert0_2[1] = tet[1]*subtet_bar2[0] + tet[4]*subtet_bar2[1] + tet[7]*subtet_bar2[2] + tet[10]*subtet_bar2[3];
        vert0_2[2] = tet[2]*subtet_bar2[0] + tet[5]*subtet_bar2[1] + tet[8]*subtet_bar2[2] + tet[11]*subtet_bar2[3];
        vert1_2[0] = tet[0]*subtet_bar2[4] + tet[3]*subtet_bar2[5] + tet[6]*subtet_bar2[6] + tet[9]*subtet_bar2[7];
        vert1_2[1] = tet[1]*subtet_bar2[4] + tet[4]*subtet_bar2[5] + tet[7]*subtet_bar2[6] + tet[10]*subtet_bar2[7];
        vert1_2[2] = tet[2]*subtet_bar2[4] + tet[5]*subtet_bar2[5] + tet[8]*subtet_bar2[6] + tet[11]*subtet_bar2[7];
        vert2_2[0] = tet[0]*subtet_bar2[8] + tet[3]*subtet_bar2[9] + tet[6]*subtet_bar2[10] + tet[9]*subtet_bar2[11];
        vert2_2[1] = tet[1]*subtet_bar2[8] + tet[4]*subtet_bar2[9] + tet[7]*subtet_bar2[10] + tet[10]*subtet_bar2[11];
        vert2_2[2] = tet[2]*subtet_bar2[8] + tet[5]*subtet_bar2[9] + tet[8]*subtet_bar2[10] + tet[11]*subtet_bar2[11];
        vert3_2[0] = tet[0]*subtet_bar2[12] + tet[3]*subtet_bar2[13] + tet[6]*subtet_bar2[14] + tet[9]*subtet_bar2[15];
        vert3_2[1] = tet[1]*subtet_bar2[12] + tet[4]*subtet_bar2[13] + tet[7]*subtet_bar2[14] + tet[10]*subtet_bar2[15];
        vert3_2[2] = tet[2]*subtet_bar2[12] + tet[5]*subtet_bar2[13] + tet[8]*subtet_bar2[14] + tet[11]*subtet_bar2[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_3=vert0; vector<double> vert1_3=vert1; vector<double> vert2_3=vert2; vector<double> vert3_3=vert3;
        vert0_3[0] = tet[0]*subtet_bar3[0] + tet[3]*subtet_bar3[1] + tet[6]*subtet_bar3[2] + tet[9]*subtet_bar3[3];
        vert0_3[1] = tet[1]*subtet_bar3[0] + tet[4]*subtet_bar3[1] + tet[7]*subtet_bar3[2] + tet[10]*subtet_bar3[3];
        vert0_3[2] = tet[2]*subtet_bar3[0] + tet[5]*subtet_bar3[1] + tet[8]*subtet_bar3[2] + tet[11]*subtet_bar3[3];
        vert1_3[0] = tet[0]*subtet_bar3[4] + tet[3]*subtet_bar3[5] + tet[6]*subtet_bar3[6] + tet[9]*subtet_bar3[7];
        vert1_3[1] = tet[1]*subtet_bar3[4] + tet[4]*subtet_bar3[5] + tet[7]*subtet_bar3[6] + tet[10]*subtet_bar3[7];
        vert1_3[2] = tet[2]*subtet_bar3[4] + tet[5]*subtet_bar3[5] + tet[8]*subtet_bar3[6] + tet[11]*subtet_bar3[7];
        vert2_3[0] = tet[0]*subtet_bar3[8] + tet[3]*subtet_bar3[9] + tet[6]*subtet_bar3[10] + tet[9]*subtet_bar3[11];
        vert2_3[1] = tet[1]*subtet_bar3[8] + tet[4]*subtet_bar3[9] + tet[7]*subtet_bar3[10] + tet[10]*subtet_bar3[11];
        vert2_3[2] = tet[2]*subtet_bar3[8] + tet[5]*subtet_bar3[9] + tet[8]*subtet_bar3[10] + tet[11]*subtet_bar3[11];
        vert3_3[0] = tet[0]*subtet_bar3[12] + tet[3]*subtet_bar3[13] + tet[6]*subtet_bar3[14] + tet[9]*subtet_bar3[15];
        vert3_3[1] = tet[1]*subtet_bar3[12] + tet[4]*subtet_bar3[13] + tet[7]*subtet_bar3[14] + tet[10]*subtet_bar3[15];
        vert3_3[2] = tet[2]*subtet_bar3[12] + tet[5]*subtet_bar3[13] + tet[8]*subtet_bar3[14] + tet[11]*subtet_bar3[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

        subtet_cart_1.insert(subtet_cart_1.end(), vert0_1.begin(),vert0_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert1_1.begin(),vert1_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert2_1.begin(),vert2_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert3_1.begin(),vert3_1.end());
        // //////////////////////////////////////////////////////////////////////
        subtet_cart_2.insert(subtet_cart_2.end(), vert0_2.begin(),vert0_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert1_2.begin(),vert1_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert2_2.begin(),vert2_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert3_2.begin(),vert3_2.end());
        // ///////////////////////////////////////////////////////////////////////
        subtet_cart_3.insert(subtet_cart_3.end(), vert0_3.begin(),vert0_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert1_3.begin(),vert1_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert2_3.begin(),vert2_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert3_3.begin(),vert3_3.end());

        // Calcolo il volume del subtet in coordinate cartesiane: subtet_cart:
        volume_of_sub_tet_1[k] = volume_of_tet(vert0_1,vert1_1,vert2_1,vert3_1);
        volume_of_sub_tet_2[k] = volume_of_tet(vert0_2,vert1_2,vert2_2,vert3_2);
        volume_of_sub_tet_3[k] = volume_of_tet(vert0_3,vert1_3,vert2_3,vert3_3);

        for(uint j=0 ; j<sequence.size() ; j+=3)
        {
            how_many_points_1[k] += point_is_in_teth(subtet_cart_1, sequence[j], sequence[j+1], sequence[j+2]);
            how_many_points_2[k] += point_is_in_teth(subtet_cart_2, sequence[j], sequence[j+1], sequence[j+2]);
            how_many_points_3[k] += point_is_in_teth(subtet_cart_3, sequence[j], sequence[j+1], sequence[j+2]);
        }
        k++;
    }

    for(uint i = 0; i< how_many_points_1.size(); i++)
   {
        if(volume_of_sub_tet_1[i]!=0) //cubi degeneri
        {
            discrepancy.at(0).push_back(abs(how_many_points_1[i] - n_cvt * (volume_of_sub_tet_1[i]/vol_of_tet)));
        }
        if(volume_of_sub_tet_2[i]!=0) //cubi degeneri
        {
            discrepancy.at(1).push_back(abs(how_many_points_2[i] - n_cvt * (volume_of_sub_tet_2[i]/vol_of_tet)));
        }
        if(volume_of_sub_tet_3[i]!=0) //cubi degeneri
        {
            discrepancy.at(2).push_back(abs(how_many_points_3[i] - n_cvt * (volume_of_sub_tet_3[i]/vol_of_tet)));
        }
    }

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////

// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<vector<double>> discrepancy_on_tet_CVT2(const vector<double> & tet, const uint & n_cvt, const uint & index_fixed_vertex)
{
    vector<vector<double>> discrepancy(3);

    vector<double> subtet_bar1(16);
    vector<double> subtet_bar2(16);
    vector<double> subtet_bar3(16);

    vector<double> volume_of_sub_tet_1(n_cvt);
    vector<double> volume_of_sub_tet_2(n_cvt);
    vector<double> volume_of_sub_tet_3(n_cvt);

    vector<double> vert0(3);
    vert0[0]=tet[0];           // fissiamo il primo vertice di tet in coordinate cartesiane
    vert0[1]=tet[1];
    vert0[2]=tet[2];
    vector<double> vert1(3);
    vert1[0]=tet[3];           // Inizializzo con il tet "principale" (perchè mi serve per il calcolo del volume del tet principale)
    vert1[1]=tet[4];
    vert1[2]=tet[5];
    vector<double> vert2(3);
    vert2[0]=tet[6];           // Inizializzo
    vert2[1]=tet[7];
    vert2[2]=tet[8];
    vector<double> vert3(3);
    vert3[0]=tet[9];           // Inizializzo
    vert3[1]=tet[10];
    vert3[2]=tet[11];

    vector<uint> how_many_points(n_cvt);

    for(uint i=0;i<n_cvt;i++)
        how_many_points[i]=0;

    vector<uint> how_many_points_1 = how_many_points;
    vector<uint> how_many_points_2 = how_many_points;
    vector<uint> how_many_points_3 = how_many_points;

    vector<double> coord_bar;        //coordinate baricentriche della sequenza di punti che genera sobol

    double vol_of_tet = volume_of_tet(vert0,vert1,vert2,vert3);

    //cout<<"############### CVT SEQUENCE ON TET ##############"<<endl;

    vector<double> sequence(3*n_cvt);

    string filename = "prova_cvt_discrepancy2.xyz";
    ofstream fileoutput;
    fileoutput.open ( filename.c_str ( ) );

    uint dim = 3;         //    dim: the spatial dimension.
    int batch = 1000;       //sets the maximum number of sample points generated at one time.
    int init = 3;
    //    INIT, specifies how the initial points are to be initialized.
    //    -1, 'RANDOM', using C++ RANDOM function;
    //     0, 'UNIFORM', using a simple uniform RNG;
    //     1, 'HALTON', from a Halton sequence;
    //     2, 'GRID', points from a grid;
    //     3, 'USER', call "user" routine;
    //     4, points are already initialized on input.
    int sample = 3;
    //    int SAMPLE, specifies how the sampling is done.
    //    -1, 'RANDOM', using C++ RANDOM function;
    //     0, 'UNIFORM', using a simple uniform RNG;
    //     1, 'HALTON', from a Halton sequence;
    //     2, 'GRID', points from a grid;
    //     3, 'USER', call "user" routine.
    int sample_num = n_cvt;     // the number of sample points.
    int it_max =100;       // the maximum number of iterations.
    int it_fixed =500;     //   the maximum number of iterations to take with a fixed set of sample points
    int seed=1234;              // Input/output, int *SEED, the random number seed.
    double r[dim*n_cvt];        // Input/output, double R[DIM_NUM*N], the Voronoi cell generators.  On output, these have been modified
    int it_num;            // Output, int *IT_NUM, the number of iterations taken.  Generally, this will be equal to IT_MAX, unless the iteration tolerance was satisfied early.
    double it_diff;        // Output, double *IT_DIFF, the L2 norm of the difference between the iterates.
    double energy;         // Output, double *ENERGY,  the discrete "energy", divided by the number of sample points.

    double t[12];

    for(uint i=0; i< tet.size(); i++)
    {
        t[i] = tet[i];
    }

    cvt(dim,n_cvt,batch,init,sample,sample_num,it_max,it_fixed,&seed,r, &it_num, &it_diff, &energy, t);

    for(uint i=0; i< 3*n_cvt; i+=3)
    {
        sequence[i] = r[i];
        sequence[i+1] = r[i+1];
        sequence[i+2] = r[i+2];

        vector<double> temp = from_cartesian_to_barycentric(sequence[i],sequence[i+1],sequence[i+2], tet);

        coord_bar.push_back(temp[0]);
        coord_bar.push_back(temp[1]);
        coord_bar.push_back(temp[2]);
        coord_bar.push_back(temp[3]);

        fileoutput << setprecision(8) << sequence[i] <<" "<<sequence[i+1]<<" "<<sequence[i+2]<<"\n";
    }
    fileoutput.close();



    uint k=0;
    for(uint i = 0; i< coord_bar.size(); i+=4)
    {
        vector<double> subtet_cart_1;
        vector<double> subtet_cart_2;
        vector<double> subtet_cart_3;

        double a = coord_bar[i];
        double s = coord_bar[i+1];
        double t = coord_bar[i+2];
        double u = coord_bar[i+3];

        if(index_fixed_vertex==0)
        {
            subtet_bar1[0]= 1;    subtet_bar2[0]= 1;    subtet_bar3[0]= 1;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= a;    subtet_bar2[8]= a;    subtet_bar3[8]= a;
            subtet_bar1[9]= 1-a;  subtet_bar2[9]= 1-a;  subtet_bar3[9]= 0;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 1-a;

            subtet_bar1[12]= a;   subtet_bar2[12]= a;   subtet_bar3[12]= a;
            subtet_bar1[13]= 0;   subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= 1-a; subtet_bar2[14]= 0;   subtet_bar3[14]= 1-a;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-a; subtet_bar3[15]= 0;
        }
        if(index_fixed_vertex==1)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 1;    subtet_bar2[1]= 1;    subtet_bar3[1]= 1;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-s;  subtet_bar2[8]= 1-s;  subtet_bar3[8]= 0;
            subtet_bar1[9]= s;    subtet_bar2[9]= s;    subtet_bar3[9]= s;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 1-s;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= s;   subtet_bar2[13]= s;   subtet_bar3[13]= s;
            subtet_bar1[14]= 1-s; subtet_bar2[14]= 0;   subtet_bar3[14]= 1-s;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-s; subtet_bar3[15]= 0;
        }
        if(index_fixed_vertex==2)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 1;    subtet_bar2[2]= 1;    subtet_bar3[2]= 1;
            subtet_bar1[3]= 0;    subtet_bar2[3]= 0;    subtet_bar3[3]= 0;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-t;  subtet_bar2[8]= 1-t;  subtet_bar3[8]= 0;
            subtet_bar1[9]= 0;    subtet_bar2[9]= 0;    subtet_bar3[9]= 1-t;
            subtet_bar1[10]= t;   subtet_bar2[10]= t;   subtet_bar3[10]= t;
            subtet_bar1[11]= 0;   subtet_bar2[11]= 0;   subtet_bar3[11]= 0;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= 1-t; subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= t;   subtet_bar2[14]= t;   subtet_bar3[14]= t;
            subtet_bar1[15]= 0;   subtet_bar2[15]= 1-t; subtet_bar3[15]= 1-t;
        }
        if(index_fixed_vertex==3)
        {
            subtet_bar1[0]= 0;    subtet_bar2[0]= 0;    subtet_bar3[0]= 0;   // fissiamo il vertice (1,0,0,0) in coordinate baricentriche
            subtet_bar1[1]= 0;    subtet_bar2[1]= 0;    subtet_bar3[1]= 0;
            subtet_bar1[2]= 0;    subtet_bar2[2]= 0;    subtet_bar3[2]= 0;
            subtet_bar1[3]= 1;    subtet_bar2[3]= 1;    subtet_bar3[3]= 1;

            subtet_bar1[4]= a;    subtet_bar2[4]= a;    subtet_bar3[4]= a;   // questo è il punto generato da sobol
            subtet_bar1[5]= s;    subtet_bar2[5]= s;    subtet_bar3[5]= s;
            subtet_bar1[6]= t;    subtet_bar2[6]= t;    subtet_bar3[6]= t;
            subtet_bar1[7]= u;    subtet_bar2[7]= u;    subtet_bar3[7]= u;

            subtet_bar1[8]= 1-u;  subtet_bar2[8]= 1-u;  subtet_bar3[8]= 0;
            subtet_bar1[9]= 0;    subtet_bar2[9]= 0;    subtet_bar3[9]= 1-u;
            subtet_bar1[10]= 0;   subtet_bar2[10]= 0;   subtet_bar3[10]= 0;
            subtet_bar1[11]= u;   subtet_bar2[11]= u;   subtet_bar3[11]= u;

            subtet_bar1[12]= 0;   subtet_bar2[12]= 0;   subtet_bar3[12]= 0;
            subtet_bar1[13]= 1-u; subtet_bar2[13]= 0;   subtet_bar3[13]= 0;
            subtet_bar1[14]= 0;   subtet_bar2[14]= 1-u; subtet_bar3[14]= 1-u;
            subtet_bar1[15]= u;   subtet_bar2[15]= u;   subtet_bar3[15]= u;
        }
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_1=vert0; vector<double> vert1_1=vert1; vector<double> vert2_1=vert2; vector<double> vert3_1=vert3;
        vert0_1[0] = tet[0]*subtet_bar1[0] + tet[3]*subtet_bar1[1] + tet[6]*subtet_bar1[2] + tet[9]*subtet_bar1[3];
        vert0_1[1] = tet[1]*subtet_bar1[0] + tet[4]*subtet_bar1[1] + tet[7]*subtet_bar1[2] + tet[10]*subtet_bar1[3];
        vert0_1[2] = tet[2]*subtet_bar1[0] + tet[5]*subtet_bar1[1] + tet[8]*subtet_bar1[2] + tet[11]*subtet_bar1[3];
        vert1_1[0] = tet[0]*subtet_bar1[4] + tet[3]*subtet_bar1[5] + tet[6]*subtet_bar1[6] + tet[9]*subtet_bar1[7];
        vert1_1[1] = tet[1]*subtet_bar1[4] + tet[4]*subtet_bar1[5] + tet[7]*subtet_bar1[6] + tet[10]*subtet_bar1[7];
        vert1_1[2] = tet[2]*subtet_bar1[4] + tet[5]*subtet_bar1[5] + tet[8]*subtet_bar1[6] + tet[11]*subtet_bar1[7];
        vert2_1[0] = tet[0]*subtet_bar1[8] + tet[3]*subtet_bar1[9] + tet[6]*subtet_bar1[10] + tet[9]*subtet_bar1[11];
        vert2_1[1] = tet[1]*subtet_bar1[8] + tet[4]*subtet_bar1[9] + tet[7]*subtet_bar1[10] + tet[10]*subtet_bar1[11];
        vert2_1[2] = tet[2]*subtet_bar1[8] + tet[5]*subtet_bar1[9] + tet[8]*subtet_bar1[10] + tet[11]*subtet_bar1[11];
        vert3_1[0] = tet[0]*subtet_bar1[12] + tet[3]*subtet_bar1[13] + tet[6]*subtet_bar1[14] + tet[9]*subtet_bar1[15];
        vert3_1[1] = tet[1]*subtet_bar1[12] + tet[4]*subtet_bar1[13] + tet[7]*subtet_bar1[14] + tet[10]*subtet_bar1[15];
        vert3_1[2] = tet[2]*subtet_bar1[12] + tet[5]*subtet_bar1[13] + tet[8]*subtet_bar1[14] + tet[11]*subtet_bar1[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_2=vert0; vector<double> vert1_2=vert1; vector<double> vert2_2=vert2; vector<double> vert3_2=vert3;
        vert0_2[0] = tet[0]*subtet_bar2[0] + tet[3]*subtet_bar2[1] + tet[6]*subtet_bar2[2] + tet[9]*subtet_bar2[3];
        vert0_2[1] = tet[1]*subtet_bar2[0] + tet[4]*subtet_bar2[1] + tet[7]*subtet_bar2[2] + tet[10]*subtet_bar2[3];
        vert0_2[2] = tet[2]*subtet_bar2[0] + tet[5]*subtet_bar2[1] + tet[8]*subtet_bar2[2] + tet[11]*subtet_bar2[3];
        vert1_2[0] = tet[0]*subtet_bar2[4] + tet[3]*subtet_bar2[5] + tet[6]*subtet_bar2[6] + tet[9]*subtet_bar2[7];
        vert1_2[1] = tet[1]*subtet_bar2[4] + tet[4]*subtet_bar2[5] + tet[7]*subtet_bar2[6] + tet[10]*subtet_bar2[7];
        vert1_2[2] = tet[2]*subtet_bar2[4] + tet[5]*subtet_bar2[5] + tet[8]*subtet_bar2[6] + tet[11]*subtet_bar2[7];
        vert2_2[0] = tet[0]*subtet_bar2[8] + tet[3]*subtet_bar2[9] + tet[6]*subtet_bar2[10] + tet[9]*subtet_bar2[11];
        vert2_2[1] = tet[1]*subtet_bar2[8] + tet[4]*subtet_bar2[9] + tet[7]*subtet_bar2[10] + tet[10]*subtet_bar2[11];
        vert2_2[2] = tet[2]*subtet_bar2[8] + tet[5]*subtet_bar2[9] + tet[8]*subtet_bar2[10] + tet[11]*subtet_bar2[11];
        vert3_2[0] = tet[0]*subtet_bar2[12] + tet[3]*subtet_bar2[13] + tet[6]*subtet_bar2[14] + tet[9]*subtet_bar2[15];
        vert3_2[1] = tet[1]*subtet_bar2[12] + tet[4]*subtet_bar2[13] + tet[7]*subtet_bar2[14] + tet[10]*subtet_bar2[15];
        vert3_2[2] = tet[2]*subtet_bar2[12] + tet[5]*subtet_bar2[13] + tet[8]*subtet_bar2[14] + tet[11]*subtet_bar2[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
        vector<double> vert0_3=vert0; vector<double> vert1_3=vert1; vector<double> vert2_3=vert2; vector<double> vert3_3=vert3;
        vert0_3[0] = tet[0]*subtet_bar3[0] + tet[3]*subtet_bar3[1] + tet[6]*subtet_bar3[2] + tet[9]*subtet_bar3[3];
        vert0_3[1] = tet[1]*subtet_bar3[0] + tet[4]*subtet_bar3[1] + tet[7]*subtet_bar3[2] + tet[10]*subtet_bar3[3];
        vert0_3[2] = tet[2]*subtet_bar3[0] + tet[5]*subtet_bar3[1] + tet[8]*subtet_bar3[2] + tet[11]*subtet_bar3[3];
        vert1_3[0] = tet[0]*subtet_bar3[4] + tet[3]*subtet_bar3[5] + tet[6]*subtet_bar3[6] + tet[9]*subtet_bar3[7];
        vert1_3[1] = tet[1]*subtet_bar3[4] + tet[4]*subtet_bar3[5] + tet[7]*subtet_bar3[6] + tet[10]*subtet_bar3[7];
        vert1_3[2] = tet[2]*subtet_bar3[4] + tet[5]*subtet_bar3[5] + tet[8]*subtet_bar3[6] + tet[11]*subtet_bar3[7];
        vert2_3[0] = tet[0]*subtet_bar3[8] + tet[3]*subtet_bar3[9] + tet[6]*subtet_bar3[10] + tet[9]*subtet_bar3[11];
        vert2_3[1] = tet[1]*subtet_bar3[8] + tet[4]*subtet_bar3[9] + tet[7]*subtet_bar3[10] + tet[10]*subtet_bar3[11];
        vert2_3[2] = tet[2]*subtet_bar3[8] + tet[5]*subtet_bar3[9] + tet[8]*subtet_bar3[10] + tet[11]*subtet_bar3[11];
        vert3_3[0] = tet[0]*subtet_bar3[12] + tet[3]*subtet_bar3[13] + tet[6]*subtet_bar3[14] + tet[9]*subtet_bar3[15];
        vert3_3[1] = tet[1]*subtet_bar3[12] + tet[4]*subtet_bar3[13] + tet[7]*subtet_bar3[14] + tet[10]*subtet_bar3[15];
        vert3_3[2] = tet[2]*subtet_bar3[12] + tet[5]*subtet_bar3[13] + tet[8]*subtet_bar3[14] + tet[11]*subtet_bar3[15];
        // ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

        subtet_cart_1.insert(subtet_cart_1.end(), vert0_1.begin(),vert0_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert1_1.begin(),vert1_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert2_1.begin(),vert2_1.end());
        subtet_cart_1.insert(subtet_cart_1.end(), vert3_1.begin(),vert3_1.end());
        // //////////////////////////////////////////////////////////////////////
        subtet_cart_2.insert(subtet_cart_2.end(), vert0_2.begin(),vert0_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert1_2.begin(),vert1_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert2_2.begin(),vert2_2.end());
        subtet_cart_2.insert(subtet_cart_2.end(), vert3_2.begin(),vert3_2.end());
        // ///////////////////////////////////////////////////////////////////////
        subtet_cart_3.insert(subtet_cart_3.end(), vert0_3.begin(),vert0_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert1_3.begin(),vert1_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert2_3.begin(),vert2_3.end());
        subtet_cart_3.insert(subtet_cart_3.end(), vert3_3.begin(),vert3_3.end());

        // Calcolo il volume del subtet in coordinate cartesiane: subtet_cart:
        volume_of_sub_tet_1[k] = volume_of_tet(vert0_1,vert1_1,vert2_1,vert3_1);
        volume_of_sub_tet_2[k] = volume_of_tet(vert0_2,vert1_2,vert2_2,vert3_2);
        volume_of_sub_tet_3[k] = volume_of_tet(vert0_3,vert1_3,vert2_3,vert3_3);

        for(uint j=0 ; j<sequence.size() ; j+=3)
        {
            how_many_points_1[k] += point_is_in_teth(subtet_cart_1, sequence[j], sequence[j+1], sequence[j+2]);
            how_many_points_2[k] += point_is_in_teth(subtet_cart_2, sequence[j], sequence[j+1], sequence[j+2]);
            how_many_points_3[k] += point_is_in_teth(subtet_cart_3, sequence[j], sequence[j+1], sequence[j+2]);
        }
        k++;
    }

    for(uint i = 0; i< how_many_points_1.size(); i++)
   {
        if(volume_of_sub_tet_1[i]!=0) //cubi degeneri
        {
            discrepancy.at(0).push_back(abs(how_many_points_1[i] - n_cvt * (volume_of_sub_tet_1[i]/vol_of_tet)));
        }
        if(volume_of_sub_tet_2[i]!=0) //cubi degeneri
        {
            discrepancy.at(1).push_back(abs(how_many_points_2[i] - n_cvt * (volume_of_sub_tet_2[i]/vol_of_tet)));
        }
        if(volume_of_sub_tet_3[i]!=0) //cubi degeneri
        {
            discrepancy.at(2).push_back(abs(how_many_points_3[i] - n_cvt * (volume_of_sub_tet_3[i]/vol_of_tet)));
        }
    }

    return discrepancy;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> from_cartesian_to_barycentric(const double & x, const double & y , const double & z , const vector<double> & tet)
{
    vector<double> bar(4);

    /*
    vector<double> tet(12);
    tet[0]=5; tet[1]=0;  tet[2]=1;
    tet[3]=4; tet[4]=3;  tet[5]=2;
    tet[6]=1; tet[7]=5;  tet[8]=0;
    tet[9]=1; tet[10]=0; tet[11]=1;*/

    int dim_matrix = 3;
    double T[3][3];

    T[0][0] = tet[0] - tet[9];
    T[0][1] = tet[3] - tet[9];
    T[0][2] = tet[6] - tet[9];
    T[1][0] = tet[1] - tet[10];
    T[1][1] = tet[4] - tet[10];
    T[1][2] = tet[7] - tet[10];
    T[2][0] = tet[2] - tet[11];
    T[2][1] = tet[5] - tet[11];
    T[2][2] = tet[8] - tet[11];

    double R[dim_matrix][1];

    R[0][0] = x - tet[9];
    R[1][0] = y - tet[10];
    R[2][0] = z - tet[11];

    double inverse_T[3][3];

    bool is_inv = inverse(T, inverse_T);

    bar[0] = inverse_T[0][0] * R[0][0] + inverse_T[0][1] * R[1][0] + inverse_T[0][2] * R[2][0];
    bar[1] = inverse_T[1][0] * R[0][0] + inverse_T[1][1] * R[1][0] + inverse_T[1][2] * R[2][0];
    bar[2] = inverse_T[2][0] * R[0][0] + inverse_T[2][1] * R[1][0] + inverse_T[2][2] * R[2][0];
    bar[3] = 1 - bar[0] - bar[1] - bar[2];

    //cout<< "BAR... "<<bar[0]<<" "<<bar[1]<<" "<<bar[2]<<" "<<bar[3]<<endl;


    return bar;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
void getCofactor_3x3(double A[3][3], double temp[3][3], int p, int q, int n)
{
    // Function to get cofactor of A[p][q] in temp[][]. n is current
    // dimension of A[][]

    int i = 0, j = 0;

    // Looping for each element of the matrix
    for (int row = 0; row < n; row++)
    {
        for (int col = 0; col < n; col++)
        {
            //  Copying into temporary matrix only those element
            //  which are not in given row and column
            if (row != p && col != q)
            {
                temp[i][j++] = A[row][col];

                // Row is filled, so increase row index and
                // reset col index
                if (j == n - 1)
                {
                    j = 0;
                    i++;
                }
            }
        }
    }
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
double det2(double A[3][3], int n)
{
    int N=3;

    double D = 0; // Initialize result

    //  Base case : if matrix contains single element
    if (n == 1)
        return A[0][0];

    double temp[3][3]; // To store cofactors

    int sign = 1;  // To store sign multiplier

     // Iterate for each element of first row
    for (int f = 0; f < n; f++)
    {
        // Getting Cofactor of A[0][f]
        getCofactor_3x3(A, temp, 0, f, n);
        D += sign * A[0][f] * det2(temp, n - 1);

        // terms are to be added with alternate sign
        sign = -sign;
    }

    return D;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
void adjoint_3x3(double A[3][3], double adj[3][3])
{
    // Function to get adjoint of A[3][3] in adj[3][3].

    int N=3;

    // temp is used to store cofactors of A[][]
    double temp[3][3];
    int sign = 1;

    for (int i=0; i<N; i++)
    {
        for (int j=0; j<N; j++)
        {
            // Get cofactor of A[i][j]
            getCofactor_3x3(A, temp, i, j, N);

            // sign of adj[j][i] positive if sum of row
            // and column indexes is even.
            sign = ((i+j)%2==0)? 1: -1;

            // Interchanging rows and columns to get the
            // transpose of the cofactor matrix
            adj[j][i] = (sign)*(det2(temp, N-1));
        }
    }
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
bool inverse(double A[3][3], double inverse[3][3])
{
    // Function to calculate and store inverse, returns false if
    // matrix is singular
    int N=3;

    // Find determinant of A[][]
    double det = det2(A, N);
    if (det == 0)
    {
        cout << "Singular matrix, can't find its inverse";
        return false;
    }

    // Find adjoint
    double adj[3][3];
    adjoint_3x3(A, adj);

    // Find Inverse using formula "inverse(A) = adj(A)/det(A)"
    for (int i=0; i<N; i++)
        for (int j=0; j<N; j++)
            inverse[i][j] = adj[i][j]/double(det);

    return true;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
void CVT_sequence2(const string & filename, const unsigned int & n, const unsigned int & dim)
{
    //    dim: the spatial dimension.
    //    n: the number of Voronoi cells.

    int batch = 1000;       //sets the maximum number of sample points generated at one time.

    int init = 3;
    //    INIT, specifies how the initial points are to be initialized.
    //    -1, 'RANDOM', using C++ RANDOM function;
    //     0, 'UNIFORM', using a simple uniform RNG;
    //     1, 'HALTON', from a Halton sequence;
    //     2, 'GRID', points from a grid;
    //     3, 'USER', call "user" routine;
    //     4, points are already initialized on input.

    int sample = 3;
    //    int SAMPLE, specifies how the sampling is done.
    //    -1, 'RANDOM', using C++ RANDOM function;
    //     0, 'UNIFORM', using a simple uniform RNG;
    //     1, 'HALTON', from a Halton sequence;
    //     2, 'GRID', points from a grid;
    //     3, 'USER', call "user" routine.

    int sample_num = n;     // the number of sample points.

    int it_max =100;       // the maximum number of iterations.
    //
    int it_fixed =500;     //   the maximum number of iterations to take with a fixed set of sample points.

    int seed;              // Input/output, int *SEED, the random number seed.

    double r[dim*n];        // Input/output, double R[DIM_NUM*N], the Voronoi cell generators.  On output, these have been modified

    int it_num;            // Output, int *IT_NUM, the number of iterations taken.  Generally, this will be equal to IT_MAX, unless the iteration tolerance was satisfied early.

    double it_diff;        // Output, double *IT_DIFF, the L2 norm of the difference between the iterates.

    double energy;         // Output, double *ENERGY,  the discrete "energy", divided by the number of sample points.

    double tet[12]={0,0,0,0,0,0,0,0,0,0,0,0};
    generate_tetrahedron(tet, 0);

    cvt(dim,n,batch,init,sample,sample_num,it_max,it_fixed,&seed,r, &it_num, &it_diff, &energy, tet);


    //cout<<endl;
    //cout<<endl;

    //for(unsigned int i=0; i < (dim*n) ; i++)
        //cout<<"R "<<i<<"  "<<r[i]<<" , "<<endl;

    ofstream output;
  //
  //  Open the file.
  //
    output.open ( filename.c_str ( ) );

    if ( !output )
    {
      cerr << "\n";
      cerr << "  Could not open the output file.\n";
      exit ( 1 );
    }

    //
    //  Write the data.
    //
      for (unsigned int j = 0; j < n; j++ )
      {
        for (unsigned int i = 0; i < dim; i++ )
        {
          output << r[i+j*dim] <<" ";
        }
        output << "\n";
      }
    //
    //  Close the file.
    //
      output.close ( );

}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> random_sequence(const vector<double> & tet , const uint & n)
{
    vector<double> discretization(3*n);        // Input/output, double R[DIM_NUM*N], the Voronoi cell generators.  On output, these have been modified


    // RANDOM SAMPLING IN A TETRAHEDRON

    for(unsigned int i = 0; i < (n*3) ; i+=3)
    {
        double s = double_rand(0,1);
        double t = double_rand(0,1);
        double u = double_rand(0,1);

        if(s+t>1.0)                    // cut'n fold the cube into a prism
        {
            s = 1.0 - s;
            t = 1.0 - t;
        }

        if(t+u>1.0)                    // cut'n fold the prism into a tetrahedron
        {
            double tmp = u;
            u = 1.0 - s - t;
            t = 1.0 - tmp;
        }

        else if(s+t+u>1.0)
        {
            double tmp = u;
            u = s + t + u - 1.0;
            s = 1 - t - tmp;
        }

        double a = 1-s-t-u;                    // a,s,t,u are the barycentric coordinates of the random point.

        discretization[i] = tet[0]*a + tet[3]*s + tet[6]*t + tet[9]*u;
        discretization[i+1] = tet[1]*a + tet[4]*s + tet[7]*t + tet[10]*u;
        discretization[i+2] = tet[2]*a + tet[5]*s + tet[8]*t + tet[11]*u;

        //cout<<"discretization..."<<discretization[i]<<"..."<<discretization[i+1]<<"..."<<discretization[i+2]<<endl;

    }

    // output << r[i+j*dim] <<" ";

    return discretization;

}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<double> random_sequence_with_TURK(const vector<double> & tet , const uint & n)
{
    vector<double> discretization(3*n);        // Input/output, double R[DIM_NUM*N], the Voronoi cell generators.  On output, these have been modified

    // RANDOM SAMPLING IN A TETRAHEDRON WITH TURK METHOD

     // SCRITTURA FILE
    string filename = "new_random_TURK.xyz";
    ofstream output;
    output.open ( filename.c_str ( ) );
/*
    // SCRITTURA FILE
    string filename2 = "new_random_TURK_cubo.xyz";
    ofstream output2;
    output2.open ( filename2.c_str ( ) );*/

    for(unsigned int i = 0; i < (n*3) ; i+=3)
    {
        double s = double_rand(0,1);
        double t = double_rand(0,1);
        double u = double_rand(0,1);

        //output2 << setprecision(8) <<s<<" "<<t<<" "<<u<< "\n";

        t = sqrt(t);
        u = cbrt(u);


        double a = (1-t)*u;
        double b = (1-s)*t*u;
        double c = s*t*u;
        double d = 1-u;

        //cout<<a<<" "<<b<<" "<<c<<" "<<d<<endl;

        /*
        discretization[i] = tet[0]*a + tet[3]*b + tet[6]*c + tet[9]*d;
        discretization[i+1] = tet[1]*a + tet[4]*b + tet[7]*c + tet[10]*d;
        discretization[i+2] = tet[2]*a + tet[5]*b + tet[8]*c + tet[11]*d;*/

        discretization[i] = tet[0]*d + tet[3]*a + tet[6]*b + tet[9]*c;
        discretization[i+1] = tet[1]*d + tet[4]*a + tet[7]*b + tet[10]*c;
        discretization[i+2] = tet[2]*d + tet[5]*a + tet[8]*b + tet[11]*c;


        output << setprecision(8) <<discretization[i]<<" "<<discretization[i+1]<<" "<<discretization[i+2]<< "\n";
    }

    output.close ( );
    //output2.close ( );

    return discretization;

}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
void random_sequence2(const string & filename, const unsigned int & n, const unsigned int & dim)
{
    double r[dim*n];        // Input/output, double R[DIM_NUM*N], the Voronoi cell generators.  On output, these have been modified

    // RANDOM SAMPLING IN A TETRAHEDRON

    // (FONTE PAPER: C:\Asus WebStorage\serenaberretta@gmail.com\MySyncFolder\DOTTORATO\MATERIALE\SOBOL\GeneratingRandomPointsInTetrahedron)
    // (FONTE CODICE: http://vcg.isti.cnr.it/jgt/tetra.htm)

    double tet[12]={0,0,0,0,0,0,0,0,0,0,0,0};
    bool userr;

    //cout<<"Do you want to define a new teth? (0-No ; 1-Yes)"<<endl;
    //cin>>userr;
    userr=0;
    generate_tetrahedron(tet, userr);

    for(unsigned int i = 0; i < (n*dim) ; i+=3)
    {
        double s = double_rand(0,1);
        double t = double_rand(0,1);
        double u = double_rand(0,1);

        if(s+t>1.0)                    // cut'n fold the cube into a prism
        {
            s = 1.0 - s;
            t = 1.0 - t;
        }

        if(t+u>1.0)                    // cut'n fold the prism into a tetrahedron
        {
            double tmp = u;
            u = 1.0 - s - t;
            t = 1.0 - tmp;
        }

        else if(s+t+u>1.0)
        {
            double tmp = u;
            u = s + t + u - 1.0;
            s = 1 - t - tmp;
        }

        double a = 1-s-t-u;                    // a,s,t,u are the barycentric coordinates of the random point.

        r[i] = tet[0]*a + tet[3]*s + tet[6]*t + tet[9]*u;
        r[i+1] = tet[1]*a + tet[4]*s + tet[7]*t + tet[10]*u;
        r[i+2] = tet[2]*a + tet[5]*s + tet[8]*t + tet[11]*u;

    }

    ofstream output;
  //
  //  Open the file.
  //
    output.open ( filename.c_str ( ) );

    if ( !output )
    {
      cerr << "\n";
      cerr << "  Could not open the output file.\n";
      exit ( 1 );
    }

    //
    //  Write the data.
    //
      for (unsigned int j = 0; j < n; j++ )
      {
        for (unsigned int i = 0; i < dim; i++ )
        {
          output << r[i+j*dim] <<" ";
        }
        output << "\n";
      }
    //
    //  Close the file.
    //
      output.close ( );


}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
void generate_tetrahedron(double tetrahedron[], const bool & userr)
{
    if(userr==0)
    {
        double tetrahedron2 [12] = {
            0.0, 0.0, 0.0,
            1, 0.0, 0.0,
            0.0, 1, 0.0,
            0.0, 0.0, 1};

        for(int i=0;i<12;i++)
        tetrahedron[i] = tetrahedron2[i];
    }

    else
    {
        double x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4;
     cout<<"Insert coordinates of vertix of tetrahedron: "<<endl;
     cin >> x1 >> y1 >> z1;
     cin >> x2 >> y2 >> z2;
     cin >> x3 >> y3 >> z3;
     cin >> x4 >> y4 >> z4;

     double tetrahedron2 [12] = {
         x1, y1, z1,
         x2, y2, z2,
         x3, y3, z3,
         x4, y4, z4};

     for(int i=0;i<12;i++)
     tetrahedron[i] = tetrahedron2[i];

    }


}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
uint how_many_points_by_volume(vector<double> dispersion, const double & threshold, const double & max_num_points)
{
    uint num_points_by_volume = max_num_points;

    for (uint i = 0 ; i < (dispersion.size()-1) ; i++)
    {
        if(dispersion.at(i) > threshold && dispersion.at(i+1) < threshold)
        {
            num_points_by_volume =  i+2;
            break;
        }
    }
    return num_points_by_volume;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<uint> multi_how_many_points_by_volume(vector<vector<double>> dispersions, const double & threshold, const double & max_num_points)
{
    vector<uint> multi_num_points_by_volume;
    uint num_points_by_volume = 2;

    for(uint j=0; j<dispersions.size(); j++)
    {
        num_points_by_volume = how_many_points_by_volume(dispersions.at(j), threshold, max_num_points);
        multi_num_points_by_volume.push_back(num_points_by_volume);
    }

    return multi_num_points_by_volume;

}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
vector<uint> multi_how_many_points_by_volume_multi_threshold(vector<vector<double>> dispersions, const vector<double> & threshold, const double & max_num_points)
{
    vector<uint> multi_num_points_by_volume;
    uint num_points_by_volume = 2;

    for(uint j=0; j<dispersions.size(); j++)
    {
        num_points_by_volume = how_many_points_by_volume(dispersions.at(j), threshold.at(j), max_num_points);
        multi_num_points_by_volume.push_back(num_points_by_volume);
    }

    return multi_num_points_by_volume;

}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
double selecting_threshold_dispersion(const vector<double> & tet, const double & constant)
{
    // dato che la dispersione è legata alla dimensione del tet è giusto che il suo threshold vari a seconda della grandezza del tet
    // per ora si prendono due vertici del tet (selezionare i due vertici PIU' DISTANTI tra loro)
    // e la loro distanza è divisa per una costante (= 10)

    double thresh_max=0;
    double thresh=0;

    for(uint i=0; i<tet.size(); i+=3)
    {
        for(uint j=0; j<tet.size(); j+=3)
        {
            thresh = sqrt(pow(tet[i] - tet[j] , 2 ) +
                          pow(tet[i+1] - tet[j+1] , 2 ) +
                          pow(tet[i+2] - tet[j+2] , 2 )) / constant ;

            if(thresh_max<thresh)
            {
                thresh_max=thresh;
            }
        }
    }
    return thresh_max;
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
double covariance_block_to_block(const exp_covar & ec, vector<double> discretization)
{
    uint n= discretization.size();
    n=n/3;

    if(n==0)
    {
        cerr<<"La discretizzazione non contiene nessun punto..."<<endl;
        return 0;
    }

    if(n==1)
    {
        cerr<<"La discretizzazione contiene solo un punto"<<endl;
        return 0;
    }

    // ora dovrei calcolare le distanze tra i punti...
    vector<double> mat_distance (n*(n -1)/2);

    unsigned int p=0;
    for(unsigned int i = 0; i < n*3; i+=3)
    {
        for(unsigned int j = 0; j < i; j+=3)
        {
         mat_distance[p]=sqrt((discretization[i]-discretization[j])*(discretization[i]-discretization[j])+
                 (discretization[i+1]-discretization[j+1])*(discretization[i+1]-discretization[j+1]) +
                 (discretization[i+2]-discretization[j+2])*(discretization[i+2]-discretization[j+2]));

         if( mat_distance[p] < 0.1 )
             mat_distance[p] = 0.0;

         p=p+1;
        }
    }

    // a questo punto serve la funzione che presa la distanza/lag restituisce il valore di COVARIANCE

    double tot = 0;

    for(unsigned int i=0;i<mat_distance.size();i++)
    {
        tot += fit_covariance_at_h(ec, mat_distance[i]);
    }


    double covar_block2block = tot / (n*(n -1)/2);

    return covar_block2block;

}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
double block_to_block_variance(const variogram & vario, vector<double> discretization)
{
    uint n= discretization.size();
    n=n/3;

    if(n==0)
    {
        cerr<<"La discretizzazione non contiene nessun punto..."<<endl;
        return 0;
    }

    if(n==1)
    {
        cerr<<"La discretizzazione contiene solo un punto"<<endl;
        return 0;
    }

    // ora dovrei calcolare le distanze tra i punti

    vector<double> mat_distance (n*(n -1)/2);

    unsigned int p=0;
    for(unsigned int i = 0; i < n*3; i+=3)
    {
        for(unsigned int j = 0; j < i; j+=3)
        {
         mat_distance[p]=sqrt((discretization[i]-discretization[j])*(discretization[i]-discretization[j])+
                 (discretization[i+1]-discretization[j+1])*(discretization[i+1]-discretization[j+1]) +
                 (discretization[i+2]-discretization[j+2])*(discretization[i+2]-discretization[j+2]));

         if( mat_distance[p] < 0.1 )
             mat_distance[p] = 0.0;

         p=p+1;
        }
    }

    // a questo punto serve la funzione che presa la distanza/lag restituisce il valore di COVARIANCE (give_cov_from_lag())

    double tot = 0;

    for(unsigned int i=0;i<mat_distance.size();i++)
    {
        //cout<<"Covariance"<<give_cov_from_lag(gamma, mat_distance[i])<<"...";
        //cout<<" of distance: "<<mat_distance[i]<<endl;
        tot += give_cov_from_lag(vario, mat_distance[i]);
    }

    double covar_block2block = tot / (n*(n -1)/2); // DIVIDO PER IL NUMERO DI COPPIE DI PUNTI (bisogna capire se considerando la matrice dei soli eleemnti unici cambi qualcosa)

    /*
    cout << endl;
    cout << "#############################################################" << endl;
    cout << "#############################################################" << endl;
    cout << "COVARIANZA BLOCK TO BLOCK ( r??? ) : " << sqrt(covar_block2block) << endl;
    cout << "#############################################################" << endl;
    cout << "#############################################################" << endl;
    cout << endl;
    */

    return sqrt(covar_block2block);

}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
double block_to_block_variance2(const string & filename,  const unsigned int & n, const unsigned int & dim, double tg[])
{
// leggere da file

ifstream in_file;

in_file.open(filename);

unsigned int k=0;

unsigned count_elements = 0;

if(in_file.is_open())
{
    double x,y,z;

    while (in_file >> x >> y >> z)
    {
        tg[k] = x;
        tg[k+1]= y;
        tg[k+2] = z;

        //cout<<k<<"..."<<x<<"..."<<tg[k]<<endl;
        //cout<<k+1<<"..."<<y<<"..."<<tg[k+1]<<endl;
        //cout<<k+2<<"..."<<z<<"..."<<tg[k+2]<<endl;

        count_elements++;
        k+=3;
    }
}

if(count_elements==0)
{
    cerr<<"Il file non contiene nessun punto"<<endl;
    return 0;
}

if(count_elements==1)
{
    cerr<<"Il file contiene solo un punto"<<endl;
    return 0;
}

// ora dovrei calcolare le distanze tra i punti

vector<double> mat_distance (n*(n -1)/2);

//cout<< "\n";
//cout<<"Dimensione matrice distanze..."<<mat_distance.size()<<endl;

unsigned int p=0;
for(unsigned int i = 0; i < n*dim; i+=dim)
{
    for(unsigned int j = 0; j < i; j+=dim)
    {
     mat_distance[p]=sqrt((tg[i]-tg[j])*(tg[i]-tg[j])+
             (tg[i+1]-tg[j+1])*(tg[i+1]-tg[j+1]) +
             (tg[i+2]-tg[j+2])*(tg[i+2]-tg[j+2]));

     if( mat_distance[p] < 0.1 )
         mat_distance[p] = 0.0;

     p=p+1;
    }
}

// a questo punto serve la funzione che presa la distanza/lag restituisce il valore di COVARIANCE (give_cov_from_lag())

double tot = 0;
variogram gamma;

gamma.sill=1;
gamma.nugget=0;
gamma.range=2;
gamma.type="Sph";

for(unsigned int i=0;i<mat_distance.size();i++)
{
    //cout<<"Covariance"<<give_cov_from_lag(gamma, mat_distance[i])<<"...";
    //cout<<" of distance: "<<mat_distance[i]<<endl;
    tot += give_cov_from_lag(gamma, mat_distance[i]);
}

//double covar_block2block= tot / (n*n);    se dividessi per n*n considero tutti gli elemnti della matrice delle distanze ma in realtò tot conta solo le cov della triangolare superiore/inferiore

double covar_block2block= tot / (n*(n -1)/2); // DIVIDO PER IL NUMERO DI COPPIE DI PUNTI (bisogna capire se considerando la matrice dei soli eleemnti unici cambi qualcosa)


cout << endl;
cout << "#############################################################" << endl;
cout << "#############################################################" << endl;
cout << "COVARIANZA BLOCK TO BLOCK ( r??? ) : " << sqrt(covar_block2block) << endl;
cout << "#############################################################" << endl;
cout << "#############################################################" << endl;
cout << endl;


return sqrt(covar_block2block);

}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
double
DGM1(const vector<double> & hermite_coeff, const double & cov_block_to_block)
{
    /*
    // nel DGM1 bisogna risolvere il polinomio in r di grado p
    double r_i=0;

    // il grado p si ricava dal numero di coefficienti
    uint p = hermite_coeff.size();

    LBFGSpp::LBFGSParam<double> param;
    param.epsilon = 1e-6;
    param.max_iterations = 100;

    // Create solver and function object
    LBFGSpp::LBFGSSolver<double> solver(param);

    DGM1_class fun(p, hermite_coeff, cov_block_to_block);

    // Initial guess
    Eigen::VectorXd x = Eigen::VectorXd::Zero(p);
    // x will be overwritten to be the best point found
    double fx;
    int niter = solver.minimize(fun, x, fx);

    std::cout << niter << " iterations" << std::endl;
    std::cout << "x = \n" << x.transpose() << std::endl;
    std::cout << "f(x) = " << fx << std::endl;

    return r_i;*/

}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
inline
double DGM2(const variogram & vario, vector<double> discretization)
{
    // nel DGM2 il coefficiente per il campbio di supporto coincide con la varianza block to block
    double r_i = block_to_block_variance(vario, discretization);

    return(r_i);
}
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////


