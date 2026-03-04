#include "ordinary_kriging.h"

#include "../geostats_inline.h"

#ifdef GEOSTATSLIB_USES_CINOLIB
#include <cinolib/profiler.h>
#include <cinolib/meshes/abstract_mesh.h>
#endif


#ifdef GEOSTATSLIB_USES_PCL

#include <pcl/kdtree/impl/kdtree_flann.hpp>
#endif

#include <iostream>
#include <map>

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

#if defined(GEOSTATSLIB_USES_PCL) && defined(GEOSTATSLIB_USES_ARMADILLO)



GEOSTATS_INLINE
void ordinary_kriging(const uint n_centers,
                      std::vector<pcl::PointXYZI> &krigCenter,
                      pcl::PointCloud<pcl::PointXYZI>::Ptr &inputData,
                      covariance covar,
                      bool all_data, uint n_input_data)
{

    std::vector<uint32_t> centerIndex(n_centers);

    for (uint32_t i = 0; i < n_centers; i++)
        centerIndex.at(i) = i;


    std::cout << "Starting Ordinary Kriging " << endl;

    //pcl::PointCloud<pcl::PointXYZI>::Ptr alreadySim(new pcl::PointCloud<pcl::PointXYZI>);
    mat C, D, Ci, pesi;
    int count = 0;
    double mean=0;

    pcl::KdTreeFLANN<pcl::PointXYZI> *kdtree = new pcl::KdTreeFLANN<pcl::PointXYZI>();
    if (inputData->points.size() > 0)
        kdtree->setInputCloud(inputData);

    //#pragma omp parallel for
    for (uint i = 0; i < centerIndex.size(); i++)
    {
        pcl::PointXYZI *center_OK = &krigCenter.at(centerIndex.at(i));

        double OK_mean = 0.0;
        double OK_var = 0.0;
        bool data_inside_this_cell = false;
        std::vector<int> count_dtset;
        bool isSingular = false;

        if (!all_data)
        {
            pcl::PointCloud<pcl::PointXYZI>::Ptr near(new pcl::PointCloud<pcl::PointXYZI>);
            int ndata=n_input_data;

            if (inputData->points.size() > 0)
                near = kdtree_XYZI(*kdtree, inputData, ndata, *center_OK);



            if(!data_inside_this_cell)
            {
                for(int i = near->size() - 1; i>0; i--)
                {
                    if( dist(*center_OK, near->at(i)) > 2 * covar.v.get_maxrange() ){
                        near->erase(near->begin() + i);
                    }
                }

                //ORDINARY KRIGING

                if(near->size() >0){
                    C = build_C(*near, covar);  //COVARIANCE MATRIX samples to samples

                    if (abs(det(C)) > 1e-10)
                    {

                        D = build_D(*near, *center_OK, covar);  //COVARIANCE VECTOR samples to point to be estimate

                        pesi = solveTria(C,D,C.n_rows);  //solve(C,D,solve_opts::equilibrate);

                        OK_mean = OK_combiner(pesi, *near);
                        OK_var = OK_variance(pesi, D, covar.v.sill + covar.v.nugget);
                        isSingular = false;

                    }
                    else
                    {
                        D = build_D(*near, *center_OK, covar);

                        // cout <<" C "<< C << endl << Ci << endl <<" D "<< D << endl;

                        mat joined_CD  = std::move(arma::join_rows( C, D ));




                        if( arma::rank(C) != arma::rank(joined_CD))
                        {
                            OK_mean = -99999;
                            OK_var = 0;
                            cerr << "SINGULAR" << endl;
                            cerr << " rank C "<<arma::rank(C) << " rank C D "<< arma::rank(joined_CD) << " " << C.n_rows-1<<  endl;
                            cerr << " Center C:" << center_OK->x << " " << center_OK->y << endl;
                            isSingular = true;
                        }
                        else
                        {

                            {
                                vec tmp;
                                if (!safe_solve(tmp, C, D)) {
                                    tmp = solveTria(C, D, C.n_rows);
                                }
                                pesi = tmp;
                            }

                            OK_mean = OK_combiner(pesi, *near);
                            OK_var = OK_variance(pesi, D, covar.v.sill + covar.v.nugget);
                            isSingular = false;

                        }
                    }



                }
                else
                {
                    cerr<<"!! Warning a completely random value has been generated !!"<<endl;
                    OK_mean = 0;
                    OK_var = 1;
                }
            }
            if(!isSingular)
            {

                center_OK->intensity = OK_mean;

                mean += center_OK->intensity;
            }
            else {
                center_OK->intensity = (OK_mean);
                mean += center_OK->intensity;
#ifdef PRINT_WHEN_SINGULAR
                cerr<<"SINGULAR COVARIANCE MATRIX"<<endl;
                cerr << det(C) << endl << C <<endl;
                for (const pcl::PointXYZI &p : *near )
                {
                    cout << std::fixed << std::setprecision(8) << p.x<<" "<<p.y<<" "<<p.intensity<<endl;

                }
                cout << std::fixed << std::setprecision(8)<< center_OK->x<<" "<<center_OK->y<<" "<<center_OK->intensity<<endl;
                exit(1);
#endif
            }

            count++;

            //                if (count % 50000 == 0)
            //                    cout << "Simulated nodes :" << count << " PROCESS: " << tid << " Actual mean: " << mean/count <<endl;
        }
        else //all data
        {
            D = build_D(*inputData, *center_OK, covar);


            OK_mean = OK_combiner(C, Ci, D, *inputData);
            center_OK->intensity = OK_mean;
        }
    }


    cout<<"Kriging mean: "<< mean/count <<endl;

}

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

GEOSTATS_INLINE
mat build_C(const pcl::PointCloud<pcl::PointXYZI> & list, covariance &covar)
{
    mat C = mat(list.size() + 1, list.size() + 1);
    //  mat dst = mat(list.size(), list.size());

    int i = 0, j = 0;
    //#pragma omp parallel for
    for (const pcl::PointXYZI &p : list)
    {
        /* std::cout << *it; ... */
        j = 0;
        // cout<< ((pcl::PointXYZI) * it).x<<" "<<((pcl::PointXYZI) * it).y<<endl;
        for (j=0; j<list.size();j++)
        {
            pcl::PointXYZI p2 = list.at(j);
            double covr = covar.getCov(p._PointXYZI::x, p._PointXYZI::y, p._PointXYZI::z,
                                       p2._PointXYZI::x,p2._PointXYZI::y, p2._PointXYZI::z);
            //  dst(i,j) = dist(p,p2);

            //    cout<<i<<" "<<j<<p._PointXYZI::x<<" "<<p2._PointXYZI::x<<" "<<dst(i,j)<<endl;

            C(i, j) = covr;
            //C(j, i) = C(i, j);



        }
        C(i, j) = 1;//covar.v.nugget + covar.v.sill;
        C(j, i) = C(i, j);
        i++;
        j = i;
    }
    C(i, j) = 0;

    // Add a small regularization to the diagonal to improve numerical stability
    // especially when input points are near-duplicate or ill-conditioned.
    try {
        double reg = 1e-8 * std::max(1.0, covar.v.sill);
        for (size_t k = 0; k < list.size(); ++k) {
            C(k, k) += reg;
        }
    } catch (...) {
        // ignore if any unexpected error
    }
    //  cout << "-------" << endl;
    return C;
}



//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

GEOSTATS_INLINE
vec build_D(const pcl::PointCloud<pcl::PointXYZI> &list, const pcl::PointXYZI &ptbe, const covariance &covar)
{
    vec D = mat(list.size() + 1, 1);
    int j = 0;
    for (const pcl::PointXYZI &p : list )
    {
        /* std::cout << *it; ... */
        D(j) = covar.getCov(p._PointXYZI::x, p._PointXYZI::y, p._PointXYZI::z,
                            ptbe._PointXYZI::x,ptbe._PointXYZI::y, ptbe._PointXYZI::z);
        //    D(j,i)=D(i,j);
        j++;
    }
    D(j) = 1;

    return D;
}


//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

GEOSTATS_INLINE
double OK_combiner(const vec &pesi, const pcl::PointCloud<pcl::PointXYZI> &list)
{
    int j = 0;
    double result = 0.0;
    for (const pcl::PointXYZI &p : list)
    {
        double peso = pesi(j);
        result = result + (p.intensity * peso);
        //cout<<((pcl::PointXYZI) * it).intensity<<endl;
        j++;
    }

    return result;
}

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::



//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

GEOSTATS_INLINE
double OK_combiner(mat C, mat Ci, vec D, const pcl::PointCloud<pcl::PointXYZI> &list)
{

    //vec pesi1 = solve(C, D);
    vec pesi = Ci * D;
    //cout<<(pesi==pesi1)<<endl;

    int j = 0;
    double result = 0.0;
    for (const pcl::PointXYZI &p : list)
    {
        double peso = pesi(j);
        result = result + (p.intensity * peso);

        j++;
    }

    return result;
}

#endif

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

#ifdef GEOSTATSLIB_USES_ARMADILLO

GEOSTATS_INLINE
double OK_variance(const vec &pesi, const vec &D, double cov0)
{
      double variance = 0.0;
   // variance = variance + dot(pesi, D);
    for (int i = 0; i < (pesi.size() - 1); i++)
    {
               variance = variance + (pesi.at(i)* D.at(i));
    }
    double kv = cov0 - variance - pesi.at(pesi.size() - 1);

    if(kv < 1e-16)
    {
        cout << "Warning: Kriging variance is very small or negative (" << kv << "). Clamping to 1e-6." << endl;
        cout << "cov0: " << cov0 << " variance: " << variance << " mu: " << pesi.at(pesi.size() - 1) << endl;
        kv = 1e-6;
    }
    
    return kv;
    
    // OK variance = C(0) - w^T * d
    // where w = (lambda_1, ..., lambda_n, mu) and d = (C(x1,x0), ..., C(xn,x0), 1)
   // return cov0 - dot(pesi, D);
}

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::



#endif

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

#ifdef GEOSTATSLIB_USES_PCL

GEOSTATS_INLINE
pcl::PointCloud<pcl::PointXYZI>::Ptr kdtree_XYZI(const pcl::KdTreeFLANN<pcl::PointXYZI> &kdtree, pcl::PointCloud<pcl::PointXYZI>::Ptr cloud, int K, const pcl::PointXYZI &center_OK)
{
    std::vector<int> pointIdxNKNSearch(K);
    std::vector<float> pointNKNSquaredDistance(K);

    /*    std::cout << "K nearest neighbor search at (" << center_OK.x
                    << " " << center_OK.y
                    << " " << center_OK.z
                    << ") with K=" << K << std::endl;*/
    pcl::PointCloud<pcl::PointXYZI>::Ptr near(new pcl::PointCloud<pcl::PointXYZI>);

    if (kdtree.nearestKSearch(center_OK, K, pointIdxNKNSearch, pointNKNSquaredDistance) > 0)
    {
        for (size_t i = 0; i < pointIdxNKNSearch.size(); ++i)
            near->push_back(cloud->points[pointIdxNKNSearch[i]]);
    }

    return near;
}

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::



GEOSTATS_INLINE
double dist(const pcl::PointXYZI &P2, const pcl::PointXYZI &P1)
{
    // Point P1 = N1.location();
    double h = sqrt(pow(P1.x - P2.x, 2) + pow(P1.y - P2.y, 2) + pow(P1.z - P2.z, 2));

    return h;
}



//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

GEOSTATS_INLINE
void ordinary_kriging(const uint n_centers, std::vector<pcl::PointXYZI> &krigCenter, pcl::PointCloud<pcl::PointXYZI>::Ptr &inputData, covariance covar, std::vector<double> &variance, bool all_data, uint n_input_data)
{
    std::vector<uint32_t> centerIndex(n_centers);
    variance = std::vector<double>(n_centers);

    for (uint32_t i = 0; i < n_centers; i++)
        centerIndex.at(i) = i;


    std::cout << "Starting Ordinary Kriging " << endl;

    //pcl::PointCloud<pcl::PointXYZI>::Ptr alreadySim(new pcl::PointCloud<pcl::PointXYZI>);
    mat C, D, Ci, pesi;
    int count = 0;
    double mean=0;

    pcl::KdTreeFLANN<pcl::PointXYZI> *kdtree = new pcl::KdTreeFLANN<pcl::PointXYZI>();
    if (inputData->points.size() > 0)
        kdtree->setInputCloud(inputData);

    //#pragma omp parallel for
    for (uint i = 0; i < centerIndex.size(); i++)
    {
        pcl::PointXYZI *center_OK = &krigCenter.at(centerIndex.at(i));

        double OK_mean = 0.0;
        double OK_var = 0.0;
        bool data_inside_this_cell = false;
        std::vector<int> count_dtset;
        bool isSingular = false;

        if (!all_data)
        {
            pcl::PointCloud<pcl::PointXYZI>::Ptr near(new pcl::PointCloud<pcl::PointXYZI>);
            int ndata=n_input_data;

            if (inputData->points.size() > 0)
                near = kdtree_XYZI(*kdtree, inputData, ndata, *center_OK);



            if(!data_inside_this_cell)
            {
                for(int i=near->size()-1; i>0; i-- )
                {
                    if( dist(*center_OK, near->at(i)) > 2 * covar.v.get_maxrange() ){
                        near->erase(near->begin() + i);
                    }
                }

                //ORDINARY KRIGING

                if(near->size() >0){
                    C = build_C(*near, covar);  //COVARIANCE MATRIX samples to samples

                    if (abs(det(C)) > 1e-10)
                    {

                        D = build_D(*near, *center_OK, covar);  //COVARIANCE VECTOR samples to point to be estimate

                        pesi = solveTria(C,D,C.n_rows);  //solve(C,D,solve_opts::equilibrate);

                        OK_mean = OK_combiner(pesi, *near);
                        OK_var = OK_variance(pesi, D, covar.v.sill + covar.v.nugget);
                        isSingular = false;

                    }
                    else
                    {
                        D = build_D(*near, *center_OK, covar);

                        // cout <<" C "<< C << endl << Ci << endl <<" D "<< D << endl;

                        mat joined_CD  = std::move(arma::join_rows( C, D ));




                        if( arma::rank(C) != arma::rank(joined_CD))
                        {
                            OK_mean = -99999;
                            OK_var = 0;
                            cerr << "SINGULAR" << endl;
                            cerr << " rank C "<<arma::rank(C) << " rank C D "<< arma::rank(joined_CD) << " " << C.n_rows-1<<  endl;
                            cerr << " Center C:" << center_OK->x << " " << center_OK->y << endl;
                            isSingular = true;
                        }
                        else
                        {

                            {
                                vec tmp;
                                if (!safe_solve(tmp, C, D)) {
                                    tmp = solveTria(C, D, C.n_rows);
                                }
                                pesi = tmp;
                            }

                            OK_mean = OK_combiner(pesi, *near);
                            OK_var = OK_variance(pesi, D, covar.v.sill + covar.v.nugget);
                            isSingular = false;

                        }
                    }



                }
                else
                {
                    cerr<<"!! Warning a completely random value has been generated !!"<<endl;
                    OK_mean = 0;
                    OK_var = 1;
                }
            }
            if(!isSingular)
            {

                center_OK->intensity = OK_mean;
                variance.at(centerIndex.at(i)) = OK_var;

                mean += center_OK->intensity;
            }
            else {
                center_OK->intensity = (OK_mean);
                variance.at(centerIndex.at(i)) = OK_var;
                mean += center_OK->intensity;
#ifdef PRINT_WHEN_SINGULAR
                cerr<<"SINGULAR COVARIANCE MATRIX"<<endl;
                cerr << det(C) << endl << C <<endl;
                for (const pcl::PointXYZI &p : *near )
                {
                    cout << std::fixed << std::setprecision(8) << p.x<<" "<<p.y<<" "<<p.intensity<<endl;

                }
                cout << std::fixed << std::setprecision(8)<< center_OK->x<<" "<<center_OK->y<<" "<<center_OK->intensity<<endl;
                exit(1);
#endif
            }

            count++;

            //                if (count % 50000 == 0)
            //                    cout << "Simulated nodes :" << count << " PROCESS: " << tid << " Actual mean: " << mean/count <<endl;
        }
        else //all data
        {
            D = build_D(*inputData, *center_OK, covar);


            OK_mean = OK_combiner(C, Ci, D, *inputData);
            center_OK->intensity = OK_mean;
        }
    }


    cout << "Kriging mean: "<< mean/count << endl;
}

#endif

#ifndef GEOSTATSLIB_USES_PCL

///
/// \brief ordinary_kriging
/// \param n_centers
/// \param krigCenter
/// \param inputData
/// \param covar
/// \param variance
/// \param all_data
/// \param n_input_data
///

GEOSTATS_INLINE
void ordinary_kriging(const uint n_centers, std::vector<point3d> &krigCenter, std::vector<point3d> &inputData,
                      covariance covar, std::vector<double> &variance,
                      double max_search_radii,
                      uint n_input_data, bool all_data)
{
    std::vector<uint32_t> centerIndex(n_centers);
    variance = std::vector<double>(n_centers);

    for (uint32_t i = 0; i < n_centers; i++)
        centerIndex.at(i) = i;


    std::cout << "Starting Ordinary Kriging " << endl;

    mat C, D, Ci, pesi;
    int count = 0;
    double mean=0;

    if (inputData.size() == 0)
        return;

    tree3d tree(inputData.begin(), inputData.end());

    //#pragma omp parallel for
    for (uint i = 0; i < centerIndex.size(); i++)
    {
        point3d *center_OK = &krigCenter.at(centerIndex.at(i));

        double OK_mean = 0.0;
        double OK_var = 0.0;
        bool data_inside_this_cell = false;
        std::vector<int> count_dtset;
        bool isSingular = false;

        if (!all_data)
        {
            std::vector<point3d> near;
            int ndata=n_input_data;

            if (inputData.size() > 0)
                near = tree.k_nearest(*center_OK, n_input_data);



            if(!data_inside_this_cell)
            {
                for(int k=near.size()-1; k >= 0; k-- )
                {
                    if( dist(*center_OK, near.at(k)) > max_search_radii )   //CHECK MAX DISTANCE BETWEEN SAMPLES AND PTBE
                    {
                        near.erase(near.begin() + k);
                    }
                }

                //ORDINARY KRIGING

                if(near.size() >0){
                    C = build_C(near, covar);  //COVARIANCE MATRIX samples to samples

                    if (abs(det(C)) > 1e-10)
                    {

                        D = build_D(near, *center_OK, covar);  //COVARIANCE VECTOR samples to point to be estimate

                        pesi = solveTria(C,D,C.n_rows);  //solve(C,D,solve_opts::equilibrate);

                        OK_mean = OK_combiner(pesi, near);
                        OK_var = OK_variance(pesi, D, covar.v.sill + covar.v.nugget);
                        isSingular = false;

                    }
                    else
                    {
                        D = build_D(near, *center_OK, covar);

                        // cout <<" C "<< C << endl << Ci << endl <<" D "<< D << endl;

                        mat joined_CD  = std::move(arma::join_rows( C, D ));




                        if( arma::rank(C) != arma::rank(joined_CD))
                        {
                            OK_mean = -99999;
                            OK_var = 0;
                            cerr << "SINGULAR" << endl;
                            cerr << " rank C "<<arma::rank(C) << " rank C D "<< arma::rank(joined_CD) << " " << C.n_rows-1<<  endl;
                            cerr << " Center C:" << center_OK->get(0) << " " << center_OK->get(1) << endl;
                            isSingular = true;
                        }
                        else
                        {

                            {
                                vec tmp;
                                if (!safe_solve(tmp, C, D)) {
                                    tmp = solveTria(C, D, C.n_rows);
                                }
                                pesi = tmp;
                            }

                            OK_mean = OK_combiner(pesi, near);
                            OK_var = OK_variance(pesi, D, covar.v.sill + covar.v.nugget);
                            isSingular = false;

                        }
                    }



                }
                else
                {
                    cerr<<"!! Warning a completely random value has been generated !!"<<endl;
                    OK_mean = 0;
                    OK_var = 1;
                }
            }
            if(!isSingular)
            {

                center_OK->set_value(0, OK_mean);
                variance.at(centerIndex.at(i)) = OK_var;

                mean += OK_mean;
            }
            else
            {
                center_OK->set_value(0, OK_mean);
                variance.at(centerIndex.at(i)) = OK_var;
                mean += OK_mean;
#ifdef PRINT_WHEN_SINGULAR
                cerr<<"SINGULAR COVARIANCE MATRIX"<<endl;
                cerr << det(C) << endl << C <<endl;
                for (const pcl::PointXYZI &p : *near )
                {
                    cout << std::fixed << std::setprecision(8) << p.x<<" "<<p.y<<" "<<p.intensity<<endl;

                }
                cout << std::fixed << std::setprecision(8)<< center_OK->x<<" "<<center_OK->y<<" "<<center_OK->intensity<<endl;
                exit(1);
#endif
            }

            count++;

            //                if (count % 50000 == 0)
            //                    cout << "Simulated nodes :" << count << " PROCESS: " << tid << " Actual mean: " << mean/count <<endl;
        }
        else //all data
        {
            D = build_D(inputData, *center_OK, covar);


            //   OK_mean = OK_combiner(C, Ci, D, inputData);
            //   center_OK->set_value(0, OK_mean);
        }
    }


    cout << "Kriging mean: "<< mean/count << endl;
}

///
/// \brief ordinary_kriging
/// \param n_centers
/// \param krigCenter
/// \param inputData
/// \param covar
/// \param all_data
/// \param n_input_data
///

GEOSTATS_INLINE
void ordinary_kriging(const uint n_centers,
                      std::vector<point3d> &krigCenter,
                      std::vector<point3d> &inputData,
                      covariance covar, double max_search_radii,
                      uint n_input_data,
                      bool all_data)
{
    std::vector<uint32_t> centerIndex(n_centers);

    for (uint32_t i = 0; i < n_centers; i++)
        centerIndex.at(i) = i;


    std::cout << "Starting Ordinary Kriging " << endl;


    mat C, D, Ci, pesi;
    int count = 0;
    double mean = 0.0;

    if (inputData.size() == 0)
        return;

    tree3d   tree(inputData.begin(), inputData.end());
    //#pragma omp parallel for
    for (uint i = 0; i < centerIndex.size(); i++)
    {
        point3d *center_OK = &krigCenter.at(centerIndex.at(i));

        double OK_mean = 0.0;
        double OK_var = 0.0;
        bool data_inside_this_cell = false;
        std::vector<int> count_dtset;
        bool isSingular = false;

        if (!all_data)
        {
            std::vector<point3d> near;
            int ndata = n_input_data;

            if (inputData.size() > 0)
                near = tree.k_nearest(*center_OK,10);



            if(!data_inside_this_cell)
            {
                for(int i = near.size() - 1; i>0; i--)
                {
                    if( dist(*center_OK, near.at(i)) > max_search_radii ){
                        near.erase(near.begin() + i);
                    }
                }

                //ORDINARY KRIGING

                if(near.size() > 0){
                    C = build_C(near, covar);  //COVARIANCE MATRIX samples to samples

                    if (abs(det(C)) > 1e-10)
                    {

                        D = build_D(near, *center_OK, covar);  //COVARIANCE VECTOR samples to point to be estimate

                        pesi = solveTria(C,D,C.n_rows);  //solve(C,D,solve_opts::equilibrate);

                        OK_mean = OK_combiner(pesi, near);
                        OK_var = OK_variance(pesi, D, covar.v.sill + covar.v.nugget);
                        isSingular = false;

                    }
                    else
                    {
                        D = build_D(near, *center_OK, covar);

                        // cout <<" C "<< C << endl << Ci << endl <<" D "<< D << endl;

                        mat joined_CD  = std::move(arma::join_rows( C, D ));




                        if( arma::rank(C) != arma::rank(joined_CD))
                        {
                            OK_mean = -99999;
                            OK_var = 0;
                            cerr << "SINGULAR" << endl;
                            cerr << " rank C "<<arma::rank(C) << " rank C D "<< arma::rank(joined_CD) << " " << C.n_rows-1<<  endl;
                            cerr << " Center C:" << center_OK->get(0) << " " << center_OK->get(1) << endl;
                            isSingular = true;
                        }
                        else
                        {

                            pesi= solve(C,D,solve_opts::refine);

                            OK_mean = OK_combiner(pesi, near);
                            OK_var = OK_variance(pesi, D, covar.v.sill + covar.v.nugget);
                            isSingular = false;

                        }
                    }



                }
                else
                {
                    cerr<<"!! Warning a completely random value has been generated !!"<<endl;
                    OK_mean = 0;
                    OK_var = 1;
                }
            }
            if(!isSingular)
            {

                center_OK->set_value(0, OK_mean);

                mean += OK_mean;
            }
            else {
                center_OK->set_value(0, OK_mean);
                mean += OK_mean;
#ifdef PRINT_WHEN_SINGULAR
                cerr<<"SINGULAR COVARIANCE MATRIX"<<endl;
                cerr << det(C) << endl << C <<endl;
                for (const pcl::PointXYZI &p : *near )
                {
                    cout << std::fixed << std::setprecision(8) << p.x<<" "<<p.y<<" "<<p.intensity<<endl;

                }
                cout << std::fixed << std::setprecision(8)<< center_OK->x<<" "<<center_OK->y<<" "<<center_OK->intensity<<endl;
                exit(1);
#endif
            }

            count++;

            //                if (count % 50000 == 0)
            //                    cout << "Simulated nodes :" << count << " PROCESS: " << tid << " Actual mean: " << mean/count <<endl;
        }
        else //all data
        {
            D = build_D(inputData, *center_OK, covar);


            //      OK_mean = OK_combiner(C, Ci, D, inputData);
            //      center_OK->intensity = OK_mean;
        }
    }


    cout<<"Kriging mean: "<< mean/count <<endl;

}


GEOSTATS_INLINE
double OK_combiner(const vec &pesi,  std::vector<point3d> &list)
{
    int j = 0;
    double result = 0.0;
    for (point3d &p : list)
    {
        double peso = pesi(j);
        result = result + (p.get_value(0) * peso);

        j++;
    }

    return result;
}

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

GEOSTATS_INLINE
vec build_D(const std::vector<point3d> &list, const point3d &ptbe,  covariance &covar)
{
    vec D = vec(list.size() + 1, 1);
    int j = 0;
    for (const point3d &p : list )
    {
        /* std::cout << *it; ... */
        D(j) = covar.getCov(p.get(0), p.get(1), p.get(2),
                            ptbe.get(0), ptbe.get(1), ptbe.get(2));
        //    D(j,i)=D(i,j);
        j++;
    }
    D(j) = 1;

    return D;
}

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

GEOSTATS_INLINE
mat build_C(const std::vector<point3d> & list, covariance &covar)
{
    mat C = mat(list.size() + 1, list.size() + 1);


    int i = 0, j = 0;

    for (const point3d &p : list)
    {

        j = 0;

        for (j=0; j<list.size(); j++ )
        {
            point3d p2 = list.at(j);
            double covr = covar.getCov(p.get(0), p.get(1), p.get(2),
                                       p2.get(0),p2.get(1), p2.get(2));

            C(i, j) = covr;

        }
        C(i, j) = 1;
        C(j, i) = C(i, j);
        i++;
        j = i;

    }
    C(i, j) = 0;

    // Add a small regularization to the diagonal to improve numerical stability
    // especially when input points are near-duplicate or ill-conditioned.
    try {
        double reg = 1e-8 * std::max(1.0, covar.v.sill);
        for (size_t k = 0; k < list.size(); ++k) {
            C(k, k) += reg;
        }
    } catch (...) {
        // ignore if any unexpected error
    }

    return C;
}
#endif

GEOSTATS_INLINE
bool check_coherence( arma::vec &pesi, const arma::vec &D)
{
    double min_weight = 0;
    double max_weight = 0;

    for(uint i=0; i < pesi.n_elem-1 ; i++)
    {
        if( pesi(i) < min_weight )
            min_weight = pesi(i);
        if( pesi(i) > max_weight )
            max_weight = pesi(i);
    }

    if(min_weight < 0)
    {
        double somma = 0;

        for(uint i=0; i < pesi.n_elem-1 ; i++)
        {
            pesi(i) = pesi(i) + fabs(min_weight);
         //   if(pesi(i)<0 && (fabs(pesi(i)) > D(i)))
         //       pesi(i)= 0;
            somma += pesi(i);
        }
        for(uint i=0; i < pesi.n_elem-1 ; i++)
        {
            pesi(i) = pesi(i) / somma;
        }

    }

    return true;
}

GEOSTATS_INLINE
bool compute_ordinary_kriging(const point3d &p, std::vector<point3d> &nearest, covariance &covar, double &estimate, double &kr_variance)
{
    mat C;
    vec D,pesi;
    C = build_C(nearest, covar);  //COVARIANCE MATRIX samples to samples
    double cond_num = arma::cond(C);
    if(cond_num > 1e9)
    {
        double lambda = 1e-5;
        // IMPORTANT: regularize only the covariance block (exclude the Lagrange row/col)
        // otherwise the unbiasedness constraint is perturbed and results can be biased.
        if (C.n_rows > 1)
        {
            C.submat(0, 0, C.n_rows - 2, C.n_cols - 2).diag() += lambda;
        }
    }

    if (abs(det(C)) > 1e-9)
    {
        D = build_D(nearest, p, covar);  //COVARIANCE VECTOR samples to point to be estimate

        pesi = solveTria(C,D,C.n_rows);  //solve(C,D,solve_opts::equilibrate);

        estimate = OK_combiner(pesi, nearest);
        kr_variance = OK_variance(pesi, D, covar.v.sill + covar.v.nugget);

        return true;

    }
    else
    {
        D = build_D(nearest, p, covar);

        // cout <<" C "<< C << endl << Ci << endl <<" D "<< D << endl;

        mat joined_CD  = std::move(arma::join_rows( C, D ));

        if( arma::rank(C) != arma::rank(joined_CD))
        {
            estimate = -99999;
            kr_variance = 0;
            cerr << "SINGULAR" << endl;
            cerr << " rank C "<<arma::rank(C) << " rank C D "<< arma::rank(joined_CD) << " " << C.n_rows-1<<  endl;
            cerr << " Center C:" << p.get(0) << " " << p.get(1) << endl;
            return false;
        }
        else
        {
            {
                vec tmp;
                if (!safe_solve(tmp, C, D)) {
                    tmp = solveTria(C, D, C.n_rows);
                }
                pesi = tmp;
            }
          //  pesi = solveTria(C,D,C.n_rows);
            estimate = OK_combiner(pesi, nearest);
            kr_variance = OK_variance(pesi, D, covar.v.sill + covar.v.nugget);
            return true;

        }
    }
    return false;

}
