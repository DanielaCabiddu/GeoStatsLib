#include "sgs.h"

#include "../geostats_inline.h"

#ifdef GEOSTATSLIB_USES_CINOLIB
#include <cinolib/profiler.h>
#include <cinolib/meshes/abstract_mesh.h>
#endif

#include <pcl/kdtree/impl/kdtree_flann.hpp>

#include <iostream>
#include <map>

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

#ifdef GEOSTATSLIB_USES_CINOLIB

template<class M, // mesh attributes
         class V, // vert attributes
         class E, // edge attributes
         class P> // polygon/polyhedra attributes
GEOSTATS_INLINE
SGSResults parallel_sgs(const cinolib::AbstractMesh<M, V, E, P> &mesh,
                        const std::vector<double> &samples_values,
                        const std::vector<double> &samples_x,
                        const std::vector<double> &samples_y,
                        const std::vector<double> &samples_z,
                        const double range,
                        const double sill,
                        const double nugget,
                        const variogram_type &type,
                        const uint max_iters)
{

#if !defined(GEOSTATSLIB_USES_PCL) || !defined(GEOSTATSLIB_USES_ARMADILLO)

#ifndef GEOSTATSLIB_USES_PCL

    std::cerr << "PCL Library is required to exploit " << __FUNCTION__ << std::endl;

#endif

#ifndef GEOSTATSLIB_USES_ARMADILLO

    std::cerr << "ARMADILLO Library is required to exploit " << __FUNCTION__ << std::endl;

#endif

    return SGSResults();

#else

    cinolib::Profiler profiler;
    profiler.push("PARALLEL SGS");

    srand(time(nullptr));

    pcl::PointCloud<pcl::PointXYZI>::Ptr cloud(new pcl::PointCloud<pcl::PointXYZI>);

    for (uint i = 0; i < samples_values.size(); i++)
    {
        //        if (samples_values.at(i) > DBL_MIN)
        //        {
        pcl::PointXYZI inputData;
        inputData.x = samples_x.at(i);
        inputData.y = samples_y.at(i);
        inputData.z = samples_z.at(i);
        inputData.intensity = samples_values.at(i);

        bool is_the_same = false;
        for (pcl::PointCloud<pcl::PointXYZI>::iterator it = cloud->begin(); it < cloud->end(); ++it)
        {

            pcl::PointXYZI pt = (pcl::PointXYZI)*it;

            if (dist(pt, inputData) == 0)
                is_the_same = true;
        }

        if (!is_the_same)
            cloud->points.push_back(inputData);
        //        }
    }




    Variogram vario;

    vario.nugget = nugget;
    vario.sill = sill;
    vario.range = range;
    if(type == GAUSSIAN) vario.type = GAUSSIAN; //TODO: WARNING GAUSSIAN NEVER USED
    else vario.type = type;

    covariance covar = covariance(vario);

    std::vector<double> perc;

    std::vector<pcl::PointXYZI> krigCenter (mesh.num_polys()), results (mesh.num_polys());

#pragma omp parallel for
    for (uint pid = 0; pid < mesh.num_polys(); pid++)
    {
        pcl::PointXYZI center_OK;
        cinolib::vec3d center = mesh.poly_centroid(pid);
        center_OK.x = static_cast<float>(center.x());
        center_OK.y = static_cast<float>(center.y());
        center_OK.z = static_cast<float>(center.z());
        center_OK.intensity = 0.0;

        krigCenter.at(pid) = (center_OK);
        results.at(pid) = (center_OK);
    }

    std::vector<std::vector<pcl::PointXYZI>> resultsGs (max_iters);

#pragma omp parallel for
    for (uint j = 0; j < max_iters; j++)
        resultsGs.at(j) = (krigCenter);

    std::default_random_engine generator(time(nullptr));

#pragma omp parallel for
    for (uint j = 0; j < max_iters; j++)
    {
        singlesGs(krigCenter.size(), resultsGs.at(j), mesh, cloud, covar);
    }

    for (uint j = 0; j < max_iters; j++)
    {
        for (uint i = 0; i < krigCenter.size(); i++)
            results.at(i).intensity = results.at(i).intensity + resultsGs.at(j).at(i).intensity;
    }

    SGSResults sgs_results;

    for (uint i = 0; i < results.size(); i++)
    {
        double mean = results.at(i).intensity / max_iters;
        sgs_results.estimates.push_back(mean);

        double variance = 0.0;
        for (uint j = 0; j < max_iters; j++)
        {

            variance = variance + pow(resultsGs.at(j).at(i).intensity - mean, 2);
        }
        sgs_results.uncertainties.push_back(variance / max_iters);
    }

    std::cout << std::endl;
    
    profiler.pop("PARALLEL SGS");

    return sgs_results;

#endif
}
#endif

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

#if defined(GEOSTATSLIB_USES_PCL) && defined(GEOSTATSLIB_USES_ARMADILLO) && defined (GEOSTATSLIB_USES_CINOLIB)


template<class M, // mesh attributes
         class V, // vert attributes
         class E, // edge attributes
         class P> // polygon/polyhedra attributes
GEOSTATS_INLINE
void singlesGs(const uint n_centers,
               std::vector<pcl::PointXYZI> &krigCenter,
               const cinolib::AbstractMesh<M,V,E,P> &mesh,
               pcl::PointCloud<pcl::PointXYZI>::Ptr &inputData,
               covariance covar,
               bool all_data, uint n_input_data, uint n_simulated_data)
{

    std::vector<uint32_t> centerIndex(n_centers);

    for (uint32_t i = 0; i < n_centers; i++)
        centerIndex.at(i) = i;

    random_shuffle(centerIndex.begin(), centerIndex.end());



    std::default_random_engine g(time(nullptr) + omp_get_thread_num());

    std::normal_distribution<double> distribution(0, 1);

    std::cout << "Inizio simulazioni " << endl;

    std::map<uint, pcl::PointXYZI> alreadySim;

    //pcl::PointCloud<pcl::PointXYZI>::Ptr alreadySim(new pcl::PointCloud<pcl::PointXYZI>);
    mat C, D, Ci, pesi;
    int count = 0;
    double mean=0;

    pcl::KdTreeFLANN<pcl::PointXYZI> *kdtree = new pcl::KdTreeFLANN<pcl::PointXYZI>();
    if (inputData->points.size() > 0)
        kdtree->setInputCloud(inputData);

    int tid = omp_get_thread_num();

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

            int ndata_inside = 0;
            for(int i=0; i<near->size();i++)
            {
                if( dist(*center_OK, near->at(i)) < 5 ){
                    //the data point is inside this cell, we use its values
                    OK_mean += near->at(i)._PointXYZI::intensity;
                    OK_var = covar.v.nugget;
                    data_inside_this_cell = true;
                    ndata_inside++;
                }
            }
            if(ndata_inside > 0)
                OK_mean = OK_mean/ndata_inside;

            if(!data_inside_this_cell)
            {
                const uint n_search = n_simulated_data;


                std::map<uint, double> near_simulated; // the n_search closest simulated points

                if (alreadySim.size() < n_search)
                {
                    for (const std::pair<uint, pcl::PointXYZI> &p : alreadySim)
                        near->push_back(p.second);
                }
                else if (alreadySim.size() >= n_search && alreadySim.size() < n_search * 20)
                {
                    pcl::PointCloud<pcl::PointXYZI>::Ptr nearAS(new pcl::PointCloud<pcl::PointXYZI>);

                    pcl::PointCloud<pcl::PointXYZI>::Ptr AS(new pcl::PointCloud<pcl::PointXYZI> );


                    for (const std::pair<uint, pcl::PointXYZI> &p : alreadySim)
                        AS->push_back(p.second);

                    pcl::KdTreeFLANN<pcl::PointXYZI> *kdtreeAS = new pcl::KdTreeFLANN<pcl::PointXYZI>();
                    kdtreeAS->setInputCloud(AS);

                    nearAS = kdtree_XYZI(*kdtreeAS, AS, n_search, *center_OK);
                    near->points.insert(near->points.end(), nearAS->points.begin(), nearAS->points.end());
                }
                else
                {
                    uint count_near_simulated = 0;
                    std::vector<bool> visited(mesh.num_polys(), false);
                    std::queue<uint> pids_to_be_visited;
                    std::set<uint> added;

                    pids_to_be_visited.push(centerIndex.at(i));
                    added.insert(centerIndex.at(i));
                    int counter = 0;


                    while (count_near_simulated < n_search)
                    {
                        if (pids_to_be_visited.empty())
                            break;
                        uint curr = pids_to_be_visited.front();
                        pids_to_be_visited.pop();

                        visited.at(curr) = true;
                        counter++;

                        for (uint pid : mesh.adj_p2p(curr))
                        {
                            if (near_simulated.find(pid) != near_simulated.end())
                                continue;

                            auto it = alreadySim.find(pid);

                            if (it != alreadySim.end())
                            {
                                count_near_simulated++;
                                near_simulated.insert(std::pair<uint, double>(pid, it->second.intensity));
                            }

                            if (count_near_simulated == n_search)
                                break;

                            for (uint adj_pids : mesh.adj_p2p(curr))
                            {
                                if (added.find(adj_pids) == added.end())
                                {
                                    pids_to_be_visited.push(adj_pids);
                                    added.insert(adj_pids);
                                }
                            }
                        }
                    }

                    for (const std::pair<uint, double> &p : near_simulated)
                    {
                        pcl::PointXYZI punto;
                        const cinolib::vec3d center = mesh.poly_centroid(p.first);
                        punto.x = center.x();
                        punto.y = center.y();
                        punto.z = center.z();
                        punto.intensity = p.second;
                        near->push_back(punto);
                    }
                }

            }

            for(int i=0; i<near->size();i++)
            {
                if( dist(*center_OK, near->at(i)) > covar.v.range ){
                    near->erase(near->begin() + i);
                }
            }



            if(near->size() >0){
                C = build_C(*near, covar);

                if (det(C) > 1e-10 && det(C) < -1e-10)
                {

                    D = build_D(*near, *center_OK, covar);
                    //        #pragma omp single
                    // pesi = solve(C,D,solve_opts::equilibrate);
                    //pesi = solve( trimatu(C), D );
                    //Ci= inv(C);
                    pesi = solveTria(C,D,C.n_rows);  //solve(C,D,solve_opts::equilibrate);
                   // pesi = Ci * D;
                    OK_mean = OK_combiner(pesi, *near);
                    OK_var = OK_variance(pesi, D);
                    if(OK_mean >100)
                        cerr<<OK_mean<<" det C "<<det(C)<< endl;

                    isSingular = false;

                }
                else
                {
                    D = build_D(*near, *center_OK, covar);

                    // cout <<" C "<< C << endl << Ci << endl <<" D "<< D << endl;

                    mat joined_CD  = std::move(arma::join_rows( C, D ));




                    if( arma::rank(C) != arma::rank(joined_CD))
                    {
                        OK_mean = -999;
                        OK_var = 0;
                        cerr << "SINGULAR" << endl;
                        cerr << " rank C "<<arma::rank(C) << " rank C D "<< arma::rank(joined_CD) << " " << C.n_rows-1<<  endl;
                        cerr << " Center C:" << center_OK->x << " " << center_OK->y << endl;
                        isSingular = true;
                    }
                    else
                    {
                        Ci = pinv(C); //,0.01);

                        pesi = Ci * D;
                        OK_mean = OK_combiner(pesi, *near);
                        OK_var = OK_variance(pesi, D);
                        isSingular = false;
                        if(OK_mean >100)
                            cerr<<" te  "<<OK_mean<<endl;
                    }
                }

                // D = build_D(*near, *center_OK, covar);
                //

            }
            else
            {
                cout<<"!! Warning a completely random value has been generated !!"<<endl;
                OK_mean = 0;
                OK_var = 1;
            }

            if(!isSingular)
            {
                // std::normal_distribution<double> distribution(OK_mean, sqrt(OK_var));

                double value =(distribution(g));
                //                while( !(3>value
                //                         &&
                //                         -3 < value))
                //                {
                //                    value=(distribution(g));
                //                }
                center_OK->intensity = OK_mean + (value *  sqrt(OK_var));
                if(center_OK->intensity >100)
                    cerr<< OK_mean <<" "<< center_OK->intensity << endl;
                mean += center_OK->intensity;
            }
            else {
                center_OK->intensity = (-DBL_MAX);
            }
            alreadySim.insert(std::pair<uint, pcl::PointXYZI>(centerIndex.at(i), *center_OK));
            count++;

            if (count % 50000 == 0)
                cout << "Simulated nodes :" << count << " PROCESS: " << tid << " Actual mean: " << mean/count <<endl;
        }
        else //all data
        {
            D = build_D(*inputData, *center_OK, covar);
            OK_mean = OK_combiner(C, Ci, D, *inputData);
        }
    }

    cout<<"Simulation mean: "<< mean/count <<  " @ process: "<< omp_get_thread_num() <<endl;
    alreadySim.clear();
}

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

GEOSTATS_INLINE
mat build_C(const pcl::PointCloud<pcl::PointXYZI> & list, covariance &covar)
{
    mat C = mat(list.size() + 1, list.size() + 1);
    int i = 0, j = 0;
    //#pragma omp parallel for
    for (const pcl::PointXYZI &p : list)
    {
        /* std::cout << *it; ... */
        j = 0;
        // cout<< ((pcl::PointXYZI) * it).x<<" "<<((pcl::PointXYZI) * it).y<<endl;
        for (const pcl::PointXYZI &p2 : list)
        {
            double covr = covar.getCov(p._PointXYZI::x, p._PointXYZI::y, p._PointXYZI::z,
                                       p2._PointXYZI::x,p2._PointXYZI::y, p2._PointXYZI::z);
            C(i, j) = covr;
            //C(j, i) = C(i, j);
            j++;


        }
        C(i, j) = 1;//covar.v.nugget + covar.v.sill;
        C(j, i) = C(i, j);
        i++;
        j = i;
    }
    C(i, j) = 0;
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
double OK_variance(const vec &pesi, const vec &D)
{
    double variance = 0.0;
    double lambda = pesi.at(pesi.size() - 1);
    variance = -lambda;

    for (int i = 0; i < (pesi.size() - 1); i++)
    {
        variance = variance + (pesi.at(i) * D.at(i));
    }

    return variance;
}

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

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
        cerr << "error" << endl;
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
    double h = sqrt(pow(P1.x - P2.x, 2) + pow(P1.y - P2.y, 2));

    return h;
}

#endif





