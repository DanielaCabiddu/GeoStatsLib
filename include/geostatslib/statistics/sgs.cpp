#include "sgs.h"

#include "normal_score.h"
#include "hermite_polynomials.h"

#include "../geostats_inline.h"
#include "stats.h"

#ifdef GEOSTATSLIB_USES_CINOLIB
#include <cinolib/profiler.h>
#include <cinolib/meshes/abstract_mesh.h>
#endif

#include <omp.h>

#include <iostream>
#include <map>
#include <queue>

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

#ifdef GEOSTATSLIB_USES_CINOLIB

template <class M, // mesh attributes
          class V, // vert attributes
          class E, // edge attributes
          class P> // polygon/polyhedra attributes
GEOSTATS_INLINE
    SGSResults
    parallel_sgs2(const cinolib::AbstractMesh<M, V, E, P> &mesh,
                  const std::vector<double> &samples_values,
                  const std::vector<double> &samples_x,
                  const std::vector<double> &samples_y,
                  const std::vector<double> &samples_z,
                  const double range,
                  const double sill,
                  const double nugget,
                  const variogram_type &type,
                  const uint max_iters,
                  const normalscore &gaussian_samples, const uint seed)
{

#if !defined(GEOSTATSLIB_USES_ARMADILLO)

#ifndef GEOSTATSLIB_USES_ARMADILLO

    std::cerr << "ARMADILLO Library is required to exploit " << __FUNCTION__ << std::endl;

#endif

    return SGSResults();

#else

    cinolib::Profiler profiler;
    profiler.push("PARALLEL SGS");

    srand(seed);

    std::vector<point3d> cloud;

    for (uint i = 0; i < samples_values.size(); i++)
    {

        point3d inputData({samples_x.at(i), samples_y.at(i), samples_z.at(i)}, {samples_values.at(i)});

        bool is_the_same = false;
        for (point3d pt : cloud)
        {
            if (dist(pt, inputData) < 0.05)
                is_the_same = true;
        }

        if (!is_the_same)
            cloud.push_back(inputData);
    }

    Variogram vario;
    vario.nugget = nugget;
    vario.sill = sill;
    vario.set_range(range);
    vario.type = type;

    covariance covar = covariance(vario);
    std::vector<double> perc;
    std::vector<point3d> krigCenter(mesh.num_polys()), results(mesh.num_polys());

#pragma omp parallel for
    for (uint pid = 0; pid < mesh.num_polys(); pid++)
    {
        cinolib::vec3d center = mesh.poly_centroid(pid);
        point3d center_OK({center.x(), center.y(), center.z()}, {0.0});

        krigCenter.at(pid) = (center_OK);
        results.at(pid) = (center_OK);
    }

    std::vector<std::vector<point3d>> resultsGs(max_iters);

#pragma omp parallel for
    for (uint j = 0; j < max_iters; j++)
        resultsGs.at(j) = (krigCenter);

#pragma omp parallel for
    for (uint j = 0; j < max_iters; j++)
    {
        singlesGs(krigCenter.size(), resultsGs.at(j), mesh, cloud, covar, j);
    }

    string file2 = "sgs_output_data";
    ofstream sgs_output_data;
    sgs_output_data.open(file2.c_str());

    string file1 = "back_transf_data";
    ofstream back_data;
    back_data.open(file1.c_str());

    std::vector<std::vector<double>> back_transformed_estimates(max_iters);
    for (uint j = 0; j < max_iters; j++)
    {
        std::vector<double> v(krigCenter.size());

        for (uint i = 0; i < krigCenter.size(); i++)
        {
            v.at(i) = resultsGs.at(j).at(i).get_value(0);
            sgs_output_data << v.at(i) << "\n";
        }

        back_transformed_estimates.at(j) = back_normal_score(v, gaussian_samples, "Extr", 5, 22);
        // back_transformed_estimates.at(j) = back_normal_score(v, gaussian_samples, "none", 5, 22);

        for (uint i = 0; i < krigCenter.size(); i++)
        {
            results.at(i).set_value(0, results.at(i).get_value(0) + back_transformed_estimates.at(j).at(i));
            back_data << back_transformed_estimates.at(j).at(i) << endl;
        }
    }
    sgs_output_data.close();
    back_data.close();

    SGSResults sgs_results;

    for (uint i = 0; i < results.size(); i++)
    {
        double mean = results.at(i).get_value(0) / max_iters;
        sgs_results.estimates.push_back(mean);

        double variance = 0.0;
        for (uint j = 0; j < max_iters; j++)
        {
            variance = variance + pow(back_transformed_estimates.at(j).at(i) - mean, 2);
        }
        sgs_results.uncertainties.push_back(variance / max_iters);
    }
    back_transformed_estimates.resize(0);
    std::cout << std::endl;

    profiler.pop("PARALLEL SGS");

    return sgs_results;

#endif
}
///
/// \brief parallel_sgs2
/// \param mesh
/// \param samples_values
/// \param samples_x
/// \param samples_y
/// \param samples_z
/// \param range
/// \param sill
/// \param nugget
/// \param type
/// \param max_iters
/// \param gaussian_samples
/// \param do_back_normal_score
/// \param type_extraction
/// \param min_extr
/// \param max_extr
/// \param n_input_data n input data each octant
/// \param n_simulated_data
/// \return
///

template <class M, // mesh attributes
          class V, // vert attributes
          class E, // edge attributes
          class P> // polygon/polyhedra attributes
GEOSTATS_INLINE
    SGSResults
    parallel_sgs2(const cinolib::AbstractMesh<M, V, E, P> &mesh,
                  const std::vector<double> &samples_values,
                  const std::vector<double> &samples_x,
                  const std::vector<double> &samples_y,
                  const std::vector<double> &samples_z,
                  const double range,
                  const double sill,
                  const double nugget,
                  const variogram_type &type,
                  const uint max_iters,
                  const normalscore &gaussian_samples,
                  bool do_back_normal_score,
                  std::string type_extraction,
                  const double min_extr,
                  const double max_extr,
                  const uint n_input_data, const uint n_simulated_data, const double search_scale, const bool search_by_octant,
                  const uint seed)
{

#if !defined(GEOSTATSLIB_USES_ARMADILLO)

#ifndef GEOSTATSLIB_USES_ARMADILLO

    std::cerr << "ARMADILLO Library is required to exploit " << __FUNCTION__ << std::endl;

#endif

    return SGSResults();

#else

    cinolib::Profiler profiler;
    profiler.push("PARALLEL SGS");

    srand(seed);

    std::vector<point3d> cloud;

    for (uint i = 0; i < samples_values.size(); i++)
    {

        point3d inputData({samples_x.at(i), samples_y.at(i), samples_z.at(i)}, {samples_values.at(i)});

        bool is_the_same = false;
        for (point3d pt : cloud)
        {
            if (dist(pt, inputData) < 0.05)
                is_the_same = true;
        }

        if (!is_the_same)
            cloud.push_back(inputData);
    }

    Variogram vario;
    vario.nugget = nugget;
    vario.sill = sill;
    vario.set_range(range);
    vario.type = type;

    covariance covar = covariance(vario);
    std::vector<double> perc;
    std::vector<point3d> krigCenter(mesh.num_polys()), results(mesh.num_polys());

#pragma omp parallel for
    for (uint pid = 0; pid < mesh.num_polys(); pid++)
    {
        cinolib::vec3d center = mesh.poly_centroid(pid);
        point3d center_OK({center.x(), center.y(), center.z()}, {0.0});

        krigCenter.at(pid) = (center_OK);
        results.at(pid) = (center_OK);
    }

    std::vector<std::vector<point3d>> resultsGs(max_iters);

#pragma omp parallel for
    for (uint j = 0; j < max_iters; j++)
        resultsGs.at(j) = (krigCenter);

#pragma omp parallel for
    for (uint j = 0; j < max_iters; j++)
    {
        singlesGs(krigCenter.size(), resultsGs.at(j), mesh, cloud, covar, j, n_input_data, n_simulated_data, search_scale, search_by_octant, seed);
    }

    string file2 = "sgs_output_data";
    ofstream sgs_output_data;
    sgs_output_data.open(file2.c_str());

    string file1 = "back_transf_data";
    ofstream back_data;
    back_data.open(file1.c_str());

    std::vector<std::vector<double>> back_transformed_estimates(max_iters);
    for (uint j = 0; j < max_iters; j++)
    {
        std::vector<double> v(krigCenter.size());

        for (uint i = 0; i < krigCenter.size(); i++)
        {
            v.at(i) = resultsGs.at(j).at(i).get_value(0);
            sgs_output_data << v.at(i) << "\n";
        }

        // Pezzo aggiunto per gestire i parametri della back_normal_score dal main
        if (do_back_normal_score)
        {
            back_transformed_estimates.at(j) = back_normal_score(v, gaussian_samples, type_extraction, min_extr, max_extr);
            std::cout << "Back Normal Score Transformation... COMPLETED." << std::endl;
        }
        else
        {
            std::vector<double> temp(v.size(), 0.0);
            back_transformed_estimates.at(j) = temp;
            std::cout << "WARNING: Back Normal Score Transformation is not computed. Set --bns to include the trasformation into SGS." << std::endl;
            temp.clear();
        }

        // back_transformed_estimates.at(j) = back_normal_score(v, gaussian_samples, "Extr", 5, 22);
        // back_transformed_estimates.at(j) = back_normal_score(v, gaussian_samples, "none", 5, 22);

        for (uint i = 0; i < krigCenter.size(); i++)
        {
            results.at(i).set_value(0, results.at(i).get_value(0) + back_transformed_estimates.at(j).at(i));
            // dato che è una somma, se inizializzo a 0 il vettore back_transformed_estimates, se non faccio la back_normal_score, non dovrei alterare i risultati

            back_data << back_transformed_estimates.at(j).at(i) << endl;
        }
    }
    sgs_output_data.close();
    back_data.close();

    SGSResults sgs_results;

    for (uint i = 0; i < results.size(); i++)
    {
        double mean = results.at(i).get_value(0) / max_iters;
        sgs_results.estimates.push_back(mean);

        double variance = 0.0;
        for (uint j = 0; j < max_iters; j++)
        {
            variance = variance + pow(back_transformed_estimates.at(j).at(i) - mean, 2);
        }
        sgs_results.uncertainties.push_back(variance / max_iters);
    }
    back_transformed_estimates.resize(0);
    std::cout << std::endl;

    profiler.pop("PARALLEL SGS");

    return sgs_results;

#endif
}

template <class M, // mesh attributes
          class V, // vert attributes
          class E, // edge attributes
          class P> // polygon/polyhedra attributes
GEOSTATS_INLINE
    SGSResults
    parallel_sgs(const cinolib::AbstractMesh<M, V, E, P> &mesh,
                 const std::vector<double> &samples_values,
                 const std::vector<double> &samples_x,
                 const std::vector<double> &samples_y,
                 const std::vector<double> &samples_z,
                 const double range,
                 const double sill,
                 const double nugget,
                 const variogram_type &type,
                 const uint max_iters,
                 const normalscore &gaussian_samples)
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
    }

    Variogram vario;

    vario.nugget = nugget;
    vario.sill = sill;
    vario.set_range(range);
    if (type == GAUSSIAN)
        vario.type = GAUSSIAN; // TODO: WARNING GAUSSIAN NEVER USED
    else
        vario.type = type;

    covariance covar = covariance(vario);

    std::vector<double> perc;

    std::vector<pcl::PointXYZI> krigCenter(mesh.num_polys()), results(mesh.num_polys());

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

    std::vector<std::vector<pcl::PointXYZI>> resultsGs(max_iters);

#pragma omp parallel for
    for (uint j = 0; j < max_iters; j++)
        resultsGs.at(j) = (krigCenter);

    // std::default_random_engine generator(time(nullptr));

#pragma omp parallel for
    for (uint j = 0; j < max_iters; j++)
    {
        singlesGs(krigCenter.size(), resultsGs.at(j), mesh, cloud, covar);
    }

    string file2 = "sgs_output_data";
    ofstream sgs_output_data;
    sgs_output_data.open(file2.c_str());

    string file1 = "back_transf_data";
    ofstream back_data;
    back_data.open(file1.c_str());

    std::vector<std::vector<double>> back_transformed_estimates(max_iters);
    for (uint j = 0; j < max_iters; j++)
    {
        std::vector<double> v(krigCenter.size());

        for (uint i = 0; i < krigCenter.size(); i++)
        {
            v.at(i) = resultsGs.at(j).at(i).intensity;
            sgs_output_data << v.at(i) << "\n";
        }

        back_transformed_estimates.at(j) = back_normal_score(v, gaussian_samples, "Extr", 5, 22);

        for (uint i = 0; i < krigCenter.size(); i++)
        {
            results.at(i).intensity = results.at(i).intensity + back_transformed_estimates.at(j).at(i);
            back_data << back_transformed_estimates.at(j).at(i) << endl;
        }
    }
    sgs_output_data.close();
    back_data.close();

    SGSResults sgs_results;

    for (uint i = 0; i < results.size(); i++)
    {
        double mean = results.at(i).intensity / max_iters;
        sgs_results.estimates.push_back(mean);

        double variance = 0.0;
        for (uint j = 0; j < max_iters; j++)
        {
            variance = variance + pow(back_transformed_estimates.at(j).at(i) - mean, 2);
        }
        sgs_results.uncertainties.push_back(variance / max_iters);
    }
    back_transformed_estimates.resize(0);
    std::cout << std::endl;

    profiler.pop("PARALLEL SGS");

    return sgs_results;

#endif
}
#endif

//::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

#if defined(GEOSTATSLIB_USES_PCL) && defined(GEOSTATSLIB_USES_ARMADILLO) && defined(GEOSTATSLIB_USES_CINOLIB)

template <class M, // mesh attributes
          class V, // vert attributes
          class E, // edge attributes
          class P> // polygon/polyhedra attributes
GEOSTATS_INLINE void singlesGs(const uint n_centers,
                               std::vector<pcl::PointXYZI> &krigCenter,
                               const cinolib::AbstractMesh<M, V, E, P> &mesh,
                               pcl::PointCloud<pcl::PointXYZI>::Ptr &inputData,
                               covariance covar,
                               bool all_data, uint n_input_data, uint n_simulated_data)
{

    std::vector<uint32_t> centerIndex(n_centers);
    std::vector<double> values(n_centers);

    for (uint32_t i = 0; i < n_centers; i++)
        centerIndex.at(i) = i;
    //  std::srand ( unsigned ( std::time(0) + 2*omp_get_thread_num()+rand()) );
    std::random_device rd;
    std::mt19937 gg(rd());
    shuffle(centerIndex.begin(), centerIndex.end(), gg);

    unsigned seed = std::chrono::system_clock::now().time_since_epoch().count();

    std::default_random_engine g(seed + 2 * omp_get_thread_num() + rand());

    std::normal_distribution<double> distribution(0, 1);

    std::cout << "Inizio simulazioni " << endl;

    std::map<uint, pcl::PointXYZI> alreadySim;

    // pcl::PointCloud<pcl::PointXYZI>::Ptr alreadySim(new pcl::PointCloud<pcl::PointXYZI>);
    mat C, D, Ci, pesi;
    int count = 0;
    double mean = 0;

    pcl::KdTreeFLANN<pcl::PointXYZI> *kdtree = new pcl::KdTreeFLANN<pcl::PointXYZI>();
    if (inputData->points.size() > 0)
        kdtree->setInputCloud(inputData);

    int tid = omp_get_thread_num();

    ofstream outdata;
    outdata.open("output" + to_string(tid) + ".dat");

    for (uint cid = 0; cid < centerIndex.size(); cid++)
    {
        pcl::PointXYZI *center_OK = &krigCenter.at(centerIndex.at(cid));

        double OK_mean = 0.0;
        double OK_var = -10.0;
        bool data_inside_this_cell = false;
        std::vector<int> count_dtset;
        bool isSingular = false;

        if (!all_data)
        {
            pcl::PointCloud<pcl::PointXYZI>::Ptr near(new pcl::PointCloud<pcl::PointXYZI>);
            int ndata = n_input_data;

            if (inputData->points.size() > 0)
                near = kdtree_XYZI(*kdtree, inputData, ndata, *center_OK);

            int ndata_inside = 0;
            for (int i = 0; i < near->size(); i++)
            {
                if (dist(*center_OK, near->at(i)) < 5)
                {
                    // the data point is inside this cell, we use its values
                    OK_mean += near->at(i)._PointXYZI::intensity;
                    OK_var = covar.v.nugget;
                    data_inside_this_cell = true;
                    ndata_inside++;
                }
            }
            if (ndata_inside > 0)
            {
                OK_mean = OK_mean / ndata_inside;
                center_OK->set_value(0, OK_mean);
                values.at(count) = OK_mean;
                count++;
                continue;
            }

            const uint n_search = n_simulated_data;

            std::map<uint, double> near_simulated; // the n_search closest simulated points

            if (alreadySim.size() + near->size() <= 2)
            {
                OK_mean = 0;
                OK_var = 1;
                double value = (distribution(g));

                center_OK->intensity = OK_mean + (value * sqrt(OK_var));

                mean += center_OK->intensity;
                //        alreadySim.insert(std::pair<uint, pcl::PointXYZI>(centerIndex.at(cid), *center_OK));
                values.at(count) = center_OK->intensity;
                count++;
                continue;
            }

            if (alreadySim.size() < n_search)
            {
                for (const std::pair<uint, pcl::PointXYZI> &p : alreadySim)
                    near->push_back(p.second);
            }
            else if (alreadySim.size() >= n_search && alreadySim.size() < n_search * 20)
            {
                pcl::PointCloud<pcl::PointXYZI>::Ptr nearAS(new pcl::PointCloud<pcl::PointXYZI>);

                pcl::PointCloud<pcl::PointXYZI>::Ptr AS(new pcl::PointCloud<pcl::PointXYZI>);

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

                pids_to_be_visited.push(centerIndex.at(cid));
                added.insert(centerIndex.at(cid));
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

            for (int i = near->size() - 1; i > 0; i--)
            {
                if (dist(*center_OK, near->at(i)) > 1.5 * covar.v.get_maxrange())
                {
                    near->erase(near->begin() + i);
                }
            }

            // Remove near-duplicate PCL points that would make C singular
            if (near->size() > 2)
            {
                double min_dist_pcl = 1e-4 * covar.v.get_maxrange();
                for (int ii = near->size() - 1; ii > 0; --ii)
                {
                    for (int jj = 0; jj < ii; ++jj)
                    {
                        double dx = near->at(ii).x - near->at(jj).x;
                        double dy = near->at(ii).y - near->at(jj).y;
                        double dz = near->at(ii).z - near->at(jj).z;
                        if (std::sqrt(dx*dx + dy*dy + dz*dz) < min_dist_pcl)
                        {
                            near->erase(near->begin() + ii);
                            break;
                        }
                    }
                }
            }

            if (near->size() > 2)
            {
                C = build_C(*near, covar);
                double cond_num = arma::cond(C);
                if (cond_num < 1e12)
                {

                    D = build_D(*near, *center_OK, covar);
                    //        #pragma omp single
                    // pesi = solve(C,D,solve_opts::equilibrate);
                    // pesi = solve( trimatu(C), D );
                    // Ci= inv(C);
                    pesi = solveTria(C, D, C.n_rows); // solve(C,D,solve_opts::equilibrate);
                    // pesi = Ci * D;
                    OK_mean = OK_combiner(pesi, *near);
                    OK_var = OK_variance(pesi, D, covar.v.sill + covar.v.nugget);

                    isSingular = false;
                }
                else
                {
                    D = build_D(*near, *center_OK, covar);

                    // cout <<" C "<< C << endl << Ci << endl <<" D "<< D << endl;

                    mat joined_CD = std::move(arma::join_rows(C, D));

                    if (arma::rank(C) != arma::rank(joined_CD))
                    {
                        OK_mean = -999;
                        OK_var = 0;
                        cerr << "SINGULAR" << endl;
                        cerr << " rank C " << arma::rank(C) << " rank C D " << arma::rank(joined_CD) << " " << C.n_rows - 1 << endl;
                        cerr << " Center C:" << center_OK->x << " " << center_OK->y << endl;
                        isSingular = true;
                    }
                    else
                    {
#ifdef USEPCA
                        double threshold = 0.1;
                        std::vector<uint> valid_variables;
                        mat covC = cov(C);
                        vec eigval;
                        mat eigvec;

                        eig_sym(eigval, eigvec, covC);

                        mat diagonal = diagmat(eigval);

                        mat e = eigvec * diagonal;

                        //    cout << coeff << endl;
                        //    cout << score << endl;
                        //    cout << latent << endl;
                        //    cout << tsquared << endl;
                        // cout << eigval << endl;
                        //    cout << eigvec << endl;
                        // cout << e <<endl;

                        while (true)
                        {
                            valid_variables.clear();
                            //    cout<<"cleared "<<threshold<<endl;
                            for (int i = e.n_rows - 1; i >= 1; i--)
                            {
                                double min_dist = DBL_MAX;
                                for (int j = i - 1; j >= 0; j--)
                                {
                                    double p1_1 = e(i, e.n_cols - 1);
                                    double p1_2 = e(i, e.n_cols - 2);
                                    double p1_3 = e(i, e.n_cols - 3);
                                    double p2_1 = e(j, e.n_cols - 1);
                                    double p2_2 = e(j, e.n_cols - 2);
                                    double p2_3 = e(j, e.n_cols - 3);

                                    double dist = sqrt(pow(p1_1 - p2_1, 2) + pow(p1_2 - p2_2, 2) + pow(p1_3 - p2_3, 2));
                                    if (dist < min_dist)
                                        min_dist = dist;
                                }
                                if ((min_dist > threshold))
                                {
                                    valid_variables.insert(valid_variables.begin(), i);
                                    // cout<<min_dist<<" added"<<endl;
                                }
                            }
                            if (valid_variables.size() > 2)
                                break;
                            else
                                threshold = threshold * 0.5;
                        }

                        mat newC = zeros(valid_variables.size(), valid_variables.size());
                        vec newD = zeros(valid_variables.size());

                        pcl::PointCloud<pcl::PointXYZI>::Ptr newNear(new pcl::PointCloud<pcl::PointXYZI>);
                        for (uint i = 0; i < valid_variables.size(); i++)
                        {
                            try
                            {
                                if (valid_variables.at(i) < near->size())
                                    newNear->push_back(near->at(valid_variables.at(i)));
                            }
                            catch (...)
                            {
                                cout << valid_variables.at(i) << endl;
                            }

                            try
                            {
                                newD.at(i) = D(valid_variables.at(i));
                            }
                            catch (...)
                            {
                                cout << "**** " << i << " " << valid_variables.at(i) << " " << newD.size() << endl;
                            }

                            for (uint j = 0; j < valid_variables.size(); j++)
                            {
                                try
                                {
                                    newC.at(i, j) = C(valid_variables.at(i), valid_variables.at(j));
                                }
                                catch (...)
                                {
                                    cout << i << " " << j << endl
                                         << " - " << valid_variables.at(i) << endl
                                         << " * " << C.n_rows << endl;
                                }
                            }
                        }

                        try
                        {
                            vec tmp;
                            if (!safe_solve(tmp, newC, newD))
                            {
                                tmp = solveTria(newC, newD, newC.n_rows);
                            }
                            pesi = tmp;
                        }
                        catch (...)
                        {
                            outdata << "Exception " << newC << endl
                                    << "newd " << newD << endl;
                            outdata.close();
                            exit(-255);
                        }
#else
                        {
                            vec tmp;
                            if (!safe_solve(tmp, C, D))
                            {
                                cerr << "Could not solve linear system" << endl;
                            }
                            else
                                pesi = tmp;
                        }
#endif

                        try
                        {
#ifdef USEPCA
                            OK_mean = OK_combiner(pesi, *newNear);
#else
                            OK_mean = OK_combiner(pesi, *near);
#endif
                        }
                        catch (...)
                        {
                            outdata << "Exception in OK_combiner " << pesi.size() << " " << endl;
                            outdata.close();
                            exit(9999);
                        }

                        if (isnan(OK_mean))
                        {
                            cout << pesi << endl;
                            exit(999);
                        }
#ifdef USEPCA
                        OK_var = OK_variance(pesi, newD, covar.v.sill + covar.v.nugget);
#else
                        OK_var = OK_variance(pesi, D, covar.v.sill + covar.v.nugget);
#endif
                        isSingular = false;
                    }
                }

                // D = build_D(*near, *center_OK, covar);
                //
            }
            else
            {
                //        cout<<"!! Warning a completely random value has been generated !!"<<endl;
                OK_mean = 0;
                OK_var = 1;
            }

            if (!isSingular)
            {

                if(OK_var < 1e-6)
            {
                cout << "Warning: Variance is very small, simulation might be unstable. Setting variance to 1e-6." << endl;
                cout << "OK_mean: " << OK_mean << " OK_var: " << OK_var << endl;
                cout << "Center: " << center_OK->get(0) << " " << center_OK->get(1) << " " << center_OK->get(2) << endl;
                cout << "Number of neighbors: " << near.size() << endl;
                cout << "Covariance matrix C: " << endl << C << endl;
                OK_var = 1e-6;
            }
                
                std::normal_distribution<double> dist(OK_mean, sqrt(OK_var));

                center_OK->intensity = dist(g);
                outdata << setprecision(8) << fixed << center_OK->intensity << ";" << OK_mean << ";" << OK_var << endl;
                mean += center_OK->intensity;
            }
            else
            {
                center_OK->intensity = (-DBL_MAX);
            }
            alreadySim.insert(std::pair<uint, pcl::PointXYZI>(centerIndex.at(cid), *center_OK));
            values.at(count) = center_OK->intensity;
            count++;

            if (count % 50000 == 0)
                cout << "Simulated nodes :" << count << " PROCESS: " << tid << " Actual mean: " << mean / count << endl;
        }
        else // all data
        {
            D = build_D(*inputData, *center_OK, covar);
            OK_mean = OK_combiner(C, Ci, D, *inputData);
        }
    }

    cout << "Simulation mean: " << mean / count << " @ process: " << omp_get_thread_num() << endl;
    summary(values);
    alreadySim.clear();
}
#endif

#ifndef GEOSTATSLIB_USES_PCL
/*double dist(const point3d &P2, const point3d &P1)
{
    // Point P1 = N1.location();
    double h = sqrt(pow(P1.get(0) - P2.get(0), 2) + pow(P1.get(1) - P2.get(1), 2) + pow(P1.get(2) - P2.get(2), 2));

return h;
}*/
#endif

#if defined(GEOSTATSLIB_USES_ARMADILLO) && defined(GEOSTATSLIB_USES_CINOLIB)

template <class M, // mesh attributes
          class V, // vert attributes
          class E, // edge attributes
          class P> // polygon/polyhedra attributes
GEOSTATS_INLINE void singlesGs(const uint n_centers,
                               std::vector<point3d> &krigCenter,
                               const cinolib::AbstractMesh<M, V, E, P> &mesh,
                               std::vector<point3d> &inputData,
                               covariance covar, uint run_id, uint n_input_data,
                               uint n_simulated_data, double search_scale,
                               bool search_by_octant, const uint s)
{

    // Deterministic seed unique per simulation run (never repeats even if #simulations > #threads)
    unsigned thread_id = omp_get_thread_num();
    uint64_t seed64 = static_cast<uint64_t>(s) + static_cast<uint64_t>(run_id) * 1000003ull + static_cast<uint64_t>(thread_id);
    unsigned seed = static_cast<unsigned>(seed64 ^ (seed64 >> 32));

    std::vector<uint32_t> centerIndex(n_centers);
    std::vector<double> values(n_centers);
    for (uint32_t i = 0; i < n_centers; i++)
        centerIndex.at(i) = i; 

    std::random_device rd;
    std::mt19937 gg(seed);
    // shuffle(remaining_set.begin(), remaining_set.end(), gg);
    shuffle(centerIndex.begin(), centerIndex.end(), gg);

    double edge_avg = mesh.edge_avg_length();

    // setup rotation matrix for anisotropic search.
    // the variogram rotation matrix is embedded in the covariance object
    auto rotmat = rotationMatrix(covar.v.get_roll(), covar.v.get_pitch(), covar.v.get_azimuth());

    // unsigned seed = std::chrono::system_clock::now().time_since_epoch().count();

    std::default_random_engine g(seed);

    std::normal_distribution<double> distribution(0, 1);

    std::cout << "*** Starting sGs " << endl;

    std::map<uint, point3d> alreadySim;

    mat C;
    vec D, pesi;
    int count = 0;
    double mean = 0;
    // cout << " size " <<inputData.size()<<endl;

#ifdef GEOSTATLIB_USES_FLANN
    nn_search3d tree(inputData.begin(), inputData.end());

#else
    tree3d tree(inputData.begin(), inputData.end());
#endif
    // cout << " size 1"<<tree.nodes_.size()<<endl;
    // tree3d already_sim_tree;
    nn_search3d already_sim_tree;

    int tid = omp_get_thread_num();

    ofstream outdata;
    outdata.open("output" + to_string(run_id) + ".dat");

    for (unsigned int cid = 0; cid < krigCenter.size(); cid++)
    {

        unsigned int local_id = centerIndex.at(cid);

        /*
        if(cid < first_set.size())
        {
            local_id = first_set.at(cid);
        }
        else
        {
            local_id = remaining_set.at( cid -first_set.size());
            n_simulated_data = 0;
        }
*/
        point3d *center_OK = &krigCenter.at(local_id);

        //     point3d *center_OK = &krigCenter.at(centerIndex.at(cid));

        double OK_mean = 0.0;
        double OK_var = 0.0;
        bool data_inside_this_cell = false;
        bool isSingular = false;

        std::vector<point3d> near;
        std::vector<double> dists;
        //  int ndata=n_input_data;

        if (inputData.size() > 0)
        {
            // tree.k_nearest_per_octant(*center_OK,n_input_data/4);
#ifdef GEOSTATLIB_USES_FLANN
            if (search_by_octant)
                near = get_nearest_by_octanct(tree, *center_OK, covar.v.get_maxrange(), covar.v, n_input_data, n_input_data * 8, search_scale);
            else
                near = tree.range_search(*center_OK, search_scale * covar.v.get_maxrange(), dists, 8 * n_input_data);
            // near = get_nearest_by_octanct(tree, *center_OK,   covar.v.get_maxrange(), covar.v , n_input_data , n_input_data*8, search_scale  );
#else
            near = get_nearest_by_octanct(tree, *center_OK, search_scale * covar.v.get_maxrange(), n_input_data / 4);
#endif \ \
            //tree.range_search(*center_OK, 2 * covar.v.get_maxrange() ); \ \ \
            //near = tree.k_nearest(*center_OK, n_input_data);
        }

        int ndata_inside = 0;
        for (int i = 0; i < near.size(); i++)
        {

            if (dist(*center_OK, near.at(i)) < 0.5 * edge_avg)
            {
                // the data point is inside this cell, we use its values
                OK_mean += near.at(i).get_value(0);
                OK_var = 0;
                data_inside_this_cell = true;
                ndata_inside++;
            }
        }

        if (ndata_inside > 0)
        {
            OK_mean = OK_mean / ndata_inside;
            center_OK->set_value(0, OK_mean);
            values.at(count) = OK_mean;
            count++;
            continue;
        }
        if (!data_inside_this_cell)
        {

            std::map<uint, double> near_simulated; // the n_search closest simulated points

            if (alreadySim.size() + near.size() <= 2)
            {
                OK_mean = 0;
                OK_var = 1;
                double value = (distribution(g));
                center_OK->set_value(0, OK_mean + (value * sqrt(OK_var)));

                mean += center_OK->get_value(0);

                values.at(count) = center_OK->get_value(0);
                count++;
                continue;
            }

            if (alreadySim.size() <= n_simulated_data)
            {
                for (const std::pair<uint, point3d> &p : alreadySim)
                {

                    // ellipsoidic neighbourhood search
                    // check if punto is in the anisotropy elipsoid

                    if (!isDistanceVectorGreaterThanAxis(search_scale * covar.v.get_maxrange(), search_scale * covar.v.get_minrange(),
                                                         search_scale * covar.v.get_zrange(),
                                                         rotmat,
                                                         p.second.get(0), p.second.get(1), p.second.get(2),
                                                         center_OK->get(0), center_OK->get(1), center_OK->get(2)))
                        near.push_back(p.second);
                }
            }
            else if (alreadySim.size() <= 100 * n_simulated_data)
            {
                // std::vector<point3d> n =  already_sim_tree.k_nearest(*center_OK, n_simulated_data);
                std::vector<point3d> n;
                if (search_by_octant)
                    n = get_nearest_by_octanct(already_sim_tree, *center_OK, covar.v.get_maxrange(), covar.v, n_simulated_data, n_simulated_data * 8);
                else
                    n = already_sim_tree.range_search(*center_OK, search_scale * covar.v.get_maxrange(), dists, 8 * n_simulated_data);

                //   = get_nearest_by_octanct(already_sim_tree, *center_OK,   covar.v.get_maxrange(),covar.v , n_simulated_data , n_simulated_data * 8  );
                //  get_nearest_by_octanct(already_sim_tree, *center_OK,  1*covar.v.get_maxrange(),covar.v , 2 );
                for (const point3d &p : n)
                    if (!isDistanceVectorGreaterThanAxis(search_scale * covar.v.get_maxrange(), search_scale * covar.v.get_minrange(),
                                                         search_scale * covar.v.get_zrange(),
                                                         rotmat,
                                                         p.get(0), p.get(1), p.get(2),
                                                         center_OK->get(0), center_OK->get(1), center_OK->get(2)))

                        near.push_back(p);
                //                    if(dist(p,*center_OK) < search_scale * covar.v.get_maxrange())
                //                        near.push_back(p);
            }
            else
            {
                uint count_near_simulated = 0;
                std::vector<bool> visited(mesh.num_polys(), false);
                std::queue<uint> pids_to_be_visited;
                std::set<uint> added;

                pids_to_be_visited.push(local_id);
                added.insert(local_id);
                int counter = 0;

                while (count_near_simulated < n_simulated_data*4)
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

                            const cinolib::vec3d center = mesh.poly_centroid(pid);

                            point3d punto({center.x(), center.y(), center.z()}, {it->second.get_value(0)});
                            // ellipsoid neighbourhood search
                            // check if punto is in the anisotropy elipsoid
                            if (!isDistanceVectorGreaterThanAxis(search_scale * covar.v.get_maxrange(), search_scale * covar.v.get_minrange(),
                                                                 search_scale * covar.v.get_zrange(),
                                                                 rotmat,
                                                                 punto.get(0), punto.get(1), punto.get(2),
                                                                 center_OK->get(0), center_OK->get(1), center_OK->get(2)))
                            {

                                count_near_simulated++;
                                near_simulated.insert(std::pair<uint, double>(pid, it->second.get_value(0)));
                            }
                        }

                        if (count_near_simulated == n_simulated_data)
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

                    const cinolib::vec3d center = mesh.poly_centroid(p.first);

                    // check if points already simulated are too close to sampled points

                    point3d punto({center.x(), center.y(), center.z()}, {p.second});
                    bool unique = true;
                    for (auto &n : near)
                    {
                        if (dist(n, punto) < 0.25 * edge_avg)
                        {
                            unique = false;
                            break;
                        }
                    }
                    if (unique)
                        near.push_back(punto);

                    // if(sqdist(punto.get(0),punto.get(1),punto.get(2), center_OK->get(0), center_OK->get(1), center_OK->get(2), covar.rotmat) < search_scale * covar.v.get_maxrange() *search_scale * covar.v.get_maxrange())
                    //     near.push_back(punto);

                    // if(dist(punto,*center_OK) < search_scale * covar.v.get_maxrange())
                    //     near.push_back(punto);
                }
            }

            //            for(int i=near.size()-1; i>0;i--)
            //            {
            //                if( dist(*center_OK, near.at(i)) > search_scale * get_search_radius(center_OK->get(0),center_OK->get(1),center_OK->get(2),
            //                                                                                    near.at(i).get(0), near.at(i).get(1), near.at(i).get(2),
            //                                                                                    covar.v.get_azimuth(),
            //                                                                                    covar.v.get_maxrange(),
            //                                                                                    covar.v.get_minrange()) )
            //                {

            //                    near.erase(near.begin() + i);
            //                }
            //            }

            if (near.size() > 2)
            {
                // Remove near-duplicate points that would make C singular
                // Only remove near-identical duplicates (avoid throwing away valid close neighbors)
                remove_near_duplicates(near, 1e-10 * covar.v.get_maxrange());
            }

            if (near.size() > 2)
            {
                C = build_C(near, covar);
                double cond_num = arma::cond(C);

                if (cond_num < 1e12)
                {
                    D = build_D(near, *center_OK, covar);

                    // pesi = solveTria(C,D,C.n_rows);
                    if (!solve(pesi, C, D))
                    {
                        cerr << "ERROR " << endl;
                        exit(765);
                    }

                    OK_mean = OK_combiner(pesi, near);
                    OK_var = OK_variance(pesi, D, covar.v.sill + covar.v.nugget);

                    if (isnan(OK_mean))
                    {
                        cout << "IsNAN1? " << OK_mean << " " << near.size() << endl;
                        for (double p : values)
                            cerr << p << endl;
                        exit(999);
                    }

                    isSingular = false;
                }
                else
                {
                    // Ill-conditioned: add extra regularization and retry.
                    // IMPORTANT: regularize only the covariance block (exclude the Lagrange row/col)
                    // otherwise the unbiasedness constraint is perturbed and results can be biased.
                    double lambda = 1e-8 * std::max(1.0, covar.v.sill);
                    if (C.n_rows > 1)
                    {
                        C.submat(0, 0, C.n_rows - 2, C.n_cols - 2).diag() += lambda;
                    }
                    D = build_D(near, *center_OK, covar);

                    // cout <<" C "<< C << endl << Ci << endl <<" D "<< D << endl;

                    mat joined_CD = std::move(arma::join_rows(C, D));

                    if (arma::rank(C) != arma::rank(joined_CD))
                    {
                        OK_mean = -999;
                        OK_var = 0;
                        cerr << "SINGULAR" << endl;
                        cerr << " rank C " << arma::rank(C) << " rank C D " << arma::rank(joined_CD) << " " << C.n_rows - 1 << endl;
                        cerr << " Center C:" << center_OK->get(0) << " " << center_OK->get(1) << endl;
                        isSingular = true;
                    }
                    else
                    {
                        // solve_opts::refine+solve_opts::equilibrate                    {
                        // solve_opts::no_approx + solve_opts::allow_ugly
                        if (!solve(pesi, C, D, solve_opts::refine))
                        {
                            cerr << "Could not solve linear system" << endl;
                        }
                        // pesi = solveTria(C,D,C.n_rows);

                        try
                        {
#ifdef USEPCA
                            OK_mean = OK_combiner(pesi, *newNear);
#else
                            OK_mean = OK_combiner(pesi, near);

#endif
                        }
                        catch (...)
                        {
                            outdata << "Exception in OK_combiner " << pesi.size() << " " << endl;
                            outdata.close();
                            exit(9999);
                        }

                        if (isnan(OK_mean))
                        {
                            cout << pesi << endl;

                            cerr << "IsNAN 2? " << OK_mean << " " << near.size() << endl;

                            exit(999);
                        }
#ifdef USEPCA
                        OK_var = OK_variance(pesi, newD, covar.v.sill + covar.v.nugget);
#else
                        OK_var = OK_variance(pesi, D, covar.v.sill + covar.v.nugget);
#endif
                        isSingular = false;
                    }
                }
            }
            else
            {
                //cout << "!! No data found!! Warning a completely random value has been generated !!" << endl;
                OK_mean = 0;
                OK_var = 1;
            }
        } // endif not datainsidethiscell

        if (OK_var < 0)
        {
            OK_mean = 0;
            OK_var = 1;
        }

        if (!isSingular)
        {

            if(OK_var < 1e-6)
            {
                cout << "Warning: Variance is very small, simulation might be unstable. Setting variance to 1e-6." << endl;
                cout << "OK_mean: " << OK_mean << " OK_var: " << OK_var << endl;
                cout << "Center: " << center_OK->get(0) << " " << center_OK->get(1) << " " << center_OK->get(2) << endl;
                cout << "Number of neighbors: " << near.size() << endl;
                cout << "Covariance matrix C: " << endl << C << endl;
                OK_var = 1e-6;
            }

            std::normal_distribution<double> dist(OK_mean, sqrt(OK_var));

            center_OK->set_value(0, dist(g));
            outdata << setprecision(8) << fixed << center_OK->get_value(0) << ";" << OK_mean << ";" << OK_var << endl;
            mean += center_OK->get_value(0);
        }
        else
        {
            OK_mean = 0;
            OK_var = 1;
            std::normal_distribution<double> dist(OK_mean, sqrt(OK_var));

            center_OK->set_value(0, dist(g));
            outdata << setprecision(8) << fixed << center_OK->get_value(0) << ";" << OK_mean << ";" << OK_var << endl;
            mean += center_OK->get_value(0);
            cerr << "SINGULAR" << endl;
            // center_OK->set_value(0, -DBL_MAX);
        }

        if (alreadySim.size() <= 100 * n_simulated_data + 1)
            already_sim_tree.insert_point(*center_OK);

        alreadySim.insert(std::pair<uint, point3d>(local_id, *center_OK));

        if (isnan(center_OK->get_value(0)))
        {
            cerr << "isnan 4 ?" << pesi.size() << " " << near.size() << endl;
            exit(443);
        }

        values.at(count) = center_OK->get_value(0);

        count++;

        if (count % 10000 == 0)
            cout << "Simulated nodes :" << count << " PROCESS: " << run_id << " Actual mean: " << mean / count << endl;
    }

    cout << "Simulation mean: " << mean / count << " @ simulation run: " << run_id << endl;
    summary(values);
    alreadySim.clear();
}

#endif

#if defined(GEOSTATSLIB_USES_ARMADILLO) && !defined(GEOSTATSLIB_USES_CINOLIB)

SGSResults parallel_sgs(const vector<point3d> &centers, const std::vector<double> &samples_values,
                        const std::vector<double> &samples_x, const std::vector<double> &samples_y, const std::vector<double> &samples_z,
                        const Variogram v,
                        const uint max_iters, const normalscore &gaussian_samples)
{

#if !defined(GEOSTATSLIB_USES_ARMADILLO)

#ifndef GEOSTATSLIB_USES_ARMADILLO

    std::cerr << "ARMADILLO Library is required to exploit " << __FUNCTION__ << std::endl;

#endif

    return SGSResults();

#else

    srand(0);
    // srand(time(nullptr));

    std::vector<point3d> cloud;

    for (uint i = 0; i < samples_values.size(); i++)
    {
        //        if (samples_values.at(i) > DBL_MIN)
        //        {
        point3d inputData({samples_x.at(i), samples_y.at(i), samples_z.at(i)}, {gaussian_samples.values.at(i)});

        bool is_the_same = false;
        for (point3d pt : cloud)
        {
            if (dist(pt, inputData) < 0.00005)
                is_the_same = true;
        }

        if (!is_the_same)
            cloud.push_back(inputData);
    }

    covariance covar = covariance(v);
    std::vector<double> perc;
    std::vector<point3d> results(centers.size());

    results = centers;

    std::vector<std::vector<point3d>> resultsGs(max_iters);

#pragma omp parallel for
    for (uint j = 0; j < max_iters; j++)
        resultsGs.at(j) = (centers);

    // std::default_random_engine generator(time(nullptr));
    uint seed = 0;
    std::default_random_engine g(seed);

    std::vector<uint> subset_id, remaining_set_id;
    cout << "*** Starting multimeshing" << endl;
    // build a multimesh
    multimesh_sGs(resultsGs.at(0), subset_id, remaining_set_id);
    cout << "*** Multimeshing complete" << endl;

#pragma omp parallel for
    for (uint j = 0; j < max_iters; j++)
    {
        singlesGs(resultsGs.at(j), cloud, covar, g, subset_id, remaining_set_id, 12, 4);
    }

    string file2 = "sgs_output_data";
    ofstream sgs_output_data;
    sgs_output_data.open(file2.c_str());

    string file1 = "back_transf_data";
    ofstream back_data;
    back_data.open(file1.c_str());

    std::vector<std::vector<double>> back_transformed_estimates(max_iters);
    for (uint j = 0; j < max_iters; j++)
    {
        std::vector<double> v(centers.size());

        for (uint i = 0; i < centers.size(); i++)
        {
            v.at(i) = resultsGs.at(j).at(i).get_value(0);
            sgs_output_data << v.at(i) << "\n";
        }

        back_transformed_estimates.at(j) = back_normal_score(v, gaussian_samples, "none", 0, 23);

        for (uint i = 0; i < centers.size(); i++)
        {
            results.at(i).set_value(0, results.at(i).get_value(0) + back_transformed_estimates.at(j).at(i));
        }
    }
    sgs_output_data.close();

    SGSResults sgs_results;

    for (uint i = 0; i < results.size(); i++)
    {
        double mean = results.at(i).get_value(0) / max_iters;
        sgs_results.estimates.push_back(mean);
        back_data << mean << endl;
        double variance = 0.0;
        for (uint j = 0; j < max_iters; j++)
        {
            variance = variance + pow(back_transformed_estimates.at(j).at(i) - mean, 2);
        }
        sgs_results.uncertainties.push_back(variance / max_iters);
    }
    back_data.close();

    back_transformed_estimates.resize(0);
    std::cout << std::endl;

    return sgs_results;

#endif
}

void singlesGs(std::vector<point3d> &krigCenter,
               std::vector<point3d> inputData,
               covariance covar, std::default_random_engine &g, std::vector<uint> first_set, std::vector<uint> remaining_set,
               uint n_input_data, uint n_simulated_data)
{

    const uint n_centers = krigCenter.size();

    std::vector<double> values(n_centers);
    std::map<uint, point3d> alreadySim;

    mat C, D, Ci, pesi;
    int count = 0;
    double average = 0;

    tree3d tree(inputData.begin(), inputData.end());
    tree3d already_sim_tree;

    // random_shuffle(centerIndex.begin(), centerIndex.end());
    shuffle(remaining_set.begin(), remaining_set.end(), g);

    //    unsigned seed = std::chrono::system_clock::now().time_since_epoch().count();

    std::normal_distribution<double> distribution(0, 1);
    std::uniform_real_distribution<double> d(0, 1);

    std::cout << "*** START sGs ***" << endl;

    int tid = omp_get_thread_num();

    ofstream outdata;
    outdata.open("output" + to_string(tid) + ".dat");

    for (uint cid = 0; cid < n_centers; cid++)
    {
        uint local_id;

        if (cid < first_set.size())
        {
            local_id = first_set.at(cid);
        }
        else
        {
            local_id = remaining_set.at(cid - first_set.size());
        }

        point3d *center_OK = &krigCenter.at(local_id);

        double OK_mean = 0.0;
        double OK_var = 0.0;
        bool data_inside_this_cell = false;
        std::vector<int> count_dtset;
        bool isSingular = false;

        std::vector<point3d> near;
        int ndata = n_input_data;

        if (inputData.size() > 0)
            near = tree.k_nearest(*center_OK, n_input_data);

        if (center_OK->get(0) == 40.5 && center_OK->get(1) == 31.5)
        {
            for (uint i = 0; i < near.size(); i++)
            {
                cout << near.at(i) << endl;
            }
            cout << "point" << endl;
        }

        int ndata_inside = 0;
        for (int i = 0; i < near.size(); i++)
        {
            if (dist(*center_OK, near.at(i)) < 0.00005)
            {
                // the data point is inside this cell, we use its values
                OK_mean += near.at(i).get_value(0);
                OK_var = 0;
                data_inside_this_cell = true;
                ndata_inside++;
            }
        }
        if (ndata_inside > 0)
        {
            OK_mean = OK_mean / ndata_inside;
            center_OK->set_value(0, OK_mean);
            values.at(count) = OK_mean;
            count++;
            continue;
        }

        const uint n_search = n_simulated_data;

        std::map<uint, double> near_simulated; // the n_search closest simulated points

        if (alreadySim.size() + near.size() <= 2)
        {
            OK_mean = 0;
            OK_var = 1;
            double value = (distribution(g));
            center_OK->set_value(0, OK_mean + (value * sqrt(OK_var)));

            average += center_OK->get_value(0);
            //        alreadySim.insert(std::pair<uint, pcl::PointXYZI>(centerIndex.at(cid), *center_OK));
            values.at(count) = center_OK->get_value(0);
            already_sim_tree.insert_point(*center_OK);

            count++;
            continue;
        }

        if (alreadySim.size() <= n_search)
        {
            for (const std::pair<uint, point3d> &p : alreadySim)
                near.push_back(p.second);
        }
        else
        {
            std::vector<point3d> n = get_nearest_by_octanct(already_sim_tree, *center_OK, 1 * covar.v.get_maxrange(), covar.v, 2);
            for (uint p = 0; p < n.size(); p++)
                if (p < n_search)
                    near.push_back(n.at(p));
        }

        for (int i = near.size() - 1; i > 0; i--)
        {
            if (dist(*center_OK, near.at(i)) > 1.5 * get_search_radius(center_OK->get(0), center_OK->get(1), center_OK->get(2),
                                                                       near.at(i).get(0), near.at(i).get(1), near.at(i).get(2),
                                                                       covar.v.get_azimuth(), covar.v.get_maxrange(), covar.v.get_minrange()))
            {
                near.erase(near.begin() + i);
            }
        }

        if (near.size() > 2)
        {
            // Remove near-duplicate points that would make C singular
            // Only remove near-identical duplicates (avoid throwing away valid close neighbors)
            remove_near_duplicates(near, 1e-10 * covar.v.get_maxrange());
        }

        if (near.size() > 2)
        {
            C = build_C(near, covar);
            double cond_num = arma::cond(C);
            if (cond_num < 1e12)
            {

                D = build_D(near, *center_OK, covar);
                //        #pragma omp single
                // pesi = solve(C,D,solve_opts::equilibrate);
                // pesi = solve( trimatu(C), D );
                // Ci= inv(C);
                pesi = solveTria(C, D, C.n_rows); // solve(C,D,solve_opts::equilibrate);
                // pesi = Ci * D;
                OK_mean = OK_combiner(pesi, near);
                OK_var = OK_variance(pesi, D,covar.v.sill + covar.v.nugget);

                isSingular = false;
            }
            else
            {
                // Ill-conditioned: add extra regularization and retry.
                // IMPORTANT: regularize only the covariance block (exclude the Lagrange row/col)
                // otherwise the unbiasedness constraint is perturbed and results can be biased.
                double lambda = 1e-8 * std::max(1.0, covar.v.sill);
                if (C.n_rows > 1)
                {
                    C.submat(0, 0, C.n_rows - 2, C.n_cols - 2).diag() += lambda;
                }
                D = build_D(near, *center_OK, covar);

                // cout <<" C "<< C << endl << Ci << endl <<" D "<< D << endl;

                mat joined_CD = std::move(arma::join_rows(C, D));

                if (arma::rank(C) != arma::rank(joined_CD))
                {
                    OK_mean = -999;
                    OK_var = 0;
                    cerr << "SINGULAR" << endl;
                    cerr << " rank C " << arma::rank(C) << " rank C D " << arma::rank(joined_CD) << " " << C.n_rows - 1 << endl;
                    // cerr << " Center C:" << center_OK->x << " " << center_OK->y << endl;
                    isSingular = true;
                }
                else
                {

                    if (!solve(pesi, C, D, solve_opts::refine))
                    {
                        cerr << "Could not solve linear system" << endl;
                    }

                    try
                    {

                        OK_mean = OK_combiner(pesi, near);
                    }
                    catch (...)
                    {
                        outdata << "Exception in OK_combiner " << pesi.size() << " " << endl;
                        outdata.close();
                        exit(9999);
                    }

                    if (isnan(OK_mean))
                    {
                        cout << pesi << endl;
                        exit(999);
                    }

                    OK_var = OK_variance(pesi, D, covar.v.sill + covar.v.nugget);

                    isSingular = false;
                }
            }

            // D = build_D(*near, *center_OK, covar);
            //
        }
        else
        {
            cerr << "!! Warning a completely random value has been generated !!" << endl;
            OK_mean = 0;
            OK_var = 1;
        }

        if (!isSingular)
        {
            if(OK_var < 1e-6)
            {
                cout << "Warning: Variance is very small, simulation might be unstable. Setting variance to 1e-6." << endl;
                cout << "OK_mean: " << OK_mean << " OK_var: " << OK_var << endl;
                cout << "Center: " << center_OK->get(0) << " " << center_OK->get(1) << " " << center_OK->get(2) << endl;
                cout << "Number of neighbors: " << near.size() << endl;
                cout << "Covariance matrix C: " << endl << C << endl;
                OK_var = 1e-6;
            }

            // std::normal_distribution<double> dist(OK_mean, sqrt(OK_var));
            center_OK->set_value(0, OK_mean + gauss_inv(d(g)) * sqrt(OK_var));
            outdata << setprecision(8) << fixed << center_OK->get(0) << "; " << center_OK->get(1) << "; " << center_OK->get_value(0) << "; " << OK_mean << "; " << OK_var << endl;
            average += center_OK->get_value(0);
        }
        else
        {
            center_OK->set_value(0, -DBL_MAX);
        }

        //   if(cid < first_set.size())
        //       already_sim_tree.insert_point(*center_OK);

        alreadySim.insert(std::pair<uint, point3d>(local_id, *center_OK));
        // if(alreadySim.size() < )
        already_sim_tree.insert_point(*center_OK);

        values.at(count) = center_OK->get_value(0);
        count++;

        if (count % 50000 == 0)
            cout << "Simulated nodes :" << count << " PROCESS: " << tid << " Actual mean: " << average / count << endl;
    }

    cout << "Simulation mean: " << average / count << " @ process: " << omp_get_thread_num() << endl;
    summary(values);

    alreadySim.clear();
}
#endif

#if defined(GEOSTATSLIB_USES_ARMADILLO)

/**
 * @brief Performs parallel sequential Gaussian simulation (SGS) on a set of points.
 * 
 * This function performs parallel SGS on a set of points using variogram-based covariance.
 * It cleans the input data from duplicated values, initializes the results, and performs
 * the simulation in parallel using OpenMP.
 * 
 * @param krigCenter A vector of points representing the kriging center.
 * @param samples_values A vector of sample values.
 * @param samples_x A vector of x-coordinates of the samples.
 * @param samples_y A vector of y-coordinates of the samples.
 * @param samples_z A vector of z-coordinates of the samples.
 * @param vario A reference to a Variogram object used for covariance calculation.
 * @param max_iters The maximum number of iterations for the simulation.
 * @param n_input_data The number of input data points.
 * @param n_simulated_data The number of simulated data points.
 * @param search_scale The scale used for the search neighborhood.
 * @param search_by_octant A boolean indicating whether to search by octant.
 * @param seed The seed for random number generation.
 * @return A vector of vectors of points representing the simulation results for each iteration.
 */
std::vector<std::vector<point3d>> parallel_sgs2(std::vector<point3d> krigCenter, const std::vector<double> &samples_values,
                                                const std::vector<double> &samples_x, const std::vector<double> &samples_y, const std::vector<double> &samples_z,
                                                Variogram &vario, const uint max_iters,
                                                const uint n_input_data, const uint n_simulated_data,
                                                const double search_scale,
                                                const bool search_by_octant,
                                                const uint seed)
{

    cinolib::Profiler profiler;
    profiler.push("PARALLEL SGS");

    srand(seed);

    std::vector<point3d> input_data_cleaned;

    for (uint i = 0; i < samples_values.size(); i++)
    {
        //        if (samples_values.at(i) > DBL_MIN)
        //        {
        point3d inputData({samples_x.at(i), samples_y.at(i), samples_z.at(i)}, {samples_values.at(i)});

        //clean the data from duplicated values
        bool is_the_same = false;
        for (point3d pt : input_data_cleaned)
        {
            if (dist(pt, inputData) < 0.005)
                is_the_same = true;
        }

        if (!is_the_same)
            input_data_cleaned.push_back(inputData);
    }

    covariance covar = covariance(vario);
    std::vector<double> perc;
    std::vector<point3d> results(krigCenter.size());


    results = krigCenter;

    std::vector<std::vector<point3d>> resultsGs(max_iters);

#pragma omp parallel for
    for (int j = 0; j < max_iters; j++)
        resultsGs.at(j) = (krigCenter);


    // std::default_random_engine generator(time(nullptr));

    // build a multimesh


#pragma omp parallel for
    for (int j = 0; j < max_iters; j++)
    {
        singlesGs(resultsGs.at(j), input_data_cleaned, covar, j, n_input_data, n_simulated_data, search_scale, search_by_octant, seed);
    }

    string file2 = "sgs_output_data";
    ofstream sgs_output_data2;
    sgs_output_data2.open(file2.c_str());

    for (uint j = 0; j < max_iters; j++)
    {
        string file2 = "sgs_output_" + to_string(j) + ".dat";
        ofstream sgs_output_data;
        sgs_output_data.open(file2.c_str());
        std::vector<double> v(krigCenter.size());

        for (uint i = 0; i < krigCenter.size(); i++)
        {
            v.at(i) = resultsGs.at(j).at(i).get_value(0);
            sgs_output_data << v.at(i) << "\n";
        }
        sgs_output_data.close();
    }

    return resultsGs;
}

/**
 * @brief Performs sequential Gaussian simulation (SGS) on a set of points.
 *
 * This function simulates values at specified kriging centers using input data and a given covariance model.
 * The simulation is performed using a sequential Gaussian simulation approach.
 *
 * @param krigCenter A reference to a vector of points where the simulation will be performed.
 * @param inputData A vector of input data points used for the simulation.
 * @param covar The covariance model used for the simulation.
 * @param run_id The identifier for the current simulation run.
 * @param n_input_data The number of input data points to consider for kriging.
 * @param n_simulated_data The number of simulated data points to consider for kriging.
 * @param search_scale The scale factor for the search radius.
 * @param search_by_octant A boolean flag indicating whether to search by octant.
 * @param distance_cutoff The distance cutoff for considering data points inside a cell.
 * @param s The seed for random number generation.
 */
void singlesGs(std::vector<point3d> &krigCenter,
               std::vector<point3d> inputData,
               covariance covar,
               uint run_id,
               uint n_input_data, uint n_simulated_data, double search_scale,
               bool search_by_octant, const double distance_cutoff, const uint s)
{

    // Get the number of centers
    const uint n_centers = krigCenter.size();
    std::vector<uint32_t> centerIndex(n_centers);
    for (uint32_t i = 0; i < n_centers; i++)
        centerIndex.at(i) = i;

    // Deterministic seed unique per simulation run (never repeats even if #simulations > #threads)
  //  unsigned thread_id = omp_get_thread_num();
  //  uint64_t seed64 = static_cast<uint64_t>(s) + static_cast<uint64_t>(run_id) * 1000003ull + static_cast<uint64_t>(thread_id);
    unsigned seed = s + run_id; //static_cast<unsigned>(seed64 ^ (seed64 >> 32));

    std::vector<double> values(n_centers);
    std::map<uint, point3d> alreadySim;

    mat C, D, Ci, pesi;
    int count = 0;
    double mean = 0;

#ifdef GEOSTATLIB_USES_FLANN
    nn_search3d tree(inputData.begin(), inputData.end());
    nn_search3d already_sim_tree;

#else
    tree3d tree(inputData.begin(), inputData.end());
    tree3d already_sim_tree;
#endif

    std::random_device rd;
    std::mt19937 gg(seed);
    // Shuffle the center indices
    shuffle(centerIndex.begin(), centerIndex.end(), gg);

    // Setup rotation matrix for anisotropic search
    auto rotmat = rotationMatrix(covar.v.get_roll(), covar.v.get_pitch(), covar.v.get_azimuth());

    std::default_random_engine g(seed);
    std::normal_distribution<double> distribution(0, 1);

    int tid = omp_get_thread_num();

    ofstream outdata;
    outdata.open("output" + to_string(tid) + ".dat");

    for (uint cid = 0; cid < n_centers; cid++)
    {
        uint local_id = centerIndex.at(cid);
        point3d *center_OK = &krigCenter.at(local_id);

        double OK_mean = 0.0;
        double OK_var = 0.0;
        bool data_inside_this_cell = false;
        std::vector<int> count_dtset;
        bool isSingular = false;

        std::vector<point3d> near;
        std::vector<double> dists;

        if (inputData.size() > 0)

#ifdef GEOSTATLIB_USES_FLANN
            if (search_by_octant)
                near = get_nearest_by_octanct(tree, *center_OK, covar.v.get_maxrange(), covar.v, n_input_data, n_input_data * 8, search_scale);
            else
                near = tree.range_search(*center_OK, search_scale * covar.v.get_maxrange(), dists, 8 * n_input_data);
#else
            near = get_nearest_by_octanct(tree, *center_OK, search_scale * covar.v.get_maxrange(), n_input_data / 4);
#endif

        int ndata_inside = 0;
        for (int i = 0; i < near.size(); i++)
        {
            if (dist(*center_OK, near.at(i)) < distance_cutoff)
            {
                // The data point is inside this cell, use its values
                OK_mean += near.at(i).get_value(0);
                OK_var = 0;
                data_inside_this_cell = true;
                ndata_inside++;
            }
        }
        if (ndata_inside > 0)
        {
            OK_mean = OK_mean / ndata_inside;
            center_OK->set_value(0, OK_mean);
            values.at(count) = OK_mean;
            count++;
            continue;
        }
        if (!data_inside_this_cell)
        {
            const uint n_search = n_simulated_data;
            std::map<uint, double> near_simulated; // The n_search closest simulated points

            if (alreadySim.size() + near.size() <= 2)
            {
                OK_mean = 0;
                OK_var = 1;
                double value = (distribution(g));
                center_OK->set_value(0, OK_mean + (value * sqrt(OK_var)));
                mean += center_OK->get_value(0);
                values.at(count) = center_OK->get_value(0);
                count++;
                continue;
            }

            if (alreadySim.size() <= n_simulated_data)
            {
                for (const std::pair<uint, point3d> &p : alreadySim)
                {
                    // Ellipsoidic neighbourhood search
                    if (!isDistanceVectorGreaterThanAxis(search_scale * covar.v.get_maxrange(), search_scale * covar.v.get_minrange(),
                                                         search_scale * covar.v.get_zrange(), rotmat,
                                                         p.second.get(0), p.second.get(1), p.second.get(2),
                                                         center_OK->get(0), center_OK->get(1), center_OK->get(2)))
                        near.push_back(p.second);
                }
            }
            else
            {
                std::vector<point3d> n;
                if (search_by_octant)
                    n = get_nearest_by_octanct(already_sim_tree, *center_OK, covar.v.get_maxrange(), covar.v, n_simulated_data, n_simulated_data * 8);
                else
                    n = already_sim_tree.range_search(*center_OK, search_scale * covar.v.get_maxrange(), dists, 8 * n_simulated_data);

                for (const point3d &p : n)
                    if (!isDistanceVectorGreaterThanAxis(search_scale * covar.v.get_maxrange(), search_scale * covar.v.get_minrange(),
                                                         search_scale * covar.v.get_zrange(), rotmat,
                                                         p.get(0), p.get(1), p.get(2),
                                                         center_OK->get(0), center_OK->get(1), center_OK->get(2)))
                        near.push_back(p);
            }

            if (near.size() > 2)
            {
                // Remove near-duplicate points that would make C singular
                // Only remove near-identical duplicates (avoid throwing away valid close neighbors)
                remove_near_duplicates(near, 1e-10 * covar.v.get_maxrange());
            }

            if (near.size() > 2)
            {
                C = build_C(near, covar);
                double cond_num = arma::cond(C);
                if (cond_num < 1e12)
                {
                    D = build_D(near, *center_OK, covar);
                    if (!solve(pesi, C, D))
                    {
                        cerr << "ERROR " << endl;
                        exit(765);
                    }
                    OK_mean = OK_combiner(pesi, near);
                    OK_var = OK_variance(pesi, D, covar.v.sill + covar.v.nugget);
                    if (isnan(OK_mean))
                    {
                        cout << "IsNAN1? " << OK_mean << " " << near.size() << endl;
                        for (double p : values)
                            cerr << p << endl;
                        exit(999);
                    }
                    isSingular = false;
                }
                else
                {
                    // Ill-conditioned: add extra regularization and retry.
                    // IMPORTANT: regularize only the covariance block (exclude the Lagrange row/col)
                    // otherwise the unbiasedness constraint is perturbed and results can be biased.
                    double lambda = 1e-8 * std::max(1.0, covar.v.sill);
                    if (C.n_rows > 1)
                    {
                        C.submat(0, 0, C.n_rows - 2, C.n_cols - 2).diag() += lambda;
                    }
                    D = build_D(near, *center_OK, covar);
                    mat joined_CD = std::move(arma::join_rows(C, D));
                    if (arma::rank(C) != arma::rank(joined_CD))
                    {
                        OK_mean = -999;
                        OK_var = 0;
                        cerr << "SINGULAR" << endl;
                        cerr << " rank C " << arma::rank(C) << " rank C D " << arma::rank(joined_CD) << " " << C.n_rows - 1 << endl;
                        isSingular = true;
                    }
                    else
                    {
                        if (!solve(pesi, C, D, solve_opts::refine))
                        {
                            cerr << "Could not solve linear system" << endl;
                        }
                        try
                        {
                            OK_mean = OK_combiner(pesi, near);
                        }
                        catch (...)
                        {
                            outdata << "Exception in OK_combiner " << pesi.size() << " " << endl;
                            outdata.close();
                            exit(9999);
                        }
                        if (isnan(OK_mean))
                        {
                            cout << pesi << endl;
                            exit(999);
                        }
                        OK_var = OK_variance(pesi, D, covar.v.sill + covar.v.nugget);
                        isSingular = false;
                    }
                }
            }
            else
            {
                //cout << "!! No data found!! Warning a completely random value has been generated !!" << endl;
                OK_mean = 0;
                OK_var = 1;
            }
        }

        if (OK_var < 0)
        {
            OK_mean = 0;
            OK_var = 1;
        }

        if (!isSingular)
        {
            if(OK_var < 1e-6)
            {
                cout << "Warning: Variance is very small, simulation might be unstable. Setting variance to 1e-6." << endl;
                cout << "OK_mean: " << OK_mean << " OK_var: " << OK_var << endl;
                cout << "Center: " << center_OK->get(0) << " " << center_OK->get(1) << " " << center_OK->get(2) << endl;
                cout << "Number of neighbors: " << near.size() << endl;
                cout << "Covariance matrix C: " << endl << C << endl;
                OK_var = 1e-6;
            }
            std::normal_distribution<double> dist(OK_mean, sqrt(OK_var));
            center_OK->set_value(0, dist(g));
            outdata << setprecision(8) << fixed << center_OK->get_value(0) << ";" << OK_mean << ";" << OK_var << endl;
            mean += center_OK->get_value(0);
        }
        else
        {
            OK_mean = 0;
            OK_var = 1;
            std::normal_distribution<double> dist(OK_mean, sqrt(OK_var));
            center_OK->set_value(0, dist(g));
            outdata << setprecision(8) << fixed << center_OK->get_value(0) << ";" << OK_mean << ";" << OK_var << endl;
            mean += center_OK->get_value(0);
            cerr << "SINGULAR" << endl;
        }

        alreadySim.insert(std::pair<uint, point3d>(local_id, *center_OK));
        already_sim_tree.insert_point(*center_OK);
        values.at(count) = center_OK->get_value(0);
        count++;

        if (count % 50000 == 0)
            cout << "Simulated nodes :" << count << " PROCESS: " << tid << " Actual mean: " << mean / count << endl;
    }

    cout << "Simulation mean: " << mean / count << " @ process: " << omp_get_thread_num() << endl;
    summary(values);

    alreadySim.clear();
    }

#endif

#if defined(GEOSTATSLIB_USES_ARMADILLO) && defined(GEOSTATSLIB_USES_CINOLIB)

    ///
    /// \brief parallel_sgs2
    /// \param mesh cinolib's mesh
    /// \param samples_values
    /// \param samples_x
    /// \param samples_y
    /// \param samples_z
    /// \param vario
    /// \param max_iters
    /// \return
    ///
    template <class M, class V, class E, class P>
    std::vector<std::vector<point3d>> parallel_sgs2(const cinolib::AbstractMesh<M, V, E, P> &mesh, const std::vector<double> &samples_values,
                                                    const std::vector<double> &samples_x, const std::vector<double> &samples_y, const std::vector<double> &samples_z,
                                                    Variogram &vario, const uint max_iters,
                                                    const uint n_input_data, const uint n_simulated_data,
                                                    const double search_scale,
                                                    const bool search_by_octant,
                                                    const uint seed)
    {

        cinolib::Profiler profiler;
        profiler.push("PARALLEL SGS");

        srand(seed);

        std::vector<point3d> cloud;

        for (uint i = 0; i < samples_values.size(); i++)
        {
            //        if (samples_values.at(i) > DBL_MIN)
            //        {
            point3d inputData({samples_x.at(i), samples_y.at(i), samples_z.at(i)}, {samples_values.at(i)});

            bool is_the_same = false;
            for (point3d pt : cloud)
            {
                if (dist(pt, inputData) < 0.005)
                    is_the_same = true;
            }

            if (!is_the_same)
                cloud.push_back(inputData);
        }

        covariance covar = covariance(vario);
        std::vector<double> perc;
        std::vector<point3d> krigCenter(mesh.num_polys()), results(mesh.num_polys());

#pragma omp parallel for
        for (uint pid = 0; pid < mesh.num_polys(); pid++)
        {
            cinolib::vec3d center = mesh.poly_centroid(pid);
            point3d center_OK({center.x(), center.y(), center.z()}, {0.0});
            // std::cout << std::fixed << std::setprecision(2)<< center_OK<<endl;
            krigCenter.at(pid) = (center_OK);
            results.at(pid) = (center_OK);
        }

        std::vector<std::vector<point3d>> resultsGs(max_iters);

#pragma omp parallel for
        for (uint j = 0; j < max_iters; j++)
            resultsGs.at(j) = (krigCenter);

        std::vector<uint> subset_id, remaining_set_id;
        // std::default_random_engine generator(time(nullptr));
        cout << "*** Starting multimeshing" << endl;
        // build a multimesh
        multimesh_sGs(mesh, subset_id, remaining_set_id);
        cout << "*** Multimeshing complete" << endl;

#pragma omp parallel for
        for (uint j = 0; j < max_iters; j++)
        {
            singlesGs(krigCenter.size(), resultsGs.at(j), mesh, cloud, covar, j, n_input_data, n_simulated_data, search_scale, search_by_octant, seed);
        }

        string file2 = "sgs_output_data";
        ofstream sgs_output_data2;
        sgs_output_data2.open(file2.c_str());

        for (uint j = 0; j < max_iters; j++)
        {
            string file2 = "sgs_output_" + to_string(j) + ".dat";
            ofstream sgs_output_data;
            sgs_output_data.open(file2.c_str());
            std::vector<double> v(krigCenter.size());

            for (uint i = 0; i < krigCenter.size(); i++)
            {
                v.at(i) = resultsGs.at(j).at(i).get_value(0);
                sgs_output_data << v.at(i) << "\n";
            }
            sgs_output_data.close();
        }

        return resultsGs;
    }

    template <class M, class V, class E, class P>
    std::vector<std::vector<point3d>> parallel_sgs2(const cinolib::AbstractMesh<M, V, E, P> &mesh, const std::vector<double> &samples_values,
                                                    const std::vector<double> &samples_x, const std::vector<double> &samples_y, const std::vector<double> &samples_z,
                                                    const double range, const double sill, const double nugget, const variogram_type &type, const uint max_iters,
                                                    const uint n_input_data, const uint n_simulated_data, const bool search_by_octant, const uint seed)
    {
#if !defined(GEOSTATSLIB_USES_ARMADILLO)

#ifndef GEOSTATSLIB_USES_ARMADILLO

        std::cerr << "ARMADILLO Library is required to exploit " << __FUNCTION__ << std::endl;

#endif

        return SGSResults();

#else

        Variogram vario;
        vario.nugget = nugget;
        vario.sill = sill;
        vario.set_range(range);
        vario.type = type;

        return parallel_sgs2(mesh, samples_values, samples_x, samples_y, samples_z, vario);

#endif
    }

    template <class M, class V, class E, class P>
    SGSResults parallel_sgs2(const cinolib::AbstractMesh<M, V, E, P> &mesh,
                             const std::vector<double> &samples_values, const std::vector<double> &samples_x,
                             const std::vector<double> &samples_y, const std::vector<double> &samples_z,
                             Variogram &vario, const uint max_iters, const normalscore &gaussian_samples,
                             const uint n_input_data, const uint n_simulated_data, const double search_scale,
                             const bool search_by_octant, const uint seed)
    {
#if !defined(GEOSTATSLIB_USES_ARMADILLO)

#ifndef GEOSTATSLIB_USES_ARMADILLO

        std::cerr << "ARMADILLO Library is required to exploit " << __FUNCTION__ << std::endl;

#endif

        return SGSResults();

#else

        cinolib::Profiler profiler;
        profiler.push("PARALLEL SGS");

        srand(seed);
        //   srand(time(nullptr));

        std::vector<point3d> cloud;

        for (uint i = 0; i < samples_values.size(); i++)
        {
            //        if (samples_values.at(i) > DBL_MIN)
            //        {
            point3d inputData({samples_x.at(i), samples_y.at(i), samples_z.at(i)}, {samples_values.at(i)});

            bool is_the_same = false;
            for (point3d pt : cloud)
            {
                if (dist(pt, inputData) < 0.005)
                    is_the_same = true;
            }

            if (!is_the_same)
                cloud.push_back(inputData);
        }

        covariance covar = covariance(vario);
        std::vector<double> perc;
        std::vector<point3d> krigCenter(mesh.num_polys()), results(mesh.num_polys());

#pragma omp parallel for
        for (uint pid = 0; pid < mesh.num_polys(); pid++)
        {
            cinolib::vec3d center = mesh.poly_centroid(pid);
            point3d center_OK({center.x(), center.y(), center.z()}, {0.0});
            cout << center_OK << endl;
            krigCenter.at(pid) = (center_OK);
            results.at(pid) = (center_OK);
        }

        std::vector<std::vector<point3d>> resultsGs(max_iters);

#pragma omp parallel for
        for (uint j = 0; j < max_iters; j++)
            resultsGs.at(j) = (krigCenter);

        // std::default_random_engine generator(time(nullptr));

#pragma omp parallel for
        for (uint j = 0; j < max_iters; j++)
        {
            singlesGs(krigCenter.size(), resultsGs.at(j), mesh, cloud, covar, j, n_input_data, n_simulated_data, search_scale, search_by_octant, seed);
        }

        string file2 = "sgs_output_data";
        ofstream sgs_output_data;
        sgs_output_data.open(file2.c_str());

        string file1 = "back_transf_data";
        ofstream back_data;
        back_data.open(file1.c_str());

        std::vector<std::vector<double>> back_transformed_estimates(max_iters);
        for (uint j = 0; j < max_iters; j++)
        {
            std::vector<double> v(krigCenter.size());

            for (uint i = 0; i < krigCenter.size(); i++)
            {
                v.at(i) = resultsGs.at(j).at(i).get_value(0);
                sgs_output_data << v.at(i) << "\n";
            }

            back_transformed_estimates.at(j) = back_normal_score(v, gaussian_samples, "Extr", 5, 22);
            // back_transformed_estimates.at(j) = back_normal_score(v, gaussian_samples, "none", 5, 22);

            for (uint i = 0; i < krigCenter.size(); i++)
            {
                results.at(i).set_value(0, results.at(i).get_value(0) + back_transformed_estimates.at(j).at(i));
                back_data << back_transformed_estimates.at(j).at(i) << endl;
            }
        }
        sgs_output_data.close();
        back_data.close();

        SGSResults sgs_results;

        for (uint i = 0; i < results.size(); i++)
        {
            double mean = results.at(i).get_value(0) / max_iters;
            sgs_results.estimates.push_back(mean);

            double variance = 0.0;
            for (uint j = 0; j < max_iters; j++)
            {
                variance = variance + pow(back_transformed_estimates.at(j).at(i) - mean, 2);
            }
            sgs_results.uncertainties.push_back(variance / max_iters);
        }
        back_transformed_estimates.resize(0);
        std::cout << std::endl;

        profiler.pop("PARALLEL SGS");

        return sgs_results;

#endif
    }

    template <class M, class V, class E, class P>
    SGSResults parallel_sgs2(const cinolib::AbstractMesh<M, V, E, P> &mesh,
                             const std::vector<double> &samples_values, const std::vector<double> &samples_x, const std::vector<double> &samples_y, const std::vector<double> &samples_z,
                             const Variogram &vario, const uint max_iters, const normalscore &gaussian_samples, bool do_back_normal_score,
                             string type_extraction, const double min_extr, const double max_extr,
                             const uint n_input_data, const uint n_simulated_data, const double search_scale, bool search_by_octant,
                             const uint seed)
    {

#if !defined(GEOSTATSLIB_USES_ARMADILLO)

#ifndef GEOSTATSLIB_USES_ARMADILLO

        std::cerr << "ARMADILLO Library is required to exploit " << __FUNCTION__ << std::endl;

#endif

        return SGSResults();

#else

        cinolib::Profiler profiler;
        profiler.push("PARALLEL SGS");

        srand(time(nullptr));

        std::vector<point3d> cloud;

        for (uint i = 0; i < samples_values.size(); i++)
        {

            point3d inputData({samples_x.at(i), samples_y.at(i), samples_z.at(i)}, {samples_values.at(i)});

            bool is_the_same = false;
            for (point3d pt : cloud)
            {
                if (dist(pt, inputData) < 0.05)
                    is_the_same = true;
            }

            if (!is_the_same)
                cloud.push_back(inputData);
        }

        covariance covar = covariance(vario);
        // std::vector<double> perc;
        std::vector<point3d> krigCenter(mesh.num_polys()), results(mesh.num_polys());

#pragma omp parallel for
        for (uint pid = 0; pid < mesh.num_polys(); pid++)
        {
            cinolib::vec3d center = mesh.poly_centroid(pid);
            point3d center_OK({center.x(), center.y(), center.z()}, {0.0});

            krigCenter.at(pid) = (center_OK);
            results.at(pid) = (center_OK);
        }

        std::vector<std::vector<point3d>> resultsGs(max_iters);

#pragma omp parallel for
        for (uint j = 0; j < max_iters; j++)
            resultsGs.at(j) = (krigCenter);

        std::vector<uint> subset_id, remaining_set_id;
        cout << "*** Starting multimeshing" << endl;
        // build a multimesh
        multimesh_sGs(mesh, subset_id, remaining_set_id);
        cout << "*** Multimeshing complete" << endl;

        // remaining_set_id.clear();

#pragma omp parallel for
        for (uint j = 0; j < max_iters; j++)
        {
            singlesGs(krigCenter.size(), resultsGs.at(j), mesh, cloud, covar, j,

                      n_input_data, n_simulated_data, search_scale, search_by_octant, seed);
        }

        string file2 = "sgs_output_data";
        ofstream sgs_output_data;
        sgs_output_data.open(file2.c_str());

        string file1 = "back_transf_data";
        ofstream back_data;
        back_data.open(file1.c_str());

        std::vector<std::vector<double>> back_transformed_estimates(max_iters);
        for (uint j = 0; j < max_iters; j++)
        {
            std::vector<double> v(krigCenter.size());

            for (uint i = 0; i < krigCenter.size(); i++)
            {
                v.at(i) = resultsGs.at(j).at(i).get_value(0);
                sgs_output_data << v.at(i) << "\n";
            }

            // Pezzo aggiunto per gestire i parametri della back_normal_score dal main
            if (do_back_normal_score)
            {
                back_transformed_estimates.at(j) = back_normal_score(v, gaussian_samples, type_extraction, min_extr, max_extr);
                std::cout << "Back Normal Score Transformation... COMPLETED." << std::endl;
            }
            else
            {
                std::vector<double> temp(v.size(), 0.0);
                back_transformed_estimates.at(j) = temp;
                std::cout << "WARNING: Back Normal Score Transformation is not computed. Set --bns to include the trasformation into SGS." << std::endl;
                temp.clear();
            }

            // back_transformed_estimates.at(j) = back_normal_score(v, gaussian_samples, "Extr", 5, 22);
            // back_transformed_estimates.at(j) = back_normal_score(v, gaussian_samples, "none", 5, 22);

            for (uint i = 0; i < krigCenter.size(); i++)
            {
                results.at(i).set_value(0, results.at(i).get_value(0) + back_transformed_estimates.at(j).at(i));
                // dato che è una somma, se inizializzo a 0 il vettore back_transformed_estimates, se non faccio la back_normal_score, non dovrei alterare i risultati

                back_data << back_transformed_estimates.at(j).at(i) << endl;
            }
        }
        sgs_output_data.close();
        back_data.close();

        SGSResults sgs_results;

        for (uint i = 0; i < results.size(); i++)
        {
            double mean = results.at(i).get_value(0) / max_iters;
            sgs_results.estimates.push_back(mean);

            double variance = 0.0;
            for (uint j = 0; j < max_iters; j++)
            {
                variance = variance + pow(back_transformed_estimates.at(j).at(i) - mean, 2);
            }
            sgs_results.uncertainties.push_back(variance / max_iters);
        }
        back_transformed_estimates.resize(0);
        std::cout << std::endl;

        profiler.pop("PARALLEL SGS");

        return sgs_results;

#endif
    }

    template <class M, class V, class E, class P>
    SGSResults parallel_sgs2(const cinolib::AbstractMesh<M, V, E, P> &mesh,
                             const std::vector<double> &samples_values, const std::vector<double> &samples_x, const std::vector<double> &samples_y, const std::vector<double> &samples_z,
                             const variogram &vario, const uint max_iters, const normalscore &gaussian_samples, bool do_back_normal_score,
                             string type_extraction, const double min_extr, const double max_extr,
                             const uint n_input_data, const uint n_simulated_data, const double search_scale, bool search_by_octant,
                             const uint seed)
    {

#if !defined(GEOSTATSLIB_USES_ARMADILLO)

#ifndef GEOSTATSLIB_USES_ARMADILLO

        std::cerr << "ARMADILLO Library is required to exploit " << __FUNCTION__ << std::endl;

#endif

        return SGSResults();

#else

        cinolib::Profiler profiler;
        profiler.push("PARALLEL SGS");

        srand(time(nullptr));

        std::vector<point3d> cloud;

        for (uint i = 0; i < samples_values.size(); i++)
        {

            point3d inputData({samples_x.at(i), samples_y.at(i), samples_z.at(i)}, {samples_values.at(i)});

            bool is_the_same = false;
            for (point3d pt : cloud)
            {
                if (dist(pt, inputData) < 0.05)
                    is_the_same = true;
            }

            if (!is_the_same)
                cloud.push_back(inputData);
        }

        covariance covar = covariance(vario);
        std::vector<point3d> krigCenter(mesh.num_polys()), results(mesh.num_polys());

#pragma omp parallel for
        for (uint pid = 0; pid < mesh.num_polys(); pid++)
        {
            cinolib::vec3d center = mesh.poly_centroid(pid);
            point3d center_OK({center.x(), center.y(), center.z()}, {0.0});

            krigCenter.at(pid) = (center_OK);
            results.at(pid) = (center_OK);
        }

        std::vector<std::vector<point3d>> resultsGs(max_iters);

#pragma omp parallel for
        for (uint j = 0; j < max_iters; j++)
            resultsGs.at(j) = (krigCenter);

#pragma omp parallel for
        for (uint j = 0; j < max_iters; j++)
        {
            singlesGs(krigCenter.size(), resultsGs.at(j), mesh, cloud, covar, j, n_input_data, n_simulated_data, search_scale, search_by_octant, seed);
        }

        string file2 = "sgs_output_data";
        ofstream sgs_output_data;
        sgs_output_data.open(file2.c_str());

        string file1 = "back_transf_data";
        ofstream back_data;
        back_data.open(file1.c_str());

        std::vector<std::vector<double>> back_transformed_estimates(max_iters);
        for (uint j = 0; j < max_iters; j++)
        {
            std::vector<double> v(krigCenter.size());

            for (uint i = 0; i < krigCenter.size(); i++)
            {
                v.at(i) = resultsGs.at(j).at(i).get_value(0);
                sgs_output_data << v.at(i) << "\n";
            }

            if (do_back_normal_score)
            {
                back_transformed_estimates.at(j) = back_normal_score(v, gaussian_samples, type_extraction, min_extr, max_extr);
            }
            else
            {
                back_transformed_estimates.at(j) = v;
            }

            for (uint i = 0; i < krigCenter.size(); i++)
            {
                results.at(i).set_value(0, results.at(i).get_value(0) + back_transformed_estimates.at(j).at(i));
                back_data << back_transformed_estimates.at(j).at(i) << endl;
            }
        }
        sgs_output_data.close();
        back_data.close();

        SGSResults sgs_results;

        for (uint i = 0; i < results.size(); i++)
        {
            double mean = results.at(i).get_value(0) / max_iters;
            sgs_results.estimates.push_back(mean);

            double variance = 0.0;
            for (uint j = 0; j < max_iters; j++)
            {
                variance = variance + pow(back_transformed_estimates.at(j).at(i) - mean, 2);
            }
            sgs_results.uncertainties.push_back(variance / max_iters);
        }
        back_transformed_estimates.resize(0);
        std::cout << std::endl;

        profiler.pop("PARALLEL SGS");

        return sgs_results;

#endif
    }
#endif

    void multimesh_sGs(std::vector<point3d> & krigCenter, std::vector<uint> & first_set_id, std::vector<uint> & second_set_id)
    {

        double best_var = DBL_MAX;
        double best_sqd = 0;
        uint id_sqd = 0;
        //    uint best_i;
        const uint n_centers = krigCenter.size();
        vector<uint> centerIndex(n_centers);

        for (uint32_t i = 0; i < n_centers; i++)
            centerIndex.at(i) = i;

        first_set_id.push_back(0);
        centerIndex.erase(centerIndex.begin());
        while (first_set_id.size() < n_centers / 100)
        {
            for (uint32_t i = 0; i < centerIndex.size(); i++)
            {
                point3d *p1 = &krigCenter.at(centerIndex.at(i));
                double d = DBL_MAX;
                for (uint32_t j = 0; j < first_set_id.size(); j++)
                {
                    point3d *p2 = &krigCenter.at(first_set_id.at(j));

                    if (d > dist(*p1, *p2))
                        d = dist(*p1, *p2);
                }
                double var_d;

                if (d > best_sqd)
                {
                    // cout <<"BEST: " << p1->get(0) <<" "<<p1->get(1) <<endl;
                    id_sqd = i;
                    // best_var = var_d;
                    best_sqd = d;
                }
            }

            first_set_id.push_back(centerIndex.at(id_sqd));
            //        cout << krigCenter.at(centerIndex.at(id_sqd)).get(0) << " " <<
            //            krigCenter.at(centerIndex.at(id_sqd)).get(1) << " "<<
            //            krigCenter.at(centerIndex.at(id_sqd)).get(2) <<endl;
            centerIndex.erase(centerIndex.begin() + id_sqd);
            best_var = DBL_MAX;
            best_sqd = 0;
        }
        second_set_id = centerIndex;
    }

#ifdef GEOSTATSLIB_USES_CINOLIB
    template <class M, class V, class E, class P>
    void multimesh_sGs(const cinolib::AbstractMesh<M, V, E, P> &mesh, std::vector<uint> &first_set_id, std::vector<uint> &second_set_id)
    {
        uint count_near_simulated = 0;
        std::vector<bool> visited(mesh.num_polys(), false);
        std::queue<uint> pids_to_be_visited;
        std::set<uint> added;
        uint cid = 0;
        second_set_id.resize(mesh.num_polys());

        for (uint32_t i = 0; i < second_set_id.size(); i++)
            second_set_id.at(i) = i;

        pids_to_be_visited.push(second_set_id.at(cid));
        added.insert(second_set_id.at(cid));

        int counter = 0;
        uint N = 40;

        uint multimesh_centers = mesh.num_polys() / N;

        while (count_near_simulated < multimesh_centers)
        {
            if (pids_to_be_visited.empty())
                break;
            uint curr = pids_to_be_visited.front();
            pids_to_be_visited.pop();
            visited.at(curr) = true;
            if (counter % N == 0)
            {
                first_set_id.push_back(curr);
                cinolib::vec3d center = mesh.poly_centroid(curr);
                point3d center_OK({center.x(), center.y(), center.z()}, {0.0});
                //  cout << center_OK << endl;
                count_near_simulated++;
            }
            counter++;

            for (uint pid : mesh.adj_p2p(curr))
            {
                if (added.find(pid) == added.end())
                {
                    pids_to_be_visited.push(pid);
                    added.insert(pid);
                }
            }
        }

        sort(first_set_id.begin(), first_set_id.end(), greater<uint>());
        for (uint pid : first_set_id)
            second_set_id.erase(second_set_id.begin() + pid);
    }
#endif
