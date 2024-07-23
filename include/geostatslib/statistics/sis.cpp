#include "sis.h"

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
#include <algorithm>



void parallel_sis(std::vector<point3d> &nodes, std::vector<point3d> &input_data, const std::vector<int> categories, const std::vector<Variogram> variograms,
                  const uint n_sim, const uint n_input_data, const uint n_simulated_data, double search_radius_scale)
{
#if !defined(GEOSTATSLIB_USES_ARMADILLO)




    std::cerr << "ARMADILLO Library is required to exploit " << __FUNCTION__ << std::endl;



    return SGSResults();

#else

    uint n_centers = nodes.size();
    std::vector<uint32_t> centerIndex(n_centers);
    std::vector<short> guessed_cat(n_centers);
    for (uint32_t i = 0; i < n_centers; i++)
        centerIndex.at(i) = i;

    //init with a fixed seed for reproducibility
    std::mt19937 gg(123); // Replace 123 with your desired seed value
    //std::random_device rd;
    // std::mt19937 gg(rd());
    //shuffle(remaining_set.begin(), remaining_set.end(), gg);
    std::cout << "*** Starting sIs " << endl;

    std::vector<std::vector<unsigned short>> indicator_variables;
    std::vector<std::vector<unsigned short>> already_sim_indicator_variables;
    std::vector<short> variable(input_data.size());
    std::vector<std::vector<short>> results (n_sim);
    std::vector<double> marginal_probability(categories.size(),0);
    for(uint j = 0; j<categories.size(); j++)
    {
        std::vector<unsigned short> indicator_variable(input_data.size());

        ///
        /// Building the indicator variable
        ///

        for(uint k = 0; k<indicator_variable.size(); k++)
        {
            if(input_data.at(k).get_value(0) == categories.at(j))
            {
                indicator_variable.at(k) = 1;
                marginal_probability.at(j) += 1;
            }
            else
                indicator_variable.at(k) = 0;
        }
        indicator_variables.push_back(indicator_variable);
    }
    for(uint j = 0; j<categories.size(); j++)
        marginal_probability.at(j) = marginal_probability.at(j)/input_data.size();

    ///
    /// make input data pointing to variables and
    ///
    for(unsigned int k = 0; k < input_data.size(); k++)
    {
        variable.at(k) = input_data.at(k).get_value(0);
        input_data.at(k).set_value(0,k);
    }
    // tree3d   tree(input_data.begin(), input_data.end());
    nn_search3d tree(input_data.begin(), input_data.end());

    for(unsigned int index = 0; index < centerIndex.size(); index++)
    {
        std::vector<unsigned short> var(categories.size(),0);
        already_sim_indicator_variables.push_back( var );

        nodes.at(index).set_value(0,index);
    }

    // variable to store pdfs of each simulation
    std::vector<std::vector<std::vector<double>>> pdfs;
    //init pdfs with number of simulations, number of nodes, number of categories
    for(unsigned int n = 0; n< n_sim; n++)
    {
        std::vector<std::vector<double>> pdf;
        for(unsigned int index = 0; index < centerIndex.size(); index++)
        {
            std::vector<double> pdf_cat(categories.size(),0);
            pdf.push_back(pdf_cat);
        }
        pdfs.push_back(pdf);
    }

    //#pragma omp parallel for
    for(unsigned int n = 0; n< n_sim; n++)
    {
        std::cout << "ITERATION N° " << n <<std::endl;
        ///
        /// \brief shuffle the order of visiting nodes
        ///
        shuffle(centerIndex.begin(), centerIndex.end(), gg);

        // double search_scale = 1.2;

        std::vector<short> rs(nodes.size());

        unsigned seed = std::chrono::system_clock::now().time_since_epoch().count();

        //   std::default_random_engine g(seed + 2*omp_get_thread_num()+rand());
        std::default_random_engine g(seed + rand());

        //   std::normal_distribution<double> distribution(0, 1);
        std::uniform_real_distribution<double> distr(0, 1);


        nn_search3d already_sim_tree;
        std::vector<point3d> v_n;



        for(unsigned int ind = 0; ind < centerIndex.size(); ind++)
        {

            // std::map<uint, point3d> alreadySim;

            std::vector<double> result(categories.size());

            unsigned int index = centerIndex.at(ind);
#pragma omp parallel for
            for(uint cat = 0; cat<categories.size(); cat++)
            {

                covariance covar(variograms.at(cat));
                point3d *center_OK = &nodes.at(index);

                double OK_mean = 0.0;
                double OK_var = 0.0;
                bool data_inside_this_cell = false;

                //std::vector<int> count_dtset;

                //  bool isSingular = false;

                std::vector<point3d> near,as_near;
                std::vector<double> dists;
                uint nearest_as = 3;
                if (input_data.size() > 0)
                    //   near = tree.range_search(*center_OK, search_scale * covar.v.get_maxrange(), dists, n_input_data);
                    near = get_nearest_by_octanct(tree, *center_OK,  search_radius_scale * covar.v.get_maxrange(), covar.v , n_input_data, 40 ,search_radius_scale );






                vector<double> marg_p(categories.size());
                for( int k = near.size() - 1; k >= 0; k--)
                {
                    for (int c = 0; c < categories.size(); c++)
                    {
                        unsigned int l = near.at(k).get_value(0);

                        marg_p.at(c) = marg_p.at(c) + indicator_variables.at(c).at(l);
                    }

                }

                for (int c = 0; c < categories.size(); c++)
                {

                    marg_p.at(c) = marg_p.at(c) / near.size();
                }

                if(ind > 4)
                {

                    as_near = get_nearest_by_octanct(already_sim_tree, *center_OK,  covar.v.get_maxrange() ,covar.v , n_simulated_data, 40, search_radius_scale );
                }


                if(!data_inside_this_cell)
                {
                    for( int k = near.size() - 1; k >= 0; k--)
                    {
                        unsigned int l = near.at(k).get_value(0);
                        near.at(k).set_value(0, indicator_variables.at(cat).at(l) );
                        //                        if( dist(*center_OK, near.at(k)) > search_radius_scale * covar.v.get_maxrange() ) //trim data behind the search radius
                        //                        {
                        //                            near.erase(near.begin() + k);
                        //                        }
                    }

                    for( int k = as_near.size()-1; k >= 0; k--)
                    {
                        unsigned int l = as_near.at(k).get_value(0);
                        as_near.at(k).set_value(0, already_sim_indicator_variables.at(l).at(cat) );
                        //                        if( dist(*center_OK, near.at(k)) > search_radius_scale * covar.v.get_maxrange() ) //trim data behind the search radius
                        //                        {
                        //                            near.erase(near.begin() + k);
                        //                        }
                        near.push_back(as_near.at(k));
                    }

                    //ORDINARY KRIGING
                    // Check if there are any duplicate elements in 'near' vector
                    if(index == 16796)
                    {
                        fabs(1);
                        cout << "stop" << endl;
                    }


                    std::vector<point3d> unique_near;
                    for (const auto& point : near) {
                        bool unique = true;
                        for(auto& point2 : unique_near)
                        {
                            if(dist(point,point2)<1)
                                unique = false;
                        }
                        if(unique)
                            unique_near.push_back(point);


                    }
                    near = unique_near;

                    if(index == 16796 && cat == 4)
                    {
                        fabs(1);
                        cout << "stop" << endl;
                    }


                    if(near.size() > 0)
                    {
                        if(compute_ordinary_kriging(*center_OK, near, covar, OK_mean, OK_var))
                        {
                            if(OK_mean < 0 )
                                OK_mean = 0;  //quick check if data is in 0-1 range
                            if(OK_mean > 1 )
                                OK_mean = 1;
                            result.at(cat) = OK_mean;
                        }
                        else
                        {
                            result.at(cat) = NO_ESTIMATE;
                        }


                        /*  if(compute_simple_kriging(*center_OK, near, covar, OK_mean, OK_var,marginal_probability.at(cat)))
                        {
                            if(OK_mean < 0 )
                                OK_mean = 0;  //quick check if data is in 0-1 range
                            if(OK_mean > 1 )
                                OK_mean = 1;
                            result.at(cat) = OK_mean;
                        }
                        else
                        {
                            result.at(cat) = NO_ESTIMATE;
                        }
*/
                    }





                } // end of if not data_inside




            } //endl categories loop

            //order violation check

            double cumulative  =0.0;
            for(uint j = 0; j<categories.size(); j++)
            {
                if(result.at(j) < pdf_epsilon)   //make cdf monotonic increasing by adding a small value to all pdf==0;
                    result.at(j) = result.at(j) + pdf_epsilon;
                cumulative += result.at(j);
            }
            if(cumulative <= 0)
                exit(-223);
            for(uint j = 0; j<categories.size(); j++)//ensure that cpdf cumulate at 1
            {
                result.at(j) = result.at(j) / cumulative;
            }

            for(uint j = 0; j<categories.size(); j++) //store pdf for each simualiton
            {
                pdfs.at(n).at(index).at(j) = result.at(j);
            }

            for(uint j = 1; j<categories.size(); j++) //compute cdf
            {
                result.at(j) += result.at(j-1);
            }

            double rand_value = distr(g);
            double guessed_cat_index = 0;

            for(unsigned int j = 0; j<categories.size(); j++)
            {
                guessed_cat_index = j;
                if( result.at(j)  > rand_value )
                    break;


            }


            rs.at(index) = guessed_cat_index;

            std::vector<unsigned short> var(categories.size(),0);
            var.at(guessed_cat_index) = 1;
            already_sim_indicator_variables.at(index) = var;
            if(ind < 2)
            {
                v_n.push_back( nodes.at(index) );
                //already_sim_tree.set_points(v_n.begin(), v_n.end());
            }
            else if(ind == 2)
            {
                v_n.push_back( nodes.at(index) );
                already_sim_tree.set_points(v_n.begin(), v_n.end());

            }
            else if(ind > 2)
                already_sim_tree.insert_point(nodes.at(index));

            //                if (count % 50000 == 0)
            //                    cout << "Simulated nodes :" << count << " PROCESS: " << tid << " Actual mean: " << mean/count <<endl;


        } //end loop on centers
        results.at(n) = rs;
    } //end loop on simulation;

    //compute the average pdf for each node and each simualiton
    std::vector<std::vector<double>> avg_pdf;
    for(unsigned int index = 0; index < centerIndex.size(); index++)
    {
        std::vector<double> avg_pdf_cat(categories.size(),0);
        for(unsigned int n = 0; n < n_sim; n++)
        {
            for(unsigned int j = 0; j<categories.size(); j++)
            {
                avg_pdf_cat.at(j) += pdfs.at(n).at(index).at(j);
            }
        }
        for(unsigned int j = 0; j<categories.size(); j++)
        {
            avg_pdf_cat.at(j) = avg_pdf_cat.at(j) / n_sim;
        }
        avg_pdf.push_back(avg_pdf_cat);
    }

    //save to files the average pdfs
    for(unsigned int j = 0; j<categories.size(); j++)
    {
        std::ofstream file;
        file.open("pdf_cat_"+std::to_string(j)+".txt");
        for(unsigned int index = 0; index < centerIndex.size(); index++)
        {
            file << avg_pdf.at(index).at(j) << std::endl;
        }
        file.close();
    }

    ///
    /// Apply MAP
    /// Search for the most frequent cat and set as result
    ///
    std::cout << "Searching for best guesses" << std::endl;
    for(unsigned int index = 0; index < centerIndex.size(); index++)
    {
        std::vector<unsigned int> cat_count(categories.size(),0);
        for(unsigned int n = 0; n < n_sim; n++)
        {
            cat_count.at(results.at(n).at(index))++;
        }

        unsigned int best = 0, best_index = 0;
        for(unsigned int k = 0; k< categories.size(); k++)
            if(best < cat_count.at(k))
            {
                best = cat_count.at(k);
                best_index = k;
            }

        guessed_cat.at(index) = categories.at(best_index);
        nodes.at(index).set_value(0,guessed_cat.at(index));
    }


#endif
}
