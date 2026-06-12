#include "indicator_kriging.h"
#include <limits>

#include <omp.h>


void indicator_kriging(std::vector<point3d> &nodes, std::vector<point3d> &input_data,
                       const std::vector<int> categories, const std::vector<Variogram> variograms, const uint n_input_data,
                       bool use_octant_search, double search_radius_scale)
{
    const double NO_ESTIMATE = std::numeric_limits<double>::max() ;
    const double pdf_epsilon = 1E-10;
    const double search_scale = 1.5;

    std::cout << "Starting Indicator Kriging " << std::endl;


    mat C, D, Ci, pesi;
    int count = 0;
    double mean = 0.0;

    if (input_data.size() == 0)
        return;

    std::vector<std::vector<double>> results(categories.size());

    std::vector<double> marginal_probability(categories.size(),0);

    for(uint j = 0; j<categories.size(); j++)
    {
        ///
        /// compute marginal probability for simple kriging
        ///

        for(uint k = 0; k<input_data.size(); k++)
        {
            if(input_data.at(k).get_value(0) == categories.at(j))
            {

                marginal_probability.at(j) += 1;
            }

        }
    }

    for(uint j = 0; j<categories.size(); j++)
        marginal_probability.at(j) = marginal_probability.at(j)/input_data.size();

    ///
    /// main loop over all categories
    /// todo: move parallel to the loop over all nodes but needs thread safe variables
    ///
#pragma omp parallel for
    for(uint cat = 0; cat<categories.size(); cat++)
    {
        std::vector<point3d> indicator_variable = input_data;

        ///
        /// Building the indicator variable
        ///

        for(uint k = 0; k<indicator_variable.size(); k++)
        {
            int s = static_cast<int>(input_data.at(k).get_value(0));
            if(s == categories.at(cat))
                indicator_variable.at(k).set_value(0,1);
            else
                indicator_variable.at(k).set_value(0,0);
        }

        covariance covar(variograms.at(cat));
        ///
        /// \brief tree
        ///

        tree3d   tree(indicator_variable.begin(), indicator_variable.end());
        std::vector<double> result(nodes.size());
        for (uint i = 0; i < nodes.size(); i++)
        {
            point3d *center_OK = &nodes.at(i);

            double OK_mean = 0.0;
            double OK_var = 0.0;
            bool data_inside_this_cell = false;

            //std::vector<int> count_dtset;

            bool isSingular = false;

            std::vector<point3d> near;

            if (input_data.size() > 0)
            {
                if(use_octant_search)
                    near = get_nearest_by_octanct(tree, *center_OK, search_radius_scale * covar.v.get_maxrange(), covar.v, n_input_data);
                else
                    near = tree.k_nearest(*center_OK,n_input_data);




                if(!data_inside_this_cell)
                {
                    /*
                for(int k = near.size() - 1; k>0; k--)
                {
                    if( dist(*center_OK, near.at(k)) > search_radius_scale * covar.v.get_maxrange() ) //trim data behind the search radius
                    {
                        near.erase(near.begin() + k);
                    }
                }
                Not needed
*/

                    //ORDINARY KRIGING

                    if(near.size() > 0)
                    {
                        if(compute_ordinary_kriging(*center_OK,near, covar, OK_mean,OK_var))
                        {
                            if(OK_mean < 0 ) OK_mean = 0;  //quick check if data is in 0-1 range
                            if(OK_mean > 1 )
                                OK_mean = 1;
                            result.at(i) = OK_mean;
                        }
                        else
                        {
                            result.at(i) = NO_ESTIMATE;
                        }



                        /*      if(compute_simple_kriging(*center_OK, near, covar, OK_mean, OK_var,marginal_probability.at(cat)))
                        {
                            if(OK_mean < 0 )
                                OK_mean = 0;  //quick check if data is in 0-1 range
                            if(OK_mean > 1 )
                                OK_mean = 1;
                            result.at(i) = OK_mean;
                        }
                        else
                        {
                            result.at(i) = NO_ESTIMATE;
                        }
*/
                    }


                }

                //                if (count % 50000 == 0)
                //                    cout << "Simulated nodes :" << count << " PROCESS: " << tid << " Actual mean: " << mean/count <<endl;
            }

        } //end loop over all nodes

        results.at(cat) = result;
    }
    //endloop over all categories

    //order violation check
    for (uint i = 0; i < nodes.size(); i++)
    {

        double cumulative  =0.0;
        for(uint j = 0; j<categories.size(); j++)
        {
            if(results.at(j).at(i)<pdf_epsilon)   //make cdf monotonic increasing by adding a small value to all pdf==0;
                results.at(j).at(i) = results.at(j).at(i) + pdf_epsilon;
            cumulative += results.at(j).at(i);
        }
        if(cumulative <= 0)
            exit(-223);
        for(uint j = 0; j<categories.size(); j++)//ensure that cpdf cumulate at 1
        {
            results.at(j).at(i) = results.at(j).at(i) / cumulative;
        }

    }
    //bestguess
    for (uint i = 0; i < nodes.size(); i++)
    {

        uint best_cat = 0;
        double best_pdf = 0;
        for(uint j = 0; j<categories.size(); j++)
        {
            if(best_pdf < results.at(j).at(i))  {

                best_pdf = results.at(j).at(i);
                best_cat = categories.at(j);
            }
        }

        nodes.at(i).set_value(0,best_cat);

    }


}
