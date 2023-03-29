#include "indicator_kriging.h"
#include <limits>


void indicator_kriging(std::vector<point3d> &nodes, std::vector<point3d> &input_data,
                       const std::vector<int> categories, const std::vector<Variogram> variograms, const uint n_input_data,
                       double search_radius_scale)
{
    const double NO_ESTIMATE = std::numeric_limits<double>::max() ;

    std::cout << "Starting Indicator Kriging " << endl;


    mat C, D, Ci, pesi;
    int count = 0;
    double mean = 0.0;

    if (input_data.size() == 0)
        return;

    std::vector<std::vector<double>> results(categories.size());
    ///
    /// main loop over all categories
    ///
    for(uint j = 0; j<categories.size(); j++)
    {
        std::vector<point3d> indicator_variable = input_data;

        ///
        /// Building the indicator variable
        ///

        for(uint k = 0; k<indicator_variable.size(); k++)
        {
            if(input_data.at(k).get_value(0) == categories.at(j))
                indicator_variable.at(k).set_value(0,1);
            else
                indicator_variable.at(k).set_value(0,0);
        }

        covariance covar(variograms.at(j));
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

            std::vector<int> count_dtset;

            bool isSingular = false;

            std::vector<point3d> near;

            if (input_data.size() > 0)
                near = tree.k_nearest(*center_OK,n_input_data);



            if(!data_inside_this_cell)
            {
                for(int k = near.size() - 1; k>0; k--)
                {
                    if( dist(*center_OK, near.at(k)) > search_radius_scale * covar.v.get_maxrange() ){
                        near.erase(near.begin() + k);
                    }
                }

                //ORDINARY KRIGING

                if(near.size() > 0)
                {
                    if(compute_ordinary_kriging(*center_OK,near, covar, OK_mean,OK_var))
                    {
                        if(OK_mean < 0 ) OK_mean = 0;
                        if(OK_mean > 1 )
                            OK_mean = 1;
                        result.at(i) = OK_mean;
                    }
                    else
                    {
                        result.at(i) = NO_ESTIMATE;
                    }

                }

                //                if (count % 50000 == 0)
                //                    cout << "Simulated nodes :" << count << " PROCESS: " << tid << " Actual mean: " << mean/count <<endl;
            }

        } //end loop over all nodes

        results.at(j) = result;
    } //endloop over all categories
}
