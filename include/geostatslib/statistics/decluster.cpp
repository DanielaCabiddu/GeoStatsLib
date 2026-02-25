#include "decluster.h"
#include "algorithm"
#include <math.h>
#include <iomanip>

using namespace std;

vector<double> decluster3d(vector<double>
                               &samples_x,
                           vector<double> &samples_y,
                           vector<double> &samples_z,
                           double cell_size_xy,
                           double cell_size_z,
                           uint n_step_xy,
                           uint n_step_z )
{
    double min_x = *min_element(samples_x.begin(),samples_x.end());
    double min_y = *min_element(samples_y.begin(),samples_y.end());
    double min_z = *min_element(samples_z.begin(),samples_z.end());

    double max_x = *max_element(samples_x.begin(),samples_x.end());
    double max_y = *max_element(samples_x.begin(),samples_x.end());
    double max_z = *max_element(samples_x.begin(),samples_x.end());

    double range_x = max_x - min_x;
    double range_y = max_y - min_y;
    double range_z = max_z - min_z;

    double offset_xy, offset_z;
    offset_xy = (cell_size_xy/2)/n_step_xy;
    offset_z = (cell_size_z /2)/n_step_z;


    vector<vector<vector<int>>> celle = make_3d_vector<int>((uint)((range_z/cell_size_z)+1) , (uint)((range_y/cell_size_xy)+1),(uint)((range_x/cell_size_xy)+1) , 20);



    return {};
}



/**
 * @brief Performs 2D declustering on spatial samples using a cell-based weighting scheme.
 * 
 * This function implements a declustering algorithm that assigns weights to spatial samples
 * based on their distribution in a 2D grid. Samples in densely populated cells receive lower
 * weights, while samples in sparsely populated cells receive higher weights. This helps to
 * reduce bias introduced by clustered sampling.
 * 
 * @param samples_x Reference to a vector containing the X-coordinates of the samples.
 * @param samples_y Reference to a vector containing the Y-coordinates of the samples.
 * @param cell_size_xy The size of the grid cells used for declustering (same for X and Y axes).
 * @param n_step_xy The number of offset steps to apply within each cell. Higher values improve
 *                   accuracy but increase computational cost.
 * 
 * @return A vector of declustering weights, one for each input sample. Weights are normalized
 *         to sum to the number of samples. Returns an empty vector if no samples are provided.
 * 
 * @note The function uses multiple grid offset steps to account for boundary effects and
 *       improve the robustness of weight calculations.
 * @note Input vectors must have the same size.
 * @note A debug output statement using cout is present in the code and should be removed or
 *       conditioned for production use.
 */
vector<double> decluster2d(vector<double>
                               &samples_x,
                           vector<double> &samples_y,
                           double cell_size_xy,
                           uint n_step_xy )
{
    if(samples_x.size() == 0)
        return vector<double>(0);
    double min_x = *min_element(samples_x.begin(),samples_x.end());
    double min_y = *min_element(samples_y.begin(),samples_y.end());


    double max_x = *max_element(samples_x.begin(),samples_x.end());
    double max_y = *max_element(samples_y.begin(),samples_y.end());

    double range_x = max_x - min_x;
    double range_y = max_y - min_y;

    double offset_xy, offset_z;
    vector<vector<double>> weight(samples_x.size(),vector<double>(n_step_xy,0.0));

    offset_xy = (cell_size_xy/2)/n_step_xy;

    for(uint k = 0; k < n_step_xy; k++)
    {
        vector<vector<uint>> celle = make_2d_vector<uint>( (uint)ceil((range_x/cell_size_xy)+1), (uint)ceil((range_y/cell_size_xy)+1) , 0);

        double shift_xy = k * offset_xy;

        for(uint i = 0 ; i < samples_x.size(); i++){
            uint n_x = floor((samples_x.at(i) - min_x + shift_xy) / cell_size_xy);
            uint n_y = floor((samples_y.at(i) - min_y + shift_xy) / cell_size_xy);
            if(n_x<0 || n_y < 0)
                cout << n_x << " " << n_y << endl;



            celle[n_x][n_y] = celle[n_x][n_y] + 1;

            if(fmod((samples_x.at(i) - min_x + shift_xy) , cell_size_xy) == 0 &&
                n_x>0)
                celle[n_x-1][n_y] = celle[n_x-1][n_y] + 1;

            if(fmod((samples_y.at(i) - min_y + shift_xy) , cell_size_xy) == 0 &&
                n_y>0)
                celle[n_x][n_y -1] = celle[n_x][n_y - 1] + 1;

            if(fmod((samples_x.at(i) - min_x + shift_xy) , cell_size_xy) == 0 &&
                n_x>0 &&
                fmod((samples_y.at(i) - min_y + shift_xy) , cell_size_xy) == 0 &&
                n_y>0)
                celle[n_x-1][n_y -1] = celle[n_x-1][n_y - 1] + 1;

        }

        for(uint i = 0 ; i < samples_x.size(); i++)
        {
            uint n_x = floor((samples_x.at(i) - min_x+ shift_xy) / cell_size_xy);
            uint n_y = floor((samples_y.at(i) - min_y+ shift_xy) / cell_size_xy);
            if(celle[n_x][n_y] > 0)
                weight.at(i).at(k) = 1.0 / celle[n_x][n_y];

        }
    }

    vector<double> w(samples_x.size());

    for(uint i = 0 ; i < samples_x.size(); i++)
    {

        for(uint k = 0; k < n_step_xy; k++)
        {

            w.at(i) = w.at(i) + weight.at(i).at(k);

        }
        w.at(i) = w.at(i)/n_step_xy;
      //  cout <<setprecision(10)<<fixed << samples_x.at(i) << " " << samples_y.at(i) << " " <<w.at(i)<<endl;
    }
    weight.clear();

    return w;
}
