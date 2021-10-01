/*#include <Eigen/Core>
#include <iostream>
#include <vector>
#include <cmath>

using Eigen::VectorXf;
using Eigen::MatrixXf;

using namespace std;


class DGM1_class
{
private:
    int p;
    vector<double> hermite_coeff;
    double cov_block_to_block;
public:
    DGM1_class(int p_, vector<double> hermite_coeff_, double cov_block_to_block_) {
        p=p_;
        hermite_coeff = hermite_coeff_;
        cov_block_to_block=cov_block_to_block_;
    }


    float operator()(const Eigen::VectorXf& x)
    {
            double out = hermite_coeff[0] - cov_block_to_block;
            for(int i=0; i<p; i++)
            {
                out = out + hermite_coeff.at(i) * pow(x.x(), (2*i));
            }
            return out;
    }
};

int main()
{

}
*/
