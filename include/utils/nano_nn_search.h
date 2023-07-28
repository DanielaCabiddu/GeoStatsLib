#ifndef NANO_NN_SEARCH_H
#define NANO_NN_SEARCH_H

#include <nanoflann.hpp>
#include "../../../nanoflann/examples/utils.h"
#include "point.h"



template<typename coordinate_type, size_t dimensions, size_t num_additionale_variables = 0 >
class nano_nn_search
{
public:
    typedef point__<coordinate_type, dimensions, num_additionale_variables> point_type;


private:
    // Construct index
    //flann::Index<flann::L2<double>> *index = nullptr;//(dataset, flann::KDTreeIndexParams());
    using my_kd_tree_t = nanoflann::KDTreeSingleIndexAdaptor<
        nanoflann::L2_Simple_Adaptor<double, PointCloud<double>>,
        PointCloud<double>, 3 /* dim */
        >;

    my_kd_tree_t *index;
    PointCloud<double> cloud;
    std::vector<point_type> pt_list;

public:
    nano_nn_search(const nano_nn_search&) = delete;
    nano_nn_search& operator=(const nano_nn_search&) = delete;


    /**
     * Constructor taking no args.
     *
     *
     **/

    nano_nn_search() {

    }

    /**
     * Constructor taking a pair of iterators. Adds each
     * point in the range [begin, end) to the tree.
     *
     * @param begin start of range
     * @param end end of range
     */
    template<typename iterator>
    nano_nn_search(iterator begin, iterator end) {
        pt_list = std::vector(begin,end);
        int count = std::distance(begin, end);
        auto it = begin;
        uint d  = 3;//it->get_dimensions();

        cloud.pts.resize(count);
        uint i = 0;
        for (auto it = begin; it != end; it+=1)
        {

            cloud.pts[i] = {it->get(0),it->get(1),it->get(2)};
            i++;
        }
        // Construct index
        //flann::Index<flann::L2<float>> loc_index(dataset, flann::KDTreeIndexParams());
        index = new my_kd_tree_t(d /*dim*/, cloud, {10 /* max leaf */});
        // index = new flann::Index<flann::L2<double>>(dataset, flann::AutotunedIndexParams());
       // index->buildIndex();
    }



    /**
     * Returns true if the tree is empty, false otherwise.
     */
    //   bool empty() const { return nodes_.empty(); }

    /**
    * Print to cout all points of the tree
    *
    */

    //   void print_nodes()
    //   {
    //       for(int i=0; i<nodes_.size();i++){
    //            std::cout << nodes_.at(i).point_ << std::endl;
    //        }
    //    }


    /**
     * Finds the nearest point in the tree to the given point.
     * It is not valid to call this function if the tree is empty.
     *
     * @param pt a point
     * @return the nearest point in the tree to the given point
     */
    /*    const point_type& nearest(const point_type& pt)
      */


public:
    /**
     * Finds the nearest point in the tree to the given point.
     * It is not valid to call this function if the tree is empty.
     *
     * @param pt a point
     * @return the k nearest point in the tree to the given point
     */

    std::vector<point_type> k_nearest(const point_type& pt, size_t k)
    {

        const uint d  = 3;//pt.get_dimensions();

        double query_pt[d] ;

        // ----------------------------------------------------------------
        // knnSearch():  Perform a search for the N closest points
        // ----------------------------------------------------------------


        std::vector<uint32_t> ret_index(k);
        std::vector<double>    out_dist_sqr(k);



        for(int j = 0; j<d; j++)
            query_pt[j] = pt.get(j);

        std::vector<point_type> nearest_nodes;
        size_t num_results = index->knnSearch(
            &query_pt[0], k, &ret_index[0], &out_dist_sqr[0]);

        // In case of less points in the tree than requested:
        ret_index.resize(k);
        out_dist_sqr.resize(k);


        for (int i = 0; i < ret_index.size(); ++i) {
            int indx = ret_index.at(i);
            nearest_nodes.push_back(pt_list.at(indx));
        }

        return nearest_nodes;
    }

    /*    const std::vector<point_type> k_nearest_per_octant(const point_type& pt, size_t k)
    {
        if (root_ == nullptr)
            throw std::logic_error("tree is empty");
        best_ = nullptr;
        visited_ = 0;
        best_dist_ = MAXFLOAT;
        size_t index = 0;


        knn_nodes = std::priority_queue<node, std::vector<node>, compare_node>();

        KNnearest_by_octant(root_, pt,index,k);

        std::vector<point_type> nearest_nodes;
        while(!knn_nodes.empty()){
            nearest_nodes.push_back(knn_nodes.top().point_);
            knn_nodes.pop();
        }
        return nearest_nodes;
    }
*/
    /**
     * return all points ordered from nearest to farthest
     *
     * @brief nearest_list
     * @param pt
     * @return
     */
    /*
    const std::vector<point_type> nearest_list(const point_type& pt)
    {
        if (root_ == nullptr)
            throw std::logic_error("tree is empty");
        best_ = nullptr;
        visited_ = 0;
        best_dist_ = MAXFLOAT;
        size_t index = 0;
        knn_nodes = std::priority_queue<node, std::vector<node>, compare_node>();
        KNnearest(root_, pt,index,nodes_.size());

        std::vector<point_type> nearest_nodes;
        while(!knn_nodes.empty()){
            nearest_nodes.push_back(knn_nodes.top().point_);
            knn_nodes.pop();
        }
        return nearest_nodes;
    }
*/

    /**
     * Finds the points in the tree within a range r from the given point.
     * It is not valid to call this function if the tree is empty.
     *
     * @param pt a point
     * @param r squared distance
     * @return the points in the tree within a range r from the given point
     */

    std::vector<point_type> range_search(const point_type& pt, double r, std::vector<double> &dists)
    {
        std::vector<point_type> nearest_nodes;

        const uint d  = 3;
        double query_pt[d];

        for(int j = 0; j<d; j++)
            query_pt[j] = pt.get(j);

        const double search_radius = static_cast<double>(r);
        std::vector<nanoflann::ResultItem<uint32_t, double>> ret_matches;
        dump_mem_usage();
        nanoflann::SearchParameters params;
        params.sorted = true;

        const size_t nMatches =
            index->radiusSearch(&query_pt[0], pow(search_radius,2), ret_matches);





        for (int i = 0; i < ret_matches.size(); ++i) {
            int indx = ret_matches.at(i).first;
            nearest_nodes.push_back(pt_list.at(indx));
            dists.push_back(ret_matches.at(i).second);
        }

        return nearest_nodes;
    }


    void insert_point(const point_type& pt)
    {
        uint d  = 3;//pt.get_dimensions();
        PointCloud<double> cloud;
        size_t i = cloud.pts.size() - 1;


        cloud.pts.push_back( {pt.get(0),pt.get(1),pt.get(2)} );

        // Construct index
        //flann::Index<flann::L2<float>> loc_index(dataset, flann::KDTreeIndexParams());




            index = new my_kd_tree_t(d /*dim*/, cloud, {10 /* max leaf */});

            index->buildIndex();

    }
};



#endif // NANO_NN_SEARCH_H
