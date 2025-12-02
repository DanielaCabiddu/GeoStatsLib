#ifndef NN_SEARCH_H
#define NN_SEARCH_H
#include <flann/flann.h>
#include "point.h"

typedef unsigned int uint;

template<typename coordinate_type, size_t dimensions, size_t num_additionale_variables = 0 >
class nn_search
{
public:
    typedef point__<coordinate_type, dimensions, num_additionale_variables> point_type;


private:
    // Construct index
    flann::KDTreeIndex<flann::L2<double>> *index = nullptr;
    std::vector<point_type> pt_list;
    
public:
    nn_search(const nn_search&) = delete;
    nn_search& operator=(const nn_search&) = delete;


    /**
     * Constructor taking no args.
     *
     *
     **/

    nn_search() {

    }

    nn_search(uint pt_size)
    {
        pt_list.reserve(pt_size);
    }

    /**
     * Constructor taking a pair of iterators. Adds each
     * point in the range [begin, end) to the tree.
     *
     * @param begin start of range
     * @param end end of range
     */
    template<typename iterator>
    nn_search(iterator begin, iterator end)
    {
        set_points(begin,end);
  /*      pt_list = std::vector(begin,end);
        int count = std::distance(begin, end);
        auto it = begin;
        uint d  = 3;//it->get_dimensions();
        flann::Matrix<double> dataset(new double[count * d], count, d);
        uint i = 0;
        for (auto it = begin; it != end; it+=1)
        {
            for(uint j = 0; j<d; j++)
                dataset[i][j] = it->get(j);
            i++;
        }
        // Construct index
        //flann::Index<flann::L2<float>> loc_index(dataset, flann::KDTreeIndexParams());
        //index = new flann::Index<flann::L2<double>>(dataset, flann::KDTreeIndexParams());

        index = new flann::KDTreeIndex<flann::L2<double>>(dataset, flann::AutotunedIndexParams(1,  0.01f, 0., 0.05));
        index->buildIndex();*/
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
        const uint d = 3;
        double* query_data = new double[d];
        flann::Matrix<double> query(query_data, 1, d);
        for(int j = 0; j < d; j++)
            query[0][j] = pt.get(j);

        std::vector<point_type> nearest_nodes;

        int* indices_data = new int[k];
        double* distances_data = new double[k];
        flann::Matrix<int> indices(indices_data, 1, k);
        flann::Matrix<double> distances(distances_data, 1, k);

        flann::SearchParams searchParams;
        searchParams.sorted = true;
        searchParams.cores = 0;
        searchParams.checks = 128;
        searchParams.eps = 0.0; // Set the error bound to 0 for precise 

        index->knnSearch(query, indices, distances, k, searchParams);

        for (int i = 0; i < k; ++i) {
            int indx = indices[0][i];
            nearest_nodes.push_back(pt_list.at(indx));
        }

        // Pulizia della memoria allocata
        delete[] query_data;
        delete[] indices_data;
        delete[] distances_data;

        return nearest_nodes;
    }

    template<typename iterator>
    void set_points(iterator begin, iterator end)
    {
        pt_list = std::vector(begin,end);
        int count = std::distance(begin, end);
        auto it = begin;
        uint d  = 3;//it->get_dimensions();
        flann::Matrix<double> dataset(new double[count * d], count, d);
        uint i = 0;
        for (auto it = begin; it != end; it+=1)
        {
            for(uint j = 0; j<d; j++)
                dataset[i][j] = it->get(j);
            i++;
        }
        // Construct index
        //flann::Index<flann::L2<float>> loc_index(dataset, flann::KDTreeIndexParams());
        //index = new flann::Index<flann::L2<double>>(dataset, flann::KDTreeIndexParams());

        index = new flann::KDTreeIndex<flann::L2<double>>(dataset, flann::AutotunedIndexParams(1,  0.01f, 0., 0.05));
        index->buildIndex();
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

    std::vector<point_type> range_search(const point_type& pt, double r, std::vector<double> &dists,uint max_NN)
    {
        const uint d  = 3;
        flann::Matrix<double> query(new double[d], 1, d);
        for(int j = 0; j<d; j++)
            query[0][j] = pt.get(j);

        std::vector<point_type> nearest_nodes;

        std::vector<std::vector<int>> indices;
        std::vector<std::vector<double>> distances;
        flann::SearchParams searchParams;

        searchParams.sorted = true;// Sort results by distan
        //  searchParams.matrices_in_gpu_ram = true;
        searchParams.cores = 0;
        searchParams.max_neighbors = max_NN;
        searchParams.checks = 128; // Increase the number of checks for more precise search
        searchParams.eps = 0.0; // Set the error bound to 0 for precise search
        //uint k=30;
        index->radiusSearch(query, indices, distances, r*r, searchParams);
        //index->knnSearch(query, indices, distances, k, searchParams);
        dists.reserve(indices.at(0).size());
        nearest_nodes.reserve(indices.at(0).size());

        for (int i = 0; i < indices.at(0).size(); i++) 
        {
            int indx = indices[0][i];
            nearest_nodes.push_back(pt_list.at(indx));
            dists.push_back(distances[0][i]);
        }

        std::vector<std::vector<int>>().swap(indices);
        std::vector<std::vector<double>>().swap(distances);

        free(query.ptr());

        return nearest_nodes;
    }


    void insert_point(const point_type& pt)
    {
        uint d = 3; //pt.get_dimensions();
        flann::Matrix<double> p(new double[d], 1, d);
        pt_list.push_back(pt);
        for(uint j = 0; j < d; j++)
            p[0][j] = pt.get(j);

        if(index == nullptr) {
            index = new flann::KDTreeIndex<flann::L2<double>>(p, flann::AutotunedIndexParams(1, 0.05f, 0., 0.05));
        } else {
            index->addPoints(p,2);
        
        }
    }

   

public:
    /**
     * Libera tutta la memoria utilizzata dall'indice e dai dati.
     * Dopo questa chiamata, l'oggetto è nello stesso stato di un oggetto appena costruito.
     */
    void clear()
    {
        // Deallocazione dell'indice FLANN
        if (index != nullptr) {
            delete index;
            index = nullptr;
        }

        // Svuotamento del vettore dei punti
        pt_list.clear();
        // Se vogliamo liberare anche la memoria riservata
        std::vector<point_type>().swap(pt_list);
    }

    // Aggiunta di un distruttore per garantire la pulizia alla distruzione
    ~nn_search()
    {
        clear();
    }
};









#endif // NN_SEARCH_H
