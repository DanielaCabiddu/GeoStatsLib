#ifndef KDTREE_H
#define KDTREE_H

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <random>
#include <vector>
#include <queue>
#include <cfloat>
#include "point.h"



template<typename coordinate_type, size_t dimensions, size_t num_additionale_variables = 0 >
class kdtree
{
public:
    typedef point__<coordinate_type, dimensions, num_additionale_variables> point_type;


private:

    struct node {
        node(const point_type& pt) : point_(pt), left_(nullptr), right_(nullptr) {}
        coordinate_type get(size_t index) const {
            return point_.get(index);
        }
        double distance(const point_type& pt)  {
            dist=point_.distance(pt);
            return dist;
        }

        double return_distance(const point_type& pt) const {
            return point_.distance(pt);

        }
        bounding_box<coordinate_type, dimensions, num_additionale_variables> bbox;
        point_type point_;
        node* left_;
        node* right_;
        double dist = std::numeric_limits<double>::max();
    };

    struct compare_node{
    public:
        bool operator()(const node &n1, const node &n2)
        {
            return n1.dist < n2.dist;
        }
    };

private:

    node* root_ = nullptr;
    node* best_ = nullptr;
    double best_dist_ = 0;
    size_t visited_ = 0;
    std::vector<node> nodes_;
    
    // NOTE: knn_nodes_ used to be a thread_local static. That is fragile when
    // using nested threads (std::thread + OpenMP). We now pass a local
    // priority_queue into recursive functions instead of using a static.


    struct node_cmp {
        node_cmp(size_t index) : index_(index) {}
        bool operator()(const node& n1, const node& n2) const {
            return n1.point_.get(index_) < n2.point_.get(index_);
        }
        size_t index_;
    };



    node* make_tree(size_t begin, size_t end, size_t index) {
        if (end <= begin)
            return nullptr;
        size_t n = begin + (end - begin)/2;
        auto i = nodes_.begin();
        std::nth_element(i + begin, i + n, i + end, node_cmp(index));
        // std::cout<<"Nodes "<<nodes_.size()<<std::endl;
        // for(node no : nodes_)
        //    std::cout<<no.point_;
        //std::cout << std::endl;
        //  std::cout << begin << " " <<n<<" "<< end << std::endl;
        for(size_t i = begin; i<end; i++)
        {
            nodes_[n].bbox.update_bbox( nodes_[i].point_ );
        }


        index = (index + 1) % dimensions;

        nodes_[n].left_ = make_tree(begin, n, index);
        nodes_[n].right_ = make_tree(n + 1, end, index);
        return &nodes_[n];
    }

    void nearest(node* root, const point_type& point, size_t index) {
        if (root == nullptr)
            return;
        ++visited_;
        // std::cout<<root->bbox << std::endl;
        double d = root->distance(point);
        if (best_ == nullptr || d < best_dist_) {
            best_dist_ = d;
            best_ = root;
        }
        if (best_dist_ == 0)
            return;
        double dx = root->get(index) - point.get(index);
        index = (index + 1) % dimensions;
        nearest(dx > 0 ? root->left_ : root->right_, point, index);
        if (dx * dx >= best_dist_)
            return;
        nearest(dx > 0 ? root->right_ : root->left_, point, index);
    }

    node* insert_point(node *root, const point_type& point, size_t index){
        if(root == nullptr ){
            root = new node(point);
            return root;
        }
        root->bbox.update_bbox( point );
        uint cd = index%dimensions;

        if(point.get(cd) < root->point_.get(cd))
            root->left_ = insert_point(root->left_, point, ++index);
        else
            root->right_ = insert_point(root->right_, point, ++index);

        return root;
    }
public:
    kdtree(const kdtree&) = delete;
    kdtree& operator=(const kdtree&) = delete;


    /**
     * Constructor taking no args.
     *
     *
     **/

    kdtree() {
        root_ = nullptr;
    }

    /**
     * Constructor taking a pair of iterators. Adds each
     * point in the range [begin, end) to the tree.
     *
     * @param begin start of range
     * @param end end of range
     */
    template<typename iterator>
    kdtree(iterator begin, iterator end) : nodes_(begin, end) {
        root_ = make_tree(0, nodes_.size(), 0);
    }

    /**
     * Constructor taking a function object that generates
     * points. The function object will be called n times
     * to populate the tree.
     *
     * @param f function that returns a point
     * @param n number of points to add
     */
    template<typename func>
    kdtree(func&& f, size_t n) {
        nodes_.reserve(n);
        for (size_t i = 0; i < n; ++i)
            nodes_.push_back(f());
        root_ = make_tree(0, nodes_.size(), 0);
    }

    /**
     * Returns true if the tree is empty, false otherwise.
     */
    bool empty() const { return nodes_.empty(); }

    /**
    * Print to cout all points of the tree
    *
    */

    void print_nodes()
    {
        for(int i=0; i<nodes_.size();i++){
            std::cout << nodes_.at(i).point_ << std::endl;
        }
    }

    /**
     * Returns the number of nodes visited by the last call
     * to nearest().
     */
    size_t visited() const { return visited_; }

    /**
     * Returns the distance between the input point and return value
     * from the last call to nearest().
     */
    double distance() const { return std::sqrt(best_dist_); }

    /**
     * Finds the nearest point in the tree to the given point.
     * It is not valid to call this function if the tree is empty.
     *
     * @param pt a point
     * @return the nearest point in the tree to the given point
     */
    const point_type& nearest(const point_type& pt) {
        if (root_ == nullptr)
            throw std::logic_error("tree is empty");
        best_ = nullptr;
        visited_ = 0;
        best_dist_ = 0;
        nearest(root_, pt, 0);
        return best_->point_;
    }


    bool compare_BB_pt_dist( node* root, const point_type& pnt, double dist)
    {

        for(int i = 0; i< dimensions; i++){

            if(pow( pnt.get( i ) - root->bbox.min_x.at(i) , 2) < dist)
                return true;

            if(pow( pnt.get( i ) - root->bbox.max_x.at(i) , 2) > dist)
                return true;

        }
        return false;

        //sq_dist += root->bbox.max_x.at(i);
    }

    bool pt_is_in_bbox( node* root, const point_type& pnt)
    {
        double sq_dist=0;
        for(int i = 0; i< dimensions; i++){
            if(fabs( pnt.get( i ) < root->bbox.min_x.at(i) ))
                return false;

            if(fabs( pnt.get( i ) > root->bbox.max_x.at(i) ) )
                return false;

        }
        return true;

        //sq_dist += root->bbox.max_x.at(i);
    }

    void KNnearest(node* root, const point_type& point, size_t index, size_t k,
                   std::priority_queue<node, std::vector<node>, compare_node> &knn_nodes) {
        if (root == nullptr)
            return;
        ++visited_;
        // std::cout<<root->bbox << std::endl;
        double d = root->distance(point);
        if(knn_nodes.size() < k)
        {
            knn_nodes.push(*root);
            best_dist_ = d;
        }
        else
        {
            if ( d < knn_nodes.top().return_distance(point) /* best_dist_*/)
            {
                knn_nodes.pop();
                knn_nodes.push(*root);
                best_dist_ = d;
            }
        }


        double top_dist = root->distance(knn_nodes.top().point_);
        if( root->left_ != nullptr)
            if(compare_BB_pt_dist( root->left_,point,  top_dist) || pt_is_in_bbox(root->left_, point))
            {
                KNnearest(root->left_, point, index, k, knn_nodes);
            }
        if( root->right_ != nullptr)
            if(compare_BB_pt_dist( root->right_, point,  top_dist) || pt_is_in_bbox(root->right_, point))
            {
                KNnearest(root->right_, point, index, k, knn_nodes);
            }

        //        double dx = root->get(index) - point.get(index);
        //        index = (index + 1) % dimensions;
        //        nearest(dx > 0 ? root->left_ : root->right_, point, index);
        //        if (dx * dx >= best_dist_)
        //            return;
        //        nearest(dx > 0 ? root->right_ : root->left_, point, index);
    }


    void KNnearest_by_octant(node* root, const point_type& point, size_t index, size_t k,
                             std::priority_queue<node, std::vector<node>, compare_node> &knn_nodes) {
        if (root == nullptr)
            return;
        ++visited_;
        size_t n_octants = pow(2,dimensions);
        // std::cout<<root->bbox << std::endl;
        std::vector<std::priority_queue<node, std::vector<node>, compare_node>> oct(n_octants);
        double d = root->distance(point);

        uint o = 0;
        for(uint i = 0; i<dimensions; i++)
        {
            if(point.get(i) -  root->point_.get(i) >= 0)
                o = o + pow(2,i);

        }



        if(oct.at(o).size() < k)
        {
            oct.at(o).push(*root);
            best_dist_ = d;
        }
        else
        {
            if ( d < oct.at(o).top().return_distance(point) /* best_dist_*/)
            {
                oct.at(o).pop();
                oct.at(o).push(*root);
                best_dist_ = d;
            }
        }


        double top_dist_ = root->distance(oct.at(o).top().point_);
        if( root->left_ != nullptr)
            if(pt_is_in_bbox(root->left_, point)||compare_BB_pt_dist( root->left_,point,  top_dist_))
            {
                KNnearest(root->left_, point, index, k, knn_nodes);
            }
        if( root->right_ != nullptr)
            if(pt_is_in_bbox(root->right_, point) || compare_BB_pt_dist( root->right_, point,  top_dist_))
            {
                KNnearest(root->right_, point, index, k, knn_nodes);
            }

        //        double dx = root->get(index) - point.get(index);
        //        index = (index + 1) % dimensions;
        //        nearest(dx > 0 ? root->left_ : root->right_, point, index);
        //        if (dx * dx >= best_dist_)
        //            return;
        //        nearest(dx > 0 ? root->right_ : root->left_, point, index);
        for(std::priority_queue<node, std::vector<node>, compare_node> q:oct)
        {
            while(!q.empty()){
                knn_nodes.push(q.top());
                q.pop();
            }
        }

    }


private:
    ///
    /// \abstract range_search
    /// \param r is the range
    ///

    void range_search(node* root, const point_type& point, size_t index, double r,
                      std::priority_queue<node, std::vector<node>, compare_node> &knn_nodes) {
        if (root == nullptr)
            return;
        ++visited_;
        // std::cout<<root->bbox << std::endl;
        double d = root->distance(point);
        if(d < r)
        {
            knn_nodes.push(*root);
        }



        //double top_dist = root->distance(knn_nodes_.top().point_);
        if( root->left_ != nullptr)
            if(compare_BB_pt_dist( root->left_,point,  r) || pt_is_in_bbox(root->left_, point))
            {
                range_search(root->left_, point, index, r, knn_nodes);
            }
        if( root->right_ != nullptr)
            if(compare_BB_pt_dist( root->right_, point,  r) || pt_is_in_bbox(root->right_, point))
            {
                range_search(root->right_, point, index, r, knn_nodes);
            }


    }

public:
    /**
     * Finds the nearest point in the tree to the given point.
     * It is not valid to call this function if the tree is empty.
     *
     * @param pt a point
     * @return the k nearest point in the tree to the given point
     */

    const std::vector<point_type> k_nearest(const point_type& pt, size_t k)
    {
        if (root_ == nullptr)
            throw std::logic_error("tree is empty");
        best_ = nullptr;
        visited_ = 0;
        best_dist_ = FLT_MAX;
        size_t index = 0;
        auto knn_nodes = std::priority_queue<node, std::vector<node>, compare_node>();
        KNnearest(root_, pt,index,k, knn_nodes);

        std::vector<point_type> nearest_nodes;
        while(!knn_nodes.empty()){
            nearest_nodes.push_back(knn_nodes.top().point_);
            knn_nodes.pop();
        }
        return nearest_nodes;
    }

    const std::vector<point_type> k_nearest_per_octant(const point_type& pt, size_t k)
    {
        if (root_ == nullptr)
            throw std::logic_error("tree is empty");
        best_ = nullptr;
        visited_ = 0;
        best_dist_ = MAXFLOAT;
        size_t index = 0;


        auto knn_nodes = std::priority_queue<node, std::vector<node>, compare_node>();
        KNnearest_by_octant(root_, pt,index,k, knn_nodes);

        std::vector<point_type> nearest_nodes;
        while(!knn_nodes.empty()){
            nearest_nodes.push_back(knn_nodes.top().point_);
            knn_nodes.pop();
        }
        return nearest_nodes;
    }

    /**
     * return all points ordered from nearest to farthest
     *
     * @brief nearest_list
     * @param pt
     * @return
     */

    const std::vector<point_type> nearest_list(const point_type& pt)
    {
        if (root_ == nullptr)
            throw std::logic_error("tree is empty");
        best_ = nullptr;
        visited_ = 0;
        best_dist_ = FLT_MAX;
        size_t index = 0;
        auto knn_nodes = std::priority_queue<node, std::vector<node>, compare_node>();
        KNnearest(root_, pt,index,nodes_.size(), knn_nodes);

        std::vector<point_type> nearest_nodes;
        while(!knn_nodes.empty()){
            nearest_nodes.push_back(knn_nodes.top().point_);
            knn_nodes.pop();
        }
        return nearest_nodes;
    }


    /**
     * Finds the points in the tree within a range r from the given point.
     * It is not valid to call this function if the tree is empty.
     *
     * @param pt a point
     * @param r squared distance
     * @return the points in the tree within a range r from the given point
     */

    const std::vector<point_type> range_search(const point_type& pt, double r)
    {
        if (root_ == nullptr)
            throw std::logic_error("tree is empty");

        best_ = nullptr;
        visited_ = 0;
        best_dist_ = FLT_MAX;
        size_t index = 0;

        auto knn_nodes = std::priority_queue<node, std::vector<node>, compare_node>();
        range_search(root_, pt,index,r, knn_nodes);

        std::vector<point_type> nearest_nodes;
        while(!knn_nodes.empty()){
            nearest_nodes.push_back(knn_nodes.top().point_);
            knn_nodes.pop();
        }
        return nearest_nodes;
    }


    void insert_point(const point_type& pt){
        root_ = insert_point(root_,pt,0);

    }
};

// Define thread_local static member
// removed thread_local knn_nodes_ static member -- knn queue is now a
// local variable passed to recursive functions (more thread-safe).

#endif // KDTREE_H
