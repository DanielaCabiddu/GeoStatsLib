#ifndef POINT___H
#define POINT___H

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <random>
#include <vector>
#include <queue>

typedef unsigned int uint;

/**
 * Class for representing a point. coordinate_type must be a numeric type.
 * @param num_additional_variables is the number of values associated to this point
 */


template<typename coordinate_type, size_t dimensions, size_t num_additional_variables = 0>
class point__ {
public:
    point__() {
    }

    point__(std::array<coordinate_type, dimensions> c) : coords_(c) {}

    point__(std::array<coordinate_type, dimensions> c, std::array<coordinate_type, num_additional_variables> v ) : coords_(c), values_(v) {}

    point__(std::initializer_list<coordinate_type> list) {
        size_t n = std::min(dimensions, list.size());
        std::copy_n(list.begin(), n, coords_.begin());
    }

    point__(std::initializer_list<coordinate_type> list, std::initializer_list<coordinate_type> list_values ) {
        size_t n = std::min(dimensions, list.size());
        std::copy_n(list.begin(), n, coords_.begin());

        n = std::min(num_additional_variables, list_values.size());
        std::copy_n(list_values.begin(), n, values_.begin());
    }

    /**
     * Returns the coordinate in the given dimension.
     *
     * @param index dimension index (zero based)
     * @return coordinate in the given dimension
     */
    coordinate_type get(size_t index) const {
        //todo add check
        return coords_.at(index);
    }

    /**
     * return the variable value associated to a point
     *
     * @param index the index of variable
     *
     */

    double get_value(size_t index) const {
        //todo add check
        return values_.at(index);
    }

    ///
    /// \brief get_dimensions
    /// \return
    ///
    size_t get_dimensions()
    {
        return dimensions;
    }
    /**
     * set the variable value associated to a point
     *
     * @param index the index of variable
     * @param v the value
     *
     */

    void set_value(size_t index, double v) {
        //todo add check
        values_.at(index) = v;
    }


    /**
     * Returns the distance from this point to another
     * point.
     *
     * @param pt another point
     * @return distance squared from this point to the other point
     */
    double distance(const point__& pt) const {
        double dist = 0;
        for (size_t i = 0; i < dimensions; ++i) {
            double d = get(i) - pt.get(i);
            dist += d * d;
        }
        return sqrt(dist);
    }

    /**
         * @brief Overloaded equality operator for comparing two points.
         *
         * This function compares two points for equality. It checks if the values of each dimension
         * and additional variables (if any) are equal.
         *
         * @param a The first point to compare.
         * @param b The second point to compare.
         * @return true if the points are equal, false otherwise.
         */
    friend bool operator==(const point__& a, const point__& b) {
        for (size_t i = 0; i < dimensions; ++i) {
            if (a.get(i) != b.get(i)) return false;
        }
        if constexpr (num_additional_variables > 0) {
            for (size_t i = 0; i < num_additional_variables; ++i) {
                if (a.values_[i] != b.values_[i]) return false;
            }
        }
        return true;
    }
private:
    std::array<coordinate_type, dimensions> coords_;
    std::array<double, num_additional_variables> values_;
};

template<typename coordinate_type, size_t dimensions, size_t num_additional_variables = 0>
std::ostream& operator<<(std::ostream& out, const point__<coordinate_type, dimensions, num_additional_variables>& pt) {
    out << '(';
    for (size_t i = 0; i < dimensions; ++i) {
        if (i > 0)
            out << ", ";
        out << pt.get(i);
    }
    out << ')';
    if( num_additional_variables > 0)
    {
        out << " ; (";
        for (size_t i = 0; i < num_additional_variables; ++i) {
            if (i > 0)
                out << ", ";
            out << pt.get_value(i);
        }
        out << ')';
    }

    return out;
}

template<typename coordinate_type, size_t dimensions, size_t num_additional_variables =0>
class bounding_box
{
    typedef point__<coordinate_type, dimensions, num_additional_variables> point_type;
public:
    std::array<coordinate_type, dimensions> max_x;
    std::array<coordinate_type, dimensions> min_x;


    bounding_box(){
        coordinate_type MAX = std::numeric_limits<coordinate_type>().max();
        coordinate_type MIN = std::numeric_limits<coordinate_type>().min();
        for( uint i = 0; i < dimensions; i++ )
        {
            max_x.at(i) = MIN;
            min_x.at(i) = MAX;
        }
    }


    void update_bbox(const point_type& pt, uint index)
    {
        if(pt.get(index) < min_x.at(index))
            min_x.at(index) = pt.get(index);

        if(pt.get(index) > max_x.at(index))
            max_x.at(index) = pt.get(index);

    }

    void update_bbox(const point_type& pt)
    {
        for(uint i=0; i< dimensions; i++){
            update_bbox(pt, i);
        }
    }

};

template<typename coordinate_type, size_t dimensions>
std::ostream& operator<<(std::ostream& out, const bounding_box<coordinate_type, dimensions>& bbx) {
    out << "( ";
    for (size_t i = 0; i < dimensions; ++i) {
        if (i > 0)
            out << "\n";
        out << " Max: " << bbx.max_x.at(i) << " Min: " << bbx.min_x.at(i);
    }
    out << " )";
    return out;
}


#endif // POINT_H
