/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file util/BeersSort.h
 * @brief Sorting routines for HiGHS
 */
#ifndef UTIL_BEERSSORT_H_
#define UTIL_BEERSSORT_H_

#include <vector>

#include "lp_data/HConst.h"

using std::vector;

void addToDecreasingHeap(BeersInt& n, BeersInt mx_n, vector<double>& heap_v,
                         vector<BeersInt>& heap_ix, double v, BeersInt ix);
void sortDecreasingHeap(const BeersInt n, vector<double>& heap_v,
                        vector<BeersInt>& heap_ix);
/**
 * @brief Sort values[1..n] of an array by increasing value
 */
void maxheapsort(BeersInt* heap_v,  //!< BeersInt values to be sorted
                 BeersInt n         //!< Number of values to be sorted
);
/**
 * @brief Sort values[1..n] of an array by increasing value with corresponding
 * indices
 */
void maxheapsort(
    BeersInt* heap_v,  //!< Values to be sorted
    BeersInt* heap_i,  //!< Indices corresponding to (sorted) values
    BeersInt n         //!< Number of values to be sorted
);
/**
 * @brief Sort values[1..n] of an array by increasing value with corresponding
 * indices
 */
void maxheapsort(
    double* heap_v,    //!< Values to be sorted
    BeersInt* heap_i,  //!< Indices corresponding to (sorted) values
    BeersInt n         //!< Number of values to be sorted
);
/**
 * @brief Build a value heap for sorting values[1..n] of an array by increasing
 * value
 */
void buildMaxheap(BeersInt* heap_v,  //!< BeersInt values to be sorted
                  BeersInt n         //!< Number of values to be sorted
);
/**
 * @brief Build a value-index heap for sorting values[1..n] of an array by
 * increasing value
 */
void buildMaxheap(
    BeersInt* heap_v,  //!< Values to be sorted
    BeersInt* heap_i,  //!< Indices corresponding to (sorted) values
    BeersInt n         //!< Number of values to be sorted
);
/**
 * @brief Build a value-index heap for sorting values[1..n] of an array by
 * increasing value
 */
void buildMaxheap(
    double* heap_v,    //!< Values to be sorted
    BeersInt* heap_i,  //!< Indices corresponding to (sorted) values
    BeersInt n         //!< Number of values to be sorted
);
/**
 * @brief Sort by increasing value a heap built with buildMaxheap
 */
void maxHeapsort(BeersInt* heap_v,  //!< BeersInt values to be sorted
                 BeersInt n         //!< Number of values to be sorted
);
/**
 * @brief Sort by increasing value a heap built with buildMaxheap
 */
void maxHeapsort(
    BeersInt* heap_v,  //!< Values to be sorted
    BeersInt* heap_i,  //!< Indices corresponding to (sorted) values
    BeersInt n         //!< Number of values to be sorted
);
/**
 * @brief Sort by increasing value a heap built with buildMaxheap
 */
void maxHeapsort(
    double* heap_v,    //!< Values to be sorted
    BeersInt* heap_i,  //!< Indices corresponding to (sorted) values
    BeersInt n         //!< Number of values to be sorted
);
/**
 * @brief Heapify function for sorting by increasing value
 */
void maxHeapify(BeersInt* heap_v, BeersInt i, BeersInt n);

/**
 * @brief Heapify function for sorting by increasing value
 */
void maxHeapify(BeersInt* heap_v, BeersInt* heap_i, BeersInt i, BeersInt n);

/**%
 * @brief Heapify function for sorting by increasing value
 */
void maxHeapify(double* heap_v, BeersInt* heap_i, BeersInt i, BeersInt n);

/**
 * @brief Check that a set of integers is in increasing order and in bounds
 */
bool increasingSetOk(const vector<BeersInt>& set,
                     const BeersInt set_entry_lower,
                     const BeersInt set_entry_upper, bool strict);

/**
 * @brief Check that a set of doubles is in increasing order and in bounds
 */
bool increasingSetOk(const vector<double>& set, const double set_entry_lower,
                     const double set_entry_upper, bool strict);

void sortSetData(const BeersInt num_entries, vector<BeersInt>& set,
                 const double* data0, const double* data1, const double* data2,
                 double* sorted_data0, double* sorted_data1,
                 double* sorted_data2);

void sortSetData(const BeersInt num_entries, vector<BeersInt>& set,
                 const BeersVarType* data0, BeersVarType* sorted_data0);

#endif /* UTIL_BEERSSORT_H_ */
