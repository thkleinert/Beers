/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file util/HUtils.h
 * @brief Class-independent utilities for HiGHS
 */
#ifndef UTIL_BEERSUTILS_H_
#define UTIL_BEERSUTILS_H_

#include <cassert>
#include <string>
#include <vector>

#include "lp_data/BeersOptions.h"

const BeersInt kIndexCollectionCreateOk = 0;
const BeersInt kIndexCollectionCreateIllegalInterval = 1;
const BeersInt kIndexCollectionCreateIllegalSetSize = 1;
const BeersInt kIndexCollectionCreateIllegalSetDimension = 2;
const BeersInt kIndexCollectionCreateIllegalSetOrder = 3;
const BeersInt kIndexCollectionCreateIllegalMaskSize = 1;

void beersSparseTranspose(BeersInt numRow, BeersInt numCol,
                          const std::vector<BeersInt>& Astart,
                          const std::vector<BeersInt>& Aindex,
                          const std::vector<double>& Avalue,
                          std::vector<BeersInt>& ARstart,
                          std::vector<BeersInt>& ARindex,
                          std::vector<double>& ARvalue);

struct BeersIndexCollection {
  BeersInt dimension_ = -1;
  bool is_interval_ = false;
  BeersInt from_ = -1;
  BeersInt to_ = -2;
  bool is_set_ = false;
  BeersInt set_num_entries_ = -1;
  std::vector<BeersInt> set_;
  bool is_mask_ = false;
  std::vector<BeersInt> mask_;
};

BeersInt create(BeersIndexCollection& index_collection, const BeersInt from_col,
                const BeersInt to_col, const BeersInt dimension);

BeersInt create(BeersIndexCollection& index_collection,
                const BeersInt num_set_entries, const BeersInt* set,
                const BeersInt dimension);

BeersInt create(BeersIndexCollection& index_collection, const BeersInt* mask,
                const BeersInt dimension);

bool ok(const BeersIndexCollection& index_collection);

void limits(const BeersIndexCollection& index_collection, BeersInt& from_k,
            BeersInt& to_k);

void updateOutInIndex(const BeersIndexCollection& index_collection,
                      BeersInt& out_from_ix, BeersInt& out_to_ix,
                      BeersInt& in_from_ix, BeersInt& in_to_ix,
                      BeersInt& current_set_entry);

BeersInt dataSize(const BeersIndexCollection& index_collection);

bool beersVarTypeUserDataNotNull(const BeersLogOptions& log_options,
                                 const BeersVarType* user_data,
                                 const std::string& name);
bool intUserDataNotNull(const BeersLogOptions& log_options,
                        const BeersInt* user_data, const std::string& name);
bool doubleUserDataNotNull(const BeersLogOptions& log_options,
                           const double* user_data, const std::string& name);

/**
 * @brief Logical check of double being +Infinity
 */
bool beers_isInfinity(double val  //!< Value being tested against +Infinity
);
/**
 * @brief Returns the relative difference of two doubles
 */
double beersRelativeDifference(const double v0, const double v1);

/**
 * @brief Analyse the values of a vector, assessing how many are in
 * each power of ten, and possibly analyse the distribution of
 * different values
 *
 * NB If log_options is a null pointer then printf is used
 */
void analyseVectorValues(
    const BeersLogOptions* log_options,
    const std::string& message,      //!< Message to be printed
    BeersInt vecDim,                 //!< Dimension of vector
    const std::vector<double>& vec,  //!< Vector of values
    bool analyseValueList = false,   //!< Possibly analyse the distribution of
                                     //!< different values in the vector
    const std::string& model_name =
        "Unknown"  //!< Model name to report if analysing distribution of
                   //!< different values in the vector
);

void analyseVectorValues(
    const BeersLogOptions* log_options,
    const std::string& message,        //!< Message to be printed
    BeersInt vecDim,                   //!< Dimension of vector
    const std::vector<BeersInt>& vec,  //!< Vector of values
    const std::string& model_name =
        "Unknown"  //!< Model name to report if analysing distribution of
                   //!< different values in the vector
);

double nearestPowerOfTwoScale(const double value);

// returns true if the term val * x with x in [lb, ub] is negligible, i.e. if
// |val| and |val| * max(|lb|, |ub|) do not exceed epsilon
bool termIsZero(const double val, const double lb, const double ub,
                const double epsilon);

// If assert_condition is false then, if NDEBUG is defined message is
// printed and abort() is called, otherwise assert is called
void beersAssert(const bool assert_condition, const std::string& message = "");

// If pause_condition is true, then keyboard input is required. Allows
// breakpoints in VScode where optimization might prevent them.
bool beersPause(const bool pause_condition, const std::string& message = "");

// Utility for computing fractional part
template <typename T>
inline T fractionality(T input, T* intval = nullptr) {
  using std::abs;
  using std::round;
  T val = round(input);
  if (intval != nullptr) *intval = val;
  return abs(input - val);
}

inline std::pair<double, double> infeasibility(const double lower,
                                               const double value,
                                               const double upper,
                                               const double tolerance) {
  using std::fabs;
  using std::min;
  double residual = 0;
  double infeasibility = 0;
  // Determine the infeasibility exceeding the tolerance used in
  // computing the number of infeasibilities in a basic solution -
  // which defines its feasibility
  //
  // @primal_infeasibility calculation
  if (value < lower - tolerance) infeasibility = lower - value;
  if (value > upper + tolerance) infeasibility = value - upper;
  // Determine the residual used in computing the sum of
  // infeasibilities and max infeasibility - which are just for
  // reporting
  if (tolerance > 0) {
    if (value < lower) residual = lower - value;
    if (value > upper) residual = value - upper;
  } else {
    residual = infeasibility;
  }
  // Now, if the bound defining the residual is large, it's possible
  // for the infeasibility to be zero, but the residual to exceed the
  // tolerance due to numerical rounding
  //
  // Case in point is #2653 where row 1 has l = 157345 and the
  // activity gives zero infeasibility, but a residual of
  // 1.00000761449e-06, exceeding the tolerance of 1e-6 by delta =
  // 7.61449e-12.
  //
  // Now delta / l = 4.83937e-17, which is less than machine precision
  // (2.22045e-16), so the reliable residual value should ignore this
  // delta.
  //
  // In general, it might be possible to subtract delta from the
  // residual conditional on (something like)
  //
  // delta < 1e1 * max(1.0, fabs(bound_value)) * kBeersMacheps
  //
  // to give a reasonable value but, in practice, when infeasibility is
  // 0, it would seem fine to set
  //
  // residual = min(residual, tolerance)
  //
  // so that values of maximum infeasibility defined by residual
  // doesn't exceed the tolerance
  //
  if (infeasibility == 0) residual = min(residual, tolerance);
  return std::make_pair(infeasibility, residual);
}
#endif  // UTIL_BEERSUTILS_H_
