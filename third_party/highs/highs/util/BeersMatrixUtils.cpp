/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file util/BeersMatrixUtils.cpp
 * @brief Class-independent utilities for HiGHS
 */

#include "util/BeersMatrixUtils.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

#include "util/BeersHash.h"

BeersStatus assessMatrix(const BeersLogOptions& log_options,
                         const std::string& matrix_name, const BeersInt vec_dim,
                         const BeersInt num_vec, vector<BeersInt>& matrix_start,
                         vector<BeersInt>& matrix_index,
                         vector<double>& matrix_value,
                         const double small_matrix_value,
                         const double large_matrix_value,
                         const bool sum_duplicates) {
  vector<BeersInt> matrix_p_end;
  const bool partitioned = false;
  return assessMatrix(log_options, matrix_name, vec_dim, num_vec, partitioned,
                      matrix_start, matrix_p_end, matrix_index, matrix_value,
                      small_matrix_value, large_matrix_value, sum_duplicates);
}

BeersStatus assessMatrix(const BeersLogOptions& log_options,
                         const std::string& matrix_name, const BeersInt vec_dim,
                         const BeersInt num_vec, vector<BeersInt>& matrix_start,
                         vector<BeersInt>& matrix_p_end,
                         vector<BeersInt>& matrix_index,
                         vector<double>& matrix_value,
                         const double small_matrix_value,
                         const double large_matrix_value,
                         const bool sum_duplicates) {
  const bool partitioned = false;
  return assessMatrix(log_options, matrix_name, vec_dim, num_vec, partitioned,
                      matrix_start, matrix_p_end, matrix_index, matrix_value,
                      small_matrix_value, large_matrix_value, sum_duplicates);
}

BeersStatus assessMatrix(
    const BeersLogOptions& log_options, const std::string& matrix_name,
    const BeersInt vec_dim, const BeersInt num_vec, const bool partitioned,
    vector<BeersInt>& matrix_start, vector<BeersInt>& matrix_p_end,
    vector<BeersInt>& matrix_index, vector<double>& matrix_value,
    const double small_matrix_value, const double large_matrix_value,
    const bool sum_duplicates) {
  if (assessMatrixDimensions(log_options, num_vec, partitioned, matrix_start,
                             matrix_p_end, matrix_index,
                             matrix_value) == BeersStatus::kError) {
    return BeersStatus::kError;
  }

  bool error_found = false;
  bool warning_found = false;

  const BeersInt num_nz = matrix_start[num_vec];
  // Assess the starts
  //
  // Check whether the first start is zero
  if (matrix_start[0]) {
    beersLogUser(log_options, BeersLogType::kError,
                 "%s matrix start vector begins with %" BEERSINT_FORMAT
                 " rather than 0\n",
                 matrix_name.c_str(), matrix_start[0]);
    return BeersStatus::kError;
  }
  // Set up previous_start for a fictitious previous empty packed vector
  BeersInt previous_start = matrix_start[0];
  // Set up this_start to be the first start in case num_vec = 0
  BeersInt this_start = matrix_start[0];
  BeersInt this_p_end = 0;
  if (partitioned) this_p_end = matrix_p_end[0];
  for (BeersInt ix = 0; ix < num_vec; ix++) {
    this_start = matrix_start[ix];
    bool this_start_too_small = this_start < previous_start;
    if (this_start_too_small) {
      beersLogUser(log_options, BeersLogType::kError,
                   "%s matrix packed vector %" BEERSINT_FORMAT
                   " has illegal start of %" BEERSINT_FORMAT
                   " < %" BEERSINT_FORMAT
                   " = "
                   "previous start\n",
                   matrix_name.c_str(), ix, this_start, previous_start);
      return BeersStatus::kError;
    }
    if (partitioned) {
      this_p_end = matrix_p_end[ix];
      bool this_p_end_too_small = this_p_end < this_start;
      if (this_p_end_too_small) {
        beersLogUser(log_options, BeersLogType::kError,
                     "%s matrix packed vector %" BEERSINT_FORMAT
                     " has illegal partition end of %" BEERSINT_FORMAT
                     " < %" BEERSINT_FORMAT
                     " = "
                     " start\n",
                     matrix_name.c_str(), ix, this_p_end, this_start);
        return BeersStatus::kError;
      }
    }
    previous_start = this_start;
  }
  bool this_start_too_big = this_start > num_nz;
  if (this_start_too_big) {
    beersLogUser(log_options, BeersLogType::kError,
                 "%s matrix packed vector %" BEERSINT_FORMAT
                 " has illegal start of %" BEERSINT_FORMAT
                 " > %" BEERSINT_FORMAT
                 " = "
                 "number of nonzeros\n",
                 matrix_name.c_str(), num_vec, this_start, num_nz);
    return BeersStatus::kError;
  }
  if (partitioned) {
    bool this_p_end_too_big = this_p_end > num_nz;
    if (this_p_end_too_big) {
      beersLogUser(log_options, BeersLogType::kError,
                   "%s matrix packed vector %" BEERSINT_FORMAT
                   " has illegal partition end of %" BEERSINT_FORMAT
                   " > %" BEERSINT_FORMAT
                   " = "
                   "number of nonzeros\n",
                   matrix_name.c_str(), num_vec, this_p_end, num_nz);
      return BeersStatus::kError;
    }
  }
  // Assess the indices and values
  // Count the number of acceptable indices/values
  BeersInt num_new_nz = 0;
  BeersInt num_small_value = 0;
  double max_small_value = 0;
  double min_small_value = kBeersInf;
  BeersInt num_large_value = 0;
  double max_large_value = 0;
  double min_large_value = kBeersInf;
  BeersInt num_duplicate = 0;
  const BeersInt illegal_el = -1;
  // When duplicates only have to be identified (and not summed) use
  // beers_hash
  const bool use_beers_hash = !sum_duplicates;
  BeersHashTable<BeersInt> beers_hash;
  // Otherwise, use index-key map to identify entry number of
  // duplicates so they can be summed
  std::unordered_map<BeersInt, BeersInt> index_el_map;

  for (BeersInt ix = 0; ix < num_vec; ix++) {
    BeersInt from_el = matrix_start[ix];
    BeersInt to_el = matrix_start[ix + 1];
    // Account for any index-value pairs removed so far
    matrix_start[ix] = num_new_nz;
    BeersInt vec_original_num_nz = to_el - from_el;
    for (BeersInt el = from_el; el < to_el; el++) {
      // Check the index
      BeersInt component = matrix_index[el];
      // Check that the index is non-negative
      bool legal_component = component >= 0;
      if (!legal_component) {
        beersLogUser(log_options, BeersLogType::kError,
                     "%s matrix packed vector %" BEERSINT_FORMAT
                     ", entry %" BEERSINT_FORMAT
                     ", is illegal index %" BEERSINT_FORMAT "\n",
                     matrix_name.c_str(), ix, el, component);
        return BeersStatus::kError;
      }
      // Check that the index does not exceed the vector dimension
      legal_component = component < vec_dim;
      if (!legal_component) {
        beersLogUser(log_options, BeersLogType::kError,
                     "%s matrix packed vector %" BEERSINT_FORMAT
                     ", entry %" BEERSINT_FORMAT
                     ", is illegal index "
                     "%12" BEERSINT_FORMAT " >= %" BEERSINT_FORMAT
                     " = vector dimension\n",
                     matrix_name.c_str(), ix, el, component, vec_dim);
        return BeersStatus::kError;
      }
      // Check whether the index has already occurred.
      BeersInt previous_el = illegal_el;
      bool is_duplicate = false;
      if (use_beers_hash) {
        is_duplicate = beers_hash.find(component) != nullptr;
      } else {
        auto found_component = index_el_map.find(component);
        is_duplicate = found_component != index_el_map.end();
        if (is_duplicate) previous_el = found_component->second;
      }
      if (is_duplicate) {
        if (sum_duplicates) {
          num_duplicate++;
          // Sum the duplicate entry, making sure that it's been
          // assigned
          assert(previous_el != illegal_el);
          matrix_value[previous_el] += matrix_value[el];
          continue;
        }
        beersLogUser(log_options, BeersLogType::kError,
                     "%s matrix packed vector %" BEERSINT_FORMAT
                     ", entry %" BEERSINT_FORMAT
                     ", is duplicate index %" BEERSINT_FORMAT "\n",
                     matrix_name.c_str(), ix, el, component);
        return BeersStatus::kError;
      }
      // Not a duplicate
      // Shift the index and value of the OK entry to the new
      // position in the index and value vectors, and increment
      // the new number of nonzeros
      matrix_index[num_new_nz] = matrix_index[el];
      matrix_value[num_new_nz] = matrix_value[el];
      if (use_beers_hash) {
        // Record that the index has occurred
        beers_hash.insert(component);
      } else {
        // Record where the index has occurred
        index_el_map.insert({component, num_new_nz});
      }
      num_new_nz++;
    }
    from_el = matrix_start[ix];
    to_el = num_new_nz;
    // Reset num_new_nz
    num_new_nz = matrix_start[ix];
    for (BeersInt el = from_el; el < to_el; el++) {
      BeersInt component = matrix_index[el];
      // Check the value
      double abs_value = fabs(matrix_value[el]);
      // Check that the value is not too large
      bool large_value = abs_value >= large_matrix_value;
      if (large_value) {
        if (max_large_value < abs_value) max_large_value = abs_value;
        if (min_large_value > abs_value) min_large_value = abs_value;
        num_large_value++;
      }
      bool ok_value = abs_value > small_matrix_value;
      if (!ok_value) {
        if (max_small_value < abs_value) max_small_value = abs_value;
        if (min_small_value > abs_value) min_small_value = abs_value;
        num_small_value++;
      }
      if (ok_value) {
        // Shift the index and value of the OK entry to the new
        // position in the index and value vectors, and increment
        // the new number of nonzeros
        matrix_index[num_new_nz] = matrix_index[el];
        matrix_value[num_new_nz] = matrix_value[el];
        num_new_nz++;
      }
    }  // Loop from_el; to_el
    if (use_beers_hash) {
      beers_hash.clear();
    } else {
      index_el_map.clear();
    }
  }  // Loop 0; num_vec
  if (num_duplicate) {
    beersLogUser(log_options, BeersLogType::kInfo,
                 "%s matrix packed vector contains %" BEERSINT_FORMAT
                 " duplicate entr%s: summed\n",
                 matrix_name.c_str(), num_duplicate,
                 num_duplicate == 1 ? "y" : "ies");
  }
  if (num_large_value) {
    beersLogUser(log_options, BeersLogType::kError,
                 "%s matrix packed vector contains %" BEERSINT_FORMAT
                 " |value| in [%g, %g] greater than %g\n",
                 matrix_name.c_str(), num_large_value, min_large_value,
                 max_large_value, large_matrix_value);
    error_found = true;
  }
  if (num_small_value) {
    if (partitioned) {
      // Shouldn't happen with a partitioned row-wise matrix since its
      // values should be OK and the code above doesn't handle p_end
      beersLogUser(
          log_options, BeersLogType::kError,
          "%s matrix packed partitioned vector contains %" BEERSINT_FORMAT
          " |value| in [%g, %g] less than or equal to %g: ignored\n",
          matrix_name.c_str(), num_small_value, min_small_value,
          max_small_value, small_matrix_value);
      error_found = true;
      assert(num_small_value == 0);
    }
    // If explicit zeros are ignored, then no model information is
    // lost, so only report and return a warning if small nonzeros are
    // ignored
    if (max_small_value > 0) {
      beersLogUser(log_options, BeersLogType::kWarning,
                   "%s matrix packed vector contains %" BEERSINT_FORMAT
                   " |value| in [%g, %g] "
                   "less than or equal to %g: ignored\n",
                   matrix_name.c_str(), num_small_value, min_small_value,
                   max_small_value, small_matrix_value);
      warning_found = true;
    }
  }
  matrix_start[num_vec] = num_new_nz;
  BeersStatus return_status = BeersStatus::kOk;
  if (error_found)
    return_status = BeersStatus::kError;
  else if (warning_found)
    return_status = BeersStatus::kWarning;
  return return_status;
}

BeersStatus assessMatrixDimensions(const BeersLogOptions& log_options,
                                   const BeersInt num_vec,
                                   const bool partitioned,
                                   const vector<BeersInt>& matrix_start,
                                   const vector<BeersInt>& matrix_p_end,
                                   const vector<BeersInt>& matrix_index,
                                   const vector<double>& matrix_value) {
  bool ok = true;
  // Assess main dimensions
  const bool legal_num_vec = num_vec >= 0;
  if (!legal_num_vec)
    beersLogUser(
        log_options, BeersLogType::kError,
        "Matrix dimension validation fails on number of vectors = %d < 0\n",
        (int)num_vec);
  ok = legal_num_vec && ok;
  const bool legal_matrix_start_size =
      (BeersInt)matrix_start.size() >= num_vec + 1;
  if (!legal_matrix_start_size) {
    beersLogUser(log_options, BeersLogType::kError,
                 "Matrix dimension validation fails on start size = %d < %d = "
                 "num vectors + 1\n",
                 (int)matrix_start.size(), (int)(num_vec + 1));
  }
  ok = legal_matrix_start_size && ok;
  if (partitioned) {
    const bool legal_matrix_p_end_size =
        (BeersInt)matrix_p_end.size() >= num_vec + 1;
    if (!legal_matrix_p_end_size)
      beersLogUser(log_options, BeersLogType::kError,
                   "Matrix dimension validation fails on p_end size = %d < %d "
                   "= num vectors + 1\n",
                   (int)matrix_p_end.size(), (int)(num_vec + 1));
    ok = (BeersInt)matrix_p_end.size() >= num_vec + 1 && ok;
  }
  // Possibly check the sizes of the index and value vectors. Can only
  // do this with the number of nonzeros, and this is only known if
  // the start vector has a legal size. Setting num_nz = 0 otherwise
  // means that all tests pass, as they just check that the sizes of
  // the index and value vectors are non-negative.
  const BeersInt num_nz = legal_matrix_start_size ? matrix_start[num_vec] : 0;
  if (num_nz >= 0) {
    const bool legal_matrix_index_size =
        (BeersInt)matrix_index.size() >= num_nz;
    if (!legal_matrix_index_size)
      beersLogUser(log_options, BeersLogType::kError,
                   "Matrix dimension validation fails on index size = %d < %d "
                   "= number of nonzeros\n",
                   (int)matrix_index.size(), (int)num_nz);
    ok = legal_matrix_index_size && ok;
    const bool legal_matrix_value_size =
        (BeersInt)matrix_value.size() >= num_nz;
    if (!legal_matrix_value_size)
      beersLogUser(log_options, BeersLogType::kError,
                   "Matrix dimension validation fails on value size = %d < %d "
                   "= number of nonzeros\n",
                   (int)matrix_value.size(), (int)num_nz);
    ok = legal_matrix_value_size && ok;
  } else {
    beersLogUser(
        log_options, BeersLogType::kError,
        "Matrix dimension validation fails on number of nonzeros = %d < 0\n",
        (int)num_nz);
    ok = false;
  }
  if (ok) return BeersStatus::kOk;
  return BeersStatus::kError;
}
