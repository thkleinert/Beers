/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file util/BeersUtils.cpp
 * @brief Class-independent utilities for HiGHS
 */

#include "util/BeersUtils.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "util/BeersSort.h"

BeersInt create(BeersIndexCollection& index_collection, const BeersInt from_col,
                const BeersInt to_col, const BeersInt dimension) {
  if (from_col < 0) return kIndexCollectionCreateIllegalInterval;
  if (to_col >= dimension) return kIndexCollectionCreateIllegalInterval;
  index_collection.dimension_ = dimension;
  index_collection.is_interval_ = true;
  index_collection.from_ = from_col;
  index_collection.to_ = to_col;
  return kIndexCollectionCreateOk;
}

BeersInt create(BeersIndexCollection& index_collection,
                const BeersInt num_set_entries, const BeersInt* set,
                const BeersInt dimension) {
  // Create an index collection for the given set - so long as it is strictly
  // ordered
  if (num_set_entries < 0) return kIndexCollectionCreateIllegalSetSize;
  if (dimension < 0) return kIndexCollectionCreateIllegalSetDimension;
  index_collection.dimension_ = dimension;
  index_collection.is_set_ = true;
  index_collection.set_ = {set, set + num_set_entries};
  index_collection.set_num_entries_ = num_set_entries;
  if (!increasingSetOk(index_collection.set_, 1, 0, true))
    return kIndexCollectionCreateIllegalSetOrder;
  for (BeersInt ix = 0; ix < num_set_entries; ix++)
    if (set[ix] < 0 || set[ix] >= dimension) return -(ix + 1);
  return kIndexCollectionCreateOk;
}

BeersInt create(BeersIndexCollection& index_collection, const BeersInt* mask,
                const BeersInt dimension) {
  // Create an index collection for the given mask
  if (dimension < 0) return kIndexCollectionCreateIllegalMaskSize;
  index_collection.dimension_ = dimension;
  index_collection.is_mask_ = true;
  index_collection.mask_ = {mask, mask + dimension};
  return kIndexCollectionCreateOk;
}

void beersSparseTranspose(BeersInt numRow, BeersInt numCol,
                          const std::vector<BeersInt>& Astart,
                          const std::vector<BeersInt>& Aindex,
                          const std::vector<double>& Avalue,
                          std::vector<BeersInt>& ARstart,
                          std::vector<BeersInt>& ARindex,
                          std::vector<double>& ARvalue) {
  // Make a AR copy
  std::vector<BeersInt> iwork(numRow, 0);
  ARstart.resize(numRow + 1, 0);
  BeersInt AcountX = Astart[numCol];
  ARindex.resize(AcountX);
  ARvalue.resize(AcountX);
  for (BeersInt k = 0; k < AcountX; k++) {
    assert(Aindex[k] < numRow);
    iwork[Aindex[k]]++;
  }
  for (BeersInt i = 1; i <= numRow; i++)
    ARstart[i] = ARstart[i - 1] + iwork[i - 1];
  for (BeersInt i = 0; i < numRow; i++) iwork[i] = ARstart[i];
  for (BeersInt iCol = 0; iCol < numCol; iCol++) {
    for (BeersInt k = Astart[iCol]; k < Astart[iCol + 1]; k++) {
      BeersInt iRow = Aindex[k];
      BeersInt iPut = iwork[iRow]++;
      ARindex[iPut] = iCol;
      ARvalue[iPut] = Avalue[k];
    }
  }
}

bool ok(const BeersIndexCollection& index_collection) {
  // Check parameter for each technique of defining an index collection
  if (index_collection.is_interval_) {
    // Changing by interval: check the parameters and that check set and mask
    // are false
    if (index_collection.is_set_) {
      printf("Index collection is both interval and set\n");
      return false;
    }
    if (index_collection.is_mask_) {
      printf("Index collection is both interval and mask\n");
      return false;
    }
    if (index_collection.from_ < 0) {
      printf("Index interval lower limit is %" BEERSINT_FORMAT " < 0\n",
             index_collection.from_);
      return false;
    }
    if (index_collection.to_ > index_collection.dimension_ - 1) {
      printf("Index interval upper limit is %" BEERSINT_FORMAT
             " > %" BEERSINT_FORMAT "\n",
             index_collection.to_, index_collection.dimension_ - 1);
      return false;
    }
  } else if (index_collection.is_set_) {
    // Changing by set: check the parameters and check that interval and mask
    // are false
    if (index_collection.is_interval_) {
      printf("Index collection is both set and interval\n");
      return false;
    }
    if (index_collection.is_mask_) {
      printf("Index collection is both set and mask\n");
      return false;
    }
    if (index_collection.set_.empty()) {
      printf("Index set is NULL\n");
      return false;
    }
    // Check that the values in the vector of integers are ascending
    const vector<BeersInt>& set = index_collection.set_;
    const BeersInt num_entries = index_collection.set_num_entries_;
    const BeersInt entry_upper = index_collection.dimension_ - 1;
    BeersInt prev_set_entry = -1;
    for (BeersInt k = 0; k < num_entries; k++) {
      if (set[k] < 0 || set[k] > entry_upper) {
        printf("Index set entry set[%" BEERSINT_FORMAT "] = %" BEERSINT_FORMAT
               " is out of bounds [0, %" BEERSINT_FORMAT "]\n",
               k, set[k], entry_upper);
        return false;
      }
      if (set[k] <= prev_set_entry) {
        printf("Index set entry set[%" BEERSINT_FORMAT "] = %" BEERSINT_FORMAT
               " is not greater than "
               "previous entry %" BEERSINT_FORMAT "\n",
               k, set[k], prev_set_entry);
        return false;
      }
      prev_set_entry = set[k];
    }
    // This was the old check done independently, and should be
    // equivalent.
    assert(increasingSetOk(set, 0, entry_upper, true));
  } else if (index_collection.is_mask_) {
    // Changing by mask: check the parameters and check that set and interval
    // are false
    if (index_collection.mask_.empty()) {
      printf("Index mask is NULL\n");
      return false;
    }
    if (index_collection.is_interval_) {
      printf("Index collection is both mask and interval\n");
      return false;
    }
    if (index_collection.is_set_) {
      printf("Index collection is both mask and set\n");
      return false;
    }
  } else {
    // No method defined
    printf("Undefined index collection\n");
    return false;
  }
  return true;
}

void limits(const BeersIndexCollection& index_collection, BeersInt& from_k,
            BeersInt& to_k) {
  if (index_collection.is_interval_) {
    from_k = index_collection.from_;
    to_k = index_collection.to_;
  } else if (index_collection.is_set_) {
    from_k = 0;
    to_k = index_collection.set_num_entries_ - 1;
  } else if (index_collection.is_mask_) {
    from_k = 0;
    to_k = index_collection.dimension_ - 1;
  } else {
    assert(1 == 0);
  }
}

void updateOutInIndex(const BeersIndexCollection& index_collection,
                      BeersInt& out_from_ix, BeersInt& out_to_ix,
                      BeersInt& in_from_ix, BeersInt& in_to_ix,
                      BeersInt& current_set_entry) {
  if (index_collection.is_interval_) {
    out_from_ix = index_collection.from_;
    out_to_ix = index_collection.to_;
    in_from_ix = index_collection.to_ + 1;
    in_to_ix = index_collection.dimension_ - 1;
  } else if (index_collection.is_set_) {
    out_from_ix = index_collection.set_[current_set_entry];
    out_to_ix = out_from_ix;
    current_set_entry++;
    BeersInt current_set_entry0 = current_set_entry;
    for (BeersInt set_entry = current_set_entry0;
         set_entry < index_collection.set_num_entries_; set_entry++) {
      BeersInt ix = index_collection.set_[set_entry];
      if (ix > out_to_ix + 1) break;
      out_to_ix = index_collection.set_[current_set_entry];
      current_set_entry++;
    }
    in_from_ix = out_to_ix + 1;
    if (current_set_entry < index_collection.set_num_entries_) {
      in_to_ix = index_collection.set_[current_set_entry] - 1;
    } else {
      // Account for getting to the end of the set
      in_to_ix = index_collection.dimension_ - 1;
    }
  } else {
    out_from_ix = in_to_ix + 1;
    out_to_ix = index_collection.dimension_ - 1;
    for (BeersInt ix = in_to_ix + 1; ix < index_collection.dimension_; ix++) {
      if (!index_collection.mask_[ix]) {
        out_to_ix = ix - 1;
        break;
      }
    }
    in_from_ix = out_to_ix + 1;
    in_to_ix = index_collection.dimension_ - 1;
    for (BeersInt ix = out_to_ix + 1; ix < index_collection.dimension_; ix++) {
      if (index_collection.mask_[ix]) {
        in_to_ix = ix - 1;
        break;
      }
    }
  }
}

BeersInt dataSize(const BeersIndexCollection& index_collection) {
  if (index_collection.is_set_) {
    return index_collection.set_num_entries_;
  } else {
    if (index_collection.is_interval_) {
      return index_collection.to_ - index_collection.from_ + 1;
    } else {
      return index_collection.dimension_;
    }
  }
}

bool beersVarTypeUserDataNotNull(const BeersLogOptions& log_options,
                                 const BeersVarType* user_data,
                                 const std::string& name) {
  bool null_data = false;
  if (user_data == NULL) {
    beersLogUser(log_options, BeersLogType::kError,
                 "User-supplied %s are NULL\n", name.c_str());
    null_data = true;
  }
  assert(!null_data);
  return null_data;
}

bool intUserDataNotNull(const BeersLogOptions& log_options,
                        const BeersInt* user_data, const std::string& name) {
  bool null_data = false;
  if (user_data == NULL) {
    beersLogUser(log_options, BeersLogType::kError,
                 "User-supplied %s are NULL\n", name.c_str());
    null_data = true;
  }
  assert(!null_data);
  return null_data;
}

bool doubleUserDataNotNull(const BeersLogOptions& log_options,
                           const double* user_data, const std::string& name) {
  bool null_data = false;
  if (user_data == NULL) {
    beersLogUser(log_options, BeersLogType::kError,
                 "User-supplied %s are NULL\n", name.c_str());
    null_data = true;
  }
  assert(!null_data);
  return null_data;
}

bool beers_isInfinity(double val) {
  if (val >= kBeersInf) return true;
  return false;
}

double beersRelativeDifference(const double v0, const double v1) {
  return fabs(v0 - v1) / std::max(v0, std::max(v1, 1.0));
}

void analyseVectorValues(const BeersLogOptions* log_options,
                         const std::string& message, BeersInt vecDim,
                         const std::vector<double>& vec, bool analyseValueList,
                         const std::string& model_name) {
  assert(vecDim == int(vec.size()));
  if (vecDim == 0) return;
  double log10 = log(10.0);
  const BeersInt nVK = 20;
  BeersInt nNz = 0;
  BeersInt nPosInfV = 0;
  BeersInt nNegInfV = 0;
  std::vector<BeersInt> posVK;
  std::vector<BeersInt> negVK;
  posVK.resize(nVK + 1, 0);
  negVK.resize(nVK + 1, 0);

  const BeersInt VLsMxZ = 10;
  std::vector<BeersInt> VLsK;
  std::vector<double> VLsV;
  VLsK.resize(VLsMxZ, 0);
  VLsV.resize(VLsMxZ, 0);
  // Ensure that 1.0 and -1.0 are counted
  const BeersInt PlusOneIx = 0;
  const BeersInt MinusOneIx = 1;
  bool excessVLsV = false;
  BeersInt VLsZ = 2;
  VLsV[PlusOneIx] = 1.0;
  VLsV[MinusOneIx] = -1.0;
  double min_abs_value = kBeersInf;
  double max_abs_value = 0;
  for (BeersInt ix = 0; ix < vecDim; ix++) {
    double v = vec[ix];
    double absV = std::fabs(v);
    if (absV) {
      min_abs_value = std::min(absV, min_abs_value);
      max_abs_value = std::max(absV, max_abs_value);
    }
    BeersInt log10V;
    if (absV > 0) {
      // Nonzero value
      nNz++;
      if (beers_isInfinity(-v)) {
        //-Inf value
        nNegInfV++;
      } else if (beers_isInfinity(v)) {
        //+Inf value
        nPosInfV++;
      } else {
        // Finite nonzero value
        if (absV == 1) {
          log10V = 0;
        } else if (absV == 10) {
          log10V = 1;
        } else if (absV == 100) {
          log10V = 2;
        } else if (absV == 1000) {
          log10V = 3;
        } else {
          log10V = log(absV) / log10;
        }
        if (log10V >= 0) {
          BeersInt k = std::min(log10V, nVK);
          posVK[k]++;
        } else {
          BeersInt k = std::min(-log10V, nVK);
          negVK[k]++;
        }
      }
    }
    if (analyseValueList) {
      if (v == 1.0) {
        VLsK[PlusOneIx]++;
      } else if (v == -1.0) {
        VLsK[MinusOneIx]++;
      } else {
        BeersInt fdIx = -1;
        for (BeersInt ix = 2; ix < VLsZ; ix++) {
          if (v == VLsV[ix]) {
            fdIx = ix;
            break;
          }
        }
        if (fdIx == -1) {
          // New value
          if (VLsZ < VLsMxZ) {
            fdIx = VLsZ;
            VLsV[fdIx] = v;
            VLsK[fdIx]++;
            VLsZ++;
          } else {
            excessVLsV = true;
          }
        } else {
          // Existing value
          VLsK[fdIx]++;
        }
      }
    }
  }  // for (BeersInt ix = 0; ix < vecDim; ix++)
  // If there are no nonzeros, min_abs_value retains its starting
  // value of inf
  if (!nNz) min_abs_value = 0;
  beersReportDevInfo(
      log_options,
      beersFormatToString(
          "%s of dimension %" BEERSINT_FORMAT " with %" BEERSINT_FORMAT
          " nonzeros (%3d%%) in [%11.4g, %11.4g]\n",
          message.c_str(), vecDim, nNz, int(1e2 * double(nNz) / double(vecDim)),
          min_abs_value, max_abs_value));
  if (nNegInfV > 0)
    beersReportDevInfo(
        log_options, beersFormatToString(
                         "%12" BEERSINT_FORMAT " values are -Inf\n", nNegInfV));
  if (nPosInfV > 0)
    beersReportDevInfo(
        log_options, beersFormatToString(
                         "%12" BEERSINT_FORMAT " values are +Inf\n", nPosInfV));
  BeersInt k = nVK;
  BeersInt vK = posVK[k];
  if (vK > 0)
    beersReportDevInfo(log_options, beersFormatToString(
                                        "%12" BEERSINT_FORMAT
                                        " values satisfy 10^(%3" BEERSINT_FORMAT
                                        ") <= v < Inf\n",
                                        vK, k));
  for (BeersInt k = nVK - 1; k >= 0; k--) {
    BeersInt vK = posVK[k];
    if (vK > 0)
      beersReportDevInfo(
          log_options,
          beersFormatToString("%12" BEERSINT_FORMAT
                              " values satisfy 10^(%3" BEERSINT_FORMAT
                              ") <= v < 10^(%3" BEERSINT_FORMAT ")\n",
                              vK, k - 1, k));
  }
  for (BeersInt k = 1; k <= nVK; k++) {
    BeersInt vK = negVK[k];
    if (vK > 0)
      beersReportDevInfo(
          log_options,
          beersFormatToString("%12" BEERSINT_FORMAT
                              " values satisfy 10^(%3" BEERSINT_FORMAT
                              ") <= v < 10^(%3" BEERSINT_FORMAT ")\n",
                              vK, -k - 1, -k));
  }
  vK = vecDim - nNz;
  if (vK > 0)
    beersReportDevInfo(
        log_options,
        beersFormatToString("%12" BEERSINT_FORMAT " values are zero\n", vK));
  if (analyseValueList) {
    beersReportDevInfo(log_options,
                       beersFormatToString("           Value distribution:"));
    if (excessVLsV)
      beersReportDevInfo(
          log_options,
          beersFormatToString(
              " More than %" BEERSINT_FORMAT " different values", VLsZ));
    beersReportDevInfo(
        log_options, beersFormatToString("\n            Value        Count\n"));
    for (BeersInt ix = 0; ix < VLsZ; ix++) {
      if (!VLsK[ix]) continue;
      BeersInt pct = ((100.0 * VLsK[ix]) / vecDim) + 0.5;
      beersReportDevInfo(log_options,
                         beersFormatToString("     %12g %12" BEERSINT_FORMAT
                                             " (%3" BEERSINT_FORMAT "%%)\n",
                                             VLsV[ix], VLsK[ix], pct));
    }
    beersReportDevInfo(
        log_options,
        beersFormatToString("grep_value_distrib,%s,%" BEERSINT_FORMAT "",
                            model_name.c_str(), VLsZ));
    beersReportDevInfo(log_options, beersFormatToString(","));
    if (excessVLsV) beersReportDevInfo(log_options, beersFormatToString("!"));
    for (BeersInt ix = 0; ix < VLsZ; ix++)
      beersReportDevInfo(log_options, beersFormatToString(",%g", VLsV[ix]));
    beersReportDevInfo(log_options, beersFormatToString("\n"));
  }
}

void analyseVectorValues(const BeersLogOptions* log_options,
                         const std::string& message, BeersInt vecDim,
                         const std::vector<BeersInt>& vec,
                         const std::string& model_name) {
  if (vecDim == 0) return;
  const BeersInt VLsMxZ = 10;
  std::vector<std::pair<BeersInt, BeersInt>> VLs;
  bool excessVLsV = false;
  BeersInt VLsZ = 0;
  BeersInt min_value = kBeersIInf;
  BeersInt max_value = 0;
  BeersInt nNz = 0;

  for (BeersInt ix = 0; ix < vecDim; ix++) {
    BeersInt v = vec[ix];
    min_value = std::min(v, min_value);
    max_value = std::max(v, max_value);
    if (v != 0) nNz++;

    BeersInt fdIx = -1;
    for (BeersInt ix = 0; ix < VLsZ; ix++) {
      if (v == VLs[ix].first) {
        fdIx = ix;
        break;
      }
    }
    if (fdIx == -1) {
      // New value
      if (VLsZ < VLsMxZ) {
        fdIx = VLsZ;
        VLs.push_back(std::make_pair(v, 1));
        VLsZ++;
      } else {
        excessVLsV = true;
      }
    } else {
      // Existing value
      VLs[fdIx].second++;
    }
  }
  assert(VLsZ == int(VLs.size()));
  std::sort(VLs.begin(), VLs.end());
  beersReportDevInfo(
      log_options,
      beersFormatToString(
          "%s of dimension %d with %d nonzeros (%3d%%) in [%d, %d]\n",
          message.c_str(), int(vecDim), int(nNz), int(100 * nNz / vecDim),
          int(min_value), int(max_value)));
  beersReportDevInfo(log_options,
                     beersFormatToString("           Value distribution:"));
  if (excessVLsV)
    beersReportDevInfo(
        log_options,
        beersFormatToString(" More than %" BEERSINT_FORMAT " different values",
                            VLsZ));
  beersReportDevInfo(log_options,
                     beersFormatToString("\n            Value        Count\n"));
  for (BeersInt ix = 0; ix < VLsZ; ix++) {
    if (!VLs[ix].second) continue;
    BeersInt pct = ((100.0 * VLs[ix].second) / vecDim) + 0.5;
    beersReportDevInfo(log_options,
                       beersFormatToString("     %12d %12d (%3d%%)\n",
                                           VLs[ix].first, VLs[ix].second, pct));
  }
  /*
  beersReportDevInfo(log_options,
                     beersFormatToString("grep_value_distrib,%s,%"
  BEERSINT_FORMAT "", model_name.c_str(), VLsZ));
  beersReportDevInfo(log_options, beersFormatToString(","));
  if (excessVLsV) beersReportDevInfo(log_options, beersFormatToString("!"));
  for (BeersInt ix = 0; ix < VLsZ; ix++)
    beersReportDevInfo(log_options, beersFormatToString(",%g", VLs[ix].first));
  beersReportDevInfo(log_options, beersFormatToString("\n"));
  */
}

double nearestPowerOfTwoScale(const double value) {
  int exp_scale;
  // Decompose value into a normalized fraction and an integral power
  // of two.
  //
  // If arg is zero, returns zero and stores zero in *exp. Otherwise
  // (if arg is not zero), if no errors occur, returns the value x in
  // the range (-1;-0.5], [0.5; 1) and stores an integer value in *exp
  // such that x×2(*exp)=arg
  double check_x = std::frexp(value, &exp_scale);
  if (std::fabs(check_x) == 0.5) {
    check_x *= 2;
    exp_scale--;
  }
  const double check_value = check_x * std::pow(2, exp_scale);
  assert(check_value == value);
  exp_scale = -exp_scale;
  // Multiply a floating point value x(=1) by the number 2 raised to
  // the exp power
  double scale = std::ldexp(1, exp_scale);
  return scale;
}

bool termIsZero(const double val, const double lb, const double ub,
                const double epsilon) {
  const double absVal = std::abs(val);
  if (absVal <= std::numeric_limits<double>::min()) return true;
  return absVal <= epsilon &&
         absVal * std::max(std::abs(lb), std::abs(ub)) <= epsilon;
}

void beersAssert(const bool assert_condition, const std::string& message) {
  if (assert_condition) return;
  printf("Failing highsAssert(\"%s\")\n", message.c_str());
#ifdef NDEBUG
  // Standard assert won't trigger abort, so do it explicitly
  printf("assert(%s) failed ...\n", message.c_str());
  fflush(stdout);
  abort();
#else
  // Standard assert
  assert(assert_condition);
#endif
}

bool beersPause(const bool pause_condition, const std::string& message) {
  if (!pause_condition) return pause_condition;
  printf("Satisfying highsPause(\"%s\")\n", message.c_str());
  char str[100];
  printf("Enter any value to continue:");
  fflush(stdout);
  if (fgets(str, 100, stdin) != nullptr) {
    printf("You entered: \"%s\"\n", str);
    fflush(stdout);
  }
  return pause_condition;
}
