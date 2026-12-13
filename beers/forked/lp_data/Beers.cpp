/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/lp_data/Beers.cpp; modified for Beers.
/**@file lp_data/Beers.cpp
 * @brief
 */
#include "Beers.h"

#include <algorithm>
#include <cassert>
#include <csignal>
#include <functional>
#include <iostream>
#include <memory>
#include <sstream>

#include "io/Filereader.h"
#include "ipm/IpxWrapper.h"
#include "beers/data/env_flag.hpp"
#include "lp_data/BeersCallbackStruct.h"
#include "lp_data/BeersInfoDebug.h"
#include "lp_data/BuiltinSimplex.h"
#include "lp_data/BeersLpSolverObject.h"
#include "lp_data/BeersSolve.h"
#include "mip/BeersMipSolver.h"
#include "model/BeersHessianUtils.h"
#include "parallel/BeersParallel.h"
#include "simplex/HSimplex.h"
#include "simplex/HSimplexDebug.h"
#include "util/BeersSort.h"

#define STRINGFY(s) STRINGFY0(s)
#define STRINGFY0(s) #s
const char* highsVersion() {
  return STRINGFY(HIGHS_VERSION_MAJOR) "." STRINGFY(
      HIGHS_VERSION_MINOR) "." STRINGFY(HIGHS_VERSION_PATCH);
}
BeersInt highsVersionMajor() { return HIGHS_VERSION_MAJOR; }
BeersInt highsVersionMinor() { return HIGHS_VERSION_MINOR; }
BeersInt highsVersionPatch() { return HIGHS_VERSION_PATCH; }
const char* beersGithash() { return BEERS_GITHASH; }

Beers::Beers() : callback_(this) { selectSimplexSolver(); }

void Beers::selectSimplexSolver() {
  const BeersSimplexFactory factory = beersSimplexFactory();
  const SimplexKind want = !beers::core::beers_lp_selected(options_)
                               ? SimplexKind::kBuiltin
                           : factory ? SimplexKind::kEngine
                                     : SimplexKind::kUnregistered;
  if (simplex_ && want == simplex_kind_) return;
  // Never under a running call of the current one (a user callback
  // changing the option): the next solve entry rebuilds
  if (simplex_busy_) return;
  double before[3] = {0, 0, 0};
  if (simplex_) {
    materialiseSimplexAnswer(kBeersSimplexPartAll);
    before[0] = cumulativeSyntheticTick();
    before[1] = cumulativeBuildSyntheticTick();
    before[2] = cumulativeScanWork();
    simplex_->clear();
  }
  switch (want) {
    case SimplexKind::kEngine:
      simplex_.reset(factory());
      break;
    case SimplexKind::kUnregistered:
      simplex_.reset(new BeersSimplexUnregistered(ekk_instance_));
      break;
    default:
      simplex_.reset(new BuiltinSimplex(ekk_instance_));
      break;
  }
  // The work counters continue where the previous solver left them
  simplex_tick_base_[0] = before[0] - simplex_->cumulativeSyntheticTick();
  simplex_tick_base_[1] = before[1] - simplex_->cumulativeBuildSyntheticTick();
  simplex_tick_base_[2] = before[2] - simplex_->cumulativeScanWork();
  simplex_kind_ = want;
  simplexScansStale();
  simplex_->bind(BeersSimplexObject{*this, model_.lp_, options_, model_status_,
                                    solution_, basis_, simplex_pending_,
                                    cumulative_presolve_work_});
  simplex_->setClass(simplex_class_);
}

BeersStatus Beers::setSimplexOwnBasis(const int form, const void* basis,
                                      bool& done) {
  selectSimplexSolver();
  done = form != kBeersSimplexOwnBasisNone && simplex_->ownBasisForm() == form;
  if (!done) return BeersStatus::kOk;
  bool consistent = false;
  const bool taken =
      simplex_->beginOwnBasisOffer(basis, own_basis_scratch_, consistent);
  BeersStatus status = BeersStatus::kOk;
  if (!taken) {
    // The object's install of the converted basis, as setBasis(basis, tag)
    status = setBasis(own_basis_scratch_);
  } else if (!consistent) {
    // (isBasisConsistent failed for the offered statuses)
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "setBasis: invalid basis\n");
    status = BeersStatus::kError;
  } else {
    // An exact basis a retained state took: installed as setBasis installs
    // it, with the statuses left to that state (pending)
    dropSimplexAnswer(kBeersSimplexPartBasis);
    basis_.valid = true;
    basis_.alien = false;
    basis_.was_alien = false;
    basis_.useful = true;
    // (the debug fields are the state's, written by the simplex solver
    // while it holds the basis)
    newBeersBasis();
  }
  // An unconsumed tag (a refused basis) is not carried to a later one
  simplex_->endBasisOffer();
  return status;
}

BeersStatus Beers::clear() {
  resetOptions();
  return clearModel();
}

BeersStatus Beers::clearModel() {
  // The model goes, and the vectors are resized to the new one
  dropSimplexAnswer(kBeersSimplexPartAll);
  simplexScansStale();
  model_.clear();
  saved_objective_and_solution_.clear();
  return clearSolver();
}

BeersStatus Beers::clearSolver() {
  BeersStatus return_status = BeersStatus::kOk;
  // The owner's clear also ends every retained state of the simplex
  // solver (the object's own clears inside a solve keep them), which
  // hands over what it holds before the object clears it all
  simplex_->dropRetainedStates();
  clearDerivedModelProperties();
  invalidateSolverData();
  // clear() may discard what the simplex solver still owes
  materialiseSimplexAnswer(kBeersSimplexPartAll);
  simplex_->clear();
  simplexScansStale();
  return returnFromBeers(return_status);
}

BeersStatus Beers::releaseMemory() {
  BeersStatus return_status = BeersStatus::kOk;
  // 1. Clear all model and solver state (same as clear()).
  clearModel();

  // 2. Clear and shrink vectors that clearModel/clearSolver only
  //    invalidate or leave with residual capacity.  After this block the
  //    instance holds zero allocated heap memory for solver state —
  //    equivalent to a freshly constructed Beers.
  saved_objective_and_solution_.shrink_to_fit();
  solution_.clear();
  solution_.col_value.shrink_to_fit();
  solution_.col_dual.shrink_to_fit();
  solution_.row_value.shrink_to_fit();
  solution_.row_dual.shrink_to_fit();
  basis_.clear();
  basis_.col_status.shrink_to_fit();
  basis_.row_status.shrink_to_fit();

  // 3. Reset timer clocks (accumulated timing data).
  timer_.zeroAllClocks();

  return returnFromBeers(return_status);
}

BeersStatus Beers::setOptionValue(const std::string& option, const bool value) {
  if (setLocalOptionValue(options_.log_options, option, options_.records,
                          value) == OptionStatus::kOk)
    return optionChangeAction();
  return BeersStatus::kError;
}

BeersStatus Beers::setOptionValue(const std::string& option,
                                  const BeersInt value) {
  if (setLocalOptionValue(options_.log_options, option, options_.records,
                          value) == OptionStatus::kOk)
    return optionChangeAction();
  return BeersStatus::kError;
}

BeersStatus Beers::setOptionValue(const std::string& option,
                                  const double value) {
  if (setLocalOptionValue(options_.log_options, option, options_.records,
                          value) == OptionStatus::kOk)
    return optionChangeAction();
  return BeersStatus::kError;
}

BeersStatus Beers::setOptionValue(const std::string& option,
                                  const std::string& value) {
  BeersLogOptions report_log_options = options_.log_options;
  if (setLocalOptionValue(report_log_options, option, options_.log_options,
                          options_.records, value) == OptionStatus::kOk)
    return optionChangeAction();
  return BeersStatus::kError;
}

BeersStatus Beers::setOptionValue(const std::string& option,
                                  const char* value) {
  BeersLogOptions report_log_options = options_.log_options;
  if (setLocalOptionValue(report_log_options, option, options_.log_options,
                          options_.records, value) == OptionStatus::kOk)
    return optionChangeAction();
  return BeersStatus::kError;
}

BeersStatus Beers::passOptions(const BeersOptions& options) {
  if (passLocalOptions(options_.log_options, options, options_) ==
      OptionStatus::kOk)
    return optionChangeAction();
  return BeersStatus::kError;
}

BeersStatus Beers::resetOptions() {
  resetLocalOptions(options_.records);
  return optionChangeAction();
}

// BeersStatus Beers::getOptionType(const char* option, BeersOptionType* type)
// const { return getOptionType(option, type);}

BeersStatus Beers::getOptionName(const BeersInt index,
                                 std::string* name) const {
  if (index < 0 || index >= BeersInt(this->options_.records.size()))
    return BeersStatus::kError;
  *name = this->options_.records[index]->name;
  return BeersStatus::kOk;
}

BeersStatus Beers::getOptionType(const std::string& option,
                                 BeersOptionType* type) const {
  if (getLocalOptionType(options_.log_options, option, options_.records,
                         type) == OptionStatus::kOk)
    return BeersStatus::kOk;
  return BeersStatus::kError;
}

BeersStatus Beers::getBoolOptionValues(const std::string& option,
                                       bool* current_value,
                                       bool* default_value) const {
  if (getLocalOptionValues(options_.log_options, option, options_.records,
                           current_value, default_value) != OptionStatus::kOk)
    return BeersStatus::kError;
  return BeersStatus::kOk;
}

BeersStatus Beers::getIntOptionValues(const std::string& option,
                                      BeersInt* current_value,
                                      BeersInt* min_value, BeersInt* max_value,
                                      BeersInt* default_value) const {
  if (getLocalOptionValues(options_.log_options, option, options_.records,
                           current_value, min_value, max_value,
                           default_value) != OptionStatus::kOk)
    return BeersStatus::kError;
  return BeersStatus::kOk;
}

BeersStatus Beers::getDoubleOptionValues(const std::string& option,
                                         double* current_value,
                                         double* min_value, double* max_value,
                                         double* default_value) const {
  if (getLocalOptionValues(options_.log_options, option, options_.records,
                           current_value, min_value, max_value,
                           default_value) != OptionStatus::kOk)
    return BeersStatus::kError;
  return BeersStatus::kOk;
}

BeersStatus Beers::getStringOptionValues(const std::string& option,
                                         std::string* current_value,
                                         std::string* default_value) const {
  if (getLocalOptionValues(options_.log_options, option, options_.records,
                           current_value, default_value) != OptionStatus::kOk)
    return BeersStatus::kError;
  return BeersStatus::kOk;
}

BeersStatus Beers::getRunDataValue(const std::string& run_data,
                                   BeersInt& value) const {
  RunDataStatus status =
      getLocalRunDataValue(options_.log_options, run_data, run_data_.valid,
                           run_data_.records, value);
  if (status == RunDataStatus::kOk) {
    return BeersStatus::kOk;
  } else if (status == RunDataStatus::kUnavailable) {
    return BeersStatus::kWarning;
  } else {
    return BeersStatus::kError;
  }
}

#ifndef BEERSINT64
BeersStatus Beers::getRunDataValue(const std::string& run_data,
                                   int64_t& value) const {
  RunDataStatus status =
      getLocalRunDataValue(options_.log_options, run_data, run_data_.valid,
                           run_data_.records, value);
  if (status == RunDataStatus::kOk) {
    return BeersStatus::kOk;
  } else if (status == RunDataStatus::kUnavailable) {
    return BeersStatus::kWarning;
  } else {
    return BeersStatus::kError;
  }
}
#endif

BeersStatus Beers::getRunDataType(const std::string& run_data,
                                  BeersRunDataType& type) const {
  if (getLocalRunDataType(options_.log_options, run_data, run_data_.records,
                          type) == RunDataStatus::kOk)
    return BeersStatus::kOk;
  return BeersStatus::kError;
}

BeersStatus Beers::getRunDataValue(const std::string& run_data,
                                   double& value) const {
  RunDataStatus status =
      getLocalRunDataValue(options_.log_options, run_data, run_data_.valid,
                           run_data_.records, value);
  if (status == RunDataStatus::kOk) {
    return BeersStatus::kOk;
  } else if (status == RunDataStatus::kUnavailable) {
    return BeersStatus::kWarning;
  } else {
    return BeersStatus::kError;
  }
}

BeersStatus Beers::getInfoValue(const std::string& info,
                                BeersInt& value) const {
  InfoStatus status = getLocalInfoValue(options_.log_options, info, info_.valid,
                                        info_.records, value);
  if (status == InfoStatus::kOk) {
    return BeersStatus::kOk;
  } else if (status == InfoStatus::kUnavailable) {
    return BeersStatus::kWarning;
  } else {
    return BeersStatus::kError;
  }
}

#ifndef BEERSINT64
BeersStatus Beers::getInfoValue(const std::string& info, int64_t& value) const {
  InfoStatus status = getLocalInfoValue(options_.log_options, info, info_.valid,
                                        info_.records, value);
  if (status == InfoStatus::kOk) {
    return BeersStatus::kOk;
  } else if (status == InfoStatus::kUnavailable) {
    return BeersStatus::kWarning;
  } else {
    return BeersStatus::kError;
  }
}
#endif

BeersStatus Beers::getInfoType(const std::string& info,
                               BeersInfoType& type) const {
  if (getLocalInfoType(options_.log_options, info, info_.records, type) ==
      InfoStatus::kOk)
    return BeersStatus::kOk;
  return BeersStatus::kError;
}

BeersStatus Beers::getInfoValue(const std::string& info, double& value) const {
  InfoStatus status = getLocalInfoValue(options_.log_options, info, info_.valid,
                                        info_.records, value);
  if (status == InfoStatus::kOk) {
    return BeersStatus::kOk;
  } else if (status == InfoStatus::kUnavailable) {
    return BeersStatus::kWarning;
  } else {
    return BeersStatus::kError;
  }
}

/**
 * @brief Get the size of BeersInt
 */
// BeersInt getSizeofBeersInt() {

// Methods below change the incumbent model or solver information
// associated with it. Hence returnFromBeers is called at the end of
// each
BeersStatus Beers::passModel(BeersModel model) {
  // This is the "master" Beers::passModel, in that all the others
  // (and readModel) eventually call it
  this->logHeader();
  BeersStatus return_status = BeersStatus::kOk;
  // Clear the incumbent model and any associated data
  clearModel();
  BeersLp& lp = model_.lp_;
  BeersHessian& hessian = model_.hessian_;
  // Move the model's LP and Hessian to the internal LP and Hessian
  lp = std::move(model.lp_);
  hessian = std::move(model.hessian_);
  lp.origin_name_ = "Original";
  assert(lp.a_matrix_.formatOk());
  if (lp.num_col_ == 0 || lp.num_row_ == 0) {
    // Model constraint matrix has either no columns or no
    // rows. Clearly the matrix is empty, so may have no orientation
    // or starts assigned. HiGHS assumes that such a model will have
    // null starts, so make it column-wise
    beersLogUser(options_.log_options, BeersLogType::kInfo,
                 "Model has either no columns or no rows, so ignoring user "
                 "constraint matrix data and initialising empty matrix\n");
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.start_.assign(lp.num_col_ + 1, 0);
    lp.a_matrix_.index_.clear();
    lp.a_matrix_.value_.clear();
  } else {
    // Matrix has rows and columns, so a_matrix format must be valid
    if (!lp.a_matrix_.formatOk()) return BeersStatus::kError;
  }
  // Dimensions in a_matrix_ may not be set, so take them from lp.
  lp.setMatrixDimensions();
  // Residual scale factors may be present. ToDo Allow user-defined
  // scale factors to be passed
  assert(!lp.is_scaled_);
  assert(!lp.is_moved_);
  lp.resetScale();
  // Check that the LP array dimensions are valid
  if (!lpDimensionsOk("passModel", lp, options_.log_options))
    return BeersStatus::kError;
  // Check that the Hessian format is valid
  if (!hessian.formatOk()) return BeersStatus::kError;
  // Check validity of the LP, normalising its values
  return_status = interpretCallStatus(
      options_.log_options, assessLp(lp, options_), return_status, "assessLp");
  if (return_status == BeersStatus::kError) return return_status;
  // Now legality of matrix is established, ensure that it is
  // column-wise
  lp.ensureColwise();
  // Check validity of any Hessian, normalising its entries
  return_status = interpretCallStatus(options_.log_options,
                                      assessHessian(hessian, options_),
                                      return_status, "assessHessian");
  if (return_status == BeersStatus::kError) return return_status;
  if (hessian.dim_) {
    // Clear any zero Hessian
    if (hessian.numNz() == 0) {
      beersLogUser(options_.log_options, BeersLogType::kInfo,
                   "Hessian has dimension %" BEERSINT_FORMAT
                   " but no nonzeros, so is ignored\n",
                   hessian.dim_);
      hessian.clear();
    }
  }
  // Ensure that any non-zero Hessian of dimension less than the
  // number of columns in the model is completed
  if (hessian.dim_) completeHessian(this->model_.lp_.num_col_, hessian);

  // Clear solver status, solution, basis and info associated with any
  // previous model; clear any HiGHS model object; create a HiGHS
  // model object for this LP
  return_status = interpretCallStatus(options_.log_options, clearSolver(),
                                      return_status, "clearSolver");
  return returnFromBeers(return_status);
}

BeersStatus Beers::passModel(BeersLp lp) {
  BeersModel model;
  model.lp_ = std::move(lp);
  return passModel(std::move(model));
}

BeersStatus Beers::passModel(
    const BeersInt num_col, const BeersInt num_row, const BeersInt a_num_nz,
    const BeersInt q_num_nz, const BeersInt a_format, const BeersInt q_format,
    const BeersInt sense, const double offset, const double* costs,
    const double* col_lower, const double* col_upper, const double* row_lower,
    const double* row_upper, const BeersInt* a_start, const BeersInt* a_index,
    const double* a_value, const BeersInt* q_start, const BeersInt* q_index,
    const double* q_value, const BeersInt* integrality) {
  this->logHeader();
  BeersModel model;
  BeersLp& lp = model.lp_;
  // Check that the formats of the constraint matrix and Hessian are valid
  if (!aFormatOk(a_num_nz, a_format)) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Model has illegal constraint matrix format\n");
    return BeersStatus::kError;
  }
  if (!qFormatOk(q_num_nz, q_format)) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Model has illegal Hessian matrix format\n");
    return BeersStatus::kError;
  }
  const bool a_rowwise =
      a_num_nz > 0 ? a_format == (BeersInt)MatrixFormat::kRowwise : false;
  //  if (num_nz) a_rowwise = a_format == (BeersInt)MatrixFormat::kRowwise;

  lp.num_col_ = num_col;
  lp.num_row_ = num_row;
  if (num_col > 0) {
    assert(costs != NULL);
    assert(col_lower != NULL);
    assert(col_upper != NULL);
    lp.col_cost_.assign(costs, costs + num_col);
    lp.col_lower_.assign(col_lower, col_lower + num_col);
    lp.col_upper_.assign(col_upper, col_upper + num_col);
  }
  if (num_row > 0) {
    assert(row_lower != NULL);
    assert(row_upper != NULL);
    lp.row_lower_.assign(row_lower, row_lower + num_row);
    lp.row_upper_.assign(row_upper, row_upper + num_row);
  }
  if (a_num_nz > 0) {
    assert(num_col > 0);
    assert(num_row > 0);
    assert(a_start != NULL);
    assert(a_index != NULL);
    assert(a_value != NULL);
    if (a_rowwise) {
      lp.a_matrix_.start_.assign(a_start, a_start + num_row);
    } else {
      lp.a_matrix_.start_.assign(a_start, a_start + num_col);
    }
    lp.a_matrix_.index_.assign(a_index, a_index + a_num_nz);
    lp.a_matrix_.value_.assign(a_value, a_value + a_num_nz);
  }
  if (a_rowwise) {
    lp.a_matrix_.start_.resize(num_row + 1);
    lp.a_matrix_.start_[num_row] = a_num_nz;
    lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  } else {
    lp.a_matrix_.start_.resize(num_col + 1);
    lp.a_matrix_.start_[num_col] = a_num_nz;
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
  }
  if (sense == (BeersInt)ObjSense::kMaximize) {
    lp.sense_ = ObjSense::kMaximize;
  } else {
    lp.sense_ = ObjSense::kMinimize;
  }
  lp.offset_ = offset;
  if (num_col > 0 && integrality != NULL) {
    lp.integrality_.resize(num_col);
    for (BeersInt iCol = 0; iCol < num_col; iCol++) {
      BeersInt integrality_status = integrality[iCol];
      const bool legal_integrality_status =
          integrality_status == BeersInt(BeersVarType::kContinuous) ||
          integrality_status == BeersInt(BeersVarType::kInteger) ||
          integrality_status == BeersInt(BeersVarType::kSemiContinuous) ||
          integrality_status == BeersInt(BeersVarType::kSemiInteger) ||
          integrality_status == BeersInt(BeersVarType::kImplicitInteger);
      if (!legal_integrality_status) {
        beersLogUser(options_.log_options, BeersLogType::kError,
                     "Model has illegal integer value of %d (type %s) for "
                     "integrality[%d]\n",
                     int(integrality_status),
                     beersVarTypeToString(integrality_status).c_str(), iCol);
        return BeersStatus::kError;
      }
      lp.integrality_[iCol] = (BeersVarType)integrality_status;
    }
  }
  if (q_num_nz > 0) {
    assert(num_col > 0);
    assert(q_start != NULL);
    assert(q_index != NULL);
    assert(q_value != NULL);
    BeersHessian& hessian = model.hessian_;
    hessian.dim_ = num_col;
    hessian.format_ = static_cast<HessianFormat>(q_format);
    hessian.start_.assign(q_start, q_start + num_col);
    hessian.start_.resize(num_col + 1);
    hessian.start_[num_col] = q_num_nz;
    hessian.index_.assign(q_index, q_index + q_num_nz);
    hessian.value_.assign(q_value, q_value + q_num_nz);
  }
  return passModel(std::move(model));
}

BeersStatus Beers::passModel(const BeersInt num_col, const BeersInt num_row,
                             const BeersInt num_nz, const BeersInt a_format,
                             const BeersInt sense, const double offset,
                             const double* costs, const double* col_lower,
                             const double* col_upper, const double* row_lower,
                             const double* row_upper, const BeersInt* a_start,
                             const BeersInt* a_index, const double* a_value,
                             const BeersInt* integrality) {
  return passModel(num_col, num_row, num_nz, 0, a_format, 0, sense, offset,
                   costs, col_lower, col_upper, row_lower, row_upper, a_start,
                   a_index, a_value, NULL, NULL, NULL, integrality);
}

BeersStatus Beers::passHessian(BeersHessian hessian_) {
  this->logHeader();
  BeersStatus return_status = BeersStatus::kOk;
  BeersHessian& hessian = model_.hessian_;
  hessian = std::move(hessian_);
  // Check validity of any Hessian, normalising its entries
  return_status = interpretCallStatus(options_.log_options,
                                      assessHessian(hessian, options_),
                                      return_status, "assessHessian");
  if (return_status == BeersStatus::kError) return return_status;
  if (hessian.dim_) {
    // Clear any zero Hessian
    if (hessian.numNz() == 0) {
      beersLogUser(options_.log_options, BeersLogType::kInfo,
                   "Hessian has dimension %" BEERSINT_FORMAT
                   " but no nonzeros, so is ignored\n",
                   hessian.dim_);
      hessian.clear();
    }
  }
  // Ensure that any non-zero Hessian of dimension less than the
  // number of columns in the model is completed
  if (hessian.dim_) completeHessian(this->model_.lp_.num_col_, hessian);

  return_status = interpretCallStatus(options_.log_options, clearSolver(),
                                      return_status, "clearSolver");
  return returnFromBeers(return_status);
}

BeersStatus Beers::passHessian(const BeersInt dim, const BeersInt num_nz,
                               const BeersInt format, const BeersInt* start,
                               const BeersInt* index, const double* value) {
  this->logHeader();
  BeersHessian hessian;
  if (!qFormatOk(num_nz, format)) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Model has illegal Hessian matrix format\n");
    return BeersStatus::kError;
  }
  BeersInt num_col = model_.lp_.num_col_;
  if (dim != num_col) return BeersStatus::kError;
  hessian.dim_ = num_col;
  hessian.format_ = static_cast<HessianFormat>(format);
  if (dim > 0) {
    assert(start != NULL);
    hessian.start_.assign(start, start + num_col);
    hessian.start_.resize(num_col + 1);
    hessian.start_[num_col] = num_nz;
  }
  if (num_nz > 0) {
    assert(index != NULL);
    assert(value != NULL);
    hessian.index_.assign(index, index + num_nz);
    hessian.value_.assign(value, value + num_nz);
  }
  return passHessian(hessian);
}

BeersStatus Beers::passColName(const BeersInt col, const std::string& name) {
  const BeersInt num_col = this->model_.lp_.num_col_;
  if (col < 0 || col >= num_col) {
    beersLogUser(
        options_.log_options, BeersLogType::kError,
        "Index %d for column name %s is outside the range [0, num_col = %d)\n",
        int(col), name.c_str(), int(num_col));
    return BeersStatus::kError;
  }
  if (int(name.length()) <= 0) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Cannot define empty column names\n");
    return BeersStatus::kError;
  }
  this->model_.lp_.col_names_.resize(num_col);
  this->model_.lp_.col_hash_.update(col, this->model_.lp_.col_names_[col],
                                    name);
  this->model_.lp_.col_names_[col] = name;
  return BeersStatus::kOk;
}

BeersStatus Beers::passRowName(const BeersInt row, const std::string& name) {
  const BeersInt num_row = this->model_.lp_.num_row_;
  if (row < 0 || row >= num_row) {
    beersLogUser(
        options_.log_options, BeersLogType::kError,
        "Index %d for row name %s is outside the range [0, num_row = %d)\n",
        int(row), name.c_str(), int(num_row));
    return BeersStatus::kError;
  }
  if (int(name.length()) <= 0) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Cannot define empty row names\n");
    return BeersStatus::kError;
  }
  this->model_.lp_.row_names_.resize(num_row);
  this->model_.lp_.row_hash_.update(row, this->model_.lp_.row_names_[row],
                                    name);
  this->model_.lp_.row_names_[row] = name;
  return BeersStatus::kOk;
}

BeersStatus Beers::passModelName(const std::string& name) {
  this->model_.lp_.model_name_ = name;
  return BeersStatus::kOk;
}

BeersStatus Beers::readModel(const std::string& filename) {
  this->logHeader();
  BeersStatus return_status = BeersStatus::kOk;
  Filereader* reader =
      Filereader::getFilereader(options_.log_options, filename);
  if (reader == NULL) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Model file %s not supported\n", filename.c_str());
    return BeersStatus::kError;
  }

  BeersModel model;
  FilereaderRetcode call_code =
      reader->readModelFromFile(options_, filename, model);
  delete reader;
  if (call_code != FilereaderRetcode::kOk) {
    interpretFilereaderRetcode(options_.log_options, filename, call_code);
    const BeersStatus call_status = call_code == FilereaderRetcode::kWarning
                                        ? BeersStatus::kWarning
                                        : BeersStatus::kError;
    return_status = interpretCallStatus(options_.log_options, call_status,
                                        return_status, "readModelFromFile");
    if (return_status == BeersStatus::kError) return return_status;
  }
  model.lp_.model_name_ = extractModelName(filename);
  return_status =
      interpretCallStatus(options_.log_options, passModel(std::move(model)),
                          return_status, "passModel");
  return returnFromBeers(return_status);
}

BeersStatus Beers::writeModel(const std::string& filename) {
  return writeLocalModel(model_, filename);
}

BeersStatus Beers::writeLocalModel(BeersModel& model,
                                   const std::string& filename) {
  BeersStatus return_status = BeersStatus::kOk;
  BeersStatus call_status;
  BeersLp& lp = model.lp_;

  // Dimensions in a_matrix_ may not be set, so take them from lp
  lp.setMatrixDimensions();

  // Normalise names according to file type
  BeersFileType file_type = getFileType(filename);
  call_status = normaliseNames(this->options_.log_options, lp, file_type);
  return_status = interpretCallStatus(options_.log_options, call_status,
                                      return_status, "normaliseNames");
  assert(call_status != BeersStatus::kError);

  // Ensure that the LP is column-wise
  lp.ensureColwise();

  // Ensure that the dimensions are OK
  if (!lpDimensionsOk("writeLocalModel", lp, options_.log_options))
    return BeersStatus::kError;

  if (model.hessian_.dim_ > 0) {
    call_status = assessHessianDimensions(options_, model.hessian_);
    if (call_status == BeersStatus::kError) return call_status;
  }

  // Check that the matrix starts are OK
  call_status = lp.a_matrix_.assessStart(options_.log_options);
  if (call_status == BeersStatus::kError) return call_status;

  // Check that the matrix indices are within bounds
  call_status = lp.a_matrix_.assessIndexBounds(options_.log_options);
  if (call_status == BeersStatus::kError) return call_status;

  // Check for repeated column or row names that would corrupt the file
  if (model.lp_.col_hash_.hasDuplicate(model.lp_.col_names_)) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Model has repeated column names\n");
    return returnFromBeers(BeersStatus::kError);
  }
  if (model.lp_.row_hash_.hasDuplicate(model.lp_.row_names_)) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Model has repeated row names\n");
    return returnFromBeers(BeersStatus::kError);
  }
  if (filename == "") {
    // Empty file name: report model on logging stream
    reportModel(model);
  } else {
    Filereader* writer =
        Filereader::getFilereader(options_.log_options, filename);
    if (writer == NULL) {
      beersLogUser(options_.log_options, BeersLogType::kError,
                   "Model file %s not supported\n", filename.c_str());
      return BeersStatus::kError;
    }
    // Report to user that model is being written
    beersLogUser(options_.log_options, BeersLogType::kInfo,
                 "Writing the model to %s\n", filename.c_str());
    return_status =
        interpretCallStatus(options_.log_options,
                            writer->writeModelToFile(options_, filename, model),
                            return_status, "writeModelToFile");
    delete writer;
  }
  return returnFromBeers(return_status);
}

BeersStatus Beers::presolve() {
  materialiseSimplexAnswer(kBeersSimplexPartAll);
  const BeersLogOptions& log_options = options_.log_options;
  if (model_.needsMods(options_.infinite_cost)) {
    beersLogUser(log_options, BeersLogType::kError,
                 "Model contains infinite costs or semi-variables, so cannot "
                 "be presolved independently\n");
    return BeersStatus::kError;
  }
  if (model_.isQp()) {
    beersLogUser(
        log_options, BeersLogType::kError,
        "Model is a QP, for which no presolve techniques are implemented\n");
    return BeersStatus::kError;
  }
  BeersStatus return_status = BeersStatus::kOk;
  this->reportModelStats();
  clearPresolve();
  if (model_.isEmpty()) {
    model_presolve_status_ = BeersPresolveStatus::kNotReduced;
  } else {
    const bool force_presolve = true;
    // make sure global scheduler is initialized before calling presolve, since
    // MIP presolve may use parallelism
    //
    return_status = this->initializeMultiThreading();
    if (return_status != BeersStatus::kOk) return return_status;
    BeersProfiling profiling;
    const bool already_profiling = this->profiling_;
    if (!already_profiling) this->initializeProfiling(&profiling);
    // If problem is a MIP and solve_relaxation is true, it's natural
    // to force LP presolve. It means that someone wanting the
    // presolved relaxation of a MIP just has to set solve_relaxation
    // to true, rather than clearing the integrality of the model (cf
    // #2234)
    const bool force_lp_presolve = options_.solve_relaxation;
    model_presolve_status_ = runPresolve(force_lp_presolve, force_presolve);
    if (!already_profiling) this->clearProfiling();
  }

  bool using_reduced_lp = false;
  reportPresolveReductions(log_options, model_presolve_status_, model_.lp_,
                           presolve_.getReducedProblem());
  switch (model_presolve_status_) {
    case BeersPresolveStatus::kNotPresolved: {
      // Shouldn't happen
      assert(model_presolve_status_ != BeersPresolveStatus::kNotPresolved);
      return_status = BeersStatus::kError;
      break;
    }
    case BeersPresolveStatus::kNotReduced:
    case BeersPresolveStatus::kInfeasible:
    case BeersPresolveStatus::kReduced:
    case BeersPresolveStatus::kReducedToEmpty:
    case BeersPresolveStatus::kUnboundedOrInfeasible: {
      // All OK
      if (model_presolve_status_ == BeersPresolveStatus::kInfeasible) {
        // Infeasible model, so indicate that the incumbent model is
        // known as such
        setBeersModelStatusAndClearSolutionAndBasis(
            BeersModelStatus::kInfeasible);
      } else if (model_presolve_status_ == BeersPresolveStatus::kNotReduced) {
        // No reduction, so fill Beers presolved model with the
        // incumbent model
        presolved_model_ = model_;
      } else if (model_presolve_status_ == BeersPresolveStatus::kReduced ||
                 model_presolve_status_ ==
                     BeersPresolveStatus::kReducedToEmpty) {
        // Nontrivial reduction, so fill Beers presolved model with the
        // presolved model
        using_reduced_lp = true;
      }
      return_status = BeersStatus::kOk;
      break;
    }
    case BeersPresolveStatus::kTimeout: {
      // Timeout, so assume that it's OK to fill the Beers presolved model with
      // the presolved model, but return warning.
      using_reduced_lp = true;
      return_status = BeersStatus::kWarning;
      break;
    }
    default: {
      // case BeersPresolveStatus::kOutOfMemory
      assert(model_presolve_status_ == BeersPresolveStatus::kOutOfMemory);
      beersLogUser(log_options, BeersLogType::kError,
                   "Presolve fails due to memory allocation error\n");
      setBeersModelStatusAndClearSolutionAndBasis(
          BeersModelStatus::kPresolveError);
      return_status = BeersStatus::kError;
    }
  }
  if (using_reduced_lp) {
    presolved_model_.lp_ = presolve_.getReducedProblem();
    presolved_model_.lp_.setMatrixDimensions();
  }

  beersLogUser(log_options, BeersLogType::kInfo, "Presolve status: %s\n",
               presolveStatusToString(model_presolve_status_).c_str());
  return returnFromBeers(return_status);
}

BeersStatus Beers::run() {
  materialiseSimplexAnswer(kBeersSimplexPartAll);
  // Level 0 of Beers::run()
  // Action the file operations associated with running HiGHS, and
  // call Beers::runFromUserScaling()
  BeersStatus status = BeersStatus::kOk;
  if (this->options_.read_solution_file != "")
    status = this->readSolution(this->options_.read_solution_file);
  if (this->options_.write_model_file != "")
    status = this->writeModel(this->options_.write_model_file);

  if (status != BeersStatus::kOk) return status;

  // A bilevel model reports its own size and coefficient ranges as rows of
  // the KKT model block (KktReformulation::print_kkt_model_block), in the
  // log's one geometry and once rather than twice; a vanilla MIP gets the
  // stock sentence here.
  if (!model_.lp_.bilevel_.from_bilevel_driver() ||
      beers::util::beers_verbose())
    this->reportModelStats();

  // Apply any user objective and bound scaling
  BeersUserScaleData user_scale_data;
  if (this->userScale(user_scale_data) == BeersStatus::kError)
    return BeersStatus::kError;

  // Determine coefficient ranges and possibly warn the user about
  // excessive values, obtaining suggested values for user_objective_scale
  // and user_bound_scale.  A bilevel model's "Coefficient ranges:"
  // sub-table is skipped: the bilevel block already carries the four ranges
  // on two rows.
  if (!model_.lp_.bilevel_.from_bilevel_driver() ||
      beers::util::beers_verbose())
    assessExcessiveObjectiveBoundScaling(this->options_.log_options,
                                         this->model_, user_scale_data);

  // Optimize the model in the Beers instance
  status = optimizeBeers();
  if (status == BeersStatus::kError) return status;

  // Assume that run data are valid
  this->run_data_.valid = true;

  // Undo any user objective and bound scaling
  if (this->userUnscale(user_scale_data) == BeersStatus::kError)
    return BeersStatus::kError;

  if (this->options_.solution_file != "")
    status = this->writeSolution(this->options_.solution_file,
                                 this->options_.write_solution_style);

  return status;
}

BeersStatus Beers::optimizeBeers() {
  // Level 1 of Beers::run()
  //
  // Move the "mods" to here
  return this->optimizeModel();
}

BeersStatus Beers::optimizeLp() {
  // Solve what's in the BeersLp instance Beers::model_.lp_
  assert(!this->model_.isQp());
  assert(!this->model_.lp_.hasSemiVariables());
  return this->calledOptimizeModel();
}

BeersStatus Beers::optimizeModel() {
  // Level 2a of Beers::run()
  //
  BeersStatus status = this->initializeMultiThreading();
  if (status != BeersStatus::kOk) return status;

  const bool already_profiling = this->profiling_;
  BeersProfiling profiling;
  if (!already_profiling) this->initializeProfiling(&profiling);
  status = this->calledOptimizeModel();
  if (!already_profiling) {
    this->reportProfiling();
    this->clearProfiling();
  }
  return status;
}

// Checks the options calls presolve and postsolve if needed.
//
// LP solvers are called with callSolveLp(..)
BeersStatus Beers::calledOptimizeModel() {
  materialiseSimplexAnswer(kBeersSimplexPartAll);
  // Level 2b of Beers::run()
  //
  BeersInt min_beers_debug_level = kBeersDebugLevelMin;
  // kBeersDebugLevelCostly;
  // kBeersDebugLevelMax;
  if (options_.beers_debug_level < min_beers_debug_level)
    options_.beers_debug_level = min_beers_debug_level;

  if (!options_.use_warm_start) this->clearSolver();
  assert(simplex_->factorRowCompatible(model_.lp_.num_row_));

  // returnFromOptimizeModel() is a common exit method to ensure
  // consistency of values set by optimizeModel() and many other
  // things. It's important to be able to check that it's been called,
  // and this is done with this->called_return_from_optimize_model
  //
  // Make sure here that returnFromOptimizeModel() has been called
  // after any previous call to optimizeModel()

  assert(called_return_from_optimize_model);
  if (!called_return_from_optimize_model) {
    beersLogDev(options_.log_options, BeersLogType::kError,
                "Highs::optimizeModel() called with "
                "called_return_from_optimize_model false\n");
    return BeersStatus::kError;
  }

  // HiGHS solvers require models with no infinite costs, and no semi-variables
  //
  // Since completeSolutionFromDiscreteAssignment() may require a call
  // to optimizeModel() - with initial check that
  // called_return_from_optimize_model is true
  // - called_return_from_optimize_model cannot yet be set false.
  //
  // This possible call to optimizeModel() means that any need to modify the
  // problem to remove infinite costs must be done first.
  //
  // Set undo_mods = false so that returnFromOptimizeModel() doesn't undo any
  // mods that must be preserved - such as when solving a MIP node
  bool undo_mods = false;
  if (model_.lp_.has_infinite_cost_) {
    // If the model has infinite costs, then try to remove them. The
    // return_status indicates the success of this operation and, if
    // it's unsuccessful, the model will not have been modified and
    // optimizeModel() can simply return an error with model status
    // BeersModelStatus::kUnknown
    assert(model_.lp_.hasInfiniteCost(options_.infinite_cost));
    BeersStatus return_status = handleInfCost();
    if (return_status != BeersStatus::kOk) {
      assert(return_status == BeersStatus::kError);
      setBeersModelStatusAndClearSolutionAndBasis(BeersModelStatus::kUnknown);
      return return_status;
    }
    // Modifications have been performed, so must be undone before
    // this call to optimizeModel() returns
    assert(!model_.lp_.has_infinite_cost_);
    undo_mods = true;
  } else {
    assert(!model_.lp_.hasInfiniteCost(options_.infinite_cost));
  }

  // Ensure that all vectors in the model have exactly the right size
  exactResizeModel();

  if (model_.isMip() && solution_.value_valid) {
    // Determine whether the current (partial) solution of a MIP is
    // feasible and, if not, try to complete the assignment with
    // integer values (if necessary) and continuous values (if
    // necessary) to achieve a feasible solution. Valuable in the case
    // where users make a heuristic (partial) assignment of discrete variables
    BeersStatus call_status = completeSolutionFromDiscreteAssignment();
    if (call_status != BeersStatus::kOk) return BeersStatus::kError;
  }

  // Set this so that calls to returnFromOptimizeModel() can be checked: from
  // here all return statements execute returnFromOptimizeModel()
  called_return_from_optimize_model = false;
  BeersStatus return_status = BeersStatus::kOk;
  BeersStatus call_status;
  // Initialise the HiGHS model status
  model_status_ = BeersModelStatus::kNotset;
  // Clear the run info and data
  invalidateInfo();
  invalidateRunData();
  // Zero the iteration counts
  zeroIterationCounts();
  // Start the HiGHS run clock
  timer_.start();
  // Return immediately if the model has no columns
  if (!model_.lp_.num_col_) {
    setBeersModelStatusAndClearSolutionAndBasis(BeersModelStatus::kModelEmpty);
    return returnFromOptimizeModel(BeersStatus::kOk, undo_mods);
  }
  // Return immediately if the model is infeasible due to inconsistent
  // bounds, modifying any bounds with tiny infeasibilities
  if (!infeasibleBoundsOk()) {
    setBeersModelStatusAndClearSolutionAndBasis(BeersModelStatus::kInfeasible);
    return returnFromOptimizeModel(return_status, undo_mods);
  }
  // Ensure that the LP (and any simplex LP) has the matrix column-wise
  model_.lp_.ensureColwise();
  // Ensure that the matrix has no large values
  if (model_.lp_.a_matrix_.hasLargeValue(options_.large_matrix_value)) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Cannot solve a model with a |value| exceeding %g in "
                 "constraint matrix\n",
                 options_.large_matrix_value);
    return returnFromOptimizeModel(BeersStatus::kError, undo_mods);
  }
  if (options_.beers_debug_level > min_beers_debug_level) {
    // Shouldn't have to check validity of the LP since this is done when it is
    // loaded or modified
    call_status = assessLp(model_.lp_, options_);
    // If any errors have been found or normalisation carried out,
    // call_status will be kError or kWarning, so only valid return is OK.
    assert(call_status == BeersStatus::kOk);
    return_status = interpretCallStatus(options_.log_options, call_status,
                                        return_status, "assessLp");
    if (return_status == BeersStatus::kError)
      return returnFromOptimizeModel(return_status, undo_mods);
    // Shouldn't have to check that the options settings are legal,
    // since they are checked when modified
    if (checkOptions(options_.log_options, options_.records) !=
        OptionStatus::kOk) {
      return_status = BeersStatus::kError;
      return returnFromOptimizeModel(return_status, undo_mods);
    }
  }

  if (model_.lp_.model_name_.compare(""))
    beersLogDev(options_.log_options, BeersLogType::kVerbose,
                "Solving model: %s\n", model_.lp_.model_name_.c_str());

  if (!options_.solve_relaxation) {
    // Not solving the relaxation, so check validity of any
    // integrality, keeping a record of any bound and type
    // modifications for semi-variables
    bool made_semi_variable_mods = false;
    call_status =
        assessSemiVariables(model_.lp_, options_, made_semi_variable_mods);
    undo_mods = undo_mods || made_semi_variable_mods;
    if (made_semi_variable_mods) simplexLpRewritten();
    if (call_status == BeersStatus::kError) {
      setBeersModelStatusAndClearSolutionAndBasis(
          BeersModelStatus::kSolveError);
      return returnFromOptimizeModel(BeersStatus::kError, undo_mods);
    }
  }
  // Choose method according to model class
  if (model_.isQp()) {
    // There is no QP solver
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Cannot solve a model with a quadratic objective: this "
                 "build has no QP solver\n");
    model_status_ = BeersModelStatus::kModelError;
    return returnFromOptimizeModel(BeersStatus::kError, undo_mods);
  } else if (model_.isMip()) {
    // Model is MIP
    if (options_.solve_relaxation) {
      // Solving just the relaxation, so relax any semi-variables
      bool made_semi_variable_mods = false;
      relaxSemiVariables(model_.lp_, made_semi_variable_mods);
      undo_mods = undo_mods || made_semi_variable_mods;
    if (made_semi_variable_mods) simplexLpRewritten();
      beersLogUser(options_.log_options, BeersLogType::kInfo,
                   "Solving LP relaxation since solve_relaxation is true\n");
    } else {
      // Solve model as a MIP
      if (!solverValidForMip(options_.solver))
        warnSolverInvalid(options_, "MIP");
      call_status = callSolveMip();
      return_status = interpretCallStatus(options_.log_options, call_status,
                                          return_status, "callSolveMip");
      return returnFromOptimizeModel(return_status, undo_mods);
    }
  }
  // Solve the model as an LP
  BeersLp& incumbent_lp = model_.lp_;
  BeersLogOptions& log_options = options_.log_options;
  bool no_incumbent_lp_solution_or_basis = false;

  if (!solverValidForLp(options_.solver)) warnSolverInvalid(options_, "LP");

  //
  // Record the initial time and set the component times and postsolve
  // iteration count to -1 to identify whether they are not required
  double initial_time = timer_.read();
  double this_presolve_time = -1;
  double this_solve_presolved_lp_time = -1;
  double this_postsolve_time = -1;
  double this_solve_original_lp_time = -1;
  BeersInt postsolve_iteration_count = -1;
  const bool ipm_no_crossover =
      useIpm(options_.solver) && options_.run_crossover == kBeersOffString;
  const bool lp_no_solution_basis = ipm_no_crossover;

  // Even if options_.solver == kBeersChooseString in isolation will,
  // ultimately lead to a choice between simplex and IPM, if a basis
  // is available, simplex should surely be chosen.
  const bool solver_will_use_basis = options_.solver == kSimplexString ||
                                     options_.solver == kBeersChooseString;

  if (solver_will_use_basis) {
    if (!basis_.valid && solution_.value_valid) {
      // There is no valid basis, but there is a valid solution, so use
      // it to construct a basis
      return_status =
          interpretCallStatus(options_.log_options, basisForSolution(),
                              return_status, "basisForSolution");
      if (return_status == BeersStatus::kError)
        return returnFromOptimizeModel(return_status, undo_mods);
      assert(basis_.valid);
    }
  } else {
    // The basis won't be used, so clear it to ensure that, after any
    // presolve the solver choice won't be over-ruled by choosing
    // simplex due to the existence of a basis - which mustn't be used
    // after a strict reduction due to presolve!
    basis_.clear();
  }

  // lambda for Lp solving
  auto solveLp = [&](BeersLp& lp, const std::string& lpSolveDescription,
                     double& time,
                     const BeersSimplexSolveKind kind =
                         BeersSimplexSolveKind::kIncumbent) {
    time = -timer_.read(timer_.solve_clock);
    timer_.start(timer_.solve_clock);
    call_status = callSolveLp(lp, lpSolveDescription, kind);
    timer_.stop(timer_.solve_clock);
    time += timer_.read(timer_.solve_clock);
  };

  const bool unconstrained_lp = incumbent_lp.a_matrix_.numNz() == 0;
  assert(incumbent_lp.num_row_ || unconstrained_lp);
  const bool has_basis = basis_.useful;
  if (has_basis) {
    assert(basis_.col_status.size() ==
           static_cast<size_t>(incumbent_lp.num_col_));
    assert(basis_.row_status.size() ==
           static_cast<size_t>(incumbent_lp.num_row_));
  }
  if (basis_.valid) assert(basis_.useful);

  const bool without_presolve = options_.presolve == kBeersOffString;
  if ((unconstrained_lp || has_basis || without_presolve) &&
      solver_will_use_basis) {
    // There is a valid basis for the problem, presolve is off, or LP
    // has no constraint matrix, and the solver will use the basis
    // (otherwise it's better to use presolve, if it's not switched
    // off)
    //
    // Determine a coherent message about how the LP is being solved
    std::stringstream lp_solve_ss;
    if (unconstrained_lp) {
      lp_solve_ss << "Solving unconstrained LP";
    } else if (has_basis) {
      if (without_presolve) {
        lp_solve_ss << "Solving LP with useful basis";
      } else {
        lp_solve_ss << "Solving LP with useful basis so presolve not used";
      }
    } else {
      // One of unconstrained_lp, has_basis and without_presolve must
      // be true, and the first two aren't
      assert(without_presolve);
      lp_solve_ss << "Solving LP without presolve or useful basis";
    }
    std::string lp_solve = lp_solve_ss.str();
    simplex_->setLpName(lp_solve);
    // If there is a valid HiGHS basis, refine any status values that
    // are simply BeersBasisStatus::kNonbasic
    if (basis_.useful) refineBasis(incumbent_lp, solution_, basis_);
    solveLp(incumbent_lp, lp_solve, this_solve_original_lp_time);
    return_status = interpretCallStatus(options_.log_options, call_status,
                                        return_status, "callSolveLp");
    if (return_status == BeersStatus::kError)
      return returnFromOptimizeModel(return_status, undo_mods);
  } else {
    // Otherwise, consider presolve
    //
    // If using IPM to solve the reduced LP, but not crossover, set
    // lp_presolve_requires_basis_postsolve so that presolve can use
    // rules for which postsolve does not generate a basis.
    const bool lp_presolve_requires_basis_postsolve =
        options_.lp_presolve_requires_basis_postsolve;
    if (lp_no_solution_basis)
      options_.lp_presolve_requires_basis_postsolve = false;
    // Possibly presolve - according to option_.presolve
    //
    // If solving the relaxation of a MIP, make sure that LP presolve
    // is used - so that rules assuming MIP properties are not applied.
    const double from_presolve_time = timer_.read(timer_.presolve_clock);
    this_presolve_time = -from_presolve_time;
    timer_.start(timer_.presolve_clock);
    const bool force_lp_presolve = true;
    model_presolve_status_ = runPresolve(force_lp_presolve);
    timer_.stop(timer_.presolve_clock);
    const double to_presolve_time = timer_.read(timer_.presolve_clock);
    this_presolve_time += to_presolve_time;
    presolve_.info_.presolve_time = this_presolve_time;
    this->run_data_.presolve_time = this_presolve_time;
    // Recover any modified options
    options_.lp_presolve_requires_basis_postsolve =
        lp_presolve_requires_basis_postsolve;

    // Set an illegal local pivot threshold value that's updated after
    // solving the presolved LP - if simplex is used
    double factor_pivot_threshold = -1;

    // Run solver.
    bool have_optimal_solution = false;
    // ToDo Put solution of presolved problem in a separate method

    // Log the presolve reductions
    reportPresolveReductions(log_options, model_presolve_status_, incumbent_lp,
                             presolve_.getReducedProblem());
    this->run_data_.presolved_model_num_col =
        presolve_.getReducedProblem().num_col_;
    this->run_data_.presolved_model_num_row =
        presolve_.getReducedProblem().num_row_;
    this->run_data_.presolved_model_num_nz =
        presolve_.getReducedProblem().a_matrix_.numNz();
    switch (model_presolve_status_) {
      case BeersPresolveStatus::kNotPresolved: {
        simplex_->setLpName("Original LP");
        solveLp(incumbent_lp, "Not presolved: solving the LP",
                this_solve_original_lp_time);
        return_status = interpretCallStatus(options_.log_options, call_status,
                                            return_status, "callSolveLp");
        if (return_status == BeersStatus::kError)
          return returnFromOptimizeModel(return_status, undo_mods);
        break;
      }
      case BeersPresolveStatus::kNotReduced: {
        simplex_->setLpName("Unreduced LP");
        // Log the presolve reductions
        solveLp(incumbent_lp, "Problem not reduced by presolve: solving the LP",
                this_solve_original_lp_time);
        return_status = interpretCallStatus(options_.log_options, call_status,
                                            return_status, "callSolveLp");
        if (return_status == BeersStatus::kError)
          return returnFromOptimizeModel(return_status, undo_mods);
        break;
      }
      case BeersPresolveStatus::kReduced: {
        BeersLp& reduced_lp = presolve_.getReducedProblem();
        reduced_lp.origin_name_ = "Reduced LP";
        reduced_lp.setMatrixDimensions();
        if (kAllowDeveloperAssert) {
          // Validate the reduced LP
          //
          // Although presolve can yield small values in the matrix,
          // they are only stripped out (by assessLp) in debug. This
          // suggests that they are no real danger to the simplex
          // solver. The only danger is pivoting on them, but that
          // implies that values of roughly that size have been chosen
          // in the ratio test. Even with the filter, values of 1e-9
          // could be in the matrix, and these would be bad
          // pivots. Hence, since the small values may play a
          // meaningful role in postsolve, then it's better to keep
          // them.
          //
          // ToDo. Analyse the extent of small value creation. See #1187
          assert(assessLp(reduced_lp, options_) == BeersStatus::kOk);
        } else {
          reduced_lp.a_matrix_.assessSmallValues(options_.log_options,
                                                 options_.small_matrix_value);
        }
        call_status = cleanBounds(options_, reduced_lp);
        // Ignore any warning from clean bounds since the original LP
        // is still solved after presolve
        if (interpretCallStatus(options_.log_options, call_status,
                                return_status,
                                "cleanBounds") == BeersStatus::kError)
          return BeersStatus::kError;
        // Solving the presolved LP with strictly reduced dimensions
        // so ensure that the Ekk instance is cleared (clear() may discard
        // what the simplex solver still owes)
        materialiseSimplexAnswer(kBeersSimplexPartAll);
        simplex_->clear();
        simplex_->setLpName("Presolved LP");
        // Don't try dual cut-off when solving the presolved LP, as the
        // objective values aren't correct
        const double save_objective_bound = options_.objective_bound;
        options_.objective_bound = kBeersInf;
        solveLp(reduced_lp, "Solving the presolved LP",
                this_solve_presolved_lp_time, BeersSimplexSolveKind::kReduced);
        this->run_data_.solve_time = this_solve_presolved_lp_time;
        // Record the pivot threshold resulting from solving the presolved LP
        // with simplex
        simplex_->pivotThresholdAfterSolve(factor_pivot_threshold);
        // Restore the dual objective cut-off
        options_.objective_bound = save_objective_bound;
        return_status = interpretCallStatus(options_.log_options, call_status,
                                            return_status, "callSolveLp");
        if (return_status == BeersStatus::kError)
          return returnFromOptimizeModel(return_status, undo_mods);
        have_optimal_solution = model_status_ == BeersModelStatus::kOptimal;
        no_incumbent_lp_solution_or_basis =
            model_status_ == BeersModelStatus::kInfeasible ||
            model_status_ == BeersModelStatus::kUnbounded ||
            model_status_ == BeersModelStatus::kUnboundedOrInfeasible ||
            model_status_ == BeersModelStatus::kTimeLimit ||
            model_status_ == BeersModelStatus::kIterationLimit ||
            model_status_ == BeersModelStatus::kInterrupt;
        if (no_incumbent_lp_solution_or_basis) {
          // Postsolve won't be performed, so clear the HEkk data
          // corresponding to the (strictly reduced) presolved LP here
          materialiseSimplexAnswer(kBeersSimplexPartAll);
          simplex_->clear();
          setBeersModelStatusAndClearSolutionAndBasis(model_status_);
        }
        break;
      }
      case BeersPresolveStatus::kReducedToEmpty: {
        // Create a trivial optimal solution for postsolve to use
        solution_.clear();
        basis_.clear();
        basis_.debug_origin_name = "Presolve to empty";
        basis_.valid = true;
        basis_.alien = false;
        basis_.useful = true;
        basis_.was_alien = false;
        solution_.value_valid = true;
        solution_.dual_valid = true;
        have_optimal_solution = true;
        // Optimality will not be spotted if there's no basis
        // postsolve
        model_status_ = BeersModelStatus::kOptimal;
        this->run_data_.solve_time = 0;
        break;
      }
      case BeersPresolveStatus::kInfeasible: {
        setBeersModelStatusAndClearSolutionAndBasis(
            BeersModelStatus::kInfeasible);
        beersLogUser(log_options, BeersLogType::kInfo,
                     "Problem status detected on presolve: %s\n",
                     modelStatusToString(model_status_).c_str());
        return returnFromOptimizeModel(return_status, undo_mods);
      }
      case BeersPresolveStatus::kUnboundedOrInfeasible: {
        beersLogUser(
            log_options, BeersLogType::kInfo,
            "Problem status detected on presolve: %s\n",
            modelStatusToString(BeersModelStatus::kUnboundedOrInfeasible)
                .c_str());
        if (options_.allow_unbounded_or_infeasible ||
            (!ipm_basis_cleanup_ && useIpm(options_.solver))) {
          setBeersModelStatusAndClearSolutionAndBasis(
              BeersModelStatus::kUnboundedOrInfeasible);
          return returnFromOptimizeModel(return_status, undo_mods);
        }
        // Presolve has returned kUnboundedOrInfeasible, but HiGHS
        // can't return this. Use primal simplex solver on the original
        // LP
        BeersOptions save_options = options_;
        options_.solver = "simplex";
        options_.simplex_strategy = kSimplexStrategyPrimal;
        solveLp(incumbent_lp,
                "Solving the original LP with primal simplex "
                "to determine infeasible or unbounded",
                this_solve_original_lp_time,
                BeersSimplexSolveKind::kPrimalSettle);
        // Recover the options
        options_ = save_options;
        return_status = interpretCallStatus(options_.log_options, call_status,
                                            return_status, "callSolveLp");
        if (return_status == BeersStatus::kError)
          return returnFromOptimizeModel(return_status, undo_mods);
        info_.valid = true;
        // A simplex solver that leaves the solve unanswered says so. The
        // solve runs under the user's limits, so it can also stop on one
        assert(model_status_ == BeersModelStatus::kInfeasible ||
               model_status_ == BeersModelStatus::kUnbounded ||
               model_status_ == BeersModelStatus::kUnknown ||
               model_status_ == BeersModelStatus::kIterationLimit ||
               model_status_ == BeersModelStatus::kTimeLimit ||
               model_status_ == BeersModelStatus::kInterrupt);
        return returnFromOptimizeModel(return_status, undo_mods);
      }
      case BeersPresolveStatus::kTimeout: {
        setBeersModelStatusAndClearSolutionAndBasis(
            BeersModelStatus::kTimeLimit);
        beersLogDev(log_options, BeersLogType::kWarning,
                    "Presolve reached timeout\n");
        return returnFromOptimizeModel(BeersStatus::kWarning, undo_mods);
      }
      case BeersPresolveStatus::kOutOfMemory: {
        setBeersModelStatusAndClearSolutionAndBasis(
            BeersModelStatus::kMemoryLimit);
        beersLogUser(options_.log_options, BeersLogType::kError,
                     "Presolve fails due to memory allocation error\n");
        return returnFromOptimizeModel(BeersStatus::kError, undo_mods);
      }
      default: {
        assert(model_presolve_status_ == BeersPresolveStatus::kNullError);
        setBeersModelStatusAndClearSolutionAndBasis(
            BeersModelStatus::kPresolveError);
        beersLogDev(log_options, BeersLogType::kError,
                    "Presolve returned status %d\n",
                    (int)model_presolve_status_);
        return returnFromOptimizeModel(BeersStatus::kError, undo_mods);
      }
    }
    // End of presolve
    //
    // Cases of infeasibility/unboundedness timeout and memory errors
    // all handled, so just the successes remain
    assert(model_presolve_status_ == BeersPresolveStatus::kNotPresolved ||
           model_presolve_status_ == BeersPresolveStatus::kNotReduced ||
           model_presolve_status_ == BeersPresolveStatus::kReduced ||
           model_presolve_status_ == BeersPresolveStatus::kReducedToEmpty);

    // Postsolve. Does nothing if there were no reductions during presolve.

    // If presolve has been run assuming that there's no basis
    // postsolve - allowing sparsify to be used in presolve - so
    // invalidate any basis
    if (lp_no_solution_basis) this->invalidateBasis();
    const bool have_optimal_reduced_solution =
        model_presolve_status_ == BeersPresolveStatus::kReducedToEmpty ||
        (model_presolve_status_ == BeersPresolveStatus::kReduced &&
         model_status_ == BeersModelStatus::kOptimal);
    const bool have_unknown_reduced_solution =
        model_presolve_status_ == BeersPresolveStatus::kReduced &&
        model_status_ == BeersModelStatus::kUnknown;
    // Take a copy of the BeersModelStatus for the presolved LP
    const BeersModelStatus presolved_lp_model_status = this->model_status_;
    if (have_optimal_reduced_solution || have_unknown_reduced_solution) {
      // ToDo Put this in a separate method
      assert(model_status_ == BeersModelStatus::kOptimal ||
             model_status_ == BeersModelStatus::kUnknown ||
             model_presolve_status_ == BeersPresolveStatus::kReducedToEmpty);
      assert(model_presolve_status_ == BeersPresolveStatus::kReduced ||
             model_presolve_status_ == BeersPresolveStatus::kReducedToEmpty);
      if (have_unknown_reduced_solution)
        beersLogUser(
            options_.log_options, BeersLogType::kWarning,
            "Running postsolve on non-optimal solution of reduced LP\n\n");
      // If presolve is nontrivial, extract the optimal solution
      // and (any) basis for the presolved problem in order to generate
      // the solution and basis for postsolve to use to generate a
      // solution and basis that is, hopefully, optimal.
      //
      // If there is a basis, optimality is confirmed or corrected by
      // hot-starting the simplex solver
      //
      // If there is no basis, then a KKT check is carried out
      presolve_.data_.recovered_solution_ = solution_;
      presolve_.data_.recovered_basis_ = basis_;

      if (model_presolve_status_ == BeersPresolveStatus::kReduced)
        this->callLpKktCheck(presolve_.getReducedProblem(), "Before postsolve");

      this_postsolve_time = -timer_.read(timer_.postsolve_clock);
      timer_.start(timer_.postsolve_clock);
      BeersPostsolveStatus postsolve_status = runPostsolve();
      timer_.stop(timer_.postsolve_clock);
      this_postsolve_time += timer_.read(timer_.postsolve_clock);
      presolve_.info_.postsolve_time = this_postsolve_time;
      this->run_data_.postsolve_time = this_postsolve_time;

      if (postsolve_status == BeersPostsolveStatus::kSolutionRecovered) {
        // Indicate that nontrivial postsolve has been performed
        if (model_presolve_status_ == BeersPresolveStatus::kReduced ||
            model_presolve_status_ == BeersPresolveStatus::kReducedToEmpty)
          beersLogUser(log_options, BeersLogType::kInfo,
                       "Performed postsolve\n");
        // Set solution and its status
        solution_.clear();
        solution_ = presolve_.data_.recovered_solution_;
        solution_.value_valid = true;
        if (!basis_.valid) {
          // Have a primal-dual solution, but no basis, since IPX
          // without crossover was used. This was because either run_crossover was "off" or "choose"
          // and IPX determined optimality
          solution_.dual_valid = true;
          this->invalidateBasis();
        } else {
          //
          // Hot-start the simplex solver for the incumbent LP
          //
          solution_.dual_valid = true;
          // Set basis and its status
          basis_.valid = true;
          basis_.useful = true;
          basis_.col_status = presolve_.data_.recovered_basis_.col_status;
          basis_.row_status = presolve_.data_.recovered_basis_.row_status;
          basis_.debug_origin_name += ": after postsolve";
          // Basic primal activities are wrong after postsolve, so
          // possibly skip KKT check
          const bool perform_kkt_check = true;
          if (perform_kkt_check) {
            // Possibly force debug to perform KKT check on what's
            // returned from postsolve
            BeersInt save_beers_debug_level = options_.beers_debug_level;
            if (debugBeersSolution("After returning from postsolve", options_,
                                   model_, solution_,
                                   basis_) == BeersDebugStatus::kLogicalError)
              return returnFromOptimizeModel(BeersStatus::kError, undo_mods);
            options_.beers_debug_level = save_beers_debug_level;
          }
          if (!ipm_basis_cleanup_ && useIpm(options_.solver)) {
            // The caller finishes the solve (setIpmBasisCleanup): the
            // postsolved crossover basis as it stands, refined, with the
            // solution postsolve recovered; optimality is not confirmed.
            refineBasis(incumbent_lp, solution_, basis_);
            simplex_->invalidate();
            model_status_ = BeersModelStatus::kUnknown;
            this->run_data_.num_simplex_iterations_after_postsolve = 0;
          } else {
            // Save the options to allow the best simplex strategy to
            // be used
            BeersOptions save_options = options_;
            // Force the use of simplex to clean up
            options_.solver = kSimplexString;
            options_.simplex_strategy = kSimplexStrategyChoose;
            // Ensure that the parallel solver isn't used
            options_.simplex_min_concurrency = 1;
            options_.simplex_max_concurrency = 1;
            // Use any pivot threshold resulting from solving the presolved LP
            if (factor_pivot_threshold > 0)
              options_.factor_pivot_threshold = factor_pivot_threshold;
            // The basis returned from postsolve is just basic/nonbasic
            // and EKK expects a refined basis, so set it up now
            refineBasis(incumbent_lp, solution_, basis_);
            // Scrap the EKK data from solving the presolved LP
            simplex_->invalidate();
            simplex_->setLpName("Postsolve LP");
            // Set up the iteration count and timing records so that
            // adding the corresponding values after callSolveLp gives
            // difference
            postsolve_iteration_count = -info_.simplex_iteration_count;
            solveLp(incumbent_lp,
                    "Solving the original LP from the solution after postsolve",
                    this_solve_original_lp_time,
                    BeersSimplexSolveKind::kPostsolveCleanup);
            // Determine the iteration count
            postsolve_iteration_count += info_.simplex_iteration_count;
            //
            return_status = BeersStatus::kOk;
            return_status =
                interpretCallStatus(options_.log_options, call_status,
                                    return_status, "callSolveLp");
            // Recover the options
            options_ = save_options;
            if (return_status == BeersStatus::kError)
              return returnFromOptimizeModel(return_status, undo_mods);
            this->run_data_.num_simplex_iterations_after_postsolve =
                postsolve_iteration_count;
            if (postsolve_iteration_count > 0)
              beersLogUser(options_.log_options, BeersLogType::kInfo,
                           "Required %d simplex iterations after postsolve\n",
                           int(postsolve_iteration_count));
          }
        }
      } else {
        beersLogUser(log_options, BeersLogType::kError,
                     "Postsolve return status is %d\n", (int)postsolve_status);
        setBeersModelStatusAndClearSolutionAndBasis(
            BeersModelStatus::kPostsolveError);
        return returnFromOptimizeModel(BeersStatus::kError, undo_mods);
      }
    } else {
      this->run_data_.postsolve_time = 0;
    }
  }
  // Cycling can yield model_status_ == BeersModelStatus::kNotset,
  //  assert(model_status_ != BeersModelStatus::kNotset);

  // Unless the model status was determined using the strictly reduced LP, the
  // HiGHS info is valid
  if (!no_incumbent_lp_solution_or_basis) {
    this->callLpKktCheck(this->model_.lp_);
    info_.valid = true;
  }

  double lp_solve_final_time = timer_.read();
  double this_solve_time = lp_solve_final_time - initial_time;
  if (postsolve_iteration_count < 0) {
    beersLogDev(log_options, BeersLogType::kInfo, "Postsolve  : \n");
  } else {
    beersLogDev(log_options, BeersLogType::kInfo,
                "Postsolve  : %" BEERSINT_FORMAT "\n",
                postsolve_iteration_count);
  }
  if (this_solve_time > 0)
    beersLogDev(log_options, BeersLogType::kInfo, "Time           : %8.2f\n",
                this_solve_time);
  if (this_presolve_time > 0)
    beersLogDev(log_options, BeersLogType::kInfo, "Time Pre       : %8.2f\n",
                this_presolve_time);
  if (this_solve_presolved_lp_time > 0)
    beersLogDev(log_options, BeersLogType::kInfo, "Time PreLP     : %8.2f\n",
                this_solve_presolved_lp_time);
  if (this_solve_original_lp_time > 0)
    beersLogDev(log_options, BeersLogType::kInfo, "Time OriginalLP: %8.2f\n",
                this_solve_original_lp_time);
  if (this_solve_time > 0) {
    beersLogDev(log_options, BeersLogType::kInfo, "For LP %16s",
                incumbent_lp.model_name_.c_str());
    double sum_time = 0;
    if (this_presolve_time > 0) {
      sum_time += this_presolve_time;
      BeersInt pct = (100 * this_presolve_time) / this_solve_time;
      beersLogDev(log_options, BeersLogType::kInfo,
                  "    : Presolve %8.2f (%3" BEERSINT_FORMAT "%%)",
                  this_presolve_time, pct);
    }
    if (this_solve_presolved_lp_time > 0) {
      sum_time += this_solve_presolved_lp_time;
      BeersInt pct = (100 * this_solve_presolved_lp_time) / this_solve_time;
      beersLogDev(log_options, BeersLogType::kInfo,
                  "    : Solve presolved LP %8.2f (%3" BEERSINT_FORMAT "%%)",
                  this_solve_presolved_lp_time, pct);
    }
    if (this_postsolve_time > 0) {
      sum_time += this_postsolve_time;
      BeersInt pct = (100 * this_postsolve_time) / this_solve_time;
      beersLogDev(log_options, BeersLogType::kInfo,
                  "    : Postsolve %8.2f (%3" BEERSINT_FORMAT "%%)",
                  this_postsolve_time, pct);
    }
    if (this_solve_original_lp_time > 0) {
      sum_time += this_solve_original_lp_time;
      BeersInt pct = (100 * this_solve_original_lp_time) / this_solve_time;
      beersLogDev(log_options, BeersLogType::kInfo,
                  "    : Solve original LP %8.2f (%3" BEERSINT_FORMAT "%%)",
                  this_solve_original_lp_time, pct);
    }
    beersLogDev(log_options, BeersLogType::kInfo, "\n");
    double rlv_time_difference =
        fabs(sum_time - this_solve_time) / this_solve_time;
    if (rlv_time_difference > 0.1) {
      beersLogDev(options_.log_options, BeersLogType::kInfo,
                  "Strange: Solve time = %g; Sum times = %g: relative "
                  "difference = %g\n",
                  this_solve_time, sum_time, rlv_time_difference);
    }
  }
  // Assess success according to the model status, regardless of
  // whether anything worse has happened earlier
  return_status = beersStatusFromBeersModelStatus(model_status_);
  return returnFromOptimizeModel(return_status, undo_mods);
}

BeersStatus Beers::getFixedLp(BeersLp& lp) const {
  materialiseSimplexAnswer(kBeersSimplexPartPrimal);
  if (!this->model_.lp_.isMip()) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Incumbent model is not a MIP, so cannot form fixed LP\n");
    return BeersStatus::kError;
  }
  if (!this->solution_.value_valid) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Incumbent model does not have a valid solution, so cannot "
                 "form fixed LP\n");
    return BeersStatus::kError;
  }
  lp = this->model_.lp_;
  const std::vector<BeersVarType> integrality = this->model_.lp_.integrality_;
  lp.integrality_.clear();
  BeersInt num_non_conts_fractional = 0;
  double max_fractional = 0;
  for (BeersInt iCol = 0; iCol < this->model_.lp_.num_col_; iCol++) {
    double value = this->solution_.col_value[iCol];
    // Fix integer and semi-integer variables at their
    // value. Semi-continuous variables are fixed at zero if they are
    // closer to zero than their lower bound
    if (integrality[iCol] == BeersVarType::kInteger ||
        integrality[iCol] == BeersVarType::kSemiInteger ||
        (integrality[iCol] == BeersVarType::kSemiContinuous &&
         value < lp.col_lower_[iCol] - value)) {
      double fractional = fractionality(value);
      if (fractional > this->options_.mip_feasibility_tolerance) {
        num_non_conts_fractional++;
        max_fractional = std::max(fractional, max_fractional);
      }
      lp.col_lower_[iCol] = value;
      lp.col_upper_[iCol] = value;
    }
  }
  if (num_non_conts_fractional) {
    beersLogUser(
        options_.log_options, BeersLogType::kWarning,
        "Fixed LP has %d variables fixed at max fractional value of %g\n",
        int(num_non_conts_fractional), max_fractional);
    return BeersStatus::kWarning;
  }
  return BeersStatus::kOk;
}

BeersStatus Beers::getDualRay(bool& has_dual_ray, double* dual_ray_value) {
  has_dual_ray = false;
  return getDualRayInterface(has_dual_ray, dual_ray_value);
}

BeersStatus Beers::getDualRaySparse(bool& has_dual_ray,
                                    HVector& row_ep_buffer) {
  const BeersRayRecord& dual_ray = simplex_->dualRayRecord();
  has_dual_ray = dual_ray.index != kNoRayIndex;
  if (has_dual_ray) simplex_->dualRaySparse(model_.lp_, row_ep_buffer);

  return BeersStatus::kOk;
}

BeersStatus Beers::getDualUnboundednessDirection(
    bool& has_dual_unboundedness_direction,
    double* dual_unboundedness_direction_value) {
  if (dual_unboundedness_direction_value) {
    std::vector<double> dual_ray_value(this->model_.lp_.num_row_);
    BeersStatus status =
        getDualRay(has_dual_unboundedness_direction, dual_ray_value.data());
    if (status != BeersStatus::kOk || !has_dual_unboundedness_direction)
      return BeersStatus::kError;
    std::vector<double> dual_unboundedness_direction;
    this->model_.lp_.a_matrix_.productTransposeQuad(
        dual_unboundedness_direction, dual_ray_value);
    for (BeersInt iCol = 0; iCol < this->model_.lp_.num_col_; iCol++)
      dual_unboundedness_direction_value[iCol] =
          dual_unboundedness_direction[iCol];
  } else {
    return getDualRay(has_dual_unboundedness_direction, nullptr);
  }
  return BeersStatus::kOk;
}

BeersStatus Beers::getPrimalRay(bool& has_primal_ray,
                                double* primal_ray_value) {
  has_primal_ray = false;
  return getPrimalRayInterface(has_primal_ray, primal_ray_value);
}

BeersStatus Beers::getObjectiveBoundScaling(BeersInt& suggested_objective_scale,
                                            BeersInt& suggested_bound_scale) {
  this->logHeader();
  BeersUserScaleData data;
  initialiseUserScaleData(this->options_, data);
  assessExcessiveObjectiveBoundScaling(this->options_.log_options, this->model_,
                                       data);
  suggested_objective_scale = data.suggested_user_objective_scale;
  suggested_bound_scale = data.suggested_user_bound_scale;
  return BeersStatus::kOk;
}

BeersStatus Beers::getDualObjectiveValue(
    double& dual_objective_function_value) const {
  materialiseSimplexAnswer(kBeersSimplexPartSolution);
  bool have_dual_objective_value = computeDualObjectiveValue(
      model_, solution_, dual_objective_function_value);
  return have_dual_objective_value ? BeersStatus::kOk : BeersStatus::kError;
}

bool Beers::hasInvert() const { return simplex_->hasInvert(); }

const BeersInt* Beers::getBasicVariablesArray() const {
  return simplex_->basicIndex();
}

BeersStatus Beers::getBasicVariables(BeersInt* basic_variables) {
  if (basic_variables == NULL) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "getBasicVariables: basic_variables is NULL\n");
    return BeersStatus::kError;
  }
  BeersProfiling profiling;
  const bool already_profiling = this->profiling_;
  if (!already_profiling) this->initializeSingleThreadedProfiling(&profiling);
  BeersStatus status = getBasicVariablesInterface(basic_variables);
  if (!already_profiling) this->clearProfiling();
  return status;
}

BeersStatus Beers::getBasisInverseRowSparse(const BeersInt row,
                                            HVector& row_ep_buffer) {
  simplex_->basisInverseRow(model_.lp_, row, 1, row_ep_buffer);

  return BeersStatus::kOk;
}

BeersStatus Beers::getBasisInverseRow(const BeersInt row, double* row_vector,
                                      BeersInt* row_num_nz,
                                      BeersInt* row_indices) {
  if (row_vector == NULL) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "getBasisInverseRow: row_vector is NULL\n");
    return BeersStatus::kError;
  }
  // row_indices can be NULL - it's the trigger that determines
  // whether they are identified or not
  BeersInt num_row = model_.lp_.num_row_;
  if (row < 0 || row >= num_row) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Row index %" BEERSINT_FORMAT
                 " out of range [0, %" BEERSINT_FORMAT
                 "] in getBasisInverseRow\n",
                 row, num_row - 1);
    return BeersStatus::kError;
  }
  if (!simplex_->hasInvert())
    return invertRequirementError("getBasisInverseRow");
  // The simplex solver's own row, when it answers it
  BeersStatus own_status = BeersStatus::kOk;
  if (row_num_nz == NULL && row_indices == NULL &&
      simplex_->basisInverseRowDense(model_.lp_, row, row_vector, own_status))
    return own_status;
  // Compute a row i of the inverse of the basis matrix by solving B^Tx=e_i
  vector<double> rhs;
  rhs.assign(num_row, 0);
  rhs[row] = 1;
  basisSolveInterface(rhs, row_vector, row_num_nz, row_indices, true);
  return BeersStatus::kOk;
}

BeersStatus Beers::getBasisInverseCol(const BeersInt col, double* col_vector,
                                      BeersInt* col_num_nz,
                                      BeersInt* col_indices) {
  if (col_vector == NULL) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "getBasisInverseCol: col_vector is NULL\n");
    return BeersStatus::kError;
  }
  // col_indices can be NULL - it's the trigger that determines
  // whether they are identified or not
  BeersInt num_row = model_.lp_.num_row_;
  if (col < 0 || col >= num_row) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Column index %" BEERSINT_FORMAT
                 " out of range [0, %" BEERSINT_FORMAT
                 "] in getBasisInverseCol\n",
                 col, num_row - 1);
    return BeersStatus::kError;
  }
  if (!simplex_->hasInvert())
    return invertRequirementError("getBasisInverseCol");
  // Compute a col i of the inverse of the basis matrix by solving Bx=e_i
  vector<double> rhs;
  rhs.assign(num_row, 0);
  rhs[col] = 1;
  basisSolveInterface(rhs, col_vector, col_num_nz, col_indices, false);
  return BeersStatus::kOk;
}

BeersStatus Beers::getBasisSolve(const double* Xrhs, double* solution_vector,
                                 BeersInt* solution_num_nz,
                                 BeersInt* solution_indices) {
  if (Xrhs == NULL) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "getBasisSolve: Xrhs is NULL\n");
    return BeersStatus::kError;
  }
  if (solution_vector == NULL) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "getBasisSolve: solution_vector is NULL\n");
    return BeersStatus::kError;
  }
  // solution_indices can be NULL - it's the trigger that determines
  // whether they are identified or not
  if (!simplex_->hasInvert())
    return invertRequirementError("getBasisSolve");
  BeersInt num_row = model_.lp_.num_row_;
  vector<double> rhs;
  rhs.assign(num_row, 0);
  for (BeersInt row = 0; row < num_row; row++) rhs[row] = Xrhs[row];
  basisSolveInterface(rhs, solution_vector, solution_num_nz, solution_indices,
                      false);
  return BeersStatus::kOk;
}

BeersStatus Beers::getBasisTransposeSolve(const double* Xrhs,
                                          double* solution_vector,
                                          BeersInt* solution_num_nz,
                                          BeersInt* solution_indices) {
  if (Xrhs == NULL) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "getBasisTransposeSolve: Xrhs is NULL\n");
    return BeersStatus::kError;
  }
  if (solution_vector == NULL) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "getBasisTransposeSolve: solution_vector is NULL\n");
    return BeersStatus::kError;
  }
  // solution_indices can be NULL - it's the trigger that determines
  // whether they are identified or not
  if (!simplex_->hasInvert())
    return invertRequirementError("getBasisTransposeSolve");
  BeersInt num_row = model_.lp_.num_row_;
  vector<double> rhs;
  rhs.assign(num_row, 0);
  for (BeersInt row = 0; row < num_row; row++) rhs[row] = Xrhs[row];
  basisSolveInterface(rhs, solution_vector, solution_num_nz, solution_indices,
                      true);
  return BeersStatus::kOk;
}

BeersStatus Beers::getReducedRow(const BeersInt row, double* row_vector,
                                 BeersInt* row_num_nz, BeersInt* row_indices,
                                 const double* pass_basis_inverse_row_vector) {
  BeersLp& lp = model_.lp_;
  // Ensure that the LP is column-wise
  lp.ensureColwise();
  if (row_vector == NULL) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "getReducedRow: row_vector is NULL\n");
    return BeersStatus::kError;
  }
  // row_indices can be NULL - it's the trigger that determines
  // whether they are identified or not pass_basis_inverse_row_vector
  // NULL - it's the trigger to determine whether it's computed or not
  if (row < 0 || row >= lp.num_row_) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Row index %" BEERSINT_FORMAT
                 " out of range [0, %" BEERSINT_FORMAT "] in getReducedRow\n",
                 row, lp.num_row_ - 1);
    return BeersStatus::kError;
  }
  if (!simplex_->hasInvert())
    return invertRequirementError("getReducedRow");
  // The simplex solver's own row, when it answers it
  BeersStatus own_status = BeersStatus::kOk;
  if (simplex_->reducedRow(lp, row, pass_basis_inverse_row_vector, row_vector,
                           row_num_nz, row_indices, own_status))
    return own_status;
  BeersInt num_row = lp.num_row_;
  vector<double> basis_inverse_row;
  double* basis_inverse_row_vector = (double*)pass_basis_inverse_row_vector;
  if (basis_inverse_row_vector == NULL) {
    vector<double> rhs;
    vector<BeersInt> col_indices;
    rhs.assign(num_row, 0);
    rhs[row] = 1;
    basis_inverse_row.resize(num_row, 0);
    // Form B^{-T}e_{row}
    basisSolveInterface(rhs, basis_inverse_row.data(), NULL, NULL, true);
    basis_inverse_row_vector = basis_inverse_row.data();
  }
  bool return_indices = row_num_nz != NULL;
  if (return_indices) *row_num_nz = 0;
  for (BeersInt col = 0; col < lp.num_col_; col++) {
    double value = 0;
    for (BeersInt el = lp.a_matrix_.start_[col];
         el < lp.a_matrix_.start_[col + 1]; el++) {
      BeersInt row = lp.a_matrix_.index_[el];
      value += lp.a_matrix_.value_[el] * basis_inverse_row_vector[row];
    }
    row_vector[col] = 0;
    if (fabs(value) > kBeersTiny) {
      if (return_indices) row_indices[(*row_num_nz)++] = col;
      row_vector[col] = value;
    }
  }
  return BeersStatus::kOk;
}

BeersStatus Beers::getReducedColumn(const BeersInt col, double* col_vector,
                                    BeersInt* col_num_nz,
                                    BeersInt* col_indices) {
  BeersLp& lp = model_.lp_;
  // Ensure that the LP is column-wise
  lp.ensureColwise();
  if (col_vector == NULL) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "getReducedColumn: col_vector is NULL\n");
    return BeersStatus::kError;
  }
  // col_indices can be NULL - it's the trigger that determines
  // whether they are identified or not
  if (col < 0 || col >= lp.num_col_) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Column index %" BEERSINT_FORMAT
                 " out of range [0, %" BEERSINT_FORMAT
                 "] in getReducedColumn\n",
                 col, lp.num_col_ - 1);
    return BeersStatus::kError;
  }
  if (!simplex_->hasInvert())
    return invertRequirementError("getReducedColumn");
  // The simplex solver's own column, when it answers it
  BeersStatus own_status = BeersStatus::kOk;
  if (simplex_->reducedColumn(lp, col, col_vector, col_num_nz, col_indices,
                              own_status))
    return own_status;
  BeersInt num_row = lp.num_row_;
  vector<double> rhs;
  rhs.assign(num_row, 0);
  for (BeersInt el = lp.a_matrix_.start_[col];
       el < lp.a_matrix_.start_[col + 1]; el++)
    rhs[lp.a_matrix_.index_[el]] = lp.a_matrix_.value_[el];
  basisSolveInterface(rhs, col_vector, col_num_nz, col_indices, false);
  return BeersStatus::kOk;
}

BeersStatus Beers::getKappa(double& kappa, const bool exact,
                            const bool report) const {
  if (!simplex_->hasInvert())
    return invertRequirementError("getKappa");
  kappa = simplex_->basisCondition(this->model_.lp_, exact, report);
  return BeersStatus::kOk;
}

BeersStatus Beers::setSolution(const BeersSolution& solution) {
  materialiseSimplexAnswer(kBeersSimplexPartAll);
  BeersStatus return_status = BeersStatus::kOk;
  // Determine whether a new solution will be defined. If so,
  // the old solution and any basis are cleared
  const bool new_primal_solution =
      model_.lp_.num_col_ > 0 &&
      solution.col_value.size() >= static_cast<size_t>(model_.lp_.num_col_);
  const bool new_dual_solution =
      model_.lp_.num_row_ > 0 &&
      solution.row_dual.size() >= static_cast<size_t>(model_.lp_.num_row_);
  const bool new_solution = new_primal_solution || new_dual_solution;

  if (new_solution) {
    invalidateSolverData();
  } else {
    // Solution is rejected, so give a logging message and error
    // return
    beersLogUser(
        options_.log_options, BeersLogType::kError,
        "setSolution: User solution is rejected due to mismatch between "
        "size of col_value and row_dual vectors (%d, %d) and number "
        "of columns and rows in the model (%d, %d)\n",
        int(solution.col_value.size()), int(solution.row_dual.size()),
        int(model_.lp_.num_col_), int(model_.lp_.num_row_));
    return_status = BeersStatus::kError;
  }

  if (new_primal_solution) {
    solution_.col_value = solution.col_value;
    if (model_.lp_.num_row_ > 0) {
      // Worth computing the row values
      solution_.row_value.resize(model_.lp_.num_row_);
      // Matrix must be column-wise
      model_.lp_.a_matrix_.ensureColwise();
      return_status = interpretCallStatus(
          options_.log_options, calculateRowValuesQuad(model_.lp_, solution_),
          return_status, "calculateRowValuesQuad");
      if (return_status == BeersStatus::kError) return return_status;
    }
    solution_.value_valid = true;
  }
  if (new_dual_solution) {
    solution_.row_dual = solution.row_dual;
    if (model_.lp_.num_col_ > 0) {
      // Worth computing the column duals
      solution_.col_dual.resize(model_.lp_.num_col_);
      // Matrix must be column-wise
      model_.lp_.a_matrix_.ensureColwise();
      return_status = interpretCallStatus(
          options_.log_options, calculateColDualsQuad(model_.lp_, solution_),
          return_status, "calculateColDuals");
      if (return_status == BeersStatus::kError) return return_status;
    }
    solution_.dual_valid = true;
  }
  return returnFromBeers(return_status);
}

BeersStatus Beers::getColOrRowName(const BeersLp& lp, const bool is_col,
                                   const BeersInt index,
                                   std::string& name) const {
  BeersInt num_index = is_col ? lp.num_col_ : lp.num_row_;
  if (index < 0 || index >= num_index) {
    beersLogUser(this->options_.log_options, BeersLogType::kError,
                 "Index %d for %s name is outside the range [0, "
                 "num_%s = %d)\n",
                 int(index), is_col ? "column" : "row", is_col ? "col" : "row",
                 int(num_index));
    return BeersStatus::kError;
  }
  const BeersInt num_index_name =
      is_col ? lp.col_names_.size() : lp.row_names_.size();
  if (index >= num_index_name) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Index %d for %s name is outside the range [0, "
                 "num_%s_name = %d)\n",
                 int(index), is_col ? "column" : "row", is_col ? "col" : "row",
                 int(num_index_name));
    return BeersStatus::kError;
  }
  name = is_col ? lp.col_names_[index] : lp.row_names_[index];
  return BeersStatus::kOk;
}

BeersStatus Beers::setSolution(const BeersInt num_entries,
                               const BeersInt* index, const double* value) {
  BeersStatus return_status = BeersStatus::kOk;
  if (model_.lp_.num_col_ == 0) return return_status;
  // Warn about duplicates in index
  BeersInt num_duplicates = 0;
  std::vector<bool> is_set;
  is_set.assign(model_.lp_.num_col_, false);
  for (BeersInt iX = 0; iX < num_entries; iX++) {
    BeersInt iCol = index[iX];
    if (iCol < 0 || iCol >= model_.lp_.num_col_) {
      beersLogUser(options_.log_options, BeersLogType::kError,
                   "setSolution: User solution index %d has value %d out of "
                   "range [0, %d)\n",
                   int(iX), int(iCol), int(model_.lp_.num_col_));
      return BeersStatus::kError;
    } else if (value[iX] < model_.lp_.col_lower_[iCol] -
                               options_.primal_feasibility_tolerance ||
               model_.lp_.col_upper_[iCol] +
                       options_.primal_feasibility_tolerance <
                   value[iX]) {
      beersLogUser(options_.log_options, BeersLogType::kError,
                   "setSolution: User solution value %d of %g is infeasible "
                   "for bounds [%g, %g]\n",
                   int(iX), value[iX], model_.lp_.col_lower_[iCol],
                   model_.lp_.col_upper_[iCol]);
      return BeersStatus::kError;
    }
    if (is_set[iCol]) num_duplicates++;
    is_set[iCol] = true;
  }
  if (num_duplicates > 0) {
    beersLogUser(options_.log_options, BeersLogType::kWarning,
                 "setSolution: User set of indices has %d duplicate%s: last "
                 "value used\n",
                 int(num_duplicates), num_duplicates == 1 ? "" : "s");
    return_status = BeersStatus::kWarning;
  }

  // Clear the solution, indicate the values not determined by the
  // user, and insert the values determined by the user
  BeersSolution new_solution;
  new_solution.col_value.assign(model_.lp_.num_col_, kBeersUndefined);
  for (BeersInt iX = 0; iX < num_entries; iX++) {
    BeersInt iCol = index[iX];
    new_solution.col_value[iCol] = value[iX];
  }
  return interpretCallStatus(options_.log_options, setSolution(new_solution),
                             return_status, "setSolution");
}

BeersStatus Beers::setCallback(BeersCallbackFunctionType user_callback,
                               void* user_callback_data) {
  this->callback_.clear();
  this->callback_.user_callback = user_callback;
  this->callback_.user_callback_data = user_callback_data;

  options_.log_options.user_callback = this->callback_.user_callback;
  options_.log_options.user_callback_data = this->callback_.user_callback_data;
  options_.log_options.user_callback_active = false;
  return BeersStatus::kOk;
}

BeersStatus Beers::setCallback(BeersCCallbackType c_callback,
                               void* user_callback_data) {
  this->callback_.clear();
  this->callback_.user_callback = [c_callback](
                                      int a, const std::string& b,
                                      const BeersCallbackOutput* cb_out,
                                      BeersCallbackInput* cb_in, void* e) {
    BeersCallbackDataOut cc_out = static_cast<BeersCallbackDataOut>(*cb_out);
    BeersCallbackDataIn cc_in;
    if (cb_in) cc_in = static_cast<BeersCallbackDataIn>(*cb_in);
    c_callback(a, b.c_str(), &cc_out, &cc_in, e);
    if (cb_in) *cb_in = cc_in;  // copy the data in
  };
  this->callback_.user_callback_data = user_callback_data;

  options_.log_options.user_callback = this->callback_.user_callback;
  options_.log_options.user_callback_data = this->callback_.user_callback_data;
  options_.log_options.user_callback_active = false;
  return BeersStatus::kOk;
}

BeersStatus Beers::startCallback(const int callback_type) {
  const bool callback_type_ok =
      callback_type >= kCallbackMin && callback_type <= kCallbackMax;
  assert(callback_type_ok);
  if (!callback_type_ok) return BeersStatus::kError;
  if (!this->callback_.user_callback) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Cannot start callback when user_callback not defined\n");
    return BeersStatus::kError;
  }
  assert(int(this->callback_.active.size()) == kNumCallbackType);
  this->callback_.active[callback_type] = true;
  // Possibly modify the logging callback activity
  if (callback_type == kCallbackLogging)
    options_.log_options.user_callback_active = true;
  return BeersStatus::kOk;
}

BeersStatus Beers::startCallback(const BeersCallbackType callback_type) {
  const bool callback_type_ok =
      callback_type >= kCallbackMin && callback_type <= kCallbackMax;
  assert(callback_type_ok);
  if (!callback_type_ok) return BeersStatus::kError;
  if (!this->callback_.user_callback) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Cannot start callback when user_callback not defined\n");
    return BeersStatus::kError;
  }
  assert(int(this->callback_.active.size()) == kNumCallbackType);
  this->callback_.active[callback_type] = true;
  // Possibly modify the logging callback activity
  if (callback_type == kCallbackLogging)
    options_.log_options.user_callback_active = true;
  return BeersStatus::kOk;
}

BeersStatus Beers::stopCallback(const int callback_type) {
  const bool callback_type_ok =
      callback_type >= kCallbackMin && callback_type <= kCallbackMax;
  assert(callback_type_ok);
  if (!callback_type_ok) return BeersStatus::kError;
  if (!this->callback_.user_callback) {
    beersLogUser(options_.log_options, BeersLogType::kWarning,
                 "Cannot stop callback when user_callback not defined\n");
    return BeersStatus::kWarning;
  }
  assert(int(this->callback_.active.size()) == kNumCallbackType);
  this->callback_.active[callback_type] = false;
  // Possibly modify the logging callback activity
  if (callback_type == kCallbackLogging)
    options_.log_options.user_callback_active = false;
  return BeersStatus::kOk;
}

BeersStatus Beers::stopCallback(const BeersCallbackType callback_type) {
  const bool callback_type_ok =
      callback_type >= kCallbackMin && callback_type <= kCallbackMax;
  assert(callback_type_ok);
  if (!callback_type_ok) return BeersStatus::kError;
  if (!this->callback_.user_callback) {
    beersLogUser(options_.log_options, BeersLogType::kWarning,
                 "Cannot stop callback when user_callback not defined\n");
    return BeersStatus::kWarning;
  }
  assert(int(this->callback_.active.size()) == kNumCallbackType);
  this->callback_.active[callback_type] = false;
  // Possibly modify the logging callback activity
  if (callback_type == kCallbackLogging)
    options_.log_options.user_callback_active = false;
  return BeersStatus::kOk;
}

BeersStatus Beers::setBasis(const BeersBasis& basis,
                            const std::string& origin) {
  if (basis.alien) {
    // An alien basis needs to be checked properly, since it may be
    // singular, or even incomplete.
    if (model_.lp_.num_row_ == 0) {
      // Special case where there are no rows, so no singularity
      // issues. All columns with basic status must be set nonbasic
      materialiseSimplexAnswer(kBeersSimplexPartBasis);
      for (BeersInt iCol = 0; iCol < model_.lp_.num_col_; iCol++)
        basis_.col_status[iCol] =
            basis.col_status[iCol] == BeersBasisStatus::kBasic
                ? BeersBasisStatus::kNonbasic
                : basis.col_status[iCol];
      basis_.alien = false;
    } else {
      // Check whether a new basis can be defined
      if (!isBasisRightSize(model_.lp_, basis)) {
        beersLogUser(
            options_.log_options, BeersLogType::kError,
            "setBasis: User basis is rejected due to mismatch between "
            "size of column and row status vectors (%d, %d) and number "
            "of columns and rows in the model (%d, %d)\n",
            int(basis_.col_status.size()), int(basis_.row_status.size()),
            int(model_.lp_.num_col_), int(model_.lp_.num_row_));
        return BeersStatus::kError;
      }
      BeersBasis modifiable_basis = basis;
      modifiable_basis.was_alien = true;
      // May not have profiling set up - if Beers::setBasis is called
      // before Beers::run, so have to do it here, and has to be
      // single-threaded
      BeersProfiling profiling;
      const bool already_profiling = this->profiling_;
      if (!already_profiling)
        this->initializeSingleThreadedProfiling(&profiling);
      selectSimplexSolver();
      BeersLpSolverObject solver_object(model_.lp_, modifiable_basis, solution_,
                                        info_, ekk_instance_, *simplex_,
                                        callback_, options_, timer_);
      solver_object.setProfiling(this->profiling_);
      BeersStatus return_status =
          simplex_->formBasisAndFactor(solver_object, false);
      if (!already_profiling) this->clearProfiling();
      if (return_status != BeersStatus::kOk) return BeersStatus::kError;
      // Update the HiGHS basis
      dropSimplexAnswer(kBeersSimplexPartBasis);
      basis_ = std::move(modifiable_basis);
    }
  } else {
    // Check the user-supplied basis
    if (!isBasisConsistent(model_.lp_, basis)) {
      beersLogUser(options_.log_options, BeersLogType::kError,
                   "setBasis: invalid basis\n");
      return BeersStatus::kError;
    }
    // Update the HiGHS basis
    dropSimplexAnswer(kBeersSimplexPartBasis);
    basis_ = basis;
  }
  basis_.valid = true;
  basis_.useful = true;
  if (origin != "") basis_.debug_origin_name = origin;
  assert(basis_.debug_origin_name != "");
  assert(!basis_.alien);
  if (basis_.was_alien) {
    beersLogDev(
        options_.log_options, BeersLogType::kInfo,
        "Highs::setBasis Was alien = %-5s; Id = %9d; UpdateCount = %4d; Origin "
        "(%s)\n",
        beersBoolToString(basis_.was_alien).c_str(), (int)basis_.debug_id,
        (int)basis_.debug_update_count, basis_.debug_origin_name.c_str());
  }

  // Follow implications of a new HiGHS basis
  newBeersBasis();
  // Can't use returnFromBeers since...
  return BeersStatus::kOk;
}

BeersStatus Beers::setBasis() {
  // Invalidate the basis for HiGHS
  //
  // Don't set to logical basis since that causes presolve to be
  // skipped
  this->invalidateBasis();
  // Follow implications of a new HiGHS basis
  newBeersBasis();
  // Can't use returnFromBeers since...
  return BeersStatus::kOk;
}

BeersStatus Beers::putIterate() {
  // Check that there is a simplex iterate to put
  if (!simplex_->hasIterateToPut()) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "putIterate: no simplex iterate to put\n");
    return BeersStatus::kError;
  }
  simplex_->putIterate();
  return returnFromBeers(BeersStatus::kOk);
}

BeersStatus Beers::getIterate() {
  // Check that there is a simplex iterate to get
  if (!simplex_->hasIterateToGet()) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "getIterate: no simplex iterate to get\n");
    return BeersStatus::kError;
  }
  // Get the iterate and the corresponding HiGHS basis (which replaces a
  // pending one; the simplex solver may hold the new one back)
  dropSimplexAnswer(kBeersSimplexPartBasis);
  BeersStatus call_status = simplex_->getIterate(model_.lp_, basis_);
  if (call_status != BeersStatus::kOk) return call_status;
  // Clear everything else
  invalidateModelStatusSolutionAndInfo();
  return returnFromBeers(BeersStatus::kOk);
}

BeersStatus Beers::addCol(const double cost, const double lower_bound,
                          const double upper_bound, const BeersInt num_new_nz,
                          const BeersInt* indices, const double* values) {
  this->logHeader();
  BeersInt starts = 0;
  return addCols(1, &cost, &lower_bound, &upper_bound, num_new_nz, &starts,
                 indices, values);
}

BeersStatus Beers::addCols(const BeersInt num_new_col, const double* costs,
                           const double* lower_bounds,
                           const double* upper_bounds,
                           const BeersInt num_new_nz, const BeersInt* starts,
                           const BeersInt* indices, const double* values) {
  this->logHeader();
  BeersStatus return_status = BeersStatus::kOk;
  clearDerivedModelProperties();
  return_status = interpretCallStatus(
      options_.log_options,
      addColsInterface(num_new_col, costs, lower_bounds, upper_bounds,
                       num_new_nz, starts, indices, values),
      return_status, "addCols");
  if (return_status == BeersStatus::kError) return BeersStatus::kError;
  return returnFromBeers(return_status);
}

BeersStatus Beers::addVars(const BeersInt num_new_var, const double* lower,
                           const double* upper) {
  this->logHeader();
  BeersStatus return_status = BeersStatus::kOk;
  // Avoid touching entry [0] of a vector of size 0
  if (num_new_var <= 0) return returnFromBeers(return_status);
  std::vector<double> cost;
  cost.assign(num_new_var, 0);
  return addCols(num_new_var, cost.data(), lower, upper, 0, nullptr, nullptr,
                 nullptr);
}

BeersStatus Beers::addRow(const double lower_bound, const double upper_bound,
                          const BeersInt num_new_nz, const BeersInt* indices,
                          const double* values) {
  this->logHeader();
  BeersInt starts = 0;
  return addRows(1, &lower_bound, &upper_bound, num_new_nz, &starts, indices,
                 values);
}

BeersStatus Beers::addRows(const BeersInt num_new_row,
                           const double* lower_bounds,
                           const double* upper_bounds,
                           const BeersInt num_new_nz, const BeersInt* starts,
                           const BeersInt* indices, const double* values) {
  this->logHeader();
  BeersStatus return_status = BeersStatus::kOk;
  clearDerivedModelProperties();
  return_status = interpretCallStatus(
      options_.log_options,
      addRowsInterface(num_new_row, lower_bounds, upper_bounds, num_new_nz,
                       starts, indices, values),
      return_status, "addRows");
  if (return_status == BeersStatus::kError) return BeersStatus::kError;
  return returnFromBeers(return_status);
}

BeersStatus Beers::changeObjectiveSense(const ObjSense sense) {
  if ((sense == ObjSense::kMinimize) !=
      (model_.lp_.sense_ == ObjSense::kMinimize)) {
    model_.lp_.sense_ = sense;
    simplexLpRewritten();
    // Nontrivial change
    clearDerivedModelProperties();
    invalidateModelStatusSolutionAndInfo();
  }
  return returnFromBeers(BeersStatus::kOk);
}

BeersStatus Beers::changeObjectiveOffset(const double offset) {
  // Update the objective value
  info_.objective_function_value += (offset - model_.lp_.offset_);
  model_.lp_.offset_ = offset;
  simplexLpRewritten();
  presolved_model_.lp_.offset_ += offset;
  return returnFromBeers(BeersStatus::kOk);
}

BeersStatus Beers::changeColIntegrality(const BeersInt col,
                                        const BeersVarType integrality) {
  return changeColsIntegrality(1, &col, &integrality);
}

BeersStatus Beers::changeColsIntegrality(const BeersInt from_col,
                                         const BeersInt to_col,
                                         const BeersVarType* integrality) {
  clearPresolve();
  BeersIndexCollection index_collection;
  const BeersInt create_error =
      create(index_collection, from_col, to_col, model_.lp_.num_col_);
  if (create_error) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Interval [%d, %d] supplied to Highs::changeColsIntegrality "
                 "is out of range [0, %d)\n",
                 int(from_col), int(to_col), int(model_.lp_.num_col_));
    return BeersStatus::kError;
  }
  BeersStatus call_status =
      changeIntegralityInterface(index_collection, integrality);
  BeersStatus return_status = BeersStatus::kOk;
  return_status = interpretCallStatus(options_.log_options, call_status,
                                      return_status, "changeIntegrality");
  if (return_status == BeersStatus::kError) return BeersStatus::kError;
  return returnFromBeers(return_status);
}

static BeersStatus analyseSetCreateError(BeersLogOptions log_options,
                                         const std::string& method,
                                         const BeersInt create_error,
                                         const bool ordered,
                                         const BeersInt num_set_entries,
                                         const BeersInt* set,
                                         const BeersInt dimension) {
  if (create_error == kIndexCollectionCreateIllegalSetSize) {
    beersLogUser(log_options, BeersLogType::kError,
                 "Set supplied to Highs::%s has illegal size of %d\n",
                 method.c_str(), int(num_set_entries));
  } else if (create_error == kIndexCollectionCreateIllegalSetOrder) {
    if (ordered) {
      // Creating an index_collection data structure for the set
      // includes a test that the indices increase strictly. If this
      // is not the case then, since an increasing set was created
      // locally, it must contain duplicate entries. return with an
      // error
      beersLogUser(log_options, BeersLogType::kError,
                   "Set supplied to Highs::%s contains duplicate entries\n",
                   method.c_str());
    } else {
      beersLogUser(log_options, BeersLogType::kError,
                   "Set supplied to Highs::%s not ordered\n", method.c_str());
    }
  } else if (create_error < 0) {
    BeersInt illegal_set_index = -1 - create_error;
    BeersInt illegal_set_entry = set[illegal_set_index];
    beersLogUser(
        log_options, BeersLogType::kError,
        "Set supplied to Highs::%s has entry %d of %d out of range [0, %d)\n",
        method.c_str(), int(illegal_set_index), int(illegal_set_entry),
        int(dimension));
  }
  assert(create_error != kIndexCollectionCreateIllegalSetDimension);
  return BeersStatus::kError;
}

BeersStatus Beers::changeColsIntegrality(const BeersInt num_set_entries,
                                         const BeersInt* set,
                                         const BeersVarType* integrality) {
  if (num_set_entries == 0) return BeersStatus::kOk;
  clearPresolve();
  // Ensure that the set and data are in ascending order
  std::vector<BeersVarType> local_integrality{integrality,
                                              integrality + num_set_entries};
  std::vector<BeersInt> local_set{set, set + num_set_entries};
  sortSetData(num_set_entries, local_set, integrality,
              local_integrality.data());
  BeersIndexCollection index_collection;
  const BeersInt create_error = create(index_collection, num_set_entries,
                                       local_set.data(), model_.lp_.num_col_);
  if (create_error)
    return analyseSetCreateError(options_.log_options, "changeColsIntegrality",
                                 create_error, true, num_set_entries,
                                 local_set.data(), model_.lp_.num_col_);
  BeersStatus call_status =
      changeIntegralityInterface(index_collection, local_integrality.data());
  BeersStatus return_status = BeersStatus::kOk;
  return_status = interpretCallStatus(options_.log_options, call_status,
                                      return_status, "changeIntegrality");
  if (return_status == BeersStatus::kError) return BeersStatus::kError;
  return returnFromBeers(return_status);
}

BeersStatus Beers::changeColsIntegrality(const BeersInt* mask,
                                         const BeersVarType* integrality) {
  clearPresolve();
  BeersIndexCollection index_collection;
  const bool create_error = create(index_collection, mask, model_.lp_.num_col_);
  assert(!create_error);
  (void)create_error;
  BeersStatus call_status =
      changeIntegralityInterface(index_collection, integrality);
  BeersStatus return_status = BeersStatus::kOk;
  return_status = interpretCallStatus(options_.log_options, call_status,
                                      return_status, "changeIntegrality");
  if (return_status == BeersStatus::kError) return BeersStatus::kError;
  return returnFromBeers(return_status);
}

BeersStatus Beers::changeColCost(const BeersInt col, const double cost) {
  return changeColsCost(1, &col, &cost);
}

BeersStatus Beers::changeColsCost(const BeersInt from_col,
                                  const BeersInt to_col, const double* cost) {
  clearDerivedModelProperties();
  BeersIndexCollection index_collection;
  const BeersInt create_error =
      create(index_collection, from_col, to_col, model_.lp_.num_col_);
  if (create_error) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Interval [%d, %d] supplied to Highs::changeColsCost is out "
                 "of range [0, %d)\n",
                 int(from_col), int(to_col), int(model_.lp_.num_col_));
    return BeersStatus::kError;
  }
  BeersStatus call_status = changeCostsInterface(index_collection, cost);
  BeersStatus return_status = BeersStatus::kOk;
  return_status = interpretCallStatus(options_.log_options, call_status,
                                      return_status, "changeCosts");
  if (return_status == BeersStatus::kError) return BeersStatus::kError;
  return returnFromBeers(return_status);
}

BeersStatus Beers::changeColsCost(const BeersInt num_set_entries,
                                  const BeersInt* set, const double* cost) {
  if (num_set_entries == 0) return BeersStatus::kOk;
  // Check for NULL data in "set" version of changeColsCost since
  // values are sorted with set
  if (doubleUserDataNotNull(options_.log_options, cost, "column costs"))
    return BeersStatus::kError;
  clearDerivedModelProperties();
  // Ensure that the set and data are in ascending order
  std::vector<double> local_cost{cost, cost + num_set_entries};
  std::vector<BeersInt> local_set{set, set + num_set_entries};
  sortSetData(num_set_entries, local_set, cost, NULL, NULL, local_cost.data(),
              NULL, NULL);
  BeersIndexCollection index_collection;
  const BeersInt create_error = create(index_collection, num_set_entries,
                                       local_set.data(), model_.lp_.num_col_);
  if (create_error)
    return analyseSetCreateError(options_.log_options, "changeColsCost",
                                 create_error, true, num_set_entries,
                                 local_set.data(), model_.lp_.num_col_);
  BeersStatus call_status =
      changeCostsInterface(index_collection, local_cost.data(), set);
  BeersStatus return_status = BeersStatus::kOk;
  return_status = interpretCallStatus(options_.log_options, call_status,
                                      return_status, "changeCosts");
  if (return_status == BeersStatus::kError) return BeersStatus::kError;
  return returnFromBeers(return_status);
}

BeersStatus Beers::changeColsCost(const BeersInt* mask, const double* cost) {
  clearDerivedModelProperties();
  BeersIndexCollection index_collection;
  const bool create_error = create(index_collection, mask, model_.lp_.num_col_);
  assert(!create_error);
  (void)create_error;
  BeersStatus call_status = changeCostsInterface(index_collection, cost);
  BeersStatus return_status = BeersStatus::kOk;
  return_status = interpretCallStatus(options_.log_options, call_status,
                                      return_status, "changeCosts");
  if (return_status == BeersStatus::kError) return BeersStatus::kError;
  return returnFromBeers(return_status);
}

BeersStatus Beers::changeColBounds(const BeersInt col, const double lower,
                                   const double upper) {
  return changeColsBounds(1, &col, &lower, &upper);
}

BeersStatus Beers::changeColsBounds(const BeersInt from_col,
                                    const BeersInt to_col, const double* lower,
                                    const double* upper) {
  clearDerivedModelProperties();
  BeersIndexCollection index_collection;
  const BeersInt create_error =
      create(index_collection, from_col, to_col, model_.lp_.num_col_);
  if (create_error) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Interval [%d, %d] supplied to Highs::changeColsBounds is out "
                 "of range [0, %d)\n",
                 int(from_col), int(to_col), int(model_.lp_.num_col_));
    return BeersStatus::kError;
  }
  BeersStatus call_status =
      changeColBoundsInterface(index_collection, lower, upper);
  BeersStatus return_status = BeersStatus::kOk;
  return_status = interpretCallStatus(options_.log_options, call_status,
                                      return_status, "changeColBounds");
  if (return_status == BeersStatus::kError) return BeersStatus::kError;
  return returnFromBeers(return_status);
}

BeersStatus Beers::changeColsBounds(const BeersInt num_set_entries,
                                    const BeersInt* set, const double* lower,
                                    const double* upper) {
  if (num_set_entries == 0) return BeersStatus::kOk;
  // Check for NULL data in "set" version of changeColsBounds since
  // values are sorted with set
  bool null_data = false;
  null_data = doubleUserDataNotNull(options_.log_options, lower,
                                    "column lower bounds") ||
              null_data;
  null_data = doubleUserDataNotNull(options_.log_options, upper,
                                    "column upper bounds") ||
              null_data;
  if (null_data) return BeersStatus::kError;
  clearDerivedModelProperties();
  // Ensure that the set and data are in ascending order
  std::vector<double> local_lower{lower, lower + num_set_entries};
  std::vector<double> local_upper{upper, upper + num_set_entries};
  std::vector<BeersInt> local_set{set, set + num_set_entries};
  sortSetData(num_set_entries, local_set, lower, upper, NULL,
              local_lower.data(), local_upper.data(), NULL);
  BeersIndexCollection index_collection;
  const BeersInt create_error = create(index_collection, num_set_entries,
                                       local_set.data(), model_.lp_.num_col_);
  if (create_error)
    return analyseSetCreateError(options_.log_options, "changeColsBounds",
                                 create_error, true, num_set_entries,
                                 local_set.data(), model_.lp_.num_col_);
  BeersStatus call_status = changeColBoundsInterface(
      index_collection, local_lower.data(), local_upper.data(), set);
  BeersStatus return_status = BeersStatus::kOk;
  return_status = interpretCallStatus(options_.log_options, call_status,
                                      return_status, "changeColBounds");
  if (return_status == BeersStatus::kError) return BeersStatus::kError;
  return returnFromBeers(return_status);
}

BeersStatus Beers::changeColsBounds(const BeersInt* mask, const double* lower,
                                    const double* upper) {
  clearDerivedModelProperties();
  BeersIndexCollection index_collection;
  const bool create_error = create(index_collection, mask, model_.lp_.num_col_);
  assert(!create_error);
  (void)create_error;
  BeersStatus call_status =
      changeColBoundsInterface(index_collection, lower, upper);
  BeersStatus return_status = BeersStatus::kOk;
  return_status = interpretCallStatus(options_.log_options, call_status,
                                      return_status, "changeColBounds");
  if (return_status == BeersStatus::kError) return BeersStatus::kError;
  return returnFromBeers(return_status);
}

BeersStatus Beers::changeRowBounds(const BeersInt row, const double lower,
                                   const double upper) {
  return changeRowsBounds(1, &row, &lower, &upper);
}

BeersStatus Beers::changeRowsBounds(const BeersInt from_row,
                                    const BeersInt to_row, const double* lower,
                                    const double* upper) {
  clearDerivedModelProperties();
  BeersIndexCollection index_collection;
  const BeersInt create_error =
      create(index_collection, from_row, to_row, model_.lp_.num_row_);
  if (create_error) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Interval [%d, %d] supplied to Highs::changeRowsBounds is out "
                 "of range [0, %d)\n",
                 int(from_row), int(to_row), int(model_.lp_.num_row_));
    return BeersStatus::kError;
  }
  BeersStatus call_status =
      changeRowBoundsInterface(index_collection, lower, upper);
  BeersStatus return_status = BeersStatus::kOk;
  return_status = interpretCallStatus(options_.log_options, call_status,
                                      return_status, "changeRowBounds");
  if (return_status == BeersStatus::kError) return BeersStatus::kError;
  return returnFromBeers(return_status);
}

BeersStatus Beers::changeRowsBounds(const BeersInt num_set_entries,
                                    const BeersInt* set, const double* lower,
                                    const double* upper) {
  if (num_set_entries == 0) return BeersStatus::kOk;
  // Check for NULL data in "set" version of changeRowsBounds since
  // values are sorted with set
  bool null_data = false;
  null_data =
      doubleUserDataNotNull(options_.log_options, lower, "row lower bounds") ||
      null_data;
  null_data =
      doubleUserDataNotNull(options_.log_options, upper, "row upper bounds") ||
      null_data;
  if (null_data) return BeersStatus::kError;
  clearDerivedModelProperties();
  // Ensure that the set and data are in ascending order
  std::vector<double> local_lower{lower, lower + num_set_entries};
  std::vector<double> local_upper{upper, upper + num_set_entries};
  std::vector<BeersInt> local_set{set, set + num_set_entries};
  sortSetData(num_set_entries, local_set, lower, upper, NULL,
              local_lower.data(), local_upper.data(), NULL);
  BeersIndexCollection index_collection;
  const BeersInt create_error = create(index_collection, num_set_entries,
                                       local_set.data(), model_.lp_.num_row_);
  if (create_error)
    return analyseSetCreateError(options_.log_options, "changeRowsBounds",
                                 create_error, true, num_set_entries,
                                 local_set.data(), model_.lp_.num_row_);
  BeersStatus call_status = changeRowBoundsInterface(
      index_collection, local_lower.data(), local_upper.data(), set);
  BeersStatus return_status = BeersStatus::kOk;
  return_status = interpretCallStatus(options_.log_options, call_status,
                                      return_status, "changeRowBounds");
  if (return_status == BeersStatus::kError) return BeersStatus::kError;
  return returnFromBeers(return_status);
}

BeersStatus Beers::changeRowsBounds(const BeersInt* mask, const double* lower,
                                    const double* upper) {
  clearDerivedModelProperties();
  BeersIndexCollection index_collection;
  const bool create_error = create(index_collection, mask, model_.lp_.num_row_);
  assert(!create_error);
  (void)create_error;
  BeersStatus call_status =
      changeRowBoundsInterface(index_collection, lower, upper);
  BeersStatus return_status = BeersStatus::kOk;
  return_status = interpretCallStatus(options_.log_options, call_status,
                                      return_status, "changeRowBounds");
  if (return_status == BeersStatus::kError) return BeersStatus::kError;
  return returnFromBeers(return_status);
}

BeersStatus Beers::changeCoeff(const BeersInt row, const BeersInt col,
                               const double value) {
  if (row < 0 || row >= model_.lp_.num_row_) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Row %" BEERSINT_FORMAT
                 " supplied to Highs::changeCoeff is not in the range [0, "
                 "%" BEERSINT_FORMAT "]\n",
                 row, model_.lp_.num_row_);
    return BeersStatus::kError;
  }
  if (col < 0 || col >= model_.lp_.num_col_) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Col %" BEERSINT_FORMAT
                 " supplied to Highs::changeCoeff is not in the range [0, "
                 "%" BEERSINT_FORMAT "]\n",
                 col, model_.lp_.num_col_);
    return BeersStatus::kError;
  }
  const double abs_value = std::fabs(value);
  if (0 < abs_value && abs_value <= options_.small_matrix_value) {
    beersLogUser(options_.log_options, BeersLogType::kWarning,
                 "|Value| of %g supplied to Highs::changeCoeff is in (0, %g]: "
                 "zeroes any existing coefficient, otherwise ignored\n",
                 abs_value, options_.small_matrix_value);
  }
  changeCoefficientInterface(row, col, value);
  return returnFromBeers(BeersStatus::kOk);
}

BeersStatus Beers::getObjectiveSense(ObjSense& sense) const {
  sense = model_.lp_.sense_;
  return BeersStatus::kOk;
}

BeersStatus Beers::getCols(const BeersInt from_col, const BeersInt to_col,
                           BeersInt& num_col, double* costs, double* lower,
                           double* upper, BeersInt& num_nz, BeersInt* start,
                           BeersInt* index, double* value) const {
  if (from_col > to_col) {
    // Empty interval
    num_col = 0;
    num_nz = 0;
    return BeersStatus::kOk;
  }
  BeersIndexCollection index_collection;
  const BeersInt create_error =
      create(index_collection, from_col, to_col, model_.lp_.num_col_);
  if (create_error) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Interval [%d, %d] supplied to Highs::getCols is out of range "
                 "[0, %d)\n",
                 int(from_col), int(to_col), int(model_.lp_.num_col_));
    return BeersStatus::kError;
  }
  getColsInterface(index_collection, num_col, costs, lower, upper, num_nz,
                   start, index, value);
  return BeersStatus::kOk;
}

BeersStatus Beers::getCols(const BeersInt num_set_entries, const BeersInt* set,
                           BeersInt& num_col, double* costs, double* lower,
                           double* upper, BeersInt& num_nz, BeersInt* start,
                           BeersInt* index, double* value) const {
  if (num_set_entries == 0) {
    // Empty interval
    num_col = 0;
    num_nz = 0;
    return BeersStatus::kOk;
  }
  BeersIndexCollection index_collection;
  const BeersInt create_error =
      create(index_collection, num_set_entries, set, model_.lp_.num_col_);
  if (create_error)
    return analyseSetCreateError(options_.log_options, "getCols", create_error,
                                 false, num_set_entries, set,
                                 model_.lp_.num_col_);
  getColsInterface(index_collection, num_col, costs, lower, upper, num_nz,
                   start, index, value);
  return BeersStatus::kOk;
}

BeersStatus Beers::getCols(const BeersInt* mask, BeersInt& num_col,
                           double* costs, double* lower, double* upper,
                           BeersInt& num_nz, BeersInt* start, BeersInt* index,
                           double* value) const {
  BeersIndexCollection index_collection;
  const bool create_error = create(index_collection, mask, model_.lp_.num_col_);
  assert(!create_error);
  (void)create_error;
  getColsInterface(index_collection, num_col, costs, lower, upper, num_nz,
                   start, index, value);
  return BeersStatus::kOk;
}

BeersStatus Beers::getColName(const BeersInt col, std::string& name) const {
  return getColOrRowName(this->model_.lp_, true, col, name);
}

BeersStatus Beers::getColByName(const std::string& name, BeersInt& col) {
  BeersLp& lp = model_.lp_;
  if (!lp.col_names_.size()) return BeersStatus::kError;
  if (!lp.col_hash_.name2index.size()) lp.col_hash_.form(lp.col_names_);
  std::string from_method = "Highs::getColByName";
  const bool is_column = true;
  return getIndexFromName(options_.log_options, from_method, is_column, name,
                          lp.col_hash_.name2index, col, lp.col_names_);
}

BeersStatus Beers::getColIntegrality(const BeersInt col,
                                     BeersVarType& integrality) const {
  if (col < 0 || col >= this->model_.lp_.num_col_) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Index %d for column integrality is outside the range [0, "
                 "num_col = %d)\n",
                 int(col), int(this->model_.lp_.num_col_));
    return BeersStatus::kError;
  }
  integrality = static_cast<size_t>(col) < this->model_.lp_.integrality_.size()
                    ? this->model_.lp_.integrality_[col]
                    : BeersVarType::kContinuous;
  return BeersStatus::kOk;
}

BeersStatus Beers::getRows(const BeersInt from_row, const BeersInt to_row,
                           BeersInt& num_row, double* lower, double* upper,
                           BeersInt& num_nz, BeersInt* start, BeersInt* index,
                           double* value) const {
  if (from_row > to_row) {
    // Empty interval
    num_row = 0;
    num_nz = 0;
    return BeersStatus::kOk;
  }
  BeersIndexCollection index_collection;
  const BeersInt create_error =
      create(index_collection, from_row, to_row, model_.lp_.num_row_);
  if (create_error) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Interval [%d, %d] supplied to Highs::getRows is out of range "
                 "[0, %d)\n",
                 int(from_row), int(to_row), int(model_.lp_.num_row_));
    return BeersStatus::kError;
  }
  getRowsInterface(index_collection, num_row, lower, upper, num_nz, start,
                   index, value);
  return BeersStatus::kOk;
}

BeersStatus Beers::getRows(const BeersInt num_set_entries, const BeersInt* set,
                           BeersInt& num_row, double* lower, double* upper,
                           BeersInt& num_nz, BeersInt* start, BeersInt* index,
                           double* value) const {
  if (num_set_entries == 0) {
    num_row = 0;
    num_nz = 0;
    return BeersStatus::kOk;
  }
  BeersIndexCollection index_collection;
  const BeersInt create_error =
      create(index_collection, num_set_entries, set, model_.lp_.num_row_);
  if (create_error)
    return analyseSetCreateError(options_.log_options, "getRows", create_error,
                                 false, num_set_entries, set,
                                 model_.lp_.num_row_);
  getRowsInterface(index_collection, num_row, lower, upper, num_nz, start,
                   index, value);
  return BeersStatus::kOk;
}

BeersStatus Beers::getRows(const BeersInt* mask, BeersInt& num_row,
                           double* lower, double* upper, BeersInt& num_nz,
                           BeersInt* start, BeersInt* index,
                           double* value) const {
  BeersIndexCollection index_collection;
  const bool create_error = create(index_collection, mask, model_.lp_.num_row_);
  assert(!create_error);
  (void)create_error;
  getRowsInterface(index_collection, num_row, lower, upper, num_nz, start,
                   index, value);
  return BeersStatus::kOk;
}

BeersStatus Beers::getRowName(const BeersInt row, std::string& name) const {
  return getColOrRowName(this->model_.lp_, false, row, name);
}

BeersStatus Beers::getRowByName(const std::string& name, BeersInt& row) {
  BeersLp& lp = model_.lp_;
  if (!lp.row_names_.size()) return BeersStatus::kError;
  if (!lp.row_hash_.name2index.size()) lp.row_hash_.form(lp.row_names_);
  std::string from_method = "Highs::getRowByName";
  const bool is_column = false;
  return getIndexFromName(options_.log_options, from_method, is_column, name,
                          lp.row_hash_.name2index, row, lp.row_names_);
}

BeersStatus Beers::getCoeff(const BeersInt row, const BeersInt col,
                            double& value) const {
  if (row < 0 || row >= model_.lp_.num_row_) {
    beersLogUser(
        options_.log_options, BeersLogType::kError,
        "Row %" BEERSINT_FORMAT
        " supplied to Highs::getCoeff is not in the range [0, %" BEERSINT_FORMAT
        "]\n",
        row, model_.lp_.num_row_);
    return BeersStatus::kError;
  }
  if (col < 0 || col >= model_.lp_.num_col_) {
    beersLogUser(
        options_.log_options, BeersLogType::kError,
        "Col %" BEERSINT_FORMAT
        " supplied to Highs::getCoeff is not in the range [0, %" BEERSINT_FORMAT
        "]\n",
        col, model_.lp_.num_col_);
    return BeersStatus::kError;
  }
  getCoefficientInterface(row, col, value);
  return BeersStatus::kOk;
}

BeersStatus Beers::deleteCols(const BeersInt from_col, const BeersInt to_col) {
  clearDerivedModelProperties();
  BeersIndexCollection index_collection;
  const BeersInt create_error =
      create(index_collection, from_col, to_col, model_.lp_.num_col_);
  if (create_error) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Interval [%d, %d] supplied to Highs::deleteCols is out of "
                 "range [0, %d)\n",
                 int(from_col), int(to_col), int(model_.lp_.num_col_));
    return BeersStatus::kError;
  }
  deleteColsInterface(index_collection);
  return returnFromBeers(BeersStatus::kOk);
}

BeersStatus Beers::deleteCols(const BeersInt num_set_entries,
                              const BeersInt* set) {
  if (num_set_entries == 0) return BeersStatus::kOk;
  clearDerivedModelProperties();
  BeersIndexCollection index_collection;
  const BeersInt create_error =
      create(index_collection, num_set_entries, set, model_.lp_.num_col_);
  if (create_error)
    return analyseSetCreateError(options_.log_options, "deleteCols",
                                 create_error, false, num_set_entries, set,
                                 model_.lp_.num_col_);
  deleteColsInterface(index_collection);
  return returnFromBeers(BeersStatus::kOk);
}

BeersStatus Beers::deleteCols(BeersInt* mask) {
  clearDerivedModelProperties();
  const BeersInt original_num_col = model_.lp_.num_col_;
  BeersIndexCollection index_collection;
  const bool create_error = create(index_collection, mask, original_num_col);
  assert(!create_error);
  (void)create_error;
  deleteColsInterface(index_collection);
  for (BeersInt iCol = 0; iCol < original_num_col; iCol++)
    mask[iCol] = index_collection.mask_[iCol];
  return returnFromBeers(BeersStatus::kOk);
}

BeersStatus Beers::deleteRows(const BeersInt from_row, const BeersInt to_row) {
  clearDerivedModelProperties();
  BeersIndexCollection index_collection;
  const BeersInt create_error =
      create(index_collection, from_row, to_row, model_.lp_.num_row_);
  if (create_error) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Interval [%d, %d] supplied to Highs::deleteRows is out of "
                 "range [0, %d)\n",
                 int(from_row), int(to_row), int(model_.lp_.num_row_));
    return BeersStatus::kError;
  }
  deleteRowsInterface(index_collection);
  return returnFromBeers(BeersStatus::kOk);
}

BeersStatus Beers::deleteRows(const BeersInt num_set_entries,
                              const BeersInt* set) {
  if (num_set_entries == 0) return BeersStatus::kOk;
  clearDerivedModelProperties();
  BeersIndexCollection index_collection;
  const BeersInt create_error =
      create(index_collection, num_set_entries, set, model_.lp_.num_row_);
  if (create_error)
    return analyseSetCreateError(options_.log_options, "deleteRows",
                                 create_error, false, num_set_entries, set,
                                 model_.lp_.num_row_);
  deleteRowsInterface(index_collection);
  return returnFromBeers(BeersStatus::kOk);
}

BeersStatus Beers::deleteRows(BeersInt* mask) {
  clearDerivedModelProperties();
  const BeersInt original_num_row = model_.lp_.num_row_;
  BeersIndexCollection index_collection;
  const bool create_error = create(index_collection, mask, original_num_row);
  assert(!create_error);
  (void)create_error;
  deleteRowsInterface(index_collection);
  for (BeersInt iRow = 0; iRow < original_num_row; iRow++)
    mask[iRow] = index_collection.mask_[iRow];
  return returnFromBeers(BeersStatus::kOk);
}

BeersStatus Beers::scaleCol(const BeersInt col, const double scale_value) {
  BeersStatus return_status = BeersStatus::kOk;
  clearDerivedModelProperties();
  BeersStatus call_status = scaleColInterface(col, scale_value);
  return_status = interpretCallStatus(options_.log_options, call_status,
                                      return_status, "scaleCol");
  if (return_status == BeersStatus::kError) return BeersStatus::kError;
  return returnFromBeers(return_status);
}

BeersStatus Beers::scaleRow(const BeersInt row, const double scale_value) {
  BeersStatus return_status = BeersStatus::kOk;
  clearDerivedModelProperties();
  BeersStatus call_status = scaleRowInterface(row, scale_value);
  return_status = interpretCallStatus(options_.log_options, call_status,
                                      return_status, "scaleRow");
  if (return_status == BeersStatus::kError) return BeersStatus::kError;
  return returnFromBeers(return_status);
}

BeersStatus Beers::postsolve(const BeersSolution& solution) {
  BeersBasis basis;
  return this->postsolve(solution, basis);
}

BeersStatus Beers::postsolve(const BeersSolution& solution,
                             const BeersBasis& basis) {
  materialiseSimplexAnswer(kBeersSimplexPartAll);
  const bool can_run_postsolve =
      model_presolve_status_ == BeersPresolveStatus::kNotPresolved ||
      model_presolve_status_ == BeersPresolveStatus::kNotReduced ||
      model_presolve_status_ == BeersPresolveStatus::kReduced ||
      model_presolve_status_ == BeersPresolveStatus::kReducedToEmpty ||
      model_presolve_status_ == BeersPresolveStatus::kTimeout ||
      model_presolve_status_ == BeersPresolveStatus::kOutOfMemory;
  if (!can_run_postsolve) {
    beersLogUser(options_.log_options, BeersLogType::kWarning,
                 "Cannot run postsolve with presolve status: %s\n",
                 presolveStatusToString(model_presolve_status_).c_str());
    return BeersStatus::kWarning;
  }
  BeersProfiling profiling;
  const bool already_profiling = this->profiling_;
  if (!already_profiling) this->initializeSingleThreadedProfiling(&profiling);
  BeersStatus return_status = callRunPostsolve(solution, basis);
  if (!already_profiling) this->clearProfiling();
  return returnFromBeers(return_status);
}

BeersStatus Beers::writeSolution(const std::string& filename,
                                 const BeersInt style) {
  materialiseSimplexAnswer(kBeersSimplexPartAll);
  BeersStatus return_status = BeersStatus::kOk;
  BeersStatus call_status;
  FILE* file;
  BeersFileType file_type;
  call_status = openWriteFile(filename, "writeSolution", file, file_type);
  return_status = interpretCallStatus(options_.log_options, call_status,
                                      return_status, "openWriteFile");
  if (return_status == BeersStatus::kError) return return_status;
  call_status = normaliseNames(this->options_.log_options, this->model_.lp_);
  return_status = interpretCallStatus(options_.log_options, call_status,
                                      return_status, "normaliseNames");
  assert(call_status != BeersStatus::kError);

  // Report to user that solution is being written
  if (filename != "")
    beersLogUser(options_.log_options, BeersLogType::kInfo,
                 "Writing the solution to %s\n", filename.c_str());
  writeSolutionFile(file, options_, model_, basis_, solution_, info_,
                    model_status_, style);
  if (style == kSolutionStyleSparse)
    return returnFromWriteSolution(file, return_status);
  if (style == kSolutionStyleRaw) {
    fprintf(file, "\n# Basis\n");
    writeBasisFile(file, options_, model_.lp_, basis_);
  }
  return returnFromWriteSolution(file, return_status);
}

BeersStatus Beers::readSolution(const std::string& filename,
                                const BeersInt style) {
  materialiseSimplexAnswer(kBeersSimplexPartAll);
  return readSolutionFile(filename, options_, model_.lp_, basis_, solution_,
                          style);
}

BeersStatus Beers::assessPrimalSolution(bool& valid, bool& integral,
                                        bool& feasible) const {
  materialiseSimplexAnswer(kBeersSimplexPartPrimal);
  return assessLpPrimalSolution("", options_, model_.lp_, solution_, valid,
                                integral, feasible);
}

std::string Beers::presolveStatusToString(
    const BeersPresolveStatus presolve_status) const {
  switch (presolve_status) {
    case BeersPresolveStatus::kNotPresolved:
      return "Not presolved";
    case BeersPresolveStatus::kNotReduced:
      return "Not reduced";
    case BeersPresolveStatus::kInfeasible:
      return "Infeasible";
    case BeersPresolveStatus::kUnboundedOrInfeasible:
      return "Unbounded or infeasible";
    case BeersPresolveStatus::kReduced:
      return "Reduced";
    case BeersPresolveStatus::kReducedToEmpty:
      return "Reduced to empty";
    case BeersPresolveStatus::kTimeout:
      return "Timeout";
    case BeersPresolveStatus::kOutOfMemory:
      return "Memory allocation error";
    default:
      assert(1 == 0);
      return "Unrecognised presolve status";
  }
}

std::string Beers::modelStatusToString(
    const BeersModelStatus model_status) const {
  return utilModelStatusToString(model_status);
}

std::string Beers::solutionStatusToString(
    const BeersInt solution_status) const {
  return utilSolutionStatusToString(solution_status);
}

std::string Beers::basisStatusToString(
    const BeersBasisStatus basis_status) const {
  return utilBasisStatusToString(basis_status);
}

std::string Beers::basisValidityToString(const BeersInt basis_validity) const {
  return utilBasisValidityToString(basis_validity);
}

// Private methods
BeersPresolveStatus Beers::runPresolve(const bool force_lp_presolve,
                                       const bool force_presolve) {
  presolve_.clear();
  // Exit if presolve is set to off (unless presolve is forced)
  if (options_.presolve == kBeersOffString && !force_presolve)
    return BeersPresolveStatus::kNotPresolved;

  if (model_.isEmpty()) {
    // Empty models shouldn't reach here, but this status would cause
    // no harm if one did
    assert(1 == 0);
    return BeersPresolveStatus::kNotReduced;
  }

  // Ensure that the LP is column-wise
  BeersLp& original_lp = model_.lp_;
  original_lp.ensureColwise();

  if (original_lp.num_col_ == 0 && original_lp.num_row_ == 0)
    return BeersPresolveStatus::kNullError;

  // Ensure that the timer is running
  if (!timer_.running()) timer_.start();
  double start_presolve = timer_.read();

  // Set time limit.
  if (options_.time_limit > 0 && options_.time_limit < kBeersInf) {
    double left = options_.time_limit - start_presolve;
    if (left <= 0) {
      beersLogDev(options_.log_options, BeersLogType::kError,
                  "Time limit reached while reading in matrix\n");
      return BeersPresolveStatus::kTimeout;
    }

    beersLogDev(options_.log_options, BeersLogType::kVerbose,
                "Time limit set: reading matrix took %.2g, presolve "
                "time left: %.2g\n",
                start_presolve, left);
  }

  // Presolve.
  BeersPresolveStatus presolve_return_status =
      BeersPresolveStatus::kNotPresolved;
  if (model_.isMip() && !force_lp_presolve) {
    // Use presolve for MIP
    //
    // Presolved model is extracted now since it's part of solver,
    // which is lost on return
    BeersMipSolver solver(callback_, options_, original_lp, solution_);
    solver.setProfiling(this->profiling_);
    // Start the MIP solver's timer so that timeout in presolve can be
    // identified
    solver.timer_.start();
    // Only place that BeersMipSolver::runMipPresolve is called
    solver.runMipPresolve(options_.presolve_reduction_limit);
    presolve_return_status = solver.getPresolveStatus();
    // Assign values to data members of presolve_
    presolve_.data_.reduced_lp_ = solver.getPresolvedModel();
    presolve_.data_.postSolveStack = solver.getPostsolveStack();
    presolve_.presolve_status_ = presolve_return_status;
    //    presolve_.data_.presolve_log_ =
  } else {
    // Use presolve for LP
    presolve_.init(original_lp, timer_);
    presolve_.options_ = &options_;
    if (options_.time_limit > 0 && options_.time_limit < kBeersInf) {
      double current = timer_.read();
      double time_init = current - start_presolve;
      double left = presolve_.options_->time_limit - time_init;
      if (left <= 0) {
        beersLogDev(options_.log_options, BeersLogType::kError,
                    "Time limit reached while copying matrix into presolve.\n");
        return BeersPresolveStatus::kTimeout;
      }
      beersLogDev(options_.log_options, BeersLogType::kVerbose,
                  "Time limit set: copying matrix took %.2g, presolve "
                  "time left: %.2g\n",
                  time_init, left);
    }

    // Work: every matrix entry inserted into or removed from presolve's
    // row and column structures, plus one sweep of the incoming matrix
    // (the copy into presolve and back) and kPresolveWorkPerRowCol per row
    // and column (the per-round row and column scans).  A finite
    // presolve_work_limit_ stops the run once its edits pass what is left
    // of the limit after the fixed part.
    const double fixed_work =
        double(original_lp.a_matrix_.numNz()) +
        kPresolveWorkPerRowCol *
            double(original_lp.num_row_ + original_lp.num_col_);
    presolve_.matrix_edit_limit =
        presolve_work_limit_ < kBeersInf
            ? std::max(0.0, presolve_work_limit_ - fixed_work)
            : kBeersInf;
    presolve_return_status = presolve_.run();
    presolve_.matrix_edit_limit = kBeersInf;
    cumulative_presolve_work_ += fixed_work + presolve_.matrix_edits;
  }

  beersLogDev(options_.log_options, BeersLogType::kVerbose,
              "presolve_.run() returns status: %s\n",
              presolveStatusToString(presolve_return_status).c_str());

  // Update reduction counts.
  assert(presolve_return_status == presolve_.presolve_status_);
  presolve_log_ = presolve_.getPresolveLog();
  switch (presolve_.presolve_status_) {
    case BeersPresolveStatus::kReduced: {
      BeersLp& reduced_lp = presolve_.getReducedProblem();
      presolve_.info_.n_cols_removed =
          original_lp.num_col_ - reduced_lp.num_col_;
      presolve_.info_.n_rows_removed =
          original_lp.num_row_ - reduced_lp.num_row_;
      presolve_.info_.n_nnz_removed = (BeersInt)original_lp.a_matrix_.numNz() -
                                      (BeersInt)reduced_lp.a_matrix_.numNz();
      // Clear any scaling information inherited by the reduced LP
      reduced_lp.clearScale();
      assert(lpDimensionsOk("RunPresolve: reduced_lp", reduced_lp,
                            options_.log_options));
      break;
    }
    case BeersPresolveStatus::kReducedToEmpty: {
      presolve_.info_.n_cols_removed = original_lp.num_col_;
      presolve_.info_.n_rows_removed = original_lp.num_row_;
      presolve_.info_.n_nnz_removed = (BeersInt)original_lp.a_matrix_.numNz();
      break;
    }
    default:
      break;
  }
  // Presolve creates integrality vector for an LP, so clear it
  if (!model_.isMip()) presolve_.data_.reduced_lp_.integrality_.clear();

  return presolve_return_status;
}

BeersPostsolveStatus Beers::runPostsolve() {
  // assert(presolve_.has_run_);
  const bool have_primal_solution =
      presolve_.data_.recovered_solution_.value_valid;
  // Need at least a primal solution
  if (!have_primal_solution)
    return BeersPostsolveStatus::kNoPrimalSolutionError;
  const bool have_dual_solution =
      presolve_.data_.recovered_solution_.dual_valid;
  presolve_.data_.postSolveStack.undo(options_,
                                      presolve_.data_.recovered_solution_,
                                      presolve_.data_.recovered_basis_);
  // Compute the row activities
  assert(model_.lp_.a_matrix_.isColwise());
  calculateRowValuesQuad(model_.lp_, presolve_.data_.recovered_solution_);
  cumulative_postsolve_work_ +=
      double(presolve_.data_.postSolveStack.numReductions()) +
      double(presolve_.data_.postSolveStack.storedDataBytes()) /
          sizeof(double) +
      double(model_.lp_.a_matrix_.numNz());

  if (have_dual_solution && model_.lp_.sense_ == ObjSense::kMaximize) {
    // Negate the dual values since the incumbent LP is a maximization
    for (BeersInt iCol = 0; iCol < model_.lp_.num_col_; iCol++)
      presolve_.data_.recovered_solution_.col_dual[iCol] *= -1;
    for (BeersInt iRow = 0; iRow < model_.lp_.num_row_; iRow++)
      presolve_.data_.recovered_solution_.row_dual[iRow] *= -1;
  }

  // Ensure that the postsolve status is used to set
  // presolve_.postsolve_status_, as well as being returned
  BeersPostsolveStatus postsolve_status =
      BeersPostsolveStatus::kSolutionRecovered;
  presolve_.postsolve_status_ = postsolve_status;
  return postsolve_status;
}

void Beers::clearDerivedModelProperties() {
  this->clearPresolve();
  this->clearRayRecords();
}

void Beers::clearPresolve() {
  model_presolve_status_ = BeersPresolveStatus::kNotPresolved;
  presolved_model_.clear();
  presolve_.clear();
}

void Beers::invalidateSolverData() {
  invalidateSolverDualData();
  invalidateSolution();
  invalidateBasis();
  invalidateEkk();
}

void Beers::invalidateSolverDualData() {
  invalidateModelStatus();
  invalidateInfo();
  invalidateRunData();
}

void Beers::invalidateModelStatusSolutionAndInfo() {
  invalidateModelStatusAndInfo();
  invalidateSolution();
}

void Beers::invalidateModelStatusAndInfo() {
  invalidateModelStatus();
  invalidateInfo();
  invalidateRunData();
}

void Beers::invalidateModelStatus() {
  model_status_ = BeersModelStatus::kNotset;
}

void Beers::invalidateSolution() {
  info_.primal_solution_status = kSolutionStatusNone;
  info_.dual_solution_status = kSolutionStatusNone;
  info_.num_primal_infeasibilities = kBeersIllegalInfeasibilityCount;
  info_.max_primal_infeasibility = kBeersIllegalInfeasibilityMeasure;
  info_.sum_primal_infeasibilities = kBeersIllegalInfeasibilityMeasure;
  info_.num_dual_infeasibilities = kBeersIllegalInfeasibilityCount;
  info_.max_dual_infeasibility = kBeersIllegalInfeasibilityMeasure;
  info_.sum_dual_infeasibilities = kBeersIllegalInfeasibilityMeasure;
  this->solution_.invalidate();
}

void Beers::invalidateBasis() {
  info_.basis_validity = kBasisValidityInvalid;
  this->basis_.invalidate();
}

void Beers::invalidateInfo() { info_.invalidate(); }

void Beers::invalidateRunData() { run_data_.invalidate(); }


void Beers::invalidateEkk() { simplex_->invalidate(); }

BeersStatus Beers::completeSolutionFromDiscreteAssignment() {
  // Determine whether the current solution of a MIP is feasible and,
  // if not, try to assign values to continuous variables and discrete
  // variables not at integer values to achieve a feasible
  // solution. Valuable in the case where users make a heuristic
  // (partial) assignment of discrete variables
  assert(model_.isMip() && solution_.value_valid);
  BeersLp& lp = model_.lp_;
  // A model with complementarity pairs (the bilevel reformulation builds it
  // row-wise) is assessed on its column-wise matrix, from which the
  // assessment computes the row activities.
  const bool has_pairs =
      !lp.bilevel_.pairs.empty() || !lp.bilevel_.row_pairs.empty();
  if (has_pairs) lp.ensureColwise();
  // Determine whether the solution contains undefined values, in
  // order to decide whether to check its feasibility
  const bool contains_undefined_values = solution_.hasUndefined();
  if (!contains_undefined_values) {
    bool valid, integral, feasible;
    // Determine whether this solution is integer feasible
    BeersStatus return_status = assessLpPrimalSolution(
        "", options_, lp, solution_, valid, integral, feasible);
    assert(return_status != BeersStatus::kError);
    assert(valid);
    // If the current solution is integer feasible, then it can be
    // used by MIP solver to get a primal bound
    if (feasible) return BeersStatus::kOk;
  }
  // A model with complementarity pairs takes a start point only as it is:
  // the MIP solver judges the bounds, rows, integrality and the pairs.
  // Completing it would fix the discrete columns and solve the rest, which
  // here is again a model with pairs, not an LP, so the point is dropped.
  if (has_pairs) {
    beersLogUser(options_.log_options, BeersLogType::kWarning,
                 "User-supplied solution is %s and is not used: a model "
                 "with complementarity pairs takes only a complete point "
                 "that satisfies the bounds, rows and integrality\n",
                 contains_undefined_values ? "incomplete" : "infeasible");
    solution_.clear();
    return BeersStatus::kOk;
  }
  // Save the column bounds and integrality in preparation for fixing
  // the discrete variables when user-supplied values are
  // integer
  std::vector<double> save_col_lower = lp.col_lower_;
  std::vector<double> save_col_upper = lp.col_upper_;
  std::vector<BeersVarType> save_integrality = lp.integrality_;
  const bool have_integrality = (lp.integrality_.size() != 0);
  assert(have_integrality);
  // Count the number of fixed and unfixed discrete variables
  BeersInt num_fixed_discrete_variable = 0;
  BeersInt num_unfixed_discrete_variable = 0;
  for (BeersInt iCol = 0; iCol < lp.num_col_; iCol++) {
    const double primal = solution_.col_value[iCol];
    // Default value is lower bound, unless primal is integer for a
    // discrete variable
    solution_.col_value[iCol] = lp.col_lower_[iCol];
    if (lp.integrality_[iCol] == BeersVarType::kContinuous) continue;
    // Fix discrete variable if its value is defined and integer
    if (primal == kBeersUndefined) {
      num_unfixed_discrete_variable++;
    } else {
      const double lower = lp.col_lower_[iCol];
      const double upper = lp.col_upper_[iCol];
      const BeersVarType type =
          have_integrality ? lp.integrality_[iCol] : BeersVarType::kContinuous;
      double bound_infeasibility = 0;
      double integer_infeasibility = 0;
      assessColPrimalSolution(options_, primal, lower, upper, type,
                              bound_infeasibility, integer_infeasibility);
      if (integer_infeasibility > options_.mip_feasibility_tolerance ||
          bound_infeasibility > options_.mip_feasibility_tolerance) {
        num_unfixed_discrete_variable++;
      } else {
        // Variable is integer and bound feasible, so fix it at this
        // value and remove its integrality
        num_fixed_discrete_variable++;
        lp.col_lower_[iCol] = primal;
        lp.col_upper_[iCol] = primal;
        lp.integrality_[iCol] = BeersVarType::kContinuous;
        simplexLpRewritten();
      }
    }
  }
  assert(!solution_.hasUndefined());
  const BeersInt num_discrete_variable =
      num_unfixed_discrete_variable + num_fixed_discrete_variable;
  const BeersInt num_continuous_variable = lp.num_col_ - num_discrete_variable;
  assert(num_continuous_variable >= 0);
  bool call_run = true;
  const bool few_fixed_discrete_variables =
      10 * num_fixed_discrete_variable < num_discrete_variable;
  if (num_unfixed_discrete_variable == 0) {
    // Solution is integer valued
    if (num_continuous_variable == 0) {
      // There are no continuous variables, so no feasible solution can be
      // deduced
      beersLogUser(options_.log_options, BeersLogType::kInfo,
                   "User-supplied values of discrete variables cannot yield "
                   "feasible solution\n");
      call_run = false;
    } else {
      // Solve an LP, so clear all integrality
      lp.integrality_.clear();
      beersLogUser(
          options_.log_options, BeersLogType::kInfo,
          "Attempting to find feasible solution "
          "by solving LP for user-supplied values of discrete variables\n");
    }
  } else {
    // There are unfixed discrete variables
    if (few_fixed_discrete_variables) {
      // Too few discrete variables are fixed so warn, but still
      // attempt to complete a feasible solution
      beersLogUser(
          options_.log_options, BeersLogType::kWarning,
          "User-supplied values fix only %d / %d discrete variables, "
          "so attempt to complete a feasible solution may be expensive\n",
          int(num_fixed_discrete_variable), int(num_discrete_variable));
    } else {
      beersLogUser(options_.log_options, BeersLogType::kInfo,
                   "Attempting to find feasible solution "
                   "by solving MIP for user-supplied values of %d / %d "
                   "discrete variables\n",
                   int(num_fixed_discrete_variable),
                   int(num_discrete_variable));
    }
  }
  BeersStatus return_status = BeersStatus::kOk;
  // Clear the current solution since either the user solution has
  // been used to fix (a subset of) discrete variables - so a valid
  // solution will be obtained from optimizeModel() if the local model is
  // feasible - or it's not worth using the user solution
  solution_.clear();
  if (call_run) {
    // Solve the model, using mip_max_start_nodes for
    // mip_max_nodes...
    const BeersInt mip_max_nodes = options_.mip_max_nodes;
    options_.mip_max_nodes = options_.mip_max_start_nodes;
    // Solve the model
    basis_.clear();
    if (this->profiling_) {
      // Should not already be a sub-MIP, as handling a user-supplied
      // solution
      assert(!this->profiling_->isSubMip());
    }
    return_status = this->optimizeModel();
    // Reset any profiling data
    if (this->profiling_) this->resetProfiling();
    // ... remembering to recover the original value of mip_max_nodes
    options_.mip_max_nodes = mip_max_nodes;
  }
  // Recover the column bounds and integrality
  lp.col_lower_ = save_col_lower;
  lp.col_upper_ = save_col_upper;
  lp.integrality_ = save_integrality;
  simplexLpRewritten();
  // Handle the error return
  if (return_status == BeersStatus::kError) {
    beersLogUser(
        options_.log_options, BeersLogType::kError,
        "Highs::optimizeModel() error trying to find feasible solution\n");
    return BeersStatus::kError;
  }
  return BeersStatus::kOk;
}

// The method below runs calls solveLp for the given LP
BeersStatus Beers::callSolveLp(BeersLp& lp, const std::string& message,
                               const BeersSimplexSolveKind kind) {
  BeersStatus return_status = BeersStatus::kOk;

  selectSimplexSolver();
  BeersLpSolverObject solver_object(lp, basis_, solution_, info_, ekk_instance_,
                                    *simplex_, callback_, options_, timer_);
  solver_object.setProfiling(this->profiling_);
  solver_object.simplex_solve_kind_ = kind;
  solver_object.ipm_basis_cleanup_ = ipm_basis_cleanup_;

  // Check that the model is column-wise
  assert(model_.lp_.a_matrix_.isColwise());

  // Solve the LP
  {
    SimplexBusy busy(*this);
    return_status = solveLp(solver_object, message);
  }
  // Extract the model status
  model_status_ = solver_object.model_status_;
  return return_status;
}

BeersStatus Beers::callSolveMip() {
  // A model with complementarity pairs is a bilevel KKT model: an
  // environment variable that the bilevel solver no longer reads (its
  // feature is a solver option now) stops the solve here as it stops the
  // beers driver, instead of being ignored.  Sub-MIPs do not come
  // through here, and a model without pairs is not checked.
  if (!model_.lp_.bilevel_.pairs.empty() ||
      !model_.lp_.bilevel_.row_pairs.empty()) {
    const std::string retired =
        beers::core::retired_environment_error();
    if (!retired.empty()) {
      std::istringstream lines(retired);
      std::string line;
      const std::string prefix = "Error: ";
      while (std::getline(lines, line)) {
        if (line.rfind(prefix, 0) == 0) line = line.substr(prefix.size());
        beersLogUser(options_.log_options, BeersLogType::kError, "%s\n",
                     line.c_str());
      }
      model_status_ = BeersModelStatus::kSolveError;
      return BeersStatus::kError;
    }
  }
  // Record whether there is a valid primal solution on entry
  const bool user_solution = solution_.value_valid;
  std::vector<double> user_solution_col_value;
  std::vector<double> user_solution_row_value;
  if (user_solution) {
    // Save the col and row values
    user_solution_col_value = std::move(solution_.col_value);
    user_solution_row_value = std::move(solution_.row_value);
  }
  // Ensure that any solver data for users in Beers class members are
  // cleared
  invalidateSolverData();
  if (user_solution) {
    // Recover the col and row values
    solution_.col_value = std::move(user_solution_col_value);
    solution_.row_value = std::move(user_solution_row_value);
    solution_.value_valid = true;
  }
  // Run the MIP solver
  BeersInt log_dev_level = options_.log_dev_level;
  //  options_.log_dev_level = kBeersLogDevLevelInfo;
  // Check that the model isn't row-wise
  assert(model_.lp_.a_matrix_.format_ != MatrixFormat::kRowwise);
  const bool has_semi_variables = model_.lp_.hasSemiVariables();
  BeersLp use_lp;
  if (has_semi_variables) {
    // Replace any semi-variables by a continuous/integer variable and
    // a (temporary) binary. Any initial solution must accommodate this.
    use_lp = withoutSemiVariables(model_.lp_, solution_,
                                  options_.primal_feasibility_tolerance);
  }
  BeersLp& lp = has_semi_variables ? use_lp : model_.lp_;
  BeersMipSolver solver(callback_, options_, lp, solution_);
  solver.submip_lp_iteration_limit = mip_lp_iteration_limit_;
  solver.setProfiling(this->profiling_);
  profiling_->start(kSubSolverMip);
  solver.run();
  profiling_->stop(kSubSolverMip);
  options_.log_dev_level = log_dev_level;
  // Set the return_status, model status and, for completeness, scaled
  // model status
  BeersStatus return_status =
      beersStatusFromBeersModelStatus(solver.modelstatus_);
  model_status_ = solver.modelstatus_;
  // Extract the solution
  if (solver.solution_objective_ != kBeersInf) {
    // There is a primal solution
    //
    // If the original model has semi-variables, its solution is
    // (still) given by the first model_.lp_.num_col_ entries of the
    // solution from the MIP solver
    //
    // #2547 This resize is unnecessary
    //
    // solution_.col_value.resize(model_.lp_.num_col_);
    solution_.col_value = solver.solution_;
    this->saved_objective_and_solution_ = solver.saved_objective_and_solution_;
    // Use calculateRowValuesQuad, NOT a_matrix_.productQuad, to recover the
    // row activities the end-of-solve check below will judge.
    //
    // Both routines accumulate in BeersCDouble, but only one of them
    // multiplies in it.  productQuad forms the term as
    //
    //   value[row] += row[iCol] * value_[iEl];        // double product
    //
    // so each a_ij*x_j is rounded to double before it reaches the quad
    // accumulator, whereas calculateRowValuesQuad forms it as
    //
    //   row_value_quad[row] += BeersCDouble(col_value[col]) * value_[i];
    //
    // which is an exact two_product.  On a badly scaled row the two differ,
    // and the MIP solver accepted this point using calculateRowValuesQuad
    // (BeersMipSolverData::addIncumbent).  Judging it below with the less
    // accurate activities lets checkOptimality overturn a solution the MIP
    // correctly accepted: biella1_0_100 has an equality row with 7328
    // nonzeros, terms up to 7.4e9 and bound 1e10, whose true activity is
    // 1e10 + 1ulp; productQuad drifts to 1e10 + 2ulp, and since ulp(1e10) =
    // 1.907e-6 is just over the 1e-6 tolerance that is the difference
    // between "feasible" and "1 primal infeasibility of 3.8147e-06".
    //
    // With the same activity vector the two tests are identical: both
    // BeersMipSolver::solutionFeasible and infeasibility() in
    // getVariableKktFailures reject exactly when value > upper + tol and
    // value - upper > tol.  So this also makes the two agree by
    // construction, not just on this instance.
    //
    // productQuad only required col_value.size() >= num_col_, whereas
    // calculateRowValuesQuad requires an exact match. With semi-variables
    // solver.solution_ is a solution of use_lp, which carries the binaries
    // appended by withoutSemiVariables, and (see above) only its first
    // model_.lp_.num_col_ entries belong to the original model, so pass
    // just those rather than resizing the solution we return to the user.
    // Anything shorter than num_col_ goes down the plain branch, where
    // calculateRowValuesQuad rejects the size before touching the data.
    const BeersInt num_col = model_.lp_.num_col_;
    if (BeersInt(solution_.col_value.size()) > num_col) {
      const std::vector<double> orig_col_value(
          solution_.col_value.begin(), solution_.col_value.begin() + num_col);
      calculateRowValuesQuad(model_.lp_, orig_col_value, solution_.row_value);
    } else {
      calculateRowValuesQuad(model_.lp_, solution_);
    }
    solution_.value_valid = true;
  } else {
    // There is no primal solution.  A user start restored above is not one
    // either when the MIP solver withheld its stored point (a bilevel model's
    // rejected candidate, BeersMipSolver::cleanupSolve); without a start this
    // is the default state.
    solution_.value_valid = false;
    solution_.col_value.clear();
    solution_.row_value.clear();
  }
  // Check that no modified upper bounds for semi-variables are active
  if (solution_.value_valid &&
      activeModifiedUpperBounds(options_, model_.lp_, solution_.col_value)) {
    solution_.value_valid = false;
    model_status_ = BeersModelStatus::kSolveError;
    return_status = BeersStatus::kError;
  }
  // There is no dual solution: should be so by default
  assert(!solution_.dual_valid);
  // There is no basis: should be so by default
  assert(!basis_.valid);
  // Get the objective and any KKT failures
  info_.objective_function_value = solver.solution_objective_;
  // Remember to judge primal feasibility according to
  // mip_feasibility_tolerance, so take a copy of the original
  // value...
  double primal_feasibility_tolerance = options_.primal_feasibility_tolerance;
  options_.primal_feasibility_tolerance = options_.mip_feasibility_tolerance;
  // NB getKktFailures sets the primal and dual solution status
  getKktFailures(options_, model_, solution_, basis_, info_);
  // Set the MIP-specific values of info_
  info_.mip_node_count = solver.node_count_;
  info_.mip_dual_bound = solver.dual_bound_;
  info_.mip_gap = solver.gap_;
  info_.primal_dual_integral = solver.primal_dual_integral_;
  // Get the number of LP iterations, avoiding overflow if the int64_t
  // value is too large
  int64_t mip_total_lp_iterations = solver.total_lp_iterations_;
  info_.simplex_iteration_count = mip_total_lp_iterations > kBeersIInf
                                      ? -1
                                      : BeersInt(mip_total_lp_iterations);
  info_.valid = true;
  if (model_status_ == BeersModelStatus::kOptimal)
    return_status = checkOptimality("MIP");
  // Overwrite max infeasibility to include integrality if there is a solution
  if (solver.solution_objective_ != kBeersInf) {
    const double mip_max_bound_violation =
        std::max(solver.row_violation_, solver.bound_violation_);
    const double delta_max_bound_violation =
        std::abs(mip_max_bound_violation - info_.max_primal_infeasibility);
    // Possibly report a mis-match between the max bound violation
    // returned by the MIP solver, and the value obtained from the
    // solution
    if (delta_max_bound_violation > 1e-12)
      beersLogDev(options_.log_options, BeersLogType::kWarning,
                  "Inconsistent max bound violation: MIP solver (%10.4g); LP "
                  "(%10.4g); Difference of %10.4g\n",
                  mip_max_bound_violation, info_.max_primal_infeasibility,
                  delta_max_bound_violation);
    info_.max_integrality_violation = solver.integrality_violation_;
    if (info_.max_integrality_violation > options_.mip_feasibility_tolerance) {
      info_.primal_solution_status = kSolutionStatusInfeasible;
      assert(model_status_ == BeersModelStatus::kInfeasible);
    }
  }
  // ... and remember to recover the primal feasibility tolerance
  options_.primal_feasibility_tolerance = primal_feasibility_tolerance;
  return return_status;
}

// Only called from Beers::postsolve
BeersStatus Beers::callRunPostsolve(const BeersSolution& solution,
                                    const BeersBasis& basis) {
  BeersStatus return_status = BeersStatus::kOk;
  BeersStatus call_status;
  const BeersLp& presolved_lp = presolve_.getReducedProblem();

  // Must at least have a primal column solution of the right size
  if (BeersInt(solution.col_value.size()) != presolved_lp.num_col_) {
    beersLogUser(
        options_.log_options, BeersLogType::kError,
        "Primal solution provided to postsolve is of size %d rather than %d\n",
        int(solution.col_value.size()), int(presolved_lp.num_col_));
    return BeersStatus::kError;
  }
  // Check any basis that is supplied
  const bool basis_supplied =
      basis.col_status.size() > 0 || basis.row_status.size() > 0 || basis.valid;
  if (basis_supplied) {
    if (!isBasisConsistent(presolved_lp, basis)) {
      beersLogUser(
          options_.log_options, BeersLogType::kError,
          "Basis provided to postsolve is incorrect size or inconsistent\n");
      return BeersStatus::kError;
    }
  }
  // Copy in the solution provided
  presolve_.data_.recovered_solution_ = solution;
  // Ignore any row values
  presolve_.data_.recovered_solution_.row_value.assign(presolved_lp.num_row_,
                                                       0);
  presolve_.data_.recovered_solution_.value_valid = true;

  if (this->model_.isMip() && !basis.valid) {
    // Postsolving a MIP without a valid basis - which, if valid,
    // would imply that the relaxation had been solved, a case handled
    // below
    //
    // Ignore any dual values
    presolve_.data_.recovered_solution_.dual_valid = false;
    presolve_.data_.recovered_solution_.col_dual.clear();
    presolve_.data_.recovered_solution_.row_dual.clear();
    // Ignore any basis
    presolve_.data_.recovered_basis_.valid = false;

    BeersPostsolveStatus postsolve_status = runPostsolve();

    if (postsolve_status == BeersPostsolveStatus::kSolutionRecovered) {
      this->solution_ = presolve_.data_.recovered_solution_;
      this->model_status_ = BeersModelStatus::kUnknown;
      invalidateInfo();
      BeersLp& lp = this->model_.lp_;
      this->info_.objective_function_value =
          computeObjectiveValue(lp, this->solution_);
      const bool is_qp = this->model_.isQp();
      assert(!is_qp);
      const bool get_residuals = true;
      getKktFailures(this->options_, is_qp, this->model_.lp_,
                     this->model_.lp_.col_cost_, this->solution_, this->info_,
                     get_residuals);
      double& max_integrality_violation = this->info_.max_integrality_violation;
      max_integrality_violation = 0;
      for (BeersInt iCol = 0; iCol < lp.num_col_; iCol++) {
        if (lp.integrality_[iCol] == BeersVarType::kInteger) {
          max_integrality_violation =
              std::max(fractionality(this->solution_.col_value[iCol]),
                       max_integrality_violation);
        }
      }
      beersLogUser(
          options_.log_options, BeersLogType::kWarning,
          "Postsolve performed for MIP, but model status cannot be known\n");
    } else {
      beersLogUser(options_.log_options, BeersLogType::kError,
                   "Postsolve return status is %d\n", int(postsolve_status));
      setBeersModelStatusAndClearSolutionAndBasis(
          BeersModelStatus::kPostsolveError);
    }
  } else {
    // Postsolving an LP, or a MIP after solving the relaxation
    // (identified by passing a valid basis).
    //
    // If there are dual values, make sure that both vectors are the
    // right size
    const bool dual_supplied =
        presolve_.data_.recovered_solution_.col_dual.size() > 0 ||
        presolve_.data_.recovered_solution_.row_dual.size() > 0 ||
        presolve_.data_.recovered_solution_.dual_valid;
    if (dual_supplied) {
      if (!isRowDualSolutionRightSize(presolved_lp,
                                      presolve_.data_.recovered_solution_)) {
        beersLogUser(options_.log_options, BeersLogType::kError,
                     "Row dual solution provided to postsolve is of size %d "
                     "rather than %d\n",
                     int(solution.row_dual.size()), int(presolved_lp.num_row_));
        return BeersStatus::kError;
      }
      if (!isColDualSolutionRightSize(presolved_lp,
                                      presolve_.data_.recovered_solution_)) {
        beersLogUser(options_.log_options, BeersLogType::kError,
                     "Column dual solution provided to postsolve is of size %d "
                     "rather than %d\n",
                     int(solution.col_dual.size()), int(presolved_lp.num_col_));
        return BeersStatus::kError;
      }
      presolve_.data_.recovered_solution_.dual_valid = true;
    } else {
      presolve_.data_.recovered_solution_.dual_valid = false;
    }
    // Copy in the basis provided. It's already been checked for
    // consistency, so the basis is valid iff it was supplied
    presolve_.data_.recovered_basis_ = basis;
    presolve_.data_.recovered_basis_.valid = basis_supplied;

    BeersPostsolveStatus postsolve_status = runPostsolve();

    if (postsolve_status == BeersPostsolveStatus::kSolutionRecovered) {
      beersLogDev(options_.log_options, BeersLogType::kVerbose,
                  "Postsolve finished\n");
      // Set solution and its status
      solution_.clear();
      solution_ = presolve_.data_.recovered_solution_;
      assert(solution_.value_valid);
      if (!solution_.dual_valid) {
        solution_.col_dual.assign(model_.lp_.num_col_, 0);
        solution_.row_dual.assign(model_.lp_.num_row_, 0);
      }
      basis_ = presolve_.data_.recovered_basis_;
      // Validity of the solution and basis should be inherited
      //
      // solution_.value_valid = true;
      // solution_.dual_valid = true;
      //
      // Set basis and its status
      //
      // basis_.valid = true;
      // basis_.useful = true;
      // basis_.col_status = presolve_.data_.recovered_basis_.col_status;
      // basis_.row_status = presolve_.data_.recovered_basis_.row_status;
      basis_.debug_origin_name += ": after postsolve";
      if (basis_.valid) {
        // Save the options to allow the best simplex strategy to be
        // used
        BeersOptions save_options = options_;
        options_.simplex_strategy = kSimplexStrategyChoose;
        // Ensure that the parallel solver isn't used
        options_.simplex_min_concurrency = 1;
        options_.simplex_max_concurrency = 1;
        // Use any pivot threshold resulting from solving the presolved LP
        // if (factor_pivot_threshold > 0)
        //    options_.factor_pivot_threshold = factor_pivot_threshold;
        // The basis returned from postsolve is just basic/nonbasic
        // and EKK expects a refined basis, so set it up now
        BeersLp& incumbent_lp = model_.lp_;
        refineBasis(incumbent_lp, solution_, basis_);
        // Scrap the EKK data from solving the presolved LP
        simplex_->invalidate();
        simplex_->setLpName("Postsolve LP");
        timer_.start(timer_.solve_clock);
        call_status = callSolveLp(
            incumbent_lp,
            "Solving the original LP from the solution after postsolve",
            BeersSimplexSolveKind::kPostsolveCleanup);
        // Determine the timing record
        timer_.stop(timer_.solve_clock);
        return_status = interpretCallStatus(options_.log_options, call_status,
                                            return_status, "callSolveLp");
        // Recover the options
        options_ = save_options;
        BeersPrimalDualErrors primal_dual_errors;
        const bool is_qp = this->model_.isQp();
        assert(!is_qp);
        const bool get_residuals = true;
        getKktFailures(this->options_, is_qp, this->model_.lp_,
                       this->model_.lp_.col_cost_, this->solution_, this->info_,
                       get_residuals);
        if (return_status == BeersStatus::kError) {
          // Set undo_mods = false, since passing models requiring
          // modification to Beers::presolve is illegal
          const bool undo_mods = false;
          return returnFromOptimizeModel(return_status, undo_mods);
        }
      } else {
        this->basis_.clear();
        // callLpKktCheck will set LPs with model status
        // BeersModelStatus::kUnknown; to BeersModelStatus::kOptimal
        // if relative primal and dual infeasibilities, and the
        // relative primal-dual objective error, are acceptable
        //
        // If there are no dual values, then dual infeasibility
        // measures and the primal-dual objective error are undefined
        // so set to infinity
        //
        // To prevent this from being done with MIPs - if spurious
        // dual values have been set by a user! - set their model
        // status to BeersModelStatus::kNotset
        this->model_status_ = this->model_.lp_.isMip()
                                  ? BeersModelStatus::kNotset
                                  : BeersModelStatus::kUnknown;
        this->callLpKktCheck(this->model_.lp_);
        info_.valid = true;
        beersLogUser(options_.log_options, BeersLogType::kInfo,
                     "\nPure postsolve yields primal %s basis: model "
                     "status is %s\n",
                     solution_.dual_valid ? "and dual solution, but no"
                                          : "but no dual solution or",
                     modelStatusToString(model_status_).c_str());
      }
    } else {
      beersLogUser(options_.log_options, BeersLogType::kError,
                   "Postsolve return status is %d\n", (int)postsolve_status);
      setBeersModelStatusAndClearSolutionAndBasis(
          BeersModelStatus::kPostsolveError);
      // Set undo_mods = false, since passing models requiring
      // modification to Beers::presolve is illegal
      const bool undo_mods = false;
      return returnFromOptimizeModel(BeersStatus::kError, undo_mods);
    }
  }
  call_status = beersStatusFromBeersModelStatus(model_status_);
  return_status =
      interpretCallStatus(options_.log_options, call_status, return_status,
                          "highsStatusFromHighsModelStatus");
  return return_status;
}

// End of public methods
void Beers::logHeader() {
  if (written_log_header_) return;
  if (!*options_.log_options.output_flag) return;
  beersLogHeader(options_.log_options, options_.log_githash);
  written_log_header_ = true;
  return;
}

void Beers::reportModel(const BeersModel& model) {
  reportLp(options_.log_options, model.lp_, BeersLogType::kVerbose);
  if (model.hessian_.dim_) {
    const BeersInt dim = model.hessian_.dim_;
    reportHessian(options_.log_options, dim, model.hessian_.start_[dim],
                  model.hessian_.start_.data(), model.hessian_.index_.data(),
                  model.hessian_.value_.data());
  }
}

// Actions to take if there is a new Beers basis
void Beers::newBeersBasis() {
  // Clear any simplex basis
  simplex_->onNewBasis();
}

// Ensure that the HiGHS solution and basis have the same size as the
// model, and that the HiGHS basis is kept up-to-date with any solved
// basis
void Beers::forceBeersSolutionBasisSize() {
  // Ensure that the HiGHS solution and basis vectors are the right size
  //
  // If the column or row, values or duals, are increased in size,
  // ensure that values are assigned to the new entries, and that
  // validity and status values are over-written in BeersSolution,
  // BeersBasis and BeersInfo
  //
  // A part the simplex solver still holds back has the LP's dimensions
  // (an edit that changes them exports it first), so it is left alone
  const BeersInt num_col = this->model_.lp_.num_col_;
  const BeersInt num_row = this->model_.lp_.num_row_;
  // Values
  if (!(simplex_pending_ & kBeersSimplexPartPrimal)) {
    if (solution_.col_value.size() < static_cast<size_t>(num_col) ||
        solution_.row_value.size() < static_cast<size_t>(num_row)) {
      solution_.value_valid = false;
      info_.primal_solution_status = kSolutionStatusNone;
    }
    solution_.col_value.resize(num_col, 0);
    solution_.row_value.resize(num_row, 0);
  }
  // Duals
  if (!(simplex_pending_ & kBeersSimplexPartDual)) {
    if (solution_.col_dual.size() < static_cast<size_t>(num_col) ||
        solution_.row_dual.size() < static_cast<size_t>(num_row)) {
      solution_.dual_valid = false;
      info_.dual_solution_status = kSolutionStatusNone;
    }
    solution_.col_dual.resize(num_col, 0);
    solution_.row_dual.resize(num_row, 0);
  }
  // Basis
  if (!(simplex_pending_ & kBeersSimplexPartBasis)) {
    if (basis_.col_status.size() != static_cast<size_t>(num_col) ||
        basis_.row_status.size() != static_cast<size_t>(num_row)) {
      basis_.valid = false;
      basis_.useful = false;
      info_.basis_validity = kBasisValidityInvalid;
    }
    basis_.col_status.resize(num_col, BeersBasisStatus::kNonbasic);
    basis_.row_status.resize(num_row, BeersBasisStatus::kBasic);
  }
}

void Beers::setBeersModelStatusAndClearSolutionAndBasis(
    const BeersModelStatus model_status) {
  model_status_ = model_status;
  invalidateSolution();
  invalidateBasis();
  info_.valid = true;
}

BeersStatus Beers::openWriteFile(const std::string& filename,
                                 const std::string& method_name, FILE*& file,
                                 BeersFileType& file_type) const {
  file_type = BeersFileType::kFull;
  if (filename == "") {
    // Empty file name: use stdout
    file = stdout;
  } else {
    file = fopen(filename.c_str(), "w");
    if (file == 0) {
      beersLogUser(options_.log_options, BeersLogType::kError,
                   "Cannot open writable file \"%s\" in %s\n", filename.c_str(),
                   method_name.c_str());
      return BeersStatus::kError;
    }
    const char* dot = strrchr(filename.c_str(), '.');
    if (dot && dot != filename) {
      if (strcmp(dot + 1, "mps") == 0) {
        file_type = BeersFileType::kMps;
      } else if (strcmp(dot + 1, "lp") == 0) {
        file_type = BeersFileType::kLp;
      } else if (strcmp(dot + 1, "md") == 0) {
        file_type = BeersFileType::kMd;
      }
    }
  }
  return BeersStatus::kOk;
}

// Always called when returning from Beers::writeSolution
BeersStatus Beers::returnFromWriteSolution(FILE* file,
                                           const BeersStatus return_status) {
  if (file != stdout) fclose(file);
  return return_status;
}

// Applies checks before returning from optimizeModel()
BeersStatus Beers::returnFromOptimizeModel(const BeersStatus run_return_status,
                                           const bool undo_mods) {
  assert(!called_return_from_optimize_model);
  BeersStatus return_status = beersStatusFromBeersModelStatus(model_status_);
  if (return_status != run_return_status) {
    beersLogDev(
        options_.log_options, BeersLogType::kError,
        "Highs::returnFromOptimizeModel: run_return_status = %d != %d = "
        "return_status = highsStatusFromHighsModelStatus(model_status_ = %s)\n",
        int(run_return_status), int(return_status),
        modelStatusToString(model_status_).c_str());
  }
  assert(return_status == run_return_status);
  //  return_status = run_return_status;
  switch (model_status_) {
      // First consider the error returns
    case BeersModelStatus::kNotset:
    case BeersModelStatus::kLoadError:
    case BeersModelStatus::kModelError:
    case BeersModelStatus::kPresolveError:
    case BeersModelStatus::kSolveError:
    case BeersModelStatus::kPostsolveError:
    case BeersModelStatus::kMemoryLimit:
      // Don't clear the model status!
      //      invalidateSolverData();
      invalidateInfo();
      invalidateRunData();
      invalidateSolution();
      invalidateBasis();
      assert(return_status == BeersStatus::kError);
      break;

      // Then consider the OK returns
    case BeersModelStatus::kModelEmpty:
      invalidateInfo();
      invalidateRunData();
      invalidateSolution();
      invalidateBasis();
      assert(return_status == BeersStatus::kOk);
      break;

    case BeersModelStatus::kOptimal:
      // The following is an aspiration
      //
      // assert(info_.primal_solution_status == kSolutionStatusFeasible);
      //
      // assert(info_.dual_solution_status == kSolutionStatusFeasible);
      assert(model_status_ == BeersModelStatus::kNotset ||
             model_status_ == BeersModelStatus::kOptimal);
      assert(return_status == BeersStatus::kOk);
      break;

    case BeersModelStatus::kInfeasible:
    case BeersModelStatus::kUnbounded:
    case BeersModelStatus::kObjectiveBound:
    case BeersModelStatus::kObjectiveTarget:
      // For kInfeasible, will not have a basis, if infeasibility was
      // detected in presolve or by IPX without crossover
      assert(return_status == BeersStatus::kOk);
      break;

    case BeersModelStatus::kUnboundedOrInfeasible:
      if (options_.allow_unbounded_or_infeasible ||
          (useIpm(options_.solver) &&
           options_.run_crossover == kBeersOnString) ||
          model_.isMip()) {
        assert(return_status == BeersStatus::kOk);
      } else {
        // This model status is not permitted unless IPM is run without
        // crossover
        beersLogUser(
            options_.log_options, BeersLogType::kError,
            "returnFromHighs: HighsModelStatus::kUnboundedOrInfeasible is not "
            "permitted\n");
        assert(options_.allow_unbounded_or_infeasible);
        return_status = BeersStatus::kError;
      }
      break;

      // Finally consider the warning returns
    case BeersModelStatus::kTimeLimit:
    case BeersModelStatus::kIterationLimit:
    case BeersModelStatus::kSolutionLimit:
    case BeersModelStatus::kInterrupt:
    case BeersModelStatus::kBeersInterrupt:
    case BeersModelStatus::kMemoryStop:
    case BeersModelStatus::kUnknown:
      assert(return_status == BeersStatus::kWarning);
      break;
    default:
      // All cases should have been considered so assert on reaching here
      assert(1 == 0);
  }
  // Now to check what's available with each model status
  //
  const bool have_info = info_.valid;
  const bool have_primal_solution = solution_.value_valid;
  const bool have_dual_solution = solution_.dual_valid;
  // Can't have a dual solution without a primal solution
  assert(have_primal_solution || !have_dual_solution);
  //  const bool have_solution = have_primal_solution && have_dual_solution;
  const bool have_basis = basis_.valid;
  switch (model_status_) {
    case BeersModelStatus::kNotset:
    case BeersModelStatus::kLoadError:
    case BeersModelStatus::kModelError:
    case BeersModelStatus::kPresolveError:
    case BeersModelStatus::kSolveError:
    case BeersModelStatus::kPostsolveError:
    case BeersModelStatus::kModelEmpty:
    case BeersModelStatus::kMemoryLimit:
      // No info, primal solution or basis
      assert(have_info == false);
      assert(have_primal_solution == false);
      assert(have_basis == false);
      break;
    case BeersModelStatus::kOptimal:
    case BeersModelStatus::kInfeasible:
    case BeersModelStatus::kUnbounded:
    case BeersModelStatus::kObjectiveBound:
    case BeersModelStatus::kObjectiveTarget:
    case BeersModelStatus::kUnboundedOrInfeasible:
    case BeersModelStatus::kTimeLimit:
    case BeersModelStatus::kIterationLimit:
    case BeersModelStatus::kSolutionLimit:
    case BeersModelStatus::kInterrupt:
    case BeersModelStatus::kBeersInterrupt:
    case BeersModelStatus::kMemoryStop:
    case BeersModelStatus::kUnknown:
      // Have info and primal solution (unless infeasible). No primal solution
      // in some other case, too!
      assert(have_info == true);
      break;
    default:
      // All cases should have been considered so assert on reaching here
      assert(1 == 0);
  }
  if (have_primal_solution) {
    if (debugPrimalSolutionRightSize(options_, model_.lp_, solution_) ==
        BeersDebugStatus::kLogicalError)
      return_status = BeersStatus::kError;
  }
  if (have_dual_solution) {
    if (debugDualSolutionRightSize(options_, model_.lp_, solution_) ==
        BeersDebugStatus::kLogicalError)
      return_status = BeersStatus::kError;
  }
  if (have_basis) {
    if (debugBasisRightSize(options_, model_.lp_, basis_) ==
        BeersDebugStatus::kLogicalError)
      return_status = BeersStatus::kError;
  }
  if (have_primal_solution) {
    // Debug the Beers solution - needs primal values at least
    if (debugBeersSolution("Return from optimizeModel()", options_, model_,
                           solution_, basis_, model_status_,
                           info_) == BeersDebugStatus::kLogicalError)
      return_status = BeersStatus::kError;
  }
  if (debugInfo(options_, model_.lp_, basis_, solution_, info_,
                model_status_) == BeersDebugStatus::kLogicalError)
    return_status = BeersStatus::kError;

  // Record that returnFromOptimizeModel() has been called
  called_return_from_optimize_model = true;

  if (undo_mods) {
    // Restore any infinite costs
    this->restoreInfCost(return_status);

    // Unapply any modifications that have not yet been unapplied
    const bool had_mods = this->model_.lp_.hasMods();
    this->model_.lp_.unapplyMods();
    if (had_mods) simplexLpRewritten();
    //    undo_mods = false;
  }

  // Unless solved as a MIP, report on the solution
  const bool solved_as_mip = model_.isMip() && !options_.solve_relaxation;
  if (!solved_as_mip) reportSolvedLpQpStats();
  return returnFromBeers(return_status);
}

BeersStatus Beers::returnFromBeers(BeersStatus beers_return_status) {
  // Applies checks before returning from HiGHS
  BeersStatus return_status = beers_return_status;

  forceBeersSolutionBasisSize();

  // The consistency check reads the basis statuses
  if (options_.beers_debug_level >= kBeersDebugLevelCheap)
    materialiseSimplexAnswer(kBeersSimplexPartBasis);
  const bool consistent =
      debugBeersBasisConsistent(options_, model_.lp_, basis_) !=
      BeersDebugStatus::kLogicalError;
  if (!consistent) {
    beersLogUser(
        options_.log_options, BeersLogType::kError,
        "returnFromHighs: Supposed to be a HiGHS basis, but not consistent\n");
    assert(consistent);
    return_status = BeersStatus::kError;
  }
  // Check that any retained simplex data - basis and NLA - are OK
  bool retained_ekk_data_ok = simplex_->retainedDataOk(model_.lp_);
  if (!retained_ekk_data_ok) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "returnFromHighs: Retained Ekk data not OK\n");
    assert(retained_ekk_data_ok);
    return_status = BeersStatus::kError;
  }
  // Check that returnFromOptimizeModel() has been called
  if (!called_return_from_optimize_model) {
    beersLogDev(options_.log_options, BeersLogType::kError,
                "Highs::returnFromHighs() called with "
                "called_return_from_optimize_model false\n");
    assert(called_return_from_optimize_model);
  }
  // Stop the HiGHS run clock if it is running
  if (timer_.running()) timer_.stop();
  const bool dimensions_ok =
      lpDimensionsOk("returnFromHighs", model_.lp_, options_.log_options);
  if (!dimensions_ok) {
    beersLogDev(options_.log_options, BeersLogType::kError,
                "LP Dimension error in returnFromHighs()\n");
    return_status = BeersStatus::kError;
  }
  assert(dimensions_ok);
  const bool lp_factor_row_compatible =
      simplex_->factorRowCompatible(model_.lp_.num_row_);
  if (!lp_factor_row_compatible) {
    beersLogDev(options_.log_options, BeersLogType::kWarning,
                "Highs::returnFromHighs(): LP and HFactor have inconsistent "
                "numbers of rows\n");
    assert(lp_factor_row_compatible);
    // Clear the simplex data entirely
    materialiseSimplexAnswer(kBeersSimplexPartAll);
    simplex_->clear();
  }
  return return_status;
}

void Beers::reportSolvedLpQpStats() {
  if (!options_.output_flag) return;
  BeersLogOptions& log_options = options_.log_options;
  if (this->model_.lp_.model_name_.length())
    beersLogUser(log_options, BeersLogType::kInfo, "Model name          : %s\n",
                 model_.lp_.model_name_.c_str());
  beersLogUser(log_options, BeersLogType::kInfo, "Model status        : %s\n",
               modelStatusToString(model_status_).c_str());
  if (info_.valid) {
    if (info_.simplex_iteration_count)
      beersLogUser(log_options, BeersLogType::kInfo,
                   "Simplex   iterations: %" BEERSINT_FORMAT "\n",
                   info_.simplex_iteration_count);
    if (info_.ipm_iteration_count)
      beersLogUser(log_options, BeersLogType::kInfo,
                   "IPM       iterations: %" BEERSINT_FORMAT "\n",
                   info_.ipm_iteration_count);
    if (info_.crossover_iteration_count)
      beersLogUser(log_options, BeersLogType::kInfo,
                   "Crossover iterations: %" BEERSINT_FORMAT "\n",
                   info_.crossover_iteration_count);
    beersLogUser(log_options, BeersLogType::kInfo,
                 "Objective value     : %17.10e\n",
                 info_.objective_function_value);
  }
  if (solution_.dual_valid)
    beersLogUser(log_options, BeersLogType::kInfo,
                 "P-D objective error : %17.10e\n",
                 info_.primal_dual_objective_error);
  if (!options_.timeless_log) {
    double run_time = timer_.read();
    beersLogUser(log_options, BeersLogType::kInfo,
                 "HiGHS run time      : %13.2f\n", run_time);
  }
}

BeersStatus Beers::closeLogFile() {
  // Work with a copy of the pointer for brevity
  FILE* log_stream = this->options_.log_options.log_stream;
  if (log_stream != nullptr) {
    assert(log_stream != stdout);
    fflush(log_stream);
    fclose(log_stream);
    // Set the true log_stream to nullptr to give a test whether it
    // has been closed (and avoid trying to close it again which
    // causes an error)
    this->options_.log_options.log_stream = nullptr;
  }
  return BeersStatus::kOk;
}

BeersStatus Beers::initializeMultiThreading() {
  beers::parallel::initialize_scheduler(this->options_.threads);
  this->max_threads_ = beers::parallel::num_threads();
  BeersLogOptions& log_options = this->options_.log_options;
  if (this->options_.threads != 0 &&
      this->max_threads_ != this->options_.threads) {
    beersLogUser(
        log_options, BeersLogType::kError,
        "Option 'threads' is set to %d but global scheduler has already been "
        "initialized to use %d threads. The previous scheduler instance can "
        "be destroyed by calling Highs::resetGlobalScheduler().\n",
        int(options_.threads), int(this->max_threads_));
    return BeersStatus::kError;
  }
  if (this->max_threads_ <= 0) {
    beersLogDev(log_options, BeersLogType::kError, "max_threads() returns %d\n",
                int(this->max_threads_));
    assert(this->max_threads_ > 0);
    return BeersStatus::kError;
  }
  beersLogDev(log_options, BeersLogType::kDetailed,
              "Running with %d thread(s)\n", int(max_threads_));

  return BeersStatus::kOk;
}

void Beers::resetGlobalScheduler(bool blocking) {
  BeersTaskExecutor::shutdown(blocking);
}

void Beers::initializeSingleThreadedProfiling(BeersProfiling* profiling) {
  if (!profiling) return;
  profiling->multi_threaded = false;
  this->initializeProfiling(profiling);
}

void Beers::initializeProfiling(BeersProfiling* profiling) {
  if (!profiling) return;
  assert(!this->profiling_);
  if (this->profiling_) return;
  // Only initialize profiling if this->profiling_ is nullptr
  const bool sub_solver = this->options_.log_dev_level > 0;  // true; //
  // Cannot perform MIP profiling without sub-solver profiling
  const bool mip = sub_solver && kBeersAnalysisLevelMipTime &
                                     this->options_.beers_analysis_level;
  profiling->initialize(this->timer_, sub_solver, mip);
  profiling->model_name_ = this->model_.lp_.model_name_;
  this->setProfiling(profiling);
}

void Beers::resetProfiling() {
  if (!this->profiling_) return;
  BeersProfiling* profiling = this->profiling_;
  this->clearProfiling();
  this->initializeProfiling(profiling);
}

void Beers::clearProfiling() {
  if (!this->profiling_) return;
  this->profiling_->clear();
  this->profiling_ = nullptr;
}

void Beers::setProfiling(BeersProfiling* profiling) {
  assert(profiling);
  this->profiling_ = profiling;
}
