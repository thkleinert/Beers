/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/lp_data/BeersInterface.cpp; modified for Beers.
/**@file lp_data/BeersInterface.cpp
 * @brief
 */
#include <sstream>
#include <unordered_set>

#include "Beers.h"
#include "lp_data/BeersLpUtils.h"
#include "lp_data/BeersModelUtils.h"
#include "mip/BeersMipSolver.h"  // For getGapString
#include "mip/MipTimer.h"
#include "model/BeersHessianUtils.h"
#include "parallel/BeersParallel.h"
#include "simplex/HSimplex.h"
#include "util/BeersMatrixUtils.h"
#include "util/BeersSort.h"
#include "beers/lp_data/BilevelAnnotationDeletion.h"

using beers::buildDeleteIndexMap;
using beers::deleteBilevelAnnotations;

void Beers::reportModelStats() const {
  const BeersLp& lp = this->model_.lp_;
  const BeersHessian& hessian = this->model_.hessian_;
  const BeersLogOptions& log_options = this->options_.log_options;
  if (!*log_options.output_flag) return;
  BeersInt num_integer = 0;
  BeersInt num_binary = 0;
  BeersInt num_semi_continuous = 0;
  BeersInt num_semi_integer = 0;
  for (BeersInt iCol = 0; iCol < static_cast<BeersInt>(lp.integrality_.size());
       iCol++) {
    switch (lp.integrality_[iCol]) {
      case BeersVarType::kInteger:
        num_integer++;
        if (lp.col_lower_[iCol] == 0 && lp.col_upper_[iCol] == 1) num_binary++;
        break;
      case BeersVarType::kSemiContinuous:
        num_semi_continuous++;
        break;
      case BeersVarType::kSemiInteger:
        num_semi_integer++;
        break;
      default:
        break;
    }
  }
  std::string problem_type;
  const bool non_continuous =
      num_integer + num_semi_continuous + num_semi_integer;
  if (hessian.dim_) {
    if (non_continuous) {
      problem_type = "MIQP";
    } else {
      problem_type = "QP";
    }
  } else {
    if (non_continuous) {
      problem_type = "MIP";
    } else {
      problem_type = "LP";
    }
  }
  const BeersInt a_num_nz = lp.a_matrix_.numNz();
  const BeersInt q_num_nz = hessian.dim_ > 0 ? hessian.numNz() : 0;
  if (*log_options.log_dev_level) {
    beersLogDev(log_options, BeersLogType::kInfo, "%4s      : %s\n",
                problem_type.c_str(), lp.model_name_.c_str());
    beersLogDev(log_options, BeersLogType::kInfo,
                "Row%s      : %" BEERSINT_FORMAT "\n",
                lp.num_row_ == 1 ? "" : "s", lp.num_row_);
    beersLogDev(log_options, BeersLogType::kInfo,
                "Col%s      : %" BEERSINT_FORMAT "\n",
                lp.num_col_ == 1 ? "" : "s", lp.num_col_);
    if (q_num_nz) {
      beersLogDev(log_options, BeersLogType::kInfo,
                  "Matrix Nz : %" BEERSINT_FORMAT "\n", a_num_nz);
      beersLogDev(log_options, BeersLogType::kInfo,
                  "Hessian Nz: %" BEERSINT_FORMAT "\n", q_num_nz);
    } else {
      beersLogDev(log_options, BeersLogType::kInfo,
                  "Nonzero%s  : %" BEERSINT_FORMAT "\n",
                  a_num_nz == 1 ? "" : "s", a_num_nz);
    }
    if (num_integer)
      beersLogDev(log_options, BeersLogType::kInfo,
                  "Integer   : %" BEERSINT_FORMAT " (%" BEERSINT_FORMAT
                  " binary)\n",
                  num_integer, num_binary);
    if (num_semi_continuous)
      beersLogDev(log_options, BeersLogType::kInfo,
                  "SemiConts : %" BEERSINT_FORMAT "\n", num_semi_continuous);
    if (num_semi_integer)
      beersLogDev(log_options, BeersLogType::kInfo,
                  "SemiInt   : %" BEERSINT_FORMAT "\n", num_semi_integer);
  } else {
    std::stringstream stats_line;
    stats_line << problem_type;
    if (lp.model_name_.length()) stats_line << " " << lp.model_name_;
    stats_line << " has " << lp.num_row_ << " row"
               << (lp.num_row_ == 1 ? "" : "s") << "; " << lp.num_col_ << " col"
               << (lp.num_col_ == 1 ? "" : "s");
    if (q_num_nz) {
      stats_line << "; " << a_num_nz << " matrix nonzero"
                 << (a_num_nz == 1 ? "" : "s");
      stats_line << "; " << q_num_nz << " Hessian nonzero"
                 << (q_num_nz == 1 ? "" : "s");
    } else {
      stats_line << "; " << a_num_nz << " nonzero"
                 << (a_num_nz == 1 ? "" : "s");
    }
    if (num_integer)
      stats_line << "; " << num_integer << " integer variable"
                 << (a_num_nz == 1 ? "" : "s") << " (" << num_binary
                 << " binary)";
    if (num_semi_continuous)
      stats_line << "; " << num_semi_continuous << " semi-continuous variables";
    if (num_semi_integer)
      stats_line << "; " << num_semi_integer << " semi-integer variables";
    const BeersInt num_compl =
        static_cast<BeersInt>(lp.bilevel_.pairs.size() +
                              lp.bilevel_.row_pairs.size());
    if (num_compl)
      stats_line << "; " << num_compl << " complementarity pair"
                 << (num_compl == 1 ? "" : "s");
    beersLogUser(log_options, BeersLogType::kInfo, "%s\n",
                 stats_line.str().c_str());
  }
}

BeersStatus Beers::basisForSolution() {
  BeersLp& lp = model_.lp_;
  assert(!lp.isMip() || options_.solve_relaxation);
  assert(solution_.value_valid);
  invalidateBasis();
  BeersInt num_basic = 0;
  BeersBasis basis;
  for (BeersInt iCol = 0; iCol < lp.num_col_; iCol++) {
    if (std::fabs(lp.col_lower_[iCol] - solution_.col_value[iCol]) <=
        options_.primal_feasibility_tolerance) {
      basis.col_status.push_back(BeersBasisStatus::kLower);
    } else if (std::fabs(lp.col_upper_[iCol] - solution_.col_value[iCol]) <=
               options_.primal_feasibility_tolerance) {
      basis.col_status.push_back(BeersBasisStatus::kUpper);
    } else {
      num_basic++;
      basis.col_status.push_back(BeersBasisStatus::kBasic);
    }
  }
  const BeersInt num_basic_col = num_basic;
  for (BeersInt iRow = 0; iRow < lp.num_row_; iRow++) {
    if (std::fabs(lp.row_lower_[iRow] - solution_.row_value[iRow]) <=
        options_.primal_feasibility_tolerance) {
      basis.row_status.push_back(BeersBasisStatus::kLower);
    } else if (std::fabs(lp.row_upper_[iRow] - solution_.row_value[iRow]) <=
               options_.primal_feasibility_tolerance) {
      basis.row_status.push_back(BeersBasisStatus::kUpper);
    } else {
      num_basic++;
      basis.row_status.push_back(BeersBasisStatus::kBasic);
    }
  }
  const BeersInt num_basic_row = num_basic - num_basic_col;
  assert((int)basis.col_status.size() == lp.num_col_);
  assert((int)basis.row_status.size() == lp.num_row_);
  beersLogDev(options_.log_options, BeersLogType::kInfo,
              "LP has %d rows and solution yields %d possible basic variables "
              "(%d / %d; %d / %d)\n",
              (int)lp.num_row_, (int)num_basic, (int)num_basic_col,
              (int)lp.num_col_, (int)num_basic_row, (int)lp.num_row_);
  return this->setBasis(basis);
}

BeersStatus Beers::addColsInterface(
    BeersInt ext_num_new_col, const double* ext_col_cost,
    const double* ext_col_lower, const double* ext_col_upper,
    BeersInt ext_num_new_nz, const BeersInt* ext_a_start,
    const BeersInt* ext_a_index, const double* ext_a_value) {
  // (parts the simplex solver answers from a state that follows the
  // edit itself stay pending)
  materialiseSimplexAnswer(kBeersSimplexPartAll & ~simplex_->partsKeptAcrossEdits());
  BeersStatus return_status = BeersStatus::kOk;
  BeersOptions& options = options_;
  if (ext_num_new_col < 0) return BeersStatus::kError;
  if (ext_num_new_nz < 0) return BeersStatus::kError;
  if (ext_num_new_col == 0) return BeersStatus::kOk;
  if (ext_num_new_col > 0)
    if (isColDataNull(options.log_options, ext_col_cost, ext_col_lower,
                      ext_col_upper))
      return BeersStatus::kError;
  if (ext_num_new_nz > 0)
    if (isMatrixDataNull(options.log_options, ext_a_start, ext_a_index,
                         ext_a_value))
      return BeersStatus::kError;

  BeersLp& lp = model_.lp_;
  BeersBasis& basis = basis_;
  BeersScale& scale = lp.scale_;
  bool& useful_basis = basis.useful;
  bool& lp_has_scaling = lp.scale_.has_scaling;

  // Check that if nonzeros are to be added then the model has a positive number
  // of rows
  if (lp.num_row_ <= 0 && ext_num_new_nz > 0) return BeersStatus::kError;

  // Record the new number of columns
  BeersInt newNumCol = lp.num_col_ + ext_num_new_col;

  BeersIndexCollection index_collection;
  index_collection.dimension_ = ext_num_new_col;
  index_collection.is_interval_ = true;
  index_collection.from_ = 0;
  index_collection.to_ = ext_num_new_col - 1;

  // Take a copy of the cost and bounds that can be normalised
  std::vector<double> local_colCost{ext_col_cost,
                                    ext_col_cost + ext_num_new_col};
  std::vector<double> local_colLower{ext_col_lower,
                                     ext_col_lower + ext_num_new_col};
  std::vector<double> local_colUpper{ext_col_upper,
                                     ext_col_upper + ext_num_new_col};

  bool local_has_infinite_cost = false;
  return_status = interpretCallStatus(
      options_.log_options,
      assessCosts(options, lp.num_col_, index_collection, local_colCost,
                  local_has_infinite_cost, options.infinite_cost),
      return_status, "assessCosts");
  if (return_status == BeersStatus::kError) return return_status;
  // Assess the column bounds
  return_status = interpretCallStatus(
      options_.log_options,
      assessBounds(options, "Col", lp.num_col_, index_collection,
                   local_colLower, local_colUpper, options.infinite_bound),
      return_status, "assessBounds");
  if (return_status == BeersStatus::kError) return return_status;
  // Append the columns to the LP vectors and matrix
  appendColsToLpVectors(lp, ext_num_new_col, local_colCost, local_colLower,
                        local_colUpper);
  // Form a column-wise BeersSparseMatrix of the new matrix columns so
  // that is easy to handle and, if there are nonzeros, it can be
  // normalised
  BeersSparseMatrix local_a_matrix;
  local_a_matrix.num_col_ = ext_num_new_col;
  local_a_matrix.num_row_ = lp.num_row_;
  local_a_matrix.format_ = MatrixFormat::kColwise;
  if (ext_num_new_nz) {
    local_a_matrix.start_ = {ext_a_start, ext_a_start + ext_num_new_col};
    local_a_matrix.start_.resize(ext_num_new_col + 1);
    local_a_matrix.start_[ext_num_new_col] = ext_num_new_nz;
    local_a_matrix.index_ = {ext_a_index, ext_a_index + ext_num_new_nz};
    local_a_matrix.value_ = {ext_a_value, ext_a_value + ext_num_new_nz};
    // Assess the matrix rows
    return_status =
        interpretCallStatus(options_.log_options,
                            local_a_matrix.assess(options.log_options, "LP",
                                                  options.small_matrix_value,
                                                  options.large_matrix_value),
                            return_status, "assessMatrix");
    if (return_status == BeersStatus::kError) return return_status;
  } else {
    // No nonzeros so, whether the constraint matrix is column-wise or
    // row-wise, adding the empty matrix is trivial. Complete the
    // setup of an empty column-wise BeersSparseMatrix of the new
    // matrix columns
    local_a_matrix.start_.assign(ext_num_new_col + 1, 0);
  }
  // Append the columns to LP matrix
  lp.a_matrix_.addCols(local_a_matrix);
  if (lp_has_scaling) {
    // Extend the column scaling factors
    scale.col.resize(newNumCol);
    for (BeersInt iCol = 0; iCol < ext_num_new_col; iCol++)
      scale.col[lp.num_col_ + iCol] = 1.0;
    scale.num_col = newNumCol;
    // Apply the existing row scaling to the new columns
    local_a_matrix.applyRowScale(scale);
    // Consider applying column scaling to the new columns.
    local_a_matrix.considerColScaling(options.allowed_matrix_scale_factor,
                                      &scale.col[lp.num_col_]);
  }
  // Update the basis corresponding to new nonbasic columns
  if (useful_basis) appendNonbasicColsToBasisInterface(ext_num_new_col);

  // Possibly add blank column names
  lp.addColNames("", ext_num_new_col);

  // Increase the number of columns in the LP
  lp.num_col_ += ext_num_new_col;
  assert(lpDimensionsOk("addCols", lp, options.log_options));

  // Interpret possible introduction of infinite costs
  lp.has_infinite_cost_ = lp.has_infinite_cost_ || local_has_infinite_cost;
  assert(lp.has_infinite_cost_ == lp.hasInfiniteCost(options.infinite_cost));

  // Deduce the consequences of adding new columns
  invalidateModelStatusSolutionAndInfo();

  // Determine any implications for simplex data
  simplexScansStale();
  simplex_->onAddCols(lp, basis_, local_a_matrix);

  // Extend any Hessian with zeros on the diagonal
  if (this->model_.hessian_.dim_)
    completeHessian(lp.num_col_, this->model_.hessian_);
  return return_status;
}

BeersStatus Beers::addRowsInterface(BeersInt ext_num_new_row,
                                    const double* ext_row_lower,
                                    const double* ext_row_upper,
                                    BeersInt ext_num_new_nz,
                                    const BeersInt* ext_ar_start,
                                    const BeersInt* ext_ar_index,
                                    const double* ext_ar_value) {
  // (parts the simplex solver answers from a state that follows the
  // edit itself stay pending)
  materialiseSimplexAnswer(kBeersSimplexPartAll & ~simplex_->partsKeptAcrossEdits());
  // addRows is fundamentally different from addCols, since the new
  // matrix data are held row-wise, so we have to insert data into the
  // column-wise matrix of the LP.
  BeersStatus return_status = BeersStatus::kOk;
  BeersOptions& options = options_;
  if (ext_num_new_row < 0) return BeersStatus::kError;
  if (ext_num_new_nz < 0) return BeersStatus::kError;
  if (ext_num_new_row == 0) return BeersStatus::kOk;
  if (ext_num_new_row > 0)
    if (isRowDataNull(options.log_options, ext_row_lower, ext_row_upper))
      return BeersStatus::kError;
  if (ext_num_new_nz > 0)
    if (isMatrixDataNull(options.log_options, ext_ar_start, ext_ar_index,
                         ext_ar_value))
      return BeersStatus::kError;

  BeersLp& lp = model_.lp_;
  BeersBasis& basis = basis_;
  BeersScale& scale = lp.scale_;
  bool& useful_basis = basis.useful;

  bool& lp_has_scaling = lp.scale_.has_scaling;

  // Check that if nonzeros are to be added then the model has a positive number
  // of columns
  if (lp.num_col_ <= 0 && ext_num_new_nz > 0) return BeersStatus::kError;

  // Record the new number of rows
  BeersInt newNumRow = lp.num_row_ + ext_num_new_row;

  BeersIndexCollection index_collection;
  index_collection.dimension_ = ext_num_new_row;
  index_collection.is_interval_ = true;
  index_collection.from_ = 0;
  index_collection.to_ = ext_num_new_row - 1;
  // Take a copy of the bounds that can be normalised
  std::vector<double> local_rowLower{ext_row_lower,
                                     ext_row_lower + ext_num_new_row};
  std::vector<double> local_rowUpper{ext_row_upper,
                                     ext_row_upper + ext_num_new_row};

  return_status = interpretCallStatus(
      options_.log_options,
      assessBounds(options, "Row", lp.num_row_, index_collection,
                   local_rowLower, local_rowUpper, options.infinite_bound),
      return_status, "assessBounds");
  if (return_status == BeersStatus::kError) return return_status;
  // Append the rows to the LP vectors
  appendRowsToLpVectors(lp, ext_num_new_row, local_rowLower, local_rowUpper);

  // Form a row-wise BeersSparseMatrix of the new matrix rows so that
  // is easy to handle and, if there are nonzeros, it can be
  // normalised
  BeersSparseMatrix local_ar_matrix;
  local_ar_matrix.num_col_ = lp.num_col_;
  local_ar_matrix.num_row_ = ext_num_new_row;
  local_ar_matrix.format_ = MatrixFormat::kRowwise;
  if (ext_num_new_nz) {
    local_ar_matrix.start_ = {ext_ar_start, ext_ar_start + ext_num_new_row};
    local_ar_matrix.start_.resize(ext_num_new_row + 1);
    local_ar_matrix.start_[ext_num_new_row] = ext_num_new_nz;
    local_ar_matrix.index_ = {ext_ar_index, ext_ar_index + ext_num_new_nz};
    local_ar_matrix.value_ = {ext_ar_value, ext_ar_value + ext_num_new_nz};
    // Assess the matrix columns
    return_status =
        interpretCallStatus(options_.log_options,
                            local_ar_matrix.assess(options.log_options, "LP",
                                                   options.small_matrix_value,
                                                   options.large_matrix_value),
                            return_status, "assessMatrix");
    if (return_status == BeersStatus::kError) return return_status;
  } else {
    // No nonzeros so, whether the constraint matrix is row-wise or
    // column-wise, adding the empty matrix is trivial. Complete the
    // setup of an empty row-wise BeersSparseMatrix of the new matrix
    // rows
    local_ar_matrix.start_.assign(ext_num_new_row + 1, 0);
  }
  // Append the rows to LP matrix
  lp.a_matrix_.addRows(local_ar_matrix);
  if (lp_has_scaling) {
    // Extend the row scaling factors
    scale.row.resize(newNumRow);
    for (BeersInt iRow = 0; iRow < ext_num_new_row; iRow++)
      scale.row[lp.num_row_ + iRow] = 1.0;
    scale.num_row = newNumRow;
    // Apply the existing column scaling to the new rows
    local_ar_matrix.applyColScale(scale);
    // Consider applying row scaling to the new rows.
    local_ar_matrix.considerRowScaling(options.allowed_matrix_scale_factor,
                                       &scale.row[lp.num_row_]);
  }
  // Update the basis corresponding to new basic rows
  if (useful_basis) appendBasicRowsToBasisInterface(ext_num_new_row);

  // Possibly add blank row names
  lp.addRowNames("", ext_num_new_row);

  // Increase the number of rows in the LP
  lp.num_row_ += ext_num_new_row;
  assert(lpDimensionsOk("addRows", lp, options.log_options));

  // Deduce the consequences of adding new rows
  invalidateModelStatusSolutionAndInfo();
  // Determine any implications for simplex data
  simplexScansStale();
  simplex_->onAddRows(lp, basis_, local_ar_matrix);

  return return_status;
}

static void deleteBasisEntries(std::vector<BeersBasisStatus>& status,
                               bool& deleted_basic, bool& deleted_nonbasic,
                               const BeersIndexCollection& index_collection,
                               const BeersInt entry_dim) {
  assert(ok(index_collection));
  assert(static_cast<size_t>(entry_dim) == status.size());
  BeersInt from_k;
  BeersInt to_k;
  limits(index_collection, from_k, to_k);
  if (from_k > to_k) return;

  BeersInt delete_from_entry;
  BeersInt delete_to_entry;
  BeersInt keep_from_entry;
  BeersInt keep_to_entry = -1;
  BeersInt current_set_entry = 0;
  BeersInt new_num_entry = 0;
  deleted_basic = false;
  deleted_nonbasic = false;
  for (BeersInt k = from_k; k <= to_k; k++) {
    updateOutInIndex(index_collection, delete_from_entry, delete_to_entry,
                     keep_from_entry, keep_to_entry, current_set_entry);
    // Account for the initial entries being kept
    if (k == from_k) new_num_entry = delete_from_entry;
    // Identify whether a basic or a nonbasic entry has been deleted
    for (BeersInt entry = delete_from_entry; entry <= delete_to_entry;
         entry++) {
      if (status[entry] == BeersBasisStatus::kBasic) {
        deleted_basic = true;
      } else {
        deleted_nonbasic = true;
      }
    }
    if (delete_to_entry >= entry_dim - 1) break;
    for (BeersInt entry = keep_from_entry; entry <= keep_to_entry; entry++) {
      status[new_num_entry] = status[entry];
      new_num_entry++;
    }
    if (keep_to_entry >= entry_dim - 1) break;
  }
  status.resize(new_num_entry);
}

static void deleteBasisCols(BeersBasis& basis,
                            const BeersIndexCollection& index_collection,
                            const BeersInt original_num_col) {
  bool deleted_basic;
  bool deleted_nonbasic;
  deleteBasisEntries(basis.col_status, deleted_basic, deleted_nonbasic,
                     index_collection, original_num_col);
  if (deleted_basic) basis.valid = false;
}

static void deleteBasisRows(BeersBasis& basis,
                            const BeersIndexCollection& index_collection,
                            const BeersInt original_num_row) {
  bool deleted_basic;
  bool deleted_nonbasic;
  deleteBasisEntries(basis.row_status, deleted_basic, deleted_nonbasic,
                     index_collection, original_num_row);
  if (deleted_nonbasic) basis.valid = false;
}

void Beers::deleteColsInterface(BeersIndexCollection& index_collection) {
  // (parts the simplex solver answers from a state that follows the
  // edit itself stay pending)
  materialiseSimplexAnswer(kBeersSimplexPartAll & ~simplex_->partsKeptAcrossEdits());
  BeersLp& lp = model_.lp_;
  BeersBasis& basis = basis_;
  lp.ensureColwise();

  // Keep a copy of the original number of columns to check whether
  // any columns have been removed, and if there is mask to be updated
  BeersInt original_num_col = lp.num_col_;

  lp.deleteCols(index_collection);
  model_.hessian_.deleteCols(index_collection);
  // Bail out if no columns were actually deleted
  if (lp.num_col_ == original_num_col) return;

  assert(lp.num_col_ < original_num_col);

  // Push the deletion through the bilevel annotations, whose entries index
  // this LP's column space.  Built here, BEFORE the is_mask_ rewrite at the
  // end of this method destroys the incoming mask.
  if (!lp.bilevel_.empty()) {
    const std::vector<BeersInt> col_map =
        buildDeleteIndexMap(index_collection, original_num_col);
    deleteBilevelAnnotations(lp, &col_map, nullptr, options_.log_options);
  }

  // Nontrivial deletion so reset the model_status and update any
  // Beers basis
  model_status_ = BeersModelStatus::kNotset;
  if (basis_.useful) {
    assert(basis_.col_status.size() == static_cast<size_t>(original_num_col));
    // Have a full set of column basis status values, so maintain
    // them, and only invalidate the basis if a basic column has been
    // deleted
    deleteBasisCols(basis_, index_collection, original_num_col);
  } else {
    assert(!basis.valid);
  }

  if (lp.scale_.has_scaling) {
    deleteScale(lp.scale_.col, index_collection);
    lp.scale_.col.resize(lp.num_col_);
    lp.scale_.num_col = lp.num_col_;
  }
  // Deduce the consequences of deleting columns
  invalidateModelStatusSolutionAndInfo();

  // Determine any implications for simplex data
  simplexScansStale();
  simplex_->onDeleteCols(lp, index_collection);

  if (index_collection.is_mask_) {
    // Set the mask values to indicate the new index value of the
    // remaining columns
    BeersInt new_col = 0;
    for (BeersInt col = 0; col < original_num_col; col++) {
      if (!index_collection.mask_[col]) {
        index_collection.mask_[col] = new_col;
        new_col++;
      } else {
        index_collection.mask_[col] = -1;
      }
    }
    assert(new_col == lp.num_col_);
  }
  assert(lpDimensionsOk("deleteCols", lp, options_.log_options));
  lp.col_hash_.name2index.clear();
}

void Beers::deleteRowsInterface(BeersIndexCollection& index_collection) {
  // (parts the simplex solver answers from a state that follows the
  // edit itself stay pending)
  materialiseSimplexAnswer(kBeersSimplexPartAll & ~simplex_->partsKeptAcrossEdits());
  BeersLp& lp = model_.lp_;
  BeersBasis& basis = basis_;
  lp.ensureColwise();
  // Keep a copy of the original number of rows to check whether
  // any rows have been removed, and if there is mask to be updated
  BeersInt original_num_row = lp.num_row_;

  lp.deleteRows(index_collection);
  // Bail out if no rows were actually deleted
  if (lp.num_row_ == original_num_row) return;

  assert(lp.num_row_ < original_num_row);

  // Push the deletion through the bilevel annotations, whose row_pairs index
  // this LP's row space (see deleteColsInterface for the mask ordering).
  if (!lp.bilevel_.empty()) {
    const std::vector<BeersInt> row_map =
        buildDeleteIndexMap(index_collection, original_num_row);
    deleteBilevelAnnotations(lp, nullptr, &row_map, options_.log_options);
  }

  // Nontrivial deletion so reset the model_status and update any
  // Beers basis
  model_status_ = BeersModelStatus::kNotset;
  if (basis_.useful) {
    assert(basis_.row_status.size() == static_cast<size_t>(original_num_row));
    // Have a full set of row basis status values, so maintain them,
    // and only invalidate the basis if a nonbasic row has been
    // deleted
    deleteBasisRows(basis_, index_collection, original_num_row);
  } else {
    assert(!basis.valid);
  }

  if (lp.scale_.has_scaling) {
    deleteScale(lp.scale_.row, index_collection);
    lp.scale_.row.resize(lp.num_row_);
    lp.scale_.num_row = lp.num_row_;
  }
  // Deduce the consequences of deleting rows
  invalidateModelStatusSolutionAndInfo();

  // Determine any implications for simplex data
  simplexScansStale();
  simplex_->onDeleteRows(lp, index_collection);
  if (index_collection.is_mask_) {
    BeersInt new_row = 0;
    for (BeersInt row = 0; row < original_num_row; row++) {
      if (!index_collection.mask_[row]) {
        index_collection.mask_[row] = new_row;
        new_row++;
      } else {
        index_collection.mask_[row] = -1;
      }
    }
    assert(new_row == lp.num_row_);
  }
  assert(lpDimensionsOk("deleteRows", lp, options_.log_options));
  lp.row_hash_.name2index.clear();
}

void Beers::getColsInterface(const BeersIndexCollection& index_collection,
                             BeersInt& num_col, double* cost, double* lower,
                             double* upper, BeersInt& num_nz, BeersInt* start,
                             BeersInt* index, double* value) const {
  const BeersLp& lp = model_.lp_;
  if (lp.a_matrix_.isColwise()) {
    getSubVectors(index_collection, lp.num_col_, lp.col_cost_.data(),
                  lp.col_lower_.data(), lp.col_upper_.data(), lp.a_matrix_,
                  num_col, cost, lower, upper, num_nz, start, index, value);
  } else {
    getSubVectorsTranspose(index_collection, lp.num_col_, lp.col_cost_.data(),
                           lp.col_lower_.data(), lp.col_upper_.data(),
                           lp.a_matrix_, num_col, cost, lower, upper, num_nz,
                           start, index, value);
  }
}

void Beers::getRowsInterface(const BeersIndexCollection& index_collection,
                             BeersInt& num_row, double* lower, double* upper,
                             BeersInt& num_nz, BeersInt* start, BeersInt* index,
                             double* value) const {
  const BeersLp& lp = model_.lp_;
  if (lp.a_matrix_.isColwise()) {
    getSubVectorsTranspose(index_collection, lp.num_row_, nullptr,
                           lp.row_lower_.data(), lp.row_upper_.data(),
                           lp.a_matrix_, num_row, nullptr, lower, upper, num_nz,
                           start, index, value);
  } else {
    getSubVectors(index_collection, lp.num_row_, nullptr, lp.row_lower_.data(),
                  lp.row_upper_.data(), lp.a_matrix_, num_row, nullptr, lower,
                  upper, num_nz, start, index, value);
  }
}

void Beers::getCoefficientInterface(const BeersInt ext_row,
                                    const BeersInt ext_col,
                                    double& value) const {
  const BeersLp& lp = model_.lp_;
  assert(0 <= ext_row && ext_row < lp.num_row_);
  assert(0 <= ext_col && ext_col < lp.num_col_);
  value = 0;

  if (lp.a_matrix_.isColwise()) {
    for (BeersInt el = lp.a_matrix_.start_[ext_col];
         el < lp.a_matrix_.start_[ext_col + 1]; el++) {
      if (lp.a_matrix_.index_[el] == ext_row) {
        value = lp.a_matrix_.value_[el];
        break;
      }
    }
  } else {
    for (BeersInt el = lp.a_matrix_.start_[ext_row];
         el < lp.a_matrix_.start_[ext_row + 1]; el++) {
      if (lp.a_matrix_.index_[el] == ext_col) {
        value = lp.a_matrix_.value_[el];
        break;
      }
    }
  }
}

BeersStatus Beers::changeIntegralityInterface(
    BeersIndexCollection& index_collection, const BeersVarType* integrality) {
  BeersInt num_integrality = dataSize(index_collection);
  // If a non-positive number of integrality (may) need changing nothing needs
  // to be done
  if (num_integrality <= 0) return BeersStatus::kOk;
  if (beersVarTypeUserDataNotNull(options_.log_options, integrality,
                                  "column integrality"))
    return BeersStatus::kError;
  // Take a copy of the integrality that can be normalised
  std::vector<BeersVarType> local_integrality{integrality,
                                              integrality + num_integrality};
  // If changing the integrality for a set of columns, verify that the
  // set entries are in ascending order
  if (index_collection.is_set_)
    assert(increasingSetOk(index_collection.set_, 0,
                           index_collection.dimension_, true));
  BeersStatus return_status = changeLpIntegrality(model_.lp_, index_collection,
                                                  local_integrality, options_);
  assert(return_status != BeersStatus::kError);
  // Deduce the consequences of new integrality
  invalidateModelStatus();
  return return_status;
}

BeersStatus Beers::changeCostsInterface(BeersIndexCollection& index_collection,
                                        const double* cost,
                                        const BeersInt* order) {
  BeersInt num_cost = dataSize(index_collection);
  // If a non-positive number of costs (may) need changing nothing needs to be
  // done
  if (num_cost <= 0) return BeersStatus::kOk;
  if (doubleUserDataNotNull(options_.log_options, cost, "column costs"))
    return BeersStatus::kError;
  // Take a copy of the cost that can be normalised
  std::vector<double> local_colCost{cost, cost + num_cost};
  BeersStatus return_status = BeersStatus::kOk;
  bool local_has_infinite_cost = false;
  return_status = interpretCallStatus(
      options_.log_options,
      assessCosts(options_, 0, index_collection, local_colCost,
                  local_has_infinite_cost, options_.infinite_cost),
      return_status, "assessCosts");
  if (return_status == BeersStatus::kError) return return_status;
  BeersLp& lp = model_.lp_;
  changeLpCosts(lp, index_collection, local_colCost, options_.infinite_cost);

  // Interpret possible introduction of infinite costs
  lp.has_infinite_cost_ = lp.has_infinite_cost_ || local_has_infinite_cost;
  assert(lp.has_infinite_cost_ == lp.hasInfiniteCost(options_.infinite_cost));

  // Deduce the consequences of new costs
  invalidateModelStatusSolutionAndInfo();
  // Determine any implications for simplex data
  simplex_->onChangeCosts(lp, index_collection, order);
  return BeersStatus::kOk;
}

bool Beers::feasibleWrtBounds(const bool columns) const {
  if (this->info_.primal_solution_status != kSolutionStatusFeasible)
    return false;
  materialiseSimplexAnswer(kBeersSimplexPartPrimal);
  const BeersLp& lp = model_.lp_;
  const double primal_feasibility_tolerance =
      this->options_.primal_feasibility_tolerance;
  std::vector<double> value =
      columns ? this->solution_.col_value : this->solution_.row_value;
  std::vector<double> lower = columns ? lp.col_lower_ : lp.row_lower_;
  std::vector<double> upper = columns ? lp.col_upper_ : lp.row_upper_;
  BeersInt dim = columns ? lp.num_col_ : lp.num_row_;
  for (BeersInt iX = 0; iX < dim; iX++) {
    if (value[iX] < lower[iX] - primal_feasibility_tolerance) return false;
    if (value[iX] > upper[iX] + primal_feasibility_tolerance) return false;
  }
  return true;
}

BeersStatus Beers::changeColBoundsInterface(
    BeersIndexCollection& index_collection, const double* col_lower,
    const double* col_upper, const BeersInt* order) {
  BeersInt num_col_bounds = dataSize(index_collection);
  // If a non-positive number of costs (may) need changing nothing needs to be
  // done
  if (num_col_bounds <= 0) return BeersStatus::kOk;
  bool null_data = false;
  null_data = doubleUserDataNotNull(options_.log_options, col_lower,
                                    "column lower bounds") ||
              null_data;
  null_data = doubleUserDataNotNull(options_.log_options, col_upper,
                                    "column upper bounds") ||
              null_data;
  if (null_data) return BeersStatus::kError;
  // Take a copy of the cost that can be normalised
  std::vector<double> local_colLower{col_lower, col_lower + num_col_bounds};
  std::vector<double> local_colUpper{col_upper, col_upper + num_col_bounds};
  // If changing the bounds for a set of columns, ensure that the
  // set and data are in ascending order
  if (index_collection.is_set_)
    sortSetData(index_collection.set_num_entries_, index_collection.set_,
                col_lower, col_upper, NULL, local_colLower.data(),
                local_colUpper.data(), NULL);
  BeersStatus return_status = BeersStatus::kOk;
  return_status = interpretCallStatus(
      options_.log_options,
      assessBounds(options_, "col", 0, index_collection, local_colLower,
                   local_colUpper, options_.infinite_bound),
      return_status, "assessBounds");
  if (return_status == BeersStatus::kError) return return_status;
  BeersLp& lp = model_.lp_;

  const BeersInt crossed_before =
      simplex_crossed_ >= 0 ? simplexCrossedAmong(index_collection, true) : 0;
  changeLpColBounds(lp, index_collection, local_colLower, local_colUpper);
  if (simplex_crossed_ >= 0)
    simplex_crossed_ +=
        simplexCrossedAmong(index_collection, true) - crossed_before;
  // Update HiGHS basis status and (any) simplex move status of
  // nonbasic variables whose bounds have changed; the bound hook
  // receives the basis. A basis the simplex solver holds back stays
  // with it: it answers that basis for the new bounds itself.
  if (!(simplex_pending_ & kBeersSimplexPartBasis))
    setNonbasicStatusInterface(index_collection, true);
  // Deduce the consequences of new col bounds
  if (!this->basis_.useful && feasibleWrtBounds()) {
    // Retain the solution if there's no basis, and the solution is
    // feasible
    invalidateModelStatusAndInfo();
  } else {
    // Invalidate the solution
    invalidateModelStatusSolutionAndInfo();
  }
  // Determine any implications for simplex data
  simplex_->onChangeColBounds(lp, basis_, index_collection, order);
  return BeersStatus::kOk;
}

BeersStatus Beers::changeRowBoundsInterface(
    BeersIndexCollection& index_collection, const double* lower,
    const double* upper, const BeersInt* order) {
  BeersInt num_row_bounds = dataSize(index_collection);
  // If a non-positive number of costs (may) need changing nothing needs to be
  // done
  if (num_row_bounds <= 0) return BeersStatus::kOk;
  bool null_data = false;
  null_data =
      doubleUserDataNotNull(options_.log_options, lower, "row lower bounds") ||
      null_data;
  null_data =
      doubleUserDataNotNull(options_.log_options, upper, "row upper bounds") ||
      null_data;
  if (null_data) return BeersStatus::kError;
  // Take a copy of the cost that can be normalised
  std::vector<double> local_rowLower{lower, lower + num_row_bounds};
  std::vector<double> local_rowUpper{upper, upper + num_row_bounds};
  // If changing the bounds for a set of rows, ensure that the
  // set and data are in ascending order
  if (index_collection.is_set_)
    sortSetData(index_collection.set_num_entries_, index_collection.set_, lower,
                upper, NULL, local_rowLower.data(), local_rowUpper.data(),
                NULL);
  BeersStatus return_status = BeersStatus::kOk;
  return_status = interpretCallStatus(
      options_.log_options,
      assessBounds(options_, "row", 0, index_collection, local_rowLower,
                   local_rowUpper, options_.infinite_bound),
      return_status, "assessBounds");
  if (return_status == BeersStatus::kError) return return_status;
  BeersLp& lp = model_.lp_;

  const BeersInt crossed_before =
      simplex_crossed_ >= 0 ? simplexCrossedAmong(index_collection, false)
                            : 0;
  changeLpRowBounds(lp, index_collection, local_rowLower, local_rowUpper);
  if (simplex_crossed_ >= 0)
    simplex_crossed_ +=
        simplexCrossedAmong(index_collection, false) - crossed_before;
  // Update HiGHS basis status and (any) simplex move status of
  // nonbasic variables whose bounds have changed; the bound hook
  // receives the basis. A basis the simplex solver holds back stays
  // with it: it answers that basis for the new bounds itself.
  if (!(simplex_pending_ & kBeersSimplexPartBasis))
    setNonbasicStatusInterface(index_collection, false);
  // Deduce the consequences of new row bounds
  if (!this->basis_.useful && feasibleWrtBounds(false)) {
    // Retain the solution if there's no basis, and the solution is
    // feasible
    invalidateModelStatusAndInfo();
  } else {
    // Invalidate the solution
    invalidateModelStatusSolutionAndInfo();
  }
  // Determine any implications for simplex data
  simplex_->onChangeRowBounds(lp, basis_, index_collection, order);
  return BeersStatus::kOk;
}

// Change a single coefficient in the matrix
void Beers::changeCoefficientInterface(const BeersInt ext_row,
                                       const BeersInt ext_col,
                                       const double ext_new_value) {
  // (parts the simplex solver answers from a state that follows the
  // edit itself stay pending)
  materialiseSimplexAnswer(kBeersSimplexPartBasis & ~simplex_->partsKeptAcrossEdits());
  BeersLp& lp = model_.lp_;
  // Ensure that the LP is column-wise
  lp.ensureColwise();
  assert(0 <= ext_row && ext_row < lp.num_row_);
  assert(0 <= ext_col && ext_col < lp.num_col_);
  const bool zero_new_value =
      std::fabs(ext_new_value) <= options_.small_matrix_value;
  changeLpMatrixCoefficient(lp, ext_row, ext_col, ext_new_value,
                            zero_new_value);
  // Deduce the consequences of a changed element
  //
  // ToDo: Can do something more intelligent if element is in nonbasic
  // column
  //
  const bool basic_column =
      this->basis_.col_status[ext_col] == BeersBasisStatus::kBasic;
  //
  // For now, treat it as if it's a new row
  invalidateModelStatusSolutionAndInfo();

  if (basic_column) {
    // Basis is retained, but is has to be viewed as alien, since the
    // basis matrix has changed
    this->basis_.was_alien = true;
    this->basis_.alien = true;
  }

  // Determine any implications for simplex data
  simplexScansStale();
  simplex_->onChangeCoefficient(lp, ext_row, ext_col,
                                zero_new_value ? 0.0 : ext_new_value);
}

BeersStatus Beers::scaleColInterface(const BeersInt col,
                                     const double scale_value) {
  materialiseSimplexAnswer(kBeersSimplexPartBasis);
  BeersStatus return_status = BeersStatus::kOk;
  BeersLp& lp = model_.lp_;
  BeersBasis& basis = basis_;

  // Ensure that the LP is column-wise
  lp.ensureColwise();
  if (col < 0) return BeersStatus::kError;
  if (col >= lp.num_col_) return BeersStatus::kError;
  if (!scale_value) return BeersStatus::kError;

  return_status = interpretCallStatus(options_.log_options,
                                      applyScalingToLpCol(lp, col, scale_value),
                                      return_status, "applyScalingToLpCol");
  if (return_status == BeersStatus::kError) return return_status;

  if (scale_value < 0 && basis.valid) {
    // Negative, so flip any nonbasic status
    if (basis.col_status[col] == BeersBasisStatus::kLower) {
      basis.col_status[col] = BeersBasisStatus::kUpper;
    } else if (basis.col_status[col] == BeersBasisStatus::kUpper) {
      basis.col_status[col] = BeersBasisStatus::kLower;
    }
  }
  // Deduce the consequences of a scaled column
  invalidateModelStatusSolutionAndInfo();

  // Determine any implications for simplex data
  simplexScansStale();
  simplex_->onScaleCol(lp, col, scale_value);
  return BeersStatus::kOk;
}

BeersStatus Beers::scaleRowInterface(const BeersInt row,
                                     const double scale_value) {
  materialiseSimplexAnswer(kBeersSimplexPartBasis);
  BeersStatus return_status = BeersStatus::kOk;
  BeersLp& lp = model_.lp_;
  BeersBasis& basis = basis_;

  // Ensure that the LP is column-wise
  lp.ensureColwise();

  if (row < 0) return BeersStatus::kError;
  if (row >= lp.num_row_) return BeersStatus::kError;
  if (!scale_value) return BeersStatus::kError;

  return_status = interpretCallStatus(options_.log_options,
                                      applyScalingToLpRow(lp, row, scale_value),
                                      return_status, "applyScalingToLpRow");
  if (return_status == BeersStatus::kError) return return_status;

  if (scale_value < 0 && basis.valid) {
    // Negative, so flip any nonbasic status
    if (basis.row_status[row] == BeersBasisStatus::kLower) {
      basis.row_status[row] = BeersBasisStatus::kUpper;
    } else if (basis.row_status[row] == BeersBasisStatus::kUpper) {
      basis.row_status[row] = BeersBasisStatus::kLower;
    }
  }
  // Deduce the consequences of a scaled row
  invalidateModelStatusSolutionAndInfo();

  // Determine any implications for simplex data
  simplexScansStale();
  simplex_->onScaleRow(lp, row, scale_value);
  return BeersStatus::kOk;
}

void Beers::setNonbasicStatusInterface(
    const BeersIndexCollection& index_collection, const bool columns) {
  BeersBasis& beers_basis = basis_;
  if (!beers_basis.valid) return;
  BeersLp& lp = model_.lp_;

  assert(ok(index_collection));
  BeersInt from_k;
  BeersInt to_k;
  limits(index_collection, from_k, to_k);
  BeersInt ix_dim;
  if (columns) {
    ix_dim = lp.num_col_;
  } else {
    ix_dim = lp.num_row_;
  }
  // Surely this is checked elsewhere
  assert(0 <= from_k && to_k < ix_dim);
  assert(from_k <= to_k);
  BeersInt set_from_ix;
  BeersInt set_to_ix;
  BeersInt ignore_from_ix;
  BeersInt ignore_to_ix = -1;
  BeersInt current_set_entry = 0;
  // Given a basic-nonbasic partition, all status settings are defined
  // by the bounds unless boxed, in which case any definitive (ie not
  // just kNonbasic) existing status is retained. Otherwise, set to
  // bound nearer to zero. The simplex solver derives its own nonbasic
  // moves from these statuses when it is told of the bound change.
  for (BeersInt k = from_k; k <= to_k; k++) {
    updateOutInIndex(index_collection, set_from_ix, set_to_ix, ignore_from_ix,
                     ignore_to_ix, current_set_entry);
    assert(set_to_ix < ix_dim);
    assert(ignore_to_ix < ix_dim);
    if (columns) {
      for (BeersInt iCol = set_from_ix; iCol <= set_to_ix; iCol++) {
        if (beers_basis.col_status[iCol] == BeersBasisStatus::kBasic) continue;
        // Nonbasic column
        double lower = lp.col_lower_[iCol];
        double upper = lp.col_upper_[iCol];
        BeersBasisStatus status = beers_basis.col_status[iCol];
        if (lower == upper) {
          if (status == BeersBasisStatus::kNonbasic)
            status = BeersBasisStatus::kLower;
        } else if (!beers_isInfinity(-lower)) {
          // Finite lower bound so boxed or lower
          if (!beers_isInfinity(upper)) {
            // Finite upper bound so boxed
            if (status == BeersBasisStatus::kNonbasic) {
              // No definitive status, so set to bound nearer to zero
              if (fabs(lower) < fabs(upper)) {
                status = BeersBasisStatus::kLower;
              } else {
                status = BeersBasisStatus::kUpper;
              }
            }
          } else {
            // Lower (since upper bound is infinite)
            status = BeersBasisStatus::kLower;
          }
        } else if (!beers_isInfinity(upper)) {
          // Upper
          status = BeersBasisStatus::kUpper;
        } else {
          // FREE
          status = BeersBasisStatus::kZero;
        }
        beers_basis.col_status[iCol] = status;
      }
    } else {
      for (BeersInt iRow = set_from_ix; iRow <= set_to_ix; iRow++) {
        if (beers_basis.row_status[iRow] == BeersBasisStatus::kBasic) continue;
        // Nonbasic column
        double lower = lp.row_lower_[iRow];
        double upper = lp.row_upper_[iRow];
        BeersBasisStatus status = beers_basis.row_status[iRow];
        if (lower == upper) {
          if (status == BeersBasisStatus::kNonbasic)
            status = BeersBasisStatus::kLower;
        } else if (!beers_isInfinity(-lower)) {
          // Finite lower bound so boxed or lower
          if (!beers_isInfinity(upper)) {
            // Finite upper bound so boxed
            if (status == BeersBasisStatus::kNonbasic) {
              // No definitive status, so set to bound nearer to zero
              if (fabs(lower) < fabs(upper)) {
                status = BeersBasisStatus::kLower;
              } else {
                status = BeersBasisStatus::kUpper;
              }
            }
          } else {
            // Lower (since upper bound is infinite)
            status = BeersBasisStatus::kLower;
          }
        } else if (!beers_isInfinity(upper)) {
          // Upper
          status = BeersBasisStatus::kUpper;
        } else {
          // FREE
          status = BeersBasisStatus::kZero;
        }
        beers_basis.row_status[iRow] = status;
      }
    }
    if (ignore_to_ix >= ix_dim - 1) break;
  }
}

void Beers::appendNonbasicColsToBasisInterface(const BeersInt ext_num_new_col) {
  if (ext_num_new_col == 0) return;
  BeersBasis& beers_basis = basis_;
  if (!beers_basis.useful) return;
  BeersLp& lp = model_.lp_;

  assert(beers_basis.col_status.size() == static_cast<size_t>(lp.num_col_));
  assert(beers_basis.row_status.size() == static_cast<size_t>(lp.num_row_));

  // Add nonbasic structurals
  BeersInt newNumCol = lp.num_col_ + ext_num_new_col;
  beers_basis.col_status.resize(newNumCol);
  // Make any new columns nonbasic
  for (BeersInt iCol = lp.num_col_; iCol < newNumCol; iCol++) {
    double lower = lp.col_lower_[iCol];
    double upper = lp.col_upper_[iCol];
    BeersBasisStatus status = BeersBasisStatus::kNonbasic;
    if (lower == upper) {
      // Fixed
      status = BeersBasisStatus::kLower;
    } else if (!beers_isInfinity(-lower)) {
      // Finite lower bound so boxed or lower
      if (!beers_isInfinity(upper)) {
        // Finite upper bound so boxed
        if (fabs(lower) < fabs(upper)) {
          status = BeersBasisStatus::kLower;
        } else {
          status = BeersBasisStatus::kUpper;
        }
      } else {
        // Lower (since upper bound is infinite)
        status = BeersBasisStatus::kLower;
      }
    } else if (!beers_isInfinity(upper)) {
      // Upper
      status = BeersBasisStatus::kUpper;
    } else {
      // FREE
      status = BeersBasisStatus::kZero;
    }
    assert(status != BeersBasisStatus::kNonbasic);
    beers_basis.col_status[iCol] = status;
  }
}

void Beers::appendBasicRowsToBasisInterface(const BeersInt ext_num_new_row) {
  if (ext_num_new_row == 0) return;
  BeersBasis& beers_basis = basis_;
  if (!beers_basis.useful) return;
  BeersLp& lp = model_.lp_;

  assert(beers_basis.col_status.size() == static_cast<size_t>(lp.num_col_));
  assert(beers_basis.row_status.size() == static_cast<size_t>(lp.num_row_));

  // Add basic logicals
  // Add the new rows to the Beers basis
  BeersInt newNumRow = lp.num_row_ + ext_num_new_row;
  beers_basis.row_status.resize(newNumRow);
  for (BeersInt iRow = lp.num_row_; iRow < newNumRow; iRow++)
    beers_basis.row_status[iRow] = BeersBasisStatus::kBasic;
}

// Get the basic variables, performing INVERT if necessary
BeersStatus Beers::getBasicVariablesInterface(BeersInt* basic_variables) {
  materialiseSimplexAnswer(kBeersSimplexPartBasis);
  BeersStatus return_status = BeersStatus::kOk;
  BeersLp& lp = model_.lp_;
  BeersInt num_row = lp.num_row_;
  BeersInt num_col = lp.num_col_;
  // For an LP with no rows the solution is vacuous
  if (num_row == 0) return return_status;
  if (!basis_.valid) {
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "getBasicVariables called without a HiGHS basis\n");
    return BeersStatus::kError;
  }
  selectSimplexSolver();
  if (!simplex_->hasInvert()) {
    // The LP has no invert to use, so have to set one up, but only
    // for the current basis, so return_value is the rank deficiency.
    BeersLpSolverObject solver_object(lp, basis_, solution_, info_,
                                      ekk_instance_, *simplex_, callback_,
                                      options_, timer_);
    solver_object.setProfiling(this->profiling_);
    const bool only_from_known_basis = true;
    return_status = interpretCallStatus(
        options_.log_options,
        simplex_->formBasisAndFactor(solver_object, only_from_known_basis),
        return_status, "formSimplexLpBasisAndFactor");
    if (return_status != BeersStatus::kOk) return return_status;
  }
  const BeersInt* basic_index = simplex_->basicIndex();
  for (BeersInt row = 0; row < num_row; row++) {
    BeersInt var = basic_index[row];
    if (var < num_col) {
      basic_variables[row] = var;
    } else {
      basic_variables[row] = -(1 + var - num_col);
    }
  }
  return return_status;
}

// Solve (transposed) system involving the basis matrix

BeersStatus Beers::basisSolveInterface(const vector<double>& rhs,
                                       double* solution_vector,
                                       BeersInt* solution_num_nz,
                                       BeersInt* solution_indices,
                                       bool transpose) {
  BeersStatus return_status = BeersStatus::kOk;
  BeersLp& lp = model_.lp_;
  BeersInt num_row = lp.num_row_;
  // For an LP with no rows the solution is vacuous
  if (num_row == 0) return return_status;
  // The simplex solver must have an INVERT
  assert(simplex_->hasInvert());
  assert(!lp.is_moved_);
  // Set up solve vector with suitably scaled RHS
  HVector solve_vector;
  solve_vector.setup(num_row);
  solve_vector.clear();
  BeersInt rhs_num_nz = 0;
  for (BeersInt iRow = 0; iRow < num_row; iRow++) {
    if (rhs[iRow]) {
      solve_vector.index[rhs_num_nz++] = iRow;
      solve_vector.array[iRow] = rhs[iRow];
    }
  }
  solve_vector.count = rhs_num_nz;
  //
  // Note that solve_vector.count is just used to determine whether
  // hyper-sparse solves should be used. The indices of the nonzeros
  // in the solution are always accumulated. There's no switch (such
  // as setting solve_vector.count = num_row+1) to not do this.
  //
  simplex_->basisSolve(lp, solve_vector, transpose);
  // Extract the solution
  if (solution_indices == NULL) {
    // Nonzeros in the solution not required
    if (solve_vector.count > num_row) {
      // Solution nonzeros not known
      for (BeersInt iRow = 0; iRow < num_row; iRow++) {
        solution_vector[iRow] = solve_vector.array[iRow];
      }
    } else {
      // Solution nonzeros are known
      for (BeersInt iRow = 0; iRow < num_row; iRow++) solution_vector[iRow] = 0;
      for (BeersInt iX = 0; iX < solve_vector.count; iX++) {
        BeersInt iRow = solve_vector.index[iX];
        solution_vector[iRow] = solve_vector.array[iRow];
      }
    }
  } else {
    // Nonzeros in the solution are required
    if (solve_vector.count > num_row) {
      // Solution nonzeros not known
      solution_num_nz = 0;
      for (BeersInt iRow = 0; iRow < num_row; iRow++) {
        solution_vector[iRow] = 0;
        if (solve_vector.array[iRow]) {
          solution_vector[iRow] = solve_vector.array[iRow];
          solution_indices[*solution_num_nz++] = iRow;
        }
      }
    } else {
      // Solution nonzeros are known
      for (BeersInt iRow = 0; iRow < num_row; iRow++) solution_vector[iRow] = 0;
      for (BeersInt iX = 0; iX < solve_vector.count; iX++) {
        BeersInt iRow = solve_vector.index[iX];
        solution_vector[iRow] = solve_vector.array[iRow];
        solution_indices[iX] = iRow;
      }
      *solution_num_nz = solve_vector.count;
    }
  }
  return BeersStatus::kOk;
}

void Beers::zeroIterationCounts() {
  info_.simplex_iteration_count = 0;
  info_.ipm_iteration_count = 0;
  info_.crossover_iteration_count = 0;
}

BeersStatus Beers::getDualRayInterface(bool& has_dual_ray,
                                       double* dual_ray_value) {
  BeersStatus return_status = BeersStatus::kOk;
  BeersLp& lp = model_.lp_;
  BeersInt num_row = lp.num_row_;
  // For an LP with no rows the dual ray is vacuous
  if (num_row == 0) return return_status;
  bool has_invert = simplex_->hasInvert();
  assert(!lp.is_moved_);
  has_dual_ray = simplex_->dualRayRecord().index != kNoRayIndex;

  // Declare identifiers to save column costs, integrality, any
  // Hessian and the presolve setting, and a flag to know when they
  // should be recovered
  std::vector<double> col_cost;
  BeersHessian hessian;
  bool solve_relaxation;
  std::string presolve;
  bool solve_feasibility_problem = false;
  const bool is_qp = model_.isQp();

  if (dual_ray_value != NULL) {
    // User wants a dual ray whatever
    if (!has_dual_ray || !has_invert) {
      // No dual ray is known, or no INVERT to compute it
      //
      // No point in trying to get a dual ray if the model status is
      // optimal
      if (this->model_status_ == BeersModelStatus::kOptimal) {
        beersLogUser(options_.log_options, BeersLogType::kInfo,
                     "Model status is optimal, so no dual ray is available\n");
        return return_status;
      }
      beersLogUser(options_.log_options, BeersLogType::kInfo,
                   "Solving LP to try to compute dual ray\n");
      // Save the column costs, integrality, any Hessian and the
      // presolve setting
      col_cost = lp.col_cost_;
      if (is_qp) hessian = model_.hessian_;
      this->getOptionValue("presolve", presolve);
      this->getOptionValue("solve_relaxation", solve_relaxation);
      solve_feasibility_problem = true;
      // Zero the costs, integrality and Hessian
      std::vector<double> zero_costs;
      zero_costs.assign(lp.num_col_, 0);
      // Take a copy of the primal ray record, since this will be
      // cleared by calling changeColsCost
      BeersRayRecord primal_ray_record =
          this->simplex_->primalRayRecord().getRayRecord();
      BeersStatus status =
          this->changeColsCost(0, lp.num_col_ - 1, zero_costs.data());
      assert(status == BeersStatus::kOk);
      if (is_qp) {
        BeersHessian zero_hessian;
        this->passHessian(zero_hessian);
      }
      this->setOptionValue("presolve", kBeersOffString);
      this->setOptionValue("solve_relaxation", true);
      BeersStatus call_status = this->run();
      if (call_status != BeersStatus::kOk) return_status = call_status;
      // Reinstate the primal ray record, which the zero-cost solve does
      // not describe (a simplex solver clears its records at a solve)
      this->simplex_->primalRayRecord().setRayRecord(primal_ray_record);
      has_dual_ray = simplex_->dualRayRecord().index != kNoRayIndex;
      has_invert = simplex_->hasInvert();
      // A simplex solver that leaves the solve unanswered may hold no
      // factor
      assert(has_invert || model_status_ == BeersModelStatus::kUnknown);
    }
    if (has_dual_ray) {
      if (simplex_->dualRayRecord().value.size()) {
        // Dual ray is already computed
        beersLogUser(options_.log_options, BeersLogType::kInfo,
                     "Copying known dual ray\n");
        for (BeersInt iRow = 0; iRow < num_row; iRow++)
          dual_ray_value[iRow] = simplex_->dualRayRecord().value[iRow];
      } else if (has_invert) {
        // Dual ray is known and can be calculated
        beersLogUser(options_.log_options, BeersLogType::kInfo,
                     "Solving linear system to compute dual ray\n");
        vector<double> rhs;
        BeersInt iRow = simplex_->dualRayRecord().index;
        rhs.assign(num_row, 0);
        rhs[iRow] = simplex_->dualRayRecord().sign;
        BeersInt* dual_ray_num_nz = 0;
        basisSolveInterface(rhs, dual_ray_value, dual_ray_num_nz, NULL, true);
        // Now save the dual ray itself
        simplex_->dualRayRecord().value.resize(num_row);
        for (BeersInt iRow = 0; iRow < num_row; iRow++)
          simplex_->dualRayRecord().value[iRow] = dual_ray_value[iRow];
      } else {
        assert(!has_invert);
        // Dual ray is known but cannot be calculated
        beersLogUser(options_.log_options, BeersLogType::kError,
                     "No LP invertible representation to compute dual ray\n");
        return_status = BeersStatus::kError;
      }
    } else {
      beersLogUser(options_.log_options, BeersLogType::kInfo,
                   "No dual ray found\n");
      return_status = BeersStatus::kOk;
    }
  }
  if (solve_feasibility_problem) {
    // Feasibility problem has been solved, so any objective-related
    // information has been lost. Reverting the objective function via
    // Beers calls clears info_, so better to just copy the data
    // directly and set the info_ entries that are no longer valid
    lp.col_cost_ = col_cost;
    // The costs were restored in place
    simplexLpRewritten();
    if (is_qp) model_.hessian_ = hessian;
    this->setOptionValue("presolve", presolve);
    this->setOptionValue("solve_relaxation", solve_relaxation);
    // The relaxation for an infeasible MIP may be feasible - so no
    // ray is generated - so make sure (#2415) that the primal
    // solution status is reset
    this->info_.primal_solution_status = SolutionStatus::kSolutionStatusNone;
    // Modify the objective-related information
    this->info_.dual_solution_status = SolutionStatus::kSolutionStatusNone;
    this->info_.objective_function_value = 0;
    this->info_.invalidateDualKkt();
    if (has_dual_ray) {
      assert(this->info_.num_primal_infeasibilities > 0);
      assert(this->model_status_ == BeersModelStatus::kInfeasible);
    } else {
      // If someone has tried to get a dual ray for a feasible problem
      // - or if the relaxation is feasible - then any model and
      // primal KKT status of the original model has been lost
      this->info_.invalidatePrimalKkt();
      this->model_status_ = BeersModelStatus::kNotset;
    }
  }
  return return_status;
}

BeersStatus Beers::getPrimalRayInterface(bool& has_primal_ray,
                                         double* primal_ray_value) {
  BeersStatus return_status = BeersStatus::kOk;
  BeersLp& lp = model_.lp_;
  BeersInt num_row = lp.num_row_;
  BeersInt num_col = lp.num_col_;
  // For an LP with no rows the primal ray is vacuous
  if (num_row == 0) return return_status;
  if (model_.isQp()) {
    beersLogUser(options_.log_options, BeersLogType::kInfo,
                 "Cannot find primal ray for unbounded QP\n");
    return BeersStatus::kError;
  }
  bool has_invert = simplex_->hasInvert();
  assert(!lp.is_moved_);
  has_primal_ray = simplex_->primalRayRecord().index != kNoRayIndex;

  std::string presolve;
  bool solve_relaxation;
  bool allow_unbounded_or_infeasible;
  bool solve_unboundedness_problem = false;

  if (primal_ray_value != NULL) {
    // User wants a primal ray whatever
    if (!has_primal_ray || !has_invert) {
      // No primal ray is known, or no INVERT to compute it
      //
      // No point in trying to get a primal ray if the model status is
      // optimal
      if (this->model_status_ == BeersModelStatus::kOptimal) {
        beersLogUser(
            options_.log_options, BeersLogType::kInfo,
            "Model status is optimal, so no primal ray is available\n");
        return return_status;
      }
      beersLogUser(options_.log_options, BeersLogType::kInfo,
                   "Solving LP to try to compute primal ray\n");
      this->getOptionValue("presolve", presolve);
      this->getOptionValue("solve_relaxation", solve_relaxation);
      this->getOptionValue("allow_unbounded_or_infeasible",
                           allow_unbounded_or_infeasible);
      solve_unboundedness_problem = true;
      this->setOptionValue("presolve", kBeersOffString);
      this->setOptionValue("solve_relaxation", true);
      this->setOptionValue("allow_unbounded_or_infeasible", false);
      BeersStatus call_status = this->run();
      if (call_status != BeersStatus::kOk) return_status = call_status;
      has_primal_ray = simplex_->primalRayRecord().index != kNoRayIndex;
      has_invert = simplex_->hasInvert();
      assert(has_invert || model_status_ == BeersModelStatus::kUnknown);
    }
    if (has_primal_ray) {
      if (simplex_->primalRayRecord().value.size()) {
        // Primal ray is already computed
        beersLogUser(options_.log_options, BeersLogType::kInfo,
                     "Copying known primal ray\n");
        for (BeersInt iCol = 0; iCol < num_col; iCol++)
          primal_ray_value[iCol] = simplex_->primalRayRecord().value[iCol];
        // No return here: after the solve above the options and the
        // solution status are restored below
      } else if (has_invert) {
        // Primal ray is known and can be calculated
        beersLogUser(options_.log_options, BeersLogType::kInfo,
                     "Solving linear system to compute primal ray\n");
        BeersInt col = simplex_->primalRayRecord().index;
        assert(simplex_->isNonbasic(col));
        // Get this pivotal column
        vector<double> rhs;
        vector<double> column;
        column.assign(num_row, 0);
        rhs.assign(num_row, 0);
        lp.ensureColwise();
        BeersInt primal_ray_sign = simplex_->primalRayRecord().sign;
        if (col < num_col) {
          for (BeersInt iEl = lp.a_matrix_.start_[col];
               iEl < lp.a_matrix_.start_[col + 1]; iEl++)
            rhs[lp.a_matrix_.index_[iEl]] =
                primal_ray_sign * lp.a_matrix_.value_[iEl];
        } else {
          rhs[col - num_col] = primal_ray_sign;
        }
        BeersInt* column_num_nz = 0;
        basisSolveInterface(rhs, column.data(), column_num_nz, NULL, false);
        // Now zero primal_ray_value and scatter the column according to
        // the basic variables.
        for (BeersInt iCol = 0; iCol < num_col; iCol++)
          primal_ray_value[iCol] = 0;
        for (BeersInt iRow = 0; iRow < num_row; iRow++) {
          BeersInt iCol = simplex_->basicIndex()[iRow];
          if (iCol < num_col) primal_ray_value[iCol] = column[iRow];
        }
        if (col < num_col) primal_ray_value[col] = -primal_ray_sign;
        // Now save the primal ray itself
        simplex_->primalRayRecord().value.resize(num_col);
        for (BeersInt iCol = 0; iCol < num_col; iCol++)
          simplex_->primalRayRecord().value[iCol] = primal_ray_value[iCol];
      }
    } else {
      beersLogUser(options_.log_options, BeersLogType::kInfo,
                   "No primal ray found\n");
      return_status = BeersStatus::kOk;
    }
  }
  const bool is_mip = this->model_.isMip();
  if (solve_unboundedness_problem) {
    if (is_mip) {
      // Unboundedness LP has been solved, but that will give dual
      // solution status kInfeasible which, for a MIP is not correct
      this->info_.dual_solution_status = SolutionStatus::kSolutionStatusNone;
      this->info_.invalidateDualKkt();
    }
    // Restore the option values
    this->setOptionValue("presolve", presolve);
    this->setOptionValue("solve_relaxation", solve_relaxation);
    this->setOptionValue("allow_unbounded_or_infeasible",
                         allow_unbounded_or_infeasible);
    if (has_primal_ray) {
      assert(is_mip || this->info_.num_dual_infeasibilities > 0);
      assert(this->model_status_ == BeersModelStatus::kUnbounded);
    }
  }
  return return_status;
}

bool Beers::aFormatOk(const BeersInt num_nz, const BeersInt format) {
  if (!num_nz) return true;
  const bool ok_format = format == (BeersInt)MatrixFormat::kColwise ||
                         format == (BeersInt)MatrixFormat::kRowwise;
  if (!ok_format)
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Non-empty Constraint matrix has illegal format = %d\n",
                 int(format));
  assert(ok_format);
  return ok_format;
}

bool Beers::qFormatOk(const BeersInt num_nz, const BeersInt format) {
  if (!num_nz) return true;
  const bool ok_format =
      format == static_cast<BeersInt>(HessianFormat::kTriangular) ||
      format == static_cast<BeersInt>(HessianFormat::kSquare);
  if (!ok_format)
    beersLogUser(options_.log_options, BeersLogType::kError,
                 "Non-empty Hessian matrix has illegal format = %d\n",
                 int(format));
  assert(ok_format);
  return ok_format;
}

BeersStatus Beers::checkOptimality(const std::string& solver_type) {
  // Check for infeasibility measures incompatible with optimality
  assert(model_status_ == BeersModelStatus::kOptimal);
  // Cannot expect to have no dual_infeasibilities since the QP solver
  // (and, of course, the MIP solver) give no dual information
  if (info_.num_primal_infeasibilities == 0 &&
      info_.num_dual_infeasibilities <= 0) {
    // Consider semi-continuous infeasibilities
    if (info_.num_semi_infeasibilities > 0) {
      beersLogUser(options_.log_options, BeersLogType::kError,
                   "%s solver claims optimality, but with num/max/sum %d/%g/%g "
                   "semi-variable infeasibilities: consider solving with "
                   "smaller mip_feasibility_tolerance\n",
                   solver_type.c_str(), int(info_.num_semi_infeasibilities),
                   info_.max_semi_infeasibility,
                   info_.sum_semi_infeasibilities);
      model_status_ = BeersModelStatus::kSolveError;
      beersLogUser(options_.log_options, BeersLogType::kError,
                   "Setting model status to %s\n",
                   modelStatusToString(model_status_).c_str());
      return BeersStatus::kError;
    }
    return BeersStatus::kOk;
  }
  model_status_ = BeersModelStatus::kSolveError;
  std::stringstream ss;
  ss.str(std::string());
  ss << beersFormatToString(
      "%s solver claims optimality, but with num/max/sum "
      "primal(%d/%g/%g)",
      solver_type.c_str(), int(info_.num_primal_infeasibilities),
      info_.max_primal_infeasibility, info_.sum_primal_infeasibilities);
  if (info_.num_dual_infeasibilities > 0)
    ss << beersFormatToString(
        "and dual(%d/%g/%g)", int(info_.num_dual_infeasibilities),
        info_.max_dual_infeasibility, info_.sum_dual_infeasibilities);
  ss << " infeasibilities\n";
  const std::string report_string = ss.str();
  beersLogUser(options_.log_options, BeersLogType::kError, "%s",
               report_string.c_str());
  beersLogUser(options_.log_options, BeersLogType::kError,
               "Setting model status to %s\n",
               modelStatusToString(model_status_).c_str());
  return BeersStatus::kError;
}

void Beers::callLpKktCheck(const BeersLp& lp, const std::string& message) {
  lpKktCheck(this->model_status_, this->info_, lp, this->solution_,
             this->basis_, this->options_, message);
}

BeersStatus Beers::invertRequirementError(std::string method_name) const {
  assert(!simplex_->hasInvert());
  beersLogUser(options_.log_options, BeersLogType::kError,
               "No invertible representation for %s\n", method_name.c_str());
  return BeersStatus::kError;
}

BeersStatus Beers::handleInfCost() {
  BeersLp& lp = this->model_.lp_;
  if (!lp.has_infinite_cost_) return BeersStatus::kOk;
  BeersLpMods& mods = lp.mods_;
  double inf_cost = this->options_.infinite_cost;
  for (BeersInt k = 0; k < 2; k++) {
    // Pass twice: first checking that infinite costs can be handled,
    // then handling them, so that model is unmodified if infinite
    // costs cannot be handled
    for (BeersInt iCol = 0; iCol < lp.num_col_; iCol++) {
      double cost = lp.col_cost_[iCol];
      if (cost > -inf_cost && cost < inf_cost) continue;
      double lower = lp.col_lower_[iCol];
      double upper = lp.col_upper_[iCol];
      if (lp.isMip()) {
        if (lp.integrality_[iCol] == BeersVarType::kInteger) {
          lower = std::ceil(lower);
          upper = std::floor(upper);
        }
      }
      if (cost <= -inf_cost) {
        if (lp.sense_ == ObjSense::kMinimize) {
          // Minimizing with -inf cost so try to fix at upper bound
          if (upper < kBeersInf) {
            if (k) lp.col_lower_[iCol] = upper;
          } else {
            beersLogUser(options_.log_options, BeersLogType::kError,
                         "Cannot minimize with a cost on variable %d of %g and "
                         "upper bound of %g\n",
                         int(iCol), cost, upper);
            return BeersStatus::kError;
          }
        } else {
          // Maximizing with -inf cost so try to fix at lower bound
          if (lower > -kBeersInf) {
            if (k) lp.col_upper_[iCol] = lower;
          } else {
            beersLogUser(options_.log_options, BeersLogType::kError,
                         "Cannot maximize with a cost on variable %d of %g and "
                         "lower bound of %g\n",
                         int(iCol), cost, lower);
            return BeersStatus::kError;
          }
        }
      } else {
        if (lp.sense_ == ObjSense::kMinimize) {
          // Minimizing with inf cost so try to fix at lower bound
          if (lower > -kBeersInf) {
            if (k) lp.col_upper_[iCol] = lower;
          } else {
            beersLogUser(options_.log_options, BeersLogType::kError,
                         "Cannot minimize with a cost on variable %d of %g and "
                         "lower bound of %g\n",
                         int(iCol), cost, lower);
            return BeersStatus::kError;
          }
        } else {
          // Maximizing with inf cost so try to fix at upper bound
          if (upper < kBeersInf) {
            if (k) lp.col_lower_[iCol] = upper;
          } else {
            beersLogUser(options_.log_options, BeersLogType::kError,
                         "Cannot maximize with a cost on variable %d of %g and "
                         "upper bound of %g\n",
                         int(iCol), cost, upper);
            return BeersStatus::kError;
          }
        }
      }
      if (k) {
        mods.save_inf_cost_variable_index.push_back(iCol);
        mods.save_inf_cost_variable_cost.push_back(cost);
        mods.save_inf_cost_variable_lower.push_back(lower);
        mods.save_inf_cost_variable_upper.push_back(upper);
        lp.col_cost_[iCol] = 0;
      }
    }
  }
  // Infinite costs have been removed, but their presence in the
  // original model is known from mods.save_inf_cost_variable_*, so
  // set lp.has_infinite_cost_ to be false to avoid assert when run()
  // is called using copy of model in MIP solver (See #1446)
  lp.has_infinite_cost_ = false;
  // Costs and bounds were rewritten in place
  simplexLpRewritten();

  return BeersStatus::kOk;
}

BeersStatus Beers::optionChangeAction() {
  selectSimplexSolver();
  return BeersStatus::kOk;
}

void Beers::restoreInfCost(BeersStatus& return_status) {
  BeersLp& lp = this->model_.lp_;
  BeersBasis& basis = this->basis_;
  BeersLpMods& mods = lp.mods_;
  BeersInt num_inf_cost = mods.save_inf_cost_variable_index.size();
  if (num_inf_cost <= 0) return;
  assert(num_inf_cost);
  for (BeersInt ix = 0; ix < num_inf_cost; ix++) {
    BeersInt iCol = mods.save_inf_cost_variable_index[ix];
    double cost = mods.save_inf_cost_variable_cost[ix];
    double lower = mods.save_inf_cost_variable_lower[ix];
    double upper = mods.save_inf_cost_variable_upper[ix];
    double value = solution_.value_valid ? solution_.col_value[iCol] : 0;
    if (basis.valid) {
      assert(basis.col_status[iCol] != BeersBasisStatus::kBasic);
      if (lp.col_lower_[iCol] == lower) {
        basis.col_status[iCol] = BeersBasisStatus::kLower;
      } else {
        basis.col_status[iCol] = BeersBasisStatus::kUpper;
      }
    }
    assert(lp.col_cost_[iCol] == 0);
    if (value) this->info_.objective_function_value += value * cost;
    lp.col_cost_[iCol] = cost;
    lp.col_lower_[iCol] = lower;
    lp.col_upper_[iCol] = upper;
  }
  // Infinite costs have been reintroduced, so reset to true the flag
  // that was set false in Beers::handleInfCost() (See #1446)
  lp.has_infinite_cost_ = true;
  // Costs and bounds were restored in place
  simplexLpRewritten();

  if (this->model_status_ == BeersModelStatus::kInfeasible) {
    // Model is infeasible with the infinite cost variables fixed at
    // appropriate values, so model status cannot be determined
    this->model_status_ = BeersModelStatus::kUnknown;
    setBeersModelStatusAndClearSolutionAndBasis(this->model_status_);
    return_status = beersStatusFromBeersModelStatus(model_status_);
  }
}

BeersStatus Beers::userScale(BeersUserScaleData& data) {
  if (!options_.user_objective_scale && !options_.user_bound_scale)
    return BeersStatus::kOk;
  // User objective and bound scaling data are accumulated in the
  // BeersUserScaleData struct, in particular, there is a local copy
  // of the user objective and bound scaling options values, and
  // records of resulting extreme data values that prevent the user
  // objective and bound scaling from being applied.
  initialiseUserScaleData(this->options_, data);
  // Determine whether user scaling yields excessively large cost,
  // Hessian values, column/row bounds or matrix values. If not,
  // then apply the user scaling to the model...
  if (this->userScaleModel(data) == BeersStatus::kError)
    return BeersStatus::kError;
  // ... and the solution
  this->userScaleSolution(data);
  // Indicate that the scaling has been applied
  data.applied = true;
  return BeersStatus::kOk;
}

BeersStatus Beers::userUnscale(BeersUserScaleData& data) {
  if (!data.applied) return BeersStatus::kOk;
  // Unscale the incumbent model and solution
  BeersStatus status = BeersStatus::kOk;
  // Flip the scaling sign
  data.user_objective_scale *= -1;
  data.user_bound_scale *= -1;
  BeersStatus unscale_status = this->userScaleModel(data);
  if (unscale_status == BeersStatus::kError) {
    beersLogUser(
        this->options_.log_options, BeersLogType::kError,
        "Unexpected error removing user scaling from the incumbent model\n");
    assert(unscale_status != BeersStatus::kError);
  }
  const bool update_kkt = true;
  unscale_status = this->userScaleSolution(data, update_kkt);
  beersLogUser(this->options_.log_options, BeersLogType::kInfo,
               "After solving the user-scaled model, the unscaled solution "
               "has objective value %.12g\n",
               this->info_.objective_function_value);
  if (model_status_ == BeersModelStatus::kOptimal &&
      unscale_status != BeersStatus::kOk) {
    // KKT errors in the unscaled optimal solution, so log a warning and
    // return
    beersLogUser(
        this->options_.log_options, BeersLogType::kWarning,
        "User scaled problem solved to optimality, but unscaled solution "
        "does not satisfy feasibility and optimality tolerances\n");
    status = BeersStatus::kWarning;
  }
  return status;
}

BeersStatus Beers::userScaleModel(BeersUserScaleData& data) {
  // Consider applying user objective and bound scaling to the model
  // by first identifying whether it causes any errors due to creating
  // extreme data values...
  userScaleLp(this->model_.lp_, data, false);
  userScaleHessian(this->model_.hessian_, data, false);
  BeersStatus return_status = userScaleStatus(this->options_.log_options, data);
  if (return_status == BeersStatus::kError) return BeersStatus::kError;
  // ... and, if not, actually apply the scaling
  userScaleLp(this->model_.lp_, data);
  userScaleHessian(this->model_.hessian_, data);
  // The matrix, costs and bounds were rewritten in place
  if (data.user_objective_scale || data.user_bound_scale)
    simplexLpRewritten();
  return return_status;
}

BeersStatus Beers::userScaleSolution(BeersUserScaleData& data,
                                     bool update_kkt) {
  BeersStatus return_status = BeersStatus::kOk;
  if (!data.user_objective_scale && !data.user_bound_scale)
    return BeersStatus::kOk;
  double objective_scale_value = std::pow(2, data.user_objective_scale);
  double bound_scale_value = std::pow(2, data.user_bound_scale);
  const BeersLp& lp = this->model_.lp_;
  const bool has_integrality = lp.integrality_.size();
  if (info_.primal_solution_status != kSolutionStatusNone) {
    if (data.user_bound_scale) {
      for (BeersInt iCol = 0; iCol < lp.num_col_; iCol++) {
        if (has_integrality &&
            lp.integrality_[iCol] != BeersVarType::kContinuous)
          continue;
        this->solution_.col_value[iCol] *= bound_scale_value;
      }
      for (BeersInt iRow = 0; iRow < lp.num_row_; iRow++)
        this->solution_.row_value[iRow] *= bound_scale_value;
    }
  }
  if (info_.dual_solution_status != kSolutionStatusNone) {
    if (data.user_objective_scale) {
      for (BeersInt iCol = 0; iCol < lp.num_col_; iCol++)
        this->solution_.col_dual[iCol] *= objective_scale_value;
      for (BeersInt iRow = 0; iRow < lp.num_row_; iRow++)
        this->solution_.row_dual[iRow] *= objective_scale_value;
    }
  }
  if (!update_kkt) return return_status;
  // In scaling the objective function value, have to consider the offset
  double objective_function_value =
      info_.objective_function_value - model_.lp_.offset_;
  objective_function_value *= (bound_scale_value * objective_scale_value);
  objective_function_value += model_.lp_.offset_;
  info_.objective_function_value = objective_function_value;
  getKktFailures(options_, model_, solution_, basis_, info_);
  return reportKktFailures(model_.lp_, options_, info_,
                           "After removing user scaling")
             ? BeersStatus::kWarning
             : return_status;
}

bool Beers::infeasibleBoundsOk() {
  const BeersLogOptions& log_options = this->options_.log_options;
  BeersLp& lp = this->model_.lp_;

  BeersInt num_true_infeasible_bound = 0;
  BeersInt num_ok_infeasible_bound = 0;
  const bool has_integrality = lp.integrality_.size() > 0;
  bool performed_inward_integer_rounding = false;
  // Lambda for assessing infeasible bounds
  auto infeasibleBoundOk = [&](const std::string& type, const BeersInt iX,
                               double& lower, double& upper) {
    double range = upper - lower;
    // Should only be called if lower > upper, so range < 0
    assert(range < 0);
    if (range >= 0) return true;
    if (range > -this->options_.primal_feasibility_tolerance) {
      // Infeasibility is less than feasibility tolerance, so fix
      // bounds at lower (upper) if lower (upper) is an integer - and
      // both can't be integer, otherwise the range <= -1 - otherwise
      // fix at 0.5 * (lower + upper)
      num_ok_infeasible_bound++;
      bool report = num_ok_infeasible_bound <= 10;
      bool integer_lower = lower == std::floor(lower + 0.5);
      bool integer_upper = upper == std::floor(upper + 0.5);
      assert(!integer_lower || !integer_upper);
      if (integer_lower) {
        if (report)
          beersLogUser(log_options, BeersLogType::kInfo,
                       "%s %d bounds [%g, %g] have infeasibility = %g so set "
                       "upper bound to %g\n",
                       type.c_str(), int(iX), lower, upper, range, lower);
        upper = lower;
      } else if (integer_upper) {
        if (report)
          beersLogUser(log_options, BeersLogType::kInfo,
                       "%s %d bounds [%g, %g] have infeasibility = %g so set "
                       "lower bound to %g\n",
                       type.c_str(), int(iX), lower, upper, range, upper);
        lower = upper;
      } else {
        double mid = 0.5 * (lower + upper);
        if (report)
          beersLogUser(log_options, BeersLogType::kInfo,
                       "%s %d bounds [%g, %g] have infeasibility = %g so set "
                       "both bounds to %g\n",
                       type.c_str(), int(iX), lower, upper, range, mid);
        lower = mid;
        upper = mid;
      }
      return true;
    }
    // Infeasibility is greater than feasibility tolerance, so report
    // this (up to 10 times)
    num_true_infeasible_bound++;
    if (num_true_infeasible_bound <= 10)
      beersLogUser(
          log_options, BeersLogType::kInfo,
          "%s %d bounds [%g, %g] have excessive infeasibility = %g%s\n",
          type.c_str(), int(iX), lower, upper, range,
          performed_inward_integer_rounding ? " after inward integer rounding"
                                            : "");
    return false;
  };

  const bool perform_inward_integer_rounding = !this->options_.solve_relaxation;
  // The entries rectified in place, told to the simplex solver as bound
  // edits (a repair of bounds is a bound edit, not a new LP)
  std::vector<BeersInt> fixed_cols, fixed_rows;
  for (BeersInt iCol = 0; iCol < lp.num_col_; iCol++) {
    performed_inward_integer_rounding = false;
    double lower = lp.col_lower_[iCol];
    double upper = lp.col_upper_[iCol];
    if (has_integrality) {
      // Semi-variables cannot have inconsistent bounds
      if (lp.integrality_[iCol] == BeersVarType::kSemiContinuous ||
          lp.integrality_[iCol] == BeersVarType::kSemiInteger)
        continue;
      if (perform_inward_integer_rounding &&
          lp.integrality_[iCol] == BeersVarType::kInteger) {
        // Assess bounds after inward integer rounding
        double feastol = this->options_.mip_feasibility_tolerance;
        double integer_lower = std::ceil(lower - feastol);
        double integer_upper = std::floor(upper + feastol);
        assert(integer_lower >= lower - feastol);
        assert(integer_upper <= upper + feastol);
        performed_inward_integer_rounding =
            integer_lower > lower || integer_upper < upper;
        lower = integer_lower;
        upper = integer_upper;
      }
    }
    //
    if (lower > upper) {
      if (infeasibleBoundOk("Column", iCol, lower, upper)) {
        // Bound infeasibility is OK (less than the tolerance), so can
        // change the model data
        lp.col_lower_[iCol] = lower;
        lp.col_upper_[iCol] = upper;
        if (!(lower > upper)) fixed_cols.push_back(iCol);
      }
    }
    // Note that any inward integer rounding can't be used to change
    // the model data, since it may be a significant change and make
    // the relaxation infeasible when previously it was feasible. In
    // particular, when inward integer rounding leads to inconsistent
    // bounds being propagated to the relaxation, this can prevent a
    // dual ray from being constructed
  }
  performed_inward_integer_rounding = false;
  for (BeersInt iRow = 0; iRow < lp.num_row_; iRow++) {
    if (lp.row_lower_[iRow] > lp.row_upper_[iRow] &&
        infeasibleBoundOk("Row", iRow, lp.row_lower_[iRow],
                          lp.row_upper_[iRow]))
      fixed_rows.push_back(iRow);
  }
  if (num_ok_infeasible_bound > 0) {
    beersLogUser(log_options, BeersLogType::kInfo,
                 "Model has %d small inconsistent bound(s): rectified\n",
                 int(num_ok_infeasible_bound));
    // The bounds were rewritten in place: bound edits of those entries
    // (the crossed count is recounted at its next read)
    simplex_crossed_ = -1;
    simplex_->onBoundsRepaired(lp, basis_, fixed_cols, fixed_rows);
  }
  if (num_true_infeasible_bound > 0)
    beersLogUser(log_options, BeersLogType::kInfo,
                 "Model has %d significant inconsistent bound(s): infeasible\n",
                 int(num_true_infeasible_bound));
  return num_true_infeasible_bound == 0;
}

void BeersProfiling::initialize(BeersTimer& timer_, const bool sub_solver,
                                const bool mip) {
  // NB this->multi_threaded is set externally:
  //
  // * true in BeersProfiling::clear()
  //
  // * false in initializeSingleThreadedProfiling
  //
  // Hence don't call this->clear() here!
  this->timer = &timer_;
  this->num_profiling_clock_ = kToPresolveSolvePostsolve;
  this->name.assign(this->num_profiling_clock_, "");
  this->name[kPresolveTime] = "Presolve";
  this->name[kSolveTime] = "Solve";
  this->name[kPostsolveTime] = "Postsolve";
  // Now add clocks if performing subsolver profiling
  this->sub_solver_ = sub_solver;
  if (this->sub_solver_) {
    this->num_profiling_clock_ = kToSubSolver;
    this->name.resize(this->num_profiling_clock_);
    this->name[kSubSolverDuSimplexBasis] = "Du simplex (basis)";
    this->name[kSubSolverDuSimplexNoBasis] = "Du simplex (no basis)";
    this->name[kSubSolverPrSimplexBasis] = "Pr simplex (basis)";
    this->name[kSubSolverPrSimplexNoBasis] = "Pr simplex (no basis)";
    this->name[kSubSolverIpx] = "IPX";
    this->name[kSubSolverIpxAc] = "IPX (AC)";
    this->name[kSubSolverMip] = "MIP";
    this->name[kSubSolverSubMip] = "Sub-MIP";
  }
  // Now add clocks if also performing MIP profiling
  // Cannot perform MIP profiling without subsolver profiling
  if (mip) assert(sub_solver);
  this->mip_ = sub_solver && mip;
  if (this->mip_) {
    this->num_profiling_clock_ = kToMipClock;
    this->name.resize(this->num_profiling_clock_);
    initialiseMipProfilingNames(this->name);
  }
  BeersProfilingRecord thread_record;
  thread_record.num_call.assign(this->num_profiling_clock_, 0);
  thread_record.run_time.assign(this->num_profiling_clock_, 0);
  thread_record.start_time.assign(this->num_profiling_clock_, 1);
  BeersInt num_thread = this->numThread();
  assert(num_thread > 0);
  this->submip.assign(num_thread, false);
  this->record.assign(num_thread, thread_record);
  this->submip_record.assign(num_thread, thread_record);
  this->initialized = true;
}

void BeersProfiling::clear() {
  this->timer = nullptr;
  this->multi_threaded = true;
  this->model_name_ = "";
  this->sub_solver_ = false;
  this->mip_ = false;
  this->num_profiling_clock_ = -1;
  this->name.clear();
  this->submip.clear();
  this->record.clear();
  this->submip_record.clear();
  this->initialized = false;
}

BeersInt BeersProfiling::numThread() {
  return this->multi_threaded ? beers::parallel::num_threads() : 1;
}

BeersInt BeersProfiling::myThread() {
  return this->multi_threaded ? beers::parallel::thread_num() : 0;
}

void BeersProfiling::setSubMip(const bool submip) {
  this->submip[this->myThread()] = submip;
}

bool BeersProfiling::isSubMip() { return this->submip[this->myThread()]; }

// Gets the MIP or sub-MIP record according to record_type which, by
// default is kChooseRecord so this->submip is used
BeersProfilingRecord* BeersProfiling::getBeersProfilingRecord(
    const BeersInt record_type) {
  BeersInt thread = this->myThread();
  if (record_type == kSubMipRecord ||
      (record_type == kChooseRecord && this->submip[thread]))
    return &this->submip_record[thread];
  return &this->record[thread];
}

void BeersProfiling::start(const BeersInt profiling_clock, const bool restart) {
  assert(profiling_clock >= 0);
  if (profiling_clock >= this->num_profiling_clock_) return;
  // For a sub-MIP, don't start the clock for anything but a
  // sub-solver
  if (this->isSubMip() && profiling_clock >= kToSubSolver) return;
  // Start timing sub-solver profiling_clock
  BeersInt thread = this->myThread();
  BeersProfilingRecord* thread_record = this->getBeersProfilingRecord();
  double time_start = timer->read();

  if (profiling_clock == kMipClockSubMipSolve) {
    printf("HighsProfiling::start SubMipSolve on thread %2d with submip = %s\n",
           int(thread), this->submip[thread] ? "T" : "F");
  }
  const bool clock_running =
      std::signbit(thread_record->start_time[profiling_clock]);
  if (clock_running && profiling_clock != kSubSolverIpxAc) {
    // Check for starting a clock that's currently running - except
    // for analytic centre calculation that may by stopped by
    // terminating the task
    printf(
        "HighsProfiling: clock running for thread %d when starting clock %d "
        "(%s) and subMip = %s\n",
        int(thread), int(profiling_clock), this->name[profiling_clock].c_str(),
        this->submip[thread] ? "T" : "F");
    assert(!clock_running);
  }
  thread_record->start_time[profiling_clock] = -time_start;
  if (restart) thread_record->num_call[profiling_clock]--;
}

void BeersProfiling::stop(const BeersInt profiling_clock) {
  assert(profiling_clock >= 0);
  if (profiling_clock >= this->num_profiling_clock_) return;
  // For a sub-MIP, don't start the clock for anything but a
  // sub-solver
  if (this->isSubMip() && profiling_clock >= kToSubSolver) return;
  BeersInt thread = this->myThread();
  BeersProfilingRecord* thread_record = this->getBeersProfilingRecord();
  double time_stop = timer->read();
  double time_start = thread_record->start_time[profiling_clock];
  const bool clock_running = std::signbit(time_start);
  if (!clock_running) {
    // Check for stopping a clock that's currently stopped
    printf(
        "HighsProfiling: clock not running for thread %d when stopping clock "
        "%d (%s) \n",
        int(thread), int(profiling_clock), this->name[profiling_clock].c_str());
    assert(clock_running);
  } else {
    thread_record->num_call[profiling_clock]++;
    thread_record->run_time[profiling_clock] += (time_stop + time_start);
  }
  thread_record->start_time[profiling_clock] = time_stop;
}

double BeersProfiling::read(const BeersInt profiling_clock,
                            const BeersInt record_type) {
  assert(profiling_clock >= 0);
  if (profiling_clock >= this->num_profiling_clock_) return -kBeersInf;
  BeersProfilingRecord* thread_record =
      this->getBeersProfilingRecord(record_type);
  // If the clock is running, work out current running time
  const double current_running_time =
      this->running(profiling_clock, record_type)
          ? thread_record->start_time[profiling_clock] + timer->read()
          : 0;
  return thread_record->run_time[profiling_clock] + current_running_time;
}

BeersInt BeersProfiling::numCall(const BeersInt profiling_clock,
                                 const BeersInt record_type) {
  assert(profiling_clock >= 0);
  if (profiling_clock >= this->num_profiling_clock_) return -kBeersIInf;
  BeersProfilingRecord* thread_record =
      this->getBeersProfilingRecord(record_type);
  const BeersInt this_call_counts =
      this->running(profiling_clock, record_type) ? 1 : 0;
  return thread_record->num_call[profiling_clock] + this_call_counts;
}

bool BeersProfiling::running(const BeersInt profiling_clock,
                             const BeersInt record_type) {
  assert(profiling_clock >= 0);
  if (profiling_clock >= this->num_profiling_clock_) return false;
  BeersProfilingRecord* thread_record =
      this->getBeersProfilingRecord(record_type);
  double time_start = thread_record->start_time[profiling_clock];
  const bool clock_running = std::signbit(time_start);
  return clock_running;
}

void BeersProfiling::solveCall(const std::string& model, const bool submip) {
  if (this->num_profiling_clock_ <= kToPresolveSolvePostsolve) return;
  const bool local_submip_ok = this->isSubMip() == submip;
  BeersInt thread = this->myThread();
  if (!local_submip_ok) {
    printf("Solving %3s for %4sMIP on thread %d with isSubMip() = %4sMIP\n",
           model.c_str(), submip ? "sub-" : "", int(thread),
           isSubMip() ? "sub-" : "");
  }
  assert(local_submip_ok);
  if (thread != 0 || submip) {
    if (model == "MIP") {
    } else {
    }
  }
}

// BeersInt BeersProfiling::getSepaClockIndex(const std::string& name) {
// assert(1==4);  return 0;}

void Beers::reportProfiling() const {
  if (!this->profiling_->sub_solver_) return;
  BeersInt num_thread = this->profiling_->numThread();
  double mip_time = 0;
  double max_sumip_time = 0;
  const std::vector<BeersProfilingRecord>& record = this->profiling_->record;
  const std::vector<BeersProfilingRecord>& submip_record =
      this->profiling_->submip_record;
  for (BeersInt thread_num = 0; thread_num < num_thread; thread_num++) {
    mip_time = std::max(record[thread_num].run_time[kSubSolverMip], mip_time);
    max_sumip_time =
        std::max(record[thread_num].run_time[kSubSolverSubMip], max_sumip_time);
  }

  std::vector<BeersInt> used_thread;
  for (BeersInt thread_num = 0; thread_num < num_thread; thread_num++) {
    bool used = false;
    for (BeersInt Ix = kFromSubSolver; Ix < kToSubSolver; Ix++)
      if (record[thread_num].num_call[Ix]) used = true;
    for (BeersInt Ix = kFromSubSolver; Ix < kToSubSolver; Ix++)
      if (submip_record[thread_num].num_call[Ix]) used = true;
    if (!used) continue;
    used_thread.push_back(thread_num);
  }
  const double num_threads_used = used_thread.size();
  std::stringstream ss;
  std::vector<bool> mip_used_sub_solver(kToSubSolver, false);
  std::vector<bool> submip_used_sub_solver(kToSubSolver, false);
  const BeersInt to_k = max_sumip_time > 0 ? 2 : 1;
  const std::vector<std::string>& name = this->profiling_->name;
  double sum_sum_mip_sub_solve_time = 0;
  for (BeersInt k = 0; k < to_k; k++) {
    if (k == 0) {
      beersLogUser(options_.log_options, BeersLogType::kInfo,
                   "\nMIP sub-solver profiling: number of threads used = %d\n",
                   int(num_threads_used));
    } else {
      beersLogUser(options_.log_options, BeersLogType::kInfo,
                   "\nSub-MIP sub-solver profiling\n");
    }
    for (BeersInt thread_ix = 0; thread_ix < BeersInt(num_threads_used);
         thread_ix++) {
      BeersInt thread_num = used_thread[thread_ix];
      double ideal_time =
          k == 0
              ? mip_time
              : this->profiling_->record[thread_num].run_time[kSubSolverSubMip];
      if (ideal_time <= 0) continue;
      const std::vector<BeersProfilingRecord>& record =
          k == 0 ? this->profiling_->record : this->profiling_->submip_record;
      std::vector<bool>& used_sub_solver =
          k == 0 ? mip_used_sub_solver : submip_used_sub_solver;
      const std::vector<BeersInt>& num_call = record[thread_num].num_call;
      const std::vector<double>& run_time = record[thread_num].run_time;
      ss.str(std::string());
      ss << beersFormatToString(
          "\nThread %d\n"
          "Solver                    Calls    Time       "
          "Time/call",
          int(thread_num));
      if (ideal_time > 0) ss << (k == 0 ? "      MIP%" : "  Sub-MIP%");
      beersLogUser(options_.log_options, BeersLogType::kInfo, "%s\n",
                   ss.str().c_str());
      double sum_mip_sub_solve_time = 0;
      for (BeersInt Ix = kFromSubSolver; Ix < kToSubSolver; Ix++) {
        double pct = 0;
        if (!num_call[Ix]) continue;
        used_sub_solver[Ix] = true;
        ss.str(std::string());
        ss << beersFormatToString("%-21s %9d %11.4e %11.4e", name[Ix].c_str(),
                                  int(num_call[Ix]), run_time[Ix],
                                  run_time[Ix] / (1.0 * num_call[Ix]));
        if (ideal_time > 0 && Ix != kSubSolverMip) {
          sum_mip_sub_solve_time += run_time[Ix];
          ss << beersFormatToString("     %5.1f",
                                    1e2 * run_time[Ix] / ideal_time);
        }
        beersLogUser(options_.log_options, BeersLogType::kInfo, "%s\n",
                     ss.str().c_str());
      }
      sum_sum_mip_sub_solve_time += sum_mip_sub_solve_time;
      if (ideal_time > 0 && sum_mip_sub_solve_time > 0)
        beersLogUser(
            options_.log_options, BeersLogType::kInfo,
            "TOTAL                           %11.4e                 %5.1f\n",
            sum_mip_sub_solve_time, 1e2 * sum_mip_sub_solve_time / ideal_time);
    }
  }
  if (mip_time <= 0) return;
  if (sum_sum_mip_sub_solve_time <= 0) return;
  // Lambda for horizontal rule
  auto hrule = [&]() {
    ss.str(std::string());
    ss << "=====================";
    for (BeersInt thread_ix = 0; thread_ix < BeersInt(num_threads_used);
         thread_ix++)
      ss << "======";
    beersLogUser(options_.log_options, BeersLogType::kInfo, "%s\n",
                 ss.str().c_str());
  };
  // Determine the sub-solver percentage breakdown over all threads
  // when solving MIPs
  beersLogUser(options_.log_options, BeersLogType::kInfo,
               "\nPercent (sub-)MIP time by thread\n");
  for (BeersInt k = 0; k < to_k; k++) {
    if (k == 0) {
      ss.str(std::string());
      ss << beersFormatToString("\nMIP sub-solver       ");
    } else {
      if (max_sumip_time <= 0) continue;
      ss.str(std::string());
      ss << beersFormatToString("\nSub-MIP sub-solver   ");
    }
    for (BeersInt thread_ix = 0; thread_ix < BeersInt(num_threads_used);
         thread_ix++) {
      BeersInt thread_num = used_thread[thread_ix];
      ss << beersFormatToString("%6d", int(thread_num));
    }
    beersLogUser(options_.log_options, BeersLogType::kInfo, "%s\n",
                 ss.str().c_str());
    std::vector<bool>& used_sub_solver =
        k == 0 ? mip_used_sub_solver : submip_used_sub_solver;
    const std::vector<BeersProfilingRecord>& record =
        k == 0 ? this->profiling_->record : this->profiling_->submip_record;
    std::vector<double> totalPct(num_threads_used, 0);
    for (BeersInt Ix = kFromSubSolver + 1; Ix < kToSubSolver; Ix++) {
      if (!used_sub_solver[Ix]) continue;
      ss.str(std::string());
      ss << beersFormatToString("%-21s", name[Ix].c_str());
      for (BeersInt thread_ix = 0; thread_ix < BeersInt(num_threads_used);
           thread_ix++) {
        BeersInt thread_num = used_thread[thread_ix];
        double ideal_time = k == 0 ? mip_time
                                   : this->profiling_->record[thread_num]
                                         .run_time[kSubSolverSubMip];
        BeersInt num_call = record[thread_num].num_call[Ix];
        double run_time = record[thread_num].run_time[Ix];
        if (num_call && ideal_time > 0) {
          double pct = 1e2 * run_time / ideal_time;
          totalPct[thread_ix] += pct;
          ss << beersFormatToString(" %5.1f", pct);
        } else {
          ss << "      ";
        }
      }
      beersLogUser(options_.log_options, BeersLogType::kInfo, "%s\n",
                   ss.str().c_str());
    }
    hrule();
    ss.str(std::string());
    ss << "Total                ";
    for (BeersInt thread_ix = 0; thread_ix < BeersInt(num_threads_used);
         thread_ix++) {
      if (totalPct[thread_ix]) {
        ss << beersFormatToString(" %5.1f", totalPct[thread_ix]);
      } else {
        ss << "      ";
      }
    }
    beersLogUser(options_.log_options, BeersLogType::kInfo, "%s\n",
                 ss.str().c_str());
    hrule();
  }
}
