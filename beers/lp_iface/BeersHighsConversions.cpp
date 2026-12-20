// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The conversions between the solver object's LP types and the engine's
// neutral ones (see BeersHighsConversions.h).
#include "beers/lp_iface/BeersHighsConversions.h"

#include <algorithm>
#include <cstddef>

#include "beers/lp/Decline.h"

namespace lp_iface_conversions {

HighsModelStatus modelStatusOfEngine(const beers::lp::Status status) {
  switch (status) {
    case beers::lp::Status::kOptimal:
      return HighsModelStatus::kOptimal;
    case beers::lp::Status::kCutoff:
      return HighsModelStatus::kObjectiveBound;
    case beers::lp::Status::kInfeasible:
      return HighsModelStatus::kInfeasible;
    case beers::lp::Status::kUnbounded:
      return HighsModelStatus::kUnbounded;
    case beers::lp::Status::kIterationLimit:
      return HighsModelStatus::kIterationLimit;
    case beers::lp::Status::kTimeLimit:
      return HighsModelStatus::kTimeLimit;
    case beers::lp::Status::kInterrupted:
      return HighsModelStatus::kInterrupt;
    default:
      return HighsModelStatus::kUnknown;
  }
}

LpStatus lpStatusOfModelStatus(const HighsModelStatus status) {
  switch (status) {
    case HighsModelStatus::kNotset:
      return LpStatus::kNotSolved;
    case HighsModelStatus::kOptimal:
      return LpStatus::kOptimal;
    // An LP without columns: optimal or infeasible depending on its row
    // bounds, which this mapping does not see (the caller decides).
    case HighsModelStatus::kModelEmpty:
      return LpStatus::kUnknown;
    case HighsModelStatus::kInfeasible:
      return LpStatus::kInfeasible;
    case HighsModelStatus::kUnbounded:
      return LpStatus::kUnbounded;
    case HighsModelStatus::kUnboundedOrInfeasible:
      return LpStatus::kUnboundedOrInfeasible;
    case HighsModelStatus::kObjectiveBound:
      return LpStatus::kObjectiveCutoff;
    case HighsModelStatus::kIterationLimit:
      return LpStatus::kIterationLimit;
    case HighsModelStatus::kTimeLimit:
      return LpStatus::kTimeLimit;
    // kWorkLimit is told apart by the object LP, which knows whether its
    // own work stop fired.
    case HighsModelStatus::kInterrupt:
    case HighsModelStatus::kHighsInterrupt:
      return LpStatus::kInterrupted;
    case HighsModelStatus::kUnknown:
    case HighsModelStatus::kObjectiveTarget:
      return LpStatus::kUnknown;
    case HighsModelStatus::kLoadError:
    case HighsModelStatus::kModelError:
    case HighsModelStatus::kPresolveError:
    case HighsModelStatus::kSolveError:
    case HighsModelStatus::kPostsolveError:
    case HighsModelStatus::kMemoryLimit:
    case HighsModelStatus::kSolutionLimit:
    // A MIP-only stop (the open-node memory check); no LP solve reports it.
    case HighsModelStatus::kMemoryStop:
      return LpStatus::kError;
  }
  return LpStatus::kError;
}

LpSolutionStatus lpSolutionStatusOf(const HighsInt status) {
  if (status == kSolutionStatusFeasible) return LpSolutionStatus::kFeasible;
  if (status == kSolutionStatusInfeasible) return LpSolutionStatus::kInfeasible;
  return LpSolutionStatus::kNone;
}

LpStatus reductionStatusOf(const HighsPresolveStatus status) {
  switch (status) {
    case HighsPresolveStatus::kInfeasible:
      return LpStatus::kInfeasible;
    case HighsPresolveStatus::kUnboundedOrInfeasible:
      return LpStatus::kUnboundedOrInfeasible;
    case HighsPresolveStatus::kTimeout:
      return LpStatus::kTimeLimit;
    case HighsPresolveStatus::kNotReduced:
    case HighsPresolveStatus::kReduced:
    case HighsPresolveStatus::kReducedToEmpty:
      return LpStatus::kNotSolved;
    default:
      return LpStatus::kError;
  }
}

LpReturn lpReturnOf(const HighsStatus status) {
  if (status == HighsStatus::kOk) return LpReturn::kOk;
  if (status == HighsStatus::kWarning) return LpReturn::kWarning;
  return LpReturn::kError;
}

const HighsSparseMatrix& colwiseMatrix(const HighsLp& lp,
                                       HighsSparseMatrix& scratch) {
  if (lp.a_matrix_.isColwise()) return lp.a_matrix_;
  scratch = lp.a_matrix_;
  // The LP's dimensions, as Highs::passModel takes them (the follower
  // recession check's row-wise LP leaves the matrix's own unset).
  scratch.num_col_ = lp.num_col_;
  scratch.num_row_ = lp.num_row_;
  scratch.ensureColwise();
  return scratch;
}

void lpModelOf(const HighsLp& from, LpModel& to) {
  HighsSparseMatrix colwise;
  const HighsSparseMatrix* matrix = &colwiseMatrix(from, colwise);
  to.num_col = LpIndex(from.num_col_);
  to.num_row = LpIndex(from.num_row_);
  to.sense = lpSense(from.sense_);
  to.offset = from.offset_;
  to.col_cost = from.col_cost_;
  to.col_lower = from.col_lower_;
  to.col_upper = from.col_upper_;
  to.row_lower = from.row_lower_;
  to.row_upper = from.row_upper_;
  to.a_start.assign(matrix->start_.begin(), matrix->start_.end());
  if (to.a_start.empty()) to.a_start.assign(1, 0);
  const size_t nnz = size_t(to.a_start.back());
  to.a_index.assign(matrix->index_.begin(),
                    matrix->index_.begin() +
                        std::min(nnz, matrix->index_.size()));
  to.a_value.assign(matrix->value_.begin(),
                    matrix->value_.begin() +
                        std::min(nnz, matrix->value_.size()));
}

void highsLpOf(const LpModel& from, HighsLp& to) {
  to.clear();
  to.num_col_ = from.num_col;
  to.num_row_ = from.num_row;
  to.sense_ = objSense(from.sense);
  to.offset_ = from.offset;
  to.col_cost_ = from.col_cost;
  to.col_lower_ = from.col_lower;
  to.col_upper_ = from.col_upper;
  to.row_lower_ = from.row_lower;
  to.row_upper_ = from.row_upper;
  to.a_matrix_.format_ = MatrixFormat::kColwise;
  to.a_matrix_.num_col_ = from.num_col;
  to.a_matrix_.num_row_ = from.num_row;
  to.a_matrix_.start_.assign(from.a_start.begin(), from.a_start.end());
  to.a_matrix_.index_.assign(from.a_index.begin(), from.a_index.end());
  to.a_matrix_.value_ = from.a_value;
}

void highsLpOf(LpModel&& from, HighsLp& to) {
  to.clear();
  to.num_col_ = from.num_col;
  to.num_row_ = from.num_row;
  to.sense_ = objSense(from.sense);
  to.offset_ = from.offset;
  to.col_cost_.swap(from.col_cost);
  to.col_lower_.swap(from.col_lower);
  to.col_upper_.swap(from.col_upper);
  to.row_lower_.swap(from.row_lower);
  to.row_upper_.swap(from.row_upper);
  to.a_matrix_.format_ = MatrixFormat::kColwise;
  to.a_matrix_.num_col_ = from.num_col;
  to.a_matrix_.num_row_ = from.num_row;
  to.a_matrix_.start_.swap(from.a_start);
  to.a_matrix_.index_.swap(from.a_index);
  to.a_matrix_.value_.swap(from.a_value);
  from.clear();
}

void basisFromObject(const HighsBasis& from, LpBasis& to) {
  to.valid = from.valid;
  to.exact = !from.alien;
  to.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); j++)
    to.col_status[j] = lpBasisStatus(from.col_status[j]);
  to.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); i++)
    to.row_status[i] = lpBasisStatus(from.row_status[i]);
  to.payload_source = BeersLpSource::kNone;
  to.payload_tags[0] = to.payload_tags[1] = -1;
}

void basisFromCaller(const HighsBasis& from, LpBasis& to) {
  to.clear();
  to.valid = from.valid || from.useful;
  to.exact = from.valid && !from.alien;
  to.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); ++j)
    to.col_status[j] = lpBasisStatus(from.col_status[j]);
  to.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); ++i)
    to.row_status[i] = lpBasisStatus(from.row_status[i]);
}

void basisToObject(const LpBasis& from, HighsBasis& to) {
  to.valid = from.valid;
  to.alien = !from.exact;
  // was_alien only feeds a developer log line in Highs::setBasis; an exact
  // basis from getBasis() after a solve has was_alien = false.
  to.was_alien = !from.exact;
  basisStatusesToObject(from, to);
}

void basisStatusesToObject(const LpBasis& from, HighsBasis& to) {
  to.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); j++)
    to.col_status[j] = highsBasisStatus(from.col_status[j]);
  to.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); i++)
    to.row_status[i] = highsBasisStatus(from.row_status[i]);
}

}  // namespace lp_iface_conversions
