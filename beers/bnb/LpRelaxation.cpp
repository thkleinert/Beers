// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Derived from HiGHS 1.15.1 highs/mip/HighsLpRelaxation.cpp; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "beers/bnb/LpRelaxation.h"
#include "beers/util/det_effort.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <functional>
#include <memory>
#include <thread>

#include "beers/util/env_flag.hpp"
#include <cstdint>
#include <cstring>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <mutex>
#include <set>

#include "lp_data/HighsSolve.h"  // For useIpm()
#include "simplex/SimplexConst.h"
#include "beers/util/feature_controls.h"
#include "beers/lp_iface/BeersHighsConversions.h"
#include "beers/lp_iface/LpRequestDump.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "parallel/HighsParallel.h"
#include "mip/HighsCutPool.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/TreeWorker.h"
#include "mip/HighsPseudocost.h"
#include "mip/MipTimer.h"
#include "util/HighsCDouble.h"
#include "beers/util/CondVarWait.h"
#include "util/HighsHash.h"

// The MIP layer indexes the LP with HighsInt and hands its index arrays to
// the interface unconverted.
static_assert(std::is_same<LpIndex, HighsInt>::value,
              "LpRelaxation passes HighsInt index arrays as LpIndex");

void LpRelaxation::setProfiling(HighsProfiling* profiling) {
  assert(profiling);
  // Highs::optimizeLp needs a profiling target.
  lpsolver.setProfiling(profiling);
}

void LpRelaxation::getCutPool(HighsInt& num_col, HighsInt& num_cut,
                                   std::vector<double>& cut_lower,
                                   std::vector<double>& cut_upper,
                                   HighsSparseMatrix& cut_matrix) const {
  const ModelView lp = getModelView();
  num_col = lp.num_col;
  HighsInt num_lp_row = lp.num_row;
  HighsInt num_model_row = mipsolver.numRow();
  num_cut = num_lp_row - num_model_row;
  cut_lower.resize(num_cut);
  cut_upper.resize(num_cut);
  // Get a map from row index to cut row index
  std::vector<HighsInt> cut_row_index;
  cut_row_index.assign(num_lp_row, -1);
  HighsInt cut_num = 0;
  for (HighsInt iRow = 0; iRow < lp.num_row; iRow++) {
    if (lprows[iRow].origin != LpRow::Origin::kCutPool) continue;
    cut_row_index[iRow] = cut_num;
    cut_lower[cut_num] = lp.row_lower[iRow];
    cut_upper[cut_num] = lp.row_upper[iRow];
    cut_num++;
  }
  num_cut = cut_num;

  cut_matrix.num_col_ = lp.num_col;
  cut_matrix.num_row_ = num_cut;
  cut_matrix.format_ = MatrixFormat::kRowwise;

  std::vector<HighsInt> cut_matrix_length;
  cut_matrix_length.assign(num_cut, 0);
  const MatrixView a = getMatrixView();
  for (HighsInt iCol = 0; iCol < lp.num_col; iCol++) {
    for (HighsInt iEl = a.start[iCol]; iEl < a.start[iCol + 1]; iEl++) {
      HighsInt iCut = cut_row_index[a.index[iEl]];
      if (iCut >= 0) cut_matrix_length[iCut]++;
    }
  }
  cut_matrix.start_.resize(num_cut + 1);
  cut_matrix.start_[0] = 0;
  HighsInt num_cut_nz = 0;
  for (HighsInt iCut = 0; iCut < num_cut; iCut++) {
    HighsInt length = cut_matrix_length[iCut];
    cut_matrix_length[iCut] = cut_matrix.start_[iCut];
    num_cut_nz += length;
    cut_matrix.start_[iCut + 1] = num_cut_nz;
  }
  cut_matrix.index_.resize(num_cut_nz);
  cut_matrix.value_.resize(num_cut_nz);
  for (HighsInt iCol = 0; iCol < lp.num_col; iCol++) {
    for (HighsInt iEl = a.start[iCol]; iEl < a.start[iCol + 1]; iEl++) {
      HighsInt iCut = cut_row_index[a.index[iEl]];
      if (iCut >= 0) {
        cut_matrix.index_[cut_matrix_length[iCut]] = iCol;
        cut_matrix.value_[cut_matrix_length[iCut]] = a.value[iEl];
        cut_matrix_length[iCut]++;
      }
    }
  }
}

void LpRelaxation::LpRow::get(const BranchAndBound& mipsolver,
                                   HighsInt& len, const HighsInt*& inds,
                                   const double*& vals) const {
  switch (origin) {
    case kCutPool:
      mipsolver.mipdata_->cutpools[cutpoolindex].getCut(index, len, inds, vals);
      break;
    case kModel:
      mipsolver.mipdata_->getRow(index, len, inds, vals);
      break;
  };
}

HighsInt LpRelaxation::LpRow::getRowLen(
    const BranchAndBound& mipsolver) const {
  switch (origin) {
    case kCutPool:
      return mipsolver.mipdata_->cutpools[cutpoolindex].getRowLength(index);
    case kModel:
      return mipsolver.mipdata_->ARstart_[index + 1] -
             mipsolver.mipdata_->ARstart_[index];
  };

  assert(false);
  return -1;
}

bool LpRelaxation::LpRow::isIntegral(
    const BranchAndBound& mipsolver) const {
  switch (origin) {
    case kCutPool:
      return mipsolver.mipdata_->cutpools[cutpoolindex].cutIsIntegral(index);
    case kModel:
      return (mipsolver.mipdata_->rowintegral[index] != 0);
  };

  assert(false);
  return false;
}

double LpRelaxation::LpRow::getMaxAbsVal(
    const BranchAndBound& mipsolver) const {
  switch (origin) {
    case kCutPool:
      return mipsolver.mipdata_->cutpools[cutpoolindex].getMaxAbsCutCoef(index);
    case kModel:
      return mipsolver.mipdata_->maxAbsRowCoef[index];
  };

  assert(false);
  return 0.0;
}

// CONTRACT for the two slack-bound readers below: they feed
// HighsTransformedLp, whose transformed rows become GLOBALLY pooled cuts, so
// every bound they return must be globally valid.  For a kModel row that
// rules out the LP's own row bounds: row-active complementarity branching
// pins a model row NODE-LOCALLY and flushDomain pushes that pin into
// lpsolver's row_lower_/row_upper_ (see flushDomain and
// rowBoundsLocallyModified), so lprelaxation.rowLower/rowUpper are a
// subtree-local reading.  Read the GLOBAL domain's row bounds instead --
// the same baseline rowBoundsLocallyModified() uses, and the same source
// HighsTransformedLp already uses for column bounds (globaldom_.col_lower_).
// Cut rows are global by construction and keep reading the LP.
//
// These two readers are what makes the generic separators' cuts global even
// though the path and mod-k separators read the LP's own (node-local) row
// bounds: those reads only choose the aggregation (the path separator's row
// classification, the mod-k system that picks the weights); every cut is
// generated from a homogeneous aggregation of rows with their slacks and
// right-hand side 0, whose slacks HighsTransformedLp substitutes through
// slackLower/slackUpper (sd_capacity_bound.md, "Separators and
// propagators on `sd_exact_rows` models").
//
// Load-bearing on models with the exact strong-duality rows
// (BilevelAnnotations::sd_exact_rows): there CutSeparation registers the
// generic separators next to ComplementarityCuts and SdCapBoundCuts on a
// pair model, so a row pinned by row-active complementarity branching does
// reach the transformed LP, and the global reading here is what keeps their
// pooled cuts globally valid.  Pair models without the mark run the generic
// separators only in the root's integer cut phase (rootIntegerCutPhase),
// where no row is pinned node-locally.
double LpRelaxation::slackLower(HighsInt row,
                                     const VariableDomain& globaldom) const {
  switch (lprows[row].origin) {
    case LpRow::kCutPool:
      return double(globaldom.getMinCutActivity(
          mipsolver.mipdata_->cutpools[lprows[row].cutpoolindex],
          lprows[row].index));
    case LpRow::kModel: {
      const HighsInt index = lprows[row].index;
      double rowlower = index < (HighsInt)globaldom.row_lower_.size()
                            ? globaldom.row_lower_[index]
                            : mipsolver.rowLower(index);
      if (rowlower != -kHighsInf) return rowlower;
      return globaldom.getMinActivity(index);
    }
  };

  assert(false);
  return -kHighsInf;
}

double LpRelaxation::slackUpper(HighsInt row,
                                     const VariableDomain& globaldom) const {
  switch (lprows[row].origin) {
    case LpRow::kCutPool:
      return rowUpper(row);
    case LpRow::kModel: {
      const HighsInt index = lprows[row].index;
      double rowupper = index < (HighsInt)globaldom.row_upper_.size()
                            ? globaldom.row_upper_[index]
                            : mipsolver.rowUpper(index);
      if (rowupper != kHighsInf) return rowupper;
      return globaldom.getMaxActivity(index);
    }
  };

  assert(false);
  return kHighsInf;
}

LpRelaxation::LpRelaxation(const BranchAndBound& mipsolver)
    : mipsolver(mipsolver), lp_object_(lpsolver), worker_(nullptr) {
  setUpSolver();
  // Log output off, the MIP's seed, and the feasibility tolerances the MIP
  // derives from mip_feasibility_tolerance.
  solve_settings_.lp = relaxationSettings(*mipsolver.options_mip_);
  applySettings();
  status = Status::kNotSet;
  numlpiters = 0;
  avgSolveIters = 0;
  numSolved = 0;
  epochs = 0;
  maxNumFractional = 0;
  lastAgeCall = 0;
  objective = -kHighsInf;
  currentbasisstored = false;
  adjustSymBranchingCol = true;
  solved_first_lp = true;
}

// Used in LP-based primal heuristics (RINS, RENS, tryRoundedPoint,
// randomizedRounding, shifting, feasibilityPump) to create a local LP
// relaxation using the MIP solver's LP relaxation
LpRelaxation::LpRelaxation(const LpRelaxation& other)
    : mipsolver(other.mipsolver),
      lp_object_(lpsolver),
      // Each group of Beers state keeps what its keptByCopy rule says
      // (beers/bnb): the solve settings keep the LP settings, the simplex
      // variant and the cutoff; the shared-write rules keep the side-thread
      // rule and its proof context (a copy of a side-thread LP lives on that
      // thread too); the free-side rule keeps whether it is off; the scratch,
      // the root LP report, the solve purposes, the probe chain and the face
      // lane keep nothing.
      solve_settings_(beers::bnb::RelaxationSolveSettings::keptByCopy(
          other.solve_settings_)),
      lprows(other.lprows),
      fractionalints(other.fractionalints),
      scratch_(beers::bnb::LpRelaxationScratch::keptByCopy(other.scratch_)),
      free_sides_(beers::bnb::FreeSideState::keptByCopy(other.free_sides_)),
      objective(other.objective),
      basischeckpoint(other.basischeckpoint),
      currentbasisstored(other.currentbasisstored),
      adjustSymBranchingCol(other.adjustSymBranchingCol),
      worker_(nullptr),
      // A copy starts detached from the solve-work tally.
      work_tally_(nullptr),
      shared_writes_(
          beers::bnb::SharedWriteState::keptByCopy(other.shared_writes_)),
      root_lp_(beers::bnb::RootLpState::keptByCopy(other.root_lp_)),
      purpose_(beers::bnb::LpSolvePurpose::keptByCopy(other.purpose_)),
      probe_chain_(beers::bnb::ProbeChainState::keptByCopy(other.probe_chain_)),
      face_(beers::bnb::FaceLaneState::keptByCopy(other.face_)) {
  // The copy recipe: same options (output_flag off, passOptions), model
  // and basis; no callback, no profiling target.
  lp_object_.copyFrom(const_cast<BeersObjectLp&>(other.lp_object_));
  colLbBuffer.resize(mipsolver.numCol());
  colUbBuffer.resize(mipsolver.numCol());
  status = Status::kNotSet;
  numlpiters = 0;
  avgSolveIters = 0;
  numSolved = 0;
  epochs = 0;
  maxNumFractional = 0;
  lastAgeCall = 0;
  objective = -kHighsInf;
  solved_first_lp = true;
}

void LpRelaxation::loadModel() {
  // A reload (a restart's presolved model) starts the face lane afresh.
  face_.restartStarts();
  HighsLp lpmodel = *mipsolver.model_;
  lpmodel.col_lower_ = worker_ ? worker_->getGlobalDomain().col_lower_
                               : mipsolver.mipdata_->getDomain().col_lower_;
  lpmodel.col_upper_ = worker_ ? worker_->getGlobalDomain().col_upper_
                               : mipsolver.mipdata_->getDomain().col_upper_;
  // A new model (a restart's) starts without the exact-bounds state of an
  // unbounded root LP (passDomainBoundsExactly).
  free_sides_.domain_bounds_exact = false;
  {
    const std::vector<double> dom_lower = lpmodel.col_lower_;
    const std::vector<double> dom_upper = lpmodel.col_upper_;
    keepModelFreeSides(lpmodel.num_col_, nullptr, 0,
                       lpmodel.col_lower_.data(), lpmodel.col_upper_.data());
    free_sides_.num_free_side_cols = 0;
    for (HighsInt j = 0; j < lpmodel.num_col_; ++j)
      if (lpmodel.col_lower_[j] < dom_lower[j] ||
          lpmodel.col_upper_[j] > dom_upper[j])
        ++free_sides_.num_free_side_cols;
  }
  lpmodel.offset_ = 0;
  lprows.clear();
  lprows.reserve(lpmodel.num_row_);
  for (HighsInt i = 0; i != lpmodel.num_row_; ++i)
    lprows.push_back(LpRow::model(i));
  lpmodel.integrality_.clear();
  // CONTRACT: bilevel annotations are indexed against the model that
  // published them. This copy feeds sub-MIPs and the restart presolve, whose
  // column spaces differ, so carrying them over would let a consumer address
  // unrelated columns. Drop them (incl. the SD template); the root solve
  // re-derives presolved-space copies from orig_model_ in runMipPresolve, and
  // a sub-MIP must not use them at all (its incumbent is only a LOCAL bound).
  // Clearing is the safe direction: a sub-MIP that does not separate SD cuts
  // is weaker, never wrong.
  // (rationale + measurements: docs/presolve_raw_index_contract.md)
  lpmodel.bilevel_.clear();
  HighsInt num_col = lpmodel.num_col_;
  lpsolver.clearSolver();
  // The solver object keeps the HighsLp as it is (names, the bilevel_
  // residue); passModel clears the incumbent model first.
  lpsolver.passModel(std::move(lpmodel));
  colLbBuffer.resize(num_col);
  colUbBuffer.resize(num_col);
}

void LpRelaxation::resetToGlobalDomain(const VariableDomain& globaldom) {
  changeColBoundsRange(0, mipsolver.numCol() - 1, globaldom.col_lower_.data(),
                       globaldom.col_upper_.data());
  // Rows get the same hard resync as columns.  Without it, LP row bounds
  // rely entirely on the incremental changedrows_ flush discipline
  // (row-active pins, their backtracks, and pending markers carried by
  // domain copies); a single missed marker would leave stale row bounds
  // in the LP with no periodic correction.  Only the model rows are
  // touched -- cut rows are appended behind them.
  if (mipsolver.numRow() > 0 &&
      (HighsInt)globaldom.row_lower_.size() >= mipsolver.numRow())
    lpsolver.changeRowsBounds(0, mipsolver.numRow() - 1,
                                   globaldom.row_lower_.data(),
                                   globaldom.row_upper_.data());
}

void LpRelaxation::computeBasicDegenerateDuals(
    double threshold, VariableDomain& localdom, VariableDomain& globaldom,
    HighsConflictPool& conflictpool, HighsPseudocost& pseudocost,
    bool getdualproof) {
  if (!lpsolver.hasInvert()) {
    return;
  }

  HighsInt k = 0;
  const ModelView lp = getModelView();
  // The degenerate duals are written into the solution in place (callers
  // read them back through getSolution()).  The candidates are found first:
  // mutable access to a shared engine's solution copies the engine, which
  // most calls (no degenerate basic integral column) do not need.
  const std::vector<double>& col_value = colValues();
  scratch_.degenerate_cands.clear();
  // Only whether each integral column is basic: read one at a time, it
  // needs neither the rest of the basis nor a nonbasic column's side
  for (HighsInt col : mipsolver.mipdata_->integral_cols) {
    if (!lpsolver.basisStatusIsBasic(col)) continue;
    const double lb = lp.col_lower[col];
    const double ub = lp.col_upper[col];
    if (ub - lb < mipsolver.mipdata_->feastol) continue;

    if (col_value[col] - lb < ub - col_value[col]) {
      if (col_value[col] > lb + mipsolver.mipdata_->feastol) continue;

      scratch_.degenerate_cands.push_back(col);
      ++k;
    } else {
      if (col_value[col] < ub - mipsolver.mipdata_->feastol) continue;

      scratch_.degenerate_cands.push_back(~col);
      ++k;
    }
  }

  if (k == 0) return;

  std::vector<double>& col_dual = mutableColDuals();
  const std::vector<double>& row_value = rowValues();
  const std::vector<double>& row_dual = rowDuals();
  for (HighsInt c : scratch_.degenerate_cands) col_dual[c >= 0 ? c : ~c] = c >= 0 ? 1.0 : -1.0;

  const HighsInt num_row = lp.num_row;
  const HighsInt num_col = lp.num_col;

  if (row_ep.dim < num_row) {
    row_ep.setup(num_row);

    if ((HighsInt)row_ap.values.size() < num_col) {
      row_ap.setDimension(num_col);
      dualproofvals.reserve(num_col);
      dualproofinds.reserve(num_col);
    }
  }

  const HighsInt* basicIndex = basicHeader();

  for (HighsInt row = 0; k > 0; row++) {
    HighsInt var = basicIndex[row];
    if (var >= num_col) continue;
    if (std::fabs(col_dual[var]) != 1.0) continue;

    --k;
    basisInverseRow(row, row_ep);

    double sign = col_dual[var];
    col_dual[var] = 0.0;
    double degenerateColDual = kHighsInf;
    for (HighsInt i = 0; i < row_ep.count; ++i) {
      HighsInt iRow = row_ep.index[i];
      const double lb = lp.row_lower[iRow];
      const double ub = lp.row_upper[iRow];
      if (lb == ub) continue;
      const double dual = row_dual[iRow];

      double val = -sign * row_ep.array[iRow];
      if (val > 0) {
        if (row_value[iRow] - lb > mipsolver.mipdata_->feastol) {
          degenerateColDual = std::min(degenerateColDual, -dual / val);
          if (degenerateColDual < threshold) break;
        }
      } else {
        if (ub - row_value[iRow] > mipsolver.mipdata_->feastol) {
          degenerateColDual = std::min(degenerateColDual, -dual / val);
          if (degenerateColDual < threshold) break;
        }
      }
    }

    if (degenerateColDual < threshold) continue;

    row_ap.clear();
    for (HighsInt i = 0; i < row_ep.count; ++i) {
      HighsInt iRow = row_ep.index[i];

      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      getRow(iRow, len, inds, vals);

      for (HighsInt j = 0; j < len; ++j)
        row_ap.add(inds[j], row_ep.array[iRow] * vals[j]);
    }

    // Terms up to eps leave the aggregated row.  The proof below must stay
    // valid without them: each dropped term moves to the right-hand side at
    // its smallest activity over the global domain, and a dropped term on
    // a column unbounded in that direction leaves no valid proof.
    double eps = mipsolver.mipdata_->epsilon;
    HighsCDouble dropped_min_activity = 0;
    bool dropped_unbounded = false;
    row_ap.cleanup([&](HighsInt iCol, double val) {
      if (std::fabs(val) > eps) return false;
      // the sum's marker of an entry that cancelled to zero
      if (val == (std::numeric_limits<double>::min)()) return true;
      const double proofval = sign * val;
      if (proofval > 0) {
        if (globaldom.col_lower_[iCol] == -kHighsInf)
          dropped_unbounded = true;
        else
          dropped_min_activity += proofval * globaldom.col_lower_[iCol];
      } else if (proofval < 0) {
        if (globaldom.col_upper_[iCol] == kHighsInf)
          dropped_unbounded = true;
        else
          dropped_min_activity += proofval * globaldom.col_upper_[iCol];
      }
      return true;
    });

    for (HighsInt iCol : row_ap.nonzeroinds) {
      if (iCol == var) continue;

      const double lb = lp.col_lower[iCol];
      const double ub = lp.col_upper[iCol];
      if (lb == ub) continue;
      const double dual = col_dual[iCol];

      double val = sign * row_ap.getValue(iCol);
      if (val > mipsolver.mipdata_->epsilon) {
        if (col_value[iCol] - lb > mipsolver.mipdata_->feastol) {
          degenerateColDual = std::min(degenerateColDual, -dual / val);
          if (degenerateColDual < threshold) break;
        }
      } else if (val < -mipsolver.mipdata_->epsilon) {
        if (ub - col_value[iCol] > mipsolver.mipdata_->feastol) {
          degenerateColDual = std::min(degenerateColDual, -dual / val);
          if (degenerateColDual < threshold) break;
        }
      }
    }

    if (degenerateColDual < threshold) continue;

    if (degenerateColDual == kHighsInf && getdualproof) {
      // The right-hand side: each row of the aggregation at the side its
      // multiplier bounds, summed in extended precision, less the dropped
      // terms' smallest activity.  A multiplier up to eps takes that side
      // too; with the side infinite there is no valid proof.
      bool proof_valid = !dropped_unbounded;
      HighsCDouble rhs = -dropped_min_activity;
      for (HighsInt i = 0; proof_valid && i < row_ep.count; ++i) {
        HighsInt iRow = row_ep.index[i];
        const double lb = lp.row_lower[iRow];
        const double ub = lp.row_upper[iRow];

        double val = sign * row_ep.array[iRow];
        if (ub == lb || val > mipsolver.mipdata_->epsilon) {
          rhs += val * ub;
        } else if (val < -mipsolver.mipdata_->epsilon) {
          rhs += val * lb;
        } else if (val > 0) {
          if (ub == kHighsInf)
            proof_valid = false;
          else
            rhs += val * ub;
        } else if (val < 0) {
          if (lb == -kHighsInf)
            proof_valid = false;
          else
            rhs += val * lb;
        }
      }
      if (!proof_valid) continue;

      dualproofvals.resize(row_ap.nonzeroinds.size());
      for (HighsInt i = 0; i < (HighsInt)row_ap.nonzeroinds.size(); ++i)
        dualproofvals[i] = sign * row_ap.getValue(row_ap.nonzeroinds[i]);

      DomainChange domchg;
      domchg.column = var;
      if (sign == 1.0) {
        domchg.boundtype = HighsBoundType::kUpper;
        domchg.boundval = lp.col_lower[var];
      } else {
        domchg.boundtype = HighsBoundType::kLower;
        domchg.boundval = lp.col_upper[var];
      }

      localdom.conflictAnalyzeReconvergence(
          domchg, row_ap.nonzeroinds.data(), dualproofvals.data(),
          static_cast<HighsInt>(row_ap.nonzeroinds.size()),
          static_cast<double>(rhs), conflictpool, globaldom, pseudocost);

      continue;
    }

    col_dual[var] = sign * double(degenerateColDual);
  }
}

double LpRelaxation::computeBestEstimate(const HighsPseudocost& ps) const {
  return bestEstimate(mipsolver, ps, objective, fractionalints);
}

double LpRelaxation::bestEstimate(
    const BranchAndBound& mipsolver, const HighsPseudocost& ps,
    double objective,
    const std::vector<std::pair<HighsInt, double>>& fractionalints) {
  HighsCDouble estimate = objective;

  if (!fractionalints.empty()) {
    // because the pseudocost may be zero, we add an offset to the pseudocost so
    // that we always have some part of the estimate depending on the
    // fractionality.

    HighsCDouble increase = 0.0;
    double offset =
        mipsolver.mipdata_->feastol * std::max(std::abs(objective), 1.0) /
        static_cast<double>(mipsolver.mipdata_->integral_cols.size());

    for (const std::pair<HighsInt, double>& f : fractionalints) {
      increase += std::min(ps.getPseudocostUp(f.first, f.second, offset),
                           ps.getPseudocostDown(f.first, f.second, offset));
    }

    estimate += double(increase);
  }

  return double(estimate);
}

double LpRelaxation::computeLPDegneracy(
    const VariableDomain& localdomain) const {
  if (!lpsolver.dualValuesValid() || !lpsolver.basisValid()) {
    return 1.0;
  }

  LpSolveResult state;
  lp_object_.solveState(state);
  double dualFeasTol = state.max_dual_infeasibility;

  const std::vector<double>& row_dual = rowDuals();
  const std::vector<double>& col_dual = colDuals();
  const ModelView lp = getModelView();

  HighsInt numFixedRows = 0;
  HighsInt numInequalities = 0;
  HighsInt numBasicEqualities = 0;
  // Every status is read: once, in bulk
  std::vector<LpBasisStatus>& cstat = scratch_.degeneracy_cstat;
  std::vector<LpBasisStatus>& rstat = scratch_.degeneracy_rstat;
  getBasisStatuses(cstat, rstat);

  for (HighsInt i = 0; i < numRows(); ++i) {
    if (lp.row_lower[i] != lp.row_upper[i]) {
      ++numInequalities;

      if (rstat[i] != LpBasisStatus::kBasic) {
        if (std::abs(row_dual[i]) > dualFeasTol) ++numFixedRows;
      }
    } else
      numBasicEqualities += rstat[i] == LpBasisStatus::kBasic;
  }

  HighsInt numAlreadyFixedCols = 0;
  HighsInt numFixedCols = 0;
  for (HighsInt i = 0; i < numCols(); ++i) {
    if (cstat[i] != LpBasisStatus::kBasic) {
      if (std::abs(col_dual[i]) > dualFeasTol)
        ++numFixedCols;
      else if (localdomain.col_lower_[i] == localdomain.col_upper_[i])
        ++numAlreadyFixedCols;
    }
  }

  HighsInt base = numCols() - numAlreadyFixedCols + numInequalities +
                  numBasicEqualities - numRows();

  double degenerateColumnShare =
      base > 0 ? 1.0 - double(numFixedCols + numFixedRows) / base : 0.0;

  double varConsRatio =
      numRows() > 0
          ? double(numCols() + numInequalities + numBasicEqualities -
                   numFixedCols - numFixedRows - numAlreadyFixedCols) /
                numRows()
          : 1.0;
  double fac1 = degenerateColumnShare < 0.8
                    ? 1.0
                    : std::pow(10.0, 10 * (degenerateColumnShare - 0.7));
  double fac2 = varConsRatio < 2.0 ? 1.0 : 10.0 * varConsRatio;

  return fac1 * fac2;
}

void LpRelaxation::addCuts(HighsCutSet& cutset) {
  HighsInt numcuts = cutset.numCuts();
  assert(lpsolver.getNumRow() == (HighsInt)lprows.size());
  if (numcuts > 0) {
    status = Status::kNotSet;
    currentbasisstored = false;
    basischeckpoint.reset();

    // The rows are checked before they are added (BeersObjectLp::addRows);
    // a refused set is not added at all, so the LP and lprows stay in step
    // and the cuts go back to their pools as not in the LP.
    const LpReturn added = lp_object_.addRows(
        numcuts, cutset.lower_.data(), cutset.upper_.data(),
        cutset.ARvalue_.size(), cutset.ARstart_.data(), cutset.ARindex_.data(),
        cutset.ARvalue_.data());
    if (added == LpReturn::kError) {
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kWarning,
                   "LpRelaxation::addCuts: %d cuts refused by the LP\n",
                   int(numcuts));
      assert(added != LpReturn::kError);
      for (HighsInt i = 0; i != numcuts; ++i)
        mipsolver.mipdata_->cutpools[cutset.cutpools[i]].lpCutRemoved(
            cutset.cutindices[i], mipsolver.mipdata_->parallelLockActive());
    } else {
      assert(added == LpReturn::kOk);
      lprows.reserve(lprows.size() + numcuts);
      for (HighsInt i = 0; i != numcuts; ++i)
        lprows.push_back(LpRow::cut(cutset.cutindices[i], cutset.cutpools[i]));
    }
    assert(lpsolver.getNumRow() == (HighsInt)lprows.size());
    cutset.clear();
  }
}

void LpRelaxation::removeObsoleteRows(bool notifyPool) {
  HighsInt nlprows = numRows();
  HighsInt nummodelrows = getNumModelRows();
  std::vector<HighsInt> deletemask;

  HighsInt ndelcuts = 0;
  for (HighsInt i = nummodelrows; i != nlprows; ++i) {
    assert(lprows[i].origin == LpRow::Origin::kCutPool);
    if (rowBasisStatus(i) == LpBasisStatus::kBasic) {
      if (ndelcuts == 0) deletemask.resize(nlprows);
      ++ndelcuts;
      deletemask[i] = 1;
      if (notifyPool) {
        mipsolver.mipdata_->cutpools[lprows[i].cutpoolindex].lpCutRemoved(
            lprows[i].index, mipsolver.mipdata_->parallelLockActive());
      }
    }
  }

  removeCuts(ndelcuts, deletemask);
}

void LpRelaxation::removeWorkerSpecificRows() {
  HighsInt nlprows = numRows();
  HighsInt nummodelrows = getNumModelRows();
  std::vector<HighsInt> deletemask;

  HighsInt ndelcuts = 0;
  for (HighsInt i = nummodelrows; i != nlprows; ++i) {
    assert(lprows[i].origin == LpRow::Origin::kCutPool);
    if (lprows[i].cutpoolindex > 0) {
      if (ndelcuts == 0) deletemask.resize(nlprows);
      ++ndelcuts;
      deletemask[i] = 1;
    }
  }

  if (ndelcuts > 0) {
    HighsBasis root_basis = mipsolver.mipdata_->firstrootbasis;
    root_basis.row_status.resize(numRows(), HighsBasisStatus::kBasic);
    setBasis(root_basis);
  }

  removeCuts(ndelcuts, deletemask);
}

void LpRelaxation::removeCuts(HighsInt ndelcuts,
                                   std::vector<HighsInt>& deletemask) {
  if (ndelcuts > 0) {
    LpBasis basis;
    getBasis(basis);
    HighsInt nlprows = lpsolver.getNumRow();
    // Deleting a BASIC row keeps the compacted basis consistent (one fewer
    // row, one fewer basic).  Deleting a NONBASIC (tight) row -- the common
    // case for a retracted provisional SD cut, whose face the re-solved LP
    // sits on -- leaves one basic variable too many; repairing that needs a
    // pivot, so don't hand the broken basis to setBasis (it would reject it
    // with an error and possibly assert in debug).  Let optimizeLp start
    // from the solver's own post-deleteRows state instead.
    // (Before deleteRows the mask is 1 = delete / 0 = keep; deleteRows
    // rewrites it to new-index / -1.)
    bool allDeletedBasic = true;
    if (basis.valid) {
      for (HighsInt i = mipsolver.numRow(); i != nlprows; ++i)
        if (deletemask[i] != 0 &&
            basis.row_status[i] != LpBasisStatus::kBasic) {
          allDeletedBasic = false;
          break;
        }
    }
    lpsolver.deleteRows(deletemask.data());
    for (HighsInt i = mipsolver.numRow(); i != nlprows; ++i) {
      if (deletemask[i] >= 0) {
        lprows[deletemask[i]] = lprows[i];
        basis.row_status[deletemask[i]] = basis.row_status[i];
      }
    }

    basis.row_status.resize(basis.row_status.size() - ndelcuts);
    lprows.resize(lprows.size() - ndelcuts);

    assert(lpsolver.getNumRow() == (HighsInt)lprows.size());
    if (allDeletedBasic) setBasis(basis);
    sharedProfilingSolveCall("LP0");
    solveLpWith(solve_settings_.simplex_method);
    refuseNonFiniteAnswer(/*duals=*/true);
  }
}

void LpRelaxation::removeCuts() {
  HighsInt nlprows = lpsolver.getNumRow();
  HighsInt modelrows = mipsolver.numRow();

  lpsolver.deleteRows(modelrows, nlprows - 1);
  for (HighsInt i = modelrows; i != nlprows; ++i) {
    if (lprows[i].origin == LpRow::Origin::kCutPool) {
      mipsolver.mipdata_->cutpools[lprows[i].cutpoolindex].lpCutRemoved(
          lprows[i].index, mipsolver.mipdata_->parallelLockActive());
    }
  }
  lprows.resize(modelrows);
}

void LpRelaxation::performAging(bool deleteRows) {
  HighsInt agelimit;

  {
    LpSolveResult state;
    lp_object_.solveState(state);
    if (!state.basis_valid ||
        state.max_dual_infeasibility > mipsolver.mipdata_->feastol ||
        !lpsolver.dualValuesValid())
      return;
  }

  if (deleteRows) {
    agelimit = mipsolver.options_mip_->mip_lp_age_limit;

    ++epochs;
    if (epochs % std::max(agelimit >> 1, HighsInt{2}) != 0)
      agelimit = kHighsIInf;
    else if ((HighsInt)epochs < agelimit)
      agelimit = epochs;
  } else {
    if (lastAgeCall == numlpiters) return;
    agelimit = kHighsIInf;
  }

  lastAgeCall = numlpiters;

  HighsInt nlprows = numRows();
  HighsInt nummodelrows = getNumModelRows();
  std::vector<HighsInt> deletemask;
  const double dual_feasibility_tolerance = dualFeasibilityTolerance();

  HighsInt ndelcuts = 0;
  // (read at the first nonbasic cut row: once per call)
  const std::vector<double>* row_dual = nullptr;
  for (HighsInt i = nummodelrows; i != nlprows; ++i) {
    assert(lprows[i].origin == LpRow::Origin::kCutPool);
    if (rowBasisStatus(i) == LpBasisStatus::kBasic) {
      lprows[i].age += (deleteRows || lprows[i].age != 0);
      if (lprows[i].age > agelimit) {
        if (ndelcuts == 0) deletemask.resize(nlprows);
        ++ndelcuts;
        deletemask[i] = 1;
        mipsolver.mipdata_->cutpools[lprows[i].cutpoolindex].lpCutRemoved(
            lprows[i].index, mipsolver.mipdata_->parallelLockActive());
      }
    } else if (std::abs((row_dual ? *row_dual : *(row_dual = &rowDuals()))[i]) >
               dual_feasibility_tolerance) {
      lprows[i].age = 0;
    }
  }

  removeCuts(ndelcuts, deletemask);
}

void LpRelaxation::notifyCutPoolsLpCopied(HighsInt n) {
  HighsInt nlprows = numRows();
  HighsInt modelrows = mipsolver.numRow();
  for (HighsInt i = modelrows; i != nlprows; ++i) {
    if (lprows[i].origin == LpRow::Origin::kCutPool) {
      mipsolver.mipdata_->cutpools[lprows[i].cutpoolindex].increaseNumLps(
          lprows[i].index, n);
    }
  }
}

void LpRelaxation::flushDomain(VariableDomain& domain, bool continuous) {
  if (!domain.getChangedCols().empty()) {
    if (&domain == &mipsolver.mipdata_->getDomain()) continuous = true;
    currentbasisstored = false;
    if (!continuous) domain.removeContinuousChangedCols();
    HighsInt numChgCols = domain.getChangedCols().size();
    if (numChgCols != 0) {
      const HighsInt* chgCols = domain.getChangedCols().data();
      for (HighsInt i = 0; i < numChgCols; ++i) {
        HighsInt col = chgCols[i];
        colLbBuffer[i] = domain.col_lower_[col];
        colUbBuffer[i] = domain.col_upper_[col];
      }
      keepModelFreeSides(numChgCols, chgCols, 0, colLbBuffer.data(),
                            colUbBuffer.data());

      lpsolver.changeColsBounds(numChgCols, chgCols, colLbBuffer.data(),
                                colUbBuffer.data());
    }
    domain.clearChangedCols();
  }

  // Row-active complementarity branching tightens node-local row bounds; push
  // them to the LP relaxation so the node LP enforces the forced equality.
  if (!domain.getChangedRows().empty()) {
    currentbasisstored = false;
    HighsInt numChgRows = domain.getChangedRows().size();
    const HighsInt* chgRows = domain.getChangedRows().data();
    std::vector<double> rowLbBuffer(numChgRows), rowUbBuffer(numChgRows);
    for (HighsInt i = 0; i < numChgRows; ++i) {
      HighsInt row = chgRows[i];
      rowLbBuffer[i] = domain.row_lower_[row];
      rowUbBuffer[i] = domain.row_upper_[row];
    }
    lpsolver.changeRowsBounds(numChgRows, chgRows, rowLbBuffer.data(),
                              rowUbBuffer.data());
    domain.clearChangedRows();
  }
}


bool LpRelaxation::computeDualProof(const VariableDomain& globaldomain,
                                         double upperbound,
                                         std::vector<HighsInt>& inds,
                                         std::vector<double>& vals, double& rhs,
                                         bool extractCliques) const {
#if 0
  const HighsBasis& basis = lpsolver.getBasis();
  const HighsSolution& sol = lpsolver.getSolution();
  HighsCDouble proofRhs = upperbound;
  assert(lpsolver.getInfo().max_dual_infeasibility <=
         mipsolver.mipdata_->feastol);

  proofRhs -= lpsolver.getInfo().objective_function_value;
  inds.clear();
  vals.clear();
  double maxVal = 0.0;
  double maxValGlb = 0.0;
  double sumLocal = 0.0;
  HighsInt numLocalCols = 0;
  const HighsInt numCol = lpsolver.getNumCol();
  for (HighsInt i : mipsolver.mipdata_->integral_cols) {
    if (basis.col_status[i] == HighsBasisStatus::kBasic) continue;

    if (sol.col_dual[i] > kHighsTiny) {
      if (sol.col_value[i] != globaldomain.col_lower_[i]) {
        maxVal = std::max(sol.col_dual[i], maxVal);
        sumLocal += sol.col_dual[i];
        ++numLocalCols;
      }
    } else if (sol.col_dual[i] < -kHighsTiny) {
      if (sol.col_value[i] != globaldomain.col_upper_[i]) {
        maxVal = std::max(-sol.col_dual[i], maxVal);
        sumLocal += -sol.col_dual[i];
        ++numLocalCols;
      }
    } else
      continue;

    proofRhs += sol.col_value[i] * sol.col_dual[i];

    vals.push_back(sol.col_dual[i]);
    inds.push_back(i);
  }

  int expShift;
  std::frexp(maxVal - mipsolver.mipdata_->epsilon, &expShift);
  expShift = -expShift;

  HighsInt len = vals.size();

  double minGlbVal = numLocalCols == 0
                         ? 0.0
                         : std::ldexp(sumLocal / numLocalCols, expShift) -
                               mipsolver.mipdata_->feastol;

  for (HighsInt i = len - 1; i >= 0; --i) {
    HighsInt iCol = inds[i];
    double val = std::ldexp(vals[i], expShift);

    bool remove = false;

    double absVal = std::fabs(val);
    if (absVal <= mipsolver.mipdata_->feastol || globaldomain.isFixed(iCol)) {
      if (vals[i] > 0) {
        if (globaldomain.col_lower_[iCol] == -kHighsInf) return false;
        proofRhs -= vals[i] * globaldomain.col_lower_[iCol];
      } else {
        if (globaldomain.col_upper_[iCol] == kHighsInf) return false;
        proofRhs -= vals[i] * globaldomain.col_upper_[iCol];
      }

      remove = true;
    } else if (absVal < minGlbVal) {
      if (vals[i] > 0)
        remove = sol.col_value[iCol] == globaldomain.col_lower_[iCol];
      else
        remove = sol.col_value[iCol] == globaldomain.col_upper_[iCol];

      if (remove) proofRhs -= vals[i] * sol.col_value[iCol];
    }

    if (remove) {
      --len;
      vals[i] = vals[len];
      inds[i] = inds[len];
    } else {
      vals[i] = val;
    }
  }

  vals.resize(len);
  inds.resize(len);

  rhs = std::ldexp(double(proofRhs), expShift);

  globaldomain.tightenCoefficients(inds.data(), vals.data(), inds.size(), rhs);

  mipsolver.mipdata_->debugSolution.checkCut(inds.data(), vals.data(),
                                             inds.size(), rhs);
  if (extractCliques)
    mipsolver.mipdata_->cliquetable.extractCliquesFromCut(
        mipsolver, inds.data(), vals.data(), inds.size(), rhs);

  return true;
#else
  // The baseline the caller folds against is also the row-pin reference
  // (side-thread copies pass their pristine private snapshot).
  if (rowBoundsLocallyModified(globaldomain)) return false;

  std::vector<double> row_dual = rowDuals();
  const std::vector<double>& col_value = colValues();

  const ModelView lp = getModelView();

  assert(std::isfinite(upperbound));
  HighsCDouble upper = upperbound;

  for (HighsInt i = 0; i != lp.num_row; ++i) {
    // @FlipRowDual row_dual[i] < 0 became row_dual[i] > 0
    if (row_dual[i] > 0) {
      if (lp.row_lower[i] != -kHighsInf)
        // @FlipRowDual += became -=
        upper -= static_cast<HighsCDouble>(row_dual[i]) * lp.row_lower[i];
      else
        row_dual[i] = 0;
      // @FlipRowDual row_dual[i] > 0 became row_dual[i] < 0
    } else if (row_dual[i] < 0) {
      if (lp.row_upper[i] != kHighsInf)
        // @FlipRowDual += became -=
        upper -= static_cast<HighsCDouble>(row_dual[i]) * lp.row_upper[i];
      else
        row_dual[i] = 0;
    }
  }

  inds.clear();
  vals.clear();
  inds.reserve(lp.num_col);
  vals.reserve(lp.num_col);
  const MatrixView a = getMatrixView();
  for (HighsInt i = 0; i != lp.num_col; ++i) {
    HighsInt start = a.start[i];
    HighsInt end = a.start[i + 1];

    HighsCDouble exactVal = lp.col_cost[i];

    for (HighsInt j = start; j != end; ++j) {
      if (row_dual[a.index[j]] == 0) continue;
      // @FlipRowDual += became -=
      exactVal -=
          static_cast<HighsCDouble>(a.value[j]) * row_dual[a.index[j]];
    }

    double val = static_cast<double>(exactVal);

    if (termIsZero(val, globaldomain.col_lower_[i], globaldomain.col_upper_[i],
                   mipsolver.mipdata_->epsilon))
      continue;

    bool removeValue = std::fabs(val) <= mipsolver.mipdata_->feastol;

    if (!removeValue &&
        (globaldomain.col_lower_[i] == globaldomain.col_upper_[i] ||
         mipsolver.isColContinuous(i))) {
      if (val > 0)
        removeValue = col_value[i] - globaldomain.col_lower_[i] <=
                      mipsolver.mipdata_->feastol;
      else
        removeValue = globaldomain.col_upper_[i] - col_value[i] <=
                      mipsolver.mipdata_->feastol;
    }

    if (removeValue) {
      if (val < 0) {
        if (globaldomain.col_upper_[i] == kHighsInf) return false;
        upper -= exactVal * globaldomain.col_upper_[i];
      } else {
        if (globaldomain.col_lower_[i] == -kHighsInf) return false;

        upper -= exactVal * globaldomain.col_lower_[i];
      }

      continue;
    }

    vals.push_back(val);
    inds.push_back(i);
  }

  rhs = double(upper);
  assert(std::isfinite(rhs));
  globaldomain.tightenCoefficients(inds.data(), vals.data(), inds.size(), rhs);

  mipsolver.mipdata_->debugSolution.checkCut(inds.data(), vals.data(),
                                             inds.size(), rhs);
  // Clique extraction writes the shared cliquetable and the live global
  // domain: never while shared writes are deferred (the parallel root probe:
  // side workers run beside the main thread, and worker 0 must not write
  // what they read).  The pass hands its harvested proofs to the
  // extraction after the join.
  if (extractCliques && sharedWritesDeferred()) ++shared_writes_.deferred_proofs;
  if (extractCliques && !sharedWritesDeferred() &&
      !mipsolver.mipdata_->parallelLockActive())
    mipsolver.mipdata_->cliquetable.extractCliquesFromCut(
        mipsolver, inds.data(), vals.data(), inds.size(), rhs);

  return true;
#endif
}

void LpRelaxation::storeDualInfProof() {
  assert(lp_object_.lastResult().status == LpStatus::kInfeasible);
  hasdualproof = false;
  // Side-thread copies build proofs only against their pristine private
  // baseline (race-free); without a context, no proofs at all.
  if (shared_writes_.side_thread && !shared_writes_.proof_domain) return;
  const VariableDomain& proof_baseline =
      shared_writes_.proof_domain
          ? *shared_writes_.proof_domain
          : ((worker_ && mipsolver.mipdata_->parallelLockActive())
                 ? worker_->getGlobalDomain()
                 : mipsolver.mipdata_->getDomain());
  if (rowBoundsLocallyModified(proof_baseline)) return;
  if (!lp_object_.lastResult().basis_valid) return;
  HighsInt num_row = lpsolver.getNumRow();
  HighsInt num_col = lpsolver.getNumCol();

  if (row_ep.dim < num_row) {
    row_ep.setup(num_row);

    if ((HighsInt)row_ap.values.size() < num_col) {
      row_ap.setDimension(num_col);
      dualproofvals.reserve(num_col);
      dualproofinds.reserve(num_col);
    }
  }

  // The multipliers of a Farkas proof: the negated dual ray of the solver
  // object.
  lp_object_.farkasRay(hasdualproof, row_ep);

  if (!hasdualproof) {
    highsLogDev(mipsolver.options_mip_->log_options, HighsLogType::kVerbose,
                "no dual ray stored\n");
    return;
  }

  dualproofinds.clear();
  dualproofvals.clear();
  dualproofrhs = kHighsInf;
  const ModelView lp = getModelView();

  assert(hasdualproof);

  HighsCDouble upper = 0.0;
  row_ap.clear();

  for (HighsInt i = 0; i < row_ep.count; ++i) {
    HighsInt iRow = row_ep.index[i];
    const double weight = row_ep.array[iRow];
    if (std::fabs(weight) * getMaxAbsRowVal(iRow) <=
        mipsolver.mipdata_->epsilon)
      continue;
    if (weight > 0) {
      if (lp.row_upper[iRow] == kHighsInf) continue;
      upper += static_cast<HighsCDouble>(weight) * lp.row_upper[iRow];
    } else {
      if (lp.row_lower[iRow] == -kHighsInf) continue;
      upper += static_cast<HighsCDouble>(weight) * lp.row_lower[iRow];
    }

    HighsInt len;
    const HighsInt* inds;
    const double* vals;
    getRow(iRow, len, inds, vals);

    for (HighsInt j = 0; j < len; ++j)
      row_ap.add(inds[j], static_cast<HighsCDouble>(weight) * vals[j]);
  }

  // Fold against the same baseline the row-pin check used above.
  const VariableDomain& globaldomain = proof_baseline;

  for (HighsInt i : row_ap.getNonzeros()) {
    const HighsCDouble exactVal = row_ap.getValue<HighsCDouble>(i);
    double val = static_cast<double>(exactVal);

    if (termIsZero(val, globaldomain.col_lower_[i], globaldomain.col_upper_[i],
                   mipsolver.mipdata_->epsilon))
      continue;

    bool removeValue = std::abs(val) <= mipsolver.mipdata_->feastol;

    if (!removeValue &&
        (globaldomain.col_lower_[i] == globaldomain.col_upper_[i] ||
         mipsolver.isColContinuous(i))) {
      // remove continuous entries and globally fixed entries whenever the
      // local LP's bound is not tighter than the global bound
      if (val > 0)
        removeValue = lp.col_lower[i] - globaldomain.col_lower_[i] <=
                      mipsolver.mipdata_->feastol;
      else
        removeValue = globaldomain.col_upper_[i] - lp.col_upper[i] <=
                      mipsolver.mipdata_->feastol;
    }

    if (removeValue) {
      if (val < 0) {
        if (globaldomain.col_upper_[i] == kHighsInf) {
          hasdualproof = false;
          return;
        }
        upper -= exactVal * globaldomain.col_upper_[i];
      } else {
        if (globaldomain.col_lower_[i] == -kHighsInf) {
          hasdualproof = false;
          return;
        }
        upper -= exactVal * globaldomain.col_lower_[i];
      }

      continue;
    }

    dualproofvals.push_back(val);
    dualproofinds.push_back(i);
  }

  dualproofrhs = double(upper);
  // A ray weight that is not finite (or a product that overflows) leaves a
  // proof that proves nothing: no proof, the prune rests on the status.
  if (!std::isfinite(dualproofrhs) || !lpValuesFinite(dualproofvals)) {
    hasdualproof = false;
    return;
  }
  globaldomain.tightenCoefficients(dualproofinds.data(), dualproofvals.data(),
                                   dualproofinds.size(), dualproofrhs);

  mipsolver.mipdata_->debugSolution.checkCut(
      dualproofinds.data(), dualproofvals.data(), dualproofinds.size(),
      dualproofrhs);

  // Shared state, never while deferred (see computeDualProof).
  if (sharedWritesDeferred()) ++shared_writes_.deferred_proofs;
  if (!sharedWritesDeferred() && !mipsolver.mipdata_->parallelLockActive()) {
    mipsolver.mipdata_->cliquetable.extractCliquesFromCut(
        mipsolver, dualproofinds.data(), dualproofvals.data(),
        dualproofinds.size(), dualproofrhs);
  }
}

void LpRelaxation::storeDualUBProof() {
  assert(lp_object_.lastResult().status == LpStatus::kObjectiveCutoff);

  dualproofinds.clear();
  dualproofvals.clear();

  // Side-thread copies: proofs only against the pristine private baseline
  // and the cutoff the solve actually used (race-free); no context, no
  // proofs.
  if (shared_writes_.side_thread && !shared_writes_.proof_domain) {
    hasdualproof = false;
    dualproofrhs = kHighsInf;
    return;
  }
  if (lpsolver.dualValuesValid()) {
    if (shared_writes_.proof_domain) {
      hasdualproof =
          computeDualProof(*shared_writes_.proof_domain,
                           shared_writes_.proof_cutoff, dualproofinds,
                           dualproofvals, dualproofrhs);
    } else {
      bool use_worker_info =
          worker_ && mipsolver.mipdata_->parallelLockActive();
      hasdualproof =
          computeDualProof(use_worker_info ? worker_->getGlobalDomain()
                                           : mipsolver.mipdata_->getDomain(),
                           use_worker_info ? worker_->upper_limit
                                           : mipsolver.mipdata_->upper_limit,
                           dualproofinds, dualproofvals, dualproofrhs);
    }
  } else {
    hasdualproof = false;
  }

  if (!hasdualproof) dualproofrhs = kHighsInf;
}

bool LpRelaxation::checkDualProof() const {
  if (!hasdualproof) return true;
  if (dualproofrhs == kHighsInf) return false;

  HighsInt len = dualproofinds.size();

  HighsCDouble viol = -dualproofrhs;

  const ModelView lp = getModelView();

  for (HighsInt i = 0; i != len; ++i) {
    HighsInt col = dualproofinds[i];
    if (dualproofvals[i] > 0) {
      if (lp.col_lower[col] == -kHighsInf) return false;
      viol += dualproofvals[i] * lp.col_lower[col];
    } else {
      assert(dualproofvals[i] < 0);
      if (lp.col_upper[col] == kHighsInf) return false;
      viol += dualproofvals[i] * lp.col_upper[col];
    }
  }

  return viol > mipsolver.mipdata_->feastol;
}

bool LpRelaxation::computeDualInfProof(const VariableDomain& globaldomain,
                                            std::vector<HighsInt>& inds,
                                            std::vector<double>& vals,
                                            double& rhs) const {
  if (!hasdualproof) return false;

  assert(std::isfinite(dualproofrhs));

  inds = dualproofinds;
  vals = dualproofvals;
  rhs = dualproofrhs;
  return true;
}

void LpRelaxation::recoverBasis() {
  if (basischeckpoint) {
    setBasis(*basischeckpoint);
    currentbasisstored = true;
  }
}

void LpRelaxation::setObjectiveLimit(double objlim) {
  double offset;
  if (mipsolver.mipdata_->objectiveFunction.isIntegral())
    offset = 0.5 / mipsolver.mipdata_->objectiveFunction.integralScale();
  else
    offset = std::max(1000.0 * mipsolver.mipdata_->feastol,
                      std::abs(objlim) * kHighsTiny);

  // Sticky: every solve carries it as its cutoff (makeRequest; the LP's
  // solver object writes it to objective_bound for that solve).
  solve_settings_.objective_cutoff = objlim + offset;
}

LpRelaxation::~LpRelaxation() = default;

void LpRelaxation::setWorkTally(beers::bnb::LpWorkTally* tally) {
  work_tally_ = tally;
  lp_object_.setWorkAccount(tally ? &tally->lp : nullptr);
  if (face_.lp) face_.lp->setWorkAccount(tally ? &tally->face : nullptr);
}



LpRelaxation::Status LpRelaxation::run(bool resolve_on_error) {
  // Every solve below carries makeRequest()'s per-solve fields: the time the
  // MIP has left (the solver object adds its run clock to it), the
  // objective cutoff and the work deadline.
  const bool valid_basis = lpsolver.basisValid();
  // Diagnostic (BEERS_LP_DUMP): the first solve of the main MIP's root LP
  // is the request class "root".
  LpRequestDumpScope dump_scope(
      !this->solved_first_lp && !mipsolver.submip && !shared_writes_.side_thread &&
              !mipsolver.mipdata_->lps.empty() &&
              this == &mipsolver.mipdata_->lps[0]
          ? LpRequestClass::kRoot
          : LpRequestClass::kNone);

  if (!shared_writes_.side_thread && mipsolver.profiling_->mip_ && !mipsolver.submip &&
      !this->solved_first_lp) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - start first LP solve (with%s basis)\n",
                 mipsolver.timer_.read(), valid_basis ? "" : "out");
  }
  // Determine the solver
  //
  // Currently use simplex by default, unless IPM is requested
  // explicitly and there is no basis. Later pass mip_lp_solver and
  // take action on failure in SolveLp.  Every solve names its method, so
  // the configured default never decides (setDefaultMethod).
  const bool use_ipm =
      !valid_basis && useIpm(mipsolver.options_mip_->mip_lp_solver);
  bool use_simplex = !use_ipm;
  // The call status of the solve whose outcome run() maps.
  LpReturn callstatus = LpReturn::kOk;
  if (use_ipm) {
    assert(!valid_basis);
    sharedProfilingSolveCall("LP1");
    // The barrier solver (IPX) was chosen at set-up.
    callstatus =
        solveLpWith(LpMethod::kBarrier, kLpHintNone, /*trace=*/true)
            .call_status;
    if (callstatus == LpReturn::kError) {
      highsLogDev(
          mipsolver.options_mip_->log_options, HighsLogType::kInfo,
          "LpRelaxation::run IPM has failed : status = %s Try "
          "simplex\n",
          lpStatusToString(currentLpStatus()));
      use_simplex = true;
      // The simplex fallback (possibly a race) solves this root, not the IPM.
      if (!this->solved_first_lp) root_lp_.method = "dual simplex";
    } else if (!this->solved_first_lp) {
      // The Relaxation row's count for an IPM root: its own iterations (the
      // simplex count below stays -1 on this path).
      LpSolveResult state;
      lp_object_.solveState(state);
      root_lp_.method_iters = (HighsInt)state.ipm_iterations;
    }
  }
  // Solve a COLD main-MIP LP that has NO OBJECTIVE with the PRIMAL simplex.
  //
  // WHY.  Presolve absorbs every nonzero cost into the objective offset on some
  // KKT models (neos-873061: the HiGHS simplex reports "Initially have 0
  // nonzero costs ( 0%) but perturb as if max cost was 1", and the whole bound
  // 258644.419889 IS the offset).  With c == 0 the LP is a pure FEASIBILITY
  // problem and every primal-feasible basis is optimal.
  //
  //   * Primal simplex spends its work in phase 1, whose merit function -- the
  //     sum of primal infeasibilities -- is real and decreases monotonically.
  //     Phase 2 then finds all reduced costs zero and stops at once.
  //   * Dual simplex maintains dual feasibility and drives toward primal
  //     feasibility using THE DUAL OBJECTIVE as its merit function.  With
  //     c == 0 every basis is trivially dual feasible, the dual objective is
  //     identically CONSTANT, and the dual ratio test -- reduced cost over
  //     pivot element -- ties at 0 for every candidate.  The algorithm has no
  //     descent measure left, so only the dual simplex's artificial cost
  //     perturbation breaks the ties: it invents a random objective and
  //     chases it.  On
  //     neos-873061 that is 49k degenerate pivots creeping -6.4e-3 -> -5.3e-3
  //     before "Perturbation cleanup" resets it to exactly 0.
  //
  // Dual simplex's advantage is warm-starting a basis that stays dual feasible
  // after a bound change, which is why node re-solves keep it.  At a COLD root
  // with c == 0 that advantage is vacuous.  Hence the two guards: !valid_basis
  // (cold only) and the c == 0 scan.
  //
  // Measured: neos-873061_50_50 132156 -> 8488 iters, root LP 33.24 -> 1.94s;
  // over the 9 of 434 curated instances with c == 0, geomean 0.774 (shift 1),
  // 91.93 -> 31.73s total, 0 objective mismatches, 9/9 solved both arms.
  //
  // REFUTED, do not retry: applying primal to EVERY cold LP (131 instances,
  // geomean 1.124, 90 -> 86 solved, 4 new timeouts), and any STATIC STRUCTURAL
  // gate -- ex9_0_100, the worst regression there, has the same root-LP
  // fingerprint (all |a_ij| = 1, unit costs) as cvs16r128-89_0_100, a win.
  // c == 0 is the only signal causally tied to the pathology.
  // The simplex variant of this solve: the configured one, or primal for a
  // cold zero-cost root (per solve; the configured variant is untouched).
  LpMethod simplex_method = solve_settings_.simplex_method;
  if (use_simplex && !valid_basis && !mipsolver.submip &&
      !shared_writes_.side_thread) {
    const ModelView l = getModelView();
    bool fire = true;
    for (HighsInt c = 0; c < l.num_col; c++)
      if (l.col_cost[c] != 0.0) {
        fire = false;
        break;
      }
    if (fire && solve_settings_.simplex_method != LpMethod::kPrimalSimplex) {
      simplex_method = LpMethod::kPrimalSimplex;
      if (!this->solved_first_lp) root_lp_.method = "primal simplex";
    }
  }
  if (use_simplex) {
    // Side-thread copies (parallel root-probe workers) must not mutate the
    // shared profiling object (setSubMip flips shared state).
    if (!shared_writes_.side_thread) {
      probeSideThreadNote("shared profiler (run)");
      const bool profiling_submip = mipsolver.profiling_->isSubMip();
      mipsolver.profiling_->setSubMip(mipsolver.submip);
      if (mipsolver.profiling_->running(kSubSolverSubMip))
        printf(
            "LpRelaxation::run Sub-MIP sub-solver clock running on "
            "thread "
            "%2d and this is %sMIP\n",
            int(mipsolver.profiling_->myThread()),
            mipsolver.submip ? "sub-" : "");
      mipsolver.profiling_->setSubMip(profiling_submip);
      sharedProfilingSolveCall("LP2");
    }
    const bool _slvprof = mipsolver.mipdata_->counters_.nodeProfile();
    const double _ts = (_slvprof && purpose_.node_resolve) ? mipsolver.timer_.read() : 0.0;
    if (rootRaceEligible(valid_basis, use_simplex))
      callstatus =
          runRootRace(makeRequest(simplex_method), valid_basis).call_status;
    else
      callstatus = solveLpWith(simplex_method,
                               valid_basis ? kLpHintNone : kLpHintColdStart,
                               /*trace=*/true)
                       .call_status;
    // Before any status warning below can print into a live Root row.
    if (root_lp_.done_hook) {
      root_lp_.done_hook();
      root_lp_.done_hook = nullptr;
    }
    if (_slvprof && purpose_.node_resolve)
      mipsolver.mipdata_->counters_.node_lp_solve_time_ += mipsolver.timer_.read() - _ts;
  }
  if (!shared_writes_.side_thread && mipsolver.profiling_->mip_ && !mipsolver.submip &&
      !this->solved_first_lp) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - finish first LP solve\n",
                 mipsolver.timer_.read());
  }
  this->solved_first_lp = true;
  // The outcome as the LP reports it (raw counts and maxima, also after a
  // failed call).
  LpSolveResult info;
  // The solve's result is the state the object reports after it, except
  // after a failed call (the state then reports the object's own status)
  if (callstatus != LpReturn::kError)
    info = lp_object_.lastResult();
  else
    lp_object_.solveState(info);
  HighsInt itercount = -1;
  if (use_simplex) {
    itercount = std::max(HighsInt{0}, (HighsInt)info.simplex_iterations) +
                root_lp_.work_credit_iters;
    root_lp_.work_credit_iters = 0;
    numlpiters += itercount;

  }

  // An LP without columns (the solver object: kModelEmpty after any solve)
  // took the unexpected-status branch, whatever its rows say; keep that.
  // The status kObjectiveTarget (merged into kUnknown) needs objective_target,
  // which no relaxation sets.
  const bool model_empty = lpsolver.getNumCol() == 0;

  // An answer with a non-finite value in a vector its consumers read is
  // one the LP could not give reliably: refused, it takes the error path
  // of a failed solve.  Every vector is scanned for the statuses that hand
  // the point and the duals to readers: optimal and unknown (every
  // consumer), the objective cutoff (the duals build the bound proof,
  // computeDualProof) and unbounded (the primal point goes to
  // trySolution).  Every other outcome, a failed call included, gets the
  // primal scan alone: its column values and row activities stay readable
  // after Status::kError (the root's first LP point and root LP point feed
  // the root heuristics, a dive reads the point of a node it did not
  // prune), while the duals are read only after an answer of the first
  // kind, so their deferred export stays deferred.  An infeasible answer is
  // pruned on its status and its Farkas ray (storeDualInfProof refuses a
  // non-finite proof itself) and is not scanned.
  bool scan_primal = true;
  bool scan_duals = false;
  if (callstatus != LpReturn::kError) {
    switch (info.status) {
      case LpStatus::kOptimal:
      case LpStatus::kUnknown:
      case LpStatus::kObjectiveCutoff:
      case LpStatus::kUnbounded:
        scan_duals = true;
        break;
      case LpStatus::kInfeasible:
        scan_primal = false;
        break;
      default:
        break;
    }
  }
  if (scan_primal && refuseNonFiniteAnswer(scan_duals))
    callstatus = LpReturn::kError;

  if (callstatus == LpReturn::kError) {
    lpsolver.clearSolver();

    if (resolve_on_error && solve_settings_.recovery_resolve) {
      // still an error: now try to solve with presolve from scratch
      setSimplexMethod(LpMethod::kDualSimplex);
      setPresolve(true);
      auto retval = run(false);
      setPresolve(false);

      return retval;
    }

    recoverBasis();

    return Status::kError;
  }

  switch (model_empty ? LpStatus::kError : info.status) {
    case LpStatus::kObjectiveCutoff:
      ++numSolved;
      if (itercount >= 0)
        avgSolveIters +=
            (itercount - avgSolveIters) / static_cast<double>(numSolved);

      // Side-thread proof handling lives inside storeDualUBProof: with a
      // proof context it builds against the thread-private baseline,
      // without one it declines (never the LIVE global domain -- that read
      // was a TSAN-confirmed race).
      storeDualUBProof();
      return Status::kInfeasible;
    case LpStatus::kInfeasible: {
      ++numSolved;
      if (itercount >= 0)
        avgSolveIters +=
            (itercount - avgSolveIters) / static_cast<double>(numSolved);

      // See kObjectiveBound: side-thread proof handling inside the store.
      storeDualInfProof();
      if (true || checkDualProof()) return Status::kInfeasible;
      // /printf("infeasibility proof not valid\n");
      hasdualproof = false;
      return Status::kError;
    }
    case LpStatus::kUnbounded:
      // If unboundedness is detected in the presolved LP, then
      // postsolve cannot be run, so there is no basis. Returning
      // Status::kError as a result yielded #1962, where the root node
      // is unbounded.
      if (!info.basis_valid)
        highsLogUser(mipsolver.options_mip_->log_options,
                     HighsLogType::kWarning,
                     "LpRelaxation::run LP is unbounded with no basis, "
                     "but not returning Status::kError\n");
      if (info.primal_status == LpSolutionStatus::kFeasible &&
          shared_writes_.deferred_solutions) {
        shared_writes_.deferred_solutions->push_back({colValues(), 0.0,
                                        kSolutionSourceUnbounded, false});
      } else if (info.primal_status == LpSolutionStatus::kFeasible &&
                 !shared_writes_.side_thread) {
        if (!mipsolver.mipdata_->parallelLockActive() || !worker_) {
          mipsolver.mipdata_->trySolution(colValues(),
                                          kSolutionSourceUnbounded);
        } else {
          worker_->trySolution(colValues(), kSolutionSourceUnbounded);
        }
      }

      return Status::kUnbounded;
    case LpStatus::kUnknown:
      if (!info.basis_valid) return Status::kError;
      // fall through
    case LpStatus::kOptimal:
      assert(info.max_primal_infeasibility >= 0);
      assert(info.max_dual_infeasibility >= 0);
      ++numSolved;
      recordCouplingStats();
      if (itercount >= 0)
        avgSolveIters +=
            (itercount - avgSolveIters) / static_cast<double>(numSolved);
      if (info.max_primal_infeasibility <= mipsolver.mipdata_->feastol &&
          info.max_dual_infeasibility <= mipsolver.mipdata_->feastol)
        return Status::kOptimal;

      if (info.max_primal_infeasibility <= mipsolver.mipdata_->feastol)
        return Status::kUnscaledPrimalFeasible;

      if (info.max_dual_infeasibility <= mipsolver.mipdata_->feastol)
        return Status::kUnscaledDualFeasible;

      if (info.status == LpStatus::kOptimal)
        return Status::kUnscaledInfeasible;

      return Status::kError;
    case LpStatus::kIterationLimit: {
      // A budgeted MIP (submip_lp_iteration_limit) stops at its limit: the
      // simplex solve was capped at the iterations it had left, so the
      // limit is the budget, not a solve to recover.
      const bool budgeted = mipsolver.submip_lp_iteration_limit !=
                            std::numeric_limits<int64_t>::max();
      if (!mipsolver.submip && !budgeted && resolve_on_error &&
          solve_settings_.recovery_resolve) {
        // Recover from the iteration limit with an interior point solve
        // of the same LP on a second instance of the same kind, then
        // re-solve from its basis.
        std::unique_ptr<BeersObjectLp> ipm(new BeersObjectLp());
        ipm->selectSimplexSolver(*mipsolver.options_mip_);
        if (work_tally_) ipm->setWorkAccount(&work_tally_->lp);
        // check if only root presolve is allowed
        const bool use_presolve =
            !mipsolver.options_mip_->mip_root_presolve_only;
        // Set-up on the solver object itself, outside the neutral request:
        // profiling target, the MIP's solve entry, and the barrier solver.
        probeSideThreadNote("shared profiler (recovery IPM)");
        ipm->highs().setProfiling(mipsolver.profiling_);
        ipm->setRunEntry(false);
        ipm->setBarrierSolver(kIpxString);
        LpSettings ipm_settings;
        // Silent, explicitly.
        ipm_settings.output = LpToggle::kOff;
        // Without root-only presolve the solver object's own choice
        // ("choose", its default).
        if (!use_presolve) ipm_settings.presolve = LpToggle::kOff;
        ipm_settings.method = LpMethod::kBarrier;
        // todo @ Julian : If you remove this you can see the looping on
        // istanbul-no-cutoff
        ipm_settings.iteration_limit = info.simplex_iterations;
        ipm->configure(ipm_settings);
        {
          LpModel model;
          BeersObjectLp::fromHighsLp(lpsolver.getLp(), model);
          ipm->loadModel(std::move(model));
        }
        LpSolveRequest ipm_request;
        ipm_request.ipm_iteration_limit = 200;
        // With the node-LP engine the re-solve below (run(false)) is the
        // engine's, so it finishes the solve from the crossover basis: the
        // interior point instance runs no simplex clean-up of its own.
        if (::beers::util::beers_lp_selected(*mipsolver.options_mip_))
          ipm_request.crossover_cleanup = LpToggle::kOff;
        // Each recovery solve gets the time the MIP has left, as every other
        // solve of the relaxation (makeRequest); false when none is left.
        // Without it, an iteration limit hit late in the run started an
        // unlimited IPX + crossover: supportcase6 (m 65.8k) ran 44-79 s per
        // recovery and finished at 372 s against -t 300.
        auto setRecoveryTimeLimit = [&]() {
          ipm_request.time_limit = makeRequest(LpMethod::kBarrier).time_limit;
          return ipm_request.time_limit > 0;
        };
        if (!setRecoveryTimeLimit()) return Status::kError;
        LpSolveResult ipm_result;
        sharedProfilingSolveCall("LP3");
        ipm->solve(ipm_request, ipm_result);
        // Stopped by the time limit: no recovery (the re-solve would start
        // from whatever basis IPX left, with no time to run).
        if (ipm_result.status == LpStatus::kTimeLimit) return Status::kError;
        LpBasis ipm_basis;
        ipm->getBasis(ipm_basis);
        // (without its clean-up, an interior point solve that ended without
        // a basis leaves the relaxation's own basis to start from)
        if (ipm_basis.valid || ipm_request.crossover_cleanup != LpToggle::kOff)
          setBasis(ipm_basis);
        return run(false);
      }

      // printf("error: lpsolver reached iteration limit\n");
      return Status::kError;
    }
    case LpStatus::kTimeLimit:
      return Status::kError;
    case LpStatus::kWorkLimit:
    case LpStatus::kInterrupted:
      // a heuristic's work deadline (complementarityLns) stopped the solve
      // on purpose: an error for the search, but not an unexpected status
      return Status::kError;
    default:
      // printf("error: lpsolver stopped with unexpected status %"
      // HIGHSINT_FORMAT "\n",
      //        (HighsInt)model_status);
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kWarning,
                   "LP solved to unexpected status: %s\n",
                   model_empty ? "Empty" : lpStatusToString(info.status));
      return Status::kError;
  }
}

bool LpRelaxation::answerFinite(bool duals) const {
  if (lpsolver.primalValuesValid() &&
      !(lpValuesFinite(colValues()) && lpValuesFinite(rowValues())))
    return false;
  if (duals && lpsolver.dualValuesValid() &&
      !(lpValuesFinite(colDuals()) && lpValuesFinite(rowDuals())))
    return false;
  return true;
}

// The scan runs when a solve's answer is taken in, not when a vector is
// read: after the solve the relaxation writes values of its own into the
// vectors, among them +-infinity for a column dual of a basic degenerate
// column that no row limits (computeBasicDegenerateDuals without a dual
// proof; findLurkingBounds reads redCost == kHighsInf as no bound).
bool LpRelaxation::refuseNonFiniteAnswer(bool duals) {
  if (answerFinite(duals)) return false;
  lpRouteTallyNonFiniteAnswer();
  // (cleared first: the clear hands the answer the simplex solver still
  // holds over to the vectors)
  lpsolver.clearSolver();
  for (const BeersSimplexVector which :
       {BeersSimplexVector::kColValue, BeersSimplexVector::kColDual,
        BeersSimplexVector::kRowValue, BeersSimplexVector::kRowDual}) {
    std::vector<double>& values = lpsolver.mutableSolutionVector(which);
    std::fill(values.begin(), values.end(), 0.0);
  }
  return true;
}

LpRelaxation::Status LpRelaxation::resolveLp(VariableDomain* domain) {
  fractionalints.clear();

  const bool _lpsubprof = mipsolver.mipdata_->counters_.nodeProfile();
  bool solveagain;
  do {
    solveagain = false;
    if (domain) {
      const double _tf = _lpsubprof ? mipsolver.timer_.read() : 0.0;
      flushDomain(*domain);
      if (_lpsubprof)
        mipsolver.mipdata_->counters_.node_lp_flush_time_ += mipsolver.timer_.read() - _tf;
    }
    // Mark this as a genuine node re-solve for the duration of run() (only
    // the BEERS_NODE_PROFILE timers read it).  Scoped so a throw out of
    // run() cannot leave the flag set and poison the next resolveLp() call.
    {
      PurposeScope node_resolve_scope(this,
                                      &beers::bnb::LpSolvePurpose::node_resolve);
      status = run();
    }

    switch (status) {
      case Status::kUnscaledInfeasible:
      case Status::kUnscaledDualFeasible:
      case Status::kUnscaledPrimalFeasible:
      case Status::kOptimal: {
        // Built at the first fractional column (a continuous model
        // never needs it); the same capacity, so the same iteration order.
        std::unique_ptr<HighsHashTable<HighsInt, std::pair<double, int>>>
            fracints_table;
        auto fracints = [&]() -> HighsHashTable<HighsInt, std::pair<double, int>>& {
          if (!fracints_table)
            fracints_table.reset(
                new HighsHashTable<HighsInt, std::pair<double, int>>(
                    maxNumFractional));
          return *fracints_table;
        };
        // The scan below reads the primal values only.  The duals
        // are exported when a consumer reads them (getSolution() here
        // exported all four vectors at every node; the column duals cost
        // a reduced cost per fixed column).
        lpsolver.deferSimplexDualExport();
        const std::vector<double>& sol_col_value = colValues();
        const std::vector<double>& sol_row_value = rowValues();
        ModelView lp = getModelView();
        const MatrixView matrix = getMatrixView();

        bool roundable = true;
        // A side-thread LP scans only with a solution sink and a proof
        // context: then the pass has frozen the clique table (no worker
        // extracts cliques while it runs), the pristine baseline stands in
        // for the live global domain, and roundable points go to the sink.
        // Without them it skips the scan entirely, as always (the worker's
        // own probe LP: the probe consumes only objective/status, and an
        // empty fractionalints keeps the incumbent branch below dead).
        const bool side_scan = shared_writes_.side_thread && shared_writes_.deferred_solutions &&
                               shared_writes_.proof_domain;
        const VariableDomain& globaldom =
            side_scan ? *shared_writes_.proof_domain
            : (worker_ && mipsolver.mipdata_->parallelLockActive())
                ? worker_->getGlobalDomain()
                : mipsolver.mipdata_->getDomain();

        static const std::vector<HighsInt> kNoScanCols;
        const std::vector<HighsInt>& scan_cols =
            (shared_writes_.side_thread && !side_scan)
                ? kNoScanCols
                : mipsolver.mipdata_->integral_cols;
        const bool lp_has_cuts = lp.num_row > mipsolver.numRow();
        for (HighsInt i : scan_cols) {
          // for the fractionality we assume that LP bounds are not violated
          // bounds that are violated by the unscaled LP are indicated by the
          // return status already
          double val = std::max(std::min(sol_col_value[i], lp.col_upper[i]),
                                lp.col_lower[i]);

          if (fractionality(val) > mipsolver.mipdata_->feastol) {
            HighsInt col = i;
            roundable = roundable && (mipsolver.mipdata_->uplocks[col] == 0 ||
                                      mipsolver.mipdata_->downlocks[col] == 0);

            const HighsCliqueTable::Substitution* subst =
                mipsolver.mipdata_->cliquetable.getSubstitution(col);
            while (subst != nullptr) {
              if (lp.col_lower[subst->replace.col] ==
                  lp.col_upper[subst->replace.col]) {
                if (domain) {
                  // CliqueVar::weight over the LP's lower bounds
                  const double lb = lp.col_lower[subst->replace.col];
                  domain->fixCol(col, subst->replace.val ? lb : 1.0 - lb);
                  if (domain->infeasible()) {
                    objective = kHighsInf;
                    status = Status::kInfeasible;
                    return status;
                  }
                } else
                  break;
              }

              // Spot cases where a global domain change during the search has
              // led to a clique and the local domain has branched into a state
              // where the clique subst. would be invalid for the local domain.
              // TODO: Turn into assert when search becomes parallel
              if (domain) {
                double replace_val = subst->replace.val == 0 ? 1.0 - val : val;
                double replace_lb = domain->col_lower_[subst->replace.col];
                double replace_ub = domain->col_upper_[subst->replace.col];
                double feastol = mipsolver.mipdata_->feastol;
                if ((replace_val < replace_lb - feastol) ||
                    (replace_val > replace_ub + feastol)) {
                  break;
                }
              }

              col = subst->replace.col;
              if (subst->replace.val == 0) val = 1.0 - val;

              subst = mipsolver.mipdata_->cliquetable.getSubstitution(col);
            }

            if (adjustSymBranchingCol)
              col = mipsolver.mipdata_->symmetries.getBranchingColumn(
                  lp.col_lower, lp.col_upper, col);

            auto& pair = fracints()[col];
            pair.first += val;
            pair.second += 1;
          } else {
            // Resets the age of tight cut rows only: nothing to do on an
            // LP without cuts.  The three skip tests below have no side
            // effect, so the cheap ones go first (the basis status
            // is a call into the LP per integral column per node).
            if (!lp_has_cuts) continue;

            const double glb = globaldom.col_lower_[i];
            const double gub = globaldom.col_upper_[i];

            if (std::min(gub - sol_col_value[i], sol_col_value[i] - glb) <=
                mipsolver.mipdata_->feastol)
              continue;

            if (colBasisStatus(i) == LpBasisStatus::kBasic)
              continue;

            const HighsInt colStart = matrix.start[i];
            const HighsInt colEnd = matrix.start[i + 1];
            const HighsInt numModelEntries =
                mipsolver.model_->a_matrix_.start_[i + 1] -
                mipsolver.model_->a_matrix_.start_[i];

            // skip further checks if the column has no entry in any cut
            if (colEnd - colStart == numModelEntries) continue;

            // Only the cut rows' entries; where in the column they sit is
            // the LP's business.
            for (HighsInt j = colStart; j < colEnd; ++j) {
              HighsInt row = matrix.index[j];
              if (row < mipsolver.numRow()) continue;

              // age is already zero, so irrelevant whether we reset it
              if (lprows[row].age == 0) continue;

              // check that row has no slack in the current solution
              if (sol_row_value[row] <
                  lp.row_upper[row] - mipsolver.mipdata_->feastol)
                continue;

              lprows[row].age = 0;
            }
          }
        }

        maxNumFractional = std::max(
            fracints_table ? (HighsInt)fracints_table->size() : HighsInt{0},
            maxNumFractional);

        if (domain && !domain->getChangedCols().empty()) {
          // printf("resolving due to fixings of substituted columns\n");
          solveagain = true;
          continue;
        }

        if (fracints_table)
          for (const auto& it : *fracints_table) {
            fractionalints.emplace_back(
                it.key(), it.value().first / (double)it.value().second);
          }

        // The objective of this solve, taken before the rounding below: an
        // improving rounded point goes to addIncumbent, which can start work
        // that re-solves this LP, so nothing reads the LP solution after
        // that call.  (The repair further down reads it only when no column
        // is fractional, that is, when the rounding did not run.)
        const HighsCDouble objsum = lpObjectiveSum(sol_col_value);

        if (roundable && !fractionalints.empty() &&
            (!shared_writes_.side_thread || shared_writes_.deferred_solutions)) {
          std::vector<double> roundsol = sol_col_value;

          for (const std::pair<HighsInt, double>& fracint : fractionalints) {
            // get column index
            HighsInt col = fracint.first;
            // round based on locks and sign of objective coefficient
            if (mipsolver.mipdata_->uplocks[col] == 0 &&
                (mipsolver.colCost(col) < 0 ||
                 mipsolver.mipdata_->downlocks[col] != 0)) {
              // round up
              roundsol[col] = std::min(
                  std::ceil(fracint.second - mipsolver.mipdata_->feastol),
                  lp.col_upper[col] == kHighsInf
                      ? kHighsInf
                      : std::floor(lp.col_upper[col] +
                                   mipsolver.mipdata_->feastol));
            } else {
              // round down
              roundsol[col] = std::max(
                  std::floor(fracint.second + mipsolver.mipdata_->feastol),
                  lp.col_lower[col] == -kHighsInf
                      ? -kHighsInf
                      : std::ceil(lp.col_lower[col] -
                                  mipsolver.mipdata_->feastol));
            }
          }

          const auto& cliquesubst =
              mipsolver.mipdata_->cliquetable.getSubstitutions();
          for (HighsInt k = cliquesubst.size() - 1; k >= 0; --k) {
            if (cliquesubst[k].replace.val == 0)
              roundsol[cliquesubst[k].substcol] =
                  1 - roundsol[cliquesubst[k].replace.col];
            else
              roundsol[cliquesubst[k].substcol] =
                  roundsol[cliquesubst[k].replace.col];
          }

          HighsCDouble roundobj = 0;
          for (HighsInt i = 0; i != mipsolver.numCol(); ++i)
            roundobj +=
                static_cast<HighsCDouble>(roundsol[i]) * mipsolver.colCost(i);

          if (shared_writes_.deferred_solutions) {
            shared_writes_.deferred_solutions->push_back({roundsol, static_cast<double>(roundobj),
                                            kSolutionSourceSolveLp, true});
          } else if (!mipsolver.mipdata_->parallelLockActive() || !worker_) {
            mipsolver.mipdata_->addIncumbent(
                roundsol, static_cast<double>(roundobj), kSolutionSourceSolveLp);
          } else {
            worker_->addIncumbent(roundsol, static_cast<double>(roundobj),
                                  kSolutionSourceSolveLp);
          }
        }

        // Repair: the unscaled point misses primal feasibility, but nothing is
        // left to branch on, so try clamping it back inside the bounds and
        // claiming the stronger status.
        //
        // `fractionalints.empty()` is the "nothing left to branch on" test for
        // the INTEGER mechanism only, and it is vacuous in a model whose lower
        // level is continuous -- zero integer columns means it holds at every
        // node.  The complementarity disjunction needs its own test, and it
        // has to be applied to the REPAIRED point, since clamping moves it.
        if (fractionalints.empty() && !unscaledPrimalFeasible(status)) {
          lp = getModelView();  // re-read after the incumbent call above
          std::vector<double> fixSol = sol_col_value;
          for (HighsInt i = 0; i < mipsolver.numCol(); ++i) {
            if (fixSol[i] < lp.col_lower[i])
              fixSol[i] = lp.col_lower[i];
            else if (fixSol[i] > lp.col_upper[i])
              fixSol[i] = lp.col_upper[i];
            else if (mipsolver.isColIntegral(i))
              fixSol[i] = std::round(fixSol[i]);
          }

          // checkSolution validates column bounds, integrality and rows --
          // never complementarity.  Without the second test a clamped,
          // NON-complementary point can be substituted for the LP solution and
          // have the status promoted to kOptimal, which then opens the
          // incumbent path in evaluateNode and, worse, satisfies the
          // all-columns-fixed prune in branch() (`getStatus() == kOptimal` ->
          // opensubtrees = 0), discarding a subtree on the strength of a point
          // that is not bilevel-feasible.  Note this gates the PROMOTION, not
          // the block: testing the raw LP point when ARMING instead would
          // disable the repair everywhere, since a node whose disjunction is
          // still open is the normal case -- that is what branching is for.
          if (mipsolver.mipdata_->checkSolution(fixSol) &&
              mipsolver.mipdata_->complementarityFeasible(fixSol)) {
            mutableColValues() = std::move(fixSol);
            if (unscaledDualFeasible(status))
              status = Status::kOptimal;
            else
              status = Status::kUnscaledPrimalFeasible;
          }
        }

        objective = double(objsum);
        break;
      }
      case Status::kInfeasible:
        objective = kHighsInf;
        break;
      default:
        break;
    }
  } while (solveagain);

  return status;
}

void LpRelaxation::setSingleThreadedProfiling(HighsProfiling* profiling) {
  lpsolver.initializeSingleThreadedProfiling(profiling);
}

void LpRelaxation::sharedProfilingSolveCall(const char* model) {
  if (shared_writes_.side_thread) return;
  probeSideThreadNote("shared profiler (solveCall)");
  mipsolver.profiling_->solveCall(model, mipsolver.submip);
}

LpRelaxation::ModelView LpRelaxation::getModelView() const {
  const HighsLp& lp = lpsolver.getLp();
  return ModelView{lp.num_col_,          lp.num_row_,
                   lp.col_cost_.data(),  lp.col_lower_.data(),
                   lp.col_upper_.data(), lp.row_lower_.data(),
                   lp.row_upper_.data()};
}

LpRelaxation::MatrixView LpRelaxation::getMatrixView() const {
  // The object keeps its incumbent matrix column-wise (passModel and the
  // edits preserve the format).
  const HighsSparseMatrix& a = lpsolver.getLp().a_matrix_;
  if (a.isColwise())
    return MatrixView{a.start_.data(), a.index_.data(), a.value_.data()};
  // Should it not be, serve a column-wise copy rather than fail.
  scratch_.matrix = a;
  scratch_.matrix.ensureColwise();
  return MatrixView{scratch_.matrix.start_.data(),
                    scratch_.matrix.index_.data(),
                    scratch_.matrix.value_.data()};
}

void LpRelaxation::exportLp(HighsLp& lp) const {
  LpModel model;
  BeersObjectLp::fromHighsLp(lpsolver.getLp(), model);
  lp_iface_conversions::highsLpOf(std::move(model), lp);
  // What loadModel passed besides the structure: the source model's names
  // (cut rows got blank names from addRows), its model and objective names,
  // and the bilevel_ annotations after loadModel's clear().
  const HighsLp& source = *mipsolver.model_;
  lp.model_name_ = source.model_name_;
  lp.objective_name_ = source.objective_name_;
  if (!source.col_names_.empty()) lp.col_names_ = source.col_names_;
  if (!source.row_names_.empty()) {
    const HighsInt num_model_row = mipsolver.numRow();
    lp.row_names_.assign(source.row_names_.begin(),
                         source.row_names_.begin() + num_model_row);
    lp.row_names_.resize(lp.num_row_);
  }
  lp.bilevel_ = source.bilevel_;
  lp.bilevel_.clear();
  lp.origin_name_ = "Original";
}

LpReturn LpRelaxation::setBasis(const HighsBasis& basis) {
  LpBasis lp_basis;
  toLpBasis(basis, lp_basis);
  return setBasis(lp_basis);
}

void LpRelaxation::toLpBasis(const HighsBasis& from, LpBasis& to) {
  lp_iface_conversions::basisFromObject(from, to);
}

bool LpRelaxation::basisConsistent(const LpBasis& basis) const {
  const HighsInt num_col = lpsolver.getNumCol();
  const HighsInt num_row = lpsolver.getNumRow();
  if ((HighsInt)basis.col_status.size() != num_col ||
      (HighsInt)basis.row_status.size() != num_row)
    return false;
  HighsInt num_basic = 0;
  for (HighsInt col = 0; col < num_col; col++)
    if (basis.col_status[col] == LpBasisStatus::kBasic) num_basic++;
  for (HighsInt row = 0; row < num_row; row++)
    if (basis.row_status[row] == LpBasisStatus::kBasic) num_basic++;
  return num_basic == num_row;
}

void LpRelaxation::applySettings() { lp_object_.configure(solve_settings_.lp); }

void LpRelaxation::setOutput(bool on) {
  solve_settings_.lp.output = on ? LpToggle::kOn : LpToggle::kOff;
  applySettings();
}

void LpRelaxation::setPrimalFeasibilityTolerance(double tol) {
  solve_settings_.lp.primal_feasibility_tolerance = tol;
  applySettings();
}

void LpRelaxation::setSimplexMethod(LpMethod method) {
  assert(method == LpMethod::kDualSimplex ||
         method == LpMethod::kPrimalSimplex);
  solve_settings_.simplex_method = method;
  solve_settings_.lp.method = method;
  applySettings();
}

void LpRelaxation::setDefaultMethod(LpMethod method) {
  solve_settings_.lp.method = method;
  applySettings();
}

// Path and performance only: primal simplex bound perturbation changes the
// iterates, not what an optimal answer means.
void LpRelaxation::disablePrimalBoundPerturbation() {
  lp_object_.setOption("primal_simplex_bound_perturbation_multiplier", 0.0);
}

void LpRelaxation::setSerialNodeLps() {
  solve_settings_.lp.parallel = LpToggle::kOff;
  applySettings();
}

// The probe route: the complementarity probe's warm re-solves on the
// engine (off with bilevel_simplex_solver=highs).  Restore policy: every probe side
// starts from the engine checkpoint of the pass base, which is re-solved
// and re-taken before the next probe once sides were decided (rebase).
bool LpRelaxation::beersLpProbeEnabled() const {
  // Only an LP that routes probe solves carries the route: on any
  // other one (bilevel_simplex_solver=highs) the route's
  // mechanics -- the pre-sniff copy's extra warm solve, the probe hints --
  // must not change the native probe pass.  The probe's other LP copies
  // -- the pre-sniff copy (after its native warm solve) and the parallel
  // pass's side workers (each on its own thread, own LP, own engine)
  // -- route their probe solves like compl_probe_.lp; the Beers LP engines
  // share no mutable state.
  return lpsolver.simplexTakesHints(kLpHintComplProbe);
}

// Rebase mode only: on LPs with at least kProbeChainCappedRows rows, a
// forced side after an engine side that hit its iteration cap starts from
// that capped end state (as the HiGHS simplex's warm chain does) instead of the base
// checkpoint, when the base point violates one of the side's new bounds on
// a row or on a column nonbasic at the base.  From the base, such a side
// shifts the basic values by a dense B^-1 a_j and its pivots leave on rows
// through the dense part of B^-1 (dense rho, PRICE over the whole matrix);
// each capped side restored there pays that again, while from the capped
// state the leaving rows are sparse logicals (as on the HiGHS simplex's chained
// sides).  The base stays the start of the no-op sides: a base point that
// satisfies the new bounds is optimal at once, and a basic forced column
// leaves in about one pivot.  Pure chaining loses where the sides converge
// from the base.
constexpr int kProbeChainCappedRows = 10000;

bool LpRelaxation::beersLpProbeCheckpoint() {
  probe_chain_.checkpoint = false;
  if (!purpose_.probe || !beersLpProbeEnabled()) return false;
  // A checkpoint held by the solver that answers the probe's hinted
  // re-solves (Highs::putRetainedIterate); a simplex solver without such a
  // route saves nothing and the probe chains warm as natively.
  const bool pair_model = mipsolver.mipdata_->integral_cols.empty() &&
                          mipsolver.model_->bilevel_.hasComplementarityPairs();
  probe_chain_.checkpoint =
      lpsolver.putRetainedIterate(
          kLpHintComplProbe | (pair_model ? kLpHintBilevelPairTree : 0)) ==
      HighsStatus::kOk;
  if (!probe_chain_.checkpoint) return false;
  const bool base_optimal = currentLpStatus() == LpStatus::kOptimal &&
                            lpsolver.primalValuesValid();
  probe_chain_.last_capped = false;
  probe_chain_.base_x = false;
  if (probe_chain_.checkpoint && base_optimal &&
      lpsolver.getNumRow() >= kProbeChainCappedRows) {
    LpBasis basis;
    getBasis(basis);
    if (basis.valid &&
        basis.col_status.size() == size_t(lpsolver.getNumCol())) {
      probe_chain_.base_col = colValues();
      probe_chain_.base_row = rowValues();
      probe_chain_.base_basic.resize(basis.col_status.size());
      for (size_t j = 0; j < basis.col_status.size(); ++j)
        probe_chain_.base_basic[j] = basis.col_status[j] == LpBasisStatus::kBasic;
      probe_chain_.base_x = true;
    }
  }
  return probe_chain_.checkpoint;
}

void LpRelaxation::beersLpProbeAfterSolve(Status /*st*/) {
  if (!purpose_.probe) return;
  probe_chain_.last_capped = probe_chain_.base_x && probe_chain_.engine_outcome == 1 &&
                       currentLpStatus() == LpStatus::kIterationLimit;
}

void LpRelaxation::beersLpProbeRestore(const VariableDomain* dom) {
  probe_chain_.last_chained = false;
  if (!probe_chain_.checkpoint) return;
  if (dom && probe_chain_.last_capped && probe_chain_.base_x &&
      probe_chain_.base_col.size() == size_t(lpsolver.getNumCol()) &&
      probe_chain_.base_row.size() == size_t(lpsolver.getNumRow())) {
    const double tol = mipsolver.mipdata_->feastol;
    bool chain = false;
    for (HighsInt c : dom->getChangedCols()) {
      if (c < 0 || size_t(c) >= probe_chain_.base_col.size() ||
          probe_chain_.base_basic[size_t(c)])
        continue;
      const double x = probe_chain_.base_col[size_t(c)];
      if (x < dom->col_lower_[c] - tol || x > dom->col_upper_[c] + tol) {
        chain = true;
        break;
      }
    }
    if (!chain)
      for (HighsInt r : dom->getChangedRows()) {
        if (r < 0 || size_t(r) >= probe_chain_.base_row.size()) continue;
        const double x = probe_chain_.base_row[size_t(r)];
        if (x < dom->row_lower_[r] - tol || x > dom->row_upper_[r] + tol) {
          chain = true;
          break;
        }
      }
    if (chain) {
      probe_chain_.last_chained = true;
      return;
    }
  }
  if (!lpsolver.retainedIterateSaved()) {
    probe_chain_.checkpoint = false;
    return;
  }
  lpsolver.getIterate();
}

LpSolveRequest LpRelaxation::makeRequest(LpMethod method) const {
  LpSolveRequest request;
  request.method = method;
  // Per solve: the time the MIP has left (the solver object adds its run
  // clock to it).
  // Clamped at 0 (stop at once).
  request.time_limit = std::max(
      mipsolver.options_mip_->time_limit - mipsolver.timer_.read(), 0.0);
  request.objective_cutoff = solve_settings_.objective_cutoff;
  // A budgeted MIP (submip_lp_iteration_limit: a sub-MIP, or a PADM MIP
  // block) caps each simplex solve at the iterations it has left, so its
  // root LP and separation rounds stop at the budget too, not only at its
  // next limit check.
  if (mipsolver.submip_lp_iteration_limit !=
      std::numeric_limits<int64_t>::max()) {
    const int64_t left = std::max(
        int64_t{0}, mipsolver.submip_lp_iteration_limit -
                        int64_t(mipsolver.mipdata_->total_lp_iterations));
    request.iteration_limit =
        std::min<LpCount>(solve_settings_.lp.iteration_limit, LpCount(left));
  }
  // The work deadline bounds simplex work only (an interior point solve
  // counts none).
  if (method == LpMethod::kDualSimplex || method == LpMethod::kPrimalSimplex)
    request.work_deadline = solve_settings_.work_deadline;
  return request;
}

const LpSolveResult& LpRelaxation::solveLpWith(
    LpMethod method, uint32_t hints, bool trace,
    const std::atomic<bool>* interrupt) {
  LpSolveRequest request = makeRequest(method);
  request.hints = hints;
  if (interrupt) request.interrupt = interrupt;
  // Only solves of the actual pure-pair tree carry the engine's tree
  // hint; roots, probes and auxiliary solves do not.
  const bool pair_model = mipsolver.mipdata_->integral_cols.empty() &&
                          mipsolver.model_->bilevel_.hasComplementarityPairs();
  // The main MIP's root LP without a basis (its first solve after a model
  // load): the cold route (bilevel_node_lp_cold_solves), with the hint of
  // the model's tree nodes for the engine's settings.
  // A primal heuristic's own LP (setBeersLpHeuristicLp): the auxiliary
  // routes, cold or warm by whether the LP holds a basis.
  const bool heuristic_lp = purpose_.heuristic_lp && !shared_writes_.side_thread &&
                            lpsolver.simplexTakesHints(kLpHintAuxiliary);
  const bool cold_solve =
      !heuristic_lp && (hints & kLpHintColdStart) != 0 &&
      mipsolver.options_mip_->bilevel_node_lp_cold_solves &&
      !shared_writes_.side_thread && !mipsolver.submip && !lpsolver.basisValid() &&
      lpsolver.simplexTakesHints(kLpHintColdStart);
  request.hints &= ~uint32_t(kLpHintColdStart);
  if (cold_solve)
    request.hints |= kLpHintColdStart | (pair_model ? kLpHintBilevelPairTree
                                                    : kLpHintMipTree);
  // The tree solves the pair-tree route does not cover: the nodes of a
  // tree with integer columns or without pairs and of every sub-MIP tree,
  // their separation, aging and conflict re-solves, and their
  // strong-branching trials: the integer-tree route.
  const bool mip_tree_solve =
      !shared_writes_.side_thread && !(pair_model && !mipsolver.submip) &&
      (purpose_.tree_trace || purpose_.mip_tree ||
       purpose_.separation || purpose_.trial);
  // The node LPs of a heuristic search on its LP copy (the dive route):
  // the hint of the model's tree nodes with the dive marker.  The request keeps the search's work deadline; the
  // LP answers it within that budget.
  if (heuristic_lp) {
    request.hints |= kLpHintAuxiliary;
  } else if (cold_solve) {
    // (no other route hint)
  } else if (purpose_.dive && !shared_writes_.side_thread &&
             lpsolver.simplexTakesHints(kLpHintDive)) {
    request.hints |= kLpHintDive | (pair_model && !mipsolver.submip
                                        ? kLpHintBilevelPairTree
                                        : kLpHintMipTree);
  } else if (mip_tree_solve && lpsolver.simplexTakesHints(kLpHintMipTree)) {
    request.hints |= kLpHintMipTree;
    if (purpose_.trial) request.hints |= kLpHintTrial;
  } else if (purpose_.tree_trace && !shared_writes_.side_thread && pair_model)
    request.hints |= kLpHintBilevelPairTree;
  // Node separation and aging re-solves of the tree search (the node's LP
  // with cut rows appended / deleted) run under the tree route.
  else if (purpose_.separation && !shared_writes_.side_thread) {
    if (pair_model && !mipsolver.submip)
      request.hints |= kLpHintBilevelPairTree;
  }
  // A root LP that holds a basis: the cut loop's re-solves (rows appended
  // / deleted in place), the aging re-solves, the re-solves after root
  // bound tightening, and the first solve after a model load that starts
  // from a basis (a restarted root's, a sub-MIP root's from the parent
  // LP's basis); the engine starts from that basis.  The main
  // MIP's root of a pure-pair model carries the pair-tree hint with the
  // root hint; the root of a model with integer columns or without pairs
  // and every sub-MIP's root carry the integer-tree hint with it (the
  // workspace settings of those trees).
  else if (purpose_.root && !shared_writes_.side_thread &&
           (pair_model && !mipsolver.submip
                ? true
                : lpsolver.simplexTakesHints(kLpHintMipTree)) &&
           lpsolver.basisValid() &&
           lpsolver.simplexTakesHints(kLpHintBilevelRoot)) {
    request.hints |= kLpHintBilevelRoot |
                     (pair_model && !mipsolver.submip ? kLpHintBilevelPairTree
                                                      : kLpHintMipTree);
  }
  // The complementarity probe's private LP copy: its first solve (the
  // pass base, from the basis the copy inherited) and each forced side,
  // bound edits since the previous solve (the release of the last side,
  // decided sides, the new force) under the probe's cutoff and iteration
  // cap.  Also the pre-sniff copy and the parallel pass's side workers
  // (setSideThreadMode copies, own LP and engine per thread), which
  // get the probe context too.
  else if (purpose_.probe && beersLpProbeEnabled() &&
           lpsolver.basisValid()) {
    request.hints |= kLpHintComplProbe;
    if (pair_model) request.hints |= kLpHintBilevelPairTree;
  }
  LpSolveResult result;
  const bool probe_hinted = (request.hints & kLpHintComplProbe) != 0;
  if (trace)
    solveTraced(request, result);
  else
    lp_object_.solve(request, result);
  probe_chain_.engine_outcome = 0;
  if (probe_hinted) {
    switch (lp_object_.lastResult().route) {
      case LpSolveRoute::kSpecialised: probe_chain_.engine_outcome = 1; break;
      case LpSolveRoute::kUnanswered: probe_chain_.engine_outcome = -1; break;
      default: probe_chain_.engine_outcome = 2;  // routed, not engine-shaped (object's own solve)
    }
  }
  return lp_object_.lastResult();
}

// The MIP's simplex options every relaxation instance gets (and the SD root
// block's first LP); see the header.  The settings that have a
// neutral meaning (log output, seed, feasibility tolerances) are not written
// here: they reach every LP through LpSettings (relaxationSettings).
void LpRelaxation::applyRelaxationTuning(Highs& lp,
                                              const BeersOptions& mo) {
  // Each option set from outside drops the simplex solver's retained
  // states first (BeersObjectLp::setOption).
  lp.dropSimplexRetainedStates();
  lp.setOptionValue("simplex_update_limit", mo.simplex_update_limit);
  lp.dropSimplexRetainedStates();
  lp.setOptionValue("simplex_scale_strategy", mo.simplex_scale_strategy);
}

LpSettings LpRelaxation::relaxationSettings(const BeersOptions& mo) {
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.random_seed = mo.random_seed;
  // Set primal feasibility tolerance for LP solves according to
  // mip_feasibility_tolerance, and smaller tolerance for dual
  // feasibility
  settings.primal_feasibility_tolerance = mo.mip_feasibility_tolerance;
  settings.dual_feasibility_tolerance = mo.mip_feasibility_tolerance * 0.1;
  return settings;
}

void LpRelaxation::setUpSolver() {
  const BeersOptions& mo = *mipsolver.options_mip_;
  // Silent, the MIP's infinite bound, the engine's routes and the MIP's
  // simplex solver.
  lp_object_.setUpRouted(mo);
  // The barrier solver a basis-less root solve asks for (mip_lp_solver),
  // and the simplex tuning block.
  lp_object_.setBarrierSolver(kIpxString);
  applyRelaxationTuning(lpsolver, mo);
  if (lpsolver.simplexClass().lanes != kBeersSimplexLaneNone) {
    BeersSimplexClass cls = lpsolver.simplexClass();
    cls.nesting_level = int(mipsolver.submip_level);
    lpsolver.setSimplexClass(cls);
  }
}

void LpRelaxation::setBeersLpHeuristicLp() {
  purpose_.heuristic_lp = true;
  if (lpsolver.simplexClass().lanes != kBeersSimplexLaneNone) {
    BeersSimplexClass cls = lpsolver.simplexClass();
    cls.class_id = int32_t(LpRouteClass::kRounding);
    lpsolver.setSimplexClass(cls);
  }
}

void LpRelaxation::keepModelFreeSides(HighsInt num, const HighsInt* cols,
                                           HighsInt from, double* lower,
                                           double* upper) {
  using FreeSides = beers::bnb::FreeSideState;
  const HighsLp& model = *mipsolver.model_;
  const auto& pairs = model.bilevel_.pairs;
  const auto& row_pairs = model.bilevel_.row_pairs;
  if (free_sides_.domain_bounds_exact ||
      !model.bilevel_.hasComplementarityPairs())
    return;
  // The rule holds until the first restart.  A restart's presolve starts
  // from the global domain's bounds, so its model has the derived bounds as
  // model bounds, and it may rely on any of them (remove a row as redundant
  // given a bound, tighten a neighbour).  From the first restart on, the LP
  // therefore uses the domain's bounds as they are.
  if (mipsolver.mipdata_->numRestarts > 0) return;
  if (free_sides_.pair_role_num_col != model.num_col_ ||
      free_sides_.pair_role_num_pairs != pairs.size() ||
      free_sides_.pair_role_num_row_pairs != row_pairs.size()) {
    free_sides_.pair_role_num_col = model.num_col_;
    free_sides_.pair_role_num_pairs = pairs.size();
    free_sides_.pair_role_num_row_pairs = row_pairs.size();
    free_sides_.pair_role.assign(model.num_col_, FreeSides::kNotInPair);
    for (const auto& p : pairs)
      if (p.first >= 0 && p.first < model.num_col_)
        free_sides_.pair_role[p.first] = FreeSides::kPairPrimal;
    // a dual role wins over a primal one
    for (const auto& p : pairs)
      if (p.second >= 0 && p.second < model.num_col_)
        free_sides_.pair_role[p.second] = FreeSides::kPairDual;
    for (const auto& p : row_pairs)
      if (p.second >= 0 && p.second < model.num_col_)
        free_sides_.pair_role[p.second] = FreeSides::kPairDual;
  }
  for (HighsInt k = 0; k < num; ++k) {
    const HighsInt col = cols ? cols[k] : from + k;
    if (col < 0 || col >= model.num_col_) continue;
    if (free_sides_.pair_role[col] == FreeSides::kPairPrimal) continue;
    if (!(lower[k] < upper[k]) || !mipsolver.isColContinuous(col)) continue;
    const bool infU = model.col_upper_[col] >= kHighsInf;
    const bool infL = model.col_lower_[col] <= -kHighsInf;
    if (free_sides_.pair_role[col] == FreeSides::kPairDual) {
      // every model-infinite side stays infinite
      if (infU) upper[k] = kHighsInf;
      if (infL) lower[k] = -kHighsInf;
    } else if (infU && infL) {
      // free in the model: with both sides derived, the upper one only
      // (see the header for why the upper side)
      if (upper[k] < kHighsInf && lower[k] > -kHighsInf) lower[k] = -kHighsInf;
    } else if (infU) {
      upper[k] = kHighsInf;
    } else if (infL) {
      lower[k] = -kHighsInf;
    }
  }
}

bool LpRelaxation::passDomainBoundsExactly(const VariableDomain& domain) {
  const HighsInt n = mipsolver.numCol();
  const ModelView lp = getModelView();
  bool looser = false;
  for (HighsInt j = 0; j < n && !looser; ++j)
    looser = lp.col_lower[j] < domain.col_lower_[j] ||
             lp.col_upper[j] > domain.col_upper_[j];
  free_sides_.domain_bounds_exact = true;
  if (looser)
    lpsolver.changeColsBounds(0, n - 1, domain.col_lower_.data(),
                              domain.col_upper_.data());
  return looser;
}

void LpRelaxation::changeColBounds(HighsInt num, const HighsInt* cols,
                                        const double* lower,
                                        const double* upper) {
  free_sides_.bound_edit_lower.assign(lower, lower + num);
  free_sides_.bound_edit_upper.assign(upper, upper + num);
  keepModelFreeSides(num, cols, 0, free_sides_.bound_edit_lower.data(),
                        free_sides_.bound_edit_upper.data());
  lpsolver.changeColsBounds(num, cols, free_sides_.bound_edit_lower.data(),
                            free_sides_.bound_edit_upper.data());
}

void LpRelaxation::changeColBoundsRange(HighsInt from, HighsInt to,
                                             const double* lower,
                                             const double* upper) {
  if (to < from) return;
  const HighsInt num = to - from + 1;
  free_sides_.bound_edit_lower.assign(lower, lower + num);
  free_sides_.bound_edit_upper.assign(upper, upper + num);
  keepModelFreeSides(num, nullptr, from, free_sides_.bound_edit_lower.data(),
                        free_sides_.bound_edit_upper.data());
  lpsolver.changeColsBounds(from, to, free_sides_.bound_edit_lower.data(),
                            free_sides_.bound_edit_upper.data());
}

bool LpRelaxation::rowBoundsLocallyModified() const {
  // CONTRACT: row-active complementarity branching pins a model row's bounds
  // node-locally; a dual proof (Farkas / objective-bound) built from those
  // bounds is valid only inside that subtree -- using it globally silently
  // removes feasible regions.  Only the complementarity row pairs can be
  // pinned, so checking those rows suffices.  The baseline is the GLOBAL
  // DOMAIN's row bounds, not the model's: pair probing pins rows globally
  // (cutoff-conditional, like reduced-cost fixing), and proofs derived under
  // those pins are valid for the remaining search.
  // (rationale + observed regressions: docs/internal/misc.md)
  return rowBoundsLocallyModified(mipsolver.mipdata_->getDomain());
}

// Baseline-parameter variant: side-thread copies (parallel root-probe
// workers) compare
// against their thread-private pristine snapshot instead of the live global
// domain (whose row bounds the main thread mutates concurrently).
bool LpRelaxation::rowBoundsLocallyModified(
    const VariableDomain& gdom) const {
  if (mipsolver.model_->bilevel_.row_pairs.empty()) return false;
  const ModelView lp = getModelView();
  for (const auto& pair : mipsolver.model_->bilevel_.row_pairs) {
    const HighsInt row = pair.first;
    if (row < 0 || row >= mipsolver.numRow() || row >= lp.num_row) continue;
    if (row >= (HighsInt)gdom.row_lower_.size()) continue;
    if (lp.row_lower[row] != gdom.row_lower_[row] ||
        lp.row_upper[row] != gdom.row_upper_[row])
      return true;
  }
  return false;
}

void LpRelaxation::recordCouplingStats() const {
  beers::bnb::SeparationDiagnostics* diag = mipsolver.separation_diagnostics_;
  if (diag == nullptr || !diag->coupling.enabled) return;
  // Side-thread copies solve probe LPs, not real node bounds.
  if (shared_writes_.side_thread) return;

  // The lambda columns of this LP's model.  .second is the lambda (dual)
  // column for BOTH pair kinds; row pairs' .first is a row, not a column, so
  // only .second is taken.  These indices live in the LP-relaxation column
  // space (see rowBoundsLocallyModified).
  const HighsInt ncol = lpsolver.getNumCol();
  std::vector<char> is_lambda((size_t)ncol, 0);
  for (const auto& p : mipsolver.model_->bilevel_.pairs)
    if (p.second >= 0 && p.second < ncol) is_lambda[p.second] = 1;
  for (const auto& p : mipsolver.model_->bilevel_.row_pairs)
    if (p.second >= 0 && p.second < ncol) is_lambda[p.second] = 1;

  // Basis row status distinguishes a binding cut (nonbasic slack -> real Schur
  // border) from a present-but-slack one (basic slack -> basis stays
  // block-triangular).  row_status[r] aligns 1:1 with lprows[r].
  const bool have_basis =
      lpsolver.basisValid() && lpsolver.getNumRow() == (HighsInt)lprows.size();

  int k = 0;         // present coupling cut rows
  int k_active = 0;  // binding coupling cut rows (nonbasic slack)
  int64_t cut_rows = 0;
  const HighsInt nrows = (HighsInt)lprows.size();
  for (HighsInt r = 0; r < nrows; ++r) {
    const LpRow::Origin origin = lprows[r].origin;
    // Base KKT model rows are within-block by construction (primal rows touch
    // only x/y/slacks, stationarity rows only lambda); default lazy-SD (mapped
    // template) adds no carrier model rows.  Only cut rows can couple.
    if (origin == LpRow::Origin::kModel) continue;
    ++cut_rows;
    HighsInt len;
    const HighsInt* inds;
    const double* vals;
    getRow(r, len, inds, vals);
    bool hasL = false, hasP = false;
    for (HighsInt t = 0; t < len; ++t) {
      const HighsInt c = inds[t];
      if (c >= 0 && c < ncol && is_lambda[c])
        hasL = true;
      else
        hasP = true;
      if (hasL && hasP) break;
    }
    if (hasL && hasP) {
      ++k;
      // Binding iff the row's slack is nonbasic at the vertex.
      if (have_basis && rowBasisStatus(r) != LpBasisStatus::kBasic)
        ++k_active;
    }
  }

  // Tree workers and sub-MIPs record into the one object of the solve.
  beers::bnb::CouplingStats& S = diag->coupling;
  std::lock_guard<std::mutex> guard(S.mu);
  if (!have_basis) ++S.no_basis;
  S.total_cut_rows += cut_rows;
  S.coupling_pool += k;
  S.coupling_active_pool += k_active;
  ++S.total;
  if (k > 0) ++S.with_coupling;
  ++S.khist[k];
  if (k > S.max_k) S.max_k = k;
  if (have_basis) {
    if (k_active > 0) ++S.with_coupling_active;
    ++S.khist_active[k_active];
    if (k_active > S.max_k_active) S.max_k_active = k_active;
  }
}

LpReturn LpRelaxation::solveTraced(const LpSolveRequest& request,
                                        LpSolveResult& result) {
  return lp_object_.solve(request, result);
}

// sum_i x_i c_i as resolveLp always took it (a HighsCDouble from 0 over
// the columns in order), over the nonzero-cost columns only (on the
// KKT models most columns are dual columns without cost, and the sum is
// a serial dependency chain).  Skipping a term x_i * 0 = +-0 (x_i finite)
// leaves the sum unchanged bit for bit while its high part is finite:
// two_sum(+-0, hi) returns hi (never -0: it starts at +0, and +0 + -0 is
// +0) with error +0, and lo + (+0) == lo (lo is never -0 either).  A non-
// finite value, or a non-finite result (an overflow is absorbing), takes
// the full sum instead.
HighsCDouble LpRelaxation::lpObjectiveSum(
    const std::vector<double>& col_value) {
  const HighsInt num_col = mipsolver.numCol();
  const double* cost = mipsolver.colCost();
  if (scratch_.obj_cost_copy.size() != size_t(num_col) ||
      (num_col > 0 && std::memcmp(scratch_.obj_cost_copy.data(), cost,
                                  sizeof(double) * size_t(num_col)) != 0)) {
    scratch_.obj_cost_copy.assign(cost, cost + num_col);
    scratch_.obj_nonzero_cols.clear();
    for (HighsInt i = 0; i != num_col; ++i)
      if (!(cost[i] == 0.0)) scratch_.obj_nonzero_cols.push_back(i);
  }
  const double* x = col_value.data();
  bool finite = true;
  for (HighsInt i = 0; i != num_col; ++i) finite &= (x[i] - x[i] == 0.0);
  HighsCDouble sum = 0;
  if (finite) {
    for (HighsInt i : scratch_.obj_nonzero_cols) sum += static_cast<HighsCDouble>(x[i]) * cost[i];
    if (std::isfinite(double(sum))) return sum;
    sum = 0;
  }
  for (HighsInt i = 0; i != num_col; ++i) sum += static_cast<HighsCDouble>(x[i]) * cost[i];
  return sum;
}

void LpRelaxation::setPresolve(bool on) {
  solve_settings_.lp.presolve = on ? LpToggle::kOn : LpToggle::kOff;
  applySettings();
}
