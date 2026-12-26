// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Portions derived from HiGHS 1.15.1 highs/presolve/HPresolve.cpp; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of Presolver: probing on binary columns (preparation, scores, the
// probing pass and its finish), lifting for probing, and the substitutions
// found in the conflict graph.
// The driver of presolve is in beers/presolve/Presolver.cpp.
#include "beers/presolve/Presolver.h"

#include "beers/util/env_flag.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <functional>
#include <limits>
#include <numeric>
#include <unordered_map>
#include <unordered_set>

#include "../extern/pdqsort/pdqsort.h"
#include "beers/lp_data/Highs.h"
#include "io/HighsIO.h"
#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsSolution.h"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsImplications.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "mip/HighsObjectiveFunction.h"
#include "beers/bnb/SdRootAggregate.h"
#include "beers/presolve/PresolveTiming.h"
#include "beers/presolve/PresolverInternal.h"
#include "mip/MipTimer.h"
#include "beers/presolve/PostsolveStack.h"
#include "util/HFactor.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"
#include "util/HighsLinearSumBounds.h"
#include "util/HighsMemoryAllocation.h"
#include "util/HighsSplay.h"
#include "util/HighsUtils.h"

using namespace beers::bnb;

namespace presolve {

Presolver::Result Presolver::normaliseCliqueRows(
    PostsolveStack& postsolve_stack) {
  // A nonzero of the row in complemented form: a binary with a negative
  // coefficient enters as 1 - x, so every coefficient is positive.
  struct NonZero {
    HighsInt index;
    double value;
    int8_t complementation;
    HighsInt position;
  };

  // rows whose coefficients span more than this are left as they are
  const double maxDynamism = 1e5;

  std::vector<NonZero> nzs;
  std::vector<HighsInt> perm;
  std::vector<double> rowCoefs;
  HighsInt numRowsNormalised = 0;
  HighsInt numColsFixed = 0;

  for (HighsInt row = 0; row < model->num_row_; row++) {
    if (rowDeleted[row] || rowsize[row] <= 1 ||
        rowsizeInteger[row] != rowsize[row])
      continue;

    // A pair row keeps its form: its pair is stated over the row's
    // residual, which the rewrite changes.  Every other row may be
    // rewritten: the rewrite keeps the row's binary solutions, so the
    // values of the columns, pair members included, keep their range.
    if (isComplRow(row)) continue;

    if (isRedundant(row)) continue;

    storeRow(row);

    // only all-binary rows that are not set packing or partitioning yet
    bool allBinary = true;
    bool isSetPpc = true;
    HighsInt numNegative = 0;
    double minAbsCoef = kHighsInf;
    double maxAbsCoef = 0.0;
    rowCoefs.clear();
    for (const auto& nz : getStoredRow()) {
      if (!isBinary(nz.index())) {
        allBinary = false;
        break;
      }
      const double absCoef = std::abs(nz.value());
      isSetPpc = isSetPpc && absCoef == 1.0;
      minAbsCoef = std::min(minAbsCoef, absCoef);
      maxAbsCoef = std::max(maxAbsCoef, absCoef);
      rowCoefs.push_back(nz.value());
      if (nz.value() < 0) ++numNegative;
    }
    if (!allBinary) continue;
    if (isSetPpc && model->row_upper_[row] == 1.0 - numNegative) continue;
    if (maxAbsCoef > maxDynamism * minAbsCoef) continue;

    // the scale that makes every coefficient integral
    const double intScale = HighsIntegers::integralScale(
        rowCoefs, options->small_matrix_value, options->small_matrix_value);
    if (intScale == 0 || intScale > 1e3) continue;

    // the sides that the activity bounds do not imply
    double lhs = -kHighsInf;
    double rhs = kHighsInf;
    if (impliedRowBounds.getSumLower(row) <
        model->row_lower_[row] - primal_feastol)
      lhs = model->row_lower_[row];
    if (impliedRowBounds.getSumUpper(row) >
        model->row_upper_[row] + primal_feastol)
      rhs = model->row_upper_[row];

    // complemented <= form of the scaled row (>= form when only the left
    // side remains); update is the activity at the lower corner
    const double scale = rhs < kHighsInf ? intScale : -intScale;
    HighsCDouble update = 0.0;
    nzs.clear();
    for (HighsInt pos : rowpositions) {
      const HighsInt col = Acol[pos];
      const double val = scale * Avalue[pos];
      if (val < 0) {
        nzs.push_back(NonZero{col, -val, -1, pos});
        update += static_cast<HighsCDouble>(val) * model->col_upper_[col];
      } else {
        nzs.push_back(NonZero{col, val, 1, pos});
        update += static_cast<HighsCDouble>(val) * model->col_lower_[col];
      }
    }

    // the sides of the complemented row, rounded to integers
    lhs *= scale;
    rhs *= scale;
    if (scale < 0) std::swap(lhs, rhs);
    if (lhs > -kHighsInf)
      lhs = static_cast<double>(ceil(lhs - update - primal_feastol));
    if (rhs < kHighsInf)
      rhs = static_cast<double>(floor(rhs - update + primal_feastol));
    const bool equation = rhs == lhs;

    // a ranged row that rounding did not turn into an equation stays
    if (lhs > -kHighsInf && rhs < kHighsInf && !equation) continue;

    // coefficients in descending order
    const HighsInt numBin = static_cast<HighsInt>(nzs.size());
    perm.resize(numBin);
    std::iota(perm.begin(), perm.end(), 0);
    pdqsort(perm.begin(), perm.end(), [&](HighsInt a, HighsInt b) {
      return nzs[a].value > nzs[b].value;
    });

    // a binary whose coefficient exceeds the right-hand side is 0 in the
    // complemented form
    HighsInt start = 0;
    for (HighsInt j = 0; j < numBin; ++j) {
      if (nzs[perm[j]].value <= rhs + primal_feastol) break;
      const HighsInt col = nzs[perm[j]].index;
      if (nzs[perm[j]].complementation == -1)
        PRESOLVER_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
      else
        PRESOLVER_CHECKED_CALL(fixColToLower(postsolve_stack, col));
      ++numColsFixed;
      ++start;
    }

    // the rest is a clique when its two smallest coefficients conflict
    if (numBin - start < 2 ||
        nzs[perm[numBin - 2]].value + nzs[perm[numBin - 1]].value <=
            rhs + primal_feastol)
      continue;

    // an equation is set partitioning only when every coefficient equals
    // the right-hand side
    if (equation && (nzs[perm[start]].value != nzs[perm[numBin - 1]].value ||
                     nzs[perm[start]].value != rhs))
      continue;

    // the fixings removed nonzeros
    storeRow(row);
    scaleStoredRow(row, scale, true);

    // coefficients +1, or -1 for a complemented binary
    HighsInt numComp = 0;
    for (HighsInt j = start; j < numBin; ++j) {
      const HighsInt pos = nzs[perm[j]].position;
      const double delta =
          static_cast<double>(nzs[perm[j]].complementation) - Avalue[pos];
      if (delta != 0.0) addToMatrix(row, nzs[perm[j]].index, delta);
      if (nzs[perm[j]].complementation == -1) ++numComp;
    }

    // the sides: at most one (exactly one for an equation) complemented
    // literal is 1; no side gets looser, so the implied column bounds
    // derived from the row stay valid
    model->row_upper_[row] = 1.0 - numComp;
    if (equation) model->row_lower_[row] = 1.0 - numComp;
    markChangedRow(row);
    ++numRowsNormalised;
  }

  if (numRowsNormalised > 0 || numColsFixed > 0)
    highsLogDev(options->log_options, HighsLogType::kInfo,
                "Clique row normalisation: %d rows to set packing, %d columns "
                "fixed\n",
                static_cast<int>(numRowsNormalised),
                static_cast<int>(numColsFixed));

  return Result::kOk;
}

Presolver::Result Presolver::prepareProbing(
    PostsolveStack& postsolve_stack, bool& firstCall) {
  VariableDomain& domain = mipsolver->mipdata_->getDomain();
  HighsCliqueTable& cliquetable = mipsolver->mipdata_->cliquetable;

  PRESOLVER_CHECKED_CALL(shrinkProblem(postsolve_stack));

  // first call?
  firstCall = !mipsolver->mipdata_->cliquesExtracted;

  // rows that become set packing only after the propagation below are not
  // normalised, so clique merging cannot delete them
  if (firstCall) PRESOLVER_CHECKED_CALL(normaliseCliqueRows(postsolve_stack));

  toCSC(model->a_matrix_.value_, model->a_matrix_.index_,
        model->a_matrix_.start_);
  okFromCSC(model->a_matrix_.value_, model->a_matrix_.index_,
            model->a_matrix_.start_);

  cliquetable.setMaxEntries(numNonzeros());

  // first tighten all bounds if they have an implied bound that is tighter
  // than their column bound before probing this is not done for continuous
  // columns since it may allow stronger dual presolve and more aggregations
  double hugeBound = primal_feastol / kHighsTiny;
  for (HighsInt i = 0; i != model->num_col_; ++i) {
    if (std::abs(implColLower[i]) <= hugeBound &&
        implColLower[i] > model->col_lower_[i])
      PRESOLVER_CHECKED_CALL(changeColLower(i, implColLower[i]));

    if (std::abs(implColUpper[i]) <= hugeBound &&
        implColUpper[i] < model->col_upper_[i])
      PRESOLVER_CHECKED_CALL(changeColUpper(i, implColUpper[i]));
  }

  // prepare for domain propagation
  mipsolver->mipdata_->setupDomainPropagation();

  domain.propagate();
  if (domain.infeasible()) return Result::kPrimalInfeasible;

  // extract cliques that are part of the formulation every time before probing
  // after the first call we only add cliques that directly correspond to set
  // packing constraints so that the clique merging step can extend/delete them
  if (firstCall) {
    mipsolver->mipdata_->cliquesExtracted = true;

    cliquetable.extractCliques(*mipsolver);
    if (domain.infeasible()) return Result::kPrimalInfeasible;

    // during presolve we keep the objective upper bound without the current
    // offset so we need to update it

    if (mipsolver->mipdata_->upper_limit != kHighsInf) {
      double tmpLimit = mipsolver->mipdata_->upper_limit;
      mipsolver->mipdata_->upper_limit = tmpLimit - model->offset_;
      cliquetable.extractObjCliques(*mipsolver);
      mipsolver->mipdata_->upper_limit = tmpLimit;
      if (domain.infeasible()) return Result::kPrimalInfeasible;
    }

    domain.propagate();
    if (domain.infeasible()) return Result::kPrimalInfeasible;
  }

  cliquetable.cleanupFixed(domain);
  if (domain.infeasible()) return Result::kPrimalInfeasible;

  return Result::kOk;
}

Presolver::Result Presolver::finaliseProbing(
    PostsolveStack& postsolve_stack, bool firstCall,
    HighsInt& numVarsFixed, HighsInt& numBndsTightened,
    HighsInt& numVarsSubstituted, HighsInt& liftedNonZeros) {
  VariableDomain& domain = mipsolver->mipdata_->getDomain();
  HighsCliqueTable& cliquetable = mipsolver->mipdata_->cliquetable;

  cliquetable.cleanupFixed(domain);
  if (domain.infeasible()) return Result::kPrimalInfeasible;

  if (!firstCall) cliquetable.extractCliques(*mipsolver, false);
  cliquetable.runCliqueMerging(domain);
  if (domain.infeasible()) return Result::kPrimalInfeasible;

  // apply changes from probing

  // first delete redundant clique inequalities
  for (HighsInt delrow : cliquetable.getDeletedRows()) {
    if (rowDeleted[delrow]) continue;
    // Same guard, and the same reasoning, as checkRowRedundant: a
    // complementarity row deleted while its dual still roams free is dropped
    // in remapComplementarityPairs and the model is RELAXED.  "Redundant as a
    // clique inequality" says nothing about the pair -- the row also carries
    // the slack that the complementarity condition is stated over.  Deleting
    // is safe only when the dual is already pinned at zero.
    if (complDeletionRelaxesModel(delrow)) continue;
    removeRow(delrow);
  }
  cliquetable.getDeletedRows().clear();

  // add nonzeros from clique lifting before removing fixed variables, since
  // this might lead to stronger constraint sides
  auto& extensionvars = cliquetable.getCliqueExtensions();
  liftedNonZeros += static_cast<HighsInt>(extensionvars.size());
  for (const auto& cliqueextension : extensionvars) {
    if (rowDeleted[cliqueextension.first]) {
      --liftedNonZeros;
      continue;
    }
    // Never lift into a complementarity row.  Lifting rewrites the row's
    // slack function (and, on the val == 0 branch below, shifts both sides),
    // so the residual the pair's complementarity is stated over is no longer
    // the one that was registered.  Unlike the removal above there is no
    // pinned-dual escape: a rewritten row is wrong even when the dual is
    // fixed at zero, because the pair's reference residual has moved.
    if (isComplRow(cliqueextension.first)) {
      --liftedNonZeros;
      continue;
    }
    double val = 1.0;
    if (cliqueextension.second.val == 0) {
      model->row_lower_[cliqueextension.first] -= 1;
      model->row_upper_[cliqueextension.first] -= 1;
      val = -1.0;
    }
    addToMatrix(cliqueextension.first, cliqueextension.second.col, val);
  }
  extensionvars.clear();

  // apply substitutions, and fix the other column of each clique-table
  // substitution with one fixed column, before removing the fixed columns
  // below, which also removes the columns of substitutions with a fixed column
  PRESOLVER_CHECKED_CALL(applyConflictGraphSubstitutions(
      postsolve_stack, numVarsSubstituted, &domain));

  // now remove fixed columns and tighten domains
  for (HighsInt i = 0; i != model->num_col_; ++i) {
    if (colDeleted[i]) continue;
    bool newLowerBnd = model->col_lower_[i] < domain.col_lower_[i];
    bool newUpperBnd = model->col_upper_[i] > domain.col_upper_[i];
    if (newLowerBnd)
      PRESOLVER_CHECKED_CALL(changeColLower(i, domain.col_lower_[i]));
    if (newUpperBnd)
      PRESOLVER_CHECKED_CALL(changeColUpper(i, domain.col_upper_[i]));
    if (domain.isFixed(i)) {
      numVarsFixed++;
      postsolve_stack.removedFixedCol(i, model->col_lower_[i], 0.0,
                                      HighsEmptySlice());
      removeFixedCol(i);
    } else {
      if (newLowerBnd) numBndsTightened++;
      if (newUpperBnd) numBndsTightened++;
    }
    // Do not check limits here: rows have already been deleted by the
    // clique table above without postsolve entries, relying on all
    // column fixings being applied to justify their redundancy.
    // PRESOLVER_CHECKED_CALL(checkLimits(postsolve_stack));
  }

  return checkLimits(postsolve_stack);
}

std::pair<int64_t, HighsInt> Presolver::computeProbingScore(
    HighsInt col) const {
  HighsInt implicsUp =
      mipsolver->mipdata_->cliquetable.getNumImplications(col, 1);
  HighsInt implicsDown =
      mipsolver->mipdata_->cliquetable.getNumImplications(col, 0);
  return std::make_pair(
      std::min(int64_t{5000}, static_cast<int64_t>(implicsUp) * implicsDown) /
          (int64_t{1} + static_cast<int64_t>(numProbes[col])),
      std::min(HighsInt{100}, implicsUp + implicsDown));
}

Presolver::Result Presolver::runProbing(PostsolveStack& postsolve_stack) {
  ComplTimeScope complTimeScope(complTiming.mipPassesT);
  mipsolver->profiling_->start(kMipClockProbingPresolve);
  probingEarlyAbort = false;

  HighsInt oldNumProbed = numProbed;

  // prepare probing
  bool firstCall = false;
  Result prepareResult = prepareProbing(postsolve_stack, firstCall);
  if (prepareResult != Result::kOk) {
    mipsolver->profiling_->stop(kMipClockProbingPresolve);
    return prepareResult;
  }

  VariableDomain& domain = mipsolver->mipdata_->getDomain();
  HighsCliqueTable& cliquetable = mipsolver->mipdata_->cliquetable;
  HighsImplications& implications = mipsolver->mipdata_->implications;

  // store binary variables in vector with their number of implications on
  // other binaries
  std::vector<std::tuple<int64_t, HighsInt, HighsInt, HighsInt>> binaries;

  if (!cliquetable.isFull()) {
    binaries.reserve(model->num_col_);
    HighsRandom random(options->random_seed);
    for (HighsInt i = 0; i != model->num_col_; ++i) {
      if (domain.isBinary(i)) {
        auto probingScore = computeProbingScore(i);
        binaries.emplace_back(-probingScore.first, -probingScore.second,
                              random.integer(), i);
      }
    }
  }
  if (!binaries.empty()) {
    // sort variables with many implications on other binaries first
    pdqsort(binaries.begin(), binaries.end());

    size_t numChangedCols = 0;
    while (domain.getChangedCols().size() != numChangedCols) {
      if (domain.isFixed(domain.getChangedCols()[numChangedCols++]))
        ++probingNumDelCol;
    }

    HighsInt numCliquesStart = cliquetable.numCliques();
    HighsInt numImplicsStart = implications.getNumImplications();
    HighsInt numDelStart = probingNumDelCol;

    auto calcNumDel = [&]() {
      return probingNumDelCol - numDelStart +
             static_cast<HighsInt>(implications.substitutions.size() +
                                   cliquetable.getSubstitutions().size());
    };

    HighsInt numDel = calcNumDel();

    int64_t splayContingent =
        cliquetable.numNeighbourhoodQueries +
        std::max(mipsolver->submip ? HighsInt{0} : HighsInt{100000},
                 10 * numNonzeros());
    HighsInt numFail = 0;

    // lambda to check if model has enough continuous variables to perform
    // lifting for probing
    auto modelHasPercentageContVars = [&](size_t percentage) {
      size_t num_cols = 0, num_cont_cols = 0;
      for (size_t col = 0; col < colsize.size(); col++) {
        if (colDeleted[col]) continue;
        num_cols++;
        if (model->integrality_[col] == HighsVarType::kContinuous)
          num_cont_cols++;
      }
      return size_t{100} * num_cont_cols >= percentage * num_cols;
    };

    // collect up to 10 lifting opportunities per row
    const size_t maxNumLiftOpps = std::max(
        size_t{100000}, size_t{10} * static_cast<size_t>(model->num_row_));

    // only search for lifting opportunities if at least 2 percent of the
    // variables in the problem are continuous
    size_t numLiftOpps = 0;
    if (mipsolver->options_mip_->mip_lifting_for_probing != -1 &&
        modelHasPercentageContVars(size_t{2})) {
      // store lifting opportunities
      implications.storeLiftingOpportunity = [&](HighsInt row, HighsInt col,
                                                 HighsInt val, double coef) {
        // complementarity rows must not be lifted (slack-function
        // change) nor removed as probing-redundant; do not store
        // opportunities for them (see also the liftingForProbing guard)
        if (isComplRow(row)) return;
        // find lifting opportunities for row
        auto& htree = liftingOpportunities[row];
        // add element
        auto insertresult = htree.insert_or_get(std::make_pair(col, val), coef);
        assert(insertresult.second);
        numLiftOpps++;
      };
    }

    // Set up logging for probing
    const bool silent = silentLog();
    HighsInt iBin = -1;
    HighsInt iBin_probed = -1;
    HighsInt num_binary = binaries.size();
    double tt = this->timer->read();
    double tt0 = tt;
    double log_tt = tt0;
    HighsInt log_iBin_probed = iBin_probed;
    auto probingLog = [&]() {
      if (silent || options->timeless_log) return;
      // Ensure that enough time has elapsed, and at least on binary
      // has been probed
      const double log_tt_interval = 5.0;
      if (tt > log_tt + log_tt_interval && iBin_probed > log_iBin_probed) {
        // Get the average rate from the start of probing
        assert(iBin_probed > 0);
        double rate0 = (tt - tt0) / double(iBin_probed);
        // Get the average rate since last logging
        HighsInt dl_iBin_probed = iBin_probed - log_iBin_probed;
        assert(dl_iBin_probed > 0);
        double rate1 = (tt - log_tt) / double(dl_iBin_probed);
        // Assess the time for probing based on the greater rate
        double rate = std::max(rate0, rate1);
        std::string rate_str =
            " (rate " + highsTimeToString(1e3 * rate) + "/ms";
        double expected_probing_finish_time =
            tt + rate * (num_binary - iBin_probed);
        std::string expected_probing_finish_time_str =
            " => expected probing finish time " +
            highsTimeSecondToString(expected_probing_finish_time) + ")";
        std::string time_str = highsTimeSecondToString(tt);
        highsLogUser(options->log_options, HighsLogType::kInfo,
                     "   Considered %d / %d binaries; %d probed %s%s %s\n",
                     int(iBin), int(num_binary), int(iBin_probed),
                     rate_str.c_str(), expected_probing_finish_time_str.c_str(),
                     time_str.c_str());
        log_tt = tt;
        log_iBin_probed = iBin_probed;
      }
    };

    for (const auto& binvar : binaries) {
      // Count the binaries considered
      iBin++;

      HighsInt i = std::get<3>(binvar);
      if (cliquetable.getSubstitution(i) != nullptr || !domain.isBinary(i))
        continue;

      // Count the binaries probed
      iBin_probed++;

      // Check for timeout
      tt = this->timer->read();
      if (tt > options->time_limit) {
        highsLogUser(options->log_options, HighsLogType::kInfo,
                     "Time limit reached in probing: "
                     "consider not using probing by setting option "
                     "presolve_rule_off to 2^%-d = %d\n",
                     int(kPresolveRuleProbing),
                     int(std::pow(int(2), int(kPresolveRuleProbing))));
        return Result::kStopped;
      }

      // Possibly log probing
      probingLog();

      bool tightenLimits = (numProbed - oldNumProbed) >= 2500;

      // when a large percentage of columns have been deleted, stop this round
      // of probing
      // if (numDel > std::max(model->num_col_ * 0.2, 1000.)) break;
      if (!tightenLimits) {
        probingEarlyAbort =
            numDel >
            std::max(HighsInt{1000}, (model->num_row_ + model->num_col_) / 20);
      } else {
        probingEarlyAbort =
            numDel >
            std::min(HighsInt{1000}, (model->num_row_ + model->num_col_) / 20);
      }
      if (probingEarlyAbort) break;

      // break in case of too many new implications to not spent ages in
      // probing
      if (cliquetable.isFull() ||
          cliquetable.numCliques() - numCliquesStart >
              std::max(HighsInt{1000000}, 2 * numNonzeros()) ||
          implications.getNumImplications() - numImplicsStart >
              std::max(HighsInt{1000000}, 2 * numNonzeros()))
        break;

      // if (numProbed % 10 == 0)
      //   printf(
      //       "numprobed=%d  numDel=%d  newcliques=%d "
      //       "numNeighbourhoodQueries=%ld  "
      //       "splayContingent=%ld\n",
      //       numProbed, numDel, cliquetable.numCliques() - numCliquesStart,
      //       cliquetable.numNeighbourhoodQueries, splayContingent);
      if (cliquetable.numNeighbourhoodQueries > splayContingent) break;

      if (probingContingent - numProbed < 0) break;

      HighsInt numBoundChgs = 0;
      HighsInt numNewCliques = -cliquetable.numCliques();
      const bool probing_result = implications.runProbing(i, numBoundChgs);
      if (!probing_result) continue;
      probingContingent += numBoundChgs;
      numNewCliques += cliquetable.numCliques();
      numNewCliques = std::max(numNewCliques, HighsInt{0});
      while (domain.getChangedCols().size() != numChangedCols) {
        if (domain.isFixed(domain.getChangedCols()[numChangedCols++]))
          ++probingNumDelCol;
      }
      HighsInt newNumDel = calcNumDel();

      if (newNumDel > numDel) {
        probingContingent += numDel;
        if (!mipsolver->submip) {
          splayContingent += 100 * (newNumDel + numDelStart);
          splayContingent += 1000 * numNewCliques;
        }
        numDel = newNumDel;
        numFail = 0;
      } else if (mipsolver->submip || numNewCliques == 0) {
        splayContingent -= (tightenLimits ? 250 : 100) * numFail;
        ++numFail;
      } else {
        splayContingent += 1000 * numNewCliques;
        numFail = 0;
      }

      ++numProbed;
      numProbes[i] += 1;

      // Stop collecting lifting opportunities if maximum is reached
      if (numLiftOpps >= maxNumLiftOpps)
        implications.storeLiftingOpportunity = nullptr;

      if (domain.infeasible()) {
        mipsolver->profiling_->stop(kMipClockProbingPresolve);
        return Result::kPrimalInfeasible;
      }
    }

    // finalise probing
    HighsInt numVarsFixed = 0;
    HighsInt numBndsTightened = 0;
    HighsInt numVarsSubstituted = 0;
    HighsInt liftedNonzeros = 0;
    PRESOLVER_CHECKED_CALL(finaliseProbing(postsolve_stack, firstCall,
                                           numVarsFixed, numBndsTightened,
                                           numVarsSubstituted, liftedNonzeros));
    probingNumDelCol += numVarsSubstituted;

    highsLogDev(options->log_options, HighsLogType::kInfo,
                "%" HIGHSINT_FORMAT " probing evaluations: %" HIGHSINT_FORMAT
                " deleted rows, %" HIGHSINT_FORMAT
                " deleted "
                "columns, %" HIGHSINT_FORMAT " lifted nonzeros\n",
                numProbed - oldNumProbed, numDeletedRows, numDeletedCols,
                liftedNonzeros);

    // lifting for probing
    if (mipsolver->options_mip_->mip_lifting_for_probing != -1) {
      // only perform lifting if probing did not modify the problem so far
      if (numDeletedRows == 0 && numDeletedCols == 0 && liftedNonzeros == 0)
        PRESOLVER_CHECKED_CALL(liftingForProbing(postsolve_stack));
      // clear lifting opportunities
      liftingOpportunities.clear();
      implications.storeLiftingOpportunity = nullptr;
    }
  }

  mipsolver->profiling_->stop(kMipClockProbingPresolve);
  return checkLimits(postsolve_stack);
}

Presolver::Result Presolver::liftingForProbing(
    PostsolveStack& postsolve_stack) {
  // this method implements lifting for probing as described by Achterberg et
  // al. (2019) Presolve Reductions in Mixed Integer Programming. INFORMS
  // Journal on Computing 32(2):473-506.
  HighsCliqueTable& cliquetable = mipsolver->mipdata_->cliquetable;
  const VariableDomain& domain = mipsolver->mipdata_->getDomain();

  // collect best lifting opportunity for each row in a vector
  typedef std::pair<HighsCliqueTable::CliqueVar, double> liftingvar;
  typedef std::tuple<HighsInt, std::vector<liftingvar>, double, HighsInt>
      liftingdata;
  std::vector<liftingdata> liftingtable;
  liftingtable.reserve(liftingOpportunities.size());

  // remember overall best score
  double bestscoretotal = -kHighsInf;

  // is lifting allowed to add non-zeros?
  const bool fillallowed = mipsolver->options_mip_->mip_lifting_for_probing > 0;

  // store clique variables and coefficients in a map
  auto comp = [](const HighsCliqueTable::CliqueVar& c1,
                 const HighsCliqueTable::CliqueVar& c2) {
    return c1.col < c2.col || (c1.col == c2.col && c1.val < c2.val);
  };
  std::map<HighsCliqueTable::CliqueVar, std::pair<double, HighsInt>,
           decltype(comp)>
      coefficients(comp);

  // consider lifting opportunities
  size_t numrowsremoved = 0;
  for (const auto& elm : liftingOpportunities) {
    // get row index and skip deleted rows; also skip complementarity
    // rows (belt for the storeLiftingOpportunity filter: lifting changes the
    // slack function, and the probing-redundancy removal below bypasses
    // checkRowRedundant's compl-row refusal)
    HighsInt row = elm.first;
    if (rowDeleted[row] || isComplRow(row)) continue;

    // do not add non-zeros to dense rows
    const bool dense =
        rowsize[row] >
        std::max(HighsInt{1000}, (model->num_col_ - numDeletedCols) / 20);

    // iterate over elements in hash tree
    const auto& htree = elm.second;
    bool isredundant = false;
    htree.for_each([&](const std::pair<HighsInt, HighsInt>& data, double coef) {
      HighsInt col = data.first;
      HighsInt val = data.second;
      HighsInt pos = findNonzero(row, col);
      isredundant = isredundant || htree.contains(std::make_pair(col, 1 - val));
      if (!dense && (fillallowed || pos != -1) && !colDeleted[col] &&
          !domain.isFixed(col))
        coefficients[HighsCliqueTable::CliqueVar{col, val}] = {coef, pos};
    });

    // remove redundant rows
    if (isredundant) {
      numrowsremoved++;
      postsolve_stack.redundantRow(row);
      removeRow(row);
      coefficients.clear();
      PRESOLVER_CHECKED_CALL(checkLimits(postsolve_stack));
      continue;
    }

    // skip rows with empty coefficient map
    if (coefficients.empty()) continue;

    // vector to hold best clique
    std::vector<liftingvar> bestclique;
    double bestscore = -kHighsInf;
    HighsInt bestnfill = 0;

    // lambda for computing coefficient difference
    auto computeCoeffDiff = [&](double newvalue, HighsInt nzpos) {
      return std::fabs(newvalue - (nzpos == -1 ? 0 : Avalue[nzpos]));
    };

    // store candidates in a vector
    std::vector<HighsCliqueTable::CliqueVar> candidates;
    candidates.reserve(coefficients.size());
    for (const auto& elm : coefficients) {
      candidates.push_back(elm.first);
      // initialize best clique
      double score = computeCoeffDiff(elm.second.first, elm.second.second);
      if (score > bestscore) {
        bestscore = score;
        bestnfill = elm.second.second == -1 ? 1 : 0;
        bestclique = {std::make_pair(elm.first, elm.second.first)};
      }
    }

    if (candidates.size() > 1) {
      // compute cliques
      auto cliques =
          cliquetable.computeMaximalCliques(candidates, primal_feastol);

      // identify clique with highest score
      for (const auto& clique : cliques) {
        HighsCDouble score = 0;
        HighsInt nfill = 0;
        for (const auto& cliquevar : clique) {
          score += computeCoeffDiff(coefficients[cliquevar].first,
                                    coefficients[cliquevar].second);
          if (coefficients[cliquevar].second == -1) nfill++;
        }
        if (score > bestscore) {
          bestscore = static_cast<double>(score);
          bestnfill = nfill;
          bestclique.clear();
          bestclique.reserve(clique.size());
          for (const auto& cliquevar : clique) {
            bestclique.emplace_back(cliquevar, coefficients[cliquevar].first);
          }
        }
      }
    }

    // store best clique
    liftingtable.emplace_back(row, bestclique, bestscore, bestnfill);
    bestscoretotal = std::max(bestscoretotal, bestscore);
    coefficients.clear();
  }

  // lambda for computing score
  auto computeOverallScore = [&](double score, HighsInt numelms,
                                 HighsInt numfillin) {
    const double weight = 0.5;
    return weight * (score / bestscoretotal) +
           (1 - weight) * static_cast<double>(numelms - numfillin) /
               static_cast<double>(numelms);
  };

  // sort according to score
  pdqsort(
      liftingtable.begin(), liftingtable.end(),
      [&](const liftingdata& opp1, const liftingdata& opp2) {
        double score1 = computeOverallScore(
            std::get<2>(opp1), static_cast<HighsInt>(std::get<1>(opp1).size()),
            std::get<3>(opp1));
        double score2 = computeOverallScore(
            std::get<2>(opp2), static_cast<HighsInt>(std::get<1>(opp2).size()),
            std::get<3>(opp2));
        return (score1 == score2 ? std::get<0>(opp1) < std::get<0>(opp2)
                                 : score1 > score2);
      });

  // perform actual lifting
  size_t nfill = 0;
  size_t nmod = 0;
  size_t numrowsmodified = 0;
  const size_t maxnfill = std::max(10 * liftingtable.size(),
                                   static_cast<size_t>(numNonzeros()) / 100);
  for (const auto& lifting : liftingtable) {
    // get clique
    HighsInt row = std::get<0>(lifting);
    const auto& bestclique = std::get<1>(lifting);

    // check against max. fill-in
    size_t newfill = static_cast<size_t>(std::get<3>(lifting));
    if (nfill + newfill > maxnfill) break;
    nfill += newfill;
    nmod += bestclique.size() - newfill;

    // update matrix
    HighsCDouble update = 0.0;
    for (const auto& elm : bestclique) {
      // get data
      const auto& cliquevar = std::get<0>(elm);
      const double& coeff = std::get<1>(elm);
      // add non-zero to matrix
      addToMatrix(row, cliquevar.col, coeff);
      // compute term to update left-hand / right-hand side
      if (cliquevar.val == 0) update += coeff;
    }

    // update left-hand / right-hand sides
    numrowsmodified++;
    if (model->row_lower_[row] != -kHighsInf)
      model->row_lower_[row] += static_cast<double>(update);
    if (model->row_upper_[row] != kHighsInf)
      model->row_upper_[row] += static_cast<double>(update);
  }

  highsLogDev(options->log_options, HighsLogType::kInfo,
              "Lifting for probing removed %d and modified %d row(s), added %d "
              "new and modified %d existing nonzero(s)\n",
              static_cast<int>(numrowsremoved),
              static_cast<int>(numrowsmodified), static_cast<int>(nfill),
              static_cast<int>(nmod));

  return Result::kOk;
}

Presolver::Result Presolver::applyConflictGraphSubstitutions(
    PostsolveStack& postsolve_stack, HighsInt& numDelCol,
    VariableDomain* domain) {
  // called
  // - by finaliseProbing with its domain, before the fixed columns are
  //   removed
  // - by the main presolve loop without a domain, for substitutions inherited
  //   by a sub-MIP or kept for a restart. the domain is neither set up for
  //   propagation there nor up to date with the model. fixed columns have
  //   been removed by the fast presolve loop, and skipping a substitution with
  //   a deleted column only loses a reduction, since no rows have been deleted
  //   relying on it
  // limits are not checked here, since in finaliseProbing rows have already
  // been deleted by the clique table, relying on all substitutions and fixings
  // being applied
  HighsCliqueTable& cliquetable = mipsolver->mipdata_->cliquetable;
  HighsImplications& implications = mipsolver->mipdata_->implications;

  if (domain != nullptr) {
    // a fixing of one column of a clique-table substitution fixes the other
    // one, so that it is not lost when the substitution is skipped
    cliquetable.fixSubstitutedCols(*domain);
    if (domain->infeasible()) return Result::kPrimalInfeasible;
  }

  for (const auto& substitution : implications.substitutions) {
    if (colDeleted[substitution.substcol] || colDeleted[substitution.staycol])
      continue;
    // in finaliseProbing, keep the fixing of a fixed substituted column, which
    // is removed by the fixed-column loop after the substitutions
    if (domain != nullptr && domain->isFixed(substitution.substcol)) continue;

    // Never substitute out a complementarity-pair column (same rule as
    // doubletonEq above).  HighsImplications records substcol = implcol for
    // ANY column fixed on both branches of a binary probe, so a continuous
    // lambda/slack member is a legal target here on any KKT model with an
    // integer leader column.  substitute() only ASSERTS this, which is a
    // no-op in Release: the member would be markColDeleted'd with no
    // complColFixValue entry, and shrinkProblem then drops the pair with no
    // verdict -- the complementarity constraint silently disappears and the
    // model is relaxed.  Unlike doubletonEq we cannot swap the roles here:
    // the affine direction is fixed by the recorded implication.
    if (isComplMember(substitution.substcol)) continue;

    ++numDelCol;

    postsolve_stack.doubletonEquation(
        -1, substitution.substcol, substitution.staycol, 1.0,
        -substitution.scale, substitution.offset,
        model->col_lower_[substitution.substcol],
        model->col_upper_[substitution.substcol], 0.0, false, false,
        PostsolveStack::RowType::kEq, HighsEmptySlice());
    markColDeleted(substitution.substcol);
    substitute(substitution.substcol, substitution.staycol, substitution.offset,
               substitution.scale);
  }

  implications.substitutions.clear();

  for (HighsCliqueTable::Substitution subst : cliquetable.getSubstitutions()) {
    if (colDeleted[subst.substcol] || colDeleted[subst.replace.col]) continue;
    if (domain != nullptr) {
      // fixSubstitutedCols (above) fixed both columns or none, so no fixing is
      // lost
      assert(domain->isFixed(subst.substcol) ==
             domain->isFixed(subst.replace.col));
      // fixed columns are removed after the substitutions
      if (domain->isFixed(subst.substcol)) continue;
    }

    // Same complementarity refusal as the implication loop above.
    if (isComplMember(subst.substcol)) continue;

    double scale;
    double offset;

    ++numDelCol;

    if (subst.replace.val == 0) {
      scale = -1.0;
      offset = 1.0;
    } else {
      scale = 1.0;
      offset = 0.0;
    }

    postsolve_stack.doubletonEquation(
        -1, subst.substcol, subst.replace.col, 1.0, -scale, offset,
        model->col_lower_[subst.substcol], model->col_upper_[subst.substcol],
        0.0, false, false, PostsolveStack::RowType::kEq,
        HighsEmptySlice());
    markColDeleted(subst.substcol);
    substitute(subst.substcol, subst.replace.col, offset, scale);
  }

  cliquetable.getSubstitutions().clear();

  return Result::kOk;
}

}  // namespace presolve
