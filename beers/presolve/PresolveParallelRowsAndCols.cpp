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
// Members of Presolver: the detection of parallel rows and columns, with its
// per-call statistics (BEERS_PRC_STATS).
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

namespace {
// Per-call anatomy of detectParallelRowsAndCols (env BEERS_PRC_STATS): where the
// time goes (column side vs row side vs the two hash-build passes), how large
// the hash buckets get, how many candidate pairs are actually compared, and how
// many of those comparisons are refused up front by a guard rather than by a
// genuine parallelism failure.
struct ParallelRCStats {
  bool enabled = beers::util::beers_env_on("BEERS_PRC_STATS", false);
  int calls = 0;
  // per-call fields, reset in start()
  double t0 = 0.0, tHash = 0.0, tCol = 0.0, tRow = 0.0;
  double tAlloc = 0.0, tPass1 = 0.0, tPass2 = 0.0, tPow = 0.0;
  int64_t colsSeen = 0, colCands = 0, colBucketMax = 0, colRefusedMember = 0,
          colRefusedSize = 0, colParallelChecks = 0, colFindNz = 0,
          colSuccess = 0, colMemberSkipped = 0;
  int64_t rowsSeen = 0, rowCands = 0, rowBucketMax = 0, rowRefusedSize = 0,
          rowParallelChecks = 0, rowFindNz = 0, rowSuccess = 0,
          rowMemberSkipped = 0;
  int64_t rowRefusedSingletonRule = 0, rowRefusedLpBasis = 0,
          rowPureSingleton = 0, rowMaxBucketCore = -1;
  // Change witness vs the previous call on the SAME Presolver object: the
  // hashes are a pure function of the row/column's own nonzeros (plus the
  // singleton status of the columns it meets), so comparing them against the
  // previous call's is an exact test of "did this row/column change".
  const void* owner = nullptr;
  int64_t prevNumRow = -1, prevNumCol = -1;
  std::vector<std::uint64_t> prevRowHash, prevColHash;
  bool haveWitness = false;
  int64_t rowsCmp = 0, rowsSame = 0, colsCmp = 0, colsSame = 0;
  int64_t nnzTotal = 0, nnzChangedRows = 0, nnzComplRow = 0, nnzMemberCol = 0;
  // reductions achieved by the whole call (not just bucket merges)
  int64_t delRowsCall = 0, delColsCall = 0;
  double now() const {
    return std::chrono::duration<double>(
               std::chrono::steady_clock::now().time_since_epoch())
        .count();
  }
  void start() {
    if (!enabled) return;
    ++calls;
    tHash = tCol = tRow = tAlloc = tPass1 = tPass2 = tPow = 0.0;
    colsSeen = colCands = colBucketMax = colRefusedMember = colRefusedSize =
        colParallelChecks = colFindNz = colSuccess = colMemberSkipped = 0;
    rowsSeen = rowCands = rowBucketMax = rowRefusedSize = rowParallelChecks =
        rowFindNz = rowSuccess = rowMemberSkipped = 0;
    rowRefusedSingletonRule = rowRefusedLpBasis = rowPureSingleton = 0;
    rowMaxBucketCore = -1;
    rowsCmp = rowsSame = colsCmp = colsSame = 0;
    nnzTotal = nnzChangedRows = nnzComplRow = nnzMemberCol = 0;
    delRowsCall = delColsCall = 0;
    haveWitness = false;
    t0 = now();
  }
  void report(int64_t numCol, int64_t numRow) const {
    if (!enabled) return;
    fprintf(stderr,
            "[prc #%d] hash %.3fs (alloc %.3fs, pass1 %.3fs, pow %.3fs, "
            "pass2 %.3fs) | "
            "cols %.3fs | rows %.3fs\n"
            "[prc #%d]  COL live %lld (member-skipped %lld) cands %lld "
            "(max bucket %lld, mean %.2f) refused: member %lld size %lld | "
            "parallel-checks %lld findNz %lld | reductions %lld\n"
            "[prc #%d]  ROW live %lld (member-skipped %lld, pure-singleton "
            "%lld) cands %lld (max bucket %lld [core %lld], mean %.2f) "
            "refused: size %lld singleton-rule %lld lp-basis %lld | "
            "parallel-checks %lld findNz %lld | reductions %lld\n",
            calls, tHash, tAlloc, tPass1, tPow, tPass2, tCol, tRow, calls,
            (long long)colsSeen,
            (long long)colMemberSkipped, (long long)colCands,
            (long long)colBucketMax,
            colsSeen ? (double)colCands / (double)colsSeen : 0.0,
            (long long)colRefusedMember, (long long)colRefusedSize,
            (long long)colParallelChecks, (long long)colFindNz,
            (long long)colSuccess, calls, (long long)rowsSeen,
            (long long)rowMemberSkipped, (long long)rowPureSingleton,
            (long long)rowCands, (long long)rowBucketMax,
            (long long)rowMaxBucketCore,
            rowsSeen ? (double)rowCands / (double)rowsSeen : 0.0,
            (long long)rowRefusedSize, (long long)rowRefusedSingletonRule,
            (long long)rowRefusedLpBasis, (long long)rowParallelChecks,
            (long long)rowFindNz, (long long)rowSuccess);
    fprintf(stderr,
            "[prc #%d]  CHANGE nnz %lld (compl-row %lld, member-col %lld) | "
            "witness %s rows %lld/%lld unchanged, cols %lld/%lld unchanged, "
            "nnz in changed rows %lld | call deletions: rows %lld cols %lld\n",
            calls, (long long)nnzTotal, (long long)nnzComplRow,
            (long long)nnzMemberCol, haveWitness ? "yes" : "no",
            (long long)rowsSame, (long long)rowsCmp, (long long)colsSame,
            (long long)colsCmp, (long long)nnzChangedRows,
            (long long)delRowsCall, (long long)delColsCall);
    (void)numCol;
    (void)numRow;
  }
};
ParallelRCStats prcStats;
}  // namespace

Presolver::Result Presolver::detectParallelRowsAndCols(
    PostsolveStack& postsolve_stack) {
  ComplTimeScope complTimeScope(complTiming.parallelRC);
  prcStats.start();
  assert(analysis_.allow_rule_[kPresolveRuleParallelRowsAndCols]);
  const bool logging_on = analysis_.logging_on_;
  if (logging_on)
    analysis_.startPresolveRuleLog(kPresolveRuleParallelRowsAndCols);

  std::vector<std::uint64_t> rowHashes;
  std::vector<std::uint64_t> colHashes;
  std::vector<std::pair<double, HighsInt>> rowMax(rowsize.size());
  std::vector<std::pair<double, HighsInt>> colMax(colsize.size());

  HighsHashTable<HighsInt, HighsInt> numRowSingletons;

  HighsInt nnz = Avalue.size();
  rowHashes.assign(rowsize.begin(), rowsize.end());
  colHashes.assign(colsize.begin(), colsize.end());

  if (prcStats.enabled) prcStats.tAlloc = prcStats.now() - prcStats.t0;

  // Complementarity-pair member columns are pre-filtered out of the column
  // buckets below, so their colMax scale and their column hash are never read
  // and need not be built.  Hoist the "are there any pairs at all" test out of
  // the two per-nonzero loops; without complementarity this is a constant
  // false and the loops are unchanged.
  const bool haveComplCols = !colComplMember.empty();
  auto colHashDead = [&](HighsInt col) {
    return haveComplCols && colComplMember[col];
  };

  // Step 1: Determine scales for rows and columns and remove column singletons
  // from the initial row hashes which are initialized with the row sizes
  for (HighsInt i = 0; i != nnz; ++i) {
    if (Avalue[i] == 0.0) continue;
    assert(!colDeleted[Acol[i]]);
    if (colsize[Acol[i]] == 1) {
      colMax[Acol[i]].first = Avalue[i];
      --rowHashes[Arow[i]];
      numRowSingletons[Arow[i]] += 1;
      continue;
    }
    double absVal = std::abs(Avalue[i]);
    double absRowMax = std::abs(rowMax[Arow[i]].first);

    // among the largest values which are equal in tolerance
    // we use the nonzero with the smallest row/column index for the column/row
    // scale so that we ensure that duplicate rows/columns are scaled to have
    // the same sign
    if (absVal >= absRowMax - options->small_matrix_value) {
      // we are greater or equal with tolerances, check if we are either
      // strictly larger or equal with a smaller index and remember the signed
      // nonzero if one of those things is the case
      if (absVal > absRowMax + options->small_matrix_value ||
          Acol[i] < rowMax[Arow[i]].second) {
        rowMax[Arow[i]].first = Avalue[i];
        rowMax[Arow[i]].second = Acol[i];
      }
    }

    if (colHashDead(Acol[i])) continue;

    double absColMax = std::abs(colMax[Acol[i]].first);
    if (absVal >= absColMax - options->small_matrix_value) {
      if (absVal > absColMax + options->small_matrix_value ||
          Arow[i] < colMax[Acol[i]].second) {
        colMax[Acol[i]].first = Avalue[i];
        colMax[Acol[i]].second = Arow[i];
      }
    }
  }

  if (prcStats.enabled)
    prcStats.tPass1 = prcStats.now() - prcStats.t0 - prcStats.tAlloc;

  // Step 2: Compute hash values for rows and columns excluding singleton
  // columns.
  //
  // sparse_combine() spends a full modular exponentiation on deriving the
  // factor that belongs to the index it is given, ~15 modular multiplications,
  // and this loop calls it twice per nonzero -- which is where the hash build
  // spent nearly all of its time (0.67s of 0.71s per call on
  // neos-5114902-kasavu_50_50).  The factor depends on nothing but the index,
  // so derive it once per index into a grow-only cache and multiply with the
  // looked-up factor instead.  Bit for bit the same hashes; the whole matrix
  // scan drops from 2 * nnz exponentiations to max(numRow, numCol) of them,
  // and to none at all on the second and later calls.
  const double tPow0 = prcStats.enabled ? prcStats.now() : 0.0;
  const size_t numIndexPow =
      static_cast<size_t>(std::max(model->num_row_, model->num_col_));
  if (sparseIndexPow.size() < numIndexPow) {
    const size_t oldSize = sparseIndexPow.size();
    sparseIndexPow.resize(numIndexPow);
    for (size_t i = oldSize; i < numIndexPow; ++i)
      sparseIndexPow[i] = HighsHashHelpers::sparse_index_pow(
          static_cast<HighsInt>(i));
  }
  const std::uint64_t* indexPow = sparseIndexPow.data();
  if (prcStats.enabled) prcStats.tPow = prcStats.now() - tPow0;

  for (HighsInt i = 0; i != nnz; ++i) {
    if (Avalue[i] == 0.0) continue;
    assert(!rowDeleted[Arow[i]] && !colDeleted[Acol[i]]);
    if (colsize[Acol[i]] == 1) {
      colHashes[Acol[i]] = Arow[i];
    } else {
      // The row hash must see every non-singleton nonzero, including those in
      // member columns: only member COLUMNS are excluded from the buckets, the
      // rows they sit in are still candidates.
      HighsHashHelpers::sparse_combine_pow(
          rowHashes[Arow[i]], indexPow[Acol[i]],
          HighsHashHelpers::double_hash_code(Avalue[i] /
                                             rowMax[Arow[i]].first));
      // Same predicate as the colMax skip in step 1 -- it has to be, since
      // without that update colMax would still be zero here.
      if (colHashDead(Acol[i])) continue;
      HighsHashHelpers::sparse_combine_pow(
          colHashes[Acol[i]], indexPow[Arow[i]],
          HighsHashHelpers::double_hash_code(Avalue[i] /
                                             colMax[Acol[i]].first));
    }
  }

  // Step 3: Loop over the rows and columns and put them into buckets using the
  // computed hash values. Whenever a bucket already contains a row/column,
  // check if we can apply a (nearly) parallel row reduction or a
  // parallel/dominated column reduction.
  std::unordered_multimap<std::uint64_t, HighsInt> buckets;

  if (prcStats.enabled) {
    prcStats.tHash = prcStats.now() - prcStats.t0;
    prcStats.tPass2 =
        prcStats.tHash - prcStats.tAlloc - prcStats.tPass1 - prcStats.tPow;
    // Change witness: compare the freshly built hashes against those of the
    // previous call on this same object.  Not part of any timed region: the
    // origin is shifted by the time spent here.
    const double tw0 = prcStats.now();
    prcStats.delRowsCall = numDeletedRows;
    prcStats.delColsCall = numDeletedCols;
    for (HighsInt i = 0; i != nnz; ++i) {
      if (Avalue[i] == 0.0) continue;
      ++prcStats.nnzTotal;
      if (isComplRow(Arow[i])) ++prcStats.nnzComplRow;
      if (isComplMember(Acol[i])) ++prcStats.nnzMemberCol;
    }
    prcStats.haveWitness =
        prcStats.owner == static_cast<const void*>(this) &&
        prcStats.prevNumRow == model->num_row_ &&
        prcStats.prevNumCol == model->num_col_;
    if (prcStats.haveWitness) {
      for (HighsInt i = 0; i != model->num_row_; ++i) {
        if (rowDeleted[i]) continue;
        ++prcStats.rowsCmp;
        if (prcStats.prevRowHash[i] == rowHashes[i])
          ++prcStats.rowsSame;
        else
          prcStats.nnzChangedRows += rowsize[i];
      }
      for (HighsInt i = 0; i != model->num_col_; ++i) {
        if (colDeleted[i]) continue;
        ++prcStats.colsCmp;
        if (prcStats.prevColHash[i] == colHashes[i]) ++prcStats.colsSame;
      }
    }
    prcStats.owner = static_cast<const void*>(this);
    prcStats.prevNumRow = model->num_row_;
    prcStats.prevNumCol = model->num_col_;
    prcStats.prevRowHash = rowHashes;
    prcStats.prevColHash = colHashes;
    prcStats.t0 += prcStats.now() - tw0;
  }

  for (HighsInt i = 0; i != model->num_col_; ++i) {
    if (colDeleted[i]) continue;
    if (colsize[i] == 0) {
      PRESOLVER_CHECKED_CALL(colPresolve(postsolve_stack, i));
      continue;
    }
    if (prcStats.enabled) {
      ++prcStats.colsSeen;
      if (isComplMember(i)) ++prcStats.colMemberSkipped;
    }
    // A complementarity-pair member is refused by the guard inside the
    // candidate loop below no matter what it is paired with, so keep it out of
    // the buckets entirely -- as the row loop already does for
    // complementarity rows.  Every pair it could appear in, on either side,
    // ends at that guard, so no reduction changes; what goes away is one
    // hash-map insertion and one bucket scan per member column.  On KKT models
    // that is most of the column loop (1.08M of 1.50M live columns on
    // neos-5114902-kasavu_50_50).
    if (isComplMember(i)) continue;
    auto it = buckets.find(colHashes[i]);
    decltype(it) last = it;

    HighsInt delCol = -1;
    HighsInt parallelColCandidate = -2;
    int64_t bucketLen = 0;

    while (it != buckets.end() && it->first == colHashes[i]) {
      parallelColCandidate = it->second;
      last = it++;
      if (prcStats.enabled) {
        ++prcStats.colCands;
        ++bucketLen;
      }

      // we want to check if the columns are parallel, first rule out
      // hash collisions with different size columns
      if (colsize[i] != colsize[parallelColCandidate]) {
        if (prcStats.enabled) ++prcStats.colRefusedSize;
        continue;
      }
      // Skip if either column is a complementarity-pair member: merging would
      // eliminate one column and dominance fixing could remove its branchable
      // variable.  (Both sides are now pre-filtered above, so this is a
      // belt-and-braces check.)
      if (isComplMember(i) || isComplMember(parallelColCandidate)) {
        if (prcStats.enabled) ++prcStats.colRefusedMember;
        continue;
      }
      // The columns have the same length. Next we determine whether domination
      // is possible in one of the directions, and if it is we designate the
      // dominating column as column 2. The first thing we check is whether the
      // the objective value of one of the (scaled) columns is strictly better
      // then the objective value of the other column which rules out domination
      // in one direction.

      HighsInt col = -1;
      HighsInt duplicateCol = -1;
      double colScale;

      // helpers for checking dominance between parallel columns which is
      // possible for different cases of the variable types: if col can be
      // increased infinitely in which case duplicateCol can be fixed to its
      // lower bound. duplicateCol can be decreased infinitely in which case col
      // can be fixed to its upper bound. for both cases we exploit that the
      // column that remains unfixed can always compensate for the fixed column.
      // This only holds if the compensating column can compensate exactly for
      // feasible value of the fixed column. In the continuous case this
      // trivially holds. In the case where both variables are integer and the
      // scale is +- 1 this also holds trivially. If the scale is > 1 and both
      // variables are integer, this only holds in one direction. We can apply
      // the reduction due to the following reasoning: Applying the scale to
      // col, means we change its meaning and it is not an integer variable
      // anymore, but a variable that moves on multiples of 1/scale. As we have
      // taken care that the scale is >=1 and integral for two integer
      // variables, the scaled column can always exactly compensate for the
      // other column as it can move by 1/k with k being integer. Hence every
      // kth allowed value is integral and no integral value is skipped. If the
      // compensating column is integral
      bool checkColImplBounds = true;
      bool checkDuplicateColImplBounds = true;
      auto colUpperInf = [&]() {
        if (!checkColImplBounds) return false;
        if (mipsolver == nullptr) {
          // for LP we check strict redundancy of the bounds as otherwise dual
          // postsolve might fail when the bound is used in the optimal solution
          return colScale > 0 ? isUpperStrictlyImplied(col)
                              : isLowerStrictlyImplied(col);
        } else {
          // for MIP we do not need dual postsolve so the reduction is valid if
          // the bound is weakly redundant
          return colScale > 0 ? isUpperImpliedInRows(col)
                              : isLowerImpliedInRows(col);
        }
      };

      auto colLowerInf = [&]() {
        if (!checkColImplBounds) return false;
        if (mipsolver == nullptr) {
          return colScale > 0 ? isLowerStrictlyImplied(col)
                              : isUpperStrictlyImplied(col);
        } else {
          return colScale > 0 ? isLowerImpliedInRows(col)
                              : isUpperImpliedInRows(col);
        }
      };

      auto duplicateColUpperInf = [&]() {
        if (!checkDuplicateColImplBounds) return false;
        if (mipsolver == nullptr) {
          return isUpperStrictlyImplied(duplicateCol);
        } else {
          return isUpperImpliedInRows(duplicateCol);
        }
      };

      auto duplicateColLowerInf = [&]() {
        if (!checkDuplicateColImplBounds) return false;
        if (mipsolver == nullptr) {
          return isLowerStrictlyImplied(duplicateCol);
        } else {
          return isLowerImpliedInRows(duplicateCol);
        }
      };

      // Now check the if the variable types rule out domination in one
      // direction and already skip the column if that rules out domination in
      // both directions due to the previous check on the objective.
      if (model->integrality_[i] == HighsVarType::kInteger &&
          model->integrality_[parallelColCandidate] == HighsVarType::kInteger) {
        // both variables are integral, hence the scale must be integral
        // therefore first choose the smaller colMax value for col2, then check
        // integrality of colMax[col1] / colMax[col2].
        if (std::abs(colMax[i].first) <
            std::abs(colMax[parallelColCandidate].first)) {
          col = i;
          duplicateCol = parallelColCandidate;
        } else {
          col = parallelColCandidate;
          duplicateCol = i;
        }

        double scaleCand = colMax[duplicateCol].first / colMax[col].first;
        if (fractionality(scaleCand, &colScale) > options->small_matrix_value)
          continue;
        assert(std::abs(colScale) >= 1.0);

        // if the scale is larger than 1, duplicate column cannot compensate for
        // all values of scaled col due to integrality as the scaled column
        // moves on a grid of 1/scale.
        //
        // ToDo: Check whether this is too restrictive
        if (colScale != 1.0) checkDuplicateColImplBounds = false;
      } else if (model->integrality_[i] == HighsVarType::kInteger) {
        col = i;
        duplicateCol = parallelColCandidate;
        colScale = colMax[duplicateCol].first / colMax[col].first;

        // as col is integral and duplicateCol is not col cannot compensate for
        // duplicate col
        checkColImplBounds = false;
      } else {
        col = parallelColCandidate;
        duplicateCol = i;
        colScale = colMax[duplicateCol].first / colMax[col].first;

        // as col might be integral and duplicateCol is not integral. In that
        // case col cannot compensate for duplicate col
        checkColImplBounds =
            model->integrality_[parallelColCandidate] != HighsVarType::kInteger;
      }

      double objDiff = static_cast<double>(
          model->col_cost_[col] * static_cast<HighsCDouble>(colScale) -
          model->col_cost_[duplicateCol]);
      // if (std::abs(objDiff) > options->small_matrix_value) continue;
      constexpr HighsInt kMergeParallelCols = 0;
      constexpr HighsInt kDominanceColToUpper = 1;
      constexpr HighsInt kDominanceColToLower = 2;
      constexpr HighsInt kDominanceDuplicateColToUpper = 3;
      constexpr HighsInt kDominanceDuplicateColToLower = 4;

      HighsInt reductionCase = kMergeParallelCols;
      // now do the case distinctions for dominated columns
      // the cases are a lot simpler due to the helper functions
      // for checking the infinite bounds which automatically
      // incorporate the check for the variable types that allow domination.
      if (objDiff < -options->dual_feasibility_tolerance) {
        // scaled col is better than duplicate col
        if (colUpperInf() && model->col_lower_[duplicateCol] != -kHighsInf)
          reductionCase = kDominanceDuplicateColToLower;
        else if (duplicateColLowerInf() &&
                 (colScale < 0 || model->col_upper_[col] != kHighsInf) &&
                 (colScale > 0 || model->col_lower_[col] != -kHighsInf))
          reductionCase =
              colScale > 0 ? kDominanceColToUpper : kDominanceColToLower;
        else
          continue;
      } else if (objDiff > options->dual_feasibility_tolerance) {
        // duplicate col is better than scaled col
        if (colLowerInf() && model->col_upper_[duplicateCol] != kHighsInf)
          reductionCase = kDominanceDuplicateColToUpper;
        else if (duplicateColUpperInf() &&
                 (colScale < 0 || model->col_lower_[col] != -kHighsInf) &&
                 (colScale > 0 || model->col_upper_[col] != kHighsInf))
          reductionCase =
              colScale > 0 ? kDominanceColToLower : kDominanceColToUpper;
        else
          continue;
      } else {
        if (colUpperInf() && model->col_lower_[duplicateCol] != -kHighsInf)
          reductionCase = kDominanceDuplicateColToLower;
        else if (colLowerInf() && model->col_upper_[duplicateCol] != kHighsInf)
          reductionCase = kDominanceDuplicateColToUpper;
        else if (duplicateColUpperInf() &&
                 (colScale < 0 || model->col_lower_[col] != -kHighsInf) &&
                 (colScale > 0 || model->col_upper_[col] != kHighsInf))
          reductionCase =
              colScale > 0 ? kDominanceColToLower : kDominanceColToUpper;
        else if (duplicateColLowerInf() &&
                 (colScale < 0 || model->col_upper_[col] != kHighsInf) &&
                 (colScale > 0 || model->col_lower_[col] != -kHighsInf))
          reductionCase =
              colScale > 0 ? kDominanceColToUpper : kDominanceColToLower;
      }
      // The dominance cases keep only some optimal points; the capacity
      // guard (see capacityGuard()) keeps the merge only.
      if (reductionCase != kMergeParallelCols && capacityGuard()) continue;
      if (reductionCase == kMergeParallelCols) {
        const bool x_int = model->integrality_[col] == HighsVarType::kInteger;
        const bool y_int =
            model->integrality_[duplicateCol] == HighsVarType::kInteger;
        bool illegal_scale = true;
        if (x_int) {
          // The only possible reduction if the column parallelism check
          // succeeds is to merge the two columns into one. If one column is
          // integral this means we have restrictions on integers and need to
          // check additional conditions to allow the merging of two integer
          // columns, or a continuous column and an integer.
          if (model->integrality_[duplicateCol] != HighsVarType::kInteger) {
            assert(!y_int);
            // only one column is integral which cannot be duplicateCol due to
            // the way we assign the columns above
            //
            // Scale must not exceed 1/(y_u-y_l) in magnitude
            illegal_scale =
                std::abs(colScale * (model->col_upper_[duplicateCol] -
                                     model->col_lower_[duplicateCol])) <
                1.0 - primal_feastol;
          } else {
            // Both columns integer
            assert(x_int && y_int);
            // Scale must be integer and not exceed (x_u-x_l)+1 in magnitude
            const double scale_limit = model->col_upper_[col] -
                                       model->col_lower_[col] + 1 +
                                       primal_feastol;
            illegal_scale = std::fabs(colScale) > scale_limit;
          }
          if (illegal_scale) continue;
        } else {
          // Neither column integer: no problem with
          assert(!x_int && !y_int);
        }
      }

      bool parallel = true;
      // The values of duplicateCol that end up with the coefficients of col.  A
      // merge moves all of them; dominance moves one column to its bound and
      // the other the opposite way, at most as far as both ranges allow.
      const double range =
          reductionCase == kMergeParallelCols
              ? maxAbsColValue(duplicateCol)
              : std::min(model->col_upper_[duplicateCol] -
                             model->col_lower_[duplicateCol],
                         (model->col_upper_[col] - model->col_lower_[col]) /
                             std::abs(colScale));
      if (prcStats.enabled) ++prcStats.colParallelChecks;
      // now check whether the coefficients are actually parallel
      for (const HighsSliceNonzero& colNz : getColumnVector(col)) {
        if (prcStats.enabled) ++prcStats.colFindNz;
        HighsInt duplicateColRowPos = findNonzero(colNz.index(), duplicateCol);
        parallel = duplicateColRowPos != -1;
        if (!parallel) break;

        // the difference is lost, so the row must not feel it
        const double diff = static_cast<double>(
            Avalue[duplicateColRowPos] -
            static_cast<HighsCDouble>(colScale) * colNz.value());
        parallel = std::abs(diff) <= options->small_matrix_value &&
                   coefLossOf(diff, Avalue[duplicateColRowPos], range) <=
                       primal_feastol;
        if (!parallel) break;
      }

      if (!parallel) continue;

      // ParallelColAbsorb rounds its shift when both columns are integer.
      const bool bothIntegral =
          model->integrality_[col] == HighsVarType::kInteger &&
          model->integrality_[duplicateCol] == HighsVarType::kInteger;
      switch (reductionCase) {
        case kDominanceDuplicateColToLower:
          delCol = duplicateCol;
          if (colsize[duplicateCol] == 1) {
            HighsInt row = Arow[colhead[duplicateCol]];
            numRowSingletons[row] -= 1;
          }
          // Forward map for original-space points (see ParallelColAbsorb):
          // a user solution with the dominated column off its fixed bound
          // otherwise maps to an infeasible presolved point.
          postsolve_stack.parallelColAbsorb(col, duplicateCol, colScale,
                                            model->col_lower_[duplicateCol],
                                            bothIntegral);
          PRESOLVER_CHECKED_CALL(fixColToLower(postsolve_stack, duplicateCol));
          break;
        case kDominanceDuplicateColToUpper:
          delCol = duplicateCol;
          if (colsize[duplicateCol] == 1) {
            HighsInt row = Arow[colhead[duplicateCol]];
            numRowSingletons[row] -= 1;
          }
          postsolve_stack.parallelColAbsorb(col, duplicateCol, colScale,
                                            model->col_upper_[duplicateCol],
                                            bothIntegral);
          PRESOLVER_CHECKED_CALL(fixColToUpper(postsolve_stack, duplicateCol));
          break;
        case kDominanceColToLower:
          delCol = col;
          if (colsize[col] == 1) {
            HighsInt row = Arow[colhead[col]];
            numRowSingletons[row] -= 1;
          }
          postsolve_stack.parallelColAbsorb(duplicateCol, col, 1.0 / colScale,
                                            model->col_lower_[col],
                                            bothIntegral);
          PRESOLVER_CHECKED_CALL(fixColToLower(postsolve_stack, col));
          break;
        case kDominanceColToUpper:
          delCol = col;
          if (colsize[col] == 1) {
            HighsInt row = Arow[colhead[col]];
            numRowSingletons[row] -= 1;
          }
          postsolve_stack.parallelColAbsorb(duplicateCol, col, 1.0 / colScale,
                                            model->col_upper_[col],
                                            bothIntegral);
          PRESOLVER_CHECKED_CALL(fixColToUpper(postsolve_stack, col));
          break;
        case kMergeParallelCols:
          // Template-aware veto: skip exactly the merges remapSdTemplate's
          // rescue paths (pair rewrite / link merge) cannot undo -- see
          // sdTemplateVetoesMerge.  Skipping a reduction is always sound.
          if (sdTemplateVetoesMerge(postsolve_stack, col, duplicateCol,
                                    colScale))
            break;
          const bool ok_merge = postsolve_stack.duplicateColumn(
              colScale, model->col_lower_[col], model->col_upper_[col],
              model->col_lower_[duplicateCol], model->col_upper_[duplicateCol],
              col, duplicateCol,
              model->integrality_[col] == HighsVarType::kInteger,
              model->integrality_[duplicateCol] == HighsVarType::kInteger,
              options->mip_feasibility_tolerance);
          if (!ok_merge) {
            continue;
          }
          // When merging a continuous variable into an integer
          // variable, the integer will become continuous - since any
          // value in its range can be mapped back to an integer and a
          // continuous variable. Hence the number of integer
          // variables in the rows corresponding to the former integer
          // variable reduces.
          //
          // With the opposite - merging an integer variable into a
          // continuous variable - the retained variable is
          // continuous, so no action is required
          bool rowsizeIntReduction =
              model->integrality_[duplicateCol] != HighsVarType::kInteger &&
              model->integrality_[col] == HighsVarType::kInteger;
          if (rowsizeIntReduction)
            model->integrality_[col] = HighsVarType::kContinuous;

          // markChangedCol stamps the C5 column channel itself, so the
          // integrality change above needs no separate touchCol of the
          // redundancy memo.
          markChangedCol(col);
          if (colsize[duplicateCol] == 1) {
            HighsInt row = Arow[colhead[duplicateCol]];
            numRowSingletons[row] -= 1;
          }

          // compute bounds of merged variable
          double mergeLower = 0;
          double mergeUpper = 0;
          if (colScale > 0) {
            mergeLower = model->col_lower_[col] +
                         colScale * model->col_lower_[duplicateCol];
            mergeUpper = model->col_upper_[col] +
                         colScale * model->col_upper_[duplicateCol];
          } else {
            mergeLower = model->col_lower_[col] +
                         colScale * model->col_upper_[duplicateCol];
            mergeUpper = model->col_upper_[col] +
                         colScale * model->col_lower_[duplicateCol];
          }

          // change bounds
          PRESOLVER_CHECKED_CALL(changeColBounds(col, mergeLower, mergeUpper));

          // mark duplicate column as deleted
          markColDeleted(duplicateCol);
          // remove all nonzeros of duplicateCol
          for (HighsInt coliter = colhead[duplicateCol]; coliter != -1;) {
            assert(Acol[coliter] == duplicateCol);

            HighsInt colpos = coliter;
            HighsInt colrow = Arow[coliter];

            // if an integer column was merged into a continuous one make
            // sure to update the integral rowsize
            if (rowsizeIntReduction) rowsizeInteger[colrow] -= 1;

            coliter = Anext[coliter];

            unlink(colpos);

            reinsertEquation(colrow);
          }
          // set cost to zero
          model->col_cost_[duplicateCol] = 0;
          delCol = duplicateCol;

          // remove implied bounds, since they might in general not be valid
          // anymore
          resetColImpliedBounds(col);

          // if an implicit integer and an integer column were merged, check if
          // merged continuous column is implicit integer after merge
          if (rowsizeIntReduction && model->integrality_[duplicateCol] ==
                                         HighsVarType::kImplicitInteger) {
            StatusResult impliedInteger = isImpliedInteger(col);
            PRESOLVER_CHECKED_CALL(static_cast<Result>(impliedInteger));
            if (impliedInteger) convertImpliedInteger(col, -1, true);
          }
          break;
      }

      break;
    }

    if (prcStats.enabled)
      prcStats.colBucketMax = std::max(prcStats.colBucketMax, bucketLen);

    if (delCol != -1) {
      if (prcStats.enabled) ++prcStats.colSuccess;
      if (delCol != i) buckets.erase(last);

      // we could have new row singletons since a column was removed. Remove
      // those rows immediately
      PRESOLVER_CHECKED_CALL(checkLimits(postsolve_stack));
      PRESOLVER_CHECKED_CALL(removeRowSingletons(postsolve_stack));
    } else {
      buckets.emplace_hint(last, colHashes[i], i);
    }
  }

  buckets.clear();

  if (prcStats.enabled)
    prcStats.tCol = prcStats.now() - prcStats.t0 - prcStats.tHash;

  for (HighsInt i = 0; i != model->num_row_; ++i) {
    if (rowDeleted[i]) continue;
    // A complementarity row is branched on and must survive: keep it out of
    // the parallel-row buckets entirely, so it is neither merged into a
    // candidate nor used to modify one.  (A pair-aware merge of two exactly
    // parallel complementarity rows -- residuals coincide, so their duals
    // can be aggregated and one pair dropped -- would be a valid future
    // reduction, but requires merging the pairs as well.)
    if (isComplRow(i)) {
      if (prcStats.enabled) ++prcStats.rowMemberSkipped;
      continue;
    }
    if (rowsize[i] <= 1 || (rowsize[i] == 2 && isEquation(i))) {
      PRESOLVER_CHECKED_CALL(rowPresolve(postsolve_stack, i));
      continue;
    }
    auto getNumSingletons = [&](HighsInt row) {
      const HighsInt* numSingletonPtr = numRowSingletons.find(row);
      return (numSingletonPtr ? *numSingletonPtr : 0);
    };

    const HighsInt numSingleton = getNumSingletons(i);

    if (prcStats.enabled) {
      ++prcStats.rowsSeen;
      if (rowsize[i] - numSingleton == 0) ++prcStats.rowPureSingleton;
    }

    // A row whose nonzeros all sit in singleton columns can never take part in
    // a parallel-row reduction, so keep it out of the buckets entirely.
    // Proof, against the two guards below: the first requires the candidate to
    // have the same non-singleton size, i.e. also zero, so both rows have
    // numSingleton == rowsize >= 2 (rowsize <= 1 was handled above); the
    // second then hits the `numSingletonCandidate > 1 || numSingleton > 1`
    // branch, whose escape needs one of the two rows to have NO extra
    // singleton -- impossible here.  A candidate with a nonzero non-singleton
    // size is refused by the first guard.  So every pair involving such a row
    // is refused, and dropping them changes no reduction.
    //
    // This matters because these rows all hash to the same value: rowHashes is
    // seeded with rowsize and decremented once per singleton-column nonzero,
    // and only non-singleton nonzeros are mixed in, so a pure-singleton row
    // hashes to 0.  On KKT models they are numerous (25.9k on
    // neos-4722843-widden_50_50), and the resulting single bucket made the
    // scan quadratic: 336M candidate visits, 100% refused.
    if (rowsize[i] - numSingleton == 0) continue;

    auto it = buckets.find(rowHashes[i]);
    decltype(it) last = it;

#if !ENABLE_SPARSIFY_FOR_LP
    if (mipsolver == nullptr && options->lp_presolve_requires_basis_postsolve &&
        numSingleton != 0)
      continue;
#endif
    HighsInt delRow = -1;
    int64_t rowBucketLen = 0;
    if (it != buckets.end()) storeRow(i);
    while (it != buckets.end() && it->first == rowHashes[i]) {
      HighsInt parallelRowCand = it->second;
      last = it++;
      if (prcStats.enabled) {
        ++prcStats.rowCands;
        ++rowBucketLen;
      }

      // Capacity guard (see capacityGuard()): a restart presolve must not let
      // a cut row absorb or replace a model row, nor become an equation that
      // could then be added into a model row or make one dependent, because
      // the cut rows leave the model again at the end of the presolve.  The
      // surviving row of a pair is the candidate, so a cut-row candidate is
      // skipped; a cut row i may still tighten a model-row candidate.
      if (capacityGuard() && postsolve_stack.isCutRow(parallelRowCand))
        continue;

      // a candidate deleted since it entered the bucket is skipped
      if (rowDeleted[parallelRowCand]) continue;

      const HighsInt numSingletonCandidate = getNumSingletons(parallelRowCand);

#if !ENABLE_SPARSIFY_FOR_LP
      if (mipsolver == nullptr &&
          options->lp_presolve_requires_basis_postsolve &&
          numSingletonCandidate != 0) {
        if (prcStats.enabled) ++prcStats.rowRefusedLpBasis;
        continue;
      }
#endif
      if (rowsize[i] - numSingleton !=
          rowsize[parallelRowCand] - numSingletonCandidate) {
        if (prcStats.enabled) ++prcStats.rowRefusedSize;
        continue;
      }

      if (numSingletonCandidate > 1 || numSingleton > 1) {
        // we only handle the case where the rows have at most one extra
        // singleton except when one row has no extra singleton and is an
        // equation. In that case we sparsify the other row by adding the
        // equation and can subsequently solve it as an individual component as
        // it is a row which only contains singletons
        if ((numSingleton != 0 || !isEquation(i)) &&
            (numSingletonCandidate != 0 || !isEquation(parallelRowCand))) {
          if (prcStats.enabled) ++prcStats.rowRefusedSingletonRule;
          continue;
        }
      } else if (numSingletonCandidate != numSingleton) {
        // if only one of the two constraints has an extra singleton,
        // we require at least one of the constraints to be an equation
        // if that is the case we can add that equation to the other row
        // and will make it into either a row singleton or a doubleton equation
        // which is removed afterwards
        if (!isEquation(i) && !isEquation(parallelRowCand)) {
          if (prcStats.enabled) ++prcStats.rowRefusedSingletonRule;
          continue;
        }
      }

      double rowScale = rowMax[parallelRowCand].first / rowMax[i].first;
      // check parallel case
      bool parallel = true;
      double loss = 0.0;
      if (prcStats.enabled) ++prcStats.rowParallelChecks;
      for (const HighsSliceNonzero& rowNz : getStoredRow()) {
        if (colsize[rowNz.index()] == 1)  // skip singletons
          continue;
        if (prcStats.enabled) ++prcStats.rowFindNz;
        HighsInt nzPos = findNonzero(parallelRowCand, rowNz.index());
        parallel = nzPos != -1;
        if (!parallel) break;

        // one row stays, so the differences together must not move the
        // activity of either row beyond the tolerance
        const double diff = static_cast<double>(
            Avalue[nzPos] -
            static_cast<HighsCDouble>(rowScale) * rowNz.value());
        loss +=
            coefLossOf(diff, Avalue[nzPos], maxAbsColValue(rowNz.index()));
        parallel = std::abs(diff) <= options->small_matrix_value &&
                   loss <= primal_feastol * std::min(1.0, std::abs(rowScale));
        if (!parallel) break;
      }
      if (!parallel) continue;

      if (numSingleton == 0 && numSingletonCandidate == 0) {
        // remove the implied row dual bounds of both rows, since they might in
        // general not be valid anymore. this is done before the row dual
        // bounds are swapped below, while the dual activities are consistent:
        // the swap only accounts for the explicit row dual bounds, i.e.
        // unlinking row i must remove the contribution of its swapped explicit
        // bound, which is not the case if an implied bound of row i is tighter
        resetRowDualImpliedBounds(i);
        resetRowDualImpliedBounds(parallelRowCand);

        bool rowLowerTightened = false;
        bool rowUpperTightened = false;
        double newUpper;
        double newLower;
        if (rowScale > 0) {
          newUpper = model->row_upper_[i] * rowScale;
          newLower = model->row_lower_[i] * rowScale;
        } else {
          newLower = model->row_upper_[i] * rowScale;
          newUpper = model->row_lower_[i] * rowScale;
        }

        if (newUpper < model->row_upper_[parallelRowCand]) {
          if (newUpper < model->row_lower_[parallelRowCand] - primal_feastol)
            return Result::kPrimalInfeasible;

          if (newUpper < model->row_lower_[parallelRowCand])
            newUpper = model->row_lower_[parallelRowCand];

          if (newUpper < model->row_upper_[parallelRowCand]) {
            rowUpperTightened = true;
            if (rowScale > 0) {
              double tmp = rowDualLower[i] / rowScale;
              rowDualLower[i] = rowDualLower[parallelRowCand] * rowScale;
              rowDualLower[parallelRowCand] = tmp;
            } else {
              double tmp = rowDualUpper[i] / rowScale;
              rowDualUpper[i] = rowDualLower[parallelRowCand] * rowScale;
              rowDualLower[parallelRowCand] = tmp;
            }

            model->row_upper_[parallelRowCand] = newUpper;
          }
        }

        if (newLower > model->row_lower_[parallelRowCand]) {
          if (newLower > model->row_upper_[parallelRowCand] + primal_feastol)
            return Result::kPrimalInfeasible;

          if (newLower > model->row_upper_[parallelRowCand])
            newLower = model->row_upper_[parallelRowCand];

          if (newLower > model->row_lower_[parallelRowCand]) {
            // the rows lower bound is tightened
            // instead of updating the activities of dual constraints, we
            // can simply swap the bounds on the row duals. If the old
            // lower bound on the row dual was finite, the new row dual
            // lower bound is infinite as the new row lower bound must be
            // a finite value. This infinite contribution, was, however,
            // already counted from the parallel row. Therefore by
            // swapping the bounds unlinking the other row will not
            // decrease the infinity counter, but simply remove a bound
            // with zero contribution. For a negative scale we need to
            // swap with the negated upper bound of the row dual of row i.
            rowLowerTightened = true;
            if (rowScale > 0) {
              double tmp = rowDualUpper[i] / rowScale;
              rowDualUpper[i] = rowDualUpper[parallelRowCand] * rowScale;
              rowDualUpper[parallelRowCand] = tmp;
            } else {
              double tmp = rowDualLower[i] / rowScale;
              rowDualLower[i] = rowDualUpper[parallelRowCand] * rowScale;
              rowDualUpper[parallelRowCand] = tmp;
            }

            model->row_lower_[parallelRowCand] = newLower;
          }
        }

        postsolve_stack.duplicateRow(parallelRowCand, rowUpperTightened,
                                     rowLowerTightened, i, rowScale);
        delRow = i;
        markRowDeleted(i);
        for (HighsInt rowiter : rowpositions) unlink(rowiter);
        break;
      } else if (isEquation(i)) {
        // row i is equation and parallel (except for singletons)
        // add to the row parallelRowCand
        // printf(
        //    "nearly parallel case with %" HIGHSINT_FORMAT " singletons in eq
        //    row and %" HIGHSINT_FORMAT " " "singletons in other row(eq=%"
        //    HIGHSINT_FORMAT ")\n", numSingleton, numSingletonCandidate,
        //    model->row_lower_[parallelRowCand] ==
        //        model->row_upper_[parallelRowCand]);
        PRESOLVER_CHECKED_CALL(equalityRowAddition(
            postsolve_stack, i, parallelRowCand, -rowScale, getStoredRow()));
        delRow = parallelRowCand;
        // the row presolve of the changed row can change row i and the
        // stored row positions, stop scanning
        break;
      } else if (isEquation(parallelRowCand)) {
        // printf(
        //    "nearly parallel case with %" HIGHSINT_FORMAT " singletons in eq
        //    row and %" HIGHSINT_FORMAT " " "singletons in other inequality
        //    row\n", numSingletonCandidate, numSingleton);
        // the row parallelRowCand is an equation; add it to the other row
        PRESOLVER_CHECKED_CALL(equalityRowAddition(
            postsolve_stack, parallelRowCand, i,
            -rowMax[i].first / rowMax[parallelRowCand].first,
            getRowVector(parallelRowCand)));
        // row i has changed or has been deleted, stop scanning
        delRow = i;
        break;
      } else {
        assert(numSingleton == 1);
        assert(numSingletonCandidate == 1);

        double rowUpper;
        double rowLower;
        if (rowScale > 0) {
          rowUpper = model->row_upper_[i] * rowScale;
          rowLower = model->row_lower_[i] * rowScale;
        } else {
          rowLower = model->row_upper_[i] * rowScale;
          rowUpper = model->row_lower_[i] * rowScale;
        }
        // todo: two inequalities with one singleton. check whether the rows can
        // be converted to equations by introducing a shared slack variable
        // which is the case if the singletons have similar properties
        // (objective sign, bounds, scaled coefficient) and the scaled right
        // hand sides match. Then the case reduces to adding one equation to the
        // other and substituting one of the singletons due to the resulting
        // doubleton equation.
        //        printf("todo, two inequalities with one additional
        //        singleton\n");
        (void)rowLower;
        (void)rowUpper;
      }
    }

    if (prcStats.enabled && rowBucketLen > prcStats.rowBucketMax) {
      prcStats.rowBucketMax = rowBucketLen;
      prcStats.rowMaxBucketCore = rowsize[i] - numSingleton;
    }

    if (delRow != -1) {
      if (prcStats.enabled) ++prcStats.rowSuccess;
      if (delRow != i) buckets.erase(last);

      PRESOLVER_CHECKED_CALL(checkLimits(postsolve_stack));
    } else
      buckets.emplace_hint(last, rowHashes[i], i);
  }

  if (prcStats.enabled) {
    prcStats.tRow = prcStats.now() - prcStats.t0 - prcStats.tHash -
                    prcStats.tCol;
    prcStats.delRowsCall = numDeletedRows - prcStats.delRowsCall;
    prcStats.delColsCall = numDeletedCols - prcStats.delColsCall;
    prcStats.report(model->num_col_, model->num_row_);
  }

  analysis_.logging_on_ = logging_on;
  if (logging_on)
    analysis_.stopPresolveRuleLog(kPresolveRuleParallelRowsAndCols);

  return Result::kOk;
}

template <typename RowStorageFormat>
Presolver::Result Presolver::equalityRowAddition(
    PostsolveStack& postsolve_stack, HighsInt stayrow, HighsInt removerow,
    double scale, const HighsMatrixSlice<RowStorageFormat>& rowvector) {
  // extract non-zero positions
  std::vector<HighsInt> stay_rowpositions;
  getRowPositions(stayrow, stay_rowpositions);

  // update postsolve information
  postsolve_stack.equalityRowAddition(removerow, stayrow, scale, rowvector);

  // iterate over non-zero positions instead of iterating over the
  // HighsMatrixSlice because the latter contains pointers to Acol and Avalue
  // that may be invalidated if these vectors are reallocated
  // (see std::vector::push_back performed in Presolver::addToMatrix).
  for (HighsInt rowiter : stay_rowpositions) {
    HighsInt pos = findNonzero(removerow, Acol[rowiter]);
    if (pos != -1)
      unlink(pos);  // all common nonzeros are cancelled, as the rows are
                    // parallel
    else            // might introduce a singleton
      addToMatrix(removerow, Acol[rowiter], scale * Avalue[rowiter]);
  }

  if (model->row_upper_[removerow] != kHighsInf)
    model->row_upper_[removerow] = static_cast<double>(
        model->row_upper_[removerow] +
        static_cast<HighsCDouble>(scale) * model->row_upper_[stayrow]);
  if (model->row_lower_[removerow] != -kHighsInf)
    model->row_lower_[removerow] = static_cast<double>(
        model->row_lower_[removerow] +
        static_cast<HighsCDouble>(scale) * model->row_upper_[stayrow]);

  // the addition changes the size of removerow, so an equation must be
  // re-keyed in the size-ordered equation set; otherwise the next
  // removeDoubletonEquations finds a stale size
  reinsertEquation(removerow);

  // row is now a singleton row, doubleton equation, or a row
  // that contains only singletons and we let the normal row presolve
  // handle the cases
  PRESOLVER_CHECKED_CALL(rowPresolve(postsolve_stack, removerow));
  return Result::kOk;
}

}  // namespace presolve
