/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of VariableDomain for the rows: row-bound changes, the scan of a
// row whose two sides both propagate, the anchored scans of long rows with
// their shadow check, and the test whether an upper-bound change makes a
// row infeasible.
#include <algorithm>
#include <atomic>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <queue>

#include "../extern/pdqsort/pdqsort.h"
#include "beers/util/env_flag.hpp"
#include "beers/bnb/PropagationPreTests.h"
#include "mip/HighsConflictPool.h"
#include "mip/HighsCutPool.h"
#include "beers/bnb/CutSafety.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/bnb/BranchAndBoundData.h"

using namespace beers::bnb;

double VariableDomain::doChangeRowBound(const HighsDomainChange& boundchg,
                                     bool complmarks) {
  // boundchg.column is a row index here.  Row-bound tightenings do not alter
  // column activities; they constrain the row and are flushed to the LP (and,
  // once wired, drive row -> column propagation).  We only record the change
  // and mark the row for flushing.
  const HighsInt row = boundchg.column;
  double oldbound;
  if (boundchg.boundtype == HighsBoundType::kLower) {
    oldbound = row_lower_[row];
    row_lower_[row] = boundchg.boundval;
  } else {
    oldbound = row_upper_[row];
    row_upper_[row] = boundchg.boundval;
  }
  if (oldbound != boundchg.boundval) {
    if (!changedrowsflags_[row]) {
      changedrowsflags_[row] = 1;
      changedrows_.push_back(row);
    }
    // A tightened row bound must be propagated to re-derive implied column
    // bounds.  Row activities are unchanged, so markPropagate's activity-based
    // heuristic may decline to queue it; force it onto the propagation queue.
    if (!propagateflags_[row]) {
      propagateflags_[row] = 1;
      propagateinds_.push_back(row);
    }
    if (complmarks) complQueue_.markRowPairsForRow(row);
  }
  return oldbound;
}

// A row whose two sides both propagate is scanned once.  The per-entry code of each side is that of
// propagateRowUpper / propagateRowLower; the sides read the same column
// bounds (deductions are applied after the scan), the capacity threshold is
// the same expression over the same entries in the same order, and the
// lower side's deductions are written behind the upper side's in entry
// order.  The output array, its counts and the threshold are therefore those
// of the two separate calls.  The separate calls remain for the shadow
// instruments (BEERS_PROP_ROW_SKIP_SHADOW, BEERS_PROP_FUSED_CAPACITY_SHADOW),
// which therefore also check this identity.

void VariableDomain::propagateRowBoth(
    const HighsInt* Rindex, const double* Rvalue, HighsInt Rlen, double Rupper,
    const HighsCDouble& minactivity, HighsInt ninfmin, double Rlower,
    const HighsCDouble& maxactivity, HighsInt ninfmax,
    HighsDomainChange* boundchgs, HighsInt& nup, HighsInt& nlo,
    double* capacity) const {
  assert(std::isfinite(double(minactivity)));
  assert(std::isfinite(double(maxactivity)));
  assert(ninfmin <= 1 && ninfmax <= 1);
  const double captol = mipsolver->mipdata_->feastol;
  const double feastol = mipsolver->mipdata_->feastol;
  double cap = -captol;
  assert(propRowSkipMode() == PropRowSkip::kOn);
  const bool skipup = ninfmin == 0;
  const bool skiplo = ninfmax == 0;
  const bool infskipup = ninfmin == 1;
  const bool infskiplo = ninfmax == 1;
  const double upslack = Rupper - double(minactivity);
  const double upmargin =
      kPropRowSkipRel * (std::fabs(Rupper) + std::fabs(double(minactivity)));
  const double loslack = double(maxactivity) - Rlower;
  const double lomargin =
      kPropRowSkipRel * (std::fabs(Rlower) + std::fabs(double(maxactivity)));
  const double skipeps = mipsolver->mipdata_->epsilon;
  HighsDomainChange* lobuf = boundchgs + Rlen;
  HighsInt nu = 0, nl = 0;
  for (HighsInt i = 0; i != Rlen; ++i) {
    const HighsInt col = Rindex[i];
    const double val = Rvalue[i];
    const double lb = col_lower_[col], ub = col_upper_[col];
    if (capacity && ub != lb) {
      const double threshold =
          std::fabs(val) *
          boundRange(ub, lb, captol, mipsolver->variableType(col));
      cap = std::max({cap, threshold, captol});
    }
    const bool integral = (skipup || skiplo) && mipsolver->isColIntegral(col);
    // upper side (propagateRowUpper's loop body)
    if (!(skipup && propRowEntryCannotTighten(val, lb, ub, integral, upslack,
                                              upmargin, skipeps))) {
      const HighsCDouble actcontribution = activityContributionMin(val, lb, ub);
      bool take = true;
      HighsCDouble minresact;
      if (ninfmin == 1) {
        if (actcontribution != -kHighsInf ||
            (infskipup && propRowInfEntryCannotTighten(
                              val > 0, Rupper, double(minactivity), val, lb,
                              ub, mipsolver->isColIntegral(col), feastol)))
          take = false;
        else
          minresact = minactivity;
      } else {
        minresact = minactivity - actcontribution;
      }
      if (take) {
        HighsCDouble boundVal = (Rupper - minresact) / val;
        if (!(std::fabs(double(boundVal) * kHighsTiny) > feastol)) {
          bool accept;
          if (val > 0) {
            double bound = adjustedUb(col, boundVal, accept);
            if (accept) boundchgs[nu++] = {bound, col, HighsBoundType::kUpper};
          } else {
            double bound = adjustedLb(col, boundVal, accept);
            if (accept) boundchgs[nu++] = {bound, col, HighsBoundType::kLower};
          }
        }
      }
    }
    // lower side (propagateRowLower's loop body)
    if (!(skiplo && propRowEntryCannotTighten(val, lb, ub, integral, loslack,
                                              lomargin, skipeps))) {
      const HighsCDouble actcontribution = activityContributionMax(val, lb, ub);
      bool take = true;
      HighsCDouble maxresact;
      if (ninfmax == 1) {
        if (actcontribution != kHighsInf ||
            (infskiplo && propRowInfEntryCannotTighten(
                              val < 0, Rlower, double(maxactivity), val, lb,
                              ub, mipsolver->isColIntegral(col), feastol)))
          take = false;
        else
          maxresact = maxactivity;
      } else {
        maxresact = maxactivity - actcontribution;
      }
      if (take) {
        HighsCDouble boundVal = (Rlower - maxresact) / val;
        if (!(std::fabs(double(boundVal) * kHighsTiny) > feastol)) {
          bool accept;
          if (val < 0) {
            double bound = adjustedUb(col, boundVal, accept);
            if (accept) lobuf[nl++] = {bound, col, HighsBoundType::kUpper};
          } else {
            double bound = adjustedLb(col, boundVal, accept);
            if (accept) lobuf[nl++] = {bound, col, HighsBoundType::kLower};
          }
        }
      }
    }
  }
  if (nl > 0 && nu != Rlen) std::copy(lobuf, lobuf + nl, boundchgs + nu);
  nup = nu;
  nlo = nl;
  if (capacity) *capacity = cap;
}

// BEERS_PROP_ROW_ANCHOR_SHADOW: every anchored lookup is compared with a full
// scan of its row (capacity threshold and the single infinite entry of each
// scanned side); counts printed at exit.  The lookup equals the full scan
// only while every bound write since the anchor went through the
// domain-change stack (doChangeBound), which is also what lets an anchor
// survive backtrack() to an empty stack.  Assert-enabled builds always
// check.
namespace {
struct PropRowAnchorShadow {
  bool on = false;
  std::atomic<int64_t> lookups{0}, mismatches{0};
  PropRowAnchorShadow()
      : on(beers::util::beers_env_on("BEERS_PROP_ROW_ANCHOR_SHADOW",
                                            false)) {}
  ~PropRowAnchorShadow() {
    if (!on) return;
    fprintf(stderr,
            "[prop-row-anchor-shadow] lookups %lld mismatches %lld\n",
            (long long)lookups.load(), (long long)mismatches.load());
  }
};
PropRowAnchorShadow& propRowAnchorShadow() {
  static PropRowAnchorShadow shadow;
  return shadow;
}
#ifdef NDEBUG
constexpr bool kAnchorAssert = false;
#else
constexpr bool kAnchorAssert = true;
#endif
}  // namespace

void VariableDomain::anchoredRowShadowCheck(HighsInt row, bool upscan,
                                         bool loscan, double cap,
                                         HighsInt ucol, HighsInt lcol) const {
  const double feastol = mipsolver->mipdata_->feastol;
  const HighsInt start = mipsolver->mipdata_->ARstart_[row];
  const HighsInt end = mipsolver->mipdata_->ARstart_[row + 1];
  double fullcap = -feastol;
  HighsInt nfu = 0, nfl = 0, fu = -1, fl = -1;
  for (HighsInt p = start; p != end; ++p) {
    const HighsInt col = mipsolver->mipdata_->ARindex_[p];
    const double val = mipsolver->mipdata_->ARvalue_[p];
    const double lb = col_lower_[col], ub = col_upper_[col];
    if (ub != lb)
      fullcap = std::max(
          {fullcap,
           std::fabs(val) * boundRange(ub, lb, feastol, variableType(col)),
           feastol});
    if (upscan && activityContributionMin(val, lb, ub) == -kHighsInf) {
      ++nfu;
      fu = col;
    }
    if (loscan && activityContributionMax(val, lb, ub) == kHighsInf) {
      ++nfl;
      fl = col;
    }
  }
  const bool same = fullcap == cap && (!upscan || (nfu == 1 && fu == ucol)) &&
                    (!loscan || (nfl == 1 && fl == lcol));
  PropRowAnchorShadow& shadow = propRowAnchorShadow();
  shadow.lookups.fetch_add(1, std::memory_order_relaxed);
  if (!same) shadow.mismatches.fetch_add(1, std::memory_order_relaxed);
  assert(same);
}

// Anchored scans of long model rows: see AnchoredRow in VariableDomain.h.
bool VariableDomain::anchoredRowScan(HighsInt row, bool propRowBoth,
                                  HighsDomainChange* boundchgs,
                                  HighsInt& nup, HighsInt& nlo) {
  const double feastol = mipsolver->mipdata_->feastol;
  const HighsInt minf = activitymininf_[row];
  const HighsInt maxf = activitymaxinf_[row];
  // propagate()'s side conditions; the renormalizations it performs in
  // between do not change the activities' values
  const bool doupper =
      row_upper_[row] != kHighsInf &&
      (maxf != 0 || activitymax_[row] > row_upper_[row] + feastol);
  const bool dolower =
      row_lower_[row] != -kHighsInf &&
      (minf != 0 || activitymin_[row] < row_lower_[row] - feastol);
  if (!doupper && !dolower) return false;
  const bool upscan = doupper && minf <= 1;
  const bool loscan = dolower && maxf <= 1;
  if ((upscan && minf == 0) || (loscan && maxf == 0)) return false;

  if (anchoredRowId_.size() != size_t(mipsolver->numRow())) {
    anchoredRowsClear();
    anchoredRowId_.assign(mipsolver->numRow(), -1);
    const auto& ARstart = mipsolver->mipdata_->ARstart_;
    for (HighsInt i = 0; i != mipsolver->numRow(); ++i)
      if (ARstart[i + 1] - ARstart[i] >= kAnchoredRowMinLen) {
        anchoredRowId_[i] = anchoredRows_.size();
        anchoredRows_.emplace_back();
      }
  }
  if (anchoredRowId_[row] < 0) return false;
  AnchoredRow& a = anchoredRows_[anchoredRowId_[row]];

  double cap;
  HighsInt ucol = -1, lcol = -1;
  double uval = 0.0, lval = 0.0;
  if (!anchoredRowLookup(row, a, upscan, loscan, cap, ucol, uval, lcol,
                         lval)) {
    anchoredRowRebuild(row, a);
    return false;
  }
  // BEERS_PROP_ROW_ANCHOR_SHADOW (and every assert-enabled build): check
  // the lookup against a full scan of the row.
  if (propRowAnchorShadow().on || kAnchorAssert)
    anchoredRowShadowCheck(row, upscan, loscan, cap, ucol, lcol);

  // the renormalizations propagate() performs on this row, in its order
  if (doupper && propRowBoth && minf <= 1) {
    activitymin_[row].renormalize();
    if (!(dolower && maxf <= 1)) activitymin_[row].renormalize();
  } else if (doupper) {
    activitymin_[row].renormalize();
  }
  if (dolower) activitymax_[row].renormalize();

  nup = upscan ? propagateRowUpper(&ucol, &uval, 1, row_upper_[row],
                                   activitymin_[row], minf, boundchgs)
               : 0;
  nlo = loscan ? propagateRowLower(&lcol, &lval, 1, row_lower_[row],
                                   activitymax_[row], maxf, boundchgs + nup)
               : 0;
  capacityThreshold_[row] = cap;
  return true;
}

bool VariableDomain::anchoredRowLookup(HighsInt row, const AnchoredRow& a,
                                    bool upscan, bool loscan, double& cap,
                                    HighsInt& ucol, double& uval,
                                    HighsInt& lcol, double& lval) const {
  const HighsInt T = domchgstack_.size();
  if (a.q < 0 || a.q > T) return false;
  const HighsInt len = mipsolver->mipdata_->ARstart_[row + 1] -
                       mipsolver->mipdata_->ARstart_[row];
  int64_t budget = len / 4;
  const double captol = mipsolver->mipdata_->feastol;
  const HighsLp& model = *mipsolver->model_;
  const HighsInt* Astart = model.a_matrix_.start_.data();
  const HighsInt* Aindex = model.a_matrix_.index_.data();
  const double* Avalue = model.a_matrix_.value_.data();
  cap = a.cap;
  bool mingone[2] = {false, false}, maxgone[2] = {false, false};
  HighsInt nu = 0, nl = 0;
  for (HighsInt k = a.q; k != T; ++k) {
    const HighsDomainChange& c = domchgstack_[k];
    if (c.isRow) continue;
    const HighsInt col = c.column;
    HighsInt p = Astart[col];
    const HighsInt pend = Astart[col + 1];
    budget -= 1 + (pend - p);
    if (budget < 0) return false;
    while (p != pend && Aindex[p] != row) ++p;
    if (p == pend) continue;
    if (col == a.witness) return false;
    const double val = Avalue[p];
    const double lb = col_lower_[col], ub = col_upper_[col];
    if (ub != lb)
      cap = std::max({cap,
                      std::fabs(val) * boundRange(ub, lb, captol,
                                                  variableType(col)),
                      captol});
    for (HighsInt b = 0; b != 2; ++b) {
      if (a.infmincol[b] == col) mingone[b] = true;
      if (a.infmaxcol[b] == col) maxgone[b] = true;
    }
    if (upscan && activityContributionMin(val, lb, ub) == -kHighsInf &&
        !(nu > 0 && ucol == col)) {
      ++nu;
      ucol = col;
      uval = val;
    }
    if (loscan && activityContributionMax(val, lb, ub) == kHighsInf &&
        !(nl > 0 && lcol == col)) {
      ++nl;
      lcol = col;
      lval = val;
    }
  }
  if (upscan) {
    if (a.ninfmin > 2) return false;
    for (HighsInt b = 0; b != a.ninfmin; ++b)
      if (!mingone[b]) {
        ++nu;
        ucol = a.infmincol[b];
        uval = a.infminval[b];
      }
    if (nu != 1) return false;
  }
  if (loscan) {
    if (a.ninfmax > 2) return false;
    for (HighsInt b = 0; b != a.ninfmax; ++b)
      if (!maxgone[b]) {
        ++nl;
        lcol = a.infmaxcol[b];
        lval = a.infmaxval[b];
      }
    if (nl != 1) return false;
  }
  return true;
}

void VariableDomain::anchoredRowRebuild(HighsInt row, AnchoredRow& a) {
  const HighsInt T = domchgstack_.size();
  const HighsInt start = mipsolver->mipdata_->ARstart_[row];
  const HighsInt end = mipsolver->mipdata_->ARstart_[row + 1];
  // the anchor sits just below the last branching (a probe's tentative
  // change, a node's branching decision), unless the changes since then
  // exceed what a lookup may walk: then at the current state
  HighsInt q = branchPos_.empty() ? 0 : branchPos_.back();
  if (T - q > (end - start) / 4) q = T;
  // column bounds at stack size q: the bound before the first change of
  // that side in stack[q, T)
  if (anchoredColSlot_.size() != size_t(mipsolver->numCol()))
    anchoredColSlot_.assign(mipsolver->numCol(), -1);
  anchoredOv_.clear();
  for (HighsInt k = q; k != T; ++k) {
    const HighsDomainChange& c = domchgstack_[k];
    if (c.isRow) continue;
    HighsInt& slot = anchoredColSlot_[c.column];
    if (slot < 0) {
      slot = anchoredOv_.size();
      anchoredOv_.push_back({c.column, col_lower_[c.column],
                             col_upper_[c.column], false, false});
    }
    AnchoredOverride& ov = anchoredOv_[slot];
    if (c.boundtype == HighsBoundType::kLower) {
      if (!ov.lbset) {
        ov.lb = prevboundval_[k].first;
        ov.lbset = true;
      }
    } else if (!ov.ubset) {
      ov.ub = prevboundval_[k].first;
      ov.ubset = true;
    }
  }
  const double captol = mipsolver->mipdata_->feastol;
  const HighsInt* ARindex = mipsolver->mipdata_->ARindex_.data();
  const double* ARvalue = mipsolver->mipdata_->ARvalue_.data();
  double cap = -captol;
  HighsInt witness = -1;
  a.ninfmin = 0;
  a.ninfmax = 0;
  for (HighsInt i = start; i != end; ++i) {
    const HighsInt col = ARindex[i];
    const double val = ARvalue[i];
    const HighsInt slot = anchoredColSlot_[col];
    const double lb = slot < 0 ? col_lower_[col] : anchoredOv_[slot].lb;
    const double ub = slot < 0 ? col_upper_[col] : anchoredOv_[slot].ub;
    if (ub != lb) {
      // recomputeCapacityThreshold's step; the witness is the entry that
      // last raised the maximum (the first unfixed entry raises it to at
      // least the floor)
      const double next = std::max(
          {cap, std::fabs(val) * boundRange(ub, lb, captol, variableType(col)),
           captol});
      if (next != cap) witness = col;
      cap = next;
    }
    if (activityContributionMin(val, lb, ub) == -kHighsInf) {
      if (a.ninfmin < 2) {
        a.infmincol[a.ninfmin] = col;
        a.infminval[a.ninfmin] = val;
      }
      a.ninfmin = std::min<HighsInt>(a.ninfmin + 1, 3);
    }
    if (activityContributionMax(val, lb, ub) == kHighsInf) {
      if (a.ninfmax < 2) {
        a.infmaxcol[a.ninfmax] = col;
        a.infmaxval[a.ninfmax] = val;
      }
      a.ninfmax = std::min<HighsInt>(a.ninfmax + 1, 3);
    }
  }
  for (const AnchoredOverride& ov : anchoredOv_) anchoredColSlot_[ov.col] = -1;
  for (HighsInt b = a.ninfmin; b < 2; ++b) a.infmincol[b] = -1;
  for (HighsInt b = a.ninfmax; b < 2; ++b) a.infmaxcol[b] = -1;
  a.q = q;
  a.cap = cap;
  a.witness = witness;
  anchoredMaxQ_ = std::max(anchoredMaxQ_, q);
}

bool VariableDomain::upperBoundChangeInfeasible(HighsInt col,
                                             double newub) const {
  const HighsLp& mip = *mipsolver->model_;
  const double oldub = col_upper_[col];
  if (newub >= oldub) return false;
  const double feastol = mipsolver->mipdata_->feastol;
  for (HighsInt i = mip.a_matrix_.start_[col];
       i != mip.a_matrix_.start_[col + 1]; ++i) {
    const HighsInt row = mip.a_matrix_.index_[i];
    const double val = mip.a_matrix_.value_[i];
    if (val > 0) {
      if (mip.row_lower_[row] == -kHighsInf) continue;
      HighsInt ninf = activitymaxinf_[row];
      const HighsCDouble act =
          activitymax_[row] + computeDelta(val, oldub, newub, kHighsInf, ninf);
      if (ninf == 0 && mip.row_lower_[row] - act > feastol) return true;
    } else {
      if (mip.row_upper_[row] == kHighsInf) continue;
      HighsInt ninf = activitymininf_[row];
      const HighsCDouble act =
          activitymin_[row] + computeDelta(val, oldub, newub, kHighsInf, ninf);
      if (ninf == 0 && act - mip.row_upper_[row] > feastol) return true;
    }
  }
  return false;
}
