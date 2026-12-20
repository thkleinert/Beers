/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of LpRelaxation written for Beers: the face-canonical point
// of the optimal face (the branching-point strategy's face LPs).  The members
// of HiGHS origin are in beers/bnb/LpRelaxation.cpp.
#include "beers/bnb/LpRelaxation.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <thread>

#include "beers/util/det_effort.hpp"
#include "beers/util/feature_controls.h"
#include "beers/util/env_flag.hpp"
#include "beers/lp_iface/LpRequestDump.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "lp_data/HighsSolve.h"
#include "mip/HighsCutPool.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/TreeWorker.h"
#include "mip/HighsPseudocost.h"
#include "mip/MipTimer.h"
#include "parallel/HighsParallel.h"
#include "simplex/SimplexConst.h"
#include "util/HighsCDouble.h"
#include "beers/util/CondVarWait.h"
#include "util/HighsHash.h"

bool LpRelaxation::faceCanonicalPoint(const std::vector<double>& cost,
                                           double dtol,
                                           HighsInt iteration_limit,
                                           std::vector<double>& out,
                                           FaceCanonStats& stats,
                                           HighsInt depth) {
  ++stats.calls;
  const LpSolveResult& r = lp_object_.lastResult();
  if (r.status != LpStatus::kOptimal || !lpsolver.primalValuesValid() ||
      !lpsolver.dualValuesValid() || !lpsolver.basisValid()) {
    ++stats.fail_status;
    return false;
  }
  const auto t0 = std::chrono::steady_clock::now();
  const HighsInt ncol = lpsolver.getNumCol(), nrow = lpsolver.getNumRow();
  if ((HighsInt)cost.size() != ncol) return false;
  const std::vector<double>& x = colValues();
  const std::vector<double>& cd = colDuals();
  const std::vector<double>& rv = rowValues();
  const std::vector<double>& rd = rowDuals();
  const HighsInt nmodelcol = mipsolver.numCol();
  const ModelView m = getModelView();

  // Face bounds: the node LP's bounds, with every column of nonzero reduced
  // cost (and every integer column) fixed at its value and every row of
  // nonzero dual fixed at its activity.
  std::vector<double>& cl = face_.col_lower;
  std::vector<double>& cu = face_.col_upper;
  std::vector<double>& rl = face_.row_lower;
  std::vector<double>& ru = face_.row_upper;
  cl.assign(m.col_lower, m.col_lower + ncol);
  cu.assign(m.col_upper, m.col_upper + ncol);
  rl.assign(m.row_lower, m.row_lower + nrow);
  ru.assign(m.row_upper, m.row_upper + nrow);
  double obj0 = 0.0;
  // dd_nonbasic is printed by BEERS_FACE_CANON_STATS only: the per-column
  // basis-status query runs only then.
  const bool count_dd = faceLaneEnv().stats;
  for (HighsInt j = 0; j < ncol; ++j) {
    obj0 += m.col_cost[j] * x[j];
    const bool fix = std::fabs(cd[j]) > dtol ||
                     (j < nmodelcol && mipsolver.isColIntegral(j));
    if (fix && cl[j] < cu[j]) {
      const double v = std::max(cl[j], std::min(cu[j], x[j]));
      cl[j] = v;
      cu[j] = v;
    } else if (count_dd && !fix && cl[j] < cu[j] &&
               colBasisStatus(j) != LpBasisStatus::kBasic) {
      ++stats.dd_nonbasic;  // dual-degenerate nonbasic: the face extends here
    }
  }
  for (HighsInt i = 0; i < nrow; ++i) {
    if (!(std::fabs(rd[i]) > dtol)) continue;
    const double v = std::max(rl[i], std::min(ru[i], rv[i]));
    rl[i] = v;
    ru[i] = v;
  }
  const bool lane_stats = faceLaneEnv().stats;
  if (lane_stats) {
    // Lane anatomy: path delta (node bounds that moved since the previous
    // call) and fix-status flips of columns / rows.
    const bool have = face_.prev_lo.size() == (size_t)ncol &&
                      face_.prev_rfix.size() == (size_t)nrow;
    face_.prev_lo.resize(ncol);
    face_.prev_up.resize(ncol);
    face_.prev_fix.resize(ncol);
    face_.prev_rfix.resize(nrow);
    for (HighsInt j = 0; j < ncol; ++j) {
      const uint8_t f = cl[j] == cu[j] && m.col_lower[j] < m.col_upper[j];
      if (have) {
        stats.path_cols += m.col_lower[j] != face_.prev_lo[j] ||
                           m.col_upper[j] != face_.prev_up[j];
        stats.fix_flips += f != face_.prev_fix[j];
      }
      face_.prev_lo[j] = m.col_lower[j];
      face_.prev_up[j] = m.col_upper[j];
      face_.prev_fix[j] = f;
    }
    for (HighsInt i = 0; i < nrow; ++i) {
      const uint8_t f = std::fabs(rd[i]) > dtol;
      if (have) stats.row_fix_flips += f != face_.prev_rfix[i];
      face_.prev_rfix[i] = f;
    }
    stats.t_bounds += std::chrono::duration<double>(
                          std::chrono::steady_clock::now() - t0)
                          .count();
  }

  // Persistent face LP on its own solver object (the engine the
  // options select, BeersObjectLp::setUpRouted): rebuilt from the node LP (with the node
  // basis as its start) only when the LP's rows change or its previous solve was not Optimal; otherwise only the
  // bounds that moved are sent and the previous face optimum's basis --
  // dual feasible for the unchanged cost on every column it kept fixed --
  // starts the solve.
  if (!face_.lp) {
    std::unique_ptr<BeersObjectLp> lane(new BeersObjectLp());
    lane->setUpRouted(*mipsolver.options_mip_);
    LpSettings settings;
    settings.output = LpToggle::kOff;
    settings.presolve = LpToggle::kOff;
    settings.threads = LpThreads::kSerial;
    settings.iteration_limit = 20000;
    settings.random_seed = 0;
    if (lane->configure(settings) == LpReturn::kError) {
      ++stats.fail_status;
      return false;
    }
    face_.lp = std::move(lane);
    if (work_tally_) face_.lp->setWorkAccount(&work_tally_->face);
  }
  return faceCanonicalLane(cost, obj0, m.col_cost, iteration_limit, out, stats,
                           t0, depth);
}

const LpRelaxation::FaceLaneEnv& LpRelaxation::faceLaneEnv() {
  static const FaceLaneEnv env = [] {
    FaceLaneEnv f;
    f.stats = ::beers::util::beers_env_on("BEERS_FACE_CANON_STATS", false);
    return f;
  }();
  return env;
}

// A face solve whose node is not one level below the previous face solve's
// node: a backtrack or a queue pop.
bool LpRelaxation::faceJump(HighsInt depth) const {
  return depth >= 0 && face_.prev_depth >= 0 && depth != face_.prev_depth + 1;
}

// A dive whose face moved as much as after a jump: bound edits on more than
// a quarter of the columns and rows, the cleanup lane's own full-edit
// threshold.
bool LpRelaxation::faceMoved(HighsInt num_edits, HighsInt ncol,
                                  HighsInt nrow) {
  return 4 * (int64_t)num_edits > (int64_t)ncol + nrow;
}

// The face LP solve of faceCanonicalPoint: the face bounds already sit in
// face_.col_lower / ... ; the lane LP receives only the entries that changed
// since its previous solve, or the whole LP on a rebuild with the node basis
// as its start.  Every solve carries the MIP's remaining time and, when this
// relaxation has one, its remaining work deadline; kLpHintBilevelCleanup
// lets a simplex solver with a resident cleanup solver answer it (the
// engine's cleanup lane: sparse beers::lp::Edits, the object's own solve
// otherwise).
bool LpRelaxation::faceCanonicalLane(
    const std::vector<double>& cost, double obj0, const double* model_cost,
    HighsInt iteration_limit, std::vector<double>& out, FaceCanonStats& stats,
    std::chrono::steady_clock::time_point t0, HighsInt depth) {
  BeersObjectLp& L = *face_.lp;
  Highs& face = L.highs();
  const HighsInt ncol = lpsolver.getNumCol(), nrow = lpsolver.getNumRow();
  const std::vector<double>& cl = face_.col_lower;
  const std::vector<double>& cu = face_.col_upper;
  const std::vector<double>& rl = face_.row_lower;
  const std::vector<double>& ru = face_.row_upper;
  // A cut row is identified by its pool slot and the slot's occupancy
  // generation (a recycled slot holds another cut); model rows change only
  // at a restart.
  auto slotGeneration = [&](const LpRow& lr) -> uint32_t {
    return lr.origin == LpRow::Origin::kCutPool
               ? mipsolver.mipdata_->cutpools[lr.cutpoolindex]
                     .getSlotGeneration(lr.index)
               : 0;
  };
  bool rebuild = face.getNumCol() != ncol || face.getNumRow() != nrow ||
                 face_.sig_rows.size() != (size_t)nrow ||
                 face_.sig_gen.size() != (size_t)nrow ||
                 face_.sig_restarts != mipsolver.mipdata_->numRestarts ||
                 face_.sig_nnz != (int64_t)lpsolver.getNumNz() ||
                 L.lastResult().status != LpStatus::kOptimal;
  if (!rebuild)
    for (HighsInt i = 0; i < nrow; ++i) {
      const LpRow& lr = lprows[i];
      const auto& sg = face_.sig_rows[i];
      if (sg.first != (lr.origin == LpRow::Origin::kModel ? lr.index
                                                          : -1 - lr.index) ||
          sg.second != lr.cutpoolindex ||
          face_.sig_gen[i] != slotGeneration(lr)) {
        rebuild = true;
        break;
      }
    }
  const bool lane_stats = faceLaneEnv().stats;
  const auto te0 = lane_stats ? std::chrono::steady_clock::now() : t0;
  bool ready = false;
  HighsInt num_edits = 0;  // bound edits sent on a warm call
  // The relaxation's first face solve (the auto selector's) runs cold, from
  // the slack basis: from the node basis, dual simplex faces every
  // dual-degenerate nonbasic of the optimal face with the face objective's
  // wrong signs, which a cold start avoids.  Later rebuilds keep the node
  // basis.
  const bool first_face_solve = face_.prev_depth < 0 && rebuild;
  face_.prev_basis.valid = false;
  if (rebuild) {
    ++stats.rebuilds;
    HighsLp hlp;
    exportLp(hlp);
    hlp.col_cost_ = cost;
    hlp.offset_ = 0.0;
    hlp.col_lower_ = cl;
    hlp.col_upper_ = cu;
    hlp.row_lower_ = rl;
    hlp.row_upper_ = ru;
    face_.sig_rows.resize(nrow);
    face_.sig_gen.resize(nrow);
    for (HighsInt i = 0; i < nrow; ++i) {
      face_.sig_rows[i] = {lprows[i].origin == LpRow::Origin::kModel
                               ? lprows[i].index
                               : -1 - lprows[i].index,
                           lprows[i].cutpoolindex};
      face_.sig_gen[i] = slotGeneration(lprows[i]);
    }
    face_.sig_restarts = mipsolver.mipdata_->numRestarts;
    face_.sig_nnz = (int64_t)lpsolver.getNumNz();
    if (L.loadLp(std::move(hlp)) != LpReturn::kError) {
      if (first_face_solve) {
        ready = face.clearSolver() != HighsStatus::kError;  // cold, see below
      } else {
        LpBasis lb;
        getBasis(lb);
        ready = L.setBasis(lb) != LpReturn::kError;
      }
    }
  } else {
    // Sparse diff against the lane LP's current bounds: both passes first,
    // so the start rule below knows the edit count before anything is sent.
    ready = true;
    for (int pass = 0; pass < 2; ++pass) {
      const HighsInt dim = pass == 0 ? ncol : nrow;
      const HighsLp& face_lp = face.getLp();
      const double* lo0 = pass == 0 ? face_lp.col_lower_.data()
                                    : face_lp.row_lower_.data();
      const double* up0 = pass == 0 ? face_lp.col_upper_.data()
                                    : face_lp.row_upper_.data();
      const std::vector<double>& lo = pass == 0 ? cl : rl;
      const std::vector<double>& up = pass == 0 ? cu : ru;
      std::vector<LpIndex>& ix = pass == 0 ? face_.edit_index : face_.redit_index;
      std::vector<double>& el = pass == 0 ? face_.edit_lower : face_.redit_lower;
      std::vector<double>& eu = pass == 0 ? face_.edit_upper : face_.redit_upper;
      ix.clear();
      el.clear();
      eu.clear();
      for (HighsInt k = 0; k < dim; ++k)
        if (lo[k] != lo0[k] || up[k] != up0[k]) {
          ix.push_back((LpIndex)k);
          el.push_back(lo[k]);
          eu.push_back(up[k]);
        }
    }
    num_edits = (HighsInt)(face_.edit_index.size() + face_.redit_index.size());
    stats.edit_cols += (long long)face_.edit_index.size();
    stats.edit_rows += (long long)face_.redit_index.size();
    // The previous face optimum's basis, read before the edits make the
    // lane's state stale, when this call may start from the node basis
    // (restored if that start fails).
    if (!face_.start_off && lpsolver.basisValid() &&
        (faceJump(depth) || faceMoved(num_edits, ncol, nrow)))
      L.getBasis(face_.prev_basis);
    if (!face_.edit_index.empty())
      ready = face.changeColsBounds((HighsInt)face_.edit_index.size(),
                                    face_.edit_index.data(),
                                    face_.edit_lower.data(),
                                    face_.edit_upper.data()) != HighsStatus::kError;
    if (ready && !face_.redit_index.empty())
      ready = face.changeRowsBounds((HighsInt)face_.redit_index.size(),
                                    face_.redit_index.data(),
                                    face_.redit_lower.data(),
                                    face_.redit_upper.data()) != HighsStatus::kError;
    // The caller's cost changes when its cache re-keys (restart, pair or
    // row counts): the warm LP must solve the current objective.
    if (ready && ncol > 0 &&
        !std::equal(cost.begin(), cost.end(), face.getLp().col_cost_.data()))
      ready = face.changeColsCost(0, ncol - 1, cost.data()) !=
              HighsStatus::kError;
  }
  bool ok = false;
  if (ready) {
    stats.setup_seconds += std::chrono::duration<double>(
                               std::chrono::steady_clock::now() - t0)
                               .count();
    LpSolveRequest request;
    request.start = LpStart::kWarm;
    request.method = LpMethod::kDualSimplex;
    request.iteration_limit = (LpCount)std::max<HighsInt>(0, iteration_limit);
    request.time_limit = std::max(
        mipsolver.options_mip_->time_limit - mipsolver.timer_.read(), 0.0);
    // The relaxation's work deadline is an absolute stop on ITS effort;
    // the face LP gets what is left of it on its own counter.
    if (solve_settings_.work_deadline < kHighsInf)
      request.work_deadline =
          L.effort() + std::max(0.0, solve_settings_.work_deadline - effort());
    request.hints = kLpHintBilevelCleanup | kLpHintFaceLp;
    // The face code reads statuses, the objective and column values only.
    request.hints |= kLpHintNoQualityMeasures;
    // The first solve keeps the lane hint: the lane's cold solve from the
    // slack basis (exact weights) answers it.
    if (first_face_solve) request.start = LpStart::kCold;
    // Start rule: a warm solve starts from the previous face optimum (dual
    // simplex; the cost does not change between rebuilds, so that basis
    // stays dual feasible), except that a solve whose node
    // is not a child of the previous face solve's node (a backtrack or a
    // queue pop: depth != previous depth + 1) starts from the NODE's
    // optimal basis with primal simplex instead -- that vertex lies on the
    // face, so it is primal feasible for the face LP, and after a jump it
    // is far closer to the face optimum than the previous face optimum.
    // Dives keep the warm dual start.  On the solver object's cleanup lane
    // this is the engine's cold primal start; elsewhere a native primal
    // solve.
    const bool jump = faceJump(depth);
    face_.prev_depth = depth;
    // A dive whose face moved as much as after a jump (bound edits on more
    // than a quarter of the columns and rows -- the cleanup lane's own
    // full-edit threshold) starts from the node basis as well (such dives
    // took several times the iterations of a node start).
    const bool face_moved = faceMoved(num_edits, ncol, nrow);
    // A node start that does not finish Optimal within kNodeStartIters
    // turns the rule off for this relaxation (sticky): on LPs whose optimal
    // face is huge (many thousands of dual-degenerate nonbasics) primal
    // simplex over the face crawls.
    constexpr LpCount kNodeStartIters = 1000;
    const bool node_start = !face_.start_off &&
                            (jump || face_moved) && !rebuild &&
                            lpsolver.basisValid();
    const LpCount warm_iteration_limit = request.iteration_limit;
    // The previous face optimum (read before the edits above), restored if
    // the node start fails: a failed solve would otherwise leave the
    // lane non-Optimal and the next call rebuilds it with a dual solve from
    // the node basis.
    const bool restore_prev = face_.prev_basis.valid;
    if (node_start) {
      LpBasis& nb = face_.node_basis;
      nb.clear();
      nb.valid = true;
      // The node LP's optimal statuses: m basics, consistent (no alien
      // repair, which would refactor in the LP's setBasis).
      nb.exact = true;
      nb.col_status.resize(ncol);
      nb.row_status.resize(nrow);
      for (HighsInt j = 0; j < ncol; ++j)
        nb.col_status[j] = colBasisStatus(j);
      for (HighsInt i = 0; i < nrow; ++i)
        nb.row_status[i] = rowBasisStatus(i);
      if (L.setBasis(nb) != LpReturn::kError) {
        request.method = LpMethod::kPrimalSimplex;
        request.iteration_limit =
            std::min<LpCount>(request.iteration_limit, kNodeStartIters);
        ++stats.node_starts;
      }
    }
    const double effort0 = L.effort();
    LpSolveResult res;
    const auto ts0 = lane_stats ? std::chrono::steady_clock::now() : t0;
    LpReturn rs = L.solve(request, res);
    stats.iters += std::max<LpCount>(0, res.simplex_iterations);
    if (request.method == LpMethod::kPrimalSimplex) {
      stats.node_start_iters += std::max<LpCount>(0, res.simplex_iterations);
      if (rs == LpReturn::kError || res.status != LpStatus::kOptimal) {
        face_.start_off = true;
        ++stats.node_start_offs;
        // Finish this call as the warm rule would have: dual simplex from
        // the previous face optimum (dual feasible: the cost never changes).
        if (restore_prev && L.setBasis(face_.prev_basis) != LpReturn::kError) {
          request.method = LpMethod::kDualSimplex;
          request.iteration_limit = warm_iteration_limit;
          rs = L.solve(request, res);
          stats.iters += std::max<LpCount>(0, res.simplex_iterations);
        }
      }
    }
    const auto ts1 = lane_stats ? std::chrono::steady_clock::now() : t0;
    stats.ticks += L.effort() - effort0;
    if (lane_stats) {
      stats.t_edits += std::chrono::duration<double>(ts0 - te0).count();
      stats.t_solve += std::chrono::duration<double>(ts1 - ts0).count();
      stats.warm_solves += !rebuild;
      const LpCount it = std::max<LpCount>(0, res.simplex_iterations);
      stats.hist[it == 0 ? 0 : it == 1 ? 1 : it == 2 ? 2 : it <= 5 ? 3
                 : it <= 10 ? 4 : it <= 20 ? 5 : it <= 50 ? 6 : 7]++;
    }
    bool answered = rs != LpReturn::kError &&
                    res.status == LpStatus::kOptimal &&
                    face.primalValuesValid();
    // An answer with a non-finite value is refused as a failed solve.
    if (answered && !lpValuesFinite(L.colValues())) {
      lpRouteTallyNonFiniteAnswer();
      answered = false;
    }
    if (answered) {
      const std::vector<double>& z = L.colValues();
      double obj1 = 0.0;
      for (HighsInt j = 0; j < ncol; ++j) obj1 += model_cost[j] * z[j];
      if (obj1 <= obj0 + 1e-6 * (1.0 + std::fabs(obj0))) {
        out = z;
        ok = true;
        ++stats.ok;
        if (lane_stats) {
          const std::vector<double>& xn = colValues();
          double md = 0.0;
          for (HighsInt j = 0; j < ncol; ++j)
            md = std::max(md, std::fabs(z[j] - xn[j]));
          stats.same_point += md <= 1e-9;
          stats.t_extract += std::chrono::duration<double>(
                                 std::chrono::steady_clock::now() - ts1)
                                 .count();
        }
      } else {
        ++stats.fail_obj;
      }
    } else {
      ++stats.fail_status;
    }
  }
  stats.seconds += std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - t0)
                       .count();
  return ok;
}
