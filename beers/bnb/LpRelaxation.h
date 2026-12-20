// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Derived from HiGHS 1.15.1 highs/mip/HighsLpRelaxation.h; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_BNB_LP_RELAXATION_H_
#define BEERS_BNB_LP_RELAXATION_H_

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "beers/lp_data/Highs.h"
#include "beers/lp_iface/BeersObjectLp.h"
#include "mip/HighsConflictPool.h"
#include "beers/bnb/BranchAndBound.h"

class VariableDomain;
struct HighsCutSet;
class HighsPseudocost;
class TreeWorker;

#include "beers/bnb/DeferredSolution.h"
#include "beers/bnb/FaceLaneState.h"
#include "beers/bnb/FreeSideState.h"
#include "beers/bnb/LpRelaxationScratch.h"
#include "beers/bnb/LpSolvePurpose.h"
#include "beers/bnb/ProbeChainState.h"
#include "beers/bnb/RelaxationSolveSettings.h"
#include "beers/bnb/RootLpState.h"
#include "beers/bnb/SharedWriteState.h"
#include "beers/bnb/SolveWork.h"

class LpRelaxation {
 public:
  enum class Status {
    kNotSet,
    kOptimal,
    kInfeasible,
    kUnscaledDualFeasible,
    kUnscaledPrimalFeasible,
    kUnscaledInfeasible,
    kUnbounded,
    kError,
  };

 private:
  struct LpRow {
    enum Origin {
      kModel,
      kCutPool,
    };

    Origin origin;
    HighsInt index;
    HighsInt age;
    HighsInt cutpoolindex;

    void get(const BranchAndBound& mipsolver, HighsInt& len,
             const HighsInt*& inds, const double*& vals) const;

    HighsInt getRowLen(const BranchAndBound& mipsolver) const;

    bool isIntegral(const BranchAndBound& mipsolver) const;

    double getMaxAbsVal(const BranchAndBound& mipsolver) const;

    static LpRow cut(HighsInt index, HighsInt cutpoolindex) {
      return LpRow{kCutPool, index, 0, cutpoolindex};
    }
    static LpRow model(HighsInt index) { return LpRow{kModel, index, 0, -1}; }
  };

  const BranchAndBound& mipsolver;
  // The LP's solver object.  Its simplex solver is the one the MIP's
  // bilevel_simplex_solver selects; with the engine, the LP's class takes
  // the engine's routes (setUpSolver).
  Highs lpsolver;
  // Its per-solve recipe (request set-up and restore, status mapping, the
  // copy recipe, the basis in the tree's form).
  BeersObjectLp lp_object_;
  // The sticky solve configuration: LP settings, the per-solve request
  // fields run() passes to every solve (see makeRequest()) and the recovery
  // switch (beers/bnb/RelaxationSolveSettings.h).
  beers::bnb::RelaxationSolveSettings solve_settings_;

  std::vector<LpRow> lprows;

  std::vector<std::pair<HighsInt, double>> fractionalints;
  std::vector<double> dualproofvals;
  std::vector<HighsInt> dualproofinds;
  // Work buffers and the objective-sum cache of the members below
  // (beers/bnb/LpRelaxationScratch.h).
  beers::bnb::LpRelaxationScratch scratch_;
  HighsCDouble lpObjectiveSum(const std::vector<double>& col_value);
  std::vector<double> dualproofbuffer;
  std::vector<double> colLbBuffer;
  std::vector<double> colUbBuffer;
  // The free-side rule's state (beers/bnb/FreeSideState.h).
  beers::bnb::FreeSideState free_sides_;
  // B^{-1} row / Farkas ray scratch.
  LpSparseVector row_ep;
  HighsSparseVectorSum row_ap;
  double dualproofrhs;
  bool hasdualproof;
  double objective;
  std::shared_ptr<const LpBasis> basischeckpoint;
  bool currentbasisstored;
  int64_t numlpiters;
  int64_t lastAgeCall;
  double avgSolveIters;
  int64_t numSolved;
  size_t epochs;
  HighsInt maxNumFractional;
  Status status;
  bool adjustSymBranchingCol;
  bool solved_first_lp;
  TreeWorker* worker_;
  // The solve-work tally this relaxation's LPs book into (setWorkTally;
  // nullptr: none, as on every copy).
  beers::bnb::LpWorkTally* work_tally_ = nullptr;
  // The side-thread rule, its proof context and the deferral of shared
  // writes (beers/bnb/SharedWriteState.h).
  beers::bnb::SharedWriteState shared_writes_;
  // The root LP's method report, work credit and done hook
  // (beers/bnb/RootLpState.h).
  beers::bnb::RootLpState root_lp_;
  // What the coming solves are for (scoped purposes and roles); see
  // beers/bnb/LpSolvePurpose.h.
  beers::bnb::LpSolvePurpose purpose_;
  // The probe route's checkpoint chain (beers/bnb/ProbeChainState.h).
  beers::bnb::ProbeChainState probe_chain_;
  // Solves `request` on the LP object (lp_object_.solve); nothing records
  // the solve here.
  LpReturn solveTraced(const LpSolveRequest& request, LpSolveResult& result);
  // The solver object's set-up of the main constructor.
  void setUpSolver();
  // HighsProfiling::solveCall on the MIP's shared profiler; a no-op on a
  // side-thread LP (the profiler's per-thread slots are indexed by the
  // scheduler's thread number, 0 on every side thread).
  void sharedProfilingSolveCall(const char* model);

  // The per-solve request of every solve of this LP: time limit, cutoff and,
  // for a simplex method, the work deadline.
  LpSolveRequest makeRequest(LpMethod method) const;
  // configure(solve_settings_.lp).
  void applySettings();
  // One solve of the LP with makeRequest(method) and `hints`; `trace`
  // routes it through solveTraced; `interrupt`, when given, is the
  // request's interrupt flag.
  const LpSolveResult& solveLpWith(
      LpMethod method, uint32_t hints = 0, bool trace = false,
      const std::atomic<bool>* interrupt = nullptr);

  // Every vector of the last answer that its validity flag offers to the
  // consumers (column values and row activities; with `duals` also the
  // column and row duals) is finite (lpValuesFinite).
  bool answerFinite(bool duals) const;
  // Refuses the last answer when answerFinite(duals) fails, and returns whether
  // it did: the refusal is counted (lpRouteTallyNonFiniteAnswer), the
  // solver is cleared as after a failed solve (clearSolver: no basis, no
  // valid solution) and the answer's vectors read as those of an
  // unanswered solve, zeros at their sizes.  run() calls it after every
  // solve but an infeasible one (the duals with the statuses whose duals
  // are read) and then takes its error path; the re-solve after a row
  // deletion (removeCuts) calls it after every solve and leaves the next
  // solve to start without a basis.
  bool refuseNonFiniteAnswer(bool duals);

  double dualFeasibilityTolerance() const {
    return lpsolver.getOptions().dual_feasibility_tolerance;
  }
  LpReturn solveState(LpSolveResult& state) const {
    return lp_object_.solveState(state);
  }

  void storeDualInfProof();

  void storeDualUBProof();

  bool checkDualProof() const;

 public:
  LpRelaxation(const BranchAndBound& mip);

  LpRelaxation(const LpRelaxation& other);
  ~LpRelaxation();

  // Sets one solve purpose (beers::bnb::LpSolvePurpose) of `lp` to `on`
  // for the guard's lifetime and restores the value it had when the guard
  // ends.  With lp == nullptr the guard does nothing.  The callers: the tree
  // search (separation, mip_tree, trial, dive), RENS and RINS (dive), the
  // default node relaxation (tree_trace), evaluateRootNode (root) and
  // resolveLp (node_resolve).
  class PurposeScope {
   public:
    using Flag = bool beers::bnb::LpSolvePurpose::*;
    PurposeScope(LpRelaxation* lp, Flag flag, bool on = true)
        : flag_(lp ? &(lp->purpose_.*flag) : nullptr),
          saved_(flag_ ? *flag_ : false) {
      if (flag_) *flag_ = on;
    }
    ~PurposeScope() {
      if (flag_) *flag_ = saved_;
    }
    PurposeScope(const PurposeScope&) = delete;
    PurposeScope& operator=(const PurposeScope&) = delete;

   private:
    bool* flag_;
    bool saved_;
  };
  // The LP of a stock rounding heuristic (randomized rounding, the
  // line-search rounding's rounded point): an LP of its own over the
  // continuous columns once the integer columns are fixed.  Its solves
  // carry kLpHintAuxiliary (tally row `rounding`): the first one the cold route, behind the LP presolve when
  // the LP runs with it, or a warm solve from the root basis it was given.
  void setBeersLpHeuristicLp();
  // The probe route: the complementarity probe's warm re-solves
  // (compl_probe_.lp past its first solve, main thread) on the engine,
  // kLpHintComplProbe.
  // The pre-sniff copy and the parallel side workers route too.  Asks
  // this LP's LP (routesHints): an LP that routes no probe solves
  // (bilevel_simplex_solver=highs) keeps the route and its mechanics (pre-sniff warm
  // solve, cap-out miss run) off.
  bool beersLpProbeEnabled() const;
  void setBeersLpProbeContext(bool on) { purpose_.probe = on; }
  // Every forced side starts from the engine checkpoint of the pass base
  // (taken by beersLpProbeCheckpoint after the warm solve, seeding the engine
  // from that native optimum if none is loaded); beersLpProbeRestore reinstalls
  // it before the next probe solve, which then replays the bound edits
  // since the checkpoint (rebase policy, see beersLpProbeEnabled).
  bool beersLpProbeCheckpoint();
  // dom (a forced side's domain before its solve, rebase mode): see
  // kProbeChainCappedRows.  The base re-solve passes none and always
  // restores.
  void beersLpProbeRestore(const VariableDomain* dom = nullptr);
  bool lastProbeChained() const { return probe_chain_.last_chained; }
  // After a probe solve: records whether an engine side stopped at its
  // iteration cap (kProbeChainCappedRows).
  void beersLpProbeAfterSolve(Status st);
  bool beersLpProbeHasCheckpoint() const { return probe_chain_.checkpoint; }
  // A new pass: forget the previous pass's checkpoint.
  void beersLpProbeResetCheckpoint() { probe_chain_.resetCheckpoint(); }
  int lastProbeEngineOutcome() const { return probe_chain_.engine_outcome; }

  void setProfiling(HighsProfiling* profiling);
  // A private profiling target for a copy solved off the MIP's solve thread
  // (parallel root-probe workers).
  void setSingleThreadedProfiling(HighsProfiling* profiling);

  void getCutPool(HighsInt& num_col, HighsInt& num_cut,
                  std::vector<double>& cut_lower,
                  std::vector<double>& cut_upper,
                  HighsSparseMatrix& cut_matrix) const;

  class Playground {
    friend class LpRelaxation;
    LpRelaxation* lp;
    bool iterateStored;

    Playground(LpRelaxation* lp) : lp(lp), iterateStored(false) {}

   public:
    Playground(Playground&& other)
        : lp(other.lp), iterateStored(other.iterateStored) {
      other.iterateStored = false;
    }

    Playground& operator=(Playground&& other) {
      std::swap(lp, other.lp);
      std::swap(iterateStored, other.iterateStored);
      return *this;
    }

    LpRelaxation::Status solveLp(VariableDomain& localdom) {
      if (iterateStored) {
        lp->flushDomain(localdom);
        lp->lpsolver.getIterate();
      } else {
        assert(lp->solveInfoCurrent());
        lp->lpsolver.putIterate();
        lp->flushDomain(localdom);
        iterateStored = true;
      }

      return lp->run(false);
    }

    Playground(const Playground& other) = delete;
    Playground& operator=(const Playground& other) = delete;

    ~Playground() {
      if (iterateStored) {
        lp->lpsolver.getIterate();
        lp->run();
        // If desired, here is the place to clear the stored iterate
      }
    }
  };

  Playground playground() { return Playground(this); }

  void loadModel();

  // Bilevel diagnostic (BEERS_COUPLING_STATS): after each solved node LP, count
  // the cut rows whose support spans BOTH a dual-block column (lambda) and a
  // non-lambda column -- i.e. rows that break the primal/dual block-diagonal
  // structure of the KKT relaxation.  Aggregated into the solve's
  // SeparationDiagnostics::coupling, which the solve reports at its end.
  // No-op unless the env var is set.
  void recordCouplingStats() const;

  void getRow(HighsInt row, HighsInt& len, const HighsInt*& inds,
              const double*& vals) const {
    if (row < mipsolver.numRow())
      assert(lprows[row].origin == LpRow::Origin::kModel);
    else
      assert(lprows[row].origin == LpRow::Origin::kCutPool);
    lprows[row].get(mipsolver, len, inds, vals);
  }

  bool isRowIntegral(HighsInt row) const {
    assert(row < (HighsInt)lprows.size());
    return lprows[row].isIntegral(mipsolver);
  }

  HighsInt getRowLen(HighsInt row) const {
    return lprows[row].getRowLen(mipsolver);
  }

  double getMaxAbsRowVal(HighsInt row) const {
    return lprows[row].getMaxAbsVal(mipsolver);
  }

  void setAdjustSymmetricBranchingCol(bool adjustSymBranchingCol) {
    this->adjustSymBranchingCol = adjustSymBranchingCol;
  }

  void resetToGlobalDomain(const VariableDomain& globaldom);

  void computeBasicDegenerateDuals(double threshold, VariableDomain& localdom,
                                   VariableDomain& globaldom,
                                   HighsConflictPool& conflictpol,
                                   HighsPseudocost& pseudocost,
                                   bool getdualproof);

  double getAvgSolveIters() { return avgSolveIters; }

  // ---- Model reads ---------------------------------------------------------
  // Zero-copy views of the LP's current costs and bounds (the interface's
  // *Data() views).  Valid until the next change to the LP; re-read after
  // any edit, solve or basis change.
  struct ModelView {
    HighsInt num_col;
    HighsInt num_row;
    const double* col_cost;
    const double* col_lower;
    const double* col_upper;
    const double* row_lower;
    const double* row_upper;
  };
  ModelView getModelView() const;
  // Face canonicalisation (branching-point strategy "face" / "auto"): the
  // optimum of `cost` over the node LP's optimal face, warm from the current
  // basis.  The face is
  // {z in P : z_j at its bound where |d_j| > dtol, row r active where
  // |y_r| > dtol} -- complementary slackness with ANY optimal dual, so the
  // face (and, for a generic cost, its unique optimum) does not depend on
  // which optimal vertex the node solve returned.  Integer columns stay
  // fixed at their node values.  Never touches the node LP or its basis.
  // Returns false (out untouched) unless the face LP solves Optimal and its
  // point keeps the node objective within tolerance (1e-6 relative).
  // iteration_limit caps its simplex iterations (a limit of 0 stops every
  // face LP before its first iteration).
  struct FaceCanonStats {
    long long calls = 0, ok = 0, iters = 0, fail_status = 0, fail_obj = 0;
    long long rebuilds = 0, dd_nonbasic = 0;
    double seconds = 0.0, setup_seconds = 0.0;
    double ticks = 0.0;
    // Lane anatomy (filled only with BEERS_FACE_CANON_STATS): iterations
    // per solve in buckets 0, 1, 2, 3-5, 6-10, 11-20, 21-50, > 50; edits
    // sent; node-bound changes since the previous call (the path delta) and
    // fix-status flips; returned point equal to the node point; seconds
    // split into face bounds / edit send / solve / extraction.
    long long hist[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    long long edit_cols = 0, edit_rows = 0, path_cols = 0, fix_flips = 0,
              row_fix_flips = 0, same_point = 0, warm_solves = 0;
    double t_bounds = 0.0, t_edits = 0.0, t_solve = 0.0, t_extract = 0.0;
    // Start rule: solves started from the node basis with primal simplex,
    // their iterations, and the relaxations where a node start failed.
    long long node_starts = 0, node_start_iters = 0, node_start_offs = 0;
    void add(const FaceCanonStats& o) {
      calls += o.calls;
      ok += o.ok;
      iters += o.iters;
      fail_status += o.fail_status;
      fail_obj += o.fail_obj;
      rebuilds += o.rebuilds;
      dd_nonbasic += o.dd_nonbasic;
      seconds += o.seconds;
      setup_seconds += o.setup_seconds;
      ticks += o.ticks;
      for (int k = 0; k < 8; ++k) hist[k] += o.hist[k];
      edit_cols += o.edit_cols;
      edit_rows += o.edit_rows;
      path_cols += o.path_cols;
      fix_flips += o.fix_flips;
      row_fix_flips += o.row_fix_flips;
      same_point += o.same_point;
      warm_solves += o.warm_solves;
      t_bounds += o.t_bounds;
      t_edits += o.t_edits;
      t_solve += o.t_solve;
      t_extract += o.t_extract;
      node_starts += o.node_starts;
      node_start_iters += o.node_start_iters;
      node_start_offs += o.node_start_offs;
    }
  };
  // depth: the node's depth in the tree (-1 unknown); a solve whose node is
  // not one level below the previous face solve's is a jump (start rule).
  bool faceCanonicalPoint(const std::vector<double>& cost, double dtol,
                          HighsInt iteration_limit, std::vector<double>& out,
                          FaceCanonStats& stats, HighsInt depth);

 private:
  // The face lane's diagnostic switch, read once per process:
  // BEERS_FACE_CANON_STATS (lane anatomy counters).
  struct FaceLaneEnv {
    bool stats = false;
  };
  static const FaceLaneEnv& faceLaneEnv();
  bool faceJump(HighsInt depth) const;
  static bool faceMoved(HighsInt num_edits, HighsInt ncol, HighsInt nrow);
  bool faceCanonicalLane(const std::vector<double>& cost, double obj0,
                         const double* model_cost, HighsInt iteration_limit,
                         std::vector<double>& out, FaceCanonStats& stats,
                         std::chrono::steady_clock::time_point t0,
                         HighsInt depth);
  // The face lane's LP and state (beers/bnb/FaceLaneState.h).
  beers::bnb::FaceLaneState face_;

 public:
  // Zero-copy view of A, column-wise (model rows, then cut rows, in each
  // column), with the same validity as ModelView.
  struct MatrixView {
    const HighsInt* start;  // num_col + 1 entries
    const HighsInt* index;
    const double* value;
  };
  MatrixView getMatrixView() const;
  // The LP as a HighsLp: structure from the interface, the metadata the
  // LP does not carry (names, model name, the bilevel_ residue of
  // loadModel's clear) from the model the LP was loaded from.
  void exportLp(HighsLp& lp) const;

  // ---- Solution reads ------------------------------------------------------
  // References to the last solve's vectors (live: valid until the next
  // change to the LP); the flags are read when the view is made.
  struct Solution {
    const std::vector<double>& col_value;
    const std::vector<double>& col_dual;
    const std::vector<double>& row_value;
    const std::vector<double>& row_dual;
    bool value_valid;
    bool dual_valid;
  };
  Solution getSolution() const {
    return Solution{colValues(), colDuals(), rowValues(), rowDuals(),
                    lpsolver.primalValuesValid(), lpsolver.dualValuesValid()};
  }
  // One vector at a time, without a copy while the simplex solver holds
  // the answer (Highs::getSolutionVector).
  const std::vector<double>& colValues() const {
    return lpsolver.getSolutionVector(BeersSimplexVector::kColValue);
  }
  const std::vector<double>& colDuals() const {
    return lpsolver.getSolutionVector(BeersSimplexVector::kColDual);
  }
  const std::vector<double>& rowValues() const {
    return lpsolver.getSolutionVector(BeersSimplexVector::kRowValue);
  }
  const std::vector<double>& rowDuals() const {
    return lpsolver.getSolutionVector(BeersSimplexVector::kRowDual);
  }

  // ---- Solve state ---------------------------------------------------------
  // The last solve's outcome as the LP reports it now (an edit or basis
  // change may have invalidated it: status kNotSolved).  False once
  // invalidated (BeersObjectLp::solveState).
  bool currentSolveState(LpSolveResult& state) const {
    return solveState(state) == LpReturn::kOk;
  }
  // The status alone (currentSolveState's status, without the record).
  LpStatus currentLpStatus() const { return lp_object_.currentStatus(); }
  // The solve information is still current (no invalidating change since).
  bool solveInfoCurrent() const { return lp_object_.solveInfoCurrent(); }
  // The last solve was stopped by its work deadline or an interrupt.
  bool lastSolveInterrupted() const {
    const LpStatus status = currentLpStatus();
    return status == LpStatus::kWorkLimit || status == LpStatus::kInterrupted;
  }
  // Cumulative work of this LP in LP work units (one HEkk synthetic tick on
  // the solver object); never reset.
  double effort() const { return lp_object_.effort(); }
  // Which solver of the LP answered the last solve.
  LpSolveRoute lastSolveRoute() const { return lp_object_.lastResult().route; }

  double slackUpper(HighsInt row, const VariableDomain& globaldom) const;

  double slackLower(HighsInt row, const VariableDomain& globaldom) const;

  double rowLower(HighsInt row) const {
    return lpsolver.getLp().row_lower_[row];
  }

  double rowUpper(HighsInt row) const {
    return lpsolver.getLp().row_upper_[row];
  }

  double colLower(HighsInt col, const VariableDomain& globaldom) const {
    const HighsInt num_col = lpsolver.getNumCol();
    return col < num_col ? lpsolver.getLp().col_lower_[col]
                         : slackLower(col - num_col, globaldom);
  }

  double colUpper(HighsInt col, const VariableDomain& globaldom) const {
    const HighsInt num_col = lpsolver.getNumCol();
    return col < num_col ? lpsolver.getLp().col_upper_[col]
                         : slackUpper(col - num_col, globaldom);
  }

  bool isColIntegral(HighsInt col) const {
    const HighsInt num_col = lpsolver.getNumCol();
    return col < num_col ? mipsolver.isColIntegral(col)
                         : isRowIntegral(col - num_col);
  }

  Status getStatus() const { return status; }

  int64_t getNumLpIterations() const { return numlpiters; }
  // See root_lp_.work_credit_iters.
  void creditRootWork(HighsInt iters) {
    if (iters > 0) root_lp_.work_credit_iters += iters;
  }

  bool integerFeasible() const {
    if ((status == Status::kOptimal ||
         status == Status::kUnscaledPrimalFeasible) &&
        fractionalints.empty())
      return true;

    return false;
  }

  void setMipWorker(TreeWorker& worker) { worker_ = &worker; };

  // The solve-work tally (beers/bnb/SolveWork.h) the joint LP, the face
  // lane and the recovery IPM book into, and that the node relaxation's
  // lambda clean-up and leaf completions read; nullptr detaches.  A copy
  // starts detached: the LP copies of the heuristics book nothing.
  void setWorkTally(beers::bnb::LpWorkTally* tally);
  beers::bnb::LpWorkTally* workTally() const { return work_tally_; }

  // Mark this relaxation as a detached side-thread copy (parallel root-probe
  // worker).
  void setSideThreadMode() { shared_writes_.side_thread = true; }
  bool sideThreadMode() const { return shared_writes_.side_thread; }

  // Defer shared writes (parallel root probe): incumbent candidates are
  // appended to `sink` (nullptr ends the deferral) and dual proofs skip the
  // clique extraction.  A side-thread LP without a sink has no
  // fractionality scan, so no candidates; with one, and with a
  // proof context, it scans against the pristine baseline domain.
  void setDeferredSharedWrites(std::vector<DeferredSolution>* sink) {
    shared_writes_.deferred_solutions = sink;
  }
  bool sharedWritesDeferred() const {
    return shared_writes_.side_thread || shared_writes_.deferred_solutions != nullptr;
  }
  int64_t deferredProofs() const { return shared_writes_.deferred_proofs; }
  // Fold a short-lived copy's count into this LP's (the pre-sniff copy).
  void absorbDeferredProofs(const LpRelaxation& copy) {
    shared_writes_.deferred_proofs += copy.shared_writes_.deferred_proofs;
  }

  // Enable dual-proof harvest on a side-thread copy: `baseline` must be a
  // thread-private pristine domain (see shared_writes_.proof_domain) that
  // outlives the copy; `cutoff` the objective limit of the coming solves.
  void setSideThreadProofContext(const VariableDomain* baseline, double cutoff) {
    shared_writes_.proof_domain = baseline;
    shared_writes_.proof_cutoff = cutoff;
  }

  // Disable the IPM / presolve recovery re-solves on limit/error exits
  // (probe LPs: treat a limit-out as "no valid bound").
  void setNoRecoveryResolve() { solve_settings_.recovery_resolve = false; }

  double computeBestEstimate(const HighsPseudocost& ps) const;

  // The best estimate of a node from its relaxation objective and the
  // fractional integers of its point (computeBestEstimate of this LP's).
  static double bestEstimate(
      const BranchAndBound& mipsolver, const HighsPseudocost& ps,
      double objective,
      const std::vector<std::pair<HighsInt, double>>& fractional);

  double computeLPDegneracy(const VariableDomain& localdomain) const;

  static bool scaledOptimal(Status status) {
    switch (status) {
      case Status::kOptimal:
      case Status::kUnscaledDualFeasible:
      case Status::kUnscaledPrimalFeasible:
      case Status::kUnscaledInfeasible:
        return true;
      default:
        return false;
    }
  }

  static bool unscaledPrimalFeasible(Status status) {
    switch (status) {
      case Status::kOptimal:
      case Status::kUnscaledPrimalFeasible:
        return true;
      default:
        return false;
    }
  }

  static bool unscaledDualFeasible(Status status) {
    switch (status) {
      case Status::kOptimal:
      case Status::kUnscaledDualFeasible:
        return true;
      default:
        return false;
    }
  }

  void recoverBasis();

  void setObjectiveLimit(double objlim = kHighsInf);

  // ---- Basis -----------------------------------------------------------------
  void storeBasis() {
    if (!currentbasisstored && lpsolver.basisValid()) {
      std::shared_ptr<LpBasis> basis = std::make_shared<LpBasis>();
      getBasis(*basis);
      basischeckpoint = std::move(basis);
      currentbasisstored = true;
    }
  }

  std::shared_ptr<const LpBasis> getStoredBasis() const {
    return basischeckpoint;
  }

  void setStoredBasis(std::shared_ptr<const LpBasis> basis) {
    basischeckpoint = std::move(basis);
    currentbasisstored = false;
  }

  // Starts of queued nodes, kept by the solver object's simplex solver
  // (Highs::keepSimplexStart and the calls beside it).
  void keepStart(LpStartTag& tag) { lp_object_.keepStart(tag); }
  void releaseStart(const LpStartTag& tag) { lp_object_.releaseStart(tag); }
  void preferStart(const LpStartTag& tag) { lp_object_.preferStart(tag); }
  // Solver state the simplex solver retains (Highs::simplexRetainedBytes;
  // safe to read from another thread).
  size_t retainedBytes() const { return lpsolver.simplexRetainedBytes(); }

  bool basisValid() const { return lpsolver.basisValid(); }
  // Statuses of the current basis, without copying it (precondition: a
  // basis of the LP's dimensions is held).
  LpBasisStatus colBasisStatus(HighsInt col) const {
    return lp_object_.colBasisStatus(col);
  }
  LpBasisStatus rowBasisStatus(HighsInt row) const {
    return lp_object_.rowBasisStatus(row);
  }
  // Just the statuses of the current basis (no payload), into reused
  // vectors.
  void getBasisStatuses(std::vector<LpBasisStatus>& col_status,
                        std::vector<LpBasisStatus>& row_status) const {
    lp_object_.getBasisStatuses(col_status, row_status);
  }
  // The current basis in either form, with the tag the simplex solver
  // knows it by (LpBasis payload).  The HighsBasis forms serve the MIP data
  // that keeps HighsBasis (firstrootbasis, the SD probe basis).
  void getBasis(LpBasis& basis) const { lp_object_.getBasis(basis); }
  void getBasis(HighsBasis& basis) const { lp_object_.getBasis(basis); }
  LpReturn setBasis(const LpBasis& basis) { return lp_object_.setBasis(basis); }
  LpReturn setBasis(const HighsBasis& basis);
  static void toLpBasis(const HighsBasis& from, LpBasis& to);
  // The isBasisConsistent test (lp_data/HighsSolution.h): right dimensions,
  // num_row basics.
  bool basisConsistent(const LpBasis& basis) const;
  // Drop basis, factorization and solution: the next solve is cold.
  void clearSolverState() { lpsolver.clearSolver(); }

  // ---- Tableau -------------------------------------------------------------
  bool hasFactorization() const { return lpsolver.hasInvert(); }
  const HighsInt* basicHeader() const {
    return lpsolver.hasInvert() ? lpsolver.getBasicVariablesArray() : nullptr;
  }
  LpReturn basisInverseRow(HighsInt position, LpSparseVector& row) {
    return lp_object_.basisInverseRow(position, row);
  }
  LpReturn basisInverseRowDense(HighsInt position, double* row) {
    return lp_object_.basisInverseRowDense(position, row);
  }
  LpReturn tableauRow(HighsInt position, LpSparseVector& row,
                      const LpSparseVector* binv_row = nullptr) {
    return lp_object_.tableauRow(position, row, binv_row);
  }
  LpReturn tableauRowDense(HighsInt position, double* row,
                           const double* binv_row = nullptr) {
    return lp_object_.tableauRowDense(position, row, binv_row);
  }
  const double* dualEdgeWeights() const {
    return lpsolver.getDualEdgeWeights();
  }

  // ---- Edits -------------------------------------------------------------------
  // Column bounds from a domain: both apply keepModelFreeSides.
  void changeColBounds(HighsInt num, const HighsInt* cols, const double* lower,
                       const double* upper);
  void changeColBoundsRange(HighsInt from, HighsInt to, const double* lower,
                            const double* upper);
  // On a model with complementarity pairs, the LP bounds of a continuous
  // column keep the model's infinite sides.  The model is the presolved
  // model: a bound the MIP presolve derives is a model bound and enters the
  // LP; only sides that stay infinite in the presolved model are kept
  // infinite here.  For each listed column
  // (cols[k], or from + k without a list) that is continuous and not fixed
  // (lower < upper):
  //  - a pair dual gets every model-infinite side as infinite;
  //  - a pair primal keeps the domain's bounds: the complementarity probe's
  //    forced-side LPs and the node LPs of pair trees need its derived
  //    bounds (knapsack interdiction closes its root in the probe with
  //    them, and its node LPs cost about 30 % more without them);
  //  - any other column that the model leaves one-sided gets its free side
  //    as infinite;
  //  - any other column free in the model keeps a derived bound only while
  //    it has one: with both sides derived the LP gets the upper one and
  //    the lower side infinite.  The choice of the upper side is measured,
  //    not structural: on the satellites models, the far bounds that the
  //    infinite bound range derives on free columns are mostly lower sides
  //    (236 of 257 on satellites1-25), and the tighter ones are mostly
  //    upper sides.  The rule is not monotone: a
  //    column with only a derived lower bound has it in the LP and loses
  //    it once an upper bound is derived.  That only loosens the LP; the
  //    simplex re-places a nonbasic column whose side becomes infinite
  //    (TestBeersObjectLpCalls, LpIfaceConformanceEdits).
  // Bounds that propagation derives on such sides stay in the domain, which
  // propagates, prunes and analyses conflicts with them.  In the LP they
  // are mostly far from the LP point and box the column: the dual simplex
  // then starts far from feasibility (the satellites root LP) and needs
  // more iterations per node LP (the clique-interdiction trees).  A fixed
  // column, e.g. a pair branching decision, is passed as it is.
  void keepModelFreeSides(HighsInt num, const HighsInt* cols, HighsInt from,
                          double* lower, double* upper);
  // Columns whose LP bounds keepModelFreeSides left looser than the
  // domain's at the last model load.
  HighsInt numFreeSideCols() const { return free_sides_.num_free_side_cols; }
  // Pass the domain's column bounds to the LP as they are, and stop
  // applying keepModelFreeSides on this relaxation until the next model
  // load.  Returns true iff some
  // column's LP bound was looser than the domain's.  For an unbounded
  // answer: a bound that the LP leaves out (from complementarity
  // propagation, probing, a conflict or the cutoff) can be all that blocks
  // an improving direction, so the answer is checked against the domain's
  // bounds before any status is claimed.
  bool passDomainBoundsExactly(const VariableDomain& domain);
  void changeRowBoundsRange(HighsInt from, HighsInt to, const double* lower,
                            const double* upper) {
    lpsolver.changeRowsBounds(from, to, lower, upper);
  }
  void changeColCostsRange(HighsInt from, HighsInt to, const double* cost) {
    lpsolver.changeColsCost(from, to, cost);
  }
  // Writable views of the last solution (Highs::mutableSolutionVector).
  std::vector<double>& mutableColValues() {
    return lpsolver.mutableSolutionVector(BeersSimplexVector::kColValue);
  }
  std::vector<double>& mutableColDuals() {
    return lpsolver.mutableSolutionVector(BeersSimplexVector::kColDual);
  }

  // ---- Configuration -------------------------------------------------------
  // LP presolve of the following solves (sticky).
  void setPresolve(bool on);
  // Solver log output of the following solves (sticky).
  void setOutput(bool on);
  // Primal feasibility tolerance of the following solves (sticky), and the
  // configured value (relaxationSettings: mip_feasibility_tolerance).
  void setPrimalFeasibilityTolerance(double tol);
  double primalFeasibilityTolerance() const {
    return solve_settings_.lp.primal_feasibility_tolerance;
  }
  // The simplex variant of the following simplex solves (sticky):
  // kDualSimplex or kPrimalSimplex.
  void setSimplexMethod(LpMethod method);
  // The method the LP falls back on when a solve names none.  run() always
  // names one, so this only records a caller's intent (the fresh LP of
  // NodeSearch's last-resort re-evaluation asks for barrier).
  void setDefaultMethod(LpMethod method);
  // No intra-solve parallelism for the node LPs after the root LP
  // (LpSettings::parallel off, sticky).
  void setSerialNodeLps();
  // An option of the solver object outside the neutral settings, path and
  // performance only: no bound perturbation in primal simplex (the
  // feasibility pump's LP).  A no-op on other LPs.
  void disablePrimalBoundPerturbation();
  // Absolute stop on effort() for the following simplex solves (sticky);
  // kHighsInf = none.  A stopped solve has status kWorkLimit (run() returns
  // kError).
  void setWorkDeadline(double deadline) { solve_settings_.work_deadline = deadline; }

  const BranchAndBound& getMipSolver() const { return mipsolver; }

  HighsInt getNumModelRows() const { return mipsolver.numRow(); }

  HighsInt numRows() const { return lpsolver.getNumRow(); }

  HighsInt numCols() const { return lpsolver.getNumCol(); }

  HighsInt numNonzeros() const { return lpsolver.getNumNz(); }

  void addCuts(HighsCutSet& cutset);

  void performAging(bool deleteRows = false);

  void notifyCutPoolsLpCopied(HighsInt n);

  void removeObsoleteRows(bool notifyPool = true);

  void removeWorkerSpecificRows();

  void removeCuts(HighsInt ndelcuts, std::vector<HighsInt>& deletemask);

  void removeCuts();

  void flushDomain(VariableDomain& domain, bool continuous = false);

  bool hasDualProof() const { return hasdualproof; }

  void getDualProof(const HighsInt*& inds, const double*& vals, double& rhs,
                    HighsInt& len) {
    inds = dualproofinds.data();
    vals = dualproofvals.data();
    rhs = dualproofrhs;
    len = dualproofinds.size();
  }

  bool computeDualProof(const VariableDomain& globaldomain, double upperbound,
                        std::vector<HighsInt>& inds, std::vector<double>& vals,
                        double& rhs, bool extractCliques = true) const;

  // True if a complementarity row pair's bounds are node-locally pinned in
  // the current LP; dual proofs are then only subtree-valid and must not be
  // stored/used globally.
  bool rowBoundsLocallyModified() const;
  bool rowBoundsLocallyModified(const VariableDomain& baseline) const;

  bool computeDualInfProof(const VariableDomain& globaldomain,
                           std::vector<HighsInt>& inds,
                           std::vector<double>& vals, double& rhs) const;

  Status resolveLp(VariableDomain* domain = nullptr);

  // The option block every relaxation instance gets, in two parts.  Shared
  // with the SD root aggregate's plain-LP probe so that LP is solved the way
  // the root LP is (docs/root_lp_racing.md: opm2-z10-s4 probe 62 s vs root
  // LP 19 s on the same LP under a default Highs).
  // The neutral part (output off, seed, feasibility tolerances), for any
  // LP.
  static LpSettings relaxationSettings(const BeersOptions& mip_options);
  // The part outside the neutral settings, on the LP's solver object: it
  // forwards the MIP's
  // simplex_update_limit and simplex_scale_strategy to the LP, each after
  // dropping the simplex solver's retained states.
  static void applyRelaxationTuning(Highs& lp, const BeersOptions& mip_options);

  Status run(bool resolve_on_error = true);

  // Root LP racing (bilevel-only; docs/root_lp_racing.md).  At the main
  // MIP's first root solve (with or without a basis), dual simplex runs
  // alone for a static grace period; if it has not finished, an IPX
  // lane starts cold on a private copy of the LP and the first optimal
  // finisher wins.  runRootRace returns the call status of the solve that
  // left its result in lpsolver (an IPM winner's basis has been installed
  // and re-solved warm); `warm_start`: the dual starts from the basis the
  // LP holds.
  bool rootRaceEligible(bool valid_basis, bool use_simplex,
                        bool log_reason = true) const;
  const LpSolveResult& runRootRace(const LpSolveRequest& request,
                                   bool warm_start);

  // The race on any LP object (the main root LP and the strong-duality
  // block's first root LP).  `lp` is copied for the lanes before
  // `dual_solve` runs the simplex on the caller's LP object; the flag it
  // receives stops that solve when a lane wins.  `what` names the LP in
  // the -V trace (empty for the main root LP); `dual_label` names the
  // simplex method.
  struct RaceOutcome {
    LpSolveResult dual_result;
    double dual_wall = 0.0;
    bool raced = false;          // lanes were set up
    bool lanes_started = false;  // the grace passed with the dual running
    int winner = -1;             // 0: the dual, k: lane k, -1: none
    std::string lane_name;
    LpMethod lane_method = LpMethod::kBarrier;
    LpSolveResult lane_result;
    LpCount lane_finish_iterations = 0;
    double lane_ipm_wall = 0.0;
    double lane_crossover_wall = 0.0;
    LpBasis lane_basis;  // the winning lane's basis, statuses only
    // The race's work, booked nowhere yet (BeersObjectLp::accountWork
    // units): the winning lane's (0: no lane won), every lane's, and the
    // dual's race work with the account it belongs to.  bookRaceWork books
    // the one whose answer is used.
    double lane_work = 0.0;
    double lanes_work = 0.0;
    double dual_work = 0.0;
    double* dual_account = nullptr;
  };
  // Grace period: the dual runs alone this long before the lanes start
  // (wall clock).  `lane_finish_hints`: the hints under which the node-LP
  // engine finishes a barrier lane's crossover basis
  // (rootRaceFinishHints for the MIP's root LPs).  The race reads only the
  // options and the clock it is given.
  static constexpr double kRootRaceGraceSecs = 1.0;
  static RaceOutcome raceLp(
      const BeersOptions& options, const HighsTimer& timer,
      uint32_t lane_finish_hints, const HighsLp& lp,
      const LpSettings& lane_settings, double objective_cutoff,
      const std::function<LpSolveResult(const std::atomic<bool>*)>& dual_solve,
      const std::string& what, const std::string& dual_label,
      double grace = kRootRaceGraceSecs, BeersObjectLp* dual_lp = nullptr);
  // In the root LP race only the work of the participant whose answer is
  // used is booked: with `lane_answer_used` the winning lane's into
  // `lane_account` (root_race), else the dual's into its own account.  The
  // caller that chose the answer calls it once per race; the others' work
  // is reported under -V and booked nowhere.
  static void bookRaceWork(const BeersOptions& options, const RaceOutcome& race,
                           bool lane_answer_used, double* lane_account,
                           const std::string& what);
  static uint32_t rootRaceFinishHints(const BranchAndBound& mipsolver);
  // The reason shared by both races to stay out (nullptr: none): the
  // switch, an IPM request (mip_lp_solver), a sub-MIP, a restart, a model
  // without pairs, fewer than two threads, the size limit.
  static const char* raceGateReason(const BranchAndBound& mipsolver,
                                    double num_nz);
  // Rows appended to the model after the strong-duality block's first LP
  // when its basis seeds the root (-1: the root was not seeded from it).
  void setRootSeedLaterRows(HighsInt n) { root_lp_.seed_later_rows = n; }
  // The gate of the strong-duality block's own LPs (the first LP, the
  // extended formulation), named `what` in the -V trace: raceGateReason.
  static bool blockLpRaceEligible(const BranchAndBound& mipsolver,
                                  const HighsLp& lp, const char* what);
  // Whether the next run() would race: the same gate, evaluated on the
  // current basis and mip_lp_solver, without the -V "not racing" line.
  bool rootRaceWillArm() const;
  // Root LP methods at `threads`, in display order, "Dual simplex" first;
  // one entry means no race.
  static std::vector<std::string> rootLpMethods(const BeersOptions& options,
                                                HighsInt threads);
  // What solved the root LP, for the Root block's Relaxation row: the race
  // winner, else dual simplex (or the IPM mip_lp_solver asks for).
  // rootLpMethodIters() < 0 means the caller's own LP-iteration count is
  // the right figure (the method ran on lpsolver itself).
  void resetRootLpMethod();
  const std::string& rootLpMethod() const { return root_lp_.method; }
  HighsInt rootLpMethodIters() const { return root_lp_.method_iters; }
  // For an IPM winner: its IPM and crossover wall time, and crossover
  // iterations; rootLpCrossoverIters() < 0 when the winner was a simplex.
  double rootLpIpmTime() const { return root_lp_.ipm_time; }
  double rootLpCrossoverTime() const { return root_lp_.crossover_time; }
  HighsInt rootLpCrossoverIters() const { return root_lp_.crossover_iters; }
  // Called once, right after the next simplex solve returns (before run()
  // logs anything about its status); the live Root row stops here.
  void setRootLpDoneHook(std::function<void()> f) {
    root_lp_.done_hook = std::move(f);
  }

  const std::vector<std::pair<HighsInt, double>>& getFractionalIntegers()
      const {
    return fractionalints;
  }

  std::vector<std::pair<HighsInt, double>>& getFractionalIntegers() {
    return fractionalints;
  }

  double getObjective() const { return objective; }

  HighsInt iterationLimit() const {
    return solve_settings_.lp.iteration_limit >= kLpCountInf
               ? kHighsIInf
               : static_cast<HighsInt>(solve_settings_.lp.iteration_limit);
  }
  void setIterationLimit(HighsInt limit = kHighsIInf) {
    solve_settings_.lp.iteration_limit =
        limit >= kHighsIInf ? kLpCountInf : static_cast<LpCount>(limit);
    applySettings();
  }
  void setSolvedFirstLp(const bool solved_first_lp_) {
    this->solved_first_lp = solved_first_lp_;
  }
};

#endif
