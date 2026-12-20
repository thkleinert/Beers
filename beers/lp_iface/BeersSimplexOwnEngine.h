// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The own-engine part of the engine implementation of the simplex solver
// (BeersSimplex.h)
//
// The engine implementation's own engine (beers::lp::DualSimplex) over the
// solver object's LP: the solves of every kind of the object's skeleton
// (solve(kind)) and the direct path of resolve, with the direct answer's
// parts held back until exported; the basis installs and repairs for the
// object; the object's edits as the engine follows them (the edit log of
// bound and cost edits, reloads after structural edits, rows appended in
// place); the services of its own factor (basic variables, solves with B,
// rows of B^-1, the basis condition, the dual steepest-edge weights), the
// saved iterate, the work clocks and the statistics record of the last
// solve. The routes-host part (BeersSimplexRoutesHost.h) answers what the
// engine's routes take; BeersSimplex delegates each service to one of the
// two. The ray records and the counts are BeersSimplex's; this part writes
// them through the references it is built with.
#ifndef LP_IFACE_BEERS_SIMPLEX_OWN_ENGINE_H_
#define LP_IFACE_BEERS_SIMPLEX_OWN_ENGINE_H_

#include <cstdint>
#include <memory>
#include <vector>

#include "beers/lp_iface/BeersLpEditLog.h"
#include "beers/lp_iface/LpSolverTypes.h"
#include "beers/lp_data/BeersSimplexSolver.h"
#include "lp_data/HStruct.h"
#include "simplex/SimplexStruct.h"

namespace beers { namespace lp {
class DualSimplex;
struct Checkpoint;
struct Request;
struct Result;
}}

// What the engine implementation did so far (BeersSimplex::counts(), for
// tests and the route tally).
struct BeersSimplexCounts {
  int64_t solves = 0;      // solve(kind) calls
  int64_t kinds[5] = {};   // ... by BeersSimplexSolveKind
  int64_t direct = 0;      // resolves answered directly
  int64_t skeleton = 0;    // resolves passed to the object's skeleton
  int64_t unanswered = 0;  // solves and direct answers left unanswered
  int64_t exports = 0;     // exportParts calls
  int64_t loads = 0;       // engine loads of an LP
  int64_t row_appends = 0;  // added rows appended to the loaded LP
  int64_t warm = 0;        // solves from the engine's own state
  int64_t from_basis = 0;  // solves from the object's (or a given) basis
  int64_t from_slack = 0;  // solves from the slack basis
  int64_t primal_retries = 0;  // dual paths retried by the primal simplex
  int64_t repairs = 0;     // bases installed or repaired for the object
  int64_t iterations = 0;
  int64_t routed = 0;      // resolves the routes answered or declined
  int64_t route_passes = 0;  // hinted resolves the routes left to this one
};

class BeersSimplexOwnEngine {
 public:
  BeersSimplexOwnEngine(BeersSimplexCounts& counts, HighsRayRecord& dual_ray,
                        HighsRayRecord& primal_ray);
  ~BeersSimplexOwnEngine();
  BeersSimplexOwnEngine(const BeersSimplexOwnEngine&) = delete;
  BeersSimplexOwnEngine& operator=(const BeersSimplexOwnEngine&) = delete;

  // An engine answer the object may report (its model status:
  // lp_iface_conversions::modelStatusOfEngine); anything else is left
  // unanswered.
  static bool answered(const beers::lp::Result& res);

  // solve(kind) once the routes handed their live state over and the call
  // is counted: the engine's solve of the object's LP of that kind, its
  // answer into the object's basis, solution, info and model status.
  HighsStatus solve(HighsLpSolverObject& solver_object,
                    BeersSimplexSolveKind kind);
  // The direct path of resolve (a lean wrapper that holds every part of
  // the answer back).
  HighsStatus directResolve(BeersSimplexResolveState& state,
                            const BeersSimplexRequest& request);
  // The held-back parts of the last direct answer, exported by
  // BeersSimplex::exportParts until the next resolve or clear().
  const HighsSolution& heldSolution() const { return held_solution_; }
  HighsBasis& heldBasis() { return held_basis_; }
  void exportHeld(uint8_t parts, HighsSolution& solution,
                  HighsBasis& basis) const;

  void clear();
  void invalidate();
  // A bound or cost edit (kind 0 columns, 1 rows, 2 costs) into the edit
  // log; a structural edit (reload at the next solve); rows added to the
  // object's LP (appended in place when the engine holds the incumbent's
  // state, else a structural edit); a rewrite of the LP around a solve
  // (reload, the ray records kept); a basis set from outside.
  void noteEdits(int kind, const HighsLp& lp,
                 const HighsIndexCollection& changed);
  void structuralEdit();
  void appendRows(const HighsLp& lp, const HighsSparseMatrix& new_rows);
  void lpRewritten();
  void newBasis() { basis_replaced_ = true; }

  // A basis installed on the engine for the object: an alien or inexact
  // one completed and repaired by the engine's factor (statuses written
  // back), an exact one factored as it is.
  HighsStatus installBasis(const HighsLp& lp, const BeersOptions& options,
                           HighsBasis& basis);
  // The engine's own factor of the object's incumbent LP.
  bool ownInvert() const;
  // The services of the own factor (BeersSimplexSolver's, served when the
  // routes hold no live factor; basisInverseRow writes into a cleared
  // row_ep).
  const HighsInt* basicIndex() const;
  bool isNonbasic(HighsInt var) const;
  void basisSolve(const HighsLp& lp, HVector& vector, bool transpose);
  void basisInverseRow(const HighsLp& lp, HighsInt row, double value,
                       HVector& row_ep);
  double basisCondition(const HighsLp& lp, bool exact) const;
  const double* dualEdgeWeights() const;
  bool factorRowCompatible(HighsInt num_row) const;

  // The saved iterate (putIterate / getIterate).
  bool hasSaved() const { return has_saved_; }
  void putIterate();
  HighsStatus getIterate(HighsLp& lp, HighsBasis& basis);

  // The work clocks of the own engine's solves and basis installs, and
  // the statistics record of the last solve.
  double ticks() const { return ticks_; }
  double buildTicks() const { return build_ticks_; }
  const HighsSimplexStats& stats() const { return stats_; }

 private:
  // The engine's answer to one solve, in the engine's terms.
  struct Outcome;
  // Context of the per-iteration poll (the object's callback).
  struct PollContext;
  static bool pollCallback(void* data, LpCount iterations);

  // Loads lp into the engine unless it holds it already (same LP object,
  // no structural edit, same sense, offset and tolerances). foreign: lp is
  // not the object's incumbent LP (the presolved LP). false: the engine
  // refused the LP (no state).
  bool prepare(const HighsLp& lp, const BeersOptions& options, bool foreign);
  // One engine solve of the loaded LP from its own state (warm), from
  // start (when valid) or from the slack basis, with the given limits and
  // poll, then once more by the primal simplex when a dual path gave up.
  // direct: a direct answer (Highs::resolve), after which the edit log
  // is complete until the next solve.
  void runEngine(const HighsLp& lp, const HighsBasis* start, bool warm,
                 bool direct, int method, const beers::lp::Request& request,
                 Outcome& outcome);
  // Writes the engine's answer into solution and basis (at lp's
  // dimensions) and the ray records.
  void exportAnswer(const HighsLp& lp, const Outcome& outcome,
                    HighsSolution& solution, HighsBasis& basis);
  // The engine's statuses of the loaded LP as a HighsBasis (the HiGHS simplex's
  // convention for fixed variables: by the dual's sign).
  void engineBasis(HighsBasis& basis) const;
  // Whether basis has exactly the engine state's statuses.
  bool basisIsEngineState(const HighsBasis& basis) const;
  // The work clock follows the engine's iteration work.
  void chargeWork();
  void clearRayRecords();
  // The statistics of the last solve: the engine's totals at the last
  // work charge, and at the end of the solve before the current one (its
  // base)
  struct StatsTotals {
    int64_t iterations = 0, builds = 0;
  };
  void noteSolveStats();

  BeersSimplexCounts& counts_;
  HighsRayRecord& dual_ray_;
  HighsRayRecord& primal_ray_;
  std::unique_ptr<beers::lp::DualSimplex> ds_;
  // The LP the engine holds and what its load depended on.
  const HighsLp* loaded_lp_ = nullptr;
  bool foreign_ = false;   // the loaded LP is not the incumbent
  bool stale_ = true;      // a structural edit since the load
  bool state_ok_ = false;  // the engine's state is its last answer on it
  bool basis_replaced_ = false;  // onNewBasis since that answer
  int loaded_sense_ = 0;
  double loaded_offset_ = 0;
  double loaded_primal_tolerance_ = -1, loaded_dual_tolerance_ = -1;
  HighsInt loaded_seed_ = -1;
  // Bound and cost edits since the last engine solve: columns, rows,
  // costs. Complete (log_complete_) only from a direct answer on: the
  // skeleton's entries may write the LP in place without a hook.
  DirtySet dirty_{3};
  bool log_complete_ = false;
  WorkMeter meter_;
  double ticks_ = 0;
  // Basis installs for the object (formBasisAndFactor), in the units of a
  // factor build: the entries of the basis matrix factored
  double build_ticks_ = 0;
  // Held-back parts of the last direct answer: written here when the
  // answer is complete, exported by exportHeld until the next resolve
  // or clear().
  HighsSolution held_solution_;
  HighsBasis held_basis_;
  // The saved iterate (putIterate / getIterate).
  std::unique_ptr<beers::lp::Checkpoint> saved_;
  LpBasis saved_basis_;
  bool has_saved_ = false;
  uint64_t saved_generation_ = 0;
  // Basic variables by position, in the object's index type.
  mutable std::vector<HighsInt> basic_index_;
  HighsSimplexStats stats_;
  uint64_t stats_engine_ = 0;  // the engine's serial
  int64_t stats_key_ = -1;
  StatsTotals stats_seen_, stats_base_;
};

#endif  // LP_IFACE_BEERS_SIMPLEX_OWN_ENGINE_H_
