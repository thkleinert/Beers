// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Run parameters and fixed values of the PADM heuristic.
// -----------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_PARAMETERS_CCT
#define PADM_HEURISTIC_PARAMETERS_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <atomic>
#include <functional>
#include <limits>

#include <beers/padm/time_traits.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace beers
{
  namespace padm_heuristic
  {

    /** @name  Fixed values of every PADM run. */
    //@{
    /// Maximum number of inner loop (ADM) iterations per penalty value.
    constexpr int    kMaxInnerIteration        = 100;
    /// Factor of a penalty parameter update.
    constexpr double kPenaltyParamUpdateFactor = 2.0;
    /// The run stops once the penalty parameter exceeds this value.
    constexpr double kMaxPenaltyParameter      = 1e6;
    /// Tolerance of the strong-duality error for bilevel feasibility.  The
    /// solver's addIncumbent tests each pair side against the MIP
    /// feasibility tolerance, so only near-exact KKT points survive.
    constexpr double kStrongDualityErrorTol    = 1e-8;
    /// Max-norm distance of two consecutive iterates that counts as a
    /// partial minimum.
    constexpr double kPartialMinimumTol        = 1e-6;
    /// Tolerance of the upper-level objective.
    constexpr double kRelObjectiveTolerance    = 1e-4;
    /// Relative improvement required per improvement round, i.e., the cut
    /// is cu^T x + du^T y <= best_ub - eps * max(1, |best_ub|).
    constexpr double kObjectiveCutRelEps       = 1e-2;
    /// After this many consecutive penalty updates with unchanged iterates
    /// the run stops (PadmHeuristic::stalled_out).
    constexpr int    kStalledPenaltyStop       = 3;
    //@}

    /// The inputs of one PADM run, set by its caller.
    class Parameters
    {
    public:

      /** @name  Type definitions. */
      //@{
      using Real     	   = double;
      using IntValue       = int;
      using Count    	   = int;

      using TimeTraits   = beers::TimeTraits;
      using TimeDuration = typename TimeTraits::TimeDuration;
      //@}

      /** @name  Getter methods. */
      //@{
      TimeDuration time_limit()                   const { return time_limit_; }
      /// > 0 replaces the wall-clock stop with a deterministic work budget
      /// (cumulative synthetic ticks across both ADM solvers).
      double       tick_limit()                   const { return tick_limit_; }
      /// > 0: once the run holds a point of its own, its tick budget falls
      /// to min(tick_limit(), the ticks spent up to that point + this)
      /// (PadmHeuristic::tick_budget).  A run the heuristic ledger admitted
      /// on its no-point account sets it to what the point account has
      /// left: the no-point account buys a first point, the improvement
      /// rounds after it are the point account's.
      double       point_tick_limit()             const { return point_tick_limit_; }
      /// The same in wall seconds, for wall mode (> 0: armed).
      double       point_time_limit()             const { return point_time_limit_; }
      /// > 0 arms a PROGRESS probe: if the run has not completed a single ADM
      /// alternation once this many ticks are spent, it never will within any
      /// budget we would grant, so abort instead of spending the rest.
      ///
      /// Measured on the 31 large pure-continuous LP-LP instances where PADM
      /// returns nothing: 28 of them report iters=0 at the 0.1*TL cap AND
      /// still iters=0 at 4x that cap -- the two cold sub-LP solves alone
      /// exceed any budget.  The probe must not be too tight, though: the
      /// runs that DO succeed reach iters=2 only at 15-25s of a 30s cap
      /// (sing44_0_100 19.1s, sing326_0_100 18.6s, co-100_0_100 22.3s,
      /// nursesched-medium-hint03_0_100 25.5s), so the probe measures only
      /// "did the FIRST alternation land", never how many followed.
      double       probe_tick_limit()             const
      { return probe_tick_limit_; }
      /// Maximum number of iterations.  The same count is the stability
      /// stop: a feasible iterate whose upper-level objective has not
      /// improved for this many iterations ends the run or starts an
      /// improvement round (PadmHeuristic::act_on_iterate).
      Count	    max_iteration()		   const { return max_iteration_; }
      Real	    penalty_param()		   const { return penalty_param_; }
      bool          objective_cut()                const { return objective_cut_; }
      /// Tick-clamp EVERY LP block solve to the run's remaining tick budget
      /// (tick_limit() minus the ticks used), not only the probe's first
      /// alternation, so the tick budget -- never the wall -- is what ends
      /// the run.  For the root PADM lanes and, under BEERS_DETERMINISTIC,
      /// the serial root path and node PADM (whose only wall stop there is
      /// the global deadline).  A block solve that crossed the budget and
      /// was judged only afterwards ran 298 s on a 15 s budget
      /// (docs/determinism.md, "Root-PADM work budget").  A MIP
      /// 1st block cannot be tick-clamped (PadmReformulation::solve_1st)
      /// and keeps its wall time limit, so it is not bounded by it.
      bool          clamp_every_solve()            const { return clamp_every_solve_; }
      /// Record the instance's warm state after the run's first ADM
      /// iteration (PadmReformulation::save_warm_state), for a later run on
      /// the same instance that must not depend on how this one ended.
      bool          record_warm_state()            const { return record_warm_state_; }
      /// The caller's closed-gap stop on an upper-level objective of this
      /// run (cu^T x + du^T y): true when a point of that objective is
      /// optimal within the solver's gap tolerances against the global dual
      /// bound (heuristicGapClosed).  The run then starts no improvement
      /// round (PadmHeuristic::act_on_iterate).  Unset: never.
      bool          gap_closed(Real objective)     const
      { return gap_closed_ && gap_closed_(objective); }
      /// Whether effort_limit is set.
      bool          has_effort_limit()             const
      { return effort_limit_ != nullptr; }
      /// What effort_limit leaves this run now (+inf: no limit): effort
      /// seconds under a tick budget, wall seconds otherwise, both since
      /// resume().
      Real          effort_left()                  const
      {
	return effort_limit_
	  ? effort_limit_->load(std::memory_order_relaxed) - effort_before_
	  : std::numeric_limits<Real>::infinity();
      }
      //@}

      /** @name  Setter methods. */
      //@{
      Parameters& max_iteration(IntValue max_iter)
      { max_iteration_ = max_iter; return *this; }

      Parameters& tick_limit(double v) { tick_limit_ = v; return *this; }
      Parameters& point_tick_limit(double v) { point_tick_limit_ = v; return *this; }
      Parameters& point_time_limit(double v) { point_time_limit_ = v; return *this; }

      /// > 0 aborts the run if NO ADM alternation has completed by the time
      /// this many ticks are spent.  See probe_tick_limit().
      Parameters& probe_tick_limit(double v)
      { probe_tick_limit_ = v; return *this; }
      /// Seconds, stored at full precision: time_limit(0.5) means half a
      /// second.
      Parameters& time_limit(const Real& seconds)
      { time_limit_ = TimeDuration(seconds); return *this; }

      Parameters& initial_penalty_param(const Real& initial_penalty_param)
      { penalty_param_ = initial_penalty_param; return *this; }

      Parameters& objective_cut(bool objective_cut)
      { objective_cut_ = objective_cut; return *this; }

      Parameters& clamp_every_solve(bool v)
      { clamp_every_solve_ = v; return *this; }
      Parameters& record_warm_state(bool v)
      { record_warm_state_ = v; return *this; }
      Parameters& gap_closed(std::function<bool(Real)> test)
      { gap_closed_ = std::move(test); return *this; }
      /// A limit on the effort that another thread may lower during the run
      /// (not owned; nullptr: none), in the units of effort_left().
      /// `before`: the effort that already counts against it when the run
      /// starts.
      Parameters& effort_limit(const std::atomic<double>* limit, Real before)
      { effort_limit_ = limit; effort_before_ = before; return *this; }
      //@}


    private:

      /// Maximum number of iterations.
      Count max_iteration_ = Count(10000);

      /// Time limit
      TimeDuration time_limit_ = std::chrono::seconds(300);
      double       tick_limit_ = 0.0;
      double       point_tick_limit_ = 0.0;
      double       point_time_limit_ = 0.0;
      double       probe_tick_limit_ = 0.0;

      /// Penalty start parameter
      Real penalty_param_ = Real(1);

      /// Improvement phase: cut off the incumbent upper-level objective value
      /// and continue alternating instead of terminating (requires linear
      /// upper-level objective)
      bool objective_cut_ = false;

      /// Tick-clamp every block solve (see clamp_every_solve()).
      bool clamp_every_solve_ = false;

      /// See record_warm_state().
      bool record_warm_state_ = false;

      /// See gap_closed().
      std::function<bool(Real)> gap_closed_;

      /// See effort_limit().
      const std::atomic<double>* effort_limit_ = nullptr;
      Real effort_before_ = Real(0);

    }; // class Parameters

  } // namespace padm_heuristic

} // namespace beers

#endif // PADM_HEURISTIC_PARAMETERS_CCT

// Local Variables:
// mode:C++
// End:
