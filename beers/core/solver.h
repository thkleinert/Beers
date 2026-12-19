// -----------------------------------------------------------------------------
/// @file
/// @brief  LP-LP bilevel solver using HiGHS native complementarity branching.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_SOLVER_H
#define BEERS_SOLVER_H 1

#include <chrono>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <beers/core/status_codes.hpp>
#include <beers/lp_data/HighsOptions.h>
#include <beers/padm/relaxation_mode.h>

namespace beers
{
  class BilevelHeuristic;  // bilevel_heuristic.h
}

namespace beers
{
  namespace core
  {
    class KktReformulation;  // kkt_reformulation.h
    class SolverHeuristics;

    using RelaxationMode = beers::padm_heuristic::RelaxationMode;

    /**
     * @class Solver
     * @brief Delegates complementarity B&B entirely to HiGHS's MIP engine.
     *
     * Lower-level presolve
     * --------------------
     * Before the KKT reformulation is built, a follower-only presolve
     * (LLPresolve, beers/core/ll_presolve.hpp) applies C1.a duality
     * fixing, C1.b interval-FBBT dead/forced rows + bound releases, C1.c
     * elastic-chain lambda pins.  (C3, the lambda-ub FBBT on the dual
     * columns, runs in Presolver's complementarity tighten.)
     *
     * REGIME RULE: every certificate uses only follower rows + variable
     * boxes (leader integrality relaxed) -- leader ROWS are never imported
     * into a follower deduction (Kleinert/Manns/Schmidt/Weninger, EJCO
     * 2021, Fig. 1 catch).  Reductions are applied by bound pinning and
     * pair-registration skipping only; InstanceData is never structurally
     * shrunk, so no bilevel postsolve exists or is needed.
     * (full spec, env gates + rationale: docs/ll_presolve_spec.md)
     */
    class Solver
    {
    public:
      using Problem = KktReformulation;
      // The run's settings: the registered options, set through
      // HighsOptions::setOptionValue (its settings history is what the
      // solve reads; solver_options.md, "The options object").  A solve
      // that sets neither runs on one thread with a time limit of 3600 s.
      using Options = HighsOptions;

      // The types of KktReformulation::Real, ::Index and ::Count
      // (checked in solver.cpp).
      using Real    = double;
      using Index   = int;
      using Count   = int;

      using TimePoint = std::chrono::time_point<std::chrono::steady_clock>;

      // `problem` must outlive the solver.
      explicit Solver(Problem& problem);
      ~Solver();

      Solver() = delete;
      Solver(const Solver&) = delete;

      // Throws std::invalid_argument for a usage error (usage_error) or an
      // option written directly instead of through setOptionValue.
      void
      solve(const Options& options);

      // Register a user-defined bilevel heuristic (bilevel_heuristic.h).
      // Call BEFORE solve(); heuristics run in registration order within a
      // call point / root slot.  The solver shares ownership for the solve,
      // so the caller may keep its handle to read the heuristic's own state
      // afterwards.  Throws std::invalid_argument on a null pointer.
      void
      add_heuristic(std::shared_ptr<BilevelHeuristic> heuristic);

      // Outcome of the last solve(). Both native solving and preparation
      // early exits set this on every non-throwing path, so after
      // solve() returns it is never INPROGRESS. The app maps it to the
      // process exit status; a benchmark harness must be able to tell
      // "proven optimal" from "hit the wall" from "numerical trouble".
      StatusCode status() const { return status_; }
      Real       incumbent() const { return incumbent_; }
      Real       best_bound() const { return best_bound_; }
      Count      nodes_explored() const { return nodes_explored_; }

    private:

      // ------------------------------------------------------------------
      // Everything before HiGHS starts its MIP clock.  Private on purpose:
      // see the definition for why there is no public two-phase API.
      enum class PreparationOutcome { kReady, kInfeasible, kTimeLimit };
      struct PreparationResult {
        PreparationOutcome outcome;
        Real total;
        std::vector<std::pair<std::string, Real>> phases;
        std::string reason;
      };
      PreparationResult prepare(const Options& options);
      void report_preparation_exit(const PreparationResult& preparation);

      // Available after configure(); raw HiGHS overrides have been applied.
      Count configured_threads() const;

      // prepare() phases, in call order.  Purely mechanical split of the
      // former monolithic body; each phase closes with a stamp_phase call
      // naming the prep-timing sub-line it accounts for.
      // ------------------------------------------------------------------

      void
      stamp_phase(std::vector<std::pair<std::string, Real>>& prep_phases,
                  const char* label);

      // Phase 1: KKT build + presolve/structure reports.
      PreparationOutcome
      build_reformulation(const Options& options,
                  std::vector<std::pair<std::string, Real>>& prep_phases);

      // Phase 2: -R / lazy-SD / SD-exact cut configuration + strategy-value
      // root cuts.
      void
      add_root_cuts(const Options& options,
                     std::vector<std::pair<std::string, Real>>& prep_phases);

      // Phase 3: root-heuristic (PADM / greedy / rounding) wiring.
      void
      setup_heuristics(const Options& options,
                       std::vector<std::pair<std::string, Real>>& prep_phases);

    public:

      static std::string exit_msg(StatusCode code);

      // The Beers version (the beers-vX.Y.Z git tags, falling back to
      // beers/VERSION; see beers/cmake/beers-version.cmake), compiled into
      // the library (version.cpp), so every caller's log header names it.
      static const std::string& version();
      static std::string copyright()
      {
        return "(c) Thomas Kleinert, Henri Lefebvre, Martin Schmidt";
      }

      static std::string algorithm_info();

      // ------------------------------------------------------------------
      // Grouped run-configuration banner (Model / Search / Cuts / Heuristics
      // / Overrides). Static and problem-free on purpose: the app prints it
      // BEFORE the instance load, so a multi-minute MPS/aux parse on a large
      // instance is not indistinguishable from a hang (no output at all
      // until SIGKILL). Everything below it in the log (structure report,
      // presolve, tree, solving report) comes from HiGHS internals.
      // ------------------------------------------------------------------
      // `preset_label` names the --preset the run started from ("" for
      // none), with " (overridden: ...)" for the names the command line set
      // again.
      static void
      print_config_banner(const Options& options, RelaxationMode relaxation,
                          const std::string& preset_label = "");

      // A usage error in the option settings ("" if none): an option
      // written directly instead of through setOptionValue, an infinite
      // follower budget, or an explicit `on` of a parallel feature control
      // in a run with one thread.  (A setting the options refuse never
      // reaches the history: setOptionValue reports it.)  The app checks it
      // before the banner; solve() throws it.
      static std::string
      usage_error(const Options& options);

      // Whether the options ask for the verbose run log (the option
      // bilevel_verbose, the command line's -V).  solve() and
      // print_config_banner() open their VerboseScope with it; a program
      // that wants its model construction logged the same way opens one
      // with it around construction and solve, as the executable does.
      static bool
      run_verbose(const Options& options);

      // The usage-error line of a setting the options refuse
      // (Options::setOptionValue returned kError), as the executable and the
      // C API print it: the bilevel_ name of an option Beers added under
      // the mip_ prefix, else "Error: option: unknown option name or
      // invalid value in 'name=value'.".
      static std::string
      option_setting_error(const std::string& name, const std::string& value);

    private:

      // ------------------------------------------------------------------
      // Native HiGHS MIP B&B (complementarity branching inside HiGHS)
      // ------------------------------------------------------------------

      void
      run_native_bnb(const Options& options, Real prep_total);

      // ---- Data ----
      Problem&      problem_;
      // The heuristics' state and their hook on problem_'s KKT model
      // (solver_heuristics.h); lives as long as the solver, so the hook
      // outlives every run_mip.
      std::unique_ptr<SolverHeuristics> heuristics_;
      StatusCode   status_;
      Real          incumbent_;
      Real          best_bound_;
      Count         nodes_explored_;

      TimePoint    time_start_;
      // The run's time limit (the option time_limit, -t) and the budget of
      // the follower-unboundedness check, resolved at the entry of solve().
      Real          time_limit_ = Real(3600);
      Real          follower_budget_ = Real(1);
      TimePoint    phase_start_;  //< rolling start of the current prep phase
      Real          kkt_build_secs_ = Real(0);  //< the "reformulation" phase

    }; // class Solver

  } // namespace core
} // namespace beers

#endif // BEERS_SOLVER_H
