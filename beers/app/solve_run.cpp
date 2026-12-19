// -----------------------------------------------------------------------------
/// @file
/// @brief  The solve steps of the executable's main (run_steps.h): the
///         solver options, the banner, the instance, the solve and the exit
///         status.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <iostream>
#include <string>

#include <beers/core/kkt_reformulation.h>
#include <beers/core/solver.h>
#include <beers/core/status_codes.hpp>
#include <beers/util/log_layout.hpp>
#include <beers/data/file_handling.hpp>
#include <beers/data/default_exception.hpp>

#include "run_steps.h"

namespace beers { namespace app {

StepResult
build_solver_options(const RunSettings& run, core::Solver::Options& options)
{
  // The settings in the order of their precedence, the later one winning:
  // the dedicated flags (their defaults when not given), the preset's
  // settings, the command line's in order, and --memory-limit last.  A
  // setting the options refuse is a usage error, in that order.
  std::string errors;
  const auto set = [&](const std::string& name, const std::string& value,
                       OptionSource source) {
    if (options.setOptionValue(name, value, source) != HighsStatus::kOk)
      errors += beers::core::Solver::option_setting_error(name, value);
  };
  const OptionSource dedicated = OptionSource::kDedicated;
  set("threads", std::to_string(run.threads), dedicated);
  set("time_limit", std::to_string(run.time_limit), dedicated);
  set("presolve", run.presolve, dedicated);
  set("random_seed", std::to_string(run.random_seed), dedicated);
  if (options.setOptionValue("bilevel_follower_unboundedness_time_limit",
                             run.follower_unboundedness_time_limit,
                             dedicated) != HighsStatus::kOk)
    errors += beers::core::Solver::option_setting_error(
      "bilevel_follower_unboundedness_time_limit",
      std::to_string(run.follower_unboundedness_time_limit));
  if (!run.branching_policy.empty())
    set("bilevel_complementarity_branching_policy", run.branching_policy,
        dedicated);
  for (const auto& kv : run.preset_options)
    set(kv.first, kv.second, OptionSource::kPreset);
  for (const auto& kv : run.highs_options)
    set(kv.first, kv.second,
        kv.dedicated ? dedicated : OptionSource::kExplicit);
  if (run.memory_limit_gb > 0.0)
    set("bilevel_max_tree_memory", std::to_string(run.memory_limit_gb * 1024.0),
        dedicated);
  if (!errors.empty())
    {
      std::cerr << errors;
      return kExitError;
    }

  const std::string usage = core::Solver::usage_error(options);
  if (!usage.empty())
    {
      std::cerr << usage;
      return kExitError;
    }
  return std::nullopt;
}

void
print_banner(const core::Solver::Options& options, const RunSettings& run)
{
  // Banner BEFORE the instance load (see print_config_banner).
  core::Solver::print_config_banner(options, run.relaxation, run.preset_banner);
  std::cout << std::flush;
}

core::KktReformulation
load_model(const RunSettings& run)
{
  using FileHandling = beers::util::FileHandling;
  std::string mps = FileHandling::get_mps_filename(run.instance_path);
  std::string aux = FileHandling::get_aux_filename(run.instance_path);
  // Title and source BEFORE the parse: on a large .mps.gz this is the
  // only output for as long as the parse takes, and a reader needs to
  // see WHICH phase is running, not learn afterwards that it ran.
  std::cout << beers::util::log_title("Instance")
            << beers::util::log_row("File", mps) << std::flush;
  beers::util::log_phase_begin();
  return core::KktReformulation(mps, aux, run.relaxation);
}

void
report_model(const core::KktReformulation& problem, const RunSettings& run)
{
  // Read time + per-level dimensions as one block, right after the load,
  // so the phase change is visible in the log before the KKT build
  // starts.  LP-LP relaxes both levels' integrality, MIP-LP keeps the
  // upper level integer -- the counts are reported as the solved
  // reformulation sees them.  The structural DIAGNOSTICS (coupling,
  // interdiction detector) stay inside solve() under -V, since they need
  // the built model.
  problem.instance_data().report_dimensions(
      /*ul_relaxed=*/run.relaxation == core::RelaxationMode::LP_LP,
      /*ll_relaxed=*/true);
  std::cout << beers::util::log_phase_close() << "\n"
            << std::flush;
}

core::StatusCode
solve_model(core::KktReformulation& problem, const core::Solver::Options& options)
{
  core::Solver solver(problem);
  solver.solve(options);
  // Correctness verification happens inside the native MIP solver
  // (BranchAndBound::cleanupSolve, "compl. viol." lines).
  return solver.status();
}

int
exit_code_of(core::StatusCode status)
{
  using SC = beers::core::StatusCode;
  switch (status)
    {
    case SC::OPTIMAL:     return kExitOptimal;
    case SC::INFEASIBLE:  return kExitInfeasible;
    case SC::TIME_LIMIT:  return kExitTimeLimit;
    case SC::MEMORY_LIMIT: return kExitMemoryLimit;
    case SC::SOLUTION_LIMIT: return kExitSolutionLimit;
    case SC::OBJECTIVE_TARGET: return kExitObjectiveTarget;
    case SC::UNBOUNDED_RELAXATION: return kExitUnboundedRelaxation;
    case SC::UNBOUNDED:   return kExitUnbounded;
    case SC::NUMERIC:     return kExitNumeric;
    case SC::SUBOPTIMAL:  return kExitSuboptimal;
    case SC::INPROGRESS:  return kExitInProgress;
    }
  return kExitNumeric;
}

int
run_solve(const RunSettings& run)
{
  try
    {
      core::Solver::Options options;
      if (const StepResult stop = build_solver_options(run, options))
        return *stop;
      // The option bilevel_verbose (-V) decides the run's verbosity, from
      // the configuration banner before the instance load to the end of
      // the solve.
      const beers::util::VerboseScope verbose_scope(
        core::Solver::run_verbose(options));
      print_banner(options, run);
      core::KktReformulation problem = load_model(run);
      report_model(problem, run);
      return exit_code_of(solve_model(problem, options));
    }
  catch (const beers::util::DefaultException& e)
    {
      std::cerr << "\nEXCEPTION IN " << e.where() << ": " << e.message()
                << "\n\n";
      return kExitError;
    }
  catch (const std::exception& e)
    {
      std::cerr << "\nEXCEPTION: " << e.what() << "\n\n";
      return kExitError;
    }
  catch (...)
    {
      std::cerr << "\nUNDEFINED_EXCEPTION\n";
      return kExitError;
    }
}

}} // namespace beers::app
