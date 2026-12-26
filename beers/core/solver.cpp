// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for Solver (see solver.h): the
///         end-to-end driver -- model setup, cut/heuristic configuration, the
///         config banner, and the native complementarity branch-and-bound run.
///         Trivial result accessors stay inline in the header.
// -----------------------------------------------------------------------------

#include <beers/core/solver.h>
#include <beers/core/bilevel_heuristic.h>
#include <beers/core/kkt_reformulation.h>
#include <beers/core/kkt_model.h>
#include <beers/core/solver_heuristics.h>

#include <beers/lp_data/EnvironmentCheck.h>
#include <beers/core/feature_control_banner.h>
#include <beers/lp_data/FeatureControlTable.h>
#include <beers/lp_data/SolverLogSink.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#if defined(_WIN32)
#include <stdlib.h>   // _environ, for the env-knob report in solve()
#elif defined(__APPLE__)
#include <crt_externs.h>  // _NSGetEnviron(); macOS headers never declare environ
#else
#include <unistd.h>   // environ, for the env-knob report in solve()
#endif

#include <beers/util/env_flag.hpp>
#include <beers/util/env_snapshot.h>
#include <beers/util/log_layout.hpp>
#include "beers/lp_iface/LpRouteTally.h"
#include "beers/bnb/LpRelaxation.h"
#include "beers/bnb/ComplementarityBranching.h"
#include "beers/util/MemoryProbe.h"

using namespace beers::bnb;

namespace beers
{
  namespace core
  {
    namespace
    {
      using SettingList = std::vector<OptionSetting>;

      // The value of a bool option of `settings` as the options read it (the
      // last setting; `fallback` when the list does not set it).
      bool listed_bool(const SettingList& settings, const char* name,
                       bool fallback)
      {
        bool value = fallback;
        for (const OptionSetting& s : settings)
          if (s.name == name)
            {
              if (s.kind == OptionSetting::Kind::kBool)
                {
                  value = s.bool_value;
                  continue;
                }
              const std::size_t b = s.value.find_first_not_of(" \t");
              const std::size_t e = s.value.find_last_not_of(" \t");
              boolFromString(b == std::string::npos
                               ? std::string()
                               : s.value.substr(b, e - b + 1),
                             value);
            }
        return value;
      }

      // A solver default in front of the history.
      OptionSetting solver_default(const char* name, OptionSetting::Kind kind,
                                   HighsInt int_value, double double_value)
      {
        OptionSetting s;
        s.name = name;
        s.kind = kind;
        s.int_value = int_value;
        s.double_value = double_value;
        s.value = kind == OptionSetting::Kind::kInt
                      ? std::to_string((long long)int_value) : "3600";
        s.source = OptionSource::kDedicated;
        return s;
      }

      // The run's settings in the order the solver applies them: one
      // thread and a time limit of 3600 s in front where the history names
      // neither, then the history.
      SettingList run_settings(const BeersOptions& options)
      {
        SettingList list;
        bool threads = false, time_limit = false;
        for (const OptionSetting& s : options.settings())
          {
            threads = threads || s.name == "threads";
            time_limit = time_limit || s.name == "time_limit";
          }
        if (!threads)
          list.push_back(solver_default("threads", OptionSetting::Kind::kInt,
                                        1, 0.0));
        if (!time_limit)
          list.push_back(solver_default("time_limit",
                                        OptionSetting::Kind::kDouble, 0, 3600.0));
        list.insert(list.end(), options.settings().begin(),
                    options.settings().end());
        return list;
      }

      // The history without the settings of dedicated flags and setters:
      // the settings the banner lists (Options and Overrides rows) and the
      // explicit and preset tests read.
      std::vector<const OptionSetting*> listed_settings(const BeersOptions& options)
      {
        std::vector<const OptionSetting*> list;
        for (const OptionSetting& s : options.settings())
          if (s.source != OptionSource::kDedicated) list.push_back(&s);
        return list;
      }

      // An option written directly instead of through setOptionValue: its
      // value is not what the history gives.  "" when every option is.
      // A double in the classic locale, whatever the program's locale.
      std::string classic_number(double value)
      {
        std::ostringstream out;
        out.imbue(std::locale::classic());
        out << std::setprecision(17) << value;
        return out.str();
      }

      // The settings a solve cannot take, as the command line words them:
      // every setting the options refused, then every option whose value
      // no setting of the history gives (a field written directly, an
      // object reset or copied from a solver object).  "" when there are
      // none.
      std::string settings_error(const BeersOptions& options)
      {
        std::string msg;
        for (const RefusedOptionSetting& r : options.refusedSettings())
          msg += "Error: option: unknown option name or invalid value in '" +
                 r.name + "=" + r.value + "'.\n";
        BeersOptions replayed;
        // Accepted once already: the history holds only accepted settings.
        for (const OptionSetting& s : options.settings())
          (void)replaySetting(replayed, s);
        for (std::size_t i = 0; i < options.records.size(); ++i)
          {
            const OptionRecord* a = options.records[i];
            const OptionRecord* b = replayed.records[i];
            bool same = true;
            std::string value;
            switch (a->type)
              {
              case HighsOptionType::kBool:
                {
                  const bool x = *static_cast<const OptionRecordBool*>(a)->value;
                  same = x == *static_cast<const OptionRecordBool*>(b)->value;
                  value = x ? "true" : "false";
                }
                break;
              case HighsOptionType::kInt:
                {
                  const HighsInt x = *static_cast<const OptionRecordInt*>(a)->value;
                  same = x == *static_cast<const OptionRecordInt*>(b)->value;
                  value = std::to_string((long long)x);
                }
                break;
              case HighsOptionType::kDouble:
                {
                  const double x = *static_cast<const OptionRecordDouble*>(a)->value;
                  const double y = *static_cast<const OptionRecordDouble*>(b)->value;
                  same = x == y || (std::isnan(x) && std::isnan(y));
                  value = classic_number(x);
                }
                break;
              case HighsOptionType::kString:
                {
                  const std::string& x = *static_cast<const OptionRecordString*>(a)->value;
                  same = x == *static_cast<const OptionRecordString*>(b)->value;
                  value = "'" + x + "'";
                }
                break;
              }
            if (!same)
              msg += "Error: option: " + a->name + " has the value " + value +
                     ", which no setOptionValue call of this object set (the "
                     "field BeersOptions::" + a->name + " was written "
                     "directly, or the object was reset or copied from a "
                     "solver object); set options with "
                     "BeersOptions::setOptionValue.\n";
          }
        return msg;
      }
    }  // namespace

static_assert(std::is_same<Solver::Real, KktReformulation::Real>::value &&
                std::is_same<Solver::Index, KktReformulation::Index>::value &&
                std::is_same<Solver::Count, KktReformulation::Count>::value,
              "Solver's Real, Index and Count are the problem's types");

Solver::Solver(Problem& problem)
        : problem_(problem)
        , heuristics_(new SolverHeuristics(problem.model()))
        , status_(StatusCode::INPROGRESS)
        , incumbent_(std::numeric_limits<Real>::infinity())
        , best_bound_(-std::numeric_limits<Real>::infinity())
        , nodes_explored_(0)
      {}

Solver::~Solver() = default;

// The one resolution of the run's settings: run_settings() replayed on a
// fresh solver object, as KktModel::configure applies them to the KKT
// model.  The banner, the usage errors, the model configuration and the
// limits all read it.  `strict` refuses a setting the object refuses
// (std::runtime_error); `tree`, if given, receives what the settings said
// about the tree search.
static BeersOptions
resolved_options(const Solver::Options& options, TreeScheduling* tree = nullptr,
                 bool strict = false);

// The options the configuration banner shows in a row of their own (Time
// limit, Threads, Random seed, Branching, Tree memory limit, Follower check)
// or that need none (presolve, the verbose log itself): an explicit
// setting of one is not repeated as an Overrides row.  The -V Options row
// lists every explicit setting but the verbose log's own.
static bool
has_dedicated_row(const std::string& name)
      {
        return name == "threads" || name == "time_limit" ||
               name == "random_seed" || name == "presolve" ||
               name == "bilevel_verbose" ||
               name == "bilevel_follower_unboundedness_time_limit" ||
               name == "bilevel_complementarity_branching_policy" ||
               name == "bilevel_complementarity_branching_point" ||
               name == "bilevel_max_tree_memory";
      }

Solver::Count
Solver::configured_threads() const
      { return Count(problem_.model().kkt_model().getOptions().threads); }

void
Solver::add_heuristic(std::shared_ptr<BilevelHeuristic> heuristic)
      {
        heuristics_->add_user_heuristic(std::move(heuristic));
      }

void
Solver::solve(const Options& options)
      {
        time_start_ = std::chrono::steady_clock::now();
        // The app checks the environment before parsing its arguments; a
        // library caller reaches the check here, before anything reads a
        // variable, and the environment counts as validated for the rest of
        // this call.
        const ::beers::EnvironmentCheck env_check;
        if (!env_check.error().empty())
          throw std::invalid_argument(env_check.error());
        // The solve's verbosity: the option bilevel_verbose.
        const ::beers::util::VerboseScope verbose_scope(run_verbose(options));
        const std::string usage = usage_error(options);
        if (!usage.empty())
          throw std::invalid_argument(usage);
        {
          const BeersOptions run = resolved_options(options);
          time_limit_ = Real(run.time_limit);
          follower_budget_ = Real(run.bilevel_follower_unboundedness_time_limit);
        }
        // The run log of the Beers layers follows the run's log options
        // (beers::util::log_out) unless a host program set a stream.
        const SettingList settings = run_settings(options);
        problem_.model().open_log_file(settings);
        // The sink: the run's output_flag and log_to_console as its settings
        // set them (the model's own are off until KktModel::configure
        // turns its output on), the model's log file and its callbacks.
        ::beers::SolverLogSink run_log(
          problem_.model().kkt_model().getOptions().log_options,
          listed_bool(settings, "output_flag", true),
          listed_bool(settings, "log_to_console", true));
        const ::beers::util::RunLogSinkScope run_log_scope(run_log);
        // The solving report's LP-route block counts this solve only.
        lpRouteTallyReset();
        const auto preparation = prepare(options);
        if (preparation.outcome == PreparationOutcome::kReady)
          run_native_bnb(options, preparation.total);
        else
          report_preparation_exit(preparation);
      }

// Everything that happens BEFORE the MIP solver starts its clock: the
// bilevel presolve, reformulation, root cuts, heuristic wiring, and
// preparation timing. Private, and called only from solve() -- a
// public two-phase API would buy an invalid intermediate state, a second
// `options` to keep consistent and an ordering rule for the caller to get
// wrong, and nothing needs the seam (the one use for it, inspecting the
// built model, is BEERS_WRITE_MODEL inside run_mip).
//
// Returns an explicit outcome; only kReady may enter run_native_bnb.
Solver::PreparationResult
Solver::prepare(const Options& options)
      {
        // Named phase durations.  None of this would appear in the solving
        // report's Timing block on its own; cleanupSolve folds the total
        // into the headline figure and prints one sub-line per phase.  The
        // "instance load" phase (MPS/aux parsing) happened in the Problem
        // constructor, before solve() -- the problem recorded it for us.
        std::vector<std::pair<std::string, Real>> prep_phases;
        prep_phases.emplace_back("instance load",
                                 problem_.model().construction_time());
        phase_start_ = std::chrono::steady_clock::now();

        // The configuration banner is NOT printed here: the app prints it
        // (print_config_banner is static) before constructing the Problem,
        // so the log shows signs of life during a long instance load.

        const auto outcome = build_reformulation(options, prep_phases);
        if (outcome != PreparationOutcome::kReady)
          {
            const Real total = problem_.model().construction_time() +
                std::chrono::duration<double>(std::chrono::steady_clock::now()
                                               - time_start_).count();
            return {outcome, total, std::move(prep_phases),
                    problem_.model().presolve_outcome_reason()};
          }
        add_root_cuts(options, prep_phases);        // ("strategy-value root cuts")
        setup_heuristics(options, prep_phases);     // ("heuristic setup")

        // The total is re-measured from time_start_ so the report figure also
        // covers whatever fell between the stamps.
        const Real prep_total =
          problem_.model().construction_time() +
          Real(std::chrono::duration<double>(std::chrono::steady_clock::now()
                                             - time_start_).count());
        problem_.model().publish_prep_time(prep_total, std::move(prep_phases));
        problem_.model().publish_follower_objective();
        return {PreparationOutcome::kReady, prep_total, {}, {}};
      }

// The process's peak resident set as the MIP solving report prints it
// ("Peak memory", see BranchAndBound::solvingReport); empty when unknown.
static std::string
peak_memory_row()
      {
        const double mb = beers::util::memory_probe::peakRssMb();
        if (mb < 0.0) return std::string();
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.0f MB", mb);
        return ::beers::util::log_row("Peak memory", buf);
      }

void
Solver::report_preparation_exit(const PreparationResult& preparation)
      {
        namespace lg = ::beers::util;
        status_ = preparation.outcome == PreparationOutcome::kInfeasible
                    ? StatusCode::INFEASIBLE : StatusCode::TIME_LIMIT;
        incumbent_ = std::numeric_limits<Real>::infinity();
        best_bound_ = status_ == StatusCode::INFEASIBLE
                        ? incumbent_ : -incumbent_;
        nodes_explored_ = 0;
        char total[64];
        std::snprintf(total, sizeof(total), "%.3fs total", preparation.total);
        beers::util::log_out() << "\n" << lg::log_bold("Solving report") << "\n"
                  << lg::log_row("Status", exit_msg(status_))
                  << lg::log_row("Reason", preparation.reason)
                  << lg::log_row("Primal bound", "inf")
                  << lg::log_row("Dual bound", status_ == StatusCode::INFEASIBLE ? "inf" : "-inf")
                  << lg::log_row("Gap", "inf")
                  << lg::log_row("Timing", total);
        for (const auto& phase : preparation.phases)
          {
            char seconds[64];
            std::snprintf(seconds, sizeof(seconds), "%.3fs (", phase.second);
            beers::util::log_out() << lg::log_row_cont(std::string(seconds) + phase.first + ")");
          }
        beers::util::log_out() << lg::log_row("Nodes", "0") << peak_memory_row();
      }

void
Solver::stamp_phase(std::vector<std::pair<std::string, Real>>& prep_phases,
                  const char* label)
      {
        const auto now = std::chrono::steady_clock::now();
        prep_phases.emplace_back(
            label,
            Real(std::chrono::duration<double>(now - phase_start_).count()));
        phase_start_ = now;
      }

Solver::PreparationOutcome
Solver::build_reformulation(const Options& options,
                  std::vector<std::pair<std::string, Real>>& prep_phases)
      {
        namespace lg = ::beers::util;
        // Each phase announces itself BEFORE it works: a title carrying the
        // phase's wall time could only be printed once the phase was over, so
        // a slow presolve or a big reformulation sat behind a silent
        // terminal.  The cost lands on the phase's close line instead.
        //
        // The presolve block's ROWS are the exception.  Its ROWS, though, can
        // only be printed once build_model has run: the data-side rules
        // (duality fixing, dead/forced rows, FBBT) finish in
        // run_bilevel_presolve, but the DUAL-side ones -- apply_dual_side and
        // apply_dominated, which is where "Pairs removed" and most of the
        // lambda pins are counted -- run inside build_model, where they
        // produce the facts the dual block is created with
        // (derive_dual_facts).  Printed before that, the block would report
        // a snapshot taken too early: on 2AP05-21 it would lose "Pairs
        // removed 26" outright and show one FBBT round too few.
        beers::util::log_out() << lg::log_title("Bilevel Presolve") << std::flush;
        lg::log_phase_begin();
        LLPresolveOptions ll_options;
        // The run's settings resolved exactly as configure() will apply
        // them: the thread count and the tree switch.  No optimization
        // starts here.  Done before any LP is built, so a rejected option is
        // a clean error up front.
        const BeersOptions resolved = resolved_options(options, nullptr,
                                                       /*strict=*/true);
        // The feature controls of this run, from the same settings: the
        // presolve and the model build below read them before configure()
        // applies the settings to the KKT model.
        const util::FeatureControlFields features = resolved;
        problem_.model().set_feature_controls(features);
        ll_options.features = features;
        if (features.bilevel_follower_unboundedness_check)
          {
            const HighsInt effective_threads = resolved.threads;
            ll_options.check_follower_unboundedness = true;
            ll_options.deterministic_recession = util::det_effort();
            ll_options.follower_unboundedness_time_limit = follower_budget_;
            ll_options.threads = int(effective_threads);
            const auto now = std::chrono::steady_clock::now();
            const Real remaining = time_limit_ -
                problem_.model().construction_time() -
                std::chrono::duration<double>(now - time_start_).count();
            const auto latest = std::chrono::steady_clock::time_point::max();
            const double horizon = std::chrono::duration<double>(latest - now).count();
            // The C++ API permits an unlimited or very large time budget.
            // Saturate before converting seconds to the clock's integer ticks.
            if (!(remaining > 0))
              ll_options.deadline = now;
            else if (!std::isfinite(remaining) || remaining >= horizon)
              ll_options.deadline = latest;
            else
              ll_options.deadline = now +
                  std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                    std::chrono::duration<double>(remaining));
          }
        const auto presolve_outcome = problem_.model().run_bilevel_presolve(ll_options);
        if (presolve_outcome != BilevelPresolveOutcome::kReady)
          {
            stamp_phase(prep_phases, "bilevel presolve");
            problem_.model().ul_presolve().print_report();
            problem_.model().ll_presolve().print_report();
            beers::util::log_out() << lg::log_phase_close_measured(
                problem_.model().ul_presolve().stats().secs +
                problem_.model().ll_presolve().stats().secs) << "\n" << std::flush;
            return presolve_outcome == BilevelPresolveOutcome::kInfeasible
                ? PreparationOutcome::kInfeasible : PreparationOutcome::kTimeLimit;
          }
        // Build the LP model: HPR + dual lower level
        // Builds the HPR, derives the follower-side dual facts, creates the
        // dual block at those bounds, runs the SD-exact gate, registers the
        // complementarity pairs and installs the SD template -- everything
        // model-shaped, in one place.
        problem_.model().build_model();

        // Configure the solver object for LP solving (must happen before any
        // optimization, including VI separation solves, so the global thread
        // scheduler is initialized with the correct thread count).
        //
        // The MAIN model always logs (presolve + B&B tree + solving report):
        // that is the primary user-facing output and is independent of -V.
        // Verbosity (-V) instead controls the AUXILIARY logging -- the PADM /
        // separation / probing LP solves -- which stay silent by default.
        // The run's settings, in the order of their resolution.  The run's
        // time limit is the solver's (time_limit_): the KKT model's own
        // limit is the branch-and-bound remainder run_mip writes.
        SettingList kkt_settings = run_settings(options);
        kkt_settings.erase(
          std::remove_if(kkt_settings.begin(), kkt_settings.end(),
                         [](const OptionSetting& s) {
                           return s.name == "time_limit";
                         }),
          kkt_settings.end());
        problem_.model().configure(/*main model output=*/true, kkt_settings);

        // KKT build + UL/LL presolve + complementarity registration +
        // thread-scheduler setup.
        stamp_phase(prep_phases, "reformulation");

        // The presolve rows, complete at last, and the block's own measured
        // cost -- NOT wall-since-title, which would charge the presolve for
        // the KKT build that ran inside its window.
        const Real presolve_secs =
          Real(problem_.model().ul_presolve().stats().secs +
               problem_.model().ll_presolve().stats().secs);
        problem_.model().ul_presolve().print_report();
        problem_.model().ll_presolve().print_report();
        beers::util::log_out() << lg::log_phase_close_measured(double(presolve_secs))
                  << "\n";

        // ... and the build's own cost is what is left of the phase stamp.
        kkt_build_secs_ = std::max(Real(0), prep_phases.back().second -
                                              presolve_secs);
        beers::util::log_out() << lg::log_title("Single-level Reformulation") << std::flush;
        lg::log_phase_begin();

        // Structural diagnostics under -V: leader<->follower coupling stats +
        // the implied-binary interdiction detector.  The per-level dimensions
        // print at load time (app, InstanceData::report_dimensions); these
        // need the BUILT model, since the certificate reads its bounds.
        {
          const bool lp_lp =
            problem_.model().relaxation_mode() == RelaxationMode::LP_LP;
          problem_.model().instance_data().report_structure(
              /*ul_relaxed=*/lp_lp, /*ll_relaxed=*/true,
              /*budget_polytope_integral=*/problem_.model().leader_binarization_certified());
        }

        // The Single-level Reformulation block stays open: the MIP solver
        // appends its Presolve / Compl. presolve / SD root block rows to it as
        // those phases finish (BranchAndBound, SdRootAggregate), and the Root
        // block's title closes it.
        problem_.model().print_kkt_model_rows(kkt_build_secs_);
        // The SD root-aggregation template: model content, but installed
        // here rather than in build_model because prepare_sd_corners
        // snapshots the dual column bounds, which must be final by then
        // (see the note at build_model's tail).
        //
        // Skipped when bilevel_sd_exact_row fired: the exact rows replace
        // the root block, and only that.
        if (problem_.model().sd_exact_rows_present())
          {
            // Detail behind the "implied-binary leader" or "declared-binary
            // leader" line the SD-exact path already printed: -V material.
            if (::beers::util::beers_verbose())
              beers::util::log_out() << "[sd-root-agg] skipped: the exact SD rows "
                           "replace it.\n";
          }
        else
          {
            // Every corner is derived from committed column bounds, so no
            // bound LP is solved and no separation model is built.  The
            // template is ALWAYS installed: whether every link has a facet
            // (the coverage gate -- one uncovered link makes the aggregated
            // row vacuous for every link) is decided at the MIP root, on the
            // PRESOLVED boxes and after folding the links whose factor box
            // is a single point (SdRootAggregate,
            // deriveSdBlockAndCorners), and reported there as the
            // "SD root block" row.
            problem_.model().prepare_sd_corners();
            // Root-aggregation mode (the only mode): NOTHING is built here,
            // only the mapped SD template is installed as bookkeeping, and
            // the z-block is rebuilt in presolved space at the MIP root
            // (SdRootAggregate).
            problem_.model().setup_sd_aggregate_root_template();
          }

        // The SD root-aggregation template.
        stamp_phase(prep_phases, "cut setup");
        return PreparationOutcome::kReady;
      }

void
Solver::add_root_cuts(const Options& options,
                     std::vector<std::pair<std::string, Real>>& prep_phases)
      {
        // Strategy-value root cuts (bilevel_strategy_value_cuts, default
        // off): strict structural detection (consensus interdiction), then
        // a Kelley closure of value-function minorants -- valid at every
        // bilevel-feasible point.  The detection is strict and O(nnz), a
        // no-op on every non-matching family.  On the matching
        // network-interdiction instances (tree-*, rndgraph-*) the
        // implied-binary detection and the exact strong-duality
        // row reach about the same root bound after cut separation without these
        // cuts, and the runs are faster without them (solver_options.md).
        problem_.model().add_strategy_value_root_cuts(time_limit_,
          configured_threads(), std::max(Real(0), time_limit_ -
            problem_.model().construction_time() - std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - time_start_).count()));
        // Kelley closure with real LP solves, capped at
        // min(30, max(5, 0.1*TL)) seconds; timed as a preparation phase of
        // its own.
        stamp_phase(prep_phases, "strategy-value root cuts");
        // Follower-policy root cuts (bilevel_follower_policy_cuts, default
        // on): value-function minorants from affine follower rules that are
        // feasible on the whole high-point relaxation.  Only registered
        // here: the B&B's SD root block calls the search when it has no SD
        // row to deliver (a link without an overestimator).
        problem_.model().register_follower_policy_root_cuts(
          time_limit_, configured_threads());
      }

void
Solver::setup_heuristics(const Options& options,
                       std::vector<std::pair<std::string, Real>>& prep_phases)
      {
        // Root heuristics (PADM, greedy, LP-point rounding): run at the
        // root through the MIP solver's heuristic hook (MipHeuristicHook),
        // warm-started from the root LP point; the manager injects the best
        // candidate as a first incumbent for the B&B.
        {
          // bilevel_padm_root and bilevel_padm_node are independent: node
          // PADM builds its own instance when no root run did.
          const util::FeatureControlFields& features = problem_.model().feature_controls();
          SolverHeuristics::PadmRootOptions padm_opts;
          padm_opts.root = features.bilevel_padm_root;
          padm_opts.bnb_time_limit  = time_limit_;
          padm_opts.threads         = configured_threads();
          padm_opts.node_freq =
              features.bilevel_padm_node
                  ? int(problem_.model().kkt_model().getOptions()
                            .bilevel_padm_node_frequency)
                  : 0;
          heuristics_->setup_root_heuristics(padm_opts);
        }
        // Registered user heuristics, one row in the open reformulation
        // block (none registered: nothing printed).
        if (heuristics_->num_user_heuristics() > 0)
          {
            std::string names;
            for (const std::string& n : heuristics_->user_heuristic_names())
              names += (names.empty() ? "" : ", ") + n;
            beers::util::log_out() << ::beers::util::log_row("User heuristics",
                                                         names);
          }
        stamp_phase(prep_phases, "heuristic setup");
      }

std::string
Solver::exit_msg(StatusCode code)
      {
        switch (code)
          {
          case StatusCode::OPTIMAL:     return "Optimal";
          case StatusCode::SUBOPTIMAL:  return "Suboptimal";
          case StatusCode::INFEASIBLE:  return "Infeasible";
          case StatusCode::TIME_LIMIT:  return "Time limit reached";
          case StatusCode::NUMERIC:     return "Numerical trouble";
          case StatusCode::MEMORY_LIMIT: return "Memory limit reached";
          case StatusCode::SOLUTION_LIMIT: return "Solution limit reached";
          case StatusCode::OBJECTIVE_TARGET: return "Objective target reached";
          case StatusCode::UNBOUNDED_RELAXATION: return "Unbounded relaxation";
          case StatusCode::UNBOUNDED:   return "Unbounded";
          case StatusCode::INPROGRESS:   return "Unknown";
          }
        return "Unknown";
      }

std::string
Solver::algorithm_info()
      {
        return "Beers " + version();
      }

// The run's options as configure() will apply them: the thread count and
// the option list on a fresh Highs.  A setting the options reject is skipped
// here; usage_error() reports it before the run starts.  `tree`, if given,
// receives what the list said about the tree search.
static BeersOptions
resolved_options(const Solver::Options& options, TreeScheduling* tree,
                 bool strict)
      {
        Highs probe;
        probe.setOptionValue("output_flag", false);
        const TreeScheduling scheduling =
            apply_run_options(probe, run_settings(options), strict);
        if (tree) *tree = scheduling;
        return probe.getOptions();
      }

// Compare registry values rather than their command-line spelling.
static bool
same_option_value(const Highs& a, const Highs& b, const std::string& name)
      {
        HighsOptionType type;
        if (a.getOptionType(name, type) != HighsStatus::kOk) return false;
        switch (type)
          {
          case HighsOptionType::kBool:
            { bool x = false, y = false;
              a.getOptionValue(name, x); b.getOptionValue(name, y); return x == y; }
          case HighsOptionType::kInt:
            { HighsInt x = 0, y = 0;
              a.getOptionValue(name, x); b.getOptionValue(name, y); return x == y; }
          case HighsOptionType::kDouble:
            { double x = 0, y = 0;
              a.getOptionValue(name, x); b.getOptionValue(name, y); return x == y; }
          case HighsOptionType::kString:
            { std::string x, y;
              a.getOptionValue(name, x); b.getOptionValue(name, y); return x == y; }
          }
        return false;
      }

// Thread selection is independent of the work-budget policy.  An automatic
// request (threads = 0) is already resolved to the scheduler's size.
static int
run_threads(const BeersOptions& resolved)
      {
        return int(resolved.threads);
      }

// Whether the last setting of `name` in the option list came from the
// preset (the options are the context).
static bool
set_by_preset(const std::string& name, const void* ctx)
      {
        const BeersOptions& options = *static_cast<const BeersOptions*>(ctx);
        bool from_preset = false;
        for (const OptionSetting* s : listed_settings(options))
          if (s->name == name)
            from_preset = s->source == OptionSource::kPreset;
        return from_preset;
      }

// Whether the command line, not the preset, set `name` (to any value; the
// caller checks the value).  The sequential PADM lanes test hook runs the
// lanes at one thread, so it accepts an explicit bilevel_padm_lanes=on.
static bool
set_explicitly(const std::string& name, const void* ctx)
      {
        const BeersOptions& options = *static_cast<const BeersOptions*>(ctx);
        if (name == "bilevel_padm_lanes" &&
            ::beers::util::env_snapshot().test_padm_lanes_sequential)
          return false;
        bool set = false;
        for (const OptionSetting* s : listed_settings(options))
          set = set || s->name == name;
        return set && !set_by_preset(name, ctx);
      }

bool
Solver::run_verbose(const Options& options)
      {
        return resolved_options(options).bilevel_verbose;
      }

std::string
Solver::usage_error(const Options& options)
      {
        // A refused setting, or an option written directly, is not in the
        // history the solve reads.
        const std::string msg = settings_error(options);
        if (!msg.empty()) return msg;
        const BeersOptions resolved = resolved_options(options);
        // The follower budget is finite (its record admits +inf).
        if (!std::isfinite(resolved.bilevel_follower_unboundedness_time_limit))
          return "Error: option: invalid value in "
                 "'bilevel_follower_unboundedness_time_limit=inf'; the "
                 "budget is finite.\n";
        return feature_control_usage_error(resolved,
                                           run_threads(resolved),
                                           set_explicitly, &options);
      }

void
Solver::print_config_banner(const Options& options, RelaxationMode relaxation,
                            const std::string& preset_label)
      {
        // The Configuration block -- first phase block of the run log (shape:
        // beers/util/log_layout.hpp).  ONE block, not five sub-headings
        // (Model / Search / Cuts / Heuristics / Overrides): every row is a
        // knob, and five headings for eight rows would be the worst offender
        // in a log of four indent levels.
        namespace lg = ::beers::util;
        const lg::VerboseScope verbose_scope(run_verbose(options));
        // Cheers (U+1F37B, UTF-8 bytes) on a terminal only: piped logs stay
        // byte-identical.
        beers::util::log_out() << "\n" << (lg::log_styled() ? "\xF0\x9F\x8D\xBB " : "")
                  << lg::log_brand(algorithm_info()) << "\n"
                  << copyright() << "\n\n";

        TreeScheduling scheduling;
        const BeersOptions resolved = resolved_options(options, &scheduling);
        const bool verbose = lg::beers_verbose();
        lg::log_footer_time_limit(double(resolved.time_limit));
        beers::util::log_out() << lg::log_title("Configuration");
        if (!preset_label.empty())
          beers::util::log_out() << lg::log_row("Preset", verbose ? preset_label :
              preset_label.substr(0, preset_label.find(" (overridden:")));
        beers::util::log_out() << lg::log_row("Relaxation",
                                 relaxation == RelaxationMode::LP_LP
                                     ? "lp-lp" : "mip-lp");
        {
          // Whole seconds as an integer; a fractional or infinite limit
          // (possible through the option) as the stream prints it.
          const double t = resolved.time_limit;
          std::ostringstream limit;
          limit.imbue(std::locale::classic());
          if (std::isfinite(t) && t == std::floor(t) && std::fabs(t) < 1e18)
            limit << (long long)t;
          else
            limit << t;
          beers::util::log_out() << lg::log_row("Time limit", limit.str() + " s");
        }
        if (!resolved.bilevel_follower_unboundedness_check)
          {
            beers::util::log_out() << lg::log_row("Follower check", "off");
            // A budget set for the check (by the flag or the option) has no
            // effect without it.
            if (resolved.bilevel_follower_unboundedness_time_limit != 1.0)
              {
                std::ostringstream budget;
                budget.imbue(std::locale::classic());
                budget << resolved.bilevel_follower_unboundedness_time_limit;
                beers::util::log_out() << lg::log_row("Notice",
                    "bilevel_follower_unboundedness_time_limit=" + budget.str() +
                    " has no effect (follower check off)");
              }
          }
        else if (verbose || resolved.bilevel_follower_unboundedness_time_limit != 1.0)
          {
            std::ostringstream cap;
            cap.imbue(std::locale::classic());
            cap << resolved.bilevel_follower_unboundedness_time_limit
                << (util::det_effort() ? " nominal work s" : " s wall time");
            beers::util::log_out() << lg::log_row("Follower check", "unboundedness, budget " + cap.str());
          }
        const Count effective_threads = run_threads(resolved);
        std::string threads = std::to_string((long long)effective_threads);
        if (scheduling.threads_automatic) threads += " (automatic)";
        beers::util::log_out() << lg::log_row("Threads", threads);
        const bool deterministic = util::det_effort() && effective_threads == 1;
        beers::util::log_out() << lg::log_row("Deterministic", deterministic ? "yes" : "no");
        if (verbose)
          beers::util::log_out() << lg::log_row("Budget policy",
            std::string(util::det_effort() ? "LP work budgets" : "wall time budgets") +
            (effective_threads == 1 ? ", serial scheduling" : ", parallel scheduling"));
        // Tree parallelism is its own switch (bilevel_parallel_tree);
        // say so whenever there is more than one thread, so a -j run
        // without it cannot be misread as a parallel tree search.  The row
        // names the setting that decided it; the Branch-and-bound block
        // names the tree that runs.
        if (effective_threads > 1)
          {
            if (resolved.parallel != kHighsOnString)
              beers::util::log_out() << lg::log_row("Tree search", scheduling.raw_parallel
                  ? "serial (parallel=" + resolved.parallel + ")"
                  : std::string("serial"));
            else if (scheduling.raw_parallel && !resolved.bilevel_parallel_tree)
              beers::util::log_out() << lg::log_row("Tree search",
                  "parallel (parallel=on overrides bilevel_parallel_tree=off)");
            else
              beers::util::log_out() << lg::log_row("Tree search", "parallel");
          }
        // The root LP methods that race at this thread count (one entry:
        // no race); the Relaxation row in the Root block names the winner.
        {
          std::string methods;
          for (const std::string& m :
               LpRelaxation::rootLpMethods(resolved, effective_threads))
            methods += (methods.empty() ? "" : ", ") + m;
          beers::util::log_out() << lg::log_row("Root LP", methods);
        }
        if (resolved.random_seed != 0)
          beers::util::log_out() << lg::log_row(
            "Random seed", std::to_string((long long)resolved.random_seed));
        if (verbose)
          for (const OptionSetting* s : listed_settings(options))
            if (!find_feature_control(s->name) && s->name != "bilevel_verbose")
              beers::util::log_out() << lg::log_row("Options", s->name + "=" + s->value);
        if (resolved.bilevel_max_tree_memory < kHighsInf)
          {
            std::ostringstream cap;
            cap.imbue(std::locale::classic());
            cap << resolved.bilevel_max_tree_memory / 1024.0 << " GB";
            beers::util::log_out() << lg::log_row("Tree memory limit", cap.str());
          }
        if (verbose)
          beers::util::log_out() << lg::log_row("Memory stop",
              resolved.bilevel_min_free_memory == 0 ? "live check off" : "live check on");
        std::string point = complementarityBranchingPointName(resolved);
        point = point == "node" ? "node solution" :
                point == "face" ? "face solution" :
                point == "auto" ? "automatic point" : point;
        beers::util::log_out() << lg::log_row("Branching",
            complementarityBranchingPolicyName(resolved) + ", " + point);
        // Restarts are NOT a CLI option: pure-pair models restart only on a
        // large tree improvement of the incumbent (bilevel_pair_restarts, logged
        // as "[pair-restart] incumbent trigger"); a pair model with integer
        // columns restarts on the general triggers and, under
        // bilevel_mixed_pair_restarts, on the incumbent trigger too.
        // (docs/restart_policy.md)
        {
          // The face point takes the root's cuts off (rootComplementarity
          // Cuts, branching_policies.md section 7): with "face" the row says
          // so; "auto" says it in its Branching point row once it decides.
          // Only the default node relaxation records the face point there
          // (complementarityBranchingPointRoot).
          const bool face_root_off =
              compl_cuts_enabled(resolved) && compl_root_cuts_lane(resolved) &&
              point == "face solution" &&
              resolved.bilevel_node_relaxation == "default";
          const bool root =
              compl_root_cuts_lane(resolved) && !face_root_off;
          const bool node = compl_node_cuts_lane(resolved);
          // Frequency 0 adds no complementarity separator (CutSeparation);
          // any other limits node separation only (the node count is 0 at
          // the root), so the row shows it with node cuts on.
          const HighsInt freq = resolved.bilevel_complementarity_cut_frequency;
          const bool any = compl_cuts_enabled(resolved) && freq > 0;
          beers::util::log_out() << lg::log_row(
            "Compl. cuts",
            (any && (root || node)
                 ? (std::string(root ? "root" : "") +
                    (root && node ? " + " : "") + (node ? "node" : "") +
                    ", freq " + std::to_string((long long)(node ? freq : 1)))
                 : std::string("off")) +
                (any && face_root_off ? " (no root cuts: face point)" : ""));
        }
        // Root aggregation is the ONLY surviving SD cut mechanism.
        // bilevel_sd_exact_row outranks it where its certificate holds, but that is
        // per-instance STATE decided after this banner -- the firing path
        // prints its own line.
        beers::util::log_out() << lg::log_row("Strong duality",
                                 resolved.bilevel_sd_root_block
                                     ? (verbose ? "root aggregation (permanent model rows)"
                                                : "root aggregation")
                                     : "root aggregation off");
        // Printed only when switched off, so a default banner is unchanged.
        if (!resolved.bilevel_root_heuristics)
          beers::util::log_out() << lg::log_row("Root heuristics",
                                   "built-in off (user and MIP heuristics only)");
        if (!resolved.bilevel_padm_root && !resolved.bilevel_padm_node)
          beers::util::log_out() << lg::log_row("PADM", "off");
        else if (!resolved.bilevel_padm_root)
          beers::util::log_out() << lg::log_row(
            "PADM", "root off, nodes every " +
                        std::to_string(resolved.bilevel_padm_node_frequency));
        else
          {
            std::string p("objective-cut improvement");
            if (verbose)
              {
                p += ", scale-aware penalty";
                p += ", " + std::to_string((long long)kRootPadmMaxIteration)
                     + " iters, primal seed";
              }
            beers::util::log_out() << lg::log_row("PADM", p);
            beers::util::log_out() << lg::log_row_cont(
              !resolved.bilevel_padm_node
                  ? std::string("root only")
                  : ("nodes every "
                     + std::to_string(resolved.bilevel_padm_node_frequency)));
          }

        // Detailed feature expansion is diagnostic. Normal output shows
        // only final explicit settings that differ from the preset baseline.
        if (verbose)
          {
            std::vector<std::string> rows = feature_control_banner_rows(
                resolved, run_threads(resolved), set_by_preset, &options);
            // A raw `parallel` decides the tree over bilevel_parallel_tree;
            // the row of a switch it contradicts says so.
            const bool tree_on = resolved.parallel == kHighsOnString;
            if (scheduling.raw_parallel && run_threads(resolved) > 1 &&
                tree_on != bool(resolved.bilevel_parallel_tree))
              for (std::string& row : rows)
                if (row.rfind("bilevel_parallel_tree=", 0) == 0 && row.back() == ')')
                  row.insert(row.size() - 1,
                             "; overridden by parallel=" + resolved.parallel);
            for (std::size_t i = 0; i < rows.size(); ++i)
              beers::util::log_out() << (i == 0 ? lg::log_row("Features", rows[i])
                                   : lg::log_row_cont(rows[i]));
          }
        else
          {
            Highs actual;
            actual.passOptions(resolved);
            Highs preset;
            const std::vector<const OptionSetting*> list = listed_settings(options);
            for (const OptionSetting* s : list)
              if (s->source == OptionSource::kPreset)
                (void)replaySetting(preset, *s);
            for (std::size_t i = 0; i < list.size(); ++i)
              {
                const std::string& name = list[i]->name;
                if (list[i]->source == OptionSource::kPreset) continue;
                bool last = true;
                for (std::size_t j = i + 1; j < list.size(); ++j)
                  if (list[j]->name == name) last = false;
                if (!last) continue;
                const FeatureControl* control = find_feature_control(name);
                if (control)
                  {
                    const std::string value = feature_control_value(resolved, *control);
                    const std::string reason = feature_control_inactive_reason(
                        resolved, *control, run_threads(resolved));
                    if (!reason.empty())
                      {
                        if (value != "off" && value != "0")
                          beers::util::log_out() << lg::log_row("Notice", name + "=" + value +
                              " has no effect (" + reason + ")");
                        continue;
                      }
                    if (control->known_values)
                      {
                        const auto known = control->known_values();
                        if (std::find(known.begin(), known.end(), value) == known.end())
                          {
                            beers::util::log_out() << lg::log_row("Notice", name + "=" + value +
                                " not registered; uses " + feature_control_default(*control));
                            continue;
                          }
                      }
                    if (value == feature_control_value(preset.getOptions(), *control))
                      continue;
                    // Dedicated rows already describe these effective settings.
                    if (name == "bilevel_padm_root" || name == "bilevel_padm_node" ||
                        name == "bilevel_root_heuristics" ||
                        name == "bilevel_follower_unboundedness_check" ||
                        name == "bilevel_compl_root_cuts" || name == "bilevel_compl_node_cuts")
                      continue;
                    beers::util::log_out() << lg::log_row("Overrides", name + "=" + value);
                  }
                else if (name == "bilevel_padm_node_frequency")
                  {
                    // The PADM row shows the frequency while node PADM
                    // runs; without node PADM the setting has no effect.
                    if (!resolved.bilevel_padm_node)
                      beers::util::log_out() << lg::log_row("Notice",
                          name + "=" + std::to_string(
                              resolved.bilevel_padm_node_frequency) +
                          " has no effect (node PADM off)");
                  }
                else if (!same_option_value(actual, preset, name) &&
                         !has_dedicated_row(name))
                  beers::util::log_out() << lg::log_row("Overrides", name + "=" + list[i]->value);
              }
          }

        // Env knobs: the BEERS_* variables set for this run -- diagnostics,
        // test hooks and the run mode -- with their values.
        if (verbose)
          {
            std::vector<std::string> knobs;
#if defined(_WIN32)
            for (char** e = _environ; e && *e; ++e)
#elif defined(__APPLE__)
            for (char** e = *_NSGetEnviron(); e && *e; ++e)
#else
            for (char** e = environ; e && *e; ++e)
#endif
              {
                const std::string kv(*e);
                const std::string name = kv.substr(0, kv.find('='));
                if (name.rfind("BEERS_", 0) == 0) knobs.push_back(kv);
              }
            std::sort(knobs.begin(), knobs.end());
            if (knobs.empty())
              beers::util::log_out() << lg::log_row("Env knobs", "none");
            else
              {
                std::string joined;
                for (std::size_t i = 0; i < knobs.size(); ++i)
                  joined += (i ? ", " : "") + knobs[i];
                beers::util::log_out() << lg::log_row("Env knobs", joined);
              }
          }
        beers::util::log_out() << "\n";
      }

void
Solver::run_native_bnb(const Options& options, Real prep_total)
      {
        const Real inf = std::numeric_limits<Real>::infinity();

        // Wall time since process start (constructor + solve so far), for
        // the Timing line of the synthesized reports below -- the solver
        // object prints no bilevel "Solving report" on those paths, so no
        // other timing reaches the log.
        auto wall_now = [&] {
          return problem_.model().construction_time() +
                 Real(std::chrono::duration<double>(
                          std::chrono::steady_clock::now() - time_start_)
                          .count());
        };

        // Whether run_mip will actually solve a MIP (complementarity pairs
        // OR integer columns). When ll_presolve fully resolves the lower
        // level (every pair removed -- e.g. glass-sc_50_50: all follower
        // vars duality-fixed, all LL rows dead), model_ is a plain LP and
        // run_mip's solve emits an LP report, NOT the bilevel "Solving
        // report" -- so we synthesize one below. Captured BEFORE run_mip,
        // since presolve clears pairs.
        const bool solves_as_mip = problem_.model().model_is_mip();

        // -t bounds TOTAL wall clock: the B&B gets whatever preparation left
        // over.  (docs/solver_options.md)
        const Real bnb_budget =
          std::max(Real(0), time_limit_ - prep_total);
        // The heuristic wall caps must measure against the SAME reduced
        // budget: they subtract the MIP solver's timer (which starts after
        // prep) from bnb_time_limit, so leaving the full -t there would let
        // a root-callback heuristic overshoot the wall-clock contract by up
        // to its own cap on prep-heavy runs.
        heuristics_->set_heuristic_time_budget(bnb_budget);

        // A plain-LP model never reaches the root, so no Root block will
        // open and nothing downstream would close the Single-level
        // Reformulation block the driver opened.  Closing it here is exact:
        // everything that block reports is already done.
        if (!solves_as_mip)
          beers::util::log_out() << ::beers::util::log_phase_close() << "\n";

        // The heuristics report is part of the solving report the MIP
        // solve emits (the hook's reportHeuristics, -V).
        MIPSolverExitCode rc = problem_.model().run_mip(bnb_budget);

        switch (rc)
          {
          case MIPSolverExitCode::OPTIMAL:
            status_        = StatusCode::OPTIMAL;
            incumbent_     = problem_.model().mip_obj_val();
            best_bound_    = problem_.model().mip_dual_bound();
            nodes_explored_ = Count(problem_.model().mip_node_count());
            break;
          // INFEASIBLE_OR_UNBOUNDED is NOT a proof of infeasibility: the MIP
          // solver returns it when presolve finds a dual infeasibility or the
          // root LP is unbounded before any incumbent exists.  Reported as
          // INFEASIBLE, a bilevel problem that is unbounded, or has a finite
          // optimum behind an unbounded relaxation, would be called
          // infeasible.  The MIP solver decides the
          // verdict on the relaxation before its report
          // (BranchAndBound::decideUnboundedOrInfeasible); one that stays
          // undecided is numerical trouble, see below.
          case MIPSolverExitCode::INFEASIBLE:
            status_     = StatusCode::INFEASIBLE;
            incumbent_  = inf;
            best_bound_ = inf;
            break;
          // The relaxation has a ray (complementarity and integrality
          // relaxed): that does not decide the bilevel problem, so no bound
          // is claimed.  An incumbent the solve found stays valid.  A model
          // that solves as a plain LP is the exception: that LP is the whole
          // (presolved) problem and every point of it is feasible for the
          // problem, so the solver object's ray from a feasible point
          // (kUnbounded, also after the settle solve of an undecided presolve)
          // proves the problem unbounded.  An LP ray of a MIP proves nothing
          // of the kind (the MIP may be infeasible), so integer columns keep
          // the relaxation status.
          case MIPSolverExitCode::UNBOUNDED:
            status_     = solves_as_mip ? StatusCode::UNBOUNDED_RELAXATION
                                        : StatusCode::UNBOUNDED;
            incumbent_  = problem_.model().mip_obj_val();
            best_bound_ = -inf;
            nodes_explored_ = Count(problem_.model().mip_node_count());
            break;
          // objective_target reached (kObjectiveTarget): a requested stop
          // with an incumbent at least as good as the target; incumbent and
          // bound stay valid.  The MIP solver stops a bilevel model on the
          // target only with an accepted incumbent; should a stop without
          // one ever arrive (a withheld candidate, a plain-LP stop), the
          // target is not reached and it is a search limit like any other.
          case MIPSolverExitCode::USER_OBJ_LIMIT:
            incumbent_  = problem_.model().mip_obj_val();
            status_     = incumbent_ < inf ? StatusCode::OBJECTIVE_TARGET
                                           : StatusCode::SOLUTION_LIMIT;
            best_bound_ = problem_.model().mip_dual_bound();
            nodes_explored_ = Count(problem_.model().mip_node_count());
            break;
          // hgs_status maps kInterrupt here too: the only interrupt of this
          // solve is a budget stop, so INTERRUPTED never reaches the switch.
          case MIPSolverExitCode::TIME_LIMIT:
          case MIPSolverExitCode::INTERRUPTED:
            status_     = StatusCode::TIME_LIMIT;
            incumbent_  = problem_.model().mip_obj_val();
            best_bound_ = problem_.model().mip_dual_bound();
            nodes_explored_ = Count(problem_.model().mip_node_count());
            break;
          case MIPSolverExitCode::MEMORY_STOP:
            status_     = StatusCode::MEMORY_LIMIT;
            incumbent_  = problem_.model().mip_obj_val();
            best_bound_ = problem_.model().mip_dual_bound();
            nodes_explored_ = Count(problem_.model().mip_node_count());
            break;
          // The MIP solver stops on mip_max_nodes, mip_max_leaves,
          // mip_max_improving_sols and mip_max_stall_nodes with one status,
          // kSolutionLimit (the report says "Solution limit reached" for
          // all of them); NODE_LIMIT
          // has no model status of its own and is mapped for completeness.
          // A search limit, like the clock: incumbent and bound stay valid.
          case MIPSolverExitCode::NODE_LIMIT:
          case MIPSolverExitCode::SOLUTION_LIMIT:
            status_     = StatusCode::SOLUTION_LIMIT;
            incumbent_  = problem_.model().mip_obj_val();
            best_bound_ = problem_.model().mip_dual_bound();
            nodes_explored_ = Count(problem_.model().mip_node_count());
            break;
          // A work limit of a model that solves as a plain LP: the
          // options simplex_iteration_limit (ITERATION_LIMIT) and
          // objective_bound (kObjectiveBound -> CUTOFF; the MIP solver uses
          // objective_bound as a cutoff and never stops on it).  A search
          // limit like the ones above, but the LP's objective at the stop
          // is not a primal bound (dual simplex) nor a proven dual bound,
          // so neither is claimed.
          case MIPSolverExitCode::ITERATION_LIMIT:
          case MIPSolverExitCode::CUTOFF:
            status_     = StatusCode::SOLUTION_LIMIT;
            incumbent_  = inf;
            best_bound_ = -inf;
            break;
          // Numerical trouble proper: kSolveError (a reported solution
          // fails the original-space complementarity check), kUnknown
          // (SUBOPTIMAL), an unbounded-or-infeasible verdict the relaxation
          // solve could not decide, and the statuses a finished solve never
          // has (LOADED = kNotset, INPROGRESS, OUT_OF_MEMORY: hgs_status
          // produces neither of the last two).  Listed, not defaulted, so a
          // new exit code draws a -Wswitch warning here instead of becoming
          // numerical trouble silently.
          case MIPSolverExitCode::INFEASIBLE_OR_UNBOUNDED:
          case MIPSolverExitCode::NUMERIC:
          case MIPSolverExitCode::SUBOPTIMAL:
          case MIPSolverExitCode::LOADED:
          case MIPSolverExitCode::INPROGRESS:
          case MIPSolverExitCode::OUT_OF_MEMORY:
            status_ = StatusCode::NUMERIC;
            incumbent_  = inf;
            best_bound_ = -inf;
            break;
          }

        // Lower level fully resolved by ll_presolve -> model_ had no
        // complementarity pairs and no integer columns -> run_mip solved a
        // plain LP and the solver object did NOT print the bilevel "Solving
        // report".  Synthesize one (same shape as the empty-HPR case above) so
        // downstream log parsing and the user see a clean Status/objective
        // instead of a bare LP dump.
        if (!solves_as_mip)
          {
            // The MIP dual-bound / node-count accessors are meaningless for a
            // plain-LP solve (return 0 / -1).  At LP optimality the dual bound
            // equals the primal and there are no B&B nodes -- correct the state
            // so the visitor/caller and the report below agree.
            if (status_ == StatusCode::OPTIMAL)
              {
                best_bound_     = incumbent_;
                nodes_explored_ = 0;
              }
            // An unbounded LP: the objective the solver object reports is that
            // of the point the ray starts from, not a bound worth claiming,
            // and no point is returned, so no incumbent is claimed either (the
            // primal bound stays inf, as the API's incumbent()); the dual
            // bound -inf below is the problem's exact value.
            if (status_ == StatusCode::UNBOUNDED)
              {
                incumbent_      = inf;
                nodes_explored_ = 0;
              }
            // Any other stop of the LP proves no dual bound: the accessor's
            // 0 is no bound, and a limit stop before an incumbent claims
            // nothing.  Infeasible keeps +inf.  The report prints the same
            // bound the API returns.
            if (status_ != StatusCode::OPTIMAL)
              {
                best_bound_     = status_ == StatusCode::INFEASIBLE ? inf : -inf;
                nodes_explored_ = 0;
              }
            const bool have_obj = status_ == StatusCode::OPTIMAL ||
                                  ((status_ == StatusCode::TIME_LIMIT ||
                                    status_ == StatusCode::MEMORY_LIMIT ||
                                    status_ == StatusCode::SOLUTION_LIMIT ||
                                    status_ == StatusCode::OBJECTIVE_TARGET) &&
                                   incumbent_ < inf);
            char pbuf[64], dbuf[64], tbuf[64], qbuf[64];
            std::snprintf(pbuf, sizeof(pbuf), "%.12g",
                          have_obj ? double(incumbent_) : double(inf));
            std::snprintf(dbuf, sizeof(dbuf), "%.12g", double(best_bound_));
            std::snprintf(tbuf, sizeof(tbuf), "%.2f", double(wall_now()));
            std::snprintf(qbuf, sizeof(qbuf), "%.2f", double(prep_total));
            namespace lg = ::beers::util;
            beers::util::log_out() << "\nLower level fully resolved by presolve -> KKT model "
                         "is a plain LP (no complementarity pairs).\n\n"
                      << lg::log_bold("Solving report") << "\n"
                      << lg::log_row("Status", exit_msg(status_));
            if (status_ == StatusCode::UNBOUNDED)
              beers::util::log_out() << lg::log_row("Reason", lg::kUnboundedReason);
            beers::util::log_out() << lg::log_row("Primal bound", pbuf)
                      << lg::log_row("Dual bound", dbuf)
                      << lg::log_row("Gap", status_ == StatusCode::OPTIMAL
                                              ? "0%" : "inf")
                      << lg::log_row("Timing", std::string(tbuf) + "s total")
                      << lg::log_row_cont(std::string(qbuf) +
                                          "s (preparation)")
                      << lg::log_row("Nodes",
                                     std::to_string((long long)nodes_explored_))
                      << peak_memory_row();
          }
      }

  } // namespace core
} // namespace beers
