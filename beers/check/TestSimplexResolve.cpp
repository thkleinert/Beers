// The object's warm re-solve entry (Beers::resolve) under the built-in
// simplex: an edit / re-solve sequence gives exactly what run() or
// optimizeLp() give on a twin object, field by field, including the
// work clocks, and the request's own limits do not reach the built-in;
// the request the built-in receives is completed with the options, the
// direct path is never offered to it, and no export hook fires.
// Available under the MIT License; see LICENSE.
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "Beers.h"
#include "catch.hpp"
#include "lp_data/BuiltinSimplex.h"
#include "parallel/BeersParallel.h"

namespace {

void requireSameState(const Beers& reference, const Beers& candidate,
                      BeersStatus reference_call, BeersStatus candidate_call,
                      const std::string& step) {
  INFO("step " << step);
  REQUIRE(reference_call == candidate_call);
  REQUIRE(reference.getModelStatus() == candidate.getModelStatus());
  const BeersInfo& a = reference.getInfo();
  const BeersInfo& b = candidate.getInfo();
  REQUIRE(a.valid == b.valid);
  REQUIRE(a.simplex_iteration_count == b.simplex_iteration_count);
  REQUIRE(a.ipm_iteration_count == b.ipm_iteration_count);
  REQUIRE(a.crossover_iteration_count == b.crossover_iteration_count);
  REQUIRE(a.primal_solution_status == b.primal_solution_status);
  REQUIRE(a.dual_solution_status == b.dual_solution_status);
  REQUIRE(a.basis_validity == b.basis_validity);
  // Bitwise: the same arithmetic in the same order
  REQUIRE(a.objective_function_value == b.objective_function_value);
  REQUIRE(a.num_primal_infeasibilities == b.num_primal_infeasibilities);
  REQUIRE(a.max_primal_infeasibility == b.max_primal_infeasibility);
  REQUIRE(a.sum_primal_infeasibilities == b.sum_primal_infeasibilities);
  REQUIRE(a.num_dual_infeasibilities == b.num_dual_infeasibilities);
  REQUIRE(a.max_dual_infeasibility == b.max_dual_infeasibility);
  REQUIRE(a.sum_dual_infeasibilities == b.sum_dual_infeasibilities);
  REQUIRE(a.num_semi_infeasibilities == b.num_semi_infeasibilities);
  REQUIRE(a.max_semi_infeasibility == b.max_semi_infeasibility);
  REQUIRE(a.sum_semi_infeasibilities == b.sum_semi_infeasibilities);
  REQUIRE(a.num_relative_primal_infeasibilities ==
          b.num_relative_primal_infeasibilities);
  REQUIRE(a.max_relative_primal_infeasibility ==
          b.max_relative_primal_infeasibility);
  REQUIRE(a.num_relative_dual_infeasibilities ==
          b.num_relative_dual_infeasibilities);
  REQUIRE(a.max_relative_dual_infeasibility ==
          b.max_relative_dual_infeasibility);
  REQUIRE(a.num_primal_residual_errors == b.num_primal_residual_errors);
  REQUIRE(a.max_primal_residual_error == b.max_primal_residual_error);
  REQUIRE(a.num_dual_residual_errors == b.num_dual_residual_errors);
  REQUIRE(a.max_dual_residual_error == b.max_dual_residual_error);
  REQUIRE(a.num_relative_primal_residual_errors ==
          b.num_relative_primal_residual_errors);
  REQUIRE(a.max_relative_primal_residual_error ==
          b.max_relative_primal_residual_error);
  REQUIRE(a.num_relative_dual_residual_errors ==
          b.num_relative_dual_residual_errors);
  REQUIRE(a.max_relative_dual_residual_error ==
          b.max_relative_dual_residual_error);
  REQUIRE(a.num_complementarity_violations ==
          b.num_complementarity_violations);
  REQUIRE(a.max_complementarity_violation == b.max_complementarity_violation);
  REQUIRE(a.primal_dual_objective_error == b.primal_dual_objective_error);
  const BeersSolution& x = reference.getSolution();
  const BeersSolution& y = candidate.getSolution();
  REQUIRE(x.value_valid == y.value_valid);
  REQUIRE(x.dual_valid == y.dual_valid);
  REQUIRE(x.col_value == y.col_value);
  REQUIRE(x.row_value == y.row_value);
  REQUIRE(x.col_dual == y.col_dual);
  REQUIRE(x.row_dual == y.row_dual);
  const BeersBasis& p = reference.getBasis();
  const BeersBasis& q = candidate.getBasis();
  REQUIRE(p.valid == q.valid);
  REQUIRE(p.alien == q.alien);
  REQUIRE(p.useful == q.useful);
  REQUIRE(p.was_alien == q.was_alien);
  REQUIRE(p.debug_id == q.debug_id);
  REQUIRE(p.debug_update_count == q.debug_update_count);
  REQUIRE(p.debug_origin_name == q.debug_origin_name);
  REQUIRE(p.col_status == q.col_status);
  REQUIRE(p.row_status == q.row_status);
  REQUIRE(reference.cumulativeSyntheticTick() ==
          candidate.cumulativeSyntheticTick());
  REQUIRE(reference.cumulativeBuildSyntheticTick() ==
          candidate.cumulativeBuildSyntheticTick());
  REQUIRE(reference.cumulativeScanWork() == candidate.cumulativeScanWork());
}

// Both objects get every edit; reference solves through the entry the
// request names, candidate through resolve(request).
struct Twin {
  Beers reference;
  Beers candidate;
  BeersSimplexRequest request;
  BeersProfiling reference_profiling;
  BeersProfiling candidate_profiling;

  template <typename Edit>
  void both(Edit edit) {
    edit(reference);
    edit(candidate);
  }

  const BuiltinSimplex& builtin() const {
    return dynamic_cast<const BuiltinSimplex&>(candidate.simplexSolver());
  }

  void solve(const std::string& step) {
    const int64_t resolves = builtin().resolveCount();
    const BeersStatus reference_call =
        request.entry == BeersSimplexEntry::kRun ? reference.run()
                                                 : reference.optimizeLp();
    const BeersStatus candidate_call = candidate.resolve(request);
    requireSameState(reference, candidate, reference_call, candidate_call,
                     step);
    INFO("step " << step);
    REQUIRE(builtin().resolveCount() == resolves + 1);
    REQUIRE(builtin().exportCount() == 0);
    REQUIRE(!builtin().lastDirectPathAdmissible());
    REQUIRE(builtin().lastRequest().entry == request.entry);
    REQUIRE(builtin().lastRequest().hints == request.hints);
    // Completed: never looser than the caller's value or the option
    const BeersOptions& options = candidate.getOptions();
    REQUIRE(builtin().lastRequest().iteration_limit <=
            request.iteration_limit);
    if (options.simplex_iteration_limit < kBeersIInf)
      REQUIRE(builtin().lastRequest().iteration_limit <=
              int64_t{options.simplex_iteration_limit});
    REQUIRE(builtin().lastRequest().objective_cutoff <=
            request.objective_cutoff);
    REQUIRE(builtin().lastRequest().objective_cutoff <=
            options.objective_bound);
    REQUIRE(builtin().lastRequest().time_limit <= request.time_limit);
  }
};

// Halve column j's range towards its current value, or fix it at a bound
void tighten(Beers& h, const BeersInt j) {
  const double lo = h.getLp().col_lower_[j];
  const double up = h.getLp().col_upper_[j];
  const double x =
      h.getSolution().value_valid ? h.getSolution().col_value[j] : 0.0;
  double new_lo = lo;
  double new_up = up;
  if (std::isfinite(lo) && x > lo + 1e-6) {
    new_up = lo + 0.5 * (x - lo);
  } else if (std::isfinite(up) && x < up - 1e-6) {
    new_lo = up - 0.5 * (up - x);
  } else {
    new_up = std::isfinite(lo) ? lo : (std::isfinite(up) ? up : 0.0);
    new_lo = new_up;
  }
  h.changeColBounds(j, new_lo, new_up);
}

void runSequence(const std::string& model, const BeersSimplexEntry entry,
                 const bool request_limits) {
  INFO("model " << model << ", entry " << int(entry) << ", request limits "
                << request_limits);
  // The twins run with threads = 1, which run() refuses on a task
  // scheduler of another width (Beers::initializeMultiThreading); the
  // scheduler is the process's, and a case before, or the optimizeLp()
  // sequence below, may have left a wider one
  Beers::resetGlobalScheduler(true);
  Twin twin;
  twin.request.entry = entry;
  if (request_limits) {
    // Limits a lean implementation would take from the request; the
    // built-in takes its limits from the options only
    twin.request.iteration_limit = 1;
    twin.request.time_limit = 0;
    twin.request.objective_cutoff = -kBeersInf;
    twin.request.hints = ~0u;
  }
  const std::string file =
      std::string(BEERS_CHECK_LP_DIR) + "/" + model + ".mps";
  twin.both([&](Beers& h) {
    h.setOptionValue("output_flag", false);
    h.setOptionValue("presolve", "off");
    h.setOptionValue("threads", 1);
    h.setOptionValue("solver", "simplex");
    REQUIRE(h.readModel(file) != BeersStatus::kError);
  });
  if (entry == BeersSimplexEntry::kOptimizeLp) {
    // optimizeLp() needs the caller's task scheduler and profiling
    beers::parallel::initialize_scheduler();
    twin.reference.initializeSingleThreadedProfiling(
        &twin.reference_profiling);
    twin.candidate.initializeSingleThreadedProfiling(
        &twin.candidate_profiling);
  }
  twin.solve("cold");
  const BeersInt n = twin.reference.getLp().num_col_;
  for (int k = 1; k <= 4; ++k) {
    const BeersInt j = BeersInt((37 * k) % n);
    twin.both([&](Beers& h) { tighten(h, j); });
    twin.solve("bound " + std::to_string(k));
  }
  twin.both([&](Beers& h) {
    h.setOptionValue("objective_bound",
                     h.getInfo().objective_function_value + 1e-7);
    tighten(h, BeersInt((29 * n) / 31 % n));
  });
  twin.solve("cutoff");
  {
    // The cutoff is set only as an option, yet the completed request
    // carries it (or the tighter one of the request)
    const double bound = twin.candidate.getOptions().objective_bound;
    REQUIRE(bound < kBeersInf);
    REQUIRE(twin.builtin().lastRequest().objective_cutoff ==
            std::min(bound, twin.request.objective_cutoff));
  }
  twin.both([&](Beers& h) { h.setOptionValue("objective_bound", kBeersInf); });
  twin.solve("uncut");
  twin.both(
      [&](Beers& h) { h.changeColCost(0, h.getLp().col_cost_[0] + 1.0); });
  twin.solve("cost");
  twin.both([&](Beers& h) {
    const BeersInt len = n < 5 ? n : 5;
    std::vector<BeersInt> index(len);
    std::vector<double> value(len, 1.0);
    double activity = 0;
    for (BeersInt c = 0; c < len; ++c) {
      index[c] = c;
      activity += h.getSolution().col_value[c];
    }
    h.addRow(-kBeersInf, activity - 1e-3 * std::fabs(activity) - 1e-3, len,
             index.data(), value.data());
  });
  twin.solve("add row");
  twin.both([&](Beers& h) {
    const BeersBasis basis = h.getBasis();
    const BeersInt j = BeersInt((11 * n) / 13 % n);
    h.changeColBounds(j, h.getLp().col_lower_[j] - 1.0,
                      h.getLp().col_upper_[j]);
    h.setBasis(basis);
  });
  twin.solve("set basis");
  twin.both([&](Beers& h) {
    h.setOptionValue("simplex_strategy", kSimplexStrategyPrimal);
    h.changeColCost(0, h.getLp().col_cost_[0] - 1.0);
  });
  twin.solve("primal");
  twin.both([&](Beers& h) {
    h.setOptionValue("simplex_strategy", kSimplexStrategyDual);
    h.setOptionValue("simplex_iteration_limit", 3);
    h.deleteRows(h.getLp().num_row_ - 1, h.getLp().num_row_ - 1);
  });
  twin.solve("delete row, iteration limit");
  REQUIRE(twin.builtin().lastRequest().iteration_limit ==
          std::min<int64_t>(3, twin.request.iteration_limit));
  twin.both([&](Beers& h) {
    h.setOptionValue("simplex_iteration_limit", kBeersIInf);
    h.clearSolver();
  });
  twin.solve("cold again");
  // A presolved solve: no basis, presolve on
  twin.both([&](Beers& h) {
    h.setOptionValue("presolve", "on");
    h.clearSolver();
  });
  twin.solve("presolve");
  twin.both([&](Beers& h) { h.setOptionValue("presolve", "off"); });
  // A time limit hit at once: the run time is past it
  twin.both([&](Beers& h) {
    h.setOptionValue("time_limit", 1e-9);
    h.clearSolver();
  });
  twin.solve("time limit");
  REQUIRE(twin.reference.getModelStatus() == BeersModelStatus::kTimeLimit);
  REQUIRE(twin.builtin().lastRequest().time_limit == 0);
  twin.both([&](Beers& h) { h.setOptionValue("time_limit", kBeersInf); });
  // An interrupt by the user's simplex interrupt callback after two
  // iterations of a cold solve
  twin.both([&](Beers& h) {
    h.setCallback(
        [](int callback_type, const std::string&,
           const BeersCallbackOutput* data_out, BeersCallbackInput* data_in,
           void*) {
          if (callback_type == kCallbackSimplexInterrupt &&
              data_out->simplex_iteration_count >= 2)
            data_in->user_interrupt = true;
        },
        nullptr);
    h.startCallback(kCallbackSimplexInterrupt);
    h.clearSolver();
  });
  twin.solve("interrupt");
  REQUIRE(twin.reference.getModelStatus() == BeersModelStatus::kInterrupt);
  twin.both([&](Beers& h) {
    h.stopCallback(kCallbackSimplexInterrupt);
    h.clearSolver();
  });
  twin.solve("after interrupt");
}

}  // namespace

TEST_CASE("simplex-resolve-matches-run", "[highs_simplex_resolve]") {
  for (const char* model : {"adlittle", "etamacro", "shell"})
    for (const bool limits : {false, true})
      runSequence(model, BeersSimplexEntry::kRun, limits);
}

TEST_CASE("simplex-resolve-matches-optimizelp", "[highs_simplex_resolve]") {
  for (const char* model : {"adlittle", "etamacro", "shell"})
    for (const bool limits : {false, true})
      runSequence(model, BeersSimplexEntry::kOptimizeLp, limits);
}
