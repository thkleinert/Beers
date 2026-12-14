// A heuristic hook installed in place of the bilevel adapter, written
// against MipHeuristicHook with runHeuristics only, receives the kNode call
// at the node query frequency the solve set on the KKT model: node PADM's
// frequency, or the cadence of the registered kNode user heuristics.
// Available under the MIT License; see LICENSE.
#include <memory>
#include <string>

#include "Highs.h"
#include "beers/core/kkt_reformulation.h"
#include "beers/core/solver.h"
#include "beers/data/file_handling.hpp"
#include "beers/mip/MipHeuristicHook.h"
#include "catch.hpp"

namespace {
class NodeCallCounter : public MipHeuristicHook {
 public:
  long long node_calls = 0;
  void runHeuristics(MipHeuristicCallPoint call_point,
                     const HighsCallbackOutput&, HighsCallbackInput&) override {
    if (call_point == MipHeuristicCallPoint::kNode) ++node_calls;
  }
};

// Installs `hook` on the KKT model at the solve's first heuristic call
// point, in place of the bilevel adapter; with `node_freq` > 0 it also
// registers for kNode, which makes its node_freq the user-owned cadence
// when node PADM is off.
class ReplaceHook final : public beers::BilevelHeuristic {
 public:
  ReplaceHook(beers::core::KktReformulation& problem, MipHeuristicHook& hook,
              int node_freq)
      : problem_(problem), hook_(hook), node_freq_(node_freq) {}
  std::string name() const override { return "replace-hook"; }
  beers::HeuristicSchedule schedule() const override {
    beers::HeuristicSchedule s;
    if (node_freq_ > 0) {
      s.call_points = beers::HeuristicCallPoint::kRoot |
                      beers::HeuristicCallPoint::kNode;
      s.node_freq = node_freq_;
    }
    return s;
  }
  void on_solve_start(const beers::BilevelHeuristicContext&) override {
    const_cast<Highs&>(problem_.kkt_model()).setMipHeuristicHook(&hook_);
  }
  void run(const beers::BilevelHeuristicContext&,
           beers::BilevelCandidateSink&) override {}

 private:
  beers::core::KktReformulation& problem_;
  MipHeuristicHook& hook_;
  int node_freq_;
};

// kNode calls of the replacement hook: node PADM every `padm_freq`-th
// evaluated open node (0: node PADM off), user kNode cadence `user_freq`
// (0: the replacing heuristic does not register for kNode).
long long replacementNodeCalls(int padm_freq, int user_freq) {
  const std::string instance =
      std::string(BEERS_INSTANCE_ROOT) +
      "/benchmark-interdiction/general20-20-10-20-20-4";
  beers::core::KktReformulation problem(
      beers::util::FileHandling::get_mps_filename(instance),
      beers::util::FileHandling::get_aux_filename(instance),
      beers::core::RelaxationMode::LP_LP);
  NodeCallCounter hook;
  beers::core::Solver solver(problem);
  solver.add_heuristic(std::make_shared<ReplaceHook>(problem, hook, user_freq));
  beers::core::Options options;
  options.time_limit(60).threads(1);
  if (padm_freq > 0)
    options.padm_node_freq(padm_freq);
  else
    options.add_highs_option("bilevel_padm_node", "off");
  solver.solve(options);
  REQUIRE(solver.status() == beers::core::StatusCode::OPTIMAL);
  return hook.node_calls;
}
}  // namespace

TEST_CASE("replacement-hook-node-cadence", "[heuristic_hook]") {
  // node PADM's cadence: every node, then every 4th of the same nodes (the
  // tree does not depend on it: the replacement offers nothing)
  const long long every_node = replacementNodeCalls(1, 0);
  REQUIRE(every_node > 0);
  REQUIRE(replacementNodeCalls(4, 0) == every_node / 4);
  // the user-owned cadence, with node PADM off
  REQUIRE(replacementNodeCalls(0, 3) == every_node / 3);
  // no node engine and no kNode heuristic: no node calls
  REQUIRE(replacementNodeCalls(0, 0) == 0);
}
