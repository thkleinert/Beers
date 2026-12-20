// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// A program against the installed package that includes the headers of the
// branch-and-bound layer a user extension includes, by their paths below
// include/beers/bnb, with the domain header the policy context names,
// registers a complementarity branching policy and creates it through the
// registry (ctest beers_install_consumer).

#include <memory>
#include <string>

#include "beers/bnb/ComplementarityBranching.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/bnb/MipHeuristicHook.h"

namespace {

static_assert(sizeof(VariableDomain) > 0, "VariableDomain is a complete type");

class FirstCandidatePolicy
    : public beers::bnb::ComplementarityBranchingPolicy {
 public:
  const char* name() const override { return "consumer-first"; }
  beers::bnb::ComplBranchSelection select(
      const beers::bnb::ComplBranchContext& ctx) override {
    beers::bnb::ComplBranchSelection sel;
    if (!ctx.candidates.empty()) {
      sel.source = beers::bnb::ComplBranchSelection::Source::kViolated;
      sel.index = 0;
    }
    return sel;
  }
};

}  // namespace

int main() {
  using beers::bnb::ComplementarityBranchingPolicyRegistry;
  const bool registered = ComplementarityBranchingPolicyRegistry::registerPolicy(
      "consumer-first", "the first violated candidate", [] {
        return std::unique_ptr<beers::bnb::ComplementarityBranchingPolicy>(
            new FirstCandidatePolicy());
      });
  std::unique_ptr<beers::bnb::ComplementarityBranchingPolicy> policy =
      ComplementarityBranchingPolicyRegistry::create("consumer-first");
  const MipHeuristicHook* hook = nullptr;
  return registered && policy != nullptr && hook == nullptr &&
                 std::string(policy->name()) == "consumer-first"
             ? 0
             : 1;
}
