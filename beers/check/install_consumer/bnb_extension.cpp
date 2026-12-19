// A program against the installed package that includes the headers of the
// branch-and-bound layer a user extension includes, by their paths below
// include/beers/bnb, with the domain header the policy context names,
// registers a complementarity branching policy and creates it through the
// registry (ctest beers_install_consumer).
// Available under the MIT License; see LICENSE.

#include <memory>
#include <string>

#include "beers/bnb/ComplementarityBranching.h"
#include "beers/bnb/HighsDomain.h"
#include "beers/bnb/MipHeuristicHook.h"

namespace {

static_assert(sizeof(HighsDomain) > 0, "HighsDomain is a complete type");

class FirstCandidatePolicy
    : public beers::mip::ComplementarityBranchingPolicy {
 public:
  const char* name() const override { return "consumer-first"; }
  beers::mip::ComplBranchSelection select(
      const beers::mip::ComplBranchContext& ctx) override {
    beers::mip::ComplBranchSelection sel;
    if (!ctx.candidates.empty()) {
      sel.source = beers::mip::ComplBranchSelection::Source::kViolated;
      sel.index = 0;
    }
    return sel;
  }
};

}  // namespace

int main() {
  using beers::mip::ComplementarityBranchingPolicyRegistry;
  const bool registered = ComplementarityBranchingPolicyRegistry::registerPolicy(
      "consumer-first", "the first violated candidate", [] {
        return std::unique_ptr<beers::mip::ComplementarityBranchingPolicy>(
            new FirstCandidatePolicy());
      });
  std::unique_ptr<beers::mip::ComplementarityBranchingPolicy> policy =
      ComplementarityBranchingPolicyRegistry::create("consumer-first");
  const MipHeuristicHook* hook = nullptr;
  return registered && policy != nullptr && hook == nullptr &&
                 std::string(policy->name()) == "consumer-first"
             ? 0
             : 1;
}
