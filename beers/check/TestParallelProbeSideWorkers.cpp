// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The parallel root probe's side workers (beers::bnb::RootProbe,
///         compl_probe.md, "Side workers never touch shared MIP state") on
///         a hand-built pair model, at every random seed of a range.
///
///         The pass fans out for an LP-backed pass over at least 64 column
///         pairs on more than one thread.  A side worker's LP that refutes
///         a side builds a dual proof and skips the clique extraction,
///         which writes shared state; the pass's BEERS_PROBE_TRACE line
///         counts those proofs and the shared accesses on side threads.  On
///         a benchmark instance the number of side-worker proofs depends on
///         the run.  Here every third pair is refutable by the probe LP
///         only, so each worker's slice holds refutable pairs and each side
///         worker must build proofs.
///
///         The model is the gadget model of TestIncumbentCutoffCheck.cpp
///         without integer columns: one pair (h, t) per gadget, with two
///         rows x_i - t - z_i <= 0 (i = 1, 2),
///           min -sum x_i + cz sum z_i - 0.01 t + 0.01 h,
///           x, z, h in [0, 1], t in [0, 2].
///         The side t <= 0 raises the objective by 2 cz + 0.02 over the LP
///         optimum x = 1, z = 0, t = 2, h = 0; propagation cannot refute
///         it.  With the cutoff at the LP optimum + 1 the gadgets with
///         cz = 0.6 are refuted (decision h <= 0), those with cz = 0.1 are
///         not.
// -----------------------------------------------------------------------------

#define CATCH_CONFIG_RUNNER
#include <unistd.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/LpRelaxation.h"
#include "beers/bnb/ProbeSideThread.h"
#include "beers/bnb/RootProbe.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/lp_data/Highs.h"
#include "catch.hpp"

namespace {

constexpr int kNumSeeds = 40;
constexpr int kNumGadgets = 96;
constexpr int kNumWorkers = 4;
constexpr const char* kTracePath = "parallel_probe_side_workers.err";

bool refutable(int gadget) { return gadget % 3 == 2; }

struct Model {
  HighsLp lp;
  std::vector<HighsInt> h;  // per gadget
  double lp_optimum = 0.0;
};

Model buildModel() {
  Model m;
  HighsLp& lp = m.lp;
  std::vector<HighsInt> start{0}, index;
  std::vector<double> value;
  // `opt`: the column's value at the LP optimum.
  auto addCol = [&](double cost, double up, double opt,
                    const std::vector<std::pair<HighsInt, double>>& entries) {
    lp.col_cost_.push_back(cost);
    lp.col_lower_.push_back(0.0);
    lp.col_upper_.push_back(up);
    m.lp_optimum += cost * opt;
    for (const auto& e : entries) {
      index.push_back(e.first);
      value.push_back(e.second);
    }
    start.push_back((HighsInt)index.size());
    return (HighsInt)lp.col_cost_.size() - 1;
  };
  for (int g = 0; g < kNumGadgets; ++g) {
    const HighsInt row = 2 * g;
    const double cz = refutable(g) ? 0.6 : 0.1;
    const HighsInt t = addCol(-0.01, 2.0, 2.0, {{row, -1.0}, {row + 1, -1.0}});
    const HighsInt h = addCol(0.01, 1.0, 0.0, {});
    for (int i = 0; i < 2; ++i) addCol(-1.0, 1.0, 1.0, {{row + i, 1.0}});
    for (int i = 0; i < 2; ++i) addCol(cz, 1.0, 0.0, {{row + i, -1.0}});
    m.h.push_back(h);
    lp.bilevel_.pairs.emplace_back(h, t);
  }
  lp.num_col_ = (HighsInt)lp.col_cost_.size();
  lp.num_row_ = 2 * kNumGadgets;
  lp.row_lower_.assign(lp.num_row_, -kHighsInf);
  lp.row_upper_.assign(lp.num_row_, 0.0);
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = start;
  lp.a_matrix_.index_ = index;
  lp.a_matrix_.value_ = value;
  return m;
}

// stderr into kTracePath while alive.
class StderrCapture {
 public:
  StderrCapture() {
    FILE* f = std::fopen(kTracePath, "w");
    REQUIRE(f != nullptr);
    std::fflush(stderr);
    saved_ = dup(STDERR_FILENO);
    const bool redirected =
        saved_ >= 0 && dup2(fileno(f), STDERR_FILENO) >= 0;
    std::fclose(f);
    REQUIRE(redirected);
  }
  ~StderrCapture() { restore(); }
  std::string restore() {
    if (saved_ < 0) return text_;
    std::fflush(stderr);
    dup2(saved_, STDERR_FILENO);
    close(saved_);
    saved_ = -1;
    std::ifstream in(kTracePath);
    std::stringstream ss;
    ss << in.rdbuf();
    text_ = ss.str();
    return text_;
  }

 private:
  int saved_ = -1;
  std::string text_;
};

struct PassLine {
  int workers = -1;
  long long decisions = -1, side_proofs = -1, side_accesses = -1;
};

// The pass line of the trace, "[probe-par] W workers, D decisions merged,
// P side-worker proofs, A side-thread shared accesses, ...".
PassLine parsePassLine(const std::string& trace) {
  PassLine line;
  std::istringstream in(trace);
  std::string s;
  while (std::getline(in, s))
    if (std::sscanf(s.c_str(),
                    "[probe-par] %d workers, %lld decisions merged, %lld "
                    "side-worker proofs, %lld side-thread shared accesses",
                    &line.workers, &line.decisions, &line.side_proofs,
                    &line.side_accesses) == 4)
      return line;
  return PassLine();
}

}  // namespace

TEST_CASE("side-workers-build-proofs-without-shared-access",
          "[parallel_probe_side_workers]") {
  const Model model = buildModel();
  int num_refutable = 0, side_refutable = 0;
  for (int g = 0; g < kNumGadgets; ++g) {
    if (!refutable(g)) continue;
    ++num_refutable;
    // The scan order is the pair order (no root snapshot), sliced
    // round-robin; slice 0 is the main thread's.
    if (g % kNumWorkers != 0) ++side_refutable;
  }
  for (HighsInt seed = 0; seed < kNumSeeds; ++seed) {
    CAPTURE(seed);
    Highs owner;
    owner.setOptionValue("output_flag", false);
    owner.setOptionValue("threads", kNumWorkers);
    REQUIRE(owner.setOptionValue("random_seed", seed) == HighsStatus::kOk);
    REQUIRE(owner.initializeMultiThreading() == HighsStatus::kOk);
    BeersOptions options = owner.getOptions();
    HighsCallback callback(nullptr);
    HighsSolution solution;
    HighsLp lp = model.lp;
    BranchAndBound mip(callback, options, lp, solution);
    HighsProfiling profiling;
    profiling.multi_threaded = false;
    profiling.initialize(mip.timer_, false);
    mip.setProfiling(&profiling);
    mip.mipdata_.reset(new BranchAndBoundData(mip));
    BranchAndBoundData& data = *mip.mipdata_;
    data.feastol = options.mip_feasibility_tolerance;
    data.epsilon = options.small_matrix_value;
    data.setupDomainPropagation();
    LpRelaxation& rootlp = data.getLp();
    rootlp.setProfiling(&profiling);
    rootlp.loadModel();
    REQUIRE(rootlp.run() == LpRelaxation::Status::kOptimal);
    data.upper_limit = model.lp_optimum + 1.0;

    const int64_t hits0 = probeSideThreadHits();
    StderrCapture capture;
    const HighsInt decided = beers::bnb::RootProbe(data, &rootlp).run();
    const std::string trace = capture.restore();
    CAPTURE(trace);

    // Every refutable pair is decided, by the worker whose slice holds it.
    REQUIRE(decided == num_refutable);
    const VariableDomain& dom = data.getDomain();
    REQUIRE_FALSE(dom.infeasible());
    for (int g = 0; g < kNumGadgets; ++g)
      REQUIRE(dom.col_upper_[model.h[g]] == (refutable(g) ? 0.0 : 1.0));
    const PassLine line = parsePassLine(trace);
    REQUIRE(line.workers == kNumWorkers);
    REQUIRE(line.decisions == num_refutable);
    REQUIRE(line.side_proofs >= side_refutable);
    REQUIRE(line.side_accesses == 0);
    REQUIRE(probeSideThreadHits() == hits0);
    REQUIRE(trace.find("shared state touched on a side thread") ==
            std::string::npos);
    owner.resetGlobalScheduler(true);
  }
}

int main(int argc, char* argv[]) {
  // Before anything reads it (latched on first use).
  setenv("BEERS_PROBE_TRACE", "1", 1);
  const int result = Catch::Session().run(argc, argv);
  std::remove(kTracePath);
  return result;
}
