// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The incumbent cutoff check of the restart policy
///         (beers::bnb::PairRestartCheck::due,
///         BranchAndBoundData::incumbentCutoffDecides; restart_policy.md,
///         "After an unchanged rebuild the incumbent's cutoff must decide
///         something") on a hand-built pair model, at every random seed of
///         a range.
///
///         In a tree the check needs an unchanged rebuild and then an
///         incumbent whose cutoff lets the probe pass resolve pairs the
///         global domain leaves open, which a benchmark instance shows on
///         some seeds only.  Here the test sets that state itself: the
///         stall flag, the incumbent and the tree-start references.  The
///         model decides what the pass finds, so no tree is searched.
///
///         The model is a set of independent gadgets, one complementarity
///         pair (h, t) each, with two rows x_i - t - z_i <= 0 (i = 1, 2):
///           min -sum x_i + cz sum z_i - 0.01 t + 0.01 h,
///           x, z, h in [0, 1], t in [0, 2].
///         The LP optimum is x = 1, z = 0, t = 2, h = 0.  The side t <= 0
///         makes both rows infeasible by 1; a row is repaired by x_i or
///         z_i, so the objective rises by 2 min(cz, 1) + 0.02.  Propagation
///         cannot refute the side (with t = 0 the row admits x_i = z_i = 1);
///         only the probe LP under the cutoff does.  The side h <= 0 changes
///         nothing.
///           quiet  gadget: cz = 0.1, the side t <= 0 rises by 0.22;
///           refute gadget: cz = 0.6, the side t <= 0 rises by 1.22: with
///                  the cutoff at the LP optimum + 1 it is refuted, and the
///                  pass decides h <= 0, which resolves the pair;
///           tail:  columns w_j in [0, 1] with rows w_j - h <= 0, so the
///                  decision h <= 0 propagates to w_j <= 0;
///           closed gadget: two more rows u_i - h - v_i <= 0 with u and v
///                  as x and z (cz = 0.6) and h at cost -0.01, so both
///                  sides rise by more than 1: no complementary point lies
///                  under the cutoff.
///         One integer column without entries makes the model a pair model
///         with integer columns, the only kind that takes the check.
// -----------------------------------------------------------------------------

#define CATCH_CONFIG_MAIN
#include <cmath>
#include <memory>
#include <utility>
#include <vector>

#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/LpRelaxation.h"
#include "beers/bnb/PairRestartCheck.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/lp_data/Highs.h"
#include "catch.hpp"

namespace {

constexpr int kNumSeeds = 40;

struct GadgetSpec {
  double cz = 0.1;
  int tail = 0;
  bool closed = false;
};
const GadgetSpec kQuiet{0.1, 0, false};
const GadgetSpec kRefute{0.6, 0, false};

struct Gadget {
  HighsInt t = -1, h = -1;
  std::vector<HighsInt> tail;
};

struct Model {
  HighsLp lp;
  std::vector<Gadget> gadgets;
  HighsInt integer_col = -1;
  double lp_optimum = 0.0;
};

// Column-wise model of the gadgets in this order; pair index = gadget index.
Model buildModel(const std::vector<GadgetSpec>& spec) {
  Model m;
  HighsLp& lp = m.lp;
  std::vector<HighsInt> start{0}, index;
  std::vector<double> value;
  HighsInt row = 0;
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
  for (const GadgetSpec& g : spec) {
    // Rows: 2 of t, then 2 of h (closed), then the tail's.
    const HighsInt t_row = row;
    const HighsInt h_row = t_row + 2;
    const HighsInt tail_row = h_row + (g.closed ? 2 : 0);
    row = tail_row + g.tail;
    Gadget gd;
    gd.t = addCol(-0.01, 2.0, 2.0, {{t_row, -1.0}, {t_row + 1, -1.0}});
    std::vector<std::pair<HighsInt, double>> h_entries;
    if (g.closed) h_entries = {{h_row, -1.0}, {h_row + 1, -1.0}};
    for (int j = 0; j < g.tail; ++j) h_entries.push_back({tail_row + j, -1.0});
    gd.h = addCol(g.closed ? -0.01 : 0.01, 1.0, g.closed ? 1.0 : 0.0,
                  h_entries);
    for (int i = 0; i < 2; ++i) addCol(-1.0, 1.0, 1.0, {{t_row + i, 1.0}});
    for (int i = 0; i < 2; ++i) addCol(g.cz, 1.0, 0.0, {{t_row + i, -1.0}});
    if (g.closed) {
      for (int i = 0; i < 2; ++i) addCol(-1.0, 1.0, 1.0, {{h_row + i, 1.0}});
      for (int i = 0; i < 2; ++i) addCol(g.cz, 1.0, 0.0, {{h_row + i, -1.0}});
    }
    for (int j = 0; j < g.tail; ++j)
      gd.tail.push_back(addCol(0.0, 1.0, 0.0, {{tail_row + j, 1.0}}));
    m.gadgets.push_back(gd);
    lp.bilevel_.pairs.emplace_back(gd.h, gd.t);
  }
  m.integer_col = addCol(0.0, 1.0, 0.0, {});
  lp.num_col_ = (HighsInt)lp.col_cost_.size();
  lp.num_row_ = row;
  lp.row_lower_.assign(row, -kHighsInf);
  lp.row_upper_.assign(row, 0.0);
  lp.integrality_.assign(lp.num_col_, HighsVarType::kContinuous);
  lp.integrality_[m.integer_col] = HighsVarType::kInteger;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = start;
  lp.a_matrix_.index_ = index;
  lp.a_matrix_.value_ = value;
  return m;
}

// The solver's state at a restart check of a tree whose last rebuild came
// back unchanged: the model loaded without presolve, the root LP solved and
// the probe LP seeded from it, the stall flag set, and the tree-start
// references of the incumbent trigger (the incumbent 100 above the LP
// optimum, the dual bound at it).
struct Harness {
  Model model;
  Highs owner;
  BeersOptions options;
  HighsCallback callback{nullptr};
  HighsSolution solution;
  HighsProfiling profiling;
  std::unique_ptr<BranchAndBound> mip;
  std::unique_ptr<beers::bnb::PairRestartCheck> check;

  // `probe_lp`: seed the probe LP; without it a pass only propagates.
  Harness(const std::vector<GadgetSpec>& spec, HighsInt seed,
          bool probe_lp = true)
      : model(buildModel(spec)) {
    owner.setOptionValue("output_flag", false);
    owner.setOptionValue("threads", 1);
    REQUIRE(owner.setOptionValue("random_seed", seed) == HighsStatus::kOk);
    REQUIRE(owner.initializeMultiThreading() == HighsStatus::kOk);
    options = owner.getOptions();
    mip.reset(new BranchAndBound(callback, options, model.lp, solution));
    profiling.multi_threaded = false;
    profiling.initialize(mip->timer_, false);
    mip->setProfiling(&profiling);
    mip->mipdata_.reset(new BranchAndBoundData(*mip));
    BranchAndBoundData& d = data();
    d.feastol = options.mip_feasibility_tolerance;
    d.epsilon = options.small_matrix_value;
    d.integer_cols = {model.integer_col};
    d.numintegercols = 1;
    d.setupDomainPropagation();
    LpRelaxation& rootlp = d.getLp();
    rootlp.setProfiling(&profiling);
    rootlp.loadModel();
    REQUIRE(rootlp.run() == LpRelaxation::Status::kOptimal);
    const std::vector<double>& x = rootlp.getSolution().col_value;
    REQUIRE((HighsInt)x.size() == model.lp.num_col_);
    double objective = 0.0;
    for (HighsInt j = 0; j < model.lp.num_col_; ++j)
      objective += model.lp.col_cost_[j] * x[j];
    REQUIRE(std::fabs(objective - model.lp_optimum) <= 1e-9);
    if (probe_lp) {
      d.complementarityProbeSeedLp(rootlp);
      REQUIRE(d.compl_probe_.lp != nullptr);
    }
    d.pair_restart_.rebuild_stalled = true;
    d.lower_bound = model.lp_optimum;
    d.upper_bound = model.lp_optimum + 100.0;
    check.reset(new beers::bnb::PairRestartCheck(*mip));
    check->start();
  }
  ~Harness() { owner.resetGlobalScheduler(true); }

  BranchAndBoundData& data() { return *mip->mipdata_; }
  // A tree incumbent `above` the LP optimum, with its cutoff.
  void setIncumbent(double above) {
    data().upper_bound = model.lp_optimum + above;
    data().upper_limit = model.lp_optimum + above;
  }
  HighsInt tightenedCols() {
    const VariableDomain& dom = data().getDomain();
    HighsInt n = 0;
    for (HighsInt j = 0; j < model.lp.num_col_; ++j)
      if (dom.col_lower_[j] > model.lp.col_lower_[j] ||
          dom.col_upper_[j] < model.lp.col_upper_[j])
        ++n;
    return n;
  }
};

std::vector<GadgetSpec> gadgets(int quiet, int refute) {
  std::vector<GadgetSpec> spec(quiet, kQuiet);
  spec.insert(spec.end(), refute, kRefute);
  return spec;
}

}  // namespace

// The probe pass resolves a tenth of the open pairs under the cutoff and the
// global domain none: the restart goes ahead, and the tree is left as it is
// for the rebuild.
TEST_CASE("probe-pass-share-triggers-the-restart",
          "[incumbent_cutoff_check]") {
  for (HighsInt seed = 0; seed < kNumSeeds; ++seed) {
    CAPTURE(seed);
    Harness h(gadgets(18, 2), seed);
    h.setIncumbent(1.0);
    REQUIRE(h.check->due());
    const beers::bnb::PairRestartState& st = h.data().pair_restart_;
    REQUIRE(st.check_open_pairs == 20);
    REQUIRE(st.check_decided_pairs == 2);
    REQUIRE(st.check_probe_pairs == 2);
    REQUIRE(st.check_time >= 0.0);
    REQUIRE_FALSE(st.check_proved);
    REQUIRE(st.incumbent_restarts == 1);
    REQUIRE(h.check->touchedDomain());
    REQUIRE_FALSE(h.check->closedTree());
    REQUIRE(h.tightenedCols() == 0);
  }
}

// Control of the model: without the probe LP the pass only propagates, which
// refutes no side, so the same check keeps the tree.
TEST_CASE("propagation-alone-resolves-nothing", "[incumbent_cutoff_check]") {
  for (HighsInt seed = 0; seed < kNumSeeds; ++seed) {
    CAPTURE(seed);
    Harness h(gadgets(18, 2), seed, /*probe_lp=*/false);
    h.setIncumbent(1.0);
    REQUIRE_FALSE(h.check->due());
    const beers::bnb::PairRestartState& st = h.data().pair_restart_;
    REQUIRE(st.check_open_pairs == 20);
    REQUIRE(st.check_time >= 0.0);
    REQUIRE(st.check_decided_pairs == 0);
    REQUIRE(st.check_probe_pairs == 0);
    REQUIRE(st.incumbent_restarts == 0);
    REQUIRE(h.tightenedCols() == 0);
  }
}

// One pair short of the tenth: the tree is kept and no restart of the cap is
// spent.  The pass's column decision goes into the global domain and
// propagates there; the same incumbent does not check again.  With a tenth
// of the columns tightened the stall flag is stale, and the next incumbent
// restarts without a check.
TEST_CASE("declined-check-keeps-its-decisions-then-the-flag-is-stale",
          "[incumbent_cutoff_check]") {
  for (HighsInt seed = 0; seed < kNumSeeds; ++seed) {
    CAPTURE(seed);
    std::vector<GadgetSpec> spec = gadgets(19, 0);
    GadgetSpec tailed = kRefute;
    tailed.tail = 14;
    spec.push_back(tailed);
    Harness h(spec, seed);
    const Gadget& g = h.model.gadgets.back();
    h.setIncumbent(1.0);
    REQUIRE_FALSE(h.check->due());
    const beers::bnb::PairRestartState& st = h.data().pair_restart_;
    REQUIRE(st.check_open_pairs == 20);
    REQUIRE(st.check_decided_pairs == 1);
    REQUIRE(st.check_probe_pairs == 1);
    REQUIRE_FALSE(st.check_proved);
    REQUIRE(st.incumbent_restarts == 0);
    REQUIRE(h.check->touchedDomain());
    REQUIRE_FALSE(h.check->closedTree());
    const VariableDomain& dom = h.data().getDomain();
    REQUIRE_FALSE(dom.infeasible());
    REQUIRE(dom.col_upper_[g.h] == 0.0);
    for (HighsInt w : g.tail) REQUIRE(dom.col_upper_[w] == 0.0);
    // h and its tail, 15 of the 135 columns.
    REQUIRE(h.tightenedCols() == 15);

    // The incumbent already checked: no second check.
    h.data().pair_restart_.check_time = -2.0;
    REQUIRE_FALSE(h.check->due());
    REQUIRE(st.check_time == -2.0);

    // A better one: the flag is stale, the restart needs no check.
    h.setIncumbent(0.5);
    REQUIRE(h.check->due());
    REQUIRE(st.check_time == -2.0);
    REQUIRE(st.check_tightened_cols == 15);
    REQUIRE(st.incumbent_restarts == 1);
    REQUIRE_FALSE(h.check->touchedDomain());
  }
}

// Control of the stale flag: the same decision without a tail tightens one
// column, so the next incumbent is checked again.
TEST_CASE("few-tightened-columns-keep-the-check",
          "[incumbent_cutoff_check]") {
  for (HighsInt seed = 0; seed < kNumSeeds; ++seed) {
    CAPTURE(seed);
    Harness h(gadgets(19, 1), seed);
    h.setIncumbent(1.0);
    REQUIRE_FALSE(h.check->due());
    REQUIRE(h.tightenedCols() == 1);
    h.data().pair_restart_.check_time = -2.0;
    // The second pass is admitted whatever the first took of the probes'
    // wall budget.
    h.data().pair_restart_.check_wall = 0.0;
    h.setIncumbent(0.5);
    REQUIRE_FALSE(h.check->due());
    const beers::bnb::PairRestartState& st = h.data().pair_restart_;
    REQUIRE(st.check_time >= 0.0);
    REQUIRE(st.check_tightened_cols == 1);
    REQUIRE(st.check_decided_pairs == 1);
    // The pair is resolved in the global domain now, not by the pass.
    REQUIRE(st.check_probe_pairs == 0);
    REQUIRE(st.incumbent_restarts == 0);
  }
}

// Without the stall flag the trigger restarts without a check.
TEST_CASE("no-stall-flag-no-check", "[incumbent_cutoff_check]") {
  for (HighsInt seed = 0; seed < kNumSeeds; ++seed) {
    CAPTURE(seed);
    Harness h(gadgets(19, 1), seed);
    h.data().pair_restart_.rebuild_stalled = false;
    h.data().pair_restart_.check_time = -2.0;
    h.setIncumbent(1.0);
    REQUIRE(h.check->due());
    REQUIRE(h.data().pair_restart_.check_time == -2.0);
    REQUIRE(h.data().pair_restart_.incumbent_restarts == 1);
    REQUIRE(h.tightenedCols() == 0);
  }
}

// Both sides of one pair are refuted under the cutoff: the pass proves that
// no better solution exists, and the check closes the tree instead of
// restarting it.
TEST_CASE("proof-closes-the-tree", "[incumbent_cutoff_check]") {
  for (HighsInt seed = 0; seed < kNumSeeds; ++seed) {
    CAPTURE(seed);
    std::vector<GadgetSpec> spec = gadgets(19, 0);
    GadgetSpec closed = kRefute;
    closed.closed = true;
    spec.push_back(closed);
    Harness h(spec, seed);
    h.setIncumbent(1.0);
    REQUIRE_FALSE(h.check->due());
    const beers::bnb::PairRestartState& st = h.data().pair_restart_;
    REQUIRE(st.check_proved);
    REQUIRE(st.check_decided_pairs == st.check_open_pairs);
    REQUIRE(st.incumbent_restarts == 0);
    REQUIRE(h.check->closedTree());
    REQUIRE(h.data().getDomain().infeasible());
  }
}
