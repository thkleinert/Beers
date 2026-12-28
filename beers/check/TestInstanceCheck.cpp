// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  A reported point is checked against the instance as loaded, not
///         against the boxes the bilevel presolve leaves (InstanceCheck).
///
///         Each case runs the bilevel presolve and then stands in for a
///         presolve that went wrong: it widens a box, drops the integrality of
///         a column or removes a row, so that the optimum of the model lies
///         outside the instance.  The solve has to end with "Numerical
///         trouble".  The control, without that change, ends Optimal at the
///         value derived by hand.  Two models: one that is a plain LP behind
///         the presolve, and one with pairs, which BranchAndBound solves.
///
///         The check itself is asked for single points as well: every kind of
///         side, and a side so large that the sum of the row is only right to
///         its last place.
// -----------------------------------------------------------------------------

#include <beers/core/instance_check.h>
#include <beers/core/kkt_model.h>
#include <beers/core/kkt_reformulation.h>
#include <beers/core/solver.h>
#include <beers/data/instance_loader.h>

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <string>
#include <vector>
#include <unistd.h>

#include "HeuristicTestModels.hpp"
#include "SolveTestSupport.hpp"
#include "TestUtil.hpp"

namespace {
using beers::core::KktReformulation;
using beers::core::RelaxationMode;
using beers::core::StatusCode;
using beers::util::InstanceData;
using beers_test::check;

// min -t over the leader columns t, x in [0, 1] with q: t + x >= 0.5 and
// t - x <= 0.75.  The follower column w in [0, 1] is alone in its row, so
// presolve settles it and an LP is left: t = 1, x >= 0.25, objective -1.
const char* const kLpMps =
    "NAME CHECKLP\n"
    "ROWS\n N OBJ\n G Q\n L D\n L F\n"
    "COLUMNS\n"
    " T OBJ -1.0\n T Q 1.0\n T D 1.0\n"
    " X Q 1.0\n X D -1.0\n"
    " W F 1.0\n"
    "RHS\n RHS Q 0.5\n RHS D 0.75\n RHS F 1.0\n"
    "BOUNDS\n UP BND T 1.0\n UP BND X 1.0\n UP BND W 1.0\n"
    "ENDATA\n";
const char* const kLpAux =
    "@NUMVARS\n1\n@NUMCONSTRS\n1\n@VARSBEGIN\nW -1.0\n@VARSEND\n"
    "@CONSTRSBEGIN\nF\n@CONSTRSEND\n";

InstanceData load(const std::string& mps, const std::string& aux) {
  std::string dir =
      (std::filesystem::temp_directory_path() / "beers-check-XXXXXX").string();
  if (!mkdtemp(&dir[0])) throw std::runtime_error("mkdtemp failed");
  std::ofstream(dir + "/m.mps") << mps;
  std::ofstream(dir + "/m.aux") << aux << "@NAME\nm\n@MPS\nm.mps\n";
  beers::util::InstanceLoader loader(dir + "/m.mps", dir + "/m.aux");
  const InstanceData data = loader.get_instance_data();
  std::filesystem::remove_all(dir);
  return data;
}

void set_box(InstanceData& data, int col, double lower, double upper,
             char type) {
  data.primal_vars.add_entry(col, lower, upper, type,
                             data.primal_vars.name(col));
}

using Change = std::function<void(InstanceData&)>;

// The verdict on a point (x, y): the place of the largest violation, or "".
void judge(const std::string& name, const InstanceData& data,
           const std::vector<double>& point, const std::string& place) {
  const auto violation =
      beers::core::InstanceCheck(data, true).check(point, 1e-6);
  std::printf("%s: \"%s\"\n", name.c_str(), violation.worst.c_str());
  check(violation.worst == place, name);
}

// Solves `data` after its bilevel presolve and `change` (none: the control).
void run(const std::string& name, const InstanceData& data,
         RelaxationMode mode, const Change& change, double optimum) {
  KktReformulation problem(data, mode);
  problem.model().run_bilevel_presolve();
  if (change)
    change(const_cast<InstanceData&>(problem.model().instance_data()));
  beers::core::Solver solver(problem);
  beers::core::Solver::Options options;
  beers_test::set_option(options, "threads", HighsInt(1));
  beers_test::set_option(options, "time_limit", 30.0);
  solver.solve(options);
  if (change) {
    check(solver.status() == StatusCode::NUMERIC, name + ": refused");
    check(solver.incumbent() == std::numeric_limits<double>::infinity(),
          name + ": no incumbent claimed");
  } else {
    check(solver.status() == StatusCode::OPTIMAL &&
              std::fabs(solver.incumbent() - optimum) < 1e-6,
          name + ": optimal");
  }
}

}  // namespace

int main() {
  const char integer = beers::util::hgs_integer();
  const char continuous = beers::util::hgs_continuous();

  const InstanceData lp = load(kLpMps, kLpAux);
  run("LP", lp, RelaxationMode::LP_LP, nullptr, -1.0);
  // t = 1.75, x = 1.
  run("LP, box of t up to 3", lp, RelaxationMode::LP_LP,
      [&](InstanceData& d) { set_box(d, 0, 0.0, 3.0, continuous); }, 0);

  // Bard's example with x <= 3.5: on [2, 4] the objective is 8 - 5x.
  InstanceData pairs = load(heuristic_test_models::bard_mps(),
                            heuristic_test_models::bard_aux());
  set_box(pairs, 0, 0.0, 3.5, continuous);
  run("pairs", pairs, RelaxationMode::LP_LP, nullptr, -9.5);
  // x = 4, y = 4.
  run("pairs, box of x up to 10", pairs, RelaxationMode::LP_LP,
      [&](InstanceData& d) { set_box(d, 0, 0.0, 10.0, continuous); }, 0);

  // The rows are -x - y <= -3, -2x + y <= 0, 2x + y <= 12, 3x - 2y <= 4.
  set_box(pairs, 0, 0.0, 10.0, continuous);
  judge("a feasible point", pairs, {4.0, 4.0}, "");
  judge("within the tolerance", pairs, {4.0, 4.0 + 5e-7}, "");
  judge("lower bound", lp, {0.6, -0.2, 1.0}, "lower bound of X by 0.2");
  judge("upper bound", lp, {1.5, 1.0, 1.0}, "upper bound of T by 0.5");
  judge("first follower row", pairs, {1.0, 1.0}, "follower row 0 by 1");
  judge("last follower row", pairs, {4.0, 3.0}, "follower row 3 by 2");
  judge("not a number", pairs, {4.0, std::nan("")}, "upper bound of Y by inf");
  // A follower row that presolve made an equation is judged as loaded.
  {
    InstanceData changed = pairs;
    const beers::core::InstanceCheck loaded(changed, false);
    changed.constraint_sense[1] = beers::util::hgs_equal();
    check(loaded.check({4.0, 4.0}, 1e-6).worst.empty(),
          "a row that became an equation");
  }
  // t + x <= 1.1e11: the exact sum is 4e-6 too large, the sum in doubles, whose
  // last place is worth 1.5e-5 there, is not.  1e-4 too much is refused.
  {
    InstanceData large = lp;
    large.A = InstanceData().A;
    large.A.add_entry(0, 1, -1.0);
    large.A.add_entry(1, 1, -1.0);
    large.a = InstanceData().a;
    large.a.add_entry(1, -1.1e11);
    set_box(large, 0, 0.0, 1.0, continuous);
    set_box(large, 1, 0.0, 2e11, continuous);
    judge("side of 1.1e11, last place", large, {4e-6, 1.1e11, 1.0}, "");
    judge("side of 1.1e11, 1e-4", large, {1e-4, 1.1e11, 1.0},
          "leader row 1 by 0.000107");
  }

  // The same with x integer: x = 3, or x = 1, with the objective -7.
  set_box(pairs, 0, 0.0, 3.5, integer);
  run("integer leader", pairs, RelaxationMode::MIP_LP, nullptr, -7.0);
  run("integer leader, continuous in the model", pairs, RelaxationMode::MIP_LP,
      [&](InstanceData& d) { set_box(d, 0, 0.0, 3.5, continuous); }, 0);
  // Under lp-lp the leader is continuous: nothing to refuse.
  run("integer leader under lp-lp", pairs, RelaxationMode::LP_LP, nullptr,
      -9.5);

  // A row the model does not have: D, t - x <= 0.75, with x = 0.
  {
    InstanceData fixed = lp;
    set_box(fixed, 1, 0.0, 0.0, continuous);
    for (const bool drop : {false, true}) {
      KktReformulation problem(fixed, RelaxationMode::LP_LP);
      // Leader presolve would put the row into the box of t.
      beers::util::FeatureControlFields features;
      features.bilevel_presolve_upper_level = false;
      problem.model().set_feature_controls(features);
      problem.model().build_model();
      Highs& model = const_cast<Highs&>(problem.model().kkt_model());
      model.setOptionValue("output_flag", false);
      if (drop) {
        const HighsLp& built = model.getLp();
        for (HighsInt row = 0; row < 2; ++row)
          if (std::fabs(std::fabs(built.row_lower_[row]) - 0.75) < 1e-9 ||
              std::fabs(std::fabs(built.row_upper_[row]) - 0.75) < 1e-9)
            model.changeRowBounds(row, -kHighsInf, kHighsInf);
      }
      const auto status = problem.model().run_mip(30.0);
      check(problem.model().refusal_reason().empty() == !drop,
            "a reason only for a refused point");
      check(status == (drop ? beers::MIPSolverExitCode::NUMERIC
                            : beers::MIPSolverExitCode::OPTIMAL),
            drop ? "LP without row D: refused" : "LP with x = 0: optimal");
    }
  }
  return beers_test::failures ? 1 : 0;
}
