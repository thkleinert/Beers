// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The boxes the leader presolve writes (ULPresolve): a row that asks
///         for a value beyond the box of a column never moves the box there.
///
///         Every case is one leader row c t + e x >= / = side with t and x in
///         [0, 1]; two cases have a third, fixed column in the row.  Where no
///         value of a box satisfies the row, by however much, or where the two
///         bounds of an equation cross by round-off, the box stays as it is.
// -----------------------------------------------------------------------------

#include <beers/core/ul_presolve.h>
#include <beers/data/instance_data.h>
#include <beers/data/model_ops.h>

#include <cstdio>
#include <string>

#include "TestUtil.hpp"

namespace {
using beers::util::InstanceData;
using beers_test::check;

struct Box {
  double lower, upper;
};

struct Case {
  std::string name;
  double c, e, side;
  bool equation;
  bool integer;
  Box t, x;            // the boxes before
  Box t_after, x_after;  // and after
  double z_coef = 0, z = 0;  // a third column of the row, fixed at z
};

void run(const Case& k) {
  InstanceData data;
  data.num_primal_vars = data.ul_num_primal_vars = 3;
  data.num_primal_constraints = data.ul_num_primal_constraints = 1;
  const char type = k.integer ? beers::util::hgs_integer()
                              : beers::util::hgs_continuous();
  data.primal_vars.resize(3);
  data.primal_vars.add_entry(0, k.t.lower, k.t.upper, type, "t");
  data.primal_vars.add_entry(1, k.x.lower, k.x.upper, type, "x");
  data.primal_vars.add_entry(2, k.z, k.z, beers::util::hgs_continuous(), "z");
  data.A.add_entry(0, 0, k.c);
  data.A.add_entry(1, 0, k.e);
  if (k.z_coef != 0) data.A.add_entry(2, 0, k.z_coef);
  data.a.add_entry(0, k.side);
  data.constraint_sense = {k.equation ? beers::util::hgs_equal()
                                      : beers::util::hgs_greater_equal()};
  beers::core::ULPresolve presolve;
  presolve.run(data, {}, k.integer);
  const auto& v = data.primal_vars;
  std::printf("%s: t [%g, %g], x [%g, %g]\n", k.name.c_str(), v.lb(0), v.ub(0),
              v.lb(1), v.ub(1));
  check(v.lb(0) == k.t_after.lower && v.ub(0) == k.t_after.upper &&
            v.lb(1) == k.x_after.lower && v.ub(1) == k.x_after.upper,
        k.name);
}

}  // namespace

int main() {
  const Box unit = {0, 1};
  // Control: 2 t + x >= 2.5 gives t >= 0.75 and x >= 0.5.
  run({"a row that tightens", 2, 1, 2.5, false, false, unit, unit,
       {0.75, 1}, {0.5, 1}});
  // t >= 2.5 is above the box.
  run({"beyond the upper bound", 2, -1, 5, true, false, unit, unit, unit,
       unit});
  // -2 t - x >= 1: t <= -0.5 is below it.
  run({"beyond the lower bound", -2, -1, 1, false, false, unit, unit, unit,
       unit});
  run({"beyond the lower bound, integer", -2, -1, 1, false, true, unit, unit,
       unit, unit});
  // At t = 1, x = 1 the row is off by 5e-7, at t = 0, x = 0 the next one.
  run({"above within the tolerance", 1, 1, 2 + 5e-7, false, false, unit, unit,
       unit, unit});
  run({"below within the tolerance", -1, -1, 5e-7, false, false, unit, unit,
       unit, unit});
  run({"far below, but within the tolerance of the row", -1e-4, -1, 5e-7,
       false, false, unit, unit, unit, unit});
  // t = 2.1 - 2 x = 0.3: the row's lower bound of t is above its upper one by
  // round-off, and both lie inside the box.
  run({"round-off inside the box", 1, 2, 2.1, true, false, unit, {0.9, 0.9},
       unit, {0.9, 0.9}});
  // 0.1 t + 7.1 x + 8.1 z = 72604576.46 has the solution t = 1.2, the end of the
  // box.  By round-off the row gives t >= 1.20000005 and t <= 1.19999990: the
  // lower bound beyond the box, the upper one inside it.  Then the mirror image.
  const Box a = {5645517.4, 5645517.4};
  run({"round-off at the upper end", 0.1, 7.1, 72604576.46, true, false,
       {0, 1.2}, a, {0, 1.2}, a, 8.1, 4014988});
  run({"round-off at the lower end", -0.1, 7.1, 72604576.46, true, false,
       {-1.2, 0}, a, {-1.2, 0}, a, 8.1, 4014988});
  // A box that is empty before is not touched, whatever the row says.
  run({"empty before", 2, 1, 2.5, false, false, {1, 0}, unit, {1, 0}, unit});
  run({"empty before, tiny coefficient", -1e-7, -1, 5e-8, false, false, {1, 0},
       unit, {1, 0}, unit});
  return beers_test::failures ? 1 : 0;
}
