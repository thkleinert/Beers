// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Unit tests of joint duality fixing (core/joint_fixing.h): which
///         follower variables the rule fixes, where it takes their value
///         from, and what stops it.  Follower rows and objectives are
///         written down here, in MAXIMIZE convention; variable 0 is the
///         leader x unless a case says otherwise.
// -----------------------------------------------------------------------------

#include <cmath>
#include <string>
#include <utility>
#include <vector>

#include <beers/core/joint_fixing.h>
#include <beers/data/model_ops.h>

#include "TestUtil.hpp"

namespace
{
  using beers::core::JointFixing;
  using beers::core::LLRow;
  using beers_test::check;

  const double kInf = beers::util::hgs_infinity();

  struct Follower
  {
    int n_leader = 1;
    std::vector<double> lb, ub, dl;
    std::vector<LLRow>  rows;

    int var(double l, double u, double d = 0.0)
    {
      lb.push_back(l);
      ub.push_back(u);
      dl.push_back(d);
      return (int) lb.size() - 1;
    }
    int row(const std::vector<std::pair<int, double>>& e, double rhs,
            bool eq = false)
    {
      LLRow r;
      for (const auto& p : e)
        {
          r.idx.push_back(p.first);
          r.val.push_back(p.second);
        }
      r.rhs = rhs;
      r.eq = eq;
      rows.push_back(r);
      return (int) rows.size() - 1;
    }
    JointFixing solve(long work_limit = 1000000) const
    {
      return beers::core::joint_duality_fixing(
        {rows, lb, ub, dl, n_leader, 1e-7, work_limit});
    }
    // "2:ub 3:r1": the fixed variables and where their values come from.
    std::string pins(long work_limit = 1000000) const
    {
      std::string s;
      for (const JointFixing::Pin& p : solve(work_limit).pins)
        s += (s.empty() ? "" : " ") + std::to_string(p.col) + ":" +
             (p.row >= 0 ? "r" + std::to_string(p.row)
                         : p.at_upper ? "ub" : "lb");
      return s;
    }
  };

  void expect(const Follower& f, const std::string& want, const std::string& what)
  {
    const std::string got = f.pins();
    check(got == want, what + ": got [" + got + "], want [" + want + "]");
  }

  // No row blocks the move: fixed without the help of another variable.
  void single_variable()
  {
    Follower f;
    f.var(0, 3);
    f.var(0, 5, -1.0);   // wants down, coefficient +1: free to go
    f.var(0, 5, 1.0);    // wants up, coefficient -1: free to go
    f.var(0, 5, 0.0);    // tie
    f.var(0, 5, 1e-8);   // a tie up to the objective tolerance
    f.var(-kInf, 5, -1.0);  // no bound in the improving direction
    f.var(2, 2, 1.0);    // fixed by the instance
    f.row({{0, 1.0}, {1, 1.0}, {2, -1.0}, {3, 1.0}, {4, -1.0}, {5, 1.0},
           {6, 1.0}}, 1.0);
    expect(f, "1:lb 2:ub", "single variables");
  }

  // y1 <= y2 <= y3 with a common upper bound: each is blocked by the next.
  void chain()
  {
    Follower f;
    f.var(0, 1);
    for (int k = 0; k < 3; ++k) f.var(0, 5, 1.0);
    f.row({{1, 1.0}, {2, -1.0}}, 0.0);
    f.row({{2, 1.0}, {3, -1.0}}, 0.0);
    expect(f, "1:ub 2:ub 3:ub", "chain");

    Follower g = f;
    g.ub[3] = 4.0;       // y2 cannot reach 5, so y1 cannot either
    expect(g, "3:ub", "chain with a short end");
    g = f;
    g.dl[2] = 0.0;       // the leader may want y2 low
    expect(g, "3:ub", "chain through a tie");
  }

  // The mirror image: y1 >= y2 >= x, everything wants down.
  void chain_down_to_a_row()
  {
    Follower f;
    f.var(0, 3);
    f.var(0, kInf, -1.0);
    f.var(0, kInf, -1.0);
    const int r = f.row({{0, 1.0}, {2, -1.0}}, 0.0);
    f.row({{2, 1.0}, {1, -1.0}}, 0.0);
    // y2 = x, but y1 = 0 is infeasible for x > 0 and no row in y1 alone
    // gives its value.
    expect(f, "2:r" + std::to_string(r), "value given by a row, downwards");
  }

  // The value is the minimum of several bounds and must be one of them.
  void smallest_of_several()
  {
    Follower f;
    f.var(0, 3);
    f.var(0, 9, 1.0);
    f.row({{1, 1.0}, {0, -1.0}}, 1.0);   // y <= x + 1
    const int r = f.row({{1, 2.0}, {0, -2.0}}, 0.0);   // y <= x
    expect(f, "1:r" + std::to_string(r), "the smaller row at every x");
    Follower g = f;
    g.ub[1] = 2.0;       // min(x, 2) is neither x nor 2
    expect(g, "", "a row and a bound that cross");
    g = f;
    g.row({{1, 1.0}, {0, 1.0}}, 3.0);    // y <= 3 - x
    expect(g, "", "two rows that cross");
  }

  // A variable outside J in the row counts with its whole box.
  void blocked_by_another_variable()
  {
    Follower f;
    f.var(0, 1);
    f.var(0, 4, 1.0);
    f.var(0, 6, 0.0);
    f.row({{1, 1.0}, {2, 1.0}}, 10.0);
    expect(f, "1:ub", "room for the other variable");
    f.ub[2] = 7.0;
    expect(f, "", "no room for the other variable");
    f.ub[2] = kInf;
    expect(f, "", "the other variable is unbounded");
  }

  // An equation is a side in both directions.
  void equations()
  {
    Follower f;
    f.var(0, 1);
    f.var(0, 5, 1.0);
    f.var(0, 5, 1.0);
    f.row({{1, 1.0}, {2, 1.0}}, 5.0, true);
    expect(f, "", "y1 + y2 = 5");
    Follower g = f;
    g.dl[2] = -1.0;      // (5, 0) satisfies the equation
    expect(g, "1:ub 2:lb", "y1 + y2 = 5, opposite costs");
    g.dl[2] = 0.0;
    expect(g, "", "y1 + y2 = 5, one tie");
    Follower h;          // harmful for the lower side only
    h.var(0, 1);
    h.var(0, 5, -1.0);
    h.var(0, 5, 0.0);
    h.row({{1, 1.0}, {2, 1.0}}, 5.0, true);
    expect(h, "", "lower side of an equation");
    Follower one;        // the leader decides y1 = x
    one.var(0, 1);
    one.var(0, 5, 1.0);
    one.row({{0, -1.0}, {1, 1.0}}, 0.0, true);
    expect(one, "", "an equation in one open variable");
  }

  // z <= x, z <= M w, x - z + M w <= M, w <= 1: z = x and w = 1 is feasible
  // because the last two rows add up to x <= M; no box says so.
  void needs_two_rows()
  {
    const double M = 1e4;
    Follower f;
    f.var(0, kInf);
    f.var(0, kInf, 1.0);     // z
    f.var(0, 1, 2.0);        // w
    f.row({{1, 1.0}, {0, -1.0}}, 0.0);
    f.row({{1, 1.0}, {2, -M}}, 0.0);
    f.row({{0, 1.0}, {1, -1.0}, {2, M}}, M);
    expect(f, "1:r0 2:ub", "x <= M from the sum of two rows");
    Follower g = f;
    g.rows[2].rhs = M + 1.0;   // now only x <= M + 1
    expect(g, "", "the sum of the rows is not enough");
    g = f;
    g.rows.pop_back();         // x is unbounded; w is free to go up
    expect(g, "2:ub", "no row bounds x");
  }

  // A row with a large right-hand side that the exchanged point violates by
  // less than any tolerance relative to it.
  void large_right_hand_sides()
  {
    for (const double M : {1e4, 1e5, 1e6})
      for (const double eps : {8e-4, 1e-6, 1e-9})
        {
          Follower f;
          f.var(0, 1);
          f.var(0, 1, 1.0);
          f.var(0, 1, 1.0);
          f.row({{1, 1.0}, {2, M}, {0, eps}}, M + 1.0);
          expect(f, "", "violation " + std::to_string(eps) + " at rhs " +
                          std::to_string(M));
          f.rows[0].val[2] = -eps;
          expect(f, "1:ub 2:ub", "no violation at rhs " + std::to_string(M));
        }
  }

  // Quotients that are not doubles leave no gap and claim nothing.
  void rounded_quotients()
  {
    Follower f;
    f.var(0, 1);
    f.var(0, 1, 1.0);
    f.row({{1, 3.0}, {0, 1.0}}, 1.0);      // y = (1 - x) / 3
    f.row({{1, 1.0}}, 1.0 / 3.0);          // y <= fl(1/3) < 1/3
    expect(f, "", "one third is not a double");
    f.rows[1].rhs = std::nextafter(1.0 / 3.0, 1.0);
    expect(f, "1:r0", "the double above one third");
    f.rows[1] = f.rows[0];                 // the same row, scaled by 7
    for (double& v : f.rows[1].val) v *= 7.0;
    f.rows[1].rhs *= 7.0;
    expect(f, "1:r0", "a scaled copy of the defining row");
  }

  // The limit bounds the work, whatever the shape of the rows.
  void work_is_bounded()
  {
    const int n = 2000;
    const long limit = 20000;
    auto bounded = [&](const Follower& f, const std::string& what) {
      long entries = 0;
      for (const LLRow& r : f.rows) entries += (long) r.idx.size();
      const JointFixing fixing = f.solve(limit);
      check(fixing.cut_short, what + ": the limit is reached");
      check(fixing.work <= limit + 8 * entries,
            what + ": work " + std::to_string(fixing.work));
      check(fixing.pins.size() == 1 && fixing.pins[0].col == n + 1,
            what + ": the variable that needs no proof is fixed");
    };
    // y <= x_1 + ... + x_n defines y, and y <= n + k has to be respected for
    // every k: each comparison substitutes the dense row.
    Follower values;
    values.n_leader = n;
    std::vector<std::pair<int, double>> dense;
    for (int i = 0; i < n; ++i) dense.push_back({values.var(0, 1), -1.0});
    const int y = values.var(0, kInf, 1.0);
    dense.push_back({y, 1.0});
    values.row(dense, 0.0);
    for (int k = 0; k < n; ++k) values.row({{y, 1.0}}, n + k);
    values.var(0, 1, 1.0);
    bounded(values, "rows competing for a value");

    // y_1 <= y_2 <= ... <= y_n with a short end: the variables leave one by
    // one, and each has the dense row checked again.
    Follower chain;
    chain.var(0, 1);
    dense.clear();
    for (int i = 0; i < n; ++i)
      dense.push_back({chain.var(0, i + 1 < n ? 5 : 4, 1.0), -1.0});
    chain.row(dense, 0.0);
    for (int i = 1; i < n; ++i) chain.row({{i, 1.0}, {i + 1, -1.0}}, 0.0);
    chain.var(0, 1, 1.0);
    const JointFixing fixing = chain.solve(limit);
    check(fixing.cut_short, "chain and a dense row: the limit is reached");
    check(fixing.work <= limit + 8L * 3 * n,
          "chain and a dense row: work " + std::to_string(fixing.work));
    check(fixing.pins.size() == 2 && fixing.pins[0].col == n,
          "chain and a dense row: the last link and the lone variable");

    // y_k + z_k + x <= 2 asks for x <= 0, and none of the rows -x <= 0 gives
    // it: each of these sides walks over all of them.
    Follower skipped;
    const int x = skipped.var(0, 1);
    for (int k = 0; k < n; ++k) skipped.row({{x, -1.0}}, 0.0);
    for (int k = 0; k < n; ++k)
      {
        const int yk = skipped.var(0, 1, 1.0);
        const int zk = skipped.var(0, 1, 1.0);
        skipped.row({{yk, 1.0}, {zk, 1.0}, {x, 1.0}}, 2.0);
      }
    const long half = 500000;
    const long work = skipped.solve(2 * half).work;
    check(work > half && work <= half + 32L * n,
          "rows of the wrong sign: work " + std::to_string(work));
  }

  // Past the work limit only what stands alone is fixed.
  void work_limit()
  {
    Follower f;
    f.var(0, 1);
    for (int k = 0; k < 3; ++k) f.var(0, 5, 1.0);
    f.row({{1, 1.0}, {2, -1.0}}, 0.0);
    f.row({{2, 1.0}, {3, -1.0}}, 0.0);
    check(f.pins(0) != "1:ub 2:ub 3:ub" && f.solve(0).cut_short,
          "work limit: the chain is not proven");
    check(f.pins(0) == "3:ub", "work limit: y3 needs no proof");
    check(!f.solve().cut_short, "work limit: not reached by default");
  }
}

int main()
{
  single_variable();
  chain();
  chain_down_to_a_row();
  smallest_of_several();
  blocked_by_another_variable();
  equations();
  needs_two_rows();
  large_right_hand_sides();
  rounded_quotients();
  work_limit();
  work_is_bounded();
  if (beers_test::failures)
    {
      std::fprintf(stderr, "%d check(s) FAILED\n", beers_test::failures);
      return 1;
    }
  std::printf("all checks passed\n");
  return 0;
}
