// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Unit tests of the block bases (core/block_basis.h): which follower
///         blocks get one optimal dual vector for every leader point, what it
///         says about rows and bounds, and what stops the rule.  Follower
///         rows and objectives are written down here, in MAXIMIZE
///         convention; variable 0 is the leader x unless a case says
///         otherwise.
// -----------------------------------------------------------------------------

#include <string>
#include <utility>
#include <vector>

#include <beers/core/block_basis.h>
#include <beers/data/model_ops.h>

#include "TestUtil.hpp"

namespace
{
  using beers::core::BlockBasis;
  using beers::core::LLRow;
  using beers_test::check;

  const double kInf = beers::util::hgs_infinity();

  struct Follower
  {
    int n_leader = 1;
    std::vector<double> lb, ub, dl;
    std::vector<char>   constant;
    std::vector<LLRow>  rows;

    int var(double l, double u, double d = 0.0)
    {
      lb.push_back(l);
      ub.push_back(u);
      dl.push_back(d);
      constant.push_back((int) lb.size() > n_leader && l == u);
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
    BlockBasis solve(long work_limit = 10000000) const
    {
      const beers::util::FeatureControlFields controls;
      return beers::core::block_bases({rows, lb, ub, dl, constant, n_leader,
                                       1e-7, work_limit, 1,
                                       std::chrono::steady_clock::time_point::max(),
                                       controls});
    }
    // "2 | r0+ r1. | 1. 2u": the number of certified blocks, their rows
    // (+ positive multiplier, . zero, = an equation) and their variables
    // (u/l at a bound with a positive multiplier, . both multipliers zero).
    std::string answer() const
    {
      using Side = BlockBasis::Side;
      const BlockBasis b = solve();
      std::string s = std::to_string(b.blocks.size()) + " |";
      for (std::size_t r = 0; r < rows.size(); ++r)
        if (b.row_status[r])
          s += " r" + std::to_string(r) +
               (b.row[r] == Side::kUpper  ? "+"
                : b.row[r] == Side::kZero ? "." : "=");
      s += " |";
      for (std::size_t j = n_leader; j < lb.size(); ++j)
        if (b.col[j] != Side::kNone)
          s += " " + std::to_string(j) +
               (b.col[j] == Side::kUpper   ? "u"
                : b.col[j] == Side::kLower ? "l" : ".");
      return s;
    }
  };

  void expect(const Follower& f, const std::string& want, const std::string& what)
  {
    const std::string got = f.answer();
    check(got == want, what + ": got [" + got + "], want [" + want + "]");
  }

  // y <= x: the row holds y down at every x.
  void single_row()
  {
    Follower f;
    f.var(0, 3);
    f.var(0, 5, 1.0);
    f.row({{1, 1.0}, {0, -1.0}}, 0.0);
    expect(f, "1 | r0+ | 1.", "one row");
    f.ub[1] = 2.0;   // y = min(x, 2)
    expect(f, "0 | |", "the bound takes over inside the box");
    f.ub[0] = 2.0;
    expect(f, "1 | r0+ | 1.", "the bound takes over at the end of the box");
    f.ub[0] = kInf;
    f.ub[1] = kInf;
    expect(f, "1 | r0+ | 1.", "no upper bounds");
    f.ub[1] = 2.0;
    expect(f, "0 | |", "a missing leader bound proves nothing");
  }

  // Where the follower has no feasible y there is nothing to show.
  void infeasible_leader_points()
  {
    Follower f;
    f.var(0, 3);
    f.var(0, 5, 1.0);
    f.row({{1, 1.0}, {0, 1.0}}, 2.5);   // y <= 2.5 - x
    expect(f, "1 | r0+ | 1.", "infeasible for x > 2.5");
    f.rows[0].val[1] = -1.0;             // y <= x - 2.5
    f.rows[0].rhs = -2.5;
    expect(f, "0 | |", "infeasible where the basis is looked for");
    f.ub[0] = 2.0;
    expect(f, "0 | |", "infeasible everywhere");
    // y >= -x - 1 and y1 + y2 <= x: y1 below its bound is no proof of
    // infeasibility while y2 can make room.
    Follower g;
    g.var(0, 3);
    g.var(0, kInf, 1.0);
    g.var(0, kInf, 2.0);
    g.row({{1, 1.0}, {2, 1.0}, {0, 1.0}}, 3.0);
    g.row({{2, 1.0}}, 1.0);   // y2 = min(1, 3 - x)
    expect(g, "0 | |", "another variable takes over");
  }

  // A row with a zero multiplier stays an inequality, tight or not.
  void ties()
  {
    Follower f;
    f.var(0, 3);
    f.var(0, 9, 1.0);
    f.var(0, 9, 1.0);
    f.row({{1, 1.0}, {2, 1.0}, {0, -1.0}}, 1.0);
    f.row({{1, 1.0}, {2, -1.0}}, 1.0);
    expect(f, "1 | r0+ r1. | 1. 2.", "the split is free");
    Follower g;
    g.var(0, 3);
    g.var(0, 9, 1.0);
    g.var(0, 9, 0.0);
    g.row({{1, 1.0}, {2, 1.0}, {0, -1.0}}, 1.0);
    expect(g, "1 | r0+ | 1. 2l", "a zero-cost variable with a price");
    // zero costs alone: no statement, the block is left as it is
    g.dl[1] = 0.0;
    expect(g, "0 | |", "a block without costs");
    // y1 has a cost, but an equation gives its value; y2 is free
    Follower h;
    h.var(0, 3);
    h.var(0, 9, 1.0);
    h.var(0, 9, 0.0);
    h.row({{1, 1.0}, {0, -1.0}}, 0.0, true);
    h.row({{1, 1.0}, {2, 1.0}}, 12.0);
    expect(h, "0 | |", "every feasible point is optimal");
    check(h.solve().n_blocks == 0, "and the block is not looked at");
    // y1 + y2 = x + 1 with equal costs: the value is given, the split is free
    Follower k;
    k.var(0, 3);
    k.var(0, 9, 1.0);
    k.var(0, 9, 1.0);
    k.row({{1, 1.0}, {2, 1.0}, {0, -1.0}}, 1.0, true);
    expect(k, "0 | |", "an equation that gives the value alone");
    check(k.solve().n_no_restriction == 1, "found by its multipliers");
  }

  // max a y1 + b y2 s.t. y1 + 3 y2 <= x + 5: y2 sits at 0 only if its cost is
  // below 3 a by more than the model's tolerance.
  Follower priced(double a, double b)
  {
    Follower f;
    f.var(0, 1);
    f.var(0, kInf, a);
    f.var(0, 2, b);
    f.row({{1, 1.0}, {2, 3.0}, {0, -1.0}}, 5.0);
    return f;
  }

  void near_ties()
  {
    expect(priced(1.0, 3.0), "1 | r0+ | 1. 2.", "a tie of the stored costs");
    // 3 * 1.1 and 3.3 differ as doubles
    expect(priced(1.1, 3.3), "0 | |", "a tie of the decimal costs");
    check(priced(1.1, 3.3).solve().n_unproven == 1, "refused by its size");
    expect(priced(1.1, 3.3 - 5e-8), "0 | |", "a tie within the tolerance");
    expect(priced(1.1, 3.3 - 1e-6), "0 | |", "and at the tolerance");
    expect(priced(1.1, 3.3 - 1e-5), "1 | r0+ | 1. 2l", "a small price");
    // off by 8e-6 as doubles, above the tolerance but not above the rounding
    expect(priced(12345678901.1, 37037036703.3), "0 | |",
           "a tie of large decimal costs");
    expect(priced(1e-7 * 1.5, 0.0), "0 | |", "a row priced within tolerance");
    // The multiplier 1 of the last row is 1e8 - (1e8 - 1): every row of the
    // chain passes on what its stationarity row may be off by.
    Follower g;
    g.var(0, 1);
    g.var(-kInf, kInf, 0.0);
    g.var(-kInf, kInf, 0.0);
    g.var(-kInf, kInf, 1e-4);
    g.row({{1, 1.0}, {2, -100.0}}, 0.0);
    g.row({{2, 1.0}, {3, -100.0}}, 0.0);
    g.row({{3, 1.0}, {0, -1.0}}, 0.0);
    expect(g, "0 | |", "a multiplier below the residuals it collects");
  }

  void equations_and_bounds()
  {
    Follower f;
    f.var(0, 3);
    f.var(0, 9, 1.0);
    f.var(0, 2, 1.0);
    f.row({{1, 1.0}, {2, -1.0}, {0, -1.0}}, 0.0, true);
    expect(f, "1 | r0= | 1. 2u", "an equation and a bound");
    // the equation twice: one of them is basic
    f.row({{1, 1.0}, {2, -1.0}, {0, -1.0}}, 0.0, true);
    expect(f, "1 | r0= r1= | 1. 2u", "a redundant equation");
    // a contradiction for x != 1
    f.rows[1].idx = {1, 2};
    f.rows[1].val = {1.0, -1.0};
    f.rows[1].rhs = 1.0;
    expect(f, "0 | |", "feasible at one leader point only");
  }

  // Blocks are independent; a constant follower variable connects none.
  void blocks()
  {
    Follower f;
    f.var(0, 3);
    f.var(0, 9, 1.0);
    f.var(1, 1, 1.0);   // constant
    f.var(0, 2, 1.0);
    f.row({{1, 1.0}, {2, 1.0}, {0, -1.0}}, 1.0);
    f.row({{3, 1.0}, {2, 1.0}, {0, -1.0}}, 1.0);   // y3 = min(x, 2)
    expect(f, "1 | r0+ | 1.", "one of two blocks");
    check(f.solve().n_blocks == 2, "two blocks");
    check(f.solve().n_not_affine == 1, "one of them is not affine");
  }

  void work_limit()
  {
    Follower f;
    f.var(0, 3);
    f.var(0, 5, 1.0);
    f.row({{1, 1.0}, {0, -1.0}}, 0.0);
    const BlockBasis b = f.solve(10);
    check(b.blocks.empty() && b.n_out_of_work == 1, "no work, no answer");
  }
} // namespace

int
main()
{
  single_row();
  infeasible_leader_points();
  ties();
  near_ties();
  equations_and_bounds();
  blocks();
  work_limit();
  if (beers_test::failures)
    {
      std::fprintf(stderr, "%d check(s) FAILED\n", beers_test::failures);
      return 1;
    }
  std::printf("all checks passed\n");
  return 0;
}
