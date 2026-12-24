// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Deterministic allowances must not depend on measured preparation time;
// the heuristic ledger's arithmetic and admission (heuristic_budget.h).
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <thread>
#include <vector>

#include "beers/lp_data/FeatureControlTable.h"
#include "beers/lp_data/Highs.h"
#include "beers/core/heuristic_budget.h"

#include "TestUtil.hpp"
using beers::core::HeuristicBudget;
using beers::core::HeuristicLedger;

namespace {
  constexpr auto& expect = beers_test::throwing::check;
  bool near(double a, double b) { return std::abs(a - b) <= 1e-12; }

  // The ledger: allowances, admission, the N -> P move, the offset's lapse
  // at the end of the root, and no reset (a restart keeps the ledger: it
  // has no reset at all, so the same object carries on).
  void ledger_checks() {
    using A = HeuristicLedger::Account;
    const double inf = std::numeric_limits<double>::infinity();
    HeuristicLedger l;
    // root: P = O + q W, N = N
    l.note_work(100);
    expect(near(l.allowance(A::kP), 5 + 0.05 * 100), "root P allowance");
    expect(near(l.allowance(A::kN), 45), "N allowance");
    l.note_work(50);   // W never moves back
    expect(near(l.work(), 100), "W moved back");
    // with a point: P, capped at min(C, left)
    HeuristicLedger::Grant g = l.admit(true, 1, 2);
    expect(g.admitted && g.account == A::kP && near(g.cap, 2), "P grant");
    l.charge(g, 3);    // an uncapped engine may overdraw its cap
    expect(near(l.spent(A::kP), 3) && near(l.left(A::kP), 7), "P charge");
    // without a point: N, its cap the account left, P left handed over
    g = l.admit(false, 1, inf);
    expect(g.admitted && g.account == A::kN && near(g.cap, 45)
             && near(g.p_left, 7), "N grant");
    // a run that found a point: the part before it on N, the rest on P
    expect(near(l.charge(g, 44, 42), 42), "the part on N");
    expect(near(l.spent(A::kN), 42) && near(l.spent(A::kP), 5), "split");
    // N below the floor: a no-point call draws P
    g = l.admit(false, 4, inf);
    expect(g.admitted && g.account == A::kP && near(g.cap, 5), "N -> P");
    // P below the floor too: refused
    expect(!l.admit(false, 6, inf).admitted
             && !l.admit(true, 6, inf).admitted, "refused below F");
    // end of the root: the tree's offset is min(O, root P spend)
    l.end_root();
    expect(l.in_tree(), "tree phase");
    expect(near(l.p_spent_at_root_end(), 5)
             && near(l.allowance_at_root_end(A::kP), 10), "root snapshot");
    expect(near(l.allowance(A::kP), 5 + 5), "tree P allowance");
    l.end_root();      // once per solve: a second call changes nothing
    l.note_work(200);
    expect(near(l.allowance(A::kP), 5 + 10) && near(l.left(A::kP), 10),
           "tree P grows with W");
    // a root that spent less than O: the unused offset lapses
    HeuristicLedger m;
    m.note_work(20);
    m.charge(m.admit(true, 0.1, inf), 2);
    m.end_root();
    expect(near(m.allowance(A::kP), 2 + 1) && near(m.left(A::kP), 1),
           "offset lapse");
    // a root that spent more than O pays the excess back out of q W
    HeuristicLedger o;
    o.note_work(20);
    o.charge(o.admit(true, 1, inf), 7);
    o.end_root();
    expect(near(o.allowance(A::kP), 5 + 1) && near(o.left(A::kP), 0),
           "root overdraw paid back");
    o.note_work(100);
    expect(near(o.left(A::kP), 5 + 5 - 7), "tree share after overdraw");
    // N in the tree: what the root spent of it, at least O (0 here, so 5),
    // plus q W
    expect(near(o.allowance(A::kN), 5 + 0.05 * 100) && near(o.left(A::kN), 10),
           "N lapses in the tree, down to O");
    // the root's N spend counts at most N in the tree (a run is charged
    // past its cap when it overshoots it): a root spend of 135 leaves the
    // tree as a spend of 45 does
    HeuristicLedger r, s;
    for (HeuristicLedger* x : {&r, &s}) x->note_work(0);
    r.charge(r.admit(false, 0.0, inf), 135);
    s.charge(s.admit(false, 0.0, inf), 45);
    r.end_root(); s.end_root();
    r.note_work(100); s.note_work(100);
    expect(near(r.left(A::kN), s.left(A::kN)) && near(r.left(A::kN), 5),
           "root N debt not carried into the tree");
    expect(near(r.spent(A::kN), 135), "the spend itself is reported");
    // tree N between O and N: a root spend of 20 gives 20 + q W
    HeuristicLedger t;
    t.charge(t.admit(false, 0.0, inf), 20);
    t.end_root();
    t.note_work(100);
    expect(near(t.allowance(A::kN), 20 + 5) && near(t.left(A::kN), 5),
           "tree N is the root spend between O and N plus q W");
    // a grant's cap is fixed at its admission: the account changing while
    // the call runs does not move it, and the call's whole effort is
    // charged at its end, also above the cap (an uncapped engine)
    HeuristicLedger u;
    const auto gu = u.admit(true, 1.0, inf);
    expect(near(gu.cap, 5), "cap at admission");
    u.charge(u.admit(true, 0.1, 2.0), 2.0);   // another call meanwhile
    expect(near(gu.cap, 5) && near(u.left(A::kP), 3), "cap fixed at start");
    u.charge(gu, 7.0);
    expect(near(u.spent(A::kP), 9) && near(u.left(A::kP), 0),
           "the whole effort charged, overdraw included");
    std::cout << "heuristic ledger: allowances, admission, N -> P, lapse\n";
  }

  // The PADM lanes' ledger: admitted together at launch (each with the
  // account left then), charged at the join.  The lanes can overdraw their
  // own ledger, never the serial chain's; both obey the same rule.
  void lane_ledger_checks() {
    using A = HeuristicLedger::Account;
    const double inf = std::numeric_limits<double>::infinity();
    HeuristicBudget b;
    for (HeuristicLedger* x : {&b.ledger, &b.lane_ledger}) x->note_work(20);
    // with a point in hand: each lane gets all of P, as the chain does
    const auto l1 = b.lane_ledger.admit(true, 1.0, inf);
    const auto l2 = b.lane_ledger.admit(true, 1.0, inf);
    expect(near(l1.cap, 6) && near(l2.cap, 6), "lanes admitted at launch");
    b.ledger.charge(b.ledger.admit(true, 1.0, inf), 2);
    b.lane_ledger.charge(l1, 2);
    b.lane_ledger.charge(l2, 5);
    expect(near(b.ledger.spent(A::kP), 2) && near(b.ledger.left(A::kP), 4),
           "the lanes' charges leave the chain's account alone");
    expect(b.ledger.admit(true, 1.0, 1.0).admitted,
           "a call after the join is admitted");
    expect(near(b.lane_ledger.spent(A::kP), 7)
             && near(b.lane_ledger.left(A::kP), 0)
             && !b.lane_ledger.admit(true, 1.0, inf).admitted,
           "the lanes overdraw their own ledger");
    // the tree: each ledger continues from its own root spend
    for (HeuristicLedger* x : {&b.ledger, &b.lane_ledger}) {
      x->end_root();
      x->note_work(100);
    }
    expect(near(b.ledger.allowance(A::kP), 2 + 5)
             && near(b.ledger.left(A::kP), 5), "the chain's tree account");
    expect(near(b.lane_ledger.allowance(A::kP), 5 + 5)
             && near(b.lane_ledger.left(A::kP), 3), "the lanes' tree account");
    // without a point: the lanes draw N, split at their first point
    HeuristicBudget c;
    const auto n1 = c.lane_ledger.admit(false, 1.0, inf);
    const auto n2 = c.lane_ledger.admit(false, 1.0, inf);
    expect(near(n1.cap, 45) && near(n2.cap, 45), "no-point lanes on N");
    expect(near(c.lane_ledger.charge(n1, 40), 40)
             && near(c.lane_ledger.charge(n2, 40, 38), 38), "part on N");
    expect(near(c.lane_ledger.spent(A::kN), 78)
             && near(c.lane_ledger.spent(A::kP), 2)
             && near(c.lane_ledger.left(A::kN), 0), "lanes charged at the join");
    expect(near(c.ledger.left(A::kN), 45) && near(c.ledger.left(A::kP), 5),
           "the chain keeps N and P");
    std::cout << "heuristic ledger: the lanes draw a ledger of their own\n";
  }

  // The ledger is drawn from several threads at -j >= 2 (the
  // stock heuristics of the tree workers beside the bilevel engines on the
  // solving thread): concurrent admissions and charges lose no charge.
  void ledger_thread_checks() {
    using A = HeuristicLedger::Account;
    HeuristicLedger l;
    l.note_work(1e6);
    std::vector<std::thread> ts;
    for (int t = 0; t < 4; ++t)
      ts.emplace_back([&l, t]() {
        for (int k = 0; k < 20000; ++k) {
          const auto g = l.admit(t % 2 == 0, 0.0, 1.0);
          l.charge(g, 0.001);
          l.note_work(1e6 + k);
        }
      });
    for (std::thread& t : ts) t.join();
    expect(std::abs(l.spent(A::kP) + l.spent(A::kN) - 80.0) <= 1e-6,
           "concurrent charges lost");
    HeuristicLedger c = l;   // a copy takes the source's lock
    expect(near(c.spent(A::kP), l.spent(A::kP)), "copy");
    std::cout << "heuristic ledger: concurrent admissions and charges\n";
  }
}

int main() {
  // The HiGHS simplex is this test's reference (its solver objects'
  // own answers, clocks and clean-ups): every option set of the process
  // selects it, the routes above it are those of beers-lp as configured.
  beers::set_simplex_solver_process_default("highs");
  try {
    HeuristicBudget a, b;
    a.bnb_time_limit = b.bnb_time_limit = 30;
    a.set_budget_after_preparation(1);
    b.set_budget_after_preparation(20);
    HighsCallbackOutput d;
    d.running_time = .25;
    d.synthetic_ticks = 0;
    if (a.heur_budget(15, 0, &d) != b.heur_budget(15, 0, &d))
      throw std::runtime_error("preparation wall time changed work allowance");
    if (a.heur_budget(15, 0, &d) != 15)
      throw std::runtime_error("nominal allowance changed");
    if (std::abs(a.wall_left(&d) - .75) > 1e-12 ||
        std::abs(b.wall_left(&d) - 19.75) > 1e-12)
      throw std::runtime_error("hard wall allowance did not shrink");
    std::cout << "nominal work allowance and hard deadline are independent\n";
    ledger_checks();
    lane_ledger_checks();
    ledger_thread_checks();

    // INVERT work is counted apart from the update ticks (PADM adds it to
    // its work measure; docs/determinism.md, node-PADM work budget).
    Highs h;
    h.setOptionValue("output_flag", false);
    h.setOptionValue("presolve", "off");
    HighsLp lp;
    lp.num_col_ = 2;
    lp.num_row_ = 2;
    lp.col_cost_ = {-1, -1};
    lp.col_lower_ = {0, 0};
    lp.col_upper_ = {kHighsInf, kHighsInf};
    lp.row_lower_ = {-kHighsInf, -kHighsInf};
    lp.row_upper_ = {4, 6};
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.start_ = {0, 2, 4};
    lp.a_matrix_.index_ = {0, 1, 0, 1};
    lp.a_matrix_.value_ = {1, 3, 2, 1};
    if (h.passModel(lp) != HighsStatus::kOk || h.run() != HighsStatus::kOk ||
        h.getModelStatus() != HighsModelStatus::kOptimal)
      throw std::runtime_error("invert-work LP did not solve");
    const double build = h.cumulativeBuildSyntheticTick();
    if (!(build > 0))
      throw std::runtime_error("factorization work not counted");
    h.changeColBounds(0, 0, 1);
    if (h.run() != HighsStatus::kOk ||
        h.cumulativeBuildSyntheticTick() < build)
      throw std::runtime_error("factorization work not cumulative");
    std::cout << "factorization work counted: " << build << " build ticks\n";
  } catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
