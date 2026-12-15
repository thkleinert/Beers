// The work account of an LP (BeersObjectLp::setWorkAccount), the booking the
// solve's own work clock W is built on (beers/mip/SolveWork.h): an attached
// LP books exactly the growth of its effort() at the end of every solve, the
// account is monotone, a model load books what came before it, a copy
// starts without an account, and a detached LP books nothing.
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

#include "beers/util/feature_controls.h"
#include "Highs.h"
#include "beers/data/aux_lp.h"
#include "beers/lp_iface/BeersObjectLp.h"
#include "TestUtil.hpp"

namespace util = beers::util;

using beers_test::throwing::check;

// rows x_i + 2 y_i <= 1 + i % 3, costs -(1 + i % 7) and -(2 + i % 5),
// 0 <= x, y <= 1, plus one coupling row sum x <= rows / 4 so that the
// simplex has work to do.
static HighsLp model(int rows) {
  HighsLp lp;
  lp.num_col_ = 2 * rows;
  lp.num_row_ = rows + 1;
  lp.col_cost_.resize(2 * rows);
  for (int i = 0; i < rows; ++i) {
    lp.col_cost_[2 * i] = -(1.0 + i % 7);
    lp.col_cost_[2 * i + 1] = -(2.0 + i % 5);
  }
  lp.col_lower_.assign(2 * rows, 0);
  lp.col_upper_.assign(2 * rows, 1);
  lp.row_lower_.assign(rows + 1, -kHighsInf);
  lp.row_upper_.resize(rows + 1);
  for (int i = 0; i < rows; ++i) lp.row_upper_[i] = 1.0 + i % 3;
  lp.row_upper_[rows] = rows / 4;
  auto& a = lp.a_matrix_;
  a.format_ = MatrixFormat::kColwise;
  a.num_col_ = 2 * rows;
  a.num_row_ = rows + 1;
  a.start_.assign(1, 0);
  for (int i = 0; i < rows; ++i)
    for (int k = 0; k < 2; ++k) {
      a.index_.push_back(i);
      a.value_.push_back(k == 0 ? 1.0 : 2.0);
      if (k == 0) {
        a.index_.push_back(rows);
        a.value_.push_back(1.0);
      }
      a.start_.push_back(a.index_.size());
    }
  return lp;
}

static std::unique_ptr<BeersObjectLp> make(int rows) {
  std::unique_ptr<BeersObjectLp> lp =
      util::make_aux_lp(util::aux_lp_settings(1, /*presolve_off=*/true));
  check(lp != nullptr, "make_aux_lp failed");
  lp->setWorkClock(BeersLpWorkClock::kTicks);
  check(util::aux_lp_load(*lp, model(rows)) != LpReturn::kError,
        "load failed");
  return lp;
}

int main() {
  beers::core::set_simplex_solver_process_default("highs");
  try {
    const int rows = 3000;
    LpSolveRequest cold;
    cold.start = LpStart::kCold;
    auto lp = make(rows);
    check(lp->workAccount() == nullptr, "a new LP has an account");
    double account = 0.0;
    lp->setWorkAccount(&account);
    check(account == 0.0, "attaching booked the work before the attach");
    const double e0 = lp->effort();
    LpSolveResult r;
    check(lp->solve(cold, r) != LpReturn::kError, "first solve failed");
    check(r.status == LpStatus::kOptimal, "first solve not optimal");
    check(account > 0.0, "the solve booked no work");
    check(std::fabs(account - (lp->effort() - e0)) <= 1e-9 * (1 + account),
          "the account is not the effort the solve added");
    check(std::fabs(account - r.work) <= 1e-9 * (1 + account),
          "the account is not the solve's own work");

    // A second, warm solve after a cost change: monotone, still exact.
    const double a1 = account;
    lp->highs().changeColCost(0, -50.0);
    LpSolveRequest warm;
    check(lp->solve(warm, r) != LpReturn::kError, "second solve failed");
    check(account >= a1, "the account decreased");
    check(std::fabs(account - (lp->effort() - e0)) <= 1e-9 * (1 + account),
          "the account lost work across two solves");

    // A copy starts without an account: its solves book nothing here.
    auto copy = make(10);
    copy->copyFrom(*lp);
    check(copy->workAccount() == nullptr, "a copy inherited the account");
    const double a2 = account;
    check(copy->solve(cold, r) != LpReturn::kError, "copy solve failed");
    check(account == a2, "a copy's solve booked into the source's account");

    // A reload books first and never books a decrease.
    check(util::aux_lp_load(*lp, model(rows / 2)) != LpReturn::kError,
          "reload failed");
    check(account == a2, "the reload booked work it did not do");
    check(lp->solve(cold, r) != LpReturn::kError, "solve after reload failed");
    check(account > a2, "the solve after the reload booked nothing");

    // Detached: nothing more is booked.
    lp->setWorkAccount(nullptr);
    const double a3 = account;
    check(lp->solve(cold, r) != LpReturn::kError, "detached solve failed");
    check(account == a3, "a detached LP booked work");
    std::cout << "work account: " << a3 << " work units over three solves\n";
  } catch (const std::exception& e) {
    std::cerr << "FAIL: " << e.what() << "\n";
    return 1;
  }
  std::cout << "PASS\n";
  return 0;
}
