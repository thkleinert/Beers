/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/// @file TestRootRace.cpp
/// @brief The root LP race on an LP object of its own, as the
///        strong-duality block's first root LP uses it
///        (HighsLpRelaxation::raceLp, sdBlockLpRaceAnswer), with a grace of
///        zero so that the lanes start whatever the machine's speed.
///
///  lane     the dual waits for the race to be decided and then reports an
///           interrupted solve with some work done (as a dual stopped by the
///           flag does): the lane's basis is installed on the caller's LP
///           object and re-solved warm, the result is optimal with the
///           reference objective, the basis is valid, and the credited work
///           and iterations are not below the dual's.
///  EF       an extended-formulation-shaped LP (presolve on, as the block
///           solves it) raced with a dual stopped by the lane's win: the
///           lane's basis is installed on the EF's own object, the re-solve
///           is optimal at the cold objective, the row aggregated from its
///           duals (the block's aggregation and cap) is valid and gives the
///           same bound as the row from a cold solve, and the dual's work
///           and iterations are credited.
///  EF late  the same LP with a dual that reaches its optimum after the
///           lane's win: its answer and duals stand, no basis installed.
///  late     the dual waits for the race to be decided and then solves to
///           its optimum without the flag: a lane won, but the dual's answer
///           stands and no basis is installed.
///  dual     the lanes start but cannot win (an infeasible LP without
///           presolve): the dual's verdict wins and only its work is booked.
///  nobody   the same with an inconclusive dual: nobody wins, the dual's
///           work is booked, the lanes' is not.
///  booking  only the work of the participant whose answer is used is
///           booked (bookRaceWork after the answer is chosen): the lane's in
///           the lane case, the dual's in the late case (its answer stands
///           although a lane was declared winner); with no race (the dual
///           ends inside the grace, here an hour) the dual books as without
///           a race.
///
/// @author  Thomas Kleinert

#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <thread>
#include <vector>

#include "beers/lp_data/Highs.h"
#include "beers/bnb/SdRootAggregate.h"
#include "beers/bnb/HighsLpRelaxation.h"
#include "TestUtil.hpp"

using namespace beers::mip;

namespace {

using beers_test::verdict_line::check;

// A feasible, bounded LP with enough rows that the dual simplex takes a few
// dozen pivots: min c'x, A x <= b, 0 <= x <= 10, c < 0.
HighsLp makeLp() {
  std::mt19937 rng(7);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  const HighsInt n = 80, m = 60;
  HighsLp lp;
  lp.num_col_ = n;
  lp.num_row_ = m;
  lp.col_cost_.resize(n);
  lp.col_lower_.assign(n, 0.0);
  lp.col_upper_.assign(n, 10.0);
  for (HighsInt j = 0; j < n; ++j) lp.col_cost_[j] = -1.0 - u(rng);
  lp.row_lower_.assign(m, -kHighsInf);
  lp.row_upper_.resize(m);
  for (HighsInt i = 0; i < m; ++i) lp.row_upper_[i] = 20.0 + 10.0 * u(rng);
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = n;
  lp.a_matrix_.num_row_ = m;
  lp.a_matrix_.start_.assign(1, 0);
  lp.a_matrix_.index_.clear();
  lp.a_matrix_.value_.clear();
  for (HighsInt j = 0; j < n; ++j) {
    for (HighsInt i = 0; i < m; ++i)
      if (u(rng) < 0.3) {
        lp.a_matrix_.index_.push_back(i);
        lp.a_matrix_.value_.push_back(0.1 + u(rng));
      }
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
  }
  return lp;
}

double referenceObjective(const HighsLp& lp) {
  Highs h;
  h.setOptionValue("output_flag", false);
  h.passModel(lp);
  h.run();
  return h.getInfo().objective_function_value;
}

// Waits until the race is decided (the stop flag is raised when a lane
// wins), at most 60 s.
bool waitForDecision(const std::atomic<bool>* stop) {
  const auto end = std::chrono::steady_clock::now() + std::chrono::seconds(60);
  while (stop && !stop->load()) {
    if (std::chrono::steady_clock::now() > end) return false;
    std::this_thread::sleep_for(std::chrono::milliseconds(2));
  }
  return stop != nullptr;
}

void runCase(bool late) {
  const std::string tag = late ? "late" : "lane";
  HighsOptions options;
  options.output_flag = std::getenv("BEERS_VERBOSE") != nullptr;
  options.log_to_console = options.output_flag;
  options.threads = 2;
  HighsTimer timer;
  timer.start();
  const HighsLp lp = makeLp();
  const double ref = referenceObjective(lp);

  BeersObjectLp first;
  first.setUpRouted(options);
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.threads = LpThreads::kSerial;
  check(first.configure(settings) != LpReturn::kError &&
            first.loadLp(lp) == LpReturn::kOk,
        tag + ": the caller's LP is loaded");
  LpSolveRequest request;
  request.hints = kLpHintColdStart;
  double account = 0.0;
  first.setWorkAccount(&account);
  double dual_race_work = 0.0;

  bool decided = false;
  const HighsLpRelaxation::RaceOutcome race = HighsLpRelaxation::raceLp(
      options, timer, kLpHintBilevelRoot | kLpHintMipTree,
      first.highs().getLp(), settings, kHighsInf,
      [&](const std::atomic<bool>* stop) {
        const double work0 = first.accountWork();
        if (!late) {
          // Some work of the dual inside the race window
          LpSolveRequest few = request;
          few.iteration_limit = 3;
          LpSolveResult partial;
          first.solve(few, partial);
        }
        decided = waitForDecision(stop);
        LpSolveResult result;
        if (!late) {
          dual_race_work = first.accountWork() - work0;
          // A dual stopped by the lane's win, with some work behind it.
          result.status = LpStatus::kInterrupted;
          result.simplex_iterations = 7;
          result.work = 12345.0;
          return result;
        }
        if (first.solve(request, result) == LpReturn::kError)
          result.call_status = LpReturn::kError;
        dual_race_work = first.accountWork() - work0;
        return result;
      },
      "test", "dual simplex", /*grace=*/0.0, &first);
  check(decided, tag + ": the lanes started and the race was decided");
  check(race.raced && race.lanes_started, tag + ": the race armed and ran");
  check(race.winner > 0, tag + ": a lane won (winner " +
                             std::to_string(race.winner) + ", " +
                             race.lane_name + ")");
  // Nothing is booked until the answer is chosen.
  check(dual_race_work > 0.0, tag + ": the dual worked inside the race");
  check(account == 0.0, tag + ": the dual's race work is not booked yet (" +
                            std::to_string(account) + ")");
  check(race.lane_work > 0.0 && race.dual_work == dual_race_work,
        tag + ": the race returns the lane's and the dual's work");
  check(first.workAccount() == &account,
        tag + ": the caller's account is restored");

  bool errored = false;
  HighsLogOptions log_options;
  bool installed = false;
  const LpSolveResult answer = sdBlockLpRaceAnswer(
      first, race, "test", kHighsInf, log_options, /*verbose=*/false,
      /*clean_resolve_only=*/false, errored, installed);
  check(installed == !late,
        tag + (late ? ": no lane basis installed" : ": the lane basis is installed"));
  // Only the work of the participant whose answer is used is booked: the
  // lane's when its basis was installed, else (late) the dual's.
  const double before_booking = account;
  double root_race = 0.0;
  HighsLpRelaxation::bookRaceWork(options, race, installed, &root_race,
                                  "test");
  if (late) {
    check(account == before_booking + dual_race_work && root_race == 0.0,
          tag + ": the dual's answer is used, its work is booked, the "
                "lane's is not");
  } else {
    check(account == before_booking && root_race == race.lane_work,
          tag + ": the lane's answer is used, its work is booked, the "
                "dual's is not");
  }
  check(!errored && answer.status == LpStatus::kOptimal,
        tag + ": the first LP is optimal after the race");
  check(std::fabs(answer.objective - ref) <= 1e-7 * std::max(1.0, std::fabs(ref)),
        tag + ": the reference objective (" + std::to_string(answer.objective) +
            " vs " + std::to_string(ref) + ")");
  check(first.highs().basisValid(), tag + ": the caller's basis is valid");
  check(answer.work >= race.dual_result.work,
        tag + ": the credited work is not below the dual's work (" +
            std::to_string(answer.work) + " >= " +
            std::to_string(race.dual_result.work) + ")");
  if (late) {
    check(race.dual_result.status == LpStatus::kOptimal &&
              answer.simplex_iterations == race.dual_result.simplex_iterations,
          tag + ": the dual's answer stands (no lane basis installed)");
  } else {
    check(answer.work >= 12345.0,
          tag + ": the dual's work is credited after a lane win");
    check(answer.simplex_iterations >= 7,
          tag + ": the dual's iterations are credited after a lane win");
  }
}


// An extended-formulation-shaped LP as the strong-duality block builds it:
// base columns w (a box) and one base row, then the free zero-cost z
// columns, then the block: lin_sd  base'w + z_1 + z_2 >= 3  and two facets
// per link  z_p + G'w <= up.
struct EfData {
  HighsInt n = 4, nl = 2, nrow_base = 1;
  std::vector<double> lower = {0.0, -1.0, 0.0, 0.0};
  std::vector<double> upper = {4.0, 2.0, 3.0, 5.0};
  std::vector<std::vector<HighsInt>> idx = {
      {0, 1, 3, 4, 5}, {4, 1, 2}, {4, 1, 2}, {5, 0, 3}, {5, 0, 3}};
  std::vector<std::vector<double>> val = {{2.0, -1.0, 1.0, 1.0, 1.0},
                                          {1.0, -1.5, 2.0},
                                          {1.0, 1.0, -1.0},
                                          {1.0, 1.0, -0.5},
                                          {1.0, -1.0, 1.0}};
  std::vector<double> lo = {3.0, -kHighsInf, -kHighsInf, -kHighsInf,
                            -kHighsInf};
  std::vector<double> up = {kHighsInf, 4.0, 2.0, -1.0, 1.0};
  std::vector<double> cost = {1.0, -1.0, -1.0, 1.0};
};

HighsLp makeEf(const EfData& e) {
  HighsLp lp;
  const HighsInt nc = e.n + e.nl;
  lp.num_col_ = nc;
  lp.col_cost_.assign(nc, 0.0);
  lp.col_lower_.assign(nc, -kHighsInf);
  lp.col_upper_.assign(nc, kHighsInf);
  for (HighsInt j = 0; j < e.n; ++j) {
    lp.col_cost_[j] = e.cost[j];
    lp.col_lower_[j] = e.lower[j];
    lp.col_upper_[j] = e.upper[j];
  }
  // rows: the base row  w0 + w1 + w2 + w3 <= 8, then the block
  std::vector<std::vector<HighsInt>> ri = {{0, 1, 2, 3}};
  std::vector<std::vector<double>> rv = {{1.0, 1.0, 1.0, 1.0}};
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {8.0};
  for (size_t r = 0; r < e.idx.size(); ++r) {
    ri.push_back(e.idx[r]);
    rv.push_back(e.val[r]);
    lp.row_lower_.push_back(e.lo[r]);
    lp.row_upper_.push_back(e.up[r]);
  }
  lp.num_row_ = (HighsInt)ri.size();
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.num_col_ = nc;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_.assign(1, 0);
  lp.a_matrix_.index_.clear();
  lp.a_matrix_.value_.clear();
  for (size_t r = 0; r < ri.size(); ++r) {
    lp.a_matrix_.index_.insert(lp.a_matrix_.index_.end(), ri[r].begin(),
                               ri[r].end());
    lp.a_matrix_.value_.insert(lp.a_matrix_.value_.end(), rv[r].begin(),
                               rv[r].end());
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
  }
  lp.a_matrix_.ensureColwise();
  return lp;
}

// min cost'w over the box, the base row and one aggregated row.
double boundWithRow(const EfData& e, const std::vector<HighsInt>& inds,
                    const std::vector<double>& vals, double rhs, bool& ok) {
  Highs h;
  h.setOptionValue("output_flag", false);
  for (HighsInt j = 0; j < e.n; ++j)
    h.addCol(e.cost[j], e.lower[j], e.upper[j], 0, nullptr, nullptr);
  const std::vector<HighsInt> bi = {0, 1, 2, 3};
  const std::vector<double> bv = {1.0, 1.0, 1.0, 1.0};
  h.addRow(-kHighsInf, 8.0, 4, bi.data(), bv.data());
  h.addRow(rhs, kHighsInf, (HighsInt)inds.size(), inds.data(), vals.data());
  h.run();
  ok = h.getModelStatus() == HighsModelStatus::kOptimal;
  return h.getInfo().objective_function_value;
}

bool rowFrom(const EfData& e, const std::vector<double>& duals,
             std::vector<HighsInt>& inds, std::vector<double>& vals,
             double& rhs) {
  HighsLogOptions log_options;
  // The block's cap: the MIP feasibility tolerance (its default here).
  return sdAggregateExtendedFormulationRow(
      log_options, e.idx, e.val, e.lo, e.up, e.n, e.nl, e.nrow_base, duals,
      e.lower, e.upper, HighsOptions().mip_feasibility_tolerance, inds, vals,
      rhs);
}

// The extended formulation raced as the block races it, with a grace of 0.
// With a dual stopped by the lane's win, the lane's basis is installed on
// the EF's own object and re-solved warm (a clean re-solve, as the block
// requires); the row aggregated from those duals is valid and bounds as the
// row from a cold solve does (the same LP optimum), and the credited work
// and iterations are not below the dual's.  With a dual that reaches its
// optimum after the lane's win (late), its answer and duals stand and no
// basis is installed.
void runEfCase(bool late) {
  const std::string tag = late ? "EF late" : "EF";
  HighsOptions options;
  options.output_flag = std::getenv("BEERS_VERBOSE") != nullptr;
  options.log_to_console = options.output_flag;
  options.threads = 2;
  HighsTimer timer;
  timer.start();
  const EfData e;
  const HighsLp lp = makeEf(e);
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.presolve = LpToggle::kOn;
  settings.threads = LpThreads::kSerial;

  BeersObjectLp cold;
  cold.setUpRouted(options);
  LpSolveResult cold_result;
  check(cold.configure(settings) != LpReturn::kError &&
            cold.loadLp(lp) == LpReturn::kOk &&
            cold.solve(LpSolveRequest(), cold_result) == LpReturn::kOk &&
            cold_result.status == LpStatus::kOptimal,
        tag + ": the cold solve is optimal");
  std::vector<HighsInt> cold_inds;
  std::vector<double> cold_vals;
  double cold_rhs = 0.0;
  const bool cold_row =
      rowFrom(e, cold.rowDuals(), cold_inds, cold_vals, cold_rhs);
  check(cold_row, tag + ": the cold solve gives an aggregated row");

  BeersObjectLp ef;
  ef.setUpRouted(options);
  check(ef.configure(settings) != LpReturn::kError &&
            ef.loadLp(lp) == LpReturn::kOk,
        tag + ": the EF is loaded");
  bool decided = false;
  const HighsLpRelaxation::RaceOutcome race = HighsLpRelaxation::raceLp(
      options, timer, kLpHintBilevelRoot | kLpHintMipTree, ef.highs().getLp(),
      settings, kHighsInf,
      [&](const std::atomic<bool>* stop) {
        decided = waitForDecision(stop);
        LpSolveResult result;
        if (late) {
          if (ef.solve(LpSolveRequest(), result) != LpReturn::kOk)
            result.call_status = LpReturn::kError;
          return result;
        }
        result.status = LpStatus::kInterrupted;
        result.simplex_iterations = 3;
        result.work = 4321.0;
        return result;
      },
      "EF", "dual simplex", /*grace=*/0.0);
  check(decided && race.winner > 0,
        tag + ": a lane won (" + race.lane_name + ")");
  bool errored = false;
  HighsLogOptions log_options;
  bool installed = false;
  const LpSolveResult answer = sdBlockLpRaceAnswer(
      ef, race, "EF", kHighsInf, log_options, /*verbose=*/false,
      /*clean_resolve_only=*/true, errored, installed);
  check(installed == !late, tag + (late ? ": the dual's answer stands"
                                        : ": the lane basis is installed"));
  if (late)
    check(answer.simplex_iterations == race.dual_result.simplex_iterations &&
              answer.work == race.dual_result.work,
          tag + ": the dual's iterations and work are the answer's");
  else
    check(answer.simplex_iterations >= 3,
          tag + ": the dual's iterations are credited");
  check(!errored && answer.status == LpStatus::kOptimal &&
            std::fabs(answer.objective - cold_result.objective) <= 1e-9,
        tag + ": the EF is optimal at the cold objective after the race");
  check(ef.highs().basisValid(), tag + ": the EF's basis is valid");
  check(answer.work >= race.dual_result.work &&
            (late || answer.work >= 4321.0),
        tag + ": the credited work is not below the dual's work");
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  double rhs = 0.0;
  const bool lane_row = rowFrom(e, ef.rowDuals(), inds, vals, rhs);
  check(lane_row, tag + ": the lane's basis gives an aggregated row");
  if (cold_row && lane_row) {
    bool ok_cold = false, ok_lane = false;
    const double v_cold =
        boundWithRow(e, cold_inds, cold_vals, cold_rhs, ok_cold);
    const double v_lane = boundWithRow(e, inds, vals, rhs, ok_lane);
    check(ok_cold && ok_lane &&
              std::fabs(v_cold - cold_result.objective) <= 1e-7 &&
              std::fabs(v_lane - cold_result.objective) <= 1e-7,
          tag + ": both rows bound as the EF (" + std::to_string(v_lane) +
              ", " + std::to_string(v_cold) + ", EF " +
              std::to_string(cold_result.objective) + ")");
  }
}

}  // namespace

// A dual that finishes before the lanes start (a grace of an hour): no race
// runs, and the dual's work is booked on its account as without the race.
void runNoRaceCase() {
  const std::string tag = "no race";
  HighsOptions options;
  options.output_flag = std::getenv("BEERS_VERBOSE") != nullptr;
  options.log_to_console = options.output_flag;
  options.threads = 2;
  HighsTimer timer;
  timer.start();
  const HighsLp lp = makeLp();
  BeersObjectLp first;
  first.setUpRouted(options);
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.threads = LpThreads::kSerial;
  check(first.configure(settings) != LpReturn::kError &&
            first.loadLp(lp) == LpReturn::kOk,
        tag + ": the caller's LP is loaded");
  double account = 0.0;
  first.setWorkAccount(&account);
  const double work0 = first.accountWork();
  const HighsLpRelaxation::RaceOutcome race = HighsLpRelaxation::raceLp(
      options, timer, kLpHintBilevelRoot | kLpHintMipTree,
      first.highs().getLp(), settings, kHighsInf,
      [&](const std::atomic<bool>* stop) {
        LpSolveRequest request;
        request.hints = kLpHintColdStart;
        request.interrupt = stop;
        LpSolveResult result;
        if (first.solve(request, result) == LpReturn::kError)
          result.call_status = LpReturn::kError;
        return result;
      },
      "test", "dual simplex", /*grace=*/3600.0, &first);
  check(race.raced && !race.lanes_started, tag + ": no lane started");
  double root_race = 0.0;
  HighsLpRelaxation::bookRaceWork(options, race, race.winner > 0, &root_race,
                                  "test");
  check(race.lane_work == 0.0 && root_race == 0.0,
        tag + ": no lane work is booked");
  check(account > 0.0 && account == first.accountWork() - work0,
        tag + ": the dual's work is booked on its account");
  check(first.workAccount() == &account,
        tag + ": the caller's account is restored");
}

// The lanes start (a grace of zero) but cannot win: the LP is infeasible and
// solved without presolve, so no lane reaches an optimal basis.  The dual
// solves it with real work, then waits for the lanes to work too.
//  dual     the dual's verdict (infeasible) wins: its work is booked on its
//           account, no lane work is (the lanes' is among the losers').
//  nobody   the dual reports an inconclusive status: nobody wins, the dual's
//           work is booked as before, the lanes' is not.
void runDualWinCase(bool nobody) {
  const std::string tag = nobody ? "nobody" : "dual";
  HighsOptions options;
  options.output_flag = std::getenv("BEERS_VERBOSE") != nullptr;
  options.log_to_console = options.output_flag;
  options.threads = 2;
  HighsTimer timer;
  timer.start();
  HighsLp lp = makeLp();
  // beyond what the row's columns can reach
  lp.row_lower_[0] = 1e6;
  lp.row_upper_[0] = kHighsInf;
  BeersObjectLp first;
  first.setUpRouted(options);
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.presolve = LpToggle::kOff;
  settings.threads = LpThreads::kSerial;
  check(first.configure(settings) != LpReturn::kError &&
            first.loadLp(lp) == LpReturn::kOk,
        tag + ": the caller's LP is loaded");
  double account = 0.0;
  first.setWorkAccount(&account);
  double dual_race_work = 0.0;
  const HighsLpRelaxation::RaceOutcome race = HighsLpRelaxation::raceLp(
      options, timer, kLpHintBilevelRoot | kLpHintMipTree,
      first.highs().getLp(), settings, kHighsInf,
      [&](const std::atomic<bool>* stop) {
        const double work0 = first.accountWork();
        LpSolveRequest request;
        request.hints = kLpHintColdStart;
        request.interrupt = stop;
        LpSolveResult result;
        if (first.solve(request, result) == LpReturn::kError)
          result.call_status = LpReturn::kError;
        dual_race_work = first.accountWork() - work0;
        // Let the lanes run to their own (non-optimal) end.
        std::this_thread::sleep_for(std::chrono::milliseconds(500));
        if (nobody) result.status = LpStatus::kUnknown;
        return result;
      },
      "test", "dual simplex", /*grace=*/0.0, &first);
  check(race.raced && race.lanes_started, tag + ": the lanes started");
  check(race.winner == (nobody ? -1 : 0),
        tag + ": the winner is " + std::to_string(race.winner));
  check(dual_race_work > 0.0, tag + ": the dual worked inside the race");
  double root_race = 0.0;
  HighsLpRelaxation::bookRaceWork(options, race, race.winner > 0, &root_race,
                                  "test");
  check(account == dual_race_work,
        tag + ": the dual's race work is booked on its account (" +
            std::to_string(account) + " vs " +
            std::to_string(dual_race_work) + ")");
  check(race.lane_work == 0.0 && root_race == 0.0,
        tag + ": no lane work is booked");
  check(race.lanes_work > 0.0, tag + ": the lanes worked");
  check(first.workAccount() == &account,
        tag + ": the caller's account is restored");
}

int main() {
  runNoRaceCase();
  runDualWinCase(/*nobody=*/false);
  runDualWinCase(/*nobody=*/true);
  runCase(/*late=*/false);
  runCase(/*late=*/true);
  runEfCase(/*late=*/false);
  runEfCase(/*late=*/true);
  std::printf("%s\n", beers_test::failures ? "FAILED" : "PASS");
  return beers_test::failures ? 1 : 0;
}
