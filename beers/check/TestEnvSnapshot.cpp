// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The snapshot of the settings that change the search
///         (beers/util/env_snapshot.h): built from the table of
///         beers/util/env_settings.cpp, held by the solve's entry call, and
///         read again by the next solve.
///
///         beers-test-env-snapshot <instance>
///
///         construction  with every kPerSolve variable unset the snapshot
///                       holds the table's defaults, a variable set to its
///                       default gives the same snapshot, and a set value
///                       is read with its kind;
///         lifetime      inside an entry call the snapshot is the one the
///                       entry took, a nested entry call shares it, and
///                       outside every entry call the environment is read
///                       at the call; a Highs::run on a second thread that
///                       starts inside another thread's entry call keeps
///                       that snapshot after the other call has closed;
///         two solves    two Solver::solve calls in one process, the second
///                       with another BEERS_SD_CAPBOUND_MUT, give the
///                       results of two fresh processes (child runs of this
///                       program).  <instance> must be one whose optimum the
///                       factor 0.1 moves (synthetic/synth_sdjoint: 0.5,
///                       and 1 under the factor).
// -----------------------------------------------------------------------------

#include <beers/lp_data/EnvironmentCheck.h>
#include <beers/core/heuristic_options.h>
#include <beers/core/kkt_reformulation.h>
#include <beers/core/solver.h>
#include <beers/data/file_handling.hpp>
#include <beers/util/env_snapshot.h>

#include "TestUtil.hpp"

#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <string>
#include <thread>

#include "beers/lp_data/Highs.h"

namespace {
using beers_test::check;
using beers::util::EnvRead;
using beers::util::EnvSnapshot;

void unset_per_solve()
{
  for (const beers::util::EnvSetting& s : beers::util::env_settings())
    if (s.read == EnvRead::kPerSolve) unsetenv(s.name);
}

bool same(const EnvSnapshot& a, const EnvSnapshot& b)
{
  return a.branch_leverage_frac == b.branch_leverage_frac &&
         a.compl_fbbt_rounds == b.compl_fbbt_rounds &&
         a.deterministic == b.deterministic && a.dvs_time == b.dvs_time &&
         a.lambda_cleanup_noncand_w == b.lambda_cleanup_noncand_w &&
         a.node_heur_dry_max == b.node_heur_dry_max &&
         a.padm_probe == b.padm_probe &&
         a.sd_capbound_mut == b.sd_capbound_mut &&
         a.sd_gate_mix == b.sd_gate_mix &&
         a.test_padm_lanes_sequential == b.test_padm_lanes_sequential &&
         a.ticks_per_sec == b.ticks_per_sec;
}

void construction()
{
  int per_solve = 0;
  for (const beers::util::EnvSetting& s : beers::util::env_settings())
    per_solve += s.read == EnvRead::kPerSolve;
  check(per_solve == 11, "11 kPerSolve settings in the table, one per field "
                         "of EnvSnapshot (got " + std::to_string(per_solve) +
                         ")");

  unset_per_solve();
  const EnvSnapshot d = beers::util::read_env_snapshot();
  check(d.branch_leverage_frac == 0.3 && d.compl_fbbt_rounds == 2 &&
            d.deterministic && d.dvs_time == 1.0 &&
            d.lambda_cleanup_noncand_w == 1.1 && d.node_heur_dry_max == 8 &&
            d.padm_probe == 0.4 && d.sd_capbound_mut == 1.0 &&
            d.sd_gate_mix && !d.test_padm_lanes_sequential &&
            d.ticks_per_sec == 2.1e8,
        "unset: the table's defaults");

  // Each variable set to the table's default text reads as unset.
  for (const beers::util::EnvSetting& s : beers::util::env_settings())
    if (s.read == EnvRead::kPerSolve)
      {
        setenv(s.name, s.default_value, 1);
        check(same(beers::util::read_env_snapshot(), d),
              std::string(s.name) + " set to its table default '" +
                  s.default_value + "' reads as unset");
        unsetenv(s.name);
      }

  setenv("BEERS_BRANCH_LEVERAGE_FRAC", "0.5", 1);
  setenv("BEERS_COMPL_FBBT_ROUNDS", "0", 1);
  setenv("BEERS_DETERMINISTIC", "off", 1);
  setenv("BEERS_DVS_TIME", "2.5", 1);
  setenv("BEERS_LAMBDA_CLEANUP_NONCAND_W", "1", 1);
  setenv("BEERS_NODE_HEUR_DRY_MAX", "3", 1);
  setenv("BEERS_PADM_PROBE", "0", 1);
  setenv("BEERS_SD_CAPBOUND_MUT", "0.1", 1);
  setenv("BEERS_SD_GATE_MIX", "0", 1);
  setenv("BEERS_TEST_PADM_LANES_SEQUENTIAL", "yes", 1);
  setenv("BEERS_TICKS_PER_SEC", "1e6", 1);
  const EnvSnapshot v = beers::util::read_env_snapshot();
  check(v.branch_leverage_frac == 0.5 && v.compl_fbbt_rounds == 0 &&
            !v.deterministic && v.dvs_time == 2.5 &&
            v.lambda_cleanup_noncand_w == 1.0 &&
            v.node_heur_dry_max == 3 && v.padm_probe == 0.0 &&
            v.sd_capbound_mut == 0.1 && !v.sd_gate_mix &&
            v.test_padm_lanes_sequential && v.ticks_per_sec == 1e6,
        "set: each value read with its kind");
  unset_per_solve();

  // HeuristicOptions keeps the three defaults for an object built without
  // resolve (a unit test's options); they are the table's.
  const beers::core::HeuristicOptions o;
  check(double(o.limits.dvs_cap) == d.dvs_time &&
            o.node_heur_dry_max == d.node_heur_dry_max &&
            double(o.padm_probe) == d.padm_probe,
        "HeuristicOptions' defaults are the table's");
}

void lifetime()
{
  unset_per_solve();
  setenv("BEERS_COMPL_FBBT_ROUNDS", "5", 1);
  check(beers::util::env_snapshot().compl_fbbt_rounds == 5,
        "outside every entry call: the environment at the call");
  {
    const beers::EnvironmentCheck entry;
    check(entry.error().empty(), "the test environment is valid");
    setenv("BEERS_COMPL_FBBT_ROUNDS", "7", 1);
    check(beers::util::env_snapshot().compl_fbbt_rounds == 5,
          "inside an entry call: the value at its entry");
    {
      const beers::EnvironmentCheck nested;
      check(beers::util::env_snapshot().compl_fbbt_rounds == 5,
            "a nested entry call: the enclosing call's snapshot");
    }
    check(beers::util::env_snapshot().compl_fbbt_rounds == 5,
          "after the nested call closed: still the entry's snapshot");
  }
  check(beers::util::env_snapshot().compl_fbbt_rounds == 7,
        "after the entry call: the environment at the call again");
  unset_per_solve();
}

// Thread A holds an entry call; thread B runs a Highs solve that starts
// inside it (the Highs entry joins, it does not check again); A's call
// closes while B's solve runs.  B's solve keeps A's snapshot to its end.
// The steps are handshakes: B's log callback waits inside the solve.
struct Handshake
{
  std::mutex m;
  std::condition_variable cv;
  int stage = 0;
  void reach(int s)
  {
    { const std::lock_guard<std::mutex> l(m); if (stage < s) stage = s; }
    cv.notify_all();
  }
  void await(int s)
  {
    std::unique_lock<std::mutex> l(m);
    cv.wait(l, [&] { return stage >= s; });
  }
};

struct InSolve
{
  Handshake* h = nullptr;
  bool armed = false;  // set once run() is called
  bool reached = false;
  bool validated = false;
  int rounds = -1;
};

void log_inside(int type, const std::string&, const HighsCallbackOutput*,
                HighsCallbackInput*, void* data)
{
  InSolve& s = *static_cast<InSolve*>(data);
  if (type != kCallbackLogging || !s.armed || s.reached) return;
  s.reached = true;
  s.h->reach(2);  // B is inside its solve
  s.h->await(3);  // A's entry call has closed
  s.validated = beers::util::beers_env_validated();
  s.rounds = beers::util::env_snapshot().compl_fbbt_rounds;
}

void joined_solve_outlives_its_host()
{
  unset_per_solve();
  setenv("BEERS_COMPL_FBBT_ROUNDS", "5", 1);
  Handshake h;
  InSolve s;
  s.h = &h;
  std::thread a([&] {
    {
      const beers::EnvironmentCheck entry;
      h.reach(1);
      h.await(2);
      setenv("BEERS_COMPL_FBBT_ROUNDS", "7", 1);
    }
    h.reach(3);
  });
  std::thread b([&] {
    h.await(1);
    // min x + y  s.t.  x + y >= 1
    HighsLp lp;
    lp.num_col_ = 2;
    lp.num_row_ = 1;
    lp.col_cost_ = {1.0, 1.0};
    lp.col_lower_ = {0.0, 0.0};
    lp.col_upper_ = {10.0, 10.0};
    lp.row_lower_ = {1.0};
    lp.row_upper_ = {kHighsInf};
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.start_ = {0, 1, 2};
    lp.a_matrix_.index_ = {0, 0};
    lp.a_matrix_.value_ = {1.0, 1.0};
    Highs highs;
    highs.setOptionValue("log_to_console", false);
    highs.setCallback(log_inside, &s);
    highs.startCallback(kCallbackLogging);
    highs.passModel(lp);
    s.armed = true;
    highs.run();
    h.reach(3);  // a solve that never logged releases A all the same
  });
  a.join();
  b.join();
  check(s.reached, "the second thread's solve logged a line");
  check(s.validated && s.rounds == 5,
        "a solve that joined another thread's entry call keeps its snapshot "
        "after that call closed (validated " + std::to_string(s.validated) +
            ", BEERS_COMPL_FBBT_ROUNDS " + std::to_string(s.rounds) + ")");
  unset_per_solve();
}

struct Result
{
  int status = -1;
  double incumbent = 0;
  double bound = 0;
  long nodes = -1;
};

Result solve_once(const std::string& instance)
{
  beers::core::KktReformulation problem(
    beers::util::FileHandling::get_mps_filename(instance),
    beers::util::FileHandling::get_aux_filename(instance),
    beers::core::RelaxationMode::LP_LP);
  beers::core::Solver solver(problem);
  beers::core::Solver::Options options;
  beers_test::set_option(options, "time_limit", 60.0);
  beers_test::set_option(options, "threads", HighsInt(1));
  solver.solve(options);
  Result r;
  r.status = (int)solver.status();
  r.incumbent = solver.incumbent();
  r.bound = solver.best_bound();
  r.nodes = (long)solver.nodes_explored();
  return r;
}

std::string text(const Result& r)
{
  char buf[160];
  std::snprintf(buf, sizeof(buf), "status=%d incumbent=%.17g bound=%.17g "
                "nodes=%ld", r.status, r.incumbent, r.bound, r.nodes);
  return buf;
}

// A fresh process: this program's child mode, one solve.
Result fresh(const std::string& self, const std::string& instance,
             const char* mut)
{
  std::string cmd = "env -u BEERS_SD_CAPBOUND_MUT ";
  if (mut) cmd += std::string("BEERS_SD_CAPBOUND_MUT=") + mut + " ";
  cmd += "\"" + self + "\" child \"" + instance + "\" 2>/dev/null";
  const std::string out = beers_test::run_capture(cmd);
  Result r;
  const size_t at = out.rfind("RESULT ");
  if (at != std::string::npos)
    std::sscanf(out.c_str() + at, "RESULT status=%d incumbent=%lg bound=%lg "
                "nodes=%ld", &r.status, &r.incumbent, &r.bound, &r.nodes);
  return r;
}

void two_solves(const std::string& self, const std::string& instance)
{
  unset_per_solve();
  const Result in_default = solve_once(instance);
  setenv("BEERS_SD_CAPBOUND_MUT", "0.1", 1);
  const Result in_mut = solve_once(instance);
  unsetenv("BEERS_SD_CAPBOUND_MUT");
  const Result in_again = solve_once(instance);

  const Result fresh_default = fresh(self, instance, nullptr);
  const Result fresh_mut = fresh(self, instance, "0.1");
  check(fresh_default.status >= 0 && fresh_mut.status >= 0,
        "the child runs report a result");
  check(fresh_default.incumbent != fresh_mut.incumbent,
        "the factor 0.1 moves the optimum of the instance (" +
            text(fresh_default) + " against " + text(fresh_mut) + ")");
  check(text(in_default) == text(fresh_default),
        "first solve, unset: " + text(in_default) + ", fresh process " +
            text(fresh_default));
  check(text(in_mut) == text(fresh_mut),
        "second solve, factor 0.1: " + text(in_mut) + ", fresh process " +
            text(fresh_mut));
  check(text(in_again) == text(fresh_default),
        "third solve, unset again: " + text(in_again) + ", fresh process " +
            text(fresh_default));
}
}  // namespace

int main(int argc, char** argv)
{
  if (argc == 3 && std::string(argv[1]) == "child")
    {
      std::printf("RESULT %s\n", text(solve_once(argv[2])).c_str());
      return 0;
    }
  if (argc != 2)
    {
      std::fprintf(stderr, "usage: %s <instance>\n", argv[0]);
      return 2;
    }
  construction();
  lifetime();
  joined_solve_outlives_its_host();
  two_solves(argv[0], argv[1]);
  return beers_test::failures == 0 ? 0 : 1;
}
