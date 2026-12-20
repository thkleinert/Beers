// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The verbosity of a run: VerboseScope sets what beers_verbose() returns,
// Solver::solve sets it from the option bilevel_verbose, and the readers
// that gate a log on it give each solve of a process its own value.  The coupling
// diagnostic (BEERS_COUPLING_STATS) is one solve's as well.
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

#if defined(_WIN32)
#include <io.h>
#else
#include <unistd.h>
#endif

#include "beers/core/kkt_reformulation.h"
#include "beers/core/solver.h"
#include "beers/data/file_handling.hpp"
#include "beers/bnb/root_primal.hpp"
#include "beers/util/env_flag.hpp"
#include "beers/util/log_layout.hpp"
#include "catch.hpp"
#include "TestUtil.hpp"

namespace {
#if defined(_WIN32)
void setEnv(const char* name, const char* value) { _putenv_s(name, value); }
void unsetEnv(const char* name) { _putenv_s(name, ""); }
int dupFd(int fd) { return _dup(fd); }
int dup2Fd(int from, int to) { return _dup2(from, to); }
int closeFd(int fd) { return _close(fd); }
int filenoOf(FILE* f) { return _fileno(f); }
#else
void setEnv(const char* name, const char* value) { setenv(name, value, 1); }
void unsetEnv(const char* name) { unsetenv(name); }
int dupFd(int fd) { return dup(fd); }
int dup2Fd(int from, int to) { return dup2(from, to); }
int closeFd(int fd) { return close(fd); }
int filenoOf(FILE* f) { return fileno(f); }
#endif

// Redirects stdout (std::cout and the C stream), or stderr, to a file for
// its lifetime; flushes, restores the descriptor, closes and removes the
// file on every exit path.
class StdoutToFile {
 public:
  explicit StdoutToFile(const std::string& path, FILE* stream = stdout)
      : path_(path), stream_(stream) {
    std::cout.flush();
    std::fflush(stream_);
    file_ = std::fopen(path_.c_str(), "w");
    if (!file_) return;
    saved_ = dupFd(filenoOf(stream_));
    if (saved_ < 0) return;
    active_ = dup2Fd(filenoOf(file_), filenoOf(stream_)) >= 0;
  }
  ~StdoutToFile() {
    restore();
    std::remove(path_.c_str());
  }
  StdoutToFile(const StdoutToFile&) = delete;
  StdoutToFile& operator=(const StdoutToFile&) = delete;
  bool active() const { return active_; }
  // Restores stdout and returns what was written.
  std::string text() {
    restore();
    std::ifstream in(path_);
    std::stringstream out;
    out << in.rdbuf();
    return out.str();
  }

 private:
  void restore() {
    std::cout.flush();
    std::fflush(stream_);
    if (active_) dup2Fd(saved_, filenoOf(stream_));
    active_ = false;
    if (saved_ >= 0) closeFd(saved_);
    saved_ = -1;
    if (file_) std::fclose(file_);
    file_ = nullptr;
  }
  std::string path_;
  FILE* stream_;
  FILE* file_ = nullptr;
  int saved_ = -1;
  bool active_ = false;
};

// Everything one solve writes to stdout; `as_text`: the option set as text
// ("on"/"off") instead of as a bool.
std::string solveOutput(bool verbose, bool as_text = false) {
  const std::string instance =
      std::string(BEERS_INSTANCE_ROOT) +
      "/benchmark-interdiction/general20-20-10-20-20-4";
  beers::core::KktReformulation problem(
      beers::util::FileHandling::get_mps_filename(instance),
      beers::util::FileHandling::get_aux_filename(instance),
      beers::core::RelaxationMode::LP_LP);
  beers::core::Solver solver(problem);
  beers::core::Solver::Options options;
  beers_test::set_option(options, "time_limit", 60.0);
  beers_test::set_option(options, "threads", HighsInt(1));
  if (as_text)
    beers_test::set_option(options, "bilevel_verbose", verbose ? "on" : "off");
  else
    beers_test::set_option(options, "bilevel_verbose", bool(verbose));
  StdoutToFile capture("verbosity-solve-output.txt");
  REQUIRE(capture.active());
  solver.solve(options);
  const std::string text = capture.text();
  REQUIRE(solver.status() == beers::core::StatusCode::OPTIMAL);
  return text;
}

// One solve with BEERS_COUPLING_STATS set, stopped after `max_nodes` nodes
// (0: run to the end, which must be optimal): the [coupling-stats] lines it
// writes to stderr while it runs, the two row counts of its "coupling cut
// rows" line, and whether it restarted with fewer columns (a [pair-restart]
// line on stdout).
struct CouplingRun {
  std::string lines;
  long long pool = -1;     // coupling cut rows
  long long scanned = -1;  // cut rows scanned
  bool restarted = false;
};

CouplingRun couplingStats(const std::string& name,
                          beers::core::RelaxationMode mode, int max_nodes) {
  const std::string instance = std::string(BEERS_INSTANCE_ROOT) + "/" + name;
  beers::core::KktReformulation problem(
      beers::util::FileHandling::get_mps_filename(instance),
      beers::util::FileHandling::get_aux_filename(instance), mode);
  beers::core::Solver solver(problem);
  beers::core::Solver::Options options;
  beers_test::set_option(options, "time_limit", 60.0);
  beers_test::set_option(options, "threads", HighsInt(1));
  if (max_nodes > 0)
    beers_test::set_option(options, "mip_max_nodes", std::to_string(max_nodes));
  std::string err, out;
  {
    StdoutToFile capture_out("coupling-stats-stdout.txt");
    StdoutToFile capture_err("coupling-stats-stderr.txt", stderr);
    REQUIRE(capture_out.active());
    REQUIRE(capture_err.active());
    solver.solve(options);
    err = capture_err.text();
    out = capture_out.text();
  }
  if (max_nodes == 0)
    REQUIRE(solver.status() == beers::core::StatusCode::OPTIMAL);
  CouplingRun run;
  std::istringstream log(out);
  std::string line;
  while (std::getline(log, line)) {
    int before = 0, after = 0;
    if (std::sscanf(line.c_str(), "[pair-restart] #%*d at node %*d: cols %d->%d",
                    &before, &after) == 2 &&
        after < before)
      run.restarted = true;
  }
  std::istringstream in(err);
  while (std::getline(in, line)) {
    if (line.rfind("[coupling-stats]", 0) != 0) continue;
    run.lines += line + "\n";
    std::sscanf(line.c_str(),
                "[coupling-stats]   coupling cut rows: pool=%lld; total cut "
                "rows scanned=%lld",
                &run.pool, &run.scanned);
  }
  return run;
}

// The variable `name` set to `value` for the scope, and restored.
struct ScopedEnvironment {
  const char* name;
  std::string saved;
  bool had = false;
  ScopedEnvironment(const char* n, const char* value) : name(n) {
    const char* v = std::getenv(name);
    had = v != nullptr;
    if (v) saved = v;
    setEnv(name, value);
  }
  ~ScopedEnvironment() {
    if (had)
      setEnv(name, saved.c_str());
    else
      unsetEnv(name);
  }
};

// -V lines of a solve: the instance diagnostics (beers/core) and the root
// race's reason line (beers/bnb, which reads the verbosity of each solve).
bool hasVerboseLines(const std::string& out) {
  return out.find("[structure]") != std::string::npos &&
         out.find("[root-race]") != std::string::npos;
}
bool hasNoVerboseLines(const std::string& out) {
  return out.find("[structure]") == std::string::npos &&
         out.find("[root-race]") == std::string::npos;
}
}  // namespace

TEST_CASE("verbose-scope-value", "[verbosity]") {
  using beers::util::beers_verbose;
  using beers::util::VerboseScope;
  REQUIRE_FALSE(beers_verbose());
  {
    const VerboseScope outer(true);
    REQUIRE(beers_verbose());
    {
      // the outermost scope decides
      const VerboseScope inner(false);
      REQUIRE(beers_verbose());
    }
    REQUIRE(beers_verbose());
  }
  REQUIRE_FALSE(beers_verbose());
  {
    // the environment does not count, outside a scope or inside one
    const ScopedEnvironment env("BEERS_VERBOSE", "1");
    REQUIRE_FALSE(beers_verbose());
    const VerboseScope scope(false);
    REQUIRE_FALSE(beers_verbose());
  }
  REQUIRE_FALSE(beers_verbose());
}

// Scopes after one another: each reader gives each scope's value.  The
// BEERS_ROOT_PRIMAL_LOG part of root_primal_log() is fixed for the process,
// so its value off -V is taken as found.
TEST_CASE("verbose-readers-per-scope", "[verbosity]") {
  bool root_primal_off = false;
  {
    const beers::util::VerboseScope scope(false);
    root_primal_off = beers::core::root_primal_log();
  }
  for (const bool verbose : {true, false, true}) {
    const beers::util::VerboseScope scope(verbose);
    REQUIRE(beers::util::beers_verbose() == verbose);
    REQUIRE(beers::util::log_tree_view() == !verbose);
    REQUIRE(beers::core::root_primal_log() ==
            (verbose ? true : root_primal_off));
  }
}

// A library caller: the option bilevel_verbose, set as a bool or as text,
// gives the verbose log.
TEST_CASE("verbose-option-library-solve", "[verbosity]") {
  REQUIRE(hasVerboseLines(solveOutput(true)));
  REQUIRE(hasVerboseLines(solveOutput(true, /*as_text=*/true)));
  REQUIRE(hasNoVerboseLines(solveOutput(false, /*as_text=*/true)));
}

// BEERS_VERBOSE is not a setting: it stops a library solve with the error
// of an unknown BEERS_* name.
TEST_CASE("verbose-environment-not-a-setting", "[verbosity]") {
  const std::string instance =
      std::string(BEERS_INSTANCE_ROOT) +
      "/benchmark-interdiction/general20-20-10-20-20-4";
  beers::core::KktReformulation problem(
      beers::util::FileHandling::get_mps_filename(instance),
      beers::util::FileHandling::get_aux_filename(instance),
      beers::core::RelaxationMode::LP_LP);
  beers::core::Solver solver(problem);
  beers::core::Solver::Options options;
  beers_test::set_option(options, "time_limit", 60.0);
  beers_test::set_option(options, "threads", HighsInt(1));
  const ScopedEnvironment env("BEERS_VERBOSE", "1");
  std::string error;
  try {
    solver.solve(options);
  } catch (const std::invalid_argument& e) {
    error = e.what();
  }
  REQUIRE(error.find("the environment variable BEERS_VERBOSE is not a "
                     "setting of Beers") != std::string::npos);
}

// Three solves in one process, verbose, quiet, verbose: each has its own
// log.
TEST_CASE("verbose-repeated-solves", "[verbosity]") {
  REQUIRE(hasVerboseLines(solveOutput(true)));
  REQUIRE(hasNoVerboseLines(solveOutput(false)));
  REQUIRE(hasVerboseLines(solveOutput(true)));
}

// The coupling diagnostic of a solve counts that solve's node LPs, on the
// lambda columns of the model each LP solves, and the solve prints it.
//   columns  almost every cut row of these solves is a complementarity
//            cut, which has a lambda and a primal column, so at least 90 %
//            of the scanned cut rows couple (a stale map gives about 6 %).  The mip-lp solve of bmilplib_110_10 restarts with
//            fewer columns: a lambda column map kept from before the
//            restart, or from the first LP of the process, misses coupling
//            rows.  It runs first so that its first LP is the process's
//            first under ctest beers_coupling_stats_per_solve.
//   repeat   general20 solved twice after it prints the same block twice.
TEST_CASE("coupling-stats-per-solve", "[verbosity]") {
  using beers::core::RelaxationMode;
  const ScopedEnvironment env("BEERS_COUPLING_STATS", "1");
  const ScopedEnvironment mip_lp("BEERS_ALLOW_MIP_LP", "1");
  const CouplingRun restarting = couplingStats(
      "benchmark-mixed-integer/bmilplib_110_10", RelaxationMode::MIP_LP, 1000);
  const std::string name = "benchmark-interdiction/general20-20-10-20-20-4";
  const CouplingRun first = couplingStats(name, RelaxationMode::LP_LP, 0);
  const CouplingRun again = couplingStats(name, RelaxationMode::LP_LP, 0);
  INFO("mip-lp solve:\n" << restarting.lines << "lp-lp solve:\n"
                          << first.lines << "lp-lp solve again:\n"
                          << again.lines);
  {
    INFO("precondition: bmilplib_110_10 under mip-lp must restart with "
         "fewer columns within the node limit; if it no longer does, the "
         "case needs another restarting instance (not a defect of the "
         "diagnostic)");
    REQUIRE(restarting.restarted);
  }
  REQUIRE(restarting.scanned > 0);
  REQUIRE(10 * restarting.pool >= 9 * restarting.scanned);
  REQUIRE(first.lines.find("[coupling-stats] node LP solves counted: ") !=
          std::string::npos);
  REQUIRE(first.scanned > 0);
  REQUIRE(10 * first.pool >= 9 * first.scanned);
  REQUIRE(again.lines == first.lines);
}
