// The library's run log stream (beers/util/log_layout.hpp): a host program
// that sets a stream with set_log_stream gets the run log of a solve there,
// and stdout gets none of it.
//
// stdout is redirected to a file for each solve, so a line the library still
// wrote to std::cout or the C stream shows up there; the verdicts print after
// stdout is restored.
//
//   stream    the stream holds the Beers blocks of the solve (block titles,
//             rows of the bilevel presolve and of the reformulation).
//   stdout    stdout holds none of those lines, and does hold the blocks
//             the MIP layer writes through the HiGHS log (the Solving
//             report): those follow the HiGHS log options, not the stream,
//             and their presence shows the capture worked.
//   silent    with log_to_console=false as well, stdout gets nothing at all.
//   reset     set_log_stream(nullptr) gives std::cout back.
//   follow    with no stream set, the run log follows the solver object's
//             log options: with log_to_console=false and a log_file, stdout
//             gets nothing, and the log file holds the Beers blocks and
//             the blocks written through the HiGHS log.
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unistd.h>

#include "beers/core/kkt_reformulation.h"
#include "beers/core/solver.h"
#include "beers/data/file_handling.hpp"
#include "beers/util/log_layout.hpp"
#include "TestUtil.hpp"

namespace {

namespace lg = beers::util;
using beers_test::check;

// Lines of the run log that only the Beers layers print: two block titles
// and the starts of two rows that every lp-lp solve prints (the lower
// level's row of the bilevel presolve, in each of its forms, and the
// coefficient ranges), with no figure of the instance in them, so they stay
// as long as the log's layout does.
const char* const kBeersLines[] = {
    "Bilevel Presolve\n",
    "Single-level Reformulation\n",
    "\n  Lower level",
    "\n  Coefficients       matrix [",
};

// A block title the MIP layer writes through the HiGHS log.
const char* const kHighsLogLine = "Solving report\n";

// The line without its newlines, for a verdict.
std::string bare(const char* line) {
  std::string s = line;
  if (!s.empty() && s.front() == '\n') s.erase(0, 1);
  if (!s.empty() && s.back() == '\n') s.pop_back();
  return s;
}

std::string readFile(const std::string& path) {
  std::ifstream in(path);
  std::stringstream text;
  text << in.rdbuf();
  return text.str();
}

struct Solve {
  bool captured = false;   // stdout was redirected and restored
  bool stream_set = false;
  beers::core::StatusCode status = beers::core::StatusCode::INPROGRESS;
  std::string log;   // what the stream received
  std::string out;   // what stdout received
};

// One solve with the run log set to a string stream and stdout redirected
// to a file; `console` false adds log_to_console=false.  With `log_file`
// set, no stream is set, and the options add log_to_console=false and
// log_file=<log_file>: `log` gets the file's text.
Solve solveWithStream(const std::string& instance, bool console,
                      const std::string& log_file = "") {
  Solve r;
  const char* dir = std::getenv("TMPDIR");
  const std::string path = std::string(dir && *dir ? dir : "/tmp") +
                           "/beers-log-stream-" + std::to_string(getpid()) +
                           (console ? "-console" : "-silent") + ".txt";
  std::cout.flush();
  std::fflush(stdout);
  FILE* file = std::fopen(path.c_str(), "w");
  if (!file) return r;
  const int saved = dup(1);
  if (saved < 0 || dup2(fileno(file), 1) < 0) {
    if (saved >= 0) close(saved);
    std::fclose(file);
    std::remove(path.c_str());
    return r;
  }

  std::ostringstream log;
  if (log_file.empty()) lg::set_log_stream(&log);
  r.stream_set = log_file.empty() ? &lg::log_out() == &log &&
                                        !lg::log_stream_is_stdout()
                                  : lg::log_stream_set() == nullptr;
  {
    beers::core::KktReformulation problem(
        beers::util::FileHandling::get_mps_filename(instance),
        beers::util::FileHandling::get_aux_filename(instance),
        beers::core::RelaxationMode::LP_LP);
    beers::core::Solver solver(problem);
    beers::core::Options options;
    options.time_limit(60).threads(1);
    if (!console) options.add_highs_option("log_to_console", "false");
    if (!log_file.empty()) {
      options.add_highs_option("log_to_console", "false");
      options.add_highs_option("log_file", log_file);
    }
    solver.solve(options);
    r.status = solver.status();
  }
  lg::set_log_stream(nullptr);

  std::cout.flush();
  std::fflush(stdout);
  r.captured = dup2(saved, 1) >= 0;
  close(saved);
  std::fclose(file);
  r.out = readFile(path);
  std::remove(path.c_str());
  r.log = log_file.empty() ? log.str() : readFile(log_file);
  if (!log_file.empty()) std::remove(log_file.c_str());
  return r;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s <instance without extension>\n", argv[0]);
    return 2;
  }
  unsetenv("BEERS_VERBOSE");
  const Solve logged = solveWithStream(argv[1], true);
  const Solve silent = solveWithStream(argv[1], false);
  const bool stream_reset = &lg::log_out() == &std::cout &&
                            lg::log_stream_is_stdout();
  const char* tmp = std::getenv("TMPDIR");
  const Solve follow = solveWithStream(
      argv[1], true,
      std::string(tmp && *tmp ? tmp : "/tmp") + "/beers-log-stream-" +
          std::to_string(getpid()) + "-follow.log");

  check(logged.captured && silent.captured, "stdout was captured");
  if (!logged.captured || !silent.captured) return 1;
  check(logged.stream_set, "stream: log_out() is the stream set");
  check(logged.status == beers::core::StatusCode::OPTIMAL,
        "the solve is optimal");
  for (const char* line : kBeersLines) {
    check(logged.log.find(line) != std::string::npos,
          "stream: holds the line '" + bare(line) + "'");
    check(logged.out.find(line) == std::string::npos,
          "stdout: holds no line '" + bare(line) + "'");
  }
  check(logged.out.find(kHighsLogLine) != std::string::npos,
        "stdout: holds the HiGHS-log line '" + bare(kHighsLogLine) + "'");
  check(logged.log.find(kHighsLogLine) == std::string::npos,
        "stream: holds no HiGHS-log line '" + bare(kHighsLogLine) + "'");
  check(logged.log.find('\033') == std::string::npos,
        "stream: no escape sequence");
  check(silent.status == beers::core::StatusCode::OPTIMAL,
        "silent: the solve is optimal");
  for (const char* line : kBeersLines)
    check(silent.log.find(line) != std::string::npos,
          "silent: the stream holds the line '" + bare(line) + "'");
  check(silent.out.empty(), "silent: stdout gets nothing");
  check(stream_reset, "reset: log_out() is std::cout again");
  check(follow.captured, "follow: stdout was captured");
  check(follow.stream_set, "follow: no stream is set");
  check(follow.status == beers::core::StatusCode::OPTIMAL,
        "follow: the solve is optimal");
  for (const char* line : kBeersLines)
    check(follow.log.find(line) != std::string::npos,
          "follow: the log file holds the line '" + bare(line) + "'");
  check(follow.log.find(kHighsLogLine) != std::string::npos,
        "follow: the log file holds the HiGHS-log line '" +
            bare(kHighsLogLine) + "'");
  check(follow.out.empty(), "follow: stdout gets nothing");
  if (beers_test::failures != 0)
    std::fprintf(stderr,
                 "--- stream ---\n%s--- stdout ---\n%s--- stdout (silent) "
                 "---\n%s--- log file (follow) ---\n%s--- stdout (follow) "
                 "---\n%s",
                 logged.log.c_str(), logged.out.c_str(), silent.out.c_str(),
                 follow.log.c_str(), follow.out.c_str());
  return beers_test::failures == 0 ? 0 : 1;
}
