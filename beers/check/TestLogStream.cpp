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
//   stdout    stdout holds none of those lines.  The blocks the MIP layer
//             writes through the HiGHS log (Root, Branch-and-bound, Solving
//             report) follow the HiGHS log options, not the stream.
//   silent    with log_to_console=false as well, stdout gets nothing at all.
//   reset     set_log_stream(nullptr) gives std::cout back.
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

// Lines of the run log that only the Beers layers print.
const char* const kBeersLines[] = {
    "Bilevel Presolve\n",
    "Single-level Reformulation\n",
    "  Upper level        no reductions\n",
    "    Dead rows        1\n",
    "  SD template        10 links, compl forms on, protected\n",
};

// The line without its newline, for a verdict.
std::string bare(const char* line) {
  std::string s = line;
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
  bool stream_set = false;
  beers::core::StatusCode status = beers::core::StatusCode::INPROGRESS;
  std::string log;   // what the stream received
  std::string out;   // what stdout received
};

// One solve with the run log set to a string stream and stdout redirected
// to a file; `console` false adds log_to_console=false.
Solve solveWithStream(const std::string& instance, bool console) {
  Solve r;
  const std::string path = "log-stream-stdout.txt";
  std::cout.flush();
  std::fflush(stdout);
  FILE* file = std::fopen(path.c_str(), "w");
  if (!file) return r;
  const int saved = dup(1);
  dup2(fileno(file), 1);

  std::ostringstream log;
  lg::set_log_stream(&log);
  r.stream_set = &lg::log_out() == &log && !lg::log_stream_is_stdout();
  {
    beers::core::KktReformulation problem(
        beers::util::FileHandling::get_mps_filename(instance),
        beers::util::FileHandling::get_aux_filename(instance),
        beers::core::RelaxationMode::LP_LP);
    beers::core::Solver solver(problem);
    beers::core::Options options;
    options.time_limit(60).threads(1);
    if (!console) options.add_highs_option("log_to_console", "false");
    solver.solve(options);
    r.status = solver.status();
  }
  lg::set_log_stream(nullptr);

  std::cout.flush();
  std::fflush(stdout);
  dup2(saved, 1);
  close(saved);
  std::fclose(file);
  r.out = readFile(path);
  std::remove(path.c_str());
  r.log = log.str();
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

  check(logged.stream_set, "stream: log_out() is the stream set");
  check(logged.status == beers::core::StatusCode::OPTIMAL,
        "the solve is optimal");
  for (const char* line : kBeersLines) {
    check(logged.log.find(line) != std::string::npos,
          "stream: holds the line '" + bare(line) + "'");
    check(logged.out.find(line) == std::string::npos,
          "stdout: holds no line '" + bare(line) + "'");
  }
  check(logged.log.find('\033') == std::string::npos,
        "stream: no escape sequence");
  check(silent.status == beers::core::StatusCode::OPTIMAL,
        "silent: the solve is optimal");
  for (const char* line : kBeersLines)
    check(silent.log.find(line) != std::string::npos,
          "silent: the stream holds the line '" + bare(line) + "'");
  check(silent.out.empty(), "silent: stdout gets nothing");
  check(stream_reset, "reset: log_out() is std::cout again");
  if (beers_test::failures != 0)
    std::fprintf(stderr,
                 "--- stream ---\n%s--- stdout ---\n%s--- stdout (silent) "
                 "---\n%s",
                 logged.log.c_str(), logged.out.c_str(), silent.out.c_str());
  return beers_test::failures == 0 ? 0 : 1;
}
