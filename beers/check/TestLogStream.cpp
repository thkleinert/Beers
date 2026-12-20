// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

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
//             the MIP layer writes through the solver object's log (the
//             Solving report): those follow its log options, not the stream,
//             and their presence shows the capture worked.
//   silent    with log_to_console=false as well, stdout gets nothing at all.
//   reset     set_log_stream(nullptr) gives std::cout back.
//   follow    with no stream set, the run log follows the solver object's
//             log options: with log_to_console=false and a log_file, stdout
//             gets nothing, and the log file holds the Beers blocks and
//             the blocks written through the solver object's log.
//   quiet     with no stream set and output_flag=false, stdout gets nothing.
//   sink      the sink on log options with a log callback and a log file:
//             pieces written through log_out() reach the callback as whole
//             lines, also from two threads at once, a flush hands on a
//             partial line, the file and the callback get them without
//             escape sequences, and a callback that writes through
//             log_out() returns (its write goes to std::cout).
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <thread>
#include <utility>
#include <vector>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unistd.h>

#include "beers/core/kkt_reformulation.h"
#include "beers/core/solver.h"
#include "beers/data/file_handling.hpp"
#include "beers/lp_data/SolverLogSink.h"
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

// A block title the MIP layer writes through the solver object's log.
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
                      const std::string& log_file = "", bool quiet = false,
                      const std::string& first_log_file = "") {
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
  const bool follow = quiet || !log_file.empty();
  if (!follow) lg::set_log_stream(&log);
  r.stream_set = !follow ? &lg::log_out() == &log &&
                               !lg::log_stream_is_stdout()
                         : lg::log_stream_set() == nullptr;
  {
    beers::core::KktReformulation problem(
        beers::util::FileHandling::get_mps_filename(instance),
        beers::util::FileHandling::get_aux_filename(instance),
        beers::core::RelaxationMode::LP_LP);
    beers::core::Solver solver(problem);
    beers::core::Solver::Options options;
    beers_test::set_option(options, "time_limit", 60.0);
    beers_test::set_option(options, "threads", HighsInt(1));
    if (!console) beers_test::set_option(options, "log_to_console", "false");
    if (quiet) beers_test::set_option(options, "output_flag", "false");
    if (!log_file.empty()) {
      beers_test::set_option(options, "log_to_console", "false");
      if (!first_log_file.empty())
        beers_test::set_option(options, "log_file", first_log_file);
      beers_test::set_option(options, "log_file", log_file);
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
  if (!first_log_file.empty()) std::remove(first_log_file.c_str());
  return r;
}

// What a log callback received, one entry per call.
struct Received {
  std::mutex m;
  std::vector<std::string> lines;
};

void recordLine(HighsLogType, const char* message, void* data) {
  Received& r = *static_cast<Received*>(data);
  std::lock_guard<std::mutex> lock(r.m);
  r.lines.push_back(message);
}

// A callback that throws at its first call and records the others.
void throwingLine(HighsLogType type, const char* message, void* data) {
  Received& r = *static_cast<Received*>(data);
  {
    std::lock_guard<std::mutex> lock(r.m);
    if (r.lines.empty()) {
      r.lines.push_back("(threw)");
      throw std::runtime_error("log callback");
    }
  }
  recordLine(type, message, data);
}



// A callback that writes through the run log itself.
void reentrantLine(HighsLogType type, const char* message, void* data) {
  recordLine(type, message, data);
  lg::log_out() << "written by the callback\n";
}

struct SinkRun {
  std::vector<std::string> lines;  // what the callback received
  std::string file;                // what the log file received
};

// The sink on log options with `callback` and a log file, the console off;
// `threads` writes 200 lines from each of two threads in three pieces.
SinkRun runSink(void (*callback)(HighsLogType, const char*, void*),
                bool threads) {
  SinkRun out;
  Received received;
  const char* dir = std::getenv("TMPDIR");
  const std::string path = std::string(dir && *dir ? dir : "/tmp") +
                           "/beers-log-sink-" + std::to_string(getpid()) +
                           ".txt";
  FILE* file = std::fopen(path.c_str(), "w");
  if (!file) return out;
  bool output = true, console = false;
  HighsLogOptions options;
  options.output_flag = &output;
  options.log_to_console = &console;
  options.log_stream = file;
  options.user_log_callback = callback;
  options.user_log_callback_data = &received;
  {
    beers::SolverLogSink sink(options);
    lg::RunLogSinkScope scope(sink);
    lg::log_out() << "first " << 1 << " line\n";
    lg::log_out() << "\033[1mbold\033[0m tail\n";
    if (threads) {
      auto write = [](const char* piece) {
        for (int i = 0; i < 200; ++i)
          lg::log_out() << piece << piece << piece << "\n";
      };
      std::thread a(write, "a"), b(write, "b");
      a.join();
      b.join();
    }
    lg::log_out() << "partial";
    lg::log_out().flush();
  }
  std::fclose(file);
  out.file = readFile(path);
  std::remove(path.c_str());
  out.lines = received.lines;
  return out;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: %s <instance without extension>\n", argv[0]);
    return 2;
  }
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
        "stdout: holds the solver-object log line '" + bare(kHighsLogLine) +
            "'");
  check(logged.log.find(kHighsLogLine) == std::string::npos,
        "stream: holds no solver-object log line '" + bare(kHighsLogLine) +
            "'");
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
        "follow: the log file holds the solver-object log line '" +
            bare(kHighsLogLine) + "'");
  check(follow.out.empty(), "follow: stdout gets nothing");
  const Solve quiet = solveWithStream(argv[1], true, "", true);
  check(quiet.captured, "quiet: stdout was captured");
  check(quiet.status == beers::core::StatusCode::OPTIMAL,
        "quiet: the solve is optimal");
  check(quiet.out.empty(), "quiet: output_flag=false: stdout gets nothing");

  const SinkRun lines = runSink(recordLine, true);
  std::string joined;
  bool whole = lines.lines.size() == 403;
  for (size_t i = 0; i < lines.lines.size(); ++i) {
    joined += lines.lines[i];
    if (i >= 2 && i + 1 < lines.lines.size())
      whole = whole && (lines.lines[i] == "aaa\n" || lines.lines[i] == "bbb\n");
  }
  check(lines.lines.size() >= 3 && lines.lines[0] == "first 1 line\n",
        "sink: the callback gets a line written in pieces as one line");
  check(lines.lines.size() >= 3 && lines.lines[1] == "bold tail\n",
        "sink: the callback gets the line without escape sequences");
  check(whole, "sink: two threads' lines reach the callback whole");
  check(!lines.lines.empty() && lines.lines.back() == "partial",
        "sink: a flush hands on a partial line");
  // Two threads deliver at once, so the file and the callback may order
  // their lines differently: compare the lines as sets.
  std::vector<std::string> in_file, at_callback(lines.lines);
  {
    std::istringstream text(lines.file);
    std::string line;
    while (std::getline(text, line)) in_file.push_back(line);
    for (std::string& l : at_callback)
      if (!l.empty() && l.back() == '\n') l.pop_back();
    std::sort(in_file.begin(), in_file.end());
    std::sort(at_callback.begin(), at_callback.end());
  }
  check(lines.file.size() == joined.size() && in_file == at_callback,
        "sink: the log file gets the same lines");
  check(lines.file.find('\033') == std::string::npos,
        "sink: the log file gets no escape sequence");
  // A callback that throws: the scope ends, and the lines after the throw
  // still arrive (the first line went to the throw).
  const SinkRun thrown = runSink(throwingLine, false);
  check(thrown.lines.size() == 3 && thrown.lines[0] == "(threw)" &&
            thrown.lines[1] == "bold tail\n" && thrown.lines[2] == "partial",
        "sink: after a callback that throws, the scope ends and later "
        "lines still arrive");
  // Two log_file entries: applying the options closes the first file and
  // opens the second, and the run log follows to the second.
  const char* tmp2 = std::getenv("TMPDIR");
  const std::string base2 = std::string(tmp2 && *tmp2 ? tmp2 : "/tmp") +
                            "/beers-log-stream-" + std::to_string(getpid());
  const Solve twice = solveWithStream(argv[1], true, base2 + "-second.log",
                                      false, base2 + "-first.log");
  check(twice.status == beers::core::StatusCode::OPTIMAL,
        "two log files: the solve is optimal");
  for (const char* line : kBeersLines)
    check(twice.log.find(line) != std::string::npos,
          "two log files: the last file holds the line '" + bare(line) + "'");
  check(twice.log.find(kHighsLogLine) != std::string::npos,
        "two log files: the last file holds the solver-object log line");
  const SinkRun reentrant = runSink(reentrantLine, false);
  check(reentrant.lines.size() == 3,
        "sink: a callback that writes through log_out() returns, and its "
        "write does not reach the callback");
  if (beers_test::failures != 0)
    std::fprintf(stderr,
                 "--- stream ---\n%s--- stdout ---\n%s--- stdout (silent) "
                 "---\n%s--- log file (follow) ---\n%s--- stdout (follow) "
                 "---\n%s",
                 logged.log.c_str(), logged.out.c_str(), silent.out.c_str(),
                 follow.log.c_str(), follow.out.c_str());
  return beers_test::failures == 0 ? 0 : 1;
}
