// -----------------------------------------------------------------------------
/// @file
/// @brief  The run log on the log of a solver object (SolverLogSink.h).
// -----------------------------------------------------------------------------

#include "beers/lp_data/SolverLogSink.h"

#include <algorithm>
#include <iostream>

#include "io/HighsIO.h"

namespace beers {

  void SolverLogSink::write(const char* text, std::size_t n)
  {
    writeRunLog(log_options_, text, n);
  }

  void writeRunLog(const HighsLogOptions& log_options, const char* text,
                   std::size_t n)
  {
    if (!*log_options.output_flag) return;
    // The console part goes to std::cout, where the run log goes without a
    // solver object (and where a host program that swaps std::cout's buffer
    // finds it); stdout gets the same bytes in the same order.
    if (*log_options.log_to_console)
      std::cout.write(text, std::streamsize(n));
    // The log file and the callbacks through the HiGHS log, in pieces the
    // log callback's buffer holds (kIoBufferSize with its terminating
    // zero); the file gets them back to back.
    HighsLogOptions rest = log_options;
    bool no_console = false;
    rest.log_to_console = &no_console;
    const std::size_t piece = std::size_t(kIoBufferSize) - 1;
    for (std::size_t at = 0; at < n; at += piece)
      {
        const int len = int(std::min(piece, n - at));
        highsLogUser(rest, HighsLogType::kInfo, "%.*s", len, text + at);
      }
  }
}  // namespace beers
