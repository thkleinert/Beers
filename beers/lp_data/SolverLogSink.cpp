// -----------------------------------------------------------------------------
/// @file
/// @brief  The run log on the log of a solver object (SolverLogSink.h).
// -----------------------------------------------------------------------------

#include "beers/lp_data/SolverLogSink.h"

#include <algorithm>

#include "io/HighsIO.h"

namespace beers {

  void SolverLogSink::write(const char* text, std::size_t n)
  {
    writeRunLog(log_options_, text, n);
  }

  void writeRunLog(const HighsLogOptions& log_options, const char* text,
                   std::size_t n)
  {
    // In pieces the log callback's buffer holds (kIoBufferSize with its
    // terminating zero); the file and the console get them back to back.
    const std::size_t piece = std::size_t(kIoBufferSize) - 1;
    for (std::size_t at = 0; at < n; at += piece)
      {
        const int len = int(std::min(piece, n - at));
        highsLogUser(log_options, HighsLogType::kInfo, "%.*s", len,
                     text + at);
      }
  }
}  // namespace beers
