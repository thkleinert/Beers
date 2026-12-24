// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The run log on the log of a solver object (SolverLogSink.h).
// -----------------------------------------------------------------------------

#include "beers/lp_data/SolverLogSink.h"

#include <algorithm>
#include <cstdio>
#include <iostream>
#include <string>

namespace beers {

  namespace solver_log_sink {
    // `text` without the escape sequences of the terminal styling
    // (ESC '[' parameters, then a final byte from '@' to '~').
    std::string plainText(const char* text, std::size_t n)
    {
      std::string out;
      out.reserve(n);
      for (std::size_t i = 0; i < n; ++i)
        {
          if (text[i] == '\033' && i + 1 < n && text[i + 1] == '[')
            {
              std::size_t j = i + 2;
              while (j < n && !(text[j] >= '@' && text[j] <= '~')) ++j;
              i = j;
              continue;
            }
          out += text[i];
        }
      return out;
    }
  }  // namespace solver_log_sink

  SolverLogSink::SolverLogSink(const HighsLogOptions& log_options)
    : SolverLogSink(log_options, *log_options.output_flag,
                    *log_options.log_to_console)
  {
  }

  SolverLogSink::SolverLogSink(const HighsLogOptions& log_options,
                               bool output, bool console)
    : output_(output), console_(console), log_file_(&log_options.log_stream),
      callbacks_(log_options)
  {
    callbacks_.output_flag = &output_;
    callbacks_.log_to_console = &no_console_;
    callbacks_.log_stream = nullptr;
  }

  void SolverLogSink::write(const char* text, std::size_t n)
  {
    if (!output_) return;
    // The console part goes to std::cout, where the run log goes without a
    // solver object (and where a host program that swaps std::cout's
    // buffer finds it); stdout gets the same bytes in the same order.
    if (console_) std::cout.write(text, std::streamsize(n));
    // The log file as the options hold it now: applying the options
    // (KktModel::configure) closes and reopens it when the name changes,
    // so the sink never keeps a stream of its own.
    FILE* const file = *log_file_;
    const bool to_file = file && file != stdout;
    const bool callback =
        callbacks_.user_log_callback ||
        (callbacks_.user_callback && callbacks_.user_callback_active);
    if (!to_file && !callback) return;
    const std::string plain = solver_log_sink::plainText(text, n);
    if (to_file)
      {
        std::fwrite(plain.data(), 1, plain.size(), file);
        std::fflush(file);
      }
    if (!callback) return;
    // In pieces the log callback's buffer holds (kIoBufferSize with its
    // terminating zero).
    const std::size_t piece = std::size_t(kIoBufferSize) - 1;
    for (std::size_t at = 0; at < plain.size(); at += piece)
      {
        const int len = int(std::min(piece, plain.size() - at));
        highsLogUser(callbacks_, HighsLogType::kInfo, "%.*s", len,
                     plain.data() + at);
      }
  }
}  // namespace beers
