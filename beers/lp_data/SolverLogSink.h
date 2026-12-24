// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The run log of the Beers layers (beers::util::log_out) on the log
///         of a solver object: what its log options say, as the blocks the
///         MIP layer writes through the solver object's log (output_flag,
///         log_to_console, log_file, the log callbacks).  A solve entry
///         installs one for its call (Solver::solve, Highs::run,
///         Highs::presolve) with SolverLogScope.
///
///         Language standard: Highs.cpp, a C++11 unit, includes this header,
///         so it must stay valid C++11.
// -----------------------------------------------------------------------------

#ifndef BEERS_LP_DATA_SOLVER_LOG_SINK_H
#define BEERS_LP_DATA_SOLVER_LOG_SINK_H 1

#include <cstddef>
#include <cstdio>

#include "beers/util/log_layout.hpp"
#include "io/HighsIO.h"

namespace beers {

  /// Writes the run log as log options say, read once when it is built
  /// but for the log file, which it reads from the options at each write:
  /// nothing without output_flag; else to std::cout with log_to_console
  /// (styled as written), and to the log file and the log callbacks
  /// (through highsLogUser, as info text) without the terminal's escape
  /// sequences.  The options must outlive the sink.
  class SolverLogSink : public util::RunLogSink
  {
  public:
    explicit SolverLogSink(const HighsLogOptions& log_options);
    /// The same with `output` and `console` in place of the options'
    /// output_flag and log_to_console.
    SolverLogSink(const HighsLogOptions& log_options, bool output,
                  bool console);
    SolverLogSink(const SolverLogSink&) = delete;
    SolverLogSink& operator=(const SolverLogSink&) = delete;
    void write(const char* text, std::size_t n) override;

  private:
    bool output_;
    bool console_;
    bool no_console_ = false;
    // The options' log file, read at each write (never a copy of it).
    FILE* const* log_file_;
    // The options for the callbacks: output_flag is output_, no console,
    // no log file.
    HighsLogOptions callbacks_;
  };

  /// The sink of a solve entry's solver object, installed while the scope
  /// lives unless the entry runs inside another solve (util::RunLogSinkScope).
  class SolverLogScope
  {
  public:
    explicit SolverLogScope(const HighsLogOptions& log_options)
      : sink_(log_options), scope_(sink_)
    {
    }

  private:
    SolverLogSink sink_;
    util::RunLogSinkScope scope_;
  };
}  // namespace beers

#endif  // BEERS_LP_DATA_SOLVER_LOG_SINK_H
