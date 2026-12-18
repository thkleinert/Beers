// -----------------------------------------------------------------------------
/// @file
/// @brief  The run log of the Beers layers (beers::util::log_out) on the log
///         of a solver object: what its log options say, as the blocks the
///         MIP layer writes through the HiGHS log (output_flag,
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

#include "beers/util/log_layout.hpp"

struct HighsLogOptions;

namespace beers {

  /// Writes a piece of the run log as `log_options` say: nothing without
  /// output_flag, else to std::cout with log_to_console, and to the log
  /// file and the log callbacks through highsLogUser (info text).
  void writeRunLog(const HighsLogOptions& log_options, const char* text,
                   std::size_t n);

  /// The run log on the log of one solver object (writeRunLog).
  class SolverLogSink : public util::RunLogSink
  {
  public:
    explicit SolverLogSink(const HighsLogOptions& log_options)
      : log_options_(log_options)
    {
    }
    void write(const char* text, std::size_t n) override;

  private:
    const HighsLogOptions& log_options_;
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
