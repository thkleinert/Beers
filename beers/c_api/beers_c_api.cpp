// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The C interface of Beers (beers_c_api.h): an LP-LP bilevel problem
///         passed from memory, as the .mps/.aux pair would give it, through
///         InstanceLoader's in-memory constructor.
// -----------------------------------------------------------------------------

#include <beers/c_api/beers_c_api.h>

#include <algorithm>
#include <cmath>
#include <exception>
#include <iostream>
#include <streambuf>
#include <limits>
#include <memory>
#include <new>
#include <optional>
#include <string>
#include <vector>

#include "beers/lp_data/Highs.h"
#include <beers/core/kkt_model.h>
#include <beers/core/kkt_reformulation.h>
#include <beers/core/solver.h>
#include <beers/data/instance_loader.h>
#include <beers/util/log_layout.hpp>

namespace
{
  constexpr double kInf = std::numeric_limits<double>::infinity();

  // Bounds of magnitude at least 1e20 are infinite, as under the default
  // infinite_bound of the solver object.
  double normalized_bound(double t_value)
  {
    if (t_value >= 1e20) return kInf;
    if (t_value <= -1e20) return -kInf;
    return t_value;
  }
}

namespace
{
  // Discards what is written to it.
  class NullBuffer : public std::streambuf
  {
  protected:
    int overflow(int t_char) override { return t_char; }
    std::streamsize xsputn(const char*, std::streamsize t_n) override { return t_n; }
  };

  // A stream that discards what is written to it.  It is never destroyed:
  // the run log's stream must outlive every solve and the process's exit
  // handlers (beers::util::set_log_stream).
  std::ostream& null_stream()
  {
    static std::ostream* const stream = new std::ostream(new NullBuffer);
    return *stream;
  }

  // Sends the run log of Beers (beers::util::log_out) to the null stream
  // while it lives, then restores the stream that was set before.
  class SilencedLog
  {
  public:
    SilencedLog() : previous_(::beers::util::log_stream_set())
    {
      ::beers::util::set_log_stream(&null_stream());
    }
    ~SilencedLog()
    {
      ::beers::util::set_log_stream(previous_);
    }
    SilencedLog(const SilencedLog&) = delete;
    SilencedLog& operator=(const SilencedLog&) = delete;

  private:
    std::ostream* previous_;
  };
}

struct BeersProblem
{
  // The model, in the form of an .mps file; the names are generated.
  HighsLp lp;
  bool has_model = false;

  // The follower, in the form of an .aux file.
  std::vector<int> follower_cols;
  std::vector<double> follower_cost;
  std::vector<int> follower_rows;

  // Settings.
  double time_limit = kInf;
  int threads = 1;
  bool output = false;
  std::vector<std::pair<std::string, std::string>> options;

  // Results of the last solve.
  int status = BEERS_STATUS_NOT_SOLVED;
  double objective_value = kInf;
  double best_bound = -kInf;
  std::vector<double> solution;

  std::string last_error;
};

namespace
{
  // Runs t_function, turning an exception into BEERS_ERROR and its message.
  template <class F>
  int guarded(BeersProblem* t_problem, F&& t_function)
  {
    if (!t_problem) return BEERS_ERROR;
    t_problem->last_error.clear();
    try
      {
        t_function();
        return BEERS_OK;
      }
    catch (const std::exception& e)
      {
        t_problem->last_error = e.what();
      }
    catch (...)
      {
        t_problem->last_error = "unknown error";
      }
    return BEERS_ERROR;
  }

  void fail(const std::string& t_message)
  {
    throw std::invalid_argument(t_message);
  }

  void clear_results(BeersProblem& t_problem)
  {
    t_problem.status = BEERS_STATUS_NOT_SOLVED;
    t_problem.objective_value = kInf;
    t_problem.best_bound = -kInf;
    t_problem.solution.clear();
  }
}

extern "C"
{

const char* beers_version(void)
{
  return beers::core::Solver::version().c_str();
}

BeersProblem* beers_create(void)
{
  return new (std::nothrow) BeersProblem();
}

void beers_free(BeersProblem* problem)
{
  delete problem;
}

int beers_pass_model(BeersProblem* problem, int num_col, int num_row,
                     const double* col_cost, double offset,
                     const double* col_lower, const double* col_upper,
                     const double* row_lower, const double* row_upper,
                     const int* a_start, const int* a_index,
                     const double* a_value)
{
  return guarded(problem, [&] {
    if (num_col < 0 || num_row < 0) fail("negative number of columns or rows");
    if (num_col > 0 && (!col_cost || !col_lower || !col_upper || !a_start))
      fail("missing column data");
    if (num_row > 0 && (!row_lower || !row_upper)) fail("missing row data");
    const int num_nz = num_col > 0 ? a_start[num_col] : 0;
    if (num_nz > 0 && (!a_index || !a_value)) fail("missing matrix data");
    if (num_col > 0 && a_start[0] != 0) fail("a_start[0] must be 0");
    for (int j = 0; j < num_col; ++j)
      if (a_start[j + 1] < a_start[j]) fail("a_start must be nondecreasing");
    for (int k = 0; k < num_nz; ++k)
      if (a_index[k] < 0 || a_index[k] >= num_row)
        fail("a row index of the matrix is out of range");

    HighsLp lp;
    lp.num_col_ = num_col;
    lp.num_row_ = num_row;
    lp.sense_ = ObjSense::kMinimize;
    lp.offset_ = offset;
    lp.col_cost_.assign(col_cost, col_cost + num_col);
    for (int j = 0; j < num_col; ++j)
      {
        lp.col_lower_.push_back(normalized_bound(col_lower[j]));
        lp.col_upper_.push_back(normalized_bound(col_upper[j]));
        lp.col_names_.push_back("c" + std::to_string(j));
      }
    for (int i = 0; i < num_row; ++i)
      {
        lp.row_lower_.push_back(normalized_bound(row_lower[i]));
        lp.row_upper_.push_back(normalized_bound(row_upper[i]));
        lp.row_names_.push_back("r" + std::to_string(i));
      }
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.num_col_ = num_col;
    lp.a_matrix_.num_row_ = num_row;
    lp.a_matrix_.start_.assign(a_start, a_start + num_col + 1);
    if (num_col == 0) lp.a_matrix_.start_.assign(1, 0);
    lp.a_matrix_.index_.assign(a_index, a_index + num_nz);
    lp.a_matrix_.value_.assign(a_value, a_value + num_nz);
    // Every column is continuous: the instance loader reads the types.
    lp.integrality_.assign(num_col, HighsVarType::kContinuous);

    problem->lp = std::move(lp);
    problem->has_model = true;
    problem->follower_cols.clear();
    problem->follower_cost.clear();
    problem->follower_rows.clear();
    clear_results(*problem);
  });
}

int beers_pass_follower(BeersProblem* problem, int num_follower_col,
                        const int* follower_cols, const double* follower_cost,
                        int num_follower_row, const int* follower_rows)
{
  return guarded(problem, [&] {
    if (num_follower_col < 0 || num_follower_row < 0)
      fail("negative number of follower columns or rows");
    if (num_follower_col > 0 && (!follower_cols || !follower_cost))
      fail("missing follower column data");
    if (num_follower_row > 0 && !follower_rows) fail("missing follower row data");
    problem->follower_cols.assign(follower_cols, follower_cols + num_follower_col);
    problem->follower_cost.assign(follower_cost, follower_cost + num_follower_col);
    problem->follower_rows.assign(follower_rows, follower_rows + num_follower_row);
    clear_results(*problem);
  });
}

int beers_set_time_limit(BeersProblem* problem, double seconds)
{
  return guarded(problem, [&] {
    if (!(seconds >= 0.)) fail("the time limit must be nonnegative");
    problem->time_limit = seconds;
  });
}

int beers_set_threads(BeersProblem* problem, int threads)
{
  return guarded(problem, [&] {
    if (threads < 1) fail("the number of threads must be positive");
    problem->threads = threads;
  });
}

int beers_set_output(BeersProblem* problem, int output)
{
  return guarded(problem, [&] { problem->output = output != 0; });
}

int beers_set_option(BeersProblem* problem, const char* name,
                     const char* value)
{
  return guarded(problem, [&] {
    if (!name || !value) fail("missing option name or value");
    problem->options.emplace_back(name, value);
  });
}

int beers_solve(BeersProblem* problem)
{
  return guarded(problem, [&] {
    clear_results(*problem);
    if (!problem->has_model) fail("no model was passed");

    beers::core::Solver::Options options;
    // Without beers_set_time_limit the solve has no limit, written as 1e9
    // seconds; the option time_limit set by name wins over it (and may be
    // inf, which the solver handles like 1e9).
    const OptionSource dedicated = OptionSource::kDedicated;
    // A setting the options refuse fails the solve: the options remember
    // it, and usage_error() names every one.
    (void)options.setOptionValue(
      "time_limit", std::min(problem->time_limit, 1e9), dedicated);
    (void)options.setOptionValue("threads", HighsInt(problem->threads),
                                 dedicated);
    (void)options.setOptionValue("bilevel_verbose", problem->output,
                                 dedicated);
    if (!problem->output) (void)options.setOptionValue("output_flag", "false");
    for (const auto& [name, value] : problem->options)
      (void)options.setOptionValue(name, value);
    const std::string usage_error = beers::core::Solver::usage_error(options);
    if (!usage_error.empty()) fail(usage_error);

    std::optional<SilencedLog> silenced;
    if (!problem->output) silenced.emplace();

    beers::util::InstanceLoader loader(problem->lp, problem->follower_cols,
                                       problem->follower_cost, 1,
                                       problem->follower_rows);
    beers::core::KktReformulation reformulation(loader.get_instance_data());
    beers::core::Solver solver(reformulation);
    solver.solve(options);

    problem->status = static_cast<int>(solver.status());
    problem->objective_value = solver.incumbent();
    problem->best_bound = solver.best_bound();
    if (!std::isfinite(problem->objective_value)) return;

    // The first columns of the KKT model are the primal columns of the
    // instance, the leader's then the follower's, each in model order
    // (InstanceLoader::get_variable_index_conversion_map).
    const HighsSolution& kkt_solution =
        reformulation.model().kkt_model().getSolution();
    const int num_col = problem->lp.num_col_;
    if (!kkt_solution.value_valid ||
        static_cast<int>(kkt_solution.col_value.size()) < num_col)
      return;
    std::vector<char> is_follower(num_col, 0);
    for (int j : problem->follower_cols) is_follower[j] = 1;
    const int num_leader_col = num_col - static_cast<int>(problem->follower_cols.size());
    int next_leader = 0;
    int next_follower = num_leader_col;
    problem->solution.resize(num_col);
    for (int j = 0; j < num_col; ++j)
      {
        const int kkt_col = is_follower[j] ? next_follower++ : next_leader++;
        problem->solution[j] = kkt_solution.col_value[kkt_col];
      }
  });
}

int beers_get_status(const BeersProblem* problem)
{
  return problem ? problem->status : BEERS_STATUS_NOT_SOLVED;
}

double beers_get_objective_value(const BeersProblem* problem)
{
  return problem ? problem->objective_value : kInf;
}

double beers_get_best_bound(const BeersProblem* problem)
{
  return problem ? problem->best_bound : -kInf;
}

int beers_has_solution(const BeersProblem* problem)
{
  return problem && !problem->solution.empty() ? 1 : 0;
}

int beers_get_solution(const BeersProblem* problem, double* col_value)
{
  if (!problem || !col_value || problem->solution.empty()) return BEERS_ERROR;
  std::copy(problem->solution.begin(), problem->solution.end(), col_value);
  return BEERS_OK;
}

const char* beers_get_last_error(const BeersProblem* problem)
{
  return problem ? problem->last_error.c_str() : "no problem";
}

} // extern "C"
