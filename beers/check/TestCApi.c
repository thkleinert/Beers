// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

/*
 * The C interface (beers/c_api/beers_c_api.h), compiled as C: a problem
 * passed from memory, solved, solved again after a change, and the errors
 * (a malformed environment setting among them).
 *
 * The problem is Bard's example (Bard, Practical Bilevel Optimization, 1998):
 *
 *     min_{x >= 0} x - 4 y
 *     s.t. y in argmin_{y' >= 0} { y' : -x - y' <= -3, -2 x + y' <= 0,
 *                                       2 x + y' <= 12, 3 x - 2 y' <= 4 }.
 *
 * The follower's response is y(x) = max(3 - x, (3 x - 4) / 2) on [1, 4], so
 * the optimum is -12, at (4, 4).  With the leader row x <= 3.5 and the
 * objective constant 1, it is 1 + 3.5 - 4 * 3.25 = -8.5, at (3.5, 3.25).
 */

#if !defined(_WIN32)
#define _POSIX_C_SOURCE 200112L
#endif

#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#include <beers/c_api/beers_c_api.h>

static int failures = 0;

static void check(int ok, const char* what)
{
  if (!ok) {
    fprintf(stderr, "FAIL: %s\n", what);
    ++failures;
  }
}

static int near(double a, double b) { return fabs(a - b) <= 1e-6 * (1. + fabs(b)); }

int main(void)
{
  /* Columns x, y; rows 0-3 are the follower's, row 4 (x <= 3.5) the leader's. */
  const double cost[] = { 1., -4. };
  const double col_lower[] = { 0., 0. };
  const double col_upper[] = { INFINITY, INFINITY };
  const double row_lower[] = { -INFINITY, -INFINITY, -INFINITY, -INFINITY, -INFINITY };
  const double row_upper[] = { -3., 0., 12., 4., 3.5 };
  const int a_start[] = { 0, 5, 9 };
  const int a_index[] = { 0, 1, 2, 3, 4, 0, 1, 2, 3 };
  const double a_value[] = { -1., -2., 2., 3., 1., -1., 1., 1., -2. };
  const int follower_cols[] = { 1 };
  const double follower_cost[] = { 1. };
  const int follower_rows[] = { 0, 1, 2, 3 };
  double x[2];

  BeersProblem* problem = beers_create();
  check(problem != NULL, "beers_create");
  check(strlen(beers_version()) > 0, "beers_version");
  check(beers_get_status(problem) == BEERS_STATUS_NOT_SOLVED, "status before a solve");
  check(beers_solve(problem) == BEERS_ERROR, "solve without a model");
  check(strlen(beers_get_last_error(problem)) > 0, "error message without a model");

  /* Bard's example: the leader row 4 is left out (4 rows). */
  {
    const int start4[] = { 0, 4, 8 };
    const int index4[] = { 0, 1, 2, 3, 0, 1, 2, 3 };
    const double value4[] = { -1., -2., 2., 3., -1., 1., 1., -2. };
    check(beers_pass_model(problem, 2, 4, cost, 0., col_lower, col_upper, row_lower,
                           row_upper, start4, index4, value4) == BEERS_OK, "pass the model");
  }
  check(beers_pass_follower(problem, 1, follower_cols, follower_cost, 4, follower_rows) == BEERS_OK,
        "pass the follower");
  check(beers_set_time_limit(problem, 60.) == BEERS_OK, "time limit");
  check(beers_solve(problem) == BEERS_OK, beers_get_last_error(problem));
  check(beers_get_status(problem) == BEERS_STATUS_OPTIMAL, "status of Bard's example");
  check(near(beers_get_objective_value(problem), -12.), "objective of Bard's example");
  check(near(beers_get_best_bound(problem), -12.), "bound of Bard's example");
  check(beers_has_solution(problem) == 1, "solution of Bard's example");
  check(beers_get_solution(problem, x) == BEERS_OK && near(x[0], 4.) && near(x[1], 4.),
        "point of Bard's example");

  /* With the leader row x <= 3.5 and the objective constant 1. */
  check(beers_pass_model(problem, 2, 5, cost, 1., col_lower, col_upper, row_lower, row_upper,
                         a_start, a_index, a_value) == BEERS_OK, "pass the second model");
  check(beers_get_status(problem) == BEERS_STATUS_NOT_SOLVED, "a new model clears the results");
  check(beers_pass_follower(problem, 1, follower_cols, follower_cost, 4, follower_rows) == BEERS_OK,
        "pass the follower again");
  check(beers_solve(problem) == BEERS_OK, beers_get_last_error(problem));
  check(beers_get_status(problem) == BEERS_STATUS_OPTIMAL, "status with the leader row");
  check(near(beers_get_objective_value(problem), -8.5), "objective with the leader row");
  check(beers_get_solution(problem, x) == BEERS_OK && near(x[0], 3.5) && near(x[1], 3.25),
        "point with the leader row");

  /* Infeasible: the leader requires x >= 5, where the follower has no feasible point. */
  {
    const double lower5[] = { 5., 0. };
    check(beers_pass_model(problem, 2, 4, cost, 0., lower5, col_upper, row_lower, row_upper,
                           (const int[]){ 0, 4, 8 }, (const int[]){ 0, 1, 2, 3, 0, 1, 2, 3 },
                           (const double[]){ -1., -2., 2., 3., -1., 1., 1., -2. }) == BEERS_OK,
          "pass the infeasible model");
  }
  check(beers_pass_follower(problem, 1, follower_cols, follower_cost, 4, follower_rows) == BEERS_OK,
        "pass the follower of the infeasible model");
  check(beers_solve(problem) == BEERS_OK, beers_get_last_error(problem));
  check(beers_get_status(problem) == BEERS_STATUS_INFEASIBLE, "status of the infeasible model");
  check(beers_has_solution(problem) == 0, "no solution of the infeasible model");
  check(beers_get_solution(problem, x) == BEERS_ERROR, "no point of the infeasible model");

#if !defined(_WIN32)
  /* A malformed environment setting is the solve's error, and the process
     goes on: an LP request dump into a directory that does not exist. */
  setenv("BEERS_LP_DUMP", "/nonexistent-beers-dump-dir,root:1", 1);
  check(beers_solve(problem) == BEERS_ERROR, "a malformed BEERS_LP_DUMP");
  check(strstr(beers_get_last_error(problem), "BEERS_LP_DUMP") != NULL,
        "the error names BEERS_LP_DUMP");
  unsetenv("BEERS_LP_DUMP");
  check(beers_solve(problem) == BEERS_OK, beers_get_last_error(problem));
  check(beers_get_status(problem) == BEERS_STATUS_INFEASIBLE, "solve after the variable was unset");
#endif

  /* The option time_limit set by name wins over beers_set_time_limit (60 s
     above): a limit of 0 stops the solve at once. */
  check(beers_set_option(problem, "time_limit", "0") == BEERS_OK, "time_limit by name");
  check(beers_solve(problem) == BEERS_OK, beers_get_last_error(problem));
  check(beers_get_status(problem) == BEERS_STATUS_TIME_LIMIT,
        "the option time_limit wins over beers_set_time_limit");

  /* A ranged leader row, 1 <= x <= 3.5, is refused. */
  {
    const double lower4[] = { -INFINITY, -INFINITY, -INFINITY, -INFINITY, 1. };
    check(beers_pass_model(problem, 2, 5, cost, 1., col_lower, col_upper, lower4, row_upper,
                           a_start, a_index, a_value) == BEERS_OK, "pass a ranged row");
    check(beers_pass_follower(problem, 1, follower_cols, follower_cost, 4, follower_rows) ==
          BEERS_OK, "pass the follower of the ranged model");
    check(beers_solve(problem) == BEERS_ERROR, "a ranged leader row");
    check(strstr(beers_get_last_error(problem), "ranged row") != NULL,
          "the error names the ranged row");
  }

  /* Errors are reported, not thrown. */
  {
    const int bad_cols[] = { 2 };
    check(beers_pass_follower(problem, 1, bad_cols, follower_cost, 0, NULL) == BEERS_OK,
          "the follower is checked when solving");
    check(beers_solve(problem) == BEERS_ERROR, "a follower column out of range");
    check(strlen(beers_get_last_error(problem)) > 0, "error message of a column out of range");
  }
  check(beers_set_threads(problem, 0) == BEERS_ERROR, "zero threads");
  check(beers_set_time_limit(problem, -1.) == BEERS_ERROR, "negative time limit");

  beers_free(problem);
  beers_free(NULL);

  if (failures == 0) printf("C API: all checks passed\n");
  return failures == 0 ? 0 : 1;
}
