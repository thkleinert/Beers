// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

/*
 * The C interface of Beers.
 *
 * It lets a program load libbeers at run time (dlopen, LoadLibrary) and pass
 * an LP-LP bilevel problem from memory, without files and without C++ types:
 * every function has C linkage and takes plain arrays.
 *
 * The problem is
 *
 *     min_{x, y}  c^T (x, y) + offset
 *     s.t.        row_lower <= A (x, y) <= row_upper   (the leader's rows),
 *                 col_lower <= (x, y) <= col_upper,
 *                 y in argmin_{y'} { f^T y' : row_lower <= A (x, y') <= row_upper
 *                                             (the follower's rows),
 *                                             col_lower <= y' <= col_upper },
 *
 * where the follower's columns y and rows are subsets of the model's columns
 * and rows.  Every column is continuous: Beers solves LP-LP problems.  The
 * follower minimizes; its objective has coefficients on its own columns only.
 * The optimistic convention applies.  An infinite bound is +-INFINITY (or any
 * value of magnitude at least 1e20).  A follower row cannot be ranged (both
 * sides finite and different); a ranged leader row loses its lower side (the
 * file input does the same, with a warning).
 *
 * A function returning int returns BEERS_OK or BEERS_ERROR; after an error,
 * beers_get_last_error() says what went wrong.  No exception crosses this
 * interface.
 *
 * Typical use:
 *
 *     BeersProblem* problem = beers_create();
 *     beers_pass_model(problem, ...);
 *     beers_pass_follower(problem, ...);
 *     beers_set_time_limit(problem, 60.);
 *     beers_solve(problem);
 *     if (beers_has_solution(problem)) beers_get_solution(problem, values);
 *     beers_free(problem);
 */

#ifndef BEERS_C_API_H
#define BEERS_C_API_H

#ifdef __cplusplus
extern "C" {
#endif

/* Return codes. */
#define BEERS_OK 0
#define BEERS_ERROR 1

/* Statuses of beers_get_status(): the values of beers::core::StatusCode
 * (beers/core/status_codes.hpp), which documents them. */
#define BEERS_STATUS_NOT_SOLVED 0
#define BEERS_STATUS_OPTIMAL 1
#define BEERS_STATUS_SUBOPTIMAL 2
#define BEERS_STATUS_INFEASIBLE 3
#define BEERS_STATUS_TIME_LIMIT 6
#define BEERS_STATUS_NUMERIC 7
#define BEERS_STATUS_MEMORY_LIMIT 8
#define BEERS_STATUS_SOLUTION_LIMIT 9
#define BEERS_STATUS_OBJECTIVE_TARGET 10
#define BEERS_STATUS_UNBOUNDED_RELAXATION 11
#define BEERS_STATUS_UNBOUNDED 12

typedef struct BeersProblem BeersProblem;

/* The Beers version, e.g. "0.5.3". */
const char* beers_version(void);

/* A new, empty problem; NULL if out of memory.  Free it with beers_free. */
BeersProblem* beers_create(void);

void beers_free(BeersProblem* problem);

/* The whole model: num_col columns, num_row rows, and the matrix A in
 * compressed sparse column form (a_start has num_col + 1 entries, a_start[0]
 * is 0, a_start[num_col] is the number of nonzeros).  Replaces any model and
 * follower passed before. */
int beers_pass_model(BeersProblem* problem, int num_col, int num_row,
                     const double* col_cost, double offset,
                     const double* col_lower, const double* col_upper,
                     const double* row_lower, const double* row_upper,
                     const int* a_start, const int* a_index,
                     const double* a_value);

/* The follower: its columns (indices of the model's columns) with their
 * coefficients in its objective, and its rows (indices of the model's rows).
 * The other columns and rows are the leader's.  Replaces any follower passed
 * before. */
int beers_pass_follower(BeersProblem* problem, int num_follower_col,
                        const int* follower_cols, const double* follower_cost,
                        int num_follower_row, const int* follower_rows);

/* Solver settings; they apply to the next solves.  The time limit of the
 * whole run (the option time_limit; without it the solve has no limit,
 * 1e9 seconds) and the thread count (the option threads; default 1).
 * beers_solve applies these before the options of beers_set_option, so
 * time_limit or threads set by name wins over them. */
int beers_set_time_limit(BeersProblem* problem, double seconds);
int beers_set_threads(BeersProblem* problem, int threads);
/* 1: the solver logs to the console, with the verbose log (the option
 * bilevel_verbose); 0 (the default): it does not.  beers_solve applies this
 * before the options of beers_set_option, so bilevel_verbose set by name
 * wins over it; with output 0 the run log stays silenced, whatever
 * bilevel_verbose says. */
int beers_set_output(BeersProblem* problem, int output);
/* Any option of the underlying solver, by name, as the command line takes
 * it (beers/docs/solver_options.md), a number with a decimal point whatever
 * the program's locale; checked when the problem is solved. */
int beers_set_option(BeersProblem* problem, const char* name,
                     const char* value);

/* Solves the problem.  BEERS_OK means the solver ran: the outcome is in
 * beers_get_status(), which may be a limit or an infeasibility. */
int beers_solve(BeersProblem* problem);

/* The results of the last solve. */
int beers_get_status(const BeersProblem* problem);
/* The value of the best solution found, INFINITY if none. */
double beers_get_objective_value(const BeersProblem* problem);
/* The best bound on the optimal value (-INFINITY if none). */
double beers_get_best_bound(const BeersProblem* problem);
/* 1 if a solution was found (bilevel feasible), 0 otherwise. */
int beers_has_solution(const BeersProblem* problem);
/* The best solution found, num_col values in the order of the model's
 * columns. */
int beers_get_solution(const BeersProblem* problem, double* col_value);

/* The message of the last error, "" if none.  Valid until the next call on
 * the problem. */
const char* beers_get_last_error(const BeersProblem* problem);

#ifdef __cplusplus
}
#endif

#endif /* BEERS_C_API_H */
