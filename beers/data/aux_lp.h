// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The bilevel layer's auxiliary LPs, each on its own solver object
///         (BeersObjectLp, beers/lp_iface/): the preset every auxiliary LP
///         is built with, and the few model edits and result reads the
///         sites share, including, for the auxiliary LPs, the thread swap
///         and the status mapping.
///
///         The edit helpers mirror the hgs_* model operations of
///         model_ops.h one to one (they reach the very same Highs
///         calls), which keeps a migrated site bitwise neutral.
///
///         The owners of the auxiliary LPs, their set-up and the hints
///         of their solves are beers/lp_iface/AuxLpOwner.h.
///
///         Design: beers/docs/simplex_interface.md, "LPs on their solver
///         objects".
// -----------------------------------------------------------------------------

#ifndef BEERS_DATA_AUX_LP_H
#define BEERS_DATA_AUX_LP_H 1

#include <memory>
#include <vector>

#include "beers/lp_iface/AuxLpOwner.h"
#include "beers/lp_iface/BeersObjectLp.h"

#include <beers/data/mip_solver_exit_codes.hpp>

class Highs;
class HighsLp;
namespace beers { namespace core { struct FeatureControlFields; } }

namespace beers
{
  namespace util
  {
    // Thread policy of an auxiliary LP whose preamble wrote `threads`.
    //
    //  threads == 1  LpThreads::kSerial: one thread, on the calling thread
    //                (the former hgs_optimize swap: on a thread whose
    //                scheduler has more threads it ran serially there).
    //  otherwise     LpThreads::kFixed with num_threads = threads (0 = the
    //                LP's automatic count): the setup-time LPs on the
    //                main thread, whose first solve may create that thread's
    //                scheduler and must create it at the run's size.
    void aux_lp_threads(LpSettings& settings, int threads);

    // The auxiliary-LP preset: log output (off unless `output`), presolve off
    // (or left at the LP's default), the thread policy above.  Solves
    // start warm from whatever basis the instance holds.
    LpSettings aux_lp_settings(int threads, bool presolve_off,
                               bool output = false);

    // A configured LP on its own solver object (no routes), or nullptr when
    // configure() fails.  It also gets log_to_console = output and the
    // auxiliary clock (BeersLpWorkClock::kAuxiliary: effort() also counts
    // scans, presolve, postsolve and loads).
    std::unique_ptr<BeersObjectLp> make_aux_lp(const LpSettings& settings);

    // make_aux_lp for an LP of `owner` in a solve whose feature controls
    // are `controls`: with the node-LP engine selected,
    // the instance takes the engine's routes (same preset, same work
    // clock), and every solve of it carries aux_lp_hints.  Otherwise
    // make_aux_lp(settings).
    std::unique_ptr<BeersObjectLp> make_aux_lp(
        const LpSettings& settings,
        const ::beers::util::FeatureControlFields& controls,
        AuxLpOwner owner);
    // An unconfigured LP of `owner`, set up by set_up_owned_lp
    // (AuxLpOwner.h).
    std::unique_ptr<BeersObjectLp> make_owned_lp(
        const ::beers::util::FeatureControlFields& controls,
        AuxLpOwner owner);
    // The same with the feature controls of `host`'s options.
    std::unique_ptr<BeersObjectLp> make_aux_lp(const LpSettings& settings,
                                               const Highs& host,
                                               AuxLpOwner owner);
    // A model built in a solver object, as an LP on its own solver
    // object: the options and the LP of `source` (continuous; its solver
    // state is not carried), whose effort() and request work limits count
    // on `work`.  nullptr when the options or the load fail.  A PADM block
    // (work kBlock) with the node-LP engine and bilevel_node_lp_padm_blocks
    // on in the source's options takes the engine's routes (tally class
    // `padm block`), and every solve of it carries aux_lp_hints.
    std::unique_ptr<BeersObjectLp> make_lp_from(const Highs& source,
                                                BeersLpWorkClock work);
    // The same with `model` (continuous) in place of the source's LP.
    std::unique_ptr<BeersObjectLp> make_lp_from(const Highs& source,
                                                const HighsLp& model,
                                                BeersLpWorkClock work);

    // Load a HighsLp (BeersObjectLp::loadLp).  kError (LP untouched) for a
    // non-continuous integrality_ or invalid bounds.
    LpReturn aux_lp_load(BeersObjectLp& lp, const HighsLp& model);
    LpReturn aux_lp_load(BeersObjectLp& lp, HighsLp&& model);

    // ---- model edits (hgs_* mirrors; kError throws like hgs_check) -------
    // hgs_add_var: one column without entries.
    void aux_lp_add_var(BeersObjectLp& lp, double lb, double ub,
                        double obj);
    // hgs_add_vars: `num` columns without entries, zero cost.
    void aux_lp_add_vars(BeersObjectLp& lp, int num,
                         const std::vector<double>& lbs,
                         const std::vector<double>& ubs);
    // hgs_add_constr: one row of sense '<', '>' or '=' with right-hand side
    // `rhs`.
    void aux_lp_add_constr(BeersObjectLp& lp, int numnz, const int* idx,
                           const double* val, char sense, double rhs);
    // hgs_add_constrs: `num` rows, CSR (`starts` has num entries).
    void aux_lp_add_constrs(BeersObjectLp& lp, int num, int numnz,
                            const std::vector<int>& starts,
                            const std::vector<int>& idx,
                            const std::vector<double>& val,
                            const std::vector<char>& senses,
                            const std::vector<double>& rhs);
    // hgs_lb / hgs_ub setters: one bound, the other kept (two separate
    // edits when both move, as before).
    void aux_lp_set_lb(BeersObjectLp& lp, int col, double value);
    void aux_lp_set_ub(BeersObjectLp& lp, int col, double value);
    // hgs_constr_sense / hgs_rhs: the (sense, rhs) reconstruction from the
    // row bounds; a free row throws.
    char aux_lp_constr_sense(const BeersObjectLp& lp, int row);
    void aux_lp_set_rhs(BeersObjectLp& lp, int row, double rhs);
    // Both bounds of rows [0, lower.size()) in one edit.
    void aux_lp_set_row_bounds(BeersObjectLp& lp,
                               const std::vector<double>& lower,
                               const std::vector<double>& upper);
    // hgs_obj_coeffs: costs of columns [0, min(n, numCols())).
    void aux_lp_set_costs(BeersObjectLp& lp,
                          const std::vector<double>& cost);

    // ---- results ----------------------------------------------------------
    // hgs_x: column value of the last solve; out of range throws.
    double aux_lp_x(const BeersObjectLp& lp, int col);
    // hgs_status for an LP outcome of `lp`.  A work stop or interrupt is
    // TIME_LIMIT.  A failed solve is NUMERIC, which the sites handle as
    // "not optimal" -- but not silently: the first failed solve of each
    // instance prints the LP's native status on stderr, tagged `site`.
    MIPSolverExitCode aux_lp_exit_code(const BeersObjectLp& lp,
                                       const LpSolveResult& result,
                                       const char* site);

    // A wall budget over the life of one persistent LP: what an absolute
    // time_limit written on such an instance means, since its run
    // clock accumulates over every solve.  limit() is the per-solve limit
    // that leaves the same total (kLpInf when the budget is infinite);
    // charge() adds a solve's seconds.
    class AuxLpLifetimeBudget
    {
    public:
      explicit AuxLpLifetimeBudget(double budget = kLpInf)
        : budget_(budget) {}
      void reset(double budget) { budget_ = budget; used_ = 0.0; }
      double limit() const;
      void charge(const LpSolveResult& result) { used_ += result.seconds; }
      double used() const { return used_; }

    private:
      double budget_;
      double used_ = 0.0;
    };
  } // namespace util
} // namespace beers

#endif // BEERS_DATA_AUX_LP_H
