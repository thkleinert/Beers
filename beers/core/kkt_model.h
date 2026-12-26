// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  KKT LP relaxation for LP-LP bilevel problems (no big-M).
///         Complementarity is enforced by branch-and-bound, not by
///         binary indicator variables.  KktModel is the model behind the
///         public problem type KktReformulation (kkt_reformulation.h): the
///         instance, the KKT model and the steps that build it, for the
///         solver, the heuristics (through KktView) and the tests.  This
///         header is internal to the library and not installed.
// -----------------------------------------------------------------------------

#ifndef BEERS_KKT_MODEL_H
#define BEERS_KKT_MODEL_H 1

#include <cstdint>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-parameter"
#include "beers/lp_data/Highs.h"
#pragma clang diagnostic pop

#include <beers/util/feature_controls.h>
#include <beers/data/mip_solver_exit_codes.hpp>
#include <beers/data/instance_data.h>
#include <beers/data/dual_column_facts.hpp>
#include <beers/data/model_ops.h>
#include <beers/data/sparse_matrix.hpp>
#include <beers/data/sparse_vector.hpp>
#include <beers/data/variable_vector.hpp>
#include <beers/core/ll_presolve.h>
#include <beers/core/ul_presolve.h>
#include <beers/core/gated_network_structure.h>
#include <beers/core/sd_exact_row.h>
#include <beers/core/lambda_bound_oracle.hpp>
#include <beers/core/bilevel_greedy.h>
#include <beers/core/kkt_pair.h>
#include <beers/padm/relaxation_mode.h>

namespace beers
{
  namespace util
  {
    class InstanceLoader;      // instance_loader.h
    class ModelBuilder;        // model_builder.h
    struct ModelSanityChecker; // model_sanity_checker.hpp
  }
}

namespace beers
{
  namespace core
  {
    using RelaxationMode = beers::padm_heuristic::RelaxationMode;

    /// What the run's option list said about the tree search, as
    /// apply_run_options() derived it.
    struct TreeScheduling
    {
      /// The list set the option `parallel` itself; it then decides
      /// the tree over bilevel_parallel_tree.
      bool raw_parallel = false;
      /// The run asked for threads = 0, the automatic count; the
      /// `threads` option now holds the count the scheduler will have.
      bool threads_automatic = false;
    };

    /// Applies the run's option list to `highs` after the caller's own
    /// settings (the thread count first), replaces threads = 0 by the
    /// scheduler's actual size, then derives the tree switch from the final
    /// values: `parallel` follows bilevel_parallel_tree at two or
    /// more threads unless the list set `parallel` itself, and a one-thread
    /// run under work budgets keeps `parallel` off.  The KKT model
    /// (configure), the preparation phase and the banner all resolve the
    /// options here, so they cannot disagree.  A setting the options reject
    /// throws std::runtime_error when `strict`, else it is skipped (the
    /// banner path: usage_error() reports it).
    TreeScheduling
    apply_run_options(Highs& highs, const std::vector<OptionSetting>& settings,
                      bool strict);

    struct KktView;

    class KktModel
    {
    public:
      using Self = KktModel;

      using Real            = double;
      using IntValue        = int;
      using Dimension       = int;
      using Count           = int;
      using Index           = int;

      using RealVector     = std::vector<double>;
      using IndexVector    = std::vector<int>;
      using CountVector    = std::vector<int>;

      using SparseMatrix   = beers::util::SparseMatrix;
      using SparseVector   = beers::util::SparseVector;
      using VariableVector = beers::util::VariableVector;

      using InstanceLoader      = beers::util::InstanceLoader;
      using InstanceData        = beers::util::InstanceData;
      using ModelBuilder        = beers::util::ModelBuilder;
      using ModelSanityChecker = beers::util::ModelSanityChecker;

      // A complementarity pair: (primal_col, dual_var_idx).  For constraint and
      // (lb!=0 / ub) complementarities primal_col is an explicit slack column;
      // for the Tier-1 lb==0 case it is the lower-level variable itself.
      using ComplPair = std::pair<Index, Index>;

      // Kind of a complementarity pair and the record of a column-based
      // pair (kkt_pair.h).
      using ComplKind    = core::ComplKind;
      using ComplColPair = core::ComplColPair;

      // The model of the KktReformulation built from the instance files.
      // It admits the relaxation modes KktReformulation::relaxation_refusal
      // admits, and throws a DefaultException with its refusal otherwise,
      // before the instance load.
      KktModel(std::string mps_filename, std::string aux_filename,
               RelaxationMode relaxation_mode = RelaxationMode::LP_LP);

      // The same, from an instance already loaded (KktReformulation's
      // constructor from InstanceData).
      KktModel(InstanceData data,
               RelaxationMode relaxation_mode = RelaxationMode::LP_LP);

      ~KktModel() = default;

      // ---------------------------------------------------------------------
      // Model construction
      // ---------------------------------------------------------------------

      void
      build_model();

      // The bilevel presolve phase on its own, so a caller can print the
      // phase title BEFORE the work rather than after it (log_layout.hpp).
      // Returns a terminal outcome if follower presolve proves infeasibility
      // or its overall deadline expires. Idempotent: build_model calls it
      // too, and a caller that did not
      // announce the phase still gets the reductions.
      BilevelPresolveOutcome
      run_bilevel_presolve(const LLPresolveOptions& options = {});

      // The run's feature controls (feature_controls.h), resolved from the
      // option list before the bilevel presolve: the presolve and the model
      // build run before configure() applies the same list to the KKT
      // model.  Without a call every control is at its default.
      void
      set_feature_controls(const util::FeatureControlFields& features)
      { features_ = features; }
      const util::FeatureControlFields& feature_controls() const
      { return features_; }

      const std::string& presolve_outcome_reason() const
      { return ll_presolve_.outcome_reason(); }

      // The Single-level Reformulation block's content rows: the size of the
      // reformulation as built (with the build's wall time) and the
      // coefficient ranges the solver object would otherwise print in a
      // geometry of its own.  The caller owns the block title.
      void
      print_kkt_model_rows(Real build_secs) const;

      // Memoized structural-fingerprint accessor: gated_network::detect() is
      // not free (scans the LL block), so compute it once per instance.
      const gated_network::Consensus&
      consensus();

      // The facts about the gated-network fingerprint that the binarity
      // source and the capacity links both read (sd_exact::NetworkFacts),
      // memoized like consensus().
      const sd_exact::NetworkFacts&
      network_facts();

      // Register the structural dual-bound sources with the oracle.  Each
      // source answers its own preconditions and scope
      // (DualBoundProvider); nothing is committed here.
      void
      register_dual_bound_sources();

      // Register the sources, then (bilevel_derived_dual_bounds, default
      // on) derive the closed form and commit it to the facts table.
      void
      derive_and_apply_lambda_bounds();

      // ---------------------------------------------------------------------
      // C1.d ABSORPTION AUDIT (BEERS_C1D_ABSORB_STATS=1; off by default, and
      // deliberately a separate sweep rather than a test inside
      // apply_dominated's per-bound loop).
      //
      // C1.d pins mu_j := 0 and relies on the shifted dual
      // lambda_r' = lambda_r + mu_j/a being REPRESENTABLE.  apply_dominated
      // only checks that the witness lambda is not pinned to 0; it does not
      // check that a finite committed ub M_r leaves room for the shift.  That
      // check is unnecessary for every GLOBALLY VALID M_r (a bound that holds
      // at every KKT dual holds at the shifted one, which is itself a KKT
      // dual), so the audit only counts the pins whose witness ub is
      // REPRESENTATIVE-valid -- i.e. supplied by the closed form
      // (lambda_bound_derivation.h, "SOME optimal dual satisfies it") and
      // not undercut by a globally valid source.  For those it also counts
      // the two configurations in which the composition proof fails:
      // lb_j == ub_j (both bound duals may be positive at once, so the
      // absorption bound picks up a mu_lb_j term) and a follower column
      // touched by an LL EQUALITY row (free dual, so the sign argument the
      // closed form's forcing step needs is lost as well).
      // ---------------------------------------------------------------------
      void
      report_c1d_absorption();

      // ---------------------------------------------------------------------
      // bilevel_sd_exact_row (default on): the exact strong-duality rows.
      //
      // The strong-duality row  base(y, lambda, mu) + sum_p lambda_p (C_p x)
      // >= 0  has one product lambda_p * x_j per coupling entry.  A product
      // is linearized exactly, with one column and one McCormick row, when
      //   - x_j is binary, and
      //   - lambda_p has a finite box.
      // The builder does not care where either fact comes from:
      //   - binarity: sd_exact::linking_binarity, a per-column answer
      //     (declared types, or the structural implied-binary argument);
      //   - dual boxes: the model's dual columns as the bilevel presolve and
      //     the build's writers left them, and the sources of the oracle
      //     (DualBoundProvider, LambdaBoundOracle).
      // The rows are built when EVERY product qualifies; a mixed row (the
      // rest linearized as the root block does) is not built, because no
      // instance of the collection has one.  What a mixed row would need
      // beyond this gate: the root block for the linearized rest
      // (Solver, the template install), a narrower meaning of the mark
      // BilevelAnnotations::sd_exact_rows, and pair branching on the
      // rest.
      //
      // The complementarity pairs stay registered in every case: the rows
      // replace the root strong-duality block and nothing else.  At a
      // binary leader point the rows give strong duality, so every point of
      // the model there is complementary and the pairs exclude none.
      // Does nothing when no product would be built.
      // (validity + the capacity cuts: docs/sd_capacity_bound.md; checks:
      //  beers/check/TestSdBound.cpp, TestSdBruteForce.cpp)
      // ---------------------------------------------------------------------
      void
      enable_sd_exact_mode();

      // The box [lo, hi] of follower row dual p: the model column's box,
      // with the upper bound lowered to the oracle's where it has one.
      // The single reader of a dual box, for the exact rows and for the
      // corners of the root strong-duality block.
      std::pair<Real, Real>
      sd_dual_box(Index p, const core::LambdaBoundOracle& oracle) const;

      // The -V line of enable_sd_exact_mode when no source makes every
      // linking column binary: the first such column and why the implied
      // source refused.
      void
      print_sd_exact_binarity_refusal(
          const sd_exact::LinkingBinarity& binarity);

      // Publish the per-link data the LAZY capacity-bound separator needs
      // (SdCapBoundCuts). The static McCormick rows keep the globally
      // valid reachability M; the separator re-derives the sharper
      // phi-aware bound whenever the incumbent improves and adds a stronger
      // row, which is what makes this work WITHOUT knowing an incumbent at
      // build time.
      //
      // bilevel_sd_capacity_bounds=off disables; default on (see below).
      void
      publish_capbound_links();

      // Whether bilevel_sd_exact_row fired for this instance: the exact
      // rows are on the model, and the root strong-duality block is not
      // installed.
      bool sd_exact_rows_present() const { return sd_exact_rows_; }

      // Declare binary the linking columns that the binarity answer marks
      // (declare_binary).  Called by enable_sd_exact_mode() when the rows
      // are built.
      void
      declare_linking_binary(const sd_exact::LinkingBinarity& binarity);

      // Lower-level presolve results (stats printing lives in solver.h,
      // next to report_structure()).
      const LLPresolve& ll_presolve() const { return ll_presolve_; }
      const ULPresolve& ul_presolve() const { return ul_presolve_; }

      // Run the native MIP B&B (complementarity branching inside the MIP
      // solver) with the options configure() set: the time limit is the only
      // one written here.  (The heuristics section of the solving report comes
      // through the heuristic hook, MipHeuristicHook::reportHeuristics.)
      MIPSolverExitCode
      run_mip(Real time_limit);

      Real         mip_obj_val()    const { return ::beers::util::hgs_obj_val(model_); }
      Real         mip_dual_bound() const { return ::beers::util::hgs_mip_dual_bound(model_); }
      int64_t      mip_node_count() const { return ::beers::util::hgs_mip_node_count(model_); }

      Real construction_time() const { return Real(construction_time_); }

      // Publish the preparation wall time (total + named phases) onto the
      // B&B model so BranchAndBound::cleanupSolve folds it into the solving
      // report's Timing block.  Call once, right before run_mip.
      void
      publish_prep_time(Real total,
                        std::vector<std::pair<std::string, Real>> phases);

      // Publish the follower's objective (in the instance's own sense) onto
      // the B&B model, for the log's per-incumbent follower value.
      void publish_follower_objective();

      // ---------------------------------------------------------------------
      // Strategy-value root cuts (family-structural; see strategy_cuts.h).
      //
      // Strict structural detection of the consensus-interdiction (KNP
      // tree-*) family, then a Kelley closure loop on a fresh HPR LP whose
      // separated cuts -- linear minorants of the follower value function,
      // valid at every bilevel-feasible point -- are added to the B&B
      // model.  No-op (one O(nnz) scan) on non-matching instances.
      // Must be called after add_complementarity_pairs() (row indices of
      // the registered pairs must not shift) -- cuts are appended, existing
      // indices are unchanged -- and after configure() (thread scheduler).
      // ---------------------------------------------------------------------
      Count
      add_strategy_value_root_cuts(Real bnb_time_limit, Count threads,
                                   Real wall_cap = kHighsInf);

      // ---------------------------------------------------------------------
      // Follower-policy root cuts (see policy_cuts.h).
      //
      // Registers the cut search as the model's row source for a vacuous
      // strong-duality root block (Highs::setSdVacuousRowSource): the B&B
      // calls it at the root, once, only when the SD root block has a link
      // without an overestimator and so delivers no row.  The search builds
      // a fresh HPR; its cuts -- linear minorants of the follower value
      // function from affine follower rules that are feasible on the whole
      // HPR polyhedron, valid at every bilevel-feasible point -- come back
      // over the original columns and the root maps them into the
      // presolved model.  Not registered with the option off, without
      // follower variables and over the size gates.  This object must
      // outlive the solve.
      // ---------------------------------------------------------------------
      void
      register_follower_policy_root_cuts(Real bnb_time_limit, Count threads);

      // ---------------------------------------------------------------------
      // Strong-duality valid inequality: the root-aggregation template
      // ---------------------------------------------------------------------

      // Base linear form of the SD row:
      //   d_l^T y - b^T lambda + lb^T lambda_lb - ub^T lambda_ub
      // over the KKT model's columns.
      void
      build_sd_base_form(IndexVector& base_idx, RealVector& base_val);

      // Root-aggregation mode (the root SD aggregation, bilevel_sd_root_block):
      // install the mapped SD template as PURE BOOKKEEPING -- no z column,
      // no lin_sd row, no overestimator touches model_.  remapSdTemplate
      // pushes the forms through the affine postsolve map, and
      // SdRootAggregate rebuilds the z-block in PRESOLVED space at the
      // root -- inside a throwaway SIDE aux LP, never the solved model --
      // solves it once warm from the root basis, and pools the
      // dual-aggregated row + regime corners as cuts.
      //
      // The per-link corner data (prepare_sd_corners must have run):
      // expr box = [Cix-, Cix+], u box = [lam-, lam+], and the
      // compl-substituted form
      // z_i = b_i*lambda_i - lambda_i*(D_i y) with the box of D_i y.
      // All boxes are ORIGINAL-space; the mip-side builder recomputes
      // presolved-space boxes and intersects.
      void
      setup_sd_aggregate_root_template();

      // First pass of prepare_sd_corners: max(C_i x) as an INTERVAL bound
      // over the model's committed column box.  Zero LPs.
      //
      // An OBBT sweep (one bound LP per lower-level row over a presolved
      // HPR separation model) measured worse on every axis (nodes, tree
      // time, wall time, completion rate: hard-killed on 140/434 vs 9) and
      // proved an invalid optimum on general30-30-30-20-20-9.  The box
      // bounds are only ever LOOSER than OBBT's, so every facet built from
      // them stays valid.
      void
      first_oes_cix_plus_pass(Index n_ll);

      // Row-wise cache of the coupling matrix C, keyed by lower-level row.
      // Plain model data, not separation state: the overestimators are built
      // from committed column bounds without any separation model at all,
      // and the first version of that path core-dumped on an empty cache.
      // Idempotent -- adding the entries twice would double every coefficient.
      void
      ensure_c_rows();

      // Interval bounds of C_i x over the model's column box, saturating so
      // one unbounded term does not produce a NaN.
      void
      cix_box_bounds(const SparseVector& C_i, Real& lo, Real& hi) const;

      // Fill the four corner arrays ONCE -- the ORIGINAL-space boxes the
      // template stores per link (expr_lb/ub, u_lb/ub), read from the
      // committed column bounds and the lambda oracle.  The coverage gate is
      // NOT decided here: SdRootAggregate decides it at the root, on
      // these boxes intersected with the live presolved ones, after folding
      // every link whose factor box is a single point into the base form.
      void
      prepare_sd_corners();

      // Turns the model's output on or off and applies `settings` in
      // order (strict: a refused setting throws), with the derived thread
      // count and tree switch of apply_run_options: the run's settings as
      // the solver resolved them.
      void
      configure(bool output, const std::vector<OptionSetting>& settings);

      // Opens the run's log file (the last log_file of `settings`) on
      // the model's solver object at the start of a solve, so the run log
      // of the Beers layers reaches it from there on (Solver::solve); the
      // model writes nothing to it before configure() turns its output on,
      // and configure() sets the same file again, which keeps it open.
      void open_log_file(const std::vector<OptionSetting>& settings);

      // Accessors
      const InstanceData& instance_data()  const { return data_; }
      // Structural leader-integrality certificate; the logic lives in
      // core/sd_exact_row.h, this forwarder supplies the consensus cache.
      bool leader_binarization_certified();
      RelaxationMode        relaxation_mode() const { return relaxation_mode_; }
      // Read-only view of the built KKT model (columns, rows, bilevel_
      // pair annotations).  Test-facing: beers/check/TestCutValidity.cpp
      // samples bilevel-feasible points in exactly this column space.
      const Highs& kkt_model() const { return model_; }
      // True iff the KKT model still carries complementarity structure (column
      // or row pairs).  When ll_presolve fully resolves the lower level, ALL
      // pairs are removed and the solver object solves model_ as a plain LP --
      // which emits the LP report, NOT the bilevel "Solving report"; the
      // solver then synthesizes one (see solver.h run_native_bnb).  Query
      // BEFORE run_mip: presolve may clear the pairs during the solve.
      bool model_has_pairs() const;

      // True iff run_mip will solve model_ as a MIP and hence the MIP solver
      // itself prints the bilevel "Solving report": complementarity pairs OR
      // integer columns.  The latter matters for a model that keeps integer
      // columns after the bilevel presolve resolved every pair -- pairs-only
      // detection would classify that as "plain LP" and append a second,
      // contradictory synthesized report after the real one.
      bool model_is_mip() const;

      // The product columns of enable_sd_exact_mode(): col carries
      // (lambda_row - lo) * (1 - x_col) when complemented (positive
      // coupling entry), else (lambda_row - lo) * x_col; [lo, hi] is the
      // dual box the McCormick row was built with.
      struct SdExactProduct
      {
        Index col = -1;
        Index row = -1;
        Index x_col = -1;
        bool complemented = false;
        Real lo = 0;
        Real hi = 0;
      };

      // The read-only view the heuristics work on (KktView below): the
      // instance, the built model, the pair lists and the presolve facts.
      // Valid while this object lives; the scalars in it are copied, so
      // take a view after build_model.
      KktView heuristic_view() const;

      // The two settings the heuristics make on the KKT model: the node
      // query frequency (the MIP core publishes the node LP point at every
      // K-th evaluated open node, 0: never) and the heuristic hook the MIP
      // core calls back through (Highs::setMipHeuristicHook; not owned).
      void set_mip_node_query_frequency(long long k)
      { model_.setMipNodeQueryFrequency(k); }
      void set_mip_heuristic_hook(MipHeuristicHook* hook)
      { model_.setMipHeuristicHook(hook); }

    private:

      // Register complementarity conditions with the MIP solver for native
      // branching. build_model's closing step, and NOT idempotent (it
      // appends), so it has exactly one caller and stays private.
      //  * LL inequality constraints stay inequalities and are registered as
      //    row-based pairs (row_i, lambda_i) -- no slack column is created;
      //    branching forces the row active or fixes lambda_i to zero.
      //  * Variable lower bounds with lb == 0 are registered directly as
      //    (y_j, lambda_lb_j); nonzero lb and upper bounds use an explicit
      //    slack column plus its defining row.
      // All complementarity bound tightening happens inside presolve
      // (Presolver::complementarityBoundTighten); there is no outer presolve.
      void
      add_complementarity_pairs();

      // ---------------------------------------------------------------------
      // The DUAL-SIDE FACTS of the bilevel presolve, derived onto the facts
      // table dual_facts_ (beers/data/dual_column_facts.hpp) BEFORE the
      // dual block exists; ModelBuilder::dual_lower_level then creates the
      // dual columns WITH those boxes.  C1, the closed form and C1.d are
      // facts about the BILEVEL INSTANCE (follower-LP structure), so they
      // are handed to the builder rather than written onto a built model:
      // the front end runs no presolve on the reformulation -- that is
      // Presolver's job.
      //
      // Two invariants own the ordering, and owning them is why this is a
      // function instead of four calls in build_model:
      //
      //  1. EVERY writer here precedes add_complementarity_pairs() -- by
      //     construction, since the columns are created with the final
      //     boxes.  A dual column whose ub lands at <= 1e-8 makes its pair
      //     trivially satisfied, and registration SKIPS it -- the pair is
      //     never created (Delta k).  Committed afterwards the pair would
      //     exist and have to be retired by the MIP-side machinery instead,
      //     which is strictly more work for the same reduction.
      //  2. C1.d is LAST among the writers that can pin a witness lambda
      //     to 0, because its dual-shift certificate needs that witness free
      //     to absorb mu (see apply_dominated).  It reads the witness ub and
      //     its validity class from the table.
      //
      // Each writer is one line in the body, so dropping a source is a
      // one-line change.  C3, the stationarity FBBT, is not a writer here:
      // it runs in Presolver::complementarityBoundTighten.
      //
      // PRIVATE, and not idempotent, deliberately: both exist to own an
      // ordering, so a second call would violate it silently -- in
      // particular apply_dominated DECREMENTS its `found` counters on a
      // refusal, so re-entering it corrupts the C1.d statistics with no
      // diagnostic.  build_model() is the one caller.
      //
      // The consumers are still pre-run -- the SD corners and template
      // facets, and the heuristics' dual spaces, all read these bounds off
      // the built model before Highs::run().  (open items: the backlog in
      // docs/ll_presolve_spec.md, section 8)
      // ---------------------------------------------------------------------
      void
      derive_dual_facts();

      // Publish the follower's FREE duals -- lambda_r of every '=' LL row
      // whose facts lb is -inf -- onto the KKT model
      // (BilevelAnnotations::follower_free_duals), right after
      // dual_lower_level created them.  Presolver commits their finite
      // scratch-FBBT upper bounds before its initial sweep
      // (complFreeDualUbPass).  Bound duals (mu) are never listed: the
      // fixed-side mu of a duality-fixed follower variable must stay free.
      void
      publish_follower_free_duals();

      // Row-wise view of the lower-level D block, keyed by LL row position
      // (0-based below the UL rows).  Shared scaffolding: the consumers used
      // to rebuild this identical vector inline (see also ensure_c_rows()
      // for the C-block analogue).
      std::vector<SparseVector>
      build_d_rows() const;

      // Dense lower-level right-hand side b, keyed like build_d_rows().
      RealVector
      b_of_vector() const;

      bool hpr_model_is_sane();

      // Relaxes the integrality the mode drops (lp-lp: both levels, mip-lp:
      // the follower).
      void relax_all_vars();

      Highs model_;
      // Wall time of the constructor (instance parsing); charged to the
      // "instance load" preparation phase by the solver's timing report.
      double construction_time_ = 0.0;
      // Per-LL-row corner data for the root-aggregation template, read
      // from model_'s committed column box: Cix+/-, lambda-/+ (infinity =
      // absent).
      RealVector vi_cix_plus_, vi_cix_minus_, vi_lam_lo_, vi_lam_hi_;
      InstanceData   data_;
      // Lower-level presolve (spec C1): runs once, in
      // run_bilevel_presolve() (called by the solver before build_model()
      // and again at its top), owns the reduction records/stats consumed by the
      // solver's report and by add_complementarity_pairs' fixed-var query.
      LLPresolve     ll_presolve_;
      ULPresolve     ul_presolve_;
      util::FeatureControlFields features_;  //< see set_feature_controls

      Index first_dual_var_idx_;

      // Column-based (var-bound) pairs, one record each: the VAR_LB pairs
      // in the order of data_.ll_var_with_lb_idxs, then the VAR_UB pairs in
      // the order of data_.ll_var_with_ub_idxs.  A VAR_LB pair's residual is
      // measured from y's lower bound (0 for the common zero-lb case), a
      // VAR_UB pair's from its upper bound.
      std::vector<ComplColPair> compl_col_pairs_;
      // (primal_col, dual_col) of compl_col_pairs_, index for index, built
      // from the records once they are complete.
      std::vector<ComplPair> compl_pairs_;
      std::vector<ComplPair> compl_row_pairs_;  // (row_idx, dual_col) constraint pairs
      std::vector<SparseVector> C_rows_for_primal_var_idxs_;

      // NB on the overestimator families (OE1/OE2/compl C1/C2): they do
      // DIFFERENT jobs -- measured on interKP: OE2 carries the ROOT LEVEL
      // (drop it and the root LP falls to 0, and interKP-500-100-3-1 goes
      // 178 nodes -> 253013), while OE1 carries the COLLAPSE under branching
      // (with lambda_lo = 0 it reads z_p <= Cix_max*lambda_p, so branching
      // lambda_p to 0 forces z_p <= 0).  The regime-corner aggregates in
      // SdRootAggregate keep them apart for exactly this reason.
      bool sd_corners_ready_ = false;       // vi_* filled by prepare_sd_corners

      // Per LL row: the ClosedFormLambdaProvider bound, or -1.  Audit only
      // (the closed-form census in report_c1d_absorption; C1.d decides on
      // dual_facts_' validity stamp instead).
      std::vector<double> closed_form_bound_;
      // The bilevel presolve's per-dual-column facts (LOCAL dual ids; see
      // derive_dual_facts).  Final once build_model has created the dual
      // block from it; NOT updated by later writers on the built model
      // (enable_sd_exact_mode), so read the model, not this,
      // for a column's live box.
      ::beers::util::DualColumnFacts dual_facts_;
      // The single place that answers "tightest certified ub on lambda_r"
      // (lambda_bound_oracle.hpp).  Sources register as they certify.
      core::LambdaBoundOracle lambda_oracle_;
      gated_network::Consensus consensus_;
      bool consensus_computed_ = false;

      // bilevel_sd_exact_row fired for this instance.
      bool sd_exact_rows_ = false;
      sd_exact::NetworkFacts network_facts_;
      bool network_facts_computed_ = false;
      bool bilevel_presolve_done_ = false;
      std::vector<SdExactProduct> sd_exact_products_;

      RelaxationMode relaxation_mode_;


    }; // class KktModel

    // What the heuristics read of the lower-level presolve: the dual ids it
    // pinned and the C1.d commits with their witness rows (LLPresolve has
    // the contracts).
    class LlPresolveView
    {
    public:
      using Index = LLPresolve::Index;

      explicit LlPresolveView(const LLPresolve& presolve)
        : presolve_(&presolve) {}

      const std::vector<Index>& pinned_dual_ids() const
      { return presolve_->pinned_dual_ids(); }
      bool dominated_lb_pinned(Index var_idx) const
      { return presolve_->dominated_lb_pinned(var_idx); }
      bool dominated_ub_pinned(Index var_idx) const
      { return presolve_->dominated_ub_pinned(var_idx); }
      Index dominated_lb_row(Index var_idx) const
      { return presolve_->dominated_lb_row(var_idx); }
      Index dominated_ub_row(Index var_idx) const
      { return presolve_->dominated_ub_row(var_idx); }

    private:
      const LLPresolve* presolve_;
    };

    // What the heuristics read from a KktModel, and nothing they
    // can write: built by KktModel::heuristic_view().
    struct KktView
    {
      using Real      = KktModel::Real;
      using Index     = KktModel::Index;
      using Count     = KktModel::Count;
      using ComplPair = KktModel::ComplPair;

      const KktModel::InstanceData& data;
      const Highs& model;
      Index first_dual_var_idx;
      // column-based (var-bound) pairs, one record each, and their
      // (primal_col, dual_col) index for index
      const std::vector<KktModel::ComplColPair>& compl_col_pairs;
      const std::vector<ComplPair>& compl_pairs;
      // (row_idx, dual_col) constraint pairs
      const std::vector<ComplPair>& compl_row_pairs;
      const LlPresolveView ll_presolve;
      const std::vector<KktModel::SdExactProduct>& sd_exact_products;
      const util::FeatureControlFields& features;

      // The C1.d commits greedy must move its duals onto (see
      // SolverHeuristics::install_greedy); shared with the user heuristics'
      // follower_response service, which builds its own BilevelGreedy.
      std::vector<greedy::BilevelGreedy::DomShift>
      greedy_dom_shift() const;
    };
  } // namespace core
} // namespace beers

#endif // BEERS_KKT_MODEL_H
