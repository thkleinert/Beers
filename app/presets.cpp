// -----------------------------------------------------------------------------
/// @file
/// @brief  The preset tables for `highs-bilevel --preset <name>` (presets.h).
///
///         Format: one {"KNOB", "value"} entry per line.  Knob semantics are
///         documented in highs/bilevel/docs/solver_options.md, which must
///         list every name used here (ctest hbs_presets_documented).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include "presets.h"

#include <cstdlib>

namespace highs::bilevel::app
{
  const std::vector<Preset>&
  presets()
  {
    static const std::vector<Preset> kPresets = {
      {
        "literature",
        "literature-only setup: PADM heuristics, SD corner rows, "
        "no compl. cuts",
        // Complementarity intersection cuts off (measured faster than root
        // cuts in this setup: litbase-cnone-300 vs litbase-300).
        "none",
        // Pristine upstream HiGHS for every interface LP, so the literature
        // arm measures none of the fork's LP engine work either.
        "highs-upstream",
        {
          // Primal heuristics: root PADM and node PADM only.
          {"HBS_GREEDY",               "0"},
          {"HBS_ROUND",                "0"},
          {"HBS_DVS",                  "0"},
          {"HBS_DVS_ROOTLP",           "0"},
          {"HBS_DVS_NOPOINT",          "0"},
          {"HBS_CLNS",                 "0"},
          {"HBS_ROOT_OVERLAY",         "0"},
          {"HBS_PADM_LANES",           "0"},
          // Root probing, pair propagation, reduced-cost tightening.
          {"HIGHS_COMPL_PROBE",        "0"},
          {"HIGHS_COMPL_PROP",         "0"},
          {"HIGHS_COMPL_REDCOST",      "0"},
          {"HBS_PROBE_REDCOST",        "0"},
          // Lambda machinery in the tree.
          {"HBS_LAMBDA_CLEANUP",       "0"},
          {"HBS_LAMBDA_PROBE",         "0"},
          // Strong duality: corner rows only (no EF row, no exact SD row).
          {"HBS_SD_EXACT",             "0"},
          {"HBS_SD_AGGREGATE_EF",      "0"},
          // Family-specific cuts.
          {"HBS_STRATEGY_CUTS",        "0"},
          // Restarts.
          {"HBS_PAIR_RESTART",         "0"},
        },
      },
      {
        "legacy-search",
        "search policy of the pre-pin integration (237ecd43d); the LP "
        "engine is left alone",
        // Cut mode and LP backend untouched: this preset fixes the search
        // policy only, so `--preset legacy-search` with and without
        // HBS_PIN_NODE_LP=0 is an engine-only comparison, and with
        // HBS_PIN_NODE_LP=0 against the defaults a policy-only one.
        "",
        "",
        {
          // Branching point: the LP vertex (face canonicalization off).
          {"HBS_FACE_CANON",                 "0"},
          // Lambda cleanup: uniform objective weights, no shared pair
          // values (the latter is trajectory-neutral; cost only).
          {"HBS_LAMBDA_CLEANUP_NONCAND_W",   "1"},
          {"HBS_LAMBDA_CLEANUP_SHARE_PV",    "0"},
          // No back-off after futile cleanup calls (R31).
          {"HBS_LAMBDA_CLEANUP_BACKOFF",     "0"},
          // No vertex tie-break in the cleanup weights / rerank (R52;
          // default off, listed for a later default flip).
          {"HBS_LAMBDA_CLEANUP_TIEBREAK",    "0"},
          // Root intersection cuts: no density rule.
          {"HBS_CUT_DENSE_BUDGET",           "-1"},
          // Lambda-side node probing: old deep-gate share, no survivor skip.
          {"HBS_LAMBDA_PROBE_DEEP_SHARE",    "0.05"},
          {"HBS_LAMBDA_PROBE_SURVIVOR_SKIP", "0"},
          // Propagation queue: capacity thresholds recomputed on every
          // dequeue (R43; default off, listed for a later default flip).
          {"HBS_PROP_ROW_STALE_CAP",         "0"},
          // Root complementarity probe on the engine route: no decision-
          // value gate, no converged-miss cap-out (native passes have
          // neither; the route's checkpoint mechanics stay).
          {"HBS_PROBE_VALUE_GATE",           "0"},
          {"HBS_PROBE_CAPOUT_MISSRUN",       "0"},
          // PADM block work: factor work only (PR #34 measure).
          {"HBS_PADM_TICKS_PER_NZ",          "0"},
          // Native dual simplex: no proof-noise verification, no
          // same-state skip of the exact objective-bound check.
          {"HBS_EKK_PROOF_BASIC_NOISE",      "0"},
          {"HBS_EKK_OBJBOUND_SAMESTATE",     "0"},
        },
      },
    };
    return kPresets;
  }

  const Preset*
  find_preset(const std::string& name)
  {
    for (const Preset& p : presets())
      if (name == p.name) return &p;
    return nullptr;
  }

  std::vector<std::string>
  apply_preset_knobs(const Preset& preset)
  {
    std::vector<std::string> kept;
    for (const PresetKnob& k : preset.knobs)
      {
        if (std::getenv(k.name))
          kept.push_back(k.name);
        else
          setenv(k.name, k.value, 0);
      }
    return kept;
  }
} // namespace highs::bilevel::app
