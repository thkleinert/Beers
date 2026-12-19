/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HPresolve written for Beers: the strong-duality template veto on
// merges of parallel columns.
#include "beers/presolve/HPresolve.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <functional>
#include <limits>
#include <unordered_map>
#include <unordered_set>

#include "../extern/pdqsort/pdqsort.h"
#include "beers/lp_data/Highs.h"
#include "beers/util/env_flag.hpp"
#include "beers/bnb/SdRootAggregate.h"
#include "io/HighsIO.h"
#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsSolution.h"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsImplications.h"
#include "beers/bnb/HighsMipSolverData.h"
#include "mip/HighsObjectiveFunction.h"
#include "mip/MipTimer.h"
#include "beers/presolve/HighsPostsolveStack.h"
#include "util/HFactor.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"
#include "util/HighsLinearSumBounds.h"
#include "util/HighsMemoryAllocation.h"
#include "util/HighsSplay.h"
#include "util/HighsUtils.h"
#include "beers/presolve/PresolveTiming.h"
#include "beers/presolve/PresolveMembers.h"

using namespace beers::bnb;

namespace presolve {

void HPresolve::ensureSdTplVetoIndex() {
  // Lazy build (first merge candidate OR first transformColumn): index the
  // ORIGINAL template forms (base + every link's expr/expr2) per original
  // column, and the multiplier columns per link.  The veto mirrors EXACTLY
  // the conditions remapSdTemplate's rescue paths verify (transformForm's
  // pair rewrite and the item-3 link merge), so veto and rescue always
  // agree.
  if (sdTplVetoBuilt) return;
  sdTplVetoBuilt = true;
  sdTplVetoActive = false;
  const HighsLp* orig = mipsolver ? mipsolver->orig_model_ : nullptr;
  if (orig != nullptr) {
    const HighsLp::SdTemplate& t = orig->bilevel_.sd_template;
    // PROTECTION POLICY, a cost decision and not a gate: the veto forgoes
    // reductions and buys only remappability, so it is spent only where
    // the template's stored boxes already prove the block derivable
    // (sdTemplateCoveredOnStoredBoxes).  An unprotected template is still
    // installed, and still reaches the root whenever presolve happens to
    // leave it mappable (6 of the 45 such espresso templates got a root
    // block that way).
    if (t.aggregate_root && !t.links.empty() &&
        sdTemplateCoveredOnStoredBoxes(t)) {
      sdTplVetoActive = true;
      HighsInt form = 0;
      // The original template's forms are built from model rows, so their
      // double-double link coefficients are doubles.
      auto addForm = [&](const std::vector<HighsInt>& idx,
                         const std::vector<HighsCDouble>& val) {
        for (size_t k = 0; k < idx.size(); ++k)
          if (double(val[k]) != 0.0)
            sdTplCoef[idx[k]][form] += double(val[k]);
        ++form;
      };
      addForm(t.base_index, std::vector<HighsCDouble>(t.base_value.begin(),
                                                      t.base_value.end()));
      for (size_t li = 0; li < t.links.size(); ++li) {
        addForm(t.links[li].expr_index, t.links[li].expr_value);
        addForm(t.links[li].expr2_index, t.links[li].expr2_value);
        sdTplUcolLink.emplace(t.links[li].u_col, (HighsInt)li);
      }
    }
  }
}

bool HPresolve::sdTemplateVetoesMerge(
    const HighsPostsolveStack& postsolve_stack, HighsInt col,
    HighsInt duplicateCol, double colScale) {
  ensureSdTplVetoIndex();
  if (!sdTplVetoActive) return false;
  const HighsInt oc = postsolve_stack.getOrigColIndex(col);
  const HighsInt od = postsolve_stack.getOrigColIndex(duplicateCol);
  auto ic = sdTplCoef.find(oc);
  auto id = sdTplCoef.find(od);
  const bool c_u = sdTplUcolLink.count(oc) > 0;
  const bool d_u = sdTplUcolLink.count(od) > 0;
  const bool c_sup = ic != sdTplCoef.end() || c_u;
  const bool d_sup = id != sdTplCoef.end() || d_u;
  if (!c_sup && !d_sup) return false;  // pair foreign to the template
  // b == colScale * a exactly: the remap composes the merged forms only on
  // exact proportionality, so a merge it cannot use is vetoed here.
  auto exactlyScaled = [colScale](double a, double b) {
    HighsCDouble d = HighsCDouble(a) * colScale - b;
    d.renormalize();
    return double(d) == 0.0;
  };
  // CHAIN rule: the pairwise rewrite captures the merged variable's own
  // recovery at merge time; a SECOND merge on the surviving slot poisons
  // that capture (dup-chained-merge), and no pairwise identity rescues a
  // chain -- veto.
  if (sdTplMergedSurvivor.count(oc) || sdTplMergedSurvivor.count(od)) {
    return true;
  }
  // PRE-MERGE TRANSFORM rule (review finding C1): a member that a
  // transformColumn already scaled/shifted makes the pair unrescuable --
  // the rewrite's captured merged variable would live in transformed
  // space while the substitution uses original-space coefficients.
  // Mirrors the map builder's z_ok invalidation exactly.
  if (sdTplTransformedCol.count(oc) || sdTplTransformedCol.count(od)) {
    return true;
  }
  // FORM proportionality: every form containing either member must contain
  // both with  c_od == colScale * c_oc  exactly (as the rewrite checks it;
  // an absent member counts as coefficient 0 and fails against a nonzero
  // partner).
  {
    auto coefOf = [&](decltype(ic) it, HighsInt f) -> double {
      if (it == sdTplCoef.end()) return 0.0;
      auto fit = it->second.find(f);
      return fit == it->second.end() ? 0.0 : fit->second;
    };
    std::set<HighsInt> forms;
    if (ic != sdTplCoef.end())
      for (const auto& t : ic->second) forms.insert(t.first);
    if (id != sdTplCoef.end())
      for (const auto& t : id->second) forms.insert(t.first);
    for (HighsInt f : forms) {
      const double a = coefOf(ic, f);
      const double b = coefOf(id, f);
      if (!exactlyScaled(a, b)) {
        return true;
      }
    }
  }
  // MULTIPLIER columns: a lambda merged with a non-lambda is unrecoverable
  // (the pair rewrite works on forms, not on the multiplier slot); two
  // lambdas merge into one link only when the links' expr forms close the
  // item-3 algebra  C_od-link == colScale * C_oc-link.
  if (c_u != d_u) {
    return true;
  }
  if (c_u && d_u) {
    const HighsLp::SdTemplate& t =
        mipsolver->orig_model_->bilevel_.sd_template;
    const HighsLp::SdLink& lp_ = t.links[sdTplUcolLink[oc]];
    const HighsLp::SdLink& lq_ = t.links[sdTplUcolLink[od]];
    std::map<HighsInt, double> r1, r2;
    for (size_t k = 0; k < lp_.expr_index.size(); ++k)
      r1[lp_.expr_index[k]] += double(lp_.expr_value[k]);
    for (size_t k = 0; k < lq_.expr_index.size(); ++k)
      r2[lq_.expr_index[k]] += double(lq_.expr_value[k]);
    bool prop = true;
    for (const auto& kv1 : r1) {
      const HighsInt c = kv1.first;
      const double a1 = kv1.second;
      auto it2 = r2.find(c);
      const double a2 = it2 == r2.end() ? 0.0 : it2->second;
      if (!exactlyScaled(a1, a2)) {
        prop = false;
        break;
      }
    }
    if (prop)
      for (const auto& kv2 : r2) {
        const HighsInt c = kv2.first;
        const double a2 = kv2.second;
        if (r1.count(c)) continue;
        if (a2 != 0.0) {
          prop = false;
          break;
        }
      }
    if (!prop) {
      return true;
    }
  }
  // Allowed: the rescue paths can handle it.  Remember the SURVIVOR so a
  // later chain-forming merge on this slot is vetoed.  (Conservative if the
  // postsolve record ends up not being pushed -- vetoing more is sound.)
  sdTplMergedSurvivor.insert(oc);
  return false;
}

}  // namespace presolve
