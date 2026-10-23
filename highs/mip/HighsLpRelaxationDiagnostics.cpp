/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsLpRelaxationDiagnostics.cpp
 * @brief Opt-in diagnostics of HighsLpRelaxation that deliberately compare
 * the node LP with a separate native HiGHS solve.  Kept apart from the
 * production solve path: nothing here runs unless its environment switch
 * is set, and nothing here feeds back into the search.
 *
 * S2 vertex study (HBS_S2_SHADOW=<path>): after an Optimal pair-tree solve
 * the same LP is re-solved from the same start basis by a fresh raw Highs
 * with the node LP's HiGHS options, and both vertices' statistics are
 * logged.  LPIFACE-HATCH(s2-shadow): opt-in native-comparison diagnostic,
 * reads the HiGHS backend's options through HighsLpBackend::highs() (const,
 * no mutation); other backends skip it.
 */
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>

#include "Highs.h"
#include "lp_iface/HighsLpBackend.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"

void HighsLpRelaxation::s2ShadowSolve(const LpBasis& start) {
  ++s2_seq;
  static FILE* f = std::fopen(std::getenv("HBS_S2_SHADOW"), "w");
  if (!f) return;
  const LpSolveResult& r = lpsolver->lastResult();
  if (r.status != LpStatus::kOptimal || !lpsolver->primalValuesValid() ||
      !lpsolver->dualValuesValid() || !lpsolver->basisValid())
    return;
  const HighsLpBackend* be = HighsLpBackend::from(
      static_cast<const LpSolverInterface*>(lpsolver.get()));
  if (!be) return;
  HighsLp lp;
  exportLp(lp);
  Highs h;
  h.passOptions(be->highs().getOptions());
  h.setOptionValue("output_flag", false);
  h.setOptionValue("presolve", "off");
  h.setOptionValue("solver", "simplex");
  h.setOptionValue("time_limit", kHighsInf);
  h.setOptionValue("objective_bound", kHighsInf);
  if (h.passModel(lp) == HighsStatus::kError) return;
  HighsBasis hb;
  HighsLpBackend::toHighsBasis(start, hb);
  hb.scattered_dual_edge_weight.clear();
  hb.dse_generation = -1;
  if (h.setBasis(hb) == HighsStatus::kError) return;
  h.run();
  const HighsInt ncol = lpsolver->numCols(), nrow = lpsolver->numRows();
  if (h.getModelStatus() != HighsModelStatus::kOptimal) {
    std::fprintf(f, "%lld shadow_status=%d\n", s2_seq, (int)h.getModelStatus());
    std::fflush(f);
    return;
  }
  const HighsSolution& hs = h.getSolution();
  const HighsBasis& hbo = h.getBasis();
  const double feastol = mipsolver.mipdata_->feastol;
  const auto& pairs = mipsolver.model_->bilevel_.pairs;
  const auto& row_pairs = mipsolver.model_->bilevel_.row_pairs;
  std::vector<char> is_lam(ncol, 0);
  for (const auto& p : pairs)
    if (p.second >= 0 && p.second < ncol) is_lam[p.second] = 1;
  for (const auto& p : row_pairs)
    if (p.second >= 0 && p.second < ncol) is_lam[p.second] = 1;
  const ModelView m = getModelView();
  struct St { int viol = 0, nl = 0, nbl = 0, nbl0 = 0, degb = 0, dd = 0, arg = -1; double suml = 0, best = -1; };
  auto stats = [&](const std::vector<double>& x, const std::vector<double>& rv,
                   const std::vector<double>& cd, const std::vector<double>& rd,
                   const std::function<int(HighsInt)>& colst,
                   const std::function<int(HighsInt)>& rowst) {
    St s;
    std::vector<double> act(mipsolver.numRow(), 0.0);
    for (HighsInt i = 0; i < nrow && i < (HighsInt)lprows.size(); ++i)
      if (lprows[i].origin == LpRow::Origin::kModel &&
          lprows[i].index < (HighsInt)act.size())
        act[lprows[i].index] = rv[i];
    int id = 0;
    auto census = [&](double sv, double lv, HighsInt lc) {
      sv = std::fabs(sv); lv = std::fabs(lv);
      s.viol += std::min(sv, lv) > feastol;
      s.nl += lv > feastol;
      s.suml += lv;
      if (colst(lc) == 1) { ++s.nbl; s.nbl0 += lv <= 1e-9; }
      if (std::min(sv, lv) > feastol && sv * lv > s.best) { s.best = sv * lv; s.arg = id; }
      ++id;
    };
    for (const auto& p : pairs)
      if (p.first >= 0 && p.first < ncol && p.second >= 0 && p.second < ncol)
        census(p.at_upper ? p.bound_val - x[p.first] : x[p.first] - p.bound_val, x[p.second], p.second);
      else ++id;
    for (const auto& p : row_pairs)
      if (p.first >= 0 && p.first < (HighsInt)act.size() && p.second >= 0 && p.second < ncol)
        census(p.at_upper ? p.bound_val - act[p.first] : act[p.first] - p.bound_val, x[p.second], p.second);
      else ++id;
    auto deg = [&](double v, double lo, double up) {
      return (lo > -kHighsInf && std::fabs(v - lo) <= 1e-9 * (1 + std::fabs(lo))) ||
             (up < kHighsInf && std::fabs(v - up) <= 1e-9 * (1 + std::fabs(up)));
    };
    for (HighsInt j = 0; j < ncol; ++j) {
      if (colst(j) == 1) s.degb += deg(x[j], m.col_lower[j], m.col_upper[j]);
      else if (m.col_lower[j] < m.col_upper[j] && std::fabs(cd[j]) <= 1e-7) ++s.dd;
    }
    for (HighsInt i = 0; i < nrow; ++i) {
      if (rowst(i) == 1) s.degb += deg(rv[i], m.row_lower[i], m.row_upper[i]);
      else if (m.row_lower[i] < m.row_upper[i] && std::fabs(rd[i]) <= 1e-7) ++s.dd;
    }
    return s;
  };
  const St a = stats(lpsolver->colValues(), lpsolver->rowValues(), lpsolver->colDuals(),
                     lpsolver->rowDuals(),
                     [&](HighsInt j) { return (int)lpsolver->colBasisStatus(j); },
                     [&](HighsInt i) { return (int)lpsolver->rowBasisStatus(i); });
  const St b = stats(hs.col_value, hs.row_value, hs.col_dual, hs.row_dual,
                     [&](HighsInt j) { return (int)hbo.col_status[j]; },
                     [&](HighsInt i) { return (int)hbo.row_status[i]; });
  int nd = 0, ndl = 0, nbd = 0;
  const std::vector<double>& x = lpsolver->colValues();
  for (HighsInt j = 0; j < ncol; ++j) {
    const bool d = std::fabs(x[j] - hs.col_value[j]) > 1e-6 * (1 + std::fabs(x[j]));
    nd += d; ndl += d && is_lam[j];
    nbd += (int)lpsolver->colBasisStatus(j) != (int)hbo.col_status[j];
  }
  for (HighsInt i = 0; i < nrow; ++i)
    nbd += (int)lpsolver->rowBasisStatus(i) != (int)hbo.row_status[i];
  // R15: reduced-cost fixing opportunity of each vertex: unfixed integral
  // columns whose |reduced cost| exceeds the cutoff gap (A ours, B shadow)
  int rca = 0, rcb = 0;
  const double ulim = mipsolver.mipdata_->upper_limit;
  if (ulim < kHighsInf) {
    const double ga = ulim - r.objective;
    const double gb = ulim - h.getInfo().objective_function_value;
    const std::vector<double>& cda = lpsolver->colDuals();
    for (HighsInt j : mipsolver.mipdata_->integral_cols) {
      if (j >= ncol || m.col_upper[j] - m.col_lower[j] < 0.5) continue;
      rca += std::fabs(cda[j]) > ga + 1e-9 * (1 + std::fabs(ga));
      rcb += std::fabs(hs.col_dual[j]) > gb + 1e-9 * (1 + std::fabs(gb));
    }
  }
  // and the share of each column's range reduced-cost tightening removes,
  // summed over all columns (continuous included)
  double rta = 0, rtb = 0;
  if (ulim < kHighsInf) {
    const double ga = std::max(1e-9, ulim - r.objective);
    const double gb = std::max(1e-9, ulim - h.getInfo().objective_function_value);
    const std::vector<double>& cda = lpsolver->colDuals();
    for (HighsInt j = 0; j < ncol; ++j) {
      const double rng = m.col_upper[j] - m.col_lower[j];
      if (!(rng > 1e-9) || rng == kHighsInf) continue;
      rta += std::min(1.0, std::max(0.0, 1.0 - ga / (std::fabs(cda[j]) * rng + 1e-300)));
      rtb += std::min(1.0, std::max(0.0, 1.0 - gb / (std::fabs(hs.col_dual[j]) * rng + 1e-300)));
    }
  }
  std::fprintf(f,
               "%lld obj=%.10g,%.10g it=%lld,%lld diff=%d,%d,%d "
               "A viol=%d suml=%.6g nl=%d nbl=%d nbl0=%d degb=%d dd=%d arg=%d prod=%.6g "
               "B viol=%d suml=%.6g nl=%d nbl=%d nbl0=%d degb=%d dd=%d arg=%d prod=%.6g "
               "rcfix=%d,%d rctight=%.4g,%.4g\n",
               s2_seq, r.objective, h.getInfo().objective_function_value,
               (long long)r.simplex_iterations, (long long)h.getInfo().simplex_iteration_count,
               nd, ndl, nbd, a.viol, a.suml, a.nl, a.nbl, a.nbl0, a.degb, a.dd, a.arg, a.best,
               b.viol, b.suml, b.nl, b.nbl, b.nbl0, b.degb, b.dd, b.arg, b.best,
               rca, rcb, rta, rtb);
  std::fflush(f);
  s2_shadow_x = hs.col_value;
  s2_shadow_valid = true;
}
