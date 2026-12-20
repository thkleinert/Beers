// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The cols part of beers-test-lp-dual-simplex: column and coefficient edits.
// The basis of a solved state carried onto the edited model (appended
// columns at a bound, deleted basic columns replaced by
// replacementLogicals' logicals) and solved from with kPrimalIfFeasible,
// against a cold solve of the edited model and native; random and
// degenerate LPs, mixed edit rounds.
#include "BeersLpDualSimplexTestSupport.hpp"

namespace beers_lp_dual_simplex_test {

// Model edits on the column-wise LpModel.
void appendColumn(LpModel& md, double cost, double lo, double up, const std::vector<std::pair<int, double>>& entries) {
  for (const auto& e : entries) {
    md.a_index.push_back(e.first);
    md.a_value.push_back(e.second);
  }
  md.a_start.push_back(LpIndex(md.a_index.size()));
  md.col_cost.push_back(cost);
  md.col_lower.push_back(lo);
  md.col_upper.push_back(up);
  ++md.num_col;
}

void deleteColumns(LpModel& md, const std::vector<uint8_t>& del) {
  LpModel out = md;
  out.num_col = 0;
  out.col_cost.clear();
  out.col_lower.clear();
  out.col_upper.clear();
  out.a_start.assign(1, 0);
  out.a_index.clear();
  out.a_value.clear();
  for (int j = 0; j < md.num_col; ++j) {
    if (del[size_t(j)]) continue;
    for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e) {
      out.a_index.push_back(md.a_index[size_t(e)]);
      out.a_value.push_back(md.a_value[size_t(e)]);
    }
    out.a_start.push_back(LpIndex(out.a_index.size()));
    out.col_cost.push_back(md.col_cost[size_t(j)]);
    out.col_lower.push_back(md.col_lower[size_t(j)]);
    out.col_upper.push_back(md.col_upper[size_t(j)]);
    ++out.num_col;
  }
  md = std::move(out);
}

// a_ij = v (v = 0 removes the entry).
void setCoefficient(LpModel& md, int i, int j, double v) {
  LpModel out = md;
  out.a_start.assign(1, 0);
  out.a_index.clear();
  out.a_value.clear();
  for (int k = 0; k < md.num_col; ++k) {
    bool placed = k != j;
    for (LpIndex e = md.a_start[size_t(k)]; e < md.a_start[size_t(k) + 1]; ++e) {
      const int r = md.a_index[size_t(e)];
      if (k == j && !placed && r >= i) {
        if (v != 0) {
          out.a_index.push_back(i);
          out.a_value.push_back(v);
        }
        placed = true;
        if (r == i) continue;
      }
      out.a_index.push_back(r);
      out.a_value.push_back(md.a_value[size_t(e)]);
    }
    if (!placed && v != 0) {
      out.a_index.push_back(i);
      out.a_value.push_back(v);
    }
    out.a_start.push_back(LpIndex(out.a_index.size()));
  }
  md = std::move(out);
}

// A column of a random LP's kinds that keeps the LP bounded: boxed (also at
// a nonzero lower bound), lower-bounded with a nonnegative cost, or free
// with a zero cost.
void randomColumn(std::mt19937& rng, LpModel& md, bool degenerate) {
  std::uniform_real_distribution<double> U(0, 1);
  std::vector<std::pair<int, double>> entries;
  for (int i = 0; i < md.num_row; ++i)
    if (U(rng) < 0.4) entries.push_back({i, std::round(U(rng) * 20 - 10)});
  entries.erase(std::remove_if(entries.begin(), entries.end(), [](const std::pair<int, double>& e) { return e.second == 0; }),
                entries.end());
  if (entries.empty()) entries.push_back({int(U(rng) * md.num_row), 1.0});
  double c = degenerate && U(rng) < 0.6 ? 0.0 : std::round(U(rng) * 20 - 10);
  const double kind = U(rng);
  double lo = 0, up = std::ceil(U(rng) * 5);
  if (kind < 0.25) {
    lo = 1;
    up = 1 + std::ceil(U(rng) * 4);
  } else if (kind < 0.45) {
    up = inf;
    c = std::fabs(c);
  } else if (kind < 0.55) {
    lo = -inf;
    up = inf;
    c = 0;
  }
  appendColumn(md, c, lo, up, entries);
}

// The engine side of the node route's column and coefficient events
// (BeersLpRoute::carryBasis): the basis of a solved state is carried onto
// the edited model (appended columns nonbasic at a bound, deleted basic
// columns' positions given to the logicals replacementLogicals names, the
// basis unchanged for a changed coefficient), and an engine loaded with
// the edited model starts from it with kPrimalIfFeasible, as the route's
// first solve after an event does.  Each answer must agree with a cold
// engine solve of the edited model and with the reference solve
// (referenceSolve: the solver object's default simplex).  A single
// basic column deleted and repaired on the live factor must install
// without a singular column.  Random LPs, every other one degenerate (most
// costs zero, duplicated columns), rounds of one to four mixed edits.
struct ColumnEditStats {
  int64_t rounds = 0, appends = 0, deletes = 0, basicDeletes = 0, repairs = 0, fills = 0, coefficients = 0;
  int64_t singleRepairs = 0, optimal = 0, infeasible = 0, primalEntries = 0, unreliable = 0;
};

void columnEditTrial(std::mt19937& rng, const std::string& tag, ColumnEditStats& st) {
  std::uniform_real_distribution<double> U(0, 1);
  const bool degenerate = U(rng) < 0.5;
  const int m = 3 + int(U(rng) * 10), n = m + int(U(rng) * (m + 4));
  RandomLp R = makeRandom(rng, m, n, 0.45, false);
  LpModel md = R.md;
  if (degenerate) {
    for (int j = 0; j < md.num_col; ++j)
      if (U(rng) < 0.6) md.col_cost[size_t(j)] = 0;
    for (int k = 0; k < 2; ++k) {
      const int j = int(U(rng) * md.num_col);
      std::vector<std::pair<int, double>> entries;
      for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
        entries.push_back({md.a_index[size_t(e)], md.a_value[size_t(e)]});
      appendColumn(md, md.col_cost[size_t(j)], md.col_lower[size_t(j)], md.col_upper[size_t(j)], entries);
    }
  }
  std::unique_ptr<DualSimplex> ds(new DualSimplex());
  std::string why;
  check(ds->load(md, &why), tag + ": load " + why);
  Result r = ds->solveFromBasis(LpBasis(), Request());
  for (int round = 0; round < 8; ++round) {
    if (!ds->hasState()) return;
    const std::string rt = tag + " round " + std::to_string(round);
    LpBasis basis;
    ds->getBasis(basis);
    const int edits = 1 + int(U(rng) * 4);
    bool liveFactor = true;  // the model is the one ds solved
    bool singleRepair = false;
    for (int e = 0; e < edits; ++e) {
      const double kind = U(rng);
      if (kind < 0.35) {
        const int k = 1 + int(U(rng) * 3);
        for (int a = 0; a < k; ++a) {
          randomColumn(rng, md, degenerate);
          const double lo = md.col_lower.back(), up = md.col_upper.back();
          basis.col_status.push_back(std::isfinite(lo)   ? LpBasisStatus::kLower
                                     : std::isfinite(up) ? LpBasisStatus::kUpper
                                                         : LpBasisStatus::kZero);
        }
        ++st.appends;
      } else if (kind < 0.7 && md.num_col > 2) {
        std::vector<uint8_t> del(size_t(md.num_col), 0);
        std::vector<int32_t> basic;
        // One column, basic when there is one (two thirds of the deletes),
        // sometimes a second one.
        int j = int(U(rng) * md.num_col);
        if (U(rng) < 0.67)
          for (int t = 0; t < md.num_col; ++t)
            if (basis.col_status[size_t((j + t) % md.num_col)] == LpBasisStatus::kBasic) {
              j = (j + t) % md.num_col;
              break;
            }
        del[size_t(j)] = 1;
        if (U(rng) < 0.3) del[size_t(int(U(rng) * md.num_col))] = 1;
        for (int t = 0; t < md.num_col; ++t)
          if (del[size_t(t)] && basis.col_status[size_t(t)] == LpBasisStatus::kBasic) basic.push_back(t);
        int missing = int(basic.size());
        if (liveFactor && !basic.empty()) {
          std::vector<int32_t> rows(basic.size(), -1);
          check(ds->replacementLogicals(basic.data(), int(basic.size()), rows.data()), rt + ": replacement logicals");
          for (int32_t i : rows)
            if (i >= 0) {
              check(basis.row_status[size_t(i)] != LpBasisStatus::kBasic, rt + ": replacement logical is nonbasic");
              basis.row_status[size_t(i)] = LpBasisStatus::kBasic;
              ++st.repairs;
              --missing;
            }
          singleRepair = basic.size() == 1 && missing == 0 && edits == 1;
        }
        for (int i = 0; i < md.num_row && missing > 0; ++i)
          if (basis.row_status[size_t(i)] != LpBasisStatus::kBasic) {
            basis.row_status[size_t(i)] = LpBasisStatus::kBasic;
            ++st.fills;
            --missing;
          }
        size_t next = 0;
        for (size_t t = 0; t < del.size(); ++t)
          if (!del[t]) basis.col_status[next++] = basis.col_status[t];
        basis.col_status.resize(next);
        deleteColumns(md, del);
        ++st.deletes;
        st.basicDeletes += int64_t(basic.size());
      } else {
        const int i = int(U(rng) * md.num_row);
        int j = int(U(rng) * md.num_col);
        if (U(rng) < 0.5)
          for (int t = 0; t < md.num_col; ++t)
            if (basis.col_status[size_t((j + t) % md.num_col)] == LpBasisStatus::kBasic) {
              j = (j + t) % md.num_col;
              break;
            }
        const double v = U(rng) < 0.15 ? 0.0 : std::round(U(rng) * 20 - 10);
        setCoefficient(md, i, j, v);
        ++st.coefficients;
      }
      liveFactor = false;
    }
    ++st.rounds;
    std::unique_ptr<DualSimplex> next(new DualSimplex());
    check(next->load(md, &why), rt + ": load edited " + why);
    if (singleRepair) {
      // The repaired basis installs as it is: no column was singular.
      DualSimplex probe;
      check(probe.load(md, &why), rt + ": load probe");
      if (probe.installBasis(basis, WeightMode::kExactIfSmall)) {
        LpBasis got;
        probe.getBasis(got);
        bool same = true;
        for (int j = 0; j < md.num_col; ++j)
          same = same && (got.col_status[size_t(j)] == LpBasisStatus::kBasic) ==
                             (basis.col_status[size_t(j)] == LpBasisStatus::kBasic);
        for (int i = 0; i < md.num_row; ++i)
          same = same && (got.row_status[size_t(i)] == LpBasisStatus::kBasic) ==
                             (basis.row_status[size_t(i)] == LpBasisStatus::kBasic);
        check(same, rt + ": repaired basis installs without a replacement");
        ++st.singleRepairs;
      } else {
        check(false, rt + ": repaired basis did not factor");
      }
    }
    Request req;
    req.method = Method::kPrimalIfFeasible;
    const int64_t primal0 = next->counters().primalEntries;
    r = next->solveFromBasis(basis, req);
    st.primalEntries += next->counters().primalEntries - primal0;
    DualSimplex fresh;
    check(fresh.load(md, &why), rt + ": load fresh");
    const Result f = fresh.solveFromBasis(LpBasis(), Request());
    const Reference ref = referenceSolve(md);
    if (r.status == Status::kUnreliable || f.status == Status::kUnreliable) {
      ++st.unreliable;
      check(r.status == f.status || r.status == Status::kUnreliable || f.status == Status::kUnreliable,
            rt + ": status " + statusName(r.status) + " vs fresh " + statusName(f.status));
    } else {
      check(r.status == f.status, rt + ": status " + statusName(r.status) + " vs fresh " + statusName(f.status));
    }
    if (r.status == Status::kOptimal) {
      ++st.optimal;
      const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, *next);
      check(k.ok(), rt + ": kkt " + k.str());
      if (f.status == Status::kOptimal)
        check(std::fabs(r.objective - f.objective) <= 1e-7 * (1 + std::fabs(f.objective)),
              rt + ": objective " + fmt(r.objective) + " vs fresh " + fmt(f.objective));
      check(ref.status == HighsModelStatus::kOptimal &&
                std::fabs(r.objective - ref.objective) <= 1e-7 * (1 + std::fabs(ref.objective)),
            rt + ": objective " + fmt(r.objective) + " vs native " + fmt(ref.objective));
    } else if (r.status == Status::kInfeasible) {
      ++st.infeasible;
      check(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, *next),
            rt + ": farkas certificate");
      check(ref.status != HighsModelStatus::kOptimal, rt + ": infeasible but native optimal");
    }
    ds = std::move(next);
  }
}

void testColumnEdits() {
  std::mt19937 rng(20261121);
  const int trials = std::getenv("BEERS_TEST_LP_FUZZ") ? 2000 : 200;
  ColumnEditStats st;
  const int before = beers_test::failures;
  for (int t = 0; t < trials; ++t) columnEditTrial(rng, "cols trial " + std::to_string(t), st);
  check(st.appends > 0 && st.basicDeletes > 0 && st.repairs > 0 && st.coefficients > 0 && st.singleRepairs > 0 &&
            st.primalEntries > 0,
        "cols: every edit kind ran");
  std::cout << "column edits: rounds=" << st.rounds << " appends=" << st.appends << " deletes=" << st.deletes
            << " (basic " << st.basicDeletes << ", repairs " << st.repairs << ", fills " << st.fills
            << ", single repairs installed " << st.singleRepairs << ") coefficients=" << st.coefficients
            << " optimal=" << st.optimal << " infeasible=" << st.infeasible << " primal_entries=" << st.primalEntries
            << " unreliable=" << st.unreliable << " failures=" << beers_test::failures - before << '\n';
}

}  // namespace beers_lp_dual_simplex_test
