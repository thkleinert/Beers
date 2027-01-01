// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Interval Gaussian elimination (see basis_enclosure.h).
// -----------------------------------------------------------------------------

#include <beers/core/basis_enclosure.h>

#include <algorithm>
#include <functional>
#include <set>

namespace beers
{
  namespace core
  {

    // Step t takes a pivot (i, j), subtracts f = a_kj / a_ij times row i from
    // every other active row k with an entry in column j, and retires row i
    // and column j.  Columns with one active entry come first, then rows with
    // one (neither fills in), then the column with the fewest entries.
    bool
    BasisEnclosure::factorize(const std::vector<std::vector<Entry>>& columns,
                              long& work, long work_limit)
    {
      const int m = (int) columns.size();
      steps_.clear();
      steps_.reserve(m);
      step_of_row_.assign(m, -1);
      step_of_col_.assign(m, -1);
      updates_.assign(m, {});
      targets_.assign(m, {});
      value_.assign(m, Interval());
      marked_.assign(m, 0);
      std::vector<Row> rows(m);                 // active entries, by column
      std::vector<std::vector<int>> in_col(m);  // rows, stale ones included
      std::vector<int> count(m, 0);
      for (int j = 0; j < m; ++j)
        for (const Entry& e : columns[j])
          {
            if (e.second == 0.0) continue;
            rows[e.first].push_back({j, e.second});
            in_col[j].push_back(e.first);
            ++count[j];
            ++work;
          }
      std::set<std::pair<int, int>> by_count;   // (count, column)
      for (int j = 0; j < m; ++j) by_count.insert({count[j], j});
      std::vector<int> single_rows;
      for (int i = 0; i < m; ++i)
        if (rows[i].size() == 1) single_rows.push_back(i);
      auto recount = [&](int j, int by) {
        by_count.erase({count[j], j});
        count[j] += by;
        by_count.insert({count[j], j});
      };
      auto entry = [&](int i, int j) -> const Interval* {
        for (const auto& e : rows[i]) if (e.first == j) return &e.second;
        return nullptr;
      };
      std::vector<int> at(m, -1);   // position in the row being updated
      for (int t = 0; t < m; ++t)
        {
          if (work > work_limit) return false;
          int col = by_count.begin()->second, row = -1;
          if (by_count.begin()->first != 1)
            while (!single_rows.empty() && row < 0)
              {
                const int i = single_rows.back();
                single_rows.pop_back();
                if (step_of_row_[i] < 0 && rows[i].size() == 1) row = i;
              }
          if (row >= 0) col = rows[row][0].first;
          // The active rows of the column; without a given row the pivot is
          // the shortest one whose entry is proven nonzero, then the largest.
          std::vector<int>& list = in_col[col];
          std::sort(list.begin(), list.end());
          list.erase(std::unique(list.begin(), list.end()), list.end());
          std::size_t kept = 0;
          double size = 0.0;
          int best = -1;
          for (int i : list)
            {
              if (step_of_row_[i] >= 0) continue;
              const Interval* a = entry(i, col);
              work += (long) rows[i].size();
              if (!a) continue;
              list[kept++] = i;
              if (!a->positive() && !a->negative()) continue;
              const double s = std::min(std::fabs(a->lo), std::fabs(a->hi));
              if (best < 0 || rows[i].size() < rows[best].size() ||
                  (rows[i].size() == rows[best].size() && s > size))
                { best = i; size = s; }
            }
          list.resize(kept);
          if (row < 0) row = best;
          const Interval* pivot = row < 0 ? nullptr : entry(row, col);
          if (!pivot || (!pivot->positive() && !pivot->negative()))
            return false;
          Step step{row, col, *pivot, {}};
          for (const auto& e : rows[row])
            if (e.first != col) step.others.push_back(e);
          for (int k : list)
            {
              if (k == row) continue;
              Row& r = rows[k];
              for (std::size_t p = 0; p < r.size(); ++p) at[r[p].first] = (int) p;
              const Interval f = r[at[col]].second / step.pivot;
              targets_[t].push_back({k, f});
              updates_[k].push_back({t, f});
              for (const auto& e : step.others)
                {
                  const int p = at[e.first];
                  if (p >= 0) r[p].second = r[p].second - f * e.second;
                  else
                    {
                      at[e.first] = (int) r.size();
                      r.push_back({e.first, -(f * e.second)});
                      in_col[e.first].push_back(k);
                      recount(e.first, 1);
                    }
                }
              work += (long) (r.size() + step.others.size());
              std::size_t q = 0;
              for (std::size_t p = 0; p < r.size(); ++p)
                {
                  at[r[p].first] = -1;
                  if (r[p].first == col) continue;
                  if (r[p].second.zero()) { recount(r[p].first, -1); continue; }
                  r[q++] = r[p];
                }
              r.resize(q);
              if (q == 1) single_rows.push_back(k);
            }
          by_count.erase({count[col], col});
          for (const auto& e : step.others) recount(e.first, -1);
          step_of_row_[row] = step_of_col_[col] = t;
          rows[row].clear();
          steps_.push_back(std::move(step));
        }
      return true;
    }

    // M^T = U^T L^T with the steps as the order of both factors.
    const BasisEnclosure::Sparse&
    BasisEnclosure::solve_transposed(const Sparse& b, long& work)
    {
      result_.clear();
      heap_.clear();
      std::vector<int> touched;
      auto add = [&](int t, const Interval& v, bool& fresh) {
        fresh = !marked_[t];
        if (fresh) { marked_[t] = 1; value_[t] = v; }
        else value_[t] = value_[t] + v;
      };
      // U^T w = b, steps ascending.
      auto later = std::greater<int>();
      bool fresh = false;
      for (const auto& e : b)
        {
          const int t = step_of_col_[e.first];
          add(t, e.second, fresh);
          if (fresh) { heap_.push_back(t); std::push_heap(heap_.begin(), heap_.end(), later); }
        }
      while (!heap_.empty())
        {
          std::pop_heap(heap_.begin(), heap_.end(), later);
          const int t = heap_.back();
          heap_.pop_back();
          touched.push_back(t);
          if (value_[t].zero()) continue;
          value_[t] = value_[t] / steps_[t].pivot;
          for (const auto& e : steps_[t].others)
            {
              const int s = step_of_col_[e.first];
              add(s, -(e.second * value_[t]), fresh);
              if (fresh) { heap_.push_back(s); std::push_heap(heap_.begin(), heap_.end(), later); }
            }
          work += (long) steps_[t].others.size() + 1;
        }
      // L^T z = w, steps descending: z of row i loses f z of every row k that
      // step t(i) updated.
      auto earlier = std::less<int>();
      heap_ = touched;
      std::make_heap(heap_.begin(), heap_.end(), earlier);
      while (!heap_.empty())
        {
          std::pop_heap(heap_.begin(), heap_.end(), earlier);
          const int t = heap_.back();
          heap_.pop_back();
          for (const auto& e : targets_[t])
            {
              const int s = step_of_row_[e.first];
              if (marked_[s] && !value_[s].zero())
                value_[t] = value_[t] - e.second * value_[s];
            }
          work += (long) targets_[t].size() + 1;
          if (!value_[t].zero()) result_.push_back({steps_[t].row, value_[t]});
          for (const auto& u : updates_[steps_[t].row])
            if (!marked_[u.first])
              {
                marked_[u.first] = 1;
                value_[u.first] = Interval();
                touched.push_back(u.first);
                heap_.push_back(u.first);
                std::push_heap(heap_.begin(), heap_.end(), earlier);
              }
        }
      for (int t : touched) { marked_[t] = 0; value_[t] = Interval(); }
      return result_;
    }

  } // namespace core
} // namespace beers
