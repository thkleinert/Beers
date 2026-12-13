// The objective clique partition (BeersCliqueTable::cliquePartition with an
// objective) is a greedy partition in the order of the objective weight.  It
// finds each pivot's neighbours through an index of the pivot's cliques when
// that is cheaper than querying every remaining variable (issue #86), and it
// keeps the variables not yet in a partition in the sorted order instead of
// re-sorting them after each partition, which was quadratic on chains of
// small cliques.  Without the re-sort, ties in the weight keep the order of
// the first sort; the routine it replaced re-sorted them with an unstable
// sort, so its partition differs where weights tie.
//
// This test checks the routine on random clique tables built twice or three
// times with the same operations, against two references:
// - greedyPartition below, the same greedy rule written with queries only
//   (no index): order, partition starts and the neighbourhood query counter
//   (it feeds the separation and probing budgets) must all be equal on every
//   table;
// - referencePartition below, a copy of the routine before #86 (queries and
//   re-sorts): on tables whose weights are distinct the two must be equal
//   (the re-sort then restores the same order); on tables with ties the
//   partition count must stay within kMaxCountShift of it.
// Every partition is also checked directly: the variables are a permutation
// of the input, the members of a partition share a clique pairwise, weights
// do not increase inside a partition, and each partition starts with the
// heaviest variable not in an earlier partition.
//
// The tables mix clique sizes from two to large, duplicate size-two edges,
// complemented literals, cliques that hold a literal together with its
// complement, removed cliques (their slots and ids get reused), variables
// outside every clique and columns outside the objective.  Objective values
// come from a small set so that ties exercise the order of the sorts, or
// are distinct.  Sparse tables make the index answer most pivots, dense ones
// the queries.
//
// The second part guards the time-limit check of #85: with a mipsolver whose
// time limit has run out, the partition is the trivial one (every variable
// on its own), while the same table without a mipsolver or with no limit
// gives a nontrivial one (the control); a limit that runs out after the
// routine started on a long chain stops it too; and so does one that runs
// out inside a partition, which must still give back the input's variables.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "../extern/pdqsort/pdqsort.h"
#include "Beers.h"
#include "TestUtil.hpp"
#include "mip/BeersCliqueTable.h"
#include "mip/BeersMipSolver.h"
#include "util/BeersRandom.h"

namespace {
using CliqueVar = BeersCliqueTable::CliqueVar;

// The objective partition before #86: every pivot queries every variable
// left in its range, and the variables left after a partition are re-sorted.
void referencePartition(BeersCliqueTable& table,
                        const std::vector<double>& objective,
                        std::vector<CliqueVar>& clqVars,
                        std::vector<BeersInt>& partitionStart) {
  table.getRandgen().shuffle(clqVars.data(), clqVars.size());

  pdqsort_branchless(clqVars.begin(), clqVars.end(),
                     [&](CliqueVar v1, CliqueVar v2) {
                       return (2 * v1.val - 1) * objective[v1.col] >
                              (2 * v2.val - 1) * objective[v2.col];
                     });

  std::vector<BeersInt> neighbourhoodInds;
  BeersInt numClqVars = clqVars.size();
  partitionStart.clear();
  BeersInt extensionEnd = numClqVars;
  partitionStart.push_back(0);
  BeersInt lastSwappedIndex = 0;
  for (BeersInt i = 0; i < numClqVars; ++i) {
    if (i == extensionEnd) {
      partitionStart.push_back(i);
      extensionEnd = numClqVars;
      if (lastSwappedIndex >= i)
        pdqsort_branchless(clqVars.begin() + i,
                           clqVars.begin() + lastSwappedIndex + 1,
                           [&](CliqueVar v1, CliqueVar v2) {
                             return (2 * v1.val - 1) * objective[v1.col] >
                                    (2 * v2.val - 1) * objective[v2.col];
                           });
      lastSwappedIndex = 0;
    }
    CliqueVar v = clqVars[i];
    BeersInt extensionStart = i + 1;
    CliqueVar* q = clqVars.data() + extensionStart;
    BeersInt N = extensionEnd - extensionStart;
    // queryNeighbourhood
    neighbourhoodInds.clear();
    if (table.numCliques(v) != 0)
      for (BeersInt j = 0; j < N; ++j)
        if (table.haveCommonClique(table.numNeighbourhoodQueries, v, q[j]))
          neighbourhoodInds.push_back(j);
    // partitionNeighbourhood
    for (size_t j = 0; j < neighbourhoodInds.size(); ++j)
      std::swap(q[j], q[neighbourhoodInds[j]]);
    extensionEnd = extensionStart + neighbourhoodInds.size();
    if (!neighbourhoodInds.empty())
      lastSwappedIndex =
          std::max(neighbourhoodInds.back() + extensionStart, lastSwappedIndex);
  }

  partitionStart.push_back(numClqVars);
}

// The greedy rule of the routine with queries only: a partition starts with
// the first variable in the sorted order not yet in a partition, the
// variables left that share a clique with it are its candidates, the first
// candidate joins and the candidates shrink to its neighbours, until none is
// left.  Quadratic, for small tables only.
void greedyPartition(BeersCliqueTable& table,
                     const std::vector<double>& objective,
                     std::vector<CliqueVar>& clqVars,
                     std::vector<BeersInt>& partitionStart) {
  table.getRandgen().shuffle(clqVars.data(), clqVars.size());

  pdqsort_branchless(clqVars.begin(), clqVars.end(),
                     [&](CliqueVar v1, CliqueVar v2) {
                       return (2 * v1.val - 1) * objective[v1.col] >
                              (2 * v2.val - 1) * objective[v2.col];
                     });

  int64_t& numQueries = table.numNeighbourhoodQueries;
  // the candidates among `set` for pivot v, in the order of `set`
  auto neighbours = [&](CliqueVar v, const std::vector<CliqueVar>& set,
                        size_t from) {
    std::vector<CliqueVar> result;
    if (table.numCliques(v) == 0) return result;
    for (size_t j = from; j < set.size(); ++j)
      if (table.haveCommonClique(numQueries, v, set[j]))
        result.push_back(set[j]);
    return result;
  };
  std::vector<CliqueVar> rest = clqVars;
  std::vector<CliqueVar> out;
  partitionStart.assign(1, 0);
  while (!rest.empty()) {
    CliqueVar pivot = rest.front();
    rest.erase(rest.begin());
    out.push_back(pivot);
    std::vector<CliqueVar> candidates = neighbours(pivot, rest, 0);
    while (!candidates.empty()) {
      CliqueVar v = candidates.front();
      for (size_t j = 0; j < rest.size(); ++j)
        if (rest[j] == v) {
          rest.erase(rest.begin() + j);
          break;
        }
      out.push_back(v);
      candidates = neighbours(v, candidates, 1);
    }
    partitionStart.push_back(out.size());
  }
  clqVars = out;
}

struct Case {
  BeersInt ncols;
  BeersInt numCliques;
  BeersInt maxCliqueSize;
  double sizeTwoShare;  // of the cliques
  double removeShare;   // of the cliques, removed after all are added
  double objShare;      // of the columns, in the objective
  BeersInt numSeeds = 12;
  BeersInt window = 0;  // columns a clique spans; 0: local, 4 * size + 8
  bool distinct = false;  // distinct objective weights, else from a small set
};

// Builds the same table from the same seed every time.  The clique ids are
// tracked next to the table, mirroring doAddClique: a new clique takes the
// last freed id, or the next new one; a clique that holds a literal and its
// complement, or fewer than two distinct literals, is freed at once.
class TableBuilder {
 public:
  TableBuilder(BeersCliqueTable& table) : table(table) {}

  void add(const std::vector<CliqueVar>& clique) {
    BeersInt id;
    if (freeIds.empty()) {
      id = numIds++;
      alive.push_back(false);
    } else {
      id = freeIds.back();
      freeIds.pop_back();
    }
    std::vector<CliqueVar> distinct;
    bool hasComplement = false;
    for (CliqueVar v : clique) {
      bool dup = false;
      for (CliqueVar u : distinct) {
        hasComplement = hasComplement || u == v.complement();
        dup = dup || u == v;
      }
      if (!dup) distinct.push_back(v);
    }
    table.doAddClique(clique.data(), clique.size());
    if (hasComplement || distinct.size() < 2)
      freeIds.push_back(id);
    else
      alive[id] = true;
  }

  // removes a random clique that is alive, if any
  void removeOne(BeersRandom& rng) {
    std::vector<BeersInt> ids;
    for (BeersInt id = 0; id < numIds; ++id)
      if (alive[id]) ids.push_back(id);
    if (ids.empty()) return;
    BeersInt id = ids[rng.integer(ids.size())];
    table.removeClique(id);
    alive[id] = false;
    freeIds.push_back(id);
  }

 private:
  BeersCliqueTable& table;
  BeersInt numIds = 0;
  std::vector<bool> alive;
  std::vector<BeersInt> freeIds;
};

void buildTable(BeersCliqueTable& table, const Case& c, BeersUInt seed) {
  BeersRandom rng(seed);
  TableBuilder builder(table);
  std::vector<CliqueVar> clique;
  std::vector<CliqueVar> lastSizeTwo;
  auto addRandom = [&]() {
    clique.clear();
    if (!lastSizeTwo.empty() && rng.fraction() < 0.05) {
      // a duplicate size-two edge: sizeTwoCliques keeps one id for both
      clique = lastSizeTwo;
    } else {
      BeersInt size = rng.fraction() < c.sizeTwoShare
                          ? 2
                          : 3 + rng.integer(c.maxCliqueSize - 2);
      // cliques are local in the column order, like the rows of a model
      BeersInt base = rng.integer(c.ncols);
      BeersInt window = std::min(c.ncols, c.window ? c.window : 4 * size + 8);
      for (BeersInt j = 0; j < size; ++j) {
        BeersInt col = (base + rng.integer(window)) % c.ncols;
        bool dup = false;
        for (CliqueVar v : clique) dup = dup || v.col == col;
        // a repeated column now and then (the same literal, which shrinks
        // the clique, or its complement, which empties it), else distinct
        if (dup && rng.fraction() >= 0.03) continue;
        clique.emplace_back(col, rng.fraction() < 0.75 ? 1 : 0);
      }
      if (clique.size() < 2) return;
    }
    if (clique.size() == 2) lastSizeTwo = clique;
    builder.add(clique);
  };
  for (BeersInt k = 0; k < c.numCliques; ++k) addRandom();
  // remove some cliques, then add more into the freed slots and ids
  BeersInt numRemove = BeersInt(c.removeShare * c.numCliques);
  for (BeersInt r = 0; r < numRemove; ++r) builder.removeOne(rng);
  for (BeersInt k = 0; k < numRemove; ++k) addRandom();
}

void objectiveVars(const Case& c, BeersUInt seed, std::vector<double>& objective,
                   std::vector<CliqueVar>& clqVars) {
  BeersRandom rng(seed + 7919);
  objective.assign(c.ncols, 0.0);
  clqVars.clear();
  const double values[] = {-3.0, -2.0, -1.0, -0.5, 1.0, 2.0, 2.5, 4.0};
  // distinct weights: a random permutation of 1..ncols, with random signs
  std::vector<BeersInt> magnitude(c.ncols);
  for (BeersInt col = 0; col < c.ncols; ++col) magnitude[col] = col + 1;
  rng.shuffle(magnitude.data(), c.ncols);
  for (BeersInt col = 0; col < c.ncols; ++col) {
    if (rng.fraction() >= c.objShare) continue;
    if (c.distinct)
      objective[col] = (rng.fraction() < 0.5 ? -1.0 : 1.0) * magnitude[col];
    else
      objective[col] = values[rng.integer(8)];
    clqVars.emplace_back(col, objective[col] < 0.0);
  }
}

double weight(const std::vector<double>& objective, CliqueVar v) {
  return (2 * v.val - 1) * objective[v.col];
}

// The properties every objective partition must have; returns what fails.
std::string checkValid(const BeersCliqueTable& table,
                       const std::vector<double>& objective,
                       const std::vector<CliqueVar>& input,
                       const std::vector<CliqueVar>& clqVars,
                       const std::vector<BeersInt>& partitionStart) {
  const BeersInt n = input.size();
  if (BeersInt(clqVars.size()) != n) return "variable count changed";
  if (partitionStart.empty() || partitionStart.front() != 0 ||
      partitionStart.back() != n)
    return "partition starts do not span the variables";
  for (size_t p = 0; p + 1 < partitionStart.size(); ++p)
    if (partitionStart[p] >= partitionStart[p + 1])
      return "an empty partition";
  std::vector<CliqueVar> a = input, b = clqVars;
  auto byIndex = [](CliqueVar u, CliqueVar v) { return u.index() < v.index(); };
  std::sort(a.begin(), a.end(), byIndex);
  std::sort(b.begin(), b.end(), byIndex);
  for (BeersInt j = 0; j < n; ++j)
    if (!(a[j] == b[j])) return "not a permutation of the input";
  // the heaviest weight from each position on
  std::vector<double> maxFrom(n + 1, -kBeersInf);
  for (BeersInt j = n - 1; j >= 0; --j)
    maxFrom[j] = std::max(maxFrom[j + 1], weight(objective, clqVars[j]));
  int64_t queries = 0;
  for (size_t p = 0; p + 1 < partitionStart.size(); ++p) {
    const BeersInt start = partitionStart[p], end = partitionStart[p + 1];
    if (weight(objective, clqVars[start]) < maxFrom[start])
      return "partition " + std::to_string(p) +
             " does not start with the heaviest variable left";
    for (BeersInt j = start; j < end; ++j) {
      if (j > start &&
          weight(objective, clqVars[j]) > weight(objective, clqVars[j - 1]))
        return "weights increase inside partition " + std::to_string(p);
      for (BeersInt i = start; i < j; ++i)
        if (!table.haveCommonClique(queries, clqVars[i], clqVars[j]))
          return "partition " + std::to_string(p) + " is not a clique";
    }
  }
  return "";
}

// On tables with ties the partition count may differ from the routine before
// #86 by at most kMaxCountShift of it plus one on each table, and by at most
// kMaxTotalShift of the total over all of them.  Ties are broken in another
// order, which moves the count either way: on the tables below by up to
// 20.4% on one small dense table (56 partitions before, 60 now) and by 7 of
// 69783 partitions in total.
const double kMaxCountShift = 0.25;
const double kMaxTotalShift = 0.01;

struct CaseResult {
  bool sameAsGreedy = false;
  bool valid = false;
  bool sameAsOld = false;     // order, starts and queries
  BeersInt numPartitions = 0;
  BeersInt numOldPartitions = 0;
  std::string what;
};

CaseResult compareCase(const Case& c, BeersUInt seed) {
  CaseResult r;
  BeersCliqueTable old(c.ncols);
  BeersCliqueTable ref(c.ncols);
  BeersCliqueTable fast(c.ncols);
  buildTable(old, c, seed);
  buildTable(ref, c, seed);
  buildTable(fast, c, seed);
  std::vector<double> objective;
  std::vector<CliqueVar> input;
  objectiveVars(c, seed, objective, input);
  std::vector<CliqueVar> oldVars = input, refVars = input, fastVars = input;
  // the counter starts from what the table's construction left in it
  const int64_t oldQueries0 = old.numNeighbourhoodQueries;
  const int64_t refQueries0 = ref.numNeighbourhoodQueries;
  const int64_t fastQueries0 = fast.numNeighbourhoodQueries;
  std::vector<BeersInt> oldStart, refStart, fastStart;
  referencePartition(old, objective, oldVars, oldStart);
  greedyPartition(ref, objective, refVars, refStart);
  fast.cliquePartition(objective, fastVars, fastStart);
  const int64_t oldQueries = old.numNeighbourhoodQueries - oldQueries0;
  const int64_t refQueries = ref.numNeighbourhoodQueries - refQueries0;
  const int64_t fastQueries = fast.numNeighbourhoodQueries - fastQueries0;
  auto sameVars = [](const std::vector<CliqueVar>& u,
                     const std::vector<CliqueVar>& v) {
    if (u.size() != v.size()) return false;
    for (size_t j = 0; j < u.size(); ++j)
      if (!(u[j] == v[j])) return false;
    return true;
  };
  const std::string invalid =
      checkValid(fast, objective, input, fastVars, fastStart);
  r.valid = invalid.empty();
  r.sameAsGreedy = sameVars(refVars, fastVars) && refStart == fastStart &&
                   refQueries == fastQueries;
  r.sameAsOld = sameVars(oldVars, fastVars) && oldStart == fastStart &&
                oldQueries == fastQueries;
  r.numPartitions = fastStart.size() - 1;
  r.numOldPartitions = oldStart.size() - 1;
  r.what = std::to_string(fastVars.size()) + " vars, " +
           std::to_string(r.numPartitions) + " partitions (before #86: " +
           std::to_string(r.numOldPartitions) + "), " +
           std::to_string(fastQueries) + " queries";
  if (!r.valid) r.what += ", invalid: " + invalid;
  if (!r.sameAsGreedy) {
    if (!sameVars(refVars, fastVars)) r.what += ", order differs from greedy";
    if (refStart != fastStart) r.what += ", starts differ from greedy";
    if (refQueries != fastQueries)
      r.what += ", greedy books " + std::to_string(refQueries) + " queries";
  }
  return r;
}
// Two literals that share exactly one clique whose id has the same top 16
// hash bits as the id of another clique of one of them, so that
// BeersHashTree::find_common missed the shared id before the fix of upstream
// HiGHS PR #3327 (issue #118).  Every other id is a triple on fresh columns.
// Checks that the query finds the shared id and that the partition of the
// two literals equals the reference routine's.
void checkHashChunkCollision() {
  using beers_test::check;
  BeersInt idA = -1, idB = -1;
  {
    std::vector<BeersInt> firstWithChunk(1 << 16, -1);
    for (BeersInt id = 0; idB == -1; ++id) {
      BeersInt chunk = BeersInt(BeersHashHelpers::hash(id) >> 48);
      if (firstWithChunk[chunk] != -1) {
        idA = firstWithChunk[chunk];
        idB = id;
      } else
        firstWithChunk[chunk] = id;
    }
  }
  const BeersInt ncols = 5 + 3 * (idB + 1);
  for (int variant = 0; variant < 2; ++variant) {
    // x = column 0 is in cliques idA and idB; y = column 1 shares idB
    // (variant 0) or idA (variant 1) with it
    auto build = [&](BeersCliqueTable& table) {
      BeersInt fresh = 5;
      for (BeersInt id = 0; id <= idB; ++id) {
        std::vector<CliqueVar> c;
        bool shared = id == (variant == 0 ? idB : idA);
        if (id == idA || id == idB)
          c = shared ? std::vector<CliqueVar>{CliqueVar(0, 1), CliqueVar(1, 1),
                                              CliqueVar(2, 1)}
                     : std::vector<CliqueVar>{CliqueVar(0, 1), CliqueVar(3, 1),
                                              CliqueVar(4, 1)};
        else {
          c = {CliqueVar(fresh, 1), CliqueVar(fresh + 1, 1),
               CliqueVar(fresh + 2, 1)};
          fresh += 3;
        }
        table.doAddClique(c.data(), c.size());
      }
    };
    BeersCliqueTable ref(ncols);
    BeersCliqueTable fast(ncols);
    build(ref);
    build(fast);
    std::vector<double> objective(ncols, 0.0);
    objective[0] = -2.0;
    objective[1] = -1.0;
    std::vector<CliqueVar> refVars = {CliqueVar(0, 1), CliqueVar(1, 1)};
    std::vector<CliqueVar> fastVars = refVars;
    std::vector<BeersInt> refStart, fastStart;
    int64_t probeQueries = 0;
    const bool found =
        ref.haveCommonClique(probeQueries, CliqueVar(0, 1), CliqueVar(1, 1));
    referencePartition(ref, objective, refVars, refStart);
    fast.cliquePartition(objective, fastVars, fastStart);
    std::printf(
        "ids %d and %d share their top hash chunk; x and y share id %d; the "
        "query %s it; reference %d partition(s), routine %d\n",
        int(idA), int(idB), int(variant == 0 ? idB : idA),
        found ? "finds" : "misses", int(refStart.size() - 1),
        int(fastStart.size() - 1));
    check(refStart == fastStart && refVars[0] == fastVars[0] &&
              refVars[1] == fastVars[1] &&
              ref.numNeighbourhoodQueries == fast.numNeighbourhoodQueries,
          "a hash-chunk collision gives the reference partition (variant " +
              std::to_string(variant) + ")");
    check(found,
          "the query finds a clique id shared across a hash-chunk collision "
          "(variant " +
              std::to_string(variant) + ")");
  }
}

// A chain of overlapping triples x_j + x_{j+1} + x_{j+2} <= 1 with distinct
// costs, partitioned with the given mipsolver; returns the partition count.
// With a limit, the limit is set to `limit` seconds after the solver's clock
// reads when the partition starts.
BeersInt chainPartitions(BeersInt n, BeersMipSolver* mipsolver,
                         std::vector<BeersInt>& partitionStart,
                         BeersOptions* options = nullptr, double limit = 0.0,
                         double* seconds = nullptr) {
  BeersCliqueTable table(n);
  for (BeersInt j = 0; j + 2 < n; ++j) {
    CliqueVar triple[] = {CliqueVar(j, 1), CliqueVar(j + 1, 1),
                          CliqueVar(j + 2, 1)};
    table.doAddClique(triple, 3);
  }
  std::vector<double> objective(n);
  std::vector<CliqueVar> clqVars;
  for (BeersInt j = 0; j < n; ++j) {
    objective[j] = -double(j + 1);
    clqVars.emplace_back(j, 1);
  }
  if (options) options->time_limit = mipsolver->timer_.read() + limit;
  const auto t0 = std::chrono::steady_clock::now();
  table.cliquePartition(objective, clqVars, partitionStart, mipsolver);
  if (seconds)
    *seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                             t0)
                   .count();
  return partitionStart.size() - 1;
}

bool isTrivial(const std::vector<BeersInt>& start, BeersInt n) {
  bool trivial = BeersInt(start.size()) == n + 1;
  for (BeersInt i = 0; trivial && i <= n; ++i) trivial = start[i] == i;
  return trivial;
}

void checkTimeLimit() {
  using beers_test::check;
  const BeersInt n = 3000;
  BeersLp lp;
  lp.num_col_ = n;
  lp.col_cost_.assign(n, -1.0);
  lp.col_lower_.assign(n, 0.0);
  lp.col_upper_.assign(n, 1.0);
  lp.integrality_.assign(n, BeersVarType::kInteger);
  lp.a_matrix_.start_.assign(n + 1, 0);
  BeersSolution solution;
  BeersCallback callback(nullptr);
  std::vector<BeersInt> start;

  const BeersInt free = chainPartitions(n, nullptr, start);
  std::printf("without a mipsolver: %d partitions of %d variables\n",
              int(free), int(n));
  check(free < n, "control: the chain has a nontrivial partition");

  BeersOptions noLimit;
  BeersMipSolver noLimitSolver(callback, noLimit, lp, solution);
  check(chainPartitions(n, &noLimitSolver, start) == free,
        "control: without a time limit the mipsolver changes nothing");

  BeersOptions expired;
  expired.time_limit = 0.0;
  BeersMipSolver expiredSolver(callback, expired, lp, solution);
  const BeersInt atLimit = chainPartitions(n, &expiredSolver, start);
  std::printf("time limit 0: %d partitions\n", int(atLimit));
  check(isTrivial(start, n),
        "at the time limit the partition is the trivial one");

  // A limit that runs out after the routine has started: a long chain (0.45
  // s on a 48-core machine, most of it building the index), a limit kLimitSeconds
  // after the start, and a control with a limit far away that finishes it
  // and must take several times kLimitSeconds.
  const BeersInt longN = 2000000;
  const double kLimitSeconds = 0.01;
  BeersOptions running;
  BeersMipSolver runningSolver(callback, running, lp, solution);
  runningSolver.timer_.start();
  double seconds = 0.0;
  const BeersInt longFree = chainPartitions(longN, &runningSolver, start,
                                            &running, 1e6, &seconds);
  std::printf("chain of %d: %d partitions in %.3f s\n", int(longN),
              int(longFree), seconds);
  check(longFree < longN && seconds > 5 * kLimitSeconds,
        "control: the long chain is partitioned, slower than the limit");
  chainPartitions(longN, &runningSolver, start, &running, kLimitSeconds,
                  &seconds);
  std::printf("limit %.3f s after the start: stopped after %.3f s\n",
              kLimitSeconds, seconds);
  check(isTrivial(start, longN),
        "a limit that runs out after the start stops the partition");

  // A limit that runs out inside a partition, after some variables have
  // joined it: one clique of the odd columns, where each pivot walks the
  // whole clique, so the index is built long before the limit.  The even
  // columns lie between the members in the sorted order, so the variables
  // must be rearranged to give back those of the input.
  const BeersInt cliqueN = 16000;
  auto oneClique = [&](BeersMipSolver* solver, BeersOptions* options,
                       double limit, double& seconds) {
    BeersCliqueTable table(cliqueN);
    std::vector<CliqueVar> clique, clqVars;
    std::vector<double> objective(cliqueN);
    for (BeersInt j = 0; j < cliqueN; ++j) {
      if (j % 2 == 1) clique.emplace_back(j, 1);
      clqVars.emplace_back(j, 1);
      objective[j] = -double(j + 1);
    }
    table.doAddClique(clique.data(), clique.size());
    if (options) options->time_limit = solver->timer_.read() + limit;
    const auto t0 = std::chrono::steady_clock::now();
    table.cliquePartition(objective, clqVars, start, solver);
    seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
            .count();
    std::vector<char> seen(cliqueN, 0);
    bool same = BeersInt(clqVars.size()) == cliqueN;
    for (CliqueVar v : clqVars) {
      if (!same) break;
      same = v.val == 1 && !seen[v.col];
      seen[v.col] = 1;
    }
    return same;
  };
  const bool cliqueSame = oneClique(&runningSolver, &running, 1e6, seconds);
  std::printf("one clique of %d: %d partitions in %.3f s\n",
              int(cliqueN / 2), int(start.size()) - 1, seconds);
  check(cliqueSame && BeersInt(start.size()) == cliqueN / 2 + 2 &&
            seconds > 5 * kLimitSeconds,
        "control: the odd columns are one partition, slower than the limit");
  const bool cliqueStopped =
      oneClique(&runningSolver, &running, kLimitSeconds, seconds);
  std::printf("limit %.3f s after the start: stopped after %.3f s\n",
              kLimitSeconds, seconds);
  check(isTrivial(start, cliqueN) && cliqueStopped,
        "a limit that runs out inside a partition gives the trivial one on "
        "the variables of the input");
}
}  // namespace

int main() {
  using beers_test::check;
  const Case cases[] = {
      // sparse: pair and triple cliques over many columns
      {2000, 1500, 3, 0.6, 0.2, 0.7},
      {3000, 4000, 4, 0.3, 0.0, 1.0},
      // mixed sizes, columns outside the objective
      {800, 600, 12, 0.4, 0.3, 0.5},
      // dense: large cliques, most pivots query
      {300, 200, 60, 0.1, 0.2, 0.9},
      {150, 400, 30, 0.2, 0.0, 1.0},
      // pairs only, many removed
      {1000, 1500, 2, 1.0, 0.4, 0.8},
      // almost no cliques
      {500, 20, 5, 0.5, 0.0, 1.0},
      // more than 34k clique ids: BeersHashTree::find_common missed some
      // common ids there before the fix of upstream PR #3327 (issue #118)
      {4000, 40000, 6, 0.3, 0.1, 1.0, 3, 300},
      {6000, 70000, 5, 0.3, 0.0, 1.0, 2, 500},
      {3000, 90000, 4, 0.2, 0.0, 1.0, 2, 200},
      // distinct weights: equal to the routine before #86
      {2000, 1500, 3, 0.6, 0.2, 0.7, 6, 0, true},
      {800, 600, 12, 0.4, 0.3, 0.5, 6, 0, true},
      {300, 200, 60, 0.1, 0.2, 0.9, 6, 0, true},
      {1000, 1500, 2, 1.0, 0.4, 0.8, 6, 0, true},
      {4000, 40000, 6, 0.3, 0.1, 1.0, 2, 300, true},
  };
  BeersInt numCases = 0, numGreedy = 0, numValid = 0;
  BeersInt numDistinct = 0, numOld = 0, numTies = 0, numCountOk = 0;
  BeersInt numTiesSameAsOld = 0;
  double maxShift = 0.0;
  int64_t totalTies = 0, totalOldTies = 0;
  std::string firstMismatch;
  for (const Case& c : cases) {
    for (BeersUInt seed = 1; seed <= BeersUInt(c.numSeeds); ++seed) {
      ++numCases;
      const CaseResult r = compareCase(c, seed);
      numGreedy += r.sameAsGreedy;
      numValid += r.valid;
      const BeersInt shift = std::abs(r.numPartitions - r.numOldPartitions);
      if (c.distinct) {
        ++numDistinct;
        numOld += r.sameAsOld;
      } else {
        ++numTies;
        numTiesSameAsOld += r.sameAsOld;
        numCountOk += shift <= kMaxCountShift * r.numOldPartitions + 1;
        maxShift = std::max(maxShift, double(shift) / r.numOldPartitions);
        totalTies += r.numPartitions;
        totalOldTies += r.numOldPartitions;
      }
      const bool ok = r.sameAsGreedy && r.valid &&
                      (c.distinct ? r.sameAsOld
                                  : shift <= kMaxCountShift *
                                                     r.numOldPartitions +
                                                 1);
      if (!ok && firstMismatch.empty())
        firstMismatch = "ncols " + std::to_string(c.ncols) + " seed " +
                        std::to_string(seed) + ": " + r.what;
      if (seed == 1)
        std::printf("ncols %d, %d cliques%s: %s\n", int(c.ncols),
                    int(c.numCliques), c.distinct ? ", distinct" : "",
                    r.what.c_str());
    }
  }
  std::printf("%d of %d random tables give the greedy reference\n",
              int(numGreedy), int(numCases));
  std::printf("%d of %d random tables give a valid partition\n",
              int(numValid), int(numCases));
  std::printf("%d of %d tables with distinct weights give the partition "
              "before #86\n",
              int(numOld), int(numDistinct));
  std::printf("%d of %d tables with ties keep the partition count within "
              "%.0f%% + 1 of the one before #86 (largest shift %.1f%%; %d "
              "give the same partition)\n",
              int(numCountOk), int(numTies), 100 * kMaxCountShift,
              100 * maxShift, int(numTiesSameAsOld));
  std::printf("tables with ties: %lld partitions in total, %lld before #86\n",
              (long long)totalTies, (long long)totalOldTies);
  if (!firstMismatch.empty())
    std::printf("first mismatch: %s\n", firstMismatch.c_str());
  check(numGreedy == numCases,
        "the partition equals the greedy reference on every table");
  check(numValid == numCases, "every partition is a valid clique partition");
  check(numOld == numDistinct,
        "with distinct weights the partition equals the one before #86");
  check(numCountOk == numTies &&
            std::abs(double(totalTies - totalOldTies)) <=
                kMaxTotalShift * totalOldTies,
        "with ties the partition count stays close to the one before #86");
  checkHashChunkCollision();
  checkTimeLimit();
  return beers_test::failures ? 1 : 0;
}
