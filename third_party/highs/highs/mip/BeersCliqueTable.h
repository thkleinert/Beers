/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_CLIQUE_TABLE_H_
#define BEERS_CLIQUE_TABLE_H_

#include <cstdint>
#include <set>
#include <vector>

#include "lp_data/HConst.h"
#include "util/BeersHash.h"
#include "util/BeersHashTree.h"
#include "util/BeersRandom.h"

class BeersCutPool;
class BeersDomain;
class BeersMipSolver;
class BeersLp;

namespace presolve {
class BeersPostsolveStack;
}

class BeersCliqueTable {
 public:
  struct CliqueVar {
#ifdef BEERSINT64
    BeersUInt col : 63;
    BeersUInt val : 1;
#else
    BeersUInt col : 31;
    BeersUInt val : 1;
#endif

    BeersInt index() const { return 2 * col + val; }

    double weight(const std::vector<double>& sol) const {
      return val ? sol[col] : 1.0 - sol[col];
    }

    CliqueVar complement() const { return CliqueVar(col, 1 - val); }

    bool operator==(const CliqueVar& other) const {
      return index() == other.index();
    }

    CliqueVar(BeersInt col, BeersInt val) : col(col), val(val) {}
    CliqueVar() = default;
  };
  struct Clique {
    BeersInt start;
    BeersInt end;
    BeersInt origin;
    BeersInt numZeroFixed;
    bool equality;
    BeersInt numActive() const { return end - start - numZeroFixed; }
  };

  struct Substitution {
    BeersInt substcol;
    CliqueVar replace;
  };

 private:
  std::vector<CliqueVar> cliqueentries;

  std::vector<BeersHashTree<BeersInt, BeersInt>> invertedHashList;
  std::vector<BeersHashTree<BeersInt>> invertedHashListSizeTwo;
  BeersHashTable<std::pair<CliqueVar, CliqueVar>, BeersInt> sizeTwoCliques;
  // the clique table may contain several size-two cliques on the same edge;
  // sizeTwoCliques stores one of them, and all of them are kept in a doubly
  // linked list (indexed by clique id, -1 marks the ends)
  struct SizeTwoLinks {
    BeersInt prev;
    BeersInt next;
  };
  std::vector<SizeTwoLinks> sizeTwoLinks;

  std::set<std::pair<BeersInt, BeersInt>> freespaces;
  std::vector<BeersInt> freeslots;
  std::vector<Clique> cliques;
  std::vector<BeersInt> numcliquesvar;
  std::vector<CliqueVar> infeasvertexstack;

  std::vector<BeersInt> colsubstituted;
  std::vector<Substitution> substitutions;
  std::vector<BeersInt> deletedrows;
  std::vector<std::pair<BeersInt, CliqueVar>> cliqueextensions;
  std::vector<uint8_t> iscandidate;
  std::vector<uint8_t> colDeleted;
  std::vector<uint32_t> cliquehits;
  std::vector<BeersInt> cliquehitinds;

  // BeersHashTable<std::pair<CliqueVar, CliqueVar>> invertedEdgeCache;

  BeersRandom randgen;
  BeersInt nfixings;
  BeersInt numEntries;
  BeersInt maxEntries;
  BeersInt minEntriesForParallelism;
  bool inPresolve;
  bool allowParallel;

  void unlink(BeersInt pos, BeersInt cliqueid);

  void link(BeersInt pos, BeersInt cliqueid);

  BeersInt findCommonCliqueId(int64_t& numQueries, CliqueVar v1,
                              CliqueVar v2) const;

  BeersInt findCommonCliqueId(CliqueVar v1, CliqueVar v2) {
    return findCommonCliqueId(numNeighbourhoodQueries, v1, v2);
  }

  BeersInt runCliqueSubsumption(const BeersDomain& globaldom,
                                std::vector<CliqueVar>& clique);

  void cliqueSubsumption(const std::vector<CliqueVar>& clique, bool& redundant,
                         BeersInt& dominatingOrigin,
                         std::function<void(BeersInt)> removeCliqueCallback);

  void collectCliques(const std::vector<CliqueVar>& clique);

  struct BronKerboschData {
    const std::vector<double>& sol;
    std::vector<CliqueVar> P;
    std::vector<CliqueVar> R;
    std::vector<CliqueVar> Z;
    std::vector<std::vector<CliqueVar>> cliques;
    std::vector<BeersInt> neighbourhoodInds;

    double wR = 0.0;
    double minW = 1.05;
    double feastol = 1e-6;
    BeersInt ncalls = 0;
    BeersInt maxcalls = 10000;
    BeersInt maxcliques = 100;
    int64_t maxNeighbourhoodQueries = std::numeric_limits<int64_t>::max();
    int64_t numNeighbourhoodQueries = 0;

    bool stop() const {
      return maxcalls == ncalls || int(cliques.size()) == maxcliques ||
             numNeighbourhoodQueries > maxNeighbourhoodQueries;
    }

    BronKerboschData(const std::vector<double>& sol) : sol(sol) {}
  };

  void bronKerboschRecurse(BronKerboschData& data, BeersInt Plen,
                           const CliqueVar* X, BeersInt Xlen) const;

  void extractCliques(const BeersMipSolver& mipsolver,
                      std::vector<BeersInt>& inds, std::vector<double>& vals,
                      std::vector<int8_t>& complementation, double rhs,
                      BeersInt nbin, std::vector<BeersInt>& perm,
                      std::vector<CliqueVar>& clique, double feastol);

  void processInfeasibleVertices(BeersDomain& domain);

  void propagateAndCleanup(BeersDomain& globaldom);

  // add / remove a size-two clique to / from the cliques on its edge; do
  // nothing for other cliques
  void addSizeTwoClique(BeersInt cliqueid);

  void removeSizeTwoClique(BeersInt cliqueid);

  void queryNeighbourhood(std::vector<BeersInt>& neighbourhoodInds,
                          int64_t& numNeighbourhoodqueries, CliqueVar v,
                          CliqueVar* q, BeersInt N) const;

 public:
  int64_t numNeighbourhoodQueries;

  BeersCliqueTable(BeersInt ncols) {
    invertedHashList.resize(2 * static_cast<size_t>(ncols));
    invertedHashListSizeTwo.resize(2 * static_cast<size_t>(ncols));
    numcliquesvar.resize(2 * static_cast<size_t>(ncols), 0);
    colsubstituted.resize(ncols);
    colDeleted.resize(ncols, false);
    nfixings = 0;
    numNeighbourhoodQueries = 0;
    numEntries = 0;
    maxEntries = kBeersIInf;
    minEntriesForParallelism = kBeersIInf;
    inPresolve = false;
    allowParallel = true;
  }

  void setPresolveFlag(bool inPresolve) { this->inPresolve = inPresolve; }

  BeersInt getNumEntries() const { return numEntries; }

  BeersRandom& getRandgen() { return randgen; }

  int64_t& getNumNeighbourhoodQueries() { return numNeighbourhoodQueries; }

  BeersInt partitionNeighbourhood(std::vector<BeersInt>& neighbourhoodInds,
                                  int64_t& numNeighbourhoodqueries, CliqueVar v,
                                  CliqueVar* q, BeersInt N) const;

  BeersInt shrinkToNeighbourhood(std::vector<BeersInt>& neighbourhoodInds,
                                 int64_t& numNeighbourhoodqueries, CliqueVar v,
                                 CliqueVar* q, BeersInt N);

  bool fixCol(BeersDomain& globaldom, CliqueVar v,
              bool doProcessInfeasibleVertices = false);

  bool processNewEdge(BeersDomain& globaldom, CliqueVar v1, CliqueVar v2);

  void doAddClique(const CliqueVar* cliquevars, BeersInt numcliquevars,
                   bool equality = false, BeersInt origin = kBeersIInf);

  void addClique(const BeersMipSolver& mipsolver, CliqueVar* cliquevars,
                 BeersInt numcliquevars, bool equality = false,
                 BeersInt origin = kBeersIInf);

  void removeClique(BeersInt cliqueid);

  void fixLastActiveAndRemove(BeersDomain& globaldom, BeersInt cliqueid);

  void resolveSubstitution(CliqueVar& v) const;

  void resolveSubstitution(BeersInt& col, double& val, double& rhs) const;

  std::vector<BeersInt>& getDeletedRows() { return deletedrows; }

  const std::vector<BeersInt>& getDeletedRows() const { return deletedrows; }

  std::vector<Substitution>& getSubstitutions() { return substitutions; }

  const std::vector<Substitution>& getSubstitutions() const {
    return substitutions;
  }

  const Substitution* getSubstitution(BeersInt col) const {
    return colsubstituted[col] ? &substitutions[colsubstituted[col] - 1]
                               : nullptr;
  }

  std::vector<std::pair<BeersInt, CliqueVar>>& getCliqueExtensions() {
    return cliqueextensions;
  }

  const std::vector<std::pair<BeersInt, CliqueVar>>& getCliqueExtensions()
      const {
    return cliqueextensions;
  }

  void setMaxEntries(BeersInt numNz) {
    this->maxEntries = 2000000 + 10 * numNz;
  }

  void setMinEntriesForParallelism(BeersInt minEntriesForParallelism) {
    this->minEntriesForParallelism = minEntriesForParallelism;
  }

  bool isFull() const { return numEntries >= maxEntries; }

  void cliquePartition(std::vector<CliqueVar>& clqVars,
                       std::vector<BeersInt>& partitionStart);

  // The greedy partition finds each pivot's neighbours among the remaining
  // variables either by querying every one of them or, when that is
  // cheaper, by walking an index of the pivot's own cliques built once per
  // call; both give the same partition.  The remaining variables are still
  // re-sorted after every partition in which a pivot found a neighbour (an
  // unstable sort, so the order of ties is part of the output), which is
  // quadratic on many such partitions with far-apart members.  With a
  // mipsolver it stops
  // at the solve's time limit and returns the trivial partition (every
  // variable on its own), which is always valid.
  void cliquePartition(const std::vector<double>& objective,
                       std::vector<CliqueVar>& clqVars,
                       std::vector<BeersInt>& partitionStart,
                       const BeersMipSolver* mipsolver = nullptr);

  bool foundCover(BeersDomain& globaldom, CliqueVar v1, CliqueVar v2);

  void extractCliques(BeersMipSolver& mipsolver, bool transformRows = true);

  void extractCliquesFromCut(const BeersMipSolver& mipsolver,
                             const BeersInt* inds, const double* vals,
                             BeersInt len, double rhs);

  void extractObjCliques(BeersMipSolver& mipsolver);

  void vertexInfeasible(BeersDomain& globaldom, BeersInt col, BeersInt val);

  bool haveCommonClique(CliqueVar v1, CliqueVar v2) {
    if (v1.col == v2.col) return false;
    return findCommonCliqueId(v1, v2) != -1;
  }

  bool haveCommonClique(int64_t& numQueries, CliqueVar v1, CliqueVar v2) const {
    if (v1.col == v2.col) return false;
    return findCommonCliqueId(numQueries, v1, v2) != -1;
  }

  std::pair<const CliqueVar*, BeersInt> findCommonClique(CliqueVar v1,
                                                         CliqueVar v2) {
    std::pair<const CliqueVar*, BeersInt> c{nullptr, 0};
    if (v1 == v2) return c;
    BeersInt clq = findCommonCliqueId(v1, v2);
    if (clq == -1) return c;

    c.first = &cliqueentries[cliques[clq].start];
    c.second = cliques[clq].end - cliques[clq].start;
    return c;
  }

  void separateCliques(const BeersMipSolver& mipsolver,
                       const std::vector<double>& sol, BeersCutPool& cutpool,
                       double feastol, BeersRandom& randgen,
                       int64_t& localNumNeighbourhoodQueries);

  std::vector<std::vector<CliqueVar>> separateCliques(
      const std::vector<double>& sol, const BeersDomain& globaldom,
      double feastol);

  std::vector<std::vector<CliqueVar>> computeMaximalCliques(
      const std::vector<CliqueVar>& vars, double feastol);

  void cleanupFixed(BeersDomain& globaldom);

  void addImplications(BeersDomain& domain, BeersInt col, BeersInt val);

  BeersInt getNumImplications(BeersInt col) const;

  BeersInt getNumImplications(BeersInt col, bool val) const;

  void runCliqueMerging(BeersDomain& globaldomain);

  void runCliqueMerging(BeersDomain& globaldomain,
                        std::vector<CliqueVar>& clique, bool equation = false);

  void rebuild(BeersInt ncols,
               const presolve::BeersPostsolveStack& postSolveStack,
               const BeersDomain& globaldomain,
               const std::vector<BeersInt>& cIndex,
               const std::vector<BeersInt>& rIndex);

  void buildFrom(const BeersLp* origModel, const BeersCliqueTable& init);

  BeersInt numCliques() const { return cliques.size() - freeslots.size(); }

  BeersInt numCliques(CliqueVar v) const { return numcliquesvar[v.index()]; }

  BeersInt numCliques(BeersInt col, bool val) const {
    return numcliquesvar[CliqueVar(col, val).index()];
  }

  void setAllowParallel(const bool allowParallel) {
    this->allowParallel = allowParallel;
  }
};

#endif
