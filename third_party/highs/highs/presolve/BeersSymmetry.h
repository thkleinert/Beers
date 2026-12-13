/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file BeersSymmetry.h
 * @brief Facilities for symmetry detection
 * @author Leona Gottwald
 */

#ifndef PRESOLVE_BEERS_SYMMETRY_H_
#define PRESOLVE_BEERS_SYMMETRY_H_

#include <algorithm>
#include <cstdint>
#include <functional>
#include <map>
#include <utility>
#include <vector>

#include "lp_data/BeersLp.h"
#include "util/BeersDisjointSets.h"
#include "util/BeersHash.h"
#include "util/BeersInt.h"

/// class that is responsible for assigning distinct colors for each distinct
/// double value
class BeersMatrixColoring {
  using u32 = std::uint32_t;

  std::map<double, u32> colorMap;
  double tolerance;

 public:
  // initialize with exact 0.0 and 1.0, to not have differing results due tiny
  // numerical differences on those values
  BeersMatrixColoring(double tolerance)
      : colorMap({{0.0, 1}, {1.0, 2}, {-kBeersInf, 3}, {kBeersInf, 4}}),
        tolerance(tolerance) {}

  u32 color(double value) {
    // iterator points to smallest element in map which fulfills key >= value -
    // tolerance
    auto it = colorMap.lower_bound(value - tolerance);
    // check if there is no such element, or if this element has a key value +
    // tolerance in which case we create a new color and store it with the key
    // value
    if (it == colorMap.end() || it->first > value + tolerance)
      it = colorMap.emplace_hint(it, value,
                                 static_cast<u32>(colorMap.size()) + 1);
    return it->second;
  }
};

class BeersDomain;
class BeersCliqueTable;
struct BeersSymmetries;
struct StabilizerOrbitWorkspace {
  std::vector<BeersInt> orbitPartition;
  std::vector<BeersInt> orbitSize;
  std::vector<BeersInt> linkCompressionStack;
};

struct StabilizerOrbits {
  std::vector<BeersInt> orbitCols;
  std::vector<BeersInt> orbitStarts;
  std::vector<BeersInt> stabilizedCols;
  const BeersSymmetries* symmetries;

  BeersInt orbitalFixing(BeersDomain& domain) const;

  bool isStabilized(BeersInt col) const;
};

struct BeersOrbitopeMatrix {
  enum Type {
    kFull,
    kPacking,
  };
  enum RowPackingStatus : int8_t {
    kRowUndetermined = -1,
    kRowNotPacking = 0,
    kRowPacking = 1,
    kRowPackingNegated = 2,
  };
  BeersInt rowLength;
  BeersInt numRows;
  BeersInt numSetPackingRows;
  BeersHashTable<BeersInt, BeersInt> columnToRow;
  std::vector<RowPackingStatus> rowIsSetPacking;
  std::vector<BeersInt> matrix;

  BeersInt& entry(BeersInt i, BeersInt j) {
    return matrix[i + static_cast<size_t>(j) * numRows];
  }

  const BeersInt& entry(BeersInt i, BeersInt j) const {
    return matrix[i + static_cast<size_t>(j) * numRows];
  }

  BeersInt& operator()(BeersInt i, BeersInt j) { return entry(i, j); }

  const BeersInt& operator()(BeersInt i, BeersInt j) const {
    return entry(i, j);
  }

  BeersInt orbitalFixing(BeersDomain& domain) const;

  void determineOrbitopeType(BeersCliqueTable& cliquetable);

  BeersInt getBranchingColumn(const double* colLower,
                              const double* colUpper, BeersInt col) const;

 private:
  BeersInt orbitalFixingForFullOrbitope(const std::vector<BeersInt>& rows,
                                        BeersDomain& domain) const;

  BeersInt orbitalFixingForPackingOrbitope(const std::vector<BeersInt>& rows,
                                           BeersDomain& domain) const;
};

struct BeersSymmetries {
  std::vector<BeersInt> permutationColumns;
  std::vector<BeersInt> permutations;
  std::vector<BeersInt> orbitPartition;
  std::vector<BeersInt> orbitSize;
  std::vector<BeersInt> columnPosition;
  std::vector<BeersInt> linkCompressionStack;
  std::vector<BeersOrbitopeMatrix> orbitopes;
  BeersHashTable<BeersInt, BeersInt> columnToOrbitope;
  BeersInt numPerms = 0;
  BeersInt numGenerators = 0;

  void clear();
  void mergeOrbits(BeersInt col1, BeersInt col2,
                   std::vector<BeersInt>& orbitPartition,
                   std::vector<BeersInt>& orbitSize,
                   std::vector<BeersInt>& linkCompressionStack);
  void mergeOrbits(BeersInt col1, BeersInt col2) {
    mergeOrbits(col1, col2, orbitPartition, orbitSize, linkCompressionStack);
  }
  BeersInt getOrbit(BeersInt col, std::vector<BeersInt>& orbitPartition,
                    std::vector<BeersInt>& linkCompressionStack);
  BeersInt getOrbit(BeersInt col) {
    return getOrbit(col, orbitPartition, linkCompressionStack);
  }

  BeersInt propagateOrbitopes(BeersDomain& domain) const;

  BeersInt getBranchingColumn(const double* colLower,
                              const double* colUpper, BeersInt col) const {
    if (columnToOrbitope.size() == 0) return col;
    const BeersInt* orbitope = columnToOrbitope.find(col);
    if (!orbitope || orbitopes[*orbitope].numSetPackingRows == 0) return col;

    return orbitopes[*orbitope].getBranchingColumn(colLower, colUpper, col);
  }

  std::shared_ptr<const StabilizerOrbits> computeStabilizerOrbits(
      const BeersDomain& localdom, StabilizerOrbitWorkspace& workspace);
};

class BeersSymmetryDetection {
  using u64 = std::uint64_t;
  using u32 = std::uint32_t;

  const BeersLp* model;
  // compressed graph storage
  std::vector<BeersInt> Gstart;
  std::vector<BeersInt> Gend;
  std::vector<std::pair<BeersInt, BeersUInt>> Gedge;

  std::vector<std::pair<BeersInt, BeersUInt>> edgeBuffer;

  std::vector<BeersInt> currentPartition;
  std::vector<BeersInt> currentPartitionLinks;
  std::vector<BeersInt> vertexToCell;
  std::vector<BeersInt> vertexPosition;
  std::vector<BeersInt> vertexGroundSet;
  std::vector<BeersInt> orbitPartition;
  std::vector<BeersInt> orbitSize;

  std::vector<BeersInt> cellCreationStack;
  std::vector<std::uint8_t> cellInRefinementQueue;
  std::vector<BeersInt> refinementQueue;
  std::vector<BeersInt*> distinguishCands;
  std::vector<BeersInt> automorphisms;

  std::vector<BeersInt> linkCompressionStack;

  std::vector<u32> currNodeCertificate;
  std::vector<u32> firstLeaveCertificate;
  std::vector<u32> bestLeaveCertificate;
  std::vector<BeersInt> firstLeavePartition;
  std::vector<BeersInt> bestLeavePartition;

  BeersHashTable<BeersInt, u32> vertexHash;
  BeersHashTable<std::tuple<BeersInt, BeersInt, BeersUInt>> firstLeaveGraph;
  BeersHashTable<std::tuple<BeersInt, BeersInt, BeersUInt>> bestLeaveGraph;

  BeersInt firstLeavePrefixLen;
  BeersInt bestLeavePrefixLen;
  BeersInt firstPathDepth;
  BeersInt bestPathDepth;

  BeersInt numAutomorphisms;
  BeersInt numCol;
  BeersInt numRow;
  BeersInt numVertices;
  BeersInt numActiveCols;

  // node in the search tree for finding automorphisms
  struct Node {
    BeersInt stackStart;
    BeersInt certificateEnd;
    BeersInt targetCell;
    BeersInt lastDistiguished;
  };

  std::vector<Node> nodeStack;

  // Optional stop (the MIP solver's time limit, issue #127): asked once per
  // kStopCheckWork units of work (vertices and edges the refinement visits,
  // columns and edges a leaf of the search compares), so the clock is read
  // rarely.  The count serves this stop only.  Once it answers true the detection is stopped for good:
  // partitionRefinement() returns at once and the search ends with no
  // symmetries.
  static constexpr int64_t kStopCheckWork = int64_t{1} << 20;
  std::function<bool()> stopCheck;
  int64_t stopWork = 0;
  bool stopped = false;
  bool checkStop(int64_t work);

  BeersInt getCellStart(BeersInt pos);

  void backtrack(BeersInt backtrackStackNewEnd, BeersInt backtrackStackEnd);
  void cleanupBacktrack(BeersInt cellCreationStackPos);

  void switchToNextNode(BeersInt backtrackDepth);

  bool compareCurrentGraph(
      const BeersHashTable<std::tuple<BeersInt, BeersInt, BeersUInt>>&
          otherGraph,
      BeersInt& wrongCell) const;

  void removeFixPoints();
  void initializeGroundSet();
  BeersHashTable<std::tuple<BeersInt, BeersInt, BeersUInt>> dumpCurrentGraph();
  bool mergeOrbits(BeersInt v1, BeersInt v2);
  BeersInt getOrbit(BeersInt vertex);

  void initializeHashValues();
  bool partitionRefinement();
  bool checkStoredAutomorphism(BeersInt vertex) const;
  u32 getVertexHash(BeersInt vertex);
  BeersInt selectTargetCell() const;

  bool updateCellMembership(BeersInt vertex, BeersInt cell,
                            bool markForRefinement = true);
  bool splitCell(BeersInt cell, BeersInt splitPoint);
  void markCellForRefinement(BeersInt cell);

  bool distinguishVertex(BeersInt targetCell);
  bool determineNextToDistinguish();
  void createNode();

  BeersInt cellSize(BeersInt cell) const {
    return currentPartitionLinks[cell] - cell;
  }

  bool isFromBinaryColumn(BeersInt vertex) const;

  struct ComponentData {
    BeersDisjointSets<> components;
    std::vector<BeersInt> componentStarts;
    std::vector<BeersInt> componentSets;
    std::vector<BeersInt> componentNumOrbits;
    std::vector<BeersInt> componentNumber;
    std::vector<BeersInt> permComponentStarts;
    std::vector<BeersInt> permComponents;
    std::vector<BeersInt> firstUnfixed;
    std::vector<BeersInt> numUnfixed;

    BeersInt numComponents() const {
      return static_cast<BeersInt>(componentStarts.size()) - 1;
    }
    BeersInt componentSize(BeersInt component) const {
      return componentStarts[component + 1] - componentStarts[component];
    }

  };

  ComponentData computeComponentData(const BeersSymmetries& symmetries);

  bool isFullOrbitope(const ComponentData& componentData, BeersInt component,
                      BeersSymmetries& symmetries);

 public:
  void loadModelAsGraph(const BeersLp& model, double epsilon);

  // Install the stop that initializeDetection() and run() ask
  // (see kStopCheckWork); without one they never stop early.
  void setStopCheck(std::function<bool()> check) {
    stopCheck = std::move(check);
  }
  // True once the stop has answered true.  A stopped detection holds no
  // usable result: initializeDetection() returned false, or run() returned
  // an empty BeersSymmetries.
  bool wasStopped() const { return stopped; }

  bool initializeDetection();

  void run(BeersSymmetries& symmetries);
};

#endif
