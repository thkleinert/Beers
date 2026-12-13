#include <numeric>

#include "HCheckConfig.h"
#include "catch.hpp"
#include "mip/BeersGFkSolve.h"
#include "util/BeersRandom.h"

const bool dev_run = false;

template <int k>
void testGFkSolve(const std::vector<BeersInt>& Avalue,
                  const std::vector<BeersInt>& Aindex,
                  const std::vector<BeersInt>& Astart, BeersInt numRow) {
  BeersGFkSolve GFkSolve;
  GFkSolve.fromCSC<k>(Avalue, Aindex, Astart, numRow);
  GFkSolve.setRhs<k>(numRow - 1, k - 1);

  BeersInt numCol = Astart.size() - 1;
  BeersInt nnz = Avalue.size();
  for (BeersInt i = 0; i != numCol; ++i) {
    for (BeersInt j = Astart[i]; j != Astart[i + 1]; ++j) {
      BeersInt val = Avalue[j] % k;
      if (val < 0) val += k;
      REQUIRE(val >= 0);
      BeersInt pos = GFkSolve.findNonzero(Aindex[j], i);
      if (val == 0) {
        --nnz;
        REQUIRE(pos == -1);
      } else {
        REQUIRE(pos != -1);
        REQUIRE(GFkSolve.getAvalue()[pos] == (unsigned int)val);
        REQUIRE(GFkSolve.getArow()[pos] == Aindex[j]);
        REQUIRE(GFkSolve.getAcol()[pos] == i);
      }
    }
  }

  REQUIRE(nnz == GFkSolve.numNonzeros());

  GFkSolve.solve<k>(
      [&](const std::vector<BeersGFkSolve::SolutionEntry>& solution,
          int rhsIndex) {
        REQUIRE(rhsIndex == 0);
        BeersInt numSolutionNnz = solution.size();
        if (dev_run)
          printf("solution (k=%d) has %" BEERSINT_FORMAT " nonzeros\n", k,
                 numSolutionNnz);

        std::vector<unsigned int> solSums(numRow);
        for (const auto& solentry : solution) {
          REQUIRE(solentry.weight > 0);
          REQUIRE(solentry.weight < k);
          for (BeersInt j = Astart[solentry.index];
               j != Astart[solentry.index + 1]; ++j) {
            int64_t val =
                (solSums[Aindex[j]] + (Avalue[j] * (int64_t)solentry.weight)) %
                k;
            if (val < 0) val += k;
            solSums[Aindex[j]] = val;
          }
        }

        for (BeersInt i = 0; i < numRow - 1; ++i) REQUIRE(solSums[i] == 0);

        REQUIRE(solSums[numRow - 1] == k - 1);
      });
}

TEST_CASE("GFkSolve", "[mip]") {
  std::vector<BeersInt> Avalue;
  std::vector<BeersInt> Aindex;
  std::vector<BeersInt> Astart;

  BeersRandom randgen;
  BeersInt numRow = 10;
  BeersInt numCol = 100;

  std::vector<BeersInt> rowInds(numRow);
  std::iota(rowInds.begin(), rowInds.end(), 0);

  Astart.push_back(0);

  for (BeersInt i = 0; i != numCol; ++i) {
    randgen.shuffle(rowInds.data(), rowInds.size());
    BeersInt numentry = randgen.integer(5, 11);

    for (BeersInt j = 0; j != numentry; ++j) {
      BeersInt val = randgen.integer(-10000, 10001);
      if (val == 0) ++val;
      Avalue.push_back(randgen.integer(-10000, 10001));
      Aindex.push_back(rowInds[j]);
    }

    Astart.push_back(Avalue.size());
  }

  testGFkSolve<2>(Avalue, Aindex, Astart, numRow);
  testGFkSolve<3>(Avalue, Aindex, Astart, numRow);
  testGFkSolve<5>(Avalue, Aindex, Astart, numRow);
  testGFkSolve<7>(Avalue, Aindex, Astart, numRow);
  testGFkSolve<11>(Avalue, Aindex, Astart, numRow);
}
