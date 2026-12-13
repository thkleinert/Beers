// Validity of cuts and domain reductions (upstream HiGHS #3177, #3179,
// #3220, #3320, #3540, #3241 with #3474 and #3481).
//
// Part 1 (#3177): the cut transformation went on substituting a variable
// bound that cleanupVub/Vlb had just found redundant.  issue-3170.mps has
// the minimum -21446579.3647.
//
// Part 2 (#3179): the path separator untransforms a path cut once, but a
// column could be substituted with different bounds in different rows of
// the path.  issue-3171.mps has the minimum 42215.5250005.
//
// Part 3 (#3220): an equality clique left with one free member was removed
// without fixing that member.  The clique table is driven directly: after
// four members of x0 + ... + x4 = 1 are fixed to their inactive value, the
// fifth must be fixed to its active value.
//
// Part 4 (#3320): new bounds of integer columns are rounded.  The model of
// upstream's implied-integer-bound-rounding test has the minimum
// -48401/1614 with and without presolve.
//
// Part 5 (#3540): removing one of two size-two cliques on the same edge
// must keep the edge for the other.
//
// Part 6 (#3241, #3474, #3481): root reduced-cost lurking bounds on integer
// columns with huge or infinite bounds: no stall, no cast outside the
// BeersInt range, and the bounds stay in range.  Before the fix the call
// with the upper bound 1e19 did not return.
#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "Beers.h"
#include "TestUtil.hpp"
#include "mip/BeersCliqueTable.h"
#include "mip/BeersDomain.h"
#include "mip/BeersMipSolver.h"
#include "mip/BeersMipSolverData.h"

namespace {

bool objectiveNear(double obj, double ref) {
  return std::fabs(obj - ref) <= 1e-6 * std::max(1.0, std::fabs(ref));
}

void solveFile(const char* path, const char* name, double optimum,
               const std::vector<std::string>& presolves) {
  for (const char* simplex : {"highs", "beers-lp"}) {
    for (const std::string& presolve : presolves) {
      Beers beers;
      beers.setOptionValue("output_flag", false);
      if (beers.readModel(path) != BeersStatus::kOk) {
        beers_test::check(false, std::string("read ") + name);
        return;
      }
      beers.setOptionValue("mip_rel_gap", 0.0);
      beers.setOptionValue("mip_abs_gap", 0.0);
      beers.setOptionValue("presolve", presolve);
      beers.setOptionValue("bilevel_simplex_solver", std::string(simplex));
      beers.run();
      const double obj = beers.getInfo().objective_function_value;
      std::printf("%s %s presolve %s: %s, objective %.10g\n", name, simplex,
                  presolve.c_str(),
                  beers.modelStatusToString(beers.getModelStatus()).c_str(),
                  obj);
      beers_test::check(
          beers.getModelStatus() == BeersModelStatus::kOptimal &&
              objectiveNear(obj, optimum),
          std::string(name) + " reaches the optimum with " + simplex +
              " presolve " + presolve);
      beers.resetGlobalScheduler(true);
    }
  }
}

// A mipsolver over n binaries without rows, with its clique table and
// domain set up, as upstream's clique tests build it.
struct CliqueHarness {
  BeersLp lp;
  Beers beers;
  std::unique_ptr<BeersCallback> callback;
  BeersSolution solution;
  std::unique_ptr<BeersMipSolver> mipsolver;
  explicit CliqueHarness(BeersInt n) {
    lp.num_col_ = n;
    lp.num_row_ = 0;
    lp.col_cost_.assign(n, 0.0);
    lp.col_lower_.assign(n, 0.0);
    lp.col_upper_.assign(n, 1.0);
    lp.integrality_.assign(n, BeersVarType::kInteger);
    lp.a_matrix_.start_.assign(n + 1, 0);
    beers.setOptionValue("output_flag", false);
    beers.passModel(lp);
    callback.reset(new BeersCallback(&beers));
    mipsolver.reset(
        new BeersMipSolver(*callback, beers.getOptions(), lp, solution));
    mipsolver->mipdata_ = std::unique_ptr<BeersMipSolverData>(
        new BeersMipSolverData(*mipsolver));
    mipsolver->mipdata_->feastol = 1e-6;
    mipsolver->mipdata_->setupDomainPropagation();
  }
};

void checkEqualityCliqueFixing() {
  for (BeersInt activeVal : {1, 0}) {
    CliqueHarness h(5);
    BeersCliqueTable& cliquetable = h.mipsolver->mipdata_->cliquetable;
    BeersDomain& domain = h.mipsolver->mipdata_->getDomain();
    std::vector<BeersCliqueTable::CliqueVar> clique;
    for (BeersInt i = 0; i < 5; ++i) clique.emplace_back(i, activeVal);
    cliquetable.doAddClique(clique.data(), 5, true);
    cliquetable.setPresolveFlag(true);
    for (BeersInt i = 0; i < 4; ++i) {
      domain.fixCol(i, activeVal ? 0.0 : 1.0);
      cliquetable.vertexInfeasible(domain, i, activeVal);
    }
    const double expected = activeVal ? 1.0 : 0.0;
    std::printf("equality clique, active value %d: x4 in [%g, %g]\n",
                int(activeVal), domain.col_lower_[4], domain.col_upper_[4]);
    beers_test::check(domain.isFixed(4) && domain.col_lower_[4] == expected,
                      "the last free member of an equality clique with "
                      "active value " +
                          std::to_string(activeVal) + " is fixed");
    h.beers.resetGlobalScheduler(true);
  }
}

void checkIntegerBoundRounding() {
  BeersLp lp;
  lp.num_col_ = 6;
  lp.num_row_ = 6;
  lp.sense_ = ObjSense::kMinimize;
  lp.offset_ = -4;
  lp.col_cost_ = {5, 0, 0, 0, 0, -2.5};
  lp.col_lower_ = {-kBeersInf, -kBeersInf, 0, -kBeersInf, -kBeersInf, -10};
  lp.col_upper_ = {6, 4.5, 1, 6.25, 10, kBeersInf};
  lp.row_lower_ = {-kBeersInf, -kBeersInf, 40, -30, -kBeersInf, -28.5};
  lp.row_upper_ = {kBeersInf, 2, 40, -30, 0.5, kBeersInf};
  lp.integrality_ = {BeersVarType::kInteger,    BeersVarType::kContinuous,
                     BeersVarType::kInteger,    BeersVarType::kContinuous,
                     BeersVarType::kContinuous, BeersVarType::kContinuous};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 3, 7, 10, 13, 15, 19};
  lp.a_matrix_.index_ = {0, 2, 3, 1, 2, 3, 5, 1, 2, 3,
                         2, 3, 5, 1, 3, 1, 2, 3, 5};
  lp.a_matrix_.value_ = {1.5, 7, 1, -1, -1.0 / 3, 2, 0.5, -1.0 / 3, 1, -5,
                         -1, -9, 3, 1, 1, 1, -1, -1, -20};
  const double optimum = -48401.0 / 1614.0;
  for (const char* simplex : {"highs", "beers-lp"}) {
    for (const std::string presolve : {"on", "off"}) {
      Beers beers;
      beers.setOptionValue("output_flag", false);
      beers.passModel(lp);
      beers.setOptionValue("presolve", presolve);
      beers.setOptionValue("bilevel_simplex_solver", std::string(simplex));
      beers.run();
      const double obj = beers.getInfo().objective_function_value;
      std::printf("integer bound rounding %s presolve %s: %s, objective %.10g\n",
                  simplex, presolve.c_str(),
                  beers.modelStatusToString(beers.getModelStatus()).c_str(),
                  obj);
      beers_test::check(beers.getModelStatus() == BeersModelStatus::kOptimal &&
                            objectiveNear(obj, optimum),
                        std::string("integer bound rounding model with ") +
                            simplex + " presolve " + presolve);
      beers.resetGlobalScheduler(true);
    }
  }
}

void checkDuplicateSizeTwoCliques() {
  BeersCliqueTable::CliqueVar edge[] = {{0, 1}, {1, 1}};
  BeersCliqueTable::CliqueVar otherEdge[] = {{0, 1}, {2, 1}};
  {
    // remove the clique added last, then the first
    BeersCliqueTable cliquetable(3);
    cliquetable.doAddClique(edge, 2);
    cliquetable.doAddClique(edge, 2);
    beers_test::check(cliquetable.numCliques() == 2,
                      "two identical size-two cliques are kept");
    cliquetable.removeClique(1);
    beers_test::check(cliquetable.haveCommonClique(edge[0], edge[1]),
                      "the edge stays after removing the later duplicate");
    cliquetable.removeClique(0);
    beers_test::check(!cliquetable.haveCommonClique(edge[0], edge[1]),
                      "the edge goes with the last duplicate");
  }
  {
    // remove the clique added first, with another edge in between
    BeersCliqueTable cliquetable(3);
    cliquetable.doAddClique(edge, 2);
    cliquetable.doAddClique(otherEdge, 2);
    cliquetable.doAddClique(edge, 2);
    cliquetable.removeClique(0);
    beers_test::check(cliquetable.haveCommonClique(edge[0], edge[1]),
                      "the edge stays after removing the earlier duplicate");
    beers_test::check(
        cliquetable.haveCommonClique(otherEdge[0], otherEdge[1]),
        "an unrelated edge stays");
    cliquetable.removeClique(2);
    beers_test::check(!cliquetable.haveCommonClique(edge[0], edge[1]),
                      "the edge goes with the remaining duplicate");
    beers_test::check(
        cliquetable.haveCommonClique(otherEdge[0], otherEdge[1]),
        "the unrelated edge still stays");
  }
}

std::vector<std::pair<double, BeersDomainChange>> lurkingBounds(
    double lower, double upper, double redcost) {
  BeersLp lp;
  lp.num_col_ = 1;
  lp.num_row_ = 0;
  lp.sense_ = ObjSense::kMinimize;
  lp.col_cost_ = {redcost};
  lp.col_lower_ = {lower};
  lp.col_upper_ = {upper};
  lp.integrality_ = {BeersVarType::kInteger};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 0};
  Beers beers;
  beers.setOptionValue("output_flag", false);
  beers.passModel(lp);
  BeersCallback callback(&beers);
  BeersSolution solution;
  BeersMipSolver mipsolver(callback, beers.getOptions(), lp, solution);
  mipsolver.mipdata_ =
      std::unique_ptr<BeersMipSolverData>(new BeersMipSolverData(mipsolver));
  mipsolver.mipdata_->feastol = 1e-6;
  mipsolver.mipdata_->lower_bound = 0.0;
  mipsolver.mipdata_->setupDomainPropagation();
  mipsolver.mipdata_->integral_cols.push_back(0);
  std::vector<double> lpredcost = {redcost};
  mipsolver.mipdata_->redcostfixing.addRootRedcost(mipsolver, lpredcost, 0.0);
  auto result = mipsolver.mipdata_->redcostfixing.getLurkingBounds(
      mipsolver, mipsolver.mipdata_->getDomain());
  beers.resetGlobalScheduler(true);
  return result;
}

void checkLurkingBounds() {
  bool ok = true;
  auto lb = lurkingBounds(0.0, 10.0, 1.0);
  ok = ok && !lb.empty();
  for (const auto& b : lb)
    ok = ok && b.second.boundtype == BeersBoundType::kUpper &&
         b.second.boundval >= 0.0 && b.second.boundval <= 9.0;
  beers_test::check(ok, "lurking upper bounds lie between finite bounds");
  ok = true;
  lb = lurkingBounds(-10.0, 0.0, -1.0);
  ok = ok && !lb.empty();
  for (const auto& b : lb)
    ok = ok && b.second.boundtype == BeersBoundType::kLower &&
         b.second.boundval >= -9.0 && b.second.boundval <= 0.0;
  beers_test::check(ok, "lurking lower bounds lie between finite bounds");
  beers_test::check(!lurkingBounds(0.0, 1e19, 1.0).empty() &&
                        !lurkingBounds(-1e19, 0.0, -1.0).empty(),
                    "an other bound beyond the HighsInt range is treated "
                    "as infinite");
  beers_test::check(lurkingBounds(1e16, 1e19, 1.0).empty() &&
                        lurkingBounds(-1e19, -1e16, -1.0).empty() &&
                        lurkingBounds(-kBeersInf, 0.0, 1.0).empty() &&
                        lurkingBounds(0.0, kBeersInf, -1.0).empty(),
                    "no lurking bounds from a bound that cannot be handled");
  ok = true;
  for (const auto& b :
       lurkingBounds(static_cast<double>(kBeersIInf - 10), 1e19, 1.0))
    ok = ok && b.second.boundval <= static_cast<double>(kBeersIInf);
  for (const auto& b :
       lurkingBounds(-1e19, -static_cast<double>(kBeersIInf - 10), -1.0))
    ok = ok && b.second.boundval >= -static_cast<double>(kBeersIInf);
  beers_test::check(ok, "lurking bounds stay in the HighsInt range");
}

}  // namespace

int main() {
  solveFile(BEERS_ISSUE3170_MPS, "issue-3170", -21446579.3647, {"off", "on"});
  solveFile(BEERS_ISSUE3171_MPS, "issue-3171", 42215.5250005, {"on"});
  checkEqualityCliqueFixing();
  checkIntegerBoundRounding();
  checkDuplicateSizeTwoCliques();
  checkLurkingBounds();
  return beers_test::failures ? 1 : 0;
}
