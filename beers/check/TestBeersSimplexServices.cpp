// The services of the Beers LP engine as a Beers object's simplex solver
// (BeersSimplex) beyond its solves, against the built-in simplex:
//  - the basis condition estimate and its exact value;
//  - the statistics record the report reads;
//  - the services the engine leaves unavailable answer as documented.
// Available under the MIT License; see LICENSE.
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "Beers.h"
#include "beers/check/BeersTestLp.h"
#include "beers/lp_iface/BeersSimplex.h"
#include "catch.hpp"

namespace {

const bool dev_run = false;

std::string instance(const std::string& model) {
  return std::string(BEERS_CHECK_LP_DIR) + "/" + model + ".mps";
}

// One thread: run() refuses threads = 1 on a task scheduler of another
// width (Beers::initializeMultiThreading), and the scheduler is the
// process's, so one a case before left behind is shut down first.
void select(Beers& h, const std::string& solver) {
  Beers::resetGlobalScheduler(true);
  REQUIRE(h.setOptionValue("bilevel_simplex_solver", solver) ==
          BeersStatus::kOk);
  REQUIRE(h.setOptionValue("output_flag", false) == BeersStatus::kOk);
  REQUIRE(h.setOptionValue("threads", 1) == BeersStatus::kOk);
}

const BeersSimplex& engineOf(const Beers& h) {
  const BeersSimplex* engine =
      dynamic_cast<const BeersSimplex*>(&h.simplexSolver());
  REQUIRE(engine != nullptr);
  return *engine;
}

void load(Beers& h, const std::string& model, const bool maximise) {
  REQUIRE(h.readModel(instance(model)) != BeersStatus::kError);
  if (maximise)
    REQUIRE(h.changeObjectiveSense(ObjSense::kMaximize) == BeersStatus::kOk);
}

}  // namespace

// The basis condition (getKappa) on the same basis: the exact value
// ||B^-1||_1 ||B||_1 equals the built-in's within rounding, and Hager's
// estimate is at most the exact value. The routes' live factor (a routed
// LP after a hinted solve) gives the exact value of its basis.
TEST_CASE("beers-simplex-basis-condition", "[beers_simplex_services]") {
  for (const std::string& model :
       {"afiro", "adlittle", "avgas", "israel", "shell", "etamacro"}) {
    INFO("model " << model);
    Beers builtin, engine;
    select(builtin, "highs");
    select(engine, "beers-lp");
    load(builtin, model, false);
    load(engine, model, false);
    REQUIRE(builtin.setOptionValue("presolve", "off") == BeersStatus::kOk);
    REQUIRE(engine.setOptionValue("presolve", "off") == BeersStatus::kOk);
    builtin.run();
    REQUIRE(builtin.getModelStatus() == BeersModelStatus::kOptimal);
    // The engine factors the built-in's optimal basis
    REQUIRE(engine.setBasis(builtin.getBasis()) == BeersStatus::kOk);
    engine.run();
    REQUIRE(engine.getModelStatus() == BeersModelStatus::kOptimal);
    if (engine.getBasis().col_status != builtin.getBasis().col_status ||
        engine.getBasis().row_status != builtin.getBasis().row_status)
      continue;
    double builtin_exact = 0, builtin_estimate = 0, engine_exact = 0,
           engine_estimate = 0;
    REQUIRE(builtin.getKappa(builtin_exact, true) == BeersStatus::kOk);
    REQUIRE(builtin.getKappa(builtin_estimate, false) == BeersStatus::kOk);
    REQUIRE(engine.getKappa(engine_exact, true) == BeersStatus::kOk);
    REQUIRE(engine.getKappa(engine_estimate, false) == BeersStatus::kOk);
    if (dev_run)
      printf("%-10s exact %.10g / %.10g estimate %.10g / %.10g\n",
             model.c_str(), engine_exact, builtin_exact, engine_estimate,
             builtin_estimate);
    REQUIRE(std::fabs(engine_exact - builtin_exact) <=
            1e-6 * builtin_exact);
    REQUIRE(engine_estimate <= engine_exact * (1 + 1e-9));
    REQUIRE(engine_estimate > 0);
  }

  // The routes' live factor
  Beers host;
  select(host, "beers-lp");
  std::unique_ptr<BeersTestLp> lp = makeRoutedTestLp(host.getOptions());
  Beers reader;
  select(reader, "beers-lp");
  load(reader, "adlittle", false);
  REQUIRE(lp->loadBeersLp(reader.getLp()) == LpReturn::kOk);
  LpSolveRequest request;
  request.hints = kLpHintBilevelPairTree;
  request.method = LpMethod::kDualSimplex;
  LpSolveResult result;
  REQUIRE(lp->solve(request, result) == LpReturn::kOk);
  REQUIRE(result.status == LpStatus::kOptimal);
  const BeersSimplex* routed =
      dynamic_cast<const BeersSimplex*>(&lp->beers().simplexSolver());
  REQUIRE(routed != nullptr);
  REQUIRE(routed->routes() != nullptr);
  REQUIRE(routed->routes()->hasLive());
  double live_exact = 0, live_estimate = 0;
  REQUIRE(lp->beers().getKappa(live_exact, true) == BeersStatus::kOk);
  REQUIRE(lp->beers().getKappa(live_estimate, false) == BeersStatus::kOk);
  REQUIRE(live_estimate == live_exact);
  // The same basis factored by an engine of its own
  Beers own;
  select(own, "beers-lp");
  load(own, "adlittle", false);
  REQUIRE(own.setOptionValue("presolve", "off") == BeersStatus::kOk);
  REQUIRE(own.setBasis(lp->beers().getBasis()) == BeersStatus::kOk);
  own.run();
  REQUIRE(own.getBasis().col_status == lp->beers().getBasis().col_status);
  double own_exact = 0;
  REQUIRE(own.getKappa(own_exact, true) == BeersStatus::kOk);
  if (dev_run)
    printf("routes exact %.10g own exact %.10g\n", live_exact, own_exact);
  REQUIRE(std::isfinite(live_exact));
  REQUIRE(std::fabs(live_exact - own_exact) <= 1e-6 * own_exact);
}

// The statistics record of the last solve: valid after a solve, the
// solve's own iterations (a second solve does not add the first one's),
// factor builds, fill and basis matrix entries; the engine measures no
// densities. The report prints the record.
TEST_CASE("beers-simplex-stats", "[beers_simplex_services]") {
  Beers h;
  select(h, "beers-lp");
  const BeersSimplexStats& stats = h.getSimplexStats();
  REQUIRE(!stats.valid);
  load(h, "adlittle", false);
  REQUIRE(h.setOptionValue("presolve", "off") == BeersStatus::kOk);
  REQUIRE(h.run() == BeersStatus::kOk);
  REQUIRE(stats.valid);
  REQUIRE(stats.iteration_count > 0);
  REQUIRE(stats.iteration_count == h.getInfo().simplex_iteration_count);
  REQUIRE(stats.num_invert > 0);
  REQUIRE(stats.last_invert_num_el > 0);
  REQUIRE(stats.last_factored_basis_num_el >= h.getNumRow());
  REQUIRE(stats.col_aq_density == 0);
  REQUIRE(stats.row_DSE_density == 0);
  // A warm re-solve after a cost change: its own iterations only
  const double cost = h.getLp().col_cost_[0];
  REQUIRE(h.changeColCost(0, cost + 100) == BeersStatus::kOk);
  REQUIRE(h.run() == BeersStatus::kOk);
  REQUIRE(stats.valid);
  REQUIRE(stats.iteration_count == h.getInfo().simplex_iteration_count);
  // Cleared with the solver data, as the built-in's record
  for (const char* selector : {"highs", "beers-lp"}) {
    INFO("selector " << selector);
    Beers c;
    select(c, selector);
    load(c, "adlittle", false);
    REQUIRE(c.run() == BeersStatus::kOk);
    REQUIRE(c.getSimplexStats().valid);
    REQUIRE(c.clearSolver() == BeersStatus::kOk);
    REQUIRE(!c.getSimplexStats().valid);
  }
  // The presolved run: the record is of the clean-up solve of the
  // original LP, the last solve
  Beers p;
  select(p, "beers-lp");
  load(p, "adlittle", false);
  REQUIRE(p.run() == BeersStatus::kOk);
  REQUIRE(p.getSimplexStats().valid);
  REQUIRE(p.getSimplexStats().iteration_count <=
          p.getInfo().simplex_iteration_count);
  const std::string file = "beers-simplex-stats.txt";
  std::FILE* f = std::fopen(file.c_str(), "w");
  REQUIRE(f != nullptr);
  h.reportSimplexStats(f);
  std::fclose(f);
  f = std::fopen(file.c_str(), "r");
  REQUIRE(f != nullptr);
  char buffer[4096];
  const size_t got = std::fread(buffer, 1, sizeof(buffer) - 1, f);
  std::fclose(f);
  std::remove(file.c_str());
  buffer[got] = 0;
  REQUIRE(std::string(buffer).find("iteration_count") != std::string::npos);
  REQUIRE(std::string(buffer).find("valid                      = 1") !=
          std::string::npos);
}

// Under simplex_strategy = primal the record counts the solve's
// iterations whichever loop made them (the engine counts its primal
// iterations apart from its dual ones).
TEST_CASE("beers-simplex-stats-primal", "[beers_simplex_services]") {
  Beers h;
  select(h, "beers-lp");
  load(h, "afiro", false);
  REQUIRE(h.setOptionValue("presolve", "off") == BeersStatus::kOk);
  REQUIRE(h.setOptionValue("simplex_strategy", kSimplexStrategyPrimal) ==
          BeersStatus::kOk);
  REQUIRE(h.run() == BeersStatus::kOk);
  REQUIRE(h.getSimplexStats().valid);
  REQUIRE(h.getInfo().simplex_iteration_count > 0);
  REQUIRE(h.getSimplexStats().iteration_count ==
          h.getInfo().simplex_iteration_count);
}

namespace {
// Rows of B^-1 by position, squared norms: the exact dual steepest-edge
// weights of the object's basis matrix
std::vector<double> exactWeights(Beers& h) {
  const BeersInt m = h.getNumRow();
  std::vector<double> weights(static_cast<size_t>(m), 0.0);
  std::vector<double> row(static_cast<size_t>(m), 0.0);
  for (BeersInt r = 0; r < m; ++r) {
    REQUIRE(h.getBasisInverseRow(r, row.data()) == BeersStatus::kOk);
    for (const double v : row) weights[size_t(r)] += v * v;
  }
  return weights;
}
}  // namespace

// The dual edge weights: one per basis position, positive, from the
// engine's own state after a solve and from the routes' live state after
// a hinted solve. On an LP the engine does not scale (all entries +-1)
// the weights of a freshly installed basis are the exact squared norms of
// the rows of B^-1, position by position.
TEST_CASE("beers-simplex-dual-edge-weights", "[beers_simplex_services]") {
  {
    Beers h;
    select(h, "beers-lp");
    load(h, "adlittle", false);
    REQUIRE(h.setOptionValue("presolve", "off") == BeersStatus::kOk);
    REQUIRE(h.run() == BeersStatus::kOk);
    const double* weights = h.getDualEdgeWeights();
    REQUIRE(weights != nullptr);
    for (BeersInt r = 0; r < h.getNumRow(); ++r) REQUIRE(weights[r] > 0);
    // No factor, no weights
    REQUIRE(h.clearSolver() == BeersStatus::kOk);
    REQUIRE(h.getDualEdgeWeights() == nullptr);
  }
  {
    // A transportation LP: every coefficient 1
    BeersLp lp;
    const BeersInt supply = 3, demand = 4;
    lp.num_col_ = supply * demand;
    lp.num_row_ = supply + demand;
    lp.col_cost_.resize(size_t(lp.num_col_));
    lp.col_lower_.assign(size_t(lp.num_col_), 0);
    lp.col_upper_.assign(size_t(lp.num_col_), kBeersInf);
    lp.row_lower_ = {-kBeersInf, -kBeersInf, -kBeersInf, 3, 2, 4, 1};
    lp.row_upper_ = {4, 3, 5, kBeersInf, kBeersInf, kBeersInf, kBeersInf};
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.start_.assign(1, 0);
    for (BeersInt s = 0; s < supply; ++s)
      for (BeersInt d = 0; d < demand; ++d) {
        lp.col_cost_[size_t(s * demand + d)] = 1 + (3 * s + 5 * d) % 7;
        lp.a_matrix_.index_.push_back(s);
        lp.a_matrix_.index_.push_back(supply + d);
        lp.a_matrix_.value_.push_back(1);
        lp.a_matrix_.value_.push_back(1);
        lp.a_matrix_.start_.push_back(BeersInt(lp.a_matrix_.index_.size()));
      }
    Beers builtin;
    select(builtin, "highs");
    REQUIRE(builtin.passModel(lp) == BeersStatus::kOk);
    REQUIRE(builtin.run() == BeersStatus::kOk);
    REQUIRE(builtin.getModelStatus() == BeersModelStatus::kOptimal);
    Beers h;
    select(h, "beers-lp");
    REQUIRE(h.passModel(lp) == BeersStatus::kOk);
    // The installed basis (the built-in's optimal one): exact weights
    REQUIRE(h.setBasis(builtin.getBasis()) == BeersStatus::kOk);
    std::vector<BeersInt> basic(size_t(lp.num_row_));
    REQUIRE(h.getBasicVariables(basic.data()) == BeersStatus::kOk);
    const double* weights = h.getDualEdgeWeights();
    REQUIRE(weights != nullptr);
    const std::vector<double> exact = exactWeights(h);
    for (BeersInt r = 0; r < lp.num_row_; ++r) {
      INFO("position " << r);
      REQUIRE(std::fabs(weights[r] - exact[size_t(r)]) <=
              1e-9 * (1 + exact[size_t(r)]));
    }
  }
  {
    // The routes' live state
    Beers host;
    select(host, "beers-lp");
    std::unique_ptr<BeersTestLp> lp = makeRoutedTestLp(host.getOptions());
    Beers reader;
    select(reader, "beers-lp");
    load(reader, "adlittle", false);
    REQUIRE(lp->loadBeersLp(reader.getLp()) == LpReturn::kOk);
    LpSolveRequest request;
    request.hints = kLpHintBilevelPairTree;
    request.method = LpMethod::kDualSimplex;
    LpSolveResult result;
    REQUIRE(lp->solve(request, result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    const BeersSimplex* routed =
        dynamic_cast<const BeersSimplex*>(&lp->beers().simplexSolver());
    REQUIRE(routed != nullptr);
    REQUIRE(routed->routes() != nullptr);
    REQUIRE(routed->routes()->hasLive());
    const double* weights = lp->beers().getDualEdgeWeights();
    REQUIRE(weights != nullptr);
    for (BeersInt r = 0; r < lp->beers().getNumRow(); ++r)
      REQUIRE(weights[r] > 0);
  }
}
