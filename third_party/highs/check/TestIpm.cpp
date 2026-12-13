#include <cmath>

#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"

// I use dev_run to switch on/off printing and logging used for
// development of the unit test
const bool dev_run = false;
const double inf = kBeersInf;

TEST_CASE("test-analytic-centre", "[beers_ipm]") {
  //  std::string model = "greenbea.mps";
  //  std::string model = "adlittle.mps";
  std::string model = "afiro.mps";
  std::string filename = std::string(BEERS_DIR) + "/check/instances/" + model;
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  beers.readModel(filename);
  BeersLp lp = beers.getLp();
  lp.col_cost_.assign(lp.num_col_, 0);
  beers.passModel(lp);
  beers.setOptionValue("run_centring", true);
  beers.setOptionValue("ipm_optimality_tolerance", 1e-2);
  BeersStatus run_status = beers.run();
  REQUIRE(run_status == BeersStatus::kOk);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("test-analytic-centre-infeasible", "[beers_ipm]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_.assign(lp.num_col_, 0);
  lp.col_lower_.assign(lp.num_col_, 0);
  lp.col_upper_.assign(lp.num_col_, inf);
  lp.row_lower_ = {-inf};
  lp.row_upper_ = {-1};
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1, 1};
  beers.passModel(lp);
  beers.setOptionValue("presolve", kBeersOffString);
  beers.setOptionValue("run_centring", true);
  beers.setOptionValue("ipm_optimality_tolerance", 1e-2);
  BeersStatus run_status = beers.run();
  REQUIRE(run_status == BeersStatus::kOk);
  REQUIRE(beers.getModelStatus() == BeersModelStatus::kInfeasible);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("test-analytic-centre-box", "[beers_ipm]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  const BeersInt dim = 4;
  BeersLp lp;
  lp.num_col_ = dim;
  lp.col_cost_.assign(dim, 0);
  lp.col_lower_.assign(dim, -1);
  lp.col_upper_.assign(dim, 1);
  beers.passModel(lp);

  std::vector<BeersInt> index = {0, 1};
  std::vector<double> value = {1, 1};

  const double root2 = std::sqrt(2.0);
  beers.addRow(-root2, root2, 2, index.data(), value.data());
  value[1] = -1;
  beers.addRow(-root2, root2, 2, index.data(), value.data());
  beers.setOptionValue("run_centring", true);
  beers.setOptionValue("presolve", kBeersOffString);
  beers.setOptionValue("ipm_optimality_tolerance", 1e-2);
  beers.run();
  const BeersSolution& solution = beers.getSolution();
  double solution_norm = 0;
  for (BeersInt ix = 0; ix < dim; ix++) {
    if (dev_run)
      printf("Analytic centre solution %d is %g\n", int(ix),
             solution.col_value[ix]);
    solution_norm += std::fabs(solution.col_value[ix]);
  }
  REQUIRE(solution_norm < 1e-6);
  if (dev_run) printf("Analytic centre solution norm is %g\n", solution_norm);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("test-1966", "[beers_ipm]") {
  // This is the primal-dual infeasible instance
  // ("PrimalAndDualInfeasible") from OR-Tools that exposed the need
  // for primal_solution_status and dual_solution_status not to be set
  // to kSolutionStatusFeasible when there are no primal/dual
  // infeasiblities, but meaningful primal/dual residual errors
  //
  // Takehome: make sure HiGHS unit tests include what failed in unit
  // tests elsewhere!
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  const BeersInfo& info = beers.getInfo();
  BeersLp lp;
  lp.sense_ = ObjSense::kMaximize;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {2, -1};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {kBeersInf, kBeersInf};
  lp.row_lower_ = {-kBeersInf, 2};
  lp.row_upper_ = {1, kBeersInf};
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, -1, 1, -1};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  beers.passModel(lp);
  beers.setOptionValue("presolve", kBeersOffString);
  //  if (dev_run) highs.writeModel("");
  BeersModelStatus require_model_status = BeersModelStatus::kNotset;
  {
    beers.setOptionValue("solver", kIpxString);
    if (dev_run) printf("Solving with IPX\n");
    require_model_status = BeersModelStatus::kInfeasible;
    beers.run();
    REQUIRE(info.primal_solution_status != kSolutionStatusFeasible);
    REQUIRE(info.dual_solution_status != kSolutionStatusFeasible);
    REQUIRE(beers.getModelStatus() == require_model_status);
    if (dev_run) {
      // Nice illustration that IPX
      //
      // * identifies "infeasible"
      //
      // * gets no primal or dual infeasibilies
      //
      // * gets primal and dual residual errors
      //
      //    highs.writeSolution("", kSolutionStylePretty);
      printf("Primal solution status = %d\n", int(info.primal_solution_status));
      printf("Dual solution status = %d\n", int(info.dual_solution_status));
      printf("Num primal infeasibilities   = %d\n",
             int(info.num_primal_infeasibilities));
      printf("Max primal infeasibility     = %g\n",
             info.max_primal_infeasibility);
      printf("Sum primal infeasibilities   = %g\n",
             info.sum_primal_infeasibilities);
      printf("Num   dual infeasibilities   = %d\n",
             int(info.num_dual_infeasibilities));
      printf("Max   dual infeasibility     = %g\n",
             info.max_dual_infeasibility);
      printf("Sum   dual infeasibilities   = %g\n",
             info.sum_dual_infeasibilities);
      printf("Num   primal residual errors = %d\n",
             int(info.num_primal_residual_errors));
      printf("Max   primal residual error  = %g\n",
             info.max_primal_residual_error);
      printf("Num   dual residual errors   = %d\n",
             int(info.num_dual_residual_errors));
      printf("Max   dual residual error    = %g\n",
             info.max_dual_residual_error);
      printf("Primal-dual objective error  = %g\n",
             info.primal_dual_objective_error);
    }
    beers.clearSolver();
  }
  beers.resetGlobalScheduler(true);
}

TEST_CASE("test-2087", "[beers_ipm]") {
  // Make sure that presolve is performed when re-solving using IPM,
  // since optimal basis cannot be used, and ensure that the offset is
  // used in IPX
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  // Use shell since it yields an offset after presolve
  std::string model = "shell.mps";
  std::string filename = std::string(BEERS_DIR) + "/check/instances/" + model;
  h.readModel(filename);

  h.setOptionValue("solver", kIpmString);
  h.run();
  const BeersInt first_ipm_iteration_count = h.getInfo().ipm_iteration_count;

  h.run();
  REQUIRE(first_ipm_iteration_count == h.getInfo().ipm_iteration_count);

  h.resetGlobalScheduler(true);
}

TEST_CASE("test-2527", "[beers_ipm]") {
  std::string filename =
      std::string(BEERS_DIR) + "/check/instances/primal1.mps";
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(filename) == BeersStatus::kOk);
  BeersLp lp = h.getLp();
  lp.col_cost_.assign(lp.num_col_, 0);
  REQUIRE(h.passModel(lp) == BeersStatus::kOk);
  h.setOptionValue("solver", kIpmString);
  h.setOptionValue("presolve", kBeersOffString);
  REQUIRE(h.run() == BeersStatus::kOk);

  h.resetGlobalScheduler(true);
}
