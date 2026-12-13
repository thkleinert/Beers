#include <algorithm>

#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"
#include "util/BeersRandom.h"

using std::min;

const bool dev_run = false;

bool GetBasisSolvesSolutionNzOk(BeersInt numRow,
                                const vector<double>& pass_solution_vector,
                                BeersInt* solution_num_nz,
                                vector<BeersInt>& solution_indices) {
  if (solution_num_nz == NULL) return true;
  vector<double> solution_vector;
  solution_vector.resize(numRow);
  bool solution_nz_ok = true;
  for (BeersInt row = 0; row < numRow; row++)
    solution_vector[row] = pass_solution_vector[row];
  // Check that the indexed entries are nonzero
  for (BeersInt ix = 0; ix < *solution_num_nz; ix++) {
    BeersInt row = solution_indices[ix];
    if (!solution_vector[row]) {
      if (dev_run)
        printf("SolutionNzOk: Indexed entry solution_vector[%2" BEERSINT_FORMAT
               "] = %11.4g\n",
               row, solution_vector[row]);
      solution_nz_ok = false;
    } else {
      solution_vector[row] = 0;
    }
  }
  // Solution should now be zero
  for (BeersInt row = 0; row < numRow; row++) {
    if (solution_vector[row]) {
      if (dev_run)
        printf(
            "SolutionNzOk: Non-indexed entry solution_vector[%2" BEERSINT_FORMAT
            "] = %11.4g\n",
            row, solution_vector[row]);
      solution_nz_ok = false;
    }
  }
  return solution_nz_ok;
}

double GetBasisSolvesCheckSolution(const BeersLp& lp,
                                   const vector<BeersInt>& basic_variables,
                                   const vector<double>& rhs,
                                   const vector<double>& solution,
                                   const bool transpose = false) {
  const double residual_tolerance = 1e-8;
  double residual_norm = 0;
  if (transpose) {
    for (BeersInt k = 0; k < lp.num_row_; k++) {
      double residual = 0;
      BeersInt var = basic_variables[k];
      if (var < 0) {
        BeersInt row = -(1 + var);
        residual = fabs(rhs[k] - solution[row]);
        if (residual > residual_tolerance) {
          if (dev_run)
            printf("Row |[B^Tx-b]_{%2" BEERSINT_FORMAT "}| = %11.4g\n", k,
                   residual);
        }
      } else {
        BeersInt col = var;
        for (BeersInt el = lp.a_matrix_.start_[col];
             el < lp.a_matrix_.start_[col + 1]; el++) {
          BeersInt row = lp.a_matrix_.index_[el];
          residual += lp.a_matrix_.value_[el] * solution[row];
        }
        residual = fabs(rhs[k] - residual);
        if (residual > residual_tolerance) {
          if (dev_run)
            printf("Col |[B^Tx-b]_{%2" BEERSINT_FORMAT "}| = %11.4g\n", k,
                   residual);
        }
      }
      residual_norm += residual;
    }
  } else {
    vector<double> basis_matrix_times_solution;
    basis_matrix_times_solution.assign(lp.num_row_, 0);
    for (BeersInt k = 0; k < lp.num_row_; k++) {
      BeersInt var = basic_variables[k];
      if (var < 0) {
        BeersInt row = -(1 + var);
        basis_matrix_times_solution[row] += solution[k];
      } else {
        BeersInt col = var;
        for (BeersInt el = lp.a_matrix_.start_[col];
             el < lp.a_matrix_.start_[col + 1]; el++) {
          BeersInt row = lp.a_matrix_.index_[el];
          basis_matrix_times_solution[row] +=
              lp.a_matrix_.value_[el] * solution[k];
        }
      }
    }
    for (BeersInt k = 0; k < lp.num_row_; k++) {
      double residual = fabs(rhs[k] - basis_matrix_times_solution[k]);
      if (residual > residual_tolerance) {
        if (dev_run)
          printf("|[B^Tx-b]_{%2" BEERSINT_FORMAT "}| = %11.4g\n", k, residual);
      }
      residual_norm += residual;
    }
  }
  return residual_norm;
}

void GetBasisSolvesFormRHS(BeersLp& lp, vector<BeersInt>& basic_variables,
                           vector<double>& solution, vector<double>& rhs,
                           const bool transpose = false) {
  if (transpose) {
    for (BeersInt k = 0; k < lp.num_row_; k++) {
      rhs[k] = 0;
      BeersInt var = basic_variables[k];
      if (var < 0) {
        BeersInt row = -(1 + var);
        rhs[k] = solution[row];
      } else {
        BeersInt col = var;
        for (BeersInt el = lp.a_matrix_.start_[col];
             el < lp.a_matrix_.start_[col + 1]; el++) {
          BeersInt row = lp.a_matrix_.index_[el];
          rhs[k] += lp.a_matrix_.value_[el] * solution[row];
        }
      }
    }
  } else {
    for (BeersInt k = 0; k < lp.num_row_; k++) rhs[k] = 0;
    for (BeersInt k = 0; k < lp.num_row_; k++) {
      BeersInt var = basic_variables[k];
      if (var < 0) {
        BeersInt row = -(1 + var);
        rhs[row] += solution[k];
      } else {
        BeersInt col = var;
        for (BeersInt el = lp.a_matrix_.start_[col];
             el < lp.a_matrix_.start_[col + 1]; el++) {
          BeersInt row = lp.a_matrix_.index_[el];
          rhs[row] += lp.a_matrix_.value_[el] * solution[k];
        }
      }
    }
  }
}

void testBasisSolve(Beers& beers) {
  BeersStatus beers_status;

  vector<BeersInt> basic_variables, solution_row_indices, solution_col_indices;
  vector<double> rhs, known_solution, solution_row, solution_col;

  BeersLp lp = beers.getLp();
  BeersInt numRow = lp.num_row_;
  BeersInt numCol = lp.num_col_;
  basic_variables.resize(numRow);
  known_solution.resize(numRow);
  rhs.resize(numRow);
  solution_row.resize(numCol);
  solution_col.resize(numRow);
  solution_row_indices.resize(numCol);
  solution_col_indices.resize(numRow);

  BeersInt solution_num_nz;

  BeersInt check_row = 0;
  BeersInt check_col = 0;

  double residual_norm;
  const double residual_norm_tolerance = 1e-8;
  const double solution_error_tolerance = 1e-8;
  BeersRandom random;

  BeersInt basic_col;

  beers_status = beers.getBasicVariables(basic_variables.data());
  REQUIRE(beers_status == BeersStatus::kOk);

  for (BeersInt ix = 0; ix < numRow; ix++) known_solution[ix] = 0;
  bool transpose = true;
  BeersInt num_ix = 3;
  BeersInt col;
  col = 6;
  basic_col = basic_variables[col];
  known_solution[col] = random.fraction();

  if (num_ix > 1) {
    col = 15;
    basic_col = basic_variables[col];
    known_solution[col] = random.fraction();
  }

  if (num_ix > 2) {
    col = 12;
    basic_col = basic_variables[col];
    known_solution[col] = random.fraction();
  }

  GetBasisSolvesFormRHS(lp, basic_variables, known_solution, rhs, transpose);
  if (transpose) {
    beers_status =
        beers.getBasisTransposeSolve(rhs.data(), solution_col.data());
  } else {
    beers_status = beers.getBasisSolve(rhs.data(), solution_col.data());
  }
  REQUIRE(beers_status == BeersStatus::kOk);
  residual_norm = GetBasisSolvesCheckSolution(lp, basic_variables, rhs,
                                              solution_col, transpose);
  REQUIRE(fabs(residual_norm) < residual_norm_tolerance);
  double solution_error_norm = 0;
  for (BeersInt ix = 0; ix < numRow; ix++) {
    double solution_error = fabs(known_solution[ix] - solution_col[ix]);
    if (solution_error > solution_error_tolerance) {
      if (dev_run)
        printf("Row %2" BEERSINT_FORMAT ": |x-x^|_i = %11.4g\n", ix,
               solution_error);
      solution_error_norm += solution_error;
    }
  }
  if (dev_run)
    printf(
        "Test 0:     residual_norm = %11.4g\n      solution_error_norm = "
        "%11.4g "
        "(Known solution)\n",
        residual_norm, solution_error_norm);

  double max_residual_norm;
  BeersInt max_k = min(numRow, BeersInt{9});
  BeersInt k;

  k = 0;
  max_residual_norm = 0;
  for (BeersInt row = 0; row < numRow; row++) {
    BeersInt var = basic_variables[row];
    if (var >= 0) {
      basic_col = var;
      for (BeersInt ix = 0; ix < numRow; ix++) rhs[ix] = 0;
      for (BeersInt el = lp.a_matrix_.start_[basic_col];
           el < lp.a_matrix_.start_[basic_col + 1]; el++)
        rhs[lp.a_matrix_.index_[el]] = lp.a_matrix_.value_[el];

      beers_status =
          beers.getBasisSolve(rhs.data(), solution_col.data(), &solution_num_nz,
                              solution_col_indices.data());
      REQUIRE(beers_status == BeersStatus::kOk);
      bool solution_nz_ok = GetBasisSolvesSolutionNzOk(
          numRow, solution_col, &solution_num_nz, solution_col_indices);
      REQUIRE(solution_nz_ok == true);
      residual_norm = GetBasisSolvesCheckSolution(lp, basic_variables, rhs,
                                                  solution_col, false);
      max_residual_norm = std::max(residual_norm, max_residual_norm);
      if (residual_norm > residual_norm_tolerance && dev_run)
        printf("getBasisSolve(%" BEERSINT_FORMAT "): residual_norm = %g\n", k,
               residual_norm);
      REQUIRE(fabs(residual_norm) < residual_norm_tolerance);
      if (k < max_k)
        k++;
      else
        k *= 2;
    }
    if (k >= numRow) break;
  }
  if (dev_run)
    printf("Test 1: max_residual_norm = %11.4g (Basic column)\n",
           max_residual_norm);

  k = 0;
  max_residual_norm = 0;
  for (;;) {
    check_row = k;
    // Determine row check_row of B^{-1}
    beers_status =
        beers.getBasisInverseRow(check_row, solution_col.data(),
                                 &solution_num_nz, solution_col_indices.data());
    REQUIRE(beers_status == BeersStatus::kOk);
    bool solution_nz_ok = GetBasisSolvesSolutionNzOk(
        numRow, solution_col, &solution_num_nz, solution_col_indices);
    REQUIRE(solution_nz_ok == true);
    // Check solution
    // Set up RHS as e_{check_row}
    for (BeersInt row = 0; row < numRow; row++) rhs[row] = 0;
    rhs[check_row] = 1;
    residual_norm = GetBasisSolvesCheckSolution(lp, basic_variables, rhs,
                                                solution_col, true);
    max_residual_norm = std::max(residual_norm, max_residual_norm);
    if (residual_norm > residual_norm_tolerance && dev_run)
      printf("getBasisInverseRow(%" BEERSINT_FORMAT "): residual_norm = %g\n",
             k, residual_norm);
    REQUIRE(fabs(residual_norm) < residual_norm_tolerance);
    if (k < max_k)
      k++;
    else
      k *= 2;
    if (k >= numRow) break;
  }
  if (dev_run)
    printf("Test 2: max_residual_norm = %11.4g (getBasisInverseRow)\n",
           max_residual_norm);

  k = 0;
  max_residual_norm = 0;
  for (;;) {
    check_col = k;
    // Determine col check_col of B^{-1}
    beers_status =
        beers.getBasisInverseCol(check_col, solution_col.data(),
                                 &solution_num_nz, solution_col_indices.data());
    REQUIRE(beers_status == BeersStatus::kOk);
    bool solution_nz_ok = GetBasisSolvesSolutionNzOk(
        numRow, solution_col, &solution_num_nz, solution_col_indices);
    REQUIRE(solution_nz_ok == true);
    // Check solution
    // Set up RHS as e_{check_col}
    for (BeersInt row = 0; row < numRow; row++) rhs[row] = 0;
    rhs[check_col] = 1;
    residual_norm = GetBasisSolvesCheckSolution(lp, basic_variables, rhs,
                                                solution_col, false);
    max_residual_norm = std::max(residual_norm, max_residual_norm);
    if (residual_norm > residual_norm_tolerance && dev_run)
      printf("getBasisInverseCol(%" BEERSINT_FORMAT "): residual_norm = %g\n",
             k, residual_norm);
    REQUIRE(fabs(residual_norm) < residual_norm_tolerance);
    if (k < max_k)
      k++;
    else
      k *= 2;
    if (k >= numRow) break;
  }
  if (dev_run)
    printf("Test 3: max_residual_norm = %11.4g (getBasisInverseCol)\n",
           max_residual_norm);

  k = 0;
  max_residual_norm = 0;
  for (;;) {
    for (BeersInt row = 0; row < numRow; row++) rhs[row] = random.fraction();
    beers_status = beers.getBasisSolve(rhs.data(), solution_col.data());
    REQUIRE(beers_status == BeersStatus::kOk);
    // Check solution
    residual_norm = GetBasisSolvesCheckSolution(lp, basic_variables, rhs,
                                                solution_col, false);
    max_residual_norm = std::max(residual_norm, max_residual_norm);
    if (residual_norm > residual_norm_tolerance && dev_run)
      printf("getBasisSolve(%" BEERSINT_FORMAT "): residual_norm = %g\n", k,
             residual_norm);
    REQUIRE(fabs(residual_norm) < residual_norm_tolerance);
    if (k < max_k)
      k++;
    else
      k *= 2;
    if (k >= numRow) break;
  }
  if (dev_run)
    printf("Test 4: max_residual_norm = %11.4g (getBasisSolve)\n",
           max_residual_norm);

  k = 0;
  max_residual_norm = 0;
  for (;;) {
    for (BeersInt row = 0; row < numRow; row++) rhs[row] = random.fraction();
    beers_status =
        beers.getBasisTransposeSolve(rhs.data(), solution_col.data());
    REQUIRE(beers_status == BeersStatus::kOk);
    // Check solution
    residual_norm = GetBasisSolvesCheckSolution(lp, basic_variables, rhs,
                                                solution_col, true);
    max_residual_norm = std::max(residual_norm, max_residual_norm);
    if (residual_norm > residual_norm_tolerance && dev_run)
      printf("getBasisTransposeSolve(%" BEERSINT_FORMAT
             "): residual_norm = %g\n",
             k, residual_norm);
    REQUIRE(fabs(residual_norm) < residual_norm_tolerance);
    if (k < max_k)
      k++;
    else
      k *= 2;
    if (k >= numRow) break;
  }
  if (dev_run)
    printf("Test 5: max_residual_norm = %11.4g (getBasisTransposeSolve)\n",
           max_residual_norm);

  k = 0;
  max_residual_norm = 0;
  max_k = min(numRow, BeersInt{9});
  for (;;) {
    check_row = k;
    beers_status =
        beers.getReducedRow(check_row, solution_row.data(), &solution_num_nz,
                            solution_row_indices.data());
    REQUIRE(beers_status == BeersStatus::kOk);
    bool solution_nz_ok = GetBasisSolvesSolutionNzOk(
        numCol, solution_row, &solution_num_nz, solution_row_indices);
    REQUIRE(solution_nz_ok == true);
    if (k < max_k)
      k++;
    else
      k *= 2;
    if (k >= numRow) break;
  }
  if (dev_run)
    printf("Test 6: max_residual_norm = %11.4g (getReducedRow)\n",
           max_residual_norm);

  k = 0;
  max_residual_norm = 0;
  max_k = min(numCol, BeersInt{9});
  for (;;) {
    check_col = k;
    beers_status =
        beers.getReducedColumn(check_col, solution_col.data(), &solution_num_nz,
                               solution_col_indices.data());
    REQUIRE(beers_status == BeersStatus::kOk);
    // Check solution
    for (BeersInt row = 0; row < numRow; row++) rhs[row] = 0;
    for (BeersInt el = lp.a_matrix_.start_[check_col];
         el < lp.a_matrix_.start_[check_col + 1]; el++)
      rhs[lp.a_matrix_.index_[el]] = lp.a_matrix_.value_[el];
    residual_norm = GetBasisSolvesCheckSolution(lp, basic_variables, rhs,
                                                solution_col, false);
    max_residual_norm = std::max(residual_norm, max_residual_norm);
    if (residual_norm > residual_norm_tolerance && dev_run)
      printf("getBasisTransposeSolve(%" BEERSINT_FORMAT
             "): residual_norm = %g\n",
             k, residual_norm);
    REQUIRE(fabs(residual_norm) < residual_norm_tolerance);
    if (k < max_k)
      k++;
    else
      k *= 2;
    if (k >= numCol) break;
  }
  if (dev_run)
    printf("Test 7: max_residual_norm = %11.4g (getReducedColumn)\n",
           max_residual_norm);
}

// No commas in test case name.
TEST_CASE("Basis-solves", "[beers_basis_solves]") {
  std::string filename;
  filename = std::string(BEERS_DIR) + "/check/instances/chip.mps";
  filename = std::string(BEERS_DIR) + "/check/instances/avgas.mps";
  filename = std::string(BEERS_DIR) + "/check/instances/adlittle.mps";
  //  filename = std::string(BEERS_DIR) + "/check/instances/25fv47.mps";

  Beers beers;
  beers.setOptionValue("output_flag", dev_run);

  vector<BeersInt> basic_variables;
  vector<double> rhs, solution_row, solution_col;
  basic_variables.resize(1);
  rhs.resize(1);
  solution_row.resize(1);
  solution_col.resize(1);

  BeersStatus beers_status;

  // Read the LP given by filename
  beers_status = beers.readModel(filename);
  REQUIRE(beers_status == BeersStatus::kOk);

  beers_status = beers.writeModel("");
  REQUIRE(beers_status == BeersStatus::kOk);

  BeersInt numRow = beers.getNumRow();
  BeersInt numCol = beers.getNumCol();
  basic_variables.resize(numRow);
  rhs.resize(numRow);
  solution_row.resize(numCol);
  solution_col.resize(numRow);

  // Check the NULL pointer trap for RHS
  beers_status = beers.getBasisSolve(NULL, solution_col.data());
  REQUIRE(beers_status == BeersStatus::kError);

  beers_status = beers.getBasisSolve(NULL, solution_col.data());
  REQUIRE(beers_status == BeersStatus::kError);

  // Check the NULL pointer trap for the basic variables
  beers_status = beers.getBasicVariables(NULL);
  REQUIRE(beers_status == BeersStatus::kError);

  // Check the NULL pointer trap for the solution vector
  beers_status = beers.getBasisInverseRow(0, NULL);
  REQUIRE(beers_status == BeersStatus::kError);

  beers_status = beers.getBasisInverseCol(0, NULL);
  REQUIRE(beers_status == BeersStatus::kError);

  beers_status = beers.getBasisSolve(rhs.data(), NULL);
  REQUIRE(beers_status == BeersStatus::kError);

  beers_status = beers.getBasisTransposeSolve(rhs.data(), NULL);
  REQUIRE(beers_status == BeersStatus::kError);

  beers_status = beers.getReducedRow(0, NULL);
  REQUIRE(beers_status == BeersStatus::kError);

  beers_status = beers.getReducedColumn(0, NULL);
  REQUIRE(beers_status == BeersStatus::kError);

  // Check the indexing traps
  beers_status = beers.getBasisInverseRow(-1, solution_col.data());
  REQUIRE(beers_status == BeersStatus::kError);

  beers_status = beers.getBasisInverseRow(numRow, solution_col.data());
  REQUIRE(beers_status == BeersStatus::kError);

  beers_status = beers.getBasisInverseCol(-1, solution_col.data());
  REQUIRE(beers_status == BeersStatus::kError);

  beers_status = beers.getBasisInverseCol(numCol, solution_col.data());
  REQUIRE(beers_status == BeersStatus::kError);

  // Check the no INVERSE traps - these should all work, as the first should
  // force inversion!!!
  beers_status = beers.getBasicVariables(basic_variables.data());
  REQUIRE(beers_status == BeersStatus::kError);

  beers_status = beers.getBasisInverseRow(0, solution_col.data());
  REQUIRE(beers_status == BeersStatus::kError);

  beers_status = beers.getBasisInverseCol(0, solution_col.data());
  REQUIRE(beers_status == BeersStatus::kError);

  beers_status = beers.getBasisSolve(rhs.data(), solution_col.data());
  REQUIRE(beers_status == BeersStatus::kError);

  beers_status = beers.getBasisTransposeSolve(rhs.data(), solution_col.data());
  REQUIRE(beers_status == BeersStatus::kError);

  beers_status = beers.getReducedRow(0, solution_row.data());
  REQUIRE(beers_status == BeersStatus::kError);

  beers_status = beers.getReducedColumn(0, solution_col.data());
  REQUIRE(beers_status == BeersStatus::kError);

  // Solve and perform numerical tests
  beers_status = beers.run();
  REQUIRE(beers_status == BeersStatus::kOk);

  testBasisSolve(beers);

  // Save the optimal basis and clear the model
  BeersBasis basis = beers.getBasis();

  beers.clearModel();

  // Read the LP given by filename
  beers.readModel(filename);

  // Load the optimal basis
  beers_status = beers.setBasis(basis);
  REQUIRE(beers_status == BeersStatus::kOk);

  testBasisSolve(beers);

  // Solve
  beers.run();
  REQUIRE(beers.getInfo().simplex_iteration_count == 0);

  beers.resetGlobalScheduler(true);
}

TEST_CASE("Kappa", "[beers_basis_solves]") {
  // chip optimal basis matrix is B=[1, 2; 1, 4] with
  //
  // ||B||_1=6; ||B^{-1}||_1=5/2 so kappa_1 = 15
  //
  // ||B||_2=4.56; ||B^{-1}||_inf=2.355 so kappa_inf = 10.9
  //
  // ||B||_inf=6; ||B^{-1}||_inf=5/2 so kappa_inf = 15
  //
  double chip_kappa = 15;

  std::string model;
  model = "chip";
  // model = "avgas";
  // model = "adlittle";
  std::string filename =
      std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";

  Beers beers;
  beers.setOptionValue("output_flag", dev_run);

  // Read the LP given by filename
  beers.readModel(filename);

  double kappa;
  REQUIRE(beers.getKappa(kappa) == BeersStatus::kError);

  beers.run();

  REQUIRE(beers.getKappa(kappa) == BeersStatus::kOk);
  if (dev_run)
    printf("highs.getKappa for %s yields %g\n", model.c_str(), kappa);

  if (model == "chip") REQUIRE(std::fabs(kappa - chip_kappa) < 1e-4);

  beers.clearModel();

  const bool test_mip = true;
  if (test_mip) {
    model = "flugpl";
    filename = std::string(BEERS_DIR) + "/check/instances/" + model + ".mps";
    beers.readModel(filename);
    beers.run();
    REQUIRE(beers.getKappa(kappa) == BeersStatus::kError);
  }

  beers.resetGlobalScheduler(true);
}

TEST_CASE("2913", "[beers_basis_solves]") {
  BeersStatus return_status;
  std::string model_file =
      std::string(BEERS_DIR) + "/check/instances/adlittle.mps";

  Beers h;
  h.setOptionValue("output_flag", dev_run);

  h.readModel(model_file);
  h.setOptionValue("solver", kIpmString);
  h.setOptionValue("run_crossover", kBeersOffString);
  h.run();
  const BeersBasis& basis = h.getBasis();
  REQUIRE(!basis.valid);

  h.setOptionValue("solver", kSimplexString);
  h.setOptionValue("simplex_strategy", 1);
  h.run();
  REQUIRE(basis.valid);
  const BeersBasis saved_basis = basis;

  BeersInt simplex_iteration_count0 = h.getInfo().simplex_iteration_count;

  // Change constraint 1 to force simplex iteration(s) when starting
  // from saved basis
  double row1_value = h.getSolution().row_value[1];
  double row1_lower = h.getLp().row_lower_[1];
  double row1_upper = h.getLp().row_upper_[1];
  REQUIRE(row1_value == 52.6);
  REQUIRE(row1_upper == 52.6);
  h.changeRowBounds(1, row1_lower - 1, row1_upper - 1);

  for (BeersInt simplex_strategy = kSimplexStrategyMin;
       simplex_strategy <= kSimplexStrategyMax; simplex_strategy++) {
    h.setOptionValue("simplex_strategy", simplex_strategy);
    h.clearSolver();
    REQUIRE(h.setBasis(saved_basis) == BeersStatus::kOk);
    h.run();
    REQUIRE(h.getInfo().simplex_iteration_count < simplex_iteration_count0);
    if (dev_run)
      printf("Simplex strategy %d requires %d simplex iterations\n",
             int(simplex_strategy), int(h.getInfo().simplex_iteration_count));
  }

  h.resetGlobalScheduler(true);
}
