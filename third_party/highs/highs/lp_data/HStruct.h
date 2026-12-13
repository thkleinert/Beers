/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/HStruct.h
 * @brief Structs for HiGHS
 */
#ifndef LP_DATA_HSTRUCT_H_
#define LP_DATA_HSTRUCT_H_

#include <unordered_map>
#include <vector>

#include "lp_data/HConst.h"
#include "util/BeersTimer.h"

struct BeersSolution {
  bool value_valid = false;
  bool dual_valid = false;
  std::vector<double> col_value;
  std::vector<double> col_dual;
  std::vector<double> row_value;
  std::vector<double> row_dual;
  bool hasUndefined() const;
  void invalidate();
  void clear();
  void print(const std::string& prefix = "",
             const std::string& message = "") const;
  bool isModelRow(BeersInt row) const {
    return static_cast<size_t>(row) < row_value.size();
  }
};

struct BeersObjectiveSolution {
  double objective;
  std::vector<double> col_value;
  void clear();
};

struct BeersBasis {
  // Logical flags for a HiGHS basis:
  //
  // valid: has been factored by HiGHS
  //
  // alien: a basis that's been set externally, so cannot be assumed
  // to even have the right number of basic and nonbasic variables
  //
  // useful: a basis that may be useful
  //
  // Need useful since, by default, a basis is alien but not useful
  bool valid = false;
  bool alien = true;
  bool useful = false;
  bool was_alien = true;
  BeersInt debug_id = -1;
  BeersInt debug_update_count = -1;
  std::string debug_origin_name = "None";
  std::vector<BeersBasisStatus> col_status;
  std::vector<BeersBasisStatus> row_status;
  void print(const std::string& prefix = "",
             const std::string& message = "") const;
  void printScalars(const std::string& prefix = "",
                    const std::string& message = "") const;
  void invalidate();
  void clear();
};

struct BeersScale {
  BeersInt strategy;
  bool has_scaling;
  BeersInt num_col;
  BeersInt num_row;
  double cost;
  std::vector<double> col;
  std::vector<double> row;
};

struct BeersLpMods {
  // Semi-variables with zero lower bound that are treated as non-semi
  std::vector<BeersInt> save_non_semi_variable_index;

  // Semi-variables with inconsistent bounds that are fixed at zero
  std::vector<BeersInt> save_inconsistent_semi_variable_index;
  std::vector<double> save_inconsistent_semi_variable_lower_bound_value;
  std::vector<double> save_inconsistent_semi_variable_upper_bound_value;
  std::vector<BeersVarType> save_inconsistent_semi_variable_type;

  // Semi-variables whose lower bound is ignored when solving the
  // relaxation
  std::vector<BeersInt> save_relaxed_semi_variable_lower_bound_index;
  std::vector<double> save_relaxed_semi_variable_lower_bound_value;

  // Semi-variables whose upper bound is too large to be used as a
  // big-M when converting them to an integer variables plus an
  // integer/continuous variables as appropriate
  std::vector<BeersInt> save_tightened_semi_variable_upper_bound_index;
  std::vector<double> save_tightened_semi_variable_upper_bound_value;

  // Variables with infinite costs that are fixed during solve
  std::vector<BeersInt> save_inf_cost_variable_index;
  std::vector<double> save_inf_cost_variable_cost;
  std::vector<double> save_inf_cost_variable_lower;
  std::vector<double> save_inf_cost_variable_upper;

  void clear();
};

struct BeersNameHash {
  std::unordered_map<std::string, int> name2index;
  void form(const std::vector<std::string>& name);
  bool hasDuplicate(const std::vector<std::string>& name);
  void update(int index, const std::string& old_name,
              const std::string& new_name);
  void clear();
};

struct BeersPresolveRuleLog {
  BeersInt call;
  BeersInt col_removed;
  BeersInt row_removed;
};

struct BeersPresolveLog {
  std::vector<BeersPresolveRuleLog> rule;
  void clear();
};

struct BeersProfilingRecord {
  std::vector<BeersInt> num_call;
  std::vector<double> run_time;
  std::vector<double> start_time;
};

struct BeersProfiling {
  BeersTimer* timer = nullptr;
  bool multi_threaded = true;
  std::string model_name_ = "";
  bool sub_solver_ = false;
  bool mip_ = false;
  BeersInt num_profiling_clock_ = -1;
  std::vector<std::string> name;
  // These vectors are over threads
  std::vector<uint8_t> submip;
  std::vector<BeersProfilingRecord> record;
  std::vector<BeersProfilingRecord> submip_record;
  bool initialized = false;

  void initialize(BeersTimer& timer_, const bool subsolver_profiling,
                  const bool mip_profiling = false);
  void clear();
  BeersInt numThread();
  BeersInt myThread();
  void setSubMip(const bool submip);
  bool isSubMip();
  BeersProfilingRecord* getBeersProfilingRecord(
      const BeersInt record_type = kChooseRecord);
  void start(const BeersInt profiling_clock, const bool restart = false);
  void stop(const BeersInt profiling_clock);
  double read(const BeersInt profiling_clock,
              const BeersInt record_type = kChooseRecord);
  bool running(const BeersInt profiling_clock,
               const BeersInt record_type = kChooseRecord);
  BeersInt numCall(const BeersInt profiling_clock,
                   const BeersInt record_type = kChooseRecord);
  void solveCall(const std::string& model, const bool submip);
  //  BeersInt getSepaClockIndex(const std::string& name);
};

struct BeersSimplexStats {
  bool valid;
  BeersInt iteration_count;
  BeersInt num_invert;
  BeersInt last_invert_num_el;
  BeersInt last_factored_basis_num_el;
  double col_aq_density;
  double row_ep_density;
  double row_ap_density;
  double row_DSE_density;
  void report(FILE* file, const std::string message = "") const;
  void initialise(const BeersInt iteration_count_ = 0);
};

struct BeersUserScaleData {
  BeersInt user_objective_scale = 0;
  BeersInt user_bound_scale = 0;
  double infinite_cost;
  double infinite_bound;
  double small_matrix_value;
  double large_matrix_value;
  BeersInt num_infinite_costs;
  BeersInt num_infinite_hessian_values;
  BeersInt num_infinite_col_bounds;
  BeersInt num_infinite_row_bounds;
  BeersInt num_small_matrix_values;
  BeersInt num_large_matrix_values;
  BeersInt suggested_user_objective_scale;
  BeersInt suggested_user_bound_scale;
  bool applied = false;
  void initialise(const BeersInt& user_objective_scale_,
                  const BeersInt& user_bound_scale_,
                  const double& infinite_cost_, const double& infinite_bound_,
                  const double& small_matrix_value_,
                  const double& large_matrix_value_);
  bool scaleError(std::string& message) const;
  bool scaleWarning(std::string& message) const;
};

#endif /* LP_DATA_HSTRUCT_H_ */
