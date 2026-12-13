/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/BeersCallbackStruct.h
 * @brief
 */
#ifndef LP_DATA_BEERSCALLBACKSTRUCT_H_
#define LP_DATA_BEERSCALLBACKSTRUCT_H_

#include "util/BeersInt.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Struct to handle callback output data
 *
 */
typedef struct BeersCallbackDataOut {
  void* cbdata;  // cast of BeersCallbackOutput
  int log_type;  // cast of BeersLogType
  double running_time;
  BeersInt simplex_iteration_count;
  BeersInt ipm_iteration_count;
  BeersInt pdlp_iteration_count;
  double objective_function_value;
  int64_t mip_node_count;
  int64_t mip_total_lp_iterations;
  double mip_primal_bound;
  double mip_dual_bound;
  double mip_gap;
  double* mip_solution;
  BeersInt mip_solution_size;
  BeersInt cutpool_num_col;
  BeersInt cutpool_num_cut;
  BeersInt cutpool_num_nz;
  BeersInt* cutpool_start;
  BeersInt* cutpool_index;
  double* cutpool_value;
  double* cutpool_lower;
  double* cutpool_upper;
  BeersInt external_solution_query_origin;
} BeersCallbackDataOut;

// Some external packages (e.g., jump) currently assume that the first 2 fields
// of this struct are interrupt and solution. Rearranging the struct may be a
// breaking change.
typedef struct BeersCallbackDataIn {
  int user_interrupt;
  double* user_solution;
  void* cbdata;  // cast of BeersCallbackInput (for internal use)
  int user_has_solution;
  BeersInt user_solution_size;
} BeersCallbackDataIn;

// Additional callback handling
typedef void (*BeersCCallbackType)(int, const char*,
                                   const BeersCallbackDataOut*,
                                   BeersCallbackDataIn*, void*);

#ifdef __cplusplus
}
#endif

#endif /* LP_DATA_BEERSCALLBACKSTRUCT_H_ */
