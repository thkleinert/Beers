/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Written and engineered 2008-2019 at the University of Edinburgh    */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file simplex/Avgas.h
 * @brief Utilities for tests with AVGAS
 */
#ifndef SIMPLEX_AVGAS_H_
#define SIMPLEX_AVGAS_H_

#include <vector>

#include "util/BeersInt.h"

const BeersInt avgas_num_col = 8;
const BeersInt avgas_num_row = 10;

/**
 * @brief Utilities for tests with AVGAS
 */
class Avgas {
 public:
  void addRow(const BeersInt row, BeersInt& num_row, BeersInt& num_row_nz,
              std::vector<double>& rowLower, std::vector<double>& rowUpper,
              std::vector<BeersInt>& ARstart, std::vector<BeersInt>& ARindex,
              std::vector<double>& ARvalue);

  void getRow(const BeersInt row, double& lower, double& upper,
              std::vector<BeersInt>& index, std::vector<double>& value);

  void addCol(const BeersInt col, BeersInt& num_col, BeersInt& num_col_nz,
              std::vector<double>& colCost, std::vector<double>& colLower,
              std::vector<double>& colUpper, std::vector<BeersInt>& Astart,
              std::vector<BeersInt>& Aindex, std::vector<double>& Avalue);

  void getCol(const BeersInt col, double& cost, double& lower, double& upper,
              std::vector<BeersInt>& index, std::vector<double>& value);
};
#endif /* SIMPLEX_AVGAS_H_ */
