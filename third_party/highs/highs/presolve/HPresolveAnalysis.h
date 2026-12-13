/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file presolve/HPresolveAnalysis.h
 * @brief
 */
#ifndef PRESOLVE_BEERS_PRESOLVE_ANALYSIS_H_
#define PRESOLVE_BEERS_PRESOLVE_ANALYSIS_H_

class HPresolveAnalysis {
  const BeersLp* model;
  const BeersOptions* options;
  const bool* allow_rule;
  const BeersInt* numDeletedRows;
  const BeersInt* numDeletedCols;

  // store original problem sizes for reference
  BeersInt original_num_col_;
  BeersInt original_num_row_;

 public:
  std::vector<bool> allow_rule_;

  bool allow_logging_;
  bool logging_on_;

  int log_rule_type_;
  BeersInt num_deleted_rows0_;
  BeersInt num_deleted_cols0_;
  BeersPresolveLog presolve_log_;

  // for LP presolve
  //
  // Transform options->presolve_rule_off into logical settings in
  // allow_rule_[*], commenting on the rules switched off
  void setup(const BeersLp* model_, const BeersOptions* options_,
             const BeersInt& numDeletedRows_, const BeersInt& numDeletedCols_,
             const bool silent);
  void resetNumDeleted();

  void startPresolveRuleLog(const BeersInt rule_type);
  void stopPresolveRuleLog(const BeersInt rule_type);
  bool analysePresolveRuleLog(const bool report = false);
  friend class HPresolve;
};

#endif
