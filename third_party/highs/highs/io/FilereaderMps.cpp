/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file io/FilereaderMps.cpp
 * @brief
 */
#include "io/FilereaderMps.h"

#include "io/HMPSIO.h"
#include "io/HMpsFF.h"
#include "lp_data/HighsLp.h"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsModelUtils.h"

using free_format_parser::HMpsFF;

FilereaderRetcode FilereaderMps::readModelFromFile(const BeersOptions& options,
                                                   const std::string filename,
                                                   HighsModel& model) {
  HighsLp& lp = model.lp_;
  // Parse file and return status.
  HMpsFF parser{};
  if (options.time_limit < kHighsInf && options.time_limit > 0)
    parser.time_limit_ = options.time_limit;

  FreeFormatParserReturnCode result =
      parser.loadProblem(options.log_options, filename, model);
  switch (result) {
    case FreeFormatParserReturnCode::kSuccess:
      lp.ensureColwise();
      assert(model.lp_.objective_name_ != "");
      return parser.warning_issued_ ? FilereaderRetcode::kWarning
                                    : FilereaderRetcode::kOk;
    case FreeFormatParserReturnCode::kParserError:
      return FilereaderRetcode::kParserError;
    case FreeFormatParserReturnCode::kFileNotFound:
      return FilereaderRetcode::kFileNotFound;
    case FreeFormatParserReturnCode::kTimeout:
      highsLogUser(options.log_options, HighsLogType::kWarning,
                   "Free format reader reached time_limit while parsing "
                   "the input file\n");
      return FilereaderRetcode::kTimeout;
  }
  return FilereaderRetcode::kParserError;
}

HighsStatus FilereaderMps::writeModelToFile(const BeersOptions& options,
                                            const std::string filename,
                                            const HighsModel& model) {
  assert(model.lp_.a_matrix_.isColwise());
  return writeModelAsMps(options, filename, model);
}
