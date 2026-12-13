#include <cstdio>

#include "HCheckConfig.h"
#include "Beers.h"
#include "catch.hpp"
#include "io/HMPSIO.h"

const bool dev_run = false;

TEST_CASE("external-options", "[highs_options]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  BeersInt num_options = beers.getNumOptions();
  if (dev_run) printf("Number of options is %d\n", int(num_options));
  std::string option;
  BeersOptionType type;
  bool current_bool_value, default_bool_value;
  BeersInt min_int_value, max_int_value, current_int_value, default_int_value;
  double min_double_value, max_double_value, current_double_value,
      default_double_value;
  std::string current_string_value, default_string_value;
  for (BeersInt index = 0; index < num_options; index++) {
    REQUIRE(beers.getOptionName(index, &option) == BeersStatus::kOk);
    REQUIRE(beers.getOptionType(option, &type) == BeersStatus::kOk);
    if (dev_run)
      printf("Option %2d is \"%s\" of type %d", int(index), option.c_str(),
             int(type));
    if (type == BeersOptionType::kBool) {
      REQUIRE(beers.getBoolOptionValues(option, &current_bool_value,
                                        &default_bool_value) ==
              BeersStatus::kOk);
      if (dev_run)
        printf(": current = %d; default = %d\n", current_bool_value,
               default_bool_value);
    } else if (type == BeersOptionType::kInt) {
      REQUIRE(beers.getIntOptionValues(option, &current_int_value,
                                       &min_int_value, &max_int_value,
                                       &default_int_value) == BeersStatus::kOk);
      if (dev_run)
        printf(": current = %d; min = %d; max = %d; default = %d\n",
               int(current_int_value), int(min_int_value), int(max_int_value),
               int(default_int_value));
    } else if (type == BeersOptionType::kDouble) {
      REQUIRE(beers.getDoubleOptionValues(option, &current_double_value,
                                          &min_double_value, &max_double_value,
                                          &default_double_value) ==
              BeersStatus::kOk);
      if (dev_run)
        printf(": current = %g; min = %g; max = %g; default = %g\n",
               current_double_value, min_double_value, max_double_value,
               default_double_value);
      REQUIRE(beers.getDoubleOptionValues(option, &current_double_value) ==
              BeersStatus::kOk);
      if (dev_run)
        printf("          is \"%s\" of type %d: current = %g\n", option.c_str(),
               int(type), current_double_value);
    } else {
      REQUIRE(beers.getStringOptionValues(option, &current_string_value,
                                          &default_string_value) ==
              BeersStatus::kOk);
      if (dev_run)
        printf(": current = \"%s\"; default = \"%s\"\n",
               current_string_value.c_str(), default_string_value.c_str());
    }
  }
  BeersInt num_string_option = 0;
  if (dev_run) printf("\nString options are:\n");
  for (BeersInt index = 0; index < num_options; index++) {
    beers.getOptionName(index, &option);
    beers.getOptionType(option, &type);
    beers.getStringOptionValues(option, &current_string_value);
    if (type != BeersOptionType::kString) continue;
    num_string_option++;
    if (dev_run)
      printf("%2d: %-24s \"%s\"\n", int(num_string_option), option.c_str(),
             current_string_value.c_str());
  }
}

TEST_CASE("internal-options", "[highs_options]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string model_file = test_name + ".mps";
  BeersOptions options;
  BeersLogOptions report_log_options = options.log_options;
  if (!dev_run) options.output_flag = false;
  OptionStatus return_status =
      checkOptions(report_log_options, options.records);
  REQUIRE(return_status == OptionStatus::kOk);

  // Check setting boolean options
  std::string setting_string = "fixed";
  return_status =
      setLocalOptionValue(report_log_options, "mps_parser_type_free",
                          options.log_options, options.records, setting_string);
  REQUIRE(return_status == OptionStatus::kIllegalValue);

  return_status =
      setLocalOptionValue(options.log_options, "mps_parser_type_free",
                          options.log_options, options.records, "fixed");
  REQUIRE(return_status == OptionStatus::kIllegalValue);

  return_status =
      setLocalOptionValue(options.log_options, "mps_parser_type_free",
                          options.log_options, options.records, "False");
  REQUIRE(return_status == OptionStatus::kOk);

  return_status =
      setLocalOptionValue(options.log_options, "mps_parser_type_free",
                          options.log_options, options.records, "F");
  REQUIRE(return_status == OptionStatus::kOk);

  bool mps_parser_type_free = false;
  return_status =
      setLocalOptionValue(report_log_options, "mps_parser_type_free",
                          options.records, mps_parser_type_free);
  REQUIRE(return_status == OptionStatus::kOk);

  return_status = setLocalOptionValue(report_log_options, "mps_parser_type",
                                      options.records, true);
  REQUIRE(return_status == OptionStatus::kUnknownOption);

  // Check setting BeersInt options

  return_status = setLocalOptionValue(
      options.log_options, "allowed_matrix_scale_factor", options.records, -1);
  REQUIRE(return_status == OptionStatus::kIllegalValue);

  return_status =
      setLocalOptionValue(options.log_options, "allowed_matrix_scale_factor",
                          options.records, kMaxAllowedMatrixPow2Scale + 5);
  REQUIRE(return_status == OptionStatus::kIllegalValue);

  std::string allowed_matrix_scale_factor_string = "1e-7";
  return_status = setLocalOptionValue(
      report_log_options, "allowed_matrix_scale_factor", options.log_options,
      options.records, allowed_matrix_scale_factor_string);
  REQUIRE(return_status == OptionStatus::kIllegalValue);

  return_status =
      setLocalOptionValue(report_log_options, "allowed_matrix_scale_factor",
                          options.log_options, options.records, "3.14159");

  REQUIRE(return_status == OptionStatus::kIllegalValue);

  double allowed_matrix_scale_factor_double = 1e-7;
  return_status =
      setLocalOptionValue(report_log_options, "allowed_matrix_scale_factor",
                          options.records, allowed_matrix_scale_factor_double);
  REQUIRE(return_status == OptionStatus::kIllegalValue);

  BeersInt allowed_matrix_scale_factor = 12;
  return_status =
      setLocalOptionValue(report_log_options, "allowed_matrix_scale_factor",
                          options.records, allowed_matrix_scale_factor);
  REQUIRE(return_status == OptionStatus::kOk);

  // Check setting double options

  return_status = setLocalOptionValue(report_log_options, "large_matrix_value",
                                      options.records, -1);
  REQUIRE(return_status == OptionStatus::kIllegalValue);

  return_status =
      setLocalOptionValue(report_log_options, "large_matrix_value",
                          options.log_options, options.records, "1");
  REQUIRE(return_status == OptionStatus::kOk);

  return_status = setLocalOptionValue(report_log_options, "small_matrix_value",
                                      options.records, -1);
  REQUIRE(return_status == OptionStatus::kIllegalValue);

  return_status =
      setLocalOptionValue(report_log_options, "small_matrix_value",
                          options.log_options, options.records, "1e-6");
  REQUIRE(return_status == OptionStatus::kOk);

  double small_matrix_value = 1e-7;
  return_status = setLocalOptionValue(report_log_options, "small_matrix_value",
                                      options.records, small_matrix_value);
  REQUIRE(return_status == OptionStatus::kOk);

  // Check setting string options

  return_status =
      setLocalOptionValue(report_log_options, kPresolveString,
                          options.log_options, options.records, "ml.mps");
  REQUIRE(return_status == OptionStatus::kIllegalValue);

  return_status =
      setLocalOptionValue(report_log_options, kPresolveString,
                          options.log_options, options.records, model_file);
  REQUIRE(return_status == OptionStatus::kIllegalValue);

  return_status =
      setLocalOptionValue(report_log_options, kPresolveString,
                          options.log_options, options.records, "off");
  REQUIRE(return_status == OptionStatus::kOk);

  std::string presolve = "choose";
  return_status =
      setLocalOptionValue(report_log_options, kPresolveString,
                          options.log_options, options.records, presolve);
  REQUIRE(return_status == OptionStatus::kOk);

  return_status =
      setLocalOptionValue(report_log_options, kModelFileString,
                          options.log_options, options.records, model_file);
  REQUIRE(return_status == OptionStatus::kUnknownOption);

  bool get_mps_parser_type_free;
  return_status =
      getLocalOptionValues(report_log_options, "mps_parser_type_free",
                           options.records, &get_mps_parser_type_free);
  REQUIRE(return_status == OptionStatus::kOk);
  REQUIRE(get_mps_parser_type_free == false);

  BeersInt get_allowed_matrix_scale_factor;
  return_status =
      getLocalOptionValues(report_log_options, "allowed_matrix_scale_factor",
                           options.records, &get_allowed_matrix_scale_factor);
  REQUIRE(return_status == OptionStatus::kOk);
  REQUIRE(get_allowed_matrix_scale_factor == allowed_matrix_scale_factor);

  double get_small_matrix_value;
  return_status =
      getLocalOptionValues(report_log_options, "small_matrix_value",
                           options.records, &get_small_matrix_value);
  REQUIRE(return_status == OptionStatus::kOk);
  REQUIRE(get_small_matrix_value == small_matrix_value);

  return_status = checkOptions(report_log_options, options.records);
  REQUIRE(return_status == OptionStatus::kOk);
  std::remove(model_file.c_str());
}

TEST_CASE("highs-options", "[highs_options]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);

  BeersStatus return_status;

  // Check mixed-string value
  //
  // For bool, values from a precise set can be expected
  return_status = beers.setOptionValue("mps_parser_type_free", "10true");
  REQUIRE(return_status == BeersStatus::kError);

  // For int, the number of digits scanned in the (trimmed) string to
  // get an integer must match the number of characters in the
  // (trimmed) string
  const BeersInt set_int_option_value = 10;
  BeersInt get_int_option_value;
  return_status = beers.setOptionValue("simplex_iteration_limit", " 10");
  REQUIRE(return_status == BeersStatus::kOk);
  beers.getOptionValue("simplex_iteration_limit", get_int_option_value);
  REQUIRE(get_int_option_value == set_int_option_value);

  return_status = beers.setOptionValue("simplex_iteration_limit", "10 ");
  REQUIRE(return_status == BeersStatus::kOk);
  beers.getOptionValue("simplex_iteration_limit", get_int_option_value);
  REQUIRE(get_int_option_value == set_int_option_value);

  return_status = beers.setOptionValue("simplex_iteration_limit", "1 0");
  REQUIRE(return_status == BeersStatus::kError);

  return_status = beers.setOptionValue("simplex_iteration_limit", "10.");
  REQUIRE(return_status == BeersStatus::kError);

  return_status = beers.setOptionValue("simplex_iteration_limit", "10hi");
  REQUIRE(return_status == BeersStatus::kError);

  return_status = beers.setOptionValue("simplex_iteration_limit", "10.2hi");
  REQUIRE(return_status == BeersStatus::kError);

  // For double, make sure that the string contains a numerical
  // character, otherwise anything goes!
  return_status = beers.setOptionValue("objective_bound", "1E2");
  REQUIRE(return_status == BeersStatus::kOk);
  return_status = beers.setOptionValue("objective_bound", "1.1E2");
  REQUIRE(return_status == BeersStatus::kOk);
  return_status = beers.setOptionValue("objective_bound", "1E+2");
  REQUIRE(return_status == BeersStatus::kOk);
  return_status = beers.setOptionValue("objective_bound", "1.1E+2");
  REQUIRE(return_status == BeersStatus::kOk);
  return_status = beers.setOptionValue("objective_bound", "1E-2");
  REQUIRE(return_status == BeersStatus::kOk);
  return_status = beers.setOptionValue("objective_bound", "1.1E-2");
  REQUIRE(return_status == BeersStatus::kOk);

  return_status = beers.setOptionValue("objective_bound", "-1E2");
  REQUIRE(return_status == BeersStatus::kOk);
  return_status = beers.setOptionValue("objective_bound", "-1.1E2");
  REQUIRE(return_status == BeersStatus::kOk);
  return_status = beers.setOptionValue("objective_bound", "-1E+2");
  REQUIRE(return_status == BeersStatus::kOk);
  return_status = beers.setOptionValue("objective_bound", "-1.1E+2");
  REQUIRE(return_status == BeersStatus::kOk);
  return_status = beers.setOptionValue("objective_bound", "-1E-2");
  REQUIRE(return_status == BeersStatus::kOk);
  return_status = beers.setOptionValue("objective_bound", "-1.1E-2");
  REQUIRE(return_status == BeersStatus::kOk);

  return_status = beers.setOptionValue("objective_bound", "e12");
  REQUIRE(return_status == BeersStatus::kOk);
  return_status = beers.setOptionValue("objective_bound", "1e2");
  REQUIRE(return_status == BeersStatus::kOk);
  return_status = beers.setOptionValue("objective_bound", "12e");
  REQUIRE(return_status == BeersStatus::kOk);
  return_status = beers.setOptionValue("objective_bound", "1.1e2");
  REQUIRE(return_status == BeersStatus::kOk);
  // Illegal
  return_status = beers.setOptionValue("objective_bound", "10hi");
  REQUIRE(return_status == BeersStatus::kError);
  return_status = beers.setOptionValue("objective_bound", "1d2");
  REQUIRE(return_status == BeersStatus::kError);
  return_status = beers.setOptionValue("objective_bound", "1.1d2");
  REQUIRE(return_status == BeersStatus::kError);
  return_status = beers.setOptionValue("objective_bound", "1D2");
  REQUIRE(return_status == BeersStatus::kError);
  return_status = beers.setOptionValue("objective_bound", "1.1D2");
  REQUIRE(return_status == BeersStatus::kError);

  // And the original motivation in #1250!
  return_status = beers.setOptionValue("time_limit", "hi");
  REQUIRE(return_status == BeersStatus::kError);

  // Check setting boolean options
  std::string setting_string = "fixed";
  return_status = beers.setOptionValue("mps_parser_type_free", setting_string);
  REQUIRE(return_status == BeersStatus::kError);

  return_status = beers.setOptionValue("mps_parser_type_free", "fixed");
  REQUIRE(return_status == BeersStatus::kError);

  return_status = beers.setOptionValue("mps_parser_type_free", "False");
  REQUIRE(return_status == BeersStatus::kOk);

  return_status = beers.setOptionValue("mps_parser_type_free", "F");
  REQUIRE(return_status == BeersStatus::kOk);

  bool mps_parser_type_free = false;
  return_status =
      beers.setOptionValue("mps_parser_type_free", mps_parser_type_free);
  REQUIRE(return_status == BeersStatus::kOk);

  return_status = beers.setOptionValue("mps_parser_type", true);
  REQUIRE(return_status == BeersStatus::kError);

  // Check setting BeersInt options

  return_status = beers.setOptionValue("allowed_matrix_scale_factor", -1);
  REQUIRE(return_status == BeersStatus::kError);

  return_status = beers.setOptionValue("allowed_matrix_scale_factor",
                                       kMaxAllowedMatrixPow2Scale + 5);
  REQUIRE(return_status == BeersStatus::kError);

  std::string allowed_matrix_scale_factor_string = "1e-7";
  return_status = beers.setOptionValue("allowed_matrix_scale_factor",
                                       allowed_matrix_scale_factor_string);
  REQUIRE(return_status == BeersStatus::kError);

  return_status =
      beers.setOptionValue("allowed_matrix_scale_factor", "3.14159");
  REQUIRE(return_status == BeersStatus::kError);

  double allowed_matrix_scale_factor_double = 1e-7;
  return_status = beers.setOptionValue("allowed_matrix_scale_factor",
                                       allowed_matrix_scale_factor_double);
  REQUIRE(return_status == BeersStatus::kError);

  BeersInt allowed_matrix_scale_factor = 12;
  return_status = beers.setOptionValue("allowed_matrix_scale_factor",
                                       allowed_matrix_scale_factor);
  REQUIRE(return_status == BeersStatus::kOk);

  // Check setting double options

  return_status = beers.setOptionValue("large_matrix_value", -1);
  REQUIRE(return_status == BeersStatus::kError);

  return_status = beers.setOptionValue("large_matrix_value", "1");
  REQUIRE(return_status == BeersStatus::kOk);

  return_status = beers.setOptionValue("small_matrix_value", -1);
  REQUIRE(return_status == BeersStatus::kError);

  return_status = beers.setOptionValue("small_matrix_value", "1e-6");
  REQUIRE(return_status == BeersStatus::kOk);

  double small_matrix_value = 1e-7;
  return_status =
      beers.setOptionValue("small_matrix_value", small_matrix_value);
  REQUIRE(return_status == BeersStatus::kOk);

  // Check setting string options

  return_status = beers.setOptionValue(kPresolveString, "ml.mps");
  REQUIRE(return_status == BeersStatus::kError);

  std::string model_file = "ml.mps";
  return_status = beers.setOptionValue(kPresolveString, model_file);
  REQUIRE(return_status == BeersStatus::kError);

  return_status = beers.setOptionValue(kPresolveString, "off");
  REQUIRE(return_status == BeersStatus::kOk);

  std::string presolve = "choose";
  return_status = beers.setOptionValue(kPresolveString, presolve);
  REQUIRE(return_status == BeersStatus::kOk);

  return_status = beers.setOptionValue(kModelFileString, model_file);
  REQUIRE(return_status == BeersStatus::kError);

  BeersOptionType beers_option_type;

  bool get_mps_parser_type_free;
  return_status =
      beers.getOptionValue("mps_parser_type_free", get_mps_parser_type_free);
  REQUIRE(return_status == BeersStatus::kOk);
  REQUIRE(get_mps_parser_type_free == false);

  return_status =
      beers.getOptionType("mps_parser_type_free", beers_option_type);
  REQUIRE(return_status == BeersStatus::kOk);
  REQUIRE(beers_option_type == BeersOptionType::kBool);

  BeersInt get_allowed_matrix_scale_factor;
  return_status = beers.getOptionValue("allowed_matrix_scale_factor",
                                       get_allowed_matrix_scale_factor);
  REQUIRE(return_status == BeersStatus::kOk);
  REQUIRE(get_allowed_matrix_scale_factor == allowed_matrix_scale_factor);

  return_status =
      beers.getOptionType("allowed_matrix_scale_factor", beers_option_type);
  REQUIRE(return_status == BeersStatus::kOk);
  REQUIRE(beers_option_type == BeersOptionType::kInt);

  double get_small_matrix_value;
  return_status =
      beers.getOptionValue("small_matrix_value", get_small_matrix_value);
  REQUIRE(return_status == BeersStatus::kOk);
  REQUIRE(get_small_matrix_value == small_matrix_value);

  return_status = beers.getOptionType("small_matrix_value", beers_option_type);
  REQUIRE(return_status == BeersStatus::kOk);
  REQUIRE(beers_option_type == BeersOptionType::kDouble);

  return_status = beers.getOptionType("log_file", beers_option_type);
  REQUIRE(return_status == BeersStatus::kOk);
  REQUIRE(beers_option_type == BeersOptionType::kString);

  BeersOptions options = beers.getOptions();
  REQUIRE(options.small_matrix_value == small_matrix_value);
  REQUIRE(options.allowed_matrix_scale_factor == allowed_matrix_scale_factor);
  REQUIRE(options.mps_parser_type_free == mps_parser_type_free);
  return_status = beers.setOptionValue("time_limit", 1);
  REQUIRE(return_status == BeersStatus::kOk);
}

TEST_CASE("default-options", "[highs_options]") {
  // Makes sure that the default values of options are legal!
  Beers h;
  h.setOptionValue("output_flag", dev_run);
  const std::string illegal_solver_value = "fred";
  BeersOptions options;
  options.solver = illegal_solver_value;
  REQUIRE(h.passOptions(options) == BeersStatus::kError);
  options = h.getOptions();
  REQUIRE(options.solver != illegal_solver_value);
  options.solver = illegal_solver_value;
  REQUIRE(h.passOptions(options) == BeersStatus::kError);
  options.solver = kSimplexString;
  REQUIRE(h.passOptions(options) == BeersStatus::kOk);
}

TEST_CASE("string-option-case-insensitivity", "[highs_options]") {
  Beers beers;
  beers.setOptionValue("output_flag", dev_run);
  REQUIRE(beers.setOptionValue("output_flag", "True") == BeersStatus::kOk);
  REQUIRE(beers.setOptionValue("output_flag", "TRUE ") == BeersStatus::kOk);
  REQUIRE(beers.setOptionValue("output_flag", "FaLsE") == BeersStatus::kOk);
  REQUIRE(beers.setOptionValue("output_flag", " false") == BeersStatus::kOk);
  REQUIRE(beers.setOptionValue(kParallelString, "On") == BeersStatus::kOk);
  REQUIRE(beers.setOptionValue(kParallelString, "OFF ") == BeersStatus::kOk);
  REQUIRE(beers.setOptionValue(kSolverString, " Choose") == BeersStatus::kOk);
  REQUIRE(beers.setOptionValue(kSolverString, "Simplex") == BeersStatus::kOk);
  REQUIRE(beers.setOptionValue(kSolverString, " IPM") == BeersStatus::kOk);
  REQUIRE(beers.setOptionValue(kSolverString, "IPX ") == BeersStatus::kOk);
}
