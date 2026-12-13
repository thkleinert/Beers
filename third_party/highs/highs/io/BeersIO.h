/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file io/BeersIO.h
 * @brief IO methods for HiGHS - currently just print/log messages
 */
#ifndef BEERS_IO_H
#define BEERS_IO_H

#include <array>
#include <iostream>

#include "lp_data/BeersCallback.h"

class BeersOptions;

const BeersInt kIoBufferSize = 1024;  // 65536;

enum class BeersFileType { kMinimal = 0, kFull, kMps, kLp, kMd };

/**
 * @brief IO methods for HiGHS - currently just print/log messages
 */
const char* const BeersLogTypeTag[] = {"", "",          "",
                                       "", "WARNING: ", "ERROR:   "};
enum LogDevLevel {
  kBeersLogDevLevelMin = 0,
  kBeersLogDevLevelNone = kBeersLogDevLevelMin,  // 0
  kBeersLogDevLevelInfo,                         // 1
  kBeersLogDevLevelDetailed,                     // 2
  kBeersLogDevLevelVerbose,                      // 3
  kBeersLogDevLevelMax = kBeersLogDevLevelVerbose
};

struct BeersLogOptions {
  FILE* log_stream;
  bool* output_flag;
  bool* log_to_console;
  BeersInt* log_dev_level;
  void (*user_log_callback)(BeersLogType, const char*, void*);
  void* user_log_callback_data;
  BeersCallbackFunctionType user_callback;
  void* user_callback_data;
  bool user_callback_active;
  void clear();
  BeersLogOptions()
      : log_stream(nullptr),
        output_flag(nullptr),
        log_to_console(nullptr),
        log_dev_level(nullptr),
        user_log_callback(nullptr),
        user_log_callback_data(nullptr),
        user_callback_data(nullptr),
        user_callback_active(false){};
};

/**
 * @brief Write the HiGHS version and copyright statement
 */
void beersLogHeader(const BeersLogOptions& log_options, const bool log_githash);

/**
 * @brief Convert a double number to a string using given tolerance
 */
std::array<char, 32> beersDoubleToString(const double val,
                                         const double tolerance);

/**
 * @brief For _single-line_ user logging with message type notification
 */
// Printing format: must contain exactly one "\n" at end of format
void beersLogUser(const BeersLogOptions& log_options_, const BeersLogType type,
                  const char* format, ...);

/**
 * @brief For development logging
 */
void beersLogDev(const BeersLogOptions& log_options_, const BeersLogType type,
                 const char* format, ...);

/**
 * @brief Gets filename extension
 */
std::string getFilenameExt(const std::string& filename);

/**
 * @brief Replaces fprintf(file,... so that when file=stdout beersLogUser is
 * used
 */
// Printing format: must contain exactly one "\n" at end of format
void beersFprintfString(FILE* file, const BeersLogOptions& log_options_,
                        const std::string& s);

/**
 * @brief For development logging when true log_options may not be available -
 * indicated by null pointer
 */
void beersReportDevInfo(const BeersLogOptions* log_options,
                        const std::string& line);

void beersOpenLogFile(BeersOptions& options, const std::string& log_file);

std::string beersFormatToString(const char* format, ...);

const std::string beersBoolToString(const bool b,
                                    const BeersInt field_width = 2);

const std::string beersTimeToString(const double time);
const std::string beersTimeSecondToString(const double time);
#endif
