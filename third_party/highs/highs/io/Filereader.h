/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file io/Filereader.h
 * @brief
 */
#ifndef IO_FILEREADER_H_
#define IO_FILEREADER_H_

#include "io/BeersIO.h"
#include "lp_data/BeersOptions.h"
#include "model/BeersModel.h"

enum class FilereaderRetcode {
  kOk = 0,
  kWarning = 1,
  kFileNotFound = 2,
  kParserError = 3,
  kNotImplemented = 4,
  kTimeout
};

void interpretFilereaderRetcode(const BeersLogOptions& log_options,
                                const std::string& filename,
                                const FilereaderRetcode code);
std::string extractModelName(const std::string& filename);

class Filereader {
 public:
  virtual FilereaderRetcode readModelFromFile(const BeersOptions& options,
                                              const std::string filename,
                                              BeersModel& model) = 0;
  virtual BeersStatus writeModelToFile(const BeersOptions& options,
                                       const std::string filename,
                                       const BeersModel& model) = 0;
  static Filereader* getFilereader(const BeersLogOptions& log_options,
                                   const std::string filename);

  virtual ~Filereader(){};
};
#endif
