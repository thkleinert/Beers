// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  File handling class
// -----------------------------------------------------------------------------

#ifndef FILE_HANDLING_CCT
#define FILE_HANDLING_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------
#include <fstream>
#include <iostream>

#include <beers/util/log_layout.hpp>


// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace beers
{

  namespace util
  {
    /**
     * @struct  FileHandling.
     * @brief   Basic file handling class.
     */
    struct FileHandling
    {

      /**
       *  @brief  Delete empty constructor.
       */
      FileHandling() = delete;

      static
      bool
      fexists(const std::string& name)
      {
        std::ifstream f(name.c_str());
	return f.good();
      }

      static
      std::string
      get_mps_filename(const std::string& input_path)
      {
	if (fexists(input_path + std::string(".mps")))
	  {
	    return input_path + std::string(".mps");
	  }
	else if (fexists(input_path + std::string(".mps.gz")))
	  {
	    return input_path + std::string(".mps.gz");
	  }
	else
	  {
	    beers::util::log_out() << "Instance not found." << std::endl;;
	    exit(1); // should be safe to simply exit here
	  }
      }

      static
      std::string
      get_aux_filename(const std::string& input_path)
      {
	std::string aux_filename = input_path + std::string(".aux");
	if (not fexists(aux_filename))
	  {
	    beers::util::log_out() << "Auxfile not found." << std::endl;
	    exit(1); // should be safe to simply exit here
	  }
	return aux_filename;
      }

    }; // struct FileHandling

  } // namespace util

} // namespace beers

#endif // FILE_HANDLING_CCT


// Local Variables:
// mode:C++
// End:
