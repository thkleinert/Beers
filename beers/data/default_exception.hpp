// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  C++ exception class for the bilevel solver
// -----------------------------------------------------------------------------

#ifndef UTIL_DEFAULT_EXCEPTION_CCT
#define UTIL_DEFAULT_EXCEPTION_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <iostream>
#include <exception>
#include <string>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace beers
{
  namespace util
  {

    /**
     * @brief  A default exception class
     *
     *         Derives from std::exception ON PURPOSE, so defensive
     *         `catch (const std::exception&)` guards actually match; the
     *         concrete type still matches first, so this is additive.
     *         (details: docs/internal/misc.md, "DefaultException must derive")
     */
    class DefaultException : public std::exception
    {
    public:

      /**
       *  @brief  Constructor.
       */
      DefaultException(std::string where, std::string error_msg)
	: where_(where),
	  error_msg_(error_msg),
	  what_(where_ + ": " + error_msg_)
      {}

      /** @name  Accessor. */
      //@{
      std::string where()   const { return where_; }
      std::string message() const { return error_msg_; }
      //@}

      /// "<where>: <message>"; stored so the pointer outlives the call.
      const char* what() const noexcept override { return what_.c_str(); }

    private:

      std::string where_;
      std::string error_msg_;
      std::string what_;

    };
  } // namespace util
} // namespace beers

#endif // UTIL_DEFAULT_EXCEPTION_CCT


// Local Variables:
// mode:C++
// End:
