// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Numbers in text independent of the program's locale (ClassicLocale.h).
#include "util/ClassicLocale.h"

#include <clocale>
#include <cstdlib>
#if defined(_WIN32)
#include <locale.h>
#define BEERS_HAVE_STRTOD_L 1
#elif defined(__APPLE__) || defined(__FreeBSD__)
#include <xlocale.h>
#define BEERS_HAVE_STRTOD_L 1
#define BEERS_HAVE_USELOCALE 1
#elif defined(__GLIBC__)
#define BEERS_HAVE_STRTOD_L 1
#define BEERS_HAVE_USELOCALE 1
#endif

double classicStrtod(const char* text, char** end) {
#if defined(_WIN32)
  static const _locale_t c_locale = _create_locale(LC_NUMERIC, "C");
  if (c_locale != nullptr) return _strtod_l(text, end, c_locale);
#elif defined(BEERS_HAVE_STRTOD_L)
  static const locale_t c_locale =
      newlocale(LC_NUMERIC_MASK, "C", static_cast<locale_t>(0));
  if (c_locale != static_cast<locale_t>(0))
    return strtod_l(text, end, c_locale);
#endif
  return std::strtod(text, end);
}

double classicAtof(const char* text) { return classicStrtod(text, nullptr); }

ClassicNumericLocale::ClassicNumericLocale() {
#if defined(BEERS_HAVE_USELOCALE)
  const locale_t current = uselocale(static_cast<locale_t>(0));
  const locale_t base = duplocale(current);
  if (base == static_cast<locale_t>(0)) return;
  const locale_t classic = newlocale(LC_NUMERIC_MASK, "C", base);
  if (classic == static_cast<locale_t>(0)) {
    freelocale(base);
    return;
  }
  previous_ = static_cast<void*>(uselocale(classic));
  classic_ = static_cast<void*>(classic);
#endif
}

ClassicNumericLocale::~ClassicNumericLocale() {
#if defined(BEERS_HAVE_USELOCALE)
  if (classic_ == nullptr) return;
  uselocale(static_cast<locale_t>(previous_));
  freelocale(static_cast<locale_t>(classic_));
#endif
}
