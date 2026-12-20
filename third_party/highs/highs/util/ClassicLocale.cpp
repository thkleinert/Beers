// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Numbers in text independent of the program's locale (ClassicLocale.h).
#include "util/ClassicLocale.h"

#include <cerrno>
#include <clocale>
#include <cstdlib>
#include <string>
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

namespace {

bool isDecimalDigit(char c) { return c >= '0' && c <= '9'; }

bool isWordCharacter(char c) {
  return isDecimalDigit(c) || (c >= 'a' && c <= 'z') ||
         (c >= 'A' && c <= 'Z') || c == '_';
}

// Whether the size characters of text start with the lower-case word,
// ignoring case, as a whole word
bool startsWithWord(const char* text, size_t size, const char* word) {
  size_t pos = 0;
  for (; word[pos] != '\0'; pos++) {
    if (pos >= size) return false;
    char c = text[pos];
    if (c >= 'A' && c <= 'Z') c = static_cast<char>(c - 'A' + 'a');
    if (c != word[pos]) return false;
  }
  return pos == size || !isWordCharacter(text[pos]);
}

}  // namespace

size_t classicNumberLength(const char* text, size_t size, unsigned forms) {
  size_t pos = 0;
  if (pos < size && (text[pos] == '+' || text[pos] == '-')) pos++;
  if (forms & kClassicNumberInfinity) {
    if (startsWithWord(text + pos, size - pos, "infinity")) return pos + 8;
    if (startsWithWord(text + pos, size - pos, "inf")) return pos + 3;
  }
  size_t num_digit = 0;
  while (pos < size && isDecimalDigit(text[pos])) {
    pos++;
    num_digit++;
  }
  if (pos < size && text[pos] == '.') {
    pos++;
    while (pos < size && isDecimalDigit(text[pos])) {
      pos++;
      num_digit++;
    }
  }
  if (num_digit == 0) return 0;
  if (pos < size) {
    const char c = text[pos];
    const bool exponent =
        c == 'e' || c == 'E' ||
        ((forms & kClassicNumberFortranExponent) && (c == 'd' || c == 'D'));
    if (exponent) {
      size_t exponent_pos = pos + 1;
      if (exponent_pos < size &&
          (text[exponent_pos] == '+' || text[exponent_pos] == '-'))
        exponent_pos++;
      if (exponent_pos < size && isDecimalDigit(text[exponent_pos])) {
        pos = exponent_pos;
        while (pos < size && isDecimalDigit(text[pos])) pos++;
      }
    }
  }
  return pos;
}

bool classicStrictNumber(const char* text, size_t size, unsigned forms,
                         double& value) {
  if (size == 0 || classicNumberLength(text, size, forms) != size)
    return false;
  std::string number(text, size);
  if (forms & kClassicNumberFortranExponent) {
    for (char& c : number)
      if (c == 'd' || c == 'D') c = 'e';
  }
  value = classicStrtod(number.c_str(), nullptr);
  return true;
}

bool classicStrictInteger(const char* text, size_t size, long long& value) {
  size_t pos = size > 0 && (text[0] == '+' || text[0] == '-') ? 1 : 0;
  if (pos == size) return false;
  for (size_t i = pos; i < size; i++)
    if (!isDecimalDigit(text[i])) return false;
  const std::string number(text, size);
  const int saved_errno = errno;
  errno = 0;
  const long long result = std::strtoll(number.c_str(), nullptr, 10);
  const bool out_of_range = errno == ERANGE;
  errno = saved_errno;
  if (out_of_range) return false;
  value = result;
  return true;
}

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
