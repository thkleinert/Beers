// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Numbers in text independent of the program's locale: the C functions
// that read and print numbers (strtod, printf, ...) follow the program's C
// locale, so under a comma-decimal locale "1.5" reads as 1 and 1.5 prints
// as "1,5".  The readers and writers of model, solution and auxiliary
// files read and print numbers in the classic "C" locale through these.
// A Beers file kept in the vendored block beside upstream's utilities.
#ifndef UTIL_CLASSIC_LOCALE_H_
#define UTIL_CLASSIC_LOCALE_H_

// strtod in the classic "C" locale, whatever locale the program has set.
// Where the C library has no strtod_l, or the "C" locale object cannot be
// made, it is plain strtod, which follows the program's C locale.
double classicStrtod(const char* text, char** end);

// atof in the classic "C" locale: classicStrtod without the end.
double classicAtof(const char* text);

// While an object lives, the C functions that read and print numbers
// (printf, strtod, ...) work in the classic "C" locale in the calling
// thread; the other categories of the thread's locale stay, and the
// destructor restores the thread's locale.  Where the C library has no
// per-thread locale (uselocale), the object does nothing.
class ClassicNumericLocale {
 public:
  ClassicNumericLocale();
  ~ClassicNumericLocale();
  ClassicNumericLocale(const ClassicNumericLocale&) = delete;
  ClassicNumericLocale& operator=(const ClassicNumericLocale&) = delete;

 private:
  void* previous_ = nullptr;
  void* classic_ = nullptr;
};

#endif  // UTIL_CLASSIC_LOCALE_H_
