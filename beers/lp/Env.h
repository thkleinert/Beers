// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The engine's environment overrides (BEERS_LP_*), captured once per
// process, at the first read: when the first engine (Config::defaults())
// or the first LP of the engine's adapter is built.  Every engine instance
// -- node, probe copy, cleanup and face lanes, on every worker thread --
// and the engine's adapter (beers/lp_iface) read the same snapshot instead
// of calling getenv per construction or load (getenv is not safe against a
// concurrent setenv).  Set the variables before the first engine is built;
// a later change is not seen.
#ifndef BEERS_LP_ENV_H_
#define BEERS_LP_ENV_H_

#include <vector>

namespace beers { namespace lp {

// The value of one of the engine's BEERS_LP_* variables, nullptr when unset.
// Only the names listed in Env.cpp are captured.
const char* envValue(const char* name);

// The engine reads its variables with the syntax of the bilevel env helper
// (beers/util/env_flag.hpp), from its own copy: the engine includes nothing
// outside beers/lp.  The entry points of the library refuse a value that
// does not parse before any solve (environment_error); a value the engine
// cannot parse is therefore never met in a solve, and a reader that meets
// one (a process that drives the engine directly) takes the default and
// says nothing.

// A switch: unset -> dflt; on/true/yes or off/false/no (any case), or an
// integer (0 is off); strict, no surrounding whitespace.
bool envOn(const char* name, bool dflt);

// A comma-separated list of integers >= 0: false when unset or malformed
// (`out` unchanged), else true with the list in `out`.
bool envIntList(const char* name, std::vector<int>& out);

}}  // namespace beers::lp

#endif
