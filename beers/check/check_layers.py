#!/usr/bin/env python3
# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

"""
CTest helper: the include and name rules between the directories of beers/.

Each failure names its rule in brackets.

  [edge]       Every include of a repository header from a file under beers/
               follows an edge of ALLOWED, the include edges between
               directories (a directory is beers/<dir> or the vendored
               block third_party/highs; the files of UNITS are units of
               their own apart from their directory), or is one of
               KNOWN_EXCEPTIONS, listed one by one, or is beers/data's
               or beers/app's include of the one vendored header of
               DATA_VENDORED.  An
               include inside one directory is always allowed.  Between the layers of LAYERS
               the table follows the layer order; inside the kernel, whose
               directories include each other both ways, the table itself
               is the rule: an edge not in it fails.
  [stale]      A known exception that is no longer in the tree fails, so the
               list only shrinks.
  [order]      ALLOWED leads from no directory to one of a higher layer.
  [unit]       Every file of UNITS exists.
  [lp]         beers/lp includes nothing outside beers/lp but the standard
               library (and the SSE2 intrinsics header the dual simplex
               uses).
  [name]       beers/lp and the neutral units of beers/lp_iface (every file
               there but NOT_NEUTRAL) contain no HiGHS name (BUILTIN_NAME):
               no include, identifier or string of it in the code, and in
               comments only the phrase "HiGHS simplex" (COMMENT_PHRASE),
               which names the simplex a rule reproduces or the work
               units are fitted against.
  [neutral]    Every file of NOT_NEUTRAL exists.
  [engine]     beers/lp_iface holds two layers, told apart file by file:
               the engine adapter (ENGINE_UNITS: the units that implement
               the solver object's simplex solver over beers/lp) and the
               client side (every other file: the LP on its solver object
               that the kernel and the layers above use, and the units both
               sides share).  Outside beers/lp_iface only the tests and the
               tools include an engine unit; an engine unit includes, of the
               client side, only ENGINE_SHARED; a client unit includes an
               engine unit only when it is one of ENGINE_READERS, listed one
               by one.  Every file of ENGINE_UNITS exists, and every reader
               includes an engine unit.
  [util]       The files of beers/util include only the standard library,
               the POSIX headers of the memory probe and of the dump
               selection's directory test, other beers/util
               files and three vendored leaf headers: util/HighsInt.h,
               lp_data/HConst.h and util/ClassicLocale.h (the environment
               values are numbers in the classic locale).
  [util-body]  A function a beers/util header declares without a body is
               defined in beers/util: no file outside it defines one (a
               member function counts when it is defined as Class::name).  The
               rule reads the text, not the program: a definition is a name,
               its parameter list and then a body, a constructor's
               initializer list or a trailing return type and a body; a
               namespace-scope declaration matches any function of that name
               outside a class body qualified by nothing, beers:: or util::,
               so a function of the same name in an anonymous or another
               unqualified namespace counts as a definition; a declaration
               the header writes through a macro is not seen.
  [unresolved] An include that looks like a repository path resolves to a
               file of the tree.
  [roots]      cmake/sources.cmake names include roots.

An include resolves as the compiler resolves it: a quoted include against
the including file's directory first, then (quoted or angle) against the
include roots of cmake/sources.cmake and the test and tool targets'
EXTRA_ROOTS.  An include that resolves to no repository file is a system
header, unless its first path component is a directory under one of the
roots or it is quoted ([unresolved]); a system header outside STD_HEADERS
and GENERATED fails [lp] or [util] in those directories.  Commented-out
includes are ignored.  --self-test first checks that each mutation of the
real sources fails with the rule it breaks, and that the unmutated
positive controls pass.

Exit 0 on success, 1 otherwise.
"""

import argparse
import functools
import os
import re
import sys

EXT = (".h", ".hh", ".hpp", ".cpp", ".cc", ".cxx", ".c", ".inl", ".ipp",
       ".tpp", ".inc")
SOURCES_CMAKE = "cmake/sources.cmake"
VENDORED = "third_party/highs"

# Include roots of the test, example and tool targets beyond the library's:
# HiGHS's test helpers (check/Avgas.h), Catch, the executable's headers
# and the test helpers a tool includes by bare name.
EXTRA_ROOTS = (VENDORED, VENDORED + "/extern/catch", "beers/app", "beers/check")
# Headers the build generates (not in the source tree).
GENERATED = {"beers_version.h", "HConfig.h", "HCheckConfig.h"}

# Units of the edge rule finer than a directory: the HiGHS files Beers owns
# in beers/lp_data, beers/presolve and beers/bnb (in beers/bnb with the cut
# helpers beside them), and the solver object's header Highs.h, each group
# apart from the Beers files of its directory.  An edge to beers/lp_data,
# beers/presolve or beers/bnb reaches only the Beers files there; an edge
# to one of these units reaches only its files; a file of a unit includes
# along the edges of its unit, not of its directory.  An include inside one
# unit is always allowed, between a unit and the rest of its directory only
# along an edge.
SOLVER_HEADER = "beers/lp_data[Highs.h]"
LP_DATA_FORKED = "beers/lp_data[forked]"
PRESOLVE_FORKED = "beers/presolve[forked]"
BNB_FORKED = "beers/bnb[forked]"
UNITS = {
    "beers/lp_data/Highs.h": SOLVER_HEADER,
    "beers/lp_data/BeersSimplexSolver.cpp": LP_DATA_FORKED,
    "beers/lp_data/BeersSimplexSolver.h": LP_DATA_FORKED,
    "beers/lp_data/Highs.cpp": LP_DATA_FORKED,
    "beers/lp_data/HighsInterface.cpp": LP_DATA_FORKED,
    "beers/lp_data/HighsLp.h": LP_DATA_FORKED,
    "beers/lp_data/BeersOptions.cpp": LP_DATA_FORKED,
    "beers/lp_data/BeersOptions.h": LP_DATA_FORKED,
    "beers/lp_data/HighsSimplex.cpp": LP_DATA_FORKED,
    "beers/lp_data/HighsSimplex.h": LP_DATA_FORKED,
    "beers/presolve/Presolver.cpp": PRESOLVE_FORKED,
    "beers/presolve/PresolveMatrix.cpp": PRESOLVE_FORKED,
    "beers/presolve/PresolveImpliedBounds.cpp": PRESOLVE_FORKED,
    "beers/presolve/PresolveImpliedInts.cpp": PRESOLVE_FORKED,
    "beers/presolve/PresolveRowColReductions.cpp": PRESOLVE_FORKED,
    "beers/presolve/PresolveAggregator.cpp": PRESOLVE_FORKED,
    "beers/presolve/PresolveDominatedCols.cpp": PRESOLVE_FORKED,
    "beers/presolve/PresolveDualFixing.cpp": PRESOLVE_FORKED,
    "beers/presolve/PresolveColStuffing.cpp": PRESOLVE_FORKED,
    "beers/presolve/PresolveEnumeration.cpp": PRESOLVE_FORKED,
    "beers/presolve/PresolveProbing.cpp": PRESOLVE_FORKED,
    "beers/presolve/PresolveDependent.cpp": PRESOLVE_FORKED,
    "beers/presolve/PresolveStrengthenIneq.cpp": PRESOLVE_FORKED,
    "beers/presolve/PresolveParallelRowsAndCols.cpp": PRESOLVE_FORKED,
    "beers/presolve/PresolveVarBounds.cpp": PRESOLVE_FORKED,
    "beers/presolve/PresolveSparsify.cpp": PRESOLVE_FORKED,
    "beers/presolve/Presolver.h": PRESOLVE_FORKED,
    "beers/presolve/PostsolveStack.cpp": PRESOLVE_FORKED,
    "beers/presolve/PostsolveStack.h": PRESOLVE_FORKED,
    "beers/bnb/CutSafety.cpp": BNB_FORKED,
    "beers/bnb/CutSafety.h": BNB_FORKED,
    "beers/bnb/CutSense.h": BNB_FORKED,
    "beers/bnb/DebugSolution.cpp": BNB_FORKED,
    "beers/bnb/DebugSolution.h": BNB_FORKED,
    "beers/bnb/DomainChange.h": BNB_FORKED,
    "beers/bnb/VariableDomain.cpp": BNB_FORKED,
    "beers/bnb/VariableDomain.h": BNB_FORKED,
    "beers/bnb/LpRelaxation.cpp": BNB_FORKED,
    "beers/bnb/LpRelaxation.h": BNB_FORKED,
    "beers/bnb/BranchAndBound.cpp": BNB_FORKED,
    "beers/bnb/BranchAndBound.h": BNB_FORKED,
    "beers/bnb/BranchAndBoundData.cpp": BNB_FORKED,
    "beers/bnb/BranchAndBoundData.h": BNB_FORKED,
    "beers/bnb/TreeWorker.cpp": BNB_FORKED,
    "beers/bnb/TreeWorker.h": BNB_FORKED,
    "beers/bnb/NodeQueue.cpp": BNB_FORKED,
    "beers/bnb/NodeQueue.h": BNB_FORKED,
    "beers/bnb/NodeSearch.cpp": BNB_FORKED,
    "beers/bnb/NodeSearch.h": BNB_FORKED,
    "beers/bnb/CutSeparation.cpp": BNB_FORKED,
    "beers/bnb/CutSeparation.h": BNB_FORKED,
}

# Layers, lowest first: a directory may include its own layer and the
# layers below.  The kernel is one strongly connected knot: the forked
# HiGHS classes, the Beers member bodies of those classes (bnb, presolve,
# lp_data), the node-relaxation interface and the engine adapter (lp_iface)
# include each other.  The data layer (the instance, the model operations,
# the auxiliary LPs) builds on the kernel.
LAYERS = (
    ("leaves", (VENDORED, "beers/util", "beers/lp")),
    ("kernel", (SOLVER_HEADER, LP_DATA_FORKED, BNB_FORKED,
                PRESOLVE_FORKED, "beers/lp_data", "beers/lp_iface",
                "beers/presolve", "beers/bnb", "beers/node")),
    ("data", ("beers/data",)),
    ("padm", ("beers/padm",)),
    ("core", ("beers/core",)),
    ("executable", ("beers/app", "beers/c_api", "beers/examples")),
    ("tools", ("beers/tools",)),
    ("tests", ("beers/check",)),
)

# The include edges between directories and units.  Generated from the
# tree and reviewed: an edge against the layer order, or one inside the
# kernel that closes an unwanted cycle, is not here but in
# KNOWN_EXCEPTIONS.
ALLOWED = {
    "beers/app": {"beers/core", "beers/data", "beers/lp_data",
                  "beers/lp_iface", "beers/util"},
    "beers/c_api": {"beers/core", "beers/data", SOLVER_HEADER, "beers/util"},
    "beers/check": {"beers/core", "beers/data", SOLVER_HEADER,
                    LP_DATA_FORKED, BNB_FORKED, PRESOLVE_FORKED,
                    "beers/lp", "beers/lp_data", "beers/lp_iface",
                    "beers/bnb", "beers/node", "beers/padm", "beers/util",
                    "beers/app", "beers/c_api", VENDORED},
    "beers/core": {"beers/data", SOLVER_HEADER, LP_DATA_FORKED,
                   BNB_FORKED, "beers/lp_data", "beers/lp_iface",
                   "beers/bnb", "beers/node", "beers/padm", "beers/util",
                   VENDORED},
    "beers/data": {SOLVER_HEADER, "beers/lp_iface", "beers/util"},
    "beers/examples": {"beers/core", "beers/data"},
    SOLVER_HEADER: {LP_DATA_FORKED, VENDORED},
    LP_DATA_FORKED: {SOLVER_HEADER, BNB_FORKED, "beers/lp_data",
                     "beers/util", VENDORED},
    "beers/bnb": {SOLVER_HEADER, LP_DATA_FORKED, BNB_FORKED,
                  PRESOLVE_FORKED, "beers/lp_data", "beers/lp_iface",
                  "beers/node", "beers/util", VENDORED},
    BNB_FORKED: {SOLVER_HEADER, LP_DATA_FORKED, PRESOLVE_FORKED,
                 "beers/lp_iface", "beers/bnb", "beers/node", "beers/util",
                 VENDORED},
    PRESOLVE_FORKED: {SOLVER_HEADER, LP_DATA_FORKED, BNB_FORKED,
                      "beers/bnb", "beers/presolve", "beers/util", VENDORED},
    "beers/lp_data": {SOLVER_HEADER, LP_DATA_FORKED, "beers/node",
                      "beers/util", VENDORED},
    "beers/lp_iface": {SOLVER_HEADER, LP_DATA_FORKED, "beers/lp",
                       "beers/util", VENDORED},
    "beers/node": {BNB_FORKED, "beers/util", VENDORED},
    "beers/padm": {"beers/data", "beers/lp_iface", "beers/util", VENDORED},
    "beers/presolve": {SOLVER_HEADER, LP_DATA_FORKED, BNB_FORKED,
                       PRESOLVE_FORKED, "beers/bnb", "beers/util", VENDORED},
    "beers/tools": {SOLVER_HEADER, "beers/lp", "beers/lp_iface"},
    "beers/util": {VENDORED},
}

# Includes the table leaves out on purpose, listed one by one: (including
# file, included file, why).  Inside the kernel they are the edges that
# close a cycle the layering should not have; tools -> check points
# against the layer order.
KNOWN_EXCEPTIONS = (
    ("beers/lp_data/HighsSimplex.cpp", "beers/lp_iface/LpRouteTally.h",
     "the HiGHS simplex counts its solves in the route tally of the engine "
     "adapter, which itself wraps the solver object (BeersObjectLp.h "
     "includes Highs.h)"),
    ("beers/tools/BeersLpCleanupReplay.cpp", "beers/check/BeersLpTestKernel.h",
     "a tool built on test helpers"),
    ("beers/tools/BeersLpCleanupReplay.cpp", "beers/check/BeersTestLp.h",
     "a tool built on test helpers"),
    ("beers/tools/BeersLpCleanupReplay.cpp", "beers/check/lp_bench_platform.h",
     "a tool built on test helpers"),
    ("beers/core/joint_fixing.cpp", "beers/lp/ExactSign.h",
     "a header-only exact sum that depends on nothing; beers/lp uses it and "
     "may not include beers/util"),
    ("beers/core/block_basis.cpp", "beers/lp/ExactSign.h",
     "the same header: whether the arithmetic can be trusted to be exact"),
)

# The units of beers/lp_iface that adapt the solver object and may name
# HiGHS; every other file of beers/lp_iface is neutral.
NOT_NEUTRAL = (
    "beers/lp_iface/AuxiliarySolve.h",
    "beers/lp_iface/BeersHighsConversions.cpp",
    "beers/lp_iface/BeersHighsConversions.h",
    "beers/lp_iface/BeersObjectLp.cpp",
    "beers/lp_iface/BeersObjectLp.h",
    "beers/lp_iface/BeersSimplex.cpp",
    "beers/lp_iface/BeersSimplex.h",
    "beers/lp_iface/BeersSimplexOwnEngine.cpp",
    "beers/lp_iface/BeersSimplexOwnEngine.h",
    "beers/lp_iface/BeersSimplexRoutesHost.cpp",
    "beers/lp_iface/BeersSimplexRoutesHost.h",
    "beers/lp_iface/BeersSimplexServices.cpp",
    "beers/lp_iface/LpRequestDump.cpp",
)
# The engine adapter of beers/lp_iface: the units that implement the
# solver object's simplex solver (BeersSimplexSolver, beers/lp_data)
# over the engine of beers/lp.  The solver object reaches them through the
# factory hook only (createBeersSimplex).
ENGINE_UNITS = (
    "beers/lp_iface/BeersLpCleanupLane.cpp",
    "beers/lp_iface/BeersLpCleanupLane.h",
    "beers/lp_iface/BeersLpColdRoute.cpp",
    "beers/lp_iface/BeersLpColdRoute.h",
    "beers/lp_iface/BeersLpEditLog.cpp",
    "beers/lp_iface/BeersLpEditLog.h",
    "beers/lp_iface/BeersLpNodeState.h",
    "beers/lp_iface/BeersLpRoute.cpp",
    "beers/lp_iface/BeersLpRoute.h",
    "beers/lp_iface/BeersLpRoutes.cpp",
    "beers/lp_iface/BeersLpRoutes.h",
    "beers/lp_iface/BeersLpRoutesReport.cpp",
    "beers/lp_iface/BeersLpStartStore.cpp",
    "beers/lp_iface/BeersLpStartStore.h",
    "beers/lp_iface/BeersSimplex.cpp",
    "beers/lp_iface/BeersSimplex.h",
    "beers/lp_iface/BeersSimplexOwnEngine.cpp",
    "beers/lp_iface/BeersSimplexOwnEngine.h",
    "beers/lp_iface/BeersSimplexRoutesHost.cpp",
    "beers/lp_iface/BeersSimplexRoutesHost.h",
    "beers/lp_iface/BeersSimplexServices.cpp",
    "beers/lp_iface/LpEngineConventions.h",
    "beers/lp_iface/LpEnginePresets.h",
)
# The client-side units the engine adapter includes: the neutral request
# and result types, the route tally and the conversions of the object's
# types.
ENGINE_SHARED = (
    "beers/lp_iface/BeersHighsConversions.h",
    "beers/lp_iface/LpRouteTally.h",
    "beers/lp_iface/LpSolverTypes.h",
)
# Client units that include engine units: (file, why).
ENGINE_READERS = (
    ("beers/lp_iface/LpRequestDump.cpp",
     "a request dump records the state of the routes that answer the "
     "request (BEERS_LP_DUMP, a diagnostic)"),
)
# HiGHS names: Highs, HEkk, HiGHS and HIGHS anywhere in a name (kHighsInf,
# HIGHSINT_FORMAT), its namespaces highs:: and ipx::, and the names of its
# simplex and factor classes and constants header.
BUILTIN_NAME = re.compile(
    r"Highs|HEkk|HiGHS|HIGHS|\bhighs::|\bipx::|"
    r"\b(HFactor|HVector|HSimplex|HConst)\w*")
# The one HiGHS wording a comment of a neutral unit may use: the phrase
# "HiGHS simplex", whole and on one line, inside a comment.
COMMENT_PHRASE = re.compile(r"(?<!\w)HiGHS simplex\b")
# The C++17 standard library headers and the C library headers.
STD_HEADERS = set("""
algorithm any array atomic bitset cassert cctype cerrno cfenv cfloat charconv
chrono cinttypes climits clocale cmath codecvt complex condition_variable
csetjmp csignal cstdarg cstddef cstdint cstdio cstdlib cstring ctime cuchar
cwchar cwctype deque exception execution filesystem forward_list fstream
functional future initializer_list iomanip ios iosfwd iostream istream
iterator limits list locale map memory memory_resource mutex new numeric
optional ostream queue random ratio regex scoped_allocator set shared_mutex
sstream stack stdexcept streambuf string string_view system_error thread
tuple type_traits typeindex typeinfo unordered_map unordered_set utility
valarray variant vector
assert.h ctype.h errno.h fenv.h float.h inttypes.h limits.h locale.h math.h
setjmp.h signal.h stdarg.h stddef.h stdint.h stdio.h stdlib.h string.h
time.h uchar.h wchar.h wctype.h
""".split())
# System headers beyond the standard library, per rule.
LP_SYSTEM = {"emmintrin.h"}
UTIL_SYSTEM = {"sys/resource.h", "sys/stat.h", "unistd.h"}
# The one vendored header beers/data and beers/app include: the auxiliary
# file's numbers and the command line's numbers are read in the classic
# locale, in the readers' number grammar.
DATA_VENDORED = {VENDORED + "/highs/util/ClassicLocale.h"}
UTIL_VENDORED = {VENDORED + "/highs/util/HighsInt.h",
                 VENDORED + "/highs/lp_data/HConst.h",
                 VENDORED + "/highs/util/ClassicLocale.h"}

INCLUDE = re.compile(r'^[ \t]*#[ \t]*include[ \t]*([<"])([^">\n]+)[">]', re.M)


# The start of a raw string literal, R"delim( with an optional encoding
# prefix; group 1 is the delimiter.
RAW_STRING = re.compile(r'(?:u8|u|U|L)?R"([^()\\ \t\n"]{0,16})\(')
# A number literal's digits up to a digit separator: a token that starts
# with a decimal digit and ends at the separator.
DIGIT_SEPARATOR = re.compile(r"(?<![\w.])\d[\w'.]*\Z")
HEX_DIGITS = set("0123456789abcdefABCDEF")


# Cached: the self-test checks the tree some 30 times with a few files
# changed, and this character loop dominated its run time.
@functools.lru_cache(maxsize=None)
def strip_comments(text):
    """text with comments blanked (string literals and newlines kept)."""
    out = []
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        raw = RAW_STRING.match(text, i)
        if raw and (i == 0 or not (text[i - 1].isalnum() or text[i - 1] == "_")):
            # A raw string literal: kept whole, comment markers inside it
            # included.
            j = text.find(")" + raw.group(1) + '"', raw.end())
            j = n if j < 0 else j + len(raw.group(1)) + 2
            out.append(text[i:j])
            i = j
        elif c == "'" and DIGIT_SEPARATOR.search(text[max(0, i - 64):i]) and \
                i + 1 < n and text[i + 1] in HEX_DIGITS:
            # A digit separator (1'000, 0xFF'FF), not a character literal.
            out.append(c)
            i += 1
        elif text.startswith("//", i):
            j = text.find("\n", i)
            j = n if j < 0 else j
            out.append(" " * (j - i))
            i = j
        elif text.startswith("/*", i):
            j = text.find("*/", i + 2)
            j = n if j < 0 else j + 2
            out.append("".join(ch if ch == "\n" else " " for ch in text[i:j]))
            i = j
        elif c in "\"'":
            j = i + 1
            while j < n and text[j] != c and text[j] != "\n":
                j += 2 if text[j] == "\\" else 1
            j = min(j + 1, n)
            out.append(text[i:j])
            i = j
        else:
            out.append(c)
            i += 1
    return "".join(out)


def include_roots(root):
    """The library's include roots, in order, from cmake/sources.cmake."""
    with open(os.path.join(root, SOURCES_CMAKE)) as f:
        text = f.read()
    m = re.search(r"set\(include_dirs\n(.*?)\)\n", text, re.S)
    roots = []
    for line in (m.group(1) if m else "").splitlines():
        r = re.search(r"\$\{PROJECT_SOURCE_DIR\}/?([^>]*)>", line)
        if r:
            roots.append(r.group(1).rstrip("/"))
    return roots


def directory(rel):
    """The directory a repository file belongs to (its unit when UNITS names
    it), or None outside the rules (a file directly under beers/)."""
    if rel in UNITS:
        return UNITS[rel]
    parts = rel.split("/")
    if rel.startswith(VENDORED + "/"):
        return VENDORED
    if parts[0] != "beers" or len(parts) < 3:
        return None
    return "beers/" + parts[1]


def resolve(files, roots, cur, quote, inc):
    """The repository file an include names, or None for a system header."""
    bases = ([os.path.dirname(cur)] if quote == '"' else []) + roots
    for b in bases:
        p = os.path.normpath(os.path.join(b, inc)).replace(os.sep, "/")
        if p in files:
            return p
    return None


def root_dirs(files, roots):
    """The first path components an include can name below an include
    root: the directories directly under each root."""
    out = set()
    for rel in files:
        for r in roots:
            prefix = r + "/" if r else ""
            if rel.startswith(prefix):
                rest = rel[len(prefix):].split("/")
                if len(rest) > 1:
                    out.add(rest[0])
    return out


def layer_of():
    return {d: i for i, (_, dirs) in enumerate(LAYERS) for d in dirs}


def check(files, roots):
    """files: {relative path: text} (beers/ and the vendored block).
    Returns a list of error lines, each starting with its rule."""
    errors = []
    if not roots:
        return [f"[roots] {SOURCES_CMAKE} names no include root"]
    layer = layer_of()
    for src, dsts in sorted(ALLOWED.items()):
        for dst in sorted(dsts):
            if src not in layer or dst not in layer:
                errors.append(f"[order] ALLOWED: {src} -> {dst}: a directory "
                              "without a layer")
            elif layer[dst] > layer[src]:
                errors.append(f"[order] ALLOWED: {src} -> {dst} leads to a "
                              "higher layer")
    for rel in NOT_NEUTRAL:
        if rel not in files:
            errors.append(f"[neutral] NOT_NEUTRAL: {rel} does not exist")
    for rel in ENGINE_UNITS:
        if rel not in files:
            errors.append(f"[engine] ENGINE_UNITS: {rel} does not exist")
    for rel in UNITS:
        if rel not in files:
            errors.append(f"[unit] UNITS: {rel} does not exist")
    engine = set(ENGINE_UNITS)
    readers = {f for f, _ in ENGINE_READERS}
    seen_readers = set()
    dirs = root_dirs(files, roots)
    known = {(a, b) for a, b, _ in KNOWN_EXCEPTIONS}
    seen_known = set()
    for rel, text in sorted(files.items()):
        if not rel.startswith("beers/"):
            continue
        src = directory(rel)
        in_lp = src == "beers/lp"
        in_util = src == "beers/util"
        code = strip_comments(text)
        for m in INCLUDE.finditer(code):
            quote, inc = m.group(1), m.group(2).strip()
            ln = code.count("\n", 0, m.start()) + 1
            where = (f"{rel}:{ln}: #include "
                     f"{quote}{inc}{'>' if quote == '<' else quote}")
            target = resolve(files, roots, rel, quote, inc)
            if target is None:
                if inc.rsplit("/", 1)[-1] in GENERATED:
                    continue
                if inc in STD_HEADERS:
                    continue
                if quote == '"' or inc.split("/", 1)[0] in dirs:
                    errors.append(f"[unresolved] {where}: resolves to no file "
                                  "of the tree")
                elif in_lp and inc not in LP_SYSTEM:
                    errors.append(f"[lp] {where}: beers/lp includes a header "
                                  "outside the standard library")
                elif in_util and inc not in UTIL_SYSTEM:
                    errors.append(f"[util] {where}: a beers/util file "
                                  "includes a header outside the standard "
                                  "library")
                continue
            dst = directory(target)
            if target in engine and rel not in engine:
                if rel in readers:
                    seen_readers.add(rel)
                elif src not in ("beers/check", "beers/tools"):
                    errors.append(f"[engine] {where}: {rel} is not an "
                                  "engine unit and includes the engine "
                                  "unit " + target)
            if rel in engine and dst == "beers/lp_iface" and \
                    target not in engine and target not in ENGINE_SHARED:
                errors.append(f"[engine] {where}: the engine unit {rel} "
                              f"includes the client unit {target}")
            if (rel, target) in known:
                seen_known.add((rel, target))
                continue
            if in_lp and dst != "beers/lp":
                errors.append(f"[lp] {where}: beers/lp includes {target}")
                continue
            if in_util and dst != "beers/util" and \
                    target not in UTIL_VENDORED:
                errors.append(f"[util] {where}: a beers/util file includes "
                              f"{target}")
                continue
            if src is None or dst is None or dst == src:
                continue
            if src in ("beers/data", "beers/app") and target in DATA_VENDORED:
                continue
            if dst not in ALLOWED.get(src, ()):
                errors.append(f"[edge] {where}: {src} -> {dst} is not an "
                              f"allowed include edge ({target})")
        if in_lp or (src == "beers/lp_iface" and rel not in NOT_NEUTRAL):
            for m in BUILTIN_NAME.finditer(text):
                p = COMMENT_PHRASE.match(text, m.start())
                if p and not code[p.start():p.end()].strip():
                    continue
                ln = text.count("\n", 0, m.start()) + 1
                errors.append(f"[name] {rel}:{ln}: HiGHS name "
                              f"{m.group(0)} in a neutral unit")
    for a, b in sorted(known - seen_known):
        errors.append(f"[stale] KNOWN_EXCEPTIONS: {a} -> {b} is not in the "
                      "tree; remove it from the list")
    for f in sorted(readers - seen_readers):
        errors.append(f"[engine] ENGINE_READERS: {f} includes no engine "
                      "unit; remove it from the list")
    errors += util_body_errors(files)
    return errors


PREPROCESSOR = re.compile(r"^[ \t]*#.*$", re.M)
ATTRIBUTE = re.compile(r"__attribute__\s*\(\((?:[^()]|\([^()]*\))*\)\)")
LITERAL = re.compile(r'"(?:\\.|[^"\\\n])*"|\'(?:\\.|[^\'\\\n])*\'')
DECL_HEAD = re.compile(r"^\s*((?:[\w:<>,&*~]+\s+)+?)(~?[A-Za-z_]\w*)\s*\(", re.S)
DECL_TAIL = re.compile(r"\)\s*(?:const\s*)?(?:noexcept\s*)?(?:override\s*)?$")
NOT_A_TYPE = {"return", "inline", "static", "using", "typedef", "friend",
              "delete", "new", "else", "if", "while", "for", "switch",
              "throw", "case", "goto", "do", "constexpr", "template"}


def util_declarations(code):
    """(class, function) of every function `code` (a header, comments
    stripped) declares without a body at namespace or class scope; class
    is "" at namespace scope."""
    code = ATTRIBUTE.sub("", PREPROCESSOR.sub("", LITERAL.sub('""', code)))
    out = set()
    stack = []  # (kind, class name) per open brace
    start = paren = 0
    for i, c in enumerate(code):
        if c == "(":
            paren += 1
        elif c == ")":
            paren -= 1
        if paren or c not in "{;}":
            continue
        stmt = code[start:i]
        start = i + 1
        if c == "{":
            m = re.search(r"\b(?:class|struct|union)\s+(\w+)", stmt)
            if re.search(r"\bnamespace\b", stmt):
                stack.append(("ns", ""))
            elif m and "(" not in stmt:
                stack.append(("class", m.group(1)))
            else:
                stack.append(("other", ""))
            continue
        if c == "}":
            if stack:
                stack.pop()
            continue
        if any(k == "other" for k, _ in stack):
            continue
        cls = stack[-1][1] if stack and stack[-1][0] == "class" else ""
        text = stmt.strip()
        if not DECL_TAIL.search(text):
            continue  # a pure, defaulted or deleted function, or no function
        m = DECL_HEAD.match(text)
        if m and not set(m.group(1).split()) & NOT_A_TYPE:
            out.add((cls, m.group(2)))
        elif cls:
            m = re.match(r"^(?:explicit\s+)?(~?[A-Za-z_]\w*)\s*\(", text)
            if m:
                out.add((cls, m.group(1)))
    return out


def closing_paren(code, i):
    depth = 0
    for j in range(i, len(code)):
        if code[j] == "(":
            depth += 1
        elif code[j] == ")":
            depth -= 1
            if depth == 0:
                return j
    return -1


@functools.lru_cache(maxsize=None)
def util_body_definitions(code, names):
    """(line, class, name) of every definition in `code` (comments
    stripped) of a function named in `names` (sorted (class, name) pairs):
    the name, Class::name for a member, then its parameter list, then a
    body or a constructor's initializer list."""
    bare = sorted({n for _, n in names})
    members = {}
    for cls, n in names:
        members.setdefault(n, set()).add(cls)
    pat = re.compile(r"(?<![\w.>])((?:\w+\s*::\s*)*)(" +
                     "|".join(re.escape(n) for n in bare) + r")\s*\(")
    # The class bodies of `code`: a namespace-scope function is not
    # defined inside one.
    blanked = LITERAL.sub(lambda m: " " * len(m.group(0)), code)
    bodies, stack, start = [], [], 0
    for i, c in enumerate(blanked):
        if c not in "{;}":
            continue
        if c == "{":
            stmt = blanked[start:i]
            stack.append((i, bool(re.search(r"\b(?:class|struct|union)\s+\w+",
                                            stmt)) and "(" not in stmt))
        elif c == "}" and stack:
            at, is_class = stack.pop()
            if is_class:
                bodies.append((at, i))
        start = i + 1
    out = []
    for m in pat.finditer(code):
        j = closing_paren(code, m.end() - 1)
        if j < 0 or not re.match(r"\s*(?:const\s*|noexcept\s*|override\s*)*"
                                 r"(?:->\s*[\w:<>,&*\s]+)?"
                                 r"(?:\{|:(?!:))", code[j + 1:j + 400]):
            continue
        quals = [q.strip() for q in m.group(1).split("::") if q.strip()]
        owner = quals[-1] if quals else ""
        in_class = any(a < m.start() < b for a, b in bodies)
        for cls in members[m.group(2)]:
            if (cls == "" and not in_class and owner in ("", "beers", "util")) \
                    or (cls and cls == owner):
                out.append((code.count("\n", 0, m.start()) + 1, cls,
                            m.group(2)))
    return tuple(out)


def util_body_errors(files):
    """[util-body]."""
    errors = []
    declared = set()
    for rel, text in files.items():
        if directory(rel) == "beers/util" and rel.endswith((".h", ".hpp")):
            declared |= util_declarations(strip_comments(text))
    names = tuple(sorted(declared))
    for rel, text in sorted(files.items()):
        if not rel.startswith("beers/") or directory(rel) == "beers/util":
            continue
        for ln, cls, name in util_body_definitions(strip_comments(text),
                                                   names):
            errors.append(f"[util-body] {rel}:{ln}: defines "
                          f"{(cls + '::') if cls else ''}{name}, which a "
                          "beers/util header declares")
    return errors


def load(root):
    files = {}
    for d in ("beers", VENDORED):
        for base, dirs, names in os.walk(os.path.join(root, d)):
            rel_base = os.path.relpath(base, root).replace(os.sep, "/")
            for f in names:
                if f.endswith(EXT):
                    with open(os.path.join(base, f), errors="replace") as fh:
                        files[rel_base + "/" + f] = fh.read()
    return files


def self_test(files, roots):
    """Each mutation of the real sources must fail with its rule; the
    positive controls must pass."""
    lp = "beers/lp/Engine.h"
    neutral = "beers/lp_iface/LpRouteTally.h"
    util = "beers/util/log_layout.hpp"
    util_body = "beers/util/log_layout.cpp"
    kernel = "beers/bnb/RootPrimal.cpp"
    node = "beers/node/node_relaxation.h"
    exception = KNOWN_EXCEPTIONS[0][0]
    def add(path, line):
        return dict(files, **{path: files[path] + "\n" + line + "\n"})
    mutations = [
        ("beers/lp including a forked header", "lp",
         add(lp, '#include "beers/lp_data/Highs.h"')),
        ("beers/lp including a vendored header through a root", "lp",
         add(lp, "#include <lp_data/HConst.h>")),
        ("beers/lp including a non-standard system header", "lp",
         add(lp, "#include <omp.h>")),
        ("Highs in a name in beers/lp", "name", add(lp, "// HighsInt")),
        ("Highs inside a name in beers/lp", "name",
         add(lp, "const double x = kHighsInf;")),
        ("an all-caps HIGHS name in beers/lp", "name",
         add(lp, "#define F HIGHSINT_FORMAT")),
        ("the highs:: namespace in beers/lp", "name",
         add(lp, "using highs::parallel::TaskGroup;")),
        ("the ipx:: namespace in beers/lp", "name", add(lp, "ipx::Int i;")),
        ("HFactor in beers/lp", "name", add(lp, "class HFactor;")),
        ("HVector in beers/lp", "name", add(lp, "struct HVectorBase;")),
        ("HSimplex in beers/lp", "name", add(lp, "// HSimplexNla")),
        ("HConst in beers/lp", "name", add(lp, "// see HConst.h")),
        ("HEkk in a neutral beers/lp_iface unit", "name",
         add(neutral, "struct HEkk;")),
        ("a HiGHS name in a new beers/lp_iface unit", "name",
         dict(files, **{"beers/lp_iface/NewUnit.h": "class HighsLp;\n"})),
        ("HighsLp in a comment of beers/lp", "name",
         add(lp, "// as the HiGHS simplex fills its HighsLp")),
        ("HighsLp in the code of beers/lp", "name",
         add(lp, "struct HighsLp;  // the HiGHS simplex")),
        ("HiGHS alone in a comment of beers/lp", "name",
         add(lp, "// as HiGHS does")),
        ("HiGHS alone in a comment of a neutral beers/lp_iface unit", "name",
         add(neutral, "// the HiGHS presolve")),
        ("the phrase broken over two comment lines in beers/lp", "name",
         add(lp, "// as the HiGHS\n// simplex does")),
        ("the phrase inside a longer word in beers/lp", "name",
         add(lp, "// kHiGHS simplex")),
        ("HEkk in a comment beside the phrase in beers/lp", "name",
         add(lp, "// the HiGHS simplex (HEkk)")),
        ("the phrase in a string literal of beers/lp", "name",
         add(lp, 'const char* kName = "HiGHS simplex";')),
        ("the phrase in a block comment around code in beers/lp", "name",
         add(lp, "/* the HiGHS simplex */ HighsInt i;")),
        ("the phrase after a quote inside a raw string in beers/lp", "name",
         add(lp, 'const char* s = R"(a " // HiGHS simplex )";')),
        ("the phrase on a line of its own inside a raw string of a neutral "
         "beers/lp_iface unit", "name",
         add(neutral, 'const char* s = R"(\n// HiGHS simplex\n)";')),
        ("the phrase in a string after a digit separator in beers/lp", "name",
         add(lp, "int a = 1'000; const char* s = \"'// HiGHS simplex\";")),
        ("an include of a HiGHS header beside the phrase in beers/lp", "lp",
         add(lp, '#include "lp_data/HighsLp.h"  // the HiGHS simplex')),
        ("the kernel including an engine unit", "engine",
         add(kernel, '#include "beers/lp_iface/BeersLpRoutes.h"')),
        ("a client unit including an engine unit", "engine",
         add("beers/lp_iface/BeersObjectLp.cpp",
             '#include "beers/lp_iface/BeersSimplex.h"')),
        ("an engine unit including a client unit", "engine",
         add("beers/lp_iface/BeersLpRoute.h",
             '#include "beers/lp_iface/BeersObjectLp.h"')),
        ("a listed engine unit missing", "engine",
         {k: v for k, v in files.items()
          if k != "beers/lp_iface/BeersLpEditLog.h"}),
        ("a listed non-neutral unit missing", "neutral",
         {k: v for k, v in files.items()
          if k != "beers/lp_iface/AuxiliarySolve.h"}),
        ("a beers/util header including a vendored header beyond the three",
         "util", add(util, '#include "lp_data/HighsLp.h"')),
        ("beers/data including a vendored header beyond util/ClassicLocale.h",
         "edge", add("beers/data/aux_file_parser.cpp",
                     '#include "lp_data/HighsLp.h"')),
        ("a beers/util header including a non-standard system header",
         "util", add(util, "#include <omp.h>")),
        ("a beers/util header including another beers/ directory", "util",
         add(util, '#include "beers/data/model_ops.h"')),
        ("a beers/util body including another beers/ directory", "util",
         add(util_body, '#include "beers/data/model_ops.h"')),
        ("a body of a beers/util function outside beers/util", "util-body",
         add(kernel, "std::ostream& log_out() { return std::cout; }")),
        ("a body of a beers/util function with a trailing return type "
         "outside beers/util", "util-body",
         add(kernel, "auto beers::util::log_now() -> double { return 0; }")),
        ("a body of a beers/util member function outside beers/util",
         "util-body", add(kernel, "beers::util::VerboseScope::~VerboseScope()"
                                  " {}")),
        ("the kernel including beers/core", "edge",
         add(kernel, '#include "beers/core/solver.h"')),
        ("the kernel including beers/data", "edge",
         add(kernel, '#include "beers/data/aux_lp.h"')),
        ("an angle include of a repository header against an edge", "edge",
         add(kernel, "#include <beers/core/solver.h>")),
        ("beers/node including a Beers file of beers/bnb", "edge",
         add(node, '#include "beers/bnb/LambdaCleanup.h"')),
        ("beers/app including the solver object's header", "edge",
         add("beers/app/command_line.cpp",
             '#include "beers/lp_data/Highs.h"')),
        ("a Beers file of beers/lp_data including a HiGHS file of "
         "beers/bnb", "edge", add("beers/lp_data/EnvironmentCheck.cpp",
                                  '#include "beers/bnb/BranchAndBound.h"')),
        ("a HiGHS file of beers/lp_data including a Beers file of beers/bnb",
         "edge", add("beers/lp_data/Highs.cpp",
                     '#include "beers/bnb/LambdaCleanup.h"')),
        ("a HiGHS file of beers/bnb including a Beers file of beers/lp_data",
         "edge", add("beers/bnb/VariableDomain.cpp",
                     '#include "beers/lp_data/EnvironmentCheck.h"')),
        ("a HiGHS file of beers/lp_data including beers/node", "edge",
         add("beers/lp_data/BeersOptions.cpp",
             '#include "beers/node/node_relaxation.h"')),
        ("beers/core including a HiGHS file of beers/presolve", "edge",
         add("beers/core/solver.cpp", '#include "beers/presolve/Presolver.h"')),
        ("a listed unit file missing", "unit",
         {k: v for k, v in files.items()
          if k != "beers/presolve/PostsolveStack.cpp"}),
        ("a listed unit file of beers/bnb missing", "unit",
         {k: v for k, v in files.items() if k != "beers/bnb/CutSense.h"}),
        ("a kernel-internal edge not in the table", "edge",
         add(node, '#include "beers/presolve/PresolveTiming.h"')),
        ("a known exception gone from the tree", "stale",
         dict(files, **{exception: files[exception].replace(
             '#include "%s"' % KNOWN_EXCEPTIONS[0][1], "")})),
        ("a quoted include that resolves to no file", "unresolved",
         add(kernel, '#include "beers/bnb/NoSuchHeader.h"')),
        ("an angle include of a repository path that resolves to no file",
         "unresolved", add(kernel, "#include <beers/bnb/NoSuchHeader.h>")),
    ]
    ok = True
    for what, rule, mutated in mutations:
        errors = check(mutated, roots)
        if not any(e.startswith(f"[{rule}]") for e in errors):
            ok = False
            print(f"self-test: {what}: no [{rule}] failure "
                  f"(got {errors[:2]})")
    if not check(files, []) == [f"[roots] {SOURCES_CMAKE} names no include "
                                "root"]:
        ok = False
        print("self-test: no include roots: no [roots] failure")
    saved = ALLOWED["beers/bnb"]
    ALLOWED["beers/bnb"] = saved | {"beers/core"}
    if not any(e.startswith("[order]") for e in check(files, roots)):
        ok = False
        print("self-test: an allowed edge to a higher layer: no [order] "
              "failure")
    ALLOWED["beers/bnb"] = saved
    controls = [
        ("a commented-out include",
         add(kernel, '// #include "beers/core/solver.h"')),
        ("a HiGHS name in a non-neutral beers/lp_iface unit",
         add("beers/lp_iface/BeersObjectLp.h", "// HighsInt kHighsInf")),
        ("the phrase HiGHS simplex in a comment of beers/lp",
         add(lp, "// as the HiGHS simplex's synthetic ticks")),
        ("the phrase HiGHS simplex in a block comment of beers/lp",
         add(lp, "/* the HiGHS simplex keeps it */")),
        ("the phrase HiGHS simplex in a comment of a neutral beers/lp_iface "
         "unit", add(neutral, "// as the HiGHS simplex computes it")),
        ("the phrase in a comment after a digit separator in beers/lp",
         add(lp, "constexpr int kN = 1'000;  // the HiGHS simplex's cap")),
        ("a Beers file of beers/lp_data including the solver object's "
         "header", add("beers/lp_data/EnvironmentCheck.cpp",
                       '#include "beers/lp_data/Highs.h"')),
        ("beers/node including a HiGHS file of beers/bnb",
         add(node, '#include "beers/bnb/BranchAndBound.h"')),
        ("a HiGHS file of beers/bnb including a Beers file of beers/bnb",
         add("beers/bnb/VariableDomain.cpp",
             '#include "beers/bnb/LambdaCleanup.h"')),
        ("a Beers file of beers/bnb including a Beers file of beers/lp_data",
         add(kernel, '#include "beers/lp_data/EnvironmentCheck.h"')),
        ("a POSIX system header outside beers/lp and beers/util",
         add(kernel, "#include <sys/time.h>")),
        ("a call of a beers/util function outside beers/util",
         add(kernel, "static void f() { if (beers::util::beers_verbose()) {} }")),
    ]
    for what, mutated in controls:
        errors = check(mutated, roots)
        if errors:
            ok = False
            print(f"self-test: the check failed on {what}: {errors[:2]}")
    n = len(mutations) + 2
    print("self-test: " + (f"ok ({n} mutations fail with their rule, "
                           f"{len(controls)} controls pass)" if ok
                           else "FAILED"))
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    files = load(a.root)
    roots = include_roots(a.root)
    roots = roots + list(EXTRA_ROOTS) if roots else []
    ok = self_test(files, roots) if a.self_test else True
    errors = check(files, roots)
    for e in errors:
        print(e)
    print("layer check: " + ("FAILED" if errors else "ok"))
    return 0 if ok and not errors else 1


if __name__ == "__main__":
    sys.exit(main())
