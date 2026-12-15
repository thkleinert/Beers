#!/usr/bin/env python3
"""
CTest helper: the include and name rules between the directories of beers/.

  1. Every include of a repository header from a file under beers/ follows
     an edge of ALLOWED, the include edges between directories (a directory
     is beers/<dir>, beers/forked/<dir> or the vendored block
     third_party/highs), or is one of KNOWN_BACK_EDGES, the includes that
     point against the layer order and are listed one by one.  An include
     inside one directory is always allowed.  A known back edge that is no
     longer in the tree fails too, so the list only shrinks.
  2. ALLOWED itself respects the layer order of LAYERS: no edge leads from
     a directory to one of a higher layer.
  3. beers/lp includes nothing outside beers/lp but the standard library
     (and the SSE2 intrinsics header the dual simplex uses).
  4. beers/lp and the neutral units of beers/lp_iface (every file there but
     NOT_NEUTRAL) contain no name of the built-in solver: no token that
     starts with Highs, HEkk or HiGHS, comments included.
  5. The headers of beers/util include only the standard library, the two
     POSIX headers of the memory probe, other beers/util headers and the two
     vendored leaf headers util/HighsInt.h and lp_data/HConst.h.

An include resolves as the compiler resolves it: a quoted include against
the including file's directory first, then (quoted or not) against the
include roots of cmake/sources.cmake and the test and tool targets'
EXTRA_ROOTS.  An include that resolves to no repository file is a system
header; one that is neither in STD_HEADERS, GENERATED nor a rule's own
allowance fails rule 3 or 5, and an unknown quoted include fails rule 1.
Commented-out includes are ignored.  --self-test first checks that the
check fails on mutated copies of the real sources.

Exit 0 on success, 1 otherwise.
"""

import argparse
import os
import re
import sys

EXT = (".h", ".hh", ".hpp", ".cpp", ".cc", ".cxx", ".c")
SOURCES_CMAKE = "cmake/sources.cmake"
VENDORED = "third_party/highs"

# Include roots of the test, example and tool targets beyond the library's:
# upstream's test helpers (check/Avgas.h), Catch, the executable's headers
# and the test helpers a tool includes by bare name.
EXTRA_ROOTS = (VENDORED, VENDORED + "/extern/catch", "beers/app", "beers/check")
# Headers the build generates (not in the source tree).
GENERATED = {"beers_version.h", "HConfig.h", "HCheckConfig.h"}

# Layers, lowest first: a directory may include its own layer and the
# layers below.  The kernel is one strongly connected knot: the forked
# HiGHS classes, the Beers member bodies of those classes (mip, presolve,
# lp_data), the node-relaxation interface, the engine adapter (lp_iface)
# and the data layer include each other.
LAYERS = (
    ("leaves", (VENDORED, "beers/util", "beers/lp")),
    ("kernel", ("beers/forked", "beers/forked/lp_data", "beers/forked/mip",
                "beers/forked/presolve", "beers/lp_data", "beers/lp_iface",
                "beers/presolve", "beers/mip", "beers/node", "beers/data")),
    ("padm", ("beers/padm",)),
    ("core", ("beers/core",)),
    ("executable", ("beers/app", "beers/examples")),
    ("tools", ("beers/tools",)),
    ("tests", ("beers/check",)),
)

# The include edges between directories.  Generated from the tree and
# reviewed: an edge against the layer order is not here but in
# KNOWN_BACK_EDGES.
ALLOWED = {
    "beers/app": {"beers/core", "beers/data", "beers/lp_iface", "beers/util"},
    "beers/check": {"beers/core", "beers/data", "beers/forked",
                    "beers/forked/lp_data", "beers/forked/mip",
                    "beers/forked/presolve", "beers/lp", "beers/lp_iface",
                    "beers/mip", "beers/node", "beers/padm", "beers/util",
                    "beers/app", VENDORED},
    "beers/core": {"beers/data", "beers/forked", "beers/forked/lp_data",
                   "beers/forked/mip", "beers/forked/presolve",
                   "beers/lp_iface", "beers/mip", "beers/node", "beers/padm",
                   "beers/util", VENDORED},
    "beers/data": {"beers/forked", "beers/lp_iface", "beers/util"},
    "beers/examples": {"beers/core", "beers/data"},
    "beers/forked": {"beers/forked/lp_data", VENDORED},
    "beers/forked/lp_data": {"beers/forked", "beers/forked/mip",
                             "beers/lp_data", "beers/util", VENDORED},
    "beers/forked/mip": {"beers/forked", "beers/forked/lp_data",
                         "beers/forked/presolve", "beers/lp_iface",
                         "beers/mip", "beers/node", "beers/util", VENDORED},
    "beers/forked/presolve": {"beers/forked", "beers/forked/lp_data",
                              "beers/forked/mip", "beers/mip",
                              "beers/presolve", "beers/util", VENDORED},
    "beers/lp_data": {"beers/forked", "beers/forked/lp_data", VENDORED},
    "beers/lp_iface": {"beers/forked", "beers/forked/lp_data", "beers/lp",
                       "beers/util", VENDORED},
    "beers/mip": {"beers/forked", "beers/forked/lp_data", "beers/forked/mip",
                  "beers/forked/presolve", "beers/lp_iface", "beers/node",
                  "beers/util", VENDORED},
    "beers/node": {"beers/forked/mip", "beers/util", VENDORED},
    "beers/padm": {"beers/data", "beers/lp_iface", "beers/util", VENDORED},
    "beers/presolve": {"beers/forked", "beers/forked/lp_data",
                       "beers/forked/mip", "beers/forked/presolve",
                       "beers/mip", "beers/util", VENDORED},
    "beers/tools": {"beers/forked", "beers/lp", "beers/lp_iface"},
    "beers/util": {VENDORED},
}

# Includes against the layer order: (including file, included file, why).
KNOWN_BACK_EDGES = (
    ("beers/mip/LambdaCleanup.cpp", "beers/data/aux_lp.h",
     "the MIP layer reaches the data layer's auxiliary LP; the only edge "
     "from the MIP layer into beers/data"),
    ("beers/node/default_node_relaxation.h", "beers/mip/LambdaCleanup.h",
     "the default node relaxation's header names the lambda cleanup while "
     "beers/forked/mip/HighsSearch.h includes the node-relaxation "
     "interface: a header-level cycle between beers/node and the MIP layer"),
    ("beers/forked/lp_data/HighsSimplex.cpp", "beers/lp_iface/LpRouteTally.h",
     "the solver object's built-in simplex counts its routes in the engine "
     "adapter, which itself wraps the solver object (BeersObjectLp.h "
     "includes Highs.h)"),
    ("beers/tools/BeersLpCleanupReplay.cpp", "beers/check/BeersLpTestKernel.h",
     "a tool built on test helpers"),
    ("beers/tools/BeersLpCleanupReplay.cpp", "beers/check/BeersTestLp.h",
     "a tool built on test helpers"),
    ("beers/tools/BeersLpCleanupReplay.cpp", "beers/check/lp_bench_platform.h",
     "a tool built on test helpers"),
)

# The units of beers/lp_iface that adapt the built-in solver object and may
# name it; every other file of beers/lp_iface is neutral.
NOT_NEUTRAL = (
    re.compile(r"beers/lp_iface/BeersSimplex\w*\.(h|cpp)$"),
    re.compile(r"beers/lp_iface/BeersObjectLp\.(h|cpp)$"),
    re.compile(r"beers/lp_iface/BeersHighsConversions\.(h|cpp)$"),
    re.compile(r"beers/lp_iface/AuxiliarySolve\.h$"),
    re.compile(r"beers/lp_iface/LpRequestDump\.cpp$"),
)
BUILTIN_NAME = re.compile(r"\b(Highs|HEkk|HiGHS)\w*")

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
UTIL_SYSTEM = {"sys/resource.h", "unistd.h"}
UTIL_VENDORED = {VENDORED + "/highs/util/HighsInt.h",
                 VENDORED + "/highs/lp_data/HConst.h"}

INCLUDE = re.compile(r'^[ \t]*#[ \t]*include[ \t]*([<"])([^">\n]+)[">]', re.M)


def strip_comments(text):
    """text with comments blanked (string literals and newlines kept)."""
    out = []
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if text.startswith("//", i):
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
    """The directory a repository file belongs to, or None outside the
    rules (a file directly under beers/)."""
    parts = rel.split("/")
    if rel.startswith(VENDORED + "/"):
        return VENDORED
    if parts[0] != "beers" or len(parts) < 3:
        return None
    if parts[1] == "forked" and len(parts) > 3:
        return "beers/forked/" + parts[2]
    return "beers/" + parts[1]


def resolve(files, roots, cur, quote, inc):
    """The repository file an include names, or None for a system header."""
    bases = ([os.path.dirname(cur)] if quote == '"' else []) + roots
    for b in bases:
        p = os.path.normpath(os.path.join(b, inc)).replace(os.sep, "/")
        if p in files:
            return p
    return None


def layer_of():
    return {d: i for i, (_, dirs) in enumerate(LAYERS) for d in dirs}


def check(files, roots):
    """files: {relative path: text} (beers/ and the vendored block).
    Returns a list of error lines."""
    errors = []
    layer = layer_of()
    for src, dsts in sorted(ALLOWED.items()):
        for dst in sorted(dsts):
            if src not in layer or dst not in layer:
                errors.append(f"ALLOWED: {src} -> {dst}: a directory without a layer")
            elif layer[dst] > layer[src]:
                errors.append(f"ALLOWED: {src} -> {dst} leads to a higher layer")
    known = {(a, b) for a, b, _ in KNOWN_BACK_EDGES}
    seen_known = set()
    for rel, text in sorted(files.items()):
        if not rel.startswith("beers/"):
            continue
        src = directory(rel)
        in_lp = src == "beers/lp"
        util_header = src == "beers/util" and not rel.endswith((".c", ".cc", ".cpp", ".cxx"))
        code = strip_comments(text)
        for m in INCLUDE.finditer(code):
            quote, inc = m.group(1), m.group(2).strip()
            ln = code.count("\n", 0, m.start()) + 1
            where = f"{rel}:{ln}: #include {quote}{inc}{'>' if quote == '<' else quote}"
            target = resolve(files, roots, rel, quote, inc)
            if target is None:
                if posix_base(inc) in GENERATED:
                    continue
                if quote == '"' and inc not in STD_HEADERS:
                    errors.append(f"{where}: resolves to no file of the tree")
                elif in_lp and inc not in STD_HEADERS | LP_SYSTEM:
                    errors.append(f"{where}: beers/lp includes a header outside "
                                  "the standard library")
                elif util_header and inc not in STD_HEADERS | UTIL_SYSTEM:
                    errors.append(f"{where}: a beers/util header includes a "
                                  "header outside the standard library")
                continue
            dst = directory(target)
            if (rel, target) in known:
                seen_known.add((rel, target))
                continue
            if in_lp and dst != "beers/lp":
                errors.append(f"{where}: beers/lp includes {target}")
                continue
            if util_header and dst != "beers/util" and target not in UTIL_VENDORED:
                errors.append(f"{where}: a beers/util header includes {target}")
                continue
            if src is None or dst is None or dst == src:
                continue
            if dst not in ALLOWED.get(src, ()):
                errors.append(f"{where}: {src} -> {dst} is not an allowed "
                              f"include edge ({target})")
        if in_lp or (src == "beers/lp_iface"
                     and not any(p.search(rel) for p in NOT_NEUTRAL)):
            for m in BUILTIN_NAME.finditer(text):
                ln = text.count("\n", 0, m.start()) + 1
                errors.append(f"{rel}:{ln}: built-in solver name {m.group(0)} "
                              "in a neutral unit")
    for a, b in sorted(known - seen_known):
        errors.append(f"KNOWN_BACK_EDGES: {a} -> {b} is not in the tree; "
                      "remove it from the list")
    return errors


def posix_base(inc):
    return inc.rsplit("/", 1)[-1]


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
    """Each mutation of the real sources must make the check fail."""
    lp = "beers/lp/Engine.h"
    neutral = "beers/lp_iface/LpRouteTally.h"
    util = "beers/util/log_layout.hpp"
    kernel = "beers/mip/RootPrimal.cpp"
    back = KNOWN_BACK_EDGES[0][0]
    mutations = {
        "beers/lp including a forked header":
            {lp: files[lp] + '\n#include "beers/forked/Highs.h"\n'},
        "beers/lp including a vendored header through an include root":
            {lp: files[lp] + "\n#include <lp_data/HConst.h>\n"},
        "beers/lp including a system header outside the standard library":
            {lp: files[lp] + "\n#include <omp.h>\n"},
        "a built-in name in beers/lp":
            {lp: files[lp] + "\n// HighsInt\n"},
        "a built-in name in a neutral beers/lp_iface unit":
            {neutral: files[neutral] + "\nstruct HEkk;\n"},
        "a built-in name in a new beers/lp_iface unit":
            {"beers/lp_iface/NewUnit.h": "class HighsLp;\n"},
        "a beers/util header including a vendored header beyond the two":
            {util: files[util] + '\n#include "lp_data/HighsLp.h"\n'},
        "the kernel including beers/core":
            {kernel: files[kernel] + '\n#include "beers/core/solver.h"\n'},
        "a known back edge gone from the tree":
            {back: files[back].replace('#include "beers/data/aux_lp.h"', "")},
        "an include that resolves to no file":
            {kernel: files[kernel] + '\n#include "beers/mip/NoSuchHeader.h"\n'},
    }
    ok = True
    for what, change in mutations.items():
        for path, text in change.items():
            if path in files and text == files[path]:
                ok = False
                print(f"self-test: the mutation '{what}' changed nothing")
        mutated = dict(files)
        mutated.update(change)
        if not check(mutated, roots):
            ok = False
            print(f"self-test: the check passed with {what}")
    saved = ALLOWED["beers/mip"]
    ALLOWED["beers/mip"] = saved | {"beers/core"}
    if not check(files, roots):
        ok = False
        print("self-test: the check passed with an allowed edge to a higher layer")
    ALLOWED["beers/mip"] = saved
    commented = dict(files)
    commented[kernel] = files[kernel] + '\n// #include "beers/core/solver.h"\n'
    if check(commented, roots):
        ok = False
        print("self-test: the check failed on a commented-out include")
    print("self-test: " + ("ok (%d mutations fail)" % (len(mutations) + 1)
                           if ok else "FAILED"))
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    files = load(a.root)
    roots = include_roots(a.root) + list(EXTRA_ROOTS)
    ok = self_test(files, roots) if a.self_test else True
    errors = check(files, roots)
    for e in errors:
        print(e)
    print("layer check: " + ("FAILED" if errors else "ok"))
    return 0 if ok and not errors else 1


if __name__ == "__main__":
    sys.exit(main())
