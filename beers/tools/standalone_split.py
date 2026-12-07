#!/usr/bin/env python3
"""Split of the source tree into the vendored HiGHS block and the Beers tree.

The tree holds two kinds of code that used to share upstream's layout:

  third_party/highs/   upstream HiGHS 1.15.1 (tag v1.15.1, 04024d701) in
                       upstream's own layout: files that are verbatim, carry
                       a small recorded patch, or were added by the fork as
                       generic fixes; upstream's unit tests and instances.
  beers/forked/        the upstream files Beers changed so much that Beers
                       owns them; they keep their HiGHS class names.

Everything else Beers owns lives in beers/.  The split is one library: the
two blocks compile into libhighs together with beers/.

Which file goes where is decided by the rules below (FORKED_FILES and the
tables after it), not by hand.  The generated manifest
beers/tools/split-manifest.tsv lists every file of the split with its
source path in upstream's layout, its destination and its class:

  V  verbatim: identical to the file of the same path in v1.15.1
  P  patched: differs from v1.15.1; the patch is recorded
  A  added by the fork, kept in the vendored block (no upstream file)
  F  forked: owned by Beers under beers/forked/
  B  a Beers build file that leaves the upstream layout

Two moves carry the tree from upstream's layout to the split layout:

  vendored   git mv of every V, P and A file to third_party/highs/, a copy
             of upstream's LICENSE.txt beside them;
  forked     git mv of the F files to beers/forked/, of the B files to
             beers/, of the generic cut-safety headers from beers/mip/ into
             the vendored block.

A move rewrites build files (CMake lists, include roots, the CI workflow,
test scripts) and, with --docs, Markdown paths; it never changes a C or C++
source, apart from the include lines of the files that move between
beers/mip/ and the vendored block (INCLUDE_EDITS).

Commands
  manifest [--check]        write the manifest (needs the v1.15.1 tag)
  records  [--check]        write third_party/highs/VENDORED.md and one
                            patch per P file under third_party/highs/patches/
  move --step S [--docs] [--check]
                            carry out move S (vendored or forked); with
                            --docs only the Markdown path rewrite
  check [--upstream DIR]    what the tests and CI run: the manifest covers the
                            tree, each move is complete or absent, the
                            vendored block includes no beers/ header outside
                            INCLUDE_ALLOWLIST, and every recorded patch turns
                            the v1.15.1 file into the vendored file

The v1.15.1 files come from --upstream DIR (an unpacked HiGHS 1.15.1 tree,
such as the one the pristine LP reference build fetches) or from the git tag.
--check prints what would change and exits 1 without writing anything.  All
commands are idempotent.  Python 3.8 or newer, no third-party modules.
"""

import argparse
import difflib
import hashlib
import os
import posixpath
import re
import shutil
import subprocess
import sys

BASE_TAG = "v1.15.1"
BASE_COMMIT = "04024d701f79feb8e2f18bc3df0dffc04ef05088"
PORT_TAG = "v1.16.0"

VENDOR = "third_party/highs"
FORKED = "beers/forked"
SELF = "beers/tools/standalone_split.py"
MANIFEST = "beers/tools/split-manifest.tsv"
VENDORED_MD = VENDOR + "/VENDORED.md"
PATCH_DIR = VENDOR + "/patches"

STEPS = ("vendored", "forked")

# Directories of upstream's layout whose files form the split.
UPSTREAM_DIRS = ("highs/", "check/", "extern/", "examples/")

# Upstream files at the top level: source path -> path inside the vendored
# block.  README_HiGHS.md is upstream's README.md.
TOP_FILES = {
    "AUTHORS": "AUTHORS",
    "README_HiGHS.md": "README.md",
    "THIRD_PARTY_NOTICES.md": "THIRD_PARTY_NOTICES.md",
    "Version.txt": "Version.txt",
}
# Path in v1.15.1 when it differs from the source path.
UPSTREAM_NAME = {"README_HiGHS.md": "README.md"}

# Copied, not moved: the licence stays at the top level as well.
COPIES = {"LICENSE.txt": VENDOR + "/LICENSE.txt"}

# Upstream files Beers owns.  They move to beers/forked/ with the path below
# highs/ kept, so every include of them resolves unchanged.
FORKED_FILES = (
    "highs/Highs.h",
    "highs/lp_data/Highs.cpp",
    "highs/lp_data/HighsInterface.cpp",
    "highs/lp_data/HighsLp.h",
    "highs/lp_data/HighsOptions.cpp",
    "highs/lp_data/HighsOptions.h",
    "highs/mip/HighsDebugSol.cpp",
    "highs/mip/HighsDebugSol.h",
    "highs/mip/HighsDomain.cpp",
    "highs/mip/HighsDomain.h",
    "highs/mip/HighsLpRelaxation.cpp",
    "highs/mip/HighsLpRelaxation.h",
    "highs/mip/HighsMipSolver.cpp",
    "highs/mip/HighsMipSolver.h",
    "highs/mip/HighsMipSolverData.cpp",
    "highs/mip/HighsMipSolverData.h",
    "highs/mip/HighsMipWorker.cpp",
    "highs/mip/HighsMipWorker.h",
    "highs/mip/HighsNodeQueue.cpp",
    "highs/mip/HighsNodeQueue.h",
    "highs/mip/HighsSearch.cpp",
    "highs/mip/HighsSearch.h",
    "highs/mip/HighsSeparation.cpp",
    "highs/mip/HighsSeparation.h",
    "highs/presolve/HPresolve.cpp",
    "highs/presolve/HPresolve.h",
    "highs/presolve/HighsPostsolveStack.cpp",
    "highs/presolve/HighsPostsolveStack.h",
    # The simplex interface of the solver object and its built-in adapter.
    "highs/lp_data/BeersSimplexSolver.cpp",
    "highs/lp_data/BeersSimplexSolver.h",
    "highs/lp_data/HighsSimplex.cpp",
    "highs/lp_data/HighsSimplex.h",
)

# Beers build files that leave upstream's layout with the forked move.
BUILD_FILES = {
    "highs/CMakeLists.txt": "beers/CMakeLists.txt",
    "app/CMakeLists.txt": "beers/app/CMakeLists.txt",
}

# Generic cut-safety fixes that include only HiGHS headers: they join the
# vendored block with the forked move.
INTO_VENDOR = {
    "beers/mip/HighsCutSafety.cpp": VENDOR + "/highs/mip/HighsCutSafety.cpp",
    "beers/mip/HighsCutSafety.h": VENDOR + "/highs/mip/HighsCutSafety.h",
    "beers/mip/HighsCutSense.h": VENDOR + "/highs/mip/HighsCutSense.h",
}
# The include lines that follow them (the only source edits of a move).
INCLUDE_EDITS = {
    "forked": [
        ('#include "beers/mip/HighsCutSafety.h"',
         '#include "mip/HighsCutSafety.h"'),
        ('#include "beers/mip/HighsCutSense.h"',
         '#include "mip/HighsCutSense.h"'),
    ],
}

# Direct beers/ includes a vendored file may have: (source path, header,
# the move after which the line is gone).  None = no end yet.
INCLUDE_ALLOWLIST = (
    # The switch that runs the upstream suite against the Beers LP engine.
    ("check/TestMain.cpp", "beers/core/feature_controls.h", None),
    # A Beers test case inside an upstream test file.
    ("check/TestPresolveRules.cpp", "beers/lp_iface/LpSolverTypes.h", None),
    # The cut-safety headers, until they join the vendored block.
    ("highs/mip/HighsCutGeneration.cpp", "beers/mip/HighsCutSafety.h",
     "forked"),
    ("highs/mip/HighsCutPool.h", "beers/mip/HighsCutSense.h", "forked"),
)

# Build edits a move needs beyond the path rewrite: (path after the move,
# old text, new text, number of occurrences).
BUILD_EDITS = {
    "vendored": [
        ("CMakeLists.txt", "set_version(VERSION ${CMAKE_CURRENT_SOURCE_DIR})",
         "set_version(VERSION ${CMAKE_CURRENT_SOURCE_DIR}/" + VENDOR + ")", 1),
        ("CMakeLists.txt", "add_subdirectory(check)",
         "add_subdirectory(" + VENDOR + "/check check)", 2),
        ("CMakeLists.txt", "add_subdirectory(examples)",
         "add_subdirectory(" + VENDOR + "/examples examples)", 1),
        ("CMakeLists.txt",
         "      README.md\n      " + VENDOR + "/README.md\n",
         "      README.md\n", 1),
        ("CMakeLists.txt",
         "      DESTINATION ${CMAKE_INSTALL_DOCDIR})\nendif()\n",
         "      DESTINATION ${CMAKE_INSTALL_DOCDIR})\n"
         "  install(FILES " + VENDOR + "/README.md\n"
         "      DESTINATION ${CMAKE_INSTALL_DOCDIR} RENAME README_HiGHS.md)\n"
         "endif()\n", 1),
        ("highs/CMakeLists.txt",
         '      string(REPLACE ../' + VENDOR + '/extern/ "" dir ${dir})\n',
         '      string(REGEX REPLACE "^\\\\.\\\\./(' + VENDOR + '/highs|'
         + VENDOR + '/extern|' + FORKED + ')(/|$)" "" dir ${dir})\n', 2),
        (VENDOR + "/check/CMakeLists.txt",
         "configure_file(${PROJECT_SOURCE_DIR}/" + VENDOR
         + "/check/HCheckConfig.h.in ${HIGHS_BINARY_DIR}/HCheckConfig.h)",
         "beers_configure_check_config()", 2),
        (VENDOR + "/check/CMakeLists.txt",
         "include(CTest)\n",
         "include(CTest)\n"
         "\n"
         "# HIGHS_DIR in HCheckConfig.h is the root of the vendored HiGHS tree,\n"
         "# where the upstream tests find check/instances.  HCheckConfig.h.in\n"
         "# spells it @CMAKE_SOURCE_DIR@, so the variable is set for this call.\n"
         "function(beers_configure_check_config)\n"
         "  set(CMAKE_SOURCE_DIR \"${PROJECT_SOURCE_DIR}/" + VENDOR + "\")\n"
         "  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/HCheckConfig.h.in\n"
         "    ${HIGHS_BINARY_DIR}/HCheckConfig.h)\n"
         "endfunction()\n", 1),
        ("cmake/cpp-highs.cmake",
         "  $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}>\n",
         "  $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}>\n"
         "  # lp_data, mip and presolve are split between the vendored block and\n"
         "  # the forked files, whose headers include each other by bare name.\n"
         + "".join("  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/%s/%s>\n" % (top, d)
                   for top in (VENDOR + "/highs", "highs")
                   for d in ("lp_data", "mip", "presolve")), 1),
        (VENDOR + "/check/CMakeLists.txt",
         "  add_executable(unit_tests ${TEST_SOURCES})\n",
         "  add_executable(unit_tests ${TEST_SOURCES})\n"
         "  # The Beers cases include upstream test helpers as check/<file>.\n"
         "  target_include_directories(unit_tests PRIVATE\n"
         "    ${PROJECT_SOURCE_DIR}/" + VENDOR + ")\n", 1),
        ("beers/check/check_simplex_access.py",
         'DIRS = ("highs", "beers", "app", "check", "examples", "extern")',
         'DIRS = ("highs", "beers", "app", "' + VENDOR + '")', 1),
    ],
    "forked": [
        ("cmake/cpp-highs.cmake", "add_subdirectory(highs)",
         "add_subdirectory(beers highs)", 1),
        ("CMakeLists.txt", "add_subdirectory(highs)",
         "add_subdirectory(beers highs)", 1),
        ("CMakeLists.txt", "add_subdirectory(app)",
         "add_subdirectory(beers/app app)", 2),
        ("beers/check/check_simplex_access.py",
         'DIRS = ("highs", "beers", "app", "' + VENDOR + '")',
         'DIRS = ("beers", "' + VENDOR + '")', 1),
    ],
}

# Text edits of the --docs pass beyond the path rewrite: (path, old text,
# new text, number of occurrences).
DOC_EDITS = {
    "vendored": [
        ("README.md",
         "Every file the fork adds is under `beers/`, apart from the "
         "repository's meta files and one\n"
         "test fixture, `" + VENDOR + "/check/instances/"
         "general20-20-20-20-20-2.kkt.mps`, next to the upstream test\n"
         "that reads it. The other files under `highs/`, `app/`, `" + VENDOR
         + "/check/` and `cmake/` are HiGHS's own;\n"
         "about eighty of them carry the fork's patches, because "
         "complementarity has to be understood\n"
         "by the MIP layer itself ([`UPSTREAM_DIFF.md`](UPSTREAM_DIFF.md)).\n",
         "Every file the fork adds is under `beers/`, apart from the "
         "repository's meta files, one test\n"
         "fixture, `" + VENDOR + "/check/instances/"
         "general20-20-20-20-20-2.kkt.mps`, next to the\n"
         "upstream test that reads it, and the generic fixes listed in\n"
         "[`" + VENDORED_MD + "`](" + VENDORED_MD + "). Upstream HiGHS "
         "lives in\n"
         "`" + VENDOR + "/`, in upstream's own layout: verbatim files, files "
         "with a recorded patch, and\n"
         "upstream's tests and instances. The upstream files the fork "
         "changed most are under `highs/`,\n"
         "because complementarity has to be understood by the MIP layer "
         "itself\n"
         "([`UPSTREAM_DIFF.md`](UPSTREAM_DIFF.md)); `app/` and `cmake/` hold "
         "the build.\n", 1),
        ("README.md", "| everything else | Upstream HiGHS |",
         "| `" + VENDOR + "/` | Upstream HiGHS 1.15.1, verbatim or with the "
         "patches recorded in `VENDORED.md` |", 1),
    ],
    "forked": [
        ("README.md",
         "upstream's tests and instances. The upstream files the fork "
         "changed most are under `" + FORKED + "/`,\n"
         "because complementarity has to be understood by the MIP layer "
         "itself\n"
         "([`UPSTREAM_DIFF.md`](UPSTREAM_DIFF.md)); `app/` and `cmake/` hold "
         "the build.\n",
         "upstream's tests and instances. The upstream files the fork "
         "changed most are Beers code under\n"
         "`" + FORKED + "/`, with their HiGHS names, because complementarity "
         "has to be understood by the MIP\n"
         "layer itself ([`UPSTREAM_DIFF.md`](UPSTREAM_DIFF.md)). The build "
         "is the top-level `CMakeLists.txt`\n"
         "with `cmake/`, `beers/CMakeLists.txt` (the library) and "
         "`beers/app/CMakeLists.txt`.\n", 1),
        ("README.md", "| `" + FORKED + "/mip/` | Patched HiGHS MIP files:",
         "| `" + FORKED + "/mip/` | HiGHS MIP files Beers owns:", 1),
    ],
}

# Files the path rewrite of a move reads.  Markdown only with --docs.
BUILD_NAMES = {"CMakeLists.txt"}
BUILD_SUFFIXES = (".cmake", ".yml", ".yaml", ".py", ".sh")
REWRITE_SKIP = {
    SELF, MANIFEST, "beers/tools/rename-to-beers.py",
    # Records of past changes and of upstream's own paths.
    "CHANGELOG.md", "UPSTREAM_DIFF.md", "UPSTREAM_PORTS.md", VENDORED_MD,
}
CXX_SUFFIXES = (".h", ".hh", ".hpp", ".c", ".cc", ".cpp")

# The library's CMake file: paths in it and in cmake/sources.cmake are
# relative to its directory.
LIB_CMAKE = "highs/CMakeLists.txt"
SOURCES_CMAKE = "cmake/sources.cmake"


class SplitError(Exception):
    pass


def run_git(root, *args, check=True, binary=False):
    p = subprocess.run(["git", "-C", root] + list(args), stdout=subprocess.PIPE,
                       stderr=subprocess.PIPE)
    if check and p.returncode != 0:
        raise SplitError("git %s: %s" % (" ".join(args),
                                         p.stderr.decode(errors="replace").strip()))
    return p.stdout if binary else p.stdout.decode()


def blob_id(data):
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


def read_bytes(root, path):
    with open(os.path.join(root, path), "rb") as f:
        return f.read()


def write_bytes(root, path, data):
    full = os.path.join(root, path)
    os.makedirs(os.path.dirname(full), exist_ok=True)
    with open(full, "wb") as f:
        f.write(data)


# ---------------------------------------------------------------- rules

def rule(src):
    """(destination, move, class without content) of a source path, or None."""
    if src in FORKED_FILES:
        return FORKED + src[len("highs"):], "forked", "F"
    if src in BUILD_FILES:
        return BUILD_FILES[src], "forked", "B"
    if src in INTO_VENDOR:
        return INTO_VENDOR[src], "forked", None
    if src in TOP_FILES:
        return VENDOR + "/" + TOP_FILES[src], "vendored", None
    if src in COPIES:
        return COPIES[src], "vendored", None
    if src.startswith(UPSTREAM_DIRS):
        return VENDOR + "/" + src, "vendored", None
    return None


def explicit_sources():
    out = {}
    for src in list(FORKED_FILES) + list(BUILD_FILES) + list(INTO_VENDOR) \
            + list(TOP_FILES):
        out[rule(src)[0]] = src
    return out


def source_of(path):
    """Source path of a file in either layout, or None outside the split."""
    if rule(path) is not None:
        return path
    exp = explicit_sources()
    if path in exp:
        return exp[path]
    if path in COPIES.values() or path == VENDORED_MD \
            or path.startswith(PATCH_DIR + "/"):
        return None
    if path.startswith(VENDOR + "/"):
        rest = path[len(VENDOR) + 1:]
        if rest.startswith(UPSTREAM_DIRS):
            return rest
        raise SplitError("%s: no rule maps it into the vendored block" % path)
    if path.startswith(FORKED + "/"):
        return "highs" + path[len(FORKED):]
    return None


class Row:
    __slots__ = ("source", "destination", "move", "klass", "upstream", "op")

    def __init__(self, source, destination, move, klass, upstream, op):
        self.source, self.destination, self.move = source, destination, move
        self.klass, self.upstream, self.op = klass, upstream, op

    def line(self):
        return "\t".join((self.source, self.destination, self.move,
                          self.klass, self.upstream, self.op))


MANIFEST_HEADER = ("# Generated by beers/tools/standalone_split.py manifest; "
                   "do not edit.\n"
                   "# source\tdestination\tmove\tclass\tupstream\top\n")


def read_manifest(root):
    rows = []
    path = os.path.join(root, MANIFEST)
    if not os.path.exists(path):
        raise SplitError("%s is missing; run the manifest command" % MANIFEST)
    with open(path) as f:
        for ln in f:
            if ln.startswith("#") or not ln.strip():
                continue
            rows.append(Row(*ln.rstrip("\n").split("\t")))
    return rows


def tracked(root):
    return run_git(root, "ls-files", "-z").split("\0")[:-1]


def sources_in_tree(root):
    srcs = set()
    for p in tracked(root):
        s = source_of(p)
        if s is not None:
            srcs.add(s)
    for s in COPIES:
        srcs.add(s)
    return srcs


def current_path(root, row):
    """Where the row's file is now; raises when it is in both or neither."""
    at_src = os.path.isfile(os.path.join(root, row.source))
    at_dst = os.path.isfile(os.path.join(root, row.destination))
    if row.op == "cp":
        return row.destination if at_dst else row.source
    if at_src and at_dst:
        raise SplitError("%s exists at both %s and %s" %
                         (row.source, row.source, row.destination))
    if not at_src and not at_dst:
        raise SplitError("%s is at neither %s nor %s" %
                         (row.source, row.source, row.destination))
    return row.destination if at_dst else row.source


def applied_steps(root, rows):
    """The moves the tree has had; raises on a half-done move."""
    done = []
    for step in STEPS:
        state = set()
        for r in rows:
            if r.move == step:
                state.add(current_path(root, r) == r.destination)
        if len(state) > 1:
            bad = [r.source for r in rows if r.move == step
                   and current_path(root, r) == r.source][:5]
            raise SplitError("move %s is half done (still at the source: %s)"
                             % (step, ", ".join(bad)))
        if state == {True}:
            done.append(step)
    if done and done != list(STEPS[:len(done)]):
        raise SplitError("moves applied out of order: %s" % done)
    return done


# ---------------------------------------------------------------- base

class Base:
    """The v1.15.1 files, from an unpacked tree or from the git tag."""

    def __init__(self, root, upstream=None):
        self.root, self.upstream = root, upstream
        self.ids = None
        if upstream is None:
            out = run_git(root, "ls-tree", "-r", BASE_TAG, check=False)
            if not out:
                raise SplitError("no v1.15.1 files: the tag %s is missing and "
                                 "no --upstream tree was given" % BASE_TAG)
            self.ids = {}
            for ln in out.splitlines():
                meta, path = ln.split("\t", 1)
                self.ids[path] = meta.split()[2]

    def has(self, path):
        if self.upstream is not None:
            return os.path.isfile(os.path.join(self.upstream, path))
        return path in self.ids

    def read(self, path):
        if self.upstream is not None:
            return read_bytes(self.upstream, path)
        return run_git(self.root, "cat-file", "blob", self.ids[path],
                       binary=True)

    def same(self, path, data):
        if self.upstream is not None:
            return self.read(path) == data
        return self.ids[path] == blob_id(data)


def tag_blob(root, tag, path):
    out = run_git(root, "ls-tree", tag, "--", path, check=False)
    if not out:
        return None
    return out.split()[2]


# ---------------------------------------------------------------- manifest

def build_manifest(root):
    base = Base(root)
    rows = []
    for src in sorted(sources_in_tree(root)):
        dst, move, klass = rule(src)
        cur = dst if os.path.isfile(os.path.join(root, dst)) else src
        if not os.path.isfile(os.path.join(root, cur)):
            raise SplitError("%s: file not found" % src)
        upstream = UPSTREAM_NAME.get(src, src)
        if not base.has(upstream):
            upstream = "-"
        if klass is None:
            if upstream == "-":
                klass = "A"
            elif base.same(upstream, read_bytes(root, cur)):
                klass = "V"
            else:
                klass = "P"
        op = "cp" if src in COPIES else "mv"
        rows.append(Row(src, dst, move, klass, upstream, op))
    return rows


def cmd_manifest(root, args):
    rows = build_manifest(root)
    text = MANIFEST_HEADER + "".join(r.line() + "\n" for r in rows)
    path = os.path.join(root, MANIFEST)
    old = open(path).read() if os.path.exists(path) else None
    counts = {}
    for r in rows:
        counts[r.klass] = counts.get(r.klass, 0) + 1
    print("manifest: %d files (%s)" % (len(rows), ", ".join(
        "%s %d" % kv for kv in sorted(counts.items()))))
    if old == text:
        print("manifest: up to date")
        return 0
    if args.check:
        print("manifest: %s would change" % MANIFEST)
        show_diff(old or "", text, MANIFEST)
        return 1
    write_bytes(root, MANIFEST, text.encode())
    print("manifest: wrote %s" % MANIFEST)
    return 0


def show_diff(old, new, name, limit=40):
    lines = list(difflib.unified_diff(old.splitlines(), new.splitlines(),
                                      name, name, lineterm=""))
    for ln in lines[:limit]:
        print("  " + ln)
    if len(lines) > limit:
        print("  ... %d more lines" % (len(lines) - limit))


# ---------------------------------------------------------------- patches

def make_patch(upstream, old, new):
    """Unified diff of two byte strings, text kept byte for byte (latin-1)."""
    a = old.decode("latin-1").splitlines(True)
    b = new.decode("latin-1").splitlines(True)
    out = []
    for ln in difflib.unified_diff(a, b, "a/" + upstream, "b/" + upstream, n=3):
        if ln.startswith(("---", "+++")):
            ln = ln.rstrip("\n") + "\n"
        if not ln.endswith("\n"):
            ln += "\n\\ No newline at end of file\n"
        out.append(ln)
    return "".join(out).encode("latin-1")


HUNK = re.compile(r"^@@ -(\d+)(?:,(\d+))? \+(\d+)(?:,(\d+))? @@")


def apply_patch(old, patch):
    """Apply a unified diff made by make_patch; None when it does not fit."""
    a = old.decode("latin-1").splitlines(True)
    lines = patch.decode("latin-1").splitlines(True)
    out, pos, i = [], 0, 0
    while i < len(lines) and not lines[i].startswith("@@"):
        i += 1
    while i < len(lines):
        m = HUNK.match(lines[i])
        if not m:
            return None
        start = int(m.group(1)) - (0 if m.group(2) == "0" else 1)
        if start < pos:
            return None
        out.extend(a[pos:start])
        pos = start
        i += 1
        while i < len(lines) and not lines[i].startswith("@@"):
            ln = lines[i]
            tag, body = ln[:1], ln[1:]
            noeol = i + 1 < len(lines) and \
                lines[i + 1].startswith("\\ No newline")
            if noeol:
                body = body.rstrip("\n")
            if tag in (" ", "-"):
                if pos >= len(a) or a[pos] != body:
                    return None
                pos += 1
                if tag == " ":
                    out.append(body)
            elif tag == "+":
                out.append(body)
            else:
                return None
            i += 2 if noeol else 1
    out.extend(a[pos:])
    return "".join(out).encode("latin-1")


def patch_counts(patch):
    add = rem = 0
    for ln in patch.decode("latin-1").splitlines():
        if ln.startswith("+") and not ln.startswith("+++"):
            add += 1
        elif ln.startswith("-") and not ln.startswith("---"):
            rem += 1
    return add, rem


# ---------------------------------------------------------------- records

VENDORED_HEAD = """# Vendored HiGHS

This directory holds upstream [HiGHS](https://github.com/ERGO-Code/HiGHS) in
upstream's own layout: `highs/` (the solver sources), `check/` (upstream's unit
tests and test instances), `extern/` (pdqsort, zstr, Catch), `examples/`, and
upstream's `README.md`, `AUTHORS`, `LICENSE.txt`, `THIRD_PARTY_NOTICES.md` and
`Version.txt`.  It compiles into the one library together with `beers/`.

| | |
|---|---|
| **Base** | HiGHS v1.15.1, `04024d701` (ERGO-Code/HiGHS, merge of PR #3127) |
| **Ports** | single fixes ported from later releases, recorded in [`UPSTREAM_PORTS.md`](../../UPSTREAM_PORTS.md) |
| **Forked files** | the upstream files Beers changed most live in [`beers/forked/`](../../beers/forked) and are Beers code, not patches |

Every file here is verbatim v1.15.1, carries a patch recorded below, or was
added by the fork.  [`patches/`](patches) holds one unified diff per patched
file, against the v1.15.1 file of the same upstream path.  The manifest
[`beers/tools/split-manifest.tsv`](../../beers/tools/split-manifest.tsv) lists
every file with its class.

Regenerate this file and the patches after changing a vendored file:

```bash
python3 beers/tools/standalone_split.py records          # needs the v1.15.1 tag
python3 beers/tools/standalone_split.py check            # what ctest and CI run
```

The check fails when a vendored file no longer matches its recorded patch.
`records` keeps the "why" column; a new row starts with the kind of change it
can tell from the tags and should be given its reason by hand.

A vendored file includes vendored headers and the forked headers of
`beers/forked/`, never another `beers/` header.  The exceptions, kept by the
check:

"""

VENDORED_TABLE_HEAD = """
## Patched files

| file | + | - | why |
|---|---:|---:|---|
"""


def vendored_rows(rows):
    return [r for r in rows if r.destination.startswith(VENDOR + "/")]


def allowlist_lines(done):
    out = []
    for src, header, until in INCLUDE_ALLOWLIST:
        if until is not None and until in done:
            continue
        out.append("- `%s` includes `%s`" % (src, header))
    return out


def parse_whys(text):
    whys = {}
    for ln in text.splitlines():
        m = re.match(r"^\| `([^`]+)` \| \d+ \| \d+ \| (.*) \|$", ln)
        if m:
            whys[m.group(1)] = m.group(2)
    return whys


def default_why(root, row, data, add):
    if os.path.basename(row.upstream) == "CMakeLists.txt":
        return "Beers build of the vendored tests"
    blob = tag_blob(root, PORT_TAG, row.upstream)
    if blob is not None and blob == blob_id(data):
        return "equal to v1.16.0 (port)"
    if add == 0:
        return "deletions only"
    return ""


def render_records(root, rows, base, old_md):
    done = applied_steps(root, rows)
    whys = parse_whys(old_md)
    patches = {}
    table = []
    added = []
    for r in vendored_rows(rows):
        cur = current_path(root, r)
        data = read_bytes(root, cur)
        if r.klass == "A":
            added.append(r)
            continue
        if r.klass == "V":
            if not base.same(r.upstream, data):
                raise SplitError("%s is class V but differs from v1.15.1; "
                                 "run the manifest command" % cur)
            continue
        if r.klass != "P":
            raise SplitError("%s: class %s in the vendored block" %
                             (r.source, r.klass))
        old = base.read(r.upstream)
        ppath = PATCH_DIR + "/" + r.upstream + ".diff"
        full = os.path.join(root, ppath)
        patch = None
        if os.path.exists(full):
            stored = read_bytes(root, ppath)
            if apply_patch(old, stored) == data:
                patch = stored
        if patch is None:
            patch = make_patch(r.upstream, old, data)
            if apply_patch(old, patch) != data:
                raise SplitError("%s: the generated patch does not apply"
                                 % r.upstream)
        patches[ppath] = patch
        add, rem = patch_counts(patch)
        why = whys.get(r.upstream)
        if why is None:
            why = default_why(root, r, data, add) if base.upstream is None \
                else ""
        table.append("| `%s` | %d | %d | %s |" % (r.upstream, add, rem, why))
    md = VENDORED_HEAD
    md += "\n".join(allowlist_lines(done)) + "\n"
    md += VENDORED_TABLE_HEAD + "\n".join(table) + "\n"
    md += ("\n## Files added by the fork\n\n"
           "Generic fixes and fixtures that have no upstream file.\n\n")
    lines = []
    for r in added:
        rel = r.destination[len(VENDOR) + 1:]
        note = ""
        if base.upstream is None:
            blob = tag_blob(root, PORT_TAG, rel)
            if blob is not None and blob == blob_id(
                    read_bytes(root, current_path(root, r))):
                note = " (equal to v1.16.0)"
            elif rel != r.source:
                note = ""
        else:
            m = re.search(r"^- `%s`(.*)$" % re.escape(rel), old_md, re.M)
            note = m.group(1) if m else ""
        lines.append("- `%s`%s" % (rel, note))
    md += "\n".join(sorted(lines)) + "\n"
    removed = removed_upstream(base, rows) if base.upstream is None else None
    if removed is None:
        m = re.search(r"\n## Upstream files not in the tree\n.*", old_md,
                      re.S)
        md += m.group(0) if m else ""
    else:
        md += ("\n## Upstream files not in the tree\n\n"
               "Files of v1.15.1 under `highs/`, `check/`, `extern/` and "
               "`examples/` that the fork removed, per directory.\n\n"
               "| directory | files |\n|---|---:|\n")
        md += "".join("| `%s` | %d |\n" % kv for kv in removed)
    return md.encode(), patches


def removed_upstream(base, rows):
    have = {r.upstream for r in rows}
    counts = {}
    for path in base.ids:
        if not path.startswith(UPSTREAM_DIRS) or path in have:
            continue
        parts = path.split("/")
        d = "/".join(parts[:2]) if len(parts) > 2 else parts[0]
        if parts[0] in ("highs", "check") and len(parts) > 3:
            d = "/".join(parts[:3]) if parts[1] in ("ipm", "io", "pdlp",
                                                   "interfaces") else d
        counts[d + "/"] = counts.get(d + "/", 0) + 1
    return sorted(counts.items())


def cmd_records(root, args, written=None):
    rows = read_manifest(root)
    base = Base(root, args.upstream)
    md_path = os.path.join(root, VENDORED_MD)
    old_md = open(md_path).read() if os.path.exists(md_path) else ""
    md, patches = render_records(root, rows, base, old_md)
    changes = []
    if old_md.encode() != md:
        changes.append(VENDORED_MD)
    existing = set()
    pdir = os.path.join(root, PATCH_DIR)
    if os.path.isdir(pdir):
        for d, _, files in os.walk(pdir):
            for f in files:
                existing.add(posixpath.relpath(
                    posixpath.join(d.replace(os.sep, "/"), f),
                    root.replace(os.sep, "/")))
    stale = sorted(existing - set(patches))
    for p, data in sorted(patches.items()):
        full = os.path.join(root, p)
        if not os.path.exists(full) or read_bytes(root, p) != data:
            changes.append(p)
    changes += ["%s (stale)" % p for p in stale]
    print("records: %d patched files" % len(patches))
    if not changes:
        print("records: up to date")
        return 0
    for c in changes[:30]:
        print("  would write " + c if args.check else "  writing " + c)
    if args.check:
        return 1
    write_bytes(root, VENDORED_MD, md)
    for p, data in patches.items():
        write_bytes(root, p, data)
    for p in stale:
        os.remove(os.path.join(root, p))
    if written is not None:
        written += [VENDORED_MD] + sorted(patches) + stale
    return 0


# ---------------------------------------------------------------- check

INCLUDE_RE = re.compile(r'^\s*#\s*include\s*[<"](beers/[^">]+)[">]', re.M)


def include_findings(root, rows, done):
    allowed = {(s, h) for s, h, until in INCLUDE_ALLOWLIST
               if until is None or until not in done}
    seen, bad = set(), []
    for r in vendored_rows(rows):
        cur = current_path(root, r)
        # Files that join the vendored block with a later move are Beers
        # files until then.
        if not cur.endswith(CXX_SUFFIXES) or cur.startswith("beers/"):
            continue
        text = read_bytes(root, cur).decode("latin-1")
        for m in INCLUDE_RE.finditer(text):
            if (r.source, m.group(1)) in allowed:
                seen.add((r.source, m.group(1)))
            else:
                bad.append("%s includes %s" % (cur, m.group(1)))
    unused = ["%s -> %s" % x for x in sorted(allowed - seen)]
    return bad, unused


def cmd_check(root, args):
    failures = []
    rows = read_manifest(root)
    srcs = sources_in_tree(root)
    listed = {r.source for r in rows}
    for s in sorted(srcs - listed):
        failures.append("not in the manifest: %s" % s)
    for s in sorted(listed - srcs):
        failures.append("in the manifest but not in the tree: %s" % s)
    for r in rows:
        want = rule(r.source)
        if want is None or want[0] != r.destination or want[1] != r.move:
            failures.append("manifest row disagrees with the rules: %s"
                            % r.source)
    done = []
    try:
        done = applied_steps(root, [r for r in rows if r.source in srcs])
    except SplitError as e:
        failures.append(str(e))
    print("check: %d files in the manifest; moves applied: %s"
          % (len(rows), ", ".join(done) or "none"))
    bad, unused = include_findings(root, [r for r in rows if r.source in srcs],
                                   done)
    failures += ["vendored file with a beers/ include: " + b for b in bad]
    failures += ["include allowlist entry not used: " + u for u in unused]
    base = None
    try:
        base = Base(root, args.upstream)
    except SplitError as e:
        print("check: patch records not checked (%s)" % e)
    if base is not None:
        n = 0
        for r in vendored_rows(rows):
            if r.source not in srcs:
                continue
            data = read_bytes(root, current_path(root, r))
            if r.klass == "V":
                if not base.same(r.upstream, data):
                    failures.append("%s differs from v1.15.1 but is listed "
                                    "as verbatim" % r.source)
            elif r.klass == "P":
                ppath = PATCH_DIR + "/" + r.upstream + ".diff"
                if not os.path.exists(os.path.join(root, ppath)):
                    failures.append("no patch record %s" % ppath)
                    continue
                patch = read_bytes(root, ppath)
                if apply_patch(base.read(r.upstream), patch) != data:
                    failures.append("%s does not match its patch record %s"
                                    % (r.source, ppath))
                n += 1
            elif r.klass == "A" and base.has(r.source):
                failures.append("%s is listed as added by the fork but "
                                "exists in v1.15.1" % r.source)
        md = os.path.join(root, VENDORED_MD)
        rec = parse_whys(open(md).read()) if os.path.exists(md) else {}
        want = {r.upstream for r in vendored_rows(rows)
                if r.klass == "P" and r.source in srcs}
        if set(rec) != want:
            failures.append("%s does not list exactly the patched files "
                            "(missing %s; extra %s)" % (
                                VENDORED_MD, sorted(want - set(rec))[:5],
                                sorted(set(rec) - want)[:5]))
        print("check: %d patch records verified" % n)
    for f in failures:
        print("FAIL: " + f)
    if failures:
        print("check: %d failures; see %s for how to regenerate the records"
              % (len(failures), VENDORED_MD))
        return 1
    print("check: ok")
    return 0


# ---------------------------------------------------------------- move

class Layout:
    """The file sets before and after one move."""

    def __init__(self, root, rows, step):
        self.step = step
        idx = STEPS.index(step)
        self.map = {}
        pre = set()
        dests = {}
        for r in rows:
            if r.op == "mv":
                dests[r.destination] = r
        for p in tracked(root):
            r = dests.get(p)
            if r is not None and r.move == step:
                pre.add(r.source)
            else:
                pre.add(p)
        for r in rows:
            if r.op != "mv":
                continue
            if r.move == step:
                self.map[r.source] = r.destination
            elif STEPS.index(r.move) > idx:
                pass
        self.pre = pre
        self.post = {self.map.get(p, p) for p in pre}
        self.pre_dirs = set()
        for p in pre:
            d = posixpath.dirname(p)
            while d:
                self.pre_dirs.add(d)
                d = posixpath.dirname(d)

    def file(self, p):
        return self.map.get(p, p)

    def roots(self, d):
        """Directories that take the place of d (paths below d kept)."""
        out = set()
        prefix = d + "/"
        for p in self.pre:
            # A build file is no reason to keep a directory as a root.
            if not p.startswith(prefix) or p in BUILD_FILES:
                continue
            rel = p[len(prefix):]
            new = self.file(p)
            if new.endswith("/" + rel):
                out.add(new[:-len(rel) - 1])
            else:
                out.add(None)
        return out


_TOP = r"(?:AUTHORS|Version\.txt|README_HiGHS\.md|THIRD_PARTY_NOTICES\.md)(?![\w-]|\.\w)"
_DIRS = r"(?:highs|check|extern|examples|app|beers/mip)"
_REST = r"(?:/[\w.+-]+)*/?(?:\{[\w.,+-]+\})?"
# A path from the top of the tree: after ${PROJECT_SOURCE_DIR}/ a bare
# directory name counts, elsewhere the name needs a slash after it.
ROOT_TOKEN = re.compile(
    r"(?:(?<=\$\{PROJECT_SOURCE_DIR\}/)|(?<=\$\{CMAKE_SOURCE_DIR\}/))"
    r"(?P<path>" + _DIRS + _REST + r"(?![\w+-]|\.\w)|" + _TOP + ")"
    r"|(?<![\w./${}@-])(?P<path2>" + _DIRS
    + r"/(?:[\w.+-]+(?:/[\w.+-]+)*/?)?(?:\{[\w.,+-]+\})?(?![\w+-]|\.\w)|"
    + _TOP + ")")
REL_TOKEN = re.compile(r"(?<![\w./${}@\\-])(?P<path>(?:\.\./)+[\w.+/-]*)")
SOURCE_ENTRY = re.compile(r"^(?P<ind>\s+)(?P<path>[\w.+-]+(?:/[\w.+-]+)*"
                          r"\.(?:cpp|cc|c|h|hh|hpp))(?P<tail>\)?)\s*$")
BRACE = re.compile(r"^(?P<pre>.*)\{(?P<alts>[\w.,+-]+)\}$")


def map_root_token(lay, tok):
    """New text for a root-relative path token; None = leave; [] = ambiguous."""
    trail = ""
    while tok and tok[-1] in ".":
        trail = tok[-1] + trail
        tok = tok[:-1]
    m = BRACE.match(tok)
    if m:
        pre = m.group("pre")
        alts = m.group("alts").split(",")
        full = [pre + a for a in alts]
        if not all(f in lay.pre for f in full):
            return None
        news = [lay.file(f) for f in full]
        if news == full:
            return None
        heads = {n[:len(n) - len(a)] for n, a in zip(news, alts)
                 if n.endswith(a)}
        if len(heads) != 1 or any(not n.endswith(a) for n, a in zip(news, alts)):
            return []
        return heads.pop() + "{" + m.group("alts") + "}" + trail
    slash = tok.endswith("/")
    p = tok.rstrip("/")
    if not slash and p in lay.pre:
        new = lay.file(p)
        return None if new == p else new + trail
    if p in lay.pre_dirs:
        roots = lay.roots(p)
        if roots == {p}:
            return None
        if len(roots) != 1 or None in roots:
            return []
        return roots.pop() + ("/" if slash else "") + trail
    return None


def rel_resolve(base, tok):
    return posixpath.normpath(posixpath.join(base, tok))


def map_path(lay, p):
    """New repository path for a file or directory path; None = unchanged."""
    if p in lay.pre:
        new = lay.file(p)
        return None if new == p else new
    if p in lay.pre_dirs:
        roots = lay.roots(p)
        if roots == {p}:
            return None
        if len(roots) != 1 or None in roots:
            return []
        return roots.pop()
    return None


def lib_dir(rows, lay, after):
    p = lay.file(LIB_CMAKE) if after else LIB_CMAKE
    for r in rows:
        if r.source == LIB_CMAKE:
            if not after and STEPS.index(lay.step) > STEPS.index(r.move):
                p = r.destination
            elif after and STEPS.index(lay.step) >= STEPS.index(r.move):
                p = r.destination
    return posixpath.dirname(p)


def rewrite_text(lay, rows, path_pre, path_post, text, notes, docs):
    """Path rewrite of one build, script or Markdown file."""
    is_cmake = path_pre.endswith((".cmake", "CMakeLists.txt"))
    rel_base_pre = rel_base_post = None
    if is_cmake:
        rel_base_pre = posixpath.dirname(path_pre)
        rel_base_post = posixpath.dirname(path_post)
        if path_pre in (SOURCES_CMAKE, LIB_CMAKE) or path_post == \
                lay.file(LIB_CMAKE) and path_pre == LIB_CMAKE:
            rel_base_pre = lib_dir(rows, lay, False)
            rel_base_post = lib_dir(rows, lay, True)
    out_lines = []
    for line in text.splitlines(True):
        # A list line that names one directory the move splits: one line per
        # new directory.
        m = re.match(r"^(\s*(?:\$<BUILD_INTERFACE:)?\$\{PROJECT_SOURCE_DIR\}/)"
                     r"([\w./-]+?)(>?\)?\s*)$", line)
        if is_cmake and m and m.group(2) in lay.pre_dirs:
            roots = lay.roots(m.group(2))
            others = [r for r in roots if r != m.group(2)]
            if len(roots) > 1 and None not in roots and not all(
                    "${PROJECT_SOURCE_DIR}/" + r + (m.group(3).strip() or "\n")
                    in text for r in others):
                order = sorted(roots, key=lambda r: (not r.startswith(VENDOR),
                                                     r.startswith("highs"), r))
                tail = m.group(3)
                lines = [m.group(1) + r + tail.rstrip(")\n").rstrip() + "\n"
                         for r in order]
                if tail.strip().endswith(")"):
                    lines[-1] = m.group(1) + order[-1] + tail
                out_lines.extend(lines)
                continue

        def root_sub(mm):
            tok = mm.group("path") or mm.group("path2")
            new = map_root_token(lay, tok)
            if new is None:
                return mm.group(0)
            if new == []:
                notes.append("%s: left %s (split between directories)"
                             % (path_post, tok))
                return mm.group(0)
            return new
        line = ROOT_TOKEN.sub(root_sub, line)
        if is_cmake:
            def rel_sub(mm):
                tok = mm.group("path")
                slash = tok.endswith("/")
                p = rel_resolve(rel_base_pre, tok.rstrip("/"))
                new = map_path(lay, p)
                if new is None:
                    new = p
                if new == []:
                    notes.append("%s: left %s (split between directories)"
                                 % (path_post, tok))
                    return tok
                if rel_resolve(rel_base_post, tok.rstrip("/")) == new:
                    return tok
                if path_pre == SOURCES_CMAKE or rel_base_pre == \
                        lib_dir(rows, lay, False):
                    txt = "../" + new
                else:
                    txt = posixpath.relpath(new, rel_base_post)
                return txt + ("/" if slash else "")
            line = REL_TOKEN.sub(rel_sub, line)
            if path_pre == SOURCES_CMAKE or (rel_base_pre == lib_dir(
                    rows, lay, False) and path_pre == LIB_CMAKE):
                se = SOURCE_ENTRY.match(line)
                if se:
                    p = rel_resolve(rel_base_pre, se.group("path"))
                    if p in lay.pre:
                        new = lay.file(p)
                        if rel_resolve(rel_base_post, se.group("path")) != new:
                            line = se.group("ind") + "../" + new + \
                                se.group("tail") + "\n"
        out_lines.append(line)
    return "".join(out_lines)


def rewrite_candidates(lay, docs):
    out = []
    for p in sorted(lay.pre):
        post = lay.file(p)
        if p in REWRITE_SKIP or post in REWRITE_SKIP:
            continue
        if post.startswith(PATCH_DIR + "/"):
            continue
        name = posixpath.basename(post)
        if docs:
            if not post.endswith(".md"):
                continue
            # Upstream's own documents keep upstream's paths.
            if post.startswith(VENDOR + "/") or p in TOP_FILES:
                continue
        else:
            if not (name in BUILD_NAMES or post.endswith(BUILD_SUFFIXES)):
                continue
        out.append((p, post))
    return out


def cmd_move(root, args):
    step = args.step
    rows = read_manifest(root)
    done = applied_steps(root, rows)
    idx = STEPS.index(step)
    for s in STEPS[:idx]:
        if s not in done:
            raise SplitError("move %s needs move %s first" % (step, s))
    if args.docs and step not in done:
        raise SplitError("--docs follows the move; run move --step %s first"
                         % step)
    if not args.docs and step in done:
        print("move %s: already applied" % step)
        return 0
    lay = Layout(root, rows, step)
    changes = []
    notes = []
    moves = []
    copies = []
    if not args.docs:
        for r in rows:
            if r.move != step:
                continue
            cur = current_path(root, r)
            if r.op == "cp":
                if not os.path.exists(os.path.join(root, r.destination)):
                    copies.append(r)
            elif cur == r.source:
                moves.append(r)
        changes += ["git mv %s %s" % (r.source, r.destination) for r in moves]
        changes += ["copy %s %s" % (r.source, r.destination) for r in copies]
    edits = {}

    def current(post):
        if post in edits:
            return edits[post]
        pre = [p for p in lay.pre if lay.file(p) == post]
        src = post if os.path.exists(os.path.join(root, post)) else pre[0]
        return read_bytes(root, src).decode("latin-1")

    for pre, post in rewrite_candidates(lay, args.docs):
        old = current(post)
        new = rewrite_text(lay, rows, pre, post, old, notes, args.docs)
        if new != old:
            edits[post] = new
    for post, old_s, new_s, count in (DOC_EDITS if args.docs
                                      else BUILD_EDITS).get(step, []):
        text = current(post)
        n = text.count(old_s)
        if n == count:
            edits[post] = text.replace(old_s, new_s)
        elif n == 0 and text.count(new_s) >= 1:
            pass
        else:
            raise SplitError("%s: expected %d occurrence(s) of %r, found %d"
                             % (post, count, old_s[:60], n))
    if not args.docs:
        for p in sorted(lay.pre):
            post = lay.file(p)
            if not post.endswith(CXX_SUFFIXES):
                continue
            if not post.startswith(("beers/", VENDOR + "/")) \
                    and not p.startswith(UPSTREAM_DIRS):
                continue
            text = current(post)
            new = text
            for old_s, new_s in INCLUDE_EDITS.get(step, []):
                new = new.replace(old_s, new_s)
            if new != text:
                edits[post] = new
    # Edits that end where they began are not changes.
    real = {}
    for post, text in edits.items():
        pre = [p for p in lay.pre if lay.file(p) == post]
        src = post if os.path.exists(os.path.join(root, post)) else pre[0]
        if read_bytes(root, src).decode("latin-1") != text:
            real[post] = text
    changes += ["edit %s" % p for p in sorted(real)]
    for n in sorted(set(notes)):
        print("note: " + n)
    if not changes:
        print("move %s%s: nothing to do" % (step, " --docs" if args.docs else ""))
        return 0
    for c in changes if len(changes) < 60 else changes[:20] + [
            "... %d more" % (len(changes) - 20)]:
        print(("would " if args.check else "") + c)
    if args.check:
        return 1
    for r in moves:
        os.makedirs(os.path.dirname(os.path.join(root, r.destination)),
                    exist_ok=True)
        run_git(root, "mv", r.source, r.destination)
    for r in moves:
        d = os.path.dirname(r.source)
        while d and os.path.isdir(os.path.join(root, d)) and \
                not os.listdir(os.path.join(root, d)):
            os.rmdir(os.path.join(root, d))
            d = os.path.dirname(d)
    for r in copies:
        os.makedirs(os.path.dirname(os.path.join(root, r.destination)),
                    exist_ok=True)
        shutil.copyfile(os.path.join(root, r.source),
                        os.path.join(root, r.destination))
        run_git(root, "add", r.destination)
    for post, text in sorted(real.items()):
        write_bytes(root, post, text.encode("latin-1"))
        run_git(root, "add", post)
    if not args.docs:
        # The move edits vendored build files; their records follow.
        rec = argparse.Namespace(check=False, upstream=None)
        written = []
        cmd_records(root, rec, written)
        for p in written:
            run_git(root, "add", "--all", "--", p)
    print("move %s%s: %d moves, %d copies, %d edits" % (
        step, " --docs" if args.docs else "", len(moves), len(copies),
        len(real)))
    return 0


# ---------------------------------------------------------------- main

def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=("manifest", "records", "move", "check"))
    ap.add_argument("--root", help="work tree (default: the one holding this "
                    "script)")
    ap.add_argument("--check", action="store_true",
                    help="write nothing; exit 1 when something would change")
    ap.add_argument("--step", choices=STEPS, help="the move to carry out")
    ap.add_argument("--docs", action="store_true",
                    help="move: only the Markdown path rewrite")
    ap.add_argument("--upstream", help="unpacked HiGHS v1.15.1 tree used "
                    "instead of the git tag")
    args = ap.parse_args(argv)
    root = args.root or os.path.dirname(os.path.dirname(os.path.dirname(
        os.path.abspath(__file__))))
    if args.command == "move" and not args.step:
        ap.error("move needs --step")
    try:
        run_git(root, "rev-parse", "--git-dir")
    except (SplitError, OSError):
        print("not a git work tree: %s" % root)
        return 77
    try:
        if args.command == "manifest":
            return cmd_manifest(root, args)
        if args.command == "records":
            return cmd_records(root, args)
        if args.command == "move":
            return cmd_move(root, args)
        return cmd_check(root, args)
    except SplitError as e:
        print("error: %s" % e)
        return 2


if __name__ == "__main__":
    sys.exit(main())
