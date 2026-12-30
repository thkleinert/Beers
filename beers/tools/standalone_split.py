#!/usr/bin/env python3
# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

"""Split of the source tree into the vendored HiGHS block and the Beers tree.

  third_party/highs/   upstream HiGHS 1.15.1 (tag v1.15.1, 04024d701) in
                       upstream's own layout: files that are verbatim or
                       carry a recorded patch, files of later releases, upstream's
                       unit tests and instances.
  beers/lp_data/,      upstream files Beers owns, at the destinations the
  beers/presolve/,     manifest names, their classes named by the rule of
  beers/bnb/           VENDORED.md ("Names of the classes of HiGHS
                       origin"), and the simplex interface and the cut
                       helpers beside them.

Everything else Beers owns lives in beers/.  The split is one library: both
blocks compile into libbeers together with beers/.

Where a file goes follows from the tables below (FORKED_FILES, NEW_FORKED,
BUILD_FILES, BEERS_IN_VENDOR, TOP_FILES, COPIES); every other file of
upstream's directories highs/, check/, extern/ and examples/ is vendored.
FORKED_FILES is an explicit list: the upstream files with the largest Beers
changes.  They are the Highs object with its options and model type, the MIP solver
and its data, search, domain, LP relaxation, node queue, worker, separation
and debug solution, presolve and the postsolve stack (several of them under
Beers names, by the rule of VENDORED.md): 28 files that hold
about 32,000 of the 37,000 lines changed against v1.15.1.  Upstream files
with smaller changes stay vendored with their patch recorded.

The generated manifest beers/tools/split-manifest.tsv lists every file of
the split with its source path in upstream's layout, its destination, the
move that carries it there and its class:

  V  verbatim: identical to the file of the same path in v1.15.1
  P  patched: differs from v1.15.1; the patch is recorded
  A  from a later release: identical to the file of the same path in a
     later upstream release, no patch recorded; the v1.16.0 files that
     have no v1.15.1 file, and the files LATER_RELEASE_FILES names with
     their release and git blob id, which their manifest rows carry too
  W  written for Beers, kept in the vendored block: a generic utility
     beside upstream's own
  R  verbatim up to the rename map: equal to the v1.15.1 file once the rows
     of beers/tools/rename-map.tsv are applied to that file
  F  forked: an upstream file Beers owns, at the destination the manifest
     names (beers/forked/ by default): a file of FORKED_FILES, or one a
     fork row of beers/tools/rename-map.tsv takes from the vendored block
     (MAP_FORKED); it opens with the licence notice of a derived file
     (derived_head), which names the upstream file
  N  written for Beers, kept beside the forked files (the simplex interface
     of the Highs object, the cut helpers)
  H  forwarding header: a file at the upstream path of a forked file under
     third_party/highs/highs/ whose whole content (comments aside) is one
     include of a Beers header
  B  a Beers build file

The destinations of the F and N files are read from the manifest: a later
move of such a file edits the manifest's destination column (the names
command does that for the rows of the rename map) and nothing here.

The manifest's move column names one of the two moves that carry a file
from upstream's layout to the split layout:

  vendored   git mv of the V, P and A files and of the W files already in
             upstream's directories to third_party/highs/, a copy of
             upstream's LICENSE.txt and AUTHORS beside them;
  beers      git mv of the F and N files to their destinations
             (beers/forked/ by default) and of the B files to beers/.

Commands
  manifest [--check]        write the manifest (needs the v1.15.1 and
                            v1.16.0 tags)
  records  [--check]        write third_party/highs/VENDORED.md and one
                            patch per P file under third_party/highs/patches/;
                            each patch is taken against the v1.15.1 file with
                            the rename map applied, so it shows only the real
                            changes
  names [--check]           apply beers/tools/rename-map.tsv, the names
                            Beers wrote: git mv of the renamed and moved
                            files, the destination column of the manifest,
                            and the rewrite of every tracked text file
                            outside the vendored block's records
                            (read_rename_map says how)
  names --apply-to PATCH... apply the rename map to patch files in place:
                            the paths of their file headers (an upstream
                            path goes to its manifest destination first) and
                            the lines of their hunks
  selftest                  each row kind and command on a scratch tree
  check [--upstream DIR] [--require-base]
                            what the tests and CI run: the manifest covers
                            the tree (tracked and untracked files), each move
                            is complete or absent, no vendored file includes
                            a beers/ header outside INCLUDE_ALLOWLIST, every
                            recorded patch turns the v1.15.1 file into the
                            vendored file, no patch is left over, every
                            derived file (class F, DERIVED_FILES) opens with
                            its licence notice, no other file has a
                            derivation line, and every file of
                            UNMODIFIED_FILES equals its v1.15.1 file

The v1.15.1 files come from --upstream DIR (an unpacked HiGHS 1.15.1 tree,
such as the one the pristine LP reference build fetches) or from the git tag.
Without either, check skips the patch records, or exits 77 (skipped) with
--require-base.  --check prints what would change and exits 1 without
writing anything.  All commands are idempotent.  Python 3.8 or newer, no
third-party modules.
"""

import argparse
import difflib
import hashlib
import os
import posixpath
import re
import subprocess
import sys

BASE_TAG = "v1.15.1"
BASE_COMMIT = "04024d701f79feb8e2f18bc3df0dffc04ef05088"
PORT_TAG = "v1.16.0"

VENDOR = "third_party/highs"
# Where a split made from upstream's layout puts the F and N files; the
# move and dir rows of beers/tools/rename-map.tsv carry them from there to
# the destinations the manifest names.  No file of the tree lives there.
FORKED = "beers/forked"
MANIFEST = "beers/tools/split-manifest.tsv"
VENDORED_MD = VENDOR + "/VENDORED.md"
PORTS_MD = VENDOR + "/PORTS.md"
PATCH_DIR = VENDOR + "/patches"

STEPS = ("vendored", "beers")

# Directories of upstream's layout whose files form the split.
UPSTREAM_DIRS = ("highs/", "check/", "extern/", "examples/")

# Upstream files at the top level: source path -> path inside the vendored
# block.  README_HiGHS.md is upstream's README.md.
TOP_FILES = {
    "README_HiGHS.md": "README.md",
    "THIRD_PARTY_NOTICES.md": "THIRD_PARTY_NOTICES.md",
    "Version.txt": "Version.txt",
}
# Path in v1.15.1 when it differs from the source path.
UPSTREAM_NAME = {"README_HiGHS.md": "README.md"}

# Vendored files that are the file of the same path in a later upstream
# release (class A): source path -> (release, a key of RELEASE_TAGS; the
# git blob id of the release's file, `git ls-tree <tag> -- <path>`).  This
# table is the reference: manifest and check want the file and its manifest
# row to carry this blob id, and compare it with the release's tag as well
# when the tag is there.  These files have no patch record, so the vendored
# block holds no text of their v1.15.1 versions.
LATER_RELEASE_FILES = {
    "highs/ipm/basiclu/lu_dfs.c":
        ("1.16.1", "4777c563683be84ca35371982ab55c835ec73c26"),
    "highs/ipm/basiclu/lu_pivot.c":
        ("1.16.1", "cc92ebfd94baf74a5de4ba0dea09c698176b091c"),
    "highs/ipm/ipx/sparse_utils.cc":
        ("1.16.1", "29691fadcf41e795b6f4191cfc09bd9a13e487b0"),
    "highs/ipm/ipx/sparse_utils.h":
        ("1.16.1", "fbfe1b5ea213fed21318df9eed5f15ad43c4ae13"),
    "highs/util/HighsCDouble.h":
        ("1.16.1", "f063f9960dc43fdefc49f88d13f818f0d027ab20"),
    "check/instances/3768.mps":
        ("1.16.1", "ba4ce526e527692e17c559d777608f8113321756"),
}

# Copied, not moved: the licence and the authors list stay at the top level
# as well, where they name the Beers authors; the copies in the vendored
# block keep upstream's text.
COPIES = {
    "AUTHORS": VENDOR + "/AUTHORS",
    "LICENSE.txt": VENDOR + "/LICENSE.txt",
}

# Upstream files Beers owns (see the module documentation for how they were
# chosen).  By default they move to beers/forked/ with the path below
# highs/ kept; the manifest names the destination of each.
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
)

# Upstream files a fork row of beers/tools/rename-map.tsv takes from the
# vendored block into the files Beers owns (class F): source path in
# upstream's layout -> the row's new path.  Read from the map by main()
# (fork_sources); FORKED_FILES stays the list of the split plan.
MAP_FORKED = {}

# Files written for Beers that sit beside the forked files: the simplex
# interface of the Highs object and its adapter of the HiGHS simplex (in
# upstream's layout, the path below highs/ kept) and the cut helpers that
# vendored, forked and Beers files include (source paths below beers/mip/
# in the manifest).  They move with the forked files.
NEW_FORKED = (
    "beers/mip/CutSafety.cpp",
    "beers/mip/CutSafety.h",
    "beers/mip/CutSense.h",
    "highs/lp_data/BeersSimplexSolver.cpp",
    "highs/lp_data/BeersSimplexSolver.h",
    "highs/lp_data/HighsSimplex.cpp",
    "highs/lp_data/HighsSimplex.h",
)

# Beers build files that leave upstream's layout with the beers move.
BUILD_FILES = {
    "highs/CMakeLists.txt": "beers/CMakeLists.txt",
    "app/CMakeLists.txt": "beers/app/CMakeLists.txt",
}

# Files written for Beers that live in the vendored block, because they are
# generic utilities beside upstream's own: source path -> (destination,
# why).  A source under beers/ joins the block with the beers move, one in
# upstream's directories with the vendored move.
BEERS_IN_VENDOR = {
    "highs/util/ClassicLocale.cpp": (
        VENDOR + "/highs/util/ClassicLocale.cpp",
        "numbers in text in the classic locale for the file readers and "
        "writers and the option text, and the strict number and integer "
        "grammar of the readers"),
    "highs/util/ClassicLocale.h": (
        VENDOR + "/highs/util/ClassicLocale.h",
        "numbers in text in the classic locale for the file readers and "
        "writers and the option text, and the strict number and integer "
        "grammar of the readers"),
}

# Includes of beers/ headers a vendored file may have, literal or reached
# through a relative path: (source path, header, the move after which the
# line is gone).  None = no end yet.
INCLUDE_ALLOWLIST = (
    # The switch that runs the upstream suite against the Beers LP engine.
    ("check/TestMain.cpp", "beers/lp_data/FeatureControlTable.h", None),
    # The cut helpers, until they join the forked files.
    ("highs/mip/HighsCutGeneration.cpp", "beers/mip/CutSafety.h",
     "beers"),
    ("highs/mip/HighsCutPool.h", "beers/mip/CutSense.h", "beers"),
)

# Files outside third_party/ that include a forwarding header (class H)
# instead of the Beers header it forwards to: (file, forwarding header).  A
# Beers file spells the Beers header; an entry here is a file that must
# also compile against pristine HiGHS.
FORWARD_INCLUDE_ALLOWLIST = (
    # The LP sequence driver, built against pristine HiGHS as well.
    ("beers/check/LpSequenceDriver.cpp", VENDOR + "/highs/Highs.h"),
    # The install consumer that compiles upstream's spellings against the
    # installed package.
    ("beers/check/install_consumer/highs_spellings.cpp",
     VENDOR + "/highs/Highs.h"),
    ("beers/check/install_consumer/highs_spellings.cpp",
     VENDOR + "/highs/lp_data/HighsLp.h"),
    ("beers/check/install_consumer/highs_spellings.cpp",
     VENDOR + "/highs/lp_data/HighsOptions.h"),
)

CXX_SUFFIXES = (".h", ".hh", ".hpp", ".c", ".cc", ".cpp")


class SplitError(Exception):
    pass


# Settings of a user's git configuration that change the text of an output
# the tool reads; every git call pins them.
GIT_PINNED = ("-c", "color.ui=never", "-c", "color.grep=never",
              "-c", "core.quotePath=false", "-c", "grep.lineNumber=false",
              "-c", "grep.column=false", "-c", "grep.fullName=false",
              "-c", "core.pager=cat")


def run_git(root, *args, check=True, binary=False):
    p = subprocess.run(["git", "-C", root] + list(GIT_PINNED) + list(args),
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE)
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

def forwarding_source(src):
    """Whether src is the path a forwarding header of a forked file has."""
    return src.startswith(VENDOR + "/") and \
        src[len(VENDOR) + 1:] in FORKED_FILES


def rule(src, dests=None):
    """(destination, move, class without content) of a source path, or None.

    dests maps the source of an F or N file to the destination the manifest
    names; without an entry the file goes below beers/forked/, a file of a
    fork row of the rename map (MAP_FORKED) to the row's new path."""
    if forwarding_source(src):
        return src, "vendored", "H"
    if src in FORKED_FILES or src in MAP_FORKED:
        if dests and src in dests:
            return dests[src], "beers", "F"
        if src in MAP_FORKED:
            return MAP_FORKED[src], "beers", "F"
        return FORKED + src[len("highs"):], "beers", "F"
    if src in NEW_FORKED:
        if dests and src in dests:
            return dests[src], "beers", "N"
        top = "beers" if src.startswith("beers/") else "highs"
        return FORKED + src[len(top):], "beers", "N"
    if src in BUILD_FILES:
        return BUILD_FILES[src], "beers", "B"
    if src in BEERS_IN_VENDOR:
        move = "beers" if src.startswith("beers/") else "vendored"
        return BEERS_IN_VENDOR[src][0], move, "W"
    if src in TOP_FILES:
        return VENDOR + "/" + TOP_FILES[src], "vendored", None
    if src in COPIES:
        return COPIES[src], "vendored", None
    if src.startswith(UPSTREAM_DIRS):
        return VENDOR + "/" + src, "vendored", None
    return None


def explicit_sources(dests=None):
    out = {}
    for src in list(FORKED_FILES) + list(MAP_FORKED) + list(NEW_FORKED) \
            + list(BUILD_FILES) + list(BEERS_IN_VENDOR) + list(TOP_FILES):
        out[rule(src, dests)[0]] = src
    return out


def source_of(path, dests=None, exp=None):
    """Source path of a file in either layout, or None outside the split."""
    if rule(path) is not None:
        return path
    if exp is None:
        exp = explicit_sources(dests)
    if path in exp:
        return exp[path]
    if path in COPIES.values() or path in (VENDORED_MD, PORTS_MD) \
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
    __slots__ = ("source", "destination", "move", "klass", "upstream", "op",
                 "release", "blob")
    # Legend lines of the classes beyond MANIFEST_HEADER, written into the
    # manifest when a row has the class.
    EXTRA_LEGEND = {
        "R": "#        R verbatim up to the rename map "
             "(beers/tools/rename-map.tsv)\n",
        "H": "#        H forwarding header: one include of a Beers header at "
             "the upstream path of a forked file\n",
    }

    def __init__(self, source, destination, move, klass, upstream, op,
                 release=None, blob=None):
        self.source, self.destination, self.move = source, destination, move
        self.klass, self.upstream, self.op = klass, upstream, op
        # Only the rows of LATER_RELEASE_FILES: the release and the git
        # blob id of the file.
        self.release, self.blob = release, blob

    def line(self):
        extra = (self.release, self.blob) if self.release else ()
        return "\t".join((self.source, self.destination, self.move,
                          self.klass, self.upstream, self.op) + extra)


MANIFEST_HEADER = (
    "# Generated by beers/tools/standalone_split.py manifest; do not edit.\n"
    "# class: V verbatim v1.15.1, P patched (record in third_party/highs/"
    "patches), A from a later release,\n"
    "#        W written for Beers and kept in the vendored block (a generic "
    "utility),\n"
    "#        F upstream file Beers owns, N written for Beers "
    "beside the forked files, B build file\n"
    "# source\tdestination\tmove\tclass\tupstream\top[\trelease\tblob]\n")


def manifest_text(rows):
    extra = "".join(Row.EXTRA_LEGEND[k] for k in sorted(Row.EXTRA_LEGEND)
                    if any(r.klass == k for r in rows))
    head = MANIFEST_HEADER
    if extra:
        last = head.rfind("# source\t")
        head = head[:last] + extra + head[last:]
    return head + "".join(r.line() + "\n" for r in rows)


def destinations(rows):
    """Source -> destination of the F and N rows of a manifest."""
    return {r.source: r.destination for r in rows if r.klass in ("F", "N")}


def read_manifest(root, missing_ok=False):
    rows = []
    path = os.path.join(root, MANIFEST)
    if not os.path.exists(path):
        if missing_ok:
            return []
        raise SplitError("%s is missing; run the manifest command" % MANIFEST)
    with open(path) as f:
        for ln in f:
            if ln.startswith("#") or not ln.strip():
                continue
            rows.append(Row(*ln.rstrip("\n").split("\t")))
    return rows


def tracked(root):
    return run_git(root, "ls-files", "-z").split("\0")[:-1]


WALK_DIRS = (VENDOR,) + tuple(d.rstrip("/") for d in UPSTREAM_DIRS)


def present_files(root):
    """Tracked files and every file under the split's directories, tracked
    or not."""
    out = set(tracked(root))
    for top in WALK_DIRS:
        for d, _, files in os.walk(os.path.join(root, top)):
            rel = os.path.relpath(d, root).replace(os.sep, "/")
            for f in files:
                out.add(rel + "/" + f)
    return out


def sources_in_tree(root, dests=None):
    srcs = set()
    exp = explicit_sources(dests)
    for p in present_files(root):
        s = source_of(p, dests, exp)
        if s is not None:
            srcs.add(s)
    for s in COPIES:
        srcs.add(s)
    return srcs


def current_path(root, row):
    """Where the row's file is now; raises when it is in both or neither."""
    at_src = os.path.isfile(os.path.join(root, row.source))
    at_dst = os.path.isfile(os.path.join(root, row.destination))
    if row.source == row.destination:
        if not at_dst:
            raise SplitError("%s is missing" % row.source)
        return row.destination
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
        self.cache = {}
        if upstream is not None and not os.path.isfile(
                os.path.join(upstream, "highs", "Highs.h")):
            raise SplitError("--upstream %s is not an unpacked HiGHS v1.15.1 "
                             "tree (no highs/Highs.h there)" % upstream)
        if upstream is None:
            out = run_git(root, "ls-tree", "-r", "-z", BASE_TAG, check=False)
            if not out:
                raise SplitError("no v1.15.1 files: the tag %s is missing and "
                                 "no --upstream tree was given" % BASE_TAG)
            self.ids = {}
            for ln in out.split("\0"):
                if not ln:
                    continue
                meta, path = ln.split("\t", 1)
                self.ids[path] = meta.split()[2]

    def has(self, path):
        if self.upstream is not None:
            return os.path.isfile(os.path.join(self.upstream, path))
        return path in self.ids

    def read(self, path):
        if self.upstream is not None:
            return read_bytes(self.upstream, path)
        if path not in self.cache:
            self.cache[path] = run_git(self.root, "cat-file", "blob",
                                       self.ids[path], binary=True)
        return self.cache[path]

    def prefetch(self, paths):
        """Read the blobs of these paths in one git process."""
        if self.upstream is not None:
            return
        want = [p for p in paths if p in self.ids and p not in self.cache]
        if not want:
            return
        p = subprocess.run(["git", "-C", self.root] + list(GIT_PINNED) +
                           ["cat-file", "--batch"],
                           input="".join(self.ids[w] + "\n" for w in want)
                           .encode(), stdout=subprocess.PIPE,
                           stderr=subprocess.PIPE)
        if p.returncode != 0:
            raise SplitError("git cat-file --batch: %s" %
                             p.stderr.decode(errors="replace").strip())
        out, pos = p.stdout, 0
        for w in want:
            nl = out.index(b"\n", pos)
            size = int(out[pos:nl].split()[2])
            self.cache[w] = out[nl + 1:nl + 1 + size]
            pos = nl + 1 + size + 1

    def same(self, path, data):
        if self.upstream is not None:
            return self.read(path) == data
        return self.ids[path] == blob_id(data)


def tag_blob(root, tag, path):
    out = run_git(root, "ls-tree", "-z", tag, "--", path, check=False)
    if not out:
        return None
    return out.split()[2]


# ---------------------------------------------------------------- manifest

FORWARD_RE = re.compile(r'^#[ \t]*include[ \t]*"(beers/[^"]+)"$')


def forwarding_target(root, data, exists=True):
    """The Beers header a forwarding header includes, or None when the file
    holds more than comments and one include of a beers/ file (an existing
    one unless exists is False)."""
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        return None
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    lines = [ln.strip() for ln in text.splitlines()]
    lines = [ln for ln in lines if ln and not ln.startswith("//")]
    if len(lines) != 1:
        return None
    m = FORWARD_RE.match(lines[0])
    if m is None or (exists and
                     not os.path.isfile(os.path.join(root, m.group(1)))):
        return None
    return m.group(1)


def build_manifest(root, upstream=None):
    base = Base(root, upstream)
    dests = destinations(read_manifest(root, missing_ok=True))
    norm = Normalizer(root)
    rows = []
    for src in sorted(sources_in_tree(root, dests)):
        dst, move, klass = rule(src, dests)
        if klass == "H":
            if forwarding_target(root, read_bytes(root, src)) is None:
                raise SplitError(
                    "%s is at the upstream path of a forked file but is not "
                    "a forwarding header (comments and one include of a "
                    "beers/ header)" % src)
            rows.append(Row(src, dst, move, klass,
                            src[len(VENDOR) + 1:], "mv"))
            continue
        cur = dst if os.path.isfile(os.path.join(root, dst)) else src
        if not os.path.isfile(os.path.join(root, cur)):
            raise SplitError("%s: file not found" % src)
        upstream = UPSTREAM_NAME.get(src, src)
        if not base.has(upstream):
            upstream = "-"
        if klass is None and src in LATER_RELEASE_FILES:
            rows.append(later_release_row(root, Row(
                src, dst, move, "A", upstream,
                "cp" if src in COPIES else "mv"), cur))
            continue
        if klass is None:
            if upstream == "-":
                blob = tag_blob(root, PORT_TAG, src)
                if blob is None or blob != blob_id(read_bytes(root, cur)):
                    raise SplitError(
                        "%s has no v1.15.1 file and is not the v1.16.0 file; "
                        "give it a rule (BEERS_IN_VENDOR, NEW_FORKED, ...)"
                        % src)
                klass = "A"
            elif base.same(upstream, read_bytes(root, cur)):
                klass = "V"
            elif norm(dst, base.read(upstream)) == read_bytes(root, cur):
                klass = "R"
            else:
                klass = "P"
        op = "cp" if src in COPIES else "mv"
        rows.append(Row(src, dst, move, klass, upstream, op))
    # A forked or Beers file of the manifest that is at neither its source
    # nor its destination was moved or renamed outside the rename map: the
    # manifest would lose its row (and the provenance its upstream path).
    have = {r.source for r in rows}
    lost = sorted(src for src in dests if src not in have)
    if lost:
        raise SplitError(
            "%s: not at its manifest destination %s; move or rename it with "
            "a row of %s and run the names command" % (
                lost[0], dests[lost[0]], RENAME_MAP))
    return rows


def later_release_problem(root, path, cur, release, blob):
    """What is wrong with the file at cur as the file of release whose blob
    id LATER_RELEASE_FILES names, or None: the release must have a tag
    entry, the file must have the blob id, and the release's tag, when it
    is there, must hold that blob at path."""
    if release not in RELEASE_TAGS or release == F_RELEASE:
        return ("%s: LATER_RELEASE_FILES names HiGHS %s; the later releases "
                "are %s" % (path, release, ", ".join(
                    sorted(set(RELEASE_TAGS) - {F_RELEASE}))))
    if blob_id(read_bytes(root, cur)) != blob:
        return ("%s is not the file of HiGHS %s that LATER_RELEASE_FILES "
                "names" % (cur, release))
    have, tagged = release_blob(root, release, path)
    if have and tagged != blob:
        return ("%s: LATER_RELEASE_FILES names a blob id that is not the "
                "file of %s" % (path, RELEASE_TAGS[release]))
    return None


def later_release_row(root, row, cur):
    """row with the release and the blob id LATER_RELEASE_FILES names for
    the file at cur."""
    release, blob = LATER_RELEASE_FILES[row.source]
    problem = later_release_problem(root, row.source, cur, release, blob)
    if problem:
        raise SplitError(problem)
    row.release, row.blob = release, blob
    return row


def cmd_manifest(root, args):
    pending = names_pending(root)
    if pending:
        raise SplitError(pending)
    rows = build_manifest(root, args.upstream)
    text = manifest_text(rows)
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

VENDORED_HEAD = """# Beers and upstream HiGHS

Beers is a solver for **linear bilevel optimization** derived from
[HiGHS](https://github.com/ERGO-Code/HiGHS): the KKT reformulation's
complementarity conditions are enforced by native branch-and-bound rather than
by big-M binaries.  It is a hard fork of HiGHS 1.15.1; upstream releases are
not merged, single upstream fixes are ported.  HiGHS's presolve, MIP framework
and IPX interior point solver run underneath Beers, with the changes this file
points to.  Beers LP (`beers/lp/`), Beers' own dual simplex, solves every
simplex LP by default; the HiGHS simplex is the alternative
`bilevel_simplex_solver=highs`, which the literature preset selects.  The
repository has no PDLP, no QP solver and no `highs` executable, and
`Highs::run` refuses a model with a quadratic objective.

This file is the one record of the fork's relation to upstream: its base, where
upstream's files live, which of the fork's changes are bilevel-specific, and
every patched upstream file.

| | |
|---|---|
| **Base** | HiGHS v1.15.1, `04024d701` (ERGO-Code/HiGHS, merge of PR #3127) |
| **Last upstream sync** | `608932cfb`; every commit after it is fork work |
| **Ports** | single fixes ported from later releases, recorded in [`PORTS.md`](PORTS.md) |
| **Forked files** | the upstream files Beers changed most live in [`beers/lp_data/`](../../beers/lp_data), [`beers/presolve/`](../../beers/presolve) and [`beers/bnb/`](../../beers/bnb) and are Beers code, not patches; "Derived files" below lists them with the other Beers files derived from HiGHS files |

```bash
git diff 04024d701 HEAD      # the fork, exactly: the base is an ancestor of HEAD
git log  04024d701..HEAD     # the fork's commits, none of them upstream's
```

That diff is the authoritative answer to "what changed".  This file does not
restate it in prose; for the vendored block it keeps one diff per patched file
(below).

## Where the files live

Almost every file the fork adds lives under `beers/` or `website/`.  The others
are the repository's meta files at the top level (`README.md`, `AGENTS.md`,
`CLAUDE.md`, `CHANGELOG.md`, `RELEASING.md`, `CONTRIBUTING.md` and the like),
`.agents/`, `.claude/` and `.github/workflows/ci.yml`.

This directory holds upstream HiGHS in upstream's own layout: `highs/` (the
solver sources), `check/` (upstream's unit tests and test instances), `extern/`
(pdqsort, zstr, Catch), `examples/`, and upstream's `README.md`, `AUTHORS`,
`LICENSE.txt`, `THIRD_PARTY_NOTICES.md` and `Version.txt`.  It compiles into
the one library together with `beers/`.

The upstream files the fork changed most are Beers code: the solver object
with its options and model type in `beers/lp_data/`, presolve and the
postsolve stack in `beers/presolve/`, and the MIP solver in `beers/bnb/`, the
directory of the branch-and-bound layer.  Their classes are named by the rule
below.  Next to them are
the simplex interface of the solver object (`beers/lp_data/HighsSimplex.{h,cpp}`
and `BeersSimplexSolver.{h,cpp}`) and the cut helpers that vendored, forked
and Beers files include (`beers/bnb/CutSafety.{h,cpp}` and `CutSense.h`).
The manifest names the place of each.

| Where the explanations live | |
|---|---|
| What Beers is, and how to build and run it | [`README.md`](../../README.md); upstream's README is [`README.md`](README.md) in this directory |
| The flow through the solver, step by step | [`beers/docs/solver_flow.md`](../../beers/docs/solver_flow.md) |
| Module map, conventions, and the documentation index | [`beers/README.md`](../../beers/README.md) |
| The in-tree LP solver against pristine 1.15.1 | [`beers/docs/untuned_lp_side.md`](../../beers/docs/untuned_lp_side.md) |
| Other changes below the MIP layer, which affect *every* model | [`beers/docs/lp_groundwork.md`](../../beers/docs/lp_groundwork.md) |
| How bilevel structure reaches the solver | `beers/lp_data/BilevelAnnotations.h`: `BilevelAnnotations` |

## Names of the classes of HiGHS origin

The rule covers the classes of HiGHS origin whose files Beers owns (class F
in the manifest).  Such a class whose Beers share is 20 % or more drops its
HiGHS prefix ("Highs", or the "H" of `HPresolve`) and takes a name that says
what it is.  A class below the threshold keeps its HiGHS name unless a
decision of its own renames it; the second table records such a rename with
its reason.  The classes of the vendored block keep their upstream names,
patched ones too.  Three of them are at 20 % or more by the same measure
and keep their names by a decision of their own, because each belongs to a
family of HiGHS classes that keeps its names: `HighsCallback`, the callback
type of class `Highs`; `HighsSeparator`, the base class of the HiGHS
separators, which stay in the vendored block under their upstream names;
and `HighsLpSolverObject`, the argument struct of the HiGHS simplex and
interior-point entry points.  The rename map carries the renames (file,
token and include-guard rows), so the vendored files and the patch records
follow it.

The Beers share is (A + M) / (L + M): A is the number of lines added or
rewritten in the class's own files against their v1.15.1 files (the added
lines of `git diff --numstat`), L the number of lines of its own files, and
M the number of lines of its member files, the Beers files that hold its
member functions, each counted whole with its file-local helpers.  A
member function written for Beers counts in A when it is in an own file and
in M when it is in a member file.  The shares were measured at develop
`ad2df4d5b0` against v1.15.1 (that of `HighsDomainChange` at develop
`c986623dce`: 22 of 68 lines); the tables name the files by their names in
this tree.

| HiGHS name | Beers name | own files | member files | share |
|---|---|---|---|---:|
| `HighsMipSolver` | `BranchAndBound` | `beers/bnb/BranchAndBound.{h,cpp}` | `BranchAndBoundReport.cpp` | 77 % |
| `HighsMipSolverData` | `BranchAndBoundData` | `beers/bnb/BranchAndBoundData.{h,cpp}` | the ten `BranchAndBoundData{Certify,External,Memory,Pairs,Probe,Remap,Restart,Root,TreeSnapshot,Work}.cpp` | 69 % |
| `HighsMipWorker` | `TreeWorker` | `beers/bnb/TreeWorker.{h,cpp}` | none | 27 % |
| `HighsSearch` | `NodeSearch` | `beers/bnb/NodeSearch.{h,cpp}` | none | 39 % |
| `HighsNodeQueue` | `NodeQueue` | `beers/bnb/NodeQueue.{h,cpp}` | none | 79 % |
| `HighsDomain` | `VariableDomain` | `beers/bnb/VariableDomain.{h,cpp}` | `VariableDomainComplementarity.cpp`, `VariableDomainRows.cpp` | 35 % |
| `HighsDomainChange` | `DomainChange` | `beers/bnb/DomainChange.h` | none | 32 % |
| `HighsLpRelaxation` | `LpRelaxation` | `beers/bnb/LpRelaxation.{h,cpp}` | `LpRelaxationFace.cpp`, `LpRelaxationRootRace.cpp` | 69 % |
| `HighsSeparation` | `CutSeparation` | `beers/bnb/CutSeparation.{h,cpp}` | none | 50 % |
| `HighsDebugSol` | `DebugSolution` | `beers/bnb/DebugSolution.{h,cpp}` | none | 54 % |
| `presolve::HPresolve` | `presolve::Presolver` | `beers/presolve/Presolver.{h,cpp}` and the fifteen `Presolve{Aggregator,ColStuffing,Dependent,DominatedCols,DualFixing,Enumeration,ImpliedBounds,ImpliedInts,Matrix,ParallelRowsAndCols,Probing,RowColReductions,Sparsify,StrengthenIneq,VarBounds}.cpp` | `PresolverInternal.h`, `PresolveComplTighten.cpp`, `PresolveComplRelease.cpp`, `PresolveComplProbing.cpp`, `PresolveSdTemplateVeto.cpp` | 38 % |
| `presolve::HighsPostsolveStack` | `presolve::PostsolveStack` | `beers/presolve/PostsolveStack.{h,cpp}` | `PostsolveAffineMap.cpp` | 24 % |

Below the threshold:

| HiGHS name | own files | member files | share | name |
|---|---|---|---:|---|
| `Highs` | `beers/lp_data/Highs.h`, `Highs.cpp`, `HighsInterface.cpp` | `HighsBilevel.cpp`, `HighsResolve.cpp` | 19 % | keeps `Highs` |
| `HighsLp` | `beers/lp_data/HighsLp.h` | none | 14 % | keeps `HighsLp` |
| `HighsOptions` (with `OptionRecord*`) | `beers/lp_data/BeersOptions.{h,cpp}` | none | 5 % | `BeersOptions`, with its base `BeersOptionsStruct`, by a decision of its own: it is the solver's one options class, the registered options with the settings history a bilevel solve reads (`Solver::Options`) |

Three notes on the measure: member functions that sit in a file of another
concern are not counted (the five `HighsSearch` members in
`ComplementarityBranching.cpp`, about seven `HighsMipSolverData` members in
`RootPrimal.cpp`, one `HighsLpRelaxation` member in
`BranchAndBoundData.cpp`), which leaves those shares lower; and
`PostsolveAffineMap.cpp` holds one member, `buildAffinePrimalMap`, with its
helpers, counted whole like every member file (without it the share of
`HighsPostsolveStack` is 12 %); and the fifteen files by concern of
`Presolver` hold the members of `HPresolve.cpp` split by concern, so they
count as its own files, measured together against `HPresolve.cpp`.

The value types (`HighsInt`, `HighsStatus`, `HighsModelStatus`,
`HighsSolution`, `HighsBasis`, `HighsInfo`, ...) keep their names, and so do
the unchanged upstream types declared beside a renamed class
(`HighsTerminator`, `HighsPrimaDualIntegral`, and `HighsBoundType` and
`HighsSubstitution` beside `DomainChange`), the option records beside
`BeersOptions` (`OptionRecord`, `OptionRecordBool`, `OptionRecordInt`,
`OptionRecordDouble`, `OptionRecordString`), and the derivation lines of
the renamed files, which name the upstream file
(`highs/mip/HighsMipSolver.cpp`).

## What is bilevel-specific, and what is not

Useful for reviewers, and for deciding what could go upstream.

**Bilevel-gated**, inert unless `HighsLp::bilevel_` is non-empty: everything
the `beers/` tree implements apart from Beers LP, the complementarity cut
separators, lambda-cleanup, complementarity propagation and branching, the
complementarity presolve routines, and the pair remapping.  They do not act on
a model without complementarity pairs.

The *compilation* is not separate: the bodies under `beers/` link into
`libbeers`, so they are built into every program that links it.  A change there
can break the build of every such program, upstream's unit tests included.

**Generally applicable, active on every model:**

| Change | Notes |
|---|---|
| Beers LP (`beers/lp/`, `beers/lp_iface/`) | The simplex solver of every `Highs` object under the default `bilevel_simplex_solver=beers-lp`; upstream's unit tests select the HiGHS simplex (`check/TestMain.cpp`) |
| Free-format MPS reader speedups | Pure win, no behaviour change |
| `-fno-semantic-interposition` (`beers/CMakeLists.txt`) | Bit-identical results, about 2 % of total time on the 434-instance set |
| LP solver: work counters, three correctness fixes, the NLA debug-level gate | Listed in `untuned_lp_side.md`; checked against pristine 1.15.1 by the LP agreement tests |
| `HighsCutPool` deferred retraction | Fixes a real cut-lifetime bug |
| `CutSense` | Fixes a class of silent wrong-answer bugs |
| `DebugSolution` / `HighsImplications` hardening | Catches unsound global facts |
| Postsolve column-transform tracking | Generic mechanism, bilevel-motivated |
| Presolve dependent-equations search: work limit (`PresolveDependent.cpp`, `HFactor`) | Behaviour change on every model: the search's factorization stops after 3.2e9 matrix entries visited (a few seconds) where upstream stops after `max(1, min(0.01 x time limit, 1000))` s of wall clock, 1000 s without a time limit; a time limit inside the search stops presolve.  Rows removed are identical on the 19 `check/instances` models that run the search |

### No CI comparison with upstream on MIP models

The LP solver differs from pristine 1.15.1 only as `untuned_lp_side.md` lists,
and the LP agreement tests `beers_untuned_lp_agreement_{run,optimizelp}`
compare it with pristine 1.15.1 on a sequence of LP solves.  The MIP-layer
changes in the table above are argued result-preserving in-source; no CI check
compares the fork's MIP solver with upstream on non-bilevel models.  A
regression job against upstream on a MIPLIB subset would turn that argument
into a check.

## The vendored block

Every file here is verbatim v1.15.1, carries a patch recorded below, is the
file of a later release (v1.16.0 or the release listed below) or is a
forwarding header (listed below); the forked and
Beers-written headers vendored files include live at the destinations the
manifest names.  [`patches/`](patches) holds one unified diff per patched
file, against the v1.15.1 file of the same upstream path.  The manifest [`beers/tools/split-manifest.tsv`](../../beers/tools/split-manifest.tsv)
lists every file with its class.

Regenerate this file and the patches after changing a vendored file:

```bash
python3 beers/tools/standalone_split.py manifest         # needs the v1.15.1 and v1.16.0 tags (see below for later releases)
python3 beers/tools/standalone_split.py records          # needs the v1.15.1 tag
python3 beers/tools/standalone_split.py check            # what ctest and CI run
```

The check fails when a vendored file no longer matches its recorded patch,
when a patch file has no patched file, when a file of a later release or its
manifest row does not carry the git blob id `LATER_RELEASE_FILES` names, and
when a file under `third_party/highs/`, tracked or not, is missing from the
manifest.  When the release's tag is there, `check` also compares that blob
id with the tag's file.  `records`
keeps the "why" column; a new row starts with the kind of change it can tell
from the tags and is given its reason by hand.

`records` writes this whole file.  The text above the include exceptions is
`VENDORED_HEAD` in `beers/tools/standalone_split.py`: edit it there, then run
`records`.

## Merging develop into the ports branch

Develop has upstream's layout's paths (`highs/...`, `check/...`); the ports
branch has the split layout.  After each develop-to-ports merge:

1. Resolve the conflicts on the moved files: git follows the exact renames,
   so a develop change to `highs/mip/X.cpp` lands in
   `third_party/highs/highs/mip/X.cpp` or `beers/bnb/X.cpp`.
2. Place every file develop adds under `highs/`, `check/`, `extern/` or
   `examples/` by hand: `git mv` it to the place its rule gives
   (`third_party/highs/...`, or the manifest's destination for a new forked
   file), add it to `cmake/sources.cmake` with that path, and add a rule in
   `beers/tools/standalone_split.py` when it is written for Beers.
3. Run `manifest`, then `records`; give each new patched file its reason and
   update the reason of every row whose patch changed.
4. Run `check`, build, and run the tests.

## Includes of Beers headers

A vendored file includes vendored headers and the forked and Beers-written
headers of the manifest (classes F and N), never another `beers/` header,
literally or through a relative path.  The exceptions, kept by the check:

"""

DERIVED_HEAD = """
## Derived files

The Beers files derived from a HiGHS file: the files of HiGHS origin that
Beers owns (class F in the manifest; "whole file") and, outside class F,
the files that hold portions of a HiGHS file or are a HiGHS file with
changes (`DERIVED_FILES` in `beers/tools/standalone_split.py`).  Each
opens with the Beers banner, the line "Derived from HiGHS ..." or
"Portions derived from HiGHS ..." that names the HiGHS release and file,
and HiGHS's copyright notice; a class F file keeps the HiGHS banner below
them.  `check` compares these lines.  The class column names the class of
HiGHS origin a file defines under a Beers name.

| HiGHS | HiGHS file | Beers file | class | derived |
|---|---|---|---|---|
"""

UNMODIFIED_HEAD = """
### Unmodified HiGHS files

HiGHS files outside this block that Beers uses unmodified
(`UNMODIFIED_FILES` in `beers/tools/standalone_split.py`).  They carry no
Beers banner; `check` compares each with its HiGHS 1.15.1 file.

"""


def derived_lines(root, rows):
    """The rows of the "Derived files" table of VENDORED.md."""
    renamed = {o: n for k, o, n, _ in read_rename_map(root, missing_ok=True)
               if k == "token"}
    out = []
    for r in rows:
        if r.klass != "F":
            continue
        stem = posixpath.splitext(posixpath.basename(r.upstream))[0]
        klass = ("`%s` -> `%s`" % (stem, renamed[stem])
                 if stem in renamed else "")
        out.append((r.upstream, r.destination,
                    "| %s | `%s` | `%s` | %s | whole file |\n"
                    % (F_RELEASE, r.upstream, r.destination, klass)))
    for path, kind, release, upstream, _ in DERIVED_FILES:
        out.append((upstream, path, "| %s | `%s` | `%s` |  | %s |\n" % (
            release, upstream, path,
            "whole file" if kind == "whole" else "portions")))
    return [ln for _, _, ln in sorted(out)]


VENDORED_TABLE_HEAD = """
## Patched files

| file | + | - | why |
|---|---:|---:|---|
"""

RENAMES_HEAD = """
## Mechanical renames

The rename map [`beers/tools/rename-map.tsv`](../../beers/tools/rename-map.tsv)
applies to this block too.  Each patch above is taken against the v1.15.1 file
with the map applied, so it shows only the real changes; a file that differs
from v1.15.1 by the map alone has no patch and is listed below the table.
Generated from the map: the rows that change at least one vendored file.

| kind | old name | new name | flags | vendored files |
|---|---|---|---|---:|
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
    norm = Normalizer(root)
    base.prefetch([r.upstream for r in vendored_rows(rows)
                   if r.klass in ("R", "P")])
    patches = {}
    table = []
    added = []
    mapped = []
    forwarding = []
    renamed = []
    for r in vendored_rows(rows):
        cur = current_path(root, r)
        data = read_bytes(root, cur)
        if r.klass in ("A", "W"):
            added.append(r)
            continue
        if r.klass == "H":
            target = forwarding_target(root, data)
            if target is None:
                raise SplitError("%s is class H but is not a forwarding "
                                 "header" % cur)
            forwarding.append("- `%s` includes `%s`" %
                              (cur[len(VENDOR) + 1:], target))
            continue
        if r.klass == "V":
            if not base.same(r.upstream, data):
                raise SplitError("%s is class V but differs from v1.15.1; "
                                 "run the manifest command" % cur)
            continue
        if r.klass not in ("P", "R"):
            raise SplitError("%s: class %s in the vendored block" %
                             (r.source, r.klass))
        raw = base.read(r.upstream)
        old = norm(r.destination, raw)
        if old != raw:
            renamed.append((r.destination, raw))
        if r.klass == "R":
            if old != data:
                raise SplitError("%s is class R but differs from v1.15.1 "
                                 "with the rename map applied; run the "
                                 "manifest command" % cur)
            mapped.append("- `%s`" % r.upstream)
            continue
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
    md += DERIVED_HEAD + "".join(derived_lines(root, rows))
    if UNMODIFIED_FILES:
        md += UNMODIFIED_HEAD + "".join(
            "- `%s`: byte-identical to HiGHS %s `%s`; used by %s.  %s\n"
            % (path, F_RELEASE, upstream, use, note)
            for path, upstream, use, note in UNMODIFIED_FILES)
    md += VENDORED_TABLE_HEAD + "\n".join(table) + "\n"
    counts = norm.row_counts(renamed)
    if counts:
        md += RENAMES_HEAD + "".join(
            "| %s | `%s` | `%s` | %s | %d |\n" % c for c in counts)
        if mapped:
            md += ("\nFiles verbatim up to the rename map (class R in the "
                   "manifest):\n\n" + "\n".join(sorted(mapped)) + "\n")
    if forwarding:
        md += ("\n## Forwarding headers\n\n"
               "Files at the upstream path of a forked file whose whole "
               "content is one include of the Beers header, so that "
               "upstream's spelling of the include keeps working.\n\n")
        md += "\n".join(sorted(forwarding)) + "\n"
    written = sorted(
        "- `%s`: %s" % (r.destination[len(VENDOR) + 1:],
                        BEERS_IN_VENDOR[r.source][1])
        for r in added if r.klass == "W")
    if written:
        md += ("\n## Files written for Beers\n\n"
               "Beers files that live in this block, because they are generic "
               "utilities.\n\n")
        md += "\n".join(written) + "\n"
    md += ("\n## Files from v1.16.0\n\n"
           "Files with no v1.15.1 counterpart, identical to v1.16.0 "
           "(ported test instances).\n\n")
    md += "\n".join(sorted(
        "- `%s`" % r.destination[len(VENDOR) + 1:]
        for r in added if r.klass == "A" and r.release is None)) + "\n"
    later = sorted("| `%s` | %s | `%s` |" % (
        r.destination[len(VENDOR) + 1:], r.release, r.blob)
        for r in added if r.klass == "A" and r.release is not None)
    if later:
        md += ("\n## Files from later releases\n\n"
               "Files that are the file of the same path in a later upstream\n"
               "release (`LATER_RELEASE_FILES` in\n"
               "`beers/tools/standalone_split.py`), which names the release "
               "and\nthe git blob id of each.  They have no patch record.  "
               "`check` wants the\nfile and its manifest row to carry that "
               "blob id, and compares it with the\nrelease's tag when the "
               "tag is there.\n\n"
               "| file | HiGHS | blob |\n|---|---|---|\n")
        md += "\n".join(later) + "\n"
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
    # The records compare against the v1.15.1 text with the map applied;
    # before the tree has the map applied too they would record the
    # pending renames as patches.
    pending = names_pending(root)
    if pending:
        raise SplitError(pending)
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

INCLUDE_RE = re.compile(r'^\s*#\s*include\s*([<"])([^">]+)[">]', re.M)
# Include roots of the library in either layout, in search order.
INCLUDE_ROOTS = ("", VENDOR + "/extern", "extern", VENDOR + "/highs",
                 "highs", VENDOR, FORKED)


def resolve_include(root, cur, quote, inc, roots=INCLUDE_ROOTS):
    """Repository path an include reaches, or None (a system header)."""
    bases = ([posixpath.dirname(cur)] if quote == '"' else []) + list(roots)
    for b in bases:
        p = posixpath.normpath(posixpath.join(b, inc))
        if not p.startswith("../") and os.path.isfile(os.path.join(root, p)):
            return p
    return None


def include_findings(root, rows, done):
    """Includes of beers/ headers in vendored files: the F and N files
    (wherever the manifest puts them) and the allowlist are allowed."""
    allowed = {(s, h) for s, h, until in INCLUDE_ALLOWLIST
               if until is None or until not in done}
    owned = {r.destination for r in rows if r.klass in ("F", "N")}
    roots = include_roots(root)
    seen, bad = set(), []
    for r in vendored_rows(rows):
        if r.klass == "H":
            continue
        cur = current_path(root, r)
        # Files that join the vendored block with a later move are Beers
        # files until then.
        if not cur.endswith(CXX_SUFFIXES) or cur.startswith("beers/"):
            continue
        text = read_bytes(root, cur).decode("latin-1")
        for m in INCLUDE_RE.finditer(text):
            inc = m.group(2)
            hit = resolve_include(root, cur, m.group(1), inc, roots)
            if hit is not None and hit.startswith("beers/"):
                target = hit
            elif hit is None and inc.startswith("beers/"):
                target = inc
            else:
                continue
            if target in owned:
                continue
            if (r.source, target) in allowed:
                seen.add((r.source, target))
            else:
                bad.append("%s includes %s (%s)" % (cur, inc, target))
    unused = ["%s -> %s" % x for x in sorted(allowed - seen)]
    return bad, unused


def forward_include_findings(root, headers):
    """Files outside third_party/ that include a forwarding header, beyond
    FORWARD_INCLUDE_ALLOWLIST, and allowlist entries no file uses."""
    allowed = set(FORWARD_INCLUDE_ALLOWLIST)
    seen, out = set(), []
    if headers:
        roots = include_roots(root)
        for p in tracked(root):
            if p.startswith(VENDOR + "/") or not p.endswith(CXX_SUFFIXES):
                continue
            text = read_bytes(root, p).decode("latin-1")
            for m in INCLUDE_RE.finditer(text):
                hit = resolve_include(root, p, m.group(1), m.group(2), roots)
                if hit not in headers:
                    continue
                if (p, hit) in allowed:
                    seen.add((p, hit))
                else:
                    out.append("%s includes the forwarding header %s; spell "
                               "the Beers header it forwards to" % (p, hit))
    out += ["forwarding include allowlist entry not used: %s -> %s" % x
            for x in sorted(allowed - seen)]
    return out


# The licence notices of the Beers files derived from HiGHS files.  Every
# such file opens with the Beers banner (BANNER), a blank comment line, its
# derivation line and the two lines of HiGHS's notice (HIGHS_NOTICE).  A
# class F file at its destination has the derivation line DERIVED with
# HiGHS 1.15.1 and the manifest's upstream path, and below the notice the
# HiGHS banner HIGHS_BOX, line for line.  The other derived files are
# listed in DERIVED_FILES.  The check compares these lines exactly
# (derived_head), so a line that only resembles one of them fails.  The
# lines are written for C and C++; a file whose comments start with "#"
# (comment_marker) has "#" in place of "//".
BANNER = (
    "// Beers: Bilevel Exact and Extensible Research Solver",
    "// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt",
    "// Available under the MIT License; see the top-level LICENSE.txt.",
    "// SPDX-License-Identifier: MIT",
)
DERIVED = "// Derived from HiGHS %s %s; modified for Beers."
PORTIONS = "// Portions derived from HiGHS %s %s; modified for Beers."
HIGHS_NOTICE = (
    "// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;",
    "// see third_party/highs/LICENSE.txt.",
)
HIGHS_BOX = (
    "/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */",
    "/*                                                                       */",
    "/*    This file is part of the HiGHS linear optimization suite           */",
    "/*                                                                       */",
    "/*    Available as open-source under the MIT License                     */",
    "/*                                                                       */",
    "/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */",
)
# The release of HiGHS whose files the class F files derive from.
F_RELEASE = "1.15.1"

# The derived files outside class F.  "portions": the file holds a
# contiguous run of about 20 or more non-blank lines of a HiGHS file (code,
# test code or build code; include lists not counted), or 60 or more such
# lines scattered over the file; "whole": the file is the HiGHS file with
# changes.  Each entry: the Beers file, the kind, the
# HiGHS release and the file of that release, and whether the file keeps
# the HiGHS banner below its notice.  The names command does not rewrite
# this table: a file row that renames one of these files updates its entry
# by hand (check names the missing file).
DERIVED_FILES = (
    ("CMakeLists.txt", "portions", "1.15.1", "CMakeLists.txt", False),
    ("beers/CMakeLists.txt", "portions", "1.15.1", "highs/CMakeLists.txt",
     False),
    ("beers/bnb/BranchAndBoundDataCertify.cpp", "portions", "1.15.1",
     "highs/mip/HighsMipSolverData.cpp", True),
    ("beers/bnb/BranchAndBoundDataRoot.cpp", "portions", "1.15.1",
     "highs/mip/HighsMipSolverData.cpp", True),
    ("beers/bnb/TreeSearchDriver.cpp", "portions", "1.15.1",
     "highs/mip/HighsMipSolver.cpp", True),
    ("beers/check/TestCliquePartition.cpp", "portions", "1.15.1",
     "highs/mip/HighsCliqueTable.cpp", False),
    ("beers/check/TestCutDomainValidity.cpp", "portions", "1.16.0",
     "check/TestMipSolver.cpp", False),
    ("beers/check/TestPresolveWrongResults.cpp", "portions", "1.16.0",
     "check/TestMipSolver.cpp", False),
    ("beers/check/TestSearchStartIpx.cpp", "portions", "1.16.0",
     "check/TestCallbacks.cpp", False),
    ("beers/check/TestSparseGraphUtils.cpp", "whole", "1.16.1",
     "check/TestSparseGraphUtils.cpp", False),
    ("beers/check/TestSquareHessian.cpp", "portions", "1.15.1",
     "check/TestQpSolver.cpp", False),
    ("beers/check/UpstreamTestHelpers.cpp", "portions", "1.15.1",
     "check/TestRays.cpp", False),
    ("beers/lp_data/HighsSimplex.cpp", "portions", "1.15.1",
     "highs/lp_data/HighsSolution.cpp", False),
    ("beers/presolve/PresolveAggregator.cpp", "portions", "1.15.1",
     "highs/presolve/HPresolve.cpp", True),
    ("beers/presolve/PresolveColStuffing.cpp", "portions", "1.15.1",
     "highs/presolve/HPresolve.cpp", True),
    ("beers/presolve/PresolveDependent.cpp", "portions", "1.15.1",
     "highs/presolve/HPresolve.cpp", True),
    ("beers/presolve/PresolveDominatedCols.cpp", "portions", "1.15.1",
     "highs/presolve/HPresolve.cpp", True),
    ("beers/presolve/PresolveDualFixing.cpp", "portions", "1.15.1",
     "highs/presolve/HPresolve.cpp", True),
    ("beers/presolve/PresolveEnumeration.cpp", "portions", "1.15.1",
     "highs/presolve/HPresolve.cpp", True),
    ("beers/presolve/PresolveImpliedBounds.cpp", "portions", "1.15.1",
     "highs/presolve/HPresolve.cpp", True),
    ("beers/presolve/PresolveImpliedInts.cpp", "portions", "1.15.1",
     "highs/presolve/HPresolve.cpp", True),
    ("beers/presolve/PresolveMatrix.cpp", "portions", "1.15.1",
     "highs/presolve/HPresolve.cpp", True),
    ("beers/presolve/PresolveParallelRowsAndCols.cpp", "portions", "1.15.1",
     "highs/presolve/HPresolve.cpp", True),
    ("beers/presolve/PresolveProbing.cpp", "portions", "1.15.1",
     "highs/presolve/HPresolve.cpp", True),
    ("beers/presolve/PresolveRowColReductions.cpp", "portions", "1.15.1",
     "highs/presolve/HPresolve.cpp", True),
    ("beers/presolve/PresolveSparsify.cpp", "portions", "1.15.1",
     "highs/presolve/HPresolve.cpp", True),
    ("beers/presolve/PresolveStrengthenIneq.cpp", "portions", "1.15.1",
     "highs/presolve/HPresolve.cpp", True),
    ("beers/presolve/PresolveVarBounds.cpp", "portions", "1.15.1",
     "highs/presolve/HPresolve.cpp", True),
    ("cmake/cpp-highs.cmake", "portions", "1.15.1", "cmake/cpp-highs.cmake",
     False),
    ("cmake/set-version.cmake", "whole", "1.15.1", "cmake/set-version.cmake",
     False),
    ("version.rc.in", "portions", "1.15.1", "version.rc.in", False),
)

# HiGHS files outside the vendored block that Beers uses unmodified: they
# carry no Beers banner and no derivation line, and check wants each
# byte-identical to its HiGHS 1.15.1 file.  Each entry: the file, the
# HiGHS file, what uses it, and what the record says of its notices.
UNMODIFIED_FILES = (
    ("cmake/CheckAtomic.cmake", "cmake/CheckAtomic.cmake",
     "`include(CheckAtomic)` in `beers/CMakeLists.txt`, a build script that "
     "is not installed", "HiGHS's copy carries no notice of its own."),
)


def comment_marker(path):
    """The line comment of path's language: "#" for CMake, Python, shell
    and the pkg-config template, "//" for C, C++ and the resource
    template."""
    base = posixpath.basename(path)
    if base == "CMakeLists.txt" or base.endswith(
            (".cmake", ".cmake.in", ".py", ".sh", ".pc.in")):
        return "#"
    return "//"


def derived_head(path, derivation, box):
    """The opening lines of the derived file path: the Beers banner, a blank
    comment line, the derivation line, HiGHS's notice and, with box, the
    HiGHS banner."""
    lines = BANNER + ("//", derivation) + HIGHS_NOTICE
    marker = comment_marker(path)
    if marker != "//":
        lines = tuple(marker + ln[2:] for ln in lines)
    return lines + (HIGHS_BOX if box else ())


# A derivation line in any file, in any comment form and any case: check
# wants one, the one of the notice, in each derived file and none anywhere
# else.
DERIVATION_RE = re.compile(
    r"^[ \t]*(?://+|#+|/\*+|\*+)[ \t]*(?:portions[ \t]+)?derived[ \t]+from"
    r"[ \t]+highs\b", re.M | re.I)
# The releases a DERIVED_FILES entry may name, with the tag that holds it.
RELEASE_TAGS = {F_RELEASE: BASE_TAG, PORT_TAG[1:]: PORT_TAG,
                "1.16.1": "v1.16.1"}
DERIVATION_SCAN_EXT = (".c", ".cc", ".cpp", ".h", ".hh", ".hpp", ".py",
                       ".sh", ".cmake", ".in")


def head_finding(root, path, want):
    """None when path opens with the lines of want, else what differs."""
    if not os.path.isfile(os.path.join(root, path)):
        return "%s: a derived file that does not exist" % path
    have = read_bytes(root, path).decode("utf-8", "replace").split("\n")
    # A script's "#!" line stays at line 1, above the notice.
    start = 1 if have[0].startswith("#!") else 0
    for i, w in enumerate(want):
        h = have[start + i] if start + i < len(have) else None
        if h != w:
            return ("%s: line %d of its licence notice is %r, want %r"
                    % (path, start + i + 1, h, w))
    return None


def release_has(root, release, path, base):
    """Whether HiGHS release holds path: True or False, None when its files
    are not available (no --upstream tree or tag for 1.15.1, no v1.16.0
    tag for 1.16.0; the path then goes unchecked, as manifest and the
    patch records go unchecked without their tags)."""
    if release == F_RELEASE:
        return None if base is None else base.has(path)
    tag = RELEASE_TAGS.get(release)
    if tag is None or not run_git(root, "rev-parse", "-q", "--verify",
                                  "refs/tags/" + tag, check=False).strip():
        return None
    return bool(run_git(root, "ls-tree", "--name-only", tag, "--", path,
                        check=False).strip())


def release_blob(root, release, path):
    """(True, the blob id of path in the release's tag, None when the tag
    lacks it), or (False, None) when the tag is not there."""
    tag = RELEASE_TAGS.get(release)
    if tag is None or not run_git(root, "rev-parse", "-q", "--verify",
                                  "refs/tags/" + tag, check=False).strip():
        return False, None
    return True, tag_blob(root, tag, path)


def later_release_findings(root, rows, srcs):
    """The rows of LATER_RELEASE_FILES: class A with the release and the
    blob id the table names, and the file passes later_release_problem."""
    out = []
    n = 0
    for r in rows:
        want = LATER_RELEASE_FILES.get(r.source)
        if r.source not in srcs or (want is None and r.release is None):
            continue
        if want is None or r.klass != "A" or (r.release, r.blob) != want:
            out.append("%s: the manifest row disagrees with "
                       "LATER_RELEASE_FILES; run the manifest command"
                       % r.source)
            continue
        problem = later_release_problem(root, r.source, current_path(root, r),
                                        *want)
        if problem:
            out.append(problem)
            continue
        n += 1
    print("check: %d files of later releases verified" % n)
    return out


def provenance_findings(root, rows, done, base=None):
    """The notices of the derived files: an F file at its destination
    opens with derived_head for DERIVED, HiGHS 1.15.1 and its manifest
    upstream path, with the HiGHS banner; a file of DERIVED_FILES with
    derived_head for its entry; and no other file has a derivation line."""
    out = []
    if "beers" not in done:
        return out
    marked = set()
    for r in rows:
        marked.add(r.destination)
        f = head_finding(root, r.destination, derived_head(
            r.destination, DERIVED % (F_RELEASE, r.upstream), True))
        if f:
            out.append(f)
    for path, kind, release, upstream, box in DERIVED_FILES:
        marked.add(path)
        line = (DERIVED if kind == "whole" else PORTIONS) % (release,
                                                             upstream)
        f = head_finding(root, path, derived_head(path, line, box))
        if f:
            out.append(f)
        if release not in RELEASE_TAGS:
            out.append("%s: DERIVED_FILES names HiGHS %s; the releases are "
                       "%s" % (path, release, ", ".join(sorted(RELEASE_TAGS))))
        elif release_has(root, release, upstream, base) is False:
            out.append("%s: DERIVED_FILES names %s, which is not a file of "
                       "HiGHS %s" % (path, upstream, release))
    for path, upstream, _, _ in UNMODIFIED_FILES:
        marked.add(path)
        if not os.path.isfile(os.path.join(root, path)):
            out.append("%s: an unmodified HiGHS file that does not exist"
                       % path)
        elif base is not None and not (
                base.has(upstream) and base.same(upstream,
                                                 read_bytes(root, path))):
            out.append("%s differs from HiGHS %s %s but is listed in "
                       "UNMODIFIED_FILES" % (path, F_RELEASE, upstream))
    for p in tracked(root):
        if p.startswith(VENDOR + "/") or not (
                p.endswith(DERIVATION_SCAN_EXT)
                or posixpath.basename(p) == "CMakeLists.txt"):
            continue
        if not os.path.isfile(os.path.join(root, p)):
            continue
        n = len(DERIVATION_RE.findall(read_bytes(root, p).decode(
            "utf-8", "replace")))
        if p in marked and n > 1:
            out.append("%s has a derivation line besides the one of its "
                       "notice" % p)
        elif p not in marked and n:
            out.append("%s has a derivation line but is neither class F nor "
                       "in DERIVED_FILES" % p)
    return out


def cmd_check(root, args):
    failures = []
    try:
        pending = names_pending(root)
    except SplitError as e:
        pending = "the rename map does not fit the tree: %s" % e
    if pending:
        failures.append(pending)
    rows = read_manifest(root)
    dests = destinations(rows)
    srcs = sources_in_tree(root, dests)
    listed = {r.source for r in rows}
    for s in sorted(srcs - listed):
        failures.append("not in the manifest: %s" % s)
    for s in sorted(listed - srcs):
        failures.append("in the manifest but not in the tree: %s" % s)
    for r in rows:
        want = rule(r.source, dests)
        if want is None or want[0] != r.destination or want[1] != r.move \
                or (want[2] is not None and want[2] != r.klass):
            failures.append("manifest row disagrees with the rules: %s"
                            % r.source)
        elif r.klass in ("F", "N") and (
                r.destination.startswith(VENDOR + "/")
                or not r.destination.startswith("beers/")):
            failures.append("%s: an F or N file outside beers/: %s"
                            % (r.source, r.destination))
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
        if args.upstream is not None:
            raise
        if args.require_base:
            for f in failures:
                print("FAIL: " + f)
            print("check: skipped, the patch records need the v1.15.1 files "
                  "(%s)" % e)
            return 1 if failures else 77
        print("check: patch records not checked (%s)" % e)
    failures += later_release_findings(root, rows, srcs)
    patched = {PATCH_DIR + "/" + r.upstream + ".diff" for r in rows
               if r.klass == "P" and r.source in srcs}
    for p in sorted(present_files(root)):
        if p.startswith(PATCH_DIR + "/") and p not in patched:
            failures.append("patch record without a patched file: %s" % p)
    for r in rows:
        if r.klass == "H" and r.source in srcs and forwarding_target(
                root, read_bytes(root, r.destination)) is None:
            failures.append("%s is listed as a forwarding header but holds "
                            "more than one include of a beers/ header"
                            % r.destination)
    failures += forward_include_findings(
        root, {r.destination for r in rows
               if r.klass == "H" and r.source in srcs})
    failures += provenance_findings(
        root, [r for r in rows if r.klass == "F" and r.source in srcs], done,
        base)
    if base is not None:
        n = 0
        norm = Normalizer(root)
        base.prefetch([r.upstream for r in vendored_rows(rows)
                       if r.klass in ("R", "P")])
        for r in vendored_rows(rows):
            if r.source not in srcs:
                continue
            cur = current_path(root, r)
            data = read_bytes(root, cur)
            if r.klass == "V":
                if not base.same(r.upstream, data):
                    failures.append("%s differs from v1.15.1 but is listed "
                                    "as verbatim" % cur)
            elif r.klass == "R":
                if norm(cur, base.read(r.upstream)) != data:
                    failures.append("%s differs from v1.15.1 with the rename "
                                    "map applied but is listed as class R"
                                    % cur)
            elif r.klass == "P":
                ppath = PATCH_DIR + "/" + r.upstream + ".diff"
                if not os.path.exists(os.path.join(root, ppath)):
                    failures.append("no patch record %s" % ppath)
                    continue
                patch = read_bytes(root, ppath)
                if apply_patch(norm(cur, base.read(r.upstream)), patch) \
                        != data:
                    failures.append("%s does not match its patch record %s"
                                    % (cur, ppath))
                n += 1
            elif r.klass in ("A", "W") and r.release is None \
                    and base.has(r.source):
                failures.append("%s is listed as class %s but exists in "
                                "v1.15.1" % (cur, r.klass))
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


# ---------------------------------------------------------------- main

# ---------------------------------------------------------------- names

RENAME_MAP = "beers/tools/rename-map.tsv"
# Never rewritten by the names command: the provenance records and licence
# notices of the vendored block, the changelog, which records what was, the
# map, which names the old names on purpose, and the manifest, whose source
# column records where a file came from.  The map renames names Beers wrote;
# in a vendored file they stand only in the lines of its recorded patch, so
# the names command rewrites the vendored block too, and records regenerates
# the patches.
NAMES_SKIP_PREFIX = (PATCH_DIR + "/",)
# The tool itself is skipped too: its rule tables name source paths of
# upstream's layout and of the split as it was made, and its self-test
# carries its own fixtures.
NAMES_SKIP = {"CHANGELOG.md", RENAME_MAP, MANIFEST, VENDORED_MD, PORTS_MD,
              "beers/tools/standalone_split.py"} | {
    VENDOR + "/" + f for f in ("LICENSE.txt", "AUTHORS", "README.md",
                               "THIRD_PARTY_NOTICES.md", "Version.txt")}
NAMES_CODE_EXT = (".c", ".cc", ".cpp", ".h", ".hh", ".hpp", ".py")
NAMES_TEXT_EXT = NAMES_CODE_EXT + (
    ".md", ".txt", ".cmake", ".sh", ".yml", ".yaml", ".in", ".html", ".tsv",
    ".json", ".cfg", ".toml")
NAMES_TEXT_NAMES = {"CMakeLists.txt", ".gitignore"}


MAP_KINDS = ("file", "move", "fork", "dir", "include", "token")
# The end of a token: no identifier character follows, and no source
# suffix (or a brace list of them), which makes it a file name that the
# file rows rename.
SOURCE_SUFFIX = r"\.(?:h|hh|hpp|c|cc|cpp)\b|\.\{"
TOKEN_END = r"(?![A-Za-z0-9_])(?!" + SOURCE_SUFFIX + ")"
SOURCE_SUFFIX_RE = re.compile(SOURCE_SUFFIX)


# The branch whose applied rows count as settled (committed_tokens).
DEVELOP_REF = "origin/develop"
MERGE_HINT = (" (a row counts as applied once develop's map has it, or, in "
              "a merge, once no file names rewrites spells its old name on "
              "the branch's side and the other side lacks its new name; a "
              "stale origin/develop: git fetch)")


def merge_hits(text, new, python, skip):
    """Starts of the places where the name new stands in the code text, the
    spans of skip (comments, or literals) aside.  A file name does not count:
    new followed by a source suffix outside the code proper, in a string
    literal, a comment or an include line ("beers/bnb/New.h"); in code it is
    a member access (bar.h) and counts."""
    if new not in text:
        return []
    pat = re.compile(r"(?<![A-Za-z0-9_:])" + re.escape(new) +
                     r"(?![A-Za-z0-9_])")
    lits = None
    comments = []
    hits = []
    for m in pat.finditer(text):
        s = m.start()
        if any(a <= s < b for a, b in skip):
            continue
        if SOURCE_SUFFIX_RE.match(text, m.end()):
            if lits is None:
                lits = literal_spans(text, python, comments)
            line = text[text.rfind("\n", 0, s) + 1:s]
            if any(a <= s < b for a, b in lits + comments) or \
                    re.match(r"[ \t]*#[ \t]*include\b", line):
                continue
        hits.append(s)
    return hits
IDENT_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
QUALIFIED_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*(::[A-Za-z_][A-Za-z0-9_]*)*$")


def read_rename_map(root, missing_ok=False):
    """Rows (kind, old, new, flags) of beers/tools/rename-map.tsv.

    kind file:    old and new are paths in one directory; the file is
                  renamed (git mv) and every mention of its base name
                  follows, inside strings too (include lines are strings),
                  apart from a mention of an upstream path of the manifest
                  (highs/mip/X.cpp names the upstream file) and a mention
                  of a forwarding header: a path that ends in its upstream
                  path, and an include line that reaches it.  A
                  forwarding header's include of the renamed file follows,
                  whatever the row's scope.
    kind move:    old and new are paths in different directories; the file
                  moves (git mv), every include line that reaches it is
                  spelled with the new path from the repository root, and
                  every mention of the old path follows.
    kind fork:    old is a file of the vendored block's solver sources
                  (third_party/highs/highs/...), new a path below beers/;
                  the file moves as with a move row, and its upstream file
                  becomes one Beers owns: manifest makes its row an F row
                  at new (rule, MAP_FORKED), records drops its patch record,
                  and check wants the licence notice of a derived file
                  (derived_head).  Move, file and dir
                  rows stay outside the vendored block.
    kind dir:     old and new are directories; every file below old moves
                  to the same place below new, as a move row each, and
                  every mention of the old directory follows.
    kind include: old and new are spellings of an include line; the line
                  #include "old" (or <old>) becomes #include "new".
    kind token:   an identifier; replaced on word boundaries.  In C, C++ and
                  Python files only outside string and character literals,
                  unless flags holds "strings" (the log messages that name
                  a class).  All token rows apply in one pass, the longest
                  name first, so a name that is a prefix of another is
                  safe.  A new name may not be the old name of another row
                  (the next run would rename it again).
    A row with a "scope=DIR/" flag applies only to the files below DIR/,
    one with "outside=DIR/" only to the files outside it (a move or dir row
    moves its files in either case); no other flag exists.  The file rows
    apply first, then the include rows (an include row wins over the
    re-spelling of a move), then the move and dir rows, then the token rows.
    A file row's paths may name the place before or after the move and dir
    rows move its directory.

    Refused: unknown flags, a scope without its trailing slash, more than
    four columns, a value with blank space, a new name that is no
    identifier (beers::util::name counts as one), two rows of one kind with
    the same new value, and a row whose new value is another row's old
    value or lies below it (a chain: the next run would move it again).
    """
    path = os.path.join(root, RENAME_MAP)
    rows = []
    if missing_ok and not os.path.exists(path):
        return rows
    with open(path, encoding="utf-8") as f:
        for n, line in enumerate(f, 1):
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            where = "%s:%d" % (RENAME_MAP, n)
            if len(cols) < 3 or len(cols) > 4 or cols[0] not in MAP_KINDS \
                    or not cols[1] or not cols[2] or cols[1] == cols[2]:
                raise SplitError("%s: bad row" % where)
            for c in cols:
                if re.search(r"\s", c):
                    raise SplitError("%s: blank space in %r" % (where, c))
            flags = frozenset(cols[3].split(",")) if len(cols) > 3 and \
                cols[3] else frozenset()
            for fl in flags:
                if fl != "strings" and not re.match(
                        r"^(scope|outside)=[^,]+/$", fl):
                    raise SplitError("%s: unknown flag %r (strings, "
                                     "scope=DIR/, outside=DIR/)" % (where, fl))
            old, new = cols[1], cols[2]
            if cols[0] == "dir":
                old, new = old.rstrip("/"), new.rstrip("/")
            rows.append((cols[0], old, new, flags))
    seen = set()
    news = set()
    for kind, old, new, _ in rows:
        group = "path" if kind in ("file", "move", "fork", "dir") else kind
        if (group, old) in seen:
            raise SplitError("%s: two rows for %s" % (RENAME_MAP, old))
        seen.add((group, old))
        # Dir rows may merge two directories into one; two files that would
        # land on one path stop the names command.
        if kind != "dir" and (group, new) in news:
            raise SplitError("%s: two rows with the new value %s"
                             % (RENAME_MAP, new))
        news.add((group, new))
        if kind == "token" and not QUALIFIED_RE.match(new):
            raise SplitError("token row %s: the new name %r is no "
                             "identifier" % (old, new))
        if kind == "fork" and not (
                old.startswith(VENDOR + "/highs/")
                and new.startswith("beers/")):
            raise SplitError("fork row %s -> %s: a fork row takes a file of "
                             "%s/highs/ to beers/" % (old, new, VENDOR))
        if kind in ("file", "move", "fork", "dir"):
            for p in (old, new):
                if kind == "fork" and p == old:
                    pass
                elif p.startswith(VENDOR + "/") or p == VENDOR:
                    raise SplitError("%s row inside %s: %s" % (kind, VENDOR, p))
                if p.startswith("/") or ".." in p.split("/"):
                    raise SplitError("%s row with a relative path: %s"
                                     % (kind, p))
        if kind == "file" and posixpath.dirname(old) != posixpath.dirname(new):
            raise SplitError("file row leaves its directory: %s (a move row "
                             "moves a file across directories)" % old)
        if kind == "move" and posixpath.dirname(old) == posixpath.dirname(new):
            raise SplitError("move row inside one directory: %s (a file row "
                             "renames a file in place)" % old)
        if kind == "token" and not IDENT_RE.match(old):
            raise SplitError("token row is not an identifier: %s" % old)
    # Chains: the names command would rename a new value again on its next
    # run.
    olds = {old for kind, old, _, _ in rows if kind == "token"}
    incs = {old for kind, old, _, _ in rows if kind == "include"}
    moved = [old for kind, old, _, _ in rows
             if kind in ("move", "fork", "dir")]
    for kind, old, new, _ in rows:
        if kind == "token" and new in olds:
            raise SplitError("token row %s -> %s: %s is the old name of "
                             "another row" % (old, new, new))
        if kind == "include" and new in incs:
            raise SplitError("include row %s -> %s: %s is the old spelling "
                             "of another row" % (old, new, new))
        if kind in ("move", "fork", "dir"):
            for o in moved:
                if new == o or new.startswith(o + "/"):
                    raise SplitError("%s row %s -> %s: %s is or lies below "
                                     "the old path %s of a move or dir row"
                                     % (kind, old, new, new, o))
        if kind == "file" and new in moved:
            raise SplitError("file row %s -> %s: %s is the old path of a "
                             "move row" % (old, new, new))
    return rows


def is_names_target(p):
    if p in NAMES_SKIP or p.startswith(NAMES_SKIP_PREFIX):
        return False
    return posixpath.basename(p) in NAMES_TEXT_NAMES or p.endswith(NAMES_TEXT_EXT)


def names_targets(root):
    return [p for p in tracked(root) if is_names_target(p)]


def literal_spans(text, python, comments=None):
    """Spans (start, end) of string and character literals; the spans of
    the comments go to the list comments when one is given."""
    spans = []
    if comments is None:
        comments = []
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if python and c == "#":
            j = text.find("\n", i)
            comments.append((i, n if j < 0 else j))
            i = n if j < 0 else j
            continue
        if not python and text.startswith("//", i):
            j = text.find("\n", i)
            comments.append((i, n if j < 0 else j))
            i = n if j < 0 else j
            continue
        if not python and text.startswith("/*", i):
            j = text.find("*/", i + 2)
            comments.append((i, n if j < 0 else j + 2))
            i = n if j < 0 else j + 2
            continue
        if not python and c == "R" and text.startswith('R"', i) and (
                i == 0 or not (text[i - 1].isalnum() or text[i - 1] == "_")):
            m = re.match(r'R"([^(\s]{0,16})\(', text[i:])
            if m:
                close = ")" + m.group(1) + '"'
                j = text.find(close, i + m.end())
                j = n if j < 0 else j + len(close)
                spans.append((i, j))
                i = j
                continue
        if c in "\"'":
            if not python and c == "'" and i > 0 and text[i - 1].isalnum():
                # A digit separator inside a number (1'000), or the prefix
                # of a character literal (L'x', u8'x').
                k = i
                while k > 0 and (text[k - 1].isalnum() or text[k - 1] in "_'."):
                    k -= 1
                if text[k].isdigit():
                    i += 1
                    continue
            q = c
            if python and text.startswith(q * 3, i):
                q = q * 3
            j = i + len(q)
            while j < n:
                if text[j] == "\\":
                    j += 2
                    continue
                if text.startswith(q, j):
                    j += len(q)
                    break
                if len(q) == 1 and text[j] == "\n":
                    break
                j += 1
            k = i
            while k > 0 and text[k - 1].isalpha():
                k -= 1
            if python and "f" in text[k:i].lower():
                # The fields of an f-string are code.
                spans.extend(fstring_spans(text, i, j))
            else:
                spans.append((i, j))
            i = j
            continue
        i += 1
    return spans


def fstring_spans(text, start, end):
    """The literal parts of the f-string text[start:end], without the
    fields in single braces."""
    out, s, k = [], start, start
    while k < end:
        if text.startswith("{{", k) or text.startswith("}}", k):
            k += 2
            continue
        if text[k] == "{":
            out.append((s, k + 1))
            depth = 1
            k += 1
            while k < end and depth:
                depth += {"{": 1, "}": -1}.get(text[k], 0)
                k += 1
            s = k - 1
            continue
        k += 1
    out.append((s, end))
    return out


def replace_outside(text, pattern, repl, spans):
    out = []
    last = 0
    k = 0
    for m in pattern.finditer(text):
        s = m.start()
        while k < len(spans) and spans[k][1] <= s:
            k += 1
        if k < len(spans) and spans[k][0] <= s < spans[k][1]:
            continue
        out.append(text[last:s])
        out.append(repl)
        last = m.end()
    out.append(text[last:])
    return "".join(out)


def in_scope(path, flags):
    for f in flags:
        if f.startswith("scope=") and not path.startswith(f[6:]):
            return False
        if f.startswith("outside=") and path.startswith(f[8:]):
            return False
    return True


SOURCES_CMAKE = "cmake/sources.cmake"


def include_roots(root):
    """The library's include roots, in search order: those of
    cmake/sources.cmake, then those of upstream's layout and the split's
    (INCLUDE_ROOTS) that it does not name."""
    roots = []
    path = os.path.join(root, SOURCES_CMAKE)
    if os.path.exists(path):
        with open(path) as f:
            text = f.read()
        m = re.search(r"set\(include_dirs\n(.*?)\)\n", text, re.S)
        for line in (m.group(1) if m else "").splitlines():
            r = re.search(r"\$\{PROJECT_SOURCE_DIR\}/?([^>]*)>", line)
            if r:
                roots.append(r.group(1).rstrip("/"))
    for r in INCLUDE_ROOTS:
        if r not in roots:
            roots.append(r)
    return roots


def resolve_in(files, roots, cur, quote, inc):
    """The file of the set an include reaches, or None."""
    bases = ([posixpath.dirname(cur)] if quote == '"' else []) + list(roots)
    for b in bases:
        p = posixpath.normpath(posixpath.join(b, inc))
        if not p.startswith("../") and p in files:
            return p
    return None


INCLUDE_LINE_RE = re.compile(r'^([ \t]*#[ \t]*include[ \t]*)(["<])([^">\n]+)([">])',
                             re.M)
PATH_CHARS = r"A-Za-z0-9_.\-"


class RenameMap:
    """The rows of the rename map, with the file moves they make in a tree.

    files is the set of files of the tree (tracked or present), roots its
    include roots.  The moves are those still to be made in that tree; the
    spellings are what an include line of a moved file looked like before
    its move, for the lines a rewrite meets after the move (a branch merged
    later, the v1.15.1 text of a vendored file, a patch)."""

    def __init__(self, rows, files=(), roots=(), origins=None, forward=None):
        """origins maps the path of a file the manifest places (F and N) to
        the path it had when the split was made; forward maps a forwarding
        header (class H) to the Beers header it includes."""
        self.rows = rows
        self.files = set(files)
        self.roots = list(roots)
        self.used = None
        self.tokens = [(o, n, f) for k, o, n, f in rows if k == "token"]
        self.token_of = {o: (n, f) for o, n, f in self.tokens}
        self.includes = {o: (n, f) for k, o, n, f in rows if k == "include"}
        self.file_rows = [(o, n, f) for k, o, n, f in rows if k == "file"]
        moved = [(o, n, f) for k, o, n, f in rows if k in ("move", "fork")]
        dirs = sorted([(o, n, f) for k, o, n, f in rows if k == "dir"],
                      key=lambda r: -len(r[0]))
        self.exact = {o: (n, f) for o, n, f in moved}
        self.dirs = dirs
        # A file row names its paths before or after the move and dir rows
        # move its directory; either way it ends at the relocated new path.
        self.file_exact = {}
        for o, n, f in self.file_rows:
            for p in (o, self.relocate(o)):
                self.file_exact[p] = (self.relocate(n), f)
        # The moves still to be made: old path -> (new path, flags).
        self.moves = {}
        for p in sorted(self.files):
            hit = self.map_entry(p)
            if hit is not None and hit[0] != p:
                self.moves[p] = hit
        self.post = {self.moves[p][0] if p in self.moves else p
                     for p in self.files}
        # A forwarding header counts when its Beers header exists, now or
        # after the pending moves (headers made before the move), or when a
        # row has renamed it already (the forwarding header still to be
        # rewritten).
        self.forward = {p: t for p, t in (forward or {}).items()
                        if t in self.files or t in self.post or
                        self.map_path(t) in self.files}
        # Old path -> (new path, flags) of every file a move or dir row
        # moves or has moved, for the spellings of lines met after the move
        # (file rows keep the directory; their base names are text).  After
        # a dir row ran, a file below its new directory counts as moved by
        # it only when it came from its old directory: the manifest knows
        # where its files came from; any other file below the new directory
        # counts when no manifest file came from the old one.
        origins = dict(origins or {})
        self.origins = origins
        owned = {posixpath.dirname(o) for o in origins.values()}
        # A move row's file that a file row renames after the move lands at
        # the file row's new path.
        self.spelled = {o: (self.file_exact[n][0] if n in self.file_exact
                            else n, f) for o, n, f in moved}
        for o, n, f in dirs:
            for p in sorted(self.post):
                if not p.startswith(n + "/"):
                    continue
                origin = origins.get(p)
                if origin is not None:
                    if origin.startswith(o + "/"):
                        self.spelled.setdefault(origin, (p, f))
                elif not any(d == o or d.startswith(o + "/") for d in owned):
                    self.spelled.setdefault(o + p[len(n):], (p, f))
        for p, nf in self.moves.items():
            if p not in self.file_exact:
                self.spelled.setdefault(p, nf)
        # A line whose base name a file row renamed before it was re-spelled
        # (the file rows apply first) names the old directory and the new
        # base name.
        for o, nf in list(self.spelled.items()):
            alias = posixpath.join(posixpath.dirname(o),
                                   posixpath.basename(nf[0]))
            if alias != o:
                self.spelled.setdefault(alias, nf)
        self.moved_to = {}
        for nf in self.spelled.values():
            self.moved_to.setdefault(nf[0], nf[1])
        # The old paths of the move and dir rows as text, one pattern, the
        # longest first.
        self.path_new = {o: (n, f) for o, n, f in moved + dirs}
        texts = sorted(self.path_new, key=lambda s: (-len(s), s))
        self.path_re = None
        if texts:
            self.path_re = re.compile(
                r"(?<![%s])(?:%s)(?![A-Za-z0-9_\-])(?!\.[A-Za-z0-9])" % (
                    PATH_CHARS, "|".join(re.escape(t) for t in texts)))
        self._token_res = {}
        # The upstream paths of the manifest (its upstream column, the
        # v1.15.1 path of a file): a file row keeps the base name inside a
        # mention of one of them, which names the upstream file, not the
        # Beers file.
        self.upstream = set()
        # The old names of the token rows that count as applied
        # (committed_tokens): the merge checks skip them.
        self.established = set()

    def kept_spans(self, path, src, text, base):
        """Spans of the base name that a file row keeps: inside the mentions
        of upstream paths, inside a path that ends in the upstream path of a
        forwarding header (third_party/highs/highs/lp_data/X.h, the installed
        include/highs/lp_data/X.h), and in the include lines that reach a
        forwarding header, which name the upstream file and not the Beers
        file."""
        spans = []
        if self.upstream:
            pat = re.compile(r"(?<![A-Za-z0-9_./\-])((?:[A-Za-z0-9_\-]+/)+)(" +
                             re.escape(base) + r")(?![A-Za-z0-9_])")
            spans += [(m.start(2), m.end(2)) for m in pat.finditer(text)
                      if m.group(1) + m.group(2) in self.upstream]
        fwd = [p[len(VENDOR) + 1:] for p in self.forward
               if posixpath.basename(p) == base]
        if fwd:
            pat = re.compile(r"(?<![A-Za-z0-9_./\-])((?:[A-Za-z0-9_.\-]*/)+)(" +
                             re.escape(base) + r")(?![A-Za-z0-9_])")
            spans += [(m.start(2), m.end(2)) for m in pat.finditer(text)
                      if any(m.group(1) + m.group(2) == p or
                             (m.group(1) + m.group(2)).endswith("/" + p)
                             for p in fwd)]
            if path.endswith(CXX_SUFFIXES):
                for m in INCLUDE_LINE_RE.finditer(text):
                    if posixpath.basename(m.group(3)) == base and resolve_in(
                            self.files, self.roots, src, m.group(2),
                            m.group(3)) in self.forward:
                        spans.append((m.start(3), m.end(3)))
        return sorted(spans)

    def relocate(self, p):
        """p moved by the move and dir rows (not the file rows)."""
        if p in self.exact:
            return self.exact[p][0]
        for o, n, _ in self.dirs:
            if p.startswith(o + "/"):
                return n + p[len(o):]
        return p

    def map_entry(self, p):
        if p in self.file_exact:
            return self.file_exact[p]
        if p in self.exact:
            return self.exact[p]
        for o, n, f in self.dirs:
            if p.startswith(o + "/"):
                return n + p[len(o):], f
        return None

    def map_path(self, p):
        hit = self.map_entry(p)
        return p if hit is None else hit[0]

    def has_path_rows(self):
        return bool(self.path_re is not None or self.moves)

    # -- include lines
    def respell(self, path, src, quote, inc):
        """The new spelling of an include line of the file at path (src
        before its move), or None to keep it."""
        pre = resolve_in(self.files, self.roots, src, quote, inc)
        if pre is not None and pre in self.forward:
            # A forwarding header stands for the header it includes: a line
            # that reaches it is re-spelled when a row moved that header
            # and the row's scope holds the file.
            target = self.forward[pre]
            flags = self.moved_to.get(target)
            if flags is None or not in_scope(path, flags) or \
                    (path, pre) in FORWARD_INCLUDE_ALLOWLIST:
                return None
            return target
        if pre is not None and pre in self.moves:
            new, flags = self.moves[pre]
            return new if in_scope(path, flags) else None
        if pre is None and not inc.startswith("/") and \
                ".." not in inc.split("/") and \
                resolve_in(self.post, self.roots, path, quote, inc) is None:
            hits = {nf for o, nf in self.spelled.items()
                    if o == inc or o.endswith("/" + inc)}
            if len(hits) == 1:
                new, flags = hits.pop()
                return new if in_scope(path, flags) else None
            return None
        if pre is not None and src != path and quote == '"':
            # A relative spelling of the moved file itself.
            want = self.moves[pre][0] if pre in self.moves else pre
            if resolve_in(self.post, self.roots, path, quote, inc) != want:
                return want
        return None

    def rewrite_includes(self, path, src, text):
        def sub(m):
            new = self.respell(path, src, m.group(2), m.group(3))
            if new is None or new == m.group(3):
                return m.group(0)
            return m.group(1) + m.group(2) + new + m.group(4)
        return INCLUDE_LINE_RE.sub(sub, text)

    def rewrite_include_rows(self, path, text):
        def sub(m):
            hit = self.includes.get(m.group(3))
            if hit is None or not in_scope(path, hit[1]):
                return m.group(0)
            return m.group(1) + m.group(2) + hit[0] + m.group(4)
        return INCLUDE_LINE_RE.sub(sub, text)

    def rewrite_paths(self, path, text):
        def sub(m):
            new, flags = self.path_new[m.group(0)]
            return new if in_scope(path, flags) else m.group(0)
        return self.path_re.sub(sub, text)

    # -- tokens
    def token_re(self, names):
        key = tuple(names)
        if key not in self._token_res:
            self._token_res[key] = re.compile(
                r"(?<![A-Za-z0-9_])(?:" + "|".join(re.escape(t) for t in key) +
                r")" + TOKEN_END)
        return self._token_res[key]

    def rewrite_tokens(self, path, text, code, python):
        # A plain substring test first: most rows name nothing in most
        # files, and it is far cheaper than the pattern.
        names = sorted((o for o, _, f in self.tokens
                        if o in text and in_scope(path, f)),
                       key=lambda s: (-len(s), s))
        if not names:
            return text
        pat = self.token_re(names)
        spans = None
        out, last, k = [], 0, 0
        used = set()
        for m in pat.finditer(text):
            new, flags = self.token_of[m.group(0)]
            if code and "strings" not in flags:
                if spans is None:
                    spans = literal_spans(text, python)
                s = m.start()
                while k < len(spans) and spans[k][1] <= s:
                    k += 1
                if k < len(spans) and spans[k][0] <= s < spans[k][1]:
                    continue
            used.add(m.group(0))
            if self.used is not None:
                self.used.add(m.group(0))
            out.append(text[last:m.start()])
            out.append(new)
            last = m.end()
        out.append(text[last:])
        # Only code can merge two names; a row that counts as applied
        # (committed_tokens) is carried over: a merge brings in lines that
        # spell its old name.
        for old in sorted(used) if code else ():
            new, flags = self.token_of[old]
            if old in self.established or new not in text:
                continue
            sp = literal_spans(text, python) \
                if "strings" not in flags else []
            if merge_hits(text, new, python, sp):
                raise SplitError(
                    "%s: the token row %s -> %s renames a name in a file "
                    "that has %s already; the two names would merge%s"
                    % (path, old, new, new, MERGE_HINT))
        return "".join(out)


def rename_text(path, text, rmap, src=None):
    """The text of the file at path (at src before a move) with the rename
    map applied."""
    src = src or path
    code = path.endswith(NAMES_CODE_EXT)
    python = path.endswith(".py")
    for old, new, flags in rmap.file_rows:
        # A forwarding header follows the Beers header it includes, whatever
        # the row's scope.
        if not in_scope(path, flags) and \
                rmap.forward.get(path) not in (old, rmap.relocate(old)):
            continue
        a, b = posixpath.basename(old), posixpath.basename(new)
        if a not in text:
            continue
        pat = re.compile(r"(?<![A-Za-z0-9_.])" + re.escape(a) +
                         r"(?![A-Za-z0-9_])")
        text = replace_outside(text, pat, b,
                               rmap.kept_spans(path, src, text, a))
    if rmap.includes and "include" in text:
        text = rmap.rewrite_include_rows(path, text)
    if rmap.has_path_rows():
        if path.endswith(CXX_SUFFIXES) and "include" in text:
            text = rmap.rewrite_includes(path, src, text)
        if rmap.path_re is not None:
            text = rmap.rewrite_paths(path, text)
    return rmap.rewrite_tokens(path, text, code, python)


def fork_sources(root):
    """MAP_FORKED of the rename map of root: the source in upstream's layout
    of each fork row's file -> where the row puts it (a file row that
    renames it there gives the name)."""
    rows = read_rename_map(root, missing_ok=True)
    renamed = {o: n for k, o, n, _ in rows if k == "file"}
    return {old[len(VENDOR) + 1:]: renamed.get(new, new)
            for kind, old, new, _ in rows if kind == "fork"}


def load_rename_map(root, files=None, missing_ok=False):
    rows = read_rename_map(root, missing_ok)
    if files is None:
        files = set(tracked(root))
    origins = {}
    manifest = read_manifest(root, missing_ok=True)
    for r in manifest:
        if r.klass in ("F", "N"):
            origins[r.destination] = rule(r.source)[0]
    forward = {}
    for p in files:
        if forwarding_source(p) and os.path.isfile(os.path.join(root, p)):
            target = forwarding_target(root, read_bytes(root, p),
                                       exists=False)
            if target is not None:
                forward[p] = target
    rmap = RenameMap(rows, files, include_roots(root), origins, forward)
    rmap.upstream = {r.upstream for r in manifest if r.upstream != "-"}
    rmap.established = committed_tokens(root)
    return rmap


def committed_tokens(root):
    """The old names of the token rows that count as applied, which the merge
    checks skip:
      * the rows of the rename map at the merge base of HEAD and
        origin/develop: develop has applied them;
      * while a merge is open (MERGE_HEAD) or committed (HEAD has a second
        parent): the rows of the committed map on the branch's side (HEAD,
        or HEAD^1 once committed) that no file the names command rewrites
        spells by their old name there, and whose new name the other side
        (MERGE_HEAD or HEAD^2) has in no code.  The branch has applied them
        in its own commits, and names carries over the old name that the
        other side's lines bring in.  The other side cannot know the
        branch's new name, so a new name there is another thing, and the
        row stays checked;
      * in such a merge with a side that is part of origin/develop, the
        rows that both sides' committed maps hold alike (old name, new name
        and flags): develop has applied the same rename.
    Every other row is checked.  Without origin/develop (a shallow clone)
    only the second kind can count."""
    out = set()
    base = git_out(root, "merge-base", "HEAD", DEVELOP_REF).strip()
    if base:
        out |= token_rows_at(root, base).keys()
    if git_out(root, "rev-parse", "-q", "--verify", "MERGE_HEAD").strip():
        side, other = "HEAD", "MERGE_HEAD"
    elif git_out(root, "rev-parse", "-q", "--verify", "HEAD^2").strip():
        side, other = "HEAD^1", "HEAD^2"
    else:
        return out
    rows = {o: nf for o, nf in token_rows_at(root, side).items()
            if o not in out}
    # The other side is part of develop and holds the same row (two
    # branches carrying one rename, develop first): it is settled, as it is
    # once the merge is committed and develop's map is at the merge base.
    same = set()
    if run_git_ok(root, "merge-base", "--is-ancestor", other, DEVELOP_REF):
        theirs = token_rows_at(root, other)
        same = {o for o, nf in rows.items() if theirs.get(o) == nf}
    out |= same
    rows = {o: nf for o, nf in rows.items() if o not in same}
    applied = set(rows) - spelled_at(
        root, side, {o: nf[1] for o, nf in rows.items()})
    news = {rows[o][0]: rows[o][1] for o in applied}
    present = new_names_at(root, other, news)
    out |= {o for o in applied if rows[o][0] not in present}
    return out


def run_git_ok(root, *args):
    """Whether a git command exits with 0 (false when git fails or a name
    such as origin/develop cannot be resolved)."""
    p = subprocess.run(["git", "-C", root] + list(GIT_PINNED) + list(args),
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    return p.returncode == 0


def git_out(root, *args):
    """The standard output of a git command whose failure means "no
    answer" (an empty string)."""
    return run_git(root, *args, check=False)


def git_blob(root, commit, path):
    """The text of a file at a commit, or "" when it has none."""
    p = subprocess.run(["git", "-C", root] + list(GIT_PINNED) +
                       ["cat-file", "blob", commit + ":" + path],
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    return p.stdout.decode(errors="replace") if p.returncode == 0 else ""


def git_grep_files(root, commit, names):
    """The paths of the files at the commit that hold one of the names as a
    word, or None when git grep fails (exit code above 1)."""
    args = ["grep", "--no-color", "-l", "-z", "-w", "-F"]
    for n in sorted(names):
        args += ["-e", n]
    p = subprocess.run(["git", "-C", root] + list(GIT_PINNED) + args +
                       [commit, "--"], stdout=subprocess.PIPE,
                       stderr=subprocess.PIPE)
    if p.returncode == 1:
        return []
    if p.returncode != 0:
        return None
    prefix = commit + ":"
    return [f[len(prefix):] if f.startswith(prefix) else f
            for f in p.stdout.decode(errors="replace").split("\0") if f]


def token_rows_at(root, commit):
    """old name -> (new name, flags) of the token rows of the rename map at a
    commit; empty when the commit or the map is unknown."""
    rows = {}
    for line in git_blob(root, commit, RENAME_MAP).splitlines():
        cols = line.split("\t")
        if len(cols) >= 3 and cols[0] == "token":
            rows[cols[1]] = (cols[2], frozenset(cols[3].split(","))
                             if len(cols) > 3 and cols[3] else frozenset())
    return rows


def spelled_at(root, commit, rows):
    """The old names of the rows (old name -> flags) that a file the names
    command rewrites spells at the commit, where the row would rename them:
    in the row's scope, in a code file outside its literals unless the row
    has the strings flag.  When git grep fails, every row counts as
    spelled (it stays checked)."""
    if not rows:
        return set()
    paths = git_grep_files(root, commit, rows)
    if paths is None:
        return set(rows)
    found = set()
    for path in sorted(paths):
        if not is_names_target(path):
            continue
        text = git_blob(root, commit, path)
        code = path.endswith(NAMES_CODE_EXT)
        spans = None
        for old in sorted(set(rows) - found):
            flags = rows[old]
            if old not in text or not in_scope(path, flags):
                continue
            skip = []
            if code and "strings" not in flags:
                if spans is None:
                    spans = literal_spans(text, path.endswith(".py"))
                skip = spans
            pat = re.compile(r"(?<![A-Za-z0-9_])" + re.escape(old) +
                             TOKEN_END)
            k = 0
            for m in pat.finditer(text):
                while k < len(skip) and skip[k][1] <= m.start():
                    k += 1
                if k < len(skip) and skip[k][0] <= m.start() < skip[k][1]:
                    continue
                found.add(old)
                break
    return found


def new_names_at(root, commit, news):
    """The names of news (new name -> flags) that a code file at the commit
    has in the row's scope, comments aside (the test of the merge checks).
    When git grep fails, every name counts as present."""
    if not news:
        return set()
    paths = git_grep_files(root, commit, news)
    if paths is None:
        return set(news)
    found = set()
    for path in sorted(paths):
        if not is_names_target(path) or not path.endswith(NAMES_CODE_EXT):
            continue
        text = git_blob(root, commit, path)
        python = path.endswith(".py")
        comments = None
        for new in sorted(set(news) - found):
            if new not in text or not in_scope(path, news[new]):
                continue
            if comments is None:
                comments = []
                literal_spans(text, python, comments)
            if merge_hits(text, new, python, comments):
                found.add(new)
    return found


class Normalizer:
    """The rename map applied to the v1.15.1 text of a vendored file, as the
    names command applies it to the vendored file itself."""

    def __init__(self, root):
        self.rmap = load_rename_map(root, present_files(root), missing_ok=True)

    def __call__(self, path, data, rmap=None):
        if not is_names_target(path):
            return data
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError:
            return data
        new = rename_text(path, text, rmap or self.rmap)
        return data if new == text else new.encode("utf-8")

    def row_counts(self, items):
        """[(kind, old, new, number of files)] of the rows that change the
        texts of items, a list of (path, data)."""
        changed = [(p, d) for p, d in items if self(p, d) != d]
        out = []
        for row in self.rmap.rows:
            one = RenameMap([row], self.rmap.files, self.rmap.roots,
                            self.rmap.origins, self.rmap.forward)
            one.upstream = self.rmap.upstream
            one.established = self.rmap.established
            n = sum(1 for p, d in changed if self(p, d, one) != d)
            if n:
                out.append((row[0], row[1], row[2],
                            ",".join(sorted(row[3])) or "-", n))
        return out


def names_plan(root):
    """What the names command would do: (rename map, tracked files, moves
    old -> new, [(path, new text)], new manifest text or None).  Raises
    SplitError on a row that does not fit the tree."""
    have = set(tracked(root))
    rmap = load_rename_map(root, have)
    for kind, old, new, _ in rmap.rows:
        if kind in ("file", "move", "fork"):
            if kind == "file":
                # Through the move and dir rows: a file row may name the
                # place before or after its directory moved.
                olds = {old, rmap.relocate(old)}
                news = {new, rmap.relocate(new)}
            else:
                # A file row may rename the moved file after its move.
                olds, news = {old}, {new}
                if new in rmap.file_exact:
                    news.add(rmap.file_exact[new][0])
            if olds & have and news & have:
                raise SplitError("both %s and %s exist" % (old, new))
            if not olds & have and not news & have:
                raise SplitError("neither %s nor %s exists" % (old, new))
        elif kind == "dir":
            if not any(p.startswith(old + "/") or p.startswith(new + "/")
                       for p in have):
                raise SplitError("no file below %s or %s" % (old, new))
    moves = {p: nf[0] for p, nf in rmap.moves.items()}
    landing = {}
    for p, n in sorted(moves.items()):
        if n in have:
            raise SplitError("%s moves to %s, which exists" % (p, n))
        if n in landing:
            raise SplitError("%s and %s both move to %s" % (landing[n], p, n))
        landing[n] = p
    changed = []
    texts = {}
    rmap.used = set()
    for p in names_targets(root):
        data = read_bytes(root, p)
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError:
            continue
        texts[p] = text
        post = moves.get(p, p)
        new_text = rename_text(post, text, rmap, src=p)
        if new_text != text:
            changed.append((p, new_text))
    # A token row that still renames something may not bring in a name the
    # code of the tree has already (comments aside): the two names would
    # merge.  A row that counts as applied (committed_tokens: develop's, or
    # the branch's own applied in its commits) is skipped: a merge brings in
    # lines that spell its old name, and names carries them over.
    for old in sorted(rmap.used - rmap.established):
        new, flags = rmap.token_of[old]
        for p, text in sorted(texts.items()):
            if not p.endswith(NAMES_CODE_EXT) or new not in text or \
                    not in_scope(moves.get(p, p), flags):
                continue
            comments = []
            python = p.endswith(".py")
            literal_spans(text, python, comments)
            if merge_hits(text, new, python, comments):
                raise SplitError(
                    "the token row %s -> %s brings in a name that %s "
                    "has already; the two names would merge%s"
                    % (old, new, p, MERGE_HINT))
    manifest = None
    mpath = os.path.join(root, MANIFEST)
    if moves and os.path.exists(mpath):
        rows = read_manifest(root)
        hit = False
        for r in rows:
            if r.destination in moves:
                r.destination = moves[r.destination]
                hit = True
        if hit:
            manifest = manifest_text(rows)
    return rmap, have, moves, changed, manifest


def names_pending(root):
    """A line saying what the names command would still do, or None."""
    if not os.path.exists(os.path.join(root, RENAME_MAP)):
        return None
    _, _, moves, changed, manifest = names_plan(root)
    if not (moves or changed or manifest is not None):
        return None
    return ("the rename map is not applied (%d files to move, %d to "
            "rewrite); run the names command first" % (len(moves),
                                                       len(changed)))


def cmd_names(root, args):
    if args.apply_to:
        have = set(tracked(root))
        return cmd_apply_to(root, args, load_rename_map(root, have), have)
    rmap, have, moves, changed, manifest = names_plan(root)
    for old, new in sorted(moves.items()):
        print("move %s -> %s" % (old, new))
    for p, _ in changed:
        print("rewrite %s" % p)
    if manifest is not None:
        print("rewrite %s (destination column)" % MANIFEST)
    if args.check:
        return 1 if (moves or changed or manifest is not None) else 0
    for old, new in sorted(moves.items()):
        os.makedirs(os.path.dirname(os.path.join(root, new)), exist_ok=True)
        run_git(root, "mv", old, new)
    for p, new_text in changed:
        write_bytes(root, moves.get(p, p), new_text.encode("utf-8"))
    if manifest is not None:
        write_bytes(root, MANIFEST, manifest.encode())
    return 0


def rename_hunk(hunk, cur, src, rmap):
    """The lines of one hunk with the rename map applied: the old side and
    the new side are each renamed as one text, so a line inside a block
    comment or a raw string is read as such."""
    if cur is None:
        return hunk
    sides = {}
    for side, tags in (("old", " -"), ("new", " +")):
        text = "".join(ln[1:] for ln in hunk if ln[:1] in tags)
        sides[side] = rename_text(cur, text, rmap, src=src).splitlines(True)
    if [len(sides[s]) for s in sides] != [
            sum(1 for ln in hunk if ln[:1] in t) for t in (" -", " +")]:
        raise SplitError("%s: a rename changed the number of lines of a "
                         "hunk" % cur)
    out, i, j = [], 0, 0
    for ln in hunk:
        tag = ln[:1]
        if tag == " ":
            out.append(" " + sides["old"][i])
            i += 1
            j += 1
        elif tag == "-":
            out.append("-" + sides["old"][i])
            i += 1
        elif tag == "+":
            out.append("+" + sides["new"][j])
            j += 1
        else:
            out.append(ln)
    return out


DIFF_GIT_RE = re.compile(r"^diff --git a/(\S+) b/(\S+)$")
DIFF_FILE_RE = re.compile(r"^(---|\+\+\+) (a/|b/)?([^\t\n ]+)(.*)$")
DIFF_RENAME_RE = re.compile(r"^(rename|copy) (from|to) (\S+)$")


def cmd_apply_to(root, args, rmap, have):
    """The rename map applied to patch files: the paths of the file headers
    (a path of upstream's layout goes to its manifest destination first)
    and the lines of the hunks, as the names command rewrites the files."""
    to_dest = {r.source: r.destination
               for r in read_manifest(root, missing_ok=True)
               if r.op == "mv"}

    def place(p):
        if p not in have and p in to_dest:
            return to_dest[p]
        return p

    status = 0
    for patch in args.apply_to:
        with open(patch, "rb") as f:
            text = f.read().decode("utf-8")
        lines = text.splitlines(True)
        out = []
        cur = src = None
        old_left = new_left = 0
        hunk = []
        for ln in lines + [None]:
            if hunk and (ln is None or (old_left <= 0 and new_left <= 0)):
                out.extend(rename_hunk(hunk, cur, src, rmap))
                hunk = []
            if ln is None:
                break
            body = ln.rstrip("\n")
            nl = ln[len(body):]
            if old_left > 0 or new_left > 0:
                tag = body[:1]
                hunk.append(ln)
                if tag in (" ", "-"):
                    old_left -= 1
                if tag in (" ", "+"):
                    new_left -= 1
                continue
            m = HUNK.match(body)
            if m:
                old_left = int(m.group(2)) if m.group(2) is not None else 1
                new_left = int(m.group(4)) if m.group(4) is not None else 1
                out.append(ln)
                continue
            m = DIFF_GIT_RE.match(body)
            if m:
                a, b = place(m.group(1)), place(m.group(2))
                src, cur = b, rmap.map_path(b)
                out.append("diff --git a/%s b/%s%s" % (
                    rmap.map_path(a), cur, nl))
                continue
            m = DIFF_FILE_RE.match(body)
            if m and m.group(3) != "/dev/null":
                p = place(m.group(3))
                if m.group(1) == "+++" or cur is None:
                    src, cur = p, rmap.map_path(p)
                out.append("%s %s%s%s%s" % (m.group(1), m.group(2) or "",
                                            rmap.map_path(p), m.group(4), nl))
                continue
            m = DIFF_RENAME_RE.match(body)
            if m:
                out.append("%s %s %s%s" % (m.group(1), m.group(2),
                                           rmap.map_path(place(m.group(3))),
                                           nl))
                continue
            out.append(ln)
        new = "".join(out)
        if new != text:
            print("rewrite %s" % patch)
            status = 1 if args.check else status
            if not args.check:
                with open(patch, "wb") as f:
                    f.write(new.encode("utf-8"))
    return status



# ---------------------------------------------------------------- selftest

# The self-test's own rules and fixtures, under directory names (oldsub,
# newsub) that no row of the real map uses.
SELFTEST_RULES = {
    "FORKED_FILES": ("highs/oldsub/HighsThing.cpp", "highs/oldsub/HighsThing.h"),
    "MAP_FORKED": {},
    "NEW_FORKED": (),
    "BUILD_FILES": {},
    "BEERS_IN_VENDOR": {},
    "TOP_FILES": {},
    "UPSTREAM_NAME": {},
    "COPIES": {},
    "INCLUDE_ALLOWLIST": (),
    "FORWARD_INCLUDE_ALLOWLIST": (),
    "DERIVED_FILES": (),
    "UNMODIFIED_FILES": (),
    "LATER_RELEASE_FILES": {},
}

SELFTEST_UPSTREAM = {
    "highs/Highs.h": "class Highs {};\n",
    "highs/oldsub/HighsThing.h": "class HighsThing {};\n",
    "highs/oldsub/HighsThing.cpp": '#include "HighsThing.h"\n',
    "highs/oldsub/Same.h": "int same;\n",
    "highs/oldsub/Verb.h": '#include "oldsub/HighsThing.h"\nHighsThing* p;\n',
    "highs/oldsub/Vend.cpp": '#include "oldsub/HighsThing.h"\n'
                             'int f() { return 1; }\nHighsThingData d;\n',
    "cmake/Tool.cmake": "set(TOOL 1)\n",
}


def selftest_head(path, upstream):
    """The licence notice of a class F fixture, as text."""
    return "\n".join(derived_head(
        path, DERIVED % (F_RELEASE, upstream), True)) + "\n"


# The user configuration the self-test runs under (self_test).
SELFTEST_GITCONFIG = (
    "[color]\n\tui = always\n\tgrep = always\n\tdiff = always\n"
    "[grep]\n\tlineNumber = true\n\tcolumn = true\n\tfullName = true\n"
    "[core]\n\tquotePath = true\n\tpager = less -R\n"
    "[diff]\n\tnoprefix = true\n\tmnemonicPrefix = true\n"
    "\trenames = copies\n"
    "[status]\n\tshort = true\n\tbranch = true\n"
    "[log]\n\tdecorate = full\n\tshowSignature = false\n"
    "[pager]\n\tgrep = true\n"
    "[color \"grep\"]\n\tfilename = red\n")
SELFTEST_ENV = ("HOME", "XDG_CONFIG_HOME", "GIT_CONFIG_GLOBAL", "LANG",
                "LC_ALL", "LANGUAGE")

SELFTEST_TREE = {
    "cmake/sources.cmake":
        "set(include_dirs\n"
        "  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}>\n"
        "  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/third_party/highs/highs>\n"
        "  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/beers/forked>\n"
        "  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/beers/forked/oldsub>)\n"
        "set(sources\n"
        "    ../beers/forked/oldsub/HighsThing.cpp\n"
        "    ../beers/oldsub/Helper.cpp)\n",
    "beers/forked/oldsub/HighsThing.h":
        selftest_head("beers/forked/oldsub/HighsThing.h",
                      "highs/oldsub/HighsThing.h") +
        "class HighsThing {};\nclass HighsThingData {};\n",
    "beers/forked/oldsub/HighsThing.cpp":
        selftest_head("beers/forked/oldsub/HighsThing.cpp",
                      "highs/oldsub/HighsThing.cpp") +
        '#include "HighsThing.h"\n#include "beers/oldsub/Helper.h"\n',
    "beers/oldsub/Helper.h": "class Item;\n",
    "beers/oldsub/HighsAid.h": "",
    "beers/oldsub/Helper.cpp":
        '#include "beers/oldsub/Helper.h"\n#include "oldsub/HighsThing.h"\n'
        '#include "oldsub/Old.h"\n#include "beers/oldsub/HighsAid.h"\n'
        'const char* a = "HighsThing";\nconst char* b = "HighsThingLog";\n'
        "HighsThing* x; HighsThingData* y; HighsThingLog* w;\n",
    "beers/oldsub/Old.h": "",
    "beers/docs/notes.md":
        "See beers/forked/oldsub/HighsThing.h and beers/oldsub/Helper.h; "
        "`beers/oldsub` holds Helper.h.\n",
    "third_party/highs/highs/Highs.h": SELFTEST_UPSTREAM["highs/Highs.h"],
    "third_party/highs/highs/oldsub/Same.h":
        SELFTEST_UPSTREAM["highs/oldsub/Same.h"],
    "third_party/highs/highs/oldsub/Verb.h":
        SELFTEST_UPSTREAM["highs/oldsub/Verb.h"],
    "third_party/highs/highs/oldsub/Vend.cpp":
        '#include "oldsub/HighsThing.h"\nint f() { return 2; }\n'
        'HighsThingData d;\n',
    RENAME_MAP: "# kind\told\tnew\tflags\n",
}

# The file row names its file before the dir row moves its directory.
SELFTEST_ROWS = (
    "file\tbeers/oldsub/HighsAid.h\tbeers/oldsub/Aid.h\n"
    "move\tbeers/forked/oldsub/HighsThing.h\tbeers/newsub/HighsThing.h\n"
    "move\tbeers/forked/oldsub/HighsThing.cpp\tbeers/newsub/HighsThing.cpp\n"
    "dir\tbeers/oldsub\tbeers/newsub\n"
    "include\toldsub/Old.h\tbeers/newsub/New.h\n"
    "token\tHighsThing\tThing\n"
    "token\tHighsThingData\tThingData\n"
    "token\tHighsThingLog\tThingLog\tstrings\n")

# Fork rows of the wrong shape, refused with the fork row's own message.
SELFTEST_BAD_FORK_ROWS = (
    "fork\tbeers/oldsub/Helper.h\tbeers/b/Helper.h\n",
    "fork\tthird_party/highs/highs/oldsub/Same.h\tthird_party/highs/highs/b/Same.h\n",
    "fork\tthird_party/highs/check/X.h\tbeers/X.h\n",
)

SELFTEST_BAD_ROWS = (
    "file\tbeers/a/X.h\tbeers/b/X.h\n",
    "move\tbeers/a/X.h\tbeers/a/Y.h\n",
    "move\tthird_party/highs/highs/X.h\tbeers/X.h\n",
    "token\tA::B\tC\n",
    "token\tHighsThing\tOther\n",
    "token\tThing\tItem\n",
    "token\tFoo\tBar\tstrnigs\n",
    "token\tFoo\tBar\tscope=beers/oldsub\n",
    "token\tFoo\tBar\tscope=third_party/highs/highs/oldsub/Verb.h\n",
    "token\tFoo\tBar\tstrings\textra\n",
    "token\tFoo\tBar \n",
    "token\tFoo\tVariable Domain\n",
    "token\tFoo\t1Bar\n",
    "move\tbeers/a/X.h\tbeers/b/X.h \n",
    "token\tFoo\tThingData\n",
    "include\ta.h\tb.h\ninclude\tb.h\tc.h\n",
    "dir\tbeers/p\tbeers/q\ndir\tbeers/q\tbeers/r\n",
    "dir\tbeers/s\tbeers/s/t\n",
    "move\tbeers/a/X.h\tbeers/c/X.h\nmove\tbeers/b/X.h\tbeers/c/X.h\n",
    "file\tbeers/a/X.h\tbeers/a/Y.h\nmove\tbeers/a/Y.h\tbeers/b/Y.h\n",
)

SELFTEST_PATCH = (
    "diff --git a/highs/oldsub/HighsThing.cpp b/highs/oldsub/HighsThing.cpp\n"
    "--- a/highs/oldsub/HighsThing.cpp\n"
    "+++ b/highs/oldsub/HighsThing.cpp\n"
    "@@ -1,5 +1,5 @@\n"
    ' #include "oldsub/HighsThing.h"\n'
    " /*\n"
    '  "HighsThing"\n'
    "  */\n"
    "-HighsThing a;\n"
    "+HighsThingData a;\n"
    "diff --git a/beers/oldsub/Helper.h b/beers/oldsub/Helper.h\n"
    "--- a/beers/oldsub/Helper.h\n"
    "+++ b/beers/oldsub/Helper.h\n"
    "@@ -1 +1,2 @@\n"
    " class Item;\n"
    "+// see beers/forked/oldsub/HighsThing.h\n")

SELFTEST_PATCH_WANT = (
    "diff --git a/beers/newsub/HighsThing.cpp b/beers/newsub/HighsThing.cpp\n"
    "--- a/beers/newsub/HighsThing.cpp\n"
    "+++ b/beers/newsub/HighsThing.cpp\n"
    "@@ -1,5 +1,5 @@\n"
    ' #include "beers/newsub/HighsThing.h"\n'
    " /*\n"
    '  "Thing"\n'
    "  */\n"
    "-Thing a;\n"
    "+ThingData a;\n"
    "diff --git a/beers/newsub/Helper.h b/beers/newsub/Helper.h\n"
    "--- a/beers/newsub/Helper.h\n"
    "+++ b/beers/newsub/Helper.h\n"
    "@@ -1 +1,2 @@\n"
    " class Item;\n"
    "+// see beers/newsub/HighsThing.h\n")


def self_test_units(expect):
    """Checks of single functions, without a tree."""
    tok = RenameMap([("token", "HighsThing", "Thing", frozenset())])
    expect("NAMES_SKIP holds the tool",
           not is_names_target("beers/tools/standalone_split.py"))
    expect("a wide character literal is no digit separator",
           rename_text("a.cpp", "char c = L'\"'; HighsThing x;\n", tok) ==
           "char c = L'\"'; Thing x;\n")
    expect("a digit separator is no character literal",
           rename_text("a.cpp", "int n = 1'000; HighsThing x;\n", tok) ==
           "int n = 1'000; Thing x;\n")
    expect("the fields of a Python f-string are code",
           rename_text("a.py", 'f"{HighsThing} HighsThing {{HighsThing}}"\n',
                       tok) == 'f"{Thing} HighsThing {{HighsThing}}"\n')
    try:
        rename_text("a.cpp", "HighsThing a; Thing b;\n", tok)
        merged = False
    except SplitError:
        merged = True
    expect("a token row that would merge two names is refused", merged)
    expect("no refusal once the rename is done",
           rename_text("a.cpp", "Thing a; Thing b;\n", tok) ==
           "Thing a; Thing b;\n")
    fwd = "third_party/highs/highs/oldsub/X.h"
    rm = RenameMap([("move", "beers/forked/oldsub/X.h", "beers/newsub/X.h",
                     frozenset({"outside=third_party/"}))],
                   {fwd, "beers/newsub/X.h"},
                   ["", "third_party/highs/highs", "beers/forked"],
                   forward={fwd: "beers/newsub/X.h"})
    line = '#include "oldsub/X.h"\n'
    expect("an include caught by a forwarding header is re-spelled",
           rename_text("beers/a.cpp", line, rm) ==
           '#include "beers/newsub/X.h"\n')
    expect("outside=third_party/ keeps it in the vendored block",
           rename_text("third_party/highs/highs/a.cpp", line, rm) == line)
    rm = RenameMap([("dir", "beers/x", "beers/z", frozenset())],
                   {"beers/z/A.h", "beers/z/B.h"},
                   origins={"beers/z/A.h": "beers/forked/q/A.h"})
    expect("a dir row spells only the files it moved",
           "beers/x/A.h" not in rm.spelled and "beers/x/B.h" in rm.spelled)
    rm = RenameMap([("move", "beers/forked/q/HighsB.h", "beers/q/HighsB.h",
                     frozenset()),
                    ("file", "beers/q/HighsB.h", "beers/q/B.h", frozenset())],
                   {"beers/q/B.h"})
    expect("a moved file that a file row renames is spelled at its new name",
           rename_text("third_party/highs/highs/q/U.cpp",
                       '#include "q/HighsB.h"\n', rm) ==
           '#include "beers/q/B.h"\n')
    rm = RenameMap([("dir", "beers/forked/q", "beers/b", frozenset()),
                    ("file", "beers/b/HighsX.h", "beers/b/X.h", frozenset())],
                   {"beers/b/X.h"},
                   origins={"beers/b/X.h": "beers/forked/q/HighsX.h"})
    expect("an upstream include whose base a file row renamed finds the file",
           rename_text("third_party/highs/highs/q/U.cpp",
                       '#include "q/HighsX.h"\n', rm) ==
           '#include "beers/b/X.h"\n')
    rm = RenameMap([("token", "HighsA", "A", frozenset({"strings"}))])
    try:
        out = rename_text("beers/q/B.cpp",
                          '#include "beers/q/A.h"\nputs("HighsA");\n', rm)
    except SplitError:
        out = None
    expect("a file name is no name a strings token row merges with",
           out == '#include "beers/q/A.h"\nputs("A");\n')
    rm = RenameMap([("file", "beers/q/HighsA.cpp", "beers/q/A.cpp",
                     frozenset())], {"beers/q/HighsA.cpp"})
    rm.upstream = {"highs/q/HighsA.cpp"}
    expect("a file row keeps the base name of an upstream path",
           rename_text("beers/q/HighsA.cpp",
                       "// From highs/q/HighsA.cpp; see beers/q/HighsA.cpp, "
                       "HighsA.cpp and third_party/highs/highs/q/HighsA.cpp\n",
                       rm) ==
           "// From highs/q/HighsA.cpp; see beers/q/A.cpp, "
           "A.cpp and third_party/highs/highs/q/A.cpp\n")
    fwd = "third_party/highs/highs/q/HighsC.h"
    row = [("file", "beers/q/HighsC.h", "beers/q/C.h",
            frozenset({"outside=third_party/"}))]
    roots = ["", "third_party/highs/highs"]
    rm = RenameMap(row, {fwd, "beers/q/HighsC.h"}, roots,
                   forward={fwd: "beers/q/HighsC.h"})
    expect("a file row keeps the spellings of a forwarding header",
           rename_text("beers/q/U.cpp",
                       '#include "q/HighsC.h"\n#include "beers/q/HighsC.h"\n'
                       "// ../third_party/highs/highs/q/HighsC.h, "
                       "include/highs/q/HighsC.h, q/HighsC.h\n", rm) ==
           '#include "q/HighsC.h"\n#include "beers/q/C.h"\n'
           "// ../third_party/highs/highs/q/HighsC.h, "
           "include/highs/q/HighsC.h, q/C.h\n")
    line = '#include "beers/q/HighsC.h"\n'
    expect("a forwarding header follows its Beers header out of the scope",
           rename_text(fwd, line, rm) == '#include "beers/q/C.h"\n' and
           rename_text("third_party/highs/highs/q/U.cpp",
                       '#include "q/HighsC.h"\n', rm) ==
           '#include "q/HighsC.h"\n')
    rm = RenameMap(row, {fwd, "beers/q/C.h"}, roots,
                   forward={fwd: "beers/q/HighsC.h"})
    expect("a forwarding header follows a Beers header renamed already",
           rename_text(fwd, line, rm) == '#include "beers/q/C.h"\n')


def self_test():
    """Each row kind and command on a scratch tree with its own rules and
    an unpacked v1.15.1 stand-in; every expectation that fails is printed."""
    import contextlib
    import io
    import shutil
    import tempfile
    try:
        subprocess.run(["git", "--version"], stdout=subprocess.PIPE,
                       stderr=subprocess.PIPE, check=True)
    except (OSError, subprocess.CalledProcessError):
        print("selftest: skipped, no git")
        return 77
    saved = {k: globals()[k] for k in SELFTEST_RULES}
    globals().update(SELFTEST_RULES)
    tmp = tempfile.mkdtemp(prefix="beers-split-selftest-")
    fails = []
    n = [0]
    # Every expectation runs under a user configuration that changes the
    # text git prints (colour, line numbers, quoting, prefixes, pager,
    # translated messages): the tool pins what it reads.
    hostile = os.path.join(tmp, "home", ".gitconfig")
    write_bytes(tmp, "home/.gitconfig", SELFTEST_GITCONFIG.encode())
    saved_env = {k: os.environ.get(k) for k in SELFTEST_ENV}
    os.environ.update({"HOME": os.path.dirname(hostile),
                       "XDG_CONFIG_HOME": os.path.join(tmp, "home", "xdg"),
                       "GIT_CONFIG_GLOBAL": hostile, "LANG": "de_DE.UTF-8",
                       "LC_ALL": "de_DE.UTF-8", "LANGUAGE": "de"})

    def expect(what, ok):
        n[0] += 1
        if not ok:
            fails.append(what)

    def run(*argv):
        # An exception counts as exit 3 with its text, so that an
        # expectation fails by name and the later ones still run.
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            try:
                code = main(list(argv) + ["--root", root])
            except Exception as e:  # noqa: BLE001
                code = 3
                print("exception: %r" % e)
        return code, buf.getvalue()

    def text(p):
        full = os.path.join(root, p)
        return open(full).read() if os.path.exists(full) else None

    def put(p, t):
        write_bytes(root, p, t.encode())

    try:
        self_test_units(expect)
        root = os.path.join(tmp, "tree")
        up = os.path.join(tmp, "upstream")
        for p, t in SELFTEST_UPSTREAM.items():
            write_bytes(up, p, t.encode())
        for p, t in SELFTEST_TREE.items():
            put(p, t)
        run_git(root, "init", "-q")
        run_git(root, "add", ".")
        upa = ["--upstream", up]

        # The split as it is: manifest, records and check agree.
        code, out = run("manifest", *upa)
        expect("manifest of the scratch tree", code == 0 and
               "F 2, P 1, V 3" in out)
        expect("records of the scratch tree", run("records", *upa)[0] == 0)
        code, out = run("check", "--require-base", *upa)
        expect("check of the scratch tree: " + out, code == 0)
        run_git(root, "add", ".")

        # Every row kind at once.
        put(RENAME_MAP, text(RENAME_MAP) + SELFTEST_ROWS)
        run_git(root, "add", RENAME_MAP)
        code, out = run("names", "--check")
        expect("names --check sees the pending rows", code == 1)
        # Records, manifest and check wait for names.
        code, out = run("records", *upa)
        expect("records refuses before names: " + out,
               code == 2 and "run the names command first" in out)
        expect("manifest refuses before names",
               run("manifest", *upa)[0] == 2)
        code, out = run("check", "--require-base", *upa)
        expect("check fails before names: " + out,
               code == 1 and "run the names command first" in out)
        code, out = run("names")
        expect("names: " + out, code == 0)
        have = set(tracked(root))
        expect("move rows move their files",
               {"beers/newsub/HighsThing.h", "beers/newsub/HighsThing.cpp"}
               <= have and "beers/forked/oldsub/HighsThing.h" not in have)
        expect("the dir row moves its files",
               {"beers/newsub/Helper.h", "beers/newsub/Helper.cpp"} <= have
               and not any(p.startswith("beers/oldsub/") for p in have))
        expect("a file row written before the dir row: " + str(sorted(have)),
               "beers/newsub/Aid.h" in have)
        expect("a moved file's relative include follows",
               text("beers/newsub/HighsThing.cpp") ==
               selftest_head("beers/newsub/HighsThing.cpp",
                             "highs/oldsub/HighsThing.cpp") +
               '#include "beers/newsub/HighsThing.h"\n'
               '#include "beers/newsub/Helper.h"\n')
        helper = text("beers/newsub/Helper.cpp")
        expect("includes, include rows and tokens in a Beers file: " +
               repr(helper), helper ==
               '#include "beers/newsub/Helper.h"\n'
               '#include "beers/newsub/HighsThing.h"\n'
               '#include "beers/newsub/New.h"\n'
               '#include "beers/newsub/Aid.h"\n'
               'const char* a = "HighsThing";\n'
               'const char* b = "ThingLog";\n'
               "Thing* x; ThingData* y; ThingLog* w;\n")
        expect("a vendored include through an include root follows",
               text("third_party/highs/highs/oldsub/Vend.cpp") ==
               '#include "beers/newsub/HighsThing.h"\n'
               'int f() { return 2; }\nThingData d;\n')
        expect("paths in a build list follow",
               "../beers/newsub/HighsThing.cpp\n    ../beers/newsub/Helper.cpp"
               in text("cmake/sources.cmake") and
               "/beers/forked/oldsub>" in text("cmake/sources.cmake"))
        expect("paths in docs follow", text("beers/docs/notes.md") ==
               "See beers/newsub/HighsThing.h and beers/newsub/Helper.h; "
               "`beers/newsub` holds Helper.h.\n")
        expect("the manifest's destination column follows",
               "highs/oldsub/HighsThing.h\tbeers/newsub/HighsThing.h\t"
               in text(MANIFEST))
        code, out = run("names", "--check")
        expect("names --check after names: " + out, code == 0)

        # Records against the v1.15.1 text with the map applied.
        code, out = run("manifest", *upa)
        expect("manifest: a file that differs by the map alone is R",
               code == 0 and "R 1" in out and
               "highs/oldsub/Verb.h\tthird_party/highs/highs/oldsub/Verb.h\t"
               "vendored\tR" in text(MANIFEST) and
               "#        R verbatim" in text(MANIFEST))
        expect("records with the map", run("records", *upa)[0] == 0)
        patch = text(PATCH_DIR + "/highs/oldsub/Vend.cpp.diff") or ""
        expect("the patch shows only the real change: " + patch,
               "-int f() { return 1; }" in patch and
               "+int f() { return 2; }" in patch and
               patch.count("\n-") == 1 and patch.count("\n+") == 1 + 1)
        md = text(VENDORED_MD)
        expect("VENDORED.md: the mechanical renames, flags shown",
               "| move | `beers/forked/oldsub/HighsThing.h` | "
               "`beers/newsub/HighsThing.h` | - | 2 |" in md and
               "| token | `HighsThing` | `Thing` | - | 1 |" in md and
               "| token | `HighsThingData` | `ThingData` | - | 1 |" in md and
               "- `highs/oldsub/Verb.h`" in md)
        expect("VENDORED.md: no credit to a dir row for files it did not "
               "move", "| dir |" not in md)
        code, out = run("check", "--require-base", *upa)
        expect("check after the moves: " + out, code == 0)
        run_git(root, "add", ".")

        # A vendored include of a Beers header that is no F or N file.
        vend = "third_party/highs/highs/oldsub/Vend.cpp"
        keep = text(vend)
        put(vend, keep + '#include "beers/newsub/Helper.h"\n')
        code, out = run("check", "--require-base", *upa)
        expect("check fails on a vendored include of a Beers header",
               code == 1 and "vendored file with a beers/ include" in out)
        put(vend, keep)

        # A patch: upstream layout and old paths go to the new places.
        pfile = os.path.join(tmp, "port.diff")
        with open(pfile, "w") as f:
            f.write(SELFTEST_PATCH)
        code, out = run("names", "--apply-to", pfile, "--check")
        expect("names --apply-to --check sees the change", code == 1)
        code, out = run("names", "--apply-to", pfile)
        got = open(pfile).read()
        expect("names --apply-to: " + repr(got),
               code == 0 and got == SELFTEST_PATCH_WANT)

        # A forwarding header at the upstream path of a forked file.
        fwd = "third_party/highs/highs/oldsub/HighsThing.h"
        put(fwd, '// Forwards to the Beers header.\n'
                 '#include "beers/newsub/HighsThing.h"\n')
        run_git(root, "add", fwd)
        code, out = run("manifest", *upa)
        expect("manifest: a forwarding header is H", code == 0 and
               "H 1" in out)
        # A forked file renamed outside the map: manifest refuses rather
        # than drop its row.
        run_git(root, "mv", "beers/newsub/HighsThing.cpp",
                "beers/newsub/Moved.cpp")
        try:
            build_manifest(root, up)
            out = "built"
        except SplitError as e:
            out = str(e)
        expect("manifest refuses a forked file off its destination: " + out,
               "not at its manifest destination" in out)
        run_git(root, "mv", "beers/newsub/Moved.cpp",
                "beers/newsub/HighsThing.cpp")
        expect("records with a forwarding header",
               run("records", *upa)[0] == 0 and
               "- `highs/oldsub/HighsThing.h` includes "
               "`beers/newsub/HighsThing.h`" in text(VENDORED_MD))
        code, out = run("check", "--require-base", *upa)
        expect("check with a forwarding header: " + out, code == 0)
        # A Beers file reaching the forwarding header (a branch merged after
        # the move): check fails, names spells the Beers header.
        late = "beers/newsub/Late.cpp"
        put(late, '#include "oldsub/HighsThing.h"\n')
        run_git(root, "add", late)
        code, out = run("check", "--require-base", *upa)
        expect("check fails on a Beers include of a forwarding header",
               code == 1 and "includes the forwarding header" in out)
        globals()["FORWARD_INCLUDE_ALLOWLIST"] = ((late, fwd),)
        code, out = run("check", "--require-base", *upa)
        expect("an allowlisted include of a forwarding header: " + out,
               code == 0 and run("names", "--check")[0] == 0)
        globals()["FORWARD_INCLUDE_ALLOWLIST"] = ()
        code, out = run("names")
        expect("names spells the Beers header behind a forwarding header",
               code == 0 and text(late) ==
               '#include "beers/newsub/HighsThing.h"\n')
        globals()["FORWARD_INCLUDE_ALLOWLIST"] = ((late, fwd),)
        code, out = run("check", "--require-base", *upa)
        expect("check fails on an unused forwarding allowlist entry",
               code == 1 and "allowlist entry not used" in out)
        globals()["FORWARD_INCLUDE_ALLOWLIST"] = ()

        # A fork row takes a patched vendored file into the files Beers
        # owns: names moves it, manifest makes its row an F row at the new
        # place, records drops its patch record, check wants its provenance
        # line; then nothing is left to do.
        fork_src = "third_party/highs/highs/oldsub/Vend.cpp"
        fork_dst = "beers/newsub/Vend.cpp"
        fork_patch = PATCH_DIR + "/highs/oldsub/Vend.cpp.diff"
        code, out = run("check", "--require-base", *upa)
        expect("check before the fork row: " + out, code == 0 and
               "highs/oldsub/Vend.cpp\t%s\tvendored\tP\t" % fork_src
               in text(MANIFEST) and text(fork_patch) is not None)
        unforked = text(RENAME_MAP)
        put(RENAME_MAP, unforked + "fork\t%s\t%s\n" % (fork_src, fork_dst))
        code, out = run("manifest", *upa)
        expect("manifest refuses a fork row before names: " + out,
               code == 2 and "run the names command first" in out)
        code, out = run("names")
        have = set(tracked(root))
        expect("names moves the forked file: " + out, code == 0 and
               fork_dst in have and fork_src not in have and
               "highs/oldsub/Vend.cpp\t%s\t" % fork_dst in text(MANIFEST))
        code, out = run("manifest", *upa)
        expect("manifest: the forked file is F at its new place: " + out,
               code == 0 and "highs/oldsub/Vend.cpp\t%s\tbeers\tF\t"
               "highs/oldsub/Vend.cpp\tmv" % fork_dst in text(MANIFEST))
        code, out = run("records", *upa)
        expect("records drops the patch record of the forked file: " + out,
               code == 0 and text(fork_patch) is None and
               "highs/oldsub/Vend.cpp" not in parse_whys(text(VENDORED_MD)))
        expect("records lists the forked file as derived: " + out,
               "| 1.15.1 | `highs/oldsub/Vend.cpp` | `%s` |  | whole file |"
               % fork_dst in text(VENDORED_MD))
        run_git(root, "add", "-A")
        code, out = run("check", "--require-base", *upa)
        expect("check wants the licence notice of the forked file: " + out,
               code == 1 and "%s: line 1 of its licence notice" % fork_dst
               in out)
        unmarked = text(fork_dst) or ""
        notice = derived_head(fork_dst, DERIVED % (
            F_RELEASE, "highs/oldsub/Vend.cpp"), True)

        def marked(lines):
            put(fork_dst, "\n".join(lines) + "\n" + unmarked)
            return run("check", "--require-base", *upa)

        def refused(what, lines, line, want):
            code, out = marked(lines)
            expect("check refuses %s: %s" % (what, out), code == 1 and
                   "%s: line %d of its licence notice" % (fork_dst, line)
                   in out and "want %r" % (want,) in out)

        # The notice without the Beers banner, the line "Forked from", a
        # line that only contains the derivation line, a release other than
        # 1.15.1, a missing or altered HiGHS line, a missing, altered or
        # misplaced HiGHS banner, the CMake marker.
        der = DERIVED % (F_RELEASE, "highs/oldsub/Vend.cpp")
        box = HIGHS_BOX
        top = BANNER + ("//",)
        refused("a notice without the Beers banner",
                (der,) + HIGHS_NOTICE + box, 1, BANNER[0])
        refused("the line \"Forked from\"", top + (
            "// Forked from HiGHS 1.15.1 highs/oldsub/Vend.cpp; modified "
            "for Beers.",) + HIGHS_NOTICE + box, 6, der)
        refused("a derivation line inside another comment",
                top + ("// NOT " + der[3:],) + HIGHS_NOTICE + box, 6, der)
        refused("a derivation line of another release",
                top + (der.replace(F_RELEASE, "1.16.0"),) + HIGHS_NOTICE
                + box, 6, der)
        refused("a notice without HiGHS's copyright line",
                top + (der,) + HIGHS_NOTICE[1:] + box, 7, HIGHS_NOTICE[0])
        refused("an altered licence pointer", top + (der, HIGHS_NOTICE[0],
                "// see LICENSE.txt.") + box, 8, HIGHS_NOTICE[1])
        refused("a notice without the HiGHS banner",
                top + (der,) + HIGHS_NOTICE, 9, box[0])
        refused("an altered HiGHS banner", top + (der,) + HIGHS_NOTICE +
                box[:4] + (box[4].replace("open-source", "open source"),)
                + box[5:], 13, box[4])
        refused("the HiGHS banner above the notice",
                box + top + (der,) + HIGHS_NOTICE, 1, BANNER[0])
        refused("a C++ notice with the CMake marker",
                tuple("#" + ln[2:] for ln in top + (der,) + HIGHS_NOTICE)
                + box, 1, BANNER[0])
        put(fork_dst, "\n".join(notice) + "\n" + unmarked)
        code, out = run("check", "--require-base", *upa)
        expect("check after the fork: " + out, code == 0)
        expect("a fork is done once: names, manifest and records have "
               "nothing left", run("names", "--check")[0] == 0 and
               run("manifest", "--check", *upa)[0] == 0 and
               run("records", "--check", *upa)[0] == 0)
        run_git(root, "mv", fork_dst, "beers/newsub/Elsewhere.cpp")
        code, out = run("names", "--check")
        expect("a fork row whose file is at neither place is refused: " + out,
               code == 2 and "neither %s nor %s exists" % (fork_src, fork_dst)
               in out)
        run_git(root, "mv", "beers/newsub/Elsewhere.cpp", fork_dst)

        # The derived files outside class F and the unmodified HiGHS files:
        # each table entry needs its notice (or its identity), and a
        # derivation line outside the tables fails.
        helper = "beers/newsub/Helper.cpp"
        build = "beers/newsub/Tool.cmake"
        plain = text(helper)
        pline = PORTIONS % (F_RELEASE, "highs/oldsub/Same.h")
        part = derived_head(helper, pline, False)
        globals()["DERIVED_FILES"] = (
            (helper, "portions", F_RELEASE, "highs/oldsub/Same.h", False),)
        code, out = run("check", "--require-base", *upa)
        expect("check wants the notice of a file of DERIVED_FILES: " + out,
               code == 1 and "%s: line 1 of its licence notice" % helper
               in out)
        put(helper, "\n".join(BANNER + ("//", DERIVED % (
            F_RELEASE, "highs/oldsub/Same.h")) + HIGHS_NOTICE) + "\n" + plain)
        code, out = run("check", "--require-base", *upa)
        expect("check refuses \"Derived\" for a portions entry: " + out,
               code == 1 and "%s: line 6 of its licence notice" % helper
               in out)
        put(helper, "\n".join(BANNER + ("//", pline)) + "\n" + plain)
        code, out = run("check", "--require-base", *upa)
        expect("check refuses a portions file without HiGHS's notice: " +
               out, code == 1 and "%s: line 7 of its licence notice" % helper
               in out and "want %r" % (HIGHS_NOTICE[0],) in out)
        put(helper, "\n".join(("//", pline) + HIGHS_NOTICE) + "\n" + plain)
        code, out = run("check", "--require-base", *upa)
        expect("check refuses a portions file without the Beers banner: " +
               out, code == 1 and "%s: line 1 of its licence notice" % helper
               in out and "want %r" % (BANNER[0],) in out)
        put(helper, "\n".join(part) + "\n" + plain)
        code, out = run("check", "--require-base", *upa)
        expect("check passes a portions file with its notice: " + out,
               code == 0)
        # More derivation lines in a listed file, in any comment form or
        # case: refused.
        for extra in ("// Derived from HiGHS 1.15.1 highs/oldsub/Same.h.",
                      "/* Derived from HiGHS 1.15.1 highs/oldsub/Same.h */",
                      "// portions derived from HiGHS, see above"):
            put(helper, "\n".join(part) + "\n" + plain + extra + "\n")
            code, out = run("check", "--require-base", *upa)
            expect("check refuses a second derivation line %r: %s"
                   % (extra, out), code == 1 and "%s has a derivation line "
                   "besides the one of its notice" % helper in out)
        put(helper, "\n".join(part) + "\n" + plain)
        # A release is checked against its tag when the tag is there: the
        # scratch tree has no v1.16.0 tag first (the path goes unchecked),
        # then a tag whose tree holds check/Port.cpp.
        port = derived_head(helper, PORTIONS % ("1.16.0", "check/Port.cpp"),
                            False)
        globals()["DERIVED_FILES"] = (
            (helper, "portions", "1.16.0", "check/Port.cpp", False),)
        put(helper, "\n".join(port) + "\n" + plain)
        code, out = run("check", "--require-base", *upa)
        expect("check without the v1.16.0 tag leaves a 1.16.0 path "
               "unchecked: " + out, code == 0)
        tagged = os.path.join(tmp, "port-index")
        genv = dict(os.environ, GIT_INDEX_FILE=tagged)

        def tag_git(*args, data=None):
            return subprocess.run(
                ["git", "-C", root, "-c", "user.name=selftest", "-c",
                 "user.email=selftest@invalid"] + list(args), input=data,
                stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=genv,
                check=True).stdout.decode().strip()
        blob = tag_git("hash-object", "-w", "--stdin", data=b"int port;\n")
        tag_git("update-index", "--add", "--cacheinfo",
                "100644,%s,check/Port.cpp" % blob)
        commit = tag_git("commit-tree", tag_git("write-tree"), "-m", "port")
        tag_git("tag", PORT_TAG, commit)
        code, out = run("check", "--require-base", *upa)
        expect("check passes a 1.16.0 path of the v1.16.0 tag: " + out,
               code == 0)
        globals()["DERIVED_FILES"] = (
            (helper, "portions", "1.16.0", "check/TestNoSuch.cpp", False),)
        put(helper, "\n".join(derived_head(helper, PORTIONS % (
            "1.16.0", "check/TestNoSuch.cpp"), False)) + "\n" + plain)
        code, out = run("check", "--require-base", *upa)
        expect("check refuses a 1.16.0 path the v1.16.0 tag lacks: " + out,
               code == 1 and "check/TestNoSuch.cpp, which is not a file of "
               "HiGHS 1.16.0" in out)
        globals()["DERIVED_FILES"] = (
            (helper, "portions", "1.14.0", "check/Port.cpp", False),)
        put(helper, "\n".join(derived_head(helper, PORTIONS % (
            "1.14.0", "check/Port.cpp"), False)) + "\n" + plain)
        code, out = run("check", "--require-base", *upa)
        expect("check refuses a release it has no tag for: " + out,
               code == 1 and "names HiGHS 1.14.0; the releases are" in out)
        tag_git("tag", "-d", PORT_TAG)
        put(helper, plain)
        # A script keeps its "#!" line at line 1, above the notice.
        script = "beers/newsub/tool.py"
        globals()["DERIVED_FILES"] = (
            (script, "whole", F_RELEASE, "highs/oldsub/Same.h", False),)
        put(script, "#!/usr/bin/env python3\n" + "\n".join(derived_head(
            script, DERIVED % (F_RELEASE, "highs/oldsub/Same.h"), False))
            + "\nprint(1)\n")
        run_git(root, "add", script)
        code, out = run("check", "--require-base", *upa)
        expect("check passes a derived script with its #! line: " + out,
               code == 0)
        put(script, "#!/usr/bin/env python3\nprint(1)\n")
        code, out = run("check", "--require-base", *upa)
        expect("check refuses a derived script without its notice: " + out,
               code == 1 and "%s: line 2 of its licence notice" % script
               in out)
        run_git(root, "rm", "-q", "-f", script)
        put(helper, "\n".join(part) + "\n" + plain)
        globals()["DERIVED_FILES"] = (
            (helper, "portions", F_RELEASE, "highs/oldsub/Same.h", False),)
        globals()["DERIVED_FILES"] = (
            (helper, "portions", F_RELEASE, "highs/oldsub/Gone.h", False),)
        put(helper, "\n".join(derived_head(helper, PORTIONS % (
            F_RELEASE, "highs/oldsub/Gone.h"), False)) + "\n" + plain)
        code, out = run("check", "--require-base", *upa)
        expect("check refuses an entry whose HiGHS file is not in v1.15.1: "
               + out, code == 1 and "highs/oldsub/Gone.h, which is not a "
               "file of HiGHS" in out)
        globals()["DERIVED_FILES"] = (
            (helper, "portions", F_RELEASE, "highs/oldsub/Same.h", False),)
        put(helper, "\n".join(part) + "\n" + plain)
        globals()["DERIVED_FILES"] = ()
        code, out = run("check", "--require-base", *upa)
        expect("check refuses a derivation line outside the tables: " + out,
               code == 1 and "%s has a derivation line but is neither" %
               helper in out)
        for stray in ("/* Derived from HiGHS 1.15.1 highs/oldsub/Same.h */",
                      " * derived from HiGHS 1.15.1 highs/oldsub/Same.h",
                      "// derived from highs, with changes"):
            put(helper, plain + stray + "\n")
            code, out = run("check", "--require-base", *upa)
            expect("check refuses the stray derivation line %r: %s"
                   % (stray, out), code == 1 and "%s has a derivation line "
                   "but is neither" % helper in out)
        put(helper, plain)
        globals()["DERIVED_FILES"] = (
            (helper, "portions", F_RELEASE, "highs/oldsub/Same.h", False),)
        code, out = run("check", "--require-base", *upa)
        expect("check refuses an entry without its notice once more: " + out,
               code == 1 and "%s: line 1 of its licence notice" % helper
               in out)
        globals()["DERIVED_FILES"] = (
            (build, "whole", F_RELEASE, "cmake/Tool.cmake", False),)
        whole = derived_head(build, DERIVED % (F_RELEASE, "cmake/Tool.cmake"),
                             False)
        expect("a CMake file's notice uses \"#\"", whole[0] ==
               "# " + BANNER[0][3:] and whole[4] == "#" and
               whole[5].startswith("# Derived from HiGHS"))
        code, out = run("check", "--require-base", *upa)
        expect("check refuses an entry whose file does not exist: " + out,
               code == 1 and "%s: a derived file that does not exist" % build
               in out)
        put(build, "\n".join(derived_head(
            build, DERIVED % (F_RELEASE, "cmake/Tool.cmake"),
            False)).replace("# ", "// ") + "\nset(TOOL 2)\n")
        code, out = run("check", "--require-base", *upa)
        expect("check refuses a CMake notice with the C++ marker: " + out,
               code == 1 and "%s: line 1 of its licence notice" % build
               in out)
        put(build, "\n".join(whole) + "\nset(TOOL 2)\n")
        run_git(root, "add", build)
        code, out = run("check", "--require-base", *upa)
        expect("check passes a whole derived CMake file: " + out, code == 0)
        globals()["DERIVED_FILES"] = ()
        code, out = run("check", "--require-base", *upa)
        expect("check scans CMake files for derivation lines: " + out,
               code == 1 and "%s has a derivation line" % build in out)
        run_git(root, "rm", "-q", "-f", build)
        unmod = "cmake/Tool.cmake"
        globals()["UNMODIFIED_FILES"] = ((unmod, unmod, "a test", ""),)
        code, out = run("check")
        expect("check without the v1.15.1 files refuses a missing "
               "unmodified file: " + out, code == 1 and "%s: an unmodified "
               "HiGHS file that does not exist" % unmod in out)
        code, out = run("check", "--require-base", *upa)
        expect("check refuses a missing unmodified file: " + out,
               code == 1 and "%s: an unmodified HiGHS file that does not "
               "exist" % unmod in out)
        put(unmod, SELFTEST_UPSTREAM[unmod])
        code, out = run("check", "--require-base", *upa)
        expect("check passes an unmodified file equal to v1.15.1: " + out,
               code == 0)
        put(unmod, SELFTEST_UPSTREAM[unmod] + "# a Beers line\n")
        code, out = run("check", "--require-base", *upa)
        expect("check refuses an edited unmodified file: " + out,
               code == 1 and "%s differs from HiGHS 1.15.1" % unmod in out)
        os.remove(os.path.join(root, unmod))
        globals()["UNMODIFIED_FILES"] = ()
        code, out = run("check", "--require-base", *upa)
        expect("check after the derived-file cases: " + out, code == 0)

        # A file that is the file of a later release: class A with the
        # release and the blob id in its manifest row, no patch record.
        same_src = "highs/oldsub/Same.h"
        same = VENDOR + "/" + same_src
        later = b"int same; // later\n"
        lblob = tag_git("hash-object", "-w", "--stdin", data=later)
        tag_git("update-index", "--add", "--cacheinfo",
                "100644,%s,%s" % (lblob, same_src))
        tag_git("tag", "v1.16.1",
                tag_git("commit-tree", tag_git("write-tree"), "-m", "later"))
        write_bytes(root, same, later)
        code, out = run("manifest", *upa)
        expect("manifest without LATER_RELEASE_FILES: the file is P",
               code == 0 and "\tP\t" + same_src in text(MANIFEST))
        run("records", *upa)
        expect("records writes its patch",
               os.path.exists(os.path.join(root, PATCH_DIR, same_src +
                                           ".diff")))
        globals()["LATER_RELEASE_FILES"] = {same_src: ("1.16.1", lblob)}
        code, out = run("check", "--require-base", *upa)
        expect("check refuses a P row of LATER_RELEASE_FILES: " + out,
               code == 1 and "disagrees with LATER_RELEASE_FILES" in out)
        code, out = run("manifest", *upa)
        row = "\t".join((same_src, same, "vendored", "A", same_src, "mv",
                         "1.16.1", lblob))
        expect("manifest: a file of LATER_RELEASE_FILES is A with its "
               "release and blob id: " + out,
               code == 0 and row + "\n" in text(MANIFEST))
        code, out = run("records", *upa)
        expect("records drops its patch and lists it: " + out, code == 0 and
               not os.path.exists(os.path.join(root, PATCH_DIR, same_src +
                                               ".diff")) and
               "| `%s` | 1.16.1 | `%s` |" % (same_src, lblob)
               in text(VENDORED_MD))
        code, out = run("check", "--require-base", *upa)
        expect("check passes the file of a later release: " + out,
               code == 0 and "1 files of later releases verified" in out)
        edited = later + b"int beers;\n"
        eblob = blob_id(edited)
        write_bytes(root, same, edited)
        code, out = run("check", "--require-base", *upa)
        expect("check refuses an edited file of a later release: " + out,
               code == 1 and "is not the file of HiGHS 1.16.1" in out)
        code, out = run("manifest", *upa)
        expect("manifest refuses a file that is not the table's: " + out,
               code == 2 and "is not the file of HiGHS 1.16.1" in out)
        put(MANIFEST, text(MANIFEST).replace(lblob, eblob))
        code, out = run("check", "--require-base", *upa)
        expect("check refuses a file and manifest row edited together: "
               + out, code == 1 and "disagrees with LATER_RELEASE_FILES"
               in out)
        globals()["LATER_RELEASE_FILES"] = {same_src: ("1.16.1", eblob)}
        code, out = run("check", "--require-base", *upa)
        expect("check with the tag refuses a table entry that is not the "
               "tag's file: " + out, code == 1 and "is not the file of "
               "v1.16.1" in out)
        code, out = run("manifest", *upa)
        expect("manifest refuses it too: " + out,
               code == 2 and "is not the file of v1.16.1" in out)
        tag_git("tag", "-d", "v1.16.1")
        globals()["LATER_RELEASE_FILES"] = {same_src: ("1.16.1", lblob)}
        code, out = run("check", "--require-base", *upa)
        expect("check without the tag refuses the edited file and row: "
               + out, code == 1 and "disagrees with LATER_RELEASE_FILES"
               in out)
        write_bytes(root, same, later)
        code, out = run("manifest", *upa)
        expect("manifest without the tag writes the table's row: " + out,
               code == 0 and row + "\n" in text(MANIFEST))
        code, out = run("check", "--require-base", *upa)
        expect("check without the tag passes the table's file: " + out,
               code == 0)
        globals()["LATER_RELEASE_FILES"] = {same_src: ("1.14.0", lblob)}
        code, out = run("manifest", *upa)
        expect("manifest refuses a release without a tag entry: " + out,
               code == 2 and "names HiGHS 1.14.0" in out)
        globals()["LATER_RELEASE_FILES"] = {}
        write_bytes(root, same, SELFTEST_UPSTREAM[same_src].encode())
        code, out = run("manifest", *upa)
        expect("manifest after the later-release cases", code == 0 and
               "\tV\t" + same_src in text(MANIFEST))
        run("records", *upa)
        code, out = run("check", "--require-base", *upa)
        expect("check after the later-release cases: " + out, code == 0)
        put(fwd, text(fwd) + "int x;\n")
        code, out = run("check", "--require-base", *upa)
        expect("check fails on a forwarding header with more content",
               code == 1 and "forwarding header" in out)
        expect("manifest fails on it", run("manifest", *upa)[0] == 2)

        # A file row in place, after the other rows were applied.
        put(RENAME_MAP, text(RENAME_MAP) +
            "file\tbeers/newsub/Helper.h\tbeers/newsub/Help.h\n")
        code, out = run("names")
        expect("a file row renames in place: " + out, code == 0 and
               os.path.exists(os.path.join(root, "beers/newsub/Help.h")) and
               '#include "beers/newsub/Help.h"' in
               text("beers/newsub/Helper.cpp"))

        # Two dir rows merging into one directory; a clash of file names.
        # A file row applied before a dir row moves its directory stays
        # valid.
        put("beers/twoa/HighsOne.h", "")
        put("beers/twob/Two.h", "")
        run_git(root, "add", "beers/twoa", "beers/twob")
        put(RENAME_MAP, text(RENAME_MAP) +
            "file\tbeers/twoa/HighsOne.h\tbeers/twoa/One.h\n")
        expect("a file row applied first", run("names")[0] == 0 and
               "beers/twoa/One.h" in set(tracked(root)))
        put(RENAME_MAP, text(RENAME_MAP) +
            "dir\tbeers/twoa\tbeers/twoc\ndir\tbeers/twob\tbeers/twoc\n")
        code, out = run("names")
        expect("two dir rows merge two directories, after an applied file "
               "row: " + out, code == 0 and
               {"beers/twoc/One.h", "beers/twoc/Two.h"} <= set(tracked(root))
               and run("names", "--check")[0] == 0)
        put("beers/twoa/Same.h", "")
        put("beers/twob/Same.h", "")
        run_git(root, "add", "beers/twoa", "beers/twob")
        code, out = run("names", "--check")
        expect("two files moving to one path are refused: " + out,
               code == 2 and "both move to" in out)
        run_git(root, "rm", "-q", "-f", "beers/twoa/Same.h", "beers/twob/Same.h")

        # A file row renames a file that a move row moved.
        put(RENAME_MAP, text(RENAME_MAP) +
            "file\tbeers/newsub/HighsThing.h\tbeers/newsub/ThingFile.h\n")
        code, out = run("names")
        expect("a file row renames a moved file: " + out, code == 0 and
               "beers/newsub/ThingFile.h" in set(tracked(root)) and
               run("names", "--check")[0] == 0)

        # A token row that brings in a name another file has already; a
        # comment does not count.
        put("beers/cfile/A.cpp", "OldTok a;\n")
        put("beers/cfile/B.h", "struct NewTok {};\n")
        put("beers/cfile/C.h", "// NewTok2 in a comment\n")
        run_git(root, "add", "beers/cfile")
        mapped = text(RENAME_MAP)
        put(RENAME_MAP, mapped + "token\tOldTok\tNewTok\n")
        code, out = run("names", "--check")
        expect("a token row whose new name another file has is refused: " +
               out, code == 2 and "beers/cfile/B.h" in out)
        put(RENAME_MAP, mapped + "token\tOldTok\tNewTok2\n")
        code, out = run("names", "--check")
        expect("a new name in a comment only does not refuse: " + out,
               code == 1)
        # A file name in an include line or a string is no name to merge
        # with; a member access that looks like one is.
        run_git(root, "rm", "-q", "-f", "beers/cfile/B.h")
        put("beers/cfile/D.cpp", '#include "beers/cfile/NewTok.h"\n'
            'const char* d = "NewTok.cpp";\n')
        put("beers/cfile/A.cpp", "// See NewTok.cpp.\nOldTok a;\n")
        run_git(root, "add", "beers/cfile")
        put(RENAME_MAP, mapped + "token\tOldTok\tNewTok\tstrings\n")
        code, out = run("names", "--check")
        expect("a file name of the new name does not refuse: " + out,
               code == 1)
        put("beers/cfile/A.cpp", "OldTok a;\n")
        put("beers/cfile/E.cpp", "int e = NewTok.h;\n")
        run_git(root, "add", "beers/cfile")
        code, out = run("names", "--check")
        expect("a member access of the new name is refused: " + out,
               code == 2 and "beers/cfile/E.cpp" in out)
        run_git(root, "rm", "-q", "-f", "beers/cfile/E.cpp")
        put("beers/cfile/A.cpp", "OldTok a;\nint e = NewTok.cpp;\n")
        code, out = run("names", "--check")
        expect("a member access in the renamed file is refused: " + out,
               code == 2 and "would merge" in out)
        # A row develop has applied (in the map at the merge base with
        # origin/develop) carries the old name over; a row committed only on
        # the branch is checked.
        def gitc(*args):
            run_git(root, "-c", "user.name=selftest", "-c",
                    "user.email=selftest@invalid", *args)
        put(RENAME_MAP, mapped)
        put("beers/cfile/A.cpp", "OldTok a;\n")
        run_git(root, "add", "-A")
        gitc("commit", "-q", "-m", "base")
        gitc("checkout", "-q", "-b", "dev")
        put(RENAME_MAP, mapped + "token\tOldTok\tNewTok\n")
        run("names")
        run_git(root, "add", "-A")
        gitc("commit", "-q", "-m", "row")
        run_git(root, "update-ref", "refs/remotes/" + DEVELOP_REF, "HEAD")
        gitc("checkout", "-q", "-b", "feature", "HEAD~1")
        put("beers/cfile/C.cpp", "OldTok c;\n")
        put("beers/cfile/D.cpp", "struct Other1 {};\nstruct Other2 {};\n")
        put(RENAME_MAP, mapped + "token\tOther1\tOther2\n")
        run_git(root, "add", "-A")
        gitc("commit", "-q", "-m", "feature")
        code, out = run("names", "--check")
        expect("a merging row committed on the branch is refused: " + out,
               code == 2 and "would merge" in out)
        put(RENAME_MAP, mapped)
        run_git(root, "rm", "-q", "-f", "beers/cfile/D.cpp")
        run_git(root, "add", "-A")
        gitc("commit", "-q", "-m", "drop")
        gitc("merge", "-q", "--no-edit", "dev")
        code, out = run("names")
        expect("a row develop applied carries the old name over: " + out,
               code == 0 and text("beers/cfile/C.cpp") == "NewTok c;\n" and
               text("beers/cfile/A.cpp") == "NewTok a;\n")
        put(RENAME_MAP, mapped)
        run_git(root, "rm", "-q", "-r", "-f", "beers/cfile")

        # A row the branch applied in its own commits carries over the old
        # name that a merge of develop brings in; a row committed on the
        # branch but not applied (its old name still in the code) is checked.
        root = os.path.join(tmp, "carrytree")
        put("cmake/sources.cmake", SELFTEST_TREE["cmake/sources.cmake"])
        put("beers/c/A.cpp", "OldTok a;\n")
        put(RENAME_MAP, SELFTEST_TREE[RENAME_MAP])
        run_git(root, "init", "-q")
        run_git(root, "add", ".")
        gitc("commit", "-q", "-m", "base")
        gitc("checkout", "-q", "-b", "dev")
        put("beers/c/C.cpp", "OldTok c;\n")
        run_git(root, "add", ".")
        gitc("commit", "-q", "-m", "develop spells the old name")
        run_git(root, "update-ref", "refs/remotes/" + DEVELOP_REF, "HEAD")
        gitc("checkout", "-q", "-b", "feature", "HEAD~1")
        put(RENAME_MAP, SELFTEST_TREE[RENAME_MAP] + "token\tOldTok\tNewTok\n")
        run("names")
        run_git(root, "add", ".")
        gitc("commit", "-q", "-m", "row applied")
        gitc("checkout", "-q", "-b", "feature-merging")
        gitc("merge", "-q", "--no-commit", "--no-ff", "dev")
        code, out = run("names")
        expect("an applied row of the branch carries over during a merge: " +
               out, code == 0 and text("beers/c/C.cpp") == "NewTok c;\n")
        gitc("reset", "-q", "--hard")
        gitc("checkout", "-q", "-f", "feature")
        gitc("merge", "-q", "--no-edit", "dev")
        code, out = run("names")
        expect("an applied row of the branch carries over after the merge: " +
               out, code == 0 and text("beers/c/C.cpp") == "NewTok c;\n" and
               text("beers/c/A.cpp") == "NewTok a;\n" and
               run("names", "--check")[0] == 0)
        run_git(root, "checkout", "-q", "-f", "dev")
        gitc("checkout", "-q", "-b", "unapplied", "HEAD~1")
        put(RENAME_MAP, SELFTEST_TREE[RENAME_MAP] + "token\tOldTok\tNewTok\n")
        put("beers/c/B.cpp", "struct NewTok {};\n")
        run_git(root, "add", ".")
        gitc("commit", "-q", "-m", "row not applied")
        gitc("merge", "-q", "--no-edit", "dev")
        code, out = run("names", "--check")
        expect("a row of the branch not applied is checked after the merge: " +
               out, code == 2 and "would merge" in out)
        # The user configuration is in force for git.
        hostile_on = subprocess.run(
            ["git", "-C", root, "config", "--get", "color.ui"],
            stdout=subprocess.PIPE).stdout.decode().strip() == "always"
        expect("the self-test runs under the hostile git configuration",
               hostile_on)
        # Develop brings in another thing under the branch's new name: the
        # branch's row stays checked and is refused.
        run_git(root, "checkout", "-q", "-f", "dev")
        gitc("checkout", "-q", "-b", "dev-other", "HEAD~1")
        put("beers/c/C.cpp", "OldTok c;\n")
        put("beers/c/N.cpp", "struct NewTok {};\n")
        run_git(root, "add", ".")
        gitc("commit", "-q", "-m", "develop: another NewTok")
        run_git(root, "update-ref", "refs/remotes/" + DEVELOP_REF, "HEAD")
        gitc("checkout", "-q", "-b", "feature-other", "feature~1")
        gitc("merge", "-q", "--no-edit", "dev-other")
        code, out = run("names", "--check")
        expect("a new name develop brings in as another thing is refused: " +
               out, code == 2 and "would merge" in out)
        # A row committed and then applied by hand onto a name that existed
        # before the branch: the other side has the name, the row is checked.
        run_git(root, "checkout", "-q", "-f", "dev-other")
        gitc("checkout", "-q", "-b", "base-new", "HEAD~1")
        put("beers/c/E.cpp", "struct NewTok {};\n")
        run_git(root, "add", ".")
        gitc("commit", "-q", "-m", "a NewTok before the branch")
        gitc("checkout", "-q", "-b", "dev-hand")
        put("beers/c/C.cpp", "OldTok c;\n")
        run_git(root, "add", ".")
        gitc("commit", "-q", "-m", "develop spells the old name")
        run_git(root, "update-ref", "refs/remotes/" + DEVELOP_REF, "HEAD")
        gitc("checkout", "-q", "-b", "feature-hand", "base-new")
        put(RENAME_MAP, SELFTEST_TREE[RENAME_MAP] + "token\tOldTok\tNewTok\n")
        put("beers/c/A.cpp", "NewTok a;\n")
        run_git(root, "add", ".")
        gitc("commit", "-q", "-m", "row, applied by hand onto NewTok")
        gitc("merge", "-q", "--no-edit", "dev-hand")
        code, out = run("names", "--check")
        expect("a row applied by hand onto an existing name is refused at "
               "the merge: " + out, code == 2 and "would merge" in out)
        # Outside a merge a branch row does not count as applied.
        run_git(root, "checkout", "-q", "-f", "feature-hand~1")
        put("beers/c/C.cpp", "OldTok c;\n")
        run_git(root, "add", ".")
        code, out = run("names", "--check")
        expect("outside a merge a branch row is checked: " + out,
               code == 2 and "would merge" in out)
        # The same outside a merge where develop does not have the new name
        # (only the guard on a merge refuses it).
        run_git(root, "checkout", "-q", "-f", "feature-merging")
        run_git(root, "update-ref", "refs/remotes/" + DEVELOP_REF, "dev")
        put("beers/c/G.cpp", "OldTok g;\n")
        run_git(root, "add", ".")
        code, out = run("names", "--check")
        expect("outside a merge a branch row is checked, develop without "
               "the new name: " + out, code == 2 and "would merge" in out)
        run_git(root, "reset", "-q", "--hard")
        # Two branches carrying one rename: develop applied the same row; a
        # line of the branch that spells the old name is carried over while
        # the merge is still open.
        run_git(root, "checkout", "-q", "-f", "dev")
        gitc("checkout", "-q", "-b", "dev-same", "dev~1")
        put(RENAME_MAP, SELFTEST_TREE[RENAME_MAP] + "token\tOldTok\tNewTok\n")
        run("names")
        run_git(root, "add", ".")
        gitc("commit", "-q", "-m", "develop applies the row")
        run_git(root, "update-ref", "refs/remotes/" + DEVELOP_REF, "HEAD")
        gitc("checkout", "-q", "-b", "feature-same", "dev~1")
        put(RENAME_MAP, SELFTEST_TREE[RENAME_MAP] + "token\tOldTok\tNewTok\n")
        run("names")
        run_git(root, "add", ".")
        gitc("commit", "-q", "-m", "the branch applies the same row")
        put("beers/c/F.cpp", "OldTok f;\n")
        run_git(root, "add", ".")
        gitc("commit", "-q", "-m", "a line with the old name")
        gitc("merge", "-q", "--no-commit", "--no-ff", "dev-same")
        code, out = run("names")
        expect("a row both sides applied is settled while the merge is "
               "open: " + out,
               code == 0 and text("beers/c/F.cpp") == "NewTok f;\n")
        gitc("reset", "-q", "--hard")
        # The same row on a sibling branch that is no part of develop, applied
        # on neither side, onto a name that exists: refused, open and
        # committed.
        run_git(root, "update-ref", "refs/remotes/" + DEVELOP_REF, "dev")
        for b in ("sib-y", "sib-x"):
            gitc("checkout", "-q", "-f", "-b", b, "base-new")
            put(RENAME_MAP,
                SELFTEST_TREE[RENAME_MAP] + "token\tOldTok\tNewTok\n")
            run_git(root, "add", ".")
            gitc("commit", "-q", "-m", "the row, not applied, on " + b)
        gitc("merge", "-q", "--no-commit", "--no-ff", "sib-y")
        code, out = run("names", "--check")
        expect("a row a sibling branch shares is checked while the merge is "
               "open: " + out, code == 2 and "would merge" in out)
        gitc("reset", "-q", "--hard")
        gitc("merge", "-q", "--no-edit", "--no-ff", "sib-y")
        code, out = run("names", "--check")
        expect("a row a sibling branch shares is checked after the merge: " +
               out, code == 2 and "would merge" in out)
        run_git(root, "checkout", "-q", "-f", "dev")
        # What spelled_at counts as a spelling of an old name.
        put("beers/s/S.cpp", 'const char* s = "OldA"; const char* t = "OldD";\n'
            "OldE e;\n")
        put("beers/d/T.cpp", "OldB b; OldC c;\n")
        run_git(root, "add", ".")
        gitc("commit", "-q", "-m", "spellings")
        got = spelled_at(root, "HEAD", {
            "OldA": frozenset(), "OldB": frozenset({"scope=beers/s/"}),
            "OldC": frozenset({"outside=beers/d/"}),
            "OldD": frozenset({"strings"}), "OldE": frozenset()})
        expect("spelled_at: a string literal spells only a strings row",
               "OldA" not in got and "OldD" in got)
        expect("spelled_at: scope= and outside= flags limit the files",
               "OldB" not in got and "OldC" not in got and "OldE" in got)
        expect("spelled_at: a failing git grep counts every row as spelled",
               spelled_at(root, "no-such-commit", {"OldZ": frozenset()}) ==
               {"OldZ"})
        root = os.path.join(tmp, "tree")

        # Forwarding headers made before the move: one names run converges.
        root = os.path.join(tmp, "fwdtree")
        for p, t in (
                ("cmake/sources.cmake", SELFTEST_TREE["cmake/sources.cmake"]),
                ("beers/forked/oldsub/HighsThing.h", "class HighsThing;\n"),
                ("third_party/highs/highs/oldsub/HighsThing.h",
                 '#include "beers/newsub/HighsThing.h"\n'),
                ("third_party/highs/highs/oldsub/Use.cpp",
                 '#include "oldsub/HighsThing.h"\n'),
                ("beers/use.cpp", '#include "oldsub/HighsThing.h"\n'),
                (RENAME_MAP, SELFTEST_TREE[RENAME_MAP] +
                 "move\tbeers/forked/oldsub/HighsThing.h\t"
                 "beers/newsub/HighsThing.h\toutside=third_party/\n")):
            put(p, t)
        run_git(root, "init", "-q")
        run_git(root, "add", ".")
        code, out = run("names")
        expect("forwarding headers made before the move: " + out,
               code == 0 and text("beers/use.cpp") ==
               '#include "beers/newsub/HighsThing.h"\n' and
               text("third_party/highs/highs/oldsub/Use.cpp") ==
               '#include "oldsub/HighsThing.h"\n' and
               run("names", "--check")[0] == 0)
        root = os.path.join(tmp, "tree")

        # Bad rows.
        for bad in SELFTEST_BAD_ROWS:
            put(RENAME_MAP, SELFTEST_TREE[RENAME_MAP] + SELFTEST_ROWS + bad)
            expect("a bad row is refused: " + bad.strip(),
                   run("names", "--check")[0] == 2)
        for bad in SELFTEST_BAD_FORK_ROWS:
            put(RENAME_MAP, SELFTEST_TREE[RENAME_MAP] + SELFTEST_ROWS + bad)
            code, out = run("names", "--check")
            expect("a fork row of the wrong shape is refused: " + bad.strip()
                   + ": " + out, code == 2 and
                   "a fork row takes a file of" in out)
    finally:
        globals().update(saved)
        for k, v in saved_env.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        shutil.rmtree(tmp, ignore_errors=True)
    for f in fails:
        print("selftest: FAILED: " + f)
    print("selftest: %s (%d expectations)" %
          ("ok" if not fails else "%d failed" % len(fails), n[0]))
    return 1 if fails else 0


def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=("manifest", "records", "names",
                                        "check", "selftest"))
    ap.add_argument("--root", help="work tree (default: the one holding this "
                    "script)")
    ap.add_argument("--check", action="store_true",
                    help="write nothing; exit 1 when something would change")
    ap.add_argument("--upstream", help="unpacked HiGHS v1.15.1 tree used "
                    "instead of the git tag")
    ap.add_argument("--require-base", action="store_true",
                    help="check: exit 77 (skipped) when no v1.15.1 files are "
                    "available instead of leaving the patch records out")
    ap.add_argument("--apply-to", nargs="+", metavar="PATCH",
                    help="names: apply the rename map to these patch files "
                    "instead of the tree")
    args = ap.parse_args(argv)
    if args.apply_to and args.command != "names":
        ap.error("--apply-to goes with the names command")
    if args.command == "selftest":
        return self_test()
    root = args.root or os.path.dirname(os.path.dirname(os.path.dirname(
        os.path.abspath(__file__))))
    try:
        run_git(root, "rev-parse", "--git-dir")
    except (SplitError, OSError):
        print("not a git work tree: %s" % root)
        return 77
    try:
        globals()["MAP_FORKED"] = fork_sources(root)
        if args.command == "manifest":
            return cmd_manifest(root, args)
        if args.command == "records":
            return cmd_records(root, args)
        if args.command == "names":
            return cmd_names(root, args)
        return cmd_check(root, args)
    except SplitError as e:
        print("error: %s" % e)
        return 2


if __name__ == "__main__":
    sys.exit(main())
