#!/usr/bin/env python3
# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

"""
CTest helper: the licence banner of every source file Beers owns.

Each failure names its rule in brackets.

  [banner]     Every file in scope opens with the Beers banner, the four
               lines of BANNER in standalone_split.py, in the comment form
               of its language ("//" for C and C++, "#" for Python, shell,
               CMake and the pkg-config template); a file that starts with
               a "#!" line has the banner right below it.
  [holder]     The copyright line of the banner names the holders exactly
               (a special case of [banner], reported on its own).
  [derived]    A file derived from a HiGHS file (class F in the manifest,
               or listed in DERIVED_FILES of standalone_split.py) opens with
               its whole notice instead: the banner, the derivation line,
               HiGHS's copyright notice and, for class F and the entries
               that keep it, the HiGHS banner (derived_head).
  [second]     No line of the Beers banner, no "Available ... MIT License"
               licence line and no HiGHS banner line appears in a file
               outside its opening notice.
  [author]     No file in scope has an @author tag: the banner and the
               top-level AUTHORS file state the authorship.
  [unmodified] The files of UNMODIFIED_FILES (HiGHS files Beers uses
               unchanged) carry no Beers banner.

Scope: the tracked files under beers/, the top-level build files
(CMakeLists.txt, cmake/*.cmake, cmake/*.cmake.in, *.pc.in, *.rc.in) and the
Beers files of the vendored block (classes W and H of the manifest), of the
kinds .h, .hpp, .cpp, .c, .py, .sh, .cmake, CMakeLists.txt and the .in
templates of those kinds.  Not in scope: the other files of
third_party/highs/ (HiGHS's own files, verbatim or patched, keep HiGHS's
headers), the files of UNMODIFIED_FILES, documentation (.md), data files
(instances .mps/.aux/.blpd/.gz/.sol, reference tables .txt/.tsv, the
sanitizer suppressions .supp), beers/VERSION and .clang-format, the
website, and the files a build generates (they are not tracked).

The files are those git tracks; outside a git work tree the check exits 77
(skipped).  --self-test first checks that each mutation of the real files
fails with the rule it breaks and that the unmutated files pass.

Exit 0 on success, 1 otherwise.
"""

import argparse
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))), "tools"))
import standalone_split as split  # noqa: E402

KINDS = (".h", ".hpp", ".cpp", ".c", ".py", ".sh", ".cmake", ".cmake.in",
         ".pc.in", ".rc.in")
VENDORED = "third_party/highs/"
HIGHS_BOX_TEXT = "This file is part of the HiGHS linear optimization suite"
LICENCE_LINE = re.compile(r"Available (?:as open-source )?under the MIT "
                          r"License")
AUTHOR = re.compile(r"@author\b")
# The start of a comment line in the languages in scope; [second] and
# [author] read comment lines only, so code that holds these texts in
# strings (the tools and this check) is not caught.
COMMENT = ("//", "/*", "*", "#")


def in_scope(path, klass):
    if path.startswith(VENDORED):
        return klass in ("W", "H") and path.endswith(KINDS)
    if not (path.startswith("beers/") or path.startswith("cmake/")
            or "/" not in path):
        return False
    return path.endswith(KINDS) or os.path.basename(path) == "CMakeLists.txt"


def classes(root):
    out = {}
    with open(os.path.join(root, split.MANIFEST)) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            row = ln.rstrip("\n").split("\t")
            out[row[1]] = (row[3], row[4])
    return out


def load(root):
    """The files in scope (path -> text) and the manifest classes, or None
    outside a git work tree."""
    try:
        out = subprocess.run(["git", "-C", root, "ls-files", "-z"],
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                             check=True).stdout.decode()
    except (OSError, subprocess.CalledProcessError):
        return None, None
    rows = classes(root)
    files = {}
    for p in out.split("\0"):
        if p and in_scope(p, rows.get(p, ("-",))[0]) and \
                os.path.isfile(os.path.join(root, p)):
            with open(os.path.join(root, p), encoding="utf-8",
                      errors="replace") as fh:
                files[p] = fh.read()
    return files, rows


def banner(path):
    marker = split.comment_marker(path)
    return tuple(marker + ln[2:] for ln in split.BANNER)


def expected_head(path, rows):
    """The lines a file opens with: the derivation notice of a derived file,
    else the banner."""
    klass, upstream = rows.get(path, ("-", "-"))
    if klass == "F":
        return split.derived_head(
            path, split.DERIVED % (split.F_RELEASE, upstream), True), True
    for p, kind, release, up, box in split.DERIVED_FILES:
        if p == path:
            line = (split.DERIVED if kind == "whole" else split.PORTIONS) % (
                release, up)
            return split.derived_head(path, line, box), True
    return banner(path), False


def check(files, rows):
    errors = []
    unmodified = {u[0] for u in split.UNMODIFIED_FILES}
    for path in sorted(files):
        lines = files[path].split("\n")
        if path in unmodified:
            if any(ln in lines for ln in banner(path)):
                errors.append("[unmodified] %s: an unmodified HiGHS file "
                              "with a Beers banner line" % path)
            continue
        start = 1 if lines and lines[0].startswith("#!") else 0
        late = [n for n, ln in enumerate(lines[1:8], 2) if ln.startswith("#!")]
        if late:
            errors.append("[banner] %s: line %d is a #! line; it goes above "
                          "the banner, at line 1" % (path, late[0]))
            continue
        want, derived = expected_head(path, rows)
        have = lines[start:start + len(want)]
        for i, w in enumerate(want):
            h = have[i] if i < len(have) else None
            if h == w:
                continue
            line = start + i + 1
            if derived:
                errors.append("[derived] %s: line %d is %r, want %r"
                              % (path, line, h, w))
            elif i == 1 and h is not None and "Copyright" in h:
                errors.append("[holder] %s: line %d is %r, want %r"
                              % (path, line, h, w))
            else:
                errors.append("[banner] %s: line %d is %r, want %r"
                              % (path, line, h, w))
            break
        rest = lines[start + len(want):]
        for n, ln in enumerate(rest, start + len(want) + 1):
            body = ln.strip()
            if not body.startswith(COMMENT):
                continue
            if body in banner(path) or body in split.BANNER or \
                    HIGHS_BOX_TEXT in body or LICENCE_LINE.search(body):
                errors.append("[second] %s: line %d repeats a banner or "
                              "licence line: %r" % (path, n, body))
                break
        for n, ln in enumerate(lines, 1):
            if AUTHOR.search(ln) and ln.lstrip().startswith(COMMENT):
                errors.append("[author] %s: line %d has an @author tag"
                              % (path, n))
                break
    return errors


def self_test(files, rows):
    """Each mutation of the real files must fail with its rule; the
    unmutated files must pass."""
    plain = "beers/core/version.cpp"
    script = "beers/check/check_layers.py"
    build = "beers/check/CMakeLists.txt"
    forked = "beers/bnb/NodeQueue.cpp"
    portions = "beers/lp_data/HighsSimplex.cpp"
    boxed = "beers/bnb/TreeSearchDriver.cpp"
    unmod = split.UNMODIFIED_FILES[0][0]

    def edit(path, old, new):
        assert old in files[path], (path, old)
        return dict(files, **{path: files[path].replace(old, new, 1)})

    def append(path, text):
        return dict(files, **{path: files[path] + text})

    c_banner = "\n".join(split.BANNER)
    # The "#" form, written out here and not through banner(): a check
    # that wants one form for every language fails on these files.
    hash_banner = "\n".join("#" + ln[2:] for ln in split.BANNER)
    highs_box = "\n".join(split.HIGHS_BOX)
    mutations = [
        ("a C++ file without the banner", "banner",
         edit(plain, c_banner + "\n", "")),
        ("a C++ file with the banner below its description", "banner",
         edit(plain, c_banner + "\n", "// version\n" + c_banner + "\n")),
        ("a Python file without the banner", "banner",
         edit(script, hash_banner + "\n", "")),
        ("a Python file with the banner above its #! line", "banner",
         dict(files, **{script: hash_banner + "\n" + files[script].replace(
             hash_banner + "\n", "", 1)})),
        ("a CMake file with the C++ banner", "banner",
         edit(build, hash_banner, c_banner)),
        ("the earlier one-line licence form", "banner",
         edit(plain, c_banner, "// Available under the MIT License; see "
              "LICENSE.")),
        ("a holder line without one of the holders", "holder",
         edit(plain, split.BANNER[1], split.BANNER[1].replace(
             ", Henri Lefebvre", ""))),
        ("a holder line of another year", "holder",
         edit(plain, split.BANNER[1], split.BANNER[1].replace("2026",
                                                              "2025"))),
        ("a second banner", "second", append(plain, "\n" + c_banner + "\n")),
        ("a HiGHS banner in a Beers file", "second",
         edit(plain, c_banner + "\n", c_banner + "\n" + highs_box + "\n")),
        ("the HiGHS banner's title line in a Beers file", "second",
         edit(plain, c_banner + "\n", c_banner + "\n" + split.HIGHS_BOX[2]
              + "\n")),
        ("a leftover licence line", "second",
         append(plain, "// Available under the MIT License; see LICENSE.\n")),
        ("an @author tag in a C++ file", "author",
         append(plain, "/// @author  Somebody\n")),
        ("an @author tag in a Python file", "author",
         append(script, "# @author Somebody\n")),
        ("a class F file without its derivation line", "derived",
         edit(forked, split.DERIVED % (split.F_RELEASE,
                                       "highs/mip/HighsNodeQueue.cpp")
              + "\n", "")),
        ("a class F file without the HiGHS banner", "derived",
         edit(forked, highs_box + "\n", "")),
        ("a class F file with an altered HiGHS banner", "derived",
         edit(forked, split.HIGHS_BOX[2], split.HIGHS_BOX[2].replace(
             "HiGHS", "HIGHS"))),
        ("a class F file with only the Beers banner", "derived",
         edit(forked, "\n".join(split.derived_head(
             forked, split.DERIVED % (split.F_RELEASE,
                                      "highs/mip/HighsNodeQueue.cpp"),
             True)), c_banner)),
        ("a portions file without HiGHS's notice", "derived",
         edit(portions, "\n".join(split.HIGHS_NOTICE) + "\n", "")),
        ("a portions file that drops its kept HiGHS banner", "derived",
         edit(boxed, highs_box + "\n", "")),
        ("an unmodified HiGHS file with the banner", "unmodified",
         dict(files, **{unmod: hash_banner + "\nx\n"})),
    ]
    ok = True
    for what, rule, mutated in mutations:
        errors = check(mutated, rows)
        if not any(e.startswith("[%s]" % rule) for e in errors):
            ok = False
            print("self-test: %s: no [%s] failure (%s)" % (what, rule,
                                                         errors[:2]))
    if any(re.search(r"Highs|HiGHS|HIGHS", ln) for ln in split.BANNER):
        ok = False
        print("self-test: the banner names the built-in solver")
    errors = check(files, rows)
    if errors:
        ok = False
        print("self-test: the check failed on the unmutated files: %s"
              % errors[:2])
    print("self-test: " + ("ok (%d mutations fail with their rule, the "
                           "unmutated files pass)" % len(mutations) if ok
                           else "FAILED"))
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", required=True)
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    files, rows = load(a.root)
    if files is None:
        print("banner check: skipped, not a git work tree: %s" % a.root)
        return 77
    ok = self_test(files, rows) if a.self_test else True
    errors = check(files, rows)
    for e in errors:
        print(e)
    print("banner check: %d files; %s" % (len(files),
                                          "FAILED" if errors else "ok"))
    return 0 if ok and not errors else 1


if __name__ == "__main__":
    sys.exit(main())
