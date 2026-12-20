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
               licence line and no HiGHS banner line appears in a comment
               of a file outside its opening notice.
  [foreign]    No comment outside the opening notice holds a copyright
               statement ("Copyright" with "(c)", the sign or a year) or an
               SPDX licence tag.
  [author]     No comment of a file in scope holds an author tag (the
               Doxygen tag with "@" or a backslash, anywhere in a comment,
               or "Author:" at its start): the banner and the top-level
               AUTHORS file state the authorship.
  [unmodified] The files of UNMODIFIED_FILES (HiGHS files Beers uses
               unchanged) carry no Beers banner.
  [kind]       Every tracked file under beers/ and cmake/ is of a kind in
               scope or a data file (DATA_EXT, DATA_NAMES, DATA_BASENAMES);
               a file of any other kind fails, an extensionless file that
               starts with "#!" too, so a new kind of source file cannot
               go without the banner unnoticed.

Comments are read per language (comments): in C and C++ the text after //
and inside /* */, outside string and character literals; in Python the
comment tokens; elsewhere the text after an unquoted #.  Text in strings is
not read, so the tools that hold the banner and the tags as data pass.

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

The files are those git tracks; outside a git work tree of Beers, or when
git tracks no file in scope below --root (an untracked copy inside another
repository), the check exits 77 (skipped).  --self-test first checks that each mutation of the real files
fails with the rule it breaks and that the unmutated files pass.

Exit 0 on success, 1 otherwise.
"""

import argparse
import functools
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
# An author tag in any spelling: the Doxygen tag with "@" or a backslash
# anywhere in a comment, or the word followed by a colon at its start.
AUTHOR = re.compile(r"[@\\]author\b|^[\s/*#!-]*author\s*:", re.I)
# A copyright statement (the word with "(c)", the sign or a year) or an
# SPDX licence tag.
FOREIGN = re.compile(r"\bcopyright\s*(?:\(c\)|\u00a9|\d{4})|"
                     r"SPDX-License-Identifier", re.I)
# Kinds of tracked file under the Beers paths that hold no code: they need
# no banner.  Any other kind there fails [kind], so a source file of a kind
# this check does not know (.cc, .hh, .h.in, an extensionless script) is
# not passed over silently.
DATA_EXT = (".md", ".mps", ".aux", ".blpd", ".gz", ".sol", ".txt", ".tsv",
            ".supp")
DATA_NAMES = ("beers/VERSION",)
DATA_BASENAMES = (".clang-format",)
OWNED = ("beers/", "cmake/")


def in_scope(path, klass):
    if path.startswith(VENDORED):
        return klass in ("W", "H") and path.endswith(KINDS)
    if not (path.startswith("beers/") or path.startswith("cmake/")
            or "/" not in path):
        return False
    return path.endswith(KINDS) or os.path.basename(path) == "CMakeLists.txt"


def owned_kind(path, first_line):
    """For a tracked file under OWNED: "source" (in scope), "data", or None
    for a kind this check does not know."""
    base = os.path.basename(path)
    if path.endswith(KINDS) or base == "CMakeLists.txt":
        return "source"
    if path in DATA_NAMES or base in DATA_BASENAMES:
        return "data"
    if first_line.startswith("#!"):
        return None
    if base.endswith(DATA_EXT):
        return "data"
    return None


@functools.lru_cache(maxsize=None)
def comments(path, text):
    """The comments of text, as (line number, comment text): the text after
    // and inside /* */ in C and C++ (outside string and character
    literals), the comment tokens of Python, and the text after an unquoted
    # elsewhere.  Strings are not comments: the tools that hold banner and
    tag texts as data are not caught."""
    out = []
    if path.endswith(".py"):
        import io
        import tokenize
        try:
            for tok in tokenize.generate_tokens(io.StringIO(text).readline):
                if tok.type == tokenize.COMMENT:
                    out.append((tok.start[0], tok.string.lstrip("#")))
        except (tokenize.TokenError, IndentationError, SyntaxError):
            pass
        return out
    if split.comment_marker(path) == "#":
        for n, ln in enumerate(text.split("\n"), 1):
            quote = None
            for i, ch in enumerate(ln):
                if quote:
                    if ch == "\\":
                        continue
                    if ch == quote:
                        quote = None
                elif ch in "\"'" and not path.endswith((".cmake",
                                                        "CMakeLists.txt",
                                                        ".cmake.in")):
                    quote = ch
                elif ch == '"':
                    quote = ch
                elif ch == "#":
                    out.append((n, ln[i + 1:]))
                    break
        return out
    i, n, line = 0, len(text), 1
    while i < n:
        ch = text[i]
        if ch == "\n":
            line += 1
            i += 1
        elif text.startswith("//", i):
            j = text.find("\n", i)
            j = n if j < 0 else j
            out.append((line, text[i + 2:j]))
            i = j
        elif text.startswith("/*", i):
            j = text.find("*/", i + 2)
            j = n if j < 0 else j
            for k, part in enumerate(text[i + 2:j].split("\n")):
                out.append((line + k, part))
            line += text.count("\n", i, j)
            i = j + 2
        elif ch == "R" and text.startswith('"', i + 1) and (
                i == 0 or not (text[i - 1].isalnum() or text[i - 1] == "_")):
            m = re.match(r'R"([^ ()\\\t\n]{0,16})\(', text[i:])
            if not m:
                i += 1
                continue
            end = text.find(")" + m.group(1) + '"', i + m.end())
            end = n if end < 0 else end + len(m.group(1)) + 2
            line += text.count("\n", i, end)
            i = end
        elif ch in "\"'":
            j = i + 1
            while j < n and text[j] != ch and text[j] != "\n":
                j += 2 if text[j] == "\\" else 1
            i = j + 1
        else:
            i += 1
    return out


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
    """The files in scope (path -> text), the manifest classes and the other
    tracked files under OWNED (path -> first line), or None outside a git
    work tree."""
    try:
        out = subprocess.run(["git", "-C", root, "ls-files", "-z"],
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                             check=True).stdout.decode()
    except (OSError, subprocess.CalledProcessError):
        return None, None, None
    if not os.path.isfile(os.path.join(root, split.MANIFEST)):
        return None, None, None
    rows = classes(root)
    files, others = {}, {}
    for p in out.split("\0"):
        full = os.path.join(root, p)
        if not p or not os.path.isfile(full):
            continue
        if in_scope(p, rows.get(p, ("-",))[0]):
            with open(full, encoding="utf-8", errors="replace") as fh:
                files[p] = fh.read()
        elif p.startswith(OWNED):
            with open(full, "rb") as fh:
                others[p] = fh.readline(200).decode("utf-8", "replace")
    return files, rows, others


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


def check(files, rows, others=None):
    errors = []
    for path, first in sorted((others or {}).items()):
        if owned_kind(path, first) is None:
            errors.append("[kind] %s: a file of a kind this check does not "
                          "know; give it the banner and a kind (KINDS) or "
                          "list it as data (DATA_EXT, DATA_NAMES)" % path)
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
        head_end = start + len(want)
        notes = comments(path, files[path])
        for n, text in notes:
            if n <= head_end:
                continue
            body = lines[n - 1].strip()
            if body in banner(path) or body in split.BANNER or \
                    HIGHS_BOX_TEXT in text or LICENCE_LINE.search(text):
                errors.append("[second] %s: line %d repeats a banner or "
                              "licence line: %r" % (path, n, body))
                break
            if FOREIGN.search(text):
                errors.append("[foreign] %s: line %d holds a copyright or "
                              "licence statement of its own: %r"
                              % (path, n, body))
                break
        for n, text in notes:
            if AUTHOR.search(text):
                errors.append("[author] %s: line %d has an author tag"
                              % (path, n))
                break
    return errors


def self_test(files, rows, others):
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
        ("a foreign copyright line below the banner", "foreign",
         append(plain, "// Copyright (c) 2025 Somebody Else\n")),
        ("a second SPDX tag", "foreign",
         append(plain, "// SPDX-License-Identifier: GPL-2.0-only\n")),
        ("a foreign copyright line in a Python comment", "foreign",
         append(script, "# Copyright 2024 Somebody Else\n")),
        ("a second copyright line in a derived file", "foreign",
         append(forked, "/* Copyright (c) 2025 Somebody Else */\n")),
        ("a backslash author tag", "author",
         append(plain, "/// \\author  Somebody\n")),
        ("an Author: line in a header comment", "author",
         append(plain, "// Author: Somebody\n")),
        ("an author tag after code", "author",
         append(plain, "static int x;  // @author Somebody\n")),
        ("an author tag in a /** */ block without leading stars", "author",
         append(plain, "/**\n   @author Somebody\n*/\n")),
        ("an author tag in a CMake comment", "author",
         append(build, "set(X 1)  # @author Somebody\n")),
    ]
    other_mutations = [
        ("a .cc source file", "beers/core/extra.cc", "int x;\n"),
        ("a .hh header", "beers/core/extra.hh", "int x;\n"),
        ("an .ipp file", "beers/core/extra.ipp", "int x;\n"),
        ("a .bash script", "beers/tools/extra.bash", "#!/bin/bash\n"),
        ("a configured header template", "beers/core/extra.h.in",
         "#define X @X@\n"),
        ("an extensionless script", "beers/tools/extra", "#!/bin/sh\n"),
        ("a data file that starts with #!", "beers/check/extra.txt",
         "#!/bin/sh\n"),
    ]
    controls = [
        ("an author tag inside a string", dict(files, **{
            plain: files[plain] + 'static const char* s = "@author";\n'}),
         others),
        ("an instance file", files, dict(others, **{
            "beers/check/instances/extra.mps": "NAME x\n"})),
    ]
    ok = True
    for what, rule, mutated in mutations:
        errors = check(mutated, rows, others)
        if not any(e.startswith("[%s]" % rule) for e in errors):
            ok = False
            print("self-test: %s: no [%s] failure (%s)" % (what, rule,
                                                         errors[:2]))
    for what, path, first in other_mutations:
        errors = check(files, rows, dict(others, **{path: first}))
        if not any(e.startswith("[kind] %s" % path) for e in errors):
            ok = False
            print("self-test: %s: no [kind] failure (%s)" % (what,
                                                            errors[:2]))
    for what, mutated, mutated_others in controls:
        errors = check(mutated, rows, mutated_others)
        if errors:
            ok = False
            print("self-test: the check failed on %s: %s" % (what,
                                                            errors[:2]))
    if any(re.search(r"Highs|HiGHS|HIGHS", ln) for ln in split.BANNER):
        ok = False
        print("self-test: the banner names the built-in solver")
    errors = check(files, rows, others)
    if errors:
        ok = False
        print("self-test: the check failed on the unmutated files: %s"
              % errors[:2])
    print("self-test: " + ("ok (%d mutations fail with their rule, %d "
                           "controls and the unmutated files pass)"
                           % (len(mutations) + len(other_mutations),
                              len(controls)) if ok else "FAILED"))
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", required=True)
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    files, rows, others = load(a.root)
    if files is None:
        print("banner check: skipped, not a git work tree of Beers: %s"
              % a.root)
        return 77
    if not files:
        print("banner check: skipped, git tracks no file of Beers below %s "
              "(an untracked copy inside another repository?)" % a.root)
        return 77
    ok = self_test(files, rows, others) if a.self_test else True
    errors = check(files, rows, others)
    for e in errors:
        print(e)
    print("banner check: %d files; %s" % (len(files),
                                          "FAILED" if errors else "ok"))
    return 0 if ok and not errors else 1


if __name__ == "__main__":
    sys.exit(main())
