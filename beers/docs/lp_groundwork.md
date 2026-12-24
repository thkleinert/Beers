# LP and simplex groundwork

Changes Beers makes to HiGHS code **below** the MIP layer — in `Highs`, `HEkk`, the simplex
NLA, the build, the MPS reader and the LP relaxation's cut handling. Most are active on
**every** model the solver builds, including its LPs and MIPs without complementarity pairs.

The in-tree LP solver (`simplex/`, `lp_data/` and `util/` of `third_party/highs/highs/`, with the forked `Highs.h`, `Highs.cpp`, `HighsInterface.cpp`, `HighsLp.h` and `BeersOptions.{h,cpp}` of `beers/lp_data/`) is
pristine HiGHS 1.15.1 plus work counters, three correctness fixes, a debug-level gate and the
bilevel/MIP functionality. [untuned_lp_side.md](untuned_lp_side.md) lists every one of those
changes and the agreement check against pristine 1.15.1; it is the file to read when auditing
the LP solver for divergence from upstream. This note covers the pieces around it.

---

## 1. Work counters

- **`cumulativeSyntheticTick()`** — exposes cumulative simplex work (HFactor's
  `count_pivot*20 + count_entry*10`, pristine's per-INVERT tick accounting summed without
  the reset) so callbacks can gate on "how far has the search got" without consulting the
  wall clock. This is the unit the whole deterministic mode is built on; see
  [`determinism.md`](determinism.md) for why ticks beat LP iterations by ~13× as a time
  proxy. The scan, presolve and postsolve work counters beside it are listed in
  [untuned_lp_side.md](untuned_lp_side.md).

## 2. Debug-check cost

`HSimplexNla::debugCheckData` deep-copies the LP (`O(nnz)`) and compares the whole matrix
against the factor's copy. It is called from every `HEkk::solve()`, which for a MIP means
every node re-solve, so it returns immediately below `kHighsDebugLevelCheap`. In
pristine 1.15.1 a failed check makes `HEkk::solve` return an error; at the default debug
level 0 the gate skips that exit too
([untuned_lp_side.md](untuned_lp_side.md)).

## 3. Cut lifetime in the LP relaxation — `LpRelaxation.{h,cpp}`, `HighsCutPool.{h,cpp}`

The complementarity separators add and retract cuts far more dynamically than upstream
separators do, which exposed lifetime gaps:

- **No node-local cuts.** The relaxation holds no cuts owned by a subtree and unwound on
  backtrack: such a mechanism measured at parity with it switched off.
- **Deferred retraction** (`HighsCutPool`). A separator may retract a cut that is still in the
  LP. An in-LP cut has age `-1` and is never selected, so marking it takes it out of
  circulation immediately; the actual deletion is deferred to `lpCutRemoved` or
  `performAging`.
- **`rowBoundsLocallyModified`.** Not a performance change but a correctness guard that lives
  here: a dual proof built while a row bound is pinned node-locally (row-active
  complementarity branching) must not be stored globally. Without it, the search prunes the
  whole tree. See [`implementation_details.md`](implementation_details.md).

## 4. Build-level: `-fno-semantic-interposition`

**`beers/CMakeLists.txt`**, applied to the `libbeers` target under GCC/Clang on Unix other than macOS.

Shared `libbeers` defaults to semantic interposition on GCC, which forces calls to exported
functions through the PLT and blocks inlining and optimizing them — LTO respects it too. The
node-LP hot path is call- and branch-bound (`HVector`/`HFactor` method calls across
translation units), so allowing intra-library inlining is the right-shaped win.

This is **FP-safe**: it enables inlining, not fast-math, and produces no FMA contraction
without `-march`, so results are **bit-identical** — unlike `-march=native`. On the
benchmark set (300 s, one thread) a build without it is slower at default settings and
under the literature preset, and every instance solved in both builds has the same node
and LP iteration counts. Clang accepts it as a no-op.

## 5. MPS reading — `third_party/highs/highs/io/HMpsFF.cpp`, `third_party/highs/highs/util/stringutil.cpp`

Free-format MPS parsing, unrelated to bilevel except that large instances made it visible:

- Scan for a word and its end position **once** rather than twice.
- Reject words that cannot be section keywords cheaply, before the full keyword comparison
  sequence in `checkFirstWord`.
- Look up each row name of the COLUMNS section **once**.
- Read the clock every 1024 lines rather than per line — reading it costs more than parsing a
  line. The time limit can be overrun by the time to read 1024 lines, which for the largest
  files seen so far is under a millisecond.
- A character-membership table for whitespace scanning (`stringutil.cpp`).
- A number is a whole word in the grammar of `util/ClassicLocale.h` (a decimal number with an
  optional sign and exponent, the Fortran exponent letter `d`/`D`, `inf` and `infinity`); any
  other word where the reader takes a number (`1,5`, `1.5abc`, `NaN`) is an error naming the
  line, the section and the word.  A cost, matrix or quadratic coefficient is finite: `inf`
  and a number beyond the range of double are refused there and are numbers of the
  right-hand side, the ranges and the bounds only; the objective row's right-hand side is
  the objective constant and must be finite.  The optional value of an MI, PL, BV or FR
  bound is read as a number and ignored.  The LP reader, the solution file reader and the
  `.aux` parser read their numbers through the same grammar.
- One reader reads every MPS file: the free-format reader, which also reads a file in the
  fixed column layout whose names contain no space.  A line is a list of words separated by
  blanks or tabs; `$` is a character of a name, and no section has in-line comments.  The
  lines each section reads (`[ ]` optional):

  | Section | Line |
  |---|---|
  | ROWS | `type row`, type `N`, `L`, `G` or `E`; the first `N` row is the objective, the others are free rows whose entries are ignored |
  | COLUMNS | `column row value [row value]`, or `marker 'MARKER' 'INTORG'` / `'INTEND'` |
  | RHS | `[set] row value [row value]`; on the objective row the value is the negated objective constant; on a free N row it is ignored with a warning naming the line |
  | RANGES | `set row value [row value]`; a range on an N row is ignored with a warning |
  | BOUNDS | `type [set] column value` for `UP`, `LO`, `FX`, `LI`, `UI`, `SI` and `SC`; `type [set] column [value]` for `MI`, `PL`, `BV` and `FR`, whose value is ignored; the column is one of the COLUMNS section |

  An RHS line has no set name when its first word is a row of the model, a BOUNDS line none
  when the word after the type is a column.  What breaks these lines is an error naming
  the line:

  | Section | Error | Error with the advice on spaces | Warning |
  |---|---|---|---|
  | ROWS | -- | text after the row name | -- |
  | COLUMNS | a row that ROWS does not define | text after the last field; an undefined row followed by a word that is not a number, or on a line of other than 3 or 5 words; no value after a row name; a value that does not start like a number | -- |
  | RHS | a row that ROWS does not define | text after the last field; an undefined row followed by a word that is not a number, or on a line of other than 2 to 5 words | a right-hand side of a free N row: ignored |
  | RANGES | a row that ROWS does not define | text after the last field; an undefined row followed by a word that is not a number, or on a line of other than 3 or 5 words | a range on an N row: ignored |
  | BOUNDS | a column that COLUMNS does not define | text after the last field (a word that is not a number after an `MI`, `PL`, `BV` or `FR` column); an undefined column followed by a word that is not a number, or by more than one word | -- |

  A row name with a space ends in the ROWS error, and a column, RHS, RANGES or bound set
  name with one space mostly in an error of its section: its line has one word too many.
  Two cases read wrongly without a message:

  - a name with two or more spaces whose words are row names and numbers of the model (a
    column `X 1 2` on a line `X 1 2 R 3.0` of a model with rows `1` and `R`);
  - an `MI`, `PL`, `BV` or `FR` bound on a column with one space whose second word is a
    number, when a column named by the first word exists (`FR BND Y 2`, meant for a column
    `Y 2`, sets the column `Y` free: the `2` reads as the ignored value).  Such a column
    can only appear in BOUNDS, since COLUMNS refuses its name; without a column `Y` the line
    is the error of an undefined column.

  A warning in any section makes the read a warning.  QUADOBJ, QMATRIX, QSECTION, QCMATRIX,
  CSECTION and SOS do not check for these cases, and add a column they name that COLUMNS
  does not define.  The advice says that MPS names cannot
  contain spaces and that the blanks are to be replaced (for example with `_`) in the MPS
  file and, for a bilevel instance, in the `.aux` file:

  ```
  MPS file line 4, ROWS section: text "1" after the row name "c". MPS names cannot contain spaces: replace the blanks in the names (for example with "_") in the MPS file and, for a bilevel instance, in the .aux file
  MPS file line 7, COLUMNS section: row "R2" is not defined in the ROWS section
  MPS file line 7, COLUMNS section: row "A" is not defined in the ROWS section and the line has 6 words, as if a name contained a space. MPS names cannot contain spaces: [...]
  MPS file line 6, COLUMNS section: "1" is not a row name and "obj" after it is not a number, as if a name contained a space. MPS names cannot contain spaces: [...]
  MPS file line 10, BOUNDS section: text "4.0" after the last field, as if a name contained a space. MPS names cannot contain spaces: [...]
  MPS file line 6, COLUMNS section: no value after the row name "R1": a missing value, or a name that contains a space. MPS names cannot contain spaces: [...]
  MPS file line 7, COLUMNS section: cannot convert "R1" to a number, as if a name contained a space. MPS names cannot contain spaces: [...]
  MPS file line 8, BOUNDS section: column "Z" is not defined in the COLUMNS section
  MPS file line 10, BOUNDS section: column "1" is not defined in the COLUMNS section, as if a name contained a space. MPS names cannot contain spaces: [...]
  ```

  The `.aux` parser refuses a variable line with more than a name and a coefficient, and a
  follower row name with a space is not found in the model, with the same advice.

  What other solvers do with a name that contains a space (from their documentation or
  reader source; a blank cell is not documented):

  | Solver | Fixed format | Free format |
  |---|---|---|
  | Gurobi (detects the format) | read by column, the space is part of the name ([model formats](https://docs.gurobi.com/projects/optimizer/en/current/reference/fileformats/modelformats.html)) | names may not contain spaces |
  | IBM CPLEX | one whitespace-separated format: names contain no blanks ([MPS records](https://www.ibm.com/docs/en/SSSA5P_20.1.0/ilog.odms.cplex.help/CPLEX/FileFormats/topics/MPS_records.html)) | the same |
  | MOSEK | | names contain no blanks ([MPS format](https://docs.mosek.com/latest/capi/mps-format.html)) |
  | SCIP (`reader_mps.c`) | read by column, each inner blank becomes `_` | split at the blank |
  | CoinUtils, CBC and CLP (`CoinMpsIO.cpp`) | read by column, the blanks are deleted | split at the blank |
  | GLPK (`api/mps.c`) | read by column, the blanks are deleted | split at the blank, an error |
  | OR-Tools (`mps_reader_template.cc`) | read by column, the space is kept | split at the blank |
  | lp_solve (`lp_MPS.c`) | read by column, the space is kept | split at the blank |

  The readers that read such a name by column give it three spellings, and two of them can
  merge it with another name (`X 1` and `X1`); a name in the `.aux` file of a bilevel
  instance has to match the model's.
---

## Auditing this layer

The LP solver itself is audited through [untuned_lp_side.md](untuned_lp_side.md). The
surfaces here, in rough order of risk:

| Change | Risk | Argument for result-preservation |
|---|---|---|
| Debug-check gate (§2) | Low | Skips a check (and pristine's error exit when it fails); a solve whose check passes is unchanged |
| `-fno-semantic-interposition` (§4) | Low | Inlining only; bit-identical measured |
| MPS reader (§5) | Low | Parsing only; no numerical path |
| Work counters (§1) | None for the LP | Counted only; the MIP's deterministic budgets read them |

The LP agreement tests `beers_untuned_lp_agreement_{run,optimizelp}` compare the in-tree LP
solver with pristine 1.15.1 on a sequence of LP solves (CI configures with
`BEERS_PRISTINE_LP_REFERENCE=ON`). No automated check compares the fork's MIP solver with
upstream HiGHS on a non-bilevel MIP benchmark — see "No CI comparison with upstream on MIP
models" in [`../../third_party/highs/VENDORED.md`](../../third_party/highs/VENDORED.md#no-ci-comparison-with-upstream-on-mip-models).

## Related

- [`untuned_lp_side.md`](untuned_lp_side.md) — the in-tree LP solver against pristine 1.15.1.
- [`determinism.md`](determinism.md) — the tick unit, and why wall-clock budgets are irreproducible.
- [`lambda_cleanup.md`](lambda_cleanup.md) — the MIP-side answer to dual degeneracy.
