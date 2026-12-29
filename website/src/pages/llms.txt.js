// /llms.txt: a plain-text digest of the site for agents, from the same sources as the pages.
import options from "../generated/options.json";
import settings from "../generated/settings.json";
import builtin from "../generated/builtin.json";
import { taps } from "../data/taps.js";
import { flags, exitCodes, quickStart, readingList, repoUrl } from "../data/site.js";

export function GET() {
  const lines = [
    "# Beers",
    "",
    "> A Bilevel Exact and Extensible Research Solver. Solves linear bilevel problems through the KKT",
    "> reformulation with a complementarity branch-and-bound: each condition lambda_i * slack_i = 0 is a",
    "> pair on the model and is enforced by branching, with no binary indicators and no big-M. Derived from",
    "> HiGHS 1.15.1, whose presolve, MIP framework and interior point solver it uses; its own dual simplex,",
    "> Beers LP, solves the simplex LPs.",
    "> The follower is treated as continuous: its integer variables are relaxed. By default (-r lp-lp) the",
    "> leader's integer variables are relaxed too, so the result is the optimum of the continuous problem,",
    "> not of the integer one; -r mip-lp keeps the leader's integrality.",
    "",
    "## Run",
    "",
    "```",
    quickStart,
    "```",
    "",
    "Instances: an .mps or .mps.gz model plus an .aux file (BOBILib format, https://bobilib.org) naming the follower's rows,",
    "columns and objective. Pass the path without the extension. Numbers in these files, and in the model and solution files the solver writes, use a decimal point, whatever the program's locale (on Windows the files the solver writes follow the program's C locale). A number that is not one (1,5 or 1.5abc or NaN) is an error naming the line, the section and the text. Names contain no space: a name with a space in the ROWS, COLUMNS, RHS, RANGES or BOUNDS section of the MPS file is, but for two rare forms, an error naming the line, which says to replace the blanks (for example with _) in the .mps and the .aux file. An entry of a row that ROWS does not define, and a bound on a column that COLUMNS does not define, is an error too. A ranged row (two different finite sides, from a RANGES section) is refused: write it as two rows.",
    "",
    "## Flags",
    "",
    ...flags.map(([f, d, w]) => `- \`${f}\`${d ? ` (default ${d})` : ""}: ${w}`),
    "",
    "## Exit codes",
    "",
    ...exitCodes.map(([c, , m]) => `- ${c}: ${m}`),
    "",
    "## Options",
    "",
    "Set with `-o name=value`, `--options-file <path>` or `--preset <name>` (presets: `literature`).",
    "A program sets them with `setOptionValue(name, value)` on `beers::core::Solver::Options` (C++; the class `BeersOptions`, header `beers/lp_data/BeersOptions.h`) or `beers_set_option` (C); a number given as text takes a decimal point whatever the program's locale and is a whole number (1e-6 or inf; 12e or 1.5.2 is refused; an integer is digits with an optional sign in the integer range); a refused setting fails the solve.",
    "Format: name (type, default; value under --preset literature if it differs): description.",
    "",
    ...options.map((o) => {
      const lit = o.literature ? `; literature ${o.literature}` : "";
      return `- \`${o.name}\` (${o.type}, default ${o.default}${lit}): ${taps[o.name]?.what ?? o.summary}`;
    }),
    "",
    "## Settings with a value",
    "",
    "Numeric limits, named strategies and the verbose log, set the same way. Format: name (type, default, range): description.",
    "",
    ...settings.map((s) => `- \`${s.name}\` (${s.type}, default ${s.default}${s.range ? `, ${s.range}` : ""}): ${s.summary}`),
    "",
    "## General solver options",
    "",
    "The general solver options a run can set (limits, tolerances, logging and output files), the same way.",
    "",
    ...builtin.map((s) => `- \`${s.name}\` (${s.type}, default ${s.default}${s.range ? `, ${s.range}` : ""}): ${s.summary}`),
    "",
    "## Read next",
    "",
    `Source: ${repoUrl}. This digest is deliberately short; for anything beyond running the solver, read these:`,
    "",
    ...readingList.map(([name, url, what]) => `- [${name}](${url}): ${what}`),
    "",
    "## Pages",
    "",
    "- /how-its-brewed/: what runs when, and the design decisions",
    "- /tap-list/: options, presets, flags, exit codes",
    "- /brewing-history/: benchmark results per release",
    "- /spilled-batches/: measured negative results",
    "- /bar-staff/: contributors, citation, how to contribute",
    "",
  ];
  return new Response(lines.join("\n"), { headers: { "Content-Type": "text/plain; charset=utf-8" } });
}
