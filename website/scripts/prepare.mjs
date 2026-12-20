// Build-time preparation. Reads the solver's own docs so the site cannot drift from them.
//
//   1. Parses the feature-control table of beers/docs/solver_options.md into
//      src/generated/options.json and checks that every curated note in
//      src/data/taps.js still names an existing option; parses its tables of
//      the Beers settings with a value ("HiGHS options added by the fork")
//      and of the built-in solver options into src/generated/settings.json
//      and src/generated/builtin.json.
//   2. Checks the hand-written exit codes and flags of src/data/site.js against
//      the executable's sources: the live exit codes of the BeersExitCode enum
//      (beers/app/run_steps.h), and each flag and its default in the --help text
//      (beers/app/command_line.cpp).
//   3. Parses the released sections of CHANGELOG.md into src/generated/releases.json,
//      the release notes of Brewing history. The Unreleased section is skipped.
//   4. If data/runs/ holds no benchmark results yet, writes clearly flagged
//      synthetic runs to src/generated/runs/ so the charts have something to draw.
//
// Run automatically by `npm run build` and `npm run dev`.
import { readFileSync, writeFileSync, mkdirSync, readdirSync, existsSync, rmSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
import { taps } from "../src/data/taps.js";
import { exitCodes, flags } from "../src/data/site.js";
import { notes } from "../src/data/notes.js";

const here = dirname(fileURLToPath(import.meta.url));
const site = join(here, "..");
const repo = join(site, "..");
const gen = join(site, "src", "generated");
mkdirSync(gen, { recursive: true });

/* ---------- 1. options ---------- */
const doc = readFileSync(join(repo, "beers", "docs", "solver_options.md"), "utf8");
const start = doc.indexOf("\n## Feature controls");
if (start < 0) throw new Error("solver_options.md: no '## Feature controls' section");
const end = doc.indexOf("\n## ", start + 5);
const section = doc.slice(start, end < 0 ? undefined : end);

const plain = (md) =>
  md
    .replace(/\[([^\]]+)\]\([^)]*\)/g, "$1")
    .replace(/\*\*/g, "")
    .replace(/`/g, "")
    .replace(/\\\|/g, "|")
    .replace(/\s+/g, " ")
    .trim();
const firstSentence = (text) => {
  // drop history lead-ins such as "Added 2026-10 (issue #3)." or "(The lane had ...)"
  text = text.replace(/^(Added [\d-]+[^.]*\.\s*)/, "").replace(/^\([^)]*\)\s*/, "");
  // The first full stop outside brackets, at least 30 characters in: a stop
  // inside "(...)" or "[...]" does not end the sentence.
  let s = text, depth = 0;
  for (let i = 0; i < text.length; i++) {
    const c = text[i];
    if (c === "(" || c === "[") depth++;
    else if ((c === ")" || c === "]") && depth > 0) depth--;
    else if (c === "." && depth === 0 && i >= 29 && (i + 1 === text.length || /\s/.test(text[i + 1]))) {
      s = text.slice(0, i + 1);
      break;
    }
  }
  if (s.length > 240) s = s.slice(0, 237).replace(/\s+\S*$/, "") + "…";
  return s;
};

// Split a markdown table row on `|`, ignoring escaped pipes and pipes inside code spans.
function splitRow(line) {
  const cells = [];
  let cur = "", inCode = false;
  for (let i = 0; i < line.length; i++) {
    const c = line[i];
    if (c === "\\" && line[i + 1] === "|") { cur += "\\|"; i++; continue; }
    if (c === "`") inCode = !inCode;
    if (c === "|" && !inCode) { cells.push(cur.trim()); cur = ""; continue; }
    cur += c;
  }
  cells.push(cur.trim());
  return cells.slice(1, -1);
}

const options = [];
for (const line of section.split("\n")) {
  if (!line.startsWith("| `bilevel_")) continue;
  // Option | Type | Default | literature | Replaces | Gate | Verdict | Meaning
  const cells = splitRow(line);
  if (cells.length < 8) throw new Error(`solver_options.md: short row: ${line.slice(0, 80)}`);
  const [name, type, def, literature] = cells.map(plain);
  const meaning = plain(cells[cells.length - 1]);
  options.push({
    name,
    type,
    default: def,
    literature: /^[–-]$/.test(literature) ? null : literature,
    summary: firstSentence(meaning),
  });
}
if (options.length < 10) throw new Error(`solver_options.md: parsed only ${options.length} options`);

const known = new Set(options.map((o) => o.name));
const stale = Object.keys(taps).filter((n) => !known.has(n));
if (stale.length) {
  throw new Error(
    `src/data/taps.js has notes for options that solver_options.md no longer lists: ${stale.join(", ")}`,
  );
}
// The doc's literature column must match the preset itself, or the tap list misstates it.
const presets = readFileSync(join(repo, "beers", "app", "presets.cpp"), "utf8");
const preset = Object.fromEntries([...presets.matchAll(/\{"(bilevel_\w+)",\s*"([^"]*)"\}/g)].map((m) => [m[1], m[2]]));
// The preset's one option outside the feature-control table (as in
// beers/check/check_presets.py): checked on its own, not against the column.
const extra = { bilevel_complementarity_branching_point: "node" };
for (const [n, v] of Object.entries(extra)) {
  if (preset[n] !== v) throw new Error(`literature preset must set ${n}=${v} (presets.cpp ${preset[n] ?? "unset"})`);
  delete preset[n];
}
const column = Object.fromEntries(options.filter((o) => o.literature).map((o) => [o.name, o.literature]));
const drift = [...new Set([...Object.keys(preset), ...Object.keys(column)])]
  .filter((n) => preset[n] !== column[n])
  .map((n) => `${n} (presets.cpp ${preset[n] ?? "unset"}, solver_options.md ${column[n] ?? "unset"})`);
if (drift.length) throw new Error(`literature preset and solver_options.md disagree: ${drift.join("; ")}`);
writeFileSync(join(gen, "options.json"), JSON.stringify(options, null, 1));

// The options with a value: the tables "HiGHS options added by the fork"
// (the Beers settings: numeric limits, named strategies, the verbose log)
// and "Built-in solver options", which TestFeatureControls checks against
// the option records.
function valueTable(section, prefix, file, minimum) {
  const head = `\n## ${section}`;
  const at = doc.indexOf(head);
  if (at < 0) throw new Error(`solver_options.md: no '## ${section}' section`);
  const stop = doc.indexOf("\n## ", at + 5);
  const table = doc.slice(at, stop < 0 ? undefined : stop);
  const rows = [];
  for (const line of table.split("\n")) {
    if (!/^\| `[A-Za-z0-9_]+` \|/.test(line) || line.startsWith("| `bilevel_") !== (prefix === "bilevel_")) continue;
    const cells = splitRow(line);
    if (cells.length < 5) throw new Error(`solver_options.md: short row: ${line.slice(0, 80)}`);
    const [name, type, def, range] = cells.map(plain);
    rows.push({
      name,
      type,
      default: def,
      range: /^[–-]+$/.test(range) ? null : range,
      summary: firstSentence(plain(cells[cells.length - 1])),
    });
  }
  if (rows.length < minimum) throw new Error(`solver_options.md: parsed only ${rows.length} rows of '${section}'`);
  writeFileSync(join(gen, file), JSON.stringify(rows, null, 1));
  return rows;
}
const settings = valueTable("HiGHS options added by the fork", "bilevel_", "settings.json", 5);
const builtin = valueTable("Built-in solver options", "", "builtin.json", 40);

/* ---------- 2. exit codes and flags ---------- */
// The Tap list's flag and exit-code tables are hand-written; the solver's source is the truth:
// the exit codes are the BeersExitCode enum of beers/app/run_steps.h, the --help text is the
// usage_string initializer of RunSettings's constructor in beers/app/command_line.cpp.
const runSteps = readFileSync(join(repo, "beers", "app", "run_steps.h"), "utf8");
const commandLine = readFileSync(join(repo, "beers", "app", "command_line.cpp"), "utf8");
{
  const problems = [];
  // Live exit codes: every BeersExitCode value whose comment does not say it is never produced.
  // Each entry runs from its name to the next one, so a wrapped comment stays with it;
  // commented-out lines are dropped first.
  const enumBody = runSteps.match(/enum BeersExitCode[^{]*\{([\s\S]*?)\};/)?.[1];
  if (!enumBody) throw new Error("run_steps.h: no BeersExitCode enum");
  const code = enumBody.replace(/^\s*\/\/.*$/gm, "");
  const entries = [...enumBody.matchAll(/(kExit\w+)\s*=\s*(\d+)[\s\S]*?(?=\bkExit\w+\s*=|$)/g)];
  const live = entries
    .filter((m) => new RegExp(`\\b${m[1]}\\s*=`).test(code))
    .filter((m) => !/not\s+(?:\/\/\s*)?currently\s+(?:\/\/\s*)?produced/.test(m[0]))
    .map((m) => Number(m[2]));
  if (!live.includes(0) || live.length < 5) throw new Error(`run_steps.h: parsed only ${live.length} live exit codes`);
  const listed = exitCodes.map(([c]) => c);
  const missing = live.filter((c) => !listed.includes(c));
  const extra = listed.filter((c) => !live.includes(c));
  if (missing.length) problems.push(`exit codes the solver returns but the site omits: ${missing.join(", ")}`);
  if (extra.length) problems.push(`exit codes the site lists but the solver never returns: ${extra.join(", ")}`);

  // Flags: the --help text is the usage_string member initializer of the RunSettings
  // constructor, up to the ')' that closes it before the constructor's body.
  const init = commandLine.match(/^RunSettings::RunSettings\([^)]*\)\s*:\s*usage_string\(([\s\S]*?)\)\s*\{/m)?.[1];
  if (!init) throw new Error("command_line.cpp: no usage_string initializer in the RunSettings constructor");
  const unescape = (t) => t.replace(/\\(.)/g, (_, c) => ({ n: "\n", t: "    " })[c] ?? c);
  const usage = [...init.matchAll(/"((?:[^"\\]|\\.)*)"/g)].map((m) => unescape(m[1])).join("").replace(/\t/g, "    ").split("\n");
  // A flag line is "  -x, --long <arg>  text" or "      --long  text" (indent under 8);
  // deeper-indented lines continue the flag above.
  const help = new Map();
  let cur = null;
  for (const line of usage) {
    const m = line.match(/^ {2,7}(?:(-\w), +)?(--[\w-]+)/);
    if (m) {
      cur = { text: line };
      if (m[1]) help.set(m[1], cur);
      help.set(m[2], cur);
    } else if (cur && /^ {8,}\S/.test(line)) cur.text += " " + line.trim();
    else cur = null;
  }
  if (!help.has("--help") || !help.has("--instance") || new Set(help.values()).size < 10) {
    throw new Error(`command_line.cpp: parsed only ${new Set(help.values()).size} flags from the --help text`);
  }
  const esc = (v) => v.replace(/[.*+?^${}()|[\]\\]/g, "\\$&");
  for (const [flag, dflt] of flags) {
    const name = flag.split(" ")[0];
    const entry = help.get(name);
    if (!entry) {
      problems.push(`flag ${name} is not in beers --help`);
      continue;
    }
    if (!dflt || dflt === "none") continue;
    // The value stands alone (not part of a longer token) next to "default", or is "(required)".
    const v = `(?<![\\w.+-])${esc(dflt)}(?![\\w.+-])`;
    const forms = dflt === "required" ? [`\\(required\\)`] : [`${v}\\s*\\(default\\)`, `\\(default:?\\s*${v}`];
    if (!forms.some((f) => new RegExp(f).test(entry.text))) {
      problems.push(`flag ${name}: the site says default ${dflt}, beers --help says: ${entry.text.trim()}`);
    }
  }
  if (problems.length) throw new Error(`src/data/site.js disagrees with beers/app/run_steps.h and command_line.cpp:\n  ${problems.join("\n  ")}`);
}

/* ---------- 3. release notes ---------- */
// A released section is "## beers-vX.Y.Z - YYYY-MM-DD" (Keep a Changelog brackets
// allowed), optionally split into "### Group" lists of "- " items; an item's
// indented continuation lines belong to it.
const changelog = readFileSync(join(repo, "CHANGELOG.md"), "utf8");
const releases = [];
let release = null, group = null, item = null;
for (const line of changelog.split("\n")) {
  if (line.startsWith("## ")) {
    item = null;
    group = null;
    const head = line.slice(3).trim();
    if (/^\[?unreleased\]?$/i.test(head)) { release = null; continue; }
    const m = head.match(/^\[?(beers-v\d+\.\d+\.\d+(?:-[\w.]+)?)\]?\s+[-–]\s+(\d{4}-\d{2}-\d{2})$/);
    if (!m) throw new Error(`CHANGELOG.md: section heading is neither Unreleased nor 'beers-vX.Y.Z - YYYY-MM-DD': ${line}`);
    release = { tag: m[1], date: m[2], groups: [] };
    releases.push(release);
    continue;
  }
  if (!release) continue;
  if (line.startsWith("### ")) {
    group = { name: line.slice(4).trim(), items: [] };
    release.groups.push(group);
    item = null;
  } else if (/^[-*] /.test(line)) {
    if (!group) release.groups.push((group = { name: null, items: [] }));
    group.items.push(line.slice(2));
    item = group.items.length - 1;
  } else if (/^\s+\S/.test(line) && item !== null) {
    group.items[item] += " " + line.trim();
  } else if (line.trim()) {
    item = null;
  }
}
for (const r of releases) {
  r.groups = r.groups.map((g) => ({ name: g.name, items: g.items.map(plain) })).filter((g) => g.items.length);
  if (!r.groups.length) throw new Error(`CHANGELOG.md: ${r.tag} has no entries`);
}
const seen = new Set();
for (const r of releases) {
  if (seen.has(r.tag)) throw new Error(`CHANGELOG.md: ${r.tag} appears twice`);
  seen.add(r.tag);
}
// Brewing history shows hand-written tasting notes (src/data/notes.js), not the
// changelog: every released tag needs an entry there, and no entry may name a
// tag the changelog does not have.
const noNotes = releases.filter((r) => !Array.isArray(notes[r.tag])).map((r) => r.tag);
if (noNotes.length) throw new Error(`src/data/notes.js has no tasting notes for ${noNotes.join(", ")} (an empty list if the release did not change the solver)`);
const stray = Object.keys(notes).filter((t) => !seen.has(t));
if (stray.length) throw new Error(`src/data/notes.js names tags CHANGELOG.md does not release: ${stray.join(", ")}`);
writeFileSync(join(gen, "releases.json"), JSON.stringify(releases, null, 1));

/* ---------- 4. benchmark runs ---------- */
const runsDir = join(site, "data", "runs");
const realRuns = existsSync(runsDir)
  ? readdirSync(runsDir, { withFileTypes: true })
      .filter((d) => d.isDirectory())
      .flatMap((d) => readdirSync(join(runsDir, d.name)).filter((f) => f.endsWith(".json")))
  : [];
const synthDir = join(gen, "runs");
rmSync(synthDir, { recursive: true, force: true });
if (realRuns.length === 0) writeSynthetic(synthDir);

console.log(
  `prepare: ${options.length} options, ${settings.length} settings, ${builtin.length} built-in, ${Object.keys(taps).length} curated; ${releases.length} releases in CHANGELOG.md; ` +
    (realRuns.length ? `${realRuns.length} benchmark run files` : "no benchmark runs yet, synthetic data written"),
);

function writeSynthetic(dir) {
  const tags = [
    ["v0.1.0", "2026-07-01"],
    ["v0.2.0", "2026-08-01"],
    ["v0.3.0", "2026-09-01"],
    ["v0.4.0", "2026-10-01"],
    ["v0.5.0", "2026-11-01"],
    ["v0.6.0", "2026-12-01"],
  ];
  const families = ["interdiction", "xu", "OR", "interKP", "bmilplib", "miplib"];
  const sets = { "espresso-155": 155, "curated-434": 434 };
  for (const [set, n] of Object.entries(sets)) {
    mkdirSync(join(dir, set), { recursive: true });
    let seed = set.length * 7919;
    const rnd = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
    const inst = Array.from({ length: n }, (_, i) => ({
      name: `${families[i % families.length]}-${String(i).padStart(3, "0")}`,
      family: families[i % families.length],
      base: Math.exp(Math.log(0.05) + rnd() * (Math.log(1500) - Math.log(0.05))),
      speed: 0.7 + rnd() * 0.22,
      noise: tags.map(() => Math.exp((rnd() - 0.5) * 0.5)),
    }));
    tags.forEach(([tag, date], k) => {
      const results = inst.map((x) => {
        const t = x.base * Math.pow(x.speed, k) * x.noise[k];
        const solved = t < 300;
        return {
          instance: x.name,
          family: x.family,
          status: solved ? "optimal" : "time_limit",
          time: +Math.min(300, t).toFixed(3),
          objective: null,
          known_optimum: null,
          primal_bound: null,
          dual_bound: null,
        };
      });
      const run = {
        schema: 2,
        synthetic: true,
        tag,
        date,
        set,
        machine: { cpu: "synthetic", notes: "placeholder data, no machine" },
        commit: null,
        command: "beers -i <instance> -t 300 -j 1",
        time_limit: 300,
        threads: 1,
        results,
      };
      writeFileSync(join(dir, set, `${tag}.json`), JSON.stringify(run));
    });
  }
}
