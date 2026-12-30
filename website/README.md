# Beers website

The project site: what Beers is, how it works, its options, benchmark history,
measured negative results, contributors and citation. A static
[Astro](https://astro.build) site; nothing here is part of the CMake build.

## Run it locally

Needs Node.js 22.23.4 or newer (`.node-version`).

```shell
cd website
npm ci
npm run dev        # http://localhost:4321, rebuilds on save
npm run build      # writes dist/
npm run preview    # serves dist/
```

## Where the content comes from

| Page | Source |
|---|---|
| Tap list, `llms.txt` options | `beers/docs/solver_options.md`, parsed at build time by `scripts/prepare.mjs`: the feature-control table (the switches on tap, with the reader-facing notes of `src/data/taps.js`), the table "Beers options" (the settings with a value) and the table "General solver options" |
| Brewing history | `data/runs/<set>/<tag>.json`, one file per instance set and release ([format](data/README.md)); the releases and their dates come from the released sections of `CHANGELOG.md`, parsed at build time by `scripts/prepare.mjs`; the tasting notes are hand-written in `src/data/notes.js`, solver changes only (the build fails if a released tag has no entry); how each set's instances were chosen in `src/data/sets.js` |
| How it's brewed | `src/data/brewed.js`, a condensed version of `beers/docs/solver_flow.md`; change both together. The thread speedups are the table "Speedup at 2 and 4 threads" of `beers/docs/parallel_tree_search.md` |
| Spilled batches, flags, exit codes | `src/data/site.js` |
| Bar staff (with the citation) | `src/pages/bar-staff.astro`; the brewers in `src/data/site.js` |

The build fails if `src/data/taps.js` has a note for an option that
`solver_options.md` no longer lists. A new option in `solver_options.md` shows up
on the tap list automatically, with the first sentence of its documentation;
add a note in `taps.js` to give it a group and a plain description.

Everything else in the table is hand-written and not checked by the build. A
release reads it against the solver; see step 4 of
[`RELEASING.md`](../RELEASING.md).

## Search engines and link previews

- `astro.config.mjs` sets `site`, the production URL. Canonical links, the
  sitemap and `robots.txt` are built from it.
- `/sitemap.xml` (`src/pages/sitemap.xml.js`) lists every page in `src/pages/`
  except the 404 page; a new page is listed without touching it. It is the
  sitemap submitted to Google Search Console. `/robots.txt`
  (`src/pages/robots.txt.js`) allows every crawler and names the sitemap.
- Each page's `<title>` is its `title` prop plus `· BEERS bilevel solver`; the
  prop says what the page is about after the bar-themed name, because search
  results show only the title. The `description` prop is the snippet under it.
- `src/layouts/Base.astro` adds the canonical link, the Open Graph and Twitter
  card tags, and on the home page JSON-LD structured data (the site name, and
  Beers as software with its repository, licence, authors and latest release).
- `public/og.png` is the preview card a shared link shows. It is not built:
  after changing the logo or its text, run `node scripts/og-card.mjs` and commit
  the PNG.

Until `data/runs/` holds real results, the build writes synthetic ones and the
Brewing history page says so.

## Deploy on Cloudflare Pages

In the Cloudflare dashboard: *Workers & Pages → Create → Pages → Connect to Git*,
pick this repository, then:

| Setting | Value |
|---|---|
| Production branch | `main` |
| Preview branches (branch control) | custom: include `develop` only |
| Framework preset | Astro |
| Root directory | `website` |
| Build command | `npm run build` |
| Build output directory | `dist` |
| Build watch paths, include | `website/*`, `beers/docs/solver_options.md`, `beers/app/presets.cpp`, `beers/app/command_line.cpp`, `beers/app/run_steps.h` |
| Environment variable (production and preview) | `NODE_VERSION` = an exact version ≥ 22.23.4, e.g. `22.23.5` |

`.node-version` says only `22`; without `NODE_VERSION` the build image may pick an
older 22.x than `package.json` allows.

The build reads `beers/docs/solver_options.md`, three files of `beers/app/` and `CHANGELOG.md` from
outside the root directory; Cloudflare checks out the whole repository, so this works. The watch
paths are the files the build reads, except `CHANGELOG.md`, so a commit that changes none of them
triggers no site build. `CHANGELOG.md` is left out on purpose: every pull request adds a line under
`Unreleased`, which the site does not show, and a release also changes `website/src/data/notes.js`
(the build fails when a released tag has no notes entry; [RELEASING.md](../RELEASING.md)), so the
released section still reaches the site. Besides `main`, only `develop` is built, as a preview,
when a merge changes a watched file; pull request branches are not built.

To make the site private, put
a self-hosted *Zero Trust → Access → Applications* app in front of both
`<project>.pages.dev` and `*.<project>.pages.dev` (the wildcard alone leaves the
production hostname open; the bare hostname alone leaves previews open), with a
policy that allows only your group's email addresses. Remove it, and add a custom
domain, when the repository goes public.

## Adding a release to Brewing history

1. Run the release tag on the reference machine (same instance sets, limits and thread count as before).
2. Write one file per instance set to `data/runs/<set>/<tag>.json` in the [format](data/README.md).
3. Rename the `Unreleased` section of `CHANGELOG.md` to the tag and date ([RELEASING.md](../RELEASING.md)).
4. Add the tag's tasting notes to `src/data/notes.js`: what changed in the solver, in plain words (an empty list if nothing did).
5. Commit them; the next build picks them up.
