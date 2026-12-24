# History squash of 2026-12-16

On 2026-12-16 the HiGHS history under Beers was squashed out of every branch
and tag of this repository, so that GitHub lists the people who wrote Beers as
its contributors rather than everyone who ever committed to HiGHS. The file
contents of every branch and tag stayed the same; only commit ids changed.

What the history looks like now:

- The root commit, `Import HiGHS at upstream commit dcc25308d8`, holds the
  HiGHS source tree at ERGO-Code/HiGHS@dcc25308d890237531422fc4d0e2e8a4740c8608
  (2026-04-08), the commit Beers started from. The full HiGHS history is in
  the [upstream repository](https://github.com/ERGO-Code/HiGHS). HiGHS's
  copyright and authors are credited in `NOTICE`, `AUTHORS` and
  `third_party/highs/`.
- The merge of HiGHS v1.15.1 (2026-07-07) is now an ordinary commit: its
  upstream parent ERGO-Code/HiGHS@04024d701f79feb8e2f18bc3df0dffc04ef05088
  was dropped, and its message says so. Its tree is unchanged.
- Commits authored as `Claude <noreply@anthropic.com>` were re-attributed to
  Thomas Kleinert.
- Every `beers-vX.Y.Z` tag points at the rewritten commit of its release, with
  the same files as before.

Where the old commit ids still resolve:

- Branch `history/develop` (and `history/main`) is the pre-squash history, and
  tags `history/beers-vX.Y.Z` are the pre-squash release tags. Rulesets keep
  them from being moved or deleted.
- The `refs/pull/*` refs of pull requests opened before the squash still point
  at the old commits, so old pull request pages are unchanged.
- [`history_commit_map.txt`](history_commit_map.txt) maps each old Beers
  commit id to its new one. A commit id quoted in a document, issue or note
  from before 2026-12-16 is an old id: look it up there, or read it on
  `history/develop`.

Branch `archive/padm-paced-root-v2` was deleted in the same step and is in
neither history; see the paced-root entry in
[`../measured_negatives.md`](../measured_negatives.md).
