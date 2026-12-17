# Split filter (`--split-filter`): result (2026-12-17)

**No call and no `Filter` changed.** Without the flag the output is the same as before, apart from `"split_filter":false` in
`Flags`. With the flag, the two new keys `Data_filter` and `Genotype_filter` are added and nothing else changes.

Plan: `docs/superpowers/plans/2026-12-16-split-filter.md` (locked `3d57c1c`). Merged into local master on 2026-12-17 after
the owner's yes.

| Build | Commit | md5 of the release build |
|---|---|---|
| old | `05cb589` (local master) | `00a24c20868e6472537bcc2488f6640e` |
| new | `6b18834` (code as of `0eb1e78`) | `7992ba3fa3a239152355a423730ed7db` |

## What was run

| Check | Last line, as printed |
|---|---|
| Whole test suite | 459 passed, 0 failed, 1 ignored |
| The check script rejects broken records | `selftest: 37 cases, wrong: []` |
| Code broken on purpose, one place at a time | `46 broken builds, 46 caught; the unbroken code: 0 red tests` |
| 114 benchmark files, 3 settings, old build against new build, no flag | `342 pairs of runs compared, 0 with a failed check` |
| 63 samples used in earlier work, 3 settings, new build without and with the flag | `189 pairs of runs compared, 0 with a failed check` |

Lint: one warning that was there before counts one argument more (`consistency.rs`, 10/7 to 11/7). Nothing else is new.

The comparison shows that nothing else changed. It says nothing about whether a call is right.

## After the branch review

The review found nothing critical or important. The owner asked for the small README and test gaps to be closed before the
merge (`aca6fa4`, `faeb2ea`). Only text, comments and tests changed:

- The release build of `faeb2ea`, made in the same folder, has the same md5 as the new build above. So the comparison on real
  files holds for it too.
- Whole test suite: 462 passed, 0 failed, 1 ignored.
- Eleven more breaks, which the old tests or the review had shown as gaps: all 11 caught.

Left as it is: `check.py` does not notice when the log is switched off with `RUST_LOG`. The variable was not set in the runs above.

## What the user does not get

- **No corrected call.** The flag shows more; it changes no call.
- **No warning about reads lost to mismapping.** Both fields can be `PASS` on a wrong call.
- **No genotype quality (GQ, Phred-scaled, as in VCF).** It gets its own plan.
- **Not in the TSV.** The two fields are in the JSON only.

Not known: how many calls that are `PASS` today will not be `PASS` in both fields. Counting it on real samples needs its own
locked plan.
