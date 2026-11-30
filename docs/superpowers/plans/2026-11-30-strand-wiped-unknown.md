# Plan: a site the strand test empties is unknown when that changes the call

Status: LOCKED, 2026-11-30. Design: `docs/design/2026-11-30-strand-wiped-sites.md` (the owner chose R1). Branch
`feat/strand-wiped-unknown` from master 03b2d56. Not merged, not pushed without the owner. Nothing here tunes a number:
p 0.05 / 0.02 / 0.01, the 0.65 cutoff, `ERROR_RATE` and `NOISY_VAR` stay.

## The change

`call_cn_var` gets the alt counts before the strand tests (`alt_before`: before `strand_bias_all` and the noisy-site test) and
the counts after. For each site the copy call is made from both. Same: as today. Different: the site's call is `None`, so it
is listed in `Uncallable_target_sites` and goes into the unknown-sites path. The arrays used for display and other features are not changed
(today: `var_alt` zeroed). The provenance in `candidate_ranking` names the mask also when the call is `None`.

## Checks (each must be able to fail)

| # | Check | Passes when |
|---|---|---|
| T1 | Unit tests first, seen to fail: `*131`-like counts (214 alt, 75:139, 384 ref, CN 2) give `None`; 1 alt of 41 gives `Some(0)`; a site with no wipe is as before; a `strand_bias_all` site (e.g. 9 alt, 0:9) gives `None` if its call changes | all pass; with the `None` line taken out they fail |
| T2 | Whole test suite and clippy | suite passes; clippy warnings not above the baseline of 22 |
| P1 | 115 benchmark BAMs (not NA07056, NA21781), this build against master 03b2d56 built the same way; every field of JSON and TSV except tool version and commit | **prediction: 0 differences** |
| P2 | The simulated mapped files of the 9 calls that mapping changed (5 `*131` at 100 bases, `*136` and `*170` at 150 on NA18943, `*53` at 100 on two backgrounds), remade from their seeds | **prediction: none has PASS with a wrong diplotype; each names the site in `Uncallable_target_sites`** |
| P3 | All 2,050 written-in mapped simulated files remade from their seeds through the new build, against the run's records (made by build f51154b) | (a) **prediction: wrong PASS 0**; (b) each record that changes is listed: before, after; (c) how many right PASS are lost is counted and listed, with the sites; no limit |
| P4 | The oracle calls of the 9 and of the kept files | **prediction: 0 changes** |

## Judgment, fixed now

- P1 not 0: list each sample with before and after. The owner decides. Nothing is tuned.
- P3 (a) above 0: the proposal failed its own purpose at those rows; reported first; no merge proposed.
- P3 (c) above 0: the number and every case go to the owner, with what the loss is.
- Every comparison says how many it looked at. Looking at 0 is a failure. Wrong answers of the comparison script are
  checked by a broken copy (one field changed in one record: P1 and P3 must see it).
- Simulation speaks about error-free reads, two read lengths, five backgrounds. It is not evidence on real depth.
- The 140 held-back samples are not read. `--evidence-table` and `--zone-filter` are not run.

Commit order: this plan; tests and code; check outputs (`controls:`); result page (`result:`). Never combined.
