# Plan 2: a noisy site the strand test empties is unknown when that changes the call

Status: LOCKED, 2026-11-30. It replaces plan 8e0e9cf, whose P1 failed (`experiments/strand-wipe/CHECKS.md`, f6f515c). The owner
chose the narrower scope **after** that failure. This is written here so it cannot pass as a prediction. Not merged, not pushed
without the owner. No number is tuned.

## The change

As plan 1, only at the nine `NOISY_VAR` sites, inside `call_cn_var`: the site is called with the alt count the function was given
and with the emptied one; if the calls differ the call is `None`. `strand_bias_all` stays as it is today.

Why this scope: at the bad cases the alt reads stood on both strands (75:139, 237:304, 200:144); at `strand_bias_all` sites seen
on real data they were all on one strand (0:12, 0:14, 0:11), and the test was right. A noisy site with one read or none on a
strand is emptied too and also becomes unknown if its call changes. No case of that is in the data.

## Checks

| # | Check | Prediction / passes when |
|---|---|---|
| T | Unit tests, suite, clippy | the `strand_bias_all` test now says `Some(0)`; the suite passes; clippy not above 20; with the rule line taken out the noisy test fails |
| P1 | 115 benchmark BAMs, base 8e0e9cf against new, every field | **0 differences.** Nearly known: the two that changed under plan 1 changed through `strand_bias_all` |
| P2 | the 9 changed simulated calls, 11 mapped files | **no wrong PASS; each names its site.** Known from plan 1 for the same files |
| P4 | their oracle files | **0 changes.** Known from plan 1 |
| P3 | all 2,050 written-in mapped files, remade from their seeds, base and new build on the same file | (a) **wrong PASS in the new build: 0**; (b) every file whose call differs between base and new is listed; (c) right PASS lost: counted, listed, no limit; (d) base against the run's record (build f51154b): differences listed (they come from the master change 03b2d56, not from this rule) |

P3 is the only check whose outcome is not already seen. Its weight is (a) and (c).

## Judgment, fixed now

P1 or P2 not as predicted: listed; stop; the owner decides. P3 (a) above 0: reported first, no merge proposed. P3 (c): every
case to the owner. Every comparison says how many it looked at, 0 is a failure; a broken copy (one record changed) must be seen.
Simulated, error-free, two read lengths, five backgrounds: no evidence on real depth. The 140 samples are not read.
