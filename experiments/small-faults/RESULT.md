# Four small faults: result

Plan: `PLAN.md`, locked at `56dd184`. Branch `fix/small-caller-faults`, from master `456f715`. Not merged, not pushed.

## 1. In short

- All four faults are fixed, each with tests that failed before the fix.
- On 114 benchmark files **no Genotype and no Filter changed**, in the default setting and in four settings with optional flags
  (570 pairs of runs). No difference broke a rule of the plan.
- The benchmark says little about fixes 1, 2 and 4: hardly any file reaches them in a way that could change a call
  (section 3). For those the tests are the proof.

## 2. The fixes

| # | Fix | Commit | Failing first |
|---|---|---|---|
| 1 | The two reads of a pair count once where they overlap; if they disagree, not at all | `9cac799` | 3 tests (one control passed, as it should) |
| 2 | A read without base qualities is not used by the resolver | `ebb7f73` | 1 test |
| 3 | The g.42128936 insertion search leaves duplicates out | `20fae91` | 1 test (9, 8, 7 reads counted instead of 4, 3, 2) |
| 4 | Two or three converted copies may be `*36.004` or `*36.005` | `37b9c36` | 3 tests |

The whole suite passed after each fix: 364 library tests on master, 373 now, 0 failures in any part.

## 3. Before and after on the benchmark

| Step | Files that could change | Differ | Genotype or Filter differs |
|---|---|---|---|
| 1 pairs count once | 3 | 0 | 0 |
| 2 missing quality | 0 | 0 | 0 |
| 3 duplicates | 105 | 105 (only the raw counts of the two insertions) | 0 |
| 4 exon 9 list | 7 | 0 | 0 |

**What each row is worth.**
1. The resolver ran on 3 files. Its scores moved in all 3, so the fix acts. Each is an exact tie that no read can break, so
   nothing was picked before or after. How the fix works on a call the resolver does settle is **not shown here**.
2. Every benchmark file has base qualities. Nothing is shown here.
3. Duplicates were counted in 105 of 114 files. No call depended on them.
4. Seven files have two converted copies and none has three. No candidate in them is `*36.004` or `*36.005`.

With `--candidate-ranking` the optional block changes in 9 files from fix 3 and in 7 from fix 4. It changes no call.

Checks of the comparison itself: one build run twice gives no difference; one value changed by hand is caught.

## 4. What fix 4 changes for a user

- `*36.004` or `*36.005` beside another converted copy can now be matched. Before, 228,273 of the 229,130 patterns this adds
  or extends were not in the table for two converted copies.
- 835 variant patterns with two converted copies, and 2,050 with three, gave one diplotype and now give all that fit. With
  two copies, 847 of the 857 patterns that gained a candidate are calls with `*53` in them: `*36` + `*53` has the same
  variants as `*36.004` + `*1`. Before, the one with `*53` came out as the only answer.
- It costs time and memory, only in such samples: about 0.8 s and 100 MB more with two converted copies; building the table
  for three takes 8.6 s instead of 2.3 s and 635 MB instead of 206 MB.

## 5. Not fixed

The insertion search counts reads, not fragments: a pair whose two reads both hold the sequence counts twice (plan, section 5).

## 6. Files

`results/step1.txt` to `step4.txt`, `all_settings.txt`, `control_same.txt`, `control_broken.txt`, `extra_checks.txt`. Outputs and
binaries: `/home/parlar_ai/cyrius-research/small-faults/`.
