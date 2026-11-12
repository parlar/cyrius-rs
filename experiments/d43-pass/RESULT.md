# D43 PASS test on the benchmark — result (2026-11-12)

Plan: `docs/superpowers/plans/2026-11-12-d43-pass-test.md` (locked `69ee542`). Code `a22d65d` and `60412e2`.
Run once. The ledger has one `started` and one `finished` line, both at HEAD `60412e2`:
- started 2026-11-12T22:18:43Z; binary sha256 `e3a6fd41434176beac38c62a56c6f2eae6377241deb2cf12b6cb3ec08daa7250`;
- finished 2026-11-12T22:22:43Z.

Output: `out/` holds one JSON and TSV per sample, plus `results.tsv` and `summary.json`.

## Verdict: **Yes**

A later change may let `zone_D43 = does_not_fit` on a plain call remove PASS. That change needs its own spec.
This test changed no caller code and no constant.

| Item | Rule (plan section 7) | Measured |
|---|---|---|
| Controls C1-C4, C6-C8 | all pass | all pass (run log) |
| Run failures | 0 | 0 |
| J (judged Q rows) | >= 40 | **64 of 64** |
| A (does not fit) | <= 1 | **0** |
| P1 | holds | holds (1.0000 at shares 0.25/0.75; 0.0013/0.0011/0.0011 at 0.5) |
| P2 | holds | holds (4 swaps flagged, 4 twins fit; k, n, n_gb as in the plan) |

I checked this by hand: J, A and every z' were recomputed from `out/<s>.json` without `run.py`. They agree:
J 64, A 0, and the largest |z'| is 2.928, below the cut of 3.3306.

## Shown, decides nothing

- **z' over the 64 judged rows:** mean -0.278, sd 1.120. The surprise flag (|mean| > 0.5) did not fire.
- **Coverage of Q:** `n_gb` 328-433, all inside 323-438. The lowest voter ratio is 0.992.
- **Calls:** no call differs from `q_samples.tsv`.
- **HG00423:** call `*10/*36+*10`, not plain, so no row is judged. Its D43 CYP2D6 share is 0.556 (n 486). The other
  zones:

  | Row | Sites | Share |
  |---|---|---|
  | A | 3-8 | 0.391 |
  | B | 9-39 | 0.561 |
  | C | 40-73 | 0.569 |
  | after exon 9 | 3-6 | 0.327 |
  | exon 9 | 7-8 | 0.533 |
  | block E | 83-96 | 0.567 |

## Against the predictions (plan section 10)

| Item | Predicted | Measured |
|---|---|---|
| J >= 40 | 0.80 | yes, J = 64. The feared loss to the `n_gb` window did not happen. |
| A = 0 / 1 / >= 2 | 0.65 / 0.25 / 0.10 | A = 0 |
| Verdict Yes | 0.70 | Yes |
| HG00423 D43 share near 0.6 | 0.5 | 0.556 |
| Surprise: \|mean z'\| > 0.5 | named | no (-0.278) |

## What this cannot say (plan section 11)

- Nothing about catching real wrong calls. The benchmark has no plain call with a wrong shape.
- Nothing about deletions or duplications. The `n_gb` window leaves them out.
- 0 of 64 here plus 0 of 147 in the experiment do not certify a 1 % rate, and rates near 2 % are not separated.
- Nothing about zones other than D43.

## Spent

The 64 Q samples and HG00423 are spent for any later zone test. The other 52 benchmark BAMs are still unread at
CYP2D6 by the evidence code.
