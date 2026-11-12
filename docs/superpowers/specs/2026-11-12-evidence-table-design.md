# Evidence table, first version (display only) — design

Date: 2026-11-12. Owner decisions in this session: rows are shown first and change no call (option 1); zone rows
plus three simple checks (option 1); this design (option 1).

## The job

- **Who:** the person reading a cyrius-rs call for one sample.
- **For what:** to see whether the call accounts for what was measured, zone by zone, and to see which
  measured number does not fit.
- **Done:** with `--evidence-table`, every sample's JSON has an `Evidence` block and one top line; without the
  flag the output is byte-identical to today. No call, genotype or `Filter` changes in this version.

## What it rests on

- Zone-noise experiment, `experiments/zone-noise/RESULT.md` (result `8ce9c13`, frozen `722a8ce`):
  - the noise is close to pure counting noise (spread s 0.92-1.09 per cell at 30x);
  - four zones (3-8, 9-39, 40-73, 74-116) are hard at 30x;
  - 0 false alarms in 147 normal samples with the frozen constants;
  - the PASS gate allows only **D43 (sites 74-116)**. It was measured for plain 4-copy samples
    (total 4, 2 CYP2D6), thinned to 30x, one vote per fragment.
- Switch truth table, `docs/superpowers/plans/2026-11-11-switch-truth-table.md`: every switch in 193 assembled
  people lies on a zone border; the 3-6 | 7-8 split is shown, not judged (owner, 2026-11-11).
- Review, `~/cyrius-research/structure-review/REVIEW.md` section 7, "minimal version": total-CN distance,
  spacer, zone profile, exon-9 margin.

## The contract (made a test on the whole output)

1. Without `--evidence-table`: JSON and TSV output byte-identical to master on every benchmark BAM.
2. With it: identical except for the added `Evidence` block. `Genotype`, `Filter` and every other key unchanged.
   **Checked on made-up BAMs only.** The block holds per-zone CYP2D6 numbers, so it is not run on a benchmark or
   held-out BAM before the benchmark test's plan is locked (the "no peeking" rule).
3. Every row has: `name`, `sites`, `measured`, `predicted` (or null), `status`, `judged` (true or false), `reason`.
4. A row is `judged: true` only where the experiment measured it: the D43 row, on a plain 4-copy call, at a
   control depth of 30x or more. Every other row is `judged: false`. In this version no status changes PASS.
5. The frozen constants are read from one data file with the sha256 of `ref_results.json`
   (`094e5e4d1217afbb...`) written in it. A test checks the values against that file.

## The rows

| Row | Sites | Measured | Predicted | Judged |
|---|---|---|---|---|
| Zone D (upstream) | 74-116 | k = CYP2D6 voters, n = all voters; one vote per fragment; thinned to 30x | CYP2D6 share from the call (0.5 for a plain call) | **yes** for a plain 4-copy call at depth >= 30x; else no |
| Zone A | 3-8 | same | same | no |
| Zone B | 9-39 | same | same | no |
| Zone C | 40-73 | same | same | no |
| After exon 9 | 3-6 | same | same | no |
| Exon 9 | 7-8 | same, plus the per-site probabilities that `call_exon9gc` already computes | same | no |
| Block E | 83-96 | same | same | no |
| Total copy number | - | `Total_CN_raw` and its distance from the nearest whole number | - | no |
| Spacer | - | `Spacer_CN` | per-tag table (tags without a known spacer: no prediction) | no |
| Exon 9 margin | 7-8 | the probabilities against the cut-offs 0.88 (per site) and 0.70 (average) | - | no |

**The judged rule (D43, plain call), exactly as frozen:**
`z = (2k - n)/sqrt(n)`; `z' = (z - 0.24845199749997662) / 1.0`; the row does not fit if `|z'| > 3.3306364207858916`
(direction-1 constants of D43 and the cut for k = 3 rows, m_fit = 61). The cut stays the tested one (k = 3).
A smaller cut was never tested and would raise the false-alarm rate.

**Counting, exactly as in the experiment** (one source each; a test compares the Rust numbers with the experiment):
- name sets per site from `get_reads_by_region` and `merge_reads`, as `get_supporting_reads` already does;
- thinning: keep a name iff `(FNV1a64(name) >> 32) / 2^32 < q`, `q = min(1, 30 / D)` (`analysis.keep`);
- `D` = median over the `norm` rows of `CYP2D6_region_38.bed` of mean depth, counted like
  `samtools bedcov -g 0x200 -G 0x800` (`gene_blind.control_depth`);
- vote per cell: a = sites of the cell whose CYP2D6 set holds the name, b = same for CYP2D7; CYP2D6 voter if
  a > b, CYP2D7 voter if b > a, dropped if equal (`analysis.cell_voters`).

## Status words

`fits`, `fits_with_assumptions`, `does_not_fit`, `not_judged`. The top line gives the block's status and the
first row that does not fit, with its measured and predicted value. A block is `not_judged` when no row is
judged. In this version the block's status decides nothing.

## How failures show

- A row that cannot be computed (no voters, no site in the BAM) says so in `reason`. It never says `fits`.
- Thin input, depth below 30x, total other than 4, or a non-plain call: the rows are shown with
  `judged: false` and the reason.
- An error in the evidence code must not change the call: the block then holds one `error` line.

## Not in this version

- Removing PASS. That needs its own locked test on the 111 benchmark genomes: correct calls stay quiet, wrong
  shapes are flagged (planted cases), HG00423 is looked at and decides nothing.
- Zone predictions for calls other than plain, as a judged quantity (K0: a tag does not fix the zone copies).
- Any constant fitted on the benchmark.

## Rivals considered

- **Reuse the caller's per-site copy calls (mode of sites)** instead of the experiment's fragment vote: rejected.
  The frozen constants hold only for the counting that was measured.
- **Always-on block** instead of a flag: rejected for now. The repo keeps experimental features behind opt-in flags.
