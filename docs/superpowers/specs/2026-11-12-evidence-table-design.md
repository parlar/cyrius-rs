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

The baseline is the build of commit **`5671615`** (master when this was written), not a moving master.

1. Without `--evidence-table`: TSV byte-identical to the baseline on every benchmark BAM; JSON equal to the
   baseline key by key and value by value, with exactly two allowed differences: `Tool_commit` (it names the build)
   and the new key `Flags.evidence_table` (false). Every other key, including every existing entry of `Flags`, is
   compared exactly.
2. With it: the same comparison, with `Flags.evidence_table` true and one added top-level key, `Evidence`.
   **Checked on made-up BAMs only.** The block holds per-zone CYP2D6 numbers, so it is not run on a benchmark or
   held-out BAM before the benchmark test's plan is locked (the "no peeking" rule).
3. Every row has: `name`, `sites`, `measured`, `predicted` (or null), `status`, `judged` (true or false), `reason`.
4. A row is `judged: true` only where the experiment measured it: the D43 row, when the plain-call predicate
   and the coverage conditions below all hold. Every other row is `judged: false`. In this version no status
   changes PASS.
5. The frozen constants are read from one data file with the sha256 of `ref_results.json`
   (`094e5e4d1217afbb...`) written in it. A test checks the values against that file.

## The rows

| Row | Sites | Measured | Predicted | Judged |
|---|---|---|---|---|
| Zone D (upstream) | 74-116 | k = CYP2D6 voters, n = all voters; one vote per fragment; thinned to 30x | 0.5 for a plain call, else null | **yes** when the predicate and the coverage conditions hold; else no |
| Zone A | 3-8 | same | same | no |
| Zone B | 9-39 | same | same | no |
| Zone C | 40-73 | same | same | no |
| After exon 9 | 3-6 | same | same | no |
| Exon 9 | 7-8 | same, plus the per-site probabilities that `call_exon9gc` already computes | same | no |
| Block E | 83-96 | same | same | no |
| Total copy number | - | `Total_CN_raw` and its distance from the nearest whole number | - | no |
| Spacer | - | `Spacer_CN` | per-tag table (tags without a known spacer: no prediction) | no |
| Exon 9 margin | 7-8 | the probabilities against the cut-offs 0.88 (per site) and 0.70 (average) | - | no |

**Predictions.** Only for a plain call: every zone row, the 3-6 and 7-8 rows and block E predict a CYP2D6 share
of 0.5. For every other call `predicted` is null, with the reason "no prediction outside the plain call (K0: a tag
does not fix the zone copies)". Predictions are never taken from `CNV_consensus`: it is built from the same
reads, so it would compare the data with itself. A missing consensus makes the call not plain.

**Plain-call predicate** (all must hold): `Total_CN` = 4; `CNV_group` = `cn2`; `Spacer_CN` = 2; every field of
`CNV_consensus` other than `rep` (`exon9_and_downstream`, `exon9_to_intron4`, `intron4_to_intron1`,
`intron1_upstream`) is present and equals 2; `Exon9_CN` is null or 2; `Genotype` is not null.

**Coverage conditions for the judged row** (all must hold; each is gene-blind, so it reads no base):
- control depth `D` >= 30 (the thinning then reaches 30x);
- every one of the 43 sites of D43 has at least one counted read name at either locus;
- `n_gb` (distinct D43 fragments at 30x, gene-blind) lies in the measured range of the 147 normal samples,
  **323 to 438** (`RF/run/s2a/gb_s2a.tsv`, plain rows; measured 2026-11-12);
- voters / `n_gb` >= 0.88 (control R3 of the experiment).
Outside any of these the row is shown with `judged: false` and the failed condition named. The caller's own
consensus needs only 15 of the 43 sites; that does not count as coverage here.

**Made-up cases that pass the numeric gate in part and must stay unjudged** (tests): a plain call with D = 29.9;
a plain call with D = 40 and 20 of the 43 sites without reads; a plain call with `n_gb` = 300; a `cn2` call with
`Spacer_CN` 3; a plain call with `Exon9_CN` 1; a call with a missing `intron1_upstream` consensus.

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
- A failed predicate or coverage condition (thin input among them): the rows are shown with `judged: false` and
  the condition named.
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
