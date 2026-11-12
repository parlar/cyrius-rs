# Zone noise on normal-copy samples: how wide is a zone, and what does that settle? — Gate Record

> A **gate record**, not an implementation plan. It locks the checks, the split and every decision rule
> **before** any sample is counted. Commit order: this file with its helper files (`plan:`) -> counting program,
> analysis script and made-up-data controls (`code:`) -> reference-half constants, lock file, empty ledger
> (`freeze:`) -> sealed test run, ledger with its `started` and `finished` lines, result (`result:`). Nothing in `src/` changes.
> Marks: **[read]** (file:line), **[measured]** (command and output; `derive_counts.py` section in brackets),
> **[inferred]** (reasoning), **PREDICTED (not run)**. All helper files are in `experiments/zone-noise/plan_work/` of this repository
> ("pw/" below; copies of `/home/parlar_ai/cyrius-research/structure-review/noise/plan_work/`, plus `cohort_candidates.tsv`, which lies one folder up there;
> the repository copy is the authority). The files `pw/lock_*.py` and `pw/lock_*.out`, `pw/lock2_*.py` and `.out`, `pw/lock3_*.py` and `.out`, `pw/sim_q5_k14.py` and `.out` and `pw/carriers.tsv` were written at the lock
> stage, on made-up data or file counts only (the carrier files: VCF genotypes; no read data). "RF/" = `/home/parlar_ai/cyrius-research/structure-review/noise/`; `prior.md`, `cohort.md`, `decisions.md`,
> `instrument.md` = `RF/understand/*.md`; `PLAN_NOTES.md` = `RF/PLAN_NOTES.md`; `statistics_first__numbers.md` =
> `/home/parlar_ai/cyrius-research/structure-review/zones/verify/statistics_first__numbers.md`; `exp-H6/`, `exp-H8/` =
> `/home/parlar_ai/cyrius-research/exp-H6/`, `.../exp-H8/`; `work_instrument/` = `RF/understand/work_instrument/`. Repository files: in `experiments/zone-noise/`:
> `analysis.py`, `lock.py`, `gene_blind.py`, their tests, `lock.json`, `ledger.tsv`, `ref_results.json`, `flips.json`, `thin.json`, `run_hashes.tsv`; in
> `cyrius-rs/examples/`: `noise_counts.rs` and `noise_madeup.rs`. Large raw outputs: `RF/run/` (sha256 in `run_hashes.tsv`). The scripts in `pw/` that name
> `/tmp/...`, absolute research paths or `../cohort_candidates.tsv` are design-stage audit scripts; their S1 successors take every path as an argument.
> Compliance: while writing this record no per-sample D6 fraction, D6 copy estimate, per-site D6/D7 count,
> `d67_snp_raw` value or residual was computed, printed or opened. What I did open on real BAMs: headers, depth over
> the 50 control windows, read names, and **gene-blind** counts of fragments that overlap a site (`pw/gene_blind_counts.py`
> never looks at a base). That includes the BAMs of both halves; it is why section 2 can print predicted bars.

## 1. Why this experiment

The evidence table (settled) needs a "doesn't fit" cut per zone row. How many zones, where the border sits and how the
14-site block (rows 83-96) is treated all depend on how noisy a zone really is. The recorded numbers contradict each
other: variance ratio 0.88 on N=3/5 samples against 1.4-1.9 on mixed samples [read: `prior.md` 1.1]; nobody has measured
N=4 samples with the fragment-once vote. The owner chose to measure it on normal-copy HPRC samples, fixed split, plan
locked first, with the *35.002 question as one arm.

**Principle.** A number may decide a call only if it was measured on samples that took no part in setting it, with
the rule that turns it into a verdict written down before those samples were read.

**What the quantity is.** The pooled fragment-once D6 fraction per zone. The product does not compute it: the product
takes a mode of per-site calls, and zone A is `total_cn - spacer_cn` when a spacer value exists [read:
`cnv_hybrid.rs:8-12, 101-121`]. So every verdict below is about a **new evidence-table row**, not a check of the
product's zone vote.

## Owner sign-off (2026-11-11)

The owner answered **"Lock and run"** to a question that listed: (1) at most 1 false alarm in 100 normal samples; (2) the 6 SD bar;
(3) an unresolved zone is shown but cannot remove PASS; (4) samples thinned to 30x. The Q4 default (all 43 sites in the upstream zone, the 14-site
block shown as its own line) was described to the owner in the message before that question and was **not asked as a separate question**. Fixed by
this sign-off and not open to the audit or to the run: the 1 % budget, the 6 SD bar (the 144 in `U_max`), the display-row rule for unresolved
zones, the 30x primary arm, the split (REF 77, TEST 70, `plan_split.tsv` sha256 prefix `c2a2a024eb61839a`), the Q5 decision thresholds on the alarm
count A (<= 4, >= 5, >= 8) and the cascade order of Q2.

## 2. What it decides

**Definitions.** Cell = a set of the 117 sites (section 6). Per sample and cell, at 30x: `k` = fragments voting D6,
`n` = fragments voting D6 or D7. `z = (2k - n)/sqrt(n)` (N = 4, D6 fraction 0.5). `s` = SD of z over samples (ddof 1),
`b` = mean of z. `s = 1, b = 0` is counting noise alone. `m` = samples in use.

**Bounds on s.** `U` = upper and `L` = lower one-sided 97.5 % bound. `U = max(chi-square bound, jackknife bound)`, where
chi-square bound = `s*sqrt((m-1)/chi2_(0.025,m-1))` and jackknife bound = `exp(ln s + 1.96*SE_jk)`, `SE_jk` = delete-one
jackknife SE of `ln s`. `L` = the same with `chi2_(0.975,m-1)` and `-1.96`, taking the smaller. At m = 147 the chi-square
factors are 0.897 (lower) and 1.129 (upper) [measured: scipy, `pw/` session]. Reason: the chi-square bound assumes normal tails; the
jackknife covers real conversions inside "plain" samples.

**The bar.** A zone is quiet enough when a one-copy step (N = 4) is >= 6 SD for the 10th-percentile sample, not only
for the median one. With excess spread proportional to n (`s^2 - 1 = 4*sigma_f^2*n_bar`), the copy SD of a sample with
n fragments is `2*sqrt(1/n + 4*sigma_f^2)` and the condition is `1/n_q10 + (U^2 - 1)/n_bar <= 1/144`, i.e.

`U_max = sqrt(1 + n_bar*(1/144 - 1/n_q10))`

with `n_bar` = mean and `n_q10` = 10th percentile (numpy linear) of n over the **reference half** after thinning
(144 = (2*6)^2; for equal n this is the old `s <= sqrt(n)/12`). Why 6 SD: a 3 SD margin keeps the wrong-integer rate at
0.27 % [read: `decisions.md` 3.3].

**Hard / refuted / unresolved.** A cell is **hard** iff `U <= U_max - 0.03` and the point estimate `s` of the reference
half and of the test half are each `<= U_max` (halves agree). It is **refuted** iff `L > U_max`. Otherwise
**unresolved**; an unresolved cell is a display row. The 0.03 is an indecision band (3 % of a typical s). Taking PASS
away is the costly act, so a cell must show it is quiet; it does not have to show it is noisy.
**Lower tripwire:** with `m` = samples in use in the stage being evaluated (S3: REF 77, S4: TEST 70, S5: pooled 147), stop and look for double
counting before any verdict if, in any of the 9 cells, `s*sqrt((m-1)/chi2_(0.001,m-1)) < 1.0` (chi-square form only, not the jackknife `U`; factor
1.322 at m = 77, 1.342 at 70, 1.215 at 147), or if control R5 (section 8) finds an SD below `sqrt(chi2_(0.001,m-1)/(m-1))` in any cell (0.757 at 77, 0.745 at 70,
0.823 at 147) [measured: `pw/lock_numbers.out`]. Reason: at 0.1 % per tail a healthy run (true s = 1) trips each of the two checks in at most 0.9 % of
stages (9 cells), and the two together in at most 5.3 % over the three stages; the former edge SD < 0.90 would trip a healthy cell with probability
0.115 at m = 77, 0.128 at 70 and 0.045 at 147 [measured: same file]. A stop is a look, not a verdict.

| Q | Metric | Locked rule | Why this number |
|---|---|---|---|
| **Q1** spread and offset per cell | `s` with two-sided 95 % chi-square interval; `b` with `b +- t*s/sqrt(m)` | **Descriptive, no later rule reads it.** "Extra spread" if the lower limit of the two-sided 95 % chi-square interval (`s*sqrt((m-1)/chi2_(0.975,m-1))`, not the jackknife-min `L` of the bounds paragraph) is above 1.00; "offset" if `\|b\| >= 0.43` and the interval excludes 0. All 9 cells, 30x arm, all samples in use; and again without VCF carriers of the cell. | 1.00 = counting only. 0.43 SD doubles the per-row false-alarm rate at cut 3.02 (0.25 % to 0.5 %) [read: `decisions.md` Q1]. No multiplicity correction because nothing depends on it. |
| **Q2** three or four zones | `s`, `U`, `L` per cell on the pooled samples; `s` per half | Walk the cascade in order and stop at the first hit: **(1)** B_P and C_P both hard -> four zones, border 37\|38. **(2)** B_T and C_T both hard -> four zones, border 39\|40. **(3)** BC hard -> three zones (A, BC, D). **(4)** none -> no hard middle. A and D are hard or display by their own test. **The idea ends** if no row (A, a middle from steps 1-3, D) is hard. A cell that is not hard with all samples but is hard by the same rule once its VCF carriers are removed is reported "variant-driven" and stays not hard. Top-3 share of `sum (z-b)^2` above 0.21 is a **flag** with the three sample IDs and their VCF status, not a veto. | Each claim is tested at 2.5 % one-sided; a pair is <= 5 %. Selection never reads a tag, a genotype or `CNV_consensus`. 0.21 = 99th percentile of the top-3 share for normal z at m = 147 [measured: 0.207, 100,000 replicates; median 0.138; `pw/lock3_small.out` part 1]. |
| **Q3** border 39\|40 against 37\|38 | Steps (1) and (2) above, same samples; fragments voting in both B and C, as a share of the smaller (recounted at S3) | Border P iff step (1) hits; else T iff step (2) hits. Printed beside it: `s` of B_P and B_T, sharing, and the correlation of B and C residuals (report only). | **This is a default decided by geometry and fragment count, not a measurement of benefit.** B_P can be hard only if the true s is about 0.92 or lower (table below); so the answer is T unless the cohort is unusually quiet. The cohort cannot show that 37\|38 helps. Residual correlation cannot rank the borders (expected 0.044 against 0.117, SE 0.083 at m = 147) [read: `decisions.md` Q3]. |
| **Q4** *35.002: D43 or D29 | `s` of D43, D29, E (rows 83-96); `rho` = median n(D29)/n(D43) on the reference half; `T4 = 1/sqrt(rho)` (PREDICTED 1.065 [measured: `pw/lock_numbers.out`]) | **Policy default: D43 with E shown as a display row.** The data may overturn it only by **(a)** at least one of the 147 samples with `\|z_E'\| > c_E`, where `z_E' = (z_E - b_E)/s_E*`, `b_E` = median and `s_E* = max(1, 1.4826*MAD)` of z_E over the REF samples in use (`m_ref` = their number after A1), and `c_E = t_{0.3675*(m_ref-1)}(1 - 0.025/147)*sqrt(1 + 1.57/m_ref)` (4.12 at m_ref = 77 [measured: `pw/lock_q4.out`]); all 147 samples are scored; or **(b)** the paired delete-one jackknife one-sided lower 95 % bound of `s(D43)/s(D29)`, `exp(ln ratio - 1.645*SE_jk)`, above `T4`. If (a) or (b): D29. | Carriers in the VCF: 0 at the 14 positions, so **this arm cannot see carriers unless one exists in the data** and its outcome is the default. c_E is the Q5 t-form cut for 5 % over 147 samples with constants fitted on 77. The normal cut 3.58 holds 5 % only for known constants: with fitted ones it vetoes a healthy cohort in 4 % (s = 1.0), 11 % (1.2) and 14 % (1.4-1.6) of runs, while c_E does so in 0.4 / 2.2 / 3.4 / 3.6 % at s = 1.0 / 1.2 / 1.4 / 1.5 [measured: `pw/lock_q4.out`, 40,000 made-up cohorts per setting]. A carrier chromosome moves E's fraction by 0.25: z shift 0.5*sqrt(n_E), power 0.73 / 0.51 / 0.31 at s = 1.0 / 1.2 / 1.4 (n_E = 100, constants fitted on 77, cut c_E) [measured: same file]. T4 is the price of 29 sites: 12 % fewer fragments, 7 % more counting SD. Owner decision 1 (settled). |
| **Q5** "doesn't fit" cut | Per row: `z' = (z - b_ref)/s_ref*` with `b_ref` = median and `s_ref* = max(1, 1.4826*MAD)` of the fit half, non-carriers of that cell only. A sample alarms if any row of K_ref has `\|z'\| > c_k`. | **c_k** = `t_{0.3675*(m_fit-1)}(1 - p_k/2) * sqrt(1 + 1.57/m_fit)`, `p_k = 1 - 0.99^(1/k)`, `k` = rows in K_ref, `m_fit` = smallest fit set (non-carriers of that cell in the fit half) among K_ref cells, taken separately for each direction (example, m_fit = 77: k = 1, 2, 3, 4 give 2.79, 3.08, 3.24, 3.35; with 61 non-carriers, the REF count for C_P: 2.85, 3.16, 3.33, 3.45 [measured: `pw/lock_numbers.out`]). **K_ref** = the rows that are hard by the Q2 rule applied to the **reference half alone** (U from the REF samples in use; the "each half s <= U_max" clause is dropped, there is one half), in the layout steps (1)-(4) pick on the reference half alone; row D is D43. **If K_ref is empty:** Q5, B0, R6 and R7 are reported "no row" and not run; S4 still runs for Q1-Q4, R5 and R8. **If Q4 ends in D29:** the D row is display-only (K_ref was fitted on D43). A reference-half layout that differs from the pooled one only leaves those middle rows unable to touch PASS (as the rule already says). **Cross-fit:** direction 1 fits on REF and scores TEST; direction 2 fits on TEST and scores REF. **A** = alarms over both directions among samples that are non-carriers of every K_ref cell. **A <= 4: not refuted. A >= 5: the 1 % budget is refuted. A >= 8: the idea ends** (constants do not carry from person to person). Alarms of carriers are listed apart. A row may touch PASS only if it is in K_ref, hard in the final verdict, A <= 4, and controls R6 and R7 are alive for it; a row labelled "cannot see a deletion" in R6 or R7 is not alive for this purpose and stays display-only. | 1 % per sample, Sidak over k rows. Median/MAD because hidden conversions would widen an SD. The t form is the SD form with the MAD's 36.75 % efficiency (df = 0.3675*(m-1), location variance 1.57/m); the floor stops a lucky small MAD. Thresholds are from the **simulated null with the fitted cut**, not from the ideal binomial: P(A >= 5) <= 0.054 and P(A >= 8) <= 0.0075 for k = 1..4, true s 1.0-2.0, fit/test sizes 77/70 [measured: `pw/sim_q5_k14.out`, 100,000 replicates per (k, s); largest values 0.0534 and 0.00725, both at k = 1, s = 1.75; the earlier `pw/sim_q5.out` holds k = 2 and 4 only]. The ideal binomial at m = 147 would say 0.017 and 0.0001, so the fitted cut matters. "Not refuted" is the strongest word: at a true 4 % rate A >= 5 occurs with probability 0.56-0.70 (binomial, m = 125-147), so the count separates 1 % from 4 %, not 1 % from 2 %. 1.57 and 0.3675 are the large-sample constants of the median and MAD. |

**Dead band, printed now (PREDICTED n; real bars come from the reference half).** `true s` = the true spread at which a
cell is hard 50 % / 90 % of the time at m = 147 and at m = 77 (the reference half alone) [measured: `pw/sim_hard.out`,
z normal, 4,000 replicates per point; n = gene-blind overlap count x 0.98 for ties, `pw/gb_plain147.tsv`].

| Cell | n_bar | n_q10 | U_max | hard needs `U <=` | true s, P(hard)=50 % (147 / 77) | P(hard)=90 % (147 / 77) | refuted at 50 % when true s above (147) |
|---|---|---|---|---|---|---|---|
| A (3-8) | 214 | 195 | 1.179 | 1.149 | 1.02 / 0.97 | 0.95 / 0.88 | 1.31 |
| B_T (9-39) | 233 | 214 | 1.237 | 1.207 | 1.07 / 1.02 | 1.00 / 0.92 | 1.38 |
| C_T (40-73) | 357 | 333 | 1.551 | 1.521 | 1.35 / 1.28 | 1.25 / 1.16 | 1.73 |
| B_P (9-37) | 180 | 162 | 1.068 | 1.038 | 0.92 / 0.88 | 0.86 / 0.80 | 1.19 |
| C_P (38-73) | 390 | 362 | 1.622 | 1.592 | 1.41 / 1.35 | 1.31 / 1.21 | 1.81 |
| BC (9-73) | 556 | 520 | 1.947 | 1.917 | 1.71 / 1.62 | 1.58 / 1.46 | 2.17 |
| D43 (74-116) | 375 | 346 | 1.587 | 1.557 | 1.38 / 1.31 | 1.28 / 1.19 | 1.77 |
| D29 | 330 | 304 | 1.485 | 1.455 | 1.29 / 1.23 | 1.20 / 1.11 | 1.66 |

The last column is `U_max/0.897`, the chi-square part of `L` alone; with `L` as defined (the smaller of the chi-square and the jackknife bound) a cell at that s is refuted in 41-45 % of cohorts, and 50 % is reached 0.02-0.03 higher [measured: `pw/lock3_m5.out` part c].
Reading: between the 50 % column and the "refuted" column the cell is **unresolved**, and stays a display row. B_P and A
can be hard only if the true spread is at or near counting noise. A true s of 1.2 gives: A, B_T, B_P not hard; C_P, BC, D43
hard (P(hard) 0.99 or more for C_P and D43; 0.885 for D29 [measured: `pw/sim_hard2.out`]; 1.000 for BC [measured: `pw/lock3_m5.out` part d]). Three samples carrying a real
shift of 4 SD in D29 at a true s of 1.0 still leave P(hard) = 0.81, so a few conversions do not kill a quiet cell
[measured: `pw/sim_hard2.out`]. After thinning CV(n) is 0.05-0.09 per cell [measured, section 3], so the 10th-percentile bar costs only
about 3-4 % against the median bar (cell A: 1.179 against 1.222).

## 3. Facts the record rests on

| Fact | How known |
|---|---|
| 211 sample folders in `exp-H8/runs`; 210 have a regional BAM and a JSON. The list is `exp-H8/data/heldout_list.tsv` (211 rows). | measured [C1]: `ls`, `derive_counts.py` |
| 148 samples are plain by label (`d6_genes` 2, `d7ex9_units` 0, both haplotypes "ref-like"); **147** have BAM and JSON (HG02738 has no BAM: CRAM index not supported). Superpopulation of the 147: AFR 49, AMR 34, SAS 29, EUR 23, EAS 12. | measured [C2]; `view.err` read in `cohort.md` 1 |
| Non-plain with BAM: (1,0) 17, (3,0) 11, (3,1) 18, (4,2) 11, (5,3) 4, and 2 with label (2,0) but a large indel. | measured [C3] |
| Labels give gene count and exon-9 units only; no generating script exists; "ref-like" threshold unknown (below 1.6 kb); they do not see D7 copy number, breakpoints, short conversions or sequence at the 117 sites. So "plain" is plain by length. | read: `cohort.md` 4 |
| The independent VCF typer says SIMPLE/SIMPLE for all 148, but it comes from the same assemblies and was cross-checked against the labels. **A fact, not a control.** | read: `cohort.md` 2, 6; `diag_truth_consistency.py` docstring |
| One pipeline for all H8 BAMs (bwa 0.7.15, GATK 3.5, MarkDuplicates 2.4.1, 2x150, same header). | read: `cohort.md` 6 |
| Control depth `D_s` with the counter's flags (duplicate, secondary, supplementary, unmapped dropped; QC-fail kept): 147 plain min 33.13, p10 36.77, median 41.04, max 64.16, **none below 30**; the 17 (1,0): 35.77-56.81. So every sample is thinned. | measured [C9]: `samtools bedcov -g 0x200 -G 0x800` over the 50 `norm` rows |
| Gene-blind fragments overlapping a cell, thinned to 30x (an **upper bound** on n; voters are fewer by ties and by reads with neither allele): n_bar A 218, B_T 238, C_T 364, B_P 184, C_P 398, BC 567, D43 382, D29 337, E 103 (all 147); CV across samples 0.05-0.09 (E 0.11); native CV 0.145-0.161. | measured [C9]: `pw/gene_blind_counts.py` |
| Counting rule of the product: distinct read names per site and gene base, D6 and D7 loci pooled, MAPQ 0 counted, no base-quality filter, QC-fail counted; deletion, ref-skip, secondary, supplementary, duplicate dropped; sites 7-8 need an exact 16-mer / 10-mer. | read: `snp_count.rs:7-14, 292-326`; made-up BAM `instrument.md` 3 |
| Fragment-once vote: per cell each read name gets (sites with D6, sites with D7); D6 if more, D7 if more, tie dropped. The Rust crate has no such code; the frozen version is `exp-H6/scripts/frozen/frag_counts.py` + `zone_counts_from` (defined in `eval_ds.py`). | read: `prior.md` 2 |
| Site file: 117 sites; cells hold A 6, B_T 31, C_T 34, B_P 29, C_P 36, BC 65, D43 43, D29 29, E 14 sites. Product borders `REP_END 3, EXON9_END 9, INTRON4 40, INTRON1 74`. | measured [C5, C10] |
| HPRC VCF (930 records, 232 samples): **0 records at the 14 tract positions**, 6 records inside 42131016-42131222. 11 records lie on diagnostic positions (16 with the positions inside the k-mers of sites 7-8, one of them the accepted D6 16-mer change at site 7 [measured: `pw/lock_carriers.out`]); 7 single-base sites have a sample whose ALT is the D7 base (sites 3, 5, 24, 38, 39, 52, 79). Carriers among the 147 (REF/TEST), E6 definition (any ALT allele at a site of the cell that is not an accepted D6 allele; section 6): A 22 (15/7), B_T 3 (2/1), C_T 22 (15/7), B_P 1 (0/1), C_P 23 (16/7), BC 24 (16/8), D43 5 (2/3), D29 5 (2/3), E 0 [measured: `pw/lock_carriers.out`; in C_T and C_P, 21 carriers each carry a third allele at site 71, which the D7-base count did not see]. "Zero" means no VCF record; the graph projection may hide a converted haplotype; builder not found. | measured [C8] |
| Header `@RG SM` equals the sample ID in 164 of 164 BAMs; 89,216 read names in chr22:42127600-42130500 and 0 occur in two samples. | measured [C11] |
| Fragment sharing across today's border 40 is 14.6 %, across 38 is 6.6 % of the smaller side, 2.9 % across the five H6 zones. | read: `prior.md` 1.1 row o (counts by earlier readers); recounted at S3 |
| Split: REF 77, TEST 70 (section 5). | measured [C4] |
| Spread on record is contradictory: 0.94 (N=3/5, old layout), 0.96-1.36 (25 plain benchmark samples), 1.18-1.27 (mixed). Offset on record: sites 3-6 -1.88 SD. | read: `prior.md` 1.1 |

## 4. Input assumptions, and how each is verified before any estimate

| # | Assumption | Verification (a number or a stop) |
|---|---|---|
| A1 | Every plain sample has N = 4 (2 D6 + 2 D7). Labels give D6 only. | S2a, depth only: JSON key `Total_CN_raw` with `\|Total_CN_raw - 4\| <= 0.6` (0.6 is above the largest depth residual on record, 0.435 [read: `prior.md` row n], and 0.4 below a one-copy step). Samples outside are set aside, listed, counted. <= 5 set aside: go. 6-10: report, go. > 10: stop; the label does not mean N = 4. Selection never reads a tag, genotype or `CNV_consensus`. For the 17 (1,0): `\|Total_CN_raw - 3\| <= 0.6`; fewer than 15 pass: R2 cannot run, the D6/D7 swap would be unchecked on real data, and **S3 stops** (back to the owner). |
| A2 | Each BAM is the sample it is named for. | S2a: `@RG SM` = sample ID for all (measured 164 of 164 today); read-name sets of any two samples disjoint (measured 0 of 89,216 today); native n-per-cell CV across the 147 in **[0.10, 0.25]** (measured 0.145-0.161; the 0.2-0.6 of the benchmark does not fit this cohort) . Any failure: stop. |
| A3 | Thinning gives the depth the owner means. | `D_s` as in section 3; `q_s = min(1, 30/D_s)`. Allele-blind: with N = the distinct read names that the counter sees at any of the 234 site windows (117 sites x 2 loci, native; `gene_blind.py`), kept/N within `4*sqrt(q_s(1-q_s)/N)` of `q_s` for every sample. Failure: stop. |
| A4 | The counting program counts what the product counts. | The program **calls** the crate's `get_reads_by_region` and `merge_reads` (no replica of the loop). Control M1 (made-up BAM, 4,448 hand-labelled cases at every site and locus, plus mutants). On every plain sample in use (S3: REF, S4: TEST), per cell and half: the median over those samples of `n_voters/n_gb` is in **[0.88, 1.00]**, no sample is above 1.00, and no sample is below that cell's median `r` by more than `max(5*sqrt(r(1-r)/n_gb), 0.06)`, where `n_gb` is the gene-blind overlap count of `gene_blind.py` (logic of `pw/gene_blind_counts.py`) re-run on the same thinned names. For the 17 positives (S3) only the clause "no sample above 1.00" applies; they belong to no half, their ratios are printed beside the REF medians, and they have about three quarters of the fragments (0.73-0.80 by cell), so the lower clause would add 0.1-1.9 points to the healthy-stop figure [measured: `pw/lock3_r3.out` parts 4 and 5]. The 0.06 floor is for cells with `r` near 1, where the binomial SD shrinks (binding for `r` >= 0.91 at n_gb 567, >= 0.968 at 218, >= 0.985 at 103) and where real sample-to-sample differences (library error rate, base quality inside the 16-mers) are larger than binomial. A ratio above 1 is impossible; a low cell median means reads are being lost; a single sample far below its cell is a broken sample. Cell A is expected near 0.92 (the room rule and 16-mer mismatches at sites 7-8 lose reads that the gene-blind count keeps). The healthy-stop figure assumes binomial dispersion only: with the floor, a run with all nine cells at one true `r` is stopped by the per-sample clause in at most about 4 % of cases at any `r` in 0.88-1.00 (largest measured 3.8 %, at `r` = 0.984; at most 2.0 % for `r` up to 0.96; 2.5-3.8 % for `r` 0.970-0.986, where cell E with about 100 fragments decides; 0.6 % at 0.99 and 0.1 % at 0.995), 9 cells x 147 plain samples, about half of it at S3 and half at S4 [measured: `pw/lock3_r3.out` part 2: the rule as written, the half's median as `r`, each sample's own n_gb, 40,000 made-up runs per `r`, the nine cells drawn independently; the earlier `pw/lock2_small.out` put every sample at the cell mean n_gb and gave 2.5 % on its 0.0025 grid, 3.1 % on a 0.0005 grid]. A cell whose true `r` lies within 0.01 of the lower edge 0.88 can fail the median clause itself (cell A alone: 39-44 % of halves at a true `r` of exactly 0.88, 3-4 % at 0.885, 0.06 % or less from 0.89 on; all nine cells at 0.89: 1.7 % of runs, at 0.90: none) [measured: `pw/lock3_r3.out` parts 2 and 3]. Without the floor the same rule would stop 7 % of healthy runs at `r` = 0.99, 18 % at 0.995 and 82 % at 0.999; a floor of 0.03 still stops 4.9 % at 0.99, so 0.06 was chosen [measured: `pw/lock2_small.out`, every sample at the cell mean n_gb]. Extra real dispersion is not covered by the figure. Failure: stop. |
| A5 | The analysis code implements section 6. | Control M3: two implementations (new script; the verbatim copy of the frozen `zone_counts_from` described in M3) on made-up fragment tables with hand-expected (k, n) and on every real (sample, cell) pair; prints only the number of differing pairs. > 0: stop. |
| A6 | D6 and D7 are not swapped. A swap maps z to -z and leaves `s`, `U` and all of Q2-Q4 unchanged; only the sign of `b` and the positives show it. | Gene-aware made-up control M1 (swap mutant). Real: **sign gate**, S3, on the 17 (1,0): the program prints only four signs (median z of A, B_T, C_T, D43), never a value. All four negative (a D6 deficit). One non-negative: stop. **A necessary condition only**: a negative median is also made by mapping loss or an unseen D7 gain, and says nothing about the other 130. |
| A7 | No tract carrier is hidden in the 147. | VCF re-count at S0 on the final list (0 today). Cannot see conversions the assembly missed (section 10). |
| A8 | The two halves look alike. | S2a, gene-blind: median `D_s`, duplicate fraction and native n per cell compared across halves (difference of medians within 2 SE). Report only. |
| A9 | Fragments inside one sample are exchangeable. | Control R5. |

## 5. Samples

**Inclusion (a rule; no read data):** the sample is in `heldout_list.tsv`; `hprc_expected.json` says `d6_genes` 2 and
`d7ex9_units` 0; `hprc_struct_per_sample.json` says `["ref-like","ref-like"]`; its BAM and JSON exist. Result: **147** [measured, C2].

**Exclusions.** HG02738 (no BAM). The 63 non-plain are the positive pool, not noise data. HG00290, HG02080 (label (2,0) with
a large indel) and HG02165 (hand-edited label) are used nowhere. HG002, HG01109, HG03704 (plain-labelled, benchmark or
benchmark kin, outside the 211), the other 10 non-plain benchmark samples (HG00423, NA18565 ...), and every BAM of another
pipeline (DRAGEN, PRJEB, exp-H2) are not used. No exclusion on any read-derived property; A1 sets samples aside afterwards
and lists them. The split is made before A1, so a set-aside moves no one across.

**Split rule (re-runnable; no randomness, no clock):** unit = pedigree FamilyID (the sample ID if there is none).
`half = REF if the first byte of sha256(unit) is even, else TEST`. The half depends on the unit alone: removing or adding
any other sample moves no one [measured, C4: all 147 assertions hold when each sample is removed in turn]. Relatives
share a unit and so a half; units with two or more plain samples: **0** [measured]. `pw/plan_split.py` -> `pw/plan_split.tsv`.
**The committed TSV is the authority; the script audits it.** The `plan:` commit holds the script, the TSV (sha256 prefix
`c2a2a024eb61839a`), the cohort table (`b629ac9fce5f07ab`); the sha256 of the sorted sample IDs joined by newlines, no trailing newline, starts `e56af8460d3c5a86` (`pw/plan_split.py` prints it on stderr).

**Result [measured, C4]: REF 77** (AFR 24, AMR 19, EAS 5, EUR 10, SAS 19), **TEST 70** (AFR 25, AMR 15, EAS 7, EUR 13,
SAS 10). The hash gave an uneven SAS split (19 against 10) and 15 of the 22 cell-A carriers fall in REF; I fixed the rule
before counting and did not change it. Cryptic relatedness beyond the pedigree is not checked.

**Positives (must flag):** the **17 samples of label class (1,0)** with BAM [measured, C7]. The label fixes their shape: one
haplotype has no gene, so D6 = 1 and N = 3 in every body cell (the deletion has no breakpoint inside a cell) [inferred]. The other classes are
**label silent** in the body cells (a hybrid with a body breakpoint has fewer D6 copies in some cells than `d6_genes`):
(3,0) 11, (3,1) 18, (4,2) 11, (5,3) 4 and the 2 irregular are listed and **not scored**; they belong to K5. This leaves the
agreed kill test only partly done (section 10).

**Prior-exposure disclosure.** All 147 plain were run through the frozen caller (H8) and have fragment-level PSV states
(H14); 144 had site/fragment/zone quantities in H11 (including the frozen H6 model's tag and posterior), site-level fits
in H20 and an `h6` field in C2; only HG00232, HG03804, NA19682 are outside those. The 17 (1,0) were used by H6, H13, H7, H3,
H4, C1, guard, H16. No per-sample value from those was read by the authors of this record [read: both notes say so]; I
cannot prove it for earlier agents. TRAIN constants (n = 57) are disjoint from the 147 and are not used. No unexposed plain
sample exists. "Test half" therefore means "unseen by this experiment's constants", not "never touched". The positives do
not tune anything and are not independent evidence for the cut.

## 6. Estimators, exactly

**E0 Table.** `examples/noise_counts.rs` (new file; `src/` unchanged) calls the crate's `get_reads_by_region` twice, once with `dsnp1` (D6 positions) and once with
`dsnp2` (D7 positions), with the same `dindex`, `min_mapq` 0 and no insert filter, as `get_supporting_reads` does. The lookup is
`get_snp_position(data::SNP_FILE, "chr38", None)` (what the product's autodetect gives for chr-prefixed BAMs, nchr `chr22`); the program first checks
`reader.header().tid(nchr)` and exits non-zero if the contig is missing (the crate returns empty sets with Ok in that case), and any `Err` from the crate
aborts the sample (no zero fill). It merges with `merge_reads` as the product does: D6_i = the union over both calls and both strands of the allele-1 sets
(names showing the D6 BASE at either locus), D7_i likewise from the allele-2 sets. It writes these native, unthinned sets (one sorted name list per site
and base) to `RF/run/<sample>.names.json.gz`. Thinning, votes and cells are applied by `analysis.py` to the finished sets, which equals thinning before
counting because the decision is per name and nothing in the counting looks at other names. A fragment = a read name; mates share it. A name in both
D6_i and D7_i (mates that disagree) is D6_i intersect D7_i, returned by the same two calls. Sites 7-8 (comma-separated 16-mers, 10-mer) go through the
same call. `noise_counts` is run only by `analysis.py`, which refuses a sample of a half it may not read yet (R9).

**E1 Thinning (30x arm = primary).** `D_s` = median over the 50 `norm` rows of `CYP2D6_region_38.bed` of
`samtools bedcov -g 0x200 -G 0x800` / 2000. `q_s = min(1, 30/D_s)`, stored in `thin.json` with 17 significant digits (Python `repr`) and read from there by `analysis.py` and `gene_blind.py`. A name is kept iff `(FNV1a64(name) >> 32)/2^32 < q_s`
(FNV-1a, 64 bit, offset `0xcbf29ce484222325`, prime `0x100000001b3`, over the name bytes). One decision per name, the same at
every site and cell. The native arm uses `q_s = 1`. The duplicate rule is the counter's own, so "30x" is 30x of the
fragments that are counted (the effective depth of the draft that kept duplicates would be about 26x).

**E2 Cell vote.** For a cell with site set S and every kept name: `a` = sites of S whose D6 set holds it, `b` = sites whose D7
set holds it. D6 if `a > b`, D7 if `b > a`, **dropped if `a = b`** (including 0 = 0). `k` = D6 names, `n` = D6 + D7 names. A
fragment that touches two cells counts in each. This is the frozen H6 rule verbatim.

**E3 Cells (rows of `CYP2D6_SNP_38.txt`, counted from 0 after the header; sites 0-2 unused).** One table of (name, site,
class); the nine cells are views of it, one run.

| Cell | Sites | n sites | Cell | Sites | n sites |
|---|---|---|---|---|---|
| A | 3-8 | 6 | BC | 9-73 | 65 |
| B_T / C_T | 9-39 / 40-73 | 31 / 34 | D43 | 74-116 | 43 |
| B_P / C_P | 9-37 / 38-73 | 29 / 36 | D29 | 74-82 and 97-116 | 29 |
| | | | E (block) | 83-96 | 14 |

**E4 N and f.** N = 4 and f = 0.5 from the label, checked by A1. No depth-model error enters. For the (1,0) positives N = 3,
f = 1/3.

**E5 Hashes.** Control R5 splits each sample's names by `(FNV1a64(name + "|c9") >> 63)`. Plants use `FNV1a64(name + "|plant")`.
Neither shares bits with the thinning hash.

**E6 Carrier.** A sample is a carrier of a cell if the HPRC VCF has, at a site of that cell (the position of a single-base site; any position inside the k-mer
of sites 7-8), an ALT allele in either haplotype that is not itself an accepted D6 allele of the site file (site 7 lists two D6 16-mers; the record
C>G at its first base turns one into the other and removes no vote). The list is `pw/carriers.tsv` (one row per (sample, cell) pair, the 147 plain samples; 105 rows, 28 samples, sha256 prefix `8f770bf68983cfff`), written at S0 by `pw/lock_carriers.py` [measured: `pw/lock_carriers.py`, `.out`].

**E7 Reference-half order.** The analysis step that writes `flips.json` (`n_bar`, `n_q10`, `rho`) reads only the n columns;
the step that reads k runs after it. Flips come from the reference half only.

## 7. Arms

1. **30x arm** (primary), all nine cells.
2. **Native arm** (`q_s = 1`): used only by control R8.
3. **Layouts T, P, three-zone** and **Q4 cells** are views of the same table, not extra runs.
No other arm. N = 3, 5, 6, sites 0-2, thin input and phase are out of scope (section 13).

## 8. Controls that must be able to fail

Made-up data (free; S1, before any real sample). Real-sample controls follow.

| # | Control | Alive when | Dead when |
|---|---|---|---|
| M1 | **Counting.** The made-up BAM of `instrument_probe` (4,448 hand-labelled cases at all 117 sites and both loci: strands, MAPQ 0/20/37/60, duplicate, secondary, supplementary, QC-fail, deletion, N-skip, last-base room, Q2 base, mates D6/D7), compared with a separate CIGAR walk. Mutants (none touches `src/`): the expectation file with duplicates counted; the expectation with room rule `>=`; and the **D6/D7 swap** of the two output sets of `noise_counts`. The generator is `cyrius-rs/examples/noise_madeup.rs`, built from `work_instrument/crate/examples/instrument_probe.rs` (keep `load_sites`, `cases`, `write_bam`, `generic_expectation`; drop `observe`, `Obs`, `crate_sets` and checks C2-C4) and writes `expected.tsv`; the comparator in `analysis.py`'s tests reads the `noise_counts` output file. | The real program: 0 of 117 sites differ in every check. Each mutant: at least one **gene-aware** check differs. | Any difference in the real program, or any mutant that passes every gene-aware check. (Gene-blind sums and hashes cannot see the swap [measured: `instrument.md` 3].) |
| M2 | **Coordinate probe.** One made-up fragment per probe site i in {2, 3, 8, 9, 37, 38, 39, 40, 73, 74, 82, 83, 96, 97, 116} carrying D6 bases at i only; positions read from `CYP2D6_SNP_38.txt` itself. Also assert the T-layout borders equal `REP_END 3, EXON9_END 9, INTRON4 40, INTRON1 74` read from the source text of `cnv_hybrid.rs` by regex (`const REP_END_POSITION: usize = 3;` etc.; they are private and cannot be imported); the P-layout border 38 is asserted against the table in E3. | Each probe is counted by exactly the cells listed in `pw/derive_counts.out` [C6] (for example site 38: B_T, C_P, BC; site 39: B_T, C_P, BC; site 40: C_T, C_P, BC; site 2: none). Borders equal. | Any probe in a different cell, or any border off by one. This is the only control that sees a one-site shift; the 2-site move of Q3 rests on it. |
| M3 | **Cell vote.** Made-up fragment tables with hand-set (k, n) in all nine cells: ties, a name on both sides of a site, mates that disagree, a fragment across a border. New script against a verbatim copy of `zone_counts_from` (`exp-H6/scripts/frozen/eval_ds.py` lines 98-107, from `def zone_counts_from(fr_sample):` to `return out`; sha256 of the copied text recorded in the test) whose zone ranges are the nine cells of E3 and whose input is the table converted to `{"sites": [[d6 ids], [d7 ids]], ...}`. Mutants: ties counted as D6; per read instead of per name. | 0 differing (k, n); each mutant differs. | A mutant passes. |
| M4 | **Estimator recovery.** Made-up cohorts (m = 147), n = the 147 thinned gene-blind counts of cell C_P (column `C_P_30` of `pw/gb_plain147.tsv`) x 0.98 (S1 runs before S2a, so no S2a table exists yet), planted spread s in {1.0, 1.2, 1.5} and b in {0, 0.5}, 20 fixed seeds (written in the script). | s within +-11.7 % (2 SE), counted as one check, and b within `2*s/sqrt(147)`, counted as a second check, each in at least 15 of 20 seeds in every setting (a correct estimator passes one check with probability 0.9998 and all 12 checks (6 settings x 2) with 0.9976 [measured: binomial, per-seed 0.9545; `pw/lock_numbers.out`]). | Fewer than 15 in any setting for either check; or an estimator returning s = 1 passes at s = 1.5 (estimates at 1.0 and 1.5 differ by < 0.25). |
| M5 | **Rules respond.** 2,000 made-up cohorts per setting at m = 147 (normal z; the first 77 stand for REF, the last 70 for TEST), true s planted, the full Q2 code, n = reference-half table (at S1: the 77 REF rows of `pw/gb_plain147.tsv`, by `pw/plan_split.tsv`, times each of 0.88, 0.90, 0.95 and 1.00: four runs, every band inside in all four; at S3: the reference-half voter counts). The bands in this row are fixed numbers. They were checked now at voters / gene-blind = 0.88, 0.90, 0.95 and 1.00 (the range R3 allows), with the reference-half rows and with all 147 rows [measured: `pw/lock3_m5.out` part a, 100,000 cohorts per point, full Q2 rule; `pw/lock_m5.out`, all 147 rows, 2,000 cohorts per point]. With 2,000 cohorts per setting and the reference-half rows a correct implementation passes all 11 bands with probability 0.9993 at 0.88 and 1.0000 (four decimals) at 0.90, 0.95 and 1.00, so 0.9993 for the four S1 runs together (200 cohorts would give only 0.72 at 0.88). With all 147 rows the figure at 0.88 would be 0.90: the tight band is B_P at s = 0.85, true P(hard) 0.635 with the reference-half rows and 0.614 with all rows, against the limit 0.60 [measured: `pw/lock3_m5.out` parts a and b; the earlier `pw/lock2_small.out` took the 2,000-cohort value 0.628 of `pw/lock_m5.out` as exact and gave 0.991]. At S3 the script reruns the simulation with the S3 reference-half n table and compares it with the same bands; it rewrites no band. | P(hard): C_P at s = 1.0 >= 0.97 and at 1.7 <= 0.03; B_P at 0.85 >= 0.60 and at 1.0 <= 0.20; A at 0.9 >= 0.80 and at 1.2 <= 0.05; BC at 1.5 >= 0.85 and at 1.9 <= 0.12; D43 at 1.2 >= 0.90 and at 1.6 <= 0.05; D29 with 3 samples shifted by 4 SD at s = 1.0 in [0.40, 0.92]. | Verdicts the same at all planted s, or outside any band. |
| M6 | **Cut and count, synthetic null.** 20,000 replicates of (77 fit, 70 test), k = 4, planted s 1.3 and 1.5; then test spread x1.18; then the cross-fit count at k = 1, 2, 3, 4 and true s 1.0 to 2.0, at least 100,000 replicates per (k, s). Mutants: normal cut with MAD scale; 1 % per row instead of per sample. | Per-sample alarm rate in **[0.75 %, 1.25 %]** at both s (measured 0.88 %, 0.97 %); with test spread x1.18 in [2.3 %, 4.2 %] (measured 3.25 %); P(A >= 5) <= 0.065 and P(A >= 8) <= 0.010 for every k and s (largest true values 0.0534 and 0.00725, both at k = 1, s = 1.75) [measured: `pw/sim_q5_k14.out`; rates in `pw/sim_misc.out`]. | Rate outside the band; mutants give 2.1-2.2 % and 3.7-3.9 % [measured] and must fall outside. At true s = 1.0 the rate is 0.2-0.3 % (cut wide, floor binding); that is a stated property, not a control. |
| M7 | **Hashes, thinning, split.** Two runs give identical files; thinned names are a subset of native; kept fraction within 4 binomial SD (0.028 at 5,000 names) of 0.50, 0.73, 0.90 **(this clause and its mutant are report only at lock: "Unresolved at lock", U3)**; shuffled input gives the identical split; removing any sample moves no one; a made-up pedigree with a sibling pair and a parent-child pair keeps each pair in one half. | All hold. | A salted hash changes between runs; a wrong modulus fails the fraction; a row-order split separates a pair. |
| M8 | **Q4 rules.** Made-up cohorts, block variance planted at 1x and 6x its neighbours (nested sets: `z_D43 = sqrt(w) z_D29 + sqrt(1-w) z_E`, w = 0.88); one planted carrier (z shift `0.5*sqrt(100)`). | Rule (b) picks D29 in <= 0.02 of cohorts at 1x and in >= 0.85 at 6x (measured 0.000 and 0.92; a build with 1.96 SE in place of 1.645 would give 0.86 at 6x, so this band cannot tell the two apart and the factor is fixed by the rule text [measured: `pw/sim_misc.out`, `pw/lock3_small.out` part 2]); 2,000 made-up cohorts per setting, block constants fitted on the 77 REF samples as the real rule does, all 147 scored with c_E (4.12): rule (a) fires on the planted carrier (the carrier's own \|z_E'\| above c_E) at the simulated power +- 0.10 (0.73 / 0.51 / 0.31 at s = 1.0 / 1.2 / 1.4, so [0.41, 0.61] at s = 1.2 [measured: `pw/lock_q4.out`]) and on a null cohort in <= 0.05 (simulated 0.004-0.036 at s 1.0-1.6). | Outside any band. |

Real samples.

| # | Control | Alive when | Dead when |
|---|---|---|---|
| R1 | **Identity** (A2) and **N-check** (A1) on all 147 + 17, S2a. | As A1, A2. | As A1, A2: stop. |
| R2 | **Sign gate** (A6), S3, 17 (1,0), prints four signs only. | Four negative. | Any non-negative: stop. Necessary condition only. |
| R3 | **Count glue** (A4) on every plain sample in use, S3 (REF) and S4 (TEST); for the 17 positives the "not above 1.00" clause only, S3. | Per cell and half, the median over the plain samples in use of `n_voters/n_gb` is in [0.88, 1.00], no sample (plain or positive) is above 1.00, and no plain sample is below that cell's median `r` by more than `max(5*sqrt(r(1-r)/n_gb), 0.06)` (same rule as A4). | Outside: stop. |
| R4 | **Two implementations** (A5) on all real pairs. | 0 differing. | > 0: stop. |
| R5 | **Within-sample split.** Each sample's kept names split by the C9 hash bit; `z_w = (k_a/n_a - k_b/n_b)/sqrt(0.25*(1/n_a + 1/n_b))` per cell; SD of z_w over the samples in use (REF 77 in S3, TEST 70 in S4, pooled 147 in S5), per cell. | SD in **[lo_m, hi_m]** = `sqrt(chi2_(0.001,m-1)/(m-1))` to `sqrt(chi2_(0.999,m-1)/(m-1))`, in every one of the 9 cells, `m` = samples in use in that stage (0.757-1.256 at 77, 0.745-1.269 at 70, 0.823-1.184 at 147 [measured: `pw/lock_numbers.out`]). | **Below lo_m: the lower tripwire** (double counting, ties). Above hi_m: fragments are not exchangeable inside a sample; the excess is labelled within-sample; the bar in copies is unchanged. |
| R6 | **Table-level plant** on the plain samples of each half. S3/S4 write the plant-modified (k, n) tables (they need no constants); the flags are counted at S5: TEST plants are scored with the REF constants of `ref_results.json`, REF plants with the constants fitted on TEST (direction 2 of Q5). Before the vote, drop every D6-voting name whose plant hash is below 0.5 (D6 share 0.5 -> 1/3: a one-copy loss with D7 intact; dropping 1/3 would give 0.4, not 1/3). Claim stays "plain". | In each K_ref row the number of flagged samples lies in [lo, hi] of the Poisson-binomial sum of closed-form powers `pi_i = P(\|N(mu_i, sd_i^2)\| > c_k)`, `mu_i = (2f' - 1)*sqrt(n_i')/s* - 0.23*b_ref/s*`, `f' = 1/3`, `n_i' = n_i - k_i/2`, `sd_i = sqrt(0.889 + 0.593*(s^2 - 1))/s*`, with `s` = SD (ddof 1) of z over the fit half's non-carriers (the plant keeps 0.889 of a sample's own offset, and 0.77 of it after the change of n, which leaves `-0.23*b_ref`; the excess variance scales by 0.593 = 0.77^2 [measured: `pw/lock_r6.out`, simulated plant against the formula; arithmetic in `pw/lock3_small.out` part 4]; the 0.889 inside `sd_i` is the counting variance `4f'(1 - f')`; measured around this mean term, with `n_i'` from the sample's own `k_i`, the counting variance is 0.81-0.82 [measured: `pw/lock3_r6.out` part 1], and 0.889 is kept as the constant with which every stored rate of this row was measured). Band: `lo` = smallest j with P(X <= j) >= level/2, `hi` = smallest j with P(X <= j) >= 1 - level/2, with per-check level `1 - 0.95^(1/c)`, `c = 3 * (number of K_ref rows)` (R6 on two halves plus R7 (i)); for 4 rows c = 12 and the level is 0.00427 [measured: `pw/lock_numbers.out`]. The Poisson-binomial band treats `b_ref`, `s_ref*` and `s` as known, but they are fitted on 77 (or 61) samples and shared by all scored samples, so the band is a check and not a 5 % test. Measured with this formula, cut and level on 20,000 made-up cohorts per setting (the plan's own cross-fit, both directions), a **correct** pipeline kills a row (outside the band in either direction) with probability 0.1-1.0 % per row at true s = 1.0 (cell A: 2.9 %), 1.1-3.4 % at 1.2 and 2.9-4.6 % at 1.4 (C_P 0.93 / 2.5 / 4.4 %; D43 1.0 / 2.8 / 4.6 %; BC 0.13 / 1.1 / 2.9 %; A 2.9 / 3.4 / 3.7 %), against a design value of 0.43 % per direction [measured: `pw/lock2_r6_kill.out`, `pw/lock2_r6_kill.py`]. Those runs fitted the constants on all 77 / 70 samples of the fit half; with the fit on the non-carriers of the cell only, as the real cross-fit does (61-75 and 62-67 samples), the rates are C_P 1.2 / 3.3 / 5.2 %, D43 1.1 / 3.0 / 4.5 %, BC 0.14 / 1.15 / 3.5 % and A 3.4 / 4.1 / 4.3 % at s = 1.0 / 1.2 / 1.4 [measured: `pw/lock3_r6.out` part 2, 20,000 made-up cohorts per setting]. For several rows the chance that at least one is killed is at most the sum of these rates (about 10 % for A, C_P, D43 and BC together at s = 1.2, about 7 % for A, BC and D43, which can stand in one K_ref [measured: `pw/lock3_small.out` part 3]; less, since the rows overlap). A false death costs a display row, never a false PASS. R7 (i) is calibrated: 0.1-0.5 % at s 1.0-1.4 [measured: `pw/lock2_r6_kill.out`]. Rows with mean `pi` below 0.9 are labelled "cannot see a deletion", not dead. **This label is report only at lock: it has two readings, cannot support a PASS-capable row and decides nothing ("Unresolved at lock", U2).** | Flag count outside the band: the table, vote, z or cut path differs from the formula, or (at the rates of the Alive column: for C_P, D43 and BC about 1 % or less per row at s = 1.0, 1-3 % at 1.2 and 3-5 % at 1.4) the band was crossed by the error of the fitted constants; the row stays display-only and is **not** re-tested with another cell or layout. Power at the bar is not 1: for C_P at n = 390 it is 0.94 at s = 1.2 and 0.80 at s = 1.4 (cut 3.354, b_ref = 0) [measured: `pw/lock_r6.out`]. |
| R7 | **Positives, real.** The 17 (1,0) (N = 3, f = 1/3), S4. (i) Wrong claim: "plain", same band rule and level as R6 per row and the same label (a row whose mean `pi` over the 17 is below 0.9 is "cannot see a deletion", not dead; at s* = 1.2 the mean `pi` is 0.61 for A, 0.62 for B_T, 0.90 for C_T, 0.91 for D43, 0.93 for C_P and 0.99 for BC [measured: `pw/lock3_r6.out` part 3]), with their own n and no plant (so `mu_i = (-sqrt(n_i)/3 + d)/s*` with `d = b_pos - b_ref` taken as 0, i.e. the 17 carry the same offset as the plain samples and it cancels in `z - b_ref`, and `sd_i = sqrt(0.889 + s^2 - 1)/s*`; `d` is not measured: for cell A at s* = 1.2 the predicted misses of 17 are 4.4 / 6.7 / 9.1 at d = -0.43 / 0 / +0.43 and 0.5 / 15.5 at d = -1.88 / +1.88, for C_T 0.8 / 1.7 / 3.1 and 0.0 / 10.7 [measured: `pw/lock2_small.out`], so a row with a large offset such as A (-1.88 on record) is read with that in mind; the 0.23 and 0.593 of R6 come from the plant and do not arise here); the **minimum over the 17 of \|z'\|/c_k** is reported. (ii) Right claim: claim f = 1/3 (`z_c = (3k - n)/sqrt(2n)`, divided by the same `s_ref*`, `b = 0`, same cut). Also reported: how many of the 17 are flagged by at least one K_ref row. | (i) Flag count per row inside the band; predicted expected misses of 17 at s* = 1.2 and the k = 4 cut 3.354: A 6.7, B_T 6.5, C_T 1.7, D43 1.5 (at s* = 1.0: 2.6, 2.4, 0.2, 0.2; at 1.4: 10.2, 10.1, 4.7, 4.3) [measured: `pw/lock_r6.out`, closed form on the n of `pw/gb_pos17.tsv` x 0.98; a direct simulation of 17 positives gives 6.6 and 1.6 against 6.7 and 1.7 for cells A and C_T at s* = 1.2]. (ii) At most **2** of 17 fire (P(>= 3 of 17) = 0.0006 at 1 % per sample). | (i) outside the band; (ii) 3 or more fire: the label arithmetic or the transfer from N = 4 to N = 3 fails; positives are then listed and give no support. |
| R8 | **Spread scales with n.** Paired delete-one jackknife of `d = (s30^2 - 1)/n_bar30 - (s_nat^2 - 1)/n_bar_nat` for each hard row (native and 30x arms, same samples). | `\|d\| <= 3 SE_jk`. | Above: the excess is not proportional to n; the 30x result stands alone and is **not** extrapolated to other depths. |
| R9 | **Seal.** `analysis.py --arm test` first runs `lock.py check`, in this order, stopping at the first failure: (1) F = the commit that added `experiments/zone-noise/lock.json` (`git log --diff-filter=A --format=%H -- experiments/zone-noise/lock.json \| tail -1`) has a message starting `freeze:` and `git merge-base --is-ancestor F HEAD` succeeds; (2) the sha256 of every file listed in `lock.json` equals its entry (latest amendment entry if any): this plan, split TSV, carrier list, `noise_counts.rs`, `noise_madeup.rs`, `analysis.py`, `lock.py`, `gene_blind.py`, the tests, `ref_results.json`, `flips.json`, `thin.json`, and the `run_hashes.tsv` rows of the 77 REF samples and the 17 positives; and `git diff --exit-code F HEAD -- cyrius-rs/src cyrius-rs/data cyrius-rs/Cargo.toml cyrius-rs/Cargo.lock` prints nothing; (3) clean means `git status --porcelain -- cyrius-rs experiments/zone-noise docs/superpowers/plans/2026-11-11-zone-noise.md` prints nothing (untracked files elsewhere in the repository root, such as the two PDFs, are outside the list; `target/` is ignored); (4) `ledger.tsv` holds only its header line. It then appends `started <HEAD sha> <lock.json sha256>` BEFORE any TEST BAM is opened, runs `noise_counts` on the 70 TEST BAMs and records their sha256 in `run_hashes.tsv`, writes the S4 tables, and appends one `finished` line. | The committed ledger has exactly one `started` line and one `finished` line, followed by the S4 tables. | Two `started` lines, or a `started` line without `finished` and tables (a crash after the first TEST BAM was opened): the test half is spent; the result is labelled exploratory and moves no verdict. A crash is not repaired by a rerun. |
| R10 | **Leave-out.** For each hard row: `s` with the top 1 and top 3 samples out; list of the 10 largest \|z - b\| by ID after the result commit, each marked VCF carrier or not. | Reported; top-3 share <= 0.21. | Share > 0.21: flag raised (Q2); no veto. |

Ways the pipeline could manufacture a result, and the check: counting differs from the product (M1, R3); a shifted zone
(M2); vote or analysis bug (M3, R4); a flat estimator (M4); a rule that never changes (M5); a cut that fires always or never
(M6, R6, R7); thinning related to allele (A3, R3); label or locus swap (M1 swap mutant, R2); wrong BAM for a sample (R1); double
counting that fakes "four zones" (lower tripwire, R5); reference half leaking into test (R9, K_ref, E7); a cell chosen
with test data (K_ref); circular selection by the caller's output (selection uses label files and file existence only;
the JSON is read for `Total_CN_raw` only); bootstrap passed off as replication (none used); a loose scorer (every flag
is the cut above; alarm counts and IDs are printed).

## 9. The trivial baseline beside it

**B0:** no calibration: `b = 0`, `s = 1`, cut = normal Sidak cut for the same k (3.022 at k = 4), same rows, same
non-carrier samples, one pass over all of them (no fit). **Calibration earns its place iff B0 has at least 4 more alarms
than A.** Otherwise the answer to Q5 is B0, which needs no reference cohort. P(trigger) = 0.03 / 0.31 / 0.82 / 0.99 at true s
= 1.0 / 1.1 / 1.2 / 1.3 [measured: `pw/sim_misc.out`; threshold 4 chosen because 2 and 3 trigger at 0.30 and 0.11 when
B0 is exactly right]. At true s = 1.0 B0 is right and the calibrated cut is merely wide. Also reported: the all-binomial
prediction of every bar (all cells hard if counting were the only noise). The status quo of Q2 (four zones, border 40) is
step (2) and needs no separate run.

## 10. What ends what, and what it cannot say

**Ends:**
- R1, R3, R4, R9 dead, or A1 fails (> 10 set aside): no result is reported (A1: back to the owner).
- Lower tripwire or the lower edge of R5 (section 2): no verdict until double counting is ruled out.
- Fewer than 15 of the 17 positives pass A1: R2 cannot run and S3 stops (back to the owner).
- Q2: no row hard: **zone rows cannot remove PASS at about 30x**; the H6 idea of a zone profile as PASS evidence is dead at this depth.
- Q5: **A >= 8**: constants do not carry from person to person; zone rows stay display-only. **A >= 5**: the 1 % budget is refuted, rows stay display-only, the cut goes to K-follow-up.
- A row failing R6 or R7 (i) never touches PASS; it is not rescued with another cell or layout. A correct pipeline fails an R6 row (C_P, D43, BC) in about 1 % of runs or less at s = 1.0, 1-3 % at 1.2 and 3-5 % at 1.4 per row (section 8, R6); that is the price of the rule and costs a display row only.

**Cannot say:**
- That 1 % is certified. Counting alarms cannot (zero alarms in 70 bound the rate at 4.2 %; in 147 at 2.0 %; 299 samples would be needed for 1 %).
- Anything for N != 4. All plain samples are N = 4; f(1-f) is at its worst case. The N = 6 false-alarm figures cannot be confirmed here. R7 (ii) is the only transfer test, and it uses N = 3.
- That hard here means hard in general: "hard" is a necessary condition at N = 4.
- Whether the idea works for shapes other than a whole-gene loss: (3,0), (3,1), (4,2), (5,3) and every body-breakpoint hybrid are label silent and unscored (K5). The agreed kill test (b) "correct calls stay quiet" is covered only for N = 4 plain and N = 3 deletions; (a) "wrong shapes flagged" only for a one-copy loss, planted and real.
- Half-copy sensitivity (K5). Sensitivity at the bar is below 1: R6 prints it.
- Whether a *35.002 carrier would be flagged or missed: no VCF record, and the arm is a default (Q4).
- Hidden sequence variation: "plain" is plain by length. Assembly versus the cell line: unchecked.
- Real 30x libraries: the 30x arm is a 41x library thinned by name; library-level effects of a shallower run are absent. R8 tells only whether spread scales with n.
- Person-level repeatability (H18 found r = 0.01 across libraries [read]).
- Independence of neighbouring zones (a layout fact; residual correlation is too coarse at this size). Q3 is a default, not a finding.
- Ancestry effects beyond what the split shows (EAS 5 and 7 per half).
- Anything about sites 0-2, the spacer, `Total_CN`, phase, or whether any particular call is right.

## 11. Predictions (written now; PREDICTED, not run)

| Item | Prediction | Basis |
|---|---|---|
| A1 set aside | 0-3 of 147 | largest depth residual on record 0.435 [read] |
| Voters per cell | A 0.90-0.95, other cells 0.95-1.00 of the gene-blind counts in section 3 | ties and neither-allele reads; 99.5 % carry one allele [read: `statistics_first__numbers.md:108`] |
| s, 30x arm | 1.0-1.4 per cell; mid-range 1.2 | priors above |
| b | A about -1 to -2 (sites 3-6 had -1.88); other cells within +-0.43 | [read] |
| Q2 | A not hard; B_P and B_T not hard (P about 0.8); C_P, BC, D43 hard. **Three zones** (A display, BC, D43): probability 0.75; four zones with border 39\|40: 0.10; with 37\|38: 0.02; no hard middle but a hard D or A: 0.08; idea ends: 0.03; other 0.02. | dead-band table; the 1.36 on record for the old 40-73 cell would make C_T unresolved |
| Q3 | T by default in every world where B is hard at all | table |
| Q4 | D43 (no veto): 0.85 | no VCF carrier |
| Q5 | A <= 4: 0.80; B0 trigger: 0.55 | operating curves above and a mid-range s of 1.2 |
| R2 | four negatives: 0.97 | |
| R7 (i) | observed within band | closed form |
| Surprise I would not be astonished by | s-hat below 1 in a zone (the 0.88 on record): then the lower tripwire may fire, and the floor `max(1, .)` binds | prior row (a) |

The predictions were written after seeing the range 0.88-1.36 and the gene-blind n; thresholds were not chosen to move
the predicted outcome across a line (B_P and A sit at the edge by arithmetic, not by choice).

## 12. Order of work (the test half is read once, last)

1. **S0 `plan:`** this file; `pw/plan_split.py`, `plan_split.tsv`; `pw/gene_blind_counts.py`, `derive_counts.py` and `.out`;
   `pw/sim_*.py`, `pw/lock_*.py`, `pw/lock2_*.py`, `pw/lock3_*.py` and outputs; the carrier list `pw/carriers.tsv`. Carrier recount re-run on the final list (0 at the tract [measured: `pw/lock_carriers.out`, cell E]).
2. **S1 `code:`** `noise_counts.rs`, `noise_madeup.rs` (made-up BAM and `expected.tsv`, from the probe), `analysis.py`, `lock.py`, `gene_blind.py` (the logic of `pw/gene_blind_counts.py` with every path an argument, a temp file for the bed, contig name from the header). Run M1-M8 on made-up data only; check M5 against its fixed bands. Every alive
   outcome holds and every mutant fails, or stop. Code hash recorded. No real BAM.
3. **S2a gene-blind, all 147 + 17:** `D_s`, `q_s` (`thin.json`), A1, A2, A3, A8, `n_gb`. **Test BAMs are opened here for depth,
   header, names and total-copy checks only; no vote, no k (S2a runs `gene_blind.py` only, never `noise_counts`).**
4. **S3 reference half (77), the 17 positives and the sign gate:** `noise_counts` is run only by `analysis.py` (`--arm ref` on the 77 and the 17; `--arm test` on the 70 after the seal; each refuses a sample of the other group). The raw tables of the 17 go to `RF/run/` (sha256 in `run_hashes.tsv`, locked at the freeze). Vote, `n` first (`flips.json`), then k. R3, R4, R5, Q1 on REF, `b_ref`, `s_ref*`,
   `c_k` per cell and k, REF-only Q2 -> K_ref and layout, provisional Q3/Q4, `rho`, sharing recount, M5 rerun with the S3 reference-half n table against the same bands.
   R2 prints four signs. **`freeze:`** commit: `ref_results.json`, `flips.json`, `thin.json`, `lock.json` (sha256 of plan, split TSV,
   code, those files), empty ledger. After this the only allowed edit is a bug fix in code (not in the plan, split, `ref_results.json`, `flips.json`, `thin.json`) recorded
   in an `amend:` commit that appends an entry (file, old sha256, new sha256, reason) to the `amendments` list of `lock.json` and changes no threshold; R9 compares each
   file with its latest entry. A stop before the freeze (R2-R5, A1-A3, tripwire) may be answered once the same way, restarting S3 from the vote; a second stop ends the
   run with "no result". A stop at S4 or S5 is reported, not repaired.
5. **S4 sealed (once):** `analysis.py --arm test`. TEST 70 plain at 30x and native, plants at table level. It reuses the S3 tables of the 17 (1,0) and computes their
   R7 flags with the locked constants. It writes **every table S5 needs** (k, n per sample and cell for both arms; C9 splits; plant-modified tables) and the ledger
   lines `started` (before the first TEST BAM is opened) and `finished`.
6. **S5 arithmetic only, no BAM:** R6 flags (section 8); pooled Q1-Q4; REF-only and TEST-only verdicts; direction 2 of the cross-fit; Q5 counts by
   carrier status; B0; R5-R8, R10. **`result:`** commit appends outcomes and the ledger. A gate that dies after the test half was
   read leaves the half spent; the result says so, and a re-run is labelled exploratory and cannot move a verdict.

## Lock audit (2026-11-11)

Three auditors read the draft before the lock (arithmetic; two independent readers; a builder who had to see how each step is built). **34 must-fix
edits** (14 builder, 11 two-readers, 9 arithmetic) were applied; in 4 cases (R5 band, lower tripwire, M6 limits, Q4 cut) the two-readers wording or the
owner's ruling replaced the arithmetic wording. By theme: control bands and stop limits that a healthy run would fail (lower tripwire and R5, A4/R3,
M4, M5, M6, Q4 rule (a), the R6/R7 closed form and band level); steps that could not be built as written (crate calls and contig check in E0,
M1 mutants, M2 constants, M3 reference copy, S1 file list, paths); process gaps (seal and ledger order in R9, freeze and amendments, when the
positives are counted, empty K_ref, what "alive" means for the PASS gate). The reports are in
`/home/parlar_ai/cyrius-research/structure-review/noise/lock_audit/` (`arithmetic.md`, `two_readers.md`, `builder.md`); the edit log is
`applied_round1.md` there. A first verification (`verify_round1.md`: 2 must, 5 should) was answered in `applied_round2.md`; a second one (`verify_round2.md`: 6 must, 10 should) in `applied_round3.md`; the last one is `verify_round3.md`. **No sample was measured between the draft and the lock**; every new number comes from made-up data, a file count or (the carrier list) VCF genotypes
(`pw/lock_*.py`, `pw/lock2_*.py`, `pw/lock3_*.py`, `pw/sim_q5_k14.py`). The fixed owner numbers were not changed.

## 13. Scope (left to other experiments)

K1 (counts written into the product), K2 (sites 3-6 and 7-8 as rows), K4 (cohort size for 1 %), K5 (shapes other than a
one-copy loss, half-copy sensitivity, the label-silent classes), K6, K7 (likelihood-scale cut), K8, K9 (thin input); the
*78 numbering; extra sites; N = 3, 5, 6 spread; phase and cancelling pairs; the product's own mode vote; Total_CN and spacer error.

**Cut from the drafts and why** (full list in `PLAN_NOTES.md`): A1/A2 as cells (A2 cannot pass the bar even at counting noise: 4.65 SD); `tau`; strata by ancestry (EAS 5-7
per half cannot test 0.43); the cut for all three layouts' K_ref; B1 half-copy rule; A7/A8 report items; the five-part Q5
gate; the drop-one clause; check (f) on `d67_snp_raw`; planted-shift by arithmetic.

## 14. Cost (hours)

| Step | h |
|---|---|
| S0 lock (recount, commit) | 1.5 |
| S1 counting example, made-up BAM generator, analysis, lock and gene-blind scripts, tests, M1-M8 | 17 (16-18) |
| S2a gene-blind pass on all BAMs, thinning file | 1.5 |
| S3 reference half, sign gate, freeze | 3 |
| S4 sealed run | 2 |
| S5 arithmetic, report | 3 |
| **Total** | **28** (27-30) (machine time under 1 hour; counting 0.3-2 s per sample [inferred, `instrument.md` 4]; `gene_blind_counts.py` took 14 s for 147 BAMs [measured]) |

## Owner decisions (settled)

1. **Q4 default: D43 or D29? Chosen: A.** D43 with the 14-site block shown as a display row; the data overturn it only through rule (a) (block-only z) or rule (b)
   (a variance ratio above T4). Described to the owner before the lock question; not asked as a separate question (see the sign-off). There is no tract carrier
   in the VCF, so the experiment cannot show a benefit of dropping the block, and D29 costs 7 % counting SD and is hard less often (true s 1.29 against 1.38 at 50 %).
   A production *35.002 carrier would then give an unexplained D row; row E would show it.
2. **What does an unresolved zone become? Chosen: A.** A display row: a cell is hard only if its upper bound clears the bar (answered "Lock and run"). A wrong hard vote can remove or
   grant PASS wrongly; a display row costs nothing. The price: A and B_P can be hard only at counting-noise spread, so the likely answer is three zones.
3. **Which depth is primary? Chosen: A.** Hash-thinned to 30x of counted fragments, native 41x only for control R8 (answered "Lock and run"). R8 tells whether spread scales with n.

## Unresolved at lock

The last verification (`RF/lock_audit/verify_round3.md`) found 4 must and 10 should. No verification round was left after it, so nothing in this
section was checked by an independent reader. A must that stood was not repaired with new rule text: the control or rule it touches is set to
**report only: it cannot stop the run, cannot support a PASS-capable row, and decides nothing**. Two round-3 edits were taken back word for word
(their text is again the text that rounds 1 and 2 verified). Where this section and the text above disagree, this section governs. No owner number
is touched. The owner may lift U2 or U3 by a decision written into this record **before S3** (before any reference sample is counted). The numbers
of this section: `pw/lock3_unresolved.py`, `.out` (made-up data, arithmetic, counts from `pw/carriers.tsv`).

| # | Finding of the last verification | What was done | What stands |
|---|---|---|---|
| U1 | V3-M1. The stop sentence written into section 12 step 4 in round 3 ("a stop with no bug in code ... ends the run") contradicted sections 2 and 10, where a lower-tripwire or R5 lower-edge stop is "a look, not a verdict". | The sentence was put back to its earlier wording, word for word. | The lower tripwire and R5 are as sections 2, 8 and 10 state them and are **not** downgraded: the contradiction is gone, and a downgrade would remove the stop against double counting. Still open (a "should" of round 2, V2-S5): the sentence does not say what follows a stop that no bug in code explains, from which step A1-A3 restart, or what a failed M5 rerun at S3 does. |
| U2 | V3-M2. R6, "Rows with mean `pi` below 0.9 are labelled "cannot see a deletion"": R6 scores two sets per row (TEST plants with REF constants, REF plants with TEST constants) and the text does not say over which the mean is taken. For a correct pipeline the two directions disagree in 45-47 % of made-up cohorts at s = 1.2 for C_P and D43 (6 % at 1.0, 30-34 % at 1.4; BC 0.1 / 5 / 40 %) [measured: `pw/lock3_unresolved.out` part 2]. | The sentence with shares added in round 3 (one direction only) was taken out. **The label is report only.** It is printed under each reading: each direction, and one mean over all planted samples of the row. | The label cannot support a PASS-capable row. The PASS gate of Q5 needs R6 alive for a row, and alive needs the label, so **no row may touch PASS by this record until the owner fixes the reading**; rows stay display rows. The band test of R6 has one reading and is unchanged. The label of R7 (i) has one reading (the 17) and is unchanged. Label shares by reading for C_P at s = 1.0 / 1.2 / 1.4: one direction 3 / 35-37 / 78-80 %, one mean per row 2 / 40 / 91 %, either direction 6 / 59 / 96 % [measured: same file]. The last verification proposes the reading "one mean over all planted samples of the row". |
| U3 | V3-M3. M7, "kept fraction within 4 binomial SD (0.028 at 5,000 names) of 0.50, 0.73, 0.90": the text does not say how the 5,000 names are made. With the hash of E1, names that differ only in their last characters are kept or dropped together: with sequential names (`r0 ..`, `read_000000 ..`) a correct build is 14 to 37 SD off in five of the six cases tried, and it stays within 3.9 SD on 300 lists of names of 16 random hexadecimal characters [measured: `pw/lock3_unresolved.out` part 3]. | **The kept-fraction clause of M7 and its mutant ("a wrong modulus fails the fraction") are report only.** S1 runs the clause on 5,000 names of 16 random hexadecimal characters (seed written in the test) and prints the result. | The clause cannot stop the run and decides nothing. The other clauses and mutants of M7 stand. A3 (S2a) checks the kept fraction on the real names and is unchanged. |
| U4 | V3-M4. Section 2, Q5: "probability 0.56-0.70 (binomial, m = 125-147)" is out of date since the E6 carrier definition. | Not edited above. With `pw/carriers.tsv`, m (samples that are non-carriers of every K_ref cell) is 119-142 over the 15 K_ref the cascade can give (119-123 when a middle row is in K_ref; 147 only if no carrier is removed), and the probability is 0.52-0.68 (0.70 at 147) [measured: `pw/lock3_unresolved.out` part 1]. | Descriptive text; no rule or stop reads it. The conclusion of that sentence (the count separates 1 % from 4 %, not 1 % from 2 %) holds. |

The 10 "should" of the last verification were not applied (an edit could not be verified any more). They are in `RF/lock_audit/verify_round3.md`:
V3-S1 (the sums "about 10 %" and "about 7 %" in R6 are from the fits on all samples), V3-S2 (M5: the "0.90" with all 147 rows is "about 0.9"),
V3-S3 (A4: the 3.1 % is in `pw/lock3_r3.out` part 1), V3-S4 (S0 does not list `pw/gb_plain147.tsv` and the other tables; they are in the `plan:` commit),
V3-S5 (section 10 is silent on a dead R7 (ii) and words R9 two ways), V3-S6 (S4 does not name R3, R4, R5 and the tripwire on TEST; S1 "or stop"),
V3-S7 (A2 names no region for the read-name check; A8 defines neither "duplicate fraction" nor "2 SE"), V3-S8 (three helper scripts read the site file and
the bed from the main checkout, identical today), V3-S9 (three small descriptive numbers), V3-S10 (M3: the input is one [D6 names, D7 names] pair per site).

## Owner decisions at handback (2026-11-12, before S3)

Written before S3: no sample has been counted by allele (S2a only, gene-blind). The owner took the six proposals of the
handback ("1", 2026-11-12). This section is allowed by "Unresolved at lock" ("The owner may lift U2 or U3 by a decision
written into this record before S3"). No owner number of the sign-off changes. Where this section and the text above
disagree, this section governs. Handback evidence: `/home/parlar_ai/zone-noise-run/handback/`.

| # | Point | Decision |
|---|---|---|
| H1 | U2: over which samples the R6 label "cannot see a deletion" takes its mean `pi` | **One mean over all planted samples of the row**: the `pi` of direction 1 (TEST plants, REF constants) and of direction 2 (REF plants, TEST constants) together. A row with that mean below 0.9 is labelled. The two one-direction means are printed, report only. With this reading U2 is lifted: the PASS gate of Q5 is computed as section 2 states it, and a row may touch PASS only if every condition there holds, with R6 alive = band alive in both directions and not labelled (this reading), and R7 alive = R7 (i) band alive, R7 (ii) alive and R7 (i) not labelled. |
| H2 | U1: what follows a stop at S3 that no bug in code explains (lower tripwire, R5 lower edge, failed M5 rerun, or any other S3 stop) | **No freeze. The run goes back to the owner.** The stop stays in `ref_results.json` for good. S4 may then run only with `--s3-stops-accepted "<owner's reason>"`, and S5 keeps the labels the code gives (R3, R4: "no result"; tripwire, R5, other: "verdict withheld"). A stop that a bug in code explains is answered once as section 12 step 4 says. |
| H3 | Smoke count at S4 | **Used.** `--arm test --smoke-count`: before `started`, the binary S4 is about to use recounts the first REF sample in use; its names file must have the sha256 recorded at S3. The output is discarded. This is the one exception to "each refuses a sample of the other group"; no TEST sample is opened by it. |
| H4 | R6 plant on carriers | **The plant is applied to every plain sample of each half, carriers included**, as written ("the plain samples of each half"). The constants are fitted on the fit half's non-carriers, as written. |
| H5 | Row D in Q2 | **In Q2, "D" is D43**, the Q4 default, the same row as in K_ref (Q5: "row D is D43"). If Q4 ends in D29, the D row is display-only (Q5); Q2's "the idea ends" is still read on D43. |
| H6 | The BAMs S3 and S4 read are the ones S2a checked | **Pinned.** `experiments/zone-noise/bam_pins.sha256` holds the sha256 of the 164 BAMs and their indexes (328 lines; file sha256 starts `b6a8c435c7d9da89`), written at handback from the files S2a read. Before S3 and before S4: `sha256sum -c --quiet experiments/zone-noise/bam_pins.sha256` in the worktree must print nothing; otherwise stop. |
| H7 | The seal lives in one working copy (R9) | S4 runs once, in `/home/parlar_ai/dev/cyrius-rs-zone-noise`, with the documented command. After `started` nothing under `experiments/zone-noise` is reset, cleaned, stashed or checked out, and no other worktree or clone of the freeze runs `--arm test`. The committed ledger is the evidence. |
| H8 | Control M1 could not see a dropped reverse-strand D6 set (found at handback by a deliberate break) | Fixed before S3 in `9ea041b`: case `mq20_d6` is on the reverse strand (still 4,448 cases); test `test_m1_strand_cover` checks that every site and locus has a lone read of each (base, strand) class. |

### Amendment 1, clarified (2026-11-12, before S3, after an independent check of H1-H8)

- **Scope.** "Unresolved at lock" names U2 and U3 as what the owner may lift before S3. This amendment goes further, and says so:
  H2 decides U1 (left open there as a "should"); H3 turns on an option the code already had; H4 and H5 fix one reading of
  existing text; H6 and H7 are process rules; H8 is a fix of a control. None changes an owner number, a threshold, a cut, the
  split, the Q4 default or the Q2 cascade. The owner approved all of them before any sample was counted by allele.
- **H2, the order of steps.** After an S3 stop that no bug in code explains, nothing is frozen until the owner has looked.
  The owner then either ends the run with "no result", or adds the `freeze:` commit (R9 needs it) and runs S4 with
  `--s3-stops-accepted "<owner's reason>"`; S5 keeps the labels the code gives. The rule of section 12 step 4 for a stop
  that a bug in code explains is unchanged: it is answered once, and a second stop ends the run with "no result".
- The U2 wording left in section 8 (R6, "report only") and in "Unresolved at lock" is superseded by H1.
