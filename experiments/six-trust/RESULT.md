# Six trust items: result

Plan: `docs/design/2026-12-03-six-trust-items.md`, locked at `58da615`, amendment 1 at `9591b21`.
Branch `feat/six-trust-items`. Not merged, not pushed.

## 1. In short

- All six items are built. None of them changed a call.
- The full comparison ran OLD (`ecbba88`) against the final build (`14ea024`) on 10,958 runs. All 10,958 are identical (`db921a1`).
- Every count that must be 0 is 0.
- The comparison has no power for one path: the add-one-copy retry. No file of B, S or T reaches it. For that path the grid pin test of item 3 is the only proof (section 4).
- Some values of the new keys are taken by no file. They are named in section 5. For them only unit tests speak.
- Every item came out larger than its estimate (section 7).

## 2. What is new

| # | Item | What a user sees | Code |
|---|---|---|---|
| 1 | Say why there is no call | JSON key `No_call`: the reason, the path, a message. One log line per no-call. | `238ef4a` |
| 2 | Benchmark counts wrong PASS | `bench/score_benchmark.py`: outcomes by Filter, `wrong PASS: k of n PASS` with sample names, repair lines, Tool_commit and Flags seen. | `c2bcbf2` |
| 3 | Show a repaired call | JSON key `Repair`: the variant the add-one-copy retry used, the others it could have used, how often it was seen. | `b3b2f92` |
| 4 | Flags say what they do | Each of the 17 feature flags' help text starts with its class. `--fuzzy-match` and `--phase-disambiguate` log that they have no effect. README rows corrected. | `a0f70cd` |
| 5 | One test on the whole output | `cyrius-rs/tests/whole_output.rs`: a BAM cut from a 22,961-base GRCh38 slice, run through the whole caller; every key and the TSV pinned. | `fdb3638` |
| 6 | Write out the copy-number evidence | JSON key `CN_evidence` (part 1): the mixture's states, posteriors and the gate that stopped a call. JSON key `Structure_vote` (part 2): per zone the sites with a call, winner, runner-up, minimum and value used; the tag and where it came from. | `a67913a`, `14ea024` |

The four new keys come after `Flags`, in this order: `No_call`, `Repair`, `CN_evidence`, `Structure_vote`. The README describes each.

## 3. Did any existing output change?

The rule of section 6 of the plan: Genotype, Filter, Confidence, the TSV, the stdout, the 33 old keys and the exit status must be identical. B = the 117 benchmark BAMs, S = the 2,050 simulated files made again, T = item 5's BAM.

| Step | Build | Runs | Identical | Differing | Both builds exit non-zero | Report |
|---|---|---|---|---|---|---|
| 4 quick set | `a67913a` | 354 | 354 | 0 | 0 | `results/step4/quickset.txt` |
| 5 quick set | `238ef4a` | 354 | 354 | 0 | 0 | `results/step5/quickset.txt` |
| 6 quick set | `b3b2f92` | 354 | 354 | 0 | 0 | `results/step6/quickset.txt` |
| 6 full | `b3b2f92` | 10,958 | 10,958 | 0 | 0 | `results/step6/full.txt` |
| 7 quick set | `a0f70cd` | 354 | 354 | 0 | 0 | `results/step7/quickset.txt` |
| 9 quick set | `14ea024` | 354 | 354 | 0 | 0 | `results/step9/quickset.txt` |
| 10 full | `14ea024` | 10,958 | 10,958 | 0 | 0 | `results/step10/full.txt` |

Quick set = B and T in settings 1, 2 and 4. Full = B and T in settings 1 to 6, S in settings 1 to 5 (117 × 6 + 2,050 × 5 + 6 = 10,958).

**Exit status for a missing input file** (checked by hand, 2026-12-07): OLD and `14ea024` both exit with 0, both write `{}` and the same header-only TSV. `results/step10/missing_input.txt`.

**Counts that must be 0** (full comparison of step 10).

- records with `No_call` reason `not_recorded`, or `path` `not_recorded`: 0
- records with `mismatch` true in `Structure_vote`: 0
- records whose Genotype is an empty text: 0
- records where `No_call` is null with a null Genotype, or filled with a Genotype: 0
- records with a null Genotype seen by that check (must be above 0, or the check saw nothing): 19

## 4. Does the comparison catch a change?

Step 2 (`c464718`, `results/step2/SUMMARY.txt`), before any item was built.

- Control 1, one binary run twice: 10,952 of 10,952 identical.
- Control 2, a second build of `ecbba88`: 10,952 of 10,952 identical. The two builds are different files (hashes `b62fa9e9…`, `597c9bd5…`), so this control is not the same as control 1.
- Control 3, a build with a changed comment: 10,952 of 10,952 identical.
- Both self-checks (a wrong expected stamp, a wrong list of expected keys) fail with exit status 1, for the right reason.
- Builds broken on purpose. b01 and b02 ran on all of S; b03 to b12 ran on B and a named part of S (205 files, 1,727 runs), as amendment 1 allows.

| Build broken on purpose | Files that caught it |
|---|---|
| b01 key dropped | 2,167 of 2,167 |
| b02 key added at the end | 2,167 of 2,167 |
| b03 key added before Flags | 322 of 322 |
| b04 two keys swapped | 322 of 322 |
| b05 TSV column changed | 322 of 322 |
| b06 Confidence with 3 decimals | 322 of 322 |
| b07 a flag value changed | 322 of 322 |
| b08 posterior cutoff 0.9 | 2 of 322 (B 2, S 0) |
| b09 retry off | **0 of 322: not caught** |
| b10 retry keeps the last call | **0 of 322: not caught** |
| b11 Filter forced to PASS | 24 of 322 (B 9, S 15) |
| b12 haplotypes reversed | 300 of 322 (B 98, S 202) |

**No power for the retry path.** b09 and b10 change only the add-one-copy retry. No file reaches that retry: `Repair` is filled on 0 files of B, S and T (step 6 full and step 10 full). So the comparison cannot see a change on that path. The only proof there is the grid pin test of item 3 in `match_star_allele.rs`: 8 tables × copy numbers 2 to 6 × 365 observed lists, the old body kept as a test-only copy, same call, call_info and candidates at every point. Both broken retries (accept two calls, keep the last) turn that test red.

**b08 is caught on B only.** All files of S have the same region counts, so the cutoff build changes every file of S or none. It changed none.

## 5. Paths: which files took them

From the step 10 full comparison, new build's records (`results/step10/full.txt`). Every path count that step 6 also counted has the same value in step 10; step 10 adds only the `Structure_vote` lines. Counts are distinct files.

**`No_call` reason.**

| Reason | Files |
|---|---|
| `total_cn_not_called` | B 2 |
| `cnv_group_not_reportable` | B 1 |
| `no_star_allele_call` | B 1 (setting 5 only) |
| `alignment_file_unreadable` | 0: needs `--countFilePath` and a file that cannot be opened; every file of S opens. Only the JSON unit test of item 1. |
| `depth_normalization_failed` | 0 in the comparison. Pinned by the empty-BAM test of item 1. |
| `no_normalized_depth` | 0. Only the JSON unit test of item 1. |
| `allele_counts_unreadable` | 0. Only the JSON unit test of item 1. |
| `haplotype_evidence_unreadable` | 0. Only the JSON unit test of item 1. |
| `cyp2d6_contig_not_in_header` | 0 in the comparison. Pinned by the BAM-without-chr22 test of item 1. |

**`Repair`.** Filled on 0 files; so `alternatives` is never filled either. See section 4.

**`CN_evidence`.**

- `cn_source`: `gmm` on B 115, S 2,050, T 1; `no_call` on B 2; `rounded_raw_value` on 0 files (unit test only).
- Total's `gate`: none on B 115, S 2,050, T 1; `posterior_below_cutoff` on B 1; `tail_p_below_cutoff` on B 1; `underflow` on 0 files (unit test only).
- Spacer's `gate`: none on B 116, S 2,050, T 1; `posterior_below_cutoff` on B 1.

**`Structure_vote`**.

- null on B 2 (no vote ran); `tag_source` `vote` on B 114, S 2,050, T 1; `none` on B 1.
- `changepoint_hybrid` and `hmm_cnv`: 0 files. No file gets its CNV group from a fallback. See section 6, item 6.
- `mismatch` true: 0.

**CNV groups.** cn2 (B 68, S 2,050, T 1), cn3 8, exon9hyb 10, exon9hyb_exon9hyb 7, star5 11, star68 4, dup_star13intron1 2, star5_star5 1, star5_star68 1, dup_exon9hyb 1, dup_star68 1, null 3 (all B unless named).

## 6. Each item: tests and what they cannot see

No code commit added a clippy warning (29 before and after; item 2 has no Rust). Each item was checked with builds broken on purpose: the right test had to go red.

- **Item 1, `No_call`.** JSON of all nine reasons, null with a Genotype, the `not_recorded` fallback, the missing contig. Two breakages caught (missing contig never applied; path 3 given path 4's reason).
- **Item 2, the scorer.** 19 tests on hand-written records, including the old report block taken from `ecbba88` and checked against git. 9 broken scorers caught. End to end on item 5's BAM with a two-sample truth file: EXACT 1, NO_BAM 1, wrong PASS 0 of 1.
- **Item 3, `Repair`.** The grid pin test above. `Matching_path` reads `retry_add_one_copy` at every `unique_match` retry point, with one and with two counted variants, as the plan predicted. At the `unique_star` points it also read `retry_add_one_copy` (2 + 2 points); written down, not asserted, as the plan said.
- **Item 4, flags.** A class table read against the command-line definition (17 flags). On item 5's BAM each log-only and JSON-block-only flag leaves the TSV equal and the JSON equal apart from `Flags` and its own block. 5 breakages caught.
- **Item 5, the whole-output test.** `*1/*1` PASS on the unchanged caller; every value from the throwaway try held. 3 breakages caught.
- **Item 6, part 1, `CN_evidence`.** Unit tests per gate and per `cn_source`. The README says the sds and priors are set by hand, so the posteriors rank states under that model and are not calibrated probabilities.
- **Item 6, part 2, `Structure_vote`.**
  - A pin grid of 20,214 site vectors around each zone minimum: every zone value from `vote_evidence` equals the consensus of `get_cnvtag`. 0 mismatches. All 14 coverage classes reached.
  - The same check fails on a copy with zone C at 18 in place of 19.
  - The counts, runner-ups and routes have nothing in the old code to compare with. 12 hand-written cases pin them. All passed on the first run.
  - 11 of 13 breakages caught. **Not caught:** `tag_source` left unset in the changepoint and HMM fallbacks. No test file and no comparison file reaches a fallback tag, as the plan expected.
  - `vote_evidence` repeats the vote logic, so it can drift from `get_cnvtag`. The pin grid and the `mismatch` warning are there to show drift.

## 7. Size

Lines added, measured with `git show --shortstat`.

| Item | Estimate | Added |
|---|---|---|
| 1 | about 220 | 347 |
| 2 | about 215 | 597 (scorer 199, tests 391, bash 7; 66 lines of bash removed) |
| 3 | about 100 | 427 |
| 4 | about 100 | 138 |
| 5 | 250 to 300, plus a 23 kb data file | 585 (the 384-line data file not counted) |
| 6 | about 350 for both parts | 685 + 670 = 1,355 |

The tests take most of the extra lines. The estimates were made by reading and were low every time.

## 8. Section 11 of the plan, now

Points the plan listed as not verified, and what the run showed. Points not named here are still open.

- The BAM built in Rust gives `*1/*1` PASS: **seen** (`fdb3638`).
- The empty BAM's reason: **seen**, `depth_normalization_failed` (item 1 test).
- `path` reads `cnv_group_not_reportable` for a BAM without `chr22`: **seen** (item 1 test).
- Log-only flags change nothing outside the log: **seen** on item 5's BAM (item 4 test).
- Whether a benchmark file takes the retry path: **no file does**, on B, S or T.
- `Matching_path` at repaired calls: **seen** in the grid (item 3).
- Whether a record can carry an empty Genotype: **0 records** in every comparison.
- Whether two builds of one commit give the same binary: **no**, they differ (control 2).
- Whether any file gets its CNV group from a fallback: **no file** of B, S or T.
- The size estimates: **all low** (section 7).
- Exit status for a missing file: **0 on both builds** (section 3).

## 9. Cleanup

After this page is committed: the simulated files of S and the build worktrees are deleted. The binaries in `/home/parlar_ai/cyrius-research/six-trust/bin/` and `results/step2/hashes.txt` stay.
