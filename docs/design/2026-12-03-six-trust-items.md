# Six trust items: write out what the caller already knows

- **Status:** approved by the owner on 2026-12-04, with the four answers of section 8. Locked as the plan by the commit that adds this page. After that commit this page is not edited: a correction goes on the result page, or into an amendment commit of its own before any result. Three things were written after the owner's answer and are not covered by it: the correction about `--countFilePath` and the paragraph on machine time (both in section 6), and the details of how the missing-contig reason is built (item 1). The owner was told about the first two on the lock day.
- **Date:** 2026-12-03. **Base:** local master `ecbba88`. Updated on 2026-12-04 with the result of the throwaway try (item 5), the owner's answers (section 8) and the counts of the lock day (section 6).
- **Scope:** output, log, help text, README, benchmark report and tests.
- **Earlier session name:** "Pile 1".

Code paths on this page are in `cyrius-rs/src/` unless a longer path is given.
Line numbers were checked on commit `ac78e01`. Its source files are the same as in `ecbba88`: the two differ in one result page only.

The page rests on reading the code, and on a few counts over tables and folders that are named where they are used. The caller was run for two things only. One is the throwaway try of item 5's BAM on 2026-12-04 (step 0 of section 7); its result is in item 5. The other is a probe on the lock day, for the command line and the run time: one simulated file made again, and three benchmark files timed (section 6). Section 11 lists what is not verified.

## 1. Summary

cyrius-rs computes more than it writes out. Three things are lost today:

1. **Why there is no call.** Nine different paths end without a Genotype. The output looks the same for most of them.
2. **That a call was repaired.** When no star allele matches, the caller may add one copy of a variant and match again. The result can read `PASS`, like an exact match.
3. **How firm the copy number is.** The Gaussian mixture model computes a posterior for all 11 copy-number states. It keeps one state or nothing.

Three more gaps are on the developer's side. The benchmark never reads the Filter, so it cannot count a PASS call with a wrong diplotype ("wrong PASS"). Some flags do nothing or only write to the log. And no test runs the whole caller to a Genotype and checks the whole output.

The six items close these gaps. By design, none of them changes a call. This is checked on the files of section 6 and by pin tests, and on no other input.

| # | Item | What is new | Size (estimate) |
|---|---|---|---|
| 1 | Say why there is no call | JSON key `No_call`, one log line per no-call | medium |
| 2 | Benchmark counts wrong PASS | `wrong PASS: k of n PASS` in the benchmark report | medium |
| 3 | Show a repaired call | JSON key `Repair` | small |
| 4 | Flags say what they do | help text, README, one log line | small |
| 5 | One test on the whole output | a test on a small BAM of simulated reads | medium |
| 6 | Write out the copy-number evidence | JSON keys `CN_evidence` and `Structure_vote` | medium |

**What this work does not do.** It fixes none of the four benchmark misses. It changes no constant and no cutoff. It does not rebuild the depth model or the structure vote (owner decision, 2026-12-03).

**The owner's answers (2026-12-04, section 8).** The reads of the test BAM come from a stored slice of GRCh38. The exit status for a missing input file stays 0. `No_call` names a CYP2D6 contig that is missing from the BAM header, with a reason of its own. The four JSON keys that the Python original does not have are approved. The try of the test BAM was done before the lock: the unchanged caller gives `*1/*1` PASS on that BAM (item 5).

## 2. The job

- **Who uses it:** a lab that runs 30x whole-genome BAM or CRAM files through the caller and reads the TSV and JSON. And the developer, who reads the benchmark report.
- **For what:** to know when a call can be trusted, and why a sample has no call.
- **Done means:** the six items are merged by the owner. The comparison in section 6 found no changed output on its files. The result page names every path that no file took. The README describes the new keys.

## 3. The contract

This is what the design must keep, for every input file.

1. Genotype, Filter and Confidence are identical.
2. The TSV and the standard output are identical, byte for byte.
3. The 33 existing JSON keys keep their names, their order and their values. So do `Candidate_ranking` and `Evidence`, which are present only with their flags.
4. The exit status is identical. The owner chose no exception (section 8).
5. No constant or cutoff is added or changed. A number in a new key is one of three things: a copy of an existing constant, a value the caller already holds, or a value that a new function works out again from the caller's own inputs by the caller's own rules. Where the old code has that value, a pin test ties the new one to it. The vote counts and routes of item 6 have no old value. They are checked on hand-written cases only.
6. The functions that decide a call keep their bodies: `gmm_call`, `call_post_prob`, `get_gauss_pmf_cdf`, `get_consensus`, `get_cnvtag`. One function is edited, `retry_add_one_copy`: its return type, and one list that records the variants it tried with success. Its loop order, its duplicate rule and its accept rule do not change. A test pins its results against the old body.
7. New text is written only through `log::`, which goes to standard error. No new `println!`.

What is new: JSON keys after the last existing key, log lines, help text, README text, and lines in the benchmark report.

**The contract is a test from the first day.** The comparison script is built first and shown to catch broken builds (section 6). Item 5 is then built on the unchanged caller.

**How far the proof reaches.** The comparison shows the contract on its files and settings. For everything else the proof is the pin tests and the rule that the deciding functions are not edited.

**What the comparison does not check.** It checks that the old output is unchanged, and the place and the names of the new keys. It takes the new keys out before it compares. So it does not check what is inside them. Their content is checked only by the tests of each item, by item 5's BAM and by the empty BAM. No test shows, for each no-call path, that the caller sets the right reason on that path: only the path of the empty BAM and the missing-contig case of item 5 are run to the end. The path counts of section 6 say how many files gave each reason. They do not say that the reason was right.

## 4. One shape for all new keys

The JSON record is built in `main.rs:1467-1504` as one literal with 33 keys, `Coverage_MAD` to `Flags`. After it, `Candidate_ranking` and `Evidence` are inserted, each only with its flag (`main.rs:1505-1522`). `serde_json` keeps insertion order (`cyrius-rs/Cargo.toml:15`, feature `preserve_order`).

Rules for the new keys:

- Nothing is added inside the literal.
- One helper function, outside `main`, inserts four keys in this fixed order: `No_call`, `Repair`, `CN_evidence`, `Structure_vote`. It is called once, after the `Evidence` insert and before `main.rs:1523`.
- All four are always present. A key is `null` when it does not apply.
- While the work is in progress, the helper inserts the keys that are built so far, in this same order (table in section 6).
- So the new keys come after `Flags`, or after `Candidate_ranking` and `Evidence` when those are present.
- Top-level keys are capitalised, like the existing ones. Fields inside a block are lower-case with underscores, like the existing `Kmer_validation` and `Phase_pairs` blocks.
- The TSV gets no new column.

**Which record carries which key** (paths as numbered in item 1):

| Key | Filled | `null` |
|---|---|---|
| `No_call` | exactly when the Genotype is null | when there is a Genotype |
| `Repair` | when the retry gave the call | all other records |
| `CN_evidence` | calls, and no-call paths 5 to 9 | no-call paths 2 to 4 |
| `Structure_vote` | calls, and no-call paths 7 to 9 | no-call paths 2 to 6 |

**Code that must change with the new fields.**

- `D6Call` (`types.rs:144`) gets its new fields item by item, each in the commit of its item (section 7). Its full literals are at `main.rs:578`, `783` and `1204`.
- `D6Call::no_call` (`types.rs:186`) has nine call sites, all in `main.rs`: lines 441, 453, 461, 536 and 925, and the tests at 1750, 1869, 1880 and 1891.
- `StarCall` (`types.rs:106`) has seven literals, all in `caller/match_star_allele.rs`: lines 950, 978, 999, 1012, 1056, 1095 and 1111.
- These edits can only fail to compile. None can change output.

**An existing test limits where code may go.** `main_makes_one_finish_call_and_nothing_else_of_the_kind` in `cyrius-rs/tests/output_provenance.rs` reads the source text of `main`. It must still pass. That is why the four keys are inserted by a helper outside `main`.

A reader that compares whole key sets will see four more keys on every record. The same happened when `Tool_commit` was added.

## 5. The six items

### Item 1: say why there is no call

**Today.** Nine paths end without a Genotype. All nine exit with status 0 when the two output files can be written.

| # | What failed | Where | Logged today |
|---|---|---|---|
| 1 | The input file does not exist | `main.rs:1270-1277` | yes |
| 2 | The alignment file cannot be opened (only with `--countFilePath`) | `main.rs:441` | yes |
| 3 | Depth normalisation failed | `main.rs:453` | yes, as free text |
| 4 | No normalised depth for the CYP2D6 + CYP2D7 region | `main.rs:459` | no |
| 5 | Allele counts cannot be read | `main.rs:534` | yes |
| 6 | Total copy number not called | `main.rs:577-578` | **no** |
| 7 | CNV group not reportable | `main.rs:779-783` | only when a tag exists |
| 8 | Haplotype evidence cannot be read | `main.rs:923` | yes |
| 9 | No star-allele call | `main.rs:984-988`, returned by the shared literal at `main.rs:1204` | no |

Notes on the table:

- Path 1 writes `{}` as JSON and a TSV with only the header line. There is no sample record.
- Path 3 hides several causes behind one error text: the file cannot be opened or fetched, the read length cannot be read, the count file cannot be read, or too few control regions are usable.
- Path 6 is the "in between" case. The mixture gives no call, and the value written as `Total_CN_raw` is at or below 7.5 (`HIGH_CN_DEPTH_THRESHOLD`, `main.rs:47`). Nothing is logged. By the project notes, the benchmark sample NA19007 is a no-call with a raw total copy number of 4.47, which fits this path. That is from earlier benchmark runs. It was not run again for this page, and the path was not traced.
- Path 9 has two forms. Either no star allele matches (`Call_info` is null or `no_match`). Or a match exists but cannot be written as a diplotype: `get_final_call_clean` returns nothing, for example for the CNV group `star13intron1` (`caller/match_star_allele.rs:484`, `503`). The second form was found by the check of this page. In both forms everything else is filled in, and Genotype and Filter are null.

**Change.**

- A typed reason, `NoCallReason`, in `types.rs`, with one variant for each of paths 2 to 9, and one for a missing CYP2D6 contig (below). A hand-written function turns it into JSON. No new crate.
- `D6Call` gets `no_call_reason: Option<NoCallReason>`.
- `D6Call::no_call` takes the reason as a required argument. The five paths that use it (2, 3, 4, 5, 8) then cannot forget it: the code does not compile without one.
- Paths 6 and 7 build the call by hand and set the field in their literals. Path 9 sets it where the Genotype is left empty.
- Test helpers that build a call with a Genotype set `no_call_reason: None`.
- The JSON is written from the Genotype. `No_call` is an object exactly when the Genotype is null. Otherwise it is `null`, whatever the stored reason.
- An empty text counts as a Genotype here, so such a record gets `"No_call": null`. Whether a record can carry an empty text is not verified (section 10). The comparison counts these records. The expected count is 0.
- If the Genotype is null and no reason was set, the record gets `{"reason": "not_recorded"}` and a warning is logged. This must never happen. The comparison counts it, and the count must be 0.

| `reason` | Other fields |
|---|---|
| `alignment_file_unreadable` | `message` |
| `depth_normalization_failed` | `message` |
| `no_normalized_depth` | none |
| `allele_counts_unreadable` | `message` |
| `total_cn_not_called` | `total_cn_raw`, `spacer_cn_raw`, `gate` |
| `cnv_group_not_reportable` | `tag` (null or the tag) |
| `haplotype_evidence_unreadable` | `message` |
| `no_star_allele_call` | `call_info` (as the match gave it), `matched` (true or false) |
| `cyp2d6_contig_not_in_header` | `contig`, `path`. Not a path of its own: it replaces the reason of the path the run ended in (below) |
| `not_recorded` | none. The fallback named above, expected on 0 records. Not a variant of `NoCallReason`: it is what is written when no reason is stored |

- `gate` says which test of the mixture failed. It is one of `posterior_below_cutoff`, `tail_p_below_cutoff`, `underflow`. It is read from item 6's new function, so `gmm_call` and `CnCall` are not touched.
- Log: one line for each no-call, with the reason and the numbers. This closes the paths that log nothing today: 4, 6, 9, and 7 without a tag.
- Path 1 has no record, so it gets no `No_call`. It is covered by the exit-status decision in section 8.
- **A CYP2D6 contig that is missing from the alignment header** (the owner's answer to Decision 4 in section 8). In the try of item 5 such a run ended in path 7, and only the log named the cause. By reading, it can also end in an earlier path, depending on what the header holds.
  - `main` already checks the header for the CYP2D6 contig and logs an error when it is missing (`main.rs:1315-1329`, `missing_contig_error`). That check now also keeps the name of the first contig it did not find.
  - When `d6_star_caller` has returned the sample's call and its Genotype is null, the reason is replaced by `cyp2d6_contig_not_in_header`. `contig` is the name that was looked for and not found. `path` is the `reason` text the run ended with, for example `cnv_group_not_reportable`. The other fields of that first reason are not kept in the JSON.
  - The fallback comes first. A null Genotype with no reason set counts as `not_recorded` and gets its warning, with or without a missing contig. `path` then reads `not_recorded`. The count that must be 0 (section 6) counts both forms: `reason` `not_recorded` and `path` `not_recorded`.
  - The log line of a no-call is written after this step, in one place. When the reason was replaced, the line holds both: the missing contig, and the first reason with its numbers.
  - A record with a Genotype is not touched. No call, no Filter and no existing key changes.
  - The check runs only when the caller has read the contig list of the header. When it has not, nothing changes.
  - The replacing is done by a small function outside `main`, which `main` calls once. The source-text test of section 4 must still pass.
- README: the line that explains a null Genotype names `No_call`.

Example for path 6 (numbers are illustrative, not measured):

```json
"No_call": {"reason": "total_cn_not_called", "total_cn_raw": 4.47, "spacer_cn_raw": 2.01, "gate": "posterior_below_cutoff"}
```

**Not done here.**

- `Coverage_MAD` and `Median_depth` stay `0.0` on paths 2 and 3, where depth never ran. Changing them to null would change two existing keys. The `reason` says what happened.
- The error text of path 3 is not split into its causes. That changes return types in `depth_calling/bin_count.rs` and is a larger change.

**Test.**

- A run on an empty BAM, as `cyrius-rs/tests/output_provenance.rs` does. Whether an empty BAM takes path 3 or path 4 is read from a run on the base commit first. The test then pins that reason, exit status 0, Genotype and Filter null, the 33 old keys first and in order, and today's TSV text.
- A run on item 5's BAM, which gets a Genotype. `No_call` must be null.
- A unit test with a reason set and a Genotype set. `No_call` must be null.
- A unit test for the JSON of each of the nine reasons. These test the JSON function only. They do not show that a path sets the right reason.
- A unit test for the missing-contig function, with four cases: a missing contig and a null Genotype (the reason is replaced, and `path` holds the first reason); a missing contig and a Genotype (nothing changes); no missing contig and a null Genotype (nothing changes); no contig list read (nothing changes).
- A run on the second broken input of item 5, the BAM without `chr22`. `No_call.reason` must read `cyp2d6_contig_not_in_header`, and `contig` must read `chr22`.
- A unit test for the fallback: a call with a null Genotype and no reason must give `not_recorded`.
- Over all records of the comparison: `No_call` is null if and only if the Genotype is not null. The check fails if no record with a null Genotype was seen at all.
- The result page lists, for each reason, how many files reached it. `alignment_file_unreadable` needs `--countFilePath` and an alignment file that cannot be opened. S is run with `--countFilePath` (section 6), but every file of S can be opened. So this reason is covered by its unit test only, and the result page says so.

**Size (estimate).** About 220 lines in `types.rs`, `main.rs` and one test file.

### Item 2: the benchmark counts wrong PASS

**Today.** `bench/run_benchmark.sh` runs the caller on each truth sample and scores it with a Python block (lines 66-130).

- It reads only `Genotype` (line 93). It never reads `Filter`.
- The outcomes are EXACT, AMBIGUOUS, WRONG, NO_CALL, ERROR and NO_BAM (lines 12-18).
- The scorer returns exit status 1 when at least one sample is ERROR (line 129). The script passes that on.
- The truth file is `bench/getrm_cyp2d6_truth.tsv`, with 53 samples.

**Change.**

- The scoring moves into its own file, `bench/score_benchmark.py`, so that it can be tested. The bash script still builds and runs the caller. It passes the result folder and the truth file to the scorer.
- The scorer also reads `Filter`.
- The old report lines stay exactly as they are. After them come:
  - a table with one row for each Filter value seen: `PASS` first, then `null`, then the rest in sorted order, then a total. The columns are the outcomes EXACT, AMBIGUOUS, WRONG, NO_CALL and ERROR. The list of Filter values is not fixed in the code.
  - the line `wrong PASS: k of n PASS`, and the names of those samples;
  - the repair count. Three groups are kept apart: records where `Repair` is filled, records where it is `null`, and records with no `Repair` key at all. The line reads `repaired: k of m records with the Repair key`, then how many of the k are EXACT, AMBIGUOUS or WRONG. Records without the key are counted on a line of their own. They are never counted as "not repaired". When no record has the key, the line reads `repaired: not available (no record has the Repair key)`.
  - Why: the script only builds the caller when no binary exists (`bench/run_benchmark.sh:39-42`). An older binary writes no `Repair` key, and a plain 0 would then look like a result.
  - the distinct `Flags` values and `Tool_commit` values seen in the JSON files.
- `k` counts samples with Filter `PASS` and outcome WRONG. `n` counts samples with Filter `PASS` and outcome EXACT or WRONG.
- A call with several `;` genotypes cannot be `PASS`. `caller/genotype_filter.rs:11-12` gives it another Filter, and no later step sets a Filter back to `PASS`. If it ever happens, the table shows it.
- A new variable, `BENCH_TRUTH`, picks another truth file. The default stays the 53-sample file.
- No limit and no warning level is added. The exit rule stays as it is.

**Test.** `bench/test_score_benchmark.py` scores hand-written records in a temporary folder. No benchmark result is used.

- A set of 3 right calls with `PASS`, 1 wrong call with `PASS`, 1 wrong call with `Fuzzy_match` and 1 no-call must print exactly `wrong PASS: 1 of 4 PASS`. A scorer that always prints 0, one that counts every WRONG, and one that counts every sample all fail here.
- A set where every call is right must give `wrong PASS: 0 of n PASS`.
- The order of the two haplotypes does not matter: `*2/*1` equals `*1/*2`. `*10x2` equals `*10+*10`, in both directions.
- A record without a `Genotype` key is NO_CALL, as today (line 99).
- One record has no `Filter` key and one has `"Filter": null`. Both land in the row `null`, and neither raises an error.
- A record with status 1 is ERROR and the scorer exits with 1. Without an ERROR it exits with 0. A missing BAM is NO_BAM and is not in the scored total.
- Four records for the repair line: repaired and right, repaired and wrong, `Repair` null, and no `Repair` key. The line must read `repaired: 2 of 3 records with the Repair key`, with 1 right and 1 wrong. A second line must count 1 record without the key.
- A set where no record has the `Repair` key must print `not available`. It must not print a 0.
- The old scoring block, taken from the base commit, and the new scorer run on the same hand-made folder. The folder holds one record for each outcome. The old report lines and the exit status must be equal.

**Size (estimate).** About 15 changed lines of bash, 100 lines of scorer, 100 lines of test. No Rust.

### Item 3: show a repaired call

**Today.** `retry_add_one_copy` (`caller/match_star_allele.rs:901-934`) is called at line 1053.

- It runs when the CNV group is `cn2` to `cn6` and the first match is `no_match`. For `cn2` it tries nothing.
- For each variant seen exactly N minus 2 times, it adds one copy and matches again.
- A try counts when its match is `unique_match` or `unique_star`. A try whose star-allele call was already found is skipped.
- It accepts when exactly one distinct star-allele call was found. It returns the result of the first try that gave that call.
- The output then carries the `Call_info` of that try. `Variants_called` is the observed list, without the added copy.
- So the added copy is not visible, and the Filter can be `PASS`. When a target site is unknown, the Filter is `Unknown_sites_unmatched`.
- One hint exists, for the CNV group `cn3` only. With `--candidate-ranking`, `Matching_path` can read `retry_add_one_copy` (`caller/candidate_ranking.rs:515`). The groups `cn4` to `cn6` are not ranked (`ranking_scope`, `caller/candidate_ranking.rs:721-723`), so their records have no `Matching_path`. The hint is worked out afterwards from the counts. It does not record that the retry ran.

The Python original has a similar retry (`bcyrius/caller/match_star_allele.py:519-541`), with no marker. It differs in two ways. It accepts only `unique_match` (line 531). And it needs exactly one try that matches, so two variants that give the same call are refused there and accepted in Rust. Neither difference is changed here.

**Change.**

- `StarCall` gets `repair: Option<RepairNote>`. Only the literal at line 1056 sets a note.
- The edit to `retry_add_one_copy`, in full:
  - one new list is created before the loop;
  - inside the branch for a try that counts, before the existing duplicate test, the variant is added to the list;
  - the last lines return the call together with the list.
- Nothing else in the function changes.
- The function returns the result of the first try that counted. So the first variant in the list is the one whose added copy gave the returned result. It is written as `variant`.
- When exactly one distinct call is accepted, every later try that counted gave that same call and was dropped. Those variants are written as `alternatives`. They were not applied. In the usual case the list is empty.
- `count_from` is N minus 2. `count_to` is one more. Both describe `variant`. Every entry of `alternatives` was also seen N minus 2 times.
- Whether the real star-allele tables hold two variants that give the same call was not searched.
- JSON: `"Repair": null`, or for example:

```json
"Repair": {"kind": "add_one_copy", "variant": "g.42126611C>G", "count_from": 1, "count_to": 2, "alternatives": []}
```

- Filter and Confidence do not change.
- README: `Repair` covers only this retry. `null` does not mean that nothing else was adjusted (see section 10).

**Test.**

- The old function body is kept as a test-only copy, pasted before the edit. A grid of inputs runs through both: observed lists, `cn2` to `cn6`, and small star-allele tables.
- The whole old result must equal the new one at every point: `call_info`, the candidate list and the star-allele call.
- The grid has at least one point of each class, and the test fails if a class is empty:
  - no try counts;
  - one try counts;
  - two tries give the same call (accepted; the first is `variant`, the second is in `alternatives`);
  - two tries give the same call but differ in `call_info` or candidates (the first must win);
  - two tries give different calls (no result);
  - a `unique_star` result;
  - `cn2`;
  - a variant seen N minus 1 or N minus 3 times (must not be tried).
- Two broken versions are kept as test-only functions: one accepts when two different calls are found, one keeps the last try and not the first. The test asserts that the pin check fails on each.
- `Repair` must be null for an exact match and for a fuzzy match.
- `Matching_path`. The test calls `matching_path` (`caller/candidate_ranking.rs:478`), the function behind `--candidate-ranking`, on the grid points where the retry gave a `unique_match` call and no site is unknown.
  - PREDICTED by reading, not run: it reads `retry_add_one_copy` there, with one variant and also when a second variant gives the same call. The path is worked out from the first candidate of the returned try only (`caller/candidate_ranking.rs:986-990`).
  - No value is asserted for the `unique_star` point. There the first candidate may differ from the observed list in more than one variant, and the path may then read `unexplained`. The test writes down what it reads, and the result page reports it.
  - An earlier draft of this page said the path would differ with two variants. The code does not support that.
  - If the first run disagrees with the prediction, the expected value is not edited to fit. The difference is reported.
- The existing test at `match_star_allele.rs:1335` reads the call from the new return type. It keeps its asserted values.

**Size (estimate).** About 100 lines in `types.rs`, `match_star_allele.rs` and `main.rs`.

### Item 4: flags say what they do

**Today.** 17 feature flags on the command line map to 15 values in the JSON key `Flags` (`feature_flags`, `main.rs:164-183`).

| Class | Flags |
|---|---|
| No effect; kept so old command lines work | `--fuzzy-match`, `--phase-disambiguate` |
| Log only | `--het-check`, `--clip-evidence`, `--d7-depth` |
| Adds a JSON block; changes no call | `--kmer-validation`, `--candidate-ranking`, `--evidence-table` |
| Can change Genotype or Filter | `--strand-bias-all`, `--no-fuzzy-match`, `--no-phase-disambiguate`, `--phase-readpair`, `--changepoint-hybrid`, `--hmm-cnv`, `--spacer-cn-check`, `--consistency-check`, `--zone-filter` |

- Fuzzy matching and phasing are on by default. Only `--no-fuzzy-match` and `--no-phase-disambiguate` switch them (`main.rs:168`, `170`).
- The benchmark command in `README.md:95` is `--strand-bias-all --fuzzy-match --changepoint-hybrid --het-check`. Two of the four, `--fuzzy-match` and `--het-check`, can never change the output. The other two can change a call.
- The README table "QC and validation" says `--clip-evidence` "flags candidate structural breakpoints" (`README.md:278`). It only writes to the log.
- The help texts of `--clip-evidence` and `--d7-depth` read as if they gave evidence for the call (`main.rs:144`, `147`). They only write to the log.

**Change.**

- No flag is removed. No default changes.
- Each feature flag's help text starts with its class, in the style `--het-check` already has (`main.rs:132`).
- When a flag of the first class is given, one line is logged at info level. It says that the flag has no effect and names the flag that does. A small function returns these lines for a parsed command line, so that it can be tested.
- The README rows for `--clip-evidence` and `--d7-depth` say "log only".

**Test.**

- Already tested today, and not part of this item: that `--fuzzy-match` and `--phase-disambiguate` are accepted and change nothing, and that each is rejected together with its `--no-` flag (`main.rs:1912-1942`).
- New: a class table in the test. The flag names are read from the command-line definition itself, not from the table. A flag without a class fails the test. The help text of each flag must start with its class.
- New: the function for the info line gives one line for `--fuzzy-match`, one for `--phase-disambiguate`, none without flags and none for `--no-fuzzy-match`.
- New: for each flag of the classes "log only" and "adds a JSON block", the caller runs on item 5's BAM with and without the flag. The TSV must be equal. The JSON must be equal apart from `Flags` and the added block.

**Size (estimate).** About 100 lines in `main.rs`, the README and tests.

### Item 5: one test on the whole output

**Today.** `cyrius-rs/tests/output_provenance.rs` has 13 tests. Five of them run the caller on an empty BAM, which ends in a depth no-call. The others check the version text and the source text of `main.rs`. Two more test files check threads. `src/` has 311 unit tests. No test runs the whole caller to a Genotype and checks the whole JSON and TSV.

**Change.** One new test file, `cyrius-rs/tests/whole_output.rs`, and one small data file. The test builds a small BAM and its index when it runs. It needs no new crate and no real reads. When the environment variable `WHOLE_OUTPUT_KEEP_DIR` names a folder, the test also leaves a copy of the good BAM and its index there. That copy is the file T of section 6. It is written once, in step 3, and the same file is given to every build. Its SHA-256 is written on the result page.

**Where the reads come from: a slice of the reference genome.** This choice was reopened, and the owner chose the slice (Decision 1 in section 8).

- An earlier draft built every read from the caller's tables. That is not well defined. The tables list more than one allowed string at many sites: 21 of the 140 target-variant rows have a list in the ref column, and 8 positions are used by more than one row. At chr22:42126611 the target-variant table and the haplotype table hold the same two strings in the same columns, under headings that give them different roles. The PSV table lists both, each four bases longer, as CYP2D6 strings. The outside review found that conflict. A count over the tables then found the rest.
- New: the reads over CYP2D6 and CYP2D7 are cut from the public GRCh38 sequence, chr22:42,123,040 to 42,146,000 (22,961 bases). The slice is stored as `cyrius-rs/tests/data/GRCh38_chr22_42123040_42146000.fa`. The test names the command that made it, and pins its length and its checksum.
- Measured on 2026-12-03 on GRCh38 (`GRCh38_full_analysis_set_plus_decoy_hla.fa`), by comparing strings at each row's positions:
  - PSV table: all 117 rows have a listed CYP2D6 string at the CYP2D6 position and a listed CYP2D7 string at the CYP2D7 position.
  - Target-variant table: all 140 rows have a listed ref string at the CYP2D6 position. None has the alt string there.
  - Homology table: all 19 rows have the ref string at both positions.
  - Haplotype table: 8 of the 9 rows have the first listed string at the CYP2D6 position. The row at 42126611 has the second listed string. This is the row the review named.
  - The 19 bases `TTGGGGCGAAAGGGGCGTC`, which the caller searches for at the insertion site g.42128936 (`caller/call_variants.rs:307`), are in the reference at 42128926, and again in CYP2D7 at 42142621.
- This check compared strings. It did not run the caller.

The BAM:

- Header: 22 contigs, `chr1` to `chr22`, each long enough for its regions. No `@PG` line. The try used the GRCh38 lengths of the 22 contigs and an `@HD` line with `SO:coordinate`. The test writes the same.
- Reads: single-end, 150 bases, CIGAR `150M`, MAPQ 60, base quality 30, unique names, forward and reverse strand in turn.
- One read starts every 3 bp: on every 0-based position that is a multiple of 3. The window's first base, 42,123,040, is such a position. The caller counts depth by read start, so each 2,000 bp control region holds 666 or 667 reads. That is about 50x.
- Over the window chr22:42,123,040 to 42,146,000 the reads carry the bases of the slice.
- Over the 50 control regions of `cyrius-rs/data/CYP2D6_region_38.bed` the reads carry `N`. By reading, the caller only counts read starts there.

The generator stops with an error if:

- the slice does not have the pinned length and checksum;
- a control region does not hold the read count it intended;
- one of the four regions over CYP2D6 and CYP2D7 in the region table (`CYP2D6plusREP6`, `REP7`, `D7spacer`, `CYP2D7`) does not hold the number of read starts it intended;
- the intended numbers are written in the test as plain numbers. They are not worked out by the code that places the reads, because a check that shares the placing rule cannot catch a wrong rule. The numbers, counted in the try by the generator and again by a helper from the finished BAM: 667 read starts in 38 control regions and 666 in 12; 2,947, 927, 517 and 2,023 in the four regions; 40,942 reads in all;
- a table row does not find in the slice the string that the list above says it has. The test holds that list by hand: for each table, which column the reference carries, and the one haplotype row that differs.

**What the caller does with these reads. By reading, not run.**

- PSV, target-variant and homology rows: an exact string compare at the row's position. A read with `N` there counts for nothing.
- A target site needs at least 4 reads with a listed string to be called absent. A homology site needs at least 8, counted over both positions. A helper worked these two numbers out by hand from `depth_calling/copy_number_call.rs`.
- A read is counted at a row only if it has room for the longest string of that row (`depth_calling/snp_count.rs:142`). The longest string is 35 bases in the target-variant table, 16 in the PSV table and 5 in the homology table. Worked out on 2026-12-03 from the tables and the read layout, not counted by the caller: 39 to 50 reads have room at each target-variant row, 45 to 50 at each position of each PSV row, and 49 or 50 at each position of each homology row. (The try saw 41 to 50 at the target-variant rows; see the result below.)
- The haplotype table cannot add a variant in this BAM. Each of its steps needs one of these: two sites on one read that lie 280 or 285 bp apart, a CYP2D7 base at a CYP2D6 position, or read pairs with an insert size of 13,000 or more. Single-end reads of 150 bases from the reference give none of them. So the row at 42126611 is read, lands in the second column, and changes nothing. The try confirmed that no variant is added. It also showed one thing this paragraph missed: the haplotype step for `g.42126938C>T` writes its own entry into `Variant_raw_count` (see the result of the try below).

**Expected, written by hand before the first run.**

- Genotype `*1/*1`, Filter `PASS`, `Total_CN` 4, `Spacer_CN` 2, `CNV_group` `cn2`, `Call_info` `unique_match`.
- `Median_depth` about 50, `REP7_MAPQ0_fraction` 0.0, `Header_drops_multimappers` false.
- An alt count of 0 at every target variant. **The try showed that this line is wrong at one entry.** It stays here as it was written. The corrected line is in the result of the try below. The owner approved the corrected line with this page, and the test is written from it.
- The key list, and the TSV header and row.
- Later also: `No_call` null, `Repair` null, and in `CN_evidence` best state 4 for the total and 2 for the spacer.

**Pinned from a run.** `Coverage_MAD`, `Total_CN_raw`, `Spacer_CN_raw`, `d67_snp_raw`, `Confidence` and the other computed numbers. They are taken on the unchanged base commit, and the test file names that commit. They are a record of what the caller gives, not truth. Two hand-written ranges guard them: `Total_CN_raw` between 3.5 and 4.5, `Spacer_CN_raw` between 1.5 and 2.5.

`Tool_version` and `Tool_commit` are replaced by a placeholder before the comparison. The sample name is fixed with `--id s1`.

**The test must be able to fail.** The expected result of each broken input is written by hand before the run.

- In the slice, each PSV row with two single bases gets the CYP2D7 base at its CYP2D6 position. That is 115 of the 117 rows. The two rows with longer strings are left alone. Expected: exit status 0, all keys present, and the Genotype is not `*1/*1`. PREDICTED by reading, not run: the changed rows count 0 copies of CYP2D6, the structure vote then gives no CNV group, and the record is the no-call of path 7, with Genotype, Filter and `CNV_group` null and `Total_CN` 4. The check asks only that the Genotype is not `*1/*1`. If the run takes another path, that is reported. The check is not edited. Seen in the try: the change is cruder than this text says. Ten target-variant entries are touched as well, because a changed PSV position lies at or inside their strings: 8 then show alt reads and 2 show no read at all.
- A BAM whose header has no `chr22`. It holds only the control-region reads of the other 21 contigs. The reads on chr22 are left out, and the generator's stops for chr22 are skipped for this input. Expected: exit status 0 and Genotype null. Which no-call path it takes is not predicted. It is read from the first run on the base commit and pinned then. Seen in the try: the record has the shape of path 7, with `Total_CN` 0 (see below). After item 1 also: `No_call.reason` reads `cyp2d6_contig_not_in_header` and `contig` reads `chr22` (Decision 4 in section 8). PREDICTED from the record of the try, not run: `path` reads `cnv_group_not_reportable`. The test asserts `reason` and `contig`. `path` is read from the first run on the work branch, compared with this prediction, reported, and pinned then, like the other values pinned from a run. The check on `reason` and `contig` is not edited.

Swapping the CYP2D6 and CYP2D7 bases is not used as a check. The caller counts each PSV over both positions together, so a swap gives the same counts.

**This is the first item to be built, on the unchanged caller** (step 3 of section 7, after the plan and the comparison script). With the owner's go it was tried even earlier, as a throwaway before the plan is locked (step 0). Before the try these points were open: whether the GC correction (LOWESS) copes when most control regions have exactly the same depth; whether the caller counts the reads that the layout gives at each row; whether every site is callable; whether the caller gives `*1/*1` PASS at all. The try answered all four (below).

**Stop rule.** If the caller does not give `*1/*1` PASS, nothing is changed in the caller. No hand-written value is replaced by the run's value. The finding goes to the owner.

**Result of the throwaway try (2026-12-04, owner's go the same day).**

How it was done:

- Everything was made in the scratch folder. Nothing in the repository changed, and nothing was committed. The scratch folder can be wiped; this block is the record.
- The expected values above were frozen first: a copy of this page with its checksum, before the first run.
- A Python script built the three BAMs (the good one and the two broken ones) with `samtools`. This is not the test's own code: the test will build the BAM in Rust.
- The caller was built from this worktree into the scratch folder. Its stamp reads `ac78e01`. Its source files are those of `ecbba88`.
- Three helpers then checked the try. One read the BAMs back and compared them with this page. One ran the caller again on all three BAMs: exit status 0 each time, and the same bytes in JSON and TSV. One tried to refute the conclusions.

What held on the good BAM:

- Genotype `*1/*1`, Filter `PASS`, `Total_CN` 4, `Spacer_CN` 2, `CNV_group` `cn2`, `Call_info` `unique_match`.
- `Median_depth` 50.025, `REP7_MAPQ0_fraction` 0.0, `Header_drops_multimappers` false.
- `Coverage_MAD` 0.0, and the Filter is still `PASS`.
- `Uncallable_target_sites` is empty, and `Variants_called` is empty.
- 33 keys. All 117 PSV rows are called 2.
- `Total_CN_raw` 4.062 and `Spacer_CN_raw` 2.028. Both are inside the hand-written ranges.
- No read pairs and no reference file were needed. The run takes about 0.4 seconds. The BAM is about 0.3 MB and its index about 1 MB.

What did not hold: one expected line.

- "An alt count of 0 at every target variant" is wrong at one entry. `Variant_raw_count` has 162 entries, and 161 of them start with 0. The entry `g.42126938C>T` reads `50,50`.
- The cause is in the code, not in the BAM. For this one site the haplotype step writes the entry, and its first number is the count of reads with the CYP2D7 base, taken over the CYP2D6 position and the CYP2D7 position together (`main.rs:930-932`, `caller/call_variants.rs:444-456`, `depth_calling/snp_count.rs:292-316`). GRCh38 has C at 42126938 and T at the CYP2D7 position 42140642. So a sample with the reference sequence on both genes must show the reads of CYP2D7 here.
- The corrected line, worked out by hand from the code and the slice, and approved by the owner with this page on 2026-12-04: `Variant_raw_count` has 162 entries. They are the 140 target-variant rows, the 19 homology rows, and three entries that the haplotype steps add: `g.42126938C>T`, `g.42127526C>T` and `g.42127556T>C`. The first number is 0 at every entry but one. `g.42126938C>T` reads `50,50`: 50 reads have room at each of its two positions.
- The stop rule was not triggered, because the call is `*1/*1` PASS. But a test written from the old line would have failed on its first run.

Numbers that are now explained:

- `Total_CN_raw` 4.062 where plain counting gives 4.000. The read starts give 4.0005 and 1.9977. The GC correction moves them to 4.0012 and 1.9980. The mixture step then divides by the `shift` 0.985 of the caller's own table (`data/CYP2D6_gmm.txt`, `depth_calling/gmm.rs:103`) and rounds to three decimals. That gives 4.062 and 2.028.
- LOWESS: in this one case, with control depths of 666 or 667 read starts, it stays within 0.0003 of 1. On these 52 points the caller's GC correction and the Python LOWESS of `statsmodels` agree to within 0.001 in the copy number. This says nothing about uneven depth.
- Read counts at the rows. The second number of each entry was compared with a count worked out from the read layout, row by row. It is the same at 138 of the 140 target-variant rows and at all 19 homology rows. The range is 41 to 50 for one position. The homology rows show 98 or 100, the sum of two positions. The two rows of the insertion at 42128936 show 44, where the general rule gives 39: this site is counted by its own code, which looks for the 19 bases anywhere in the read (`caller/call_variants.rs:275-312`). So "39 to 50" above should read "41 to 50, and 44 at the two insertion rows". The counts at the PSV rows are not in the output and were not checked.

The two broken inputs:

- CYP2D7 bases at 115 PSV rows: exit status 0, 33 keys, Genotype null. The labelled prediction held: Filter and `CNV_group` null, `Total_CN` 4, the 115 changed rows called 0 and the two rows left alone called 2. The record has the shape of path 7, and no tag was logged.
- No `chr22` in the header: exit status 0, 33 keys, Genotype null. The record also has the shape of path 7 (`main.rs:779-799`): `Total_CN` 0, `Spacer_CN` 0, both raw values 0.0, `REP7_MAPQ0_fraction` null, `CNV_consensus` `2,0,0,0,0`, and every count in the 159 entries of `Variant_raw_count` is 0. The caller counts 0 reads on the missing contig, takes that as 0 copies, and goes on until the CNV group cannot be reported. The log has an error line that names the missing contig (`depth_calling/utilities.rs:223`). The JSON does not. See Decision 4 in section 8.

What the try does not show:

- That the BAM the test builds in Rust gives the same result. The try used Python and `samtools`. Step 3 keeps its stop rule for that reason.
- Anything about calling accuracy. Every site carries the reference. The first broken input shows that the sites are read at all.
- Other no-call paths than path 7, uneven depth, 4 threads, read pairs.

**What this test cannot show.** It checks the plumbing and the shape of the output. It does not check calling accuracy. The reads have no base errors, even depth, MAPQ 60, and no mismapped reads between CYP2D6 and CYP2D7. One thing is new with the reference slice: a table row whose position or string does not fit GRCh38, at a position the generator checks, stops the generator. With reads built from the tables, such a row was invisible.

**Left out for now.** A second BAM that must give no call, a third with one `*7` copy, a run with 4 threads, and uneven depth.

**Size (estimate).** About 250 to 300 lines, and one data file of about 23 kb. This is the largest test item.

### Item 6: write out the copy-number evidence

**Today, depth.** `gmm_call` (`depth_calling/gmm.rs:85-105`) gives the mixture the value `(depth / 2) / shift`. `call_post_prob` (lines 118-148) computes a posterior for each of the 11 states.

- It returns the best state only if its posterior is at least 0.95 (`POSTERIOR_CUTOFF`, line 7). Otherwise nothing.
- `gmm_call` then drops the call if the tail p-value of that state is below 0.001 (`PV_CUTOFF`, line 6). The p-value is the smaller of the two tails, `min(cdf, 1 - cdf)`, not doubled (line 113).
- If every weighted density underflows to 0, there is no call (lines 129-131).
- So three different reasons end in the same "no call". The posteriors are thrown away.
- When the mixture gives no call and the value written as `Total_CN_raw` is above 7.5, `Total_CN` is that value rounded (`main.rs:478-481`). The caller sets a flag for this, `high_cn_low_confidence`. It reaches the output only as Filter `LowQ_high_CN`, and only when no earlier Filter reason applies.

**Today, structure vote.** `get_cnvtag` (`caller/cnv_hybrid.rs:42`) takes the per-site CYP2D6 copy number at the PSV sites. For each zone, `get_consensus` (line 21) returns the most common value if enough sites agree. The zone values pick the CNV group. The counts are thrown away.

| Zone | Field in `CnConsensus` | PSV sites | Rule |
|---|---|---|---|
| A | `exon9_and_downstream` | 3 to 8 | see below |
| B | `exon9_to_intron4` | 9 to 39 | 18 sites agree |
| C | `intron4_to_intron1` | 40 to 73 | 19 sites agree |
| D | `intron1_upstream` | 74 and up | 25 sites agree, or the loose rule |

- **Zone A.** With a known spacer copy number: total minus spacer, or no value when the spacer is above the total. The exon 9 gene-conversion value replaces that number when all three values exist and it lies between that number and the zone B value: above that number and at most B, or below that number and at least B (`caller/cnv_hybrid.rs:102-112`). Zone B is read here after the fill from zone C that the next line describes. With no spacer copy number: the vote over sites 3 to 8, with 4 sites agreeing. Last, if there is still no value: the exon 9 gene-conversion value.
- **Zones B and C.** If B has no value and C has one, B takes C's value. Otherwise, if C has none and B has one, C takes B's. Nothing else is filled.
- **Zone D, loose rule.** If the vote gave nothing and the total copy number is at least 2: when 15 or more sites show total minus 2, the zone gets that value.
- **A tie cannot decide a zone.** Each zone has fewer sites than twice its minimum, so two values cannot both reach it. A tie is only possible below the minimum, where the zone has no value.

**Change, part 1: `CN_evidence`.**

- A new function `Gmm::posteriors` repeats the arithmetic of `call_post_prob` separately. It starts from the same depth that `gmm_call` gets. It calls the existing `get_gauss_pmf_cdf` for each density and tail value. The three existing functions are not edited.
- It copies the guards of `call_post_prob`. It loops over the states that exist. It returns `underflow` before any division when the sum is not finite or not above 0. It finds the best state by index with `>`.
- It is called for both mixtures right after the two `gmm_call`s (`main.rs:471`, `475`). The result is stored on every call record made after that point.
- One new field on `D6Call` carries the flag `high_cn_low_confidence`. Nothing is worked out a second time.
- JSON, with one block for the total and one for the spacer:

```json
"CN_evidence": {
  "total": {
    "raw_value": 3.94, "scaled_value": 1.97, "value_shift": 0.985,
    "posterior_cutoff": 0.95, "p_value_cutoff": 0.001,
    "best_state": 4, "best_posterior": 0.998, "best_tail_p": 0.31,
    "gate": null, "cn_source": "gmm",
    "states": [{"cn": 0, "mu": 0.0, "sd": 0.032, "prior": 0.001, "posterior": 0.0}, "... 10 more ..."]
  },
  "spacer": {"...": "the same fields, without cn_source"}
}
```

  The numbers in this example are illustrative, not measured.

- All 11 states are written, always, in order. No "top three", so no new cutoff and no tie rule.
- `raw_value` is the number written as `Total_CN_raw` or `Spacer_CN_raw`: depth divided by the shift, rounded to 3 decimals. `scaled_value` is what the mixture sees: `(depth / 2) / shift`, not rounded.
- `gate` is null for a call, else `posterior_below_cutoff`, `tail_p_below_cutoff` or `underflow`.
- On underflow, `best_state`, `best_posterior`, `best_tail_p` and every `posterior` are null.
- `cn_source` is `gmm`, `rounded_raw_value` or `no_call`. It is in the total block only.
- The two cutoffs in the block are copies of the constants.
- The `prior` of states 7 to 10 is the equal share that the caller derives (`gmm.rs:58-73`). It is not in the data file.
- README, one sentence: the standard deviations and the priors of the mixture are set by hand, so these posteriors rank the states under that model. They are not calibrated probabilities.

**Test, part 1.** A pin test in `gmm.rs`, for both parameter sets (total and spacer).

- Grid: 12,501 depth values from -0.5 to 12.0 in steps of 0.001.
- At each point the old `gmm_call` must equal the call worked out from the new function's output. The test writes the two gate rules itself and shares no helper with the new function.
- At each point the best state must equal the answer of `call_post_prob` with a cutoff of 0.
- Edge points: for each state, a bisection on the old `gmm_call` finds where the call flips. The test then checks the nearest representable numbers on both sides.
- One far-out value, 1000, is given by hand to reach the underflow case. The grid does not reach it.
- Not-a-number, plus and minus infinity and 1e9 must return without a crash.
- The posteriors must sum to 1 when there is no underflow.
- The test counts the grid points of each class: called, dropped by the posterior, dropped by the tail p-value. It fails if a class is empty.
- Three broken versions are kept as test-only functions: cutoff 0.9, p-value test removed, wrong standard deviation. The test asserts that the pin check fails on each.

**Change, part 2: `Structure_vote`. Built last.**

- A new function `vote_evidence` gets the same inputs as `get_cnvtag`. It does **not** get the consensus that `get_cnvtag` returned. It works out the counts, the routes and each zone value on its own. `get_consensus` and `get_cnvtag` are not edited.
- It is called only after `get_cnvtag` has returned (`main.rs:613`).
- It uses checked subtraction, as `get_cnvtag` does. It clamps both ends of every slice of the site list. `get_cnvtag` clamps only the end of two of its slices (`caller/cnv_hybrid.rs:51`, `117`), so it would crash on a list shorter than 9 sites. By reading, the caller always passes one value for each of the 117 PSV rows. So the grid of the pin test uses lists of that length.
- For each zone it writes:
  - `sites_with_call`;
  - `winner` and `winner_count`;
  - `runner_up` and `runner_up_count` (null when there is none);
  - `min_required`;
  - `value_used`. This one is copied from the consensus that `get_cnvtag` returned, where the record is built. It is the value the caller used.
- Zones B and C also get `filled_from_neighbor`.
- Zone D also gets `sites_equal_total_minus_2` and `loose_rule_used`.
- Zone A also gets `route`: `total_minus_spacer`, `total_minus_spacer_replaced_by_exon9gc`, `site_vote`, `exon9gc_fallback` or `none`. Where the vote was not used, its fields are null, not 0.
- **Guard.** If a zone value that `vote_evidence` worked out differs from `value_used`, the block gets `"mismatch": true` and a warning is logged. The comparison counts these records. The count must be 0.

**The block describes the vote. The vote does not always give the final CNV group.**

- With `--changepoint-hybrid` or `--hmm-cnv`, a fallback gives the tag when the vote gave none (`main.rs:642`, `671`). The changepoint step comes first. The HMM step runs only if there is still no tag. Neither can replace a tag that the vote gave.
- So the block gets two more fields:
  - `vote_tag`: the tag that `get_cnvtag` returned, or null;
  - `tag_source`: `vote`, `changepoint_hybrid`, `hmm_cnv` or `none`.
- The source is recorded where the tag is set, in `d6_star_caller` (`main.rs:426`): one variable, set in three places. One new field on `D6Call` carries it. These lines are outside `main`, so the source-text test of section 4 is not touched.
- With `tag_source` `changepoint_hybrid` or `hmm_cnv`, the zone values did not give the `CNV_group`. The README says so.

**Test, part 2.**

- A pin test runs a grid of site vectors around each minimum. At every point, each zone value that `vote_evidence` worked out must equal the consensus from `get_cnvtag`. This check can fail, because the function does not get the consensus. An earlier draft passed the consensus in and compared it with itself. That check could not fail.
- One broken version is kept as a test-only function: zone C with a minimum of 18 in place of 19. The test asserts that the pin check fails on it.
- The counts, the runner-up and the routes have nothing in the old code to compare with. They are pinned by hand-written expected values on about ten site vectors. The result page says so.
- `tag_source` must read `vote` on item 5's BAM. The other three values are shown only if a file of the comparison takes them. The path counts of section 6 give the number of files for each value. A value with 0 files is named as not shown.
- The grid has these inputs, and none may crash: all sites without a call, one distinct value, spacer above total, and total copy number 0, 1 and 2. A list shorter than 9 sites is given to `vote_evidence` alone, never to `get_cnvtag`. It must return without a crash.
- This part repeats the vote logic, so it can drift from `get_cnvtag`. The pin test and the guard are there to show drift. It is the larger half of item 6. If it is dropped, the record has three new keys and this page is corrected.

**Size (estimate).** About 350 lines over five files, with tests. Medium, not small.

## 6. How we check that no existing output changed

One comparison of two builds, for all six items.

**Builds.** OLD is the base commit. NEW is the work branch. Both are built with the same toolchain.

- Each build is made in its own git worktree, from a clean checkout, with the default build folder `cyrius-rs/target` of that worktree. So no old stamp and no old object file is reused. The folder name matters: git ignores `target/` (`.gitignore:70`). A build folder with another name inside `cyrius-rs/` would turn the stamp into `-dirty`.
- `Tool_commit` is set by `cyrius-rs/build.rs`, from `git rev-parse --short=7 HEAD`. That is the commit cut to 7 characters, or to more if 7 are not unique. It gets `-dirty` when a tracked file under `cyrius-rs/` differs from the commit, and also when an untracked file that git does not ignore lies there. It is `unknown` when git gives nothing.
- The plan names the expected stamp of every build. OLD: `ecbba88`. NEW: the commit of the work branch at that stage. A build broken on purpose: `ecbba88-dirty`. A stamp of `unknown` is a failure.
- The stamp cannot tell two broken builds apart: both read `ecbba88-dirty`. So the script also writes down the SHA-256 of each binary and the output folder it filled.
- Rules for the hashes. Where the two expected stamps differ, the two binaries must differ too, because the stamp is part of the binary. No two builds broken on purpose may have the same hash, and none may have the hash of OLD. Where one binary is run twice, the hashes are equal. For the second, separate build of the base commit the two hashes are only written down: two builds of one commit may or may not be the same file, and this was not tried. If they are the same file, that control shows no more than the first one, and the result page says so.

**Files.**

- B: the 117 benchmark BAMs.
- S: 2,050 files of simulated reads, made again for this work (see below).
- T: item 5's BAM.

Counted on 2026-12-04:

- B: the benchmark folder `/home/parlar_ai/dev/pdx_caller/data/benchmark` holds 117 files named `*_pgx_regions.bam`, each with its index. The 117 sample names are locked in `experiments/six-trust/files_B.txt`.
- S: the earlier run left 2,050 records. Their 2,050 names are locked in `experiments/six-trust/files_S.tsv`, each with the read count and the share of properly paired reads of its record.
- B holds NA07056, NA21781 and HG00423, which the project never uses to build or test a fix. Here they are used for one thing only: to show that their output did not change. Nothing is tuned on any file.

T does not exist before step 3 of section 7. The runs of step 2, the controls and the builds broken on purpose, use B and S only. T joins from step 4 on.

**The simulated files must be made again.** The earlier comparison kept its 2,050 result records and deleted each BAM after use (`experiments/strand-wipe/p3.py`, the last `shutil.rmtree` in `one`). Counted on 2026-12-03 in `/home/parlar_ai/cyrius-research/strand-wipe/p3`: 2,050 `.json` files and 0 BAMs.

- Each file is made again from its seeds, with the code of the earlier run: `sas_sim.py` in `/home/parlar_ai/dev/cyrius-rs-linked-letters/experiments/star-allele-sim`. That code is on the branch `exp/linked-letters` (an old name; the work there is read-backed phasing), not on master. It needs the reference file and the `bwa` under `/home/parlar_ai/cyrius-research/made-reads/`.
- These are simulated reads only. No real read of a sample is opened.
- **How the caller is run on these files. Corrected on the lock day.** An earlier text of this page said that `--countFilePath` is never given. That cannot work for S. The files hold far more reads over CYP2D6 and CYP2D7 than their control regions stand for, so the caller cannot take the copy number from their depth. The earlier run gave every file the same depth-count file with `--countFilePath`: a copy of `/home/parlar_ai/dev/pdx_caller/data/benchmark/count_files/HG00096_count.txt` (md5 `b0c36923e85dad51512024ea7428cb6c`), named `<tag>_count.txt` (`run_caller` in `sas_sim.py`, which reaches that folder through the link `benchmark` of the main checkout). `--countFilePath` names a folder, and the caller reads `<folder>/<sample id>_count.txt`. So every run of the comparison gets `--id` with the name of its file, on B, S and T. On S one folder holds a copy of the count file for each file. This work does the same as the earlier run, in every setting. One difference: the earlier run also set the variable `RAYON_NUM_THREADS=1`, and this work does not set it. Measured on 2026-12-04 on one file: with and without the variable, the JSON, the TSV and the standard output have the same bytes. HG00096 is one of the 117 benchmark samples. Its count file holds read counts per region and no reads.
- Measured on 2026-12-04 on one file made again, `HG00133_150_s10.001`, with the caller of the try (`ac78e01`). With the count file and the benchmark flags the call is `*1/*10` PASS, as in the stored record. Without the count file the record reads `Total_CN` 83 and has no Genotype.
- So the region counts are the same for every file of S, and the mixture sees the same two values on every file. On the one file they read `Total_CN_raw` 4.278 and `Spacer_CN_raw` 1.863. By reading, three things still come from the file itself: the read length, so `Median_depth` has one value for the 100-base files and one for the 150-base files; the block of `--evidence-table`, which reads its depth from the alignment file; and every site count. `REP7_MAPQ0_fraction` is null with a count file (seen on the one file). What S adds is the star-allele rows, the Filter values and the unknown sites. Which CNV groups and which paths the files of S reach is given by the path counts below.
- The files go to a folder outside the repository. They are kept until the result page is written, and then deleted. So every build of this work runs on the same files.
- Check for each file: its read count must equal the field `reads` of the stored record of the earlier run. Its share of properly paired reads, rounded to 6 decimals, must equal the field `proper` (`experiments/strand-wipe/p3.py:25-26`). Both are counted as the earlier run counted them (`proper_share` in `sas_run.py`): over the primary alignments of the simulated reads of CYP2D6 and CYP2D7, whose names start with `m_`, without the control read pairs, and rounded by Python's `round`. A file that differs stops the work.
- This check catches a regeneration that went wrong. It does not prove that a file equals the earlier one read for read. The comparison does not need that: OLD and NEW run on the same files, whatever they hold. The path counts below say which paths these files reach.
- The plan pins what makes the files. Seen on 2026-12-03 and again on 2026-12-04: the generator folder at branch head `1a4612c` (last change to `sas_sim.py`: `e802e57`), `bwa` 0.7.15-r1140, and the reference index `GRCh38_full_analysis_set_plus_decoy_hla.fa.fai` with md5 `5ccc91e56dc4a05448dd5b9507ec6bc6`. Also seen on 2026-12-04: the generator runs under `python3 -P -B` (Python 3.12.3, `pysam` 0.23.3, `numpy` 2.4.2) and calls `samtools` 1.23. The `bwa` is the file `/home/parlar_ai/cyrius-research/made-reads/env/.pixi/envs/default/bin/bwa`.
- The generator also reads three kinds of input that are not in git, all under `/home/parlar_ai/cyrius-research/`. The earlier run stored no checksum of them. As seen on 2026-12-04 (md5), and checked again before the files are made:
  - `made-reads/ctrl.bed`: `424e94130088bf86682a812289312e5c`;
  - the assembly cache `paralog-counts/cache/haps_aligned.pkl`: `77dcabfb530e1ea296a1463c152f27de`;
  - the five earlier simulated files that give the control read pairs, `made-reads/runs/<sample>/<sample>.bam`: HG00133 `a915f5e8cc05ec947bfd8d8f7763fb57`, HG01928 `632fac252dfd2fbd6924d139bf009400`, HG02273 `0aa97691dc9d1e7af16346e3243bcb2a`, HG04115 `d3e766d9634897c7522b231080796b02`, NA18943 `7005edd5f516bdafe0ff30d18f4e27ee`.
- Which sample, read length and star-table row a name of the list stands for is given by the generator's own tables (`specs` in `sas_run.py`). The script stops if the list and those tables do not name the same 2,050 files.
- Time: the earlier run took 2 hours 59 minutes for 2,050 files with 8 workers (its `PROGRESS` log, 2026-11-30, 09:47 to 12:46). The time for all files of this work is not measured. One file, made again on 2026-12-04, took 25 seconds alone, with 8 threads for `bwa`. Its read count and its share of properly paired reads equal the stored record (316,500 and 1.0).
- Size: that one file is 9.7 MB, with an index of 1.1 MB. For 2,050 files that would be about 22 GB (worked out from one file). It is a 150-base file. The 100-base files should be smaller. The first 20 files are weighed before the rest are made. Free space on `/home` was 8.2 TB on 2026-12-04.

**Settings.**

| # | Flags | Files |
|---|---|---|
| 1 | none | B, S, T |
| 2 | the benchmark flags: `--strand-bias-all --fuzzy-match --changepoint-hybrid --het-check` | B, S, T |
| 3 | flags that must not change a call: `--candidate-ranking --kmer-validation --clip-evidence --d7-depth --het-check --phase-disambiguate`; on S and T also `--evidence-table` | B, S, T |
| 4 | flags that can change a call, together: `--strand-bias-all --changepoint-hybrid --hmm-cnv --phase-readpair --spacer-cn-check --consistency-check`; on S and T also `--zone-filter` | B, S, T |
| 5 | `--no-fuzzy-match --no-phase-disambiguate --print --haplotype-info --population-info` | B, S, T |
| 6 | none, with `-t 4` | B, T |

- That is 10,958 runs for each build: five settings on 2,168 files, and one on 118. In step 2, without T, it is 10,952 runs: five settings on 2,167 files, and one on 117.
- `--evidence-table` and `--zone-filter` are not run on the benchmark BAMs. A project rule forbids it: results on those files must not guide the work. So for these two flags the comparison covers simulated reads only.
- `--countFilePath` is given on S only, in every setting, always with the same count file (see above). On B and T it is never given.
- The **quick set** is B and T with settings 1, 2 and 4. It is run after every item that changes a file under `cyrius-rs/`. Item 2 changes only `bench/`. No caller is built for it and no comparison is run. It has its own tests.

**Machine time. Measured on 2026-12-04 with the caller of the try, one thread, one file at a time.**

- One file of S, `HG00133_150_s10.001`: 12.7, 13.1, 28.2, 27.2 and 13.1 seconds for settings 1 to 5. That is 94 seconds for the file. For 2,050 files it would be about 54 hours of processor time for one build (worked out from this one file).
- Three files of B (`NA18519`, `HG007`, `NA12878`): 0.7 to 2.9 seconds for one run.
- Step 2 as written has 16 passes over S: the OLD binary twice, the second build, the build with a changed comment, and the 12 builds broken on purpose. That would be about 860 hours of processor time. The two runs of the script with a wrong stamp and a wrong key list need no new run of the caller. The full comparisons of steps 6 and 10 have 2 passes each, about 215 hours together. The machine has 72 processor threads on 36 cores and is shared.
- This cost was not known when the owner approved the page. On the lock day the owner is asked whether the second build, the comment build and the 12 broken builds may use a named part of S. Until an amendment commit says so, this page holds as written: all of S.

**Rule for one file and one setting.**

- The exit status is equal.
- The standard output is identical, byte for byte. Standard error is not compared, because items 1 and 4 add log lines.
- The TSV is identical, byte for byte.
- The JSON is read with key order kept and all numbers kept as text.
- Every run of the comparison names its expected new keys (table below).
- First the place of the new keys is checked, before anything is taken out. The key list of the NEW record must be the key list of the OLD record, followed by exactly the expected new keys, in the expected order. A new key in another place, a missing one or an extra one is a failure. The OLD record must hold none of the four.
- `Tool_commit` is checked for each build on its own, against that build's expected stamp. OLD and NEW are not compared with each other on this key.
- Then `Tool_commit` and the expected new keys are taken out of the sample record, at the top level only. The rest must be equal: key names, key order and values, also inside blocks.
- `Tool_version` must be equal. A version bump is the owner's decision.

| Run | Second build | Expected new keys, in this order |
|---|---|---|
| The runs that show the comparison works (step 2) | the base commit, or the base commit with one line changed | none |
| After item 6, part 1 | work branch | `CN_evidence` |
| After item 1 | work branch | `No_call`, `CN_evidence` |
| After item 3, and after item 4 | work branch | `No_call`, `Repair`, `CN_evidence` |
| After item 6, part 2, and the last full comparison | work branch | `No_call`, `Repair`, `CN_evidence`, `Structure_vote` |

**Report.**

- Files compared, identical, differing. The number compared must equal the number the plan gives for that step.
- A file where one build fails, or where the exit statuses differ, is a difference.
- A file where both builds fail is listed by name. On the benchmark BAMs the expected number is 0. Any other number goes to the owner.
- A differing file is reported by sample, setting and key name. Old and new values are printed for `Genotype`, `Filter`, `Call_info`, `CNV_group`, `Total_CN` and `Spacer_CN`. For every other key only the name is printed.
- The output folders of both builds are deleted when the report is written. In step 2 the first output of the OLD binary is used for every comparison of that step, and all output folders of step 2 are deleted when its last report is written. Steps 6 and 10 make the OLD output again.

**The comparison is shown to work before any item is built.** These runs use B and S. No new key is expected (first row of the table), and each build has its own expected stamp.

- Three controls that must give 0 differences:
  - the same OLD binary, run twice;
  - a second, separate build of the base commit. Both builds carry the stamp `ecbba88`;
  - a build with only a changed comment. Its stamp is `ecbba88-dirty`.
- The controls show that the caller gives the same output each time, and that the stamp check works for equal stamps and for different ones. They do not show that the rule can fail.
- The script itself is run once with a wrong expected stamp and once with a wrong list of expected keys. Both runs must fail.
- Builds broken on purpose. Each must be caught by at least one file.
  - Seven that every file must catch. This is expected from reading, for example `main.rs:1481` writes `Confidence` on every record. The run shows whether it holds:
    - an existing key dropped;
    - a new key added at the end, where none is expected;
    - a new key added before `Flags`;
    - two keys swapped;
    - a TSV column changed;
    - `Confidence` written with 3 decimals;
    - one value changed inside `Flags`.
  - Five that only some files can catch:
    - `POSTERIOR_CUTOFF` 0.95 changed to 0.9;
    - the retry switched off;
    - the retry keeping the last try and not the first;
    - Filter forced to `PASS`;
    - the two haplotypes in the Genotype written in reverse order.
- A broken build that no file catches means the comparison has no power for that path. The result page says so and names the pin test that is then the only proof.
- All files of S have the same region counts. So the build with `POSTERIOR_CUTOFF` 0.9 changes either every file of S or none. The two retry builds are caught on S only if a file of S reaches the retry. The run shows it.

**Path counts.** The result page gives the number of files that took each path: `Repair` not null, `alternatives` not empty, each `No_call` reason, each `gate`, each CNV group, each `tag_source`. A path with 0 files is not shown by the comparison.

**Counts that must be 0.** Each is counted from the step where its key exists. Any other number goes to the owner.

- records with the `No_call` reason `not_recorded`, or with `path` `not_recorded`;
- records with `"mismatch": true` in `Structure_vote`;
- records whose Genotype is an empty text.

**The exit status for a missing input file** is checked by hand: a run on a path that does not exist, on OLD and on NEW. Both must write `{}` and the same header-only TSV, and both must exit with 0. The owner keeps 0 (section 8).

## 7. Order of work

Commits follow the project's order: plan, code, controls, result. They are never combined.

0. **Done on 2026-12-04, with the owner's go:** a throwaway try of item 5's BAM. It was built in the scratch folder from the reference slice and run through the unchanged caller. Nothing in the repository changed, and nothing was committed. Reason: three reviews by reading each found a new fault in this BAM. A run answers what reading cannot. The expected values of item 5 were on this page before the try. Result: `*1/*1` PASS. One expected line was wrong and is corrected in item 5.
1. `plan:` this page, with the rule of section 6 and the file lists locked. The lists are `experiments/six-trust/files_B.txt` and `experiments/six-trust/files_S.tsv`. The work branch is `feat/six-trust-items`, made from `ecbba88` on the lock day. The plan commit holds this page and the two lists, nothing else.
2. The comparison script. The simulated files are made again (section 6). Then the runs that show the comparison works: the controls, and the builds broken on purpose. The scripts of this step live in `experiments/six-trust/` and are committed as code after the plan: one makes the files again, one runs a build and compares two builds, one makes a build, and there is one change file for each build broken on purpose. The files, the builds and the outputs go to `/home/parlar_ai/cyrius-research/six-trust/`, outside the repository. The long runs go in a tmux session named `trust6`.
3. Item 5, on the unchanged caller. **Stop** if it does not give `*1/*1` PASS.
4. Item 6, part 1: `CN_evidence`. Quick set.
5. Item 1: `No_call`, with the reason for a missing contig. Quick set.
6. Item 3: `Repair`. Quick set, then the full comparison.
7. Item 4: flags. Quick set.
8. Item 2: the benchmark scorer.
9. Item 6, part 2: `Structure_vote`. Quick set.
10. The full comparison. The result page.

Each item is its own commit. Each new key is a hand edit of item 5's key list, in the same commit.

**Stop rule.** A difference in the comparison stops the work. It goes to the owner. Nothing is adjusted to make it pass.

No merge and no push without the owner.

## 8. Decisions of the owner

**All are answered.** On 2026-12-04 the owner approved this page with the recommendations below: the reference slice, exit status 0, the missing contig named in `No_call`, and the four new keys. The text of each decision stays as it was put to the owner.

**Decision 1: where the reads of item 5's BAM come from.**

The first choice was to build every read from the caller's tables. That choice has now needed three corrections: the 19 bases at the insertion site, a check that could not fail, and tables that ask for different bases at one position. The project rule says: after about three patches on one choice, reopen the choice.

- **Reference slice (my recommendation):** cut the reads from a stored slice of GRCh38, 22,961 bases, as item 5 now describes. Measured: the slice fits every row of all four tables.
- **Tables:** keep building from the tables, with a written rule for every site where the tables list more than one string. The rule would have to name the reference state at each such site. That is the reference sequence again, typed by hand.

Cost of the reference slice: one data file of about 23 kb in the repository. GRCh38 is public.

The try of 2026-12-04 used the reference slice. The unchanged caller gave `*1/*1` PASS on it.

**Answered on 2026-12-04: the reference slice.**

**Decision 2: the exit status for a missing input file.**

Today a path that does not exist gives `{}`, a header-only TSV and exit status 0. A typing mistake in a path looks like a normal run.

- **Keep 0 (my recommendation, changed on 2026-12-03):** nothing changes. The reason is only in the log. The work then keeps its promise with no exception: no existing output and no exit status changes.
- **Exit 1:** exit status 1 for a missing input file. The two files are still written first, unchanged. The edit is one line: an exit in place of the `return` at `main.rs:1276`.

Why the recommendation changed: three reviews have now said "keep 0". They are the two of the first round and the outside review of 2026-12-03. My reason for 1, that a failure should show, still stands. But it is a change of behaviour. It fits better as its own small change after this work than as the one exception inside it.

What to know if 1 is chosen all the same:

- The Python original exits with 0 here (`bcyrius/star_caller/star_caller.py:800-801`). Exit 1 is a planned difference from it.
- The benchmark is not affected. Its script skips missing BAMs before it runs the caller (`bench/run_benchmark.sh:57-60`). No test in the repository depends on the 0.
- A batch script outside the repository that passes a missing path will see a failure where it saw none. Such scripts were not looked at.
- One gap stays: a file that exists but cannot be read still exits with 0 (path 3). Closing it needs the split of path 3's error text, which is not part of this work.
- The comment at `main.rs:1272` and `README.md:172` are updated.

**Answered on 2026-12-04: keep 0.** Nothing in this list is done.

**Decision 3: a throwaway try of item 5's BAM before the plan is locked** (step 0 of section 7). Answered with yes on 2026-12-04, and done. The result is in item 5.

**Decision 4 (new, from the try): what `No_call` says when the CYP2D6 contig is not in the BAM header.**

The try showed what happens today. The caller logs an error that names the missing contig. It then counts 0 reads, takes that as 0 copies, and ends in path 7. With item 1 as written above, the JSON would read `cnv_group_not_reportable`. That is the path, but it is not the cause. The caller's own error text points to the likely cause: a genome style that does not match the reference of the reads.

- **Name the cause (my recommendation):** one more reason, `cyp2d6_contig_not_in_header`, with the fields `contig` and `path`. `path` holds the reason of the path the run ended in. It is set in `main`, where the header check already runs (`main.rs:1315-1329`), and only when the Genotype is null. It changes no call. The second broken input of item 5 then checks this exact reason. Estimate: about 20 lines and one more unit test.
- **Leave it:** the reason reads `cnv_group_not_reportable` with `tag` null. The cause stays in the log only. The README says so.

Not verified for either choice: what the record looks like with `--countFilePath` and a missing contig.

**Answered on 2026-12-04: name the cause.** Item 1 now holds the reason, its fields and its tests.

**Also needed: a yes to output the Python original does not have.** The project rule says that features that differ from the Python original need the owner's approval. All four keys are such features. So is exit status 1, if it is chosen. Approving this page is that approval. **Given on 2026-12-04**, for the four keys. Exit status 1 was not chosen.

**Later, not part of this work:**

- Exit status 1 for a missing input file. The owner kept 0 for this work.
- A Filter other than `PASS` for repaired calls. First the count from item 2: how many calls carry `Repair`, and how many of them are right.
- Putting the 111-sample truth file into `bench/`. Its notes column has not been read.
- Making the benchmark script rebuild the caller on every run. This can move the counts.
- Changing a flag default.
- Splitting the error text of path 3.
- The differences between the Rust retry and the Python retry.
- Marking the other silent adjustments (section 10).

## 9. What the reviews cut or corrected

**First round.** Six helpers drafted the items. Two more attacked the drafts. These parts were cut:

| Cut | Why |
|---|---|
| A limit or a warning on the wrong-PASS rate | It would be a new cutoff that no measurement stands behind |
| A JSON key `Benchmarked_flag_set` | It would label the default flags as not benchmarked |
| Help text that says "not validated" | Nobody measured that for each flag |
| A field `Depth_ran` in `No_call` | It would be wrong for one of the causes of path 3 |
| A new field in `CnCall` for the gate | It touches the numerical core; item 6's function gives the same |
| An exit status other than 0 for path 2 | It turns a benchmark row from NO_CALL into ERROR, and paths 2 and 3 would then differ |
| Three BAMs and a 4-thread run in item 5 | Too large before the first BAM is known to work |
| Removing the no-effect flags | It breaks the benchmark command and stored command lines |
| The check of `Tool_commit` against the repository in the scorer | Not needed for the count |
| A line "PASS with several genotypes" in the scorer | By reading, no step can produce it |

**Second round.** Six helpers checked this page against the code. Their main corrections:

| Found | What changed on this page |
|---|---|
| A second form of path 9: a match that cannot be written as a diplotype | The reason is now `no_star_allele_call`, with `matched` |
| Item 5's BAM would fail at the insertion site g.42128936 | The reads carry the 19 bases the caller searches for |
| Swapping CYP2D6 and CYP2D7 bases cannot change the counts | That check is replaced by one that can fail |
| The comparison was shown to work only at the end | It is now shown to work before any item is built |
| A reason on a record with a Genotype | `No_call` is written from the Genotype |
| A field `depth_input` for a missing spacer depth | Cut: by reading, that case cannot happen with the built-in region table |
| Zone A and zone D of the structure vote were described wrongly | Rewritten from the code |
| The Python retry differs from the Rust retry in two ways, not one | Both are named |
| Four item 4 tests exist already | The item now adds only new tests |
| A new function could crash where the old code does not | Guards and crash inputs are named for both new functions |

**Third round.** One outside review (2026-12-03) read this page against the code. Each finding was checked in the code or in the files. All of them hold.

| Found | What changed on this page |
|---|---|
| Item 5's generator would stop on its own input: two tables ask for different bases at chr22:42126611 | The reads now come from a slice of GRCh38. A count showed that the tables disagree at more sites than the one the review named |
| The comparison asked for all four new keys from the first item on | Each run names its expected new keys, and their place is checked before they are taken out |
| The comparison asked for different stamps, also where both builds are the same commit | Each build's stamp is checked on its own, against its expected value |
| `Repair.variants` could read as several edits | `variant` is the one that was applied. `alternatives` are the others that give the same call |
| The page said `Matching_path` would differ with two variants | Replaced by a labelled prediction in item 3: by reading, it reads `retry_add_one_copy` in both cases |
| `Structure_vote` could seem to explain a `CNV_group` that came from a fallback | New fields `vote_tag` and `tag_source` |
| The check of `value_used` compared the consensus with itself | The new function no longer gets the consensus. The pin test compares two separate derivations |
| A benchmark run with an older binary would report 0 repairs | Records without the `Repair` key are counted apart. With none, the line reads `not available` |
| The simulated files of the earlier comparison no longer exist | They are made again from their seeds, once, and kept until the result page is written |
| The exit status for a missing file | The recommendation is now "keep 0" |

**Fourth round.** Three helpers checked the third-round changes against the code and against the rest of this page. They found no new blocker in the design. They found mistakes made while fixing. Each was checked in the code or by a count.

| Found | What changed on this page |
|---|---|
| Step 2 ran the controls on item 5's BAM, which is only built in step 3 | The runs of step 2 use B and S only |
| The rule "the two binaries must differ" could fail one of its own controls | It holds only where the stamps differ. For two builds of one commit the hashes are written down |
| The summary named two decisions, section 8 has three | Corrected |
| Section 10 said two tables hold the strings at chr22:42126611 in opposite columns | They hold them in the same columns. The headings give them different roles |
| `Matching_path` exists only for ranked CNV groups. Of the retry groups that is `cn3` | Said in item 3. The test calls the function directly |
| "About 50 reads cover each site" | Worked out for every row: 39 to 50 |
| `get_cnvtag` can crash on a short site list, and the zone A rule was loosely worded | Both corrected in item 6 |
| The comparison does not check what is inside the new keys | Said in section 3 |
| The check on the files made again proves less than the page said | Said in section 6. Generator, aligner and reference are pinned |
| Counts that "must be 0" were named in the items and missing in section 6 | Listed in section 6 |

**Throwaway try (2026-12-04).** The caller was run on item 5's BAM for the first time. Three helpers checked the try.

| Found | What changed on this page |
|---|---|
| "An alt count of 0 at every target variant" is wrong at `g.42126938C>T`, which reads `50,50` | The old line stays, marked. The corrected line and its cause are in item 5 |
| "39 to 50 reads at each target-variant row" | Seen: 41 to 50, and 44 at the two insertion rows, which have their own counting code |
| The page did not say where the 3 bp grid starts, nor what the header holds beyond the contigs | Said in item 5 |
| The generator's count check used the same rule that places the reads | The intended counts are written as plain numbers |
| The first broken input also changes ten target-variant entries | Said in item 5 |
| A missing `chr22` ends in path 7 with `Total_CN` 0. The JSON would not name the cause | Decision 4 in section 8 |
| `Total_CN_raw` 4.062 looked like a fault of the GC correction | It is the `shift` 0.985 of the caller's own table. Said in item 5 |

**Lock day (2026-12-04).** The facts the plan rests on were checked once more before the lock.

| Found | What changed on this page |
|---|---|
| The page said `--countFilePath` is never given. One simulated file, made again, gives no call without the count file of the earlier run | S is run with that count file, as the earlier run did (section 6) |
| The run time of the comparison was not known | Measured on one file: about 54 hours of processor time for one build on S. Put to the owner (section 6) |
| `No_call` had no reason for a missing CYP2D6 contig | Added to item 1, by the owner's answer to Decision 4 |
| The number of benchmark files came from the project notes | Counted: 117. The two file lists are locked with this page |
| Three helpers read the lock-day edits. They found no blocker. They found gaps that a person doing the work would have had to fill by a choice | Filled: the order of the fallback, the replaced reason and the log line (item 1); how the count file is named, and that every run gets `--id` (section 6); how the file T reaches the comparison (item 5); the generator's inputs outside git, with checksums (section 6); what happens to the OLD output between comparisons (section 6); the cost of steps 6 and 10 (section 6) |

## 10. Found on the way; not acted on

- Path 6 writes no log line today. Item 1 closes this.
- The Rust retry differs from the Python retry in two places (item 3). Changing either would change calls.
- The retry matches without the mask for unknown target sites.
- `main.rs:467` sets a missing spacer depth to `0.0`. By reading, this line cannot be reached with the built-in region table. If it were, the result would be a confident spacer copy number of 0.
- Other steps also adjust the observed variants or take a fallback route without a marker in the output. Examples, from a reading that was not checked: `update_variants`, and the fallback CNV tag from `--changepoint-hybrid` and `--hmm-cnv`. They are not part of item 3.
- `Coverage_MAD` reads `0.0` when depth never ran.
- At chr22:42126611 the target-variant table and the haplotype table hold the same two strings in the same columns. The headings give them different roles: `base_ALT` and `base_REF` in the first table, `CYP2D6_base` and `CYP2D7_or_variant_base` in the second. GRCh38 has the second string at the CYP2D6 position. By reading, each table is used in its own way and no count is wrong because of it. Not judged further.
- `bench/run_benchmark.sh` uses a binary that is already built and does not say which commit it is from (lines 39-42). Item 2 prints the `Tool_commit` values it finds.
- With the CYP2D6 contig missing from the header, the record reads `Total_CN` 0 and `Spacer_CN` 0, as if the depth step had measured no copies. Seen in the try. Decision 4 is about the reason only. These two values are not changed.
- The first value of `CNV_consensus` is the constant 2 (`REP_SITES_CN`, `caller/cnv_hybrid.rs:7`). It reads 2 even in a BAM with no read on `chr22`. Seen in the try.
- The TSV writes the text `None` for a null Genotype and a null Filter. Seen in the try. Not changed.
- The binary that was already in this worktree (`cyrius-rs/target/release/cyrius-rs`, built on 2026-12-02) reports the stamp `unknown`. Why was not looked at. The try did not use it. The stamp check of section 6 would catch such a binary.
- `get_final_call_clean` can return an empty text (`match_star_allele.rs:427`). Whether a record can then carry an empty Genotype is not verified. The comparison counts such records, and any number above 0 goes to the owner.

## 11. Not verified

The caller was run only for the throwaway try of item 5's BAM and for the probe of the lock day (both on 2026-12-04). These points rest on reading, or are open.

- That the BAM which the test builds in Rust gives `*1/*1` PASS. The try showed it for a BAM built with Python and `samtools`.
- How LOWESS behaves on uneven depth. The try showed one case with near-equal depths.
- Whether an empty BAM takes path 3 or path 4.
- Whether any benchmark file takes the retry path, or sits near the 0.95 or 0.001 edge.
- Whether path 4 can happen in practice.
- That all nine paths exit with 0; that a repaired call can read `PASS`; that the log-only flags change nothing outside the log. All read, not run.
- The expected TSV row for item 5, and the content of the pin-test grid.
- That every file of S gets a Genotype with the count file. Seen on one file.
- The run time and the size for all of S. Worked out from one file.
- That `path` reads `cnv_group_not_reportable` for a BAM without `chr22`. Predicted from the record of the try.
- That 4 reads at a target site (8 at a homology site) are enough to call it absent. Worked out by hand. The try has 41 or more reads at every row, so it does not test these two numbers.
- The read counts at the PSV rows of item 5's BAM (45 to 50). They are not in the output.
- That the two broken inputs of item 5 took path 7. Read from the shape of the two records and from the code, not from a log line: the caller logs nothing on this path when no tag exists.
- What the record looks like with `--countFilePath` and a missing contig.
- That NA19007 took path 6. From the project notes, not traced.
- Whether a record can carry an empty text as Genotype.
- That `Matching_path` reads `retry_add_one_copy` at repaired `cn3` calls. That a fallback never replaces a tag the vote gave. That `main.rs:467` cannot be reached. That the caller always passes 117 site values to `get_cnvtag`. All read, not run.
- Whether two separate builds of one commit give the same binary file.
- That every build in a git worktree carries its commit as stamp. Read from `build.rs`. Seen once: the build of the try carries `ac78e01`. The stored records of the earlier comparison carry commit stamps too (`8e0e9cf`, `3c07860`). One older binary in this worktree reads `unknown` (section 10).
- Whether the real star-allele tables hold two variants that give the same call with one added copy.
- Whether any file of the comparison gets its CNV group from a fallback.
- Scripts outside the repository that depend on exit status 0 for a missing file.
- The size estimates.
- How other star-allele callers report a no-call. Only the Python original was looked at. It has no test files. That it writes no reason for a no-call and no posteriors is from the helpers' reading.

## 12. Other designs looked at

| Question | Chosen | Not chosen, and why |
|---|---|---|
| Where does the new information go? | Four new JSON keys after the existing ones | New Filter values or TSV columns: they change existing output |
| How are the posteriors obtained? | A separate function, pinned to the old one by a test | Making `call_post_prob` return the list: it edits a function that decides the call |
| How are the vote counts obtained? | A separate function, pinned to `get_cnvtag` by a test | Making `get_consensus` return the counts: it changes a function that decides the CNV group |
| How many states are written? | All 11 | The best three: needs a number and a tie rule |
| Where does item 5's BAM come from? | Built by the test; reads cut from a stored slice of GRCh38 (reopened and decided, section 8) | Reads built from the data tables: the tables list several allowed strings at many sites, and this choice needed three corrections. A BAM file stored in the repository: nobody can read what each read is for |
| How does a no-call path get its reason? | A required argument, checked by the compiler where possible | A field that defaults to "none": a new path can forget it |
