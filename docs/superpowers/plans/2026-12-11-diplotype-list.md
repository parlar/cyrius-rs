# Diplotype List Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or
> superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** With the new flag `--diplotype-list`, the caller adds one JSON block, `Diplotype_list`, to a sample's
record: every diplotype (the pair of star alleles, like `*2/*4`) that still fits the read counts, each one
described and compared with today's call. It is display only. It changes no call and no Filter.

**Architecture:** The rule that says "this copy count does not fit these read counts" already exists on branch
`feat/rule-out` (`cyrius-rs/src/caller/rule_out.rs`, November 2026). It comes over unchanged. A new module,
`cyrius-rs/src/caller/diplotype_list.rs`, walks all 21,528 two-copy pairs of star-table rows with that rule,
keeps every pair that fits, and builds the block. A Python program, already written
(`experiments/candidate-set/list_model.py`), works the same block out a second time from the caller's JSON
alone; the two must agree.

**Tech Stack:** Rust (edition as in `cyrius-rs/Cargo.toml`, MSRV 1.85), `serde_json` (with `preserve_order`),
`indexmap`, `statrs`, `regex`; Python 3 with scipy for the second program. No new dependency.

Design page (the spec): `docs/design/2026-12-10-candidate-set.md` (commit `cdd8c78`).
Working folder: the git worktree `/home/parlar_ai/dev/cyrius-rs-candidate-set`, branch `feat/candidate-set`.

## Global Constraints

- **Display only.** With the flag, nothing in the record changes except `Flags.diplotype_list` and the new key
  `Diplotype_list`. The TSV does not change at all. The block never sets `Filter`.
- **Rule 8.** Without the flag, the output is the same as today's, with one stated exception: every record's
  `Flags` object gets one more field, `"diplotype_list": false`. Every earlier flag did the same.
- **No number is tuned.** The four numbers of the rule stay as agreed in November: misread `EPS = 0.0004`,
  spread `RHO = 0.023`, mixed-in DNA `MIX = 0.03`, cut-off `LEVEL = 0.01/159 = 6.289308176100629e-05`.
  `ERROR_RATE` and the caller's 0.65 cut-off are not touched. If a test or the 63-sample look misses, the
  miss is reported. No number is changed to make it pass.
- **Allele frequency never decides anything in the list** (contract rule 7).
- **No rebuild of depth or structure** (owner, 2026-12-03). The list takes the shape from today's caller.
- **Samples never used, in any step:** NA07056, NA21781, HG00423. The run script must stop if it meets one.
- **Real data:** only the 63 samples of Task 8, and only after Task 7 is committed. Never run
  `--evidence-table` or `--zone-filter` on a real BAM. `benchmark/` is read only.
- **Git:** work only on `feat/candidate-set`. Never merge, never push. Commit classes are kept apart:
  `plan:` (this file and the four Python files of its arithmetic: `list_model.py`, `test_list_model.py`,
  `plan_numbers.py`, `plan_numbers.out`), `code:`, `controls:`, `result:`. A `plan:` and a `result:` commit
  are never one commit. One exception to the four classes: the cherry-picked commit of Task 2 keeps its own
  message (`refactor: ...`).
  Every commit message ends with the attribution line of the session that makes it. Today that is
  `Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>`, as written in the commands below.
- **Cargo:** run every cargo command from `/home/parlar_ai/dev/cyrius-rs-candidate-set/cyrius-rs` with the
  prefix `env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER`. Use `cargo test --no-fail-fast`.
- **Clippy:** no warning may point into a file this plan creates or changes much. The clippy check is
  `cargo clippy --all-targets --locked 2>&1 | grep -E "^ *--> " | grep -cE "diplotype_list|rule_out|whole_output|src/main\.rs"`
  and it must print `0` (it prints `0` today). Do not use `-D warnings`. The older gate, a count of 22
  warning lines, no longer holds: on 2026-12-11 this branch gives 29 lines before any change
  (`grep -cE "^(warning|error)"`), and that count can move by one through cargo's own folding of repeats.
  The 29 are old warnings in other files. They are not this plan's job.
- **Python:** run with `python3 -P -B`.
- **Words:** say "diplotype", "variant", "read-backed phasing", "reads lost in mapping". Never "letter",
  "twin gene", "linked letters", "lost reads" in new text. (The carried-over file `rule_out.rs` keeps its
  old wording inside; it is not edited.)
- **This plan is locked once committed.** A change needs its own `plan:` commit and the owner's go.

## What this plan settles

The design page (section 11) left six things for this plan. Here they are, each with the choice made.

| # | Left open by the design | Choice |
|---|---|---|
| S1 | Name of the flag and the block | Flag `--diplotype-list`, field `FeatureFlags.diplotype_list`, JSON key `Diplotype_list`, help class `[JSON BLOCK ONLY]`. |
| S2 | Rule-8 test from day 1 | `cyrius-rs/tests/whole_output.rs`: the pinned record gets only the new `Flags` field; test 4 gets a 7th case for the flag; two new tests: one pins the block on the simulated sample, one checks `no_list` on a sample without a call (Task 3). |
| S3 | How `rule_out.rs` comes over, what it may see | Cherry-pick `fe3dad3` (opens four helpers and one field to the crate), then take the file from `feat/rule-out` unchanged. The old flag `--rule-out` and the old example program do not come over. The new module reads only: the finished call's fields listed under "What the block reads", the star table, the two site files, and the function table. |
| S4 | The variant g.42130655-42130656insA | The rule judges it from its own panel counts, as in November. The caller's own count there is shown next to it (`Called`). |
| S5 | Differences at main-allele level | A listed diplotype is a pair of main alleles (sub-alleles folded, `*4.013` kept). Its copy count at a site is a set: the counts over all its fitting table pairs. It "differs from today's call at a site" only when the two sets share no value. |
| S6 | Where the block sits | After `Evidence`, before the trust keys (`No_call`, `Repair`, `CN_evidence`, `Structure_vote`), which stay last. The key is absent without the flag. |

Further choices made here. The owner has not seen these before this plan.

| # | Choice | Why |
|---|---|---|
| O1 | The three read-pair sites (`g.42126938C>T`, `g.42127526C>T`, `g.42127556T>C`): a pair is kept only if its count of each of the three equals the count of that token in the call's `Variants_called`. `Variants_called` is the list after the matcher's own rules (one of them can add `g.42127556T>C`), so `Called` is the caller's final count, not the raw value of the read-pair routine. | Design section 4. The rule cannot read these sites. |
| O2 | "The step that chose" (`Chosen_by`) is only what the call records: `read_backed_phasing` (`Resolved_by` = `fragment_phase`), `resolver` (`Resolved_by` = `resolver`), `rare_allele_rule` (`Call_info` = `pick_common_allele`), else `not_recorded`. | Today's caller leaves no trace when its two-copy phase rule or a partial rare-allele filter narrowed a call. Recording that needs a change inside the call path, which is its own decision. So `not_recorded` can show. |
| O3 | `none_fits`: no diplotype is suggested. November's `Closest` field does not come over. | Contract rule 3. |
| O4 | The site records show the raw count string as the caller wrote it and the caller's own count (`Called`). Where the caller's strand test masked a site, the only sign is that `Raw` holds alt reads and `Called` is lower than the reads suggest. The filter is not named. (The design said "the site says so".) | The raw counts are written before the strand test, and only the nine noisy sites carry a strand split. Naming the filter needs the replay code that runs only with `--candidate-ranking`. Stated as a limit. |
| O5 | Version 1 has no text view under `--print`. JSON only. | Smallest whole design. |
| O6 | The display setting: ten diplotypes in all are described in full, today's call among them. Every on-list option of today's call is always described. Every fitting diplotype is always named in `Fits`. | Design section 4. It is a display setting, not a measured number. |
| O7 | A panic inside the list code gives `no_list` with reason `internal_error: ...`. The call is never touched. | Same guard as the `Evidence` block. |
| O8 | A new walk is written; the old walk (`rule_out::judge`) is not extended. It stays in the carried file as a reference. A unit test checks that the new walk, with the read-pair step off, keeps exactly what the old walk kept. (The design said the walk is reused.) | The old walk keeps one pair per diplotype and builds its own JSON; the list needs every fitting pair. Keeping the old one unchanged lets November's 63-sample result (truth never ruled out) carry over to the first step of the new walk. Two walks side by side is a debt; Task 8 asks the owner whether to delete the old one. |
| O9 | A call with several `;` options: `Call_on_list` is true only if every option is on the list. When some are and some are not, the sentence says "only partly on the list", and the comparison (`Is_call`, `Differs_from_call`) uses the options that are on the list. | The design says "not among the diplotypes that fit" and does not say what a `;` call means. |
| O10 | Listed diplotypes are compared with today's call only, not with each other. When no option of the call is on the list, `Differs_from_call` is `null` for all. | Design section 4 ("compared with today's call, when it is on the list"). Stated as a limit. |
| O11 | "`Call_on_list: false` is said first" is built as the order of the sentences in `In_words`. The sentence holds no fit numbers (the design's sketch had two). | A JSON key has no "first". Whole numbers only, so both programs write the same text. The fit numbers are in the site records. |
| O12 | A call with no read at any panel site gets `no_list` with the reason `no_reads`. | Otherwise nothing is ruled out and thousands of diplotypes "fit". |
| O13 | The fixed `Note` also says: a fit is not the chance that a diplotype is right; the order of the list means nothing. | Design section 4 has both sentences in its sketch. |
| O14 | The phenotype comparison over the list has its own key name, `Phenotype_of_listed`. | The record already has a key `Clinical_equivalence` with another meaning (the `;` options of the call). |

## What the block reads

From the finished call (the same values the JSON record shows): `Total_CN`, `CNV_group`, `Spacer_CN`,
`CNV_consensus`, `Exon9_CN`, `Genotype` (sorted, as in the JSON), `Variants_called`, `Variant_raw_count`,
`Uncallable_target_sites`, `Resolved_by`, `Call_info`. From data files: `star_table.txt` (as
`star_combinations.dstar`), `CYP2D6_target_variant_38.txt`, `CYP2D6_target_variant_homology_region_38.txt`,
`CYP2D6_haplotypes_functionality.txt`. Nothing else. It reads no BAM.

## The block, field by field

`no_list` (no call, or a shape outside version 1):

```json
{"Status": "no_list",
 "Note": "exploratory; reads lost in mapping are not in the model; this is not a PASS; a fit is not the chance that a diplotype is right; the order of the list means nothing",
 "In_words": "No list: total_cn, cnv_group.",
 "Reason": ["total_cn", "cnv_group"]}
```

Reasons, in this order when several apply: `total_cn` (not 4), `cnv_group` (not `cn2`), `spacer_cn` (not 2),
`consensus_missing`, `consensus_not_2`, `exon9_cn` (not null or 2), `genotype` (no call),
`variants_called_missing`, `exon9gc_called`, `no_counts`. Alone: `counts_unreadable: <site name>`,
`no_reads` (no panel site has a read), `internal_error: <message>`.

Every other status (`one_fits`, `several_fit`, `none_fits`), keys in this order:

| Key | Type | Meaning |
|---|---|---|
| `Status` | text | `none_fits` (0 in `Fits`), `one_fits` (1), `several_fit` (2 or more). |
| `Note` | text | Always the fixed text above. |
| `In_words` | text | One to three sentences from fixed templates (below). |
| `Shape` | text | Always `two_copies` in version 1. |
| `Cut_off` | number | `LEVEL`. A copy count is kept at a site when its fit is at least this. |
| `Model` | object | `{"Misread": 0.0004, "Spread": 0.023, "Mixed_in_max": 0.03}`. |
| `Pairs_tested` | whole number | Table pairs walked. 21,528 on the full table. |
| `Pairs_fit` | whole number | Table pairs that fit (panel sites and read-pair sites). |
| `Fit_before_caller_sites` | whole number | Diplotypes that fit the panel sites alone, before the read-pair step. |
| `Fits` | list of text | Every diplotype that fits, as `*a/*b`, in star-number order. The order means nothing. |
| `Call_on_list` | true/false | True only if every `;` option of today's call is in `Fits` (same main alleles). |
| `Call` | list | One entry per `;` option of today's call, in the order of the options: `Diplotype` (the option's text, trimmed), `In_table`, `On_list`. When in the table but not on the list, also `Fails_at` (site records with `Copies`, every panel site where that pair's fit is below the cut-off) and `Fails_at_caller_sites` (`Site`, `Raw`, `Copies`, `Called`). |
| `Described` | list | Ten diplotypes in all, today's on-list options among them, in `Fits` order. Each: `Diplotype`, `Is_call` (true exactly for an on-list option of the call), `Activity_score`, `Predicted_phenotype`, `Weakest_site` (a site record with `Copies`; never `null`, since a list needs at least one judged site), `Differs_from_call` (site records with `Copies` and `Copies_call` as lists; `[]` for a call option; `null` when no option of the call is on the list), and, only when a non-call diplotype has no differing site, `Separation`: `same_variants` or `no_single_site`. |
| `Not_described` | whole number | `len(Fits) - len(Described)`. |
| `Phenotype_of_listed` | text | `n/a` when fewer than two fit. Else the caller's own comparison (`phenotype::clinical_equivalence`) over all of `Fits`: `same_effect`, `different_effect` or `unknown_effect`. |
| `Same_variants` | list | Groups of two or more listed diplotypes whose table pairs carry exactly the same variants, split differently over the two haplotypes. Each: `Diplotypes`, `Printed_by_caller`, `Chosen_by`. |
| `Caller_sites` | object | For each of the three read-pair sites: `{"Raw": <count string or null>, "Called": <count in Variants_called>}`. |
| `Sites_judged` | whole number | Panel sites with at least one read. 159 at most. |
| `Sites_no_reads` | list of text | Panel sites with no read. They rule nothing out. |
| `No_counts` | list of text | Always `["exon9gc"]`. |

A **site record**: `{"Site", "Raw", "Alt", "Ref", "Of", "Fit", "Called"}`. `Raw` is the caller's count string,
unchanged. `Of` is 2 at a target site and 4 at a homology site (two CYP2D6 copies plus two CYP2D7 copies).
`Fit` is three numbers: the fit of 0, 1 and 2 carrying copies. `Called` is how many times the site's name is in
`Variants_called`, or `null` when the site is in `Uncallable_target_sites`.

**Fit** is the two-sided tail probability of the alt-read count under a beta-binomial model, with the alt share
free to sit anywhere the copy count allows once up to 3 % mixed-in DNA is granted (`rule_out::tail`). It is
not the chance that a diplotype is right.

**How a pair is judged.** Alleles are the star-table rows without `exon9gc`, sorted as text. Pairs are `(a, b)`
with `a <= b` in that order. At panel site `s` the pair's copy count `k` is the number of times the site's
name stands in the two rows together. The pair's worst site is the judged site with the smallest
`Fit[k]`; on a tie the earlier site in file order. The pair fits the panel when no site is judged or that
smallest fit is at least the cut-off. It fits when it also passes the read-pair step (O1).

**How pairs become diplotypes.** A pair's diplotype key is `copy_multiset("a_b")`: main alleles, sorted. Per
key: the list of fitting pairs in walk order. The best pair of a key is the one with the highest worst fit;
on a tie the first in walk order. `Weakest_site` is the best pair's worst site.

**The call's failing pair** (when a call option is in the table but not on the list): of all table pairs with
that key, take first those that pass the read-pair step, then the highest worst fit, then walk order.

**`Same_variants`.** Fitting pairs are grouped by the sorted list of all variants of both rows. A group with
two or more different keys is shown, its names in star-number order. The groups are ordered by comparing
their lists of names as plain text, name by name. `Printed_by_caller` holds the group's diplotypes that are
options of today's call. `Chosen_by` is `null` when `Printed_by_caller` is empty or is the whole group; else
O2, checked in this order: `Resolved_by` = `fragment_phase`, `Resolved_by` = `resolver`, `Call_info` =
`pick_common_allele`, else `not_recorded`.
`Separation` is `same_variants` when the diplotype sits in a group with a non-empty `Printed_by_caller`,
else `no_single_site`.

**`Described`.** Start with the call's keys that are on the list. Add keys in `Fits` order until there are
ten in all. Then put them in `Fits` order.

**`Differs_from_call`** looks at every panel site, also one without reads: the site is listed when the
diplotype's set of copy counts and the call's set share no value. The call's set at a site is the union
over its on-list options.

**Star-number order.** A key is ordered by its sorted list of `(number, name)`, where the number is the text
after the star read as a decimal number (`*4.013` is 4.013); a name that is not a number sorts last.

**If this section and `list_model.py` disagree,** this section decides which is wrong. A change to
`list_model.py` is its own commit and says why.

**`In_words`.** Whole numbers only, so both programs can write it the same way.

- `no_list`: `No list: <reasons joined by ", ">.`
- The count sentence: `No diplotype in the table fits the read counts.` / `One diplotype fits: <d>.` /
  `<n> diplotypes fit.`
- The call sentence: `Today's call <Genotype> is on the list.` (every option on the list) /
  `Today's call <Genotype> is only partly on the list.` (some options) /
  `Today's call <Genotype> is not on the list.` (none).
- Order: count sentence, then call sentence. But when the call is **not fully** on the list the call
  sentence comes first (design page, section 6: it is said first). The two are joined by one space.
- A third sentence, only when exactly two fit, the call is on the list, exactly one described diplotype is
  not the call, and it differs from the call at exactly one site:
  ` Only <site> separates <d> from it: <alt> alt / <ref> ref.`
- With no `Genotype`, or an empty one (possible only with the scope switch off, in the controls): `Call` is
  `[]`, `Call_on_list` is false, and there is no call sentence.

## The contract, tested from day 1

These hold for every block. They are tested in two places:

- **In Rust, from Task 3 on:** the test helper `check_block` (Task 3) checks I1 to I7 on every block that any
  unit test of the new module makes, on the keys the block has at that stage.
- **By the second program:** `experiments/candidate-set/check_list.py` (Task 1) checks all of I1 to I12 and
  works the whole block out a second time. It runs on the binary's output from Task 6 Step 4 on, when the
  block has its final shape: on the simulated sample, on every block of the controls, and on all 63 real
  samples.

- **I1.** `Status` is one of the four. `no_list` has `Reason` (not empty) and no `Fits`.
- **I2.** `len(Fits)` is 0 for `none_fits`, 1 for `one_fits`, 2 or more for `several_fit`.
- **I3.** `Fits` has no repeat and is in star-number order.
- **I4.** `len(Fits) <= Pairs_fit <= Pairs_tested` and `len(Fits) <= Fit_before_caller_sites`.
- **I5.** `Call_on_list` is true exactly when `Call` is not empty and every entry has `On_list`.
- **I6.** Every `Described` diplotype is in `Fits`; `Not_described = len(Fits) - len(Described)`; every
  on-list call option is described.
- **I7.** Every `Weakest_site` is a record with `Fit[Copies] >= Cut_off`. Every `Fails_at` record has
  `Fit[Copies] < Cut_off`.
- **I8.** `Note`, `Cut_off` and `Model` hold the agreed text and numbers.
- **I9.** The block has exactly the keys of the table above, in that order. No frequency is in it (rule 7).
- **I10.** `Is_call` is true exactly for the described diplotypes that are on-list options of the call.
  `Differs_from_call` is `null` for all when no option is on the list, and for none otherwise. `Separation`
  stands only on a non-call entry whose `Differs_from_call` is `[]`.
- **I11.** Every diplotype in a `Same_variants` group is in `Fits`; `Printed_by_caller` is part of the group.
- **I12.** `Caller_sites.<site>.Called` equals the count of that site's name in the record's
  `Variants_called`.
- **Rule 8** is tested on the whole output: `cyrius-rs/tests/whole_output.rs` (Task 3) and the three-way
  comparison on 63 samples (Task 8).

## Measured starting facts

All run on 2026-12-11. Nothing here is from a real sample.

- Today's tests on `feat/candidate-set` (`cdd8c78`), `cargo test --no-fail-fast`: lib 310 passed, main 37,
  `output_provenance` 14, `rayon_global_pool` 1, `thread_budget` 1, `whole_output` 4. All pass.
- `git cherry-pick -n fe3dad3` applies cleanly on master. With it, `rule_out.rs` from `feat/rule-out` compiles
  unchanged and `cargo test --lib rule_out` gives 17 passed. (Run in a throwaway worktree, since removed.)
- Clippy on this branch before any change: 29 warning lines, none of them in a file the clippy check of
  this plan looks at (the check prints `0`).
- Panel: 159 entries, 19 of them homology. Star table: 213 rows, 6 with `exon9gc`, so 207 alleles and
  207 x 208 / 2 = 21,528 pairs.
- Every expected value in the tests below was run with the Python second program on made-up counts
  (`experiments/candidate-set/plan_numbers.py`, output kept in `plan_numbers.out`; the cases added after
  the review are pinned in `test_list_model.py`). For the Rust code these
  values are **PREDICTED** until the Rust tests run. If a Rust value differs, stop and find out why. Do not
  edit the expected value to make it pass.
- Numbers are compared with the tolerance `1e-12 + 1e-9 * |expected|` (November's rule). The absolute part
  is needed: the Python tail takes the upper tail as 1 minus the lower, so its tiny values are not exact.
  So fits far below the cut-off (like 4e-25) are display numbers, checked only to 1e-12. Everything that
  decides a list (a fit against the cut-off 0.000063) is checked to about 2 parts in 100 million.
- Even at exact read shares the list is long on the full table. A made-up `*1/*1` at depth 40 gives 56
  diplotypes; a made-up `*2/*4` gives 8. The cause: many rare alleles differ from the call at one homology
  site only, and there 0 alt reads of 40 still fits "1 of 4 copies" (fit 0.00099, cut-off 0.000063). At depth
  100 it no longer fits (0.0000026), and `*1/*1` gives one diplotype. So the display setting of ten will
  often cut the description at depth 30 to 40. Every name is still listed.

## How to read the tasks

Every test is given in full. Every edit to existing code is given in full. The arithmetic is given in full as
the Python file `experiments/candidate-set/list_model.py` (function `Model.block`), which is committed with
this plan and has been run. The body of the Rust walk is **not** written out here: Rust text that was never
compiled would be a guess. The implementer writes it to the tests, to the section "The block, field by
field", and to the Python file, which is the reference line by line.

The Rust text of the tests, of the wiring in `main.rs` and of the example program was compiled on 2026-12-11
in a throwaway worktree (since removed), with a stand-in for the two new functions (the scope check, then
`todo!()`). It compiled without an error, and the clippy check showed only the stand-in's own unused
imports. With the stand-in, the tests that need no walk were run: main 40 of 40 passed, `output_provenance`
14 of 14, `whole_output` 5 of 6 (the pinned block needs the walk). The 25 tests of the walk were compiled,
not run: their expected values are PREDICTED from the Python file. If the compiler still objects to the
wording of a test, fix the wording. Never change what a test checks, and never an expected value.

The second program shares this plan's reading of the design. It catches coding faults. It does not catch a
fault in the design. The seven tiny cases (expected lists from the design page) and the controls of Task 7
are the check on that.

## File structure

All paths from the worktree root `/home/parlar_ai/dev/cyrius-rs-candidate-set`.

| Path | New? | What it holds |
|---|---|---|
| `cyrius-rs/src/caller/rule_out.rs` | carried over | The rule: `Model`, `band`, `tail`, `panel`, `parse_count`, `scope`; and the November walk `judge`, kept as a reference. Not edited. |
| `cyrius-rs/src/caller/candidate_ranking.rs` | changed by cherry-pick | Four helpers and one field opened to the crate (`fe3dad3`). No logic change. |
| `cyrius-rs/src/caller/diplotype_list.rs` | new | The walk over all pairs and the block. One job: finished call in, JSON block out. |
| `cyrius-rs/src/caller/mod.rs` | changed | Two `pub mod` lines. |
| `cyrius-rs/src/types.rs` | changed | One field in `FeatureFlags`. |
| `cyrius-rs/src/main.rs` | changed | The flag, `diplotype_list_json` (panic guard), the insert into the record. |
| `cyrius-rs/src/caller/match_star_allele.rs` | changed | Three test literals of `FeatureFlags` get the new field. |
| `cyrius-rs/tests/output_provenance.rs` | changed | `FLAG_NAMES` 15 to 16. |
| `cyrius-rs/tests/whole_output.rs` | changed | Pinned `Flags` text; 7th case of test 4; two new tests: the block of the simulated sample, and `no_list` on a sample without a call. |
| `cyrius-rs/examples/diplotype_list_counts.rs` | new | Runs the block on a caller JSON, with switches that break the rule on purpose (for the controls). |
| `experiments/candidate-set/list_model.py` | with this plan | The block worked out a second time (Python). |
| `experiments/candidate-set/plan_numbers.py`, `plan_numbers.out` | with this plan | Where this plan's expected values come from. |
| `experiments/candidate-set/test_list_model.py` | with this plan | Pins the second program's own numbers (12 tests, run). |
| `experiments/candidate-set/check_list.py` | new | Compares a caller JSON's block with the second program; checks I1 to I12. |
| `experiments/candidate-set/controls.py`, `controls.txt` | new | The controls of Task 7 and their output. |
| `experiments/candidate-set/run_63.py`, `compare_runs.py`, `read_result.py`, `RESULT.md`, `look63.tsv` | new | The 63-sample look of Task 8. |
| `README.md` | changed | One row in the flag table. |

---

### Task 1: The checker

**Files:**
- Create: `experiments/candidate-set/check_list.py`
- Read only (committed with this plan): `experiments/candidate-set/list_model.py`,
  `experiments/candidate-set/test_list_model.py`, `experiments/candidate-set/tiny_candidates.py`

**Interfaces:**
- Consumes: `list_model.Model(repo, eps=None, rho=None, mix=None, level=None)`;
  `Model.block(rec, star=None, use_scope=True, caller_sites=True) -> dict`; `Model.panel` (list of
  `(name, homology)`); `Model.star` (allele -> list of variants); `list_model.genotype_key(text) -> tuple`;
  `list_model.order_key(key)`; `list_model.DESCRIBED_MAX`; `list_model.NOTE`.
- Produces: `check_list.py CALL.json [--no-caller-sites] [--no-scope] [--level X] [--rho X] [--mix X]`, exit
  code 0 only when it checked at least one block, every block agrees and I1 to I12 hold; 1 otherwise. One
  line per sample on stdout: `<sample>\t<Status>\tagree` or
  `<sample>\t<Status>\tDIFFERS: <first field that differs>` or `<sample>\t-\tNO BLOCK`. Also importable:
  `check_list.invariants(block, record=None) -> list[str]` (empty when all hold; I12 needs the record) and
  `check_list.compare(got, want) -> str | None` (the first field that differs).

- [ ] **Step 1: Read the tests of the model**

`experiments/candidate-set/test_list_model.py` is committed with this plan. It is shown here in full,
because the Rust tests of Tasks 3 to 6 pin the same numbers:

```python
"""Pins the numbers of list_model.py on made-up counts. Run: python3 -P -B experiments/candidate-set/test_list_model.py"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import list_model as lm  # noqa: E402

M = lm.Model(REPO)
S100, S1847, S2851, S4181 = "g.42130692G>A", "g.42128945C>T", "g.42127941G>A", "g.42126611C>G"
SITE = "g.42128071C>G"
TINY = {"*1": [], "*2": [S2851, S4181], "*4": [S100, S1847, S4181], "*10": [S100, S4181], "*65": [S100, S2851, S4181]}


def record(counts, called, genotype, **over):
    rec = {"Total_CN": 4, "CNV_group": "cn2", "Spacer_CN": 2, "CNV_consensus": "2,2,2,2,2", "Exon9_CN": 2,
           "Genotype": genotype, "Variants_called": called, "Variant_raw_count": counts,
           "Uncallable_target_sites": []}
    rec.update(over)
    return rec


def flat(depth, over):
    counts = {n: f"0,{depth}" for n, _ in M.panel}
    counts.update(over)
    return counts


def exact(pair, depth=40):
    toks = M.star[pair[0]] + M.star[pair[1]]
    counts = {}
    for name, homo in M.panel:
        k, n = toks.count(name), 4 if homo else 2
        alt = depth * k // n
        counts[name] = f"{alt},{depth - alt}"
    return counts, list(toks)


def close(got, want):
    return abs(got - want) <= 1e-12 + 1e-9 * want


def test_table_sizes():
    assert len(M.panel) == 159 and sum(1 for p in M.panel if p[1]) == 19
    assert len(M.star) == 213 and sum(1 for t in M.star.values() if "exon9gc" in t) == 6
    assert M.level == 0.01 / 159 == 6.289308176100629e-05


def test_tiny_cases_give_the_design_page_lists():
    cases = [
        ("*2/*4", 30, {S100: "15,15", S1847: "14,16", S2851: "16,14", S4181: "30,0"}, "one_fits", ["*2/*4"]),
        ("*4/*65", 28, {S100: "22,4", S1847: "14,13", S2851: "13,15", S4181: "28,0"}, "several_fit", ["*2/*4", "*4/*65"]),
        ("*4/*65", 28, {S100: "24,3", S1847: "14,13", S2851: "13,15", S4181: "28,0"}, "several_fit", ["*2/*4", "*4/*65"]),
        ("*4/*65", 196, {S100: "154,28", S1847: "98,91", S2851: "91,105", S4181: "196,0"}, "one_fits", ["*4/*65"]),
        ("*1/*4", 30, {S100: "0,30", S1847: "15,15", S2851: "0,30", S4181: "0,30"}, "none_fits", []),
        ("*1/*2", 30, {S100: "3,27", S1847: "0,30", S2851: "15,15", S4181: "14,16"}, "several_fit", ["*1/*2", "*1/*65"]),
        ("*2/*4", 370, {S100: "64,306", S1847: "185,185", S2851: "185,185", S4181: "370,0"}, "none_fits", []),
    ]
    for call, depth, over, status, fits in cases:
        b = M.block(record(flat(depth, over), [], call), star=TINY)
        assert (b["Status"], b["Fits"], b["Pairs_tested"]) == (status, fits, 15), (call, over, b["Status"], b["Fits"])


def test_c2_is_described_as_the_design_page_sketches_it():
    over = {S100: "22,4", S1847: "14,13", S2851: "13,15", S4181: "28,0"}
    b = M.block(record(flat(28, over), [], "*4/*65"), star=TINY)
    other, call = b["Described"]
    assert (other["Diplotype"], other["Is_call"], call["Diplotype"], call["Is_call"]) == ("*2/*4", False, "*4/*65", True)
    w = other["Weakest_site"]
    assert (w["Site"], w["Alt"], w["Ref"], w["Of"], w["Copies"]) == (S100, 22, 4, 2, 1)
    assert close(w["Fit"][1], 0.007938417663664321) and close(call["Weakest_site"]["Fit"][2], 0.059974315540111046)
    d = other["Differs_from_call"]
    assert len(d) == 1 and (d[0]["Site"], d[0]["Copies"], d[0]["Copies_call"]) == (S100, [1], [2])
    assert call["Differs_from_call"] == []
    assert b["In_words"] == ("2 diplotypes fit. Today's call *4/*65 is on the list. "
                             "Only g.42130692G>A separates *2/*4 from it: 22 alt / 4 ref.")


def test_none_fits_shows_where_the_call_fails_and_suggests_nothing():
    over = {S100: "0,30", S1847: "15,15", S2851: "0,30", S4181: "0,30"}
    b = M.block(record(flat(30, over), [], "*1/*4"), star=TINY)
    assert b["Status"] == "none_fits" and b["Call_on_list"] is False and "Closest" not in b
    entry = b["Call"][0]
    assert (entry["In_table"], entry["On_list"]) == (True, False)
    assert [(r["Site"], r["Alt"], r["Ref"], r["Copies"]) for r in entry["Fails_at"]] == [(S4181, 0, 30, 1), (S100, 0, 30, 1)]
    assert b["In_words"] == "Today's call *1/*4 is not on the list. No diplotype in the table fits the read counts."
    assert b["Note"] == lm.NOTE == ("exploratory; reads lost in mapping are not in the model; this is not a PASS; "
                                    "a fit is not the chance that a diplotype is right; the order of the list means nothing")


def test_full_table_exact_pair_and_the_fixture_site():
    c, toks = exact(("*2", "*4"))
    b = M.block(record(c, toks, "*2/*4"))
    assert (b["Status"], b["Pairs_tested"], b["Pairs_fit"], b["Fit_before_caller_sites"]) == ("several_fit", 21528, 10, 9)
    assert b["Fits"] == ["*2/*4", "*4/*11", "*4/*31", "*4/*55", "*4/*85", "*4/*98", "*4/*125", "*4/*128"]
    assert b["Call_on_list"] is True and c[SITE] == "0,40"
    for count, kwargs in (("40,0", {"level": 0.0}), ("14,26", {"rho": 0.03})):
        c2 = dict(c, **{SITE: count})
        bad = M.block(record(c2, toks, "*2/*4"))
        assert bad["Status"] == "none_fits"
        assert [r["Site"] for r in bad["Call"][0]["Fails_at"]] == [SITE]
        assert lm.Model(REPO, **kwargs).block(record(c2, toks, "*2/*4"))["Call"][0]["On_list"] is True
    c2 = dict(c, **{SITE: "21,79"})
    assert M.block(record(c2, toks, "*2/*4"))["Call_on_list"] is True
    assert lm.Model(REPO, mix=0.0).block(record(c2, toks, "*2/*4"))["Call"][0]["On_list"] is False


def test_the_read_pair_step():
    c, toks = exact(("*1", "*27"))
    assert toks == ["g.42126938C>T"]
    once = M.block(record(c, toks, "*1/*27"))
    never = M.block(record(c, [], "*1/*1"))
    off = M.block(record(c, [], "*1/*1"), caller_sites=False)
    assert (len(once["Fits"]), once["Fits"][0], once["Fit_before_caller_sites"], once["Not_described"]) == (11, "*1/*27", 95, 1)
    assert (len(never["Fits"]), never["Fits"][0], never["Not_described"]) == (56, "*1/*1", 46)
    assert (len(off["Fits"]), off["Not_described"]) == (95, 85)
    bad = M.block(record(c, [], "*1/*27"))
    assert bad["Call_on_list"] is False
    assert bad["Call"][0]["Fails_at"] == []
    assert [(r["Site"], r["Copies"], r["Called"]) for r in bad["Call"][0]["Fails_at_caller_sites"]] == [("g.42126938C>T", 1, 0)]


def test_same_variants_split_differently():
    c, toks = exact(("*1", "*32"))
    b = M.block(record(c, toks, "*1/*32"))
    assert (len(b["Fits"]), b["Fit_before_caller_sites"], b["Not_described"], len(b["Described"])) == (14, 51, 4, 10)
    assert b["Fits"][:3] == ["*1/*32", "*27/*41", "*27/*138"] and b["Fits"][-1] == "*119/*162"
    assert b["Same_variants"] == [{"Diplotypes": ["*1/*32", "*27/*41", "*119/*162"],
                                   "Printed_by_caller": ["*1/*32"], "Chosen_by": "not_recorded"}]
    by_name = {d["Diplotype"]: d for d in b["Described"]}
    assert by_name["*27/*41"]["Differs_from_call"] == [] and by_name["*27/*41"]["Separation"] == "same_variants"
    assert [r["Site"] for r in by_name["*27/*138"]["Differs_from_call"]] == ["g.42126647C>T"]
    for extra, want in (({"Resolved_by": "fragment_phase"}, "read_backed_phasing"), ({"Resolved_by": "resolver"}, "resolver"),
                        ({"Call_info": "pick_common_allele"}, "rare_allele_rule")):
        assert M.block(record(c, toks, "*1/*32", **extra))["Same_variants"][0]["Chosen_by"] == want
    both = M.block(record(c, toks, "*1/*32;*27/*41"))
    assert both["Call_on_list"] is True and both["Same_variants"][0]["Printed_by_caller"] == ["*1/*32", "*27/*41"]


def test_scope_and_unreadable_counts():
    c, toks = exact(("*1", "*2"))
    assert M.block(record(c, toks, "*1/*2x2", Total_CN=5, CNV_group="cn3"))["Reason"] == ["total_cn", "cnv_group"]
    assert M.block(record(c, toks + ["exon9gc"], "*1/*4.013"))["Reason"] == ["exon9gc_called"]
    none = record(None, None, None, Total_CN=None, CNV_group=None, Spacer_CN=None, CNV_consensus=None, Exon9_CN=None)
    assert M.block(none)["Reason"] == ["total_cn", "cnv_group", "spacer_cn", "consensus_missing", "genotype",
                                       "variants_called_missing", "no_counts"]
    b = M.block(record(dict(c, **{SITE: "many"}), toks, "*1/*2"))
    assert (b["Status"], b["Reason"], b["In_words"]) == ("no_list", [f"counts_unreadable: {SITE}"],
                                                         f"No list: counts_unreadable: {SITE}.")
    half = M.block(record({n: "20,20" for n, _ in M.panel}, [], "*1/*2"))
    assert half["Status"] == "none_fits" and len(half["Call"][0]["Fails_at"]) == 157


def test_a_variant_on_both_copies_needs_the_callers_count_of_two():
    c, toks = exact(("*27", "*27"))
    assert toks == ["g.42126938C>T", "g.42126938C>T"]
    twice = M.block(record(c, toks, "*27/*27"))
    assert (twice["Fits"], twice["Call_on_list"], twice["Pairs_fit"], twice["Fit_before_caller_sites"]) == (["*27/*27"], True, 1, 95)
    off = M.block(record(c, toks, "*27/*27"), caller_sites=False)
    assert (len(off["Fits"]), "*27/*27" in off["Fits"]) == (95, True)
    once = M.block(record(c, toks[:1], "*27/*27"))
    assert (len(once["Fits"]), once["Fits"][0], once["Call_on_list"], "*27/*27" in once["Fits"]) == (11, "*1/*27", False, False)
    assert once["Call"][0]["Fails_at"] == []
    assert once["Call"][0]["Fails_at_caller_sites"] == [{"Site": "g.42126938C>T", "Raw": None, "Copies": 2, "Called": 1}]
    assert once["In_words"] == "Today's call *27/*27 is not on the list. 11 diplotypes fit."


def test_a_call_partly_on_the_list():
    c, toks = exact(("*2", "*4"))
    b = M.block(record(c, toks, "*2/*4;*1/*1"))
    assert b["Call_on_list"] is False and b["Same_variants"] == []
    assert [(e["Diplotype"], e["In_table"], e["On_list"]) for e in b["Call"]] == [("*2/*4", True, True), ("*1/*1", True, False)]
    assert b["In_words"] == "Today's call *2/*4;*1/*1 is only partly on the list. 8 diplotypes fit."
    assert (b["Described"][0]["Diplotype"], b["Described"][0]["Is_call"], b["Described"][0]["Differs_from_call"]) == ("*2/*4", True, [])
    assert [r["Site"] for r in b["Described"][1]["Differs_from_call"]] == ["g.42129910C>G"]
    assert len(b["Call"][1]["Fails_at"]) == 7 and b["Call"][1]["Fails_at_caller_sites"] == []


def test_no_read_at_any_site_gives_no_list():
    none = {n: "0,0" for n, _ in M.panel}
    b = M.block(record(none, [], "*1/*1"))
    assert (b["Status"], b["Reason"], b["In_words"]) == ("no_list", ["no_reads"], "No list: no_reads.")
    one = dict(none, **{S100: "0,40"})
    on = M.block(record(one, [], "*1/*1"))
    assert (on["Status"], len(on["Fits"]), on["Pairs_fit"], on["Sites_judged"], len(on["Sites_no_reads"])) == ("several_fit", 9870, 12561, 1, 158)
    assert on["Described"][0]["Weakest_site"]["Site"] == S100
    off = M.block(record(one, [], "*1/*1"), caller_sites=False)
    assert (len(off["Fits"]), off["Pairs_fit"]) == (10878, 13695)


def test_depth_decides_how_long_the_list_is():
    assert len(M.block(record(flat(40, {}), [], "*1/*1"))["Fits"]) == 56
    assert M.block(record(flat(100, {}), [], "*1/*1"))["Fits"] == ["*1/*1"]


if __name__ == "__main__":
    tests = [(n, f) for n, f in sorted(globals().items()) if n.startswith("test_") and callable(f)]
    for name, f in tests:
        f()
        print("ok", name)
    print(len(tests), "tests passed")
```

- [ ] **Step 2: Run it**

Run: `cd /home/parlar_ai/dev/cyrius-rs-candidate-set && python3 -P -B experiments/candidate-set/test_list_model.py`
Expected: twelve `ok` lines, then `12 tests passed` (about half a minute; it passed on 2026-12-11). If a test
fails, the model and this plan disagree: stop and report. Do not edit an expected value.

- [ ] **Step 3: Write the checker**

Create `experiments/candidate-set/check_list.py`. It must do exactly this:

1. Read `CALL.json` as `{sample: record}`. If the top level has the key `Total_CN`, treat it as one record
   with the sample name `sample`.
2. For each record: if it has no key `Diplotype_list`, print the `NO BLOCK` line; that fails the run. Else
   build `want = Model(repo, eps, rho, mix, level).block(record, use_scope=not no_scope,
   caller_sites=not no_caller_sites)` and take `got = record["Diplotype_list"]`.
3. `invariants(got, record)`: check I1 to I12 of this plan. I9 checks the keys and their order, at the top
   and inside every entry (`Described`, `Call`, `Same_variants`, `Caller_sites`, `Model`, the site records).
   The top keys of a full block:
   `Status, Note, In_words, Shape, Cut_off, Model, Pairs_tested, Pairs_fit, Fit_before_caller_sites, Fits,
   Call_on_list, Call, Described, Not_described, Phenotype_of_listed, Same_variants, Caller_sites,
   Sites_judged, Sites_no_reads, No_counts`. For `no_list`: `Status, Note, In_words, Reason`. I3 uses
   `lm.order_key(lm.genotype_key(name))`. I8 uses `lm.NOTE`, `0.01 / 159` and the three numbers
   `0.0004, 0.023, 0.03` unless an option changed them. I12 is left out when no record is given.
4. `compare(got, want)`: walk both values together. Objects: over the union of the keys of both (the order
   of keys is I9's job, not this one's); a key in only one of them is a difference. Lists: a different
   length is a difference. Numbers: equal when `abs(got - want) <= 1e-12 + 1e-9 * abs(want)`. Everything
   else: equal by `==`. Three keys of `got` are left out of the walk, because the second program does not
   work them out: `Phenotype_of_listed` at the top, `Activity_score` and `Predicted_phenotype` in each
   `Described` entry; check only that the first is one of `n/a`, `same_effect`, `different_effect`,
   `unknown_effect` and that the other two are text. Return the path of the first field that differs, like
   `Described[1].Weakest_site.Fit[1]`, or `None`.
5. Print one line per sample as in "Produces". Exit 1 if any line says `DIFFERS` or `NO BLOCK`, if any
   invariant fails (print each failed invariant as `<sample>\tINVARIANT\t<text>`), or if no block was
   checked at all. Exit 0 otherwise. No rule forgives a difference near the cut-off: a difference is a
   difference, and its cause is looked up by hand.

- [ ] **Step 4: Prove the checker can fail**

Run:

```bash
cd /home/parlar_ai/dev/cyrius-rs-candidate-set && python3 -P -B - <<'EOF'
import json, os, sys
sys.path.insert(0, "experiments/candidate-set")
import list_model as lm, check_list
import test_list_model as t
def caller_shape(b):
    """The model's block with the three phenotype keys put where the caller puts them (made-up values)."""
    out = {}
    for k, v in b.items():
        out[k] = v
        if k == "Not_described":
            out["Phenotype_of_listed"] = "n/a"
    out["Described"] = [{"Diplotype": d["Diplotype"], "Is_call": d["Is_call"], "Activity_score": "1.0",
                         "Predicted_phenotype": "x", **{k: v for k, v in d.items() if k not in ("Diplotype", "Is_call")}}
                        for d in b["Described"]]
    return out
c, toks = t.exact(("*2", "*4"))
rec = t.record(c, toks, "*2/*4")
want = t.M.block(rec)
good = caller_shape(want)
print("good block:", check_list.invariants(good, rec), check_list.compare(good, want))
bad = json.loads(json.dumps(good)); bad["Fits"].pop()
print("one name dropped:", check_list.invariants(bad, rec)[:1], check_list.compare(bad, want))
bad = json.loads(json.dumps(good)); w = bad["Described"][0]["Weakest_site"]; w["Fit"][w["Copies"]] *= 0.999
print("the fit of the kept copy count changed:", check_list.compare(bad, want))
bad = json.loads(json.dumps(good)); bad["Frequency"] = 0.1
print("one key added:", check_list.invariants(bad, rec)[:1])
bad = json.loads(json.dumps(good)); bad["Caller_sites"]["g.42126938C>T"]["Extra"] = 1
print("one key added deep inside:", check_list.invariants(bad, rec)[:1], check_list.compare(bad, want))
bad = json.loads(json.dumps(good)); bad["Described"][1]["Is_call"] = True
print("a wrong Is_call:", check_list.invariants(bad, rec)[:1])
bad = json.loads(json.dumps(good)); bad["Caller_sites"]["g.42126938C>T"]["Called"] += 1
print("a wrong Called:", check_list.invariants(bad, rec)[:1])
EOF
```

Expected: the first line shows `[] None`. Each of the six other lines shows a failed invariant or a named
field, not `[] None`. A checker that passes a tampered block is not a checker: fix it before going on.

Then the whole program on two files that hold no block (made-up records only):

```bash
cd /home/parlar_ai/dev/cyrius-rs-candidate-set && T=$(mktemp -d) && python3 -P -B - "$T" <<'EOF'
import json, sys
sys.path.insert(0, "experiments/candidate-set")
import test_list_model as t
c, toks = t.exact(("*2", "*4"))
json.dump({"s": t.record(c, toks, "*2/*4")}, open(sys.argv[1] + "/no_block.json", "w"))
json.dump({}, open(sys.argv[1] + "/empty.json", "w"))
EOF
python3 -P -B experiments/candidate-set/check_list.py "$T/no_block.json"; echo "exit $?"
python3 -P -B experiments/candidate-set/check_list.py "$T/empty.json"; echo "exit $?"
```

Expected: a line with `s`, `-` and `NO BLOCK`, then `exit 1`; then `exit 1` for the file with no record.

- [ ] **Step 5: Commit**

```bash
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set add experiments/candidate-set/check_list.py
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set commit -m "code: diplotype list — the checker that works the block out a second time

Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
```

---

### Task 2: Carry the rule over

**Files:**
- Modify (by cherry-pick): `cyrius-rs/src/caller/candidate_ranking.rs`
- Create (from branch `feat/rule-out`): `cyrius-rs/src/caller/rule_out.rs`
- Modify: `cyrius-rs/src/caller/mod.rs`

**Interfaces:**
- Produces, all in `cyrius_rs::caller::rule_out`:
  `pub struct Model { pub eps: f64, pub rho: f64, pub mix: f64, pub level: f64 }`, `Model::AGREED`;
  `pub fn tail(m: &Model, alt: u32, ref_: u32, k: u32, n: u32) -> f64`;
  `pub fn panel(target: &str, homology: &str) -> Vec<(String, i64, bool)>` (name, position, homology);
  `pub fn parse_count(s: &str) -> Option<(u32, u32)>` (alt, ref);
  `pub fn scope(view: &CallView, variants_called: Option<&[String]>) -> Vec<String>`;
  `pub fn judge(m: &Model, raw_count: &IndexMap<String, String>, dstar: &HashMap<String, String>, call: Option<&str>) -> serde_json::Value`
  (the November walk; its block has `Left`, `Candidates`, `Candidates_left`).

- [ ] **Step 1: Cherry-pick the visibility commit**

```bash
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set cherry-pick fe3dad3
```

Expected: one new commit, `refactor: open four ranking helpers to the crate for the rule-out rule`,
1 file changed, 5 insertions, 5 deletions.

- [ ] **Step 2: Take the rule file, unchanged**

```bash
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set checkout feat/rule-out -- cyrius-rs/src/caller/rule_out.rs
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set diff --stat feat/rule-out -- cyrius-rs/src/caller/rule_out.rs
```

Expected: the second command prints nothing (the file is the same as on `feat/rule-out`).

- [ ] **Step 3: Name the module**

In `cyrius-rs/src/caller/mod.rs`, after the line `pub mod resolver;`, add:

```rust
pub mod rule_out;
```

- [ ] **Step 4: Run its tests**

Run: `cd /home/parlar_ai/dev/cyrius-rs-candidate-set/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --lib rule_out`
Expected: `test result: ok. 17 passed; 0 failed`.

Run the clippy check: `env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo clippy --all-targets --locked 2>&1 | grep -E "^ *--> " | grep -cE "diplotype_list|rule_out|whole_output|src/main\.rs"`
Expected: `0`.

- [ ] **Step 5: Commit**

```bash
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set add cyrius-rs/src/caller/rule_out.rs cyrius-rs/src/caller/mod.rs
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set commit -m "code: diplotype list — carry the rule file over from feat/rule-out, unchanged

Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
```

---

### Task 3: The flag and a crude block, end to end

The real job runs end to end here, crudely: the walk, the names that fit, nothing else. The read-pair step
and the descriptions come in Tasks 4 to 6. Rule 8 is under test from this task on.

**Files:**
- Create: `cyrius-rs/src/caller/diplotype_list.rs`
- Modify: `cyrius-rs/src/caller/mod.rs`, `cyrius-rs/src/types.rs:541-543`, `cyrius-rs/src/main.rs` (flag at
  line 160, `feature_flags` at 164-184, new function after `evidence_json`, insert at 1829-1835, tests at
  2573-2609), `cyrius-rs/src/caller/match_star_allele.rs:1190,1232,1732`,
  `cyrius-rs/tests/output_provenance.rs:114-130`, `cyrius-rs/tests/whole_output.rs:146-151,672-679`,
  `README.md:281`

**Interfaces:**
- Consumes: `rule_out::{Model, tail, panel, parse_count, scope}` (Task 2);
  `candidate_ranking::copy_multiset(label: &str) -> Vec<String>`; `evidence::CallView`;
  `phenotype::sort_diplotypes(genotype: &str) -> String`.
- Produces, in `cyrius_rs::caller::diplotype_list`:

```rust
pub const NOTE: &str = "exploratory; reads lost in mapping are not in the model; this is not a PASS; a fit is not the chance that a diplotype is right; the order of the list means nothing";
pub const CALLER_SITES: [&str; 3] = ["g.42126938C>T", "g.42127526C>T", "g.42127556T>C"];
pub const NO_COUNTS: [&str; 1] = ["exon9gc"];
pub const DESCRIBED_MAX: usize = 10;

/// What the block reads from a finished call. Nothing here is changed.
pub struct CallFacts<'a> {
    pub view: CallView<'a>,                                 // `genotype` is the JSON `Genotype` (sorted)
    pub variants_called: Option<&'a [String]>,
    pub raw_count: Option<&'a IndexMap<String, String>>,    // `Variant_raw_count`
    pub uncallable: Option<&'a [String]>,                   // `Uncallable_target_sites`
    pub resolved_by: Option<&'a str>,
    pub call_info: Option<&'a str>,
}

/// The data tables the block reads.
pub struct Tables<'a> {
    pub dstar: &'a HashMap<String, String>,                 // allele -> its variants joined by '_'; "NA" for none
    pub functionality: &'a HashMap<String, HaplotypeFunctionality>,
}

/// Switches for the controls. The caller always uses `Settings::AGREED`.
pub struct Settings {
    pub model: Model,
    pub use_scope: bool,
    pub caller_sites: bool,                                 // read from Task 4 on
}
impl Settings {
    pub const AGREED: Settings = Settings { model: Model::AGREED, use_scope: true, caller_sites: true };
}

pub fn no_list(reasons: Vec<String>) -> serde_json::Value;
pub fn block(facts: &CallFacts, tables: &Tables, settings: &Settings) -> serde_json::Value;
```

  After this task `block` returns, for a call in scope, the keys `Status, Note, Shape, Cut_off, Model,
  Pairs_tested, Pairs_fit, Fits, Sites_judged, Sites_no_reads, No_counts`; and `no_list` returns
  `Status, Note, Reason`. Later tasks add keys; Task 6 fixes the final order.

- [ ] **Step 1: Add the flag everywhere a flag is listed**

`cyrius-rs/src/types.rs`, in `FeatureFlags`, after the `zone_filter` field:

```rust
    /// Add a `Diplotype_list` block to the JSON: every diplotype that still fits the read counts (output only)
    pub diplotype_list: bool,
```

`cyrius-rs/src/main.rs`, in `Cli`, after the `zone_filter` field:

```rust

    #[arg(long = "diplotype-list", help = "[JSON BLOCK ONLY] Add a Diplotype_list block to the JSON: on a plain two-copy call, every diplotype that still fits the read counts, each compared with the call (exploratory; output only; changes no call and no Filter)")]
    diplotype_list: bool,
```

`cyrius-rs/src/main.rs`, in `feature_flags`, after `zone_filter: cli.zone_filter,`:

```rust
        diplotype_list: cli.diplotype_list,
```

`cyrius-rs/src/main.rs`, in `FLAG_CLASSES`, replace the `[JSON BLOCK ONLY]` line with:

```rust
        ("[JSON BLOCK ONLY] ", &["kmer-validation", "candidate-ranking", "evidence-table", "diplotype-list"]),
```

and in the test below it replace `assert_eq!(seen, 17);` with `assert_eq!(seen, 18);`.

`cyrius-rs/src/caller/match_star_allele.rs`, three places (lines 1190, 1232, 1732): replace
`zone_filter: false,` with `zone_filter: false, diplotype_list: false,`.

`cyrius-rs/tests/output_provenance.rs`: replace `const FLAG_NAMES: [&str; 15] = [` with
`const FLAG_NAMES: [&str; 16] = [`, and after the line `    "zone_filter",` add `    "diplotype_list",`.

`cyrius-rs/tests/whole_output.rs`, in `RECORD`, the last line of `Flags`: replace

```rust
        r#""candidate_ranking":false,"evidence_table":false,"zone_filter":false}"#,
```

with

```rust
        r#""candidate_ranking":false,"evidence_table":false,"zone_filter":false,"diplotype_list":false}"#,
```

`README.md`, after the `--evidence-table` row of the flag table (line 281), add one row:

```markdown
| `--diplotype-list` | Adds `Diplotype_list`: on a plain two-copy call, every diplotype that still fits the read counts, each compared with the call (exploratory; output only; changes no call and no Filter). See the [design page](docs/design/2026-12-10-candidate-set.md). |
```

- [ ] **Step 2: Write the failing tests**

In `cyrius-rs/src/main.rs`, in the test module, after `zone_filter_flag_parses_and_is_reported`:

```rust
    #[test]
    fn diplotype_list_flag_parses_and_is_reported() {
        assert!(!feature_flags(&parse(&[]).unwrap()).diplotype_list);
        let f = feature_flags(&parse(&["--diplotype-list"]).unwrap());
        assert!(f.diplotype_list);
        assert!(!f.evidence_table && !f.zone_filter && !f.candidate_ranking, "--diplotype-list sets no other flag");
        assert_eq!(feature_flags_json(&f)["diplotype_list"], serde_json::json!(true));
        assert_eq!(feature_flags_json(&feature_flags(&parse(&[]).unwrap()))["diplotype_list"], serde_json::json!(false));
    }
```

In `cyrius-rs/tests/whole_output.rs`, in test 4 (`log_only_and_json_block_flags_change_no_output_but_their_own`),
replace `let cases: [(&str, &str, Option<&str>); 6] = [` with
`let cases: [(&str, &str, Option<&str>); 7] = [` and add as the last case:

```rust
        ("--diplotype-list", "diplotype_list", Some("Diplotype_list")),
```

In `cyrius-rs/tests/whole_output.rs`, at the end of the file:

```rust
/// Equal JSON values: same keys in the same order, numbers within 1e-12 + 1e-9 * |want|.
fn same(got: &serde_json::Value, want: &serde_json::Value) -> bool {
    use serde_json::Value::{Array, Number, Object};
    match (got, want) {
        (Number(a), Number(b)) => {
            let (a, b) = (a.as_f64().unwrap(), b.as_f64().unwrap());
            (a - b).abs() <= 1e-12 + 1e-9 * b.abs()
        }
        (Array(a), Array(b)) => a.len() == b.len() && a.iter().zip(b).all(|(x, y)| same(x, y)),
        (Object(a), Object(b)) => {
            a.len() == b.len() && a.iter().zip(b).all(|((ka, va), (kb, vb))| ka == kb && same(va, vb))
        }
        _ => got == want,
    }
}

/// The diplotype list of the simulated sample: the whole block, pinned. The expected text is what the second
/// program (`experiments/candidate-set/list_model.py`) gives for the pinned record above.
#[test]
fn the_diplotype_list_of_the_simulated_sample_is_the_pinned_block() {
    let dir = std::env::temp_dir().join(format!("cyrius_whole_output_list_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("make the work folder");
    let _work = WorkFolder(dir.clone());
    let bam = make_bam(&dir, Kind::Good);
    let run = run_binary(&bam, &dir.join("out_list"), &["--diplotype-list"]);
    assert!(run.success, "exit status; the caller's log ends:\n{}", run.log_tail);
    let rec = record(&run);
    let want: serde_json::Value = serde_json::from_str(DIPLOTYPE_LIST).expect("the pinned block is JSON");
    assert!(same(&rec["Diplotype_list"], &want), "got {}\nwant {}", rec["Diplotype_list"], want);
    // The key sits after Evidence (absent here) and before the trust keys, which stay last.
    let all = keys(&rec);
    let at = all.iter().position(|k| *k == "Diplotype_list").expect("the key is in the record");
    assert_eq!(&all[at..], ["Diplotype_list", "No_call", "Repair", "CN_evidence", "Structure_vote"]);
}

/// A sample without a call (no `chr22` in the header), with the flag: the block says `no_list`, and nothing
/// else in the output changes.
#[test]
fn the_diplotype_list_of_a_sample_without_a_call_is_no_list() {
    let dir = std::env::temp_dir().join(format!("cyrius_whole_output_list_no_call_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("make the work folder");
    let _work = WorkFolder(dir.clone());
    let bam = make_bam(&dir, Kind::NoChr22);
    let plain = run_binary(&bam, &dir.join("out_plain"), &[]);
    let run = run_binary(&bam, &dir.join("out_list"), &["--diplotype-list"]);
    assert!(plain.success && run.success, "exit status; the caller's log ends:\n{}", run.log_tail);
    assert_eq!(run.tsv, plain.tsv, "the TSV");
    let mut with = record(&run);
    let without = record(&plain);
    {
        let all = keys(&with);
        let at = all.iter().position(|k| *k == "Diplotype_list").expect("the key is in the record");
        assert_eq!(&all[at..], ["Diplotype_list", "No_call", "Repair", "CN_evidence", "Structure_vote"]);
    }
    let block = with.as_object_mut().unwrap().remove("Diplotype_list").expect("the key is in the record");
    assert_eq!(block["Status"], "no_list");
    let reasons: Vec<&str> = block["Reason"].as_array().unwrap().iter().map(|r| r.as_str().unwrap()).collect();
    assert!(reasons.contains(&"total_cn") && reasons.contains(&"genotype"), "the reasons are {reasons:?}");
    assert_eq!(with["Flags"]["diplotype_list"], serde_json::json!(true));
    with["Flags"]["diplotype_list"] = serde_json::json!(false);
    assert_eq!(with, without, "the record apart from Flags.diplotype_list and the block");
}

const DIPLOTYPE_LIST: &str = r#"{
 "Status": "several_fit",
 "Note": "exploratory; reads lost in mapping are not in the model; this is not a PASS; a fit is not the chance that a diplotype is right; the order of the list means nothing",
 "Shape": "two_copies",
 "Cut_off": 6.289308176100629e-05,
 "Model": {"Misread": 0.0004, "Spread": 0.023, "Mixed_in_max": 0.03},
 "Pairs_tested": 21528,
 "Pairs_fit": 10,
 "Fits": ["*1/*1", "*1/*27", "*1/*127", "*1/*139", "*27/*27", "*27/*127", "*27/*139", "*127/*127", "*127/*139", "*139/*139"],
 "Sites_judged": 159,
 "Sites_no_reads": [],
 "No_counts": ["exon9gc"]
}"#;
```

(The order of the four trust keys is the order of the inserts in `insert_trust_keys`, `main.rs` line 546.)

Create `cyrius-rs/src/caller/diplotype_list.rs` with the items of "Produces" (bodies `todo!()` for `no_list`
and `block`) and this test module. Add `pub mod diplotype_list;` to `cyrius-rs/src/caller/mod.rs` after
`pub mod count_model;`.

```rust
#[cfg(test)]
mod tests {
    use super::*;
    use crate::caller::construct_star_table::get_hap_table;
    use crate::caller::rule_out::judge;
    use crate::phenotype::load_haplotype_functionality;

    const S100: &str = "g.42130692G>A";
    const S1847: &str = "g.42128945C>T";
    const S2851: &str = "g.42127941G>A";
    const S4181: &str = "g.42126611C>G";
    /// A target site that no row of `*1`, `*2`, `*4`, `*27`, `*32` carries (November's fixture site).
    const SITE: &str = "g.42128071C>G";
    /// One made-up case: today's call, the depth, the counts at the four sites, the status, the names that fit.
    type TinyCase = (&'static str, u32, [(&'static str, &'static str); 4], &'static str, &'static [&'static str]);

    fn full_table() -> HashMap<String, String> {
        get_hap_table(crate::data::STAR_TABLE, &[]).dstar
    }

    /// The five-row cut of the design page (section 3), with the real names of its four sites.
    fn tiny_table() -> HashMap<String, String> {
        [
            ("*1", "NA".to_string()),
            ("*2", format!("{S2851}_{S4181}")),
            ("*4", format!("{S100}_{S1847}_{S4181}")),
            ("*10", format!("{S100}_{S4181}")),
            ("*65", format!("{S100}_{S2851}_{S4181}")),
        ]
        .into_iter()
        .map(|(a, k)| (a.to_string(), k))
        .collect()
    }

    fn function_table() -> HashMap<String, HaplotypeFunctionality> {
        load_haplotype_functionality(crate::data::HAPLOTYPE_FUNC)
    }

    fn panel_names() -> Vec<(String, bool)> {
        panel(crate::data::TARGET_VARIANT, crate::data::TARGET_VARIANT_HOMO).into_iter().map(|(n, _, h)| (n, h)).collect()
    }

    /// `depth` ref reads and no alt read at every panel entry, then the given entries replaced.
    fn flat(depth: u32, over: &[(&str, &str)]) -> IndexMap<String, String> {
        let mut m: IndexMap<String, String> = panel_names().into_iter().map(|(n, _)| (n, format!("0,{depth}"))).collect();
        for (site, count) in over {
            m.insert(site.to_string(), count.to_string());
        }
        m
    }

    /// Counts at the exact share of one table pair, `depth` reads at every panel entry; and the pair's variants.
    fn exact(table: &HashMap<String, String>, a: &str, b: &str, depth: u32) -> (IndexMap<String, String>, Vec<String>) {
        let tokens: Vec<String> = [a, b]
            .iter()
            .flat_map(|x| table[*x].split('_').filter(|t| !t.is_empty() && *t != "NA").map(str::to_string).collect::<Vec<_>>())
            .collect();
        let counts = panel_names()
            .into_iter()
            .map(|(name, homology)| {
                let k = tokens.iter().filter(|t| **t == name).count() as u32;
                let alt = depth * k / if homology { 4 } else { 2 };
                (name, format!("{},{}", alt, depth - alt))
            })
            .collect();
        (counts, tokens)
    }

    fn plain_view(genotype: &str) -> CallView<'_> {
        CallView {
            total_cn: Some(4),
            cnv_group: Some("cn2"),
            spacer_cn: Some(2),
            cnv_consensus: Some("2,2,2,2,2"),
            exon9_cn: Some(2),
            genotype: Some(genotype),
            total_cn_raw: Some(4.0),
        }
    }

    fn facts<'a>(genotype: &'a str, called: &'a [String], raw: &'a IndexMap<String, String>) -> CallFacts<'a> {
        CallFacts {
            view: plain_view(genotype),
            variants_called: Some(called),
            raw_count: Some(raw),
            uncallable: None,
            resolved_by: None,
            call_info: None,
        }
    }

    /// The block with the agreed settings.
    fn run(table: &HashMap<String, String>, f: &CallFacts) -> serde_json::Value {
        run_with(table, f, &Settings::AGREED)
    }

    /// Every block a test of this module makes goes through `check_block`.
    fn run_with(table: &HashMap<String, String>, f: &CallFacts, s: &Settings) -> serde_json::Value {
        let b = block(f, &Tables { dstar: table, functionality: &function_table() }, s);
        check_block(&b);
        b
    }

    fn names(v: &serde_json::Value) -> Vec<String> {
        v.as_array().unwrap().iter().map(|x| x.as_str().unwrap().to_string()).collect()
    }

    /// The contract, I1 to I7 of the plan, on the keys the block has at this stage of the build.
    fn check_block(b: &serde_json::Value) {
        let yes = serde_json::json!(true);
        let status = b["Status"].as_str().expect("I1: Status is text");
        if status == "no_list" {
            assert!(!b["Reason"].as_array().expect("I1: no_list has Reason").is_empty(), "I1: Reason is empty");
            assert!(b.get("Fits").is_none(), "I1: no_list has Fits");
            return;
        }
        let fits = names(&b["Fits"]);
        match status {
            "none_fits" => assert_eq!(fits.len(), 0, "I2"),
            "one_fits" => assert_eq!(fits.len(), 1, "I2"),
            "several_fit" => assert!(fits.len() >= 2, "I2"),
            other => panic!("I1: Status is {other}"),
        }
        // I3: star-number order. A strict order also means no repeat.
        let order = |name: &str| -> Vec<(f64, String)> {
            let mut key: Vec<(f64, String)> =
                name.split('/').map(|a| (a[1..].parse().unwrap_or(f64::INFINITY), a.to_string())).collect();
            key.sort_by(|x, y| x.partial_cmp(y).expect("no NaN"));
            key
        };
        for two in fits.windows(2) {
            assert!(order(&two[0]) < order(&two[1]), "I3: {} stands before {}", two[0], two[1]);
        }
        let n = fits.len() as u64;
        let (pairs_fit, pairs_tested) = (b["Pairs_fit"].as_u64().unwrap(), b["Pairs_tested"].as_u64().unwrap());
        assert!(n <= pairs_fit && pairs_fit <= pairs_tested, "I4: {n} names, {pairs_fit} of {pairs_tested} pairs");
        if let Some(before) = b.get("Fit_before_caller_sites") {
            assert!(n <= before.as_u64().unwrap(), "I4: Fit_before_caller_sites");
        }
        // I5 to I7: the keys of Task 5.
        let Some(call) = b.get("Call").and_then(|c| c.as_array()) else { return };
        let all_on = !call.is_empty() && call.iter().all(|e| e["On_list"] == yes);
        assert_eq!(b["Call_on_list"], serde_json::json!(all_on), "I5");
        let cut_off = b["Cut_off"].as_f64().unwrap();
        let fit_at = |r: &serde_json::Value| r["Fit"][r["Copies"].as_u64().unwrap() as usize].as_f64().unwrap();
        let described = b["Described"].as_array().unwrap();
        assert_eq!(b["Not_described"].as_u64().unwrap() as usize, fits.len() - described.len(), "I6: Not_described");
        for d in described {
            let name = d["Diplotype"].as_str().unwrap().to_string();
            assert!(fits.contains(&name), "I6: {name} is described but is not in Fits");
            assert!(fit_at(&d["Weakest_site"]) >= cut_off, "I7: the weakest site of {name}");
        }
        for e in call {
            if e["On_list"] == yes {
                let name = sort_diplotypes(&copy_multiset(e["Diplotype"].as_str().unwrap()).join("/"));
                assert!(described.iter().any(|d| d["Diplotype"] == name.as_str()), "I6: the call option {name} is not described");
            }
            for r in e.get("Fails_at").and_then(|f| f.as_array()).into_iter().flatten() {
                assert!(fit_at(r) < cut_off, "I7: Fails_at {}", r["Site"]);
            }
        }
    }

    const PANEL_ONLY: Settings = Settings { model: Model::AGREED, use_scope: true, caller_sites: false };

    /// The seven made-up cases of the design page (section 3) give the lists the page gives for rule T.
    #[test]
    fn tiny_cases_give_the_design_page_lists() {
        let none: Vec<String> = Vec::new();
        let cases: [TinyCase; 7] = [
            ("*2/*4", 30, [(S100, "15,15"), (S1847, "14,16"), (S2851, "16,14"), (S4181, "30,0")], "one_fits", &["*2/*4"]),
            ("*4/*65", 28, [(S100, "22,4"), (S1847, "14,13"), (S2851, "13,15"), (S4181, "28,0")], "several_fit", &["*2/*4", "*4/*65"]),
            ("*4/*65", 28, [(S100, "24,3"), (S1847, "14,13"), (S2851, "13,15"), (S4181, "28,0")], "several_fit", &["*2/*4", "*4/*65"]),
            ("*4/*65", 196, [(S100, "154,28"), (S1847, "98,91"), (S2851, "91,105"), (S4181, "196,0")], "one_fits", &["*4/*65"]),
            ("*1/*4", 30, [(S100, "0,30"), (S1847, "15,15"), (S2851, "0,30"), (S4181, "0,30")], "none_fits", &[]),
            ("*1/*2", 30, [(S100, "3,27"), (S1847, "0,30"), (S2851, "15,15"), (S4181, "14,16")], "several_fit", &["*1/*2", "*1/*65"]),
            ("*2/*4", 370, [(S100, "64,306"), (S1847, "185,185"), (S2851, "185,185"), (S4181, "370,0")], "none_fits", &[]),
        ];
        for (call, depth, over, status, fits) in cases {
            let raw = flat(depth, &over);
            let b = run(&tiny_table(), &facts(call, &none, &raw));
            assert_eq!(b["Status"], status, "{call} {over:?}");
            assert_eq!(names(&b["Fits"]), fits, "{call} {over:?}");
            assert_eq!(b["Pairs_tested"], 15);
        }
    }

    /// With the read-pair step off, the new walk keeps exactly what the November walk kept.
    #[test]
    fn the_new_walk_keeps_what_the_november_walk_kept() {
        let table = full_table();
        let none: Vec<String> = Vec::new();
        let mut inputs: Vec<IndexMap<String, String>> =
            [("*2", "*4"), ("*1", "*27"), ("*1", "*32"), ("*1", "*1"), ("*10", "*41")].iter().map(|(a, b)| exact(&table, a, b, 40).0).collect();
        inputs.push(flat(100, &[]));
        inputs.push(flat(40, &[(SITE, "21,79")]));
        inputs.push(panel_names().into_iter().map(|(n, _)| (n, "20,20".to_string())).collect());
        for raw in &inputs {
            let new = run_with(&table, &facts("*1/*1", &none, raw), &PANEL_ONLY);
            let old = judge(&Model::AGREED, raw, &table, Some("*1/*1"));
            let (mut a, mut b) = (names(&new["Fits"]), names(&old["Left"]));
            a.sort();
            b.sort();
            assert_eq!(a, b);
            assert_eq!(new["Pairs_tested"], old["Candidates"]);
            assert_eq!(new["Pairs_fit"], old["Candidates_left"]);
        }
    }

    #[test]
    fn the_full_table_gives_21528_pairs_and_star_number_order() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*2", "*4", 40);
        let b = run_with(&table, &facts("*2/*4", &tokens, &raw), &PANEL_ONLY);
        assert_eq!(b["Pairs_tested"], 21528);
        assert_eq!(b["Sites_judged"], 159);
        assert_eq!(b["Note"], NOTE);
        assert_eq!(b["Shape"], "two_copies");
        assert_eq!(b["Cut_off"], serde_json::json!(0.01 / 159.0));
        assert_eq!(b["Model"], serde_json::json!({"Misread": 0.0004, "Spread": 0.023, "Mixed_in_max": 0.03}));
        assert_eq!(b["No_counts"], serde_json::json!(["exon9gc"]));
        // *4/*162 fits the panel too (`*162` is `*2` plus g.42126938C>T and one more variant): the read-pair
        // step of Task 4 removes it.
        assert_eq!(
            names(&b["Fits"]),
            ["*2/*4", "*4/*11", "*4/*31", "*4/*55", "*4/*85", "*4/*98", "*4/*125", "*4/*128", "*4/*162"]
        );
        assert_eq!(b["Pairs_fit"], 12);
    }

    #[test]
    fn a_site_without_reads_rules_nothing_out_and_is_listed() {
        let table = full_table();
        let (mut raw, tokens) = exact(&table, "*2", "*4", 40);
        raw.insert(S100.to_string(), "0,0".to_string());
        let b = run_with(&table, &facts("*2/*4", &tokens, &raw), &PANEL_ONLY);
        assert_eq!(b["Sites_judged"], 158);
        assert_eq!(names(&b["Sites_no_reads"]), [S100]);
        assert!(names(&b["Fits"]).contains(&"*2/*4".to_string()));
    }

    /// No read at any panel site: nothing could be ruled out, so there is no list (choice O12).
    #[test]
    fn no_read_at_any_site_gives_no_list() {
        let table = full_table();
        let none: Vec<String> = Vec::new();
        let raw = flat(0, &[]);
        let b = run(&table, &facts("*1/*1", &none, &raw));
        assert_eq!(b["Status"], "no_list");
        assert_eq!(names(&b["Reason"]), ["no_reads"]);
        // One site with reads is enough for a list, and it is a very long one.
        let raw = flat(0, &[(S100, "0,40")]);
        let b = run_with(&table, &facts("*1/*1", &none, &raw), &PANEL_ONLY);
        assert_eq!(b["Status"], "several_fit");
        assert_eq!(b["Fits"].as_array().unwrap().len(), 10878);
        assert_eq!(b["Pairs_fit"], 13695);
        assert_eq!(b["Sites_judged"], 1);
        assert_eq!(b["Sites_no_reads"].as_array().unwrap().len(), 158);
    }

    #[test]
    fn only_plain_two_copy_calls_get_a_list() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*2", 40);
        let mut f = facts("*1/*2x2", &tokens, &raw);
        f.view.total_cn = Some(5);
        f.view.cnv_group = Some("cn3");
        let b = run(&table, &f);
        assert_eq!(b["Status"], "no_list");
        assert_eq!(b["Note"], NOTE);
        assert_eq!(names(&b["Reason"]), ["total_cn", "cnv_group"]);
        assert!(b.get("Fits").is_none());

        let mut with_gc = tokens.clone();
        with_gc.push("exon9gc".to_string());
        assert_eq!(names(&run(&table, &facts("*1/*4.013", &with_gc, &raw))["Reason"]), ["exon9gc_called"]);

        let empty = CallFacts {
            view: CallView::default(),
            variants_called: None,
            raw_count: None,
            uncallable: None,
            resolved_by: None,
            call_info: None,
        };
        assert_eq!(
            names(&run(&table, &empty)["Reason"]),
            ["total_cn", "cnv_group", "spacer_cn", "consensus_missing", "genotype", "variants_called_missing", "no_counts"]
        );
        // With the scope switch off (controls only) the same cn3 call gets a list.
        let off = Settings { model: Model::AGREED, use_scope: false, caller_sites: false };
        assert_ne!(run_with(&table, &f, &off)["Status"], "no_list");
    }

    #[test]
    fn a_count_that_cannot_be_read_gives_no_list() {
        let table = full_table();
        let (mut raw, tokens) = exact(&table, "*1", "*2", 40);
        raw.insert(SITE.to_string(), "many".to_string());
        let b = run(&table, &facts("*1/*2", &tokens, &raw));
        assert_eq!(b["Status"], "no_list");
        assert_eq!(names(&b["Reason"]), [format!("counts_unreadable: {SITE}")]);
    }

    #[test]
    fn the_same_input_gives_the_same_bytes() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        let f = facts("*1/*32", &tokens, &raw);
        assert_eq!(run(&table, &f).to_string(), run(&table, &f).to_string());
    }
}
```

Every expected value above was run with the second program on the same made-up counts (2026-12-11).

- [ ] **Step 3: Run the tests and see them fail**

Run: `cd /home/parlar_ai/dev/cyrius-rs-candidate-set/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --no-fail-fast 2>&1 | grep -E "^test result|panicked|FAILED" | head -40`
Expected: the eight tests of `diplotype_list` fail with `not yet implemented`; the two new whole-output
tests and test 4 fail (no `Diplotype_list` key). Every other test passes: lib 310 + 17 (`rule_out`) pass,
main 38 pass (37 + the new flag test), `output_provenance` 14 pass, `whole_output` tests 1 to 3 pass.

- [ ] **Step 4: Write the walk and the crude block**

In `cyrius-rs/src/caller/diplotype_list.rs`, following `Model.block` of
`experiments/candidate-set/list_model.py` (lines up to the loop over pairs) and the section "The block,
field by field". The file starts with these imports; the test module reaches them through `use super::*`:

```rust
use std::collections::HashMap;

use indexmap::IndexMap;

use crate::caller::candidate_ranking::copy_multiset;
use crate::caller::evidence::CallView;
use crate::caller::rule_out::{panel, parse_count, scope, tail, Model};
use crate::phenotype::sort_diplotypes;
use crate::types::HaplotypeFunctionality;
```

1. `no_list(reasons)` returns `{"Status": "no_list", "Note": NOTE, "Reason": reasons}`.
2. `block`: when `settings.use_scope`, take `rule_out::scope(&facts.view, facts.variants_called)`; add
   `no_counts` when `facts.raw_count` is `None`. If the list is not empty, return `no_list` of it. With the
   scope switch off, a missing `raw_count` still returns `no_list(["no_counts"])`.
3. Build the sites from `rule_out::panel(crate::data::TARGET_VARIANT, crate::data::TARGET_VARIANT_HOMO)`:
   for each entry read its count with `rule_out::parse_count`; a missing or unreadable entry returns
   `no_list(["counts_unreadable: <name>"])`. Keep the raw string. Work out the three fits with
   `rule_out::tail(&settings.model, alt, ref, k, n)` for `k` = 0, 1, 2 and `n` = 4 at a homology site, 2
   elsewhere; all three are 1.0 when the site has no read. If no site has a read at all, return
   `no_list(["no_reads"])`.
4. Alleles: the keys of `tables.dstar` whose variants do not include `exon9gc`, sorted as text. Per allele:
   the panel site index of each of its variants, its count of each of the three `CALLER_SITES`, and its full
   variant list. Variants are the `_`-separated parts of the value; skip empty parts and `NA`.
5. Walk the pairs `(a, b)`, `a <= b`. For each: the copy count per site, the worst site, whether it fits the
   panel. Count `Pairs_tested` and `Pairs_fit`. Collect the fitting pairs per diplotype key
   (`copy_multiset(&format!("{a}_{b}"))`). In this task every pair passes the read-pair step.
6. `Fits`: the keys in star-number order, each named with `phenotype::sort_diplotypes(&key.join("/"))`
   (the joined text itself when that returns an empty string).
7. Return the keys listed under "Produces", in that order. Use `serde_json::Map` and insert key by key, so
   the order is the order of the inserts.

Keep the walk's result in a private struct, so Tasks 4 to 6 can build on it without walking again. Put in
it only what this task reads. A private field or helper that is first read in a later task is added in that
task: an unread one is a compiler warning, and the clippy check must print `0` at every commit.

- [ ] **Step 5: Wire it into the record**

`cyrius-rs/src/main.rs`, after the function `evidence_json` (it ends near line 310), add:

```rust
/// The JSON `Diplotype_list` value for a finished call. A panic anywhere in the list code becomes `no_list`
/// with the reason `internal_error: ...`; the call is never touched.
fn diplotype_list_json(
    call: &D6Call,
    genotype: Option<&str>,
    dstar: &HashMap<String, String>,
    functionality: &HashMap<String, HaplotypeFunctionality>,
) -> serde_json::Value {
    use cyrius_rs::caller::diplotype_list as list;
    no_list_on_panic(|| {
        let facts = list::CallFacts {
            view: call_view(call, genotype),
            variants_called: call.variants_called.as_deref(),
            raw_count: call.variant_raw_count.as_ref(),
            uncallable: call.uncallable_target_sites.as_deref(),
            resolved_by: call.resolved_by,
            call_info: call.call_info.as_deref(),
        };
        list::block(&facts, &list::Tables { dstar, functionality }, &list::Settings::AGREED)
    })
}

/// Runs the list code; a panic becomes a `no_list` block that names it.
fn no_list_on_panic(work: impl FnOnce() -> serde_json::Value) -> serde_json::Value {
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(work)) {
        Ok(block) => block,
        Err(payload) => {
            let msg = payload
                .downcast_ref::<&str>()
                .map(|s| s.to_string())
                .or_else(|| payload.downcast_ref::<String>().cloned())
                .unwrap_or_else(|| "unknown panic".to_string());
            cyrius_rs::caller::diplotype_list::no_list(vec![format!("internal_error: {msg}")])
        }
    }
}
```

`cyrius-rs/src/main.rs`, between the `if let Some(ev) = evidence { ... }` block and the line
`insert_trust_keys(&mut call_json, &cyp2d6_call);` (line 1835), add:

```rust
    // Exploratory and output only (plan 2026-12-11-diplotype-list.md): it reads the finished call.
    if features.diplotype_list {
        let block = diplotype_list_json(
            &cyp2d6_call,
            sorted_genotype.as_deref(),
            &call_parameters.star_combinations.dstar,
            &haplotype_functionality,
        );
        call_json
            .as_object_mut()
            .expect("call_json is a JSON object")
            .insert("Diplotype_list".to_string(), block);
    }
```

In the test module of `main.rs`, add:

```rust
    /// `pass_call()` has a genotype and Total_CN 4 but no CNV group, no spacer count, no variants, no counts.
    #[test]
    fn a_call_outside_the_scope_gives_no_list_and_is_left_as_it_was() {
        let call = pass_call();
        let before = format!("{call:?}");
        let dstar = get_hap_table(data::STAR_TABLE, &[]).dstar;
        let functionality = phenotype::load_haplotype_functionality(data::HAPLOTYPE_FUNC);
        let block = diplotype_list_json(&call, call.genotype.as_deref(), &dstar, &functionality);
        assert_eq!(block["Status"], "no_list");
        assert_eq!(
            block["Reason"],
            serde_json::json!(["cnv_group", "spacer_cn", "consensus_missing", "variants_called_missing", "no_counts"])
        );
        assert_eq!(format!("{call:?}"), before);
    }

    #[test]
    fn a_panic_in_the_list_code_gives_no_list() {
        let block = no_list_on_panic(|| -> serde_json::Value { panic!("boom") });
        assert_eq!(block["Status"], "no_list");
        assert_eq!(block["Reason"], serde_json::json!(["internal_error: boom"]));
    }
```

(`pass_call` is the helper of that test module, line 2055. The second test panics on purpose inside the
guard. The test harness keeps that message back while the test passes; if it does show, that is expected.)

- [ ] **Step 6: Run everything**

Run: `cd /home/parlar_ai/dev/cyrius-rs-candidate-set/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --no-fail-fast 2>&1 | grep -E "^test result|panicked|FAILED"`
Expected: seven `test result: ok` lines and no other line (the seventh is the doc-tests line, `0 passed`,
`1 ignored`). Counts: lib 335 (310 + 17 + 8), main 40 (37 + 3),
`output_provenance` 14, `rayon_global_pool` 1, `thread_budget` 1, `whole_output` 6.

Run the clippy check: `env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo clippy --all-targets --locked 2>&1 | grep -E "^ *--> " | grep -cE "diplotype_list|rule_out|whole_output|src/main\.rs"`
Expected: `0`.

- [ ] **Step 7: Commit**

```bash
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set add -A cyrius-rs/src cyrius-rs/tests README.md
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set commit -m "code: diplotype list — the flag and a crude block end to end; rule 8 under test

Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
```

---

### Task 4: The three read-pair sites come from the caller

**Files:**
- Modify: `cyrius-rs/src/caller/diplotype_list.rs`, `cyrius-rs/tests/whole_output.rs` (`DIPLOTYPE_LIST`)

**Interfaces:**
- Consumes: Task 3's `block`, `Settings.caller_sites`, `CALLER_SITES`, the test helpers of Task 3.
- Produces: the block gains `Fit_before_caller_sites` (after `Pairs_fit`) and `Caller_sites` (after `Fits`).
  With `settings.caller_sites` true, a pair fits only if, for each of the three sites, its count of that
  variant equals the number of times the variant stands in `facts.variants_called`.

- [ ] **Step 1: Write the failing tests**

Add to the test module of `diplotype_list.rs`:

```rust
    /// `*27` carries only g.42126938C>T, a read-pair site. The list follows the caller's count there.
    #[test]
    fn the_read_pair_sites_follow_the_callers_count() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*27", 40);
        assert_eq!(tokens, ["g.42126938C>T"]);
        let none: Vec<String> = Vec::new();

        let once = run(&table, &facts("*1/*27", &tokens, &raw));
        assert_eq!(
            names(&once["Fits"]),
            ["*1/*27", "*27/*62", "*27/*75", "*27/*96", "*27/*97", "*27/*110", "*27/*112", "*27/*113", "*27/*124", "*27/*137", "*27/*169"]
        );
        assert_eq!(once["Pairs_fit"], 11);
        assert_eq!(once["Fit_before_caller_sites"], 95);

        let never = run(&table, &facts("*1/*1", &none, &raw));
        assert_eq!(never["Fits"].as_array().unwrap().len(), 56);
        assert_eq!(never["Fits"][0], "*1/*1");
        assert_eq!(never["Fit_before_caller_sites"], 95);
        assert!(!names(&never["Fits"]).iter().any(|n| n.contains("*27")));

        let off = run_with(&table, &facts("*1/*1", &none, &raw), &PANEL_ONLY);
        assert_eq!(off["Fits"].as_array().unwrap().len(), 95);
        assert_eq!(off["Pairs_fit"], 95);
    }

    #[test]
    fn the_read_pair_sites_are_shown_with_their_raw_counts() {
        let table = full_table();
        let (mut raw, tokens) = exact(&table, "*1", "*27", 40);
        raw.insert("g.42126938C>T".to_string(), "22,18".to_string());
        raw.insert("g.42127526C>T".to_string(), "0,40".to_string());
        let b = run(&table, &facts("*1/*27", &tokens, &raw));
        assert_eq!(
            b["Caller_sites"],
            serde_json::json!({
                "g.42126938C>T": {"Raw": "22,18", "Called": 1},
                "g.42127526C>T": {"Raw": "0,40", "Called": 0},
                "g.42127556T>C": {"Raw": null, "Called": 0}
            })
        );
    }

    #[test]
    fn the_exact_pair_with_the_step_on() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*2", "*4", 40);
        let b = run(&table, &facts("*2/*4", &tokens, &raw));
        assert_eq!(names(&b["Fits"]), ["*2/*4", "*4/*11", "*4/*31", "*4/*55", "*4/*85", "*4/*98", "*4/*125", "*4/*128"]);
        assert_eq!(b["Pairs_fit"], 10);
        assert_eq!(b["Fit_before_caller_sites"], 9);
    }

    /// A variant on both copies: the pair needs the caller's count of two. `*27/*27` carries g.42126938C>T twice.
    #[test]
    fn a_read_pair_variant_on_both_copies_needs_the_callers_count_of_two() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*27", "*27", 40);
        assert_eq!(tokens, ["g.42126938C>T", "g.42126938C>T"]);
        let twice = run(&table, &facts("*27/*27", &tokens, &raw));
        assert_eq!(names(&twice["Fits"]), ["*27/*27"]);
        assert_eq!(twice["Pairs_fit"], 1);
        assert_eq!(twice["Fit_before_caller_sites"], 95);
        let once = run(&table, &facts("*27/*27", &tokens[..1], &raw));
        assert_eq!(once["Fits"].as_array().unwrap().len(), 11);
        assert_eq!(once["Fits"][0], "*1/*27");
        assert!(!names(&once["Fits"]).contains(&"*27/*27".to_string()));
        let off = run_with(&table, &facts("*27/*27", &tokens[..1], &raw), &PANEL_ONLY);
        assert_eq!(off["Fits"].as_array().unwrap().len(), 95);
        assert!(names(&off["Fits"]).contains(&"*27/*27".to_string()));
    }
```

In `cyrius-rs/tests/whole_output.rs`, replace the whole `DIPLOTYPE_LIST` text with:

```rust
const DIPLOTYPE_LIST: &str = r#"{
 "Status": "one_fits",
 "Note": "exploratory; reads lost in mapping are not in the model; this is not a PASS; a fit is not the chance that a diplotype is right; the order of the list means nothing",
 "Shape": "two_copies",
 "Cut_off": 6.289308176100629e-05,
 "Model": {"Misread": 0.0004, "Spread": 0.023, "Mixed_in_max": 0.03},
 "Pairs_tested": 21528,
 "Pairs_fit": 1,
 "Fit_before_caller_sites": 10,
 "Fits": ["*1/*1"],
 "Caller_sites": {
  "g.42126938C>T": {"Raw": "50,50", "Called": 0},
  "g.42127526C>T": {"Raw": "0,50", "Called": 0},
  "g.42127556T>C": {"Raw": "0,50", "Called": 0}
 },
 "Sites_judged": 159,
 "Sites_no_reads": [],
 "No_counts": ["exon9gc"]
}"#;
```

- [ ] **Step 2: Run and see them fail**

Run: `cd /home/parlar_ai/dev/cyrius-rs-candidate-set/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --no-fail-fast 2>&1 | grep -E "^test result|panicked|FAILED"`
Expected: the four new unit tests fail, and `the_diplotype_list_of_the_simulated_sample_is_the_pinned_block`
fails (it still gives ten names). Nothing else fails.

- [ ] **Step 3: Add the step**

In the walk: per pair, `fits_caller` is true when `settings.caller_sites` is false, or when for each `t` of
`CALLER_SITES` the pair's count of `t` equals the count of `t` in `facts.variants_called`. A pair fits when
it fits the panel and `fits_caller`. `Fit_before_caller_sites` is the number of diplotype keys with at least
one pair that fits the panel. `Caller_sites` is, per site in `CALLER_SITES` order,
`{"Raw": <the entry of raw_count, or null>, "Called": <count in variants_called>}`.

- [ ] **Step 4: Run everything**

Run the two commands of Task 3 Step 6.
Expected: all pass; lib 339 (335 + 4); the clippy check prints `0`.

- [ ] **Step 5: Commit**

```bash
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set add cyrius-rs/src/caller/diplotype_list.rs cyrius-rs/tests/whole_output.rs
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set commit -m "code: diplotype list — the three read-pair sites are taken from the caller

Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
```

---

### Task 5: Each diplotype described and compared with today's call

**Files:**
- Modify: `cyrius-rs/src/caller/diplotype_list.rs`, `cyrius-rs/tests/whole_output.rs` (`DIPLOTYPE_LIST`)

**Interfaces:**
- Consumes: the walk's result of Tasks 3 and 4; `facts.view.genotype`, `facts.variants_called`,
  `facts.uncallable`; `DESCRIBED_MAX`.
- Produces: the block gains, between `Fits` and `Caller_sites`: `Call_on_list`, `Call`, `Described`,
  `Not_described`. A site record has the keys `Site, Raw, Alt, Ref, Of, Fit, Called`, then `Copies`, then
  (only in `Differs_from_call`) `Copies_call`. In this task a `Described` entry has the keys
  `Diplotype, Is_call, Weakest_site, Differs_from_call`.

- [ ] **Step 1: Write the failing tests**

Add to the test module of `diplotype_list.rs`:

```rust
    fn close(got: &serde_json::Value, want: f64) -> bool {
        (got.as_f64().unwrap() - want).abs() <= 1e-12 + 1e-9 * want
    }

    fn site_keys(v: &serde_json::Value) -> Vec<&str> {
        v.as_object().unwrap().keys().map(String::as_str).collect()
    }

    /// Case C2 of the design page, described as its sketch describes it.
    #[test]
    fn two_that_fit_are_compared_at_the_site_that_separates_them() {
        let none: Vec<String> = Vec::new();
        let raw = flat(28, &[(S100, "22,4"), (S1847, "14,13"), (S2851, "13,15"), (S4181, "28,0")]);
        let b = run(&tiny_table(), &facts("*4/*65", &none, &raw));
        assert_eq!(b["Call_on_list"], serde_json::json!(true));
        assert_eq!(b["Call"], serde_json::json!([{"Diplotype": "*4/*65", "In_table": true, "On_list": true}]));
        assert_eq!(b["Not_described"], 0);
        let d = b["Described"].as_array().unwrap();
        assert_eq!(d.len(), 2);
        let (other, call) = (&d[0], &d[1]);
        assert_eq!(other["Diplotype"], "*2/*4");
        assert_eq!(other["Is_call"], serde_json::json!(false));
        assert_eq!(call["Diplotype"], "*4/*65");
        assert_eq!(call["Is_call"], serde_json::json!(true));
        let w = &other["Weakest_site"];
        assert_eq!(site_keys(w), ["Site", "Raw", "Alt", "Ref", "Of", "Fit", "Called", "Copies"]);
        assert_eq!(w["Site"], S100);
        assert_eq!(w["Raw"], "22,4");
        assert_eq!((w["Alt"].as_u64(), w["Ref"].as_u64(), w["Of"].as_u64(), w["Copies"].as_u64()), (Some(22), Some(4), Some(2), Some(1)));
        assert_eq!(w["Called"], 0);
        assert!(close(&w["Fit"][1], 0.007938417663664321));
        assert!(close(&call["Weakest_site"]["Fit"][2], 0.059974315540111046));
        let diff = other["Differs_from_call"].as_array().unwrap();
        assert_eq!(diff.len(), 1);
        assert_eq!(site_keys(&diff[0]), ["Site", "Raw", "Alt", "Ref", "Of", "Fit", "Called", "Copies", "Copies_call"]);
        assert_eq!(diff[0]["Site"], S100);
        assert_eq!(diff[0]["Copies"], serde_json::json!([1]));
        assert_eq!(diff[0]["Copies_call"], serde_json::json!([2]));
        assert_eq!(call["Differs_from_call"], serde_json::json!([]));
    }

    fn fails(entry: &serde_json::Value) -> Vec<(String, u64, u64, u64)> {
        entry["Fails_at"]
            .as_array()
            .unwrap()
            .iter()
            .map(|r| (r["Site"].as_str().unwrap().to_string(), r["Alt"].as_u64().unwrap(), r["Ref"].as_u64().unwrap(), r["Copies"].as_u64().unwrap()))
            .collect()
    }

    /// Cases C5 and C7, and November's fixture site: nothing fits, no diplotype is suggested, and the sites
    /// where today's call fails are shown with their counts.
    #[test]
    fn none_fits_shows_where_the_call_fails_and_suggests_nothing() {
        let none: Vec<String> = Vec::new();
        let raw = flat(30, &[(S100, "0,30"), (S1847, "15,15"), (S2851, "0,30"), (S4181, "0,30")]);
        let b = run(&tiny_table(), &facts("*1/*4", &none, &raw));
        assert_eq!(b["Status"], "none_fits");
        assert_eq!(b["Call_on_list"], serde_json::json!(false));
        assert!(b.get("Closest").is_none());
        assert_eq!(b["Described"], serde_json::json!([]));
        assert_eq!((&b["Call"][0]["In_table"], &b["Call"][0]["On_list"]), (&serde_json::json!(true), &serde_json::json!(false)));
        assert_eq!(fails(&b["Call"][0]), [(S4181.to_string(), 0, 30, 1), (S100.to_string(), 0, 30, 1)]);
        assert_eq!(b["Call"][0]["Fails_at_caller_sites"], serde_json::json!([]));

        let raw = flat(370, &[(S100, "64,306"), (S1847, "185,185"), (S2851, "185,185"), (S4181, "370,0")]);
        let b = run(&tiny_table(), &facts("*2/*4", &none, &raw));
        assert_eq!(b["Status"], "none_fits");
        assert_eq!(fails(&b["Call"][0]), [(S100.to_string(), 64, 306, 1)]);
        assert!(close(&b["Call"][0]["Fails_at"][0]["Fit"][1], 1.7295594462696563e-05));

        let table = full_table();
        let (mut raw, tokens) = exact(&table, "*2", "*4", 40);
        raw.insert(SITE.to_string(), "40,0".to_string());
        let b = run(&table, &facts("*2/*4", &tokens, &raw));
        assert_eq!(b["Status"], "none_fits");
        assert_eq!(fails(&b["Call"][0]), [(SITE.to_string(), 40, 0, 0)]);
        // With a cut-off of 0 (controls only) the same call is on the list.
        let loose = Settings { model: Model { level: 0.0, ..Model::AGREED }, use_scope: true, caller_sites: true };
        assert_eq!(run_with(&table, &facts("*2/*4", &tokens, &raw), &loose)["Call_on_list"], serde_json::json!(true));
    }

    /// The reads fit `*1/*27` but the caller counted no copy at the read-pair site: the call is off the list,
    /// and the block says at which read-pair site.
    #[test]
    fn a_call_the_read_pair_step_rules_out_says_so() {
        let table = full_table();
        let (raw, _) = exact(&table, "*1", "*27", 40);
        let none: Vec<String> = Vec::new();
        let b = run(&table, &facts("*1/*27", &none, &raw));
        assert_eq!(b["Call_on_list"], serde_json::json!(false));
        assert_eq!(b["Call"][0]["Fails_at"], serde_json::json!([]));
        assert_eq!(
            b["Call"][0]["Fails_at_caller_sites"],
            serde_json::json!([{"Site": "g.42126938C>T", "Raw": null, "Copies": 1, "Called": 0}])
        );
        // On both copies in the call, counted once by the caller: the block shows 2 against 1.
        let (raw, tokens) = exact(&table, "*27", "*27", 40);
        let b = run(&table, &facts("*27/*27", &tokens[..1], &raw));
        assert_eq!(b["Call_on_list"], serde_json::json!(false));
        assert_eq!(b["Call"][0]["Fails_at"], serde_json::json!([]));
        assert_eq!(
            b["Call"][0]["Fails_at_caller_sites"],
            serde_json::json!([{"Site": "g.42126938C>T", "Raw": null, "Copies": 2, "Called": 1}])
        );
    }

    #[test]
    fn a_call_that_is_not_in_the_table_and_a_sub_allele_call() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        let b = run(&table, &facts("*1/*999", &tokens, &raw));
        assert_eq!(b["Call"], serde_json::json!([{"Diplotype": "*1/*999", "In_table": false, "On_list": false}]));
        assert_eq!(b["Call_on_list"], serde_json::json!(false));
        let (raw, tokens) = exact(&table, "*2", "*4", 40);
        let b = run(&table, &facts("*2/*4.001", &tokens, &raw));
        assert_eq!(b["Call"], serde_json::json!([{"Diplotype": "*2/*4.001", "In_table": true, "On_list": true}]));
        assert_eq!(b["Call_on_list"], serde_json::json!(true));
    }

    #[test]
    fn called_is_the_callers_own_count_or_null_when_the_caller_could_not_call_the_site() {
        let raw = flat(28, &[(S100, "22,4"), (S1847, "14,13"), (S2851, "13,15"), (S4181, "28,0")]);
        let called: Vec<String> = [S100, S100, S1847, S2851, S4181, S4181].iter().map(|s| s.to_string()).collect();
        let b = run(&tiny_table(), &facts("*4/*65", &called, &raw));
        assert_eq!(b["Described"][0]["Weakest_site"]["Called"], 2);
        let uncallable = vec![S100.to_string()];
        let mut f = facts("*4/*65", &called, &raw);
        f.uncallable = Some(&uncallable);
        let b = run(&tiny_table(), &f);
        assert_eq!(b["Described"][0]["Weakest_site"]["Called"], serde_json::Value::Null);
        assert_eq!(b["Described"][0]["Differs_from_call"][0]["Called"], serde_json::Value::Null);
    }

    fn described(b: &serde_json::Value) -> Vec<String> {
        b["Described"].as_array().unwrap().iter().map(|d| d["Diplotype"].as_str().unwrap().to_string()).collect()
    }

    /// Ten are described, and today's call always, wherever it stands in the order.
    #[test]
    fn ten_are_described_and_the_call_always() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*1", 40);
        let first = ["*1/*1", "*1/*62", "*1/*75", "*1/*96", "*1/*97", "*1/*110", "*1/*112", "*1/*113", "*1/*124"];
        let b = run(&table, &facts("*1/*1", &tokens, &raw));
        assert_eq!(b["Fits"].as_array().unwrap().len(), 56);
        assert_eq!(b["Not_described"], 46);
        assert_eq!(described(&b), [&first[..], &["*1/*137"]].concat());

        let b = run(&table, &facts("*137/*169", &tokens, &raw));
        assert_eq!(b["Not_described"], 46);
        assert_eq!(described(&b), [&first[..], &["*137/*169"]].concat());
        assert_eq!(b["Described"][9]["Is_call"], serde_json::json!(true));
        // `*1/*1` differs from that call at two homology sites: 0 of 4 copies against 1 of 4.
        let diff = b["Described"][0]["Differs_from_call"].as_array().unwrap();
        let sites: Vec<&str> = diff.iter().map(|r| r["Site"].as_str().unwrap()).collect();
        assert_eq!(sites, ["g.42126578C>T", "g.42126962C>G"]);
        assert_eq!((&diff[0]["Of"], &diff[0]["Copies"], &diff[0]["Copies_call"]), (&serde_json::json!(4), &serde_json::json!([0]), &serde_json::json!([1])));
    }

    #[test]
    fn a_call_off_the_list_leaves_nothing_to_compare_with() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        let b = run(&table, &facts("*2/*4", &tokens, &raw));
        assert_eq!(b["Call_on_list"], serde_json::json!(false));
        assert_eq!(b["Described"].as_array().unwrap().len(), 10);
        assert_eq!(b["Not_described"], 4);
        assert!(b["Described"].as_array().unwrap().iter().all(|d| d["Differs_from_call"].is_null() && d["Is_call"] == serde_json::json!(false)));
        assert_eq!(
            fails(&b["Call"][0]),
            [
                ("g.42126611C>G".to_string(), 20, 20, 2),
                ("g.42127803C>T".to_string(), 20, 20, 0),
                ("g.42128945C>T".to_string(), 0, 40, 1),
                ("g.42129809T>C".to_string(), 0, 40, 1),
                ("g.42129819G>T".to_string(), 0, 40, 1),
                ("g.42130692G>A".to_string(), 0, 40, 1),
            ]
        );
        assert_eq!(b["Call"][0]["Fails_at_caller_sites"][0]["Site"], "g.42126938C>T");
        assert_eq!((&b["Call"][0]["Fails_at_caller_sites"][0]["Copies"], &b["Call"][0]["Fails_at_caller_sites"][0]["Called"]), (&serde_json::json!(0), &serde_json::json!(1)));
    }

    #[test]
    fn two_options_of_one_call_are_both_the_call() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        let b = run(&table, &facts("*1/*32;*27/*41", &tokens, &raw));
        assert_eq!(b["Call_on_list"], serde_json::json!(true));
        assert_eq!(b["Call"].as_array().unwrap().len(), 2);
        assert_eq!(
            described(&b),
            ["*1/*32", "*27/*41", "*27/*138", "*32/*62", "*32/*75", "*32/*96", "*32/*97", "*32/*110", "*32/*112", "*32/*113"]
        );
        assert_eq!((&b["Described"][0]["Is_call"], &b["Described"][1]["Is_call"], &b["Described"][2]["Is_call"]), (&serde_json::json!(true), &serde_json::json!(true), &serde_json::json!(false)));
        let diff = &b["Described"][2]["Differs_from_call"];
        assert_eq!(diff.as_array().unwrap().len(), 1);
        assert_eq!((&diff[0]["Site"], &diff[0]["Copies"], &diff[0]["Copies_call"]), (&serde_json::json!("g.42126647C>T"), &serde_json::json!([1]), &serde_json::json!([0])));
    }

    /// One option of the call is on the list and one is not: the call is not on the list as a whole, and
    /// the comparison uses the option that is on it (choice O9).
    #[test]
    fn a_call_with_one_option_on_the_list_and_one_off() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*2", "*4", 40);
        let b = run(&table, &facts("*2/*4;*1/*1", &tokens, &raw));
        assert_eq!(b["Call_on_list"], serde_json::json!(false));
        let call = b["Call"].as_array().unwrap();
        assert_eq!(call.len(), 2);
        assert_eq!(call[0], serde_json::json!({"Diplotype": "*2/*4", "In_table": true, "On_list": true}));
        assert_eq!((&call[1]["Diplotype"], &call[1]["In_table"], &call[1]["On_list"]), (&serde_json::json!("*1/*1"), &serde_json::json!(true), &serde_json::json!(false)));
        assert_eq!(
            fails(&call[1]),
            [
                ("g.42126611C>G".to_string(), 40, 0, 0),
                ("g.42127941G>A".to_string(), 20, 20, 0),
                ("g.42128945C>T".to_string(), 20, 20, 0),
                ("g.42129130C>G".to_string(), 20, 20, 0),
                ("g.42129809T>C".to_string(), 20, 20, 0),
                ("g.42129819G>T".to_string(), 20, 20, 0),
                ("g.42130692G>A".to_string(), 20, 20, 0),
            ]
        );
        assert_eq!(call[1]["Fails_at_caller_sites"], serde_json::json!([]));
        assert_eq!(b["Described"][0]["Diplotype"], "*2/*4");
        assert_eq!(b["Described"][0]["Is_call"], serde_json::json!(true));
        assert_eq!(b["Described"][0]["Differs_from_call"], serde_json::json!([]));
        let diff = b["Described"][1]["Differs_from_call"].as_array().unwrap();
        assert_eq!(b["Described"][1]["Diplotype"], "*4/*11");
        assert_eq!(diff.len(), 1);
        assert_eq!(diff[0]["Site"], "g.42129910C>G");
    }
```

In `cyrius-rs/tests/whole_output.rs`, in `DIPLOTYPE_LIST`, between the `"Fits"` line and the
`"Caller_sites"` line, add:

```
 "Call_on_list": true,
 "Call": [{"Diplotype": "*1/*1", "In_table": true, "On_list": true}],
 "Described": [
  {"Diplotype": "*1/*1", "Is_call": true,
   "Weakest_site": {"Site": "g.42126611C>G", "Raw": "0,46", "Alt": 0, "Ref": 46, "Of": 2,
                    "Fit": [1.0, 1.3783967671079826e-08, 4.164147891520629e-25], "Called": 0, "Copies": 0},
   "Differs_from_call": []}
 ],
 "Not_described": 0,
```

- [ ] **Step 2: Run and see them fail**

Run: `cd /home/parlar_ai/dev/cyrius-rs-candidate-set/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --no-fail-fast 2>&1 | grep -E "^test result|panicked|FAILED"`
Expected: the nine new unit tests and the pinned whole-output test fail. Nothing else fails.

- [ ] **Step 3: Build the descriptions**

Follow `Model.block` of `list_model.py` from the line `keys = sorted(fitting, key=order_key)` to the end,
leaving out `Same_variants`, `Separation` and `In_words` (Task 6):

1. The call's options: `facts.view.genotype` split at `;`, trimmed, empty parts dropped. Per option: its key
   (`copy_multiset`), `In_table` (some table pair has that key), `On_list` (some fitting pair has it).
2. For an option in the table and not on the list: its failing pair by the rule in "The block, field by
   field"; `Fails_at` = every judged site where that pair's `Fit[k]` is below the cut-off, in file order,
   each as a site record with `Copies` = `k`; `Fails_at_caller_sites` = each read-pair site where the pair's
   count differs from the called count (empty when the read-pair step is off).
3. `Call_on_list`: at least one option, and all on the list.
4. Per fitting key and site: the sorted set of copy counts over its fitting pairs. For the call: per site the
   union over its on-list keys.
5. `Described`: the keys by the rule in "The block, field by field". Per key: `Weakest_site` from its best
   pair; `Differs_from_call` = `null` when no call option is on the list, `[]` for a call key, else every
   panel site (judged or not, in file order) where the key's set and the call's set share no value, each as
   a site record with `Copies` and `Copies_call` as lists.
6. `Called` in a site record: `null` when the site's name is in `facts.uncallable`, else the count of the
   name in `facts.variants_called`.

- [ ] **Step 4: Run everything**

Run the two commands of Task 3 Step 6.
Expected: all pass; lib 348 (339 + 9); the clippy check prints `0`.

- [ ] **Step 5: Commit**

```bash
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set add cyrius-rs/src/caller/diplotype_list.rs cyrius-rs/tests/whole_output.rs
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set commit -m "code: diplotype list — each diplotype described and compared with the call

Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
```

---

### Task 6: Groups, phenotype, the sentence, the final shape

**Files:**
- Modify: `cyrius-rs/src/caller/diplotype_list.rs`, `cyrius-rs/tests/whole_output.rs` (`DIPLOTYPE_LIST`)

**Interfaces:**
- Consumes: `phenotype::match_phenotype(genotype: Option<&str>, haplotype_functionality: &HashMap<String, HaplotypeFunctionality>) -> Vec<Prediction>`
  (`Prediction` has `total_activity: String`, `predicted_phenotype: String`);
  `phenotype::clinical_equivalence(predictions: &[Prediction]) -> (String, bool)`; `tables.functionality`;
  `facts.resolved_by`, `facts.call_info`.
- Produces: the final block of "The block, field by field", keys in that order. `no_list` gains `In_words`
  (order `Status, Note, In_words, Reason`).

- [ ] **Step 1: Write the failing tests**

Add to the test module of `diplotype_list.rs`:

```rust
    /// `*1`+`*32` and `*27`+`*41` carry the same variants. Read counts cannot tell them apart.
    #[test]
    fn the_same_variants_split_differently_are_one_group() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        let b = run(&table, &facts("*1/*32", &tokens, &raw));
        assert_eq!(b["Fits"].as_array().unwrap().len(), 14);
        assert_eq!(b["Fit_before_caller_sites"], 51);
        assert_eq!(
            b["Same_variants"],
            serde_json::json!([{"Diplotypes": ["*1/*32", "*27/*41", "*119/*162"], "Printed_by_caller": ["*1/*32"], "Chosen_by": "not_recorded"}])
        );
        assert_eq!(b["Described"][1]["Diplotype"], "*27/*41");
        assert_eq!(b["Described"][1]["Differs_from_call"], serde_json::json!([]));
        assert_eq!(b["Described"][1]["Separation"], "same_variants");
        assert!(b["Described"][0].get("Separation").is_none(), "the call itself has no Separation");
        assert!(b["Described"][2].get("Separation").is_none(), "a diplotype with a differing site has no Separation");

        for (resolved_by, call_info, want) in [
            (Some("fragment_phase"), None, "read_backed_phasing"),
            (Some("resolver"), None, "resolver"),
            (None, Some("pick_common_allele"), "rare_allele_rule"),
            (Some("resolver"), Some("pick_common_allele"), "resolver"),
        ] {
            let mut f = facts("*1/*32", &tokens, &raw);
            f.resolved_by = resolved_by;
            f.call_info = call_info;
            assert_eq!(run(&table, &f)["Same_variants"][0]["Chosen_by"], want);
        }
        // The caller printed two of the three: no step is recorded as having chosen.
        let both = run(&table, &facts("*1/*32;*27/*41", &tokens, &raw));
        assert_eq!(both["Same_variants"][0]["Printed_by_caller"], serde_json::json!(["*1/*32", "*27/*41"]));
        assert_eq!(both["Same_variants"][0]["Chosen_by"], "not_recorded");
        // The caller printed none of them: nothing was chosen inside the group.
        let other = run(&table, &facts("*2/*4", &tokens, &raw));
        assert_eq!(other["Same_variants"][0]["Printed_by_caller"], serde_json::json!([]));
        assert_eq!(other["Same_variants"][0]["Chosen_by"], serde_json::Value::Null);
    }

    /// The phenotype shown is the caller's own, from the same functions the record's phenotype comes from.
    #[test]
    fn the_phenotype_is_the_callers_own() {
        use crate::phenotype::{clinical_equivalence, match_phenotype};
        let none: Vec<String> = Vec::new();
        let func = function_table();
        let raw = flat(28, &[(S100, "22,4"), (S1847, "14,13"), (S2851, "13,15"), (S4181, "28,0")]);
        let b = run(&tiny_table(), &facts("*4/*65", &none, &raw));
        for d in b["Described"].as_array().unwrap() {
            let p = &match_phenotype(d["Diplotype"].as_str(), &func)[0];
            assert_eq!(d["Activity_score"], p.total_activity.as_str());
            assert_eq!(d["Predicted_phenotype"], p.predicted_phenotype.as_str());
        }
        let all = match_phenotype(Some("*2/*4;*4/*65"), &func);
        assert_eq!(b["Phenotype_of_listed"], clinical_equivalence(&all).0.as_str());
        assert_ne!(b["Phenotype_of_listed"], "n/a");

        let raw = flat(30, &[(S100, "15,15"), (S1847, "14,16"), (S2851, "16,14"), (S4181, "30,0")]);
        let one = run(&tiny_table(), &facts("*2/*4", &none, &raw));
        assert_eq!(one["Phenotype_of_listed"], "n/a");
        let raw = flat(30, &[(S100, "0,30"), (S1847, "15,15"), (S2851, "0,30"), (S4181, "0,30")]);
        assert_eq!(run(&tiny_table(), &facts("*1/*4", &none, &raw))["Phenotype_of_listed"], "n/a");
    }

    #[test]
    fn the_sentence_in_words() {
        let none: Vec<String> = Vec::new();
        let raw = flat(28, &[(S100, "22,4"), (S1847, "14,13"), (S2851, "13,15"), (S4181, "28,0")]);
        assert_eq!(
            run(&tiny_table(), &facts("*4/*65", &none, &raw))["In_words"],
            "2 diplotypes fit. Today's call *4/*65 is on the list. Only g.42130692G>A separates *2/*4 from it: 22 alt / 4 ref."
        );
        let raw = flat(30, &[(S100, "0,30"), (S1847, "15,15"), (S2851, "0,30"), (S4181, "0,30")]);
        assert_eq!(
            run(&tiny_table(), &facts("*1/*4", &none, &raw))["In_words"],
            "Today's call *1/*4 is not on the list. No diplotype in the table fits the read counts."
        );
        let table = full_table();
        let (raw, tokens) = exact(&table, "*2", "*4", 40);
        assert_eq!(run(&table, &facts("*2/*4", &tokens, &raw))["In_words"], "8 diplotypes fit. Today's call *2/*4 is on the list.");
        assert_eq!(
            run(&table, &facts("*2/*4;*1/*1", &tokens, &raw))["In_words"],
            "Today's call *2/*4;*1/*1 is only partly on the list. 8 diplotypes fit."
        );
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        assert_eq!(run(&table, &facts("*2/*4", &tokens, &raw))["In_words"], "Today's call *2/*4 is not on the list. 14 diplotypes fit.");
        assert_eq!(
            run(&table, &facts("*1/*32;*27/*41", &tokens, &raw))["In_words"],
            "14 diplotypes fit. Today's call *1/*32;*27/*41 is on the list."
        );
        let mut f = facts("*1/*2x2", &tokens, &raw);
        f.view.total_cn = Some(5);
        f.view.cnv_group = Some("cn3");
        assert_eq!(run(&table, &f)["In_words"], "No list: total_cn, cnv_group.");
        assert_eq!(no_list(vec!["internal_error: boom".to_string()])["In_words"], "No list: internal_error: boom.");
        // No call at all can reach the block only with the scope switch off (controls): no call sentence.
        let (raw, tokens) = exact(&table, "*2", "*4", 40);
        let mut f = facts("*2/*4", &tokens, &raw);
        f.view.genotype = None;
        let off = Settings { model: Model::AGREED, use_scope: false, caller_sites: true };
        let b = run_with(&table, &f, &off);
        assert_eq!(b["In_words"], "8 diplotypes fit.");
        assert_eq!(b["Call"], serde_json::json!([]));
        assert_eq!(b["Call_on_list"], serde_json::json!(false));
    }

    #[test]
    fn the_block_has_exactly_the_agreed_keys_in_order() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        let b = run(&table, &facts("*1/*32", &tokens, &raw));
        assert_eq!(
            site_keys(&b),
            [
                "Status", "Note", "In_words", "Shape", "Cut_off", "Model", "Pairs_tested", "Pairs_fit",
                "Fit_before_caller_sites", "Fits", "Call_on_list", "Call", "Described", "Not_described",
                "Phenotype_of_listed", "Same_variants", "Caller_sites", "Sites_judged", "Sites_no_reads", "No_counts",
            ]
        );
        assert_eq!(
            site_keys(&b["Described"][0]),
            ["Diplotype", "Is_call", "Activity_score", "Predicted_phenotype", "Weakest_site", "Differs_from_call"]
        );
        assert_eq!(
            site_keys(&b["Described"][1]),
            ["Diplotype", "Is_call", "Activity_score", "Predicted_phenotype", "Weakest_site", "Differs_from_call", "Separation"]
        );
        assert_eq!(site_keys(&no_list(vec!["genotype".to_string()])), ["Status", "Note", "In_words", "Reason"]);
    }
```

In `cyrius-rs/tests/whole_output.rs`, replace the whole `DIPLOTYPE_LIST` text with the final block:

```rust
const DIPLOTYPE_LIST: &str = r#"{
 "Status": "one_fits",
 "Note": "exploratory; reads lost in mapping are not in the model; this is not a PASS; a fit is not the chance that a diplotype is right; the order of the list means nothing",
 "In_words": "One diplotype fits: *1/*1. Today's call *1/*1 is on the list.",
 "Shape": "two_copies",
 "Cut_off": 6.289308176100629e-05,
 "Model": {"Misread": 0.0004, "Spread": 0.023, "Mixed_in_max": 0.03},
 "Pairs_tested": 21528,
 "Pairs_fit": 1,
 "Fit_before_caller_sites": 10,
 "Fits": ["*1/*1"],
 "Call_on_list": true,
 "Call": [{"Diplotype": "*1/*1", "In_table": true, "On_list": true}],
 "Described": [
  {"Diplotype": "*1/*1", "Is_call": true, "Activity_score": "2.0", "Predicted_phenotype": "Normal Metabolizer",
   "Weakest_site": {"Site": "g.42126611C>G", "Raw": "0,46", "Alt": 0, "Ref": 46, "Of": 2,
                    "Fit": [1.0, 1.3783967671079826e-08, 4.164147891520629e-25], "Called": 0, "Copies": 0},
   "Differs_from_call": []}
 ],
 "Not_described": 0,
 "Phenotype_of_listed": "n/a",
 "Same_variants": [],
 "Caller_sites": {
  "g.42126938C>T": {"Raw": "50,50", "Called": 0},
  "g.42127526C>T": {"Raw": "0,50", "Called": 0},
  "g.42127556T>C": {"Raw": "0,50", "Called": 0}
 },
 "Sites_judged": 159,
 "Sites_no_reads": [],
 "No_counts": ["exon9gc"]
}"#;
```

(`2.0` and `Normal Metabolizer` are the values the pinned TSV of the same sample shows, line 54 of
`whole_output.rs`.)

- [ ] **Step 2: Run and see them fail**

Run: `cd /home/parlar_ai/dev/cyrius-rs-candidate-set/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --no-fail-fast 2>&1 | grep -E "^test result|panicked|FAILED"`
Expected: the four new unit tests and the pinned whole-output test fail. Nothing else fails.

- [ ] **Step 3: Add the four parts**

1. **`Same_variants`.** While walking, group every fitting pair by the sorted list of all variants of both
   rows; per group keep the set of keys. Show the groups with two or more keys, each as its diplotype names
   in star-number order; order the groups by that list of names. `Printed_by_caller`: the names whose key is
   the key of a call option. `Chosen_by`: by choice O2 and the rule in "The block, field by field" (check
   `resolved_by` first, then `call_info`).
2. **`Separation`.** For a described key that is not a call key, when the call is on the list and
   `Differs_from_call` is empty: `same_variants` if its name stands in a group whose `Printed_by_caller` is
   not empty, else `no_single_site`.
3. **Phenotype.** Per described diplotype: `match_phenotype(Some(name), tables.functionality)[0]`, its
   `total_activity` as `Activity_score` and its `predicted_phenotype` as `Predicted_phenotype`.
   `Phenotype_of_listed`: `n/a` when fewer than two fit; else
   `clinical_equivalence(&match_phenotype(Some(&fits.join(";")), tables.functionality)).0`.
4. **`In_words`** by the templates of "The block, field by field", for the full block and for `no_list`.
   `<Genotype>` is `facts.view.genotype` as it is.

Put the keys in the final order.

- [ ] **Step 4: Run everything, then the second program on the real binary's output**

Run the two commands of Task 3 Step 6.
Expected: all pass; lib 352 (348 + 4); main 40; `whole_output` 6; the clippy check prints `0`.

Then let the second program check the block the binary wrote for the simulated sample:

```bash
cd /home/parlar_ai/dev/cyrius-rs-candidate-set/cyrius-rs
KEEP=/home/parlar_ai/cyrius-research/candidate-set/simulated && mkdir -p "$KEEP"
WHOLE_OUTPUT_KEEP_DIR="$KEEP" env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --test whole_output reads_of_the_reference
env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo build --release
./target/release/cyrius-rs -i "$KEEP/item5.bam" -o "$KEEP/out" --id item5 --diplotype-list
python3 -P -B ../experiments/candidate-set/check_list.py "$KEEP/out/item5.json"
```

Expected last line: `item5	one_fits	agree`, exit code 0. (`item5.bam` is the simulated sample the test
builds; it holds no real read. These are the options `run_binary` of `whole_output.rs` uses, line 502.)

- [ ] **Step 5: Commit**

```bash
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set add cyrius-rs/src/caller/diplotype_list.rs cyrius-rs/tests/whole_output.rs
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set commit -m "code: diplotype list — groups of same variants, phenotype, the sentence, the final key order

Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
```

---

### Task 7: The controls

A check that never fails proves nothing. Each control has a good arm that must pass and a broken arm that
must fail in the way named here. All counts are made up. No real sample is read.

**Files:**
- Create: `cyrius-rs/examples/diplotype_list_counts.rs`
- Create: `experiments/candidate-set/compare_runs.py`
- Create: `experiments/candidate-set/controls.py`, `experiments/candidate-set/controls.txt` (its output)

**Interfaces:**
- Consumes: `diplotype_list::{block, CallFacts, Settings, Tables}`; `check_list.py` (Task 1);
  `list_model.Model`; the helpers `record`, `exact`, `flat` of `test_list_model.py`.
- Produces: `cargo run --release --example diplotype_list_counts -- CALL.json [--level X] [--rho X] [--mix X]
  [--no-scope] [--no-caller-sites]` prints `{sample: block}`;
  `compare_runs.py noflag|flag|twice DIR_A DIR_B` (exit 0 only when there are samples and no difference).

- [ ] **Step 1: Write the example program**

Create `cyrius-rs/examples/diplotype_list_counts.rs`:

```rust
//! The diplotype list on a caller JSON, with no BAM (plan `docs/superpowers/plans/2026-12-11-diplotype-list.md`,
//! Task 7).
//!
//! Reads one caller JSON (`{sample: record}`) and prints `{sample: Diplotype_list block}`. Of each record it
//! reads `Total_CN`, `CNV_group`, `Spacer_CN`, `CNV_consensus`, `Exon9_CN`, `Genotype`, `Total_CN_raw`,
//! `Variants_called`, `Variant_raw_count`, `Uncallable_target_sites`, `Resolved_by` and `Call_info`. With no
//! option it calls the very `block` the caller uses, with the agreed settings.
//!
//! The options exist only so the controls can break the rule on purpose:
//!   --level X | --rho X | --mix X   one of the model numbers
//!   --no-scope                      give a list whatever the shape of the call
//!   --no-caller-sites               do not take the three read-pair sites from the caller
//!
//! Usage: cargo run --release --example diplotype_list_counts -- CALL.json [options]

use std::collections::HashMap;

use cyrius_rs::caller::construct_star_table::get_hap_table;
use cyrius_rs::caller::diplotype_list::{block, CallFacts, Settings, Tables};
use cyrius_rs::caller::evidence::CallView;
use cyrius_rs::phenotype::load_haplotype_functionality;
use indexmap::IndexMap;

fn fail(msg: &str) -> ! {
    eprintln!("diplotype_list_counts: {msg}");
    std::process::exit(2);
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut path: Option<&str> = None;
    let mut settings = Settings::AGREED;
    let mut i = 0;
    while i < args.len() {
        let number = |i: usize| -> f64 {
            args.get(i + 1).and_then(|v| v.parse().ok()).unwrap_or_else(|| fail(&format!("{} needs a number", args[i])))
        };
        match args[i].as_str() {
            "--level" => (settings.model.level, i) = (number(i), i + 1),
            "--rho" => (settings.model.rho, i) = (number(i), i + 1),
            "--mix" => (settings.model.mix, i) = (number(i), i + 1),
            "--no-scope" => settings.use_scope = false,
            "--no-caller-sites" => settings.caller_sites = false,
            a if a.starts_with("--") => fail(&format!("unknown option {a}")),
            a => path = Some(a),
        }
        i += 1;
    }
    let path = path.unwrap_or_else(|| fail("usage: diplotype_list_counts CALL.json [options]"));
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| fail(&format!("{path}: {e}")));
    let calls: IndexMap<String, serde_json::Value> =
        serde_json::from_str(&text).unwrap_or_else(|e| fail(&format!("{path}: {e}")));
    let dstar: HashMap<String, String> = get_hap_table(cyrius_rs::data::STAR_TABLE, &[]).dstar;
    let functionality = load_haplotype_functionality(cyrius_rs::data::HAPLOTYPE_FUNC);
    let tables = Tables { dstar: &dstar, functionality: &functionality };

    let mut out = serde_json::Map::new();
    for (sample, r) in &calls {
        let num = |k: &str| r[k].as_u64().map(|v| v as u32);
        let texts = |k: &str| -> Option<Vec<String>> {
            r[k].as_array().map(|v| v.iter().filter_map(|t| t.as_str().map(str::to_string)).collect())
        };
        let variants = texts("Variants_called");
        let uncallable = texts("Uncallable_target_sites");
        let counts: Option<IndexMap<String, String>> = r["Variant_raw_count"]
            .as_object()
            .map(|m| m.iter().filter_map(|(k, v)| v.as_str().map(|c| (k.clone(), c.to_string()))).collect());
        let facts = CallFacts {
            view: CallView {
                total_cn: num("Total_CN"),
                cnv_group: r["CNV_group"].as_str(),
                spacer_cn: num("Spacer_CN"),
                cnv_consensus: r["CNV_consensus"].as_str(),
                exon9_cn: num("Exon9_CN"),
                genotype: r["Genotype"].as_str(),
                total_cn_raw: r["Total_CN_raw"].as_f64(),
            },
            variants_called: variants.as_deref(),
            raw_count: counts.as_ref(),
            uncallable: uncallable.as_deref(),
            resolved_by: r["Resolved_by"].as_str(),
            call_info: r["Call_info"].as_str(),
        };
        out.insert(sample.clone(), block(&facts, &tables, &settings));
    }
    println!("{}", serde_json::to_string(&serde_json::Value::Object(out)).expect("a JSON object"));
}
```

It is adapted from `examples/rule_out_counts.rs` on `feat/rule-out`, which compiled. If the compiler
objects, fix the text without changing what the program does.

Run: `cd /home/parlar_ai/dev/cyrius-rs-candidate-set/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo build --release --example diplotype_list_counts`
Expected: it builds. Then the clippy check: `0`.

- [ ] **Step 2: Write the comparison of runs**

Create `experiments/candidate-set/compare_runs.py`. Start from the November script
(`git -C /home/parlar_ai/dev/cyrius-rs-candidate-set show feat/rule-out:experiments/rule-out/compare_runs.py`)
and change exactly this:

1. The docstring names this plan and `--diplotype-list`.
2. `noflag`: every `"rule_out"` becomes `"diplotype_list"`.
3. `flag`: every `"rule_out"` becomes `"diplotype_list"` and every `"Rule_out"` becomes `"Diplotype_list"`.
   The key-order check `list(p) + ["Rule_out"] != list(f)` becomes: the flagged record's key list with
   `Diplotype_list` taken out must equal the plain record's key list, and in the flagged record
   `Diplotype_list` must stand directly before `No_call`.
4. Nothing else. It still never prints a field's value.

- [ ] **Step 3: Write the controls**

Create `experiments/candidate-set/controls.py`. It writes made-up records as JSON files into a fresh
folder (`tempfile.mkdtemp`), runs the example program on them
(`cyrius-rs/target/release/examples/diplotype_list_counts`), and prints one line per arm:
`K<n> <arm>: <what was seen> -> ok|FAILED`. It exits 1 if any line says `FAILED`. The records are built with
`record`, `exact` and `flat` of `test_list_model.py`; `SITE` is `g.42128071C>G`. Every block the example
prints is also given to `check_list.compare` and `check_list.invariants`, with the second program built with
the same changed number or switch; a block that differs from the second program is `FAILED`.

| Control | What it proves | Good arm, must be seen | Broken arm, must be seen |
|---|---|---|---|
| K1 | The walk reads the counts the right way round. | `*2`+`*4` exact, depth 40, call `*2/*4`: `several_fit`, the 8 names of Task 4, `Call_on_list` true. | The same counts with alt and ref swapped at every entry: `none_fits`. |
| K2 | The cut-off rules out. | The K1 record with `SITE` = `40,0`: `none_fits`; the call's `Fails_at` is exactly `SITE`. | `--level 0`: `Call_on_list` true. |
| K3 | The spread number matters. | `SITE` = `14,26`: `none_fits`; `Fails_at` is exactly `SITE`. | `--rho 0.03`: `Call_on_list` true. |
| K4 | The checker catches a wrong block. | `check_list.py` on K1's record with the example's block put in as `Diplotype_list`: exit 0, line `agree`. | Five broken inputs, exit 1 each time: the last name dropped from `Fits`; `Fit[Copies]` of `Described[0].Weakest_site` times 0.999; a key `Frequency` added; `Called` of `g.42126938C>T` in `Caller_sites` raised by 1; the record without its `Diplotype_list` key (line `NO BLOCK`). |
| K5 | The comparison of runs catches a change. | Three good arms, each `differences 0` and exit 0. `twice`: two copies of the plain folder. `flag`: the plain folder against the flagged folder. `noflag`: the old-style folder against the plain folder. | Each is reported, with exit 1. `twice`: one byte changed in the JSON of the copy; one byte changed in its TSV. `flag`: `Genotype` changed in the flagged copy; `Filter` changed; the TSV changed by one byte; `Diplotype_list` moved to the end of the record; another `Flags` field flipped. `noflag`: `Genotype` changed in the new copy; the TSV changed by one byte; `Flags.diplotype_list` missing in the new copy; `Flags.diplotype_list` true in the new copy; another `Flags` field flipped; two keys of the record swapped. All three modes: two empty folders give `samples 0` and exit 1. |
| K6 | The mixed-in-DNA number matters. | `SITE` = `21,79`: `Call_on_list` true. | `--mix 0`: `Call_on_list` false. |
| K7 | The scope check is what stops other shapes. | The K1 record with `Total_CN` 5 and `CNV_group` `cn3`: `no_list`, reasons `total_cn`, `cnv_group`. | `--no-scope`: not `no_list`. |
| K8 | The read-pair step is what shortens the list. | `*1`+`*27` exact, `Variants_called` = [`g.42126938C>T`], call `*1/*27`: 11 names, the first `*1/*27`. With `Variants_called` = [] and call `*1/*1`: 56 names, none holding `*27`. `*27`+`*27` exact, the variant twice in `Variants_called`, call `*27/*27`: one name, `*27/*27`. The same with the variant once: 11 names, `*27/*27` not among them, `Call_on_list` false, `Fails_at_caller_sites` shows `Copies` 2 and `Called` 1. | `--no-caller-sites` on the second record: 95 names. `--no-caller-sites` on the fourth record: 95 names, `*27/*27` among them. |
| K9 | The same variants, split differently, show as a group. | `*1`+`*32` exact, call `*1/*32`: one group `*1/*32`, `*27/*41`, `*119/*162`; `Printed_by_caller` = [`*1/*32`]; `Chosen_by` `not_recorded`. With `Resolved_by` `resolver`: `Chosen_by` `resolver`. | The same counts with call `*2/*4`: `Printed_by_caller` empty, `Chosen_by` null, `Call_on_list` false. |

For K5 the records need the full key set the comparison reads. The plain record is K1's record plus, at the
end and in this order: `Flags` (`{"het_check": false, "diplotype_list": false}`), `Filter` (`"PASS"`),
`Tool_commit` (`"new"`) and the four trust keys (`No_call`, `Repair`, `CN_evidence`, `Structure_vote`, each
`null`). The flagged record is the plain one with `Flags.diplotype_list` true and the example's block as
`Diplotype_list` directly before `No_call`. The old-style record is the plain one with `Flags` =
`{"het_check": false}` and `Tool_commit` = `"old"`. Each folder holds one `s.json` (`{"s": record}`) and one
`s.tsv` with a line of made-up text.

- [ ] **Step 4: Run the controls and keep the output**

```bash
cd /home/parlar_ai/dev/cyrius-rs-candidate-set
python3 -P -B experiments/candidate-set/controls.py > experiments/candidate-set/controls.txt; echo "exit $?"
grep -c " -> ok" experiments/candidate-set/controls.txt; grep -c "FAILED" experiments/candidate-set/controls.txt
```

Expected: `exit 0`; no `FAILED` line. If a broken arm does not fail the way the table says, the control is
`FAILED`: stop and find out why. Do not change the table to match.

- [ ] **Step 5: Commit (two commits)**

```bash
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set add cyrius-rs/examples/diplotype_list_counts.rs experiments/candidate-set/compare_runs.py experiments/candidate-set/controls.py
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set commit -m "code: diplotype list — the example program, the comparison of runs, the controls script

Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set add experiments/candidate-set/controls.txt
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set commit -m "controls: diplotype list — K1 to K9, each with an arm broken on purpose

Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
```

---

### Task 8: The look at 63 real samples

This is a look, not a proof. The same 63 samples and their counts were seen in November. What this task can
show: the flag changes nothing else on real data, the two programs agree on real data, and how long the
lists are. It cannot show how often the truth is on the list for new samples.

**Do not start before Task 7 is committed.** The reading below is locked by this plan's commit. The two
scripts are written, tried on made-up input and committed (Step 1) before any real sample is run (Step 3).

**Files:**
- Create: `experiments/candidate-set/run_63.py`, `experiments/candidate-set/read_result.py`
- Create: `experiments/candidate-set/RESULT.md`, `experiments/candidate-set/look63.tsv`
- Outside the repo (not committed): `/home/parlar_ai/cyrius-research/candidate-set/look63/` (the four run
  folders and `check.txt`), `/home/parlar_ai/cyrius-research/candidate-set/old-build/` (a worktree of master
  `2a69988`)

**Interfaces:**
- Consumes: `compare_runs.py` and `check_list.py`; the caller binary of this branch; the example program of
  Task 7 (for the try-out only); `list_model.genotype_key`, `list_model.genotype_name`.
- Produces: `run_63.py OLD_BIN NEW_BIN OUT_ROOT`; `read_result.py RUN_DIR TRUTH_TSV CHECK_TXT OUT_TSV`;
  `look63.tsv`, one row per sample: `sample, status, n_fits, fit_before_caller_sites, call_on_list,
  truth_on_list, n_same_variants_groups, phenotype_of_listed, check`. No read count is written to it.

- [ ] **Step 1: Write the two scripts, try the reading on made-up blocks, commit**

Create `experiments/candidate-set/run_63.py`. Start from the November script
(`git -C /home/parlar_ai/dev/cyrius-rs-candidate-set show feat/rule-out:experiments/rule-out/run_63.py`) and
change exactly this:

1. The docstring names this plan.
2. `NEVER = ("NA07056", "NA21781", "HG00423")`.
3. In `main`, `["--rule-out"]` becomes `["--diplotype-list"]`, twice.

Everything else stays: the sample list is `experiments/d43-pass/q_samples.tsv` without NA07056 (63 samples,
asserted), the BAMs are `/home/parlar_ai/dev/cyrius-rs/benchmark/<sample>_pgx_regions.bam` (read only), the
flags are `--strand-bias-all --fuzzy-match --changepoint-hybrid --het-check`, `--evidence-table` and
`--zone-filter` are refused, and a run folder is never written over.

Create `experiments/candidate-set/read_result.py`. It reads the run folder `RUN_DIR` (one `<sample>.json`
per sample), the columns `sample` and `truth` of `TRUTH_TSV`, and the checker's lines in `CHECK_TXT`. It
writes `OUT_TSV` with the columns of "Produces" and prints the eight counts of Step 5, and nothing else. It
never prints or writes a read count. `call_on_list` and `truth_on_list` are `yes` or `no`, and `-` for a
sample with `no_list`. `check` is `agree` when the sample has exactly one line in `CHECK_TXT` and that line
ends in `agree`; else `DIFFERS`.

Try it on made-up input before any real sample is run:

```bash
cd /home/parlar_ai/dev/cyrius-rs-candidate-set && T=$(mktemp -d) && mkdir "$T/run" && python3 -P -B - "$T" <<'EOF'
import json, subprocess, sys
sys.path.insert(0, "experiments/candidate-set")
import test_list_model as t
root = sys.argv[1]
c, toks = t.exact(("*2", "*4"))
recs = {"good": t.record(c, toks, "*2/*4"),
        "fails": t.record(dict(c, **{t.SITE: "40,0"}), toks, "*2/*4"),
        "cn3": t.record(c, toks, "*2/*4x2", Total_CN=5, CNV_group="cn3")}
json.dump(recs, open(root + "/in.json", "w"))
out = subprocess.run(["cyrius-rs/target/release/examples/diplotype_list_counts", root + "/in.json"],
                     capture_output=True, text=True, check=True).stdout
blocks = json.loads(out)
with open(root + "/truth.tsv", "w") as truth, open(root + "/check.txt", "w") as check:
    truth.write("sample\tcall\ttruth\tfilter\n")
    for name, rec in recs.items():
        json.dump({name: dict(rec, Diplotype_list=blocks[name])}, open(f"{root}/run/{name}.json", "w"))
        truth.write(f"{name}\t*2/*4\t*2/*4\tPASS\n")
        check.write(f"{name}\t{blocks[name]['Status']}\tagree\n")
EOF
python3 -P -B experiments/candidate-set/read_result.py "$T/run" "$T/truth.tsv" "$T/check.txt" "$T/look.tsv"; cat "$T/look.tsv"
```

Expected counts for the three made-up samples `good`, `fails` and `cn3`:

1. `several_fit` 1, `none_fits` 1, `no_list` 1 with the reasons `total_cn, cnv_group`.
2. `Call_on_list` false: 1, the sample `fails`.
3. Truth on the list: 1 of the 2 samples with a list; not on it: `fails`.
4. `one_fits`: 0 samples.
5. Length of `Fits`: median 4, largest 8, at most ten: 2.
6. `Fit_before_caller_sites` larger than the list: 1 sample (`good`, 9 against 8); equal to 1: 0 samples.
7. `Same_variants`: 0 samples with a group.
8. `Phenotype_of_listed` among the `several_fit` samples: one value, once.

The table has three rows and no read count. If the script prints something else, fix the script, not these
numbers.

```bash
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set add experiments/candidate-set/run_63.py experiments/candidate-set/read_result.py
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set commit -m "code: diplotype list — the run and reading scripts of the 63-sample look

Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
```

- [ ] **Step 2: Build the two binaries**

```bash
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set worktree add --detach /home/parlar_ai/cyrius-research/candidate-set/old-build 2a69988
cd /home/parlar_ai/cyrius-research/candidate-set/old-build/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo build --release
cd /home/parlar_ai/dev/cyrius-rs-candidate-set/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo build --release
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set status --short
```

Expected: both build; the last command prints nothing (the new binary is built from committed code).

- [ ] **Step 3: Run**

```bash
cd /home/parlar_ai/dev/cyrius-rs-candidate-set
python3 -P -B experiments/candidate-set/run_63.py \
  /home/parlar_ai/cyrius-research/candidate-set/old-build/cyrius-rs/target/release/cyrius-rs \
  /home/parlar_ai/dev/cyrius-rs-candidate-set/cyrius-rs/target/release/cyrius-rs \
  /home/parlar_ai/cyrius-research/candidate-set/look63
```

Expected: four lines, each `<run>: 63 JSON files, 0 failed []`.

- [ ] **Step 4: The five gates**

```bash
cd /home/parlar_ai/dev/cyrius-rs-candidate-set && L=/home/parlar_ai/cyrius-research/candidate-set/look63
python3 -P -B experiments/candidate-set/compare_runs.py noflag $L/old_noflag $L/new_noflag
python3 -P -B experiments/candidate-set/compare_runs.py flag $L/new_noflag $L/new_flag_a
python3 -P -B experiments/candidate-set/compare_runs.py twice $L/new_flag_a $L/new_flag_b
for f in $L/new_flag_a/*.json; do python3 -P -B experiments/candidate-set/check_list.py "$f"; done > $L/check.txt
grep -c "agree$" $L/check.txt; grep -vc "agree$" $L/check.txt
grep -l "internal_error" $L/new_flag_a/*.json | wc -l
```

| Gate | Passes when |
|---|---|
| G1, rule 8 | `noflag: samples 63  differences 0` |
| G2, display only | `flag: samples 63  differences 0` |
| G3, same bytes twice | `twice: samples 63  differences 0` |
| G4, the second program | the two counts are `63` and `0`: 63 lines end in `agree`, and no other line is there (no `DIFFERS`, no `INVARIANT`, no `NO BLOCK`). |
| G5, no crash | the last command prints `0` |

If a gate fails: the result page says FAILED in its first line. Nothing is patched inside this task. The
cause is found first (superpowers:systematic-debugging). When the two programs differ, the section "The
block, field by field" decides which one is wrong; a change to `list_model.py` is its own commit and says
why. A fix is its own `code:` commit, then all of Task 8 from Step 2 runs again into a new folder
(`look63_run2`), and the page reports both runs.

- [ ] **Step 5: The reading (locked now; nothing here passes or fails)**

```bash
cd /home/parlar_ai/dev/cyrius-rs-candidate-set && L=/home/parlar_ai/cyrius-research/candidate-set/look63
python3 -P -B experiments/candidate-set/read_result.py $L/new_flag_a experiments/d43-pass/q_samples.tsv $L/check.txt experiments/candidate-set/look63.tsv
```

It prints these counts, and nothing else:

1. Samples per `Status`; for `no_list`, the reasons.
2. `Call_on_list` false: how many, and which samples.
3. Truth on the list: the truth's key is `list_model.genotype_key(truth)` (`*A(*B)` reads as `*B`); it is
   on the list when `list_model.genotype_name` of that key is in `Fits`. How many of the samples with a
   list; which are not.
4. Of the `one_fits` samples: in how many the one diplotype is the truth.
5. The length of `Fits`: median, largest, how many have at most ten.
6. The read-pair step: in how many samples `Fit_before_caller_sites` is larger than `len(Fits)`; how many
   samples have `Fit_before_caller_sites` = 1.
7. `Same_variants`: how many samples have a group; how often each `Chosen_by` value shows.
8. `Phenotype_of_listed` among the `several_fit` samples: how many of each value.

Predictions, written before the run. Each is PREDICTED, not run.

| What | Predicted | From |
|---|---|---|
| `no_list` | 0 | all 63 were plain two-copy calls in November |
| `Fit_before_caller_sites` = 1 | 14 | November: one left 14. The counts at a few sites may have changed since (three merges into master), so this can be off by a few. |
| `one_fits` | 31 | design page section 6: 14, plus 17 whose extra diplotypes came only from the read-pair sites |
| `Call_on_list` false | 0 | November: 63 of 63 were left by the panel sites. Not certain: the read-pair step is new here, and a call made by the fuzzy match or by a rule need not carry exactly the variants in `Variants_called`. |
| truth not on the list | 0 | November: 0. Not certain: the read-pair step can drop the truth when the caller's count at such a site is wrong. |

A missed prediction is written on the result page as "predicted X, found Y", with the samples named. The
cause is looked up in the blocks themselves, never in the reads. No number of the rule is changed.

- [ ] **Step 6: Write the result page and commit**

Create `experiments/candidate-set/RESULT.md`. Its first line: PASSED or FAILED for the five gates together,
then on the same line `truth not on the list: N of M samples with a list; call not on the list: N`. Then
the five gates with the printed lines; the eight counts; the table of predictions against findings; the
limits of this plan; and the answer to "would we build it this way again?". The page is short and uses
short sentences.

```bash
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set add experiments/candidate-set/RESULT.md experiments/candidate-set/look63.tsv
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set commit -m "result: diplotype list — the look at 63 two-copy samples: gates and counts

Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
```

- [ ] **Step 7: Clean up and hand back to the owner**

```bash
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set worktree remove /home/parlar_ai/cyrius-research/candidate-set/old-build
```

Then stop. Nothing is merged and nothing is pushed. The owner gets the result page and three questions:
merge `feat/candidate-set` into local master or not; delete the old walk `rule_out::judge` or keep it; which
shape comes next (design page, section 5).

## Limits, stated before anything is built

- **The list can miss the truth.** When reads are lost in mapping at high depth. When today's caller has the
  shape wrong. When the caller's count at a read-pair site is wrong (its routine gives 0 copies without a
  mark when it cannot decide). When the diplotype is not in the table. So the block is marked exploratory
  and never sets the Filter.
- **The variant g.42130655-42130656insA** is judged by the rule from its panel counts. No sample with a
  `*15`-type insertion has been run through it. Not tested.
- **`Chosen_by` can say `not_recorded`.** Today's caller does not record two of its narrowing steps.
- **The filter that masked a site is not named, and a masked site carries no mark.** The raw count and the
  caller's own count are shown; the reader has to see that they disagree.
- **The phenotype fields are not worked out a second time.** They come from the caller's own functions and
  are tested against those functions.
- **Lists are long at 30x.** A made-up `*1/*1` at depth 40 lists 56 diplotypes, because one spread number
  serves every kind of site and 0 alt reads of 40 still fits "1 of 4 copies" at a homology site. This is
  the rule as agreed. Making it sharper is its own measured step, not part of this plan.
- **Sub-alleles are folded.** Which sub-allele fits is not shown.
- **No text view.** The block is JSON only in version 1.
- **The 63-sample look proves little.** Seen counts; 25 of the samples were used to fit the model's numbers.
  All 63 are plain two-copy calls, so on real data rule 8 is checked for that shape only; other shapes are
  covered by the simulated samples of `whole_output.rs`.
- **What the cut-off means:** if the model is right, the truth is dropped in at most about 1 in 100 two-copy
  samples. Not proven.
- **Sites are judged as if separate**, though most fragments count at two or more sites. Mixed-in DNA is
  allowed up to 3 % always.
- **Six table rows can never be on a list:** the rows with `exon9gc` (`*4.013`, `*36`, `*36.004`, `*36.005`,
  `*83`, `*141`).
- **A read-pair site where `Raw` and `Called` disagree gives no warning.** Both are shown, nothing more. The
  simulated sample shows it: `Raw` `50,50`, `Called` 0, status `one_fits`.
- **Listed diplotypes are not compared with each other** when today's call is not on the list.
- **A sample with reads at few panel sites gets a very long list** (one judged site, made-up: 9,870 names).
  There is no size cap on `Fits`.
- **Two walks side by side** (`rule_out::judge` and the new one) until the owner decides in Task 8.
- **Two count models side by side** (this rule and the ranking model of `--candidate-ranking`), as the
  design page says. Not changed here.

## Fixes are tagged

A fix made while building names the choice of this plan it patches (S1 to S6, O1 to O14), in its commit
message. When one choice has three patches, building stops and that choice goes back to the owner.
