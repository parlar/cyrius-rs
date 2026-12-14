# Diplotype List Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or
> superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** With the new flag `--diplotype-list`, the caller adds one JSON block, `Diplotype_list`, to a sample's
record: every diplotype (the pair of star alleles, like `*2/*4`) that still fits the read counts at the panel
sites and the caller's own counts at the three read-pair sites, each one described and compared with today's
call. It is display only. It changes no call and no Filter.

**Architecture:** The rule that says "this copy count does not fit these read counts" already exists on branch
`feat/rule-out` (`cyrius-rs/src/caller/rule_out.rs`, November 2026). It comes over unchanged. A new module,
`cyrius-rs/src/caller/diplotype_list.rs`, walks all 21,528 two-copy pairs of star-table rows with that rule,
keeps every pair that fits, and builds the block. A Python program, already written
(`experiments/candidate-set/list_model.py`), works the same block out a second time from the caller's JSON
alone; the two must agree.

**Tech Stack:** Rust (edition as in `cyrius-rs/Cargo.toml`, MSRV 1.85), `serde_json` (with `preserve_order`),
`indexmap`, `statrs`, `regex`; Python 3 with scipy and numpy for the second program. No new dependency.

Design page (the spec): `docs/design/2026-12-10-candidate-set.md` (commit `cdd8c78`). Where this plan and the
page differ, this plan decides. The five places are listed after the two revision sections below, and a note
at the top of the page points here.
Working folder: the git worktree `/home/parlar_ai/dev/cyrius-rs-candidate-set`, branch `feat/candidate-set`.

## Revision 2 (2026-12-11), after the owner's review

The first text of this plan (commit `7452943`) was reviewed before any code. The review had seven findings.
Each was checked on made-up counts or in the code. Each held. Each is fixed here. Nothing was built on the
first text.

| # | Finding | What changed | Where |
|---|---|---|---|
| R1 | The two programs could name different weakest sites. The Python tail took the upper tail as 1 minus the lower, and equal fits come out with different last digits. | The Python tail sums both tails, as the Rust one does. Fits that differ by float noise only count as tied; a tie goes to the earlier site or pair. | O15; "Ties"; Task 5 |
| R2 | A list of one could rest on the caller's count at a read-pair site, with nothing saying so. | The `Note` says it. `In_words` says how many fitted before that step. The 1-in-100 meaning of the cut-off is limited to the panel sites. | O1; `In_words`; Limits |
| R3 | `Chosen_by` credited a step with a choice inside a group whose other members that step may never have seen. | The step is shown once, for the call as a whole (`Call_narrowed_by`), with that limit stated. | O2 |
| R4 | The design's mark for a site masked by the strand test had been dropped, for a reason that was wrong. | Site records carry `Masked`; the block lists `Sites_masked`. | O4; Tasks 3 and 5 |
| R5 | It was not said what a call with one option on the list and one off means for `Separation`. | Said, and pinned in a test. | O9; Task 6 |
| R6 | The sentence could name a site without reads as the site that separates two diplotypes. | That sentence needs a read at the site. Without one it says the site has no reads. | `In_words`; Task 6 |
| R7 | The comparison of runs compared parsed values, so a change in the order of nested keys passed. | It compares bytes, after taking out only the allowed differences. | O16; Task 7 |

Before its commit this revision was read by four fresh readers (2026-12-11). They found no blocker and 19
points. Each was checked the same way. What they changed:

| # | Point | What changed | Where |
|---|---|---|---|
| R8 | When the read-pair step alone left no diplotype, the sentence said that the reads fit none. | The count sentence names the read-pair step in that case. | `In_words`; Task 6 |
| R9 | The tie rule had an absolute part, so two tiny fits that are far apart counted as tied, and the call's failing pair was picked by table order. | The tolerance is relative at every size of fit. Measured again with the real `rule_out::tail`. | O15; "Ties" |
| R10 | The mark of a masked site had no test through the real call path. A wiring slip would have shown an empty list, and every check would have passed. | A whole-output test on a made-up BAM with one alt read at a noisy site. It was run in a throwaway build, and it fails when the wiring is broken on purpose. | Task 5; Limits |
| R11 | The tie rule and the choice of a pair were pinned at one of their three places only. | Two more tests, in both programs: the best pair of a diplotype, and the call's failing pair. | Task 5 |
| R12 | The checker could not be told a changed model number. Control K4 judged by exit code only, which a crash also gives. Key order inside entries and the handling of types were not spelled out. | All spelled out. | Tasks 1 and 7 |
| R13 | A listed diplotype that differs from the call only at sites without a read said nothing about it, unless exactly two fit. | Its entry says so in `Separation` (the value is named `no_reads_at_listed_sites` since Revision 3, R16). | "`Separation`"; Task 6 |
| R14 | Smaller points: `Total_CN_raw` in the shared struct; no counts with the scope switch off; gaps in the byte recipes; what "with a list" means in the reading; a masked site the caller could not call. | Fixed in place. | "What the block reads"; Tasks 3, 7, 8; Limits |

## Revision 3 (2026-12-11), after the owner's second review

Revision 2 (commit `e262bc2`) was reviewed again before any code. The review had four findings. Each was
reproduced on made-up counts or read in the text. Each held. Each is fixed here. Nothing was built on
Revision 2.

| # | Finding | What changed | Where |
|---|---|---|---|
| R15 | The order of the site file could decide whether a pair fits. The cut-off met the fit at the first near-tied site, not the pair's smallest fit. With the cut-off set at the higher of two tied fits, one diplotype fitted in one order of the two sites and not in the other. | The cut-off meets the pair's smallest fit, bit for bit. The tie rule only picks which site or pair is shown. A test in both programs puts the cut-off at each of two tied fits and lets the two sites change places. | O15; "How a pair is judged"; "Ties"; Task 5 |
| R16 | `Separation` and the last sentence said more than the comparison knows. `Differs_from_call` lists a site only when the two sets of copy counts share no value, so a difference that depends on the sub-allele is not in it. In a made-up case the call was (1, 0) or (0, 1) at two sites with reads and the other diplotype (0, 0). The block said the two differ only at a third site, one without reads. | The value is `no_reads_at_listed_sites` and says just that. The sentence names "the one site where `<d>` is certain to differ" and no longer says "only". The limit is stated and its size measured on made-up counts. A test in both programs pins the made-up case. | S5; O11; "`Separation`"; `In_words`; Task 6; Limits |
| R17 | The list of changed statements said that taking the read-pair sites from the caller does bring the predicted samples to `one_fits`. That is a prediction (Task 8: 31 samples), not a result. | Both lists say what the block reports when the read-pair step leaves one diplotype, and that the count is still a prediction. | the next section; the note on the design page |
| R18 | The test of the tiny tail passed with the old subtracting tail. Its tolerance had an absolute part, which takes 0 for an expected 2.2e-23. | Every comparison of numbers is relative at every size: in the tests of both programs, in the checker and in the pinned whole-output test. The measurement behind the tie rule covers it. | "Measured starting facts"; Tasks 1, 3 and 5 |

Before its commit this revision was read by four fresh readers (2026-12-11). They found no blocker and 22
points, two of them major. Each was checked on made-up counts or in the text. One was not run again: a list
of nine more broken versions that pass the tests of the second program ("Measured starting facts"). What
the points changed:

| # | Point | What changed | Where |
|---|---|---|---|
| R19 | Limits said that `Differs_from_call` is complete whenever `Pairs_fit` equals the number of names in `Fits`. That is false for a call with two or more options: a diplotype can differ from each option at another site, and then no site is listed. | The claim is limited to a call with one option on the list. The text says what a listed site means for a `;` call. Count 10 of Task 8 counts such calls as well. A test in both programs pins a made-up case. | "`Differs_from_call`"; "`Separation`"; Limits; Tasks 5, 6 and 8 |
| R20 | The conditions of R16 were pinned from one side only. Four versions of the second program broken on purpose passed every test: "any listed site without reads" for "every"; "no alt read" for "no read", in the entry and in the sentence; the sentence naming the first of several listed sites. The union over the call's options, "share no value" and the value `no_single_site` were not pinned either. | Two more tests in the second program, three in the Rust text, and one test made longer in both. Ten more broken versions were run. Each makes a test fail. | Tasks 1, 5 and 6; "Measured starting facts" |
| R21 | The measured size of the limit of S5 had no committed script, and its wording could be read in several ways. | The script and its output are committed with this plan (`unlisted_differences.py`, `unlisted_differences.out`). Limits gives the definition the script uses. | Limits; Global Constraints; "File structure" |
| R22 | Wording. "Ties" and Task 5 said the smallest fit is never taken as a plain minimum, against the cut-off rule of R15. One measured fact named the wrong tests. One limit gave a value of the second program as if the Rust build had shown it. Smaller points. | Fixed in place. Two scope reasons that no test of the second program reached are reached now. Control K4 has a seventh broken input: a tiny fit set to 0. | "Ties"; Tasks 1, 3, 5 and 7; "Measured starting facts"; Limits |

R16 is the third fix on one choice of this plan: how a listed diplotype is compared with today's call (S5;
R6 and R13 were the first two, and R19 is about the same choice). The owner's rule is that such a choice goes
back to the owner. The question goes to the owner in the hand-over of this revision: keep S5 with its limit
stated, or compare table pair by table pair and option by option. This text keeps S5 as it is, with its
limit stated and measured (Limits).

**Owner, 2026-12-14:** Revision 3 approved as written. On S5 the owner chose A: keep the per-site comparison
with its limit stated. The build runs with helper agents, one task at a time. From this date the session runs
as Claude Opus 5.5, so commits end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in place of
the line written in the commands below.

## What Revisions 2 and 3 change in the design page

Five statements of the page no longer hold as written:

- Sections 4 and 8, "the step that chose it" per group: the step is shown once, for the call
  (`Call_narrowed_by`, choice O2).
- Section 6, taking the read-pair sites from the caller "should bring them to `one_fits`": how many samples
  that brings to `one_fits` is still a prediction (Task 8). What this plan adds is what the block reports
  then: when the read-pair step leaves one diplotype, that one rests on the caller's counts at those sites,
  and the block says so (choice O1).
- Section 7, "the truth is dropped in at most about 1 in 100 two-copy samples": this covers the panel sites
  only, not the read-pair step (Limits).
- Section 4, "compared with today's call, when it is on the list": one on-list option of a `;` call is enough
  (choice O9).
- Section 4, the sketch's sentence "Only 100C>T separates them": the sentence names the one site where the
  other diplotype is certain to differ from the call. It does not say "only", because the two can also
  differ at a site in a way that depends on the sub-allele (choice O11, Limits).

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
  `plan:` (this file and the six files of its arithmetic: `list_model.py`, `test_list_model.py`,
  `plan_numbers.py`, `plan_numbers.out`, `unlisted_differences.py`, `unlisted_differences.out`), `code:`,
  `controls:`, `result:`. A `plan:` and a `result:` commit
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
| S2 | Rule-8 test from day 1 | `cyrius-rs/tests/whole_output.rs`: the pinned record gets only the new `Flags` field; test 4 gets a 7th case for the flag; two new tests: one pins the block on the simulated sample, one checks `no_list` on a sample without a call (Task 3). A third, in Task 5, sends a sample with a strand-masked site through the whole call path. |
| S3 | How `rule_out.rs` comes over, what it may see | Cherry-pick `fe3dad3` (opens four helpers and one field to the crate), then take the file from `feat/rule-out` unchanged. The old flag `--rule-out` and the old example program do not come over. The new module reads only: the finished call's fields listed under "What the block reads", the star table, the two site files, and the function table. |
| S4 | The variant g.42130655-42130656insA | The rule judges it from its own panel counts, as in November. The caller's own count there is shown next to it (`Called`). |
| S5 | Differences at main-allele level | A listed diplotype is a pair of main alleles (sub-alleles folded, `*4.013` kept). Its copy count at a site is a set: the counts over all its fitting table pairs. It "differs from today's call at a site" only when the two sets share no value. So `Differs_from_call` holds the sites where the two differ whatever their sub-alleles. A difference that depends on the sub-allele is not in it (Limits). |
| S6 | Where the block sits | After `Evidence`, before the trust keys (`No_call`, `Repair`, `CN_evidence`, `Structure_vote`), which stay last. The key is absent without the flag. |

Further choices made here. The owner has not seen these before this plan.

| # | Choice | Why |
|---|---|---|
| O1 | The three read-pair sites (`g.42126938C>T`, `g.42127526C>T`, `g.42127556T>C`): a pair is kept only if its count of each of the three equals the count of that token in the call's `Variants_called`. `Variants_called` is the list after the matcher's own rules (one of them can add `g.42127556T>C`), so `Called` is the caller's final count, not the raw value of the read-pair routine. The block says that its list rests on these counts: always in the `Note`, and in `In_words` whenever the step removed a diplotype. | Design section 4. The rule cannot read these sites. The model judges nothing there, so what the cut-off means (Limits) does not cover this step. |
| O2 | "The step that chose" is shown once for the call, not per group: `Call_narrowed_by` is `read_backed_phasing` (`Resolved_by` = `fragment_phase`), `resolver` (`Resolved_by` = `resolver`), `rare_allele_rule` (`Call_info` = `pick_common_allele`), else `none_recorded`. A `Same_variants` group shows only which of its diplotypes the caller printed. (The design said "with the step that chose".) | The resolver and read-backed phasing work on the caller's own short list, the `;` options of the call (`main.rs` lines 1285 to 1345). The groups come from the walk over the whole table. So a step may never have seen a group's other members, and naming it as the one that chose inside the group would claim too much. Also, today's caller leaves no trace when its two-copy phase rule or a partial rare-allele filter narrowed a call. Recording that needs a change inside the call path, which is its own decision. So `none_recorded` can show. |
| O3 | `none_fits`: no diplotype is suggested. November's `Closest` field does not come over. | Contract rule 3. |
| O4 | A site that a strand test of today's caller emptied says so. Its site record has `Masked` = the test's name (`strand_bias_all` or `noisy_var_strand_filter`, the names `--candidate-ranking` uses), and the block lists all such sites in `Sites_masked`. The rule still judges the raw counts. The marks come from three lists of alt counts the call path always holds (before any strand test, after `--strand-bias-all`, after the noisy-site test). They are not in the JSON record, so the call carries them to the block in a new field, `D6Call.strand_masked`, filled only with the flag. The second program cannot work them out from the record: it takes `Sites_masked` as given and checks that every mark follows from it (I13). So it does not check the list of masked sites itself. That is the job of the unit test of `masked_sites` and of a whole-output test that sends one alt read at a noisy site through the real call path (Task 5). Only target sites can be masked: homology sites and the read-pair sites have no strand test. | Design section 7: "Where today's caller masked reads (strand test), the site says so." The first text of this plan dropped the mark. The review showed that the counts it needs are there (`main.rs` lines 800, 1156 and 1161). |
| O5 | Version 1 has no text view under `--print`. JSON only. | Smallest whole design. |
| O6 | The display setting: ten diplotypes in all are described in full, today's call among them. Every on-list option of today's call is always described. Every fitting diplotype is always named in `Fits`. | Design section 4. It is a display setting, not a measured number. |
| O7 | A panic inside the list code gives `no_list` with reason `internal_error: ...`. The call is never touched. | Same guard as the `Evidence` block. |
| O8 | A new walk is written; the old walk (`rule_out::judge`) is not extended. It stays in the carried file as a reference. A unit test checks that the new walk, with the read-pair step off, keeps exactly what the old walk kept. (The design said the walk is reused.) | The old walk keeps one pair per diplotype and builds its own JSON; the list needs every fitting pair. Keeping the old one unchanged lets November's 63-sample result (truth never ruled out) carry over to the first step of the new walk. Two walks side by side is a debt; Task 8 asks the owner whether to delete the old one. |
| O9 | A call with several `;` options: `Call_on_list` is true only if every option is on the list. When some are and some are not, the sentence says "only partly on the list", and the comparison (`Is_call`, `Differs_from_call`, `Separation`) uses the options that are on the list. One on-list option is enough for the comparison. | The design says "not among the diplotypes that fit" and does not say what a `;` call means. |
| O10 | Listed diplotypes are compared with today's call only, not with each other. When no option of the call is on the list, `Differs_from_call` is `null` for all. | Design section 4 ("compared with today's call, when it is on the list"). Stated as a limit. |
| O11 | "`Call_on_list: false` is said first" is built as the order of the sentences in `In_words`. The sentence holds no fit numbers (the design's sketch had two). It has a sentence of its own for the read-pair step (O1). When that step alone left no diplotype, the count sentence names the step; it does not say that the reads fit none. Its last sentence names the one site where the other diplotype is certain to differ from the call, with the read counts there, or says that the site has no reads. It does not say "only" (the design's sketch did): the two can differ at more sites, depending on the sub-allele. | A JSON key has no "first". Whole numbers only, so both programs write the same text. The fit numbers are in the site records. |
| O12 | A call with no read at any panel site gets `no_list` with the reason `no_reads`. | Otherwise nothing is ruled out and thousands of diplotypes "fit". |
| O13 | The fixed `Note` also says: a fit is not the chance that a diplotype is right; the order of the list means nothing. | Design section 4 has both sentences in its sketch. |
| O14 | The phenotype comparison over the list has its own key name, `Phenotype_of_listed`. | The record already has a key `Clinical_equivalence` with another meaning (the `;` options of the call). |
| O15 | Fits that differ by float noise only count as the same number: `x` is tied with `y` when `|x - y| <= 1e-9 * |y|`. Wherever a smallest or a highest fit picks a site or a pair, the first one (in file order or walk order) that is tied with that value is taken. The tie rule only picks what is shown. Whether a pair fits is decided by its smallest fit itself, compared with the cut-off bit for bit, so the order of the site file never decides a fit. The Python tail sums both tails term by term, as `rule_out::tail` does. | Measured on made-up counts with the real `rule_out::tail` (2026-12-11): the two tails differ by at most 8 parts in a million million, at every size of fit down to 3e-86 (3,726 count sets, depth up to 2,000). Mirror counts such as `14,26` and `26,14` give fits that are equal on paper and differ in their last digits, in opposite directions in the two programs. Without the rule the two programs name different weakest sites. 1e-9 is more than 100 times that noise and far below a real difference. The tolerance is relative only: with an absolute part, two tiny fits that are far apart (1e-14 and 1e-20) would count as tied, and the call's failing pair would be picked by table order. It is a tolerance for float noise, not a tuned number: it is the relative part of the tolerance the checker already used. |
| O16 | The comparison of runs (rule 8 on real data) compares the JSON files as bytes, after taking out only the differences that are allowed. The field-by-field comparison stays, to name the field. | A comparison of parsed values does not see a change in the order of nested keys, in the text of a number or in spacing. Rule 8 says the bytes are the same. |

## What the block reads

From the finished call (the same values the JSON record shows): `Total_CN`, `CNV_group`, `Spacer_CN`,
`CNV_consensus`, `Exon9_CN`, `Genotype` (sorted, as in the JSON), `Variants_called`, `Variant_raw_count`,
`Uncallable_target_sites`, `Resolved_by`, `Call_info`. One thing the call holds that the JSON record does not
show: the target sites a strand test emptied (`D6Call.strand_masked`, choice O4). From data files: `star_table.txt` (as
`star_combinations.dstar`), `CYP2D6_target_variant_38.txt`, `CYP2D6_target_variant_homology_region_38.txt`,
`CYP2D6_haplotypes_functionality.txt`. Nothing else. It reads no BAM. (`Total_CN_raw` travels along inside
`CallView`, a struct shared with the evidence code. No part of the block reads it.)

## The block, field by field

`no_list` (no call, or a shape outside version 1):

```json
{"Status": "no_list",
 "Note": "exploratory; reads lost in mapping are not in the model; the caller's counts at the three read-pair sites are taken as they are; this is not a PASS; a fit is not the chance that a diplotype is right; the order of the list means nothing",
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
| `Status` | text | `none_fits` (0 in `Fits`), `one_fits` (1), `several_fit` (2 or more). It counts what is left after the read-pair step, so it rests on the caller's counts at those three sites (O1). |
| `Note` | text | Always the fixed text above. |
| `In_words` | text | One to four sentences from fixed templates (below). |
| `Shape` | text | Always `two_copies` in version 1. |
| `Cut_off` | number | `LEVEL`. A copy count is kept at a site when its fit is at least this. |
| `Model` | object | `{"Misread": 0.0004, "Spread": 0.023, "Mixed_in_max": 0.03}`. |
| `Pairs_tested` | whole number | Table pairs walked. 21,528 on the full table. |
| `Pairs_fit` | whole number | Table pairs that fit (panel sites and read-pair sites). |
| `Fit_before_caller_sites` | whole number | Diplotypes that fit the panel sites alone, before the read-pair step. |
| `Fits` | list of text | Every diplotype that fits, as `*a/*b`, in star-number order. The order means nothing. |
| `Call_on_list` | true/false | True only if every `;` option of today's call is in `Fits` (same main alleles). |
| `Call` | list | One entry per `;` option of today's call, in the order of the options: `Diplotype` (the option's text, trimmed), `In_table`, `On_list`. When in the table but not on the list, also `Fails_at` (site records with `Copies`, every panel site where that pair's fit is below the cut-off) and `Fails_at_caller_sites` (`Site`, `Raw`, `Copies`, `Called`). |
| `Call_narrowed_by` | text | The narrowing step today's call records: `read_backed_phasing`, `resolver`, `rare_allele_rule` or `none_recorded` (O2). It is about the call, not about a group. |
| `Described` | list | Ten diplotypes in all, today's on-list options among them, in `Fits` order. Each: `Diplotype`, `Is_call` (true exactly for an on-list option of the call), `Activity_score`, `Predicted_phenotype`, `Weakest_site` (a site record with `Copies`; never `null`, since a list needs at least one judged site), `Differs_from_call` (site records with `Copies` and `Copies_call` as lists; `[]` for a call option; `null` when no option of the call is on the list), and `Separation`, only on a non-call diplotype whose `Differs_from_call` holds no site with a read: `same_variants`, `no_single_site` or `no_reads_at_listed_sites`. |
| `Not_described` | whole number | `len(Fits) - len(Described)`. |
| `Phenotype_of_listed` | text | `n/a` when fewer than two fit. Else the caller's own comparison (`phenotype::clinical_equivalence`) over all of `Fits`: `same_effect`, `different_effect` or `unknown_effect`. |
| `Same_variants` | list | Groups of two or more listed diplotypes whose table pairs carry exactly the same variants, split differently over the two haplotypes. Each: `Diplotypes`, `Printed_by_caller`. |
| `Caller_sites` | object | For each of the three read-pair sites: `{"Raw": <count string or null>, "Called": <count in Variants_called>}`. |
| `Sites_judged` | whole number | Panel sites with at least one read. 159 at most. |
| `Sites_no_reads` | list of text | Panel sites with no read. They rule nothing out. |
| `Sites_masked` | list | The target sites where a strand test of today's caller set the alt count to 0, in file order. Each: `Site`, `By` (`strand_bias_all` or `noisy_var_strand_filter`). The rule judges their raw counts all the same (O4). |
| `No_counts` | list of text | Always `["exon9gc"]`. |

A **site record**: `{"Site", "Raw", "Alt", "Ref", "Of", "Fit", "Called", "Masked"}`. `Raw` is the caller's
count string, unchanged. `Of` is 2 at a target site and 4 at a homology site (two CYP2D6 copies plus two
CYP2D7 copies). `Fit` is three numbers: the fit of 0, 1 and 2 carrying copies. `Called` is how many times the
site's name is in `Variants_called`, or `null` when the site is in `Uncallable_target_sites`. `Masked` is
`null`, or the `By` of the site's entry in `Sites_masked`.

**Fit** is the two-sided tail probability of the alt-read count under a beta-binomial model, with the alt share
free to sit anywhere the copy count allows once up to 3 % mixed-in DNA is granted (`rule_out::tail`). Both
tails are summed term by term. It is not the chance that a diplotype is right.

**How a pair is judged.** Alleles are the star-table rows without `exon9gc`, sorted as text. Pairs are `(a, b)`
with `a <= b` in that order. At panel site `s` the pair's copy count `k` is the number of times the site's
name stands in the two rows together. The pair's **worst fit** is the smallest `Fit[k]` over the judged
sites, taken bit for bit. It is the number compared with the cut-off, and the number meant by "highest worst
fit" below. The pair fits the panel when its worst fit is at least the cut-off. So the order of the site file
never decides whether a pair fits. The pair's **worst site** is the first judged site, in file order, whose
`Fit[k]` is tied (see "Ties") with the worst fit. It is the site that is shown, nothing more: its own
`Fit[k]` can be larger than the worst fit in the last digits. (A list always has a judged site: with none,
the block is `no_list`.) The pair fits when it also passes the read-pair step (O1).

**How pairs become diplotypes.** A pair's diplotype key is `copy_multiset("a_b")`: main alleles, sorted. Per
key: the list of fitting pairs in walk order. The best pair of a key is the first pair, in walk order, whose
worst fit is tied with the highest worst fit among the key's fitting pairs. `Weakest_site` is the best pair's
worst site.

**The call's failing pair** (when a call option is in the table but not on the list): of all table pairs with
that key, take those that pass the read-pair step when there are any (all of them otherwise, and when the
step is off). Among these: the first, in walk order, whose worst fit is tied with the highest.

**Ties** (choice O15). `x` is tied with `y` when `|x - y| <= 1e-9 * |y|`, where `y` is the smallest (or the
highest) value looked for. As code: `fn tied(x: f64, y: f64) -> bool { (x - y).abs() <= 1e-9 * y.abs() }`, the
same as `list_model.tied`; `y` is always the smallest or the highest value. Fits that are equal on paper come
out with different last digits (counts `14,26` and `26,14` at two sites that each carry one copy), and not
the same way in the two programs. So which site holds the smallest fit, and which pair the highest, is
never picked bit for bit: the first one tied with it is shown. (The smallest fit as a number is taken bit
for bit. It is what meets the cut-off.) The tolerance is
relative at every size of fit: two tiny fits that are far apart are not tied. Two fits of exactly 0 are.
The tie rule picks only which site or pair is shown. It never decides whether a pair fits (see "How a pair
is judged").

**`Same_variants`.** Fitting pairs are grouped by the sorted list of all variants of both rows. A group with
two or more different keys is shown, its names in star-number order. The groups are ordered by comparing
their lists of names as plain text, name by name. `Printed_by_caller` holds the group's diplotypes that are
options of today's call.

**`Call_narrowed_by`** (choice O2), checked in this order: `Resolved_by` = `fragment_phase` gives
`read_backed_phasing`; `Resolved_by` = `resolver` gives `resolver`; `Call_info` = `pick_common_allele` gives
`rare_allele_rule`; else `none_recorded`. It does not look at the groups.

**`Separation`** stands on a described diplotype that is not a call option, when at least one call option is
on the list and its `Differs_from_call` holds no site with a read. There are two such cases. Its
`Differs_from_call` is `[]`: then it is `same_variants` when the diplotype sits in a group with a non-empty
`Printed_by_caller`, else `no_single_site`. (`same_variants` says that it carries the same variants as at
least one printed option of the call. With a `;` call it can still differ from the other options.) Or its `Differs_from_call` is not empty, but every site in it is
without a read (`Alt + Ref = 0`): then it is `no_reads_at_listed_sites`. In every other case the key is
absent. `Call_on_list` need not be true for this: one on-list option is enough (choice O9). `Separation`
says what the comparison knows and no more. `no_single_site` and `no_reads_at_listed_sites` do not say that
no read bears on the two: they can still differ at a site with reads, in a way that depends on the
sub-allele or on which option of a `;` call is the real one, and such a site is not listed (see
`Differs_from_call`).

**`Masked` and `Sites_masked`** (choice O4). The call path holds, per target site, the alt count before any
strand test (`a0`), after `--strand-bias-all` (`a1`) and after the noisy-site strand test of `call_cn_var`
(`a2`). A site is masked by `strand_bias_all` when `a0 > 0` and `a1 = 0`; else by `noisy_var_strand_filter`
when `a1 > 0` and `a2 = 0`. `Sites_masked` lists these sites in file order. No fit changes: the rule judges
the raw counts.

**`Described`.** Start with the call's keys that are on the list. Add keys in `Fits` order until there are
ten in all. Then put them in `Fits` order.

**`Differs_from_call`** looks at every panel site, also one without reads: the site is listed when the
diplotype's set of copy counts and the call's set share no value. The call's set at a site is the union
over its on-list options. So a listed site is one where the two are **certain to differ**: they differ there
whichever of their fitting table pairs (sub-alleles) is the real one. The list is not every way the two can
differ. A made-up example: the call's two table pairs carry (1, 0) and (0, 1) copies at two sites, and
another diplotype carries (0, 0). The two differ at one of the two sites for certain. But at each site alone
the sets {0, 1} and {0} share a value, so neither site is listed. A call with two or more options on the
list works the same way: a listed site is one where the diplotype differs from every such option. A made-up
example: the call is `*1/*2;*1/*3`, and `*2` and `*3` each carry one variant of their own. `*1/*1` differs
from the first option at one site and from the second at the other. It does differ from the call, but at no
one site for certain. Its list is `[]`, and its `Separation` is `no_single_site`.

**Star-number order.** A key is ordered by its sorted list of `(number, name)`, where the number is the text
after the star read as a decimal number (`*4.013` is 4.013); a name that is not a number sorts last.

**If this section and `list_model.py` disagree,** this section decides which is wrong. A change to
`list_model.py` is its own commit and says why.

**`In_words`.** Whole numbers only, so both programs can write it the same way.

- `no_list`: `No list: <reasons joined by ", ">.`
- The count sentence: `No diplotype in the table fits the read counts.` / `One diplotype fits: <d>.` /
  `<n> diplotypes fit.` One more form, for when none fits but `Fit_before_caller_sites` is above 0. Then the
  reads at the panel sites do allow some, and the first form would blame the reads. It is:
  `No diplotype in the table fits the read counts together with the caller's own counts at the three read-pair sites.`
- The read-pair sentence, only when `Fit_before_caller_sites` is larger than the number of names in `Fits`:
  `Before the caller's own counts at the three read-pair sites were applied, <m> fit.`, with `<m>` =
  `Fit_before_caller_sites`. It stands directly after the count sentence (choice O1).
- The call sentence: `Today's call <Genotype> is on the list.` (every option on the list) /
  `Today's call <Genotype> is only partly on the list.` (some options) /
  `Today's call <Genotype> is not on the list.` (none).
- Order: count sentence (with the read-pair sentence, when there is one), then call sentence. But when the
  call is **not fully** on the list the call sentence comes first (design page, section 6: it is said
  first). The sentences are joined by one space.
- A last sentence, only when exactly two fit, every option of the call is on the list, exactly one described
  diplotype is not the call, and its `Differs_from_call` holds exactly one site. When that site has a read:
  ` The one site where <d> is certain to differ from it is <site>: <alt> alt / <ref> ref.` When it has none:
  ` The one site where <d> is certain to differ from it is <site>, which has no reads.` The sentence does
  not say "only": the two can differ at more sites, depending on the sub-allele (see `Differs_from_call`).
- With no `Genotype`, or an empty one (possible only with the scope switch off, in the controls): `Call` is
  `[]`, `Call_on_list` is false, and there is no call sentence.

## The contract, tested from day 1

These hold for every block. They are tested in two places:

- **In Rust, from Task 3 on:** the test helper `check_block` (Task 3) checks I1 to I7 on every block that any
  unit test of the new module makes, on the keys the block has at that stage.
- **By the second program:** `experiments/candidate-set/check_list.py` (Task 1) checks all of I1 to I13 and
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
- **I9.** The block has exactly the keys of the table above, in that order, and so has every entry inside it
  (the key lists are in Task 1). No frequency is in it (rule 7). `Phenotype_of_listed` is `n/a` exactly when
  fewer than two fit.
- **I10.** `Is_call` is true exactly for the described diplotypes that are on-list options of the call.
  `Differs_from_call` is `null` for all when no option is on the list, and for none otherwise. `Separation`
  stands only on a non-call entry, and exactly when its `Differs_from_call` is `[]` (then `same_variants` or
  `no_single_site`) or holds only sites without a read (then `no_reads_at_listed_sites`).
- **I11.** Every diplotype in a `Same_variants` group is in `Fits`; `Printed_by_caller` is part of the group.
- **I12.** `Caller_sites.<site>.Called` equals the count of that site's name in the record's
  `Variants_called`.
- **I13.** `Sites_masked` holds only target sites of the panel, each once, in file order. Every `By` is
  `strand_bias_all` or `noisy_var_strand_filter`. The record's raw count of each has at least one alt read.
  A site record's `Masked` is the `By` of its site when the site is in `Sites_masked`, and `null` otherwise.
  `noisy_var_strand_filter` stands only on one of the caller's nine noisy sites (`call_variants::NOISY_VAR`),
  and `strand_bias_all` never on one of them: each test skips the other's sites.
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
- Numbers are compared with a relative tolerance at every size: `|got - expected| <= 1e-9 * |expected|`, so
  0 equals only 0. It is the tie rule's formula. Until Revision 3 the tolerance had an absolute part,
  `1e-12` (November's rule). With it a fit of 0 passed for an expected 2.2e-23, and the test of the tiny
  tail passed with the old subtracting tail (R18). Measured on 1,404 made-up count sets, with the real
  `rule_out::tail` built in a throwaway worktree (since removed): the Rust tail and the Python tail differ
  by at most 1.5 parts in a million million where the fit is 1e-12 or more (1,118 of them), and by less than
  1e-24 below that. The first Python tail (the upper tail as 1 minus the lower) was outside the old
  tolerance at 22 of the 1,404; it is replaced (choice O15).
- A second measurement of the two tails looked at the relative difference at every size of fit: 3,726
  made-up count sets, depth up to 2,000. The largest relative difference is 8 parts in a million million
  (7.5e-12), also among the 940 fits below 1e-12, the smallest of them 3e-86. No fit was exactly 0 in either
  program. So neither the tie rule (choice O15) nor the comparison of numbers needs an absolute part: the
  relative tolerance is more than 100 times the largest difference seen. A fit far below the cut-off (like
  4e-25) is checked as closely as one near it.
- With the first Python tail the two programs named different weakest sites on the broken arm of control
  K2 (`--level 0`), at `Described[4]` and `Described[6]`: the review's finding, reproduced. With the tail
  and the tie rule of Revision 2, and the cut-off rule of Revision 3, the Python walk fed with the real Rust
  tails gives the same block as the Python walk on 23 made-up records (K1; both arms of K2, K3 and K6; K9;
  two near-tie records; two flat records; the eight records of the two pair-choice tests; the two records
  of the sub-allele test; one record that the read-pair step empties). The Rust walk itself does not exist
  yet: that it agrees is PREDICTED.
- The cut-off test of Revision 3 (R15) was run on the Python walk fed with the real Rust tails. The real
  Rust tail gives 0.26473503571481416 for `26,14` and 0.2647350357148139 for `14,26`: tied, not equal, and
  the other way round than in the second program. With the cut-off at the higher of the two the pair is off
  the list in both orders of the two sites, and with the cut-off at the lower it is on the list in both. With
  the old rule (the shown site's fit at the cut-off) the pair is on the list in one of the two orders, so the
  test fails, as it must.
- Ten fit values are pinned in this plan: six in `close` calls of the Rust tests, two in the pinned block of
  `whole_output.rs` (4.16e-25 and 1.38e-08), and two in the tests of the second program only
  (0.007451843067882386 and 2.23e-23). Each was worked out with the real Rust tail. The largest relative
  difference to a pinned number is 3 parts in 10 million million (3.05e-13), the two tiny ones included. The
  relative tolerance of 1e-9 holds for each.
- The tests of the second program were run against 22 versions of it broken on purpose (a plain minimum
  for the worst site; a plain maximum for the best pair, in both its forms; the first pair as the failing
  pair; the read-pair step left out of that choice; the old tie rule; the old count sentence; no
  `Separation` for a difference without reads; no guard for missing counts; for Revision 3: the shown
  site's fit at the cut-off in place of the smallest fit; the old subtracting tail; the old last sentence
  with "only"; and, after the readers' check (R20): `no_reads_at_listed_sites` when any listed site is
  without reads; the same when no listed site has an alt read; the sentence saying "no reads" for a site
  with no alt read; the sentence naming the first of several listed sites; the call's set taken from its
  first option; the call's set taken as what its options share; a site listed when the diplotype has a
  count the call has not; `same_variants` in place of `no_single_site`; the scope reason `consensus_not_2`
  never given; `exon9_cn` never given). Each one makes at least one test fail.
- Not every broken version is caught. A reader listed nine more that passed the tests of the second program
  (not run again here): a call beyond the first ten not put into `Described`; `Same_variants` grouped by
  the set of variants, not by the sorted list; `*4.013` folded into `*4`; `*5` not skipped in a key; the
  tie tolerance at 1e-6; `Called` not looking at the uncallable sites; the fit at a site without reads set
  to 0.5; the second count sentence only above 1; the last sentence also when the call is partly on the
  list. They are not pinned here. The second program is not the product. A fault of that kind in it alone
  shows as a disagreement with the Rust build at the checker (Task 6 Step 4, the controls, gate G4). The
  same slip in both programs would not show there.
- The call path always holds the three lists of alt counts that the mark of a masked site needs
  (`var_alt_original`, `main.rs` line 800; `var_alt_after_sba`, line 1156; `var_alt` after `call_cn_var`,
  line 1161). The simulated sample of `whole_output.rs` has no alt read at any target site, so its
  `Sites_masked` is `[]` for certain.
- A second made-up BAM was run through the real call path in the throwaway worktree: the same reads, with
  the alt base of the noisy site `g.42127473C>T` in one read. A stand-in block showed only the marks. The
  raw count at the site is `1(0:1),49`, the call stays `*1/*1` PASS, the TSV is the same as without the
  flag, and the mark is `noisy_var_strand_filter`. With the three lists handed over in the wrong order on
  purpose, the mark was gone and the test failed. Task 5 pins this as a whole-output test. For that record
  the second program gives `one_fits`, `*1/*1`, with the masked site as the weakest site: PREDICTED for the
  Rust block.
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

The Rust text of Revision 3 (the tests, the wiring in `main.rs` and `types.rs`, `masked_sites`, the
example program) was compiled on 2026-12-11 in a throwaway worktree (since removed), with a stand-in for the
two functions this plan does not write out (the scope check, then `todo!()`). It compiled without an error,
and the clippy check showed only the stand-in's own unused imports. With the stand-in, the tests that need
no walk were run: lib 328 passed and 35 failed (363 in all), main 40 of 40 passed, `output_provenance` 14 of
14, `whole_output` 5 of 7 (the pinned block and the masked-site test need the walk), `rule_out` 17 of 17,
and `masked_sites_names_the_strand_test`. The 35 are the other tests of the new module (it has 36). Each of
the 35 stopped at the stand-in's `todo!()`. They were compiled, not run to the end: their expected values
are PREDICTED from the Python file. The masked-site test was run
with a fake block in place of the walk in the build of Revision 2, and its text has not changed since: its
mark, its raw count, the call and its rule-8 part passed on the real wiring. If the compiler still objects
to the wording of a test, fix the wording. Never change what a test checks, and never an expected value.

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
| `cyrius-rs/src/types.rs` | changed | One field in `FeatureFlags`; one field in `D6Call` (`strand_masked`). |
| `cyrius-rs/src/main.rs` | changed | The flag, the masked sites of a call, `diplotype_list_json` (panic guard), the insert into the record. |
| `cyrius-rs/src/caller/match_star_allele.rs` | changed | Three test literals of `FeatureFlags` get the new field. |
| `cyrius-rs/tests/output_provenance.rs` | changed | `FLAG_NAMES` 15 to 16. |
| `cyrius-rs/tests/whole_output.rs` | changed | Pinned `Flags` text; 7th case of test 4; three new tests: the block of the simulated sample, `no_list` on a sample without a call, and (Task 5) the mark of a strand-masked site on a second made-up BAM. |
| `cyrius-rs/examples/diplotype_list_counts.rs` | new | Runs the block on a caller JSON, with switches that break the rule on purpose (for the controls). |
| `experiments/candidate-set/list_model.py` | with this plan | The block worked out a second time (Python). |
| `experiments/candidate-set/plan_numbers.py`, `plan_numbers.out` | with this plan | Where this plan's expected values come from. |
| `experiments/candidate-set/test_list_model.py` | with this plan | Pins the second program's own numbers (23 tests, run). |
| `experiments/candidate-set/unlisted_differences.py`, `unlisted_differences.out` | with this plan | The count behind the limit of choice S5 (Limits), on made-up counts. |
| `experiments/candidate-set/check_list.py` | new | Compares a caller JSON's block with the second program; checks I1 to I13. |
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
  `Model.block(rec, star=None, use_scope=True, caller_sites=True, masked=()) -> dict` (`masked`: pairs
  `(site, test)`); `Model.panel` (list of `(name, homology)`); `Model.star` (allele -> list of variants);
  `list_model.genotype_key(text) -> tuple`; `list_model.order_key(key)`; `list_model.parse_count(text)`;
  `list_model.DESCRIBED_MAX`; `list_model.NOTE`; `list_model.MASKS` (the two test names);
  `list_model.NOISY_SITES` (the caller's nine noisy sites); `list_model.CALLER_SITES`.
- Produces: `check_list.py CALL.json [--no-caller-sites] [--no-scope] [--level X] [--rho X] [--mix X]`, exit
  code 0 only when it checked at least one block, every block agrees and I1 to I13 hold; 1 otherwise. One
  line per sample on stdout: `<sample>\t<Status>\tagree` or
  `<sample>\t<Status>\tDIFFERS: <first field that differs>` or `<sample>\t-\tNO BLOCK`. Also importable:
  `check_list.invariants(block, record=None, model=None) -> list[str]` (empty when all hold; I12 and the
  raw-count part of I13 need the record; `model` is the `list_model.Model` the block was made for, and
  `None` means the agreed numbers) and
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
    # Relative at every size: with an absolute part, 0.0 would pass for a tiny expected fit.
    return abs(got - want) <= 1e-9 * abs(want)


def test_table_sizes():
    assert len(M.panel) == 159 and sum(1 for p in M.panel if p[1]) == 19
    assert len(M.star) == 213 and sum(1 for t in M.star.values() if "exon9gc" in t) == 6
    assert M.level == 0.01 / 159 == 6.289308176100629e-05
    # The nine noisy sites are the caller's own list (`call_variants::NOISY_VAR`), in its order.
    import re
    src = open(os.path.join(REPO, "cyrius-rs", "src", "caller", "call_variants.rs")).read()
    body = re.search(r"pub const NOISY_VAR: &\[&str\] = &\[(.*?)\];", src, re.S).group(1)
    assert tuple(re.findall(r'"([^"]+)"', body)) == lm.NOISY_SITES and len(lm.NOISY_SITES) == 9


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
    assert close(w["Fit"][1], 0.007938417663665017) and close(call["Weakest_site"]["Fit"][2], 0.059974315540111046)
    assert w["Masked"] is None and b["Sites_masked"] == []
    d = other["Differs_from_call"]
    assert len(d) == 1 and (d[0]["Site"], d[0]["Copies"], d[0]["Copies_call"]) == (S100, [1], [2])
    assert call["Differs_from_call"] == [] and "Separation" not in other and "Separation" not in call
    assert b["In_words"] == ("2 diplotypes fit. Today's call *4/*65 is on the list. "
                             "The one site where *2/*4 is certain to differ from it is g.42130692G>A: 22 alt / 4 ref.")


def test_none_fits_shows_where_the_call_fails_and_suggests_nothing():
    over = {S100: "0,30", S1847: "15,15", S2851: "0,30", S4181: "0,30"}
    b = M.block(record(flat(30, over), [], "*1/*4"), star=TINY)
    assert b["Status"] == "none_fits" and b["Call_on_list"] is False and "Closest" not in b
    entry = b["Call"][0]
    assert (entry["In_table"], entry["On_list"]) == (True, False)
    assert [(r["Site"], r["Alt"], r["Ref"], r["Copies"]) for r in entry["Fails_at"]] == [(S4181, 0, 30, 1), (S100, 0, 30, 1)]
    assert b["In_words"] == "Today's call *1/*4 is not on the list. No diplotype in the table fits the read counts."
    assert b["Note"] == lm.NOTE == (
        "exploratory; reads lost in mapping are not in the model; "
        "the caller's counts at the three read-pair sites are taken as they are; this is not a PASS; "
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
    # The sentence says when the list rests on the caller's own counts at the read-pair sites.
    before = " Before the caller's own counts at the three read-pair sites were applied, 95 fit."
    assert once["In_words"] == "11 diplotypes fit." + before + " Today's call *1/*27 is on the list."
    assert never["In_words"] == "56 diplotypes fit." + before + " Today's call *1/*1 is on the list."
    assert bad["In_words"] == "Today's call *1/*27 is not on the list. 56 diplotypes fit." + before
    assert off["In_words"] == "95 diplotypes fit. Today's call *1/*1 is on the list."
    three = M.block(record(c, toks * 3, "*1/*27"))        # a count no table pair has: the step removes all 95
    assert (three["Status"], three["Fit_before_caller_sites"]) == ("none_fits", 95)
    assert three["In_words"] == ("Today's call *1/*27 is not on the list. No diplotype in the table fits the read "
                                 "counts together with the caller's own counts at the three read-pair sites." + before)
    assert three["Call"][0]["Fails_at"] == [] and len(three["Call"][0]["Fails_at_caller_sites"]) == 1


def test_same_variants_split_differently():
    c, toks = exact(("*1", "*32"))
    b = M.block(record(c, toks, "*1/*32"))
    assert (len(b["Fits"]), b["Fit_before_caller_sites"], b["Not_described"], len(b["Described"])) == (14, 51, 4, 10)
    assert b["Fits"][:3] == ["*1/*32", "*27/*41", "*27/*138"] and b["Fits"][-1] == "*119/*162"
    assert b["Same_variants"] == [{"Diplotypes": ["*1/*32", "*27/*41", "*119/*162"], "Printed_by_caller": ["*1/*32"]}]
    assert b["Call_narrowed_by"] == "none_recorded"
    by_name = {d["Diplotype"]: d for d in b["Described"]}
    assert by_name["*27/*41"]["Differs_from_call"] == [] and by_name["*27/*41"]["Separation"] == "same_variants"
    assert [r["Site"] for r in by_name["*27/*138"]["Differs_from_call"]] == ["g.42126647C>T"]
    for extra, want in (({"Resolved_by": "fragment_phase"}, "read_backed_phasing"), ({"Resolved_by": "resolver"}, "resolver"),
                        ({"Call_info": "pick_common_allele"}, "rare_allele_rule"),
                        ({"Resolved_by": "resolver", "Call_info": "pick_common_allele"}, "resolver")):
        narrowed = M.block(record(c, toks, "*1/*32", **extra))
        assert narrowed["Call_narrowed_by"] == want and "Chosen_by" not in narrowed["Same_variants"][0]
    both = M.block(record(c, toks, "*1/*32;*27/*41"))
    assert both["Call_on_list"] is True and both["Same_variants"][0]["Printed_by_caller"] == ["*1/*32", "*27/*41"]


def test_scope_and_unreadable_counts():
    c, toks = exact(("*1", "*2"))
    assert M.block(record(c, toks, "*1/*2x2", Total_CN=5, CNV_group="cn3"))["Reason"] == ["total_cn", "cnv_group"]
    assert M.block(record(c, toks + ["exon9gc"], "*1/*4.013"))["Reason"] == ["exon9gc_called"]
    assert M.block(record(c, toks, "*1/*2", CNV_consensus="2,2,2,2,3"))["Reason"] == ["consensus_not_2"]
    assert M.block(record(c, toks, "*1/*2", Exon9_CN=3))["Reason"] == ["exon9_cn"]
    none = record(None, None, None, Total_CN=None, CNV_group=None, Spacer_CN=None, CNV_consensus=None, Exon9_CN=None)
    assert M.block(none)["Reason"] == ["total_cn", "cnv_group", "spacer_cn", "consensus_missing", "genotype",
                                       "variants_called_missing", "no_counts"]
    b = M.block(record(dict(c, **{SITE: "many"}), toks, "*1/*2"))
    assert (b["Status"], b["Reason"], b["In_words"]) == ("no_list", [f"counts_unreadable: {SITE}"],
                                                         f"No list: counts_unreadable: {SITE}.")
    assert M.block(record(None, [], "*1/*1"), use_scope=False)["Reason"] == ["no_counts"]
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
    assert once["In_words"] == ("Today's call *27/*27 is not on the list. 11 diplotypes fit. "
                                "Before the caller's own counts at the three read-pair sites were applied, 95 fit.")
    assert twice["In_words"] == ("One diplotype fits: *27/*27. Before the caller's own counts at the three read-pair "
                                 "sites were applied, 95 fit. Today's call *27/*27 is on the list.")


def test_a_call_partly_on_the_list():
    c, toks = exact(("*2", "*4"))
    b = M.block(record(c, toks, "*2/*4;*1/*1"))
    assert b["Call_on_list"] is False and b["Same_variants"] == []
    assert [(e["Diplotype"], e["In_table"], e["On_list"]) for e in b["Call"]] == [("*2/*4", True, True), ("*1/*1", True, False)]
    assert b["In_words"] == ("Today's call *2/*4;*1/*1 is only partly on the list. 8 diplotypes fit. "
                             "Before the caller's own counts at the three read-pair sites were applied, 9 fit.")
    assert (b["Described"][0]["Diplotype"], b["Described"][0]["Is_call"], b["Described"][0]["Differs_from_call"]) == ("*2/*4", True, [])
    assert [r["Site"] for r in b["Described"][1]["Differs_from_call"]] == ["g.42129910C>G"]
    assert len(b["Call"][1]["Fails_at"]) == 7 and b["Call"][1]["Fails_at_caller_sites"] == []
    # One on-list option is enough for the comparison, and so for `Separation` (review finding 5).
    c, toks = exact(("*1", "*32"))
    b = M.block(record(c, toks, "*1/*32;*2/*4"))
    assert b["Call_on_list"] is False
    assert [(e["Diplotype"], e["On_list"]) for e in b["Call"]] == [("*1/*32", True), ("*2/*4", False)]
    by_name = {d["Diplotype"]: d for d in b["Described"]}
    assert by_name["*27/*41"]["Differs_from_call"] == [] and by_name["*27/*41"]["Separation"] == "same_variants"
    assert by_name["*1/*32"]["Is_call"] is True and "Separation" not in by_name["*1/*32"]
    assert b["Same_variants"] == [{"Diplotypes": ["*1/*32", "*27/*41", "*119/*162"], "Printed_by_caller": ["*1/*32"]}]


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


def test_the_tail_sums_both_tails():
    # A tiny upper tail is a small number, not zero (the page's own tail, 1 minus the lower, gives 0.0 here).
    # `close` is relative, so a tail that came out as 0.0 fails this line.
    assert close(M.tail(40, 0, 0, 2), 2.2311665907887433e-23) and float(M.page.tail(40, 0, 0, 2)) == 0.0
    assert not close(0.0, 2.2311665907887433e-23) and close(0.0, 0.0)
    # Where the page's tail is not tiny the two agree.
    for alt, ref, k, n in ((22, 4, 1, 2), (22, 4, 2, 2), (0, 46, 1, 2), (64, 306, 1, 2), (3, 27, 1, 4), (20, 20, 1, 2)):
        assert lm.tied(M.tail(alt, ref, k, n), float(M.page.tail(alt, ref, k, n))), (alt, ref, k, n)
    # Mirror counts give the same fit up to float noise: equal by the tie rule, not always equal bit for bit.
    assert lm.tied(M.tail(14, 26, 1, 2), M.tail(26, 14, 1, 2)) and M.tail(14, 26, 1, 2) != M.tail(26, 14, 1, 2)
    # The tie rule is relative at every size of fit: two tiny fits that are far apart are not tied.
    assert not lm.tied(1e-20, 1e-14) and not lm.tied(1e-14, 1e-20) and lm.tied(1e-20 * (1 + 1e-11), 1e-20)
    assert lm.tied(0.0, 0.0) and not lm.tied(1e-300, 0.0)


def test_near_ties_go_to_the_earlier_site():
    # g.42127941G>A stands before g.42130692G>A in the site file. `*2/*4` carries each on one copy.
    c, toks = exact(("*2", "*4"))
    for first, second in (("26,14", "14,26"), ("14,26", "26,14")):
        b = M.block(record(dict(c, **{S2851: first, S100: second}), toks, "*2/*4"))
        w = [d for d in b["Described"] if d["Is_call"]][0]["Weakest_site"]
        assert (w["Site"], w["Raw"], w["Copies"]) == (S2851, first, 1) and close(w["Fit"][1], 0.2647350357148512)


def test_the_cut_off_looks_at_the_smallest_fit_in_either_order_of_the_sites():
    # Mirror counts give two fits that are tied and not equal. The tie rule picks the site that is shown.
    # It must not decide whether the pair fits: the smallest fit itself meets the cut-off.
    fit = {"26,14": M.tail(26, 14, 1, 2), "14,26": M.tail(14, 26, 1, 2)}
    lower = min(fit, key=fit.get)
    lo, hi = sorted(fit.values())
    # If this line fails, the two sums came out equal on this machine. Then this test cannot tell the two
    # rules apart here. It does not mean that the cut-off rule is broken.
    assert lo < hi and lm.tied(lo, hi) and lm.tied(hi, lo)
    c, toks = exact(("*2", "*4"))
    for first, second in (("26,14", "14,26"), ("14,26", "26,14")):       # the two sites change places
        rec = record(dict(c, **{S2851: first, S100: second}), toks, "*2/*4")
        # A cut-off at the higher of the two fits: the pair's smallest fit is below it, in either order.
        entry = lm.Model(REPO, level=hi).block(rec)["Call"][0]
        assert entry["On_list"] is False, (first, second)
        assert [r["Site"] for r in entry["Fails_at"]] == [S2851 if first == lower else S100]
        # A cut-off at the lower of the two: the pair fits, in either order.
        assert lm.Model(REPO, level=lo).block(rec)["Call"][0]["On_list"] is True, (first, second)


# Two made-up tables for the choice between two table pairs of one diplotype. R1 stands before R2 in the site
# file. In T1 the first pair of `*1/*2` in walk order (`*1`+`*2`) has its worst site at R2 and the second
# (`*1.002`+`*2`) at R1. In T2 it is the other way round.
R1, R2, CS = S2851, S100, "g.42126938C>T"
T1 = {"*1": [], "*1.002": [R1, R2], "*2": [R2]}
T2 = {"*1": [R1, R2], "*1.002": [], "*2": [R2]}


def test_the_best_pair_of_a_diplotype_and_its_ties():
    def weakest(table, c1, c2):
        b = M.block(record(flat(30, {R1: c1, R2: c2}), [], "*1/*2"), star=table)
        assert (b["Fits"], b["Pairs_tested"], b["Pairs_fit"]) == (["*1/*1", "*1/*2", "*2/*2"], 6, 4)
        w = [d for d in b["Described"] if d["Is_call"]][0]["Weakest_site"]
        return w["Site"], w["Raw"], w["Copies"], w["Fit"][w["Copies"]]
    # Mirror counts: the two pairs' worst fits are equal on paper. The first pair in walk order is shown,
    # whichever of the two comes out larger in the last digits.
    assert M.tail(5, 25, 1, 2) != M.tail(25, 5, 1, 2) and lm.tied(M.tail(5, 25, 1, 2), M.tail(25, 5, 1, 2))
    site, raw, copies, fit = weakest(T1, "5,25", "25,5")
    assert (site, raw, copies) == (R2, "25,5", 1) and close(fit, 0.007451843067882385)
    site, raw, copies, fit = weakest(T2, "5,25", "25,5")
    assert (site, raw, copies) == (R1, "5,25", 1) and close(fit, 0.007451843067882386)
    # Not tied: the pair with the higher worst fit is shown, here the second in walk order.
    site, raw, copies, fit = weakest(T1, "4,26", "27,3")
    assert (site, raw, copies) == (R1, "4,26", 1) and close(fit, 0.002505207850369804)


def test_the_failing_pair_of_the_call_and_its_ties():
    def fails(table, c1, c2):
        b = M.block(record(flat(40, {R1: c1, R2: c2}), [], "*1/*2"), star=table)
        assert (b["Fits"], b["Call_on_list"]) == (["*2/*2"], False)
        e = b["Call"][0]
        return [(r["Site"], r["Alt"], r["Ref"], r["Copies"]) for r in e["Fails_at"]], e["Fails_at_caller_sites"]
    # Mirror counts, both pairs fail: tied, so the first pair in walk order is shown.
    assert M.tail(2, 40, 1, 2) != M.tail(40, 2, 1, 2) and lm.tied(M.tail(2, 40, 1, 2), M.tail(40, 2, 1, 2))
    assert fails(T1, "2,40", "40,2") == ([(R2, 40, 2, 1)], [])
    assert fails(T2, "2,40", "40,2") == ([(R1, 2, 40, 1)], [])
    # Not tied: the pair that comes closest (the higher worst fit) is shown, here the second in walk order.
    assert fails(T1, "3,37", "39,1") == ([(R1, 3, 37, 1)], [])
    # A pair that passes the read-pair step goes before one that does not, also when its fit is lower.
    only_first_passes = {"*1": [], "*1.002": [R1, R2, CS], "*2": [R2]}
    assert fails(only_first_passes, "3,37", "39,1") == ([(R2, 39, 1, 1)], [])
    # When no pair passes that step, all are looked at, and the block shows both kinds of failure.
    none_passes = {"*1": [CS], "*1.002": [R1, R2, CS], "*2": [R2]}
    assert fails(none_passes, "3,37", "39,1") == ([(R1, 3, 37, 1)], [{"Site": CS, "Raw": None, "Copies": 1, "Called": 0}])


def test_a_site_without_reads_is_not_called_the_separator():
    over = {S100: "0,0", S1847: "14,13", S2851: "13,15", S4181: "28,0"}
    b = M.block(record(flat(28, over), [], "*4/*65"), star=TINY)
    assert (b["Status"], b["Fits"], b["Sites_no_reads"]) == ("several_fit", ["*2/*4", "*4/*65"], [S100])
    d = b["Described"][0]["Differs_from_call"]
    assert [(r["Site"], r["Alt"], r["Ref"], r["Copies"], r["Copies_call"]) for r in d] == [(S100, 0, 0, [1], [2])]
    assert b["In_words"] == ("2 diplotypes fit. Today's call *4/*65 is on the list. "
                             "The one site where *2/*4 is certain to differ from it is g.42130692G>A, which has no reads.")
    # The same is said in the entry itself, however many fit.
    assert b["Described"][0]["Separation"] == "no_reads_at_listed_sites" and "Separation" not in b["Described"][1]


def test_a_difference_that_depends_on_the_sub_allele_is_not_listed_and_not_denied():
    # `*2` and `*2.002` are two rows of one main allele: one carries A, the other B. So today's call `*2/*3` is
    # (A, B) = (1, 0) or (0, 1), and `*3/*4` is (0, 0): the two differ at A or at B, whichever row the call is.
    # Neither site is listed, because at each the call's set {0, 1} holds the other's 0. Only U is certain.
    A, B, U, D = S2851, S100, S1847, S4181
    table = {"*2": [A, D], "*2.002": [B, D], "*3": [], "*4": [U, D]}

    def other_of(u_count):
        b = M.block(record(flat(30, {A: "5,25", B: "5,25", U: u_count, D: "15,15"}), [], "*2/*3"), star=table)
        assert (b["Fits"], b["Pairs_fit"], b["Call_on_list"]) == (["*2/*3", "*3/*4"], 3, True)
        call, other = b["Described"]
        assert (call["Is_call"], other["Is_call"], other["Diplotype"]) == (True, False, "*3/*4")
        assert [(r["Site"], r["Copies"], r["Copies_call"]) for r in other["Differs_from_call"]] == [(U, [1], [0])]
        return b, other
    # U has no read. A and B have reads. The block says what it knows: the one certain site has no reads.
    # It does not say that the two differ only there.
    b, other = other_of("0,0")
    assert other["Separation"] == "no_reads_at_listed_sites"
    assert b["In_words"] == ("2 diplotypes fit. Today's call *2/*3 is on the list. "
                             "The one site where *3/*4 is certain to differ from it is g.42128945C>T, which has no reads.")
    assert "only" not in b["In_words"].split("list. ")[1].lower()
    # U has reads that fit both counts. Same wording, with the counts.
    b, other = other_of("5,25")
    assert "Separation" not in other
    assert b["In_words"] == ("2 diplotypes fit. Today's call *2/*3 is on the list. "
                             "The one site where *3/*4 is certain to differ from it is g.42128945C>T: 5 alt / 25 ref.")
    # The other way round: today's call is `*3/*4`. `*2/*3` has 0 or 1 copy at A and at B, the call has 0 at
    # both. The sets share the 0, so neither site is listed: a site is listed only when they share no value.
    b = M.block(record(flat(30, {A: "5,25", B: "5,25", U: "5,25", D: "15,15"}), [], "*3/*4"), star=table)
    other = [d for d in b["Described"] if not d["Is_call"]]
    assert [d["Diplotype"] for d in other] == ["*2/*3"]
    assert [(r["Site"], r["Copies"], r["Copies_call"]) for r in other[0]["Differs_from_call"]] == [(U, [0], [1])]


def test_no_reads_means_no_read_at_every_listed_site():
    A, B = S2851, S100
    # One listed site, with reads and no alt read. It is a site with reads: no `Separation`, and the sentence
    # gives the counts.
    b = M.block(record(flat(30, {A: "0,6"}), [], "*1/*2"), star={"*1": [], "*2": [A]})
    assert (b["Fits"], b["Call_on_list"]) == (["*1/*1", "*1/*2"], True)
    other = b["Described"][0]
    assert [(r["Site"], r["Alt"], r["Ref"], r["Copies"], r["Copies_call"]) for r in other["Differs_from_call"]] == [(A, 0, 6, [0], [1])]
    assert "Separation" not in other
    assert b["In_words"] == ("2 diplotypes fit. Today's call *1/*2 is on the list. "
                             "The one site where *1/*1 is certain to differ from it is g.42127941G>A: 0 alt / 6 ref.")
    # Two listed sites, one without reads and one with. Not every listed site is without reads, so there is
    # no `Separation`. And there is not one site to name, so there is no last sentence.
    b = M.block(record(flat(30, {A: "0,0", B: "0,6"}), [], "*1/*2"), star={"*1": [], "*2": [A, B]})
    assert (b["Fits"], b["Call_on_list"]) == (["*1/*1", "*1/*2"], True)
    other = b["Described"][0]
    assert [(r["Site"], r["Alt"] + r["Ref"]) for r in other["Differs_from_call"]] == [(A, 0), (B, 6)]
    assert "Separation" not in other
    assert b["In_words"] == "2 diplotypes fit. Today's call *1/*2 is on the list."


def test_a_call_with_two_options_is_compared_with_both_together():
    # Today's call is `*1/*2;*1/*3`: one copy at A (first option) or one copy at B (second). The call's set of
    # copy counts at a site is the union over its options: {0, 1} at A and at B.
    A, B = S2851, S100
    b = M.block(record(flat(30, {A: "1,3", B: "1,3"}), [], "*1/*2;*1/*3"), star={"*1": [], "*2": [A], "*3": [B]})
    assert b["Fits"] == ["*1/*1", "*1/*2", "*1/*3", "*2/*2", "*2/*3", "*3/*3"] and b["Call_on_list"] is True
    assert b["Pairs_fit"] == 6                            # one table pair per diplotype: no sub-allele is in play
    by_name = {d["Diplotype"]: d for d in b["Described"]}
    assert [d["Diplotype"] for d in b["Described"] if d["Is_call"]] == ["*1/*2", "*1/*3"]
    # `*2/*2` has two copies at A, the call 0 or 1: certain to differ at A, whichever option is the real one.
    for name, site in (("*2/*2", A), ("*3/*3", B)):
        d = by_name[name]
        assert [(r["Site"], r["Copies"], r["Copies_call"]) for r in d["Differs_from_call"]] == [(site, [2], [0, 1])]
        assert "Separation" not in d
    # `*1/*1` differs from the first option at A and from the second at B. So it does differ from the call,
    # but at no one site for certain: nothing is listed, and the entry says `no_single_site`.
    for name in ("*1/*1", "*2/*3"):
        assert by_name[name]["Differs_from_call"] == [] and by_name[name]["Separation"] == "no_single_site"
    assert b["Same_variants"] == []
    assert b["In_words"] == "6 diplotypes fit. Today's call *1/*2;*1/*3 is on the list."


def test_a_masked_site_says_so():
    c, toks = exact(("*2", "*4"))
    rec = record(dict(c, **{SITE: "40,0"}), toks, "*2/*4")
    b = M.block(rec, masked=[(SITE, "strand_bias_all")])
    fails = b["Call"][0]["Fails_at"]
    assert [(r["Site"], r["Masked"]) for r in fails] == [(SITE, "strand_bias_all")]
    assert list(fails[0]) == ["Site", "Raw", "Alt", "Ref", "Of", "Fit", "Called", "Masked", "Copies"]
    assert b["Sites_masked"] == [{"Site": SITE, "By": "strand_bias_all"}]
    plain = M.block(rec)
    assert plain["Call"][0]["Fails_at"][0]["Masked"] is None and plain["Sites_masked"] == []
    assert plain["Status"] == b["Status"] == "none_fits"   # the mark changes no fit: the rule judges raw counts


def test_the_block_has_the_agreed_keys_in_order():
    c, toks = exact(("*1", "*32"))
    b = M.block(record(c, toks, "*1/*32"))
    assert list(b) == ["Status", "Note", "In_words", "Shape", "Cut_off", "Model", "Pairs_tested", "Pairs_fit",
                       "Fit_before_caller_sites", "Fits", "Call_on_list", "Call", "Call_narrowed_by", "Described",
                       "Not_described", "Same_variants", "Caller_sites", "Sites_judged", "Sites_no_reads",
                       "Sites_masked", "No_counts"]
    assert list(b["Same_variants"][0]) == ["Diplotypes", "Printed_by_caller"]
    assert list(M.block(record(c, toks, "*1/*2x2", Total_CN=5))) == ["Status", "Note", "In_words", "Reason"]


if __name__ == "__main__":
    tests = [(n, f) for n, f in sorted(globals().items()) if n.startswith("test_") and callable(f)]
    for name, f in tests:
        f()
        print("ok", name)
    print(len(tests), "tests passed")
```

- [ ] **Step 2: Run it**

Run: `cd /home/parlar_ai/dev/cyrius-rs-candidate-set && python3 -P -B experiments/candidate-set/test_list_model.py`
Expected: twenty-three `ok` lines, then `23 tests passed` (about 45 seconds; it passed on 2026-12-11). If a
test fails, the model and this plan disagree: stop and report. Do not edit an expected value.

- [ ] **Step 3: Write the checker**

Create `experiments/candidate-set/check_list.py`. It must do exactly this:

1. Read `CALL.json` as `{sample: record}`. If the top level has the key `Total_CN`, treat it as one record
   with the sample name `sample`.
2. For each record: if it has no key `Diplotype_list`, print the `NO BLOCK` line; that fails the run. Else
   take `got = record["Diplotype_list"]`, build `model = Model(repo, eps, rho, mix, level)` once from the
   options, and build `want = model.block(record, use_scope=not no_scope,
   caller_sites=not no_caller_sites, masked=marks)`. `marks` is the list of
   `(Site, By)` pairs of `got["Sites_masked"]` when that is a list of objects that each hold exactly those
   two keys as text, and `()` otherwise. (The record does not hold the masked sites, so the second program
   takes them from the block; I13 checks them.)
3. `invariants(got, record, model)`: check I1 to I13 of this plan. Every failed invariant is one text that
   starts with its number, like `I9: ...`.
   - I3 uses `lm.order_key(lm.genotype_key(name))`.
   - I8 uses `lm.NOTE` and the numbers of `model`: `model.level` for `Cut_off`, and `model.page.EPS`,
     `model.page.RHO`, `model.page.MIX` for `Model`. With `model=None` these are `0.01 / 159` and
     `0.0004, 0.023, 0.03`. Numbers are compared as in point 4.
   - I9 checks the keys and their order, at the top and inside every entry. The top keys of a full block:
     `Status, Note, In_words, Shape, Cut_off, Model, Pairs_tested, Pairs_fit, Fit_before_caller_sites, Fits,
     Call_on_list, Call, Call_narrowed_by, Described, Not_described, Phenotype_of_listed, Same_variants,
     Caller_sites, Sites_judged, Sites_no_reads, Sites_masked, No_counts`. For `no_list`:
     `Status, Note, In_words, Reason`. Inside:
     - `Model`: `Misread, Spread, Mixed_in_max`.
     - a `Call` entry: `Diplotype, In_table, On_list`; then `Fails_at, Fails_at_caller_sites`, both or
       neither: both exactly when `In_table` is true and `On_list` is false.
     - a `Fails_at_caller_sites` entry: `Site, Raw, Copies, Called`.
     - a `Described` entry: `Diplotype, Is_call, Activity_score, Predicted_phenotype, Weakest_site,
       Differs_from_call`; then `Separation`, when it stands (I10).
     - a `Same_variants` entry: `Diplotypes, Printed_by_caller`.
     - `Caller_sites`: the three names of `lm.CALLER_SITES` in that order, each with `Raw, Called`.
     - a `Sites_masked` entry: `Site, By`.
     - a site record: `Site, Raw, Alt, Ref, Of, Fit, Called, Masked`; then `Copies` (in `Weakest_site`,
       `Fails_at` and `Differs_from_call`); then `Copies_call` (in `Differs_from_call` only).

     I9 also checks: `Phenotype_of_listed` is one of `n/a`, `same_effect`, `different_effect`,
     `unknown_effect`, and it is `n/a` exactly when `len(Fits) < 2`; `Activity_score` and
     `Predicted_phenotype` are text.
   - I13 uses `lm.MASKS`, `lm.NOISY_SITES`, `Model.panel` (a target site is an entry that is not homology)
     and `lm.parse_count(record["Variant_raw_count"][site])`; its `Masked` part walks every site record of
     the block (`Weakest_site`, `Differs_from_call`, `Fails_at`).
   - I12 and the raw-count part of I13 are left out when no record is given.
   - A value of the wrong kind (a text where a list is wanted, a missing key) is a failed invariant, never
     a crash: the function always returns its list.
4. `compare(got, want)`: walk both values together. Objects: over the union of the keys of both (the order
   of keys is I9's job, not this one's); a key in only one of them is a difference. Lists: a different
   length is a difference. Numbers: equal when `abs(got - want) <= 1e-9 * abs(want)`: relative at every
   size, so 0 equals only 0 (an absolute part would let a fit of 0 pass for a tiny expected fit). A whole
   number and a decimal number compare by value. Kinds must match first: `true` and `false` are never numbers (in
   Python `True == 1`, so test for `bool` before anything else), `null` equals only `null`, and a number
   never equals a text. A mismatch of kind is a difference, not a crash. Everything else: equal by `==`.
   Three keys of `got` are left out of the walk, because the second program does not work them out:
   `Phenotype_of_listed` at the top, `Activity_score` and `Predicted_phenotype` in each `Described` entry
   (I9 checks what can be checked of them). Return the path of the first field that differs, like
   `Described[1].Weakest_site.Fit[1]`, or `None`.
5. Print one line per sample as in "Produces". Exit 1 if any line says `DIFFERS` or `NO BLOCK`, if any
   invariant fails (print each failed invariant as `<sample>\tINVARIANT\t<text>`), or if no block was
   checked at all. Exit 0 otherwise. Nothing goes to stderr on a wrong block: a traceback means the checker
   itself is broken. No rule forgives a difference near the cut-off: a difference is a difference, and its
   cause is looked up by hand.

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
            out["Phenotype_of_listed"] = "n/a" if len(b["Fits"]) < 2 else "same_effect"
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
bad = json.loads(json.dumps(good)); f = bad["Described"][0]["Weakest_site"]["Fit"]; i = f.index(min(f)); assert 0 < f[i] < 1e-12; f[i] = 0.0
print("a tiny fit set to 0:", check_list.compare(bad, want))
bad = json.loads(json.dumps(good)); bad["Frequency"] = 0.1
print("one key added:", check_list.invariants(bad, rec)[:1])
bad = json.loads(json.dumps(good)); bad["Caller_sites"]["g.42126938C>T"]["Extra"] = 1
print("one key added deep inside:", check_list.invariants(bad, rec)[:1], check_list.compare(bad, want))
bad = json.loads(json.dumps(good)); bad["Described"][1]["Is_call"] = True
print("a wrong Is_call:", check_list.invariants(bad, rec)[:1])
bad = json.loads(json.dumps(good)); bad["Caller_sites"]["g.42126938C>T"]["Called"] += 1
print("a wrong Called:", check_list.invariants(bad, rec)[:1])
bad = json.loads(json.dumps(good)); bad["Described"][0]["Weakest_site"]["Masked"] = "strand_bias_all"
print("a mark on a site that is not in Sites_masked:", check_list.invariants(bad, rec)[:1])
bad = json.loads(json.dumps(good)); bad["Sites_masked"] = [{"Site": t.SITE, "By": "strand_bias_all"}]
print("a masked site without an alt read:", check_list.invariants(bad, rec)[:1])
rec2 = t.record(dict(c, **{t.SITE: "40,0"}), toks, "*2/*4")   # the same record with alt reads at SITE
bad = json.loads(json.dumps(good)); bad["Sites_masked"] = [{"Site": t.SITE, "By": "noisy_var_strand_filter"}]
print("the noisy-site mark on a site that is not noisy:", [x for x in check_list.invariants(bad, rec2) if x.startswith("I13")][:1])
bad = json.loads(json.dumps(good)); bad["Phenotype_of_listed"] = "n/a"
print("n/a with eight that fit:", check_list.invariants(bad, rec)[:1])
bad = json.loads(json.dumps(good)); bad["Call_on_list"] = 1
print("1 where true is wanted:", check_list.compare(bad, want))
bad = json.loads(json.dumps(good)); bad["Described"] = "none"
print("a text where a list is wanted:", check_list.invariants(bad, rec)[:1], check_list.compare(bad, want))
print("the agreed numbers against a changed model:", check_list.invariants(good, rec, lm.Model(".", level=0.0))[:1])
loose = caller_shape(lm.Model(".", level=0.0).block(rec))
print("a block made with a changed number, checked with it:", [x for x in check_list.invariants(loose, rec, lm.Model(".", level=0.0)) if x.startswith("I8")])
EOF
```

Expected: the first line shows `[] None`, and the last line shows `[]`. Each of the fourteen lines between
them shows a failed invariant or a named field, not `[] None` and not an empty list; no line is a traceback.
A checker that passes a tampered block is not a checker: fix it before going on.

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
- Modify: `cyrius-rs/src/caller/mod.rs`, `cyrius-rs/src/types.rs:541-543` (the flag) and `:401,449` (the
  `D6Call` field), `cyrius-rs/src/main.rs` (flag at line 160, `feature_flags` at 164-184, the masked sites
  at 842, 1073, 1498 and 1531, new function after `evidence_json`, insert at 1829-1835, tests at
  2573-2609), `cyrius-rs/src/caller/match_star_allele.rs:1190,1232,1732`,
  `cyrius-rs/tests/output_provenance.rs:114-130`, `cyrius-rs/tests/whole_output.rs:146-151,672-679`,
  `README.md:281`

**Interfaces:**
- Consumes: `rule_out::{Model, tail, panel, parse_count, scope}` (Task 2);
  `candidate_ranking::copy_multiset(label: &str) -> Vec<String>`; `evidence::CallView`;
  `phenotype::sort_diplotypes(genotype: &str) -> String`.
- Produces, in `cyrius_rs::caller::diplotype_list`:

```rust
pub const NOTE: &str = "exploratory; reads lost in mapping are not in the model; the caller's counts at the three read-pair sites are taken as they are; this is not a PASS; a fit is not the chance that a diplotype is right; the order of the list means nothing";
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
    pub masked: &'a [(String, String)],                     // target sites a strand test emptied: (site, test)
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

/// The target sites where a strand test of today's caller set the alt count to 0, with the test's name (the
/// names `candidate_ranking` uses). `alt_original` is the count before any strand test, `alt_after_sba` after
/// `--strand-bias-all`, `alt_final` after the noisy-site test of `call_cn_var`. The three lists cover the
/// target sites only; they are the first entries of `var_list`.
pub fn masked_sites(var_list: &[String], alt_original: &[usize], alt_after_sba: &[usize], alt_final: &[usize]) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for (i, name) in var_list.iter().enumerate().take(alt_original.len()) {
        if alt_original[i] > 0 && alt_after_sba[i] == 0 {
            out.push((name.clone(), "strand_bias_all".to_string()));
        } else if alt_after_sba[i] > 0 && alt_final[i] == 0 {
            out.push((name.clone(), "noisy_var_strand_filter".to_string()));
        }
    }
    out
}
```

  `masked_sites` is given in full: copy it as it is.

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

`cyrius-rs/src/types.rs`, in `D6Call`, after the `candidate_ranking` field (line 401):

```rust
    /// Target sites where a strand test emptied the alt count, as (site, test). Only with --diplotype-list.
    pub strand_masked: Option<Vec<(String, String)>>,
```

`D6Call` is written out in full in four places. Each gets the new field:

- `cyrius-rs/src/types.rs`, in `D6Call::no_call` (line 449): after the line `candidate_ranking: None,` add
  the line `            strand_masked: None,`.
- `cyrius-rs/src/main.rs`, two places (lines 842 and 1073): replace
  `kmer_validation: None, resolver_posterior: None, candidate_ranking: None,` with
  `kmer_validation: None, resolver_posterior: None, candidate_ranking: None, strand_masked: None,`.
- `cyrius-rs/src/main.rs`, the last `D6Call { ... }` of `d6_star_caller` (line 1531): after the line
  `        candidate_ranking,` add the line `        strand_masked,`.

`cyrius-rs/src/main.rs`, in `d6_star_caller`, directly before the line
`let no_call_reason = final_star_allele_call.is_none().then(|| NoCallReason::NoStarAlleleCall {` (line 1498):

```rust
    // Feature: diplotype_list. The target sites a strand test emptied, for the `Masked` marks of the block.
    // Output only: nothing below reads it.
    let strand_masked = features.diplotype_list.then(|| {
        cyrius_rs::caller::diplotype_list::masked_sites(&params.var_list, &var_alt_original, &var_alt_after_sba, &var_alt)
    });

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
/// Equal JSON values: same keys in the same order, numbers within 1e-9 * |want| (relative at every size, so
/// a tiny fit is checked as closely as a large one, and 0 equals only 0).
fn same(got: &serde_json::Value, want: &serde_json::Value) -> bool {
    use serde_json::Value::{Array, Number, Object};
    match (got, want) {
        (Number(a), Number(b)) => {
            let (a, b) = (a.as_f64().unwrap(), b.as_f64().unwrap());
            (a - b).abs() <= 1e-9 * b.abs()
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
 "Note": "exploratory; reads lost in mapping are not in the model; the caller's counts at the three read-pair sites are taken as they are; this is not a PASS; a fit is not the chance that a diplotype is right; the order of the list means nothing",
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
            masked: &[],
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
            masked: &[],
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

    /// The mark of a masked site comes from the caller's three lists of alt counts (choice O4).
    #[test]
    fn masked_sites_names_the_strand_test() {
        let sites: Vec<String> = ["a", "b", "c", "d", "homology"].iter().map(|s| s.to_string()).collect();
        // a: emptied by --strand-bias-all. b: emptied by the noisy-site test. c: never had an alt read.
        // d: keeps its alt reads. The fifth name is a homology site: the three lists have no entry for it.
        let got = masked_sites(&sites, &[9, 7, 0, 5], &[0, 7, 0, 5], &[0, 0, 0, 5]);
        assert_eq!(
            got,
            [("a".to_string(), "strand_bias_all".to_string()), ("b".to_string(), "noisy_var_strand_filter".to_string())]
        );
        assert!(masked_sites(&sites, &[], &[], &[]).is_empty());
    }
}
```

Every expected value above was run with the second program on the same made-up counts (2026-12-11).

- [ ] **Step 3: Run the tests and see them fail**

Run: `cd /home/parlar_ai/dev/cyrius-rs-candidate-set/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --no-fail-fast 2>&1 | grep -E "^test result|panicked|FAILED" | head -40`
Expected: eight of the nine tests of `diplotype_list` fail with `not yet implemented`
(`masked_sites_names_the_strand_test` passes: its function is given in full); the two new whole-output
tests and test 4 fail (no `Diplotype_list` key). Every other test passes: lib 310 + 17 (`rule_out`) + 1 pass,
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
   scope switch off, a missing `raw_count` still returns `no_list(["no_counts"])`, as in the second program.
3. Build the sites from `rule_out::panel(crate::data::TARGET_VARIANT, crate::data::TARGET_VARIANT_HOMO)`:
   for each entry read its count with `rule_out::parse_count`; a missing or unreadable entry returns
   `no_list(["counts_unreadable: <name>"])`. Keep the raw string. Work out the three fits with
   `rule_out::tail(&settings.model, alt, ref, k, n)` for `k` = 0, 1, 2 and `n` = 4 at a homology site, 2
   elsewhere; all three are 1.0 when the site has no read. If no site has a read at all, return
   `no_list(["no_reads"])`.
4. Alleles: the keys of `tables.dstar` whose variants do not include `exon9gc`, sorted as text. Per allele:
   the panel site index of each of its variants, its count of each of the three `CALLER_SITES`, and its full
   variant list. Variants are the `_`-separated parts of the value; skip empty parts and `NA`.
5. Walk the pairs `(a, b)`, `a <= b`. For each: the copy count per site, the worst fit, the worst site,
   whether it fits the panel. The pair fits the panel when its worst fit, the smallest `Fit[k]` over the
   judged sites taken bit for bit, is at least the cut-off. The worst site is only what is shown ("How a
   pair is judged"). Count `Pairs_tested` and `Pairs_fit`. Collect the fitting pairs per diplotype key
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
            masked: call.strand_masked.as_deref().unwrap_or(&[]),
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
`1 ignored`). Counts: lib 336 (310 + 17 + 9), main 40 (37 + 3),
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
 "Note": "exploratory; reads lost in mapping are not in the model; the caller's counts at the three read-pair sites are taken as they are; this is not a PASS; a fit is not the chance that a diplotype is right; the order of the list means nothing",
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
Expected: all pass; lib 340 (336 + 4); the clippy check prints `0`.

- [ ] **Step 5: Commit**

```bash
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set add cyrius-rs/src/caller/diplotype_list.rs cyrius-rs/tests/whole_output.rs
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set commit -m "code: diplotype list — the three read-pair sites are taken from the caller

Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
```

---

### Task 5: Each diplotype described and compared with today's call

**Files:**
- Modify: `cyrius-rs/src/caller/diplotype_list.rs`, `cyrius-rs/tests/whole_output.rs` (`DIPLOTYPE_LIST`; a
  new `Kind` of made-up BAM at lines 198-205 and 364; one new test)

**Interfaces:**
- Consumes: the walk's result of Tasks 3 and 4; `facts.view.genotype`, `facts.variants_called`,
  `facts.uncallable`, `facts.masked`; `DESCRIBED_MAX`.
- Produces: the block gains, between `Fits` and `Caller_sites`: `Call_on_list`, `Call`, `Described`,
  `Not_described`; and `Sites_masked` after `Sites_no_reads`. A site record has the keys
  `Site, Raw, Alt, Ref, Of, Fit, Called, Masked`, then `Copies`, then (only in `Differs_from_call`)
  `Copies_call`. In this task a `Described` entry has the keys
  `Diplotype, Is_call, Weakest_site, Differs_from_call`.

- [ ] **Step 1: Write the failing tests**

Add to the test module of `diplotype_list.rs`:

```rust
    /// Relative at every size: with an absolute part, 0.0 would pass for a tiny expected fit.
    fn close(got: &serde_json::Value, want: f64) -> bool {
        (got.as_f64().unwrap() - want).abs() <= 1e-9 * want.abs()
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
        assert_eq!(site_keys(w), ["Site", "Raw", "Alt", "Ref", "Of", "Fit", "Called", "Masked", "Copies"]);
        assert_eq!(w["Masked"], serde_json::Value::Null);
        assert_eq!(b["Sites_masked"], serde_json::json!([]));
        assert_eq!(w["Site"], S100);
        assert_eq!(w["Raw"], "22,4");
        assert_eq!((w["Alt"].as_u64(), w["Ref"].as_u64(), w["Of"].as_u64(), w["Copies"].as_u64()), (Some(22), Some(4), Some(2), Some(1)));
        assert_eq!(w["Called"], 0);
        assert!(close(&w["Fit"][1], 0.007938417663665017));
        assert!(close(&call["Weakest_site"]["Fit"][2], 0.059974315540111046));
        let diff = other["Differs_from_call"].as_array().unwrap();
        assert_eq!(diff.len(), 1);
        assert_eq!(site_keys(&diff[0]), ["Site", "Raw", "Alt", "Ref", "Of", "Fit", "Called", "Masked", "Copies", "Copies_call"]);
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

    /// Fits that are equal on paper come out with different last digits (mirror counts at two sites). The
    /// earlier site in the file is the weakest site, whichever of the two comes out smaller (choice O15).
    /// Measured with the real `rule_out::tail`: `14,26` comes out smaller than `26,14`, so a plain minimum
    /// fails the first arrangement. In the second program it is the other way round.
    #[test]
    fn near_ties_go_to_the_earlier_site() {
        let table = full_table();
        let (exact_counts, tokens) = exact(&table, "*2", "*4", 40);
        // g.42127941G>A stands before g.42130692G>A in the site file. `*2/*4` carries each on one copy.
        for (first, second) in [("26,14", "14,26"), ("14,26", "26,14")] {
            let mut raw = exact_counts.clone();
            raw.insert(S2851.to_string(), first.to_string());
            raw.insert(S100.to_string(), second.to_string());
            let b = run(&table, &facts("*2/*4", &tokens, &raw));
            let described = b["Described"].as_array().unwrap();
            let call = described.iter().find(|d| d["Is_call"] == serde_json::json!(true)).expect("the call is described");
            let w = &call["Weakest_site"];
            assert_eq!((&w["Site"], &w["Raw"], &w["Copies"]), (&serde_json::json!(S2851), &serde_json::json!(first), &serde_json::json!(1)));
            assert!(close(&w["Fit"][1], 0.2647350357148512));
        }
    }

    /// The tie rule picks the site that is shown. It must not decide whether a pair fits: the pair's
    /// smallest fit itself meets the cut-off. Mirror counts give two fits that are tied and not equal. With
    /// the cut-off at the higher of the two the pair does not fit, whichever of the two sites comes first.
    /// (With the shown site's fit at the cut-off, one of the two arrangements fits: review round 3.)
    #[test]
    fn the_cut_off_looks_at_the_smallest_fit_in_either_order_of_the_sites() {
        use crate::caller::rule_out::tail;
        let table = full_table();
        let (exact_counts, tokens) = exact(&table, "*2", "*4", 40);
        let fit = [("26,14", tail(&Model::AGREED, 26, 14, 1, 2)), ("14,26", tail(&Model::AGREED, 14, 26, 1, 2))];
        let (lower, lo, hi) = if fit[0].1 < fit[1].1 { (fit[0].0, fit[0].1, fit[1].1) } else { (fit[1].0, fit[1].1, fit[0].1) };
        // If this line fails, the two sums came out equal on this machine. Then this test cannot tell the
        // two rules apart here. It does not mean that the cut-off rule is broken.
        assert!(lo < hi && hi - lo <= 1e-9 * lo, "two fits that are tied and not equal: {lo:e} and {hi:e}");
        let at = |level: f64| Settings { model: Model { level, ..Model::AGREED }, use_scope: true, caller_sites: true };
        // g.42127941G>A stands before g.42130692G>A in the site file. The two sites change places.
        for (first, second) in [("26,14", "14,26"), ("14,26", "26,14")] {
            let mut raw = exact_counts.clone();
            raw.insert(S2851.to_string(), first.to_string());
            raw.insert(S100.to_string(), second.to_string());
            // A cut-off at the higher of the two fits: the pair's smallest fit is below it, in either order.
            let b = run_with(&table, &facts("*2/*4", &tokens, &raw), &at(hi));
            assert_eq!(b["Call"][0]["On_list"], serde_json::json!(false), "{first} then {second}");
            let want = if first == lower { S2851 } else { S100 };
            let sites: Vec<&str> = b["Call"][0]["Fails_at"].as_array().unwrap().iter().map(|r| r["Site"].as_str().unwrap()).collect();
            assert_eq!(sites, [want], "{first} then {second}");
            // A cut-off at the lower of the two: the pair fits, in either order.
            let b = run_with(&table, &facts("*2/*4", &tokens, &raw), &at(lo));
            assert_eq!(b["Call"][0]["On_list"], serde_json::json!(true), "{first} then {second}");
        }
    }

    /// Today's call is `*1/*2;*1/*3`: one copy at A (first option) or one copy at B (second). The call's set
    /// of copy counts at a site is the union over its on-list options: {0, 1} at A and at B.
    #[test]
    fn a_call_with_two_options_is_compared_with_both_together() {
        let none: Vec<String> = Vec::new();
        let (a, b_site) = (S2851, S100);
        let table: HashMap<String, String> = [("*1", "NA"), ("*2", a), ("*3", b_site)]
            .into_iter()
            .map(|(allele, row)| (allele.to_string(), row.to_string()))
            .collect();
        let raw = flat(30, &[(a, "1,3"), (b_site, "1,3")]);
        let b = run(&table, &facts("*1/*2;*1/*3", &none, &raw));
        assert_eq!(names(&b["Fits"]), ["*1/*1", "*1/*2", "*1/*3", "*2/*2", "*2/*3", "*3/*3"]);
        // One table pair per diplotype: no sub-allele is in play.
        assert_eq!((b["Pairs_fit"].as_u64(), &b["Call_on_list"]), (Some(6), &serde_json::json!(true)));
        let d = b["Described"].as_array().unwrap();
        let is_call: Vec<bool> = d.iter().map(|entry| entry["Is_call"].as_bool().unwrap()).collect();
        assert_eq!(is_call, [false, true, true, false, false, false]);
        // `*2/*2` has two copies at A, the call 0 or 1: certain to differ at A, whichever option is real.
        for (i, site) in [(3, a), (5, b_site)] {
            let differs = d[i]["Differs_from_call"].as_array().unwrap();
            assert_eq!(differs.len(), 1);
            assert_eq!(
                (&differs[0]["Site"], &differs[0]["Copies"], &differs[0]["Copies_call"]),
                (&serde_json::json!(site), &serde_json::json!([2]), &serde_json::json!([0, 1]))
            );
        }
        // `*1/*1` differs from the first option at A and from the second at B. So it does differ from the
        // call, but at no one site for certain: nothing is listed. The same holds for `*2/*3`.
        assert_eq!(d[0]["Differs_from_call"], serde_json::json!([]));
        assert_eq!(d[4]["Differs_from_call"], serde_json::json!([]));
    }

    /// A site the caller's strand test emptied says so, and is judged on its raw count all the same (choice O4).
    #[test]
    fn a_masked_site_says_so() {
        let table = full_table();
        let (mut raw, tokens) = exact(&table, "*2", "*4", 40);
        raw.insert(SITE.to_string(), "40,0".to_string());
        let masked = vec![(SITE.to_string(), "strand_bias_all".to_string())];
        let mut f = facts("*2/*4", &tokens, &raw);
        f.masked = &masked;
        let b = run(&table, &f);
        assert_eq!(b["Status"], "none_fits");
        let fail = &b["Call"][0]["Fails_at"][0];
        assert_eq!(site_keys(fail), ["Site", "Raw", "Alt", "Ref", "Of", "Fit", "Called", "Masked", "Copies"]);
        assert_eq!((&fail["Site"], &fail["Masked"]), (&serde_json::json!(SITE), &serde_json::json!("strand_bias_all")));
        assert_eq!(b["Sites_masked"], serde_json::json!([{"Site": SITE, "By": "strand_bias_all"}]));
        // Without the mark the same counts give the same status: the mark changes no fit.
        let plain = run(&table, &facts("*2/*4", &tokens, &raw));
        assert_eq!(plain["Status"], "none_fits");
        assert_eq!(plain["Call"][0]["Fails_at"][0]["Masked"], serde_json::Value::Null);
        assert_eq!(plain["Sites_masked"], serde_json::json!([]));
    }

    /// A made-up table of three rows. `*1.002` folds into `*1`, so `*1`+`*2` and `*1.002`+`*2` are two table
    /// pairs of the diplotype `*1/*2`, walked in that order.
    fn three_rows(star1: &[&str], star1_002: &[&str], star2: &[&str]) -> HashMap<String, String> {
        let join = |v: &[&str]| if v.is_empty() { "NA".to_string() } else { v.join("_") };
        [("*1", join(star1)), ("*1.002", join(star1_002)), ("*2", join(star2))]
            .into_iter()
            .map(|(a, k)| (a.to_string(), k))
            .collect()
    }

    /// Which table pair of a diplotype is shown: the one with the highest worst fit, and of tied ones the
    /// first in walk order (choice O15). `S2851` stands before `S100` in the site file.
    #[test]
    fn the_best_pair_of_a_diplotype_and_its_ties() {
        let none: Vec<String> = Vec::new();
        // In `t1` the first pair of `*1/*2` (`*1`+`*2`) has its worst site at S100 and the second
        // (`*1.002`+`*2`) at S2851. In `t2` it is the other way round.
        let t1 = three_rows(&[], &[S2851, S100], &[S100]);
        let t2 = three_rows(&[S2851, S100], &[], &[S100]);
        let weakest = |table: &HashMap<String, String>, c1: &str, c2: &str| -> serde_json::Value {
            let raw = flat(30, &[(S2851, c1), (S100, c2)]);
            let b = run(table, &facts("*1/*2", &none, &raw));
            assert_eq!(names(&b["Fits"]), ["*1/*1", "*1/*2", "*2/*2"]);
            assert_eq!((b["Pairs_tested"].as_u64(), b["Pairs_fit"].as_u64()), (Some(6), Some(4)));
            let described = b["Described"].as_array().unwrap();
            let call = described.iter().find(|d| d["Is_call"] == serde_json::json!(true)).expect("the call is described");
            call["Weakest_site"].clone()
        };
        // Mirror counts: the two pairs' worst fits are equal on paper. The first pair in walk order is shown,
        // whichever of the two comes out larger in the last digits. (With the real `rule_out::tail`, `5,25`
        // comes out smaller than `25,5`; in the second program it is the other way round. So a plain maximum
        // fails one of the two tables in each program.)
        let w = weakest(&t1, "5,25", "25,5");
        assert_eq!((&w["Site"], &w["Raw"], &w["Copies"]), (&serde_json::json!(S100), &serde_json::json!("25,5"), &serde_json::json!(1)));
        assert!(close(&w["Fit"][1], 0.007451843067882385));
        let w = weakest(&t2, "5,25", "25,5");
        assert_eq!((&w["Site"], &w["Raw"], &w["Copies"]), (&serde_json::json!(S2851), &serde_json::json!("5,25"), &serde_json::json!(1)));
        // Not tied: the pair with the higher worst fit is shown, here the second in walk order.
        let w = weakest(&t1, "4,26", "27,3");
        assert_eq!((&w["Site"], &w["Raw"], &w["Copies"]), (&serde_json::json!(S2851), &serde_json::json!("4,26"), &serde_json::json!(1)));
        assert!(close(&w["Fit"][1], 0.002505207850369804));
    }

    /// Which table pair of a call that is not on the list is shown in `Fails_at`: of the pairs that pass the
    /// read-pair step (of all pairs, when none does), the one with the highest worst fit; of tied ones the
    /// first in walk order.
    #[test]
    fn the_failing_pair_of_the_call_and_its_ties() {
        const CS: &str = "g.42126938C>T";
        let none: Vec<String> = Vec::new();
        let fails_of = |table: &HashMap<String, String>, c1: &str, c2: &str| -> (Vec<(String, u64, u64, u64)>, serde_json::Value) {
            let raw = flat(40, &[(S2851, c1), (S100, c2)]);
            let b = run(table, &facts("*1/*2", &none, &raw));
            assert_eq!(names(&b["Fits"]), ["*2/*2"]);
            assert_eq!(b["Call_on_list"], serde_json::json!(false));
            (fails(&b["Call"][0]), b["Call"][0]["Fails_at_caller_sites"].clone())
        };
        let t1 = three_rows(&[], &[S2851, S100], &[S100]);
        let t2 = three_rows(&[S2851, S100], &[], &[S100]);
        let empty = serde_json::json!([]);
        // Mirror counts, both pairs fail: tied, so the first pair in walk order is shown.
        assert_eq!(fails_of(&t1, "2,40", "40,2"), (vec![(S100.to_string(), 40, 2, 1)], empty.clone()));
        assert_eq!(fails_of(&t2, "2,40", "40,2"), (vec![(S2851.to_string(), 2, 40, 1)], empty.clone()));
        // Not tied: the pair that comes closest (the higher worst fit) is shown, here the second in walk order.
        assert_eq!(fails_of(&t1, "3,37", "39,1"), (vec![(S2851.to_string(), 3, 37, 1)], empty.clone()));
        // A pair that passes the read-pair step goes before one that does not, also when its fit is lower.
        let only_first_passes = three_rows(&[], &[S2851, S100, CS], &[S100]);
        assert_eq!(fails_of(&only_first_passes, "3,37", "39,1"), (vec![(S100.to_string(), 39, 1, 1)], empty.clone()));
        // When no pair passes that step, all are looked at, and the block shows both kinds of failure.
        let none_passes = three_rows(&[CS], &[S2851, S100, CS], &[S100]);
        assert_eq!(
            fails_of(&none_passes, "3,37", "39,1"),
            (vec![(S2851.to_string(), 3, 37, 1)], serde_json::json!([{"Site": CS, "Raw": null, "Copies": 1, "Called": 0}]))
        );
    }
```

In `cyrius-rs/tests/whole_output.rs`, four additions for a second made-up BAM: the reads of `Kind::Good`,
with the alt base of one noisy target site in one read. One read is one strand, so the caller's strand test
at the noisy sites empties the alt count there. (Run on 2026-12-11 in a throwaway build with a stand-in
block: the raw count, the call and the mark below are measured. `Status`, `Fits` and the weakest site are
what the second program gives for that record: PREDICTED for the Rust block.)

In `enum Kind`, after the `NoChr22` variant:

```rust
    /// One read carries the alt base of the noisy target site `g.42127473C>T`. One read is one strand, so
    /// the caller's strand test at the noisy sites empties the alt count there.
    OneAltReadAtANoisySite,
```

and directly after the closing brace of `enum Kind`:

```rust

const NOISY_SITE: &str = "g.42127473C>T";
const NOISY_SITE_POS: usize = 42_127_473; // 1-based
```

In `make_bam`, directly after the line `reads.sort_by_key(|r| (r.0, r.1));`:

```rust
    if kind == Kind::OneAltReadAtANoisySite {
        let row = rows("CYP2D6_target_variant_38.txt").into_iter().find(|r| r[6] == NOISY_SITE).expect("the row of the noisy site");
        assert_eq!((pos(&row, 1), row[2].len(), row[4].len()), (NOISY_SITE_POS, 1, 1), "the row of the noisy site");
        let tid = tid_of("chr22").expect("chr22 is in this input");
        let at = NOISY_SITE_POS - 1; // 0-based
        // The 26th read over the site: the site sits near the middle of it.
        let read = reads.iter_mut().filter(|r| r.0 == tid && r.1 <= at && at < r.1 + READ_LEN).nth(25).expect("a read over the site");
        assert!(read.2[at - read.1].eq_ignore_ascii_case(&row[4].as_bytes()[0]), "the read carries the ref base at the site");
        read.2[at - read.1] = row[2].as_bytes()[0].to_ascii_uppercase();
    }
```

At the end of the file, before `const DIPLOTYPE_LIST`:

```rust
/// A site that the caller's strand test emptied is marked: the whole path from the call to the block.
/// Without the mark a reader sees one alt read in `Raw` and a `Called` of 0, and cannot tell why.
#[test]
fn a_site_the_strand_test_emptied_is_marked_in_the_diplotype_list() {
    let dir = std::env::temp_dir().join(format!("cyrius_whole_output_list_masked_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("make the work folder");
    let _work = WorkFolder(dir.clone());
    let bam = make_bam(&dir, Kind::OneAltReadAtANoisySite);
    let plain = run_binary(&bam, &dir.join("out_plain"), &[]);
    let run = run_binary(&bam, &dir.join("out_list"), &["--diplotype-list"]);
    assert!(plain.success && run.success, "exit status; the caller's log ends:\n{}", run.log_tail);
    assert_eq!(run.tsv, plain.tsv, "the TSV");
    let mut with = record(&run);
    let without = record(&plain);
    // The caller saw the one alt read, and its strand test emptied the count: the call is `*1/*1` all the same.
    assert_eq!(with["Variant_raw_count"][NOISY_SITE], "1(0:1),49");
    assert_eq!((&with["Genotype"], &with["Filter"]), (&serde_json::json!("*1/*1"), &serde_json::json!("PASS")));
    let block = with.as_object_mut().unwrap().remove("Diplotype_list").expect("the key is in the record");
    assert_eq!(block["Sites_masked"], serde_json::json!([{"Site": NOISY_SITE, "By": "noisy_var_strand_filter"}]));
    assert_eq!(block["Status"], "one_fits");
    assert_eq!(block["Fits"], serde_json::json!(["*1/*1"]));
    // One alt read of 50 still fits "no copy", and it is the lowest fit of `*1/*1`: the masked site is the
    // call's weakest site, and its record carries the raw count and the mark.
    let w = &block["Described"][0]["Weakest_site"];
    assert_eq!(
        (&w["Site"], &w["Raw"], &w["Copies"], &w["Called"], &w["Masked"]),
        (&serde_json::json!(NOISY_SITE), &serde_json::json!("1(0:1),49"), &serde_json::json!(0), &serde_json::json!(0), &serde_json::json!("noisy_var_strand_filter"))
    );
    // Rule 8 on this sample too: nothing else in the record changes.
    assert_eq!(with["Flags"]["diplotype_list"], serde_json::json!(true));
    with["Flags"]["diplotype_list"] = serde_json::json!(false);
    assert_eq!(with, without, "the record apart from Flags.diplotype_list and the block");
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
                    "Fit": [1.0, 1.3783967671079826e-08, 4.164147891520629e-25], "Called": 0, "Masked": null,
                    "Copies": 0},
   "Differs_from_call": []}
 ],
 "Not_described": 0,
```

and after the `"Sites_no_reads"` line add:

```
 "Sites_masked": [],
```

- [ ] **Step 2: Run and see them fail**

Run: `cd /home/parlar_ai/dev/cyrius-rs-candidate-set/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --no-fail-fast 2>&1 | grep -E "^test result|panicked|FAILED"`
Expected: the fifteen new unit tests, the pinned whole-output test and the new whole-output test fail
(the new one at `Sites_masked`: the key is not there yet). Nothing else fails.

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
   union over its on-list keys (`a_call_with_two_options_is_compared_with_both_together` fails with the
   first option alone).
5. `Described`: the keys by the rule in "The block, field by field". Per key: `Weakest_site` from its best
   pair; `Differs_from_call` = `null` when no call option is on the list, `[]` for a call key, else every
   panel site (judged or not, in file order) where the key's set and the call's set share no value, each as
   a site record with `Copies` and `Copies_call` as lists.
6. `Called` in a site record: `null` when the site's name is in `facts.uncallable`, else the count of the
   name in `facts.variants_called`.
7. `Masked` in a site record: the test's name when the site is in `facts.masked`, else `null`.
   `Sites_masked`: the panel sites that `facts.masked` names, in file order, each as
   `{"Site": <name>, "By": <test>}`. The block does not ask whether such a site is a target site or a noisy
   one, and neither does the second program: `masked_sites` can only name target sites, and I13 is what
   rejects anything else.
8. Ties (choice O15). Which site is shown as a pair's worst site, which pair is a key's best pair and which
   is the call's failing pair are picked with the tie rule of "The block, field by field": the first, in
   file or walk order, that is tied with the smallest (or the highest) value. Do not pick them with a plain
   `min_by` or `max_by` over the fits: that goes by the last digits. The value itself is another matter (see
   below).
   Write the helper `fn tied(x: f64, y: f64) -> bool { (x - y).abs() <= 1e-9 * y.abs() }`, with `y` the
   smallest or the highest value, and use it in all three places. The tie rule picks only what is shown. A
   pair's worst fit is its smallest fit, bit for bit, and that number is the one compared with the cut-off
   and with other pairs: never the fit at the shown site, which can be larger in the last digits
   (`the_cut_off_looks_at_the_smallest_fit_in_either_order_of_the_sites` fails otherwise). If Task 3 or 4
   took a plain minimum for the worst site, change it now: `near_ties_go_to_the_earlier_site` fails otherwise.
   `the_best_pair_of_a_diplotype_and_its_ties` and `the_failing_pair_of_the_call_and_its_ties` pin the other
   two places. The failing pair is looked for among the pairs that pass the read-pair step first.

- [ ] **Step 4: Run everything**

Run the two commands of Task 3 Step 6.
Expected: all pass; lib 355 (340 + 15); `whole_output` 7; the clippy check prints `0`.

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
            serde_json::json!([{"Diplotypes": ["*1/*32", "*27/*41", "*119/*162"], "Printed_by_caller": ["*1/*32"]}])
        );
        assert_eq!(b["Call_narrowed_by"], "none_recorded");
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
            let b = run(&table, &f);
            // The step is named for the call as a whole. No group claims it (choice O2).
            assert_eq!(b["Call_narrowed_by"], want);
            assert_eq!(site_keys(&b["Same_variants"][0]), ["Diplotypes", "Printed_by_caller"]);
        }
        // The caller printed two of the three.
        let both = run(&table, &facts("*1/*32;*27/*41", &tokens, &raw));
        assert_eq!(both["Same_variants"][0]["Printed_by_caller"], serde_json::json!(["*1/*32", "*27/*41"]));
        // The caller printed none of them.
        let other = run(&table, &facts("*2/*4", &tokens, &raw));
        assert_eq!(other["Same_variants"][0]["Printed_by_caller"], serde_json::json!([]));
        assert_eq!(other["Call_narrowed_by"], "none_recorded");
    }

    /// One option of the call is on the list and one is not. The comparison uses the one that is on it, so a
    /// diplotype with the same variants as that option still says `same_variants` (choice O9).
    #[test]
    fn one_option_on_the_list_is_enough_for_separation() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        let b = run(&table, &facts("*1/*32;*2/*4", &tokens, &raw));
        assert_eq!(b["Call_on_list"], serde_json::json!(false));
        assert_eq!((&b["Call"][0]["On_list"], &b["Call"][1]["On_list"]), (&serde_json::json!(true), &serde_json::json!(false)));
        assert_eq!(b["Described"][0]["Diplotype"], "*1/*32");
        assert_eq!(b["Described"][0]["Is_call"], serde_json::json!(true));
        assert!(b["Described"][0].get("Separation").is_none(), "the call option itself has no Separation");
        assert_eq!(b["Described"][1]["Diplotype"], "*27/*41");
        assert_eq!(b["Described"][1]["Differs_from_call"], serde_json::json!([]));
        assert_eq!(b["Described"][1]["Separation"], "same_variants");
        assert_eq!(
            b["Same_variants"],
            serde_json::json!([{"Diplotypes": ["*1/*32", "*27/*41", "*119/*162"], "Printed_by_caller": ["*1/*32"]}])
        );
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

    /// `Differs_from_call` lists only the sites where the two differ whatever their sub-alleles. Here `*2`
    /// and `*2.002` are two rows of one main allele: one carries A, the other B. So today's call `*2/*3` is
    /// (A, B) = (1, 0) or (0, 1), and `*3/*4` is (0, 0): the two differ at A or at B, both with reads, and
    /// neither site is listed. The block must not say that the two differ only where it lists a site.
    #[test]
    fn a_difference_that_depends_on_the_sub_allele_is_not_listed_and_not_denied() {
        let none: Vec<String> = Vec::new();
        let (a, b_site, u, d) = (S2851, S100, S1847, S4181);
        let table: HashMap<String, String> =
            [("*2", format!("{a}_{d}")), ("*2.002", format!("{b_site}_{d}")), ("*3", "NA".to_string()), ("*4", format!("{u}_{d}"))]
                .into_iter()
                .map(|(allele, row)| (allele.to_string(), row))
                .collect();
        let block_with = |u_count: &str| -> serde_json::Value {
            let raw = flat(30, &[(a, "5,25"), (b_site, "5,25"), (u, u_count), (d, "15,15")]);
            let b = run(&table, &facts("*2/*3", &none, &raw));
            assert_eq!(names(&b["Fits"]), ["*2/*3", "*3/*4"]);
            assert_eq!((b["Pairs_fit"].as_u64(), &b["Call_on_list"]), (Some(3), &serde_json::json!(true)));
            assert_eq!((&b["Described"][0]["Is_call"], &b["Described"][1]["Diplotype"]), (&serde_json::json!(true), &serde_json::json!("*3/*4")));
            let differs = b["Described"][1]["Differs_from_call"].as_array().unwrap();
            assert_eq!(differs.len(), 1);
            assert_eq!(
                (&differs[0]["Site"], &differs[0]["Copies"], &differs[0]["Copies_call"]),
                (&serde_json::json!(u), &serde_json::json!([1]), &serde_json::json!([0]))
            );
            b
        };
        // U has no read; A and B have reads. The block says what it knows: the one certain site has no reads.
        let b = block_with("0,0");
        assert_eq!(b["Described"][1]["Separation"], "no_reads_at_listed_sites");
        assert_eq!(
            b["In_words"],
            "2 diplotypes fit. Today's call *2/*3 is on the list. The one site where *3/*4 is certain to differ from it is g.42128945C>T, which has no reads."
        );
        // U has reads that fit both counts. The same wording, with the counts.
        let b = block_with("5,25");
        assert!(b["Described"][1].get("Separation").is_none(), "the listed site has reads: no Separation");
        assert_eq!(
            b["In_words"],
            "2 diplotypes fit. Today's call *2/*3 is on the list. The one site where *3/*4 is certain to differ from it is g.42128945C>T: 5 alt / 25 ref."
        );
        // The other way round: today's call is `*3/*4`. `*2/*3` has 0 or 1 copy at A and at B, the call 0 at
        // both. The sets share the 0, so neither site is listed: a site is listed only when they share no
        // value.
        let raw = flat(30, &[(a, "5,25"), (b_site, "5,25"), (u, "5,25"), (d, "15,15")]);
        let b = run(&table, &facts("*3/*4", &none, &raw));
        assert_eq!(
            (&b["Described"][0]["Diplotype"], &b["Described"][0]["Is_call"]),
            (&serde_json::json!("*2/*3"), &serde_json::json!(false))
        );
        let differs = b["Described"][0]["Differs_from_call"].as_array().unwrap();
        assert_eq!(differs.len(), 1);
        assert_eq!(
            (&differs[0]["Site"], &differs[0]["Copies"], &differs[0]["Copies_call"]),
            (&serde_json::json!(u), &serde_json::json!([0]), &serde_json::json!([1]))
        );
    }

    /// `no_reads_at_listed_sites` needs every listed site to be without a read. A site with reads and no alt
    /// read is a site with reads.
    #[test]
    fn no_reads_means_no_read_at_every_listed_site() {
        let none: Vec<String> = Vec::new();
        let (a, b_site) = (S2851, S100);
        let table_of = |row: String| -> HashMap<String, String> {
            [("*1".to_string(), "NA".to_string()), ("*2".to_string(), row)].into_iter().collect()
        };
        // One listed site, with reads and no alt read: no `Separation`, and the sentence gives the counts.
        let raw = flat(30, &[(a, "0,6")]);
        let b = run(&table_of(a.to_string()), &facts("*1/*2", &none, &raw));
        assert_eq!(names(&b["Fits"]), ["*1/*1", "*1/*2"]);
        let differs = b["Described"][0]["Differs_from_call"].as_array().unwrap();
        assert_eq!(differs.len(), 1);
        assert_eq!(
            (&differs[0]["Site"], &differs[0]["Alt"], &differs[0]["Ref"]),
            (&serde_json::json!(a), &serde_json::json!(0), &serde_json::json!(6))
        );
        assert!(b["Described"][0].get("Separation").is_none(), "the listed site has reads: no Separation");
        assert_eq!(
            b["In_words"],
            "2 diplotypes fit. Today's call *1/*2 is on the list. The one site where *1/*1 is certain to differ from it is g.42127941G>A: 0 alt / 6 ref."
        );
        // Two listed sites, one without reads and one with. Not every listed site is without reads, so there
        // is no `Separation`. And there is not one site to name, so there is no last sentence.
        let raw = flat(30, &[(a, "0,0"), (b_site, "0,6")]);
        let b = run(&table_of(format!("{a}_{b_site}")), &facts("*1/*2", &none, &raw));
        assert_eq!(names(&b["Fits"]), ["*1/*1", "*1/*2"]);
        let differs = b["Described"][0]["Differs_from_call"].as_array().unwrap();
        assert_eq!(differs.len(), 2);
        assert_eq!((&differs[0]["Site"], &differs[1]["Site"]), (&serde_json::json!(a), &serde_json::json!(b_site)));
        assert!(b["Described"][0].get("Separation").is_none(), "one of the two listed sites has reads: no Separation");
        assert_eq!(b["In_words"], "2 diplotypes fit. Today's call *1/*2 is on the list.");
    }

    /// The made-up call with two options of Task 5. `*1/*1` differs from each option at another site, so no
    /// site is listed for it. Its entry says `no_single_site`. It does not say `same_variants`.
    #[test]
    fn no_single_site_when_the_site_depends_on_the_option() {
        let none: Vec<String> = Vec::new();
        let (a, b_site) = (S2851, S100);
        let table: HashMap<String, String> = [("*1", "NA"), ("*2", a), ("*3", b_site)]
            .into_iter()
            .map(|(allele, row)| (allele.to_string(), row.to_string()))
            .collect();
        let raw = flat(30, &[(a, "1,3"), (b_site, "1,3")]);
        let b = run(&table, &facts("*1/*2;*1/*3", &none, &raw));
        let d = b["Described"].as_array().unwrap();
        assert_eq!((&d[0]["Diplotype"], &d[0]["Separation"]), (&serde_json::json!("*1/*1"), &serde_json::json!("no_single_site")));
        assert_eq!((&d[4]["Diplotype"], &d[4]["Separation"]), (&serde_json::json!("*2/*3"), &serde_json::json!("no_single_site")));
        for i in [1, 2, 3, 5] {
            assert!(d[i].get("Separation").is_none(), "entry {i} is a call option or has a listed site with reads");
        }
        assert_eq!(b["Same_variants"], serde_json::json!([]));
        assert_eq!(b["In_words"], "6 diplotypes fit. Today's call *1/*2;*1/*3 is on the list.");
    }

    #[test]
    fn the_sentence_in_words() {
        let none: Vec<String> = Vec::new();
        // The read-pair sentence, with the number that fitted before that step (choice O1).
        let before = |m: u32| format!(" Before the caller's own counts at the three read-pair sites were applied, {m} fit.");
        let raw = flat(28, &[(S100, "22,4"), (S1847, "14,13"), (S2851, "13,15"), (S4181, "28,0")]);
        let b = run(&tiny_table(), &facts("*4/*65", &none, &raw));
        assert_eq!(
            b["In_words"],
            "2 diplotypes fit. Today's call *4/*65 is on the list. The one site where *2/*4 is certain to differ from it is g.42130692G>A: 22 alt / 4 ref."
        );
        assert!(b["Described"][0].get("Separation").is_none(), "the listed site has reads: no Separation");
        // The same two fit when the site has no read at all. Both the sentence and the entry say that the
        // listed site has no reads.
        let raw = flat(28, &[(S100, "0,0"), (S1847, "14,13"), (S2851, "13,15"), (S4181, "28,0")]);
        let b = run(&tiny_table(), &facts("*4/*65", &none, &raw));
        assert_eq!(names(&b["Fits"]), ["*2/*4", "*4/*65"]);
        assert_eq!(b["Described"][0]["Differs_from_call"][0]["Site"], S100);
        assert_eq!(b["Described"][0]["Separation"], "no_reads_at_listed_sites");
        assert!(b["Described"][1].get("Separation").is_none(), "the call itself has no Separation");
        assert_eq!(
            b["In_words"],
            "2 diplotypes fit. Today's call *4/*65 is on the list. The one site where *2/*4 is certain to differ from it is g.42130692G>A, which has no reads."
        );
        let raw = flat(30, &[(S100, "0,30"), (S1847, "15,15"), (S2851, "0,30"), (S4181, "0,30")]);
        assert_eq!(
            run(&tiny_table(), &facts("*1/*4", &none, &raw))["In_words"],
            "Today's call *1/*4 is not on the list. No diplotype in the table fits the read counts."
        );
        let table = full_table();
        let (raw, tokens) = exact(&table, "*2", "*4", 40);
        assert_eq!(
            run(&table, &facts("*2/*4", &tokens, &raw))["In_words"],
            format!("8 diplotypes fit.{} Today's call *2/*4 is on the list.", before(9))
        );
        assert_eq!(
            run(&table, &facts("*2/*4;*1/*1", &tokens, &raw))["In_words"],
            format!("Today's call *2/*4;*1/*1 is only partly on the list. 8 diplotypes fit.{}", before(9))
        );
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        assert_eq!(
            run(&table, &facts("*2/*4", &tokens, &raw))["In_words"],
            format!("Today's call *2/*4 is not on the list. 14 diplotypes fit.{}", before(51))
        );
        assert_eq!(
            run(&table, &facts("*1/*32;*27/*41", &tokens, &raw))["In_words"],
            format!("14 diplotypes fit.{} Today's call *1/*32;*27/*41 is on the list.", before(51))
        );
        assert_eq!(
            run(&table, &facts("*1/*32;*2/*4", &tokens, &raw))["In_words"],
            format!("Today's call *1/*32;*2/*4 is only partly on the list. 14 diplotypes fit.{}", before(51))
        );
        // One is left, and it rests on the caller's count at a read-pair site: the sentence says so.
        let (raw, tokens) = exact(&table, "*27", "*27", 40);
        assert_eq!(
            run(&table, &facts("*27/*27", &tokens, &raw))["In_words"],
            format!("One diplotype fits: *27/*27.{} Today's call *27/*27 is on the list.", before(95))
        );
        // The caller's count at a read-pair site is one no table pair has: the step removes all 95. The
        // sentence must not say that the reads fit none: they fit 95.
        let (raw, tokens) = exact(&table, "*1", "*27", 40);
        let three = [tokens.clone(), tokens.clone(), tokens.clone()].concat();
        let b = run(&table, &facts("*1/*27", &three, &raw));
        assert_eq!(b["Status"], "none_fits");
        assert_eq!(b["Fit_before_caller_sites"], 95);
        assert_eq!(
            b["In_words"],
            format!(
                "Today's call *1/*27 is not on the list. No diplotype in the table fits the read counts together with the caller's own counts at the three read-pair sites.{}",
                before(95)
            )
        );
        // With the read-pair step off (controls only) there is no such sentence.
        assert_eq!(
            run_with(&table, &facts("*1/*1", &none, &raw), &PANEL_ONLY)["In_words"],
            "95 diplotypes fit. Today's call *1/*1 is on the list."
        );
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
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
        assert_eq!(b["In_words"], format!("8 diplotypes fit.{}", before(9)));
        assert_eq!(b["Call"], serde_json::json!([]));
        assert_eq!(b["Call_on_list"], serde_json::json!(false));
        assert_eq!(b["Call_narrowed_by"], "none_recorded");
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
                "Fit_before_caller_sites", "Fits", "Call_on_list", "Call", "Call_narrowed_by", "Described",
                "Not_described", "Phenotype_of_listed", "Same_variants", "Caller_sites", "Sites_judged",
                "Sites_no_reads", "Sites_masked", "No_counts",
            ]
        );
        assert_eq!(site_keys(&b["Same_variants"][0]), ["Diplotypes", "Printed_by_caller"]);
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
 "Note": "exploratory; reads lost in mapping are not in the model; the caller's counts at the three read-pair sites are taken as they are; this is not a PASS; a fit is not the chance that a diplotype is right; the order of the list means nothing",
 "In_words": "One diplotype fits: *1/*1. Before the caller's own counts at the three read-pair sites were applied, 10 fit. Today's call *1/*1 is on the list.",
 "Shape": "two_copies",
 "Cut_off": 6.289308176100629e-05,
 "Model": {"Misread": 0.0004, "Spread": 0.023, "Mixed_in_max": 0.03},
 "Pairs_tested": 21528,
 "Pairs_fit": 1,
 "Fit_before_caller_sites": 10,
 "Fits": ["*1/*1"],
 "Call_on_list": true,
 "Call": [{"Diplotype": "*1/*1", "In_table": true, "On_list": true}],
 "Call_narrowed_by": "none_recorded",
 "Described": [
  {"Diplotype": "*1/*1", "Is_call": true, "Activity_score": "2.0", "Predicted_phenotype": "Normal Metabolizer",
   "Weakest_site": {"Site": "g.42126611C>G", "Raw": "0,46", "Alt": 0, "Ref": 46, "Of": 2,
                    "Fit": [1.0, 1.3783967671079826e-08, 4.164147891520629e-25], "Called": 0, "Masked": null,
                    "Copies": 0},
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
 "Sites_masked": [],
 "No_counts": ["exon9gc"]
}"#;
```

(The record of the simulated sample has `Resolved_by` null and `Call_info` `unique_match`, so
`Call_narrowed_by` is `none_recorded`. `2.0` and `Normal Metabolizer` are the values the pinned TSV of the same sample shows, line 54 of
`whole_output.rs`.)

- [ ] **Step 2: Run and see them fail**

Run: `cd /home/parlar_ai/dev/cyrius-rs-candidate-set/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --no-fail-fast 2>&1 | grep -E "^test result|panicked|FAILED"`
Expected: the eight new unit tests and the pinned whole-output test fail. Nothing else fails.

- [ ] **Step 3: Add the five parts**

1. **`Same_variants`.** While walking, group every fitting pair by the sorted list of all variants of both
   rows; per group keep the set of keys. Show the groups with two or more keys, each as its diplotype names
   in star-number order; order the groups by that list of names. `Printed_by_caller`: the names whose key is
   the key of a call option. A group has these two keys and no other.
2. **`Call_narrowed_by`**, by choice O2 and the rule in "The block, field by field": check
   `facts.resolved_by` first, then `facts.call_info`. It is worked out once for the block and does not look
   at the groups.
3. **`Separation`.** For a described key that is not a call key, when at least one option of the call is on
   the list (so `Differs_from_call` is not `null`). When `Differs_from_call` is empty: `same_variants` if its
   name stands in a group whose `Printed_by_caller` is not empty, else `no_single_site`. When it is not
   empty and every site record in it has `Alt + Ref = 0`: `no_reads_at_listed_sites` (every one, and `Alt +
   Ref`, not `Alt` alone: `no_reads_means_no_read_at_every_listed_site`). Else no key. The key
   says what the comparison knows and no more (see "`Separation`" in "The block, field by field").
   `Call_on_list` need not be true (choice O9).
4. **Phenotype.** Per described diplotype: `match_phenotype(Some(name), tables.functionality)[0]`, its
   `total_activity` as `Activity_score` and its `predicted_phenotype` as `Predicted_phenotype`.
   `Phenotype_of_listed`: `n/a` when fewer than two fit; else
   `clinical_equivalence(&match_phenotype(Some(&fits.join(";")), tables.functionality)).0`.
5. **`In_words`** by the templates of "The block, field by field", for the full block and for `no_list`.
   `<Genotype>` is `facts.view.genotype` as it is. Mind the read-pair sentence (it follows the count
   sentence whenever `Fit_before_caller_sites` is larger than the number of names), the second form of the
   count sentence for none (when `Fit_before_caller_sites` is above 0) and the two forms of the last
   sentence (a site with a read, a site without).

Put the keys in the final order.

- [ ] **Step 4: Run everything, then the second program on the real binary's output**

Run the two commands of Task 3 Step 6.
Expected: all pass; lib 363 (355 + 8); main 40; `whole_output` 7; the clippy check prints `0`.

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
//! It also reads `Masked_sites`, a made-up key the caller never writes: a list of `[site, test]` pairs. It is
//! how the controls hand a masked site to the block (the caller hands it over inside the call).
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
        let masked: Vec<(String, String)> = r["Masked_sites"]
            .as_array()
            .map(|v| v.iter().filter_map(|p| Some((p[0].as_str()?.to_string(), p[1].as_str()?.to_string()))).collect())
            .unwrap_or_default();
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
            masked: &masked,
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
4. `noflag` and `flag` get a check on the bytes (choice O16). The field-by-field check above compares parsed
   values: it does not see a change in the order of keys inside a field, in the text of a number (`4`
   against `4.0`) or in spacing. So, per sample, after the field-by-field check: build the two texts below
   and compare them byte for byte. If they differ and the field-by-field check found nothing for that
   sample, add the difference `(sample, "the JSON bytes")`. The caller writes its JSON compact
   (`serde_json::to_string`), so the allowed differences can be taken out of the text itself:
   - `noflag`: in the new file's text, take out `,"diplotype_list":false`. It must be there exactly once;
     if not, the difference is `Flags`. In both texts, replace what the regular expression
     `"Tool_commit":"[^"\\]*"` finds (exactly once in each; if not, the difference is `Tool_commit`) by
     `"Tool_commit":""`. (The value is a commit id or a word, with no quote and no backslash in it. One that
     has either is reported, not guessed at.) The two texts must now be the same.
   - `flag`: in the flagged file's text, find `"Diplotype_list":` (exactly once; if not, the difference is
     `the JSON keys or their order`). Read the JSON value that starts right after it with
     `json.JSONDecoder().raw_decode(text, start)`. Take out everything from the `"` that opens the key to
     the end of that value and the one comma after it. (A comma always follows: the block stands before the
     four trust keys. If the next character is not a comma, the difference is
     `the JSON keys or their order`.) Then replace `"diplotype_list":true` (exactly once;
     if not, the difference is `Flags`) by `"diplotype_list":false`. The text must now be the same as the
     plain file's text.
   - In both modes the byte step adds a difference for a sample only when the field-by-field check found
     none for it, whatever its name (`the JSON bytes`, `Flags`, `Tool_commit`,
     `the JSON keys or their order`). So one fault is counted once.
5. Nothing else. It still never prints a field's value.

- [ ] **Step 3: Write the controls**

Create `experiments/candidate-set/controls.py`. It writes made-up records as JSON files into a fresh
folder (`tempfile.mkdtemp`), runs the example program on them
(`cyrius-rs/target/release/examples/diplotype_list_counts`), and prints one line per arm:
`K<n> <arm>: <what was seen> -> ok|FAILED`. It exits 1 if any line says `FAILED`. The records are built with
`record`, `exact` and `flat` of `test_list_model.py`; `SITE` is `g.42128071C>G`. Every block the example
prints is also given to `check_list.compare` and to `check_list.invariants(block, record, model)`, where
`model` is the second program built with the same changed number (so I8 expects the changed number) and the
block it is compared with is made with the same switch; a block that differs from the second program, or
that fails an invariant, is `FAILED`. (The second program takes the masked sites from the block's
`Sites_masked`, as in Task 1.) A traceback from any program the controls run is `FAILED`, whatever the exit
code.

| Control | What it proves | Good arm, must be seen | Broken arm, must be seen |
|---|---|---|---|
| K1 | The walk reads the counts the right way round. | `*2`+`*4` exact, depth 40, call `*2/*4`: `several_fit`, the 8 names of Task 4, `Call_on_list` true. | The same counts with alt and ref swapped at every entry: `none_fits`. |
| K2 | The cut-off rules out. | The K1 record with `SITE` = `40,0`: `none_fits`; the call's `Fails_at` is exactly `SITE`. | `--level 0`: `Call_on_list` true. |
| K3 | The spread number matters. | `SITE` = `14,26`: `none_fits`; `Fails_at` is exactly `SITE`. | `--rho 0.03`: `Call_on_list` true. |
| K4 | The checker catches a wrong block. | `check_list.py` on K1's record with the example's block put in as `Diplotype_list`: exit 0, line `agree`. | Seven broken inputs. Each must give exit 1, an empty stderr, and the stdout line named here (exit 1 alone is not enough: a crash gives it too). The last name dropped from `Fits`: a line with `DIFFERS: Fits`. `Fit[Copies]` of `Described[0].Weakest_site` times 0.999: `DIFFERS: Described[0].Weakest_site.Fit[`. `Fit[0]` of the same record, a fit far below the cut-off (2.2e-23), set to 0: the same line (numbers are compared relative at every size, R18). A key `Frequency` added: an `INVARIANT` line that starts `I9`. `Called` of `g.42126938C>T` in `Caller_sites` raised by 1: an `INVARIANT` line that starts `I12`. `Masked` of `Described[0].Weakest_site` set to `strand_bias_all` while `Sites_masked` is empty: an `INVARIANT` line that starts `I13`. The record without its `Diplotype_list` key: the line `NO BLOCK`. |
| K5 | The comparison of runs catches a change. | Three good arms, each `differences 0` and exit 0. `twice`: two copies of the plain folder. `flag`: the plain folder against the flagged folder. `noflag`: the old-style folder against the plain folder. | Each is reported, with exit 1. `twice`: one byte changed in the JSON of the copy; one byte changed in its TSV. `flag`: `Genotype` changed in the flagged copy; `Filter` changed; the TSV changed by one byte; `Diplotype_list` moved to the end of the record; another `Flags` field flipped; the first two keys inside `Variant_raw_count` swapped in the flagged copy (reported as `the JSON bytes`). `noflag`: `Genotype` changed in the new copy; the TSV changed by one byte; `Flags.diplotype_list` missing in the new copy; `Flags.diplotype_list` true in the new copy; another `Flags` field flipped; two keys of the record swapped; the first two keys inside `Variant_raw_count` swapped in the new copy (reported as `the JSON bytes`); `"Total_CN":4` written as `"Total_CN":4.0` in the new copy (reported as `the JSON bytes`). All three modes: two empty folders give `samples 0` and exit 1. |
| K6 | The mixed-in-DNA number matters. | `SITE` = `21,79`: `Call_on_list` true. | `--mix 0`: `Call_on_list` false. |
| K7 | The scope check is what stops other shapes. | The K1 record with `Total_CN` 5 and `CNV_group` `cn3`: `no_list`, reasons `total_cn`, `cnv_group`. | `--no-scope`: not `no_list`. |
| K8 | The read-pair step is what shortens the list. | `*1`+`*27` exact, `Variants_called` = [`g.42126938C>T`], call `*1/*27`: 11 names, the first `*1/*27`. With `Variants_called` = [] and call `*1/*1`: 56 names, none holding `*27`. `*27`+`*27` exact, the variant twice in `Variants_called`, call `*27/*27`: one name, `*27/*27`. The same with the variant once: 11 names, `*27/*27` not among them, `Call_on_list` false, `Fails_at_caller_sites` shows `Copies` 2 and `Called` 1. The first record with the variant three times in `Variants_called`: `none_fits`, `Fit_before_caller_sites` 95, the call's `Fails_at` empty, and `In_words` holds `together with the caller's own counts`. | `--no-caller-sites` on the second record: 95 names. `--no-caller-sites` on the fourth record: 95 names, `*27/*27` among them. `--no-caller-sites` on the fifth record: 95 names, and `In_words` no longer holds those words. |
| K9 | The same variants, split differently, show as a group. | `*1`+`*32` exact, call `*1/*32`: one group `*1/*32`, `*27/*41`, `*119/*162`; `Printed_by_caller` = [`*1/*32`]; the group has no key `Chosen_by`; `Call_narrowed_by` `none_recorded`. With `Resolved_by` `resolver`: `Call_narrowed_by` `resolver`. With call `*1/*32;*2/*4`: `Call_on_list` false, and `*27/*41` still has `Separation` `same_variants`. | The same counts with call `*2/*4`: `Printed_by_caller` empty, `Call_on_list` false, no described diplotype has `Separation`. |
| K10 | A masked site says so, and no fit changes. (This is the block only. The path from the call to the block is the whole-output test of Task 5.) | The K2 record plus the made-up key `Masked_sites` = [[`SITE`, `strand_bias_all`]]: `none_fits`; the call's `Fails_at` record of `SITE` has `Masked` `strand_bias_all`; `Sites_masked` holds that one site. | The same record without the key: `Masked` null and `Sites_masked` empty; still `none_fits`, with the same `Fails_at` site. |

For K5 the records need the full key set the comparison reads. The plain record is K1's record plus, at the
end and in this order: `Flags` (`{"het_check": false, "diplotype_list": false}`), `Filter` (`"PASS"`),
`Tool_commit` (`"new"`) and the four trust keys (`No_call`, `Repair`, `CN_evidence`, `Structure_vote`, each
`null`). The flagged record is the plain one with `Flags.diplotype_list` true and the example's block as
`Diplotype_list` directly before `No_call`. The old-style record is the plain one with `Flags` =
`{"het_check": false}` and `Tool_commit` = `"old"`. Each folder holds one `s.json` (`{"s": record}`) and one
`s.tsv` with a line of made-up text. The JSON files are written compact, as the caller writes them:
`json.dumps(doc, separators=(",", ":"))`. The check on the bytes depends on it. The broken arms that change
bytes only (keys swapped inside `Variant_raw_count`, `4` written as `4.0`) are made on the text or on the
ordered document, and each must leave the parsed values equal: the control checks that too, so that it is
the byte check that catches them.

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
git -C /home/parlar_ai/dev/cyrius-rs-candidate-set commit -m "controls: diplotype list — K1 to K10, each with an arm broken on purpose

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
  truth_on_list, n_same_variants_groups, call_narrowed_by, phenotype_of_listed, n_masked, check`. No read
  count is written to it.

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
writes `OUT_TSV` with the columns of "Produces" and prints the ten counts of Step 5, and nothing else. It
never prints or writes a read count. `call_on_list` and `truth_on_list` are `yes` or `no`, and `-` for a
sample with `no_list`. "A sample with a list" is one whose `Status` is not `no_list`: a `none_fits` sample
is one, with a list of length 0. A median is the usual one: the middle value, or the mean of the two middle
values. `check` is `agree` when the sample has exactly one line in `CHECK_TXT` and that line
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
4. `one_fits`: 0 samples (so 0 where the one is the truth, and 0 with `Fit_before_caller_sites` = 1).
5. Length of `Fits`: median 4, largest 8, at most ten: 2.
6. `Fit_before_caller_sites` larger than the list: 1 sample (`good`, 9 against 8); equal to 1: 0 samples.
7. `Same_variants`: 0 samples with a group.
8. `Phenotype_of_listed` among the `several_fit` samples: one value, once.
9. `Sites_masked`: 0 samples with a masked site, 0 masked sites in all.
10. `Pairs_fit` larger than the list: 1 sample (`good`, 10 against 8); two or more call options on the
    list: 0 samples; either: 1 sample.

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
   list (`none_fits` samples count, and their truth is not on it); which are not.
4. Of the `one_fits` samples: in how many the one diplotype is the truth; and in how many
   `Fit_before_caller_sites` is 1. In those the one rests on the panel sites alone. In the others it rests
   on the caller's counts at the read-pair sites as well.
5. The length of `Fits` over the samples with a list (`none_fits` counts as 0): median, largest, how many
   have at most ten.
6. The read-pair step: in how many samples `Fit_before_caller_sites` is larger than `len(Fits)`; how many
   samples have `Fit_before_caller_sites` = 1.
7. `Same_variants`: how many samples have a group; among those, how often each `Call_narrowed_by` value
   shows.
8. `Phenotype_of_listed` among the `several_fit` samples: how many of each value.
9. `Sites_masked`: how many samples have at least one masked site; how many masked sites in all; how many
   of each `By`. This is the first run of the mark on real reads. A count of 0 says nothing about whether
   the mark works: the whole-output test of Task 5 is the check of that (Limits).
10. Where `Differs_from_call` can leave a difference out (Limits), among the samples with a list: (a) in
    how many `Pairs_fit` is larger than the number of names in `Fits` (only there can a listed diplotype
    have two fitting table pairs); (b) in how many two or more options of the call are on the list; (c) in
    how many (a) or (b) holds. In every other sample with a list each `Differs_from_call` is complete. It is
    an upper bound: two table pairs of one diplotype often carry the same panel variants.

Predictions, written before the run. Each is PREDICTED, not run.

| What | Predicted | From |
|---|---|---|
| `no_list` | 0 | all 63 were plain two-copy calls in November |
| `Fit_before_caller_sites` = 1 | 14 | November: one left 14. The counts at a few sites may have changed since (three merges into master), so this can be off by a few. |
| `one_fits` | 31 | design page section 6: 14, plus 17 whose extra diplotypes came only from the read-pair sites |
| `Call_on_list` false | 0 | November: 63 of 63 were left by the panel sites. Not certain: the read-pair step is new here, and a call made by the fuzzy match or by a rule need not carry exactly the variants in `Variants_called`. |
| truth not on the list | 0 | November: 0. Not certain: the read-pair step can drop the truth when the caller's count at such a site is wrong. |
| `one_fits` with `Fit_before_caller_sites` = 1 | 14 | the same 14 as above: these rest on the panel sites alone. The other 17 of the 31 rest on the caller's read-pair counts as well. |
| samples with a masked site | not predicted | never counted before |
| `Pairs_fit` larger than the list; two or more call options on the list | not predicted | never counted on real reads. On made-up counts at exact shares the first happens often (`*2/*4` at depth 40: 10 pairs, 8 names). |

A missed prediction is written on the result page as "predicted X, found Y", with the samples named. The
cause is looked up in the blocks themselves, never in the reads. No number of the rule is changed.

- [ ] **Step 6: Write the result page and commit**

Create `experiments/candidate-set/RESULT.md`. Its first line: PASSED or FAILED for the five gates together,
then on the same line `truth not on the list: N of M samples with a list; call not on the list: N`. Then
the five gates with the printed lines; the ten counts; the table of predictions against findings; the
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
- **`Call_narrowed_by` is about the call, not about a group**, and it can say `none_recorded`: today's
  caller does not record two of its narrowing steps. Which step, if any, chose between the members of a
  `Same_variants` group is not known, and the block does not say.
- **A masked site is marked; what tests the mark, and what does not.** The helper `masked_sites` is
  unit-tested for both names. The whole path from the call to the block is tested on a made-up BAM for
  `noisy_var_strand_filter` only (Task 5). `strand_bias_all` has no such test: it needs the flag
  `--strand-bias-all` and several alt reads on one strand, which would also change the call of the made-up
  sample. The second program does not check the list of masked sites: it takes the list from the block, and
  I13 checks only that each mark is possible. The 63-sample look is the first run on real reads (count 9),
  and a 0 there proves nothing.
- **Read `Masked` together with `Called`.** A masked site can be one the caller could not call (`Called` is
  `null`): the caller calls a noisy site with the alt count as given and with it emptied, and gives no call
  when the two differ. Then it did not read the emptied count as "no copy". The mark covers the two strand
  tests only. A site where `Raw` and `Called` disagree for another reason (the copy-number call, a rule of
  the matcher) carries no mark.
- **A diplotype can be on the list only because no read covers a site where it is certain to differ from
  the call.** Its entry says `no_reads_at_listed_sites`, and `Sites_no_reads` names the sites.
- **`Differs_from_call` is not every difference** (choice S5). It lists a site only when the two differ
  there whatever their sub-alleles and whichever option of the call is the real one. Two diplotypes can
  also differ at a site with reads in a way that depends on one of these. Such a site is not listed, and
  neither `Separation` nor the sentence denies it. It needs one of two things. One: a listed diplotype, or
  the call, with two or more fitting table pairs that differ at a panel site (16 of the 168 main alleles
  have more than one table row, `*1`, `*2`, `*4` and `*10` among them). Two: a call with two or more
  options on the list (R19). When one option of the call is on the list and `Pairs_fit` equals the number
  of names in `Fits`, neither is there, and every `Differs_from_call` is complete.
  The size of the first was counted on made-up counts (2026-12-11;
  `experiments/candidate-set/unlisted_differences.py`, its output in `unlisted_differences.out`). A made-up
  sample is one table pair at its exact read shares at one depth, with that pair as today's call (one
  option). A listed diplotype is counted when every pairing of one of its fitting table pairs with one of
  the call's differs at some site with reads that is not listed (the site may be another one for each
  pairing). At depth 40, in 60 samples spread evenly over the table: 0 of 260 listed diplotypes. At depth
  25, for the 28 pairs of seven common main alleles (`*1`, `*2`, `*3`, `*4`, `*6`, `*10`, `*41`): 0 of 149.
  At depth 15, for the same 28: 40,690 of 186,024 (about 1 in 5), in lists of 161 to 8,875 names; for 11 of
  the 40,690 no site is listed at all. So on made-up counts the gap
  opens only where the list is already too long to read. It was not counted on real reads, and not at all
  for a call with two options; count 10 of Task 8 gives an upper bound for both on the 63 samples. This is
  the third fix on the comparison with the call (R6, R13, R16). Comparing table pair by table pair, and
  option by option, would close the gap. Whether to do that is the owner's choice (see "Revision 3").
- **The last sentence gives the raw counts of the site it names.** It does not say when that site is masked
  or was not callable. The site's record in `Differs_from_call` does (`Masked`, `Called`).
- **`Fails_at` shows one table pair of the call**, the one that comes closest. Of pairs that come equally
  close (tied), it is the first in the order of the table. Other table pairs of the same diplotype (other
  sub-alleles) fail at other sites. They are not shown.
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
- **What the cut-off means:** if the model is right, the panel sites drop the truth in at most about 1 in 100
  two-copy samples. Not proven. It says nothing about the read-pair step: there the list takes the caller's
  count as it is, the model judges nothing, and no rate is known.
- **Sites are judged as if separate**, though most fragments count at two or more sites. Mixed-in DNA is
  allowed up to 3 % always.
- **Six table rows can never be on a list:** the rows with `exon9gc` (`*4.013`, `*36`, `*36.004`, `*36.005`,
  `*83`, `*141`).
- **The list rests on the caller's counts at the three read-pair sites**, also when `Raw` and `Called`
  disagree there. The simulated sample of `whole_output.rs` is the example: `Raw` `50,50`, `Called` 0. In
  the second program's block for it (the pinned block of Task 6; PREDICTED for the Rust build) ten
  diplotypes fit the panel sites and one is left. The block says so in the `Note` and in the sentence
  (`Before the caller's own counts at the three read-pair sites were applied, 10 fit.`), and it shows both
  numbers. It does not judge them.
- **Fits within float noise of each other count as equal** (1 part in 1,000 million, at every size of fit).
  Which of two such sites or pairs is shown is then decided by the order of the site file or of the table,
  not by the reads. Whether a pair fits is never decided that way: its smallest fit itself meets the
  cut-off. Two things could still come out differently in the two programs, because their tails differ by
  up to 8 parts in a million million. A smallest fit that close to the cut-off could fit in one program and
  not in the other. And two fits whose difference is that close to the edge of the tie rule (1 part in
  1,000 million) could count as tied in one program and not in the other. Neither was seen on the made-up
  counts. On real data either would show as a difference at gate G4, and its cause would be looked up by
  hand.
- **Listed diplotypes are not compared with each other** when today's call is not on the list.
- **A sample with reads at few panel sites gets a very long list** (one judged site, made-up: 9,870 names).
  There is no size cap on `Fits`.
- **Two walks side by side** (`rule_out::judge` and the new one) until the owner decides in Task 8.
- **Two count models side by side** (this rule and the ranking model of `--candidate-ranking`), as the
  design page says. Not changed here.

## Fixes are tagged

A fix made while building names the choice of this plan it patches (S1 to S6, O1 to O16), in its commit
message. When one choice has three patches, building stops and that choice goes back to the owner.
