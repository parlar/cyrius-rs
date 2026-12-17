# Split Filter Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or
> superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** With the new flag `--split-filter`, the JSON gets two more fields. `Data_filter`: is the quality of the read and
copy-number data good enough? `Genotype_filter`: did matching against the star-allele definitions leave one diplotype (the
pair of star alleles, like `*2/*4`), or did a later step choose it? No call, no `Filter` and no other field changes.

**Architecture:** The matcher and the two opt-in data checks record what they did (`MatcherChoices`, `FilterFacts`) on the
finished call. A new module, `cyrius-rs/src/caller/split_filter.rs`, turns the finished call into the two fields. `main`
writes them into the JSON at one place, after everything else is done.

**Tech Stack:** Rust (MSRV 1.85), `serde_json`, `rust-htslib` in the tests; Python 3 standard library for the two check
scripts. No new dependency.

**Status: APPROVED by the owner on 2026-12-17, with the ten departures. LOCKED: not edited after this commit.** When it was
approved, no production code existed and nothing had been run on real samples.

Spec: `docs/design/2026-12-16-split-filter.md` and `docs/design/2026-12-16-split-filter-details.md` (agreed 2026-12-16,
Q1 = no, Q2 = own plan).
Working folder: the git worktree `/home/parlar_ai/dev/cyrius-rs-split-filter`, branch `feat/split-filter`. The plan and its
patches are committed there before Task 1 starts.

## What the owner is asked to approve

1. The build, as described in tasks 1 to 5.
2. The ten departures from the agreed design page, listed below. Two of them matter most: departure 1 drops a rule of the
   page that would have hidden some choices by allele frequency, and departure 9 compares the old and the new build on 114
   benchmark files instead of 63.

## What the user of the caller gets

One constructed sample, run through the prototype (simulated reads, uneven coverage, a header that shows dropped reads):

| Field | Value |
|---|---|
| `Genotype` | `*1/*2` |
| `Filter` (as today) | `LowQ_coverage_MAD` |
| `Data_filter` (new) | `LowQ_coverage_MAD;Multimapper_depleted` |
| `Genotype_filter` (new) | `Chosen_by_frequency` |

Another simulated sample gives `*1/*142` with `Filter` = `PASS` and `Genotype_filter` = `Chosen_by_reads`: today's `PASS`
does not show that read evidence chose between two diplotypes.

## What the user does not get

- **No corrected call.** The flag shows more; it changes no call.
- **No warning about reads lost to mismapping.** Both fields can be `PASS` on a wrong call.
- **No genotype quality (GQ, Phred-scaled, as in VCF).** It gets its own plan.
- **Not in the TSV.** The two fields are in the JSON only.

Not known: how many calls that are `PASS` today will not be `PASS` in both fields. Counting it on real samples needs its own
locked plan.

## Global Constraints

- Without the flag, the output is byte-identical to master `05cb589` apart from `"split_filter":false` in `Flags` (and
  the build's own `Tool_commit`).
- With the flag, everything but the two new keys and `Flags` is byte-identical to the same run without it: JSON, TSV
  and log lines.
- Field names and reason texts exactly as in Task 3. Reasons are joined by `;` in the fixed order. A no-call has `null`
  in both fields.
- Never read NA07056, NA21781 or HG00423. Never run `--zone-filter` or `--evidence-table` on real files.
- On real files the check prints pass or fail only. It prints no value and no count of a reason, and keeps no output.
- No cut-off, constant or call rule is changed.
- Run cargo as `env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo ...`. Two copies of the source never share a
  target folder.
- The worktree and the branch are the only place to write in the repository. Never write in
  `/home/parlar_ai/dev/cyrius-rs`. No merge and no push.
- If a patch does not apply, or a step gives another result than written here, stop and report. Do not edit a test,
  `check.py` or an expected value to make it fit.
- Commit messages end with the `Co-Authored-By` line of the session that runs the plan. The commands below hold the line of the
  session that wrote it; if another model runs them, use its line.
- Every command block can be run in a fresh shell.

## How this plan was checked

The whole change was built once as a throwaway prototype, then cut into the eight patches in
`docs/superpowers/plans/2026-12-16-split-filter/`. Four reviewers read the first version; the tests, the check scripts and the
text were corrected after that, and everything was measured again. The command blocks of tasks 1 to 4, and of Task 5 up to the
two builds, were then run as they stand here on a clean copy, each block in a fresh shell. Every "expected" below was measured
there, on 2026-12-16. All samples were simulated.

| Check | Result |
|---|---|
| Whole test suite after tasks 1, 2, 3, 4 | 440, 443, 450, 459 passed; 0 failed; 1 ignored (master: 439) |
| `check.py` on 8 simulated BAMs, 3 settings (24 pairs), right build | 0 failed, without and with the flag |
| The same, build that writes `PASS` everywhere | 12 of 24 failed |
| The same, build that copies `Filter` into both fields | 12 of 24 failed |
| The same, build whose extra checks write log lines | 2 of 24 failed |
| `break_on_purpose.py` (Task 5) | 46 broken builds, 46 caught; no test fails on the unbroken code |
| `check.py` with one of its rules or comparisons taken out | 27 broken checkers; its selftest fails on all 27 |
| Clippy warnings, master against the new code, by file and lint | the same 28; one of them now counts 11 arguments instead of 10 |

## The two code facts the design page left open

The design page asked for two facts before the tests are frozen. Both were read in the code and tested on 2026-12-16.

- **Can a candidate get a score that is not a finite number?** Then the resolver would drop it, and `Chosen_by_reads` would
  show a choice that was none. No: the error chance of a base is kept between 1e-10 and 0.5, so every score is finite (576
  constructed reads, with up to 100,000 sites each, all finite).
- **Can the call text be empty without `no_match`?** No: of the 3,522,922 rows in all the tables, none gives an empty text, and
  `main` drops a `no_match` before the fields are made. If one came through, `Genotype_filter` would read
  `Not_assigned_to_haplotypes`, not `PASS`.

## Where the build departs from the design pages

The owner approves these together with the plan.

1. **`Chosen_by_frequency` is recorded where the choice is made, not read from `Call_info`.** In some `*68` CNV groups the
   matcher runs several times and then reports `unique_match`, although the rare-allele list had dropped a diplotype in one of
   the runs. Reading `Call_info`, as the page says, would miss that. So the rule "every `Chosen_by_frequency` has `Call_info` =
   `pick_common_allele`" (T3h) is dropped; the reverse stays. A `*68` call can show `Chosen_by_frequency;Chosen_by_rule`: the list
   dropped a diplotype in one of the runs, and the last entry was then taken.
2. **The spacer and consistency checks also run on calls taken straight from the CNV group, like `*5/*5`.** The details page says
   that they cannot. Master already runs them there, and the build keeps that.
3. **No debug assertion for `Unknown_route`.** A unit test forces the value, and the other tests check that it never appears.
4. **`crossing_flag` is in the list of consistency labels.** It is never set today. `Filter` and `Data_filter` then read one list.
5. **The test case "duplicates that collapse to one name" is dropped.** It was not reachable for any of the 28 CNV
   groups, with no spacer copy number and with 0 to 6.
6. **Both fields are written in one place after `finish_call`.** No test through the binary can reach `Header_unreadable` and
   `Upstream_zone_misfit`. A check on the source text pins instead that `main` hands over the header result and the Evidence
   block. It is a check of the text, not of the behaviour: it cannot see a wrong value made earlier in `main`.
7. **T2 is its own, stricter test.** It compares the JSON and the TSV byte for byte and the log line for line on six simulated
   inputs, with and without the three data checks.
8. **Not every reason has a test through the binary.** Through the binary: no reason, no-call, `LowQ_coverage_MAD`,
   `Multimapper_depleted`, `Spacer_CN_inconsistent`, `Conversion_map_chimeric_in_cn2`, `Unknown_sites_unmatched`,
   `More_than_one_possible_genotype`, `Fuzzy_match`, `Chosen_by_frequency`, `Chosen_by_reads`. On constructed records in unit
   tests: `LowQ_high_CN`, `Unknown_sites_resolved`, `Copy_added_to_match`, `Allele_*`, `Upstream_zone_misfit`,
   `Header_unreadable`, `Evidence_error`, `Not_assigned_to_haplotypes`, `Chosen_by_rule`.
9. **The old and the new build are compared on 114 benchmark files, not only on the 63 that earlier tests have used up.** The
   page allows only the 63. None of those calls has a deletion, a hybrid or an extra copy, so such calls would never be compared. The
   job on the four small faults compared two builds on the same 114 files. Only "the same" or "different" is printed. The runs
   with `--split-filter` stay on the 63, so the two new fields are not tried on a real sample with `*5`, `*68` or extra copies.
10. **The old build is master `05cb589`.** The page names `456f715`, which was master when it was written. `Tool_commit` differs
    between any two builds and is left out of the comparison.

## Files

| File | What changes |
|---|---|
| `cyrius-rs/src/types.rs` | `MatcherChoices`, `FilterFacts`; new fields on `StarCall`, `D6Call`, `FeatureFlags` |
| `cyrius-rs/src/caller/match_star_allele.rs` | the matcher records which step chose |
| `cyrius-rs/src/caller/consistency.rs` | `spacer_misfit`, `ConsistencyResult::flags`, a `quiet` switch for the log |
| `cyrius-rs/src/caller/split_filter.rs` (new) | the two fields, as pure functions |
| `cyrius-rs/src/main.rs` | `apply_data_checks`, `insert_split_filter`, the flag |
| `cyrius-rs/tests/whole_output.rs`, `cyrius-rs/tests/output_provenance.rs` | whole-output tests, the list of flags |
| `README.md` | the flag, the two fields, what two `PASS` means and does not mean |
| `experiments/split-filter/` (new) | the two check scripts and `RESULT.md` |

Each task below has a test patch and a code patch. The patches are the full code; read them before applying.

---

### Task 1: The matcher records which step chose

**Files:**
- Modify: `cyrius-rs/src/types.rs`, `cyrius-rs/src/caller/match_star_allele.rs`
- Test: `cyrius-rs/src/caller/match_star_allele.rs` (`each_step_that_chooses_one_diplotype_leaves_its_mark`, twelve cases on
  the real star table)

**Interfaces:**
- Consumes: nothing.
- Produces: `types::MatcherChoices { by_frequency: bool, by_rule: bool, by_reads: bool }` (`Copy`, `Default`,
  `PartialEq`) and `StarCall.choices: MatcherChoices`. `call_star68_cn1` and `call_star68` return
  `(RawStarCall, MatcherChoices)`.

- [ ] **Step 1: Apply the failing test**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
git -C $W apply --index docs/superpowers/plans/2026-12-16-split-filter/1-test.diff
```

- [ ] **Step 2: Run it and see it fail**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
cd $W/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --lib each_step_that_chooses
```

Expected: it does not compile, 7 errors; `MatcherChoices` and the field `choices` do not exist.

- [ ] **Step 3: Apply the code**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
git -C $W apply --index docs/superpowers/plans/2026-12-16-split-filter/1-code.diff
```

- [ ] **Step 4: Run the test, then the whole suite**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
cd $W/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --lib each_step_that_chooses
env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --no-fail-fast 2>&1 | grep '^test result' | awk '{p+=$4; f+=$6; i+=$8} END {print p" passed, "f" failed, "i" ignored"}'
```

Expected: `1 passed`; then `440 passed, 0 failed, 1 ignored`.

- [ ] **Step 5: Commit**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
git -C $W commit -m "code: split filter - the matcher records which step chose the diplotype" -m "Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
```

### Task 2: The two data checks keep every failed check

**Files:**
- Modify: `cyrius-rs/src/caller/consistency.rs`, `cyrius-rs/src/main.rs`, `cyrius-rs/src/types.rs`
- Test: `cyrius-rs/src/caller/consistency.rs` (two tests, the first in that file), `cyrius-rs/src/main.rs`
  (`the_data_checks_replace_four_labels_and_keep_every_failed_check`)

**Interfaces:**
- Consumes: `MatcherChoices`, `StarCall.choices` (Task 1).
- Produces:
  - `consistency::spacer_misfit(cnvtag: &str, total_cn: u32, spacer_cn: Option<u32>) -> Option<(u32, u32)>` (expected, observed)
  - `ConsistencyResult::flags(&self) -> Vec<String>`; `run_consistency_checks` takes a last argument `quiet: bool`
  - `types::FilterFacts { unknown_sites_unmatched: bool, unknown_sites_ambiguous: bool, choices: MatcherChoices,
    spacer_cn_inconsistent: bool, consistency_flags: Vec<String> }` and `D6Call.filter_facts: FilterFacts`
  - in `main.rs`: `apply_data_checks(filter: String, spacer_misfit: bool, consistency: Option<impl FnOnce(bool) -> Vec<String>>,
    split_filter: bool, facts: &mut FilterFacts) -> String`

The `Filter` must come out as before: the first failed check replaces `PASS`, `Fuzzy_match`, `Unknown_sites_unmatched` or
`Unknown_sites_resolved`, the spacer check first. The call to `apply_data_checks` passes `false` for `split_filter`; Task 4 replaces it.

- [ ] **Step 1: Apply the failing tests**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
git -C $W apply --index docs/superpowers/plans/2026-12-16-split-filter/2-test.diff
```

- [ ] **Step 2: Run them and see them fail**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
cd $W/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --lib consistency::
env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --bins the_data_checks
```

Expected: neither compiles. Library, 10 errors: `spacer_misfit` and `flags` do not exist. Binary, 5 errors: `FilterFacts` and
`apply_data_checks` do not exist.

- [ ] **Step 3: Apply the code**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
git -C $W apply --index docs/superpowers/plans/2026-12-16-split-filter/2-code.diff
```

- [ ] **Step 4: Run the tests, then the whole suite**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
cd $W/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --lib consistency::
env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --bins the_data_checks
env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --no-fail-fast 2>&1 | grep '^test result' | awk '{p+=$4; f+=$6; i+=$8} END {print p" passed, "f" failed, "i" ignored"}'
```

Expected: `2 passed`; `1 passed`; then `443 passed, 0 failed, 1 ignored`.

- [ ] **Step 5: Commit**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
git -C $W commit -m "code: split filter - the spacer and consistency checks keep every failed check" -m "Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
```

### Task 3: The two fields as pure functions

**Files:**
- Create: `cyrius-rs/src/caller/split_filter.rs`
- Modify: `cyrius-rs/src/caller/mod.rs`
- Test: in `split_filter.rs`, seven tests

**Interfaces:**
- Consumes: `D6Call.filter_facts` (Task 2); `evidence::zone_filter`, `evidence::ZONE_FILTER_LABEL` (exist already).
- Produces:
  - `split_filter::data_filter(call: &D6Call, mad_threshold: f64, header_drops_multimappers: Option<bool>,
    zone_evidence: Option<&serde_json::Value>) -> Option<String>`
  - `split_filter::genotype_filter(call: &D6Call) -> Option<String>`

The values, in this order:

| `Data_filter` | Set when |
|---|---|
| `LowQ_high_CN` | no copy number from the GMM and a depth estimate above 7.5, which is then rounded |
| `Unknown_sites_unmatched`, `Unknown_sites_resolved` | target sites without a usable count, and no match / several matches |
| `Copy_added_to_match` | one copy of a variant was added to get a match (`Repair` is set) |
| `Spacer_CN_inconsistent`, then the consistency labels | with `--spacer-cn-check` / `--consistency-check` |
| `LowQ_coverage_MAD` | `Coverage_MAD` above the limit used for `Filter` (0.11) |
| `Multimapper_depleted` | the header shows a step that drops multi-mapped reads |
| `Upstream_zone_misfit` | with `--zone-filter` |
| `Header_unreadable`, `Evidence_error` | a check could not run (no readable header; an error in the Evidence block) |

| `Genotype_filter` | Set when |
|---|---|
| `More_than_one_possible_genotype` | the call has a `;` |
| `Not_assigned_to_haplotypes` | the call has neither `;` nor `/` |
| `Fuzzy_match` | `Call_info` starts with `fuzzy_match` |
| `Chosen_by_frequency` | the rare-allele list dropped the other diplotypes |
| `Chosen_by_rule` | a `*68` call took the last candidate of its list |
| `Chosen_by_reads` | read-backed phasing, the resolver or a cn2 phase rule chose |
| `Unknown_route` | a `Call_info` or a step without a name here; it keeps such a call from reading `PASS` |

One test goes through all 73,728 combinations of the inputs and compares the two fields with `Filter`, built from the
caller's own functions.

- [ ] **Step 1: Apply the failing tests** (with them comes a stub that always returns `PASS`)

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
git -C $W apply --index docs/superpowers/plans/2026-12-16-split-filter/3-test.diff
```

- [ ] **Step 2: Run them and see them fail**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
cd $W/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --lib split_filter
```

Expected: `0 passed; 7 failed`.

- [ ] **Step 3: Apply the code**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
git -C $W apply --index docs/superpowers/plans/2026-12-16-split-filter/3-code.diff
```

- [ ] **Step 4: Run the tests, then the whole suite**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
cd $W/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --lib split_filter
env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --no-fail-fast 2>&1 | grep '^test result' | awk '{p+=$4; f+=$6; i+=$8} END {print p" passed, "f" failed, "i" ignored"}'
```

Expected: `7 passed`; then `450 passed, 0 failed, 1 ignored`.

- [ ] **Step 5: Commit**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
git -C $W commit -m "code: split filter - Data_filter and Genotype_filter as pure functions" -m "Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
```

### Task 4: The flag, the output and the README

**Files:**
- Modify: `cyrius-rs/src/main.rs`, `cyrius-rs/src/types.rs`, `cyrius-rs/src/caller/match_star_allele.rs` (four test fixtures
  get the new flag), `README.md`
- Test: `cyrius-rs/src/main.rs` (two new tests, one count), `cyrius-rs/tests/output_provenance.rs` (one new test, the list of
  flags), `cyrius-rs/tests/whole_output.rs` (six new tests, four new simulated inputs, the pinned `Flags` text)

**Interfaces:**
- Consumes: `data_filter`, `genotype_filter` (Task 3); `apply_data_checks` (Task 2).
- Produces: `FeatureFlags.split_filter: bool`, the option `--split-filter`, and in `main.rs`
  `insert_split_filter(call_json: &mut serde_json::Value, call: &D6Call, features: &FeatureFlags,
  header_drops_multimappers: Option<bool>, evidence: Option<&serde_json::Value>)`. It writes `Data_filter`, then
  `Genotype_filter`, just before `No_call`. The Evidence block counts only with `--zone-filter`, as for `Filter`.

- [ ] **Step 1: Apply the failing tests**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
git -C $W apply --index docs/superpowers/plans/2026-12-16-split-filter/4-test.diff
```

- [ ] **Step 2: Run them and see them fail**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
cd $W/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --bins split_filter
env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --test output_provenance
env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --test whole_output
```

Expected: the binary's tests do not compile, 3 errors (`split_filter`, `insert_split_filter`); `12 passed; 3 failed`;
`6 passed; 7 failed`.

- [ ] **Step 3: Apply the code**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
git -C $W apply --index docs/superpowers/plans/2026-12-16-split-filter/4-code.diff
```

- [ ] **Step 4: Run the tests, then the whole suite**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
cd $W/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --bins split_filter
env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --test output_provenance
env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --test whole_output
env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo test --no-fail-fast 2>&1 | grep '^test result' | awk '{p+=$4; f+=$6; i+=$8} END {print p" passed, "f" failed, "i" ignored"}'
```

Expected: `2 passed`; `15 passed`; `13 passed`; `459 passed, 0 failed, 1 ignored`.

- [ ] **Step 5: Commit**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
git -C $W commit -m "code: split filter - --split-filter writes Data_filter and Genotype_filter" -m "Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
```

### Task 5: Break it on purpose, then compare on real files

The comparison shows that nothing else changed. It says nothing about whether a call is right.

**Files:**
- Create: `experiments/split-filter/break_on_purpose.py`, `experiments/split-filter/check.py` (copied, unchanged),
  `experiments/split-filter/RESULT.md`
- Modify: `docs/design/2026-12-16-split-filter.md` (the status line)

**Interfaces:**
- Consumes: the commit of Task 4; `experiments/six-trust/files_B.txt` (the 114 benchmark files);
  `experiments/d43-pass/q_samples.tsv` (the 63 samples that earlier work has already used up). `check.py` reads the BAM files in
  `/home/parlar_ai/dev/pdx_caller/data/benchmark` and `/home/parlar_ai/dev/cyrius-rs/benchmark` and never writes there.
- Produces: `RESULT.md`.

- [ ] **Step 1: Copy the scripts and commit them before they run**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
mkdir -p $W/experiments/split-filter
cp $W/docs/superpowers/plans/2026-12-16-split-filter/{check.py,break_on_purpose.py} $W/experiments/split-filter/
python3 -P -B $W/experiments/split-filter/check.py selftest
git -C $W add experiments/split-filter
git -C $W commit -m "code: split filter - the check scripts, before any run on real files" -m "Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
```

Expected: `selftest: 37 cases, wrong: []`.

- [ ] **Step 2: Break the code on purpose, one place at a time** (on copies; it takes long, so start it as a background command
  and wait for its end)

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
WORK=/home/parlar_ai/cyrius-research/split-filter
mkdir $WORK && python3 -P -B $W/experiments/split-filter/break_on_purpose.py $W $WORK/broken --copies 10 > $WORK/broken.out
grep -v '^RED' $WORK/broken.out
```

`mkdir` stops when the folder is already there: then look first what it is. The script prints only at its end.

Expected: two lines, `GREEN: the unbroken code` and `46 broken builds, 46 caught; the unbroken code: 0 red tests`. Any `NOT CAUGHT`,
`TEXT NOT FOUND`, `DOES NOT COMPILE` or `TIMEOUT` is a failure.

- [ ] **Step 3: Build master and the new code, each in its own folder, and compare their clippy warnings**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
WORK=/home/parlar_ai/cyrius-research/split-filter
for c in old:05cb589 new:HEAD; do
  d=$WORK/${c%%:*}; mkdir $d && git -C $W archive ${c##*:} cyrius-rs | tar -x -C $d
  (cd $d/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo build --release)
done
for b in old new; do
  md5sum $WORK/$b/cyrius-rs/target/release/cyrius-rs
  $WORK/$b/cyrius-rs/target/release/cyrius-rs --help | grep -c -- --split-filter
done
lint() { (cd $1/cyrius-rs && env -u CARGO_TARGET_DIR -u RUSTFLAGS -u RUSTC_WRAPPER cargo clippy --all-targets --message-format=short 2>&1 | grep -E '^(src|tests|examples)' | sed -E 's/:[0-9]+:[0-9]+:/:/' | sort); }
diff <(lint $WORK/old) <(lint $WORK/new)
```

Expected: two different md5 sums; `0` after the first (the old build does not know the flag) and `1` after the second. Then one
warning that was there before and now counts one argument more, and nothing else:

```text
7c7
< src/caller/consistency.rs: warning: this function has too many arguments (10/7)
---
> src/caller/consistency.rs: warning: this function has too many arguments (11/7)
```

- [ ] **Step 4: Compare on real files**

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
WORK=/home/parlar_ai/cyrius-research/split-filter
OLD=$WORK/old/cyrius-rs/target/release/cyrius-rs; NEW=$WORK/new/cyrius-rs/target/release/cyrius-rs
python3 -P -B $W/experiments/split-filter/check.py noflag --old $OLD --new $NEW
python3 -P -B $W/experiments/split-filter/check.py flag --new $NEW
```

Three settings each (`SETTINGS` in `check.py`):
- default: no flag
- benchmark: `--strand-bias-all --fuzzy-match --changepoint-hybrid --het-check`
- data checks: `--strand-bias-all --changepoint-hybrid --hmm-cnv --phase-readpair --spacer-cn-check --consistency-check`

Expected: `342 pairs of runs compared, 0 with a failed check`, then `189 pairs of runs compared, 0 with a failed check`.

The broken control builds of step 2 are not run here: their number of failures would show how often the reasons occur on
real samples, and that count needs its own plan.

**The rule, fixed now:** one failed check in either mode means that the change is not ready. Write down which check failed and for
which sample, stop, and bring it to the owner, also when the fault seems to be in `check.py`: the owner decides. `check.py` is not
changed after this step has started.

- [ ] **Step 5: Write the result and commit it**

`RESULT.md` holds: the two commits and md5 sums, the last lines of steps 2 and 4 as printed, the suite total, and the
section "What the user does not get" of this plan. On the design page, the status sentence "Nothing is built yet."
becomes "Built on `feat/split-filter`, not merged; result in `experiments/split-filter/RESULT.md`." Nothing in `$WORK` is needed
after that.

```bash
W=/home/parlar_ai/dev/cyrius-rs-split-filter
git -C $W add experiments/split-filter/RESULT.md docs/design/2026-12-16-split-filter.md
git -C $W commit -m "result: split filter - no call and no Filter changed" -m "Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
```

If a check failed, the message says which instead.

- [ ] **Step 6: Review the whole branch, then report**

Review the diff `05cb589..HEAD` as one piece. Then tell the owner the result. Merging is the owner's choice.

---

## Where each demand of the design page is met

| Design page | Here |
|---|---|
| T1: without the flag nothing changes | Task 4 (the pinned whole output); Task 5, `noflag`, 342 pairs; departures 9 and 10 |
| T1 control: one extra key without the flag must fail | Task 5, step 2, "the two keys are written without the flag" |
| T2: with the flag only the two keys and `Flags` change, also with the other checks | Task 4 (`with_split_filter`); Task 5, `flag`, 189 pairs; departure 7 |
| T3: rules on every record | Task 3 (73,728 combinations); Task 5, `flag` |
| T4: one test per reason, red when its reason is taken out | Tasks 1 to 3; Task 5, step 2; departure 5 |
| T5: whole output with hand-written answers, two broken builds must fail | Task 4; Task 5, step 2, first two cases; departure 8 |
| README sentence: two `PASS` does not mean correct | Task 4 |
