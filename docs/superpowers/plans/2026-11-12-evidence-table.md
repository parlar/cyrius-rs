# Evidence Table (first version, display only) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** an opt-in `--evidence-table` flag that adds an `Evidence` block to each sample's JSON. The block holds 10 rows, and only the D43 row is judged, with the frozen zone-noise constants. No call, genotype or `Filter` changes.

**Architecture:** a new module `cyrius-rs/src/caller/evidence.rs` holds the pure parts: hash, thinning, cells, vote, predicate, coverage conditions, judged rule and rows. A small BAM layer in the same module reads name sets with the crate's own `get_reads_by_region` / `merge_reads`, plus gene-blind site names and control depth. `main.rs` calls it after `d6_star_caller` only when the flag is set. A Rust example program prints the numbers so that Python tests can compare them with the experiment's own code.

**Tech Stack:** Rust (rust-htslib, serde_json, clap) in `cyrius-rs/`; Python 3 + pysam + samtools for the equivalence tests, reusing `experiments/zone-noise/` (`analysis.py`, `gene_blind.py`, `tests/madeup_cohort.py`).

Spec: `docs/superpowers/specs/2026-11-12-evidence-table-design.md` (commit `6c5ff03` plus the spacer-row fix).

## Global Constraints

- Worktree `/home/parlar_ai/dev/cyrius-rs-evidence`, branch `feat/evidence-table`. Every git command uses `git -C /home/parlar_ai/dev/cyrius-rs-evidence`, and every commit is preceded by `git -C /home/parlar_ai/dev/cyrius-rs-evidence branch --show-current`, which must print `feat/evidence-table`.
- **No run with `--evidence-table` on any real BAM** (benchmark, HPRC, held-out). The block holds per-zone CYP2D6 numbers, and the benchmark test's plan is not locked. Made-up BAMs only. Task 6 runs real benchmark BAMs **without** the flag only.
- Without the flag, no behaviour changes. The existing `cargo test --release` count must stay green: 262 passed, 1 ignored at `5671615`, plus the new tests.
- Frozen values, verbatim from `experiments/zone-noise/ref_results.json` (sha256 `094e5e4d1217afbbe7ef323a4a3404aed10f452170425c2116ac909b166e889a`), direction 1, cell D43: `b_ref = 0.24845199749997662`, `s_star = 1.0`, `cut = 3.3306364207858916` (k = 3 rows, m_fit = 61).
- Measured coverage range: `n_gb` of D43 at 30x is 323 to 438 in the 147 plain samples (`RF/run/s2a/gb_s2a.tsv`, gene-blind). Minimum voter share 0.88. Depth target 30.
- Cells, 0-based rows of `cyrius-rs/data/CYP2D6_SNP_38.txt`: A = 3..=8, B = 9..=39, C = 40..=73, D43 = 74..=116, A1 = 3..=6, A2 = 7..=8, E = 83..=96.
- Hash: FNV-1a 64 (offset `0xcbf29ce484222325`, prime `0x100000001b3`). Keep a name iff `(h >> 32) as f64 / 2^32 < q`, with `q = min(1, 30 / D)`.
- Vote: a = sites of the cell whose CYP2D6 set holds the name, b = the same for CYP2D7. CYP2D6 voter if a > b, CYP2D7 voter if b > a, dropped if a == b. The thinning is decided per name before the vote.
- `D` = median over the 50 `norm` rows of `cyrius-rs/data/CYP2D6_region_38.bed` of (summed per-base depth / row length), counted like `samtools bedcov -g 0x200 -G 0x800`. That count keeps QC-fail reads and drops unmapped, secondary, supplementary and duplicate reads; deletions and reference skips inside a read count, as in bedcov's default.
- Gene-blind site names, like `gene_blind.site_names`: at each site, at both loci, the pileup column exactly at the position. Records drop secondary, supplementary, duplicate and unmapped reads. Entries drop deletions, reference skips and a missing query position. There is no base-quality and no MAPQ filter.
- Commit messages end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
- Every number written into a commit message or report comes from a command that was run.

## File structure

| File | Responsibility |
|---|---|
| `cyrius-rs/data/evidence_frozen_d43.json` (create) | the frozen constants and their source fingerprint |
| `cyrius-rs/src/caller/evidence.rs` (create) | pure parts plus the BAM layer, with unit tests |
| `cyrius-rs/src/caller/mod.rs` (modify) | `pub mod evidence;` |
| `cyrius-rs/src/data.rs` (modify) | embed `evidence_frozen_d43.json` the way `SNP_FILE` is embedded |
| `cyrius-rs/src/types.rs` (modify) | `FeatureFlags.evidence_table: bool` |
| `cyrius-rs/src/main.rs` (modify) | flag, call, `Evidence` key |
| `cyrius-rs/examples/evidence_numbers.rs` (create) | prints D, q, per-cell k and n, n_gb and site coverage for one BAM |
| `experiments/evidence-table/tests/conftest.py`, `test_equivalence.py`, `test_block.py` (create) | Rust numbers against the experiment's Python, and the block through the binary on made-up BAMs |
| `experiments/evidence-table/contract.py` (create) | Task 6: benchmark without the flag against the `5671615` build |

---

### Task 1: Frozen constants file and the pure core

**Files:** create `cyrius-rs/data/evidence_frozen_d43.json` and `cyrius-rs/src/caller/evidence.rs`; modify `cyrius-rs/src/caller/mod.rs` and `cyrius-rs/src/data.rs`.

**Interfaces (Produces):**
```rust
pub const CELLS: &[(&str, std::ops::RangeInclusive<usize>)];   // ("A",3..=8),("B",9..=39),("C",40..=73),("D43",74..=116),("A1",3..=6),("A2",7..=8),("E",83..=96)
pub fn fnv1a64(data: &[u8]) -> u64;
pub fn keep(name: &str, q: f64) -> bool;
pub fn thinning_q(depth: f64) -> Result<f64, String>;            // Err unless depth finite and > 0
pub fn cell_votes(d6: &[HashSet<String>], d7: &[HashSet<String>], sites: RangeInclusive<usize>, q: f64) -> (usize, usize); // (k, n)
pub fn z_score(k: usize, n: usize) -> Option<f64>;                // None if n == 0
pub struct Frozen { pub source_sha256: String, pub b_ref: f64, pub s_star: f64, pub cut: f64, pub n_gb_min: usize, pub n_gb_max: usize, pub voter_share_min: f64, pub depth_target: f64 }
pub fn frozen() -> Frozen;                                         // parsed from the embedded file
pub fn judged_rule(k: usize, n: usize, f: &Frozen) -> (f64, bool); // (z', does_not_fit)
```

- [ ] **Step 1: Write the data file.**
```json
{"source": "experiments/zone-noise/ref_results.json", "source_sha256": "094e5e4d1217afbbe7ef323a4a3404aed10f452170425c2116ac909b166e889a",
 "result_commit": "8ce9c13", "cell": "D43", "direction": "1", "b_ref": 0.24845199749997662, "s_star": 1.0,
 "cut": 3.3306364207858916, "cut_k_rows": 3, "m_fit": 61, "n_gb_min": 323, "n_gb_max": 438,
 "voter_share_min": 0.88, "depth_target": 30.0}
```
- [ ] **Step 2: Write the failing unit tests** in `evidence.rs` (`#[cfg(test)]`):
  - `fnv1a64(b"") == 0xcbf29ce484222325`, `fnv1a64(b"a") == 0xaf63dc4c8601ec8c`, `fnv1a64(b"foobar") == 0x85944171f73967e8`;
  - `keep(x, 1.0)` is true for 1,000 names; `keep` is monotone in q (a name kept at 0.5 is kept at 0.73); `keep` uses the high 32 bits (a test name whose low 32 bits are below `0.5*2^32` and high bits above it is dropped at q = 0.5; find one by search in the test);
  - `thinning_q(60.0) == 0.5`, `thinning_q(20.0) == 1.0`, `thinning_q(0.0)` and `thinning_q(f64::NAN)` are `Err`;
  - `cell_votes`: a hand table over sites 3..=8 with names `x` (D6 at 2 sites, D7 at 1: D6 voter), `y` (1 and 1: dropped), `z` (D7 only: D7 voter) gives (1, 2);
  - `CELLS` ranges as above, with sizes 6, 31, 34, 43, 4, 2, 14;
  - `frozen()` values equal Step 1 bit for bit (`to_bits`);
  - `judged_rule(k=200, n=400)`: z = 0, z' = -0.24845199749997662, fits. `judged_rule` with z' exactly at the cut fits (`>` not `>=`): choose k, n in the test by search so that |z'| is within 1e-6 above the cut, and assert does_not_fit.
- [ ] **Step 3:** `cargo test --release evidence` must fail (module missing).
- [ ] **Step 4: Implement.** Copy the formulas from the Global Constraints. `frozen()` parses the embedded file with `serde_json` and panics with the file name on a bad file (it is compiled in, so a test catches it).
- [ ] **Step 5:** run `cargo test --release evidence` (all pass) and `cargo test --release` (262 + new, 0 failed).
- [ ] **Step 6: Commit** `feat(evidence): frozen D43 constants and the pure core (hash, thinning, cells, vote, judged rule)`.

### Task 2: BAM layer and the numbers program

**Files:** modify `cyrius-rs/src/caller/evidence.rs`; create `cyrius-rs/examples/evidence_numbers.rs`, `experiments/evidence-table/tests/conftest.py` and `experiments/evidence-table/tests/test_equivalence.py`.

**Interfaces (Produces):**
```rust
pub struct Numbers { pub depth: f64, pub q: f64, pub cells: Vec<CellNumbers>, pub sites_without_reads_d43: usize }
pub struct CellNumbers { pub cell: &'static str, pub k: usize, pub n: usize, pub n_gb: usize }
pub fn control_depth(reader: &mut bam::IndexedReader, bed_text: &str, contig_of: impl Fn(&str) -> Option<String>) -> Result<f64, String>;
pub fn allele_name_sets(reader: &mut bam::IndexedReader, db: &SnpLookup) -> Result<(Vec<HashSet<String>>, Vec<HashSet<String>>), String>; // same calls as get_supporting_reads
pub fn site_names(reader: &mut bam::IndexedReader, db: &SnpLookup) -> Result<Vec<HashSet<String>>, String>;               // gene-blind
pub fn numbers(bam_path: &str, reference: Option<&str>, index: Option<&str>, db: &SnpLookup) -> Result<(Numbers, Vec<HashSet<String>>, Vec<HashSet<String>>), String>;
```
`n_gb` of a cell = the number of distinct names in the union of `site_names` over the cell's sites that pass `keep(name, q)`.

The example program prints one JSON object: `{"depth", "q", "cells": {cell: {"k", "n", "n_gb"}}, "sites_without_reads_d43", "d6_sizes": [117], "d7_sizes": [117]}`.

- [ ] **Step 1: Write the failing Python tests** in `test_equivalence.py`. `conftest.py` puts `experiments/zone-noise` and its `tests/` on `sys.path`, builds the examples `evidence_numbers` and `noise_madeup` with `cargo build --release`, and fails rather than skips on a build failure.
  - **E1, numbers against the experiment:** write 6 made-up samples with `madeup_cohort.write_sample` (seeds 20261201-20261206; depths 25, 33, 40, 55, 64 and the `window_depths` list of `test_control_depth`). For each, assert:
    - Rust `depth` equals `gene_blind.control_depth` within 1e-9;
    - Rust `q` equals `gene_blind.thinning_q`;
    - for every cell, `n_gb` equals `len({x for i in sites for x in gene_blind.site_names(bam, SITE)[i] if analysis.keep(x, q)})`;
    - (k, n) equal `analysis.count_cell(d6, d7, sites, q)`, where d6 and d7 come from running `noise_counts` on the same BAM and reading it with `analysis.load_names`.
    Print the number of samples and cells compared.
  - **E2, the M1 data:** on `noise_madeup`'s `madeup.bam` at q = 1, `d6_sizes` and `d7_sizes` equal the set sizes of `noise_counts`' output. Print the count of 117 sites compared.
  - **Mutants (each must fail E1 for the stated reason; apply them by editing a copy in the test with `monkeypatch` of the binary path, or as documented one-off edits recorded in the task report):**
    - tie counted as D6;
    - low hash bits;
    - QC-fail reads dropped from the depth;
    - supplementary reads kept in `site_names`.
- [ ] **Step 2:** run `python3 -m pytest experiments/evidence-table/tests/test_equivalence.py -q`. It must fail (the program is missing).
- [ ] **Step 3: Implement.**
  - `allele_name_sets` calls `get_reads_by_region` twice and `merge_reads`, exactly as `get_supporting_reads`, with no other change.
  - `site_names` uses `IndexedReader::fetch` and `pileup` at `pos - 1`, takes the column whose `pos() == pos - 1`, and applies the filters of the Global Constraints.
  - `control_depth` reads the `norm` rows from `data::REGION_BED` (the embedded `CYP2D6_region_38.bed`). It names the contig from the header (`chr` prefix or not) and walks CIGAR ops M/=/X/D/N, clipped to the row.
- [ ] **Step 4:** run the Python tests: E1, E2 and the mutants pass, with the printed counts pasted into the task report. Run `cargo test --release`.
- [ ] **Step 5: Commit** `feat(evidence): name sets, gene-blind site names and control depth; numbers equal the zone-noise code on made-up BAMs`.

### Task 3: Predicate, coverage conditions and rows

**Files:** modify `cyrius-rs/src/caller/evidence.rs`.

**Interfaces (Produces):**
```rust
pub struct CallView<'a> { pub total_cn: Option<u32>, pub cnv_group: Option<&'a str>, pub spacer_cn: Option<u32>, pub cnv_consensus: Option<&'a str>, pub exon9_cn: Option<u32>, pub genotype: Option<&'a str>, pub total_cn_raw: Option<f64> }
pub fn plain_call(c: &CallView) -> Result<(), Vec<&'static str>>;   // Err lists failed conditions by name
pub fn coverage(numbers: &Numbers, f: &Frozen) -> Result<(), Vec<String>>;
pub fn exon9_margin(d6: &[HashSet<String>], d7: &[HashSet<String>], total_cn: Option<u32>) -> serde_json::Value; // per-site and average call_reg1_cn results, cut-offs 0.88 / 0.70
pub fn block(c: &CallView, numbers: &Numbers, d6: &[HashSet<String>], d7: &[HashSet<String>], f: &Frozen) -> serde_json::Value;
```
- `plain_call` checks:
  - `Total_CN` = 4; `CNV_group` = `cn2`; `Spacer_CN` = 2;
  - `CNV_consensus`, parsed from the string format `rep,a,b,c,d` (`main.rs` `consensus_str`), has a, b, c, d all present and equal to 2 (`None` counts as missing);
  - `Exon9_CN` is null or 2; `Genotype` is not null.
  Condition names: `total_cn`, `cnv_group`, `spacer_cn`, `consensus_missing`, `consensus_not_2`, `exon9_cn`, `genotype`.
- `coverage` checks:
  - `depth >= 30`;
  - `sites_without_reads_d43 == 0`;
  - `n_gb_min <= n_gb(D43) <= n_gb_max`;
  - `n(D43) / n_gb(D43) >= 0.88`.
  Each failure is named with its value.
- `block` returns `{"status", "top_line", "judged_rows", "rows": [...]}`.
  - Rows are in the spec's order, each with `name`, `sites`, `measured`, `predicted`, `status`, `judged` and `reason`.
  - For a plain call, `predicted` is 0.5 for every zone row, A1, A2 and E, and 2 for the spacer row. Otherwise it is null, with the K0 reason.
  - D43 is `judged: true` only if `plain_call` and `coverage` both pass. Its status is then `fits` or `does_not_fit` by `judged_rule`.
  - Every other row is `judged: false`, with status `not_judged`; a measured value is still shown.
  - Block status: `not_judged` if no row is judged, else the D43 status.
  - The top line names the first row with status `does_not_fit`, or says "no judged row does not fit".
  - `exon9_margin` uses `call_reg1_cn(total_cn, |d6[i]|, |d7[i]|, 3.0)` for i = 7 and 8. It then uses `call_reg1_cn` on the rounded means, as `call_exon9gc` does, and reports the options and probabilities with the two cut-offs. It never decides anything.

- [ ] **Step 1: Write the failing Rust tests.**
  - The six spec cases (built from `CallView` plus hand-made `Numbers`). Each gives D43 `judged: false` and names its failed condition:
    - D = 29.9;
    - 20 of 43 sites without reads;
    - n_gb = 300;
    - `cn2` with spacer 3;
    - `Exon9_CN` 1;
    - `intron1_upstream` = None.
  - One plain case with k = 200, n = 400, n_gb = 400: judged, `fits`.
  - One plain case with k = 260, n = 400, n_gb = 400 (z = 6.0): judged, `does_not_fit`, and the top line names `D43`.
  - A non-plain call (`cn3`): every `predicted` is null, with the K0 reason.
  - `exon9_margin` on counts (60, 30) and (58, 31) with total 4 returns the same per-site options and probabilities as `call_reg1_cn` called directly.
- [ ] **Step 2:** `cargo test --release evidence` must fail.
- [ ] **Step 3: Implement.**
- [ ] **Step 4:** `cargo test --release` passes.
- [ ] **Step 5: Commit** `feat(evidence): plain-call predicate, coverage conditions and the rows; D43 judged only inside the measured range`.

### Task 4: The flag and the JSON key

**Files:** modify `cyrius-rs/src/types.rs`, `cyrius-rs/src/main.rs`; create `experiments/evidence-table/tests/test_block.py`.

- [ ] **Step 1: Write the failing tests.**
  - Rust, in the `main.rs` tests: `--evidence-table` parses, `feature_flags` sets it, and `feature_flags_json` includes `evidence_table`.
  - Python, `test_block.py`, on 3 made-up BAMs from `madeup_cohort.write_sample`: run the release binary `cyrius-rs` twice per BAM (`-i <bam> -o <dir> --id <sample> --strand-bias-all --fuzzy-match --changepoint-hybrid --het-check`), without and with `--evidence-table`, into separate output dirs. Assert:
    - (a) the JSON without the flag and the JSON with it are equal after removing `Evidence` and `Flags.evidence_table`;
    - (b) with the flag, `Evidence` exists and every row has the 7 keys;
    - (c) the TSV files are byte-identical.
    The made-up samples may well no-call. The test then asserts that `Evidence` is still present and every row is `judged: false`.
- [ ] **Step 2:** both must fail.
- [ ] **Step 3: Implement.**
  - Add `#[arg(long = "evidence-table", help = "Add an Evidence block to the JSON: measured against predicted per zone; only the upstream zone is judged, on plain 4-copy calls (output only; changes no call)")]`.
  - Add the `FeatureFlags` field and the `feature_flags` line.
  - After `d6_star_caller` returns (`main.rs` near the `let mut cyp2d6_call = d6_star_caller(` call), when the flag is on, compute `evidence::numbers` and `evidence::block` from a `CallView` of `cyp2d6_call`.
  - Insert the result as `"Evidence"` into `call_json`. Any `Err` becomes `{"status": "error", "error": "<message>"}`.
  - The call itself is never touched.
- [ ] **Step 4:** run `cargo test --release` and the Python tests.
- [ ] **Step 5: Commit** `feat(evidence): --evidence-table flag adds the Evidence block; output without the flag unchanged`.

### Task 5: Mutation check of the gates

**Files:** none committed except the task report in `experiments/evidence-table/MUTANTS.md` (create).

- [ ] **Step 1:** in a throwaway worktree (`git -C /home/parlar_ai/dev/cyrius-rs worktree add --detach <scratch>/mut <HEAD>`), apply each mutant alone, run the named tests, and record red or green with the failing test's name. The mutants:
  1. cut 3.33 to 2.79;
  2. `>` to `>=` in the judged rule;
  3. predicate without the spacer check;
  4. coverage without the site check;
  5. coverage without the voter-share check;
  6. D6 and D7 sets swapped in `numbers`;
  7. tie counted as D6;
  8. low hash bits;
  9. depth with QC-fail dropped;
  10. block with D43 judged on any `cn2` call.
- [ ] **Step 2:** every mutant must be caught by a test that fails for the stated reason, not by a crash. A mutant not caught gets a new test (red before, green after) in its own `test:` commit.
- [ ] **Step 3:** remove the throwaway worktree, then commit `MUTANTS.md` with the table of results.

### Task 6: Contract on the benchmark, without the flag

**Files:** create `experiments/evidence-table/contract.py`.

- [ ] **Step 1:** build the baseline from `5671615` in a throwaway worktree, and build HEAD.
- [ ] **Step 2:** `contract.py BASE_BIN HEAD_BIN OUT_DIR` runs both binaries **without** `--evidence-table` on every BAM in `/home/parlar_ai/dev/cyrius-rs/benchmark/` (read only; the worktree has no `benchmark/`), as `run_benchmark.sh` calls them (`-i <bam> -o <dir> --id <sample>`) with the recommended flags `--strand-bias-all --fuzzy-match --changepoint-hybrid --het-check`, into separate dirs under `OUT_DIR`. It then compares:
  - TSV byte for byte;
  - JSON key by key, allowing only `Tool_commit` to differ and `Flags.evidence_table` to be present and false in HEAD.
  It prints the number of samples compared and the differences. It never passes `--evidence-table`, and it asserts that in its own argument list before running.
- [ ] **Step 3:** run it. It must report 0 differences over all benchmark BAMs, stating how many. Paste the output into the commit message.
- [ ] **Step 4: Commit** `test(evidence): output without the flag equals the 5671615 build on N benchmark BAMs`.

### Task 7: Final review

- [ ] A fresh reviewer on the most capable model reads the whole branch diff against the spec and this plan.
- [ ] Fix Critical and Important findings, re-run the full suite, and record the counts.
- [ ] Stop. No merge, no push. The benchmark test that may let D43 remove PASS is a separate locked plan.
