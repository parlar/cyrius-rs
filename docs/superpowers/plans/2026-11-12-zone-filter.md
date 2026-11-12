# Zone Filter Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** With the opt-in flag `--zone-filter`, a PASS call whose judged upstream row (`zone_D43`) says
`does_not_fit` gets Filter `Upstream_zone_misfit`; nothing else changes.

**Architecture:** There is one pure rule function in `caller/evidence.rs`. `main.rs` computes the Evidence block
once, before the confidence score, whenever either flag is on. With `--zone-filter` it applies the rule after the
two existing Filter guards, so Confidence follows. A contract script compares whole outputs against the `6a1400e`
build.

**Tech Stack:** Rust (cyrius-rs crate, serde_json, clap), Python 3 + pytest for the contract.

Spec: `docs/superpowers/specs/2026-11-12-zone-filter-design.md` (commit `83eac3b`).

## Global Constraints

- Worktree `/home/parlar_ai/dev/cyrius-rs-zone-filter`, branch `feat/zone-filter`. Use `git -C <worktree>` and
  check `git branch --show-current` = `feat/zone-filter` before every commit. Commit trailer:
  `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. Never merge or push.
- Another session works in `/home/parlar_ai/dev/cyrius-rs`: do not touch it. Do not touch tmux session `spike-race`.
- **No peeking:** never run `--evidence-table`, `--zone-filter` or `evidence_numbers` on any benchmark BAM except
  the 65 spent samples (the 64 in `experiments/d43-pass/q_samples.tsv` plus HG00423). Never run them on anything
  under `/home/parlar_ai/cyrius-research/`. Made-up BAMs are fine.
- No new dependencies. No change to the judged rule, frozen constants, coverage conditions or any other row.
- Label text exactly `Upstream_zone_misfit`. The rule fires only when the Filter is exactly `PASS`.
- The baseline is the build of master `6a1400e`.
- TDD: each test is shown RED before its code.

---

### Task 1: The rule (pure function)

**Files:**
- Modify: `cyrius-rs/src/caller/evidence.rs` (add after `block`, tests in its `mod tests`)

**Interfaces:**
- Produces: `pub const ZONE_FILTER_LABEL: &str = "Upstream_zone_misfit";` and
  `pub fn zone_filter(filter: Option<String>, evidence: &serde_json::Value) -> Option<String>`

- [ ] **Step 1: Write the failing tests** (in `evidence.rs` `mod tests`)

```rust
fn ev_with_d43(judged: bool, status: &str) -> serde_json::Value {
    serde_json::json!({"status": status, "top_line": "", "judged_rows": if judged {1} else {0},
        "rows": [{"name": "zone_D43", "sites": "74-116", "measured": {"k": 1, "n": 2, "n_gb": 2, "d6_share": 0.5},
                  "predicted": 0.5, "status": status, "judged": judged, "reason": ""}]})
}
fn pass() -> Option<String> { Some("PASS".to_string()) }

#[test]
fn zone_filter_fires_only_on_pass_judged_misfit() {
    assert_eq!(zone_filter(pass(), &ev_with_d43(true, "does_not_fit")).as_deref(), Some(ZONE_FILTER_LABEL));
    assert_eq!(zone_filter(pass(), &ev_with_d43(true, "fits")), pass());
    assert_eq!(zone_filter(pass(), &ev_with_d43(false, "not_judged")), pass());
    // not judged even if a status string says does_not_fit: judged is the gate
    assert_eq!(zone_filter(pass(), &ev_with_d43(false, "does_not_fit")), pass());
}

#[test]
fn zone_filter_leaves_other_filters_and_broken_blocks() {
    let fuzzy = Some("Fuzzy_match".to_string());
    assert_eq!(zone_filter(fuzzy.clone(), &ev_with_d43(true, "does_not_fit")), fuzzy);
    assert_eq!(zone_filter(None, &ev_with_d43(true, "does_not_fit")), None);
    let err = serde_json::json!({"status": "error", "error": "cannot open x"});
    assert_eq!(zone_filter(pass(), &err), pass());
    let no_row = serde_json::json!({"status": "not_judged", "rows": [{"name": "zone_A", "judged": true, "status": "does_not_fit"}]});
    assert_eq!(zone_filter(pass(), &no_row), pass());
    assert_eq!(ZONE_FILTER_LABEL, "Upstream_zone_misfit");
}
```

- [ ] **Step 2: Run, expect FAIL (does not compile: `zone_filter` not found)**

Run: `cd /home/parlar_ai/dev/cyrius-rs-zone-filter/cyrius-rs && cargo test --release --lib zone_filter`

- [ ] **Step 3: Implement**

```rust
/// Filter label of a PASS call whose judged upstream row does not fit (spec 2026-11-12-zone-filter-design.md).
pub const ZONE_FILTER_LABEL: &str = "Upstream_zone_misfit";

/// The zone filter rule: `PASS` becomes [`ZONE_FILTER_LABEL`] iff the Evidence row `zone_D43` has
/// `judged: true` and `status: "does_not_fit"`. Every other Filter, a not-judged or fitting row, a missing row
/// and an `error` block leave the Filter unchanged.
pub fn zone_filter(filter: Option<String>, evidence: &serde_json::Value) -> Option<String> {
    if filter.as_deref() != Some("PASS") {
        return filter;
    }
    let row = evidence
        .get("rows")
        .and_then(serde_json::Value::as_array)
        .and_then(|rows| rows.iter().find(|r| r.get("name").and_then(serde_json::Value::as_str) == Some("zone_D43")));
    match row {
        Some(r)
            if r.get("judged") == Some(&serde_json::Value::Bool(true))
                && r.get("status").and_then(serde_json::Value::as_str) == Some("does_not_fit") =>
        {
            Some(ZONE_FILTER_LABEL.to_string())
        }
        _ => filter,
    }
}
```

- [ ] **Step 4: Run, expect PASS** (same command as Step 2; 2 passed)
- [ ] **Step 5: Mutation check** (revert each one after): (a) drop the `judged` condition; (b) drop the `status`
  condition; (c) accept any Filter, not only PASS; (d) look up the row by index 0 instead of by name. Each must make
  a test fail. Write the four results into the commit message body.
- [ ] **Step 6: Commit** `feat(evidence): zone_filter rule — PASS + judged upstream misfit → Upstream_zone_misfit`

### Task 2: The flag and the wiring in `main.rs`

**Files:**
- Modify: `cyrius-rs/src/types.rs:298` (add `pub zone_filter: bool,` after `evidence_table`)
- Modify: `cyrius-rs/src/main.rs`:
  - the Cli struct, after `evidence_table` (~157);
  - `feature_flags` (~178);
  - the region from the multimapper guard to the confidence score (~1329-1358);
  - the Evidence insert (~1467);
  - tests near `evidence_table_flag_parses_and_is_reported` (~1682).
- Modify: `cyrius-rs/src/caller/match_star_allele.rs:1165,1207` (add `zone_filter: false` to both literals)
- Modify: `cyrius-rs/tests/output_provenance.rs` (~89: add `"zone_filter"` to `FLAG_NAMES`, 14 → 15)

**Interfaces:**
- Consumes: `evidence::zone_filter`, `evidence::ZONE_FILTER_LABEL` (Task 1); `evidence_json` (main.rs:204).
- Produces: `FeatureFlags.zone_filter: bool`; in main.rs
  `fn apply_zone_filter(call: &mut D6Call, evidence: &serde_json::Value, sample_id: &str) -> bool` (true iff the
  Filter changed).

- [ ] **Step 1: Failing tests** in `main.rs` `mod tests`:

```rust
#[test]
fn zone_filter_flag_parses_and_is_reported() {
    assert!(!feature_flags(&parse(&[]).unwrap()).zone_filter);
    let cli = parse(&["--zone-filter"]).unwrap();
    assert!(feature_flags(&cli).zone_filter);
    assert!(!feature_flags(&cli).evidence_table, "--zone-filter does not set the display flag");
    let j = feature_flags_json(&feature_flags(&cli));
    assert_eq!(j["zone_filter"], serde_json::json!(true));
}

#[test]
fn apply_zone_filter_changes_filter_and_confidence_follows() {
    // Build a call the way `call_view_takes_each_field_from_its_own_call_field` (main.rs ~1693) does;
    // D6Call has no Default. Set its filter to PASS.
    let mut call = /* that test's call constructor */;
    call.filter = Some("PASS".to_string());
    let ev = serde_json::json!({"rows": [{"name": "zone_D43", "judged": true, "status": "does_not_fit",
        "measured": {"k": 100, "n": 400, "n_gb": 400, "d6_share": 0.25, "z_prime": -10.2}}]});
    let before = confidence_of(&call);   // helper: compute_confidence with a full ConfidenceInput built from the
                                         // call exactly as main builds it (main.rs ~1344-1357); returns .score
    assert!(apply_zone_filter(&mut call, &ev, "S1"));
    assert_eq!(call.filter.as_deref(), Some("Upstream_zone_misfit"));
    assert!(confidence_of(&call) < before, "the confidence score must drop");
    // fits: nothing changes
    call.filter = Some("PASS".to_string());
    let fits = serde_json::json!({"rows": [{"name": "zone_D43", "judged": true, "status": "fits", "measured": {}}]});
    assert!(!apply_zone_filter(&mut call, &fits, "S1"));
    assert_eq!(call.filter.as_deref(), Some("PASS"));
}
```

  Make `confidence_of` real: move main's `ConfidenceInput` construction (main.rs ~1344-1357) into
  `fn confidence_for(call: &D6Call, star_combinations: &…) -> Confidence` that `main` itself then calls. The test uses
  the same function, so test and main cannot drift. This is a pure move; no value changes (Task 3's `noflag`
  contract proves that).
  `score_match` is private and `D6Call` has no `Default`. Do not add either. Use the existing test's call
  constructor and `compute_confidence` (public). If the score does not drop for that call, pick call fields under
  which PASS scores higher than another Filter (see `score_match`, confidence.rs:159-184), and say which ones.

- [ ] **Step 2: Run, expect FAIL** (no `--zone-filter`, no `apply_zone_filter`):
  `cargo test --release --bin cyrius-rs zone_filter`
- [ ] **Step 3: Implement**
  - Cli: `#[arg(long = "zone-filter", help = "Opt-in: compute the Evidence block and replace Filter PASS with Upstream_zone_misfit when the judged upstream zone does not fit (genotype unchanged)")] zone_filter: bool,`
  - `feature_flags`: `zone_filter: cli.zone_filter,`; types.rs field; the two test literals; `FLAG_NAMES`.
  - `apply_zone_filter`:

```rust
/// Apply the zone filter rule to the call's Filter; log one warning when it fires. True iff the Filter changed.
fn apply_zone_filter(call: &mut D6Call, evidence: &serde_json::Value, sample_id: &str) -> bool {
    let new = cyrius_rs::caller::evidence::zone_filter(call.filter.clone(), evidence);
    if new == call.filter {
        return false;
    }
    let m = evidence["rows"].as_array()
        .and_then(|rows| rows.iter().find(|r| r["name"] == "zone_D43"))
        .map(|r| r["measured"].clone())
        .unwrap_or(serde_json::Value::Null);
    log::warn!(
        "Sample {}: the judged upstream zone (sites 74-116) does not fit the call (CYP2D6 share {}, n {}, z' {}); Filter PASS -> {}",
        sample_id, m["d6_share"], m["n"], m["z_prime"], cyrius_rs::caller::evidence::ZONE_FILTER_LABEL
    );
    call.filter = new;
    true
}
```

  - In `main`, right after the multimapper guard block ends (`cyp2d6_call.filter = guarded_filter; }`) and before
    `// Compute confidence score`:

```rust
    // Evidence block: computed once, from the final call, whenever either flag asks for it; the zone filter reads
    // the same block that is printed (spec 2026-11-12-zone-filter-design.md).
    let evidence = (features.evidence_table || features.zone_filter).then(|| {
        let sorted = cyp2d6_call.genotype.as_deref().map(phenotype::sort_diplotypes);
        evidence_json(&cyp2d6_call, sorted.as_deref(), &bam_name, cli.reference.as_deref(),
                      index_name.as_deref(), &call_parameters.snp_db)
    });
    if features.zone_filter {
        if let Some(ev) = &evidence {
            apply_zone_filter(&mut cyp2d6_call, ev, &sample_id);
        }
    }
```

  - Replace the block at ~1467 (`if features.evidence_table { let evidence = evidence_json(...); ... }`) with:

```rust
    if let Some(ev) = evidence {
        call_json
            .as_object_mut()
            .expect("call_json is a JSON object")
            .insert("Evidence".to_string(), ev);
    }
```

  Check that `phenotype` is in scope there (it is used at ~1370) and that nothing between the new spot and ~1370
  changes `cyp2d6_call.genotype`. If something does, stop and report: the block would then be computed from a
  different genotype than before.

- [ ] **Step 4: Run, expect PASS:** `cargo test --release` (whole crate). Expect the previous count plus the new
  tests, with 0 failed. Report the before and after counts.
- [ ] **Step 5: Mutation checks** (revert each): (a) the rule placed after the confidence score; (b) the
  `features.zone_filter` check removed (rule runs with `--evidence-table` alone); (c) Evidence inserted only when
  `evidence_table` (not with `--zone-filter` alone). Say for each which test goes red. If one stays green, add a
  test that catches it (for (a), a test that reads the order through a seam is fine; for (c), a parse/flag test plus
  Task 3's contract). Write the results into the report.
- [ ] **Step 6: Commit** `feat: --zone-filter — judged upstream misfit replaces PASS with Upstream_zone_misfit (opt-in)`

### Task 3: Whole-output contract

**Files:**
- Create: `experiments/zone-filter/contract.py`, `experiments/zone-filter/tests/test_contract.py`,
  `experiments/zone-filter/RESULT.md`

**Interfaces:**
- Consumes: the release binaries of `6a1400e` (base, built in a throwaway worktree under the scratchpad
  `/tmp/claude-1066/-home-parlar-ai-dev-cyrius-rs/b2ebb398-d73c-4f9f-8aa6-379fd1929e31/scratchpad/zf-base`, removed
  after) and of HEAD; `experiments/d43-pass/q_samples.tsv`.

`contract.py MODE BASE_BIN HEAD_BIN OUT_DIR`, three modes, each printing `OK: 0 differences` or `FAIL` plus every
difference:

| Mode | Runs | Samples | Allowed differences |
|---|---|---|---|
| `noflag` | base vs head, both without either flag | all 117 BAMs | `Tool_commit`; head-only `Flags.zone_filter` = false |
| `table` | base vs head, both `--evidence-table` | the 65 spent | `Tool_commit`; head-only `Flags.zone_filter` = false |
| `filter` | head `--evidence-table` vs head `--zone-filter` | the 65 spent | `Flags.evidence_table` (true vs false) and `Flags.zone_filter` (false vs true); and on a sample where `zone_filter(PASS-side Filter, its Evidence)` fires: `Filter`, `Confidence`, `Confidence_label`, TSV `Filter` and `Confidence`. It prints the number of samples where the rule fired. |

Base `Tool_commit` must start with `6a1400e`. All runs use `--strand-bias-all --fuzzy-match --changepoint-hybrid
--het-check`. **Scope guard:** before running, the script refuses any run with `--evidence-table` or
`--zone-filter` on a sample not in the spent set. This is a function, tested.

- [ ] **Step 1: Failing tests** (made-up records only):
  - `clean` accepts and rejects base commits;
  - the allowed-difference logic of each mode: a record pair with an extra difference is caught, and a firing
    sample's Filter change is allowed only when the rule fires;
  - the scope guard refuses `NA12873` with a flag and accepts it without one.
- [ ] **Step 2: Run, expect FAIL; implement; run, expect PASS.**
- [ ] **Step 3: Real runs** (build the base in the throwaway worktree first):

```
python3 experiments/zone-filter/contract.py noflag <base> <head> <out>/noflag
python3 experiments/zone-filter/contract.py table  <base> <head> <out>/table
python3 experiments/zone-filter/contract.py filter <head> <head> <out>/filter
```

  Expected (spec contract 1-3): `OK: 0 differences` in all three, with 117, 65 and 65 samples compared, and in
  `filter` "rule fired: 0" (the D43 test measured A = 0 on these 65).
- [ ] **Step 4: `RESULT.md`:** the three commands and their output, the counts, and the mutation results of Tasks 1
  and 2.
- [ ] **Step 5:** `pytest experiments/zone-filter/tests experiments/evidence-table/tests experiments/d43-pass/tests -q`
  is all green. Remove the throwaway worktree (`git worktree remove`), then commit
  `test(zone-filter): whole-output contract — no flag 117/117, table 65/65, filter 65/65 with 0 fires`. Use the
  measured numbers; if any differ from this expectation, report it and do not commit.
