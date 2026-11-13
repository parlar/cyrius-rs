# Zone filter: whole-output contract

Base: release build of master 6a1400e (throwaway worktree, removed after). Head: release build of branch
`feat/zone-filter` at 11394af plus the working-tree changes of the commit that carries this file
(`finish_call` refactor; the commit hash is `git log -1 -- experiments/zone-filter/RESULT.md`). All runs use
--strand-bias-all --fuzzy-match --changepoint-hybrid --het-check, 8 parallel jobs, fresh output directories.
Scope: --evidence-table / --zone-filter ran only on the 65 spent samples (q_samples.tsv + HG00423) and on 3 made-up
BAMs the script wrote itself; the guard in contract.py refuses anything else and is tested. Nothing under
cyrius-research was read.

## Commands and output (verbatim)

```
### python3 experiments/zone-filter/contract.py noflag <base> <head> <out>/noflag --jobs 8
mode: noflag
BAMs considered: 117
samples compared: 117
samples with differences: 0
OK: 0 differences
exit 0
### python3 experiments/zone-filter/contract.py table <base> <head> <out>/table --jobs 8
mode: table
BAMs considered: 65
samples compared: 65
samples with differences: 0
OK: 0 differences
exit 0
### table made-up
mode: table (made-up BAMs)
BAMs considered: 3
samples compared: 3
samples with differences: 0
OK: 0 differences
exit 0
### filter
mode: filter
BAMs considered: 65
samples compared: 65
rule fired: 0
samples with differences: 0
OK: 0 differences
exit 0
```

Counts: noflag 117/117 compared, table 65/65, table (made-up) 3/3, filter 65/65; 0 differences in all four; the
rule fired on 0 of 65 (the D43 test measured A = 0 on these samples).

## What each layer proves

- `finish_call` (evidence -> zone rule -> confidence) is unit-tested in `cyrius-rs/src/main.rs` with injected
  Evidence blocks: no flag computes nothing; `--evidence-table` shows the block and keeps PASS; `--zone-filter`
  relabels a judged PASS misfit and the confidence follows the final Filter; fits, error and non-PASS blocks change
  nothing; both flags compute the block once.
- `main` is pinned to ONE `finish_call` call by a source check (`tests/output_provenance.rs`): the body of `fn main`
  is cut out, comments and string literals are stripped, and `finish_call(` must appear once, none of
  `confidence_for(`, `compute_confidence(`, `ConfidenceInput`, `apply_zone_filter(`, `zone_filter(` may appear, and
  `insert("Evidence"` appears once. A comment cannot satisfy it.
- The firing branch never fires on real data (0 of 65), and on made-up BAMs `main` gives no plain call; this is why
  the function is tested with injected blocks, and why the contract's firing branch is exercised only by made-up
  records in `tests/test_zone_contract.py`.
- The whole-output contract shows that without a flag, and with `--evidence-table`, the head output equals the
  base output (except Tool_commit and the head-only Flags.zone_filter = false), and that `--zone-filter` changes
  nothing else on the 65 spent samples.

## Mutation results

This task (each reverted):
- finish_call: evidence computed always -> finish_call_no_flags_computes_nothing_and_changes_nothing red;
  confidence before the rule -> finish_call_zone_filter_relabels_and_confidence_follows red; rule without the flag
  -> finish_call_evidence_table_only_shows_the_block_and_keeps_pass red.
- Pin on the real main.rs: (a) main calls confidence_for directly as well: red; (b) finish_call line commented out
  and an inline copy: red (0 finish_call calls); (c) `// finish_call(` plus the old inline code: red; (d) main
  recomputes the confidence after finish_call (compute_confidence, ConfidenceInput): red. The test
  the_pin_rejects_a_direct_call_a_comment_a_copy_and_a_recompute checks the same four on text.
- contract.py: skip TSV compare -> test_gap_non_firing_pair_differing_only_in_tsv_bytes_is_caught red; pop Evidence
  in clean -> test_gap_base_head_pair_differing_only_in_evidence_is_caught red; ignore leftover Flags ->
  test_gap_pair_differing_only_in_an_unrelated_flag_is_caught red; fires() with any row name ->
  test_gap_fires_reads_the_zone_d43_row_not_any_row red; JSON-Confidence-must-differ off, TSV-Confidence-column
  check off, fresh-dir check off, unknown-argument check off: each turns its own test red.

Earlier tasks, Task 1 (zone_filter, evidence.rs), each reverted:
- drop the judged condition: zone_filter_fires_only_on_pass_judged_misfit red
- drop the status condition: zone_filter_fires_only_on_pass_judged_misfit red
- accept any Filter: zone_filter_leaves_other_filters_and_broken_blocks red
- row by index 0: zone_filter_leaves_other_filters_and_broken_blocks red

Task 2 (flag and wiring, main.rs; these tests were replaced by the finish_call tests above):
- (a) rule after the confidence score: red; (b) flag check removed: red; (c1) wants_evidence = table only: red;
- (c2) Evidence insert gated on evidence_table: unit tests stayed green; the integration test
  evidence_block_is_present_with_either_flag_and_absent_without was added and goes red.
- I1 (Task 3): main calling confidence_for directly stayed green; the source-level pin went red under that mutation.
