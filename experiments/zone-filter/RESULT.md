# Zone filter: whole-output contract

Base: release build of master 6a1400e (throwaway worktree). Head: release build of this branch at d5b64ff plus the
Task 3 test files. All runs use --strand-bias-all --fuzzy-match --changepoint-hybrid --het-check, 8 parallel jobs.
Scope: --evidence-table / --zone-filter ran only on the 65 spent samples (q_samples.tsv + HG00423); the guard in
contract.py refuses anything else and is tested.

## Commands and output (verbatim)

```
python3 experiments/zone-filter/contract.py noflag <base> <head> <out>/noflag
mode: noflag
BAMs considered: 117
samples compared: 117
samples with differences: 0
OK: 0 differences

python3 experiments/zone-filter/contract.py table <base> <head> <out>/table
mode: table
BAMs considered: 65
samples compared: 65
samples with differences: 0
OK: 0 differences

python3 experiments/zone-filter/contract.py filter <head> <head> <out>/filter
mode: filter
BAMs considered: 65
samples compared: 65
rule fired: 0
samples with differences: 0
OK: 0 differences
```

Counts: noflag 117/117 compared, table 65/65, filter 65/65; 0 differences in all three; the rule fired on 0 of 65
(the D43 test measured A = 0 on these samples). Because the rule never fires on real data, the firing branch of
the contract is exercised only by the made-up-record tests in tests/test_contract.py, and the firing path of
`main` only by the Rust unit tests of `filter_then_confidence` plus the source-level pin
`main_goes_through_the_filter_then_confidence_seam` (tests/output_provenance.rs).

## Mutation results of Tasks 1-2 (from the task reports)

Task 1 (zone_filter, evidence.rs), each reverted:
- drop the judged condition: zone_filter_fires_only_on_pass_judged_misfit red
- drop the status condition: zone_filter_fires_only_on_pass_judged_misfit red
- accept any Filter: zone_filter_leaves_other_filters_and_broken_blocks red
- row by index 0: zone_filter_leaves_other_filters_and_broken_blocks red

Task 2 (flag and wiring, main.rs):
- (a) rule after the confidence score: filter_then_confidence_scores_the_filtered_call_only_with_the_flag red
- (b) flag check removed: same test red
- (c1) wants_evidence = table only: evidence_is_wanted_when_either_flag_is_on red
- (c2) Evidence insert gated on evidence_table: unit tests stayed green; the integration test
  evidence_block_is_present_with_either_flag_and_absent_without was added and goes red.
- I1 (Task 3): main calling confidence_for directly stayed green; the source-level pin
  main_goes_through_the_filter_then_confidence_seam now goes red under that mutation (and is green on the real source).
