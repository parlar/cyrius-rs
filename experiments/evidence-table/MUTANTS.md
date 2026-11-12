# Mutation check of the evidence gates (Task 5)

Base: `970ca9f`, throwaway worktree, each mutant applied alone and reverted with `git checkout -- .`.
Line numbers are those of the unmutated file at `970ca9f`. "Caught" means a test failed with an assertion naming the broken rule.

Commands:
- Rust: `cd cyrius-rs && cargo test --release caller::evidence`
- Python: `python3 -m pytest experiments/evidence-table/tests/test_equivalence.py -q -x`

| # | Mutant | Edit (file:line, old -> new) | Tests run | Caught | Failing test and assertion |
|---|---|---|---|---|---|
| 1 | cut 3.33 -> 2.79 | `cyrius-rs/data/evidence_frozen_d43.json:3` `"cut": "3.3306364207858916"` -> `"cut": "2.79"` | Rust | yes | `frozen_values`, `evidence.rs:811` `assert_eq!(f.cut.to_bits(), 3.3306364207858916f64.to_bits())` |
| 2 | `>` -> `>=` in judged rule | `evidence.rs:150` `zp.abs() > f.cut` -> `zp.abs() >= f.cut` | Rust | NO (32 passed) | none; new test added, see below |
| 3 | no spacer check | `evidence.rs:488-490` `if c.spacer_cn != Some(2) { bad.push("spacer_cn"); }` deleted | Rust | yes | `plain_call_lists_all_failures` `evidence.rs:1008` (`Err(["total_cn","genotype"])` vs `Err(["total_cn","spacer_cn","genotype"])`); `unjudged_spacer` via `assert_unjudged` `evidence.rs:943` `judged == false` |
| 4 | no site check | `evidence.rs:534-536` `if numbers.sites_without_reads_d43 != 0 {...}` deleted | Rust | yes | `unjudged_sites_without_reads`, `evidence.rs:943` `assert_eq!(d43(b)["judged"], false)` |
| 5 | no voter-share check | `evidence.rs:547` `if share < f.voter_share_min {` -> `if false && share < f.voter_share_min {` | Rust | yes | `coverage_voter_share_bound`, `evidence.rs:943` `judged == false` |
| 6 | D6 and D7 swapped in `numbers` | `evidence.rs:442` `cell_numbers(&d6, &d7, &gb, q)` -> `cell_numbers(&d7, &d6, &gb, q)` | Python equivalence | yes | `test_e1_numbers_equal_experiment`, `test_equivalence.py:138` `EQ1 A: (k, n) (57, 118) vs count_cell (61, 118)` |
| 7 | tie counted as D6 | `evidence.rs:83` `if ca > cb {` -> `if ca >= cb {` | Python equivalence | yes | same test, `test_equivalence.py:138` `EQ1 A: (k, n) (71, 128) vs count_cell (61, 118)` |
| 8 | low hash bits | `evidence.rs:46` `(fnv1a64(..) >> 32)` -> `(fnv1a64(..) & 0xffff_ffff)` | Python equivalence | yes | same test, `test_equivalence.py:137` `EQ2 A: n_gb 124 vs gene_blind 115` |
| 9 | depth with QC-fail dropped | `evidence.rs:162` `DEPTH_EXCLUDE = 0x4\|0x100\|0x400\|0x800` -> `... \|0x200 ...` | Python equivalence | yes | same test, `test_equivalence.py:130` `EQ6: depth 35.0 vs gene_blind 40.0` |
| 10 | D43 judged on any cn2 call | `evidence.rs:485-491` `plain_call` reduced to the `cnv_group` check (total_cn check disabled, early return after cnv_group) | Rust | yes | `plain_call_lists_all_failures` `evidence.rs:1008` (`Ok(())` vs `Err([...])`); `unjudged_exon9`, `unjudged_missing_consensus`, `unjudged_spacer` via `evidence.rs:943` |

Result: 9 of 10 caught by the existing tests.

## Mutant 2: new test

`judged_rule_is_strict_at_the_cut` (commit `fba0208`). `judged_at_cut` scans a grid whose nearest points sit about 1e-4 from the cut, so `>=` never differs from `>`. The new test sets `cut = |z'|` of one (k, n) and requires "fits" at equality and "does not fit" just above.

- Green on the real code: `1 passed`.
- Red under mutant 2: `judged_rule_is_strict_at_the_cut` panicked at `evidence.rs:913` `assertion left == right failed: |z'| == cut must fit, not fail` (left: true, right: false).
