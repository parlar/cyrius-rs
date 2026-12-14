PASSED (five gates) — truth not on the list: 0 of 63 samples with a list; call not on the list: 0

# Diplotype list: the look at 63 two-copy samples

Plan: `docs/superpowers/plans/2026-12-11-diplotype-list.md`, Task 8. Run on 2026-12-14.

This is a look, not a proof. The same 63 samples were seen in November. 25 of them were used to fit the
model's numbers. The look shows three things: the flag changes nothing else on real data, the two programs
agree on real data, and how long the lists are. It cannot show how often the truth is on the list for new
samples.

## How it was run

- Scripts committed before any real sample was run: `run_63.py` and `read_result.py`, commit `c47962e`.
- Old build: master `2a69988`, in a detached worktree (removed after the run).
- New build: `feat/candidate-set` at `c47962e`. `git status --short` was empty after the build.
- Flags of every run: `--strand-bias-all --fuzzy-match --changepoint-hybrid --het-check`. The two flagged
  runs add `--diplotype-list`. `--evidence-table` and `--zone-filter` were not run.
- Samples: `experiments/d43-pass/q_samples.tsv` without NA07056: 63 samples. NA07056, NA21781 and HG00423
  were not used.
- Run folders (not committed): `/home/parlar_ai/cyrius-research/candidate-set/look63/`.

```
old_noflag: 63 JSON files, 0 failed []
new_noflag: 63 JSON files, 0 failed []
new_flag_a: 63 JSON files, 0 failed []
new_flag_b: 63 JSON files, 0 failed []
```

## The five gates

| Gate | Printed | Result |
|---|---|---|
| G1, rule 8 | `noflag: samples 63  differences 0` | passed |
| G2, display only | `flag: samples 63  differences 0` | passed |
| G3, same bytes twice | `twice: samples 63  differences 0` | passed |
| G4, the second program | `63` lines end in `agree`; `0` other lines | passed |
| G5, no crash | `0` files with `internal_error` | passed |

## The ten counts

As printed by `read_result.py`. No read count is in them or in `look63.tsv`.

```
1. Status: no_list 0, none_fits 0, one_fits 31, several_fit 32; no_list reasons: none
2. Call_on_list false: 0 []
3. Truth on the list: 63 of 63 samples with a list; not on it: 0 []
4. one_fits: 31 samples; the one is the truth: 31; Fit_before_caller_sites = 1: 14
5. Length of Fits (63 samples with a list): median 2, largest 56, at most ten: 61
6. Fit_before_caller_sites larger than len(Fits): 49 samples; Fit_before_caller_sites = 1: 14 samples
7. Same_variants: 18 samples with a group; Call_narrowed_by among them: none_recorded 6, rare_allele_rule 10, read_backed_phasing 2
8. Phenotype_of_listed among several_fit samples: different_effect 4, same_effect 6, unknown_effect 22
9. Sites_masked: 5 samples with a masked site; 5 masked sites in all; by: noisy_var_strand_filter 4, strand_bias_all 1
10. (a) Pairs_fit larger than len(Fits): 21 samples; (b) two or more call options on the list: 2 samples; (c) either: 22 samples
```

In words:

- Every sample got a list. In 31 of 63 one diplotype is left, and it is the truth in all 31.
- In 14 of those 31 the one diplotype rests on the panel sites alone. In the other 17 it rests on the
  caller's counts at the three read-pair sites as well.
- The read-pair step made the list shorter in 49 of 63 samples. So most lists rest on the caller's counts
  there. The model judges nothing at those sites.
- Lists are short on these samples: median 2. Two samples have more than ten diplotypes. The longest has 56.
- Among the 32 samples with several diplotypes, 22 say `unknown_effect`. Only 6 say `same_effect`.
- The mark of a masked site showed on real reads for the first time: 5 sites in 5 samples. A count here
  says nothing about whether every mark is right. The whole-output test of Task 5 checks the mark.
- In 22 of 63 samples `Differs_from_call` can leave a difference out (count 10). It is an upper bound. In
  the other 41 every `Differs_from_call` is complete.

## Predicted against found

| What | Predicted | Found |
|---|---|---|
| `no_list` | 0 | 0 |
| `Fit_before_caller_sites` = 1 | 14 | 14 |
| `one_fits` | 31 | 31 |
| `Call_on_list` false | 0 | 0 |
| truth not on the list | 0 | 0 |
| `one_fits` with `Fit_before_caller_sites` = 1 | 14 | 14 |
| samples with a masked site | not predicted | 5 |
| `Pairs_fit` larger than the list | not predicted | 21 |
| two or more call options on the list | not predicted | 2 |

No prediction missed.

## Limits

- Seen samples. All 63 were looked at in November, and 25 were used to fit the model. The truth on the list
  in 63 of 63 says nothing about new samples.
- All 63 are plain two-copy calls. On real data rule 8 and the block are checked for that shape only.
- The list rests on the caller's counts at the three read-pair sites. Here that step decided in 49 of 63
  samples. No rate of a wrong count there is known.
- The cut-off (at most about 1 in 100 two-copy samples lose the truth at the panel sites, if the model is right) is
  not proven by this look.
- Reads lost in mapping are not in the model.
- The second program shares the plan's reading of the design. Gate G4 catches coding faults, not a fault in
  the design.
- Count 10 is an upper bound. How many of the 22 samples really miss a difference was not counted.
- The full list of limits is in the plan, section "Limits".

## Would we build it this way again?

Mostly yes. The flag is display only on real data, the two programs agree on every sample, and the lists are
short enough to read in 61 of 63 samples.

Two choices deserve a second look before the next shape:

- The read-pair step (choice O1) shortens 49 of 63 lists, and the model does not judge it. The list's
  shortness rests mostly on counts the model takes as they are. A model of those three sites would make the
  list stand on its own.
- The comparison with the call (choice S5) can be incomplete in up to 22 of 63 samples. On made-up counts at
  depth 40 the gap was 0 of 260 listed diplotypes. The real figure here is only an upper bound. Comparing
  table pair by table pair would close it.

## For the owner

1. Merge `feat/candidate-set` into local master, or not.
2. Delete the old walk `rule_out::judge`, or keep it.
3. Which shape comes next (design page, section 5).
