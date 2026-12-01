# Result: a noisy site the strand test empties is unknown when that changes the call

2026-12-01. Plan 2 `docs/superpowers/plans/2026-11-30-strand-wiped-unknown-2.md` (locked 7ff0e47), new build 3c07860, base
build 8e0e9cf. All checks of the plan hold: T, P1, P2, P4 (`CHECKS.md`) and P3 (`p3.txt`). Not merged, not pushed.

## P3: 2,050 simulated mapped files, remade from their seeds, both builds on the same file

| Part | Outcome |
|---|---|
| (a) wrong PASS | base 7, new **0** |
| (b) call differs, base against new | 14 of 2,050 files, below |
| (c) right PASS lost | **0** (base 1,986 right PASS, new 1,993) |
| (d) base against the run's record (f51154b) | 0 of 2,050 differ |
| Right among several | base 50, new 57 |

| Files | Truth | Read length | Base | New |
|---|---|---|---|---|
| 5 backgrounds | `*131/*1` | 100 | `*1/*1` PASS, wrong | 3 options, truth among them, no PASS |
| NA18943 | `*136/*1` | 150 | `*1/*2` PASS, wrong | 5 options, truth among them, no PASS |
| NA18943 | `*170/*1` | 150 | `*1/*1` PASS, wrong | 3 options, truth among them, no PASS |
| HG00133, NA18943 | `*53/*1` | 100 | no call | `*1/*53` PASS, right |
| 5 backgrounds | `*121/*1` | 100 | `*1/*121` Fuzzy_match, right | `*1/*121` PASS, right |

In each of the 14 files the new build lists the site in `Uncallable_target_sites`. No file changes only in that list.

## Where the outcome differs from what was written before

1. The design page (`docs/design/2026-11-30-strand-wiped-sites.md`) says of the unknown site "the Filter is not PASS", and
   "no PASS" for `*53`. Measured: 7 files (`*53`, `*121`) have PASS **with** an unknown site. The existing unknown-sites path
   gives PASS when one diplotype of the star-allele table is left. Contract rule 4 says a site that is not judged cannot
   support PASS. Here the other variants of the allele support it (`*53` has one more, `*121` five more). All 7 are right.
   The path was not changed by this branch.
2. The five `*121` files were not among the nine changed calls of the star-allele simulation (the diplotype was right, only
   the Filter was Fuzzy_match). They were not predicted.

## What this does not show

- The seven wrong PASS were known before and the rule was designed on them. P3's fresh part is that the other files do not
  get worse: 0 right PASS lost, 0 new wrong PASS.
- Simulated reads, no sequencing errors, two read lengths, five backgrounds, one star allele written in per file, bwa only.
  No evidence on real depth or other aligners. The 140 assembled samples were not read.
- False alt reads at the nine sites (the case the strand test was made for) do not occur in these files. Not measured.
- `strand_bias_all` is unchanged: its emptied sites still count as reference.
