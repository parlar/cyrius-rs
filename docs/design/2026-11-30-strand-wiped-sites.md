# Sites where the strand test sets the alt count to zero

Design page, 2026-11-30. Not locked, no code written. Simulated reads, 115 benchmark samples (not NA07056, NA21781; none
of the 140 held-back samples is in the benchmark).

## The job

The caller gives a diplotype and PASS. A site with too much doubt must not be read as "no variant". Who uses it: the
pharmacogenetics lab. Done: when a test says the alt reads may be wrong, the caller never turns that into PASS.

## What really happens

1. At nine sites (`NOISY_VAR`) alt reads are compared by strand. Fisher p < 0.05, or 1 read or fewer on one strand, sets
   the alt count to 0. The site becomes reference. `strand_bias_all` does the same at other sites with stricter rules.
2. The 2020 commit (a6fdc39) gives the aim: "mostly gene conversion" variants that "may have misalignments resulting in
   strand bias", for the aligner Isaac V4. That is alt reads that are **false** (CYP2D7 reads placed at CYP2D6).
3. The star-allele simulation (bwa, error-free, deep) shows the other direction: the alt reads are **true**, and many move
   to CYP2D7. The reads that remain are uneven by strand, and the test reads them as false. All nine calls that
   mapping changed have this cause (`*131`, `*136`, `*170`, `*53`): wrong PASS in 7, no call in 2.
4. The test looks the same in both cases. It cannot say which of the two happened.

## What the measurements say

| Question | Result |
|---|---|
| 115 benchmark samples, 805 readings at the 9 sites: wiped | 17 (all with 1 or 2 alt reads) |
| does the wipe change the copy call at any of them | 0 (checked with the Python functions at copy number 2, 3 and 4) |
| truth at the 17 sites | 13 have none of the variant; 4 truths not in the table |
| false alt reads where the simulated row carries none (2,128 files, Q3) | 644 (sample, entry) cases, 0 outside the band |
| the 4 simulated cases above: copy call without the wipe, at copy number 2 | 1 (right) for all; with the wipe 0 |

So on this data the test never prevented an error we can see. It caused one kind we can. It was made for an aligner
(Isaac V4) that none of these files used. Whether other aligners give false alt reads at these sites is **not measured**.

## Contract (docs/design/2026-11-18-reads-to-genotype-fundamentals.md, section 3)

The wipe breaks rule 1 (PASS only if every judged site fits), rule 4 (a site whose noise is not measured is "not judged",
and cannot support PASS) and rule 6 (fewer reads never turn a PASS into a different PASS: in subsamples of one
`*131` 100-base file, the answer changes from `*1/*131` PASS to `*1/*1` PASS as depth goes down and up).

## Rivals

| | Rule | `*131`, `*136`, `*170` (true alt reads lost) | `*53` | A false alt (made up: 9 forward, 0 reverse, 40 ref) | Cost on the 115 benchmark samples |
|---|---|---|---|---|---|
| **R0** today | wipe, then reference | wrong PASS | no call | reference, PASS (right) | none |
| **R1** | wiped, and the wipe changes the call: unknown | no PASS | no PASS | no PASS | 0 expected (0 changed calls measured) |
| **R2** | no strand test at the 9 sites | right | right, if nothing else changes | called 1: wrong PASS | 0 expected |

R1 in full: call the site twice, with the alt reads as counted and with them set to zero. Same copy number both times:
nothing changes, as today. Different: the site is **unknown** (same as "no usable reads" today), and goes into the
unknown-sites path already in the caller. There the candidates that differ at this site stay in the list, the Filter
is not PASS, and the site is named. R1 has no new number. The test's own p-value (0.05) stays and is not tuned.

R2 removes the number. But its false-alt case is a wrong PASS if it happens, and it rests on data that has no such
case. R1 is safe in both directions and costs PASS only where the two readings disagree.

**Proposed: R1.** Simplest form that covers what we know: the nine sites, and the sites of `strand_bias_all` in the same
way. One rule, one place.

## What could kill it

- A benchmark sample with PASS today that is right, where R1 gives no PASS. Expected 0 of 115 (the two readings give the
  same call at all 17 wiped sites). If more than 0: list each one; the owner decides. No number is set.
- A simulated row where R1 leaves a wrong PASS. Expected 0 of the 7 (150 and 100 bases). `*53` may get a diplotype list.
- A true false-alt case (Isaac-type aligner, or other data) where R1 turns a PASS into "cannot tell" wrongly often. Not
  available here; write it as not measured on any page.
- The unknown path with more than one unknown site can give a long list (review 2026-11-05: no cap).

## How failures show to the user

Filter `Unknown_sites_...` (never PASS), the site named in `Uncallable_target_sites`, with its forward and reverse alt
counts. Nothing silent.

## Not part of this

The p-value 0.05, the 0.65 cutoff, `ERROR_RATE`, `NOISY_VAR` (the list). The true-alt-loss itself (reads that move to
CYP2D7): the pair count from PSVs is the other line of work, and it still has no PASS.

## Next, if you agree

Plan (locked: the predictions above, the checks), then code on its own branch with a test for the contract rule "a wiped
site that changes the call is never PASS", then the 115 benchmark samples and the 2,128 simulated files. The 140 stay
untouched. Python is the reference; it has the same wipe, so this is a change from Python, and you decide.
