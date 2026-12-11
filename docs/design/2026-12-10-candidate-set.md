# Every diplotype that fits the reads: design page (2026-12-10)

Status: agreed with the owner on 2026-12-10, with scope A: two-copy samples first (section 10). No code yet.
Nothing is built, and nothing was run on real files. It builds on the agreed page
`docs/design/2026-11-18-reads-to-genotype-fundamentals.md` (branch `design/reads-to-genotype`) and keeps its
eight rules. Draft 1 was checked by three reviewers; their findings are in this page (`check1_result.json`).
Draft 2, the page the owner saw, was not checked again. This page is draft 2 with the decision filled in and
section 11 added.

**Note of 2026-12-11.** The build plan (`docs/superpowers/plans/2026-12-11-diplotype-list.md`, section
"What Revisions 2 and 3 change in the design page") changes five statements of this page, after three reviews.
Where the two differ, the plan decides. The text below is left as it was agreed.

- Sections 4 and 8, "the step that chose it" per group: the step is shown once, for the call as a whole.
- Section 6, taking the read-pair sites from the caller "should bring them to `one_fits`": how many samples
  that brings to `one_fits` is still a prediction, not run (the plan's Task 8). What the plan adds is what
  the block reports then: when the read-pair step leaves one diplotype, that one rests on the caller's counts
  at those sites, and the block says so.
- Section 7, the cut-off's "1 in 100": it covers the panel sites only, not the read-pair step.
- Section 4, "compared with today's call, when it is on the list": for a call with several `;` options, one
  option on the list is enough.
- Section 4, the sketch's sentence "Only 100C>T separates them": the sentence names the one site where the
  other diplotype is certain to differ from the call. It does not say "only": two diplotypes can also differ
  at a site in a way that depends on the sub-allele, and such a site is not listed.

## 1. The job

The person who signs off a CYP2D6 result gets, per sample, a list of every diplotype (pair of star alleles, like
`*2/*4`) that still fits the read counts. Each one is described, and each is compared with today's call: the
sites where they differ, with the read counts. **Today's call and Filter do not change and stay the reported
result.** The list is extra information, behind a flag. Without the flag the output is byte-identical (rule 8).
`ERROR_RATE` and the 0.65 cutoff are not touched.
Done means: every sample gets one of the four statements of section 6, and every number shown can be checked from
the output file alone. It does not mean the truth is always on the list (section 7).

Words used here. *Count*: how many of the gene copies at a site carry the variant. *Fit*: how often read counts
this far from the expected share would come up if a count were true (a tail probability). It is not the chance
that a diplotype is right. *Cut-off*: a count is kept when its fit is at least 0.000063 (0.01 / 159, from the
owner's 1 in 100). *Shape*: the copy-number structure today's caller found (two copies, a duplication, a hybrid).

## 2. The idea

Today each variant site gets **one** count, and the counts are looked up in the star-allele table. New: each
site gets **every count the reads do not rule out**, and the list is every table combination that has an allowed
count at every site. Three things already built, and one that is decided but not built, are this idea with a
different set per site:

| What | The set of counts at a site | Built? |
|---|---|---|
| Today's caller | one count | yes |
| Unknown-site mask (`compatible_keys`) | any count, when the site has no call | yes, merged |
| Rule-out (`rule_out.rs`, branch `feat/rule-out`) | every count whose fit is not below the cut-off | yes, not merged |
| Unsure-site rule (owner decisions 1 to 3) | the two top counts, when the caller's posterior is not above 0.8 | no, decision only |

## 3. Which rule fills the set: two rivals on seven made-up cases

- **Rival P, the unsure-site rule** on today's posterior: today's count, plus the runner-up when the best
  posterior is not above 0.8. It rests on `ERROR_RATE` 0.1, which stands for no measured process.
- **Rival T, the November rule-out rule**, numbers unchanged: misread bases 0.0004 and spread 0.023 (measured on
  two-copy samples), mixed-in DNA 0 to 3 % (input policy), cut-off 0.01 / 159. No new number.

A five-row cut of the table, two copies, counts made up and chosen to sit at the edges, not typical
(`experiments/candidate-set/tiny_candidates.py`, output `tiny_candidates.out` beside it):

| Case (counts at 100C>T) | Truth | Rival P | Rival T |
|---|---|---|---|
| C1 clear | `*2/*4` | one, right | one, right |
| C2 22 alt / 4 ref, caller unsure (0.786) | `*2/*4` | `*2/*4` and `*4/*65` | `*2/*4` and `*4/*65` |
| C3 24 alt / 3 ref, caller sure (0.989) | `*2/*4` | **`*4/*65` alone, truth missing, no sign** | `*2/*4` and `*4/*65` |
| C4 154 alt / 28 ref (C2's share, seven times the reads) | `*2/*4` | `*4/*65` alone, truth missing, no sign | `*4/*65` alone, truth missing, no sign |
| C5 a variant set no table row has | not in the table | none fits | none fits |
| C6 3 stray alt reads of 30 | `*1/*2` | one, right | `*1/*2` and `*1/*65` |
| C7 64 alt / 306 ref (heavy loss of alt reads, deep) | `*2/*4` | one, right | **none fits, truth missing, but it shows** |

**Result.** It is not a knock-out. T keeps the truth in C3, P keeps it in C7, and T's lists are longer (C6).
Rival P has never been run on real samples, so T's edge on real data is not measured. **Rival T is the
proposal** for three reasons: its numbers are measured or owner policy; it is the rule that was run on 63 real
samples (truth never ruled out); and when it fails in C7 it says "none fits" instead of one wrong diplotype.
Note for the owner: T goes beyond the unsure-site decision. It also keeps counts where today's caller was sure
(C3). That decision was about PASS and stays parked with the price test; this list sets no PASS.

## 4. What the list shows

A sketch for case C2, not real output:

    Diplotype list. Exploratory: reads lost in mapping are not in the model. This is not a PASS.
    Shape: two copies (from today's caller, not questioned here)
    Status: several_fit, 2 diplotypes.   Today's call: *4/*65, on the list.
    A count is kept when its fit is at least 0.000063. Fit is not the chance that a diplotype is right.

      *2/*4    weakest site 100C>T: 22 alt / 4 ref, 1 of 2 copies carry, fit 0.0079 (kept)
               differs from today's call at 100C>T: 1 copy, not 2
      *4/*65   weakest site 100C>T: 22 alt / 4 ref, 2 of 2 copies carry, fit 0.060 (kept)     today's call

    Phenotype: same for all listed, or differs (then shown per diplotype)
    Same variants, split differently over the two haplotypes: none
    Taken from today's caller, not judged: g.42126938C>T, g.42127526C>T, g.42127556T>C
    In words: Two diplotypes fit. Only 100C>T separates them: 22 alt / 4 ref fits 1 of 2 copies (0.0079)
              and 2 of 2 copies (0.060).

- **No ranking.** The diplotypes are listed by star number. The order means nothing, and none is recommended.
- **Compared with today's call**, when it is on the list: the sites where the counts differ, with the reads.
- **Same variants, split differently.** Counts cannot tell these apart; it takes read-backed phasing. They are
  shown as one group, with the one today's caller printed and the step that chose it (rare-allele rule, phase
  rule, read-backed phasing, resolver). The list itself never uses allele frequency.
- **Three sites are counted from read pairs** by a routine of today's caller, and the rule cannot read them. The
  list takes the caller's value there and says so. They were the biggest cause of long lists in November.
- A long list is never cut in silence: every diplotype is named, and a display setting (ten) says how many are
  described in full. It is a display setting, not a measured number.

## 5. Which samples get a list

**Version 1: plain two-copy calls only.** This is the scope the owner agreed for the rule in November (answer 4;
80 of the 131 truth genotypes then). The rule and its numbers were only ever run there. Every other shape says
`no_list` and why.

Then one group of shapes at a time, each with its own measured check:

1. Three copies and exon-9 hybrid shapes (`*36` family). The copies-per-site code exists (`candidate_ranking.rs`).
   The numbers are not measured there, and the sets get wide: at a four-copy site with 30 reads (9 alt / 21 ref)
   the rule keeps four of the five counts.
2. `*5` deletion, `*13`, `*68`, four or more copies. These need a tested copies-per-site rule first.

**Not chosen: a "narrow list"** for the other shapes (the caller's unsure sites tried with both counts through
today's matcher; draft 1 had it). No code exists for it. It is a large change inside the call path. Today's
matcher narrows by rules of its own, one of them a rare-allele list. And a one-entry narrow list would read as
certainty when it is not (C3).

## 6. What the list can say, and how a failure shows

1. `one_fits`: one diplotype is left.
2. `several_fit`: all are listed and compared.
3. `none_fits`: no table combination fits. No diplotype is suggested (rule 3). If today's caller made a call, the
   sites where that call does not fit are shown with their counts.
4. `no_list`: no call, or a shape outside version 1. The reason is given.

`Call_on_list: false` is said first when today's call is not among the diplotypes that fit. "On the list" means
the same main star alleles. The sites where today's call fails are shown with the reads and the caller's own
count there. It is a pointer to look, not a verdict. In November's look it never fired (63 of 63 on the list).

**How often.** In November's look on 63 two-copy samples: one left 14, several left 49 (median 5 diplotypes;
35 of the 49 had at most ten; the longest had 95). 17 of the 49 had extra diplotypes only because of the three
read-pair sites. Taking those from the caller should bring them to `one_fits`. PREDICTED, not run.

## 7. Limits, stated before anything is built

**The truth can be missing from the list when:**

- Reads are lost in mapping and depth is high (C4, C7). The model does not hold this cause. So the list is marked
  exploratory and never sets the Filter.
- The shape from today's caller is wrong. Shape is not rebuilt (owner, 2026-12-03).
- The caller's value at a read-pair site is wrong. Its routine gives 0 copies without a mark when it fails.
- The diplotype is not in the table.

**What the numbers do and do not mean:**

- The cut-off means: if the model is right, the truth is dropped in at most about 1 in 100 two-copy samples. The
  November look does not prove it: those counts had been seen before, and 25 samples were used to fit the model.
- One spread number serves every kind of site, and sites are judged as if separate (96 % of fragments count at
  two or more sites). The ranking model holds measured numbers per kind of site. Two count models side by side
  is a debt; making them one is its own measured step.
- The list judges raw counts. Where today's caller masked reads (strand test), the site says so.
- Mixed-in DNA is allowed up to 3 % always. The optional upstream estimate (owner's answer 3) is not built.
- Sub-alleles are folded into their main allele. Which sub-allele fits is not shown.

## 8. Reused and new

- **Reused:** `rule_out.rs` (not merged): the rule, its numbers, the walk over all 21,528 two-copy pairs, and its
  second program that checks the output. The phenotype comparison in `phenotype.rs`.
- **New:** the read-pair sites taken from the caller. The per-diplotype comparison with today's call. The group
  for same variants split differently, with the step that chose. The phenotype line. The `Call_on_list` detail.
  The sentence in words. One flag and one block: `--rule-out` is not merged as a flag of its own, and
  `--candidate-ranking` stays as it is.
- **Later, its own decision:** letting the list set the Filter. It needs a locked test. The price test stays
  parked (draft 4, not locked).

## 9. How other tools do it

Aldy lists the best solutions it finds (more with a gap setting), each with its own per-variant lines. PharmCAT
can print all matching diplotypes (`-ma`). Cyrius joins two genotypes with `;` and names the reason in the
Filter. PyPGx keeps alleles that phasing may have missed in a column of its own. pb-StarPhase prints
"Multiple/Multiple" in its TSV and the full list in its JSON. HLA*LA counts the columns its call does not
explain. In the pages read, none shows the sites that separate two candidates with their read counts. Clinical
reporting guidance (AMP/CAP, CPIC, PharmVar) could not be opened: not checked.

## 10. The owner's decision (2026-12-10)

The owner's decision 3 (2026-12-08) said "all copy-number groups". This page starts smaller, and the owner
agreed to that on 2026-12-10.

- **A (chosen): two-copy samples first.** Other shapes say `no_list`. Widen shape by shape, each with a
  measured check.
- B (not chosen): start wider. Also list three-copy and `*36`-family samples from the start, each marked
  "numbers not measured for this shape". More samples covered, wider lists, more code inside the call path.

## 11. Left for the build plan

These are not design choices. Each one must be settled in the build plan before any code.

- The name of the flag and of the output block. A new flag adds a key to `Flags` in every output; the list of
  flags is pinned in `cyrius-rs/tests/output_provenance.rs` (`FLAG_NAMES`).
- The test for rule 8 from day 1: without the flag the whole output is the same as today's
  (`cyrius-rs/tests/whole_output.rs` pins the whole output of one simulated sample).
- How `rule_out.rs` comes from branch `feat/rule-out` onto today's master, and which parts of the caller it
  must be allowed to see.
- The variant g.42130655-42130656insA is a site of the rule and also gets its value from a routine of the
  caller. The plan says which of the two the list uses.
- The sites where two listed diplotypes differ are worked out at main-allele level (sub-alleles folded).
- Where the block sits in the output.

## Files

In this repo: `experiments/candidate-set/tiny_candidates.py` and `tiny_candidates.out` (the cases; run with
`python3 -P -B experiments/candidate-set/tiny_candidates.py`, needs scipy).
Kept outside the repo, in `/home/parlar_ai/cyrius-research/candidate-set/`: `understand_result.json` (what the
caller holds today, with file and line), `check1_result.json` (the check of draft 1),
`DESIGN_draft1_as_checked.md`, `DESIGN_draft.md` (draft 2).
The 63-sample look: `experiments/rule-out/RESULT.md` on `feat/rule-out`.
