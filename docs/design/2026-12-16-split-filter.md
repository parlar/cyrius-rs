# Split the Filter into a data field and a genotype field: design page (2026-12-16)

Status: AGREED by the owner on 2026-12-16, with Q1 = A (no) and Q2 = A (own plan). The same day the owner asked for
standard terms: the number in Q2 is the **genotype quality (GQ)**. Built and merged into local master on 2026-12-17; result in `experiments/split-filter/RESULT.md`. The build plan is
`docs/superpowers/plans/2026-12-16-split-filter.md`; it lists where the build departs from this page. Code places, full
tables and full tests are in
`2026-12-16-split-filter-details.md`; section numbers are the same on both pages.

**The proposal.** With a new flag `--split-filter` the JSON gets two more fields:
- `Data_filter`: are the reads and the copy-number data good enough? `PASS`, or every data check that failed.
- `Genotype_filter`: did the lookup leave one diplotype, or did a later step choose it? `PASS`, or every reason why not.

`Filter`, every call and every other field stay exactly as today. A call can be reported when both fields are `PASS`.

**Decided (section 12).** Q1: a diplotype chosen by read evidence is not a `PASS`. Q2: the genotype quality (GQ) gets its own plan.

## 1. The job

Lab reviewers and scripts read `Filter` to decide whether a diplotype may be reported. Today one word answers two
questions: is the data good, and is the diplotype the only one that fits? When both go wrong, only one is shown. When a
step quietly chose between diplotypes, the word can still be `PASS`.

Done means: from the output alone, a reader can tell whether the data supported the call, and whether something chose
the diplotype. And no call changes.

## 2. What PASS means in GATK and VCF

Read in the VCF 4.3 specification and the GATK sources on 2026-12-16 (lines quoted on the details page).

- **`FILTER`** is about the site's data. `PASS` means that every filter passed. Otherwise all failed filters are listed.
- **`GQ` and `FT`** are about one sample's genotype: its genotype quality, -10 log10 of the probability that the call is
  wrong, and an optional filter of its own.
- The two are independent. The specification's own example has a `PASS` site where one sample has `GQ` 2 (a 63 % chance of being wrong).

So in GATK, `PASS` alone never says that the genotype is right.

## 3. What PASS means here today

`PASS` is what is left when no other label fired (`src/caller/genotype_filter.rs:4-26`, then five later steps in
`src/main.rs`). Three problems follow:

1. **Only one reason is shown.** A BAM with uneven coverage whose header also shows dropped reads reads only
   `LowQ_coverage_MAD`.
2. **Data and genotype reasons share one field**, and later steps overwrite `Fuzzy_match` and `Unknown_sites_*`.
3. **`PASS` hides choices.** These routes can end in `PASS`:

| Route | What chose |
|---|---|
| rare-allele list (`*34`, `*39`, `*4.009`, `*139` are dropped when another diplotype fits) | how common the alleles are |
| `*68` calls: the last entry of the list is taken | a fixed order |
| read-backed phasing, the resolver, and the two cn2 phase rules | read evidence |
| the retry that adds one copy of a variant when nothing matched | a repair of the data |

How often each happens on real samples has not been counted.

## 4. The idea

| `Data_filter` (data) | `Genotype_filter` (diplotype) |
|---|---|
| `LowQ_high_CN` | `More_than_one_possible_genotype` |
| `Unknown_sites_unmatched`, `Unknown_sites_resolved` | `Not_assigned_to_haplotypes` |
| `Copy_added_to_match` (new: the retry) | `Fuzzy_match` |
| `LowQ_coverage_MAD`, `Multimapper_depleted` | `Chosen_by_frequency` (new: the rare-allele list) |
| `Spacer_CN_inconsistent`, `Conversion_map_*`, `Allele_*`, `Upstream_zone_misfit` (only with their own flags) | `Chosen_by_rule` (new: `*68`, last entry) |
| `Header_unreadable`, `Evidence_error` (new: a check could not run) | `Chosen_by_reads` (new: phasing, resolver, cn2 phase rules) |

- All reasons that apply are listed, joined by `;` in a fixed order.
- No call: both fields are `null`.
- JSON only. The TSV does not change.
- "Can be reported" is two `PASS`, written in the README. There is no third field. It does not mean "correct"
  (section 9), and the README sentence must say so.

## 5. Two rivals on one constructed case

The call is `*1/*2`, taken by the rare-allele list over `*34/*39`. Coverage is uneven (0.14, limit 0.11). The header shows
a step that dropped reads. Worked out on paper from the code; nothing was run.

| | `Filter` | `Data_filter` | `Genotype_filter` |
|---|---|---|---|
| Today | `LowQ_coverage_MAD` | - | - |
| **R1: keep `Filter`, add two fields** | `LowQ_coverage_MAD` | `LowQ_coverage_MAD;Multimapper_depleted` | `Chosen_by_frequency` |
| R2: `Filter` becomes the data field, add one | `LowQ_coverage_MAD;Multimapper_depleted` | - | `Chosen_by_frequency` |

R1 wins. R2 changes the meaning of `Filter` under a flag, so scripts that read it would break without notice, and
`Confidence`, which reads `Filter`, would move too. R1 costs one more field with partly the same text.

One field with tagged reasons (`data:...;genotype:...`) scores the same as R1 on the rules. It was dropped because the owner chose
two fields.

## 6. The two fields in full

On the details page: when each reason fires, where in the code, and how each of today's labels maps to the new fields.

Two facts matter for the size of the work. The data checks run in three different places, so their results must be
carried along to the end. And two choices leave no trace today: the `*68` pick looks the same as the rare-allele pick,
and the cn2 phase rules say nothing. Both need a small internal marker, which changes no output.

## 7. The contract as tests from day 1

| Test | What it shows | What would pass it for no reason, and the guard |
|---|---|---|
| T1 | without the flag, the output is byte-identical to master 456f715 apart from one new `Flags` entry | an output that cannot change; a broken build with one extra key must fail |
| T2 | with the flag, every field but the two new ones and `Flags` is unchanged, also together with the other opt-in checks | a flag that does nothing; T3 demands the two fields |
| T3 | rules on every record, for example: both new fields `PASS` means `Filter` is `PASS`; no reason in `Filter` is missing from the new fields | fields that always say `PASS`; T5 has a record for each reason |
| T4 | one test per reason, with the answer written by hand | a test that copies the code; each must go red when its reason is taken out |
| T5 | whole output for a constructed record per reason, and the case in section 5 | two broken builds must fail: `PASS` everywhere, and `Filter` copied into both |

T1 to T5 are to be run; none has been. They print pass or fail only. Counting how often a reason fires on real samples needs its own
locked plan.

The eight rules of `2026-11-18-reads-to-genotype-fundamentals.md` (branch `design/reads-to-genotype`): rule 8 is T1. Rule
7 (allele frequency never decides a `PASS`) is broken by today's `Filter`, and stays broken there: this page makes it visible
in `Genotype_filter`. The others are untouched.

## 8. How a failure shows

- The header could not be read, or the zone check stopped with an error: `Header_unreadable` or `Evidence_error`, so not
  `PASS`. Today neither changes `Filter`.
- The program meets a choice it has no name for: `Unknown_route`, never `PASS`.
- A check that does not apply to this kind of call (for example the spacer check on `*13` hybrids) stays silent, as today.

## 9. Limits

- **No wrong call is corrected.** Real samples with reads taken away (2026-12-14): wrong `PASS` 0 of 98 at all reads, 3 of
  368 at 75 %, 22 of 445 at 50 %, 11 of 61 at 25 %. The split shows more; it changes none of these calls.
- **Reads lost in mapping are not seen.** Both fields can be `PASS`. In simulated samples with such losses, 21 to 43 in 100
  `PASS` calls were wrong, depending on depth.
- **`Genotype_filter` = `PASS` is weaker than rule 1.** It says that the table lookup gave one diplotype and no marked step
  chose it. It does not say that no other diplotype could fit the reads.
- **Some routes stay unmarked:** calls taken straight from the copy-number tag (like `*5/*5`), the fixed rules for which copies
  sit together, weak copy counts rounded down, copies added before the lookup, unknown sites that still gave one match,
  duplicates that collapse to one name, and rare diplotypes dropped from a call that still lists several.
- **No cut-off is checked or changed.** They were set by hand.
- **The price is not known.** Calls that are `PASS` today will lose "can be reported". How many has not been counted.

## 10. Checks before building

- **Principle:** the output alone must tell whether the data supported the call and whether something chose the diplotype.
- **What would stop it:** T2 or T3 cannot be made to hold. Too few calls left with two `PASS` would also stop it, but that is known
  only after a count on real samples, with a locked plan.
- **Tried here before?** Not found in the design pages of 2026-11-18 and 2026-12-10, the diplotype-list plan or the score plan. Not
  every old page was searched.
- **Simplest thing:** only explain `PASS` better in the README. The owner chose the split instead.
- **Two code facts to settle first** are listed on the details page.

## 11. The design choice this reopens

"One label, and `PASS` is what is left" comes from Cyrius. Five later checks have been added on top, each with its own rule for
which labels it may replace. That is past the limit of about three patches, so the choice is reopened here. The answer:
keep the reasons by kind instead of letting one win. The old `Filter` stays for those who read it.

## 12. Choices for the owner

Both answered by the owner on 2026-12-16: A and A.

**Q1. Is a diplotype chosen by read evidence (`Chosen_by_reads`) a `PASS`?**
- **A, no (recommended).** Rule 1 asks for exactly one possible diplotype, and the resolver's margin was never tested against
  known answers. Cost: fewer calls can be reported; how many is not known.
- **B, yes.** The choice then shows only in `Resolved_by`, and the cn2 phase rules stay invisible.

**Q2. The genotype quality (`GQ`).**
- **A, its own plan after this one (recommended).** `/home/parlar_ai/cyrius-research/keep-score/PLAN_draft2.md`: shown only,
  two-copy calls only.
- **B, leave it.**

Two small defaults; say if you want them changed: no TSV column, and a check that could not run means not `PASS`.

## Files

- This page, and `docs/design/2026-12-16-split-filter-details.md`.
- The rules: `docs/design/2026-11-18-reads-to-genotype-fundamentals.md` (branch `design/reads-to-genotype`).
