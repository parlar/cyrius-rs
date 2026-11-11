# K0: does a structure tag fix the copy numbers per zone? — Gate Record

> This is a **gate record**, not an implementation plan. It locks one cheap check and
> its decision rules **before** the check runs. Commit order: this file (`plan:`) →
> the check program (`code:`) → the outcome (`result:`). No sample data is read. Nothing
> in `src/` changes.

**Why this check.** The owner decided (2026-11-11) that every call will carry an evidence
table: for each signal, what was measured, what the call predicts, and whether they fit.
One row is "copies per gene zone against the call". That row needs a source for "what the
call predicts". Two sources exist in the code:

1. the fixed table `CNVTAG_ENTRIES` (tag → total, exon 9, middle, upstream), and
2. the zone values the tag picker `get_cnvtag` itself worked from.

If the two disagree, a row built on the table would report a misfit that the caller made
itself. The review in `~/cyrius-research/structure-review/REVIEW.md` names this check K0
and says its recommendation is provisional until it has run.

**Principle.** A prediction shown in an evidence row must come from one stated source,
and that source must agree with the rule that made the call.

---

## Facts this record rests on

| Fact | How I know |
|---|---|
| `get_cnvtag` reads the per-site calls in four zones by site index: [3,9), [9,40), [40,74), [74,end). Sites [0,3) are not read; `rep` is the constant 2. | Read `cyrius-rs/src/caller/cnv_hybrid.rs:3-7, 42-134`. |
| A zone's value is the mode of its sites if the mode has at least 4, 18, 19 and 25 sites (in zone order). | Read `cnv_hybrid.rs:8-11, 21-40`. |
| With `spacer_cn = None`, the exon 9 zone value comes from sites [3,9); with a spacer value it is `total − spacer`, adjusted by the exon 9 call. If still none, the exon 9 call is used. | Read `cnv_hybrid.rs:99-125`. |
| A missing value in zone [9,40) or [40,74) is filled from the other one. | Read `cnv_hybrid.rs:67-74`. |
| No tag is returned unless the upstream zone equals `total − 2`. | Read `cnv_hybrid.rs:140`. |
| After the zone values are set, the tag depends only on `total_cn` and those values. | Read `cnv_hybrid.rs:127-214`; **checked by arm S below, not assumed**. |
| There are 117 sites, so the zones hold 6, 31, 34 and 43 sites, each above its minimum. | Measured: `grep -vc '^#' cyrius-rs/data/CYP2D6_SNP_38.txt` → `117`. |
| The table has 28 rows of (tag, total, exon9_and_downstream, exon9_to_intron1, intron1_upstream). It has 3 D6 columns; the picker has 4 zones. The table's middle column covers both [9,40) and [40,74). | Read `cyrius-rs/src/caller/call_variants.rs:39-68`. |
| Rows `cn2` and `exon9hyb_star5` are both `(4, 2, 2, 2)`. | Read `call_variants.rs:48-49`. |
| The same table sets the expected D6 copies at variant sites (`get_total_cn_per_site`), which is the `n` of the per-site copy call. | Read `call_variants.rs:139-174, 232`. |
| A tag outside the 28 is turned into a no-call. | Read `reportable_cnvtag`, `call_variants.rs:94-96`. |

## What is computed

A program `cyrius-rs/examples/k0_tag_table.rs` calls the real `get_cnvtag` and reads the
real table through `cnvtag_lookup_table()` and `CNV_ACCEPTED`.

**Arm E (zone values given directly).** For every `total_cn` in 0..=10 and every choice of
the four zones from {none, 0, 1, …, 10}: build 117 per-site calls where each zone's sites
all hold that zone's value (or are all empty for "none"), with `spacer_cn = None` and the
exon 9 call `None`. Each zone has 12 choices, so that is 11 × 12⁴ = 228,096 calls. Record
`(total_cn, returned zone values, returned tag)`.

**Arm S (spacer path).** For every `total_cn` in 0..=10, `spacer_cn` in 0..=10, exon 9 call
in {none, 0..=8}, and the three other zones from {none, 0..=10}, with the exon 9 sites
empty (11 × 11 × 10 × 12³ = 2,090,880 calls): record the same triple. This arm exists to test my reading that the tag depends
only on `total_cn` and the returned zone values: every triple of arm S must also occur in
arm E.

A **vector** is `(total_cn; exon9, [9,40), [40,74), upstream)` as returned by the picker.
It is **complete** when none of the four is "none", otherwise **partial**.

## Checks and decision rules (locked)

**C0, reading check.** If any arm S triple is missing from arm E, my reading of the code
is wrong. Stop and report; draw no other conclusion.

**C1, does the table agree with the picker?** A complete vector agrees with a table row
when total, exon 9 and upstream are equal and both middle zones equal the row's middle
column. A tag agrees when every complete vector that produces it agrees with its row.
`N_disagree` = the number of the 28 tags that are produced by at least one complete vector
and do not agree.

| Outcome | Decision |
|---|---|
| `N_disagree` = 0 | The table may be the source of "what the call predicts". |
| 1 ≤ `N_disagree` ≤ 6 | The zone row stays, but it must predict from the picker's own returned vector, never from the table. Each disagreeing tag goes to the owner as a possible error in the expected copies at variant sites. |
| `N_disagree` ≥ 7 (a quarter of 28) | A tag does not fix the zone copies well enough. The "zone profile against the call" row is dropped from the minimal table and the design goes back to the owner. |

**C2, table collisions.** Every pair of tags with identical rows is listed. No threshold:
each pair is a question for the owner.

**C3, dead rows.** Every one of the 28 tags that no complete vector produces is listed.

**C4, tags given on incomplete evidence.** Every tag produced by a partial vector is listed
with the zone that was empty. The consequence is fixed now: for such a call the evidence
table prints "not judged" for that zone, never "fits".

**C5, shapes the picker can name but the list refuses.** Tags outside the 28 that come from
complete vectors with `total_cn` ≤ 8 and zone values ≤ 6: their number and names. For
information only.

**What ends the idea:** the third outcome of C1. C0 failing ends this check, not the idea.

## The check must be able to fail

The agreement test of C1 is also run on two made-up rows inside the program, and both
lines go into the result:

- a row copied from a vector the picker produced must report "agrees";
- the same row with one zone changed by 1 must report "does not agree".

## What I expect, written before running

PREDICTED (not run by me). Two review agents ran their own ports of this logic and
reported; I have not checked their numbers:

- `N_disagree` = 4: `exon9hyb_star5` (exon 9 is 1 in the picker, 2 in the table),
  `star13intron1`, `dup_star13intron1` and `star13_star68` (vectors whose two middle
  zones differ).
- one table collision, `cn2` with `exon9hyb_star5`.

PREDICTED from reading the code, not run: `cn2` is also produced with the exon 9 zone
empty (the fall-through at `cnv_hybrid.rs:206-212` does not look at exon 9).

Knowing these reports, the thresholds of C1 were not chosen to move the predicted
outcome across a line: 4 sits in the middle of the 1-6 band.

## Amendment 1 (2026-11-11, before any code was written or run)

The first version of this record let arm E's zones run over {none, 0..=8}. In arm S the
exon 9 value is `total − spacer`, which reaches 10. Arm S would then return vectors that
arm E never tries, and C0 would report them as missing for a reason that has nothing to
do with my reading of the code. Arm E and arm S now both use {none, 0..=10} for the zones.
This only widens what is enumerated. No check and no decision rule changes; C5 keeps its
own stated range (`total_cn` ≤ 8, zone values ≤ 6).

## Scope

- K0 here is the table check only. The review also filed "which cluster definition, 21
  or 12" under K0; that is a question about site layout and moves to K1.
- Output goes to `~/cyrius-research/structure-review/k0/` (`report.md`, `vectors.tsv`).
  The outcome is appended to this file in the `result:` commit.

---

## Result (2026-11-11)

Run at code commit `03f3fb2`:
`cargo run --release --example k0_tag_table -- ~/cyrius-research/structure-review/k0`
(exit 0). Output: `~/cyrius-research/structure-review/k0/report.md` and `vectors.tsv`.

**Outcome: C1 lands in its third branch. By the locked rule, the "zone profile against the
call" row is dropped from the minimal table as designed, and the design goes back to the
owner.**

| Check | Measured |
|---|---|
| Runs | arm E 228,096 calls, 193,248 distinct returned vectors, 6,577 with a tag; arm S 2,090,880 calls, 163,968 distinct (vector, tag) pairs |
| C0 | holds: 0 arm E vectors with two tags, 0 arm S pairs missing from arm E |
| Control | vector `cn2` T=4 (2,2,2,2): against its own row `agrees = true`; against the row with exon 9 raised by 1 `agrees = false` |
| C1 | **`N_disagree` = 23 of 28** |
| C2 | one pair of identical rows: `cn2` and `exon9hyb_star5`, both T=4 (2,2,2) |
| C3 | no dead rows |
| C4 | 13 of the 28 tags are also given when a zone is empty |
| C5 | 405 tag names outside the list, from 1,241 complete vectors (total ≤ 8, zones ≤ 6) |
| Counts in the C5 range | 21,609 complete vectors; 2,401 with upstream = total − 2; of all 21,609, 127 get a tag in the list, 1,241 a tag outside it, and 1,033 of the 2,401 get no tag |

The five tags that agree: `star5_star5`, `star5_star5_star68`, `cn2`, `dup_star13`,
`dup_exon9hyb`.

**My prediction was wrong.** I wrote `N_disagree` = 4. It is 23. The review agents and I
had looked only for vectors whose two middle zones differ. Most of the disagreement is in
the exon 9 zone.

**C4 in short.** `cn2` is given with the exon 9 zone empty, T=4 (-,2,2,2), as predicted.
`cn3` to `cn6` are given with both middle zones empty, for example T=5 (3,-,-,3).
`star13intron1` and `star13intron1_star13intron1` are given with the exon 9 zone empty.

### Post hoc reading (not part of the locked check)

Computed afterwards with `~/cyrius-research/structure-review/k0/posthoc.py` on
`vectors.tsv`. These numbers decide nothing; they describe what the 23 are.

- Some vectors the picker accepts cannot exist: a zone with more D6 copies than there are
  gene copies in total, for example `star13_star13` from T=2 (10,0,0,0). Leaving those out
  (every zone ≤ total), `N_disagree` is 22. The outcome does not rest on impossible vectors.
- Of those 22, 18 differ from their row in the exon 9 zone only, and 4 also in a middle
  zone (`star13intron1_star13intron1`, `star13intron1`, `dup_star13intron1`, `cn4`).
- Why the exon 9 zone varies inside one tag (read, `cnv_hybrid.rs:219-244`): the picker
  cancels `exon9hyb` against `star5` and `dup` against `star13`. So at total 5 the tag
  `exon9hyb` is given for exon 9 = 2, 1 and 0, and `star68` for exon 9 = 0 to 5. Checked
  by hand for T=5 (1,3,3,3): events `exon9hyb` ×2 and `star5` ×1, copy check 2+2−1 = 3 =
  upstream, one pair cancels, tag `exon9hyb`.
- One tag has a single possible vector and a row that differs from it: `exon9hyb_star5`,
  picker T=4 (1,2,2,2), table T=4 (2,2,2). That is a wrong table row, not a lossy tag.
- How far the exon 9 column reaches (measured, counted in the data files): the table's
  exon 9 value sets the expected copies for sites at or below 42126611. That is 1 of the
  140 target variants (the exon 9 conversion at 42126611) and 2 of the 19 homology-region
  variants (42126578, 42126605).

### What this means

- A tag is a lossy name for what the picker saw. For 23 of 28 tags it does not say how
  many D6 copies each zone has. Nothing that needs zone copies should be predicted from
  the tag or from `CNVTAG_ENTRIES` alone.
- The picker's own returned vector does carry that information, and it is already in the
  output as `CNV_consensus`.
- Not measured here: how often real samples have a vector that differs from their tag's
  row. That needs sample output, which this check was not allowed to read.

Open for the owner: whether the evidence row is rebuilt on the returned vector, and what
to do with the `exon9hyb_star5` row.
