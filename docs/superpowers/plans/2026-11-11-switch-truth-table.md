# Where do the genes really switch? A truth table from assembled haplotypes — Gate Record

> A **gate record**, not an implementation plan. It locks how the table is built, how it is
> checked and what makes it usable, **before** it is built. Commit order: this file (`plan:`)
> → the script (`code:`) → the outcome (`result:`). No read data (BAM) is opened. Nothing in
> `src/` changes.

**Why.** The owner decided (2026-11-11): keep the four zones for the decision; when a zone
does not fit, *describe* where the switch between CYP2D6-type and CYP2D7-type sequence sits,
using a step-finder; test that on samples with known shapes. A test needs to know where the
switch really is. Assembled haplotypes can say that. Today's labels
(`hprc_expected.json`) give only a gene count and an exon-9 count, and no script that made
them survives.

**Principle.** A table is truth only if its source can be rebuilt by a written command, its
reader gives the known answer on the known sequence, and it agrees with an independent copy
where one exists.

**Out of bounds.** Nothing from this table may be used to change the zone-noise plan
(`exp/zone-noise`) or to re-read its results.

---

## Facts this record rests on

| Fact | How I know |
|---|---|
| 117 sites in `cyrius-rs/data/CYP2D6_SNP_38.txt` (sha256 `f46a83811da37e7b…`), columns: chr, CYP2D6 position, CYP2D6 base, CYP2D7 position, CYP2D7 base, annotation. | Read; counted with a script: `sites 117`. |
| At all 115 single-base sites GRCh38 has the file's CYP2D6 base at the CYP2D6 position and the file's CYP2D7 base at the CYP2D7 position. Sites 7 and 8 are strings of 16 and 10 bases, anchored at their leftmost base on the forward strand; GRCh38 matches there too (site 7 lists two CYP2D6 strings; GRCh38 has the second). | Measured: `samtools faidx` per site against `GCA_000001405.15_GRCh38_no_alt_analysis_set.fasta`: `115 ; 115 ; mismatches: []`, both multi-base sites `match True`. |
| CYP2D7 position minus CYP2D6 position is 12,152 for sites 0-3 and 13,657-13,713 for sites 4-116. So the 1.5 kb spacer sits between site 3 and site 4. | Measured, same script. |
| `representation/hprc_vcf/hprc_r2_cyp2d.vcf.gz` (sha256 `7bd19b9b469bc0c9…`, the same hash `exp-H8/PLAN.md` gives): HPRC release 2 Minigraph-Cactus GRCh38 vcfwave VCF, 930 records, chr22:42115069-42154936, 232 samples, phased. | Measured: `bcftools view -H` count; header read. |
| `representation/hprc_vcf/panel_haps.fa` (sha256 `f08a7675e67cf191…`): 464 sequences, `<sample>#1` and `#2` for 232 samples, lengths 24,997 to 81,119. No script that made it was found. | Measured: `.fai`; searched for writers. |
| `HG00097#1` in that file is byte-identical to `samtools faidx GRCh38 chr22:42115000-42155000 \| bcftools consensus -s HG00097 -H 1 <vcf>` (bcftools 1.9). Two other windows tried do not match. | Measured: `identical: YES`, length 39,978. One haplotype only. |
| `representation/asm/loci.fa` (sha256 `421505369647e936…`) holds four sequences cut from real assemblies: `NA18565#1` (129,953 bp), `NA18565#2` (143,649), `HG00423#1` (143,666), `HG00423#2` (129,967). An earlier alignment file there shows gene hits on the forward strand. In the panel the same four are 39,991 / 53,687 / 53,703 / 40,006 bp. | Measured: `.fai` of both files; read `asm/gene_hits.paf`. How the four were cut out is not recorded. |
| Benchmark samples with a panel entry: HG03225, NA18565, NA18959; also HG00423 and HG002. | Measured: `grep` on the `.fai`. |
| minimap2 2.30, bcftools 1.9, samtools 1.23 are installed. | Measured: `--version`. |

## What is built

**B1. Haplotype sequences.** For every sample S of the VCF and h in {1, 2}:
`samtools faidx GRCh38 chr22:42115000-42155000 | bcftools consensus -s S -H h <vcf>`, with
the messages of `bcftools consensus` kept. Also, per haplotype, the number of records in the
window whose allele for that haplotype is missing (`.`).

**B2. Two probes** cut from GRCh38: `Q6` = chr22:42125700-42132300 (covers the CYP2D6
positions of sites 3-116) and `Q7` = chr22:42137850-42146000 (covers their CYP2D7
positions). Sites 0-2 are left out: the caller does not read them.

**B3. Copies.** `minimap2 -x asm20 -c --cs -N 50 -p 0.1` with the two probes as query and
one haplotype as target. Hits shorter than 1,000 aligned bases are dropped. A reverse-strand
hit of 1,000 bases or more marks the haplotype "odd". The anchor of a hit is the target
coordinate where CYP2D6 position 42128000 would fall (`Q6`: probe offset 2,300; `Q7`:
offset 3,842), taken as target start + (offset − query start). Hits whose anchors lie
within 3,000 bases of each other are one **copy**.

**B4. State per site and copy.** For each hit that covers the site's probe offset, the
haplotype's base is read off the `cs` string. Single-base site: `6` if it is the file's
CYP2D6 base, `7` if the CYP2D7 base, `x` otherwise or if the base is deleted. Sites 7 and 8:
the haplotype's string over the probe interval is compared with the file's strings; any
insertion or deletion inside the interval gives `x`. If all covering hits agree, that is the
state; if they disagree, `c`; if no hit covers the site, `-`. The result is a string of 114
characters (sites 3-116) per copy.

**B5. Tail.** A copy has a **7-tail** (spacer present) if one `Q7` hit covers both site 3
and site 4 with no insertion or deletion longer than 500 bases between them, a **6-tail** if
one `Q6` hit does. Neither: "unknown". Both: "conflict".

**B6. Runs.** Only `6` and `7` count ("determined"). A **patch** is a run of at most 2
determined sites of one state with the other state on both sides, or at an end of the
string. With patches read as their surroundings, the number of **switches** is runs minus
1. A copy is `D6` (no switch, all 6), `D7` (no switch, all 7), `hybrid` (one switch; "7>6"
means CYP2D7-type at the exon 9 end and CYP2D6-type at the exon 1 end, "6>7" the reverse),
`tract` (two switches, the middle run being the other state) or `complex` (anything else).
A switch is written as the pair (last determined site of one run, first of the next).
The cut-off 2 keeps the exon 9 conversion (sites 7-8 only) a patch and makes a true hybrid
(sites 3-8, six sites) a switch.

**B7. Per sample.** At each site: CYP2D6-type copies (`6`), determined copies (`6` or `7`),
undetermined copies. Per zone of today's layout (3-8, 9-39, 40-73, 74-116): the smallest and
largest CYP2D6-type count over its sites. The list of switches, tracts and patches.

A sample is **excluded** from the table if either haplotype has a missing allele in the
window, a record skipped by `bcftools consensus`, an "odd" mark, or more than 5 sites with
state `c`.

## Checks and decision rules (locked)

**T0, the source can be rebuilt.** Every one of the 464 sequences of `panel_haps.fa` is
byte-identical to the B1 output. If not all are: the B1 output is used, the panel file is
not, and the number that differ is reported. Reported too: haplotypes with a missing
allele, with skipped records, samples excluded. **If more than 21 of the 210 samples that
have a BAM in `exp-H8/runs` are excluded (10 %), stop: this source is not good enough and
truth must come from the assemblies themselves.**

**T1, the reader gives the known answer.** The GRCh38 window itself is typed as a
haplotype. Required, exactly: two copies; one is `6` at all 114 sites with a 6-tail; the
other is `7` at all 114 sites with a 7-tail; no `c`, `x` or `-`; and for every site the
target coordinate read through the alignment equals the file's CYP2D6 position (first copy)
and CYP2D7 position (second copy). Any miss: stop, the reader is wrong.

**T2, agreement with real assemblies.** The four sequences of `asm/loci.fa` are typed
directly, and the four panel haplotypes of the same names are typed. Required: for each of
NA18565 and HG00423, the two haplotypes agree as a set (same number of copies, same tails,
the same 114-character string for every copy, in order along the haplotype). **Any
difference: stop; the VCF route does not reproduce the assembly, and the table is not
truth.** The differences are reported. Four haplotypes is a small check; it is the only
independent copy on disk.

**T3, agreement with the old labels where they can speak.** For the 148 samples that are
plain by label (`d6_genes` 2, `d7ex9_units` 0, both haplotypes "ref-like"): the share of
their non-excluded haplotypes typed as exactly two copies: one 6-tail copy that is mostly
`6` at sites 9-116 and one 7-tail copy that is mostly `7`, the CYP2D6-type copy at the lower
coordinate. **Required: at least 99 %.
Below: stop; either the reader or the labels are wrong.** Tracts, patches and hybrids found
on these haplotypes do not count against the rule; they are listed (the labels cannot see
them). For all labelled samples, `d6_genes` against the number of copies that are mostly
`6` at sites 9-116 is shown as a table, without a rule (the labels' counting rule is
unknown).

**T4, known samples (reported; one gross-error rule).** HG03225 (`*5/*56` by GeT-RM): one
haplotype must have no copy that is mostly `6`. If not: stop. NA18959 (`*2/*36+*10`),
NA18565 (`*10/*36x2`), HG002 (`*2/*4`) and HG00423 (`*10/*10x2` by GeT-RM, called
`*10/*36+*10` by this caller) are reported as found. They decide nothing. For HG00423 this
follows the owner's standing rule.

**T5, is there enough to test a step-finder?** Among non-excluded samples with a BAM in
`exp-H8/runs`: the number with at least one switch (classes `hybrid`, `tract`, `complex`),
counted by the pair of sites the switch lies between. **A step-finder test on real samples
is possible only if at least 10 samples carry a switch and the switches fall in at least 2
different gaps between sites. Otherwise the answer is: describe a misfit by its zone, and
test a step-finder on planted cases only.**

**Trivial baseline.** The old labels. Reported: how many samples carry something the labels
cannot express (a switch away from exon 9, a tract, a patch).

## The checks must be able to fail

Run by the script, each with its line in the result:

- **Swap.** The two base columns of the site table swapped: T1 must fail.
- **Shift.** Each site given the next site's positions: T1's coordinate test must fail.
- **Planted.** Three made-up haplotypes built from the GRCh38 window, with expected output
  written here: (i) CYP2D7 bases written into the CYP2D6 copy at sites 20-40 → that copy is
  `tract`, switches (19,20) and (40,41), no patch; (ii) CYP2D7 bases at sites 3-8 → `hybrid`
  "7>6", switch (8,9); (iii) CYP2D7 base at site 5 only → `D6` with one patch at site 5.
  Any other output: stop.

## What ends what

- T1 or a planted case fails: the reader is wrong; nothing else is reported.
- T0 (more than 10 % excluded) or T2 fails: no truth table from this source.
- T3 fails: no truth table until the disagreement is explained.
- T5 not met: no real-sample test of a step-finder; the description stays "the zone".

## What this cannot say

- Whether an assembly is right. A collapsed or mis-joined assembly gives a wrong row; only
  T2's four haplotypes are checked against a second copy, and those are also assemblies.
- Anything about a switch inside a stretch where the two genes are the same: the table
  gives the pair of sites it lies between, never a base position.
- Sites 0-2, and anything outside chr22:42115000-42155000.
- Star alleles. Only the CYP2D6-type or CYP2D7-type state at the 117 sites is read.
- How reads behave. No BAM is opened.

## What I expect, written before running

PREDICTED (not run):

- T0: all 464 identical; a few haplotypes with missing alleles (CHM13 among them); under 10 %
  of samples excluded. I have seen one haplotype rebuild; the rest is a guess.
- T1 and the three planted cases pass; both mutants fail.
- T2: this is the one I am least sure of. vcfwave breaks large alleles into pieces, and both
  samples carry an extra copy. I put 60 % on full agreement.
- T3: at least 99 %.
- T5: the 33 samples with an exon-9 unit by label will mostly show a switch between sites 8
  and 9, or only a patch at sites 7-8. Switches elsewhere: fewer than 10 samples. So I expect
  the "at least 2 different gaps" clause to be the one that decides, and I do not know which
  way.
- HG00423: not predicted.

## Amendment 1 (2026-11-11, before any HPRC haplotype was typed)

The script's self-test runs on GRCh38 and on made-up haplotypes only. Its first run found
three faults in this record's definitions. No HPRC haplotype had been typed (only the one
byte comparison listed under "Facts"). No check T0-T5 and no pass mark changes.

1. **B3, a third related gene is in the window.** GRCh38 has CYP2D8P at about
   chr22:42149885-42153544. The `Q6` probe hits it (3,713 aligned bases), so the reference
   itself gave three copies and T1 could never pass. Measured on that run: minimap2's
   gap-compressed divergence (`de`) is 0.094 for that hit, 0.042 for a CYP2D6 probe on
   CYP2D7 or the reverse, 0 for a probe on its own gene. **Change: hits with `de` above
   0.065 are dropped.** The number of hits dropped per haplotype is added to the T0 report
   (information only).
2. **B4, the other gene's probe misreads sites that sit next to a gap.** On GRCh38, read
   through the other gene's probe, site 64 has an 8-base gap 2 bases away and the base read
   is 8 bases off; site 7 has gaps inside its 16-base string. **Change: a hit's call at a
   site is *clean* if the hit has no insertion or deletion within 20 bases of the site (for
   sites 7 and 8: within 20 bases of either end of the string). If at least one covering hit
   is clean, only clean calls count; if none is clean, all covering calls count. Agreement
   gives the state, disagreement gives `c`.** T1's coordinate test is on the calls that
   count.
3. **B6, the patch rule contradicted planted case (iii).** As written, a flip at site 5
   also made sites 3-4 a "patch" (a 2-site run at the end of the string), although they have
   the state of the gene around them; the expected output said one patch, at site 5.
   **Change: runs of at most 2 determined sites are set aside. The remaining runs, merged
   when neighbours have the same state, are the segments; switches = segments minus 1. A
   set-aside site is a patch only if its state differs from the segment it lies in (between
   two runs of one segment, or beyond the outer end of the first or last segment). Set-aside
   sites that lie between two different segments belong to the switch interval and are not
   patches. A switch is the pair (last site of one segment, first site of the next).** The
   three planted cases keep their expected output.

## Scope

Output goes to `~/cyrius-research/structure-review/switch-truth/`. The script is
`experiments/switch-truth/switch_truth.py`. The step-finder test itself, and any use of
reads, is a later record.

---

## Result (2026-11-11)

Run at code commit `9a0dd50`:
`python3 experiments/switch-truth/switch_truth.py run ~/cyrius-research/structure-review/switch-truth`
(exit 0). Output there: `report.md` (sha256 `e7d2b791958dc5a4…`), `copies.tsv` (`837f15bb6040da67…`),
`sample_sites.tsv`, `sample_zones.tsv`, `switches.tsv`, `t0_source.tsv`, `haps.fa`.

**Outcome: every locked check passes or is met. The table is usable as truth, with the
limits below.**

| Check | Measured |
|---|---|
| Self-test | T1 PASS: 2 copies on GRCh38, 114 of 114 sites each, 210 coordinate projections per copy, 0 off. Swap mutant: T1 fails. Shift mutant: coordinate test fails (209 of 210 off). Planted (i), (ii), (iii): PASS. |
| T0 | 464 haplotypes rebuilt. **Only 198 are byte-identical to the stored `panel_haps.fa`**, so by the rule the rebuilt sequences are used. 23 haplotypes with a missing allele, 9 with a record skipped by `bcftools consensus`, 0 odd. 19 samples excluded; 17 of the 210 with a BAM (limit 21): continue. |
| T2 | **PASS.** NA18565 and HG00423: real assembly and VCF route give the same copies, tails and 114-character strings on all four haplotypes. |
| T3 | **PASS.** 302 of 302 haplotypes of plain-labelled, non-excluded samples are [6-tail mostly-6 copy, 7-tail mostly-7 copy]. |
| T4 | HG03225: haplotype 1 has no CYP2D6-type copy (rule holds). The others are reported below. |
| T5 | **MET.** 193 usable samples; 30 carry a switch; 2 different gaps: sites 8\|9 in 25 samples (43 copies), sites 73\|74 in 5 samples (6 copies). Tracts: 0. Samples with a patch: 54. |
| Baseline | 59 of 193 usable samples carry something the old labels cannot express (almost all are single-site patches). |

**My predictions.** T0 "all 464 identical": **wrong**, 198. T1, mutants, planted: right. T2
(60 %): passed. T3: right. T5 "fewer than 10 samples with a switch away from sites 8|9":
right (5), and the two-gaps clause was met by exactly those 5.

**Known samples, as found (they decide nothing).**

- NA18959 (`*2/*36+*10`): one haplotype with a plain copy, the other with a plain copy plus a
  copy that is CYP2D7-type at sites 3-8 and CYP2D6-type from site 9, with a spacer tail.
- NA18565 (`*10/*36x2` by GeT-RM; this caller prints both `*36/*36+*10` and `*10/*36x2`):
  haplotype 1 has one gene with CYP2D7-type exon 9 only (sites 7-8, no spacer tail);
  haplotype 2 has a plain copy plus a copy that is CYP2D7-type at sites 3-8 with a spacer
  tail. Real assembly and VCF route agree.
- HG002: two plain haplotypes.
- HG00423 (`*10/*10x2` by GeT-RM; this caller says `*10/*36+*10`): the extra copy is
  CYP2D6-type at exon 9 (sites 7-8) and CYP2D7-type only downstream of it (sites 3-6), with
  a spacer tail; the switch lies between site 6 and site 7. Real assembly and VCF route
  agree. Looked at; decides nothing here.

### Post hoc (not part of the locked checks; decides nothing)

Scripts were run inline against the outputs; numbers are from those runs.

- **The stored panel against the rebuilt sequences.** The 266 that differ are 1 to 16
  bases shorter in the stored file (2 bases in 116, 5 in 65, 4 in 48). Typed copies, tails
  and strings are the same in all 266. So the difference does not reach the table. Why the
  stored file differs is not found.
- **States.** Over all copies of all 464 haplotypes: 58,108 `6`, 53,576 `7`, 32 `x`, 4 `c`.
- **CYP2D8P.** The 3,660-base stretch chr22:42149885-42153544 is found exactly once (at
  least 3,000 bases aligned, at most 2 % different) in each of the 464 haplotypes. The
  "hits dropped" count of T0 (0 in 59 haplotypes, 1 in 405) is therefore a reporting
  difference of the aligner, not a missing gene.
- **Where the switches are.** Among usable samples every switch is "7>6" (CYP2D7-type at
  the exon 9 end). Sites 8|9 and 73|74 are both borders of today's zones. **No usable
  sample has a switch inside a zone.** Over all 232 samples there are three more: HG00290
  (73|74, "6>7"; excluded, missing alleles), HG00423 and HG02080 (6|7, inside zone 3-8;
  HG00423 has no run in `exp-H8`, HG02080 is excluded).
- **Uneven truth inside a zone** comes from single sites: site 5 (28 usable samples carry
  the CYP2D7 base on a CYP2D6-type copy), site 71 (27 usable samples have a copy with
  neither base), then sites 56, 9, 76, 79 (5 to 7 samples each) and a few singletons.

### What this means

- The table can serve as truth for where a switch sits, to the pair of sites, on 193
  samples with reads on disk.
- **A step-finder cannot show any gain on these samples**: all 30 switches lie on borders
  the zones already have. A real-sample test could only check "the right border". The one
  usable-quality case of a switch inside a zone is HG00423, a benchmark relative.
- So "describe a misfit by its zone" is, on this evidence, as good as a step-finder for
  what occurs in 193 assembled people. The case for a finer split rests on one structure:
  the switch between sites 6 and 7 (downstream of exon 9), which is what the display split
  3-6 | 7-8 would show.
- Not measured here: anything about reads.

Open for the owner: whether to drop the step-finder test and keep "report the zone" plus
the 3-6 | 7-8 split, or to test a step-finder on planted cases.

### Post hoc 2: how common each shape is, and what a 3-6 | 7-8 split costs (2026-11-11)

Not part of the locked checks. No check or threshold of this record was changed.

**Shapes.** A sample's shape is the list of copies on its two haplotypes (`copies.tsv`).
Usable samples only: 213 of 232. (The 193 of T5 also required reads on disk; this count
does not.)

| Shape | Samples | Share |
|---|---|---|
| one CYP2D6-type and one CYP2D7-type copy on both haplotypes | 151 | 70.9 % |
| hybrid with the switch at sites 8\|9 (`*36` type), 1 to 3 per haplotype, on one or both | 29 | 13.6 % |
| one extra CYP2D6-type copy on one haplotype | 13 | 6.1 % |
| no CYP2D6-type copy on one haplotype | 12 | 5.6 % |
| hybrid with the switch at sites 73\|74 (`*68` type), 1 or 2 | 5 | 2.3 % |
| extra copy on one haplotype, none on the other | 1 | 0.5 % |
| hybrid with the switch at sites 6\|7 (HG00423) | 1 | 0.5 % |
| CYP2D6-type copy with CYP2D7-type bases at sites 7 and 8 only, CYP2D6-type tail (NA18565; its other haplotype carries a `*36`-type hybrid) | 1 | 0.5 % |

Only the last two rows differ between sites 3-6 and sites 7-8: **2 of 213 samples**. Both
are EAS: 2 of 41 EAS samples, 0 of the other 172 usable samples (164 with another
population label in `noise/cohort_candidates.tsv`, 8 with none). Among the excluded
samples HG02080 carries the 6|7 hybrid as well. HG00423's father is HG00421 (same file),
the sample the caller's exon 9 rule was relaxed for.

**Cost of the split, gene-blind.** Same counting as the zone-noise design stage
(`gene_blind_counts.py`: distinct fragments covering at least one site of the cell at
either locus, thinned to 30x; no base is read). Script and output:
`switch-truth/work_posthoc/gb_split.py`, `gb_split147.tsv`. Control: the re-counted cell
3-8 equals the stored design-stage count in 147 of 147 samples.

| Cell | Mean | Median | Lowest tenth | Min | Max | Samples with 144 or more |
|---|---|---|---|---|---|---|
| sites 3-8 | 218.5 | 219 | 199 | 179 | 251 | 147 of 147 |
| sites 3-6 | 139.9 | 141 | 123 | 112 | 166 | 56 of 147 |
| sites 7-8 | 83.2 | 81 | 73 | 58 | 108 | 0 of 147 |

A mean of 4.6 fragments per sample touch both halves. The owner's bar in the zone-noise
record (a one-copy step is at least 6 noise-widths) needs 144 fragments even with ideal
counting noise. So at 30x sites 7-8 cannot be a row that removes PASS, and sites 3-6 only
in a minority of samples. These counts were not used to change the zone-noise record.

**Already in the caller.** Sites 7 and 8 are read on their own today (`EXON9_SITE1`,
`EXON9_SITE2` in `cyrius-rs/src/main.rs`; `call_exon9gc`), and `get_cnvtag` uses that call
to override the first zone (`cyrius-rs/src/caller/cnv_hybrid.rs`, the `exon9gc` branch).
The review already records that this call scored 0.879 against its 0.88 gate in HG00423
(`structure-review/REVIEW.md`, section 9 question 1).

### Owner decision (2026-11-11)

- **The step-finder test is dropped.** A structure that fits no tag is described by its
  zones.
- **Exon 9 (sites 7-8) and "after exon 9" (sites 3-6) are shown as two display rows**,
  built on the exon 9 call the caller already makes. They cannot remove PASS.
- Not decided here and still open: whether an exon 9 call close to its gate should lose
  plain PASS (`REVIEW.md` section 9 question 1).
