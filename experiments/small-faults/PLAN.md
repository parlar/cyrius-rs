# Four small faults in the default path

Date: 2026-12-16. Branch `fix/small-caller-faults`, from master `456f715`.
**Status: LOCKED.** The owner approved fixing these four on 2026-12-16. Nothing is merged without the owner.

They came up while checking an outside review of the resolver (the step that picks between several diplotypes on read
evidence). No cut-off, error rate or copy-number rule changes here.

## 1. The faults and the rule for each fix

| # | Fault | Where | Rule after the fix |
|---|---|---|---|
| 1 | Where the two reads of a pair overlap, the resolver counts the same base of the same DNA fragment twice | `diplotype_caller.rs`, `collect_reads_dual_region` | One fragment gives one observation per site. If its reads agree, the higher base quality is kept. If they disagree, the site is no evidence for that fragment. This is already the rule of the phasing step (`SiteObs::merge`) |
| 2 | A read without base qualities (stored as 255) is scored as quality 93, the best there is | same function | Such a read is not used by the resolver. The two other places that read base qualities already treat it as unknown. The whole read is left out, not its bases one by one, because a deletion has no base quality and would otherwise be the only thing still counted |
| 3 | The search for the g.42128936 insertions (`*30`, `*40`, `*58`) counts reads marked as duplicates | `call_variants.rs`, `good_read` | Duplicates are left out, as at every other site (`passing_read`) |
| 4 | The list of exon 9 conversion alleles for two or three converted copies names `*57`, which the star table does not have, and lacks `*36.004` and `*36.005`, which it has | `construct_star_table.rs`, `EXON9GC_ALLELES` | The list holds exactly the star-table rows that carry `exon9gc`. A test ties the two together |

Fixes 3 and 4 make the Rust caller differ from the Python code, which has the same two faults. The Python code is not changed.

### What fix 4 does to the table (worked out before any code, from the star table alone)

| | Two converted copies | Three converted copies |
|---|---|---|
| Variant patterns in the table, before -> after | 210,168 -> 438,441 | 416,574 -> 1,155,507 |
| Old patterns that lose a candidate | 0 | 0 |
| Old patterns that gain one | 857 | 2,103 |
| Of these: one diplotype before, several after | 835 | 2,050 |

So some calls go from one answer to several. Example: `*36.004` + `*36` + `*10` + `*1` has the same variant counts as
`*36` + `*36` + `*10` + `*53`. Today only the second is in the table, so it comes out as the only answer. With one converted
copy the caller already knows both. This is wanted: several are possible, so all are named.

Not touched: the list for a duplication beside one converted copy (`EXON9GC_PAIR_ALLELES`) and the one fixed row for four
converted copies. They hold fixed pairs by design.

## 2. Tests (each is written first and must fail for the right reason)

1. A made BAM with one overlapping pair gives one observation per site, with the higher quality. A pair that disagrees gives
   none at that site. A pair that does not overlap keeps both its sites.
2. A made BAM: a read without qualities gives no observation, not even at a deletion. The same read with quality 30 does.
3. A made BAM with the three sequence patterns: duplicates are not counted, the other reads are.
4. The list equals the star-table rows with `exon9gc`. `*36.004` + `*36` + `*10` + `*10` is found. The example above gives both
   diplotypes. The pinned table sizes become 438,441 and 1,155,507.

The whole test suite must pass after each fix.

## 3. Before and after on the benchmark

**Files.** The 117 benchmark BAMs without NA07056, NA21781 and HG00423, which are never used for a fix: 114.
**Builds.** Master and one after each fix, in the order 1 to 4, each compared with the build before it, in the default
setting. Then master against the last build in settings 2 to 5 of `experiments/six-trust/compare.py`.
**Printed.** Names, key names, and old and new values of Genotype, Filter, Confidence, Call_info and CNV_group where a file
differs. No read counts.

| Step | What may change | Anything else is |
|---|---|---|
| 1 | Only files where the resolver scored the candidates (`Resolver_posterior` filled before or after) | a program fault |
| 2 | Nothing (the benchmark files are expected to have qualities) | a finding; look into it |
| 3 | Only files where the raw count of one of the two insertions changed | a program fault |
| 4 | Only files with two or more converted copies in `CNV_group` | a program fault |

The commit stamp differs in every file and is left out. The report also says how many files **could** have changed at each
step. If that is 0, the benchmark says nothing about that fix, and the report says so.

**Decision rule, fixed now.** A changed Genotype or Filter is neither good nor bad in itself. Every one is listed with the
truth beside it. A right PASS that becomes a wrong PASS is said first. **No fix is changed, tuned or dropped by me because of
what the benchmark shows**: each rule above stands on its own reason. The owner decides on the merge with the list in hand.

## 4. Commits

`plan:` this page. `fix:` one per fault, with its tests. `code:` the comparison program. `result:` the comparison.

## 5. Found on the way, not fixed here

The insertion search counts reads, not fragments: if both reads of a pair hold the sequence, the pair counts twice. Every
other site counts read names once. This is the owner's to add or leave.
