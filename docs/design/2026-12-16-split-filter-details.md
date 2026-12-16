# Split the Filter: details for the build plan (2026-12-16)

Companion to `2026-12-16-split-filter.md`, the design page. Read that one first: it has the proposal, the limits
and the two questions for the owner. This page has the code places, the full tables and the tests in full.
The design was agreed on 2026-12-16 (Q1 = A, Q2 = A). Nothing is built yet, nothing was run on real files. Where the
build plan (`docs/superpowers/plans/2026-12-16-split-filter.md`) departs from this page, the plan says so and the plan holds.

Section numbers are the same on both pages. Sections 1, 4, 5, 9, 11 and 12 are only on the design page; section 13
is only here. Code facts are from reading master 456f715; paths are `cyrius-rs/src/...`, written `src/...`.
Where something was not opened, the page says "not checked".

## 2. What PASS means elsewhere

Checked by the design author on 2026-12-16 in sources downloaded from GitHub master (not re-opened by this
page's author beyond the quoted lines).

VCF 4.3 (https://github.com/samtools/hts-specs/blob/master/VCFv4.3.tex):
- Line 358, `FILTER`: "PASS if this position has passed all filters, i.e., a call is made at this position.
  Otherwise ... a semicolon-separated list of codes for filters that fail." `.` means filters were not applied.
  Every failed filter is listed.
- Line 486, `FT`: "Sample genotype filter indicating if this genotype was 'called' (similar in concept to the FILTER
  field)." A second, per-sample layer.
- Line 490, `GQ`: "Conditional genotype quality, encoded as a phred quality -10log10 p(genotype call is wrong,
  conditioned on the site's being variant)." A number, not a label.
- Line 66, the spec's own example: site 20:1110696 has `FILTER` = `PASS` and its second sample has `GQ` 2
  (`2|1:2:0:18,2`). So the spec's own example shows `PASS` at the site with a weak genotype in one sample.

GATK:
- `VariantFiltration.java` (`.../walkers/filters/`): line 34 "Records are hard-filtered by changing the value in
  the FILTER field to something other than PASS". Lines 155-158: genotype filter expressions on FORMAT fields
  (for example `GQ < 5.0`) set the sample-level `FT` tag, "this does not affect the record's FILTER tag".
  Lines 234-237: `--set-filtered-genotype-to-no-call` turns filtered genotypes into `./.`.
- `CalculateGenotypePosteriors.java` (`.../walkers/variantutils/`): a separate, opt-in tool. It uses priors from
  population callsets; line 77: "Genotypes and GQ assigned according to these posteriors (note that the
  original genotype and GQ may change)"; posteriors go to `PP` (line 76). It is a second step, not part of `FILTER`. That this holds for every GATK
  tool was not checked.
- htsjdk `GenotypeLikelihoods.java` lines 208-230 (`getGQLog10FromLikelihoods`): `GQ` is the gap between the
  chosen genotype and the best other genotype, so a tie gives `GQ` 0.
- `Tranche.java` (`.../walkers/vqsr/`): filter names `VQSRTranche<model><from>to<to>` (lines 102-104); the
  numbers are truth sensitivity, measured as calls at truth sites (lines 67, 220). The VQSR tranche filter's
  cut is set against truth data (other GATK filters: not checked).

So in GATK/VCF: (a) the site filter lists every failed filter; (b) the per-sample genotype layer is separate
and has its own filter (`FT`) and a number (`GQ`). Two single-tool facts are not generalised: the VQSR tranche
cut is set against truth, and `CalculateGenotypePosteriors` is a separate opt-in tool that uses priors.

Other star-allele callers (earlier reading, 2026-12-15, mostly checked, not re-checked today): Cyrius and
DRAGEN's star-allele caller use one categorical `Filter` with `PASS` as the leftover and no score. Aldy prints a
confidence per solution. StellarPGx, PyPGx and PharmCAT have no `PASS` and no call-level score.

## 3. What PASS means here today

By code reading only. Nothing below was counted on any sample.

**The README definition** (`README.md:297`): `PASS` = "Single diplotype, exact star-table match, no QC flag."
Contract rule 1 says something stronger: "PASS only if exactly one listed genotype is still possible given all
counts, and every judged site fits it." The caller has no rule-out step in its call path, so its `PASS` is a
table lookup, not that statement.

**The chain.** `Filter` is built in seven steps; each later step looks at the current value:

| Step | Where | What it can write | Gate on the current value |
|---|---|---|---|
| 1. core label | `src/caller/genotype_filter.rs:4-26`, called at `src/main.rs:1407-1418` | `More_than_one_possible_genotype` (`;` in call), `Not_assigned_to_haplotypes` (no `/`), `LowQ_high_CN`, `Unknown_sites_unmatched`, `Unknown_sites_resolved`, `Fuzzy_match`, else `PASS`; first match wins | none |
| 2. spacer (opt-in) | `src/main.rs:1429-1465` | `Spacer_CN_inconsistent` | current is `PASS`, `Fuzzy_match`, `Unknown_sites_unmatched` or `Unknown_sites_resolved` |
| 3. consistency (opt-in) | `src/main.rs:1468-1492`, `src/caller/consistency.rs` | first failing of `crossing_flag` (never fires: `check_crossing_fraction` always returns `None`), `Conversion_map_chimeric_in_cn2`, `Allele_mismatch_rate_<N>pct`, `Allele_balance_deviation_<N>pct` | same four labels, so a spacer label blocks it |
| 4. MAD | `src/main.rs:1724-1736`, `src/depth_calling/bin_count.rs:319-329` | `LowQ_coverage_MAD` when `Coverage_MAD` > 0.11 | current is exactly `PASS` |
| 5. multimapper header | `src/main.rs:1743-1763`, `bin_count.rs:309-317` | `Multimapper_depleted` | `PASS`, `Fuzzy_match`, `Unknown_sites_unmatched`, `Unknown_sites_resolved` |
| 6. zone (opt-in) | `finish_call`, `src/main.rs:229-264`, `src/caller/evidence.rs:745-770` | `Upstream_zone_misfit` | exactly `PASS` |
| 7. confidence | `src/main.rs:207-226`, `src/caller/confidence.rs:172-182` | reads the final label: `PASS` 1.0, `More_than_one_possible_genotype` 0.7, `Fuzzy_match` 0.6, `LowQ_high_CN` 0.4, `Not_assigned_to_haplotypes` 0.2, null 0.5, any other label 0.5 | none |

Consequences, from the gates above:
- **Only the first reason is shown.** A call that is fuzzy and from a multimapper-dropped BAM shows only
  `Multimapper_depleted`. A call with high MAD and a rare-allele pick shows only `LowQ_coverage_MAD`.
- **Data checks are hidden on calls that are already not PASS.** On a `;` call, `LowQ_high_CN`, the spacer
  check, the consistency checks, MAD and the zone filter are never shown, though their inputs exist.
- **Spacer and consistency labels overwrite** `Fuzzy_match` and `Unknown_sites_*` (the old reason is lost).
- **No genotype quality (GQ).** `Confidence` (0-1) is a weighted mix of six signals scaled by the label
  (`README.md:309`); it is not a probability that the call is right.

**Choices that hide inside `PASS`** (they can end in `Filter` = `PASS`; none writes a label):

| Route | Code | Visible today? |
|---|---|---|
| rare-allele list, `*34`, `*39`, `*4.009`, `*139` (substring test) | `src/caller/match_star_allele.rs:19`, `get_star` `:170-196` | `Call_info` = `pick_common_allele` |
| `*68` path takes the last entry of the try list | `match_star_allele.rs:299-304` (`call_star68_cn1`), `:388-394` (`call_star68`) | writes the same `Call_info` as the rare pick; NOT told apart by any field |
| cn2 phase rules (`*1/*32` vs `*27/*41`; `*119/*2` vs `*1/*41`): two fixed pairs, decided by read-backed phasing | `apply_cn2_phase_rules`, `match_star_allele.rs:876-895`, called at `:1108-1117` | no marker; `Call_info` stays `more_than_one_match` |
| read-backed phasing (`phase_disambiguate`, default on) | `src/main.rs:1327-1356`, `src/caller/phase_disambiguate.rs` | `Resolved_by` = `fragment_phase` (`main.rs:1352`) |
| likelihood resolver narrowing a `;` call (`RESOLVE_MARGIN` 0.10, never calibrated) | `src/main.rs:1362-1405`, `src/caller/resolver.rs:11-63` | `Resolved_by` = `resolver` (`main.rs:1392`), `Resolver_posterior` |
| add-one-copy retry | `retry_add_one_copy`, `match_star_allele.rs:905-944`, called `:1074-1090` | `Repair` block (`kind: add_one_copy`); `Filter` stays `PASS` when no sites are unknown (`README.md:348`) |
| direct CNV-tag genotypes (`*5/*5`, `*13/*13`, `*5/*68`) | `match_star_allele.rs:6-13`, `:965-976` | PASS with no variant evidence; empty `Variants_called` |
| fixed arrangement rules | `get_final_call_clean`, `match_star_allele.rs:413-760` (e.g. spacer-CN rules near `:553-585`, `:625-632`) | none |
| weak per-site copy-count rounded to `min(cn1, cn2)`; min-read veto | `src/depth_calling/copy_number_call.rs:14`, `:27-29`, `:168-206` | none |
| `update_variants` adds copies before matching | `match_star_allele.rs:761` (`update_variants`; end line not checked) | none |
| unknown sites with a unique masked result | `match_star_allele.rs:985-987` and neighbours | both unknown-site flags are false; only `Uncallable_target_sites` (`main.rs:1816`) shows it |

Of these, the first six are the ones this page makes visible (section 6). The last five are named as limits in
section 9, not marked.

## 6. The two fields in full

### 6.1 Placement and flag

- Flag `--split-filter`, off by default, kebab-case like `--zone-filter`. Help text starts with a class tag
  (a test enforces it, `src/main.rs:2684-2705`): `[JSON BLOCK ONLY]`. It adds two JSON keys and changes no call
  and no `Filter`.
- JSON only. No TSV column. The TSV header (`src/main.rs:1932`) has never changed under any flag; adding a
  column would be the first. Proposal: not now. README says "no TSV column", as for `--diplotype-list`
  (`README.md:313`).
- Key place: after the optional blocks (`Candidate_ranking`, `Evidence`, `Diplotype_list`, `src/main.rs:1867-1896`)
  and before the four trust keys, which `insert_trust_keys` (`main.rs:588-594`) always puts last
  (pinned by `the_trust_keys_come_after_every_existing_key`, `main.rs:2261`). Order: `Data_filter`, then
  `Genotype_filter`. Without the flag the keys are absent (not `null`).
- `Flags` gets one more key `split_filter` (always present; `false` by default): `FeatureFlags`
  `src/types.rs:515-548`, `feature_flags` `main.rs:167-188`. This is rule 8's one allowed exception.
- Naming: the Rust function `genotype_filter()` (`src/caller/genotype_filter.rs:4`) and the local variable
  in `main.rs:1309` already use that word for the core label. The new JSON key `Genotype_filter` is
  unrelated to them. The build should name the new Rust code differently (for example `split_filter`) to avoid
  two meanings.
- `Confidence` keeps reading the old `Filter` and does not change (T2).
- Where the inputs live (a build fact, not a design choice). The `Data_filter` inputs sit in two scopes and
  most do not reach the finished `D6Call`. Reasons 1-8 (unknown-site flags, `is_fuzzy`, spacer and consistency
  outcomes, `snp_d6`, `snp_d7`, `var_*`) are computed inside `d6_star_caller` (`main.rs:1307-1318`,
  `main.rs:1429-1492`). The `D6Call` literal (`main.rs:1550-1590`) has no unknown-site, `snp_*` or `is_fuzzy`
  field; it carries only `coverage_mad` and `high_cn_low_confidence`. MAD and the header check (reasons 9-10,
  12) run later in `main()` (`main.rs:1728-1763`); the zone reasons (11, 13) run in `finish_call`
  (`main.rs:229-264`). So the build adds new `D6Call` fields: one `Vec` of reasons 1-8 built inside
  `d6_star_caller`, and the choice markers (6.3). `main()` appends reasons 9-10 and 12 after the header step,
  and `finish_call` appends 11 and 13. The build plan names the fields.

### 6.2 `Data_filter`

Value: `PASS`, or reasons joined by `;`, in this fixed order (the order of the checks in the code), each at
most once. `null` when `Filter` is `null`.

| # | Reason | Fires when | Code | Computed for every call today? | Under the flag |
|---|---|---|---|---|---|
| 1 | `LowQ_high_CN` | total-CN GMM gave no state and normalised depth > 7.5 (`HIGH_CN_DEPTH_THRESHOLD`) | flag set at `main.rs:764-766`; used `genotype_filter.rs:16` | flag exists for every call that gets past depth; only SHOWN behind the `;` and no-`/` branches | read the flag directly for every call that has a genotype |
| 2 | `Unknown_sites_unmatched` | target sites could not be dosed and the masked lookup gave `no_match` | `match_star_allele.rs:985-987`, `:1007-1009`, `:1065-1067`, `:1130-1132`; `genotype_filter.rs:17` | computed for every call that reaches `match_star`; NOT for the four direct tags (hard false, `:965-976`) | read the flag; direct tags: not applicable, flag false |
| 3 | `Unknown_sites_resolved` | masked lookup kept more than one main-allele candidate (`unknown_sites_ambiguous`) | same places; `genotype_filter.rs:19` | today shown only when the final call has no `;`; when a `;` remains the unknown-site information is lost | shown whenever the ambiguous flag is true, whether or not a `;` remains. `Genotype_filter` does not depend on this flag: it comes from the choice markers and the call string only (6.3, 6.4) |
| 4 | `Copy_added_to_match` (new) | the depth copy number gave no match and `retry_add_one_copy` added a copy and got one answer | `match_star_allele.rs:905-944`; visible as `star_called.repair.is_some()` (`Repair` JSON, `main.rs:571-582`) | visible for every call | new reason, from the existing `repair` value; no new marker |
| 5 | `Spacer_CN_inconsistent` | `--spacer-cn-check` on, `total_cn - spacer_cn` differs from the table value for the CNV group | `main.rs:1429-1465` | gated on the four-label set | run for every call with a genotype whose inputs exist; flag off: not run, no reason |
| 6 | `Conversion_map_chimeric_in_cn2` | `--consistency-check` on, cn2 call with at least 3 windows high and 3 low | `consistency.rs:88` | gated, and blocked by a spacer label | run for every cn2 call; uses only `snp_d6`, `snp_d7` and the tag, not the genotype |
| 7 | `Allele_mismatch_rate_<N>pct` | `--consistency-check` on, more than 50 % of defining variants of an allele have VAF < 0.05 | `consistency.rs:169` | gated | needs ONE diplotype string: Data_filter runs it only when the call has no `;`, by design. On a `;` string the check would run but fuse names (`parse_alleles` splits only on `/` and `+`, `consistency.rs:179-199`; a name not in the table is skipped, `:105-122`), so the rate would use only part of the alleles. That call is already not PASS in `Genotype_filter` |
| 8 | `Allele_balance_deviation_<N>pct` | cn2, `total_cn` 4, mean deviation of het VAF from 0.5 above 0.30 | `consistency.rs:298` | gated | same as 7; here the check returns `None` on a `;` call (`haplotypes.len()` must be 2, `consistency.rs:211-250`) |
| 9 | `LowQ_coverage_MAD` | `Coverage_MAD` > 0.11 | `main.rs:1724-1736` | gated on exactly `PASS` | `coverage_mad` is on every call; compare directly |
| 10 | `Multimapper_depleted` | header `@PG` shows `novoalign` without ` -r `, or `samtools view` with ` -q N`, N >= 1 | `bin_count.rs:286-300` | the header test runs for every call (`Header_drops_multimappers` in JSON); the label is gated | read the value directly |
| 11 | `Upstream_zone_misfit` | `--zone-filter` on, row `zone_D43` judged and `does_not_fit` | `evidence.rs:745-770`, `main.rs:229-244` | gated on `PASS`; the evidence block is already computed for every call when the flag is on (`main.rs:256`) | read the row; it can only be judged for plain calls (`evidence.rs:507-540`), so it never fires on others |
| 12 | `Header_unreadable` (new) | the BAM header could not be read a second time, so `Header_drops_multimappers` is `null` | `main.rs:1743-1748` | today silent: `null` in JSON and no downgrade | new reason; see section 8 |
| 13 | `Evidence_error` (new) | `--zone-filter` on and the evidence code returned `status: error` | `main.rs:281-310` (`status: error` JSON at `:309`) | today silent: `Filter` unchanged | new reason; see section 8 |

`crossing_flag` is not listed because it can never fire (`consistency.rs`, `check_crossing_fraction` returns
`None` and only logs). It is left out and the page says so; the build does not add it.

What is NOT a reason, and why: `Fuzzy_match` is a genotype reason (6.3). A consistency sub-check that has too
little data (fewer than 3 windows, no allele with 5 reads, fewer than 2 het sites, or a non-cn2 call) returns
`None` and counts as "not applicable", not as a failure. It is silent today and stays silent; this is a limit
(section 9). The four direct-tag calls have no variant data, so checks 5-8 cannot run on them; they report
nothing.

When several reasons fire, all are listed. Because the old chain showed only one, the new field can show
reasons the old one hid. That is the point.

### 6.3 `Genotype_filter`

Value: `PASS` only if the reads left exactly one diplotype (the final call has one `/` pair and no `;`) and no
choice step and no fuzzy match was used. Otherwise reasons joined by `;` in this fixed order. `null` when
`Filter` is `null`.

| # | Reason | Fires when | Visible at the point labels are set (`main.rs:1407`)? |
|---|---|---|---|
| 1 | `More_than_one_possible_genotype` | final call contains `;` | yes, the call string (`genotype_filter.rs:11`) |
| 2 | `Not_assigned_to_haplotypes` | final call has no `;` and no `/` | yes, the call string (`genotype_filter.rs:13`) |
| 3 | `Fuzzy_match` | `Call_info` starts with `fuzzy_match` | yes, `is_fuzzy` (`main.rs:1315-1318`). Note: a fuzzy tie narrowed by the resolver still reads `Fuzzy_match` today because `is_fuzzy` is taken before the resolver runs; phase and cn2 rules never run on fuzzy calls (both need `more_than_one_match`) |
| 4 | `Chosen_by_frequency` | `Call_info` = `pick_common_allele` from the rare-allele list (`match_star_allele.rs:170-196`), or from the `*68` route when exactly one distinct non-rare call remained | rare-list route: yes (`Call_info`). `*68` routes: NEEDS A MARKER, because both the non-rare pick and the last-entry pick write the same `Call_info` (`:294`/`:301`, `:383`/`:391`) |
| 5 | `Chosen_by_rule` | the `*68` route took `hap_list.last()` (`:299-304`, `:388-394`): a fixed order, no read evidence | NEEDS A MARKER, set at `:301` and `:391` |
| 6 | `Chosen_by_reads` | `Resolved_by` is `fragment_phase` (read-backed phasing, `main.rs:1352`) or `resolver` (`main.rs:1392`); or a cn2 phase rule removed a candidate (`:876-895`). That rule acts only when read-backed phasing gives positive evidence, and does nothing when they do not (`:870-875`) | first two: yes, `resolved_by`. cn2 rule: NEEDS A MARKER, set in `apply_cn2_phase_rules` when `retain` removes a candidate. Without it the only way is inference (cn2 + `more_than_one_match` + no `;` + `resolved_by` none), which duplicates matcher logic and is not used |

Notes:
- Reasons 1 and 2 cannot both fire. Reasons 4-6 can co-occur with each other and with 1 (a resolver pass can
  narrow a `;` call and still leave a `;`; `main.rs:1391` marks `resolver` whenever the `;` count drops).
- "Marker" means a small internal value added to the matcher's result (for example a `Vec<&'static str>` of
  choice names on `star_called`). It changes no output when the flag is off (T1) and no output other than the
  two new fields when on (T2). One marker field with three values is needed: `*68` last-entry, `*68`
  non-rare pick, and cn2 rule removed a candidate. The `*68` non-rare pick needs
  its own value because it shares `Call_info` = `pick_common_allele` with the last-entry pick. The
  `pick_common_allele` string alone therefore does not decide the reason: it is written by the rare-allele
  route (`Chosen_by_frequency`) and by both `*68` routes (`match_star_allele.rs:299-304`, `:388-394`).
- `Chosen_by_reads` is not a `PASS` (Q1, answered A).
- The rare-allele list can also shorten a call that still has several diplotypes (`match_star_allele.rs:170-196`:
  rare ones dropped, two or more left, `Call_info` = `more_than_one_match`). The call is then not `PASS`, but
  nothing says that the list is shorter than what fits. Not marked here; a limit (section 9).
- Unknown sites (decided on this page): `Unknown_sites_resolved` maps to `Data_filter` only (reason 3).
  `Genotype_filter` is then built from the call string and the choice markers alone, as for any call: a
  `Chosen_by_*` reason if a marked step narrowed the set, `More_than_one_possible_genotype` if a `;` remains,
  `PASS` if neither. The ambiguous flag is set from the match result's `star_call.len() > 1`
  (`match_star_allele.rs:985-987`, `:1007-1009`, `:1065-1067`, `:1130-1132`) before any later step. A `;` set
  can also collapse to one name with no marked step: `get_final_call_clean` removes duplicate candidates
  (`match_star_allele.rs:445-448`), and nothing marks that. In that case `Data_filter` has
  `Unknown_sites_resolved` and `Genotype_filter` is `PASS`. This is a hidden route, stated as a limit
  (section 9); whether it is reachable was not checked. It gets a T4 case.
- No other reason names are added. In particular `Chosen_by_rule` does not cover the fixed arrangement rules
  (`get_final_call_clean`) or the direct tags; they are limits (section 9).

### 6.4 Today's label or route to the new fields

| Today (`Filter`, or hidden route) | `Data_filter` | `Genotype_filter` |
|---|---|---|
| `PASS`, nothing hidden | `PASS` | `PASS` |
| `More_than_one_possible_genotype` | other checks that ran | `More_than_one_possible_genotype` |
| `Not_assigned_to_haplotypes` | other checks that ran | `Not_assigned_to_haplotypes` |
| `LowQ_high_CN` | `LowQ_high_CN` (and others) | whatever the genotype layer says (often `PASS`) |
| `Unknown_sites_unmatched` | `Unknown_sites_unmatched` | `PASS`, or `Fuzzy_match` if the lookup was fuzzy |
| `Unknown_sites_resolved` | `Unknown_sites_resolved` | from the call string and markers as for any call: a `Chosen_by_*` reason if a marked step narrowed the set, `More_than_one_possible_genotype` if a `;` remains, else `PASS` (collapsed duplicates, 6.3) |
| `Fuzzy_match` | other checks that ran | `Fuzzy_match` |
| `Spacer_CN_inconsistent` | `Spacer_CN_inconsistent` | what step 1 would have said |
| `Conversion_map_chimeric_in_cn2`, `Allele_*` | that label | what step 1 would have said |
| `LowQ_coverage_MAD` | `LowQ_coverage_MAD` | what step 1 would have said |
| `Multimapper_depleted` | `Multimapper_depleted` | what step 1 would have said (`PASS`, `Fuzzy_match` or an unknown-site genotype half) |
| `Upstream_zone_misfit` | `Upstream_zone_misfit` | `PASS` (the zone filter acts only on `PASS`) |
| `null` | `null` | `null` |
| `PASS` + add-one-copy retry | `Copy_added_to_match` | `PASS` |
| `PASS` + rare-allele pick | `PASS` | `Chosen_by_frequency` |
| `PASS` + `*68` last entry | `PASS` | `Chosen_by_rule` |
| `PASS` + cn2 phase rule | `PASS` | `Chosen_by_reads` |
| `PASS` + read-backed phasing / resolver | `PASS` | `Chosen_by_reads` |

"What step 1 would have said" means the genotype reason chain without the data downgrades. The build computes
the genotype reasons from the same inputs as `genotype_filter()` (`genotype_filter.rs:4-26`), taking out the
data inputs.

## 7. The contract as tests from day 1

Each test runs on the WHOLE output, not on pieces. Where a test has a "trivial pass", the guard is stated.

Data-use rule: all tests run on fixtures, on simulated BAMs, and on the spent samples, and print only
pass/fail. They never print how often a value occurs. Counting how often each reason fires on real samples
needs its own locked plan and the owner's go. NA07056, NA21781 (and HG00423 in code) are never used.

Per contract rule:
- Rule 1: the new `Genotype_filter` `PASS` is stricter than today's `Filter` `PASS` on marked choices, but it
  is still a table lookup with unmarked hidden routes, not rule 1's "every judged site fits". Not claimed;
  section 9.
- Rule 2, 3: unchanged (the call strings are unchanged).
- Rule 4 ("not judged cannot support a PASS"): the new `Header_unreadable`/`Evidence_error` reasons make two
  silent skips visible. Rule 4 stays BENT for the rest: silent "not applicable" checks (spacer with no table
  value, consistency with too little data) leave `Data_filter` at `PASS`. Not fixed here (section 9).
- Rule 5 (mixed-in DNA up to 3 % never changes a right answer into a wrong `PASS`): untouched. Rule 6 (fewer reads never turn one PASS into another): untouched, no call
  changes. The known failure of rule 6 under read loss (review of 2026-12-14) is not fixed or worsened.
- Rule 7: the split shows `Chosen_by_frequency` but does not remove allele frequency from `Filter`'s `PASS`.
  Today's `PASS` already breaks the spirit of rule 7 (frequency decides a call). The page names this, and does
  not fix it: that would change a call.
- Rule 8: test T1 below (without the flag, byte-identical apart from `Flags`). T2 is the page's own test, from
  the owner's decision that nothing but the new fields changes under the flag; it is not rule 8.
- Rule wording (rules 1-8) is in `docs/design/2026-11-18-reads-to-genotype-fundamentals.md` lines 30-38, on
  branch `design/reads-to-genotype`; this page paraphrases it.

**T1. Without the flag, the output is byte-identical to master 456f715 apart from `Flags`.**
- How: the existing whole-output test (`cyrius-rs/tests/whole_output.rs:563`) pins the TSV, the key list and the
  whole JSON text of a simulated sample; update its `Flags` text (`:146-151`), `FLAG_NAMES`
  (`tests/output_provenance.rs:111-131`, now 16), the flag-class table (`main.rs:2668-2676`, count at `:2704`).
  Real-data version: the same comparison on the spent samples, printing only "identical / differs"
  (the way `experiments/candidate-set/compare_runs.py` did for `--diplotype-list`).
- Trivial pass: an output that never changes. Guard: control run with a deliberately broken build (one extra
  key without the flag) must fail it.

**T2. With the flag, every field except `Data_filter`, `Genotype_filter` and `Flags` is byte-identical to the
run without it.** So no call, `Filter`, `Confidence` or TSV byte changes.
- How: extend `log_only_and_json_block_flags_change_no_output_but_their_own` (`whole_output.rs:678-718`, seven
  cases) by an eighth, `--split-filter`, with its two keys. Same on the spent samples, pass/fail only.
- Required combinations: `--split-filter` together with `--spacer-cn-check`, with `--consistency-check`, with
  `--zone-filter`, and with all three, on a fixture. Reason: under the flag these checks run for every call
  (6.2 rows 5-8, 11), so the ungated code must not change `Filter`, `Confidence` or the `Evidence` block. The
  output with `--split-filter` must equal the output of the same other flags without it, apart from the two
  keys and `Flags`. A named test also checks that the log lines of the ungated checks are unchanged.
- Trivial pass: the flag does nothing at all (both new fields absent). Guard: T3 requires the two keys to be
  present with the flag.

**T3. Invariants on every record written with the flag (whole output, no sample counts printed).**
 a. Both keys present with the flag; both absent without it.
 b. `Filter` is `null` iff `Data_filter` is `null` iff `Genotype_filter` is `null`. (Records with `Genotype`
    null are no-calls; the missing-input record `{}` (`main.rs:1626`) has no keys and is skipped.) TO BE RUN,
    NOT SHOWN: `Filter` is `Some` only when the final call is `Some` (`main.rs:1407-1418`) and `Genotype` is
    that string sorted (`main.rs:1781`), which says they agree; the build plan confirms it by test.
 c. `Genotype_filter` = `PASS` implies `Genotype` has no `;` and has `/`.
 d. Both new fields `PASS` implies `Filter` = `PASS`. Check against the routes: every non-PASS `Filter` label
    maps to a non-PASS new field (table 6.4): the core labels to `Genotype_filter` or `Data_filter`; MAD,
    multimapper, zone, spacer and consistency to `Data_filter`. This holds if each data check that gated
    `Filter` is also in `Data_filter` (rows 1-3, 5-11 above). Every post-hoc data label replaces `PASS`
    only through gates that include `PASS`, so none can co-occur with `PASS`. Gates (a future gate change must
    force a review): spacer `main.rs:1431`, consistency `main.rs:1470` (`PASS`, `Fuzzy_match`,
    `Unknown_sites_unmatched`, `Unknown_sites_resolved`); multimapper `bin_count.rs:314` (same four); MAD
    `bin_count.rs:324` and zone filter `evidence.rs:751` (exactly `PASS`). A resolver-narrowed fuzzy call
    keeps `Genotype_filter` `Fuzzy_match` (reason 3 is read from `Call_info`). TO BE RUN, NOT SHOWN.
 e. `Filter` = `PASS` implies `Data_filter` is a subset of {`PASS`, `Copy_added_to_match`, `Header_unreadable`,
    `Evidence_error`} and `Genotype_filter` is a subset of {`PASS`, `Chosen_by_frequency`, `Chosen_by_rule`,
    `Chosen_by_reads`}. Reason: steps 2-6 all include `PASS` in their gates, so any other data label would
    have moved `Filter` off `PASS`; any other genotype label is a step-1 label. The last two data reasons are
    new and do not move `Filter` today. Checks that today skip `;` calls (they run for every call under the
    flag) cannot break this: a `;` call is never `Filter` = `PASS`.
 f. Every non-`PASS` `Filter` value (except `null`) appears in exactly the field of its layer, per table 6.4:
    `More_than_one_possible_genotype`, `Not_assigned_to_haplotypes`, `Fuzzy_match` in `Genotype_filter`; all
    others in `Data_filter`.
 g. Order: the reasons of each field appear in the fixed order of sections 6.2 and 6.3, with no repeats.
 h. Every `Chosen_by_reads` implies `Resolved_by` is not null or the cn2-rule marker is set; every `Copy_added_to_match` implies `Repair` is
    not null; every `Chosen_by_frequency` implies `Call_info` = `pick_common_allele`. The reverses, so a route
    cannot be missed: `Resolved_by` not null implies `Chosen_by_reads`; `Repair` not null implies
    `Copy_added_to_match`; `Call_info` = `pick_common_allele` implies `Chosen_by_frequency` or
    `Chosen_by_rule` (never the other way round one-to-one: the `*68` routes also write that string and are
    told apart only by the marker, 6.3); every `Chosen_by_rule` implies a marker value is set, and a marker
    value implies the reason in its table row (6.3).
- Trivial pass: a field that is always `PASS` satisfies c and d, and f and h are empty on a fixture set with
  no non-`PASS` record. Guard: T3 and T5 run on a fixture set that holds at least one record per `Data_filter`
  and `Genotype_filter` reason (T5); a, h and f demand the reasons from the route inputs, and T4 breaks each
  route on purpose. A second guard: control records where one field is
  forced to `PASS` must fail f (the way the ten negative controls of the diplotype-list plan did,
  `docs/superpowers/plans/2026-12-11-diplotype-list.md:3353-3376`).

**T4. One unit test per route, constructed input, each shown to FAIL when its route is broken on purpose.**
Routes: the six `Genotype_filter` reasons, with the `*68` non-rare pick, the `*68` last-entry pick and the
cn2 phase rule as separate cases; `Unknown_sites_resolved` with a `;` kept, with a marked narrowing, and with
collapsed duplicates (expected `Genotype_filter` `PASS`, the stated limit); `Copy_added_to_match`; the four gated checks run on a `;` call
(`LowQ_high_CN`, spacer, `Conversion_map_chimeric_in_cn2`, MAD); the two multi-reason orders (MAD +
multimapper; fuzzy + unknown); `Header_unreadable`; `Evidence_error`.
- Trivial pass: the test builds its expected value by the same code as the feature. Guard: expected values are
  written by hand in the test (as the existing `each_branch_in_order`, `genotype_filter.rs:34-`), and the
  break-on-purpose run (comment out the route) must turn the test red. The plan records that run.
- A state with no row (a marker value that maps to no reason) must give `Unknown_route`, never `PASS`; a test
  forces it (debug assertion in tests, `Unknown_route` in production).
- One more needed test, on the whole output: the flag changes no `Confidence` (part of T2).

**T5. Whole-output fixture set with hand-written strings.** At least one record per `Data_filter` and
`Genotype_filter` reason and per multi-reason order. It includes the section 5 case, with expected strings
written by hand: `Filter` = `LowQ_coverage_MAD`, `Data_filter` = `LowQ_coverage_MAD;Multimapper_depleted`,
`Genotype_filter` = `Chosen_by_frequency`.
- Required negative controls, each must turn T3 or T5 red, and the plan records the run: (1) a build that
  writes `PASS` in both fields everywhere; (2) a build that copies `Filter` into both fields.

Existing source-scanning pin: `main` must make one `finish_call` and call no zone or confidence code directly
(`tests/output_provenance.rs:300-337`). The new code lives in one function called from the same place; the
build plan says whether the pin needs a new allowed name (not checked).

## 8. How a failure shows

- A data check that could not run for one sample is shown in two cases. First, `Header_unreadable` (header
  could not be re-read, `main.rs:1743-1748`). Second, `Evidence_error` (zone filter on, evidence errored).
  Both make `Data_filter` not `PASS`, so the sample is not reportable. Today both are silent, so a sample can
  lose "reportable" status with no call change; the size of this is not measured (small default 2, section 12).
- A spacer check with no spacer copy number (`spacer_cn` is `None`) or a CNV tag with no table value
  (`star13`, `star13intron1`, `dup_star13`, `star5_star68`, plain `star68` and others, `main.rs:1429-1450`):
  today silent. Proposal: stays silent, "not applicable", and is a limit (section 9). Reason: showing it would
  make `Data_filter` non-`PASS` for every such shape whenever the flag is on, which says nothing about quality.
- A no-call: both fields `null`; `No_call` (JSON) says why (`no_call_json`, `main.rs:518`).
- An unknown route: if the build meets a state it has no row for (for example a choice marker it cannot map),
  the build fails a debug assertion in tests and writes `Genotype_filter` = `Unknown_route` in production, so it
  is never `PASS` by accident.
- Failures that stay silent, by name: the resolver "not scorable" and "BAM reopen failed" paths only log and
  keep the cascade call (`main.rs:1385-1404`); a `phase_disambiguate` failure goes only to the log; consistency
  sub-checks return `None` silently (`consistency.rs:105-107`, `:246-250`); the spacer check skips silently
  (`main.rs:1429-1450`). The first three leave a `;` that `Genotype_filter` shows as
  `More_than_one_possible_genotype`. Rule: every failure of a check that `Data_filter` lists is shown; the
  silent skips are those named here and in section 9.

## 10. Checks before building

- **Governing principle, one sentence:** a reader of the output must be able to tell, from the output alone,
  whether the data supported a call and whether the reads or something else picked the diplotype.
- **What measurement would kill this design:** T2 failing (a call or any other field changes under the flag);
  or T3d/e failing on a simulated or spent sample (a `PASS` in both new fields while `Filter` is not `PASS`,
  or a hidden route that no field names); or the owner finding that `Chosen_by_reads` or `Chosen_by_rule`
  fire on so many calls that "reportable" is no longer useful. That last one cannot be tested: counting it on
  real samples needs a locked plan and the owner's go (no-peeking rule), so the design has no usable kill test
  short of T2 and T3.
- **Refuted here before?** Not in the pages read for this one (the 2026-11-18, 2026-12-10 pages, the diplotype-list
  plan, `PLAN_draft2.md`). Related: the earlier trials of rule-out and `Call_score` as a PASS check missed the
  2-in-100 line (`PLAN_draft2.md:57-74`); this page does not make either a PASS check. A full search of all
  earlier pages for "split" or "Data_filter" was not done.
- **The simplest thing:** option B (README text only, no code). The owner chose A. The simplest whole
  design that covers every case now known is R1 in section 5.
- **What must be true of the inputs, and how it was verified:** every data check's input must exist for every
  call with a genotype (verified by code reading at 456f715, with the scope gap in 6.1: `coverage_mad`, `high_cn_low_confidence`,
  header value, `spacer_cn`, `snp_d6`/`snp_d7`, evidence rows; section 6.2) and every genotype route must be
  visible at `main.rs:1407` or get a marker (section 6.3). NOT verified by a run. Open in the build plan BEFORE the tests are frozen (they can make T3c or T3h fail). Not checked: whether
  `score_candidates` can give a non-finite likelihood (which would make `resolved_by` fire on a drop that is
  not a real narrowing, `resolver.rs:33-34`), and whether `get_final_call_clean` can return `Some("")`
  (`match_star_allele.rs:424-426`) without `no_match`.

## 13. Left for the build plan

These are not design choices. Each is settled in the build plan before any code:
- The marker type and where it lives (one field, three values: `*68` last-entry, `*68` non-rare pick, cn2 rule
  removed a candidate), and the new `D6Call` fields of 6.1.
- The one function that builds both fields, its inputs, and whether the `finish_call` source pin
  (`tests/output_provenance.rs:300-337`) needs a new allowed name.
- The exact per-reason gate removal for the spacer and consistency checks (run for every call with a genotype,
  no change to their log lines), and a check that their log output is unchanged.
- The `Unknown_route` fallback and its debug assertion.
- The README: a new section modelled on `README.md:311-325` (output only, no TSV column), a new row in the
  QC table (`README.md:270-282`), the "Reportable" sentence, and the missing `Upstream_zone_misfit` row in the
  Filter table (`README.md:293-306`, not found there; not checked in the rest of the README).
- The exact edits listed here (line numbers as read at 456f715): `Cli` field after `diplotype_list` (`main.rs:162-164`),
  `FeatureFlags` (`types.rs:547`), `feature_flags` (`main.rs:167-188`), `FLAG_CLASSES`/count (`main.rs:2668-2704`),
  `FLAG_NAMES` (`output_provenance.rs:111-131`), pinned `Flags` (`whole_output.rs:146-151`), a parse test like
  `diplotype_list_flag_parses_and_is_reported` (`main.rs:2109-2116`).
- The data-use rule for any later look at real samples: a locked plan first, the owner's go, and the three
  never-used samples out.
- The two checks marked "not checked" in section 10.

## Files

- This page: `docs/design/2026-12-16-split-filter-details.md`.
- Code read: `cyrius-rs/src/main.rs`, `src/caller/genotype_filter.rs`, `src/caller/match_star_allele.rs`,
  `src/caller/confidence.rs`, `src/caller/consistency.rs`, `src/caller/evidence.rs`, `src/caller/resolver.rs`,
  `src/depth_calling/bin_count.rs`, `src/types.rs`, `tests/whole_output.rs`, `tests/output_provenance.rs`
  (some line numbers came from reader notes that are not part of the repo; those not re-opened
  are marked "not checked").
- Pages: `docs/design/2026-11-18-reads-to-genotype-fundamentals.md` (branch `design/reads-to-genotype`),
  `docs/design/2026-12-10-candidate-set.md`, `docs/superpowers/plans/2026-12-11-diplotype-list.md`,
  `/home/parlar_ai/cyrius-research/keep-score/PLAN_draft2.md`.
- GATK/VCF sources: downloaded 2026-12-16 into the session scratchpad (`gatk-dl`), read as text only.
