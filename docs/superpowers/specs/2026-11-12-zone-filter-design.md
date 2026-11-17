# Zone filter: an upstream misfit removes PASS — design

Date: 2026-11-12. Rests on the D43 PASS test, result `d834321` (merged into master `6a1400e`), verdict **Yes**:
64 of 64 correct plain calls judged, 0 alarms. That verdict allows exactly this change and asks for its own spec.

## The job

- **Who:** the person reading a cyrius-rs call.
- **For what:** a plain 4-copy call whose upstream zone (sites 74-116) clearly does not match the call should not
  read as a clean PASS.
- **Done:** with the new opt-in flag, such a call gets the Filter `Upstream_zone_misfit` instead of `PASS`. The
  genotype stays as it is. Without the flag, nothing changes.

## Behaviour

- New opt-in flag **`--zone-filter`**. It turns on two things:
  - the Evidence block, as `--evidence-table` does;
  - the Filter rule below.
  `--evidence-table` alone stays display only, as its v1 contract promised.
- **The rule (one place, pure function):** the Filter becomes `Upstream_zone_misfit` if and only if all of these
  hold:
  - the Filter is exactly `PASS`;
  - the Evidence row `zone_D43` has `judged: true`;
  - that row's `status` is `does_not_fit`.
  In every other case the Filter is left as it is: a not-judged row, a `fits` row, any other Filter value (such as
  `Fuzzy_match`, `Unknown_sites_*`, `More_than_one_possible_genotype`, `LowQ_coverage_MAD` or
  `Multimapper_depleted`), an `error` block, or no call.
- **Where:** after the two existing guards (the coverage MAD check and the multimapper check). If one of them has
  already removed PASS, there is nothing to do. The rule runs **before** the confidence score, as those guards do,
  so `Confidence` follows the new Filter. The Evidence block is computed once, from the final call, and the rule
  reads the same block that is printed.
- **No circle:** the plain-call predicate does not read the Filter, so the rule cannot feed back into its own
  input.
- **Log:** one warning line when the rule fires, naming the sample, the D43 CYP2D6 share, n and z'.
- **Unchanged:** the judged rule, the frozen constants, the coverage conditions, every other row, Genotype, and every
  other output field.

## Why only PASS

The test covered PASS calls: 62 of the 64 were PASS and 2 were `More_than_one_possible_genotype`. The
`Fuzzy_match` and `Unknown_sites_*` labels already tell the reader to look closer. Widening the rule to them would
need its own reason, so it is left out.

## How failures show

- An error in the evidence code leaves the Filter as it is, shows the `error` block, and logs a warning. Removing
  PASS needs positive evidence; a broken measurement is not evidence.
- A not-judged row (thin input, not a plain call) leaves the Filter as it is. The row says why.

## The contract (tests on the whole output)

The baseline is the build of master `6a1400e`.

1. **No flags:** TSV and JSON equal to the baseline on all 117 benchmark BAMs. The only allowed differences are
   `Tool_commit` and the new key `Flags.zone_filter` (false).
2. **`--evidence-table` alone:** equal to the baseline run with `--evidence-table`, with the same two allowed
   differences. Checked on made-up BAMs and on the 65 spent benchmark BAMs (the 64 Q samples and HG00423).
3. **`--zone-filter` against `--evidence-table` (same build):** the only differences are:
   - `Flags.zone_filter`;
   - and, on the samples where the rule fires, `Filter`, `Confidence` and `Confidence_label`, plus the TSV
     `Filter` and `Confidence` columns.
   - On the 65 spent BAMs the rule fires 0 times. That is measured: A = 0 with the same rule and the same code.
4. **Rule tests (pure function)**, one each:
   - PASS + judged + does_not_fit → `Upstream_zone_misfit`;
   - PASS + judged + fits → PASS;
   - PASS + not judged → PASS;
   - `Fuzzy_match` + judged + does_not_fit → `Fuzzy_match`;
   - an error block → unchanged;
   - no Filter → unchanged;
   - a missing `zone_D43` row → unchanged.
5. **Wiring test in `main.rs`:** a made-up block with a judged misfit, passed through the same seam that `main`
   uses, changes Filter and Confidence. The same test with the flag off changes nothing. (Made-up BAMs give no
   plain call, so the firing case is tested at the seam, as the v1 predicate wiring was.)
6. **Mutation check:** each condition of the rule is removed or flipped once, and some test goes red.

**Not run with the flag:** the other 52 benchmark BAMs. They stay unread at CYP2D6 for later tests. Contract 1 runs
on them with no flags only.

## Rivals considered

- **Put the Filter change under `--evidence-table`.** Rejected: that flag's tested contract says it changes no
  Filter.
- **Add the label next to PASS (`PASS;Upstream_zone_misfit`).** Rejected: Filter is one value everywhere today, and
  the other guards replace it the same way.
- **Leave Confidence alone (run the rule after the confidence score).** Rejected for consistency: both existing
  guards run before it.

## What it cannot promise (from the result)

- That it catches real wrong calls. The benchmark has none, so catching is shown on made-up counts only.
- Nothing about deletions or duplications: the fragment-count window leaves them unjudged.
- A certified 1 % false-alarm rate. The evidence is 0 of 64 here and 0 of 147 in the experiment.
- Nothing about zones other than the upstream one.
