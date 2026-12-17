//! `--split-filter`: data quality and genotype, which share one value in `Filter`, as two fields.
//!
//! `Data_filter`: is the quality of the read and copy-number data good enough? `Genotype_filter`: did matching against
//! the star-allele definitions leave one diplotype, or did a later step choose it? Each is `PASS`, or every filter that
//! was set, joined by `;` in a fixed order, much as VCF keeps `FILTER` (per site) apart from `FT` (per sample genotype).
//! Output only: nothing here changes a call or the `Filter`.
//! Design page: `docs/design/2026-12-16-split-filter.md`.

use crate::caller::evidence;
use crate::types::D6Call;

/// `Genotype_filter` value of a call that took a route without a name here. It is never `PASS`.
pub const UNKNOWN_ROUTE: &str = "Unknown_route";

fn joined(reasons: Vec<&str>) -> String {
    if reasons.is_empty() { "PASS".to_string() } else { reasons.join(";") }
}

/// The JSON `Data_filter`; `None` for a no-call. `zone_evidence` is the Evidence block, given only with
/// `--zone-filter`.
pub fn data_filter(
    call: &D6Call,
    mad_threshold: f64,
    header_drops_multimappers: Option<bool>,
    zone_evidence: Option<&serde_json::Value>,
) -> Option<String> {
    call.genotype.as_ref()?;
    let facts = &call.filter_facts;
    let mut reasons: Vec<&str> = Vec::new();
    let mut add = |fires: bool, reason: &'static str| if fires { reasons.push(reason) };
    add(call.high_cn_low_confidence, "LowQ_high_CN");
    add(facts.unknown_sites_unmatched, "Unknown_sites_unmatched");
    add(facts.unknown_sites_ambiguous, "Unknown_sites_resolved");
    add(call.repair.is_some(), "Copy_added_to_match");
    add(facts.spacer_cn_inconsistent, "Spacer_CN_inconsistent");
    reasons.extend(facts.consistency_flags.iter().map(String::as_str));
    let mut add = |fires: bool, reason: &'static str| if fires { reasons.push(reason) };
    add(call.coverage_mad > mad_threshold, "LowQ_coverage_MAD");
    add(header_drops_multimappers == Some(true), "Multimapper_depleted");
    add(zone_evidence.is_some_and(zone_misfit), evidence::ZONE_FILTER_LABEL);
    add(header_drops_multimappers.is_none(), "Header_unreadable");
    add(zone_evidence.is_some_and(|block| block["status"] == "error"), "Evidence_error");
    Some(joined(reasons))
}

/// Whether the zone filter would take `PASS` away on this Evidence block. It asks the rule itself.
fn zone_misfit(block: &serde_json::Value) -> bool {
    evidence::zone_filter(Some("PASS".to_string()), block).as_deref() != Some("PASS")
}

/// The JSON `Genotype_filter`; `None` for a no-call.
pub fn genotype_filter(call: &D6Call) -> Option<String> {
    let text = call.genotype.as_deref()?;
    let info = call.call_info.as_deref().unwrap_or("");
    let choices = call.filter_facts.choices;
    let fuzzy = info.starts_with("fuzzy_match");
    let known_info = fuzzy
        || matches!(info, "unique_match" | "unique_star" | "more_than_one_match")
        || (info == "pick_common_allele" && (choices.by_frequency || choices.by_rule));
    let known_step = matches!(call.resolved_by, None | Some("fragment_phase" | "resolver"));
    let several = text.contains(';');
    let mut reasons: Vec<&str> = Vec::new();
    let mut add = |fires: bool, reason: &'static str| if fires { reasons.push(reason) };
    add(several, "More_than_one_possible_genotype");
    add(!several && !text.contains('/'), "Not_assigned_to_haplotypes");
    add(fuzzy, "Fuzzy_match");
    add(choices.by_frequency, "Chosen_by_frequency");
    add(choices.by_rule, "Chosen_by_rule");
    add(choices.by_reads || call.resolved_by.is_some(), "Chosen_by_reads");
    add(!known_info || !known_step, UNKNOWN_ROUTE);
    Some(joined(reasons))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::caller::genotype_filter::genotype_filter as core_label;
    use crate::depth_calling::bin_count::{downgrade_filter_for_high_mad, downgrade_filter_for_multimapper_depletion};
    use crate::types::{FilterFacts, MatcherChoices, NoCallReason, RepairNote};
    use serde_json::json;

    const MAD_LIMIT: f64 = 0.11;

    fn call(genotype: &str, info: &str) -> D6Call {
        D6Call {
            genotype: Some(genotype.to_string()),
            call_info: Some(info.to_string()),
            no_call_reason: None,
            ..D6Call::no_call(0.05, 33.0, NoCallReason::NoNormalizedDepth)
        }
    }

    fn repair() -> Option<RepairNote> {
        Some(RepairNote { variant: "g.X".to_string(), count_from: 1, count_to: 2, alternatives: vec![] })
    }

    fn misfit() -> serde_json::Value {
        json!({"status": "ok", "rows": [{"name": "zone_D43", "judged": true, "status": "does_not_fit"}]})
    }

    fn data(call: &D6Call) -> String {
        data_filter(call, MAD_LIMIT, Some(false), None).expect("a call has a Data_filter")
    }

    fn genotype(call: &D6Call) -> String {
        genotype_filter(call).expect("a call has a Genotype_filter")
    }

    #[test]
    fn a_clean_call_passes_both_and_a_no_call_has_neither() {
        let clean = call("*1/*2", "unique_match");
        assert_eq!((data(&clean).as_str(), genotype(&clean).as_str()), ("PASS", "PASS"));
        let none = D6Call { coverage_mad: 0.5, ..D6Call::no_call(0.5, 33.0, NoCallReason::NoNormalizedDepth) };
        assert_eq!(data_filter(&none, MAD_LIMIT, None, Some(&misfit())), None);
        assert_eq!(genotype_filter(&none), None);
    }

    #[test]
    fn each_data_reason_alone() {
        let with = |facts: FilterFacts| D6Call { filter_facts: facts, ..call("*1/*2", "unique_match") };
        let high = D6Call { high_cn_low_confidence: true, ..call("*1/*2", "unique_match") };
        assert_eq!(data(&high), "LowQ_high_CN");
        assert_eq!(data(&with(FilterFacts { unknown_sites_unmatched: true, ..Default::default() })), "Unknown_sites_unmatched");
        assert_eq!(data(&with(FilterFacts { unknown_sites_ambiguous: true, ..Default::default() })), "Unknown_sites_resolved");
        assert_eq!(data(&D6Call { repair: repair(), ..call("*1/*2", "unique_match") }), "Copy_added_to_match");
        assert_eq!(data(&with(FilterFacts { spacer_cn_inconsistent: true, ..Default::default() })), "Spacer_CN_inconsistent");
        let two = vec!["Allele_mismatch_rate_60pct".to_string(), "Allele_balance_deviation_35pct".to_string()];
        assert_eq!(
            data(&with(FilterFacts { consistency_flags: two, ..Default::default() })),
            "Allele_mismatch_rate_60pct;Allele_balance_deviation_35pct"
        );
        let clean = call("*1/*2", "unique_match");
        assert_eq!(data(&D6Call { coverage_mad: 0.12, ..clean.clone() }), "LowQ_coverage_MAD");
        assert_eq!(data(&D6Call { coverage_mad: 0.11, ..clean.clone() }), "PASS", "the limit itself is not above it");
        assert_eq!(data_filter(&clean, MAD_LIMIT, Some(true), None).unwrap(), "Multimapper_depleted");
        assert_eq!(data_filter(&clean, MAD_LIMIT, None, None).unwrap(), "Header_unreadable");
        assert_eq!(data_filter(&clean, MAD_LIMIT, Some(false), Some(&misfit())).unwrap(), "Upstream_zone_misfit");
        let fits = json!({"status": "ok", "rows": [{"name": "zone_D43", "judged": true, "status": "fits"}]});
        assert_eq!(data_filter(&clean, MAD_LIMIT, Some(false), Some(&fits)).unwrap(), "PASS");
        let error = json!({"status": "error", "error": "x"});
        assert_eq!(data_filter(&clean, MAD_LIMIT, Some(false), Some(&error)).unwrap(), "Evidence_error");
    }

    #[test]
    fn every_data_reason_is_listed_in_the_fixed_order_also_on_a_call_with_several_diplotypes() {
        let all = D6Call {
            high_cn_low_confidence: true,
            coverage_mad: 0.14,
            repair: repair(),
            filter_facts: FilterFacts {
                unknown_sites_unmatched: true,
                unknown_sites_ambiguous: true,
                choices: MatcherChoices::default(),
                spacer_cn_inconsistent: true,
                consistency_flags: vec!["Conversion_map_chimeric_in_cn2".to_string()],
            },
            ..call("*1/*2;*34/*39", "more_than_one_match")
        };
        assert_eq!(
            data_filter(&all, MAD_LIMIT, Some(true), Some(&misfit())).unwrap(),
            "LowQ_high_CN;Unknown_sites_unmatched;Unknown_sites_resolved;Copy_added_to_match;Spacer_CN_inconsistent;\
             Conversion_map_chimeric_in_cn2;LowQ_coverage_MAD;Multimapper_depleted;Upstream_zone_misfit"
        );
        assert_eq!(
            data_filter(&call("*1/*2", "unique_match"), MAD_LIMIT, None, Some(&json!({"status": "error"}))).unwrap(),
            "Header_unreadable;Evidence_error"
        );
    }

    #[test]
    fn each_genotype_reason_alone() {
        let with = |info: &str, choices: MatcherChoices| D6Call {
            filter_facts: FilterFacts { choices, ..Default::default() },
            ..call("*1/*2", info)
        };
        let by_frequency = MatcherChoices { by_frequency: true, ..Default::default() };
        let by_rule = MatcherChoices { by_rule: true, ..Default::default() };
        let by_reads = MatcherChoices { by_reads: true, ..Default::default() };
        assert_eq!(genotype(&call("*1/*2", "unique_star")), "PASS");
        assert_eq!(genotype(&call("*1/*2;*34/*39", "more_than_one_match")), "More_than_one_possible_genotype");
        assert_eq!(genotype(&call("*1_*2_*4", "unique_match")), "Not_assigned_to_haplotypes");
        assert_eq!(genotype(&call("*1/*2", "fuzzy_match")), "Fuzzy_match");
        assert_eq!(genotype(&with("pick_common_allele", by_frequency)), "Chosen_by_frequency");
        assert_eq!(genotype(&with("unique_match", by_frequency)), "Chosen_by_frequency", "a *68 call hides it");
        assert_eq!(genotype(&with("pick_common_allele", by_rule)), "Chosen_by_rule");
        assert_eq!(genotype(&with("more_than_one_match", by_reads)), "Chosen_by_reads");
        for step in ["fragment_phase", "resolver"] {
            let narrowed = D6Call { resolved_by: Some(step), ..call("*1/*2", "more_than_one_match") };
            assert_eq!(genotype(&narrowed), "Chosen_by_reads", "{step}");
        }
    }

    #[test]
    fn several_genotype_reasons_are_listed_in_the_fixed_order() {
        let all = D6Call {
            resolved_by: Some("resolver"),
            filter_facts: FilterFacts {
                choices: MatcherChoices { by_frequency: true, by_rule: true, by_reads: false },
                ..Default::default()
            },
            ..call("*1/*2;*34/*39", "fuzzy_match_tie")
        };
        assert_eq!(
            genotype(&all),
            "More_than_one_possible_genotype;Fuzzy_match;Chosen_by_frequency;Chosen_by_rule;Chosen_by_reads"
        );
    }

    /// Fail closed: a route that this file has no name for is never `PASS`.
    #[test]
    fn a_route_without_a_name_is_never_pass() {
        assert_eq!(genotype(&call("*1/*2", "a_new_route")), UNKNOWN_ROUTE);
        assert_eq!(genotype(&D6Call { call_info: None, ..call("*1/*2", "") }), UNKNOWN_ROUTE);
        assert_eq!(genotype(&call("*1/*2", "pick_common_allele")), UNKNOWN_ROUTE, "a pick that no marker explains");
        let step = D6Call { resolved_by: Some("a_new_step"), ..call("*1/*2", "more_than_one_match") };
        assert_eq!(genotype(&step), "Chosen_by_reads;Unknown_route");
    }

    /// `Filter` as the caller builds it today, from the caller's own functions, for the inputs of this file. Two parts
    /// are copies, because `main.rs` keeps them to itself: `MAD_LIMIT` and the four labels in `replaceable`. The test
    /// `the_data_checks_replace_four_labels_and_keep_every_failed_check` in `main.rs` pins the four labels there.
    fn filter_today(call: &D6Call, header: Option<bool>, zone: Option<&serde_json::Value>) -> String {
        let facts = &call.filter_facts;
        let mut filter = core_label(
            call.genotype.as_deref().unwrap(),
            call.high_cn_low_confidence,
            facts.unknown_sites_unmatched,
            facts.unknown_sites_ambiguous,
            call.call_info.as_deref().unwrap().starts_with("fuzzy_match"),
        )
        .to_string();
        let replaceable = |f: &str| matches!(f, "PASS" | "Fuzzy_match" | "Unknown_sites_unmatched" | "Unknown_sites_resolved");
        if replaceable(&filter) && facts.spacer_cn_inconsistent {
            filter = "Spacer_CN_inconsistent".to_string();
        }
        if let (true, Some(first)) = (replaceable(&filter), facts.consistency_flags.first()) {
            filter = first.clone();
        }
        let filter = downgrade_filter_for_high_mad(Some(filter), call.coverage_mad, MAD_LIMIT);
        let filter = downgrade_filter_for_multimapper_depletion(filter, header);
        match zone {
            Some(block) => evidence::zone_filter(filter, block),
            None => filter,
        }
        .unwrap()
    }

    /// The rules that tie the two fields to `Filter`, on every combination of the inputs (T3 of the design page).
    #[test]
    fn the_two_fields_agree_with_filter_on_every_combination_of_inputs() {
        const DATA: [&str; 12] = [
            "LowQ_high_CN", "Unknown_sites_unmatched", "Unknown_sites_resolved", "Copy_added_to_match",
            "Spacer_CN_inconsistent", "Conversion_map_chimeric_in_cn2", "Allele_balance_deviation_35pct",
            "LowQ_coverage_MAD", "Multimapper_depleted", "Upstream_zone_misfit", "Header_unreadable", "Evidence_error",
        ];
        const GENOTYPE: [&str; 6] = [
            "More_than_one_possible_genotype", "Not_assigned_to_haplotypes", "Fuzzy_match", "Chosen_by_frequency",
            "Chosen_by_rule", "Chosen_by_reads",
        ];
        let split = |field: &str| -> Vec<String> {
            if field == "PASS" { vec![] } else { field.split(';').map(str::to_string).collect() }
        };
        // In the fixed order, each at most once, and nothing but the known names.
        let ordered = |reasons: &[String], known: &[&str]| {
            let at: Vec<usize> = reasons.iter().map(|r| known.iter().position(|k| k == r).unwrap_or_else(|| panic!("{r}"))).collect();
            at.windows(2).all(|w| w[0] < w[1])
        };
        let routes: [(&str, MatcherChoices, Option<&'static str>); 8] = [
            ("unique_match", MatcherChoices::default(), None),
            ("unique_match", MatcherChoices { by_frequency: true, ..Default::default() }, None),
            ("fuzzy_match", MatcherChoices::default(), None),
            ("fuzzy_match", MatcherChoices::default(), Some("resolver")),
            ("pick_common_allele", MatcherChoices { by_frequency: true, ..Default::default() }, None),
            ("pick_common_allele", MatcherChoices { by_frequency: true, by_rule: true, ..Default::default() }, None),
            ("more_than_one_match", MatcherChoices { by_reads: true, ..Default::default() }, None),
            ("more_than_one_match", MatcherChoices::default(), Some("fragment_phase")),
        ];
        let zones = [None, Some(misfit()), Some(json!({"status": "ok", "rows": []})), Some(json!({"status": "error"}))];
        let (mut seen, mut both_pass, mut filter_pass) = (0u32, 0u32, 0u32);
        for text in ["*1/*2", "*1/*2;*34/*39", "*1_*2_*4", "*1_*2_*4;*1_*1_*41"] {
            for (info, choices, resolved_by) in routes {
                for bits in 0..256u32 {
                    let on = |i: u32| bits & (1 << i) != 0;
                    let mut flags = Vec::new();
                    if on(5) { flags.push("Conversion_map_chimeric_in_cn2".to_string()); }
                    if on(6) { flags.push("Allele_balance_deviation_35pct".to_string()); }
                    let call = D6Call {
                        high_cn_low_confidence: on(0),
                        repair: if on(3) { repair() } else { None },
                        coverage_mad: if on(7) { 0.14 } else { 0.05 },
                        resolved_by,
                        filter_facts: FilterFacts {
                            unknown_sites_unmatched: on(1),
                            unknown_sites_ambiguous: on(2),
                            choices,
                            spacer_cn_inconsistent: on(4),
                            consistency_flags: flags,
                        },
                        ..call(text, info)
                    };
                    for header in [Some(false), Some(true), None] {
                        for zone in &zones {
                            let filter = filter_today(&call, header, zone.as_ref());
                            let d = data_filter(&call, MAD_LIMIT, header, zone.as_ref()).unwrap();
                            let g = genotype_filter(&call).unwrap();
                            let (ds, gs) = (split(&d), split(&g));
                            let what = format!("{text} {info} {bits:08b} {header:?} {zone:?}: {filter} | {d} | {g}");
                            seen += 1;
                            assert!(ordered(&ds, &DATA) && ordered(&gs, &GENOTYPE), "order: {what}");
                            // Each reason is there exactly when its fact holds.
                            let has = |reason: &str| gs.iter().any(|r| r == reason);
                            assert_eq!(has("More_than_one_possible_genotype"), text.contains(';'), "{what}");
                            assert_eq!(has("Not_assigned_to_haplotypes"), text == "*1_*2_*4", "{what}");
                            assert_eq!(has("Fuzzy_match"), info == "fuzzy_match", "{what}");
                            if g == "PASS" {
                                assert!(text.contains('/') && !text.contains(';'), "one diplotype: {what}");
                            }
                            if d == "PASS" && g == "PASS" {
                                both_pass += 1;
                                assert_eq!(filter, "PASS", "two PASS but Filter is not: {what}");
                            }
                            if filter == "PASS" {
                                filter_pass += 1;
                                let new = ["Copy_added_to_match", "Header_unreadable", "Evidence_error"];
                                assert!(ds.iter().all(|r| new.contains(&r.as_str())), "a data reason Filter knows: {what}");
                                assert!(gs.iter().all(|r| r.starts_with("Chosen_by_")), "a genotype reason Filter knows: {what}");
                            } else {
                                let home = if GENOTYPE.contains(&filter.as_str()) { &gs } else { &ds };
                                assert!(home.contains(&filter), "the Filter reason is missing: {what}");
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(seen, 4 * 8 * 256 * 3 * 4);
        assert!(both_pass > 0 && filter_pass > both_pass, "{both_pass} {filter_pass}");
    }
}
