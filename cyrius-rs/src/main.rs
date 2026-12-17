use clap::Parser;
use indexmap::IndexMap;
use std::collections::HashMap;
use std::path::Path;

use cyrius_rs::caller::call_variants::{
    call_cn_snp, call_cn_var, call_cn_var_homo, call_exon9gc, call_var42126938,
    call_var42127526_var42127556, call_var42127803hap, call_var42130655ins_a,
    get_allele_counts_var42128936, get_called_variants, reportable_cnvtag, uncallable_variants, update_var42128936,
    NOISY_VAR,
};
use cyrius_rs::caller::cnv_hybrid::{get_cnvtag, vote_evidence};
use cyrius_rs::caller::construct_star_table::{combination_table_for, get_hap_table};
use cyrius_rs::caller::match_star_allele::match_star;
use cyrius_rs::caller::phase_disambiguate::PairEvidence;
use cyrius_rs::caller::strand_bias_all;
use cyrius_rs::data;
use cyrius_rs::types::FeatureFlags;
use cyrius_rs::depth_calling::bin_count::{get_normed_depth, get_normed_depth_from_count};
use cyrius_rs::depth_calling::gmm::Gmm;
use cyrius_rs::depth_calling::snp_count::{
    get_fraction, get_supporting_reads, get_supporting_reads_single_region,
};
use cyrius_rs::depth_calling::utilities::{
    contig_check_targets, get_snp_position, get_var_names, header_contig_names,
    header_has_chr_prefix, missing_contig_error, open_alignment_file_with_index, parse_gmm_file,
    parse_region_file,
};
use cyrius_rs::phenotype;
use cyrius_rs::types::*;

const TOOL_NAME: &str = "BCyrius";
/// A macro, not a const, so `--version` can `concat!` it with the commit.
macro_rules! tool_version {
    () => {
        "1.0.5"
    };
}
const TOOL_VERSION: &str = tool_version!();
/// Git commit this binary was built from (set by build.rs).
const TOOL_COMMIT: &str = env!("CYRIUS_GIT_COMMIT");
/// What `--version` prints after the tool name: "1.0.5 (<commit>)".
const TOOL_VERSION_LONG: &str = concat!(tool_version!(), " (", env!("CYRIUS_GIT_COMMIT"), ")");
const MAD_THRESHOLD: f64 = 0.11;
const EXON9_SITE1: usize = 7;
const EXON9_SITE2: usize = 8;
const HIGH_CN_DEPTH_THRESHOLD: f64 = 7.5;
const HAPLOTYPE_VAR: &[&str] = &[
    "g.42126938C>T",
    "g.42127803C>T",
    "g.42127526C>T_g.42127556T>C",
    "g.42130655-42130656insA",
];

#[derive(Parser, Debug)]
#[command(name = TOOL_NAME, version = TOOL_VERSION_LONG, about = "CYP2D6 genotyping tool")]
struct Cli {
    #[arg(short = 'i', long = "input", help = "Input BAM/CRAM file")]
    input: String,

    #[arg(
        short = 'g',
        long = "genome",
        help = "Reference genome style",
        default_value = "autodetect",
        value_parser = ["autodetect", "38", "chr38"]
    )]
    genome: String,

    #[arg(short = 'o', long = "outDir", help = "Output directory")]
    out_dir: String,

    #[arg(long = "id", help = "Sample ID (output file name)")]
    id: Option<String>,

    #[arg(
        short = 't',
        long = "threads",
        help = "Number of threads",
        default_value = "1"
    )]
    threads: usize,

    #[arg(long = "countFilePath", help = "Path to count files")]
    count_file_path: Option<String>,

    #[arg(short = 'r', long = "reference", help = "Path to reference FASTA for CRAM")]
    reference: Option<String>,

    #[arg(long = "population-info", help = "Export population frequencies")]
    population_info: bool,

    #[arg(long = "haplotype-info", help = "Output haplotype information")]
    haplotype_info: bool,

    #[arg(long = "print", help = "Print results on screen")]
    print: bool,

    #[arg(long = "strand-bias-all", help = "[CAN CHANGE GENOTYPE OR FILTER] Apply strand bias filtering to all variant sites")]
    strand_bias_all: bool,

    #[arg(
        long = "fuzzy-match",
        help = "[NO EFFECT] Fuzzy matching is on by default; --no-fuzzy-match turns it off. Kept so old command lines work",
        conflicts_with = "no_fuzzy_match"
    )]
    // Accepted so existing command lines keep working; fuzzy matching is on
    // unless --no-fuzzy-match is given, so `feature_flags` ignores this value.
    fuzzy_match: bool,

    #[arg(long = "no-fuzzy-match", help = "[CAN CHANGE GENOTYPE OR FILTER] Turn off fuzzy matching when exact star allele lookup fails")]
    no_fuzzy_match: bool,

    #[arg(
        long = "phase-disambiguate",
        help = "[NO EFFECT] Physical phasing of multiple-match diplotypes is on by default; --no-phase-disambiguate turns it off. Kept so old command lines work",
        conflicts_with = "no_phase_disambiguate"
    )]
    // Accepted so existing command lines keep working; phasing is on unless
    // --no-phase-disambiguate is given, so `feature_flags` ignores this value.
    phase_disambiguate: bool,

    #[arg(long = "no-phase-disambiguate", help = "[CAN CHANGE GENOTYPE OR FILTER] Turn off physical phasing of multiple-match diplotypes")]
    no_phase_disambiguate: bool,

    #[arg(long = "phase-readpair", help = "[CAN CHANGE GENOTYPE OR FILTER] Use read-pair (mate-pair) phasing for longer-range disambiguation")]
    phase_readpair: bool,

    #[arg(long = "changepoint-hybrid", help = "[CAN CHANGE GENOTYPE OR FILTER] Use paralog ratio changepoint detection for hybrid identification")]
    changepoint_hybrid: bool,

    #[arg(long = "het-check", help = "[LOG ONLY] Report *5/*5 hemizygosity (no heterozygous sites) in the log; changes no output file")]
    het_check: bool,

    #[arg(long = "spacer-cn-check", help = "[CAN CHANGE GENOTYPE OR FILTER] Flag calls as uncertain when spacer CN is inconsistent with CNV group")]
    spacer_cn_check: bool,

    #[arg(long = "consistency-check", help = "[CAN CHANGE GENOTYPE OR FILTER] Run post-hoc consistency checks (conversion map, mismatch rate, allele balance)")]
    consistency_check: bool,

    #[arg(long = "hmm-cnv", help = "[CAN CHANGE GENOTYPE OR FILTER] Use HMM-based CNV segmentation as fallback when consensus fails")]
    hmm_cnv: bool,

    #[arg(long = "clip-evidence", help = "[LOG ONLY] Write soft-clip clusters (candidate structural breakpoints) to the log; changes no output file")]
    clip_evidence: bool,

    #[arg(long = "d7-depth", help = "[LOG ONLY] Write a CYP2D7 sub-region depth profile (signals that fit *36 and *13 hybrids) to the log; changes no output file")]
    d7_depth: bool,

    #[arg(long = "kmer-validation", help = "[JSON BLOCK ONLY] Fill the Kmer_validation block of the JSON with an alignment-free k-mer paralog ratio check; changes no call")]
    kmer_validation: bool,

    #[arg(long = "candidate-ranking", help = "[JSON BLOCK ONLY] Add Candidate_ranking to the JSON: ranked genotypes in the call's CNV group, a site-wise decomposition and decision provenance (output only; uncalibrated)")]
    candidate_ranking: bool,

    #[arg(long = "evidence-table", help = "[JSON BLOCK ONLY] Add an Evidence block to the JSON: measured against predicted per zone; only the upstream zone is judged, on plain 4-copy calls (output only; changes no call)")]
    evidence_table: bool,

    #[arg(long = "zone-filter", help = "[CAN CHANGE GENOTYPE OR FILTER] Compute the Evidence block and replace Filter PASS with Upstream_zone_misfit when the judged upstream zone does not fit (genotype unchanged)")]
    zone_filter: bool,

    #[arg(long = "diplotype-list", help = "[JSON BLOCK ONLY] Add a Diplotype_list block to the JSON: on a plain two-copy call, every diplotype that still fits the read counts, each compared with the call (exploratory; output only; changes no call and no Filter)")]
    diplotype_list: bool,

    #[arg(long = "split-filter", help = "[JSON BLOCK ONLY] Add Data_filter and Genotype_filter to the JSON: every data-quality filter that was set, and every reason why matching against the star-allele definitions did not by itself give the diplotype (output only; changes no call and no Filter)")]
    split_filter: bool,
}

/// The effective feature flags for a parsed command line.
fn feature_flags(cli: &Cli) -> FeatureFlags {
    FeatureFlags {
        strand_bias_all: cli.strand_bias_all,
        // On by default; --fuzzy-match is a no-op kept for compatibility.
        fuzzy_match: !cli.no_fuzzy_match,
        // On by default; --phase-disambiguate is a no-op kept for compatibility.
        phase_disambiguate: !cli.no_phase_disambiguate,
        phase_readpair: cli.phase_readpair,
        changepoint_hybrid: cli.changepoint_hybrid,
        het_check: cli.het_check,
        spacer_cn_check: cli.spacer_cn_check,
        consistency_check: cli.consistency_check,
        hmm_cnv: cli.hmm_cnv,
        clip_evidence: cli.clip_evidence,
        d7_depth: cli.d7_depth,
        kmer_validation: cli.kmer_validation,
        candidate_ranking: cli.candidate_ranking,
        evidence_table: cli.evidence_table,
        zone_filter: cli.zone_filter,
        diplotype_list: cli.diplotype_list,
        split_filter: cli.split_filter,
    }
}

/// One log line for each given flag that has no effect, naming the flag that does (item 4 of
/// docs/design/2026-12-03-six-trust-items.md). The flags stay so old command lines keep working.
fn no_effect_flag_notes(cli: &Cli) -> Vec<&'static str> {
    let mut notes = Vec::new();
    if cli.fuzzy_match {
        notes.push("--fuzzy-match has no effect: fuzzy matching is on by default; --no-fuzzy-match turns it off");
    }
    if cli.phase_disambiguate {
        notes.push("--phase-disambiguate has no effect: phasing is on by default; --no-phase-disambiguate turns it off");
    }
    notes
}

/// Every `FeatureFlags` field name -> its effective value, as a JSON object.
/// Derived from the struct (`Serialize`), so a new flag cannot be left out.
fn feature_flags_json(features: &FeatureFlags) -> serde_json::Value {
    serde_json::to_value(features).expect("FeatureFlags is a struct of bools")
}

/// The confidence score of a finished call. `main` and the tests both call this, so they cannot drift.
fn confidence_for(call: &D6Call, star_combinations: &StarCombinations) -> cyrius_rs::caller::confidence::ConfidenceScore {
    cyrius_rs::caller::confidence::compute_confidence(
        &cyrius_rs::caller::confidence::ConfidenceInput {
            coverage_mad: call.coverage_mad,
            median_depth: call.median_depth,
            total_cn_raw: call.total_cn_raw.unwrap_or(0.0),
            spacer_cn_raw: call.spacer_cn_raw.unwrap_or(0.0),
            call_info: call.call_info.as_deref(),
            filter: call.filter.as_deref(),
            genotype: call.genotype.as_deref(),
            cnv_group: call.cnv_group.as_deref(),
            d67_snp_raw: call.d67_snp_raw.as_deref(),
            variant_raw_count: call.variant_raw_count.as_ref(),
            star_combinations,
        },
    )
}

/// Apply the zone filter rule to the call's Filter; log one warning when it fires. True iff the Filter changed.
fn apply_zone_filter(call: &mut D6Call, evidence: &serde_json::Value, sample_id: &str) -> bool {
    let new = cyrius_rs::caller::evidence::zone_filter(call.filter.clone(), evidence);
    if new == call.filter {
        return false;
    }
    let m = evidence["rows"].as_array()
        .and_then(|rows| rows.iter().find(|r| r["name"] == "zone_D43"))
        .map(|r| r["measured"].clone())
        .unwrap_or(serde_json::Value::Null);
    log::warn!(
        "Sample {}: the judged upstream zone (sites 74-116) does not fit the call (CYP2D6 share {}, n {}, z' {}); Filter PASS -> {}",
        sample_id, m["d6_share"], m["n"], m["z_prime"], cyrius_rs::caller::evidence::ZONE_FILTER_LABEL
    );
    call.filter = new;
    true
}

/// Everything after the Filter guards, in the one order the spec allows: compute the Evidence block (at most once,
/// only when a flag asks for it) -> zone filter rule (only with --zone-filter) -> confidence score from the final
/// Filter. `main` calls this exactly once; `compute_evidence` is how main injects `evidence_json`.
fn finish_call(
    call: &mut D6Call,
    features: &FeatureFlags,
    sample_id: &str,
    star_combinations: &StarCombinations,
    compute_evidence: impl FnOnce(&D6Call) -> serde_json::Value,
) -> (Option<serde_json::Value>, cyrius_rs::caller::confidence::ConfidenceScore) {
    let evidence = (features.evidence_table || features.zone_filter).then(|| compute_evidence(call));
    if features.zone_filter {
        if let Some(ev) = evidence.as_ref() {
            apply_zone_filter(call, ev, sample_id);
        }
    }
    let confidence = confidence_for(call, star_combinations);
    (evidence, confidence)
}

/// The fields of a finished call that the evidence predicate reads. `genotype` is the
/// JSON `Genotype` (the sorted call), so the predicate sees what the output shows.
fn call_view<'a>(c: &'a D6Call, genotype: Option<&'a str>) -> cyrius_rs::caller::evidence::CallView<'a> {
    cyrius_rs::caller::evidence::CallView {
        total_cn: c.total_cn,
        cnv_group: c.cnv_group.as_deref(),
        spacer_cn: c.spacer_cn,
        cnv_consensus: c.cnv_consensus.as_deref(),
        exon9_cn: c.exon9_cn,
        genotype,
        total_cn_raw: c.total_cn_raw,
    }
}

/// The JSON `Evidence` value for a finished call. Any error, and any panic anywhere in
/// the evidence code, becomes `{"status": "error", "error": ...}`; the call is never touched.
fn evidence_json(
    call: &D6Call,
    genotype: Option<&str>,
    bam_name: &str,
    reference: Option<&str>,
    index: Option<&str>,
    snp_db: &SnpLookup,
) -> serde_json::Value {
    use cyrius_rs::caller::evidence;
    let work = || -> Result<serde_json::Value, String> {
        let (numbers, d6, d7) = evidence::numbers(bam_name, reference, index, snp_db)?;
        let view = call_view(call, genotype);
        Ok(evidence::block(&view, &numbers, &d6, &d7, &evidence::frozen()))
    };
    let result = match std::panic::catch_unwind(std::panic::AssertUnwindSafe(work)) {
        Ok(r) => r,
        Err(payload) => {
            let msg = payload
                .downcast_ref::<&str>()
                .map(|s| s.to_string())
                .or_else(|| payload.downcast_ref::<String>().cloned())
                .unwrap_or_else(|| "unknown panic".to_string());
            Err(format!("evidence code panicked: {msg}"))
        }
    };
    result.unwrap_or_else(|m| {
        log::warn!("Evidence block failed: {}", m);
        serde_json::json!({"status": "error", "error": m})
    })
}

/// The JSON `Diplotype_list` value for a finished call. A panic anywhere in the list code becomes `no_list`
/// with the reason `internal_error: ...`; the call is never touched.
fn diplotype_list_json(
    call: &D6Call,
    genotype: Option<&str>,
    dstar: &HashMap<String, String>,
    functionality: &HashMap<String, HaplotypeFunctionality>,
) -> serde_json::Value {
    use cyrius_rs::caller::diplotype_list as list;
    no_list_on_panic(|| {
        let facts = list::CallFacts {
            view: call_view(call, genotype),
            variants_called: call.variants_called.as_deref(),
            raw_count: call.variant_raw_count.as_ref(),
            uncallable: call.uncallable_target_sites.as_deref(),
            resolved_by: call.resolved_by,
            call_info: call.call_info.as_deref(),
            masked: call.strand_masked.as_deref().unwrap_or(&[]),
        };
        list::block(&facts, &list::Tables { dstar, functionality }, &list::Settings::AGREED)
    })
}

/// Runs the list code; a panic becomes a `no_list` block that names it.
fn no_list_on_panic(work: impl FnOnce() -> serde_json::Value) -> serde_json::Value {
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(work)) {
        Ok(block) => block,
        Err(payload) => {
            let msg = payload
                .downcast_ref::<&str>()
                .map(|s| s.to_string())
                .or_else(|| payload.downcast_ref::<String>().cloned())
                .unwrap_or_else(|| "unknown panic".to_string());
            cyrius_rs::caller::diplotype_list::no_list(vec![format!("internal_error: {msg}")])
        }
    }
}

/// `Phase_pairs_truncated`: `null` when the phase step did not run, otherwise
/// whether `Phase_pairs` is cut short by a read error.
fn phase_pairs_truncated_json(truncated: Option<bool>) -> serde_json::Value {
    match truncated {
        None => serde_json::Value::Null,
        Some(t) => serde_json::json!(t),
    }
}

/// The JSON `Phase_pairs`: null when the phase step did not run, else one
/// object per pair it counted, in the order it evaluated them. `cis` includes
/// the anchored both-REF fragments, which `rr` reports on their own.
fn phase_pairs_json(pairs: Option<&[PairEvidence]>) -> serde_json::Value {
    match pairs {
        None => serde_json::Value::Null,
        Some(pairs) => pairs
            .iter()
            .map(|p| {
                serde_json::json!({
                    "a": p.va,
                    "b": p.vb,
                    "distance_bp": p.distance_bp(),
                    "cis": p.counts.cis(),
                    "trans": p.counts.trans(),
                    "rr": p.counts.rr_anchored,
                })
            })
            .collect(),
    }
}

/// One block of `CN_evidence`: what one copy-number mixture saw. `cn_source`
/// is written in the block of the total only.
fn gmm_evidence_json(e: &GmmEvidence, cn_source: Option<&str>) -> serde_json::Value {
    let mut block = serde_json::Map::new();
    block.insert("raw_value".to_string(), serde_json::json!(e.raw_value));
    block.insert("scaled_value".to_string(), serde_json::json!(e.scaled_value));
    block.insert("value_shift".to_string(), serde_json::json!(e.value_shift));
    block.insert("posterior_cutoff".to_string(), serde_json::json!(e.posterior_cutoff));
    block.insert("p_value_cutoff".to_string(), serde_json::json!(e.p_value_cutoff));
    block.insert("best_state".to_string(), serde_json::json!(e.best_state));
    block.insert("best_posterior".to_string(), serde_json::json!(e.best_posterior));
    block.insert("best_tail_p".to_string(), serde_json::json!(e.best_tail_p));
    block.insert("gate".to_string(), serde_json::json!(e.gate.map(GmmGate::as_str)));
    if let Some(source) = cn_source {
        block.insert("cn_source".to_string(), serde_json::json!(source));
    }
    let states: Vec<serde_json::Value> = e
        .states
        .iter()
        .map(|s| {
            serde_json::json!({
                "cn": s.cn,
                "mu": s.mu,
                "sd": s.sd,
                "prior": s.prior,
                "posterior": s.posterior,
            })
        })
        .collect();
    block.insert("states".to_string(), serde_json::Value::Array(states));
    serde_json::Value::Object(block)
}

/// The JSON `CN_evidence`: null when the run ended before the two mixtures
/// ran, else one block for the total copy number and one for the spacer.
/// `cn_source` says where the total came from: the mixture (`gmm`), the
/// rounded raw value (`rounded_raw_value`), or nowhere (`no_call`).
/// The count fields of one zone, into `zone`. All are null when `tally` is `None` (the vote was not used).
fn zone_tally_fields(zone: &mut serde_json::Map<String, serde_json::Value>, tally: Option<&ZoneTally>) {
    use serde_json::json;
    zone.insert("sites_with_call".into(), json!(tally.map(|t| t.sites_with_call)));
    zone.insert("winner".into(), json!(tally.and_then(|t| t.winner).map(|w| w.0)));
    zone.insert("winner_count".into(), json!(tally.and_then(|t| t.winner).map(|w| w.1)));
    zone.insert("runner_up".into(), json!(tally.and_then(|t| t.runner_up).map(|r| r.0)));
    zone.insert("runner_up_count".into(), json!(tally.and_then(|t| t.runner_up).map(|r| r.1)));
    zone.insert("min_required".into(), json!(tally.map(|t| t.min_required)));
}

/// `Structure_vote`: what the structure vote saw (item 6 part 2). Null when the run ended before the vote.
fn structure_vote_json(call: &D6Call) -> serde_json::Value {
    use serde_json::{json, Map, Value};
    let Some(sv) = call.structure_vote.as_ref() else {
        return Value::Null;
    };
    let e = &sv.evidence;
    let mut a = Map::new();
    a.insert("route".into(), json!(e.a_route.as_str()));
    zone_tally_fields(&mut a, e.a_tally.as_ref());
    a.insert("value_used".into(), json!(sv.used.exon9_and_downstream));
    let mut b = Map::new();
    zone_tally_fields(&mut b, Some(&e.b_tally));
    b.insert("filled_from_neighbor".into(), json!(e.b_filled_from_neighbor));
    b.insert("value_used".into(), json!(sv.used.exon9_to_intron4));
    let mut c = Map::new();
    zone_tally_fields(&mut c, Some(&e.c_tally));
    c.insert("filled_from_neighbor".into(), json!(e.c_filled_from_neighbor));
    c.insert("value_used".into(), json!(sv.used.intron4_to_intron1));
    let mut d = Map::new();
    zone_tally_fields(&mut d, Some(&e.d_tally));
    d.insert("sites_equal_total_minus_2".into(), json!(e.d_sites_equal_total_minus_2));
    d.insert("loose_rule_used".into(), json!(e.d_loose_rule_used));
    d.insert("value_used".into(), json!(sv.used.intron1_upstream));
    json!({
        "vote_tag": sv.vote_tag,
        "tag_source": sv.tag_source.as_str(),
        "mismatch": sv.mismatch,
        "exon9_and_downstream": a,
        "exon9_to_intron4": b,
        "intron4_to_intron1": c,
        "intron1_upstream": d,
    })
}

fn cn_evidence_json(call: &D6Call) -> serde_json::Value {
    let Some(evidence) = call.cn_evidence.as_ref() else {
        return serde_json::Value::Null;
    };
    let cn_source = if call.high_cn_low_confidence {
        "rounded_raw_value"
    } else if evidence.total.gate.is_none() {
        "gmm"
    } else {
        "no_call"
    };
    serde_json::json!({
        "total": gmm_evidence_json(&evidence.total, Some(cn_source)),
        "spacer": gmm_evidence_json(&evidence.spacer, None),
    })
}

/// The JSON of one no-call reason: `reason` first, then its own fields.
fn no_call_reason_json(reason: &NoCallReason) -> serde_json::Value {
    let mut block = serde_json::Map::new();
    block.insert("reason".to_string(), serde_json::json!(reason.as_str()));
    match reason {
        NoCallReason::AlignmentFileUnreadable { message }
        | NoCallReason::DepthNormalizationFailed { message }
        | NoCallReason::AlleleCountsUnreadable { message }
        | NoCallReason::HaplotypeEvidenceUnreadable { message } => {
            block.insert("message".to_string(), serde_json::json!(message));
        }
        NoCallReason::NoNormalizedDepth => {}
        NoCallReason::TotalCnNotCalled { total_cn_raw, spacer_cn_raw, gate } => {
            block.insert("total_cn_raw".to_string(), serde_json::json!(total_cn_raw));
            block.insert("spacer_cn_raw".to_string(), serde_json::json!(spacer_cn_raw));
            block.insert("gate".to_string(), serde_json::json!(gate.map(GmmGate::as_str)));
        }
        NoCallReason::CnvGroupNotReportable { tag } => {
            block.insert("tag".to_string(), serde_json::json!(tag));
        }
        NoCallReason::NoStarAlleleCall { call_info, matched } => {
            block.insert("call_info".to_string(), serde_json::json!(call_info));
            block.insert("matched".to_string(), serde_json::json!(matched));
        }
        NoCallReason::Cyp2d6ContigNotInHeader { contig, path } => {
            block.insert("contig".to_string(), serde_json::json!(contig));
            block.insert("path".to_string(), serde_json::json!(path));
        }
    }
    serde_json::Value::Object(block)
}

/// The text a no-call reason is known by when none was stored. Expected on 0
/// records.
const NOT_RECORDED: &str = "not_recorded";

/// The JSON `No_call`: an object exactly when the Genotype is null, else
/// null, whatever reason is stored. An empty text counts as a Genotype.
fn no_call_json(call: &D6Call) -> serde_json::Value {
    if call.genotype.is_some() {
        return serde_json::Value::Null;
    }
    match call.no_call_reason.as_ref() {
        Some(reason) => no_call_reason_json(reason),
        None => serde_json::json!({ "reason": NOT_RECORDED }),
    }
}

/// The reason and its numbers, for the log line of a no-call.
fn no_call_reason_text(reason: Option<&NoCallReason>) -> String {
    match reason {
        Some(r) => format!("{} {}", r.as_str(), no_call_reason_json(r)),
        None => NOT_RECORDED.to_string(),
    }
}

/// Settles the reason of a no-call once the caller has returned, and writes
/// its one log line. A record with a Genotype is not touched. When the header
/// was read and lacks a CYP2D6 contig (`missing_contig`), the reason becomes
/// `cyp2d6_contig_not_in_header`, with the first reason's text as `path`.
fn settle_no_call(call: &mut D6Call, missing_contig: Option<&str>, sample_id: &str) {
    if call.genotype.is_some() {
        return;
    }
    let first = call.no_call_reason.take();
    if first.is_none() {
        log::warn!("Sample {}: no call, and no reason was recorded for it", sample_id);
    }
    match missing_contig {
        Some(contig) => {
            log::warn!(
                "Sample {}: no call: the CYP2D6 contig {} is not in the alignment header; the run ended in: {}",
                sample_id,
                contig,
                no_call_reason_text(first.as_ref())
            );
            let path = first.as_ref().map_or(NOT_RECORDED, NoCallReason::as_str).to_string();
            call.no_call_reason =
                Some(NoCallReason::Cyp2d6ContigNotInHeader { contig: contig.to_string(), path });
        }
        None => {
            log::warn!("Sample {}: no call: {}", sample_id, no_call_reason_text(first.as_ref()));
            call.no_call_reason = first;
        }
    }
}

/// The JSON `Repair`: null unless the retry that adds one copy gave the
/// call. It covers only that retry.
fn repair_json(call: &D6Call) -> serde_json::Value {
    match call.repair.as_ref() {
        None => serde_json::Value::Null,
        Some(r) => serde_json::json!({
            "kind": "add_one_copy",
            "variant": r.variant,
            "count_from": r.count_from,
            "count_to": r.count_to,
            "alternatives": r.alternatives,
        }),
    }
}

/// Adds the keys that write out what the caller already knows. They come
/// after every existing key, always in this one order: `No_call`, `Repair`,
/// `CN_evidence`, `Structure_vote`. Built so far: `No_call`, `Repair`,
/// `CN_evidence`.
fn insert_trust_keys(call_json: &mut serde_json::Value, call: &D6Call) {
    let record = call_json.as_object_mut().expect("call_json is a JSON object");
    record.insert("No_call".to_string(), no_call_json(call));
    record.insert("Repair".to_string(), repair_json(call));
    record.insert("CN_evidence".to_string(), cn_evidence_json(call));
    record.insert("Structure_vote".to_string(), structure_vote_json(call));
}

/// The `Filter` values that `--spacer-cn-check` and `--consistency-check` may replace.
fn checks_may_replace(filter: &str) -> bool {
    matches!(filter, "PASS" | "Fuzzy_match" | "Unknown_sites_unmatched" | "Unknown_sites_resolved")
}

/// The `Filter` after `--spacer-cn-check` and `--consistency-check`: the first failed check replaces a `Filter` that
/// they may replace. Every failed check goes into `facts` for `--split-filter`. `consistency` runs the consistency
/// checks, quiet or not; without `split_filter` it is called only when its answer can change the `Filter`.
fn apply_data_checks(
    mut filter: String,
    spacer_misfit: bool,
    consistency: Option<impl FnOnce(bool) -> Vec<String>>,
    split_filter: bool,
    facts: &mut FilterFacts,
) -> String {
    facts.spacer_cn_inconsistent = spacer_misfit;
    if spacer_misfit && checks_may_replace(&filter) {
        filter = "Spacer_CN_inconsistent".to_string();
    }
    let replaces = checks_may_replace(&filter);
    if let Some(run) = consistency.filter(|_| replaces || split_filter) {
        facts.consistency_flags = run(!replaces);
        if let (true, Some(first)) = (replaces, facts.consistency_flags.first()) {
            filter = first.clone();
        }
    }
    filter
}

/// Adds the two fields of `--split-filter`. The Evidence block counts only with `--zone-filter`, as for the `Filter`.
fn insert_split_filter(
    call_json: &mut serde_json::Value,
    call: &D6Call,
    features: &FeatureFlags,
    header_drops_multimappers: Option<bool>,
    evidence: Option<&serde_json::Value>,
) {
    use cyrius_rs::caller::split_filter;
    let zone_evidence = evidence.filter(|_| features.zone_filter);
    let data = split_filter::data_filter(call, MAD_THRESHOLD, header_drops_multimappers, zone_evidence);
    let genotype = split_filter::genotype_filter(call);
    let record = call_json.as_object_mut().expect("call_json is a JSON object");
    record.insert("Data_filter".to_string(), serde_json::json!(data));
    record.insert("Genotype_filter".to_string(), serde_json::json!(genotype));
}

/// Whether a step that turned the `;`-joined call `before` into `after`
/// narrowed it, i.e. left fewer options.
fn narrows_call(before: &str, after: &str) -> bool {
    after.split(';').count() < before.split(';').count()
}

/// Write a file, exiting with a clear error message on failure.
fn write_file_or_exit(path: &str, content: &str) {
    if let Err(e) = std::fs::write(path, content) {
        eprintln!("Cannot write output file {}: {}", path, e);
        std::process::exit(1);
    }
}

/// Prepare all resources from embedded data files.
///
/// Also returns the alignment header's contig names, or `None` when the header
/// could not be read. The header is read exactly once here, because the genome
/// autodetect and the caller's missing-contig check want the same list; before
/// this the file was opened and its header walked twice, one statement apart.
fn prepare_resource(
    genome_arg: &str,
    input_file: &str,
    index_name: Option<&str>,
) -> (ResourceInfo, Option<Vec<String>>) {
    let header_contigs = match header_contig_names(input_file, index_name) {
        Ok(contigs) => Some(contigs),
        Err(e) => {
            // Preserve the autodetect fallback exactly as it was: the "38"
            // style (no "chr" prefix), announced with the same message at the
            // same level, and only when autodetect is what cannot be done.
            // The main pipeline will surface a proper no-call.
            if genome_arg == "autodetect" {
                log::warn!(
                    "Could not open {} for chromosome autodetect ({}); assuming GRCh38 without 'chr' prefix",
                    input_file, e
                );
            }
            log::warn!(
                "Could not read the header of {} to check for the CYP2D6 contig: {}",
                input_file,
                e
            );
            None
        }
    };

    let genome = if genome_arg == "autodetect" {
        let chr_prefixed = match header_contigs.as_deref() {
            Some(contigs) => header_has_chr_prefix(contigs),
            // No header to judge by; keep the historical default.
            None => false,
        };
        if chr_prefixed {
            "chr38".to_string()
        } else {
            "38".to_string()
        }
    } else {
        genome_arg.to_string()
    };

    let gmm_parameter = parse_gmm_file(data::GMM_PARAMS);
    let region_dic = parse_region_file(data::REGION_BED, &genome);
    let snp_db = get_snp_position(data::SNP_FILE, &genome, None);
    let var_db = get_snp_position(data::TARGET_VARIANT, &genome, None);
    let var_homo_db = get_snp_position(data::TARGET_VARIANT_HOMO, &genome, None);

    let mut haplotype_db = HashMap::new();
    for &variant in HAPLOTYPE_VAR {
        haplotype_db.insert(
            variant.to_string(),
            get_snp_position(data::HAPLOTYPE_FILE, &genome, Some(variant)),
        );
    }

    let mut var_list = get_var_names(data::TARGET_VARIANT);
    var_list.extend(get_var_names(data::TARGET_VARIANT_HOMO));

    // No combination table: `d6_star_caller` builds the one its CNV tag needs (#41).
    let star_combinations = get_hap_table(data::STAR_TABLE, &[]);

    (
        ResourceInfo {
            genome,
            gmm_parameter,
            region_dic,
            snp_db,
            var_db,
            var_homo_db,
            haplotype_db,
            var_list,
            star_combinations,
        },
        header_contigs,
    )
}

/// Main CYP2D6 star allele calling pipeline.
fn d6_star_caller(
    bam_path: &str,
    params: &ResourceInfo,
    threads: usize,
    count_file: Option<&str>,
    reference_fasta: Option<&str>,
    index_name: Option<&str>,
    features: &FeatureFlags,
) -> D6Call {
    // 1. Read counting and normalization
    let normalized_depth = if let Some(cf) = count_file {
        let mut reader = match open_alignment_file_with_index(bam_path, reference_fasta, index_name) {
            Ok(r) => r,
            Err(e) => {
                log::error!("Cannot open alignment file {}: {}", bam_path, e);
                return D6Call::no_call(
                    0.0,
                    0.0,
                    NoCallReason::AlignmentFileUnreadable { message: e.to_string() },
                );
            }
        };
        cyrius_rs::depth_calling::bin_count::get_read_length(&mut reader)
            .and_then(|read_length| get_normed_depth_from_count(cf, &params.region_dic, read_length))
    } else {
        get_normed_depth(bam_path, &params.region_dic, threads, reference_fasta, index_name)
    };
    let normalized_depth = match normalized_depth {
        Ok(d) => d,
        Err(e) => {
            log::error!("Depth normalization failed: {}", e);
            return D6Call::no_call(
                0.0,
                0.0,
                NoCallReason::DepthNormalizationFailed { message: e.to_string() },
            );
        }
    };

    // No-call after normalization
    if normalized_depth.normalized.get("d67").and_then(|v| *v).is_none() {
        return D6Call {
                rep7_mapq0_fraction: normalized_depth.rep7_mapq0_fraction,
                ..D6Call::no_call(
                    normalized_depth.mad,
                    normalized_depth.mediandepth,
                    NoCallReason::NoNormalizedDepth,
                )
            };
    }

    // 2. GMM and CN call
    let d67_depth = normalized_depth.normalized["d67"].unwrap();
    let spacer_depth = normalized_depth.normalized.get("spacer").and_then(|v| *v).unwrap_or(0.0);

    let mut gmm_d67 = Gmm::new();
    gmm_d67.set_gmm_par(&params.gmm_parameter, "d67");
    let gcall_d67 = gmm_d67.gmm_call(d67_depth);

    let mut gmm_spacer = Gmm::new();
    gmm_spacer.set_gmm_par(&params.gmm_parameter, "spacer");
    let gcall_spacer = gmm_spacer.gmm_call(spacer_depth);
    // What the two mixtures saw, for the output key `CN_evidence`. It is
    // written out only: no step below reads it.
    let cn_evidence = CnEvidence {
        total: gmm_d67.posteriors(d67_depth),
        spacer: gmm_spacer.posteriors(spacer_depth),
    };

    let mut high_cn_low_confidence = false;
    let raw_cn_call = if gcall_d67.cn.is_none() && gcall_d67.depth_value > HIGH_CN_DEPTH_THRESHOLD {
        high_cn_low_confidence = true;
        RawCnCall {
            d67_cn: Some(gcall_d67.depth_value.round() as u32),
            d67_depth: gcall_d67.depth_value,
            spacer_cn: gcall_spacer.cn,
            spacer_depth: gcall_spacer.depth_value,
        }
    } else {
        RawCnCall {
            d67_cn: gcall_d67.cn,
            d67_depth: gcall_d67.depth_value,
            spacer_cn: gcall_spacer.cn,
            spacer_depth: gcall_spacer.depth_value,
        }
    };

    // 3. Get allele counts (parallel when threads > 1). Each worker opens its
    // own reader. A failed open or a failed BAM fetch is a no-call: reads that
    // could not be looked at are not the same as zero reads.
    let open = || {
        open_alignment_file_with_index(bam_path, reference_fasta, index_name)
            .map_err(|e| format!("cannot open alignment file {}: {}", bam_path, e))
    };
    let allele_counts: Result<_, String> = if threads > 1 {
        std::thread::scope(|s| {
            let h_snp = s.spawn(|| get_supporting_reads(&mut open()?, &params.snp_db));
            let h_var = s.spawn(|| get_supporting_reads_single_region(&mut open()?, &params.var_db, None));
            let h_ins = s.spawn(|| get_allele_counts_var42128936(&mut open()?, &params.genome));
            let h_homo = s.spawn(|| get_supporting_reads(&mut open()?, &params.var_homo_db));

            let (snp_d6, snp_d7, snp_crossing) = h_snp.join().unwrap()?;
            let (var_alt, var_ref, var_alt_forward, var_alt_reverse) = h_var.join().unwrap()?;
            let (ref_read, long_ins_read, short_ins_read) = h_ins.join().unwrap()?;
            let (var_homo_alt, var_homo_ref, _) = h_homo.join().unwrap()?;
            Ok((snp_d6, snp_d7, snp_crossing, var_alt, var_ref, var_alt_forward, var_alt_reverse,
             ref_read, long_ins_read, short_ins_read, var_homo_alt, var_homo_ref))
        })
    } else {
        (|| {
            let mut reader = open()?;
            let (snp_d6, snp_d7, snp_crossing) = get_supporting_reads(&mut reader, &params.snp_db)?;
            let (var_alt, var_ref, var_alt_forward, var_alt_reverse) =
                get_supporting_reads_single_region(&mut reader, &params.var_db, None)?;
            let (ref_read, long_ins_read, short_ins_read) =
                get_allele_counts_var42128936(&mut reader, &params.genome)?;
            let (var_homo_alt, var_homo_ref, _) = get_supporting_reads(&mut reader, &params.var_homo_db)?;
            Ok((snp_d6, snp_d7, snp_crossing, var_alt, var_ref, var_alt_forward, var_alt_reverse,
             ref_read, long_ins_read, short_ins_read, var_homo_alt, var_homo_ref))
        })()
    };
    let (snp_d6, snp_d7, snp_crossing, mut var_alt, mut var_ref, var_alt_forward, var_alt_reverse,
     ref_read, long_ins_read, short_ins_read, var_homo_alt, var_homo_ref) = match allele_counts {
        Ok(v) => v,
        Err(e) => {
            log::error!("Cannot read allele counts: {}", e);
            return D6Call {
                rep7_mapq0_fraction: normalized_depth.rep7_mapq0_fraction,
                cn_evidence: Some(cn_evidence),
                high_cn_low_confidence,
                ..D6Call::no_call(
                    normalized_depth.mad,
                    normalized_depth.mediandepth,
                    NoCallReason::AlleleCountsUnreadable { message: e.to_string() },
                )
            };
        }
    };

    update_var42128936(
        &params.var_list,
        &mut var_alt,
        &mut var_ref,
        ref_read,
        long_ins_read,
        short_ins_read,
    );
    let var_alt_original = var_alt.clone();

    // Build raw count dict
    let mut raw_count = IndexMap::new();
    let non_homo_count = var_alt.len();
    for (i, var_name) in params.var_list.iter().enumerate() {
        if i < non_homo_count {
            if NOISY_VAR.contains(&var_name.as_str()) {
                raw_count.insert(
                    var_name.clone(),
                    format!(
                        "{}({}:{}),{}",
                        var_alt[i], var_alt_forward[i], var_alt_reverse[i], var_ref[i]
                    ),
                );
            } else {
                raw_count.insert(var_name.clone(), format!("{},{}", var_alt[i], var_ref[i]));
            }
        } else {
            let homo_idx = i - non_homo_count;
            raw_count.insert(
                var_name.clone(),
                format!("{},{}", var_homo_alt[homo_idx], var_homo_ref[homo_idx]),
            );
        }
    }

    // No-call due to total CN
    if raw_cn_call.d67_cn.is_none() {
        let reason = NoCallReason::TotalCnNotCalled {
            total_cn_raw: raw_cn_call.d67_depth,
            spacer_cn_raw: raw_cn_call.spacer_depth,
            gate: cn_evidence.total.gate,
        };
        return D6Call {
            coverage_mad: normalized_depth.mad,
            median_depth: normalized_depth.mediandepth,
            total_cn: None, spacer_cn: raw_cn_call.spacer_cn,
            total_cn_raw: Some(raw_cn_call.d67_depth), spacer_cn_raw: Some(raw_cn_call.spacer_depth),
            variants_called: None, cnv_group: None, genotype: None, filter: None,
            raw_star_allele: None, call_info: None, exon9_cn: None, cnv_consensus: None,
            d67_snp_call: None, d67_snp_raw: None, variant_raw_count: Some(raw_count),
            kmer_validation: None, resolver_posterior: None, candidate_ranking: None, strand_masked: None,
            resolved_by: None, phase_pairs: None, phase_pairs_truncated: None,
            rep7_mapq0_fraction: normalized_depth.rep7_mapq0_fraction,
            uncallable_target_sites: None,
            cn_evidence: Some(cn_evidence),
            high_cn_low_confidence,
            no_call_reason: Some(reason),
            repair: None,
            structure_vote: None,
            filter_facts: FilterFacts::default(),
        };
    }

    let total_cn = raw_cn_call.d67_cn.unwrap();

    // 4. Call CNV and hybrids
    let d6_fraction = get_fraction(&snp_d6, &snp_d7);
    let raw_d6_cn: Vec<f64> = d6_fraction
        .iter()
        .map(|&a| cyrius_rs::stats::python_round3(total_cn as f64 * a))
        .collect();
    let cn_call_snp = call_cn_snp(total_cn, &snp_d6, &snp_d7, 0.6);

    let exon9gc_call_stringent = if snp_d6.len() > EXON9_SITE2 && snp_d7.len() > EXON9_SITE2 {
        call_exon9gc(
            &snp_d6[EXON9_SITE1..=EXON9_SITE2],
            &snp_d7[EXON9_SITE1..=EXON9_SITE2],
            Some(total_cn),
        )
    } else {
        None
    };

    let (cnvtag, consensus) = get_cnvtag(
        total_cn,
        &raw_d6_cn,
        &cn_call_snp,
        exon9gc_call_stringent,
        raw_cn_call.spacer_cn,
    );
    // Item 6 part 2: the vote worked out again, with its counts and routes (`Structure_vote`).
    let vote_evidence = vote_evidence(total_cn, &raw_d6_cn, &cn_call_snp, exon9gc_call_stringent, raw_cn_call.spacer_cn);
    let vote_tag = cnvtag.clone();
    let mut tag_source = if cnvtag.is_some() { TagSource::Vote } else { TagSource::None };

    // Format consensus string
    let consensus_str = format!(
        "{},{},{},{},{}",
        consensus.rep,
        consensus.exon9_and_downstream.map_or("None".to_string(), |v| v.to_string()),
        consensus.exon9_to_intron4.map_or("None".to_string(), |v| v.to_string()),
        consensus.intron4_to_intron1.map_or("None".to_string(), |v| v.to_string()),
        consensus.intron1_upstream.map_or("None".to_string(), |v| v.to_string()),
    );
    let cn_call_snp_str = cn_call_snp
        .iter()
        .map(|c| c.map_or("None".to_string(), |v| v.to_string()))
        .collect::<Vec<_>>()
        .join(",");
    let raw_d6_cn_str = raw_d6_cn
        .iter()
        .map(|v| v.to_string())
        .collect::<Vec<_>>()
        .join(",");

    // Feature: changepoint_hybrid — use CBS on D6/D7 ratio to detect hybrids
    let cnvtag = if features.changepoint_hybrid && cnvtag.is_none() {
        let cp_result = cyrius_rs::caller::changepoint::detect_changepoints(
            &snp_d6, &snp_d7, 5, 3.0, 5,
        );
        if cp_result.is_hybrid {
            log::info!(
                "changepoint_hybrid: detected hybrid pattern ({} segments, overall_ratio={:.3})",
                cp_result.segments.len(),
                cp_result.overall_ratio,
            );
            for (i, seg) in cp_result.segments.iter().enumerate() {
                log::info!(
                    "  segment {}: idx {}..{}, mean_ratio={:.3}, n_valid={}",
                    i, seg.start_idx, seg.end_idx, seg.mean_ratio, seg.n_valid,
                );
            }
        }
        let suggested = cyrius_rs::caller::changepoint::suggest_cnv_from_changepoints(
            &cp_result, None, total_cn,
        );
        if let Some(ref tag) = suggested {
            log::info!("changepoint_hybrid: suggesting CNV tag '{}'", tag);
            tag_source = TagSource::ChangepointHybrid;
        }
        suggested.or(cnvtag)
    } else {
        cnvtag
    };

    // Feature: hmm_cnv — HMM-based segmentation as fallback when consensus fails
    let cnvtag = if features.hmm_cnv && cnvtag.is_none() {
        // Emission SD is measured on the per-site D6-CN profile the HMM runs
        // over. The depth GMM's `sd` describes normalised depth over the whole
        // D6+D7 region and is 4-10x too small here (review findings #15/#81).
        let sd_per_copy =
            cyrius_rs::caller::hmm_cnv::estimate_sd_per_copy(&raw_d6_cn, &snp_d6, &snp_d7);
        let hmm_params =
            cyrius_rs::caller::hmm_cnv::HmmParams::from_sd_per_copy(total_cn, sd_per_copy);
        let hmm_result = cyrius_rs::caller::hmm_cnv::hmm_segment(
            &raw_d6_cn, &snp_d6, &snp_d7, total_cn, &hmm_params,
        );
        let hmm_tag = cyrius_rs::caller::hmm_cnv::classify_segments(
            &hmm_result.segments, total_cn, raw_cn_call.spacer_cn,
        );
        log::info!(
            "hmm_cnv: profile-estimated sd_per_copy={:.3}, segmented into {} segments",
            sd_per_copy,
            hmm_result.segments.len(),
        );
        for (i, seg) in hmm_result.segments.iter().enumerate() {
            log::info!(
                "  segment {}: idx {}..{}, cn={}, n_valid={}, mean_obs={:.2}",
                i, seg.start_idx, seg.end_idx, seg.cn, seg.n_valid, seg.mean_obs,
            );
        }
        if hmm_tag.is_some() {
            tag_source = TagSource::HmmCnv;
        }
        match hmm_tag {
            Some(ref tag) => log::info!("hmm_cnv: suggesting CNV tag '{}'", tag),
            None => log::info!("hmm_cnv: segment pattern did not match any known CNV group"),
        }
        hmm_tag
    } else {
        cnvtag
    };

    let mismatch = vote_evidence.differs_from(&consensus);
    if mismatch {
        log::warn!(
            "Structure_vote: the zone values worked out again ({:?}) differ from the consensus the caller used ({:?})",
            vote_evidence, consensus
        );
    }
    let structure_vote = StructureVote { evidence: vote_evidence, used: consensus.clone(), vote_tag, tag_source, mismatch };

    // Feature: het_check — detect hemizygosity (zero het sites = deletion)
    if features.het_check {
        let het_result = cyrius_rs::caller::het_check::check_hemizygosity(
            &snp_d6, &snp_d7, 10, 3, 0.1,
        );
        log::info!(
            "het_check: n_het={}, n_adequate={}, het_frac={:.3}, hemizygous={}",
            het_result.n_het_sites,
            het_result.n_adequate_depth,
            het_result.het_fraction,
            het_result.is_hemizygous,
        );
        if het_result.is_hemizygous {
            if let Some(ref tag) = cnvtag {
                log::info!(
                    "het_check: hemizygous sample with CNV tag '{}' — possible deletion",
                    tag
                );
            }
        }
    }

    // Feature: clip_evidence — detect soft-clip clusters as structural breakpoint evidence
    if features.clip_evidence {
        let chrom = &params.var_db.nchr;
        let clip_ev = cyrius_rs::caller::clip_evidence::detect_clip_clusters(
            bam_path, chrom, 42123000, 42146000, reference_fasta,
        );
        if let Some(ref ev) = clip_ev {
            let signals = cyrius_rs::caller::clip_evidence::classify_clip_signals(ev);
            log::info!(
                "clip_evidence: {} clusters, {} total clipped reads, \
                 d6_body={}, rep6_spacer={}, spacer={}, d7={}",
                signals.n_clusters, ev.total_clipped_reads,
                signals.d6_body_breakpoint, signals.rep6_spacer_breakpoint,
                signals.spacer_breakpoint, signals.d7_breakpoint,
            );
            for cluster in &ev.clusters {
                log::info!(
                    "  cluster pos={}: left={} right={}",
                    cluster.position, cluster.left_count, cluster.right_count,
                );
            }
        }
    }

    // Feature: d7_depth — CYP2D7 sub-region depth profiling for hybrid confirmation
    if features.d7_depth {
        let chrom = &params.var_db.nchr;
        if let Some(profile) = cyrius_rs::caller::d7_depth::compute_d7_depth(
            bam_path, chrom, reference_fasta,
        ) {
            let signals = cyrius_rs::caller::d7_depth::classify_d7_signals(&profile);
            log::info!(
                "d7_depth: D7_exon9={:.1}x, D7_in4_in8={:.1}x, D7_ex2_in8={:.1}x, D7_5pr_in1={:.1}x",
                profile.d7_exon9.avg_depth, profile.d7_in4_in8.avg_depth,
                profile.d7_ex2_in8.avg_depth, profile.d7_5pr_in1.avg_depth,
            );
            log::info!(
                "d7_depth: exon9/body_ratio={:.3} (elevated={}), 3pr/5pr_ratio={:.3} (depleted={})",
                signals.exon9_body_ratio, signals.exon9_elevated,
                signals.three_prime_five_prime_ratio, signals.three_prime_depleted,
            );
            if signals.exon9_elevated {
                log::info!("d7_depth: D7 exon9 elevated — consistent with *36 gene conversion");
            }
            if signals.three_prime_depleted {
                log::info!("d7_depth: D7 3' region depleted — consistent with *13 (D7→D6 conversion at exon2-intron4)");
            }
        }
    }

    // No-call due to CNV group. A tag outside the accepted vocabulary is
    // logged, never reported as the CNV_group (escalation E2).
    if reportable_cnvtag(cnvtag.as_deref()).is_none() {
        if let Some(tag) = &cnvtag {
            log::warn!("CNV tag \"{}\" is not in the accepted vocabulary -- no-call", tag);
        }
        return D6Call {
            coverage_mad: normalized_depth.mad,
            median_depth: normalized_depth.mediandepth,
            total_cn: Some(total_cn), spacer_cn: raw_cn_call.spacer_cn,
            total_cn_raw: Some(raw_cn_call.d67_depth), spacer_cn_raw: Some(raw_cn_call.spacer_depth),
            variants_called: None, cnv_group: None, genotype: None, filter: None,
            raw_star_allele: None, call_info: None,
            exon9_cn: exon9gc_call_stringent,
            cnv_consensus: Some(consensus_str),
            d67_snp_call: Some(cn_call_snp_str),
            d67_snp_raw: Some(raw_d6_cn_str),
            variant_raw_count: Some(raw_count),
            kmer_validation: None, resolver_posterior: None, candidate_ranking: None, strand_masked: None,
            resolved_by: None, phase_pairs: None, phase_pairs_truncated: None,
            rep7_mapq0_fraction: normalized_depth.rep7_mapq0_fraction,
            uncallable_target_sites: None,
            cn_evidence: Some(cn_evidence),
            high_cn_low_confidence,
            no_call_reason: Some(NoCallReason::CnvGroupNotReportable { tag: cnvtag.clone() }),
            repair: None,
            structure_vote: Some(structure_vote),
            filter_facts: FilterFacts::default(),
        };
    }

    let cnvtag_str = cnvtag.unwrap();

    // Only the combination table this tag matches against: the other nine cost ~3 s
    // and ~1 GB and are never read (finding #41).
    let star_combinations = get_hap_table(data::STAR_TABLE, combination_table_for(&cnvtag_str).as_slice());

    // Feature: kmer_validation — alignment-free k-mer paralog ratio validation.
    // Validation is decoupled from calling: the result is recorded for review
    // but does NOT modify the genotype, filter, or confidence.
    let kmer_validation_summary: Option<cyrius_rs::types::KmerValidationSummary> =
        if features.kmer_validation {
            let kv = cyrius_rs::caller::kmer_validation::validate_with_kmers(
                bam_path,
                &params.snp_db.nchr,
                total_cn,
                raw_cn_call.spacer_cn,
                &cnvtag_str,
                reference_fasta,
                index_name,
            );
            if kv.agrees {
                log::info!(
                    "kmer_validation: AGREE — depth={} kmer_cat={}, ratio={:.3}, \
                     est_d6={:.2} est_d7={:.2}, hybrid={}, reads={}/{}, {}",
                    cnvtag_str, kv.kmer_category, kv.overall_ratio,
                    kv.estimated_d6_cn, kv.estimated_d7_cn, kv.hybrid_detected,
                    kv.matched_reads, kv.total_reads, kv.segments_summary,
                );
            } else {
                log::warn!(
                    "kmer_validation: DISAGREE — depth={} kmer_cat={}, ratio={:.3}, \
                     est_d6={:.2} est_d7={:.2}, hybrid={}, reads={}/{}, {}",
                    cnvtag_str, kv.kmer_category, kv.overall_ratio,
                    kv.estimated_d6_cn, kv.estimated_d7_cn, kv.hybrid_detected,
                    kv.matched_reads, kv.total_reads, kv.segments_summary,
                );
            }
            // Log per-position ratio profile
            let ratio_strs: Vec<String> = kv.position_ratios.iter().enumerate().map(|(i, r)| {
                match r {
                    Some(v) => format!("{}:{:.2}({}/{})", i, v, kv.d6_counts[i], kv.d7_counts[i]),
                    None => format!("{}:-", i),
                }
            }).collect();
            log::info!("kmer_validation profile: {}", ratio_strs.join(" "));

            Some(cyrius_rs::types::KmerValidationSummary {
                agrees: kv.agrees,
                kmer_category: kv.kmer_category,
                overall_ratio: kv.overall_ratio,
                estimated_d6_cn: kv.estimated_d6_cn,
                estimated_d7_cn: kv.estimated_d7_cn,
                hybrid_detected: kv.hybrid_detected,
                total_reads: kv.total_reads,
                matched_reads: kv.matched_reads,
                segments_summary: kv.segments_summary,
            })
        } else {
            None
        };

    // 5. Call variants
    // Feature: strand_bias_all — filter additional sites before CN calling
    if features.strand_bias_all {
        let filtered = strand_bias_all::apply_strand_bias_all(
            &mut var_alt, &var_alt_forward, &var_alt_reverse, &params.var_list,
        );
        if filtered > 0 {
            log::info!("strand_bias_all: filtered {} additional variant sites", filtered);
        }
    }
    let var_alt_after_sba = var_alt.clone();

    let cn_call_var_homo = call_cn_var_homo(total_cn, &var_homo_alt, &var_homo_ref);
    let cn_call_var = call_cn_var(
        &cnvtag_str,
        &mut var_alt,
        &var_ref,
        &var_alt_forward,
        &var_alt_reverse,
        &params.var_list,
        &params.var_db,
    );

    // Call haplotype variants (parallel when threads > 1)
    let hap_db = &params.haplotype_db;

    let hap_calls: Result<_, String> = if threads > 1 {
        std::thread::scope(|s| {
            let h1 = s.spawn(|| call_var42126938(&mut open()?, total_cn, &hap_db["g.42126938C>T"]));
            let h2 = s.spawn(|| {
                call_var42127526_var42127556(&mut open()?, &cnvtag_str, &hap_db["g.42127526C>T_g.42127556T>C"])
            });
            let h3 = s.spawn(|| call_var42127803hap(&mut open()?, &cnvtag_str, &hap_db["g.42127803C>T"]));
            let h4 = s.spawn(|| {
                call_var42130655ins_a(&mut open()?, total_cn, &hap_db["g.42130655-42130656insA"])
            });

            let (c1, v1, g1) = h1.join().unwrap()?;
            let (c2a, c2b, v2) = h2.join().unwrap()?;
            let v3 = h3.join().unwrap()?;
            let (c4, v4) = h4.join().unwrap()?;
            Ok((c1, v1, g1, c2a, c2b, v2, v3, c4, v4))
        })
    } else {
        (|| {
            let mut reader = open()?;
            let (c1, v1, g1) = call_var42126938(&mut reader, total_cn, &hap_db["g.42126938C>T"])?;
            let (c2a, c2b, v2) = call_var42127526_var42127556(&mut reader, &cnvtag_str, &hap_db["g.42127526C>T_g.42127556T>C"])?;
            let v3 = call_var42127803hap(&mut reader, &cnvtag_str, &hap_db["g.42127803C>T"])?;
            let (c4, v4) = call_var42130655ins_a(&mut reader, total_cn, &hap_db["g.42130655-42130656insA"])?;
            Ok((c1, v1, g1, c2a, c2b, v2, v3, c4, v4))
        })()
    };
    let (site42126938_count, var42126938, var42126938_g_haplotype,
     site42127526_count, site42127556_count, var42127526,
     var42127803_diff_haplotype,
     var42130655_count, var42130655ins_a) = match hap_calls {
        Ok(v) => v,
        Err(e) => {
            log::error!("Cannot read haplotype evidence: {}", e);
            return D6Call {
                rep7_mapq0_fraction: normalized_depth.rep7_mapq0_fraction,
                cn_evidence: Some(cn_evidence),
                high_cn_low_confidence,
                structure_vote: Some(structure_vote),
                ..D6Call::no_call(
                    normalized_depth.mad,
                    normalized_depth.mediandepth,
                    NoCallReason::HaplotypeEvidenceUnreadable { message: e.to_string() },
                )
            };
        }
    };

    raw_count.entry("g.42126938C>T".to_string()).or_insert_with(||
        format!("{},{}", site42126938_count[1], site42126938_count[0]),
    );
    raw_count.entry("g.42127526C>T".to_string()).or_insert_with(||
        format!("{},{}", site42127526_count[1], site42127526_count[0]),
    );
    raw_count.entry("g.42127556T>C".to_string()).or_insert_with(||
        format!("{},{}", site42127556_count[1], site42127556_count[0]),
    );
    raw_count.entry("g.42130655-42130656insA".to_string()).or_insert_with(||
        format!("{},{}", var42130655_count[1], var42130655_count[0]),
    );

    // 6. Call star allele
    let mut total_callset = get_called_variants(&params.var_list, &cn_call_var, 0);
    let called_var_homo = get_called_variants(&params.var_list, &cn_call_var_homo, cn_call_var.len());
    total_callset.extend(called_var_homo);
    let mut uncallable_target_sites = uncallable_variants(&params.var_list, &cn_call_var, 0);
    uncallable_target_sites.extend(uncallable_variants(&params.var_list, &cn_call_var_homo, cn_call_var.len()));
    total_callset.extend(var42126938);
    total_callset.extend(var42127526);
    total_callset.extend(var42130655ins_a);
    let callset_before_rules = total_callset.clone();

    let exon9_values = Exon9Values {
        exon9_cn: exon9gc_call_stringent,
        exon9cn_in_consensus: consensus.exon9_and_downstream,
        exon9_raw_site1: raw_d6_cn.get(EXON9_SITE1).copied().unwrap_or(0.0),
        exon9_raw_site2: raw_d6_cn.get(EXON9_SITE2).copied().unwrap_or(0.0),
    };

    let star_called = match_star(
        &mut total_callset,
        &uncallable_target_sites,
        &cnvtag_str,
        raw_cn_call.spacer_cn,
        &star_combinations,
        &exon9_values,
        var42126938_g_haplotype,
        var42127803_diff_haplotype,
        features,
    );

    // For `No_call` when no Genotype is written: whether the match gave a
    // call (the same test as the line below that takes the clean call).
    let star_matched = star_called.call_info.is_some()
        && star_called.call_info.as_deref() != Some("no_match");
    let mut genotype_filter = None;
    let mut final_star_allele_call = None;
    let mut resolver_posterior: Option<f64> = None;
    let mut resolved_by: Option<&'static str> = None;
    let mut phase_pairs: Option<Vec<PairEvidence>> = None;
    let mut phase_pairs_truncated: Option<bool> = None;
    let is_fuzzy = star_called
        .call_info
        .as_deref()
        .is_some_and(|s| s.starts_with("fuzzy_match"));

    if star_called.call_info.is_some()
        && star_called.call_info.as_deref() != Some("no_match")
        && star_called.call_info.as_deref().is_some()
    {
        final_star_allele_call = star_called.clean_call.clone();

        // Feature: phase_disambiguate — resolve ambiguous CN=2 calls using physical phasing
        if features.phase_disambiguate
            && star_called.call_info.as_deref() == Some("more_than_one_match")
            && cnvtag_str == "cn2"
        {
            if let (Some(ref call), Some(ref raw_call)) =
                (&final_star_allele_call, &star_called.raw_call)
            {
                if call.contains(';') {
                    let variant_lookup = cyrius_rs::caller::phase_disambiguate::VariantLookup::from_target_file(data::TARGET_VARIANT);
                    let outcome = cyrius_rs::caller::phase_disambiguate::disambiguate(
                        call,
                        raw_call,
                        &params.star_combinations,
                        &variant_lookup,
                        bam_path,
                        &params.var_db.nchr,
                        reference_fasta,
                        index_name,
                        features.phase_readpair,
                    );
                    phase_pairs_truncated = Some(outcome.pairs_truncated);
                    phase_pairs = Some(outcome.pairs);
                    if let Some(resolved) = outcome.resolved {
                        log::info!("phase_disambiguate: {} -> {}", call, resolved);
                        final_star_allele_call = Some(resolved);
                        resolved_by = Some("fragment_phase");
                    }
                }
            }
        }

        // Feature: likelihood resolver — when the cascade leaves a ;-ambiguous
        // candidate set, score each candidate's allele multiset and either pick
        // confidently or report honest ambiguity. Falls back silently to the
        // cascade's own choice if the BAM can't be scored.
        if let Some(ref call) = final_star_allele_call {
            if call.contains(';') {
                let candidates: Vec<String> =
                    call.split(';').map(|s| s.trim().to_string()).collect();
                let raw_candidates = star_called.raw_call.clone().unwrap_or_default();
                if let Ok(mut r) =
                    open_alignment_file_with_index(bam_path, reference_fasta, index_name)
                {
                    let scores = cyrius_rs::caller::diplotype_caller::score_candidates(
                        &mut r,
                        &params.snp_db.nchr,
                        &params.var_list,
                        data::SNP_FILE,
                        &params.star_combinations,
                        &candidates,
                        &raw_candidates,
                    );
                    for s in &scores {
                        log::info!(
                            "resolver: candidate {} log10_lik={:.2} posterior={:.4} decisive_reads={}",
                            s.diplotype, s.log10_likelihood, s.posterior, s.decisive_reads
                        );
                    }
                    if let Some(outcome) = cyrius_rs::caller::resolver::resolve(&scores) {
                        log::info!(
                            "resolver: {} -> {} (ambiguous={}, top_posterior={:.4})",
                            call, outcome.genotype, outcome.ambiguous, outcome.top_posterior
                        );
                        resolver_posterior = Some(outcome.top_posterior);
                        if narrows_call(call, &outcome.genotype) {
                            resolved_by = Some("resolver");
                        }
                        final_star_allele_call = Some(outcome.genotype);
                    } else {
                        log::info!(
                            "resolver: {} -> not scorable ({} candidates), keeping cascade call",
                            call, candidates.len()
                        );
                    }
                } else {
                    log::warn!("resolver: BAM reopen failed for {}, keeping cascade call", bam_path);
                }
            }
        }

        if let Some(ref call) = final_star_allele_call {
            genotype_filter = Some(
                cyrius_rs::caller::genotype_filter::genotype_filter(
                    call,
                    high_cn_low_confidence,
                    star_called.unknown_sites_unmatched,
                    star_called.unknown_sites_ambiguous,
                    is_fuzzy,
                )
                .to_string(),
            );
        }
    }

    // What `--split-filter` shows beside the Filter.
    let mut filter_facts = FilterFacts {
        unknown_sites_unmatched: star_called.unknown_sites_unmatched,
        unknown_sites_ambiguous: star_called.unknown_sites_ambiguous,
        choices: star_called.choices,
        ..FilterFacts::default()
    };

    // Features: spacer_cn_check — flag calls where spacer CN is inconsistent with CNV group
    // (`consistency::spacer_misfit` holds the expected values); consistency_check — post-hoc validation of the
    // final call.
    if let Some(filter) = genotype_filter.take() {
        use cyrius_rs::caller::consistency;
        let spacer = if features.spacer_cn_check {
            consistency::spacer_misfit(&cnvtag_str, total_cn, raw_cn_call.spacer_cn)
        } else {
            None
        };
        // Two of the consistency checks need one diplotype. A Filter that they may replace always has one.
        let one_diplotype = final_star_allele_call.as_deref().filter(|call| call.contains('/') && !call.contains(';'));
        let run_consistency = |quiet: bool| {
            consistency::run_consistency_checks(
                &snp_d6, &snp_d7,
                &var_alt, &var_ref, &params.var_list,
                &cnvtag_str, total_cn,
                one_diplotype,
                &params.star_combinations,
                &snp_crossing,
                quiet,
            )
            .flags()
        };
        let filter = apply_data_checks(
            filter,
            spacer.is_some(),
            features.consistency_check.then_some(run_consistency),
            features.split_filter,
            &mut filter_facts,
        );
        if let (Some((expected, observed)), "Spacer_CN_inconsistent") = (spacer, filter.as_str()) {
            log::info!(
                "spacer_cn_check: inconsistent — CNV group '{}' expects \
                 total_cn - spacer_cn = {}, got {} - {} = {}, flagging as uncertain",
                cnvtag_str, expected, total_cn, raw_cn_call.spacer_cn.unwrap_or(0), observed,
            );
        }
        genotype_filter = Some(filter);
    }

    // Feature: candidate_ranking. Output only (spec 2026-11-05-candidate-ranking-design.md).
    let candidate_ranking = if features.candidate_ranking {
        use cyrius_rs::caller::candidate_ranking as cr;
        let variants_called: Vec<String> = star_called
            .variants_called
            .as_deref()
            .unwrap_or("")
            .split_whitespace()
            .map(str::to_string)
            .collect();
        let total_cn_sites = cyrius_rs::caller::call_variants::get_total_cn_per_site(
            &cnvtag_str, &params.var_db, &params.var_list,
        )
        .unwrap_or_default();
        let calls = cr::SiteCalls {
            var_list: &params.var_list,
            alt_original: &var_alt_original,
            alt_after_sba: &var_alt_after_sba,
            alt_final: &var_alt,
            ref_: &var_ref,
            homo_alt: &var_homo_alt,
            homo_ref: &var_homo_ref,
            total_cn_sites: &total_cn_sites,
            total_cn,
            decisions: &cn_call_var,
            homo_decisions: &cn_call_var_homo,
            min_read: cyrius_rs::caller::call_variants::min_read_for,
        };
        let (sites, provenance) =
            cr::sites_and_provenance(&calls, &callset_before_rules, &variants_called, &cnvtag_str);
        Some(cr::rank(cr::RankingInput {
            cnvcall: &cnvtag_str,
            spacer_cn: raw_cn_call.spacer_cn,
            star_combinations: &star_combinations,
            sites: &sites,
            provenance,
            variants_called: &variants_called,
            uncallable: &uncallable_target_sites,
            call: final_star_allele_call.as_deref(),
            call_info: star_called.call_info.as_deref(),
            raw_call: star_called.raw_call.as_deref(),
        }))
    } else {
        None
    };

    // Feature: diplotype_list. The target sites a strand test emptied, for the `Masked` marks of the block.
    // Output only: nothing below reads it.
    let strand_masked = features.diplotype_list.then(|| {
        cyrius_rs::caller::diplotype_list::masked_sites(&params.var_list, &var_alt_original, &var_alt_after_sba, &var_alt)
    });

    let no_call_reason = final_star_allele_call.is_none().then(|| NoCallReason::NoStarAlleleCall {
        call_info: star_called.call_info.clone(),
        matched: star_matched,
    });

    D6Call {
        coverage_mad: normalized_depth.mad,
        median_depth: normalized_depth.mediandepth,
        total_cn: Some(total_cn),
        spacer_cn: raw_cn_call.spacer_cn,
        total_cn_raw: Some(raw_cn_call.d67_depth),
        spacer_cn_raw: Some(raw_cn_call.spacer_depth),
        variants_called: star_called
            .variants_called
            .as_ref()
            .map(|v| v.split_whitespace().map(|s| s.to_string()).collect()),
        cnv_group: Some(cnvtag_str),
        genotype: final_star_allele_call,
        filter: genotype_filter,
        raw_star_allele: star_called.raw_call,
        call_info: star_called.call_info,
        exon9_cn: exon9gc_call_stringent,
        cnv_consensus: Some(consensus_str),
        d67_snp_call: Some(cn_call_snp_str),
        d67_snp_raw: Some(raw_d6_cn_str),
        variant_raw_count: Some(raw_count),
        kmer_validation: kmer_validation_summary,
        resolver_posterior,
        resolved_by,
        phase_pairs,
        phase_pairs_truncated,
        rep7_mapq0_fraction: normalized_depth.rep7_mapq0_fraction,
        uncallable_target_sites: Some(uncallable_target_sites),
        candidate_ranking,
        strand_masked,
        cn_evidence: Some(cn_evidence),
        high_cn_low_confidence,
        no_call_reason,
        repair: star_called.repair,
        structure_vote: Some(structure_vote),
        filter_facts,
    }
}

fn main() {
    env_logger::Builder::from_env(env_logger::Env::default().default_filter_or("info"))
        .init();

    let cli = Cli::parse();

    let (bam_name, index_name) = if cli.input.contains("##idx##") {
        let parts: Vec<&str> = cli.input.splitn(2, "##idx##").collect();
        (parts[0].to_string(), Some(parts[1].to_string()))
    } else {
        (cli.input.clone(), None)
    };

    // Derive the default sample id from the BAM half of "input##idx##index".
    let sample_id = cli.id.clone().unwrap_or_else(|| {
        Path::new(&bam_name)
            .file_stem()
            .map(|s| s.to_string_lossy().to_string())
            .unwrap_or_else(|| "sample".to_string())
    });

    if let Err(e) = std::fs::create_dir_all(&cli.out_dir) {
        eprintln!("Cannot create output directory {}: {}", cli.out_dir, e);
        std::process::exit(1);
    }

    let out_json = format!("{}/{}.json", cli.out_dir, sample_id);
    let out_tsv = format!("{}/{}.tsv", cli.out_dir, sample_id);

    let count_file = cli
        .count_file_path
        .as_ref()
        .map(|p| format!("{}/{}_count.txt", p, sample_id));

    if !bam_name.contains("://") && !Path::new(&bam_name).exists() {
        log::error!("Input file for sample {} does not exist.", sample_id);
        // Write empty output files (matching Python behavior)
        write_file_or_exit(&out_json, "{}");
        let header = "Sample\tGenotype\tFilter\tConfidence\tActivity score\tPredicted phenotype\tPhasing_ambiguous\tLong_read_recommended\n";
        write_file_or_exit(&out_tsv, header);
        return;
    }

    // Size rayon's global pool from --threads before any rayon work can start.
    // A global pool can only be built once, and whichever rayon call runs first
    // builds the default all-cores pool if we have not, so this has to happen
    // upstream of every rayon user. There is exactly one -- the control-region
    // loop in `bin_count`, which goes parallel only at `-t >= 2` -- and it sits
    // inside `d6_star_caller`, below. Nothing between `Cli::parse()` and here
    // touches rayon either (string splitting, the sample-id default,
    // `create_dir_all`, path formatting, the existence check and, on the
    // early-return path, `write_file_or_exit`), which is why this sits *after*
    // the "input does not exist" return rather than straight after
    // `Cli::parse()`: a no-op run on a missing input used to spawn a pool it
    // never used. Review finding #10.
    let pool_threads = cyrius_rs::threading::init_rayon_global_pool(cli.threads);

    // Prepare data (after existence check, with the BAM half of ##idx##)
    log::info!("Starting {} v{}", TOOL_NAME, TOOL_VERSION);
    for note in no_effect_flag_notes(&cli) {
        log::info!("{note}");
    }
    let (call_parameters, header_contigs) =
        prepare_resource(&cli.genome, &bam_name, index_name.as_deref());

    // Every region and SNP lookup addresses the reference by contig name, and
    // matching is exact: with `-g 38` the target is `22`, which a `chr22`
    // header does not satisfy. When the CYP2D6 contig is absent, every lookup
    // *on that contig* silently yields nothing and the run ends in a no-call
    // that cannot be told apart from a genuine low-quality one. Lookups on
    // contigs the header does hold still return reads, so the depth path's
    // "control regions usable" error is not a reliable substitute, and on the
    // `--countFilePath` path -- where the BAM is still read for SNP counting
    // -- nothing at all is logged. Say so loudly, naming the sample, because
    // batch runs fan many samples into one stream; the no-call itself stays.
    // `prepare_resource` already read this header for the genome autodetect,
    // so there is no second open.
    //
    // Only `snp_db` and `var_db` are checked. `var_homo_db` and the
    // `region_dic` contigs are derived from the same resolved `genome` and so
    // agree with them today; widening the check would add duplicate noise, not
    // coverage.
    //
    // The first contig it did not find is kept for `No_call`.
    let mut missing_contig: Option<String> = None;
    if let Some(contigs) = header_contigs.as_deref() {
        let targets =
            contig_check_targets(&call_parameters.snp_db.nchr, &call_parameters.var_db.nchr);
        for target in targets {
            if let Some(message) = missing_contig_error(
                &sample_id,
                &bam_name,
                &call_parameters.genome,
                &target,
                contigs,
            ) {
                log::error!("{}", message);
                missing_contig.get_or_insert(target);
            }
        }
    }

    let features = feature_flags(&cli);
    let flags_json = feature_flags_json(&features);

    // Every flag with its effective value, from the same serialization as the
    // JSON `Flags` record, so no flag can be left out. Logged on every run now
    // that fuzzy matching and phase disambiguation are on by default.
    let flag_summary = flags_json
        .as_object()
        .map(|flags| {
            flags
                .iter()
                .map(|(name, value)| format!("{}={}", name, value))
                .collect::<Vec<_>>()
                .join(", ")
        })
        .unwrap_or_default();
    log::info!("Experimental features: {}", flag_summary);

    match pool_threads {
        Some(n) => log::info!("Processing sample {} with {} rayon thread(s)", sample_id, n),
        None => log::info!(
            "Processing sample {} (rayon thread pool size unknown)",
            sample_id
        ),
    }

    let mut cyp2d6_call = d6_star_caller(
        &bam_name,
        &call_parameters,
        cli.threads,
        count_file.as_deref(),
        cli.reference.as_deref(),
        index_name.as_deref(),
        &features,
    );
    settle_no_call(&mut cyp2d6_call, missing_contig.as_deref(), &sample_id);

    if cyp2d6_call.coverage_mad > MAD_THRESHOLD {
        log::warn!(
            "Sample {} has uneven coverage. CN calls may be unreliable.",
            sample_id
        );
        cyp2d6_call.filter = cyrius_rs::depth_calling::bin_count::downgrade_filter_for_high_mad(
            cyp2d6_call.filter,
            cyp2d6_call.coverage_mad,
            MAD_THRESHOLD,
        );
    }

    // Input guard: an aligner that dropped the reads fitting CYP2D6 and CYP2D7
    // equally well (MAPQ 0) changed the evidence, so the call is not a PASS.
    // The header says whether a pipeline step dropped them.
    let header_drops_multimappers =
        open_alignment_file_with_index(&bam_name, cli.reference.as_deref(), index_name.as_deref())
            .ok()
            .map(|reader| {
                cyrius_rs::depth_calling::bin_count::header_drops_multimappers(
                    &String::from_utf8_lossy(rust_htslib::bam::Read::header(&reader).as_bytes()),
                )
            });
    let guarded_filter = cyrius_rs::depth_calling::bin_count::downgrade_filter_for_multimapper_depletion(
        cyp2d6_call.filter.clone(),
        header_drops_multimappers,
    );
    if guarded_filter != cyp2d6_call.filter {
        log::warn!(
            "Sample {}: the BAM header shows a step that drops multi-mapped reads (novoalign \
             without -r, or samtools view -q); REP7 MAPQ-0 fraction {:.3}. The call is not reliable.",
            sample_id,
            cyp2d6_call.rep7_mapq0_fraction.unwrap_or(f64::NAN),
        );
        cyp2d6_call.filter = guarded_filter;
    }

    // Evidence block -> zone filter -> confidence: one call (spec 2026-11-12-zone-filter-design.md).
    let (evidence, confidence) = finish_call(&mut cyp2d6_call, &features, &sample_id, &call_parameters.star_combinations, |c| {
        let sorted = c.genotype.as_deref().map(phenotype::sort_diplotypes);
        evidence_json(c, sorted.as_deref(), &bam_name, cli.reference.as_deref(), index_name.as_deref(), &call_parameters.snp_db)
    });
    let c = &confidence.components;
    log::info!(
        "confidence: {:.2} ({}) — depth={:.2} cn={:.2} match={:.2} completeness={:.2} specificity={:.2} snp={:.2}",
        confidence.score, confidence.label,
        c.depth_quality, c.cn_quality, c.match_quality,
        c.variant_completeness, c.variant_specificity, c.snp_consistency,
    );

    // Compute phenotype predictions and phasing status (needed for both JSON and TSV)
    let haplotype_functionality =
        phenotype::load_haplotype_functionality(data::HAPLOTYPE_FUNC);
    let sorted_genotype = cyp2d6_call.genotype.as_deref().map(phenotype::sort_diplotypes);
    let predictions = phenotype::match_phenotype(
        sorted_genotype.as_deref(),
        &haplotype_functionality,
    );

    let count_of_diplotypes = predictions.len();

    // Determine phasing ambiguity and clinical equivalence.
    // Per README: long-read reflex fires when alternatives differ in
    // activity score OR predicted phenotype — both axes matter — or when
    // any alternative's effect is unknown.
    let phasing_ambiguous = count_of_diplotypes > 1;
    let (clinical_equivalence, long_read_recommended) = if phasing_ambiguous {
        phenotype::clinical_equivalence(&predictions)
    } else {
        ("n/a".to_string(), false)
    };

    if phasing_ambiguous {
        log::info!(
            "phasing_ambiguous=true clinical_equivalence={} long_read_recommended={}",
            clinical_equivalence, long_read_recommended,
        );
    }

    // Write JSON
    log::info!("Writing to json ({})", out_json);
    let sorted_json_genotype = sorted_genotype.clone();
    // K-mer validation summary (None unless --kmer-validation was passed and
    // a depth-based CNV tag was produced). Surfaces the alignment-free QC
    // verdict alongside the call; does not modify the call itself.
    let kmer_validation_json = cyp2d6_call.kmer_validation.as_ref().map(|kv| {
        serde_json::json!({
            "agrees": kv.agrees,
            "kmer_category": kv.kmer_category,
            "overall_ratio": kv.overall_ratio,
            "estimated_d6_cn": kv.estimated_d6_cn,
            "estimated_d7_cn": kv.estimated_d7_cn,
            "hybrid_detected": kv.hybrid_detected,
            "matched_reads": kv.matched_reads,
            "total_reads": kv.total_reads,
            "segments_summary": kv.segments_summary,
        })
    });

    let mut json_map = serde_json::Map::new();
    let mut call_json = serde_json::json!({
        "Coverage_MAD": cyp2d6_call.coverage_mad,
        "Median_depth": cyp2d6_call.median_depth,
        "REP7_MAPQ0_fraction": cyp2d6_call.rep7_mapq0_fraction,
        "Header_drops_multimappers": header_drops_multimappers,
        "Uncallable_target_sites": cyp2d6_call.uncallable_target_sites,
        "Total_CN": cyp2d6_call.total_cn,
        "Spacer_CN": cyp2d6_call.spacer_cn,
        "Total_CN_raw": cyp2d6_call.total_cn_raw,
        "Spacer_CN_raw": cyp2d6_call.spacer_cn_raw,
        "Variants_called": cyp2d6_call.variants_called,
        "CNV_group": cyp2d6_call.cnv_group,
        "Genotype": sorted_json_genotype,
        "Filter": cyp2d6_call.filter,
        "Confidence": format!("{:.2}", confidence.score),
        "Confidence_label": confidence.label,
        "Phasing_ambiguous": phasing_ambiguous,
        "Clinical_equivalence": if phasing_ambiguous { &clinical_equivalence } else { "n/a" },
        "Long_read_recommended": long_read_recommended,
        "Raw_star_allele": cyp2d6_call.raw_star_allele,
        "Call_info": cyp2d6_call.call_info,
        "Exon9_CN": cyp2d6_call.exon9_cn,
        "CNV_consensus": cyp2d6_call.cnv_consensus,
        "d67_snp_call": cyp2d6_call.d67_snp_call,
        "d67_snp_raw": cyp2d6_call.d67_snp_raw,
        "Variant_raw_count": cyp2d6_call.variant_raw_count,
        "Kmer_validation": kmer_validation_json,
        "Resolver_posterior": cyp2d6_call.resolver_posterior,
        // Which step narrowed a `;` call, and the fragment counts behind the
        // phase step (null when it did not run).
        "Resolved_by": cyp2d6_call.resolved_by,
        "Phase_pairs": phase_pairs_json(cyp2d6_call.phase_pairs.as_deref()),
        "Phase_pairs_truncated": phase_pairs_truncated_json(cyp2d6_call.phase_pairs_truncated),
        // Provenance: which build and which configuration produced this record.
        "Tool_version": TOOL_VERSION,
        "Tool_commit": TOOL_COMMIT,
        "Flags": flags_json,
    });
    // An early no-call never reached the ranking; with the flag it still says so (spec "Output").
    let candidate_ranking = cyp2d6_call.candidate_ranking.clone().or_else(|| {
        features
            .candidate_ranking
            .then(|| cyrius_rs::caller::candidate_ranking::not_ranked("no_call"))
    });
    if let Some(cr) = candidate_ranking {
        call_json
            .as_object_mut()
            .expect("call_json is a JSON object")
            .insert("Candidate_ranking".to_string(), cr);
    }
    if let Some(ev) = evidence.clone() {
        call_json
            .as_object_mut()
            .expect("call_json is a JSON object")
            .insert("Evidence".to_string(), ev);
    }
    // Exploratory and output only (plan 2026-12-11-diplotype-list.md): it reads the finished call.
    if features.diplotype_list {
        let block = diplotype_list_json(
            &cyp2d6_call,
            sorted_genotype.as_deref(),
            &call_parameters.star_combinations.dstar,
            &haplotype_functionality,
        );
        call_json
            .as_object_mut()
            .expect("call_json is a JSON object")
            .insert("Diplotype_list".to_string(), block);
    }
    // Output only (plan 2026-12-16-split-filter.md): it reads the finished call.
    if features.split_filter {
        insert_split_filter(&mut call_json, &cyp2d6_call, &features, header_drops_multimappers, evidence.as_ref());
    }
    insert_trust_keys(&mut call_json, &cyp2d6_call);
    json_map.insert(sample_id.clone(), call_json);
    let json_output = serde_json::to_string(&json_map).unwrap();
    write_file_or_exit(&out_json, &json_output);

    // Write TSV
    log::info!("Writing to tsv ({})", out_tsv);

    let (activity_scores, predicted_phenotypes) = if !predictions.is_empty() {
        if count_of_diplotypes > 1 {
            (
                predictions
                    .iter()
                    .map(|p| p.total_activity.clone())
                    .collect::<Vec<_>>()
                    .join(";"),
                predictions
                    .iter()
                    .map(|p| p.predicted_phenotype.clone())
                    .collect::<Vec<_>>()
                    .join(";"),
            )
        } else {
            (
                predictions[0].total_activity.clone(),
                predictions[0].predicted_phenotype.clone(),
            )
        }
    } else {
        ("-".to_string(), "-".to_string())
    };

    let genotype_str = sorted_genotype.as_deref().unwrap_or("None");

    let mut tsv_content = String::new();
    tsv_content.push_str("Sample\tGenotype\tFilter\tConfidence\tActivity score\tPredicted phenotype\tPhasing_ambiguous\tLong_read_recommended\n");
    tsv_content.push_str(&format!(
        "{}\t{}\t{}\t{:.2} ({})\t{}\t{}\t{}\t{}\n",
        sample_id,
        genotype_str,
        cyp2d6_call.filter.as_deref().unwrap_or("None"),
        confidence.score,
        confidence.label,
        activity_scores,
        predicted_phenotypes,
        phasing_ambiguous,
        long_read_recommended,
    ));

    // Haplotype info
    if cli.haplotype_info && genotype_str != "None" {
        tsv_content.push_str(
            "\nHaplotype\tActivity value\tFunction\tEvidence strength\tEvidence summary\n",
        );
        for prediction in &predictions {
            for hap in &prediction.haplotype_details {
                tsv_content.push_str(&format!(
                    "{}\t{}\t{}\t{}\t{}\n",
                    hap.haplotype, hap.activity, hap.function, hap.evidence_strength,
                    hap.evidence_summary,
                ));
            }
        }
    }

    // Population frequencies
    let mut frequency_table = None;
    if cli.population_info && genotype_str != "None" {
        tsv_content.push('\n');
        match phenotype::diplotype_frequencies(data::FREQ_HAP, data::FREQ_DIP, genotype_str) {
            Ok(rows) => {
                // Write header
                if let Some(first_row) = rows.first() {
                    let cols: Vec<&str> = first_row.values.keys().map(|s| s.as_str()).collect();
                    tsv_content.push_str(&format!(
                        "Biogeographic group\t{}\n",
                        cols.join("\t")
                    ));
                }
                for row in &rows {
                    let vals: Vec<&str> = row.values.values().map(|s| s.as_str()).collect();
                    tsv_content.push_str(&format!(
                        "{}\t{}\n",
                        row.biogeographic_group,
                        vals.join("\t")
                    ));
                }
                frequency_table = Some(rows);
            }
            Err(e) => {
                tsv_content.push_str(&e);
                tsv_content.push('\n');
            }
        }
    }

    write_file_or_exit(&out_tsv, &tsv_content);

    // Print results
    if cli.print {
        let column_width = 20;
        println!("\n========================================================");
        println!("                     RESULTS");
        println!("========================================================");
        println!("        ");

        let headers = ["Sample", "Genotype", "Filter", "Activity score", "Predicted phenotype"];
        let values = [
            &sample_id,
            &genotype_str.to_string(),
            &cyp2d6_call
                .filter
                .as_deref()
                .unwrap_or("None")
                .to_string(),
            &activity_scores,
            &predicted_phenotypes,
        ];
        for (h, v) in headers.iter().zip(values.iter()) {
            println!("{:<width$} → {}", h, v, width = column_width);
        }
        println!();

        if cli.haplotype_info && genotype_str != "None" {
            let mut processed_haplotypes = std::collections::HashSet::new();
            for (index, prediction) in predictions.iter().enumerate() {
                println!("-------------- Details for each haplotype --------------");
                if index > 0 {
                    println!("~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~");
                    println!("Alternative diplotype solution:");
                }
                for hap in &prediction.haplotype_details {
                    if processed_haplotypes.contains(&hap.haplotype) {
                        continue;
                    }
                    println!("{}", hap.haplotype);
                    println!(
                        "{:<width$} → {}",
                        "Activity value",
                        hap.activity,
                        width = column_width
                    );
                    println!(
                        "{:<width$} → {}",
                        "Function",
                        hap.function,
                        width = column_width
                    );
                    if hap.evidence_strength != "n/a" {
                        println!(
                            "{:<width$} → {}",
                            "Evidence strength",
                            hap.evidence_strength,
                            width = column_width
                        );
                        println!(
                            "{:<width$} → {}",
                            "Evidence summary",
                            hap.evidence_summary,
                            width = column_width
                        );
                    }
                    println!();
                    processed_haplotypes.insert(hap.haplotype.clone());
                }
            }
        }

        if cli.population_info {
            if let Some(ref rows) = frequency_table {
                println!("---------------- Population frequencies ----------------");
                if let Some(first_row) = rows.first() {
                    let cols: Vec<&str> = first_row.values.keys().map(|s| s.as_str()).collect();
                    print!("{:>35}", "Biogeographic group");
                    for col in &cols {
                        print!("  {:>8}", col);
                    }
                    println!();
                    for row in rows {
                        print!("{:>35}", row.biogeographic_group);
                        for val in row.values.values() {
                            print!("  {:>8}", val);
                        }
                        println!();
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::error::ErrorKind;

    fn parse(flags: &[&str]) -> Result<Cli, clap::Error> {
        let base = ["cyrius-rs", "-i", "in.bam", "-o", "out"];
        Cli::try_parse_from(base.iter().chain(flags.iter()))
    }

    #[test]
    fn zone_filter_flag_parses_and_is_reported() {
        assert!(!feature_flags(&parse(&[]).unwrap()).zone_filter);
        let cli = parse(&["--zone-filter"]).unwrap();
        assert!(feature_flags(&cli).zone_filter);
        assert!(!feature_flags(&cli).evidence_table, "--zone-filter does not set the display flag");
        let j = feature_flags_json(&feature_flags(&cli));
        assert_eq!(j["zone_filter"], serde_json::json!(true));
    }

    #[test]
    fn diplotype_list_flag_parses_and_is_reported() {
        assert!(!feature_flags(&parse(&[]).unwrap()).diplotype_list);
        let f = feature_flags(&parse(&["--diplotype-list"]).unwrap());
        assert!(f.diplotype_list);
        assert!(!f.evidence_table && !f.zone_filter && !f.candidate_ranking, "--diplotype-list sets no other flag");
        assert_eq!(feature_flags_json(&f)["diplotype_list"], serde_json::json!(true));
        assert_eq!(feature_flags_json(&feature_flags(&parse(&[]).unwrap()))["diplotype_list"], serde_json::json!(false));
    }

    #[test]
    fn split_filter_flag_parses_and_is_reported() {
        assert!(!feature_flags(&parse(&[]).unwrap()).split_filter);
        let f = feature_flags(&parse(&["--split-filter"]).unwrap());
        assert!(f.split_filter);
        assert!(!f.spacer_cn_check && !f.consistency_check && !f.zone_filter, "--split-filter turns no check on");
        assert_eq!(feature_flags_json(&f)["split_filter"], serde_json::json!(true));
    }

    /// The two keys are written from the finished call, `Data_filter` first; a no-call has `null` twice. An
    /// Evidence block that is only shown (`--evidence-table`) gives no reason, because it cannot change the `Filter`.
    #[test]
    fn insert_split_filter_writes_both_keys_in_order() {
        let write = |flags: &[&str], call: &D6Call| {
            let mut record = serde_json::json!({"Filter": "PASS"});
            insert_split_filter(&mut record, call, &feature_flags(&parse(flags).unwrap()), None, Some(&misfit_evidence()));
            record.to_string()
        };
        let uneven = D6Call { coverage_mad: 0.1101, ..pass_call() }; // just above the limit of the Filter, 0.11
        assert_eq!(
            write(&["--split-filter", "--zone-filter"], &uneven),
            r#"{"Filter":"PASS","Data_filter":"LowQ_coverage_MAD;Upstream_zone_misfit;Header_unreadable","Genotype_filter":"PASS"}"#
        );
        assert_eq!(
            write(&["--split-filter", "--evidence-table"], &uneven),
            r#"{"Filter":"PASS","Data_filter":"LowQ_coverage_MAD;Header_unreadable","Genotype_filter":"PASS"}"#
        );
        assert_eq!(
            write(&["--split-filter", "--zone-filter"], &D6Call::no_call(0.5, 0.0, NoCallReason::NoNormalizedDepth)),
            r#"{"Filter":"PASS","Data_filter":null,"Genotype_filter":null}"#
        );
    }

    /// Both opt-in checks fail on every `Filter` the first step can give. By hand: they replace the same four labels
    /// as before `--split-filter`, the spacer check first, and the facts keep both. Without `--split-filter` the
    /// consistency checks do not run when they cannot change the `Filter`, and when they run for the facts alone
    /// they are quiet.
    #[test]
    fn the_data_checks_replace_four_labels_and_keep_every_failed_check() {
        let two = || vec!["Conversion_map_chimeric_in_cn2".to_string(), "Allele_balance_deviation_35pct".to_string()];
        for (label, replaceable) in [
            ("PASS", true), ("Fuzzy_match", true), ("Unknown_sites_unmatched", true), ("Unknown_sites_resolved", true),
            ("More_than_one_possible_genotype", false), ("Not_assigned_to_haplotypes", false), ("LowQ_high_CN", false),
        ] {
            for split in [false, true] {
                for spacer in [false, true] {
                    let mut facts = FilterFacts::default();
                    let mut quiet = None;
                    let run = |q: bool| { quiet = Some(q); two() };
                    let filter = apply_data_checks(label.to_string(), spacer, Some(run), split, &mut facts);
                    let what = format!("{label}, split {split}, spacer {spacer}");
                    let want = match (replaceable, spacer) {
                        (false, _) => label,
                        (true, true) => "Spacer_CN_inconsistent",
                        (true, false) => "Conversion_map_chimeric_in_cn2",
                    };
                    assert_eq!(filter, want, "{what}");
                    assert_eq!(facts.spacer_cn_inconsistent, spacer, "{what}");
                    let can_replace = replaceable && !spacer;
                    assert_eq!(quiet, (can_replace || split).then_some(!can_replace), "{what}");
                    assert_eq!(facts.consistency_flags, if can_replace || split { two() } else { vec![] }, "{what}");
                }
            }
        }
        // The checks run and all pass: nothing changes.
        let mut facts = FilterFacts::default();
        assert_eq!(apply_data_checks("PASS".to_string(), false, Some(|_: bool| vec![]), true, &mut facts), "PASS");
        assert_eq!(facts, FilterFacts::default());
        // No check on: nothing changes.
        let mut facts = FilterFacts::default();
        assert_eq!(apply_data_checks("PASS".to_string(), false, None::<fn(bool) -> Vec<String>>, true, &mut facts), "PASS");
        assert_eq!(facts, FilterFacts::default());
    }

    fn empty_star_combinations() -> StarCombinations {
        StarCombinations {
            dhap: Default::default(), dhap2: Default::default(), dhap3: Default::default(),
            dhap3pair: Default::default(), dhap4pair: Default::default(), dhap5pair: Default::default(),
            dhap6pair: Default::default(), dhap_exon9_x2: Default::default(), dhap_exon9_x3: Default::default(),
            dhap_exon9_x4: Default::default(), dhap_dup_exon9: Default::default(), dstar: Default::default(),
        }
    }

    fn pass_call() -> D6Call {
        D6Call {
            total_cn: Some(4),
            genotype: Some("*1/*1".to_string()),
            call_info: Some("unique_match".to_string()),
            total_cn_raw: Some(4.0),
            spacer_cn_raw: Some(4.0),
            filter: Some("PASS".to_string()),
            no_call_reason: None,
            ..D6Call::no_call(0.1, 33.0, NoCallReason::NoNormalizedDepth)
        }
    }

    fn one_mixture(gate: Option<GmmGate>) -> GmmEvidence {
        let underflow = gate == Some(GmmGate::Underflow);
        GmmEvidence {
            raw_value: 4.062,
            scaled_value: 2.031,
            value_shift: 0.985,
            posterior_cutoff: 0.95,
            p_value_cutoff: 0.001,
            best_state: (!underflow).then_some(4),
            best_posterior: (!underflow).then_some(0.75),
            best_tail_p: (!underflow).then_some(0.25),
            gate,
            states: vec![
                GmmStateEvidence { cn: 0, mu: 0.0, sd: 0.032, prior: 0.5, posterior: (!underflow).then_some(0.25) },
                GmmStateEvidence { cn: 1, mu: 0.5, sd: 0.04, prior: 0.5, posterior: (!underflow).then_some(0.75) },
            ],
        }
    }

    fn call_with_mixtures(total_gate: Option<GmmGate>, high: bool) -> D6Call {
        D6Call {
            cn_evidence: Some(CnEvidence { total: one_mixture(total_gate), spacer: one_mixture(None) }),
            high_cn_low_confidence: high,
            ..pass_call()
        }
    }

    #[test]
    fn cn_evidence_is_null_when_the_mixtures_did_not_run() {
        let call = D6Call::no_call(0.0, 0.0, NoCallReason::NoNormalizedDepth);
        assert_eq!(cn_evidence_json(&call), serde_json::Value::Null);
    }

    #[test]
    fn cn_evidence_has_its_fields_in_the_order_of_the_design_page() {
        let j = cn_evidence_json(&call_with_mixtures(None, false));
        let keys = |v: &serde_json::Value| v.as_object().unwrap().keys().cloned().collect::<Vec<_>>();
        assert_eq!(keys(&j), ["total", "spacer"]);
        assert_eq!(
            keys(&j["total"]),
            ["raw_value", "scaled_value", "value_shift", "posterior_cutoff", "p_value_cutoff", "best_state",
             "best_posterior", "best_tail_p", "gate", "cn_source", "states"]
        );
        assert_eq!(
            keys(&j["spacer"]),
            ["raw_value", "scaled_value", "value_shift", "posterior_cutoff", "p_value_cutoff", "best_state",
             "best_posterior", "best_tail_p", "gate", "states"]
        );
        assert_eq!(keys(&j["total"]["states"][0]), ["cn", "mu", "sd", "prior", "posterior"]);
        assert_eq!(
            serde_json::to_string(&j["spacer"]).unwrap(),
            "{\"raw_value\":4.062,\"scaled_value\":2.031,\"value_shift\":0.985,\"posterior_cutoff\":0.95,\
\"p_value_cutoff\":0.001,\"best_state\":4,\"best_posterior\":0.75,\"best_tail_p\":0.25,\"gate\":null,\
\"states\":[{\"cn\":0,\"mu\":0.0,\"sd\":0.032,\"prior\":0.5,\"posterior\":0.25},\
{\"cn\":1,\"mu\":0.5,\"sd\":0.04,\"prior\":0.5,\"posterior\":0.75}]}"
        );
    }

    #[test]
    fn structure_vote_json_writes_every_zone_and_nulls_the_unused_site_vote() {
        assert_eq!(structure_vote_json(&D6Call::no_call(0.0, 0.0, NoCallReason::NoNormalizedDepth)), serde_json::Value::Null);
        let sites: Vec<Option<u32>> = (0..117).map(|i| Some(if i < 40 || (60..74).contains(&i) { 3 } else { 2 })).collect();
        let (vote_tag, used) = get_cnvtag(4, &[], &sites, None, Some(2));
        let evidence = vote_evidence(4, &[], &sites, None, Some(2));
        let mismatch = evidence.differs_from(&used);
        let call = D6Call {
            structure_vote: Some(StructureVote { evidence, used, vote_tag, tag_source: TagSource::HmmCnv, mismatch }),
            ..D6Call::no_call(0.0, 0.0, NoCallReason::NoNormalizedDepth)
        };
        let json = structure_vote_json(&call);
        let keys: Vec<&String> = json.as_object().unwrap().keys().collect();
        assert_eq!(keys, ["vote_tag", "tag_source", "mismatch", "exon9_and_downstream", "exon9_to_intron4", "intron4_to_intron1", "intron1_upstream"]);
        assert_eq!(json["tag_source"], "hmm_cnv");
        assert_eq!(json["exon9_to_intron4"]["value_used"], 3);
        assert_eq!(json["intron1_upstream"]["value_used"], 2);
        assert_eq!(json["mismatch"], false);
        // By hand: zone B (sites 9 to 39) is all 3; zone C (40 to 73) has 20 sites of 2 and 14 of 3, so the two
        // zones have different values and a writer that mixes them up fails here.
        assert_eq!(
            json["intron4_to_intron1"],
            serde_json::json!({"sites_with_call": 34, "winner": 2, "winner_count": 20, "runner_up": 3,
                "runner_up_count": 14, "min_required": 19, "filled_from_neighbor": false, "value_used": 2})
        );
        // The spacer copy number is known, so the site vote of zone A was not used: its fields are null.
        assert_eq!(
            json["exon9_and_downstream"],
            serde_json::json!({"route": "total_minus_spacer", "sites_with_call": null, "winner": null, "winner_count": null,
                "runner_up": null, "runner_up_count": null, "min_required": null, "value_used": 2})
        );
        let d_keys: Vec<&String> = json["intron1_upstream"].as_object().unwrap().keys().collect();
        assert_eq!(d_keys, ["sites_with_call", "winner", "winner_count", "runner_up", "runner_up_count", "min_required",
            "sites_equal_total_minus_2", "loose_rule_used", "value_used"]);
    }

    #[test]
    fn cn_source_names_where_the_total_came_from() {
        let source = |gate, high| cn_evidence_json(&call_with_mixtures(gate, high))["total"]["cn_source"].clone();
        assert_eq!(source(None, false), "gmm");
        assert_eq!(source(Some(GmmGate::PosteriorBelowCutoff), true), "rounded_raw_value");
        assert_eq!(source(Some(GmmGate::TailPBelowCutoff), true), "rounded_raw_value");
        assert_eq!(source(Some(GmmGate::PosteriorBelowCutoff), false), "no_call");
        assert_eq!(source(Some(GmmGate::TailPBelowCutoff), false), "no_call");
        assert_eq!(source(Some(GmmGate::Underflow), false), "no_call");
    }

    #[test]
    fn the_gate_is_written_as_text_and_underflow_leaves_the_numbers_null() {
        let j = cn_evidence_json(&call_with_mixtures(Some(GmmGate::Underflow), false));
        assert_eq!(j["total"]["gate"], "underflow");
        assert!(j["total"]["best_state"].is_null());
        assert!(j["total"]["best_posterior"].is_null());
        assert!(j["total"]["best_tail_p"].is_null());
        assert!(j["total"]["states"].as_array().unwrap().iter().all(|s| s["posterior"].is_null()));
        assert_eq!(j["spacer"]["gate"], serde_json::Value::Null);
        let j = cn_evidence_json(&call_with_mixtures(Some(GmmGate::PosteriorBelowCutoff), false));
        assert_eq!(j["total"]["gate"], "posterior_below_cutoff");
        let j = cn_evidence_json(&call_with_mixtures(Some(GmmGate::TailPBelowCutoff), false));
        assert_eq!(j["total"]["gate"], "tail_p_below_cutoff");
    }

    #[test]
    fn the_trust_keys_come_after_every_existing_key() {
        let mut record = serde_json::json!({"Coverage_MAD": 0.0, "Flags": {}, "Evidence": {}});
        insert_trust_keys(&mut record, &call_with_mixtures(None, false));
        let keys: Vec<&String> = record.as_object().unwrap().keys().collect();
        assert_eq!(keys, ["Coverage_MAD", "Flags", "Evidence", "No_call", "Repair", "CN_evidence", "Structure_vote"]);
        let mut record = serde_json::json!({"Coverage_MAD": 0.0, "Flags": {}});
        insert_trust_keys(&mut record, &D6Call::no_call(0.0, 0.0, NoCallReason::NoNormalizedDepth));
        assert_eq!(
            serde_json::to_string(&record).unwrap(),
            "{\"Coverage_MAD\":0.0,\"Flags\":{},\"No_call\":{\"reason\":\"no_normalized_depth\"},\"Repair\":null,\"CN_evidence\":null,\"Structure_vote\":null}"
        );
    }

    /// One example of each of the nine reasons, with the JSON the design page gives for it.
    fn every_reason() -> Vec<(NoCallReason, serde_json::Value)> {
        use serde_json::json;
        vec![
            (NoCallReason::AlignmentFileUnreadable { message: "m2".into() },
             json!({"reason": "alignment_file_unreadable", "message": "m2"})),
            (NoCallReason::DepthNormalizationFailed { message: "m3".into() },
             json!({"reason": "depth_normalization_failed", "message": "m3"})),
            (NoCallReason::NoNormalizedDepth, json!({"reason": "no_normalized_depth"})),
            (NoCallReason::AlleleCountsUnreadable { message: "m5".into() },
             json!({"reason": "allele_counts_unreadable", "message": "m5"})),
            (NoCallReason::TotalCnNotCalled {
                total_cn_raw: 4.47, spacer_cn_raw: 2.01, gate: Some(GmmGate::PosteriorBelowCutoff) },
             json!({"reason": "total_cn_not_called", "total_cn_raw": 4.47, "spacer_cn_raw": 2.01,
                    "gate": "posterior_below_cutoff"})),
            (NoCallReason::CnvGroupNotReportable { tag: None },
             json!({"reason": "cnv_group_not_reportable", "tag": null})),
            (NoCallReason::HaplotypeEvidenceUnreadable { message: "m8".into() },
             json!({"reason": "haplotype_evidence_unreadable", "message": "m8"})),
            (NoCallReason::NoStarAlleleCall { call_info: Some("no_match".into()), matched: false },
             json!({"reason": "no_star_allele_call", "call_info": "no_match", "matched": false})),
            (NoCallReason::Cyp2d6ContigNotInHeader { contig: "chr22".into(), path: "no_normalized_depth".into() },
             json!({"reason": "cyp2d6_contig_not_in_header", "contig": "chr22", "path": "no_normalized_depth"})),
        ]
    }

    fn keys_of(v: &serde_json::Value) -> Vec<String> {
        v.as_object().unwrap().keys().cloned().collect()
    }

    #[test]
    fn each_no_call_reason_has_its_json_in_the_order_of_the_design_page() {
        let all = every_reason();
        assert_eq!(all.len(), 9);
        for (reason, want) in all {
            let call = D6Call::no_call(0.0, 0.0, reason);
            let got = no_call_json(&call);
            assert_eq!(got, want);
            assert_eq!(keys_of(&got), keys_of(&want), "field order of {}", want["reason"]);
        }
        // The other fields of the two that carry an option.
        let call = D6Call::no_call(0.0, 0.0, NoCallReason::CnvGroupNotReportable { tag: Some("odd".into()) });
        assert_eq!(no_call_json(&call)["tag"], "odd");
        let call = D6Call::no_call(0.0, 0.0, NoCallReason::NoStarAlleleCall { call_info: None, matched: true });
        assert_eq!(no_call_json(&call), serde_json::json!({"reason": "no_star_allele_call", "call_info": null, "matched": true}));
        let call = D6Call::no_call(0.0, 0.0, NoCallReason::TotalCnNotCalled {
            total_cn_raw: 1.0, spacer_cn_raw: 2.0, gate: None });
        assert!(no_call_json(&call)["gate"].is_null());
    }

    #[test]
    fn no_call_is_null_when_there_is_a_genotype_whatever_reason_is_stored() {
        for (reason, _) in every_reason() {
            let call = D6Call { genotype: Some("*1/*1".into()), ..D6Call::no_call(0.0, 0.0, reason) };
            assert!(no_call_json(&call).is_null());
        }
        // An empty text counts as a Genotype here.
        let call = D6Call { genotype: Some(String::new()), ..D6Call::no_call(0.0, 0.0, NoCallReason::NoNormalizedDepth) };
        assert!(no_call_json(&call).is_null());
        assert!(no_call_json(&pass_call()).is_null());
    }

    #[test]
    fn repair_is_null_or_the_note_in_the_order_of_the_design_page() {
        assert!(repair_json(&pass_call()).is_null());
        let call = D6Call {
            repair: Some(RepairNote {
                variant: "g.42126611C>G".into(), count_from: 1, count_to: 2, alternatives: vec!["g.X".into()] }),
            ..pass_call()
        };
        let j = repair_json(&call);
        assert_eq!(
            serde_json::to_string(&j).unwrap(),
            "{\"kind\":\"add_one_copy\",\"variant\":\"g.42126611C>G\",\"count_from\":1,\"count_to\":2,\"alternatives\":[\"g.X\"]}"
        );
    }

    #[test]
    fn a_no_call_with_no_reason_stored_reads_not_recorded() {
        let call = D6Call { no_call_reason: None, ..D6Call::no_call(0.0, 0.0, NoCallReason::NoNormalizedDepth) };
        assert_eq!(no_call_json(&call), serde_json::json!({"reason": "not_recorded"}));
    }

    #[test]
    fn a_missing_contig_replaces_the_reason_of_a_no_call_only() {
        let reason = NoCallReason::CnvGroupNotReportable { tag: Some("odd".into()) };
        // A missing contig and a null Genotype: replaced; `path` holds the first reason.
        let mut call = D6Call::no_call(0.0, 0.0, reason.clone());
        settle_no_call(&mut call, Some("chr22"), "s1");
        assert_eq!(
            no_call_json(&call),
            serde_json::json!({"reason": "cyp2d6_contig_not_in_header", "contig": "chr22", "path": "cnv_group_not_reportable"})
        );
        // A missing contig and a Genotype: nothing changes.
        let mut call = pass_call();
        call.no_call_reason = Some(reason.clone());
        settle_no_call(&mut call, Some("chr22"), "s1");
        assert_eq!(call.no_call_reason, Some(reason.clone()));
        assert_eq!(call.genotype.as_deref(), Some("*1/*1"));
        // No missing contig and a null Genotype: nothing changes.
        let mut call = D6Call::no_call(0.0, 0.0, reason.clone());
        settle_no_call(&mut call, None, "s1");
        assert_eq!(call.no_call_reason, Some(reason.clone()));
        // No contig list read: `main` passes no missing contig, so this is the case above. A missing contig with
        // no reason stored: `path` reads `not_recorded`.
        let mut call = D6Call { no_call_reason: None, ..D6Call::no_call(0.0, 0.0, reason) };
        settle_no_call(&mut call, Some("22"), "s1");
        assert_eq!(
            no_call_json(&call),
            serde_json::json!({"reason": "cyp2d6_contig_not_in_header", "contig": "22", "path": "not_recorded"})
        );
    }

    fn misfit_evidence() -> serde_json::Value {
        serde_json::json!({"rows": [{"name": "zone_D43", "judged": true, "status": "does_not_fit", "measured": {}}]})
    }

    fn fits_evidence() -> serde_json::Value {
        serde_json::json!({"rows": [{"name": "zone_D43", "judged": true, "status": "fits", "measured": {}}]})
    }

    /// Run finish_call with an injected block; returns (call, evidence, score, number of closure calls).
    fn run_finish(args: &[&str], mut call: D6Call, block: serde_json::Value)
        -> (D6Call, Option<serde_json::Value>, f64, usize)
    {
        let features = feature_flags(&parse(args).unwrap());
        let sc = empty_star_combinations();
        let mut calls = 0usize;
        let (ev, conf) = finish_call(&mut call, &features, "S1", &sc, |_| { calls += 1; block });
        (call, ev, conf.score, calls)
    }

    #[test]
    fn finish_call_no_flags_computes_nothing_and_changes_nothing() {
        let sc = empty_star_combinations();
        let (call, ev, score, n) = run_finish(&[], pass_call(), misfit_evidence());
        assert_eq!(n, 0);
        assert!(ev.is_none());
        assert_eq!(call.filter.as_deref(), Some("PASS"));
        assert_eq!(score, confidence_for(&pass_call(), &sc).score);
    }

    #[test]
    fn finish_call_evidence_table_only_shows_the_block_and_keeps_pass() {
        let sc = empty_star_combinations();
        let (call, ev, score, n) = run_finish(&["--evidence-table"], pass_call(), misfit_evidence());
        assert_eq!(n, 1);
        assert_eq!(ev, Some(misfit_evidence()));
        assert_eq!(call.filter.as_deref(), Some("PASS"));
        assert_eq!(score, confidence_for(&pass_call(), &sc).score);
    }

    #[test]
    fn finish_call_zone_filter_relabels_and_confidence_follows() {
        let sc = empty_star_combinations();
        let pass_score = confidence_for(&pass_call(), &sc).score;
        let (call, ev, score, n) = run_finish(&["--zone-filter"], pass_call(), misfit_evidence());
        assert_eq!(n, 1);
        assert_eq!(call.filter.as_deref(), Some("Upstream_zone_misfit"));
        assert_eq!(ev, Some(misfit_evidence()));
        assert!(score < pass_score);
        assert_eq!(score, confidence_for(&call, &sc).score);
    }

    #[test]
    fn finish_call_zone_filter_leaves_fits_error_and_non_pass_alone() {
        let sc = empty_star_combinations();
        let pass_score = confidence_for(&pass_call(), &sc).score;
        let (call, _, score, _) = run_finish(&["--zone-filter"], pass_call(), fits_evidence());
        assert_eq!((call.filter.as_deref(), score), (Some("PASS"), pass_score));
        let err = serde_json::json!({"status": "error", "error": "x"});
        let (call, ev, score, _) = run_finish(&["--zone-filter"], pass_call(), err.clone());
        assert_eq!((call.filter.as_deref(), score), (Some("PASS"), pass_score));
        assert_eq!(ev, Some(err));
        let mut fz = pass_call();
        fz.filter = Some("Fuzzy_match".to_string());
        let before = confidence_for(&fz, &sc).score;
        let (call, _, score, _) = run_finish(&["--zone-filter"], fz, misfit_evidence());
        assert_eq!((call.filter.as_deref(), score), (Some("Fuzzy_match"), before));
    }

    #[test]
    fn finish_call_both_flags_compute_the_block_once() {
        let (call, ev, _, n) = run_finish(&["--evidence-table", "--zone-filter"], pass_call(), misfit_evidence());
        assert_eq!(n, 1);
        assert!(ev.is_some());
        assert_eq!(call.filter.as_deref(), Some("Upstream_zone_misfit"));
    }

    #[test]
    fn apply_zone_filter_changes_filter_and_confidence_follows() {
        let sc = empty_star_combinations();
        let mut call = pass_call();
        let before = confidence_for(&call, &sc).score;
        let ev = serde_json::json!({"rows": [{"name": "zone_D43", "judged": true, "status": "does_not_fit",
            "measured": {"k": 100, "n": 400, "n_gb": 400, "d6_share": 0.25, "z_prime": -10.2}}]});
        assert!(apply_zone_filter(&mut call, &ev, "S1"));
        assert_eq!(call.filter.as_deref(), Some("Upstream_zone_misfit"));
        assert!(confidence_for(&call, &sc).score < before, "the confidence score must drop");
        call.filter = Some("PASS".to_string());
        let fits = serde_json::json!({"rows": [{"name": "zone_D43", "judged": true, "status": "fits", "measured": {}}]});
        assert!(!apply_zone_filter(&mut call, &fits, "S1"));
        assert_eq!(call.filter.as_deref(), Some("PASS"));
    }

    #[test]
    fn evidence_table_flag_parses_and_is_reported() {
        assert!(!feature_flags(&parse(&[]).unwrap()).evidence_table);
        let cli = parse(&["--evidence-table"]).unwrap();
        assert!(feature_flags(&cli).evidence_table);
        let j = feature_flags_json(&feature_flags(&cli));
        assert_eq!(j["evidence_table"], serde_json::json!(true));
        let j0 = feature_flags_json(&feature_flags(&parse(&[]).unwrap()));
        assert_eq!(j0["evidence_table"], serde_json::json!(false));
    }

    /// `pass_call()` has a genotype and Total_CN 4 but no CNV group, no spacer count, no variants, no counts.
    #[test]
    fn a_call_outside_the_scope_gives_no_list_and_is_left_as_it_was() {
        let call = pass_call();
        let before = format!("{call:?}");
        let dstar = get_hap_table(data::STAR_TABLE, &[]).dstar;
        let functionality = phenotype::load_haplotype_functionality(data::HAPLOTYPE_FUNC);
        let block = diplotype_list_json(&call, call.genotype.as_deref(), &dstar, &functionality);
        assert_eq!(block["Status"], "no_list");
        assert_eq!(
            block["Reason"],
            serde_json::json!(["cnv_group", "spacer_cn", "consensus_missing", "variants_called_missing", "no_counts"])
        );
        assert_eq!(format!("{call:?}"), before);
    }

    #[test]
    fn a_panic_in_the_list_code_gives_no_list() {
        let block = no_list_on_panic(|| -> serde_json::Value { panic!("boom") });
        assert_eq!(block["Status"], "no_list");
        assert_eq!(block["Reason"], serde_json::json!(["internal_error: boom"]));
    }

    #[test]
    fn call_view_takes_each_field_from_its_own_call_field() {
        // Every field gets a value no other field has, so a swap or a constant shows.
        let call = D6Call {
            total_cn: Some(5),
            cnv_group: Some("grp".to_string()),
            spacer_cn: Some(6),
            cnv_consensus: Some("1,2,3,4,5".to_string()),
            exon9_cn: Some(7),
            genotype: Some("*unsorted/call".to_string()),
            total_cn_raw: Some(5.25),
            spacer_cn_raw: Some(6.75),
            no_call_reason: None,
            ..D6Call::no_call(0.1, 33.0, NoCallReason::NoNormalizedDepth)
        };
        let v = call_view(&call, Some("*json/genotype"));
        assert_eq!(v.total_cn, Some(5));
        assert_eq!(v.cnv_group, Some("grp"));
        assert_eq!(v.spacer_cn, Some(6));
        assert_eq!(v.cnv_consensus, Some("1,2,3,4,5"));
        assert_eq!(v.exon9_cn, Some(7));
        assert_eq!(v.genotype, Some("*json/genotype"));
        assert_eq!(v.total_cn_raw, Some(5.25));
        // A no-call: every predicate field is None.
        let nc = D6Call::no_call(0.1, 33.0, NoCallReason::NoNormalizedDepth);
        let v = call_view(&nc, None);
        assert_eq!(
            (v.total_cn, v.cnv_group, v.spacer_cn, v.cnv_consensus, v.exon9_cn, v.genotype, v.total_cn_raw),
            (None, None, None, None, None, None, None)
        );
    }

    #[test]
    fn evidence_json_unopenable_bam_is_the_error_block() {
        let db = get_snp_position(data::SNP_FILE, "chr38", None);
        let call = D6Call::no_call(0.0, 0.0, NoCallReason::NoNormalizedDepth);
        let missing = std::env::temp_dir().join(format!("cyrius_evidence_missing_{}.bam", std::process::id()));
        let ev = evidence_json(&call, None, missing.to_str().unwrap(), None, None, &db);
        assert_eq!(ev["status"], "error", "{ev}");
        assert!(ev["error"].as_str().unwrap().starts_with("cannot open "), "{ev}");
        assert_eq!(ev.as_object().unwrap().len(), 2, "{ev}");
    }

    #[test]
    fn fuzzy_matching_is_on_by_default() {
        let cli = parse(&[]).unwrap();
        assert!(feature_flags(&cli).fuzzy_match);
    }

    #[test]
    fn no_fuzzy_match_turns_fuzzy_matching_off() {
        let cli = parse(&["--no-fuzzy-match"]).unwrap();
        assert!(!feature_flags(&cli).fuzzy_match);
    }

    #[test]
    fn fuzzy_match_is_still_accepted_and_changes_nothing() {
        let cli = parse(&["--fuzzy-match"]).unwrap();
        assert!(feature_flags(&cli).fuzzy_match);
    }

    #[test]
    fn fuzzy_match_and_no_fuzzy_match_conflict() {
        let err = parse(&["--fuzzy-match", "--no-fuzzy-match"]).unwrap_err();
        assert_eq!(err.kind(), ErrorKind::ArgumentConflict, "{err}");
    }

    #[test]
    fn phase_disambiguation_is_on_by_default() {
        let cli = parse(&[]).unwrap();
        assert!(feature_flags(&cli).phase_disambiguate);
    }

    #[test]
    fn no_phase_disambiguate_turns_phasing_off() {
        let cli = parse(&["--no-phase-disambiguate"]).unwrap();
        assert!(!feature_flags(&cli).phase_disambiguate);
    }

    #[test]
    fn phase_disambiguate_is_still_accepted_and_changes_nothing() {
        let cli = parse(&["--phase-disambiguate"]).unwrap();
        assert!(feature_flags(&cli).phase_disambiguate);
    }

    #[test]
    fn phase_disambiguate_and_no_phase_disambiguate_conflict() {
        let err = parse(&["--phase-disambiguate", "--no-phase-disambiguate"]).unwrap_err();
        assert_eq!(err.kind(), ErrorKind::ArgumentConflict, "{err}");
    }

    #[test]
    fn phase_pairs_truncated_is_null_when_the_phase_step_did_not_run() {
        assert_eq!(phase_pairs_truncated_json(None), serde_json::Value::Null);
    }

    #[test]
    fn phase_pairs_truncated_distinguishes_a_complete_list_from_an_aborted_one() {
        assert_eq!(phase_pairs_truncated_json(Some(false)), serde_json::json!(false));
        assert_eq!(phase_pairs_truncated_json(Some(true)), serde_json::json!(true));
    }

    #[test]
    fn phase_pairs_json_is_null_when_the_phase_step_did_not_run() {
        assert_eq!(phase_pairs_json(None), serde_json::Value::Null);
        assert_eq!(phase_pairs_json(Some(&[])), serde_json::json!([]));
    }

    #[test]
    fn phase_pairs_json_reports_each_pair_in_order_with_rr_inside_cis() {
        use cyrius_rs::caller::phase_disambiguate::{PairEvidence, PhaseCounts};
        let pair = |va: &str, vb: &str, pos_a, pos_b, counts| PairEvidence {
            va: va.to_string(),
            vb: vb.to_string(),
            pos_a,
            pos_b,
            counts,
        };
        let pairs = [
            pair(
                "g.42129754G>A",
                "g.42126611C>G",
                42_129_753,
                42_126_610,
                PhaseCounts { aa: 4, ar: 1, ra: 0, rr_all: 5, rr_anchored: 3 },
            ),
            pair(
                "g.42126611C>G",
                "g.42127941G>A",
                42_126_610,
                42_127_940,
                PhaseCounts { aa: 0, ar: 2, ra: 6, rr_all: 1, rr_anchored: 0 },
            ),
        ];
        assert_eq!(
            phase_pairs_json(Some(&pairs)),
            serde_json::json!([
                {"a": "g.42129754G>A", "b": "g.42126611C>G", "distance_bp": 3143,
                 "cis": 7, "trans": 1, "rr": 3},
                {"a": "g.42126611C>G", "b": "g.42127941G>A", "distance_bp": 1330,
                 "cis": 0, "trans": 8, "rr": 0},
            ])
        );
    }

    #[test]
    fn a_step_narrows_a_call_only_when_it_leaves_fewer_options() {
        assert!(narrows_call("*1/*21;*2/*21", "*1/*21"));
        assert!(narrows_call("*1/*2;*1/*3;*2/*3", "*1/*3;*1/*2"));
        // The resolver reorders a near-tie it keeps whole; that is not narrowing.
        assert!(!narrows_call("*1/*21;*2/*21", "*2/*21;*1/*21"));
    }

    /// Item 4: the class of each feature flag. The names to check are read from the command-line
    /// definition, so a new flag without a class fails here.
    const FLAG_CLASSES: &[(&str, &[&str])] = &[
        ("[NO EFFECT] ", &["fuzzy-match", "phase-disambiguate"]),
        ("[LOG ONLY] ", &["het-check", "clip-evidence", "d7-depth"]),
        ("[JSON BLOCK ONLY] ", &["kmer-validation", "candidate-ranking", "evidence-table", "diplotype-list", "split-filter"]),
        ("[CAN CHANGE GENOTYPE OR FILTER] ", &[
            "strand-bias-all", "no-fuzzy-match", "no-phase-disambiguate", "phase-readpair",
            "changepoint-hybrid", "hmm-cnv", "spacer-cn-check", "consistency-check", "zone-filter",
        ]),
    ];
    /// Options that are not feature flags: they name files, the sample, threads or extra output files.
    const NOT_FEATURE_FLAGS: &[&str] = &[
        "input", "genome", "outDir", "id", "threads", "countFilePath", "reference",
        "population-info", "haplotype-info", "print", "help", "version",
    ];

    #[test]
    fn every_feature_flag_has_a_class_and_its_help_text_starts_with_it() {
        use clap::CommandFactory;
        let command = Cli::command();
        let mut seen = 0;
        for arg in command.get_arguments() {
            let long = arg.get_long().unwrap_or_else(|| panic!("{} has no long name", arg.get_id()));
            if NOT_FEATURE_FLAGS.contains(&long) {
                continue;
            }
            let class = FLAG_CLASSES
                .iter()
                .find(|(_, flags)| flags.contains(&long))
                .map(|(class, _)| *class)
                .unwrap_or_else(|| panic!("--{long} has no class in FLAG_CLASSES"));
            let help = arg.get_help().map(|h| h.to_string()).unwrap_or_default();
            assert!(help.starts_with(class), "the help text of --{long} does not start with {class:?}: {help:?}");
            seen += 1;
        }
        let in_table: usize = FLAG_CLASSES.iter().map(|(_, flags)| flags.len()).sum();
        assert_eq!(seen, in_table, "the class table names a flag the command line does not have");
        assert_eq!(seen, 19);
    }

    #[test]
    fn a_no_effect_flag_gives_one_log_line_naming_the_flag_that_works() {
        assert_eq!(no_effect_flag_notes(&parse(&[]).unwrap()), Vec::<&str>::new());
        assert_eq!(no_effect_flag_notes(&parse(&["--no-fuzzy-match"]).unwrap()), Vec::<&str>::new());
        assert_eq!(no_effect_flag_notes(&parse(&["--no-phase-disambiguate"]).unwrap()), Vec::<&str>::new());
        let fuzzy = no_effect_flag_notes(&parse(&["--fuzzy-match"]).unwrap());
        assert_eq!(fuzzy.len(), 1);
        assert!(fuzzy[0].starts_with("--fuzzy-match has no effect") && fuzzy[0].contains("--no-fuzzy-match"));
        let phase = no_effect_flag_notes(&parse(&["--phase-disambiguate"]).unwrap());
        assert_eq!(phase.len(), 1);
        assert!(phase[0].starts_with("--phase-disambiguate has no effect") && phase[0].contains("--no-phase-disambiguate"));
        assert_eq!(no_effect_flag_notes(&parse(&["--fuzzy-match", "--phase-disambiguate"]).unwrap()).len(), 2);
    }

    #[test]
    fn removed_flags_are_rejected() {
        for flag in ["--diplotype-caller", "--quality-aware"] {
            let err = parse(&[flag]).unwrap_err();
            assert_eq!(err.kind(), ErrorKind::UnknownArgument, "{flag}: {err}");
        }
    }
}
