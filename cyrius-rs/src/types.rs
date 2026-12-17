use crate::caller::phase_disambiguate::PairEvidence;
use indexmap::IndexMap;
use std::collections::HashMap;

/// Genomic region: (chromosome, start, end, name)
pub type Region = (String, i64, i64, String);

/// Region dictionary: region_type -> Vec<(Region, gc_content)>
pub type RegionDic = IndexMap<String, Vec<(Region, f64)>>;

/// GMM parameters: variant_id -> parameter_name -> list of values
pub type GmmParameter = HashMap<String, HashMap<String, Vec<String>>>;

/// SNP lookup database
#[derive(Debug, Clone)]
pub struct SnpLookup {
    pub dsnp1: IndexMap<String, String>,
    pub dsnp2: IndexMap<String, String>,
    pub nchr: String,
    pub dindex: HashMap<String, usize>,
}

/// Copy number call result from GMM
#[derive(Debug, Clone, Copy)]
pub struct CnCall {
    pub cn: Option<u32>,
    pub depth_value: f64,
}

/// Which test of a copy-number mixture kept its best state from being called.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GmmGate {
    PosteriorBelowCutoff,
    TailPBelowCutoff,
    Underflow,
}

impl GmmGate {
    /// The text written to the JSON.
    pub fn as_str(self) -> &'static str {
        match self {
            GmmGate::PosteriorBelowCutoff => "posterior_below_cutoff",
            GmmGate::TailPBelowCutoff => "tail_p_below_cutoff",
            GmmGate::Underflow => "underflow",
        }
    }
}

/// One state of a copy-number mixture, as written to `CN_evidence`.
#[derive(Debug, Clone, PartialEq)]
pub struct GmmStateEvidence {
    pub cn: usize,
    pub mu: f64,
    pub sd: f64,
    pub prior: f64,
    /// `None` on underflow.
    pub posterior: Option<f64>,
}

/// What one copy-number mixture saw for one depth value (`Gmm::posteriors`).
/// It is written to the output. No call reads it.
#[derive(Debug, Clone, PartialEq)]
pub struct GmmEvidence {
    /// The number written as `Total_CN_raw` or `Spacer_CN_raw`.
    pub raw_value: f64,
    /// The number the mixture sees: `(depth / 2) / shift`, not rounded.
    pub scaled_value: f64,
    pub value_shift: f64,
    /// Copies of the two constants of the mixture step.
    pub posterior_cutoff: f64,
    pub p_value_cutoff: f64,
    /// `None` on underflow, like the two fields after it.
    pub best_state: Option<usize>,
    pub best_posterior: Option<f64>,
    pub best_tail_p: Option<f64>,
    /// `None` when the best state is called.
    pub gate: Option<GmmGate>,
    /// Every state of the mixture, in order.
    pub states: Vec<GmmStateEvidence>,
}

/// The two mixtures of one sample: total copy number and spacer copy number.
#[derive(Debug, Clone, PartialEq)]
pub struct CnEvidence {
    pub total: GmmEvidence,
    pub spacer: GmmEvidence,
}

/// Normalized depth result
#[derive(Debug, Clone)]
pub struct NormalizedDepth {
    pub normalized: HashMap<String, Option<f64>>,
    pub mediandepth: f64,
    pub mad: f64,
    /// Fraction of mapped reads starting in REP7 that have MAPQ 0 (None when
    /// not measured, e.g. from a count file, or when REP7 has no mapped reads).
    pub rep7_mapq0_fraction: Option<f64>,
}

/// Raw copy number call (d67 + spacer)
#[derive(Debug, Clone, Copy)]
pub struct RawCnCall {
    pub d67_cn: Option<u32>,
    pub d67_depth: f64,
    pub spacer_cn: Option<u32>,
    pub spacer_depth: f64,
}

/// CN regions for CNVTAG lookup
#[derive(Debug, Clone, Copy)]
pub struct CnRegions {
    pub total_cn: u32,
    pub exon9_and_downstream: u32,
    pub exon9_to_intron1: u32,
    pub intron1_upstream: u32,
}

/// Consensus CN across genomic regions (from cnv_hybrid)
#[derive(Debug, Clone)]
pub struct CnConsensus {
    pub rep: u32,
    pub exon9_and_downstream: Option<u32>,
    pub exon9_to_intron4: Option<u32>,
    pub intron4_to_intron1: Option<u32>,
    pub intron1_upstream: Option<u32>,
}

/// The count behind one zone's vote (`Structure_vote`, item 6 part 2 of
/// docs/design/2026-12-03-six-trust-items.md).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ZoneTally {
    /// Sites of the zone with a copy-number call.
    pub sites_with_call: usize,
    /// The most common value and its count. On a tie the value seen first comes first, as in the vote.
    pub winner: Option<(u32, usize)>,
    /// The second value in that order and its count.
    pub runner_up: Option<(u32, usize)>,
    /// How many sites must agree for the zone to take the winner.
    pub min_required: usize,
}

impl ZoneTally {
    /// The zone value that the vote alone gives: the winner when enough sites agree.
    pub fn decided(&self) -> Option<u32> {
        self.winner.filter(|&(_, count)| count >= self.min_required).map(|(value, _)| value)
    }
}

/// How zone A (`exon9_and_downstream`) got its value.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ZoneARoute {
    TotalMinusSpacer,
    TotalMinusSpacerReplacedByExon9gc,
    SiteVote,
    Exon9gcFallback,
    None,
}

impl ZoneARoute {
    pub fn as_str(self) -> &'static str {
        match self {
            ZoneARoute::TotalMinusSpacer => "total_minus_spacer",
            ZoneARoute::TotalMinusSpacerReplacedByExon9gc => "total_minus_spacer_replaced_by_exon9gc",
            ZoneARoute::SiteVote => "site_vote",
            ZoneARoute::Exon9gcFallback => "exon9gc_fallback",
            ZoneARoute::None => "none",
        }
    }
}

/// The zone vote worked out again, apart from `get_cnvtag` (`cnv_hybrid::vote_evidence`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct VoteEvidence {
    pub a_route: ZoneARoute,
    /// `None` when the spacer copy number was known, so the site vote of zone A was not used.
    pub a_tally: Option<ZoneTally>,
    pub a_value: Option<u32>,
    pub b_tally: ZoneTally,
    pub b_filled_from_neighbor: bool,
    pub b_value: Option<u32>,
    pub c_tally: ZoneTally,
    pub c_filled_from_neighbor: bool,
    pub c_value: Option<u32>,
    pub d_tally: ZoneTally,
    /// `None` when the total copy number is below 2.
    pub d_sites_equal_total_minus_2: Option<usize>,
    pub d_loose_rule_used: bool,
    pub d_value: Option<u32>,
}

impl VoteEvidence {
    /// True when a zone value worked out here differs from the consensus the caller used.
    pub fn differs_from(&self, used: &CnConsensus) -> bool {
        self.a_value != used.exon9_and_downstream
            || self.b_value != used.exon9_to_intron4
            || self.c_value != used.intron4_to_intron1
            || self.d_value != used.intron1_upstream
    }
}

/// Where the CNV tag came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TagSource {
    Vote,
    ChangepointHybrid,
    HmmCnv,
    None,
}

impl TagSource {
    pub fn as_str(self) -> &'static str {
        match self {
            TagSource::Vote => "vote",
            TagSource::ChangepointHybrid => "changepoint_hybrid",
            TagSource::HmmCnv => "hmm_cnv",
            TagSource::None => "none",
        }
    }
}

/// What the structure vote saw (`Structure_vote`).
#[derive(Debug, Clone)]
pub struct StructureVote {
    pub evidence: VoteEvidence,
    /// The consensus that `get_cnvtag` returned: the zone values the caller used.
    pub used: CnConsensus,
    /// The tag that `get_cnvtag` returned.
    pub vote_tag: Option<String>,
    pub tag_source: TagSource,
    /// `evidence.differs_from(&used)`; must never be true.
    pub mismatch: bool,
}

/// Exon9 values passed to star allele matching
#[derive(Debug, Clone, Copy)]
pub struct Exon9Values {
    pub exon9_cn: Option<u32>,
    pub exon9cn_in_consensus: Option<u32>,
    pub exon9_raw_site1: f64,
    pub exon9_raw_site2: f64,
}

/// Star allele combination tables (11 tables)
#[derive(Debug, Clone)]
pub struct StarCombinations {
    pub dhap: HashMap<String, String>,
    pub dhap2: HashMap<String, Vec<String>>,
    pub dhap3: HashMap<String, Vec<String>>,
    pub dhap3pair: HashMap<String, Vec<String>>,
    pub dhap4pair: HashMap<String, Vec<String>>,
    pub dhap5pair: HashMap<String, Vec<String>>,
    pub dhap6pair: HashMap<String, Vec<String>>,
    pub dhap_exon9_x2: HashMap<String, Vec<String>>,
    pub dhap_exon9_x3: HashMap<String, Vec<String>>,
    pub dhap_exon9_x4: HashMap<String, Vec<String>>,
    pub dhap_dup_exon9: HashMap<String, Vec<String>>,
    /// Reverse map: star allele name -> variant key (e.g., "*21" -> "g.42128945C>T_g.42129033G>A")
    pub dstar: HashMap<String, String>,
}

/// Raw star allele call result
#[derive(Debug, Clone)]
pub struct RawStarCall {
    pub call_info: Option<String>,
    pub candidate: Vec<String>,
    pub star_call: Vec<String>,
}

/// How the retry that adds one copy repaired a call (`Repair`). The retry
/// is the only repair this note covers.
#[derive(Debug, Clone, PartialEq)]
pub struct RepairNote {
    /// The variant whose added copy gave the returned result.
    pub variant: String,
    /// How often `variant` was seen (N minus 2), and that number plus one.
    pub count_from: usize,
    pub count_to: usize,
    /// Later variants whose added copy gave the same call. They were not
    /// applied.
    pub alternatives: Vec<String>,
}

/// Which steps inside the matcher dropped a diplotype that also matched. Read only by `--split-filter`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct MatcherChoices {
    /// The rare-allele list (`RARE_ALLELES`) did; for `*68` calls, in at least one of the tries.
    pub by_frequency: bool,
    /// The `*68` route took the last entry of its list.
    pub by_rule: bool,
    /// A cn2 phase rule did, on read-backed phasing. Several diplotypes may be left.
    pub by_reads: bool,
}

/// What `--split-filter` needs from `d6_star_caller` and no other field of `D6Call` holds.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct FilterFacts {
    /// See `StarCall::unknown_sites_unmatched`.
    pub unknown_sites_unmatched: bool,
    /// See `StarCall::unknown_sites_ambiguous`.
    pub unknown_sites_ambiguous: bool,
    pub choices: MatcherChoices,
    /// `--spacer-cn-check` found a spacer copy number that does not fit the CNV group.
    pub spacer_cn_inconsistent: bool,
    /// Every label `--consistency-check` gave, in the order of the checks.
    pub consistency_flags: Vec<String>,
}

/// Final star allele call result
#[derive(Debug, Clone)]
pub struct StarCall {
    pub call_info: Option<String>,
    pub variants_called: Option<String>,
    pub raw_call: Option<Vec<String>>,
    pub clean_call: Option<String>,
    /// True when the sample had unknown target sites and no table key fit even
    /// with them masked. Any call then came from the retry or fuzzy fallback,
    /// which treats an unknown site as absent. Such a call never reaches PASS.
    pub unknown_sites_unmatched: bool,
    /// True when unknown target sites were masked and the masked lookup kept
    /// more than one candidate. A later read-evidence step may narrow such a set
    /// to one answer; that answer is not a clean call, so it never reads PASS.
    /// Computed from the masked result, before retry, fuzzy and cn2 phase rules.
    /// Never true together with `unknown_sites_unmatched`.
    pub unknown_sites_ambiguous: bool,
    /// Set only when the retry that adds one copy gave the call.
    pub repair: Option<RepairNote>,
    /// Which steps chose among several diplotypes.
    pub choices: MatcherChoices,
}

/// Compact, serializable summary of k-mer validation for the output.
///
/// Validation is an orthogonal QC channel that records whether an
/// alignment-free paralog ratio agrees with the depth-derived CNV tag.
/// It does NOT influence the genotype, filter, or confidence — only
/// records the verdict alongside them.
#[derive(Debug, Clone)]
pub struct KmerValidationSummary {
    pub agrees: bool,
    pub kmer_category: String,
    pub overall_ratio: f64,
    pub estimated_d6_cn: f64,
    pub estimated_d7_cn: f64,
    pub hybrid_detected: bool,
    pub total_reads: u64,
    pub matched_reads: u64,
    pub segments_summary: String,
}

/// Why a run ended without a Genotype (`No_call`). One variant for each
/// no-call path of `d6_star_caller`, and one for a CYP2D6 contig that the
/// alignment header does not hold.
#[derive(Debug, Clone, PartialEq)]
pub enum NoCallReason {
    /// The alignment file cannot be opened (only with `--countFilePath`).
    AlignmentFileUnreadable { message: String },
    DepthNormalizationFailed { message: String },
    /// No normalised depth for the CYP2D6 + CYP2D7 region.
    NoNormalizedDepth,
    AlleleCountsUnreadable { message: String },
    /// The mixture gave no total copy number. `gate` is the test that failed.
    TotalCnNotCalled { total_cn_raw: f64, spacer_cn_raw: f64, gate: Option<GmmGate> },
    /// `tag` is the CNV tag, or `None` when the vote gave none.
    CnvGroupNotReportable { tag: Option<String> },
    HaplotypeEvidenceUnreadable { message: String },
    /// `matched` is true when a star-allele match exists but cannot be written
    /// as a diplotype.
    NoStarAlleleCall { call_info: Option<String>, matched: bool },
    /// Replaces the reason of the path the run ended in. `path` is that
    /// reason's text, or `not_recorded` when none was set.
    Cyp2d6ContigNotInHeader { contig: String, path: String },
}

impl NoCallReason {
    /// The text written as `reason`.
    pub fn as_str(&self) -> &'static str {
        match self {
            NoCallReason::AlignmentFileUnreadable { .. } => "alignment_file_unreadable",
            NoCallReason::DepthNormalizationFailed { .. } => "depth_normalization_failed",
            NoCallReason::NoNormalizedDepth => "no_normalized_depth",
            NoCallReason::AlleleCountsUnreadable { .. } => "allele_counts_unreadable",
            NoCallReason::TotalCnNotCalled { .. } => "total_cn_not_called",
            NoCallReason::CnvGroupNotReportable { .. } => "cnv_group_not_reportable",
            NoCallReason::HaplotypeEvidenceUnreadable { .. } => "haplotype_evidence_unreadable",
            NoCallReason::NoStarAlleleCall { .. } => "no_star_allele_call",
            NoCallReason::Cyp2d6ContigNotInHeader { .. } => "cyp2d6_contig_not_in_header",
        }
    }
}

/// Full D6 call result (matches Python d6_call namedtuple)
#[derive(Debug, Clone)]
pub struct D6Call {
    pub coverage_mad: f64,
    pub median_depth: f64,
    pub total_cn: Option<u32>,
    pub spacer_cn: Option<u32>,
    pub total_cn_raw: Option<f64>,
    pub spacer_cn_raw: Option<f64>,
    pub variants_called: Option<Vec<String>>,
    pub cnv_group: Option<String>,
    pub genotype: Option<String>,
    pub filter: Option<String>,
    pub raw_star_allele: Option<Vec<String>>,
    pub call_info: Option<String>,
    pub exon9_cn: Option<u32>,
    pub cnv_consensus: Option<String>,
    pub d67_snp_call: Option<String>,
    pub d67_snp_raw: Option<String>,
    pub variant_raw_count: Option<IndexMap<String, String>>,
    pub kmer_validation: Option<KmerValidationSummary>,
    /// Top posterior from the likelihood resolver (None if it didn't run).
    pub resolver_posterior: Option<f64>,
    /// Which step narrowed a `;` call: `"fragment_phase"` or `"resolver"`
    /// (None if neither did).
    pub resolved_by: Option<&'static str>,
    /// Every differentiating pair the phase step counted (None if the phase
    /// step did not run).
    pub phase_pairs: Option<Vec<PairEvidence>>,
    /// See `PhaseOutcome.pairs_truncated`. `None` when the phase step did not
    /// run.
    pub phase_pairs_truncated: Option<bool>,
    /// See `NormalizedDepth::rep7_mapq0_fraction`.
    pub rep7_mapq0_fraction: Option<f64>,
    /// Target variants with no dosage call (see `call_variants::uncallable_variants`).
    pub uncallable_target_sites: Option<Vec<String>>,
    /// `Candidate_ranking` JSON (only with --candidate-ranking).
    pub candidate_ranking: Option<serde_json::Value>,
    /// Target sites where a strand test emptied the alt count, as (site, test). Only with --diplotype-list.
    pub strand_masked: Option<Vec<(String, String)>>,
    /// What the two copy-number mixtures saw (`CN_evidence`). `None` when the
    /// run ended before the mixtures ran.
    pub cn_evidence: Option<CnEvidence>,
    /// True when the mixture gave no total copy number and the caller took the
    /// rounded raw value in its place.
    pub high_cn_low_confidence: bool,
    /// Why there is no Genotype (`No_call`). Written only when the Genotype
    /// is null.
    pub no_call_reason: Option<NoCallReason>,
    /// Set when the retry that adds one copy gave the call (`Repair`).
    pub repair: Option<RepairNote>,
    /// What the structure vote saw (`Structure_vote`). `None` when the run
    /// ended before the vote ran.
    pub structure_vote: Option<StructureVote>,
    /// Read only by `--split-filter`.
    pub filter_facts: FilterFacts,
}

impl D6Call {
    /// Build an all-`None` no-call result carrying only the coverage stats.
    /// Used when the caller cannot proceed (e.g. depth normalization failed or
    /// the alignment file could not be read). The reason is required, so no
    /// path that uses this can leave it out.
    pub fn no_call(coverage_mad: f64, median_depth: f64, reason: NoCallReason) -> Self {
        D6Call {
            coverage_mad,
            median_depth,
            total_cn: None,
            spacer_cn: None,
            total_cn_raw: None,
            spacer_cn_raw: None,
            variants_called: None,
            cnv_group: None,
            genotype: None,
            filter: None,
            raw_star_allele: None,
            call_info: None,
            exon9_cn: None,
            cnv_consensus: None,
            d67_snp_call: None,
            d67_snp_raw: None,
            variant_raw_count: None,
            kmer_validation: None,
            resolver_posterior: None,
            resolved_by: None,
            phase_pairs: None,
            phase_pairs_truncated: None,
            rep7_mapq0_fraction: None,
            uncallable_target_sites: None,
            candidate_ranking: None,
            strand_masked: None,
            cn_evidence: None,
            high_cn_low_confidence: false,
            no_call_reason: Some(reason),
            repair: None,
            structure_vote: None,
            filter_facts: FilterFacts::default(),
        }
    }
}

/// Haplotype functionality info
#[derive(Debug, Clone)]
pub struct HaplotypeFunctionality {
    pub activity: String,
    pub function: String,
    pub evidence_strength: String,
    pub evidence_summary: String,
}

/// Haplotype detail for output
#[derive(Debug, Clone)]
pub struct HaplotypeDetail {
    pub haplotype: String,
    pub activity: String,
    pub function: String,
    pub evidence_strength: String,
    pub evidence_summary: String,
}

/// Prediction result per diplotype
#[derive(Debug, Clone)]
pub struct Prediction {
    pub total_activity: String,
    pub predicted_phenotype: String,
    pub haplotype_details: Vec<HaplotypeDetail>,
}

/// Resource info (all loaded parameters for calling)
#[derive(Debug, Clone)]
pub struct ResourceInfo {
    pub genome: String,
    pub gmm_parameter: GmmParameter,
    pub region_dic: RegionDic,
    pub snp_db: SnpLookup,
    pub var_db: SnpLookup,
    pub var_homo_db: SnpLookup,
    pub haplotype_db: HashMap<String, SnpLookup>,
    pub var_list: Vec<String>,
    pub star_combinations: StarCombinations,
}

/// Population frequency row
#[derive(Debug, Clone)]
pub struct FrequencyRow {
    pub biogeographic_group: String,
    pub values: IndexMap<String, String>,
}

/// Feature flags for toggling experimental improvements.
///
/// Serialized as-is into each sample's JSON record (`Flags`), so every field
/// added here is reported there with its effective value.
#[derive(Debug, Clone, Copy, serde::Serialize)]
pub struct FeatureFlags {
    /// Apply strand bias filtering to ALL variant sites (not just NOISY_VAR)
    pub strand_bias_all: bool,
    /// Use fuzzy matching when exact star allele lookup fails (on by default)
    pub fuzzy_match: bool,
    /// Use physical phasing to disambiguate multiple-match diplotypes (on by default)
    pub phase_disambiguate: bool,
    /// Use read-pair (mate-pair) phasing for longer-range disambiguation
    pub phase_readpair: bool,
    /// Use paralog ratio changepoint detection for hybrid identification
    pub changepoint_hybrid: bool,
    /// Diagnostic, log-only: report *5/*5 hemizygosity; never changes the call
    pub het_check: bool,
    /// Flag calls as uncertain when spacer CN is inconsistent with CNV group
    pub spacer_cn_check: bool,
    /// Run post-hoc consistency checks (conversion map, mismatch rate, allele balance)
    pub consistency_check: bool,
    /// Use HMM-based CNV segmentation as fallback when consensus fails
    pub hmm_cnv: bool,
    /// Detect soft-clip clusters as structural breakpoint evidence
    pub clip_evidence: bool,
    /// Compute CYP2D7 sub-region depth profile for hybrid confirmation
    pub d7_depth: bool,
    /// Use k-mer-based paralog ratio validation
    pub kmer_validation: bool,
    /// Add `Candidate_ranking` to the JSON (output only; uncalibrated)
    pub candidate_ranking: bool,
    /// Add an `Evidence` block to the JSON: measured against predicted per zone (output only)
    pub evidence_table: bool,
    /// Replace Filter PASS with `Upstream_zone_misfit` when the judged upstream zone does not fit
    pub zone_filter: bool,
    /// Add a `Diplotype_list` block to the JSON: every diplotype that still fits the read counts (output only)
    pub diplotype_list: bool,
    /// Add `Data_filter` and `Genotype_filter` to the JSON (output only)
    pub split_filter: bool,
}
