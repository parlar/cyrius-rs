//! Post-hoc consistency checks on star allele calls.
//!
//! These checks validate the final call against independent evidence:
//! 1. Gene conversion map: spatial D6/D7 pattern should match CNV group
//! 2. Allele mismatch rate: called allele's defining variants should be observed
//! 3. Allele balance: het variant VAFs should match expected for the CN

use crate::depth_calling::snp_count::CrossingStats;
use crate::types::StarCombinations;

/// Results of all consistency checks.
#[derive(Debug, Clone)]
pub struct ConsistencyResult {
    /// Gene conversion map: chimeric pattern in a non-hybrid, or uniform in a hybrid
    pub conversion_map_flag: Option<String>,
    /// Fraction of called allele defining variants that contradict observations
    pub mismatch_rate: Option<f64>,
    pub mismatch_flag: Option<String>,
    /// Mean VAF deviation from expected at defining variant positions
    pub balance_deviation: Option<f64>,
    pub balance_flag: Option<String>,
    /// Read-pair crossing fraction inconsistency
    pub crossing_flag: Option<String>,
}

impl ConsistencyResult {
    /// Every label that fired, in the order of the checks. The first one replaces a `Filter` that may be replaced.
    pub fn flags(&self) -> Vec<String> {
        [&self.crossing_flag, &self.conversion_map_flag, &self.mismatch_flag, &self.balance_flag]
            .into_iter()
            .flatten()
            .cloned()
            .collect()
    }
}

// --- Spacer copy number ---

/// `total_cn - spacer_cn` of each CNV group; `None` for the groups the check skips (plain star68, star13 shapes).
fn expected_spacer_difference(cnvtag: &str) -> Option<u32> {
    match cnvtag {
        "cn2" => Some(2),
        "cn3" => Some(3),
        "cn4" => Some(4),
        "cn5" => Some(5),
        "cn6" => Some(6),
        "star5" => Some(1),
        "star5_star5" => Some(0),
        "exon9hyb" | "exon9hyb_exon9hyb"
        | "exon9hyb_exon9hyb_exon9hyb"
        | "exon9hyb_exon9hyb_exon9hyb_exon9hyb" => Some(2),
        "exon9hyb_star5" => Some(1),
        "dup_exon9hyb" | "dup_star68" => Some(3),
        "exon9hyb_star68" => Some(2),
        "star68_star68" | "star68_star68_star68"
        | "star68_star68_star68_star68" => Some(2),
        _ => None,
    }
}

/// The expected and the observed `total_cn - spacer_cn` when they differ. `None` when they agree, when there is
/// no spacer copy number, and for a CNV group that the check skips.
pub fn spacer_misfit(cnvtag: &str, total_cn: u32, spacer_cn: Option<u32>) -> Option<(u32, u32)> {
    let expected = expected_spacer_difference(cnvtag)?;
    let observed = total_cn.saturating_sub(spacer_cn?);
    (observed != expected).then_some((expected, observed))
}

// --- Gene Conversion Map ---

const WINDOW_SIZE: usize = 5;
const MIN_DEPTH: usize = 10;
const D6_THRESHOLD: f64 = 0.35;
const D7_THRESHOLD: f64 = 0.15;
const MIN_WINDOWS_FOR_CALL: usize = 3;

/// Check if the spatial D6/D7 pattern across the gene matches the CNV group.
pub fn check_conversion_map(
    snp_d6: &[usize],
    snp_d7: &[usize],
    cnvtag: &str,
    quiet: bool,
) -> Option<String> {
    let n = snp_d6.len().min(snp_d7.len());
    if n < WINDOW_SIZE {
        return None;
    }

    // Compute per-position ratios
    let ratios: Vec<Option<f64>> = (0..n)
        .map(|i| {
            let total = snp_d6[i] + snp_d7[i];
            if total >= MIN_DEPTH {
                Some(snp_d6[i] as f64 / total as f64)
            } else {
                None
            }
        })
        .collect();

    // Sliding window classification
    let mut d6_windows = 0usize;
    let mut d7_windows = 0usize;
    let mut total_windows = 0usize;

    for start in 0..=n.saturating_sub(WINDOW_SIZE) {
        let window = &ratios[start..start + WINDOW_SIZE];
        let valid: Vec<f64> = window.iter().filter_map(|&r| r).collect();
        if valid.len() < 3 {
            continue;
        }
        total_windows += 1;
        let mean = valid.iter().sum::<f64>() / valid.len() as f64;
        if mean > D6_THRESHOLD {
            d6_windows += 1;
        } else if mean < D7_THRESHOLD {
            d7_windows += 1;
        }
    }

    if total_windows < MIN_WINDOWS_FOR_CALL {
        return None;
    }

    let is_chimeric = d6_windows >= MIN_WINDOWS_FOR_CALL && d7_windows >= MIN_WINDOWS_FOR_CALL;

    if cnvtag == "cn2" && is_chimeric {
        if !quiet {
            log::info!(
                "conversion_map: chimeric pattern in cn2 (D6={}, D7={}, total={})",
                d6_windows, d7_windows, total_windows,
            );
        }
        return Some("Conversion_map_chimeric_in_cn2".to_string());
    }

    // Note: "uniform in hybrid" check disabled — with pileup-based ratios (not k-mer),
    // normal D6 copies keep the ratio above D7_THRESHOLD even in hybrid samples.
    // The changepoint module handles hybrid detection better for this data.

    None
}

// --- Allele Mismatch Rate ---

const MISMATCH_VAF_LOW: f64 = 0.05;
const MISMATCH_RATE_THRESHOLD: f64 = 0.50;

/// Check if called star alleles' defining variants match observations.
/// Returns (mismatch_rate, flag) if the called allele has contradictions.
pub fn check_allele_mismatch(
    genotype: &str,
    var_alt: &[usize],
    var_ref: &[usize],
    var_list: &[String],
    star_combinations: &StarCombinations,
    quiet: bool,
) -> (Option<f64>, Option<String>) {
    // Parse alleles from genotype like "*1/*2" or "*36+*10/*41"
    let alleles = parse_alleles(genotype);
    if alleles.is_empty() {
        return (None, None);
    }

    let mut n_checked = 0usize;
    let mut n_contradictions = 0usize;

    for allele in &alleles {
        // Look up defining variants for this allele
        let variant_key = match star_combinations.dstar.get(allele.as_str()) {
            Some(k) => k,
            None => continue,
        };

        // variant_key is like "g.42128945C>T_g.42129033G>A" or "NA" for *1
        if variant_key == "NA" {
            continue;
        }

        let defining_vars: Vec<&str> = variant_key.split('_').collect();

        for dvar in &defining_vars {
            // Find this variant in var_list
            if let Some(idx) = var_list.iter().position(|v| v == dvar) {
                if idx < var_alt.len() && idx < var_ref.len() {
                    let alt = var_alt[idx];
                    let ref_count = var_ref[idx];
                    let total = alt + ref_count;
                    if total < 5 {
                        continue; // insufficient depth
                    }
                    n_checked += 1;
                    let vaf = alt as f64 / total as f64;
                    // Allele expects this variant to be present
                    if vaf < MISMATCH_VAF_LOW {
                        n_contradictions += 1;
                    }
                }
            }
        }
    }

    if n_checked == 0 {
        return (None, None);
    }

    let rate = n_contradictions as f64 / n_checked as f64;

    if rate > MISMATCH_RATE_THRESHOLD {
        if !quiet {
            log::info!(
                "allele_mismatch: {}/{} defining variants contradicted (rate={:.2}) for genotype '{}'",
                n_contradictions, n_checked, rate, genotype,
            );
        }
        (
            Some(rate),
            Some(format!("Allele_mismatch_rate_{:.0}pct", rate * 100.0)),
        )
    } else {
        (Some(rate), None)
    }
}

/// Parse individual star allele names from a diplotype string.
/// "*1/*36+*10" → ["*1", "*36", "*10"]
/// "*2x2/*41" → ["*2", "*41"]
fn parse_alleles(genotype: &str) -> Vec<String> {
    let mut alleles = Vec::new();
    // Split on '/' for haplotypes, then '+' for tandems
    for hap in genotype.split('/') {
        for tandem_part in hap.split('+') {
            // Strip duplication markers like "x2", "x3"
            let base = if let Some(pos) = tandem_part.find('x') {
                let suffix = &tandem_part[pos + 1..];
                if !suffix.is_empty() && suffix.chars().all(|c| c.is_ascii_digit()) {
                    &tandem_part[..pos]
                } else {
                    tandem_part
                }
            } else {
                tandem_part
            };
            let trimmed = base.trim();
            if !trimmed.is_empty() {
                alleles.push(trimmed.to_string());
            }
        }
    }
    alleles
}

// --- Allele Balance ---

const BALANCE_MIN_DEPTH: usize = 10;
const BALANCE_DEVIATION_THRESHOLD: f64 = 0.30;

/// Check VAF balance at defining variant positions for cn2 samples.
/// For cn2 het sites, expected VAF ~0.5. Returns mean absolute deviation.
#[allow(clippy::too_many_arguments)] // `quiet` is the eighth
pub fn check_allele_balance(
    genotype: &str,
    var_alt: &[usize],
    var_ref: &[usize],
    var_list: &[String],
    star_combinations: &StarCombinations,
    cnvtag: &str,
    total_cn: u32,
    quiet: bool,
) -> (Option<f64>, Option<String>) {
    // Only meaningful for cn2 (diploid, no structural variants)
    if cnvtag != "cn2" || total_cn != 4 {
        return (None, None);
    }

    // Collect defining variants per haplotype to identify het vs hom sites
    let haplotypes: Vec<&str> = genotype.split('/').collect();
    let mut hap_variants: Vec<std::collections::HashSet<String>> = Vec::new();
    for hap in &haplotypes {
        let mut vars = std::collections::HashSet::new();
        for tandem_part in hap.split('+') {
            let allele_name = if let Some(pos) = tandem_part.find('x') {
                let suffix = &tandem_part[pos + 1..];
                if !suffix.is_empty() && suffix.chars().all(|c| c.is_ascii_digit()) {
                    tandem_part[..pos].trim()
                } else {
                    tandem_part.trim()
                }
            } else {
                tandem_part.trim()
            };
            if let Some(variant_key) = star_combinations.dstar.get(allele_name) {
                if variant_key != "NA" {
                    for v in variant_key.split('_') {
                        vars.insert(v.to_string());
                    }
                }
            }
        }
        hap_variants.push(vars);
    }

    // Only check variants that are het (present in exactly one haplotype)
    let het_variants: std::collections::HashSet<String> = if hap_variants.len() == 2 {
        let only_hap0 = hap_variants[0].difference(&hap_variants[1]).cloned();
        let only_hap1 = hap_variants[1].difference(&hap_variants[0]).cloned();
        only_hap0.chain(only_hap1).collect()
    } else {
        // Can't determine het/hom with non-diploid haplotypes
        return (None, None);
    };

    // For each het defining variant, compute VAF and deviation from 0.5
    let mut deviations = Vec::new();
    let expected_vaf = 0.5;

    for dvar in &het_variants {
        if let Some(idx) = var_list.iter().position(|v| v == dvar) {
            if idx < var_alt.len() && idx < var_ref.len() {
                let alt = var_alt[idx];
                let ref_count = var_ref[idx];
                let total = alt + ref_count;
                if total < BALANCE_MIN_DEPTH {
                    continue;
                }
                let vaf = alt as f64 / total as f64;
                // Only check het sites (VAF between 0.05 and 0.95)
                if vaf > 0.05 && vaf < 0.95 {
                    deviations.push((vaf - expected_vaf).abs());
                }
            }
        }
    }

    if deviations.len() < 2 {
        return (None, None);
    }

    let mean_dev = deviations.iter().sum::<f64>() / deviations.len() as f64;

    if mean_dev > BALANCE_DEVIATION_THRESHOLD {
        if !quiet {
            log::info!(
                "allele_balance: mean VAF deviation={:.3} ({} sites) for genotype '{}' — \
                 expected ~0.5 for cn2",
                mean_dev, deviations.len(), genotype,
            );
        }
        (
            Some(mean_dev),
            Some(format!("Allele_balance_deviation_{:.0}pct", mean_dev * 100.0)),
        )
    } else {
        (Some(mean_dev), None)
    }
}

// --- Read-Pair Crossing Fraction ---

// Expected crossing fractions from pdx_caller calibration.py defaults were
// ~0.02 (normal) / ~0.10 (hybrid), but in practice crossing is uninformative
// here (see check_crossing_fraction docs), so only the min-reads gate remains.
const CROSSING_MIN_READS: usize = 50;

/// Check if read-pair crossing fraction is consistent with CNV group.
/// Note: With pileup-based paralog classification at sparse diagnostic SNP positions,
/// crossing fraction is ~0.001-0.005 for ALL samples (normal and hybrid alike).
/// This check is therefore informational only — it logs the data but does not flag.
/// Effective crossing detection requires dense k-mer classification (as in pdx_caller).
pub fn check_crossing_fraction(
    crossing: &CrossingStats,
    cnvtag: &str,
    quiet: bool,
) -> Option<String> {
    let total = crossing.n_consistent + crossing.n_crossing;
    if total >= CROSSING_MIN_READS && !quiet {
        log::info!(
            "crossing_fraction: {:.4} ({}/{}) for CNV group '{}'",
            crossing.crossing_fraction, crossing.n_crossing, total, cnvtag,
        );
    }
    // Informational only — pileup-based crossing does not distinguish hybrids from normals
    None
}

/// Run all consistency checks and return combined result. With `quiet` the checks write no log line: that is for
/// `--split-filter`, which also runs them on calls whose `Filter` they cannot replace.
pub fn run_consistency_checks(
    snp_d6: &[usize],
    snp_d7: &[usize],
    var_alt: &[usize],
    var_ref: &[usize],
    var_list: &[String],
    cnvtag: &str,
    total_cn: u32,
    genotype: Option<&str>,
    star_combinations: &StarCombinations,
    crossing: &CrossingStats,
    quiet: bool,
) -> ConsistencyResult {
    let conversion_map_flag = check_conversion_map(snp_d6, snp_d7, cnvtag, quiet);

    let (mismatch_rate, mismatch_flag) = if let Some(geno) = genotype {
        check_allele_mismatch(geno, var_alt, var_ref, var_list, star_combinations, quiet)
    } else {
        (None, None)
    };

    let (balance_deviation, balance_flag) = if let Some(geno) = genotype {
        check_allele_balance(geno, var_alt, var_ref, var_list, star_combinations, cnvtag, total_cn, quiet)
    } else {
        (None, None)
    };

    let crossing_flag = check_crossing_fraction(crossing, cnvtag, quiet);

    ConsistencyResult {
        conversion_map_flag,
        mismatch_rate,
        mismatch_flag,
        balance_deviation,
        balance_flag,
        crossing_flag,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// By hand, from the table in the README: the CNV group fixes `total_cn - spacer_cn`.
    #[test]
    fn a_spacer_copy_number_that_does_not_fit_the_cnv_group_is_a_misfit() {
        assert_eq!(spacer_misfit("cn2", 4, Some(2)), None);
        assert_eq!(spacer_misfit("cn2", 4, Some(1)), Some((2, 3)));
        assert_eq!(spacer_misfit("cn3", 5, Some(3)), Some((3, 2)));
        assert_eq!(spacer_misfit("star5_star5", 2, Some(2)), None);
        assert_eq!(spacer_misfit("star5_star5", 2, Some(3)), None, "the difference stops at 0");
        assert_eq!(spacer_misfit("exon9hyb", 5, Some(2)), Some((2, 3)));
        assert_eq!(spacer_misfit("cn2", 4, None), None, "no spacer copy number");
        // Every group that the check knows: its own difference fits, one copy more does not.
        for (group, difference) in [
            ("cn2", 2), ("cn3", 3), ("cn4", 4), ("cn5", 5), ("cn6", 6), ("star5", 1), ("star5_star5", 0),
            ("exon9hyb", 2), ("exon9hyb_exon9hyb", 2), ("exon9hyb_exon9hyb_exon9hyb", 2),
            ("exon9hyb_exon9hyb_exon9hyb_exon9hyb", 2), ("exon9hyb_star5", 1), ("dup_exon9hyb", 3), ("dup_star68", 3),
            ("exon9hyb_star68", 2), ("star68_star68", 2), ("star68_star68_star68", 2), ("star68_star68_star68_star68", 2),
        ] {
            assert_eq!(spacer_misfit(group, difference + 2, Some(2)), None, "{group}");
            assert_eq!(spacer_misfit(group, difference + 3, Some(2)), Some((difference, difference + 1)), "{group}");
        }
        for skipped in ["star68", "star13", "star13intron1", "star5_star68", "dup_star13"] {
            assert_eq!(spacer_misfit(skipped, 4, Some(9)), None, "{skipped} is skipped");
        }
    }

    #[test]
    fn every_failed_check_is_listed_in_the_order_of_the_checks() {
        let label = |text: &str| Some(text.to_string());
        let mut result = ConsistencyResult {
            conversion_map_flag: label("Conversion_map_chimeric_in_cn2"),
            mismatch_rate: Some(0.6),
            mismatch_flag: label("Allele_mismatch_rate_60pct"),
            balance_deviation: Some(0.35),
            balance_flag: label("Allele_balance_deviation_35pct"),
            crossing_flag: None,
        };
        assert_eq!(
            result.flags(),
            ["Conversion_map_chimeric_in_cn2", "Allele_mismatch_rate_60pct", "Allele_balance_deviation_35pct"]
        );
        result.conversion_map_flag = None;
        assert_eq!(result.flags(), ["Allele_mismatch_rate_60pct", "Allele_balance_deviation_35pct"]);
        // No check sets the crossing flag today. If one does, it comes first.
        result.crossing_flag = label("Crossing");
        assert_eq!(result.flags(), ["Crossing", "Allele_mismatch_rate_60pct", "Allele_balance_deviation_35pct"]);
    }

    /// Keeps the log lines of its own thread, so that tests running beside this one do not mix in.
    struct LogOfThisThread;

    thread_local! {
        static LINES: std::cell::RefCell<Vec<String>> = const { std::cell::RefCell::new(Vec::new()) };
    }

    impl log::Log for LogOfThisThread {
        fn enabled(&self, _: &log::Metadata) -> bool {
            true
        }
        fn log(&self, line: &log::Record) {
            LINES.with(|lines| lines.borrow_mut().push(line.args().to_string()));
        }
        fn flush(&self) {}
    }

    /// All four checks have something to say: each writes one line, and with `quiet` none does. The answer is the same.
    #[test]
    fn with_quiet_no_check_writes_a_log_line() {
        log::set_logger(&LogOfThisThread).expect("no other test of the library sets a logger");
        log::set_max_level(log::LevelFilter::Info);
        // By hand: CYP2D6 has half of the reads at the first ten sites and none at the last ten.
        let (snp_d6, snp_d7) = ([[20usize; 10], [0; 10]].concat(), [[20usize; 10], [40; 10]].concat());
        // Three of the five variants of the allele have no read (60 %); the other two have 17 of 20 (0.85 - 0.5).
        let var_list: Vec<String> = ["g.A", "g.B", "g.C", "g.D", "g.E"].map(String::from).to_vec();
        let (var_alt, var_ref) = ([0usize, 0, 0, 17, 17], [20usize, 20, 20, 3, 3]);
        let star = StarCombinations {
            dhap: Default::default(), dhap2: Default::default(), dhap3: Default::default(),
            dhap3pair: Default::default(), dhap4pair: Default::default(), dhap5pair: Default::default(),
            dhap6pair: Default::default(), dhap_exon9_x2: Default::default(), dhap_exon9_x3: Default::default(),
            dhap_exon9_x4: Default::default(), dhap_dup_exon9: Default::default(),
            dstar: [("*1", "NA"), ("*X", "g.A_g.B_g.C_g.D_g.E")].map(|(a, v)| (a.to_string(), v.to_string())).into(),
        };
        let crossing = CrossingStats { n_consistent: 99, n_crossing: 1, crossing_fraction: 0.01 };
        let run = |quiet: bool| {
            let result = run_consistency_checks(
                &snp_d6, &snp_d7, &var_alt, &var_ref, &var_list, "cn2", 4, Some("*1/*X"), &star, &crossing, quiet,
            );
            (result.flags(), LINES.with(|lines| lines.take()))
        };
        let (flags, lines) = run(false);
        assert_eq!(
            flags,
            ["Conversion_map_chimeric_in_cn2", "Allele_mismatch_rate_60pct", "Allele_balance_deviation_35pct"]
        );
        let starts: Vec<&str> = lines.iter().map(|line| line.split(':').next().unwrap()).collect();
        assert_eq!(starts, ["conversion_map", "allele_mismatch", "allele_balance", "crossing_fraction"]);
        assert_eq!(run(true), (flags, vec![]));
    }
}
