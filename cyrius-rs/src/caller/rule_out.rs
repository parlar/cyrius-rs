//! Rule out: remove every candidate genotype the read counts cannot come from, and say how many are left.
//! The agreed rule of `docs/design/2026-11-18-reads-to-genotype-fundamentals.md` ("Rival B"), in its crudest
//! form. Plan: `docs/superpowers/plans/2026-11-24-rule-out-in-caller.md`.
//!
//! Output only, and exploratory: lost reads are not in the model, so the verdict is not a PASS. Nothing in
//! this module changes the call or the Filter.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use indexmap::IndexMap;
use statrs::function::gamma::ln_gamma;

use crate::caller::candidate_ranking::{allele_defs, copies_of, copy_multiset, dosage_into, ReadSite};
use crate::caller::count_model::SiteClass;
use crate::caller::evidence::{plain_call, CallView};
use crate::phenotype::sort_diplotypes;

/// Misread letters: count-model fit on 169 two-copy samples (design page, section 5).
pub const EPS: f64 = 0.0004;
/// Extra spread between reads: the same fit.
pub const RHO: f64 = 0.023;
/// Mixed-in DNA: the input policy's upper bound. The band allows anything from 0 to this.
pub const MIX: f64 = 0.03;
/// The tolerated wrong-PASS rate (the owner, 2026-11-18), shared over the 159 panel entries.
pub const LEVEL: f64 = 0.01 / 159.0;
/// Written into every block.
pub const NOTE: &str = "exploratory; lost reads are not in the model; this is not a PASS";
/// Table tokens whose counts come from a separate routine. They are outside the tested panel.
pub const OUTSIDE_PANEL: [&str; 3] = ["g.42126938C>T", "g.42127526C>T", "g.42127556T>C"];
/// The table token that has no counts at all.
pub const NO_COUNTS: [&str; 1] = ["exon9gc"];

/// The four numbers of the count model. The caller always uses `Model::AGREED`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Model {
    pub eps: f64,
    pub rho: f64,
    pub mix: f64,
    pub level: f64,
}

impl Model {
    pub const AGREED: Model = Model { eps: EPS, rho: RHO, mix: MIX, level: LEVEL };
}

/// Alt-read share a candidate (k of n copies carry) allows, with mixed-in DNA anywhere in 0..mix.
pub fn band(m: &Model, k: u32, n: u32) -> (f64, f64) {
    let f = k as f64 / n as f64;
    let p0 = f * (1.0 - m.eps) + (1.0 - f) * m.eps;
    ((1.0 - m.mix) * p0, (1.0 - m.mix) * p0 + m.mix)
}

/// Two-sided tail probability of `alt` among `alt + ref_` reads under the candidate's most favourable
/// share: the page's `fit`. Beta-binomial, written by hand; both tails are summed directly.
pub fn tail(m: &Model, alt: u32, ref_: u32, k: u32, n: u32) -> f64 {
    let total = alt + ref_;
    let (lo, hi) = band(m, k, n);
    let p = (alt as f64 / total as f64).clamp(lo, hi).clamp(1e-9, 1.0 - 1e-9);
    let s = (1.0 - m.rho) / m.rho;
    let (a, b) = (p * s, (1.0 - p) * s);
    let ln_beta = |x: f64, y: f64| ln_gamma(x) + ln_gamma(y) - ln_gamma(x + y);
    let (t, base) = (total as f64, ln_beta(a, b));
    let pmf = |x: u32| {
        let x = x as f64;
        (ln_gamma(t + 1.0) - ln_gamma(x + 1.0) - ln_gamma(t - x + 1.0) + ln_beta(x + a, t - x + b) - base).exp()
    };
    let lower: f64 = (0..=alt).map(pmf).sum();
    let upper: f64 = (alt..=total).map(pmf).sum();
    (2.0 * lower.min(upper)).min(1.0)
}

/// The entries of the two site files, in file order: (name, position, homology). 140 + 19 = 159.
/// No entry is left out. The position is read from the name, as the dosage rule does.
pub fn panel(target: &str, homology: &str) -> Vec<(String, i64, bool)> {
    let mut out = Vec::new();
    for (content, homo) in [(target, false), (homology, true)] {
        for line in content.lines() {
            if line.starts_with('#') || line.trim().is_empty() {
                continue;
            }
            let f: Vec<&str> = line.split_whitespace().collect();
            if f.len() < 7 {
                continue;
            }
            let pos: i64 = f[6].get(2..10).and_then(|p| p.parse().ok()).unwrap_or(0);
            out.push((f[6].to_string(), pos, homo));
        }
    }
    out
}

/// `alt,ref` or `alt(fw:rv),ref` -> (alt, ref). Raw counts: no strand rule, no masking.
pub fn parse_count(s: &str) -> Option<(u32, u32)> {
    static COUNT: std::sync::OnceLock<regex::Regex> = std::sync::OnceLock::new();
    let re = COUNT.get_or_init(|| regex::Regex::new(r"^(\d+)(?:\((\d+):(\d+)\))?,(\d+)$").unwrap());
    let c = re.captures(s)?;
    Some((c.get(1)?.as_str().parse().ok()?, c.get(4)?.as_str().parse().ok()?))
}

/// The conditions a call fails for being judged; empty when it is in scope. A plain call (the caller's own
/// `plain_call`) with no exon-9 hybrid copy called.
pub fn scope(view: &CallView, variants_called: Option<&[String]>) -> Vec<String> {
    let mut bad: Vec<String> = match plain_call(view) {
        Ok(()) => Vec::new(),
        Err(v) => v.into_iter().map(str::to_string).collect(),
    };
    match variants_called {
        None => bad.push("variants_called_missing".to_string()),
        Some(v) if v.iter().any(|t| t == "exon9gc") => bad.push("exon9gc_called".to_string()),
        Some(_) => {}
    }
    bad
}

pub fn not_judged(reasons: Vec<String>) -> serde_json::Value {
    serde_json::json!({"Status": "not_judged", "Note": NOTE, "Reason": reasons})
}

/// One candidate's worst site: (smallest tail, site index). `None` when no site is judged.
type Worst = Option<(f64, usize)>;

fn genotype_name(multiset: &[String]) -> String {
    let joined = multiset.join("/");
    let sorted = sort_diplotypes(&joined);
    if sorted.is_empty() {
        joined
    } else {
        sorted
    }
}

/// The block for a call that is in scope. `raw_count` is the call's `Variant_raw_count`; `dstar` is the
/// star table (allele -> letters); `call` is the call's `Genotype`.
pub fn judge(
    m: &Model,
    raw_count: &IndexMap<String, String>,
    dstar: &HashMap<String, String>,
    call: Option<&str>,
) -> serde_json::Value {
    // Sites: the 159 panel entries with their raw counts.
    let mut sites: Vec<ReadSite> = Vec::new();
    for (name, pos, homology) in panel(crate::data::TARGET_VARIANT, crate::data::TARGET_VARIANT_HOMO) {
        let Some((alt, ref_)) = raw_count.get(&name).and_then(|s| parse_count(s)) else {
            return not_judged(vec![format!("counts_unreadable: {name}")]);
        };
        // `class` is not read by this rule; `ReadSite` needs one.
        sites.push(ReadSite { name, pos, class: SiteClass::Snp, homology, alt, ref_, mask: None });
    }
    let judged: Vec<usize> = (0..sites.len()).filter(|&i| sites[i].alt + sites[i].ref_ > 0).collect();

    // Candidates: every pair of star-table rows without the exon-9 hybrid mark.
    let defs = allele_defs(dstar, &sites);
    let mut alleles: Vec<&String> = defs.iter().filter(|(_, d)| !d.gc).map(|(a, _)| a).collect();
    alleles.sort();

    // tails[i][k]: a two-copy candidate has n = 2 at a target site and n = 4 at a homology site.
    let tails: Vec<[f64; 3]> = sites
        .iter()
        .map(|s| {
            let n = if s.homology { 4 } else { 2 };
            let mut t = [1.0; 3];
            if s.alt + s.ref_ > 0 {
                for (k, slot) in t.iter_mut().enumerate() {
                    *slot = tail(m, s.alt, s.ref_, k as u32, n);
                }
            }
            t
        })
        .collect();

    // Per genotype (its two main alleles): the candidate that comes closest, and whether any candidate is left.
    struct Best {
        worst: Worst,
        raw: String,
        left: bool,
    }
    let mut genotypes: BTreeMap<Vec<String>, Best> = BTreeMap::new();
    let mut left_dosage: BTreeSet<Vec<u8>> = BTreeSet::new();
    let (mut n_candidates, mut n_left) = (0usize, 0usize);
    let mut buf = vec![(0u8, 0u8); sites.len()];
    for (i, a) in alleles.iter().enumerate() {
        for b in &alleles[i..] {
            let raw = format!("{a}_{b}");
            let Some(copies) = copies_of(&raw, &defs) else { continue };
            n_candidates += 1;
            dosage_into(&copies, &sites, &mut buf);
            let worst: Worst = judged
                .iter()
                .map(|&s| (tails[s][buf[s].0 as usize], s))
                .min_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
            let left = worst.is_none_or(|(t, _)| t >= m.level);
            if left {
                n_left += 1;
                left_dosage.insert(judged.iter().map(|&s| buf[s].0).collect());
            }
            let closer = |old: &Best| match (worst, old.worst) {
                (Some((t, _)), Some((o, _))) => t > o,
                _ => false,
            };
            let key = copy_multiset(&raw);
            match genotypes.get_mut(&key) {
                Some(best) => {
                    if closer(best) {
                        best.worst = worst;
                        best.raw = raw;
                    }
                    best.left |= left;
                }
                None => {
                    genotypes.insert(key, Best { worst, raw, left });
                }
            }
        }
    }

    let site_json = |best: &Best| -> serde_json::Value {
        match best.worst {
            None => serde_json::Value::Null,
            Some((t, s)) => {
                let copies = copies_of(&best.raw, &defs).expect("a scored candidate has its alleles");
                let mut d = vec![(0u8, 0u8); sites.len()];
                dosage_into(&copies, &sites, &mut d);
                serde_json::json!({"Site": sites[s].name, "Alt": sites[s].alt, "Ref": sites[s].ref_,
                    "Copies": [d[s].0, d[s].1], "Tail": t, "Candidate": best.raw})
            }
        }
    };

    let mut left: Vec<String> = genotypes.iter().filter(|(_, b)| b.left).map(|(k, _)| genotype_name(k)).collect();
    left.sort();
    let status = match left.len() {
        0 => "none_left",
        1 => "one_left",
        _ => "several_left",
    };

    let call_json: Vec<serde_json::Value> = call
        .unwrap_or("")
        .split(';')
        .map(str::trim)
        .filter(|g| !g.is_empty())
        .map(|g| match genotypes.get(&copy_multiset(g)) {
            Some(best) => serde_json::json!({"Genotype": g, "Is_candidate": true, "Left": best.left,
                "Weakest_site": site_json(best)}),
            None => serde_json::json!({"Genotype": g, "Is_candidate": false, "Left": false,
                "Weakest_site": serde_json::Value::Null}),
        })
        .collect();

    let mut block = serde_json::json!({
        "Status": status,
        "Note": NOTE,
        "Level": m.level,
        "Candidates": n_candidates,
        "Candidates_left": n_left,
        "Left": left,
        "Call": call_json,
    });
    let obj = block.as_object_mut().expect("the block is a JSON object");
    if status == "several_left" {
        // Sites where the candidates left do not all have the same number of carrying copies.
        let differing: Vec<serde_json::Value> = judged
            .iter()
            .enumerate()
            .filter_map(|(j, &s)| {
                let ks: BTreeSet<u8> = left_dosage.iter().map(|d| d[j]).collect();
                (ks.len() > 1).then(|| {
                    serde_json::json!({"Site": sites[s].name, "Alt": sites[s].alt, "Ref": sites[s].ref_,
                        "Copies_carrying": ks, "Copies": if sites[s].homology { 4 } else { 2 }})
                })
            })
            .collect();
        obj.insert("Left_same_at_every_site".to_string(), serde_json::json!(differing.is_empty()));
        obj.insert("Differing_sites".to_string(), serde_json::json!(differing));
    }
    if status == "none_left" {
        let closest = genotypes
            .iter()
            .filter_map(|(k, b)| b.worst.map(|(t, _)| (t, k, b)))
            .max_by(|x, y| x.0.total_cmp(&y.0).then(y.1.cmp(x.1)));
        if let Some((_, k, b)) = closest {
            let mut c = site_json(b);
            c.as_object_mut().expect("a site record").insert("Genotype".to_string(), serde_json::json!(genotype_name(k)));
            obj.insert("Closest".to_string(), c);
        }
    }
    obj.insert("Sites_judged".to_string(), serde_json::json!(judged.len()));
    let no_reads: Vec<&str> = sites.iter().filter(|s| s.alt + s.ref_ == 0).map(|s| s.name.as_str()).collect();
    obj.insert("Sites_no_reads".to_string(), serde_json::json!(no_reads));
    let outside: serde_json::Map<String, serde_json::Value> = OUTSIDE_PANEL
        .iter()
        .map(|t| (t.to_string(), raw_count.get(*t).map_or(serde_json::Value::Null, |c| serde_json::json!(c))))
        .collect();
    obj.insert("Outside_panel".to_string(), serde_json::Value::Object(outside));
    obj.insert("No_counts".to_string(), serde_json::json!(NO_COUNTS));
    block
}

/// The `Rule_out` value for one finished call.
pub fn rule_out(
    view: &CallView,
    variants_called: Option<&[String]>,
    raw_count: Option<&IndexMap<String, String>>,
    dstar: &HashMap<String, String>,
) -> serde_json::Value {
    let mut bad = scope(view, variants_called);
    if raw_count.is_none() {
        bad.push("no_counts".to_string());
    }
    match raw_count {
        Some(rc) if bad.is_empty() => judge(&Model::AGREED, rc, dstar, view.genotype),
        _ => not_judged(bad),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::caller::construct_star_table::get_hap_table;

    const A: Model = Model::AGREED;

    fn dstar() -> HashMap<String, String> {
        get_hap_table(crate::data::STAR_TABLE, &[]).dstar
    }

    fn plain_view(genotype: &'static str) -> CallView<'static> {
        CallView {
            total_cn: Some(4),
            cnv_group: Some("cn2"),
            spacer_cn: Some(2),
            cnv_consensus: Some("2,2,2,2,2"),
            exon9_cn: Some(2),
            genotype: Some(genotype),
            total_cn_raw: Some(4.0),
        }
    }

    /// Counts at the exact share of one candidate, `depth` reads at every panel entry.
    fn exact_counts(raw: &str, depth: u32) -> IndexMap<String, String> {
        let d = dstar();
        let sites: Vec<ReadSite> = panel(crate::data::TARGET_VARIANT, crate::data::TARGET_VARIANT_HOMO)
            .into_iter()
            .map(|(name, pos, homology)| ReadSite { name, pos, class: SiteClass::Snp, homology, alt: 0, ref_: 0, mask: None })
            .collect();
        let defs = allele_defs(&d, &sites);
        let mut dose = vec![(0u8, 0u8); sites.len()];
        dosage_into(&copies_of(raw, &defs).unwrap(), &sites, &mut dose);
        sites
            .iter()
            .zip(&dose)
            .map(|(s, &(k, n))| {
                let alt = depth * k as u32 / n as u32;
                (s.name.clone(), format!("{},{}", alt, depth - alt))
            })
            .collect()
    }

    fn left_of(block: &serde_json::Value) -> Vec<String> {
        block["Left"].as_array().unwrap().iter().map(|v| v.as_str().unwrap().to_string()).collect()
    }

    /// Reference values printed by `docs/design/2026-11-18-tiny-cases.py` (`fit(alt, ref, k, n)[0]`) on
    /// 2026-11-25, before this file was written. scipy takes the upper tail as 1 minus the lower, so its
    /// value for `40 alt / 0 ref` at "0 of 2" is 0.0; the absolute tolerance covers that.
    #[test]
    fn tail_matches_the_page() {
        let cases: [(u32, u32, u32, u32, f64); 34] = [
            (0, 40, 0, 2, 1.0),
            (20, 20, 1, 2, 1.0),
            (40, 0, 2, 2, 1.0),
            (14, 26, 0, 2, 4.9668713911987794e-05),
            (21, 79, 0, 2, 0.0013929540246184757),
            (7, 7, 0, 2, 6.133255012508165e-05),
            (7, 8, 0, 2, 0.00010023694196115152),
            (168, 32, 1, 2, 1.8819448051043963e-05),
            (168, 32, 2, 2, 0.005940097018007707),
            (21, 4, 1, 2, 0.01065576517610145),
            (21, 4, 2, 2, 0.05412812927532979),
            (38, 20, 2, 4, 0.18950737895785008),
            (38, 20, 3, 4, 0.46391007369384535),
            (38, 20, 4, 4, 1.7423615810911656e-05),
            (6, 49, 0, 2, 0.09758001475483002),
            (6, 49, 1, 2, 5.759962530815767e-05),
            (12, 55, 0, 2, 0.007618349236606647),
            (12, 55, 1, 2, 0.001072529583248649),
            (10, 50, 1, 4, 0.4447780134388743),
            (3, 40, 0, 4, 0.3607189848387147),
            (0, 60, 1, 4, 9.124004883830424e-05),
            (30, 30, 2, 4, 1.0),
            (300, 700, 1, 2, 0.014605655497405503),
            (1, 0, 0, 2, 0.06077599999999905),
            (0, 1, 2, 2, 0.06077599999999996),
            (5, 25, 0, 2, 0.034898629459629404),
            (13, 87, 1, 2, 1.6453909006949458e-05),
            (29, 71, 0, 2, 4.643020104677653e-05),
            (53, 147, 0, 2, 5.189512415837427e-05),
            (20, 20, 0, 2, 1.2379225977632302e-07),
            (40, 0, 0, 2, 0.0),
            (0, 40, 2, 2, 2.2311665907887433e-23),
            (43, 2, 2, 2, 0.7001128439002708),
            (42, 3, 1, 2, 1.1557609786105871e-05),
        ];
        for (alt, ref_, k, n, want) in cases {
            let got = tail(&A, alt, ref_, k, n);
            assert!((got - want).abs() <= 1e-12 + 1e-9 * want, "{alt}/{ref_} {k} of {n}: {got:e} vs {want:e}");
        }
    }

    #[test]
    fn level_and_band_are_the_page_values() {
        assert_eq!(LEVEL, 6.289308176100629e-05);
        let close = |x: f64, y: f64| (x - y).abs() < 1e-15;
        for (k, n, lo, hi) in [(0, 2, 0.000388, 0.030388), (1, 2, 0.485, 0.515), (2, 2, 0.969612, 0.999612), (1, 4, 0.242694, 0.272694)] {
            let (l, h) = band(&A, k, n);
            assert!(close(l, lo) && close(h, hi), "{k} of {n}: {l} {h}");
        }
    }

    #[test]
    fn the_panel_is_the_159_entries_of_the_two_site_files() {
        let p = panel(crate::data::TARGET_VARIANT, crate::data::TARGET_VARIANT_HOMO);
        assert_eq!(p.len(), 159);
        assert_eq!(p.iter().filter(|x| x.2).count(), 19);
        assert!(p.iter().any(|x| x.0 == "g.42130655-42130656insA"), "the ranking leaves this entry out; the rule keeps it");
        assert!(OUTSIDE_PANEL.iter().all(|t| p.iter().all(|x| x.0 != *t)));
        assert!(p.iter().all(|x| x.1 > 42_000_000));
    }

    #[test]
    fn counts_parse_with_and_without_strand_counts() {
        assert_eq!(parse_count("12,30"), Some((12, 30)));
        assert_eq!(parse_count("12(5:7),30"), Some((12, 30)));
        assert_eq!(parse_count("12;30"), None);
        assert_eq!(parse_count(""), None);
    }

    #[test]
    fn candidates_are_the_pairs_of_the_207_rows_without_the_hybrid_mark() {
        let d = dstar();
        assert_eq!(d.len(), 213);
        assert_eq!(d.values().filter(|k| k.split('_').any(|t| t == "exon9gc")).count(), 6);
        let block = judge(&A, &exact_counts("*1_*2", 40), &d, Some("*1/*2"));
        assert_eq!(block["Candidates"], serde_json::json!(21_528));
    }

    /// The tail table holds 0, 1 and 2 carrying copies. That is enough only while no row lists a letter twice.
    #[test]
    fn no_star_table_row_lists_a_letter_twice() {
        for (allele, key) in dstar() {
            let toks: Vec<&str> = key.split('_').filter(|t| !t.is_empty() && *t != "NA").collect();
            let distinct: BTreeSet<&str> = toks.iter().copied().collect();
            assert_eq!(toks.len(), distinct.len(), "{allele}: {key}");
        }
    }

    /// Plan K1: a pair at its exact share is left; with alt and ref swapped it is gone.
    #[test]
    fn a_pair_at_its_exact_share_is_left() {
        let d = dstar();
        let counts = exact_counts("*2_*4", 40);
        let block = judge(&A, &counts, &d, Some("*2/*4"));
        assert!(left_of(&block).contains(&"*2/*4".to_string()), "{block}");
        assert_eq!(block["Call"][0]["Left"], serde_json::json!(true));
        assert_eq!(block["Call"][0]["Weakest_site"]["Tail"], serde_json::json!(1.0));

        let swapped: IndexMap<String, String> = counts
            .iter()
            .map(|(k, v)| {
                let (a, r) = parse_count(v).unwrap();
                (k.clone(), format!("{r},{a}"))
            })
            .collect();
        let broken = judge(&A, &swapped, &d, Some("*2/*4"));
        assert!(!left_of(&broken).contains(&"*2/*4".to_string()));
    }

    /// Plan K2: one "0 of 2" site set to 40 alt / 0 ref rules the pair out, at exactly that site.
    #[test]
    fn a_pair_is_ruled_out_at_the_site_that_does_not_fit() {
        let d = dstar();
        let mut counts = exact_counts("*2_*4", 40);
        let site = "g.42128071C>G";
        assert_eq!(counts[site], "0,40", "the fixture needs a site the pair does not carry");
        counts.insert(site.to_string(), "40,0".to_string());
        let block = judge(&A, &counts, &d, Some("*2/*4"));
        assert_eq!(block["Call"][0]["Left"], serde_json::json!(false));
        assert_eq!(block["Call"][0]["Weakest_site"]["Site"], serde_json::json!(site));

        let no_level = Model { level: 0.0, ..A };
        assert_eq!(judge(&no_level, &counts, &d, Some("*2/*4"))["Call"][0]["Left"], serde_json::json!(true));
    }

    /// Plan K3 and K6: counts near the level react to RHO and to MIX.
    #[test]
    fn counts_near_the_level_react_to_the_model_numbers() {
        let d = dstar();
        let site = "g.42128071C>G";
        let with = |count: &str, m: &Model| {
            let mut counts = exact_counts("*2_*4", 40);
            counts.insert(site.to_string(), count.to_string());
            judge(m, &counts, &d, Some("*2/*4"))["Call"][0]["Left"].as_bool().unwrap()
        };
        assert!(!with("14,26", &A));
        assert!(with("14,26", &Model { rho: 0.03, ..A }));
        assert!(with("21,79", &A));
        assert!(!with("21,79", &Model { mix: 0.0, ..A }));
    }

    #[test]
    fn the_verdict_counts_genotypes_not_candidates() {
        let d = dstar();
        // *1/*1 at its exact share: every candidate that carries no panel letter is left, and they are one
        // genotype only if they share their main alleles.
        let block = judge(&A, &exact_counts("*1_*1", 40), &d, Some("*1/*1"));
        let left = left_of(&block);
        assert!(left.contains(&"*1/*1".to_string()));
        assert_eq!(block["Status"], serde_json::json!(if left.len() == 1 { "one_left" } else { "several_left" }));
        assert!(block["Candidates_left"].as_u64().unwrap() >= left.len() as u64);
        if left.len() > 1 {
            assert!(block["Left_same_at_every_site"].is_boolean());
        }
    }

    #[test]
    fn nothing_left_names_the_closest_candidate() {
        let d = dstar();
        // Every site at half alt: no two-copy candidate carries every letter once.
        let counts: IndexMap<String, String> = panel(crate::data::TARGET_VARIANT, crate::data::TARGET_VARIANT_HOMO)
            .into_iter()
            .map(|(n, _, _)| (n, "20,20".to_string()))
            .collect();
        let block = judge(&A, &counts, &d, Some("*1/*2"));
        assert_eq!(block["Status"], serde_json::json!("none_left"));
        assert_eq!(block["Candidates_left"], serde_json::json!(0));
        assert!(block["Closest"]["Site"].is_string() && block["Closest"]["Genotype"].is_string());
    }

    /// Plan K4: a three-copy call and a two-copy call with an exon-9 hybrid copy are not judged.
    #[test]
    fn only_plain_two_copy_calls_without_a_hybrid_copy_are_judged() {
        let d = dstar();
        let counts = exact_counts("*1_*2", 40);
        let none: [String; 0] = [];
        let plain = rule_out(&plain_view("*1/*2"), Some(&none), Some(&counts), &d);
        assert_ne!(plain["Status"], serde_json::json!("not_judged"));
        assert_eq!(plain["Note"], serde_json::json!(NOTE));

        let three = CallView { total_cn: Some(5), cnv_group: Some("cn3"), ..plain_view("*1/*2x2") };
        let b = rule_out(&three, Some(&none), Some(&counts), &d);
        assert_eq!(b["Status"], serde_json::json!("not_judged"));
        assert!(b["Reason"].as_array().unwrap().contains(&serde_json::json!("cnv_group")));

        let gc = ["g.42126611C>G".to_string(), "exon9gc".to_string()];
        let b = rule_out(&plain_view("*1/*4.013"), Some(&gc), Some(&counts), &d);
        assert_eq!(b["Status"], serde_json::json!("not_judged"));
        assert_eq!(b["Reason"], serde_json::json!(["exon9gc_called"]));

        let b = rule_out(&CallView { genotype: None, ..plain_view("") }, None, None, &d);
        assert_eq!(b["Status"], serde_json::json!("not_judged"));
        assert!(b["Reason"].as_array().unwrap().contains(&serde_json::json!("no_counts")));
    }

    #[test]
    fn a_count_that_cannot_be_read_stops_the_judging() {
        let d = dstar();
        let mut counts = exact_counts("*1_*2", 40);
        counts.insert("g.42128071C>G".to_string(), "many".to_string());
        let b = judge(&A, &counts, &d, Some("*1/*2"));
        assert_eq!(b["Status"], serde_json::json!("not_judged"));
        assert_eq!(b["Reason"], serde_json::json!(["counts_unreadable: g.42128071C>G"]));
    }

    #[test]
    fn an_entry_without_reads_is_not_judged_and_is_listed() {
        let d = dstar();
        let mut counts = exact_counts("*2_*4", 40);
        counts.insert("g.42128071C>G".to_string(), "0,0".to_string());
        let b = judge(&A, &counts, &d, Some("*2/*4"));
        assert_eq!(b["Sites_judged"], serde_json::json!(158));
        assert_eq!(b["Sites_no_reads"], serde_json::json!(["g.42128071C>G"]));
        assert_eq!(b["No_counts"], serde_json::json!(["exon9gc"]));
        assert!(b["Outside_panel"]["g.42126938C>T"].is_null(), "made-up counts hold no outside-panel token");
    }

    #[test]
    fn the_same_counts_give_the_same_bytes() {
        let d = dstar();
        let counts = exact_counts("*1_*1", 40);
        let a = serde_json::to_string(&judge(&A, &counts, &d, Some("*1/*1"))).unwrap();
        for _ in 0..3 {
            assert_eq!(a, serde_json::to_string(&judge(&A, &counts, &dstar(), Some("*1/*1"))).unwrap());
        }
    }

    /// Plan section 4, point 4: fewer reads at the same share never turn "only X" into "only Y" (one site).
    #[test]
    fn halving_the_reads_never_swaps_the_only_state_left() {
        let only = |alt: u32, ref_: u32, x: u32, y: u32| tail(&A, alt, ref_, x, 2) >= LEVEL && tail(&A, alt, ref_, y, 2) < LEVEL;
        for (x, y) in [(0, 1), (1, 0), (1, 2), (2, 1)] {
            for total in (4..=200).step_by(2) {
                for alt in (0..=total).step_by(2) {
                    let ref_ = total - alt;
                    assert!(
                        !(only(alt, ref_, x, y) && only(alt / 2, ref_ / 2, y, x)),
                        "{alt}/{ref_}: only {x} of 2, but at half the reads only {y} of 2"
                    );
                }
            }
        }
    }

    /// Plan section 4, point 5: counts shifted by 3 % never rule out the truth.
    #[test]
    fn three_percent_mixed_in_dna_never_rules_out_the_truth() {
        for k in 0..=2u32 {
            for depth in (20..=400).step_by(5) {
                for shift in [-0.03, 0.03] {
                    let share = (k as f64 / 2.0 + shift).clamp(0.0, 1.0);
                    let alt = (share * depth as f64).round() as u32;
                    assert!(tail(&A, alt, depth - alt, k, 2) >= LEVEL, "{k} of 2, depth {depth}, shift {shift}");
                }
            }
        }
    }
}
