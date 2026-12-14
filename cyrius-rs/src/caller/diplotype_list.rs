//! The diplotype list: every two-copy pair of star-table rows that still fits the read counts, named as
//! diplotypes. Display only (plan 2026-12-11-diplotype-list.md); it changes no call and no Filter.
use std::collections::HashMap;

use indexmap::IndexMap;

use crate::caller::candidate_ranking::copy_multiset;
use crate::caller::evidence::CallView;
use crate::caller::rule_out::{panel, parse_count, scope, tail, Model};
use crate::phenotype::sort_diplotypes;
use crate::types::HaplotypeFunctionality;

pub const NOTE: &str = "exploratory; reads lost in mapping are not in the model; the caller's counts at the three read-pair sites are taken as they are; this is not a PASS; a fit is not the chance that a diplotype is right; the order of the list means nothing";
pub const CALLER_SITES: [&str; 3] = ["g.42126938C>T", "g.42127526C>T", "g.42127556T>C"];
pub const NO_COUNTS: [&str; 1] = ["exon9gc"];
pub const DESCRIBED_MAX: usize = 10;

/// What the block reads from a finished call. Nothing here is changed.
pub struct CallFacts<'a> {
    pub view: CallView<'a>,
    pub variants_called: Option<&'a [String]>,
    pub raw_count: Option<&'a IndexMap<String, String>>,
    pub uncallable: Option<&'a [String]>,
    pub resolved_by: Option<&'a str>,
    pub call_info: Option<&'a str>,
    pub masked: &'a [(String, String)],
}

/// The data tables the block reads.
pub struct Tables<'a> {
    pub dstar: &'a HashMap<String, String>,
    pub functionality: &'a HashMap<String, HaplotypeFunctionality>,
}

/// Switches for the controls. The caller always uses `Settings::AGREED`.
pub struct Settings {
    pub model: Model,
    pub use_scope: bool,
    pub caller_sites: bool,
}
impl Settings {
    pub const AGREED: Settings = Settings { model: Model::AGREED, use_scope: true, caller_sites: true };
}

pub fn no_list(reasons: Vec<String>) -> serde_json::Value {
    serde_json::json!({"Status": "no_list", "Note": NOTE, "Reason": reasons})
}

/// One panel entry with its raw count: (name, homology site, alt reads, ref reads).
struct Site {
    name: String,
    homology: bool,
    alt: u32,
    reference: u32,
}

/// What the walk over the table pairs found. Later tasks add what they read.
struct Walk {
    pairs_tested: u64,
    pairs_fit: u64,
    /// The diplotype keys (main alleles, sorted) of the pairs that fit the panel sites alone.
    before: std::collections::BTreeSet<Vec<String>>,
    /// The diplotype keys (main alleles, sorted) of the fitting pairs.
    keys: std::collections::BTreeSet<Vec<String>>,
}

/// The variants of a table row: the `_`-separated parts, without empty parts and `NA`.
fn variants_of(row: &str) -> Vec<&str> {
    row.split('_').filter(|t| !t.is_empty() && *t != "NA").collect()
}

/// Star-number order of a diplotype key (the order means nothing; it only has to be fixed).
fn order_key(key: &[String]) -> Vec<(f64, String)> {
    let mut out: Vec<(f64, String)> =
        key.iter().map(|a| (a.get(1..).and_then(|n| n.parse().ok()).unwrap_or(f64::INFINITY), a.clone())).collect();
    out.sort_by(|x, y| x.partial_cmp(y).expect("no NaN"));
    out
}

fn genotype_name(key: &[String]) -> String {
    let joined = key.join("/");
    let sorted = sort_diplotypes(&joined);
    if sorted.is_empty() {
        joined
    } else {
        sorted
    }
}

pub fn block(facts: &CallFacts, tables: &Tables, settings: &Settings) -> serde_json::Value {
    let mut bad = if settings.use_scope { scope(&facts.view, facts.variants_called) } else { Vec::new() };
    if settings.use_scope && facts.raw_count.is_none() {
        bad.push("no_counts".to_string());
    }
    if !bad.is_empty() {
        return no_list(bad);
    }
    // Reached with a missing count only when the scope switch is off.
    let Some(raw) = facts.raw_count else { return no_list(vec!["no_counts".to_string()]) };
    let mut sites: Vec<Site> = Vec::new();
    for (name, _, homology) in panel(crate::data::TARGET_VARIANT, crate::data::TARGET_VARIANT_HOMO) {
        let Some((alt, reference)) = raw.get(&name).and_then(|c| parse_count(c)) else {
            return no_list(vec![format!("counts_unreadable: {name}")]);
        };
        sites.push(Site { name, homology, alt, reference });
    }
    let judged: Vec<usize> = (0..sites.len()).filter(|&i| sites[i].alt + sites[i].reference > 0).collect();
    if judged.is_empty() {
        return no_list(vec!["no_reads".to_string()]);
    }
    let m = &settings.model;
    let tails: Vec<[f64; 3]> = sites
        .iter()
        .map(|s| {
            let n = if s.homology { 4 } else { 2 };
            let reads = s.alt + s.reference > 0;
            [0, 1, 2].map(|k| if reads { tail(m, s.alt, s.reference, k, n) } else { 1.0 })
        })
        .collect();
    let site_of: HashMap<&str, usize> = sites.iter().enumerate().map(|(i, s)| (s.name.as_str(), i)).collect();

    let mut alleles: Vec<&String> =
        tables.dstar.iter().filter(|(_, row)| !variants_of(row).contains(&"exon9gc")).map(|(a, _)| a).collect();
    alleles.sort();
    // Per allele: the panel site of each of its variants.
    let panel_sites: Vec<Vec<usize>> = alleles
        .iter()
        .map(|a| variants_of(&tables.dstar[*a]).into_iter().filter_map(|t| site_of.get(t).copied()).collect())
        .collect();

    // Per allele: how often each read-pair site stands in its row.
    let caller_counts: Vec<[usize; 3]> = alleles
        .iter()
        .map(|a| {
            let row = variants_of(&tables.dstar[*a]);
            CALLER_SITES.map(|t| row.iter().filter(|v| **v == t).count())
        })
        .collect();
    let called: [usize; 3] = CALLER_SITES
        .map(|t| facts.variants_called.map_or(0, |v| v.iter().filter(|x| x.as_str() == t).count()));

    let mut walk = Walk { pairs_tested: 0, pairs_fit: 0, before: Default::default(), keys: Default::default() };
    let mut copies = vec![0usize; sites.len()];
    for i in 0..alleles.len() {
        for j in i..alleles.len() {
            walk.pairs_tested += 1;
            copies.iter_mut().for_each(|c| *c = 0);
            for &s in panel_sites[i].iter().chain(&panel_sites[j]) {
                copies[s] += 1;
            }
            // The pair's worst fit is its smallest fit, bit for bit: that number meets the cut-off.
            let low = judged.iter().map(|&s| tails[s][copies[s]]).fold(f64::INFINITY, f64::min);
            if low >= m.level {
                let key = copy_multiset(&format!("{}_{}", alleles[i], alleles[j]));
                let fits_caller = !settings.caller_sites
                    || (0..3).all(|c| caller_counts[i][c] + caller_counts[j][c] == called[c]);
                walk.before.insert(key.clone());
                if fits_caller {
                    walk.pairs_fit += 1;
                    walk.keys.insert(key);
                }
            }
        }
    }

    let mut keys: Vec<&Vec<String>> = walk.keys.iter().collect();
    keys.sort_by(|a, b| order_key(a).partial_cmp(&order_key(b)).expect("no NaN"));
    let fits: Vec<String> = keys.iter().map(|k| genotype_name(k)).collect();
    let status = match fits.len() {
        0 => "none_fits",
        1 => "one_fits",
        _ => "several_fit",
    };
    let mut out = serde_json::Map::new();
    out.insert("Status".into(), status.into());
    out.insert("Note".into(), NOTE.into());
    out.insert("Shape".into(), "two_copies".into());
    out.insert("Cut_off".into(), m.level.into());
    out.insert("Model".into(), serde_json::json!({"Misread": m.eps, "Spread": m.rho, "Mixed_in_max": m.mix}));
    out.insert("Pairs_tested".into(), walk.pairs_tested.into());
    out.insert("Pairs_fit".into(), walk.pairs_fit.into());
    out.insert("Fit_before_caller_sites".into(), walk.before.len().into());
    out.insert("Fits".into(), fits.into());
    let mut caller_sites = serde_json::Map::new();
    for (c, t) in CALLER_SITES.iter().enumerate() {
        caller_sites.insert(t.to_string(), serde_json::json!({"Raw": raw.get(*t), "Called": called[c]}));
    }
    out.insert("Caller_sites".into(), caller_sites.into());
    out.insert("Sites_judged".into(), judged.len().into());
    let no_reads: Vec<&str> = sites.iter().filter(|s| s.alt + s.reference == 0).map(|s| s.name.as_str()).collect();
    out.insert("Sites_no_reads".into(), no_reads.into());
    out.insert("No_counts".into(), NO_COUNTS.to_vec().into());
    serde_json::Value::Object(out)
}

/// The target sites where a strand test of today's caller set the alt count to 0, with the test's name (the
/// names `candidate_ranking` uses). `alt_original` is the count before any strand test, `alt_after_sba` after
/// `--strand-bias-all`, `alt_final` after the noisy-site test of `call_cn_var`. The three lists cover the
/// target sites only; they are the first entries of `var_list`.
pub fn masked_sites(var_list: &[String], alt_original: &[usize], alt_after_sba: &[usize], alt_final: &[usize]) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for (i, name) in var_list.iter().enumerate().take(alt_original.len()) {
        if alt_original[i] > 0 && alt_after_sba[i] == 0 {
            out.push((name.clone(), "strand_bias_all".to_string()));
        } else if alt_after_sba[i] > 0 && alt_final[i] == 0 {
            out.push((name.clone(), "noisy_var_strand_filter".to_string()));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::caller::construct_star_table::get_hap_table;
    use crate::caller::rule_out::judge;
    use crate::phenotype::load_haplotype_functionality;

    const S100: &str = "g.42130692G>A";
    const S1847: &str = "g.42128945C>T";
    const S2851: &str = "g.42127941G>A";
    const S4181: &str = "g.42126611C>G";
    /// A target site that no row of `*1`, `*2`, `*4`, `*27`, `*32` carries (November's fixture site).
    const SITE: &str = "g.42128071C>G";
    /// One made-up case: today's call, the depth, the counts at the four sites, the status, the names that fit.
    type TinyCase = (&'static str, u32, [(&'static str, &'static str); 4], &'static str, &'static [&'static str]);

    fn full_table() -> HashMap<String, String> {
        get_hap_table(crate::data::STAR_TABLE, &[]).dstar
    }

    /// The five-row cut of the design page (section 3), with the real names of its four sites.
    fn tiny_table() -> HashMap<String, String> {
        [
            ("*1", "NA".to_string()),
            ("*2", format!("{S2851}_{S4181}")),
            ("*4", format!("{S100}_{S1847}_{S4181}")),
            ("*10", format!("{S100}_{S4181}")),
            ("*65", format!("{S100}_{S2851}_{S4181}")),
        ]
        .into_iter()
        .map(|(a, k)| (a.to_string(), k))
        .collect()
    }

    fn function_table() -> HashMap<String, HaplotypeFunctionality> {
        load_haplotype_functionality(crate::data::HAPLOTYPE_FUNC)
    }

    fn panel_names() -> Vec<(String, bool)> {
        panel(crate::data::TARGET_VARIANT, crate::data::TARGET_VARIANT_HOMO).into_iter().map(|(n, _, h)| (n, h)).collect()
    }

    /// `depth` ref reads and no alt read at every panel entry, then the given entries replaced.
    fn flat(depth: u32, over: &[(&str, &str)]) -> IndexMap<String, String> {
        let mut m: IndexMap<String, String> = panel_names().into_iter().map(|(n, _)| (n, format!("0,{depth}"))).collect();
        for (site, count) in over {
            m.insert(site.to_string(), count.to_string());
        }
        m
    }

    /// Counts at the exact share of one table pair, `depth` reads at every panel entry; and the pair's variants.
    fn exact(table: &HashMap<String, String>, a: &str, b: &str, depth: u32) -> (IndexMap<String, String>, Vec<String>) {
        let tokens: Vec<String> = [a, b]
            .iter()
            .flat_map(|x| table[*x].split('_').filter(|t| !t.is_empty() && *t != "NA").map(str::to_string).collect::<Vec<_>>())
            .collect();
        let counts = panel_names()
            .into_iter()
            .map(|(name, homology)| {
                let k = tokens.iter().filter(|t| **t == name).count() as u32;
                let alt = depth * k / if homology { 4 } else { 2 };
                (name, format!("{},{}", alt, depth - alt))
            })
            .collect();
        (counts, tokens)
    }

    fn plain_view(genotype: &str) -> CallView<'_> {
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

    fn facts<'a>(genotype: &'a str, called: &'a [String], raw: &'a IndexMap<String, String>) -> CallFacts<'a> {
        CallFacts {
            view: plain_view(genotype),
            variants_called: Some(called),
            raw_count: Some(raw),
            uncallable: None,
            resolved_by: None,
            call_info: None,
            masked: &[],
        }
    }

    /// The block with the agreed settings.
    fn run(table: &HashMap<String, String>, f: &CallFacts) -> serde_json::Value {
        run_with(table, f, &Settings::AGREED)
    }

    /// Every block a test of this module makes goes through `check_block`.
    fn run_with(table: &HashMap<String, String>, f: &CallFacts, s: &Settings) -> serde_json::Value {
        let b = block(f, &Tables { dstar: table, functionality: &function_table() }, s);
        check_block(&b);
        b
    }

    fn names(v: &serde_json::Value) -> Vec<String> {
        v.as_array().unwrap().iter().map(|x| x.as_str().unwrap().to_string()).collect()
    }

    /// The contract, I1 to I7 of the plan, on the keys the block has at this stage of the build.
    fn check_block(b: &serde_json::Value) {
        let yes = serde_json::json!(true);
        let status = b["Status"].as_str().expect("I1: Status is text");
        if status == "no_list" {
            assert!(!b["Reason"].as_array().expect("I1: no_list has Reason").is_empty(), "I1: Reason is empty");
            assert!(b.get("Fits").is_none(), "I1: no_list has Fits");
            return;
        }
        let fits = names(&b["Fits"]);
        match status {
            "none_fits" => assert_eq!(fits.len(), 0, "I2"),
            "one_fits" => assert_eq!(fits.len(), 1, "I2"),
            "several_fit" => assert!(fits.len() >= 2, "I2"),
            other => panic!("I1: Status is {other}"),
        }
        // I3: star-number order. A strict order also means no repeat.
        let order = |name: &str| -> Vec<(f64, String)> {
            let mut key: Vec<(f64, String)> =
                name.split('/').map(|a| (a[1..].parse().unwrap_or(f64::INFINITY), a.to_string())).collect();
            key.sort_by(|x, y| x.partial_cmp(y).expect("no NaN"));
            key
        };
        for two in fits.windows(2) {
            assert!(order(&two[0]) < order(&two[1]), "I3: {} stands before {}", two[0], two[1]);
        }
        let n = fits.len() as u64;
        let (pairs_fit, pairs_tested) = (b["Pairs_fit"].as_u64().unwrap(), b["Pairs_tested"].as_u64().unwrap());
        assert!(n <= pairs_fit && pairs_fit <= pairs_tested, "I4: {n} names, {pairs_fit} of {pairs_tested} pairs");
        if let Some(before) = b.get("Fit_before_caller_sites") {
            assert!(n <= before.as_u64().unwrap(), "I4: Fit_before_caller_sites");
        }
        // I5 to I7: the keys of Task 5.
        let Some(call) = b.get("Call").and_then(|c| c.as_array()) else { return };
        let all_on = !call.is_empty() && call.iter().all(|e| e["On_list"] == yes);
        assert_eq!(b["Call_on_list"], serde_json::json!(all_on), "I5");
        let cut_off = b["Cut_off"].as_f64().unwrap();
        let fit_at = |r: &serde_json::Value| r["Fit"][r["Copies"].as_u64().unwrap() as usize].as_f64().unwrap();
        let described = b["Described"].as_array().unwrap();
        assert_eq!(b["Not_described"].as_u64().unwrap() as usize, fits.len() - described.len(), "I6: Not_described");
        for d in described {
            let name = d["Diplotype"].as_str().unwrap().to_string();
            assert!(fits.contains(&name), "I6: {name} is described but is not in Fits");
            assert!(fit_at(&d["Weakest_site"]) >= cut_off, "I7: the weakest site of {name}");
        }
        for e in call {
            if e["On_list"] == yes {
                let name = sort_diplotypes(&copy_multiset(e["Diplotype"].as_str().unwrap()).join("/"));
                assert!(described.iter().any(|d| d["Diplotype"] == name.as_str()), "I6: the call option {name} is not described");
            }
            for r in e.get("Fails_at").and_then(|f| f.as_array()).into_iter().flatten() {
                assert!(fit_at(r) < cut_off, "I7: Fails_at {}", r["Site"]);
            }
        }
    }

    const PANEL_ONLY: Settings = Settings { model: Model::AGREED, use_scope: true, caller_sites: false };

    /// The seven made-up cases of the design page (section 3) give the lists the page gives for rule T.
    #[test]
    fn tiny_cases_give_the_design_page_lists() {
        let none: Vec<String> = Vec::new();
        let cases: [TinyCase; 7] = [
            ("*2/*4", 30, [(S100, "15,15"), (S1847, "14,16"), (S2851, "16,14"), (S4181, "30,0")], "one_fits", &["*2/*4"]),
            ("*4/*65", 28, [(S100, "22,4"), (S1847, "14,13"), (S2851, "13,15"), (S4181, "28,0")], "several_fit", &["*2/*4", "*4/*65"]),
            ("*4/*65", 28, [(S100, "24,3"), (S1847, "14,13"), (S2851, "13,15"), (S4181, "28,0")], "several_fit", &["*2/*4", "*4/*65"]),
            ("*4/*65", 196, [(S100, "154,28"), (S1847, "98,91"), (S2851, "91,105"), (S4181, "196,0")], "one_fits", &["*4/*65"]),
            ("*1/*4", 30, [(S100, "0,30"), (S1847, "15,15"), (S2851, "0,30"), (S4181, "0,30")], "none_fits", &[]),
            ("*1/*2", 30, [(S100, "3,27"), (S1847, "0,30"), (S2851, "15,15"), (S4181, "14,16")], "several_fit", &["*1/*2", "*1/*65"]),
            ("*2/*4", 370, [(S100, "64,306"), (S1847, "185,185"), (S2851, "185,185"), (S4181, "370,0")], "none_fits", &[]),
        ];
        for (call, depth, over, status, fits) in cases {
            let raw = flat(depth, &over);
            let b = run(&tiny_table(), &facts(call, &none, &raw));
            assert_eq!(b["Status"], status, "{call} {over:?}");
            assert_eq!(names(&b["Fits"]), fits, "{call} {over:?}");
            assert_eq!(b["Pairs_tested"], 15);
        }
    }

    /// With the read-pair step off, the new walk keeps exactly what the November walk kept.
    #[test]
    fn the_new_walk_keeps_what_the_november_walk_kept() {
        let table = full_table();
        let none: Vec<String> = Vec::new();
        let mut inputs: Vec<IndexMap<String, String>> =
            [("*2", "*4"), ("*1", "*27"), ("*1", "*32"), ("*1", "*1"), ("*10", "*41")].iter().map(|(a, b)| exact(&table, a, b, 40).0).collect();
        inputs.push(flat(100, &[]));
        inputs.push(flat(40, &[(SITE, "21,79")]));
        inputs.push(panel_names().into_iter().map(|(n, _)| (n, "20,20".to_string())).collect());
        for raw in &inputs {
            let new = run_with(&table, &facts("*1/*1", &none, raw), &PANEL_ONLY);
            let old = judge(&Model::AGREED, raw, &table, Some("*1/*1"));
            let (mut a, mut b) = (names(&new["Fits"]), names(&old["Left"]));
            a.sort();
            b.sort();
            assert_eq!(a, b);
            assert_eq!(new["Pairs_tested"], old["Candidates"]);
            assert_eq!(new["Pairs_fit"], old["Candidates_left"]);
        }
    }

    #[test]
    fn the_full_table_gives_21528_pairs_and_star_number_order() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*2", "*4", 40);
        let b = run_with(&table, &facts("*2/*4", &tokens, &raw), &PANEL_ONLY);
        assert_eq!(b["Pairs_tested"], 21528);
        assert_eq!(b["Sites_judged"], 159);
        assert_eq!(b["Note"], NOTE);
        assert_eq!(b["Shape"], "two_copies");
        assert_eq!(b["Cut_off"], serde_json::json!(0.01 / 159.0));
        assert_eq!(b["Model"], serde_json::json!({"Misread": 0.0004, "Spread": 0.023, "Mixed_in_max": 0.03}));
        assert_eq!(b["No_counts"], serde_json::json!(["exon9gc"]));
        // *4/*162 fits the panel too (`*162` is `*2` plus g.42126938C>T and one more variant): the read-pair
        // step of Task 4 removes it.
        assert_eq!(
            names(&b["Fits"]),
            ["*2/*4", "*4/*11", "*4/*31", "*4/*55", "*4/*85", "*4/*98", "*4/*125", "*4/*128", "*4/*162"]
        );
        assert_eq!(b["Pairs_fit"], 12);
    }

    #[test]
    fn a_site_without_reads_rules_nothing_out_and_is_listed() {
        let table = full_table();
        let (mut raw, tokens) = exact(&table, "*2", "*4", 40);
        raw.insert(S100.to_string(), "0,0".to_string());
        let b = run_with(&table, &facts("*2/*4", &tokens, &raw), &PANEL_ONLY);
        assert_eq!(b["Sites_judged"], 158);
        assert_eq!(names(&b["Sites_no_reads"]), [S100]);
        assert!(names(&b["Fits"]).contains(&"*2/*4".to_string()));
    }

    /// No read at any panel site: nothing could be ruled out, so there is no list (choice O12).
    #[test]
    fn no_read_at_any_site_gives_no_list() {
        let table = full_table();
        let none: Vec<String> = Vec::new();
        let raw = flat(0, &[]);
        let b = run(&table, &facts("*1/*1", &none, &raw));
        assert_eq!(b["Status"], "no_list");
        assert_eq!(names(&b["Reason"]), ["no_reads"]);
        // One site with reads is enough for a list, and it is a very long one.
        let raw = flat(0, &[(S100, "0,40")]);
        let b = run_with(&table, &facts("*1/*1", &none, &raw), &PANEL_ONLY);
        assert_eq!(b["Status"], "several_fit");
        assert_eq!(b["Fits"].as_array().unwrap().len(), 10878);
        assert_eq!(b["Pairs_fit"], 13695);
        assert_eq!(b["Sites_judged"], 1);
        assert_eq!(b["Sites_no_reads"].as_array().unwrap().len(), 158);
    }

    #[test]
    fn only_plain_two_copy_calls_get_a_list() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*2", 40);
        let mut f = facts("*1/*2x2", &tokens, &raw);
        f.view.total_cn = Some(5);
        f.view.cnv_group = Some("cn3");
        let b = run(&table, &f);
        assert_eq!(b["Status"], "no_list");
        assert_eq!(b["Note"], NOTE);
        assert_eq!(names(&b["Reason"]), ["total_cn", "cnv_group"]);
        assert!(b.get("Fits").is_none());

        let mut with_gc = tokens.clone();
        with_gc.push("exon9gc".to_string());
        assert_eq!(names(&run(&table, &facts("*1/*4.013", &with_gc, &raw))["Reason"]), ["exon9gc_called"]);

        let empty = CallFacts {
            view: CallView::default(),
            variants_called: None,
            raw_count: None,
            uncallable: None,
            resolved_by: None,
            call_info: None,
            masked: &[],
        };
        assert_eq!(
            names(&run(&table, &empty)["Reason"]),
            ["total_cn", "cnv_group", "spacer_cn", "consensus_missing", "genotype", "variants_called_missing", "no_counts"]
        );
        // With the scope switch off (controls only) the same cn3 call gets a list.
        let off = Settings { model: Model::AGREED, use_scope: false, caller_sites: false };
        assert_ne!(run_with(&table, &f, &off)["Status"], "no_list");
    }

    #[test]
    fn a_count_that_cannot_be_read_gives_no_list() {
        let table = full_table();
        let (mut raw, tokens) = exact(&table, "*1", "*2", 40);
        raw.insert(SITE.to_string(), "many".to_string());
        let b = run(&table, &facts("*1/*2", &tokens, &raw));
        assert_eq!(b["Status"], "no_list");
        assert_eq!(names(&b["Reason"]), [format!("counts_unreadable: {SITE}")]);
    }

    #[test]
    fn the_same_input_gives_the_same_bytes() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        let f = facts("*1/*32", &tokens, &raw);
        assert_eq!(run(&table, &f).to_string(), run(&table, &f).to_string());
    }

    /// The mark of a masked site comes from the caller's three lists of alt counts (choice O4).
    #[test]
    fn masked_sites_names_the_strand_test() {
        let sites: Vec<String> = ["a", "b", "c", "d", "homology"].iter().map(|s| s.to_string()).collect();
        // a: emptied by --strand-bias-all. b: emptied by the noisy-site test. c: never had an alt read.
        // d: keeps its alt reads. The fifth name is a homology site: the three lists have no entry for it.
        let got = masked_sites(&sites, &[9, 7, 0, 5], &[0, 7, 0, 5], &[0, 0, 0, 5]);
        assert_eq!(
            got,
            [("a".to_string(), "strand_bias_all".to_string()), ("b".to_string(), "noisy_var_strand_filter".to_string())]
        );
        assert!(masked_sites(&sites, &[], &[], &[]).is_empty());
    }

    /// `*27` carries only g.42126938C>T, a read-pair site. The list follows the caller's count there.
    #[test]
    fn the_read_pair_sites_follow_the_callers_count() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*27", 40);
        assert_eq!(tokens, ["g.42126938C>T"]);
        let none: Vec<String> = Vec::new();

        let once = run(&table, &facts("*1/*27", &tokens, &raw));
        assert_eq!(
            names(&once["Fits"]),
            ["*1/*27", "*27/*62", "*27/*75", "*27/*96", "*27/*97", "*27/*110", "*27/*112", "*27/*113", "*27/*124", "*27/*137", "*27/*169"]
        );
        assert_eq!(once["Pairs_fit"], 11);
        assert_eq!(once["Fit_before_caller_sites"], 95);

        let never = run(&table, &facts("*1/*1", &none, &raw));
        assert_eq!(never["Fits"].as_array().unwrap().len(), 56);
        assert_eq!(never["Fits"][0], "*1/*1");
        assert_eq!(never["Fit_before_caller_sites"], 95);
        assert!(!names(&never["Fits"]).iter().any(|n| n.contains("*27")));

        let off = run_with(&table, &facts("*1/*1", &none, &raw), &PANEL_ONLY);
        assert_eq!(off["Fits"].as_array().unwrap().len(), 95);
        assert_eq!(off["Pairs_fit"], 95);
    }

    #[test]
    fn the_read_pair_sites_are_shown_with_their_raw_counts() {
        let table = full_table();
        let (mut raw, tokens) = exact(&table, "*1", "*27", 40);
        raw.insert("g.42126938C>T".to_string(), "22,18".to_string());
        raw.insert("g.42127526C>T".to_string(), "0,40".to_string());
        let b = run(&table, &facts("*1/*27", &tokens, &raw));
        assert_eq!(
            b["Caller_sites"],
            serde_json::json!({
                "g.42126938C>T": {"Raw": "22,18", "Called": 1},
                "g.42127526C>T": {"Raw": "0,40", "Called": 0},
                "g.42127556T>C": {"Raw": null, "Called": 0}
            })
        );
    }

    #[test]
    fn the_exact_pair_with_the_step_on() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*2", "*4", 40);
        let b = run(&table, &facts("*2/*4", &tokens, &raw));
        assert_eq!(names(&b["Fits"]), ["*2/*4", "*4/*11", "*4/*31", "*4/*55", "*4/*85", "*4/*98", "*4/*125", "*4/*128"]);
        assert_eq!(b["Pairs_fit"], 10);
        assert_eq!(b["Fit_before_caller_sites"], 9);
    }

    /// A variant on both copies: the pair needs the caller's count of two. `*27/*27` carries g.42126938C>T twice.
    #[test]
    fn a_read_pair_variant_on_both_copies_needs_the_callers_count_of_two() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*27", "*27", 40);
        assert_eq!(tokens, ["g.42126938C>T", "g.42126938C>T"]);
        let twice = run(&table, &facts("*27/*27", &tokens, &raw));
        assert_eq!(names(&twice["Fits"]), ["*27/*27"]);
        assert_eq!(twice["Pairs_fit"], 1);
        assert_eq!(twice["Fit_before_caller_sites"], 95);
        let once = run(&table, &facts("*27/*27", &tokens[..1], &raw));
        assert_eq!(once["Fits"].as_array().unwrap().len(), 11);
        assert_eq!(once["Fits"][0], "*1/*27");
        assert!(!names(&once["Fits"]).contains(&"*27/*27".to_string()));
        let off = run_with(&table, &facts("*27/*27", &tokens[..1], &raw), &PANEL_ONLY);
        assert_eq!(off["Fits"].as_array().unwrap().len(), 95);
        assert!(names(&off["Fits"]).contains(&"*27/*27".to_string()));
    }
}
