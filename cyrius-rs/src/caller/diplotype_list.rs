//! The diplotype list: every two-copy pair of star-table rows that still fits the read counts, named as
//! diplotypes. Display only (plan 2026-12-11-diplotype-list.md); it changes no call and no Filter.
use std::collections::HashMap;

use indexmap::IndexMap;

use crate::caller::candidate_ranking::copy_multiset;
use crate::caller::evidence::CallView;
use crate::caller::rule_out::{panel, parse_count, scope, tail, Model};
use crate::phenotype::{clinical_equivalence, match_phenotype, sort_diplotypes};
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
    let in_words = format!("No list: {}.", reasons.join(", "));
    serde_json::json!({"Status": "no_list", "Note": NOTE, "In_words": in_words, "Reason": reasons})
}

/// The narrowing step today's call records (choice O2). A fact about the call, not about any one group: the
/// step worked on the caller's own short list and may never have seen a group's other members.
fn call_narrowed_by(resolved_by: Option<&str>, call_info: Option<&str>) -> &'static str {
    match (resolved_by, call_info) {
        (Some("fragment_phase"), _) => "read_backed_phasing",
        (Some("resolver"), _) => "resolver",
        (_, Some("pick_common_allele")) => "rare_allele_rule",
        _ => "none_recorded",
    }
}

/// The sentence in words, from fixed templates and whole numbers only, read off the finished block (all keys
/// but `In_words`). `genotype` is today's call as the record shows it.
fn in_words(b: &serde_json::Map<String, serde_json::Value>, genotype: Option<&str>) -> String {
    let status = b["Status"].as_str().unwrap_or_default();
    let fits = b["Fits"].as_array().map_or(&[][..], Vec::as_slice);
    let n = fits.len();
    let before = b["Fit_before_caller_sites"].as_u64().unwrap_or(0) as usize;
    let mut s = match status {
        // The reads at the panel sites allow some: it is the caller's read-pair counts that leave none.
        "none_fits" if before > 0 => "No diplotype in the table fits the read counts together with the caller's own counts at the three read-pair sites.".to_string(),
        "none_fits" => "No diplotype in the table fits the read counts.".to_string(),
        "one_fits" => format!("One diplotype fits: {}.", fits[0].as_str().unwrap_or_default()),
        _ => format!("{n} diplotypes fit."),
    };
    if before > n {
        // The list rests on the caller's read-pair counts.
        s.push_str(&format!(" Before the caller's own counts at the three read-pair sites were applied, {before} fit."));
    }
    let on: Vec<bool> = b["Call"].as_array().map_or(Vec::new(), |c| c.iter().map(|e| e["On_list"] == serde_json::json!(true)).collect());
    let genotype = genotype.unwrap_or_default();
    if !on.is_empty() && on.iter().all(|&x| x) {
        s = format!("{s} Today's call {genotype} is on the list.");
    } else if on.iter().any(|&x| x) {
        // Said first (design page, section 6).
        s = format!("Today's call {genotype} is only partly on the list. {s}");
    } else if !on.is_empty() {
        s = format!("Today's call {genotype} is not on the list. {s}");
    }
    if status == "several_fit" && n == 2 && b["Call_on_list"] == serde_json::json!(true) {
        let described = b["Described"].as_array().map_or(&[][..], Vec::as_slice);
        let other: Vec<&serde_json::Value> = described.iter().filter(|d| d["Is_call"] != serde_json::json!(true)).collect();
        if let [other] = other[..] {
            if let Some([r]) = other["Differs_from_call"].as_array().map(Vec::as_slice) {
                // `Differs_from_call` holds the sites where the two differ whatever their sub-alleles. They may
                // differ at more sites, depending on the sub-allele, so the sentence does not say "only".
                let (alt, reference) = (r["Alt"].as_u64().unwrap_or(0), r["Ref"].as_u64().unwrap_or(0));
                s.push_str(&format!(
                    " The one site where {} is certain to differ from it is {}",
                    other["Diplotype"].as_str().unwrap_or_default(),
                    r["Site"].as_str().unwrap_or_default()
                ));
                if alt + reference > 0 {
                    s.push_str(&format!(": {alt} alt / {reference} ref."));
                } else {
                    s.push_str(", which has no reads.");
                }
            }
        }
    }
    s
}

/// One panel entry with its raw count: (name, homology site, alt reads, ref reads).
struct Site {
    name: String,
    homology: bool,
    alt: u32,
    reference: u32,
}

/// One table pair as the walk judged it.
struct Pair {
    /// Per panel site, in file order: how many copies carry the site's variant.
    copies: Vec<usize>,
    /// The worst fit: the smallest fit over the judged sites, bit for bit. It meets the cut-off.
    low: f64,
    /// The worst site: the first judged site, in file order, whose fit is tied with `low`. Shown only.
    worst: usize,
    /// How often each read-pair site stands in the two rows together.
    caller: [usize; 3],
    /// The pair passes the read-pair step (always, when the step is off).
    caller_ok: bool,
}

/// What the walk over the table pairs found. Later tasks add what they read.
struct Walk {
    pairs_tested: u64,
    pairs_fit: u64,
    /// The diplotype keys (main alleles, sorted) of the pairs that fit the panel sites alone.
    before: std::collections::BTreeSet<Vec<String>>,
    /// Per diplotype key (main alleles, sorted): its fitting pairs, in walk order.
    fitting: std::collections::BTreeMap<Vec<String>, Vec<Pair>>,
    /// Per key of an option of today's call: every table pair with that key, in walk order.
    every: HashMap<Vec<String>, Vec<Pair>>,
    /// Per sorted list of all variants of both rows: the keys of the fitting pairs that carry exactly it.
    groups: HashMap<Vec<String>, std::collections::BTreeSet<Vec<String>>>,
}

/// Two fits count as the same number when they differ by float noise only (choice O15). Relative at every
/// size: 0 is tied only with 0. `y` is the smallest or the highest value looked for. The rule only picks
/// which site or pair is shown; it never decides whether a pair fits.
fn tied(x: f64, y: f64) -> bool {
    (x - y).abs() <= 1e-9 * y.abs()
}

/// The pair with the highest worst fit; of tied ones the first in walk order (shown only).
fn best_of<'p>(pairs: &[&'p Pair]) -> Option<&'p Pair> {
    let high = pairs.iter().map(|p| p.low).fold(f64::NEG_INFINITY, f64::max);
    pairs.iter().copied().find(|p| tied(p.low, high))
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

    // The `;` options of today's call, trimmed, empty parts dropped.
    let options: Vec<&str> =
        facts.view.genotype.unwrap_or("").split(';').map(str::trim).filter(|g| !g.is_empty()).collect();
    let option_keys: Vec<Vec<String>> = options.iter().map(|g| copy_multiset(g)).collect();

    let mut walk = Walk {
        pairs_tested: 0,
        pairs_fit: 0,
        before: Default::default(),
        fitting: Default::default(),
        every: option_keys.iter().map(|k| (k.clone(), Vec::new())).collect(),
        groups: HashMap::new(),
    };
    let mut copies = vec![0usize; sites.len()];
    for i in 0..alleles.len() {
        for j in i..alleles.len() {
            walk.pairs_tested += 1;
            copies.iter_mut().for_each(|c| *c = 0);
            for &s in panel_sites[i].iter().chain(&panel_sites[j]) {
                copies[s] += 1;
            }
            // The pair's worst fit is its smallest fit, bit for bit: that number meets the cut-off. The tie
            // rule only picks the site that is shown for it.
            let low = judged.iter().map(|&s| tails[s][copies[s]]).fold(f64::INFINITY, f64::min);
            let fits_panel = low >= m.level;
            // A pair that does not fit is kept only when its key is an option of today's call.
            if !fits_panel && walk.every.is_empty() {
                continue;
            }
            let key = copy_multiset(&format!("{}_{}", alleles[i], alleles[j]));
            if !fits_panel && !walk.every.contains_key(&key) {
                continue;
            }
            let caller: [usize; 3] = [0, 1, 2].map(|c| caller_counts[i][c] + caller_counts[j][c]);
            let caller_ok = !settings.caller_sites || caller == called;
            let pair = || Pair {
                copies: copies.clone(),
                low,
                worst: *judged.iter().find(|&&s| tied(tails[s][copies[s]], low)).expect("a judged site holds the smallest fit"),
                caller,
                caller_ok,
            };
            if let Some(every) = walk.every.get_mut(&key) {
                every.push(pair());
            }
            if fits_panel {
                walk.before.insert(key.clone());
                if caller_ok {
                    walk.pairs_fit += 1;
                    let mut variants: Vec<String> = variants_of(&tables.dstar[alleles[i]])
                        .into_iter()
                        .chain(variants_of(&tables.dstar[alleles[j]]))
                        .map(str::to_string)
                        .collect();
                    variants.sort();
                    walk.groups.entry(variants).or_default().insert(key.clone());
                    walk.fitting.entry(key).or_default().push(pair());
                }
            }
        }
    }

    let mut keys: Vec<&Vec<String>> = walk.fitting.keys().collect();
    keys.sort_by(|a, b| order_key(a).partial_cmp(&order_key(b)).expect("no NaN"));
    let fits: Vec<String> = keys.iter().map(|k| genotype_name(k)).collect();

    let n_called = |name: &str| facts.variants_called.map_or(0, |v| v.iter().filter(|x| x.as_str() == name).count());
    let masked_by = |name: &str| facts.masked.iter().rev().find(|(s, _)| s == name).map(|(_, by)| by.as_str());
    // A site record: the keys every record has, then `Copies` (and `Copies_call`) added by the caller.
    let site_record = |s: usize| -> serde_json::Map<String, serde_json::Value> {
        let site = &sites[s];
        let uncallable = facts.uncallable.is_some_and(|u| u.contains(&site.name));
        let mut r = serde_json::Map::new();
        r.insert("Site".into(), site.name.as_str().into());
        r.insert("Raw".into(), raw[&site.name].as_str().into());
        r.insert("Alt".into(), site.alt.into());
        r.insert("Ref".into(), site.reference.into());
        r.insert("Of".into(), (if site.homology { 4 } else { 2 }).into());
        r.insert("Fit".into(), tails[s].to_vec().into());
        r.insert("Called".into(), if uncallable { serde_json::Value::Null } else { n_called(&site.name).into() });
        r.insert("Masked".into(), masked_by(&site.name).into());
        r
    };

    // The call's options: in the table, on the list; for one in the table and off the list, where it fails.
    let mut call: Vec<serde_json::Value> = Vec::new();
    let mut on_list_keys: Vec<&Vec<String>> = Vec::new();
    for (g, key) in options.iter().zip(&option_keys) {
        let every = &walk.every[key];
        let mut entry = serde_json::Map::new();
        entry.insert("Diplotype".into(), (*g).into());
        entry.insert("In_table".into(), (!every.is_empty()).into());
        entry.insert("On_list".into(), walk.fitting.contains_key(key).into());
        if walk.fitting.contains_key(key) {
            on_list_keys.push(key);
        } else if !every.is_empty() {
            // Of the pairs that pass the read-pair step (of all, when none does): the highest worst fit.
            let all: Vec<&Pair> = every.iter().collect();
            let passing: Vec<&Pair> = every.iter().filter(|p| p.caller_ok).collect();
            let pair = best_of(if passing.is_empty() { &all } else { &passing }).expect("a pair of the key");
            let fails_at: Vec<serde_json::Value> = judged
                .iter()
                .filter(|&&s| tails[s][pair.copies[s]] < m.level)
                .map(|&s| {
                    let mut r = site_record(s);
                    r.insert("Copies".into(), pair.copies[s].into());
                    r.into()
                })
                .collect();
            entry.insert("Fails_at".into(), fails_at.into());
            let fails_caller: Vec<serde_json::Value> = CALLER_SITES
                .iter()
                .enumerate()
                .filter(|&(c, _)| settings.caller_sites && pair.caller[c] != called[c])
                .map(|(c, t)| serde_json::json!({"Site": t, "Raw": raw.get(*t), "Copies": pair.caller[c], "Called": called[c]}))
                .collect();
            entry.insert("Fails_at_caller_sites".into(), fails_caller.into());
        }
        call.push(entry.into());
    }
    let call_on_list = !options.is_empty() && call.iter().all(|e| e["On_list"] == serde_json::json!(true));

    // Groups of two or more keys whose fitting pairs carry exactly the same variants. Each group's keys in
    // star-number order; the groups ordered by their lists of names, as plain text, name by name.
    let mut same: Vec<Vec<&Vec<String>>> = walk
        .groups
        .values()
        .filter(|ks| ks.len() > 1)
        .map(|ks| {
            let mut g: Vec<&Vec<String>> = ks.iter().collect();
            g.sort_by(|a, b| order_key(a).partial_cmp(&order_key(b)).expect("no NaN"));
            g
        })
        .collect();
    same.sort_by_key(|g| g.iter().map(|k| genotype_name(k)).collect::<Vec<_>>());
    same.dedup();
    // A group's diplotypes that are options of today's call.
    let printed = |g: &[&Vec<String>]| -> Vec<String> {
        g.iter().filter(|k| option_keys.contains(k)).map(|k| genotype_name(k)).collect()
    };
    let same_variants: Vec<serde_json::Value> = same
        .iter()
        .map(|g| {
            let names: Vec<String> = g.iter().map(|k| genotype_name(k)).collect();
            serde_json::json!({"Diplotypes": names, "Printed_by_caller": printed(g)})
        })
        .collect();

    // Per key and site: the sorted set of copy counts over its fitting pairs.
    let copy_sets = |k: &Vec<String>| -> Vec<std::collections::BTreeSet<usize>> {
        (0..sites.len()).map(|s| walk.fitting[k].iter().map(|p| p.copies[s]).collect()).collect()
    };
    // The call's set at a site: the union over its on-list options.
    let call_sets: Option<Vec<std::collections::BTreeSet<usize>>> = (!on_list_keys.is_empty()).then(|| {
        let mut union = vec![std::collections::BTreeSet::new(); sites.len()];
        for k in &on_list_keys {
            for (u, set) in union.iter_mut().zip(copy_sets(k)) {
                u.extend(set);
            }
        }
        union
    });

    // Ten in all: the call's on-list keys first, then keys in `Fits` order; then put in `Fits` order.
    let mut described_keys: Vec<&Vec<String>> = keys.iter().copied().filter(|k| on_list_keys.contains(k)).collect();
    for k in &keys {
        if described_keys.len() >= DESCRIBED_MAX {
            break;
        }
        if !described_keys.contains(k) {
            described_keys.push(k);
        }
    }
    described_keys.sort_by(|a, b| order_key(a).partial_cmp(&order_key(b)).expect("no NaN"));
    let mut described: Vec<serde_json::Value> = Vec::new();
    for k in described_keys {
        let best = best_of(&walk.fitting[k].iter().collect::<Vec<_>>()).expect("a fitting pair of the key");
        let mut weakest = site_record(best.worst);
        weakest.insert("Copies".into(), best.copies[best.worst].into());
        let is_call = on_list_keys.contains(&k);
        let differs: serde_json::Value = match &call_sets {
            None => serde_json::Value::Null,
            Some(_) if is_call => serde_json::json!([]),
            Some(call_sets) => {
                let own = copy_sets(k);
                (0..sites.len())
                    .filter(|&s| own[s].is_disjoint(&call_sets[s]))
                    .map(|s| {
                        let mut r = site_record(s);
                        r.insert("Copies".into(), own[s].iter().copied().collect::<Vec<_>>().into());
                        r.insert("Copies_call".into(), call_sets[s].iter().copied().collect::<Vec<_>>().into());
                        serde_json::Value::Object(r)
                    })
                    .collect::<Vec<_>>()
                    .into()
            }
        };
        // Only on a diplotype that is not a call option, when an option is on the list: what the comparison
        // knows, and no more.
        let separation = match differs.as_array() {
            Some(_) if is_call => None,
            None => None,
            Some(sites) if sites.is_empty() => {
                let shared = same.iter().any(|g| g.contains(&k) && !printed(g).is_empty());
                Some(if shared { "same_variants" } else { "no_single_site" })
            }
            // Every listed site is without a read (`Alt + Ref`, not `Alt` alone). It does not say more: the
            // two can also differ at a site with reads, when which of them carries what depends on the
            // sub-allele.
            Some(sites)
                if sites.iter().all(|r| r["Alt"].as_u64().unwrap_or(0) + r["Ref"].as_u64().unwrap_or(0) == 0) =>
            {
                Some("no_reads_at_listed_sites")
            }
            Some(_) => None,
        };
        let name = genotype_name(k);
        let phenotype = match_phenotype(Some(&name), tables.functionality).swap_remove(0);
        let mut d = serde_json::Map::new();
        d.insert("Diplotype".into(), name.into());
        d.insert("Is_call".into(), is_call.into());
        d.insert("Activity_score".into(), phenotype.total_activity.into());
        d.insert("Predicted_phenotype".into(), phenotype.predicted_phenotype.into());
        d.insert("Weakest_site".into(), weakest.into());
        d.insert("Differs_from_call".into(), differs);
        if let Some(separation) = separation {
            d.insert("Separation".into(), separation.into());
        }
        described.push(d.into());
    }
    let phenotype_of_listed = if fits.len() < 2 {
        "n/a".to_string()
    } else {
        clinical_equivalence(&match_phenotype(Some(&fits.join(";")), tables.functionality)).0
    };
    let not_described = fits.len() - described.len();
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
    out.insert("Call_on_list".into(), call_on_list.into());
    out.insert("Call".into(), call.into());
    out.insert("Call_narrowed_by".into(), call_narrowed_by(facts.resolved_by, facts.call_info).into());
    out.insert("Described".into(), described.into());
    out.insert("Not_described".into(), not_described.into());
    out.insert("Phenotype_of_listed".into(), phenotype_of_listed.into());
    out.insert("Same_variants".into(), same_variants.into());
    let mut caller_sites = serde_json::Map::new();
    for (c, t) in CALLER_SITES.iter().enumerate() {
        caller_sites.insert(t.to_string(), serde_json::json!({"Raw": raw.get(*t), "Called": called[c]}));
    }
    out.insert("Caller_sites".into(), caller_sites.into());
    out.insert("Sites_judged".into(), judged.len().into());
    let no_reads: Vec<&str> = sites.iter().filter(|s| s.alt + s.reference == 0).map(|s| s.name.as_str()).collect();
    out.insert("Sites_no_reads".into(), no_reads.into());
    let masked: Vec<serde_json::Value> = sites
        .iter()
        .filter_map(|s| masked_by(&s.name).map(|by| serde_json::json!({"Site": s.name, "By": by})))
        .collect();
    out.insert("Sites_masked".into(), masked.into());
    out.insert("No_counts".into(), NO_COUNTS.to_vec().into());
    // The sentence is read off the finished block and stands after `Note`.
    let sentence = in_words(&out, facts.view.genotype);
    let mut ordered = serde_json::Map::new();
    for (k, v) in out {
        let after_note = k == "Note";
        ordered.insert(k, v);
        if after_note {
            ordered.insert("In_words".into(), sentence.clone().into());
        }
    }
    serde_json::Value::Object(ordered)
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

    /// Relative at every size: with an absolute part, 0.0 would pass for a tiny expected fit.
    fn close(got: &serde_json::Value, want: f64) -> bool {
        (got.as_f64().unwrap() - want).abs() <= 1e-9 * want.abs()
    }

    fn site_keys(v: &serde_json::Value) -> Vec<&str> {
        v.as_object().unwrap().keys().map(String::as_str).collect()
    }

    /// Case C2 of the design page, described as its sketch describes it.
    #[test]
    fn two_that_fit_are_compared_at_the_site_that_separates_them() {
        let none: Vec<String> = Vec::new();
        let raw = flat(28, &[(S100, "22,4"), (S1847, "14,13"), (S2851, "13,15"), (S4181, "28,0")]);
        let b = run(&tiny_table(), &facts("*4/*65", &none, &raw));
        assert_eq!(b["Call_on_list"], serde_json::json!(true));
        assert_eq!(b["Call"], serde_json::json!([{"Diplotype": "*4/*65", "In_table": true, "On_list": true}]));
        assert_eq!(b["Not_described"], 0);
        let d = b["Described"].as_array().unwrap();
        assert_eq!(d.len(), 2);
        let (other, call) = (&d[0], &d[1]);
        assert_eq!(other["Diplotype"], "*2/*4");
        assert_eq!(other["Is_call"], serde_json::json!(false));
        assert_eq!(call["Diplotype"], "*4/*65");
        assert_eq!(call["Is_call"], serde_json::json!(true));
        let w = &other["Weakest_site"];
        assert_eq!(site_keys(w), ["Site", "Raw", "Alt", "Ref", "Of", "Fit", "Called", "Masked", "Copies"]);
        assert_eq!(w["Masked"], serde_json::Value::Null);
        assert_eq!(b["Sites_masked"], serde_json::json!([]));
        assert_eq!(w["Site"], S100);
        assert_eq!(w["Raw"], "22,4");
        assert_eq!((w["Alt"].as_u64(), w["Ref"].as_u64(), w["Of"].as_u64(), w["Copies"].as_u64()), (Some(22), Some(4), Some(2), Some(1)));
        assert_eq!(w["Called"], 0);
        assert!(close(&w["Fit"][1], 0.007938417663665017));
        assert!(close(&call["Weakest_site"]["Fit"][2], 0.059974315540111046));
        let diff = other["Differs_from_call"].as_array().unwrap();
        assert_eq!(diff.len(), 1);
        assert_eq!(site_keys(&diff[0]), ["Site", "Raw", "Alt", "Ref", "Of", "Fit", "Called", "Masked", "Copies", "Copies_call"]);
        assert_eq!(diff[0]["Site"], S100);
        assert_eq!(diff[0]["Copies"], serde_json::json!([1]));
        assert_eq!(diff[0]["Copies_call"], serde_json::json!([2]));
        assert_eq!(call["Differs_from_call"], serde_json::json!([]));
    }

    fn fails(entry: &serde_json::Value) -> Vec<(String, u64, u64, u64)> {
        entry["Fails_at"]
            .as_array()
            .unwrap()
            .iter()
            .map(|r| (r["Site"].as_str().unwrap().to_string(), r["Alt"].as_u64().unwrap(), r["Ref"].as_u64().unwrap(), r["Copies"].as_u64().unwrap()))
            .collect()
    }

    /// Cases C5 and C7, and November's fixture site: nothing fits, no diplotype is suggested, and the sites
    /// where today's call fails are shown with their counts.
    #[test]
    fn none_fits_shows_where_the_call_fails_and_suggests_nothing() {
        let none: Vec<String> = Vec::new();
        let raw = flat(30, &[(S100, "0,30"), (S1847, "15,15"), (S2851, "0,30"), (S4181, "0,30")]);
        let b = run(&tiny_table(), &facts("*1/*4", &none, &raw));
        assert_eq!(b["Status"], "none_fits");
        assert_eq!(b["Call_on_list"], serde_json::json!(false));
        assert!(b.get("Closest").is_none());
        assert_eq!(b["Described"], serde_json::json!([]));
        assert_eq!((&b["Call"][0]["In_table"], &b["Call"][0]["On_list"]), (&serde_json::json!(true), &serde_json::json!(false)));
        assert_eq!(fails(&b["Call"][0]), [(S4181.to_string(), 0, 30, 1), (S100.to_string(), 0, 30, 1)]);
        assert_eq!(b["Call"][0]["Fails_at_caller_sites"], serde_json::json!([]));

        let raw = flat(370, &[(S100, "64,306"), (S1847, "185,185"), (S2851, "185,185"), (S4181, "370,0")]);
        let b = run(&tiny_table(), &facts("*2/*4", &none, &raw));
        assert_eq!(b["Status"], "none_fits");
        assert_eq!(fails(&b["Call"][0]), [(S100.to_string(), 64, 306, 1)]);
        assert!(close(&b["Call"][0]["Fails_at"][0]["Fit"][1], 1.7295594462696563e-05));

        let table = full_table();
        let (mut raw, tokens) = exact(&table, "*2", "*4", 40);
        raw.insert(SITE.to_string(), "40,0".to_string());
        let b = run(&table, &facts("*2/*4", &tokens, &raw));
        assert_eq!(b["Status"], "none_fits");
        assert_eq!(fails(&b["Call"][0]), [(SITE.to_string(), 40, 0, 0)]);
        // With a cut-off of 0 (controls only) the same call is on the list.
        let loose = Settings { model: Model { level: 0.0, ..Model::AGREED }, use_scope: true, caller_sites: true };
        assert_eq!(run_with(&table, &facts("*2/*4", &tokens, &raw), &loose)["Call_on_list"], serde_json::json!(true));
    }

    /// The reads fit `*1/*27` but the caller counted no copy at the read-pair site: the call is off the list,
    /// and the block says at which read-pair site.
    #[test]
    fn a_call_the_read_pair_step_rules_out_says_so() {
        let table = full_table();
        let (raw, _) = exact(&table, "*1", "*27", 40);
        let none: Vec<String> = Vec::new();
        let b = run(&table, &facts("*1/*27", &none, &raw));
        assert_eq!(b["Call_on_list"], serde_json::json!(false));
        assert_eq!(b["Call"][0]["Fails_at"], serde_json::json!([]));
        assert_eq!(
            b["Call"][0]["Fails_at_caller_sites"],
            serde_json::json!([{"Site": "g.42126938C>T", "Raw": null, "Copies": 1, "Called": 0}])
        );
        // On both copies in the call, counted once by the caller: the block shows 2 against 1.
        let (raw, tokens) = exact(&table, "*27", "*27", 40);
        let b = run(&table, &facts("*27/*27", &tokens[..1], &raw));
        assert_eq!(b["Call_on_list"], serde_json::json!(false));
        assert_eq!(b["Call"][0]["Fails_at"], serde_json::json!([]));
        assert_eq!(
            b["Call"][0]["Fails_at_caller_sites"],
            serde_json::json!([{"Site": "g.42126938C>T", "Raw": null, "Copies": 2, "Called": 1}])
        );
    }

    #[test]
    fn a_call_that_is_not_in_the_table_and_a_sub_allele_call() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        let b = run(&table, &facts("*1/*999", &tokens, &raw));
        assert_eq!(b["Call"], serde_json::json!([{"Diplotype": "*1/*999", "In_table": false, "On_list": false}]));
        assert_eq!(b["Call_on_list"], serde_json::json!(false));
        let (raw, tokens) = exact(&table, "*2", "*4", 40);
        let b = run(&table, &facts("*2/*4.001", &tokens, &raw));
        assert_eq!(b["Call"], serde_json::json!([{"Diplotype": "*2/*4.001", "In_table": true, "On_list": true}]));
        assert_eq!(b["Call_on_list"], serde_json::json!(true));
    }

    #[test]
    fn called_is_the_callers_own_count_or_null_when_the_caller_could_not_call_the_site() {
        let raw = flat(28, &[(S100, "22,4"), (S1847, "14,13"), (S2851, "13,15"), (S4181, "28,0")]);
        let called: Vec<String> = [S100, S100, S1847, S2851, S4181, S4181].iter().map(|s| s.to_string()).collect();
        let b = run(&tiny_table(), &facts("*4/*65", &called, &raw));
        assert_eq!(b["Described"][0]["Weakest_site"]["Called"], 2);
        let uncallable = vec![S100.to_string()];
        let mut f = facts("*4/*65", &called, &raw);
        f.uncallable = Some(&uncallable);
        let b = run(&tiny_table(), &f);
        assert_eq!(b["Described"][0]["Weakest_site"]["Called"], serde_json::Value::Null);
        assert_eq!(b["Described"][0]["Differs_from_call"][0]["Called"], serde_json::Value::Null);
    }

    fn described(b: &serde_json::Value) -> Vec<String> {
        b["Described"].as_array().unwrap().iter().map(|d| d["Diplotype"].as_str().unwrap().to_string()).collect()
    }

    /// Ten are described, and today's call always, wherever it stands in the order.
    #[test]
    fn ten_are_described_and_the_call_always() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*1", 40);
        let first = ["*1/*1", "*1/*62", "*1/*75", "*1/*96", "*1/*97", "*1/*110", "*1/*112", "*1/*113", "*1/*124"];
        let b = run(&table, &facts("*1/*1", &tokens, &raw));
        assert_eq!(b["Fits"].as_array().unwrap().len(), 56);
        assert_eq!(b["Not_described"], 46);
        assert_eq!(described(&b), [&first[..], &["*1/*137"]].concat());

        let b = run(&table, &facts("*137/*169", &tokens, &raw));
        assert_eq!(b["Not_described"], 46);
        assert_eq!(described(&b), [&first[..], &["*137/*169"]].concat());
        assert_eq!(b["Described"][9]["Is_call"], serde_json::json!(true));
        // `*1/*1` differs from that call at two homology sites: 0 of 4 copies against 1 of 4.
        let diff = b["Described"][0]["Differs_from_call"].as_array().unwrap();
        let sites: Vec<&str> = diff.iter().map(|r| r["Site"].as_str().unwrap()).collect();
        assert_eq!(sites, ["g.42126578C>T", "g.42126962C>G"]);
        assert_eq!((&diff[0]["Of"], &diff[0]["Copies"], &diff[0]["Copies_call"]), (&serde_json::json!(4), &serde_json::json!([0]), &serde_json::json!([1])));
    }

    #[test]
    fn a_call_off_the_list_leaves_nothing_to_compare_with() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        let b = run(&table, &facts("*2/*4", &tokens, &raw));
        assert_eq!(b["Call_on_list"], serde_json::json!(false));
        assert_eq!(b["Described"].as_array().unwrap().len(), 10);
        assert_eq!(b["Not_described"], 4);
        assert!(b["Described"].as_array().unwrap().iter().all(|d| d["Differs_from_call"].is_null() && d["Is_call"] == serde_json::json!(false)));
        assert_eq!(
            fails(&b["Call"][0]),
            [
                ("g.42126611C>G".to_string(), 20, 20, 2),
                ("g.42127803C>T".to_string(), 20, 20, 0),
                ("g.42128945C>T".to_string(), 0, 40, 1),
                ("g.42129809T>C".to_string(), 0, 40, 1),
                ("g.42129819G>T".to_string(), 0, 40, 1),
                ("g.42130692G>A".to_string(), 0, 40, 1),
            ]
        );
        assert_eq!(b["Call"][0]["Fails_at_caller_sites"][0]["Site"], "g.42126938C>T");
        assert_eq!((&b["Call"][0]["Fails_at_caller_sites"][0]["Copies"], &b["Call"][0]["Fails_at_caller_sites"][0]["Called"]), (&serde_json::json!(0), &serde_json::json!(1)));
    }

    #[test]
    fn two_options_of_one_call_are_both_the_call() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        let b = run(&table, &facts("*1/*32;*27/*41", &tokens, &raw));
        assert_eq!(b["Call_on_list"], serde_json::json!(true));
        assert_eq!(b["Call"].as_array().unwrap().len(), 2);
        assert_eq!(
            described(&b),
            ["*1/*32", "*27/*41", "*27/*138", "*32/*62", "*32/*75", "*32/*96", "*32/*97", "*32/*110", "*32/*112", "*32/*113"]
        );
        assert_eq!((&b["Described"][0]["Is_call"], &b["Described"][1]["Is_call"], &b["Described"][2]["Is_call"]), (&serde_json::json!(true), &serde_json::json!(true), &serde_json::json!(false)));
        let diff = &b["Described"][2]["Differs_from_call"];
        assert_eq!(diff.as_array().unwrap().len(), 1);
        assert_eq!((&diff[0]["Site"], &diff[0]["Copies"], &diff[0]["Copies_call"]), (&serde_json::json!("g.42126647C>T"), &serde_json::json!([1]), &serde_json::json!([0])));
    }

    /// One option of the call is on the list and one is not: the call is not on the list as a whole, and
    /// the comparison uses the option that is on it (choice O9).
    #[test]
    fn a_call_with_one_option_on_the_list_and_one_off() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*2", "*4", 40);
        let b = run(&table, &facts("*2/*4;*1/*1", &tokens, &raw));
        assert_eq!(b["Call_on_list"], serde_json::json!(false));
        let call = b["Call"].as_array().unwrap();
        assert_eq!(call.len(), 2);
        assert_eq!(call[0], serde_json::json!({"Diplotype": "*2/*4", "In_table": true, "On_list": true}));
        assert_eq!((&call[1]["Diplotype"], &call[1]["In_table"], &call[1]["On_list"]), (&serde_json::json!("*1/*1"), &serde_json::json!(true), &serde_json::json!(false)));
        assert_eq!(
            fails(&call[1]),
            [
                ("g.42126611C>G".to_string(), 40, 0, 0),
                ("g.42127941G>A".to_string(), 20, 20, 0),
                ("g.42128945C>T".to_string(), 20, 20, 0),
                ("g.42129130C>G".to_string(), 20, 20, 0),
                ("g.42129809T>C".to_string(), 20, 20, 0),
                ("g.42129819G>T".to_string(), 20, 20, 0),
                ("g.42130692G>A".to_string(), 20, 20, 0),
            ]
        );
        assert_eq!(call[1]["Fails_at_caller_sites"], serde_json::json!([]));
        assert_eq!(b["Described"][0]["Diplotype"], "*2/*4");
        assert_eq!(b["Described"][0]["Is_call"], serde_json::json!(true));
        assert_eq!(b["Described"][0]["Differs_from_call"], serde_json::json!([]));
        let diff = b["Described"][1]["Differs_from_call"].as_array().unwrap();
        assert_eq!(b["Described"][1]["Diplotype"], "*4/*11");
        assert_eq!(diff.len(), 1);
        assert_eq!(diff[0]["Site"], "g.42129910C>G");
    }

    /// Fits that are equal on paper come out with different last digits (mirror counts at two sites). The
    /// earlier site in the file is the weakest site, whichever of the two comes out smaller (choice O15).
    /// Measured with the real `rule_out::tail`: `14,26` comes out smaller than `26,14`, so a plain minimum
    /// fails the first arrangement. In the second program it is the other way round.
    #[test]
    fn near_ties_go_to_the_earlier_site() {
        let table = full_table();
        let (exact_counts, tokens) = exact(&table, "*2", "*4", 40);
        // g.42127941G>A stands before g.42130692G>A in the site file. `*2/*4` carries each on one copy.
        for (first, second) in [("26,14", "14,26"), ("14,26", "26,14")] {
            let mut raw = exact_counts.clone();
            raw.insert(S2851.to_string(), first.to_string());
            raw.insert(S100.to_string(), second.to_string());
            let b = run(&table, &facts("*2/*4", &tokens, &raw));
            let described = b["Described"].as_array().unwrap();
            let call = described.iter().find(|d| d["Is_call"] == serde_json::json!(true)).expect("the call is described");
            let w = &call["Weakest_site"];
            assert_eq!((&w["Site"], &w["Raw"], &w["Copies"]), (&serde_json::json!(S2851), &serde_json::json!(first), &serde_json::json!(1)));
            assert!(close(&w["Fit"][1], 0.2647350357148512));
        }
    }

    /// The tie rule picks the site that is shown. It must not decide whether a pair fits: the pair's
    /// smallest fit itself meets the cut-off. Mirror counts give two fits that are tied and not equal. With
    /// the cut-off at the higher of the two the pair does not fit, whichever of the two sites comes first.
    /// (With the shown site's fit at the cut-off, one of the two arrangements fits: review round 3.)
    #[test]
    fn the_cut_off_looks_at_the_smallest_fit_in_either_order_of_the_sites() {
        use crate::caller::rule_out::tail;
        let table = full_table();
        let (exact_counts, tokens) = exact(&table, "*2", "*4", 40);
        let fit = [("26,14", tail(&Model::AGREED, 26, 14, 1, 2)), ("14,26", tail(&Model::AGREED, 14, 26, 1, 2))];
        let (lower, lo, hi) = if fit[0].1 < fit[1].1 { (fit[0].0, fit[0].1, fit[1].1) } else { (fit[1].0, fit[1].1, fit[0].1) };
        // If this line fails, the two sums came out equal on this machine. Then this test cannot tell the
        // two rules apart here. It does not mean that the cut-off rule is broken.
        assert!(lo < hi && hi - lo <= 1e-9 * lo, "two fits that are tied and not equal: {lo:e} and {hi:e}");
        let at = |level: f64| Settings { model: Model { level, ..Model::AGREED }, use_scope: true, caller_sites: true };
        // g.42127941G>A stands before g.42130692G>A in the site file. The two sites change places.
        for (first, second) in [("26,14", "14,26"), ("14,26", "26,14")] {
            let mut raw = exact_counts.clone();
            raw.insert(S2851.to_string(), first.to_string());
            raw.insert(S100.to_string(), second.to_string());
            // A cut-off at the higher of the two fits: the pair's smallest fit is below it, in either order.
            let b = run_with(&table, &facts("*2/*4", &tokens, &raw), &at(hi));
            assert_eq!(b["Call"][0]["On_list"], serde_json::json!(false), "{first} then {second}");
            let want = if first == lower { S2851 } else { S100 };
            let sites: Vec<&str> = b["Call"][0]["Fails_at"].as_array().unwrap().iter().map(|r| r["Site"].as_str().unwrap()).collect();
            assert_eq!(sites, [want], "{first} then {second}");
            // A cut-off at the lower of the two: the pair fits, in either order.
            let b = run_with(&table, &facts("*2/*4", &tokens, &raw), &at(lo));
            assert_eq!(b["Call"][0]["On_list"], serde_json::json!(true), "{first} then {second}");
        }
    }

    /// Today's call is `*1/*2;*1/*3`: one copy at A (first option) or one copy at B (second). The call's set
    /// of copy counts at a site is the union over its on-list options: {0, 1} at A and at B.
    #[test]
    fn a_call_with_two_options_is_compared_with_both_together() {
        let none: Vec<String> = Vec::new();
        let (a, b_site) = (S2851, S100);
        let table: HashMap<String, String> = [("*1", "NA"), ("*2", a), ("*3", b_site)]
            .into_iter()
            .map(|(allele, row)| (allele.to_string(), row.to_string()))
            .collect();
        let raw = flat(30, &[(a, "1,3"), (b_site, "1,3")]);
        let b = run(&table, &facts("*1/*2;*1/*3", &none, &raw));
        assert_eq!(names(&b["Fits"]), ["*1/*1", "*1/*2", "*1/*3", "*2/*2", "*2/*3", "*3/*3"]);
        // One table pair per diplotype: no sub-allele is in play.
        assert_eq!((b["Pairs_fit"].as_u64(), &b["Call_on_list"]), (Some(6), &serde_json::json!(true)));
        let d = b["Described"].as_array().unwrap();
        let is_call: Vec<bool> = d.iter().map(|entry| entry["Is_call"].as_bool().unwrap()).collect();
        assert_eq!(is_call, [false, true, true, false, false, false]);
        // `*2/*2` has two copies at A, the call 0 or 1: certain to differ at A, whichever option is real.
        for (i, site) in [(3, a), (5, b_site)] {
            let differs = d[i]["Differs_from_call"].as_array().unwrap();
            assert_eq!(differs.len(), 1);
            assert_eq!(
                (&differs[0]["Site"], &differs[0]["Copies"], &differs[0]["Copies_call"]),
                (&serde_json::json!(site), &serde_json::json!([2]), &serde_json::json!([0, 1]))
            );
        }
        // `*1/*1` differs from the first option at A and from the second at B. So it does differ from the
        // call, but at no one site for certain: nothing is listed. The same holds for `*2/*3`.
        assert_eq!(d[0]["Differs_from_call"], serde_json::json!([]));
        assert_eq!(d[4]["Differs_from_call"], serde_json::json!([]));
    }

    /// A site the caller's strand test emptied says so, and is judged on its raw count all the same (choice O4).
    #[test]
    fn a_masked_site_says_so() {
        let table = full_table();
        let (mut raw, tokens) = exact(&table, "*2", "*4", 40);
        raw.insert(SITE.to_string(), "40,0".to_string());
        let masked = vec![(SITE.to_string(), "strand_bias_all".to_string())];
        let mut f = facts("*2/*4", &tokens, &raw);
        f.masked = &masked;
        let b = run(&table, &f);
        assert_eq!(b["Status"], "none_fits");
        let fail = &b["Call"][0]["Fails_at"][0];
        assert_eq!(site_keys(fail), ["Site", "Raw", "Alt", "Ref", "Of", "Fit", "Called", "Masked", "Copies"]);
        assert_eq!((&fail["Site"], &fail["Masked"]), (&serde_json::json!(SITE), &serde_json::json!("strand_bias_all")));
        assert_eq!(b["Sites_masked"], serde_json::json!([{"Site": SITE, "By": "strand_bias_all"}]));
        // Without the mark the same counts give the same status: the mark changes no fit.
        let plain = run(&table, &facts("*2/*4", &tokens, &raw));
        assert_eq!(plain["Status"], "none_fits");
        assert_eq!(plain["Call"][0]["Fails_at"][0]["Masked"], serde_json::Value::Null);
        assert_eq!(plain["Sites_masked"], serde_json::json!([]));
    }

    /// A made-up table of three rows. `*1.002` folds into `*1`, so `*1`+`*2` and `*1.002`+`*2` are two table
    /// pairs of the diplotype `*1/*2`, walked in that order.
    fn three_rows(star1: &[&str], star1_002: &[&str], star2: &[&str]) -> HashMap<String, String> {
        let join = |v: &[&str]| if v.is_empty() { "NA".to_string() } else { v.join("_") };
        [("*1", join(star1)), ("*1.002", join(star1_002)), ("*2", join(star2))]
            .into_iter()
            .map(|(a, k)| (a.to_string(), k))
            .collect()
    }

    /// Which table pair of a diplotype is shown: the one with the highest worst fit, and of tied ones the
    /// first in walk order (choice O15). `S2851` stands before `S100` in the site file.
    #[test]
    fn the_best_pair_of_a_diplotype_and_its_ties() {
        let none: Vec<String> = Vec::new();
        // In `t1` the first pair of `*1/*2` (`*1`+`*2`) has its worst site at S100 and the second
        // (`*1.002`+`*2`) at S2851. In `t2` it is the other way round.
        let t1 = three_rows(&[], &[S2851, S100], &[S100]);
        let t2 = three_rows(&[S2851, S100], &[], &[S100]);
        let weakest = |table: &HashMap<String, String>, c1: &str, c2: &str| -> serde_json::Value {
            let raw = flat(30, &[(S2851, c1), (S100, c2)]);
            let b = run(table, &facts("*1/*2", &none, &raw));
            assert_eq!(names(&b["Fits"]), ["*1/*1", "*1/*2", "*2/*2"]);
            assert_eq!((b["Pairs_tested"].as_u64(), b["Pairs_fit"].as_u64()), (Some(6), Some(4)));
            let described = b["Described"].as_array().unwrap();
            let call = described.iter().find(|d| d["Is_call"] == serde_json::json!(true)).expect("the call is described");
            call["Weakest_site"].clone()
        };
        // Mirror counts: the two pairs' worst fits are equal on paper. The first pair in walk order is shown,
        // whichever of the two comes out larger in the last digits. (With the real `rule_out::tail`, `5,25`
        // comes out smaller than `25,5`; in the second program it is the other way round. So a plain maximum
        // fails one of the two tables in each program.)
        let w = weakest(&t1, "5,25", "25,5");
        assert_eq!((&w["Site"], &w["Raw"], &w["Copies"]), (&serde_json::json!(S100), &serde_json::json!("25,5"), &serde_json::json!(1)));
        assert!(close(&w["Fit"][1], 0.007451843067882385));
        let w = weakest(&t2, "5,25", "25,5");
        assert_eq!((&w["Site"], &w["Raw"], &w["Copies"]), (&serde_json::json!(S2851), &serde_json::json!("5,25"), &serde_json::json!(1)));
        // Not tied: the pair with the higher worst fit is shown, here the second in walk order.
        let w = weakest(&t1, "4,26", "27,3");
        assert_eq!((&w["Site"], &w["Raw"], &w["Copies"]), (&serde_json::json!(S2851), &serde_json::json!("4,26"), &serde_json::json!(1)));
        assert!(close(&w["Fit"][1], 0.002505207850369804));
    }

    /// Which table pair of a call that is not on the list is shown in `Fails_at`: of the pairs that pass the
    /// read-pair step (of all pairs, when none does), the one with the highest worst fit; of tied ones the
    /// first in walk order.
    #[test]
    fn the_failing_pair_of_the_call_and_its_ties() {
        const CS: &str = "g.42126938C>T";
        let none: Vec<String> = Vec::new();
        let fails_of = |table: &HashMap<String, String>, c1: &str, c2: &str| -> (Vec<(String, u64, u64, u64)>, serde_json::Value) {
            let raw = flat(40, &[(S2851, c1), (S100, c2)]);
            let b = run(table, &facts("*1/*2", &none, &raw));
            assert_eq!(names(&b["Fits"]), ["*2/*2"]);
            assert_eq!(b["Call_on_list"], serde_json::json!(false));
            (fails(&b["Call"][0]), b["Call"][0]["Fails_at_caller_sites"].clone())
        };
        let t1 = three_rows(&[], &[S2851, S100], &[S100]);
        let t2 = three_rows(&[S2851, S100], &[], &[S100]);
        let empty = serde_json::json!([]);
        // Mirror counts, both pairs fail: tied, so the first pair in walk order is shown.
        assert_eq!(fails_of(&t1, "2,40", "40,2"), (vec![(S100.to_string(), 40, 2, 1)], empty.clone()));
        assert_eq!(fails_of(&t2, "2,40", "40,2"), (vec![(S2851.to_string(), 2, 40, 1)], empty.clone()));
        // Not tied: the pair that comes closest (the higher worst fit) is shown, here the second in walk order.
        assert_eq!(fails_of(&t1, "3,37", "39,1"), (vec![(S2851.to_string(), 3, 37, 1)], empty.clone()));
        // A pair that passes the read-pair step goes before one that does not, also when its fit is lower.
        let only_first_passes = three_rows(&[], &[S2851, S100, CS], &[S100]);
        assert_eq!(fails_of(&only_first_passes, "3,37", "39,1"), (vec![(S100.to_string(), 39, 1, 1)], empty.clone()));
        // When no pair passes that step, all are looked at, and the block shows both kinds of failure.
        let none_passes = three_rows(&[CS], &[S2851, S100, CS], &[S100]);
        assert_eq!(
            fails_of(&none_passes, "3,37", "39,1"),
            (vec![(S2851.to_string(), 3, 37, 1)], serde_json::json!([{"Site": CS, "Raw": null, "Copies": 1, "Called": 0}]))
        );
    }

    /// `*1`+`*32` and `*27`+`*41` carry the same variants. Read counts cannot tell them apart.
    #[test]
    fn the_same_variants_split_differently_are_one_group() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        let b = run(&table, &facts("*1/*32", &tokens, &raw));
        assert_eq!(b["Fits"].as_array().unwrap().len(), 14);
        assert_eq!(b["Fit_before_caller_sites"], 51);
        assert_eq!(
            b["Same_variants"],
            serde_json::json!([{"Diplotypes": ["*1/*32", "*27/*41", "*119/*162"], "Printed_by_caller": ["*1/*32"]}])
        );
        assert_eq!(b["Call_narrowed_by"], "none_recorded");
        assert_eq!(b["Described"][1]["Diplotype"], "*27/*41");
        assert_eq!(b["Described"][1]["Differs_from_call"], serde_json::json!([]));
        assert_eq!(b["Described"][1]["Separation"], "same_variants");
        assert!(b["Described"][0].get("Separation").is_none(), "the call itself has no Separation");
        assert!(b["Described"][2].get("Separation").is_none(), "a diplotype with a differing site has no Separation");

        for (resolved_by, call_info, want) in [
            (Some("fragment_phase"), None, "read_backed_phasing"),
            (Some("resolver"), None, "resolver"),
            (None, Some("pick_common_allele"), "rare_allele_rule"),
            (Some("resolver"), Some("pick_common_allele"), "resolver"),
        ] {
            let mut f = facts("*1/*32", &tokens, &raw);
            f.resolved_by = resolved_by;
            f.call_info = call_info;
            let b = run(&table, &f);
            // The step is named for the call as a whole. No group claims it (choice O2).
            assert_eq!(b["Call_narrowed_by"], want);
            assert_eq!(site_keys(&b["Same_variants"][0]), ["Diplotypes", "Printed_by_caller"]);
        }
        // The caller printed two of the three.
        let both = run(&table, &facts("*1/*32;*27/*41", &tokens, &raw));
        assert_eq!(both["Same_variants"][0]["Printed_by_caller"], serde_json::json!(["*1/*32", "*27/*41"]));
        // The caller printed none of them.
        let other = run(&table, &facts("*2/*4", &tokens, &raw));
        assert_eq!(other["Same_variants"][0]["Printed_by_caller"], serde_json::json!([]));
        assert_eq!(other["Call_narrowed_by"], "none_recorded");
    }

    /// One option of the call is on the list and one is not. The comparison uses the one that is on it, so a
    /// diplotype with the same variants as that option still says `same_variants` (choice O9).
    #[test]
    fn one_option_on_the_list_is_enough_for_separation() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        let b = run(&table, &facts("*1/*32;*2/*4", &tokens, &raw));
        assert_eq!(b["Call_on_list"], serde_json::json!(false));
        assert_eq!((&b["Call"][0]["On_list"], &b["Call"][1]["On_list"]), (&serde_json::json!(true), &serde_json::json!(false)));
        assert_eq!(b["Described"][0]["Diplotype"], "*1/*32");
        assert_eq!(b["Described"][0]["Is_call"], serde_json::json!(true));
        assert!(b["Described"][0].get("Separation").is_none(), "the call option itself has no Separation");
        assert_eq!(b["Described"][1]["Diplotype"], "*27/*41");
        assert_eq!(b["Described"][1]["Differs_from_call"], serde_json::json!([]));
        assert_eq!(b["Described"][1]["Separation"], "same_variants");
        assert_eq!(
            b["Same_variants"],
            serde_json::json!([{"Diplotypes": ["*1/*32", "*27/*41", "*119/*162"], "Printed_by_caller": ["*1/*32"]}])
        );
    }

    /// The phenotype shown is the caller's own, from the same functions the record's phenotype comes from.
    #[test]
    fn the_phenotype_is_the_callers_own() {
        use crate::phenotype::{clinical_equivalence, match_phenotype};
        let none: Vec<String> = Vec::new();
        let func = function_table();
        let raw = flat(28, &[(S100, "22,4"), (S1847, "14,13"), (S2851, "13,15"), (S4181, "28,0")]);
        let b = run(&tiny_table(), &facts("*4/*65", &none, &raw));
        for d in b["Described"].as_array().unwrap() {
            let p = &match_phenotype(d["Diplotype"].as_str(), &func)[0];
            assert_eq!(d["Activity_score"], p.total_activity.as_str());
            assert_eq!(d["Predicted_phenotype"], p.predicted_phenotype.as_str());
        }
        let all = match_phenotype(Some("*2/*4;*4/*65"), &func);
        assert_eq!(b["Phenotype_of_listed"], clinical_equivalence(&all).0.as_str());
        assert_ne!(b["Phenotype_of_listed"], "n/a");

        let raw = flat(30, &[(S100, "15,15"), (S1847, "14,16"), (S2851, "16,14"), (S4181, "30,0")]);
        let one = run(&tiny_table(), &facts("*2/*4", &none, &raw));
        assert_eq!(one["Phenotype_of_listed"], "n/a");
        let raw = flat(30, &[(S100, "0,30"), (S1847, "15,15"), (S2851, "0,30"), (S4181, "0,30")]);
        assert_eq!(run(&tiny_table(), &facts("*1/*4", &none, &raw))["Phenotype_of_listed"], "n/a");
    }

    /// With more than ten fits, `Phenotype_of_listed` covers every entry of `Fits`, not only the ten described.
    /// A made-up table of eleven rows without variants, so every pair fits (66 diplotypes). The first ten in
    /// `Fits` order are `*1` with a normal-function allele; `*1/*100` (no function) is the eleventh.
    #[test]
    fn the_phenotype_of_listed_covers_the_diplotypes_not_described() {
        use crate::phenotype::{clinical_equivalence, match_phenotype};
        let func = function_table();
        let table: HashMap<String, String> = ["*1", "*2", "*27", "*33", "*34", "*35", "*39", "*45", "*46", "*48", "*100"]
            .iter()
            .map(|a| (a.to_string(), "NA".to_string()))
            .collect();
        let none: Vec<String> = Vec::new();
        let raw = flat(30, &[]);
        let b = run(&table, &facts("*1/*1", &none, &raw));
        let fits = names(&b["Fits"]);
        assert_eq!((fits.len(), b["Not_described"].as_u64()), (66, Some(56)));
        let of = |names: &[String]| clinical_equivalence(&match_phenotype(Some(&names.join(";")), &func)).0;
        // The case tells the two apart, so the test catches a block that looks at the ten only.
        assert_eq!(of(&described(&b)), "same_effect");
        assert_eq!(of(&fits), "different_effect");
        assert_eq!(b["Phenotype_of_listed"], "different_effect");
    }

    /// `Differs_from_call` lists only the sites where the two differ whatever their sub-alleles. Here `*2`
    /// and `*2.002` are two rows of one main allele: one carries A, the other B. So today's call `*2/*3` is
    /// (A, B) = (1, 0) or (0, 1), and `*3/*4` is (0, 0): the two differ at A or at B, both with reads, and
    /// neither site is listed. The block must not say that the two differ only where it lists a site.
    #[test]
    fn a_difference_that_depends_on_the_sub_allele_is_not_listed_and_not_denied() {
        let none: Vec<String> = Vec::new();
        let (a, b_site, u, d) = (S2851, S100, S1847, S4181);
        let table: HashMap<String, String> =
            [("*2", format!("{a}_{d}")), ("*2.002", format!("{b_site}_{d}")), ("*3", "NA".to_string()), ("*4", format!("{u}_{d}"))]
                .into_iter()
                .map(|(allele, row)| (allele.to_string(), row))
                .collect();
        let block_with = |u_count: &str| -> serde_json::Value {
            let raw = flat(30, &[(a, "5,25"), (b_site, "5,25"), (u, u_count), (d, "15,15")]);
            let b = run(&table, &facts("*2/*3", &none, &raw));
            assert_eq!(names(&b["Fits"]), ["*2/*3", "*3/*4"]);
            assert_eq!((b["Pairs_fit"].as_u64(), &b["Call_on_list"]), (Some(3), &serde_json::json!(true)));
            assert_eq!((&b["Described"][0]["Is_call"], &b["Described"][1]["Diplotype"]), (&serde_json::json!(true), &serde_json::json!("*3/*4")));
            let differs = b["Described"][1]["Differs_from_call"].as_array().unwrap();
            assert_eq!(differs.len(), 1);
            assert_eq!(
                (&differs[0]["Site"], &differs[0]["Copies"], &differs[0]["Copies_call"]),
                (&serde_json::json!(u), &serde_json::json!([1]), &serde_json::json!([0]))
            );
            b
        };
        // U has no read; A and B have reads. The block says what it knows: the one certain site has no reads.
        let b = block_with("0,0");
        assert_eq!(b["Described"][1]["Separation"], "no_reads_at_listed_sites");
        assert_eq!(
            b["In_words"],
            "2 diplotypes fit. Today's call *2/*3 is on the list. The one site where *3/*4 is certain to differ from it is g.42128945C>T, which has no reads."
        );
        // U has reads that fit both counts. The same wording, with the counts.
        let b = block_with("5,25");
        assert!(b["Described"][1].get("Separation").is_none(), "the listed site has reads: no Separation");
        assert_eq!(
            b["In_words"],
            "2 diplotypes fit. Today's call *2/*3 is on the list. The one site where *3/*4 is certain to differ from it is g.42128945C>T: 5 alt / 25 ref."
        );
        // The other way round: today's call is `*3/*4`. `*2/*3` has 0 or 1 copy at A and at B, the call 0 at
        // both. The sets share the 0, so neither site is listed: a site is listed only when they share no
        // value.
        let raw = flat(30, &[(a, "5,25"), (b_site, "5,25"), (u, "5,25"), (d, "15,15")]);
        let b = run(&table, &facts("*3/*4", &none, &raw));
        assert_eq!(
            (&b["Described"][0]["Diplotype"], &b["Described"][0]["Is_call"]),
            (&serde_json::json!("*2/*3"), &serde_json::json!(false))
        );
        let differs = b["Described"][0]["Differs_from_call"].as_array().unwrap();
        assert_eq!(differs.len(), 1);
        assert_eq!(
            (&differs[0]["Site"], &differs[0]["Copies"], &differs[0]["Copies_call"]),
            (&serde_json::json!(u), &serde_json::json!([0]), &serde_json::json!([1]))
        );
    }

    /// `no_reads_at_listed_sites` needs every listed site to be without a read. A site with reads and no alt
    /// read is a site with reads.
    #[test]
    fn no_reads_means_no_read_at_every_listed_site() {
        let none: Vec<String> = Vec::new();
        let (a, b_site) = (S2851, S100);
        let table_of = |row: String| -> HashMap<String, String> {
            [("*1".to_string(), "NA".to_string()), ("*2".to_string(), row)].into_iter().collect()
        };
        // One listed site, with reads and no alt read: no `Separation`, and the sentence gives the counts.
        let raw = flat(30, &[(a, "0,6")]);
        let b = run(&table_of(a.to_string()), &facts("*1/*2", &none, &raw));
        assert_eq!(names(&b["Fits"]), ["*1/*1", "*1/*2"]);
        let differs = b["Described"][0]["Differs_from_call"].as_array().unwrap();
        assert_eq!(differs.len(), 1);
        assert_eq!(
            (&differs[0]["Site"], &differs[0]["Alt"], &differs[0]["Ref"]),
            (&serde_json::json!(a), &serde_json::json!(0), &serde_json::json!(6))
        );
        assert!(b["Described"][0].get("Separation").is_none(), "the listed site has reads: no Separation");
        assert_eq!(
            b["In_words"],
            "2 diplotypes fit. Today's call *1/*2 is on the list. The one site where *1/*1 is certain to differ from it is g.42127941G>A: 0 alt / 6 ref."
        );
        // Two listed sites, one without reads and one with. Not every listed site is without reads, so there
        // is no `Separation`. And there is not one site to name, so there is no last sentence.
        let raw = flat(30, &[(a, "0,0"), (b_site, "0,6")]);
        let b = run(&table_of(format!("{a}_{b_site}")), &facts("*1/*2", &none, &raw));
        assert_eq!(names(&b["Fits"]), ["*1/*1", "*1/*2"]);
        let differs = b["Described"][0]["Differs_from_call"].as_array().unwrap();
        assert_eq!(differs.len(), 2);
        assert_eq!((&differs[0]["Site"], &differs[1]["Site"]), (&serde_json::json!(a), &serde_json::json!(b_site)));
        assert!(b["Described"][0].get("Separation").is_none(), "one of the two listed sites has reads: no Separation");
        assert_eq!(b["In_words"], "2 diplotypes fit. Today's call *1/*2 is on the list.");
    }

    /// The made-up call with two options of Task 5. `*1/*1` differs from each option at another site, so no
    /// site is listed for it. Its entry says `no_single_site`. It does not say `same_variants`.
    #[test]
    fn no_single_site_when_the_site_depends_on_the_option() {
        let none: Vec<String> = Vec::new();
        let (a, b_site) = (S2851, S100);
        let table: HashMap<String, String> = [("*1", "NA"), ("*2", a), ("*3", b_site)]
            .into_iter()
            .map(|(allele, row)| (allele.to_string(), row.to_string()))
            .collect();
        let raw = flat(30, &[(a, "1,3"), (b_site, "1,3")]);
        let b = run(&table, &facts("*1/*2;*1/*3", &none, &raw));
        let d = b["Described"].as_array().unwrap();
        assert_eq!((&d[0]["Diplotype"], &d[0]["Separation"]), (&serde_json::json!("*1/*1"), &serde_json::json!("no_single_site")));
        assert_eq!((&d[4]["Diplotype"], &d[4]["Separation"]), (&serde_json::json!("*2/*3"), &serde_json::json!("no_single_site")));
        for i in [1, 2, 3, 5] {
            assert!(d[i].get("Separation").is_none(), "entry {i} is a call option or has a listed site with reads");
        }
        assert_eq!(b["Same_variants"], serde_json::json!([]));
        assert_eq!(b["In_words"], "6 diplotypes fit. Today's call *1/*2;*1/*3 is on the list.");
    }

    #[test]
    fn the_sentence_in_words() {
        let none: Vec<String> = Vec::new();
        // The read-pair sentence, with the number that fitted before that step (choice O1).
        let before = |m: u32| format!(" Before the caller's own counts at the three read-pair sites were applied, {m} fit.");
        let raw = flat(28, &[(S100, "22,4"), (S1847, "14,13"), (S2851, "13,15"), (S4181, "28,0")]);
        let b = run(&tiny_table(), &facts("*4/*65", &none, &raw));
        assert_eq!(
            b["In_words"],
            "2 diplotypes fit. Today's call *4/*65 is on the list. The one site where *2/*4 is certain to differ from it is g.42130692G>A: 22 alt / 4 ref."
        );
        assert!(b["Described"][0].get("Separation").is_none(), "the listed site has reads: no Separation");
        // The same two fit when the site has no read at all. Both the sentence and the entry say that the
        // listed site has no reads.
        let raw = flat(28, &[(S100, "0,0"), (S1847, "14,13"), (S2851, "13,15"), (S4181, "28,0")]);
        let b = run(&tiny_table(), &facts("*4/*65", &none, &raw));
        assert_eq!(names(&b["Fits"]), ["*2/*4", "*4/*65"]);
        assert_eq!(b["Described"][0]["Differs_from_call"][0]["Site"], S100);
        assert_eq!(b["Described"][0]["Separation"], "no_reads_at_listed_sites");
        assert!(b["Described"][1].get("Separation").is_none(), "the call itself has no Separation");
        assert_eq!(
            b["In_words"],
            "2 diplotypes fit. Today's call *4/*65 is on the list. The one site where *2/*4 is certain to differ from it is g.42130692G>A, which has no reads."
        );
        let raw = flat(30, &[(S100, "0,30"), (S1847, "15,15"), (S2851, "0,30"), (S4181, "0,30")]);
        assert_eq!(
            run(&tiny_table(), &facts("*1/*4", &none, &raw))["In_words"],
            "Today's call *1/*4 is not on the list. No diplotype in the table fits the read counts."
        );
        let table = full_table();
        let (raw, tokens) = exact(&table, "*2", "*4", 40);
        assert_eq!(
            run(&table, &facts("*2/*4", &tokens, &raw))["In_words"],
            format!("8 diplotypes fit.{} Today's call *2/*4 is on the list.", before(9))
        );
        assert_eq!(
            run(&table, &facts("*2/*4;*1/*1", &tokens, &raw))["In_words"],
            format!("Today's call *2/*4;*1/*1 is only partly on the list. 8 diplotypes fit.{}", before(9))
        );
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        assert_eq!(
            run(&table, &facts("*2/*4", &tokens, &raw))["In_words"],
            format!("Today's call *2/*4 is not on the list. 14 diplotypes fit.{}", before(51))
        );
        assert_eq!(
            run(&table, &facts("*1/*32;*27/*41", &tokens, &raw))["In_words"],
            format!("14 diplotypes fit.{} Today's call *1/*32;*27/*41 is on the list.", before(51))
        );
        assert_eq!(
            run(&table, &facts("*1/*32;*2/*4", &tokens, &raw))["In_words"],
            format!("Today's call *1/*32;*2/*4 is only partly on the list. 14 diplotypes fit.{}", before(51))
        );
        // One is left, and it rests on the caller's count at a read-pair site: the sentence says so.
        let (raw, tokens) = exact(&table, "*27", "*27", 40);
        assert_eq!(
            run(&table, &facts("*27/*27", &tokens, &raw))["In_words"],
            format!("One diplotype fits: *27/*27.{} Today's call *27/*27 is on the list.", before(95))
        );
        // The caller's count at a read-pair site is one no table pair has: the step removes all 95. The
        // sentence must not say that the reads fit none: they fit 95.
        let (raw, tokens) = exact(&table, "*1", "*27", 40);
        let three = [tokens.clone(), tokens.clone(), tokens.clone()].concat();
        let b = run(&table, &facts("*1/*27", &three, &raw));
        assert_eq!(b["Status"], "none_fits");
        assert_eq!(b["Fit_before_caller_sites"], 95);
        assert_eq!(
            b["In_words"],
            format!(
                "Today's call *1/*27 is not on the list. No diplotype in the table fits the read counts together with the caller's own counts at the three read-pair sites.{}",
                before(95)
            )
        );
        // With the read-pair step off (controls only) there is no such sentence.
        assert_eq!(
            run_with(&table, &facts("*1/*1", &none, &raw), &PANEL_ONLY)["In_words"],
            "95 diplotypes fit. Today's call *1/*1 is on the list."
        );
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        let mut f = facts("*1/*2x2", &tokens, &raw);
        f.view.total_cn = Some(5);
        f.view.cnv_group = Some("cn3");
        assert_eq!(run(&table, &f)["In_words"], "No list: total_cn, cnv_group.");
        assert_eq!(no_list(vec!["internal_error: boom".to_string()])["In_words"], "No list: internal_error: boom.");
        // No call at all can reach the block only with the scope switch off (controls): no call sentence.
        let (raw, tokens) = exact(&table, "*2", "*4", 40);
        let mut f = facts("*2/*4", &tokens, &raw);
        f.view.genotype = None;
        let off = Settings { model: Model::AGREED, use_scope: false, caller_sites: true };
        let b = run_with(&table, &f, &off);
        assert_eq!(b["In_words"], format!("8 diplotypes fit.{}", before(9)));
        assert_eq!(b["Call"], serde_json::json!([]));
        assert_eq!(b["Call_on_list"], serde_json::json!(false));
        assert_eq!(b["Call_narrowed_by"], "none_recorded");
    }

    #[test]
    fn the_block_has_exactly_the_agreed_keys_in_order() {
        let table = full_table();
        let (raw, tokens) = exact(&table, "*1", "*32", 40);
        let b = run(&table, &facts("*1/*32", &tokens, &raw));
        assert_eq!(
            site_keys(&b),
            [
                "Status", "Note", "In_words", "Shape", "Cut_off", "Model", "Pairs_tested", "Pairs_fit",
                "Fit_before_caller_sites", "Fits", "Call_on_list", "Call", "Call_narrowed_by", "Described",
                "Not_described", "Phenotype_of_listed", "Same_variants", "Caller_sites", "Sites_judged",
                "Sites_no_reads", "Sites_masked", "No_counts",
            ]
        );
        assert_eq!(site_keys(&b["Same_variants"][0]), ["Diplotypes", "Printed_by_caller"]);
        assert_eq!(
            site_keys(&b["Described"][0]),
            ["Diplotype", "Is_call", "Activity_score", "Predicted_phenotype", "Weakest_site", "Differs_from_call"]
        );
        assert_eq!(
            site_keys(&b["Described"][1]),
            ["Diplotype", "Is_call", "Activity_score", "Predicted_phenotype", "Weakest_site", "Differs_from_call", "Separation"]
        );
        assert_eq!(site_keys(&no_list(vec!["genotype".to_string()])), ["Status", "Note", "In_words", "Reason"]);
    }
}
