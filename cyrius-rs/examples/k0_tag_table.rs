//! Gate K0 for `docs/superpowers/plans/2026-11-11-k0-tag-table-check.md`.
//!
//! Does a structure tag fix the copy numbers per zone? Runs the real tag picker
//! (`get_cnvtag`) over made-up zone values and compares what it worked from with the
//! fixed table (`CNVTAG_ENTRIES`, read through `cnvtag_lookup_table`). Reads no sample
//! data and changes nothing in `src/`. The checks C0-C5 and their decision rules are in
//! the gate record.
//!
//! Usage:
//!   cargo run --release --example k0_tag_table -- <out_dir>

use cyrius_rs::caller::call_variants::{cnvtag_lookup_table, CNV_ACCEPTED};
use cyrius_rs::caller::cnv_hybrid::get_cnvtag;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;

/// Rows of `data/CYP2D6_SNP_38.txt`.
const N_SITES: usize = 117;
/// Zone bounds by site index, as in `cnv_hybrid.rs:3-6`. Sites [0,3) are not read.
const ZONE_BOUNDS: [(usize, usize); 4] = [(3, 9), (9, 40), (40, 74), (74, N_SITES)];
const ZONE_NAMES: [&str; 4] = ["exon9", "[9,40)", "[40,74)", "upstream"];
const MAX_TOTAL: u32 = 10;
const MAX_ZONE: u32 = 10;
const MAX_EXON9_CALL: u32 = 8;
/// C5 reports shapes inside this range only.
const C5_MAX_TOTAL: u32 = 8;
const C5_MAX_ZONE: u32 = 6;

type Zone = Option<u32>;

/// `total_cn` plus the four zone values the picker RETURNED.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Vector {
    total: u32,
    zones: [Zone; 4],
}

impl Vector {
    fn complete(&self) -> bool {
        self.zones.iter().all(Option::is_some)
    }

    fn show(&self) -> String {
        let z: Vec<String> = self
            .zones
            .iter()
            .map(|z| z.map_or("-".to_string(), |v| v.to_string()))
            .collect();
        format!("T={} ({})", self.total, z.join(","))
    }

    fn empty_zones(&self) -> String {
        let names: Vec<&str> = self
            .zones
            .iter()
            .zip(ZONE_NAMES)
            .filter(|(z, _)| z.is_none())
            .map(|(_, n)| n)
            .collect();
        names.join(" + ")
    }
}

/// One row of the fixed table.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Row {
    total: u32,
    exon9: u32,
    middle: u32,
    upstream: u32,
}

impl Row {
    fn show(&self) -> String {
        format!("T={} ({},{},{})", self.total, self.exon9, self.middle, self.upstream)
    }
}

/// C1: total, exon 9 and upstream equal, and both middle zones equal the middle column.
fn agrees(v: &Vector, row: &Row) -> bool {
    v.total == row.total
        && v.zones[0] == Some(row.exon9)
        && v.zones[1] == Some(row.middle)
        && v.zones[2] == Some(row.middle)
        && v.zones[3] == Some(row.upstream)
}

/// Which fields of a complete vector differ from the row.
fn differences(v: &Vector, row: &Row) -> String {
    let mut d = Vec::new();
    if v.total != row.total {
        d.push(format!("total {} vs {}", v.total, row.total));
    }
    if v.zones[0] != Some(row.exon9) {
        d.push(format!("exon9 {} vs {}", show_zone(v.zones[0]), row.exon9));
    }
    if v.zones[1] != Some(row.middle) {
        d.push(format!("[9,40) {} vs middle {}", show_zone(v.zones[1]), row.middle));
    }
    if v.zones[2] != Some(row.middle) {
        d.push(format!("[40,74) {} vs middle {}", show_zone(v.zones[2]), row.middle));
    }
    if v.zones[3] != Some(row.upstream) {
        d.push(format!("upstream {} vs {}", show_zone(v.zones[3]), row.upstream));
    }
    d.join("; ")
}

fn show_zone(z: Zone) -> String {
    z.map_or("-".to_string(), |v| v.to_string())
}

/// 117 per-site calls where every site of a zone holds that zone's value.
fn sites(zones: [Zone; 4]) -> Vec<Option<u32>> {
    let mut s = vec![None; N_SITES];
    for (z, (lo, hi)) in zones.iter().zip(ZONE_BOUNDS) {
        for site in &mut s[lo..hi] {
            *site = *z;
        }
    }
    s
}

fn pick(total: u32, zones: [Zone; 4], exon9_call: Zone, spacer: Zone, raw: &[f64]) -> (Vector, Option<String>) {
    let (tag, c) = get_cnvtag(total, raw, &sites(zones), exon9_call, spacer);
    let returned = Vector {
        total,
        zones: [
            c.exon9_and_downstream,
            c.exon9_to_intron4,
            c.intron4_to_intron1,
            c.intron1_upstream,
        ],
    };
    (returned, tag)
}

fn choices(max: u32) -> Vec<Zone> {
    std::iter::once(None).chain((0..=max).map(Some)).collect()
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let out_dir = PathBuf::from(
        std::env::args()
            .nth(1)
            .ok_or("usage: k0_tag_table <out_dir>")?,
    );
    fs::create_dir_all(&out_dir)?;

    let raw = vec![0.0f64; N_SITES]; // `_raw_d6_cn` is not read by the picker
    let zone_choices = choices(MAX_ZONE);
    let exon9_call_choices = choices(MAX_EXON9_CALL);

    // ---- Arm E: zone values given directly (no spacer, no exon 9 call) ----
    let mut by_vector: BTreeMap<Vector, Option<String>> = BTreeMap::new();
    let mut calls_e = 0usize;
    let mut conflicts_e: Vec<(Vector, Option<String>, Option<String>)> = Vec::new();
    for total in 0..=MAX_TOTAL {
        for &e9 in &zone_choices {
            for &a in &zone_choices {
                for &b in &zone_choices {
                    for &u in &zone_choices {
                        let (v, tag) = pick(total, [e9, a, b, u], None, None, &raw);
                        calls_e += 1;
                        match by_vector.get(&v) {
                            Some(prev) if *prev != tag => conflicts_e.push((v, prev.clone(), tag)),
                            Some(_) => {}
                            None => {
                                by_vector.insert(v, tag);
                            }
                        }
                    }
                }
            }
        }
    }

    // ---- Arm S: the spacer path. Every (vector, tag) must already be in arm E ----
    let mut calls_s = 0usize;
    let mut seen_s: BTreeSet<(Vector, Option<String>)> = BTreeSet::new();
    let mut missing_s: BTreeSet<(Vector, Option<String>)> = BTreeSet::new();
    for total in 0..=MAX_TOTAL {
        for spacer in 0..=MAX_TOTAL {
            for &g in &exon9_call_choices {
                for &a in &zone_choices {
                    for &b in &zone_choices {
                        for &u in &zone_choices {
                            let (v, tag) = pick(total, [None, a, b, u], g, Some(spacer), &raw);
                            calls_s += 1;
                            if by_vector.get(&v) != Some(&tag) {
                                missing_s.insert((v, tag.clone()));
                            }
                            seen_s.insert((v, tag));
                        }
                    }
                }
            }
        }
    }
    let c0_ok = conflicts_e.is_empty() && missing_s.is_empty();

    // ---- Group arm E by tag ----
    let mut complete_by_tag: BTreeMap<String, Vec<Vector>> = BTreeMap::new();
    let mut partial_by_tag: BTreeMap<String, Vec<Vector>> = BTreeMap::new();
    for (v, tag) in &by_vector {
        if let Some(t) = tag {
            let target = if v.complete() { &mut complete_by_tag } else { &mut partial_by_tag };
            target.entry(t.clone()).or_default().push(*v);
        }
    }

    // ---- The fixed table, in its own order ----
    let lookup = cnvtag_lookup_table();
    let mut table: Vec<(String, Row)> = Vec::new();
    for tag in CNV_ACCEPTED {
        let r = lookup.get(tag).ok_or_else(|| format!("tag {tag} has no table row"))?;
        table.push((
            tag.to_string(),
            Row {
                total: r.total_cn,
                exon9: r.exon9_and_downstream,
                middle: r.exon9_to_intron1,
                upstream: r.intron1_upstream,
            },
        ));
    }

    // ---- The check must be able to fail: two made-up rows ----
    let (control_tag, control_vector) = complete_by_tag
        .iter()
        .find(|(t, _)| CNV_ACCEPTED.contains(&t.as_str()))
        .map(|(t, vs)| (t.clone(), vs[0]))
        .ok_or("no in-vocabulary tag came from a complete vector; nothing to control against")?;
    let good_row = Row {
        total: control_vector.total,
        exon9: control_vector.zones[0].unwrap_or(0),
        middle: control_vector.zones[1].unwrap_or(0),
        upstream: control_vector.zones[3].unwrap_or(0),
    };
    // The copied row is only a fair "good" control if the vector's two middle zones agree.
    let control_is_fair = control_vector.zones[1] == control_vector.zones[2];
    let bad_row = Row { exon9: good_row.exon9 + 1, ..good_row };
    let control_good = agrees(&control_vector, &good_row);
    let control_bad = agrees(&control_vector, &bad_row);

    // ---- C1, C3 ----
    let mut c1_lines = String::new();
    let mut disagreeing: Vec<String> = Vec::new();
    let mut dead: Vec<String> = Vec::new();
    for (tag, row) in &table {
        match complete_by_tag.get(tag) {
            None => {
                dead.push(tag.clone());
                writeln!(c1_lines, "| `{tag}` | {} | none | dead row | |", row.show())?;
            }
            Some(vs) => {
                let bad: Vec<&Vector> = vs.iter().filter(|v| !agrees(v, row)).collect();
                let shown: Vec<String> = vs.iter().map(Vector::show).collect();
                if bad.is_empty() {
                    writeln!(c1_lines, "| `{tag}` | {} | {} | agrees | |", row.show(), shown.join("; "))?;
                } else {
                    disagreeing.push(tag.clone());
                    let why: Vec<String> = bad
                        .iter()
                        .map(|v| format!("{}: {}", v.show(), differences(v, row)))
                        .collect();
                    writeln!(
                        c1_lines,
                        "| `{tag}` | {} | {} | **does not agree** | {} |",
                        row.show(),
                        shown.join("; "),
                        why.join(" / ")
                    )?;
                }
            }
        }
    }
    let n_disagree = disagreeing.len();
    let c1_outcome = match n_disagree {
        0 => "outcome 1: the table may be the source of what the call predicts",
        1..=6 => "outcome 2: the zone row stays, but it must predict from the picker's own returned vector, never from the table",
        _ => "outcome 3: a tag does not fix the zone copies well enough; the zone row is dropped and the design goes back to the owner",
    };

    // ---- C2: identical rows ----
    let mut by_row: BTreeMap<Row, Vec<String>> = BTreeMap::new();
    for (tag, row) in &table {
        by_row.entry(*row).or_default().push(tag.clone());
    }
    let collisions: Vec<(Row, Vec<String>)> = by_row.into_iter().filter(|(_, tags)| tags.len() > 1).collect();

    // ---- C4: tags given on incomplete evidence ----
    let mut c4_lines = String::new();
    let mut c4_tags_in_vocab = 0usize;
    for (tag, vs) in &partial_by_tag {
        let in_vocab = CNV_ACCEPTED.contains(&tag.as_str());
        if in_vocab {
            c4_tags_in_vocab += 1;
        }
        let mut patterns: BTreeMap<String, Vec<String>> = BTreeMap::new();
        for v in vs {
            patterns.entry(v.empty_zones()).or_default().push(v.show());
        }
        for (empty, shown) in patterns {
            writeln!(
                c4_lines,
                "| `{tag}` | {} | {empty} | {} |",
                if in_vocab { "yes" } else { "no" },
                shown.join("; ")
            )?;
        }
    }

    // ---- C5: shapes the picker names but the list refuses ----
    let in_c5_range = |v: &Vector| {
        v.total <= C5_MAX_TOTAL && v.zones.iter().all(|z| z.is_some_and(|x| x <= C5_MAX_ZONE))
    };
    let mut c5: BTreeMap<String, Vec<Vector>> = BTreeMap::new();
    for (tag, vs) in &complete_by_tag {
        if CNV_ACCEPTED.contains(&tag.as_str()) {
            continue;
        }
        let kept: Vec<Vector> = vs.iter().copied().filter(|v| in_c5_range(v)).collect();
        if !kept.is_empty() {
            c5.insert(tag.clone(), kept);
        }
    }
    let c5_vectors: usize = c5.values().map(Vec::len).sum();

    // ---- Counts for orientation ----
    let complete_in_range: Vec<&Vector> = by_vector.keys().filter(|v| in_c5_range(v)).collect();
    let upstream_ok = |v: &Vector| v.total >= 2 && v.zones[3] == Some(v.total - 2);
    let in_range_upstream_ok = complete_in_range.iter().filter(|v| upstream_ok(v)).count();
    let in_range_tagged_in_vocab = complete_in_range
        .iter()
        .filter(|v| by_vector[**v].as_deref().is_some_and(|t| CNV_ACCEPTED.contains(&t)))
        .count();
    let in_range_tagged_out = complete_in_range
        .iter()
        .filter(|v| by_vector[**v].as_deref().is_some_and(|t| !CNV_ACCEPTED.contains(&t)))
        .count();
    let in_range_upstream_ok_no_tag = complete_in_range
        .iter()
        .filter(|v| upstream_ok(v) && by_vector[**v].is_none())
        .count();

    // ---- vectors.tsv: every arm E vector that got a tag ----
    let mut tsv = String::from("total\texon9\tz9_40\tz40_74\tupstream\tcomplete\ttag\tin_vocabulary\n");
    for (v, tag) in &by_vector {
        if let Some(t) = tag {
            writeln!(
                tsv,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                v.total,
                show_zone(v.zones[0]),
                show_zone(v.zones[1]),
                show_zone(v.zones[2]),
                show_zone(v.zones[3]),
                v.complete(),
                t,
                CNV_ACCEPTED.contains(&t.as_str())
            )?;
        }
    }
    fs::write(out_dir.join("vectors.tsv"), &tsv)?;

    // ---- report.md ----
    let mut r = String::new();
    writeln!(r, "# K0 tag-table check: output\n")?;
    writeln!(r, "Gate record: `docs/superpowers/plans/2026-11-11-k0-tag-table-check.md`.")?;
    writeln!(r, "A vector is written `T=total (exon9,[9,40),[40,74),upstream)`; `-` is an empty zone.")?;
    writeln!(r, "A table row is written `T=total (exon9,middle,upstream)`.\n")?;

    writeln!(r, "## Runs\n")?;
    writeln!(r, "- arm E: {calls_e} calls, {} distinct returned vectors, {} with a tag", by_vector.len(), by_vector.values().filter(|t| t.is_some()).count())?;
    writeln!(r, "- arm S: {calls_s} calls, {} distinct (vector, tag) pairs", seen_s.len())?;
    writeln!(r, "- table rows: {}\n", table.len())?;

    writeln!(r, "## C0, reading check\n")?;
    writeln!(r, "- arm E vectors that got two different tags: {}", conflicts_e.len())?;
    writeln!(r, "- arm S pairs missing from arm E: {}", missing_s.len())?;
    writeln!(r, "- C0 {}\n", if c0_ok { "holds: the tag depends only on total_cn and the returned zone values" } else { "FAILS: stop, draw no other conclusion" })?;
    for (v, a, b) in conflicts_e.iter().take(20) {
        writeln!(r, "  - conflict {}: {:?} and {:?}", v.show(), a, b)?;
    }
    for (v, t) in missing_s.iter().take(20) {
        writeln!(r, "  - missing {} -> {:?}", v.show(), t)?;
    }

    writeln!(r, "## Control: the agreement test can fail\n")?;
    writeln!(r, "- control vector: `{control_tag}` {} (fair control: {control_is_fair})", control_vector.show())?;
    writeln!(r, "- against the row copied from it, {}: agrees = {control_good}", good_row.show())?;
    writeln!(r, "- against that row with exon 9 raised by 1, {}: agrees = {control_bad}\n", bad_row.show())?;

    writeln!(r, "## C1, does the table agree with the picker?\n")?;
    writeln!(r, "| tag | table row | complete vectors that give the tag | verdict | differences |")?;
    writeln!(r, "|---|---|---|---|---|")?;
    r.push_str(&c1_lines);
    writeln!(r, "\n**N_disagree = {n_disagree}** of {} tags: {}", table.len(), if disagreeing.is_empty() { "none".to_string() } else { disagreeing.join(", ") })?;
    writeln!(r, "\nC1 {c1_outcome}.\n")?;

    writeln!(r, "## C2, identical table rows\n")?;
    if collisions.is_empty() {
        writeln!(r, "None.\n")?;
    } else {
        for (row, tags) in &collisions {
            writeln!(r, "- {}: {}", row.show(), tags.join(", "))?;
        }
        writeln!(r)?;
    }

    writeln!(r, "## C3, dead rows\n")?;
    writeln!(r, "{}\n", if dead.is_empty() { "None: every table tag comes from at least one complete vector.".to_string() } else { dead.join(", ") })?;

    writeln!(r, "## C4, tags given when a zone is empty\n")?;
    writeln!(r, "Table tags given on a partial vector: {c4_tags_in_vocab} of {}.\n", table.len())?;
    writeln!(r, "| tag | in the list of 28 | empty zone(s) | vectors |")?;
    writeln!(r, "|---|---|---|---|")?;
    r.push_str(&c4_lines);
    writeln!(r)?;

    writeln!(r, "## C5, shapes the picker names but the list refuses\n")?;
    writeln!(r, "Range: total_cn <= {C5_MAX_TOTAL}, every zone <= {C5_MAX_ZONE}, complete vectors only.\n")?;
    writeln!(r, "{} tag names outside the list, from {c5_vectors} vectors.\n", c5.len())?;
    writeln!(r, "| tag outside the list | vectors |")?;
    writeln!(r, "|---|---|")?;
    for (tag, vs) in &c5 {
        let shown: Vec<String> = vs.iter().map(Vector::show).collect();
        writeln!(r, "| `{tag}` | {} |", shown.join("; "))?;
    }
    writeln!(r)?;

    writeln!(r, "## Counts in the C5 range\n")?;
    writeln!(r, "- complete vectors: {}", complete_in_range.len())?;
    writeln!(r, "- of those, upstream = total - 2: {in_range_upstream_ok}")?;
    writeln!(r, "- given a tag in the list: {in_range_tagged_in_vocab}")?;
    writeln!(r, "- given a tag outside the list (becomes a no-call): {in_range_tagged_out}")?;
    writeln!(r, "- upstream = total - 2 but no tag at all: {in_range_upstream_ok_no_tag}")?;

    fs::write(out_dir.join("report.md"), &r)?;
    print!("{r}");

    if !c0_ok {
        return Err("C0 failed".into());
    }
    if !control_is_fair || !control_good || control_bad {
        return Err("the control did not behave: the agreement test is not trustworthy".into());
    }
    Ok(())
}
