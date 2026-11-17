//! Evidence table.
//!
//! Pure core: frozen D43 constants, FNV-1a hash thinning, per-cell voter counts, z score
//! and the judged rule.
//!
//! BAM layer: the D6/D7 name sets per site (the crate's own counting, as in
//! `get_supporting_reads`), the gene-blind site names (as `gene_blind.site_names` of the
//! zone-noise experiment) and the control depth (as `gene_blind.control_depth`, i.e.
//! `samtools bedcov -g 0x200 -G 0x800` over the 50 `norm` rows).

use std::collections::{HashMap, HashSet};
use std::ops::RangeInclusive;

use rust_htslib::bam::{self, record::Cigar, Read};

use crate::depth_calling::snp_count::{get_reads_by_region, merge_reads};
use crate::depth_calling::utilities::{fetch_region, open_alignment_file_with_index};
use crate::types::SnpLookup;

/// Cells as 0-based inclusive row ranges of `CYP2D6_SNP_38.txt`.
pub const CELLS: &[(&str, RangeInclusive<usize>)] = &[
    ("A", 3..=8),
    ("B", 9..=39),
    ("C", 40..=73),
    ("D43", 74..=116),
    ("A1", 3..=6),
    ("A2", 7..=8),
    ("E", 83..=96),
];

const FNV_OFFSET: u64 = 0xcbf29ce484222325;
const FNV_PRIME: u64 = 0x100000001b3;
const DEPTH_TARGET: f64 = 30.0;

/// FNV-1a, 64 bit.
pub fn fnv1a64(data: &[u8]) -> u64 {
    let mut h = FNV_OFFSET;
    for &c in data {
        h = (h ^ c as u64).wrapping_mul(FNV_PRIME);
    }
    h
}

/// A name is kept iff (fnv1a64(name) >> 32) / 2^32 < q.
pub fn keep(name: &str, q: f64) -> bool {
    ((fnv1a64(name.as_bytes()) >> 32) as f64) / 4294967296.0 < q
}

/// q = min(1, 30 / depth); Err unless depth is finite and above 0.
pub fn thinning_q(depth: f64) -> Result<f64, String> {
    if !(depth > 0.0 && depth.is_finite()) {
        return Err(format!("control depth {depth:?}: need a finite value above 0"));
    }
    Ok((DEPTH_TARGET / depth).min(1.0))
}

/// (k, n) of one cell: k = CYP2D6 voters, n = CYP2D6 + CYP2D7 voters. Thinning is
/// decided per name before the vote; a == b is dropped.
pub fn cell_votes(
    d6: &[HashSet<String>],
    d7: &[HashSet<String>],
    sites: RangeInclusive<usize>,
    q: f64,
) -> (usize, usize) {
    let mut a: HashMap<&str, usize> = HashMap::new();
    let mut b: HashMap<&str, usize> = HashMap::new();
    for i in sites {
        for s in &d6[i] {
            *a.entry(s.as_str()).or_insert(0) += 1;
        }
        for s in &d7[i] {
            *b.entry(s.as_str()).or_insert(0) += 1;
        }
    }
    let names: HashSet<&str> = a.keys().chain(b.keys()).copied().collect();
    let (mut k, mut n) = (0usize, 0usize);
    for name in names {
        if !keep(name, q) {
            continue;
        }
        let ca = a.get(name).copied().unwrap_or(0);
        let cb = b.get(name).copied().unwrap_or(0);
        if ca > cb {
            k += 1;
            n += 1;
        } else if cb > ca {
            n += 1;
        }
    }
    (k, n)
}

/// z = (2k - n) / sqrt(n); None if n == 0 (a cell without voters has no z).
pub fn z_score(k: usize, n: usize) -> Option<f64> {
    if n == 0 {
        return None;
    }
    Some((2.0 * k as f64 - n as f64) / (n as f64).sqrt())
}

/// Frozen constants of cell D43, direction 1, parsed from the embedded file.
#[derive(Debug, Clone)]
pub struct Frozen {
    pub source_sha256: String,
    pub b_ref: f64,
    pub s_star: f64,
    pub cut: f64,
    pub n_gb_min: usize,
    pub n_gb_max: usize,
    pub voter_share_min: f64,
    pub depth_target: f64,
}

pub fn frozen() -> Frozen {
    const FILE: &str = "evidence_frozen_d43.json";
    let v: serde_json::Value = serde_json::from_str(crate::data::EVIDENCE_FROZEN_D43)
        .unwrap_or_else(|e| panic!("{FILE}: bad JSON: {e}"));
    // Floats are stored as strings and parsed with std (correctly rounded), so no
    // crate-wide serde_json feature is needed for bit-exact values.
    let f = |k: &str| {
        v[k].as_str()
            .unwrap_or_else(|| panic!("{FILE}: {k} must be a string"))
            .parse::<f64>()
            .unwrap_or_else(|e| panic!("{FILE}: bad float {k}: {e}"))
    };
    let u = |k: &str| {
        v[k].as_u64()
            .unwrap_or_else(|| panic!("{FILE}: missing integer {k}")) as usize
    };
    Frozen {
        source_sha256: v["source_sha256"]
            .as_str()
            .unwrap_or_else(|| panic!("{FILE}: missing source_sha256"))
            .to_string(),
        b_ref: f("b_ref"),
        s_star: f("s_star"),
        cut: f("cut"),
        n_gb_min: u("n_gb_min"),
        n_gb_max: u("n_gb_max"),
        voter_share_min: f("voter_share_min"),
        depth_target: f("depth_target"),
    }
}

/// (z', does_not_fit) with z' = (z - b_ref) / s_star and does_not_fit = |z'| > cut.
/// Returns None for n == 0 (no z).
pub fn judged_rule(k: usize, n: usize, f: &Frozen) -> Option<(f64, bool)> {
    let z = z_score(k, n)?;
    let zp = (z - f.b_ref) / f.s_star;
    Some((zp, zp.abs() > f.cut))
}

// ---------------------------------------------------------------- BAM layer

/// Rows of `CYP2D6_SNP_38.txt`; `CELLS` index into sets of this length.
pub const N_SITES: usize = 117;

/// Number of `norm` rows of `CYP2D6_region_38.bed`, and the length of each.
const N_NORM: usize = 50;
const NORM_LEN: i64 = 2000;

/// Records the control depth leaves out: `samtools bedcov` drops UNMAP 0x4, SECONDARY
/// 0x100, QCFAIL 0x200 and DUP 0x400 by default; `-g 0x200` takes QCFAIL back in and
/// `-G 0x800` adds SUPPLEMENTARY.
const DEPTH_EXCLUDE: u16 = 0x4 | 0x100 | 0x400 | 0x800;

/// Read names per site, one set per row of the site file.
pub type NameSets = Vec<HashSet<String>>;

/// Numbers of one cell: k and n of the vote at q, and `n_gb`, the distinct gene-blind
/// names over the cell's sites that pass `keep(name, q)`.
#[derive(Debug, Clone, PartialEq)]
pub struct CellNumbers {
    pub cell: &'static str,
    pub k: usize,
    pub n: usize,
    pub n_gb: usize,
}

/// Numbers of one BAM: control depth D, thinning q, per-cell numbers in `CELLS` order and
/// the count of D43 sites without a gene-blind read name at either locus.
#[derive(Debug, Clone, PartialEq)]
pub struct Numbers {
    pub depth: f64,
    pub q: f64,
    pub cells: Vec<CellNumbers>,
    pub sites_without_reads_d43: usize,
}

/// The contig name as the header has it: `name` if present, else `name` without `chr`
/// (as `gene_blind.header_contig`).
pub fn header_contig(header: &bam::HeaderView, name: &str) -> Option<String> {
    if header.tid(name.as_bytes()).is_some() {
        return Some(name.to_string());
    }
    let bare = name.strip_prefix("chr")?;
    header.tid(bare.as_bytes()).map(|_| bare.to_string())
}

/// The `norm` rows (5th column `norm`) of a region bed as (contig, start, end), 0-based
/// half-open. There must be 50, each 2000 bp (as `gene_blind.norm_rows`).
pub fn norm_rows(bed_text: &str) -> Result<Vec<(String, i64, i64)>, String> {
    let mut rows = Vec::new();
    for line in bed_text.lines() {
        if line.trim().is_empty()
            || line.starts_with('#')
            || line.starts_with("track")
            || line.starts_with("browser")
        {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() >= 5 && f[4] == "norm" {
            let s: i64 = f[1].parse().map_err(|e| format!("bed row {line:?}: start: {e}"))?;
            let e: i64 = f[2].parse().map_err(|e| format!("bed row {line:?}: end: {e}"))?;
            rows.push((f[0].to_string(), s, e));
        }
    }
    if rows.len() != N_NORM {
        return Err(format!("region bed: {} norm rows, expected {N_NORM}", rows.len()));
    }
    let bad = rows.iter().filter(|r| r.2 - r.1 != NORM_LEN).count();
    if bad > 0 {
        return Err(format!("region bed: {bad} norm row(s) not {NORM_LEN} bp long"));
    }
    Ok(rows)
}

/// Reference bases of one alignment inside [start, end): CIGAR M, =, X, D and N count
/// (bedcov without `-j`); I, S, H and P take no reference base.
fn ref_bases_in_row(pos: i64, cigar: &[Cigar], start: i64, end: i64) -> u64 {
    let mut rpos = pos;
    let mut sum = 0u64;
    for op in cigar {
        let len = match *op {
            Cigar::Match(l) | Cigar::Equal(l) | Cigar::Diff(l) | Cigar::Del(l) | Cigar::RefSkip(l) => {
                l as i64
            }
            _ => continue,
        };
        let a = rpos.max(start);
        let b = (rpos + len).min(end);
        if b > a {
            sum += (b - a) as u64;
        }
        rpos += len;
    }
    sum
}

/// Median of a non-empty slice of finite values; the mean of the two middle values when
/// the length is even (as `statistics.median`).
fn median(values: &[f64]) -> f64 {
    let mut v = values.to_vec();
    v.sort_by(|a, b| a.partial_cmp(b).expect("finite depths"));
    let m = v.len() / 2;
    if v.len() % 2 == 1 {
        v[m]
    } else {
        (v[m - 1] + v[m]) / 2.0
    }
}

/// D: median over the 50 `norm` rows of `bed_text` of (summed per-base depth / row length),
/// counted like `samtools bedcov -g 0x200 -G 0x800`. `contig_of` maps a bed contig to the
/// header's name. A missing contig or a failed fetch is an error, never a zero.
pub fn control_depth(
    reader: &mut bam::IndexedReader,
    bed_text: &str,
    contig_of: impl Fn(&str) -> Option<String>,
) -> Result<f64, String> {
    let rows = norm_rows(bed_text)?;
    let mut depths = Vec::with_capacity(rows.len());
    let mut rec = bam::Record::new();
    for (c, s, e) in &rows {
        let hc = contig_of(c).ok_or_else(|| {
            format!("contig {c:?} (or without 'chr') is not in the BAM header")
        })?;
        let tid = reader
            .header()
            .tid(hc.as_bytes())
            .ok_or_else(|| format!("contig {hc:?} is not in the BAM header"))?;
        fetch_region(reader, tid, *s, *e, &format!("{hc}:{s}-{e}"))?;
        let mut sum = 0u64;
        while let Some(r) = reader.read(&mut rec) {
            r.map_err(|err| format!("BAM read failed in {hc}:{s}-{e}: {err}"))?;
            if rec.flags() & DEPTH_EXCLUDE != 0 {
                continue;
            }
            sum += ref_bases_in_row(rec.pos(), &rec.cigar(), *s, *e);
        }
        depths.push(sum as f64 / (e - s) as f64);
    }
    Ok(median(&depths))
}

/// The D6 and D7 name sets per site, by the same calls as `get_supporting_reads`:
/// `get_reads_by_region` on the D6 positions, then on the D7 positions, and `merge_reads`.
/// Unlike `get_supporting_reads`, it returns Err (not empty sets) when the dsnp1/dsnp2 lengths differ.
pub fn allele_name_sets(
    reader: &mut bam::IndexedReader,
    db: &SnpLookup,
) -> Result<(NameSets, NameSets), String> {
    if db.dsnp1.len() != db.dsnp2.len() {
        return Err(format!(
            "site file: {} D6 positions but {} D7 positions",
            db.dsnp1.len(),
            db.dsnp2.len()
        ));
    }
    let (d6_reg1_for, d6_reg1_rev, d7_reg1_for, d7_reg1_rev) =
        get_reads_by_region(reader, &db.nchr, &db.dsnp1, &db.dindex, 0, None)?;
    let (d6_reg2_for, d6_reg2_rev, d7_reg2_for, d7_reg2_rev) =
        get_reads_by_region(reader, &db.nchr, &db.dsnp2, &db.dindex, 0, None)?;
    let d6 = merge_reads(&[&d6_reg1_for, &d6_reg1_rev, &d6_reg2_for, &d6_reg2_rev]);
    let d7 = merge_reads(&[&d7_reg1_for, &d7_reg1_rev, &d7_reg2_for, &d7_reg2_rev]);
    Ok((d6, d7))
}

/// Gene-blind names per site: the names of the reads in the pileup column exactly at the
/// D6 or the D7 position. Records drop secondary, supplementary, duplicate and unmapped;
/// entries drop deletions, reference skips and a missing query position. No base, base
/// quality or MAPQ is looked at.
pub fn site_names(
    reader: &mut bam::IndexedReader,
    db: &SnpLookup,
) -> Result<NameSets, String> {
    let n = db.dsnp1.len();
    if n != db.dsnp2.len() {
        return Err(format!("site file: {n} D6 positions but {} D7 positions", db.dsnp2.len()));
    }
    let contig = header_contig(reader.header(), &db.nchr).ok_or_else(|| {
        format!("contig {:?} (or without 'chr') is not in the BAM header", db.nchr)
    })?;
    let tid = reader.header().tid(contig.as_bytes()).expect("header_contig found it");
    let mut out: NameSets = vec![HashSet::new(); n];
    for dsnp in [&db.dsnp1, &db.dsnp2] {
        for key in dsnp.keys() {
            let pos: i64 = key
                .split('_')
                .next()
                .and_then(|s| s.parse().ok())
                .ok_or_else(|| format!("site key {key:?}: no position"))?;
            let idx = *db
                .dindex
                .get(key)
                .ok_or_else(|| format!("site key {key:?}: no index"))?;
            fetch_region(reader, tid, pos - 1, pos, &format!("{contig}:{pos}"))?;
            let mut pileups = reader.pileup();
            pileups.set_max_depth(i32::MAX as u32);
            for col in pileups {
                let col = col.map_err(|e| format!("BAM pileup failed at {contig}:{pos}: {e}"))?;
                if col.pos() as i64 != pos - 1 {
                    continue;
                }
                for aln in col.alignments() {
                    if aln.is_del() || aln.is_refskip() || aln.qpos().is_none() {
                        continue;
                    }
                    let r = aln.record();
                    if r.is_secondary() || r.is_supplementary() || r.is_duplicate() || r.is_unmapped() {
                        continue;
                    }
                    out[idx].insert(String::from_utf8_lossy(r.qname()).into_owned());
                }
            }
        }
    }
    Ok(out)
}

/// Per-cell numbers (in `CELLS` order) from the name sets at thinning q.
pub fn cell_numbers(
    d6: &[HashSet<String>],
    d7: &[HashSet<String>],
    gb: &[HashSet<String>],
    q: f64,
) -> Vec<CellNumbers> {
    CELLS
        .iter()
        .map(|(cell, sites)| {
            let (k, n) = cell_votes(d6, d7, sites.clone(), q);
            let union: HashSet<&str> = sites
                .clone()
                .flat_map(|i| gb[i].iter().map(String::as_str))
                .collect();
            let n_gb = union.into_iter().filter(|x| keep(x, q)).count();
            CellNumbers { cell, k, n, n_gb }
        })
        .collect()
}

/// D43 sites whose gene-blind name set is empty (no read at either locus).
pub fn sites_without_reads_d43(gb: &[HashSet<String>]) -> usize {
    let (_, d43) = CELLS.iter().find(|(c, _)| *c == "D43").expect("cell D43");
    d43.clone().filter(|&i| gb[i].is_empty()).count()
}

/// The site counts of one BAM at a given thinning q, with the D6 and D7 name sets they
/// came from.
#[derive(Debug, Clone, PartialEq)]
pub struct CountsAtQ {
    pub cells: Vec<CellNumbers>,
    pub sites_without_reads_d43: usize,
    pub d6: NameSets,
    pub d7: NameSets,
}

/// Open a BAM or CRAM, refusing a header without `db.nchr` (`get_reads_by_region` would
/// return empty sets with Ok there).
pub fn open_checked(
    bam_path: &str,
    reference: Option<&str>,
    index: Option<&str>,
    db: &SnpLookup,
) -> Result<bam::IndexedReader, String> {
    let reader = open_alignment_file_with_index(bam_path, reference, index)
        .map_err(|e| format!("cannot open {bam_path}: {e}"))?;
    if reader.header().tid(db.nchr.as_bytes()).is_none() {
        return Err(format!("contig {} not in the header of {bam_path}", db.nchr));
    }
    Ok(reader)
}

/// True when a control depth was measured: finite and above 0 (`thinning_q` accepts it).
pub fn depth_measured(depth: f64) -> bool {
    depth > 0.0 && depth.is_finite()
}

/// The depth step: (D, q) with D the control depth over the embedded region bed's `norm`
/// rows and q = `thinning_q(D)`. A D that was not measured (0 or not finite, e.g. no reads
/// in most norm rows) gives q = 1, so the rows are still counted; `coverage` then fails.
/// A failed read or a missing contig is an error.
pub fn depth_and_q(reader: &mut bam::IndexedReader) -> Result<(f64, f64), String> {
    let header = reader.header().clone();
    let depth = control_depth(reader, crate::data::REGION_BED, |c| header_contig(&header, c))?;
    let q = if depth_measured(depth) { thinning_q(depth)? } else { 1.0 };
    Ok((depth, q))
}

/// Name sets, gene-blind site names and per-cell numbers at thinning q (0 < q <= 1).
pub fn numbers_at_q(
    reader: &mut bam::IndexedReader,
    db: &SnpLookup,
    q: f64,
) -> Result<CountsAtQ, String> {
    if !(q > 0.0 && q <= 1.0) {
        return Err(format!("q {q}: need 0 < q <= 1"));
    }
    // CELLS index rows 3..=116: any other site count would index past the sets.
    if db.dsnp1.len() != N_SITES || db.dsnp2.len() != N_SITES {
        return Err(format!(
            "site file: {} D6 and {} D7 positions, expected {N_SITES}",
            db.dsnp1.len(),
            db.dsnp2.len()
        ));
    }
    let (d6, d7) = allele_name_sets(reader, db)?;
    let gb = site_names(reader, db)?;
    if d6.len() != N_SITES || d7.len() != N_SITES || gb.len() != N_SITES {
        return Err(format!(
            "name sets: {} D6, {} D7 and {} gene-blind sites, expected {N_SITES}",
            d6.len(),
            d7.len(),
            gb.len()
        ));
    }
    Ok(CountsAtQ {
        cells: cell_numbers(&d6, &d7, &gb, q),
        sites_without_reads_d43: sites_without_reads_d43(&gb),
        d6,
        d7,
    })
}

/// All numbers of one BAM, with the D6 and D7 name sets they came from.
pub fn numbers(
    bam_path: &str,
    reference: Option<&str>,
    index: Option<&str>,
    db: &SnpLookup,
) -> Result<(Numbers, NameSets, NameSets), String> {
    let mut reader = open_checked(bam_path, reference, index, db)?;
    let (depth, q) = depth_and_q(&mut reader)?;
    let c = numbers_at_q(&mut reader, db, q)?;
    let n = Numbers { depth, q, cells: c.cells, sites_without_reads_d43: c.sites_without_reads_d43 };
    Ok((n, c.d6, c.d7))
}

// ------------------------------------------------- predicate, coverage and rows

const K0_REASON: &str = "no prediction outside the plain call (K0: a tag does not fix the zone copies)";
const DISPLAY_ONLY: &str = "display only: not judged in this version";

/// The fields of the finished call that the plain-call predicate reads.
#[derive(Debug, Clone, Default)]
pub struct CallView<'a> {
    pub total_cn: Option<u32>,
    pub cnv_group: Option<&'a str>,
    pub spacer_cn: Option<u32>,
    /// `rep,a,b,c,d` as in `main.rs` `consensus_str`; "None" marks a missing field.
    pub cnv_consensus: Option<&'a str>,
    pub exon9_cn: Option<u32>,
    pub genotype: Option<&'a str>,
    pub total_cn_raw: Option<f64>,
}

/// Plain call: Total_CN 4, cn2, Spacer_CN 2, consensus fields a..d all 2, Exon9_CN null or
/// 2, Genotype present. Err lists every failed condition by name.
pub fn plain_call(c: &CallView) -> Result<(), Vec<&'static str>> {
    let mut bad = Vec::new();
    if c.total_cn != Some(4) {
        bad.push("total_cn");
    }
    if c.cnv_group != Some("cn2") {
        bad.push("cnv_group");
    }
    if c.spacer_cn != Some(2) {
        bad.push("spacer_cn");
    }
    let fields: Option<Vec<Option<u32>>> = c.cnv_consensus.and_then(|s| {
        let parts: Vec<&str> = s.split(',').collect();
        if parts.len() != 5 {
            return None;
        }
        Some(parts[1..].iter().map(|p| p.trim().parse::<u32>().ok()).collect())
    });
    match fields {
        None => bad.push("consensus_missing"),
        Some(v) => {
            if v.iter().any(|x| x.is_none()) {
                bad.push("consensus_missing");
            } else if v.iter().any(|x| *x != Some(2)) {
                bad.push("consensus_not_2");
            }
        }
    }
    if !matches!(c.exon9_cn, None | Some(2)) {
        bad.push("exon9_cn");
    }
    if c.genotype.is_none() {
        bad.push("genotype");
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(bad)
    }
}

fn cell<'a>(numbers: &'a Numbers, name: &str) -> Option<&'a CellNumbers> {
    numbers.cells.iter().find(|c| c.cell == name)
}

/// Coverage conditions of the judged D43 row; Err names each failure with its value.
pub fn coverage(numbers: &Numbers, f: &Frozen) -> Result<(), Vec<String>> {
    let mut bad = Vec::new();
    if !depth_measured(numbers.depth) {
        bad.push(format!("control depth not measured (D = {})", numbers.depth));
    } else if !(numbers.depth >= f.depth_target) {
        bad.push(format!("depth {} < {}", numbers.depth, f.depth_target));
    }
    if numbers.sites_without_reads_d43 != 0 {
        bad.push(format!("{} of 43 D43 sites without reads", numbers.sites_without_reads_d43));
    }
    match cell(numbers, "D43") {
        None => bad.push("D43 cell missing from numbers".to_string()),
        Some(d) => {
            if d.n_gb < f.n_gb_min || d.n_gb > f.n_gb_max {
                bad.push(format!("n_gb {} outside {}..{}", d.n_gb, f.n_gb_min, f.n_gb_max));
            }
            if d.n_gb == 0 {
                bad.push("voter share undefined (n_gb 0)".to_string());
            } else {
                let share = d.n as f64 / d.n_gb as f64;
                if share < f.voter_share_min {
                    bad.push(format!("voter share {:.3} < {}", share, f.voter_share_min));
                }
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(bad)
    }
}

fn cn_prob_json(p: &Option<crate::depth_calling::copy_number_call::CnProb>) -> serde_json::Value {
    use crate::depth_calling::copy_number_call::CnProb;
    match p {
        None => serde_json::Value::Null,
        Some(CnProb::Single(cn)) => serde_json::json!({"kind": "single", "cn": cn}),
        Some(CnProb::TwoOptions { cn1, prob1, cn2, prob2 }) => serde_json::json!({
            "kind": "two_options", "cn1": cn1, "prob1": prob1, "cn2": cn2, "prob2": prob2,
        }),
    }
}

/// Exon-9 margin: `call_reg1_cn` on sites 7 and 8 and on the rounded means, as
/// `call_exon9gc` does, with the cut-offs 0.88 (per site) and 0.70 (average). Decides nothing.
pub fn exon9_margin(d6: &[HashSet<String>], d7: &[HashSet<String>], total_cn: Option<u32>) -> serde_json::Value {
    use crate::depth_calling::copy_number_call::call_reg1_cn;
    let mut c1s = Vec::new();
    let mut c2s = Vec::new();
    let mut per_site = Vec::new();
    for i in [7usize, 8] {
        let c1 = d6.get(i).map_or(0, |s| s.len()) as f64;
        let c2 = d7.get(i).map_or(0, |s| s.len()) as f64;
        c1s.push(c1);
        c2s.push(c2);
        let r = call_reg1_cn(total_cn, c1, c2, 3.0);
        per_site.push(serde_json::json!({
            "site": i, "d6": c1, "d7": c2, "call": cn_prob_json(&r[0]),
        }));
    }
    let mean_c1 = (c1s.iter().sum::<f64>() / c1s.len() as f64).round();
    let mean_c2 = (c2s.iter().sum::<f64>() / c2s.len() as f64).round();
    let r = call_reg1_cn(total_cn, mean_c1, mean_c2, 3.0);
    serde_json::json!({
        "per_site_cutoff": 0.88,
        "per_site": per_site,
        "average_cutoff": 0.70,
        "average": {"d6": mean_c1, "d7": mean_c2, "call": cn_prob_json(&r[0])},
    })
}

/// The evidence block: `{status, top_line, judged_rows, rows}`.
pub fn block(
    c: &CallView,
    numbers: &Numbers,
    d6: &[HashSet<String>],
    d7: &[HashSet<String>],
    f: &Frozen,
) -> serde_json::Value {
    use serde_json::{json, Value};
    let plain = plain_call(c);
    let cov = coverage(numbers, f);
    let is_plain = plain.is_ok();
    let zone_pred = if is_plain { json!(0.5) } else { Value::Null };

    let mut failures: Vec<String> = Vec::new();
    if let Err(v) = &plain {
        failures.extend(v.iter().map(|s| s.to_string()));
    }
    if let Err(v) = &cov {
        failures.extend(v.iter().cloned());
    }
    let d43_judged = failures.is_empty();

    let margin = exon9_margin(d6, d7, c.total_cn);
    let zone = |name: &str, sites: &str, cellname: &str| -> Value {
        let cn = cell(numbers, cellname);
        let (k, n, n_gb) = cn.map_or((0, 0, 0), |x| (x.k, x.n, x.n_gb));
        let share = if n == 0 { Value::Null } else { json!(k as f64 / n as f64) };
        let mut measured = json!({"k": k, "n": n, "n_gb": n_gb, "d6_share": share});
        let (status, judged, reason);
        if cellname == "D43" {
            if d43_judged {
                match judged_rule(k, n, f) {
                    Some((zp, bad)) => {
                        let z = z_score(k, n).unwrap();
                        measured["z"] = json!(z);
                        measured["z_prime"] = json!(zp);
                        measured["cut"] = json!(f.cut);
                        status = if bad { "does_not_fit" } else { "fits" };
                        judged = true;
                        reason = "judged: plain call, coverage inside the measured range".to_string();
                    }
                    None => {
                        status = "not_judged";
                        judged = false;
                        reason = "no voters (n = 0): no z".to_string();
                    }
                }
            } else {
                status = "not_judged";
                judged = false;
                let mut r = failures.join("; ");
                if !is_plain {
                    r = format!("{r}; {K0_REASON}");
                }
                reason = r;
            }
        } else {
            status = "not_judged";
            judged = false;
            let mut r = if is_plain { DISPLAY_ONLY.to_string() } else { format!("{K0_REASON}; {DISPLAY_ONLY}") };
            if cn.is_none() {
                r = format!("cell missing; {r}");
            } else if n == 0 {
                r = format!("no voters (n = 0); {r}");
            }
            reason = r;
        }
        if name == "exon9" {
            measured["exon9_margin"] = margin.clone();
        }
        json!({"name": name, "sites": sites, "measured": measured, "predicted": zone_pred,
               "status": status, "judged": judged, "reason": reason})
    };
    let plain_reason = if is_plain { DISPLAY_ONLY.to_string() } else { format!("{K0_REASON}; {DISPLAY_ONLY}") };
    let other = |name: &str, sites: &str, measured: Value, predicted: Value| -> Value {
        json!({"name": name, "sites": sites, "measured": measured, "predicted": predicted,
               "status": "not_judged", "judged": false, "reason": plain_reason})
    };

    let rows = vec![
        zone("zone_D43", "74-116", "D43"),
        zone("zone_A", "3-8", "A"),
        zone("zone_B", "9-39", "B"),
        zone("zone_C", "40-73", "C"),
        zone("after_exon9", "3-6", "A1"),
        zone("exon9", "7-8", "A2"),
        zone("block_E", "83-96", "E"),
        other(
            "total_cn",
            "-",
            json!({"total_cn_raw": c.total_cn_raw,
                   "distance_from_integer": c.total_cn_raw.map(|r| (r - r.round()).abs())}),
            Value::Null,
        ),
        other("spacer", "-", json!({"spacer_cn": c.spacer_cn}), if is_plain { json!(2) } else { Value::Null }),
        other("exon9_margin", "7-8", margin, Value::Null),
    ];

    let judged_rows = rows.iter().filter(|r| r["judged"] == json!(true)).count();
    let status = if judged_rows == 0 { "not_judged" } else { rows[0]["status"].as_str().unwrap() };
    let top_line = if judged_rows == 0 {
        "not_judged: no row is judged".to_string()
    } else if let Some(r) = rows.iter().find(|r| r["status"] == "does_not_fit") {
        let share = r["measured"]["d6_share"].as_f64().unwrap_or(f64::NAN);
        format!(
            "does_not_fit: {} measured d6_share {share:.3}, predicted {}",
            r["name"].as_str().unwrap(),
            r["predicted"]
        )
    } else {
        format!("{status}: no judged row does not fit")
    };
    json!({"status": status, "top_line": top_line, "judged_rows": judged_rows, "rows": rows})
}

/// Filter label of a PASS call whose judged upstream row does not fit (spec 2026-11-12-zone-filter-design.md).
pub const ZONE_FILTER_LABEL: &str = "Upstream_zone_misfit";

/// The zone filter rule: `PASS` becomes [`ZONE_FILTER_LABEL`] iff the Evidence row `zone_D43` has
/// `judged: true` and `status: "does_not_fit"`. Every other Filter, a not-judged or fitting row, a missing row
/// and an `error` block leave the Filter unchanged.
pub fn zone_filter(filter: Option<String>, evidence: &serde_json::Value) -> Option<String> {
    if filter.as_deref() != Some("PASS") {
        return filter;
    }
    let row = evidence
        .get("rows")
        .and_then(serde_json::Value::as_array)
        .and_then(|rows| rows.iter().find(|r| r.get("name").and_then(serde_json::Value::as_str) == Some("zone_D43")));
    match row {
        Some(r)
            if r.get("judged") == Some(&serde_json::Value::Bool(true))
                && r.get("status").and_then(serde_json::Value::as_str) == Some("does_not_fit") =>
        {
            Some(ZONE_FILTER_LABEL.to_string())
        }
        _ => filter,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn set(v: &[&str]) -> HashSet<String> {
        v.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn fnv_known_values() {
        assert_eq!(fnv1a64(b""), 0xcbf29ce484222325);
        assert_eq!(fnv1a64(b"a"), 0xaf63dc4c8601ec8c);
        assert_eq!(fnv1a64(b"foobar"), 0x85944171f73967e8);
    }

    #[test]
    fn keep_q1_keeps_all() {
        for i in 0..1000 {
            assert!(keep(&format!("read{i}"), 1.0));
        }
    }

    #[test]
    fn keep_monotone() {
        for i in 0..2000 {
            let n = format!("m{i}");
            if keep(&n, 0.5) {
                assert!(keep(&n, 0.73));
            }
        }
    }

    #[test]
    fn keep_uses_high_32_bits() {
        let half = 0.5 * 4294967296.0;
        let name = (0..100000)
            .map(|i| format!("n{i}"))
            .find(|n| {
                let h = fnv1a64(n.as_bytes());
                (h >> 32) as f64 >= half && ((h & 0xffff_ffff) as f64) < half
            })
            .expect("a name with high bits >= half and low bits < half");
        assert!(!keep(&name, 0.5));
    }

    #[test]
    fn thinning() {
        assert_eq!(thinning_q(60.0).unwrap(), 0.5);
        assert_eq!(thinning_q(20.0).unwrap(), 1.0);
        assert!(thinning_q(0.0).is_err());
        assert!(thinning_q(f64::NAN).is_err());
        assert!(thinning_q(f64::INFINITY).is_err());
        assert!(thinning_q(-5.0).is_err());
    }

    #[test]
    fn cell_votes_hand_table() {
        let mut d6 = vec![HashSet::new(); 9];
        let mut d7 = vec![HashSet::new(); 9];
        d6[3] = set(&["x", "y"]);
        d6[4] = set(&["x"]);
        d7[5] = set(&["x", "y", "z"]);
        d7[6] = set(&["z"]);
        // x: a=2,b=1 D6 voter; y: 1,1 dropped; z: 0,2 D7 voter
        assert_eq!(cell_votes(&d6, &d7, 3..=8, 1.0), (1, 2));
    }

    #[test]
    fn cells_ranges() {
        let got: Vec<(&str, usize, usize, usize)> = CELLS
            .iter()
            .map(|(n, r)| (*n, *r.start(), *r.end(), r.clone().count()))
            .collect();
        assert_eq!(
            got,
            vec![
                ("A", 3, 8, 6),
                ("B", 9, 39, 31),
                ("C", 40, 73, 34),
                ("D43", 74, 116, 43),
                ("A1", 3, 6, 4),
                ("A2", 7, 8, 2),
                ("E", 83, 96, 14),
            ]
        );
    }

    #[test]
    fn frozen_values() {
        let f = frozen();
        assert_eq!(
            f.source_sha256,
            "094e5e4d1217afbbe7ef323a4a3404aed10f452170425c2116ac909b166e889a"
        );
        assert_eq!(f.b_ref.to_bits(), 0.24845199749997662f64.to_bits());
        assert_eq!(f.s_star.to_bits(), 1.0f64.to_bits());
        assert_eq!(f.cut.to_bits(), 3.3306364207858916f64.to_bits());
        assert_eq!((f.n_gb_min, f.n_gb_max), (323, 438));
        assert_eq!(f.voter_share_min.to_bits(), 0.88f64.to_bits());
        assert_eq!(f.depth_target.to_bits(), 30.0f64.to_bits());
    }

    #[test]
    fn frozen_depth_target_is_the_thinning_target() {
        assert_eq!(frozen().depth_target.to_bits(), DEPTH_TARGET.to_bits());
    }

    #[test]
    fn norm_rows_of_the_embedded_bed() {
        let rows = norm_rows(crate::data::REGION_BED).unwrap();
        assert_eq!(rows.len(), 50);
        assert!(rows.iter().all(|(_, s, e)| e - s == 2000));
        assert_eq!(rows[0], ("chr7".to_string(), 17890590, 17892590));
    }

    #[test]
    fn norm_rows_rejects_wrong_count_and_length() {
        let one = "chr7\t0\t2000\tx\tnorm\t0.1\n";
        assert!(norm_rows(one).unwrap_err().contains("1 norm rows"));
        let mut bed: String = (0..50).map(|i| format!("chr7\t{}\t{}\tx\tnorm\t0.1\n", i * 3000, i * 3000 + 2000)).collect();
        assert!(norm_rows(&bed).is_ok());
        bed.push_str("chr7\t0\t100\tx\td67\t0.1\n"); // not norm: ignored
        assert!(norm_rows(&bed).is_ok());
        let bed = bed.replacen("\t2000\t", "\t1999\t", 1);
        assert!(norm_rows(&bed).unwrap_err().contains("not 2000 bp"));
    }

    #[test]
    fn ref_bases_clip_and_ops() {
        use Cigar::*;
        // 10M: [100, 110) clipped to [105, 200) -> 5
        assert_eq!(ref_bases_in_row(100, &[Match(10)], 105, 200), 5);
        // S and I take no reference base; D and N count; = and X count
        let c = [SoftClip(5), Match(10), Ins(3), Del(4), RefSkip(6), Equal(2), Diff(3), HardClip(2)];
        assert_eq!(ref_bases_in_row(0, &c, 0, 1000), 10 + 4 + 6 + 2 + 3);
        // row [12, 20): Del 10..14 -> 2, RefSkip 14..20 -> 6
        assert_eq!(ref_bases_in_row(0, &c, 12, 20), 8);
        // read entirely before or after the row
        assert_eq!(ref_bases_in_row(0, &[Match(10)], 10, 20), 0);
        assert_eq!(ref_bases_in_row(20, &[Match(10)], 10, 20), 0);
    }

    #[test]
    fn median_even_and_odd() {
        assert_eq!(median(&[3.0, 1.0, 2.0]), 2.0);
        assert_eq!(median(&[4.0, 1.0, 3.0, 2.0]), 2.5);
        let mut v = vec![40.0; 26];
        v.extend([35.0; 12]);
        v.extend([80.0; 12]);
        assert_eq!(median(&v), 40.0);
    }

    #[test]
    fn z_none_for_zero_n() {
        assert!(z_score(0, 0).is_none());
        assert!(judged_rule(0, 0, &frozen()).is_none());
    }

    #[test]
    fn judged_centre() {
        let (zp, bad) = judged_rule(200, 400, &frozen()).unwrap();
        assert_eq!(zp, -0.24845199749997662);
        assert!(!bad);
    }

    #[test]
    fn judged_at_cut() {
        let f = frozen();
        // smallest |z'| - cut > 0 over a grid of (k, n)
        let mut best: Option<(f64, usize, usize)> = None;
        let mut below: Option<(f64, usize, usize)> = None;
        for n in 400..=2000usize {
            for k in 0..=n {
                let (zp, bad) = judged_rule(k, n, &f).unwrap();
                let d = zp.abs() - f.cut;
                if bad && best.map_or(true, |b| d < b.0) {
                    best = Some((d, k, n));
                }
                if !bad && below.map_or(true, |b| -d < b.0) && d < 0.0 {
                    below = Some((-d, k, n));
                }
            }
        }
        let (d, k, n) = best.unwrap();
        assert!(d > 0.0 && d < 1e-3, "margin above cut {d}");
        assert!(judged_rule(k, n, &f).unwrap().1);
        let (d2, k2, n2) = below.unwrap();
        assert!(d2 > 0.0 && d2 < 1e-3, "margin below cut {d2}");
        assert!(!judged_rule(k2, n2, &f).unwrap().1);
    }

    #[test]
    fn judged_rule_is_strict_at_the_cut() {
        // does_not_fit is |z'| > cut: a z' that lands exactly on the cut still fits.
        let mut f = frozen();
        let (k, n) = (300usize, 400usize);
        let (zp, _) = judged_rule(k, n, &f).unwrap();
        f.cut = zp.abs();
        assert_eq!(judged_rule(k, n, &f).unwrap().1, false, "|z'| == cut must fit, not fail");
        f.cut = zp.abs() - 1e-9;
        assert_eq!(judged_rule(k, n, &f).unwrap().1, true, "|z'| just above the cut must not fit");
    }

    // ---- Task 3: predicate, coverage, rows

    fn plain_view() -> CallView<'static> {
        CallView {
            total_cn: Some(4),
            cnv_group: Some("cn2"),
            spacer_cn: Some(2),
            cnv_consensus: Some("4,2,2,2,2"),
            exon9_cn: None,
            genotype: Some("*1/*2"),
            total_cn_raw: Some(3.97),
        }
    }

    fn nums(depth: f64, nogaps: usize, k: usize, n: usize, n_gb: usize) -> Numbers {
        Numbers {
            depth,
            q: 1.0,
            cells: CELLS
                .iter()
                .map(|(name, _)| CellNumbers {
                    cell: name,
                    k: if *name == "D43" { k } else { 100 },
                    n: if *name == "D43" { n } else { 200 },
                    n_gb: if *name == "D43" { n_gb } else { 210 },
                })
                .collect(),
            sites_without_reads_d43: nogaps,
        }
    }

    fn d43(b: &serde_json::Value) -> &serde_json::Value {
        &b["rows"][0]
    }

    fn assert_unjudged(b: &serde_json::Value, needle: &str) {
        assert_eq!(d43(b)["name"], "zone_D43");
        assert_eq!(d43(b)["judged"], false);
        assert_eq!(d43(b)["status"], "not_judged");
        let r = d43(b)["reason"].as_str().unwrap();
        assert!(r.contains(needle), "{r:?} lacks {needle:?}");
        assert_eq!(b["status"], "not_judged");
        assert_eq!(b["judged_rows"], 0);
    }

    #[test]
    fn unjudged_depth() {
        let f = frozen();
        let b = block(&plain_view(), &nums(29.9, 0, 200, 400, 400), &[], &[], &f);
        assert_unjudged(&b, "depth 29.9 < 30");
    }

    #[test]
    fn unjudged_sites_without_reads() {
        let f = frozen();
        let b = block(&plain_view(), &nums(40.0, 20, 200, 400, 400), &[], &[], &f);
        assert_unjudged(&b, "20 of 43");
    }

    #[test]
    fn unjudged_n_gb() {
        let f = frozen();
        let b = block(&plain_view(), &nums(40.0, 0, 150, 300, 300), &[], &[], &f);
        assert_unjudged(&b, "n_gb 300");
    }

    #[test]
    fn unjudged_spacer() {
        let f = frozen();
        let mut v = plain_view();
        v.spacer_cn = Some(3);
        let b = block(&v, &nums(40.0, 0, 200, 400, 400), &[], &[], &f);
        assert_unjudged(&b, "spacer_cn");
    }

    #[test]
    fn unjudged_exon9() {
        let f = frozen();
        let mut v = plain_view();
        v.exon9_cn = Some(1);
        let b = block(&v, &nums(40.0, 0, 200, 400, 400), &[], &[], &f);
        assert_unjudged(&b, "exon9_cn");
    }

    #[test]
    fn unjudged_missing_consensus() {
        let f = frozen();
        let mut v = plain_view();
        v.cnv_consensus = Some("4,2,2,2,None");
        let b = block(&v, &nums(40.0, 0, 200, 400, 400), &[], &[], &f);
        assert_unjudged(&b, "consensus_missing");
        assert_eq!(plain_call(&v), Err(vec!["consensus_missing"]));
        v.cnv_consensus = Some("4,2,2,3,2");
        assert_eq!(plain_call(&v), Err(vec!["consensus_not_2"]));
    }

    #[test]
    fn plain_call_lists_all_failures() {
        let mut v = plain_view();
        v.total_cn = Some(3);
        v.genotype = None;
        v.spacer_cn = Some(3);
        assert_eq!(plain_call(&v), Err(vec!["total_cn", "spacer_cn", "genotype"]));
    }

    #[test]
    fn judged_fits_and_row_shape() {
        let f = frozen();
        let b = block(&plain_view(), &nums(40.0, 0, 200, 400, 400), &[], &[], &f);
        assert_eq!(d43(&b)["judged"], true);
        assert_eq!(d43(&b)["status"], "fits");
        assert_eq!(b["status"], "fits");
        assert_eq!(b["judged_rows"], 1);
        assert_eq!(b["top_line"], "fits: no judged row does not fit");
        assert_eq!(d43(&b)["predicted"], 0.5);
        let rows = b["rows"].as_array().unwrap();
        assert_eq!(rows.len(), 10);
        for r in rows {
            assert_eq!(r.as_object().unwrap().len(), 7);
            if r["name"] != "zone_D43" {
                assert_eq!(r["judged"], false);
                assert_eq!(r["status"], "not_judged");
            }
        }
        assert_eq!(rows[8]["name"], "spacer");
        assert_eq!(rows[8]["predicted"], 2);
        assert!(rows[7]["predicted"].is_null() && rows[9]["predicted"].is_null());
    }

    #[test]
    fn judged_does_not_fit() {
        let f = frozen();
        let b = block(&plain_view(), &nums(40.0, 0, 260, 400, 400), &[], &[], &f);
        assert_eq!(d43(&b)["judged"], true);
        assert_eq!(d43(&b)["status"], "does_not_fit");
        assert_eq!(b["status"], "does_not_fit");
        assert!(b["top_line"].as_str().unwrap().contains("D43"));
        assert!((d43(&b)["measured"]["z"].as_f64().unwrap() - 6.0).abs() < 1e-9);
    }

    #[test]
    fn non_plain_has_no_prediction() {
        let f = frozen();
        let mut v = plain_view();
        v.cnv_group = Some("cn3");
        let b = block(&v, &nums(40.0, 0, 200, 400, 400), &[], &[], &f);
        for r in b["rows"].as_array().unwrap() {
            assert!(r["predicted"].is_null(), "{r}");
            assert!(r["reason"].as_str().unwrap().contains("K0: a tag does not fix the zone copies"));
        }
        assert_eq!(b["top_line"], "not_judged: no row is judged");
    }

    #[test]
    fn exon9_margin_matches_call_reg1_cn() {
        use crate::depth_calling::copy_number_call::call_reg1_cn;
        let mk = |n: usize| -> HashSet<String> { (0..n).map(|i| format!("r{i}")).collect() };
        let mut d6 = vec![HashSet::new(); 9];
        let mut d7 = vec![HashSet::new(); 9];
        d6[7] = mk(60);
        d7[7] = mk(30);
        d6[8] = mk(58);
        d7[8] = mk(31);
        let m = exon9_margin(&d6, &d7, Some(4));
        let j = |a: f64, b: f64| cn_prob_json(&call_reg1_cn(Some(4), a, b, 3.0)[0]);
        assert_eq!(m["per_site"][0]["call"], j(60.0, 30.0));
        assert_eq!(m["per_site"][1]["call"], j(58.0, 31.0));
        // d6 mean 59, d7 mean 30.5 rounds to 31, as in call_exon9gc
        assert_eq!(m["average"]["call"], j(59.0, 31.0));
        assert_eq!(m["average"]["d7"], 31.0);
        assert!(m["per_site"][0]["call"].get("passes_cutoff").is_none());
    }

    fn d43_case(depth: f64, k: usize, n: usize, n_gb: usize) -> serde_json::Value {
        block(&plain_view(), &nums(depth, 0, k, n, n_gb), &[], &[], &frozen())
    }

    #[test]
    fn coverage_voter_share_bound() {
        let b = d43_case(40.0, 175, 350, 400);
        assert_unjudged(&b, "voter share");
        // exactly 0.88 is judged
        assert_eq!(d43_case(40.0, 176, 352, 400)["rows"][0]["judged"], true);
    }

    #[test]
    fn coverage_n_gb_bounds() {
        for g in [323usize, 438] {
            assert_eq!(d43_case(40.0, g / 2, g, g)["rows"][0]["judged"], true, "{g}");
        }
        for g in [322usize, 439] {
            assert_unjudged(&d43_case(40.0, g / 2, g, g), "n_gb");
        }
    }

    #[test]
    fn coverage_depth_exactly_30_is_judged() {
        assert_eq!(d43_case(30.0, 200, 400, 400)["rows"][0]["judged"], true);
    }

    #[test]
    fn coverage_n_gb_zero() {
        // n_gb 0 fails the range and, on its own branch, the share (which has no value then).
        let b = d43_case(40.0, 0, 0, 0);
        assert_unjudged(&b, "n_gb 0 outside 323..438");
        assert_unjudged(&b, "voter share undefined (n_gb 0)");
    }

    #[test]
    fn plain_with_exon9_cn_2_is_judged() {
        let mut v = plain_view();
        v.exon9_cn = Some(2);
        assert_eq!(plain_call(&v), Ok(()));
        let b = block(&v, &nums(40.0, 0, 200, 400, 400), &[], &[], &frozen());
        assert_eq!(d43(&b)["judged"], true, "{}", d43(&b));
        assert_eq!(b["judged_rows"], 1);
    }

    #[test]
    fn unmeasured_depth_shows_rows_unjudged() {
        for (depth, shown) in [(0.0, "0"), (f64::NAN, "NaN"), (f64::INFINITY, "inf")] {
            let b = block(&plain_view(), &nums(depth, 0, 200, 400, 400), &[], &[], &frozen());
            assert_unjudged(&b, &format!("control depth not measured (D = {shown})"));
            assert_eq!(b["rows"].as_array().unwrap().len(), 10);
            assert!(!d43(&b)["reason"].as_str().unwrap().contains(" < 30"), "{}", d43(&b));
        }
    }

    // ---- BAM layer on a tiny made-up BAM (no reads at the sites)

    /// `<tmp>/<tag>.bam` (+ .bai): the header lists chr22 and every contig of the norm rows;
    /// `control` reads of 100 bp, one each at the start of the first `control` norm rows.
    fn write_tiny_bam(tag: &str, control: usize) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!("cyrius_evidence_{}_{}", tag, std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join(format!("{tag}.bam"));
        let rows = norm_rows(crate::data::REGION_BED).unwrap();
        let mut lengths: std::collections::BTreeMap<String, i64> = std::collections::BTreeMap::new();
        lengths.insert("chr22".to_string(), 50_818_468);
        for (c, _, e) in &rows {
            let l = lengths.entry(c.clone()).or_insert(0);
            *l = (*l).max(e + 1_000_000);
        }
        let order: Vec<String> = lengths.keys().cloned().collect();
        let mut header = bam::header::Header::new();
        for c in &order {
            let mut sq = bam::header::HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", c);
            sq.push_tag(b"LN", lengths[c]);
            header.push_record(&sq);
        }
        let mut reads: Vec<(usize, i64)> = rows[..control]
            .iter()
            .map(|(c, s, _)| (order.iter().position(|x| x == c).unwrap(), *s))
            .collect();
        reads.sort();
        {
            let mut w = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
            let cigar = bam::record::CigarString(vec![Cigar::Match(100)]);
            for (i, (tid, pos)) in reads.iter().enumerate() {
                let mut r = bam::Record::new();
                r.set(format!("c{i}").as_bytes(), Some(&cigar), &[b'A'; 100], &[30u8; 100]);
                r.set_tid(*tid as i32);
                r.set_pos(*pos);
                r.set_mapq(60);
                w.write(&r).unwrap();
            }
        }
        bam::index::build(path.as_path(), None::<&std::path::Path>, bam::index::Type::Bai, 1).unwrap();
        path
    }

    fn db38() -> SnpLookup {
        crate::depth_calling::utilities::get_snp_position(crate::data::SNP_FILE, "chr38", None)
    }

    #[test]
    fn numbers_with_unmeasured_depth_count_at_q_1() {
        // 3 of the 50 norm rows have a read: the median depth is 0.
        let p = write_tiny_bam("nodepth", 3);
        let (n, d6, d7) = numbers(p.to_str().unwrap(), None, None, &db38()).expect("rows, not an error");
        assert_eq!(n.depth, 0.0);
        assert_eq!(n.q, 1.0);
        assert_eq!((d6.len(), d7.len(), n.cells.len()), (117, 117, CELLS.len()));
        let b = block(&plain_view(), &n, &d6, &d7, &frozen());
        assert_unjudged(&b, "control depth not measured (D = 0)");
    }

    #[test]
    fn numbers_at_q_needs_117_sites() {
        let p = write_tiny_bam("sites", 0);
        let mut reader = open_checked(p.to_str().unwrap(), None, None, &db38()).unwrap();
        assert!(numbers_at_q(&mut reader, &db38(), 1.0).is_ok());
        // drop the last site row: 116 sites
        let text = crate::data::SNP_FILE.trim_end();
        let short = &text[..text.rfind('\n').unwrap()];
        let db = crate::depth_calling::utilities::get_snp_position(short, "chr38", None);
        assert_eq!(db.dsnp1.len(), 116);
        let e = numbers_at_q(&mut reader, &db, 1.0).unwrap_err();
        assert_eq!(e, "site file: 116 D6 and 116 D7 positions, expected 117");
    }

    #[test]
    fn empty_and_missing_zone_rows_say_so() {
        let f = frozen();
        let mut nm = nums(40.0, 0, 200, 400, 400);
        nm.cells.iter_mut().find(|c| c.cell == "B").unwrap().n = 0;
        nm.cells.retain(|c| c.cell != "C");
        let b = block(&plain_view(), &nm, &[], &[], &f);
        let r = |name: &str| {
            b["rows"].as_array().unwrap().iter().find(|r| r["name"] == name).unwrap()["reason"]
                .as_str()
                .unwrap()
                .to_string()
        };
        assert!(r("zone_B").contains("no voters"));
        assert!(r("zone_C").contains("cell missing"));
    }

    fn ev_with_d43(judged: bool, status: &str) -> serde_json::Value {
        serde_json::json!({"status": status, "top_line": "", "judged_rows": if judged {1} else {0},
            "rows": [{"name": "zone_D43", "sites": "74-116", "measured": {"k": 1, "n": 2, "n_gb": 2, "d6_share": 0.5},
                      "predicted": 0.5, "status": status, "judged": judged, "reason": ""}]})
    }
    fn pass() -> Option<String> { Some("PASS".to_string()) }

    #[test]
    fn zone_filter_fires_only_on_pass_judged_misfit() {
        assert_eq!(zone_filter(pass(), &ev_with_d43(true, "does_not_fit")).as_deref(), Some(ZONE_FILTER_LABEL));
        assert_eq!(zone_filter(pass(), &ev_with_d43(true, "fits")), pass());
        assert_eq!(zone_filter(pass(), &ev_with_d43(false, "not_judged")), pass());
        // not judged even if a status string says does_not_fit: judged is the gate
        assert_eq!(zone_filter(pass(), &ev_with_d43(false, "does_not_fit")), pass());
    }

    #[test]
    fn zone_filter_leaves_other_filters_and_broken_blocks() {
        let fuzzy = Some("Fuzzy_match".to_string());
        assert_eq!(zone_filter(fuzzy.clone(), &ev_with_d43(true, "does_not_fit")), fuzzy);
        assert_eq!(zone_filter(None, &ev_with_d43(true, "does_not_fit")), None);
        let err = serde_json::json!({"status": "error", "error": "cannot open x"});
        assert_eq!(zone_filter(pass(), &err), pass());
        let no_row = serde_json::json!({"status": "not_judged", "rows": [{"name": "zone_A", "judged": true, "status": "does_not_fit"}]});
        assert_eq!(zone_filter(pass(), &no_row), pass());
        assert_eq!(ZONE_FILTER_LABEL, "Upstream_zone_misfit");
    }

    fn row(name: &str, judged: serde_json::Value, status: &str) -> serde_json::Value {
        serde_json::json!({"name": name, "judged": judged, "status": status, "measured": {}})
    }

    #[test]
    fn zone_filter_reads_only_the_zone_d43_row() {
        // zone_A misfit does not count; zone_D43 fits
        let ev = serde_json::json!({"rows": [row("zone_A", true.into(), "does_not_fit"), row("zone_D43", true.into(), "fits")]});
        assert_eq!(zone_filter(pass(), &ev), pass());
        // zone_A fits; zone_D43 misfit fires
        let ev = serde_json::json!({"rows": [row("zone_A", true.into(), "fits"), row("zone_D43", true.into(), "does_not_fit")]});
        assert_eq!(zone_filter(pass(), &ev).as_deref(), Some(ZONE_FILTER_LABEL));
        // judged as a string is not the boolean true
        let ev = serde_json::json!({"rows": [row("zone_D43", "true".into(), "does_not_fit")]});
        assert_eq!(zone_filter(pass(), &ev), pass());
    }
}
