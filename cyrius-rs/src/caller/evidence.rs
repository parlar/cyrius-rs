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

/// The depth step: (D, q) with D the control depth over the embedded region bed's `norm`
/// rows and q = `thinning_q(D)`.
pub fn depth_and_q(reader: &mut bam::IndexedReader) -> Result<(f64, f64), String> {
    let header = reader.header().clone();
    let depth = control_depth(reader, crate::data::REGION_BED, |c| header_contig(&header, c))?;
    Ok((depth, thinning_q(depth)?))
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
    let (d6, d7) = allele_name_sets(reader, db)?;
    let gb = site_names(reader, db)?;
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
}
