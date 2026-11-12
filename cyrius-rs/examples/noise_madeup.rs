//! MADE-UP DATA ONLY. Generator of control M1 (and the probe files of M2) of the zone-noise experiment
//! (`docs/superpowers/plans/2026-11-11-zone-noise.md`, section 8).
//!
//! Built from `work_instrument/crate/examples/instrument_probe.rs`: `load_sites`, `cases`, `write_bam`,
//! `generic_expectation` (with `Site`, `Rec`, `Exp`, `place`) are kept; the probe's instrument and
//! checks C2-C4 are dropped. This is the independent side of the M1 comparison: it calls none of the
//! crate's counting functions (only `get_snp_position`, to read the site list).
//!
//! Usage: noise_madeup <out_dir>
//!
//! Writes `madeup.bam(.bai)`, `expected.tsv`, `expected_mutant_dup_counted.tsv`,
//! `expected_mutant_room_ge.tsv`, `probe.bam(.bai)`, `probe.tsv`. Everything is deterministic.
use cyrius_rs::data;
use cyrius_rs::depth_calling::utilities::get_snp_position;
use cyrius_rs::types::SnpLookup;
use rust_htslib::bam::{self, record::Cigar, record::CigarString};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::Path;

const READ_LEN: usize = 100;
const PROBE_SITES: [usize; 15] = [2, 3, 8, 9, 37, 38, 39, 40, 73, 74, 82, 83, 96, 97, 116];

#[derive(Clone)]
struct Site {
    idx: usize,
    p6: i64,
    p7: i64,
    a6: Vec<String>,
    a7: Vec<String>,
    maxlen: usize,
}

fn load_sites(db: &SnpLookup) -> Vec<Site> {
    let mut v = Vec::new();
    for (k, val) in db.dsnp1.iter() {
        let idx = db.dindex[k];
        let p6: i64 = k.split('_').next().unwrap().parse().unwrap();
        let (r1, r2) = val.split_once('_').unwrap();
        v.push(Site { idx, p6, p7: 0, a6: r1.split(',').map(String::from).collect(), a7: r2.split(',').map(String::from).collect(), maxlen: 0 });
    }
    for (k, _) in db.dsnp2.iter() {
        let idx = db.dindex[k];
        let p7: i64 = k.split('_').next().unwrap().parse().unwrap();
        v[idx].p7 = p7;
    }
    for s in v.iter_mut() {
        s.maxlen = s.a6.iter().chain(s.a7.iter()).map(|a| a.len()).max().unwrap();
    }
    v
}

struct Rec {
    name: String,
    flag: u16,
    mapq: u8,
    pos0: i64,
    cigar: Vec<Cigar>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    mate: Option<(i64, i64)>, // (mpos0, tlen)
}

/// Expectation of one generated record: which set(s) it must land in, if any.
#[derive(Default, Clone)]
struct Exp {
    a: bool,
    b: bool,
}

fn place(seq: &mut [u8], qpos: usize, allele: &str) {
    let n = allele.len().min(seq.len() - qpos);
    seq[qpos..qpos + n].copy_from_slice(&allele.as_bytes()[..n]);
}

/// All made-up reads for one site and one locus. Returns (records, expectation by read name).
fn cases(site: &Site, locus: char, out: &mut Vec<Rec>, exp: &mut BTreeMap<String, Exp>) {
    let pos = if locus == '6' { site.p6 } else { site.p7 }; // 1-based
    let site0 = pos - 1;
    let a = site.a6[0].as_str();
    let a_last = site.a6[site.a6.len() - 1].as_str();
    let b = site.a7[0].as_str();
    let ml = site.maxlen;
    let q = |site_q: u8| vec![site_q; READ_LEN];
    let mut mk = |label: &str, flag: u16, mapq: u8, qpos: usize, allele: Option<&str>, cig: Vec<Cigar>, quals: Vec<u8>, e: Exp| {
        let name = format!("s{}_{}_{}", site.idx, locus, label);
        let mut seq = vec![b'N'; READ_LEN];
        if let Some(al) = allele {
            place(&mut seq, qpos, al);
        }
        out.push(Rec { name: name.clone(), flag, mapq, pos0: site0 - qpos as i64, cigar: cig, seq, qual: quals, mate: None });
        exp.insert(name, e);
    };
    let m100 = || vec![Cigar::Match(100)];
    let ea = Exp { a: true, b: false };
    let eb = Exp { a: false, b: true };
    let en = Exp::default();
    mk("fwd_d6", 0, 60, 50, Some(a), m100(), q(30), ea.clone());
    mk("rev_d7", 16, 60, 50, Some(b), m100(), q(30), eb.clone());
    mk("mq0_d6", 0, 0, 50, Some(a), m100(), q(30), ea.clone());
    mk("dup_d6", 0x400, 60, 50, Some(a), m100(), q(30), en.clone());
    mk("sec_d7", 0x100, 60, 50, Some(b), m100(), q(30), en.clone());
    mk("supp_d6", 0x800, 60, 50, Some(a), m100(), q(30), en.clone());
    // MEASURED (probe, first run): htslib pileup default does NOT drop 0x200 and passing_read does not test it, so it is counted.
    mk("qcfail_d6", 0x200, 60, 50, Some(a), m100(), q(30), ea.clone());
    // deletion over the site: 45M5D55M, site at ref offset 45 (the first deleted base)
    mk("del_d6", 0, 60, 45, Some(a), vec![Cigar::Match(45), Cigar::Del(5), Cigar::Match(55)], q(30), en.clone());
    // reference skip over the site: 40M20N60M, site at ref offset 45
    mk("refskip_d7", 0, 60, 45, Some(b), vec![Cigar::Match(40), Cigar::RefSkip(20), Cigar::Match(60)], q(30), en.clone());
    // last base of the stored sequence: only a 1 bp allele fits
    {
        let fits = 99 + ml <= READ_LEN;
        mk("end_d6", 0, 60, 99, Some(a), m100(), q(30), if fits { ea.clone() } else { en.clone() });
    }
    // exactly enough room for the longest allele: counted
    mk("tight_d6", 0, 60, READ_LEN - ml, Some(a), m100(), q(30), ea.clone());
    mk("lowq_d7", 0, 60, 50, Some(b), m100(), q(2), eb.clone());
    mk("other", 0, 60, 50, None, m100(), q(30), en.clone());
    mk("start_d7", 16, 60, 0, Some(b), m100(), q(30), eb.clone());
    // Reverse strand: the only lone reverse-strand read with the D6 base. Without it a counter that leaves its
    // reverse D6 set out of the merge passes M1 (the reverse mate of `pair_same` shares its name with a forward read).
    mk("mq20_d6", 16, 20, 50, Some(a), m100(), q(30), ea.clone());
    mk("mq37_d7", 16, 37, 50, Some(b), m100(), q(30), eb.clone());
    if site.a6.len() > 1 {
        mk("alt_allele_d6", 0, 60, 50, Some(a_last), m100(), q(30), ea.clone());
    }
    // unmapped flag with a position: htslib drops it
    mk("unmapped", 4, 0, 0, Some(a), m100(), q(30), en.clone());
    // pair, both mates cover the site, both D6: counted once as a fragment
    for (nm, al1, al2, e) in [("pair_same", a, a, ea.clone()), ("pair_split", a, b, Exp { a: true, b: true })] {
        let name = format!("s{}_{}_{}", site.idx, locus, nm);
        let mut s1 = vec![b'N'; READ_LEN];
        place(&mut s1, 60, al1);
        let mut s2 = vec![b'N'; READ_LEN];
        place(&mut s2, 30, al2);
        let p1 = site0 - 60;
        let p2 = site0 - 30;
        out.push(Rec { name: name.clone(), flag: 99, mapq: 60, pos0: p1, cigar: m100(), seq: s1, qual: q(30), mate: Some((p2, 400)) });
        out.push(Rec { name: name.clone(), flag: 147, mapq: 58, pos0: p2, cigar: m100(), seq: s2, qual: q(30), mate: Some((p1, -400)) });
        exp.insert(name, e);
    }
}

fn header() -> bam::header::Header {
    let mut header = bam::header::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr22");
    sq.push_tag(b"LN", 50_818_468);
    header.push_record(&sq);
    header
}

/// Write records (sorted by position, stable) to an indexed BAM on chr22.
fn write_recs(path: &Path, recs: &mut [Rec]) {
    recs.sort_by_key(|r| r.pos0);
    let mut w = bam::Writer::from_path(path, &header(), bam::Format::Bam).unwrap();
    for r in recs.iter() {
        let mut rec = bam::Record::new();
        rec.set(r.name.as_bytes(), Some(&CigarString(r.cigar.clone())), &r.seq, &r.qual);
        rec.set_tid(0);
        rec.set_pos(r.pos0);
        rec.set_mapq(r.mapq);
        rec.set_flags(r.flag);
        if let Some((mp, tl)) = r.mate {
            rec.set_mtid(0);
            rec.set_mpos(mp);
            rec.set_insert_size(tl);
        }
        w.write(&rec).unwrap();
    }
    drop(w);
    bam::index::build(path, None::<&Path>, bam::index::Type::Bai, 1).unwrap();
}

fn write_bam(path: &Path, sites: &[Site]) -> (BTreeMap<String, Exp>, Vec<Rec>) {
    let mut recs: Vec<Rec> = Vec::new();
    let mut exp = BTreeMap::new();
    for s in sites {
        cases(s, '6', &mut recs, &mut exp);
        cases(s, '7', &mut recs, &mut exp);
    }
    // filler: ~33x of N-only reads over the D6-spacer-D7 window (no allele can match)
    let mut p = 42_123_000i64;
    let mut k = 0;
    while p < 42_146_000 {
        recs.push(Rec { name: format!("fill{k}"), flag: 0, mapq: 60, pos0: p, cigar: vec![Cigar::Match(100)], seq: vec![b'N'; READ_LEN], qual: vec![30; READ_LEN], mate: None });
        p += 3;
        k += 1;
    }
    write_recs(path, &mut recs);
    (exp, recs)
}

/// The counting rule of the expectation. `REAL` is the product's rule; the two mutants each change one clause.
#[derive(Clone, Copy)]
struct Rule {
    drop_dup: bool,
    room_ge: bool,
}
const REAL: Rule = Rule { drop_dup: true, room_ge: false };
const MUTANT_DUP_COUNTED: Rule = Rule { drop_dup: false, room_ge: false };
const MUTANT_ROOM_GE: Rule = Rule { drop_dup: true, room_ge: true };

/// Independent re-derivation of the counting rule from the CIGAR: walk each generated record, find the
/// query base on each site position, apply the flag rule (0x4, 0x100, 0x400, 0x800 drop; 0x200 does not),
/// the room rule, the allele match.
fn generic_expectation(recs: &[Rec], sites: &[Site], rule: Rule) -> (Vec<BTreeSet<String>>, Vec<BTreeSet<String>>) {
    let n = sites.len();
    let mut ea = vec![BTreeSet::new(); n];
    let mut eb = vec![BTreeSet::new(); n];
    let drop_mask: u16 = 0x4 | 0x100 | 0x800 | if rule.drop_dup { 0x400 } else { 0 };
    for r in recs {
        if r.flag & drop_mask != 0 { continue; }
        // ref position (0-based) -> query index of a match column
        let mut map: std::collections::HashMap<i64, usize> = std::collections::HashMap::new();
        let (mut rp, mut qi) = (r.pos0, 0usize);
        for c in &r.cigar {
            match c {
                Cigar::Match(k) => { for j in 0..*k as i64 { map.insert(rp + j, qi + j as usize); } rp += *k as i64; qi += *k as usize; }
                Cigar::Del(k) | Cigar::RefSkip(k) => { rp += *k as i64; }
                Cigar::Ins(k) | Cigar::SoftClip(k) => { qi += *k as usize; }
                _ => {}
            }
        }
        for s in sites {
            for pos in [s.p6, s.p7] {
                if let Some(&q) = map.get(&(pos - 1)) {
                    let no_room = if rule.room_ge { q + s.maxlen >= r.seq.len() } else { q + s.maxlen > r.seq.len() };
                    if no_room { continue; }
                    if s.a6.iter().any(|a| &r.seq[q..q + a.len()] == a.as_bytes()) { ea[s.idx].insert(r.name.clone()); }
                    if s.a7.iter().any(|a| &r.seq[q..q + a.len()] == a.as_bytes()) { eb[s.idx].insert(r.name.clone()); }
                }
            }
        }
    }
    (ea, eb)
}

/// Own site of a hand-labelled name `s<idx>_<locus>_<label>`.
fn own_site(name: &str) -> usize {
    name[1..].split('_').next().unwrap().parse().unwrap()
}

/// `expected*.tsv`: header, `walk` rows sorted by (site, base, name), then `hand` rows sorted the same way.
fn expected_tsv(walk: &(Vec<BTreeSet<String>>, Vec<BTreeSet<String>>), hand: &BTreeMap<String, Exp>) -> (String, usize) {
    let mut s = String::from("kind\tsite\tbase\tname\n");
    let mut walk_rows = 0;
    for i in 0..walk.0.len() {
        for (base, set) in [("D6", &walk.0[i]), ("D7", &walk.1[i])] {
            for name in set {
                let _ = writeln!(s, "walk\t{i}\t{base}\t{name}");
                walk_rows += 1;
            }
        }
    }
    let mut rows: Vec<(usize, &str, &str)> = Vec::new();
    for (name, e) in hand {
        let site = own_site(name);
        if e.a { rows.push((site, "D6", name)); }
        if e.b { rows.push((site, "D7", name)); }
        if !e.a && !e.b { rows.push((site, "none", name)); }
    }
    rows.sort();
    for (site, base, name) in rows {
        let _ = writeln!(s, "hand\t{site}\t{base}\t{name}");
    }
    (s, walk_rows)
}

/// M2 probe: one single-end forward 100M MAPQ 60 read per probe site, starting at the site's D6 position,
/// carrying the site's first D6 allele there and N at every other base.
fn write_probe(dir: &Path, sites: &[Site]) -> usize {
    let mut recs = Vec::new();
    let mut tsv = String::from("site\tname\tpos_d6\n");
    for &i in PROBE_SITES.iter() {
        let s = &sites[i];
        let mut seq = vec![b'N'; READ_LEN];
        place(&mut seq, 0, &s.a6[0]);
        let name = format!("probe_{i}");
        let _ = writeln!(tsv, "{i}\t{name}\t{}", s.p6);
        recs.push(Rec { name, flag: 0, mapq: 60, pos0: s.p6 - 1, cigar: vec![Cigar::Match(READ_LEN as u32)], seq, qual: vec![30; READ_LEN], mate: None });
    }
    write_recs(&dir.join("probe.bam"), &mut recs);
    std::fs::write(dir.join("probe.tsv"), tsv).unwrap();
    recs.len()
}

fn main() {
    let dir = std::path::PathBuf::from(std::env::args().nth(1).expect("usage: noise_madeup <out_dir>"));
    std::fs::create_dir_all(&dir).unwrap();
    let db = get_snp_position(data::SNP_FILE, "chr38", None);
    let sites = load_sites(&db);
    let (hand, recs) = write_bam(&dir.join("madeup.bam"), &sites);

    let (real, walk_rows) = expected_tsv(&generic_expectation(&recs, &sites, REAL), &hand);
    std::fs::write(dir.join("expected.tsv"), real).unwrap();
    let (dup, _) = expected_tsv(&generic_expectation(&recs, &sites, MUTANT_DUP_COUNTED), &hand);
    std::fs::write(dir.join("expected_mutant_dup_counted.tsv"), dup).unwrap();
    let (room, _) = expected_tsv(&generic_expectation(&recs, &sites, MUTANT_ROOM_GE), &hand);
    std::fs::write(dir.join("expected_mutant_room_ge.tsv"), room).unwrap();

    let probes = write_probe(&dir, &sites);
    println!("noise_madeup sites={} hand_labelled_names={} walk_rows={walk_rows} probes={probes}", sites.len(), hand.len());
}
