//! E0 Table of the zone-noise experiment (`docs/superpowers/plans/2026-11-11-zone-noise.md`, section 6).
//!
//! Writes the product's native, unthinned D6/D7 name sets per diagnostic site of one BAM. The
//! counting is the crate's own: `get_reads_by_region` twice (D6 positions, then D7 positions; same
//! `dindex`, `min_mapq` 0, no insert filter) and `merge_reads`, exactly as `get_supporting_reads`
//! does. This program re-implements no part of the pileup and changes nothing in `src/`.
//!
//! Usage: noise_counts --bam <indexed.bam> --sample <id> --out <path.names.json.gz>
//!
//! Output (BGZF = valid gzip), keys in this order, names sorted bytewise:
//! `{"contig":"chr22","d6":[[..site 0..],..],"d7":[..],"format":"zone-noise-names-v1","n_sites":117,"sample":"<id>"}`

use clap::Parser;
use cyrius_rs::data;
use cyrius_rs::depth_calling::snp_count::{get_reads_by_region, merge_reads};
use cyrius_rs::depth_calling::utilities::get_snp_position;
use rust_htslib::bam::{self, Read};
use serde::Serialize;
use std::collections::HashSet;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

#[derive(Parser)]
#[command(about = "Native D6/D7 name sets per diagnostic site (zone-noise E0)")]
struct Args {
    /// Indexed BAM of one sample
    #[arg(long)]
    bam: PathBuf,
    /// Sample ID written into the output
    #[arg(long)]
    sample: String,
    /// Output path (gzip-compressed JSON)
    #[arg(long)]
    out: PathBuf,
}

/// Field order is the output key order.
#[derive(Serialize)]
struct NamesFile<'a> {
    contig: &'a str,
    d6: Vec<Vec<&'a str>>,
    d7: Vec<Vec<&'a str>>,
    format: &'a str,
    n_sites: usize,
    sample: &'a str,
}

fn sorted_names(sets: &[HashSet<String>]) -> Vec<Vec<&str>> {
    sets.iter()
        .map(|s| {
            let mut v: Vec<&str> = s.iter().map(String::as_str).collect();
            v.sort_unstable_by(|a, b| a.as_bytes().cmp(b.as_bytes()));
            v
        })
        .collect()
}

/// Write `bytes` BGZF-compressed to a temporary file next to `out`, then rename it to `out`.
fn write_atomic(out: &Path, bytes: &[u8]) -> Result<(), String> {
    let file_name = out.file_name().ok_or_else(|| format!("--out {} has no file name", out.display()))?;
    let mut tmp_name = file_name.to_os_string();
    tmp_name.push(".tmp");
    let tmp = out.with_file_name(tmp_name);
    // Create the file first: `bgzf::Writer` does not report a failed open.
    std::fs::File::create(&tmp).map_err(|e| format!("cannot create {}: {e}", tmp.display()))?;
    let result = (|| {
        let mut w = rust_htslib::bgzf::Writer::from_path(&tmp).map_err(|e| format!("bgzf open {}: {e}", tmp.display()))?;
        w.write_all(bytes).map_err(|e| format!("bgzf write {}: {e}", tmp.display()))?;
        w.flush().map_err(|e| format!("bgzf flush {}: {e}", tmp.display()))?;
        drop(w);
        std::fs::rename(&tmp, out).map_err(|e| format!("rename {} -> {}: {e}", tmp.display(), out.display()))
    })();
    if result.is_err() {
        let _ = std::fs::remove_file(&tmp);
    }
    result
}

fn run(args: &Args) -> Result<(), String> {
    let db = get_snp_position(data::SNP_FILE, "chr38", None);
    if db.dsnp1.len() != db.dsnp2.len() {
        return Err(format!("site file: {} D6 positions but {} D7 positions", db.dsnp1.len(), db.dsnp2.len()));
    }
    let mut reader = bam::IndexedReader::from_path(&args.bam).map_err(|e| format!("cannot open {}: {e}", args.bam.display()))?;
    // The crate returns empty sets with Ok when the contig is missing: check it here.
    if reader.header().tid(db.nchr.as_bytes()).is_none() {
        return Err(format!("contig {} not in the header of {}", db.nchr, args.bam.display()));
    }

    let (d6_reg1_for, d6_reg1_rev, d7_reg1_for, d7_reg1_rev) =
        get_reads_by_region(&mut reader, &db.nchr, &db.dsnp1, &db.dindex, 0, None)?;
    let (d6_reg2_for, d6_reg2_rev, d7_reg2_for, d7_reg2_rev) =
        get_reads_by_region(&mut reader, &db.nchr, &db.dsnp2, &db.dindex, 0, None)?;
    let d6 = merge_reads(&[&d6_reg1_for, &d6_reg1_rev, &d6_reg2_for, &d6_reg2_rev]);
    let d7 = merge_reads(&[&d7_reg1_for, &d7_reg1_rev, &d7_reg2_for, &d7_reg2_rev]);

    let file = NamesFile {
        contig: &db.nchr,
        d6: sorted_names(&d6),
        d7: sorted_names(&d7),
        format: "zone-noise-names-v1",
        n_sites: d6.len(),
        sample: &args.sample,
    };
    let json = serde_json::to_vec(&file).map_err(|e| format!("json: {e}"))?;
    write_atomic(&args.out, &json)?;

    let n6: usize = d6.iter().map(HashSet::len).sum();
    let n7: usize = d7.iter().map(HashSet::len).sum();
    println!("noise_counts sample={} sites={} d6_names={n6} d7_names={n7}", args.sample, d6.len());
    Ok(())
}

fn main() -> ExitCode {
    let args = Args::parse();
    match run(&args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("noise_counts: error: sample {}: {e}", args.sample);
            ExitCode::FAILURE
        }
    }
}
