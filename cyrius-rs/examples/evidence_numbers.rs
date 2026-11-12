//! MADE-UP DATA ONLY in this version: the numbers of the evidence table for one BAM.
//!
//! Prints one JSON object on stdout:
//! `{"depth", "q", "cells": {cell: {"k", "n", "n_gb"}}, "sites_without_reads_d43", "d6_sizes": [117], "d7_sizes": [117]}`.
//! The genome style (`chr22` or `22`) is autodetected from the header, as the caller does.
//!
//! With `--q`, the control depth is not measured (`"depth": null`) and the cells are counted at the
//! given q; this is for BAMs without control windows (the M1 data of `noise_madeup`).
//!
//! Usage: evidence_numbers --bam <indexed.bam> [--reference <fa>] [--index <bai>] [--q <0..=1>]

use clap::Parser;
use cyrius_rs::caller::evidence::{self, CellNumbers};
use cyrius_rs::data;
use cyrius_rs::depth_calling::utilities::{
    get_snp_position, header_contig_names, header_has_chr_prefix, open_alignment_file_with_index,
};
use rust_htslib::bam::Read;
use serde_json::{json, Map, Value};
use std::collections::HashSet;
use std::process::ExitCode;

#[derive(Parser)]
#[command(about = "Evidence-table numbers of one BAM (D, q, per-cell k, n, n_gb)")]
struct Args {
    /// Indexed BAM or CRAM
    #[arg(long)]
    bam: String,
    /// Reference FASTA (CRAM only)
    #[arg(long)]
    reference: Option<String>,
    /// Index path, if not next to the BAM
    #[arg(long)]
    index: Option<String>,
    /// Count at this q instead of the measured thinning (no control depth)
    #[arg(long)]
    q: Option<f64>,
}

fn sizes(sets: &[HashSet<String>]) -> Vec<usize> {
    sets.iter().map(HashSet::len).collect()
}

fn cells_json(cells: &[CellNumbers]) -> Value {
    let mut m = Map::new();
    for c in cells {
        m.insert(c.cell.to_string(), json!({"k": c.k, "n": c.n, "n_gb": c.n_gb}));
    }
    Value::Object(m)
}

fn run(args: &Args) -> Result<Value, String> {
    let contigs = header_contig_names(&args.bam, args.index.as_deref())
        .map_err(|e| format!("cannot read the header of {}: {e}", args.bam))?;
    let genome = if header_has_chr_prefix(&contigs) { "chr38" } else { "38" };
    let db = get_snp_position(data::SNP_FILE, genome, None);
    match args.q {
        None => {
            let (n, d6, d7) =
                evidence::numbers(&args.bam, args.reference.as_deref(), args.index.as_deref(), &db)?;
            Ok(json!({
                "depth": n.depth,
                "q": n.q,
                "cells": cells_json(&n.cells),
                "sites_without_reads_d43": n.sites_without_reads_d43,
                "d6_sizes": sizes(&d6),
                "d7_sizes": sizes(&d7),
            }))
        }
        Some(q) => {
            if !(q > 0.0 && q <= 1.0) {
                return Err(format!("--q {q}: need 0 < q <= 1"));
            }
            let mut reader =
                open_alignment_file_with_index(&args.bam, args.reference.as_deref(), args.index.as_deref())
                    .map_err(|e| format!("cannot open {}: {e}", args.bam))?;
            if reader.header().tid(db.nchr.as_bytes()).is_none() {
                return Err(format!("contig {} not in the header of {}", db.nchr, args.bam));
            }
            let (d6, d7) = evidence::allele_name_sets(&mut reader, &db)?;
            let gb = evidence::site_names(&mut reader, &db)?;
            Ok(json!({
                "depth": Value::Null,
                "q": q,
                "cells": cells_json(&evidence::cell_numbers(&d6, &d7, &gb, q)),
                "sites_without_reads_d43": evidence::sites_without_reads_d43(&gb),
                "d6_sizes": sizes(&d6),
                "d7_sizes": sizes(&d7),
            }))
        }
    }
}

fn main() -> ExitCode {
    let args = Args::parse();
    match run(&args) {
        Ok(v) => {
            println!("{v}");
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("evidence_numbers: error: {e}");
            ExitCode::FAILURE
        }
    }
}
