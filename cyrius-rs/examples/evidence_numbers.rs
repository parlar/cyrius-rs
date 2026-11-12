//! MADE-UP DATA ONLY in this version: the numbers of the evidence table for one BAM.
//!
//! Prints one JSON object on stdout:
//! `{"depth", "q", "cells": {cell: {"k", "n", "n_gb"}}, "sites_without_reads_d43", "d6_sizes": [117], "d7_sizes": [117]}`.
//! The genome style (`chr22` or `22`) is autodetected from the header, as the caller does.
//!
//! With `--q`, the control depth is not measured (`"depth": null`) and the cells are counted at the
//! given q; this is for BAMs without control windows (the M1 data of `noise_madeup`).
//!
//! It refuses to run unless `--made-up` is given: the caller states that the BAM is made-up data.
//!
//! Usage: evidence_numbers --made-up --bam <indexed.bam> [--reference <fa>] [--index <bai>] [--q <0..=1>]

use clap::Parser;
use cyrius_rs::caller::evidence::{self, CellNumbers};
use cyrius_rs::data;
use cyrius_rs::depth_calling::utilities::{get_snp_position, header_contig_names, header_has_chr_prefix};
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
    /// Required: the BAM is made-up data (this program is not run on real BAMs in this version)
    #[arg(long = "made-up")]
    made_up: bool,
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
    let (bam, reference, index) = (args.bam.as_str(), args.reference.as_deref(), args.index.as_deref());
    let (depth, q, c) = match args.q {
        // `numbers`: the depth step, then `numbers_at_q` at the measured q.
        None => {
            let (n, d6, d7) = evidence::numbers(bam, reference, index, &db)?;
            let c = evidence::CountsAtQ { cells: n.cells, sites_without_reads_d43: n.sites_without_reads_d43, d6, d7 };
            (Value::from(n.depth), n.q, c)
        }
        // No depth step: `numbers_at_q` at the given q.
        Some(q) => {
            let mut reader = evidence::open_checked(bam, reference, index, &db)?;
            (Value::Null, q, evidence::numbers_at_q(&mut reader, &db, q)?)
        }
    };
    Ok(json!({
        "depth": depth,
        "q": q,
        "cells": cells_json(&c.cells),
        "sites_without_reads_d43": c.sites_without_reads_d43,
        "d6_sizes": sizes(&c.d6),
        "d7_sizes": sizes(&c.d7),
    }))
}

fn main() -> ExitCode {
    let args = Args::parse();
    if !args.made_up {
        eprintln!("evidence_numbers: refusing to run without --made-up (made-up BAMs only in this version)");
        return ExitCode::from(2);
    }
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
