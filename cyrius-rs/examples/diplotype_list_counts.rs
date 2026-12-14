//! The diplotype list on a caller JSON, with no BAM (plan `docs/superpowers/plans/2026-12-11-diplotype-list.md`,
//! Task 7).
//!
//! Reads one caller JSON (`{sample: record}`) and prints `{sample: Diplotype_list block}`. Of each record it
//! reads `Total_CN`, `CNV_group`, `Spacer_CN`, `CNV_consensus`, `Exon9_CN`, `Genotype`, `Total_CN_raw`,
//! `Variants_called`, `Variant_raw_count`, `Uncallable_target_sites`, `Resolved_by` and `Call_info`. With no
//! option it calls the very `block` the caller uses, with the agreed settings.
//!
//! It also reads `Masked_sites`, a made-up key the caller never writes: a list of `[site, test]` pairs. It is
//! how the controls hand a masked site to the block (the caller hands it over inside the call).
//!
//! The options exist only so the controls can break the rule on purpose:
//!   --level X | --rho X | --mix X   one of the model numbers
//!   --no-scope                      give a list whatever the shape of the call
//!   --no-caller-sites               do not take the three read-pair sites from the caller
//!
//! Usage: cargo run --release --example diplotype_list_counts -- CALL.json [options]

use std::collections::HashMap;

use cyrius_rs::caller::construct_star_table::get_hap_table;
use cyrius_rs::caller::diplotype_list::{block, CallFacts, Settings, Tables};
use cyrius_rs::caller::evidence::CallView;
use cyrius_rs::phenotype::load_haplotype_functionality;
use indexmap::IndexMap;

fn fail(msg: &str) -> ! {
    eprintln!("diplotype_list_counts: {msg}");
    std::process::exit(2);
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut path: Option<&str> = None;
    let mut settings = Settings::AGREED;
    let mut i = 0;
    while i < args.len() {
        let number = |i: usize| -> f64 {
            args.get(i + 1).and_then(|v| v.parse().ok()).unwrap_or_else(|| fail(&format!("{} needs a number", args[i])))
        };
        match args[i].as_str() {
            "--level" => (settings.model.level, i) = (number(i), i + 1),
            "--rho" => (settings.model.rho, i) = (number(i), i + 1),
            "--mix" => (settings.model.mix, i) = (number(i), i + 1),
            "--no-scope" => settings.use_scope = false,
            "--no-caller-sites" => settings.caller_sites = false,
            a if a.starts_with("--") => fail(&format!("unknown option {a}")),
            a => path = Some(a),
        }
        i += 1;
    }
    let path = path.unwrap_or_else(|| fail("usage: diplotype_list_counts CALL.json [options]"));
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| fail(&format!("{path}: {e}")));
    let calls: IndexMap<String, serde_json::Value> =
        serde_json::from_str(&text).unwrap_or_else(|e| fail(&format!("{path}: {e}")));
    let dstar: HashMap<String, String> = get_hap_table(cyrius_rs::data::STAR_TABLE, &[]).dstar;
    let functionality = load_haplotype_functionality(cyrius_rs::data::HAPLOTYPE_FUNC);
    let tables = Tables { dstar: &dstar, functionality: &functionality };

    let mut out = serde_json::Map::new();
    for (sample, r) in &calls {
        let num = |k: &str| r[k].as_u64().map(|v| v as u32);
        let texts = |k: &str| -> Option<Vec<String>> {
            r[k].as_array().map(|v| v.iter().filter_map(|t| t.as_str().map(str::to_string)).collect())
        };
        let variants = texts("Variants_called");
        let uncallable = texts("Uncallable_target_sites");
        let counts: Option<IndexMap<String, String>> = r["Variant_raw_count"]
            .as_object()
            .map(|m| m.iter().filter_map(|(k, v)| v.as_str().map(|c| (k.clone(), c.to_string()))).collect());
        let masked: Vec<(String, String)> = r["Masked_sites"]
            .as_array()
            .map(|v| v.iter().filter_map(|p| Some((p[0].as_str()?.to_string(), p[1].as_str()?.to_string()))).collect())
            .unwrap_or_default();
        let facts = CallFacts {
            view: CallView {
                total_cn: num("Total_CN"),
                cnv_group: r["CNV_group"].as_str(),
                spacer_cn: num("Spacer_CN"),
                cnv_consensus: r["CNV_consensus"].as_str(),
                exon9_cn: num("Exon9_CN"),
                genotype: r["Genotype"].as_str(),
                total_cn_raw: r["Total_CN_raw"].as_f64(),
            },
            variants_called: variants.as_deref(),
            raw_count: counts.as_ref(),
            uncallable: uncallable.as_deref(),
            resolved_by: r["Resolved_by"].as_str(),
            call_info: r["Call_info"].as_str(),
            masked: &masked,
        };
        out.insert(sample.clone(), block(&facts, &tables, &settings));
    }
    println!("{}", serde_json::to_string(&serde_json::Value::Object(out)).expect("a JSON object"));
}
