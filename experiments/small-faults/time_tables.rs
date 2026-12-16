// Build time of the table for three converted copies (RESULT.md, section 4). No sample has three, so the caller itself
// cannot show it. Copy to cyrius-rs/examples/, then: cargo build --release --example time_tables
use cyrius_rs::caller::construct_star_table::{get_hap_table, TableKind};
fn main() {
    let t = std::time::Instant::now();
    let sc = get_hap_table(cyrius_rs::data::STAR_TABLE, &[TableKind::Exon9X3]);
    println!("three converted copies: {} patterns, {:.2} s", sc.dhap_exon9_x3.len(), t.elapsed().as_secs_f64());
}
