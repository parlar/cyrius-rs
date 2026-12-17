//! One test on the whole output (item 5 of `docs/design/2026-12-03-six-trust-items.md`).
//!
//! The test builds a small BAM of simulated reads, runs the real binary on it, and checks the whole JSON
//! record and the TSV. The reads over CYP2D6 and CYP2D7 are cut from a slice of the public GRCh38
//! sequence, so the sample carries the reference on both genes: `*1/*1`, two copies of each gene. Over
//! the 50 control regions the reads carry `N`, because the caller only counts read starts there.
//!
//! What this test shows: the plumbing and the shape of the output. It does not show calling accuracy.
//! The reads have no base errors, even depth, MAPQ 60, and no mismapped reads between CYP2D6 and CYP2D7.
//!
//! Two kinds of expected values, kept apart:
//! - written by hand before the first run: the asserts marked "by hand";
//! - pinned from a run of the unchanged caller of commit `ecbba88`: `RECORD`, and the lines marked
//!   "pinned". They are a record of what the caller gives, not truth. Keys added by the six trust items
//!   are pinned from the first run of the work branch that adds them, and say so where they are pinned.
//!
//! With `WHOLE_OUTPUT_KEEP_DIR=<folder>` the test leaves a copy of the good BAM and its index there, as
//! `item5.bam` and `item5.bam.bai`.

use rust_htslib::bam::record::{Cigar, CigarString};
use rust_htslib::bam::{self, Read};
use std::path::{Path, PathBuf};
use std::process::Command;

const BIN: &str = env!("CARGO_BIN_EXE_cyrius-rs");
const CRATE: &str = env!("CARGO_MANIFEST_DIR");

// The slice of GRCh38, chr22:42,123,040 to 42,146,000. Made with samtools 1.23:
//   samtools faidx -n 60 GRCh38_full_analysis_set_plus_decoy_hla.fa chr22:42123040-42146000
const SLICE_FILE: &str = "tests/data/GRCh38_chr22_42123040_42146000.fa";
const W_START: usize = 42_123_040; // 1-based position of the first base of the slice
const W_END: usize = 42_146_000; // 1-based position of its last base
const SLICE_LEN: usize = 22_961;
const SLICE_MD5: &str = "d607acf4a9f3577197e35809bfe65f91"; // of the bases alone, without the line ends
const READ_LEN: usize = 150;
const STEP: usize = 3; // one read starts on every 0-based position that is a multiple of 3

/// The GRCh38 lengths of chr1 to chr22.
const CONTIG_LEN: [u64; 22] = [
    248_956_422, 242_193_529, 198_295_559, 190_214_555, 181_538_259, 170_805_979, 159_345_973, 145_138_636,
    138_394_717, 133_797_422, 135_086_622, 133_275_309, 114_364_328, 107_043_718, 101_991_189, 90_338_345,
    83_257_441, 80_373_285, 58_617_616, 64_444_167, 46_709_983, 50_818_468,
];

// The intended numbers of read starts. They are plain numbers on purpose: a check that shares the rule
// which places the reads cannot catch a wrong rule.
const CONTROL_REGIONS_WITH_667: usize = 38;
const CONTROL_REGIONS_WITH_666: usize = 12;
const GENE_REGIONS: [(&str, usize); 4] =
    [("CYP2D6plusREP6_hapcn2", 2947), ("REP7", 927), ("D7spacer_hapcn1", 517), ("CYP2D7", 2023)];
const READS_IN_ALL: usize = 40_942;
const SPACER: &str = "D7spacer_hapcn1";
/// Extra read starts in the spacer of the input with three copies of it: every second of the 517.
const EXTRA_SPACER_READS: usize = 258;

const TSV: &str = "Sample\tGenotype\tFilter\tConfidence\tActivity score\tPredicted phenotype\tPhasing_ambiguous\tLong_read_recommended\n\
                   s1\t*1/*1\tPASS\t1.00 (HIGH)\t2.0\tNormal Metabolizer\tfalse\tfalse\n";

/// The whole sample record of the good BAM: every key in the order of the file, with the text of its value.
/// Pinned from a run of the unchanged caller of commit `ecbba88`. `Tool_version` and `Tool_commit` hold a
/// placeholder. A new key of the output is a hand edit of this list.
const RECORD: &[(&str, &str)] = &[
    ("Coverage_MAD", r#"0.0"#),
    ("Median_depth", r#"50.025000000000006"#),
    ("REP7_MAPQ0_fraction", r#"0.0"#),
    ("Header_drops_multimappers", r#"false"#),
    ("Uncallable_target_sites", r#"[]"#),
    ("Total_CN", r#"4"#),
    ("Spacer_CN", r#"2"#),
    ("Total_CN_raw", r#"4.062"#),
    ("Spacer_CN_raw", r#"2.028"#),
    ("Variants_called", r#"[]"#),
    ("CNV_group", r#""cn2""#),
    ("Genotype", r#""*1/*1""#),
    ("Filter", r#""PASS""#),
    ("Confidence", r#""1.00""#),
    ("Confidence_label", r#""HIGH""#),
    ("Phasing_ambiguous", r#"false"#),
    ("Clinical_equivalence", r#""n/a""#),
    ("Long_read_recommended", r#"false"#),
    ("Raw_star_allele", r#"["*1_*1"]"#),
    ("Call_info", r#""unique_match""#),
    ("Exon9_CN", r#"2"#),
    ("CNV_consensus", r#""2,2,2,2,2""#),
    ("d67_snp_call", concat!(
        r#""2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,"#,
        r#"2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,"#,
        r#"2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2""#,
    )),
    ("d67_snp_raw", concat!(
        r#""2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,"#,
        r#"2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,"#,
        r#"2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2""#,
    )),
    ("Variant_raw_count", concat!(
        r#"{"g.42126611C>G":"0,46","g.42126656-42126657insAGTGGGCAC":"0,43","g.42126715C>T":"0,50","#,
        r#""g.42126758G>A":"0,50","g.42126877G>A":"0(0:0),50","g.42126914C>G":"0,50","g.42126914C>T":"0,50","#,
        r#""g.42126926G>A":"0,50","g.42127457C>T":"0,50","g.42127473C>T":"0(0:0),50","g.42127512C>T":"0,47","#,
        r#""g.42127514A>G":"0,50","g.42127523A>G":"0,50","g.42127533-42127534insAC":"0,47","#,
        r#""g.42127565T>C":"0,41","g.42127589C>T":"0,50","g.42127590G>A":"0,50","g.42127593G>C":"0,50","#,
        r#""g.42127593G>A":"0,50","g.42127602C>T":"0,50","g.42127605T>G":"0,50","g.42127608C>T":"0,50","#,
        r#""g.42127610T>C":"0,50","g.42127611C>T":"0,50","g.42127619T>G":"0,50","g.42127631C>G":"0,50","#,
        r#""g.42127634C>A":"0,50","g.42127803C>T":"0,50","g.42127841C>G":"0,50","g.42127842G>A":"0,50","#,
        r#""g.42127846delCACATCCGGATGTAGGATC":"0,49","g.42127852C>T":"0,50","g.42127853G>A":"0,50","#,
        r#""g.42127856T>G":"0,50","g.42127899T>C":"0,50","g.42127922A>G":"0,50","g.42127938T>G":"0,50","#,
        r#""g.42127941G>A":"0,50","g.42127963delG":"0,49","g.42127973T>C":"0(0:0),41","g.42128071C>G":"0,50","#,
        r#""g.42128160G>T":"0,50","g.42128174delCTT":"0,48","g.42128181A>T":"0,50","g.42128185C>T":"0,50","#,
        r#""g.42128201-42128202insA":"0,47","g.42128203delTCAG":"0,47","g.42128218-42128219insG":"0,47","#,
        r#""g.42128212G>A":"0,50","g.42128215G>A":"0,50","g.42128217G>T":"0,50","g.42128235G>A":"0,50","#,
        r#""g.42128242delT":"0,49","g.42128251delAGTT":"0,49","g.42128272T>G":"0,50","g.42128308C>A":"0,50","#,
        r#""g.42128325A>G":"0(0:0),49","g.42128326delGGA":"0,47","g.42128329G>A":"0,50","g.42128332C>T":"0,50","#,
        r#""g.42128340G>A":"0,50","g.42128351C>T":"0,50","g.42128445delCTGCC":"0,48","g.42128796delG":"0,49","#,
        r#""g.42128807C>T":"0,50","g.42128817star20complex":"0,47","g.42128812A>G":"0,50","#,
        r#""g.42128813G>A":"0,50","g.42128817-42128818insC":"0,48","g.42128815C>T":"0,50","#,
        r#""g.42128820-42128821insC":"0,49","g.42128848C>T":"0,50","g.42128864C>T":"0,50","#,
        r#""g.42128876C>T":"0,50","g.42128878C>A":"0,50","g.42128879A>G":"0,50","#,
        r#""g.42128903-42128904insTA":"0,49","g.42128926T>C":"0,50","#,
        r#""g.42128936-42128937insGGGGCGAAAGGGGCGAAA":"0,44","g.42128936-42128937insGGGGCGAAA":"0,44","#,
        r#""g.42128932C>T":"0,50","g.42128933G>A":"0,50","g.42128945C>T":"0,50","g.42129033C>A":"0,50","#,
        r#""g.42129033C>T":"0,50","g.42129036A>C":"0,49","g.42129037G>T":"0,50","g.42129042T>C":"0(0:0),50","#,
        r#""g.42129044G>A":"0,50","g.42129056C>G":"0,50","g.42129071T>A":"0,50","g.42129071T>G":"0,50","#,
        r#""g.42129075C>T":"0,50","g.42129084delA":"0,49","g.42129087G>C":"0,50","g.42129098T>C":"0,50","#,
        r#""g.42129113A>G":"0,50","g.42129130C>G":"0,50","g.42129132C>T":"0,50","g.42129134G>A":"0,50","#,
        r#""g.42129155C>T":"0,50","g.42129156A>G":"0,50","g.42129166A>C":"0,50","g.42129174C>A":"0(0:0),50","#,
        r#""g.42129180A>T":"0(0:0),50","g.42129183C>A":"0,50","g.42129183C>T":"0,50","g.42129740T>C":"0,50","#,
        r#""g.42129753C>G":"0,50","g.42129754G>A":"0,50","g.42129759C>T":"0,50","g.42129765T>C":"0,48","#,
        r#""g.42129770G>A":"0,50","g.42129770G>T":"0,50","g.42129771T>A":"0,50","g.42129779A>G":"0,50","#,
        r#""g.42129780C>T":"0,50","g.42129799G>C":"0,50","g.42129809T>C":"0,50","g.42129819G>T":"0,50","#,
        r#""g.42129821G>A":"0,50","g.42129827C>G":"0,50","g.42129836G>A":"0,50","g.42129880G>T":"0,50","#,
        r#""g.42129899C>T":"0,50","g.42129906G>A":"0,50","g.42130638G>A":"0,50","#,
        r#""g.42130655-42130656insA":"0,48","g.42130667C>T":"0,50","g.42130668C>T":"0,50","#,
        r#""g.42130670G>A":"0,50","g.42130692G>A":"0,50","g.42130710G>A":"0,50","g.42130715C>T":"0,50","#,
        r#""g.42130719G>A":"0,50","g.42130728delG":"0,49","g.42130761C>T":"0,50","g.42130773C>T":"0,50","#,
        r#""g.42130778G>A":"0,50","g.42130783-42130784insT":"0,49","g.42126578C>T":"0,100","#,
        r#""g.42126605G>A":"0,100","g.42126634A>C":"0,100","g.42126647C>T":"0,100","g.42126681G>C":"0,100","#,
        r#""g.42126697G>T":"0,100","g.42126719C>T":"0,100","g.42126735C>T":"0,100","g.42126746C>T":"0,100","#,
        r#""g.42126747G>A":"0,100","g.42126749C>T":"0,100","g.42126752C>T":"0,100","g.42126896G>A":"0,100","#,
        r#""g.42126904A>G":"0,100","g.42126956T>G":"0,100","g.42126962C>G":"0,100","#,
        r#""g.42126982-42126983delGA":"0,98","g.42129887A>C":"0,100","g.42129910C>G":"0,100","#,
        r#""g.42126938C>T":"50,50","g.42127526C>T":"0,50","g.42127556T>C":"0,50"}"#,
    )),
    ("Kmer_validation", r#"null"#),
    ("Resolver_posterior", r#"null"#),
    ("Resolved_by", r#"null"#),
    ("Phase_pairs", r#"null"#),
    ("Phase_pairs_truncated", r#"null"#),
    ("Tool_version", r#""<Tool_version>""#),
    ("Tool_commit", r#""<Tool_commit>""#),
    ("Flags", concat!(
        r#"{"strand_bias_all":false,"fuzzy_match":true,"phase_disambiguate":true,"phase_readpair":false,"#,
        r#""changepoint_hybrid":false,"het_check":false,"spacer_cn_check":false,"consistency_check":false,"#,
        r#""hmm_cnv":false,"clip_evidence":false,"d7_depth":false,"kmer_validation":false,"#,
        r#""candidate_ranking":false,"evidence_table":false,"zone_filter":false,"diplotype_list":false,"#,
        r#""split_filter":false}"#,
    )),
    // By hand (item 1 of the design page): a record with a Genotype has no no-call reason.
    ("No_call", r#"null"#),
    // By hand (item 3 of the design page): an exact match is not a repaired call.
    ("Repair", r#"null"#),
    // Pinned from the first run of the work branch with item 6, part 1 (not from ecbba88, which has no such key).
    ("CN_evidence", concat!(
        r#"{"total":{"raw_value":4.062,"scaled_value":2.031064260825496,"value_shift":0.985,"#,
        r#""posterior_cutoff":0.95,"p_value_cutoff":0.001,"best_state":4,"best_posterior":0.9999998809194666,"#,
        r#""best_tail_p":0.34743840429486006,"gate":null,"cn_source":"gmm","states":[{"cn":0,"mu":0.0,"#,
        r#""sd":0.032,"prior":0.001,"posterior":0.0},{"cn":1,"mu":0.5,"sd":0.03959797974644667,"prior":0.001,"#,
        r#""posterior":0.0},{"cn":2,"mu":1.0,"sd":0.056,"prior":0.005,"posterior":2.3609080280959203e-76},"#,
        r#"{"cn":3,"mu":1.5,"sd":0.06858571279792898,"prior":0.07,"posterior":1.0574115978313548e-14},{"cn":4,"#,
        r#""mu":2.0,"sd":0.07919595949289333,"prior":0.79,"posterior":0.9999998809194666},{"cn":5,"mu":2.5,"#,
        r#""sd":0.08854377448471464,"prior":0.12,"posterior":1.190805228723693e-7},{"cn":6,"mu":3.0,"#,
        r#""sd":0.09699484522385712,"prior":0.01,"posterior":2.3896440786604902e-24},{"cn":7,"mu":3.5,"#,
        r#""sd":0.10476640682967035,"prior":0.0007500000000000007,"posterior":1.5861391543536009e-46},{"cn":8,"#,
        r#""mu":4.0,"sd":0.112,"prior":0.0007500000000000007,"posterior":5.639465048784673e-71},{"cn":9,"#,
        r#""mu":4.5,"sd":0.11879393923933998,"prior":0.0007500000000000007,"posterior":1.0927878184904493e-97},"#,
        r#"{"cn":10,"mu":5.0,"sd":0.12521980673998823,"prior":0.0007500000000000007,"#,
        r#""posterior":5.5159258197169576e-126}]},"spacer":{"raw_value":2.028,"scaled_value":1.0141955667488334,"#,
        r#""value_shift":0.985,"posterior_cutoff":0.95,"p_value_cutoff":0.001,"best_state":2,"#,
        r#""best_posterior":0.999999999464198,"best_tail_p":0.41356132921414945,"gate":null,"states":[{"cn":0,"#,
        r#""mu":0.0,"sd":0.032,"prior":0.001,"posterior":1.8090607964495541e-221},{"cn":1,"mu":0.5,"#,
        r#""sd":0.04596194077712559,"prior":0.01,"posterior":1.1054917461710146e-29},{"cn":2,"mu":1.0,"#,
        r#""sd":0.065,"prior":0.87,"posterior":0.999999999464198},{"cn":3,"mu":1.505,"sd":0.07960841664045329,"#,
        r#""prior":0.1,"posterior":5.358020082424711e-10},{"cn":4,"mu":2.01,"sd":0.09192388155425119,"#,
        r#""prior":0.01,"posterior":2.7390914447351243e-28},{"cn":5,"mu":2.5149999999999997,"#,
        r#""sd":0.10277402395547233,"prior":0.001,"posterior":3.681493388991031e-50},{"cn":6,"#,
        r#""mu":3.0199999999999996,"sd":0.11258330249197702,"prior":0.001,"posterior":8.057612365079482e-73},"#,
        r#"{"cn":7,"mu":3.5249999999999995,"sd":0.1216038650701531,"prior":0.0017500000000000016,"#,
        r#""posterior":2.9419140146657968e-96},{"cn":8,"mu":4.029999999999999,"sd":0.13,"#,
        r#""prior":0.0017500000000000016,"posterior":1.4147239024243406e-120},{"cn":9,"mu":4.534999999999999,"#,
        r#""sd":0.13788582233137675,"prior":0.0017500000000000016,"posterior":2.5600725838292567e-145},{"cn":10,"#,
        r#""mu":5.039999999999999,"sd":0.14534441853748634,"prior":0.0017500000000000016,"#,
        r#""posterior":2.3389115235715465e-170}]}}"#,
    )),
    ("Structure_vote", concat!(
        r#"{"vote_tag":"cn2","tag_source":"vote","mismatch":false"#,
        r#","exon9_and_downstream":{"route":"total_minus_spacer","sites_with_call":null,"winner":null,"winner_count":null,"runner_up":null,"runner_up_count":null,"min_required":null,"value_used":2}"#,
        r#","exon9_to_intron4":{"sites_with_call":31,"winner":2,"winner_count":31,"runner_up":null,"runner_up_count":null,"min_required":18,"filled_from_neighbor":false,"value_used":2}"#,
        r#","intron4_to_intron1":{"sites_with_call":34,"winner":2,"winner_count":34,"runner_up":null,"runner_up_count":null,"min_required":19,"filled_from_neighbor":false,"value_used":2}"#,
        r#","intron1_upstream":{"sites_with_call":43,"winner":2,"winner_count":43,"runner_up":null,"runner_up_count":null,"min_required":25,"sites_equal_total_minus_2":43,"loose_rule_used":false,"value_used":2}}"#,
    )),
];

#[derive(Clone, Copy, PartialEq, Debug)]
enum Kind {
    /// Reads of the reference: must give `*1/*1` PASS.
    Good,
    /// Broken on purpose: the CYP2D7 base at the CYP2D6 position of every PSV row with two single bases.
    Cyp2d7BasesAtPsvRows,
    /// Broken on purpose: no `chr22` in the header, and no read on it.
    NoChr22,
    /// One read carries the alt base of the noisy target site `g.42127473C>T`. One read is one strand, so
    /// the caller's strand test at the noisy sites empties the alt count there.
    OneAltReadAtANoisySite,
    /// `*1/*2` or `*34/*39`: the caller's rare-allele list takes `*1/*2`. The control regions are uneven, and
    /// the header shows a step that drops multi-mapped reads.
    RareAllelePickInAPoorBam,
    /// `*1/*146` or `*2/*43`: the sites are too far apart for one read. Seven PSV sites in a row upstream of
    /// the gene carry the CYP2D7 base, which is what `--consistency-check` looks for. The spacer has the depth of
    /// three copies, which does not fit two copies of CYP2D6 and is what `--spacer-cn-check` looks for.
    TwoDiplotypesLeft,
    /// `*1/*142` or `*10/*22`: reads over two sites 18 bases apart show which.
    ReadsChooseTheDiplotype,
    /// Three variants that no diplotype of the table carries together, and no base at the `*4` site.
    NoExactMatchAndAnUnknownSite,
    /// `*1/*168`, the only diplotype with these two variants, but 41 of the 50 reads carry them instead of half. That
    /// is what the allele-balance check of `--consistency-check` looks for. The spacer has the depth of three copies.
    UnevenAlleleBalance,
}

impl Kind {
    /// Does the spacer have the depth of three copies? It does not fit two copies of CYP2D6.
    fn has_three_spacer_copies(self) -> bool {
        matches!(self, Kind::TwoDiplotypesLeft | Kind::UnevenAlleleBalance)
    }
}

/// Which reads over CYP2D6 carry a changed base: those of one of the two copies, or all. `OneUneven` is one copy
/// whose base is on 41 of the 50 reads over the site.
#[derive(Clone, Copy, PartialEq)]
enum Copies {
    One,
    OneUneven,
    Both,
}

/// The bases that differ from the reference in CYP2D6, as (1-based position, base, copies). By hand, from
/// `CYP2D6_target_variant_38.txt` and, for the seven sites from 42131111 on, `CYP2D6_SNP_38.txt`.
fn changed_bases(kind: Kind) -> &'static [(usize, u8, Copies)] {
    use Copies::{Both, One, OneUneven};
    match kind {
        Kind::RareAllelePickInAPoorBam => &[(42_126_611, b'G', One), (42_127_941, b'A', One)],
        Kind::TwoDiplotypesLeft => &[
            (42_126_611, b'G', One), (42_127_941, b'A', One), (42_130_715, b'T', One),
            (42_131_111, b'C', Both), (42_131_112, b'C', Both), (42_131_118, b'C', Both), (42_131_119, b'A', Both),
            (42_131_122, b'C', Both), (42_131_125, b'G', Both), (42_131_145, b'C', Both),
        ],
        Kind::ReadsChooseTheDiplotype => &[
            (42_126_611, b'G', One), (42_129_130, b'G', One), (42_129_754, b'A', One), (42_130_692, b'A', One),
            (42_130_710, b'A', One),
        ],
        Kind::NoExactMatchAndAnUnknownSite => {
            &[(42_127_941, b'A', One), (42_129_075, b'T', One), (42_130_715, b'T', One), (42_128_945, b'N', Both)]
        }
        Kind::UnevenAlleleBalance => &[(42_128_864, b'T', OneUneven), (42_130_667, b'T', OneUneven)],
        _ => &[],
    }
}

const NOISY_SITE: &str = "g.42127473C>T";
const NOISY_SITE_POS: usize = 42_127_473; // 1-based

struct Region {
    contig: String,
    start: usize, // 0-based, as in the region table
    end: usize,   // 0-based, not included
    name: String,
    control: bool,
}

/// The rows of one of the caller's own tables, split at white space; comment lines are left out.
fn rows(name: &str) -> Vec<Vec<String>> {
    let path = format!("{CRATE}/data/{name}");
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| l.split_whitespace().map(str::to_owned).collect())
        .collect()
}

fn pos(row: &[String], column: usize) -> usize {
    row[column].parse().unwrap_or_else(|_| panic!("not a position: {}", row[column]))
}

fn regions() -> Vec<Region> {
    let out: Vec<Region> = rows("CYP2D6_region_38.bed")
        .iter()
        .map(|r| Region { contig: r[0].clone(), start: pos(r, 1), end: pos(r, 2), name: r[3].clone(), control: r[4] == "norm" })
        .collect();
    let controls = out.iter().filter(|r| r.control).count();
    assert_eq!((controls, out.len()), (50, 54), "the region table does not hold 50 control regions and 4 others");
    out
}

/// MD5 as text, through htslib, so that no new crate is needed.
fn md5_hex(data: &[u8]) -> String {
    use rust_htslib::htslib;
    let mut digest = [0u8; 16];
    let mut hex = [0 as std::os::raw::c_char; 33];
    // SAFETY: the context is made, used and freed inside this block. The two buffers have the sizes
    // htslib asks for: 16 bytes for the digest, 33 for its text with the closing zero.
    unsafe {
        let ctx = htslib::hts_md5_init();
        assert!(!ctx.is_null(), "htslib gave no MD5 context");
        htslib::hts_md5_update(ctx, data.as_ptr().cast(), data.len() as std::os::raw::c_ulong);
        htslib::hts_md5_final(digest.as_mut_ptr(), ctx);
        htslib::hts_md5_hex(hex.as_mut_ptr(), digest.as_ptr());
        htslib::hts_md5_destroy(ctx);
        std::ffi::CStr::from_ptr(hex.as_ptr()).to_str().expect("MD5 text").to_owned()
    }
}

/// The bases of the slice. Stops if the file does not have the pinned length and checksum.
fn read_slice() -> Vec<u8> {
    let path = format!("{CRATE}/{SLICE_FILE}");
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let seq: Vec<u8> = text.lines().filter(|l| !l.starts_with('>')).flat_map(|l| l.trim().bytes()).collect();
    assert_eq!(seq.len(), SLICE_LEN, "the slice does not have the pinned length");
    assert_eq!(md5_hex(&seq), SLICE_MD5, "the slice does not have the pinned checksum");
    assert!(seq.iter().all(|b| b"ACGT".contains(b)), "the slice holds something else than A, C, G and T");
    seq
}

/// Does the string `s` sit in the slice at the 1-based position `at`? The tables write some bases in lower case.
fn sits(seq: &[u8], at: usize, s: &str) -> bool {
    let i = at - W_START;
    seq.get(i..i + s.len()).is_some_and(|w| w.eq_ignore_ascii_case(s.as_bytes()))
}

/// Does one of the strings of a comma list sit there?
fn one_sits(seq: &[u8], at: usize, list: &str) -> bool {
    list.split(',').any(|s| sits(seq, at, s))
}

/// Every table row must find in the slice the string this list says it has. The list is held by hand:
/// for each table, which column the reference carries, and the one haplotype row that differs.
fn check_tables_against_the_slice(seq: &[u8]) {
    // PSV table: a listed CYP2D6 string at the CYP2D6 position, a listed CYP2D7 string at the CYP2D7 position.
    let psv = rows("CYP2D6_SNP_38.txt");
    assert_eq!(psv.len(), 117, "rows of the PSV table");
    for r in &psv {
        assert!(one_sits(seq, pos(r, 1), &r[2]) && one_sits(seq, pos(r, 3), &r[4]), "PSV row at {}", r[1]);
    }
    // Target-variant table: a listed ref string at the CYP2D6 position, and no alt string there.
    let targets = rows("CYP2D6_target_variant_38.txt");
    assert_eq!(targets.len(), 140, "rows of the target-variant table");
    for r in &targets {
        assert!(one_sits(seq, pos(r, 1), &r[4]) && !one_sits(seq, pos(r, 1), &r[2]), "target-variant row {}", r[6]);
    }
    // Homology table: a listed ref string at both positions.
    let homology = rows("CYP2D6_target_variant_homology_region_38.txt");
    assert_eq!(homology.len(), 19, "rows of the homology table");
    for r in &homology {
        assert!(one_sits(seq, pos(r, 1), &r[4]) && one_sits(seq, pos(r, 3), &r[4]), "homology row {}", r[6]);
    }
    // Haplotype table: the first string of the CYP2D6 column at the CYP2D6 position. The row at 42126611
    // is the one that differs: the reference carries the string of its other column there.
    let haplotype = rows("CYP2D6_haplotype_38.txt");
    assert_eq!(haplotype.len(), 9, "rows of the haplotype table");
    for r in &haplotype {
        let first = |column: usize| r[column].split(',').next().expect("a string");
        if r[1] == "42126611" {
            assert!(!sits(seq, pos(r, 1), first(2)) && sits(seq, pos(r, 1), first(4)), "haplotype row at 42126611");
        } else {
            assert!(sits(seq, pos(r, 1), first(2)), "haplotype row at {}", r[1]);
        }
    }
    // The 19 bases the caller searches for at the insertion site g.42128936: once in CYP2D6, once in CYP2D7.
    for at in [42_128_926, 42_142_621] {
        assert!(sits(seq, at, "TTGGGGCGAAAGGGGCGTC"), "the 19 bases of the insertion site at {at}");
    }
}

/// The bin of a read in the BAM index scheme (SAM specification, section 5.3). htslib writes the bin of
/// a record as it is given, so it is worked out here. `start` is 0-based, `end` is not included.
fn reg2bin(start: usize, end: usize) -> u16 {
    let end = end - 1;
    for (shift, first_bin) in [(14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)] {
        if start >> shift == end >> shift {
            return (first_bin + (start >> shift)) as u16;
        }
    }
    0
}

/// Build the BAM and its index in `dir`. Stops if a check of the slice, the tables or the finished BAM fails.
fn make_bam(dir: &Path, kind: Kind) -> PathBuf {
    let mut seq = read_slice();
    check_tables_against_the_slice(&seq);
    if kind == Kind::Cyp2d7BasesAtPsvRows {
        let mut changed = 0;
        for r in rows("CYP2D6_SNP_38.txt") {
            if r[2].len() == 1 && r[4].len() == 1 {
                seq[pos(&r, 1) - W_START] = r[4].as_bytes()[0].to_ascii_uppercase();
                changed += 1;
            }
        }
        assert_eq!(changed, 115, "PSV rows with two single bases");
    }
    let contigs: Vec<String> =
        (1..=22).filter(|i| !(kind == Kind::NoChr22 && *i == 22)).map(|i| format!("chr{i}")).collect();
    let tid_of = |contig: &str| contigs.iter().position(|c| c == contig);
    let regions = regions();

    // The reads: (index of the contig, 0-based start, bases).
    let mut reads: Vec<(usize, usize, Vec<u8>)> = Vec::new();
    let mut controls = 0;
    for r in regions.iter().filter(|r| r.control) {
        let Some(tid) = tid_of(&r.contig) else { continue }; // chr22 is left out on purpose
        let third = controls % 3; // used by the poor BAM only
        controls += 1;
        for (k, start) in (r.start.div_ceil(STEP) * STEP..r.end).step_by(STEP).enumerate() {
            // The poor BAM: one control region in three lacks every fourth read, one in three has it twice.
            let copies = match (kind, third, k % 4) {
                (Kind::RareAllelePickInAPoorBam, 1, 0) => 0,
                (Kind::RareAllelePickInAPoorBam, 2, 0) => 2,
                _ => 1,
            };
            for _ in 0..copies {
                reads.push((tid, start, vec![b'N'; READ_LEN]));
            }
        }
    }
    if let Some(tid) = tid_of("chr22") {
        let first = W_START - 1; // 0-based start of the slice
        assert_eq!(first % STEP, 0, "the slice does not start on the grid of read starts");
        let spacer = regions.iter().find(|r| r.name == SPACER).expect("the spacer region");
        for (k, start) in (first..=W_END - READ_LEN).step_by(STEP).enumerate() {
            let bases = seq[start - first..start - first + READ_LEN].to_vec();
            if kind.has_three_spacer_copies() && spacer.start <= start && start < spacer.end && k % 2 == 0 {
                reads.push((tid, start, bases.clone())); // the third copy of the spacer
            }
            reads.push((tid, start, bases));
        }
    }
    reads.sort_by_key(|r| (r.0, r.1));
    if let Some(tid) = tid_of("chr22") {
        for (i, read) in reads.iter_mut().enumerate().filter(|(_, r)| r.0 == tid) {
            for &(at, base, copies) in changed_bases(kind) {
                // Reads 0, 1, 4, 5, 8, 9, ... are copy one, so both strands of it are there.
                let carries = match copies {
                    Copies::Both => true,
                    Copies::One => (i / 2) % 2 == 0,
                    Copies::OneUneven => !matches!(i % 11, 0 | 6), // 9 of 50 reads in a row do not, on both strands
                };
                if carries && read.1 < at && at <= read.1 + READ_LEN {
                    read.2[at - 1 - read.1] = base;
                }
            }
        }
    }
    if kind == Kind::OneAltReadAtANoisySite {
        let row = rows("CYP2D6_target_variant_38.txt").into_iter().find(|r| r[6] == NOISY_SITE).expect("the row of the noisy site");
        assert_eq!((pos(&row, 1), row[2].len(), row[4].len()), (NOISY_SITE_POS, 1, 1), "the row of the noisy site");
        let tid = tid_of("chr22").expect("chr22 is in this input");
        let at = NOISY_SITE_POS - 1; // 0-based
        // The 26th read over the site: the site sits near the middle of it.
        let read = reads.iter_mut().filter(|r| r.0 == tid && r.1 <= at && at < r.1 + READ_LEN).nth(25).expect("a read over the site");
        assert!(read.2[at - read.1].eq_ignore_ascii_case(&row[4].as_bytes()[0]), "the read carries the ref base at the site");
        read.2[at - read.1] = row[2].as_bytes()[0].to_ascii_uppercase();
    }

    let mut header = bam::header::Header::new();
    let mut hd = bam::header::HeaderRecord::new(b"HD");
    hd.push_tag(b"VN", "1.6");
    hd.push_tag(b"SO", "coordinate");
    header.push_record(&hd);
    for contig in &contigs {
        let number: usize = contig[3..].parse().expect("a contig number");
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", contig);
        sq.push_tag(b"LN", CONTIG_LEN[number - 1]);
        header.push_record(&sq);
    }
    if kind == Kind::RareAllelePickInAPoorBam {
        let mut pg = bam::header::HeaderRecord::new(b"PG");
        pg.push_tag(b"ID", "samtools");
        pg.push_tag(b"PN", "samtools");
        pg.push_tag(b"CL", "samtools view -b -q 1 in.bam");
        header.push_record(&pg);
    }
    let path = dir.join(format!("{kind:?}.bam"));
    {
        let mut out = bam::Writer::from_path(&path, &header, bam::Format::Bam).expect("open the BAM for writing");
        let cigar = CigarString(vec![Cigar::Match(READ_LEN as u32)]);
        let quality = [30u8; READ_LEN];
        for (i, (tid, start, bases)) in reads.iter().enumerate() {
            let mut rec = bam::Record::new();
            rec.set(format!("r{i:06}").as_bytes(), Some(&cigar), bases, &quality);
            rec.set_tid(*tid as i32);
            rec.set_pos(*start as i64);
            rec.set_bin(reg2bin(*start, *start + READ_LEN));
            rec.set_mapq(60);
            rec.set_flags(if i % 2 == 0 { 0 } else { 16 }); // forward and reverse strand in turn
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_insert_size(0);
            out.write(&rec).expect("write a read");
        }
    }
    bam::index::build(&path, None::<&PathBuf>, bam::index::Type::Bai, 1).expect("index the BAM");
    check_bam(&path, &contigs, &regions, kind, &reads);
    path
}

/// Read the finished BAM back and check it three ways. It holds exactly the reads that were made. The
/// read starts per region are the intended plain numbers. And at every PSV row the reads carry a string
/// the input must have there: this is found through the table's own positions, not through the rule
/// that cut the reads from the slice.
fn check_bam(path: &Path, contigs: &[String], regions: &[Region], kind: Kind, made: &[(usize, usize, Vec<u8>)]) {
    let mut reader = bam::Reader::from_path(path).expect("open the BAM for reading");
    let mut got: Vec<(usize, usize, Vec<u8>)> = Vec::with_capacity(made.len());
    for (i, rec) in reader.records().enumerate() {
        let rec = rec.expect("read a record");
        assert_eq!(rec.mapq(), 60, "MAPQ of read {i}");
        assert_eq!(rec.flags(), if i % 2 == 0 { 0 } else { 16 }, "flag of read {i}");
        assert_eq!(rec.cigar().to_string(), format!("{READ_LEN}M"), "CIGAR of read {i}");
        assert!(rec.qual().iter().all(|q| *q == 30), "base quality of read {i}");
        got.push((rec.tid() as usize, rec.pos() as usize, rec.seq().as_bytes()));
    }
    assert!(got == made, "the BAM does not hold the reads that were made");

    let count = |r: &Region| -> Option<usize> {
        let tid = contigs.iter().position(|c| *c == r.contig)?;
        Some(got.iter().filter(|(t, p, _)| *t == tid && r.start <= *p && *p < r.end).count())
    };
    let (mut with_666, mut with_667) = (0, 0);
    let poor = kind == Kind::RareAllelePickInAPoorBam;
    for r in regions.iter().filter(|r| r.control) {
        match count(r) {
            Some(666) => with_666 += 1,
            Some(667) => with_667 += 1,
            Some(499 | 500 | 833 | 834) if poor => {} // a quarter of 666 or 667 reads away, or there twice
            None if kind == Kind::NoChr22 => {} // a control region on chr22, left out on purpose
            other => panic!("control region {}: {other:?} read starts, intended 666 or 667", r.name),
        }
    }
    let Some(chr22) = contigs.iter().position(|c| c == "chr22") else {
        return; // the checks for chr22 do not apply to the input without it
    };
    if poor {
        assert_eq!(with_667 + with_666, 17, "control regions left as they are in the poor BAM");
    } else {
        assert_eq!(
            (with_667, with_666),
            (CONTROL_REGIONS_WITH_667, CONTROL_REGIONS_WITH_666),
            "control regions with 667 and with 666 read starts"
        );
    }
    for (name, intended) in GENE_REGIONS {
        let region = regions.iter().find(|r| r.name == name).unwrap_or_else(|| panic!("no region {name}"));
        let extra = if kind.has_three_spacer_copies() && name == SPACER { EXTRA_SPACER_READS } else { 0 };
        assert_eq!(count(region), Some(intended + extra), "read starts in {name}");
    }
    if !poor {
        let extra = if kind.has_three_spacer_copies() { EXTRA_SPACER_READS } else { 0 };
        assert_eq!(made.len(), READS_IN_ALL + extra, "reads in all");
    }

    for r in rows("CYP2D6_SNP_38.txt") {
        // the input broken on purpose carries the CYP2D7 base at the CYP2D6 position of these rows
        let changed = kind == Kind::Cyp2d7BasesAtPsvRows && r[2].len() == 1 && r[4].len() == 1;
        let listed = if changed { &r[4] } else { &r[2] };
        let at = pos(&r, 1) - 1; // 0-based
        // a kind with changed bases: its own base is right there too
        let own = changed_bases(kind).iter().find(|c| c.0 == at + 1).map(|c| c.1);
        let longest = listed.split(',').map(str::len).max().expect("a string");
        let mut covering = 0;
        for (tid, start, bases) in &got {
            if *tid == chr22 && *start <= at && at + longest <= *start + READ_LEN {
                let here = &bases[at - start..];
                assert!(
                    listed.split(',').any(|s| here[..s.len()].eq_ignore_ascii_case(s.as_bytes())) || own == Some(here[0]),
                    "the read at {start} does not carry {listed} at the PSV position {}",
                    r[1]
                );
                covering += 1;
            }
        }
        assert!(covering > 0, "no read covers the PSV position {}", r[1]);
    }
}

struct Run {
    success: bool,
    json_text: String,
    tsv: String,
    /// The last lines of the caller's log, for the message of a failed check.
    log_tail: String,
    /// Every line of the log without its time, apart from the lines that name the flags or the output files.
    log: Vec<String>,
}

/// Removes the work folder when the test ends, also when a check stops it.
struct WorkFolder(PathBuf);

impl Drop for WorkFolder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// Build the BAM of `kind`, run the binary on it, and return what it wrote.
fn run_caller(kind: Kind) -> Run {
    let dir = std::env::temp_dir().join(format!("cyrius_whole_output_{kind:?}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("make the work folder");
    let _work = WorkFolder(dir.clone());
    let bam = make_bam(&dir, kind);
    if let (Kind::Good, Some(keep)) = (kind, std::env::var_os("WHOLE_OUTPUT_KEEP_DIR")) {
        let keep = PathBuf::from(keep);
        std::fs::create_dir_all(&keep).expect("make the folder to keep the BAM in");
        std::fs::copy(&bam, keep.join("item5.bam")).expect("keep the BAM");
        std::fs::copy(bam.with_extension("bam.bai"), keep.join("item5.bam.bai")).expect("keep the index");
    }
    run_binary(&bam, &dir.join("out"), &[])
}

/// Run the binary on `bam` with `flags`, writing to `out`, and return what it wrote.
fn run_binary(bam: &Path, out: &Path, flags: &[&str]) -> Run {
    let output = Command::new(BIN)
        .args(["-i", bam.to_str().unwrap(), "-o", out.to_str().unwrap(), "--id", "s1"])
        .args(flags)
        .output()
        .expect("spawn cyrius-rs");
    let log = String::from_utf8_lossy(&output.stderr);
    let lines: Vec<&str> = log.lines().collect();
    let log_tail = lines[lines.len().saturating_sub(12)..].join("\n");
    let log = lines
        .iter()
        .filter(|l| !l.contains("Experimental features: ") && !l.contains("Writing to "))
        .map(|l| l.split_once(' ').map_or(*l, |(_, rest)| rest).to_owned())
        .collect();
    let json_text = std::fs::read_to_string(out.join("s1.json"));
    let tsv = std::fs::read_to_string(out.join("s1.tsv"));
    Run {
        success: output.status.success(),
        json_text: json_text.unwrap_or_else(|e| panic!("s1.json: {e}; the caller's log ends:\n{log_tail}")),
        tsv: tsv.unwrap_or_else(|e| panic!("s1.tsv: {e}; the caller's log ends:\n{log_tail}")),
        log_tail,
        log,
    }
}

fn record(run: &Run) -> serde_json::Value {
    let mut json: serde_json::Value = serde_json::from_str(&run.json_text).expect("the output is JSON");
    json["s1"].take()
}

fn keys(record: &serde_json::Value) -> Vec<&str> {
    record.as_object().expect("the record is an object").keys().map(String::as_str).collect()
}

fn pinned_keys() -> Vec<&'static str> {
    RECORD.iter().map(|(key, _)| *key).collect()
}

/// The text of the JSON file with the tool version and the commit replaced by their placeholders.
fn with_placeholders(text: &str, record: &serde_json::Value) -> String {
    let mut out = text.to_owned();
    for key in ["Tool_version", "Tool_commit"] {
        let value = record[key].as_str().unwrap_or_else(|| panic!("{key} is not a text"));
        let written = format!("\"{key}\":\"{value}\"");
        assert_eq!(out.matches(&written).count(), 1, "{key} is not written exactly once");
        out = out.replace(&written, &format!("\"{key}\":\"<{key}>\""));
    }
    out
}

#[test]
fn reads_of_the_reference_give_star1_star1_pass_and_the_whole_pinned_output() {
    let run = run_caller(Kind::Good);
    assert!(run.success, "exit status; the caller's log ends:\n{}", run.log_tail);
    let rec = record(&run);

    // By hand, written before the first run.
    assert_eq!(rec["Genotype"], "*1/*1", "the caller's log ends:\n{}", run.log_tail);
    assert_eq!(rec["Filter"], "PASS", "the caller's log ends:\n{}", run.log_tail);
    assert_eq!(rec["Total_CN"], 4);
    assert_eq!(rec["Spacer_CN"], 2);
    assert_eq!(rec["CNV_group"], "cn2");
    assert_eq!(rec["Call_info"], "unique_match");
    let depth = rec["Median_depth"].as_f64().expect("Median_depth is a number");
    assert!((49.5..=50.5).contains(&depth), "Median_depth is {depth}, not about 50");
    assert_eq!(rec["REP7_MAPQ0_fraction"], 0.0);
    assert_eq!(rec["Header_drops_multimappers"], false);
    let total_raw = rec["Total_CN_raw"].as_f64().expect("Total_CN_raw is a number");
    let spacer_raw = rec["Spacer_CN_raw"].as_f64().expect("Spacer_CN_raw is a number");
    assert!((3.5..=4.5).contains(&total_raw), "Total_CN_raw is {total_raw}");
    assert!((1.5..=2.5).contains(&spacer_raw), "Spacer_CN_raw is {spacer_raw}");
    // By hand: 140 target-variant rows, 19 homology rows, and three entries that the haplotype steps add.
    // The first number is 0 everywhere but at g.42126938C>T. There the haplotype step counts the reads
    // with the CYP2D7 base over the CYP2D6 and the CYP2D7 position together, and GRCh38 has that base in CYP2D7.
    let counts = rec["Variant_raw_count"].as_object().expect("Variant_raw_count is an object");
    assert_eq!(counts.len(), 162, "entries of Variant_raw_count");
    for added in ["g.42126938C>T", "g.42127526C>T", "g.42127556T>C"] {
        assert!(counts.contains_key(added), "no entry {added}");
    }
    for (name, value) in counts {
        let text = value.as_str().unwrap_or_else(|| panic!("{name} is not a text"));
        if name == "g.42126938C>T" {
            assert_eq!(text, "50,50", "{name}");
        } else {
            let first: String = text.chars().take_while(char::is_ascii_digit).collect();
            assert_eq!(first, "0", "{name} reads {text}");
        }
    }
    // By hand (item 6 of the design page): the copy-number evidence names the called states.
    assert_eq!(rec["CN_evidence"]["total"]["best_state"], 4, "best state of the total copy number");
    assert_eq!(rec["CN_evidence"]["spacer"]["best_state"], 2, "best state of the spacer");
    // By hand (item 1): a call has no no-call reason.
    assert!(rec["No_call"].is_null(), "No_call is {}", rec["No_call"]);
    // By hand (item 6 part 2): the tag came from the vote, and the vote worked out again agrees with it.
    // Every site of a reference read set is called 2, so each zone counts all its sites: 31, 34 and 43.
    assert_eq!(rec["Structure_vote"]["tag_source"], "vote");
    assert_eq!(rec["Structure_vote"]["mismatch"], false);
    for (zone, sites) in [("exon9_to_intron4", 31), ("intron4_to_intron1", 34), ("intron1_upstream", 43)] {
        assert_eq!(rec["Structure_vote"][zone]["winner_count"], sites, "{zone}");
    }
    assert_eq!(keys(&rec), pinned_keys(), "the key list");
    assert_eq!(run.tsv, TSV, "the TSV");

    // Pinned: the whole JSON file, as text.
    let pinned = format!(
        "{{\"s1\":{{{}}}}}",
        RECORD.iter().map(|(key, value)| format!("\"{key}\":{value}")).collect::<Vec<_>>().join(",")
    );
    let got = with_placeholders(&run.json_text, &rec);
    if got != pinned {
        let differing: Vec<&str> = RECORD
            .iter()
            .filter(|(key, value)| !got.contains(&format!("\"{key}\":{value},")) && !got.contains(&format!("\"{key}\":{value}}}}}")))
            .map(|(key, _)| *key)
            .collect();
        let at = got.bytes().zip(pinned.bytes()).position(|(a, b)| a != b).unwrap_or(got.len().min(pinned.len()));
        let near = |text: &str| text.get(at.saturating_sub(40)..(at + 40).min(text.len())).unwrap_or("").to_owned();
        panic!(
            "the JSON file is not the pinned one. First difference at byte {at}.\n  file:   {}\n  pinned: {}\n\
             keys whose pinned text was not found (the list is empty when only a key was added): {differing:?}",
            near(&got),
            near(&pinned)
        );
    }
}

#[test]
fn cyp2d7_bases_at_the_psv_rows_do_not_give_star1_star1() {
    let run = run_caller(Kind::Cyp2d7BasesAtPsvRows);
    assert!(run.success, "exit status; the caller's log ends:\n{}", run.log_tail);
    let rec = record(&run);
    assert_eq!(keys(&rec), pinned_keys(), "the key list");
    // By hand: this is all the check asks. Which no-call path the run takes is reported, not asserted.
    assert_ne!(rec["Genotype"], "*1/*1");
}

#[test]
fn a_header_without_chr22_gives_no_call() {
    let run = run_caller(Kind::NoChr22);
    assert!(run.success, "exit status; the caller's log ends:\n{}", run.log_tail);
    let rec = record(&run);
    assert_eq!(keys(&rec), pinned_keys(), "the key list");
    // By hand.
    assert!(rec["Genotype"].is_null(), "Genotype is {}", rec["Genotype"]);
    // Pinned from a run of the unchanged caller of commit ecbba88: the caller counts 0 reads on the
    // missing contig, takes that as 0 copies, and goes on until the CNV group cannot be reported.
    assert_eq!(rec["Total_CN"], 0);
    assert_eq!(rec["Spacer_CN"], 0);
    assert!(rec["CNV_group"].is_null(), "CNV_group is {}", rec["CNV_group"]);
    assert_eq!(rec["CNV_consensus"], "2,0,0,0,0");
    // By hand (item 1 of the design page): the reason names the missing contig, and `path` is the reason of
    // the path the run ended in, the CNV group that cannot be reported (as pinned above).
    let no_call = rec["No_call"].as_object().expect("No_call is an object");
    assert_eq!(no_call.keys().collect::<Vec<_>>(), ["reason", "contig", "path"]);
    assert_eq!(rec["No_call"]["reason"], "cyp2d6_contig_not_in_header");
    assert_eq!(rec["No_call"]["contig"], "chr22");
    assert_eq!(rec["No_call"]["path"], "cnv_group_not_reportable");
    // By hand: with a total copy number of 0 the vote gives no tag, and no fallback flag is on.
    assert!(rec["Structure_vote"]["vote_tag"].is_null(), "vote_tag is {}", rec["Structure_vote"]["vote_tag"]);
    assert_eq!(rec["Structure_vote"]["tag_source"], "none");
    assert_eq!(rec["Structure_vote"]["mismatch"], false);
}

/// Item 4: each flag of the classes "log only" and "JSON block only" leaves the TSV as it is, and the JSON
/// as it is apart from `Flags` and the flag's own block.
/// `--split-filter` adds two keys; its own tests below (`with_split_filter`) compare byte by byte.
#[test]
fn log_only_and_json_block_flags_change_no_output_but_their_own() {
    let dir = std::env::temp_dir().join(format!("cyrius_whole_output_flags_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("make the work folder");
    let _work = WorkFolder(dir.clone());
    let bam = make_bam(&dir, Kind::Good);
    let base_run = run_binary(&bam, &dir.join("out_none"), &[]);
    assert!(base_run.success, "exit status; the caller's log ends:\n{}", base_run.log_tail);
    let base = record(&base_run);
    // (flag, its field in Flags, the JSON block it fills or adds)
    let cases: [(&str, &str, Option<&str>); 7] = [
        ("--het-check", "het_check", None),
        ("--clip-evidence", "clip_evidence", None),
        ("--d7-depth", "d7_depth", None),
        ("--kmer-validation", "kmer_validation", Some("Kmer_validation")),
        ("--candidate-ranking", "candidate_ranking", Some("Candidate_ranking")),
        ("--evidence-table", "evidence_table", Some("Evidence")),
        ("--diplotype-list", "diplotype_list", Some("Diplotype_list")),
    ];
    for (flag, field, block) in cases {
        let run = run_binary(&bam, &dir.join(format!("out_{field}")), &[flag]);
        assert!(run.success, "{flag}: exit status; the caller's log ends:\n{}", run.log_tail);
        assert_eq!(run.tsv, base_run.tsv, "{flag}: the TSV");
        let mut with = record(&run);
        let mut without = base.clone();
        // Flags differs in the flag's own field, and only there.
        assert_eq!(without["Flags"][field], false, "{flag}: Flags.{field} without the flag");
        assert_eq!(with["Flags"][field], true, "{flag}: Flags.{field} with the flag");
        with["Flags"][field] = serde_json::json!(false);
        assert_eq!(with["Flags"], without["Flags"], "{flag}: Flags apart from {field}");
        if let Some(block) = block {
            assert!(!with[block].is_null(), "{flag}: {block} is null with the flag");
            assert!(without[block].is_null(), "{flag}: {block} is {} without the flag", without[block]);
            with.as_object_mut().unwrap().remove(block);
            without.as_object_mut().unwrap().remove(block);
        }
        assert_eq!(with, without, "{flag}: the JSON apart from Flags and {block:?}");
    }
}

/// Equal JSON values: same keys in the same order, numbers within 1e-9 * |want| (relative at every size, so
/// a tiny fit is checked as closely as a large one, and 0 equals only 0).
fn same(got: &serde_json::Value, want: &serde_json::Value) -> bool {
    use serde_json::Value::{Array, Number, Object};
    match (got, want) {
        (Number(a), Number(b)) => {
            let (a, b) = (a.as_f64().unwrap(), b.as_f64().unwrap());
            (a - b).abs() <= 1e-9 * b.abs()
        }
        (Array(a), Array(b)) => a.len() == b.len() && a.iter().zip(b).all(|(x, y)| same(x, y)),
        (Object(a), Object(b)) => {
            a.len() == b.len() && a.iter().zip(b).all(|((ka, va), (kb, vb))| ka == kb && same(va, vb))
        }
        _ => got == want,
    }
}

/// The diplotype list of the simulated sample: the whole block, pinned. The expected text is what the second
/// program (`experiments/candidate-set/list_model.py`) gives for the pinned record above.
#[test]
fn the_diplotype_list_of_the_simulated_sample_is_the_pinned_block() {
    let dir = std::env::temp_dir().join(format!("cyrius_whole_output_list_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("make the work folder");
    let _work = WorkFolder(dir.clone());
    let bam = make_bam(&dir, Kind::Good);
    let run = run_binary(&bam, &dir.join("out_list"), &["--diplotype-list"]);
    assert!(run.success, "exit status; the caller's log ends:\n{}", run.log_tail);
    let rec = record(&run);
    let want: serde_json::Value = serde_json::from_str(DIPLOTYPE_LIST).expect("the pinned block is JSON");
    assert!(same(&rec["Diplotype_list"], &want), "got {}\nwant {}", rec["Diplotype_list"], want);
    // The key sits after Evidence (absent here) and before the trust keys, which stay last.
    let all = keys(&rec);
    let at = all.iter().position(|k| *k == "Diplotype_list").expect("the key is in the record");
    assert_eq!(&all[at..], ["Diplotype_list", "No_call", "Repair", "CN_evidence", "Structure_vote"]);
}

/// A sample without a call (no `chr22` in the header), with the flag: the block says `no_list`, and nothing
/// else in the output changes.
#[test]
fn the_diplotype_list_of_a_sample_without_a_call_is_no_list() {
    let dir = std::env::temp_dir().join(format!("cyrius_whole_output_list_no_call_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("make the work folder");
    let _work = WorkFolder(dir.clone());
    let bam = make_bam(&dir, Kind::NoChr22);
    let plain = run_binary(&bam, &dir.join("out_plain"), &[]);
    let run = run_binary(&bam, &dir.join("out_list"), &["--diplotype-list"]);
    assert!(plain.success && run.success, "exit status; the caller's log ends:\n{}", run.log_tail);
    assert_eq!(run.tsv, plain.tsv, "the TSV");
    let mut with = record(&run);
    let without = record(&plain);
    {
        let all = keys(&with);
        let at = all.iter().position(|k| *k == "Diplotype_list").expect("the key is in the record");
        assert_eq!(&all[at..], ["Diplotype_list", "No_call", "Repair", "CN_evidence", "Structure_vote"]);
    }
    let block = with.as_object_mut().unwrap().remove("Diplotype_list").expect("the key is in the record");
    assert_eq!(block["Status"], "no_list");
    let reasons: Vec<&str> = block["Reason"].as_array().unwrap().iter().map(|r| r.as_str().unwrap()).collect();
    assert!(reasons.contains(&"total_cn") && reasons.contains(&"genotype"), "the reasons are {reasons:?}");
    assert_eq!(with["Flags"]["diplotype_list"], serde_json::json!(true));
    with["Flags"]["diplotype_list"] = serde_json::json!(false);
    assert_eq!(with, without, "the record apart from Flags.diplotype_list and the block");
}

/// A site that the caller's strand test emptied is marked: the whole path from the call to the block.
/// Without the mark a reader sees one alt read in `Raw` and a `Called` of 0, and cannot tell why.
#[test]
fn a_site_the_strand_test_emptied_is_marked_in_the_diplotype_list() {
    let dir = std::env::temp_dir().join(format!("cyrius_whole_output_list_masked_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("make the work folder");
    let _work = WorkFolder(dir.clone());
    let bam = make_bam(&dir, Kind::OneAltReadAtANoisySite);
    let plain = run_binary(&bam, &dir.join("out_plain"), &[]);
    let run = run_binary(&bam, &dir.join("out_list"), &["--diplotype-list"]);
    assert!(plain.success && run.success, "exit status; the caller's log ends:\n{}", run.log_tail);
    assert_eq!(run.tsv, plain.tsv, "the TSV");
    let mut with = record(&run);
    let without = record(&plain);
    // The caller saw the one alt read, and its strand test emptied the count: the call is `*1/*1` all the same.
    assert_eq!(with["Variant_raw_count"][NOISY_SITE], "1(0:1),49");
    assert_eq!((&with["Genotype"], &with["Filter"]), (&serde_json::json!("*1/*1"), &serde_json::json!("PASS")));
    let block = with.as_object_mut().unwrap().remove("Diplotype_list").expect("the key is in the record");
    assert_eq!(block["Sites_masked"], serde_json::json!([{"Site": NOISY_SITE, "By": "noisy_var_strand_filter"}]));
    assert_eq!(block["Status"], "one_fits");
    assert_eq!(block["Fits"], serde_json::json!(["*1/*1"]));
    // One alt read of 50 still fits "no copy", and it is the lowest fit of `*1/*1`: the masked site is the
    // call's weakest site, and its record carries the raw count and the mark.
    let w = &block["Described"][0]["Weakest_site"];
    assert_eq!(
        (&w["Site"], &w["Raw"], &w["Copies"], &w["Called"], &w["Masked"]),
        (&serde_json::json!(NOISY_SITE), &serde_json::json!("1(0:1),49"), &serde_json::json!(0), &serde_json::json!(0), &serde_json::json!("noisy_var_strand_filter"))
    );
    // Rule 8 on this sample too: nothing else in the record changes.
    assert_eq!(with["Flags"]["diplotype_list"], serde_json::json!(true));
    with["Flags"]["diplotype_list"] = serde_json::json!(false);
    assert_eq!(with, without, "the record apart from Flags.diplotype_list and the block");
}

const DIPLOTYPE_LIST: &str = r#"{
 "Status": "one_fits",
 "Note": "exploratory; reads lost in mapping are not in the model; the caller's counts at the three read-pair sites are taken as they are; this is not a PASS; a fit is not the chance that a diplotype is right; the order of the list means nothing",
 "In_words": "One diplotype fits: *1/*1. Before the caller's own counts at the three read-pair sites were applied, 10 fit. Today's call *1/*1 is on the list.",
 "Shape": "two_copies",
 "Cut_off": 6.289308176100629e-05,
 "Model": {"Misread": 0.0004, "Spread": 0.023, "Mixed_in_max": 0.03},
 "Pairs_tested": 21528,
 "Pairs_fit": 1,
 "Fit_before_caller_sites": 10,
 "Fits": ["*1/*1"],
 "Call_on_list": true,
 "Call": [{"Diplotype": "*1/*1", "In_table": true, "On_list": true}],
 "Call_narrowed_by": "none_recorded",
 "Described": [
  {"Diplotype": "*1/*1", "Is_call": true, "Activity_score": "2.0", "Predicted_phenotype": "Normal Metabolizer",
   "Weakest_site": {"Site": "g.42126611C>G", "Raw": "0,46", "Alt": 0, "Ref": 46, "Of": 2,
                    "Fit": [1.0, 1.3783967671079826e-08, 4.164147891520629e-25], "Called": 0, "Masked": null,
                    "Copies": 0},
   "Differs_from_call": []}
 ],
 "Not_described": 0,
 "Phenotype_of_listed": "n/a",
 "Same_variants": [],
 "Caller_sites": {
  "g.42126938C>T": {"Raw": "50,50", "Called": 0},
  "g.42127526C>T": {"Raw": "0,50", "Called": 0},
  "g.42127556T>C": {"Raw": "0,50", "Called": 0}
 },
 "Sites_judged": 159,
 "Sites_no_reads": [],
 "Sites_masked": [],
 "No_counts": ["exon9gc"]
}"#;

/// Runs the binary on a BAM of `kind` with `flags`, without and with `--split-filter`. The flag must add its two
/// keys before the trust keys and change nothing else: no byte of the JSON or the TSV, and no line of the log.
/// Returns the record and its two new fields as text (`null` for a no-call).
fn with_split_filter(kind: Kind, flags: &[&str]) -> (serde_json::Value, String, String) {
    let name = format!("cyrius_whole_output_split_{kind:?}{}_{}", flags.concat(), std::process::id());
    let dir = std::env::temp_dir().join(name);
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("make the work folder");
    let _work = WorkFolder(dir.clone());
    let bam = make_bam(&dir, kind);
    let plain = run_binary(&bam, &dir.join("out_plain"), flags);
    let run = run_binary(&bam, &dir.join("out_split"), &[flags, &["--split-filter"]].concat());
    assert!(plain.success && run.success, "exit status; the caller's log ends:\n{}", run.log_tail);
    let rec = record(&run);
    for key in ["Data_filter", "Genotype_filter"] {
        assert!(rec.get(key).is_some(), "{key} is not in the record with the flag");
        assert!(record(&plain).get(key).is_none(), "{key} is in the record without the flag");
    }
    let (data, genotype) = (rec["Data_filter"].to_string(), rec["Genotype_filter"].to_string());
    let added = format!("\"Data_filter\":{data},\"Genotype_filter\":{genotype},\"No_call\":");
    assert_eq!(run.json_text.matches(&added).count(), 1, "the two keys sit just before No_call");
    let without = run.json_text.replace(&added, "\"No_call\":").replace("\"split_filter\":true", "\"split_filter\":false");
    assert!(without == plain.json_text, "{kind:?} {flags:?}: the JSON apart from the two keys and Flags.split_filter");
    assert_eq!(run.tsv, plain.tsv, "{kind:?} {flags:?}: the TSV");
    assert!(run.log.iter().any(|l| l.contains("confidence: ")), "the log was read");
    assert_eq!(run.log, plain.log, "{kind:?} {flags:?}: the log");
    (rec, data.trim_matches('"').to_owned(), genotype.trim_matches('"').to_owned())
}

/// The three opt-in checks of the data. With `--split-filter` two of them also run on calls whose `Filter` they
/// may not replace.
const DATA_CHECKS: [&str; 3] = ["--spacer-cn-check", "--consistency-check", "--zone-filter"];

/// Runs `kind` alone and with the three data checks, and compares with the values written by hand:
/// `Genotype`, `Filter`, `Data_filter` and `Genotype_filter`.
fn check_split_filter(kind: Kind, want: [&str; 4], want_with_data_checks: [&str; 4]) {
    for (flags, want) in [(&[][..], want), (&DATA_CHECKS[..], want_with_data_checks)] {
        let (rec, data, genotype) = with_split_filter(kind, flags);
        let text = |key: &str| rec[key].as_str().unwrap_or("null").to_owned();
        assert_eq!([text("Genotype"), text("Filter"), data, genotype], want, "{kind:?} {flags:?}");
    }
}

#[test]
fn split_filter_on_a_clean_call_is_pass_twice() {
    let want = ["*1/*1", "PASS", "PASS", "PASS"];
    check_split_filter(Kind::Good, want, want);
}

#[test]
fn split_filter_on_a_no_call_is_null_twice() {
    let want = ["null", "null", "null", "null"];
    check_split_filter(Kind::NoChr22, want, want);
}

/// The case of section 5 of the design page: `Filter` shows one reason, the two fields show all three.
#[test]
fn split_filter_shows_the_two_data_reasons_and_the_choice_that_filter_hides() {
    let want = ["*1/*2", "LowQ_coverage_MAD", "LowQ_coverage_MAD;Multimapper_depleted", "Chosen_by_frequency"];
    check_split_filter(Kind::RareAllelePickInAPoorBam, want, want);
}

/// On a call with several diplotypes `Filter` never shows a data reason. `Data_filter` shows both that fail.
#[test]
fn split_filter_shows_the_failed_data_checks_on_a_call_with_two_diplotypes() {
    let several = "More_than_one_possible_genotype";
    check_split_filter(
        Kind::TwoDiplotypesLeft,
        ["*1/*146;*2/*43", several, "PASS", several],
        ["*1/*146;*2/*43", several, "Spacer_CN_inconsistent;Conversion_map_chimeric_in_cn2", several],
    );
    // Each check alone. The zone filter has nothing to say about this input.
    for (flag, want) in DATA_CHECKS.into_iter().zip(["Spacer_CN_inconsistent", "Conversion_map_chimeric_in_cn2", "PASS"]) {
        assert_eq!(with_split_filter(Kind::TwoDiplotypesLeft, &[flag]).1, want, "{flag}");
    }
}

/// The two data checks on a call whose `Filter` they may replace. `--consistency-check` alone sets the `Filter`; with
/// `--spacer-cn-check` before it the spacer wins, and the allele balance is seen in `Data_filter` only.
#[test]
fn split_filter_shows_the_allele_balance_also_when_the_spacer_check_took_the_filter() {
    let balance = "Allele_balance_deviation_32pct"; // by hand: 41 of 50 is 0.82, and 0.5 is expected
    check_split_filter(
        Kind::UnevenAlleleBalance,
        ["*1/*168", "PASS", "PASS", "PASS"],
        ["*1/*168", "Spacer_CN_inconsistent", "Spacer_CN_inconsistent;Allele_balance_deviation_32pct", "PASS"],
    );
    let (rec, data, _) = with_split_filter(Kind::UnevenAlleleBalance, &["--consistency-check"]);
    assert_eq!((rec["Filter"].as_str(), data.as_str()), (Some(balance), balance));
    for site in ["g.42128864C>T", "g.42130667C>T"] {
        assert_eq!(rec["Variant_raw_count"][site], "41,9", "{site}");
    }
}

/// `--spacer-cn-check` writes its log line exactly when it replaces the `Filter`.
#[test]
fn the_spacer_check_writes_a_log_line_only_when_it_replaces_the_filter() {
    for (kind, filter, lines) in [
        (Kind::UnevenAlleleBalance, "Spacer_CN_inconsistent", 1),
        (Kind::TwoDiplotypesLeft, "More_than_one_possible_genotype", 0),
    ] {
        let dir = std::env::temp_dir().join(format!("cyrius_whole_output_spacer_log_{kind:?}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("make the work folder");
        let _work = WorkFolder(dir.clone());
        let run = run_binary(&make_bam(&dir, kind), &dir.join("out"), &["--spacer-cn-check"]);
        assert!(run.success, "exit status; the caller's log ends:\n{}", run.log_tail);
        assert_eq!(record(&run)["Filter"], filter, "{kind:?}");
        assert_eq!(run.log.iter().filter(|l| l.contains("spacer_cn_check: ")).count(), lines, "{kind:?}");
    }
}

#[test]
fn split_filter_shows_that_reads_chose_the_diplotype_of_a_pass() {
    let want = ["*1/*142", "PASS", "PASS", "Chosen_by_reads"];
    check_split_filter(Kind::ReadsChooseTheDiplotype, want, want);
}

#[test]
fn split_filter_lists_an_unknown_site_and_a_fuzzy_match_side_by_side() {
    let several = "More_than_one_possible_genotype";
    let want = ["*1/*46;*43/*45;*12/*43", several, "Unknown_sites_unmatched", "More_than_one_possible_genotype;Fuzzy_match"];
    check_split_filter(Kind::NoExactMatchAndAnUnknownSite, want, want);
}
