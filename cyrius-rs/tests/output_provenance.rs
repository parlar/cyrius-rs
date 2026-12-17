//! Provenance in the output (condition C3): `--version` and every per-sample
//! JSON record name the tool version, the git commit it was built from, and
//! the effective value of every feature flag, so a result file says which
//! build and which configuration produced it.
//!
//! The JSON test runs the real binary on a synthetic, read-free BAM: the run
//! ends in a depth no-call, but the JSON record is still written in full, so
//! no benchmark BAM is needed.

use rust_htslib::bam;
use std::path::{Path, PathBuf};
use std::process::Command;

const BIN: &str = env!("CARGO_BIN_EXE_cyrius-rs");

/// The commit `build.rs` stamped into this build. `option_env!` rather than
/// `env!` so a missing stamp is a test failure, not a compile error.
///
/// `clippy::option_env_unwrap` is deny-by-default and fires here, but its
/// reasoning does not apply: it warns against turning a compile-time-knowable
/// absence into a run-time panic. That trade is the point of this helper --
/// this test exists to assert the stamp is present, so it must be able to
/// FAIL rather than refuse to build. `build.rs` always emits the variable
/// anyway (falling back to "unknown"), so the `None` arm is unreachable in
/// any real build. Allowed deliberately, and narrowly, on this one function.
#[allow(clippy::option_env_unwrap)]
fn build_commit() -> &'static str {
    option_env!("CYRIUS_GIT_COMMIT").expect("build.rs must set CYRIUS_GIT_COMMIT")
}

/// A short hash, optionally `-dirty`, or `unknown` when git was unavailable.
fn looks_like_a_commit(s: &str) -> bool {
    let hash = s.strip_suffix("-dirty").unwrap_or(s);
    s == "unknown" || (hash.len() == 7 && hash.bytes().all(|b| b.is_ascii_hexdigit()))
}

/// Write an indexed BAM with a chr22 header and no reads.
fn write_empty_bam(dir: &Path) -> PathBuf {
    let mut header = bam::header::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr22");
    sq.push_tag(b"LN", 50_818_468);
    header.push_record(&sq);
    let path = dir.join("empty.bam");
    {
        bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
    }
    bam::index::build(&path, None::<&PathBuf>, bam::index::Type::Bai, 1).unwrap();
    path
}

/// Run the binary on a read-free BAM with `flags`; return the sample's JSON
/// record and the TSV text.
fn run_on_empty_bam(tag: &str, flags: &[&str]) -> (serde_json::Value, String) {
    let dir = std::env::temp_dir().join(format!("cyrius_provenance_{}_{}", tag, std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let bam = write_empty_bam(&dir);
    let out = dir.join("out");
    let status = Command::new(BIN)
        .args(["-i", bam.to_str().unwrap(), "-o", out.to_str().unwrap(), "--id", "s1"])
        .args(flags)
        .stderr(std::process::Stdio::null())
        .status()
        .expect("spawn cyrius-rs");
    let json = std::fs::read_to_string(out.join("s1.json"));
    let tsv = std::fs::read_to_string(out.join("s1.tsv"));
    let _ = std::fs::remove_dir_all(&dir);

    assert!(status.success(), "cyrius-rs exited with {status}");
    let mut json: serde_json::Value = serde_json::from_str(&json.unwrap()).unwrap();
    (json["s1"].take(), tsv.unwrap())
}

/// The 33 keys of a record of the base commit `ecbba88`, in their order. Read from a run of that commit's
/// binary on this test's empty BAM (2026-12-04).
const OLD_KEYS: [&str; 33] = [
    "Coverage_MAD", "Median_depth", "REP7_MAPQ0_fraction", "Header_drops_multimappers", "Uncallable_target_sites",
    "Total_CN", "Spacer_CN", "Total_CN_raw", "Spacer_CN_raw", "Variants_called", "CNV_group", "Genotype", "Filter",
    "Confidence", "Confidence_label", "Phasing_ambiguous", "Clinical_equivalence", "Long_read_recommended",
    "Raw_star_allele", "Call_info", "Exon9_CN", "CNV_consensus", "d67_snp_call", "d67_snp_raw", "Variant_raw_count",
    "Kmer_validation", "Resolver_posterior", "Resolved_by", "Phase_pairs", "Phase_pairs_truncated", "Tool_version",
    "Tool_commit", "Flags",
];

/// Item 1 of the design page: an empty BAM ends where depth normalisation fails, and the record says so.
/// The reason, the message and the TSV text are pinned from a run of the base commit `ecbba88` on the same
/// empty BAM (its log line "Depth normalization failed: ..." and its TSV file).
#[test]
fn an_empty_bam_says_why_there_is_no_call() {
    let (record, tsv) = run_on_empty_bam("nocall", &[]); // asserts exit status 0
    assert!(record["Genotype"].is_null());
    assert!(record["Filter"].is_null());
    let keys: Vec<&str> = record.as_object().unwrap().keys().map(String::as_str).collect();
    assert_eq!(&keys[..OLD_KEYS.len()], OLD_KEYS, "the 33 old keys first, in order");
    assert_eq!(&keys[OLD_KEYS.len()..], ["No_call", "Repair", "CN_evidence", "Structure_vote"], "the new keys after them");
    assert_eq!(
        record["No_call"],
        serde_json::json!({
            "reason": "depth_normalization_failed",
            "message": "only 0 of 50 control regions usable (0.0% < 80% required); depth normalization is unreliable"
        })
    );
    assert!(record["CN_evidence"].is_null());
    assert!(record["Structure_vote"].is_null());
    assert!(record["Repair"].is_null());
    assert_eq!(
        tsv,
        "Sample\tGenotype\tFilter\tConfidence\tActivity score\tPredicted phenotype\tPhasing_ambiguous\tLong_read_recommended\n\
         s1\tNone\tNone\t0.23 (LOW)\tn/a\tn/a\tfalse\tfalse\n"
    );
}

/// Every `FeatureFlags` field, in declaration order.
const FLAG_NAMES: [&str; 17] = [
    "strand_bias_all",
    "fuzzy_match",
    "phase_disambiguate",
    "phase_readpair",
    "changepoint_hybrid",
    "het_check",
    "spacer_cn_check",
    "consistency_check",
    "hmm_cnv",
    "clip_evidence",
    "d7_depth",
    "kmer_validation",
    "candidate_ranking",
    "evidence_table",
    "zone_filter",
    "diplotype_list",
    "split_filter",
];

fn flags_of(record: &serde_json::Value) -> Vec<(String, bool)> {
    record["Flags"]
        .as_object()
        .unwrap_or_else(|| panic!("no Flags object in {record}"))
        .iter()
        .map(|(k, v)| (k.clone(), v.as_bool().unwrap_or_else(|| panic!("{k} is not a bool: {v}"))))
        .collect()
}

#[test]
fn version_names_the_tool_version_and_the_commit() {
    let out = Command::new(BIN).arg("--version").output().expect("spawn cyrius-rs");
    assert!(out.status.success());
    let stdout = String::from_utf8(out.stdout).unwrap();
    assert_eq!(stdout, format!("BCyrius 1.0.5 ({})\n", build_commit()));
    assert!(looks_like_a_commit(build_commit()), "{:?}", build_commit());
}

#[test]
fn json_records_tool_version_commit_and_every_effective_flag() {
    let (record, tsv) = run_on_empty_bam("noflags", &[]);

    assert_eq!(record["Tool_version"], "1.0.5");
    assert_eq!(record["Tool_commit"], build_commit());
    // Every flag, with its effective value: fuzzy matching and phase
    // disambiguation are the defaults.
    let expected: Vec<(String, bool)> = FLAG_NAMES
        .iter()
        .map(|&n| (n.to_string(), n == "fuzzy_match" || n == "phase_disambiguate"))
        .collect();
    assert_eq!(flags_of(&record), expected);

    // The TSV stays as it was.
    assert!(
        !tsv.contains("Tool_") && !tsv.contains("Flags"),
        "provenance must not be added to the TSV: {tsv}"
    );
}

#[test]
fn json_has_resolved_by_and_phase_pairs_as_null_when_no_step_ran() {
    // A depth no-call: neither the phase step nor the resolver ran, yet both
    // keys are present.
    let (record, _) = run_on_empty_bam("phasekeys", &[]);
    let fields = record.as_object().unwrap_or_else(|| panic!("not an object: {record}"));
    for key in ["Resolved_by", "Phase_pairs"] {
        assert_eq!(fields.get(key), Some(&serde_json::Value::Null), "{key} in {record}");
    }
}

#[test]
fn json_flags_follow_the_command_line() {
    let (record, _) = run_on_empty_bam(
        "someflags",
        &["--no-fuzzy-match", "--no-phase-disambiguate", "--het-check"],
    );
    let expected: Vec<(String, bool)> = FLAG_NAMES
        .iter()
        .map(|&n| (n.to_string(), n == "het_check"))
        .collect();
    assert_eq!(flags_of(&record), expected);
}

#[test]
fn candidate_ranking_is_present_on_an_early_no_call_only_with_the_flag() {
    let (on, _) = run_on_empty_bam("cr_on", &["--candidate-ranking"]);
    assert_eq!(on["Candidate_ranking"], serde_json::json!({"Status": "not_ranked", "Reason": "no_call"}), "{on}");
    let (off, _) = run_on_empty_bam("cr_off", &[]);
    assert!(off.get("Candidate_ranking").is_none(), "{off}");
}

#[test]
fn evidence_block_is_present_with_either_flag_and_absent_without() {
    // Made-up empty BAM. --zone-filter computes the block and prints it, like --evidence-table.
    let (zf, _) = run_on_empty_bam("ev_zf", &["--zone-filter"]);
    assert!(zf.get("Evidence").is_some(), "{zf}");
    let (et, _) = run_on_empty_bam("ev_et", &["--evidence-table"]);
    assert!(et.get("Evidence").is_some(), "{et}");
    let (none, _) = run_on_empty_bam("ev_none", &[]);
    assert!(none.get("Evidence").is_none(), "{none}");
}

/// Remove `//` line comments and `/* */` block comments (nested) from Rust source. With `drop_strings`, the text of
/// string literals (plain and raw) is emptied too, so a word inside a string cannot satisfy or break a check.
/// Char literals are skipped so that `'"'` does not open a string; lifetimes are left alone.
/// True when an `r` after `out` opens a raw string: it is not the tail of an identifier, except for the `b` of `br"`.
fn raw_string_may_start(out: &str) -> bool {
    let ident = |ch: char| ch.is_alphanumeric() || ch == '_';
    match out.strip_suffix('b') {
        Some(before) => !before.ends_with(ident),
        None => !out.ends_with(ident),
    }
}

fn strip_rust(src: &str, drop_strings: bool) -> String {
    let b: Vec<char> = src.chars().collect();
    let mut out = String::new();
    let mut i = 0;
    while i < b.len() {
        let c = b[i];
        let next = b.get(i + 1).copied();
        if c == '/' && next == Some('/') {
            while i < b.len() && b[i] != '\n' { i += 1; }
        } else if c == '/' && next == Some('*') {
            let mut depth = 1;
            i += 2;
            while i < b.len() && depth > 0 {
                if b[i] == '/' && b.get(i + 1) == Some(&'*') { depth += 1; i += 2; }
                else if b[i] == '*' && b.get(i + 1) == Some(&'/') { depth -= 1; i += 2; }
                else { i += 1; }
            }
            out.push(' ');
        } else if c == 'r' && matches!(next, Some('"') | Some('#')) && raw_string_may_start(&out) {
            // raw string r"..." / r#"..."#
            let mut j = i + 1;
            let mut hashes = 0;
            while b.get(j) == Some(&'#') { hashes += 1; j += 1; }
            if b.get(j) != Some(&'"') { out.push(c); i += 1; continue; }
            let close: String = std::iter::once('"').chain(std::iter::repeat('#').take(hashes)).collect();
            let rest: String = b[j + 1..].iter().collect();
            let end = rest.find(&close).expect("unterminated raw string");
            let body: String = rest[..end].to_string();
            let consumed = body.chars().count() + close.chars().count();
            if drop_strings { out.push_str("\"\""); } else { out.push_str(&format!("r\"{}\"", body)); }
            i = j + 1 + consumed;
        } else if c == '"' {
            let mut j = i + 1;
            let mut body = String::new();
            while j < b.len() && b[j] != '"' {
                if b[j] == '\\' { body.push(b[j]); j += 1; }
                if j < b.len() { body.push(b[j]); j += 1; }
            }
            if drop_strings { out.push_str("\"\""); } else { out.push('"'); out.push_str(&body); out.push('"'); }
            i = j + 1;
        } else if c == '\'' {
            // char literal 'x' or '\n' (skip it); otherwise a lifetime
            if next == Some('\\') {
                let mut j = i + 3; // past the escaped character, so '\'' is not cut short
                while j < b.len() && b[j] != '\'' { j += 1; }
                out.push_str("' '");
                i = j + 1;
            } else if b.get(i + 2) == Some(&'\'') {
                out.push_str("' '");
                i += 3;
            } else {
                out.push(c);
                i += 1;
            }
        } else {
            out.push(c);
            i += 1;
        }
    }
    out
}

/// The last thing `main` is known to print; a body cut short by a column-0 `}` inside a raw string would lack it.
const MAIN_END_MARKER: &str = "Biogeographic group";

fn main_body(src: &str) -> &str {
    let start = src.find("\nfn main()").expect("fn main not found") + 1;
    // `fn main` is a top-level fn: its body ends at the first closing brace in column 0.
    let end = start + src[start..].find("\n}\n").expect("end of fn main not found");
    &src[start..end]
}

/// The checks of the strict pin, on the text of `main.rs`. Returns the list of problems (empty when it holds).
fn main_pin_problems(src: &str) -> Vec<String> {
    let body = main_body(src);
    let mut problems = Vec::new();
    // The cut must be the whole of main: it has the call and the last thing main prints.
    if !body.contains("finish_call(") || !body.contains(MAIN_END_MARKER) {
        problems.push(format!("the cut body of main looks truncated (no finish_call( or no {MAIN_END_MARKER:?})"));
        return problems; // the rest would run on a partial body
    }
    let with_strings = strip_rust(body, false);
    let bare = strip_rust(body, true);
    let n = bare.matches("finish_call(").count();
    if n != 1 {
        problems.push(format!("finish_call( appears {n} times in main, not once"));
    }
    for banned in ["confidence_for(", "compute_confidence(", "ConfidenceInput", "apply_zone_filter(", "zone_filter("] {
        if bare.contains(banned) {
            problems.push(format!("main must not contain {banned}"));
        }
    }
    let e = with_strings.matches("insert(\"Evidence\"").count();
    if e != 1 {
        problems.push(format!("insert(\"Evidence\" appears {e} times in main, not once"));
    }
    problems
}

/// Source-level pin: `main` reaches evidence, the zone filter and the confidence score only through ONE call of
/// `finish_call`. Comments and string literals are stripped first, so a comment cannot satisfy the pin. The firing
/// path (a judged PASS misfit) cannot be reached end to end with made-up BAMs, and on real data a D43 change also
/// moves the caller's own consensus; so `finish_call` itself is unit-tested in main.rs with injected evidence blocks,
/// and this check only shows that `main` makes that one call and nothing else of the kind.
#[test]
fn main_makes_one_finish_call_and_nothing_else_of_the_kind() {
    let src = std::fs::read_to_string(Path::new(env!("CARGO_MANIFEST_DIR")).join("src/main.rs")).unwrap();
    let problems = main_pin_problems(&src);
    assert!(problems.is_empty(), "{problems:?}");
}

/// `main` hands the header result and the Evidence block to `--split-filter`. A zone misfit and an unreadable header
/// cannot be reached end to end (see above), so no whole-output test would notice if one of them was dropped here.
#[test]
fn main_hands_the_header_and_the_evidence_to_the_split_filter() {
    let src = std::fs::read_to_string(Path::new(env!("CARGO_MANIFEST_DIR")).join("src/main.rs")).unwrap();
    let call = "insert_split_filter(&mut call_json, &cyp2d6_call, &features, header_drops_multimappers, evidence.as_ref());";
    let holds = |src: &str| {
        let bare = strip_rust(main_body(src), true);
        bare.matches("insert_split_filter(").count() == 1 && bare.contains(call)
    };
    assert!(holds(&src));
    assert!(!holds(&src.replace("header_drops_multimappers, evidence.as_ref());", "header_drops_multimappers, None);")));
    assert!(!holds(&src.replace(call, &format!("// {call}"))));
}

/// The pin rejects the four ways it could be dodged (checked on text, so no edit of main.rs is needed).
#[test]
fn the_pin_rejects_a_direct_call_a_comment_a_copy_and_a_recompute() {
    let src = std::fs::read_to_string(Path::new(env!("CARGO_MANIFEST_DIR")).join("src/main.rs")).unwrap();
    assert!(main_pin_problems(&src).is_empty());
    let call = "let (evidence, confidence) = finish_call(";
    assert!(src.contains(call));
    let line_end = src[src.find(call).unwrap()..].find("});\n").unwrap() + src.find(call).unwrap() + 4;
    let whole_call = &src[src.find(call).unwrap()..line_end];
    // (a) main calls confidence_for directly as well
    let a = src.replacen(whole_call, &format!("{whole_call}\n    let _x = confidence_for(&cyp2d6_call, &sc);"), 1);
    assert!(!main_pin_problems(&a).is_empty(), "(a) not caught");
    // (b) the finish_call line commented out and an inline copy in its place
    let b = src.replacen(whole_call, "/* finish_call( */\n    apply_zone_filter(&mut cyp2d6_call, &ev, &sample_id);\n    let confidence = confidence_for(&cyp2d6_call, &sc);", 1);
    assert!(!main_pin_problems(&b).is_empty(), "(b) not caught");
    // (c) a comment `// finish_call(` plus the old inline code
    let c = src.replacen(whole_call, "// finish_call(\n    let confidence = filter_then_confidence_old(); apply_zone_filter(&mut cyp2d6_call, &ev, &sample_id);", 1);
    assert!(!main_pin_problems(&c).is_empty(), "(c) not caught");
    // (d) main recomputes the confidence after finish_call
    let d = src.replacen(whole_call, &format!("{whole_call}\n    let confidence = compute_confidence(&inp);"), 1);
    assert!(!main_pin_problems(&d).is_empty(), "(d) not caught");
    // a second finish_call, a missing or second Evidence insert, and a word hidden in a string do not count
    let two = src.replacen(whole_call, &format!("{whole_call}\n    {whole_call}"), 1);
    assert!(!main_pin_problems(&two).is_empty());
    let no_ev = src.replace("insert(\"Evidence\"", "insert(\"Evidenc\"");
    assert!(!main_pin_problems(&no_ev).is_empty());
    let in_string = src.replacen(whole_call, &format!("{whole_call}\n    let _s = \"confidence_for(\";"), 1);
    assert!(main_pin_problems(&in_string).is_empty(), "a string literal is not a call");
}

/// Number of `finish_call(` calls left after comments and string literals are stripped (what the pin counts).
fn call_count(src: &str) -> usize {
    strip_rust(src, true).matches("finish_call(").count()
}

#[test]
fn strip_rust_ignores_comments() {
    assert_eq!(call_count("// finish_call(\nlet x = 1;"), 0);
    assert_eq!(call_count("/* finish_call( */ let x = 1;"), 0);
    // nested block comment: the inner `*/` must not end the outer one
    assert_eq!(call_count("/* a /* b */ finish_call( */ let x = 1;"), 0);
    assert!(strip_rust("/* a /* b */ c */ let x = 1;", true).contains("let x = 1;"));
    assert!(!strip_rust("/* a /* b */ c */ let x = 1;", true).contains('c'));
    // code after a line comment is kept
    assert_eq!(call_count("// note\nfinish_call(1);"), 1);
}

#[test]
fn strip_rust_handles_strings() {
    // `//` inside a string does not start a comment
    assert_eq!(call_count("let s = \"//\"; finish_call(1);"), 1);
    assert_eq!(call_count("let s = \"/*\"; finish_call(1); let t = \"*/\";"), 1);
    // a raw string with quotes inside
    assert_eq!(call_count("let s = r#\"he said \"finish_call(\" \"#;"), 0);
    assert_eq!(call_count("let s = r#\"he said \"finish_call(\" \"#; finish_call(1);"), 1);
    // byte raw strings
    assert_eq!(call_count("let s = br\"finish_call(\"; finish_call(1);"), 1);
    assert_eq!(call_count("let s = br#\"x \"finish_call(\" y\"#; finish_call(1);"), 1);
    // an escaped quote does not end the string
    assert_eq!(call_count("let s = \"a\\\"finish_call(\";"), 0);
    assert_eq!(call_count("let s = \"a\\\"finish_call(\"; finish_call(1);"), 1);
    // with drop_strings off the text of a string is kept
    assert!(strip_rust("let s = \"abc\";", false).contains("abc"));
    assert!(!strip_rust("let s = \"abc\";", true).contains("abc"));
}

#[test]
fn strip_rust_handles_char_literals_and_lifetimes() {
    assert_eq!(call_count("let c = '\"'; finish_call(1); let d = \"x\";"), 1);
    assert_eq!(call_count("let c = '\\''; finish_call(1); let d = \"x\";"), 1);
    assert_eq!(call_count("let c = '\\\\'; finish_call(1);"), 1);
    assert_eq!(call_count("let c = '\\u{22}'; finish_call(1);"), 1);
    assert_eq!(call_count("fn f<'a>(x: &'a str) { finish_call(1); }"), 1);
}

#[test]
fn a_fake_main_whose_only_mention_is_a_comment_fails_the_pin() {
    let src = "\nfn main() {\n    // finish_call(\n    insert(\"Evidence\", 1);\n    println!(\"Biogeographic group\");\n}\n";
    assert_eq!(call_count(main_body(src)), 0);
    let problems = main_pin_problems(src);
    assert!(problems.iter().any(|p| p.contains("0 times")), "{problems:?}");
}

#[test]
fn main_body_guard_catches_a_column_zero_brace_inside_a_raw_string() {
    let good = "\nfn helper() {}\n\nfn main() {\n    let (e, c) = finish_call(1);\n    insert(\"Evidence\", e);\n    println!(\"Biogeographic group\");\n}\n";
    assert!(main_pin_problems(good).is_empty(), "{:?}", main_pin_problems(good));
    let cut = "\nfn helper() {}\n\nfn main() {\n    let t = r#\"\n}\n\"#;\n    let (e, c) = finish_call(1);\n    insert(\"Evidence\", e);\n    println!(\"Biogeographic group\");\n}\n";
    let problems = main_pin_problems(cut);
    assert!(problems.iter().any(|p| p.contains("truncated")), "{problems:?}");
}
