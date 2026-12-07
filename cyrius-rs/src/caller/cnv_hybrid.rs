use crate::types::{CnConsensus, VoteEvidence, ZoneARoute, ZoneTally};

const REP_END_POSITION: usize = 3;
const EXON9_END_POSITION: usize = 9;
const INTRON4_BP_POSITION: usize = 40;
const INTRON1_BP_POSITION: usize = 74;
const REP_SITES_CN: u32 = 2;
const EXON9_TO_INTRON4_SITES_MIN: usize = 18;
const INTRON4_TO_INTRON1_SITES_MIN: usize = 19;
const INTRON1_UPSTREAM_SITES_MIN: usize = 25;
const EXON9REGION_SITES_MIN: usize = 4;
const INTRON1_UPSTREAM_SITES_MIN_LOOSE: usize = 15;

/// Get the consensus (mode) CN from a list of calls, requiring a minimum count.
///
/// Matches Python's `sorted(Counter(values).items(), key=count, reverse=True)`:
/// `Counter` preserves first-insertion order and Python's `sorted` is stable,
/// so on a tie the value seen first in `values` wins. We mirror that here by
/// iterating `values` in order to build a first-seen-ordered (value, count)
/// list, then stably sorting by count descending.
fn get_consensus(values: &[u32], min_count: usize) -> Option<u32> {
    if values.is_empty() {
        return None;
    }
    let mut counts: Vec<(u32, usize)> = Vec::new();
    for &v in values {
        if let Some(entry) = counts.iter_mut().find(|(k, _)| *k == v) {
            entry.1 += 1;
        } else {
            counts.push((v, 1));
        }
    }
    counts.sort_by(|a, b| b.1.cmp(&a.1));
    if counts[0].1 >= min_count {
        Some(counts[0].0)
    } else {
        None
    }
}

/// The minimum counts of the vote, so that the pin test can run a copy broken on purpose.
#[derive(Debug, Clone, Copy)]
struct VoteMins {
    a: usize,
    b: usize,
    c: usize,
    d: usize,
    d_loose: usize,
}

const VOTE_MINS: VoteMins = VoteMins {
    a: EXON9REGION_SITES_MIN,
    b: EXON9_TO_INTRON4_SITES_MIN,
    c: INTRON4_TO_INTRON1_SITES_MIN,
    d: INTRON1_UPSTREAM_SITES_MIN,
    d_loose: INTRON1_UPSTREAM_SITES_MIN_LOOSE,
};

/// Count the calls of one zone. Values are kept in the order first seen, then sorted by count with a
/// stable sort, so on a tie the value seen first comes first, as in `get_consensus`.
fn tally(sites: &[Option<u32>], min_required: usize) -> ZoneTally {
    let mut counts: Vec<(u32, usize)> = Vec::new();
    let mut sites_with_call = 0;
    for &value in sites.iter().flatten() {
        sites_with_call += 1;
        match counts.iter_mut().find(|(seen, _)| *seen == value) {
            Some(entry) => entry.1 += 1,
            None => counts.push((value, 1)),
        }
    }
    counts.sort_by_key(|&(_, count)| std::cmp::Reverse(count)); // stable
    ZoneTally { sites_with_call, winner: counts.first().copied(), runner_up: counts.get(1).copied(), min_required }
}

/// The structure vote of `get_cnvtag`, worked out again with its counts and routes kept
/// (`Structure_vote`, item 6 part 2 of docs/design/2026-12-03-six-trust-items.md).
///
/// It takes the same inputs as `get_cnvtag` and not the consensus that `get_cnvtag` returned, so the
/// pin test can find a drift between the two. Unlike `get_cnvtag`, it clamps both ends of every slice
/// of the site list, so a list shorter than 9 sites does not crash it.
pub fn vote_evidence(
    total_cn: u32,
    _raw_d6_cn: &[f64],
    cn_call_per_site: &[Option<u32>],
    exon9gc_call_stringent: Option<u32>,
    spacer_cn: Option<u32>,
) -> VoteEvidence {
    vote_evidence_with(VOTE_MINS, total_cn, cn_call_per_site, exon9gc_call_stringent, spacer_cn)
}

fn vote_evidence_with(
    mins: VoteMins,
    total_cn: u32,
    sites: &[Option<u32>],
    exon9gc: Option<u32>,
    spacer_cn: Option<u32>,
) -> VoteEvidence {
    let len = sites.len();
    let zone = |start: usize, end: usize| &sites[start.min(len)..end.min(len)];

    // Zones B and C, then the fill from the neighbor.
    let b_tally = tally(zone(EXON9_END_POSITION, INTRON4_BP_POSITION), mins.b);
    let c_tally = tally(zone(INTRON4_BP_POSITION, INTRON1_BP_POSITION), mins.c);
    let (b_own, c_own) = (b_tally.decided(), c_tally.decided());
    let b_filled_from_neighbor = b_own.is_none() && c_own.is_some();
    let c_filled_from_neighbor = c_own.is_none() && b_own.is_some();
    let b_value = b_own.or(c_own);
    let c_value = c_own.or(b_own);

    // Zone D, with the loose rule.
    let d_sites = zone(INTRON1_BP_POSITION, len);
    let d_tally = tally(d_sites, mins.d);
    let d_sites_equal_total_minus_2 = total_cn
        .checked_sub(2)
        .map(|expected| d_sites.iter().filter(|&&site| site == Some(expected)).count());
    let d_own = d_tally.decided();
    let d_loose_rule_used = d_own.is_none() && d_sites_equal_total_minus_2.is_some_and(|n| n >= mins.d_loose);
    let d_value = if d_loose_rule_used { total_cn.checked_sub(2) } else { d_own };

    // Zone A. It reads zone B after the fill.
    let (a_route, a_tally, a_value) = match spacer_cn {
        Some(spacer) => {
            let difference = total_cn.checked_sub(spacer);
            let replaced = match (exon9gc, b_value, difference) {
                (Some(gc), Some(b), Some(current)) => (current < gc && gc <= b) || (current > gc && gc >= b),
                _ => false,
            };
            if replaced {
                (ZoneARoute::TotalMinusSpacerReplacedByExon9gc, None, exon9gc)
            } else if difference.is_some() {
                (ZoneARoute::TotalMinusSpacer, None, difference)
            } else if exon9gc.is_some() {
                (ZoneARoute::Exon9gcFallback, None, exon9gc)
            } else {
                (ZoneARoute::None, None, None)
            }
        }
        None => {
            let a_tally = tally(zone(REP_END_POSITION, EXON9_END_POSITION), mins.a);
            match a_tally.decided() {
                Some(value) => (ZoneARoute::SiteVote, Some(a_tally), Some(value)),
                None if exon9gc.is_some() => (ZoneARoute::Exon9gcFallback, Some(a_tally), exon9gc),
                None => (ZoneARoute::None, Some(a_tally), None),
            }
        }
    };

    VoteEvidence {
        a_route,
        a_tally,
        a_value,
        b_tally,
        b_filled_from_neighbor,
        b_value,
        c_tally,
        c_filled_from_neighbor,
        c_value,
        d_tally,
        d_sites_equal_total_minus_2,
        d_loose_rule_used,
        d_value,
    }
}

/// Return a tag for the called CNV/hybrid group based on detected CN switching point.
pub fn get_cnvtag(
    total_cn: u32,
    _raw_d6_cn: &[f64],
    cn_call_per_site: &[Option<u32>],
    exon9gc_call_stringent: Option<u32>,
    spacer_cn: Option<u32>,
) -> (Option<String>, CnConsensus) {
    // exon9 to intron4 sites
    let exon9_intron4_sites: Vec<u32> = cn_call_per_site
        [EXON9_END_POSITION..INTRON4_BP_POSITION.min(cn_call_per_site.len())]
        .iter()
        .filter_map(|&a| a)
        .collect();
    let mut exon9_intron4_sites_consensus = get_consensus(&exon9_intron4_sites, EXON9_TO_INTRON4_SITES_MIN);

    // intron4 to intron1 sites
    let intron4_intron1_sites: Vec<u32> = cn_call_per_site
        [INTRON4_BP_POSITION.min(cn_call_per_site.len())
            ..INTRON1_BP_POSITION.min(cn_call_per_site.len())]
        .iter()
        .filter_map(|&a| a)
        .collect();
    let mut intron4_intron1_sites_consensus =
        get_consensus(&intron4_intron1_sites, INTRON4_TO_INTRON1_SITES_MIN);

    // Fill in missing consensus from neighbor
    if exon9_intron4_sites_consensus.is_none() && intron4_intron1_sites_consensus.is_some() {
        exon9_intron4_sites_consensus = intron4_intron1_sites_consensus;
    } else if intron4_intron1_sites_consensus.is_none()
        && exon9_intron4_sites_consensus.is_some()
    {
        intron4_intron1_sites_consensus = exon9_intron4_sites_consensus;
    }

    // intron1 upstream sites
    let intron1_upstream_sites: Vec<u32> = cn_call_per_site
        [INTRON1_BP_POSITION.min(cn_call_per_site.len())..]
        .iter()
        .filter_map(|&a| a)
        .collect();
    let mut intron1_upstream_sites_consensus =
        get_consensus(&intron1_upstream_sites, INTRON1_UPSTREAM_SITES_MIN);

    if intron1_upstream_sites_consensus.is_none() && total_cn >= 2 {
        let expected = total_cn - 2;
        let count_expected = intron1_upstream_sites
            .iter()
            .filter(|&&v| v == expected)
            .count();
        if count_expected >= INTRON1_UPSTREAM_SITES_MIN_LOOSE {
            intron1_upstream_sites_consensus = Some(expected);
        }
    }

    // Exon9 region consensus
    // Python computes `total_cn - spacer_cn` as a signed int; an impossible
    // spacer_cn > total_cn yields a negative which then fails the downstream
    // intron1_upstream consistency check at line ~127. We mirror that by
    // treating underflow as no-call here (which propagates the same way).
    let mut exon9region_sites_consensus = if let Some(sp_cn) = spacer_cn {
        let mut consensus_val = total_cn.checked_sub(sp_cn);
        if let (Some(exon9gc), Some(exon9_intron4), Some(current)) = (
            exon9gc_call_stringent,
            exon9_intron4_sites_consensus,
            consensus_val,
        ) {
            if current < exon9gc && exon9gc <= exon9_intron4 {
                consensus_val = Some(exon9gc);
            } else if current > exon9gc && exon9gc >= exon9_intron4 {
                consensus_val = Some(exon9gc);
            }
        }
        consensus_val
    } else {
        let exon9region_sites: Vec<u32> = cn_call_per_site
            [REP_END_POSITION..EXON9_END_POSITION.min(cn_call_per_site.len())]
            .iter()
            .filter_map(|&a| a)
            .collect();
        get_consensus(&exon9region_sites, EXON9REGION_SITES_MIN)
    };

    if exon9region_sites_consensus.is_none() && exon9gc_call_stringent.is_some() {
        exon9region_sites_consensus = exon9gc_call_stringent;
    }

    let consensus = CnConsensus {
        rep: REP_SITES_CN,
        exon9_and_downstream: exon9region_sites_consensus,
        exon9_to_intron4: exon9_intron4_sites_consensus,
        intron4_to_intron1: intron4_intron1_sites_consensus,
        intron1_upstream: intron1_upstream_sites_consensus,
    };

    let cn_increase = ["dup", "exon9hyb", "star68"];
    let cn_decrease = ["star13intron1", "star13", "star5"];

    // Check intron1_upstream must equal total_cn - 2
    if total_cn < 2 || consensus.intron1_upstream.is_none() || consensus.intron1_upstream.unwrap() != total_cn - 2 {
        return (None, consensus);
    }

    let mut change_point: Vec<String> = Vec::new();

    // Assign CNV events based on CNs of the different regions
    if let (Some(intron4_intron1), Some(intron1_upstream)) =
        (consensus.intron4_to_intron1, consensus.intron1_upstream)
    {
        for _ in 0..intron4_intron1.saturating_sub(intron1_upstream) {
            change_point.push("star13intron1".to_string());
        }
        for _ in 0..intron1_upstream.saturating_sub(intron4_intron1) {
            change_point.push("star68".to_string());
        }
    }
    if let (Some(exon9_intron4), Some(intron4_intron1)) =
        (consensus.exon9_to_intron4, consensus.intron4_to_intron1)
    {
        for _ in 0..exon9_intron4.saturating_sub(intron4_intron1) {
            change_point.push("star13intron1".to_string());
        }
    }
    if let (Some(exon9_downstream), Some(exon9_intron4)) =
        (consensus.exon9_and_downstream, consensus.exon9_to_intron4)
    {
        for _ in 0..exon9_downstream.saturating_sub(exon9_intron4) {
            change_point.push("star13".to_string());
        }
        for _ in 0..exon9_intron4.saturating_sub(exon9_downstream) {
            change_point.push("exon9hyb".to_string());
        }
    }
    if let Some(exon9_downstream) = consensus.exon9_and_downstream {
        let rep = consensus.rep;
        for _ in 0..rep.saturating_sub(exon9_downstream) {
            change_point.push("star5".to_string());
        }
        for _ in 0..exon9_downstream.saturating_sub(rep) {
            change_point.push("dup".to_string());
        }
    }

    if check_cn_match(
        &change_point,
        &cn_increase,
        &cn_decrease,
        consensus.intron1_upstream.unwrap(),
    ) {
        change_point.sort();
        let joined = change_point.join("_");
        let sv_call = transform_cnvtag(&joined);
        if sv_call.is_empty() {
            // The exon9hyb/star5 and dup/star13 cancellation rules in
            // transform_cnvtag can cancel every detected event, leaving no
            // tag. Route that into the existing no-call path instead of
            // reporting an empty-string CNV_group (finding #20).
            log::info!(
                "get_cnvtag: CNV events cancelled out (change points \"{}\") -- no CNV tag",
                joined
            );
            return (None, consensus);
        }
        return (Some(sv_call), consensus);
    }

    // No CNV — check if it's cn2
    if consensus.exon9_to_intron4 == Some(2)
        && consensus.intron4_to_intron1 == Some(2)
        && consensus.intron1_upstream == Some(2)
    {
        return (Some("cn2".to_string()), consensus);
    }

    (None, consensus)
}

/// Rename some CNV tags for downstream processing.
fn transform_cnvtag(cnvtag: &str) -> String {
    let mut split_call: Vec<String> = cnvtag.split('_').map(|s| s.to_string()).collect();

    if cnvtag != "exon9hyb_star5" {
        while split_call.contains(&"exon9hyb".to_string())
            && split_call.contains(&"star5".to_string())
        {
            if let Some(pos) = split_call.iter().position(|s| s == "exon9hyb") {
                split_call.remove(pos);
            }
            if let Some(pos) = split_call.iter().position(|s| s == "star5") {
                split_call.remove(pos);
            }
        }
    }
    if cnvtag != "dup_star13" {
        while split_call.contains(&"dup".to_string())
            && split_call.contains(&"star13".to_string())
        {
            if let Some(pos) = split_call.iter().position(|s| s == "dup") {
                split_call.remove(pos);
            }
            if let Some(pos) = split_call.iter().position(|s| s == "star13") {
                split_call.remove(pos);
            }
        }
    }

    if split_call.iter().all(|s| s == "dup") && !split_call.is_empty() {
        return format!("cn{}", split_call.len() + 2);
    }
    if cnvtag == "dup_dup_exon9hyb_star13intron1" {
        return "cn4".to_string();
    }
    split_call.join("_")
}

/// Check that the CNV combination produces the right final copy number.
fn check_cn_match(
    sv_list: &[String],
    cn_increase: &[&str],
    cn_decrease: &[&str],
    final_cn: u32,
) -> bool {
    if sv_list.is_empty() {
        return false;
    }
    let mut initial_cn: i32 = 2;
    for sv in sv_list {
        if cn_increase.contains(&sv.as_str()) {
            initial_cn += 1;
        }
        if cn_decrease.contains(&sv.as_str()) {
            initial_cn -= 1;
        }
    }
    initial_cn == final_cn as i32
}

#[cfg(test)]
mod tests {
    use super::*;

    // ---- transform_cnvtag: direct coverage of the pure helper ----
    //
    // finding #20: total_cn=4, all sites CN 2, exon9gc=None, spacer=Some(4)
    // drives get_cnvtag to build change_point events exon9hyb x2 + star5 x2,
    // which sort/join to exactly the string used below. transform_cnvtag
    // correctly cancels every matched pair down to "" -- that part of the
    // pure function is not the bug. The bug is one level up, in get_cnvtag,
    // which wrapped that "" in `Some("")` instead of treating a fully
    // cancelled result as a no-call. That is covered by the test below.

    #[test]
    fn transform_cnvtag_cancels_matched_pairs_to_empty_string() {
        assert_eq!(transform_cnvtag("exon9hyb_exon9hyb_star5_star5"), "");
    }

    /// Normal path: an uncancelled "dup" still becomes a real tag.
    #[test]
    fn transform_cnvtag_still_produces_a_real_tag_for_uncancelled_input() {
        assert_eq!(transform_cnvtag("dup"), "cn3");
    }

    /// Line ~210 special-cases this exact pair so it is NOT cancelled --
    /// it denotes a specific *5-with-exon9-hybrid call, not a cancellation.
    #[test]
    fn transform_cnvtag_does_not_cancel_the_exon9hyb_star5_special_case() {
        assert_eq!(transform_cnvtag("exon9hyb_star5"), "exon9hyb_star5");
    }

    // ---- get_cnvtag: the actual bug -- Some("") must become a no-call ----

    #[test]
    fn get_cnvtag_reports_no_call_instead_of_an_empty_tag_when_events_cancel() {
        // finding #20's exact traced scenario: total_cn=4, all sites CN 2,
        // exon9gc_call_stringent=None, spacer_cn=Some(4). This produces
        // change_point events exon9hyb x2 + star5 x2, which cancel to ""
        // in transform_cnvtag. Before the fix, get_cnvtag returned
        // `Some("".to_string())`, which main.rs would print as CNV_group "".
        let cn_call_per_site = vec![Some(2u32); 120];
        let raw_d6_cn = vec![2.0f64; 120];
        let (tag, _consensus) = get_cnvtag(4, &raw_d6_cn, &cn_call_per_site, None, Some(4));
        assert_eq!(
            tag, None,
            "an all-events-cancel result must be a no-call, not Some(\"\")"
        );
    }

    // ---- vote_evidence (`Structure_vote`, item 6 part 2) ----

    const N_SITES: usize = 117; // one value for each PSV row, as the caller passes

    struct Case {
        total: u32,
        sites: Vec<Option<u32>>,
        exon9gc: Option<u32>,
        spacer: Option<u32>,
    }

    /// A small fixed random source, so the grid is the same on every run.
    struct Lcg(u64);
    impl Lcg {
        fn below(&mut self, n: u64) -> u64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (self.0 >> 33) % n
        }
    }

    /// Put `k` copies of `major` on random positions of `start..end`. The other positions get no call
    /// (`others` 0), one second value (`others` 1), or a mix of no call and random values (`others` 2).
    fn fill_zone(rng: &mut Lcg, sites: &mut [Option<u32>], start: usize, end: usize, major: u32, k: usize, others: u64) {
        let n = end - start;
        let k = k.min(n);
        let mut positions: Vec<usize> = (start..end).collect();
        for i in 0..k {
            let j = i + rng.below((n - i) as u64) as usize;
            positions.swap(i, j);
        }
        let second = (major + 1 + rng.below(4) as u32) % 5;
        for (i, &at) in positions.iter().enumerate() {
            sites[at] = if i < k {
                Some(major)
            } else {
                match others {
                    0 => None,
                    1 => Some(second),
                    _ if rng.below(2) == 0 => None,
                    _ => Some((major + 1 + rng.below(4) as u32) % 5),
                }
            };
        }
    }

    /// Counts near each zone's minimum: every combination of them, ten random cases each.
    fn grid() -> Vec<Case> {
        let near = |n: usize, m: usize| vec![0, m - 2, m - 1, m, m + 1, n];
        let ks_a: Vec<usize> = (0..=6).collect();
        let ks_b = near(31, EXON9_TO_INTRON4_SITES_MIN);
        let ks_c = near(34, INTRON4_TO_INTRON1_SITES_MIN);
        let mut ks_d = near(43, INTRON1_UPSTREAM_SITES_MIN);
        ks_d.extend([INTRON1_UPSTREAM_SITES_MIN_LOOSE - 1, INTRON1_UPSTREAM_SITES_MIN_LOOSE]);
        let mut rng = Lcg(20261207);
        let mut cases = Vec::new();
        for &ka in &ks_a {
            for &kb in &ks_b {
                for &kc in &ks_c {
                    for &kd in &ks_d {
                        for _ in 0..10 {
                            let total = rng.below(7) as u32;
                            let pick = |rng: &mut Lcg| match rng.below(6) {
                                0 => None,
                                _ => Some(rng.below(5) as u32),
                            };
                            let spacer = pick(&mut rng);
                            let exon9gc = pick(&mut rng);
                            let mut sites = vec![None; N_SITES];
                            for site in sites.iter_mut().take(REP_END_POSITION) {
                                *site = Some(rng.below(5) as u32);
                            }
                            let major_b = rng.below(5) as u32;
                            let major_c = if rng.below(2) == 0 { major_b } else { rng.below(5) as u32 };
                            let major_d = if total >= 2 && rng.below(2) == 0 { total - 2 } else { rng.below(5) as u32 };
                            let major_a = rng.below(5) as u32;
                            let others = rng.below(3);
                            fill_zone(&mut rng, &mut sites, REP_END_POSITION, EXON9_END_POSITION, major_a, ka, others);
                            fill_zone(&mut rng, &mut sites, EXON9_END_POSITION, INTRON4_BP_POSITION, major_b, kb, others);
                            fill_zone(&mut rng, &mut sites, INTRON4_BP_POSITION, INTRON1_BP_POSITION, major_c, kc, others);
                            fill_zone(&mut rng, &mut sites, INTRON1_BP_POSITION, N_SITES, major_d, kd, others);
                            cases.push(Case { total, sites, exon9gc, spacer });
                        }
                    }
                }
            }
        }
        // The edge inputs of the design page: no site called, one distinct value, spacer above total,
        // total copy number 0, 1 and 2.
        for total in 0..=2u32 {
            for value in [None, Some(0), Some(total)] {
                for spacer in [None, Some(0), Some(3)] {
                    for exon9gc in [None, Some(1)] {
                        cases.push(Case { total, sites: vec![value; N_SITES], exon9gc, spacer });
                    }
                }
            }
        }
        cases
    }

    /// The number of cases where a zone value of the given vote differs from the consensus of `get_cnvtag`.
    fn pin_mismatches(mins: VoteMins, cases: &[Case]) -> usize {
        cases
            .iter()
            .filter(|c| {
                let (_, used) = get_cnvtag(c.total, &[], &c.sites, c.exon9gc, c.spacer);
                vote_evidence_with(mins, c.total, &c.sites, c.exon9gc, c.spacer).differs_from(&used)
            })
            .count()
    }

    #[test]
    fn vote_evidence_gives_the_zone_values_of_get_cnvtag_on_the_whole_grid() {
        let cases = grid();
        assert_eq!(cases.len(), 7 * 6 * 6 * 8 * 10 + 54);
        assert_eq!(pin_mismatches(VOTE_MINS, &cases), 0);
        // The grid reaches every route and rule; a class with no case fails here.
        let evidence: Vec<VoteEvidence> =
            cases.iter().map(|c| vote_evidence(c.total, &[], &c.sites, c.exon9gc, c.spacer)).collect();
        let count = |f: &dyn Fn(&VoteEvidence) -> bool| evidence.iter().filter(|e| f(e)).count();
        let classes: [(&str, usize); 14] = [
            ("route total_minus_spacer", count(&|e| e.a_route == ZoneARoute::TotalMinusSpacer)),
            ("route replaced_by_exon9gc", count(&|e| e.a_route == ZoneARoute::TotalMinusSpacerReplacedByExon9gc)),
            ("route site_vote", count(&|e| e.a_route == ZoneARoute::SiteVote)),
            ("route exon9gc_fallback", count(&|e| e.a_route == ZoneARoute::Exon9gcFallback)),
            ("route none", count(&|e| e.a_route == ZoneARoute::None)),
            ("B filled from C", count(&|e| e.b_filled_from_neighbor)),
            ("C filled from B", count(&|e| e.c_filled_from_neighbor)),
            ("B and C both without value", count(&|e| e.b_value.is_none())),
            ("D by the vote", count(&|e| e.d_tally.decided().is_some())),
            ("D by the loose rule", count(&|e| e.d_loose_rule_used)),
            ("D without value", count(&|e| e.d_value.is_none())),
            ("B winner one short", count(&|e| e.b_tally.winner.is_some_and(|w| w.1 == EXON9_TO_INTRON4_SITES_MIN - 1))),
            ("C winner one short", count(&|e| e.c_tally.winner.is_some_and(|w| w.1 == INTRON4_TO_INTRON1_SITES_MIN - 1))),
            ("D winner one short", count(&|e| e.d_tally.winner.is_some_and(|w| w.1 == INTRON1_UPSTREAM_SITES_MIN - 1))),
        ];
        for (name, n) in classes {
            assert!(n > 0, "no grid case in the class {name}");
        }
    }

    #[test]
    fn the_pin_check_fails_on_a_vote_with_zone_c_at_18() {
        let broken = VoteMins { c: 18, ..VOTE_MINS };
        assert!(pin_mismatches(broken, &grid()) > 0, "the pin check cannot see a changed minimum");
    }

    fn sites_from(fills: &[(usize, usize, Option<u32>)]) -> Vec<Option<u32>> {
        let mut sites = vec![None; N_SITES];
        for &(start, end, value) in fills {
            for site in &mut sites[start..end] {
                *site = value;
            }
        }
        sites
    }

    fn tally_of(sites_with_call: usize, winner: Option<(u32, usize)>, runner_up: Option<(u32, usize)>, min_required: usize) -> ZoneTally {
        ZoneTally { sites_with_call, winner, runner_up, min_required }
    }

    /// The vote of one hand-written case, after a check that its zone values agree with `get_cnvtag`.
    fn hand(total: u32, sites: &[Option<u32>], exon9gc: Option<u32>, spacer: Option<u32>) -> VoteEvidence {
        let (_, used) = get_cnvtag(total, &[], sites, exon9gc, spacer);
        let e = vote_evidence(total, &[], sites, exon9gc, spacer);
        assert!(!e.differs_from(&used), "{e:?} against {used:?}");
        e
    }

    // The counts, runner-ups and routes have nothing in the old code to compare with. The expected
    // values below were written by hand from the site vectors, not taken from a run.

    #[test]
    fn hand_case_every_site_two() {
        let e = hand(4, &sites_from(&[(0, 117, Some(2))]), None, Some(2));
        assert_eq!(
            e,
            VoteEvidence {
                a_route: ZoneARoute::TotalMinusSpacer,
                a_tally: None,
                a_value: Some(2),
                b_tally: tally_of(31, Some((2, 31)), None, 18),
                b_filled_from_neighbor: false,
                b_value: Some(2),
                c_tally: tally_of(34, Some((2, 34)), None, 19),
                c_filled_from_neighbor: false,
                c_value: Some(2),
                d_tally: tally_of(43, Some((2, 43)), None, 25),
                d_sites_equal_total_minus_2: Some(43),
                d_loose_rule_used: false,
                d_value: Some(2),
            }
        );
    }

    #[test]
    fn hand_case_no_site_called() {
        let e = hand(4, &sites_from(&[]), None, None);
        assert_eq!(e.a_route, ZoneARoute::None);
        assert_eq!(e.a_tally, Some(tally_of(0, None, None, 4)));
        assert_eq!(e.a_value, None);
        assert_eq!(e.b_tally, tally_of(0, None, None, 18));
        assert_eq!((e.b_filled_from_neighbor, e.b_value), (false, None));
        assert_eq!((e.c_filled_from_neighbor, e.c_value), (false, None));
        assert_eq!(e.d_tally, tally_of(0, None, None, 25));
        assert_eq!((e.d_sites_equal_total_minus_2, e.d_loose_rule_used, e.d_value), (Some(0), false, None));
    }

    #[test]
    fn hand_case_zone_b_one_short_takes_zone_c() {
        let sites = sites_from(&[(9, 26, Some(3)), (26, 40, Some(2)), (40, 74, Some(3))]);
        let e = hand(5, &sites, None, Some(1));
        assert_eq!(e.b_tally, tally_of(31, Some((3, 17)), Some((2, 14)), 18));
        assert_eq!((e.b_filled_from_neighbor, e.b_value), (true, Some(3)));
        assert_eq!(e.c_tally, tally_of(34, Some((3, 34)), None, 19));
        assert_eq!((e.c_filled_from_neighbor, e.c_value), (false, Some(3)));
        assert_eq!((e.a_route, e.a_value), (ZoneARoute::TotalMinusSpacer, Some(4)));
        assert_eq!((e.d_sites_equal_total_minus_2, e.d_value), (Some(0), None));
    }

    #[test]
    fn hand_case_zone_c_takes_zone_b() {
        let e = hand(4, &sites_from(&[(9, 40, Some(2))]), None, Some(2));
        assert_eq!(e.c_tally, tally_of(0, None, None, 19));
        assert_eq!((e.c_filled_from_neighbor, e.c_value), (true, Some(2)));
        assert_eq!((e.b_filled_from_neighbor, e.b_value), (false, Some(2)));
    }

    #[test]
    fn hand_case_a_tie_below_the_minimum_keeps_the_value_seen_first() {
        let sites = sites_from(&[(9, 24, Some(2)), (24, 39, Some(3))]);
        let e = hand(4, &sites, Some(1), None);
        assert_eq!(e.b_tally, tally_of(30, Some((2, 15)), Some((3, 15)), 18));
        assert_eq!((e.b_value, e.c_value), (None, None));
        assert_eq!((e.b_filled_from_neighbor, e.c_filled_from_neighbor), (false, false));
        // No spacer copy number and no site called in zone A: the exon 9 value is taken.
        assert_eq!(e.a_tally, Some(tally_of(0, None, None, 4)));
        assert_eq!((e.a_route, e.a_value), (ZoneARoute::Exon9gcFallback, Some(1)));
    }

    #[test]
    fn hand_case_the_loose_rule_gives_zone_d() {
        let e = hand(4, &sites_from(&[(74, 94, Some(2)), (94, 117, Some(3))]), None, Some(2));
        assert_eq!(e.d_tally, tally_of(43, Some((3, 23)), Some((2, 20)), 25));
        assert_eq!((e.d_sites_equal_total_minus_2, e.d_loose_rule_used, e.d_value), (Some(20), true, Some(2)));
    }

    #[test]
    fn hand_case_too_few_sites_for_the_loose_rule() {
        let e = hand(4, &sites_from(&[(74, 88, Some(2))]), None, Some(2));
        assert_eq!(e.d_tally, tally_of(14, Some((2, 14)), None, 25));
        assert_eq!((e.d_sites_equal_total_minus_2, e.d_loose_rule_used, e.d_value), (Some(14), false, None));
    }

    #[test]
    fn hand_case_total_one_has_no_loose_count() {
        let e = hand(1, &sites_from(&[(74, 117, Some(0))]), None, Some(0));
        assert_eq!(e.d_tally, tally_of(43, Some((0, 43)), None, 25));
        assert_eq!((e.d_sites_equal_total_minus_2, e.d_loose_rule_used, e.d_value), (None, false, Some(0)));
        assert_eq!((e.a_route, e.a_value), (ZoneARoute::TotalMinusSpacer, Some(1)));
    }

    #[test]
    fn hand_case_spacer_above_total() {
        let sites = sites_from(&[(0, 117, Some(0))]);
        let e = hand(2, &sites, None, Some(3));
        assert_eq!((e.a_route, e.a_tally.clone(), e.a_value), (ZoneARoute::None, None, None));
        let e = hand(2, &sites, Some(2), Some(3));
        assert_eq!((e.a_route, e.a_value), (ZoneARoute::Exon9gcFallback, Some(2)));
    }

    #[test]
    fn hand_case_the_exon9_value_replaces_total_minus_spacer_only_between_it_and_zone_b() {
        let sites = sites_from(&[(0, 117, Some(2))]);
        // total - spacer = 3; the exon 9 value 2 lies between 3 and zone B's 2.
        let e = hand(4, &sites, Some(2), Some(1));
        assert_eq!((e.a_route, e.a_value), (ZoneARoute::TotalMinusSpacerReplacedByExon9gc, Some(2)));
        // 4 does not lie between 3 and 2.
        let e = hand(4, &sites, Some(4), Some(1));
        assert_eq!((e.a_route, e.a_value), (ZoneARoute::TotalMinusSpacer, Some(3)));
    }

    #[test]
    fn hand_case_the_site_vote_of_zone_a() {
        let e = hand(4, &sites_from(&[(3, 7, Some(3)), (7, 9, Some(1))]), None, None);
        assert_eq!(e.a_tally, Some(tally_of(6, Some((3, 4)), Some((1, 2)), 4)));
        assert_eq!((e.a_route, e.a_value), (ZoneARoute::SiteVote, Some(3)));
        let e = hand(4, &sites_from(&[(3, 6, Some(3)), (6, 8, Some(1))]), None, None);
        assert_eq!(e.a_tally, Some(tally_of(5, Some((3, 3)), Some((1, 2)), 4)));
        assert_eq!((e.a_route, e.a_value), (ZoneARoute::None, None));
    }

    #[test]
    fn vote_evidence_takes_a_short_site_list_without_a_crash() {
        // Never given to get_cnvtag, which would crash on a list shorter than 9 sites.
        for len in [0, 2, 5, 8] {
            for spacer in [None, Some(1)] {
                let e = vote_evidence(4, &[], &vec![Some(2); len], None, spacer);
                assert_eq!(e.b_tally.sites_with_call + e.c_tally.sites_with_call + e.d_tally.sites_with_call, 0);
                if spacer.is_none() {
                    assert_eq!(e.a_tally.unwrap().sites_with_call, len.saturating_sub(3));
                }
            }
        }
    }
}
