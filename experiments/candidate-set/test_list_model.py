"""Pins the numbers of list_model.py on made-up counts. Run: python3 -P -B experiments/candidate-set/test_list_model.py"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import list_model as lm  # noqa: E402

M = lm.Model(REPO)
S100, S1847, S2851, S4181 = "g.42130692G>A", "g.42128945C>T", "g.42127941G>A", "g.42126611C>G"
SITE = "g.42128071C>G"
TINY = {"*1": [], "*2": [S2851, S4181], "*4": [S100, S1847, S4181], "*10": [S100, S4181], "*65": [S100, S2851, S4181]}


def record(counts, called, genotype, **over):
    rec = {"Total_CN": 4, "CNV_group": "cn2", "Spacer_CN": 2, "CNV_consensus": "2,2,2,2,2", "Exon9_CN": 2,
           "Genotype": genotype, "Variants_called": called, "Variant_raw_count": counts,
           "Uncallable_target_sites": []}
    rec.update(over)
    return rec


def flat(depth, over):
    counts = {n: f"0,{depth}" for n, _ in M.panel}
    counts.update(over)
    return counts


def exact(pair, depth=40):
    toks = M.star[pair[0]] + M.star[pair[1]]
    counts = {}
    for name, homo in M.panel:
        k, n = toks.count(name), 4 if homo else 2
        alt = depth * k // n
        counts[name] = f"{alt},{depth - alt}"
    return counts, list(toks)


def close(got, want):
    # Relative at every size: with an absolute part, 0.0 would pass for a tiny expected fit.
    return abs(got - want) <= 1e-9 * abs(want)


def test_table_sizes():
    assert len(M.panel) == 159 and sum(1 for p in M.panel if p[1]) == 19
    assert len(M.star) == 213 and sum(1 for t in M.star.values() if "exon9gc" in t) == 6
    assert M.level == 0.01 / 159 == 6.289308176100629e-05
    # The nine noisy sites are the caller's own list (`call_variants::NOISY_VAR`), in its order.
    import re
    src = open(os.path.join(REPO, "cyrius-rs", "src", "caller", "call_variants.rs")).read()
    body = re.search(r"pub const NOISY_VAR: &\[&str\] = &\[(.*?)\];", src, re.S).group(1)
    assert tuple(re.findall(r'"([^"]+)"', body)) == lm.NOISY_SITES and len(lm.NOISY_SITES) == 9


def test_tiny_cases_give_the_design_page_lists():
    cases = [
        ("*2/*4", 30, {S100: "15,15", S1847: "14,16", S2851: "16,14", S4181: "30,0"}, "one_fits", ["*2/*4"]),
        ("*4/*65", 28, {S100: "22,4", S1847: "14,13", S2851: "13,15", S4181: "28,0"}, "several_fit", ["*2/*4", "*4/*65"]),
        ("*4/*65", 28, {S100: "24,3", S1847: "14,13", S2851: "13,15", S4181: "28,0"}, "several_fit", ["*2/*4", "*4/*65"]),
        ("*4/*65", 196, {S100: "154,28", S1847: "98,91", S2851: "91,105", S4181: "196,0"}, "one_fits", ["*4/*65"]),
        ("*1/*4", 30, {S100: "0,30", S1847: "15,15", S2851: "0,30", S4181: "0,30"}, "none_fits", []),
        ("*1/*2", 30, {S100: "3,27", S1847: "0,30", S2851: "15,15", S4181: "14,16"}, "several_fit", ["*1/*2", "*1/*65"]),
        ("*2/*4", 370, {S100: "64,306", S1847: "185,185", S2851: "185,185", S4181: "370,0"}, "none_fits", []),
    ]
    for call, depth, over, status, fits in cases:
        b = M.block(record(flat(depth, over), [], call), star=TINY)
        assert (b["Status"], b["Fits"], b["Pairs_tested"]) == (status, fits, 15), (call, over, b["Status"], b["Fits"])


def test_c2_is_described_as_the_design_page_sketches_it():
    over = {S100: "22,4", S1847: "14,13", S2851: "13,15", S4181: "28,0"}
    b = M.block(record(flat(28, over), [], "*4/*65"), star=TINY)
    other, call = b["Described"]
    assert (other["Diplotype"], other["Is_call"], call["Diplotype"], call["Is_call"]) == ("*2/*4", False, "*4/*65", True)
    w = other["Weakest_site"]
    assert (w["Site"], w["Alt"], w["Ref"], w["Of"], w["Copies"]) == (S100, 22, 4, 2, 1)
    assert close(w["Fit"][1], 0.007938417663665017) and close(call["Weakest_site"]["Fit"][2], 0.059974315540111046)
    assert w["Masked"] is None and b["Sites_masked"] == []
    d = other["Differs_from_call"]
    assert len(d) == 1 and (d[0]["Site"], d[0]["Copies"], d[0]["Copies_call"]) == (S100, [1], [2])
    assert call["Differs_from_call"] == [] and "Separation" not in other and "Separation" not in call
    assert b["In_words"] == ("2 diplotypes fit. Today's call *4/*65 is on the list. "
                             "The one site where *2/*4 is certain to differ from it is g.42130692G>A: 22 alt / 4 ref.")


def test_none_fits_shows_where_the_call_fails_and_suggests_nothing():
    over = {S100: "0,30", S1847: "15,15", S2851: "0,30", S4181: "0,30"}
    b = M.block(record(flat(30, over), [], "*1/*4"), star=TINY)
    assert b["Status"] == "none_fits" and b["Call_on_list"] is False and "Closest" not in b
    entry = b["Call"][0]
    assert (entry["In_table"], entry["On_list"]) == (True, False)
    assert [(r["Site"], r["Alt"], r["Ref"], r["Copies"]) for r in entry["Fails_at"]] == [(S4181, 0, 30, 1), (S100, 0, 30, 1)]
    assert b["In_words"] == "Today's call *1/*4 is not on the list. No diplotype in the table fits the read counts."
    assert b["Note"] == lm.NOTE == (
        "exploratory; reads lost in mapping are not in the model; "
        "the caller's counts at the three read-pair sites are taken as they are; this is not a PASS; "
        "a fit is not the chance that a diplotype is right; the order of the list means nothing")


def test_full_table_exact_pair_and_the_fixture_site():
    c, toks = exact(("*2", "*4"))
    b = M.block(record(c, toks, "*2/*4"))
    assert (b["Status"], b["Pairs_tested"], b["Pairs_fit"], b["Fit_before_caller_sites"]) == ("several_fit", 21528, 10, 9)
    assert b["Fits"] == ["*2/*4", "*4/*11", "*4/*31", "*4/*55", "*4/*85", "*4/*98", "*4/*125", "*4/*128"]
    assert b["Call_on_list"] is True and c[SITE] == "0,40"
    for count, kwargs in (("40,0", {"level": 0.0}), ("14,26", {"rho": 0.03})):
        c2 = dict(c, **{SITE: count})
        bad = M.block(record(c2, toks, "*2/*4"))
        assert bad["Status"] == "none_fits"
        assert [r["Site"] for r in bad["Call"][0]["Fails_at"]] == [SITE]
        assert lm.Model(REPO, **kwargs).block(record(c2, toks, "*2/*4"))["Call"][0]["On_list"] is True
    c2 = dict(c, **{SITE: "21,79"})
    assert M.block(record(c2, toks, "*2/*4"))["Call_on_list"] is True
    assert lm.Model(REPO, mix=0.0).block(record(c2, toks, "*2/*4"))["Call"][0]["On_list"] is False


def test_the_read_pair_step():
    c, toks = exact(("*1", "*27"))
    assert toks == ["g.42126938C>T"]
    once = M.block(record(c, toks, "*1/*27"))
    never = M.block(record(c, [], "*1/*1"))
    off = M.block(record(c, [], "*1/*1"), caller_sites=False)
    assert (len(once["Fits"]), once["Fits"][0], once["Fit_before_caller_sites"], once["Not_described"]) == (11, "*1/*27", 95, 1)
    assert (len(never["Fits"]), never["Fits"][0], never["Not_described"]) == (56, "*1/*1", 46)
    assert (len(off["Fits"]), off["Not_described"]) == (95, 85)
    bad = M.block(record(c, [], "*1/*27"))
    assert bad["Call_on_list"] is False
    assert bad["Call"][0]["Fails_at"] == []
    assert [(r["Site"], r["Copies"], r["Called"]) for r in bad["Call"][0]["Fails_at_caller_sites"]] == [("g.42126938C>T", 1, 0)]
    # The sentence says when the list rests on the caller's own counts at the read-pair sites.
    before = " Before the caller's own counts at the three read-pair sites were applied, 95 fit."
    assert once["In_words"] == "11 diplotypes fit." + before + " Today's call *1/*27 is on the list."
    assert never["In_words"] == "56 diplotypes fit." + before + " Today's call *1/*1 is on the list."
    assert bad["In_words"] == "Today's call *1/*27 is not on the list. 56 diplotypes fit." + before
    assert off["In_words"] == "95 diplotypes fit. Today's call *1/*1 is on the list."
    three = M.block(record(c, toks * 3, "*1/*27"))        # a count no table pair has: the step removes all 95
    assert (three["Status"], three["Fit_before_caller_sites"]) == ("none_fits", 95)
    assert three["In_words"] == ("Today's call *1/*27 is not on the list. No diplotype in the table fits the read "
                                 "counts together with the caller's own counts at the three read-pair sites." + before)
    assert three["Call"][0]["Fails_at"] == [] and len(three["Call"][0]["Fails_at_caller_sites"]) == 1


def test_same_variants_split_differently():
    c, toks = exact(("*1", "*32"))
    b = M.block(record(c, toks, "*1/*32"))
    assert (len(b["Fits"]), b["Fit_before_caller_sites"], b["Not_described"], len(b["Described"])) == (14, 51, 4, 10)
    assert b["Fits"][:3] == ["*1/*32", "*27/*41", "*27/*138"] and b["Fits"][-1] == "*119/*162"
    assert b["Same_variants"] == [{"Diplotypes": ["*1/*32", "*27/*41", "*119/*162"], "Printed_by_caller": ["*1/*32"]}]
    assert b["Call_narrowed_by"] == "none_recorded"
    by_name = {d["Diplotype"]: d for d in b["Described"]}
    assert by_name["*27/*41"]["Differs_from_call"] == [] and by_name["*27/*41"]["Separation"] == "same_variants"
    assert [r["Site"] for r in by_name["*27/*138"]["Differs_from_call"]] == ["g.42126647C>T"]
    for extra, want in (({"Resolved_by": "fragment_phase"}, "read_backed_phasing"), ({"Resolved_by": "resolver"}, "resolver"),
                        ({"Call_info": "pick_common_allele"}, "rare_allele_rule"),
                        ({"Resolved_by": "resolver", "Call_info": "pick_common_allele"}, "resolver")):
        narrowed = M.block(record(c, toks, "*1/*32", **extra))
        assert narrowed["Call_narrowed_by"] == want and "Chosen_by" not in narrowed["Same_variants"][0]
    both = M.block(record(c, toks, "*1/*32;*27/*41"))
    assert both["Call_on_list"] is True and both["Same_variants"][0]["Printed_by_caller"] == ["*1/*32", "*27/*41"]


def test_scope_and_unreadable_counts():
    c, toks = exact(("*1", "*2"))
    assert M.block(record(c, toks, "*1/*2x2", Total_CN=5, CNV_group="cn3"))["Reason"] == ["total_cn", "cnv_group"]
    assert M.block(record(c, toks + ["exon9gc"], "*1/*4.013"))["Reason"] == ["exon9gc_called"]
    assert M.block(record(c, toks, "*1/*2", CNV_consensus="2,2,2,2,3"))["Reason"] == ["consensus_not_2"]
    assert M.block(record(c, toks, "*1/*2", Exon9_CN=3))["Reason"] == ["exon9_cn"]
    none = record(None, None, None, Total_CN=None, CNV_group=None, Spacer_CN=None, CNV_consensus=None, Exon9_CN=None)
    assert M.block(none)["Reason"] == ["total_cn", "cnv_group", "spacer_cn", "consensus_missing", "genotype",
                                       "variants_called_missing", "no_counts"]
    b = M.block(record(dict(c, **{SITE: "many"}), toks, "*1/*2"))
    assert (b["Status"], b["Reason"], b["In_words"]) == ("no_list", [f"counts_unreadable: {SITE}"],
                                                         f"No list: counts_unreadable: {SITE}.")
    assert M.block(record(None, [], "*1/*1"), use_scope=False)["Reason"] == ["no_counts"]
    half = M.block(record({n: "20,20" for n, _ in M.panel}, [], "*1/*2"))
    assert half["Status"] == "none_fits" and len(half["Call"][0]["Fails_at"]) == 157


def test_a_variant_on_both_copies_needs_the_callers_count_of_two():
    c, toks = exact(("*27", "*27"))
    assert toks == ["g.42126938C>T", "g.42126938C>T"]
    twice = M.block(record(c, toks, "*27/*27"))
    assert (twice["Fits"], twice["Call_on_list"], twice["Pairs_fit"], twice["Fit_before_caller_sites"]) == (["*27/*27"], True, 1, 95)
    off = M.block(record(c, toks, "*27/*27"), caller_sites=False)
    assert (len(off["Fits"]), "*27/*27" in off["Fits"]) == (95, True)
    once = M.block(record(c, toks[:1], "*27/*27"))
    assert (len(once["Fits"]), once["Fits"][0], once["Call_on_list"], "*27/*27" in once["Fits"]) == (11, "*1/*27", False, False)
    assert once["Call"][0]["Fails_at"] == []
    assert once["Call"][0]["Fails_at_caller_sites"] == [{"Site": "g.42126938C>T", "Raw": None, "Copies": 2, "Called": 1}]
    assert once["In_words"] == ("Today's call *27/*27 is not on the list. 11 diplotypes fit. "
                                "Before the caller's own counts at the three read-pair sites were applied, 95 fit.")
    assert twice["In_words"] == ("One diplotype fits: *27/*27. Before the caller's own counts at the three read-pair "
                                 "sites were applied, 95 fit. Today's call *27/*27 is on the list.")


def test_a_call_partly_on_the_list():
    c, toks = exact(("*2", "*4"))
    b = M.block(record(c, toks, "*2/*4;*1/*1"))
    assert b["Call_on_list"] is False and b["Same_variants"] == []
    assert [(e["Diplotype"], e["In_table"], e["On_list"]) for e in b["Call"]] == [("*2/*4", True, True), ("*1/*1", True, False)]
    assert b["In_words"] == ("Today's call *2/*4;*1/*1 is only partly on the list. 8 diplotypes fit. "
                             "Before the caller's own counts at the three read-pair sites were applied, 9 fit.")
    assert (b["Described"][0]["Diplotype"], b["Described"][0]["Is_call"], b["Described"][0]["Differs_from_call"]) == ("*2/*4", True, [])
    assert [r["Site"] for r in b["Described"][1]["Differs_from_call"]] == ["g.42129910C>G"]
    assert len(b["Call"][1]["Fails_at"]) == 7 and b["Call"][1]["Fails_at_caller_sites"] == []
    # One on-list option is enough for the comparison, and so for `Separation` (review finding 5).
    c, toks = exact(("*1", "*32"))
    b = M.block(record(c, toks, "*1/*32;*2/*4"))
    assert b["Call_on_list"] is False
    assert [(e["Diplotype"], e["On_list"]) for e in b["Call"]] == [("*1/*32", True), ("*2/*4", False)]
    by_name = {d["Diplotype"]: d for d in b["Described"]}
    assert by_name["*27/*41"]["Differs_from_call"] == [] and by_name["*27/*41"]["Separation"] == "same_variants"
    assert by_name["*1/*32"]["Is_call"] is True and "Separation" not in by_name["*1/*32"]
    assert b["Same_variants"] == [{"Diplotypes": ["*1/*32", "*27/*41", "*119/*162"], "Printed_by_caller": ["*1/*32"]}]


def test_no_read_at_any_site_gives_no_list():
    none = {n: "0,0" for n, _ in M.panel}
    b = M.block(record(none, [], "*1/*1"))
    assert (b["Status"], b["Reason"], b["In_words"]) == ("no_list", ["no_reads"], "No list: no_reads.")
    one = dict(none, **{S100: "0,40"})
    on = M.block(record(one, [], "*1/*1"))
    assert (on["Status"], len(on["Fits"]), on["Pairs_fit"], on["Sites_judged"], len(on["Sites_no_reads"])) == ("several_fit", 9870, 12561, 1, 158)
    assert on["Described"][0]["Weakest_site"]["Site"] == S100
    off = M.block(record(one, [], "*1/*1"), caller_sites=False)
    assert (len(off["Fits"]), off["Pairs_fit"]) == (10878, 13695)


def test_depth_decides_how_long_the_list_is():
    assert len(M.block(record(flat(40, {}), [], "*1/*1"))["Fits"]) == 56
    assert M.block(record(flat(100, {}), [], "*1/*1"))["Fits"] == ["*1/*1"]


def test_the_tail_sums_both_tails():
    # A tiny upper tail is a small number, not zero (the page's own tail, 1 minus the lower, gives 0.0 here).
    # `close` is relative, so a tail that came out as 0.0 fails this line.
    assert close(M.tail(40, 0, 0, 2), 2.2311665907887433e-23) and float(M.page.tail(40, 0, 0, 2)) == 0.0
    assert not close(0.0, 2.2311665907887433e-23) and close(0.0, 0.0)
    # Where the page's tail is not tiny the two agree.
    for alt, ref, k, n in ((22, 4, 1, 2), (22, 4, 2, 2), (0, 46, 1, 2), (64, 306, 1, 2), (3, 27, 1, 4), (20, 20, 1, 2)):
        assert lm.tied(M.tail(alt, ref, k, n), float(M.page.tail(alt, ref, k, n))), (alt, ref, k, n)
    # Mirror counts give the same fit up to float noise: equal by the tie rule, not always equal bit for bit.
    assert lm.tied(M.tail(14, 26, 1, 2), M.tail(26, 14, 1, 2)) and M.tail(14, 26, 1, 2) != M.tail(26, 14, 1, 2)
    # The tie rule is relative at every size of fit: two tiny fits that are far apart are not tied.
    assert not lm.tied(1e-20, 1e-14) and not lm.tied(1e-14, 1e-20) and lm.tied(1e-20 * (1 + 1e-11), 1e-20)
    assert lm.tied(0.0, 0.0) and not lm.tied(1e-300, 0.0)


def test_near_ties_go_to_the_earlier_site():
    # g.42127941G>A stands before g.42130692G>A in the site file. `*2/*4` carries each on one copy.
    c, toks = exact(("*2", "*4"))
    for first, second in (("26,14", "14,26"), ("14,26", "26,14")):
        b = M.block(record(dict(c, **{S2851: first, S100: second}), toks, "*2/*4"))
        w = [d for d in b["Described"] if d["Is_call"]][0]["Weakest_site"]
        assert (w["Site"], w["Raw"], w["Copies"]) == (S2851, first, 1) and close(w["Fit"][1], 0.2647350357148512)


def test_the_cut_off_looks_at_the_smallest_fit_in_either_order_of_the_sites():
    # Mirror counts give two fits that are tied and not equal. The tie rule picks the site that is shown.
    # It must not decide whether the pair fits: the smallest fit itself meets the cut-off.
    fit = {"26,14": M.tail(26, 14, 1, 2), "14,26": M.tail(14, 26, 1, 2)}
    lower = min(fit, key=fit.get)
    lo, hi = sorted(fit.values())
    # If this line fails, the two sums came out equal on this machine. Then this test cannot tell the two
    # rules apart here. It does not mean that the cut-off rule is broken.
    assert lo < hi and lm.tied(lo, hi) and lm.tied(hi, lo)
    c, toks = exact(("*2", "*4"))
    for first, second in (("26,14", "14,26"), ("14,26", "26,14")):       # the two sites change places
        rec = record(dict(c, **{S2851: first, S100: second}), toks, "*2/*4")
        # A cut-off at the higher of the two fits: the pair's smallest fit is below it, in either order.
        entry = lm.Model(REPO, level=hi).block(rec)["Call"][0]
        assert entry["On_list"] is False, (first, second)
        assert [r["Site"] for r in entry["Fails_at"]] == [S2851 if first == lower else S100]
        # A cut-off at the lower of the two: the pair fits, in either order.
        assert lm.Model(REPO, level=lo).block(rec)["Call"][0]["On_list"] is True, (first, second)


# Two made-up tables for the choice between two table pairs of one diplotype. R1 stands before R2 in the site
# file. In T1 the first pair of `*1/*2` in walk order (`*1`+`*2`) has its worst site at R2 and the second
# (`*1.002`+`*2`) at R1. In T2 it is the other way round.
R1, R2, CS = S2851, S100, "g.42126938C>T"
T1 = {"*1": [], "*1.002": [R1, R2], "*2": [R2]}
T2 = {"*1": [R1, R2], "*1.002": [], "*2": [R2]}


def test_the_best_pair_of_a_diplotype_and_its_ties():
    def weakest(table, c1, c2):
        b = M.block(record(flat(30, {R1: c1, R2: c2}), [], "*1/*2"), star=table)
        assert (b["Fits"], b["Pairs_tested"], b["Pairs_fit"]) == (["*1/*1", "*1/*2", "*2/*2"], 6, 4)
        w = [d for d in b["Described"] if d["Is_call"]][0]["Weakest_site"]
        return w["Site"], w["Raw"], w["Copies"], w["Fit"][w["Copies"]]
    # Mirror counts: the two pairs' worst fits are equal on paper. The first pair in walk order is shown,
    # whichever of the two comes out larger in the last digits.
    assert M.tail(5, 25, 1, 2) != M.tail(25, 5, 1, 2) and lm.tied(M.tail(5, 25, 1, 2), M.tail(25, 5, 1, 2))
    site, raw, copies, fit = weakest(T1, "5,25", "25,5")
    assert (site, raw, copies) == (R2, "25,5", 1) and close(fit, 0.007451843067882385)
    site, raw, copies, fit = weakest(T2, "5,25", "25,5")
    assert (site, raw, copies) == (R1, "5,25", 1) and close(fit, 0.007451843067882386)
    # Not tied: the pair with the higher worst fit is shown, here the second in walk order.
    site, raw, copies, fit = weakest(T1, "4,26", "27,3")
    assert (site, raw, copies) == (R1, "4,26", 1) and close(fit, 0.002505207850369804)


def test_the_failing_pair_of_the_call_and_its_ties():
    def fails(table, c1, c2):
        b = M.block(record(flat(40, {R1: c1, R2: c2}), [], "*1/*2"), star=table)
        assert (b["Fits"], b["Call_on_list"]) == (["*2/*2"], False)
        e = b["Call"][0]
        return [(r["Site"], r["Alt"], r["Ref"], r["Copies"]) for r in e["Fails_at"]], e["Fails_at_caller_sites"]
    # Mirror counts, both pairs fail: tied, so the first pair in walk order is shown.
    assert M.tail(2, 40, 1, 2) != M.tail(40, 2, 1, 2) and lm.tied(M.tail(2, 40, 1, 2), M.tail(40, 2, 1, 2))
    assert fails(T1, "2,40", "40,2") == ([(R2, 40, 2, 1)], [])
    assert fails(T2, "2,40", "40,2") == ([(R1, 2, 40, 1)], [])
    # Not tied: the pair that comes closest (the higher worst fit) is shown, here the second in walk order.
    assert fails(T1, "3,37", "39,1") == ([(R1, 3, 37, 1)], [])
    # A pair that passes the read-pair step goes before one that does not, also when its fit is lower.
    only_first_passes = {"*1": [], "*1.002": [R1, R2, CS], "*2": [R2]}
    assert fails(only_first_passes, "3,37", "39,1") == ([(R2, 39, 1, 1)], [])
    # When no pair passes that step, all are looked at, and the block shows both kinds of failure.
    none_passes = {"*1": [CS], "*1.002": [R1, R2, CS], "*2": [R2]}
    assert fails(none_passes, "3,37", "39,1") == ([(R1, 3, 37, 1)], [{"Site": CS, "Raw": None, "Copies": 1, "Called": 0}])


def test_a_site_without_reads_is_not_called_the_separator():
    over = {S100: "0,0", S1847: "14,13", S2851: "13,15", S4181: "28,0"}
    b = M.block(record(flat(28, over), [], "*4/*65"), star=TINY)
    assert (b["Status"], b["Fits"], b["Sites_no_reads"]) == ("several_fit", ["*2/*4", "*4/*65"], [S100])
    d = b["Described"][0]["Differs_from_call"]
    assert [(r["Site"], r["Alt"], r["Ref"], r["Copies"], r["Copies_call"]) for r in d] == [(S100, 0, 0, [1], [2])]
    assert b["In_words"] == ("2 diplotypes fit. Today's call *4/*65 is on the list. "
                             "The one site where *2/*4 is certain to differ from it is g.42130692G>A, which has no reads.")
    # The same is said in the entry itself, however many fit.
    assert b["Described"][0]["Separation"] == "no_reads_at_listed_sites" and "Separation" not in b["Described"][1]


def test_a_difference_that_depends_on_the_sub_allele_is_not_listed_and_not_denied():
    # `*2` and `*2.002` are two rows of one main allele: one carries A, the other B. So today's call `*2/*3` is
    # (A, B) = (1, 0) or (0, 1), and `*3/*4` is (0, 0): the two differ at A or at B, whichever row the call is.
    # Neither site is listed, because at each the call's set {0, 1} holds the other's 0. Only U is certain.
    A, B, U, D = S2851, S100, S1847, S4181
    table = {"*2": [A, D], "*2.002": [B, D], "*3": [], "*4": [U, D]}

    def other_of(u_count):
        b = M.block(record(flat(30, {A: "5,25", B: "5,25", U: u_count, D: "15,15"}), [], "*2/*3"), star=table)
        assert (b["Fits"], b["Pairs_fit"], b["Call_on_list"]) == (["*2/*3", "*3/*4"], 3, True)
        call, other = b["Described"]
        assert (call["Is_call"], other["Is_call"], other["Diplotype"]) == (True, False, "*3/*4")
        assert [(r["Site"], r["Copies"], r["Copies_call"]) for r in other["Differs_from_call"]] == [(U, [1], [0])]
        return b, other
    # U has no read. A and B have reads. The block says what it knows: the one certain site has no reads.
    # It does not say that the two differ only there.
    b, other = other_of("0,0")
    assert other["Separation"] == "no_reads_at_listed_sites"
    assert b["In_words"] == ("2 diplotypes fit. Today's call *2/*3 is on the list. "
                             "The one site where *3/*4 is certain to differ from it is g.42128945C>T, which has no reads.")
    assert "only" not in b["In_words"].split("list. ")[1].lower()
    # U has reads that fit both counts. Same wording, with the counts.
    b, other = other_of("5,25")
    assert "Separation" not in other
    assert b["In_words"] == ("2 diplotypes fit. Today's call *2/*3 is on the list. "
                             "The one site where *3/*4 is certain to differ from it is g.42128945C>T: 5 alt / 25 ref.")
    # The other way round: today's call is `*3/*4`. `*2/*3` has 0 or 1 copy at A and at B, the call has 0 at
    # both. The sets share the 0, so neither site is listed: a site is listed only when they share no value.
    b = M.block(record(flat(30, {A: "5,25", B: "5,25", U: "5,25", D: "15,15"}), [], "*3/*4"), star=table)
    other = [d for d in b["Described"] if not d["Is_call"]]
    assert [d["Diplotype"] for d in other] == ["*2/*3"]
    assert [(r["Site"], r["Copies"], r["Copies_call"]) for r in other[0]["Differs_from_call"]] == [(U, [0], [1])]


def test_no_reads_means_no_read_at_every_listed_site():
    A, B = S2851, S100
    # One listed site, with reads and no alt read. It is a site with reads: no `Separation`, and the sentence
    # gives the counts.
    b = M.block(record(flat(30, {A: "0,6"}), [], "*1/*2"), star={"*1": [], "*2": [A]})
    assert (b["Fits"], b["Call_on_list"]) == (["*1/*1", "*1/*2"], True)
    other = b["Described"][0]
    assert [(r["Site"], r["Alt"], r["Ref"], r["Copies"], r["Copies_call"]) for r in other["Differs_from_call"]] == [(A, 0, 6, [0], [1])]
    assert "Separation" not in other
    assert b["In_words"] == ("2 diplotypes fit. Today's call *1/*2 is on the list. "
                             "The one site where *1/*1 is certain to differ from it is g.42127941G>A: 0 alt / 6 ref.")
    # Two listed sites, one without reads and one with. Not every listed site is without reads, so there is
    # no `Separation`. And there is not one site to name, so there is no last sentence.
    b = M.block(record(flat(30, {A: "0,0", B: "0,6"}), [], "*1/*2"), star={"*1": [], "*2": [A, B]})
    assert (b["Fits"], b["Call_on_list"]) == (["*1/*1", "*1/*2"], True)
    other = b["Described"][0]
    assert [(r["Site"], r["Alt"] + r["Ref"]) for r in other["Differs_from_call"]] == [(A, 0), (B, 6)]
    assert "Separation" not in other
    assert b["In_words"] == "2 diplotypes fit. Today's call *1/*2 is on the list."


def test_a_call_with_two_options_is_compared_with_both_together():
    # Today's call is `*1/*2;*1/*3`: one copy at A (first option) or one copy at B (second). The call's set of
    # copy counts at a site is the union over its options: {0, 1} at A and at B.
    A, B = S2851, S100
    b = M.block(record(flat(30, {A: "1,3", B: "1,3"}), [], "*1/*2;*1/*3"), star={"*1": [], "*2": [A], "*3": [B]})
    assert b["Fits"] == ["*1/*1", "*1/*2", "*1/*3", "*2/*2", "*2/*3", "*3/*3"] and b["Call_on_list"] is True
    assert b["Pairs_fit"] == 6                            # one table pair per diplotype: no sub-allele is in play
    by_name = {d["Diplotype"]: d for d in b["Described"]}
    assert [d["Diplotype"] for d in b["Described"] if d["Is_call"]] == ["*1/*2", "*1/*3"]
    # `*2/*2` has two copies at A, the call 0 or 1: certain to differ at A, whichever option is the real one.
    for name, site in (("*2/*2", A), ("*3/*3", B)):
        d = by_name[name]
        assert [(r["Site"], r["Copies"], r["Copies_call"]) for r in d["Differs_from_call"]] == [(site, [2], [0, 1])]
        assert "Separation" not in d
    # `*1/*1` differs from the first option at A and from the second at B. So it does differ from the call,
    # but at no one site for certain: nothing is listed, and the entry says `no_single_site`.
    for name in ("*1/*1", "*2/*3"):
        assert by_name[name]["Differs_from_call"] == [] and by_name[name]["Separation"] == "no_single_site"
    assert b["Same_variants"] == []
    assert b["In_words"] == "6 diplotypes fit. Today's call *1/*2;*1/*3 is on the list."


def test_a_masked_site_says_so():
    c, toks = exact(("*2", "*4"))
    rec = record(dict(c, **{SITE: "40,0"}), toks, "*2/*4")
    b = M.block(rec, masked=[(SITE, "strand_bias_all")])
    fails = b["Call"][0]["Fails_at"]
    assert [(r["Site"], r["Masked"]) for r in fails] == [(SITE, "strand_bias_all")]
    assert list(fails[0]) == ["Site", "Raw", "Alt", "Ref", "Of", "Fit", "Called", "Masked", "Copies"]
    assert b["Sites_masked"] == [{"Site": SITE, "By": "strand_bias_all"}]
    plain = M.block(rec)
    assert plain["Call"][0]["Fails_at"][0]["Masked"] is None and plain["Sites_masked"] == []
    assert plain["Status"] == b["Status"] == "none_fits"   # the mark changes no fit: the rule judges raw counts


def test_the_block_has_the_agreed_keys_in_order():
    c, toks = exact(("*1", "*32"))
    b = M.block(record(c, toks, "*1/*32"))
    assert list(b) == ["Status", "Note", "In_words", "Shape", "Cut_off", "Model", "Pairs_tested", "Pairs_fit",
                       "Fit_before_caller_sites", "Fits", "Call_on_list", "Call", "Call_narrowed_by", "Described",
                       "Not_described", "Same_variants", "Caller_sites", "Sites_judged", "Sites_no_reads",
                       "Sites_masked", "No_counts"]
    assert list(b["Same_variants"][0]) == ["Diplotypes", "Printed_by_caller"]
    assert list(M.block(record(c, toks, "*1/*2x2", Total_CN=5))) == ["Status", "Note", "In_words", "Reason"]


if __name__ == "__main__":
    tests = [(n, f) for n, f in sorted(globals().items()) if n.startswith("test_") and callable(f)]
    for name, f in tests:
        f()
        print("ok", name)
    print(len(tests), "tests passed")
