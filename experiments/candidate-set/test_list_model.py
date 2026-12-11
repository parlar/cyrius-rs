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
    return abs(got - want) <= 1e-12 + 1e-9 * want


def test_table_sizes():
    assert len(M.panel) == 159 and sum(1 for p in M.panel if p[1]) == 19
    assert len(M.star) == 213 and sum(1 for t in M.star.values() if "exon9gc" in t) == 6
    assert M.level == 0.01 / 159 == 6.289308176100629e-05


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
    assert close(w["Fit"][1], 0.007938417663664321) and close(call["Weakest_site"]["Fit"][2], 0.059974315540111046)
    d = other["Differs_from_call"]
    assert len(d) == 1 and (d[0]["Site"], d[0]["Copies"], d[0]["Copies_call"]) == (S100, [1], [2])
    assert call["Differs_from_call"] == []
    assert b["In_words"] == ("2 diplotypes fit. Today's call *4/*65 is on the list. "
                             "Only g.42130692G>A separates *2/*4 from it: 22 alt / 4 ref.")


def test_none_fits_shows_where_the_call_fails_and_suggests_nothing():
    over = {S100: "0,30", S1847: "15,15", S2851: "0,30", S4181: "0,30"}
    b = M.block(record(flat(30, over), [], "*1/*4"), star=TINY)
    assert b["Status"] == "none_fits" and b["Call_on_list"] is False and "Closest" not in b
    entry = b["Call"][0]
    assert (entry["In_table"], entry["On_list"]) == (True, False)
    assert [(r["Site"], r["Alt"], r["Ref"], r["Copies"]) for r in entry["Fails_at"]] == [(S4181, 0, 30, 1), (S100, 0, 30, 1)]
    assert b["In_words"] == "Today's call *1/*4 is not on the list. No diplotype in the table fits the read counts."
    assert b["Note"] == lm.NOTE == ("exploratory; reads lost in mapping are not in the model; this is not a PASS; "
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


def test_same_variants_split_differently():
    c, toks = exact(("*1", "*32"))
    b = M.block(record(c, toks, "*1/*32"))
    assert (len(b["Fits"]), b["Fit_before_caller_sites"], b["Not_described"], len(b["Described"])) == (14, 51, 4, 10)
    assert b["Fits"][:3] == ["*1/*32", "*27/*41", "*27/*138"] and b["Fits"][-1] == "*119/*162"
    assert b["Same_variants"] == [{"Diplotypes": ["*1/*32", "*27/*41", "*119/*162"],
                                   "Printed_by_caller": ["*1/*32"], "Chosen_by": "not_recorded"}]
    by_name = {d["Diplotype"]: d for d in b["Described"]}
    assert by_name["*27/*41"]["Differs_from_call"] == [] and by_name["*27/*41"]["Separation"] == "same_variants"
    assert [r["Site"] for r in by_name["*27/*138"]["Differs_from_call"]] == ["g.42126647C>T"]
    for extra, want in (({"Resolved_by": "fragment_phase"}, "read_backed_phasing"), ({"Resolved_by": "resolver"}, "resolver"),
                        ({"Call_info": "pick_common_allele"}, "rare_allele_rule")):
        assert M.block(record(c, toks, "*1/*32", **extra))["Same_variants"][0]["Chosen_by"] == want
    both = M.block(record(c, toks, "*1/*32;*27/*41"))
    assert both["Call_on_list"] is True and both["Same_variants"][0]["Printed_by_caller"] == ["*1/*32", "*27/*41"]


def test_scope_and_unreadable_counts():
    c, toks = exact(("*1", "*2"))
    assert M.block(record(c, toks, "*1/*2x2", Total_CN=5, CNV_group="cn3"))["Reason"] == ["total_cn", "cnv_group"]
    assert M.block(record(c, toks + ["exon9gc"], "*1/*4.013"))["Reason"] == ["exon9gc_called"]
    none = record(None, None, None, Total_CN=None, CNV_group=None, Spacer_CN=None, CNV_consensus=None, Exon9_CN=None)
    assert M.block(none)["Reason"] == ["total_cn", "cnv_group", "spacer_cn", "consensus_missing", "genotype",
                                       "variants_called_missing", "no_counts"]
    b = M.block(record(dict(c, **{SITE: "many"}), toks, "*1/*2"))
    assert (b["Status"], b["Reason"], b["In_words"]) == ("no_list", [f"counts_unreadable: {SITE}"],
                                                         f"No list: counts_unreadable: {SITE}.")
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
    assert once["In_words"] == "Today's call *27/*27 is not on the list. 11 diplotypes fit."


def test_a_call_partly_on_the_list():
    c, toks = exact(("*2", "*4"))
    b = M.block(record(c, toks, "*2/*4;*1/*1"))
    assert b["Call_on_list"] is False and b["Same_variants"] == []
    assert [(e["Diplotype"], e["In_table"], e["On_list"]) for e in b["Call"]] == [("*2/*4", True, True), ("*1/*1", True, False)]
    assert b["In_words"] == "Today's call *2/*4;*1/*1 is only partly on the list. 8 diplotypes fit."
    assert (b["Described"][0]["Diplotype"], b["Described"][0]["Is_call"], b["Described"][0]["Differs_from_call"]) == ("*2/*4", True, [])
    assert [r["Site"] for r in b["Described"][1]["Differs_from_call"]] == ["g.42129910C>G"]
    assert len(b["Call"][1]["Fails_at"]) == 7 and b["Call"][1]["Fails_at_caller_sites"] == []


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


if __name__ == "__main__":
    tests = [(n, f) for n, f in sorted(globals().items()) if n.startswith("test_") and callable(f)]
    for name, f in tests:
        f()
        print("ok", name)
    print(len(tests), "tests passed")
