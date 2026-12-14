"""The checker for the `Diplotype_list` block (Task 1 of the build plan docs/superpowers/plans/2026-12-11-diplotype-list.md).

It works the block out a second time with list_model.py (`compare`) and checks the contract I1 to I13
(`invariants`). Run:  python3 -P -B experiments/candidate-set/check_list.py CALL.json [--no-caller-sites]
[--no-scope] [--level X] [--rho X] [--mix X]
Exit 0 only when at least one block was checked, every block agrees with the second program and I1 to I13 hold.
"""
import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import list_model as lm  # noqa: E402

STATUSES = ("no_list", "none_fits", "one_fits", "several_fit")
TOP_KEYS = ["Status", "Note", "In_words", "Shape", "Cut_off", "Model", "Pairs_tested", "Pairs_fit",
            "Fit_before_caller_sites", "Fits", "Call_on_list", "Call", "Call_narrowed_by", "Described",
            "Not_described", "Phenotype_of_listed", "Same_variants", "Caller_sites", "Sites_judged",
            "Sites_no_reads", "Sites_masked", "No_counts"]
NO_LIST_KEYS = ["Status", "Note", "In_words", "Reason"]
MODEL_KEYS = ["Misread", "Spread", "Mixed_in_max"]
CALL_KEYS = ["Diplotype", "In_table", "On_list"]
CALL_FAIL_KEYS = ["Fails_at", "Fails_at_caller_sites"]
CALL_SITE_KEYS = ["Site", "Raw", "Copies", "Called"]
DESCRIBED_KEYS = ["Diplotype", "Is_call", "Activity_score", "Predicted_phenotype", "Weakest_site",
                  "Differs_from_call"]
SAME_KEYS = ["Diplotypes", "Printed_by_caller"]
CALLER_SITE_KEYS = ["Raw", "Called"]
MASKED_KEYS = ["Site", "By"]
SITE_KEYS = ["Site", "Raw", "Alt", "Ref", "Of", "Fit", "Called", "Masked"]
PHENOTYPES = ("n/a", "same_effect", "different_effect", "unknown_effect")
SEPARATIONS = ("same_variants", "no_single_site", "no_reads_at_listed_sites")
# The agreed numbers, for a block checked without the model it was made for.
AGREED = {"level": 0.01 / 159, "EPS": 0.0004, "RHO": 0.023, "MIX": 0.03}


# ---------------------------------------------------------------------------------------------- numbers

def _is_num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def _is_int(x):
    return isinstance(x, int) and not isinstance(x, bool)


def _num_equal(got, want):
    """Relative at every size: 0 equals only 0. A whole number and a decimal number compare by value."""
    return got == want or abs(got - want) <= 1e-9 * abs(want)


# ---------------------------------------------------------------------------------------------- compare

def _kind(x):
    if isinstance(x, bool):
        return "bool"
    if x is None:
        return "null"
    if _is_num(x):
        return "number"
    if isinstance(x, str):
        return "text"
    if isinstance(x, list):
        return "list"
    if isinstance(x, dict):
        return "object"
    return type(x).__name__


def _walk(got, want, path):
    kg, kw = _kind(got), _kind(want)
    if kg != kw:
        return path or "(whole block)"
    if kg == "object":
        for key in list(want) + [k for k in got if k not in want]:
            sub = f"{path}.{key}" if path else key
            if key not in got or key not in want:
                return sub
            found = _walk(got[key], want[key], sub)
            if found is not None:
                return found
        return None
    if kg == "list":
        if len(got) != len(want):
            return path or "(whole block)"
        for i, (g, w) in enumerate(zip(got, want)):
            found = _walk(g, w, f"{path}[{i}]")
            if found is not None:
                return found
        return None
    if kg == "number":
        return None if _num_equal(got, want) else path
    return None if got == want else path


def _without_unchecked(got):
    """`got` without the three keys the second program does not work out."""
    if not isinstance(got, dict):
        return got
    out = {k: v for k, v in got.items() if k != "Phenotype_of_listed"}
    if isinstance(out.get("Described"), list):
        out["Described"] = [{k: v for k, v in d.items() if k not in ("Activity_score", "Predicted_phenotype")}
                            if isinstance(d, dict) else d for d in out["Described"]]
    return out


def compare(got, want):
    """The path of the first field that differs, like `Described[1].Weakest_site.Fit[1]`, or None."""
    return _walk(_without_unchecked(got), want, "")


# ---------------------------------------------------------------------------------------------- invariants

def _keys_of(x, want, what, errs, num):
    """Checks that x is an object with exactly the keys `want`, in that order."""
    if not isinstance(x, dict):
        errs.append(f"{num}: {what} is not an object")
        return False
    if list(x) != want:
        errs.append(f"{num}: {what} has keys {list(x)}, want {want}")
        return False
    return True


def _list_of(x, what, errs, num):
    if not isinstance(x, list):
        errs.append(f"{num}: {what} is not a list")
        return []
    return x


def _site_records(b):
    """Every site record of the block, as (where, kind, record): Weakest_site, Differs_from_call, Fails_at."""
    out = []
    described = b.get("Described")
    for i, d in enumerate(described if isinstance(described, list) else []):
        if not isinstance(d, dict):
            continue
        out.append((f"Described[{i}].Weakest_site", "Weakest_site", d.get("Weakest_site")))
        diff = d.get("Differs_from_call")
        for j, r in enumerate(diff if isinstance(diff, list) else []):
            out.append((f"Described[{i}].Differs_from_call[{j}]", "Differs_from_call", r))
    call = b.get("Call")
    for i, e in enumerate(call if isinstance(call, list) else []):
        fails = e.get("Fails_at") if isinstance(e, dict) else None
        for j, r in enumerate(fails if isinstance(fails, list) else []):
            out.append((f"Call[{i}].Fails_at[{j}]", "Fails_at", r))
    return out


def _fit_at(r):
    """Fit[Copies] of a site record, or None when it cannot be read."""
    if not isinstance(r, dict):
        return None
    fit, k = r.get("Fit"), r.get("Copies")
    if isinstance(fit, list) and _is_int(k) and 0 <= k < len(fit) and _is_num(fit[k]):
        return fit[k]
    return None


def _i1(b, record, model):
    st = b.get("Status")
    if st not in STATUSES:
        return [f"I1: Status {st!r} is not one of {list(STATUSES)}"]
    if st == "no_list":
        errs = []
        r = b.get("Reason")
        if not isinstance(r, list) or not r:
            errs.append("I1: no_list needs a Reason that is a list and not empty")
        if "Fits" in b:
            errs.append("I1: no_list has Fits")
        return errs
    return []


def _i2(b, record, model):
    st, fits = b.get("Status"), b.get("Fits")
    if st == "no_list":
        return []
    if not isinstance(fits, list):
        return ["I2: Fits is not a list"]
    n = len(fits)
    ok = {"none_fits": n == 0, "one_fits": n == 1, "several_fit": n >= 2}.get(st)
    return [] if ok else [f"I2: Status {st!r} with {n} in Fits"]


def _i3(b, record, model):
    fits = b.get("Fits")
    if b.get("Status") == "no_list":
        return []
    if not isinstance(fits, list) or not all(isinstance(n, str) for n in fits):
        return ["I3: Fits is not a list of text"]
    keys = [lm.order_key(lm.genotype_key(n)) for n in fits]
    errs = []
    if len(set(fits)) != len(fits):
        errs.append("I3: Fits has a repeat")
    if any(not (keys[i] < keys[i + 1]) for i in range(len(keys) - 1)):
        errs.append("I3: Fits is not in star-number order")
    return errs


def _i4(b, record, model):
    if b.get("Status") == "no_list":
        return []
    fits, pf, pt, fb = b.get("Fits"), b.get("Pairs_fit"), b.get("Pairs_tested"), b.get("Fit_before_caller_sites")
    if not isinstance(fits, list) or not all(_is_int(x) for x in (pf, pt, fb)):
        return ["I4: Fits, Pairs_fit, Pairs_tested or Fit_before_caller_sites has the wrong kind"]
    errs = []
    if not (len(fits) <= pf <= pt):
        errs.append(f"I4: len(Fits)={len(fits)}, Pairs_fit={pf}, Pairs_tested={pt}: not len(Fits) <= Pairs_fit <= Pairs_tested")
    if not len(fits) <= fb:
        errs.append(f"I4: len(Fits)={len(fits)} is above Fit_before_caller_sites={fb}")
    return errs


def _i5(b, record, model):
    if b.get("Status") == "no_list":
        return []
    call, on = b.get("Call"), b.get("Call_on_list")
    if not isinstance(call, list) or not all(isinstance(e, dict) for e in call) or not isinstance(on, bool):
        return ["I5: Call is not a list of objects or Call_on_list is not true/false"]
    want = bool(call) and all(e.get("On_list") is True for e in call)
    return [] if on == want else [f"I5: Call_on_list is {on}, want {want}"]


def _i6(b, record, model):
    if b.get("Status") == "no_list":
        return []
    fits, desc, nd, call = b.get("Fits"), b.get("Described"), b.get("Not_described"), b.get("Call")
    if not isinstance(fits, list) or not isinstance(desc, list) or not _is_int(nd) or not isinstance(call, list):
        return ["I6: Fits, Described, Not_described or Call has the wrong kind"]
    errs = []
    names = []
    for i, d in enumerate(desc):
        name = d.get("Diplotype") if isinstance(d, dict) else None
        names.append(name)
        if name not in fits:
            errs.append(f"I6: Described[{i}] {name!r} is not in Fits")
    if nd != len(fits) - len(desc):
        errs.append(f"I6: Not_described is {nd}, want {len(fits) - len(desc)}")
    described_keys = {lm.genotype_key(n) for n in names if isinstance(n, str)}
    for i, e in enumerate(call):
        if isinstance(e, dict) and e.get("On_list") is True:
            d = e.get("Diplotype")
            if not isinstance(d, str) or lm.genotype_key(d) not in described_keys:
                errs.append(f"I6: the on-list call option Call[{i}] {d!r} is not described")
    return errs


def _i7(b, record, model):
    if b.get("Status") == "no_list":
        return []
    cut = b.get("Cut_off")
    if not _is_num(cut):
        return ["I7: Cut_off is not a number"]
    errs = []
    for where, kind, r in _site_records(b):
        if kind == "Differs_from_call":
            continue
        fit = _fit_at(r)
        if fit is None:
            errs.append(f"I7: {where} has no readable Fit[Copies]")
        elif kind == "Weakest_site" and not fit >= cut:
            errs.append(f"I7: {where} has Fit[Copies]={fit}, below Cut_off")
        elif kind == "Fails_at" and not fit < cut:
            errs.append(f"I7: {where} has Fit[Copies]={fit}, not below Cut_off")
    return errs


def _i8(b, record, model):
    errs = []
    if b.get("Note") != lm.NOTE:
        errs.append("I8: Note is not the agreed text")
    if b.get("Status") == "no_list":
        return errs
    level = model.level if model is not None else AGREED["level"]
    eps, rho, mix = ((model.page.EPS, model.page.RHO, model.page.MIX) if model is not None
                     else (AGREED["EPS"], AGREED["RHO"], AGREED["MIX"]))
    cut = b.get("Cut_off")
    if not _is_num(cut) or not _num_equal(cut, level):
        errs.append(f"I8: Cut_off is {cut!r}, want {level}")
    m = b.get("Model")
    want = {"Misread": eps, "Spread": rho, "Mixed_in_max": mix}
    if not isinstance(m, dict) or set(m) != set(want) or not all(_is_num(m[k]) and _num_equal(m[k], want[k]) for k in want):
        errs.append(f"I8: Model is {m!r}, want {want}")
    return errs


def _i9(b, record, model):
    errs = []
    if b.get("Status") == "no_list":
        _keys_of(b, NO_LIST_KEYS, "the block", errs, "I9")
        return errs
    _keys_of(b, TOP_KEYS, "the block", errs, "I9")
    _keys_of(b.get("Model"), MODEL_KEYS, "Model", errs, "I9")
    for i, e in enumerate(_list_of(b.get("Call"), "Call", errs, "I9")):
        if not isinstance(e, dict):
            errs.append(f"I9: Call[{i}] is not an object")
            continue
        fails = e.get("In_table") is True and e.get("On_list") is False
        _keys_of(e, CALL_KEYS + (CALL_FAIL_KEYS if fails else []), f"Call[{i}]", errs, "I9")
        if "Fails_at_caller_sites" in e:
            for j, r in enumerate(_list_of(e["Fails_at_caller_sites"], f"Call[{i}].Fails_at_caller_sites", errs, "I9")):
                _keys_of(r, CALL_SITE_KEYS, f"Call[{i}].Fails_at_caller_sites[{j}]", errs, "I9")
        if "Fails_at" in e:
            _list_of(e["Fails_at"], f"Call[{i}].Fails_at", errs, "I9")
    for i, d in enumerate(_list_of(b.get("Described"), "Described", errs, "I9")):
        if not isinstance(d, dict):
            errs.append(f"I9: Described[{i}] is not an object")
            continue
        _keys_of(d, DESCRIBED_KEYS + (["Separation"] if "Separation" in d else []), f"Described[{i}]", errs, "I9")
        for k in ("Activity_score", "Predicted_phenotype"):
            if not isinstance(d.get(k), str):
                errs.append(f"I9: Described[{i}].{k} is not text")
    for i, g in enumerate(_list_of(b.get("Same_variants"), "Same_variants", errs, "I9")):
        _keys_of(g, SAME_KEYS, f"Same_variants[{i}]", errs, "I9")
    cs = b.get("Caller_sites")
    if _keys_of(cs, list(lm.CALLER_SITES), "Caller_sites", errs, "I9"):
        for t in lm.CALLER_SITES:
            _keys_of(cs[t], CALLER_SITE_KEYS, f"Caller_sites.{t}", errs, "I9")
    for i, m in enumerate(_list_of(b.get("Sites_masked"), "Sites_masked", errs, "I9")):
        _keys_of(m, MASKED_KEYS, f"Sites_masked[{i}]", errs, "I9")
    for where, kind, r in _site_records(b):
        extra = {"Weakest_site": ["Copies"], "Fails_at": ["Copies"],
                 "Differs_from_call": ["Copies", "Copies_call"]}[kind]
        _keys_of(r, SITE_KEYS + extra, where, errs, "I9")
    pl, fits = b.get("Phenotype_of_listed"), b.get("Fits")
    if pl not in PHENOTYPES:
        errs.append(f"I9: Phenotype_of_listed {pl!r} is not one of {list(PHENOTYPES)}")
    elif isinstance(fits, list) and (pl == "n/a") != (len(fits) < 2):
        errs.append(f"I9: Phenotype_of_listed is {pl!r} with {len(fits)} in Fits")
    return errs


def _i10(b, record, model):
    if b.get("Status") == "no_list":
        return []
    desc, call = b.get("Described"), b.get("Call")
    if not isinstance(desc, list) or not isinstance(call, list) or not all(isinstance(d, dict) for d in desc):
        return ["I10: Described or Call has the wrong kind"]
    on_keys = {lm.genotype_key(e["Diplotype"]) for e in call
               if isinstance(e, dict) and e.get("On_list") is True and isinstance(e.get("Diplotype"), str)}
    errs = []
    for i, d in enumerate(desc):
        name = d.get("Diplotype")
        is_call = isinstance(name, str) and lm.genotype_key(name) in on_keys
        if d.get("Is_call") is not is_call:
            errs.append(f"I10: Described[{i}].Is_call is {d.get('Is_call')!r}, want {is_call}")
        diff = d.get("Differs_from_call")
        if not on_keys:
            if diff is not None:
                errs.append(f"I10: Described[{i}].Differs_from_call is not null although no option of the call is on the list")
        elif diff is None:
            errs.append(f"I10: Described[{i}].Differs_from_call is null although an option of the call is on the list")
        sep = d.get("Separation", None)
        if is_call or diff is None:
            want = None
        elif not isinstance(diff, list):
            errs.append(f"I10: Described[{i}].Differs_from_call is not a list")
            continue
        elif not diff:
            want = ("same_variants", "no_single_site")
        elif all(isinstance(r, dict) and _is_int(r.get("Alt")) and _is_int(r.get("Ref")) and r["Alt"] + r["Ref"] == 0
                 for r in diff):
            want = ("no_reads_at_listed_sites",)
        else:
            want = None
        if want is None:
            if "Separation" in d:
                errs.append(f"I10: Described[{i}] has Separation {sep!r} where none may stand")
        elif sep not in want:
            errs.append(f"I10: Described[{i}].Separation is {sep!r}, want one of {list(want)}")
    return errs


def _i11(b, record, model):
    if b.get("Status") == "no_list":
        return []
    same, fits = b.get("Same_variants"), b.get("Fits")
    if not isinstance(same, list) or not isinstance(fits, list):
        return ["I11: Same_variants or Fits has the wrong kind"]
    errs = []
    for i, g in enumerate(same):
        dips = g.get("Diplotypes") if isinstance(g, dict) else None
        printed = g.get("Printed_by_caller") if isinstance(g, dict) else None
        if not isinstance(dips, list) or not isinstance(printed, list):
            errs.append(f"I11: Same_variants[{i}] has the wrong kind")
            continue
        for n in dips:
            if n not in fits:
                errs.append(f"I11: Same_variants[{i}] holds {n!r}, which is not in Fits")
        for n in printed:
            if n not in dips:
                errs.append(f"I11: Same_variants[{i}].Printed_by_caller holds {n!r}, which is not in the group")
    return errs


def _i12(b, record, model):
    if record is None or b.get("Status") == "no_list":
        return []
    cs = b.get("Caller_sites")
    if not isinstance(cs, dict):
        return ["I12: Caller_sites is not an object"]
    called = record.get("Variants_called") if isinstance(record, dict) else None
    called = called if isinstance(called, list) else []
    errs = []
    for t in lm.CALLER_SITES:
        entry = cs.get(t)
        got = entry.get("Called") if isinstance(entry, dict) else None
        if not _is_int(got) or got != called.count(t):
            errs.append(f"I12: Caller_sites.{t}.Called is {got!r}, the record's Variants_called holds it {called.count(t)} times")
    return errs


def _i13(b, record, model):
    if b.get("Status") == "no_list":
        return []
    masked = b.get("Sites_masked")
    if not isinstance(masked, list):
        return ["I13: Sites_masked is not a list"]
    targets = [n for n, homo in (model.panel if model is not None else _default_panel()) if not homo]
    errs = []
    by = {}
    seen = []
    for i, m in enumerate(masked):
        site, test = (m.get("Site"), m.get("By")) if isinstance(m, dict) else (None, None)
        if not isinstance(site, str) or not isinstance(test, str):
            errs.append(f"I13: Sites_masked[{i}] has the wrong kind")
            continue
        if site not in targets:
            errs.append(f"I13: Sites_masked[{i}] {site!r} is not a target site of the panel")
        if site in by:
            errs.append(f"I13: Sites_masked holds {site!r} more than once")
        by.setdefault(site, test)
        seen.append(site)
        if test not in lm.MASKS:
            errs.append(f"I13: Sites_masked[{i}].By {test!r} is not one of {list(lm.MASKS)}")
        elif test == "noisy_var_strand_filter" and site not in lm.NOISY_SITES:
            errs.append(f"I13: {site!r} is marked noisy_var_strand_filter but is not one of the caller's noisy sites")
        elif test == "strand_bias_all" and site in lm.NOISY_SITES:
            errs.append(f"I13: {site!r} is marked strand_bias_all but is one of the caller's noisy sites")
        if record is not None:
            raw = record.get("Variant_raw_count") if isinstance(record, dict) else None
            c = lm.parse_count(raw.get(site)) if isinstance(raw, dict) else None
            if c is None:
                errs.append(f"I13: the record's raw count at masked site {site!r} cannot be read")
            elif c[0] < 1:
                errs.append(f"I13: masked site {site!r} has no alt read in the record ({raw.get(site)!r})")
    order = [targets.index(s) for s in seen if s in targets]
    if order != sorted(order):
        errs.append("I13: Sites_masked is not in file order")
    for where, kind, r in _site_records(b):
        if isinstance(r, dict) and "Masked" in r:
            want = by.get(r.get("Site"))
            if r["Masked"] != want:
                errs.append(f"I13: {where}.Masked is {r['Masked']!r}, want {want!r}")
    return errs


_PANEL = []


def _default_panel():
    """The panel in file order, for a block checked without a model (the model reads the same two files)."""
    if not _PANEL:
        _PANEL.extend(lm.Model(REPO).panel)
    return _PANEL


CHECKS = (("I1", _i1), ("I2", _i2), ("I3", _i3), ("I4", _i4), ("I5", _i5), ("I6", _i6), ("I7", _i7),
          ("I8", _i8), ("I9", _i9), ("I10", _i10), ("I11", _i11), ("I12", _i12), ("I13", _i13))


def invariants(block, record=None, model=None):
    """The failed invariants of one block, each a text that starts with its number. Empty when all hold.
    I12 and the raw-count part of I13 need the record. `model` is the Model the block was made for; None
    means the agreed numbers. It always returns its list."""
    if not isinstance(block, dict):
        return ["I1: the block is not an object"]
    errs = []
    for num, check in CHECKS:
        try:
            errs.extend(check(block, record, model))
        except Exception as exc:  # a value of a kind nobody planned for: a failed invariant, never a crash
            errs.append(f"{num}: could not be checked ({type(exc).__name__}: {exc})")
    return errs


# ---------------------------------------------------------------------------------------------- program

def _marks(got):
    """The (Site, By) pairs of got["Sites_masked"], or () unless every entry holds exactly those two keys as text."""
    masked = got.get("Sites_masked") if isinstance(got, dict) else None
    if not isinstance(masked, list):
        return ()
    out = []
    for m in masked:
        if not (isinstance(m, dict) and set(m) == {"Site", "By"} and isinstance(m["Site"], str)
                and isinstance(m["By"], str)):
            return ()
        out.append((m["Site"], m["By"]))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description="Check the Diplotype_list block of a caller JSON.")
    ap.add_argument("call_json")
    ap.add_argument("--no-caller-sites", action="store_true")
    ap.add_argument("--no-scope", action="store_true")
    ap.add_argument("--level", type=float)
    ap.add_argument("--rho", type=float)
    ap.add_argument("--mix", type=float)
    args = ap.parse_args(argv)
    with open(args.call_json) as f:
        data = json.load(f)
    if isinstance(data, dict) and "Total_CN" in data:
        data = {"sample": data}
    model = lm.Model(REPO, None, args.rho, args.mix, args.level)
    failed, checked = False, 0
    for sample, record in (data.items() if isinstance(data, dict) else []):
        if not isinstance(record, dict) or "Diplotype_list" not in record:
            print(f"{sample}\t-\tNO BLOCK")
            failed = True
            continue
        got = record["Diplotype_list"]
        checked += 1
        status = got.get("Status") if isinstance(got, dict) else None
        status = status if isinstance(status, str) else "-"
        try:
            want = model.block(record, use_scope=not args.no_scope, caller_sites=not args.no_caller_sites,
                               masked=_marks(got))
            diff = compare(got, want)
            line = "agree" if diff is None else f"DIFFERS: {diff}"
        except Exception as exc:  # the second program could not work this record out: say so, do not hide it
            line = f"DIFFERS: (the second program failed: {type(exc).__name__}: {exc})"
        print(f"{sample}\t{status}\t{line}")
        failed = failed or line != "agree"
        for text in invariants(got, record, model):
            print(f"{sample}\tINVARIANT\t{text}")
            failed = True
    if checked == 0:
        failed = True
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
