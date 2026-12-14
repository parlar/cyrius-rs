"""The controls K1 to K10 of the diplotype list (plan docs/superpowers/plans/2026-12-11-diplotype-list.md, Task 7).

A check that never fails proves nothing. Each control has a good arm that must pass and an arm broken on purpose
that must fail in the way the plan names. All counts are made up; no real sample is read.

    python3 -P -B experiments/candidate-set/controls.py > experiments/candidate-set/controls.txt

It writes made-up records as JSON files into a fresh folder (tempfile.mkdtemp, removed at the end), runs the
example program (cyrius-rs/target/release/examples/diplotype_list_counts), the checker (check_list.py) and the
comparison of runs (compare_runs.py) on them, and prints one line per arm:
`K<n> <arm>: <what was seen> -> ok|FAILED`. Every block the example prints is also worked out a second time
(check_list.compare against list_model.Model with the same changed number and switches) and checked against
I1 to I13 (check_list.invariants); a block that differs or fails an invariant is FAILED. A traceback from any
program the controls run is FAILED, whatever its exit code. Exit 1 if any line says FAILED.
"""
import copy
import json
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)     # -P keeps the script's folder off the path; these are siblings

import check_list as cl                              # noqa: E402
import list_model as lm                              # noqa: E402
from test_list_model import exact, flat, record      # noqa: E402,F401  (flat: the helper set of the plan)

EXAMPLE = os.path.join(REPO, "cyrius-rs", "target", "release", "examples", "diplotype_list_counts")
CHECKER = os.path.join(HERE, "check_list.py")
COMPARE = os.path.join(HERE, "compare_runs.py")
SITE = "g.42128071C>G"
V27 = "g.42126938C>T"                                # the read-pair site `*27` carries
TASK4_FITS = ["*2/*4", "*4/*11", "*4/*31", "*4/*55", "*4/*85", "*4/*98", "*4/*125", "*4/*128"]
K9_GROUP = ["*1/*32", "*27/*41", "*119/*162"]
WITH_CALLER = "together with the caller's own counts"

WORK = None                                          # the fresh folder of this run
_files = [0]


class Failed(Exception):
    """The arm did not behave as the plan says."""


def _new_path(name):
    _files[0] += 1
    return os.path.join(WORK, f"{_files[0]:03d}_{name}")


def _run(cmd):
    """Runs a program. A traceback (or a Rust panic) is a failure whatever the exit code."""
    r = subprocess.run(cmd, capture_output=True, text=True)
    if "Traceback" in r.stderr or "Traceback" in r.stdout or "panicked" in r.stderr:
        prog = os.path.basename(cmd[0] if cmd[0] == EXAMPLE else cmd[3])
        last = r.stderr.strip().splitlines()[-1] if r.stderr.strip() else "(on stdout)"
        raise Failed(f"{prog} gave a traceback or a panic (exit {r.returncode}): {last}")
    return r


# ---------------------------------------------------------------------------------------------- the example

def _model_of(opts):
    """The second program's model and switches for the example's options."""
    kw, use_scope, caller_sites = {}, True, True
    i = 0
    while i < len(opts):
        o = opts[i]
        if o in ("--level", "--rho", "--mix"):
            kw[o[2:]] = float(opts[i + 1])
            i += 1
        elif o == "--no-scope":
            use_scope = False
        elif o == "--no-caller-sites":
            caller_sites = False
        else:
            raise ValueError(f"unknown option {o}")
        i += 1
    return lm.Model(REPO, None, kw.get("rho"), kw.get("mix"), kw.get("level")), use_scope, caller_sites


_checked = {}                                        # (record text, options) -> block, each checked once


def rust(rec, *opts):
    """The block the example program prints for one made-up record, after the second program agreed with it
    and I1 to I13 held. A copy is returned, so an arm may change it."""
    key = (json.dumps(rec, separators=(",", ":")), opts)
    if key not in _checked:
        _checked[key] = _rust(rec, *opts)
    return copy.deepcopy(_checked[key])


def _rust(rec, *opts):
    path = _new_path("call.json")
    with open(path, "w") as fh:
        json.dump({"s": rec}, fh, separators=(",", ":"))
    r = _run([EXAMPLE, path, *opts])
    if r.returncode != 0:
        raise Failed(f"the example exited {r.returncode}: {r.stderr.strip()}")
    out = json.loads(r.stdout)
    if list(out) != ["s"]:
        raise Failed(f"the example printed the samples {list(out)}")
    block = out["s"]
    model, use_scope, caller_sites = _model_of(opts)
    want = model.block(rec, use_scope=use_scope, caller_sites=caller_sites, masked=cl._marks(block))
    diff = cl.compare(block, want)
    if diff is not None:
        raise Failed(f"the block differs from the second program at {diff}")
    errs = cl.invariants(block, rec, model)
    if errs:
        raise Failed(f"the block fails an invariant: {errs[0]}")
    return block


def _fails_at(b, i=0):
    return [r["Site"] for r in b["Call"][i].get("Fails_at", [])]


def _names(b):
    return b.get("Fits", [])


def _holds(name, allele):
    return allele in lm.genotype_key(name)


def _seen(b):
    """A short text of a block's status and list."""
    if b["Status"] == "no_list":
        return f"no_list, reasons {b['Reason']}"
    return f"{b['Status']}, {len(b['Fits'])} names, Call_on_list {str(b['Call_on_list']).lower()}"


# ---------------------------------------------------------------------------------------------- records

def k1_record():
    c, toks = exact(("*2", "*4"))
    if c[SITE] != "0,40":
        raise Failed(f"the fixture needs {SITE} at 0,40, it is {c[SITE]}")
    return record(c, toks, "*2/*4")


def with_site(count):
    rec = k1_record()
    rec["Variant_raw_count"] = dict(rec["Variant_raw_count"], **{SITE: count})
    return rec


def swapped(rec):
    """The same counts with alt and ref swapped at every entry."""
    out = copy.deepcopy(rec)
    counts = {}
    for name, text in rec["Variant_raw_count"].items():
        c = lm.parse_count(text)
        if c is None or "(" in text:
            raise Failed(f"cannot swap the count {text!r} of {name}")
        counts[name] = f"{c[1]},{c[0]}"
    out["Variant_raw_count"] = counts
    return out


# ---------------------------------------------------------------------------------------------- K1 to K3, K6, K7

def k1_good():
    b = rust(k1_record())
    seen = f"{_seen(b)}, names = Task 4's 8: {b.get('Fits') == TASK4_FITS}"
    return seen, b["Status"] == "several_fit" and b["Fits"] == TASK4_FITS and b["Call_on_list"] is True


def k1_broken():
    b = rust(swapped(k1_record()))
    return f"alt and ref swapped at every entry: {_seen(b)}", b["Status"] == "none_fits"


def _cut_good(count):
    b = rust(with_site(count))
    fa = _fails_at(b) if b.get("Call") else None
    return f"{SITE} = {count}: {_seen(b)}, call Fails_at {fa}", b["Status"] == "none_fits" and fa == [SITE]


def k2_good():
    return _cut_good("40,0")


def k2_broken():
    b = rust(with_site("40,0"), "--level", "0")
    return f"{SITE} = 40,0 with --level 0: {_seen(b)}", b["Call_on_list"] is True


def k3_good():
    return _cut_good("14,26")


def k3_broken():
    b = rust(with_site("14,26"), "--rho", "0.03")
    return f"{SITE} = 14,26 with --rho 0.03: {_seen(b)}", b["Call_on_list"] is True


def k6_good():
    b = rust(with_site("21,79"))
    return f"{SITE} = 21,79: {_seen(b)}", b["Call_on_list"] is True


def k6_broken():
    b = rust(with_site("21,79"), "--mix", "0")
    return f"{SITE} = 21,79 with --mix 0: {_seen(b)}", b["Call_on_list"] is False


def k7_record():
    return dict(k1_record(), Total_CN=5, CNV_group="cn3")


def k7_good():
    b = rust(k7_record())
    return (f"Total_CN 5, CNV_group cn3: {_seen(b)}",
            b["Status"] == "no_list" and b["Reason"] == ["total_cn", "cnv_group"])


def k7_broken():
    b = rust(k7_record(), "--no-scope")
    return f"the same with --no-scope: {_seen(b)}", b["Status"] != "no_list"


# ---------------------------------------------------------------------------------------------- K4

def _check(rec):
    """check_list.py on one record: (exit code, stdout lines, stderr)."""
    path = _new_path("checked.json")
    with open(path, "w") as fh:
        json.dump({"s": rec}, fh, separators=(",", ":"))
    r = _run([sys.executable, "-P", "-B", CHECKER, path])
    return r.returncode, r.stdout.splitlines(), r.stderr


def k4_good():
    rec = k1_record()
    rec["Diplotype_list"] = rust(rec)
    code, lines, err = _check(rec)
    return (f"exit {code}, stdout {lines}, stderr {'empty' if not err else 'NOT empty'}",
            code == 0 and lines == ["s\tseveral_fit\tagree"] and err == "")


def _k4_broken(name, change, want):
    """One broken input. `want(line)` says whether a stdout line is the one the plan names."""
    def arm():
        rec = k1_record()
        rec["Diplotype_list"] = rust(rec)
        note = change(rec)
        code, lines, err = _check(rec)
        hit = [ln for ln in lines if want(ln)]
        seen = (f"{name}{note}: exit {code}, stderr {'empty' if not err else 'NOT empty'}, "
                f"named line {hit[0]!r}" if hit else f"{name}{note}: exit {code}, NO named line in {lines}")
        return seen, code == 1 and err == "" and bool(hit)
    return arm


def _drop_last(rec):
    rec["Diplotype_list"]["Fits"].pop()
    return ""


def _scale_weakest(rec):
    w = rec["Diplotype_list"]["Described"][0]["Weakest_site"]
    w["Fit"][w["Copies"]] *= 0.999
    return f" (Copies {w['Copies']})"


def _zero_tiny(rec):
    b = rec["Diplotype_list"]
    w = b["Described"][0]["Weakest_site"]
    v = w["Fit"][0]
    if not (0 < v < b["Cut_off"] and f"{v:.1e}" == "2.2e-23"):
        raise Failed(f"Described[0].Weakest_site.Fit[0] is {v!r}, not the tiny fit 2.2e-23 the plan names")
    w["Fit"][0] = 0.0
    return f" (was {v:.3g})"


def _add_frequency(rec):
    rec["Diplotype_list"]["Frequency"] = 0.5
    return ""


def _raise_called(rec):
    rec["Diplotype_list"]["Caller_sites"][V27]["Called"] += 1
    return ""


def _mask_weakest(rec):
    b = rec["Diplotype_list"]
    if b["Sites_masked"] != []:
        raise Failed("Sites_masked is not empty to start with")
    b["Described"][0]["Weakest_site"]["Masked"] = "strand_bias_all"
    return ""


def _no_block(rec):
    del rec["Diplotype_list"]
    return ""


K4_BROKEN = [
    ("last name dropped from Fits", _drop_last, lambda ln: ln.endswith("\tDIFFERS: Fits")),
    ("Described[0].Weakest_site Fit[Copies] times 0.999", _scale_weakest,
     lambda ln: "\tDIFFERS: Described[0].Weakest_site.Fit[" in ln),
    ("Described[0].Weakest_site Fit[0] set to 0", _zero_tiny,
     lambda ln: "\tDIFFERS: Described[0].Weakest_site.Fit[" in ln),
    ("a key Frequency added", _add_frequency, lambda ln: ln.startswith("s\tINVARIANT\tI9")),
    (f"Caller_sites {V27} Called raised by 1", _raise_called, lambda ln: ln.startswith("s\tINVARIANT\tI12")),
    ("Described[0].Weakest_site Masked set with Sites_masked empty", _mask_weakest,
     lambda ln: ln.startswith("s\tINVARIANT\tI13")),
    ("the record without its Diplotype_list key", _no_block, lambda ln: ln == "s\t-\tNO BLOCK"),
]


# ---------------------------------------------------------------------------------------------- K5

TSV = b"made-up text of a TSV line\n"


def _dumps(doc):
    return json.dumps(doc, separators=(",", ":"))


def _folder(name, text, tsv=TSV):
    d = _new_path(name)
    os.makedirs(d)
    with open(os.path.join(d, "s.json"), "w") as fh:
        fh.write(text)
    with open(os.path.join(d, "s.tsv"), "wb") as fh:
        fh.write(tsv)
    return d


def k5_records():
    rec = k1_record()
    block = rust(rec)
    plain = dict(rec)
    plain.update({"Flags": {"het_check": False, "diplotype_list": False}, "Filter": "PASS", "Tool_commit": "new",
                  "No_call": None, "Repair": None, "CN_evidence": None, "Structure_vote": None})
    flagged = {}
    for k, v in plain.items():
        if k == "No_call":
            flagged["Diplotype_list"] = block
        flagged[k] = v
    flagged["Flags"] = {"het_check": False, "diplotype_list": True}
    old = dict(plain, Flags={"het_check": False}, Tool_commit="old")
    return plain, flagged, old


def _compare(mode, a, b):
    r = _run([sys.executable, "-P", "-B", COMPARE, mode, a, b])
    lines = r.stdout.splitlines()
    return r.returncode, [ln for ln in lines if ln.startswith("DIFFERS")], lines[-1] if lines else "", r.stderr


def _one_byte(text, old, new):
    """`text` with `old` replaced once by `new`; checks that exactly one byte changed."""
    if text.count(old) != 1 or len(old) != len(new):
        raise Failed(f"cannot change one byte: {old!r} is in the text {text.count(old)} times")
    out = text.replace(old, new, 1)
    a, b = text.encode(), out.encode()
    if len(a) != len(b) or sum(x != y for x, y in zip(a, b)) != 1:
        raise Failed("the change is not one byte")
    return out


def _bytes_only(base_text, text):
    """A broken arm that changes bytes only must leave the parsed values equal."""
    if text == base_text or json.loads(text) != json.loads(base_text):
        raise Failed("the change is not bytes only: the parsed values differ, or the text is the same")
    return text


def _swap_first_counts(rec):
    out = copy.deepcopy(rec)
    items = list(rec["Variant_raw_count"].items())
    out["Variant_raw_count"] = dict([items[1], items[0]] + items[2:])
    return out


def _swap_first_keys(rec):
    items = list(rec.items())
    return dict([items[1], items[0]] + items[2:])


def _k5_good(mode):
    def arm():
        plain, flagged, old = k5_records()
        a, b = {"twice": (plain, plain), "flag": (plain, flagged), "noflag": (old, plain)}[mode]
        code, diffs, last, err = _compare(mode, _folder("a", _dumps({"s": a})), _folder("b", _dumps({"s": b})))
        return (f"{last!r}, exit {code}",
                code == 0 and diffs == [] and last == f"{mode}: samples 1  differences 0" and err == "")
    return arm


def _k5_broken(mode, name, make, want):
    """make(plain, flagged, old) -> (folder A, folder B); `want` is the one difference that must be named."""
    def arm():
        plain, flagged, old = k5_records()
        a, b = make(plain, flagged, old)
        code, diffs, last, err = _compare(mode, a, b)
        ok = code == 1 and diffs == [f"DIFFERS s: {want}"] and last == f"{mode}: samples 1  differences 1" \
            and err == ""
        return f"{name}: {diffs}, exit {code}", ok
    return arm


def _plain_vs(text_or_rec, base=None, tsv=TSV):
    """Folder pair builder: base record in A, the changed text or record in B."""
    def make(plain, flagged, old):
        a_rec = {"plain": plain, "flagged": flagged, "old": old}[base[0]]
        b_rec = {"plain": plain, "flagged": flagged, "old": old}[base[1]]
        b_text = text_or_rec(b_rec) if callable(text_or_rec) else _dumps({"s": b_rec})
        return _folder("a", _dumps({"s": a_rec})), _folder("b", b_text, tsv)
    return make


def _text(change):
    """A change made on the record; returns its compact text."""
    return lambda rec: _dumps({"s": change(copy.deepcopy(rec))})


def _set(key, value):
    def change(rec):
        rec[key] = value
        return rec
    return change


def _flags(**kv):
    def change(rec):
        rec["Flags"] = dict(rec["Flags"], **kv)
        return rec
    return change


def _flags_without(key):
    def change(rec):
        rec["Flags"] = {k: v for k, v in rec["Flags"].items() if k != key}
        return rec
    return change


def _block_to_end(rec):
    block = rec.pop("Diplotype_list")
    rec["Diplotype_list"] = block
    return rec


def _bytes_change(change_text):
    """A change made on the text that must leave the parsed values equal."""
    def to_text(rec):
        base = _dumps({"s": rec})
        return _bytes_only(base, change_text(base, rec))
    return to_text


TSV_BROKEN = _one_byte(TSV.decode(), "TSV", "TSX").encode()

K5_BROKEN = [
    ("twice", "one byte changed in the JSON of the copy", "JSON",
     _plain_vs(lambda rec: _one_byte(_dumps({"s": rec}), '"Filter":"PASS"', '"Filter":"PASX"'), ("plain", "plain"))),
    ("twice", "one byte changed in the TSV of the copy", "TSV", _plain_vs(None, ("plain", "plain"), TSV_BROKEN)),
    ("flag", "Genotype changed in the flagged copy", "Genotype",
     _plain_vs(_text(_set("Genotype", "*1/*4")), ("plain", "flagged"))),
    ("flag", "Filter changed in the flagged copy", "Filter",
     _plain_vs(_text(_set("Filter", "Changed_by_the_block")), ("plain", "flagged"))),
    ("flag", "the TSV changed by one byte", "TSV", _plain_vs(None, ("plain", "flagged"), TSV_BROKEN)),
    ("flag", "Diplotype_list moved to the end of the record", "the JSON keys or their order",
     _plain_vs(_text(_block_to_end), ("plain", "flagged"))),
    ("flag", "another Flags field flipped (het_check true)", "Flags",
     _plain_vs(_text(_flags(het_check=True)), ("plain", "flagged"))),
    ("flag", "first two keys inside Variant_raw_count swapped in the flagged copy", "the JSON bytes",
     _plain_vs(_bytes_change(lambda base, rec: _dumps({"s": _swap_first_counts(rec)})), ("plain", "flagged"))),
    ("noflag", "Genotype changed in the new copy", "Genotype",
     _plain_vs(_text(_set("Genotype", "*1/*4")), ("old", "plain"))),
    ("noflag", "the TSV changed by one byte", "TSV", _plain_vs(None, ("old", "plain"), TSV_BROKEN)),
    ("noflag", "Flags.diplotype_list missing in the new copy", "Flags",
     _plain_vs(_text(_flags_without("diplotype_list")), ("old", "plain"))),
    ("noflag", "Flags.diplotype_list true in the new copy", "Flags",
     _plain_vs(_text(_flags(diplotype_list=True)), ("old", "plain"))),
    ("noflag", "another Flags field flipped (het_check true)", "Flags",
     _plain_vs(_text(_flags(het_check=True)), ("old", "plain"))),
    ("noflag", "two keys of the record swapped (Total_CN, CNV_group)", "the JSON keys or their order",
     _plain_vs(_text(_swap_first_keys), ("old", "plain"))),
    ("noflag", "first two keys inside Variant_raw_count swapped in the new copy", "the JSON bytes",
     _plain_vs(_bytes_change(lambda base, rec: _dumps({"s": _swap_first_counts(rec)})), ("old", "plain"))),
    ("noflag", '"Total_CN":4 written as "Total_CN":4.0 in the new copy', "the JSON bytes",
     _plain_vs(_bytes_change(lambda base, rec: _replace_once(base, '"Total_CN":4,', '"Total_CN":4.0,')),
               ("old", "plain"))),
]


def _replace_once(text, old, new):
    if text.count(old) != 1:
        raise Failed(f"{old!r} is in the text {text.count(old)} times")
    return text.replace(old, new, 1)


def _k5_empty(mode):
    def arm():
        a, b = _new_path("empty_a"), _new_path("empty_b")
        os.makedirs(a)
        os.makedirs(b)
        code, diffs, last, err = _compare(mode, a, b)
        return f"two empty folders: {last!r}, exit {code}", code == 1 and last == f"{mode}: samples 0  differences 0" \
            and err == ""
    return arm


# ---------------------------------------------------------------------------------------------- K8

def _k27():
    c, toks = exact(("*1", "*27"))
    if toks != [V27]:
        raise Failed(f"*1+*27 carries {toks}, not [{V27}]")
    return c, toks


def _k27_27():
    c, toks = exact(("*27", "*27"))
    if toks != [V27, V27]:
        raise Failed(f"*27+*27 carries {toks}, not the variant twice")
    return c, toks


def k8_good_once():
    c, toks = _k27()
    b = rust(record(c, toks, "*1/*27"))
    f = _names(b)
    return f"*1+*27, called once, call *1/*27: {len(f)} names, the first {f[0] if f else None}", \
        len(f) == 11 and f[0] == "*1/*27"


def k8_good_never():
    c, _ = _k27()
    b = rust(record(c, [], "*1/*1"))
    f = _names(b)
    with27 = [n for n in f if _holds(n, "*27")]
    return f"*1+*27, Variants_called [], call *1/*1: {len(f)} names, {len(with27)} holding *27", \
        len(f) == 56 and not with27


def k8_good_twice():
    c, toks = _k27_27()
    b = rust(record(c, toks, "*27/*27"))
    return f"*27+*27, called twice, call *27/*27: {_names(b)}", _names(b) == ["*27/*27"]


def k8_good_27_once():
    c, _ = _k27_27()
    b = rust(record(c, [V27], "*27/*27"))
    f = _names(b)
    fcs = [(r["Site"], r["Copies"], r["Called"]) for r in b["Call"][0].get("Fails_at_caller_sites", [])]
    ok = len(f) == 11 and "*27/*27" not in f and b["Call_on_list"] is False and fcs == [(V27, 2, 1)]
    return (f"*27+*27, called once, call *27/*27: {len(f)} names, *27/*27 among them: {'*27/*27' in f}, "
            f"Call_on_list {str(b['Call_on_list']).lower()}, Fails_at_caller_sites {fcs}"), ok


def k8_good_three():
    c, toks = _k27()
    b = rust(record(c, toks * 3, "*1/*27"))
    ok = b["Status"] == "none_fits" and b["Fit_before_caller_sites"] == 95 and b["Call"][0].get("Fails_at") == [] \
        and WITH_CALLER in b["In_words"]
    return (f"*1+*27, called three times: {b['Status']}, Fit_before_caller_sites {b['Fit_before_caller_sites']}, "
            f"call Fails_at {b['Call'][0].get('Fails_at')}, In_words holds the words: {WITH_CALLER in b['In_words']}"), ok


def k8_broken_never():
    c, _ = _k27()
    b = rust(record(c, [], "*1/*1"), "--no-caller-sites")
    return f"--no-caller-sites on Variants_called [], call *1/*1: {len(_names(b))} names", len(_names(b)) == 95


def k8_broken_27_once():
    c, _ = _k27_27()
    b = rust(record(c, [V27], "*27/*27"), "--no-caller-sites")
    f = _names(b)
    return f"--no-caller-sites on *27+*27 called once: {len(f)} names, *27/*27 among them: {'*27/*27' in f}", \
        len(f) == 95 and "*27/*27" in f


def k8_broken_three():
    c, toks = _k27()
    b = rust(record(c, toks * 3, "*1/*27"), "--no-caller-sites")
    f = _names(b)
    return (f"--no-caller-sites on *1+*27 called three times: {len(f)} names, In_words holds the words: "
            f"{WITH_CALLER in b['In_words']}"), len(f) == 95 and WITH_CALLER not in b["In_words"]


# ---------------------------------------------------------------------------------------------- K9

def _k32(call, **over):
    c, toks = exact(("*1", "*32"))
    return rust(record(c, toks, call, **over))


def _described(b, name):
    return next((d for d in b["Described"] if d["Diplotype"] == name), None)


def k9_good():
    b = _k32("*1/*32")
    g = b["Same_variants"]
    ok = len(g) == 1 and g[0]["Diplotypes"] == K9_GROUP and g[0]["Printed_by_caller"] == ["*1/*32"] \
        and "Chosen_by" not in g[0] and b["Call_narrowed_by"] == "none_recorded"
    return f"call *1/*32: groups {g}, Call_narrowed_by {b['Call_narrowed_by']}", ok


def k9_good_resolver():
    b = _k32("*1/*32", Resolved_by="resolver")
    return f"call *1/*32, Resolved_by resolver: Call_narrowed_by {b['Call_narrowed_by']}", \
        b["Call_narrowed_by"] == "resolver"


def k9_good_two_options():
    b = _k32("*1/*32;*2/*4")
    d = _described(b, "*27/*41")
    sep = d.get("Separation") if d else "(not described)"
    return f"call *1/*32;*2/*4: Call_on_list {str(b['Call_on_list']).lower()}, *27/*41 Separation {sep}", \
        b["Call_on_list"] is False and d is not None and sep == "same_variants"


def k9_broken():
    b = _k32("*2/*4")
    printed = [g["Printed_by_caller"] for g in b["Same_variants"]]
    seps = [d["Diplotype"] for d in b["Described"] if "Separation" in d]
    ok = bool(printed) and all(p == [] for p in printed) and b["Call_on_list"] is False and not seps
    return (f"the same counts, call *2/*4: Printed_by_caller {printed}, Call_on_list "
            f"{str(b['Call_on_list']).lower()}, described with Separation {seps}"), ok


# ---------------------------------------------------------------------------------------------- K10

def _site_fail_record(b):
    recs = [r for r in b["Call"][0].get("Fails_at", []) if r["Site"] == SITE] if b.get("Call") else []
    return recs[0] if len(recs) == 1 else None


def k10_good():
    rec = with_site("40,0")
    rec["Masked_sites"] = [[SITE, "strand_bias_all"]]
    b = rust(rec)
    r = _site_fail_record(b)
    masked = r["Masked"] if r else "(no Fails_at record)"
    ok = b["Status"] == "none_fits" and _fails_at(b) == [SITE] and masked == "strand_bias_all" \
        and b["Sites_masked"] == [{"Site": SITE, "By": "strand_bias_all"}]
    return f"K2 record, {SITE} masked: {b['Status']}, Fails_at {_fails_at(b)}, Masked {masked}, " \
           f"Sites_masked {b['Sites_masked']}", ok


def k10_broken():
    b = rust(with_site("40,0"))
    r = _site_fail_record(b)
    masked = r["Masked"] if r else "(no Fails_at record)"
    ok = b["Status"] == "none_fits" and _fails_at(b) == [SITE] and masked is None and b["Sites_masked"] == []
    return f"the same record without Masked_sites: {b['Status']}, Fails_at {_fails_at(b)}, Masked {masked}, " \
           f"Sites_masked {b['Sites_masked']}", ok


# ---------------------------------------------------------------------------------------------- main

def arms():
    out = [
        ("K1", "good", k1_good), ("K1", "broken", k1_broken),
        ("K2", "good", k2_good), ("K2", "broken", k2_broken),
        ("K3", "good", k3_good), ("K3", "broken", k3_broken),
        ("K4", "good", k4_good),
    ]
    out += [("K4", f"broken {i + 1}", _k4_broken(n, ch, w)) for i, (n, ch, w) in enumerate(K4_BROKEN)]
    out += [("K5", f"good {m}", _k5_good(m)) for m in ("twice", "flag", "noflag")]
    out += [("K5", f"broken {m}", _k5_broken(m, n, mk, w)) for m, n, w, mk in K5_BROKEN]
    out += [("K5", f"broken {m}", _k5_empty(m)) for m in ("twice", "flag", "noflag")]
    out += [
        ("K6", "good", k6_good), ("K6", "broken", k6_broken),
        ("K7", "good", k7_good), ("K7", "broken", k7_broken),
        ("K8", "good 1", k8_good_once), ("K8", "good 2", k8_good_never), ("K8", "good 3", k8_good_twice),
        ("K8", "good 4", k8_good_27_once), ("K8", "good 5", k8_good_three),
        ("K8", "broken 2", k8_broken_never), ("K8", "broken 4", k8_broken_27_once),
        ("K8", "broken 5", k8_broken_three),
        ("K9", "good 1", k9_good), ("K9", "good 2", k9_good_resolver), ("K9", "good 3", k9_good_two_options),
        ("K9", "broken", k9_broken),
        ("K10", "good", k10_good), ("K10", "broken", k10_broken),
    ]
    return out


def main():
    global WORK
    WORK = tempfile.mkdtemp(prefix="diplotype-list-controls-")
    failed = 0
    try:
        for k, arm, fn in arms():
            try:
                seen, ok = fn()
            except Failed as exc:
                seen, ok = f"{exc}", False
            except Exception as exc:  # a crash of the controls themselves is a failure, never hidden
                seen, ok = f"the control crashed: {type(exc).__name__}: {exc}", False
            print(f"{k} {arm}: {seen} -> {'ok' if ok else 'FAILED'}", flush=True)
            failed += not ok
    finally:
        shutil.rmtree(WORK, ignore_errors=True)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
