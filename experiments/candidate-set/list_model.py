"""The diplotype list, worked out a second time (Python). Reference arithmetic for the build plan
docs/superpowers/plans/2026-12-11-diplotype-list.md. It is not caller code.

It reads one caller record (a dict with the keys of the JSON output) and works out, from the record alone plus
the star table and the two site files, what the `Diplotype_list` block must say. The tail formula is loaded
from experiments/candidate-set/tiny_candidates.py (the design page's own arithmetic); it is not copied.

Use as a module:  m = list_model.Model(repo);  m.block(record)  ->  dict
"""
import contextlib
import importlib.util
import io
import math
import os
import re

CALLER_SITES = ("g.42126938C>T", "g.42127526C>T", "g.42127556T>C")
NO_COUNTS = ("exon9gc",)
KEPT_SUBALLELES = ("*4.013",)
NOTE = ("exploratory; reads lost in mapping are not in the model; this is not a PASS; "
        "a fit is not the chance that a diplotype is right; the order of the list means nothing")
DESCRIBED_MAX = 10
COUNT_RE = re.compile(r"^(\d+)(?:\((\d+):(\d+)\))?,(\d+)$")


def parse_count(s):
    m = COUNT_RE.match(s) if isinstance(s, str) else None
    return (int(m.group(1)), int(m.group(4))) if m else None


def main_allele(name):
    return name if name in KEPT_SUBALLELES else name.split(".")[0]


def genotype_key(text):
    """The main alleles of a diplotype, sorted as text. Mirrors candidate_ranking::copy_multiset."""
    text = re.sub(r"\*[0-9.]+\((\*[0-9.]+)\)", r"\1", text)
    out = []
    for part in re.split(r"[/+_]", text):
        part = part.strip()
        if not part:
            continue
        m = re.match(r"^(.*)x(\d+)$", part)
        name, n = (m.group(1), int(m.group(2))) if m else (part, 1)
        name = main_allele(name)
        if name != "*5":
            out.extend([name] * n)
    return tuple(sorted(out))


def _star_int(s):
    after = s.split("*")[1] if "*" in s else ""
    num = after.split("+")[0] if "+" in after else after.split("x")[0]
    return int(num) if re.fullmatch(r"-?\d+", num) else 2 ** 63 - 1


def genotype_name(key):
    """Mirrors rule_out::genotype_name: join with '/', then phenotype::sort_diplotypes."""
    if len(key) != 2:
        return "/".join(key)
    a, b = key
    return f"{b}/{a}" if _star_int(a) > _star_int(b) else f"{a}/{b}"


def order_key(key):
    """Star-number order of a list entry. The order means nothing; it only has to be fixed."""
    def num(a):
        try:
            return float(a[1:])
        except ValueError:
            return math.inf
    return sorted((num(a), a) for a in key)


def chosen_by(rec, group, printed):
    """The narrowing step the call records. It is not proven that this step chose inside this group."""
    if not printed or len(printed) == len(group):
        return None
    if rec.get("Resolved_by") == "fragment_phase":
        return "read_backed_phasing"
    if rec.get("Resolved_by") == "resolver":
        return "resolver"
    if rec.get("Call_info") == "pick_common_allele":
        return "rare_allele_rule"
    return "not_recorded"


def in_words(b, genotype):
    """The sentence in words: fixed templates, whole numbers only."""
    if b["Status"] == "no_list":
        return "No list: " + ", ".join(b["Reason"]) + "."
    n = len(b["Fits"])
    if b["Status"] == "none_fits":
        s = "No diplotype in the table fits the read counts."
    elif b["Status"] == "one_fits":
        s = f"One diplotype fits: {b['Fits'][0]}."
    else:
        s = f"{n} diplotypes fit."
    on = [e["On_list"] for e in b["Call"]]
    if on and all(on):
        s = f"{s} Today's call {genotype} is on the list."
    elif on and any(on):                                  # said first (design page, section 6)
        s = f"Today's call {genotype} is only partly on the list. {s}"
    elif on:
        s = f"Today's call {genotype} is not on the list. {s}"
    if b["Status"] == "several_fit" and n == 2 and b["Call_on_list"]:
        other = [d for d in b["Described"] if not d["Is_call"]]
        if len(other) == 1 and other[0]["Differs_from_call"] and len(other[0]["Differs_from_call"]) == 1:
            r = other[0]["Differs_from_call"][0]
            s += f" Only {r['Site']} separates {other[0]['Diplotype']} from it: {r['Alt']} alt / {r['Ref']} ref."
    return s


class Model:
    def __init__(self, repo, eps=None, rho=None, mix=None, level=None):
        data = os.path.join(repo, "cyrius-rs", "data")
        spec = importlib.util.spec_from_file_location(
            "tiny_candidates", os.path.join(repo, "experiments", "candidate-set", "tiny_candidates.py"))
        self.page = importlib.util.module_from_spec(spec)
        with contextlib.redirect_stdout(io.StringIO()):
            spec.loader.exec_module(self.page)
        for name, value in (("EPS", eps), ("RHO", rho), ("MIX", mix)):
            if value is not None:
                setattr(self.page, name, value)
        self.level = self.page.LEVEL if level is None else level
        self.panel = []                                   # (name, homology)
        for fname, homo in (("CYP2D6_target_variant_38.txt", False),
                            ("CYP2D6_target_variant_homology_region_38.txt", True)):
            for line in open(os.path.join(data, fname)):
                f = line.split()
                if line.startswith("#") or len(f) < 7:
                    continue
                self.panel.append((f[6], homo))
        self.star = {}                                    # allele -> list of tokens
        for line in open(os.path.join(data, "star_table.txt")):
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            self.star[f[0]] = [t for t in f[1:-1] if t and t != "NA"]

    def tail(self, alt, ref, k, n):
        return float(self.page.tail(alt, ref, k, n))

    @staticmethod
    def scope(rec):
        bad = []
        if rec.get("Total_CN") != 4:
            bad.append("total_cn")
        if rec.get("CNV_group") != "cn2":
            bad.append("cnv_group")
        if rec.get("Spacer_CN") != 2:
            bad.append("spacer_cn")
        cons = rec.get("CNV_consensus")
        parts = cons.split(",") if isinstance(cons, str) else []
        if len(parts) != 5:
            bad.append("consensus_missing")
        else:
            vals = [int(p) if re.fullmatch(r"\s*\d+\s*", p) else None for p in parts[1:]]
            if any(v is None for v in vals):
                bad.append("consensus_missing")
            elif any(v != 2 for v in vals):
                bad.append("consensus_not_2")
        if rec.get("Exon9_CN") not in (None, 2):
            bad.append("exon9_cn")
        if rec.get("Genotype") is None:
            bad.append("genotype")
        called = rec.get("Variants_called")
        if called is None:
            bad.append("variants_called_missing")
        elif "exon9gc" in called:
            bad.append("exon9gc_called")
        if rec.get("Variant_raw_count") is None:
            bad.append("no_counts")
        return bad

    @staticmethod
    def _no_list(reasons):
        b = {"Status": "no_list", "Note": NOTE, "In_words": None, "Reason": reasons}
        b["In_words"] = in_words(b, None)
        return b

    def block(self, rec, star=None, use_scope=True, caller_sites=True):
        star = self.star if star is None else star
        bad = self.scope(rec) if use_scope else []
        if bad:
            return self._no_list(bad)
        raw = rec["Variant_raw_count"]
        sites = []
        for name, homo in self.panel:
            c = parse_count(raw.get(name))
            if c is None:
                return self._no_list([f"counts_unreadable: {name}"])
            sites.append((name, homo, c[0], c[1]))
        idx = {s[0]: i for i, s in enumerate(sites)}
        judged = [i for i, s in enumerate(sites) if s[2] + s[3] > 0]
        if not judged:                                    # no read at any panel site: nothing can be ruled out
            return self._no_list(["no_reads"])
        tails = []
        for name, homo, alt, ref in sites:
            n = 4 if homo else 2
            tails.append([self.tail(alt, ref, k, n) if alt + ref else 1.0 for k in range(3)])
        called_list = rec.get("Variants_called") or []
        called = {t: called_list.count(t) for t in CALLER_SITES}
        uncallable = set(rec.get("Uncallable_target_sites") or [])

        alleles = sorted(a for a, toks in star.items() if "exon9gc" not in toks)
        pairs_tested = pairs_fit = 0
        before = set()                                    # genotype keys that fit the panel alone
        fitting = {}                                      # key -> list of (raw, kvec, worst)
        every = {}                                        # key -> list of (raw, kvec, worst, cs) for all pairs
        groups = {}                                       # token multiset -> set of keys (fitting pairs only)
        for i, a in enumerate(alleles):
            for b in alleles[i:]:
                pairs_tested += 1
                kvec = [0] * len(sites)
                for al in (a, b):
                    for t in star[al]:
                        if t in idx:
                            kvec[idx[t]] += 1
                worst = min(((tails[s][kvec[s]], s) for s in judged), default=None)
                fits_panel = worst is None or worst[0] >= self.level
                cs = {t: star[a].count(t) + star[b].count(t) for t in CALLER_SITES}
                fits_caller = (not caller_sites) or cs == called
                key = genotype_key(f"{a}_{b}")
                every.setdefault(key, []).append((f"{a}_{b}", kvec, worst, cs))
                if fits_panel:
                    before.add(key)
                if fits_panel and fits_caller:
                    pairs_fit += 1
                    fitting.setdefault(key, []).append((f"{a}_{b}", kvec, worst))
                    toks = tuple(sorted(star[a] + star[b]))
                    groups.setdefault(toks, set()).add(key)

        def site_rec(s, **extra):
            name, homo, alt, ref = sites[s]
            n_called = called_list.count(name)
            r = {"Site": name, "Raw": raw[name], "Alt": alt, "Ref": ref, "Of": 4 if homo else 2,
                 "Fit": tails[s], "Called": None if name in uncallable else n_called}
            r.update(extra)
            return r

        def best_of(cands):                               # highest worst tail; ties keep the first
            best = None
            for c in cands:
                t = 1.0 if c[2] is None else c[2][0]
                if best is None or t > best[0]:
                    best = (t, c)
            return best[1]

        keys = sorted(fitting, key=order_key)
        names = [genotype_name(k) for k in keys]
        status = {0: "none_fits", 1: "one_fits"}.get(len(keys), "several_fit")
        ksets = {k: [sorted({c[1][s] for c in fitting[k]}) for s in range(len(sites))] for k in keys}

        options = [g.strip() for g in (rec.get("Genotype") or "").split(";") if g.strip()]
        call = []
        on_list_keys = []
        for g in options:
            key = genotype_key(g)
            entry = {"Diplotype": g, "In_table": key in every, "On_list": key in fitting}
            if key in fitting:
                on_list_keys.append(key)
            elif key in every:
                ranked = sorted(enumerate(every[key]),
                                key=lambda ic: (not ((not caller_sites) or ic[1][3] == called),
                                                -(1.0 if ic[1][2] is None else ic[1][2][0]), ic[0]))
                raw_pair, kvec, worst, cs = ranked[0][1]
                entry["Fails_at"] = [site_rec(s, Copies=kvec[s]) for s in judged
                                     if tails[s][kvec[s]] < self.level]
                entry["Fails_at_caller_sites"] = [
                    {"Site": t, "Raw": raw.get(t), "Copies": cs[t], "Called": called[t]}
                    for t in CALLER_SITES if caller_sites and cs[t] != called[t]]
            call.append(entry)
        call_on_list = bool(options) and all(e["On_list"] for e in call)

        same = sorted({tuple(sorted((genotype_name(k) for k in ks), key=lambda n: order_key(genotype_key(n))))
                       for ks in groups.values() if len(ks) > 1})
        option_keys = {genotype_key(o) for o in options}
        same_groups = []
        for g in same:
            printed = [n for n in g if genotype_key(n) in option_keys]
            same_groups.append({"Diplotypes": list(g), "Printed_by_caller": printed,
                                "Chosen_by": chosen_by(rec, g, printed)})

        call_k = None
        if on_list_keys:
            call_k = [sorted(set().union(*[set(ksets[k][s]) for k in on_list_keys])) for s in range(len(sites))]

        described_keys = [k for k in keys if k in on_list_keys]
        for k in keys:
            if len(described_keys) >= DESCRIBED_MAX:
                break
            if k not in described_keys:
                described_keys.append(k)
        described_keys.sort(key=order_key)
        described = []
        for k in described_keys:
            b = best_of(fitting[k])
            d = {"Diplotype": genotype_name(k), "Is_call": k in on_list_keys,
                 "Weakest_site": None if b[2] is None else site_rec(b[2][1], Copies=b[1][b[2][1]])}
            if call_k is None:
                d["Differs_from_call"] = None
            elif k in on_list_keys:
                d["Differs_from_call"] = []
            else:
                d["Differs_from_call"] = [
                    site_rec(s, Copies=ksets[k][s], Copies_call=call_k[s])
                    for s in range(len(sites)) if not set(ksets[k][s]) & set(call_k[s])]
                if not d["Differs_from_call"]:
                    shared = any(genotype_name(k) in g["Diplotypes"] and g["Printed_by_caller"] for g in same_groups)
                    d["Separation"] = "same_variants" if shared else "no_single_site"
            described.append(d)

        out = {
            "Status": status, "Note": NOTE, "In_words": None, "Shape": "two_copies", "Cut_off": self.level,
            "Model": {"Misread": self.page.EPS, "Spread": self.page.RHO, "Mixed_in_max": self.page.MIX},
            "Pairs_tested": pairs_tested, "Pairs_fit": pairs_fit,
            "Fit_before_caller_sites": len(before), "Fits": names,
            "Call_on_list": call_on_list, "Call": call,
            "Described": described, "Not_described": len(keys) - len(described),
            "Same_variants": same_groups,
            "Caller_sites": {t: {"Raw": raw.get(t), "Called": called[t]} for t in CALLER_SITES},
            "Sites_judged": len(judged),
            "Sites_no_reads": [s[0] for s in sites if s[2] + s[3] == 0],
            "No_counts": list(NO_COUNTS),
        }
        out["In_words"] = in_words(out, rec.get("Genotype"))
        return out
