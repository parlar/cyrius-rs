"""Field-by-field comparison of caller runs (plan docs/superpowers/plans/2026-12-11-diplotype-list.md, Task 7;
rule 8 for the flag --diplotype-list).

    python3 -P -B compare_runs.py noflag OLD_DIR NEW_DIR    old build against new build, both without --diplotype-list
    python3 -P -B compare_runs.py flag NOFLAG_DIR FLAG_DIR  the new build without and with --diplotype-list
    python3 -P -B compare_runs.py twice DIR_A DIR_B         two runs with --diplotype-list

Each prints the number of samples and the differences, as (sample, field). It never prints a field's value.
"""
import json
import os
import re
import sys


def samples_of(d):
    return sorted(f[:-5] for f in os.listdir(d) if f.endswith(".json"))


def record(d, s):
    with open(os.path.join(d, s + ".json")) as fh:
        doc = json.load(fh)
    if list(doc) != [s]:
        raise ValueError(f"{d}/{s}.json holds {list(doc)}")
    return doc[s]


def raw(d, s, ext):
    with open(os.path.join(d, s + ext), "rb") as fh:
        return fh.read()


def _common(a, b):
    sa, sb = samples_of(a), samples_of(b)
    diffs = [(s, "missing in one run") for s in sorted(set(sa) ^ set(sb))]
    return sorted(set(sa) & set(sb)), diffs


TOOL_COMMIT = re.compile(r'"Tool_commit":"[^"\\]*"')


def _bytes_noflag(old_text, new_text):
    """The check on the bytes (choice O16): None when the two JSON texts are the same once the allowed
    differences are taken out, else the name of the difference."""
    taken = ',"diplotype_list":false'
    if new_text.count(taken) != 1:
        return "Flags"
    new_text = new_text.replace(taken, "", 1)
    texts = []
    for text in (old_text, new_text):
        if len(TOOL_COMMIT.findall(text)) != 1:
            return "Tool_commit"
        texts.append(TOOL_COMMIT.sub('"Tool_commit":""', text, count=1))
    return None if texts[0] == texts[1] else "the JSON bytes"


def _bytes_flag(plain_text, flagged_text):
    """The check on the bytes (choice O16) for a flagged run against a plain one."""
    key = '"Diplotype_list":'
    if flagged_text.count(key) != 1:
        return "the JSON keys or their order"
    start = flagged_text.index(key)
    try:
        _, end = json.JSONDecoder().raw_decode(flagged_text, start + len(key))
    except ValueError:
        return "the JSON keys or their order"
    if flagged_text[end:end + 1] != ",":
        return "the JSON keys or their order"
    text = flagged_text[:start] + flagged_text[end + 1:]
    if text.count('"diplotype_list":true') != 1:
        return "Flags"
    text = text.replace('"diplotype_list":true', '"diplotype_list":false', 1)
    return None if text == plain_text else "the JSON bytes"


def noflag(old, new):
    """TSV byte for byte. JSON key by key: only Tool_commit may differ; Flags.diplotype_list is new, and false.
    Then the JSON bytes, once the allowed differences are taken out."""
    both, diffs = _common(old, new)
    for s in both:
        if raw(old, s, ".tsv") != raw(new, s, ".tsv"):
            diffs.append((s, "TSV"))
        found = len(diffs)
        o, n = record(old, s), record(new, s)
        if list(o) != list(n):
            diffs.append((s, "the JSON keys or their order"))
        for k in sorted(set(o) | set(n)):
            if k == "Tool_commit":
                continue
            if k == "Flags":
                fo, fn = o.get(k), n.get(k)
                if not isinstance(fo, dict) or not isinstance(fn, dict) or "diplotype_list" in fo \
                        or fn.get("diplotype_list") is not False \
                        or {x: v for x, v in fn.items() if x != "diplotype_list"} != fo:
                    diffs.append((s, "Flags"))
            elif o.get(k, "<absent>") != n.get(k, "<absent>"):
                diffs.append((s, k))
        if len(diffs) == found:
            byte_diff = _bytes_noflag(raw(old, s, ".json").decode("utf-8"), raw(new, s, ".json").decode("utf-8"))
            if byte_diff is not None:
                diffs.append((s, byte_diff))
    return len(both), diffs


def flag(plain, flagged):
    """TSV byte for byte. JSON: only the Diplotype_list block is added (directly before No_call) and
    Flags.diplotype_list turns true. Then the JSON bytes, once the allowed differences are taken out."""
    both, diffs = _common(plain, flagged)
    for s in both:
        if raw(plain, s, ".tsv") != raw(flagged, s, ".tsv"):
            diffs.append((s, "TSV"))
        found = len(diffs)
        p, f = record(plain, s), record(flagged, s)
        keys_f = list(f)
        if [k for k in keys_f if k != "Diplotype_list"] != list(p) or "Diplotype_list" in p \
                or "Diplotype_list" not in keys_f or "No_call" not in keys_f \
                or keys_f.index("Diplotype_list") + 1 != keys_f.index("No_call"):
            diffs.append((s, "the JSON keys or their order"))
        for k in sorted(set(p) | set(f)):
            if k == "Diplotype_list":
                continue
            if k == "Flags":
                fp, ff = p.get(k), f.get(k)
                if not isinstance(fp, dict) or not isinstance(ff, dict) or fp.get("diplotype_list") is not False \
                        or ff.get("diplotype_list") is not True or {**ff, "diplotype_list": False} != fp:
                    diffs.append((s, "Flags"))
            elif p.get(k, "<absent>") != f.get(k, "<absent>"):
                diffs.append((s, k))
        if len(diffs) == found:
            byte_diff = _bytes_flag(raw(plain, s, ".json").decode("utf-8"), raw(flagged, s, ".json").decode("utf-8"))
            if byte_diff is not None:
                diffs.append((s, byte_diff))
    return len(both), diffs


def twice(a, b):
    """Two runs of the same command: every file the same, byte for byte."""
    both, diffs = _common(a, b)
    for s in both:
        for ext in (".json", ".tsv"):
            if raw(a, s, ext) != raw(b, s, ext):
                diffs.append((s, ext[1:].upper()))
    return len(both), diffs


def main(argv):
    if len(argv) != 4 or argv[1] not in ("noflag", "flag", "twice"):
        print(__doc__)
        return 2
    n, diffs = {"noflag": noflag, "flag": flag, "twice": twice}[argv[1]](argv[2], argv[3])
    for s, k in diffs:
        print(f"DIFFERS {s}: {k}")
    print(f"{argv[1]}: samples {n}  differences {len(diffs)}")
    return 1 if diffs or n == 0 else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
