"""Six trust items: the comparison of two builds of the caller (plan: docs/design/2026-12-03-six-trust-items.md, section 6).

    python3 -P -B compare.py run     --bin BIN --label L --out DIR [--sets B,S,T] [--settings 1,2,..] [--workers N]
                                     [--s-dir DIR] [--s-part FILE] [--t-bam FILE]
    python3 -P -B compare.py clean   --out DIR        # delete one output folder of `run` (only under OUT_ROOTS)
    python3 -P -B compare.py grid    [--sets ..] [--settings ..] [--s-dir DIR] [--s-part FILE] [--t-bam FILE] [--must-exist]
                                     # print the number of runs; with --must-exist every alignment file and index must be there
    python3 -P -B compare.py compare --old DIR --new DIR --old-stamp X --new-stamp Y --new-keys K1,K2 --expect N
                                     --report FILE [--same-binary] [--sets ..] [--settings ..] [--s-part FILE] [--t-bam FILE]

`run` runs one binary on every file of the chosen sets in every chosen setting. One folder per run:
DIR/<set>/<setting>/<name>/ with the caller's output files, `stdout` and `exit`. Finished runs are skipped.
A run that was killed by a signal, or that ran longer than CALLER_TIMEOUT, is not a finished run: its folder is
removed, the output folder is not marked complete, and `run` ends with exit status 2.

`compare` applies the rule of section 6 to two such folders and writes the report. Exit status 0 means: nothing
differs and every count that must be 0 is 0. Anything else is exit status 1.

What is printed and kept: sample names, key names, counts, and the old and new values of Genotype, Filter,
Call_info, CNV_group, Total_CN and Spacer_CN where a file differs. No read count of any sample is printed.
`--evidence-table` and `--zone-filter` are never given on a benchmark file (set B)."""
import argparse
import collections
import concurrent.futures
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = "/home/parlar_ai/dev/pdx_caller/data/benchmark"
COUNT_SOURCE = BENCH + "/count_files/HG00096_count.txt"
COUNT_MD5 = "b0c36923e85dad51512024ea7428cb6c"
LIST_B = os.path.join(HERE, "files_B.txt")
LIST_S = os.path.join(HERE, "files_S.tsv")
NEW_KEYS = ("No_call", "Repair", "CN_evidence", "Structure_vote")      # the fixed order of section 4
SHOWN = ("Genotype", "Filter", "Call_info", "CNV_group", "Total_CN", "Spacer_CN")
NEVER_ON_B = ("--evidence-table", "--zone-filter")
# the only places where `clean` deletes: the outputs of the comparison, and those of a rehearsal of step2.sh
OUT_ROOTS = ("/home/parlar_ai/cyrius-research/six-trust/out", "/home/parlar_ai/cyrius-research/six-trust/out_rehearsal")
OWN_FILES = ("stdout", "exit", "stderr_tail")                           # written by `run`, not by the caller
CALLER_TIMEOUT = 1800       # seconds for one run of the caller; the longest run measured on the lock day took 28
STAMP_LIKE = re.compile(r"[0-9a-f]{7,40}(-dirty)?|unknown")
NAME_LIKE = re.compile(r"[A-Za-z_][A-Za-z0-9_]{0,59}")

# The six settings of section 6. `st` holds the flags that are added on S and T only.
SETTINGS = collections.OrderedDict((
    ("1", {"flags": [], "st": [], "sets": "BST"}),
    ("2", {"flags": ["--strand-bias-all", "--fuzzy-match", "--changepoint-hybrid", "--het-check"], "st": [], "sets": "BST"}),
    ("3", {"flags": ["--candidate-ranking", "--kmer-validation", "--clip-evidence", "--d7-depth", "--het-check",
                     "--phase-disambiguate"], "st": ["--evidence-table"], "sets": "BST"}),
    ("4", {"flags": ["--strand-bias-all", "--changepoint-hybrid", "--hmm-cnv", "--phase-readpair", "--spacer-cn-check",
                     "--consistency-check"], "st": ["--zone-filter"], "sets": "BST"}),
    ("5", {"flags": ["--no-fuzzy-match", "--no-phase-disambiguate", "--print", "--haplotype-info", "--population-info"],
           "st": [], "sets": "BST"}),
    ("6", {"flags": ["-t", "4"], "st": [], "sets": "BT"}),
))


# ---------------------------------------------------------------- the files and the grid
def read_names(path, column_header=None):
    with open(path) as fh:
        lines = [ln.rstrip("\n") for ln in fh if ln.strip() and not ln.startswith("#")]
    if column_header is not None:
        if lines[0] != column_header:
            raise SystemExit(f"unexpected header in {path}: {lines[0]!r}")
        lines = lines[1:]
    names = [ln.split("\t")[0] for ln in lines]
    if len(set(names)) != len(names):
        raise SystemExit(f"{path} holds a name twice")
    return names


def flags_for(set_, setting):
    s = SETTINGS[setting]
    flags = list(s["flags"]) + (list(s["st"]) if set_ in "ST" else [])
    if set_ == "B" and any(f in NEVER_ON_B for f in flags):
        raise SystemExit("refused: --evidence-table or --zone-filter on a benchmark file")
    return flags


def grid(sets, settings, s_dir, s_part, t_bam):
    """Every run of the chosen sets and settings: [(set, setting, name, alignment file)]."""
    files = []
    if "B" in sets:
        files += [("B", n, f"{BENCH}/{n}_pgx_regions.bam") for n in read_names(LIST_B)]
    if "S" in sets:
        names = read_names(LIST_S, "tag\treads\tproper")
        if s_part:
            part = read_names(s_part)
            unknown = sorted(set(part) - set(names))
            if unknown:
                raise SystemExit(f"{s_part} names files that are not in the locked list: {unknown[:5]}")
            names = [n for n in names if n in set(part)]
        if not s_dir:
            raise SystemExit("set S needs --s-dir")
        files += [("S", n, f"{s_dir}/{n}.bam") for n in names]
    if "T" in sets:
        if not t_bam:
            raise SystemExit("set T needs --t-bam")
        real = os.path.realpath(t_bam)
        if real.startswith(os.path.realpath(BENCH) + os.sep) or real.endswith("_pgx_regions.bam"):
            raise SystemExit("refused: set T is the test's own file; a benchmark file is never given as --t-bam")
        files += [("T", os.path.basename(t_bam)[:-len(".bam")], t_bam)]
    out = []
    if len(set(settings)) != len(settings) or len(set(sets)) != len(sets):
        raise SystemExit("a set or a setting is named twice")
    for setting in settings:
        if setting not in SETTINGS:
            raise SystemExit(f"no setting {setting}")
        out += [(set_, setting, name, bam) for set_, name, bam in files if set_ in SETTINGS[setting]["sets"]]
    return out


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


def md5(path):
    return hashlib.md5(read_bytes(path)).hexdigest()


def write_json(path, obj):
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=1)


def exit_of(d):
    """The exit status text of a finished run folder, or None."""
    p = os.path.join(d, "exit")
    return read_bytes(p).decode().strip() if os.path.exists(p) else None


# ---------------------------------------------------------------- run
def missing_files(todo):
    missing = sorted({bam for _s, _t, _n, bam in todo if not (os.path.exists(bam) and os.path.exists(bam + ".bai"))})
    if missing:
        raise SystemExit(f"{len(missing)} alignment files or indexes are missing, first: {missing[:3]}")


def run_one(job):
    binary, set_, setting, name, bam, out_root, count_dir = job
    d = os.path.join(out_root, set_, setting, name)
    if os.path.exists(os.path.join(d, "exit")):
        return name, None
    if os.path.isdir(d):                       # left by a run that was killed
        shutil.rmtree(d)
    os.makedirs(d)
    cmd = [binary, "-i", bam, "-o", d, "--id", name] + flags_for(set_, setting)
    if set_ == "S":
        cmd += ["--countFilePath", count_dir]
    env = {k: v for k, v in os.environ.items() if k != "RAYON_NUM_THREADS"}     # only -t sets the threads
    try:
        with open(os.path.join(d, "stdout"), "wb") as so:
            r = subprocess.run(cmd, stdout=so, stderr=subprocess.PIPE, env=env, timeout=CALLER_TIMEOUT)
    except subprocess.TimeoutExpired:
        shutil.rmtree(d)
        return name, "not finished: ran out of time"
    if r.returncode < 0:                       # killed by a signal: says nothing about the build
        shutil.rmtree(d)
        return name, f"not finished: killed by signal {-r.returncode}"
    if r.returncode != 0:
        with open(os.path.join(d, "stderr_tail"), "wb") as fh:
            fh.write(r.stderr[-2000:])
    with open(os.path.join(d, "exit.tmp"), "w") as fh:
        fh.write(str(r.returncode))
    os.replace(os.path.join(d, "exit.tmp"), os.path.join(d, "exit"))
    return name, r.returncode


def cmd_run(a):
    out = os.path.abspath(a.out)
    sets, settings = a.sets.split(","), a.settings.split(",")
    todo = grid(sets, settings, a.s_dir, a.s_part, a.t_bam)
    missing_files(todo)
    os.makedirs(out, exist_ok=True)
    version = subprocess.run([a.bin, "--version"], capture_output=True, text=True).stdout.strip()
    manifest = {"label": a.label, "binary": os.path.abspath(a.bin), "binary sha256": sha256(a.bin), "version text": version,
                "sets": sets, "settings": settings, "s part": a.s_part, "runs": len(todo), "complete": False}
    mpath = os.path.join(out, "MANIFEST.json")
    if os.path.exists(mpath):
        old = json.loads(read_bytes(mpath))
        same = all(old.get(k) == manifest[k] for k in ("label", "binary sha256", "sets", "settings", "s part", "runs"))
        if not same:
            raise SystemExit(f"{out} was filled by another binary or another grid; refusing to mix")
    count_dir = None
    if "S" in sets:
        if md5(COUNT_SOURCE) != COUNT_MD5:
            raise SystemExit("the count file is not the pinned one")
        count_dir = os.path.join(out, "S_count")
        os.makedirs(count_dir, exist_ok=True)
        for name in sorted({n for s, _t, n, _b in todo if s == "S"}):
            p = os.path.join(count_dir, f"{name}_count.txt")
            if not (os.path.exists(p) and md5(p) == COUNT_MD5):      # a copy cut short by a kill is made again
                shutil.copyfile(COUNT_SOURCE, p + ".tmp")
                os.replace(p + ".tmp", p)
    write_json(mpath, manifest)
    t0, failed, unfinished = time.time(), 0, []
    log = open(os.path.join(out, "PROGRESS"), "a")
    log.write(f"{time.strftime('%F %T')} start {a.label}: {len(todo)} runs, {a.workers} workers\n")
    log.flush()
    jobs = [(os.path.abspath(a.bin), s, t, n, b, out, count_dir) for s, t, n, b in todo]
    ex = concurrent.futures.ThreadPoolExecutor(a.workers)
    try:
        for i, (name, rc) in enumerate(ex.map(run_one, jobs), 1):
            if isinstance(rc, str):
                unfinished.append(f"{jobs[i - 1][1]}/{jobs[i - 1][2]}/{name} {rc}")
            else:
                failed += bool(rc)
            if i % 200 == 0 or i == len(jobs):
                log.write(f"{time.strftime('%F %T')} {i}/{len(jobs)}\n")
                log.flush()
    except BaseException:                      # an interrupt: do not start the runs that still wait
        ex.shutdown(wait=False, cancel_futures=True)
        raise
    ex.shutdown()
    if unfinished:
        log.write(f"{time.strftime('%F %T')} NOT COMPLETE {a.label}: {len(unfinished)} runs not finished, first: {unfinished[:5]}\n")
        log.close()
        print(f"{a.label}: NOT COMPLETE. {len(unfinished)} runs were killed or ran out of time, first: {unfinished[:5]}. "
              f"The same command runs them again.")
        return 2
    manifest["complete"] = True
    write_json(mpath, manifest)
    log.write(f"{time.strftime('%F %T')} done {a.label}: {len(todo)} runs, {time.time() - t0:.0f} s\n")
    log.close()
    print(f"{a.label}: {len(todo)} runs in {out}; newly run with an exit status other than 0: {failed}")
    return 0


# ---------------------------------------------------------------- reading a JSON file as written
class Num:
    """A JSON number, kept as its text."""
    __slots__ = ("text",)

    def __init__(self, text):
        self.text = text

    def __eq__(self, other):
        return isinstance(other, Num) and other.text == self.text

    def __hash__(self):
        return hash(("Num", self.text))

    def __repr__(self):
        return self.text


class Obj:
    """A JSON object as a list of (key, value) in file order; equal only with the same keys in the same order."""
    __slots__ = ("pairs",)

    def __init__(self, pairs):
        self.pairs = list(pairs)

    def __eq__(self, other):
        return isinstance(other, Obj) and other.pairs == self.pairs

    def keys(self):
        return [k for k, _v in self.pairs]

    def get(self, key, default=None):
        for k, v in self.pairs:
            if k == key:
                return v
        return default

    def without(self, drop):
        return Obj((k, v) for k, v in self.pairs if k not in drop)


def load_json(path):
    with open(path, encoding="utf-8") as fh:
        return json.loads(fh.read(), object_pairs_hook=Obj, parse_float=Num, parse_int=Num, parse_constant=Num)


def shown(v):
    """A value of one of the six keys that may be printed."""
    if isinstance(v, (Obj, list)):
        return "(not a single value)"
    return "null" if v is None else repr(v) if isinstance(v, Num) else json.dumps(v)


def named(v):
    """A value of a path count: printed only if it is null, true, false or a plain name. A number or any other
    text (it could be a count) is printed as (other)."""
    if v is None or isinstance(v, bool):
        return json.dumps(v)
    return v if isinstance(v, str) and NAME_LIKE.fullmatch(v) else "(other)"


# ---------------------------------------------------------------- the rule for one file and one setting
def compare_one(d_old, d_new, name, old_stamp, new_stamp, new_keys):
    """(problems, old record or None, new record or None). No problem means: this file and setting are identical."""
    probs = []
    ex_old, ex_new = exit_of(d_old), exit_of(d_new)
    for ex, which in ((ex_old, "old"), (ex_new, "new")):
        if ex is None:
            return [f"the {which} build has no finished run"], None, None
    if ex_old != ex_new:
        probs.append(f"exit status: old {ex_old}, new {ex_new}")
    f_old = sorted(f for f in os.listdir(d_old) if f not in OWN_FILES)
    f_new = sorted(f for f in os.listdir(d_new) if f not in OWN_FILES)
    if f_old != f_new:
        probs.append(f"output file names differ: old {f_old}, new {f_new}")
    if read_bytes(os.path.join(d_old, "stdout")) != read_bytes(os.path.join(d_new, "stdout")):
        probs.append("standard output differs")
    recs = [None, None]
    for f in f_old:
        if f not in f_new:
            continue
        p_old, p_new = os.path.join(d_old, f), os.path.join(d_new, f)
        if f != name + ".json":
            if read_bytes(p_old) != read_bytes(p_new):
                probs.append(f"{f}: bytes differ")
            continue
        try:
            j_old, j_new = load_json(p_old), load_json(p_new)
        except ValueError as e:
            probs.append(f"{f}: not readable as JSON ({type(e).__name__})")
            continue
        tops = []
        for j, which in ((j_old, "old"), (j_new, "new")):
            if not (isinstance(j, Obj) and j.keys() == [name] and isinstance(j.get(name), Obj)):
                probs.append(f"{f}: the {which} file is not one record under the sample name")
                tops.append(None)
            else:
                tops.append(j.get(name))
        r_old, r_new = tops
        if r_old is None or r_new is None:
            continue
        recs = [r_old, r_new]
        # 1. the place of the new keys, before anything is taken out
        k_old, k_new = r_old.keys(), r_new.keys()
        for ks, which in ((k_old, "old"), (k_new, "new")):
            twice = sorted(k for k, n in collections.Counter(ks).items() if n > 1)
            if twice:
                probs.append(f"key written twice: the {which} record holds {twice} more than once")
        in_old = [k for k in NEW_KEYS if k in k_old]
        if in_old:
            probs.append(f"the old record holds new keys: {in_old}")
        if k_new != k_old + list(new_keys):
            extra = [k for k in k_new if k not in k_old]
            gone = [k for k in k_old if k not in k_new]
            if extra != list(new_keys) or gone:
                probs.append(f"key list: keys only in new {extra} (expected {list(new_keys)}), keys only in old {gone}")
            else:
                probs.append("key list: the keys are in another order or place")
        # 2. each build's stamp against its own expected value
        for r, stamp, which in ((r_old, old_stamp, "old"), (r_new, new_stamp, "new")):
            got = r.get("Tool_commit")
            if got != stamp:
                reads = got if isinstance(got, str) and STAMP_LIKE.fullmatch(got) else "(not a stamp)"
                probs.append(f"Tool_commit of the {which} build: it reads {reads}, expected {stamp}")
        # 3. the rest must be equal: names, order, values
        drop = set(new_keys) | {"Tool_commit"}
        s_old, s_new = r_old.without(drop), r_new.without(drop)
        if s_old != s_new:
            for k in dict.fromkeys(s_old.keys() + s_new.keys()):
                a, b = s_old.get(k, KeyError), s_new.get(k, KeyError)
                if a != b:
                    probs.append(f"key {k}: old {shown(a)}, new {shown(b)}" if k in SHOWN and KeyError not in (a, b)
                                 else f"key {k}: differs")
            if s_old.keys() != s_new.keys() and sorted(s_old.keys()) == sorted(s_new.keys()):
                probs.append("the existing keys are in another order")
    if name + ".json" not in f_old and name + ".json" not in f_new:
        probs.append("no JSON file on either side")
    return probs, recs[0], recs[1]


# ---------------------------------------------------------------- counts over all records
class Paths:
    """How many runs (per set and setting) and how many distinct files (per set) took each path."""

    def __init__(self):
        self.runs = collections.defaultdict(collections.Counter)
        self.files = collections.defaultdict(lambda: collections.defaultdict(set))

    def add(self, what, value, set_, setting, name):
        self.runs[(what, str(value))][(set_, setting)] += 1
        self.files[(what, str(value))][set_].add(name)


ZERO = ("records with the No_call reason not_recorded, or with path not_recorded",
        "records with mismatch true in Structure_vote",
        "records whose Genotype is an empty text",
        "records where No_call is null with a null Genotype, or filled with a Genotype")


def path_counts(paths, set_, setting, name, rec, zero, state):
    """Which path a record took (from the keys the record has), and the counts that must be 0."""
    def add(what, value):
        paths.add(what, value, set_, setting, name)
    where = (set_, setting, name)
    g = rec.get("Genotype")
    add("Genotype is null", g is None)
    if g == "":
        zero[ZERO[2]].append(where)
    add("CNV_group", shown(rec.get("CNV_group")))
    add("Filter", shown(rec.get("Filter")))
    add("Call_info", shown(rec.get("Call_info")))
    keys = rec.keys()
    if "No_call" in keys:
        nc = rec.get("No_call")
        state["null genotypes seen"] += g is None
        if (nc is None) != (g is not None):
            zero[ZERO[3]].append(where)
        if isinstance(nc, Obj):
            add("No_call reason", named(nc.get("reason")))
            if nc.get("path") is not None:
                add("No_call path", named(nc.get("path")))
            if nc.get("reason") == "not_recorded" or nc.get("path") == "not_recorded":
                zero[ZERO[0]].append(where)
        else:
            add("No_call reason", "(No_call is not an object)" if nc is not None else "(No_call is null)")
    if "Repair" in keys:
        rp = rec.get("Repair")
        add("Repair is filled", rp is not None)
        if isinstance(rp, Obj):
            add("Repair alternatives not empty", bool(rp.get("alternatives")))
    if "CN_evidence" in keys:
        ce = rec.get("CN_evidence")
        if isinstance(ce, Obj):
            for block in ("total", "spacer"):
                blk = ce.get(block)
                if isinstance(blk, Obj):
                    add(f"CN_evidence {block} gate", named(blk.get("gate")))
            if isinstance(ce.get("total"), Obj):
                add("CN_evidence cn_source", named(ce.get("total").get("cn_source")))
        else:
            add("CN_evidence", "null")
    if "Structure_vote" in keys:
        sv = rec.get("Structure_vote")
        if isinstance(sv, Obj):
            add("Structure_vote tag_source", named(sv.get("tag_source")))
            if sv.get("mismatch") is True:
                zero[ZERO[1]].append(where)
        else:
            add("Structure_vote", "null")


def cmd_compare(a):
    sets, settings = a.sets.split(","), a.settings.split(",")
    new_keys = [k for k in a.new_keys.split(",") if k]
    if any(k not in NEW_KEYS for k in new_keys) or new_keys != [k for k in NEW_KEYS if k in new_keys]:
        raise SystemExit(f"--new-keys must be keys of {NEW_KEYS}, in that order")
    todo = grid(sets, settings, a.s_dir or "-", a.s_part, a.t_bam)
    L, fail = [], []

    def say(s=""):
        L.append(s)

    say(f"comparison: old = {a.old}, new = {a.new}")
    say(f"expected stamps: old \"{a.old_stamp}\", new \"{a.new_stamp}\"; expected new keys: {new_keys or 'none'}")
    say(f"sets {sets}, settings {settings}" + (f", part of S: {a.s_part}" if a.s_part else ""))
    # the two binaries
    man = []
    for d in (a.old, a.new):
        p = os.path.join(d, "MANIFEST.json")
        man.append(json.loads(read_bytes(p)) if os.path.exists(p) else None)
    if os.path.realpath(a.old) == os.path.realpath(a.new):
        fail.append("old and new name the same folder")
    if None in man or not all(m["complete"] for m in man):
        fail.append("a build has no complete run folder (MANIFEST.json)")
    else:
        if man[0].get("label") == man[1].get("label"):
            fail.append(f"both folders carry the label {man[0].get('label')}")
        for m, which in zip(man, ("old", "new")):
            # amendment 1 of the plan: a folder run on all of S (no part) covers any part; only the part's runs are read
            if not (set(sets) <= set(m.get("sets", ())) and set(settings) <= set(m.get("settings", ()))
                    and (m.get("s part") == a.s_part or m.get("s part") is None or "S" not in sets)):
                fail.append(f"the {which} folder was run on other sets, settings or another part of S than this comparison names")
        h_old, h_new = man[0]["binary sha256"], man[1]["binary sha256"]
        say(f"binaries (SHA-256): old {h_old[:16]} ({man[0]['version text']}), new {h_new[:16]} ({man[1]['version text']})")
        if a.same_binary:
            if h_old != h_new or os.path.abspath(a.old) == os.path.abspath(a.new):
                fail.append("one binary run twice: the hashes must be equal and the two folders must be two folders")
        elif a.old_stamp != a.new_stamp:
            if h_old == h_new:
                fail.append("the expected stamps differ, so the binaries must differ; they have the same hash")
        else:
            say(f"same expected stamp, two builds: the hashes are {'equal' if h_old == h_new else 'different'} (written down only)")
    for stamp in (a.old_stamp, a.new_stamp):
        if stamp == "unknown":
            fail.append("an expected stamp of unknown is never accepted")
    if len(todo) != a.expect:
        fail.append(f"the grid has {len(todo)} runs; the plan gives {a.expect} for this step")

    differing, both_fail, compared, identical = [], [], 0, 0
    paths = Paths()
    zero = collections.OrderedDict((k, []) for k in ZERO)
    state = {"null genotypes seen": 0}
    for set_, setting, name, _bam in todo:
        d_old, d_new = (os.path.join(d, set_, setting, name) for d in (a.old, a.new))
        probs, r_old, r_new = compare_one(d_old, d_new, name, a.old_stamp, a.new_stamp, new_keys)
        compared += 1
        if probs:
            differing.append((set_, setting, name, probs))
        else:
            identical += 1
        if all(exit_of(d) not in (None, "0") for d in (d_old, d_new)):
            both_fail.append((set_, setting, name))
        if r_new is not None:
            path_counts(paths, set_, setting, name, r_new, zero, state)

    say()
    say(f"runs compared: {compared} (the plan gives {a.expect}); identical: {identical}; differing: {len(differing)}")
    say(f"runs where both builds end with an exit status other than 0: {len(both_fail)}"
        + (": " + ", ".join(f"{s}/{t}/{n}" for s, t, n in both_fail[:40]) if both_fail else ""))
    if any(s == "B" for s, _t, _n in both_fail):
        fail.append("a benchmark file fails in both builds (expected 0; this goes to the owner)")
    if differing:
        fail.append(f"{len(differing)} runs differ")
        say()
        say("differing runs (set/setting/name, then what differs):")
        files = collections.Counter((s, n) for s, _t, n, _p in differing)
        say(f"  distinct files that differ: {len(files)} "
            f"(B {sum(1 for s, _n in files if s == 'B')}, S {sum(1 for s, _n in files if s == 'S')}, T {sum(1 for s, _n in files if s == 'T')})")
        kinds = collections.Counter(p.split(":")[0] for _s, _t, _n, probs in differing for p in probs)
        for k, n in kinds.most_common():
            say(f"  {n:6d} x {k}")
        for s, t, n, probs in differing[:a.max_listed]:
            say(f"  {s}/{t}/{n}: " + "; ".join(probs[:12]))
        if len(differing) > a.max_listed:
            say(f"  ... and {len(differing) - a.max_listed} more runs (not listed)")
    # the counts that must be 0
    say()
    say("counts that must be 0:")
    for what, where in zero.items():
        applies = ("No_call" in new_keys) if "No_call" in what else ("Structure_vote" in new_keys) if "Structure_vote" in what else True
        if not applies:
            say(f"  {what}: not counted at this step (the key is not expected yet)")
            continue
        say(f"  {what}: {len(where)}" + (": " + ", ".join(f"{s}/{t}/{n}" for s, t, n in where[:20]) if where else ""))
        if where:
            fail.append(f"{what}: {len(where)} (must be 0; this goes to the owner)")
    if "No_call" in new_keys:
        say(f"  records with a null Genotype seen by the No_call check: {state['null genotypes seen']}")
        if state["null genotypes seen"] == 0:
            fail.append("the No_call check saw no record with a null Genotype, so it has shown nothing")
    # the path counts
    say()
    say("path counts in the new build's records (runs per set and setting; then distinct files per set):")
    for key in sorted(paths.runs):
        runs = ", ".join(f"{s}{t}:{n}" for (s, t), n in sorted(paths.runs[key].items()))
        files = ", ".join(f"{s}:{len(v)}" for s, v in sorted(paths.files[key].items()))
        say(f"  {key[0]} = {key[1]}: runs [{runs}]; files [{files}]")
    say()
    note = f"; NOTE: {len(both_fail)} runs end with an exit status other than 0 in both builds (listed above)" if both_fail else ""
    say("RESULT: " + ("no difference; every count that must be 0 is 0" + note if not fail else "FAILED: " + " | ".join(fail)))
    text = "\n".join(L) + "\n"
    if a.report:
        os.makedirs(os.path.dirname(os.path.abspath(a.report)), exist_ok=True)
        with open(a.report, "w") as fh:
            fh.write(text)
    sys.stdout.write(text)
    return 1 if fail else 0


def cmd_clean(a):
    """Delete one output folder of `run`. Refuses anything that is not such a folder directly under OUT_ROOTS."""
    d = os.path.realpath(a.out)
    if not (os.path.dirname(d) in OUT_ROOTS and os.path.isfile(os.path.join(d, "MANIFEST.json"))):
        raise SystemExit(f"refused: {d} is not an output folder of `run` directly under one of {OUT_ROOTS}")
    shutil.rmtree(d)
    print(f"deleted {d}")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("run", "compare", "grid"):
        p = sub.add_parser(name)
        p.add_argument("--sets", default="B,S")
        p.add_argument("--settings", default="1,2,3,4,5,6")
        p.add_argument("--s-dir")
        p.add_argument("--s-part")
        p.add_argument("--t-bam")
    r = sub.choices["run"]
    r.add_argument("--bin", required=True)
    r.add_argument("--label", required=True)
    r.add_argument("--out", required=True)
    r.add_argument("--workers", type=int, default=8)
    c = sub.choices["compare"]
    c.add_argument("--old", required=True)
    c.add_argument("--new", required=True)
    c.add_argument("--old-stamp", required=True)
    c.add_argument("--new-stamp", required=True)
    c.add_argument("--new-keys", required=True, help="the expected new keys in order, comma separated; '' for none")
    c.add_argument("--expect", type=int, required=True, help="the number of runs the plan gives for this step")
    c.add_argument("--report")
    c.add_argument("--same-binary", action="store_true")
    c.add_argument("--max-listed", type=int, default=60)
    sub.choices["grid"].add_argument("--must-exist", action="store_true")
    k = sub.add_parser("clean")
    k.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "run":
        return cmd_run(a)
    if a.cmd == "grid":
        todo = grid(a.sets.split(","), a.settings.split(","), a.s_dir or "-", a.s_part, a.t_bam)
        if a.must_exist:
            missing_files(todo)
        print(len(todo))
        return 0
    if a.cmd == "clean":
        return cmd_clean(a)
    return cmd_compare(a)


if __name__ == "__main__":
    sys.exit(main())
