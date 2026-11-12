"""Rehearsal of the run steps of analysis.py (`--arm ref` S3, `--arm test` S4, `--s5` S5) on a MADE-UP cohort.

MADE-UP DATA ONLY: every BAM is written here by `madeup_cohort.write_locus_sample` into a pytest temp dir; `thin.json`
and `in_use.tsv` are written by the test (made-up q_s, some below 1); every repository is a throw-away git repository
in a pytest temp dir that mirrors the layout of the real one (stand-ins for the plan, the code and the tests; the real
site file, because `noise_counts` and `gene_blind` must agree on it). The commands run as subprocesses with
`--repo <temp repo>` and `--noise-counts <the built example binary>`; no test passes the real repository root (the
guard `_guard` refuses it) and no test runs a state-changing git command on the real repository.
"""
import csv
import functools
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import types
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np
import pytest

import analysis
import lock
import madeup_cohort as mc
from helpers import CRATE_DIR, SITE_FILE, ZN_DIR
from test_lock import _clean_env, _commit, _git, _guard, _init, _real_repo_untouched, _write  # noqa: F401 (fixture applies here)

ANALYSIS_PY = ZN_DIR / "analysis.py"
LOCK_PY = ZN_DIR / "lock.py"
GENE_BLIND_PY = ZN_DIR / "gene_blind.py"
BED = CRATE_DIR / "data" / "CYP2D6_region_38.bed"   # read only: the 50 control windows of gene_blind.py s2a
JOBS = 8

REF_IDS = [f"XR{i:02d}" for i in range(1, 21)]
TEST_IDS = [f"XT{i:02d}" for i in range(1, 17)]
POS_IDS = [f"XP{i:02d}" for i in range(1, 16)]
ASIDE = "XT16"                       # set aside by (made-up) A1: in_use 0, its BAM path does not exist
TEST_IN_USE = [s for s in TEST_IDS if s != ASIDE]
ALL_IDS = REF_IDS + TEST_IDS + POS_IDS
CARRIERS = [("XR03", "A"), ("XR03", "E"), ("XT05", "D29"), ("XR09", "C_T")]
PLANTED = ["XT02", "XT07", "XT11"]   # a D6 deficit (D6 locus at half depth) over sites 9-73 (segments of B and C)
ZERO_E = ["XR06", "XT06"]            # no read over sites 74-96 at either locus: cell E has no voter (n = 0)
COHORT_SEED = 7100                   # sample i of the list ALL_IDS uses seed COHORT_SEED + i (variants add 1000s)
Q_SEED = 20261114
WIDE_SEED = 20261115                 # the per-sample D6 share offsets of the "wide" REF samples (K_ref empty)
LOW_E_DEPTH = 0.5                    # the M5 cohort: sites 3-73 at half depth, sites 74-116 at full depth (U_max finite)

PLAN_REL = "docs/superpowers/plans/2026-11-11-zone-noise.md"
CODE_REL = ["cyrius-rs/examples/noise_counts.rs", "cyrius-rs/examples/noise_madeup.rs", "experiments/zone-noise/analysis.py",
            "experiments/zone-noise/lock.py", "experiments/zone-noise/gene_blind.py"]
ZN = "experiments/zone-noise"
LABELLED_BLOCKS = ["Q1", "cells", "Q2", "Q3", "Q4", "Q5", "B0", "R5", "R6", "R7", "R8", "R10", "pass_gate", "ends",
                   "binomial_prediction"]
LABEL_KEYS = {"exploratory", "exploratory_reason", "no_result", "verdict_withheld"}
PER_SAMPLE_KEYS = {"k", "n", "k_a", "n_a", "k_b", "n_b", "k_plant", "n_plant", "n_gb", "ratios", "pi", "z", "z_w",
                   "z_prime", "abs_dev", "index"}


# ---------------------------------------------------------------- the made-up world (built once per module)

def _tsv(path, columns, rows):
    with open(path, "w", newline="\n") as fh:
        fh.write("".join("\t".join(str(x) for x in r) + "\n" for r in [columns] + rows))


@pytest.fixture(scope="module")
def world(tmp_path_factory, example_bins):
    base = tmp_path_factory.mktemp("arms")
    layout = mc.locus_layout(SITE_FILE)
    rng = np.random.default_rng(Q_SEED)
    q = {s: (1.0 if i % 4 == 0 else float(rng.uniform(0.6, 0.95))) for i, s in enumerate(ALL_IDS)}
    dirs = {name: base / name for name in ("bams", "flip", "mirror", "low", "low_e", "wide", "planted", "zero", "noindex")}
    for d in dirs.values():
        d.mkdir()
    seed = {s: COHORT_SEED + i for i, s in enumerate(ALL_IDS)}
    # the main BAMs also carry the 50 control windows of the bed at depth round(30/q) (gene_blind.py s2a measures it)
    # and a made-up caller JSON (Total_CN_raw 4.0 plain, 3.0 positive; 5.0 for ASIDE, which A1 then sets aside)
    ctl = {s: int(round(30.0 / q[s])) for s in ALL_IDS}
    built = 0
    for s in REF_IDS + TEST_IDS:
        mc.write_locus_sample(dirs["bams"], s, layout=layout, seed=seed[s], q=q[s], control_bed=BED, control_depth=ctl[s])
        mc.write_json(dirs["bams"] / f"{s}.json", s, 5.0 if s == ASIDE else 4.0)
        built += 1
    for s in POS_IDS:
        mc.write_locus_sample(dirs["bams"], s, layout=layout, seed=seed[s], q=q[s], d6_scale=0.5, control_bed=BED,
                              control_depth=ctl[s])
        mc.write_json(dirs["bams"] / f"{s}.json", s, 3.0)
        mc.write_locus_sample(dirs["flip"], s, layout=layout, seed=seed[s] + 1000, q=q[s], d7_scale=0.5)
        built += 2
    wide = np.random.default_rng(WIDE_SEED).uniform(-0.15, 0.15, len(REF_IDS))
    for i, s in enumerate(REF_IDS):
        mc.write_locus_sample(dirs["mirror"], s, layout=layout, seed=seed[s] + 2000, q=q[s], mirror=True)
        mc.write_locus_sample(dirs["low"], s, layout=layout, seed=seed[s] + 3000, q=q[s], depth=0.3)
        mc.write_locus_sample(dirs["low_e"], s, layout=layout, seed=seed[s] + 5000, q=q[s], depth=LOW_E_DEPTH,
                              segment_depth={j: 1.0 / LOW_E_DEPTH for j in (4, 5, 6)})
        mc.write_locus_sample(dirs["wide"], s, layout=layout, seed=seed[s] + 6000, q=q[s], d6_scale=1.0 + wide[i],
                              d7_scale=1.0 - wide[i])
        built += 4
    for s in PLANTED:
        mc.write_locus_sample(dirs["planted"], s, layout=layout, seed=seed[s], q=q[s],
                              d6_segment_scale={j: 0.5 for j in mc.BC_SEGMENTS})
        built += 1
    for s in ZERO_E:
        mc.write_locus_sample(dirs["zero"], s, layout=layout, seed=seed[s] + 4000, q=q[s], zero_segments=mc.ZERO_E_SEGMENTS)
        built += 1
    shutil.copy(dirs["bams"] / "XT08.bam", dirs["noindex"] / "XT08.bam")  # the same BAM without an index file
    assert built == 21 + 15 + 30 + 80 + 3 + 2

    def cohort(name, ref_dir="bams", pos_dir="bams", test=None):
        """test: None -> TEST rows point to paths that do not exist; else {sample: path}."""
        rows = []
        for s in REF_IDS:
            rows.append([s, f"{dirs[ref_dir]}/{s}.bam", f"{dirs[ref_dir]}/{s}.json"])
        for s in TEST_IDS:
            path = (test or {}).get(s, f"{base}/no_such_dir/{s}.bam")
            js = f"{dirs['bams']}/{s}.json" if test and s in test else f"{base}/no_such_dir/{s}.json"
            rows.append([s, path, js])
        for s in POS_IDS:
            rows.append([s, f"{dirs[pos_dir]}/{s}.bam", f"{dirs[pos_dir]}/{s}.json"])
        p = base / name
        _tsv(p, ["sample", "bam", "json"], rows)
        return p

    test_paths = {s: f"{dirs['bams']}/{s}.bam" for s in TEST_IN_USE}
    w = types.SimpleNamespace(base=base, dirs=dirs, q=q, bins=example_bins, layout=layout, ctl=ctl)
    w.cohort_s3 = cohort("cohort_s3.tsv")
    w.cohort_full = cohort("cohort_full.tsv", test=test_paths)
    w.cohort_all = cohort("cohort_all.tsv", test={s: f"{dirs['bams']}/{s}.bam" for s in TEST_IDS})  # S2a: every BAM
    w.cohort_flip = cohort("cohort_flip.tsv", pos_dir="flip")
    w.cohort_mirror = cohort("cohort_mirror.tsv", ref_dir="mirror")
    w.cohort_low = cohort("cohort_low.tsv", ref_dir="low")
    w.cohort_low_e = cohort("cohort_low_e.tsv", ref_dir="low_e")
    w.cohort_wide = cohort("cohort_wide.tsv", ref_dir="wide", test=test_paths)
    w.cohort_noindex = cohort("cohort_noindex.tsv", test={**test_paths, "XT08": f"{dirs['noindex']}/XT08.bam"})
    w.cohort_planted = cohort("cohort_planted.tsv", test={**test_paths, **{s: f"{dirs['planted']}/{s}.bam" for s in PLANTED}})
    trunc = base / "trunc"
    trunc.mkdir()
    data = (dirs["bams"] / "XT03.bam").read_bytes()
    (trunc / "XT03.bam").write_bytes(data[: len(data) // 2])  # a BAM that breaks off in the middle
    shutil.copy(dirs["bams"] / "XT03.bam.bai", trunc / "XT03.bam.bai")
    w.cohort_trunc = cohort("cohort_trunc.tsv", test={**test_paths, "XT03": str(trunc / "XT03.bam")})
    w.cohort_missing = cohort("cohort_missing.tsv", test={**test_paths, "XT04": f"{base}/no_such_dir/XT04.bam"})
    w.cohort_zero_test = cohort("cohort_zero_test.tsv", test={**test_paths, "XT06": f"{dirs['zero']}/XT06.bam"})
    zero_ref = base / "cohort_zero_ref.tsv"
    _tsv(zero_ref, ["sample", "bam", "json"],
         [[s, f"{dirs['zero' if s == 'XR06' else 'bams']}/{s}.bam", "-"] for s in REF_IDS + POS_IDS]
         + [[s, f"{base}/no_such_dir/{s}.bam", "-"] for s in TEST_IDS])
    w.cohort_zero_ref = zero_ref
    w.positives = base / "positives.tsv"
    _tsv(w.positives, ["sample"], [[s] for s in POS_IDS])
    w.split_text = "".join("\t".join(r) + "\n" for r in [["sample", "superpop", "unit", "half"]]
                           + [[s, "MADEUP", s, "REF"] for s in REF_IDS] + [[s, "MADEUP", s, "TEST"] for s in TEST_IDS])
    w.carriers_text = "".join("\t".join(r) + "\n" for r in [["sample", "cell"]] + [list(c) for c in CARRIERS])

    def s2a(name, pos_in_use):
        """A hand-written S2a output dir (made-up q_s): thin.json, in_use.tsv, and stand-ins of s2a_checks.json (no
        stop) and gb_s2a.tsv. The real `gene_blind.py s2a` command is run by the tests of F3 below."""
        d = base / name
        d.mkdir()
        thin = {s: {"D_s": 30.0 / q[s], "q_s": q[s]} for s in ALL_IDS}
        (d / "thin.json").write_text(json.dumps(thin, sort_keys=True) + "\n")
        rows = [[s, "plain", "REF", 1, "-"] for s in REF_IDS]
        rows += [[s, "plain", "TEST", 0 if s == ASIDE else 1, "A1: made-up" if s == ASIDE else "-"] for s in TEST_IDS]
        rows += [[s, "positive", "-", 1 if s in pos_in_use else 0, "-" if s in pos_in_use else "A1: made-up"] for s in POS_IDS]
        _tsv(d / "in_use.tsv", ["sample", "role", "half", "in_use", "reason"], rows)
        (d / "s2a_checks.json").write_text(json.dumps({c: {"stop": []} for c in ("A1", "A2", "A3", "A8")}, sort_keys=True) + "\n")
        _tsv(d / "gb_s2a.tsv", ["sample", "note"], [["-", "made-up stand-in"]])
        return d

    w.s2a = s2a("s2a", POS_IDS)
    w.s2a_14 = s2a("s2a_14", POS_IDS[:14])
    print(f"ARMS world: {built} made-up BAMs written (REF {len(REF_IDS)}, TEST {len(TEST_IN_USE)} in use + 1 set aside, "
          f"POS {len(POS_IDS)}, with control windows and caller JSONs; flipped POS {len(POS_IDS)}, mirrored REF "
          f"{len(REF_IDS)}, low-depth REF {len(REF_IDS)}, low-depth REF with full depth from site 74 {len(REF_IDS)}, wide REF "
          f"{len(REF_IDS)}, planted TEST {len(PLANTED)}, zero reads in cell E {len(ZERO_E)}); q_s below 1 for "
          f"{sum(v < 1 for v in q.values())} of {len(q)} samples")
    return w


# ---------------------------------------------------------------- throw-away repositories and the commands

def make_repo(path, w):
    """A temp repository with the layout of the real one: `plan:` and `code:` commits of stand-ins (the real site file)."""
    _init(path)
    _write(path, ".gitattributes", "* text=auto\n")
    _write(path, ".gitignore", "__pycache__/\ntarget/\n")
    _write(path, PLAN_REL, "# plan stand-in\n")
    _write(path, lock.SPLIT, w.split_text)
    _write(path, lock.CARRIERS, w.carriers_text)
    for rel in ("cyrius-rs/src/x.rs", "cyrius-rs/Cargo.toml", "cyrius-rs/Cargo.lock"):
        _write(path, rel, f"stand-in {rel}\n")
    _write(path, analysis.SITE_FILE_REL, SITE_FILE.read_text())
    _commit(path, "plan: stand-in plan")
    for rel in CODE_REL + [f"{ZN}/tests/test_a.py"]:
        _write(path, rel, f"# stand-in {rel}\n")
    _commit(path, "code: stand-in code")
    return path


def run_py(script, *args, cwd):
    args = [str(a) for a in args]
    _guard(args[args.index("--repo") + 1])
    return subprocess.run([sys.executable, str(script), *args], capture_output=True, text=True, env=_clean_env(), cwd=str(cwd))


def s3(w, repo, run_dir, cohort, s2a=None, extra=()):
    return run_py(ANALYSIS_PY, "--arm", "ref", "--repo", repo, "--cohort", cohort, "--positives", w.positives,
                  "--s2a-dir", s2a or w.s2a, "--run-dir", run_dir, "--jobs", JOBS, "--noise-counts", w.bins["noise_counts"],
                  *extra, cwd=w.base)


def s4(w, repo, run_dir, cohort, binary=None, extra=()):
    """--arm test; binary None: the default (the copy of the S3 binary saved in the run dir)."""
    extra = (("--noise-counts", binary) if binary else ()) + tuple(extra)
    return run_py(ANALYSIS_PY, "--arm", "test", "--repo", repo, "--cohort", cohort, "--run-dir", run_dir, "--jobs", JOBS,
                  *extra, cwd=w.base)


def ns(repo, run_dir, cohort=None, **kw):
    """The argparse namespace of analysis.main for an in-process call (temp repositories only)."""
    _guard(repo)
    d = dict(repo=str(repo), cohort=str(cohort) if cohort else None, positives=None, s2a_dir=None, run_dir=str(run_dir),
             jobs=JOBS, split=None, carriers=None, site_file=None, out_dir=None, noise_counts=None, restart=False, s5=False,
             s3_stops_accepted=None, keep_s3_binary=False, smoke_count=False)
    d.update(kw)
    return types.SimpleNamespace(**d)


def run_s2a(w, out_dir, cohort, extra=()):
    """The REAL `gene_blind.py s2a` command on made-up BAMs (split and positives of the temp world)."""
    split = w.base / "split_s2a.tsv"
    if not split.exists():
        split.write_text(w.split_text)
    return subprocess.run([sys.executable, str(GENE_BLIND_PY), "s2a", "--cohort", str(cohort), "--split", str(split),
                           "--positives", str(w.positives), "--site-file", str(SITE_FILE), "--bed", str(BED),
                           "--out-dir", str(out_dir), "--jobs", str(JOBS), *extra],
                          capture_output=True, text=True, env=_clean_env(), cwd=str(w.base))


def run_hashes(path):
    return lock.parse_run_hashes(path)


def label_problems(res, exploratory, no_result, withheld):
    """(problems, blocks checked): every block of LABELLED_BLOCKS (the list of the brief, written here, not taken from
    analysis.py) must carry the three labels with the expected truth values, equal to the `status` object."""
    st = res["status"]
    problems = []
    if (st["exploratory"], bool(st["no_result"]), bool(st["verdict_withheld"])) != (exploratory, no_result, withheld):
        problems.append(f"status: {st['exploratory']}, {st['no_result']}, {st['verdict_withheld']}")
    checked = 0
    for b in LABELLED_BLOCKS:
        checked += 1
        blk = res.get(b)
        if not isinstance(blk, dict) or not (LABEL_KEYS | {"value"}) <= set(blk):
            problems.append(f"{b}: labels missing")
            continue
        if blk["exploratory"] is not exploratory or (exploratory and not blk["exploratory_reason"]):
            problems.append(f"{b}: exploratory {blk['exploratory']!r}")
        if bool(blk["no_result"]) != no_result or blk["no_result"] != st["no_result"]:
            problems.append(f"{b}: no_result {blk['no_result']!r}")
        if bool(blk["verdict_withheld"]) != withheld or blk["verdict_withheld"] != st["verdict_withheld"]:
            problems.append(f"{b}: verdict_withheld {blk['verdict_withheld']!r}")
    return problems, checked


def s5(w, repo, run_dir):
    return run_py(ANALYSIS_PY, "--s5", "--repo", repo, "--run-dir", run_dir, cwd=w.base)


def freeze(w, repo):
    r = run_py(LOCK_PY, "make", "--repo", repo, cwd=w.base)
    assert r.returncode == 0, r.stdout + r.stderr
    return _commit(repo, "freeze: reference half (made-up rehearsal)")


def copy_state(src, dst):
    """Copy a (repo, run_dir) pair to a new place."""
    shutil.copytree(src[0], dst / "repo", symlinks=True)
    shutil.copytree(src[1], dst / "run", symlinks=True)
    _guard(dst / "repo")
    return dst / "repo", dst / "run"


def stops(stdout):
    return [ln for ln in stdout.splitlines() if ln.startswith("STOP: ")]


def ledger_lines(repo):
    return (Path(repo) / lock.LEDGER).read_text().splitlines()


def dir_snapshot(d):
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(Path(d).iterdir()) if p.is_file()}


def per_sample_violations(obj, group_sizes, ids):
    """Where a results JSON could carry a per-sample number: (violations, nodes checked). A violation is
    (1) a key of PER_SAMPLE_KEYS (k, n, n_gb, ratios, pi, z, ...) whose value is a list or an object (a value per
        sample; a scalar such as the number of K_ref rows `k` of Q5 is a cohort-level number);
    (2) a list of numbers whose length is the size of a group of samples (20 REF, 15 TEST or POS, 35 pooled);
    (3) an object keyed by a sample ID whose value is a number or holds a number;
    (4) an object that names a sample (a string value equal to a sample ID) and also holds a number (not a boolean)."""
    bad, nodes = [], 0

    def num(x):
        return isinstance(x, (int, float)) and not isinstance(x, bool)

    def walk(x, path):
        nonlocal nodes
        nodes += 1
        if isinstance(x, dict):
            if any(isinstance(v, str) and v in ids for v in x.values()) and any(num(v) for v in x.values()):
                bad.append(f"{path}: an object naming a sample holds a number")
            for k, v in x.items():
                if k in PER_SAMPLE_KEYS and isinstance(v, (list, dict)):
                    bad.append(f"{path}/{k}: per-sample key with a list or object value")
                if k in ids and (num(v) or (isinstance(v, (list, dict)) and any(
                        num(e) for e in (v.values() if isinstance(v, dict) else v)))):
                    bad.append(f"{path}/{k}: number keyed by a sample ID")
                walk(v, f"{path}/{k}")
        elif isinstance(x, list):
            if x and all(num(e) for e in x) and len(x) in group_sizes:
                bad.append(f"{path}: list of {len(x)} numbers (a group size)")
            for i, e in enumerate(x):
                walk(e, f"{path}[{i}]")
    walk(obj, "")
    return bad, nodes


# ---------------------------------------------------------------- S3 healthy and the frozen state

@pytest.fixture(scope="module")
def healthy(world, tmp_path_factory):
    base = tmp_path_factory.mktemp("healthy")
    repo = make_repo(base / "repo", world)
    run_dir = base / "run"
    r = s3(world, repo, run_dir, world.cohort_s3)
    return types.SimpleNamespace(repo=repo, run=run_dir, r=r, out=repo / ZN)


@pytest.fixture(scope="module")
def frozen(world, healthy, tmp_path_factory):
    """The healthy S3 state after `lock.py make` and a `freeze:` commit (copy; the healthy state stays unfrozen)."""
    assert healthy.r.returncode == 0, healthy.r.stdout + healthy.r.stderr
    repo, run = copy_state((healthy.repo, healthy.run), tmp_path_factory.mktemp("frozen"))
    freeze(world, repo)
    assert lock.check(repo).ok
    return repo, run


@pytest.fixture(scope="module")
def stopped(world, tmp_path_factory):
    """An S3 state that ended in a stop (R2: positives built the other way round); not frozen."""
    base = tmp_path_factory.mktemp("stopped")
    repo = make_repo(base / "repo", world)
    run_dir = base / "run"
    r = s3(world, repo, run_dir, world.cohort_flip)
    return types.SimpleNamespace(repo=repo, run=run_dir, r=r, out=repo / ZN)


def test_s3_healthy(world, healthy):
    r = healthy.r
    assert r.returncode == 0, r.stdout + r.stderr
    out = r.stdout.splitlines()
    for f in ("flips.json", "ref_results.json", "thin.json", "run_hashes.tsv"):
        assert (healthy.out / f).is_file(), f
    assert (healthy.out / "thin.json").read_bytes() == (world.s2a / "thin.json").read_bytes()
    rr = json.loads((healthy.out / "ref_results.json").read_text())
    res = rr["results"]
    cells = analysis.CELL_ORDER
    r3_alive = sum(res["R3"][c]["alive"] for c in cells)
    r5_alive = sum(res["R5"][c]["verdict"] != "lower tripwire" for c in cells)
    trip_quiet = sum(not res["tripwire"][c]["fires"] for c in cells)
    assert (r3_alive, r5_alive, trip_quiet) == (9, 9, 9), (r3_alive, r5_alive, trip_quiet)
    assert res["R4"] == {"differing_pairs": 0, "pairs_checked": (20 + 15) * 9 * 2}
    assert "S3 R2 sign gate: A -, B_T -, C_T -, D43 -" in out
    assert rr["results"]["R2"]["signs"] == {"A": "-", "B_T": "-", "C_T": "-", "D43": "-"}
    assert res["K_ref"]["rows"], "K_ref is empty in the healthy cohort"
    assert res["M5_rerun"]["all_inside"] and res["M5_rerun"]["n_inside"] == 11, res["M5_rerun"]
    assert stops(r.stdout) == [] and rr["stops"] == [] and rr["restarts"] == 0
    assert rr["groups"] == {"REF": REF_IDS, "TEST": TEST_IN_USE, "POS": POS_IDS}
    # no TEST BAM is opened: the cohort table's TEST paths do not exist, and nothing of TEST is in the run dir
    test_paths = [row["bam"] for row in csv.DictReader(open(world.cohort_s3), delimiter="\t") if row["sample"] in TEST_IDS]
    assert len(test_paths) == 16 and not any(os.path.exists(p) for p in test_paths)
    names = sorted(p.name for p in healthy.run.iterdir())
    assert names == sorted([f"{s}.names.json.gz" for s in REF_IDS + POS_IDS]
                           + ["tables_ref.tsv", "extras_ref.tsv", "noise_counts.bin"]), names
    # the binary used is saved in the run dir; its sha256 is in ref_results.json and in a REF row of run_hashes.tsv
    bin_sha = hashlib.sha256((healthy.run / "noise_counts.bin").read_bytes()).hexdigest()
    built_sha = hashlib.sha256(Path(world.bins["noise_counts"]).read_bytes()).hexdigest()
    assert bin_sha == built_sha == rr["sha256"]["noise_counts"]
    assert os.access(healthy.run / "noise_counts.bin", os.X_OK)
    rows = run_hashes(healthy.out / "run_hashes.tsv")
    assert len(rows) == 35 + 3 and sorted({r_[1] for r_ in rows}) == ["POS", "REF"]
    assert ["-", "REF", "noise_counts.bin", bin_sha] in rows
    # no per-sample number on stdout or in ref_results.json
    on_stdout = [s for s in ALL_IDS if s in r.stdout]
    assert on_stdout == [], on_stdout
    bad, nodes = per_sample_violations(rr, {20, 15, 35}, set(ALL_IDS))
    assert bad == [], bad[:10]
    assert nodes > 500
    # F9: provenance (recorded only); F3: the sha256 of the S2a files and S2a's (empty) stop list
    head = _git(healthy.repo, "rev-parse", "HEAD").stdout.strip()
    assert (rr["git_head"], rr["git_status_clean"]) == (head, True), (rr.get("git_head"), rr.get("git_status_clean"))
    want_s2a = {f: hashlib.sha256((world.s2a / f).read_bytes()).hexdigest() for f in ("in_use.tsv", "s2a_checks.json", "gb_s2a.tsv")}
    assert rr["s2a"] == {"sha256": want_s2a, "stops": []}, rr.get("s2a")
    print(f"ARMS S3 healthy: exit 0; R3 alive {r3_alive}/9, R5 not below lo {r5_alive}/9, tripwire quiet {trip_quiet}/9, "
          f"R4 0 of {res['R4']['pairs_checked']} pairs; signs {''.join(rr['results']['R2']['signs'].values())}; "
          f"K_ref {res['K_ref']['rows']}; M5 {res['M5_rerun']['n_inside']}/11 inside; {len(test_paths)} TEST paths absent, "
          f"0 TEST files in the run dir; binary saved (sha256 {bin_sha[:12]} in ref_results and run_hashes); run_hashes rows "
          f"{len(rows)}; per-sample check: {nodes} JSON nodes, 0 violations, 0 of {len(ALL_IDS)} IDs on stdout; git HEAD and "
          f"clean tree recorded; 3 S2a sha256 values recorded")


def test_per_sample_check_can_fail(healthy):
    """The per-sample check of the results files catches each kind of per-sample number planted into a copy of
    ref_results.json (and the unstripped R3 output, which carries the ratios)."""
    rr = json.loads((healthy.out / "ref_results.json").read_text())
    ids = set(ALL_IDS)
    raw_r3 = analysis.r3_check([200.0] * 20, [201.0] * 20, [False] * 20)
    plants = {
        "R3 with its ratios": {"R3": raw_r3},
        "a list of 20 numbers": {"x": list(range(20))},
        "a number keyed by an ID": {"x": {"XR01": 3}},
        "an object naming a sample with a number": {"top": [{"id": "XT02", "dev": 2.5}]},
        "k as a vector": {"k": {"A": [1, 2]}},
    }
    caught = {}
    for name, extra in plants.items():
        doc = json.loads(json.dumps(rr))
        doc["results"]["planted"] = extra
        bad, _ = per_sample_violations(doc, {20, 15, 35}, ids)
        caught[name] = len(bad)
    print(f"ARMS per-sample check: {len(plants)} planted kinds, violations found per kind {caught}")
    assert len(plants) == 5 and all(v >= 1 for v in caught.values()), caught


# ---------------------------------------------------------------- E7: flips from n alone

def test_e7_flips_from_n_only(healthy, tmp_path):
    src = healthy.run / "tables_ref.tsv"
    lines = src.read_text().splitlines()
    header = lines[0].split("\t")
    k_cols = [header.index(c) for c in ("k", "k_a", "k_b", "k_plant")]
    doctored = [lines[0]]
    for ln in lines[1:]:
        f = ln.split("\t")
        for i in k_cols:
            f[i] = "not-a-number"
        doctored.append("\t".join(f))
    bad = tmp_path / "tables_ref.tsv"
    bad.write_text("\n".join(doctored) + "\n")
    with pytest.raises(ValueError):
        analysis.read_tables(bad)  # the full parser cannot read this table: its k columns are not numbers
    got = analysis.dump_json(analysis.flips_from_tables(bad))
    want = (healthy.out / "flips.json").read_bytes()
    rows = len(doctored) - 1
    print(f"ARMS E7: n-only reader on {rows} rows whose {len(k_cols)} k columns are not numbers; flips.json byte-identical "
          f"to the full run's ({len(want)} bytes): {got == want}")
    assert got == want
    assert rows == (20 + 15) * 2 * 9


# ---------------------------------------------------------------- S3 stops

def _s3_stop_case(world, tmp_path, cohort, s2a=None):
    repo = make_repo(tmp_path / "repo", world)
    r = s3(world, repo, tmp_path / "run", cohort, s2a=s2a)
    return repo, r


def test_s3_stop_sign_gate(stopped):
    r = stopped.r
    st = stops(r.stdout)
    rr = json.loads((stopped.out / "ref_results.json").read_text())  # results are written before the stop
    print(f"ARMS S3 stop R2: positives built the other way round (D7 locus at half depth); exit {r.returncode}; "
          f"stop lines {len(st)}: {[ln[:60] for ln in st]}")
    assert r.returncode == 2, r.stdout + r.stderr
    assert st == ["STOP: R2: sign gate: A +, B_T +, C_T +, D43 +: a sign that is not negative (a D6/D7 swap or a wrong "
                  "positive is not ruled out)"], st
    assert rr["results"]["R2"]["signs"] == {"A": "+", "B_T": "+", "C_T": "+", "D43": "+"}
    assert rr["stops"] == st


def test_s3_stop_lower_tripwire(world, tmp_path):
    repo, r = _s3_stop_case(world, tmp_path, world.cohort_mirror)
    st = stops(r.stdout)
    trip = [ln for ln in st if ln.startswith("STOP: lower tripwire: ")]
    rr = json.loads((repo / ZN / "ref_results.json").read_text())
    s_vals = {c: rr["results"]["one_half"][c]["s"] for c in analysis.CELL_ORDER}
    print(f"ARMS S3 stop lower tripwire: mirrored REF (every D6 read has a D7 twin); exit {r.returncode}; tripwire stops in "
          f"{len(trip)} of 9 cells; other stops {len(st) - len(trip)}; s per cell " + ", ".join(f"{c} {v:.2f}" for c, v in s_vals.items()))
    assert r.returncode == 2, r.stdout + r.stderr
    assert len(trip) >= 1
    fired = [c for c in analysis.CELL_ORDER if rr["results"]["tripwire"][c]["fires"]]
    assert len(fired) == len(trip) and all(rr["results"]["tripwire"][c]["value"] < 1.0 for c in fired)
    assert all(f"cell {c}:" in ln for c, ln in zip(fired, trip))


def test_s3_stop_m5(world, tmp_path):
    """REF at half depth over sites 3-73 (full depth from site 74 on, so every U_max stays finite): the M5 rerun with
    this n table leaves bands outside."""
    repo, r = _s3_stop_case(world, tmp_path, world.cohort_low_e)
    st = stops(r.stdout)
    m5 = [ln for ln in st if ln.startswith("STOP: M5: ")]
    rr = json.loads((repo / ZN / "ref_results.json").read_text())
    bands = rr["results"]["M5_rerun"]
    fl = json.loads((repo / ZN / "flips.json").read_text())
    print(f"ARMS S3 stop M5: REF at {LOW_E_DEPTH} x depth over sites 3-73 (n_bar BC {fl['cells']['BC']['n_bar']:.0f}, "
          f"E {fl['cells']['E']['n_bar']:.0f}); exit {r.returncode}; bands inside {bands['n_inside']} of {bands['n_bands']}; "
          f"M5 stop lines {len(m5)}; other stops {len(st) - len(m5)}")
    assert r.returncode == 2, r.stdout + r.stderr
    assert len(m5) == 1 and "Unresolved at lock U1" in m5[0] and "look by the owner" in m5[0]
    assert not bands["all_inside"] and bands["n_bands"] == 11 and bands["n_inside"] < 11
    assert all(isinstance(fl["cells"][c]["u_max"], float) for c in analysis.CELL_ORDER)


def test_flips_non_finite_u_max_unit():
    """F6: a U_max that is not finite (a negative root: n_q10 small against n_bar) raises a clear error naming the
    cell; no NaN reaches flips.json. Same for rho / T4."""
    ok = {c: [200.0, 210.0, 190.0, 205.0, 195.0] for c in analysis.CELL_ORDER}
    analysis.flips(ok)
    cases = {}
    bad = dict(ok, E=[30.0, 31.0, 29.0, 30.0, 8.0])   # n_bar 25.6, n_q10 16.4: 1 + 25.6*(1/144 - 1/16.4) = -0.38
    with pytest.raises(analysis.FlipsError) as e:
        analysis.flips(bad)
    cases["negative root in E"] = str(e.value)
    zero = dict(ok, D43=[0.0] * 5)
    with pytest.raises(analysis.FlipsError) as e2:
        with np.errstate(all="ignore"):
            analysis.flips(zero)
    cases["n = 0 in D43"] = str(e2.value)
    print(f"ARMS flips non-finite: {len(cases)} cases checked: {cases}")
    assert "cell E" in cases["negative root in E"] and "U_max" in cases["negative root in E"]
    assert "cell D43" in cases["n = 0 in D43"]
    assert isinstance(analysis.FlipsError("x"), ValueError) and len(cases) == 2


def test_s3_stop_flips(world, tmp_path):
    """F6 at the arm: REF at 0.3 x depth everywhere gives cell E a negative root in U_max: `STOP: flips: ...`, exit 2,
    no flips.json (no NaN or null in it), ref_results.json written with the stop and results null."""
    repo, r = _s3_stop_case(world, tmp_path, world.cohort_low)
    st = stops(r.stdout)
    fl = [ln for ln in st if ln.startswith("STOP: flips: ")]
    rr = json.loads((repo / ZN / "ref_results.json").read_text())
    print(f"ARMS S3 stop flips: REF at 0.3 x depth; exit {r.returncode}; flips stop lines {len(fl)}: {[ln[:90] for ln in fl]}; "
          f"flips.json written {(repo / ZN / 'flips.json').exists()}; results {rr['results']}; stops in ref_results.json {len(rr['stops'])}")
    assert r.returncode == 2, r.stdout + r.stderr
    assert len(fl) == 1 and "cell E" in fl[0] and rr["stops"] == st
    assert not (repo / ZN / "flips.json").exists() and rr["results"] is None and "flips.json" not in rr["sha256"]
    assert b"NaN" not in (repo / ZN / "ref_results.json").read_bytes()


def test_s2a_real_output_feeds_arm_ref(world, tmp_path):
    """F3: the REAL `gene_blind.py s2a` on the made-up cohort (control windows, caller JSONs; ASIDE has Total_CN_raw 5.0)
    exits 0; its output directory is fed to --arm ref, which runs (exit 0) on the in-use lists S2a wrote, copies
    thin.json byte for byte and records the sha256 of in_use.tsv, s2a_checks.json and gb_s2a.tsv."""
    out = tmp_path / "s2a_out"
    r2a = run_s2a(world, out, world.cohort_all)
    assert r2a.returncode == 0, r2a.stdout + r2a.stderr
    thin = json.loads((out / "thin.json").read_text())
    q_exact = sum(1 for s in ALL_IDS if thin[s]["q_s"] == min(1.0, 30.0 / world.ctl[s]))
    use = {row["sample"]: row for row in csv.DictReader(open(out / "in_use.tsv", newline=""), delimiter="\t")}
    repo = make_repo(tmp_path / "repo", world)
    r = s3(world, repo, tmp_path / "run", world.cohort_s3, s2a=out)
    rr = json.loads((repo / ZN / "ref_results.json").read_text())
    want = {f: hashlib.sha256((out / f).read_bytes()).hexdigest() for f in ("in_use.tsv", "s2a_checks.json", "gb_s2a.tsv")}
    print(f"ARMS S2a real -> S3: gene_blind.py s2a exit {r2a.returncode} on {len(use)} made-up samples (q_s = min(1, 30/D) "
          f"exact for {q_exact}; in use {sum(u['in_use'] == '1' for u in use.values())}; set aside "
          f"{[s for s, u in use.items() if u['in_use'] == '0']}); --arm ref exit {r.returncode}; groups REF "
          f"{len(rr['groups']['REF'])}, TEST {len(rr['groups']['TEST'])}, POS {len(rr['groups']['POS'])}; S2a sha256 recorded "
          f"{rr['s2a']['sha256'] == want}; stops {stops(r.stdout)}")
    assert q_exact == len(ALL_IDS) and len(use) == len(ALL_IDS)
    assert [s for s, u in use.items() if u["in_use"] == "0"] == [ASIDE]
    assert r.returncode == 0, r.stdout + r.stderr
    assert rr["groups"] == {"REF": REF_IDS, "TEST": TEST_IN_USE, "POS": POS_IDS}
    assert rr["s2a"] == {"sha256": want, "stops": []}
    assert (repo / ZN / "thin.json").read_bytes() == (out / "thin.json").read_bytes()


def test_s2a_stop_refused_by_arm_ref(world, tmp_path):
    """F3: S2a ended with an A2 stop (the REAL command with a read-name window that holds no read: every sample is
    without names there): --arm ref refuses with `STOP: A2: S2a ended with a stop: ...`, exit 2, nothing opened. A
    missing s2a_checks.json is an error (exit 1)."""
    out = tmp_path / "s2a_out"
    r2a = run_s2a(world, out, world.cohort_all, extra=("--name-window", "chr22:1000-2000"))
    a2 = [ln for ln in stops(r2a.stdout) if ln.startswith("STOP: A2: ")]
    assert r2a.returncode == 2 and a2, r2a.stdout + r2a.stderr
    repo = make_repo(tmp_path / "repo", world)
    before = dir_snapshot(repo / ZN)
    r = s3(world, repo, tmp_path / "run", world.cohort_s3, s2a=out)
    st = stops(r.stdout)
    cases = {"A2 stop": (r.returncode, len(st) == len(a2) and all(ln.startswith("STOP: A2: S2a ended with a stop: ") for ln in st),
                         (tmp_path / "run").exists(), dir_snapshot(repo / ZN) == before)}
    nochecks = tmp_path / "s2a_nochecks"
    shutil.copytree(world.s2a, nochecks)
    (nochecks / "s2a_checks.json").unlink()
    r = s3(world, repo, tmp_path / "run2", world.cohort_s3, s2a=nochecks)
    cases["s2a_checks.json missing"] = (r.returncode, "s2a_checks.json" in r.stderr, (tmp_path / "run2").exists(),
                                        dir_snapshot(repo / ZN) == before)
    print(f"ARMS S2a stop -> S3: gene_blind.py s2a exit {r2a.returncode}, A2 stop lines {len(a2)} ({a2[0][:70]!r}); "
          f"{len(cases)} cases checked (exit, refusal line, run dir created, out dir changed): {cases}")
    assert cases == {"A2 stop": (2, True, False, True), "s2a_checks.json missing": (1, True, False, True)}


def test_s3_ref_overrides_must_equal_repository_files(world, tmp_path):
    """F5 (--arm ref): an overriding --split / --carriers / --site-file must hold the bytes of the repository file.
    Equal bytes at another path pass (shown by reaching the A1 stop of 14 positives, after the files are read);
    different bytes are refused before anything is opened."""
    repo = make_repo(tmp_path / "repo", world)
    same, diff = tmp_path / "same", tmp_path / "diff"
    same.mkdir()
    diff.mkdir()
    outcomes = {}
    for opt, rel in (("--split", lock.SPLIT), ("--carriers", lock.CARRIERS), ("--site-file", analysis.SITE_FILE_REL)):
        name = Path(rel).name
        shutil.copy(repo / rel, same / name)
        (diff / name).write_bytes((repo / rel).read_bytes() + b"# edited\n")
        r_same = s3(world, repo, tmp_path / "run_same", world.cohort_s3, s2a=world.s2a_14, extra=(opt, same / name))
        r_diff = s3(world, repo, tmp_path / "run_diff", world.cohort_s3, s2a=world.s2a_14, extra=(opt, diff / name))
        outcomes[opt] = (r_same.returncode, any(ln.startswith("STOP: A1: 14 positives") for ln in stops(r_same.stdout)),
                         r_diff.returncode, "differ" in r_diff.stderr and rel in r_diff.stderr)
    print(f"ARMS S3 overrides: {len(outcomes)} options checked (same bytes: exit, reached A1; other bytes: exit, refused "
          f"naming the file): {outcomes}")
    assert outcomes == {o: (2, True, 1, True) for o in ("--split", "--carriers", "--site-file")}
    assert not (tmp_path / "run_diff").exists() and not (tmp_path / "run_same").exists()


def test_s3_stop_r3_by_n_gb_source(world, tmp_path):
    """R3 with a made-up n_gb source that is too large for one sample (the dependency is a parameter of the arm)."""
    repo = make_repo(tmp_path / "repo", world)
    args = ns(repo, tmp_path / "run", world.cohort_s3, positives=str(world.positives), s2a_dir=str(world.s2a),
              noise_counts=str(world.bins["noise_counts"]))
    buf = io.StringIO()
    with redirect_stdout(buf):
        status = analysis.arm_ref(args, n_gb_fn=functools.partial(mc.inflated_n_gb, bam_name="XR05.bam", factor=1.5))
    st = stops(buf.getvalue())
    r3 = [ln for ln in st if ln.startswith("STOP: R3: ")]
    rr = json.loads((repo / ZN / "ref_results.json").read_text())
    below = {c: rr["results"]["R3"][c]["below_median"] for c in analysis.CELL_ORDER}
    print(f"ARMS S3 stop R3: n_gb x 1.5 for XR05; status {status}; R3 stop lines {len(r3)} of 9 cells; other stops "
          f"{len(st) - len(r3)}; samples below the median clause per cell: {sorted({tuple(v) for v in below.values()})}")
    assert status == 2
    assert len(r3) == 9 and all(v == ["XR05"] for v in below.values())


def test_s3_zero_reads_named(world, tmp_path):
    """A REF sample with no read in cell E: the table stop names the sample and the cell (both arms), results first."""
    repo, r = _s3_stop_case(world, tmp_path, world.cohort_zero_ref)
    st = stops(r.stdout)
    table = [ln for ln in st if ln.startswith("STOP: S3 table: ")]
    rr = json.loads((repo / ZN / "ref_results.json").read_text())
    print(f"ARMS S3 zero reads: XR06 without reads in cell E; exit {r.returncode}; table stop lines {len(table)}: "
          f"{[ln[:60] for ln in table]}; other stops {[ln[:40] for ln in st if ln not in table]}; stops in ref_results.json "
          f"{len(rr['stops'])}")
    assert r.returncode == 2, r.stdout + r.stderr
    assert table == [f"STOP: S3 table: sample XR06, arm {a}, cell E: n, n_a, n_b, n_gb <= 0 (a cell without voters is "
                     "broken counting; no z)" for a in ("30x", "native")], table
    assert rr["stops"][:2] == table and rr["table_problems"] == 2


def test_r4_wiring_counts_planted_difference(healthy):
    tables = analysis.read_tables(healthy.run / "tables_ref.tsv")
    extras = analysis.read_extras(healthy.run / "extras_ref.tsv")
    flips_res = json.loads((healthy.out / "flips.json").read_text())
    carriers = analysis.read_carriers(healthy.repo / lock.CARRIERS)
    groups = {"REF": REF_IDS, "TEST": TEST_IN_USE, "POS": POS_IDS}
    clean = analysis.r4_differing_pairs(extras, REF_IDS + POS_IDS)
    planted = {s: dict(v) for s, v in extras.items()}
    planted["XR04"]["r4_30x"] = 1
    planted["XP02"]["r4_native"] = 2
    n_planted = analysis.r4_differing_pairs(planted, REF_IDS + POS_IDS)
    _, st_clean = analysis.ref_steps(tables, extras, groups, flips_res, carriers, m5_cohorts=200)
    res, st = analysis.ref_steps(tables, planted, groups, flips_res, carriers, m5_cohorts=200)
    r4 = [ln for ln in st if ln.startswith("STOP: R4: ")]
    print(f"ARMS R4 wiring: {len(extras)} samples' differing-cell counts; clean table {clean} pairs, {len(st_clean)} stops; planted "
          f"table (one REF pair at 30x, two POS pairs native) {n_planted} pairs, R4 stop lines {len(r4)}")
    assert (clean, st_clean) == (0, [])
    assert n_planted == 3 and res["R4"]["differing_pairs"] == 3
    assert r4 == ["STOP: R4: 3 differing (sample, cell) pair(s) between the two implementations (of 630 checked, both arms)"]
    assert len(extras) == 35


def test_s3_stop_a1_fewer_than_15_positives(world, tmp_path):
    repo = make_repo(tmp_path / "repo", world)
    before = dir_snapshot(repo / ZN)
    r = s3(world, repo, tmp_path / "run", world.cohort_s3, s2a=world.s2a_14)
    st = stops(r.stdout)
    opened = sorted(p.name for p in (tmp_path / "run").iterdir()) if (tmp_path / "run").exists() else []
    after = dir_snapshot(repo / ZN)
    written = sorted(set(after) - set(before)) + sorted(f for f in before if after.get(f) != before[f])
    print(f"ARMS S3 stop A1: 14 positives in use; exit {r.returncode}; stop lines {st}; run-dir files {len(opened)}; "
          f"files written into the out dir {written}")
    assert r.returncode == 2
    assert len(st) == 1 and st[0].startswith("STOP: A1: 14 positives in use, fewer than 15")
    assert opened == [] and written == []


def test_guard_refuses_other_half(tmp_path):
    """The guard checks each sample against the SPLIT (and the TEST in-use list), not against the group label."""
    split = {"XR01": "REF", "XT01": "TEST", "XT16": "TEST"}
    test_in_use = ["XT01"]
    refused = []
    for arm, sample, group in (("ref", "XT01", "TEST"), ("ref", "XT01", "REF"), ("ref", "XT01", "POS"),
                               ("ref", "XR01", "POS"), ("test", "XR01", "REF"), ("test", "XR01", "TEST"),
                               ("test", "XP01", "POS"), ("test", "XT16", "TEST"), ("other", "XR01", "REF")):
        with pytest.raises(analysis.ArmRefusal, match=sample):
            analysis.guard(arm, sample, group, split, test_in_use)
        refused.append((arm, sample, group))
    task = {"arm": "ref", "sample": "XT01", "group": "REF", "bam": str(tmp_path / "XT01.bam"),
            "names_out": str(tmp_path / "XT01.names.json.gz"), "binary": str(tmp_path / "no_binary"),
            "site_file": str(SITE_FILE), "q_s": 1.0, "n_gb_fn": None, "split": split, "test_in_use": test_in_use}
    with pytest.raises(analysis.ArmRefusal, match="XT01"):
        analysis.count_sample(task)  # a TEST id labelled REF: the guard fires before the binary (which does not exist) runs
    refused.append("count_sample: TEST id labelled REF")
    with pytest.raises(analysis.ArmRefusal, match="XT01"):  # a TEST id smuggled into the REF list
        analysis._tasks("ref", (("REF", ["XR01", "XT01"]),), {"XR01": "a.bam", "XT01": "x.bam"}, {"XR01": 1.0, "XT01": 1.0},
                        str(tmp_path), "b", "s", None, split, test_in_use)
    refused.append("task builder: TEST id in the REF list")
    allowed = 0
    for arm, sample, group in (("ref", "XR01", "REF"), ("ref", "XP01", "POS"), ("test", "XT01", "TEST")):
        assert analysis.guard(arm, sample, group, split, test_in_use) is None
        allowed += 1
    print(f"ARMS guard: {len(refused)} refusals checked (9 sample/group/arm cases against the split, the per-sample step "
          f"and the task builder with a TEST id smuggled into the REF list); {allowed} allowed cases")
    assert (len(refused), allowed) == (11, 3)
    assert list(tmp_path.iterdir()) == []


def test_s3_refusals_and_one_restart(world, healthy, stopped, frozen, tmp_path):
    """S3 never recomputes a frozen state (whatever --out-dir is), runs again only with --restart, only after a stop,
    once, and refuses a different thin.json."""
    assert stopped.r.returncode == 2
    cases = {}
    r = s3(world, frozen[0], tmp_path / "f_run", world.cohort_s3)
    cases["lock.json exists"] = (r.returncode, "lock.json exists" in r.stderr)
    other_out = tmp_path / "other_out"
    r = s3(world, frozen[0], tmp_path / "f_run2", world.cohort_s3, extra=("--out-dir", other_out))
    cases["lock.json in the repo, other --out-dir"] = (r.returncode, "lock.json exists" in r.stderr and not other_out.exists())
    repo, run = copy_state((healthy.repo, healthy.run), tmp_path / "h")
    before = dir_snapshot(repo / ZN)
    r = s3(world, repo, run, world.cohort_s3)
    cases["no --restart"] = (r.returncode, "only with --restart" in r.stderr and dir_snapshot(repo / ZN) == before)
    r = s3(world, repo, run, world.cohort_s3, extra=("--restart",))
    cases["restart without a stop"] = (r.returncode, "lists no stop" in r.stderr and dir_snapshot(repo / ZN) == before)
    repo, run = copy_state((stopped.repo, stopped.run), tmp_path / "s")
    thin = repo / ZN / "thin.json"
    keep = thin.read_bytes()
    thin.write_bytes(keep.replace(b"0.", b"0.9", 1))
    r = s3(world, repo, run, world.cohort_flip, extra=("--restart",))
    cases["different thin.json"] = (r.returncode, "differs" in r.stderr)
    thin.write_bytes(keep)
    r = s3(world, repo, run, world.cohort_flip, extra=("--restart",))
    rr = json.loads((repo / ZN / "ref_results.json").read_text())
    cases["one restart runs"] = (r.returncode, rr["restarts"] == 1 and len(rr["stops"]) == 1)
    before = dir_snapshot(repo / ZN)
    r = s3(world, repo, run, world.cohort_flip, extra=("--restart",))
    cases["a second restart"] = (r.returncode, "restarted once" in r.stderr and dir_snapshot(repo / ZN) == before)
    print(f"ARMS S3 refusals: {len(cases)} cases checked (exit status, reason found): {cases}")
    assert cases == {"lock.json exists": (1, True), "lock.json in the repo, other --out-dir": (1, True),
                     "no --restart": (1, True), "restart without a stop": (1, True), "different thin.json": (1, True),
                     "one restart runs": (2, True), "a second restart": (1, True)}


def test_s3_restart_writes_all_or_none(world, stopped, tmp_path, monkeypatch):
    """A restart that crashes after counting (here: while ref_results.json is being written) leaves the out dir and the
    run dir exactly as they were: no flips.json of one run next to the ref_results.json of another, no temp file. The
    restart counts other positives (the healthy ones), so a file written in place would differ from the one before."""
    repo, run = copy_state((stopped.repo, stopped.run), tmp_path)
    before_out, before_run = dir_snapshot(repo / ZN), dir_snapshot(run)
    real = analysis.dump_json

    def crash_on_ref_results(obj):
        if isinstance(obj, dict) and obj.get("stage") == "S3":
            raise RuntimeError("made-up crash while writing ref_results.json")
        return real(obj)

    monkeypatch.setattr(analysis, "dump_json", crash_on_ref_results)
    args = ns(repo, run, world.cohort_s3, positives=str(world.positives), s2a_dir=str(world.s2a),
              noise_counts=str(world.bins["noise_counts"]), restart=True)
    with pytest.raises(RuntimeError, match="made-up crash"):
        with redirect_stdout(io.StringIO()):
            analysis.arm_ref(args)
    left = sorted(p.name for d in (repo / ZN, run) for p in Path(d).iterdir() if p.name.startswith("."))
    same = (dir_snapshot(repo / ZN) == before_out, dir_snapshot(run) == before_run)
    print(f"ARMS S3 restart all or none: crash while writing ref_results.json; out dir unchanged {same[0]} "
          f"({len(before_out)} files), run dir unchanged {same[1]} ({len(before_run)} files); temp entries left {left}")
    assert same == (True, True) and left == []
    assert sorted(p.name for p in run.iterdir()) == sorted(before_run)


def test_s3_default_build_is_locked(tmp_path, monkeypatch):
    """F9: the default build of S3 is `cargo build --release --locked --example noise_counts` (the command is captured;
    nothing is built here)."""
    seen = []

    def fake_run(cmd, **kw):
        seen.append(list(cmd))
        return types.SimpleNamespace(returncode=101, stdout="", stderr="made-up: not built in this test")

    monkeypatch.setattr(analysis.subprocess, "run", fake_run)
    with pytest.raises(analysis.RunError, match="cargo build failed"):
        analysis.noise_counts_binary(str(tmp_path), None)
    print(f"ARMS S3 default build: {len(seen)} command captured: {seen}")
    assert seen == [["cargo", "build", "--release", "--locked", "--example", "noise_counts"]]


def test_result_files_written_atomically(tmp_path, monkeypatch):
    """MINOR 4: a result file is written to a temp file beside it and renamed: a write that fails half-way leaves the
    old file whole and no temp file."""
    target = tmp_path / "s4_results.json"
    target.write_bytes(b"old\n")
    cases = 0
    analysis._write_bytes(target, b"new\n")
    assert target.read_bytes() == b"new\n" and sorted(p.name for p in tmp_path.iterdir()) == ["s4_results.json"]
    cases += 1

    def half_then_fail(path, data, mode):
        with open(path, "wb") as fh:
            fh.write(data[:2])
        raise OSError("made-up disk full")

    monkeypatch.setattr(analysis, "_write_tmp", half_then_fail)
    with pytest.raises(OSError, match="disk full"):
        analysis._write_bytes(target, b"newer\n")
    left = sorted(p.name for p in tmp_path.iterdir())
    print(f"ARMS atomic write: {cases + 1} cases checked; after a failed write the file holds {target.read_bytes()!r}; "
          f"files in the dir {left}")
    assert target.read_bytes() == b"new\n" and left == ["s4_results.json"]
    cases += 1
    assert cases == 2


# ---------------------------------------------------------------- the seal and S4

def test_seal_test_arm_before_freeze(world, healthy, tmp_path):
    repo, run = copy_state((healthy.repo, healthy.run), tmp_path)
    before_run, before_out = dir_snapshot(run), dir_snapshot(repo / ZN)
    r = s4(world, repo, run, world.cohort_full)
    last = r.stdout.splitlines()[-1] if r.stdout else ""
    print(f"ARMS seal before freeze: exit {r.returncode}; last line {last[:70]!r}; run dir unchanged "
          f"{dir_snapshot(run) == before_run} ({len(before_run)} files); ledger exists {(repo / lock.LEDGER).exists()}")
    assert r.returncode == 2, r.stdout + r.stderr
    assert last.startswith("STOP: R9 (step 1): ")
    assert dir_snapshot(run) == before_run and dir_snapshot(repo / ZN) == before_out
    assert not any(p.name.startswith("XT") for p in run.iterdir())
    assert not (repo / lock.LEDGER).exists()


def _chain(world, repo, run, cohort=None, binary=None):
    """S4 then S5 (S5 with the cohort table and the BAM directory moved away). Returns the outputs."""
    out = types.SimpleNamespace(repo=repo, run=run)
    out.ledger_before = ledger_lines(repo)
    out.hashes_before = run_hashes(repo / ZN / "run_hashes.tsv")
    out.r4 = s4(world, repo, run, cohort or world.cohort_full, binary=binary)
    out.ledger_after = ledger_lines(repo)
    bams, hidden = world.dirs["bams"], world.base / "bams_hidden"
    coh, coh_hidden = world.cohort_full, world.base / "cohort_full.hidden"
    bams.rename(hidden)
    coh.rename(coh_hidden)
    try:
        out.r5 = s5(world, repo, run)
    finally:
        hidden.rename(bams)
        coh_hidden.rename(coh)
    return out


@pytest.fixture(scope="module")
def chain1(world, frozen, tmp_path_factory):
    repo, run = copy_state(frozen, tmp_path_factory.mktemp("chain1"))
    return _chain(world, repo, run)


def test_seal_s4_once(world, chain1):
    r = chain1.r4
    assert r.returncode == 0, r.stdout + r.stderr
    repo, run = chain1.repo, chain1.run
    head = _git(repo, "rev-parse", "HEAD").stdout.strip()
    lock_sha = hashlib.sha256((repo / lock.LOCK_JSON).read_bytes()).hexdigest()
    assert chain1.ledger_before == ["event\thead\tlock_sha256"]
    assert chain1.ledger_after == ["event\thead\tlock_sha256", f"started\t{head}\t{lock_sha}", f"finished\t{head}\t{lock_sha}"]
    assert (run / "tables_test.tsv").is_file() and (run / "extras_test.tsv").is_file()
    rows = run_hashes(repo / ZN / "run_hashes.tsv")
    new = rows[len(chain1.hashes_before):]
    assert rows[:len(chain1.hashes_before)] == chain1.hashes_before
    assert sorted(x[0] for x in new) == sorted(TEST_IN_USE + ["-", "-"]) and {x[1] for x in new} == {"TEST"}
    s4r = json.loads((repo / ZN / "s4_results.json").read_text())
    assert s4r["stops"] == [] and stops(r.stdout) == []
    rr = json.loads((repo / ZN / "ref_results.json").read_text())
    assert s4r["noise_counts"]["sha256"] == rr["sha256"]["noise_counts"] and s4r["noise_counts"]["same_as_s3"] is True
    assert s4r["noise_counts"]["source"] == "saved copy"
    bad, nodes = per_sample_violations(s4r, {20, 15, 35}, set(ALL_IDS))
    assert bad == [], bad[:10]
    assert nodes > 150
    # a second --arm test (after the S4 outputs are committed, as the `result:` commit would) is refused by step 4
    _commit(repo, "result: S4 outputs (made-up rehearsal)")
    snap_run, snap_out = dir_snapshot(run), dir_snapshot(repo / ZN)
    r2 = s4(world, repo, run, world.cohort_full)
    last = r2.stdout.splitlines()[-1]
    print(f"ARMS seal S4 once: exit {r.returncode}; ledger {[ln.split(chr(9))[0] for ln in chain1.ledger_after[1:]]}; "
          f"TEST rows appended {len(new)} ({len(TEST_IN_USE)} names + 2 tables); binary: the saved S3 copy; s4_results "
          f"per-sample check {nodes} nodes, 0 violations; second run exit {r2.returncode}, {last[:40]!r}; run dir and out "
          f"dir unchanged {dir_snapshot(run) == snap_run and dir_snapshot(repo / ZN) == snap_out}")
    assert r2.returncode == 2 and last.startswith("STOP: R9 (step 4): ")
    assert dir_snapshot(run) == snap_run and dir_snapshot(repo / ZN) == snap_out
    assert len(new) == 17


def _wrapper(tmp_path, binary):
    """A different binary that counts the same: a shell script that runs the built one (another sha256)."""
    w = tmp_path / "noise_counts_wrapper"
    w.write_text(f"#!/bin/sh\nexec '{binary}' \"$@\"\n")
    w.chmod(0o755)
    return w


def test_seal_binary_differs_stops_before_started(world, frozen, tmp_path):
    """IMPORTANT 2: --arm test counts with the binary of S3. A different --noise-counts, or a saved copy that is
    altered or missing, is `STOP: R9: noise_counts binary differs ...` before `started` (no amendment entry)."""
    outcomes = {}
    wrapper = _wrapper(tmp_path, world.bins["noise_counts"])
    for case in ("different --noise-counts", "saved copy altered", "saved copy missing"):
        repo, run = copy_state(frozen, tmp_path / case.replace(" ", "_"))
        binary = None
        if case == "different --noise-counts":
            binary = wrapper
        elif case == "saved copy altered":
            with open(run / "noise_counts.bin", "ab") as fh:
                fh.write(b"\0")
        else:
            (run / "noise_counts.bin").unlink()
        before_run = dir_snapshot(run)
        r = s4(world, repo, run, world.cohort_full, binary=binary)
        st = stops(r.stdout)
        outcomes[case] = (r.returncode, len(st) == 1 and st[0].startswith(
            "STOP: R9: noise_counts binary differs from the one used at S3"), lock.ledger_state(repo),
            dir_snapshot(run) == before_run)
    print(f"ARMS seal binary: {len(outcomes)} cases checked (exit, the R9 line, ledger state, run dir unchanged): {outcomes}")
    assert outcomes == {c: (2, True, "fresh", True) for c in ("different --noise-counts", "saved copy altered",
                                                                "saved copy missing")}


def test_seal_binary_amended_runs(world, frozen, tmp_path):
    """With an amendment entry for noise_counts.rs in lock.json, a different --noise-counts is accepted; its sha256
    and the amendment's reason are recorded in s4_results.json."""
    repo, run = copy_state(frozen, tmp_path / "state")
    wrapper = _wrapper(tmp_path, world.bins["noise_counts"])
    _write(repo, "cyrius-rs/examples/noise_counts.rs", "// stand-in, amended (made-up)\n")
    reason = "made-up rehearsal: noise_counts.rs amended after the freeze"
    r = run_py(LOCK_PY, "amend", "--repo", repo, "--file", "cyrius-rs/examples/noise_counts.rs", "--reason", reason, cwd=world.base)
    assert r.returncode == 0, r.stdout + r.stderr
    _commit(repo, "amend: noise_counts.rs (made-up rehearsal)")
    assert lock.check(repo).ok
    r = s4(world, repo, run, world.cohort_full, binary=wrapper)
    assert r.returncode == 0, r.stdout + r.stderr
    s4r = json.loads((repo / ZN / "s4_results.json").read_text())
    nc = s4r["noise_counts"]
    want_sha = hashlib.sha256(wrapper.read_bytes()).hexdigest()
    print(f"ARMS seal binary amended: exit {r.returncode}; ledger {lock.ledger_state(repo)}; recorded sha256 is the given "
          f"binary's {nc['sha256'] == want_sha}; same as S3 {nc['same_as_s3']}; reason recorded {nc.get('amendment_reason') == reason}")
    assert r.returncode == 0, r.stdout + r.stderr
    assert lock.ledger_state(repo) == "finished"
    assert nc["sha256"] == want_sha and nc["same_as_s3"] is False and nc["amendment_reason"] == reason


def test_seal_ref_results_hashes_checked_before_started(world, healthy, tmp_path):
    """MINOR 2: the sha256 values that ref_results.json records for thin.json, flips.json, tables_ref.tsv and
    extras_ref.tsv are checked against the files before `started`."""
    outcomes = {}
    for name in ("thin.json", "flips.json", "tables_ref.tsv", "extras_ref.tsv"):
        repo, run = copy_state((healthy.repo, healthy.run), tmp_path / name)
        p = repo / ZN / "ref_results.json"
        rr = json.loads(p.read_text())
        rr["sha256"][name] = "0" * 64
        p.write_bytes(analysis.dump_json(rr))
        freeze(world, repo)  # the doctored ref_results.json is what the lock holds: the seal itself passes
        assert lock.check(repo).ok
        r = s4(world, repo, run, world.cohort_full)
        st = stops(r.stdout)
        outcomes[name] = (r.returncode, len(st) == 1 and st[0].startswith("STOP: R9: ") and name in st[0],
                          lock.ledger_state(repo), any(p_.name.startswith("XT") for p_ in run.iterdir()))
    print(f"ARMS seal ref_results hashes: {len(outcomes)} cases checked (exit, R9 line naming the file, ledger, TEST file "
          f"in the run dir): {outcomes}")
    assert outcomes == {n: (2, True, "fresh", False) for n in ("thin.json", "flips.json", "tables_ref.tsv", "extras_ref.tsv")}


def test_seal_crash_after_started(world, frozen, tmp_path):
    repo, run = copy_state(frozen, tmp_path)
    r = s4(world, repo, run, world.cohort_trunc)
    state = lock.ledger_state(repo)
    events = [ln.split("\t")[0] for ln in ledger_lines(repo)[1:]]
    r2 = s4(world, repo, run, world.cohort_full)
    state2 = lock.ledger_state(repo)
    r5 = s5(world, repo, run)
    res = json.loads((repo / ZN / "result.json").read_text())
    print(f"ARMS seal crash after started: truncated XT03; exit {r.returncode} ({r.stderr.strip()[:90]!r}); ledger {events} "
          f"state {state}; rerun exit {r2.returncode} ({stops(r2.stdout)[-1][:30] if stops(r2.stdout) else ''!r}), state {state2}; "
          f"S5 exit {r5.returncode}, exploratory {res['status']['exploratory']}, computed {res['computed']}")
    assert r.returncode == 1 and "XT03" in r.stderr and "noise_counts" in r.stderr
    assert events == ["started"] and state == "started"
    assert not (run / "tables_test.tsv").exists()
    assert r2.returncode == 2 and stops(r2.stdout) and stops(r2.stdout)[-1].startswith("STOP: R9 (step ")
    assert state2 == "started"
    assert r5.returncode == 2 and res["status"]["exploratory"] is True and "spent" in res["status"]["exploratory_reason"]
    assert res["computed"] is False and res["status"]["no_result"]
    assert "STOP: R9: " in r5.stdout and "no verdict moves" in res["summary"]


def test_seal_missing_bam_refused_before_started(world, frozen, tmp_path):
    repo, run = copy_state(frozen, tmp_path)
    r = s4(world, repo, run, world.cohort_missing)
    print(f"ARMS seal missing TEST BAM: exit {r.returncode}; {r.stderr.strip()[:100]!r}; ledger state {lock.ledger_state(repo)}; "
          f"TEST files in the run dir {sum(1 for p in run.iterdir() if p.name.startswith('XT'))}")
    assert r.returncode == 1 and "XT04" in r.stderr and "before `started`" in r.stderr
    assert lock.ledger_state(repo) == "fresh"
    assert not any(p.name.startswith("XT") for p in run.iterdir())


def test_seal_s3_table_mismatch_stops_before_started(world, frozen, tmp_path):
    repo, run = copy_state(frozen, tmp_path)
    with open(run / "extras_ref.tsv", "ab") as fh:
        fh.write(b"# edited after the freeze\n")
    r = s4(world, repo, run, world.cohort_full)
    st = stops(r.stdout)
    print(f"ARMS seal S3 table changed after the freeze: exit {r.returncode}; {st[0][:80] if st else ''!r}; ledger state "
          f"{lock.ledger_state(repo)}; TEST files in the run dir {sum(1 for p in run.iterdir() if p.name.startswith('XT'))}")
    assert r.returncode == 2 and len(st) == 1 and st[0].startswith("STOP: R9: ") and "extras_ref.tsv" in st[0]
    assert lock.ledger_state(repo) == "fresh"
    assert not any(p.name.startswith("XT") for p in run.iterdir())


def test_s4_arithmetic_failure_after_finished(world, frozen, tmp_path):
    """IMPORTANT 3: `finished` follows the tables. The post-table arithmetic raising (injected through a parameter)
    is a reported stop in s4_results.json, exit 2, ledger `finished`; --s5 then runs, not exploratory, labelled."""
    repo, run = copy_state(frozen, tmp_path)

    def broken(*a, **k):
        raise ZeroDivisionError("made-up arithmetic failure\nsecond line")

    buf = io.StringIO()
    with redirect_stdout(buf):
        status = analysis.arm_test(ns(repo, run, world.cohort_full), s4_arith=broken)
    s4r = json.loads((repo / ZN / "s4_results.json").read_text())
    state = lock.ledger_state(repo)
    r5 = s5(world, repo, run)
    res = json.loads((repo / ZN / "result.json").read_text())
    problems, checked = label_problems(res, exploratory=False, no_result=False, withheld=True)
    print(f"ARMS S4 arithmetic failure: status {status}; ledger {state}; tables_test present {(run / 'tables_test.tsv').is_file()}; "
          f"s4_results stops {s4r['stops']}; S5 exit {r5.returncode}, exploratory {res['status']['exploratory']}, "
          f"verdict_withheld {res['status']['verdict_withheld']}; {checked} blocks checked, label problems {problems}")
    assert status == 2 and state == "finished"
    assert (run / "tables_test.tsv").is_file() and (run / "extras_test.tsv").is_file()
    assert s4r["stops"] == ["STOP: S4 arithmetic: ZeroDivisionError: made-up arithmetic failure | second line"]
    assert "STOP: S4 arithmetic: " in buf.getvalue()
    assert r5.returncode == 2 and res["computed"] is True
    assert problems == [] and checked == len(LABELLED_BLOCKS)
    assert any("S4 arithmetic" in w for w in res["status"]["verdict_withheld"])


def test_s4_zero_reads_named(world, frozen, tmp_path):
    """A TEST sample with no read in cell E: the stop names the sample and the cell; the tables are written; finished."""
    repo, run = copy_state(frozen, tmp_path)
    r = s4(world, repo, run, world.cohort_zero_test)
    st = stops(r.stdout)
    table = [ln for ln in st if ln.startswith("STOP: S4 table: ")]
    s4r = json.loads((repo / ZN / "s4_results.json").read_text())
    print(f"ARMS S4 zero reads: XT06 without reads in cell E; exit {r.returncode}; ledger {lock.ledger_state(repo)}; table "
          f"stop lines {len(table)}: {[ln[:60] for ln in table]}; other stops {[ln[:40] for ln in st if ln not in table]}")
    assert r.returncode == 2
    assert lock.ledger_state(repo) == "finished" and (run / "tables_test.tsv").is_file()
    want = [f"STOP: S4 table: sample XT06, arm {a}, cell E: n, n_a, n_b, n_gb <= 0 (a cell without voters is broken "
            "counting; no z)" for a in ("30x", "native")]
    assert [ln.replace(" (S4: reported, not repaired)", "") for ln in table] == want
    assert s4r["stops"][:2] == want


# ---------------------------------------------------------------- refusals of the sealed arm before `started` (final review)

def _before_started(repo, run):
    return lock.ledger_state(repo), sorted(p.name for p in Path(run).iterdir() if p.name.startswith("XT"))


def test_s4_arguments_checked_before_started(world, frozen, tmp_path):
    """F1/F5/F10: every argument is checked before `started`: --jobs 0, a TEST BAM without an index, paths that are not
    the repository's own files, arguments of the other steps, a stop acceptance without stops, --keep-s3-binary without
    an amendment, both binaries. Each exits non-zero with the ledger fresh and no TEST file in the run dir."""
    repo, run = copy_state(frozen, tmp_path / "state")
    other = tmp_path / "other"
    other.mkdir()
    shutil.copy(repo / lock.SPLIT, other / "plan_split.tsv")
    shutil.copy(repo / lock.CARRIERS, other / "carriers.tsv")
    shutil.copy(repo / analysis.SITE_FILE_REL, other / "sites.txt")
    cases = {
        "--jobs 0": (world.cohort_full, ("--jobs", "0"), "--jobs"),
        "TEST BAM without index": (world.cohort_noindex, (), "XT08"),
        "--split elsewhere": (world.cohort_full, ("--split", other / "plan_split.tsv"), "--split"),
        "--carriers elsewhere": (world.cohort_full, ("--carriers", other / "carriers.tsv"), "--carriers"),
        "--site-file elsewhere": (world.cohort_full, ("--site-file", other / "sites.txt"), "--site-file"),
        "--out-dir elsewhere": (world.cohort_full, ("--out-dir", other), "--out-dir"),
        "--positives given": (world.cohort_full, ("--positives", world.positives), "--positives"),
        "--s3-stops-accepted without stops": (world.cohort_full, ("--s3-stops-accepted", "made-up"), "lists no stop"),
        "--keep-s3-binary without amendment": (world.cohort_full, ("--keep-s3-binary",), "--keep-s3-binary"),
        "both binaries": (world.cohort_full, ("--keep-s3-binary", "--noise-counts", world.bins["noise_counts"]), "not both"),
    }
    outcomes = {}
    for name, (cohort, extra, needle) in cases.items():
        r = s4(world, repo, run, cohort, extra=extra)
        outcomes[name] = (r.returncode, needle in r.stderr, *_before_started(repo, run))
    print(f"ARMS S4 arguments before started: {len(outcomes)} cases checked (exit, reason named, ledger, TEST files): {outcomes}")
    assert outcomes == {n: (1, True, "fresh", []) for n in cases}, outcomes


def _altered_wrapper(tmp_path, binary):
    """A different binary whose output differs: it runs the built one with another sample ID (so the names file says
    another sample and its sha256 is not the S3 one)."""
    w = tmp_path / "noise_counts_altered"
    w.write_text(f"#!/bin/sh\nexec '{binary}' --bam \"$2\" --sample \"$4\"_altered --out \"$6\"\n")
    w.chmod(0o755)
    return w


def _amend_noise_counts(world, repo, reason="made-up rehearsal: noise_counts.rs amended after the freeze"):
    _write(repo, "cyrius-rs/examples/noise_counts.rs", "// stand-in, amended (made-up)\n")
    r = run_py(LOCK_PY, "amend", "--repo", repo, "--file", "cyrius-rs/examples/noise_counts.rs", "--reason", reason, cwd=world.base)
    assert r.returncode == 0, r.stdout + r.stderr
    _commit(repo, "amend: noise_counts.rs (made-up rehearsal)")
    assert lock.check(repo).ok
    return reason


def test_s4_smoke_count_before_started(world, frozen, tmp_path):
    """F1, opt-in (--smoke-count): before `started` the arm recounts the first REF sample in use (XR01) with the binary
    it is about to use and compares the names file's sha256 with run_hashes.tsv. A binary that counts differently
    (accepted through an amendment) and a smoke count that cannot run (the REF BAM missing) are `STOP: R9: smoke count
    of XR01 ...` before `started`."""
    outcomes = {}
    repo, run = copy_state(frozen, tmp_path / "differs")
    _amend_noise_counts(world, repo)
    r = s4(world, repo, run, world.cohort_full, binary=_altered_wrapper(tmp_path, world.bins["noise_counts"]),
           extra=("--smoke-count",))
    st = stops(r.stdout)
    outcomes["binary counts differently"] = (r.returncode, len(st) == 1 and st[0].startswith("STOP: R9: smoke count of XR01 differs"),
                                             *_before_started(repo, run))
    repo, run = copy_state(frozen, tmp_path / "fails")
    coh = tmp_path / "cohort_no_xr01.tsv"
    coh.write_text(world.cohort_full.read_text().replace(f"{world.dirs['bams']}/XR01.bam", f"{world.base}/no_such_dir/XR01.bam"))
    r = s4(world, repo, run, coh, extra=("--smoke-count",))
    st = stops(r.stdout)
    outcomes["smoke count cannot run"] = (r.returncode, len(st) == 1 and st[0].startswith("STOP: R9: smoke count of XR01 failed"),
                                          *_before_started(repo, run))
    left = [p.name for p in run.iterdir() if p.name.startswith(".")]
    print(f"ARMS S4 smoke count: {len(outcomes)} cases checked (exit, the R9 line, ledger, TEST files): {outcomes}; "
          f"temp entries left in the run dir {left}")
    assert outcomes == {k: (2, True, "fresh", []) for k in ("binary counts differently", "smoke count cannot run")}
    assert left == []


def _cohort_without_ref_bams(world, tmp_path):
    """cohort_full with every REF BAM path pointing nowhere (the TEST rows unchanged). Returns (path, REF rows checked)."""
    text = world.cohort_full.read_text()
    for s in REF_IDS:
        text = text.replace(f"{world.dirs['bams']}/{s}.bam", f"{world.base}/no_such_dir/{s}.bam")
    coh = tmp_path / "cohort_no_ref_bams.tsv"
    coh.write_text(text)
    ref_rows = [ln.split("\t") for ln in text.splitlines()[1:] if ln.split("\t")[0] in REF_IDS]
    assert len(ref_rows) == len(REF_IDS) and not any(os.path.exists(r[1]) for r in ref_rows)
    return coh, len(ref_rows)


def test_s4_default_counts_only_test_samples(world, frozen, tmp_path):
    """The plan: `--arm test` on the 70 after the seal; each refuses a sample of the other group. Without --smoke-count
    the sealed arm runs noise_counts on TEST samples only: it succeeds on the healthy chain with NO usable REF BAM in the
    cohort table, and s4_results.json records {"used": false}."""
    repo, run = copy_state(frozen, tmp_path / "state")
    coh, n_ref = _cohort_without_ref_bams(world, tmp_path)
    r = s4(world, repo, run, coh)
    s4r = json.loads((repo / ZN / "s4_results.json").read_text()) if (repo / ZN / "s4_results.json").is_file() else {}
    smoke_lines = [ln for ln in r.stdout.splitlines() if "smoke count" in ln]
    counted = sorted(p.name[:-len(analysis.NAMES_SUFFIX)] for p in run.iterdir() if p.name.endswith(analysis.NAMES_SUFFIX)
                     and p.name.startswith("XT"))
    print(f"ARMS S4 default, no REF BAM: {n_ref} REF rows checked (none exists); exit {r.returncode}; ledger "
          f"{lock.ledger_state(repo)}; TEST names files {len(counted)}; smoke_count {s4r.get('smoke_count')}; "
          f"smoke lines {smoke_lines}")
    assert r.returncode == 0, r.stdout + r.stderr
    assert lock.ledger_state(repo) == "finished" and counted == sorted(TEST_IN_USE)
    assert s4r["smoke_count"] == {"used": False}
    assert smoke_lines == ["S4: smoke count: not used (only TEST samples were counted, as the plan says)"]


def test_s4_default_has_no_smoke_count(world, frozen, tmp_path):
    """Without --smoke-count, a binary that would fail the smoke count is not caught by one. Without an amendment the
    sha256 check against the S3 copy still stops it before `started`; with an amendment it is accepted, the ledger is
    `started` and the TEST count then fails on its names file (exit 1, ledger left `started`)."""
    outcomes = {}
    altered = _altered_wrapper(tmp_path, world.bins["noise_counts"])
    repo, run = copy_state(frozen, tmp_path / "no_amend")
    r = s4(world, repo, run, world.cohort_full, binary=altered)
    st = stops(r.stdout)
    outcomes["no amendment"] = (r.returncode, len(st) == 1 and st[0].startswith(
        "STOP: R9: noise_counts binary differs from the one used at S3"), "smoke count" in r.stdout + r.stderr,
        lock.ledger_state(repo))
    repo, run = copy_state(frozen, tmp_path / "amend")
    _amend_noise_counts(world, repo)
    r = s4(world, repo, run, world.cohort_full, binary=altered)
    outcomes["amendment"] = (r.returncode, "names file says sample" in r.stderr, "smoke count" in r.stdout + r.stderr,
                             lock.ledger_state(repo))
    print(f"ARMS S4 default, altered binary: {len(outcomes)} cases checked (exit, the expected reason, a smoke count said, "
          f"ledger): {outcomes}")
    assert outcomes == {"no amendment": (2, True, False, "fresh"), "amendment": (1, True, False, "started")}, outcomes


def test_s4_smoke_count_opt_in_recorded(world, frozen, tmp_path, monkeypatch):
    """--smoke-count on the healthy chain: exit 0, s4_results.json records the smoke sample and the departure from the
    plan's sentence, the S4 stdout says it was used. The smoke sample must be REF in the split (raise otherwise)."""
    repo, run = copy_state(frozen, tmp_path / "state")
    r = s4(world, repo, run, world.cohort_full, extra=("--smoke-count",))
    s4r = json.loads((repo / ZN / "s4_results.json").read_text())
    smoke_lines = [ln for ln in r.stdout.splitlines() if "smoke count" in ln]
    bad, nodes = per_sample_violations(s4r, {20, 15, 35}, set(ALL_IDS))
    repo2, run2 = copy_state(frozen, tmp_path / "split")
    real_split = analysis.read_split

    def split_xr01_test(path):
        out = real_split(path)
        out["XR01"] = "TEST"
        return out

    monkeypatch.setattr(analysis, "read_split", split_xr01_test)
    with pytest.raises(analysis.RunError) as ei:
        with redirect_stdout(io.StringIO()):
            analysis.arm_test(ns(repo2, run2, world.cohort_full, smoke_count=True))
    print(f"ARMS S4 --smoke-count: exit {r.returncode}; ledger {lock.ledger_state(repo)}; smoke_count {s4r['smoke_count']}; "
          f"lines {smoke_lines}; per-sample check {nodes} nodes, {len(bad)} violations; XR01 TEST in the split: "
          f"{str(ei.value)[:90]!r}, ledger {lock.ledger_state(repo2)}")
    assert r.returncode == 0, r.stdout + r.stderr
    assert lock.ledger_state(repo) == "finished"
    assert s4r["smoke_count"] == {"used": True, "sample": "XR01", "note": "departs from the plan sentence 'each refuses a "
                                  "sample of the other group': owner's explicit choice"}
    assert smoke_lines == ["S4: smoke count: used (XR01, a REF sample, recounted before `started`; departs from the plan's "
                           "sample rule by the owner's choice)"]
    assert bad == [] and nodes > 150
    assert "XR01" in str(ei.value) and "REF" in str(ei.value) and lock.ledger_state(repo2) == "fresh"


def test_smoke_count_refused_outside_the_sealed_arm(world, chain1, tmp_path):
    """--smoke-count belongs to --arm test: --arm ref and --s5 refuse it (exit 1, named, nothing written)."""
    outcomes = {}
    repo = make_repo(tmp_path / "ref_repo", world)
    run = tmp_path / "ref_run"
    r = s3(world, repo, run, world.cohort_s3, extra=("--smoke-count",))
    outcomes["--arm ref"] = (r.returncode, "--arm ref does not take --smoke-count" in r.stderr, (repo / ZN / "ref_results.json").exists() or run.exists())
    repo, run = copy_state((chain1.repo, chain1.run), tmp_path / "s5")
    (repo / ZN / "result.json").unlink()
    r = run_py(ANALYSIS_PY, "--s5", "--repo", repo, "--run-dir", run, "--smoke-count", cwd=world.base)
    outcomes["--s5"] = (r.returncode, "--s5 does not take --smoke-count" in r.stderr, (repo / ZN / "result.json").exists())
    print(f"ARMS --smoke-count outside --arm test: {len(outcomes)} cases checked (exit, named, written): {outcomes}")
    assert outcomes == {"--arm ref": (1, True, False), "--s5": (1, True, False)}, outcomes


def test_s4_reads_how_s3_ended(world, healthy, stopped, tmp_path):
    """F2: --arm test refuses a reference run without results (`STOP: R9: the reference run has no results`) and one
    that ended with stops (`STOP: R9: the reference run ended with stops: ...`) unless --s3-stops-accepted gives a
    reason, which s4_results.json then records with the stop list."""
    outcomes = {}
    repo, run = copy_state((healthy.repo, healthy.run), tmp_path / "noresults")
    p = repo / ZN / "ref_results.json"
    rr = json.loads(p.read_text())
    rr["results"] = None
    p.write_bytes(analysis.dump_json(rr))
    freeze(world, repo)
    r = s4(world, repo, run, world.cohort_full)
    st = stops(r.stdout)
    outcomes["results null"] = (r.returncode, bool(st) and st[-1].startswith("STOP: R9: the reference run has no results"),
                                *_before_started(repo, run))
    repo, run = copy_state((stopped.repo, stopped.run), tmp_path / "stops")
    freeze(world, repo)
    s3_stops = json.loads((repo / ZN / "ref_results.json").read_text())["stops"]
    r = s4(world, repo, run, world.cohort_full)
    st = stops(r.stdout)
    outcomes["stops, not accepted"] = (r.returncode, len(st) == 1 and st[0].startswith("STOP: R9: the reference run ended "
                                                                                      "with stops: ") and s3_stops[0] in st[0],
                                       *_before_started(repo, run))
    reason = "made-up rehearsal: the R2 stop was looked at by the owner"
    r = s4(world, repo, run, world.cohort_full, extra=("--s3-stops-accepted", reason))
    s4r = json.loads((repo / ZN / "s4_results.json").read_text())
    outcomes["stops, accepted"] = (r.returncode, s4r["s3_stops_accepted"] == {"reason": reason, "stops": s3_stops},
                                   lock.ledger_state(repo), len(_before_started(repo, run)[1]))
    print(f"ARMS S4 reads how S3 ended: {len(outcomes)} cases checked: {outcomes}")
    assert outcomes == {"results null": (2, True, "fresh", []), "stops, not accepted": (2, True, "fresh", []),
                        "stops, accepted": (0, True, "finished", len(TEST_IN_USE))}, outcomes


def test_s4_amended_noise_counts_needs_a_choice(world, frozen, tmp_path):
    """F10: lock.json holds an amendment of noise_counts.rs and --noise-counts is not given: a stop before `started`
    naming both choices; --keep-s3-binary counts with the S3 binary, and the choice is recorded in s4_results.json."""
    repo, run = copy_state(frozen, tmp_path / "state")
    reason = _amend_noise_counts(world, repo)
    r = s4(world, repo, run, world.cohort_full)
    st = stops(r.stdout)
    first = (r.returncode, st == ["STOP: R9: noise_counts.rs was amended: pass --noise-counts <new binary>, or "
                                  "--keep-s3-binary to count with the S3 binary"], *_before_started(repo, run))
    r = s4(world, repo, run, world.cohort_full, extra=("--keep-s3-binary",))
    s4r = json.loads((repo / ZN / "s4_results.json").read_text())
    nc = s4r["noise_counts"]
    rr = json.loads((repo / ZN / "ref_results.json").read_text())
    print(f"ARMS S4 amended noise_counts.rs: without a choice {first}; with --keep-s3-binary exit {r.returncode}, ledger "
          f"{lock.ledger_state(repo)}, recorded {nc}")
    assert first == (2, True, "fresh", [])
    assert r.returncode == 0, r.stdout + r.stderr
    assert nc["amendment_choice"] == "--keep-s3-binary" and nc["amendment_reason"] == reason
    assert nc["sha256"] == rr["sha256"]["noise_counts"] and nc["same_as_s3"] is True


def test_s4_summary_failure_is_a_reported_stop(world, frozen, tmp_path, monkeypatch):
    """F13: an exception while the S4 summary is formatted (after the tables and `finished`) is a reported stop
    (`STOP: S4 arithmetic: ...`, exit 2), never an exit 1 after the files are written."""
    repo, run = copy_state(frozen, tmp_path)

    def broken_lines(*a, **k):
        raise KeyError("made-up formatting failure")

    monkeypatch.setattr(analysis, "_half_lines", broken_lines)
    buf = io.StringIO()
    with redirect_stdout(buf):
        status = analysis.arm_test(ns(repo, run, world.cohort_full))
    s4r = json.loads((repo / ZN / "s4_results.json").read_text())
    print(f"ARMS S4 summary failure: status {status}; ledger {lock.ledger_state(repo)}; s4_results stops {s4r['stops']}")
    assert status == 2 and lock.ledger_state(repo) == "finished"
    assert s4r["stops"] == ["STOP: S4 arithmetic: KeyError: 'made-up formatting failure'"]
    assert "STOP: S4 arithmetic: " in buf.getvalue()


# ---------------------------------------------------------------- S5

def test_s5_healthy(chain1):
    r = chain1.r5
    assert r.returncode == 0, r.stdout + r.stderr
    res = json.loads((chain1.repo / ZN / "result.json").read_text())
    rr = json.loads((chain1.repo / ZN / "ref_results.json").read_text())
    k_ref = rr["results"]["K_ref"]["rows"]
    assert res["status"]["exploratory"] is False and res["computed"] is True and res["status"]["ledger_state"] == "finished"
    assert all(b in res for b in LABELLED_BLOCKS)
    v = {b: res[b]["value"] for b in LABELLED_BLOCKS}
    for c in analysis.CELL_ORDER:
        cell = v["cells"][c]
        assert set(cell) == {"pooled", "ref_only", "test_only", "tripwire"}
        assert cell["pooled"]["all"]["verdict"] in ("hard", "refuted", "unresolved") and "variant_driven" in cell["pooled"]
        assert [set(t) for t in cell["pooled"]["top3"]["samples"]] == [{"id", "carrier"}] * 3
        assert set(v["Q1"][c]) == {"all", "no_carriers"} and v["R5"][c]["m"] == 35
    assert set(v["Q3"]) >= {"border", "s_B_P", "s_B_T", "sharing", "residual_correlation"}
    assert v["Q4"]["decision"] in ("D43", "D29")
    q5 = v["Q5"]
    assert q5["status"] == "run" and q5["rows"] == k_ref and isinstance(q5["A"], int)
    want = "the idea ends" if q5["A"] >= 8 else ("the 1 % budget is refuted" if q5["A"] >= 5 else "not refuted")
    assert q5["decision"]["decision"] == want and q5["B0_minus_A"] == q5["B0"]["count"] - q5["A"]
    assert v["B0"]["B0"] == q5["B0"] and v["B0"]["B0_minus_A"] == q5["B0_minus_A"]
    assert set(v["R6"]["rows"]) == set(k_ref)
    readings = 0
    for c in k_ref:
        lab = v["R6"]["rows"][c]["label"]
        assert lab["reading"] == analysis.LABEL_READING and lab["labelled"] is lab["pooled"]["below_0_9"]
        for key in ("direction_1", "direction_2", "pooled"):
            assert isinstance(lab[key]["below_0_9"], bool)
            readings += 1
        assert f"S5 R6 {c}: band" in r.stdout
    gate = v["pass_gate"]["rows"]
    assert [g["cell"] for g in gate] == k_ref
    for g in gate:
        c = g["conditions"]
        ok = bool(c["in_k_ref"] and c["hard_final"] and c["A_le_4"] and c["r6_band_alive_direction_1"]
                    and c["r6_band_alive_direction_2"] and not c["r6_labelled_cannot_see_deletion"]
                    and c["r7_i_band_alive"] and c["r7_ii_alive"] and not c["r7_label_cannot_see_deletion"]
                    and not c["d_row_display_only"] and c["ref_layout_equals_pooled"] in (True, "not applicable"))
        assert g["may_touch_pass"] is ok and (g["reason"] == analysis.GATE_HOLDS) is ok
    assert analysis.PASS_SENTENCE in r.stdout
    hard = v["Q2"]["hard_rows"]
    assert sorted(v["R8"]) == sorted(hard) and sorted(v["R10"]) == sorted(hard)
    assert all(set(t) == {"id", "carrier"} for c in hard for t in v["R10"][c]["top10"])
    assert v["R7"]["status"] == "run" and set(v["R7"]["rows"]) == set(k_ref)
    s4r = json.loads((chain1.repo / ZN / "s4_results.json").read_text())
    assert v["R7"] == s4r["R7"], "S5 recomputes R7 from the tables; it must equal the S4 report"
    first = r.stdout.splitlines()[:3]
    assert [ln.split(":")[0] for ln in first] == ["S5 status"] * 3 and "exploratory False" in first[0]
    bad, nodes = per_sample_violations(res, {20, 15, 35}, set(ALL_IDS))
    assert bad == [], bad[:10]
    assert nodes > 800
    # F7: section 9's all-binomial prediction of every bar (report only)
    bp = v["binomial_prediction"]
    fl = json.loads((chain1.repo / ZN / "flips.json").read_text())
    chi2_s1 = float(np.sqrt(34 / analysis._st.chi2.ppf(0.025, 34)))
    bp_ok = 0
    for c in analysis.CELL_ORDER:
        x = bp["cells"][c]
        assert x["u_max"] == fl["cells"][c]["u_max"] and x["bar"] == fl["cells"][c]["u_max"] - 0.03
        assert abs(x["chi2_upper_s1"] - chi2_s1) < 1e-12 and x["within_bar"] is (x["chi2_upper_s1"] <= x["bar"])
        bp_ok += 1
    assert bp["report_only"] is True and bp["m_pooled"] == 35 and "does not define" in bp["note"] and bp_ok == 9
    assert "S5 binomial prediction (report only)" in r.stdout
    print(f"ARMS S5 healthy: exit 0 with the cohort table and the BAM directory moved away; {len(LABELLED_BLOCKS)} labelled "
          f"blocks present; K_ref {k_ref}; A = {q5['A']} ({want}); B0 {q5['B0']['count']}; R6 label readings {readings} "
          f"({len(k_ref)} rows x 3); PASS gate rows {len(gate)}, may_touch_pass {[g['may_touch_pass'] for g in gate]} as the conditions give; pooled hard rows "
          f"{hard}; ends {len(v['ends'])}; R7 recomputed equals S4's; per-sample check {nodes} nodes, 0 violations; "
          f"binomial prediction {bp_ok} cells (chi-square bound at s = 1, m = 35: {chi2_s1:.4f}; within the bar "
          f"{sum(bp['cells'][c]['within_bar'] for c in analysis.CELL_ORDER)} of 9)")
    assert readings == 3 * len(k_ref) and len(k_ref) >= 1


def test_s5_labels_on_every_block(world, chain1, frozen, tmp_path, monkeypatch):
    """IMPORTANT 1: every block carries exploratory / no_result / verdict_withheld with the right values in (a) the
    healthy run, (b) a spent run, (c) a run with a dead R3 at S4, (d) a pooled tripwire; a labeller that skips one
    block is caught by the same check."""
    outcomes = {}
    # (a) healthy
    res_a = json.loads((chain1.repo / ZN / "result.json").read_text())
    outcomes["healthy"] = label_problems(res_a, False, False, False)
    # (b) spent: the ledger holds `started` only
    repo, run = copy_state((chain1.repo, chain1.run), tmp_path / "b")
    led = repo / lock.LEDGER
    led.write_text("\n".join(led.read_text().splitlines()[:2]) + "\n")
    r = s5(world, repo, run)
    res_b = json.loads((repo / ZN / "result.json").read_text())
    outcomes["spent"] = label_problems(res_b, True, True, False)
    assert r.returncode == 2 and res_b["computed"] is True and res_b["summary"].startswith("no verdict moves")
    assert "S5 (EXPLORATORY)" in r.stdout and stops(r.stdout)[0].startswith("STOP: R9: the ledger is in state 'started'")
    assert any(x.startswith("R9") for x in res_b["status"]["no_result"])
    # (c) R3 dead at S4: n_gb x 1.5 for one TEST sample (the dependency is a parameter of the arm)
    repo, run = copy_state(frozen, tmp_path / "c")
    with redirect_stdout(io.StringIO()):
        st4 = analysis.arm_test(ns(repo, run, world.cohort_full),
                                n_gb_fn=functools.partial(mc.inflated_n_gb, bam_name="XT05.bam", factor=1.5))
    assert st4 == 2 and lock.ledger_state(repo) == "finished"
    r = s5(world, repo, run)
    res_c = json.loads((repo / ZN / "result.json").read_text())
    outcomes["R3 dead at S4"] = label_problems(res_c, False, True, False)
    assert r.returncode == 2 and any("R3" in x and "S4" in x for x in res_c["status"]["no_result"])
    # (d) a pooled tripwire (the pooled cell result doctored in-process: every cell's pooled tripwire fires)
    repo, run = copy_state((chain1.repo, chain1.run), tmp_path / "d")
    real_cc = analysis.cell_cohort

    def tripwire_cc(*a, **k):
        cc = real_cc(*a, **k)
        cc["all"]["tripwire_fires"] = True
        return cc

    monkeypatch.setattr(analysis, "cell_cohort", tripwire_cc)
    with redirect_stdout(io.StringIO()):
        st5 = analysis.run_s5(ns(repo, run, s5=True, jobs=None))
    monkeypatch.setattr(analysis, "cell_cohort", real_cc)
    res_d = json.loads((repo / ZN / "result.json").read_text())
    outcomes["pooled tripwire"] = label_problems(res_d, False, False, True)
    assert st5 == 2 and any("pooled" in x for x in res_d["status"]["verdict_withheld"])
    # amendment 1 H1: a labelled run grants nothing (run_s5 applies gate_under_labels); the healthy run grants a row
    assert any(r["may_touch_pass"] for r in res_a["pass_gate"]["value"]["rows"])
    assert res_b["pass_gate"]["value"]["rows"], "the spent copy of the healthy run has gate rows"
    for tag, res in (("spent", res_b), ("R3 dead at S4", res_c), ("pooled tripwire", res_d)):
        rows = res["pass_gate"]["value"]["rows"]
        assert all(r["may_touch_pass"] is False and r["reason"].startswith("the run is labelled") for r in rows), tag
    # the mutant: a labeller that leaves one block (R8) unlabelled; the same check names exactly that block
    real_label = analysis.label_blocks
    monkeypatch.setattr(analysis, "label_blocks", lambda blocks, status: {**real_label(blocks, status), "R8": blocks["R8"]})
    repo, run = copy_state((chain1.repo, chain1.run), tmp_path / "m")
    with redirect_stdout(io.StringIO()):
        analysis.run_s5(ns(repo, run, s5=True, jobs=None))
    res_m = json.loads((repo / ZN / "result.json").read_text())
    mutant = label_problems(res_m, False, False, False)
    summary = {k: (len(p), n) for k, (p, n) in outcomes.items()}
    print(f"ARMS S5 labels: {len(outcomes)} runs x {len(LABELLED_BLOCKS)} blocks checked, (problems, blocks) per run "
          f"{summary}; mutant skipping R8: problems {mutant[0]}")
    assert all(p == [] and n == len(LABELLED_BLOCKS) for p, n in outcomes.values()), outcomes
    assert mutant[0] == ["R8: labels missing"]


def test_s5_without_s4_results(world, chain1, tmp_path):
    """--s5 recomputes the S4 checks and R7 from the tables: a missing s4_results.json is said, and S5 goes on."""
    repo, run = copy_state((chain1.repo, chain1.run), tmp_path)
    (repo / ZN / "s4_results.json").unlink()
    r = s5(world, repo, run)
    res = json.loads((repo / ZN / "result.json").read_text())
    want = json.loads((chain1.repo / ZN / "result.json").read_text())
    same = {b: res[b] == want[b] for b in LABELLED_BLOCKS}
    print(f"ARMS S5 without s4_results.json: exit {r.returncode}; said {'s4_results.json missing' in r.stdout}; blocks equal "
          f"to the healthy result {sum(same.values())} of {len(same)}")
    assert r.returncode == 0, r.stdout + r.stderr
    assert "s4_results.json missing" in r.stdout and res["status"]["notes"]
    assert all(same.values()), same


def test_s5_input_mismatch_stops(world, chain1, tmp_path):
    repo, run = copy_state((chain1.repo, chain1.run), tmp_path / "a")
    (repo / ZN / "result.json").unlink()
    with open(run / "tables_test.tsv", "ab") as fh:
        fh.write(b"# edited\n")
    r = s5(world, repo, run)
    st = stops(r.stdout)
    print(f"ARMS S5 input mismatch: exit {r.returncode}; {st[0][:60] if st else ''!r}; result.json written "
          f"{(repo / ZN / 'result.json').exists()}")
    assert r.returncode == 2 and len(st) == 1 and "tables_test.tsv" in st[0] and st[0].startswith("STOP: R9: S5 inputs")
    assert not (repo / ZN / "result.json").exists()


def test_s5_refusals(world, frozen, chain1, tmp_path):
    """F4: --s5 with a fresh ledger (S4 has not run) refuses with exit 1 and writes nothing. F5: --s5 refuses --split,
    --carriers, --site-file and --out-dir values that are not the repository's own files."""
    outcomes = {}
    repo, run = copy_state(frozen, tmp_path / "fresh")
    r = s5(world, repo, run)
    outcomes["fresh ledger"] = (r.returncode, "fresh" in r.stderr, (repo / ZN / "result.json").exists())
    repo, run = copy_state((chain1.repo, chain1.run), tmp_path / "paths")
    (repo / ZN / "result.json").unlink()
    other = tmp_path / "other"
    other.mkdir()
    shutil.copy(repo / lock.SPLIT, other / "plan_split.tsv")
    shutil.copy(repo / lock.CARRIERS, other / "carriers.tsv")
    for opt, val in (("--split", other / "plan_split.tsv"), ("--carriers", other / "carriers.tsv"),
                     ("--site-file", other / "plan_split.tsv"), ("--out-dir", other)):
        r = run_py(ANALYSIS_PY, "--s5", "--repo", repo, "--run-dir", run, opt, val, cwd=world.base)
        outcomes[opt] = (r.returncode, opt in r.stderr, (repo / ZN / "result.json").exists() or (other / "result.json").exists())
    print(f"ARMS S5 refusals: {len(outcomes)} cases checked (exit, reason named, result.json written): {outcomes}")
    assert outcomes == {k: (1, True, False) for k in ("fresh ledger", "--split", "--carriers", "--site-file", "--out-dir")}


def test_s5_refuses_arguments_of_other_steps(world, chain1, tmp_path):
    """--s5 refuses (exit 1, the argument named, nothing written) the arguments that belong to --arm ref / --arm test
    instead of ignoring them."""
    repo, run = copy_state((chain1.repo, chain1.run), tmp_path / "state")
    (repo / ZN / "result.json").unlink()
    cases = {"--cohort": ("--cohort", world.cohort_full), "--positives": ("--positives", world.positives),
             "--s2a-dir": ("--s2a-dir", world.s2a), "--restart": ("--restart",),
             "--s3-stops-accepted": ("--s3-stops-accepted", "made-up"), "--keep-s3-binary": ("--keep-s3-binary",),
             "--noise-counts": ("--noise-counts", world.bins["noise_counts"]), "--smoke-count": ("--smoke-count",),
             "--jobs": ("--jobs", JOBS)}
    outcomes = {}
    for name, extra in cases.items():
        r = run_py(ANALYSIS_PY, "--s5", "--repo", repo, "--run-dir", run, *extra, cwd=world.base)
        outcomes[name] = (r.returncode, name in r.stderr and "--s5 does not take" in r.stderr,
                          (repo / ZN / "result.json").exists())
    r = s5(world, repo, run)
    print(f"ARMS S5 arguments of other steps: {len(outcomes)} cases checked (exit, named, result.json written): {outcomes}; "
          f"plain --s5 afterwards exit {r.returncode}")
    assert outcomes == {n: (1, True, False) for n in cases}, outcomes
    assert len(outcomes) == 9
    assert r.returncode == 0, r.stdout + r.stderr


def test_s5_checks_the_frozen_files(world, chain1, tmp_path):
    """F8: --s5 first checks every locked file against lock.json (lock.verify_locked) and refuses on a mismatch (a
    locked file edited after S4: STOP: R9, exit 2, nothing written); it also refits the direction-1 constants and cut from
    the tables and stops when they differ from ref_results.json (a constant tampered before the freeze: the lock holds
    the tampered file, so verify_locked passes and the refit catches it)."""
    outcomes = {}
    for rel in (f"{ZN}/flips.json", f"{ZN}/analysis.py", f"{ZN}/plan_work/carriers.tsv"):
        repo, run = copy_state((chain1.repo, chain1.run), tmp_path / Path(rel).name)
        (repo / ZN / "result.json").unlink()
        with open(repo / rel, "ab") as fh:
            fh.write(b"\n")
        r = s5(world, repo, run)
        st = stops(r.stdout)
        outcomes[rel] = (r.returncode, len(st) == 1 and st[0].startswith("STOP: R9: ") and rel in st[0],
                         (repo / ZN / "result.json").exists())
    repo, run = copy_state((chain1.repo, chain1.run), tmp_path / "constant")
    (repo / ZN / "result.json").unlink()
    p = repo / ZN / "ref_results.json"
    rr = json.loads(p.read_text())
    row = rr["results"]["direction_1"]["rows"][0]
    rr["results"]["direction_1"]["directions"]["1"]["constants"][row]["b_ref"] += 1e-9
    p.write_bytes(analysis.dump_json(rr))
    lk = json.loads((repo / lock.LOCK_JSON).read_text())
    lk["files"][f"{ZN}/ref_results.json"] = hashlib.sha256(p.read_bytes()).hexdigest()  # as if tampered before the freeze
    (repo / lock.LOCK_JSON).write_bytes(lock._dump_lock(lk))
    lock.verify_locked(repo)
    r = s5(world, repo, run)
    st = stops(r.stdout)
    outcomes["b_ref tampered by 1e-9"] = (r.returncode, len(st) == 1 and st[0].startswith("STOP: R9: ") and "direction-1" in st[0]
                                          and "constants" in st[0], (repo / ZN / "result.json").exists())
    print(f"ARMS S5 frozen files: {len(outcomes)} cases checked (exit, the R9 line naming it, result.json written): {outcomes}")
    assert outcomes == {k: (2, True, False) for k in (f"{ZN}/flips.json", f"{ZN}/analysis.py", f"{ZN}/plan_work/carriers.tsv",
                                                        "b_ref tampered by 1e-9")}, outcomes


def _status_ref_results(s2a_stops=()):
    """A minimal ref_results.json for s5_status: every S3 check alive."""
    alive = {"R3": {c: {"alive": True} for c in analysis.CELL_ORDER}, "R4": {"differing_pairs": 0},
             "R5": {c: {"stop": False} for c in analysis.CELL_ORDER},
             "tripwire": {c: {"fires": False} for c in analysis.CELL_ORDER}}
    return {"results": alive, "stops": [], "s2a": {"sha256": {}, "stops": list(s2a_stops)}}


def test_s5_status_when_s5_arithmetic_fails():
    """F12: when the S5 arithmetic fails (blocks None), the stops S4 reported still count: R3 / R4 lines go into
    no_result, R5 / tripwire lines into verdict_withheld (they used to vanish). F3: an S2a stop recorded in
    ref_results.json goes into no_result."""
    s4_reported = ["STOP: R3: cell A: median n_voters/n_gb 0.8000 (in [0.88, 1.00]: False), 0 sample(s) above 1.00, 0 plain "
                   "sample(s) below the median clause (IDs in the results file)",
                   "STOP: R4: 2 differing (sample, cell) pair(s) between the two implementations (of 270 checked, both arms)",
                   "STOP: R5: cell E: SD of z_w 0.5000 below lo_m 0.7000 (m = 15): the lower tripwire; a look for double counting",
                   "STOP: lower tripwire: cell BC: s*sqrt((m-1)/chi2_0.001) = 0.9000 below 1.0 (m = 15): no verdict until "
                   "double counting is ruled out",
                   "STOP: S4 arithmetic: ValueError: made-up"]
    st = analysis.s5_status("finished", _status_ref_results(), None, s4_reported, [], "S5 arithmetic: ValueError: made-up")
    nr, vw = st["no_result"], st["verdict_withheld"]
    placed = {ln[:22]: (any(ln in x for x in nr), any(ln in x for x in vw)) for ln in s4_reported}
    st2 = analysis.s5_status("finished", _status_ref_results(["STOP: A2: S2a ended with a stop: made-up"]), None, [], [], None)
    print(f"ARMS S5 status without blocks: {len(s4_reported)} S4 lines placed (no_result, verdict_withheld): {placed}; "
          f"S2a stop recorded -> no_result {st2['no_result']}")
    assert placed == {s4_reported[0][:22]: (True, False), s4_reported[1][:22]: (True, False),
                      s4_reported[2][:22]: (False, True), s4_reported[3][:22]: (False, True),
                      s4_reported[4][:22]: (False, True)}
    assert any("S5 arithmetic" in x for x in vw)
    assert len(st2["no_result"]) == 1 and "STOP: A2: S2a ended with a stop: made-up" in st2["no_result"][0]
    assert st2["verdict_withheld"] == []
    assert len(nr) == 2 and len(vw) == 4  # R3, R4 | R5, tripwire, S4 arithmetic, S5 arithmetic


def test_k_ref_empty_whole_chain(world, tmp_path):
    """F14: REF samples whose D6 share varies from sample to sample (s well above 1): no row is hard on the reference
    half alone, K_ref is empty. S3, freeze, S4 and S5 run; Q5, B0, R6 and R7 are "no row" (R7 at S4 and at S5), the PASS
    gate has no row, and Q1-Q4, R5, R8 and the other blocks are present."""
    repo = make_repo(tmp_path / "repo", world)
    run = tmp_path / "run"
    r3 = s3(world, repo, run, world.cohort_wide)
    assert r3.returncode == 0, r3.stdout + r3.stderr
    rr = json.loads((repo / ZN / "ref_results.json").read_text())
    assert rr["results"]["K_ref"]["rows"] == [] and rr["results"]["direction_1"] == {"status": "no row", "rows": []}
    freeze(world, repo)
    out = _chain(world, repo, run, world.cohort_wide)
    assert out.r4.returncode == 0, out.r4.stdout + out.r4.stderr
    s4r = json.loads((repo / ZN / "s4_results.json").read_text())
    res = json.loads((repo / ZN / "result.json").read_text())
    v = {b: res[b]["value"] for b in LABELLED_BLOCKS}
    no_row = {"S4 R7": s4r["R7"]["status"], "Q5": v["Q5"]["status"], "B0": v["B0"]["status"], "R6": v["R6"]["status"],
              "R7": v["R7"]["status"], "pass_gate": v["pass_gate"]["status"]}
    present = {"Q1": sorted(v["Q1"]) == sorted(analysis.CELL_ORDER), "Q2": "hard_rows" in v["Q2"], "Q3": "s_B_P" in v["Q3"],
               "Q4": v["Q4"]["decision"] in ("D43", "D29"), "R5": sorted(v["R5"]) == sorted(analysis.CELL_ORDER),
               "R8": sorted(v["R8"]) == sorted(v["Q2"]["hard_rows"]), "cells": len(v["cells"]) == 9,
               "binomial_prediction": len(v["binomial_prediction"]["cells"]) == 9}
    print(f"ARMS K_ref empty: S3 exit {r3.returncode} (K_ref []), S4 exit {out.r4.returncode}, S5 exit {out.r5.returncode}; "
          f"'no row' blocks {no_row}; present {present}; pooled hard rows {v['Q2']['hard_rows']}; S5 status "
          f"{res['status']['no_result']}, {res['status']['verdict_withheld']}")
    assert (r3.returncode, out.r4.returncode, out.r5.returncode) == (0, 0, 0), out.r5.stdout + out.r5.stderr
    assert no_row == {k: "no row" for k in no_row} and all(present.values()) and len(present) == 8
    assert "S5 Q5: no row (K_ref empty)" in out.r5.stdout and "S4 R7: no row (K_ref empty)" in out.r4.stdout
    assert v["pass_gate"]["rows"] == [] and res["computed"] is True


# ---------------------------------------------------------------- determinism

@pytest.fixture(scope="module")
def chain2(world, tmp_path_factory):
    base = tmp_path_factory.mktemp("chain2")
    repo = make_repo(base / "repo", world)
    run = base / "run"
    r = s3(world, repo, run, world.cohort_s3)
    assert r.returncode == 0, r.stdout + r.stderr
    freeze(world, repo)
    out = _chain(world, repo, run)
    out.r3 = r
    return out


def test_determinism_whole_chain(healthy, chain1, chain2):
    assert chain2.r4.returncode == 0 and chain2.r5.returncode == 0, chain2.r4.stdout + chain2.r5.stdout
    out_files = ["flips.json", "ref_results.json", "thin.json", "run_hashes.tsv", "s4_results.json", "result.json", "lock.json"]
    run_files = sorted(p.name for p in chain1.run.iterdir())

    def masked(f, repo):
        """ref_results.json records the git HEAD of its temp repository (F9), and lock.json holds the sha256 of
        ref_results.json: both are compared with that one field masked (the rest byte for byte)."""
        data = (repo / ZN / f).read_bytes()
        if f == "ref_results.json":
            d = json.loads(data)
            assert re.fullmatch(r"[0-9a-f]{40}", d["git_head"])
            d["git_head"] = "masked"
            return analysis.dump_json(d)
        if f == "lock.json":
            d = json.loads(data)
            d["files"][f"{ZN}/ref_results.json"] = "masked"
            return lock._dump_lock(d)
        return data

    differ = [f for f in out_files if masked(f, chain1.repo) != masked(f, chain2.repo)]
    differ += [f for f in run_files if (chain1.run / f).read_bytes() != (chain2.run / f).read_bytes()]
    # the ledger lines hold HEAD and the sha256 of lock.json (which differs through the masked git_head of F9)
    mask = re.compile(r"\t[0-9a-f]{40}\t[0-9a-f]{64}$")
    l1 = [mask.sub("\tHEAD\tLOCK", ln) for ln in ledger_lines(chain1.repo)]
    l2 = [mask.sub("\tHEAD\tLOCK", ln) for ln in ledger_lines(chain2.repo)]
    heads_differ = ledger_lines(chain1.repo) != ledger_lines(chain2.repo)
    print(f"ARMS determinism: {len(out_files)} out-dir files and {len(run_files)} run-dir files compared across two whole "
          f"chains (ref_results.json with git_head masked, lock.json with its ref_results.json entry masked); differing "
          f"{differ}; ledgers equal with HEAD and the lock sha256 masked {l1 == l2} (unmasked they differ: {heads_differ})")
    assert differ == [] and l1 == l2 and len(l1) == 3
    assert len(run_files) == (20 + 15 + 15) + 5
    assert sorted(p.name for p in chain2.run.iterdir()) == run_files


# ---------------------------------------------------------------- a planted effect comes out

def test_planted_effect_comes_out(world, frozen, tmp_path):
    repo, run = copy_state(frozen, tmp_path)
    out = _chain(world, repo, run, world.cohort_planted, binary=world.bins["noise_counts"])  # the S3 binary given explicitly
    assert out.r4.returncode == 0 and out.r5.returncode == 0, out.r4.stdout + out.r4.stderr + out.r5.stdout + out.r5.stderr
    res = json.loads((repo / ZN / "result.json").read_text())
    q5 = res["Q5"]["value"]
    k_ref = q5["rows"]
    middle = [c for c in k_ref if c in ("B_T", "C_T", "B_P", "C_P", "BC")]
    if middle:
        how = f"Q5 (K_ref {k_ref} holds {middle})"
        alarms = []
        for d in q5["directions"].values():
            alarms += d["alarms"] + d["carrier_alarms"]
        got = sorted(alarms)
    else:
        hard_middle = [c for c in res["Q2"]["value"]["hard_rows"] if c in ("B_T", "C_T", "B_P", "C_P", "BC")]
        how = f"R10 (K_ref {k_ref} holds no middle row; pooled hard middle rows {hard_middle})"
        got = sorted({t["id"] for c in hard_middle for t in res["R10"]["value"][c]["top10"][:3]})
    s4r = json.loads((repo / ZN / "s4_results.json").read_text())
    print(f"ARMS planted effect: {len(PLANTED)} TEST samples with the D6 locus at half depth over sites 9-73; shown by {how}: "
          f"{got}; A = {q5.get('A')}; binary given with --noise-counts, same as S3 {s4r['noise_counts']['same_as_s3']}")
    assert got == sorted(PLANTED)
    assert middle, "the cascade selected no middle row: the planted effect is not checked by Q5 here"
    assert s4r["noise_counts"] == {"sha256": s4r["noise_counts"]["sha256"], "same_as_s3": True, "source": "--noise-counts"}
