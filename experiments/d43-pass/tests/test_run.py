"""Tests of experiments/d43-pass/run.py on made-up data only: controls C1-C6, count, verdict, P1, P2, end-to-end run."""
import hashlib
import json
import subprocess
from pathlib import Path

import pytest

import madeup_cohort as mc
from helpers import CRATE_DIR, SITE_FILE

BED = CRATE_DIR / "data" / "CYP2D6_region_38.bed"
REAL_Q = Path(__file__).resolve().parent.parent / "q_samples.tsv"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def git(repo, *args):
    r = subprocess.run(["git", "-C", str(repo), *args], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout.strip()


@pytest.fixture
def env(tmp_path):
    """A good environment: a pinned file, a list, no ledger, a throwaway repo with a base commit."""
    repo = tmp_path / "repo"
    repo.mkdir()
    git(repo, "init", "-q")
    git(repo, "config", "user.email", "t@example.org")
    git(repo, "config", "user.name", "t")
    (repo / "other").mkdir()
    (repo / "other" / "a").write_text("a\n")
    git(repo, "add", "-A")
    git(repo, "commit", "-q", "-m", "base")
    base = git(repo, "rev-parse", "HEAD")
    pinned = tmp_path / "pinned.bin"
    pinned.write_bytes(b"made-up bytes\n")
    pins = tmp_path / "pins.sha256"
    pins.write_text(f"{sha(pinned)}  {pinned}\n")
    q = tmp_path / "q.tsv"
    q.write_text("sample\tcall\ttruth\tfilter\nMU1\t*1/*1\t*1/*1\tPASS\nMU2\t*2/*2\t*2/*2\tPASS\n")
    return {"repo": repo, "base": base, "pinned": pinned, "pins": pins, "q": q, "q_sha": sha(q),
            "ledger": tmp_path / "ledger.tsv"}


def checks(rm, e, **over):
    a = dict(pins=e["pins"], qfile=e["q"], ledger=e["ledger"], repo=e["repo"], base=e["base"], q_sha=e["q_sha"], out=None)
    a.update(over)
    return {name: ok for name, ok, _ in rm.run_checks(a["pins"], a["qfile"], a["ledger"], a["repo"], a["base"], a["q_sha"],
                                                       out=a["out"])}


# ---- C1-C4

def test_good_environment_passes_all(rm, env):
    assert checks(rm, env) == {"C1 pins": True, "C2 list": True, "C3 once": True, "C4 no caller change": True,
                               "C8 clean tree": True}
    assert checks(rm, env, out=env["ledger"].parent / "fresh")["C7 fresh out"] is True


def test_c1_changed_byte_fails(rm, env):
    b = bytearray(env["pinned"].read_bytes())
    b[0] ^= 1
    env["pinned"].write_bytes(bytes(b))
    res = checks(rm, env)
    assert res["C1 pins"] is False
    assert all(v for k, v in res.items() if k != "C1 pins")


def test_c2_changed_row_fails(rm, env):
    env["q"].write_text(env["q"].read_text().replace("*2/*2\t*2/*2", "*2/*3\t*2/*2"))
    res = checks(rm, env)
    assert res["C2 list"] is False
    assert all(v for k, v in res.items() if k != "C2 list")


def test_c2_real_list_matches_constant(rm):
    assert rm.check_list(REAL_Q)[0] is True
    assert rm.Q_SHA256 == "dca1d790a167a65c586d5a234d4d23c4526aaeff9e9929e34724ec256982503e"


def test_c3_started_line_fails_and_run_writes_nothing(rm, env, tmp_path):
    env["ledger"].write_text("started\tabc\tdef\t2026-01-01T00:00:00Z\n")
    before = env["ledger"].read_text()
    assert checks(rm, env)["C3 once"] is False
    out = tmp_path / "out"
    rc = rm.main(["run", "--pins", str(env["pins"]), "--q-samples", str(env["q"]), "--q-sha256", env["q_sha"],
                  "--ledger", str(env["ledger"]), "--repo", str(env["repo"]), "--base", env["base"],
                  "--out", str(out), "--binary", "/nonexistent/binary"])
    assert rc == 1
    assert env["ledger"].read_text() == before
    assert not out.exists()


def test_c3_ledger_without_started_is_ok(rm, env):
    env["ledger"].write_text("note\tnothing\n")
    assert checks(rm, env)["C3 once"] is True


def test_c4_cyrius_rs_change_fails_other_ok(rm, env):
    repo = env["repo"]
    (repo / "other" / "b").write_text("b\n")
    git(repo, "add", "-A")
    git(repo, "commit", "-q", "-m", "other only")
    assert checks(rm, env)["C4 no caller change"] is True
    (repo / "cyrius-rs").mkdir()
    (repo / "cyrius-rs" / "x").write_text("x\n")
    git(repo, "add", "-A")
    git(repo, "commit", "-q", "-m", "touch caller")
    res = checks(rm, env)
    assert res["C4 no caller change"] is False
    assert all(v for k, v in res.items() if k not in ("C4 no caller change", "C8 clean tree"))  # C8 is clean: committed


def test_check_cli_exit_codes(rm, env):
    base = ["check", "--pins", str(env["pins"]), "--q-samples", str(env["q"]), "--q-sha256", env["q_sha"],
            "--ledger", str(env["ledger"]), "--repo", str(env["repo"]), "--base", env["base"],
            "--out", str(env["ledger"].parent / "check_out_absent")]  # not the real out/, committed after the run
    assert rm.main(base) == 0
    env["ledger"].write_text("started\tx\ty\tz\n")
    assert rm.main(base) == 1


# ---- C6

def test_c6_foreign_sample_refused(rm):
    rm.refuse_foreign(["A", "B", "HG00423"], ["A", "B"])  # good: no error
    with pytest.raises(ValueError, match="NA99999"):
        rm.refuse_foreign(["A", "NA99999"], ["A", "B"])
    with pytest.raises(ValueError):
        rm.refuse_foreign(["HG00096"], ["A"])


# ---- C5

def judged_block(status, z=0.5):
    return {"status": "ok", "rows": [{"name": "zone_D43", "judged": True, "status": status,
                                      "measured": {"k": 1, "n": 2, "n_gb": 3, "d6_share": 0.5, "z_prime": z},
                                      "reason": ""}]}


def test_c5_count_exact(rm):
    blocks = {
        "S1": judged_block("fits"),
        "S2": judged_block("fits"),
        "S3": judged_block("does_not_fit", -4.0),
        "S4": {"status": "not_judged", "rows": [{"name": "zone_D43", "judged": False, "status": "not_judged",
                                                 "measured": {}, "reason": "n_gb 300 < 323"}]},
        "S5": {"status": "error", "error": "boom"},
        "S6": {"status": "ok", "rows": [{"name": "total_cn", "judged": True, "status": "fits"}]},
        "S7": None,
        "HG00423": judged_block("does_not_fit", 9.0),
    }
    c = rm.count(blocks)
    assert (c["J"], c["A"]) == (3, 1)
    assert c["not_judged"] == [("S4", "n_gb 300 < 323")]
    assert c["failures"] == [("S5", "error block: boom"), ("S6", "no zone_D43 row"), ("S7", "JSON or Evidence missing")]


def test_c5_hg00423_never_counted_even_as_failure(rm):
    c = rm.count({"S1": judged_block("fits"), "HG00423": None})
    assert (c["J"], c["A"], c["not_judged"], c["failures"]) == (1, 0, [], [])


# ---- verdict

@pytest.mark.parametrize("J,A,p1,p2,ctl,fail,want", [
    (64, 0, True, True, False, [], "no result"),
    (64, 0, True, True, True, [("S", "x")], "no result"),
    (10, 5, True, True, False, [], "no result"),     # no result beats inconclusive and No
    (39, 0, True, True, True, [], "inconclusive"),
    (40, 0, True, True, True, [], "Yes"),
    (0, 0, True, True, True, [], "inconclusive"),
    (39, 3, True, True, True, [], "inconclusive"),   # inconclusive beats No
    (40, 2, True, True, True, [], "No"),
    (64, 5, True, True, True, [], "No"),
    (64, 2, False, False, True, [], "No"),
    (64, 1, True, True, True, [], "Yes"),
    (64, 0, True, True, True, [], "Yes"),
    (64, 0, False, True, True, [], "no result"),     # catch part failing: the rule is broken
    (64, 1, True, False, True, [], "no result"),
    (64, 0, False, False, True, [], "no result"),
])
def test_verdict_branches(rm, J, A, p1, p2, ctl, fail, want):
    assert rm.verdict(J, A, p1, p2, ctl, fail) == want


# ---- P1

def test_p1_table_matches_plan(rm):
    ok, rows = rm.p1(rm.frozen_constants())
    assert ok is True
    got = {(float(s), n): round(v, 4) for s, n, v in rows}
    assert got[(0.25, 284)] == got[(0.75, 380)] == got[(0.25, 438)] == 1.0
    assert (got[(0.5, 284)], got[(0.5, 380)], got[(0.5, 438)]) == (0.0013, 0.0011, 0.0011)


def test_p1_fails_with_wrong_cut(rm):
    c = dict(rm.frozen_constants())
    c["cut"] = 100.0  # nothing is flagged: the swap values drop to 0
    assert rm.p1(c)[0] is False


def test_p1_cli(rm, capsys):
    assert rm.main(["p1"]) == 0
    out = capsys.readouterr().out
    assert "0.0013" in out and "P1 holds" in out


# ---- P2

def test_p2_green_and_cli(rm, bins, capsys):
    ok, rows = rm.p2(bins["numbers"], rm.frozen_constants())
    assert ok is True and len(rows) == 8
    assert all(r[5] for r in rows)
    assert {r[1]: r[4] for r in rows} == {"swap": True, "twin": False}


def test_p2_cut_mutation_fails(rm, bins, capsys):
    """Mutation check: with the cut at 100 the swap is no longer flagged, so P2 must fail."""
    ok, rows = rm.p2(bins["numbers"], rm.frozen_constants(), cut=100.0, seeds=(20261401,))
    assert ok is False
    swap = next(r for r in rows if r[1] == "swap")
    assert swap[4] is False and swap[5] is False  # numbers still match, the flag is gone
    assert rm.main(["p2", "--numbers", str(bins["numbers"]), "--cut", "100.0"]) == 1


def test_p2_wrong_numbers_fail(rm, bins, monkeypatch):
    table = dict(rm.P2_TABLE)
    (sk, sn, sg), twin = table[20261401]
    table[20261401] = ((sk + 1, sn, sg), twin)
    monkeypatch.setattr(rm, "P2_TABLE", table)
    assert rm.p2(bins["numbers"], rm.frozen_constants(), seeds=(20261401,))[0] is False


# ---- end-to-end run on made-up data

def test_run_end_to_end(rm, env, bins, tmp_path):
    bench = tmp_path / "bench"
    bench.mkdir()
    layout = mc.locus_layout(SITE_FILE)
    lines = []
    for i, s in enumerate(["MU1", "MU2", "HG00423"]):
        bam = mc.write_locus_sample(bench, f"{s}_pgx_regions", layout=layout, seed=20261501 + i, q=0.75,
                                    control_bed=BED, control_depth=40, sm=s)
        for f in (bam, Path(str(bam) + ".bai")):
            lines.append(f"{sha(f)}  {f}")
    env["pins"].write_text("\n".join(lines) + "\n")
    out = tmp_path / "out"
    argv = ["run", "--pins", str(env["pins"]), "--q-samples", str(env["q"]), "--q-sha256", env["q_sha"],
            "--ledger", str(env["ledger"]), "--repo", str(env["repo"]), "--base", env["base"],
            "--bench", str(bench), "--binary", str(bins["cyrius"]), "--numbers", str(bins["numbers"]),
            "--out", str(out), "--skip-build"]
    assert rm.main(argv) == 0
    led = env["ledger"].read_text().splitlines()
    assert [l.split("\t")[0] for l in led] == ["started", "finished"]
    started = led[0].split("\t")
    assert started[1] == git(env["repo"], "rev-parse", "HEAD") and started[2] == sha(bins["cyrius"])
    summary = json.loads((out / "summary.json").read_text())
    for key in ("J", "A", "not_judged", "failures", "HG00423_evidence", "p1", "p2", "controls", "verdict", "z_prime", "hg00423_failure"):
        assert key in summary
    # made-up BAMs give no plain call: D43 rows exist but are not judged
    assert summary["J"] == 0 and summary["A"] == 0 and summary["failures"] == []
    assert sorted(s for s, _ in summary["not_judged"]) == ["MU1", "MU2"]
    assert summary["p1"] is True and summary["p2"] is True
    assert summary["verdict"] == "inconclusive"
    assert summary["hg00423_failure"] is None
    assert isinstance(summary["HG00423_evidence"], dict) and "rows" in summary["HG00423_evidence"]
    tsv = (out / "results.tsv").read_text().splitlines()
    assert tsv[0].split("\t")[:3] == ["sample", "in_q", "call_changed"] and len(tsv) == 4
    # a second run is refused and changes nothing
    before = env["ledger"].read_text()
    assert rm.main(argv) == 1
    assert env["ledger"].read_text() == before


# ---- fix round: P1/P2 before started, guarded run, fresh out, clean tree, names, HG00423, missing tests

import os
import stat

NUMBERS_ERR = "numbers"


def script(path, body):
    path.write_text("#!/bin/sh\n" + body)
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return path


@pytest.fixture
def fake(rm, env, tmp_path, monkeypatch):
    """A run environment with fake executables and a fast P1/P2; run_sample is patched per test."""
    exe = script(tmp_path / "fake_bin", "exit 0\n")
    monkeypatch.setattr(rm, "p2", lambda *a, **k: (True, []))
    out = tmp_path / "out"
    argv = ["run", "--pins", str(env["pins"]), "--q-samples", str(env["q"]), "--q-sha256", env["q_sha"],
            "--ledger", str(env["ledger"]), "--repo", str(env["repo"]), "--base", env["base"],
            "--bench", str(tmp_path / "bench"), "--binary", str(exe), "--numbers", str(exe),
            "--out", str(out), "--skip-build"]
    return {"argv": argv, "out": out, "exe": exe}


def test_bogus_numbers_stops_before_started(rm, env, fake):
    argv = fake["argv"][:]
    argv[argv.index("--numbers") + 1] = "/nonexistent/numbers"
    assert rm.main(argv) != 0
    assert not env["ledger"].exists()
    assert not fake["out"].exists()


def test_non_executable_binary_stops_before_started(rm, env, fake, tmp_path):
    plain = tmp_path / "plain"
    plain.write_text("x")
    argv = fake["argv"][:]
    argv[argv.index("--binary") + 1] = str(plain)
    assert rm.main(argv) == 1
    assert not env["ledger"].exists() and not fake["out"].exists()


def test_p1_false_or_raising_stops_before_started(rm, env, fake, monkeypatch):
    monkeypatch.setattr(rm, "p1", lambda c: (False, []))
    assert rm.main(fake["argv"]) == 1
    assert not env["ledger"].exists() and not fake["out"].exists()
    monkeypatch.setattr(rm, "p1", lambda c: (True, []))
    monkeypatch.setattr(rm, "p2", lambda *a, **k: (False, []))
    assert rm.main(fake["argv"]) == 1
    assert not env["ledger"].exists() and not fake["out"].exists()
    def boom(*a, **k):
        raise RuntimeError("numbers broke")
    monkeypatch.setattr(rm, "p2", boom)
    assert rm.main(fake["argv"]) == 1
    assert not env["ledger"].exists() and not fake["out"].exists()


def test_build_failure_stops_before_started(rm, env, fake, monkeypatch):
    argv = [a for a in fake["argv"] if a != "--skip-build"]
    monkeypatch.setattr(rm, "build_binaries", lambda crate: (False, "cargo build failed"))
    assert rm.main(argv) == 1
    assert not env["ledger"].exists() and not fake["out"].exists()
    calls = []
    monkeypatch.setattr(rm, "build_binaries", lambda crate: calls.append(crate) or (True, "ok"))
    monkeypatch.setattr(rm, "run_sample", lambda *a: (judged_block("fits"), "*1/*1"))
    assert rm.main(argv) == 0 and len(calls) == 1


def test_build_command_is_the_cargo_one(rm, monkeypatch, tmp_path):
    seen = {}
    def fake_run(cmd, **kw):
        seen["cmd"], seen["cwd"] = cmd, kw.get("cwd")
        return subprocess.CompletedProcess(cmd, 0, "", "")
    monkeypatch.setattr(rm.subprocess, "run", fake_run)
    assert rm.build_binaries(tmp_path)[0] is True
    assert seen["cmd"] == ["cargo", "build", "--release", "--bin", "cyrius-rs", "--example", "evidence_numbers"]
    assert seen["cwd"] == tmp_path


def test_aborted_run_is_finished_with_no_result(rm, env, fake, monkeypatch):
    n = []
    def runner(binary, bench, out, s):
        n.append(s)
        if len(n) == 2:
            raise RuntimeError("disk on fire")
        return judged_block("fits"), "*1/*1"
    monkeypatch.setattr(rm, "run_sample", runner)
    assert rm.main(fake["argv"]) != 0
    led = [l.split("\t") for l in env["ledger"].read_text().splitlines()]
    assert [l[0] for l in led] == ["started", "finished"]
    assert led[1][2] == "no result (aborted: RuntimeError)"
    summary = json.loads((fake["out"] / "summary.json").read_text())
    assert summary["verdict"] == "no result" and "disk on fire" in summary["error"]
    assert (fake["out"] / "results.tsv").exists()


def test_c7_nonempty_out_refused_before_started(rm, env, fake):
    fake["out"].mkdir()
    (fake["out"] / "old.json").write_text("{}")
    assert rm.main(fake["argv"]) == 1
    assert not env["ledger"].exists()
    assert [p.name for p in fake["out"].iterdir()] == ["old.json"]
    assert checks(rm, env, out=fake["out"])["C7 fresh out"] is False
    (fake["out"] / "old.json").unlink()
    assert checks(rm, env, out=fake["out"])["C7 fresh out"] is True  # empty existing dir is fine


def test_c8_uncommitted_caller_change_fails(rm, env):
    repo = env["repo"]
    (repo / "cyrius-rs").mkdir()
    (repo / "cyrius-rs" / "x").write_text("x\n")
    assert checks(rm, env)["C8 clean tree"] is False   # untracked
    git(repo, "add", "-A")
    git(repo, "commit", "-q", "-m", "caller")
    assert checks(rm, env)["C8 clean tree"] is True
    (repo / "cyrius-rs" / "x").write_text("changed\n")
    assert checks(rm, env)["C8 clean tree"] is False   # modified
    git(repo, "checkout", "--", "cyrius-rs/x")
    d = repo / "experiments" / "d43-pass"
    d.mkdir(parents=True)
    (d / "run.py").write_text("print(1)\n")
    assert checks(rm, env)["C8 clean tree"] is False   # the script itself is dirty
    (d / "run.py").unlink()
    (d / "out").mkdir()
    (d / "out" / "f").write_text("x")
    (d / "ledger.tsv").write_text("x")
    assert checks(rm, env)["C8 clean tree"] is True    # out/ and ledger.tsv are excluded


def test_check_cli_has_c7_c8(rm, env, capsys, tmp_path):
    base = ["check", "--pins", str(env["pins"]), "--q-samples", str(env["q"]), "--q-sha256", env["q_sha"],
            "--ledger", str(env["ledger"]), "--repo", str(env["repo"]), "--base", env["base"],
            "--out", str(tmp_path / "o")]
    assert rm.main(base) == 0
    out = capsys.readouterr().out
    assert "C7 fresh out: ok" in out and "C8 clean tree: ok" in out


def test_c6_names_in_run(rm, env, fake, monkeypatch):
    for body in ("sample\tcall\ttruth\tfilter\n../x\t*1/*1\t*1/*1\tPASS\n",
                 "sample\tcall\ttruth\tfilter\nMU1\t*1/*1\t*1/*1\tPASS\nMU1\t*1/*1\t*1/*1\tPASS\n",
                 "sample\tcall\ttruth\tfilter\nMU1\t*1/*1\t*1/*1\tPASS\nHG00423\t*1/*1\t*1/*1\tPASS\n",
                 "sample\tcall\ttruth\tfilter\nA B\t*1/*1\t*1/*1\tPASS\n"):
        env["q"].write_text(body)
        argv = fake["argv"][:]
        argv[argv.index("--q-sha256") + 1] = sha(env["q"])
        assert rm.main(argv) == 1
        assert not env["ledger"].exists() and not fake["out"].exists()


def test_check_names(rm):
    rm.check_names(["NA12878", "HG00423"])
    for bad in (["a/b"], ["x", "x"], [""], ["a b"], ["a\n"]):
        with pytest.raises(ValueError):
            rm.check_names(bad)


def test_hg00423_failure_visible_but_never_counted(rm, env, fake, monkeypatch, capsys):
    def runner(binary, bench, out, s):
        return (None, None) if s == "HG00423" else (judged_block("fits"), "*1/*1")
    monkeypatch.setattr(rm, "run_sample", runner)
    assert rm.main(fake["argv"]) == 0
    summary = json.loads((fake["out"] / "summary.json").read_text())
    assert summary["hg00423_failure"] == "JSON or Evidence missing"
    assert summary["J"] == 2 and summary["failures"] == [] and summary["verdict"] == "inconclusive"
    assert "hg00423_failure=JSON or Evidence missing" in capsys.readouterr().out


def test_hg00423_ok_gives_null(rm, env, fake, monkeypatch):
    monkeypatch.setattr(rm, "run_sample", lambda *a: (judged_block("fits"), "*1/*1"))
    assert rm.main(fake["argv"]) == 0
    assert json.loads((fake["out"] / "summary.json").read_text())["hg00423_failure"] is None


def test_binary_nonzero_exit_is_failure(rm, env, fake, tmp_path):
    bad = script(tmp_path / "bad_bin", "echo oops >&2\nexit 3\n")
    argv = fake["argv"][:]
    argv[argv.index("--binary") + 1] = str(bad)
    assert rm.main(argv) == 0
    s = json.loads((fake["out"] / "summary.json").read_text())
    assert [f[0] for f in s["failures"]] == ["MU1", "MU2"] and s["verdict"] == "no result"
    assert s["hg00423_failure"] == "JSON or Evidence missing"


def test_binary_exit0_empty_json_is_failure(rm, env, fake, tmp_path):
    empty = script(tmp_path / "empty_bin", "echo '{}' > \"$4/$6.json\"\n")
    argv = fake["argv"][:]
    argv[argv.index("--binary") + 1] = str(empty)
    assert rm.main(argv) == 0
    s = json.loads((fake["out"] / "summary.json").read_text())
    assert s["failures"] == [["MU1", "JSON or Evidence missing"], ["MU2", "JSON or Evidence missing"]]
    assert s["verdict"] == "no result"


def test_call_changed_true_when_list_differs(rm, env, fake, monkeypatch):
    # list calls: MU1 *1/*1, MU2 *2/*2
    calls = {"MU1": "*1/*1", "MU2": "*2/*4", "HG00423": "*1/*1"}
    monkeypatch.setattr(rm, "run_sample", lambda b, bench, o, s: (judged_block("fits"), calls[s]))
    assert rm.main(fake["argv"]) == 0
    s = json.loads((fake["out"] / "summary.json").read_text())
    assert s["calls_changed"] == ["MU2"]
    rows = [l.split("\t") for l in (fake["out"] / "results.tsv").read_text().splitlines()]
    head = rows[0]
    got = {r[0]: dict(zip(head, r)) for r in rows[1:]}
    assert (got["MU1"]["in_q"], got["MU1"]["call_changed"]) == ("1", "0")
    assert (got["MU2"]["in_q"], got["MU2"]["call_changed"]) == ("1", "1")
    assert (got["HG00423"]["in_q"], got["HG00423"]["call_changed"]) == ("0", "")


def test_results_tsv_contents(rm, env, fake, monkeypatch):
    nj = {"status": "not_judged", "rows": [{"name": "zone_D43", "judged": False, "status": "not_judged",
                                            "measured": None, "reason": "n_gb 300 < 323"}]}
    blocks = {"MU1": (judged_block("does_not_fit", -4.0), "*1/*1"), "MU2": (nj, "*2/*2"), "HG00423": (nj, "*1/*1")}
    monkeypatch.setattr(rm, "run_sample", lambda b, bench, o, s: blocks[s])
    assert rm.main(fake["argv"]) == 0
    rows = [l.split("\t") for l in (fake["out"] / "results.tsv").read_text().split("\n") if l]
    assert rows[0] == ["sample", "in_q", "call_changed", "judged", "status", "k", "n", "n_gb", "z_prime", "reason"]
    assert rows[1] == ["MU1", "1", "0", "True", "does_not_fit", "1", "2", "3", "-4.0", ""]
    assert rows[2] == ["MU2", "1", "0", "False", "not_judged", "", "", "", "", "n_gb 300 < 323"]
    assert rows[3][:3] == ["HG00423", "0", ""]
    s = json.loads((fake["out"] / "summary.json").read_text())
    assert (s["J"], s["A"]) == (1, 1) and s["not_judged"] == [["MU2", "n_gb 300 < 323"]]


def test_z_stats(rm):
    assert rm.z_stats({}) == {"n": 0, "mean": None, "sd": None, "mean_flag": False}
    one = rm.z_stats({"A": judged_block("fits", 1.0)})
    assert (one["n"], one["mean"], one["sd"], one["mean_flag"]) == (1, 1.0, None, True)
    edge = rm.z_stats({"A": judged_block("fits", 0.5), "B": judged_block("fits", 0.5)})
    assert edge["mean"] == 0.5 and edge["mean_flag"] is False        # |mean| > 0.5 is strict
    neg = rm.z_stats({"A": judged_block("fits", -0.6), "B": judged_block("fits", -0.6)})
    assert neg["mean_flag"] is True
    nj = {"status": "not_judged", "rows": [{"name": "zone_D43", "judged": False, "measured": None}]}
    mixed = rm.z_stats({"A": judged_block("fits", 0.2), "B": judged_block("fits", -0.2), "C": nj, "D": None,
                        "HG00423": judged_block("fits", 99.0)})
    assert mixed["n"] == 2 and mixed["mean"] == 0.0 and mixed["mean_flag"] is False
    nullm = {"status": "ok", "rows": [{"name": "zone_D43", "judged": True, "status": "fits", "measured": None}]}
    assert rm.z_stats({"A": nullm})["n"] == 0
