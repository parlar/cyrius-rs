"""Control R9 (the seal): `lock.py` make / check / ledger / amend, on throw-away git repositories (made-up files only).

Every repository here is built inside a pytest temp dir. No test runs a git command that changes state on the real
repository, and no test passes the real repository root to a lock.py function (the guard in `_git` refuses it; the module fixture `_real_repo_untouched`
compares what a test could have caused in the real repository: its local config, the branch its HEAD names and the
files lock.py and analysis.py write, before and after the module).
"""
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

import lock
from helpers import REPO_DIR, ZN_DIR

LOCK_PY = ZN_DIR / "lock.py"
REAL_ROOT = REPO_DIR.resolve()

PLAN = "docs/superpowers/plans/2026-11-11-zone-noise.md"
SPLIT = "experiments/zone-noise/plan_work/plan_split.tsv"
CARRIERS = "experiments/zone-noise/plan_work/carriers.tsv"
CODE = ["cyrius-rs/examples/noise_counts.rs", "cyrius-rs/examples/noise_madeup.rs", "experiments/zone-noise/analysis.py",
        "experiments/zone-noise/lock.py", "experiments/zone-noise/gene_blind.py"]
TESTS = ["experiments/zone-noise/tests/conftest.py", "experiments/zone-noise/tests/test_a.py"]
RESULTS = ["experiments/zone-noise/ref_results.json", "experiments/zone-noise/flips.json", "experiments/zone-noise/thin.json"]
RUN_HASHES = "experiments/zone-noise/run_hashes.tsv"
LOCK_JSON = "experiments/zone-noise/lock.json"
LEDGER = "experiments/zone-noise/ledger.tsv"
SRC_LIKE = ["cyrius-rs/src/x.rs", "cyrius-rs/data/d.txt", "cyrius-rs/Cargo.toml", "cyrius-rs/Cargo.lock"]
FORBIDDEN = [PLAN, SPLIT, CARRIERS] + RESULTS
EXPECTED_FILES = sorted([PLAN, SPLIT, CARRIERS] + CODE + TESTS + RESULTS)

H = "0" * 64
RUN_HEADER = "sample\tgroup\tfile\tsha256\n"
RUN_ROWS = [  # deliberately not in sorted order in the file
    "R2\tREF\tR2.raw.tsv\t" + "2" * 64 + "\n",
    "P1\tPOS\tP1.raw.tsv\t" + "3" * 64 + "\n",
    "R1\tREF\tR1.raw.tsv\t" + "1" * 64 + "\n",
    "R1\tREF\tR1.names.json.gz\t" + "4" * 64 + "\n",
]
LEDGER_HEADER = "event\thead\tlock_sha256\n"


# ---------------------------------------------------------------- git and repository helpers (temp dirs only)

def _clean_env():
    env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
    env.update(GIT_CONFIG_NOSYSTEM="1", GIT_CONFIG_GLOBAL=os.devnull, LC_ALL="C")
    return env


def _guard(repo):
    r = Path(repo).resolve()
    assert r != REAL_ROOT and REAL_ROOT not in r.parents, f"test helper refused the real repository: {r}"
    return r


def _git(repo, *args, check=True):
    r = subprocess.run(["git", "-C", str(_guard(repo)), "-c", "commit.gpgsign=false", *args],
                       capture_output=True, text=True, env=_clean_env())
    if check:
        assert r.returncode == 0, f"git {args} failed ({r.returncode}): {r.stderr}"
    return r


def _write(repo, rel, text):
    p = Path(repo) / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(text.encode())


def _append(repo, rel, text):
    with open(Path(repo) / rel, "ab") as fh:
        fh.write(text.encode())


def _commit(repo, msg, *paths):
    if paths:
        _git(repo, "add", "--", *paths)
    else:
        _git(repo, "add", "-A")
    _git(repo, "commit", "-q", "--allow-empty", "-m", msg)
    return _git(repo, "rev-parse", "HEAD").stdout.strip()


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _init(repo):
    repo.mkdir(parents=True, exist_ok=True)
    _guard(repo)
    _git(repo, "init", "-q", "--initial-branch=main")
    for k, v in (("user.name", "Test"), ("user.email", "test@example.invalid"), ("commit.gpgsign", "false"),
                 ("core.autocrlf", "false")):
        _git(repo, "config", "--local", k, v)


def _build_to_code(repo):
    """`plan:` and `code:` commits with stand-in files; results and run_hashes.tsv in the working tree (untracked)."""
    _init(repo)
    _write(repo, ".gitattributes", "* text=auto\n")
    _write(repo, ".gitignore", "__pycache__/\n")
    _write(repo, PLAN, "# plan\nband 0.9\n")
    _write(repo, SPLIT, "sample\thalf\nR1\tREF\nT1\tTEST\n")
    _write(repo, CARRIERS, "sample\tcell\n")
    for rel in SRC_LIKE:
        _write(repo, rel, f"stand-in {rel}\n")
    _commit(repo, "plan: stand-in plan")
    for rel in CODE + TESTS:
        _write(repo, rel, f"# stand-in {rel}\n")
    _commit(repo, "code: stand-in code")
    for rel in RESULTS:
        _write(repo, rel, '{"x": 1}\n')
    _write(repo, RUN_HASHES, RUN_HEADER + "".join(RUN_ROWS))


def _build_frozen(repo, freeze_msg="freeze: reference half"):
    _build_to_code(repo)
    lock.make_lock(repo)
    return _commit(repo, freeze_msg)


@pytest.fixture(scope="module")
def _template(tmp_path_factory):
    t = tmp_path_factory.mktemp("lock_template") / "repo"
    _build_frozen(t)
    return t


@pytest.fixture
def repo(_template, tmp_path):
    """A fresh copy of the frozen stand-in repository."""
    r = tmp_path / "repo"
    shutil.copytree(_template, r, symlinks=True)
    _guard(r)
    return r


# The files a test could create or change in the real repository if a temp-repo guard failed (analysis.py and lock.py
# write only these, all under experiments/zone-noise/).
REAL_WATCHED = [LOCK_JSON, LEDGER, RUN_HASHES] + RESULTS + ["experiments/zone-noise/s4_results.json",
                                                            "experiments/zone-noise/result.json"]


def real_repo_snapshot():
    """What a test could have caused in the real repository: the local git config, the branch this worktree's HEAD
    names, and the bytes (or absence) of the files that lock.py and analysis.py write. Commits and refs are NOT
    compared: other processes may commit to the real repository while the tests run; the guard `_guard` (every git
    helper of the tests) and the refusal of the real root in the run-step tests are what keep the tests off it."""
    env = _clean_env()
    out = []
    for args in (["symbolic-ref", "-q", "HEAD"], ["config", "--local", "--list"]):
        r = subprocess.run(["git", "--no-optional-locks", "-C", str(REAL_ROOT), *args], capture_output=True, text=True, env=env)
        out.append((args[0], r.returncode, r.stdout))
    for rel in REAL_WATCHED:
        p = REAL_ROOT / rel
        out.append((rel, _sha(p) if p.is_file() else None))
    return out


@pytest.fixture(scope="module", autouse=True)
def _real_repo_untouched():
    before = real_repo_snapshot()
    yield
    after = real_repo_snapshot()
    changed = [b[0] for b, a in zip(before, after) if b != a]
    assert not changed, f"the real repository changed during the tests: {changed}"


def _run_cli(*args):
    """Run `lock.py <args>` as a program; its working directory is the parent of the temp repository given by --repo."""
    repo = _guard(args[args.index("--repo") + 1])
    return subprocess.run([sys.executable, str(LOCK_PY), *args], capture_output=True, text=True, env=_clean_env(),
                          cwd=str(repo.parent))


def _tree_snapshot(repo):
    """sha256 of every file under the repository (including .git), by relative path."""
    snap = {}
    for p in sorted(Path(repo).rglob("*")):
        if p.is_file() and not p.is_symlink():
            snap[str(p.relative_to(repo))] = _sha(p)
    return snap


def _fails(repo, step, *needles):
    res = lock.check(repo)
    assert not res.ok, f"check passed but step {step} should fail"
    assert res.step == step, f"expected step {step} to fail, got step {res.step}: {res.reason}"
    assert res.passed == list(range(1, step)), f"steps passed before the failure: {res.passed}"
    for n in needles:
        assert n in res.reason, f"reason {res.reason!r} does not name {n!r}"
    return res


def _sealed(repo):
    res = lock.check(repo)
    assert res.ok, f"check failed at step {res.step}: {res.reason}"
    assert res.step is None and res.passed == [1, 2, 3, 4]
    return res


# ---------------------------------------------------------------- sealed

def test_sealed_fresh_freeze(repo):
    cases = 0
    before = _tree_snapshot(repo)
    res = _sealed(repo)
    r = _run_cli("check", "--repo", str(repo))
    assert r.returncode == 0, r.stdout + r.stderr
    assert r.stdout.splitlines() == ["R9 check: step 1 ok", "R9 check: step 2 ok", "R9 check: step 3 ok",
                                     "R9 check: step 4 ok", "R9 check: sealed"], r.stdout
    assert _tree_snapshot(repo) == before, "check changed a file of the repository (or its .git)"
    cases += 1
    print(f"R9 sealed: {cases} case checked; steps ok {res.passed}; command exit {r.returncode}; "
          f"{len(before)} files unchanged by check")
    assert cases == 1 and len(before) > 0


# ---------------------------------------------------------------- step 1

def test_step1_can_fail(tmp_path):
    cases = 0
    # (a) the commit that added lock.json does not start with `freeze:`
    a = tmp_path / "a"
    _build_frozen(a, freeze_msg="code: freeze the reference half")
    _fails(a, 1, "freeze:")
    cases += 1
    # (b) no commit added it: lock.json written but untracked
    b = tmp_path / "b"
    _build_to_code(b)
    lock.make_lock(b)
    _fails(b, 1, "no commit added")
    cases += 1
    # (c) F is not an ancestor of HEAD: HEAD on a branch made from the code commit, which lacks the freeze
    c = tmp_path / "c"
    _build_frozen(c)
    _git(c, "checkout", "-q", "-b", "other", "HEAD~1")
    _commit(c, "code: other line of work")
    _fails(c, 1, "not an ancestor")
    cases += 1
    # (d) lock.json added twice (deleted after the freeze and added again): the freeze is not unique
    d = tmp_path / "d"
    _build_frozen(d)
    keep = (d / LOCK_JSON).read_bytes()
    _git(d, "rm", "-q", "--", LOCK_JSON)
    _commit(d, "code: drop the lock")
    (d / LOCK_JSON).write_bytes(keep)
    _commit(d, "freeze: again", LOCK_JSON)
    _fails(d, 1, "2 commits added", "refs/heads/main")
    cases += 1
    print(f"R9 step 1: {cases} failing cases checked (message, untracked lock, not an ancestor, added twice); all fail at step 1")
    assert cases == 4


def test_step1_second_freeze_on_another_branch(tmp_path):
    """A second `freeze:` commit that adds lock.json on ANOTHER branch (not an ancestor of HEAD): `--all` sees it, and
    the refusal names the refs that contain each adding commit."""
    r = tmp_path / "r"
    f_main = _build_frozen(r)
    _git(r, "checkout", "-q", "-b", "other", "HEAD~1")  # the code commit, without the freeze (its files leave the tree)
    for rel in RESULTS:
        _write(r, rel, '{"x": 2}\n')
    _write(r, RUN_HASHES, RUN_HEADER + "".join(RUN_ROWS))
    lock.make_lock(r)
    f_other = _commit(r, "freeze: a second freeze on another branch")
    _git(r, "checkout", "-q", "main")
    assert _git(r, "rev-parse", "HEAD").stdout.strip() == f_main
    res = _fails(r, 1, "2 commits added", "not unique")
    named = {}
    for sha, ref in ((f_main, "refs/heads/main"), (f_other, "refs/heads/other")):
        part = f"{sha[:12]} (in {ref})"
        named[ref] = part in res.reason
    print(f"R9 step 1 second freeze on another branch: 1 case checked; refused at step 1; refs named per adding commit: {named}")
    assert named == {"refs/heads/main": True, "refs/heads/other": True}, res.reason


# ---------------------------------------------------------------- step 2

def test_step2_listed_file_changed_after_freeze(_template, tmp_path):
    files = [CODE[2], TESTS[1], PLAN, RESULTS[2]]
    for i, rel in enumerate(files):
        r = tmp_path / f"r{i}"
        shutil.copytree(_template, r)
        _append(r, rel, "changed\n")
        _commit(r, "code: change after the freeze", rel)
        _fails(r, 2, rel)
    r = tmp_path / "deleted"
    shutil.copytree(_template, r)
    _git(r, "rm", "-q", "--", RESULTS[1])
    _commit(r, "code: drop flips.json")
    _fails(r, 2, RESULTS[1], "missing")
    cli = _run_cli("check", "--repo", str(r))
    assert cli.returncode == 2, cli.stdout + cli.stderr
    out = cli.stdout.splitlines()
    assert out[0] == "R9 check: step 1 ok" and len(out) == 2 and out[1].startswith("STOP: R9 (step 2): ") and RESULTS[1] in out[1], out
    print(f"R9 step 2 listed file changed: {len(files) + 1} cases checked (code, test, plan, thin.json changed; flips.json deleted); "
          f"all fail at step 2 naming the file; command exit {cli.returncode}, last line {out[1][:22]!r}")
    assert len(files) + 1 == 5


def test_step2_new_or_deleted_test_file(_template, tmp_path):
    cases = 0
    new = "experiments/zone-noise/tests/test_new.py"
    r = tmp_path / "new"
    shutil.copytree(_template, r)
    _write(r, new, "# added after the freeze\n")
    _commit(r, "code: new test", new)
    _fails(r, 2, new, "not in lock.json")
    cases += 1
    gone = tmp_path / "gone"
    shutil.copytree(_template, gone)
    _git(gone, "rm", "-q", "--", TESTS[1])
    _commit(gone, "code: drop a test")
    _fails(gone, 2, TESTS[1])
    cases += 1
    print(f"R9 step 2 test-file set: {cases} cases checked (a tracked test file added after the freeze, a locked test file removed); both fail at step 2")
    assert cases == 2


def test_step2_run_hashes_rows(_template, tmp_path):
    outcomes = {}
    # a locked row changed
    r = tmp_path / "changed"
    shutil.copytree(_template, r)
    txt = (r / RUN_HASHES).read_text().replace("2" * 64, "5" * 64)
    _write(r, RUN_HASHES, txt)
    _commit(r, "code: edit a row", RUN_HASHES)
    outcomes["changed"] = _fails(r, 2, "run_hashes.tsv").reason
    # a locked row removed
    r = tmp_path / "removed"
    shutil.copytree(_template, r)
    txt = "".join(l for l in (r / RUN_HASHES).read_text().splitlines(keepends=True) if not l.startswith("P1\t"))
    _write(r, RUN_HASHES, txt)
    _commit(r, "code: drop a row", RUN_HASHES)
    outcomes["removed"] = _fails(r, 2, "run_hashes.tsv", "count").reason
    # TEST rows while the ledger is fresh: test BAMs were counted before `started` (committed, so step 3 is clean)
    r = tmp_path / "appended"
    shutil.copytree(_template, r)
    _append(r, RUN_HASHES, "T1\tTEST\tT1.raw.tsv\t" + "6" * 64 + "\nT2\tTEST\tT2.raw.tsv\t" + "7" * 64 + "\n")
    _commit(r, "result: test rows", RUN_HASHES)
    outcomes["appended"] = _fails(r, 2, "run_hashes.tsv", "2 TEST row(s)", "fresh").reason
    print(f"R9 step 2 run_hashes rows: {len(outcomes)} cases checked; changed, removed and TEST rows before `started` all fail at step 2: "
          f"{sorted(outcomes)}")
    assert len(outcomes) == 3


def test_step2_src_data_cargo_changed(_template, tmp_path):
    for i, rel in enumerate(SRC_LIKE):
        r = tmp_path / f"s{i}"
        shutil.copytree(_template, r)
        _append(r, rel, "changed\n")
        _commit(r, "code: touch " + rel, rel)
        _fails(r, 2, "git diff", rel)
    r = tmp_path / "new_src"
    shutil.copytree(_template, r)
    _write(r, "cyrius-rs/src/new.rs", "fn main() {}\n")
    _commit(r, "code: new source file", "cyrius-rs/src/new.rs")
    _fails(r, 2, "cyrius-rs/src/new.rs")
    print(f"R9 step 2 src/data/Cargo: {len(SRC_LIKE) + 1} cases checked (src, data, Cargo.toml, Cargo.lock, a new src file); all fail at step 2")
    assert len(SRC_LIKE) + 1 == 5


def test_step2_lock_json_tampered(_template, tmp_path):
    """The lock at HEAD must be the lock of F plus appended amendments, written in `amend:` commits."""
    cases = 0
    # (a) a hand edit of `files` to match a changed file, committed as an amend
    r = tmp_path / "a"
    shutil.copytree(_template, r)
    _append(r, CODE[2], "changed\n")
    d = json.loads((r / LOCK_JSON).read_text())
    d["files"][CODE[2]] = _sha(r / CODE[2])
    _write(r, LOCK_JSON, json.dumps(d, sort_keys=True, indent=1) + "\n")
    _commit(r, "amend: hand edit", CODE[2], LOCK_JSON)
    _fails(r, 2, "differs from the lock of the freeze", "files")
    cases += 1
    # (b) a hand-written amendment of the plan (a forbidden file)
    r = tmp_path / "b"
    shutil.copytree(_template, r)
    old = _sha(r / PLAN)
    _append(r, PLAN, "new band\n")
    d = json.loads((r / LOCK_JSON).read_text())
    d["amendments"].append({"file": PLAN, "old_sha256": old, "new_sha256": _sha(r / PLAN), "reason": "x"})
    _write(r, LOCK_JSON, json.dumps(d, sort_keys=True, indent=1) + "\n")
    _commit(r, "amend: plan", PLAN, LOCK_JSON)
    _fails(r, 2, "amendment 1", PLAN, "may not be amended")
    cases += 1
    # (c) a correct amendment, but committed under a subject that is not `amend:`
    r = tmp_path / "c"
    shutil.copytree(_template, r)
    _append(r, CODE[2], "fix\n")
    lock.amend(r, CODE[2], "off-by-one in the vote")
    _commit(r, "code: fix", CODE[2], LOCK_JSON)
    _fails(r, 2, "amend:")
    cases += 1
    # (d) an amendment whose old_sha256 is not the value in force
    r = tmp_path / "d"
    shutil.copytree(_template, r)
    _append(r, CODE[2], "fix\n")
    d = json.loads((r / LOCK_JSON).read_text())
    d["amendments"].append({"file": CODE[2], "old_sha256": H, "new_sha256": _sha(r / CODE[2]), "reason": "x"})
    _write(r, LOCK_JSON, json.dumps(d, sort_keys=True, indent=1) + "\n")
    _commit(r, "amend: broken chain", CODE[2], LOCK_JSON)
    _fails(r, 2, "amendment 1", "old_sha256")
    cases += 1
    # (e) lock.json not valid JSON
    r = tmp_path / "e"
    shutil.copytree(_template, r)
    _write(r, LOCK_JSON, "{not json\n")
    _commit(r, "amend: garbage", LOCK_JSON)
    _fails(r, 2, "lock.json")
    cases += 1
    # (f) the same content rewritten in another form (indent 2), committed under `amend:`
    r = tmp_path / "f"
    shutil.copytree(_template, r)
    d = json.loads((r / LOCK_JSON).read_text())
    _write(r, LOCK_JSON, json.dumps(d, sort_keys=True, indent=2) + "\n")
    _commit(r, "amend: reformat", LOCK_JSON)
    _fails(r, 2, "not in the form")
    cases += 1
    # (g) lock.json touched after the freeze by a non-`amend:` commit without any amendment (byte-identical re-add)
    r = tmp_path / "g"
    shutil.copytree(_template, r)
    keep = (r / LOCK_JSON).read_bytes()
    _write(r, LOCK_JSON, "{}\n")
    _commit(r, "amend: blank", LOCK_JSON)
    (r / LOCK_JSON).write_bytes(keep)
    _commit(r, "code: restore", LOCK_JSON)
    _fails(r, 2, "amend:", "code: restore")
    cases += 1
    print(f"R9 step 2 lock.json tampered: {cases} cases checked (files edited, forbidden amendment, non-amend commit, broken chain, "
          "not JSON, other form, non-amend commit without amendments); all fail at step 2")
    assert cases == 7


# ---------------------------------------------------------------- verify_locked (S5: the file-hash part of step 2)

def test_verify_locked(_template, tmp_path):
    """lock.verify_locked: every file listed in lock.json against its entry (latest amendment) and the locked
    run_hashes.tsv rows, without git and without the ledger (it passes on a copy without .git and with a spent ledger,
    and fails on an edited listed file, a missing listed file and an edited locked row)."""
    outcomes = {}
    n_files = len(json.loads((_template / LOCK_JSON).read_text())["files"])
    r = tmp_path / "nogit"
    shutil.copytree(_template, r, ignore=shutil.ignore_patterns(".git"))
    _write(r, LEDGER, LEDGER_HEADER + "started\t" + "a" * 40 + "\t" + H + "\n")  # the ledger is not part of it
    outcomes["sealed copy without .git"] = lock.verify_locked(r)
    for name, rel, edit in (("listed file edited", CODE[2], "append"), ("listed file missing", RESULTS[1], "delete"),
                            ("locked row edited", RUN_HASHES, "row")):
        r = tmp_path / name.replace(" ", "_")
        shutil.copytree(_template, r, ignore=shutil.ignore_patterns(".git"))
        if edit == "append":
            _append(r, rel, "changed after S4\n")
        elif edit == "delete":
            (r / rel).unlink()
        else:
            _write(r, rel, (r / rel).read_text().replace("2" * 64, "5" * 64))
        with pytest.raises(lock.LockError) as e:
            lock.verify_locked(r)
        outcomes[name] = (rel in str(e.value) or "run_hashes.tsv" in str(e.value), str(e.value)[:60])
    # an amendment in force: the amended file passes, and the old bytes fail
    r = tmp_path / "amended"
    shutil.copytree(_template, r)
    _guard(r)
    old = (r / CODE[2]).read_bytes()
    _append(r, CODE[2], "fix\n")
    lock.amend(r, CODE[2], "made-up fix")
    outcomes["amended file"] = lock.verify_locked(r)
    (r / CODE[2]).write_bytes(old)
    with pytest.raises(lock.LockError, match="differs from the locked"):
        lock.verify_locked(r)
    outcomes["amended file, old bytes back"] = "refused"
    print(f"R9 verify_locked: {len(outcomes)} cases checked: {outcomes}")
    assert outcomes["sealed copy without .git"] == n_files and outcomes["amended file"] == n_files
    assert all(outcomes[k][0] for k in ("listed file edited", "listed file missing", "locked row edited")), outcomes
    assert len(outcomes) == 6


# ---------------------------------------------------------------- amendments

def test_amend_then_sealed_latest_entry_wins(repo):
    rel = CODE[2]
    v0 = _sha(repo / rel)
    _append(repo, rel, "fix 1\n")
    _commit(repo, "code: fix 1", rel)
    _fails(repo, 2, rel)
    lock.amend(repo, rel, "fix 1: wrong sign")
    _commit(repo, "amend: fix 1", LOCK_JSON)
    _sealed(repo)
    v1_bytes = (repo / rel).read_bytes()
    v1 = _sha(repo / rel)
    _append(repo, rel, "fix 2\n")
    r = _run_cli("amend", "--repo", str(repo), "--file", rel, "--reason", "fix 2: missing case")
    assert r.returncode == 0, r.stdout + r.stderr
    _commit(repo, "amend: fix 2", rel, LOCK_JSON)
    _sealed(repo)
    d = json.loads((repo / LOCK_JSON).read_text())
    am = d["amendments"]
    assert [(a["file"], a["old_sha256"], a["new_sha256"]) for a in am] == [(rel, v0, v1), (rel, v1, _sha(repo / rel))]
    assert d["files"][rel] == v0, "amend edited `files`"
    # the first amendment's version no longer passes: the latest entry wins
    (repo / rel).write_bytes(v1_bytes)
    _commit(repo, "code: back to fix 1", rel)
    _fails(repo, 2, rel)
    print(f"R9 amendment: 1 file amended twice ({len(am)} entries); fails before amend, passes after each amend, "
          "the earlier amended version fails (latest entry wins)")
    assert len(am) == 2


def test_amend_refusals(repo):
    lock_before = (repo / LOCK_JSON).read_bytes()
    refused = []
    for rel in FORBIDDEN:
        _append(repo, rel, "changed\n")
        with pytest.raises(lock.LockError, match="may not be amended"):
            lock.amend(repo, rel, "a reason")
        refused.append(rel)
    _write(repo, "experiments/zone-noise/other.py", "x\n")
    for rel in ["experiments/zone-noise/other.py", "cyrius-rs/src/x.rs"]:
        with pytest.raises(lock.LockError, match="not listed"):
            lock.amend(repo, rel, "a reason")
        refused.append(rel)
    _append(repo, CODE[2], "fix\n")
    for reason in ["", "   \t"]:
        with pytest.raises(lock.LockError, match="empty reason"):
            lock.amend(repo, CODE[2], reason)
        refused.append(f"reason {reason!r}")
    with pytest.raises(lock.LockError, match="unchanged"):
        lock.amend(repo, CODE[0], "a reason")
    refused.append("unchanged " + CODE[0])
    r = _run_cli("amend", "--repo", str(repo), "--file", PLAN, "--reason", "x")
    assert r.returncode == 1 and "may not be amended" in r.stderr, r.stdout + r.stderr
    refused.append("command line: plan")
    assert (repo / LOCK_JSON).read_bytes() == lock_before, "a refused amend changed lock.json"
    print(f"R9 amend refusals: {len(refused)} cases checked ({len(FORBIDDEN)} forbidden files, 2 unlisted, 2 empty reasons, "
          "1 unchanged, 1 command line); lock.json unchanged")
    assert len(refused) == len(FORBIDDEN) + 2 + 2 + 1 + 1 == 12


# ---------------------------------------------------------------- step 3

def test_step3_can_fail(_template, tmp_path):
    def fresh(name):
        r = tmp_path / name
        shutil.copytree(_template, r)
        return r
    cases = 0
    r = fresh("zn_untracked")
    _write(r, "experiments/zone-noise/scratch.txt", "x\n")
    _fails(r, 3, "experiments/zone-noise/scratch.txt")
    cases += 1
    r = fresh("zn_modified")
    lines = (r / RUN_HASHES).read_text().splitlines(keepends=True)
    _write(r, RUN_HASHES, lines[0] + "".join(reversed(lines[1:])))  # rows reordered: step 2 passes (same locked rows), not committed
    _fails(r, 3, RUN_HASHES)
    cases += 1
    r = fresh("crate_untracked")
    _write(r, "cyrius-rs/src/new.rs", "fn main() {}\n")
    _fails(r, 3, "cyrius-rs/src/new.rs")
    cases += 1
    r = fresh("crate_modified")
    _append(r, "cyrius-rs/Cargo.toml", "[dependencies]\n")
    _fails(r, 3, "cyrius-rs/Cargo.toml")
    cases += 1
    r = fresh("plan_staged")
    keep = (r / PLAN).read_bytes()
    _append(r, PLAN, "staged change\n")
    _git(r, "add", "--", PLAN)
    (r / PLAN).write_bytes(keep)  # working tree as locked, index differs
    _fails(r, 3, PLAN)
    cases += 1
    r = fresh("plan_untracked")
    _git(r, "rm", "-q", "--cached", "--", PLAN)  # the plan becomes untracked, bytes unchanged
    _fails(r, 3, PLAN)
    cases += 1
    passing = 0
    r = fresh("root_untracked")
    _write(r, "paper.pdf", "%PDF stand-in\n")
    _write(r, "notes/n.txt", "x\n")
    _sealed(r)
    passing += 1
    r = fresh("ignored_pycache")
    _write(r, "experiments/zone-noise/__pycache__/analysis.cpython-312.pyc", "x")
    _write(r, "experiments/zone-noise/tests/__pycache__/test_a.cpython-312.pyc", "x")
    _sealed(r)
    passing += 1
    print(f"R9 step 3: {cases} failing cases checked (untracked and modified under experiments/zone-noise and cyrius-rs, "
          f"plan staged and untracked), all fail at step 3; {passing} passing cases (untracked in root, ignored __pycache__)")
    assert (cases, passing) == (6, 2)


# ---------------------------------------------------------------- step 4

def test_step4_can_fail(_template, tmp_path):
    cases = 0
    r = tmp_path / "started"
    shutil.copytree(_template, r)
    lock.ledger_started(r)
    _commit(r, "result: spent", LEDGER)
    _fails(r, 4, "ledger")
    cases += 1
    r = tmp_path / "missing"
    shutil.copytree(_template, r)
    _git(r, "rm", "-q", "--", LEDGER)
    _commit(r, "result: no ledger")
    _fails(r, 4, "ledger", "missing")
    cases += 1
    r = tmp_path / "header"
    shutil.copytree(_template, r)
    _write(r, LEDGER, "event\thead\tlock\n")
    _commit(r, "result: other header", LEDGER)
    _fails(r, 4, "ledger")
    cases += 1
    print(f"R9 step 4: {cases} failing cases checked (committed started line, missing ledger, wrong header); all fail at step 4")
    assert cases == 3


def test_order_lowest_step_reported(_template, tmp_path):
    cases = 0
    # steps 2 and 3 would fail: a committed code change and an untracked file
    r = tmp_path / "s23"
    shutil.copytree(_template, r)
    _append(r, CODE[2], "changed\n")
    _commit(r, "code: change", CODE[2])
    _write(r, "experiments/zone-noise/scratch.txt", "x\n")
    _fails(r, 2, CODE[2])
    (r / "experiments/zone-noise/scratch.txt").unlink()
    _git(r, "revert", "--no-edit", "HEAD")
    _write(r, "experiments/zone-noise/scratch.txt", "x\n")
    _fails(r, 3, "scratch.txt")  # with the step-2 cause removed, step 3 is reported
    cases += 1
    # steps 1 and 4 would fail: freeze message wrong and a committed started line
    r = tmp_path / "s14"
    _build_frozen(r, freeze_msg="code: not a freeze")
    head = _git(r, "rev-parse", "HEAD").stdout.strip()
    _append(r, LEDGER, f"started\t{head}\t{_sha(r / LOCK_JSON)}\n")  # by hand: ledger_started refuses an unsealed repository
    _commit(r, "result: x", LEDGER)
    _fails(r, 1, "freeze:")
    cases += 1
    # an unstaged edit of the plan is both unclean (step 3) and a hash change (step 2): step 2 is reported
    r = tmp_path / "plan_edit"
    shutil.copytree(_template, r)
    _append(r, PLAN, "edited, not committed\n")
    _fails(r, 2, PLAN)
    cases += 1
    print(f"R9 order: {cases} cases with two failing steps checked; the lower step is reported (2 before 3, 1 before 4, "
          "unstaged plan edit at 2)")
    assert cases == 3


# ---------------------------------------------------------------- ledger

def test_ledger_started_finished(repo):
    assert lock.ledger_state(repo) == "fresh"
    head = _git(repo, "rev-parse", "HEAD").stdout.strip()
    lock_sha = _sha(repo / LOCK_JSON)
    refusals = 0
    with pytest.raises(lock.LockError, match="started"):
        lock.ledger_finished(repo)  # finished without started
    refusals += 1
    assert (repo / LEDGER).read_text() == LEDGER_HEADER
    lock.ledger_started(repo)
    assert lock.ledger_state(repo) == "started"
    lines = (repo / LEDGER).read_text().splitlines()
    assert lines[1].split("\t") == ["started", head, lock_sha], lines
    with pytest.raises(lock.LockError, match="seal does not hold"):
        lock.ledger_started(repo)  # a second started (the uncommitted ledger line fails the seal before the state check)
    refusals += 1
    lock.ledger_finished(repo)
    assert lock.ledger_state(repo) == "finished"
    raw = (repo / LEDGER).read_bytes()
    assert raw == (LEDGER_HEADER + f"started\t{head}\t{lock_sha}\nfinished\t{head}\t{lock_sha}\n").encode()
    with pytest.raises(lock.LockError):
        lock.ledger_started(repo)
    refusals += 1
    with pytest.raises(lock.LockError):
        lock.ledger_finished(repo)
    refusals += 1
    assert (repo / LEDGER).read_bytes() == raw, "a refused ledger call changed the ledger"
    print(f"R9 ledger: fresh -> started -> finished with {len(raw.decode().splitlines()) - 1} lines after the header; "
          f"{refusals} refusals checked (finished before started, second started, started and finished after finished); ledger unchanged by refusals")
    assert len(raw.decode().splitlines()) - 1 == 2 and refusals == 4


def test_ledger_finished_refuses_changed_lock(repo):
    cases = 0
    lock.ledger_started(repo)
    _append(repo, CODE[2], "fix\n")
    d = json.loads((repo / LOCK_JSON).read_text())
    d["amendments"].append({"file": CODE[2], "old_sha256": d["files"][CODE[2]], "new_sha256": _sha(repo / CODE[2]), "reason": "x"})
    _write(repo, LOCK_JSON, json.dumps(d, sort_keys=True, indent=1) + "\n")
    before = (repo / LEDGER).read_bytes()
    with pytest.raises(lock.LockError, match="lock.json"):
        lock.ledger_finished(repo)
    assert (repo / LEDGER).read_bytes() == before
    assert lock.ledger_state(repo) == "started"
    cases += 1
    print(f"R9 ledger finished after a lock change: {cases} case checked; refused, state stays started (the test half is spent)")
    assert cases == 1


def test_ledger_finished_refuses_moved_head(repo):
    cases = 0
    lock.ledger_started(repo)
    _commit(repo, "code: a commit during the sealed run")
    before = (repo / LEDGER).read_bytes()
    with pytest.raises(lock.LockError, match="HEAD"):
        lock.ledger_finished(repo)
    assert (repo / LEDGER).read_bytes() == before
    assert lock.ledger_state(repo) == "started"
    cases += 1
    print(f"R9 ledger finished after HEAD moved: {cases} case checked; refused, state stays started")
    assert cases == 1


def test_amend_refused_after_started(repo):
    cases = 0
    lock.ledger_started(repo)
    _append(repo, CODE[2], "fix\n")
    before = (repo / LOCK_JSON).read_bytes()
    with pytest.raises(lock.LockError, match="ledger"):
        lock.amend(repo, CODE[2], "fix during the sealed run")
    assert (repo / LOCK_JSON).read_bytes() == before
    cases += 1
    print(f"R9 amend after started: {cases} case checked; refused, lock.json unchanged")
    assert cases == 1


def test_ledger_bad_ledgers_are_spent(repo):
    head = "a" * 40
    ls = "b" * 64
    s = f"started\t{head}\t{ls}\n"
    f = f"finished\t{head}\t{ls}\n"
    bad = {
        "two started": LEDGER_HEADER + s + s,
        "two started then finished": LEDGER_HEADER + s + s + f,
        "finished without started": LEDGER_HEADER + f,
        "started finished started": LEDGER_HEADER + s + f + s,
        "two finished": LEDGER_HEADER + s + f + f,
        "unknown line": LEDGER_HEADER + s + "note\tx\ty\n",
        "missing header": s + f,
        "empty file": "",
        "blank line": LEDGER_HEADER + "\n",
        "no final newline": LEDGER_HEADER + s + f.rstrip("\n"),
        "CRLF": LEDGER_HEADER.replace("\n", "\r\n") + s.replace("\n", "\r\n"),
        "short sha": LEDGER_HEADER + f"started\t{head[:7]}\t{ls}\n",
        "finished with another lock sha": LEDGER_HEADER + s + f"finished\t{head}\t{'c' * 64}\n",
        "finished with another head": LEDGER_HEADER + s + f"finished\t{'d' * 40}\t{ls}\n",
    }
    states = {}
    for name, text in bad.items():
        (repo / LEDGER).write_bytes(text.encode())
        states[name] = lock.ledger_state(repo)
    (repo / LEDGER).unlink()
    states["missing file"] = lock.ledger_state(repo)
    good = {"fresh": LEDGER_HEADER, "started": LEDGER_HEADER + s, "finished": LEDGER_HEADER + s + f}
    good_states = {}
    for name, text in good.items():
        (repo / LEDGER).write_bytes(text.encode())
        good_states[name] = lock.ledger_state(repo)
    not_spent = {k: v for k, v in states.items() if v != "spent"}
    print(f"R9 ledger bad ledgers: {len(states)} cases checked, {len(states) - len(not_spent)} give spent; "
          f"{len(good_states)} good ledgers give {good_states}")
    assert not not_spent, not_spent
    assert len(states) == 15
    assert good_states == {"fresh": "fresh", "started": "started", "finished": "finished"}


def test_ledger_started_refuses_unsealed(_template, tmp_path):
    """ledger_started runs the seal itself: on a repository where check fails it refuses and writes nothing."""
    cases = 0
    r = tmp_path / "untracked"
    shutil.copytree(_template, r)
    _write(r, "experiments/zone-noise/scratch.txt", "x\n")
    before = (r / LEDGER).read_bytes()
    with pytest.raises(lock.LockError, match=r"seal does not hold.*STOP: R9 \(step 3\)"):
        lock.ledger_started(r)
    assert (r / LEDGER).read_bytes() == before and lock.ledger_state(r) == "fresh"
    cases += 1
    r = tmp_path / "changed_code"
    shutil.copytree(_template, r)
    _append(r, CODE[2], "changed\n")
    _commit(r, "code: change after the freeze", CODE[2])
    with pytest.raises(lock.LockError, match=r"seal does not hold.*STOP: R9 \(step 2\)"):
        lock.ledger_started(r)
    assert (r / LEDGER).read_bytes() == before and lock.ledger_state(r) == "fresh"
    cases += 1
    print(f"R9 ledger_started on an unsealed repository: {cases} cases checked (step 3 and step 2 failing); refused, ledger unchanged")
    assert cases == 2


def test_check_unexpected_errors_are_one_line_stops(_template, tmp_path, monkeypatch):
    """An exception that is not a LockError fails its step with a one-line `STOP: R9` reason (no traceback), and a git
    failure with several lines of stderr is flattened to one line."""
    cases = 0
    # (a) a step raising an unexpected multi-line error
    r = tmp_path / "a"
    shutil.copytree(_template, r)
    def boom(_repo):
        raise ValueError("first line\nsecond line")
    monkeypatch.setattr(lock, "_step3", boom)
    res = _fails(r, 3, "ValueError", "first line", "second line")
    assert len(res.lines()[-1].splitlines()) == 1 and "\n" not in res.reason, res.reason
    monkeypatch.undo()
    cases += 1
    # (b) a locked file that cannot be read (PermissionError inside step 2)
    r = tmp_path / "b"
    shutil.copytree(_template, r)
    p = r / RESULTS[0]
    p.chmod(0)
    try:
        if os.access(p, os.R_OK):  # running as root: the file stays readable; fail loudly rather than skip
            pytest.fail("cannot make a file unreadable here (running as root?)")
        res = _fails(r, 2, "PermissionError")
        assert "\n" not in res.reason
    finally:
        p.chmod(0o644)
    cases += 1
    # (c) a corrupt object: `git show F:lock.json` fails with several lines of stderr
    r = tmp_path / "c"
    shutil.copytree(_template, r)
    blob = _git(r, "rev-parse", f"HEAD:{LOCK_JSON}").stdout.strip()
    obj = r / ".git" / "objects" / blob[:2] / blob[2:]
    obj.chmod(0o644)
    obj.write_bytes(b"garbage")
    raw = subprocess.run(["git", "-C", str(r), "show", f"HEAD:{LOCK_JSON}"], capture_output=True, text=True, env=_clean_env())
    stderr_lines = len(raw.stderr.strip().splitlines())
    assert raw.returncode != 0 and stderr_lines >= 2, raw.stderr
    res = _fails(r, 2, "git show", "corrupt")
    assert "\n" not in res.reason and len(res.lines()[-1].splitlines()) == 1, res.reason
    cli = _run_cli("check", "--repo", str(r))
    assert cli.returncode == 2 and cli.stdout.splitlines()[-1].startswith("STOP: R9 (step 2): ") and "Traceback" not in cli.stdout + cli.stderr
    cases += 1
    print(f"R9 check unexpected errors: {cases} cases checked (an unexpected multi-line error, an unreadable locked file, "
          f"a corrupt object with {stderr_lines} lines of git stderr); each is a one-line STOP at its step")
    assert cases == 3


# ---------------------------------------------------------------- make

def test_make_content_and_determinism(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    _build_to_code(a)
    _build_to_code(b)
    _append(a, RUN_HASHES, "T9\tTEST\tT9.raw.tsv\t" + "8" * 64 + "\n")  # a TEST row is not locked
    _append(b, RUN_HASHES, "T9\tTEST\tT9.raw.tsv\t" + "8" * 64 + "\n")
    lock.make_lock(a)
    r = _run_cli("make", "--repo", str(b))
    assert r.returncode == 0, r.stdout + r.stderr
    ra, rb = (a / LOCK_JSON).read_bytes(), (b / LOCK_JSON).read_bytes()
    assert ra == rb, "two identical repositories gave different lock.json"
    assert ra.endswith(b"\n") and b"\r" not in ra
    d = json.loads(ra)
    assert ra.decode() == json.dumps(d, sort_keys=True, indent=1) + "\n"
    assert sorted(d) == ["amendments", "files", "format", "run_hashes_rows"]
    assert d["format"] == "zone-noise-lock-v1" and d["amendments"] == []
    assert sorted(d["files"]) == EXPECTED_FILES, sorted(d["files"])
    for rel, h in d["files"].items():
        assert h == _sha(a / rel), rel
    locked = sorted(RUN_ROWS, key=lambda l: (l.split("\t")[0], l.split("\t")[2]))
    assert d["run_hashes_rows"] == {"groups": ["REF", "POS"], "n_rows": 4,
                                    "sha256": hashlib.sha256("".join(locked).encode()).hexdigest()}
    assert (a / LEDGER).read_bytes() == LEDGER_HEADER.encode()
    print(f"R9 make: 2 identical repositories, lock.json byte-identical ({len(ra)} bytes, LF only, final newline); "
          f"{len(d['files'])} files listed (expected {len(EXPECTED_FILES)}), {d['run_hashes_rows']['n_rows']} locked rows (1 TEST row excluded)")
    assert len(d["files"]) == len(EXPECTED_FILES) == 13


def test_make_refusals(tmp_path):
    refused = []
    for rel in [CODE[2], RESULTS[2], RUN_HASHES, TESTS[1], PLAN]:
        r = tmp_path / f"miss{len(refused)}"
        _build_to_code(r)
        (r / rel).unlink()
        with pytest.raises(lock.LockError, match="missing"):
            lock.make_lock(r)
        assert not (r / LOCK_JSON).exists() and not (r / LEDGER).exists(), "make wrote a file before refusing"
        refused.append("missing " + rel)
    # overwrite: an existing lock.json
    r = tmp_path / "over"
    _build_to_code(r)
    _write(r, LOCK_JSON, "{}\n")
    with pytest.raises(lock.LockError, match="exists"):
        lock.make_lock(r)
    assert (r / LOCK_JSON).read_text() == "{}\n" and not (r / LEDGER).exists()
    refused.append("lock.json exists")
    cli = _run_cli("make", "--repo", str(r))
    assert cli.returncode == 1 and "exists" in cli.stderr, cli.stdout + cli.stderr
    refused.append("command line: lock.json exists")
    # a ledger with more than its header
    r = tmp_path / "ledger"
    _build_to_code(r)
    _write(r, LEDGER, LEDGER_HEADER + "started\t" + "a" * 40 + "\t" + "b" * 64 + "\n")
    with pytest.raises(lock.LockError, match="ledger"):
        lock.make_lock(r)
    assert not (r / LOCK_JSON).exists()
    refused.append("ledger with a started line")
    # run_hashes.tsv without any REF or POS row, or with a wrong header
    for name, text in (("no locked rows", RUN_HEADER + "T1\tTEST\tT1.raw.tsv\t" + "6" * 64 + "\n"),
                       ("wrong header", "sample\tfile\tsha256\n"),
                       ("unknown group", RUN_HEADER + "X1\tOTHER\tX1.raw.tsv\t" + "6" * 64 + "\n"),
                       ("duplicate row", RUN_HEADER + RUN_ROWS[0] + RUN_ROWS[0])):
        r = tmp_path / name.replace(" ", "_")
        _build_to_code(r)
        _write(r, RUN_HASHES, text)
        with pytest.raises(lock.LockError, match="run_hashes.tsv"):
            lock.make_lock(r)
        assert not (r / LOCK_JSON).exists() and not (r / LEDGER).exists()
        refused.append(name)
    # an existing header-only ledger is kept as it is
    r = tmp_path / "keep"
    _build_to_code(r)
    _write(r, LEDGER, LEDGER_HEADER)
    lock.make_lock(r)
    assert (r / LEDGER).read_bytes() == LEDGER_HEADER.encode() and (r / LOCK_JSON).is_file()
    print(f"R9 make refusals: {len(refused)} cases checked (5 missing files, lock.json exists x2, ledger not empty, "
          "4 bad run_hashes.tsv); nothing written by a refusal; a header-only ledger is accepted")
    assert len(refused) == 12
