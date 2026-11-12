#!/usr/bin/env python3
"""The seal of the zone-noise experiment (plan: docs/superpowers/plans/2026-11-11-zone-noise.md, section 8 row R9,
section 12 steps 4-6): the lock file written at the `freeze:` commit, the check that must pass before the sealed
test half is read, the ledger with its `started` and `finished` lines, and amendments.

Every path is derived from `--repo` (the repository root); every git call is `git -C <repo> ...` without a shell,
read-only, independent of the user's global and system git config (and of GIT_* variables in the environment).
This module never opens a BAM, never deletes or rewrites a ledger line, and `check` changes nothing.

Usage:
  lock.py make  --repo <root>                                  write lock.json (and a header-only ledger.tsv)
  lock.py check --repo <root>                                  the seal R9; exit 0 sealed, 2 a step failed
  lock.py amend --repo <root> --file <relative path> --reason "<text>"
Exit status of make and amend: 0 done, 1 refused (`ERROR: ...` on stderr; nothing written).
"""
import argparse
import dataclasses
import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path

FORMAT = "zone-noise-lock-v1"

PLAN = "docs/superpowers/plans/2026-11-11-zone-noise.md"
SPLIT = "experiments/zone-noise/plan_work/plan_split.tsv"
CARRIERS = "experiments/zone-noise/plan_work/carriers.tsv"
CODE = (
    "cyrius-rs/examples/noise_counts.rs",
    "cyrius-rs/examples/noise_madeup.rs",
    "experiments/zone-noise/analysis.py",
    "experiments/zone-noise/lock.py",
    "experiments/zone-noise/gene_blind.py",
)
TESTS_DIR = "experiments/zone-noise/tests/"
RESULTS = (
    "experiments/zone-noise/ref_results.json",
    "experiments/zone-noise/flips.json",
    "experiments/zone-noise/thin.json",
)
RUN_HASHES = "experiments/zone-noise/run_hashes.tsv"
LOCK_JSON = "experiments/zone-noise/lock.json"
LEDGER = "experiments/zone-noise/ledger.tsv"

FIXED_FILES = (PLAN, SPLIT, CARRIERS) + CODE + RESULTS
NOT_AMENDABLE = frozenset((PLAN, SPLIT, CARRIERS) + RESULTS)  # section 12 step 4: the plan forbids changing them

RUN_HASHES_HEADER = "sample\tgroup\tfile\tsha256"
RUN_GROUPS = ("REF", "POS", "TEST")
LOCKED_GROUPS = ["REF", "POS"]

LEDGER_HEADER = "event\thead\tlock_sha256\n"
_LEDGER_LINE = re.compile(r"(started|finished)\t([0-9a-f]{40})\t([0-9a-f]{64})")
_HEX64 = re.compile(r"[0-9a-f]{64}")

SEALED_PATHS = ["cyrius-rs/src", "cyrius-rs/data", "cyrius-rs/Cargo.toml", "cyrius-rs/Cargo.lock"]
CLEAN_PATHS = ["cyrius-rs", "experiments/zone-noise", PLAN]
AMEND_KEYS = ["file", "new_sha256", "old_sha256", "reason"]


class LockError(Exception):
    """A refusal of make / amend / the ledger, or a failed piece of the seal (the message says why)."""


def _one_line(text):
    """The non-empty lines of `text`, stripped and joined by " | " (a STOP reason is one line)."""
    return " | ".join(part.strip() for part in str(text).splitlines() if part.strip())


@dataclasses.dataclass
class CheckResult:
    ok: bool
    step: object  # the number of the failed step, or None when sealed
    reason: str
    passed: list  # the step numbers that passed, in order

    def lines(self):
        out = [f"R9 check: step {s} ok" for s in self.passed]
        out.append("R9 check: sealed" if self.ok else f"STOP: R9 (step {self.step}): {self.reason}")
        return out


# ---------------------------------------------------------------- git and files

def _git_env():
    env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
    env.update(GIT_CONFIG_NOSYSTEM="1", GIT_CONFIG_GLOBAL=os.devnull, GIT_OPTIONAL_LOCKS="0", LC_ALL="C")
    return env


def _git(repo, *args, ok_codes=(0,)):
    """Run a read-only git command in `repo`; return (returncode, stdout bytes). Other exit codes raise LockError."""
    cmd = ["git", "--no-optional-locks", "-C", str(repo), "-c", "core.quotepath=false", "-c", "log.follow=false",
           "-c", "log.showSignature=false", "-c", "color.ui=false", *args]
    r = subprocess.run(cmd, capture_output=True, env=_git_env())
    if r.returncode not in ok_codes:
        raise LockError(f"git {' '.join(args)} failed ({r.returncode}): {_one_line(r.stderr.decode(errors='replace'))}")
    return r.returncode, r.stdout


def _sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def _sha256_file(repo, rel):
    p = Path(repo) / rel
    if not p.is_file():
        raise LockError(f"{rel} missing")
    return _sha256_bytes(p.read_bytes())


def _tracked_tests(repo):
    _, out = _git(repo, "ls-files", "-z", "--", TESTS_DIR)
    return sorted(x.decode() for x in out.split(b"\0") if x)


def _expected_files(repo):
    return sorted(set(FIXED_FILES) | set(_tracked_tests(repo)))


def _head(repo):
    _, out = _git(repo, "rev-parse", "--verify", "HEAD^{commit}")
    return out.decode().strip()


def _dump_lock(d):
    return (json.dumps(d, sort_keys=True, indent=1) + "\n").encode()


def _write_new(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "xb") as fh:
        fh.write(data)


# ---------------------------------------------------------------- run_hashes.tsv

def run_hash_rows(repo):
    """Every row of run_hashes.tsv as [sample, group, file, sha256], validated (header, LF, four non-empty fields, a
    known group, a sha256, no (sample, file) twice)."""
    return parse_run_hashes(Path(repo) / RUN_HASHES)


def parse_run_hashes(path):
    """The parser of run_hash_rows for a run_hashes.tsv at any path (analysis.py writes it into --out-dir)."""
    p = Path(path)
    if not p.is_file():
        raise LockError(f"{RUN_HASHES} missing")
    raw = p.read_bytes()
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        raise LockError(f"{RUN_HASHES} is not UTF-8")
    if "\r" in text or not text.endswith("\n"):
        raise LockError(f"{RUN_HASHES}: lines must end with LF only, including the last")
    lines = text[:-1].split("\n")
    if lines[0] != RUN_HASHES_HEADER:
        raise LockError(f"{RUN_HASHES}: header {lines[0]!r}, expected {RUN_HASHES_HEADER!r}")
    rows, seen = [], set()
    for i, line in enumerate(lines[1:], start=2):
        f = line.split("\t")
        if len(f) != 4 or not all(f) or f[1] not in RUN_GROUPS or not _HEX64.fullmatch(f[3]):
            raise LockError(f"{RUN_HASHES} line {i}: {line!r} is not `sample<TAB>REF|POS|TEST<TAB>file<TAB>sha256`")
        if (f[0], f[2]) in seen:
            raise LockError(f"{RUN_HASHES} line {i}: sample {f[0]!r} file {f[2]!r} appears twice")
        seen.add((f[0], f[2]))
        rows.append(f)
    return rows


def locked_rows(repo):
    """The REF and POS rows of run_hashes.tsv: {"groups", "n_rows", "sha256"} (rows sorted by sample, then file)."""
    rows = [f for f in run_hash_rows(repo) if f[1] in LOCKED_GROUPS]
    rows.sort(key=lambda f: (f[0], f[2]))
    blob = "".join("\t".join(f) + "\n" for f in rows).encode()
    return {"groups": list(LOCKED_GROUPS), "n_rows": len(rows), "sha256": _sha256_bytes(blob)}


# ---------------------------------------------------------------- the ledger

def _ledger_events(repo):
    """The event lines of the ledger as (event, head, lock_sha256), or None when the ledger is not well formed."""
    p = Path(repo) / LEDGER
    if not p.is_file():
        return None
    try:
        text = p.read_bytes().decode("utf-8")
    except UnicodeDecodeError:
        return None
    if not text.startswith(LEDGER_HEADER):
        return None
    body = text[len(LEDGER_HEADER):]
    if body and not body.endswith("\n"):
        return None
    events = []
    for line in body[:-1].split("\n") if body else []:
        m = _LEDGER_LINE.fullmatch(line)
        if not m:
            return None
        events.append(m.groups())
    return events


def ledger_state(repo):
    """"fresh" (header only), "started" (one started), "finished" (one started then one finished with the same HEAD
    and lock sha256), "spent" (anything else, including a missing or malformed ledger)."""
    ev = _ledger_events(repo)
    if ev is None:
        return "spent"
    kinds = [e[0] for e in ev]
    if kinds == []:
        return "fresh"
    if kinds == ["started"]:
        return "started"
    if kinds == ["started", "finished"] and ev[0][1:] == ev[1][1:]:
        return "finished"
    return "spent"


def _append_ledger(repo, event):
    lock_sha = _sha256_file(repo, LOCK_JSON)
    line = f"{event}\t{_head(repo)}\t{lock_sha}\n"
    with open(Path(repo) / LEDGER, "ab") as fh:
        fh.write(line.encode())
    return line


def ledger_started(repo):
    """Append `started <HEAD> <sha256 of lock.json>`. Call BEFORE any TEST BAM is opened. Runs the seal `check` itself
    and is refused unless it holds (which includes a fresh ledger)."""
    res = check(repo)
    if not res.ok:
        raise LockError(f"ledger_started: the seal does not hold ({res.lines()[-1]})")
    state = ledger_state(repo)
    if state != "fresh":
        raise LockError(f"ledger_started: {LEDGER} does not hold only its header (state {state})")
    return _append_ledger(repo, "started")


def ledger_finished(repo):
    """Append `finished <HEAD> <sha256 of lock.json>`. Refused unless the ledger holds the header and exactly one
    `started` line, and HEAD and lock.json are those of the `started` line."""
    state = ledger_state(repo)
    if state != "started":
        raise LockError(f"ledger_finished: {LEDGER} must hold the header and exactly one started line (state {state})")
    _, head, lock_sha = _ledger_events(repo)[0]
    now_head, now_lock = _head(repo), _sha256_file(repo, LOCK_JSON)
    if now_lock != lock_sha:
        raise LockError(f"ledger_finished: lock.json sha256 {now_lock} differs from the started line ({lock_sha})")
    if now_head != head:
        raise LockError(f"ledger_finished: HEAD {now_head} differs from the started line ({head})")
    return _append_ledger(repo, "finished")


# ---------------------------------------------------------------- make

def make_lock(repo):
    """Write lock.json (and a header-only ledger.tsv if there is none). Refused, writing nothing, when a listed file
    is missing, run_hashes.tsv is malformed or has no REF/POS row, lock.json exists, or the ledger is not header-only."""
    repo = Path(repo)
    if (repo / LOCK_JSON).exists():
        raise LockError(f"{LOCK_JSON} exists; make never overwrites it")
    ledger = repo / LEDGER
    write_ledger = not ledger.exists()
    if not write_ledger and ledger.read_bytes() != LEDGER_HEADER.encode():
        raise LockError(f"{LEDGER} exists and holds more than (or other than) its header line; make never overwrites it")
    files = {rel: _sha256_file(repo, rel) for rel in _expected_files(repo)}
    rows = locked_rows(repo)
    if rows["n_rows"] == 0:
        raise LockError(f"{RUN_HASHES} has no REF or POS row")
    d = {"format": FORMAT, "files": files, "run_hashes_rows": rows, "amendments": []}
    data = _dump_lock(d)
    _write_new(repo / LOCK_JSON, data)
    if write_ledger:
        _write_new(ledger, LEDGER_HEADER.encode())
    return d


# ---------------------------------------------------------------- reading and validating a lock

def _parse_lock(raw, where):
    try:
        d = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, ValueError) as e:
        raise LockError(f"{where}: not valid JSON ({e})")
    if not isinstance(d, dict) or sorted(d) != ["amendments", "files", "format", "run_hashes_rows"]:
        raise LockError(f"{where}: keys must be amendments, files, format, run_hashes_rows")
    if d["format"] != FORMAT:
        raise LockError(f"{where}: format {d['format']!r}, expected {FORMAT!r}")
    files = d["files"]
    if not isinstance(files, dict) or not all(isinstance(k, str) and isinstance(v, str) and _HEX64.fullmatch(v)
                                              for k, v in files.items()):
        raise LockError(f"{where}: `files` must map paths to sha256 values")
    rr = d["run_hashes_rows"]
    if (not isinstance(rr, dict) or sorted(rr) != ["groups", "n_rows", "sha256"] or rr["groups"] != LOCKED_GROUPS
            or type(rr["n_rows"]) is not int or not isinstance(rr["sha256"], str) or not _HEX64.fullmatch(rr["sha256"])):
        raise LockError(f"{where}: `run_hashes_rows` must be {{groups: [REF, POS], n_rows: <int>, sha256: <hex>}}")
    if not isinstance(d["amendments"], list):
        raise LockError(f"{where}: `amendments` must be a list")
    return d


def _in_force(d):
    """{file: sha256 in force}: the `files` entry, or the new_sha256 of the file's latest amendment. Validates the
    amendment entries (keys, listed and amendable file, chain old -> new, a change, a reason)."""
    force = dict(d["files"])
    for i, a in enumerate(d["amendments"], start=1):
        if not isinstance(a, dict) or sorted(a) != AMEND_KEYS:
            raise LockError(f"lock.json amendment {i}: keys must be {', '.join(AMEND_KEYS)}")
        f = a["file"]
        if f in NOT_AMENDABLE:
            raise LockError(f"lock.json amendment {i}: {f} may not be amended")
        if f not in force:
            raise LockError(f"lock.json amendment {i}: {f} is not listed in `files`")
        if not (isinstance(a["old_sha256"], str) and isinstance(a["new_sha256"], str)
                and _HEX64.fullmatch(a["old_sha256"]) and _HEX64.fullmatch(a["new_sha256"])):
            raise LockError(f"lock.json amendment {i} ({f}): old_sha256 and new_sha256 must be sha256 values")
        if a["old_sha256"] != force[f]:
            raise LockError(f"lock.json amendment {i} ({f}): old_sha256 {a['old_sha256']} is not the value in force {force[f]}")
        if a["new_sha256"] == a["old_sha256"]:
            raise LockError(f"lock.json amendment {i} ({f}): new_sha256 equals old_sha256")
        if not isinstance(a["reason"], str) or not a["reason"].strip():
            raise LockError(f"lock.json amendment {i} ({f}): empty reason")
        force[f] = a["new_sha256"]
    return force


def _read_lock(repo):
    p = Path(repo) / LOCK_JSON
    if not p.is_file():
        raise LockError(f"{LOCK_JSON} missing")
    return _parse_lock(p.read_bytes(), LOCK_JSON)


# ---------------------------------------------------------------- amend

def amend(repo, path, reason):
    """Append {file, old_sha256, new_sha256, reason} to `amendments` of lock.json (never edits `files`). Refused for a
    forbidden file, an unlisted file, an empty reason, an unchanged file, a lock that does not validate, or a ledger
    that is not header-only (the sealed run has started)."""
    repo = Path(repo)
    d = _read_lock(repo)
    force = _in_force(d)
    state = ledger_state(repo)
    if state != "fresh":
        raise LockError(f"amend: {LEDGER} is not header-only (state {state}); no amendment after the sealed run started")
    if path in NOT_AMENDABLE:
        raise LockError(f"amend: {path} may not be amended (the plan forbids changing it after the freeze)")
    if path not in d["files"]:
        raise LockError(f"amend: {path} is not listed in `files` of lock.json")
    if not isinstance(reason, str) or not reason.strip():
        raise LockError("amend: empty reason")
    new = _sha256_file(repo, path)
    if new == force[path]:
        raise LockError(f"amend: {path} unchanged (sha256 {new} is the value in force)")
    entry = {"file": path, "old_sha256": force[path], "new_sha256": new, "reason": reason}
    d["amendments"].append(entry)
    data = _dump_lock(d)
    with open(repo / LOCK_JSON, "wb") as fh:
        fh.write(data)
    return entry


# ---------------------------------------------------------------- the seal R9

def _step1(repo):
    _head(repo)
    _, out = _git(repo, "log", "--all", "--no-renames", "--diff-filter=A", "--format=%H", "--", LOCK_JSON)
    adds = out.decode().split()
    if not adds:
        raise LockError(f"no commit added {LOCK_JSON} (on any branch)")
    if len(adds) > 1:
        parts = []
        for a in adds:
            _, refs = _git(repo, "for-each-ref", "--contains", a, "--format=%(refname)")
            names = sorted(refs.decode().split()) or ["no ref"]
            parts.append(f"{a[:12]} (in {', '.join(names)})")
        raise LockError(f"{len(adds)} commits added {LOCK_JSON}: {'; '.join(parts)}; the freeze is not unique")
    f = adds[-1]
    _, msg = _git(repo, "log", "-1", "--format=%B", f)
    if not msg.decode().startswith("freeze:"):
        first = msg.decode().splitlines()[0] if msg.strip() else ""
        raise LockError(f"the commit {f[:12]} that added {LOCK_JSON} has message {first!r}, which does not start with `freeze:`")
    code, _ = _git(repo, "merge-base", "--is-ancestor", f, "HEAD", ok_codes=(0, 1))
    if code != 0:
        raise LockError(f"the freeze commit {f[:12]} is not an ancestor of HEAD")
    return f


def _step2(repo, f):
    d = _read_lock(repo)
    if (Path(repo) / LOCK_JSON).read_bytes() != _dump_lock(d):
        raise LockError(f"{LOCK_JSON} is not in the form make and amend write (sorted keys, indent 1, LF, final newline)")
    _, raw_f = _git(repo, "show", f"{f}:{LOCK_JSON}")
    d_f = _parse_lock(raw_f, f"{LOCK_JSON} at the freeze")
    if d_f["amendments"]:
        raise LockError(f"{LOCK_JSON} at the freeze already holds amendments")
    for key in ("format", "files", "run_hashes_rows"):
        if d[key] != d_f[key]:
            raise LockError(f"{LOCK_JSON}: `{key}` differs from the lock of the freeze {f[:12]} (only appended amendments are allowed)")
    force = _in_force(d)
    _, out = _git(repo, "log", "--no-renames", "--format=%H%x00%s", f"{f}..HEAD", "--", LOCK_JSON)
    for line in out.decode().splitlines():
        sha, _, subject = line.partition("\0")
        if not subject.startswith("amend:"):
            raise LockError(f"{LOCK_JSON} changed after the freeze in commit {sha[:12]} whose subject {subject!r} does not start with `amend:`")
    expected = _expected_files(repo)
    extra = sorted(set(expected) - set(force))
    if extra:
        raise LockError(f"tracked file(s) not in lock.json: {', '.join(extra)}")
    for rel in sorted(force):
        if rel not in expected:
            raise LockError(f"{rel} is in lock.json but no longer a listed file (not tracked under {TESTS_DIR})")
        _check_file_hash(repo, rel, force[rel])
    _check_locked_rows(repo, d)
    n_test = sum(1 for f in run_hash_rows(repo) if f[1] == "TEST")
    if n_test and ledger_state(repo) == "fresh":
        raise LockError(f"{RUN_HASHES} holds {n_test} TEST row(s) while the ledger is fresh: test BAMs were counted "
                        "before `started`")
    code, out = _git(repo, "diff", "--exit-code", "--no-ext-diff", "--no-textconv", "--no-renames", "--name-only",
                     f, "HEAD", "--", *SEALED_PATHS, ok_codes=(0, 1))
    if code != 0 or out.strip():
        raise LockError(f"git diff F HEAD -- {' '.join(SEALED_PATHS)}: changed {', '.join(out.decode().split())}")


def _check_file_hash(repo, rel, want):
    """A listed file must exist and have the sha256 in force."""
    p = Path(repo) / rel
    if not p.is_file():
        raise LockError(f"{rel} missing")
    h = _sha256_bytes(p.read_bytes())
    if h != want:
        raise LockError(f"{rel}: sha256 {h} differs from the locked {want}")


def _check_locked_rows(repo, d):
    """The REF/POS rows of run_hashes.tsv must be the locked rows of lock.json."""
    rows = locked_rows(repo)
    want = d["run_hashes_rows"]
    if rows["n_rows"] != want["n_rows"] or rows["sha256"] != want["sha256"]:
        raise LockError(f"{RUN_HASHES}: the REF/POS rows (count {rows['n_rows']}, sha256 {rows['sha256']}) differ from "
                        f"the locked rows (count {want['n_rows']}, sha256 {want['sha256']})")


def verify_locked(repo):
    """The file-hash part of the seal's step 2, for S5: every file listed in lock.json against its entry (or its latest
    amendment) and the locked run_hashes.tsv rows. No git command and no ledger step (S5 runs after `finished`).
    Raises LockError at the first mismatch; returns the number of files checked."""
    d = _read_lock(repo)
    force = _in_force(d)
    for rel in sorted(force):
        _check_file_hash(repo, rel, force[rel])
    _check_locked_rows(repo, d)
    return len(force)


def _step3(repo):
    _, out = _git(repo, "status", "--porcelain", "--untracked-files=all", "--ignored=no", "--", *CLEAN_PATHS)
    if out.strip():
        lines = out.decode().splitlines()
        raise LockError(f"not clean: {'; '.join(lines[:10])}" + (f"; ... ({len(lines)} lines)" if len(lines) > 10 else ""))


def _step4(repo):
    p = Path(repo) / LEDGER
    if not p.is_file():
        raise LockError(f"{LEDGER} missing")
    state = ledger_state(repo)
    if state != "fresh":
        raise LockError(f"{LEDGER} does not hold only its header line (state {state})")


def check(repo):
    """The seal R9, steps 1-4 in order, stopping at the first failure. Changes nothing. Any exception fails its step
    with a one-line reason (an unexpected one is named by its type)."""
    passed = []
    f = None
    steps = (lambda: _step1(repo), lambda: _step2(repo, f), lambda: _step3(repo), lambda: _step4(repo))
    for n, step in enumerate(steps, start=1):
        try:
            out = step()
        except LockError as e:
            return CheckResult(ok=False, step=n, reason=_one_line(e), passed=passed)
        except Exception as e:  # noqa: BLE001 - a failed seal must be a STOP line, never a traceback
            return CheckResult(ok=False, step=n, reason=_one_line(f"unexpected {type(e).__name__}: {e}"), passed=passed)
        if n == 1:
            f = out
        passed.append(n)
    return CheckResult(ok=True, step=None, reason="", passed=passed)


# ---------------------------------------------------------------- command line

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("make", "check", "amend"):
        p = sub.add_parser(name)
        p.add_argument("--repo", required=True)
        if name == "amend":
            p.add_argument("--file", required=True)
            p.add_argument("--reason", required=True)
    a = ap.parse_args(argv)
    repo = Path(a.repo)
    if a.cmd == "check":
        res = check(repo)
        for line in res.lines():
            print(line)
        return 0 if res.ok else 2
    try:
        if a.cmd == "make":
            d = make_lock(repo)
            print(f"lock.py make: {LOCK_JSON} with {len(d['files'])} files, {d['run_hashes_rows']['n_rows']} locked "
                  f"run_hashes rows; ledger state {ledger_state(repo)}")
        else:
            e = amend(repo, a.file, a.reason)
            print(f"lock.py amend: {e['file']} {e['old_sha256']} -> {e['new_sha256']}")
    except LockError as e:
        print(f"ERROR: lock.py {a.cmd}: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
