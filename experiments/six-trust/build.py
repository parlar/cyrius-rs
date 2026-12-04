"""Six trust items: make one build of the caller in its own git worktree (plan section 6, "Builds").

    python3 -P -B build.py build LABEL COMMIT [CHANGE.json]   # a clean build, or a build with one change
    python3 -P -B build.py hashes [LABEL ...]                 # the rules for the hashes of all builds made so far;
                                                              # the builds named must all be there
    python3 -P -B build.py remove LABEL                       # take the worktree of a build away (the binary stays)

Each build gets a fresh worktree of COMMIT under ROOT/wt/LABEL and is built there with the default build folder
(cyrius-rs/target), so no old object file and no old stamp is reused. The binary is copied to ROOT/bin/LABEL and
described in ROOT/bin/LABEL.json: commit, change, stamp, SHA-256, toolchain.

A change file is JSON: {"about": "...", "edits": [{"file": "path in the repository", "old": "...", "new": "..."}]}.
Every old text must occur exactly once in its file. A build with a change must carry the stamp <commit>-dirty,
a clean build the stamp <commit>. Any other stamp (also "unknown") stops the build.

Cargo is started inside the new worktree, and the variables of TAKEN_OUT are not passed on, so a wrapper, extra
compiler flags or another build folder from the caller's shell cannot reach the build. The first 15 builds
(old, old2, c_comment, b01 to b12) were made before this was added: none of these variables was set then, and no
cargo configuration file exists in the folders above the place cargo was started from (checked on 2026-12-04)."""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time

ROOT = "/home/parlar_ai/cyrius-research/six-trust"
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
TAKEN_OUT = ("CARGO_TARGET_DIR", "CARGO_BUILD_TARGET_DIR", "CARGO_BUILD_TARGET", "CARGO_INCREMENTAL", "CARGO_BUILD_RUSTFLAGS",
             "CARGO_ENCODED_RUSTFLAGS", "RUSTFLAGS", "RUSTC_WRAPPER", "RUSTC_WORKSPACE_WRAPPER")


def sh(cmd, **kw):
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode != 0:
        raise SystemExit(f"failed: {' '.join(cmd)}\n{r.stdout}{r.stderr}")
    return r.stdout.strip()


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def apply_change(wt, change_path):
    with open(change_path) as fh:
        change = json.load(fh)
    for e in change["edits"]:
        p = os.path.join(wt, e["file"])
        with open(p) as fh:
            text = fh.read()
        if text.count(e["old"]) != 1:
            raise SystemExit(f"{change_path}: the old text occurs {text.count(e['old'])} times in {e['file']}, not once")
        with open(p, "w") as fh:
            fh.write(text.replace(e["old"], e["new"]))
    return change["about"]


def build(label, commit, change_path=None):
    wt, binp = f"{ROOT}/wt/{label}", f"{ROOT}/bin/{label}"
    if os.path.exists(wt) or os.path.exists(binp) or os.path.exists(binp + ".json"):
        raise SystemExit(f"a build named {label} exists already (worktree or binary); nothing was done")
    os.makedirs(f"{ROOT}/wt", exist_ok=True)
    os.makedirs(f"{ROOT}/bin", exist_ok=True)
    full = sh(["git", "-C", REPO, "rev-parse", commit + "^{commit}"])
    short = sh(["git", "-C", REPO, "rev-parse", "--short=7", full])
    sh(["git", "-C", REPO, "worktree", "add", "--detach", wt, full])
    about = apply_change(wt, change_path) if change_path else None
    status = sh(["git", "-C", wt, "status", "--porcelain"])
    expected = short + ("-dirty" if change_path else "")
    env = {k: v for k, v in os.environ.items() if k not in TAKEN_OUT}
    t0 = time.time()
    with open(binp + ".build.log", "w") as log:
        r = subprocess.run(["cargo", "build", "--release", "--locked", "--manifest-path", f"{wt}/cyrius-rs/Cargo.toml"],
                           stdout=log, stderr=subprocess.STDOUT, env=env, cwd=f"{wt}/cyrius-rs")
    if r.returncode != 0:
        raise SystemExit(f"{label}: cargo build failed; see {binp}.build.log")
    built = f"{wt}/cyrius-rs/target/release/cyrius-rs"
    version = sh([built, "--version"])
    if not version.endswith(f"({expected})"):
        raise SystemExit(f"{label}: the build reports '{version}', expected the stamp '{expected}'; the binary is not kept")
    shutil.copy2(built, binp)
    info = {"label": label, "commit": full, "expected stamp": expected, "version text": version, "binary": binp,
            "binary sha256": sha256(binp), "change": os.path.basename(change_path) if change_path else None,
            "change sha256": sha256(change_path) if change_path else None, "about": about,
            "git status of the worktree before the build": status.splitlines(),
            "rustc": sh(["rustc", "--version"]), "cargo": sh(["cargo", "--version"]),
            "variables not passed on to cargo": sorted(k for k in TAKEN_OUT if k in os.environ),
            "built": time.strftime("%F %T"), "seconds": round(time.time() - t0)}
    with open(binp + ".json", "w") as fh:
        json.dump(info, fh, indent=1)
    print(f"{label}: {version}; sha256 {info['binary sha256'][:16]}; {info['seconds']} s")


def hashes(need=()):
    infos = []
    names = sorted(os.listdir(f"{ROOT}/bin"))
    for f in names:
        if f.endswith(".json"):
            with open(f"{ROOT}/bin/{f}") as fh:
                infos.append(json.load(fh))
    bad = []
    for f in names:                     # a binary that was copied but never described is not left out silently
        if not f.endswith((".json", ".build.log")) and f + ".json" not in names:
            bad.append(f"{f}: a binary without its description")
    for label in need:
        if label not in [i["label"] for i in infos]:
            bad.append(f"{label}: this build is missing")
    for i in infos:
        print(f"{i['label']:28s} {i['expected stamp']:16s} {i['binary sha256'][:16]}  {i['rustc']}  {i['change'] or ''}")
        if not os.path.exists(i["binary"]) or sha256(i["binary"]) != i["binary sha256"]:
            bad.append(f"{i['label']}: the binary on disk is not the one that was described")
    old = [i for i in infos if i["label"] == "old"]
    changed = [i for i in infos if i["change"]]
    if len(old) != 1:
        bad.append("there must be exactly one build named old")
    for i in changed:
        if old and i["binary sha256"] == old[0]["binary sha256"]:
            bad.append(f"{i['label']}: a build with a change has the hash of OLD")
    seen = {}
    for i in changed:
        if i["binary sha256"] in seen:
            bad.append(f"{i['label']} and {seen[i['binary sha256']]}: two builds with a change have the same hash")
        seen[i["binary sha256"]] = i["label"]
    for a in infos:
        for b in infos:
            if a["label"] < b["label"] and a["expected stamp"] != b["expected stamp"] and a["binary sha256"] == b["binary sha256"]:
                bad.append(f"{a['label']} and {b['label']}: different stamps, same hash")
    if len({(i["rustc"], i["cargo"]) for i in infos}) > 1:
        bad.append("the builds were not all made with the same toolchain")
    clean = [i for i in infos if not i["change"]]
    for a in clean:
        for b in clean:
            if a["label"] < b["label"] and a["commit"] == b["commit"]:
                same = a["binary sha256"] == b["binary sha256"]
                print(f"two builds of one commit, {a['label']} and {b['label']}: the binaries are {'the same file' if same else 'different files'} (written down only)")
    print(f"{len(infos)} builds, {len(changed)} with a change; " + ("the rules for the hashes hold" if not bad else "FAILED: " + " | ".join(bad)))
    return 1 if bad else 0


def remove(label):
    wt = f"{ROOT}/wt/{label}"
    if not (label and "/" not in label and os.path.isdir(wt)):
        raise SystemExit(f"no worktree {wt}")
    sh(["git", "-C", REPO, "worktree", "remove", "--force", wt])
    print(f"worktree of {label} removed; the binary stays in {ROOT}/bin")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["build"] and len(a) in (3, 4):
        build(*a[1:])
    elif a[:1] == ["hashes"]:
        sys.exit(hashes(a[1:]))
    elif a[:1] == ["remove"] and len(a) == 2:
        remove(a[1])
    else:
        raise SystemExit(__doc__)
