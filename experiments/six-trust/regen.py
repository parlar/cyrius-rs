"""Six trust items, step 2: make the 2,050 simulated files of the earlier comparison again, from their seeds.

Plan: docs/design/2026-12-03-six-trust-items.md, section 6 ("The simulated files must be made again").
The files are made by the generator of the earlier run (sas_sim.py / sas_run.py on the branch exp/linked-letters,
an old name: the work there is read-backed phasing), exactly as experiments/strand-wipe/p3.py made them. This
script only adds: the locked list, the pins, the check against the stored record, and keeping the file.

    python3 -P -B regen.py OUT --first 20      # the first 20 files of the list, then their weight
    python3 -P -B regen.py OUT                 # all files of the list; finished files are skipped

OUT/S/<tag>.bam (+ .bai)     the files, kept until the result page is written
OUT/regen/records/<tag>.json one record per file: reads, share of properly paired reads, size, seconds
OUT/regen/PROGRESS           one line per file; ends with " done", or with "STOPPED" after an error

Simulated reads only. No real read of a sample is opened. No caller is run here."""
import hashlib
import json
import multiprocessing
import os
import shutil
import subprocess
import sys
import time
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
GEN_REPO = "/home/parlar_ai/dev/cyrius-rs-linked-letters"
GEN = GEN_REPO + "/experiments/star-allele-sim"
LIST = os.path.join(HERE, "files_S.tsv")
WORKERS, BWA_THREADS = 8, 8          # as the earlier run (p3.py)

# The pins of the plan (section 6). A pin that does not hold stops the run before any file is made.
PIN_GEN_HEAD = "1a4612c"
PIN_BWA = "0.7.15-r1140"
PIN_FAI_MD5 = "5ccc91e56dc4a05448dd5b9507ec6bc6"
PIN_SAMTOOLS = "samtools 1.23"
PIN_PYSAM, PIN_NUMPY = "0.23.3", "2.4.2"
# Inputs of the generator that are not in git, as seen on the lock day (md5).
PIN_CTRL_MD5 = "424e94130088bf86682a812289312e5c"
PIN_CACHE_MD5 = "77dcabfb530e1ea296a1463c152f27de"
PIN_RUNS_MD5 = {"HG00133": "a915f5e8cc05ec947bfd8d8f7763fb57", "HG01928": "632fac252dfd2fbd6924d139bf009400",
                "HG02273": "0aa97691dc9d1e7af16346e3243bcb2a", "HG04115": "d3e766d9634897c7522b231080796b02",
                "NA18943": "7005edd5f516bdafe0ff30d18f4e27ee"}


def read_list(path=LIST):
    """[(tag, reads, proper as text)] in file order."""
    rows = []
    with open(path) as fh:
        lines = [ln.rstrip("\n") for ln in fh if not ln.startswith("#")]
    if lines[0] != "tag\treads\tproper":
        raise SystemExit(f"unexpected header in {path}: {lines[0]!r}")
    for ln in lines[1:]:
        tag, reads, proper = ln.split("\t")
        rows.append((tag, int(reads), proper))
    if len({r[0] for r in rows}) != len(rows):
        raise SystemExit("the list holds a tag twice")
    return rows


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def pins(S, pc, pc_truth):
    """Every pin with (expected, seen). The caller stops when one differs."""
    def out(cmd, **kw):
        return subprocess.run(cmd, capture_output=True, text=True, **kw)
    import numpy
    import pysam
    head = out(["git", "-C", GEN_REPO, "rev-parse", "--short=7", "HEAD"]).stdout.strip()
    dirty = out(["git", "-C", GEN_REPO, "status", "--porcelain", "--untracked-files=no"]).stdout.strip()
    bwa = out([pc.BWA])
    bwa_version = next((ln.split()[1] for ln in (bwa.stderr + bwa.stdout).splitlines() if ln.startswith("Version:")), "?")
    samtools = out(["samtools", "--version"]).stdout.splitlines()[0]
    runs = {f"earlier simulated file of {s} (control read pairs) md5": (want, md5(f"{S.RUNS}/{s}/{s}.bam"))
            for s, want in PIN_RUNS_MD5.items()}
    return {
        **runs,
        "backgrounds of the generator": (sorted(PIN_RUNS_MD5), sorted(S.backgrounds())),
        "control regions (ctrl.bed) md5": (PIN_CTRL_MD5, md5(S.CTRL)),
        "assembly cache md5": (PIN_CACHE_MD5, md5(pc_truth.CACHE)),
        "generator branch head": (PIN_GEN_HEAD, head),
        "generator tracked files changed": ("", dirty),
        "bwa version": (PIN_BWA, bwa_version),
        "reference index md5": (PIN_FAI_MD5, md5(pc.REF + ".fai")),
        "samtools": (PIN_SAMTOOLS, samtools),
        "pysam": (PIN_PYSAM, pysam.__version__),
        "numpy": (PIN_NUMPY, numpy.__version__),
    }


def one(job):
    """Make one file, check it against the stored record, keep it. Returns (tag, error text or None)."""
    spec, want_reads, want_proper, out = job
    tag, _kind, sample, rl, row, _truth, copy = spec
    rec_path = os.path.join(out, "regen", "records", tag + ".json")
    bam_keep = os.path.join(out, "S", tag + ".bam")
    if os.path.exists(rec_path) and os.path.exists(bam_keep) and os.path.exists(bam_keep + ".bai"):
        return tag, None
    import sas_sim as S
    import sas_run as R
    work = os.path.join(out, "regen", "work", tag)
    err = None
    try:
        if os.path.isdir(work):
            shutil.rmtree(work)
        os.makedirs(work)
        t0 = time.time()
        edits = S.written_rows()[row][2]
        haps = S.sample_haps(sample, edits, copy)
        ctl, lengths = S.control_pairs(sample)
        bam, _n, _f = S.simulate(tag, sample, haps, lengths, ctl, work, rl, BWA_THREADS)
        n, proper = R.proper_share(bam)
        share = repr(round(proper / n, 6))
        if n != want_reads or share != want_proper:
            raise ValueError(f"{tag}: reads {n} (stored record {want_reads}), share of properly paired reads {share} "
                             f"(stored record {want_proper}): the file is not kept")
        rec = {"tag": tag, "reads": n, "proper": round(proper / n, 6), "bam bytes": os.path.getsize(bam),
               "bai bytes": os.path.getsize(bam + ".bai"), "seconds": round(time.time() - t0, 1)}
        os.replace(bam + ".bai", bam_keep + ".bai")
        os.replace(bam, bam_keep)
        with open(rec_path + ".tmp", "w") as fh:
            json.dump(rec, fh)
        os.replace(rec_path + ".tmp", rec_path)
    except Exception:
        err = traceback.format_exc()
    shutil.rmtree(work, ignore_errors=True)
    return tag, err


def main():
    args = sys.argv[1:]
    first = None
    if "--first" in args:
        i = args.index("--first")
        first = int(args[i + 1])
        del args[i:i + 2]
    if len(args) != 1:
        raise SystemExit(__doc__)
    out = os.path.abspath(args[0])
    sys.path.insert(0, GEN)
    import sas_sim as S
    import sas_run as R
    import pc_common as pc      # put on the path by sas_sim
    import pc_truth
    for sub in ("S", "regen/records", "regen/work"):
        os.makedirs(os.path.join(out, sub), exist_ok=True)

    seen = pins(S, pc, pc_truth)
    bad = {k: v for k, v in seen.items() if v[0] != v[1]}
    with open(os.path.join(out, "regen", "pins.json"), "w") as fh:
        json.dump({k: {"expected": a, "seen": b} for k, (a, b) in seen.items()}, fh, indent=1)
    if bad:
        raise SystemExit(f"a pin does not hold (expected, seen): {bad}")

    rows = read_list()
    specs = {s[0]: s for s in R.specs() if s[1] == "written in"}
    if set(specs) != {r[0] for r in rows}:
        raise SystemExit(f"the locked list ({len(rows)}) and the generator's written-in samples ({len(specs)}) are not the same set")
    todo = rows[:first] if first else rows
    S.read_cache()               # read-only; loaded once, before the workers start

    log = open(os.path.join(out, "regen", "PROGRESS"), "a")
    log.write(f"{time.strftime('%F %T')} start: {len(todo)} of {len(rows)} files, {WORKERS} workers\n")
    log.flush()
    jobs = [(specs[tag], reads, proper, out) for tag, reads, proper in todo]
    with multiprocessing.Pool(WORKERS) as pool:
        for i, (tag, err) in enumerate(pool.imap_unordered(one, jobs, chunksize=1), 1):
            log.write(f"{time.strftime('%F %T')} {i}/{len(todo)} {tag}{' ERROR ' + err if err else ''}\n")
            log.flush()
            if err:
                pool.terminate()
                log.write("STOPPED\n")
                log.close()
                sys.exit(1)

    recs = [json.load(open(os.path.join(out, "regen", "records", tag + ".json"))) for tag, _r, _p in todo]
    size = sum(r["bam bytes"] + r["bai bytes"] for r in recs)
    line = (f"{len(recs)} files kept, {size} bytes; worked out for {len(rows)} files: "
            f"{size / len(recs) * len(rows) / 1e9:.1f} GB")
    print(line)
    log.write(f"{time.strftime('%F %T')} {line}\n")
    log.write(f"{time.strftime('%F %T')} {'first ' + str(first) if first else 'all'} done\n")
    log.close()


if __name__ == "__main__":
    main()
