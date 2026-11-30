"""P3 of plan 2 (7ff0e47): every written-in simulated mapped file, remade from its seeds, through the base and the new build.
Nothing of the true-place files is made. One JSON line per sample in OUT/records. Simulated reads only."""
import json, multiprocessing, os, shutil, sys, time, traceback
sys.path.insert(0, "/home/parlar_ai/dev/cyrius-rs-linked-letters/experiments/star-allele-sim")
import sas_sim as S, sas_run as R          # noqa: E402
BIN = {"base": "/home/parlar_ai/cyrius-research/strand-wipe/bin/base", "new": "/home/parlar_ai/cyrius-research/strand-wipe/bin/new2"}
RUN = "/home/parlar_ai/cyrius-research/star-allele-sim/run/records"


def one(job):
    spec, out = job
    tag, kind, sample, rl, row, truth, copy = spec
    path = os.path.join(out, "records", tag + ".json")
    if os.path.exists(path):
        return tag, None
    work = os.path.join(out, "work", tag)
    try:
        if os.path.isdir(work):
            shutil.rmtree(work)
        os.makedirs(work)
        edits = S.written_rows()[row][2]
        haps = S.sample_haps(sample, edits, copy)
        ctl, lengths = S.control_pairs(sample)
        bam, _n, _f = S.simulate(tag, sample, haps, lengths, ctl, work, rl, 8)
        n, proper = R.proper_share(bam)
        rec = {"tag": tag, "row": row, "truth": truth, "reads": n, "proper": round(proper / n, 6)}
        for w, b in BIN.items():
            g, f, js = S.run_caller(tag, bam, os.path.join(work, w), b, ())
            rec[w] = {"genotype": g, "filter": f, "class": S.q1_class(g, truth), "uncallable": js.get("Uncallable_target_sites"),
                      "commit": js.get("Tool_commit")}
        old = json.load(open(os.path.join(RUN, tag + ".json")))["caller"]["mapped"]
        rec["run record (f51154b)"] = {"genotype": old["genotype"], "filter": old["filter"], "class": old["class"]}
        with open(path + ".tmp", "w") as fh:
            json.dump(rec, fh)
        os.replace(path + ".tmp", path)
        err = None
    except Exception:
        err = traceback.format_exc()
    shutil.rmtree(work, ignore_errors=True)
    return tag, err


if __name__ == "__main__":
    out, only = sys.argv[1], sys.argv[2:]
    os.makedirs(os.path.join(out, "records"), exist_ok=True)
    S.read_cache()
    todo = [s for s in R.specs() if s[1] == "written in" and (not only or s[0] in only)]
    log = open(os.path.join(out, "PROGRESS"), "a")
    print(len(todo))
    with multiprocessing.Pool(8) as pool:
        for i, (tag, err) in enumerate(pool.imap_unordered(one, [(s, out) for s in todo], chunksize=1), 1):
            log.write(f"{time.strftime('%F %T')} {i}/{len(todo)} {tag}{' ERROR ' + err if err else ''}\n")
            log.flush()
            if err:
                pool.terminate()
                log.write("STOPPED\n")
                sys.exit(1)
    log.write(f"{time.strftime('%F %T')} done\n")
