"""MADE-UP DATA ONLY. The Rust evidence numbers against the zone-noise experiment's Python (plan Task 2).

E1: on 6 made-up samples, `evidence_numbers` gives the control depth of `gene_blind.control_depth`, the thinning of
`gene_blind.thinning_q`, per cell `n_gb` from `gene_blind.site_names` + `analysis.keep`, and (k, n) of
`analysis.count_cell` on the names that `noise_counts` writes for the same BAM.
E2: on `noise_madeup`'s `madeup.bam` at q = 1, the per-site D6 / D7 set sizes equal those of `noise_counts`.
"""
import json
import subprocess

import analysis
import gene_blind
import madeup_cohort as mc
from helpers import CRATE_DIR, SITE_FILE, run_counts, run_madeup

BED = CRATE_DIR / "data" / "CYP2D6_region_38.bed"
N_SITES = 117
# the cells of cyrius-rs/src/caller/evidence.rs CELLS (0-based rows of the site file)
CELLS = {
    "A": range(3, 9), "B": range(9, 40), "C": range(40, 74), "D43": range(74, 117),
    "A1": range(3, 7), "A2": range(7, 9), "E": range(83, 97),
}
# the window_depths list of zone-noise tests/test_gene_blind.py::test_control_depth (median 40)
_WD = [40] * 26 + [35] * 12 + [80] * 12
WINDOW_DEPTHS = [_WD[(17 * i) % 50] for i in range(50)]
# (seed, sample keyword arguments); the last one as test_control_depth: QC-fail and flagged extra control reads
SAMPLES = [
    (20261201, dict(depth=25)),
    (20261202, dict(depth=33)),
    (20261203, dict(depth=40)),
    (20261204, dict(depth=55)),
    (20261205, dict(depth=64)),
    (20261206, dict(window_depths=WINDOW_DEPTHS, control_qcfail=5, control_extra_flags=(0x400, 0x100, 0x800))),
]
# sites (0-based rows) that get the filter-test records below, at both loci
FILTER_SITES = (3, 8, 20, 50, 74, 80, 90, 100, 116)


def filter_records(tag):
    """Extra site records that exercise the record and column filters: dropped (supplementary, secondary,
    duplicate, unmapped, deletion over the site, reference skip over the site) and kept (QC-fail, MAPQ 0,
    insertion just before the site)."""
    sites = mc.site_table(SITE_FILE)
    out = []
    for i in FILTER_SITES:
        _c, p6, _a6, p7, _a7 = sites[i]
        for locus, p in (("6", p6), ("7", p7)):
            s0 = p - 1  # 0-based site
            base = f"{tag}-f{i}-{locus}"
            for j in range(3):
                out.append({"name": f"{base}-sup{j}", "pos0": s0 - 30 - j, "cigar": "100M", "flag": 0x800})
            out.append({"name": f"{base}-sec", "pos0": s0 - 30, "cigar": "100M", "flag": 0x100})
            out.append({"name": f"{base}-dup", "pos0": s0 - 30, "cigar": "100M", "flag": 0x400})
            out.append({"name": f"{base}-unm", "pos0": s0 - 30, "cigar": "100M", "flag": 0x4})
            out.append({"name": f"{base}-del", "pos0": s0 - 25, "cigar": "20M10D80M"})
            out.append({"name": f"{base}-skip", "pos0": s0 - 25, "cigar": "20M10N80M"})
            out.append({"name": f"{base}-qcf", "pos0": s0 - 40, "cigar": "100M", "flag": 0x200})
            out.append({"name": f"{base}-mq0", "pos0": s0 - 50, "cigar": "100M", "mapq": 0})
            out.append({"name": f"{base}-ins", "pos0": s0 - 25, "cigar": "25M5I70M"})
    return out


def run_numbers(bin_path, bam, q=None):
    cmd = [str(bin_path), "--bam", str(bam)] + ([] if q is None else ["--q", repr(q)])
    r = subprocess.run(cmd, capture_output=True, text=True)
    assert r.returncode == 0, f"evidence_numbers failed ({r.returncode}):\n{r.stderr}"
    return json.loads(r.stdout)


def names_of(bins, bam, sample, tmp_path):
    out = tmp_path / f"{sample}.names.json.gz"
    r = run_counts(bins["noise_counts"], bam, sample, out)
    assert r.returncode == 0, f"noise_counts failed ({r.returncode}):\n{r.stderr}"
    return analysis.load_names(out)


def test_e1_numbers_equal_experiment(bins, tmp_path):
    n_samples = n_cells = n_thinned = 0
    for j, (seed, kw) in enumerate(SAMPLES):
        sample = f"EQ{j + 1}"
        s = mc.write_sample(tmp_path, sample, site_file=SITE_FILE, bed=BED, seed=seed,
                            extra_records=filter_records(sample), write_json_file=False, **kw)
        got = run_numbers(bins["evidence_numbers"], s["bam"])
        d = gene_blind.control_depth(s["bam"], str(BED))
        q = gene_blind.thinning_q(d)
        gb = gene_blind.site_names(s["bam"], str(SITE_FILE))
        names = names_of(bins, s["bam"], sample, tmp_path)
        assert abs(got["depth"] - d) <= 1e-9, f"{sample}: depth {got['depth']} vs gene_blind {d}"
        assert got["q"] == q, f"{sample}: q {got['q']} vs gene_blind {q}"
        assert set(got["cells"]) == set(CELLS)
        for cell, sites in CELLS.items():
            n_gb = len({x for i in sites for x in gb[i] if analysis.keep(x, q)})
            kn = analysis.count_cell(names["d6"], names["d7"], list(sites), q)
            c = got["cells"][cell]
            assert c["n_gb"] == n_gb, f"{sample} {cell}: n_gb {c['n_gb']} vs gene_blind {n_gb}"
            assert (c["k"], c["n"]) == kn, f"{sample} {cell}: (k, n) {(c['k'], c['n'])} vs count_cell {kn}"
            n_cells += 1
        assert got["sites_without_reads_d43"] == sum(1 for i in CELLS["D43"] if not gb[i])
        assert got["d6_sizes"] == [len(x) for x in names["d6"]]
        assert got["d7_sizes"] == [len(x) for x in names["d7"]]
        n_samples += 1
        n_thinned += q < 1
    print(f"E1: {n_samples} made-up samples ({n_thinned} with q < 1) x {len(CELLS)} cells = {n_cells} cells compared "
          f"(depth, q, n_gb, k, n, D43 sites without reads, 2 x {N_SITES} set sizes per sample)")
    assert n_samples == 6 and n_cells == 6 * len(CELLS)


def test_e2_m1_set_sizes(bins, tmp_path):
    out_dir = tmp_path / "madeup"
    out_dir.mkdir()
    run_madeup(bins["noise_madeup"], out_dir)
    bam = out_dir / "madeup.bam"
    got = run_numbers(bins["evidence_numbers"], bam, q=1.0)
    names = names_of(bins, bam, "madeup", tmp_path)
    assert got["q"] == 1.0
    want6 = [len(x) for x in names["d6"]]
    want7 = [len(x) for x in names["d7"]]
    assert len(got["d6_sizes"]) == len(got["d7_sizes"]) == N_SITES
    n_same = sum(1 for i in range(N_SITES) if got["d6_sizes"][i] == want6[i] and got["d7_sizes"][i] == want7[i])
    print(f"E2: madeup.bam at q = 1: {n_same} of {N_SITES} sites with equal D6 and D7 set sizes "
          f"({sum(want6)} D6 and {sum(want7)} D7 names in all)")
    assert got["d6_sizes"] == want6
    assert got["d7_sizes"] == want7
