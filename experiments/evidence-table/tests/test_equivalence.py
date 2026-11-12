"""MADE-UP DATA ONLY. The Rust evidence numbers against the zone-noise experiment's Python (plan Task 2).

E1: on 7 made-up samples (one without `chr` in the header, with empty D43 sites and D/N/S/I control reads), `evidence_numbers` gives the control depth of `gene_blind.control_depth`, the thinning of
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
    # no `chr` in the header, no site reads (only the filter records: most D43 sites empty), and control reads with
    # D, N, S, I, H, =, X crossing row starts and ends; noise_counts needs `chr22`, so its names come from a twin
    # written with chr_prefix=True (same seed and sample ID: the same reads under the other contig names)
    (20261207, dict(depth=37, site_depth=0, chr_prefix=False, control_qcfail=3, control_extras=True)),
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


def control_extras(tag):
    """Extra control-window records (from the reviewer's probe): deletions, reference skips, soft and hard clips,
    insertions, =/X, reads straddling a row's start or end, an overlapping pair, a QC-fail supplementary and a
    MAPQ-0 read per norm row, plus a 300M read in every third row (so rows differ)."""
    ex = []
    for r, (c, s, e) in enumerate(mc.norm_rows(BED)):
        b = f"{tag}-r{r}"
        ex += [
            {"name": b + "-D", "contig": c, "pos0": s + 100, "cigar": "30M47D20M"},
            {"name": b + "-N", "contig": c, "pos0": s + 300, "cigar": "10M333N10M"},
            {"name": b + "-IS", "contig": c, "pos0": s + 600, "cigar": "7S20M9I20M5S"},
            {"name": b + "-Hx", "contig": c, "pos0": s + 700, "cigar": "3H11=2X13M"},
            {"name": b + "-left", "contig": c, "pos0": s - 37, "cigar": "50M20D30M"},  # straddles the start
            {"name": b + "-right", "contig": c, "pos0": e - 13, "cigar": "5M40N60M"},  # straddles the end
            {"name": b + "-pair", "contig": c, "pos0": s + 900, "cigar": "100M"},
            {"name": b + "-pair", "contig": c, "pos0": s + 950, "cigar": "100M"},  # overlapping mate
            {"name": b + "-qs", "contig": c, "pos0": s + 1000, "cigar": "100M", "flag": 0x200 | 0x800},
            {"name": b + "-mq0", "contig": c, "pos0": s + 1100, "cigar": "100M", "mapq": 0},
        ]
        if r % 3 == 0:
            ex.append({"name": b + "-extra", "contig": c, "pos0": s + 1500, "cigar": "300M"})
    return ex


def write(out_dir, sample, seed, kw):
    kw = dict(kw)
    extra = filter_records(sample) + (control_extras(sample) if kw.pop("control_extras", False) else [])
    return mc.write_sample(out_dir, sample, site_file=SITE_FILE, bed=BED, seed=seed, extra_records=extra,
                           write_json_file=False, **kw)


def run_numbers(bin_path, bam, q=None):
    cmd = [str(bin_path), "--made-up", "--bam", str(bam)] + ([] if q is None else ["--q", repr(q)])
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
    swr = []
    for j, (seed, kw) in enumerate(SAMPLES):
        sample = f"EQ{j + 1}"
        s = write(tmp_path, sample, seed, kw)
        got = run_numbers(bins["evidence_numbers"], s["bam"])
        d = gene_blind.control_depth(s["bam"], str(BED))
        q = gene_blind.thinning_q(d)
        gb = gene_blind.site_names(s["bam"], str(SITE_FILE))
        if kw.get("chr_prefix", True):
            names = names_of(bins, s["bam"], sample, tmp_path)
        else:
            twin_dir = tmp_path / "chr_twin"
            twin_dir.mkdir()
            twin = write(twin_dir, sample, seed, dict(kw, chr_prefix=True))
            assert gene_blind.site_names(twin["bam"], str(SITE_FILE)) == gb  # the twin holds the same reads
            names = names_of(bins, twin["bam"], sample, twin_dir)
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
        swr.append(sum(1 for i in CELLS["D43"] if not gb[i]))
        assert got["sites_without_reads_d43"] == swr[-1], f"{sample}: D43 sites without reads {got['sites_without_reads_d43']} vs {swr[-1]}"
        assert got["d6_sizes"] == [len(x) for x in names["d6"]]
        assert got["d7_sizes"] == [len(x) for x in names["d7"]]
        n_samples += 1
        n_thinned += q < 1
    print(f"E1: {n_samples} made-up samples ({n_thinned} with q < 1, 1 without `chr`) x {len(CELLS)} cells = "
          f"{n_cells} cells compared (depth, q, n_gb, k, n, D43 sites without reads, 2 x {N_SITES} set sizes per "
          f"sample); D43 sites without reads per sample {swr}")
    assert n_samples == len(SAMPLES) == 7 and n_cells == n_samples * len(CELLS)
    assert swr[-1] > 0  # the chr-less sample has empty D43 sites, so the count is tested above zero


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


def test_numbers_refuses_without_made_up(bins, tmp_path):
    """evidence_numbers runs only when the caller says the BAM is made-up (`--made-up`)."""
    s = mc.write_sample(tmp_path, "RF1", site_file=SITE_FILE, bed=BED, seed=20261207, depth=30, site_depth=10,
                        write_json_file=False)
    r = subprocess.run([str(bins["evidence_numbers"]), "--bam", str(s["bam"])], capture_output=True, text=True)
    assert r.returncode != 0, f"ran without --made-up:\n{r.stdout[:200]}"
    assert "refusing to run without --made-up" in r.stderr, r.stderr
    assert r.stdout == ""
