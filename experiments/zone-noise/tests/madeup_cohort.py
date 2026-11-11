"""MADE-UP DATA ONLY. Writes made-up sample BAMs and caller JSONs for the tests of `gene_blind.py` (and later tasks).

Per sample: a coordinate-sorted, indexed BAM whose header has `chr22` and every contig of the bed's `norm` rows (or the
same names without `chr`), one `@RG` with a chosen `SM`; reads tiling the 50 control windows to a chosen depth; reads
over the 117 sites at both loci (the D6 allele of the site file at the D6 position, the D7 allele at the D7 position),
every read with a name unique to the sample (16 random hexadecimal characters after the sample ID); optional extra
records to test the filters; and a made-up caller JSON `{sample: {"Total_CN_raw": x, "d67_snp_raw": [...], ...}}`.
All randomness comes from `numpy.random.default_rng(seed)` with the seed passed by the caller (a literal in the test).
"""
import json
import re

import numpy as np
import pysam

CHR22_LEN = 50818468
SITE_READ_LEN = 100
CONTROL_READ_LEN = 250
MISSING = object()  # total_cn_raw=MISSING: the JSON object has no `Total_CN_raw` key

_CIGAR_OPS = {"M": 0, "I": 1, "D": 2, "N": 3, "S": 4, "H": 5, "P": 6, "=": 7, "X": 8}


def site_table(site_file):
    """[(contig, pos_d6, allele_d6, pos_d7, allele_d7)] for the 117 sites (1-based positions, alleles upper case)."""
    out = []
    with open(site_file) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            out.append((f[0], int(f[1]), f[2].upper(), int(f[3]), f[4].upper()))
    assert len(out) == 117, f"site file has {len(out)} sites, expected 117"
    return out


def norm_rows(bed):
    """[(contig, start, end)] of the bed rows whose 5th column is `norm` (0-based half-open, as in the bed)."""
    rows = []
    with open(bed) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5 and f[4] == "norm":
                rows.append((f[0], int(f[1]), int(f[2])))
    assert len(rows) == 50, f"bed has {len(rows)} norm rows, expected 50"
    return rows


def _cigar(cigar):
    ops = [(_CIGAR_OPS[op], int(n)) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar)]
    qlen = sum(n for op, n in ops if op in (0, 1, 4, 7, 8))
    return ops, qlen


def _hex_name(rng, sample, used):
    while True:
        name = f"{sample}-{rng.bytes(8).hex()}"
        if name not in used:
            used.add(name)
            return name


def _rand_bases(rng, n):
    return "".join("ACGT"[i] for i in rng.integers(0, 4, size=n))


def write_json(path, sample, total_cn_raw):
    """A made-up caller JSON. `total_cn_raw` may be a number, None (written as null) or MISSING (key left out)."""
    obj = {
        "Genotype": "*1/*1",
        "d67_snp_raw": [0.5] * 117,
        "d67_snp_call": [2] * 117,
        "Kmer_validation": {"agrees": True, "Total_CN_raw": 99.0},
        "Total_CN": 4,
    }
    if total_cn_raw is not MISSING:
        obj["Total_CN_raw"] = total_cn_raw
    with open(path, "w", newline="\n") as fh:
        fh.write(json.dumps({sample: obj, "other_sample": {"Total_CN_raw": 7.0}}, sort_keys=True))


def write_sample(out_dir, sample, *, site_file, bed, seed, depth=40, site_depth=10, sm=None, total_cn_raw=4.0,
                 chr_prefix=True, drop_contigs=(), window_depths=None, control_qcfail=0, control_extra_flags=(),
                 extra_records=(), write_json_file=True, read_groups=None):
    """Write `<out_dir>/<sample>.bam` (+ `.bai`) and `<out_dir>/<sample>.json`; return {"bam", "json", "names"}.

    read_groups: the header's `@RG` lines as a list of dicts (None: one `@RG` with ID rg1 and SM `sm`; []: no `@RG` line);

    depth: reads per base in every control window (or `window_depths`, one depth per norm row, in bed order);
    control_qcfail: how many of those reads per tile carry the QC-fail flag (they are part of the depth);
    control_extra_flags: for each flag listed, one EXTRA read per tile with that flag (not part of the depth);
    site_depth: reads per site and locus (each covering the site's allele, start offset drawn from the rng);
    extra_records: dicts with name, pos0 (0-based), cigar, and optional flag (0), mapq (60), contig ("chr22");
    drop_contigs: contig names (as in the bed / site file) left out of the header.
    "names" is {"sites": set of the site-read names, "control": set of the control-read names}.
    """
    rng = np.random.default_rng(seed)
    sm = sample if sm is None else sm
    sites = site_table(site_file)
    norms = norm_rows(bed)
    if window_depths is None:
        window_depths = [depth] * len(norms)
    assert len(window_depths) == len(norms)

    def hname(c):
        return c if chr_prefix else (c[3:] if c.startswith("chr") else c)

    lengths = {"chr22": CHR22_LEN}
    for c, _s, e in norms:
        lengths[c] = max(lengths.get(c, 0), e + 1_000_000)
    order = sorted(c for c in lengths if c not in drop_contigs)
    tid = {hname(c): i for i, c in enumerate(order)}
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": hname(c), "LN": lengths[c]} for c in order],
    }
    rgs = [{"ID": "rg1", "SM": sm, "PL": "ILLUMINA"}] if read_groups is None else list(read_groups)
    if rgs:
        header["RG"] = rgs
    used = set()
    recs = []  # (tid, pos0, name, flag, mapq, ops, seq)
    names = {"sites": set(), "control": set()}

    def add(contig, pos0, name, flag, mapq, cigar, seq=None):
        h = hname(contig)
        if h not in tid:
            return
        ops, qlen = _cigar(cigar)
        if seq is None:
            seq = "A" * qlen
        assert len(seq) == qlen
        recs.append((tid[h], pos0, name, flag, mapq, ops, seq))

    # control windows: tiles of CONTROL_READ_LEN from start - len/2 to past the end; every base covered `d` times
    half = CONTROL_READ_LEN // 2
    for (c, s, e), d in zip(norms, window_depths):
        for t0 in range(s - half, e, CONTROL_READ_LEN):
            for j in range(d):
                nm = _hex_name(rng, sample, used)
                names["control"].add(nm)
                add(c, t0, nm, 0x200 if j < control_qcfail else 0, 60, f"{CONTROL_READ_LEN}M")
            for fl in control_extra_flags:
                nm = _hex_name(rng, sample, used)
                names["control"].add(nm)
                add(c, t0, nm, fl, 60, f"{CONTROL_READ_LEN}M")

    # site reads: the D6 allele at the D6 position, the D7 allele at the D7 position
    for contig, p6, a6, p7, a7 in sites:
        for pos, allele in ((p6, a6), (p7, a7)):
            for _ in range(site_depth):
                off = int(rng.integers(0, SITE_READ_LEN - len(allele) + 1))
                seq = _rand_bases(rng, off) + allele + _rand_bases(rng, SITE_READ_LEN - off - len(allele))
                nm = _hex_name(rng, sample, used)
                names["sites"].add(nm)
                add(contig, pos - 1 - off, nm, 0, 60, f"{SITE_READ_LEN}M", seq)

    for x in extra_records:
        add(x.get("contig", "chr22"), x["pos0"], x["name"], x.get("flag", 0), x.get("mapq", 60), x["cigar"])

    recs.sort(key=lambda r: (r[0], r[1], r[2], r[3]))
    bam = f"{out_dir}/{sample}.bam"
    with pysam.AlignmentFile(bam, "wb", header=header) as fh:
        for t, pos0, nm, flag, mapq, ops, seq in recs:
            a = pysam.AlignedSegment(fh.header)
            a.query_name = nm
            a.flag = flag
            a.reference_id = t
            a.reference_start = pos0
            a.mapping_quality = mapq
            a.cigartuples = ops
            a.query_sequence = seq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            a.set_tag("RG", "rg1")
            fh.write(a)
    pysam.index(bam)
    js = f"{out_dir}/{sample}.json"
    if write_json_file:
        write_json(js, sample, total_cn_raw)
    return {"bam": bam, "json": js, "names": names}
