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


# ---------------------------------------------------------------- locus cohorts for the run-step rehearsal (tests/test_arms.py)
#
# A sample is reads over the D6 and the D7 locus only (no control windows: the tests write thin.json and in_use.tsv
# themselves). Each locus has one fixed made-up template (random bases from LOCUS_TEMPLATE_SEED, the same for every
# sample) carrying, at every site position, the allele of that locus (D6 alleles at the D6 positions, D7 alleles at the
# D7 positions; the k-mers of sites 7-8 in full, the first listed allele). A read is a 150 bp piece of the template of
# the locus it is placed at, so it shows that locus's allele at every site it spans. Read starts are drawn per site
# segment from `numpy.random.default_rng(seed)`: Poisson count, uniform positions. The densities below (reads per bp per
# locus that the 30x arm keeps) were fitted by least squares so that a plain sample's 30x n per cell is near the REF
# means of pw/gb_plain147.tsv (A 220, B_T 230, C_T 355, B_P 178, C_P 395, BC 572, D43 394, D29 321, E 73 expected;
# the real table: 220, 237, 361, 183, 396, 564, 382, 336, 102); the native density is that over q.

LOCUS_READ_LEN = 150
LOCUS_TEMPLATE_SEED = 20261111
LOCUS_SEGMENTS = ((3, 8), (9, 37), (38, 39), (40, 73), (74, 82), (83, 96), (97, 116))
LOCUS_DENSITY = (0.20, 0.17, 0.145, 0.155, 0.14, 0.13, 0.14)
BC_SEGMENTS = (1, 2, 3)  # the segments of sites 9-73 (cells B_T, C_T, B_P, C_P, BC)


def _segment_bounds(pos):
    """[(lo, hi)] start-position intervals of the segments at one locus (pos: the 117 positions, 1-based)."""
    out = []
    for j, (a, b) in enumerate(LOCUS_SEGMENTS):
        lo = pos[3] - LOCUS_READ_LEN - 50 if j == 0 else (pos[LOCUS_SEGMENTS[j - 1][1]] + pos[a]) // 2
        hi = pos[116] + 50 if j == len(LOCUS_SEGMENTS) - 1 else (pos[b] + pos[LOCUS_SEGMENTS[j + 1][0]]) // 2
        out.append((lo, hi))
    return out


def locus_layout(site_file):
    """{"d6": {...}, "d7": {...}}: per locus the 117 positions, the template (`lo`, `seq`; 1-based position p is
    seq[p - lo]) and the segment bounds."""
    sites = site_table(site_file)
    rng = np.random.default_rng(LOCUS_TEMPLATE_SEED)
    out = {}
    for locus, pcol, acol in (("d6", 1, 2), ("d7", 3, 4)):
        pos = [s[pcol] for s in sites]
        lo = pos[3] - LOCUS_READ_LEN - 200
        hi = pos[116] + LOCUS_READ_LEN + 200
        seq = list(_rand_bases(rng, hi - lo))
        for s in sites:
            p, allele = s[pcol], s[acol].split(",")[0]
            if lo <= p and p + len(allele) <= hi:
                seq[p - lo:p - lo + len(allele)] = list(allele)
        out[locus] = {"pos": pos, "lo": lo, "seq": "".join(seq), "bounds": _segment_bounds(pos)}
    return out


ZERO_E_SEGMENTS = (4, 5)  # no read starts in the segments of sites 74-96 at either locus: cell E (83-96) has no voter


def write_locus_sample(out_dir, sample, *, layout, seed, q=1.0, depth=1.0, d6_scale=1.0, d7_scale=1.0,
                       d6_segment_scale=None, mirror=False, sm=None, zero_segments=(), segment_depth=None,
                       control_bed=None, control_depth=None):
    """Write `<out_dir>/<sample>.bam` (+ `.bai`) with reads over both loci; return the BAM path.

    q: the made-up thinning of the sample (native density = density/q); depth: a multiplier of every density;
    d6_scale, d7_scale: multipliers per locus (a positive: d6_scale 0.5; built the other way round: d7_scale 0.5);
    d6_segment_scale: {segment index: multiplier} on the D6 locus only (a planted local D6 deficit);
    segment_depth: {segment index: multiplier} on both loci (a depth that differs between site segments);
    mirror: every D6 read gets a D7 twin at the same offset from the nearest site (the D7 locus is not drawn on its
    own), so D6 and D7 voters of a cell are nearly equal: counts far more regular than counting noise;
    zero_segments: segment indices with no read at either locus (ZERO_E_SEGMENTS: a sample with zero reads in cell E;
    a read of segment 3 ends before site 83, and segment 6 starts after site 96);
    control_bed, control_depth: also tile the 50 `norm` rows of the bed with CONTROL_READ_LEN reads, every base covered
    `control_depth` times (so that gene_blind.py s2a measures D_s = control_depth); the header then also lists the
    contigs of the norm rows. These reads are drawn after the locus reads, so the locus reads do not change."""
    rng = np.random.default_rng(seed)
    sm = sample if sm is None else sm
    seg_scale = d6_segment_scale or {}
    seg_depth = segment_depth or {}
    zero = set(zero_segments)
    used = set()
    recs = []  # (contig, pos0, name, flag, seq)

    def add(locus, start1, name):
        lay = layout[locus]
        off = start1 - lay["lo"]
        seq = lay["seq"][off:off + LOCUS_READ_LEN]
        assert len(seq) == LOCUS_READ_LEN
        recs.append(("chr22", start1 - 1, name, int(rng.integers(0, 2)) * 0x10, seq))

    for locus, scale in (("d6", d6_scale), ("d7", d7_scale)):
        if mirror and locus == "d7":
            continue
        for j, (lo, hi) in enumerate(layout[locus]["bounds"]):
            dens = LOCUS_DENSITY[j] * depth * scale / q * (seg_scale.get(j, 1.0) if locus == "d6" else 1.0)
            dens *= seg_depth.get(j, 1.0)
            if j in zero:
                dens = 0.0
            n = int(rng.poisson(dens * (hi - lo)))
            for x in np.sort(rng.integers(lo, hi, size=n)):
                add(locus, int(x), _hex_name(rng, sample, used))
                if mirror:
                    p6, p7 = layout["d6"]["pos"], layout["d7"]["pos"]
                    mid = int(x) + LOCUS_READ_LEN // 2
                    i = min(range(3, 117), key=lambda k: abs(p6[k] - mid))
                    add("d7", int(x) + p7[i] - p6[i], _hex_name(rng, sample, used))

    lengths = {"chr22": CHR22_LEN}
    if control_bed is not None:
        norms = norm_rows(control_bed)
        for c, _s, e in norms:
            lengths[c] = max(lengths.get(c, 0), e + 1_000_000)
        half = CONTROL_READ_LEN // 2
        for c, s, e in norms:
            for t0 in range(s - half, e, CONTROL_READ_LEN):
                for _ in range(int(control_depth)):
                    recs.append((c, t0, _hex_name(rng, sample, used), 0, "A" * CONTROL_READ_LEN))
    order = sorted(lengths)
    tid = {c: i for i, c in enumerate(order)}
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": c, "LN": lengths[c]} for c in order],
              "RG": [{"ID": "rg1", "SM": sm, "PL": "ILLUMINA"}]}
    recs.sort(key=lambda r: (tid[r[0]], r[1], r[2]))
    bam = f"{out_dir}/{sample}.bam"
    with pysam.AlignmentFile(bam, "wb", header=header) as fh:
        for contig, pos0, nm, flag, seq in recs:
            a = pysam.AlignedSegment(fh.header)
            a.query_name = nm
            a.flag = flag
            a.reference_id = tid[contig]
            a.reference_start = pos0
            a.mapping_quality = 60
            a.cigartuples = [(0, len(seq))]
            a.query_sequence = seq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            a.set_tag("RG", "rg1")
            fh.write(a)
    pysam.index(bam)
    return bam


def inflated_n_gb(bam, site_file, q, *, bam_name, factor):
    """A made-up n_gb source for the R3 stop: the real one (analysis.gene_blind_n_gb), with every count of the sample
    whose BAM file is named `bam_name` multiplied by `factor` (rounded). Module-level, so a process pool can pickle it."""
    import analysis
    gb30, gbnat = analysis.gene_blind_n_gb(bam, site_file, q)
    if bam.endswith("/" + bam_name):
        gb30 = {c: int(round(v * factor)) for c, v in gb30.items()}
        gbnat = {c: int(round(v * factor)) for c, v in gbnat.items()}
    return gb30, gbnat
