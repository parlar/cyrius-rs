#!/usr/bin/env python3
"""Switch truth table from assembled haplotypes.

Gate record: docs/superpowers/plans/2026-11-11-switch-truth-table.md (sections B1-B7, T0-T5).
No BAM is opened. Reads: the HPRC VCF, GRCh38, the site file, the old label files,
the stored panel fasta and four real assembly loci.

usage:
  switch_truth.py selftest OUTDIR     # T1, the three planted cases, the two mutants (reference only)
  switch_truth.py run OUTDIR          # selftest, then T0, T2, T3, T4, T5 in the locked order
"""
import collections
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
SITES = os.path.join(REPO, "cyrius-rs", "data", "CYP2D6_SNP_38.txt")
REF = "/home/parlar_ai/dev/sv_tools/data/giab_hg38/reference/GCA_000001405.15_GRCh38_no_alt_analysis_set.fasta"
RES = "/home/parlar_ai/cyrius-research"
VCF = RES + "/representation/hprc_vcf/hprc_r2_cyp2d.vcf.gz"
PANEL = RES + "/representation/hprc_vcf/panel_haps.fa"
LOCI = RES + "/representation/asm/loci.fa"
EXPECTED = RES + "/representation/hprc_vcf/hprc_expected.json"
STRUCT = RES + "/representation/hprc_vcf/hprc_struct_per_sample.json"
RUNS = RES + "/exp-H8/runs"

CHROM = "chr22"
WIN = (42115000, 42155000)          # B1, 1-based inclusive
Q6 = (42125700, 42132300)           # B2
Q7 = (42137850, 42146000)
ANCHOR = {"Q6": 2300, "Q7": 3842}   # B3: probe offset of CYP2D6 position 42128000
MIN_ALN = 1000
MAX_DE = 0.065                      # amendment 1.1: drops CYP2D8P (de 0.094 on GRCh38; D6-on-D7 is 0.042)
CLEAN_WIN = 20                      # amendment 1.2
ANCHOR_GAP = 3000
TAIL_MAX_INDEL = 500
FIRST, LAST = 3, 116                # sites typed
ZONES = [("3-8", 3, 8), ("9-39", 9, 39), ("40-73", 40, 73), ("74-116", 74, 116)]


def sh(cmd, inp=None):
    r = subprocess.run(cmd, input=inp, capture_output=True, text=True)
    return r.stdout, r.stderr, r.returncode


def fetch(a, b):
    out, err, rc = sh(["samtools", "faidx", REF, f"{CHROM}:{a}-{b}"])
    if rc != 0:
        sys.exit("samtools faidx failed: " + err)
    return "".join(out.split("\n")[1:]).upper()


def load_sites(path=SITES):
    sites = []
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        sites.append({"i": len(sites), "p6": int(f[1]), "b6": [x.upper() for x in f[2].strip().split(",")],
                      "p7": int(f[3]), "b7": f[4].strip().upper(), "ann": f[5]})
    return sites


def read_fasta(path):
    seqs, name = collections.OrderedDict(), None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].strip().split()[0]
            seqs[name] = []
        elif name is not None:
            seqs[name].append(line.strip())
    return collections.OrderedDict((k, "".join(v).upper()) for k, v in seqs.items())


CS_RE = re.compile(r"(:[0-9]+|\*[a-z][a-z]|\+[a-z]+|-[a-z]+)")


class Hit:
    """One minimap2 hit of a probe on a haplotype, with per-probe-offset target base and coordinate."""

    def __init__(self, fields, probe_seq):
        self.probe = fields[0]
        self.qs, self.qe = int(fields[2]), int(fields[3])
        self.strand = fields[4]
        self.ts, self.te = int(fields[7]), int(fields[8])
        self.alnlen = int(fields[10])
        cs = [x for x in fields[12:] if x.startswith("cs:Z:")][0][5:]
        self.de = float([x for x in fields[12:] if x.startswith("de:f:")][0][5:])
        n = self.qe - self.qs
        self.tbase = [None] * n      # haplotype base at probe offset (None = deleted in haplotype)
        self.tpos = [None] * n       # 0-based haplotype coordinate
        self.indels = []             # (probe offset where it sits, length)
        q, t = self.qs, self.ts
        for op in CS_RE.findall(cs):
            if op[0] == ":":
                k = int(op[1:])
                for j in range(k):
                    self.tbase[q - self.qs + j] = probe_seq[q + j]
                    self.tpos[q - self.qs + j] = t + j
                q += k
                t += k
            elif op[0] == "*":
                self.tbase[q - self.qs] = op[1].upper()
                self.tpos[q - self.qs] = t
                q += 1
                t += 1
            elif op[0] == "+":           # bases in the probe that the haplotype lacks
                self.indels.append((q, len(op) - 1))
                q += len(op) - 1
            else:                        # bases in the haplotype that the probe lacks
                self.indels.append((q, len(op) - 1))
                t += len(op) - 1
        assert q == self.qe and t == self.te, (q, self.qe, t, self.te)
        self.anchor = self.ts + (ANCHOR[self.probe] - self.qs)

    def covers(self, off, length=1):
        return self.qs <= off and off + length <= self.qe

    def clean(self, off, length=1):
        """No insertion or deletion within CLEAN_WIN bases of the site (either end of a multi-base string)."""
        return not any(off - CLEAN_WIN <= q <= off + length - 1 + CLEAN_WIN for (q, ln) in self.indels)

    def max_indel_between(self, a, b):
        return max([ln for (q, ln) in self.indels if a <= q <= b] or [0])


def site_offset(site, probe):
    return site["p6"] - Q6[0] if probe == "Q6" else site["p7"] - Q7[0]


def call_site(hit, site):
    """One site through one hit: (state, target coordinate, clean). State is '6', '7', 'x' or '-' (not covered)."""
    off = site_offset(site, hit.probe)
    length = len(site["b7"])
    if not hit.covers(off, length):
        return "-", None, False
    k = off - hit.qs
    clean = hit.clean(off, length)
    if length == 1:
        base = hit.tbase[k]
        if base is None:
            return "x", None, clean
        state = "6" if base in site["b6"] else ("7" if base == site["b7"] else "x")
        return state, hit.tpos[k], clean
    # multi-base: any insertion or deletion inside the interval gives x
    # an op recorded at the interval start or end lies outside it; bases the haplotype lacks show as None
    inside = [ln for (q, ln) in hit.indels if off < q < off + length]
    if inside or any(b is None for b in hit.tbase[k:k + length]):
        return "x", hit.tpos[k], clean
    s = "".join(hit.tbase[k:k + length])
    state = "6" if s in site["b6"] else ("7" if s == site["b7"] else "x")
    return state, hit.tpos[k], clean


def align(target_seq, work, probes_fa, probe_seqs):
    tfa = os.path.join(work, "target.fa")
    with open(tfa, "w") as fh:
        fh.write(">t\n" + target_seq + "\n")
    out, err, rc = sh(["minimap2", "-x", "asm20", "-c", "--cs", "-N", "50", "-p", "0.1", tfa, probes_fa])
    if rc != 0:
        sys.exit("minimap2 failed: " + err)
    hits, odd, dropped = [], False, 0
    for line in out.splitlines():
        f = line.split("\t")
        if int(f[10]) < MIN_ALN:
            continue
        if float([x for x in f[12:] if x.startswith("de:f:")][0][5:]) > MAX_DE:
            dropped += 1
            continue
        if f[4] != "+":
            odd = True
            continue
        hits.append(Hit(f, probe_seqs[f[0]]))
    return hits, odd, dropped


def runs_and_class(states):
    """states: dict site index -> char. Returns (class, direction, switches, patches) per B6 as amended."""
    det = [(i, s) for i, s in sorted(states.items()) if s in "67"]
    runs = []
    for i, s in det:
        if runs and runs[-1][0] == s:
            runs[-1][1].append(i)
        else:
            runs.append([s, [i]])
    if not runs:
        return "complex", "", [], []
    if len(runs) == 1:
        return ("D6" if runs[0][0] == "6" else "D7"), "", [], []
    keep_idx = [k for k, r in enumerate(runs) if len(r[1]) > 2]
    if not keep_idx:
        return "complex", "", [], [i for r in runs for i in r[1]]
    segments = []                       # [state, [sites of its kept runs]]
    for k in keep_idx:
        s, idx = runs[k]
        if segments and segments[-1][0] == s:
            segments[-1][1].extend(idx)
        else:
            segments.append([s, list(idx)])
    patches = []
    for k, (s, idx) in enumerate(runs):
        if len(idx) > 2:
            continue
        prev = [runs[j][0] for j in keep_idx if j < k]
        nxt = [runs[j][0] for j in keep_idx if j > k]
        if prev and nxt:
            if prev[-1] == nxt[0] and s != prev[-1]:      # inside one segment, other state
                patches.extend(idx)
        elif nxt:
            if s != nxt[0]:                               # beyond the outer end of the first segment
                patches.extend(idx)
        elif prev:
            if s != prev[-1]:
                patches.extend(idx)
    switches = [(segments[k][1][-1], segments[k + 1][1][0]) for k in range(len(segments) - 1)]
    if len(segments) == 1:
        return ("D6" if segments[0][0] == "6" else "D7"), "", switches, patches
    if len(segments) == 2:
        return "hybrid", segments[0][0] + ">" + segments[1][0], switches, patches
    if len(segments) == 3:
        return "tract", ">".join(m[0] for m in segments), switches, patches
    return "complex", ">".join(m[0] for m in segments), switches, patches


def type_haplotype(seq, sites, work, probes_fa, probe_seqs):
    """Returns (copies, odd, dropped). Each copy: dict with anchor, tail, string, class, switches, patches, coords."""
    hits, odd, dropped = align(seq, work, probes_fa, probe_seqs)
    hits.sort(key=lambda h: h.anchor)
    groups = []
    for h in hits:
        if groups and h.anchor - groups[-1][-1].anchor <= ANCHOR_GAP:
            groups[-1].append(h)
        else:
            groups.append([h])
    use = [s for s in sites if FIRST <= s["i"] <= LAST]
    s3, s4 = sites[3], sites[4]
    copies = []
    for g in groups:
        states, coords = {}, {}
        for s in use:
            calls = [call_site(h, s) for h in g]
            seen = [(st, tp, h.probe) for (st, tp, cl), h in zip(calls, g) if st != "-"]
            clean = [(st, tp, h.probe) for (st, tp, cl), h in zip(calls, g) if st != "-" and cl]
            if clean:
                seen = clean
            if not seen:
                states[s["i"]] = "-"
            elif len({st for st, _, _ in seen}) == 1:
                states[s["i"]] = seen[0][0]
            else:
                states[s["i"]] = "c"
            coords[s["i"]] = sorted({(pr, tp) for st, tp, pr in seen if tp is not None})
        tail7 = any(h.probe == "Q7" and h.covers(site_offset(s3, "Q7")) and h.covers(site_offset(s4, "Q7"))
                    and h.max_indel_between(site_offset(s3, "Q7"), site_offset(s4, "Q7")) <= TAIL_MAX_INDEL for h in g)
        tail6 = any(h.probe == "Q6" and h.covers(site_offset(s3, "Q6")) and h.covers(site_offset(s4, "Q6"))
                    and h.max_indel_between(site_offset(s3, "Q6"), site_offset(s4, "Q6")) <= TAIL_MAX_INDEL for h in g)
        tail = "conflict" if tail6 and tail7 else ("6-tail" if tail6 else ("7-tail" if tail7 else "unknown"))
        cls, direction, switches, patches = runs_and_class(states)
        body = [states[i] for i in range(9, LAST + 1)]
        copies.append({
            "anchor": min(h.anchor for h in g), "tail": tail,
            "string": "".join(states[i] for i in range(FIRST, LAST + 1)),
            "class": cls, "dir": direction, "switches": switches, "patches": patches,
            "mostly": "6" if body.count("6") > body.count("7") else ("7" if body.count("7") > body.count("6") else "?"),
            "coords": coords, "n_hits": len(g),
        })
    return copies, odd, dropped


def copy_line(c):
    s = c["string"]
    return (f"anchor={c['anchor']} tail={c['tail']} class={c['class']}{'(' + c['dir'] + ')' if c['dir'] else ''} "
            f"mostly={c['mostly']} switches={c['switches']} patches={c['patches']} "
            f"n6={s.count('6')} n7={s.count('7')} x={s.count('x')} c={s.count('c')} uncovered={s.count('-')}")


# ---------------------------------------------------------------- T1, planted cases, mutants

def t1_check(ref_win, sites_reader, sites_true, work, probes_fa, probe_seqs):
    """Returns (ok, lines). sites_reader is the table the reader uses; sites_true gives the expected coordinates."""
    copies, odd, dropped = type_haplotype(ref_win, sites_reader, work, probes_fa, probe_seqs)
    lines, ok = [f"copies found: {len(copies)}; odd: {odd}; hits dropped by the divergence filter: {dropped}"], True
    for c in copies:
        lines.append("  " + copy_line(c))
    if len(copies) != 2 or odd:
        return False, lines + ["FAIL: expected exactly two copies and no reverse-strand hit"]
    want = [("6", "6-tail", "p6"), ("7", "7-tail", "p7")]     # lower coordinate first
    for c, (state, tail, key) in zip(copies, want):
        if c["string"] != state * (LAST - FIRST + 1):
            ok = False
            lines.append(f"FAIL: copy at {c['anchor']} is not all '{state}'")
        if c["tail"] != tail:
            ok = False
            lines.append(f"FAIL: copy at {c['anchor']} has tail {c['tail']}, expected {tail}")
        bad = 0
        for s in sites_true:
            if not (FIRST <= s["i"] <= LAST):
                continue
            for probe, tp in c["coords"].get(s["i"], []):
                if tp + WIN[0] != s[key]:
                    bad += 1
        n_coord = sum(len(v) for v in c["coords"].values())
        lines.append(f"  coordinate test, copy at {c['anchor']}: {n_coord} projections checked, {bad} off")
        if bad or n_coord == 0:
            ok = False
            lines.append("FAIL: coordinate test")
    return ok, lines


def plant(ref_win, sites, idxs):
    seq = list(ref_win)
    for i in idxs:
        s = sites[i]
        k = s["p6"] - WIN[0]
        for j, ch in enumerate(s["b7"]):
            seq[k + j] = ch
    return "".join(seq)


def selftest(out, work, probes_fa, probe_seqs, sites):
    rep, ok_all = [], True
    ref_win = fetch(*WIN)
    rep.append("## T1, the reader on GRCh38 itself")
    ok, lines = t1_check(ref_win, sites, sites, work, probes_fa, probe_seqs)
    rep += lines + [f"T1: {'PASS' if ok else 'FAIL'}", ""]
    ok_all &= ok

    rep.append("## Mutants (each must make T1 fail)")
    swapped = [dict(s, b6=[s["b7"]], b7=s["b6"][0]) for s in sites]
    ok_s, lines_s = t1_check(ref_win, swapped, sites, work, probes_fa, probe_seqs)
    rep.append(f"Swap (base columns swapped): T1 {'passes -> CONTROL DEAD' if ok_s else 'fails, as it must'}; "
               f"{[l for l in lines_s if l.startswith('FAIL')][:2]}")
    ok_all &= (not ok_s)
    shifted = [dict(s, p6=sites[min(s["i"] + 1, len(sites) - 1)]["p6"], p7=sites[min(s["i"] + 1, len(sites) - 1)]["p7"])
               for s in sites]
    ok_h, lines_h = t1_check(ref_win, shifted, sites, work, probes_fa, probe_seqs)
    coord_fail = any("coordinate test" in l and l.startswith("FAIL") for l in lines_h)
    rep.append(f"Shift (each site given the next site's positions): T1 {'passes -> CONTROL DEAD' if ok_h else 'fails'}; "
               f"coordinate test failed: {coord_fail}; {[l for l in lines_h if 'coordinate test,' in l]}")
    ok_all &= (not ok_h) and coord_fail
    rep.append("")

    rep.append("## Planted cases (expected output is in the gate record)")
    cases = [
        ("(i) CYP2D7 bases at sites 20-40", list(range(20, 41)), ("tract", [(19, 20), (40, 41)], [])),
        ("(ii) CYP2D7 bases at sites 3-8", list(range(3, 9)), ("hybrid", [(8, 9)], [])),
        ("(iii) CYP2D7 base at site 5 only", [5], ("D6", [], [5])),
    ]
    for name, idxs, (cls, sw, pt) in cases:
        copies, odd, dropped = type_haplotype(plant(ref_win, sites, idxs), sites, work, probes_fa, probe_seqs)
        c = copies[0] if copies else None
        good = (c is not None and len(copies) == 2 and c["class"] == cls and c["switches"] == sw and c["patches"] == pt
                and copies[1]["class"] == "D7" and (cls != "hybrid" or c["dir"] == "7>6"))
        rep.append(f"{name}: {'PASS' if good else 'FAIL'}; first copy: {copy_line(c) if c else 'none'}")
        ok_all &= good
    rep.append("")
    rep.append(f"SELFTEST: {'PASS' if ok_all else 'FAIL'}")
    return ok_all, rep, ref_win


# ---------------------------------------------------------------- B1 / T0

def vcf_samples():
    out, err, rc = sh(["bcftools", "query", "-l", VCF])
    return out.split()


def missing_alleles(samples):
    out, err, rc = sh(["bcftools", "query", "-f", "%POS[\t%GT]\n", VCF])   # the file holds only the window
    miss = {(s, h): 0 for s in samples for h in (1, 2)}
    n = 0
    for line in out.splitlines():
        n += 1
        f = line.split("\t")
        assert WIN[0] <= int(f[0]) <= WIN[1], f[0]
        gts = f[1:]
        assert len(gts) == len(samples)
        for s, gt in zip(samples, gts):
            al = re.split(r"[|/]", gt)
            if len(al) == 1:
                al = [al[0], al[0]]
            for h in (1, 2):
                if al[h - 1] == ".":
                    miss[(s, h)] += 1
    return miss, n


def build_haps(samples, work):
    ref_out, err, rc = sh(["samtools", "faidx", REF, f"{CHROM}:{WIN[0]}-{WIN[1]}"])
    vcf_local = os.path.join(work, "v.vcf.gz")
    subprocess.run(["cp", VCF, vcf_local], check=True)
    subprocess.run(["bcftools", "index", "-f", "-t", vcf_local], check=True)
    haps, msgs = collections.OrderedDict(), {}
    for s in samples:
        for h in (1, 2):
            out, err, rc = sh(["bcftools", "consensus", "-s", s, "-H", str(h), vcf_local], inp=ref_out)
            if rc != 0:
                sys.exit(f"bcftools consensus failed for {s} {h}: {err}")
            haps[f"{s}#{h}"] = "".join(out.split("\n")[1:]).upper()
            msgs[f"{s}#{h}"] = err
    return haps, msgs


def skipped_records(msg):
    return sum(1 for l in msg.splitlines() if re.search(r"skip|overlap", l, re.I))


# ---------------------------------------------------------------- main run

def main():
    if len(sys.argv) != 3 or sys.argv[1] not in ("selftest", "run"):
        sys.exit(__doc__)
    mode, out = sys.argv[1], sys.argv[2]
    work = os.path.join(out, "work")
    os.makedirs(work, exist_ok=True)
    sites = load_sites()
    probe_seqs = {"Q6": fetch(*Q6), "Q7": fetch(*Q7)}
    probes_fa = os.path.join(work, "probes.fa")
    with open(probes_fa, "w") as fh:
        for k, v in probe_seqs.items():
            fh.write(f">{k}\n{v}\n")

    report = ["# Switch truth table: outcome", "",
              f"sites in file: {len(sites)}; probes Q6 {len(probe_seqs['Q6'])} bp, Q7 {len(probe_seqs['Q7'])} bp", ""]
    ok, rep, ref_win = selftest(out, work, probes_fa, probe_seqs, sites)
    report += rep
    if mode == "selftest" or not ok:
        open(os.path.join(out, "selftest.md" if mode == "selftest" else "report.md"), "w").write("\n".join(report) + "\n")
        print("\n".join(report))
        sys.exit(0 if ok else 2)

    def finish(stop=None):
        if stop:
            report.append("")
            report.append(f"STOPPED: {stop}")
        open(os.path.join(out, "report.md"), "w").write("\n".join(report) + "\n")
        print("\n".join(report))
        sys.exit(0 if not stop else 3)

    # ---- T0
    report += ["", "## T0, the source can be rebuilt"]
    samples = vcf_samples()
    miss, nrec = missing_alleles(samples)
    haps, msgs = build_haps(samples, work)
    with open(os.path.join(out, "haps.fa"), "w") as fh:
        for k, v in haps.items():
            fh.write(f">{k}\n{v}\n")
    panel = read_fasta(PANEL)
    same = sum(1 for k in haps if panel.get(k) == haps[k])
    only_panel = sorted(set(panel) - set(haps))
    report.append(f"VCF samples: {len(samples)}; records in window: {nrec}; haplotypes rebuilt: {len(haps)}")
    report.append(f"byte-identical to panel_haps.fa: {same} of {len(haps)}; panel names with no rebuilt haplotype: {only_panel}")
    diff = [k for k in haps if panel.get(k) != haps[k]]
    if diff:
        report.append(f"differ from the panel (the rebuilt sequence is used): {diff[:20]}{' ...' if len(diff) > 20 else ''}")

    # ---- type every haplotype
    typed, odd_flag, n_dropped = {}, {}, {}
    for k, seq in haps.items():
        typed[k], odd_flag[k], n_dropped[k] = type_haplotype(seq, sites, work, probes_fa, probe_seqs)
    report.append(f"hits dropped by the divergence filter, per haplotype (dropped: haplotypes): "
                  f"{dict(sorted(collections.Counter(n_dropped.values()).items()))}")
    excl_reason = {}
    with open(os.path.join(out, "t0_source.tsv"), "w") as fh:
        fh.write("hap\tlength\tidentical_to_panel\tmissing_alleles\tskipped_records\todd\tconflict_sites\tcopies\n")
        for k in haps:
            s, h = k.rsplit("#", 1)
            nconf = sum(c["string"].count("c") for c in typed[k])
            nskip = skipped_records(msgs[k])
            fh.write(f"{k}\t{len(haps[k])}\t{int(panel.get(k) == haps[k])}\t{miss[(s, int(h))]}\t{nskip}\t"
                     f"{int(odd_flag[k])}\t{nconf}\t{len(typed[k])}\n")
            why = []
            if miss[(s, int(h))]:
                why.append("missing allele")
            if nskip:
                why.append("skipped record")
            if odd_flag[k]:
                why.append("odd")
            if nconf > 5:
                why.append("more than 5 conflict sites")
            if why:
                excl_reason.setdefault(s, []).append(f"{k}: {', '.join(why)}")
    with_bam = sorted(d for d in os.listdir(RUNS) if os.path.exists(f"{RUNS}/{d}/{d}_pgx_regions.bam"))
    excl_bam = [s for s in with_bam if s in excl_reason]
    n_miss = sum(1 for k in haps if miss[(k.rsplit('#', 1)[0], int(k.rsplit('#', 1)[1]))])
    n_skip = sum(1 for k in haps if skipped_records(msgs[k]))
    report.append(f"haplotypes with a missing allele: {n_miss}; with a skipped record: {n_skip}; "
                  f"odd: {sum(odd_flag.values())}")
    report.append(f"samples excluded: {len(excl_reason)} of {len(samples)}; among the {len(with_bam)} with a BAM: {len(excl_bam)}")
    for s in sorted(excl_reason):
        report.append(f"  excluded {s}: {'; '.join(excl_reason[s])}")
    not_in_vcf = [s for s in with_bam if s not in samples]
    report.append(f"samples with a BAM that are not in the VCF: {len(not_in_vcf)} {not_in_vcf[:10]}")
    limit = len(with_bam) // 10
    report.append(f"T0 rule: stop if more than {limit} of the {len(with_bam)} are excluded -> "
                  f"{'STOP' if len(excl_bam) > limit else 'continue'}")
    if len(excl_bam) > limit:
        finish("T0: too many samples excluded; this source is not good enough")

    # ---- T2
    report += ["", "## T2, agreement with real assemblies"]
    loci = read_fasta(LOCI)
    t2_ok = True
    by_sample = collections.defaultdict(dict)
    for name, seq in loci.items():
        f = name.split("#")
        copies, odd, dropped = type_haplotype(seq, sites, work, probes_fa, probe_seqs)
        by_sample[f[0]][f"real#{f[1]}"] = [(c["tail"], c["string"]) for c in copies]
        report.append(f"real assembly {f[0]}#{f[1]} ({len(seq)} bp): {len(copies)} copies; odd {odd}")
        for c in copies:
            report.append("    " + copy_line(c))
    for s in sorted(by_sample):
        for h in ("1", "2"):
            k = f"{s}#{h}"
            if k not in typed:
                report.append(f"FAIL: {k} is not in the VCF")
                t2_ok = False
                continue
            by_sample[s][f"panel#{h}"] = [(c["tail"], c["string"]) for c in typed[k]]
            report.append(f"VCF route {k} ({len(haps[k])} bp): {len(typed[k])} copies")
            for c in typed[k]:
                report.append("    " + copy_line(c))
        real = sorted([by_sample[s].get("real#1"), by_sample[s].get("real#2")], key=repr)
        pan = sorted([by_sample[s].get("panel#1"), by_sample[s].get("panel#2")], key=repr)
        agree = real == pan
        report.append(f"{s}: haplotype sets agree: {agree}")
        if not agree:
            t2_ok = False
            for a, b in zip(real, pan):
                if a != b:
                    report.append(f"  difference: real {len(a) if a else 0} copies, VCF route {len(b) if b else 0} copies")
                    for (ta, sa), (tb, sb) in zip(a or [], b or []):
                        d = [i + FIRST for i, (x, y) in enumerate(zip(sa, sb)) if x != y]
                        report.append(f"    tails {ta} vs {tb}; sites that differ: {d}")
    report.append(f"T2: {'PASS' if t2_ok else 'FAIL'}")
    if not t2_ok:
        finish("T2: the VCF route does not reproduce the real assemblies; the table is not truth")

    # ---- tables
    exp = json.load(open(EXPECTED))
    struct = json.load(open(STRUCT))
    with open(os.path.join(out, "copies.tsv"), "w") as fh:
        fh.write("sample\thap\tcopy\tanchor\ttail\tclass\tdir\tmostly\tswitches\tpatches\tstring\n")
        for k, copies in typed.items():
            s, h = k.rsplit("#", 1)
            for n, c in enumerate(copies):
                fh.write(f"{s}\t{h}\t{n}\t{c['anchor']}\t{c['tail']}\t{c['class']}\t{c['dir']}\t{c['mostly']}\t"
                         f"{';'.join(f'{a}|{b}' for a, b in c['switches'])}\t{','.join(map(str, c['patches']))}\t{c['string']}\n")
    per_sample = {}
    with open(os.path.join(out, "sample_sites.tsv"), "w") as fs, open(os.path.join(out, "sample_zones.tsv"), "w") as fz:
        fs.write("sample\tsite\td6_copies\tdetermined_copies\tundetermined_copies\n")
        fz.write("sample\texcluded\t" + "\t".join(f"zone_{z}_min\tzone_{z}_max" for z, _, _ in ZONES) + "\tcopies\n")
        for s in samples:
            cs = typed[f"{s}#1"] + typed[f"{s}#2"]
            d6 = {}
            for i in range(FIRST, LAST + 1):
                col = [c["string"][i - FIRST] for c in cs]
                d6[i] = col.count("6")
                fs.write(f"{s}\t{i}\t{col.count('6')}\t{col.count('6') + col.count('7')}\t"
                         f"{len(col) - col.count('6') - col.count('7')}\n")
            per_sample[s] = d6
            zz = "\t".join(f"{min(d6[i] for i in range(a, b + 1))}\t{max(d6[i] for i in range(a, b + 1))}" for _, a, b in ZONES)
            fz.write(f"{s}\t{int(s in excl_reason)}\t{zz}\t{len(cs)}\n")

    # ---- T3
    report += ["", "## T3, agreement with the old labels"]
    plain = [s for s in exp if exp[s]["d6_genes"] == 2 and exp[s]["d7ex9_units"] == 0 and struct.get(s) == ["ref-like", "ref-like"]]
    n_h = n_ok = 0
    exceptions, findings = [], collections.Counter()
    for s in sorted(plain):
        if s not in samples or s in excl_reason:
            continue
        for h in (1, 2):
            cps = typed[f"{s}#{h}"]
            n_h += 1
            good = (len(cps) == 2 and cps[0]["tail"] == "6-tail" and cps[0]["mostly"] == "6"
                    and cps[1]["tail"] == "7-tail" and cps[1]["mostly"] == "7")
            n_ok += good
            if not good:
                exceptions.append(f"{s}#{h}: " + " | ".join(copy_line(c) for c in cps))
            for c in cps:
                if c["class"] in ("hybrid", "tract", "complex"):
                    findings[c["class"]] += 1
                if c["patches"]:
                    findings["copy with patch"] += 1
    share = n_ok / n_h if n_h else 0.0
    report.append(f"plain by label: {len(plain)}; in the VCF and not excluded: {n_h // 2} samples, {n_h} haplotypes")
    report.append(f"typed as [6-tail mostly-6 copy, 7-tail mostly-7 copy]: {n_ok} of {n_h} = {100 * share:.2f} %")
    for e in exceptions:
        report.append("  exception " + e)
    report.append(f"on these haplotypes (not counted against the rule): {dict(findings)}")
    conf = collections.Counter()
    for s in exp:
        if s in samples:
            mine = sum(1 for h in (1, 2) for c in typed[f"{s}#{h}"] if c["mostly"] == "6")
            conf[(exp[s]["d6_genes"], mine)] += 1
    report.append("label d6_genes against copies that are mostly 6 (label, typed): count -> " +
                  ", ".join(f"{k}: {v}" for k, v in sorted(conf.items())))
    report.append(f"T3 rule (at least 99 %): {'PASS' if share >= 0.99 else 'FAIL'}")
    if share < 0.99:
        finish("T3: the reader and the labels disagree on plain samples")

    # ---- T4
    report += ["", "## T4, known samples"]
    for s in ("HG03225", "NA18959", "NA18565", "HG002", "HG00423"):
        if s not in samples:
            report.append(f"{s}: not in the VCF")
            continue
        report.append(f"{s} (label {exp.get(s)}; excluded: {s in excl_reason})")
        for h in (1, 2):
            for c in typed[f"{s}#{h}"]:
                report.append(f"    hap {h}: " + copy_line(c))
        z = per_sample[s]
        report.append("    CYP2D6-type copies per zone (min-max): " +
                      ", ".join(f"{n} {min(z[i] for i in range(a, b + 1))}-{max(z[i] for i in range(a, b + 1))}" for n, a, b in ZONES))
    if "HG03225" in samples:
        nohap = [h for h in (1, 2) if not any(c["mostly"] == "6" for c in typed[f"HG03225#{h}"])]
        report.append(f"HG03225 rule: a haplotype with no mostly-6 copy exists: {bool(nohap)} (haplotypes {nohap})")
        if not nohap:
            finish("T4: HG03225 has no haplotype without a CYP2D6-type copy")

    # ---- T5 and the baseline
    report += ["", "## T5, is there enough to test a step-finder"]
    usable = [s for s in with_bam if s in samples and s not in excl_reason]
    gap_samples = collections.defaultdict(set)
    carriers, tract_s, patch_s = set(), set(), set()
    with open(os.path.join(out, "switches.tsv"), "w") as fh:
        fh.write("sample\thap\tcopy\tclass\tdir\tswitch_left_site\tswitch_right_site\thas_bam\n")
        for s in samples:
            for h in (1, 2):
                for n, c in enumerate(typed[f"{s}#{h}"]):
                    for a, b in c["switches"]:
                        fh.write(f"{s}\t{h}\t{n}\t{c['class']}\t{c['dir']}\t{a}\t{b}\t{int(s in usable)}\n")
                        if s in usable:
                            gap_samples[(a, b)].add(s)
                            carriers.add(s)
                    if s in usable and c["class"] == "tract":
                        tract_s.add(s)
                    if s in usable and c["patches"]:
                        patch_s.add(s)
    report.append(f"usable samples (BAM, in the VCF, not excluded): {len(usable)}")
    report.append(f"samples with at least one switch: {len(carriers)}; different gaps: {len(gap_samples)}")
    for (a, b), ss in sorted(gap_samples.items()):
        report.append(f"  switch between site {a} and site {b}: {len(ss)} samples")
    report.append(f"samples with a tract: {len(tract_s)}; with a patch: {len(patch_s)}")
    enough = len(carriers) >= 10 and len(gap_samples) >= 2
    report.append(f"T5 rule (at least 10 samples and at least 2 gaps): {'MET' if enough else 'NOT MET'}")

    report += ["", "## Baseline: what the old labels cannot express"]
    beyond = set()
    for s in usable:
        for h in (1, 2):
            for c in typed[f"{s}#{h}"]:
                if c["patches"] or c["class"] in ("tract", "complex") or any((a, b) != (8, 9) for a, b in c["switches"]):
                    beyond.add(s)
    report.append(f"usable samples carrying a switch away from exon 9, a tract, a complex copy or a patch: {len(beyond)} of {len(usable)}")
    classes = collections.Counter(c["class"] for s in usable for h in (1, 2) for c in typed[f"{s}#{h}"])
    report.append(f"copy classes over usable samples: {dict(classes)}")
    finish()


if __name__ == "__main__":
    main()
