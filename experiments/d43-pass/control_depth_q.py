"""Gene-blind control depth D of every Q sample, before the plan is locked (reads only the 50 norm rows).
Usage: python3 control_depth_q.py <q_samples.tsv> <benchmark_dir> <region_bed> > q_depth.tsv"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "zone-noise"))
import gene_blind  # noqa: E402

q, bdir, bed = sys.argv[1:4]
print("sample\tD")
for line in list(open(q))[1:]:
    s = line.split("\t")[0]
    print(f"{s}\t{gene_blind.control_depth(os.path.join(bdir, s + '_pgx_regions.bam'), bed):.4f}")
