#!/usr/bin/env python
"""Table S7 numbers: two-stage (adopted) vs single-stage refit, unweighted chi2 by group and
sum z^2 by ratio, read from the two calibration logs (30-replicate evaluation block).
    python code/onestage_table.py results/calibration_ref_v11g_sw.log results/calibration_ref_v11g_sw_ablate_single.log
"""
import re, sys, csv
def parse(log):
    out = {}
    for l in open(log):
        m = re.match(r"(\S+)\s+([\d.]+)\s+([\d.]+)\s+((?:\w+:[+-][\d.]+\s*)+)$", l.strip())
        if m:
            out[m.group(1)] = (float(m.group(2)), float(m.group(3)),
                               {k: float(v) for k, v in re.findall(r"(\w+):([+-][\d.]+)", m.group(4))})
    return out
A, B = parse(sys.argv[1]), parse(sys.argv[2])
rows = {r["sample_id"]: r for r in csv.DictReader(open("data/reference_inventories.csv"))}
groups = [("softwoods, S/G 0", lambda s, sg: sg == 0), ("S/G 0.01-1.5", lambda s, sg: 0 < sg < 1.5),
          ("S/G 1.5-2.5", lambda s, sg: 1.5 <= sg <= 2.5), ("S/G > 2.5", lambda s, sg: sg > 2.5),
          ("softwood anchor", lambda s, sg: s.startswith("anchor")), ("Capanema", lambda s, sg: s.startswith("capanema")),
          ("Happs", lambda s, sg: s.startswith("happs")), ("Balakshin", lambda s, sg: s.startswith("balakshin")),
          ("all", lambda s, sg: True)]
for name, f in groups:
    ids = [s for s in A if f(s, A[s][0])]
    a = sum(A[s][1] for s in ids); b = sum(B[s][1] for s in ids); w = sum(A[s][1] < B[s][1] for s in ids)
    print("%-18s n=%2d  two %7.1f  single %7.1f  two better in %d of %d" % (name, len(ids), a, b, w, len(ids)))
for k in ["b5", "bb", "b1", "c55", "c4o5", "dc"]:
    n = sum(k in A[s][2] for s in A)
    print("%-5s (%2d)  two %7.1f  single %7.1f" % (k, n, sum(A[s][2].get(k, 0) ** 2 for s in A), sum(B[s][2].get(k, 0) ** 2 for s in B)))
