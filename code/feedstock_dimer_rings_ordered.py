"""Ordered ring pairs of each dimer for the six Figure-5 feedstocks (copy of
feedstock_dimer_rings.py, same seeds/settings as code/feedstock_product_map.py).

Order follows mini_forward_generator._bond(kind, a, b):
  b5, b1 : a = C-beta (radical donor, the free monomer), b = acceptor (gives C5 / C1)
  4o5    : a gives its phenolic O4, b gives C5
  bb, 55 : symmetric; written in the order recorded.
Pairs are written "donor>acceptor" (bb/55: sorted, "X-Y"). The chemistry checks
(b5 acceptor not S; 4o5 C5 side not S; 55 neither S) are counted and printed.

    ~/miniconda3/bin/python code/feedstock_dimer_rings_ordered.py
"""
import sys, json, csv, time, collections
sys.path.insert(0, "code")
import numpy as np
import feedstock_product_map as F
rows = {r["sample_id"]: r for r in csv.DictReader(open("data/reference_inventories.csv"))}
reps = int(sys.argv[1]) if len(sys.argv) > 1 else F.BAR_REPS
SYM = {"bb", "55"}
out, viol = {}, collections.Counter()
for sid, lab in F.BAR_FEEDS:
    t0 = time.time()
    sg, h = float(rows[sid]["sg_ratio"]), float(rows[sid]["h_frac"] or 0)
    p = dict(F.PARAMS); p["pct_h"] = h
    seed = F.SEED + 7
    rng = np.random.RandomState(seed)
    acc = collections.Counter(); rings = collections.defaultdict(collections.Counter)
    for r in range(reps):
        g = F.RecordingKMC(sg, n_target=F.N, params=p, seed=seed + r); g.run()
        ids = list(g.units); n = len(ids)
        kept = []
        for k, a, b in g.edges:
            if k == "bo4":
                if rng.rand() > F.KEEP6: kept.append(("x", a, b))
            else: kept.append((k, a, b))
        for frag in F.fragments(ids, kept):
            if len(frag) == 2:
                s = set(frag); kind, a, b = [e for e in kept if e[1] in s and e[2] in s][0]
                if kind == "x":
                    continue
                ta, tb = g.units[a].mtype, g.units[b].mtype
                pair = "-".join(sorted((ta, tb))) if kind in SYM else "%s>%s" % (ta, tb)
                if (kind in ("b5", "4o5") and tb == "S") or (kind == "55" and "S" in (ta, tb)):
                    viol[(kind, pair)] += 1
                rings[kind][pair] += 2 / n / reps
                acc[kind] += 2 / n / reps
    lab1 = lab.replace("\n", " ")
    out[lab1] = {k: {pr: round(100 * v, 2) for pr, v in rings[k].most_common()} for k in rings}
    print("%-30s %.1fs " % (lab1, time.time() - t0), {k: round(100 * acc[k], 2) for k in acc})
    for k in sorted(rings, key=lambda k: -acc[k]):
        print("    %-4s" % k, out[lab1][k])
print("chemistry violations (kind, pair): count =", dict(viol) or "none")
json.dump(out, open("results/feedstock_dimer_rings_ordered.json", "w"), indent=1)
