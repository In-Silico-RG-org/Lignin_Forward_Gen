"""Ring types of each dimer for the six Figure-5 feedstocks; same seeds/settings as code/feedstock_product_map.py."""
import sys, json, csv, time, collections
sys.path.insert(0, "code")
import numpy as np
import feedstock_product_map as F
rows = {r["sample_id"]: r for r in csv.DictReader(open("data/reference_inventories.csv"))}
reps = int(sys.argv[1]) if len(sys.argv) > 1 else F.BAR_REPS
out = {}
for sid, lab in F.BAR_FEEDS:
    t0 = time.time()
    sg, h = float(rows[sid]["sg_ratio"]), float(rows[sid]["h_frac"] or 0)
    p = dict(F.PARAMS); p["pct_h"] = h
    seed = F.SEED + 7
    rng = np.random.RandomState(seed)
    acc = collections.Counter(); rings = collections.defaultdict(collections.Counter); n_tot = 0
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
                s = set(frag); kind = [k for k, a, b in kept if a in s and b in s][0]
                if kind != "x":
                    pair = "-".join(sorted(g.units[u].mtype for u in frag))
                    rings[kind][pair] += 2 / n / reps
                    acc[kind] += 2 / n / reps
    lab1 = lab.replace("\n", " ")
    out[lab1] = {k: {pr: round(100 * v, 2) for pr, v in rings[k].most_common()} for k in rings}
    print("%-30s %.1fs " % (lab1, time.time() - t0), {k: round(100 * acc[k], 2) for k in acc})
    for k in sorted(rings, key=lambda k: -acc[k]):
        print("    %-4s" % k, out[lab1][k])
json.dump(out, open("results/feedstock_dimer_rings.json", "w"), indent=1)
