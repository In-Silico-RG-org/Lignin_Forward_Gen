"""Full product slate after beta-O-4 cleavage for the four Figure-5 lignins.

Same molecules, seeds and cleavage draws as code/feedstock_product_map.py (N = 120 units,
BAR_REPS = 60 repeats, seed SEED + 7, KEEP6 = 0.675); feedstock_product_map.py itself is not
modified, only its functions are imported.

Cleavage rule (as in feedstock_product_map.products): every bond of the six modelled types
except beta-O-4 survives. Each beta-O-4 is cut with probability KEEP6 = 0.675; with
probability 0.325 it is kept and relabelled "x", because only 67.5 % of bonds in the
quantitative NMR inventories are of the six modelled types, so that share of the modelled
beta-O-4 stands in for linkages the model does not build, which this calculation leaves uncut.

Every aromatic unit is put in exactly one class, by the fragment it ends up in:
  "unmodelled"   the fragment contains at least one "x" bond (any size, dimers included);
  otherwise, fragments held together only by modelled bonds:
  monomer G / S / H; dimer by linkage (b5, bb, b1, 55, 4o5) with ordered ring pair
  (donor>acceptor, as mini_forward_generator._bond(kind, a, b); bb and 55 symmetric);
  trimer (3), tetramer (4), oligo 5-10, 11-30, >30 units.
For the text, the "unmodelled" units are also split as if their x bonds were cut.

    ~/miniconda3/bin/python code/feedstock_product_slate.py | tee results/feedstock_product_slate.log
"""
import collections
import csv
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import feedstock_product_map as F  # noqa: E402

FEEDS = [("sette2011_norwayspruce_mwl", "Spruce (softwood)"),
         ("balakshin2016_birch", "Birch (hardwood)"),
         ("ralph2012_poplar_c3h14_cel", "Poplar C3H-down (31 % H)"),
         ("stewart2009_poplar_f5h_acml", "Poplar F5H-up (S/G 38)")]
SYM = {"bb", "55"}


def size_class(n):
    return {1: "monomer", 2: "dimer", 3: "trimer", 4: "tetramer"}.get(n) or (
        "oligo 5-10" if n <= 10 else "oligo 11-30" if n <= 30 else "oligo >30")


def classify(g, frag, edges, out, w, prefix=""):
    n = len(frag)
    if n == 1:
        out[prefix + "monomer " + g.units[frag[0]].mtype] += w
    elif n == 2:
        k, a, b = edges[0]
        ta, tb = g.units[a].mtype, g.units[b].mtype
        pr = "-".join(sorted((ta, tb))) if k in SYM else "%s>%s" % (ta, tb)
        out[prefix + "dimer %s %s" % (k, pr)] += 2 * w
    else:
        out[prefix + size_class(n)] += n * w


def main():
    rows = {r["sample_id"]: r for r in csv.DictReader(open(os.path.join(REPO, "data", "reference_inventories.csv")))}
    ref = {b["label"].replace("\n", " "): b for b in json.load(open(os.path.join(REPO, "results", "feedstock_product_map.json")))["bars"]}
    res = {}
    for sid, lab in FEEDS:
        t0 = time.time()
        sg, h = float(rows[sid]["sg_ratio"]), float(rows[sid]["h_frac"] or 0)
        p = dict(F.PARAMS)
        p["pct_h"] = h
        seed = F.SEED + 7
        rng = np.random.RandomState(seed)
        out = collections.Counter()      # main classes, % of aromatic units
        split = collections.Counter()    # unmodelled units, re-split with x bonds cut
        nx = nbo4 = 0
        for r in range(F.BAR_REPS):
            g = F.RecordingKMC(sg, n_target=F.N, params=p, seed=seed + r)
            g.run()
            ids = list(g.units)
            n = len(ids)
            w = 100.0 / n / F.BAR_REPS
            kept = []
            for k, a, b in g.edges:      # identical rng use to feedstock_product_map.products
                if k == "bo4":
                    nbo4 += 1
                    if rng.rand() > F.KEEP6:
                        kept.append(("x", a, b))
                        nx += 1
                else:
                    kept.append((k, a, b))
            frags = F.fragments(ids, kept)
            where = {u: i for i, fr in enumerate(frags) for u in fr}
            fedges = collections.defaultdict(list)
            for e in kept:
                fedges[where[e[1]]].append(e)
            for i, fr in enumerate(frags):
                E = fedges[i]
                if any(k == "x" for k, _, _ in E):
                    out["unmodelled"] += len(fr) * w
                    out["unmodelled " + size_class(len(fr))] += len(fr) * w
                    Em = [e for e in E if e[0] != "x"]
                    sub = F.fragments(fr, Em)
                    sw = {u: j for j, s in enumerate(sub) for u in s}
                    se = collections.defaultdict(list)
                    for e in Em:
                        se[sw[e[1]]].append(e)
                    for j, s in enumerate(sub):
                        classify(g, s, se[j], split, w)
                else:
                    classify(g, fr, E, out, w)
        main_keys = [k for k in out if not k.startswith("unmodelled ")]
        tot = sum(out[k] for k in main_keys)
        mono = sum(v for k, v in out.items() if k.startswith("monomer"))
        dim = sum(v for k, v in out.items() if k.startswith("dimer"))
        rb = ref[lab]["products"]
        rmono = 100 * sum(v for k, v in rb.items() if k.endswith("monomer"))
        rdim = 100 * sum(v for k, v in rb.items() if "dimer" in k)
        res[lab] = {"sg": sg, "h": h, "classes": {k: round(out[k], 3) for k in sorted(out)},
                    "unmodelled_if_cut": {k: round(v, 3) for k, v in sorted(split.items())},
                    "x_bonds_per_bo4": round(nx / max(nbo4, 1), 4)}
        print("%-28s %.1fs  sum %.3f  monomers %.2f (map %.2f)  dimers %.2f (map %.2f)  x/bo4 %.3f" % (
            lab, time.time() - t0, tot, mono, rmono, dim, rdim, nx / max(nbo4, 1)))
        for k in sorted(out):
            print("    %-26s %6.2f" % (k, out[k]))
        print("    unmodelled units if their x bonds were cut:")
        for k, v in sorted(split.items()):
            print("      %-24s %6.2f" % (k, v))
    json.dump(res, open(os.path.join(REPO, "results", "feedstock_product_slate.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
