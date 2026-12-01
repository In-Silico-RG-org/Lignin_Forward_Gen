#!/usr/bin/env python
"""Simulated quantities the manuscript quotes at the adopted constants: linkages, chains, welds,
fragments, share of nucleation events that close as resinols, unreacted side chains, size dependence.

    python code/adopted_model_statistics.py > results/adopted_model_statistics.log
"""
import json, os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import mini_forward_generator as mfg
P = {k: v for k, v in json.load(open(os.path.join(H, os.pardir, "results", "adopted_params.json"))).items() if k[0] != "_"}
K = ("bo4", "b5", "bb", "b1", "55", "4o5")


class Rec(mfg.MiniForwardKMC):
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.split = {(x, w): 0 for x in ("55", "4o5") for w in ("weld", "elective")}

    def _bond(self, kind, a, b):
        if kind in ("55", "4o5"):
            size = {}
            for u in self.units:
                r = self.dsu.find(u); size[r] = size.get(r, 0) + 1
            both = all(size[self.dsu.find(u.uid)] >= 2 for u in (a, b))
            self.split[(kind, "weld" if both else "elective")] += 1
        super()._bond(kind, a, b)


def cell(sg, n, reps):
    S = []
    for r in range(reps):
        g = Rec(sg, n_target=n, params=P, seed=61000 + r + int(100 * sg)); g.run(); S.append((g, g.summary()))
    nb = np.mean([s["n_bonds"] for _, s in S]); m = lambda f: np.mean([f(g, s) for g, s in S])
    frac = {k: 100 * sum(g.bonds[k] for g, _ in S) / sum(s["n_bonds"] for _, s in S) for k in K}
    return dict(frac=frac, bonds=nb, births=m(lambda g, s: s["n_nucleation_events"]),
                frags=m(lambda g, s: s["n_frags"]), welds=m(lambda g, s: s["n_chain_welds"]),
                elect=m(lambda g, s: s["n_monomer_condensed"]), unre=m(lambda g, s: s["unreacted_sidechain_per100"]),
                res=sum(g.bonds["bb"] for g, _ in S) / sum(s["n_nucleation_events"] for _, s in S),
                split={k: 100 * sum(g.split[k] for g, _ in S) / sum(s["n_bonds"] for _, s in S) for k in S[0][0].split},
                closed=np.mean([s["n_frags"] == 1 for _, s in S]))


print("N = 120, 200 runs per S/G")
for sg in (0, 0.5, 1, 2, 3, 4):
    c = cell(sg, 120, 200)
    print("S/G %-4s" % sg, " ".join("%s %.1f" % (k, v) for k, v in c["frac"].items()),
          "| bonds %.1f births %.2f welds %.2f elective %.2f frags %.2f one-molecule %.0f%% | resinol share %.0f%% | unreacted %.1f"
          % (c["bonds"], c["births"], c["welds"], c["elect"], c["frags"], 100 * c["closed"], 100 * c["res"], c["unre"]))
    print("         ", {"%s %s" % k: round(v, 2) for k, v in c["split"].items()})
print("\nsize dependence, 150 runs per cell, constants unchanged")
for sg in (0, 1, 3):
    for n in (20, 40, 80, 120, 240):
        c = cell(sg, n, 150)
        print("S/G %d DP %3d" % (sg, n), " ".join("%s %.1f" % (k, v) for k, v in c["frac"].items()),
              "| births %.2f frags %.2f" % (c["births"], c["frags"]))
print("\ncommelinid features, S/G 0.8, 40 runs, main effects in percentage points")
import itertools
L = {"pct_h": .1, "frac_pca": .3, "frac_tricin": .15}; out = {}
for lv in itertools.product((0, 1), repeat=3):
    agg = dict.fromkeys(K, 0)
    for r in range(40):
        p = dict(P); p.update({k: v * l for (k, v), l in zip(L.items(), lv)})
        g = mfg.MiniForwardKMC(0.8, n_target=120, params=p, seed=71000 + r); g.run()
        for k in K: agg[k] += g.bonds[k]
    t = sum(agg.values()); out[lv] = {k: 100 * v / t for k, v in agg.items()}
for i, name in enumerate(L):
    print("%-12s" % name, {k: round(np.mean([out[l][k] for l in out if l[i]]) - np.mean([out[l][k] for l in out if not l[i]]), 2) for k in K})
