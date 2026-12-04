#!/usr/bin/env python
"""Grow long molecules with the adopted constants (NOT refitted), then cut bonds until the pool has the number-average length
measured for isolated lignins, and score what is left. A cut bond is lost from the count, as NMR would lose it.
Cases, fixed before any result (2026-12-01):
  parent 120 or 240 units; cut only beta-O-4 (milling is usually taken to cleave aryl ethers; an assumption), or any bond
  at random; target number-average length 15 (the three direct values, docs/22) or 10 (low end of the proxies); plus no cut.
Cuts are drawn at random without replacement over all molecules of a sample and seed base. Every bond joins two fragments, so
each cut adds exactly one fragment. Not modelled: selective extraction of short pieces, new end groups, recondensation.

    python code/score_grow_and_cut.py --procs 24
"""
import argparse, multiprocessing as mp, os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import mini_forward_generator as mfg, reference_set as rs
from score_mixtures import P, ROWS, GROUPS
CASES = [(N, None, 0) for N in (120, 240)] + [(N, m, t) for N in (120, 240) for m in ("bo4", "any") for t in (15, 10)]


class Rec(mfg.MiniForwardKMC):
    def __init__(self, *a, **k):
        super().__init__(*a, **k); self.edges = []

    def _bond(self, kind, a, b):
        self.edges.append((kind, a.uid, b.uid)); super()._bond(kind, a, b)


def task(a):
    ci, si, gi, units = a; N, mode, target = CASES[ci]; row = ROWS[si]; inp = rs.sim_inputs(row)
    p = dict(P); p["pct_h"] = inp["pct_h"]; off = int(round(100 * inp["sg"])) + int(round(1000 * inp["pct_h"]))
    b = dict.fromkeys(("bo4", "b5", "bb", "b1", "55", "4o5"), 0); U = F = S2 = ncut = short = 0
    for sb in GROUPS[gi]:
        E, ids, u, r = [], [], 0, 0
        while u < units:
            g = Rec(inp["sg"], n_target=N, params=p, seed=sb + r + off); g.run()
            E += [(k, (r, x), (r, y)) for k, x, y in g.edges]; ids += [(r, x) for x in g.units]; u += N; r += 1
        par = {i: i for i in ids}

        def find(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        f0 = len(ids) - len(E)                       # forest: fragments = units - bonds
        cut = set()
        if mode:
            el = [i for i, e in enumerate(E) if mode == "any" or e[0] == "bo4"]
            want = int(round(len(ids) / target)) - f0; short += want > len(el)
            cut = set(np.random.RandomState(sb + off + 7).choice(el, min(max(want, 0), len(el)), replace=False))
        for i, (k, x, y) in enumerate(E):
            if i not in cut: b[k] += 1; par[find(x)] = find(y)
        size = {}
        for i in ids: f = find(i); size[f] = size.get(f, 0) + 1
        U += len(ids); F += len(size); S2 += sum(v * v for v in size.values()); ncut += len(cut)
    o = {k: 100.0 * v / U for k, v in {"bo4": b["bo4"], "b5": b["b5"], "bb": b["bb"], "b1": b["b1"], "c55": b["55"], "c4o5": b["4o5"], "dc": 2 * b["55"] + b["4o5"] + b["b5"]}.items()}
    return ci, si, gi, rs.chi2_sample(row, o)[0], o, (U, F, S2, ncut, short)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--procs", type=int, default=1); ap.add_argument("--units", type=int, default=3600)
    ap.add_argument("--samples", type=int, default=len(ROWS)); a = ap.parse_args(); cnt = {}
    for r in ROWS: cnt[r["source"]] = cnt.get(r["source"], 0) + 1
    with mp.Pool(a.procs) as q: R = q.map(task, [(c, s, g, a.units) for c in range(len(CASES)) for g in range(len(GROUPS)) for s in range(a.samples)], chunksize=1)
    print("%d samples, %d units per sample and base; adopted constants, no refit" % (a.samples, a.units))
    for ci, (N, m, t) in enumerate(CASES):
        X = [x for x in R if x[0] == ci]; sc = [sum(x[3] / cnt[ROWS[x[1]]["source"]] for x in X if x[2] == g) for g in range(len(GROUPS))]
        U, F, S2, C, sh = (sum(x[5][k] for x in X) for k in range(5)); O = [x[4] for x in X if x[2] == 0]
        print("grown %3d cut %-5s target %2d | Ln %5.1f Lw %6.1f cut %.2f per 100 units%s | fit %6.1f | unused %s mean %.1f sd %.1f |" % (N, m or "no", t, U / F, S2 / U, 100 * C / U, " SHORT" if sh else "", sc[0], " ".join("%.1f" % v for v in sc[1:]), np.mean(sc[1:]), np.std(sc[1:], ddof=1)),
              " ".join("%s %.1f" % (k, np.mean([o[k] for o in O])) for k in ("bo4", "b5", "bb", "b1", "c55", "c4o5")))
