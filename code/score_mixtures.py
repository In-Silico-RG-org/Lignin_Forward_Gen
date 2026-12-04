#!/usr/bin/env python
"""Score the adopted constants (fitted at 120 units, NOT refitted) on MIXTURES of molecule lengths.

NMR measures the average of a mixture, so bonds and units are pooled over all molecules of a sample. Every case
simulates the same number of units per sample and seed base (3600, as 30 molecules of 120). Cases were fixed before
any result was seen (2026-12-01) and are ASSUMED distributions, not measured ones:
  mono n        every molecule n units long (controls; mono 120 is the calibrated setting)
  flory m       geometric (most probable) number distribution, number-average length m
  lit (m, D)    lognormal, number-average m, dispersity D, from measured molar masses (docs/22)
  broad m       lognormal, number-average m, dispersity 4
Lengths run from 2 to 1000 units. Scores: four fitting bases pooled, and five unused bases one by one.

    python code/score_mixtures.py --procs 24
"""
import argparse, json, multiprocessing as mp, os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import mini_forward_generator as mfg, reference_set as rs
P = {k: v for k, v in json.load(open(os.path.join(H, os.pardir, "results", "adopted_params.json"))).items() if k[0] != "_"}
ROWS = rs.load_reference_set()
CASES = [("mono", n) for n in (20, 50, 120, 240)] + [("flory", m) for m in (10, 20, 50, 120)] + [("broad", m) for m in (10, 20, 50)]
# measured averages (docs/22): the direct values, the hardwood MWL proxies, the broad MALLS case. Fixed before running.
CASES += [("lit", (15, 1.8)), ("lit", (12, 2.5)), ("lit", (12, 6.2))]
GROUPS = [(7000, 17000, 27000, 37000)] + [(b,) for b in (101000, 202000, 303000, 404000, 505000)]


def length(rng, kind, m):
    if kind == "mono": return m
    if kind == "lit":
        m, D = m
        while True:
            n = int(round(rng.lognormal(np.log(m) - np.log(D) / 2, np.sqrt(np.log(D)))))
            if 2 <= n <= 1000: return n
    while True:
        n = rng.geometric(1.0 / (m - 1)) + 1 if kind == "flory" else int(round(rng.lognormal(np.log(m / 2.0), np.sqrt(np.log(4)))))
        if 2 <= n <= 1000: return int(n)


def task(a):
    ci, si, gi, units = a; kind, m = CASES[ci]; row = ROWS[si]; inp = rs.sim_inputs(row)
    p = dict(P); p["pct_h"] = inp["pct_h"]; off = int(round(100 * inp["sg"])) + int(round(1000 * inp["pct_h"]))
    gens, L = [], []
    for sb in GROUPS[gi]:
        rng = np.random.RandomState(sb + off + 1); u = r = 0
        while u < units:
            n = length(rng, kind, m)
            g = mfg.MiniForwardKMC(inp["sg"], n_target=n, params=p, seed=sb + r + off); g.run()
            gens.append(g); L.append(n); u += n; r += 1
    o = rs.model_observables(gens); c, t = rs.chi2_sample(row, o)
    return ci, si, gi, c, o, (len(L), sum(L), sum(x * x for x in L)), len(t)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--procs", type=int, default=1); ap.add_argument("--units", type=int, default=3600)
    ap.add_argument("--cases", type=int, nargs="*", default=range(len(CASES))); ap.add_argument("--samples", type=int, default=len(ROWS)); a = ap.parse_args()
    cnt = {}
    for r in ROWS: cnt[r["source"]] = cnt.get(r["source"], 0) + 1
    jobs = [(c, s, g, a.units) for c in a.cases for g in range(len(GROUPS)) for s in range(a.samples)]
    with mp.Pool(a.procs) as q: R = q.map(task, jobs, chunksize=1)
    print("%d samples, %d units per sample and base, chain starts scaled with length, no refit" % (a.samples, a.units))
    print("%-13s %6s %6s | %8s | %-40s %7s %5s | mean per 100 units over samples" % ("case", "Ln", "Lw", "fit", "five unused bases", "mean", "sd"))
    for ci in a.cases:
        X = [x for x in R if x[0] == ci]
        sc = [sum(x[3] / cnt[ROWS[x[1]]["source"]] for x in X if x[2] == g) for g in range(len(GROUPS))]
        N, S1, S2 = (sum(x[5][k] for x in X) for k in range(3)); O = [x[4] for x in X if x[2] == 0]
        print("%-13s %6.1f %6.1f | %8.1f | %-40s %7.1f %5.1f |" % ("%s %s" % (CASES[ci][0], str(CASES[ci][1]).replace(" ", "")), S1 / N, S2 / S1, sc[0], " ".join("%.1f" % v for v in sc[1:]), np.mean(sc[1:]), np.std(sc[1:], ddof=1)),
              " ".join("%s %.1f" % (k, np.mean([o[k] for o in O])) for k in ("bo4", "b5", "bb", "b1", "c55", "c4o5")))
