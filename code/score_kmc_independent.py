#!/usr/bin/env python
"""Score Lignin-KMC with statistically independent replicates.

run_kmc(random_seed=s) reseeds numpy with s + step at every step, so two runs with consecutive
seeds use the same random numbers shifted by one step. Here numpy is seeded once per run and
run_kmc draws freely (random_seed=None): reproducible, and independent between runs.

    python code/score_kmc_independent.py --procs 24
"""
import argparse
import json
import os
import sys
import zlib
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import calibrate_kmc_ref as ck
import reference_set as rs


def run_one(a):
    sg, pct_s, params, seed, n = a
    rates = ck.scaled_rates(params)
    np.random.seed(zlib.crc32(("%d-%.4f" % (seed, sg)).encode()) & 0xffffffff)
    mons = ck.create_initial_monomers(pct_s, np.random.rand(ck.INI_MONOS))
    ev = ck.create_initial_events(mons, rates)
    st = ck.create_initial_state(ev, mons)
    ev.append(ck.Event(ck.GROW, [], rate=params["add_rate"]))
    res = ck.run_kmc(rates, st, ev, n_max=n, t_max=ck.SIM_TIME, random_seed=None, sg_ratio=sg)
    return dict(ck.analyze_adj_matrix(res[ck.ADJ_MATRIX])[ck.BONDS]), len(res[ck.MONO_LIST])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=24)
    args = ap.parse_args()
    out = open(os.path.join(ck.OUT, "score_kmc_independent.log"), "w")

    def log(s):
        print(s); sys.stdout.flush(); out.write(s + "\n"); out.flush()

    rows = rs.load_reference_set(); w = ck.source_weights(rows, True); pool = Pool(args.procs)

    def score(params, bases, reps=30):
        tasks, idx = [], []
        for r in rows:
            for b in bases:
                for i in range(reps):
                    tasks.append((r["sg_ratio"], r["sg_ratio"] / (1 + r["sg_ratio"]), params, b + i, 120))
                    idx.append(r["sample_id"])
        by = {}
        for k, o in zip(idx, pool.map(run_one, tasks, chunksize=4)):
            by.setdefault(k, []).append(o)
        obs = {k: ck.observables(v) for k, v in by.items()}
        return ck.total_chi2(obs, rows, w)[0], obs

    sets = [("unfitted", dict(ck.X0))]
    for t in ("s1", "s0", "re"):
        d = json.load(open(os.path.join(ck.OUT, "fitted_params_kmc_ref_v13d_%s_sw.json" % t)))
        sets.append(("fitted_" + t, {k: d[k] for k in ck.X0}))
    for n in (100, 120):
        for seeds in (range(20), range(1000, 1020), range(2000, 2100)):
            tot = {}
            for b, _ in pool.map(run_one, [(0.0, 0.0, dict(ck.X0), s, n) for s in seeds]):
                for k, v in b.items():
                    tot[k] = tot.get(k, 0) + v
            T = float(sum(tot.values()))
            log("softwood unfitted N=%d runs=%d: %s" % (n, len(seeds), {k: round(100 * v / T, 1) for k, v in sorted(tot.items())}))
    for name, p in sets:
        c, obs = score(p, [7000, 17000, 27000, 37000])
        log("%s: chi2 %.1f at 120 independent runs per sample; softwood anchor %s" % (
            name, c, {k: round(v, 1) for k, v in sorted(obs["anchor_softwood"].items())}))
    for name, p in sets[:2]:
        log("%s at 30 runs per base: %s" % (name, " ".join("%.1f" % score(p, [b])[0] for b in (101000, 202000, 303000, 404000, 505000))))
