#!/usr/bin/env python
"""Score the adopted constants (fitted at 120 units) on the 58 lignins at other simulation sizes.

    python code/score_at_sizes.py > results/score_at_sizes.log
"""
import multiprocessing as mp, os, sys
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import json, score_at_bases as S, reference_set as rs
P = {k: v for k, v in json.load(open(os.path.join(H, os.pardir, "results", "adopted_params.json"))).items() if k[0] != "_"}


def one(a):
    n, ref = a; S.N = n; rows = rs.load_reference_set(); p = dict(P)
    if not ref: p["nuc_ref_size"] = n
    c = {}
    for r in rows: c[r["source"]] = c.get(r["source"], 0) + 1
    return n, ref, sum(rs.chi2_sample(r, S.simulate(r, p, 8))[0] / c[r["source"]] for r in rows)


if __name__ == "__main__":
    with mp.Pool(7) as q:
        for n, ref, x in q.map(one, [(n, r) for n in (240, 180, 120, 90, 60, 40) for r in (1, 0)], chunksize=1):
            print("N %3d  chain-start rate %-10s chi2 %.1f" % (n, "scaled" if ref else "not scaled", x))
