#!/usr/bin/env python
"""Naive baselines on the same data and objective as the generator: each ratio to beta-O-4 as a constant, or a straight
line in the S fraction. Weighted least squares; in sample, leave-one-sample-out, leave-one-source-out (13 sources).

    python code/baseline_regression.py > results/baseline_regression.log
"""
import os, re, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import reference_set as rs
R = rs.load_reference_set(); n = {}
for r in R: n[r["source"]] = n.get(r["source"], 0) + 1
D = [(r["sample_id"], r["source"], 1 / n[r["source"]], rs.sim_inputs(r)["sg"], k, v, s) for r in R for k, (v, s) in rs.measured_ratios(r).items()]
group = lambda i: "legacy" if i.startswith("anchor") else re.match(r"[a-z]+", i).group(0)


def fit(T, lin):
    out = {}
    for k in {d[4] for d in D}:
        S = [d for d in T if d[4] == k]
        if not S: continue
        use = lin and len(S) >= 3 and len({d[3] for d in S}) > 1
        X = np.array([[1, d[3] / (1 + d[3])] if use else [1, 0] for d in S], float); w = np.array([np.sqrt(d[2]) / d[6] for d in S])
        out[k] = np.linalg.lstsq(X * w[:, None], np.array([d[5] for d in S]) * w, rcond=None)[0]
    return out


def z2(d, c):
    b = c.get(d[4]); return None if b is None else ((b[0] + b[1] * d[3] / (1 + d[3]) - d[5]) / d[6]) ** 2


for name, lin in (("constant", 0), ("linear in S fraction", 1)):
    c = fit(D, lin); sw = sum(d[2] * z2(d, c) for d in D); un = sum(z2(d, c) for d in D)
    print("\n%s: %d parameters, source-weighted %.1f, unweighted %.1f" % (name, sum(1 + (abs(v[1]) > 0) for v in c.values()), sw, un))
    print("  by ratio (weighted):", {k: round(sum(d[2] * z2(d, c) for d in D if d[4] == k), 1) for k in ("b5", "bb", "b1", "c55", "c4o5", "dc")})
    for lab, key in (("leave one sample out", lambda d: d[0]), ("leave one source out", lambda d: group(d[0]))):
        t = 0; miss = 0
        for g in sorted({key(d) for d in D}):
            cc = fit([d for d in D if key(d) != g], lin)
            for d in D:
                if key(d) == g:
                    v = z2(d, cc)
                    if v is None: miss += 1
                    else: t += v
        print("  %s: unweighted %.1f (%d terms not predictable)" % (lab, t, miss))
L = open(os.path.join(H, os.pardir, "results", "calibration_ref_v13a_nucdn_sw.log")).read()
W = {}
for l in L.split("\n"):
    m = re.match(r"(\S+)\s+([\d.]+)\s+([\d.]+)\s+((?:b5|bb|b1|c55|c4o5|dc):.*)", l)
    if m and m.group(1) not in W: W[m.group(1)] = {k: float(v) for k, v in re.findall(r"(\w+):([-+\d.]+)", m.group(4))}
print("\ngenerator, adopted, by ratio (weighted):", {k: round(sum(d[2] * W[d[0]][k] ** 2 for d in D if d[4] == k), 1) for k in ("b5", "bb", "b1", "c55", "c4o5", "dc")})
