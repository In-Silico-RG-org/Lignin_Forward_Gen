#!/usr/bin/env python
"""R2 of each ratio to beta-O-4: least-squares line in S fraction, the weighted line of baseline_regression.py, the generator
and Lignin-KMC (30 replicates, from the fit logs). Weights: 1/(samples of the article)/sigma^2, as in the objective.

    python code/r2_by_ratio.py > results/r2_by_ratio.log
"""
import contextlib, io, os, re, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
with contextlib.redirect_stdout(io.StringIO()):
    import baseline_regression as B


def load(f):
    W = {}
    for l in open(os.path.join(H, os.pardir, "results", f)):
        m = re.match(r"(\S+)\s+([\d.]+)\s+([\d.]+)\s+((?:b5|bb|b1|c55|c4o5|dc):.*)", l)
        if m and m.group(1) not in W: W[m.group(1)] = {k: float(v) for k, v in re.findall(r"(\w+):([-+\d.]+)", m.group(4))}
    return W


K = load("calibration_kmc_ref_v13a_savg_sw.log"); c = B.fit(B.D, 1)
r2 = lambda y, f, w: 1 - np.sum(w * (y - f) ** 2) / np.sum(w * (y - np.average(y, weights=w)) ** 2)
print("ratio  n | OLS line | weighted R2: line, generator, Lignin-KMC")
for k in ("b5", "bb", "b1", "dc"):
    S = [d for d in B.D if d[4] == k]; x, y, s = (np.array(v) for v in zip(*[(d[3] / (1 + d[3]), d[5], d[6]) for d in S]))
    w = np.array([d[2] for d in S]) / s ** 2; p = np.polyval(np.polyfit(x, y, 1), x)
    z = lambda W: y + s * np.array([W[d[0]][k] for d in S])
    print("%-4s %3d | %5.2f | %5.2f %5.2f %5.2f" % (k, len(S), r2(y, p, np.ones(len(y))), r2(y, c[k][0] + c[k][1] * x, w), r2(y, z(B.W), w), r2(y, z(K), w)))
S = [d for d in B.D if d[4] == "bb" and d[3] > 0]; h = [d[5] for d in S if d[0].startswith("happs")]; q = [d[5] for d in S if not d[0].startswith("happs")]
print("beta-beta/beta-O-4, S/G > 0, median: Happs %.3f (n=%d), other sources %.3f (n=%d)" % (np.median(h), len(h), np.median(q), len(q)))
