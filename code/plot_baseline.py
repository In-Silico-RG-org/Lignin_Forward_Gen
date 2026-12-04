#!/usr/bin/env python
"""Measured NMR ratios of the 58 lignins against S fraction, with the weighted straight line (baseline_regression.py). No generator."""
import contextlib, io, os, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
with contextlib.redirect_stdout(io.StringIO()):
    import baseline_regression as B
c = B.fit(B.D, 1)
P = [("b5", "β-5"), ("bb", "β-β"), ("b1", "β-1"), ("dc", "degree of condensation"), ("c55", "5-5"), ("c4o5", "4-O-5")]
fig, A = plt.subplots(2, 3, figsize=(10.5, 6.2))
for ax, (k, n) in zip(A.flat, P):
    S = [d for d in B.D if d[4] == k]
    x = np.array([d[3] / (1 + d[3]) for d in S]); y = np.array([d[5] for d in S]); e = np.array([d[6] for d in S]); h = np.array([d[0].startswith("happs") for d in S])
    for m, col, l in ((~h, "#1F4FE0", "other 12 sources"), (h, "#E08A1E", "Happs 2021")):
        if m.any(): ax.errorbar(x[m], y[m], yerr=e[m], fmt="o", ms=4, lw=.7, color=col, label=l, alpha=.85)
    t = np.linspace(0, 1, 50); ax.plot(t, c[k][0] + c[k][1] * t, color="k", lw=1.8, label="straight line" if c[k][1] else "constant (2 lignins)")
    ax.set_title("%s / β-O-4   (%d lignins)" % (n, len(S)), fontsize=10); ax.set_xlabel("S fraction = S/(S+G)"); ax.set_xlim(-.03, 1.03); ax.set_ylim(bottom=0); ax.grid(color="#eee"); ax.legend(fontsize=7, frameon=False)
fig.tight_layout(); o = os.path.join(H, os.pardir, "results", "figures", "baseline_line.png"); fig.savefig(o, dpi=130); print(os.path.abspath(o))
