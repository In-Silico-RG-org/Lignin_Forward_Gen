"""Where the adopted chi2 (184.3) comes from (AC 2026-12-03).

Reads the per-sample table of the adopted fit, results/calibration_ref_v13a_nucdn_sw.log
(sample, S/G, unweighted chi2, z per ratio), applies the source weighting of the objective
(w_s = 1 / samples from the same paper) and groups papers into the thirteen sources of
leave-one-source-out. No simulation is run.

  One pair of vertical stacked bars per source (AC 2026-12-03): left our generator, right
  Lignin-KMC fitted by us (results/calibration_kmc_ref_v14i_s1_sw.log, 276.8, hatched);
  each bar split by ratio (weighted sum of z^2); the bars of each model add up to its total.

    ~/miniconda3/bin/python code/chi2_decomposition.py
"""
import os
import re
import sys
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import reference_set as R   # noqa: E402

LOG = os.path.join(REPO, "results", "calibration_ref_v13a_nucdn_sw.log")
LOG_KMC = os.path.join(REPO, "results", "calibration_kmc_ref_v14i_s1_sw.log")
OUT = os.path.join(REPO, "manuscript", "figures", "fig_chi2_breakdown.png")
KEYS = ["b5", "bb", "b1", "c55", "c4o5", "dc"]
LAB = {"b5": "β-5", "bb": "β-β", "b1": "β-1", "c55": "5-5", "c4o5": "4-O-5", "dc": "condensation"}
COL = {"b5": "#e03c31", "bb": "#9b59b6", "b1": "#f06eaa", "c55": "#ff8c00", "c4o5": "#8b5a2b", "dc": "#7f8c8d"}


def source_of(paper):
    p = paper.lower()
    if p.startswith("anchor"):
        return "softwood anchor"
    first = re.split(r"[ &]", p)[0]
    return {"wang": "Wang & Deuss"}.get(first, first.capitalize())


def breakdown(log, rows):
    txt = open(log).read().splitlines()
    i0 = [k for k, l in enumerate(txt) if l.startswith("sample") and "z per ratio" in l][0]
    total = [l for l in txt if l.startswith("chi2 at 30 reps")][0]
    samples = []
    for l in txt[i0 + 1:]:
        if not l.strip() or l.startswith("sample"):
            break
        parts = l.split()
        z = {k: float(v) for k, v in (p.split(":") for p in parts[3:])}
        samples.append((parts[0], float(parts[2]), z))
    npaper = defaultdict(int)
    for sid, _, _ in samples:
        npaper[rows[sid]["source"]] += 1
    by_src = defaultdict(lambda: defaultdict(float))
    nsrc = defaultdict(int)
    tot = 0.0
    for sid, chi2, z in samples:
        w = 1.0 / npaper[rows[sid]["source"]]
        src = source_of(rows[sid]["source"])
        nsrc[src] += 1
        for k, v in z.items():
            by_src[src][k] += w * v * v
        tot += w * chi2
    print(os.path.basename(log), "|", total, "| recomputed:", round(tot, 2))
    for s in sorted(by_src, key=lambda s: -sum(by_src[s].values())):
        print("  %-16s %6.1f  " % (s, sum(by_src[s].values())) +
              " ".join("%s %.1f" % (k, by_src[s][k]) for k in KEYS if by_src[s][k]))
    print("  by ratio:", {k: round(sum(by_src[s][k] for s in by_src), 1) for k in KEYS})
    return by_src, nsrc, tot


def panel(ax, by_src, nsrc, tot, srcs, title, xmax, legend):
    left = np.zeros(len(srcs))
    for k in KEYS:
        vals = np.array([by_src[s][k] for s in srcs])
        ax.barh(range(len(srcs)), vals, left=left, color=COL[k], label=LAB[k], edgecolor="white", lw=0.5)
        left += vals
    for y, s in enumerate(srcs):
        ax.text(left[y] + 0.8, y, "%.1f  (%d)" % (left[y], nsrc[s]), va="center", fontsize=12)
    ax.set_yticks(range(len(srcs)))
    ax.set_yticklabels(srcs, fontsize=13)
    ax.set_xlabel("contribution to the source-weighted χ²", fontsize=13)
    ax.set_title(title % tot, fontsize=14, loc="left")
    ax.set_xlim(0, xmax)
    ax.tick_params(axis="x", labelsize=12)
    if legend:
        ax.legend(fontsize=12, loc="lower right", frameon=False)
        ax.text(0.99, 0.30, "(n) = samples", transform=ax.transAxes, ha="right", fontsize=11, color="#555")


def main():
    rows = {r["sample_id"]: r for r in R.load_reference_set()}
    ours = breakdown(LOG, rows)
    kmc = breakdown(LOG_KMC, rows)
    srcs = sorted(ours[0], key=lambda s: -sum(ours[0][s].values()))      # order by our generator
    x = np.arange(len(srcs))
    wd = 0.38
    fig, ax = plt.subplots(figsize=(16, 7.5))
    for model, dx, hatch in ((ours, -wd / 2 - 0.01, None), (kmc, wd / 2 + 0.01, "//")):
        by_src = model[0]
        bottom = np.zeros(len(srcs))
        for k in KEYS:
            vals = np.array([by_src[s][k] for s in srcs])
            ax.bar(x + dx, vals, wd, bottom=bottom, color=COL[k], edgecolor="white" if not hatch else "black",
                   lw=0.4, hatch=hatch, label=LAB[k] if hatch is None else None)
            bottom += vals
        for xi, b in zip(x, bottom):
            ax.text(xi + dx, b + 0.8, "%.1f" % b, ha="center", va="bottom", fontsize=10.5)
    ax.set_xticks(x)
    ax.set_xticklabels(["%s\n(%d)" % (s.replace("softwood anchor", "softwood\nanchor"), ours[1][s]) for s in srcs],
                       fontsize=11.5)
    ax.set_ylabel("contribution to the source-weighted χ²", fontsize=13)
    ax.tick_params(axis="y", labelsize=12)
    ax.set_xlim(-0.6, len(srcs) - 0.4)
    ax.set_ylim(0, 1.12 * max(sum(d[s].values()) for d in (ours[0], kmc[0]) for s in srcs))
    h1, l1 = ax.get_legend_handles_labels()
    import matplotlib.patches as mp
    h2 = [mp.Patch(facecolor="white", edgecolor="black", label="our generator, χ² = %.1f (left, solid)" % ours[2]),
          mp.Patch(facecolor="white", edgecolor="black", hatch="//", label="Lignin-KMC fitted by us, χ² = %.1f (right, hatched)" % kmc[2])]
    lg = ax.legend(handles=h2, fontsize=12, loc="upper right", frameon=False)
    ax.add_artist(lg)
    ax.legend(h1, l1, fontsize=12, loc="center right", frameon=False, title="ratio to β-O-4", title_fontsize=12)
    ax.text(0.99, 0.30, "(n) = samples per source", transform=ax.transAxes, ha="right", fontsize=11, color="#555")
    fig.tight_layout()
    fig.savefig(OUT, dpi=200)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
