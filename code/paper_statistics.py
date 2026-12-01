#!/usr/bin/env python
"""Statistics the manuscript quotes, read from the fit logs (no simulation).

    python code/paper_statistics.py > results/paper_statistics_v13a.log
"""
import glob, json, os, re, statistics as st
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "results")


def table(name):
    out = {}
    for l in open(os.path.join(R, name)):
        m = re.match(r"(\S+)\s+([\d.]+)\s+([\d.]+)\s+((?:b5|bb|b1|c55|c4o5|dc):.*)", l)
        if m and m.group(1) not in out:
            out[m.group(1)] = (float(m.group(2)), float(m.group(3)),
                               {k: float(v) for k, v in re.findall(r"(\w+):([-+\d.]+)", m.group(4))})
    return out


A = table("calibration_ref_v13a_nucdn_sw.log")
T = table("calibration_ref_v13c_twostage.log")
K = table("calibration_kmc_ref_v13a_savg_sw.log")
for n, d in (("one stage", A), ("two stages", T), ("Lignin-KMC", K)):
    per = sorted(c / len(z) for _, c, z in d.values())
    print("\n== %s: %d samples, %d terms, unweighted chi2 %.1f; per term median %.2f range %.2f-%.2f"
          % (n, len(d), sum(len(z) for *_, z in d.values()), sum(c for _, c, _ in d.values()),
             st.median(per), per[0], per[-1]))
    for k in ("b5", "bb", "b1", "c55", "c4o5", "dc"):
        z = [v[2][k] for v in d.values() if k in v[2]]
        print("   %-5s n=%2d sum z2 %7.1f  mean z %+.2f  min %+.2f max %+.2f  |z|>2: %d"
              % (k, len(z), sum(x * x for x in z), st.mean(z), min(z), max(z), sum(abs(x) > 2 for x in z)))
    hz = [v[2]["bb"] for s, v in d.items() if s.startswith("happs")]
    print("   happs bb: n=%d, %d below -2, range of those %s" % (len(hz), sum(x < -2 for x in hz),
          (min(x for x in hz), max([x for x in hz if x < -2], default=None))))
    for s in ("anchor_softwood", "capanema2005_egrandis"):
        print("   ", s, d[s])
print("\n== one stage against two stages (unweighted chi2)")
G = (("S/G = 0", lambda s, v: v[0] == 0), ("0 < S/G < 1.5", lambda s, v: 0 < v[0] < 1.5),
     ("1.5 <= S/G <= 2.5", lambda s, v: 1.5 <= v[0] <= 2.5), ("S/G > 2.5", lambda s, v: v[0] > 2.5),
     ("softwood anchor", lambda s, v: s == "anchor_softwood"), ("E. grandis", lambda s, v: s.startswith("capanema")),
     ("Happs", lambda s, v: s.startswith("happs")), ("Balakshin", lambda s, v: s.startswith("balakshin")),
     ("all", lambda s, v: True))
for n, f in G:
    ids = [s for s in A if f(s, A[s])]
    print("   %-20s n=%2d  two %7.1f  one %7.1f  two better in %d" % (n, len(ids),
          sum(T[s][1] for s in ids), sum(A[s][1] for s in ids), sum(T[s][1] < A[s][1] for s in ids)))
base = json.load(open(os.path.join(R, "fitted_params_ref_v13a_nucdn_sw.json")))
keys = ["k_b5", "k_b1", "k_bb", "k_55", "k_4o5", "k_bo4_nuc", "k_nuc"]
mv, same = [], 0
for f in glob.glob(os.path.join(R, "fitted_params_ref_v13a_nucdn_loo_sw-*.json")):
    p = json.load(open(f)); m = max(abs(p[k] / base[k] - 1) for k in keys); mv.append(m); same += m == 0
ev = [int(re.search(r"\((\d+) evals\)", open(f).read()).group(1))
      for f in glob.glob(os.path.join(R, "calibration_ref_v13a_nucdn_loo_sw-*.log"))]
print("\n== LOO folds %d: largest change median %.0f%% max %.0f%%; unchanged %d; evals %d-%d"
      % (len(mv), 100 * st.median(mv), 100 * max(mv), same, min(ev), max(ev)))
for pat in ("loo", "loso"):
    rng = {k: [] for k in keys}
    for f in glob.glob(os.path.join(R, "fitted_params_ref_v13a_nucdn_%s_sw-*.json" % pat)):
        p = json.load(open(f)); [rng[k].append(p[k]) for k in keys]
    print("   %s spread:" % pat, {k: "%.3g-%.3g" % (min(v), max(v)) for k, v in rng.items()})
for t in ("s0", "bbup", "nucdn"):
    p = json.load(open(os.path.join(R, "fitted_params_ref_v13a_%s_sw.json" % t)))
    print("   start", t, {k: round(p[k], 3) for k in keys})
