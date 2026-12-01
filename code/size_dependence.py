#!/usr/bin/env python
"""Linkages against simulation size, with the chain-start rate fixed or scaled with size, in both constructions.

    python code/size_dependence.py > results/size_dependence.log
"""
import json, os, sys
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import mini_forward_generator as m
K = ("bo4", "b5", "bb", "b1", "55", "4o5")
L = lambda f: {k: v for k, v in json.load(open(os.path.join(H, os.pardir, "results", f))).items() if k[0] != "_"}
one, two = L("adopted_params.json"), L("fitted_params_ref_v13c_twostage.json")
V = (("one stage, chain-start rate scaled with size (adopted)", one, None), ("one stage, rate not scaled", one, "nuc_ref_size"),
     ("two stages, n_nuclei fixed", two, None), ("two stages, n_nuclei x N/120", two, "n_nuclei"))
for name, base, key in V:
    print("\n" + name)
    for sg in (0, 1, 3):
        for n in (20, 40, 80, 120, 240):
            p = dict(base)
            if key: p[key] = n if key == "nuc_ref_size" else max(1, base[key] * n / 120)
            c = dict.fromkeys(K, 0)
            for r in range(150):
                g = m.MiniForwardKMC(sg, n_target=n, params=p, seed=61000 + r + 100 * sg); g.run()
                for k in K: c[k] += g.bonds[k]
            t = sum(c.values()); print("  S/G %d DP %3d" % (sg, n), " ".join("%s %.1f" % (k, 100 * c[k] / t) for k in K))
