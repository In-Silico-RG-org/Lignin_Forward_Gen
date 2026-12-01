#!/usr/bin/env python
"""Score an existing parameter set on the seed-averaged objective, without refitting.

Table 2 has to put every row in one column, but some fits were made at the single base 7000
(the two-stage v11g) and others over four bases (everything from v13a on). This re-scores any
fitted_params json at the four fitting bases with --eval-reps replicates, which is exactly the
"chi2 at 30 reps" line calibrate_ref.py prints, so the numbers are directly comparable.

    python code/score_at_bases.py results/fitted_params_ref_v11g_sw.json --two-stage
    python code/score_at_bases.py results/fitted_params_ref_v13a_nucdn_sw.json   # must give 184.349
"""
import argparse, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mini_forward_generator as mfg
import reference_set as rs

N = 120
BASES = [7000, 17000, 27000, 37000]
CNUC_FIXED = {"nucleation_on": 0.0, "pool_target": 1.0, "n_nuclei": 6.0}


def simulate(row, params, reps):
    inp = rs.sim_inputs(row)
    p = dict(params); p["pct_h"] = inp["pct_h"]
    off = int(round(100 * inp["sg"])) + int(round(1000 * inp["pct_h"]))
    gens = []
    for sb in BASES:
        for r in range(reps):
            g = mfg.MiniForwardKMC(inp["sg"], n_target=N, params=p, seed=sb + r + off)
            g.run()
            gens.append(g)
    return rs.model_observables(gens)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("params")
    ap.add_argument("--eval-reps", type=int, default=30)
    ap.add_argument("--two-stage", action="store_true",
                    help="the params are a two-stage fit (up-front burst, n_nuclei free): do not "
                         "force nucleation_on = 0")
    a = ap.parse_args()
    p = {k: v for k, v in json.load(open(a.params)).items() if not k.startswith("_")}
    if not a.two_stage:
        p.update(CNUC_FIXED)
    rows = rs.load_reference_set()
    n = {}
    for r in rows:
        n[r["source"]] = n.get(r["source"], 0) + 1
    tot = 0.0; terms = 0
    for row in rows:
        obs = simulate(row, p, a.eval_reps)
        c, t = rs.chi2_sample(row, obs)
        tot += c / n[row["source"]]; terms += len(t)
    print("%s  %s" % (os.path.basename(a.params),
                      "two-stage" if a.two_stage else "continuous nucleation"))
    print("chi2 at %d reps over %d bases: %.3f  over %d samples, %d terms"
          % (a.eval_reps, len(BASES), tot, len(rows), terms))


if __name__ == "__main__":
    main()
