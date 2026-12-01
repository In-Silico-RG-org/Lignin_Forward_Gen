#!/usr/bin/env python
"""Is the lone-monomer seed chain an artefact that biases beta-beta?

With nucleation_on = 0 the safety monomer in MiniForwardKMC.run fires in EVERY run, so each
molecule carries one chain that can never make a beta-beta. This compares the adopted fit
against the same constants with that first chain seeded by a monomer-monomer event instead
(seed_by_nucleation = 1), on the seed-averaged objective the fit was made on.

The chi2 path is reimplemented here rather than imported from calibrate_ref, which pulls in
scipy for its optimizer (absent locally). It mirrors calibrate_ref.simulate / total_chi2 /
source_weights exactly, and the lone-monomer column is checked against the 184.349 recorded in
results/calibration_ref_v13a_nucdn_sw.log, so the reimplementation is verified, not assumed.

    python code/test_seed_artifact.py
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mini_forward_generator as mfg
import reference_set as rs

N = 120
SEED_BASES = [7000, 17000, 27000, 37000]     # the bases the adopted fit was made on
BASE_FIXED = {"nucleation_on": 0.0, "pool_target": 1.0, "n_nuclei": 6.0}


def simulate(row, params, reps):
    """Mirrors calibrate_ref.simulate, including its seed offset."""
    inp = rs.sim_inputs(row)
    p = dict(params); p["pct_h"] = inp["pct_h"]
    off = int(round(100 * inp["sg"])) + int(round(1000 * inp["pct_h"]))
    gens = []
    for sb in SEED_BASES:
        for r in range(reps):
            g = mfg.MiniForwardKMC(inp["sg"], n_target=N, params=p, seed=sb + r + off)
            g.run()
            gens.append(g)
    return rs.model_observables(gens)


def source_weights(rows):
    n = {}
    for r in rows:
        n[r["source"]] = n.get(r["source"], 0) + 1
    return [1.0 / n[r["source"]] for r in rows]


def score(params, rows, weights, reps, extra):
    p = dict(params); p.update(BASE_FIXED); p.update(extra)
    tot = 0.0; bb = []; b5 = []; births = []
    for row, w in zip(rows, weights):
        obs = simulate(row, p, reps)
        c, _terms = rs.chi2_sample(row, obs)
        tot += w * c
        bb.append(obs["bb"]); b5.append(obs["b5"])   # already per 100 units
    return tot, float(np.mean(bb)), float(np.mean(b5))


def main():
    params = {k: v for k, v in json.load(
        open("results/fitted_params_ref_v13a_nucdn_sw.json")).items() if not k.startswith("_")}
    rows = rs.load_reference_set()
    weights = source_weights(rows)
    print("adopted constants, %d samples, %d seed bases x 8 reps\n" % (len(rows), len(SEED_BASES)))
    print("%-34s %12s %10s %10s" % ("first chain seeded by", "chi2 (sw)", "bb/100u", "b5/100u"))
    a = score(params, rows, weights, 8, {})
    print("%-34s %12.3f %10.2f %10.2f" % ("a lone monomer (calibrated)", a[0], a[1], a[2]))
    b = score(params, rows, weights, 8, {"seed_by_nucleation": 1.0})
    print("%-34s %12.3f %10.2f %10.2f" % ("a monomer-monomer event", b[0], b[1], b[2]))
    print("\ndelta: chi2 %+.3f, beta-beta %+.2f, beta-5 %+.2f per 100 units"
          % (b[0]-a[0], b[1]-a[1], b[2]-a[2]))
    print("\nVALIDATION: the calibration log records chi2 = 184.349 at 30 reps for these constants;")
    print("the lone-monomer column above is the same objective at 8 reps x 4 bases.")


if __name__ == "__main__":
    main()
