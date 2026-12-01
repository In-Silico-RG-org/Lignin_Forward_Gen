#!/usr/bin/env python
"""Mean chains per run at the ADOPTED continuous-nucleation constants.

Two different quantities the manuscript needs (Limits of the model, site 10 of the
2026-11-30 inversion):
  * chain-birth events  = n_nucleation_events, i.e. how many monomer-monomer couplings
    fired in the run. Under continuous nucleation this replaces the old fixed n_nuclei.
  * fragments at the end = n_frags, after 5-5 / 4-O-5 have welded chains together.

    python code/measure_chains_per_run.py --params results/fitted_params_ref_v13a_nucdn_sw.json
"""
import argparse, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mini_forward_generator as mfg
import reference_set as rs

N = 120
SEED_BASES = [7000, 17000, 27000, 37000]
FIXED = {"nucleation_on": 0.0, "pool_target": 1.0,
         "n_nuclei": mfg.DEFAULT_PARAMS["n_nuclei"]}   # inert without the burst


def sweep(rows, params, reps, grid):
    """k_nuc sweep: does raising resinol necessarily raise the chain count? k_nuc sets both,
    so the two should move together -- the replacement for the deleted beta-beta ceiling as a
    limit of the construction. Other six constants held at the adopted values."""
    print("\n%8s %9s %9s %9s %9s" % ("k_nuc", "bb/100bd", "births", "frags", "b5/100bd"))
    out = []
    for kn in grid:
        p = dict(params); p["k_nuc"] = float(kn)
        bb = b5 = 0.0; br = fr = 0.0; n = 0
        for row in rows:
            for b, f, _m, frac in runs_for(row, p, reps, SEED_BASES, want_frac=True):
                bb += 100.0 * frac.get("bb", 0.0); b5 += 100.0 * frac.get("b5", 0.0)
                br += b; fr += f; n += 1
        print("%8.2f %9.2f %9.2f %9.2f %9.2f" % (kn, bb/n, br/n, fr/n, b5/n))
        out.append((kn, bb/n, br/n, fr/n, b5/n))
    return out


def runs_for(row, params, reps, seed_bases, want_frac=False):
    inp = rs.sim_inputs(row)
    p = dict(params); p.update(FIXED); p["pct_h"] = inp["pct_h"]
    off = int(round(100 * inp["sg"])) + int(round(1000 * inp["pct_h"]))
    out = []
    for sb in seed_bases:
        for r in range(reps):
            g = mfg.MiniForwardKMC(inp["sg"], n_target=N, params=p, seed=sb + r + off)
            g.run()
            inv = g.summary()
            rec = (inv["n_nucleation_events"], inv["n_frags"], inv["max_frag"],
                   inv["n_chain_welds"], inv["n_monomer_condensed"], inv["n_bonds"])
            out.append(rec + (inv["frac"],) if want_frac else rec)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--params", default="results/fitted_params_ref_v13a_nucdn_sw.json")
    ap.add_argument("--reps", type=int, default=8)
    ap.add_argument("--only", nargs="*", default=[])
    ap.add_argument("--sweep-knuc", nargs="*", type=float, default=None,
                    help="k_nuc grid; sweeps instead of the per-sample table")
    a = ap.parse_args()
    params = {k: v for k, v in json.load(open(a.params)).items() if not k.startswith("_")}
    rows = rs.load_reference_set()
    if a.only:
        rows = [r for r in rows if r["sample_id"].startswith(tuple(a.only))]
    print("params: %s" % a.params)
    if a.sweep_knuc is not None:
        grid = a.sweep_knuc or [0.5, 1.0, 2.0, 4.0, 5.588, 8.0, 16.0, 30.0]
        print("adopted k_nuc = %.4f; %d samples x %d bases x %d reps per grid point"
              % (params["k_nuc"], len(rows), len(SEED_BASES), a.reps))
        sweep(rows, params, a.reps, grid)
        return
    print("%-32s %5s %8s %8s %8s %8s %8s" %
          ("sample", "S/G", "births", "frags", "maxfrag", "welds", "monC5"))
    allb, allf, bysg = [], [], []
    allw, allmc, allnb = [], [], []
    for row in rows:
        v = runs_for(row, params, a.reps, SEED_BASES)
        b = np.array([x[0] for x in v], float); f = np.array([x[1] for x in v], float)
        m = np.array([x[2] for x in v], float)
        w = np.array([x[3] for x in v], float); mc = np.array([x[4] for x in v], float)
        nb = np.array([x[5] for x in v], float)
        allb += list(b); allf += list(f); allw += list(w); allmc += list(mc); allnb += list(nb)
        bysg.append((rs.sim_inputs(row)["sg"], b.mean(), f.mean(), w.mean(), nb.mean()))
        print("%-32s %5.2f %8.2f %8.2f %8.1f %8.2f %8.2f" % (row["sample_id"], rs.sim_inputs(row)["sg"],
                                                 b.mean(), f.mean(), m.mean(), w.mean(), mc.mean()))
    allb = np.array(allb); allf = np.array(allf)
    print("\nover %d runs (%d samples x %d bases x %d reps):" %
          (len(allb), len(rows), len(SEED_BASES), a.reps))
    print("  chain-birth events per run : mean %.2f  sd %.2f  range %d-%d" %
          (allb.mean(), allb.std(), allb.min(), allb.max()))
    print("  fragments at end of run    : mean %.2f  sd %.2f  range %d-%d" %
          (allf.mean(), allf.std(), allf.min(), allf.max()))
    allw = np.array(allw); allmc = np.array(allmc); allnb = np.array(allnb)
    print("  chain-chain welds per run  : mean %.2f  sd %.2f  range %d-%d  (%.2f of %.0f bonds)" %
          (allw.mean(), allw.std(), allw.min(), allw.max(), allw.mean(), allnb.mean()))
    print("  5-5/4-O-5 on a free monomer: mean %.2f  (so %.0f%% of condensed bonds join two chains)" %
          (allmc.mean(), 100 * allw.mean() / (allw.mean() + allmc.mean())))
    lo = [x for x in bysg if x[0] <= 0.5]; hi = [x for x in bysg if x[0] >= 2.5]
    for lab, grp in (("S/G <= 0.5", lo), ("S/G >= 2.5", hi)):
        if grp:
            print("  %-11s (%2d samples): births %.2f, fragments %.2f, welds %.2f of %.0f bonds" %
                  (lab, len(grp), np.mean([g[1] for g in grp]), np.mean([g[2] for g in grp]),
                   np.mean([g[3] for g in grp]), np.mean([g[4] for g in grp])))


if __name__ == "__main__":
    main()
