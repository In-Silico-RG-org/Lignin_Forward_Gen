#!/usr/bin/env python
"""Score Lignin-KMC without any fit: every multiplier 1, addition rate 1 per second (its own
DEF_ADD_RATE), 298.15 K, two initial monomers, rates from its DFT barriers. Same samples,
objective, run size and final evaluation (30 replicates at each of four seed bases) as the fits.

    python code/score_kmc_unfitted.py --procs 24
"""
import argparse
import os
import sys
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import calibrate_kmc_ref as ck
import reference_set as rs
from ligninkmc.create_lignin import DEF_ADD_RATE, DEF_INI_MONOS, DEF_TEMP
from ligninkmc.kmc_common import DEF_RXN_RATES

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=24)
    args = ap.parse_args()
    ck.SEED_BASES[:] = [7000, 17000, 27000, 37000]
    out = []

    def log(s):
        out.append(s)
        print(s)
        sys.stdout.flush()

    d = [abs(ck.BASE_RATES[r][s][z] / v - 1.0) for r, ss in DEF_RXN_RATES.items()
         for s, zz in ss.items() for z, v in zz.items()
         if r in ck.BASE_RATES and s in ck.BASE_RATES[r] and z in ck.BASE_RATES[r][s]]
    log("package defaults: add rate %g, initial monomers %d, %.2f K; wrapper: %g, %d, %.2f K"
        % (DEF_ADD_RATE, DEF_INI_MONOS, DEF_TEMP, ck.X0["add_rate"], ck.INI_MONOS, ck.TEMP))
    log("largest relative difference between the package rate table and the rates used: %.2e (%d rates)"
        % (max(d), len(d)))
    rows = rs.load_reference_set()
    w = ck.source_weights(rows, True)
    pool = Pool(args.procs)
    for reps in (8, 30):
        obs = ck.evaluate(dict(ck.X0), rows, reps, pool)
        chi2, per = ck.total_chi2(obs, rows, w)
        log("unfitted Lignin-KMC: source-weighted chi2 %.3f at %d reps x 4 bases, %d samples, %d terms"
            % (chi2, reps, len(rows), sum(len(t) for _, t, _ in per.values())))
    for row in rows:
        c, terms, _ = per[row["sample_id"]]
        log("%-34s %5.2f %7.2f  %s" % (row["sample_id"], row["sg_ratio"], c,
                                       " ".join("%s:%+.2f" % kv for kv in terms.items())))
    for row in rows:
        o = obs[row["sample_id"]]
        log("%-34s %5.2f " % (row["sample_id"], row["sg_ratio"])
            + " ".join("%s %.1f" % (k, o[k]) for k in ("bo4", "b5", "bb", "b1", "c55", "c4o5")))
    open(os.path.join(ck.OUT, "score_kmc_unfitted.log"), "w").write("\n".join(out) + "\n")
