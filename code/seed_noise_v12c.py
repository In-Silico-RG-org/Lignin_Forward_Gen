#!/usr/bin/env python
"""
seed_noise_v12c.py -- is the multi-start spread in the continuous-nucleation fit
real, or is it the Monte-Carlo noise of the objective?

The eight v12c starts land between chi2 173.8 (nucdn) and 197.4 (nucup), all
evaluated at the SINGLE fitting seed base (calibrate_full.SEED_BASE) with
--eval-reps 30. A fit located at one seed base is partly tuned to that base's
noise realisation, so the ranking among close fits is not trustworthy as printed.

This script re-evaluates each candidate parameter set at several DECORRELATED seed
bases that no fit ever saw, with the same source-weighted objective and the same
reps, and reports mean +- sd across bases. Two readings come out of it:
  - the spread of one parameter set across seed bases = the noise of the objective;
  - the spread of the sets' held-out means = the real difference between the fits.
Nothing is adopted here; it prints the comparison.

  conda run -n lignin python code/seed_noise_v12c.py [--reps 30] [--procs N]
Output: results/seed_noise_v12c.log (and .csv)
"""
import argparse
import glob
import json
import multiprocessing as mp
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mini_forward_generator as mfg          # noqa: E402
import reference_set as rs                    # noqa: E402
import calibrate_ref as cr                    # noqa: E402

OUT = os.path.join(HERE, os.pardir, "results")

# Bases held out of every fit so far (fits used calibrate_full.SEED_BASE).
HELDOUT_BASES = [101000, 202000, 303000, 404000, 505000]

_SB = None


def construction(params, pool_target=None):
    """Which construction a parameter file belongs to, and what it holds fixed.

    Read off the free constants themselves, so no candidate can be scored under the
    wrong generator path: k_nuc -> continuous nucleation (no burst, standing pool 1,
    n_nuclei inert); n_nuclei -> the calibrated two-stage model (burst on); neither
    -> the pool variant, which needs its hand-set integer pool.
    """
    if "k_nuc" in params:
        return "cnuc", {"nucleation_on": 0.0, "pool_target": 1.0,
                        "n_nuclei": mfg.DEFAULT_PARAMS["n_nuclei"]}
    if "n_nuclei" in params:
        return "two-stage", {"nucleation_on": 1.0}
    # The pool variant's integer pool is hand-set, not fitted, so it is NOT in the
    # parameter file; it must be supplied with --pool-target or the candidate is scored
    # at the generator default of 1 and the result is meaningless (seen 2026-11-29: 562
    # instead of ~195 for the pool = 2 fit).
    if pool_target is None:
        raise SystemExit("pool-variant candidate needs --pool-target N (it is hand-set, "
                         "not stored in the fitted_params file)")
    return "pool(%g)" % pool_target, {"nucleation_on": 0.0, "pool_target": float(pool_target),
                                      "n_nuclei": mfg.DEFAULT_PARAMS["n_nuclei"],
                                      "k_bo4_nuc": mfg.DEFAULT_PARAMS["k_bo4_nuc"]}


def _init(sb, fixed):
    global _SB
    _SB = sb
    cr.FIXED.clear()
    cr.FIXED.update(fixed)


def _job(arg):
    row, params, reps = arg
    return cr.simulate(row, params, reps, seed_base=_SB)


def eval_at(params, rows, weights, reps, seed_base, procs, fixed):
    with mp.get_context("fork").Pool(procs, initializer=_init, initargs=(seed_base, fixed)) as pool:
        obs = pool.map(_job, [(r, params, reps) for r in rows], chunksize=1)
    tot = 0.0
    for row, w, o in zip(rows, weights, obs):
        c, _ = rs.chi2_sample(row, o)
        tot += w * c
    return tot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--procs", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--bases", type=int, nargs="*", default=HELDOUT_BASES)
    ap.add_argument("--tags", nargs="*", default=None,
                    help="candidate tags; default every results/fitted_params_ref_v12c_*_sw.json")
    ap.add_argument("--also", nargs="*", default=[], metavar="FILE",
                    help="further fitted_params files to score like-for-like, e.g. the "
                         "two-stage v11g optimum or a pool-variant fit")
    ap.add_argument("--out-tag", default="v12c")
    ap.add_argument("--pool-target", type=float, default=None,
                    help="hand-set integer pool of a pool-variant candidate in --also")
    args = ap.parse_args()

    files = sorted(glob.glob(os.path.join(OUT, "fitted_params_ref_v12c_*_sw.json")))
    cands = []
    for f in files:
        tag = os.path.basename(f).replace("fitted_params_ref_v12c_", "").replace("_sw.json", "")
        if args.tags and tag not in args.tags:
            continue
        d = json.load(open(f))
        cands.append((tag, d["_chi2_eval"],
                      {k: v for k, v in d.items() if not k.startswith("_")}))

    for f in args.also:
        d = json.load(open(f))
        tag = os.path.basename(f).replace("fitted_params_ref_", "").replace("_sw.json", "")
        cands.append((tag, d.get("_chi2_eval", float("nan")),
                      {k: v for k, v in d.items() if not k.startswith("_")}))

    rows = rs.load_reference_set()
    weights = cr.source_weights(rows, True)
    lines = []

    def log(s=""):
        lines.append(s)
        print(s)
        sys.stdout.flush()

    log("Seed-noise check on the v12c continuous-nucleation candidates")
    log("samples: %d  reps per sample: %d  held-out seed bases: %s"
        % (len(rows), args.reps, args.bases))
    log("fitting base (what the printed _chi2_eval used): %d" % cr.SEED_BASE)
    log("")
    header = "%-10s %-10s %9s " % ("tag", "model", "fit_base") + " ".join("%9d" % b for b in args.bases) \
        + " %9s %7s" % ("mean", "sd")
    log(header)
    table = []
    for tag, fitchi2, params in cands:
        kind, fixed = construction(params, args.pool_target)
        vals = [eval_at(params, rows, weights, args.reps, b, args.procs, fixed) for b in args.bases]
        m, s = float(np.mean(vals)), float(np.std(vals, ddof=1))
        log("%-10s %-10s %9.2f " % (tag, kind, fitchi2) + " ".join("%9.2f" % v for v in vals)
            + " %9.2f %7.2f" % (m, s))
        table.append((tag, fitchi2, vals, m, s))
    log("")
    log("paired differences against the lowest held-out mean (same five bases):")

    log("")
    best = min(table, key=lambda t: t[3])
    log("lowest held-out mean: %s (%.2f +- %.2f)" % (best[0], best[3], best[4]))
    log("within-set sd (objective noise across seed bases): %.2f - %.2f"
        % (min(t[4] for t in table), max(t[4] for t in table)))
    log("spread of held-out means across candidates: %.2f"
        % (max(t[3] for t in table) - min(t[3] for t in table)))
    pear = np.corrcoef([t[1] for t in table], [t[3] for t in table])[0, 1] if len(table) > 2 else float("nan")
    log("correlation, fitting-base chi2 vs held-out mean: %.3f" % pear)

    ref = min(table, key=lambda t: t[3])
    for tag, fitchi2, vals, m, sd in table:
        if tag == ref[0]:
            continue
        d = np.array(vals) - np.array(ref[2])
        md, sdd = float(np.mean(d)), float(np.std(d, ddof=1))
        sem = sdd / np.sqrt(len(d))
        log("  %-10s vs %-10s  %+7.2f +- %5.2f (sem)   t = %5.2f, 4 df"
            % (tag, ref[0], md, sem, md / sem if sem else float("nan")))

    with open(os.path.join(OUT, "seed_noise_%s.log" % args.out_tag), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    with open(os.path.join(OUT, "seed_noise_%s.csv" % args.out_tag), "w") as fh:
        fh.write("tag,chi2_fit_base," + ",".join("chi2_%d" % b for b in args.bases) + ",mean,sd\n")
        for tag, fitchi2, vals, m, s in table:
            fh.write("%s,%.4f,%s,%.4f,%.4f\n" % (tag, fitchi2, ",".join("%.4f" % v for v in vals), m, s))


if __name__ == "__main__":
    main()
