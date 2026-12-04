# Lignin_Forward_Gen

A forward generator that builds complete lignin structures from the monolignols a
plant supplies, one radical coupling at a time. Its only inputs are the S/G ratio and the
H fraction; the inter-unit linkage inventory (β-O-4, β-5, β-β, β-1, 5-5, 4-O-5) is an
*output*, not a target.

Three rules of radical coupling define it: only phenolic chain ends accept an incoming
monomer, β-β forms only between two monomers (the chain start), and β-1 needs an end
that already carries a β-O-4. Seven coupling constants, calibrated on 58 native lignins
from 13 sources (161 measured ratios to β-O-4, quantitative ¹³C and HSQC NMR), give a
source-weighted χ² of 184.3, against 17,149 for Lignin-KMC used as distributed and 276.8
for Lignin-KMC refitted by us to the same data with the same number of constants. The
constants predict held-out samples, held-out sources (1.12 times the fitted error) and
ten of eleven lignins never used in the fit.

Because the structures are explicit, they can be cut at any bond: cutting every β-O-4
gives the monomers, dimers (with their ring types) and oligomers each feedstock
releases, and ranks feedstocks in the order measured by reductive fractionation.

This repository contains the generator, its calibration and validation scripts, the
comparison with Lignin-KMC, the reference data and every result log of the paper below.

## Paper

> S. D. Vargas, M. Y. Combariza, W. M. Castro and A. F. Combariza, *From monolignols to lignin structures, one radical coupling at a time: ranking feedstocks for depolymerization* (submitted to
> *ACS Sustainable Chemistry & Engineering*).

If you use this software, please cite the paper and the archived release (see
[Citation](#citation)). `CITATION.cff` carries both in machine-readable form.

## The adopted model

The generator builds one 120-unit molecule at a time in a **single stage**:
monomer-monomer coupling competes with chain growth throughout the run, at its own
fitted rate `k_nuc`. Seven constants are fitted to 58 native lignins (161 measured
ratios to β-O-4); 11 further lignins are used for validation only.

The chain-start rate scales with the simulated size, `k_nuc` × N/120, so the factor is 1
at the 120 units used in the fit. Other sizes run with the same constants, without
refitting.

[`results/adopted_params.json`](results/adopted_params.json) holds the constants
**and** the settings that define the model (`nucleation_on = 0`, `pool_target = 1`;
`n_nuclei` is then inert). Scripts that read this file need no other setting. The
same constants without the settings are in
`results/fitted_params_ref_v13a_nucdn_sw.json`; run on their own they would switch the
two-stage burst back on, unless the script sets the model itself.

## Install

Python 3.9 or later.

```bash
pip install numpy scipy matplotlib    # rdkit only for code/structure_from_run.py
```

| needs | scripts |
|---|---|
| NumPy only | `score_at_bases.py`, `score_at_sizes.py`, `size_dependence.py`, `adopted_model_statistics.py`, `measure_chains_per_run.py`, `test_seed_artifact.py` |
| standard library only | `paper_statistics.py`, `summarize_loo.py`, `summarize_loso.py`, `onestage_table.py` |
| NumPy + SciPy | `predict.py`, `score_validation.py`, `calibrate_ref.py`, `identifiability_ref.py`, `seed_noise_v12c.py` |
| NumPy + Matplotlib | `feedstock_product_map.py`, `feedstock_yield_screen.py` |
| RDKit | `structure_from_run.py` |
| `ligninkmc` 0.2.2 (Python 3.6 environment) | `calibrate_kmc_ref.py` (Lignin-KMC refit) |

## Quick start

```bash
python code/predict.py --sg 1.4 --h 0.03
```

Predicts the linkage inventory of a feedstock at the adopted constants, in about one
second, and says whether the composition lies inside the range of the 58 fitted
samples (S/G 0-38, H 0-31%).

## Reproducing the paper

Run from the repository root. Runs are seeded and deterministic. The `>` redirections
overwrite committed files with identical content; a refit under an existing `--tag`
overwrites its log and constants, so use a new tag to keep them.

### From the committed constants and logs (seconds to about 15 minutes each)

| paper result | command | output file |
|---|---|---|
| Source-weighted χ² of the adopted fit, 184.349 | `python code/score_at_bases.py results/adopted_params.json` | printed; matches `results/calibration_ref_v13a_nucdn_sw.log` |
| Source-weighted χ² of the two-stage refit, 183.99 | `python code/score_at_bases.py results/fitted_params_ref_v13c_twostage.json --two-stage` | printed; matches `results/calibration_ref_v13c_twostage.log` |
| Residuals, one against two stages, Lignin-KMC, spread of the cross-validation constants | `python code/paper_statistics.py > results/paper_statistics_v13a.log` | `results/paper_statistics_v13a.log` |
| One against two stages, table only | `python code/onestage_table.py results/calibration_ref_v13c_twostage.log results/calibration_ref_v13a_nucdn_sw.log` | printed |
| Leave one sample out, ratio 1.00 | `python code/summarize_loo.py 'results/calibration_ref_v13a_nucdn_loo_sw-*.log' results/calibration_ref_v13a_nucdn_sw.log` | printed |
| Leave one source out, ratio 1.12 | `python code/summarize_loso.py 'results/calibration_ref_v13a_nucdn_loso_sw-*.log' results/calibration_ref_v13a_nucdn_sw.log` | printed |
| The 11 validation-only lignins | `python code/score_validation.py --tag _v13a` | `results/validation_scores_v13a.json` |
| Linkages, chains, welds, dependence on size, grass features | `python code/adopted_model_statistics.py > results/adopted_model_statistics.log` | `results/adopted_model_statistics.log` |
| Linkages against simulation size, rate scaled or not, one and two stages | `python code/size_dependence.py > results/size_dependence.log` | `results/size_dependence.log` |
| χ² of the adopted constants at other sizes (uses 7 processes) | `python code/score_at_sizes.py > results/score_at_sizes.log` | `results/score_at_sizes.log` |
| Chains, fragments and welds over the 58 samples | `python code/measure_chains_per_run.py > results/chains_per_run_v13a_nucdn.log` | `results/chains_per_run_v13a_nucdn.log` |
| Sweep of `k_nuc` | `python code/measure_chains_per_run.py --reps 4 --sweep-knuc > results/knuc_sweep_v13a_nucdn.log` | `results/knuc_sweep_v13a_nucdn.log` |
| First chain seeded by a monomer-monomer event, constants fixed | `python code/test_seed_artifact.py > results/seed_artifact_v13a_nucdn.log` | `results/seed_artifact_v13a_nucdn.log` |
| Unseen seed bases, one against two stages | `python code/seed_noise_v12c.py --tags none --also results/fitted_params_ref_v13c_twostage.json results/fitted_params_ref_v13a_nucdn_sw.json --out-tag NEW` | compare with `results/seed_noise_v13c_twostage.log` |
| Unseen seed bases, the starts of the fit | `python code/seed_noise_v12c.py --tags nucdn --also results/fitted_params_ref_v13a_{nucdn,bbup,s0}_sw.json results/fitted_params_ref_v11g_sw.json --out-tag NEW` | compare with `results/seed_noise_v13a.log` |
| Identifiability | `python code/identifiability_ref.py --continuous-nuc --params results/fitted_params_ref_v13a_nucdn_sw.json --tag _v13a_nucdn_sw` | `results/identifiability_ref_v13a_nucdn_sw.{log,csv}` |
| Products of depolymerization | `python code/feedstock_product_map.py` | `results/feedstock_product_map.json`, `results/figures/feedstock_product_map.{png,pdf}` |
| Ring types of every dimer after β-O-4 cleavage (same seeds as the product map) | `python code/feedstock_dimer_rings_ordered.py` | `results/feedstock_dimer_rings_ordered.json` |
| Where the χ² of 184.3 comes from, by source and ratio | `python code/chi2_decomposition.py` | printed; the bar chart goes to `manuscript/figures/` (run `mkdir -p manuscript/figures` first) |
| R² of each ratio: straight line, generator, Lignin-KMC | `python code/r2_by_ratio.py > results/r2_by_ratio.log` | `results/r2_by_ratio.log` |
| Naive baselines (constant, straight line in S fraction), in sample and cross-validated | `python code/baseline_regression.py > results/baseline_regression.log` | `results/baseline_regression.log` |
| Mixtures of molecule lengths, constants not refitted | `python code/score_mixtures.py > results/score_mixtures.log` | `results/score_mixtures.log` |
| Grow long molecules, cut to the measured length, score | `python code/score_grow_and_cut.py > results/score_grow_and_cut.log` | `results/score_grow_and_cut.log` |
| Lignin-KMC as distributed, no fitted parameter, χ² 17,149 | `python code/score_kmc_unfitted.py > results/score_kmc_unfitted.log` (needs `ligninkmc`) | `results/score_kmc_unfitted.log` |
| Lignin-KMC with independent replicates | `python code/score_kmc_independent.py > results/score_kmc_independent.log` (needs `ligninkmc`) | `results/score_kmc_independent.log` |

### Refits (minutes on 24 cores for a fit, hours for one fold on one core)

All our refits share one objective: four seed bases, eight replicates each.

```bash
OBJ="--source-weight --seed-bases 7000 17000 27000 37000 --reps 8 --eval-reps 30"
ONE="$OBJ --continuous-nuc"                              # adopted, single stage
BEST=results/fitted_params_ref_v13a_nucdn_sw.json
```

| paper result | command | output tag |
|---|---|---|
| Adopted fit, χ² 184.3 | `python code/calibrate_ref.py --procs 24 $ONE --start results/fitted_params_ref_v12c_nucdn_sw.json --tag _v13a_nucdn_sw` | `_v13a_nucdn_sw` |
| Start at high `k_ββ` | `... $ONE --start results/fitted_params_ref_v12c_bbup_sw.json --tag _v13a_bbup_sw` | `_v13a_bbup_sw` |
| Two-stage refit, χ² 184.0 | `... $OBJ --start results/fitted_params_ref_v11g_sw.json --tag _v13c_twostage` | `_v13c_twostage` |
| End-restriction off, χ² 206.3 | `... $ONE --start $BEST --fix end_restricted=0 --tag _v13a_noendrule` | `_v13a_noendrule` |
| First chain seeded, χ² 187.2 | `... $ONE --start $BEST --fix seed_by_nucleation=1 --tag _v13a_seednuc` | `_v13a_seednuc` |
| Eighth constant α-O-4, χ² 195.5 | `... $ONE --start $BEST --with-ao4 --tag _v13a_ao4` | `_v13a_ao4` |
| Eighth constant oligomer β-β, χ² 189.2 | `... $ONE --start $BEST --with-oligobb --tag _v13a_oligobb` | `_v13a_oligobb` |
| One leave-one-sample-out fold | `python code/calibrate_ref.py $ONE --hold-out SAMPLE --start $BEST --tag _v13a_nucdn_loo_sw-SAMPLE` | `_v13a_nucdn_loo_sw-*` |
| One leave-one-source-out fold (no `--start`) | `python code/calibrate_ref.py $ONE --hold-out SAMPLE1 SAMPLE2 ... --tag _v13a_nucdn_loso_sw-SOURCE` | `_v13a_nucdn_loso_sw-*` |
| Lignin-KMC, seven parameters fitted, χ² 276.8 (best of six starts, 276.8–572.3) | `python code/calibrate_kmc_ref.py --procs 24 $OBJ --tag _v14i_s1_sw` (needs `ligninkmc`); other starts: tags `_v14i_{def,j0,j1,re,s0}_sw` | `results/*_kmc_ref_v14i_*_sw.*` |

`...` is `python code/calibrate_ref.py --procs 24`. Each tag gives
`results/calibration_ref<tag>.log` and `results/fitted_params_ref<tag>.json`. The samples
held out in each fold are in the `_held_out` field of its JSON. Nelder-Mead may end at
a marginally different optimum under another SciPy version.

## Earlier experiments, kept for the record

These belong to earlier versions of the model and are **not** the adopted one. Their
code and logs are unchanged.

- **Two-stage model** (a burst of `n_nuclei` dimers, then growth). `connectivity_experiment.py`,
  `weld_decomposition.py`, `poisson_nuclei_experiment.py` and `knuc_nuclei_experiment.py`
  assume `n_nuclei`; do not run them with `adopted_params.json`. Logs tagged `v11*`,
  and the Lignin-KMC logs tagged `v60*`, belong to it.
- **Three-anchor calibration**: `calibrate.py`, `calibrate_full.py` (its bounds are still
  imported), `validate.py`, `param_recovery_experiment.py`, `seed_averaged_refit.py`,
  `intermediate_sg_experiment.py`, `plot_intermediate_sg.py`, `hardwood_sg_trends.py`,
  `plot_external_validation.py`, `check_chemistry_fix.py`, `ao4_multifragment_experiment.py`,
  `*4o5*sensitivity*.py`. Described in `docs/experiments.md`.
- **Comparison with other generators**: `cross_*.py`, `forward_emergence_sweep.py`,
  `supply_regime_sweep.py`; these need the other generators (see each header).
- `results/README.md` indexes these older files; its "current" labels predate the
  adopted model. The structures in `results/structures/` were also built with earlier
  constants.

## Data

`data/reference_inventories.csv` has one row per sample: species, method, S/G, H
fraction, every linkage reported, and notes on the source. The 58 rows with
`use_fit = 1` are fitted; 11 others, with `use_val = 1`, are validation only; the
remaining two are used for neither.

## License

Released under the [MIT License](LICENSE).

## Citation

Please cite the paper and this software (`CITATION.cff`).

```bibtex
@software{lignin_forward_gen,
  author  = {Vargas, Sebasti{\'a}n D. and Combariza, Marianny Y. and
             Castro, Wilson M. and Combariza, Aldo F.},
  title   = {Lignin\_Forward\_Gen: a forward generator for
             lignin linkage distributions},
  year    = {2026},
  url     = {https://github.com/In-Silico-RG/Lignin_Forward_Gen},
  doi     = {[PENDING: DOI of this release]}
}
```

## Contact

Aldo F. Combariza — <aldo.combariza@unisucre.edu.co>
