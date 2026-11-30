# Impostors

Populations, light curves and pixel injection for **lensed-AGN impostors** in Rubin/LSST: chance
pairs of AGN and stars, binary quasars, and pairs of variable stars, which can look like strongly
lensed AGN in difference images. Injected alongside **real slsim lensed AGN** (the systems Lantern
trains on), so impostors and lenses go through identical processing.

Builds on `../SL_AGN/v3.1` (its warp, subtraction, detection and injection functions, and the stamp +
point-image injection; the differencing settings are the same in v2.0-v3.1). Classification
of the resulting DIASources is in `lantern` (`notebooks/lantern_impostor_evaluation.ipynb`).

## Notebooks

| Notebook | What it covers |
|---|---|
| `notebooks/1_impostor_populations.ipynb` | the source populations, their colors, pair rates vs the lens rate, drawing impostor pairs |
| `notebooks/2_impostor_light_curves.ipynb` | OpSim WFD cadence, catalog-level noise, light-curve features for the Second Pass |
| `notebooks/3_injecting_impostors.ipynb` | one epoch of the pixel pipeline, step by step: inject, difference, measure, match to truth |

Run on the RSP with the LSST kernel. Notebooks 1 and 2 need this folder plus the RSP's shared OpSim baseline and slsim lens systems (`data/readme.md`); notebook 3 also reads DP1 images through the Butler. Each notebook ends with a section on applying it to other science cases.

## What is here

```
impostors/             the package (imports without installing: put Impostors/ on sys.path)
  config.py            every input and output path, each overridable by an environment variable
  sources.py           light-curve models: Cepheid, RRLyrae, EclipsingBinary, DRWAGN, StaticStar
  populations.py       correlated samplers over real parent tables; get_population(kind).draw(n, rng, b_range)
  sampling.py          k-NN smoothed bootstrap (ManifoldSampler)
  noise.py             catalog-level LSST per-visit errors from OpSim m5
  features.py          light-curve features (von Neumann, structure-function ratios, ...)
  macleod.py, qso_counts.py, bras_pca.py   AGN DRW parameters, quasar counts, Cepheid templates
  lensed_agn.py        loader for the optional lensed-agn-forecast catalog (population figures only)
  injection/
    combos.py          pair types and their truth rows (incl. SLAGN: real slsim lens systems)
    grid.py            sky-fixed grids of repeated combos, injection catalogs (point sources and stamps)
    cadence.py         OpSim visits and assignment of real images by seeing rank
    imaging.py         Butler access and SL_AGN/v3.1's inject, warp, subtract and detect functions (same names)
    slagn_source.py    slsim systems as injectable components (static stamp + quasar images)
    slagn_reference.py loader for Shenming Fu's SL-AGN injection outputs
notebooks/             1 populations and pairs, 2 light curves, 3 pixel injection (tutorials)
run.sh                 test everything: `bash run.sh` (notebooks) or `bash run.sh grid` (also a small run_grid.py run)
scripts/
  run_grid.py          pixel injection at scale: plan / run / collect (resumable, parallel)
  rates/               pair rates, run in order 1-6 (tables -> data/rates/, figures -> figures/)
  inputs/              rebuild data/inputs/ from Data Lab and slsim
  validation/          sampler and light-curve checks, EB model vs PHOEBE, Y1 noise table
data/
  inputs/              every population input, versioned (22 MB in all)
  rates/               the pair-rate tables the notebooks and slides use
docs/                  sources and method: SOURCE_NOTES_populations, _lightcurves, _rates
```

## Reproducing the analysis

To check that everything runs, `bash run.sh` (as in `SL_AGN`) executes the three notebooks into `runs/run_sh/`;
`bash run.sh grid` adds a small pixel-injection run.

Each step reads only `data/` and the RSP's shared data (OpSim, rubin_sim maps, DP1, the slsim lens systems).

| Step | Command | Output |
|---|---|---|
| Populations, light curves, pairs | `notebooks/1_*.ipynb`, `2_*.ipynb`; or `get_population(kind).draw(...)` and `injection.combos` in your own code | in memory |
| Pair rates | `python scripts/rates/1_wfd_coverage.py` ... `6_pair_rates_survey.py` | `data/rates/*.csv` (reproduces the shipped tables exactly), `figures/` |
| Validation | `python scripts/validation/validate_samplers.py` (and `visit_noise_check.py` with the stack) | `figures/validation/` |
| Pixel injection | `scripts/run_grid.py plan / run / collect` (below) | `runs/NAME/dia_all.parquet` |
| Lantern First Cut | `notebooks/lantern_impostor_evaluation.ipynb` in the `lantern` repository | pass rates vs real SL-AGN |

The inputs themselves can be rebuilt with `scripts/inputs/` (Data Lab queries, one at a time; the Cepheid
query takes ~5.6 h).

## Running at scale

```
source /opt/lsst/software/stack/loadLSST.bash; setup lsst_distrib
python scripts/run_grid.py plan --name NAME --combos-per-type 6 --width-arcmin 8 --spacing-arcsec 20 --years 1
python scripts/run_grid.py run  --name NAME -j 4 --control-every 4
python scripts/run_grid.py collect --name NAME
```

## Design choices and limits

* **DP1 pixels, OpSim time.** The DP2 Butler repository does not yet serve visit images; DP1 ECDFS
  covers 32 days, so each OpSim WFD visit is assigned a real DP1 image in its band by seeing rank.
* **Kernel from uninjected images**, reused on the injected pair (as `SL_AGN`), so injections cannot change it.
* **Real noise.** No noise is added beyond the injected sources' own Poisson noise.
* **slsim lens timing.** slsim stores image magnitudes only at its own 1-year dates; the injected
  magnitude is slsim's value at the nearest date in the survey year. Runs longer than a year repeat year 1.
* Not `ap_pipe`: no real/bogus, association or alerts; one template patch and one detector.

## Checks done (2026-11-18, rerun 2026-11-21)

* `SL_AGN/v3.1` point-image placement reproduces slsim's full per-epoch stamps (correlation 0.985-0.9999);
  the mirrored convention does not (0.60-0.80).
* Boresight-rotated visit stamps and unrotated template stamps agree in sky position angle (2-8 deg).
* `SLAGN` combos here reproduce slsim's full stamps: correlation 0.993-0.995 (visit), 0.9995-0.9997 (template), flux ratio 0.999.
* Pilot (2 yr, 13 pair types, 139 epochs): flux recovery 1.015; injected and real stars make DIASources at the same rate.
* `scripts/rates/` rerun from this folder reproduces every table in `data/rates/` exactly; `validate_samplers.py`
  reproduces the original validation (the dim-star AUC moves 0.831 → 0.841 because `data/inputs` ships the
  sampled subset of the star table, not the full table).

## Contributors

Dhruv Sharma (University of Illinois). Uses SL-AGN injection code by Shenming Fu and slsim postage
stamps by Padma ([padma18-vb](https://github.com/padma18-vb)).
