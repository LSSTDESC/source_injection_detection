> Copied from the notes kept with the original analysis (2026-11-18); paths are to this package: inputs in
> `data/inputs/`, code in `impostors/`, figures in `figures/` (see `../data/readme.md`). Files of the original
> analysis that are not in this package are marked as such. The lensed-AGN
> population of the original notes is not included: real lensed AGN are the slsim systems in
> `impostors/injection/slagn_source.py`.

# Light curves and correlated sampling

`populations.py` draws realistic sources and returns objects with `mag(mjd, band)`:

```python
from populations import get_population
src = get_population("rrl").draw(10, rng=1, b_range=(30, 90))   # or cep, eb, agn, star_bright, star_dim
src[0].mag(mjd_array, "r"); src[0].mean_mag("g"); src[0].params
```

## Correlated sampling (`sampling.py`)

`ManifoldSampler` is a smoothed bootstrap: take a real catalog row, take one of its k nearest neighbors in
standardized parameter space, and draw a point between them. Magnitudes, L, Teff, mass, metallicity,
distance and period move together, so sequences in the HR and Bailey diagrams survive. Categorical columns
are copied from the base row.

Validation (`validate_samplers.py`, `validation.txt`, `figures/sampler_correlations.png`): a classifier trained to
tell sampled rows from catalog rows. Raw AUC is 0.8 for some classes because catalog columns sit on discrete
grids (`mu0`, `m_h`, `logl`). Single-column AUCs show this directly. After 2% jitter on both sides,
AUC is close to 0.5. See `validation.txt` for current numbers.

## Per-class provenance

| Class | Parent table | Period | Shape and amplitude | Status |
|---|---|---|---|---|
| Cepheid | `data/inputs/cepheid_parent_fullsky.csv` (footprint-complete; query takes ~5.6 h, not re-run) | TRILEGAL `period0`, or `period1` for FO | Bras+2025 PCA, interpolated in wavelength between B, V, R, I, J curves | i amplitude 0.48 mag vs OGLE 0.55. u reuses B. FO uses 0.5× F shape (stand-in). pmode assigned by Teff at the Dal Tio+22 14% rate, because the column was not in the existing table |
| RR Lyrae | `data/inputs/rrl_sampler_input.parquet` (horizontal-branch selection, as `data/inputs/rrl_parent_1pct.csv.gz`, plus present mass) | **New**: Marconi+2015 eqs 1-2 from each star's L, M, Teff, Z; strip edges eqs 3-4 | Sesar+2010 star nearest in log P and subtype (amplitude and per-band template); y = z × 0.9 amplitude (stand-in) | RRab 0.60 d vs Sesar 0.58 d, RRc 0.32 d vs 0.34 d; Bailey locus reproduced. See below |
| EB | `data/inputs/eb_sampler_input.parquet` (`simdr2_binary`, 0.3%) | TRILEGAL `p` (years, see below) | **New** eccentric two-uniform-sphere geometry, using a, e, i, R(L, Teff) and per-band component mags | Depth / PHOEBE = 0.85-1.10 on 10 systems (median 0.94); / catalog delta = 0.59 median, 16-84% 0.2-1.04 (unresolved difference, omega unknown). Omega random. No limb darkening, reflection or ellipsoidal variation |
| AGN | `data/inputs/agn_parent.parquet` (slsim QuasarRate + qsogen), r reweighted to Shen+20 | n/a | DRW, one driver per object; MacLeod+2010 SF_inf and tau given M_i, z; SF ∝ λ^-0.479 | tau 214 d, SF_r 0.36 vs lens catalog 308 d, 0.32. No inter-band lags (v2's lamppost backend has them at ~10 s per object) |
| Static stars | `data/inputs/allstars_sampler_input.parquet` (`simdr2`, 0.02%, r < 25) | n/a | constant | split at r = 20 (`STAR_SPLIT_R`), see `STAR_SPLIT_R` in `impostors/populations.py` and the pair rates in `SOURCE_NOTES_rates.md` |

`load_parent` falls back to stand-ins from `catalogs` if a parquet is absent; `populations.FALLBACKS` records
which were used. All light curves here are noise-free. `noise.py` supplies catalog-level noise only.

## RR Lyrae: how the gap was closed

LSST-SIM has no RR Lyrae flag, period or amplitude (Dal Tio+22 never mention them; `period*` are "for classical
Cepheids and LPVs"). The earlier class used `period0`, which those stars don't have. So: take horizontal-branch
stars, keep those in the Marconi+15 strip (95%), and compute a period from each star's own L, M, Teff, Z. The
period is then physical and correlated with the star's other properties, without any template fit. The mode boundary
inside the strip is set to reproduce the 22% RRc fraction of Sesar+10 (the models overlap there).

**Bug in the earlier RR Lyrae generator** (`rrlyrae_population.py`, original analysis, not included; kept unchanged there, flagged): it uses `m = m0 − A (T − <T>)`. Sesar templates are
magnitude-like: T = 0 at maximum, rising over ~0.82 of a cycle. The right form is `m = m0 + A (T − <T>)`, used here;
the old form inverts the curve so RRab have a slow rise and a sharp fall. It also indexes `period0`, which the v4 RRL table lacks.

## Facts checked against the catalog

* `p` in `simdr2_binary` is in **years**: Kepler with a and masses gives P_K/p = 1.00. Dal Tio+22 Table 5 says days; the
  TAP description says years, which is right.
* `delta_r1 = 99.99` and `delta_r2 = 100` are placeholders on **ordinary detached main-sequence binaries** (a/(R1+R2)
  median 8, 100% detached at periastron), not contact/overflow systems as the earlier EB notes say (corrected in `SOURCE_NOTES_populations.md`). 63% of
  rows have one. Depth cuts must therefore not use these columns; `data/inputs/eb_model_depth_fractions.csv` gives depths from geometry.
* `simdr2_binary` tabulates only 1/10 of the binaries of an f_bin = 1 population. Dal Tio+22 recommend f_bin = 0.4: 60% of
  singles, 4× the tabulated binaries. **v4's EB density (plot 01) has no such factor.** The new pair plot applies it; plot 01 still shows the
  tabulated counts, so its EB curve is low by ×4 under that recommendation.
* TRILEGAL does not circularize short-period orbits (median e = 0.22 among non-placeholder rows). Used as is.

## Not done

* Contact (W UMa) systems: no such class is identifiable in the table (the placeholder is not it), and this geometry
  would be wrong for them. They are probably underrepresented among detached systems.
