# Data

Everything the package needs to draw populations, make light curves and pairs, and recompute the pair
rates is in this folder (22 MB). `impostors.config.DATA` points here by default; set `IMPOSTORS_DATA` to
use a copy elsewhere with the same layout.

## `inputs/`: population inputs

| File | Size | Content | Made by |
|---|---|---|---|
| `allstars_sampler_input.parquet` | 9.4 MB | LSST-SIM DR2 field stars, 16 ≤ r < 24, the 294,214 rows the static-star samplers draw from (they use 17 ≤ r < 24) (200,000 dim + all 94,214 bright from a 0.02% `random_id` sample) | `scripts/inputs/query_sampler_inputs.py allstars` (writes the full 1.1M-row, 63 MB sample, which works the same) |
| `eb_sampler_input.parquet` | 1.9 MB | LSST-SIM DR2 binaries with component parameters | `scripts/inputs/query_sampler_inputs.py eb` |
| `rrl_sampler_input.parquet` | 0.2 MB | horizontal-branch stars with present mass | `scripts/inputs/query_sampler_inputs.py rrl` |
| `agn_parent.parquet` | 2.0 MB | slsim `QuasarRate` sample (z, M_i, ugrizy) | `scripts/inputs/build_agn_parent.py` |
| `cepheid_parent_fullsky.csv` | 0.5 MB | all 2,969 LSST-SIM DR2 Cepheids in the footprint, r 17–24 | `scripts/inputs/query_cepheid_parent.py` (~5.6 h, Data Lab account) |
| `eb_parent_1pct.csv.gz`, `eb_1pct.done` | 3.3 MB | 1% `random_id` sample of eclipsing binaries (depths, periods; pair rates and population figures) | `scripts/inputs/query_parent_slices.py eb` |
| `rrl_parent_1pct.csv.gz`, `rrl_1pct.done` | 0.4 MB | 1% `random_id` sample of RR Lyrae candidates (population figures) | `scripts/inputs/query_parent_slices.py rrl` |
| `footprint_ring256_counts.csv.gz` | 0.8 MB | LSST-SIM DR2 footprint: nside-256 RING pixels holding ≥ 1 star in a 0.01% `random_id` sample of `lsst_sim.simdr2`, grouped by `ring256` | Data Lab TAP aggregation query (2026-10) |
| `eb_model_depth_fractions.csv` | 4 KB | fraction of EBs deeper than each eclipse-depth cut, from the geometric model | `scripts/validation/validate_samplers.py` |
| `y1_noise_table.csv` | 4 KB | LSST Y1 per-visit depth and noise by band, with DP1 ECDFS depths | `scripts/validation/visit_noise_check.py` |
| `sesar2010/` | 0.3 MB | Sesar et al. 2010 RR Lyrae ugriz templates and periods | VizieR J/ApJ/708/717 |
| `bras2025/PCA_data.fits` | 3.3 MB | Bras et al. 2025 Cepheid light-curve PCA | Zenodo 15102197 (CC-BY-4.0) |
| `ogle/ogle_cepF.dat` | 12 KB | OGLE-IV bulge fundamental-mode Cepheids (amplitude comparison only) | OGLE OCVS archive |

Data Lab (`lsst_sim`) must be queried one job at a time, in the slice widths set in the query scripts.
Rebuilding the inputs replaces these files; the samplers then draw different (equally valid) sources for
the same seed.

## `rates/`: pair-rate tables

Written by `scripts/rates/1_*.py` to `6_*.py`, in that order (see `../docs/SOURCE_NOTES_rates.md`).
Rerunning them reproduces these files exactly.

| File | Script | Content |
|---|---|---|
| `wfd_latitude.csv`, `wfd_bounds.json` | `1_wfd_coverage.py` | WFD area per latitude bin; low-dust WFD inner edge |
| `agn_density_vs_latitude.csv` | `2_agn_density.py` | AGN per deg² vs latitude (Shen+20 counts, SFD dust) |
| `density_vs_latitude.csv` | `3_population_density.py` | Cepheid, RR Lyrae, EB and AGN densities vs latitude |
| `binary_agn_density.csv` | `4_binary_agn_density.py` | physical binary quasars per deg² (Hennawi+06 calibration) |
| `pair_density_v2.csv`, `pair_density_v2_highlat_summary.csv`, `kochanek_comparison.csv` | `5_pair_rates.py` | pairs per deg² vs latitude at θ < 1.5″ and 3″, by pair type; high-latitude summary and ratio to lenses; check against Kochanek+06 |
| `star_density_vs_latitude.csv` | `5_pair_rates.py` | TRILEGAL static stars per deg² vs latitude, 17 ≤ r < 20 and 20 ≤ r < 24 (before the single-star factor used for pairs) |
| `pair_density_v2_survey_summary.csv` | `6_pair_rates_survey.py` | area-weighted totals over the low-dust WFD, per lens |

## External inputs (on the RSP, not copied here)

| Input | Location | Config | Used by |
|---|---|---|---|
| OpSim baseline v5.1 | `/rubin/rubin_sim_data/opsim_v5.1/` | `OPSIM_DB` | cadence, notebooks 2 and 3, `run_grid.py` |
| rubin_sim data (TRILEGAL star maps, quasar counts, dust maps, scheduler footprint) | `/rubin/rubin_sim_data` | `RUBIN_SIM_DATA_DIR` | `scripts/rates/` |
| DP1 images | Butler repo `dp1`, collection `LSSTComCam/DP1` | `imaging.get_butler` | notebook 3, `run_grid.py` |
| slsim lens systems (3,045) and SL-AGN injection outputs (Shenming Fu) | `/home/sfu/shared_lagn_injection` | `SLAGN_SHARED` | `injection.slagn_source`, `injection.slagn_reference` |
| lensed-agn-forecast catalog (optional, not distributed) | your copy | `LENSED_AGN_CATALOG` | lensed-AGN panels of the population figures only |
