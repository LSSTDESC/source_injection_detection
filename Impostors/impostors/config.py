"""Where the package finds its inputs and writes its outputs. Each can be overridden by an environment variable.

``IMPOSTORS_DATA``: the data folder, laid out as in ``data/readme.md``. Defaults to ``Impostors/data`` in
this repository, which ships every population input (``data/inputs``) and the pair-rate tables (``data/rates``).
``SLAGN_SHARED``: Shenming Fu's shared SL-AGN injection directory on the RSP (slsim lens systems).
``LENSED_AGN_CATALOG``: optional, the lensed-agn-forecast catalog (not distributed here); only the
population figures in ``scripts/rates/1_population_density.py`` use it.
``OPSIM_DB``: the OpSim baseline used for cadence.
``IMPOSTORS_RUNS``: where ``scripts/run_grid.py`` writes runs.
``IMPOSTORS_FIGURES``: where the scripts write figures.
"""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]  # the Impostors/ folder

DATA = Path(os.environ.get("IMPOSTORS_DATA", ROOT / "data"))
INPUTS = DATA / "inputs"   # population inputs (parents, templates, footprint, noise table)
RATES = DATA / "rates"     # pair-rate tables written by scripts/rates/

SAMPLER_INPUTS = INPUTS                          # *_sampler_input.parquet, agn_parent.parquet
CATALOGS = INPUTS                                # cepheid_parent_fullsky.csv, *_parent_1pct.csv.gz
SESAR_TEMPLATES = INPUTS / "sesar2010"           # Sesar+2010 RR Lyrae templates (table2.dat.gz, tarball)
BRAS_PCA = INPUTS / "bras2025/PCA_data.fits"     # Bras+2025 Cepheid PCA (Zenodo 15102197, CC-BY-4.0)
OGLE_CEPHEIDS = INPUTS / "ogle/ogle_cepF.dat"    # OGLE-IV bulge fundamental-mode Cepheids (comparison only)
NOISE_TABLE = INPUTS / "y1_noise_table.csv"

SLAGN_SHARED = Path(os.environ.get("SLAGN_SHARED", "/home/sfu/shared_lagn_injection"))
LENSED_AGN_CATALOG = Path(os.environ.get("LENSED_AGN_CATALOG", DATA / "external/lsst_lensed_agn_catalog.fits"))
OPSIM_DB = Path(os.environ.get("OPSIM_DB", "/rubin/rubin_sim_data/opsim_v5.1/baseline/baseline_v5.1.0_10yrs.db"))
RUBIN_SIM_DATA = Path(os.environ.get("RUBIN_SIM_DATA_DIR", "/rubin/rubin_sim_data"))
TRIMAPS = RUBIN_SIM_DATA / "maps/TriMaps"           # TRILEGAL star-count maps (MAF)
RUNS = Path(os.environ.get("IMPOSTORS_RUNS", Path.cwd() / "runs"))
FIGURES = Path(os.environ.get("IMPOSTORS_FIGURES", ROOT / "figures"))
