"""Cache an AGN parent table: slsim QuasarRate (Richards+06 QLF, qsogen ugrizy SEDs).

The QLF shape is reweighted in populations.py to the Shen+20 counts used by scripts/rates/2_agn_density.py. Takes a few
minutes (qsogen grid). Output: data/agn_parent.parquet with z, M_i and ps_mag_<band>.
"""
import sys
from pathlib import Path

import numpy as np
from astropy.cosmology import FlatLambdaCDM
from astropy.units import Quantity
from slsim.Sources.SourceCatalogues.QuasarCatalog.quasar_pop import QuasarRate

AREA_DEG2 = 30.0
qr = QuasarRate(cosmo=FlatLambdaCDM(H0=70, Om0=0.3), sky_area=Quantity(AREA_DEG2, "deg2"),
                noise=True, redshifts=np.linspace(0.3, 5.5, 200), use_qsogen_sed=True)
cat = qr.quasar_sample(m_min=16.5, m_max=24.5, seed=7, host_galaxy=False)
df = cat.to_pandas()
df = df.replace([np.inf, -np.inf], np.nan)
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from impostors.config import SAMPLER_INPUTS  # noqa: E402

df.to_parquet(SAMPLER_INPUTS / "agn_parent.parquet")
print(len(df), "AGN,", len(df) / AREA_DEG2, "per deg2", list(df.columns))
print(df.describe().T)
