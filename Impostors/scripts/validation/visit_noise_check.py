"""Does LSST-SIM DR2 include visit noise? What Y1 noise should be added, and what do DP1 images carry?

Schema: lsst_sim.simdr2 and simdr2_binary have no error columns (tap_schema.columns, checked 2026-11-02). Dal Tio+2022: stars are
"converted into the LSST+Gaia photometry using bolometric correction tables"; no per-visit noise or time series. Only a crowding error in MAF.
This writes data/inputs/y1_noise_table.csv: the Y1 per-visit and coadd depth + sigma table from OpSim baseline v5.1, and the DP1 visit depths for comparison.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))  # the Impostors/ folder
from impostors import config  # noqa: E402
from impostors.injection import cadence, imaging as im  # noqa: E402
from impostors.noise import sigma_mag  # noqa: E402

POS = [(30, -30), (75, -20), (120, -10), (180, -5), (210, -30), (340, -25), (10, -55)]
vs = pd.concat([cadence.opsim_visits(*p, years=1.0).assign(pos=str(p)) for p in POS])
rows = []
for b in "ugrizy":
    v = vs[vs.band == b]
    n = v.groupby("pos").size().median()
    m5 = v.fiveSigmaDepth.median()
    rows.append(dict(band=b, n_visits_Y1=n, m5_visit_median=m5, m5_coadd_Y1=m5 + 1.25 * np.log10(n), seeing_median=v.seeingFwhmEff.median(),
                     **{f"sigma_at_{m}": float(sigma_mag(m, m5)) for m in (18, 20, 22, 23, 24)}))
t = pd.DataFrame(rows)
b = im.get_butler()
real = im.real_visits(b, 53.182, -28.104)
sm = []
for vis in real.visit.unique():
    band = real.loc[real.visit == vis, "band"].iloc[0]
    for rec in b.get("visit_summary", dataId={"visit": int(vis), "band": band, "instrument": "LSSTComCam"}):
        sm.append(dict(band=band, maglim=rec["magLim"], fwhm=2.355 * rec["psfSigma"] * 0.2))
s = pd.DataFrame(sm).groupby("band").median()
t["dp1_ecdfs_m5_median"] = t.band.map(s.maglim)
t["dp1_ecdfs_fwhm_median"] = t.band.map(s.fwhm)
t.to_csv(config.NOISE_TABLE, index=False)
print(t.round(3).to_string(index=False))
