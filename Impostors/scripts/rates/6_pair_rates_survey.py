"""Survey-wide pair densities: data/pair_density_v2.csv (per latitude bin) weighted by WFD area per bin.
Two footprints from data/rates/wfd_latitude.csv (1_wfd_coverage.py): low-dust WFD, and WFD-level (low-dust + bulge + LMC/SMC + Virgo + Euclid).
The 2-deg coverage bins are split into 1-deg halves so they map onto the pair bins (edges at +-5, +-45 fall mid-bin).
Output: data/pair_density_v2_survey_summary.csv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))  # the Impostors/ folder
from impostors import config  # noqa: E402
LENS_REF = 0.058  # in-alert lensed AGN per deg^2, Taak & Treu 2023 (as pair_rates.py)

pairs = pd.read_csv(config.RATES / "pair_density_v2.csv")
cov = pd.read_csv(config.RATES / "wfd_latitude.csv")
half = pd.concat([cov.assign(b_mid=cov.b_lo + 0.5), cov.assign(b_mid=cov.b_lo + 1.5)])
half[["wfd_deg2", "lowdust_deg2"]] /= 2
edges = np.sort(pairs.b_lo.unique().tolist() + [90])
half["bin_lo"] = edges[np.digitize(half.b_mid, edges) - 1]
area = half.groupby("bin_lo")[["lowdust_deg2", "wfd_deg2"]].sum()

rows = []
for (th, pair), g in pairs.groupby(["theta", "pair"]):
    d = g.set_index("b_lo").per_deg2
    for fp, col in (("low-dust WFD", "lowdust_deg2"), ("WFD-level", "wfd_deg2")):
        a = area[col].reindex(d.index)
        mean = float((d * a).sum() / a.sum())
        rows.append(dict(footprint=fp, area_deg2=float(a.sum()), theta_arcsec=th, pair=pair, mean_per_deg2=mean,
                         total_pairs=mean * float(a.sum()), ratio_to_lensed_AGN=mean / LENS_REF))
out = pd.DataFrame(rows)
out.to_csv(config.RATES / "pair_density_v2_survey_summary.csv", index=False)
for fp, g in out.groupby("footprint"):
    print(f"\n{fp}: {g.area_deg2.iloc[0]:,.0f} deg^2, lensed AGN {LENS_REF * g.area_deg2.iloc[0]:,.0f}")
    t = g.pivot(index="pair", columns="theta_arcsec", values=["mean_per_deg2", "ratio_to_lensed_AGN"])
    print(t.sort_values(("mean_per_deg2", 3.0), ascending=False).to_string(float_format=lambda x: f"{x:.3g}"))
