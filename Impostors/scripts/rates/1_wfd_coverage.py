"""Galactic-latitude coverage of LSST Wide-Fast-Deep, from the scheduler's own footprint.

WFD is bounded by dust and declination, not by a latitude cut, so "the bound" depends on the
definition. This writes the area per latitude bin for the labels the scheduler gives WFD-level
coverage. Coverage is ~45-50% of the sky at every high latitude (the declination limit), so the
inner edge is defined as where low-dust WFD falls to half of its 20 < |b| < 40 deg plateau.
Requires RUBIN_SIM_DATA_DIR=/rubin/rubin_sim_data (RSP copy of the scheduler data).
Output: data/rates/wfd_latitude.csv, data/rates/wfd_bounds.json, figures/rates/wfd_latitude.png.
"""
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("RUBIN_SIM_DATA_DIR", "/rubin/rubin_sim_data")
import healpy as hp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rubin_scheduler.scheduler.utils import get_current_footprint

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))  # the Impostors/ folder
from impostors import config  # noqa: E402
OUT, FIG = config.RATES, config.FIGURES / "rates"
OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
NSIDE = 128
WFD_LABELS = ["lowdust", "euclid_overlap", "LMC_SMC", "virgo", "bulgy"]  # uniform-depth "WFD-level" regions
_, lab = get_current_footprint(nside=NSIDE)
pix = np.arange(hp.nside2npix(NSIDE))
th, ph = hp.pix2ang(NSIDE, pix)
tg, _ = hp.Rotator(coord=["C", "G"])(th, ph)
b = 90 - np.degrees(tg)
area = hp.nside2pixarea(NSIDE, degrees=True)
wfd = np.isin(lab, WFD_LABELS)
extra = (lab != "") & ~wfd
lowdust_only = lab == "lowdust"

edges = np.arange(-90, 90.1, 2)
n_all, _ = np.histogram(b, edges)
rows = pd.DataFrame({"b_lo": edges[:-1], "b_hi": edges[1:], "sky_deg2": n_all * area,
                     "wfd_deg2": np.histogram(b[wfd], edges)[0] * area,
                     "lowdust_deg2": np.histogram(b[lowdust_only], edges)[0] * area,
                     "other_survey_deg2": np.histogram(b[extra], edges)[0] * area})
rows["wfd_frac"] = rows.wfd_deg2 / rows.sky_deg2
rows["lowdust_frac"] = rows.lowdust_deg2 / rows.sky_deg2
rows.to_csv(OUT / "wfd_latitude.csv", index=False)

plateau = rows[(np.abs(rows.b_lo + 1) > 20) & (np.abs(rows.b_lo + 1) < 40)].lowdust_frac.mean()
south = rows[rows.b_hi <= 0].sort_values("b_hi", ascending=False)
north = rows[rows.b_lo >= 0].sort_values("b_lo")
edge_s = float(south.b_hi[south.lowdust_frac > 0.5 * plateau].iloc[0])
edge_n = float(north.b_lo[north.lowdust_frac > 0.5 * plateau].iloc[0])
b_max = float(b[wfd & (b > 0)].max())
bounds = {"lowdust_half_coverage_b_south": edge_s, "lowdust_half_coverage_b_north": edge_n,
          "lowdust_abs_b_percentiles_1_5_50": np.percentile(np.abs(b[lowdust_only]), [1, 5, 50]).round(2).tolist(),
          "lowdust_plateau_frac": float(plateau), "lowdust_b_min": float(b[lowdust_only].min()), "lowdust_b_max": float(b[lowdust_only].max()),
          "wfd_b_max_north": b_max, "wfd_area_deg2": float(wfd.sum() * area), "lowdust_area_deg2": float(lowdust_only.sum() * area),
          "labels_in_wfd": WFD_LABELS, "nside": NSIDE,
          "note": "bulgy WFD-level coverage reaches b=0 near the bulge; low-dust WFD is excluded near the plane by E(B-V)."}
(OUT / "wfd_bounds.json").write_text(json.dumps(bounds, indent=1))
print(json.dumps(bounds, indent=1))

fig, ax = plt.subplots(figsize=(7.5, 3.6))
c = 0.5 * (edges[:-1] + edges[1:])
ax.plot(c, rows.wfd_frac, color="#2a78d6", lw=1.8, label="WFD-level (low-dust + bulge + LMC/SMC + Virgo + Euclid overlap)")
ax.plot(c, rows.lowdust_frac, color="#eb6834", lw=1.8, label="low-dust WFD only")
for x in (edge_s, edge_n):
    ax.axvline(x, color="#5f5e58", ls="--", lw=1)
ax.set(xlabel="Galactic latitude b (deg)", ylabel="fraction of sky at this b", xlim=(-90, 90), ylim=(0, 1.02))
ax.legend(frameon=False, fontsize=8, loc="lower center")
ax.set_title(f"LSST WFD coverage vs latitude (dashed: low-dust WFD inner edge, b = {edge_s:.0f}, +{edge_n:.0f})", loc="left", fontsize=9.5)
ax.spines[["top", "right"]].set_visible(False)
fig.savefig(FIG / "wfd_latitude.png", dpi=150, bbox_inches="tight", facecolor="white")
