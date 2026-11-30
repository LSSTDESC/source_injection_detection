"""Single-visit (17 <= r <= 24) sky density of point-like AGN (quasars)
vs Galactic latitude, over the LSST-SIM DR2 footprint used by the v4
variable-star plots.

Everything physical comes from Rubin's own MAF tooling (rubin_sim), so the
numbers are the ones the Rubin AGN Science Collaboration / survey-cadence
team use (see SOURCE_NOTES.md):

* Quasar number counts: ``rubin_sim.maf.metrics.QSONumberCountsMetric``'s
  lookup tables (``rubin_sim_data/maf/quasarNumberCounts``): Shen et al.
  2020 QLF model A, Richards+2006 SED, intrinsic M_i < -20, computed per
  LSST band. Default redshift range is the metric's own (r band:
  0.3 < z < 5.82, the Lyman break at the r effective wavelength).
* Galactic dust: ``rubin_sim_data/maps/DustMaps/dust_nside_*.npz`` (SFD98
  E(B-V) HEALPix map read by ``rubin_sim.maf.maps.DustMap``), and the LSST
  r-band A_r/E(B-V) from ``rubin_sim.phot_utils.DustValues`` (CCM89,
  R_V = 3.1, integrated through the LSST throughputs). This is exactly what
  the ``ExgalM5`` metric does.

Extinction is applied to the sources, not the depth: an AGN observed at
17 <= r <= 24 behind A_r of dust has intrinsic 17 - A_r <= r0 <= 24 - A_r, so
  n(pixel) = N(< 24 - A_r) - N(< 17 - A_r).
Counts are evaluated per nside-256 sub-pixel and averaged over each
Galactic-latitude bin of the footprint (dust is patchy, so averaging the
counts, not A_r, is what matters).

Run directly to write ``data/agn_density_vs_latitude.csv``.
"""
from __future__ import annotations

import os
import sys
import warnings
from pathlib import Path

import healpy as hp
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))  # the Impostors/ folder
from impostors import config  # noqa: E402
DATA = config.RATES

R_MIN, R_MAX = 17.0, 24.0
FOOT_NSIDE = 32       # footprint mask resolution, as in Population_Plots
DUST_NSIDE = 256      # sub-pixel resolution for averaging counts over dust
SF11_FACTOR = 0.86    # Schlafly & Finkbeiner 2011 recalibration of SFD98 E(B-V)
# QLF systematic: counts relative to Shen+20 for the alternative QLFs Rubin's AGN SC
# tabulates (arXiv:2512.08654: Assef+11 ~0.5x, Hopkins+07 ~1.5x, all bands).
QLF_LO, QLF_HI = 0.5, 1.5
B_EDGES = np.array([-90, -60, -45, -30, -20, -10, -5, -2, 0, 2, 5, 10, 20, 30, 45, 60, 90])


def qso_counts(band="r", qlf_module="Shen20", qlf_model="A", sed_model="Richards06",
               zmin=0.3, zmax=None):
    """Cumulative quasar counts N(< m) per deg^2 from Rubin's QSONumberCountsMetric tables.

    Uses the metric's own interpolator, so this is the same number MAF reports.
    :return: (function m -> N(<m) per deg^2, metric instance)
    """
    from rubin_sim.maf.metrics import QSONumberCountsMetric

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        met = QSONumberCountsMetric(band, qlf_module=qlf_module, qlf_model=qlf_model,
                                    sed_model=sed_model, zmin=zmin, zmax=zmax)

    def cum(m):
        m = np.atleast_1d(np.asarray(m, dtype=float))
        out = np.array([met.nqso_cumulative(met.zmax, mm) - met.nqso_cumulative(met.zmin, mm)
                        for mm in m.ravel()]).reshape(m.shape)
        return out

    return cum, met


def r_band_extinction_coeff():
    """A_r / E(B-V) for the LSST r band, from rubin_sim (CCM89, R_V = 3.1)."""
    from rubin_sim.phot_utils import DustValues

    return DustValues().ax1["r"]


def ebv_map(nside=DUST_NSIDE):
    """SFD98 E(B-V) HEALPix map (RING, equatorial) shipped with rubin_sim_data."""
    from rubin_scheduler.data import get_data_dir

    path = os.path.join(get_data_dir(), "maps", "DustMaps", f"dust_nside_{nside}.npz")
    return np.load(path)["ebvMap"]


def footprint_subpixels(nside=DUST_NSIDE):
    """RING indices (at ``nside``) of every sub-pixel inside the LSST-SIM DR2 footprint mask.

    Mask = nside-32 pixels holding >= 1 star in the 0.01% simdr2 sample
    (data/inputs/footprint_ring256_counts.csv.gz), same as the variable-star plots.
    """
    fp = pd.read_csv(config.INPUTS / "footprint_ring256_counts.csv.gz")
    nest = hp.ring2nest(256, fp.ring256.to_numpy())
    coarse = np.unique(nest // (256 // FOOT_NSIDE) ** 2)
    k = (nside // FOOT_NSIDE) ** 2
    children = (coarse[:, None] * k + np.arange(k)[None, :]).ravel()
    return hp.nest2ring(nside, children)


def galactic_latitude(nside, ring_pix):
    theta, phi = hp.pix2ang(nside, ring_pix)
    theta_gal, _ = hp.Rotator(coord=["C", "G"])(theta, phi)
    return 90.0 - np.degrees(theta_gal)


def agn_density_per_pixel(ebv, cum, r_coeff, r_min=R_MIN, r_max=R_MAX):
    """Observed-frame 17 <= r <= 24 quasar density (deg^-2) for each E(B-V) value."""
    a_r = r_coeff * np.asarray(ebv)
    # Tabulate N(<m) on a fine grid once, then interpolate (the spline call is slow).
    grid = np.arange(r_min - 12, r_max + 0.001, 0.01)
    ngrid = cum(grid)
    n = lambda m: np.interp(m, grid, ngrid)
    return n(r_max - a_r) - n(r_min - a_r)


def density_vs_latitude(edges=B_EDGES, ebv_scale=1.0, **qlf_kwargs):
    """Mean AGN density in each Galactic-latitude bin of the footprint.

    :param ebv_scale: multiply SFD E(B-V) by this (0.86 = Schlafly & Finkbeiner 2011)
    :return: DataFrame with b_lo, b_hi, area_deg2, mean/median E(B-V) and A_r, density
    """
    cum, met = qso_counts(**qlf_kwargs)
    r_coeff = r_band_extinction_coeff()
    pix = footprint_subpixels()
    ebv = ebv_map()[pix] * ebv_scale
    b = galactic_latitude(DUST_NSIDE, pix)
    dens = agn_density_per_pixel(ebv, cum, r_coeff)
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = (b >= lo) & (b < hi)
        rows.append(dict(b_lo=lo, b_hi=hi, n_subpix=int(sel.sum()),
                         area_deg2=sel.sum() * hp.nside2pixarea(DUST_NSIDE, degrees=True),
                         ebv_median=np.median(ebv[sel]), a_r_median=r_coeff * np.median(ebv[sel]),
                         density_per_deg2=dens[sel].mean()))
    out = pd.DataFrame(rows)
    out.attrs.update(n_dust_free=(cum(R_MAX) - cum(R_MIN)).item(), r_coeff=r_coeff,
                     zmin=met.zmin, zmax=met.zmax)
    return out


def main():
    DATA.mkdir(parents=True, exist_ok=True)
    base = density_vs_latitude()
    sf11 = density_vs_latitude(ebv_scale=SF11_FACTOR)
    base["density_sf11_per_deg2"] = sf11.density_per_deg2
    base["density_qlf_lo_per_deg2"] = QLF_LO * base.density_per_deg2
    base["density_qlf_hi_per_deg2"] = QLF_HI * base.density_per_deg2
    a = base.attrs
    print(f"A_r/E(B-V) (LSST r, rubin_sim) = {a['r_coeff']:.3f}")
    print(f"Shen+20 QLF, M_i < -20, {a['zmin']:.2f} < z < {a['zmax']:.2f}, {R_MIN:g} <= r <= {R_MAX:g}, "
          f"no dust: {a['n_dust_free']:.1f} per deg^2")
    print(base.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    base.to_csv(DATA / "agn_density_vs_latitude.csv", index=False)
    print("wrote", DATA / "agn_density_vs_latitude.csv")


if __name__ == "__main__":
    main()
