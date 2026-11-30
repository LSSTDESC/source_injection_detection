"""LSST strongly lensed AGN (quasar) catalog: per-system LSST magnitudes and colors.

Source: ``config.LENSED_AGN_CATALOG``, the 2026-10-22 ugrizy version of the
timedilatesme/lensed-agn-forecast LSST sample (P. Sharma, slsim). Not distributed with this package;
only scripts/rates/3_population_density.py uses it, for the magnitude and color figures. HDU ``CATALOG`` has the
documented column names; HDU ``ORIGINAL``
has the source columns in the same row order. See docs/SOURCE_NOTES_populations.md.

Each row is one lens system. Two magnitude sets are built per band:

* ``{b}mag``     unresolved blend: all quasar images + lensed host + deflector galaxy.
                 Image separations are mostly < 1", so at LSST seeing this is the
                 single object a catalog would report. Used as the class magnitude.
* ``{b}mag_ps``  quasar images only (sum of image fluxes). Lensing is achromatic and
                 no microlensing is applied, so its colors equal ``unlensed_ps_mag_*``
                 colors exactly.

No Galactic extinction is applied in the catalog, although ``ra_deg`` / ``dec_deg``
exist (colors show no trend with SFD E(B-V)).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.table import Table

from .config import LENSED_AGN_CATALOG as CATALOG
BANDS = ["u", "g", "r", "i", "z", "y"]
SURVEY_AREA_DEG2 = 20000.0  # LSST sample area quoted in the source repo README
MAX_IMAGES = 5


def _flux(mag):
    return 10 ** (-0.4 * np.asarray(mag, dtype=float))


def _mag(flux):
    with np.errstate(divide="ignore"):
        return -2.5 * np.log10(flux)


def _native(col):
    # FITS columns are big-endian; pandas needs native byte order.
    return np.asarray(col, dtype=col.dtype.newbyteorder("="))


def load_lensed_agn(rmag_range: tuple[float, float] | None = (17.0, 24.0),
                    om10_only: bool = False) -> pd.DataFrame:
    """One row per lens system.

    ``rmag_range`` cuts on the blended r magnitude (None = no cut). ``om10_only`` keeps
    only OM10-detectable systems (doubles: flux ratio >= 0.1; quads: 3rd image i < 23.3).
    """
    t = Table.read(CATALOG, hdu="CATALOG")
    orig = Table.read(CATALOG, hdu="ORIGINAL")
    if t.masked:
        t = t.filled(np.nan)
    out = {c: _native(t[c])
           for c in ["z_S", "z_D", "theta_E_arcsec", "num_images", "max_time_delay_days"]}
    out.update(om10_selected=np.asarray(orig["om10_selected"], dtype=bool),
               ra_deg=_native(orig["ra_deg"]), dec_deg=_native(orig["dec_deg"]))
    for b in BANDS:
        ps = np.nansum([_flux(t[f"lensed_ps_mag_{b}_{k}"]) for k in range(1, MAX_IMAGES + 1)], axis=0)
        blend = ps + _flux(t[f"lensed_host_mag_{b}"]) + _flux(t[f"deflector_mag_{b}"])
        out[f"{b}mag_ps"] = _mag(ps)
        out[f"{b}mag"] = _mag(blend)
        out[f"{b}mag_unlensed_ps"] = np.asarray(t[f"unlensed_ps_mag_{b}"], dtype=float)
    d = pd.DataFrame(out)
    if om10_only:
        d = d[d.om10_selected]
    if rmag_range is not None:
        lo, hi = rmag_range
        d = d[(d.rmag >= lo) & (d.rmag <= hi)]
    return d.reset_index(drop=True)


if __name__ == "__main__":
    full = load_lensed_agn(None)
    cut = load_lensed_agn()
    print(f"{len(full)} systems ({full.om10_selected.sum()} OM10-detectable), {len(cut)} with "
          f"blended 17 <= r <= 24 ({len(cut) / SURVEY_AREA_DEG2:.3f} per deg^2 over "
          f"{SURVEY_AREA_DEG2:.0f} deg^2)")
    for b1, b2 in zip(BANDS[:-1], BANDS[1:]):
        print(f"{b1}-{b2}: blend median {np.median(cut[f'{b1}mag'] - cut[f'{b2}mag']):.2f}, "
              f"quasar-only median {np.median(cut[f'{b1}mag_ps'] - cut[f'{b2}mag_ps']):.2f}")
    print(f"deflector share of r-band blend flux, median: "
          f"{np.median(_flux(Table.read(CATALOG, hdu='CATALOG')['deflector_mag_r']) / _flux(full.rmag)):.2f}")
