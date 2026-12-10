"""Real slsim strongly lensed AGN as injectable grid combos (pair type ``SLAGN``).

Each system comes from Padma's slsim postage-stamp set (``slagn_reference.STAMPS_H5``), the same
systems Lantern's SL-AGN injections use. A combo is:

* component 0, ``SLSimStatic``: the static lens galaxy + lensed host stamp (33 x 33, 0.2"/px), injected
  as a ``Stamp``. In visits it is rotated by the boresight angle; in the template it is not. This is
  the SID ``SL_AGN/v3.1`` convention, checked 2026-11-18: visit and warped-template lens galaxies
  agree in position angle to a few degrees (notes/2026-11-18_session-notes.md).
* components 1..N, ``SLSimImage``: the quasar images as point sources, at slsim's image positions and
  with slsim's per-image magnitudes (magnification, time delay and microlensing included by slsim).

Sky placement uses the same parity as SID v3.1, which reproduces slsim's full per-epoch stamp
(correlation 0.98-0.9999, checked 2026-11-18): slsim's +ra offset lands toward sky West.

Time: slsim stores each image's magnitude only at its own LSST 1-yr dates (5-27 per band) and no
continuous light curve or DRW parameters. ``SLSimImage.mag`` therefore returns the slsim value at the
slsim date nearest to the epoch's day of the survey year, never an interpolated or generated value.
Runs longer than one year repeat year 1. Only real slsim values are injected.
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import numpy as np

from .slagn_reference import STAMPS_H5

from ..sources import BANDS, Source

PIX_ARCSEC = 0.2
ZP_CPS = {"u": 26.52, "g": 28.51, "r": 28.36, "i": 28.17, "z": 27.78, "y": 26.82}  # SID stamp.py (SMTN-002), 30 s
YEAR = 365.25


def counts_to_mag(counts, band, exptime=30.0):
    return float(-2.5 * np.log10(counts / exptime) + ZP_CPS[band])


@lru_cache(maxsize=None)
def survey_start():
    import sqlite3

    from .cadence import OPSIM

    con = sqlite3.connect(f"file:{OPSIM}?mode=ro", uri=True)
    t0 = con.execute("SELECT MIN(observationStartMJD) FROM observations").fetchone()[0]
    con.close()
    return float(t0)


class SLSimImage(Source):
    kind = "SLIMG"

    def __init__(self, dates: dict, mags: dict, offset_arcsec, params):
        self.dates = {b: np.asarray(dates[b], float) for b in BANDS}
        self.mags = {b: np.asarray(mags[b], float) for b in BANDS}
        mean = {b: -2.5 * np.log10(np.mean(10 ** (-0.4 * self.mags[b]))) for b in BANDS}
        super().__init__(mean, params)
        self.offset_arcsec = tuple(offset_arcsec)  # (east, north) on the sky

    def mag(self, mjd, band):
        day = (np.atleast_1d(np.asarray(mjd, float)) - survey_start()) % YEAR
        d = self.dates[band]
        gap = np.abs(day[:, None] - d[None, :])
        gap = np.minimum(gap, YEAR - gap)  # circular in the year
        return self.mags[band][np.argmin(gap, axis=1)]


class SLSimStatic(Source):
    kind = "SLSTATIC"
    is_stamp = True

    def __init__(self, stamps: dict, params):
        self.stamps = {b: np.asarray(stamps[b], np.float32) for b in BANDS}
        super().__init__({b: counts_to_mag(self.stamps[b].sum(), b) for b in BANDS}, params)
        self.offset_arcsec = (0.0, 0.0)

    def mag(self, mjd, band):
        return np.full(np.shape(np.atleast_1d(mjd)), self.mean_mags[band])

    def template_mag(self, band, mjd=None):
        return self.mean_mags[band]

    def write_stamp(self, band, path, rotation_deg=0.0):
        """FITS stamp with SID's WCS (``add_wcs``), rotated like SID ``make_rotated_stamp``."""
        from astropy.io import fits
        from astropy.wcs import WCS

        arr = self.stamps[band]
        w = WCS(naxis=2)
        w.wcs.crpix = [arr.shape[0] / 2.0, arr.shape[1] / 2.0]
        w.wcs.crval = [0.0, 0.0]
        w.wcs.cdelt = np.array([-PIX_ARCSEC / 3600, PIX_ARCSEC / 3600])
        w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
        hdr = fits.Header()
        hdr["EXTNAME"] = "IMAGE"
        hdr += w.to_header()
        path = Path(path)
        fits.writeto(path, arr, hdr, overwrite=True)
        if rotation_deg % 360:
            import lsst.afw.geom as afwGeom
            import lsst.afw.image as afwImage
            import lsst.afw.math as afwMath
            import lsst.geom as geom

            exp = afwImage.ExposureF.readFits(str(path))
            t = afwGeom.makeTransform(geom.AffineTransform.makeRotation((rotation_deg % 360) * geom.degrees))
            rot = afwMath.Warper("lanczos4").warpExposure(afwGeom.makeModifiedWcs(t, exp.getWcs(), False), exp)
            rot.image.array[np.isnan(rot.image.array)] = 0.0
            rot.writeFits(str(path))
        return path


def load_system(system: int):
    """All components of slsim system ``system``: [SLSimStatic, SLSimImage, ...], and its truth params."""
    import h5py

    with h5py.File(STAMPS_H5, "r") as f:
        g = f[f"lsst_lens_{int(system)}"]
        md = g["metadata"].attrs
        n = len(g["light_curves"])
        p = dict(system=int(system), theta_E=float(md["deflector_mass_theta_E"]), z=float(md["point_source_redshift"]),
                 z_lens=float(md["deflector_redshift"]), n_images=n)
        static = SLSimStatic({b: g["static_image"][b]["lens_plus_lensed_agn_host"][:] for b in BANDS}, p)
        imgs, pos = [], []
        for j in range(n):
            ra, dec = float(md[f"point_source_light_i_ra_image_{j}"]), float(md[f"point_source_light_i_dec_image_{j}"])
            pos.append((ra, dec))
            # SID v3.1 parity: slsim +ra -> stamp/pixel +x -> sky West, so east offset = -ra.
            imgs.append(SLSimImage({b: g["observation_dates"][b][:] for b in BANDS},
                                   {b: g["light_curves"][f"image_{j}"][b][:] for b in BANDS}, (-ra, dec),
                                   dict(p, image=j, magnification=float(md[f"point_source_magnification_{j}"]))))
    pos = np.array(pos)
    p["max_sep_arcsec"] = float(np.max(np.hypot(*(pos[:, None] - pos[None]).transpose(2, 0, 1))))
    return [static] + imgs, p


def n_systems():
    import h5py

    with h5py.File(STAMPS_H5, "r") as f:
        return len(f.keys())


def blend_mags(system: int) -> dict:
    """Mean ugrizy magnitudes of the unresolved system: lens galaxy + host + all quasar images."""
    srcs, _ = load_system(system)
    return {f"{b}mag": -2.5 * np.log10(sum(10 ** (-0.4 * s.mean_mags[b]) for s in srcs)) for b in BANDS}
