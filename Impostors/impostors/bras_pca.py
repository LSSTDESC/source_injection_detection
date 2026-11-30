"""Bras et al. (2025) PCA Cepheid light-curve templates -- "Versatile light
curve templates of Cepheids: Multi-band fitting of photometric time series",
A&A 698, A97 (arXiv/HAL: hal-05096955); data + templates on Zenodo
(record 15102197, CC-BY-4.0): PCA over multi-band (optical-to-mid-IR)
light curves of 75 real Galactic Cepheids ("gold sample"), fitted with
atmosphere models along the pulsation cycle.

PROVENANCE CORRECTION (verified this session, see SOURCE_NOTES.md): the
file used here, ``data/PCA_data.fits``, was already present in this
project's v0/v1/v2 iterations under ``Cepheids/data/PCA_data.fits``, where
v2's SOURCE_NOTES.md flagged its authorship as "inferred, not confirmed" to
be Yoachim, McCommas, Dalcanton & Williams (2009). Comparing this file's
actual structure (filter table with per-filter ``LAMBDA``/``A_LAMBDA_5500K``
including JWST NIRCam / HST WFC3 mid-IR filters; a PCA table with columns
``C0``-``C4``; a coefficient table with ``log_P, K1-K4, e_K1-e_K4``) against
the Zenodo record 15102197 description -- "Principal components derived
from the gold sample (up to 4th component)" and "Period-coefficient
relationships from both gold and silver samples with confidence intervals",
in a file *also* named ``PCA_data.fits`` -- confirms this is the Bras et al.
(2025) file itself, not Yoachim et al. (2009). This module therefore
implements exactly the template Step 3 of the task asks for, and corrects
the prior iteration's attribution.

Reconstruction convention (unchanged from v2, now correctly attributed):

    mag(phase, filter) = C0(phase, filter) + sum_{i=1..4} K_i(logP) * C_i(phase, filter)

where ``C0..C4(phase, filter)`` are the real per-filter PCA phase-basis
functions (``data/PCA_data.fits`` HDU 1, 43000 rows across 43 filters) and
``K1..K4(logP)`` are real, filter-independent, log-period-dependent
coefficients (HDU 2, 157-row grid), interpolated here in log10(period).

Filters available in this file relevant to this task: ``G_GAIA_GAIA3``,
``Gbp_GAIA_GAIA3``, ``Grp_GAIA_GAIA3`` (real Gaia DR3 bands -- used per the
task's instruction that "the Bras et al. implementation is driven by the
Gaia magnitudes retrieved from the DR2 query"), and ``I_Cousins``,
``V_Johnson`` (used for the direct, same-band comparison against real OGLE
I/V photometry in ``ogle_templates.py`` -- no cross-band transform needed
for that comparison). No native LSST ugrizy filter exists in this file (it
predates/is independent of LSST-specific template work) -- the ugrizy
light curve in the final deliverable notebook uses TRILEGAL/LSST-SIM DR2's
own real per-star ugrizy mean magnitudes as each band's anchor, modulated by
this template's real Gaia-band phase shape (documented approximation,
flagged in SOURCE_NOTES.md; the u-band remains the weakest-grounded band, as
in v2).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.interpolate import interp1d

from .config import BRAS_PCA as PCA_FITS


class BrasPCATemplate:
    def __init__(self, fits_path=PCA_FITS):
        with fits.open(fits_path) as hdul:
            phase_tbl = hdul[1].data
            coef_tbl = hdul[2].data
            self.filter_meta = dict(hdul[0].header)

        filters = np.array([f.strip() for f in phase_tbl["Filter"]])
        self.available_filters = sorted(set(filters))

        self._phase_by_filter = {}
        self._basis_by_filter = {}
        for filt in self.available_filters:
            mask = filters == filt
            # NOTE: the raw "Phase" column encodes (filter_index + phase),
            # e.g. 38.000-38.999 for I_Cousins, 37.000-37.999 for V_Johnson --
            # confirmed empirically this session (each filter's 1000-row
            # block sits at a different integer offset). The true pulsation
            # phase is the fractional part; failing to strip the integer
            # offset silently sends every per-filter interpolator outside
            # its real data domain into scipy's linear extrapolation for any
            # query phase in the normal [0,1) range, producing wrong
            # amplitudes with no error raised.
            phase = phase_tbl["Phase"][mask] % 1.0
            order = np.argsort(phase)
            self._phase_by_filter[filt] = phase[order]
            self._basis_by_filter[filt] = {
                f"C{k}": phase_tbl[f"C{k}"][mask][order] for k in range(5)
            }

        self.log_P = coef_tbl["log_P"].astype(float)
        self.K = {k: coef_tbl[f"K{k}"].astype(float) for k in range(1, 5)}
        self._K_interp = {
            k: interp1d(self.log_P, self.K[k], kind="linear", bounds_error=False, fill_value="extrapolate")
            for k in range(1, 5)
        }

    def _basis_interp(self, filt, component):
        phase = self._phase_by_filter[filt]
        vals = self._basis_by_filter[filt][component]
        ph_ext = np.concatenate([phase - 1, phase, phase + 1])
        vals_ext = np.concatenate([vals, vals, vals])
        return interp1d(ph_ext, vals_ext, kind="linear", bounds_error=False, fill_value="extrapolate")

    def reconstruct(self, phase, log_period, filt):
        if filt not in self.available_filters:
            raise ValueError(f"Filter {filt!r} not in PCA_data.fits (have: {self.available_filters})")
        phase = np.atleast_1d(np.asarray(phase, dtype=float)) % 1.0
        c0 = self._basis_interp(filt, "C0")(phase)
        total = c0.copy()
        for k in range(1, 5):
            ck = self._basis_interp(filt, f"C{k}")(phase)
            Kk = float(self._K_interp[k](log_period))
            total = total + Kk * ck
        return total

    def amplitude(self, log_period, filt, n=200):
        phase = np.linspace(0, 1, n, endpoint=False)
        curve = self.reconstruct(phase, log_period, filt)
        return float(np.max(curve) - np.min(curve))

    def mean_over_phase(self, log_period, filt, n=200):
        phase = np.linspace(0, 1, n, endpoint=False)
        curve = self.reconstruct(phase, log_period, filt)
        return float(np.mean(curve))


if __name__ == "__main__":
    cat = BrasPCATemplate()
    print(f"{len(cat.available_filters)} filters available, incl. Gaia + I_Cousins/V_Johnson for OGLE comparison.")
    logP = np.log10(5.0)
    for filt in ("G_GAIA_GAIA3", "I_Cousins", "V_Johnson"):
        print(filt, "amplitude @ P=5d:", cat.amplitude(logP, filt))
