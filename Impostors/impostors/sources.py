"""Light-curve models for sampled sources. One interface: ``mag(mjd, band)`` and ``mean_mag(band)``.

All curves are noise-free. Noise comes from the real image in pixel injection, and from
``noise.py`` in catalog-level studies. See SOURCE_NOTES.md for what each model does and does not do.
"""
from __future__ import annotations

import gzip
import sys
import tarfile
from pathlib import Path

import numpy as np
from scipy.interpolate import interp1d

from .config import SESAR_TEMPLATES
from .bras_pca import BrasPCATemplate

BANDS = ("u", "g", "r", "i", "z", "y")
# LSST effective wavelengths [nm]; slsim/speclite lsst2023 values.
LAMBDA_NM = {"u": 367.1, "g": 482.5, "r": 622.2, "i": 754.5, "z": 869.1, "y": 971.0}


def _flux(mag):
    return 10 ** (-0.4 * np.asarray(mag, dtype=float))


class Source:
    kind = "SRC"

    def __init__(self, mean_mags: dict, params: dict | None = None):
        self.mean_mags = {b: float(mean_mags[b]) for b in BANDS}
        self.params = dict(params or {})

    def mean_mag(self, band):
        return self.mean_mags[band]

    def mag(self, mjd, band):
        raise NotImplementedError

    def template_mag(self, band, mjd=None):
        """Magnitude the source has in a coadd template: flux mean over ``mjd``, or a long-term
        mean. Flux-averaged because a coadd averages flux, not magnitude."""
        if mjd is None:
            mjd = np.linspace(60000, 60000 + 1000, 2000)
        return float(-2.5 * np.log10(np.mean(_flux(self.mag(mjd, band)))))


class StaticStar(Source):
    kind = "STAR"

    def mag(self, mjd, band):
        return np.full(np.shape(mjd), self.mean_mags[band])

    def template_mag(self, band, mjd=None):
        return self.mean_mags[band]


class Cepheid(Source):
    """TRILEGAL period + photometry, Bras+2025 PCA shape at each band's effective wavelength.

    The PCA file has no ugrizy filters. Each band's phased curve is interpolated in wavelength
    between the Johnson/Cousins PCA curves, so amplitude and phase lag both vary with band.
    u has no blueward anchor and reuses B (flagged in SOURCE_NOTES). First-overtone stars
    (pmode = 1) use period1 with a 0.5-times-scaled shape, a stand-in: Bras+2025 is F-mode only.
    """
    kind = "CEP"
    _pca = None
    ANCHORS = [("B_GCPD_Johnson", 442.0), ("V_Johnson", 551.0), ("R_Johnson", 694.0),
               ("I_Cousins", 806.0), ("J_2MASS", 1235.0)]

    def __init__(self, mean_mags, params, phase0):
        super().__init__(mean_mags, params)
        Cepheid._pca = Cepheid._pca or BrasPCATemplate()
        self.period = float(params["period_d"])
        self.phase0 = float(phase0)
        self.scale = 0.5 if params.get("pmode", 0) == 1 else 1.0
        lp = np.log10(params.get("period_f_d", self.period))
        self.logP = float(np.clip(lp, Cepheid._pca.log_P.min(), Cepheid._pca.log_P.max()))
        grid = np.linspace(0, 1, 200, endpoint=False)
        self._ph = np.r_[grid, 1.0]
        shape = np.array([self._pca.reconstruct(grid, self.logP, f) - self._pca.mean_over_phase(self.logP, f)
                          for f, _ in self.ANCHORS])
        lam = np.array([l for _, l in self.ANCHORS])
        self._shape = {}
        for b in BANDS:
            w = np.interp(LAMBDA_NM[b], lam, np.arange(len(lam)))
            k = min(int(w), len(lam) - 2)
            s = (1 - (w - k)) * shape[k] + (w - k) * shape[k + 1]
            self._shape[b] = self.scale * np.r_[s, s[0]]

    def amplitude(self, band):
        return float(np.ptp(self._shape[band]))

    def mag(self, mjd, band):
        ph = (np.asarray(mjd, dtype=float) / self.period + self.phase0) % 1.0
        return self.mean_mags[band] + np.interp(ph, self._ph, self._shape[band])


class SesarTemplates:
    """Sesar+2010 ugriz templates. T is magnitude-like: T = 0 at maximum light, and
    m(phase) = m0 + A T(phase) (slow fading over ~0.8 of a cycle, fast rise, as RRab do)."""
    _inst = None

    def __init__(self):
        d = SESAR_TEMPLATES
        with gzip.open(d / "table2.dat.gz", "rt") as f:
            rows = [ln.split() for ln in f if not ln.startswith("#") and ln.strip()]
        names = "id type P uA u0 uE uT gA g0 gE gT rA r0 rE rT iA i0 iE iT zA z0 zE zT".split()
        self.rows = [dict(zip(names, r)) for r in rows]
        self.type = np.array([r["type"] for r in self.rows])
        self.P = np.array([float(r["P"]) for r in self.rows])
        self.tmpl = {}
        with tarfile.open(d / "RRLyr_ugriz_templates.tar.gz") as tar:
            for m in tar.getmembers():
                if m.isfile():
                    a = np.loadtxt(tar.extractfile(m))
                    self.tmpl[Path(m.name).stem] = (a[:, 0], a[:, 1])

    @classmethod
    def get(cls):
        cls._inst = cls._inst or cls()
        return cls._inst

    def match(self, period, rr_type, rng, k=8):
        """A real star of this subtype among the k nearest in log P: keeps the Bailey scatter."""
        idx = np.where(self.type == rr_type)[0]
        near = idx[np.argsort(np.abs(np.log10(self.P[idx]) - np.log10(period)))[:k]]
        return self.rows[int(rng.choice(near))]


class RRLyrae(Source):
    """Period from the Marconi+2015 pulsation relation (see populations.py), amplitude and
    per-band template from a Sesar+2010 star of matched period and subtype. y has no template:
    it uses z with 0.9 times the z amplitude (a stand-in, RRL amplitude declines to the red)."""
    kind = "RRL"

    def __init__(self, mean_mags, params, phase0, rng):
        super().__init__(mean_mags, params)
        s = SesarTemplates.get()
        self.period, self.phase0 = float(params["period_d"]), float(phase0)
        m = s.match(self.period, params["rr_type"], rng)
        self._ph, self._T, self.amps = {}, {}, {}
        for b in BANDS:
            src = "z" if b == "y" else b
            A = float(m[f"{src}A"]) * (0.9 if b == "y" else 1.0)
            ph, T = s.tmpl[f"{m[f'{src}T']}{src}"]
            self.amps[b] = A
            self._ph[b], self._T[b] = ph, T - np.trapezoid(T, ph) / np.ptp(ph)
        self.params.update(sesar_id=int(m["id"]), amp_r=self.amps["r"])

    def amplitude(self, band):
        return self.amps[band]

    def mag(self, mjd, band):
        ph = (np.asarray(mjd, dtype=float) / self.period + self.phase0) % 1.0
        return self.mean_mags[band] + self.amps[band] * np.interp(ph, self._ph[band], self._T[band])


def _circle_overlap(d, r1, r2):
    """Overlap area of circles radius r1, r2 at center separation d (vectorized)."""
    d = np.asarray(d, dtype=float)
    out = np.zeros_like(d)
    inside = d <= np.abs(r1 - r2)
    out[inside] = np.pi * min(r1, r2) ** 2
    part = (d > np.abs(r1 - r2)) & (d < r1 + r2)
    dp = d[part]
    a1 = r1**2 * np.arccos(np.clip((dp**2 + r1**2 - r2**2) / (2 * dp * r1), -1, 1))
    a2 = r2**2 * np.arccos(np.clip((dp**2 + r2**2 - r1**2) / (2 * dp * r2), -1, 1))
    tri = 0.5 * np.sqrt(np.clip((-dp + r1 + r2) * (dp + r1 - r2) * (dp - r1 + r2) * (dp + r1 + r2), 0, None))
    out[part] = a1 + a2 - tri
    return out


class EclipsingBinary(Source):
    """Eccentric-orbit, two-uniform-sphere eclipses, using TRILEGAL's own a, e, i, R (from L, Teff)
    and per-band component magnitudes, so depth vs band comes from the catalog's component colors.

    Same assumptions as TRILEGAL's SynthEc (spheres, no reflection, unresolved). No limb
    darkening or ellipsoidal variation. Valid for detached systems only (a(1-e) > R1 + R2);
    populations.py drops contact systems. Replaces v4's analytic_eclipse_lightcurve, which
    used a linear ramp in separation and ignored eccentricity.
    """
    kind = "EB"

    def __init__(self, mean_mags, params, comp1, comp2, phase0, omega):
        super().__init__(mean_mags, params)
        self.P = float(params["period_d"])
        self.a, self.e = float(params["a_rsun"]), float(params["e"])
        self.inc = np.radians(float(params["inc_deg"]))
        self.r1, self.r2 = float(params["r1_rsun"]), float(params["r2_rsun"])
        self.phase0, self.omega = float(phase0), float(omega)
        self.f1 = {b: _flux(comp1[b]) for b in BANDS}
        self.f2 = {b: _flux(comp2[b]) for b in BANDS}

    def _kepler(self, M):
        E = M + self.e * np.sin(M)
        for _ in range(12):
            E = E - (E - self.e * np.sin(E) - M) / (1 - self.e * np.cos(E))
        return E

    def _occulted(self, mjd):
        """Fractions of star 1 and star 2 hidden at each time."""
        M = 2 * np.pi * ((np.asarray(mjd, dtype=float) / self.P + self.phase0) % 1.0)
        E = self._kepler(M)
        nu = 2 * np.arctan2(np.sqrt(1 + self.e) * np.sin(E / 2), np.sqrt(1 - self.e) * np.cos(E / 2))
        r = self.a * (1 - self.e * np.cos(E))
        s = np.sin(nu + self.omega)
        sep = r * np.sqrt(np.clip(1 - (np.sin(self.inc) * s) ** 2, 0, None))
        over = _circle_overlap(sep, self.r1, self.r2)
        star2_in_front = s > 0
        return (np.where(star2_in_front, over / (np.pi * self.r1**2), 0.0),
                np.where(star2_in_front, 0.0, over / (np.pi * self.r2**2)))

    def mag(self, mjd, band):
        h1, h2 = self._occulted(mjd)
        f1, f2 = self.f1[band], self.f2[band]
        return self.mean_mags[band] - 2.5 * np.log10((f1 * (1 - h1) + f2 * (1 - h2)) / (f1 + f2))

    def max_depth(self, band, n=20000):
        t = np.linspace(0, self.P, n, endpoint=False)
        return float(self.mag(t, band).max() - self.mean_mags[band])


class DRWAGN(Source):
    """Damped random walk: one driver per AGN, scaled to each band with SF_inf(band).

    tau and SF are MacLeod+2010 (populations.py), tau is stretched by (1+z). There are no
    inter-band lags: the v2 lamppost backend has them at ~10 s per object, too slow for grids.
    Realizations are deterministic in ``seed``, so every grid instance has the same curve.
    ``delays`` lets the lensed images read one driver at shifted times.
    """
    kind = "AGN"
    T0, T1 = 59500.0, 64500.0  # covers any LSST epoch; driver is sampled daily

    def __init__(self, mean_mags, params, seed):
        super().__init__(mean_mags, params)
        self.tau = float(params["tau_obs_d"])
        self.sf = {b: float(params[f"sf_inf_{b}"]) for b in BANDS}
        self.seed = int(seed)
        self._x = None

    def _driver(self):
        if self._x is None:
            rng = np.random.default_rng(self.seed)
            n = int(self.T1 - self.T0) + 1
            rho = np.exp(-1.0 / self.tau)
            eps = rng.standard_normal(n)
            x = np.empty(n)
            x[0] = eps[0]
            s = np.sqrt(1 - rho**2)
            for i in range(1, n):
                x[i] = rho * x[i - 1] + s * eps[i]
            self._x = x
        return self._x

    def unit_signal(self, mjd):
        """Zero-mean, unit-variance driver at observer-frame times."""
        return np.interp(mjd, self.T0 + np.arange(len(self._driver())), self._driver())

    def mag(self, mjd, band):
        # Stationary rms of a DRW is SF_inf / sqrt(2).
        return self.mean_mags[band] + self.sf[band] / np.sqrt(2) * self.unit_signal(mjd)
