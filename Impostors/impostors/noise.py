"""Catalog-level LSST per-visit photometric noise. LSST-SIM DR2 magnitudes are noiseless.

Used only for catalog-level light curves. Pixel injection needs none of this: the real visit
image carries the sky and read noise, and VisitInjectTask (add_noise=True) adds the injected
source's own Poisson noise and variance.

Model: LSST overview (Ivezic+2019, eq. 5), with per-visit m5 taken from OpSim:
  sigma_rand^2 = (0.04 - gamma) x + gamma x^2 [mag^2],  x = 10^(0.4 (m - m5)),  gamma = 0.039
  sigma^2 = sigma_rand^2 + sigma_sys^2,  sigma_sys = 0.005 mag
For a difference image, the template contributes in quadrature; a Y1 template of N visits has
m5 + 1.25 log10(N) and adds little at N >= 10.
"""
from __future__ import annotations

import numpy as np

GAMMA, SIGMA_SYS = 0.039, 0.005


def sigma_mag(mag, m5):
    x = 10 ** (0.4 * (np.asarray(mag, dtype=float) - np.asarray(m5, dtype=float)))
    return np.sqrt((0.04 - GAMMA) * x + GAMMA * x**2 + SIGMA_SYS**2)


def add_noise(mag, m5, rng):
    """Noise is Gaussian in flux, so faint points scatter realistically and non-detections stay finite."""
    rng = np.random.default_rng(rng)
    sig = sigma_mag(mag, m5)
    f = 10 ** (-0.4 * np.asarray(mag))
    f_obs = f * (1 + sig * np.log(10) / 2.5 * rng.standard_normal(np.shape(f)))
    return f_obs, f * sig * np.log(10) / 2.5
