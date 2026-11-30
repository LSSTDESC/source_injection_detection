"""Epochs: which simulated LSST visit does each real visit image stand in for?

DP1 ECDFS spans ~32 days in 21 nights, and DP2's Butler serves no visit images, so real image
timestamps cannot give a realistic light-curve sampling. Instead the real image supplies pixels
(noise, PSF, WCS, sky) and OpSim supplies the time: each OpSim visit covering the field is
assigned a real visit image in the same band, matched on seeing rank. The source magnitude in
that image is the light curve evaluated at the OpSim MJD.
"""
from __future__ import annotations

import sqlite3

import numpy as np
import pandas as pd

from ..config import OPSIM_DB as OPSIM
FOV_RADIUS_DEG = 1.75


def opsim_visits(ra, dec, years=1.0, opsim_path=OPSIM, wfd_only=True) -> pd.DataFrame:
    """All baseline visits within the focal plane of (ra, dec) in the first ``years`` years."""
    con = sqlite3.connect(f"file:{opsim_path}?mode=ro", uri=True)
    t0 = con.execute("SELECT MIN(observationStartMJD) FROM observations").fetchone()[0]
    pad = FOV_RADIUS_DEG
    d = pd.read_sql_query(
        "SELECT observationId, observationStartMJD AS mjd, band, fieldRA, fieldDec, seeingFwhmEff, "
        "fiveSigmaDepth, skyBrightness, airmass, night, scheduler_note FROM observations "
        f"WHERE fieldDec BETWEEN {dec - pad} AND {dec + pad} AND observationStartMJD < {t0 + 365.25 * years}", con)
    con.close()
    r1, d1, r2, d2 = map(np.radians, (ra, dec, d.fieldRA.to_numpy(), d.fieldDec.to_numpy()))
    sep = np.degrees(2 * np.arcsin(np.sqrt(np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2)))
    d = d[sep <= FOV_RADIUS_DEG]
    if wfd_only:
        # Deep-drilling sequences would otherwise inflate the count at DDF positions such as ECDFS.
        d = d[~d.scheduler_note.fillna("").str.contains("DD")]
    return d.sort_values("mjd").reset_index(drop=True)


def assign_epochs(real: pd.DataFrame, sim: pd.DataFrame, rng=None, max_per_band=None) -> pd.DataFrame:
    """Assign each simulated visit a distinct real image in its band, matched on seeing rank.

    :param real: columns visit, detector, band, seeing (arcsec), one row per (visit, detector)
    :param sim: output of :func:`opsim_visits`
    :param max_per_band: optional dict of band -> maximum epochs, spread evenly in time, for pilots
    :return: one row per epoch: visit, detector, band, mjd (simulated), and provenance columns.
        If a band has fewer real images than epochs, images are reused (``reused`` is True), since
        the source magnitude still differs. If it has more, the extras are not used.
    """
    rng = np.random.default_rng(rng)
    out = []
    for band, s in sim.groupby("band"):
        r = real[real.band == band]
        if len(r) == 0:
            continue
        s = s.reset_index(drop=True)
        if max_per_band and band in max_per_band and len(s) > max_per_band[band]:
            s = s.iloc[np.linspace(0, len(s) - 1, max_per_band[band]).astype(int)].reset_index(drop=True)
        # Quantile match: the q-th best-seeing OpSim visit gets the q-th best-seeing real image.
        r = r.sort_values("seeing").reset_index(drop=True)
        q = (s.seeingFwhmEff.rank(method="first").to_numpy() - 0.5) / len(s)
        if len(r) >= len(s):
            pick = _distinct(np.floor(q * len(r)).astype(int), len(r))
            reused = np.zeros(len(s), dtype=bool)
        else:
            pick = np.floor(q * len(r)).astype(int)
            reused = np.ones(len(s), dtype=bool)
        row = r.iloc[pick].reset_index(drop=True)
        row["mjd"] = s.mjd.to_numpy()
        row["opsim_id"] = s.observationId.to_numpy()
        row["opsim_seeing"] = s.seeingFwhmEff.to_numpy()
        row["opsim_m5"] = s.fiveSigmaDepth.to_numpy()
        row["reused"] = reused
        out.append(row)
    return pd.concat(out, ignore_index=True).sort_values("mjd").reset_index(drop=True)


def _distinct(idx, n):
    """Nudge sorted-rank picks so no real image is used twice."""
    order = np.argsort(idx)
    used = idx[order].copy()
    for i in range(1, len(used)):
        used[i] = max(used[i], used[i - 1] + 1)
    over = used[-1] - (n - 1)
    if over > 0:
        used = np.minimum(used, n - 1 - np.arange(len(used))[::-1])
    out = np.empty_like(idx)
    out[order] = used
    return out
