"""Catalog-level light-curve features for impostor vs lensed-AGN studies (Second Pass candidates).

From the catalog-level feature study of 2026-11-02. ``lc_features`` takes one object's
multiband flux time series (any flux unit) and returns a dict of features, including the ones that
ranked best on 2026-11-02: ``von_neumann``, ``sf_ratio_long_short``, per-band ``std_mag``.
"""
import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle

BANDS = "ugrizy"


def lc_features(mjd, band, flux, err):
    """Engineered features from one object's multiband flux time series. Flux units are arbitrary."""
    f = {}
    norm = np.full(len(flux), np.nan)
    for b in BANDS:
        s = band == b
        n = int(s.sum())
        f[f"n_{b}"] = n
        if n < 5:
            continue
        x, e = flux[s], err[s]
        w = 1 / e**2
        mu = np.sum(w * x) / np.sum(w)
        norm[s] = (x - mu) / e
        mag = -2.5 * np.log10(np.clip(x, 1e-3 * np.abs(mu), None))
        f[f"std_mag_{b}"] = np.std(mag)
        f[f"mad_mag_{b}"] = 1.4826 * np.median(np.abs(mag - np.median(mag)))
        f[f"amp90_mag_{b}"] = np.percentile(mag, 95) - np.percentile(mag, 5)
        f[f"chi2red_{b}"] = np.sum(((x - mu) / e) ** 2) / (n - 1)
        f[f"nxs_{b}"] = (np.var(x, ddof=1) - np.mean(e**2)) / mu**2
        f[f"skew_{b}"] = pd.Series((x - mu) / np.std(x)).skew()
        f[f"kurt_{b}"] = pd.Series((x - mu) / np.std(x)).kurt()
    ok = np.isfinite(norm)
    z, t = norm[ok], mjd[ok]
    order = np.argsort(t)
    z, t = z[order], t[order]
    if len(z) < 10:
        return f
    bo = band[ok][order]
    f["chi2red_all"] = np.mean(z**2)
    f["frac_gt3sig"] = np.mean(np.abs(z) > 3)
    f["von_neumann"] = np.mean(np.diff(z) ** 2) / max(np.var(z), 1e-9)
    f["skew_all"], f["kurt_all"] = pd.Series(z).skew(), pd.Series(z).kurt()
    f["trend_per_yr"] = np.polyfit(t - t.mean(), z, 1)[0] * 365.25
    # Stetson J over consecutive visits within 1 day
    dt = np.diff(t)
    close = dt < 1.0
    f["stetson_j"] = np.mean(np.sign(z[:-1][close] * z[1:][close]) * np.sqrt(np.abs(z[:-1][close] * z[1:][close]))) if close.sum() > 2 else 0.0
    # Periodicity on all bands, standardized per band: strong for periodic stars, weak for DRW
    freq = np.linspace(1 / 300, 1 / 0.1, 8000)
    pw = LombScargle(t, z).power(freq, method="fast")
    k = int(np.argmax(pw))
    f["ls_power"], f["ls_log_period"] = pw[k], np.log10(1 / freq[k])
    top = np.partition(pw, -20)[-20:]
    f["ls_contrast"] = pw[k] / np.median(pw)
    f["ls_top20_frac"] = top.sum() / pw.sum()
    # Structure function over all same-band pairs in r, i, or both
    sb = np.isin(bo, ["r", "i"])
    if sb.sum() > 8:
        ts, zs, bb = t[sb], z[sb], bo[sb]
        i, j = np.triu_indices(len(ts), 1)
        same = bb[i] == bb[j]
        lag, d2 = (ts[j] - ts[i])[same], ((zs[j] - zs[i]) ** 2)[same]
        for name, lo, hi in (("sf_short", 0.0, 3.0), ("sf_mid", 3.0, 30.0), ("sf_long", 30.0, 400.0)):
            s = (lag >= lo) & (lag < hi)
            f[name] = np.mean(d2[s]) if s.sum() >= 3 else np.nan
        if np.isfinite(f.get("sf_short", np.nan)) and np.isfinite(f.get("sf_long", np.nan)):
            f["sf_ratio_long_short"] = f["sf_long"] / max(f["sf_short"], 1e-3)
    # Inter-band behavior: correlation and slope of normalized fluxes for pairs within 3 d
    for b1, b2 in (("g", "r"), ("r", "i"), ("g", "i"), ("i", "z")):
        i1, i2 = np.where(band == b1)[0], np.where(band == b2)[0]
        if len(i1) < 5 or len(i2) < 5:
            continue
        ta, tb = mjd[i2], mjd[i1]
        o = np.argsort(ta)
        ta_s = ta[o]
        p = np.clip(np.searchsorted(ta_s, tb), 1, len(ta_s) - 1)
        near = np.where(np.abs(ta_s[p - 1] - tb) < np.abs(ta_s[p] - tb), p - 1, p)
        keep = np.abs(ta_s[near] - tb) < 3
        if keep.sum() < 5:
            continue
        xa = flux[i1][keep] / np.median(flux[i1])
        xb = flux[i2][o][near][keep] / np.median(flux[i2])
        f[f"corr_{b1}{b2}"] = np.corrcoef(xa, xb)[0, 1]
        # Bluer when brighter: magnitude slope of the color with the mean magnitude
        ma, mb = -2.5 * np.log10(np.clip(xa, 1e-3, None)), -2.5 * np.log10(np.clip(xb, 1e-3, None))
        f[f"bwb_{b1}{b2}"] = np.polyfit(0.5 * (ma + mb), ma - mb, 1)[0]
    amp = {b: f.get(f"std_mag_{b}", np.nan) for b in BANDS}
    f["amp_ratio_gi"] = amp["g"] / amp["i"] if amp["i"] > 0 else np.nan
    f["amp_ratio_ri"] = amp["r"] / amp["i"] if amp["i"] > 0 else np.nan
    f["amp_ratio_uz"] = amp["u"] / amp["z"] if amp["z"] > 0 else np.nan
    return f
