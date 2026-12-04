"""Populations: correlated samples of source parameters turned into light-curve objects.

    pop = get_population("rrl")
    sources = pop.draw(10, rng=1, b_range=(30, 90))    # list of Source objects
    sources[0].mag(mjd_array, "r")

Kinds: cep, rrl, eb, agn, star_bright, star_dim. Parent tables: ``config.SAMPLER_INPUTS`` and
``config.CATALOGS`` (scripts/query_sampler_inputs.py, scripts/build_agn_parent.py). Parameter
provenance: docs/SOURCE_NOTES_lightcurves.md. Real lensed AGN are not a population here: they are
the slsim systems in ``impostors.injection.slagn_source``.
"""
from __future__ import annotations


import numpy as np
import pandas as pd

from .config import CATALOGS, SAMPLER_INPUTS as DATA
from .sampling import ManifoldSampler
from .sources import BANDS, LAMBDA_NM, Cepheid, DRWAGN, EclipsingBinary, RRLyrae, StaticStar

MAGS = [f"{b}mag" for b in BANDS]
ZSUN = 0.0152  # PARSEC solar metallicity, the isochrones behind TRILEGAL (Bressan+2012)
TSUN = 5772.0
STAR_SPLIT_R = 20.0  # bright/dim cut. See density notes: ~1% subtraction residual reaches 5 sigma near here
STAR_BRIGHT_LIMIT_R = 17.0  # bright end of the r = 17-24 range used throughout (rates, other samplers); saturation is near r ~ 16
FALLBACKS = set()  # parent tables replaced by a stand-in this session; see load_parent


def _blackbody_ratio(band, t1, t2):
    """B_lambda(T1) / B_lambda(T2) at the band's effective wavelength."""
    x = 1.43877e7 / LAMBDA_NM[band]  # hc/k in nm K
    return np.expm1(x / t2) / np.expm1(x / t1)


def load_parent(name):
    """Parent table from query_sampler_inputs.py. If absent (Data Lab down), a stand-in built from the
    *_parent_1pct.csv.gz tables in data/inputs, flagged by FALLBACKS. Stand-ins and what they approximate are in SOURCE_NOTES."""
    path = DATA / f"{name}_sampler_input.parquet"
    if path.exists():
        return pd.read_parquet(path)
    FALLBACKS.add(name)
    if name == "rrl":
        d = pd.read_csv(CATALOGS / "rrl_parent_1pct.csv.gz")
        d["mass"] = d.m_ini  # present mass unavailable in this table
        return d
    e = pd.read_csv(CATALOGS / "eb_parent_1pct.csv.gz")
    if name == "eb":
        # Pilot table has no L or component magnitudes. Main-sequence stand-in: R ~ M^0.8, L = R^2 T^4,
        # component flux in each band ~ R^2 B_lambda(T). Wrong for evolved primaries, which are dropped.
        e = e[(e.c1_label <= 2) & (e.c2_label <= 2) & (e.c1_m_ini > 0) & (e.c2_m_ini > 0)].copy()
        for k in (1, 2):
            e[f"c{k}_mass"] = e[f"c{k}_m_ini"]
            r = e[f"c{k}_m_ini"] ** 0.8
            e[f"c{k}_logl"] = np.log10(r**2 * (10 ** e[f"c{k}_logte"] / TSUN) ** 4)
        r21 = (e.c2_m_ini / e.c1_m_ini) ** 1.6
        for b in BANDS:
            q = r21 * _blackbody_ratio(b, 10 ** e.c2_logte, 10 ** e.c1_logte)
            e[f"c3_{b}mag"] = e[f"c3_{b}mag"]
            e[f"c1_{b}mag"] = e[f"c3_{b}mag"] + 2.5 * np.log10(1 + q)
            e[f"c2_{b}mag"] = e[f"c1_{b}mag"] - 2.5 * np.log10(q)
        return e
    # allstars: combined-light photometry of the binary sample, as stand-in colors for field stars.
    d = e.rename(columns={f"c3_{b}mag": f"{b}mag" for b in BANDS}).copy()
    d["mass"], d["logte"], d["m_h"] = d.c1_m_ini, d.c1_logte, 0.0
    d["logl"], d["logg"], d["label"] = np.log10(d.c1_m_ini**3.5), 4.5, 1
    return d


def marconi_period(logl, mass, logte, z, first_overtone):
    """Marconi+2015 (ApJ 808, 50) eqs. 1-2: log P [d] from L, M, Teff, Z."""
    if first_overtone:
        return 10 ** (11.167 + 0.822 * logl - 0.56 * np.log10(mass) - 3.40 * logte + 0.013 * np.log10(z))
    return 10 ** (11.347 + 0.860 * logl - 0.58 * np.log10(mass) - 3.43 * logte + 0.024 * np.log10(z))


def marconi_strip(logl, z):
    """(log Teff of the first-overtone blue edge, of the fundamental red edge), eqs. 3-4."""
    return (-0.080 * logl - 0.012 * np.log10(z) + 3.957, -0.084 * logl - 0.012 * np.log10(z) + 3.879)


def _b_weights(galb, b_range):
    if b_range is None:
        return None
    return ((np.abs(galb) >= b_range[0]) & (np.abs(galb) < b_range[1])).astype(float)


class Population:
    kind = "?"

    def _weights(self, b_range):
        w = _b_weights(self.sampler.df.galb.to_numpy(), b_range)
        # Cepheids have none at high latitude (young disk): draw from all b rather than fail.
        return w if w is not None and w.sum() > 0 else None

    def params(self, n, rng=None, b_range=None):
        return self.sampler.sample(n, rng, self._weights(b_range))

    def draw(self, n, rng=None, b_range=None):
        rng = np.random.default_rng(rng)
        return [self.make(r, rng) for _, r in self.params(n, rng, b_range).iterrows()]

    def make(self, row, rng):
        raise NotImplementedError


class CepheidPopulation(Population):
    """Parent: data/inputs/cepheid_parent_fullsky.csv, complete over the footprint (the full-table query takes ~5.6 h,
    so m_h, mu0, av and pmode were not re-queried). pmode is assigned here: the hottest 14% of
    stars at each logL are first-overtone, the fraction in Dal Tio+2022 (990 of 7129 pulsators)."""
    kind = "cep"

    def __init__(self):
        d = pd.read_csv(CATALOGS / "cepheid_parent_fullsky.csv")
        d = d[(d.period0 > 0) & (d.period0 < 100) & (d.gc != 5)].copy()
        fit = np.polyval(np.polyfit(d.logl, d.logte, 1), d.logl)
        d["pmode"] = (d.logte - fit > np.quantile(d.logte - fit, 0.86)).astype(int)
        cols = ["period0", "m_ini", "logl", "logte", "gall", "galb"] + MAGS
        self.sampler = ManifoldSampler(d, cols, copy_cols=("gc", "pmode", "label", "period1"), log_cols=("period0", "m_ini"),
                                       match_cols=["period0", "m_ini", "logl", "logte", "rmag"])

    def make(self, r, rng):
        fo = int(r.pmode) == 1 and r.period1 > 0
        # Period ratio kept from the base row: period1 is a copied column, period0 interpolated.
        p = {"period_d": float(r.period1 if fo else r.period0), "period_f_d": float(r.period0), "pmode": int(fo), "gc": int(r.gc),
             **{k: float(r[k]) for k in ("m_ini", "logl", "logte", "galb")}}
        return Cepheid({b: r[f"{b}mag"] for b in BANDS}, p, rng.uniform())


class RRLPopulation(Population):
    """LSST-SIM has horizontal-branch stars but no RR Lyrae flag or periods. Stars are kept if
    inside the Marconi+2015 instability strip for their L and Z, and get a period from eqs. 1-2."""
    kind = "rrl"

    def __init__(self):
        d = load_parent("rrl")
        d = d[d.gc != 5].copy()
        d["z_met"] = ZSUN * 10 ** d.m_h
        blue, red = marconi_strip(d.logl, d.z_met)
        self.n_parent, d = len(d), d[(d.logte <= blue) & (d.logte >= red)].copy()
        self.f_in_strip = len(d) / self.n_parent
        # Mode boundary inside the strip: the overlap region is hysteretic in the models, so it is
        # set to reproduce the observed Sesar+2010 RRc fraction (22%).
        blue, red = marconi_strip(d.logl, d.z_met)
        self.fo_boundary = float(np.quantile((d.logte - red) / (blue - red), 0.78))
        cols = ["m_ini", "mass", "logl", "logte", "logg", "m_h", "logage", "mu0", "av", "gall", "galb"] + MAGS
        self.sampler = ManifoldSampler(d, cols, copy_cols=("gc", "label"), log_cols=("mass",),
                                       match_cols=["mass", "logl", "logte", "m_h", "mu0", "av", "rmag", "gmag"], k=6)

    def make(self, r, rng):
        z = ZSUN * 10 ** r.m_h
        blue, red = marconi_strip(r.logl, z)
        frac = (r.logte - red) / (blue - red)
        fo = frac > self.fo_boundary  # bluer: first overtone (RRc); redder: fundamental (RRab)
        P = float(marconi_period(r.logl, r.mass, r.logte, z, fo))
        p = {"period_d": P, "rr_type": "c" if fo else "ab", "strip_frac": float(frac), "gc": int(r.gc),
             **{k: float(r[k]) for k in ("mass", "logl", "logte", "m_h", "mu0", "av", "galb")}}
        return RRLyrae({b: r[f"{b}mag"] for b in BANDS}, p, rng.uniform(), rng)


class EBPopulation(Population):
    kind = "eb"

    def __init__(self):
        d = load_parent("eb")
        d = d[d.gc != 5].copy()
        for c in ("delta_r1", "delta_r2"):
            d[c] = pd.to_numeric(d[c], errors="coerce")
        d["r1_rsun"] = np.sqrt(10 ** d.c1_logl) / (10 ** d.c1_logte / TSUN) ** 2
        d["r2_rsun"] = np.sqrt(10 ** d.c2_logl) / (10 ** d.c2_logte / TSUN) ** 2
        self.stats = {"parent": len(d), "delta_r1_placeholder": int((d.delta_r1 >= 99).sum())}
        # delta_r1 = 99.99 and delta_r2 = 100 are placeholders on ordinary detached systems (a/(R1+R2) ~ 8,
        # median), so catalog depths are not used as a selection: depth comes from the geometry.
        # Require a physical, detached orbit with two finite-size stars (drops WD/compact R ~ 0).
        det = (d.a * (1 - d.e) > d.r1_rsun + d.r2_rsun) & (d.r1_rsun > 0.01) & (d.r2_rsun > 0.01) & d.c1_logl.notna() & d.c2_logl.notna()
        self.stats["detached"] = int(det.sum())
        d = d[det].copy()
        d["period_d"] = d.p * 365.25  # the p column is in years: Kepler with a, M gives P_K/p = 1.00
        cols = ["period_d", "a", "e", "i", "r1_rsun", "r2_rsun", "c1_mass", "c2_mass", "c1_logte", "c2_logte", "mu0", "av",
                "gall", "galb"] + [f"c{k}_{b}mag" for k in (1, 2, 3) for b in BANDS]
        self.sampler = ManifoldSampler(d, cols, copy_cols=("gc",), log_cols=("period_d", "a", "r1_rsun", "r2_rsun"),
                                       match_cols=["period_d", "a", "e", "i", "r1_rsun", "r2_rsun", "c1_mass", "c2_mass", "mu0", "av", "c3_rmag", "c3_gmag"], k=6)

    def make(self, r, rng):
        # a is interpolated with P, so keep Kepler consistency by construction of the neighbors,
        # and require the sampled orbit to stay detached (rare neighbors can break it).
        a = max(float(r.a), 1.01 * (r.r1_rsun + r.r2_rsun) / max(1 - r.e, 1e-3))
        p = {"period_d": float(r.period_d), "a_rsun": a, "e": float(r.e), "inc_deg": float(r.i),
             "r1_rsun": float(r.r1_rsun), "r2_rsun": float(r.r2_rsun), "c1_mass": float(r.c1_mass), "c2_mass": float(r.c2_mass),
             "gc": int(r.gc), "galb": float(r.galb)}
        return EclipsingBinary({b: r[f"c3_{b}mag"] for b in BANDS}, p, {b: r[f"c1_{b}mag"] for b in BANDS},
                               {b: r[f"c2_{b}mag"] for b in BANDS}, rng.uniform(), rng.uniform(0, 2 * np.pi))


class StarPopulation(Population):
    """Ordinary non-varying stars. ``variable`` stars are a tiny fraction and are not removed."""

    def __init__(self, kind):
        self.kind = kind
        r_lo, r_hi = (STAR_BRIGHT_LIMIT_R, STAR_SPLIT_R) if kind == "star_bright" else (STAR_SPLIT_R, 24.0)
        d = load_parent("allstars")
        d = d[(d.rmag >= r_lo) & (d.rmag < r_hi) & (d.gc != 5)].copy()
        cols = ["mass", "logl", "logte", "logg", "m_h", "mu0", "av", "gall", "galb"] + MAGS
        # A plain bootstrap is enough here (and the parent is large): k small keeps memory low.
        self.sampler = ManifoldSampler(d.sample(min(len(d), 200000), random_state=0), cols, copy_cols=("gc", "label"),
                                       match_cols=["logl", "logte", "m_h", "mu0", "av", "rmag", "gmag"], k=5)

    def make(self, r, rng):
        return StaticStar({b: r[f"{b}mag"] for b in BANDS}, {"gc": int(r.gc), "logte": float(r.logte), "galb": float(r.galb)})


class AGNPopulation(Population):
    """slsim QLF + qsogen colors, r counts reweighted to Shen+20 (scripts/rates/2_agn_density.py), M_i < -20.
    SF_inf, tau, M_BH from MacLeod+2010 (the multivariate Gaussian slsim ships) given M_i, z."""
    kind = "agn"

    def __init__(self):
        from .macleod import sample_sf_tau_mvn

        self._sf = sample_sf_tau_mvn
        d = pd.read_parquet(DATA / "agn_parent.parquet")
        rename = {f"ps_mag_{b}": f"{b}mag" for b in BANDS}
        d = d.rename(columns=rename)
        d = d[(d.M_i < -20) & (d.rmag > 17) & (d.rmag < 24)].dropna(subset=MAGS).reset_index(drop=True)
        self.sampler = ManifoldSampler(d, ["z", "M_i"] + MAGS, match_cols=["z", "M_i", "rmag"], k=8)
        self.base_w = shen_weights(self.sampler.df.rmag.to_numpy())

    def params(self, n, rng=None, b_range=None):
        return self.sampler.sample(n, rng, self.base_w)

    def make(self, r, rng):
        s = self._sf(np.array([r.M_i]), np.array([r.z]), rng)
        # i-band SF_inf scaled by observed wavelength: redshift cancels in the rest-frame ratio.
        p = {"z": float(r.z), "M_i": float(r.M_i), "log_mbh": float(s["log_mbh"][0]),
             "tau_obs_d": float(10 ** s["log_tau"][0] * (1 + r.z))}
        for b in BANDS:
            p[f"sf_inf_{b}"] = float(10 ** s["log_sf_inf"][0] * (LAMBDA_NM[b] / LAMBDA_NM["i"]) ** -0.479)
        return DRWAGN({b: r[f"{b}mag"] for b in BANDS}, p, int(rng.integers(2**31)))


def shen_weights(rmag):
    """Weight parent AGN so dN/dr follows Shen+20 (Rubin MAF QSONumberCountsMetric tables)."""
    from .qso_counts import qso_counts

    cum, _ = qso_counts("r")
    edges = np.arange(17, 24.01, 0.5)
    target = np.diff(cum(edges))
    have, _ = np.histogram(rmag, edges)
    ratio = np.where(have > 0, target / np.maximum(have, 1), 0.0)
    return np.clip(ratio[np.clip(np.digitize(rmag, edges) - 1, 0, len(ratio) - 1)], 0, None)


_CACHE = {}
_CLASSES = {"cep": CepheidPopulation, "rrl": RRLPopulation, "eb": EBPopulation, "agn": AGNPopulation,
            "star_bright": lambda: StarPopulation("star_bright"), "star_dim": lambda: StarPopulation("star_dim")}


def get_population(kind):
    if kind not in _CACHE:
        _CACHE[kind] = _CLASSES[kind]()
    return _CACHE[kind]
