"""Validate correlated sampling and the light-curve models. Writes figures/validation/, validation.txt there,
and data/inputs/eb_model_depth_fractions.csv (read by scripts/rates/5_pair_rates.py).

Checks: real-vs-sampled classifier AUC per population; RR Lyrae periods vs Sesar+2010; EB model
depth vs TRILEGAL delta_r1; Cepheid amplitude vs OGLE; AGN SF/tau (vs the lensed-AGN forecast catalog if config.LENSED_AGN_CATALOG exists).
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))  # the Impostors/ folder
from impostors import config  # noqa: E402
from impostors.populations import get_population, marconi_period  # noqa: E402
from impostors.sampling import two_sample_auc  # noqa: E402
from impostors.sources import SesarTemplates  # noqa: E402

FIG = config.FIGURES / "validation"
FIG.mkdir(parents=True, exist_ok=True)
log = open(FIG / "validation.txt", "w")


def say(*a):
    print(*a)
    print(*a, file=log, flush=True)


rng = np.random.default_rng(3)
pop = {k: get_population(k) for k in ("cep", "rrl", "eb", "agn", "star_bright", "star_dim")}

say("# Real-vs-sampled classifier AUC (0.5 = indistinguishable).")
for k, p in pop.items():
    s = p.sampler.sample(min(20000, len(p.sampler) * 2), rng)
    cols = [c for c in p.sampler.cols if c not in ("gall", "galb")]
    real = p.sampler.df.copy()
    auc = two_sample_auc(real, s, cols)
    # Catalog columns sit on discrete grids (mu0, m_h, logl), which interpolated rows do not, so a tree can
    # pick off grid values. Jitter both sides by 2% of each column's sigma to test the joint structure.
    j = [t[cols] + rng.normal(0, 1, (len(t), len(cols))) * 0.02 * real[cols].std().to_numpy() for t in (real, s)]
    say(f"{k:12s} N_parent={len(p.sampler):6d}  AUC={auc:.3f}  jittered AUC={two_sample_auc(j[0], j[1], cols):.3f}  "
        f"max|corr diff|={(real[cols].corr() - s[cols].corr()).abs().max().max():.3f}")
say("EB selection counts:", pop["eb"].stats)
say(f"RRL: {pop['rrl'].f_in_strip:.1%} of the LSST-SIM selection is inside the Marconi+2015 strip ({pop['rrl'].n_parent} parent)")

# Correlations: parent vs sampled
fig, axes = plt.subplots(2, 3, figsize=(13, 7.5))
pairs = [("cep", "period0", "logl", True), ("cep", "logte", "logl", False), ("rrl", "logte", "logl", False),
         ("rrl", "m_h", "mass", False), ("eb", "period_d", "a", True), ("star_dim", "logte", "logl", False)]
for ax, (k, x, y, lg) in zip(axes.flat, pairs):
    p = pop[k]
    s = p.sampler.sample(min(4000, len(p.sampler)), rng)
    d = p.sampler.df.sample(min(4000, len(p.sampler)), random_state=0)
    f = (lambda v: np.log10(v)) if lg else (lambda v: v)
    ax.scatter(f(d[x]), f(d[y]) if lg else d[y], s=2, c="#5f5e58", alpha=0.4, label="catalog")
    ax.scatter(f(s[x]), f(s[y]) if lg else s[y], s=2, c="#eb6834", alpha=0.4, label="sampled")
    ax.set(xlabel=("log " if lg else "") + x, ylabel=("log " if lg else "") + y, title=k)
    ax.legend(frameon=False, markerscale=4, fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "sampler_correlations.png", dpi=140)

# RR Lyrae periods and Bailey diagram
srcs = pop["rrl"].draw(1500, rng, b_range=(20, 90))
P = np.array([s.params["period_d"] for s in srcs])
ty = np.array([s.params["rr_type"] for s in srcs])
A = np.array([s.amplitude("r") for s in srcs])
ses = SesarTemplates.get()
say(f"RRL periods: model RRab median {np.median(P[ty == 'ab']):.3f} d, RRc {np.median(P[ty == 'c']):.3f} d, c fraction {np.mean(ty == 'c'):.2f}")
say(f"          Sesar+10 RRab median {np.median(ses.P[ses.type == 'ab']):.3f} d, RRc {np.median(ses.P[ses.type == 'c']):.3f} d, c fraction {np.mean(ses.type == 'c'):.2f}")
fig, axes = plt.subplots(1, 3, figsize=(14, 3.8))
bins = np.linspace(0.15, 1.1, 50)
for t, c in (("ab", "#eb6834"), ("c", "#2a78d6")):
    axes[0].hist(P[ty == t], bins, density=True, histtype="step", color=c, lw=1.6, label=f"sampled RR{t}")
    axes[0].hist(ses.P[ses.type == t], bins, density=True, histtype="stepfilled", alpha=0.25, color=c, label=f"Sesar RR{t}")
axes[0].set(xlabel="period (d)", title="Marconi+15 period from LSST-SIM L, M, Teff, Z")
axes[0].legend(frameon=False, fontsize=8)
sA = np.array([float(r["rA"]) for r in ses.rows])
axes[1].scatter(np.log10(ses.P), sA, s=8, c="#5f5e58", label="Sesar+10")
axes[1].scatter(np.log10(P), A, s=4, c="#eb6834", alpha=0.5, label="sampled")
axes[1].set(xlabel="log P", ylabel="r amplitude", title="Bailey diagram")
axes[1].legend(frameon=False)
s0 = next(s for s in srcs if s.params["rr_type"] == "ab")
ph = np.linspace(0, 2, 400)
for b, c in zip("ugrizy", ["#6a3d9a", "#1baf7a", "#c8102e", "#eb6834", "#5f5e58", "#222222"]):
    axes[2].plot(ph, s0.mag(ph * s0.period, b) - s0.mean_mag(b), color=c, label=b)
axes[2].invert_yaxis()
axes[2].legend(ncol=3, frameon=False, fontsize=8)
axes[2].set(xlabel="cycles", ylabel="m - <m>", title=f"example RRab, P = {s0.period:.2f} d (sharp rise = correct direction)")
fig.tight_layout()
fig.savefig(FIG / "rrl_validation.png", dpi=140)

# EB depth vs catalog. Evaluate at the parent rows so delta_r1 is directly comparable.
from impostors.populations import EBPopulation  # noqa: E402,F401
from impostors.sources import EclipsingBinary  # noqa: E402

d = pop["eb"].sampler.df
sub = d.sample(min(1500, len(d)), random_state=1)
md, cat = [], []
for _, r in sub.iterrows():
    p = {"period_d": r.period_d, "a_rsun": r.a, "e": r.e, "inc_deg": r.i, "r1_rsun": r.r1_rsun, "r2_rsun": r.r2_rsun}
    # omega random: the catalog depth is orientation-averaged in phase only via i, so compare both eclipses over omega draws
    ds = []
    for om in np.linspace(0, 2 * np.pi, 6, endpoint=False):
        s = EclipsingBinary({b: r[f"c3_{b}mag"] for b in "ugrizy"}, p, {b: r[f"c1_{b}mag"] for b in "ugrizy"},
                            {b: r[f"c2_{b}mag"] for b in "ugrizy"}, 0.0, om)
        ds.append(s.max_depth("r", 4000))
    md.append(np.max(ds))
    cat.append(max(r.delta_r1, r.delta_r2 if r.delta_r2 < 99 else 0))
md, cat = np.array(md), np.array(cat)
mask = (cat > 0) & (sub.delta_r1.to_numpy() < 99) & (sub.delta_r2.to_numpy() < 99)
# Depth distribution of the whole parent, written for ../Binaries_Investigation/pair_rates.py
sub["model_depth_r"] = md
deep = pd.DataFrame({"depth_cut": [0.01, 0.05, 0.1, 0.3, 1.0], "fraction": [float((md > c).mean()) for c in (0.01, 0.05, 0.1, 0.3, 1.0)]})
deep.to_csv(config.INPUTS / "eb_model_depth_fractions.csv", index=False)
say("EB fraction with model depth above cut:", deep.round(3).to_dict("records"))
say(f"EB depth, model max over omega / max(delta_r1, delta_r2): median {np.median(md[mask] / cat[mask]):.2f}, 16-84% {np.percentile(md[mask] / cat[mask], [16, 84]).round(2)}, N={mask.sum()}")
fig, axes = plt.subplots(1, 2, figsize=(10, 4))
axes[0].loglog(cat[mask], np.clip(md[mask], 1e-5, None), ".", ms=2.5, c="#1baf7a")
axes[0].plot([1e-4, 5], [1e-4, 5], "k--", lw=1)
axes[0].set(xlabel="TRILEGAL max(delta_r1, delta_r2)", ylabel="this model max depth (r)", title="EB depth vs catalog")
srcs = [s for s in pop["eb"].draw(200, rng) if s.max_depth("r", 4000) > 0.05]
s0 = srcs[0]
t = np.linspace(0, s0.P * 1.5, 3000)
for b, c in zip("ugrizy", ["#6a3d9a", "#1baf7a", "#c8102e", "#eb6834", "#5f5e58", "#222222"]):
    axes[1].plot(t / s0.P, s0.mag(t, b) - s0.mean_mag(b), color=c, label=b)
axes[1].invert_yaxis()
axes[1].legend(ncol=3, frameon=False, fontsize=8)
axes[1].set(xlabel="phase", title=f"sampled EB, P = {s0.P:.2f} d, e = {s0.e:.2f}")
fig.tight_layout()
fig.savefig(FIG / "eb_validation.png", dpi=140)

# Cepheid amplitudes vs OGLE
srcs = pop["cep"].draw(300, rng)
amp_i = np.array([s.amplitude("i") for s in srcs if s.params["pmode"] == 0])
amp_g = np.array([s.amplitude("g") for s in srcs if s.params["pmode"] == 0])
ogle = pd.read_csv(config.OGLE_CEPHEIDS, sep=r"\s+", header=None,
                   names=["id", "I", "V", "P", "eP", "T0", "Iamp", "R21", "phi21", "R31", "phi31"])
say(f"Cepheid F-mode i-band peak-to-peak: model median {np.median(amp_i):.2f} mag; OGLE I median {ogle.Iamp.median():.2f}; model g median {np.median(amp_g):.2f}")
fig, ax = plt.subplots(figsize=(11, 3.5))
s0 = srcs[0]
ph = np.linspace(0, 2, 500)
for b, c in zip("ugrizy", ["#6a3d9a", "#1baf7a", "#c8102e", "#eb6834", "#5f5e58", "#222222"]):
    ax.plot(ph, s0.mag(ph * s0.period, b) - s0.mean_mag(b), color=c, label=b)
ax.invert_yaxis()
ax.legend(ncol=6, frameon=False)
ax.set(xlabel="cycles", ylabel="m - <m>", title=f"sampled Cepheid, P = {s0.period:.1f} d")
fig.tight_layout()
fig.savefig(FIG / "cepheid_example.png", dpi=140)

# AGN vs the lensed catalog's own parameters
srcs = pop["agn"].draw(1500, rng)
tau = np.array([s.params["tau_obs_d"] / (1 + s.params["z"]) for s in srcs])
sf = np.array([s.params["sf_inf_r"] for s in srcs])
msg = f"AGN: tau_rest median {np.median(tau):.0f} d, SF_inf,r median {np.median(sf):.3f}"
if config.LENSED_AGN_CATALOG.exists():  # optional comparison with the lensed-agn-forecast catalog (not distributed)
    from astropy.table import Table
    o = Table.read(config.LENSED_AGN_CATALOG, hdu="ORIGINAL").to_pandas()
    msg += f"; lensed catalog tau {np.nanmedian(o['tau_rest_days']):.0f} d, SF_inf,r {np.nanmedian(o['sf_inf_mag_r']):.3f}"
say(msg)
r_mags = np.array([s.mean_mag('r') for s in srcs])
say(f"AGN r median {np.median(r_mags):.2f} (Shen+20 weighted); g-r {np.median([s.mean_mag('g') - s.mean_mag('r') for s in srcs]):.2f}; z median {np.median([s.params['z'] for s in srcs]):.2f}")
log.close()
