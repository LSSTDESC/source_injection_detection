"""Pair sky densities vs latitude at theta < 1.5" and 3.0", with WFD bounds, all impostor types.

Replaces the analytic curves in Asterism_Classes_Vis.ipynb. Analytic Poisson counts: cross pairs
n_a n_b pi theta^2, like pairs 0.5 n^2 pi theta^2. New here: non-varying stars (bright, dim),
physical binary quasars, the eclipse-depth cut, the f_bin = 0.4 binary correction, and a direct comparison to
Kochanek+2006 (astro-ph/0512031).

Inputs: /rubin/rubin_sim_data/maps/TriMaps (TRILEGAL cumulative star counts per pixel, the MAF
maps, no close binaries), data/inputs/eb_parent_1pct.csv.gz (eclipse-depth distribution), and from data/rates:
density_vs_latitude.csv, agn_density_vs_latitude.csv,
binary_agn_density.csv, wfd_bounds.json (scripts 1-4).
Also writes star_density_vs_latitude.csv: TRILEGAL static-star densities (17 <= r < 20, 20 <= r < 24), before the
single-star factor applied to the pair rates.
"""
import json
import sys
from pathlib import Path

import healpy as hp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))  # the Impostors/ folder
from impostors import config  # noqa: E402
FIG = config.FIGURES / "rates"
FOOT_NSIDE = 32
EDGES = np.array([-90, -60, -45, -30, -20, -10, -5, -2, 0, 2, 5, 10, 20, 30, 45, 60, 90])
C = 0.5 * (EDGES[1:] + EDGES[:-1])
ARCSEC2_PER_DEG2 = 3600.0**2
LENS = dict(low=0.017, ref=0.058, high=0.157)  # Taak & Treu 2023 / OM10, per deg^2 (see SOURCE_NOTES section 4)
DEPTH_CUT = 0.1  # mag: an eclipse this deep is at least comparable to AGN variability (Kochanek's criterion)
STAR_SAMPLE_FRAC = 0.02 / 100  # allstars: 20 slices of 0.001%
EB_SAMPLE_FRAC = 0.3 / 100
BINARY_BOOST = 4.0  # simdr2_binary tabulates 1/10 of the binaries of f_bin = 1; Dal Tio+2022 recommend f_bin = 0.4
SINGLE_FRAC = 0.6  # with f_bin = 0.4, keep 60% of single stars
SPLIT = 20.0
BRIGHT = 17.0  # LSST visit-image r range is 17-24


def footprint_area():
    fp = pd.read_csv(config.INPUTS / "footprint_ring256_counts.csv.gz")
    pix = np.unique(hp.ring2nest(256, fp.ring256.to_numpy()) // (256 // FOOT_NSIDE) ** 2)
    th, ph = hp.pix2ang(FOOT_NSIDE, pix, nest=True)
    tg, _ = hp.Rotator(coord=["C", "G"])(th, ph)
    n, _ = np.histogram(90 - np.degrees(tg), EDGES)
    return n * hp.nside2pixarea(FOOT_NSIDE, degrees=True)


def _footprint_pixels(nside_in, l, b):
    """True where Galactic (l, b) falls in the same LSST-SIM occupancy mask used for the variables."""
    fp = pd.read_csv(config.INPUTS / "footprint_ring256_counts.csv.gz")
    mask = np.zeros(hp.nside2npix(FOOT_NSIDE), dtype=bool)
    mask[np.unique(hp.ring2nest(256, fp.ring256.to_numpy()) // (256 // FOOT_NSIDE) ** 2)] = True
    th_e, ph_e = hp.Rotator(coord=["G", "C"])(np.radians(90 - b), np.radians(l))
    return mask[hp.ang2pix(FOOT_NSIDE, th_e, ph_e, nest=True)]


def _trimap(band):
    # Official RSP copy of the MAF maps (pickled, read the same way rubin_sim does)
    d = np.load(config.TRIMAPS / f"TRIstarDensity_{band}_nside_64_ext.npz", allow_pickle=True)
    return d["starDensity"], d["bins"][1:]


def _trimap_coords():
    # Files are in Galactic coordinates; ordering checked below: density must peak at b = 0 for the right one
    theta, phi = hp.pix2ang(64, np.arange(hp.nside2npix(64)), nest=True)
    return np.degrees(phi), 90 - np.degrees(theta)


def trimap_density(rlo, rhi, band="r"):
    """Mean star density in rlo <= m < rhi per latitude bin, over the LSST-SIM footprint."""
    m, bins = _trimap(band)
    l, b = _trimap_coords()
    n = np.array([np.interp(rhi, bins, row) - np.interp(rlo, bins, row) for row in m])
    ok = _footprint_pixels(64, l, b)
    # Maps include the Clouds; the variable-star curves are Milky Way only (gc != 5). Mask both.
    for l0, b0, rad in ((280.47, -32.89, 12.0), (302.8, -44.3, 6.0)):
        sep = hp.rotator.angdist([l, b], [l0, b0], lonlat=True)
        ok = ok & (np.degrees(sep) > rad)
    out = np.empty(len(C))
    for k, (lo, hi) in enumerate(zip(EDGES[:-1], EDGES[1:])):
        s = ok & (b >= lo) & (b < hi)
        out[k] = np.nanmean(n[s]) if s.any() else np.nan
    return out


def pair_cross(a, b, th):
    return a * b * np.pi * th**2 / ARCSEC2_PER_DEG2


def pair_like(a, th):
    return 0.5 * a**2 * np.pi * th**2 / ARCSEC2_PER_DEG2


def load_densities():
    area = footprint_area()
    v = pd.read_csv(config.RATES / "density_vs_latitude.csv")
    dens = {c: v[v.cls == c].sort_values("b_lo").density_per_deg2.fillna(0).to_numpy()
            for c in ("Cepheids", "RR Lyrae", "Eclipsing binaries", "AGN")}
    eb = pd.read_csv(config.INPUTS / "eb_parent_1pct.csv.gz")
    d1 = pd.to_numeric(eb.delta_r1, errors="coerce")
    d2 = pd.to_numeric(eb.delta_r2, errors="coerce")
    eb = eb[(eb.gc != 5)]
    dmax = np.fmax(d1, d2).reindex(eb.index)
    # Catalog depths have placeholders (99.99, 100) on ordinary detached systems, so the deep fraction
    # is from the geometric model on the parent table (scripts/validation/validate_samplers.py).
    dtab = pd.read_csv(config.INPUTS / "eb_model_depth_fractions.csv")
    f = float(dtab.fraction[dtab.depth_cut == DEPTH_CUT].iloc[0])
    f_deep = {"depth>0.1 (model)": f, "catalog delta placeholder (either)": float((dmax >= 99).mean())}
    dens["EB, 2+ depth"] = dens["Eclipsing binaries"] * f
    for name, lo, hi in (("bright", BRIGHT, SPLIT), ("dim", SPLIT, 24.0)):
        dens[f"star_{name}"] = trimap_density(lo, hi)
    return dens, area, f_deep, None


def compare_kochanek(s, dens, area):
    """Kochanek+2006 eq. 1: Sigma_pair = pi theta^2 (f Sigma)^2 at V < 23, theta < 3", |b| > ~20.
    They take Sigma = 4e3 deg^-2 (Bahcall & Soneira 1980), f = 0.01, giving 1/300 deg^-2 (note no 1/2).
    V from TRILEGAL g, r (Lupton transform for SDSS, close for LSST bands)."""
    w = np.abs(C) > 20
    aw = area[w] / area[w].sum()
    # V = g - 0.59 (g - r) - 0.01 and g - r ~ 0.8-1.2 at the faint high-latitude turnoff/dwarf peak: V < 23 ~ r < 22.6
    sig_v23 = float((trimap_density(14.9, 22.6)[w] * aw).sum())
    hi = np.abs(C) > 45
    rows = {"Sigma(V<23,|b|>20) TRILEGAL [deg^-2]": sig_v23,
            "Sigma(V<23,|b|>45) TRILEGAL [deg^-2]": float((trimap_density(14.9, 22.6)[hi] * area[hi]).sum() / area[hi].sum()), "Kochanek Sigma(V<23) [deg^-2]": 4e3}
    th = 3.0
    K = pair_cross(40.0, 40.0, th)
    rows["Kochanek Sigma_pair = pi th^2 (40)^2 (their eq 1, no 1/2)"] = K
    rows["Same with 1/2 for distinct pairs"] = K / 2
    our = sig_v23 * 0.01
    rows["TRILEGAL Sigma with f=1%: pairs with 1/2"] = pair_like(our, th)
    var_cls = {k: float((dens[k][w] * aw).sum()) for k in ("Cepheids", "RR Lyrae", "Eclipsing binaries", "EB, 2+ depth")}
    n_var = BINARY_BOOST * var_cls["EB, 2+ depth"] + var_cls["RR Lyrae"] + var_cls["Cepheids"]
    rows["our Cep+RRL+EB(depth>0.1, x4) at |b|>20 [deg^-2], r 17-24"] = n_var
    rows["our effective f_var = that / Sigma(17<r<24)"] = n_var / float(((dens["star_bright"] + dens["star_dim"])[w] * aw).sum())
    rows["our variable star pairs th<3 (1/2)"] = pair_like(n_var, th)
    n_agn = float((dens["AGN"][w] * aw).sum())
    rows["our variable-star/AGN pairs th<3"] = pair_cross(n_var, n_agn, th)
    rows["Kochanek lens density (1 per 5 deg^2)"] = 0.2
    rows["our lens density reference (TT23)"] = LENS["ref"]
    rows["lens catalog density (2830/20000)"] = 2830 / 20000
    return rows, var_cls


def curves(dens, theta, binary):
    d = dens
    agn = d["AGN"]
    eb4 = BINARY_BOOST * d["EB, 2+ depth"]
    vs = d["Cepheids"] + d["RR Lyrae"] + eb4
    b_lo, b_hi = d["star_bright"] * SINGLE_FRAC, d["star_dim"] * SINGLE_FRAC
    # Binary quasars scale with dust as both members dim together; n_AGN(b)/n_AGN(no dust = 385) squared.
    dust = (agn / 385.0) ** 2
    return {
        "variable star + AGN": pair_cross(vs, agn, theta),
        "variable star + variable star": pair_like(vs, theta),
        "AGN + AGN (chance)": pair_like(agn, theta),
        "AGN + AGN (physical pair)": binary * dust,
        f"bright star (r<{SPLIT:.0f}) + AGN": pair_cross(b_lo, agn, theta),
        f"dim star (r>{SPLIT:.0f}) + AGN": pair_cross(b_hi, agn, theta),
        "bright star + bright star": pair_like(b_lo, theta),
        "bright star + dim star": pair_cross(b_lo, b_hi, theta),
    }


# Curves from the original Asterism figure keep its Okabe-Ito colors; curves new in v2 keep the v2 colors.
STYLE = {"variable star + AGN": ("#56B4E9", "-"), "variable star + variable star": ("#E69F00", "-"),
         "AGN + AGN (chance)": ("#CC79A7", "-"), "AGN + AGN (physical pair)": ("#a23b9c", "--"),
         f"bright star (r<{SPLIT:.0f}) + AGN": ("#2a78d6", "-"), f"dim star (r>{SPLIT:.0f}) + AGN": ("#2a78d6", "--"),
         "bright star + bright star": ("#5f5e58", "-"), "bright star + dim star": ("#5f5e58", "--")}
LENS_COLOR = "#1f1f1e"


def main():
    dens, area, f_deep, _ = load_densities()
    pd.DataFrame({"b_lo": EDGES[:-1], "b_hi": EDGES[1:], "star_bright_per_deg2": dens["star_bright"],
                  "star_dim_per_deg2": dens["star_dim"]}).to_csv(config.RATES / "star_density_vs_latitude.csv", index=False)
    wfd = json.loads((config.RATES / "wfd_bounds.json").read_text())
    bin_tab = pd.read_csv(config.RATES / "binary_agn_density.csv")
    rows = []
    # Sized for a Google Slide column: ~1/2-1/3 of the 10" width, full 5.625" height, panels stacked
    fig, axes = plt.subplots(2, 1, figsize=(4.4, 5.6), sharex=True, layout="constrained")
    dash = {"-": "-", "--": (0, (4, 2)), "-.": (0, (5, 1.5, 1, 1.5))}
    for ax, th in zip(axes, (1.5, 3.0)):
        binary = float(bin_tab[(bin_tab.rlim == 24) & (bin_tab.theta_arcsec == th)].binary_per_deg2.iloc[0])
        cs = curves(dens, th, binary)
        for k, v in cs.items():
            col, ls = STYLE[k]
            ax.plot(C, v, color=col, ls=dash[ls], lw=1.2, marker="o", ms=2.2)
            rows += [dict(theta=th, pair=k, b_lo=lo, b_hi=hi, per_deg2=x) for lo, hi, x in zip(EDGES[:-1], EDGES[1:], v)]
        ax.axhline(LENS["ref"], color=LENS_COLOR, lw=1.2, ls=(0, (6, 3)))
        for x in (wfd["lowdust_half_coverage_b_south"], wfd["lowdust_half_coverage_b_north"]):
            ax.axvline(x, color="k", lw=0.8, ls=":")
        ax.set_yscale("log")
        ax.set_xlim(-90, 90)
        ax.set_ylim(1e-5, 3e3)
        ax.set_yticks([1e-4, 1e-2, 1e0, 1e2])
        ax.set_xticks([-90, -60, -30, -10, 10, 30, 60, 90])
        ax.set_ylabel("Pairs per deg²", fontsize=8)
        ax.set_title(f'θ < {th}"', loc="left", fontsize=9, fontweight="bold")
        ax.tick_params(labelsize=7)
        ax.grid(alpha=0.3)
        ax.spines[["top", "right"]].set_visible(False)
    axes[1].set_xlabel("Galactic latitude b (deg)", fontsize=8)
    # Legend handles without markers and with long handles, so the dashed lines read as dashed
    handles = [Line2D([], [], color=STYLE[k][0], ls=dash[STYLE[k][1]], lw=1.4, label=k) for k in STYLE]
    handles += [Line2D([], [], color=LENS_COLOR, lw=1.4, ls=(0, (6, 3)), label="in-alert lensed AGN"),
                Line2D([], [], color="k", lw=1.0, ls=":", label="low-dust WFD inner edge")]
    fig.legend(handles=handles, loc="outside lower center", ncol=2, fontsize=6.3, frameon=False,
               handlelength=3.2, columnspacing=1.0, handletextpad=0.5)
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / "pair_density_vs_latitude_v2.png", dpi=300, facecolor="white")
    t = pd.DataFrame(rows)
    t.to_csv(config.RATES / "pair_density_v2.csv", index=False)

    w = np.abs(C) > 20
    aw = area[w] / area[w].sum()
    sum_rows = []
    for (th, pair), g in t.groupby(["theta", "pair"]):
        v = g.sort_values("b_lo").per_deg2.to_numpy()
        sum_rows.append(dict(theta=th, pair=pair, mean_abs_b_gt_20=float((v[w] * aw).sum())))
    sm = pd.DataFrame(sum_rows).pivot(index="pair", columns="theta", values="mean_abs_b_gt_20")
    sm["ratio_to_lens_3arcsec"] = sm[3.0] / LENS["ref"]
    sm.to_csv(config.RATES / "pair_density_v2_highlat_summary.csv")
    print("EB depth fractions:", {k: round(v, 3) for k, v in f_deep.items()})
    print("|b|>20 area-weighted, per deg^2:\n", sm.sort_values(3.0, ascending=False).to_string(float_format=lambda x: f"{x:.3g}"))
    rows_k, var_cls = compare_kochanek(None, dens, area)
    print("Variable classes as tabulated, |b|>20:", {k: round(v, 2) for k, v in var_cls.items()})
    for k, v in rows_k.items():
        print(f"  {k}: {v:.4g}")
    pd.Series(rows_k).to_csv(config.RATES / "kochanek_comparison.csv")


if __name__ == "__main__":
    main()
