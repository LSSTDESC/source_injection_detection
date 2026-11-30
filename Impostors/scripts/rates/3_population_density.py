"""Sky density vs Galactic latitude for every class (data/rates/density_vs_latitude.csv, used by
5_pair_rates.py), and the cross-class population figures (figures/population/).
Run after 1_wfd_coverage.py and 2_agn_density.py.

Every figure shows the same statistic for all three classes (Cepheids,
RR Lyrae, eclipsing binaries) in a shared style, so the classes can be
compared panel-to-panel.

Inputs (TRILEGAL / LSST-SIM DR2 via NOIRLab Astro Data Lab):
  Cepheids  data/inputs/cepheid_parent_fullsky.csv   complete full-sky selection
            period0 > 0, label 4-6, m_ini 4-20 (3-4 Msun adds ~0.5%, from a
            0.1% pilot query), rmag 17-24; P < 100 d applied here.
  RR Lyrae  data/inputs/rrl_parent_1pct.csv.gz
            label 4, m_ini 0.5-0.8, logte 3.78-3.87, rmag 17-24, random_id slices.
            TRILEGAL assigns no RR Lyrae periods, so period0 is not used.
  EBs       data/inputs/eb_parent_1pct.csv.gz
            delta_r1 not in ('0','NaN'), 0 < p < 0.27 yr, c3_rmag 17-24.
  AGN       data/rates/agn_density_vs_latitude.csv (from 2_agn_density.py), density plot only:
            Rubin MAF QSONumberCountsMetric tables (Shen+20 QLF, M_i < -20) for 17 <= r <= 24,
            dimmed by SFD98 dust (rubin_sim DustMaps) and averaged over the same footprint.
  Lensed AGN optional: config.LENSED_AGN_CATALOG (slsim, timedilatesme/lensed-agn-forecast; not distributed),
            magnitude / color plots only: unresolved blend of quasar images + lensed host +
            deflector, blended rmag 17-24, all ugrizy. No Galactic extinction.
            See docs/SOURCE_NOTES_populations.md.
Empirical sets used only where TRILEGAL has no column:
  RR Lyrae periods / amplitudes  Sesar et al. 2010 (data/inputs/sesar2010/table2.dat.gz)
  Cepheid amplitudes             OGLE bulge Cepheids (data/inputs/ogle/ogle_cepF.dat)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import healpy as hp
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))  # the Impostors/ folder
from impostors import config  # noqa: E402
from impostors.lensed_agn import load_lensed_agn  # noqa: E402

OUT = config.FIGURES / "population"
OUT.mkdir(parents=True, exist_ok=True)

BANDS = ["u", "g", "r", "i", "z", "y"]
COLORS = [("u", "g"), ("g", "r"), ("r", "i"), ("i", "z"), ("z", "y")]
CLASSES = ["Cepheids", "RR Lyrae", "Eclipsing binaries"]
PHOT_CLASSES = CLASSES + ["Lensed AGN"]  # classes in the magnitude / color figures
CLASS_COLOR = {"Cepheids": "#2a78d6", "RR Lyrae": "#eb6834", "Eclipsing binaries": "#1baf7a",
               "AGN": "#a23b9c", "Lensed AGN": "#c8102e"}
ROW_UNIT = {"Lensed AGN": "systems"}  # histogram y-label unit; default "stars"
INK, INK_2, GRID = "#1f1f1e", "#5f5e58", "#e4e3dd"
NOTE_SIZE = 9  # gray annotation text inside panels

# simdr2 footprint mask: HEALPix pixels holding >= 1 star in a 0.01% random_id sample of
# lsst_sim.simdr2 (footprint_ring256_counts.csv, ~1.1M stars grouped by ring256).
# The footprint is irregular (LSST survey footprint), not a declination cut.
FOOT_NSIDE = 32
B_EDGES = np.array([-90, -60, -45, -30, -20, -10, -5, -2, 0, 2, 5, 10, 20, 30, 45, 60, 90])

plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 150, "font.size": 9,
    "axes.edgecolor": INK_2, "axes.labelcolor": INK, "axes.titlesize": 10,
    "axes.titleweight": "bold", "axes.titlelocation": "left",
    "xtick.color": INK_2, "ytick.color": INK_2, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
})


# ---------------------------------------------------------------- loading
def _sample_fraction(name: str, width: float) -> float:
    done = config.INPUTS / f"{name}_1pct.done"  # completed slice indices
    return len(done.read_text().split()) * width / 100.0


def load_cepheids() -> tuple[pd.DataFrame, float]:
    d = pd.read_csv(config.INPUTS / "cepheid_parent_fullsky.csv")
    d = d[(d.period0 > 0) & (d.period0 < 100)].copy()
    d["period_d"] = d.period0
    return d, 1.0


def load_rrl() -> tuple[pd.DataFrame, float]:
    return pd.read_csv(config.INPUTS / "rrl_parent_1pct.csv.gz"), _sample_fraction("rrl", 0.01)


def load_eb() -> tuple[pd.DataFrame, float]:
    d, f = pd.read_csv(config.INPUTS / "eb_parent_1pct.csv.gz"), _sample_fraction("eb", 0.1)
    d = d.rename(columns={f"c3_{b}mag": f"{b}mag" for b in BANDS})
    d["period_d"] = d.p * 365.25
    d["depth_r"] = pd.to_numeric(d.delta_r1, errors="coerce")
    return d, f


def load_all() -> dict:
    ceph, f_c = load_cepheids()
    rrl, f_r = load_rrl()
    eb, f_e = load_eb()
    # Magellanic Cloud members (gc = 5) are kept separate from the Milky Way population.
    return {name: dict(df=df[df.gc != 5], mc=df[df.gc == 5], frac=f)
            for name, df, f in [("Cepheids", ceph, f_c), ("RR Lyrae", rrl, f_r),
                                ("Eclipsing binaries", eb, f_e)]}


def load_agn() -> pd.DataFrame:
    """AGN density per latitude bin (no catalog: TRILEGAL has no AGN). See docs/SOURCE_NOTES_rates.md."""
    return pd.read_csv(config.RATES / "agn_density_vs_latitude.csv")


def load_empirical() -> dict:
    ses = pd.read_csv(config.SESAR_TEMPLATES / "table2.dat.gz", sep=r"\s+")
    ogle = pd.read_csv(config.OGLE_CEPHEIDS, sep=r"\s+", header=None,
                       names=["id", "I", "V", "P", "eP", "T0", "Iamp", "R21", "phi21", "R31", "phi31"])
    return {"sesar": ses, "ogle": ogle}


# ---------------------------------------------------------------- helpers
def footprint_area_per_bin(edges: np.ndarray) -> np.ndarray:
    """Footprint area (deg^2) in each Galactic-latitude bin, from the sampled-occupancy mask."""
    fp = pd.read_csv(config.INPUTS / "footprint_ring256_counts.csv.gz")
    nest = hp.ring2nest(256, fp.ring256.to_numpy())
    pix = np.unique(nest // (256 // FOOT_NSIDE) ** 2)
    theta, phi = hp.pix2ang(FOOT_NSIDE, pix, nest=True)
    theta_gal, _ = hp.Rotator(coord=["C", "G"])(theta, phi)
    b = 90 - np.degrees(theta_gal)
    counts, _ = np.histogram(b, bins=edges)
    return counts * hp.nside2pixarea(FOOT_NSIDE, degrees=True)


def class_title(ax, name, n, extra=""):
    ax.set_title(f"{name}  (N = {n:,}{extra})", color=INK)


def note(ax, text, loc="upper right"):
    x, ha = (0.97, "right") if "right" in loc else (0.03, "left")
    y, va = (0.95, "top") if "upper" in loc else (0.05, "bottom")
    ax.text(x, y, text, transform=ax.transAxes, ha=ha, va=va, fontsize=NOTE_SIZE, color=INK_2)


def hist(ax, values, bins, color, label=None, filled=True):
    values = np.asarray(values)
    values = values[np.isfinite(values)]
    w = np.full(len(values), 1.0 / max(len(values), 1))
    if filled:
        ax.hist(values, bins=bins, weights=w, color=color, alpha=0.85,
                edgecolor="white", linewidth=0.4, label=label)
    else:
        ax.hist(values, bins=bins, weights=w, histtype="step", color=INK_2,
                linewidth=1.2, linestyle="--", label=label)


def save(fig, name):
    fig.savefig(OUT / name, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", OUT / name)


# ---------------------------------------------------------------- figures
def fig_density_vs_latitude(data, agn=None):
    area = footprint_area_per_bin(B_EDGES)
    centers = 0.5 * (B_EDGES[1:] + B_EDGES[:-1])
    rows = []
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    series = [(c, data[c]["df"], data[c]["frac"], False) for c in CLASSES]
    series += [(c, data[c]["mc"], data[c]["frac"], True) for c in CLASSES if len(data[c]["mc"])]
    for name, df, frac, is_mc in series:
        n, _ = np.histogram(df.galb, bins=B_EDGES)
        dens = n / (frac * area)
        err = np.sqrt(n) / (frac * area)
        ok = n > 0
        label = f"{name}, Magellanic Clouds (gc = 5)" if is_mc else name
        ax.errorbar(centers[ok], dens[ok], yerr=err[ok], color=CLASS_COLOR[name],
                    marker="o", ms=6, lw=0 if is_mc else 1.6, ls="none" if is_mc else "-", capsize=0,
                    elinewidth=1, mfc="white" if is_mc else CLASS_COLOR[name],
                    mec=CLASS_COLOR[name], mew=1.4, label=label)
        for c, lo, hi, nn, dd, ee in zip(centers, B_EDGES[:-1], B_EDGES[1:], n, dens, err):
            rows.append(dict(cls=label, b_lo=lo, b_hi=hi, n_sample=nn, sample_fraction=frac,
                             area_deg2=area[list(B_EDGES[:-1]).index(lo)],
                             density_per_deg2=dd, density_err=ee))
    if agn is not None:
        assert np.allclose(agn.b_lo, B_EDGES[:-1]) and np.allclose(agn.b_hi, B_EDGES[1:])
        col = CLASS_COLOR["AGN"]
        ax.fill_between(centers, agn.density_qlf_lo_per_deg2, agn.density_qlf_hi_per_deg2,
                        color=col, alpha=0.12, lw=0, label="AGN, QLF range (Assef+11 – Hopkins+07)")
        ax.plot(centers, agn.density_per_deg2, color=col, marker="o", ms=6, lw=1.6,
                label="AGN (quasars, Shen+20 QLF, SFD dust)")
        for c, row in zip(centers, agn.itertuples()):
            rows.append(dict(cls="AGN", b_lo=row.b_lo, b_hi=row.b_hi, n_sample=np.nan,
                             sample_fraction=np.nan, area_deg2=row.area_deg2,
                             density_per_deg2=row.density_per_deg2, density_err=np.nan))
    wfd = json.loads((config.RATES / "wfd_bounds.json").read_text())
    for i, x in enumerate((wfd["lowdust_half_coverage_b_south"], wfd["lowdust_half_coverage_b_north"])):
        ax.axvline(x, color=INK, lw=1, ls=":", label="low-dust WFD inner edge" if i == 0 else None)
    ax.set_yscale("log")
    ax.set_xlim(-90, 90)
    ax.set_xticks([-90, -60, -30, -10, 0, 10, 30, 60, 90])
    ax.set_xlabel("Galactic latitude b (deg)")
    ax.set_ylabel("Sky density (objects per deg²)")
    ax.set_title("Sky density vs Galactic latitude  (rmag 17–24, LSST-SIM DR2 footprint)")
    handles, labels = ax.get_legend_handles_labels()
    order = sorted(range(len(labels)), key=lambda i: labels[i].startswith("AGN"))  # stars first
    ax.legend([handles[i] for i in order], [labels[i] for i in order], loc="upper left",
              fontsize=8, ncol=2 if agn is not None else 1)
    ax.set_ylim(1e-2, 3e4 if agn is not None else None)
    fig.text(0.01, -0.06, "Points at bin centers; bins narrow toward the plane.  "
             "Error bars: Poisson. Missing points = 0 stars in sample.\n"
             f"Sample fractions: Cepheids {data['Cepheids']['frac']:.0%}, "
             f"RR Lyrae {data['RR Lyrae']['frac']:.2%}, EBs {data['Eclipsing binaries']['frac']:.2%}\n"
             "Open circles: Magellanic Cloud members, averaged over the whole latitude bin"
             + ("\nAGN: Rubin MAF quasar counts (Shen+20 QLF, M_i < −20), r-band SFD98 extinction applied per "
                "nside-256 pixel, then averaged\n(not a catalog: no Poisson error). "
                "Dust-free density 385 per deg². SFD is unreliable at |b| < 5°.  See docs/SOURCE_NOTES_rates.md"
                if agn is not None else ""),
             ha="left", va="top", fontsize=NOTE_SIZE, color=INK_2)
    save(fig, "01_density_vs_latitude.png")
    pd.DataFrame(rows).to_csv(config.RATES / "density_vs_latitude.csv", index=False)


def fig_sky_maps(data):
    fig, axes = plt.subplots(1, 3, figsize=(15, 3.6), subplot_kw={"projection": "mollweide"})
    for ax, name in zip(axes, CLASSES):
        df = data[name]["df"]
        allp = pd.concat([df, data[name]["mc"]])
        l = np.radians(np.where(allp.gall > 180, allp.gall - 360, allp.gall))
        ax.scatter(-l, np.radians(allp.galb), s=1.2, color=CLASS_COLOR[name], alpha=0.5, lw=0)
        ax.set_xticklabels([])
        ax.tick_params(axis="y", labelsize=6)
        ax.set_title(f"{name}  (N = {len(allp):,})\n"
                     f"{len(data[name]['mc']):,} of these in the Magellanic Clouds",
                     color=INK, fontsize=9, loc="center")
    fig.suptitle("Sky positions in Galactic coordinates  (l = 0 at center, increasing to the left; "
                 "blank areas are outside the simulated LSST footprint)",
                 x=0.01, ha="left", fontsize=11, fontweight="bold", color=INK, y=0.98)
    fig.subplots_adjust(top=0.80, wspace=0.05)
    save(fig, "02_sky_maps.png")


def fig_magnitudes(data):
    bins = np.arange(14, 30.01, 0.25)
    nr = len(PHOT_CLASSES)
    fig, axes = plt.subplots(nr, 6, figsize=(16, 2.5 * nr), sharex=True, sharey="row")
    for r, name in enumerate(PHOT_CLASSES):
        df = data[name]["df"]
        for c, b in enumerate(BANDS):
            ax = axes[r, c]
            v = df[f"{b}mag"]
            if r == 0:
                ax.set_title(f"{b} band", color=INK)
            if r == nr - 1:
                ax.set_xlabel(f"mean {b} (AB mag)")
            if not np.isfinite(v).any():
                note(ax, f"no {b} band\nin catalog", "upper left")
                continue
            hist(ax, v, bins, CLASS_COLOR[name], "unresolved blend" if f"{b}mag_ps" in df else None)
            if f"{b}mag_ps" in df:
                hist(ax, df[f"{b}mag_ps"], bins, None, "quasar images only", filled=False)
            note(ax, f"median {np.nanmedian(v):.2f}\nσ {np.nanstd(v):.2f}")
        axes[r, 0].set_ylabel(f"{name}\nfraction of {ROW_UNIT.get(name, 'stars')}", color=INK,
                              fontweight="bold")
    # Blend vs quasar-only key sits above the panels so it never covers data.
    handles, labels = next((ax.get_legend_handles_labels() for ax in axes[-1]
                            if ax.get_legend_handles_labels()[0]), ([], []))
    if handles:  # only with the lensed-AGN catalog
        fig.legend(handles, [f"Lensed AGN: {l}" for l in labels], loc="upper right",
                   bbox_to_anchor=(0.995, 0.995), ncol=2, fontsize=NOTE_SIZE)
    fig.suptitle("Mean LSST ugrizy magnitudes (selection cut on r only: 17–24)", x=0.01, ha="left",
                 fontsize=11, fontweight="bold", color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    save(fig, "03_ugrizy_magnitudes.png")


def fig_colors(data):
    bins = np.arange(-1.0, 4.01, 0.05)
    nr = len(PHOT_CLASSES)
    fig, axes = plt.subplots(nr, 5, figsize=(15, 2.5 * nr), sharex=True, sharey="row")
    for r, name in enumerate(PHOT_CLASSES):
        df = data[name]["df"]
        for c, (b1, b2) in enumerate(COLORS):
            ax = axes[r, c]
            v = df[f"{b1}mag"] - df[f"{b2}mag"]
            if r == 0:
                ax.set_title(f"{b1} − {b2}", color=INK)
            if r == nr - 1:
                ax.set_xlabel(f"{b1} − {b2} (mag)")
            if not np.isfinite(v).any():
                note(ax, f"no {b1} − {b2}\nin catalog", "upper left")
                continue
            ps = f"{b1}mag_ps" in df
            hist(ax, v, bins, CLASS_COLOR[name], "unresolved blend" if ps else None)
            if ps:
                hist(ax, df[f"{b1}mag_ps"] - df[f"{b2}mag_ps"], bins, None, "quasar images only",
                     filled=False)
            note(ax, f"median {np.nanmedian(v):.2f}\nσ {np.nanstd(v):.2f}")
        axes[r, 0].set_ylabel(f"{name}\nfraction of {ROW_UNIT.get(name, 'stars')}", color=INK,
                              fontweight="bold")
    # Blend vs quasar-only key sits above the panels so it never covers data.
    handles, labels = next((ax.get_legend_handles_labels() for ax in axes[-1]
                            if ax.get_legend_handles_labels()[0]), ([], []))
    if handles:  # only with the lensed-AGN catalog
        fig.legend(handles, [f"Lensed AGN: {l}" for l in labels], loc="upper right",
                   bbox_to_anchor=(0.995, 0.995), ncol=2, fontsize=NOTE_SIZE)
    fig.suptitle("Mean colors (stars: observed, include TRILEGAL extinction; "
                 "lensed AGN: no Galactic extinction)", x=0.01, ha="left",
                 fontsize=11, fontweight="bold", color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    save(fig, "04_colors.png")


def fig_color_corner(data):
    """Corner plot of the five adjacent colors, all three classes overlaid.

    Diagonal: normalized histograms. Off-diagonal: points plus density contours enclosing
    ~39% and ~86% of each class (the 1σ / 2σ levels of a 2-D Gaussian).
    """
    from scipy.ndimage import gaussian_filter

    labels = [f"{b1} − {b2}" for b1, b2 in COLORS]
    cols = {name: np.column_stack([data[name]["df"][f"{b1}mag"] - data[name]["df"][f"{b2}mag"]
                                   for b1, b2 in COLORS]) for name in PHOT_CLASSES}
    # Drop rows with any missing color, ignoring colors a class lacks entirely (lensed AGN: u − g).
    has = {name: np.isfinite(v).any(axis=0) for name, v in cols.items()}
    cols = {name: v[np.all(np.isfinite(v[:, has[name]]), axis=1)] for name, v in cols.items()}
    allv = np.vstack(list(cols.values()))
    lims = [(np.floor(lo * 4) / 4, np.ceil(hi * 4) / 4)
            for lo, hi in zip(np.nanpercentile(allv, 0.2, axis=0),
                              np.nanpercentile(allv, 99.8, axis=0))]
    nb = 60
    edges = [np.linspace(lo, hi, nb + 1) for lo, hi in lims]
    # most numerous drawn first; lensed AGN last so the small sample stays visible
    order = [n for n in ["Eclipsing binaries", "RR Lyrae", "Cepheids", "Lensed AGN"] if n in PHOT_CLASSES]
    k = len(COLORS)

    fig, axes = plt.subplots(k, k, figsize=(11, 11), sharex="col")
    for i in range(k):
        for j in range(k):
            ax = axes[i, j]
            if j > i:
                ax.set_visible(False)
                continue
            if i == j:
                for name in order:
                    if has[name][i]:
                        hist(ax, cols[name][:, i], edges[i], CLASS_COLOR[name])
                for p in ax.patches:
                    p.set_alpha(0.55)
                ax.set_yticklabels([])
                ax.set_title(labels[i], color=INK)
            else:
                drawn = [n for n in order if has[n][i] and has[n][j]]
                for name in drawn:
                    x, y = cols[name][:, j], cols[name][:, i]
                    ax.scatter(x, y, s=1.5, color=CLASS_COLOR[name],
                               alpha=0.08 if len(x) > 10000 else 0.25, lw=0,
                               rasterized=True)
                for name in drawn:
                    x, y = cols[name][:, j], cols[name][:, i]
                    H, xe, ye = np.histogram2d(x, y, bins=[edges[j], edges[i]])
                    H = gaussian_filter(H, 1.0)
                    flat = np.sort(H.ravel())[::-1]
                    cdf = np.cumsum(flat) / flat.sum()
                    levels = sorted({flat[np.searchsorted(cdf, q)] for q in (0.864, 0.393)})
                    if len(levels) < 2 or levels[0] <= 0:
                        continue
                    xc, yc = 0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1])
                    ax.contour(xc, yc, H.T, levels=levels, colors=CLASS_COLOR[name],
                               linewidths=[1.0, 1.6])
                ax.set_ylim(lims[i])
            ax.set_xlim(lims[j])
            if i == k - 1:
                ax.set_xlabel(f"{labels[j]} (mag)")
            else:
                ax.tick_params(labelbottom=False)
            if j == 0 and i > 0:
                ax.set_ylabel(f"{labels[i]} (mag)")
            elif j > 0:
                ax.tick_params(labelleft=False)
    handles = [plt.Line2D([], [], color=CLASS_COLOR[n], marker="o", ms=6, lw=1.6,
                          label=f"{n}  (N = {len(cols[n]):,})") for n in PHOT_CLASSES]
    fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.97, 0.93), fontsize=10)
    fig.text(0.62, 0.78, "Diagonal: fraction-normalized histograms.\n"
             "Contours: smoothed density enclosing ~39% (thick)\nand ~86% (thin) of each class.\n"
             "Milky Way members only (gc ≠ 5).\n"
             "Lensed AGN: unresolved blend (quasar images + host\n+ lens galaxy), "
             "no Galactic extinction.",
             ha="left", va="top", fontsize=11, color=INK_2)
    fig.suptitle("Color–color corner plot (stars include TRILEGAL extinction)", x=0.01,
                 ha="left", fontsize=11, fontweight="bold", color=INK)
    fig.tight_layout()
    save(fig, "09_color_corner.png")


def fig_cmd(data):
    fig, axes = plt.subplots(1, len(PHOT_CLASSES), figsize=(18, 4.6), sharex=True, sharey=True)
    for ax, name in zip(axes, PHOT_CLASSES):
        df = data[name]["df"]
        ax.scatter(df.gmag - df.rmag, df.rmag, s=3, color=CLASS_COLOR[name], alpha=0.45, lw=0)
        class_title(ax, name, len(df))
        ax.set_xlabel("g − r (mag)")
    note(axes[-1], "unresolved blend: quasar images\n+ host + lens galaxy, no extinction")
    axes[0].set_ylabel("r (mag)")
    axes[0].set_xlim(-0.5, 4.5)
    axes[0].set_ylim(24.2, 16.8)
    fig.suptitle("Color–magnitude diagrams", x=0.01, ha="left", fontsize=11, fontweight="bold",
                 color=INK, y=1.02)
    fig.tight_layout()
    save(fig, "05_color_magnitude.png")


def fig_periods(data, emp):
    bins = np.arange(-1.6, 2.01, 0.05)
    fig, axes = plt.subplots(1, 3, figsize=(14, 3.8), sharex=True)
    ceph, eb, ses = data["Cepheids"]["df"], data["Eclipsing binaries"]["df"], emp["sesar"]
    ax = axes[0]
    hist(ax, np.log10(ceph.period_d), bins, CLASS_COLOR["Cepheids"], "TRILEGAL period0 (used)")
    hist(ax, np.log10(emp["ogle"].P), bins, None, f"OGLE bulge templates (N = {len(emp['ogle'])})", filled=False)
    class_title(ax, "Cepheids", len(ceph))
    ax = axes[1]
    hist(ax, np.log10(ses.P), bins, CLASS_COLOR["RR Lyrae"], "Sesar+2010 ab + c (used)")
    class_title(ax, "RR Lyrae", len(ses), ", Sesar+2010 Stripe 82")
    note(ax, "TRILEGAL has no RR Lyrae periods", "upper left")
    ax = axes[2]
    hist(ax, np.log10(eb.period_d), bins, CLASS_COLOR["Eclipsing binaries"], "TRILEGAL p (used)")
    class_title(ax, "Eclipsing binaries", len(eb))
    for ax in axes:
        ax.set_xlabel("log10 period (days)")
        ax.legend(loc="upper right", fontsize=8.5)
        ax.set_ylim(top=ax.get_ylim()[1] * 1.3)
    axes[0].set_ylabel("fraction of stars")
    fig.suptitle("Period distributions  (Cepheid and EB cut: P < 100 d)", x=0.01, ha="left",
                 fontsize=11, fontweight="bold", color=INK, y=1.03)
    fig.tight_layout()
    save(fig, "06_periods.png")


def fig_amplitudes(data, emp):
    bins = np.arange(0, 2.51, 0.05)
    fig, axes = plt.subplots(1, 3, figsize=(14, 3.8), sharex=True)
    ogle, ses, eb = emp["ogle"], emp["sesar"], data["Eclipsing binaries"]["df"]
    ax = axes[0]
    hist(ax, ogle.Iamp, bins, CLASS_COLOR["Cepheids"], "OGLE peak-to-peak, I band")
    class_title(ax, "Cepheids", len(ogle), ", OGLE bulge")
    ax = axes[1]
    hist(ax, ses.rA, bins, CLASS_COLOR["RR Lyrae"], "Sesar+2010 peak-to-peak, r band")
    class_title(ax, "RR Lyrae", len(ses), ", Sesar+2010")
    ax = axes[2]
    depth = eb.depth_r[(eb.depth_r > 0) & (eb.depth_r < 99)]
    hist(ax, depth, bins, CLASS_COLOR["Eclipsing binaries"], "TRILEGAL primary eclipse depth, r band")
    over = (depth > bins[-1]).mean()
    class_title(ax, "Eclipsing binaries", len(depth))
    note(ax, f"{over:.1%} deeper than {bins[-1]:.1f} mag (off scale)\n"
             f"{(eb.depth_r >= 99).sum():,} sentinel depths (≥ 99) removed", "lower right")
    for ax in axes:
        ax.set_xlabel("amplitude (mag)")
        ax.legend(loc="upper right", fontsize=8.5)
    axes[0].set_ylabel("fraction of stars")
    fig.suptitle("Variability amplitudes (TRILEGAL has no pulsation amplitudes; empirical sets used)",
                 x=0.01, ha="left", fontsize=11, fontweight="bold", color=INK, y=1.03)
    fig.tight_layout()
    save(fig, "07_amplitudes.png")


def fig_components(data):
    gc_names = {1: "thin disk", 2: "thick disk", 3: "halo", 4: "bulge", 5: "Magellanic Cl."}
    fig, axes = plt.subplots(1, 3, figsize=(14, 2.8), sharex=True)
    for ax, name in zip(axes, CLASSES):
        df = pd.concat([data[name]["df"], data[name]["mc"]])
        frac = df.gc.value_counts(normalize=True).reindex(list(gc_names), fill_value=0)
        y = np.arange(len(gc_names))
        ax.barh(y, frac.values, color=CLASS_COLOR[name], height=0.7)
        ax.set_yticks(y, list(gc_names.values()))
        ax.invert_yaxis()
        for yy, v in zip(y, frac.values):
            ax.text(v + 0.01, yy, f"{v:.0%}", va="center", fontsize=7.5, color=INK)
        ax.set_xlim(0, 1.15)
        ax.set_xlabel("fraction of stars")
        ax.grid(axis="y", visible=False)
        class_title(ax, name, len(df))
    fig.suptitle("TRILEGAL Galactic component (gc)", x=0.01, ha="left", fontsize=11,
                 fontweight="bold", color=INK, y=1.05)
    fig.tight_layout()
    save(fig, "08_galactic_components.png")


def main():
    global PHOT_CLASSES
    data = load_all()
    if config.LENSED_AGN_CATALOG.exists():
        data["Lensed AGN"] = dict(df=load_lensed_agn(), mc=pd.DataFrame(), frac=np.nan)
    else:  # the forecast catalog is not distributed with this package; see data/readme.md
        print("no lensed-AGN catalog at", config.LENSED_AGN_CATALOG, "- magnitude and color figures without it")
        PHOT_CLASSES = CLASSES
    emp = load_empirical()
    for name in CLASSES:
        extra = f" (+{len(data[name]['mc'])} Magellanic Clouds)"
        print(f"{name}: N={len(data[name]['df'])}{extra}, sample fraction={data[name]['frac']}")
    if "Lensed AGN" in data:
        print(f"Lensed AGN: N={len(data['Lensed AGN']['df'])} (blended rmag 17-24)")
    fig_density_vs_latitude(data, load_agn())
    fig_sky_maps(data)
    fig_magnitudes(data)
    fig_colors(data)
    fig_color_corner(data)
    fig_cmd(data)
    fig_periods(data, emp)
    fig_amplitudes(data, emp)
    fig_components(data)


if __name__ == "__main__":
    main()
