"""Shared figure style and the population figures used in the notebooks.

    from impostors import plots
    plots.cmd(mags)             # mags: {kind: DataFrame with ugrizy columns "umag" ... "ymag"}
    plots.color_corner(mags)
"""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

# One color per class, in a fixed order, used in every notebook figure.
CLASS_COLORS = {"agn": "#2a78d6", "rrl": "#eb6834", "eb": "#1baf7a", "cep": "#eda100",
                "star_bright": "#e87ba4", "star_dim": "#6250d6", "star": "#8a5fc7", "SLAGN": "#1f1f1e"}
CLASS_NAMES = {"agn": "AGN", "rrl": "RR Lyrae", "eb": "eclipsing binary", "cep": "Cepheid",
               "star_bright": "static star, r < 20", "star_dim": "static star, r > 20", "star": "static star",
               "SLAGN": "lensed AGN (slsim, blend)"}
INK, INK_2, GRID = "#1f1f1e", "#5f5e58", "#e6e4dc"
COLORS = ["u-g", "g-r", "r-i", "i-z", "z-y"]


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    return ax


def _color(d, c):
    a, b = c.split("-")
    return d[f"{a}mag"] - d[f"{b}mag"]


def cmd(mags, color="g-r", band="r", ax=None, xlim=(-0.6, 3.6), ylim=(24.2, 16.8), order=None):
    """All classes on one color-magnitude diagram: faint points, and a 68% contour per class on top."""
    if ax is None:
        _, ax = plt.subplots(figsize=(7.5, 6), layout="constrained")
    kinds = order or list(mags)
    for kind in kinds:
        d = mags[kind]
        ax.scatter(_color(d, color), d[f"{band}mag"], s=3, alpha=0.3, color=CLASS_COLORS[kind], lw=0, rasterized=True)
    for kind in kinds:
        d = mags[kind]
        _contour(ax, _color(d, color).to_numpy(), d[f"{band}mag"].to_numpy(), CLASS_COLORS[kind], gridsize=60, smooth=2.5)
    handles = [plt.Line2D([], [], color=CLASS_COLORS[k], marker="o", ms=5, lw=1.4, label=f"{CLASS_NAMES[k]}  (N = {len(mags[k]):,})")
               for k in kinds]
    ax.legend(handles=handles, frameon=False, fontsize=8.5, loc="upper right", title="points, and 68% contours", title_fontsize=8)
    ax.set(xlim=xlim, ylim=ylim, xlabel=color.replace("-", " − "), ylabel=band)
    style(ax)
    return ax


def _contour(ax, x, y, color, levels=(0.68,), gridsize=80, smooth=1.5):
    """Contours of a smoothed 2D histogram enclosing the given fractions of the points."""
    from scipy.ndimage import gaussian_filter

    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 30:
        return
    xr, yr = np.percentile(x, [0.5, 99.5]), np.percentile(y, [0.5, 99.5])
    pad = lambda r: (r[0] - 0.3 * np.ptp(r), r[1] + 0.3 * np.ptp(r))
    h, xe, ye = np.histogram2d(x, y, gridsize, range=[pad(xr), pad(yr)])
    h = gaussian_filter(h, smooth)
    s = np.sort(h.ravel())[::-1]
    cum = np.cumsum(s) / s.sum()
    lv = sorted({s[np.searchsorted(cum, f)] for f in levels})
    ax.contour(0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1]), h.T, levels=lv, colors=[color], linewidths=1.4)


def color_corner(mags, colors=COLORS, lims=None):
    """Corner plot of LSST colors: per-class histograms on the diagonal, points + 68% contours below it."""
    lims = lims or {"u-g": (-0.5, 4.0), "g-r": (-0.5, 3.5), "r-i": (-0.5, 2.6), "i-z": (-0.4, 1.8), "z-y": (-0.4, 1.2)}
    k = len(colors)
    fig, axes = plt.subplots(k, k, figsize=(2.1 * k, 2.1 * k), layout="constrained")
    cols = {kind: {c: _color(d, c).to_numpy() for c in colors} for kind, d in mags.items()}
    for i, cy in enumerate(colors):
        for j, cx in enumerate(colors):
            ax = axes[i, j]
            if j > i:
                ax.set_visible(False)
                continue
            style(ax)
            if i == j:
                bins = np.linspace(*lims[cx], 50)
                for kind, c in cols.items():
                    ax.hist(c[cx], bins, density=True, histtype="step", lw=1.5, color=CLASS_COLORS[kind])
                ax.set_yticks([])
            else:
                for kind, c in cols.items():
                    ax.scatter(c[cx], c[cy], s=1.5, alpha=0.25, color=CLASS_COLORS[kind], lw=0, rasterized=True)
                for kind, c in cols.items():
                    _contour(ax, c[cx], c[cy], CLASS_COLORS[kind])
                ax.set_ylim(lims[cy])
                if j == 0:
                    ax.set_ylabel(cy.replace("-", " − "))
                else:
                    ax.set_yticklabels([])
            ax.set_xlim(lims[cx])
            if i == k - 1:
                ax.set_xlabel(cx.replace("-", " − "))
            else:
                ax.set_xticklabels([])
    handles = [plt.Line2D([], [], color=CLASS_COLORS[kind], lw=2, label=f"{CLASS_NAMES[kind]}  (N = {len(mags[kind]):,})")
               for kind in mags]
    fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.98, 0.97), frameon=False, fontsize=10,
               title="Diagonal: normalized histograms.\nBelow: points and 68% contours.", title_fontsize=9,
               alignment="left")
    return fig


# Cutout style from the v4 injection figures (injection_pipeline/plot_vs_slagn.py): frames by group,
# cyan circles at injected positions, pink crosses at measured DIASources.
GROUP_COLORS = {"SL-AGN": "#c8102e", "variable pairs": "#2a78d6", "static-star pairs": "#138a60"}
PAIR_GROUP = {"SLAGN": "SL-AGN",
              **{k: "variable pairs" for k in ("AGN+AGN", "binaryAGN", "RRL+AGN", "EB+AGN", "CEP+AGN", "RRL+RRL", "EB+RRL", "AGN+STARdim")},
              **{k: "static-star pairs" for k in ("AGN+STARbright", "EB+EB", "STARbright+STARbright", "STARbright+STARdim")}}
TRUTH_STYLE = dict(s=110, facecolor="none", edgecolor="#00e5ff", lw=2.0)
DIA_STYLE = dict(s=150, marker="x", color="#ff3fa4", lw=2.8)
