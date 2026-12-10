"""Sky density of physical binary quasars, from the clustering of quasars on small scales.

Sigma_bin(<theta) = 0.5 * int dz (dN/dz) * n_c(z) * int_0^{R(theta,z)} 2 pi R w_p(R) dR

dN/dz, n_c: Rubin MAF QSO tables (Shen+20, as 2_agn_density.py), to a magnitude limit for both members.
w_p(R): the Porciani+2004 power law xi = (r/r0)^-gamma with r0 = 4.8 Mpc/h, gamma = 1.53 (quoted
  in Hennawi+2006 Sec VI.2), times the small-scale excess Hennawi+2006 measured: ~30 at
  R_prop ~ 10 kpc/h, ~10 below 40 kpc/h, ~7 at 100 kpc/h, ~2.5 at 300 kpc/h, 1 by 3 Mpc/h,
  interpolated in log-log. Below 10 kpc/h (theta < 1.2" at z ~ 2) the excess is an EXTRAPOLATION.

Calibration: Hennawi+2006 Sec VI.2 expects ~2-3e-5 companions with R_prop < 50 kpc/h per quasar for their
spectroscopic sample, and finds 26 new binaries from ~50,000 quasars at ~35% completeness, ie ~1.5e-3 per
quasar with i < 21 companions. __main__ prints what this code gets for each.
Binary pairs (|dv| < 2000 km/s) are physically unlike chance pairs: same z, similar colors.
Output: data/rates/binary_agn_density.csv, used by 5_pair_rates.py.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.cosmology import FlatLambdaCDM
from scipy.special import gamma as G
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))  # the Impostors/ folder
from impostors import config  # noqa: E402
TABLES = config.RUBIN_SIM_DATA / "maf/quasarNumberCounts"
COSMO = FlatLambdaCDM(H0=72, Om0=0.27)  # Hennawi+2006 cosmology
H = 0.72
R0, GAM = 4.8 / H, 1.53  # comoving Mpc
# (R_prop [kpc/h], excess over the large-scale power law), Hennawi+2006 abstract and Sec VII
EXC_R = np.array([10.0, 40.0, 100.0, 300.0, 3000.0])
EXC_F = np.array([30.0, 10.0, 7.0, 2.5, 1.0])


def excess(r_prop_kpch):
    return np.exp(np.interp(np.log(r_prop_kpch), np.log(EXC_R), np.log(EXC_F)))


def load_counts(band):
    """Differential counts per deg^2 per (mag bin, z bin) as a function of mag and z."""
    f = TABLES / f"Long_Table.LSST{band}.Shen20.A.Richards06.txt"
    with open(f) as fh:
        mags = np.array([float(x) for x in fh.readline().split()])  # bin edges
        zs = np.array([float(x) for x in fh.readline().split()])
    # rows = mag bins, columns = z bins; return bin centers/upper mag edges
    return mags[1:], 0.5 * (zs[1:] + zs[:-1]), np.loadtxt(f, skiprows=2).T  # shape (n_z, n_m)


def density(theta_max, maglim, band="r", use_excess=True, theta_min=0.0, zlim=(0.3, 5.8)):
    """Binaries per deg^2 with separation theta_min < theta < theta_max [arcsec], both members brighter than maglim."""
    mags, zs, tab = load_counts(band)
    mok = mags <= maglim
    dn = tab[:, mok].sum(axis=1)  # per deg^2 per z bin
    total = 0.0
    per_quasar = 0.0
    n_tot = 0.0
    for z, n in zip(zs, dn):
        if not zlim[0] < z < zlim[1] or n <= 0:
            continue
        dz = np.median(np.diff(zs))
        # comoving volume per deg^2 for this z bin [Mpc^3 / deg^2]
        dvol = COSMO.differential_comoving_volume(z).value * (np.pi / 180) ** 2 * dz
        nc = n / dvol
        da_com = COSMO.comoving_transverse_distance(z).value  # Mpc per radian, comoving
        rmax = np.radians(theta_max / 3600) * da_com
        rmin = np.radians(theta_min / 3600) * da_com
        R = np.geomspace(max(rmin, 1e-4), rmax, 200)
        wp = R * (R0 / R) ** GAM * G(0.5) * G((GAM - 1) / 2) / G(GAM / 2)
        if use_excess:
            r_prop_kpch = R / (1 + z) * 1e3 * H
            wp = wp * excess(r_prop_kpch)
        comp = np.trapezoid(2 * np.pi * R * wp, R) * nc  # clustered companions per quasar
        total += 0.5 * n * comp
        per_quasar += n * comp
        n_tot += n
    return total, per_quasar / max(n_tot, 1)


def companions_per_quasar_rprop(rprop_kpch, band, maglim, use_excess):  # primaries limited as companions
    """Mean clustered companions per quasar inside R_prop < rprop_kpch, for calibration."""
    mags, zs, tab = load_counts(band)
    dn = tab[:, mags <= maglim].sum(axis=1)
    out, tot = 0.0, 0.0
    dz = np.median(np.diff(zs))
    for z, n in zip(zs, dn):
        if not 0.7 < z < 3.0 or n <= 0:
            continue
        nc = n / (COSMO.differential_comoving_volume(z).value * (np.pi / 180) ** 2 * dz)
        R = np.geomspace(1e-4, rprop_kpch / 1e3 / H * (1 + z), 200)
        wp = R * (R0 / R) ** GAM * G(0.5) * G((GAM - 1) / 2) / G(GAM / 2)
        if use_excess:
            wp = wp * excess(R / (1 + z) * 1e3 * H)
        out += n * np.trapezoid(2 * np.pi * R * wp, R) * nc
        tot += n
    return out / tot


if __name__ == "__main__":
    print("Calibration, companions per quasar, R_prop < 50 kpc/h, 0.7 < z < 3, i < 21:")
    print(f"  i<19.1, no excess {companions_per_quasar_rprop(50, 'i', 19.1, False):.2e}  (Hennawi+2006 Sec VI.2: ~2-3e-5)")
    print(f"  i<21, with excess {companions_per_quasar_rprop(50, 'i', 21.0, True):.2e}  (Hennawi+2006 26 binaries / 50k / 0.35: ~1.5e-3)")
    rows = []
    for maglim in (21.0, 22.0, 23.0, 24.0):
        for th in (1.5, 3.0, 10.0):
            d_ex, cq = density(th, maglim, use_excess=True)
            d_no, _ = density(th, maglim, use_excess=False)
            rows.append(dict(rlim=maglim, theta_arcsec=th, binary_per_deg2=d_ex, large_scale_only_per_deg2=d_no, companions_per_quasar=cq))
    t = pd.DataFrame(rows)
    config.RATES.mkdir(parents=True, exist_ok=True)
    t.to_csv(config.RATES / "binary_agn_density.csv", index=False)
    print(t.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
