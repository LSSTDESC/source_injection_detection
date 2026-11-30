"""The real strongly lensed AGN (SL-AGN) reference sample: Shenming Fu's injections into DP1.

These are the injections Lantern trains on (its label = 1 class). Systems are from Padma's slsim
postage-stamp set, ``lens_finding_postage_stamps_dataset/3000sqdeg_lsst_1y_sample_merged_cleaned.h5``
(3,045 systems with lens galaxy, lensed host and quasar images). They were injected with
``source_injection_detection/SL_AGN`` into DP1 ECDFS visits (tract 5063, patch 14), then differenced
and measured with the same task configuration as ``imaging.py``. One folder = one visit with ~600
systems on a grid.

Versions (folder prefix in ``SHARED``):

* ``v2.0``, ``v2.0.1``, ``v2.0.2``: Lantern's positives (t2.0.4 to t2.0.8). Each visit stamp is the full
  system at one random slsim epoch; the template holds the epoch-mean stamp. Systems 0 to 3100.
* ``v3.1``, ``v3.1.1``, ``v3.1.2``: static lens + host stamp plus the quasar images as separate point
  sources with their slsim magnitude at a random epoch. Not yet used by Lantern.

In both, the epoch is drawn at random for each visit, and visits are drawn with replacement
(v2.0 has 40 distinct visits in 68 folders). Each sub-version (~1,000 systems) has 68 visit folders
of ~560-670 systems each, so a system is injected in ~40 of them (median 38 for v2.0*, 43 for v3.1*) and
detected in a median 5-9: unordered single-epoch detections, not a time-ordered light curve. Per-DIASource and per-system spatial statistics are valid;
light-curve features are not.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

from ..config import SLAGN_SHARED as SHARED
STAMPS_H5 = SHARED / "lens_finding_postage_stamps_dataset/3000sqdeg_lsst_1y_sample_merged_cleaned.h5"
LANTERN_POSITIVES = ("v2.0", "v2.0.1", "v2.0.2")
POINT_IMAGE_VERSIONS = ("v3.1", "v3.1.1", "v3.1.2")
MATCH_DEG = 0.00085  # Lantern's lagn_lookup max_sep (3.06 arcsec)


def _band(x):
    """SID writes ``band`` as a FilterLabel repr, e.g. 'FilterLabel(band="r", physical="r_03")'."""
    m = re.search(r'band="([ugrizy])"', str(x))
    return m.group(1) if m else str(x)


def folders(version, field="ecdfs", bands="ugrizy"):
    pat = re.compile(rf"^{re.escape(version)}_{field}_([{bands}])_(\d+)$")
    out = [(p, pat.match(p.name).group(1)) for p in sorted(SHARED.iterdir()) if pat.match(p.name)]
    return out


def _system_index(stamp_name: str) -> int:
    return int(str(stamp_name).split("system_")[1].split("_")[0])


def load_version(version, field="ecdfs"):
    """DIASources from one injection version, matched per visit to the injected systems.

    :return: ``(dia, injected, control)``.
        ``dia``: every DIASource from injected visits, with ``system`` (slsim index, -1 if
        unmatched), ``match_sep_arcsec``, ``version``, ``folder``.
        ``injected``: one row per (visit folder, system) injected, with ``detected`` (any match).
        ``control``: DIASources from the same visits processed without injection.
    """
    from astropy.table import Table
    from scipy.spatial import cKDTree

    dias, injs, ctrls = [], [], []
    for path, band in folders(version, field):
        cat_f = list(path.glob("inj_catalog_visit_*.fits"))
        dia_f = list(path.glob("injected_diaSources_tab_*.csv"))
        if not cat_f or not dia_f:
            continue
        cat = Table.read(cat_f[0])
        cat = cat[np.asarray(cat["source_type"]).astype(str) == "Stamp"].to_pandas()
        cat["system"] = [_system_index(s.decode() if isinstance(s, bytes) else s) for s in cat["stamp"]]
        d = pd.read_csv(dia_f[0])
        d["band"] = d["band"].map(_band)
        dec0 = np.radians(cat.dec.mean())
        tree = cKDTree(np.c_[cat.ra * np.cos(dec0), cat.dec])
        dist, idx = tree.query(np.c_[d.ra * np.cos(dec0), d.dec], k=1)
        m = dist <= MATCH_DEG
        d["system"] = np.where(m, cat.system.to_numpy()[idx], -1)
        d["match_sep_arcsec"] = dist * 3600
        d["version"], d["folder"] = version, path.name
        dias.append(d)
        hit = set(d.system[m])
        injs.append(pd.DataFrame({"folder": path.name, "version": version, "band": band, "visit": int(d.visit.iloc[0]) if len(d) else -1,
                                  "system": cat.system, "detected": cat.system.isin(hit)}))
        for f in path.glob("diaSources_tab_*.csv"):
            c = pd.read_csv(f)
            c["band"] = c["band"].map(_band)
            c["version"], c["folder"] = version, path.name
            ctrls.append(c)
    return pd.concat(dias, ignore_index=True), pd.concat(injs, ignore_index=True), pd.concat(ctrls, ignore_index=True)


def load(versions=LANTERN_POSITIVES, field="ecdfs"):
    parts = [load_version(v, field) for v in versions]
    return tuple(pd.concat([p[i] for p in parts], ignore_index=True) for i in range(3))


def system_metadata(systems, band="i"):
    """Per-system truth from the slsim HDF5: Einstein radius, image count and separation, magnitudes.

    Valid for the v3.1 versions only: they index ``STAMPS_H5`` (3,045 systems). The v2.0 versions use
    system numbers up to 3,100 from an earlier version of the file, so their indices do not map here.
    """
    import h5py

    rows = []
    with h5py.File(STAMPS_H5, "r") as f:
        for s in np.unique(systems):
            key = f"lsst_lens_{int(s)}"
            if key not in f:
                continue
            g = f[key]
            md = g["metadata"].attrs
            n = len(g["light_curves"])
            ra = np.array([md[f"point_source_light_{band}_ra_image_{j}"] for j in range(n)])
            dec = np.array([md[f"point_source_light_{band}_dec_image_{j}"] for j in range(n)])
            sep = np.max(np.hypot(ra[:, None] - ra[None], dec[:, None] - dec[None]))
            mags = [np.mean(g["light_curves"][f"image_{j}"][band][:]) for j in range(n)]
            rows.append(dict(system=int(s), theta_E=float(md["deflector_mass_theta_E"]), z_lens=float(md["deflector_redshift"]),
                             n_images=n, max_sep_arcsec=float(sep), ps_mag_brightest=float(np.min(mags)),
                             ps_mag_total=float(-2.5 * np.log10(np.sum(10 ** (-0.4 * np.array(mags))))),
                             lens_mag=float(md[f"deflector_light_{band}_magnitude"])))
    return pd.DataFrame(rows)
