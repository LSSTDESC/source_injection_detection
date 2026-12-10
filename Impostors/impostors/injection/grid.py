"""Grid of repeated, identical pair instances, fixed on the sky.

A *combo* is one sampled pair: two sources with fixed physical properties, a separation, a
position angle and a light curve. Each combo is repeated at many grid cells, and all instances
share their light curve, so differences among instances measure image-level effects (position
on the chip, nearby real sources, background), not population scatter.

Sky positions are fixed once and used for all visits and the template. Each visit gets its own
magnitudes, not its own positions.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd


@dataclass
class Combo:
    combo_id: int
    label: str  # e.g. "RRL+AGN"
    sources: list  # Source objects, usually 2
    sep_arcsec: float
    pa_deg: float
    meta: dict = field(default_factory=dict)

    def offsets_deg(self, dec):
        """(d_ra, d_dec) of each component from the cell center. Sources with an ``offset_arcsec``
        (east, north) attribute, the slsim lens components, are placed there. Otherwise the two
        components straddle the center with the separation between them."""
        if all(hasattr(s, "offset_arcsec") for s in self.sources):
            o = np.array([s.offset_arcsec for s in self.sources], float) / 3600
            return np.c_[o[:, 0] / np.cos(np.radians(dec)), o[:, 1]]
        half = self.sep_arcsec / 2 / 3600
        pa = np.radians(self.pa_deg)
        dd, dr = half * np.cos(pa), half * np.sin(pa) / np.cos(np.radians(dec))
        return np.array([[dr, dd], [-dr, -dd]])


def make_grid(ra_cen, dec_cen, width_arcmin, spacing_arcsec=30.0):
    """Square grid of cell centers. Spacing must comfortably exceed the kernel plus the pair:
    30 arcsec = 150 LSST pixels, so neighboring instances do not blend or share a footprint."""
    n = int(np.floor(width_arcmin * 60 / spacing_arcsec)) + 1
    off = (np.arange(n) - (n - 1) / 2) * spacing_arcsec / 3600
    dd, rr = np.meshgrid(off, off)
    return pd.DataFrame({"cell": np.arange(n * n), "ra": ra_cen + rr.ravel() / np.cos(np.radians(dec_cen)),
                         "dec": dec_cen + dd.ravel()})


def build_layout(combos: list[Combo], cells: pd.DataFrame, rng=None) -> pd.DataFrame:
    """Assign cells to combos as evenly as possible, shuffled so a combo is not tied to a chip
    region. Returns one row per injected component: cell, combo_id, component, ra, dec."""
    rng = np.random.default_rng(rng)
    ids = np.resize([c.combo_id for c in combos], len(cells))
    rng.shuffle(ids)
    by_id = {c.combo_id: c for c in combos}
    rows = []
    for (_, cell), cid in zip(cells.iterrows(), ids):
        c = by_id[cid]
        off = c.offsets_deg(cell.dec)
        for k, s in enumerate(c.sources):
            rows.append(dict(cell=int(cell.cell), combo_id=int(cid), label=c.label, component=k, kind=s.kind,
                             sep_arcsec=c.sep_arcsec, ra=cell.ra + off[k, 0], dec=cell.dec + off[k, 1],
                             ra_cell=cell.ra, dec_cell=cell.dec))
    return pd.DataFrame(rows)


def visit_catalog(layout: pd.DataFrame, combos: list[Combo], band: str, mjd: float, source_type="Star",
                  stamp_dir=None, rotation_deg=0.0):
    """Injection catalog for one visit: the light curve of each component at this visit's epoch.
    Stamp components (``is_stamp``, the slsim static lens + host) are written to ``stamp_dir``,
    rotated by the visit's boresight angle as SID SL_AGN does."""
    mags = {}
    for c in combos:
        for k, s in enumerate(c.sources):
            mags[(c.combo_id, k)] = float(np.ravel(s.mag(np.array([mjd]), band))[0])
    m = np.array([mags[(c, k)] for c, k in zip(layout.combo_id, layout.component)])
    return _table(layout, m, source_type, _stamps(layout, combos, band, stamp_dir, rotation_deg))


def template_catalog(layout: pd.DataFrame, combos: list[Combo], band: str, template_mjds, source_type="Star", stamp_dir=None):
    """Injection catalog for the template. A coadd holds the flux-mean over its input epochs.
    Stamp components are not rotated (SID SL_AGN convention for the template)."""
    mags = {(c.combo_id, k): s.template_mag(band, template_mjds)
            for c in combos for k, s in enumerate(c.sources)}
    m = np.array([mags[(c, k)] for c, k in zip(layout.combo_id, layout.component)])
    return _table(layout, m, source_type, _stamps(layout, combos, band, stamp_dir, 0.0))


def _stamps(layout, combos, band, stamp_dir, rotation_deg):
    """Stamp file per layout row ('' for point sources); one file per stamp combo, shared by its cells."""
    paths = np.full(len(layout), "", dtype=object)
    by_id = {c.combo_id: c for c in combos}
    is_stamp = np.array([getattr(by_id[c].sources[k], "is_stamp", False) for c, k in zip(layout.combo_id, layout.component)])
    if not is_stamp.any():
        return None
    if stamp_dir is None:
        raise ValueError("this layout has stamp components; pass stamp_dir")
    from pathlib import Path

    Path(stamp_dir).mkdir(parents=True, exist_ok=True)
    done = {}
    for i in np.where(is_stamp)[0]:
        cid, k = int(layout.combo_id.iloc[i]), int(layout.component.iloc[i])
        if (cid, k) not in done:
            done[(cid, k)] = str(by_id[cid].sources[k].write_stamp(band, Path(stamp_dir) / f"combo{cid}_{k}_{band}.fits", rotation_deg))
        paths[i] = done[(cid, k)]
    return paths


def _table(layout, mags, source_type, stamps=None):
    from astropy.table import Table

    types = [source_type] * len(layout) if stamps is None else ["Stamp" if s else source_type for s in stamps]
    cols = {"injection_id": np.arange(len(layout)), "ra": layout.ra.to_numpy(), "dec": layout.dec.to_numpy(),
            "source_type": types, "mag": mags}
    if stamps is not None:
        cols["stamp"] = [str(s) for s in stamps]
    cols.update({"cell": layout.cell.to_numpy(), "combo_id": layout.combo_id.to_numpy(), "component": layout.component.to_numpy()})
    return Table(cols)
