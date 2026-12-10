"""Draw pair combos: sampled source pairs with a separation drawn for chance alignment.

Physical binary quasars get matched redshift and color (Hennawi+2006: |dv| < 2000 km/s), since
that is what makes them hard to separate from lenses.
"""
from __future__ import annotations

import numpy as np

from ..populations import get_population
from .grid import Combo

# label -> (population of component A, population of component B)
PAIR_TYPES = {
    "AGN+AGN": ("agn", "agn"), "binaryAGN": ("agn", "agn_twin"),
    "AGN+STARbright": ("agn", "star_bright"), "AGN+STARdim": ("agn", "star_dim"),
    "RRL+AGN": ("rrl", "agn"), "EB+AGN": ("eb", "agn"), "CEP+AGN": ("cep", "agn"),
    "RRL+RRL": ("rrl", "rrl"), "EB+EB": ("eb", "eb"), "EB+RRL": ("eb", "rrl"),
    "STARbright+STARbright": ("star_bright", "star_bright"), "STARbright+STARdim": ("star_bright", "star_dim"),
    "SLAGN": ("slagn", "slagn"),
}
DEFAULT_LABELS = list(PAIR_TYPES)


def chance_separation(rng, lo=0.3, hi=3.0):
    """Chance alignments have p(sep) proportional to sep."""
    return float(np.sqrt(rng.uniform(lo**2, hi**2)))


def _agn_twin(agn_src, rng):
    """A second AGN at the same redshift and with the same colors, within a magnitude spread.
    Only the driver differs, as the two nuclei vary independently."""
    from ..sources import BANDS, DRWAGN

    dm = rng.uniform(0, 1.5)
    p = dict(agn_src.params)
    return DRWAGN({b: agn_src.mean_mags[b] + dm for b in BANDS}, p, int(rng.integers(2**31)))


def draw_combo(combo_id, label, rng, b_range=(30, 90), sep_range=(0.3, 3.0)):
    a, b = PAIR_TYPES[label]
    if label == "SLAGN":
        from . import slagn_source

        system = int(rng.integers(slagn_source.n_systems()))
        srcs, p = slagn_source.load_system(system)
        return Combo(combo_id, label, srcs, p["max_sep_arcsec"], 0.0, {"params": p})
    sa = get_population(a).draw(1, rng, b_range)[0]
    sb = _agn_twin(sa, rng) if b == "agn_twin" else get_population(b).draw(1, rng, b_range)[0]
    return Combo(combo_id, label, [sa, sb], chance_separation(rng, *sep_range), rng.uniform(0, 360))


def describe(c: Combo) -> dict:
    """Flat row for the combo table: the truth labels for this combo."""
    row = dict(combo_id=c.combo_id, label=c.label, sep_arcsec=c.sep_arcsec, pa_deg=c.pa_deg)
    for k, s in enumerate(c.sources):
        row[f"kind_{k}"] = s.kind
        for band in "ugrizy":
            row[f"mean_{band}_{k}"] = s.mean_mag(band)
        for key in ("system", "theta_E", "z_lens", "magnification", "period_d", "z", "M_i", "tau_obs_d", "rr_type", "e", "inc_deg", "gc", "logte", "m_h"):
            if key in s.params:
                row[f"{key}_{k}"] = s.params[key]
    return row
