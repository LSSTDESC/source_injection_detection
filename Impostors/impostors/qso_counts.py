"""Quasar number counts from Rubin MAF (QSONumberCountsMetric), as in scripts/rates/2_agn_density.py."""
import warnings

import numpy as np


def qso_counts(band="r", qlf_module="Shen20", qlf_model="A", sed_model="Richards06",
               zmin=0.3, zmax=None):
    """Cumulative quasar counts N(< m) per deg^2 from Rubin's QSONumberCountsMetric tables.

    Uses the metric's own interpolator, so this is the same number MAF reports.
    :return: (function m -> N(<m) per deg^2, metric instance)
    """
    from rubin_sim.maf.metrics import QSONumberCountsMetric

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        met = QSONumberCountsMetric(band, qlf_module=qlf_module, qlf_model=qlf_model,
                                    sed_model=sed_model, zmin=zmin, zmax=zmax)

    def cum(m):
        m = np.atleast_1d(np.asarray(m, dtype=float))
        out = np.array([met.nqso_cumulative(met.zmax, mm) - met.nqso_cumulative(met.zmin, mm)
                        for mm in m.ravel()]).reshape(m.shape)
        return out

    return cum, met
