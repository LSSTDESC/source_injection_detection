"""Compare the fast sphere EB model against PHOEBE for sampled detached systems (r band, one band pass per system).

PHOEBE with blackbody atmospheres, irradiation off, and limb darkening on. Writes figures/validation/phoebe_crosscheck.csv. Needs PHOEBE 2 (pip install phoebe).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))  # the Impostors/ folder
from impostors import config  # noqa: E402
from impostors.populations import get_population  # noqa: E402

import phoebe  # noqa: E402

phoebe.logger(clevel="ERROR")
rng = np.random.default_rng(11)
src = [s for s in get_population("eb").draw(300, rng) if s.max_depth("r", 3000) > 0.03]
rows = []
for s in src[:10]:
    p = s.params
    q = min(p["c2_mass"] / p["c1_mass"], 5)
    try:
        b = phoebe.default_binary()
        b.set_value("period@binary", p["period_d"])
        b.set_value("sma@binary", s.a)
        b.set_value("q@binary", q)
        b.set_value("ecc@binary", s.e)
        b.set_value("per0@binary", np.degrees(s.omega))
        b.set_value("incl@binary", p["inc_deg"])
        for c, r, t in (("primary", s.r1, p.get("teff1", 5800)), ("secondary", s.r2, p.get("teff2", 5000))):
            b.set_value(f"requiv@{c}", r)
        b.set_value_all("ntriangles", 800)
        # Light ratio is taken from the component fluxes rather than from Teff.
        f1, f2 = s.f1["r"], s.f2["r"]
        phases = np.linspace(-0.5, 0.5, 201)
        times = phases * p["period_d"]
        b.add_dataset("lc", compute_times=times, passband="LSST:r", dataset="lc01")
        b.set_value_all("atm", "blackbody")
        b.set_value_all("ld_mode", "manual")
        b.set_value_all("ld_func", "linear")
        b.set_value_all("ld_coeffs", [0.5])
        b.set_value_all("ld_mode_bol", "manual")
        b.set_value("pblum_mode", "decoupled")
        b.set_value("pblum@primary@lc01", 4 * np.pi * f1 / (f1 + f2))
        b.set_value("pblum@secondary@lc01", 4 * np.pi * f2 / (f1 + f2))
        b.run_compute(irrad_method="none", model="mod1")
        fl = b.get_value("fluxes@lc01@mod1@model")
        dep_ph = float(-2.5 * np.log10(fl.min() / np.percentile(fl, 95)))
        rows.append(dict(P=p["period_d"], e=s.e, inc=p["inc_deg"], r1=s.r1, r2=s.r2, a=s.a, f2_f1=f2 / f1, depth_model=s.max_depth("r", 20000), depth_phoebe=dep_ph))
        print(rows[-1], flush=True)
    except Exception as ex:
        import traceback

        print("fail", traceback.format_exc()[-400:], flush=True)
    (config.FIGURES / "validation").mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(config.FIGURES / "validation/phoebe_crosscheck.csv", index=False)
