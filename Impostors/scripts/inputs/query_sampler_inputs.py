"""Re-query LSST-SIM DR2 with the extra physical columns the correlated samplers need.

Same selections as the data/inputs/ parents (eb_parent_1pct, rrl_parent_1pct, cepheid_parent_fullsky), with mass/logl/logg/m_h/mu0/av added and,
for binaries, per-component ugrizy so eclipse depth can be derived per band.
Anonymous async TAP in slices, one at a time. The Cepheid query is full-table (5.6 h last time) and is not run
by default: data/inputs/cepheid_parent_fullsky.csv is used instead.
Usage: python query_sampler_inputs.py eb allstars rrl  (resumable)
"""
import re
import sys
import time
from pathlib import Path

import pandas as pd
import pyvo

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from impostors.config import SAMPLER_INPUTS as OUT  # noqa: E402
UG = "umag,gmag,rmag,imag,zmag,ymag"
COMMON = f"ra,dec,gall,galb,gc,m_ini,mass,label,logl,logte,logg,m_h,logage,mu0,av,{UG}"
COMP = ",".join(f"c{k}_{b}mag" for k in (1, 2, 3) for b in "ugrizy")
QUERIES = {
    # random_id is uniform in 0-100, so random_id < X is an X% sample.
    "rrl": f"""SELECT {COMMON},random_id FROM lsst_sim.simdr2
        WHERE label=4 AND m_ini BETWEEN 0.5 AND 0.8 AND logte BETWEEN 3.78 AND 3.87
          AND rmag BETWEEN 17 AND 24 AND random_id < 0.5""",
    "cepheid": f"""SELECT {COMMON},period0,period1,pmode FROM lsst_sim.simdr2
        WHERE period0 > 0 AND label IN (4,5,6) AND m_ini BETWEEN 4 AND 20
          AND rmag BETWEEN 17 AND 24""",
    "eb": f"""SELECT ra,dec,gall,galb,gc,p,a,e,i,delta_r1,delta_r2,mu0,av,m_h,logage,
          c1_mass,c2_mass,c1_logl,c2_logl,c1_logte,c2_logte,c1_logg,c2_logg,c1_label,c2_label,{COMP},random_id
        FROM lsst_sim.simdr2_binary
        WHERE delta_r1 NOT IN ('0','NaN') AND p > 0 AND p < 0.27
          AND c3_rmag BETWEEN 17 AND 24 AND random_id < 0.2""",
    # all stars, including the static ones: the density and properties of non-varying pair members
    "allstars": f"""SELECT {COMMON},random_id FROM lsst_sim.simdr2
        WHERE rmag < 25 AND random_id < 0.02""",
}

# width (percent), count. Known-good widths from scripts/inputs/query_parent_slices.py: wider RRL slices made the
# server fall back to a full-table scan. A 0.1% EB slice takes ~20 s when the service is healthy.
SLICES = {"eb": (0.1, 3), "rrl": (0.01, 50), "allstars": (0.001, 20)}
MAX_WAIT = 400


def run(name):
    svc = pyvo.dal.TAPService("https://datalab.noirlab.edu/tap")
    width, n = SLICES[name]
    base = re.sub(r"random_id < [0-9.]+", "random_id >= {lo} AND random_id < {hi}", QUERIES[name])
    out, tabs, done_k = OUT / f"{name}_sampler_input.parquet", [], 0
    if out.exists():
        tabs, done_k = [pd.read_parquet(out)], int((OUT / f"{name}.done").read_text())
    for k in range(done_k, n):
        q = base.format(lo=round(k * width, 4), hi=round((k + 1) * width, 4))
        for attempt in range(8):
            # The service sometimes stops answering for minutes: every call may time out, so retry.
            try:
                t0 = time.time()
                job = svc.submit_job(q, maxrec=5000000)
                job.run()
                while job.phase not in ("COMPLETED", "ERROR", "ABORTED") and time.time() - t0 < MAX_WAIT:
                    time.sleep(10)
                if job.phase == "COMPLETED":
                    tabs.append(job.fetch_result().to_table().to_pandas())
                    print(name, k, len(tabs[-1]), f"{time.time() - t0:.0f}s", flush=True)
                    pd.concat(tabs, ignore_index=True).to_parquet(out)
                    (OUT / f"{name}.done").write_text(str(k + 1))
                    break
                print(name, k, "attempt", attempt, job.phase, flush=True)
                job.abort()
            except Exception as e:
                print(name, k, "attempt", attempt, "exception", str(e)[:120], flush=True)
                time.sleep(60)
        else:
            raise RuntimeError(f"slice {k} failed")
    print(name, "DONE rows", sum(map(len, tabs)), "sampled percent", width * n, flush=True)


for nm in sys.argv[1:]:
    run(nm)
