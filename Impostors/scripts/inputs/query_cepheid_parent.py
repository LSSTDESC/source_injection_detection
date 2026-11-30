"""The Cepheid parent table, data/inputs/cepheid_parent_fullsky.csv: every LSST-SIM DR2 Cepheid in the
footprint (r 17-24, m_ini 4-20). Needs a Data Lab account (DL_USER, DL_PASS); takes ~5.6 h.
Usage: python query_cepheid_parent.py cepheid
"""
import os, sys, time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # the Impostors/ folder
from impostors.config import INPUTS  # noqa: E402
from dl import authClient as ac, queryClient as qc

token = ac.login(os.environ["DL_USER"], os.environ["DL_PASS"])

QUERIES = {
    "cepheid": """SELECT TOP 8000 ra, dec, gall, galb, period0, period1, m_ini, label, logl, logte, gc, rmag,
               umag, gmag, imag, zmag, ymag, gaia_gmag, g_bpmag, g_rpmag
        FROM lsst_sim.simdr2
        WHERE period0 > 0 AND label IN (4,5,6) AND m_ini BETWEEN 4.0 AND 20.0
          AND rmag BETWEEN 17.0 AND 24.0""",
}

name = sys.argv[1]
jid = qc.query(token, adql=QUERIES[name], fmt='csv', async_=True)
print(f"[{name}] job_id={jid}", flush=True)
t0 = time.time()
while True:
    s = qc.status(token, jid)
    print(f"[{name}] status={s} elapsed={time.time()-t0:.0f}s", flush=True)
    if s in ("COMPLETED", "ERROR", "ABORTED"):
        break
    time.sleep(10)
if s == "COMPLETED":
    res = qc.results(token, jid)
    with open(INPUTS / "cepheid_parent_fullsky.csv", "w") as f:
        f.write(res)
    print(f"[{name}] saved, bytes={len(res)}", flush=True)
else:
    print(f"[{name}] FAILED: {s}", flush=True)
