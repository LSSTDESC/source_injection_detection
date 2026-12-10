"""Sequential random_id-sliced TAP queries (resumable): the EB and RR Lyrae 1% parent tables in data/inputs.
Usage: python query_parent_slices.py {eb|rrl}
random_id spans 0-100, so slicing [0, 1) gives a 1% random sample of the table.
Each slice is appended to data/inputs/<name>_parent_1pct.csv as it finishes; slices already in
data/inputs/<name>_1pct.done are skipped on restart. When all are done the table is gzipped to the
<name>_parent_1pct.csv.gz the package reads. Run Data Lab queries one at a time."""
import gzip, shutil, sys, time
from pathlib import Path
import pyvo

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # the Impostors/ folder
from impostors.config import INPUTS  # noqa: E402

TAP_URL = "https://datalab.noirlab.edu/tap"
MAX_WAIT = 300

QUERIES = {
    # 10 slices of width 0.1: the 0.1% EB pilot (one slice of this size) took 31 s.
    "eb": (0.1, """
        SELECT ra, dec, gall, galb, p, i, e, a, delta_r1, delta_r2, gc, mu0, av,
               c1_m_ini, c2_m_ini, c1_logte, c2_logte, c1_label, c2_label, c1_period0, c2_period0,
               c3_umag, c3_gmag, c3_rmag, c3_imag, c3_zmag, c3_ymag, random_id
        FROM lsst_sim.simdr2_binary
        WHERE random_id >= {lo} AND random_id < {hi}
          AND delta_r1 NOT IN ('0', 'NaN')
          AND p > 0 AND p < 0.27 AND c3_rmag BETWEEN 17.0 AND 24.0"""),
    # 100 slices of width 0.01: wider slices made the server fall back to a full-table scan.
    "rrl": (0.01, """
        SELECT ra, dec, gall, galb, m_ini, label, logl, logte, logg, m_h, logage, gc, av, mu0,
               umag, gmag, rmag, imag, zmag, ymag, random_id
        FROM lsst_sim.simdr2
        WHERE random_id >= {lo} AND random_id < {hi}
          AND label = 4 AND m_ini BETWEEN 0.5 AND 0.8
          AND logte BETWEEN 3.78 AND 3.87 AND rmag BETWEEN 17.0 AND 24.0"""),
}

name = sys.argv[1]
width, query = QUERIES[name]
nslices = round(1.0 / width)
out, done_file = INPUTS / f"{name}_parent_1pct.csv", INPUTS / f"{name}_1pct.done"
done = set(done_file.read_text().split()) if done_file.exists() else set()
service = pyvo.dal.TAPService(TAP_URL)
total, t_start = 0, time.time()
for k in range(nslices):
    lo, hi = round(width * k, 4), round(width * (k + 1), 4)
    if str(k) in done:
        continue
    for attempt in (1, 2):
        try:
            job = service.submit_job(query.format(lo=lo, hi=hi), maxrec=2_000_000)
            job.run()
            t0 = time.time()
            while job.phase not in ("COMPLETED", "ERROR", "ABORTED") and time.time() - t0 < MAX_WAIT:
                time.sleep(5)
            phase, dt = job.phase, time.time() - t0
            if phase != "COMPLETED":
                try:
                    job.abort()
                except Exception:
                    pass
                raise RuntimeError(f"phase={phase} after {dt:.0f}s")
            df = job.fetch_result().to_table().to_pandas()
            df.to_csv(out, mode="a", header=not out.exists(), index=False)
            with done_file.open("a") as f:
                f.write(f"{k}\n")
            total += len(df)
            print(f"[{name} slice {k+1}/{nslices}] rows={len(df)} ({dt:.0f}s) cumulative={total}", flush=True)
            break
        except Exception as e:
            print(f"[{name} slice {k+1}/{nslices}] attempt {attempt} FAILED: {e}", flush=True)
print(f"[{name}] DONE total_rows_this_run={total} elapsed={time.time()-t_start:.0f}s", flush=True)
if out.exists() and len(set(done_file.read_text().split())) == nslices:
    with open(out, "rb") as a, gzip.open(out.with_suffix(".csv.gz"), "wb") as b:
        shutil.copyfileobj(a, b)
    print("wrote", out.with_suffix(".csv.gz"), flush=True)
