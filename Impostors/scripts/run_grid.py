#!/usr/bin/env python
"""Mass-inject a grid of impostor pair combos and run DIA on every epoch.

Stage 1  python run_grid.py plan --name pilot ...     draw combos, build grid, assign epochs
Stage 2  python run_grid.py run  --name pilot -j 4    process epochs (resumable: done epochs skip)
Stage 3  python run_grid.py collect --name pilot      merge outputs, match to the grid, summarize

Every grid position is fixed on the sky. Each epoch gets a real visit image, an OpSim MJD, and
each source's magnitude at that MJD. The template gets each source's flux-mean over first-year epochs
in that band. Outputs: runs/<name>/{config.json,combos.pkl,combos.csv,layout.parquet,epochs.parquet,
templates/,dia/,summary_*.csv}.
"""
import argparse
import json
import multiprocessing as mp
import pickle
import sys
import time
import traceback
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))  # the Impostors/ folder, so the package imports without installing
from impostors.config import RUNS  # noqa: E402
from impostors.injection import cadence, combos, grid  # noqa: E402

warnings.filterwarnings("ignore")
EDGE_BUFFER_PX = 60


def plan(a):
    from impostors.injection import imaging as im

    out = RUNS / a.name
    (out / "dia").mkdir(parents=True, exist_ok=True)
    (out / "templates").mkdir(exist_ok=True)
    rng = np.random.default_rng(a.seed)
    labels = a.labels.split(",")
    cs = [combos.draw_combo(i * len(labels) + j, lab, rng, sep_range=(a.sep_min, a.sep_max))
          for i in range(a.combos_per_type) for j, lab in enumerate(labels)]
    cells = grid.make_grid(a.ra, a.dec, a.width_arcmin, a.spacing_arcsec)
    layout = grid.build_layout(cs, cells, rng)

    butler = im.get_butler(a.repo, a.collections)
    real = im.add_seeing(butler, im.real_visits(butler, a.ra, a.dec))
    sim = cadence.opsim_visits(a.opsim_ra, a.opsim_dec, years=a.years)
    max_per = json.loads(a.max_per_band) if a.max_per_band else None
    epochs = cadence.assign_epochs(real, sim, rng, max_per)

    pickle.dump(cs, open(out / "combos.pkl", "wb"))
    pd.DataFrame([combos.describe(c) for c in cs]).to_csv(out / "combos.csv", index=False)
    layout.to_parquet(out / "layout.parquet")
    epochs.to_parquet(out / "epochs.parquet")
    (out / "config.json").write_text(json.dumps(vars(a), indent=1, default=str))
    print(f"{len(cs)} combos, {cells.shape[0]} cells, {layout.shape[0]} injected components, {len(epochs)} epochs")
    print("epochs per band", epochs.band.value_counts().to_dict(), "| reused", int(epochs.reused.sum()))
    print("real seeing", real.seeing.describe()[["min", "50%", "max"]].round(2).to_dict(),
          "| OpSim seeing", sim.seeingFwhmEff.describe()[["min", "50%", "max"]].round(2).to_dict())


def _template_for(butler, out, band, ra, dec, layout, cs, epochs):
    """Injected template per band, written once, with a read-only uninjected copy alongside."""
    import lsst.afw.image as afw
    from impostors.injection import imaging as im

    pth = out / "templates" / f"injected_{band}.fits"
    raw = out / "templates" / f"raw_{band}.fits"
    if not pth.exists():
        tmpl = butler.get(im.get_template_dataset_refs(ra, dec, band, butler)[0])
        # The template is built from first-year visits in this band.
        e = epochs[epochs.band == band]
        cat = grid.template_catalog(layout, cs, band, e.mjd[e.mjd < epochs.mjd.min() + 365.25].to_numpy(),
                                    stamp_dir=out / "stamps" / "template")
        inj, _ = im.template_inject(tmpl, cat)
        tmp = pth.with_suffix(f".{mp.current_process().pid}.tmp.fits")
        inj.writeFits(str(tmp))
        tmp.rename(pth)
        if not raw.exists():
            r_tmp = raw.with_suffix(f".{mp.current_process().pid}.tmp.fits")
            tmpl.writeFits(str(r_tmp))
            r_tmp.rename(raw)
    return afw.ExposureF.readFits(str(raw)), afw.ExposureF.readFits(str(pth))


def process_epoch(args):
    from impostors.injection import imaging as im

    i, ep, a, out = args
    done = out / "dia" / f"epoch_{i:05d}.parquet"
    if done.exists():
        return i, "skip", 0.0
    t0 = time.time()
    try:
        cs = pickle.load(open(out / "combos.pkl", "rb"))
        layout = pd.read_parquet(out / "layout.parquet")
        epochs = pd.read_parquet(out / "epochs.parquet")
        butler = im.get_butler(a["repo"], a["collections"])
        exp = im.get_visit(butler, ep.visit, ep.detector, ep.band)
        raw_t, inj_t = _template_for(butler, out, ep.band, a["ra"], a["dec"], layout, cs, epochs)
        stamp_dir = out / "stamps" / f"epoch_{i:05d}"
        cat = grid.visit_catalog(layout, cs, ep.band, ep.mjd, stamp_dir=stamp_dir,
                                 rotation_deg=exp.visitInfo.getBoresightRotAngle().asDegrees())
        x, y = exp.getWcs().skyToPixelArray(cat["ra"], cat["dec"], degrees=True)
        bb = exp.getBBox()
        on = ((x > bb.getMinX() + EDGE_BUFFER_PX) & (x < bb.getMaxX() - EDGE_BUFFER_PX)
              & (y > bb.getMinY() + EDGE_BUFFER_PX) & (y < bb.getMaxY() - EDGE_BUFFER_PX))
        if on.sum() == 0:
            pd.DataFrame().to_parquet(done)
            return i, "off-chip", time.time() - t0
        cat = cat[on]
        cat["injection_id"] = np.arange(len(cat))
        # the subtraction task edits its inputs in place (variance scaling, masks, float32 rounding),
        # so the kernel fit and control run on a copy and injection starts from the untouched visit
        exp0 = exp.clone()
        war0 = im.warp_image(exp0, raw_t)
        diff0, kernel = im.run_subtract_task(war0, exp0)
        inj_e, inj_cat = im.visit_inject(exp, cat, noise_seed=int(ep.visit % 2**31))
        if stamp_dir.exists():  # rotated per-visit stamps are rebuilt on rerun
            for f in stamp_dir.glob("*.fits"):
                f.unlink()
            stamp_dir.rmdir()
        war = im.warp_image(inj_e, inj_t)
        diff, _ = im.run_subtract_task(war, inj_e, kernel)
        dia = im.sourceCat2Tab(im.detect_dia_sources(inj_e, war, diff), diff, ep.band)
        dia["epoch"], dia["sim_mjd"], dia["kind_stage"] = i, ep.mjd, "injected"
        keep_flags = pd.DataFrame({"injection_id": inj_cat["injection_id"], "injection_flag": inj_cat["injection_flag"]})
        pieces = [dia]
        if i % a["control_every"] == 0:
            ctrl = im.sourceCat2Tab(im.detect_dia_sources(exp0, war0, diff0), diff0, ep.band)
            ctrl["epoch"], ctrl["sim_mjd"], ctrl["kind_stage"] = i, ep.mjd, "control"
            pieces.append(ctrl)
        tab = pd.concat(pieces, ignore_index=True)
        tab["n_cells_on_chip"] = len(set(np.asarray(cat["cell"])))
        tab["n_inject_flagged"] = int((keep_flags.injection_flag != 0).sum())
        tab.to_parquet(done)
        if a.get("save_diff_every") and i % a["save_diff_every"] == 0:
            (out / "diff").mkdir(exist_ok=True)
            diff.writeFits(str(out / "diff" / f"diff_{i:05d}_{ep.band}.fits"))
        return i, "ok", time.time() - t0
    except Exception:
        (out / "dia" / f"epoch_{i:05d}.err").write_text(traceback.format_exc())
        return i, "ERROR", time.time() - t0


def run(a):
    out = RUNS / a.name
    cfg = json.loads((out / "config.json").read_text())
    cfg["control_every"] = a.control_every
    cfg["save_diff_every"] = a.save_diff_every
    epochs = pd.read_parquet(out / "epochs.parquet")
    # Pre-build templates serially to avoid workers racing on the same band.
    work = [(i, ep, cfg, out) for i, ep in epochs.iterrows()]
    if a.limit:
        step = max(1, len(work) // a.limit)
        work = work[::step][: a.limit]
    t0 = time.time()
    with mp.get_context("spawn").Pool(a.jobs) as pool:
        for n, (i, status, dt) in enumerate(pool.imap_unordered(process_epoch, work)):
            print(f"[{n + 1}/{len(work)}] epoch {i} {status} {dt:.0f}s  elapsed {time.time() - t0:.0f}s", flush=True)


def collect(a):
    """Merge per-epoch DIASources and attach the truth: grid cell, combo and pair label (4" match).
    Classification (Lantern First Cut / Second Pass) is done downstream, e.g. Lantern's
    notebooks/lantern_impostor_evaluation.ipynb, which reads dia_all.parquet."""
    from scipy.spatial import cKDTree

    out = RUNS / a.name
    layout = pd.read_parquet(out / "layout.parquet")
    tabs = [pd.read_parquet(f) for f in sorted((out / "dia").glob("epoch_*.parquet"))]
    d = pd.concat([t for t in tabs if len(t)], ignore_index=True)
    cells = layout.drop_duplicates("cell")
    dec0 = np.radians(cells.dec_cell.mean())
    dist, idx = cKDTree(np.c_[cells.ra_cell * np.cos(dec0), cells.dec_cell] * 3600).query(np.c_[d.ra * np.cos(dec0), d.dec] * 3600, k=1)
    m = dist <= a.match_arcsec
    d["cell"] = np.where(m, cells.cell.to_numpy()[idx], -1)
    d["combo_id"] = np.where(m, cells.combo_id.to_numpy()[idx], -1)
    d["cell_sep_arcsec"] = dist
    d = d.merge(layout.drop_duplicates("combo_id")[["combo_id", "label", "sep_arcsec"]], on="combo_id", how="left")
    d.to_parquet(out / "dia_all.parquet")
    n_done = int(sum(len(t) > 0 for t in tabs))
    inj = d[(d.kind_stage == "injected") & (d.cell >= 0)]
    s = pd.DataFrame({"n_cells": layout.groupby("label").cell.nunique(), "n_dia": inj.groupby("label").size(),
                      "median_snr": inj.groupby("label").snr.median()}).fillna(0)
    s["dia_per_cell_epoch"] = s.n_dia / (s.n_cells * max(n_done, 1))
    s.to_csv(out / "summary_by_type.csv")
    print(f"{n_done} epochs with data -> {out / 'dia_all.parquet'}")
    print(s.round(3).to_string())


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    pl = sub.add_parser("plan")
    pl.add_argument("--name", required=True)
    pl.add_argument("--repo", default="dp1")
    pl.add_argument("--collections", default="LSSTComCam/DP1")
    pl.add_argument("--ra", type=float, default=53.182, help="grid center; ECDFS template patch 14 center")
    pl.add_argument("--dec", type=float, default=-28.104)
    pl.add_argument("--opsim-ra", type=float, default=30.0, help="WFD position supplying the cadence (ECDFS itself is a DDF)")
    pl.add_argument("--opsim-dec", type=float, default=-30.0)
    pl.add_argument("--width-arcmin", type=float, default=8.0)
    pl.add_argument("--spacing-arcsec", type=float, default=30.0)
    pl.add_argument("--labels", default=",".join(combos.DEFAULT_LABELS))
    pl.add_argument("--combos-per-type", type=int, default=2)
    pl.add_argument("--sep-min", type=float, default=0.3)
    pl.add_argument("--sep-max", type=float, default=3.0)
    pl.add_argument("--years", type=float, default=1.0)
    pl.add_argument("--max-per-band", default="", help='JSON, e.g. {"r": 10}')
    pl.add_argument("--seed", type=int, default=42)
    r = sub.add_parser("run")
    r.add_argument("--name", required=True)
    r.add_argument("-j", "--jobs", type=int, default=4)
    r.add_argument("--limit", type=int, default=0)
    r.add_argument("--control-every", type=int, default=4)
    r.add_argument("--save-diff-every", type=int, default=0)
    c = sub.add_parser("collect")
    c.add_argument("--name", required=True)
    c.add_argument("--match-arcsec", type=float, default=4.0)
    a = p.parse_args()
    {"plan": plan, "run": run, "collect": collect}[a.cmd](a)
