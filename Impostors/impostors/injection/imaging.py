"""Butler access, source injection, image differencing and DIASource measurement on one visit.

The warp, subtraction and detection functions are copied from ``../SL_AGN/v3.1/lib`` (``imdiff.py``),
unchanged apart from dropping the file I/O and plotting that ``imdiff_detect`` does there. The
injection functions keep the v3.1 names and structure (``inject.py``) and add control of the
injected-source noise (``noise_seed``, ``add_noise``). Function names follow v3.1 wherever there is
a 1:1 counterpart:

==========================  ==========================================  ==============================
this module                 SL_AGN/v3.1/lib                             difference
==========================  ==========================================  ==============================
get_template_dataset_refs   butler.get_template_dataset_refs            butler passed in, not global
warp_image                  imdiff.warp_image                           identical
make_subtract_task          imdiff.make_subtract_task                   identical
run_subtract_task           imdiff.run_subtract_task                    identical
detect_dia_sources          imdiff.detect_dia_sources                   identical
sourceCat2Tab               imdiff.sourceCat2Tab                        identical (pass band as "i")
image_inject                inject.image_inject                         + noise_seed, add_noise
visit_inject                inject.visit_inject                         + noise_seed
template_inject             inject.template_inject                      add_noise off by default
get_butler, real_visits,    butler.BUTLER, get_visit_dataset_refs,      no 1:1 counterpart: one
add_seeing, get_visit       get_visit_image                             table of visits over bands,
                                                                        with MJD and seeing
==========================  ==========================================  ==============================

As in SL_AGN, the PSF-matching kernel is fit on the UNINJECTED image pair and reused on the injected
pair, so injected sources do not influence the kernel. The LSST Science Pipelines tasks are run
directly rather than through pipetask/ap_pipe.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from lsst.ip.diffim import subtractImages
from lsst.ip.diffim import detectAndMeasure
from lsst.ap.association import TransformDiaSourceCatalogTask, TransformDiaSourceCatalogConfig
from lsst.pipe.base import Struct

import lsst.afw.geom as afwGeom
import lsst.afw.math as afwMath
import lsst.meas.algorithms

from lsst.source.injection import VisitInjectConfig, VisitInjectTask
from lsst.source.injection import CoaddInjectConfig, CoaddInjectTask


#=============================
# Butler
#=============================
def get_butler(repo="dp1", collections="LSSTComCam/DP1"):
    from lsst.daf.butler import Butler
    return Butler(repo, collections=collections)


def real_visits(butler, ra, dec, bands="ugrizy") -> pd.DataFrame:
    """Every (visit, detector) containing (ra, dec) in the given bands, sorted by MJD."""
    rows = []
    for band in bands:
        refs = butler.query_datasets("visit_image", where="band.name = :b AND visit_detector_region.region OVERLAPS POINT(:ra, :dec)",
                                     bind={"b": band, "ra": ra, "dec": dec}, with_dimension_records=True, explain=False)
        rows += [dict(visit=r.dataId["visit"], detector=r.dataId["detector"], band=band,
                      real_mjd=r.dataId.timespan.begin.mjd) for r in refs]
    d = pd.DataFrame(rows)
    return d.sort_values("real_mjd").reset_index(drop=True)


def add_seeing(butler, visits: pd.DataFrame) -> pd.DataFrame:
    """Add PSF FWHM (arcsec) and zero point per (visit, detector), from visit_summary tables."""
    seeing, zps = {}, {}
    for v in visits.visit.unique():
        band = visits.loc[visits.visit == v, "band"].iloc[0]
        s = butler.get("visit_summary", dataId={"visit": int(v), "band": band, "instrument": "LSSTComCam"})
        for rec in s:
            sig, ps = rec["psfSigma"], rec.getWcs().getPixelScale().asArcseconds() if rec.getWcs() else 0.2
            seeing[(int(v), int(rec["id"]))] = 2.355 * sig * ps
            zps[(int(v), int(rec["id"]))] = rec["zeroPoint"]
    out = visits.copy()
    out["seeing"] = [seeing.get((int(v), int(d)), np.nan) for v, d in zip(out.visit, out.detector)]
    out["zero_point"] = [zps.get((int(v), int(d)), np.nan) for v, d in zip(out.visit, out.detector)]
    return out[np.isfinite(out.seeing)].reset_index(drop=True)


def get_visit(butler, visit, detector, band):
    return butler.get("visit_image", dataId={"visit": int(visit), "detector": int(detector), "band": band,
                                             "instrument": "LSSTComCam"})


def get_template_dataset_refs(ra, dec, band, butler):
    """SL_AGN/v3.1 ``butler.get_template_dataset_refs``, with the Butler passed in."""
    return butler.query_datasets("template_coadd", where="band.name = :b AND patch.region OVERLAPS POINT(:ra, :dec)",
                                 bind={"b": band, "ra": ra, "dec": dec}, explain=False)


#=============================
# Injection (SL_AGN/v3.1 inject.py, with noise control)
#=============================
def image_inject(image, inj_catalog, image_type=None, noise_seed=0, add_noise=True):
    """SL_AGN/v3.1 ``inject.image_inject`` plus ``noise_seed`` and ``add_noise``.

    The injection task seeds object k's noise with ``noise_seed + k``, and GalSim treats a seed of
    0 as "seed from the system". With the default ``noise_seed=0`` the first object's noise is
    therefore not reproducible and every other object gets the same noise realization in every
    visit. Pass a different ``noise_seed`` per epoch for repeated injections of the same sources.
    """
    if image_type == "visit":
        inject_config = VisitInjectConfig()
        inject_task_class = VisitInjectTask
    elif image_type == "template":
        inject_config = CoaddInjectConfig()
        inject_task_class = CoaddInjectTask
    else:
        raise ValueError(f"image_type must be 'visit' or 'template', not {image_type!r}")
    inject_config.add_noise = add_noise
    inject_config.noise_seed = noise_seed
    inject_task = inject_task_class(config=inject_config)

    psf = image.getPsf()
    photo_calib = image.getPhotoCalib()
    wcs = image.getWcs()

    injected_output = inject_task.run(
        injection_catalogs=inj_catalog,
        input_exposure=image.clone(),
        psf=psf,
        photo_calib=photo_calib,
        wcs=wcs,
    )

    return injected_output.output_exposure, injected_output.output_catalog


def visit_inject(visit_image, inj_catalog, noise_seed=0):

    return image_inject(visit_image, inj_catalog, image_type="visit", noise_seed=noise_seed)


def template_inject(template_image, inj_catalog, add_noise=False):
    """Noise from the injected source is off by default: on a coadd it is negligible next to the
    epoch noise, and the injected template is reused for every epoch."""

    return image_inject(template_image, inj_catalog, image_type="template", add_noise=add_noise)


#=============================
# Warping, subtraction and detection (SL_AGN/v3.1 imdiff.py, verbatim)
#=============================
def make_subtract_task(useExistingKernel=False):
    """
        Set up task for image subtraction between original images (no existing kernel).

        https://github.com/lsst/ip_diffim/blob/main/tests/test_subtractTask.py#L1339
    """

    subtractTask = subtractImages.SimplifiedSubtractTask

    fluxField = "base_PsfFlux_instFlux"
    errField = "base_PsfFlux_instFluxErr"

    config = subtractTask.ConfigClass()
    config.doSubtractBackground = False
    config.restrictKernelEdgeSources = False
    config.sourceSelector.signalToNoise.fluxField = fluxField
    config.sourceSelector.signalToNoise.errField = errField
    config.sourceSelector.doUnresolved = True
    config.sourceSelector.doIsolated = True
    config.sourceSelector.doRequirePrimary = True
    config.sourceSelector.doFlags = True
    config.sourceSelector.doSignalToNoise = True
    config.sourceSelector.flags.bad = ["base_PsfFlux_flag", ]

    config.update(useExistingKernel=useExistingKernel)
    task = subtractTask(config=config)

    return task


def run_subtract_task(warped_template, visit_image, kernel=None):

    if kernel is None:
        useExistingKernel = False
        task = make_subtract_task(useExistingKernel=useExistingKernel)
        result = task.run(warped_template, visit_image)
    else:
        useExistingKernel = True
        task = make_subtract_task(useExistingKernel=useExistingKernel)
        result = task.run(warped_template, visit_image, inputPsfMatchingKernel=kernel)

    difference_image = result.difference
    kernel = result.psfMatchingKernel

    return difference_image, kernel


def warp_image(visit_image, template_image):
    """
        Make a warped template.
    """

    config = afwMath.Warper.ConfigClass()
    config.warpingKernelName = "lanczos5"
    warper = afwMath.Warper.fromConfig(config)

    box = visit_image.getBBox()
    xyTransform = afwGeom.makeWcsPairTransform(template_image.wcs, visit_image.wcs)
    warpedPsf = lsst.meas.algorithms.WarpedPsf(template_image.psf, xyTransform)
    warped = warper.warpExposure(visit_image.wcs, template_image, destBBox=box)
    warped.setPsf(warpedPsf)

    return warped


def detect_dia_sources(visit_image, warped_template, difference_image):

    task = detectAndMeasure.DetectAndMeasureTask()

    result = task.run(visit_image, warped_template, difference_image)

    dia_sources = result.diaSources

    return dia_sources


def sourceCat2Tab(diaSourceCat, diffIm, band, reliability=None):
    """
        Following the test.
        https://github.com/lsst/ap_association/blob/main/tests/test_transformDiaSourceCatalog.py#L95

        Pass ``band`` as the band name ("i"). v3.1 passes ``diffIm.getFilter()``, which writes the
        FilterLabel's repr into the ``band`` column.
    """

    initInputs = {}
    schema = diaSourceCat.getSchema()

    initInputs['diaSourceSchema'] = Struct(schema=schema)
    config = TransformDiaSourceCatalogConfig()
    task = TransformDiaSourceCatalogTask(initInputs, config=config)

    result = task.run(diaSourceCat, diffIm, band)

    return result.diaSourceTable
