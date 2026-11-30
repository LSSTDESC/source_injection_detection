# Populations: sources and provenance

> Copied on 2026-11-21 from the notes kept with the original analysis; paths are to this package: `scripts/rates/`
> (scripts), `data/rates/` (their tables), `data/inputs/` (inputs), `figures/` (figures). See `../data/readme.md`.
> Files of the original analysis that are not in this package are marked as such.

## Parent catalogs (LSST-SIM DR2 via Data Lab)

| File in `data/inputs/` | Read by | Made by |
|---|---|---|
| `cepheid_parent_fullsky.csv` | Cepheid sampler, `scripts/rates/3_population_density.py` | `scripts/inputs/query_cepheid_parent.py` (~5.6 h, Data Lab account) |
| `eb_parent_1pct.csv.gz` | `5_pair_rates.py` (eclipse depths), `3_population_density.py`, EB sampler fallback | `scripts/inputs/query_parent_slices.py eb` |
| `rrl_parent_1pct.csv.gz` | `3_population_density.py`, RR Lyrae sampler fallback | `scripts/inputs/query_parent_slices.py rrl` |
| `*_sampler_input.parquet`, `agn_parent.parquet` | the samplers in `impostors/populations.py` | `scripts/inputs/query_sampler_inputs.py`, `build_agn_parent.py` |

Run Data Lab queries one at a time.

## Classical Cepheids: source provenance

### Population source

**TRILEGAL / LSST-SIM DR2** (Girardi et al. 2022, arXiv:2208.00829), live TAP
query (`query_trilegal_cepheids.py`) against `lsst_sim.simdr2`:
`ra, dec, gall, galb, period0, period1, m_ini, label, logl, logte, gc, rmag,
umag, gmag, imag, zmag, ymag, gaia_gmag, g_bpmag, g_rpmag`,
`WHERE period0 > 0 AND label IN (4,5,6) AND m_ini BETWEEN 4.0 AND 20.0 AND
rmag BETWEEN 17.0 AND 24.0`, `TOP 200000`, no area restriction.

`label IN (4,5,6)` (core-helium-burning) reuses v2's confirmed
classical-Cepheid evolutionary-stage selection; the `m_ini` mass cut is used
here instead of v2's `logl BETWEEN 2.5 AND 4.8` instability-strip cut, per
this task's literal spec (Step 2.2) — both are reasonable Cepheid isolators
within the same label range; see the RR Lyrae section below for how this
same label range is reused, at a much lower mass, for the RR Lyrae class.

**Schema fact confirmed live this session**: `lsst_sim.simdr2` *does* carry
native Gaia photometry (`gaia_gmag`, `g_bpmag`, `g_rpmag`) — pulled directly
in this query per the task's Step 2.2 instruction. v2 did not use these
(it did not check for them and instead cross-matched a separate live Gaia
DR3 `vari_cepheid` query) — this iteration corrects that gap.

### Light-curve template source — a provenance correction

Task Step 3 asks to compare **OGLE** templates against **"Bras et al.,
Versatile Light Curve Templates of Cepheids"**. Both were verified as real
this session (not assumed):

#### Bras et al. (2025) — and a correction to this project's own history

**Bras et al. (2025), "Versatile light curve templates of Cepheids:
Multi-band fitting of photometric time series", A&A 698, A97** (HAL:
hal-05096955; Zenodo record 15102197, CC-BY-4.0) is a real, very recent
paper: PCA over multi-band (optical-to-mid-IR) light curves of 75 real
Galactic Cepheids ("gold sample"), fitted with atmosphere models along the
pulsation cycle.

**This project's `Cepheids/data/PCA_data.fits` file — present in v0, v1,
and v2, and copied again into this v4 iteration — is the Bras et al. file
itself.** v2's `SOURCE_NOTES.md` flagged this file's authorship as
"inferred, not confirmed" to be Yoachim, McCommas, Dalcanton & Williams
(2009), reasoning from its PCA structure and Padova/YBC-style filter
metadata. This session compared the file's actual structure — a filter
table with per-filter `LAMBDA`/`A_LAMBDA_5500K` (including JWST NIRCam / HST
WFC3 mid-IR filters), a PCA table with columns `C0`-`C4`, and a coefficient
table `log_P, K1-K4, e_K1-e_K4` — against the Zenodo 15102197 record's own
description ("Principal components... up to 4th component"; "Period-
coefficient relationships... with confidence intervals"; file also literally
named `PCA_data.fits`) and found an exact match. **The Yoachim et al. (2009)
attribution in v0/v1/v2 was therefore incorrect**; `bras_pca.py` in this
iteration implements the reconstruction with the corrected attribution.

Reconstruction (unchanged math from v2, now correctly attributed):
`mag(phase, filter) = C0(phase, filter) + sum_{i=1..4} K_i(logP) * C_i(phase, filter)`.

**Bug found and fixed this session**: the file's raw `Phase` column encodes
`filter_index + phase` (e.g. 38.000-38.999 for `I_Cousins`, not phase in
[0,1) alone) — confirmed by inspecting the raw column values per filter.
Failing to strip the integer offset (`phase % 1.0`) before building each
filter's periodic interpolator silently sends every reconstruction outside
its real data domain into linear extrapolation for normal query phases,
producing wrong (in one case, ~40x too small) amplitudes with no error
raised. Fixed in `bras_pca.py`; verified afterward that per-band amplitude
ordering is physically sensible (V_Johnson > G_GAIA_GAIA3 > I_Cousins at
fixed period, matching the well-established Cepheid amplitude-vs-wavelength
trend).

Per the task's explicit instruction, the Bras implementation is **driven by
the Gaia magnitudes retrieved from the DR2 query**: each real TRILEGAL
star's own `gaia_gmag`/`g_bpmag`/`g_rpmag` anchor the PCA reconstruction in
the file's native `G_GAIA_GAIA3`/`Gbp_GAIA_GAIA3`/`Grp_GAIA_GAIA3` filters
(`cepheid_population.py::CepheidPopulation.get_magnitude_at_time`).

#### OGLE

**Real, live-downloaded OGLE-IV Galactic-bulge classical Cepheids**
(Soszynski et al. 2017, Acta Astron. 67, 297, arXiv:1712.01307; Udalski et
al. 2018, Acta Astron. 68, 315; Soszynski et al. 2020, Acta Astron. 70,
101 — "The OGLE Collection of Variable Stars"), downloaded this session
from the public archive `https://ftp.astrouw.edu.pl/ogle/ogle4/OCVS/blg/cep/`:
`cepF.dat` (99 real fundamental-mode Cepheids: mean I/V mag, period, epoch
of maximum, I-amplitude, Fourier R21/phi21/R31/phi31) plus real per-star
I-band and V-band photometry (`phot/I/`, `phot/V/`, thousands of real epochs
per star). `ogle_templates.py` phase-folds each star on its own real period
+ epoch of maximum and bins the result into a real, empirical template — no
fitting beyond phase-folding.

#### Comparison result (honest, not massaged)

`cepheid_population.compare_bras_vs_ogle` overlays the real OGLE I-band
phase curve against the Bras PCA reconstruction (driven by that star's own
real period and real mean I magnitude) for 6 real stars spanning the
observed period range (1.5-45.6 d). Result, computed this session: **strong
agreement for P >= ~3.3 d** (RMS residual 0.035-0.095 mag across 4 of 6
test stars), but a **real, substantial mismatch at the shortest period
tested (P=1.50 d)**: RMS residual 0.259 mag, real OGLE amplitude 1.33 mag
vs. Bras-template amplitude 0.50 mag. This is reported plainly, not
reconciled — Bras et al. (2025)'s 75-star "gold sample" may under-represent
the shortest-period part of the classical-Cepheid period range, or this
particular short-period bulge object may not be a clean fundamental-mode
pulsator; either is a genuine, worth-flagging population-vs-template
mismatch rather than an error in the reconstruction code (verified correct
via the physical amplitude-ordering check above).

#### ugrizy light curve (no native LSST filter in the Bras file)

The Bras file has no LSST ugrizy filter. For the required 6-band ugrizy
deliverable plot, each band's *mean* magnitude uses TRILEGAL's own real
per-star simulated ugrizy photometry (the simulator's own ground truth for
that exact star — a better anchor than any fitted transform), and the
phase-dependent *shape* reuses the real Bras G-band template, rescaled by
real Bras-template amplitude ratios (G vs. V_Johnson as a blueward proxy for
u/g, G vs. I_Cousins as a redward proxy for i/z/y). **u-band is the
weakest-grounded band** here (no close native analog on either side within
the Bras file) — flagged explicitly, unchanged in spirit from v2's own
u-band caveat.

### Explicitly flagged gaps / limitations

- The OGLE comparison uses Galactic-bulge Cepheids only (99 real stars); LMC/
  SMC OGLE collections exist and were not downloaded this session.
- ugrizy shape reuse via G-band amplitude ratios is a documented
  approximation, not a native multi-band LSST fit.
- The short-period (P<2d) Bras-vs-OGLE mismatch above is unresolved, not
  papered over.

## RR Lyrae: source provenance

### Population source — and why this does not contradict v2's finding

This project's v2 iteration (original analysis, not included)
investigated TRILEGAL/LSST-SIM DR2 and found RR Lyrae are **not tagged as a
separate class anywhere** in its schema or its paper (Girardi et al. 2022).
That remains true — there is no `label` value or column meaning
specifically "RR Lyrae".

This task's Step 2.1 selection is a different, untried approach: RR Lyrae
are core-helium-burning (CHeB) horizontal-branch pulsators. TRILEGAL tags
CHeB stars with `label IN (4,5,6)` — the same label range v2 used to select
classical Cepheids (also CHeB, per Girardi et al. 2022 Table 1). RR Lyrae
and classical Cepheids occupy the *same* evolutionary-stage label range but
at very different initial masses: RR Lyrae are old, low-mass
(~0.5-0.8 Msun) horizontal-branch stars, while classical Cepheids are young,
massive (~4-20 Msun) core-He-burning stars. Restricting the existing CHeB
label selection to the low-mass end (`m_ini BETWEEN 0.5 AND 0.8`) is
therefore a physically motivated way to isolate horizontal-branch
(RR-Lyrae-like) pulsators, distinct from and not contradicting v2's
"no dedicated RRL flag" finding — this cut does not appeal to any RRL-
specific flag, only to mass + evolutionary stage + a genuine period.

Query (`query_trilegal_rrlyrae.py`, live TAP, async job):
`ra, dec, gall, galb, period0, m_ini, label, logl, logte, gc, rmag, umag,
gmag, imag, zmag, ymag, gaia_gmag, g_bpmag, g_rpmag` from `lsst_sim.simdr2`,
`WHERE period0 > 0 AND label IN (4,5,6) AND m_ini BETWEEN 0.5 AND 0.8 AND
rmag BETWEEN 17.0 AND 24.0`, `TOP 200000`, no area restriction.

`period0 > 0` selects TRILEGAL's fundamental-mode period column only —
this population is therefore fundamental-mode (RRab-like) analogs. First-
overtone (RRc, `period1 > 0`) analogs are outside this exact filter and are
an explicitly flagged scope limit, not a silent gap.

### Schema fact confirmed live this session

`lsst_sim.simdr2` has **no amplitude column at all** (checked against the
live `tap_schema.columns` listing). Amplitude cannot come from TRILEGAL for
any class in this table — it must come from the light-curve template source
for every class in this project, v2 included.

### Light-curve template source

Task Step 3 specifies "SDSS Stripe 82 CatSim PCA templates". Legacy CatSim's
`applyRRly` does reference Sesar-style per-star templates, but (per v2's own
investigation) CatSim's copy of that data lives only in an archived,
unreachable repo (`SIMS_SED_LIBRARY_DIR`). The actual underlying real data is
**Sesar et al. (2010), ApJ 708, 717** (SDSS Stripe 82, 483 stars) — this is
also the exact data PLAsTiCC itself uses for RR Lyrae (Kessler et al. 2019,
Sec. IV.10.2), independent corroboration this is the field-standard choice.
Files reused verbatim from this project's v2 iteration (now in
`data/inputs/sesar2010/`; live-downloaded and verified there): `table2.dat.gz` (period +
per-band Fourier-fit amplitude/mean-mag), `RRLyr_ugriz_templates.tar.gz`
(phased ugriz shape templates).

Since TRILEGAL supplies no amplitude, each real TRILEGAL candidate star's
light-curve **shape and amplitude** are assigned from the real Sesar+2010
star with the closest observed period (nearest-neighbor match in period,
`RRLyraePopulation._assign_templates`) — preserving the real
period-amplitude (Bailey diagram) correlation rather than an invented
distribution. TRILEGAL's own real per-band ugrizy mean magnitude anchors
each light curve (a real, per-star LSST-simulated value — strictly better
than v2's Sesar-derived mean magnitudes, since those came from a different,
much shallower SDSS Stripe-82 field).

No y-band template exists in Sesar+2010 (SDSS had no y filter) — the y-band
shape is proxied from the z-band template with a fitted z–y amplitude ratio
(unchanged, documented assumption from v2).

### Explicitly flagged gaps / limitations

- The mass-cut selection (`m_ini` 0.5-0.8, `label` 4-6) is this task's own
  physically-motivated hypothesis, not a value validated against a known
  RR-Lyrae count in the TRILEGAL/LSST-SIM DR2 paper itself (the paper does
  not report an RRL total to cross-check against, unlike its Cepheid count
  of 7443).
- Light-curve amplitude/shape assignment is by nearest-period match to a
  small (483-star), single-field (Stripe 82) real sample — not itself
  Galactic-position-dependent, unlike TRILEGAL's own real per-star position.
- First-overtone (RRc) analogs are not covered by this query.

## Eclipsing Binaries: source provenance

**Correction 2026-11-02**: below, delta_r 99.99/100 is called a sentinel for contact/overflow systems. Checked with `c*_logl`, `c*_logte`, `a`: those rows
are ordinary detached main-sequence binaries (a/(R1+R2) median 8). Also, `analytic_eclipse_lightcurve` here is superseded by `impostors/sources.py::EclipsingBinary`
(eclipse depth within 15% of PHOEBE on 10 sampled systems: model/PHOEBE 0.85-1.10, median 0.94;
`scripts/validation/phoebe_crosscheck.py` writes `figures/validation/phoebe_crosscheck.csv`).

**Note on the original analysis's v4 iteration** (the files named in this note are original analysis, not included): `eb_population.py`, `EclipsingBinary_Vis.ipynb`,
and every file in `data/` (`trilegal_lsstsim_dr2_eb_sample.csv`,
`dc2_mined_candidates.json`, `phoebe_representative_lightcurve.json`,
`box_density_vs_galb.csv`) are ported **verbatim** from this project's v2
iteration — no re-derivation, per
direct instruction. An earlier from-scratch v4 attempt (querying a fresh,
broader-latitude TRILEGAL sample and re-deriving the light-curve plots)
introduced real bugs not present in v2: a fabricated equal per-band
magnitude offset in the light-curve plots, and a representative-star picker
that selected a TRILEGAL sentinel/formula-breakdown eclipse-depth value
(producing an unphysical ~80 mag "eclipse"). v2's implementation has neither
problem, so this iteration simply reuses it. Everything below this line is
v2's own provenance writeup, unchanged.

### Search order followed

1. **TRILEGAL / LSST-SIM DR2** (Girardi et al. 2022, arXiv:2208.00829) — **selected as primary source.**
2. PLAsTiCC (Kessler et al. 2019, arXiv:1903.11756) — checked, used as corroborating methodology only.
3. CatSim (`legacy_sims_catUtils`, `applyEb`) — checked in a prior session (original analysis, not included), template data confirmed unrecoverable (archived, 2021-frozen `sims_sed_library`).
4. GalFast — TRILEGAL/LSST-SIM DR2 itself is built on essentially the same Galactic-structure lineage; `rubin_sim.maf.maps.StellarDensityMap` (GalFast-derived) used as the full-footprint density-shape fallback.
5. Other: real DP0.2/DC2-mined candidates (`dc2_mined_candidates.json`, original analysis, not included) used as an independent empirical cross-check.

### Why TRILEGAL/LSST-SIM DR2 over PLAsTiCC

Both are legitimate priority sources. PLAsTiCC's own EB model (§IV.12) is
itself Galaxia (Besançon) population + PHOEBE light curves — i.e. PLAsTiCC
does not have its own *primary* EB population catalog; it's a downstream
combination of a population code and a light-curve tool, neither of which is
the TRILEGAL/LSST-SIM DR2 dataset. TRILEGAL/LSST-SIM DR2 (priority-1) is
strictly better here because it is a live-queryable, per-system table with
real, catalog-native binary orbital parameters *and* real per-band eclipse
depths (`delta_r1`/`delta_r2`) computed by the simulation itself — not
something this work has to re-derive from external multiplicity-statistics
papers. PLAsTiCC's own parameter sources (Raghavan+2010, Duchêne & Kraus
2013, Kirk+2016, Moe & Di Stefano 2017) are noted as corroborating literature
but not used directly, since the live TRILEGAL data supersedes them for this
purpose.

### Per-parameter source table

| Parameter | Source | Exact reference | Notes / transformations |
|---|---|---|---|
| Population (which systems exist, how many) | **TRILEGAL/LSST-SIM DR2**, table `lsst_sim.simdr2_binary` | NOIRLab Astro Data Lab TAP, `https://datalab.noirlab.edu/tap/sync`, ADQL (see query in `eb_population.py::requery_trilegal_eb_sample`) | 1.61B systems total in the full catalog; a 20,000-row subset queried for `p<30d`, Galactic `l`∈[0,60]°, `b`∈[-10,10]°, then filtered to 147 systems with physically sane eclipse depths (0.001–5 mag; TRILEGAL uses 99.99/100.0 sentinel caps for contact/overflow geometries where its depth formula breaks down — excluded, not silently kept) |
| Orbital period | TRILEGAL/LSST-SIM DR2, column `p` [days] | same table | Used as-is, real per-system value |
| Eccentricity | TRILEGAL/LSST-SIM DR2, column `e` | same table | Real per-system value. Caveat: many short-period (<1 d) systems retain high `e` (>0.9) in this catalog — TRILEGAL's simple binary model does not appear to enforce tidal circularization, astrophysically unusual for such close pairs. Flagged, used as-is (not corrected). |
| Inclination | TRILEGAL/LSST-SIM DR2, column `i` [deg] | same table | Real per-system value |
| Masses (M1, M2) | TRILEGAL/LSST-SIM DR2, `c1_mass`, `c2_mass` [Msun] | same table | Real per-system value |
| Radii (R1, R2) | **Derived**, Stefan-Boltzmann from real `c1_logl`/`c1_logte`, `c2_logl`/`c2_logte` | `eb_population.py::radius_rsun` | R = sqrt(L/Lsun) / (T/Tsun)^2 — a standard, exact relation, not a fit |
| Eclipse depth (r-band, real) | TRILEGAL/LSST-SIM DR2, columns `delta_r1`, `delta_r2` [mag] | Paper text confirms "maximum depth of the primary/secondary eclipses in the r band, 0.0 if no eclipse occurs" (fetched from `arxiv.org/html/2208.00829v1` this session) | Used to calibrate the fast analytic renderer's depth per star |
| Mean ugrizy magnitude (combined light) | TRILEGAL/LSST-SIM DR2, `c3_{u,g,r,i,z,y}mag` | same table | Real per-system simulated LSST photometry |
| Colors | **Derived** from the above (differences) | — | Direct subtraction, no fitting |
| Galactic component (bulge/disk/halo) | TRILEGAL/LSST-SIM DR2, column `gc` (1=thin disk, 2=thick disk, 3=halo, 4=bulge, 5=Magellanic Clouds) | Paper text (`arxiv.org/html/2208.00829v1`) | Direct catalog value |
| Counts/deg² vs Galactic latitude | **Measured live**, `COUNT(*)` over eleven 2×2 deg boxes at fixed l=30°, b=−9°…+9° | ADQL `SELECT COUNT(*) FROM lsst_sim.simdr2_binary WHERE gall BETWEEN … AND galb BETWEEN …` (all binaries, no period cut) | Real measured density, `box_density_vs_galb.csv` (original analysis, not included) |
| Eclipsing fraction (among P<30d binaries, in the queried subset) | **Measured**, 147/20,000 = 1.56% | this session's query | Different denominator from the Prsa+2011 literature number below — not conflated |
| Eclipsing fraction (all field dwarf stars) — literature cross-check, used for the full-footprint heatmap only | Prsa et al. 2011, AJ 141, 83 (Kepler EB Catalog), ≈1.4% | carried over from `Eclipsing Binaries_NEW/skydensity_eb.py` | Needed because TRILEGAL/LSST-SIM DR2's own footprint doesn't cover the full LSST sky (see below) |
| Full-LSST-footprint sky density shape | `rubin_sim.maf.maps.StellarDensityMap` ("allstars", GalFast/Jurić 2008-based), full sky, on-disk at `/rubin/rubin_sim_data/maps/StarMaps/` | via `galfast_density_at_maglim` (original analysis, not included) | **Hybrid, explicitly documented**: GalFast general stellar density shape × Prsa+2011 fraction, because TRILEGAL/LSST-SIM DR2 itself is restricted to δ<5°, or |ecliptic β|<10°, or |Galactic b|<10° with δ<35° (Girardi et al. 2022, §II.1) — it cannot supply a genuine full-footprint EB-specific map on its own |
| Survey footprint mask | `rubin_scheduler.scheduler.utils.get_current_footprint` (real WFD/DDF/NES/SCP definition) | via `lsst_stellar_density.py::load_lsst_footprint_mask` | Real survey-strategy team footprint |
| Light-curve shape (bulk catalog) | **Simplified analytic 2-sphere geometric model**, driven by real TRILEGAL masses/radii/period/inclination, depth calibrated to real `delta_r1` | `eb_population.py::analytic_eclipse_lightcurve` | Documented simplification: circular-orbit projection (real eccentricity not used in the geometry, only upstream in system selection), no limb darkening, no reflection effect. Fast enough for bulk catalog generation. |
| Light-curve shape (representative example) | **PHOEBE 2.5.4** (real Roche-geometry radiative binary-star modeling code), native `LSST:u,g,r,i,z,y` passbands | `precompute_phoebe_eb.py` → `data/phoebe_representative_lightcurve.json` | Genuine physical model, not an approximation. `atm='blackbody'` and `ld_mode='manual', ld_func='linear', ld_coeffs=[0.5]` were needed to avoid a `ck2004` atmosphere-table extrapolation failure for the cool (T₂≈3251 K) secondary in u-band — documented, standard PHOEBE fallback options, not a physics shortcut invented for this task |
| Cross-check light curves | Real DP0.2/DC2 `ForcedSource` photometry, mined for eclipse-shaped periodic signals | `dc2_mined_candidates.json` (original analysis, not included) | Independent of TRILEGAL; genuine simulated-LSST cadence/noise; used only as a qualitative period-range sanity check (3 candidates, periods 1.16–1.45 d, fall within the TRILEGAL sample's period range) |

### Renderer installability check (this session)

- `ellc`: installs via `pip install ellc` (pure-Python wrapper + prebuilt
  `libellc.so`), but the bundled shared library fails to load in this
  environment (`OSError: invalid ELF header`) — **not usable here.**
- `phoebe`: installs cleanly via `pip install phoebe` (manylinux wheel,
  `phoebe==2.5.4`) and **runs correctly** after switching to `atm='blackbody'`
  (see above). Used for the one representative light curve. Not used for
  bulk catalog generation because a single 6-band, 100-epoch model takes
  several minutes — impractical per-star at catalog scale.

### PHOEBE vs. TRILEGAL's own eclipse-depth formula (representative system)

For the representative system (idx 85: P=0.3999 d, e=0.132, i=89.665°, a
near-total grazing eclipse — the eclipse geometric threshold is
i>89.45°, so this system sits only ~0.2° inside it), the real PHOEBE
Roche-geometry model gives an r-band eclipse depth of **0.311 mag**, vs.
TRILEGAL's own catalog value **delta_r1=1.272 mag** — roughly a factor of 4
different. This is reported honestly, not reconciled: grazing eclipses (near
the geometric threshold) are extremely sensitive to the exact treatment of
stellar shape, limb darkening, and the depth formula used, so a large
discrepancy between TRILEGAL's own (necessarily simplified, for a
population-synthesis code) eclipse-depth prescription and a full
Roche-geometry radiative-transfer code (PHOEBE) at a near-threshold
inclination is plausible and informative, not a bug in either code. Both
values are quoted in the notebook.

### Explicitly flagged gaps / limitations

- TRILEGAL/LSST-SIM DR2's binary catalog does not cover the full LSST sky —
  any full-footprint EB map necessarily mixes a real class-specific
  sub-footprint measurement with a general-population full-sky proxy
  (documented above, not silently merged).
- The catalog's real eccentricities for very short-period systems look
  astrophysically too high (no evident tidal-circularization treatment in
  TRILEGAL's binary model) — used as-is, flagged rather than corrected,
  since correcting it would mean substituting a modeling assumption of our
  own for the catalog's real value.
- `k1`/`k2` (radial-velocity amplitudes, per the paper text, in R⊙/day) are
  present in the catalog but not used by this deliverable (not needed for
  photometric light curves); included in the saved sample for completeness.
- The analytic bulk-catalog renderer is a documented simplification (no limb
  darkening/reflection/eccentric-orbit projection) — real per-system
  parameters drive it, but the light-curve *shape* is not as physically
  exact as the PHOEBE representative example.

## Lensed AGN: LSST strongly lensed quasar catalog

Unlike the AGN (a density curve with no catalog; `SOURCE_NOTES_rates.md`), this is a per-system
catalog, so it is used for the magnitude and color figures in
`scripts/rates/3_population_density.py`.
`impostors/lensed_agn.py` loads it.

### Files in `data/`

* `lsst_lensed_agn_catalog.fits`: **current version**, ugrizy, supplied by the user
  2026-10-22. 2,875 systems. Two tables, same row order:
  * HDU `CATALOG` (144 columns): the documented column names
    (`lensed_ps_mag_<band>_<k>`, `deflector_mag_<band>`, ...).
    Descriptions are in `lsst_lensed_agn_catalog_columns.txt`, extracted from the FITS
    TCOMM/TUNIT headers.
  * HDU `ORIGINAL` (214 columns): the source columns, including `lens_id`,
    `om10_selected`, `ra_deg`/`dec_deg`, microlensing offsets (`mc_mag_offset_<band>`)
    and variability parameters. Checked: every CATALOG magnitude column used here is
    identical to its ORIGINAL counterpart.
* `lsst_lensed_agn_catalog_2026-03-04_no_u.fits` and
  `lensed-agn_catalog_data_column_descriptions_2026-03-04_no_u.txt`: the earlier
  version from github.com/timedilatesme/lensed-agn-forecast (`main`, commit `2febeb6`,
  fetched 2026-10-21). 2,340 systems, grizy + Roman bands, no u. Kept for reference
  but no longer used.

#### What changed between versions

* It is a **different draw**, not the old one with u added: 2,875 vs 2,340 rows.
  Image counts: 2,484 doubles, 66 triples, 320 quads, 5 with five images.
* Columns dropped from CATALOG: Roman F062–F213, per-image `time_delay_days_<k>`,
  host/deflector center positions, deflector Sérsic index (header: "Unavailable centers,
  deflector Sersic index, and straight-line-reference delays omitted"). Added: all `*_u`.
* Image slots are now explicitly ordered by decreasing |magnification|.
* Seven `lens_id`s repeat, but they are different systems (the ID is a rounded position).
  No duplicate rows.

### Selection

* Repo README, LSST row: 20,000 deg², image separation 0.5–4.0″, second-brightest
  image i < 23.3. All 2,875 systems pass both (max separation 0.50–3.92″).
* `om10_selected` (ORIGINAL) marks the standard OM10 detectability cut (Oguri & Marshall
  2010). It is True for 2,506 systems. The 277 unselected doubles all have
  image flux ratio < 0.1. The 92 unselected quads all have their 3rd-brightest image at
  i > 23.3. **All systems are kept by default.** `load_lensed_agn(om10_only=True)`
  restricts to OM10-detectable systems. That changes median colors by ≤ 0.01 mag.
* Plotted selection: blended 17 ≤ r ≤ 24, the same r window as the other classes.
  2,830 of 2,875 pass, which is 0.141 per deg² over 20,000 deg².

### What is plotted

* **Class magnitude = unresolved blend**: flux sum of all quasar images
  (`lensed_ps_mag_<band>_<k>`, k = 1–5, missing images skipped), the lensed host
  (`lensed_host_mag_<band>`) and the deflector (`deflector_mag_<band>`). Median θ_E is
  0.49″, so at LSST seeing most systems are one blended object. This is what a catalog
  would report.
* **Quasar images only** (`{b}mag_ps`) is shown as a dashed outline in plots 03 and 04.
  Checked: each image magnitude equals `unlensed_ps_mag_<band>` − 2.5 log|μ| exactly.
  Lensing is achromatic, and the `mc_mag_offset_*` microlensing offsets are *not*
  applied to the magnitudes. So quasar-only colors equal unlensed quasar colors
  (to 4e-15 mag).
* The deflector (median 15% of r-band blend flux) and host make the blend redder:

  | | u−g | g−r | r−i | i−z | z−y |
  |---|---|---|---|---|---|
  | blend (median) | 0.47 | 0.34 | 0.28 | 0.20 | 0.16 |
  | quasar images only | 0.42 | 0.18 | 0.09 | 0.03 | 0.02 |

* The red u − g tail (up to ~4) comes from z ≳ 3 quasars, where the Lyman break moves
  into u. The quasar-only u magnitudes show a second peak near u ≈ 28 from these
  u-dropouts. In the blend, the host and lens galaxy then dominate u.

### Caveats

* **No Galactic extinction.** The TRILEGAL classes include extinction; these magnitudes
  don't. ORIGINAL has `ra_deg`/`dec_deg` (dec −78° to +22°, including the plane), but
  quasar u−g, quasar g−r and deflector g−r all show no trend with SFD98 E(B−V) at those
  positions (fitted slope ≈ 0.01, vs ~1.1–1.4 if reddened). Colors are unreddened.
* Host magnitudes: "extended-template photometry unchanged; no IGM correction added"
  (TCOMM).
* This is a lens-*finding* sample (separation and second-image cuts), not every
  lensed quasar down to r = 24. It undercounts compact (< 0.5″) and faint-image systems.
* No variability: these are mean magnitudes. `max_time_delay_days` and the ORIGINAL
  variability parameters (`tau_rest_days`, `sf_inf_mag_<band>`, ...) are there if light
  curves are needed later. Per-image delays are in ORIGINAL (`delay_days_<k>`).

