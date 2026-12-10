"""Lensed-AGN impostor populations, light curves and pixel injection for Rubin/LSST.

    from impostors.populations import get_population
    agn = get_population("agn").draw(5, rng=1, b_range=(30, 90))
    agn[0].mag(mjd, "r")

Subpackage ``impostors.injection`` injects grids of impostor pairs and real slsim lensed AGN into
Rubin images and measures DIASources (see notebooks/ and scripts/run_grid.py).
"""
