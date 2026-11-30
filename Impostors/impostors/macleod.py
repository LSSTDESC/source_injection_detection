"""AGN DRW parameters from the MacLeod+2010 multivariate Gaussian, as shipped by SLSim
(``slsim.Sources.SourceVariability.agn``). Vendored from ``impostor_sim/agn.py``."""
import numpy as np

# Gaussian over [log10(M_BH/Msun), M_i, log10(SF_inf/mag), log10(tau/day), z].
MACLEOD2010_MEANS = np.array([8.53308079, -23.48721021, -0.51665998, 2.28708691, 2.11640976])
MACLEOD2010_COVS = np.array([
    [0.27862905, -0.29501766, 0.00675703, 0.04606804, -0.00665875],
    [-0.29501766, 2.06855169, 0.19690851, 0.02441390, -0.29913764],
    [0.00675703, 0.19690851, 0.02785685, 0.01083628, -0.02216221],
    [0.04606804, 0.02441390, 0.01083628, 0.05636087, -0.02716507],
    [-0.00665875, -0.29913764, -0.02216221, -0.02716507, 0.30772780],
])
_IDX = {"log_mbh": 0, "M_i": 1, "log_sf": 2, "log_tau": 3, "z": 4}


def sample_sf_tau_mvn(M_i, z, rng, z_variable="z"):
    """SF_inf (i band), tau and M_BH conditioned on (M_i, z). Returns dict of arrays
    ``log_mbh``, ``log_sf_inf``, ``log_tau``. ``z_variable="1+z"`` conditions on 1+z instead."""
    M_i = np.atleast_1d(np.asarray(M_i, dtype=float))
    z = np.atleast_1d(np.asarray(z, dtype=float))
    z_val = z if z_variable == "z" else 1.0 + z
    k_idx = np.array([_IDX["M_i"], _IDX["z"]])
    u_idx = np.array([_IDX["log_mbh"], _IDX["log_sf"], _IDX["log_tau"]])
    cov = MACLEOD2010_COVS
    cov_uk, cov_kk, cov_uu = cov[np.ix_(u_idx, k_idx)], cov[np.ix_(k_idx, k_idx)], cov[np.ix_(u_idx, u_idx)]
    resid = np.column_stack([M_i, z_val]) - MACLEOD2010_MEANS[k_idx]
    mu = MACLEOD2010_MEANS[u_idx] + resid @ np.linalg.solve(cov_kk, cov_uk.T)
    sigma = cov_uu - cov_uk @ np.linalg.solve(cov_kk, cov_uk.T)
    sigma = (sigma + sigma.T) / 2.0
    draws = mu + rng.multivariate_normal(np.zeros(3), sigma, size=len(M_i))
    return {"log_mbh": draws[:, 0], "log_sf_inf": draws[:, 1], "log_tau": draws[:, 2]}
