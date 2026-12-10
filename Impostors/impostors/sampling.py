"""Correlated sampling of realistic sources from an empirical parameter table.

A sampled star has to sit on the joint manifold of its parameters: mass, L, Teff,
metallicity, period, depth and magnitudes are tied together by stellar evolution, so
independent draws from the marginals produce impossible stars, and a Gaussian copula smears
over sequences in the HR diagram and the Bailey diagram.

``ManifoldSampler`` is a smoothed bootstrap (k-nearest-neighbor interpolation, as in SMOTE):
pick a real row, pick one of its k nearest neighbors in standardized parameter space, and
draw a point on the segment between them. Every draw is a local convex combination of two
real, similar objects, so nonlinear structure survives and new stars are not exact copies.
Categorical columns (Galactic component, evolutionary label) are copied from the base row.

``two_sample_auc`` is the validation: train a classifier to tell sampled rows from held-out
real rows. AUC near 0.5 means the sampler is indistinguishable from the catalog.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


class ManifoldSampler:
    def __init__(self, df: pd.DataFrame, cols: list[str], copy_cols: tuple[str, ...] = (),
                 log_cols: tuple[str, ...] = (), match_cols: list[str] | None = None, k: int = 10):
        """
        :param df: parent table, one row per real object
        :param cols: continuous columns to interpolate
        :param copy_cols: columns copied unchanged from the base row
        :param log_cols: subset of ``cols`` interpolated in log10
        :param match_cols: columns defining "similar" (default: all of ``cols``). Exclude
            nuisance columns such as sky position so they do not dilute the neighbor search.
        :param k: neighbors per row. Smaller = closer to a plain bootstrap.
        """
        keep = df[list(cols)].replace([np.inf, -np.inf], np.nan).notna().all(axis=1)
        self.df = df[keep].reset_index(drop=True)
        self.cols, self.copy_cols = list(cols), list(copy_cols)
        self.log_idx = [self.cols.index(c) for c in log_cols]
        self.X = self.df[self.cols].to_numpy(dtype=float)
        self.X[:, self.log_idx] = np.log10(np.clip(self.X[:, self.log_idx], 1e-300, None))
        mc = [self.cols.index(c) for c in (match_cols or self.cols)]
        Z = self.X[:, mc]
        sd = Z.std(axis=0)
        Z = (Z - Z.mean(axis=0)) / np.where(sd > 0, sd, 1.0)
        self.k = min(k, len(Z) - 1)
        _, self.nbrs = cKDTree(Z).query(Z, k=self.k + 1)

    def __len__(self):
        return len(self.df)

    def sample(self, n: int, rng=None, weights: np.ndarray | None = None) -> pd.DataFrame:
        """Draw ``n`` new objects. ``weights`` reweights base rows, e.g. to a latitude bin."""
        rng = np.random.default_rng(rng)
        p = None if weights is None else weights / weights.sum()
        i = rng.choice(len(self.X), size=n, p=p)
        j = self.nbrs[i, rng.integers(1, self.k + 1, size=n)]
        u = rng.uniform(size=(n, 1))
        x = self.X[i] + u * (self.X[j] - self.X[i])
        x[:, self.log_idx] = 10 ** x[:, self.log_idx]
        out = pd.DataFrame(x, columns=self.cols)
        for c in self.copy_cols:
            out[c] = self.df[c].to_numpy()[i]
        out["parent_row"] = i
        return out


def two_sample_auc(real: pd.DataFrame, sampled: pd.DataFrame, cols: list[str], seed: int = 0) -> float:
    """Cross-validated AUC of a real-vs-sampled classifier (0.5 = indistinguishable)."""
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.model_selection import cross_val_score

    n = min(len(real), len(sampled))
    X = np.vstack([real[cols].sample(n, random_state=seed), sampled[cols].sample(n, random_state=seed)])
    y = np.r_[np.zeros(n), np.ones(n)]
    return float(cross_val_score(HistGradientBoostingClassifier(max_depth=4, random_state=seed),
                                 X, y, cv=3, scoring="roc_auc").mean())
