"""Allocation methods: 1/N, MinVar-LW, Risk Parity, Risk Budget, HRP."""

import numpy as np
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.optimize import minimize
from scipy.spatial.distance import squareform
from sklearn.covariance import LedoitWolf

# ------------------------------------------------------------------
# Simple allocations
# ------------------------------------------------------------------


def equal_weight(n: int) -> np.ndarray:
    """1/N — no estimation needed."""
    return np.ones(n) / n


def min_variance_lw(rets_arr: np.ndarray) -> np.ndarray:
    """Minimum Variance with Ledoit-Wolf shrinkage covariance."""
    n = rets_arr.shape[1]
    cov_lw = LedoitWolf().fit(rets_arr).covariance_
    w0 = np.ones(n) / n
    result = minimize(
        lambda w: np.dot(w, cov_lw @ w),
        w0,
        method="SLSQP",
        bounds=[(0, 1)] * n,
        constraints=[{"type": "eq", "fun": lambda w: w.sum() - 1}],
        options={"ftol": 1e-12, "maxiter": 1000},
    )
    return result.x if result.success else np.full(n, np.nan)


# ------------------------------------------------------------------
# Risk-aware allocations
# ------------------------------------------------------------------


def risk_parity(rets_arr: np.ndarray) -> np.ndarray:
    """Risk Parity: equal risk contribution per asset (Qian 2005).

    Minimises sum_i (RC_i / sigma_p^2 - 1/N)^2.
    """
    n = rets_arr.shape[1]
    cov = LedoitWolf().fit(rets_arr).covariance_
    target = np.ones(n) / n

    def objective(w):
        sigma_w = cov @ w
        rc = w * sigma_w
        total_risk = rc.sum()
        rc_norm = rc / total_risk
        return np.sum((rc_norm - target) ** 2)

    w0 = np.ones(n) / n
    result = minimize(
        objective,
        w0,
        method="SLSQP",
        bounds=[(1e-6, 1)] * n,
        constraints=[{"type": "eq", "fun": lambda w: w.sum() - 1}],
        options={"ftol": 1e-14, "maxiter": 2000},
    )
    return result.x if result.success else np.full(n, np.nan)


def risk_budget(
    rets_arr: np.ndarray,
    names: list[str],
    asset_class: dict[str, str],
    budgets: dict[str, float],
) -> np.ndarray:
    """Risk Budget: configurable risk contributions per cluster (Roncalli 2013).

    Each asset gets target budget = cluster_budget / cluster_size.
    """
    n = rets_arr.shape[1]
    cov = LedoitWolf().fit(rets_arr).covariance_

    cluster_sizes: dict[str, int] = {}
    for nm in names:
        cls = asset_class[nm]
        cluster_sizes[cls] = cluster_sizes.get(cls, 0) + 1

    b = np.array(
        [budgets[asset_class[nm]] / cluster_sizes[asset_class[nm]] for nm in names]
    )

    def objective(w):
        sigma_w = cov @ w
        rc = w * sigma_w
        total_risk = rc.sum()
        rc_norm = rc / total_risk
        return np.sum((rc_norm - b) ** 2)

    w0 = np.ones(n) / n
    result = minimize(
        objective,
        w0,
        method="SLSQP",
        bounds=[(1e-6, 1)] * n,
        constraints=[{"type": "eq", "fun": lambda w: w.sum() - 1}],
        options={"ftol": 1e-14, "maxiter": 2000},
    )
    return result.x if result.success else np.full(n, np.nan)


# ------------------------------------------------------------------
# Hierarchical Risk Parity
# ------------------------------------------------------------------


def hrp(rets_arr: np.ndarray) -> np.ndarray:
    """Hierarchical Risk Parity (López de Prado, 2016)."""
    n = rets_arr.shape[1]
    corr = np.corrcoef(rets_arr, rowvar=False)
    dist = np.sqrt(0.5 * (1 - corr))
    np.fill_diagonal(dist, 0)
    dist_condensed = squareform(dist, checks=False)
    link = linkage(dist_condensed, method="single")
    sort_idx = list(leaves_list(link))
    cov = np.cov(rets_arr, rowvar=False)

    def _cluster_var(cov_mat, indices):
        sub_cov = cov_mat[np.ix_(indices, indices)]
        inv_diag = 1.0 / np.diag(sub_cov)
        w = inv_diag / inv_diag.sum()
        return np.dot(w, sub_cov @ w)

    def _bisect(cov_mat, sorted_indices):
        weights = np.ones(len(sorted_indices))
        clusters = [sorted_indices]
        while clusters:
            new_clusters = []
            for cluster in clusters:
                if len(cluster) <= 1:
                    continue
                mid = len(cluster) // 2
                left, right = cluster[:mid], cluster[mid:]
                vl = _cluster_var(cov_mat, left)
                vr = _cluster_var(cov_mat, right)
                alpha = 1 - vl / (vl + vr)
                for i in left:
                    weights[sorted_indices.index(i)] *= alpha
                for i in right:
                    weights[sorted_indices.index(i)] *= 1 - alpha
                if len(left) > 1:
                    new_clusters.append(left)
                if len(right) > 1:
                    new_clusters.append(right)
            clusters = new_clusters
        return weights

    w_sorted = _bisect(cov, sort_idx)
    w = np.zeros(n)
    for i, orig_idx in enumerate(sort_idx):
        w[orig_idx] = w_sorted[i]
    return w
