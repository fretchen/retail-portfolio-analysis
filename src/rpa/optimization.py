"""Markowitz mean-variance optimisation helpers."""

import numpy as np
from scipy.optimize import minimize

from rpa.data import ANN_FACTOR


def min_variance_portfolio(
    cov_mat: np.ndarray,
    mean_rets: np.ndarray,
    target_ret: float,
):
    """Minimum-variance portfolio for a given target return.

    minimize  w' Σ w
    s.t.      w' μ = target_ret, Σw = 1, w ≥ 0
    """
    n = len(mean_rets)
    w0 = np.ones(n) / n
    constraints = [
        {"type": "eq", "fun": lambda w: np.sum(w) - 1.0},
        {"type": "eq", "fun": lambda w: np.dot(w, mean_rets) - target_ret},
    ]
    bounds = [(0.0, 1.0)] * n
    return minimize(
        fun=lambda w: np.dot(w, cov_mat @ w),
        x0=w0,
        method="SLSQP",
        bounds=bounds,
        constraints=constraints,
        options={"ftol": 1e-12, "maxiter": 1000},
    )


def efficient_frontier(
    cov_mat: np.ndarray,
    mean_rets: np.ndarray,
    rf: float = 0.0,
    n_ports: int = 50,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute the efficient frontier.

    Returns (annualised returns, annualised vols, weights) arrays.
    """
    min_ret = mean_rets.min()
    max_ret = mean_rets.max()
    target_rets = np.linspace(min_ret, max_ret, n_ports)

    ef_rets, ef_vols, ef_weights = [], [], []
    for target in target_rets:
        result = min_variance_portfolio(cov_mat, mean_rets, target)
        if result.success:
            w = result.x
            ef_rets.append(np.dot(w, mean_rets) * ANN_FACTOR)
            ef_vols.append(np.sqrt(np.dot(w, cov_mat @ w)) * np.sqrt(ANN_FACTOR))
            ef_weights.append(w)

    return np.array(ef_rets), np.array(ef_vols), np.array(ef_weights)


def max_sharpe_portfolio(
    cov_mat: np.ndarray,
    mean_rets: np.ndarray,
    rf: float = 0.0,
):
    """Portfolio with highest Sharpe ratio (tangency portfolio)."""
    n = len(mean_rets)
    w0 = np.ones(n) / n
    rf_daily = rf / ANN_FACTOR

    def neg_sharpe(w):
        ret = np.dot(w, mean_rets)
        vol = np.sqrt(np.dot(w, cov_mat @ w))
        if vol < 1e-12:
            return 0.0
        return -(ret - rf_daily) / vol

    constraints = [{"type": "eq", "fun": lambda w: np.sum(w) - 1.0}]
    bounds = [(0.0, 1.0)] * n
    return minimize(
        fun=neg_sharpe,
        x0=w0,
        method="SLSQP",
        bounds=bounds,
        constraints=constraints,
        options={"ftol": 1e-12, "maxiter": 1000},
    )
