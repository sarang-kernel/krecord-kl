"""Estimating H(t) from a sample of the parent (an extension; not in the paper).

By Proposition A, H(t) = D_{n,m}(-k ln Fbar(t)), so H(t) depends on the data only through
p = Fbar(t), which a sample of the parent estimates by a binomial proportion.

* **Point estimate:** H_hat = D(-k ln p_hat), with p_hat = #{x_i > t} / N.  D is defined
  on [0, inf], so p_hat = 1 gives H_tot and p_hat = 0 gives 0.
* **Interval:** the exact Clopper-Pearson interval [p_lo, p_hi] for p, mapped through the
  map p -> D(-k ln p), which is increasing.  Its coverage is at least nominal, because
  the map is monotone, and it needs no derivative.
* **Auxiliary delta-method SE:** |D'(s_hat)| k sqrt((1 - p_hat)/(N p_hat)).  It understates
  the uncertainty where D' is close to 0, that is near s = 0 when min(n, m) > 1, and a
  ConditioningWarning is issued there.
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass

import numpy as np
from scipy import stats

from . import divergence as dv
from .characterization import ConditioningWarning

__all__ = ["Estimate", "estimate_residual_kl"]


@dataclass
class Estimate:
    value: float          # H_hat
    ci_low: float         # lower end of the exact interval
    ci_high: float        # upper end of the exact interval
    level: float
    se_delta: float       # auxiliary delta-method standard error (nan if p_hat = 0 or 1)
    s_hat: float          # -k ln p_hat
    sf_hat: float         # p_hat
    n_exceed: int         # #{x_i > t}
    n_sample: int


def estimate_residual_kl(sample, n, m, k, t, level=0.95):
    """Estimate H(f_{n,k}/f_{m,k}; t) from an i.i.d. sample of the parent.

    Returns an :class:`Estimate`."""
    x = np.asarray(sample, dtype=float).ravel()
    N = x.size
    if N == 0:
        raise ValueError("empty sample")
    if np.isnan(x).any():
        # a NaN would count in N but never as x > t, biasing p_hat downwards (A'-N8)
        raise ValueError("the sample contains NaN")
    if not (0 < level < 1):
        raise ValueError("level must be in (0, 1)")
    c = int(np.sum(x > t))
    p_hat = c / N
    alpha = 1.0 - level
    p_lo = 0.0 if c == 0 else float(stats.beta.ppf(alpha / 2, c, N - c + 1))
    p_hi = 1.0 if c == N else float(stats.beta.ppf(1 - alpha / 2, c + 1, N - c))

    def H_of_p(p):
        if p <= 0:
            return 0.0
        return float(dv.D(n, m, -k * math.log(p)))

    s_hat = math.inf if c == 0 else -k * math.log(p_hat)
    value = H_of_p(p_hat)
    if 0 < c < N:
        se = abs(float(dv.D_prime(n, m, s_hat))) * k * math.sqrt((1 - p_hat) / (N * p_hat))
    else:
        se = math.nan          # p_hat = 0 or 1: the delta method gives no information
    if min(n, m) > 1 and s_hat < 0.5:
        warnings.warn("D' is close to 0 near s = 0 when min(n, m) > 1; the delta-method SE understates "
                      "the uncertainty there; use the exact interval", ConditioningWarning, stacklevel=2)
    return Estimate(value, H_of_p(p_lo), H_of_p(p_hi), level, se, s_hat, p_hat, c, N)
