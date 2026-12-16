"""Characterisation by inversion (Corollary C).

By Proposition B, D_{n,m} is strictly decreasing from H_tot at s = 0 to 0 as
s -> inf.  It is therefore invertible, and

    Fbar(t) = exp(-D_{n,m}^{-1}(H(t)) / k).

So H determines F when n != m and k are known.

The relative condition number of this map is

    kappa = |d ln Fbar / d ln h| = h / (k |D'(s)|).

kappa is large near s = 0 when min(n, m) >= 2, because D'(0+) = 0 there. A
:class:`ConditioningWarning` is issued when kappa exceeds a threshold.
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from . import divergence as dv

__all__ = ["ConditioningWarning", "Recovery", "invert_D", "recover_survival", "condition_number"]


class ConditioningWarning(UserWarning):
    """The requested inversion or standard error is poorly conditioned."""


@dataclass
class Recovery:
    """Result of :func:`recover_survival` (arrays aligned with the input h values)."""

    sf: np.ndarray        # recovered Fbar(t_i)
    s: np.ndarray         # gamma-scale points s_i = D^{-1}(h_i)
    cond: np.ndarray      # relative condition numbers kappa_i = h_i / (k |D'(s_i)|)


def invert_D(n, m, h, s_cap=1e12):
    """The s >= 0 with D_{n,m}(s) = h, for 0 < h <= H_tot.

    The bracket is seeded with s0 = |n - m| / sqrt(2 h), from the leading term of the large-s
    expansion D ~ (n - m)^2 / (2 s^2), and widened geometrically.  ``s_cap`` bounds the
    widening only: the last bracket tried is s_cap itself, and a root found below the seed is
    returned even if it exceeds s_cap (D is accurate at any s, by the asymptotic series)."""
    n, m = float(n), float(m)
    if n == m:
        raise ValueError("D_{n,n} = 0 is not invertible; n must differ from m")
    h = float(h)
    tot = dv.total_kl(n, m)
    if not (h > 0):
        raise ValueError("h must be positive (h -> 0 corresponds to s -> inf)")
    # D near s = 0 and H_tot are two evaluations of the same value; a relative tolerance of
    # 1e-10 (the accuracy target) accepts D's own values there (panel review A'-S1)
    if h > tot * (1 + 1e-10):
        raise ValueError(f"h = {h} exceeds the unconditional value H_tot = {tot}")
    if h >= tot:
        return 0.0
    f = lambda s: float(dv.D(n, m, s)) - h
    # H_tot (and D at s = 0) is exact while D at 0+ carries the rounding of its closed form, so
    # D - h can change sign between s = 0 and the smallest positive s.  The bracket therefore
    # starts at 1e-300: if D(1e-300) <= h the root lies below 1e-300 and 0 is returned
    # (panel review A'-R2-S1; a bracket from 0 needed about 1040 bisections towards 0)
    lo = 1e-300
    if f(lo) <= 0:
        return 0.0
    hi = max(abs(n - m) / math.sqrt(2.0 * h), 1.0)
    while float(dv.D(n, m, hi)) > h:
        if hi >= s_cap:
            raise ValueError(f"the root lies above s_cap = {s_cap:g}; pass a larger s_cap")
        # the cap is tested after D has been evaluated at the widened bracket (panel review
        # C'-F9): previously a root just below s_cap was refused when the next x4 step passed it
        hi = min(hi * 4.0, s_cap)
    # a root near lo can still take up to log2(hi/1e-300), about 1000, bisection steps
    return brentq(f, lo, hi, xtol=1e-300, rtol=1e-15, maxiter=1100)


def condition_number(n, m, k, s, h):
    """kappa = h / (k |D'(s)|) (relative condition number of Fbar with respect to h)."""
    dp = abs(float(dv.D_prime(n, m, s)))
    return math.inf if dp == 0 else h / (k * dp)


def recover_survival(h_values, n, m, k, cond_warn=1e6):
    """Recover Fbar(t_i) = exp(-D^{-1}(h_i)/k) from values h_i = H(t_i).

    Returns a :class:`Recovery`; warns with :class:`ConditioningWarning` where kappa > ``cond_warn``."""
    h = np.atleast_1d(np.asarray(h_values, dtype=float))
    s = np.array([invert_D(n, m, x) for x in h])
    cond = np.array([condition_number(n, m, k, si, hi) for si, hi in zip(s, h)])
    bad = cond > cond_warn
    if np.any(bad):
        warnings.warn(f"{int(bad.sum())} of {h.size} inversions have condition number above {cond_warn:g} "
                      f"(max {np.max(cond):.3g}); near s = 0 with min(n, m) >= 2 the inversion is poorly "
                      "conditioned", ConditioningWarning, stacklevel=2)
    return Recovery(np.exp(-s / k), s, cond)
