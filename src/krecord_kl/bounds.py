"""Corrected bounds (docs/theory.md, section 6; referee report sections 5.6-5.8).

All bounds hold for every continuous parent.  No condition on the shape of the
density is needed.

* :func:`residual_hazard_bound`: by (5.2), f_{n,k}/f_{m,k} is proportional to
  Lambda^(n-m).
  * For n < m this ratio is decreasing and H(t) <= ln(lambda_{n,k}/lambda_{m,k}).
    The right side is positive, so the bound is informative.
  * For n > m the inequality reverses, H(t) >= ln(lambda_{n,k}/lambda_{m,k}). The
    right side is <= 0, so the bound is vacuous.
* :func:`past_reverse_hazard_bound`: for n > m, Hbar(t) <= ln(r_{n,k}/r_{m,k}).
  For n < m, Hbar(t) >= ln(r_{n,k}/r_{m,k}), which is vacuous.
* :func:`residual_derivative_bound` (Corollary D, new): for every n != m,
  H(t) <= rho - 1 - ln rho with rho = lambda_{m,k}/lambda_{n,k}. This is the
  condition D' <= 0 of Proposition B. For n < m it is sharper than the hazard
  bound, and for n > m it is the only informative upper bound.
* Bound 3 of the paper is false; its replacement is the exact value H_tot
  (:func:`krecord_kl.total_kl`).
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from . import divergence as dv
from . import special as sp_
from .measures import gamma_scale_point

__all__ = ["Bound", "residual_hazard_bound", "past_reverse_hazard_bound", "residual_derivative_bound"]


@dataclass
class Bound:
    """A corrected bound evaluated at one t.

    Attributes
    ----------
    statement : the inequality in words
    bound : value of the bounding expression
    value : the bounded quantity
    holds : whether value and bound satisfy the stated inequality
    informative : whether the bound says more than the trivial H >= 0
    """

    statement: str
    bound: float
    value: float
    holds: bool
    informative: bool


def _log_hazard_ratio(n, m, s):
    """ln(h_n/h_m); see special.log_gamma_hazard_ratio (stable beyond the bulk)."""
    return sp_.log_gamma_hazard_ratio(n, m, s)


def _log_rhazard_ratio(n, m, s):
    """ln(rho_n/rho_m); see special.log_gamma_reverse_hazard_ratio (stable in the bulk of large
    orders)."""
    return sp_.log_gamma_reverse_hazard_ratio(n, m, s)


def residual_hazard_bound(parent, n, m, k, t):
    """Corrected Bound 1: H <= ln(lambda_n/lambda_m) for n < m (informative), H >= ln(lambda_n/lambda_m)
    for n > m (vacuous)."""
    if n == m:
        raise ValueError("n must differ from m")
    s = float(gamma_scale_point(parent, k, t))
    if s == 0:
        raise ValueError("needs Fbar(t) < 1")
    b = _log_hazard_ratio(n, m, s)
    h = float(dv.D(n, m, s))
    if n < m:
        return Bound("H(t) <= ln(lambda_n/lambda_m)  (n < m)", b, h, h <= b * (1 + 1e-12), b > 0)
    return Bound("H(t) >= ln(lambda_n/lambda_m)  (n > m; right side <= 0)", b, h, h >= b, False)


def past_reverse_hazard_bound(parent, n, m, k, t):
    """Corrected Bound 2: Hbar <= ln(r_n/r_m) for n > m (informative), Hbar >= ln(r_n/r_m) for n < m (vacuous)."""
    if n == m:
        raise ValueError("n must differ from m")
    s = float(gamma_scale_point(parent, k, t))
    if s == 0:
        raise ValueError("needs F(t) > 0")
    b = _log_rhazard_ratio(n, m, s)
    hp = float(dv.D_past(n, m, s))
    if n > m:
        return Bound("Hbar(t) <= ln(r_n/r_m)  (n > m)", b, hp, hp <= b * (1 + 1e-12), b > 0)
    return Bound("Hbar(t) >= ln(r_n/r_m)  (n < m; right side <= 0)", b, hp, hp >= b, False)


def residual_derivative_bound(parent, n, m, k, t):
    """Corollary D: H(t) <= rho - 1 - ln rho, rho = lambda_{m,k}/lambda_{n,k}, for every n != m."""
    if n == m:
        raise ValueError("n must differ from m")
    s = float(gamma_scale_point(parent, k, t))
    if s == 0:
        raise ValueError("needs Fbar(t) < 1")
    x = -_log_hazard_ratio(n, m, s)          # ln rho
    b = float(sp_.phi2([x])[0]) if x < 700 else math.inf
    h = float(dv.D(n, m, s))
    return Bound("H(t) <= rho - 1 - ln rho,  rho = lambda_m/lambda_n", b, h, h <= b * (1 + 1e-12), True)
