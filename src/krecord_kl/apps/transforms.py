"""The data-free layer: coordinates to measures, end-point intervals, conditioning
probabilities and condition numbers. Every measure is computed by a library function.

Orientation (design R4): upper -> D (decreasing, Proposition B); lower and poisson -> D_past
(increasing, Proposition B', design R5). Intervals are therefore mapped through their end points.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy import special

from .. import D, D_past, D_past_prime, D_prime, total_kl
from ..characterization import condition_number
from .coords import Coordinate

ORIENTATION = {"upper": "D", "lower": "Dbar", "poisson": "Dbar"}

FIXED_SENTENCE = {
    "upper": ("For fixed n, m and k, the measure at a fixed threshold t is a function of F̄(t) alone, through "
              "s = −k ln F̄(t); it carries no information about the parent beyond F̄(t)."),
    "lower": ("For fixed n, m and k, the measure at a fixed threshold t is a function of F(t) alone, through "
              "u = −k ln F(t); it carries no information about the parent beyond F(t)."),
    "poisson": ("For fixed treaty orders, the retention measure at a fixed level t is a function of μ(t) = νF̄(t) "
                "alone, the expected number of claims above t per period; it carries no information about the "
                "claim-size law beyond μ(t), and it assumes Poisson claim counts independent of the claim sizes."),
}


@dataclass(frozen=True)
class MeasureEstimate:
    n: float
    m: float
    kind: str
    value: float
    ci_low: float
    ci_high: float
    level: float
    coord: Coordinate
    cond_prob_n: float
    cond_prob_m: float
    kappa: float
    h_tot: float
    statement: str


def _kind(kind):
    if kind not in ORIENTATION:
        raise ValueError(f"kind must be one of {tuple(ORIENTATION)}, got {kind!r}")
    return kind


def measure_value(n, m, c, kind="upper"):
    """D_{n,m}(c) for the upper kind, D_past_{n,m}(c) for the lower and poisson kinds, including
    the coordinates 0 and inf."""
    _kind(kind)
    f = D if ORIENTATION[kind] == "D" else D_past
    out = f(n, m, c)
    return float(out) if np.ndim(out) == 0 else np.asarray(out, dtype=float)


def conditioning_probability(a, c, kind="upper"):
    """Probability of the conditioning event under index a at coordinate c:
    P(U_a > c) (upper), P(U_a < c) (lower), P(G_a < mu) (poisson)."""
    _kind(kind)
    if kind == "upper":
        return float(special.gammaincc(a, c)) if np.isfinite(c) else 0.0
    return float(special.gammainc(a, c)) if np.isfinite(c) else 1.0


def inversion_condition(n, m, c, kind="upper", k=1):
    """kappa = |d ln p / d ln h| at coordinate c; NaN at a coordinate of 0 or inf."""
    _kind(kind)
    if not (np.isfinite(c) and c > 0):
        return math.nan
    h = measure_value(n, m, c, kind)
    if kind == "upper":
        return float(condition_number(n, m, k, c, h))
    dp = float(D_past_prime(n, m, c))
    if dp == 0:
        return math.inf
    if kind == "lower":
        return float(h / (k * abs(dp)))
    return float(h / (c * abs(dp)))


def measure_from_coord(coord, n, m):
    """The measure with its end-point interval, the conditioning probabilities of both indices at
    the point value, kappa, H_tot and the fixed sentence of the kind."""
    kind = _kind(coord.kind)
    v = measure_value(n, m, coord.value, kind)
    a, b = measure_value(n, m, coord.ci_low, kind), measure_value(n, m, coord.ci_high, kind)
    lo, hi = (b, a) if ORIENTATION[kind] == "D" else (a, b)
    return MeasureEstimate(n=float(n), m=float(m), kind=kind, value=v, ci_low=lo, ci_high=hi, level=coord.level,
                           coord=coord, cond_prob_n=conditioning_probability(n, coord.value, kind),
                           cond_prob_m=conditioning_probability(m, coord.value, kind),
                           kappa=inversion_condition(n, m, coord.value, kind, coord.k),
                           h_tot=float(total_kl(n, m)), statement=FIXED_SENTENCE[kind])


def retention_from_coord(coord, r1, r2):
    """Retention measure of treaties r1 and r2: measure_from_coord with ranks r1 + 1 and r2 + 1."""
    if coord.kind != "poisson":
        raise ValueError("the retention measure needs a poisson coordinate")
    return measure_from_coord(coord, r1 + 1, r2 + 1)


def retention_kl(r1, r2, mu):
    """D_past(r1 + 1, r2 + 1, mu): the data-free retention measure of treaties r1 and r2 (R6)."""
    out = D_past(r1 + 1, r2 + 1, mu)
    return float(out) if np.ndim(out) == 0 else np.asarray(out, dtype=float)


def threshold_sensitivity(kappa, t, parent):
    """(dt/d ln h, relative form) = (kappa / hazard(t), kappa / (t hazard(t)) or None for t <= 0)."""
    hz = float(parent.hazard(t))
    a = kappa / hz if hz > 0 else math.inf
    return a, (a / t if t > 0 else None)


def lower_residual_kl(parent, n, m, k, t):
    """Residual measure of lower k-records on the t scale: D_past(n, m, u(t))."""
    return float(D_past(n, m, parent.u_of_t(t, k) + 0.0))


def return_period_measure(n, m, k, T):
    """D(n, m, k ln T): the measure at the T-year return level, whatever the data."""
    T = np.asarray(T, dtype=float)
    if np.any(T <= 1):
        raise ValueError("T must exceed 1")
    out = D(n, m, k * np.log(T))
    return float(out) if np.ndim(out) == 0 else np.asarray(out, dtype=float)


def _grid_image(f, lo, hi, grid=65):
    """(min, max) of f over a grid on [lo, hi], with the end points included; for the tests only."""
    if hi == math.inf:
        top = max(10 * max(lo, 1.0), 1e3)
        pts = np.concatenate((np.geomspace(max(lo, 1e-12), top, grid - 1), [math.inf]))
        pts[0] = lo
    elif lo > 0:
        pts = np.geomspace(lo, hi, grid)
    else:
        pts = np.linspace(lo, hi, grid)
    vals = np.array([float(f(p)) for p in pts])
    return float(vals.min()), float(vals.max())
