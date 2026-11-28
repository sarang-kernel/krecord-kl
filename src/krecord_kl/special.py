"""Special functions on the gamma scale.

Notation (as in docs/theory.md):

* Gamma(a, s)  upper incomplete gamma, int_s^inf u^(a-1) e^(-u) du (unregularised);
* gamma(a, s)  lower incomplete gamma, Gamma(a) - Gamma(a, s);
* Z_a(s)       scaled upper gamma, e^s s^(1-a) Gamma(a, s) = int_0^inf (1 + v/s)^(a-1) e^(-v) dv;
* J_a(s)       int_s^inf u^(a-1) e^(-u) ln u du = d Gamma(b, s)/db at b = a;
* L_a(s)       int_0^s u^(a-1) e^(-u) ln u du = d gamma(b, s)/db at b = a.

Every double-precision routine here is scalar; the vectorised drivers live in
divergence.py.  The mpmath routines take and return mpf values at the caller's
working precision.
"""
from __future__ import annotations

import math
from functools import lru_cache

import mpmath as mp
import numpy as np
from numpy.polynomial.laguerre import laggauss
from numpy.polynomial.legendre import leggauss
from scipy import special as sc

__all__ = [
    "GL_NODES",
    "gauss_laguerre",
    "gauss_legendre",
    "scaled_upper_gamma",
    "log_scaled_upper_gamma",
    "scaled_upper_gamma_minus_one",
    "log_upper_gamma",
    "log_lower_gamma",
    "cond_log_mean_upper",
    "cond_log_mean_lower",
    "phi2",
    "mp_upper_gamma",
    "mp_lower_gamma",
    "mp_upper_log_moment",
    "mp_lower_log_moment",
]

#: number of Gauss-Laguerre nodes used by the centred regime (calibrated in
#: tests/test_divergence.py; larger rules lose accuracy because numpy's weights
#: underflow)
GL_NODES = 80


@lru_cache(maxsize=8)
def gauss_laguerre(N: int = GL_NODES):
    """Nodes x_i and log-weights ln w_i of the N-point Gauss-Laguerre rule.

    Weights that underflow to zero are dropped (they carry no mass in double
    precision)."""
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        x, w = laggauss(N)
    keep = np.isfinite(w) & (w > 0)
    x, w = x[keep], w[keep]
    x.setflags(write=False)
    lw = np.log(w)
    lw.setflags(write=False)
    return x, lw


@lru_cache(maxsize=8)
def gauss_legendre(N: int = 256):
    """Nodes and weights of the N-point Gauss-Legendre rule on [-1, 1]."""
    x, w = leggauss(N)
    x.setflags(write=False)
    w.setflags(write=False)
    return x, w


# ------------------------------------------------------------------ helpers
def phi2(y):
    """y^2 phi(y) with phi(y) = (e^y - 1 - y)/y^2, i.e. e^y - 1 - y, computed without
    cancellation for small |y| (Taylor series for |y| < 0.1)."""
    y = np.asarray(y, dtype=float)
    out = np.empty_like(y)
    small = np.abs(y) < 0.1
    ys = y[small]
    # e^y - 1 - y = sum_{j>=2} y^j / j!  (terms to j = 12 give < 1e-17 relative for |y| < 0.1)
    acc = np.zeros_like(ys)
    term = ys * ys / 2.0
    for j in range(3, 14):
        acc += term
        term = term * ys / j
    out[small] = acc
    yb = y[~small]
    out[~small] = np.expm1(yb) - yb
    return out


def _cf_scaled_upper(a: float, x: float) -> float:
    """Z_a(x) by the Legendre continued fraction (modified Lentz), valid for x > a - 1
    and fast for x >= a + 1.  Gamma(a, x) = e^{-x} x^a / (x + 1 - a - 1(1-a)/(x + 3 - a - ...))."""
    tiny = 1e-300
    b = x + 1.0 - a
    c = 1.0 / tiny
    d = 1.0 / b
    h = d
    for i in range(1, 2000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < 1e-16:
            break
    # Gamma(a, x) = e^{-x} x^a h  =>  Z = e^x x^{1-a} Gamma(a, x) = x h
    return x * h


def log_scaled_upper_gamma(a: float, x: float) -> float:
    """ln Z_a(x) = x + (1 - a) ln x + ln Gamma(a, x) for real a and x > 0."""
    if x <= 0:
        raise ValueError("x must be positive")
    if x >= a + 1.0 or a <= 0:
        if x < 1.0 and a <= 0:
            # rarely needed: small x with non-positive a; use mpmath
            with mp.workdps(30):
                xm = mp.mpf(x)
                return float(xm + (1 - a) * mp.log(xm) + mp.log(mp.gammainc(a, xm)))
        return math.log(_cf_scaled_upper(a, x))
    lq = math.log(sc.gammaincc(a, x)) + float(sc.gammaln(a))
    return x + (1.0 - a) * math.log(x) + lq


def scaled_upper_gamma(a: float, x: float) -> float:
    """Z_a(x) = e^x x^(1-a) Gamma(a, x) for real a and x > 0 (inf if it overflows)."""
    lz = log_scaled_upper_gamma(a, x)
    return math.exp(lz) if lz < 709.0 else math.inf


def scaled_upper_gamma_minus_one(a: float, x: float) -> float:
    """Z_a(x) - 1 without cancellation, from Z_a(x) = 1 + (a - 1)/x * Z_{a-1}(x)."""
    if a == 1.0:
        return 0.0
    if x >= a + 1.0:
        return (a - 1.0) / x * _cf_scaled_upper(a - 1.0, x)
    return scaled_upper_gamma(a, x) - 1.0


def log_upper_gamma(a: float, x: float) -> float:
    """ln Gamma(a, x) for a > 0 and x >= 0, without underflow."""
    if x == 0:
        return float(sc.gammaln(a))
    if x < a + 1.0:
        q = sc.gammaincc(a, x)
        if q > 1e-280:
            return math.log(q) + float(sc.gammaln(a))
    return (a - 1.0) * math.log(x) - x + log_scaled_upper_gamma(a, x)


def log_lower_gamma(a: float, x: float) -> float:
    """ln gamma(a, x) for a > 0 and x > 0, without underflow for small x."""
    if x <= 0:
        raise ValueError("x must be positive")
    if x < a + 1.0:
        # gamma(a, x) = e^{-x} x^a sum_j x^j / (a (a+1) ... (a+j))
        term = 1.0 / a
        tot = term
        ap = a
        for _ in range(10000):
            ap += 1.0
            term *= x / ap
            tot += term
            if term < tot * 1e-17:
                break
        return a * math.log(x) - x + math.log(tot)
    q = math.exp(log_upper_gamma(a, x) - sc.gammaln(a))
    return float(sc.gammaln(a)) + math.log1p(-q)


def _series_L_over_gamma(a: float, x: float) -> float:
    """L_a(x)/Gamma(a) by the convergent series
    L_a(x) = x^a sum_j (-x)^j / j! [ln x/(a + j) - 1/(a + j)^2]; used for x <= 2."""
    lx = math.log(x)
    tot = 0.0
    term = 1.0
    j = 0
    while True:
        b = a + j
        t = term * (lx / b - 1.0 / (b * b))
        tot += t
        if j > 5 and abs(t) < 1e-18 * max(1.0, abs(tot)):
            break
        j += 1
        term *= -x / j
        if j > 500:
            break
    return math.exp(a * lx - sc.gammaln(a)) * tot


#: above this order the fixed Gauss-Laguerre rule in cond_log_mean_upper is replaced by
#: adaptive quadrature: the weight (1 + v/x)^(a-1) e^(-v) peaks at v = a - 1 - x with width
#: about sqrt(a), and for a above about 220 its mass lies beyond the largest of the 80 nodes
#: (296.97), which made the result wrong (code review round 2, S5)
GL_MAX_ORDER_SPECIAL = 60.0


def _cond_log_mean_upper_quad(a: float, x: float) -> float:
    """E[ln(U/x) | U > x] for U ~ Gamma(a, 1) by adaptive quadrature in v = U - x, with the
    range split around the mode of the weight (1 + v/x)^(a-1) e^(-v), evaluated in log space."""
    from scipy import integrate

    vstar = max(0.0, a - 1.0 - x)
    lw0 = (a - 1.0) * math.log1p(vstar / x) - vstar
    sd = math.sqrt(max(a - 1.0, 1.0))
    b = vstar + 40.0 * sd + 40.0
    pts = sorted({p for p in (max(vstar - sd, 0.0), vstar, vstar + sd) if 0.0 < p < b})

    def w(v):
        return math.exp((a - 1.0) * math.log1p(v / x) - v - lw0)

    def q(f):
        a1 = integrate.quad(f, 0.0, b, points=pts or None, epsabs=0, epsrel=1e-13, limit=500)[0]
        a2 = integrate.quad(f, b, np.inf, epsabs=0, epsrel=1e-13, limit=200)[0]
        return a1 + a2

    Z = q(w)
    return q(lambda v: math.log1p(v / x) * w(v)) / Z


def cond_log_mean_upper(a: float, x: float) -> float:
    """E[ln U | U > x] = J_a(x)/Gamma(a, x) for U ~ Gamma(a, 1), x > 0.

    Small x: (psi(a) - L_a(x)/Gamma(a)) / Q(a, x).  Larger x: ln x + E_w ln(1 + V/x)
    by Gauss-Laguerre on w(v) = (1 + v/x)^(a-1) e^(-v) for a <= GL_MAX_ORDER_SPECIAL, and by
    adaptive quadrature on the same weight above it."""
    if x <= 2.0:
        return (float(sc.digamma(a)) - _series_L_over_gamma(a, x)) / float(sc.gammaincc(a, x))
    if a > GL_MAX_ORDER_SPECIAL:
        return math.log(x) + _cond_log_mean_upper_quad(a, x)
    xs, lw = gauss_laguerre()
    L = np.log1p(xs / x)
    lwt = lw + (a - 1.0) * L
    lwt = lwt - lwt.max()
    W = np.exp(lwt)
    return math.log(x) + float((W * L).sum() / W.sum())


def cond_log_mean_lower(a: float, x: float) -> float:
    """E[ln U | U < x] = L_a(x)/gamma(a, x) for U ~ Gamma(a, 1), x > 0."""
    if x <= 2.0:
        # ratio of the two alternating series, so that the common factor x^a cancels:
        # E[ln W] = -sum (-x)^j/(j! (a+j)^2) / sum (-x)^j/(j! (a+j)), with U = x W
        num = 0.0
        den = 0.0
        term = 1.0
        j = 0
        while True:
            b = a + j
            num -= term / (b * b)
            den += term / b
            if j > 5 and abs(term) < 1e-18 * abs(den):
                break
            j += 1
            term *= -x / j
            if j > 500:
                break
        return math.log(x) + num / den
    q = float(sc.gammaincc(a, x))
    if q < 0.5:
        # complement: psi(a) = P E[ln U | U < x] + Q E[ln U | U > x]
        return (float(sc.digamma(a)) - q * cond_log_mean_upper(a, x)) / (1.0 - q)
    # x moderate but below the bulk of Gamma(a): scaled quadrature on (0, 1)
    from scipy import integrate

    num = integrate.quad(lambda w: math.exp(-x * w), 0.0, 1.0, weight="alg-loga",
                         wvar=(a - 1.0, 0.0), epsabs=0, epsrel=2e-14, limit=200)[0]
    den = integrate.quad(lambda w: math.exp(-x * w), 0.0, 1.0, weight="alg",
                         wvar=(a - 1.0, 0.0), epsabs=0, epsrel=2e-14, limit=200)[0]
    return math.log(x) + num / den


# ------------------------------------------------------------------ mpmath
def mp_upper_gamma(a, s):
    """Gamma(a, s) (mpmath)."""
    return mp.gammainc(a, s)


def mp_lower_gamma(a, s):
    """gamma(a, s) (mpmath)."""
    return mp.gammainc(a, 0, s)


def mp_upper_log_moment(a, s):
    """J_a(s) as d Gamma(b, s)/db at b = a (mpmath numerical differentiation; a plain
    quadrature of the integral loses accuracy for s above about 50)."""
    s = mp.mpf(s)
    return mp.diff(lambda b: mp.gammainc(b, s), a)


def mp_lower_log_moment(a, s):
    """L_a(s) as d gamma(b, s)/db at b = a (mpmath)."""
    s = mp.mpf(s)
    return mp.diff(lambda b: mp.gammainc(b, 0, s), a)
