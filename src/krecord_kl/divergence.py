"""Gamma-scale core: every measure of the paper as a function of s = -k ln Fbar(t).

By Proposition A (docs/theory.md, section 2) the residual measure of the paper is
H(t) = D_{n,m}(s), where

    D_{n,m}(s) = ln[Gamma(m, s)/Gamma(n, s)] + (n - m) J_n(s)/Gamma(n, s)

is the Kullback-Leibler divergence between Gamma(n, 1) and Gamma(m, 1), both
left-truncated at s.  The past measure, the k-versus-l measure and the
unconditional divergence are likewise fixed functions of s.

Backends
--------
``backend="float"`` (default) evaluates in double precision with a regime split
(docs/numerics.md):

* s = 0: the exact unconditional value;
* 0 < s <= S_SMALL: the closed form, with L_n(s) from a convergent series;
* S_SMALL < s < s_asym(n, m): the centred form D = log1p(E_w[e^Y - 1 - Y]) by
  Gauss-Laguerre quadrature, with e^Y - 1 - Y evaluated without cancellation;
* s >= s_asym(n, m): the asymptotic series D = sum_{j=2}^{12} c_j(n, m) s^{-j}, whose
  coefficients are computed exactly for each (n, m) and cached.

``backend="mp"`` evaluates with mpmath at ``dps`` significant digits (the working
precision is raised internally to absorb cancellation at large s) and returns
mpf values.
"""
from __future__ import annotations

import math
from functools import lru_cache

import mpmath as mp
import numpy as np
from scipy import integrate
from scipy import special as sc

from . import special as sp_

__all__ = [
    "D",
    "D_prime",
    "D_past",
    "D_past_prime",
    "D_kvl",
    "total_kl",
    "past_kl_limit_at_zero",
    "gamma_hazard",
    "gamma_reverse_hazard",
    "asymptotic_coeffs",
    "asymptotic_threshold",
    "asymptotic_D",
    "S_SMALL",
    "GL_MAX_ORDER",
    "NEAR_DIAGONAL",
]

#: upper end of the closed-form regime
S_SMALL = 1.0
#: largest order max(n, m) for which the Gauss-Laguerre rule is calibrated; above
#: it the centred form is integrated adaptively
GL_MAX_ORDER = 60.0
#: number of terms kept in the asymptotic series (powers s^-2 ... s^-ORDER)
ASYM_ORDER = 12
#: relative size of the last kept term at which the asymptotic regime starts
ASYM_TOL = 1e-15


# ------------------------------------------------------------------ validation
def _orders(*vals):
    out = []
    for v in vals:
        v = float(v)
        if not (v > 0 and math.isfinite(v)):
            raise ValueError(f"orders must be positive and finite, got {v}")
        out.append(v)
    return out


def _svals(s):
    arr = np.asarray(s, dtype=float)
    if np.any(arr < 0):
        raise ValueError("s must be non-negative")
    return arr


def _wdps(dps, extra=10):
    """Working digits: never below the caller's current precision, so that the mp functions
    can be differentiated by mpmath.diff (which raises the precision internally)."""
    return max(int(dps), mp.mp.dps) + extra


def _rounded(r, outp):
    """Round an mp result to the output precision (digits), independent of the context."""
    with mp.workdps(outp):
        return +r


def _mp_extra(s) -> int:
    """Extra working digits for mp evaluations at gamma-scale point s."""
    sf = float(s)
    if not math.isfinite(sf) or sf <= 1:
        return 10
    return int(2 * math.log10(sf) + math.log10(math.log(sf) + 2)) + 10


def _scalar_or_array(arr, out):
    return float(out) if np.ndim(arr) == 0 else out


# ------------------------------------------------------------------ unconditional values
def total_kl(n, m, backend="float", dps=30):
    """Unconditional divergence KL(f_{n,k} || f_{m,k}) = ln Gamma(m) - ln Gamma(n) + (n - m) psi(n).

    It does not depend on the parent or on k (Proposition A(b))."""
    outp = _wdps(dps, 0)
    n, m = _orders(n, m)
    if backend == "mp":
        with mp.workdps(_wdps(dps)):
            nn, mm = mp.mpf(n), mp.mpf(m)
            r = mp.loggamma(mm) - mp.loggamma(nn) + (nn - mm) * mp.digamma(nn)
        return _rounded(r, outp)
    return float(sc.gammaln(m) - sc.gammaln(n) + (n - m) * sc.digamma(n))


def past_kl_limit_at_zero(n, m, backend="float", dps=30):
    """Limit of the past measure as s -> 0: ln(n/m) + m/n - 1 (KL of Beta(n,1) vs Beta(m,1))."""
    outp = _wdps(dps, 0)
    n, m = _orders(n, m)
    if backend == "mp":
        with mp.workdps(_wdps(dps)):
            nn, mm = mp.mpf(n), mp.mpf(m)
            r = mp.log(nn / mm) + mm / nn - 1
        return _rounded(r, outp)
    return math.log(n / m) + m / n - 1.0


# ------------------------------------------------------------------ asymptotic series
def _ps_mul(a, b, K):
    out = [mp.mpf(0)] * (K + 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j in range(0, K + 1 - i):
            out[i + j] += ai * b[j]
    return out


def _ps_inv(a, K):
    out = [mp.mpf(0)] * (K + 1)
    out[0] = 1 / a[0]
    for k in range(1, K + 1):
        out[k] = -sum(a[i] * out[k - i] for i in range(1, k + 1)) / a[0]
    return out


def _ps_log1(a, K):
    da = [(i + 1) * a[i + 1] for i in range(K)] + [mp.mpf(0)]
    q = _ps_mul(da, _ps_inv(a, K), K)
    return [mp.mpf(0)] + [q[i - 1] / i for i in range(1, K + 1)]


def _binom(a, i):
    r = mp.mpf(1)
    for j in range(i):
        r = r * (a - j) / (j + 1)
    return r


@lru_cache(maxsize=256)
def _asym_coeffs_cached(n: float, m: float, K: int):
    with mp.workdps(60):
        nn, mm = mp.mpf(n), mp.mpf(m)
        d = nn - mm
        fact = [mp.factorial(i) for i in range(2 * K + 2)]
        # V = U - s given U > s has density proportional to (1 + eps v)^(n-1) e^(-v);
        # its moments are formal power series in eps = 1/s.
        Z = [_binom(nn - 1, i) * fact[i] for i in range(K + 1)]
        Zi = _ps_inv(Z, K)
        M = []
        for j in range(K + 1):
            num = [_binom(nn - 1, i) * fact[i + j] for i in range(K + 1 - j)] + [mp.mpf(0)] * j
            M.append(_ps_mul(num, Zi, K))
        A = [mp.mpf(0)] * (K + 1)   # E[(1 + eps V)^(-d)]
        B = [mp.mpf(0)] * (K + 1)   # d E[ln(1 + eps V)]
        for i in range(K + 1):
            c = _binom(-d, i)
            for k in range(K + 1 - i):
                A[i + k] += c * M[i][k]
        for r in range(1, K + 1):
            c = d * (-1) ** (r + 1) / r
            for k in range(K + 1 - r):
                B[r + k] += c * M[r][k]
        Lg = _ps_log1(A, K)
        return tuple(Lg[j] + B[j] for j in range(K + 1))


def asymptotic_coeffs(n, m, order=ASYM_ORDER):
    """Coefficients c_0..c_order of D_{n,m}(s) ~ sum_j c_j s^-j (c_0 = c_1 = 0,
    c_2 = d^2/2, c_3 = d^2 (n - 3) - d^3/3 with d = n - m), as mpf at 60 digits.

    They are obtained by truncated power-series arithmetic on the cumulant form
    D = ln E[(1 + V/s)^(-d)] + d E[ln(1 + V/s)] (docs/theory.md, section 4)."""
    n, m = _orders(n, m)
    return _asym_coeffs_cached(n, m, int(order))


@lru_cache(maxsize=256)
def _asym_float(n, m, K):
    c = asymptotic_coeffs(n, m, K)
    return np.array([float(x) for x in c])


def asymptotic_threshold(n, m, order=ASYM_ORDER, tol=ASYM_TOL):
    """Smallest s at which the last two kept terms of the series are below ``tol``
    relative to the leading term."""
    n, m = _orders(n, m)
    if n == m:
        return 0.0
    c = _asym_float(n, m, int(order))
    K = len(c) - 1
    cK = max(abs(c[K]), abs(c[K - 1]))
    return float((cK / abs(c[2]) / tol) ** (1.0 / (K - 2)))


def asymptotic_D(n, m, s, order=ASYM_ORDER):
    """The asymptotic series of D_{n,m}(s) truncated after s^-order (double precision)."""
    n, m = _orders(n, m)
    s = _svals(s)
    c = _asym_float(n, m, int(order))
    with np.errstate(divide="ignore"):
        e = 1.0 / s
    out = np.zeros_like(e, dtype=float)
    for j in range(len(c) - 1, 1, -1):
        out = (out + c[j]) * e
    out = out * e
    return _scalar_or_array(s, out)


def _asymptotic_D_prime(n, m, s, order=ASYM_ORDER):
    c = _asym_float(n, m, int(order))
    e = 1.0 / np.asarray(s, dtype=float)
    out = np.zeros_like(e)
    for j in range(len(c) - 1, 1, -1):
        out = (out - j * c[j]) * e
    return out * e * e


# ------------------------------------------------------------------ float regimes
def _gl_moments(n, m, s):
    """Centred Gauss-Laguerre evaluation at an array s > 0.

    Returns D, mu = E_w ln(1 + V/s) and ln Z_n(s), with w(v) = (1 + v/s)^(n-1) e^(-v)."""
    x, lw = sp_.gauss_laguerre()
    d = n - m
    L = np.log1p(x[None, :] / s[:, None])
    lwt = lw[None, :] + (n - 1.0) * L
    top = lwt.max(axis=1, keepdims=True)
    W = np.exp(lwt - top)
    Zs = W.sum(axis=1)
    W = W / Zs[:, None]
    mu = (W * L).sum(axis=1)
    Y = -d * (L - mu[:, None])
    Dv = np.log1p((W * sp_.phi2(Y)).sum(axis=1))
    lnZ = np.log(Zs) + top[:, 0]
    return Dv, mu, lnZ


def _quad_moments(n, m, s):
    """Adaptive-quadrature version of _gl_moments for one s (orders above GL_MAX_ORDER).

    The integrand of the centred form is evaluated in log space, and the integration range
    is split around the modes of both weights, (1 + v/s)^(a-1) e^(-v) for a = n and a = m."""
    d = n - m
    big = max(n, m)
    vstar = max(0.0, n - 1.0 - s)
    lw0 = (n - 1.0) * math.log1p(vstar / s) - vstar
    sd = math.sqrt(max(big - 1.0, 1.0))
    vtop = max(0.0, big - 1.0 - s)
    b = vtop + 40.0 * sd + 40.0
    pts = sorted({p for p in (max(vstar - sd, 0.0), vstar, vstar + sd, max(vtop - sd, 0.0), vtop, vtop + sd)
                  if 0.0 < p < b})

    def q(f):
        a1 = integrate.quad(f, 0.0, b, points=pts or None, epsabs=0, epsrel=1e-13, limit=500)[0]
        a2 = integrate.quad(f, b, np.inf, epsabs=0, epsrel=1e-13, limit=200)[0]
        return a1 + a2

    def lw(v):
        return (n - 1.0) * math.log1p(v / s) - v - lw0

    Z = q(lambda v: math.exp(lw(v)))
    mu = q(lambda v: math.log1p(v / s) * math.exp(lw(v))) / Z

    def integrand(v):
        y = -d * (math.log1p(v / s) - mu)
        l = lw(v)
        if abs(y) < 0.1:
            return float(sp_.phi2(np.array([y]))[0]) * math.exp(l)
        # (e^y - 1 - y) e^l without overflow
        return math.exp(y + l) - (1.0 + y) * math.exp(l) if y + l < 700 else math.inf

    Dv = math.log1p(q(integrand) / Z)
    return Dv, mu, math.log(Z) + lw0


#: above this value of D the large-order path uses the closed form, which is accurate when
#: D >> 1 (the centred form needs e^D and overflows beyond about 709)
LARGE_D = 50.0

#: |n - m| below which the small-s regime uses the centred form (the closed form loses
#: relative accuracy as eps/d^2 near the diagonal)
NEAR_DIAGONAL = 0.25


def _centred_x_gl(n, m, s, N=256):
    """Centred form on the scale X = ln U for an array of small s (near-diagonal pairs).

    Given U > s, X has density proportional to exp(n x - e^x) on (ln s, inf), which is entire
    and decays doubly exponentially, so an N-point Gauss-Legendre rule on a finite window
    converges exponentially.  Returns (D, mu) with mu = E[X]; D is formed as
    log1p(E[e^Y - 1 - Y] + E[Y]) - E[Y], Y = -d(X - mu), so that the rule's own centring
    error cancels."""
    xg, wg = sp_.gauss_legendre(N)
    d = n - m
    a = np.maximum(np.log(s), math.log(max(n, 1.0)) - 45.0 / min(n, m) - 5.0)
    b = math.log(n + 40.0 * math.sqrt(n) + 60.0)
    X = (a[:, None] + b) / 2.0 + (b - a[:, None]) / 2.0 * xg[None, :]
    lw = np.log(wg)[None, :] + n * X - np.exp(X)
    lw = lw - lw.max(axis=1, keepdims=True)
    W = np.exp(lw)
    W = W / W.sum(axis=1, keepdims=True)
    mu = (W * X).sum(axis=1)
    Y = -d * (X - mu[:, None])
    A = (W * sp_.phi2(Y)).sum(axis=1)
    B = (W * Y).sum(axis=1)
    return np.log1p(A + B) - B, mu


def _D_small(n, m, s):
    """Closed form for 0 < s <= S_SMALL."""
    d = n - m
    lnratio = sp_.log_upper_gamma(m, s) - sp_.log_upper_gamma(n, s)
    return lnratio + d * sp_.cond_log_mean_upper(n, s)


def _D_closed_from_mu(n, m, s, mu):
    """Closed form ln[Gamma(m, s)/Gamma(n, s)] + (n - m)(ln s + mu), with mu = E[ln(U/s) | U > s]
    for U ~ Gamma(n, 1) taken from _quad_moments (large orders, D > LARGE_D).  Code review
    round 2, S5: the earlier fallback to _D_small used the fixed Gauss-Laguerre log-mean,
    which is wrong for n above about 220."""
    if not math.isfinite(mu):
        return _D_small(n, m, s)
    lnratio = sp_.log_upper_gamma(m, s) - sp_.log_upper_gamma(n, s)
    return lnratio + (n - m) * (math.log(s) + mu)


def _D_prime_small(n, m, s):
    hn = math.exp(-sp_.log_scaled_upper_gamma(n, s))
    hm = math.exp(-sp_.log_scaled_upper_gamma(m, s))
    return hn - hm + (n - m) * hn * (sp_.cond_log_mean_upper(n, s) - math.log(s))


def _D_prime_zero(n, m):
    """Right limit D'(0+): 0 if n, m > 1; -1 if m = 1 < n; -inf otherwise."""
    if n > 1 and m > 1:
        return 0.0
    if m == 1 and n > 1:
        return -1.0
    return -math.inf


def _regimes(n, m, s):
    """Boolean masks (zero, small, centred, asymptotic, infinite) for array s."""
    sa = asymptotic_threshold(n, m)
    zero = s == 0
    inf = np.isinf(s)
    small = (s > 0) & (s <= S_SMALL)
    asym = np.isfinite(s) & (s >= max(sa, S_SMALL)) & ~small
    cen = (s > S_SMALL) & np.isfinite(s) & ~asym
    return zero, small, cen, asym, inf


def _float_D_and_prime(n, m, s, want_prime):
    s = _svals(s)
    flat = np.atleast_1d(s).astype(float).ravel()
    D_out = np.full(flat.shape, np.nan)
    P_out = np.full(flat.shape, np.nan) if want_prime else None
    if n == m:
        D_out[:] = 0.0
        if want_prime:
            P_out[:] = 0.0
        return s, D_out.reshape(np.shape(s)), (P_out.reshape(np.shape(s)) if want_prime else None)
    zero, small, cen, asym, inf = _regimes(n, m, flat)
    D_out[zero] = total_kl(n, m)
    D_out[inf] = 0.0
    if want_prime:
        P_out[zero] = _D_prime_zero(n, m)
        P_out[inf] = 0.0
    near = abs(n - m) < NEAR_DIAGONAL
    big = max(n, m) > GL_MAX_ORDER
    idx = np.flatnonzero(small)
    if big and idx.size:
        # large orders: the closed form cancels as eps ln Gamma(n)/D and the X-rule degrades,
        # so use the adaptive centred form (closed form once D is large, where it is accurate)
        for i in idx:
            x = flat[i]
            Dv, mu, lnZ = _quad_moments(n, m, x)
            if not math.isfinite(Dv) or Dv > LARGE_D:
                Dv = _D_closed_from_mu(n, m, x, mu)
            D_out[i] = Dv
            if want_prime:
                xr = (n - m) * mu - Dv
                if near and abs(xr) < 30.0:
                    P_out[i] = math.exp(-lnZ) * (Dv - float(sp_.phi2(np.array([xr]))[0]))
                else:
                    P_out[i] = _D_prime_small(n, m, x)
    elif near and idx.size:
        Dv, mu = _centred_x_gl(n, m, flat[idx])
        D_out[idx] = Dv
        if want_prime:
            xr = (n - m) * (mu - np.log(flat[idx])) - Dv
            for j, i in enumerate(idx):
                if abs(xr[j]) < 30.0:
                    hn = math.exp(-sp_.log_scaled_upper_gamma(n, flat[i]))
                    P_out[i] = hn * (Dv[j] - float(sp_.phi2(np.array([xr[j]]))[0]))
                else:
                    P_out[i] = _D_prime_small(n, m, flat[i])
    elif idx.size:
        for i in idx:
            D_out[i] = _D_small(n, m, flat[i])
            if want_prime:
                P_out[i] = _D_prime_small(n, m, flat[i])
    idx = np.flatnonzero(cen)
    if idx.size:
        if max(n, m) <= GL_MAX_ORDER:
            Dv, mu, lnZ = _gl_moments(n, m, flat[idx])
        else:
            res = [_quad_moments(n, m, flat[i]) for i in idx]
            # where D is large the centred form needs e^D and can overflow; the closed form,
            # built on the adaptive conditional log-mean mu, is accurate there
            res = [r if (math.isfinite(r[0]) and r[0] <= LARGE_D)
                   else (_D_closed_from_mu(n, m, flat[i], r[1]),) + tuple(r[1:])
                   for r, i in zip(res, idx)]
            Dv = np.array([r[0] for r in res])
            mu = np.array([r[1] for r in res])
            lnZ = np.array([r[2] for r in res])
        D_out[idx] = Dv
        if want_prime:
            # D'(s) = h_n(s) [D - (e^x - 1 - x)],  x = ln(h_m/h_n) = d mu - D,  h_n = 1/Z_n.
            # This form cancels only by a factor of order s.  Inside the bulk of the gamma
            # laws (s <= max(n, m) + 1), where x can be large, the closed form is used
            # instead, except near the diagonal, where the closed form cancels as eps/|d|.
            xr = (n - m) * mu - Dv
            with np.errstate(over="ignore", invalid="ignore"):
                P_out[idx] = np.exp(-lnZ) * (Dv - sp_.phi2(xr))
            near = abs(n - m) < NEAR_DIAGONAL
            bulk = ((flat[idx] <= max(n, m) + 1.0) & (not near)) | ~(np.abs(xr) < 30.0)
            for j in np.flatnonzero(bulk):
                P_out[idx[j]] = _D_prime_small(n, m, flat[idx[j]])
    idx = np.flatnonzero(asym)
    if idx.size:
        D_out[idx] = asymptotic_D(n, m, flat[idx])
        if want_prime:
            P_out[idx] = _asymptotic_D_prime(n, m, flat[idx])
    shape = np.shape(s)
    return s, D_out.reshape(shape), (P_out.reshape(shape) if want_prime else None)


# ------------------------------------------------------------------ mp evaluations
def _mp_D(n, m, s, dps):
    outp = _wdps(dps, 0)
    if n == m:
        return mp.mpf(0)
    with mp.workdps(_wdps(dps, _mp_extra(s))):
        s = mp.mpf(s)
        nn, mm = mp.mpf(n), mp.mpf(m)       # order arithmetic in mp, not in float
        if s == 0:
            r = mp.loggamma(mm) - mp.loggamma(nn) + (nn - mm) * mp.digamma(nn)
        elif mp.isinf(s):
            r = mp.mpf(0)
        else:
            Gn, Gm = mp.gammainc(nn, s), mp.gammainc(mm, s)
            r = mp.log(Gm / Gn) + (nn - mm) * sp_.mp_upper_log_moment(nn, s) / Gn
    return _rounded(r, outp)


def _mp_hazard(a, s):
    a = mp.mpf(a)
    return s ** (a - 1) * mp.e ** (-s) / mp.gammainc(a, s)


def _mp_rhazard(a, s):
    a = mp.mpf(a)
    return s ** (a - 1) * mp.e ** (-s) / mp.gammainc(a, 0, s)


def _mp_D_prime(n, m, s, dps):
    outp = _wdps(dps, 0)
    if n == m:
        return mp.mpf(0)
    if float(s) == 0:
        return mp.mpf(_D_prime_zero(n, m))
    with mp.workdps(_wdps(dps, 2 * _mp_extra(s))):
        s = mp.mpf(s)
        hn, hm = _mp_hazard(n, s), _mp_hazard(m, s)
        r = hm / hn
        val = hn * (_mp_D(n, m, s, mp.mp.dps) - (r - 1 - mp.log(r)))
    return _rounded(val, outp)


def _mp_D_past(n, m, s, dps):
    outp = _wdps(dps, 0)
    if n == m:
        return mp.mpf(0)
    with mp.workdps(_wdps(dps)):
        s = mp.mpf(s)
        nn, mm = mp.mpf(n), mp.mpf(m)
        if s == 0:
            r = mp.log(nn / mm) + mm / nn - 1
        elif mp.isinf(s):
            r = mp.loggamma(mm) - mp.loggamma(nn) + (nn - mm) * mp.digamma(nn)
        else:
            gn, gm = mp.gammainc(nn, 0, s), mp.gammainc(mm, 0, s)
            r = mp.log(gm / gn) + (nn - mm) * sp_.mp_lower_log_moment(nn, s) / gn
    return _rounded(r, outp)


def _mp_D_past_prime(n, m, s, dps):
    outp = _wdps(dps, 0)
    if n == m:
        return mp.mpf(0)
    if float(s) == 0:
        raise ValueError("D_past_prime needs s > 0")
    # the direct form cancels terms of order 1/s at small s: add -log10(s) digits
    extra = 10 + (max(0, int(math.ceil(-math.log10(float(s))))) if float(s) < 1 else 0)
    with mp.workdps(_wdps(dps, extra)):
        s = mp.mpf(s)
        nn, mm = mp.mpf(n), mp.mpf(m)
        rn, rm = _mp_rhazard(nn, s), _mp_rhazard(mm, s)
        mub = sp_.mp_lower_log_moment(nn, s) / mp.gammainc(nn, 0, s)
        r = rm - rn + (nn - mm) * rn * (mp.log(s) - mub)
    return _rounded(r, outp)


def _mp_D_kvl(n, k, l, s, dps):
    outp = _wdps(dps, 0)
    with mp.workdps(_wdps(dps, _mp_extra(s))):
        k, l, s, nn = mp.mpf(k), mp.mpf(l), mp.mpf(s), mp.mpf(n)
        if s == 0:
            r = nn * (mp.log(k / l) + l / k - 1)
        elif mp.isinf(s):
            r = mp.log(k / l) + l / k - 1
        else:
            r = (mp.log(mp.gammainc(nn, l * s / k) / mp.gammainc(nn, s)) + nn * mp.log(k / l)
                 + (l / k - 1) * mp.gammainc(nn + 1, s) / mp.gammainc(nn, s))
    return _rounded(r, outp)


def _mp_map(fn, s):
    if np.ndim(s) == 0:
        return fn(s)
    return [fn(x) for x in np.ravel(np.asarray(s, dtype=object))]


# ------------------------------------------------------------------ public functions
def D(n, m, s, backend="float", dps=30):
    """Residual divergence D_{n,m}(s) between Gamma(n, 1) and Gamma(m, 1) left-truncated at s.

    Parameters
    ----------
    n, m : positive reals (record indices).
    s : non-negative scalar or array; ``np.inf`` gives the limit 0.
    backend : "float" (vectorised double precision) or "mp" (mpmath, returns mpf).
    dps : significant digits for the mp backend.
    """
    n, m = _orders(n, m)
    if backend == "mp":
        _svals(np.asarray(s, dtype=float))
        return _mp_map(lambda x: _mp_D(n, m, x, dps), s)
    s_arr, out, _ = _float_D_and_prime(n, m, s, False)
    return _scalar_or_array(s_arr, out)


def D_prime(n, m, s, backend="float", dps=30):
    """Derivative dD_{n,m}/ds = h_n(s) [D(s) - (r - 1 - ln r)], r = h_m(s)/h_n(s), with
    h_a the Gamma(a, 1) hazard rate.  Negative for every s > 0 when n != m.

    At s = 0 the right limit is returned: 0 if n, m > 1, -1 if m = 1 < n, -inf otherwise."""
    n, m = _orders(n, m)
    if backend == "mp":
        _svals(np.asarray(s, dtype=float))
        return _mp_map(lambda x: _mp_D_prime(n, m, x, dps), s)
    s_arr, _, out = _float_D_and_prime(n, m, s, True)
    return _scalar_or_array(s_arr, out)


def _beta_scale_moments(a, s):
    """(E ln W, E W) for W on (0, 1) with density proportional to w^(a-1) e^(-s w), by the
    series int_0^1 w^(b-1) e^(-s w) dw = sum_j (-s)^j / (j! (b + j)) and its derivative in b
    (used for s <= 2)."""
    i0 = 0.0
    i1 = 0.0
    il = 0.0
    term = 1.0
    j = 0
    while True:
        b = a + j
        i0 += term / b
        i1 += term / (b + 1.0)
        il -= term / (b * b)
        if j > 5 and abs(term) < 1e-18 * abs(i0):
            break
        j += 1
        term *= -s / j
        if j > 400:
            break
    return il / i0, i1 / i0


def D_past(n, m, s, backend="float", dps=30):
    """Past divergence: KL between Gamma(n, 1) and Gamma(m, 1) right-truncated at s,

        Dbar_{n,m}(s) = ln[gamma(m, s)/gamma(n, s)] + (n - m) L_n(s)/gamma(n, s).

    Limits: ln(n/m) + m/n - 1 at s = 0 and the unconditional value as s -> inf."""
    n, m = _orders(n, m)
    if backend == "mp":
        _svals(np.asarray(s, dtype=float))
        return _mp_map(lambda x: _mp_D_past(n, m, x, dps), s)
    s = _svals(s)
    flat = np.atleast_1d(s).ravel()
    out = np.empty(flat.shape)
    for i, x in enumerate(flat):
        if n == m:
            out[i] = 0.0
        elif x == 0:
            out[i] = past_kl_limit_at_zero(n, m)
        elif math.isinf(x):
            out[i] = total_kl(n, m)
        else:
            out[i] = (sp_.log_lower_gamma(m, x) - sp_.log_lower_gamma(n, x)
                      + (n - m) * sp_.cond_log_mean_lower(n, x))
    return _scalar_or_array(s, out.reshape(np.shape(s)))


def D_past_prime(n, m, s, backend="float", dps=30):
    """Derivative of the past divergence, rho_m - rho_n + (n - m) rho_n (ln s - E[ln U | U < s])
    with rho_a the Gamma(a, 1) reverse hazard rate (s > 0).  The float backend evaluates the
    equivalent covariance form (docs/numerics.md, section 5)."""
    n, m = _orders(n, m)
    if backend == "mp":
        _svals(np.asarray(s, dtype=float))
        return _mp_map(lambda x: _mp_D_past_prime(n, m, x, dps), s)
    s = _svals(s)
    flat = np.atleast_1d(s).ravel()
    out = np.empty(flat.shape)
    for i, x in enumerate(flat):
        if n == m:
            out[i] = 0.0
            continue
        if x == 0:
            raise ValueError("D_past_prime needs s > 0")
        # Covariance form on W = U/s in (0, 1), density proportional to w^(a-1) e^(-s w):
        #   Dbar'(s) = -(E_m W - E_n W) - d E_n W (E_{n+1} ln W - E_n ln W),
        # which avoids the cancelling O(1/s) terms of rho_m - rho_n + d rho_n (ln s - mu).
        if x > max(n, m, 1.0):
            # beyond the bulk the reverse hazards are exponentially small and the direct
            # form has no cancellation
            rn = float(gamma_reverse_hazard(n, x))
            rm = float(gamma_reverse_hazard(m, x))
            out[i] = rm - rn + (n - m) * rn * (math.log(x) - sp_.cond_log_mean_lower(n, x))
            continue
        if x <= 2.0:
            EW = lambda a: _beta_scale_moments(a, x)[1]
            ElnW = lambda a: _beta_scale_moments(a, x)[0]
        else:
            lx = math.log(x)
            EW = lambda a: math.exp(sp_.log_lower_gamma(a + 1.0, x) - sp_.log_lower_gamma(a, x)) / x
            ElnW = lambda a: sp_.cond_log_mean_lower(a, x) - lx
        out[i] = -(EW(m) - EW(n)) - (n - m) * EW(n) * (ElnW(n + 1.0) - ElnW(n))
    return _scalar_or_array(s, out.reshape(np.shape(s)))


def D_kvl(n, k, l, s, backend="float", dps=30):
    """k-versus-l measure on the gamma scale: KL between the residual laws of the nth
    upper k-record and the nth upper l-record, with s = -k ln Fbar(t):

        ln[Gamma(n, l s/k)/Gamma(n, s)] + n ln(k/l) + (l/k - 1) Gamma(n+1, s)/Gamma(n, s).

    Equals n[ln(k/l) + l/k - 1] at s = 0 and tends to ln(k/l) + l/k - 1 as s -> inf; for
    n = 1 it is that constant for every s."""
    (n,) = _orders(n)
    k, l = _orders(k, l)
    if backend == "mp":
        _svals(np.asarray(s, dtype=float))
        return _mp_map(lambda x: _mp_D_kvl(n, k, l, x, dps), s)
    s = _svals(s)
    r = l / k
    c_inf = r - 1.0 - math.log(r)
    flat = np.atleast_1d(s).ravel()
    out = np.empty(flat.shape)
    for i, x in enumerate(flat):
        if x == 0:
            out[i] = n * c_inf
        elif math.isinf(x):
            out[i] = c_inf
        elif n == 1.0:
            out[i] = c_inf
        elif x <= max(S_SMALL, n + 1.0) or r * x <= max(S_SMALL, n + 1.0):
            hz = math.exp(-sp_.log_scaled_upper_gamma(n, x))
            out[i] = (sp_.log_upper_gamma(n, r * x) - sp_.log_upper_gamma(n, x)
                      - n * math.log(r) + (r - 1.0) * (n + x * hz))
        else:
            # stable form: -ln r + (r-1) n + ln[Z(rs)/Z(s)] + (r-1) s (1/Z(s) - 1)
            zm1_s = sp_.scaled_upper_gamma_minus_one(n, x)
            zm1_rs = sp_.scaled_upper_gamma_minus_one(n, r * x)
            out[i] = (-math.log(r) + (r - 1.0) * n + math.log1p(zm1_rs) - math.log1p(zm1_s)
                      - (r - 1.0) * x * zm1_s / (1.0 + zm1_s))
    return _scalar_or_array(s, out.reshape(np.shape(s)))


def gamma_hazard(a, s, backend="float", dps=30):
    """Hazard rate of Gamma(a, 1) at s: s^(a-1) e^(-s)/Gamma(a, s) = 1/Z_a(s)."""
    (a,) = _orders(a)
    if backend == "mp":
        def f(x):
            with mp.workdps(_wdps(dps)):
                x = mp.mpf(x)
                if x == 0:
                    return mp.mpf(0) if a > 1 else (mp.mpf(1) if a == 1 else mp.inf)
                return +_mp_hazard(a, x)
        return _mp_map(f, s)
    s = _svals(s)
    flat = np.atleast_1d(s).ravel()
    out = np.empty(flat.shape)
    for i, x in enumerate(flat):
        if x == 0:
            out[i] = 0.0 if a > 1 else (1.0 if a == 1 else math.inf)
        elif math.isinf(x):
            out[i] = 1.0
        else:
            out[i] = math.exp(-sp_.log_scaled_upper_gamma(a, x))
    return _scalar_or_array(s, out.reshape(np.shape(s)))


def gamma_reverse_hazard(a, s, backend="float", dps=30):
    """Reverse hazard rate of Gamma(a, 1) at s > 0: s^(a-1) e^(-s)/gamma(a, s)."""
    (a,) = _orders(a)
    if backend == "mp":
        def f(x):
            with mp.workdps(_wdps(dps)):
                return +_mp_rhazard(a, mp.mpf(x))
        return _mp_map(f, s)
    s = _svals(s)
    flat = np.atleast_1d(s).ravel()
    out = np.empty(flat.shape)
    for i, x in enumerate(flat):
        if x == 0:
            out[i] = math.inf
        elif math.isinf(x):
            out[i] = 0.0
        else:
            out[i] = math.exp((a - 1.0) * math.log(x) - x - sp_.log_lower_gamma(a, x))
    return _scalar_or_array(s, out.reshape(np.shape(s)))
