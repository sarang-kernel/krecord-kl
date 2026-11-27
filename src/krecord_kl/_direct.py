"""Independent reference computations in x (not on the gamma scale).

These functions follow the paper's definitions literally: record densities from
(1.4), survival functions from the incomplete gamma, and the residual, past and
unconditional measures as integrals in x, evaluated with mpmath quadrature.  They
are ported from the review's verification script and serve only as the
independent side of the checks in ``verification.py`` and the tests.  The
simulation of the record definition (used to test (1.4) and (1.5)) is also here.
"""
from __future__ import annotations

import heapq
import math

import mpmath as mp
import numpy as np

__all__ = [
    "f_rec",
    "logf_rec",
    "sf_rec",
    "cdf_rec",
    "hazard_rec",
    "rhazard_rec",
    "s_of",
    "H_direct",
    "Hpast_direct",
    "Htotal_direct",
    "psi_direct",
    "simulate_upper_records",
    "simulate_lower_records",
]


def _hi(P):
    return mp.inf if math.isinf(P.upper) else mp.mpf(P.upper)


def _lo(P):
    return mp.mpf(P.lower)


def f_rec(P, n, k, x):
    """Density (1.4) of the nth upper k-record at x (mpmath)."""
    S = P.mp_sf(x)
    return mp.mpf(k) ** n / mp.gamma(n) * (-mp.log(S)) ** (n - 1) * S ** (k - 1) * P.mp_pdf(x)


def logf_rec(P, n, k, x):
    out = n * mp.log(k) - mp.loggamma(n) + mp.log(P.mp_pdf(x))
    if n != 1:
        out += (n - 1) * mp.log(-P.mp_log_sf(x))
    if k != 1:
        out += (k - 1) * P.mp_log_sf(x)
    return out


def s_of(P, k, t):
    return -k * P.mp_log_sf(mp.mpf(t))


def sf_rec(P, n, k, t):
    return mp.gammainc(n, s_of(P, k, t)) / mp.gamma(n)


def cdf_rec(P, n, k, t):
    return mp.gammainc(n, 0, s_of(P, k, t)) / mp.gamma(n)


def hazard_rec(P, n, k, t):
    return f_rec(P, n, k, t) / sf_rec(P, n, k, t)


def rhazard_rec(P, n, k, t):
    return f_rec(P, n, k, t) / cdf_rec(P, n, k, t)


def _guarded(P, fn):
    """Integrand wrapper: points that round to an endpoint (Fbar = 0 or 1) carry zero mass."""
    def g(x):
        S = P.mp_sf(x)
        if S <= 0 or S >= 1:
            return mp.mpf(0)
        return fn(x)
    return g


def _quad(fn, a, b):
    if b == mp.inf:
        return mp.quad(fn, [a, a + 1, a + 5, a + 20, mp.inf])
    return mp.quad(fn, [a, (a + b) / 2, b])


def H_direct(P, n, m, k, t, l=None):
    """Residual KL between X_{n,k} and X_{m,l} (l defaults to k), by integration in x."""
    l = k if l is None else l
    t = mp.mpf(t)
    Sn, Sm = sf_rec(P, n, k, t), sf_rec(P, m, l, t)
    g = lambda x: (f_rec(P, n, k, x) / Sn) * (logf_rec(P, n, k, x) - mp.log(Sn)
                                               - logf_rec(P, m, l, x) + mp.log(Sm))
    return _quad(_guarded(P, g), t, _hi(P))


def Hpast_direct(P, n, m, k, t):
    """Past-lifetime KL between X_{n,k} and X_{m,k}, by integration in x."""
    t = mp.mpf(t)
    Fn, Fm = cdf_rec(P, n, k, t), cdf_rec(P, m, k, t)
    g = lambda x: (f_rec(P, n, k, x) / Fn) * (logf_rec(P, n, k, x) - mp.log(Fn)
                                               - logf_rec(P, m, k, x) + mp.log(Fm))
    return _quad(_guarded(P, g), _lo(P), t)


def Htotal_direct(P, n, m, k):
    """Unconditional KL between X_{n,k} and X_{m,k}, by integration in x."""
    g = lambda x: f_rec(P, n, k, x) * (logf_rec(P, n, k, x) - logf_rec(P, m, k, x))
    return _quad(_guarded(P, g), _lo(P), _hi(P))


def psi_direct(n, m, s):
    """D_{n,m}(s) by direct quadrature on the gamma scale (u > s); valid for moderate s."""
    s = mp.mpf(s)
    Gn, Gm = mp.gammainc(n, s), mp.gammainc(m, s)
    g = lambda u: (u ** (n - 1) * mp.e ** (-u) / Gn) * ((n - m) * mp.log(u) - mp.log(Gn) + mp.log(Gm))
    return mp.quad(g, [s, s + 1, s + 10, mp.inf])


# ------------------------------------------------------------ record definition
def simulate_upper_records(draw, n, k, reps, rng):
    """Simulate the nth upper k-record by its definition.

    ``draw(rng, size)`` returns i.i.d. parent draws.  The first k observations fill a
    min-heap of the k largest values; the first k-record is its minimum (the kth
    largest).  A new k-record occurs whenever an observation exceeds the current kth
    largest value; the record value is the new kth largest.  Returns an array of
    ``reps`` record values."""
    out = np.empty(reps)
    n, k = int(n), int(k)
    for r in range(reps):
        heap = list(draw(rng, k))
        heapq.heapify(heap)
        rec = 1
        while rec < n:
            x = draw(rng, 1)[0]
            if x > heap[0]:
                heapq.heapreplace(heap, x)
                rec += 1
        out[r] = heap[0]
    return out


def simulate_lower_records(draw, n, k, reps, rng):
    """Simulate the nth lower k-record by its definition (kth smallest, mirrored)."""
    neg = lambda g, size: -np.asarray(draw(g, size))
    return -simulate_upper_records(neg, n, k, reps, rng)
