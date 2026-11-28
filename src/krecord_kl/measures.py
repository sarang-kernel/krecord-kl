"""The paper's measures on the t-scale, for upper k-records.

Each function maps (parent, k, t) to s = -k ln Fbar(t) and evaluates the
gamma-scale function of Proposition A:

=========================================  =========================================
measure                                    value
=========================================  =========================================
residual H(f_{n,k}/f_{m,k}; t), eq. (2.1)  D_{n,m}(s)
past Hbar(f_{n,k}/f_{m,k}; t)              Dbar_{n,m}(s)
k versus l, H(f_{n,k}/f_{n,l}; t)          D_kvl(n, k, l; s)
unconditional H(f_{n,k}/f_{m,k})           ln Gamma(m) - ln Gamma(n) + (n - m) psi(n)
derivative dH/dt                           D'_{n,m}(s) * k * lambda_F(t)
hazard ratio lambda_{n,k}/lambda_{m,k}     s^(n-m) Gamma(m, s)/Gamma(n, s)
reverse-hazard ratio r_{n,k}/r_{m,k}       s^(n-m) gamma(m, s)/gamma(n, s)
=========================================  =========================================

A time t at or beyond the upper end of the support (Fbar(t) = 0) raises ValueError,
as does t at or below the lower end for the past measure (F(t) = 0).
"""
from __future__ import annotations

import math

import mpmath as mp
import numpy as np

from . import divergence as dv
from . import special as sp_

__all__ = [
    "residual_kl",
    "past_kl",
    "total_kl",
    "k_vs_l_kl",
    "residual_kl_derivative",
    "hazard_ratio",
    "reverse_hazard_ratio",
    "gamma_scale_point",
]

total_kl = dv.total_kl


def _mp_sequence(t):
    return isinstance(t, (list, tuple, np.ndarray))


def _map_mp_t(fn):
    """The mp backend works on one t at a time; a sequence of t is mapped and returned as a flat
    list, as for the gamma-scale functions (panel review A'-S4).  The arguments are bound to the
    function's own signature, so keyword and positional calls behave as without the wrapper
    (panel review round 2, B'-R2-S1)."""
    import functools
    import inspect

    sig = inspect.signature(fn)

    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        ba = sig.bind(*args, **kwargs)
        ba.apply_defaults()
        t = ba.arguments["t"]
        if ba.arguments["backend"] == "mp" and _mp_sequence(t):
            out = []
            for x in np.ravel(np.asarray(t, dtype=object)):
                ba.arguments["t"] = x
                out.append(fn(*ba.args, **ba.kwargs))
            return out
        return fn(*ba.args, **ba.kwargs)

    return wrapper


def gamma_scale_point(parent, k, t, backend="float", dps=30):
    """s = -k ln Fbar(t); raises ValueError if Fbar(t) = 0."""
    if backend not in ("float", "mp"):
        raise ValueError(f"backend must be 'float' or 'mp', got {backend!r}")
    s = parent.s_of_t(t, k, backend=backend, dps=dps)
    bad = (not mp.isfinite(s)) if backend == "mp" else (not np.all(np.isfinite(s)))
    if bad:
        raise ValueError("t is at or beyond the upper end of the support (Fbar(t) = 0)")
    return s


@_map_mp_t
def residual_kl(parent, n, m, k, t, backend="float", dps=30):
    """Residual measure H(f_{n,k}/f_{m,k}; t) = D_{n,m}(-k ln Fbar(t)) (Proposition A)."""
    return dv.D(n, m, gamma_scale_point(parent, k, t, backend, dps), backend=backend, dps=dps)


@_map_mp_t
def past_kl(parent, n, m, k, t, backend="float", dps=30):
    """Past-lifetime measure Hbar(f_{n,k}/f_{m,k}; t) = Dbar_{n,m}(-k ln Fbar(t))."""
    s = gamma_scale_point(parent, k, t, backend, dps)
    if np.any(np.asarray(float(s) if backend == "mp" else s) == 0):
        raise ValueError("the past measure needs F(t) > 0")
    return dv.D_past(n, m, s, backend=backend, dps=dps)


@_map_mp_t
def k_vs_l_kl(parent, n, k, l, t, backend="float", dps=30):
    """k-versus-l measure H(f_{n,k}/f_{n,l}; t) (Lemma 4.2) on the gamma scale."""
    return dv.D_kvl(n, k, l, gamma_scale_point(parent, k, t, backend, dps), backend=backend, dps=dps)


@_map_mp_t
def residual_kl_derivative(parent, n, m, k, t, backend="float", dps=30):
    """dH/dt = D'_{n,m}(s) * ds/dt with ds/dt = k f(t)/Fbar(t)."""
    s = gamma_scale_point(parent, k, t, backend, dps)
    if backend == "mp":
        with mp.workdps(max(dps, mp.mp.dps) + 10):
            lam = parent.mp_pdf(mp.mpf(t)) / parent.mp_sf(mp.mpf(t))
            return +(dv.D_prime(n, m, s, backend="mp", dps=dps) * k * lam)
    return dv.D_prime(n, m, s) * k * parent.hazard(t)


@_map_mp_t
def hazard_ratio(parent, n, m, k, t, backend="float", dps=30):
    """lambda_{n,k}(t)/lambda_{m,k}(t) = s^(n-m) Gamma(m, s)/Gamma(n, s) (the correct c(t))."""
    s = gamma_scale_point(parent, k, t, backend, dps)
    if backend == "mp":
        with mp.workdps(max(dps, mp.mp.dps) + 10):
            s = mp.mpf(s)
            return +(s ** (n - m) * mp.gammainc(m, s) / mp.gammainc(n, s))
    return _ratio(n, m, s, None, n_gt_m_at_zero=0.0)


@_map_mp_t
def reverse_hazard_ratio(parent, n, m, k, t, backend="float", dps=30):
    """r_{n,k}(t)/r_{m,k}(t) = s^(n-m) gamma(m, s)/gamma(n, s)."""
    s = gamma_scale_point(parent, k, t, backend, dps)
    if backend == "mp":
        with mp.workdps(max(dps, mp.mp.dps) + 10):
            s = mp.mpf(s)
            return +(s ** (n - m) * mp.gammainc(m, 0, s) / mp.gammainc(n, 0, s))
    return _ratio(n, m, s, sp_.log_lower_gamma, n_gt_m_at_zero=None)


def _ratio(n, m, s, logg, n_gt_m_at_zero):
    s = np.asarray(s, dtype=float)
    flat = np.atleast_1d(s).ravel()
    out = np.empty(flat.shape)
    for i, x in enumerate(flat):
        if x == 0:
            if n_gt_m_at_zero is None:          # reverse hazards: gamma(a, s) ~ s^a / a
                out[i] = n / m
            else:                               # hazards: s^(n-m) Gamma(m)/Gamma(n)
                out[i] = 0.0 if n > m else (1.0 if n == m else math.inf)
        elif logg is None:                      # hazards: the stable log ratio (A'-N2)
            out[i] = math.exp(sp_.log_gamma_hazard_ratio(n, m, x))
        else:                                   # reverse hazards: the stable log ratio (A'-R2-N2)
            out[i] = math.exp(sp_.log_gamma_reverse_hazard_ratio(n, m, x))
    return float(out[0]) if s.ndim == 0 else out.reshape(s.shape)
