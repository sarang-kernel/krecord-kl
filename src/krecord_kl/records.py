"""Distributions of upper and lower k-record values.

Upper k-records (paper eq. 1.4).  With Lambda(x) = -ln Fbar(x),

    f_{n,k}(x) = k^n / Gamma(n) * Lambda(x)^(n-1) * Fbar(x)^(k-1) * f(x),
    Fbar_{n,k}(t) = Gamma(n, k Lambda(t)) / Gamma(n),

so that k Lambda(X_{n,k}) ~ Gamma(n, 1).

Lower k-records (paper eq. 1.5).  With -ln F in place of Lambda,

    f^L_{n,k}(x) = k^n / Gamma(n) * (-ln F(x))^(n-1) * F(x)^(k-1) * f(x),
    P(X^L_{n,k} <= t) = Gamma(n, -k ln F(t)) / Gamma(n),

so that -k ln F(X^L_{n,k}) ~ Gamma(n, 1).
"""
from __future__ import annotations

import math

import numpy as np
from scipy import special as sc

from .divergence import gamma_hazard, gamma_reverse_hazard

__all__ = ["KRecord"]


class KRecord:
    """The nth upper (or lower) k-record value of i.i.d. draws from ``parent``.

    Parameters
    ----------
    parent : Parent
    n : positive real (record index; the record definition needs an integer)
    k : positive real (integer in the record definition)
    kind : "upper" or "lower"
    """

    def __init__(self, parent, n, k=1, kind="upper"):
        if kind not in ("upper", "lower"):
            raise ValueError("kind must be 'upper' or 'lower'")
        n, k = float(n), float(k)
        if not (n > 0 and k > 0):
            raise ValueError("n and k must be positive")
        self.parent, self.n, self.k, self.kind = parent, n, k, kind

    def __repr__(self):
        return f"KRecord({self.parent!r}, n={self.n:g}, k={self.k:g}, kind={self.kind!r})"

    # ------------------------------------------------------------ gamma scale
    def to_gamma_scale(self, x):
        """k Lambda(x) for upper records, -k ln F(x) for lower records."""
        if self.kind == "upper":
            return self.k * self.parent.cumhaz(x)
        return -self.k * self.parent.log_cdf(x)

    # ------------------------------------------------------------ densities
    def logpdf(self, x):
        P = self.parent
        x = np.asarray(x, dtype=float)
        if self.kind == "upper":
            g = P.cumhaz(x)          # Lambda
            lw = P.log_sf(x)         # ln Fbar
        else:
            g = -P.log_cdf(x)        # -ln F
            lw = P.log_cdf(x)        # ln F
        with np.errstate(divide="ignore", invalid="ignore"):
            out = (self.n * math.log(self.k) - sc.gammaln(self.n) + np.log(P.pdf(x)))
            if self.n != 1:
                out = out + (self.n - 1.0) * np.log(g)
            if self.k != 1:
                out = out + (self.k - 1.0) * lw
        return out

    def pdf(self, x):
        return np.exp(self.logpdf(x))

    def sf(self, x):
        s = self.to_gamma_scale(x)
        if self.kind == "upper":
            return sc.gammaincc(self.n, s)
        return sc.gammainc(self.n, s)

    def cdf(self, x):
        s = self.to_gamma_scale(x)
        if self.kind == "upper":
            return sc.gammainc(self.n, s)
        return sc.gammaincc(self.n, s)

    def hazard(self, x):
        """f/Fbar of the record, computed as k lambda_F(x) h_n(s) (upper) or
        k r_F(x) rho_n(u) (lower), with h_n, rho_n the Gamma(n, 1) hazard and reverse hazard."""
        s = self.to_gamma_scale(x)
        if self.kind == "upper":
            return self.k * self.parent.hazard(x) * gamma_hazard(self.n, s)
        return self.k * self.parent.reverse_hazard(x) * gamma_reverse_hazard(self.n, s)

    def reverse_hazard(self, x):
        """f/F of the record."""
        s = self.to_gamma_scale(x)
        if self.kind == "upper":
            return self.k * self.parent.hazard(x) * gamma_reverse_hazard(self.n, s)
        return self.k * self.parent.reverse_hazard(x) * gamma_hazard(self.n, s)

    # ------------------------------------------------------------ sampling
    def sample(self, size, rng=None):
        """Exact draws by the gamma representation: Lambda^{-1}(G/k) for upper records and
        (-ln F)^{-1}(G/k) for lower records, G ~ Gamma(n, 1)."""
        rng = np.random.default_rng(rng)
        G = rng.gamma(self.n, size=size)
        if self.kind == "upper":
            return self.parent.cumhaz_inv(G / self.k)
        return self.parent.neglogcdf_inv(G / self.k)
