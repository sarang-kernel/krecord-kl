"""Parent distributions and the map t -> s = -k ln Fbar(t).

A parent supplies the cumulative hazard Lambda(x) = -ln Fbar(x) and its inverse, the
log-distribution function ln F(x) and the inverse of -ln F (for lower records), the
density, the support and the shape of the density.  Built-in parents also supply
mpmath versions so that the verification can run at 30 or more digits.

The five built-in families are the parents of the paper and of the referee review:

=====================  ======================  ==================  =====================
parent                 Fbar(x)                 Lambda(x)           Lambda^{-1}(y)
=====================  ======================  ==================  =====================
Exponential(rate)      exp(-rate x)            rate x              y / rate
Weibull(c, scale=1)    exp(-(x/scale)^c)       (x/scale)^c         scale y^(1/c)
FiniteRange(a, b)      (1 - x/b)^a, x < b      -a ln(1 - x/b)      b (1 - e^(-y/a))
Uniform(b)             FiniteRange(1, b)
PowerFunction(c, b=1)  1 - (x/b)^c, x < b      -ln(1 - (x/b)^c)    b (1 - e^(-y))^(1/c)
=====================  ======================  ==================  =====================

``power2x()`` returns PowerFunction(2, 1), the paper's f(x) = 2x on (0, 1].
``FromScipy(frozen)`` adapts any scipy.stats continuous distribution (double precision
only).  Further laws are added by subclassing :class:`Parent`.
"""
from __future__ import annotations

import math

import mpmath as mp
import numpy as np

__all__ = [
    "Parent",
    "Exponential",
    "Weibull",
    "FiniteRange",
    "Uniform",
    "PowerFunction",
    "power2x",
    "FromScipy",
    "PAPER_PARENTS",
]


def _log_cdf_from_log_sf(lsf):
    """ln F = ln(1 - e^{ln Fbar}) without cancellation: log1p(-Fbar) when Fbar < 1/2,
    log(-expm1(ln Fbar)) otherwise."""
    lsf = np.asarray(lsf, dtype=float)
    with np.errstate(divide="ignore"):
        return np.where(lsf < -math.log(2.0), np.log1p(-np.exp(lsf)), np.log(-np.expm1(lsf)))


def _mp_log_cdf_from_log_sf(lsf):
    if lsf < -mp.log(2):
        return mp.log1p(-mp.e ** lsf)
    return mp.log(-mp.expm1(lsf))


def _pos(name, v):
    v = float(v)
    if not (v > 0 and math.isfinite(v)):
        raise ValueError(f"{name} must be positive and finite, got {v}")
    return v


class Parent:
    """Base class.  Subclasses implement the float methods ``_log_sf``, ``_log_cdf``,
    ``_pdf``, ``_cumhaz_inv`` and ``_neglogcdf_inv`` on the interior of the support, and
    optionally the mp methods ``mp_log_sf``, ``mp_log_cdf`` and ``mp_pdf``.

    Attributes
    ----------
    name : str
    lower, upper : float, the support (upper may be inf)
    density_shape : "increasing", "decreasing", "constant" or "neither" (shape of f on
        the support; used by the paper's bound claims)
    mp_capable : bool
    """

    name = "parent"
    lower = 0.0
    upper = math.inf
    density_shape = "neither"
    mp_capable = True

    # ---------------------------------------------------------------- float, vectorised
    def _clip(self, x):
        return np.asarray(x, dtype=float)

    def log_sf(self, x):
        """ln Fbar(x); 0 below the support, -inf at or above its upper end."""
        x = self._clip(x)
        out = np.zeros_like(x)
        inside = (x > self.lower) & (x < self.upper)
        out[x >= self.upper] = -np.inf
        out[inside] = self._log_sf(x[inside])
        return out if out.ndim else float(out)

    def log_cdf(self, x):
        """ln F(x); -inf at or below the lower end, 0 at or above the upper end."""
        x = self._clip(x)
        out = np.full_like(x, -np.inf)
        inside = (x > self.lower) & (x < self.upper)
        out[x >= self.upper] = 0.0
        out[inside] = self._log_cdf(x[inside])
        return out if out.ndim else float(out)

    def sf(self, x):
        return np.exp(self.log_sf(x))

    def cdf(self, x):
        return np.exp(self.log_cdf(x))

    def cumhaz(self, x):
        """Lambda(x) = -ln Fbar(x)."""
        return -self.log_sf(x)

    def pdf(self, x):
        x = self._clip(x)
        out = np.zeros_like(x)
        inside = (x > self.lower) & (x < self.upper)
        out[inside] = self._pdf(x[inside])
        return out if out.ndim else float(out)

    def hazard(self, x):
        """Parent hazard rate f/Fbar.

        Computed without forming Fbar, so that it stays finite where Fbar underflows (panel
        review B'-F2, C'-F4): in closed form for the built-in families, as exp(ln f - ln Fbar)
        otherwise.  At x = lower it is the right limit; below the support it is 0 and at or
        above the upper end nan."""
        x = self._clip(x)
        out = np.zeros_like(x)
        inside = (x >= self.lower) & (x < self.upper)
        out[x >= self.upper] = np.nan
        with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
            out[inside] = self._hazard(x[inside])
        return out if out.ndim else float(out)

    def reverse_hazard(self, x):
        """Parent reverse hazard rate f/F, without forming F (closed forms for the built-in
        families, exp(ln f - ln F) otherwise).  nan at or below the lower end, 0 at or above
        the upper end."""
        x = self._clip(x)
        out = np.zeros_like(x)
        inside = (x > self.lower) & (x < self.upper)
        out[x <= self.lower] = np.nan
        with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
            out[inside] = self._reverse_hazard(x[inside])
        return out if out.ndim else float(out)

    # generic forms; the built-in families override them with closed forms
    def _logpdf(self, x):
        with np.errstate(divide="ignore"):
            return np.log(self._pdf(x))

    def _hazard(self, x):
        # where the parent's own ln Fbar has underflowed to -inf the ratio is unknown: nan
        ls = np.asarray(self._log_sf(x), dtype=float)
        return np.where(np.isfinite(ls), np.exp(self._logpdf(x) - ls), np.nan)

    def _reverse_hazard(self, x):
        lc = np.asarray(self._log_cdf(x), dtype=float)
        return np.where(np.isfinite(lc), np.exp(self._logpdf(x) - lc), np.nan)

    def cumhaz_inv(self, y):
        """Inverse of Lambda: the x with -ln Fbar(x) = y (y >= 0)."""
        y = np.asarray(y, dtype=float)
        return self._cumhaz_inv(y)

    def neglogcdf_inv(self, y):
        """Inverse of -ln F: the x with -ln F(x) = y (y >= 0); used for lower records."""
        y = np.asarray(y, dtype=float)
        return self._neglogcdf_inv(y)

    def support(self):
        return (self.lower, self.upper)

    def rvs(self, size, rng=None):
        """Draws X = Lambda^{-1}(E), E ~ Exp(1)."""
        rng = np.random.default_rng(rng)
        return self.cumhaz_inv(rng.exponential(size=size))

    # ---------------------------------------------------------------- gamma scale
    def s_of_t(self, t, k, backend="float", dps=30):
        """s = -k ln Fbar(t), the gamma-scale point of Proposition A.  As in the float backend,
        s = 0 for t at or below the lower end of the support and s = inf at or above its upper
        end (panel review A'-S4)."""
        if backend == "mp":
            self._need_mp()
            with mp.workdps(max(dps, mp.mp.dps) + 10):
                tm = mp.mpf(t)
                if tm <= self.lower:
                    return mp.mpf(0)
                if tm >= self.upper:
                    return mp.inf
                return +(-mp.mpf(k) * self.mp_log_sf(tm))
        if backend != "float":
            raise ValueError(f"backend must be 'float' or 'mp', got {backend!r}")
        return float(k) * self.cumhaz(t)

    def u_of_t(self, t, k, backend="float", dps=30):
        """u = -k ln F(t), the gamma-scale point for lower records (inf at or below the lower end
        of the support, 0 at or above its upper end)."""
        if backend == "mp":
            self._need_mp()
            with mp.workdps(max(dps, mp.mp.dps) + 10):
                tm = mp.mpf(t)
                if tm <= self.lower:
                    return mp.inf
                if tm >= self.upper:
                    return mp.mpf(0)
                return +(-mp.mpf(k) * self.mp_log_cdf(tm))
        if backend != "float":
            raise ValueError(f"backend must be 'float' or 'mp', got {backend!r}")
        return -float(k) * self.log_cdf(t)

    # ---------------------------------------------------------------- mp
    def _need_mp(self):
        if not self.mp_capable:
            raise ValueError(f"{self.name}: no arbitrary-precision implementation; use backend='float'")

    def mp_sf(self, x):
        return mp.e ** self.mp_log_sf(x)

    def mp_cdf(self, x):
        return mp.e ** self.mp_log_cdf(x)

    def mp_log_sf(self, x):  # pragma: no cover - abstract
        raise NotImplementedError

    def mp_log_cdf(self, x):  # pragma: no cover - abstract
        raise NotImplementedError

    def mp_pdf(self, x):  # pragma: no cover - abstract
        raise NotImplementedError

    def __repr__(self):
        return self.name


class Exponential(Parent):
    """Exponential(rate): Fbar(x) = exp(-rate x), x >= 0."""

    density_shape = "decreasing"

    def __init__(self, rate=1.0):
        self.rate = _pos("rate", rate)
        self.name = f"exponential(a={rate:g})"

    def _log_sf(self, x):
        return -self.rate * x

    def _log_cdf(self, x):
        return _log_cdf_from_log_sf(-self.rate * x)

    def _pdf(self, x):
        return self.rate * np.exp(-self.rate * x)

    def _cumhaz_inv(self, y):
        return y / self.rate

    def _neglogcdf_inv(self, y):
        return -np.log1p(-np.exp(-y)) / self.rate

    def _hazard(self, x):
        return np.full_like(np.asarray(x, dtype=float), self.rate)

    def _reverse_hazard(self, x):
        return self.rate / np.expm1(self.rate * x)

    def mp_log_sf(self, x):
        return -self.rate * mp.mpf(x)

    def mp_log_cdf(self, x):
        return _mp_log_cdf_from_log_sf(-self.rate * mp.mpf(x))

    def mp_pdf(self, x):
        return self.rate * mp.e ** (-self.rate * mp.mpf(x))


class Weibull(Parent):
    """Weibull(c, scale=1): Fbar(x) = exp(-(x/scale)^c), x >= 0.  The review's weibull(c)
    is Weibull(c) with scale 1."""

    def __init__(self, c, scale=1.0):
        self.c = _pos("c", c)
        self.scale = _pos("scale", scale)
        self.name = f"weibull(c={c:g})" if self.scale == 1 else f"weibull(c={c:g},scale={scale:g})"
        self.density_shape = "decreasing" if self.c <= 1 else "neither"

    def _lam(self, x):
        return (x / self.scale) ** self.c

    def _log_sf(self, x):
        return -self._lam(x)

    def _log_cdf(self, x):
        return _log_cdf_from_log_sf(-self._lam(x))

    def _pdf(self, x):
        return self.c / self.scale * (x / self.scale) ** (self.c - 1) * np.exp(-self._lam(x))

    def _cumhaz_inv(self, y):
        return self.scale * y ** (1.0 / self.c)

    def _neglogcdf_inv(self, y):
        return self.scale * (-np.log1p(-np.exp(-y))) ** (1.0 / self.c)

    def _hazard(self, x):
        return self.c / self.scale * (x / self.scale) ** (self.c - 1)

    def _reverse_hazard(self, x):
        # f/F = (f/Fbar) Fbar/F = hazard / (e^Lambda - 1)
        return self._hazard(x) / np.expm1(self._lam(x))

    def mp_log_sf(self, x):
        return -(mp.mpf(x) / self.scale) ** self.c

    def mp_log_cdf(self, x):
        return _mp_log_cdf_from_log_sf(-(mp.mpf(x) / self.scale) ** self.c)

    def mp_pdf(self, x):
        x = mp.mpf(x)
        return self.c / self.scale * (x / self.scale) ** (self.c - 1) * mp.e ** (-(x / self.scale) ** self.c)


class FiniteRange(Parent):
    """Finite range(a, b): Fbar(x) = (1 - x/b)^a on [0, b)."""

    def __init__(self, a, b):
        self.a = _pos("a", a)
        self.b = _pos("b", b)
        self.upper = self.b
        self.name = f"finite-range(a={a:g},b={b:g})"
        self.density_shape = "decreasing" if self.a > 1 else ("constant" if self.a == 1 else "increasing")

    def _log_sf(self, x):
        return self.a * np.log1p(-x / self.b)

    def _log_cdf(self, x):
        return _log_cdf_from_log_sf(self.a * np.log1p(-x / self.b))

    def _pdf(self, x):
        return self.a / self.b * (1.0 - x / self.b) ** (self.a - 1.0)

    def _cumhaz_inv(self, y):
        return -self.b * np.expm1(-y / self.a)

    def _neglogcdf_inv(self, y):
        # F(x) = e^{-y}  <=>  (1 - x/b)^a = 1 - e^{-y}
        return -self.b * np.expm1(np.log1p(-np.exp(-y)) / self.a)

    def _hazard(self, x):
        return self.a / (self.b - x)

    def _reverse_hazard(self, x):
        return self._hazard(x) / np.expm1(-self.a * np.log1p(-x / self.b))

    def mp_log_sf(self, x):
        return self.a * mp.log1p(-mp.mpf(x) / self.b)

    def mp_log_cdf(self, x):
        return _mp_log_cdf_from_log_sf(self.a * mp.log1p(-mp.mpf(x) / self.b))

    def mp_pdf(self, x):
        return mp.mpf(self.a) / self.b * (1 - mp.mpf(x) / self.b) ** (self.a - 1)


class Uniform(FiniteRange):
    """Uniform(b) on [0, b): FiniteRange(1, b)."""

    def __init__(self, b=1.0):
        super().__init__(1.0, b)
        self.name = f"uniform(b={b:g})"


class PowerFunction(Parent):
    """Power function(c, b=1): F(x) = (x/b)^c on [0, b), density c x^(c-1)/b^c."""

    def __init__(self, c, b=1.0):
        self.c = _pos("c", c)
        self.b = _pos("b", b)
        self.upper = self.b
        self.name = "f(x)=2x on (0,1]" if (self.c == 2 and self.b == 1) else f"power(c={c:g},b={b:g})"
        self.density_shape = "increasing" if self.c > 1 else ("constant" if self.c == 1 else "decreasing")

    def _log_sf(self, x):
        return np.log1p(-(x / self.b) ** self.c)

    def _log_cdf(self, x):
        return self.c * np.log(x / self.b)

    def _pdf(self, x):
        return self.c * x ** (self.c - 1.0) / self.b ** self.c

    def _cumhaz_inv(self, y):
        return self.b * (-np.expm1(-y)) ** (1.0 / self.c)

    def _neglogcdf_inv(self, y):
        return self.b * np.exp(-y / self.c)

    def _hazard(self, x):
        # c x^(c-1) / (b^c - x^c), with b^c - x^c = -b^c expm1(c ln(x/b)) (no cancellation near b)
        return self.c * x ** (self.c - 1.0) / (-(self.b ** self.c) * np.expm1(self.c * np.log(x / self.b)))

    def _reverse_hazard(self, x):
        return self.c / x

    def mp_log_sf(self, x):
        return mp.log1p(-(mp.mpf(x) / self.b) ** self.c)

    def mp_log_cdf(self, x):
        return self.c * mp.log(mp.mpf(x) / self.b)

    def mp_pdf(self, x):
        x = mp.mpf(x)
        return self.c * x ** (self.c - 1) / mp.mpf(self.b) ** self.c


def power2x():
    """The paper's parent f(x) = 2x on (0, 1] (Example 5.2): PowerFunction(2, 1)."""
    return PowerFunction(2.0, 1.0)


class FromScipy(Parent):
    """Adapter for a frozen scipy.stats continuous distribution (double precision only)."""

    mp_capable = False

    def __init__(self, frozen, density_shape="neither", name=None):
        self.frozen = frozen
        lo, hi = frozen.support()
        self.lower, self.upper = float(lo), float(hi)
        self.density_shape = density_shape
        self.name = name or f"scipy:{frozen.dist.name}"

    def _log_sf(self, x):
        return self.frozen.logsf(x)

    def _log_cdf(self, x):
        return self.frozen.logcdf(x)

    def _pdf(self, x):
        return self.frozen.pdf(x)

    def _logpdf(self, x):
        return self.frozen.logpdf(x)

    def _cumhaz_inv(self, y):
        return self.frozen.isf(np.exp(-y))

    def _neglogcdf_inv(self, y):
        return self.frozen.ppf(np.exp(-y))


#: the parents used in the referee review (verification script order)
PAPER_PARENTS = (
    Exponential(1.5),
    FiniteRange(2, 3),
    FiniteRange(1, 2),
    power2x(),
    Weibull(2),
)
