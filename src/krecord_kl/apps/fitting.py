"""Models fitted to data: full samples, spliced GPD tails, r-largest GEV, record likelihoods.

Every fitted model carries a library parent, which every transform uses, and a sample/refit
pair, which every bootstrap uses (model.refit(model.sample(rng))).
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field
from typing import Any, Callable

import numpy as np
from scipy import optimize, special, stats

from ..parents import Exponential, FromScipy, Parent, Weibull
from .sequences import RecordSequence, extract_k_records, simulate_record_values, simulate_sequences

FAMILIES = ("exponential", "weibull", "lognormal", "gamma", "gev", "gumbel", "genpareto")
_POSITIVE = {"rate", "c", "scale", "sigma", "a"}


@dataclass(eq=False)
class FittedModel:
    family: str
    params: dict
    parent: Parent
    loglik: float
    n: int
    method: str                        # "mle" | "mle-records" | "mle-rlargest" | "spliced-gpd"
    converged: bool
    cov: np.ndarray | None
    se: dict | None
    refit: Callable[[Any], "FittedModel"]
    sample: Callable[[np.random.Generator], Any]
    notes: tuple = ()


@dataclass(eq=False)
class BootstrapFits:
    model: FittedModel
    replicates: list
    n_requested: int
    n_failed: int

    @property
    def failure_fraction(self):
        return self.n_failed / self.n_requested if self.n_requested else 0.0

    @property
    def unreliable(self):
        return self.failure_fraction > 0.05


@dataclass(frozen=True, eq=False)
class StepSurvival:
    """Right-continuous step survival function on the original scale, sf(x) = P(X > x)."""
    x: np.ndarray
    sf: np.ndarray
    ci_low: np.ndarray
    ci_high: np.ndarray
    level: float

    def at(self, t):
        i = int(np.searchsorted(self.x, t, side="right")) - 1
        if i < 0:
            return 1.0, 1.0, 1.0
        return float(self.sf[i]), float(self.ci_low[i]), float(self.ci_high[i])


# ------------------------------------------------------------------ numerical derivatives
_PENALTY = -1e9   # log-likelihood values at or below this are the optimisers' finite out-of-range penalties


def _inside(v):
    return bool(np.isfinite(v) and v > _PENALTY)


def _steps(f, theta, f0=None, rel=1e-4, floor=1e-2):
    """Finite-difference step for each parameter, scaled to the curvature of f along it.

    A trial step rel * max(|theta_i|, floor) is grown while the second difference is rounding noise and
    shrunk while it leaves the parameter space; the step is then set so that the second difference is
    about max(1e-6, 1e-9 |f|), i.e. h_i is a fixed small fraction of 1 / sqrt(-f_ii), the parameter's
    standard-error scale. A rescaling theta_i -> a theta_i rescales h_i by a, so the derivatives in
    standard-error units, and the Newton decrement built from them, do not depend on the units of the
    data or on how close a raw parameter is to 0."""
    theta = np.asarray(theta, dtype=float)
    if f0 is None:
        f0 = f(theta)
    noise = 1e-9 * max(abs(f0), 1.0)
    d2_target = max(1e-6, noise)
    hs = np.empty(theta.size)
    for i in range(theta.size):
        h = rel * max(abs(theta[i]), floor)
        e = np.zeros_like(theta)
        d2 = np.nan
        for _ in range(60):
            e[i] = h
            fp_, fm_ = f(theta + e), f(theta - e)
            if not (_inside(fp_) and _inside(fm_)):
                h /= 10.0                      # left the parameter space or the support
                continue
            d2 = fp_ - 2.0 * f0 + fm_
            if abs(d2) < noise and h < 1e12 * max(abs(theta[i]), 1.0):
                h *= 10.0                      # second difference is rounding noise
                continue
            break
        if np.isfinite(d2) and d2 < 0:
            h = h * math.sqrt(d2_target / -d2)
            for _ in range(20):                # the rescaled step must stay inside the parameter space
                e[i] = h
                if _inside(f(theta + e)) and _inside(f(theta - e)):
                    break
                h /= 10.0
        hs[i] = h
    return hs


def _grad(f, theta, hs):
    theta = np.asarray(theta, dtype=float)
    g = np.zeros_like(theta)
    for i in range(theta.size):
        e = np.zeros_like(theta)
        e[i] = hs[i]
        g[i] = (f(theta + e) - f(theta - e)) / (2 * hs[i])
    return g


def _hessian(f, theta, hs=None):
    theta = np.asarray(theta, dtype=float)
    if hs is None:
        hs = _steps(f, theta)
    p = theta.size
    H = np.zeros((p, p))
    for i in range(p):
        for j in range(i, p):
            ei = np.zeros(p)
            ej = np.zeros(p)
            ei[i] = hs[i]
            ej[j] = hs[j]
            v = (f(theta + ei + ej) - f(theta + ei - ej) - f(theta - ei + ej) + f(theta - ei - ej)) / (4 * hs[i] * hs[j])
            H[i, j] = H[j, i] = v
    return H


def _newton_step(f, theta):
    """Gradient, Newton step and Newton decrement g'(-H)^{-1} g of the log-likelihood f at theta;
    None where the derivatives are not finite or -H is not positive definite."""
    with np.errstate(all="ignore"):
        hs = _steps(f, theta)
        g = _grad(f, theta, hs)
        H = _hessian(f, theta, hs)
    if not (np.all(np.isfinite(g)) and np.all(np.isfinite(H))):
        return None
    try:
        np.linalg.cholesky(-H)
    except np.linalg.LinAlgError:
        return None
    step = np.linalg.solve(-H, g)
    return step, float(g @ step)


def _newton_finish(f, theta, ll, max_iter=8):
    """Safeguarded Newton iterations on the log-likelihood f from theta (each accepted step
    increases f); returns (theta, ll). Leaves theta unchanged where -H is not positive definite."""
    theta = np.asarray(theta, dtype=float).copy()
    for _ in range(max_iter):
        ns = _newton_step(f, theta)
        if ns is None or ns[1] < 1e-12:
            break
        step, t = ns[0], 1.0
        while t > 1e-6:
            cand = theta + t * step
            lc = f(cand)
            if np.isfinite(lc) and lc >= ll:
                theta, ll = cand, float(lc)
                break
            t /= 2
        else:
            break
    return theta, ll


def _converged(f, theta, ll, tol=1e-6):
    """Scale-free convergence test: at theta, -H is positive definite and the Newton decrement
    g'(-H)^{-1} g (twice the log-likelihood gain of a full Newton step) is below tol. The decrement is
    invariant under affine reparametrisation, and the finite-difference steps scale with each parameter's
    standard error (_steps), so the test does not depend on the units of the data."""
    if not np.isfinite(ll):
        return False
    ns = _newton_step(f, theta)
    return bool(ns is not None and ns[1] < tol)


def _cov_se(f, theta, names):
    with np.errstate(all="ignore"):
        H = _hessian(f, theta)
    if not np.all(np.isfinite(H)):
        return None, None
    try:
        np.linalg.cholesky(-H)
    except np.linalg.LinAlgError:
        return None, None
    cov = np.linalg.inv(-H)
    return cov, {n: float(math.sqrt(cov[i, i])) for i, n in enumerate(names)}


# ------------------------------------------------------------------ full-sample fits
def _weibull_profile(x):
    """Weibull MLE with location 0 by brentq on the profile score for the shape."""
    lx = np.log(x)
    ml = lx.mean()
    lmax = lx.max()

    def score(c):
        w = np.exp(c * (lx - lmax))
        return float((w * lx).sum() / w.sum() - 1.0 / c - ml)

    lo, hi = 0.02, 50.0
    while score(lo) > 0 and lo > 1e-4:
        lo = max(lo / 2, 1e-4)
    while score(hi) < 0 and hi < 1e3:
        hi = min(hi * 2, 1e3)
    c = optimize.brentq(score, lo, hi, xtol=1e-12, rtol=1e-14, maxiter=500)
    scale = float(np.exp(lmax + np.log(np.mean(np.exp(c * (lx - lmax)))) / c))
    return float(c), scale


def _scipy_family(family):
    return {"lognormal": stats.lognorm, "gamma": stats.gamma, "gev": stats.genextreme,
            "gumbel": stats.gumbel_r, "genpareto": stats.genpareto, "weibull": stats.weibull_min,
            "exponential": stats.expon}[family]


def _frozen(family, p):
    if family == "exponential":
        return stats.expon(loc=p.get("loc", 0.0), scale=1.0 / p["rate"])
    if family == "weibull":
        return stats.weibull_min(p["c"], loc=p.get("loc", 0.0), scale=p["scale"])
    if family == "lognormal":
        return stats.lognorm(p["sigma"], loc=p.get("loc", 0.0), scale=math.exp(p["mu"]))
    if family == "gamma":
        return stats.gamma(p["a"], loc=p.get("loc", 0.0), scale=p["scale"])
    if family == "gev":
        return stats.genextreme(-p["xi"], loc=p["loc"], scale=p["sigma"])
    if family == "gumbel":
        return stats.gumbel_r(loc=p["loc"], scale=p["sigma"])
    if family == "genpareto":
        return stats.genpareto(p["xi"], loc=p.get("loc", 0.0), scale=p["sigma"])
    raise ValueError(f"unknown family {family!r}")


def parent_from_params(family, params):
    """The library parent of a family with the given parameters (mp-capable for exponential and
    Weibull with location 0)."""
    loc = params.get("loc", 0.0)
    if family == "exponential" and loc == 0.0:
        return Exponential(params["rate"])
    if family == "weibull" and loc == 0.0:
        return Weibull(params["c"], params["scale"])
    return FromScipy(_frozen(family, params), name=family)


def _names(family, free_loc):
    base = {"exponential": ["rate"], "weibull": ["c", "scale"], "lognormal": ["mu", "sigma"],
            "gamma": ["a", "scale"], "gev": ["xi", "loc", "sigma"], "gumbel": ["loc", "sigma"],
            "genpareto": ["xi", "sigma"]}[family]
    if free_loc and family in ("exponential", "weibull", "lognormal", "gamma", "genpareto"):
        base = base + ["loc"]
    return base


_LN2PI = math.log(2 * math.pi)


def _logpdf_sum(family, p, x):
    """Vectorised log-likelihood of a full sample; -inf outside the parameter space or support."""
    loc = p.get("loc", 0.0)
    if family == "exponential":
        z = x - loc
        if p["rate"] <= 0 or np.any(z < 0):
            return -np.inf
        return x.size * math.log(p["rate"]) - p["rate"] * float(np.sum(z))
    if family == "weibull":
        c, lam = p["c"], p["scale"]
        z = x - loc
        if c <= 0 or lam <= 0 or np.any(z <= 0):
            return -np.inf
        lz = np.log(z)
        return float(x.size * (math.log(c) - c * math.log(lam)) + (c - 1) * np.sum(lz) - np.sum(np.exp(c * (lz - math.log(lam)))))
    if family == "lognormal":
        s, mu = p["sigma"], p["mu"]
        z = x - loc
        if s <= 0 or np.any(z <= 0):
            return -np.inf
        lz = np.log(z)
        return float(-np.sum(lz) - x.size * (math.log(s) + 0.5 * _LN2PI) - np.sum((lz - mu) ** 2) / (2 * s * s))
    if family in ("gev", "gumbel"):
        xi = 0.0 if family == "gumbel" else p["xi"]
        sg = p["sigma"]
        if sg <= 0:
            return -np.inf
        w = (x - loc) / sg
        # log1p keeps ln(1 + xi w) / xi accurate for small xi, so the Gumbel limit is needed only at
        # |xi| < 1e-12, where it differs from the GEV value by O(xi)
        if abs(xi) < 1e-12:
            return float(-(x.size * math.log(sg) + np.sum(w) + np.sum(np.exp(-w))))
        xw = xi * w
        if np.any(xw <= -1):
            return -np.inf
        la = np.log1p(xw)
        return float(-(x.size * math.log(sg) + (1 / xi + 1) * np.sum(la) + np.sum(np.exp(-la / xi))))
    if family == "genpareto":
        xi, sg = p["xi"], p["sigma"]
        z = x - loc
        if sg <= 0 or np.any(z < 0):
            return -np.inf
        if abs(xi) < 1e-12:
            return float(-x.size * math.log(sg) - np.sum(z) / sg)
        xz = xi * z / sg
        if np.any(xz <= -1):
            return -np.inf
        return float(-x.size * math.log(sg) - (1 / xi + 1) * np.sum(np.log1p(xz)))
    with np.errstate(all="ignore"):
        return float(np.sum(_frozen(family, p).logpdf(x)))


def _loglik_factory(family, x, fixed):
    names = _names(family, "loc" not in fixed and family not in ("gev", "gumbel"))

    def f(theta):
        p = dict(fixed)
        p.update(dict(zip(names, theta)))
        for n in names:
            if n in _POSITIVE and p[n] <= 0:
                return -np.inf
        with np.errstate(all="ignore"):
            v = _logpdf_sum(family, p, x)
        return v if np.isfinite(v) else -np.inf
    return names, f


def _gev_nll_grad(th, x):
    """Negative log-likelihood of the GEV in (mu, ln sigma, xi) and its gradient."""
    mu, ls, xi = th
    if not ls < 700.0:                     # exp would overflow: out of range like an infeasible point (N30)
        return 1e10, np.zeros(3)
    sg = math.exp(ls)
    n = x.size
    w = (x - mu) / sg
    if abs(xi) < 1e-6:
        e = np.exp(-w)
        f = n * ls + np.sum(w) + np.sum(e)
        # d/dxi of the negative log-likelihood at xi = 0: sum(w + w^2 (e^{-w} - 1) / 2)
        g = np.array([(-n + np.sum(e)) / sg, n - np.sum(w) + np.sum(w * e), np.sum(w * w * (e - 1)) / 2 + np.sum(w)])
        return float(f), g
    a = 1 + xi * w
    if np.any(xi * w <= -1):
        return 1e10, np.zeros(3)
    la = np.log1p(xi * w)
    tt = np.exp(-la / xi)
    f = n * ls + (1 / xi + 1) * np.sum(la) + np.sum(tt)
    ia = 1 / a
    g_mu = (-(1 + xi) * np.sum(ia) + np.sum(tt * ia)) / sg
    g_ls = n - (1 + xi) * np.sum(w * ia) + np.sum(tt * w * ia)
    g_xi = -np.sum(la) / xi ** 2 + (1 / xi + 1) * np.sum(w * ia) + np.sum(tt * (la / xi ** 2 - w * ia / xi))
    return float(f), np.array([g_mu, g_ls, g_xi])


def _lmoment_gev(x):
    """Probability-weighted-moment (L-moment) estimates of the GEV (Hosking 1985), as a start."""
    xs = np.sort(x)
    n = xs.size
    i = np.arange(1, n + 1)
    b0 = xs.mean()
    b1 = np.sum((i - 1) / (n - 1) * xs) / n
    b2 = np.sum((i - 1) * (i - 2) / ((n - 1) * (n - 2)) * xs) / n
    l1, l2, l3 = b0, 2 * b1 - b0, 6 * b2 - 6 * b1 + b0
    if l2 <= 0:
        return [float(b0), math.log(max(float(np.std(xs)), 1e-8)), 0.0]
    t3 = l3 / l2
    c = 2 / (3 + t3) - math.log(2) / math.log(3)
    kk = 7.8590 * c + 2.9554 * c * c
    if abs(kk) < 1e-6:
        sg = l2 / math.log(2)
        return [l1 - 0.5772156649 * sg, math.log(sg), 0.0]
    kk = min(max(kk, -0.95), 5.0)
    sg = l2 * kk / ((1 - 2 ** (-kk)) * special.gamma(1 + kk))
    return [l1 - sg * (1 - special.gamma(1 + kk)) / kk, math.log(sg), -kk]


def _fit_gev(x, start=None):
    th0 = np.asarray(start if start is not None else _lmoment_gev(x), dtype=float)
    f0, _ = _gev_nll_grad(th0, x)
    if f0 >= 1e10:                      # start outside the support: widen sigma
        th0[1] += math.log(10.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = optimize.minimize(_gev_nll_grad, th0, args=(x,), jac=True, method="L-BFGS-B",
                              options={"gtol": 1e-9, "ftol": 1e-14, "maxiter": 2000})
        best = r
        if not r.success or r.fun >= 1e10:
            r2 = optimize.minimize(lambda th: _gev_nll_grad(th, x)[0], th0, method="Nelder-Mead",
                                   options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 8000})
            if r2.fun < best.fun:
                best = r2
    mu, ls, xi = best.x
    return {"xi": float(xi), "loc": float(mu), "sigma": float(math.exp(ls))}


def _fit_gumbel(x):
    """Gumbel MLE: sigma from the one-dimensional score, then the location in closed form."""
    xm = float(np.mean(x))
    xc = x - xm

    mn = float(np.min(xc))

    def score(sg):
        e = np.exp(-(xc - mn) / sg)          # the weights exp(-x/sigma) peak at the smallest value
        return float(np.mean(xc) - np.sum(xc * e) / np.sum(e) - sg)
    sd = float(np.std(x)) or 1.0
    lo, hi = sd * 1e-3, sd * 10
    while score(lo) < 0 and lo > 1e-12:
        lo /= 10
    while score(hi) > 0 and hi < 1e12:
        hi *= 10
    sg = optimize.brentq(score, lo, hi, xtol=1e-14, rtol=1e-15, maxiter=500)
    loc = xm + mn - sg * math.log(np.mean(np.exp(-(xc - mn) / sg)))
    return {"loc": float(loc), "sigma": float(sg)}


def fit_parent(x, family, floc="auto"):
    """Maximum-likelihood fit of one family to a full sample.

    floc="auto": location fixed at 0 for exponential, weibull, lognormal, gamma (raises if
    min(x) <= 0) and genpareto; free for gev and gumbel. A float fixes the location; None
    leaves it free."""
    if family not in FAMILIES:
        raise ValueError(f"family must be one of {FAMILIES}, got {family!r}")
    x = np.asarray(x, dtype=float).ravel()
    if x.size < 2 or not np.all(np.isfinite(x)):
        raise ValueError("x must hold at least 2 finite values")
    if floc == "auto":
        floc = None if family in ("gev", "gumbel") else 0.0
    if floc is not None and family in ("gev", "gumbel"):
        raise ValueError("gev and gumbel fits have a free location")
    if floc is not None and family in ("exponential", "weibull", "lognormal", "gamma") and x.min() <= floc:
        raise ValueError(f"{family} with location {floc} needs all values above it")
    if floc is not None and family == "genpareto" and x.min() < floc:
        raise ValueError("genpareto excesses must be at or above the location")
    fixed = {} if floc is None else {"loc": float(floc)}
    notes = []
    if family == "exponential" and floc is not None:
        p = {"rate": 1.0 / float(np.mean(x - floc)), **fixed}
    elif family == "weibull" and floc is not None:
        c, scale = _weibull_profile(x - floc)
        p = {"c": c, "scale": scale, **fixed}
    elif family == "lognormal" and floc is not None:
        lx = np.log(x - floc)
        p = {"mu": float(lx.mean()), "sigma": float(lx.std()), **fixed}
    elif family == "gev":
        p = _fit_gev(x)
    elif family == "gumbel":
        p = _fit_gumbel(x)
    else:
        dist = _scipy_family(family)
        kw = {} if floc is None else {"floc": floc}
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            est = dist.fit(x, **kw)
        if family == "gev":
            p = {"xi": -float(est[0]), "loc": float(est[1]), "sigma": float(est[2])}
        elif family == "gumbel":
            p = {"loc": float(est[0]), "sigma": float(est[1])}
        elif family == "gamma":
            p = {"a": float(est[0]), "scale": float(est[2]), "loc": float(est[1])}
        elif family == "genpareto":
            p = {"xi": float(est[0]), "sigma": float(est[2]), "loc": float(est[1])}
        elif family == "weibull":
            p = {"c": float(est[0]), "scale": float(est[2]), "loc": float(est[1])}
        elif family == "lognormal":
            p = {"sigma": float(est[0]), "mu": float(math.log(est[2])), "loc": float(est[1])}
        else:
            p = {"rate": 1.0 / float(est[1]), "loc": float(est[0])}
        if floc is not None:
            p["loc"] = float(floc)
    names, f = _loglik_factory(family, x, fixed)
    theta = np.array([p[n] for n in names])
    ll = f(theta)
    theta, ll = _newton_finish(f, theta, ll)
    p.update(dict(zip(names, map(float, theta))))
    conv = _converged(f, theta, ll)
    if family == "gev" and not conv:
        # second start from the Gumbel fit, only after a failed first fit. It starts at xi = +0.05 and
        # -0.05, not at 0: the objective is flat in xi inside its Gumbel branch, so a start at xi = 0
        # did not move (review finding M11)
        g = _fit_gumbel(x)
        for xi0 in (0.05, -0.05):
            try:                            # a start that fails numerically is skipped (review finding N30)
                p2 = _fit_gev(x, start=[g["loc"], math.log(g["sigma"]), xi0])
                th2 = np.array([p2[n] for n in names])
                ll2 = f(th2)
                th2, ll2 = _newton_finish(f, th2, ll2) if np.isfinite(ll2) else (th2, ll2)
            except (ArithmeticError, ValueError, np.linalg.LinAlgError):
                notes.append(f"gev: the second start at xi = {xi0:+.2f} failed numerically and was skipped")
                continue
            if np.isfinite(ll2) and ll2 > ll:
                theta, ll = th2, ll2
                p.update(dict(zip(names, map(float, theta))))
        conv = _converged(f, theta, ll)
        notes.append("gev: second start from the Gumbel fit (xi = +0.05 and -0.05) was run")
    cov, se = _cov_se(f, theta, names)
    p = {k_: float(v) for k_, v in p.items()}
    parent = parent_from_params(family, p)
    n = int(x.size)
    model = FittedModel(family=family, params=p, parent=parent, loglik=float(ll), n=n, method="mle",
                        converged=bool(conv), cov=cov, se=se,
                        refit=lambda data, _fam=family, _fl=floc: fit_parent(data, _fam, floc=_fl),
                        sample=lambda rng, _par=parent, _n=n: np.asarray(_par.rvs(_n, rng), dtype=float),
                        notes=tuple(notes))
    return model


# ------------------------------------------------------------------ spliced GPD tail
def period_labels(periods):
    """The set of periods of a claim stream: the full integer range for integer labels (so that
    periods without claims count), the distinct labels otherwise."""
    pr = np.asarray(periods)
    if pr.size == 0:
        return pr
    if np.issubdtype(pr.dtype, np.number) and np.all(np.asarray(pr, dtype=float) == np.round(np.asarray(pr, dtype=float))):
        lo, hi = int(np.min(pr)), int(np.max(pr))
        return np.arange(lo, hi + 1)
    return np.unique(pr)


class SplicedGPD(Parent):
    """Empirical below the threshold u (log-linear between knots), GPD above it."""

    name = "spliced-gpd"
    density_shape = "neither"
    mp_capable = False

    def __init__(self, x, threshold, xi, sigma):
        x = np.sort(np.asarray(x, dtype=float))
        N = x.size
        u = float(threshold)
        below = x[x < u]
        knots, counts = np.unique(below, return_counts=True)
        if knots.size < 2:
            raise ValueError("the spliced GPD needs at least 2 distinct observations below the threshold")
        C = np.cumsum(counts)
        S = 1.0 - (np.concatenate(([0], C[:-1])) + counts / 2.0) / N
        self.p_above = float(np.sum(x > u)) / N
        if self.p_above <= 0:
            raise ValueError("no observations above the threshold")
        logs = np.log(S)
        logs[0] = 0.0
        self.knots = knots
        self.log_sf_knots = logs
        self.threshold = u
        self.xi = float(xi)
        self.sigma = float(sigma)
        self.lower = float(knots[0])
        self.upper = math.inf if self.xi >= 0 else u - self.sigma / self.xi
        # the piecewise-linear part of -ln Fbar, knots plus the threshold
        self._xs = np.append(knots, u)
        self._ys = np.append(-logs, -math.log(self.p_above))
        if np.any(np.diff(self._ys) <= 0):
            raise ValueError("internal: -ln Fbar is not strictly increasing on the knots")

    # -ln Fbar
    def _cum(self, x):
        x = np.asarray(x, dtype=float)
        out = np.empty_like(x)
        lo = x <= self.threshold
        out[lo] = np.interp(x[lo], self._xs, self._ys)
        z = x[~lo] - self.threshold
        y_u = self._ys[-1]
        if abs(self.xi) < 1e-6:
            out[~lo] = y_u + z / self.sigma
        else:
            arg = self.xi * z / self.sigma
            with np.errstate(all="ignore"):
                tail = y_u + np.log1p(arg) / self.xi
            # beyond the finite end point u - sigma/xi (xi < 0) the survival function is 0
            out[~lo] = np.where(arg <= -1.0, np.inf, tail)
        return out

    def _slope(self, x):
        x = np.asarray(x, dtype=float)
        out = np.empty_like(x)
        lo = x <= self.threshold
        seg = np.clip(np.searchsorted(self._xs, x[lo], side="right") - 1, 0, self._xs.size - 2)
        out[lo] = (self._ys[seg + 1] - self._ys[seg]) / (self._xs[seg + 1] - self._xs[seg])
        z = x[~lo] - self.threshold
        out[~lo] = 1.0 / (self.sigma + self.xi * z)
        return out

    def _log_sf(self, x):
        return -self._cum(x)

    def _log_cdf(self, x):
        return np.log1p(-np.exp(-self._cum(x)))

    def _pdf(self, x):
        return np.exp(-self._cum(x)) * self._slope(x)

    def _cumhaz_inv(self, y):
        y = np.asarray(y, dtype=float)
        out = np.empty_like(y)
        y_u = self._ys[-1]
        lo = y <= y_u
        out[lo] = np.interp(y[lo], self._ys, self._xs)
        d = y[~lo] - y_u
        if abs(self.xi) < 1e-6:
            out[~lo] = self.threshold + self.sigma * d
        else:
            out[~lo] = self.threshold + self.sigma * np.expm1(self.xi * d) / self.xi
        return out

    def _neglogcdf_inv(self, w):
        w = np.asarray(w, dtype=float)
        with np.errstate(divide="ignore"):
            y = -np.log(-np.expm1(-w))
        return self._cumhaz_inv(y)


def _gpd_fit(z):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        c, _, scale = stats.genpareto.fit(z, floc=0)
    return float(c), float(scale)


def fit_gpd_tail(x, threshold, periods=None):
    """Spliced parent: empirical below the threshold, GPD fitted to the excesses above it.

    With periods (one label per claim), params["nu"] is the number of claims per period."""
    x = np.asarray(x, dtype=float).ravel()
    if not np.all(np.isfinite(x)):
        raise ValueError("x must be finite")
    u = float(threshold)
    z = x[x > u] - u
    if z.size < 5:
        raise ValueError("fewer than 5 values above the threshold")
    xi, sigma = _gpd_fit(z)
    parent = SplicedGPD(x, u, xi, sigma)

    def ll(theta):
        xi_, sg = theta
        if sg <= 0:
            return -np.inf
        with np.errstate(all="ignore"):
            v = float(np.sum(stats.genpareto.logpdf(z, xi_, loc=0, scale=sg)))
        return v if np.isfinite(v) else -np.inf

    theta = np.array([xi, sigma])
    lval = ll(theta)
    theta, lval = _newton_finish(ll, theta, lval)
    if float(theta[0]) != xi or float(theta[1]) != sigma:
        xi, sigma = float(theta[0]), float(theta[1])
        parent = SplicedGPD(x, u, xi, sigma)
    cov, se = _cov_se(ll, theta, ["xi", "sigma"])
    params = {"xi": xi, "sigma": sigma, "threshold": u, "p_above": parent.p_above}
    N = int(x.size)
    if periods is not None:
        pr = np.asarray(periods)
        if pr.shape[0] != N:
            raise ValueError("periods must have one label per claim")
        labels = period_labels(pr)
        params["nu"] = N / labels.size
        params["n_periods"] = float(labels.size)

        def sample(rng, _par=parent, _labels=labels, _nu=params["nu"]):
            counts = rng.poisson(_nu, size=_labels.size)
            sizes = np.asarray(_par.rvs(int(counts.sum()), rng), dtype=float)
            return sizes, np.repeat(_labels, counts)

        def refit(data, _u=u):
            s_, p_ = data
            return fit_gpd_tail(s_, _u, periods=p_)
    else:
        def sample(rng, _par=parent, _n=N):
            return np.asarray(_par.rvs(_n, rng), dtype=float)

        def refit(data, _u=u):
            return fit_gpd_tail(data, _u)
    return FittedModel(family="spliced-gpd", params=params, parent=parent, loglik=lval, n=N, method="spliced-gpd",
                       converged=_converged(ll, theta, lval), cov=cov, se=se, refit=refit, sample=sample)


# ------------------------------------------------------------------ r-largest GEV
def _rl_pack(tops):
    """(Y, J) array of the top values, NaN-padded, and the count per year."""
    J = max(z.size for z in tops)
    Z = np.full((len(tops), J), np.nan)
    for i, z in enumerate(tops):
        Z[i, :z.size] = z
    return Z, np.array([z.size for z in tops])


def _rl_loglik(theta, tops, yrs, ybar, trend, _packed=None):
    """r-largest GEV log-likelihood (vectorised over years)."""
    if trend:
        mu0, mu1, lsig, xi = theta
    else:
        mu0, lsig, xi = theta
        mu1 = 0.0
    Z, cnt = _packed if _packed is not None else _rl_pack(tops)
    sig = math.exp(lsig)
    mu = (mu0 + mu1 * (np.asarray(yrs, dtype=float) - ybar))[:, None]
    W = (Z - mu) / sig
    ok = np.isfinite(W)
    wlast = W[np.arange(W.shape[0]), cnt - 1]
    if abs(xi) < 1e-12:
        return float(-np.sum(np.exp(-wlast)) - cnt.sum() * lsig - np.sum(W[ok]))
    XW = xi * W
    if np.any(XW[ok] <= -1):
        return -1e10
    # log1p keeps ln(1 + xi w) / xi accurate for small xi (no switch to the Gumbel limit needed above 1e-12)
    return float(-np.sum(np.exp(-np.log1p(xi * wlast) / xi)) - cnt.sum() * lsig - (1.0 / xi + 1.0) * np.sum(np.log1p(XW[ok])))


def fit_rlargest_gev(top, J, *, trend=False, years=None):
    """r-largest likelihood of Smith (1986), J_y = min(J, values available in year y)."""
    J = int(J)
    if J < 1:
        raise ValueError("J must be at least 1")
    tops = []
    for z in top:
        z = np.asarray(z, dtype=float)
        z = np.sort(z[np.isfinite(z)])[::-1][:J]
        if z.size == 0:
            raise ValueError("every year needs at least one value")
        tops.append(z)
    Y = len(tops)
    yrs = np.arange(Y, dtype=float) if years is None else np.asarray(years, dtype=float)
    if yrs.size != Y:
        raise ValueError("years must have one entry per year")
    ybar = float(yrs.mean())
    maxima = np.array([z[0] for z in tops])
    packed = _rl_pack(tops)
    f = lambda th: -_rl_loglik(th, tops, yrs, ybar, trend, packed)
    gll = lambda t: _rl_loglik(t, tops, yrs, ybar, trend, packed)

    def run(p0):
        x0 = [p0["loc"], 0.0, math.log(p0["sigma"]), p0["xi"]] if trend else [p0["loc"], math.log(p0["sigma"]), p0["xi"]]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r1 = optimize.minimize(f, x0, method="Nelder-Mead", options={"xatol": 1e-8, "fatol": 1e-10, "maxiter": 20000})
            r2 = optimize.minimize(f, r1.x, method="L-BFGS-B", options={"gtol": 1e-8, "maxiter": 5000})
        t_ = r2.x if r2.fun <= r1.fun else r1.x
        t_, l_ = _newton_finish(gll, t_, -float(min(r1.fun, r2.fun)))
        return t_, l_, _converged(gll, t_, l_)   # Newton decrement; L-BFGS-B can stop at the optimum on line-search precision

    # start from the toolkit's GEV fit of the annual maxima (L-moment start); scipy's genextreme.fit, the
    # earlier start, returned a degenerate xi near -4 on some bootstrap samples, and the fit then stopped
    # at the edge of the support (review finding M28). scipy's start is kept as a fallback.
    th, ll, conv = run(_fit_gev(maxima))
    if not conv:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            c0, l0, s0 = stats.genextreme.fit(maxima)
        if s0 > 0 and np.isfinite([c0, l0, s0]).all():
            th2, ll2, conv2 = run({"loc": l0, "sigma": s0, "xi": -c0})
            if ll2 > ll:
                th, ll, conv = th2, ll2, conv2
    names = ["mu0", "mu1", "log_sigma", "xi"] if trend else ["mu0", "log_sigma", "xi"]
    cov, se = _cov_se(gll, th, names)
    p = dict(zip(names, map(float, th)))
    p["sigma"] = math.exp(p["log_sigma"])
    if not trend:
        p["mu1"] = 0.0
    p["ybar"] = ybar
    if se is not None:
        se["sigma"] = p["sigma"] * se["log_sigma"]
    y_ref = float(yrs[-1]) if trend else ybar
    mu_ref = p["mu0"] + p["mu1"] * (y_ref - ybar)
    parent = FromScipy(stats.genextreme(-p["xi"], loc=mu_ref, scale=p["sigma"]), name="gev")
    Jy = [z.size for z in tops]

    def sample(rng, _p=p, _yrs=yrs, _Jy=Jy):
        out = []
        for y, j in zip(_yrs, _Jy):
            mu = _p["mu0"] + _p["mu1"] * (y - _p["ybar"])
            G = np.cumsum(rng.exponential(size=j))
            if abs(_p["xi"]) < 1e-6:
                z = mu - _p["sigma"] * np.log(G)
            else:
                z = mu + _p["sigma"] * (G ** (-_p["xi"]) - 1.0) / _p["xi"]
            out.append(z)
        return out, _yrs.copy()

    def refit(data, _J=J, _trend=trend):
        tp, yy = data
        return fit_rlargest_gev(tp, _J, trend=_trend, years=yy)
    return FittedModel(family="gev", params=p, parent=parent, loglik=ll, n=Y, method="mle-rlargest", converged=conv,
                       cov=cov, se=se, refit=refit, sample=sample,
                       notes=(f"reference year {y_ref:g}",) if trend else ())


def rlargest_location(model, year):
    """Location of the annual-maximum GEV of a fitted r-largest model in a given year."""
    p = model.params
    return p["mu0"] + p["mu1"] * (float(year) - p["ybar"])


# ------------------------------------------------------------------ record likelihoods
_REC_FAMILIES = ("exponential", "weibull", "gumbel")


def _rec_frozen(family, th):
    """theta on the optimisation scale -> (params, frozen distribution)."""
    if family == "exponential":
        p = {"rate": math.exp(th[0])}
    elif family == "weibull":
        p = {"c": math.exp(th[0]), "scale": math.exp(th[1])}
    else:
        p = {"loc": float(th[0]), "sigma": math.exp(th[1])}
    return p, _frozen(family, p)


def _rec_logs(family, th, x):
    """(log f, log Fbar, log F) at x for the record families, in closed form."""
    if family == "exponential":
        a = math.exp(th[0])
        lsf = -a * x
        return math.log(a) + lsf, lsf, np.log(-np.expm1(lsf))
    if family == "weibull":
        c, lam = math.exp(th[0]), math.exp(th[1])
        lz = np.log(x) - math.log(lam)
        zc = np.exp(c * lz)
        return math.log(c) - math.log(lam) + (c - 1) * lz - zc, -zc, np.log(-np.expm1(-zc))
    loc, sg = th[0], math.exp(th[1])
    w = (x - loc) / sg
    e = np.exp(-w)
    lcdf = -e
    return -math.log(sg) - w - e, np.log(-np.expm1(-e)), lcdf


def _rec_loglik_fn(seqs, family, use_times):
    kind = seqs[0].kind
    k = seqs[0].k
    vals = [np.asarray(q.values, dtype=float) for q in seqs]
    allv = np.concatenate(vals)
    last = np.array([v[-1] for v in vals])
    nlast = len(vals)
    Ns = float(sum(v.size for v in vals))
    surv = np.concatenate([np.asarray(q.survivors, dtype=float) for q in seqs]) if use_times else None
    if family == "weibull" and np.any(allv <= 0):
        raise ValueError("Weibull record likelihood needs positive record values")
    both = np.concatenate([allv, last])

    def ll(th):
        with np.errstate(all="ignore"):
            try:
                lp, lsf, lcdf = _rec_logs(family, th, both)
            except (OverflowError, ValueError):     # exp or log of an extreme trial parameter
                return -1e300
            lp_a, lsf_a, lcdf_a = lp[:-nlast], lsf[:-nlast], lcdf[:-nlast]
            if use_times:
                lg = lcdf_a if kind == "upper" else lsf_a
                v = float(np.sum(lp_a) + np.sum(np.where(surv > 0, surv * lg, 0.0)))
            elif kind == "upper":
                v = float(Ns * math.log(k) + np.sum(lp_a - lsf_a) + k * np.sum(lsf[-nlast:]))
            else:
                v = float(Ns * math.log(k) + np.sum(lp_a - lcdf_a) + k * np.sum(lcdf[-nlast:]))
        return v if np.isfinite(v) else -1e300
    return ll


def _exp_rate_start(seqs, use_times):
    """Exponential rate: closed form for upper values-only records, else brentq on the score."""
    kind, k = seqs[0].kind, seqs[0].k
    if kind == "upper" and not use_times:
        return sum(len(q) for q in seqs) / (k * sum(float(q.values[-1]) for q in seqs))
    ll = _rec_loglik_fn(seqs, "exponential", use_times)
    la0 = -math.log(float(np.mean(np.concatenate([q.values for q in seqs]))))
    score = lambda la: (ll([la + 1e-6]) - ll([la - 1e-6])) / 2e-6
    lo, hi = la0 - 1.0, la0 + 1.0
    for _ in range(60):
        if score(lo) > 0 and score(hi) < 0:
            break
        lo, hi = lo - 1.0, hi + 1.0
    return math.exp(optimize.brentq(score, lo, hi, xtol=1e-12))


def fit_from_records(seqs, family, use_times=False):
    """Maximum likelihood from record sequences only.

    use_times=False: values-only likelihood; every sequence must stop at a record (("pass", t0)
    or ("records", N)). use_times=True (k = 1): the survivor-count likelihood, correct for every
    stopping rule including a fixed-length series (Samaniego and Whitaker 1986)."""
    if family not in _REC_FAMILIES:
        raise ValueError(f"family must be one of {_REC_FAMILIES}, got {family!r}")
    seqs = list(seqs)
    if not seqs:
        raise ValueError("no sequences")
    kinds = {q.kind for q in seqs}
    ks = {q.k for q in seqs}
    if len(kinds) != 1 or len(ks) != 1:
        raise ValueError("all sequences must have the same k and kind")
    if sum(len(q) for q in seqs) < 5:
        raise ValueError("fewer than 5 record values in total")
    if use_times:
        if seqs[0].k != 1:
            raise ValueError("the survivor-count likelihood is for k = 1")
        if any(q.survivors is None for q in seqs):
            raise ValueError("use_times=True needs record times and survivor counts")
    else:
        bad = [q.stopping for q in seqs if q.stopping[0] == "fixed"]
        if bad:
            raise ValueError("the values-only likelihood is misspecified for a fixed-length series "
                             "(stopping ('fixed', None)); use use_times=True")
    ll = _rec_loglik_fn(seqs, family, use_times)
    a = _exp_rate_start(seqs, use_times)
    v = np.concatenate([q.values for q in seqs])
    if family == "exponential":
        starts = [[math.log(a)]]
    elif family == "weibull":
        # several shape starts: a single start at c = 1 stops far from the optimum when the true
        # shape is large (review findings M2/N2); the scale start is the median record value
        lm = math.log(float(np.median(v))) if np.all(v > 0) else -math.log(a)
        starts = [[0.0, -math.log(a)]] + [[math.log(c0), lm] for c0 in (2.0, 5.0, 10.0)]
    else:
        sd = float(np.std(v)) or 1.0
        sig = sd * math.sqrt(6) / math.pi
        starts = [[float(np.mean(v)) - 0.5772156649 * sig, math.log(sig)]]
    if family == "exponential" and seqs[0].kind == "upper" and not use_times:
        th = np.array(starts[0])
    else:
        best = None
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for th0 in starts:
                # the likelihood maps failures to the finite sentinel -1e300, so test against the penalty
                # level rather than for finiteness (review finding N26)
                if not _inside(ll(th0)):
                    continue
                res = optimize.minimize(lambda t: -ll(t), th0, method="L-BFGS-B", options={"gtol": 1e-8, "maxiter": 5000})
                if _inside(-res.fun) and (best is None or res.fun < best.fun):
                    best = res
            if best is None:
                raise ValueError("the record likelihood is not finite at any start")
            nm = optimize.minimize(lambda t: -ll(t), best.x, method="Nelder-Mead",
                                   options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 4000})
        th = nm.x if nm.fun < best.fun else best.x
        th, _ = _newton_finish(ll, th, ll(th))
    lval = ll(th)
    p, fr = _rec_frozen(family, th)
    names = list(p)
    nat = lambda v: ll([math.log(v[0])]) if family == "exponential" else (
        ll([math.log(v[0]), math.log(v[1])]) if family == "weibull" else ll([v[0], math.log(v[1])]))
    if family == "weibull":
        vec = np.array([p["c"], p["scale"]])
    elif family == "gumbel":
        vec = np.array([p["loc"], p["sigma"]])
    else:
        vec = np.array([p["rate"]])
    conv = _converged(nat, vec, lval)
    cov, se = _cov_se(nat, vec, names)
    parent = parent_from_params(family, p)
    template = [(q.stopping, q.n_obs) for q in seqs]
    k, kind = seqs[0].k, seqs[0].kind

    def sample(rng, _par=parent, _tpl=template, _k=k, _kind=kind, _ut=use_times):
        out = []
        for (rule, nobs) in _tpl:
            if not _ut:
                if rule[0] == "records":
                    out += simulate_record_values(_par, _k, 1, n_records=rule[1], kind=_kind, rng=rng)
                else:
                    out += simulate_record_values(_par, _k, 1, until_passing=rule[1], kind=_kind, rng=rng)
            else:
                if rule[0] == "fixed":
                    out += simulate_sequences(_par, _k, 1, n_obs=nobs, kind=_kind, rng=rng)
                elif rule[0] == "pass":
                    out += simulate_sequences(_par, _k, 1, until_passing=rule[1], kind=_kind, rng=rng)
                else:
                    raise ValueError("sampling ('records', N) sequences with times is not supported")
        return out

    return FittedModel(family=family, params={k_: float(v) for k_, v in p.items()}, parent=parent, loglik=float(lval),
                       n=int(sum(len(q) for q in seqs)), method="mle-records", converged=bool(conv), cov=cov, se=se,
                       refit=lambda data, _f=family, _u=use_times: fit_from_records(data, _f, use_times=_u),
                       sample=sample, notes=(f"use_times={use_times}", f"kind={kind}", f"k={k}"))


# ------------------------------------------------------------------ bootstrap
def bootstrap_fits(model, B, *, rng):
    """B parametric-bootstrap refits, model.refit(model.sample(rng)). Refits that raise or do
    not converge are counted in n_failed and excluded."""
    B = int(B)
    if B < 1:
        raise ValueError("B must be at least 1")
    reps, failed = [], 0
    for _ in range(B):
        try:
            m = model.refit(model.sample(rng))
        except Exception:
            failed += 1
            continue
        if m.converged:
            reps.append(m)
        else:
            failed += 1
    return BootstrapFits(model=model, replicates=reps, n_requested=B, n_failed=failed)


# ------------------------------------------------------------------ product limit
def product_limit_from_records(seqs, level=0.95):
    """Product-limit (Kaplan-Meier) estimate from record-breaking data with survivor counts.

    Each record is an exact observation; each survivor is censored at the load it survived:
    right-censored for lower records, left-censored for upper records (handled by reflection).
    Greenwood intervals with the log-log transform; approximate."""
    seqs = list(seqs)
    if any(q.k != 1 for q in seqs):
        raise ValueError("the product limit is for k = 1")
    if any(q.survivors is None for q in seqs):
        raise ValueError("record times and survivor counts are required")
    kinds = {q.kind for q in seqs}
    if len(kinds) != 1:
        raise ValueError("all sequences must have the same kind")
    kind = kinds.pop()
    exact = np.concatenate([q.values for q in seqs])
    cens = np.concatenate([np.repeat(q.values, q.survivors) for q in seqs])
    sign = 1.0 if kind == "lower" else -1.0
    data = stats.CensoredData(uncensored=sign * exact, right=sign * cens)
    res = stats.ecdf(data)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)   # log-log limits are undefined where sf is 0 or 1
        ci = res.sf.confidence_interval(confidence_level=level, method="log-log")
    q = np.asarray(res.sf.quantiles, dtype=float)
    s = np.asarray(res.sf.probabilities, dtype=float)
    lo = np.nan_to_num(np.asarray(ci.low.probabilities, dtype=float), nan=0.0)
    hi = np.nan_to_num(np.asarray(ci.high.probabilities, dtype=float), nan=1.0)
    if kind == "lower":
        return StepSurvival(x=q, sf=s, ci_low=lo, ci_high=hi, level=level)
    # reflected: Y = -X, P(X > x) = 1 - P(Y >= -x), P(Y >= y) = S_Y at the last jump strictly below y
    xg = np.sort(-q)

    def left(arr, y):
        i = np.searchsorted(q, y, side="left") - 1
        return np.where(i >= 0, arr[np.clip(i, 0, None)], 1.0)
    sf_x = 1.0 - left(s, -xg)
    return StepSurvival(x=xg, sf=sf_x, ci_low=1.0 - left(hi, -xg), ci_high=1.0 - left(lo, -xg), level=level)
