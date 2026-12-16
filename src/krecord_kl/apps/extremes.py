"""Series helpers and model-based quantities for annual-maximum series."""
from __future__ import annotations

import numpy as np


def annual_maxima(dates, values, min_fraction=0.9, year_start_month=1, return_dropped=False):
    """Years, maxima and valid fractions; years with fewer than min_fraction valid days are
    dropped. year_start_month=10 gives water years, labelled by the year in which they end."""
    d = np.asarray(dates, dtype="datetime64[D]")
    v = np.asarray(values, dtype=float)
    if d.size != v.size:
        raise ValueError("dates and values need the same length")
    y = d.astype("datetime64[Y]").astype(int) + 1970
    mo = d.astype("datetime64[M]").astype(int) % 12 + 1
    if year_start_month != 1:
        y = y + (mo >= year_start_month)
    years, maxima, frac, dropped = [], [], [], []
    for yy in np.unique(y):
        sel = y == yy
        start = np.datetime64(f"{yy - (1 if year_start_month != 1 else 0)}-{year_start_month:02d}-01")
        end = np.datetime64(f"{yy + (0 if year_start_month != 1 else 1)}-{year_start_month:02d}-01")
        ndays = int((end - start).astype(int))
        ok = np.isfinite(v[sel])
        f = ok.sum() / ndays
        if f < min_fraction or not ok.any():
            dropped.append(int(yy))
            continue
        years.append(int(yy))
        maxima.append(float(np.max(v[sel][ok])))
        frac.append(float(f))
    out = (np.asarray(years), np.asarray(maxima), np.asarray(frac))
    return out + (dropped,) if return_dropped else out


def return_level(parent, T):
    """The T-year level, Fbar(t_T) = 1/T: parent.cumhaz_inv(ln T)."""
    T = np.asarray(T, dtype=float)
    if np.any(T <= 1):
        raise ValueError("T must exceed 1")
    out = parent.cumhaz_inv(np.log(T))
    return float(out) if np.ndim(out) == 0 else np.asarray(out, dtype=float)


def _pct(v, level):
    a = 1 - level
    v = np.asarray(v, dtype=float)
    return (float(np.quantile(v, a / 2, method="inverted_cdf")), float(np.quantile(v, 1 - a / 2, method="inverted_cdf")))


def return_level_interval(fits, T, level=0.95):
    """Percentile interval of the replicates' return levels (approximate)."""
    return _pct([return_level(m.parent, T) for m in fits.replicates], level)


def true_exceedance_at_estimate(model, fits, T):
    """For each replicate, the original fit's survival at the replicate's T-year level."""
    return np.array([float(model.parent.sf(return_level(m.parent, T))) for m in fits.replicates])


def record_break_probability(parent, current, t, L):
    """1 - F(max(t, current))^L: some annual maximum within L years exceeds both t and the record."""
    return float(1.0 - float(parent.cdf(max(t, current))) ** int(L))


def record_break_interval(fits, current, t, L, level=0.95):
    return _pct([record_break_probability(m.parent, current, t, L) for m in fits.replicates], level)


def _gev_mu(z, sigma, xi, y):
    """Location of the GEV whose (1 - 1/T)-quantile is z, with y = -ln(1 - 1/T)."""
    if abs(xi) < 1e-12:
        return z + sigma * np.log(y)
    return z - sigma * np.expm1(-xi * np.log(y)) / xi


def return_level_profile_interval(x, model, T, level=0.95, *, max_scale=50.0):
    """Profile-likelihood interval of the GEV T-year level (optional item O2 of the applications design).

    The GEV is reparametrised by (z_T, sigma, xi), with mu = z_T - sigma (y^-xi - 1)/xi and
    y = -ln(1 - 1/T); the profile log-likelihood l_p(z) maximises over (ln sigma, xi) by Nelder-Mead,
    warm-started from the neighbouring point, and the interval is {z : 2 (l_hat - l_p(z)) <= chi2_1(level)}
    (Coles 2001, section 3.3.3). Each end is found by bracketing outward from the estimate in steps from
    sigma-hat, growing by 1.5 each step, and then by Brent's method. An end not reached within max_scale
    times the larger of sigma-hat and |z_T - mu-hat| is returned as +inf or -inf: the deviance stays below
    chi2_1(level) over that whole range (as for heavy upper tails); it does not mean that the level is
    unbounded. `model` is the GEV FittedModel of x. A fit with xi-hat <= -1 is
    refused, since the GEV likelihood is unbounded there and l-hat is not a maximum; for the same reason
    the inner maximisation is restricted to xi > -1 (review finding N29)."""
    from scipy import optimize, stats

    from .fitting import _logpdf_sum
    if model.family != "gev":
        raise ValueError("the profile interval is for a GEV fit")
    x = np.asarray(x, dtype=float)
    T = float(T)
    if T <= 1:
        raise ValueError("T must exceed 1")
    y = -np.log1p(-1.0 / T)
    sg0, xi0 = float(model.params["sigma"]), float(model.params["xi"])
    if not xi0 > -1:
        raise ValueError(f"xi-hat = {xi0:.4g} <= -1: the GEV likelihood is unbounded, so no profile interval")
    z0 = float(return_level(model.parent, T))
    crit = float(stats.chi2.ppf(level, 1))

    def ll(z, lsg, xi):
        sg = float(np.exp(lsg))
        return _logpdf_sum("gev", {"loc": _gev_mu(z, sg, xi, y), "sigma": sg, "xi": xi}, x)

    def nll(z, th):
        if not th[1] > -1:                 # the region the refusal excludes: unbounded likelihood (N29)
            return np.inf
        v = ll(z, th[0], th[1])
        return -v if np.isfinite(v) else np.inf

    grid = [(np.log(sg0) + dl, xi0 + dx) for dl in (0.0, 0.5, 1.0, 2.0, 3.0) for dx in (0.0, 0.25, 0.5, 1.0)]

    def prof(z, start):
        """Profile log-likelihood at z. Nelder-Mead runs from the three best feasible starting points
        (every observation inside the support) among the warm start, the estimate, a start near the
        Gumbel limit (unbounded support, so always feasible) and a grid of larger scales and shapes, and
        restarts once from the best result (review round 3: an infeasible or poor start left the
        optimiser on a plateau or a lower ridge, which was read as a large deviance)."""
        cands = [start, (np.log(sg0), xi0), (np.log(sg0), 1e-6)] + grid
        feas = sorted({(nll(z, st), tuple(st)) for st in cands if np.isfinite(nll(z, st))})
        if not feas:
            raise RuntimeError(f"no feasible GEV with T-year level {z:.6g} among the starting points")
        f = lambda th: nll(z, th) if np.isfinite(nll(z, th)) else 1e300
        opts = {"xatol": 1e-9, "fatol": 1e-11, "maxiter": 4000}
        best = None
        for _, st in feas[:3]:
            r = optimize.minimize(f, np.asarray(st, dtype=float), method="Nelder-Mead", options=opts)
            if best is None or r.fun < best.fun:
                best = r
        r = optimize.minimize(f, best.x, method="Nelder-Mead", options=opts)
        if r.fun < best.fun:
            best = r
        return -best.fun, tuple(best.x)

    l_hat, th_hat = prof(z0, (np.log(sg0), xi0))
    l_hat = max(l_hat, float(model.loglik))

    # steps grow geometrically from sigma-hat; the search covers max_scale times the larger of sigma-hat and
    # the distance of the level from the location (a heavy tail puts the level many sigma-hat away)
    reach = max_scale * max(sg0, abs(z0 - float(model.params["loc"])))

    def end(direction):
        th, z_in = th_hat, z0
        step = sg0
        while abs(z_in - z0) < reach:
            z = z_in + direction * step
            lp, th_new = prof(z, th)
            if 2 * (l_hat - lp) > crit:
                g = lambda zz: 2 * (l_hat - prof(zz, th)[0]) - crit
                return float(optimize.brentq(g, z_in, z, xtol=1e-10 * max(1.0, abs(z0)) + 1e-12))
            th, z_in = th_new, z
            step *= 1.5
        return direction * np.inf

    return end(-1), end(+1)
