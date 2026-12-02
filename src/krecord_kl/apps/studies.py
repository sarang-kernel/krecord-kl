"""Simulation studies of case studies 1 and 4: destructive-test designs T1-T5, interval
coverage for each estimation route, and the power of the gate and record statistics."""
from __future__ import annotations

import math
import dataclasses
from dataclasses import dataclass

import numpy as np
from scipy import stats

from .checks import mann_kendall_test, record_count_test, record_trend_test
from .coords import (_poisson_coordinate, coord_bootstrap, coord_from_counts, coord_from_exceedances,
                     coord_from_fit, coord_from_product_limit, coord_from_sample, coord_from_sequences)
from .extremes import return_level, return_level_interval
from .fitting import bootstrap_fits, fit_from_records, fit_parent, product_limit_from_records
from .sequences import simulate_record_values, simulate_sequences

DESIGNS = ("T1", "T2", "T3", "T4", "T5")
ESTIMATORS = DESIGNS + ("T3/ML", "T4/ML")
ROUTES = ("cp-upper", "cp-lower", "garwood-pass", "garwood-fixed", "negbin-stopping", "product-limit",
          "garwood-mu", "np-bootstrap", "weibull-param-bootstrap", "gev-return-level")
_Z = stats.norm.ppf(0.975)


@dataclass(frozen=True)
class DesignRun:
    design: str
    parent: str
    t: float
    size: int
    loaded_mean: float
    destroyed_mean: float
    rel_rmse: float
    coverage: float | None
    coverage_se: float | None
    mean_width: float | None
    n_failed: int = 0          # fits that raised or did not converge, excluded
    n_too_few: int = 0         # replicates with fewer than 5 record values (no records fit), excluded


@dataclass(frozen=True)
class CoverageRow:
    route: str
    cell: dict
    reps: int
    coverage: float
    coverage_se: float
    mean_width: float


def _wald_F(model, t, level=0.95):
    """Wald interval for F(t) on the logit scale, by the delta method from model.cov."""
    from .fitting import parent_from_params
    names = list(model.se or {})
    F = float(model.parent.cdf(t))
    if model.cov is None or not 0 < F < 1:
        return F, None
    base = dict(model.params)
    theta = np.array([base[n] for n in names])

    def g(th):
        p = dict(base)
        p.update(dict(zip(names, th)))
        f = float(parent_from_params(model.family, p).cdf(t))
        f = min(max(f, 1e-300), 1 - 1e-16)
        return math.log(f / (1 - f))
    grad = np.zeros(theta.size)
    for i in range(theta.size):
        h = 1e-6 * max(abs(theta[i]), 1e-3)
        e = np.zeros(theta.size)
        e[i] = h
        grad[i] = (g(theta + e) - g(theta - e)) / (2 * h)
    var = float(grad @ model.cov @ grad)
    if not var >= 0:
        return F, None
    z = stats.norm.ppf(0.5 + level / 2)
    c = math.log(F / (1 - F))
    lo, hi = c - z * math.sqrt(var), c + z * math.sqrt(var)
    return F, (1 / (1 + math.exp(-lo)), 1 / (1 + math.exp(-hi)))


def _summ(design, pname, t, size, F, est, cis, loaded, destroyed):
    est = np.asarray(est, dtype=float)
    rmse = float(np.sqrt(np.mean((est - F) ** 2)) / F)
    cov = se = width = None
    good = [c for c in cis if c is not None]
    if cis and len(good) == len(cis):
        hit = np.array([lo <= F <= hi for lo, hi in good], dtype=float)
        cov = float(hit.mean())
        se = float(math.sqrt(cov * (1 - cov) / hit.size))
        width = float(np.mean([hi - lo for lo, hi in good]))
    elif good:
        hit = np.array([lo <= F <= hi for lo, hi in good] + [0.0] * (len(cis) - len(good)))
        cov = float(hit.mean())
        se = float(math.sqrt(cov * (1 - cov) / hit.size))
        width = float(np.mean([hi - lo for lo, hi in good]))
    return DesignRun(design=design, parent=pname, t=float(t), size=int(size), loaded_mean=float(np.mean(loaded)),
                     destroyed_mean=float(np.mean(destroyed)), rel_rmse=rmse, coverage=cov, coverage_se=se,
                     mean_width=width)


def simulate_destructive_designs(parent, t, designs, sizes, reps, *, rng):
    """Simulates the destructive-test designs (lower tail, F(t) the target): T1 Weibull MLE of N
    strengths; T2 binomial proof test; T3 record-breaking with survivor counts (product limit,
    and "T3/ML" the parametric fit with times); T4 Poisson count of lower records ("T4/ML" the
    values-only fit, RMSE only); T5 inverse-sampling proof test (geometric counts)."""
    F = float(parent.cdf(t))
    pname = getattr(parent, "name", "parent")
    out = []
    for dsg in designs:
        if dsg not in ESTIMATORS:
            raise ValueError(f"unknown design {dsg!r}")
        for size in sizes[dsg]:
            est, cis, loaded, destroyed = [], [], [], []
            too_few = 0
            for _ in range(int(reps)):
                if dsg in ("T1", "T2"):
                    x = np.asarray(parent.rvs(int(size), rng), dtype=float)
                    if dsg == "T1":
                        m = fit_parent(x, "weibull")
                        f, ci = _wald_F(m, t)
                        est.append(f)
                        cis.append(ci)
                        loaded.append(size)
                        destroyed.append(size)
                    else:
                        c = coord_from_sample(x, t, 1, "lower")
                        est.append(c.prob)
                        cis.append(c.prob_ci)
                        loaded.append(size)
                        destroyed.append(c.n_events)
                elif dsg == "T5":
                    L = rng.geometric(F, size=int(size))
                    c = coord_from_counts(L, t, 1, "lower")
                    est.append(c.prob)
                    cis.append(c.prob_ci)
                    loaded.append(L.sum())
                    destroyed.append(size)
                else:
                    seqs = simulate_sequences(parent, 1, int(size), until_passing=t, kind="lower", rng=rng)
                    loaded.append(sum(q.n_obs for q in seqs))
                    destroyed.append(sum(len(q) for q in seqs))
                    if dsg == "T3":
                        c = coord_from_product_limit(product_limit_from_records(seqs), t, 1, "lower")
                        est.append(c.prob)
                        cis.append(c.prob_ci)
                    elif dsg == "T4":
                        c = coord_from_sequences(seqs, t)
                        est.append(c.prob)
                        cis.append(c.prob_ci)
                    else:
                        # excluded replicates are counted by cause (review finding M32)
                        try:
                            m = fit_from_records(seqs, "weibull", use_times=(dsg == "T3/ML"))
                        except ValueError as exc:
                            m = None
                            too_few += "fewer than 5 record values" in str(exc)
                        f, ci = math.nan, None
                        if m is not None and m.converged:
                            try:
                                f, ci = _wald_F(m, t) if dsg == "T3/ML" else (float(m.parent.cdf(t)), None)
                            except ValueError:
                                f, ci = math.nan, None
                        est.append(f)
                        cis.append(ci if dsg == "T3/ML" else None)
            if dsg == "T4/ML":
                cis = []
            e = np.asarray(est, dtype=float)
            ok = np.isfinite(e)
            run = _summ(dsg, pname, t, size, F, e[ok], [c for c, o in zip(cis, ok) if o] if cis else [],
                        np.asarray(loaded)[ok], np.asarray(destroyed)[ok])
            out.append(dataclasses.replace(run, n_failed=int((~ok).sum()) - too_few, n_too_few=too_few))
    return out


def _t_of(parent, p, kind):
    return float(parent.cumhaz_inv(-math.log(p))) if kind == "upper" else float(parent.neglogcdf_inv(-math.log(p)))


def _cell_label(cell):
    return {k: (getattr(v, "name", str(v)) if k == "parent" else v) for k, v in cell.items()}


def coverage_study(route, cells, reps, *, rng, B=None):
    """Coverage of the true coordinate (or level) by each route's interval, with its Monte Carlo
    standard error. By monotonicity, the coverage of the measure interval equals that of the
    coordinate interval. mean_width is the mean width of the probability interval (the mu interval
    for "garwood-mu", the level interval for "gev-return-level")."""
    if route not in ROUTES:
        raise ValueError(f"route must be one of {ROUTES}")
    rows = []
    for cell in cells:
        par = cell.get("parent")
        k = cell.get("k", 1)
        hits, widths = [], []
        for _ in range(int(reps)):
            if route in ("cp-upper", "cp-lower", "np-bootstrap"):
                kind = "lower" if route == "cp-lower" else "upper"
                p = cell["p"]
                t = _t_of(par, p, kind)
                x = np.asarray(par.rvs(int(cell["N"]), rng), dtype=float)
                c = (coord_bootstrap(x, t, k, kind, B=B or 199, rng=rng) if route == "np-bootstrap"
                     else coord_from_sample(x, t, k, kind))
                truth = -k * math.log(p)
                hits.append(c.ci_low <= truth <= c.ci_high)
                widths.append(c.prob_ci[1] - c.prob_ci[0])
            elif route == "garwood-pass":
                p = cell["p"]
                t = _t_of(par, p, "upper")
                c = coord_from_sequences(simulate_record_values(par, k, int(cell["R"]), until_passing=t, rng=rng), t)
                truth = -k * math.log(p)
                hits.append(c.ci_low <= truth <= c.ci_high)
                widths.append(c.prob_ci[1] - c.prob_ci[0])
            elif route == "garwood-fixed":
                p = cell["p"]
                t = _t_of(par, p, "upper")
                seqs = simulate_sequences(par, k, int(cell["R"]), n_obs=int(cell["length"]), rng=rng)
                n = sum(int(np.sum(q.values <= t)) for q in seqs)       # the censored count R3 warns about
                v, lo, hi = _poisson_coordinate(n, len(seqs), 0.95)
                truth = -k * math.log(p)
                hits.append(lo <= truth <= hi)
                widths.append(math.exp(-lo / k) - math.exp(-hi / k))
            elif route == "negbin-stopping":
                p = cell["p"]
                kind = cell.get("kind", "lower")
                t = _t_of(par, p, kind)
                L = rng.negative_binomial(k, p, size=int(cell["R"])) + k
                c = coord_from_counts(L, t, k, kind)
                truth = -k * math.log(p)
                hits.append(c.ci_low <= truth <= c.ci_high)
                widths.append(c.prob_ci[1] - c.prob_ci[0])
            elif route == "product-limit":
                p = cell["p"]
                t = _t_of(par, p, "lower")
                seqs = simulate_sequences(par, 1, int(cell["R"]), until_passing=t, kind="lower", rng=rng)
                c = coord_from_product_limit(product_limit_from_records(seqs), t, 1, "lower")
                truth = -math.log(p)
                hits.append(c.ci_low <= truth <= c.ci_high)
                widths.append(c.prob_ci[1] - c.prob_ci[0])
            elif route == "garwood-mu":
                mu = cell["nu"] * cell["p"]
                n = int(rng.poisson(mu, size=int(cell["Y"])).sum())
                c = coord_from_exceedances(n, cell["Y"], t=float("nan"))
                hits.append(c.ci_low <= mu <= c.ci_high)
                widths.append(c.ci_high - c.ci_low)
            elif route == "weibull-param-bootstrap":
                p = cell["p"]
                t = _t_of(par, p, "upper")
                x = np.asarray(par.rvs(int(cell["N"]), rng), dtype=float)
                m = fit_parent(x, "weibull")
                c = coord_from_fit(m, t, k, "upper", fits=bootstrap_fits(m, B or 199, rng=rng))
                truth = -k * math.log(p)
                hits.append(c.ci_low <= truth <= c.ci_high)
                widths.append(c.prob_ci[1] - c.prob_ci[0])
            else:   # gev-return-level
                T = cell.get("T", 100)
                x = np.asarray(par.rvs(int(cell["N"]), rng), dtype=float)
                m = fit_parent(x, "gev")
                lo, hi = return_level_interval(bootstrap_fits(m, B or 199, rng=rng), T)
                truth = return_level(par, T)
                hits.append(lo <= truth <= hi)
                widths.append(hi - lo)
        h = np.asarray(hits, dtype=float)
        cov = float(h.mean())
        rows.append(CoverageRow(route=route, cell=_cell_label(cell), reps=int(reps), coverage=cov,
                                coverage_se=float(math.sqrt(cov * (1 - cov) / h.size)), mean_width=float(np.mean(widths))))
    return rows


def power_study(N, slopes, reps, k_values, *, rng, cache):
    """Rejection rates at 0.05 of G1, the upper forward record-count test and the record trend
    test, for Gumbel noise plus a linear trend of `slope` standard deviations per observation."""
    sd = math.pi / math.sqrt(6)
    rows = []
    idx = np.arange(int(N), dtype=float)
    for slope in slopes:
        rej = {("G1", None): 0}
        for k in k_values:
            rej[("record count", k)] = 0
            rej[("record trend", k)] = 0
        for _ in range(int(reps)):
            x = rng.gumbel(size=int(N)) + slope * sd * idx
            rej[("G1", None)] += mann_kendall_test(x, rng=rng, cache=cache).p_value <= 0.05
            for k in k_values:
                rej[("record count", k)] += record_count_test(x, k, rng=rng, cache=cache).p_value <= 0.05
                rej[("record trend", k)] += record_trend_test(x, k, rng=rng, cache=cache).p_value <= 0.05
        for (test, k), c in rej.items():
            pw = c / reps
            rows.append({"slope": float(slope), "test": test, "k": k, "power": pw,
                         "se": math.sqrt(pw * (1 - pw) / reps), "reps": int(reps)})
    return rows
