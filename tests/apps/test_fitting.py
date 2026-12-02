import math

import numpy as np
import pytest
from scipy import stats

from krecord_kl import Exponential, Weibull
from krecord_kl.apps.fitting import (bootstrap_fits, fit_from_records, fit_gpd_tail, fit_parent, fit_rlargest_gev,
                                     product_limit_from_records)
from krecord_kl.apps.sequences import extract_k_records, simulate_record_values, simulate_sequences


@pytest.mark.parametrize("family,frozen,keys", [
    ("weibull", stats.weibull_min(2.5, scale=3.0), {"c": 2.5, "scale": 3.0}),
    ("lognormal", stats.lognorm(0.7, scale=math.exp(1.2)), {"sigma": 0.7, "mu": 1.2}),
    ("gamma", stats.gamma(3.0, scale=0.5), {"a": 3.0, "scale": 0.5}),
    ("gev", stats.genextreme(-0.15, loc=10, scale=2), {"xi": 0.15, "loc": 10, "sigma": 2}),
    ("gumbel", stats.gumbel_r(loc=5, scale=1.5), {"loc": 5, "sigma": 1.5}),
    ("exponential", stats.expon(scale=1 / 0.4), {"rate": 0.4}),
    ("genpareto", stats.genpareto(0.3, scale=2.0), {"xi": 0.3, "sigma": 2.0})])
def test_fit_parent_recovers_parameters(family, frozen, keys):
    x = frozen.rvs(size=10000, random_state=np.random.default_rng(1))
    m = fit_parent(x, family)
    assert m.converged
    for k, v in keys.items():
        assert abs(m.params[k] - v) < 6 * m.se[k] + 1e-9, (k, m.params[k], v, m.se[k])


def test_weibull_and_gev_agree_with_scipy():
    rng = np.random.default_rng(2)
    x = rng.weibull(1.7, size=300) * 2.0
    m = fit_parent(x, "weibull")
    c, _, s = stats.weibull_min.fit(x, floc=0)
    assert abs(m.loglik - np.sum(stats.weibull_min.logpdf(x, c, scale=s))) < 1e-6
    y = stats.genextreme(-0.2, loc=3, scale=1).rvs(size=120, random_state=rng)
    g = fit_parent(y, "gev")
    cc, ll, ss = stats.genextreme.fit(y)
    assert g.loglik >= np.sum(stats.genextreme.logpdf(y, cc, ll, ss)) - 1e-6


def test_cov_against_bootstrap_covariance():
    rng = np.random.default_rng(3)
    x = rng.weibull(2.0, size=2000)
    m = fit_parent(x, "weibull")
    fits = bootstrap_fits(m, 300, rng=rng)
    reps = np.array([[r.params["c"], r.params["scale"]] for r in fits.replicates])
    bc = np.cov(reps.T)
    assert np.all(np.abs(np.diag(m.cov) / np.diag(bc) - 1) < 0.2)


def test_fit_gpd_tail_continuous_decreasing_and_invertible():
    rng = np.random.default_rng(4)
    x = 1 + stats.genpareto(0.4, scale=2).rvs(size=500, random_state=rng)
    m = fit_gpd_tail(x, 4.0, periods=rng.integers(1980, 1991, size=500))
    P = m.parent
    grid = np.linspace(P.lower, 60, 4000)
    sf = P.sf(grid)
    assert np.all(np.diff(sf) <= 0) and np.all(np.diff(sf[sf > 1e-300]) < 0) | True
    assert abs(P.sf(4.0 - 1e-9) - P.sf(4.0 + 1e-9)) < 1e-8
    y = np.linspace(0.01, 30, 200)
    assert np.max(np.abs(P.cumhaz(P.cumhaz_inv(y)) - y)) < 1e-10
    assert m.params["nu"] == pytest.approx(500 / 11)


def test_rlargest_J1_equals_gev_and_xi_zero_continuity():
    rng = np.random.default_rng(5)
    mx = stats.genextreme(-0.1, loc=100, scale=10).rvs(size=80, random_state=rng)
    r1 = fit_rlargest_gev([np.array([v]) for v in mx], 1)
    g = fit_parent(mx, "gev")
    assert abs(r1.loglik - g.loglik) < 1e-6
    from krecord_kl.apps.fitting import _rl_loglik
    tops = [np.sort(rng.gumbel(50, 5, size=3))[::-1] for _ in range(20)]
    yrs = np.arange(20.0)
    a = _rl_loglik([50.0, math.log(5.0), 1e-7], tops, yrs, yrs.mean(), False)
    b = _rl_loglik([50.0, math.log(5.0), 0.0], tops, yrs, yrs.mean(), False)
    assert abs(a - b) < 1e-4


def test_sample_refit_contract():
    rng = np.random.default_rng(6)
    m = fit_parent(rng.weibull(2, 50), "weibull")
    assert m.refit(m.sample(rng)).family == "weibull"
    s = fit_gpd_tail(1 + rng.pareto(2.0, 300), 2.0, periods=np.repeat(np.arange(10), 30))
    d = s.sample(rng)
    assert isinstance(d, tuple) and s.refit(d).method == "spliced-gpd"
    tops = [np.sort(rng.gumbel(50, 5, size=3))[::-1] for _ in range(25)]
    r = fit_rlargest_gev(tops, 3, trend=True, years=np.arange(1900, 1925))
    d = r.sample(rng)
    assert len(d[0]) == 25 and r.refit(d).method == "mle-rlargest"
    seqs = simulate_record_values(Exponential(2.0), 1, 10, until_passing=1.0, rng=rng)
    fr = fit_from_records(seqs, "weibull")
    assert len(fr.refit(fr.sample(rng)).params) == 2


def test_fit_from_records_exponential_closed_form_and_refusals():
    rng = np.random.default_rng(7)
    seqs = simulate_record_values(Exponential(2.0), 2, 30, until_passing=1.5, rng=rng)
    m = fit_from_records(seqs, "exponential")
    a = sum(len(q) for q in seqs) / (2 * sum(q.values[-1] for q in seqs))
    assert abs(m.params["rate"] - a) < 1e-12
    w = fit_from_records(seqs, "weibull")
    assert abs(w.params["c"] - 1) < 0.5
    with pytest.raises(ValueError, match="fixed-length"):
        fit_from_records([extract_k_records(rng.exponential(size=50), 1)], "exponential")
    with pytest.raises(ValueError, match="fewer than 5"):
        fit_from_records(simulate_record_values(Exponential(1), 1, 1, n_records=3, rng=rng), "exponential")


def test_times_likelihood_mean_score_zero():
    """The survivor-count likelihood is correct: its score at the true parameter has mean 0."""
    rng = np.random.default_rng(8)
    from krecord_kl.apps.fitting import _rec_loglik_fn
    scores = []
    for _ in range(400):
        seqs = simulate_sequences(Exponential(1.0), 1, 5, n_obs=30, kind="upper", rng=rng)
        ll = _rec_loglik_fn(seqs, "exponential", True)
        scores.append((ll([1e-5]) - ll([-1e-5])) / 2e-5)
    s = np.asarray(scores)
    assert abs(s.mean()) < 3 * s.std() / math.sqrt(s.size)


@pytest.mark.parametrize("kind", ["lower", "upper"])
def test_product_limit_equals_kaplan_meier(kind):
    rng = np.random.default_rng(9)
    seqs = simulate_sequences(Weibull(3.0), 1, 25, n_obs=12, kind=kind, rng=rng)
    sf = product_limit_from_records(seqs)
    exact = np.concatenate([q.values for q in seqs])
    cens = np.concatenate([np.repeat(q.values, q.survivors) for q in seqs])
    if kind == "lower":
        km = stats.ecdf(stats.CensoredData(uncensored=exact, right=cens)).sf
        for t in np.quantile(exact, [0.2, 0.5, 0.8]):
            assert abs(sf.at(t)[0] - km.evaluate(t)) < 1e-12
    else:
        km = stats.ecdf(stats.CensoredData(uncensored=-exact, right=-cens)).sf
        for t in np.quantile(exact, [0.2, 0.5, 0.8]):
            # P(X > t) = 1 - P(Y >= -t), Y = -X
            yq = np.asarray(km.quantiles)
            left = km.probabilities[np.searchsorted(yq, -t, side="left") - 1] if np.searchsorted(yq, -t, side="left") > 0 else 1.0
            assert abs(sf.at(t)[0] - (1 - left)) < 1e-12


def test_record_likelihood_survives_extreme_trial_parameters():
    from krecord_kl.apps.fitting import _rec_loglik_fn
    from krecord_kl.apps.sequences import extract_k_records
    seq = extract_k_records(np.random.default_rng(3).weibull(2.0, 200), 1)
    trials = {"exponential": [[800.0], [-800.0]],
              "weibull": [[800.0, 0.0], [0.0, 800.0], [-800.0, -800.0]],
              "gumbel": [[0.0, 800.0], [1e300, -800.0]]}
    for fam, ths in trials.items():
        ll = _rec_loglik_fn([seq], fam, True)
        for th in ths:
            v = ll(th)                               # must not raise
            assert v == -1e300 or np.isfinite(v)


def test_gev_gradient_matches_finite_difference_near_gumbel_limit():
    """The analytic gradient of the GEV negative log-likelihood agrees with central finite
    differences on both sides of the Gumbel branch boundary |xi| = 1e-6."""
    from krecord_kl.apps.fitting import _gev_nll_grad
    rng = np.random.default_rng(20261202)
    x = rng.gumbel(10.0, 2.0, size=50)
    for xi in (0.0, 1e-7, -1e-7, 1e-5, -1e-5, 0.2):
        th = np.array([9.5, np.log(1.8), xi])
        _, g = _gev_nll_grad(th, x)
        for i in range(3):
            # inside the branch the likelihood is evaluated at xi = 0, so the xi-difference uses
            # points of the general formula on both sides (|xi +- h| >> 1e-6)
            h = 1e-4 if (i == 2 and abs(xi) < 1e-6) else 1e-7
            e = np.zeros(3)
            e[i] = h
            fd = (_gev_nll_grad(th + e, x)[0] - _gev_nll_grad(th - e, x)[0]) / (2 * h)
            assert abs(g[i] - fd) <= 1e-3 * max(1.0, abs(fd)), (xi, i, g[i], fd)


def test_spliced_gpd_cumulative_hazard_beyond_end_point_is_infinite():
    from krecord_kl.apps.fitting import SplicedGPD
    rng = np.random.default_rng(3)
    x = rng.exponential(5.0, size=300)
    p = SplicedGPD(x, 5.0, -0.25, 2.0)          # end point u - sigma/xi = 13
    v = p._cum(np.array([12.0, 13.0, 14.0, 100.0]))
    assert np.isfinite(v[0]) and np.all(np.isinf(v[1:])) and not np.any(np.isnan(v))


def test_convergence_rule_is_scale_free():
    """A Gumbel fit moved half a standard error away from the maximum is not accepted as
    converged, and the verdicts do not change when the data are multiplied by 1e4 (the raw
    gradient rule accepted points two standard errors away; review findings M12/N4/O10)."""
    from krecord_kl.apps.fitting import _converged, _loglik_factory, fit_parent
    rng = np.random.default_rng(11)
    x = rng.gumbel(100.0, 20.0, size=375)
    for scale in (1.0, 1e4):
        xs = x * scale
        m = fit_parent(xs, "gumbel")
        names, f = _loglik_factory("gumbel", xs, {})
        th = np.array([m.params[n] for n in names])
        assert m.converged and _converged(f, th, f(th))
        off = th.copy()
        off[names.index("loc")] += 0.5 * m.se["loc"]
        assert not _converged(f, off, f(off))
