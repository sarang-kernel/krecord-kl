import math

import numpy as np

from krecord_kl import Exponential
from krecord_kl.apps.extremes import (annual_maxima, record_break_probability, return_level,
                                      true_exceedance_at_estimate)
from krecord_kl.apps.fitting import bootstrap_fits, fit_parent


def test_annual_maxima_missing_days_and_water_years():
    d = np.arange(np.datetime64("2000-01-01"), np.datetime64("2003-01-01"))
    v = np.arange(d.size, dtype=float)
    v[:60] = np.nan                                  # 2000 keeps 306/366 days: dropped at 0.9
    y, m, f, dropped = annual_maxima(d, v, 0.9, return_dropped=True)
    assert y.tolist() == [2001, 2002] and dropped == [2000]
    wy, wm, wf, wdrop = annual_maxima(d, np.arange(d.size, dtype=float), 0.5, year_start_month=10, return_dropped=True)
    assert wy.tolist() == [2000, 2001, 2002] and wdrop == [2003]   # Oct-Dec 2002 (92 days) is water year 2003
    i = wy.tolist().index(2001)
    assert wm[i] == float(np.where(d == np.datetime64("2001-09-30"))[0][0])


def test_record_break_probability_against_simulation():
    P = Exponential(1.0)
    rng = np.random.default_rng(1)
    p = record_break_probability(P, 3.0, 2.0, 10)
    sim = np.mean(np.any(rng.exponential(size=(40000, 10)) > 3.0, axis=1))
    assert abs(p - sim) < 4 * math.sqrt(p * (1 - p) / 40000)


def test_return_level_and_true_exceedance():
    P = Exponential(2.0)
    assert abs(return_level(P, 100.0) - math.log(100) / 2) < 1e-14
    rng = np.random.default_rng(2)
    m = fit_parent(P.rvs(200, rng), "exponential")
    fits = bootstrap_fits(m, 200, rng=rng)
    te = true_exceedance_at_estimate(m, fits, 100.0)
    # for the exponential, Fbar_hat(t_hat_b) = 100^(-rate_hat / rate_b)
    expect = np.array([100.0 ** (-m.params["rate"] / r.params["rate"]) for r in fits.replicates])
    assert np.allclose(te, expect, rtol=1e-12)


def test_return_level_profile_interval_ends_match_a_constrained_fit():
    # optional item O2: at each end of the profile interval, the deviance of the best GEV whose 100-year
    # level is that end equals chi2_1(0.95); checked by an independent constrained maximisation (SLSQP)
    import pytest
    from scipy import optimize, stats
    from krecord_kl.apps.extremes import return_level_profile_interval
    from krecord_kl.apps.fitting import _logpdf_sum
    y = -math.log1p(-1 / 100)
    for seed, c in ((3, -0.1), (5, 0.2)):
        x = stats.genextreme.rvs(c, loc=10, scale=2, size=100, random_state=np.random.default_rng(seed))
        m = fit_parent(x, "gev")
        lo, hi = return_level_profile_interval(x, m, 100)
        assert lo < return_level(m.parent, 100) < hi
        for z in (lo, hi):
            def zt(th):
                with np.errstate(all="ignore"):
                    return float(th[0] + np.exp(th[1]) * np.expm1(-th[2] * math.log(y)) / th[2])

            def nll(th):
                with np.errstate(all="ignore"):
                    v = _logpdf_sum("gev", {"loc": th[0], "sigma": float(np.exp(th[1])), "xi": th[2]}, x)
                return -v if np.isfinite(v) else 1e300
            best = None
            for d in (0.0, 0.05, -0.05):
                xi0, ls0 = m.params["xi"] + d, math.log(m.params["sigma"])
                th0 = [z - math.exp(ls0) * math.expm1(-xi0 * math.log(y)) / xi0, ls0, xi0]
                r = optimize.minimize(nll, th0, method="SLSQP", constraints=[{"type": "eq", "fun": lambda th: zt(th) - z}],
                                      options={"ftol": 1e-13, "maxiter": 1000})
                best = r if best is None or r.fun < best.fun else best
            assert abs(2 * (m.loglik + best.fun) - stats.chi2.ppf(0.95, 1)) < 1e-4
    with pytest.raises(ValueError):
        return_level_profile_interval(x, fit_parent(x, "gumbel"), 100)


def test_return_level_profile_interval_refuses_an_unbounded_likelihood():
    # round 3 (S4): with xi-hat <= -1 the GEV likelihood is unbounded and l-hat is no maximum
    import pytest
    from krecord_kl.apps.extremes import return_level_profile_interval
    m = fit_parent(np.linspace(1.0, 2.0, 30), "gev")
    m2 = type(m)(**{**m.__dict__, "params": {**m.params, "xi": -1.2}})
    with pytest.raises(ValueError, match="unbounded"):
        return_level_profile_interval(np.linspace(1.0, 2.0, 30), m2, 50)


def test_return_level_profile_interval_light_tail_and_unit_invariance():
    # round 3 (P1): for a fitted xi near -0.8 the starts could leave every observation outside the support;
    # the interval must not depend on the unit, and its ends must sit at the chi2 deviance
    from scipy import stats
    from krecord_kl.apps.extremes import return_level_profile_interval
    x = stats.genextreme.rvs(0.6, loc=1, scale=0.2, size=25, random_state=np.random.default_rng(100))
    m1, m100 = fit_parent(x, "gev"), fit_parent(100 * x, "gev")
    assert m1.params["xi"] < -0.5
    a = return_level_profile_interval(x, m1, 10)
    b = return_level_profile_interval(100 * x, m100, 10)
    assert abs(a[0] - b[0] / 100) < 1e-6 * abs(a[0]) and abs(a[1] - b[1] / 100) < 1e-6 * abs(a[1])
    assert abs(a[0] - 1.2569985) < 1e-6           # the end at deviance chi2_1(0.95), checked by a constrained fit
