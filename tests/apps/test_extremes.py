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
