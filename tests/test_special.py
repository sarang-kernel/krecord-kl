import math

import mpmath as mp
import numpy as np
import pytest

from krecord_kl import special as sp_

ORDERS = [0.5, 1.0, 2.0, 3.0, 7.5, 20.0]
XS = [1e-6, 0.01, 0.5, 1.0, 2.5, 10.0, 50.0, 300.0, 1e4]


def rel(a, b):
    return abs(a - float(b)) / abs(float(b))


@pytest.mark.parametrize("a", ORDERS)
def test_log_upper_gamma(a):
    for x in XS:
        ref = mp.log(mp.gammainc(a, x))
        assert abs(sp_.log_upper_gamma(a, x) - float(ref)) <= 1e-13 * max(1.0, abs(float(ref)))


@pytest.mark.parametrize("a", ORDERS)
def test_log_lower_gamma(a):
    for x in XS:
        ref = mp.log(mp.gammainc(a, 0, x))
        assert abs(sp_.log_lower_gamma(a, x) - float(ref)) <= 1e-13 * max(1.0, abs(float(ref)))


@pytest.mark.parametrize("a", ORDERS)
def test_scaled_upper_gamma_and_minus_one(a):
    for x in XS:
        xm = mp.mpf(x)
        Z = mp.e ** xm * xm ** (1 - a) * mp.gammainc(a, xm)
        assert rel(math.exp(sp_.log_scaled_upper_gamma(a, x)), Z) < 1e-13
        if x >= a + 1 and a != 1:
            assert rel(sp_.scaled_upper_gamma_minus_one(a, x), Z - 1) < 1e-13


@pytest.mark.parametrize("a", ORDERS)
def test_conditional_log_means(a):
    for x in XS[:-1]:
        J = mp.diff(lambda b: mp.gammainc(b, x), a)
        L = mp.diff(lambda b: mp.gammainc(b, 0, x), a)
        up = J / mp.gammainc(a, x)
        lo = L / mp.gammainc(a, 0, x)
        assert abs(sp_.cond_log_mean_upper(a, x) - float(up)) < 1e-13 * max(1, abs(float(up)))
        assert abs(sp_.cond_log_mean_lower(a, x) - float(lo)) < 1e-12 * max(1, abs(float(lo)))


def test_mp_log_moments_match_integer_recurrence():
    # e^s J_1 = ln s + e^s E1(s);  e^s J_{a+1} = s^a ln s + a e^s J_a + e^s Gamma(a, s)
    for s in [mp.mpf("0.5"), mp.mpf(100)]:
        eJ = mp.log(s) + mp.e ** s * mp.expint(1, s)
        for a in range(1, 4):
            eJ = s ** a * mp.log(s) + a * eJ + mp.e ** s * mp.gammainc(a, s)
        assert abs(eJ - mp.e ** s * sp_.mp_upper_log_moment(4, s)) < mp.mpf(10) ** -20 * abs(eJ)


def test_phi2_no_cancellation():
    y = np.array([1e-12, -1e-8, 1e-3, -0.05, 0.099, 0.2, -3.0, 5.0])
    ref = [float(mp.expm1(mp.mpf(v)) - mp.mpf(v)) for v in y]
    np.testing.assert_allclose(sp_.phi2(y), ref, rtol=1e-15)


def test_gauss_laguerre_cached_and_readonly():
    x, lw = sp_.gauss_laguerre()
    assert x is sp_.gauss_laguerre()[0]
    with pytest.raises(ValueError):
        x[0] = 1.0
    assert np.isclose(np.exp(lw).sum(), 1.0)
