"""Gamma-scale core: calibration against the mp backend, regime seams, limits,
monotonicity (Proposition B), derivative, asymptotic series, domain handling."""
import itertools
import math
import warnings

import mpmath as mp
import numpy as np
import pytest

from krecord_kl import divergence as dv

FAST_ORDERS = [0.5, 1, 3, 20]
FULL_ORDERS = [0.5, 1, 2, 3, 5, 10, 20]
FAST_S = [1e-6, 0.1, 0.9, 1.1, 5, 100, 1e4, 1e8]
FULL_S = [1e-6, 1e-3, 0.1, 0.5, 1, 1.9, 2.1, 5, 20, 100, 500, 2000, 1e4, 1e5, 1e6, 1e8]
TARGET = 1e-10


def _worst(fn_float, fn_mp, pairs, svals):
    worst = 0.0
    for (n, m) in pairs:
        vals = fn_float(n, m, np.array(svals))
        for s, v in zip(svals, vals):
            ref = float(fn_mp(n, m, s))
            if ref == 0.0 or abs(ref) < 1e-290:
                continue
            worst = max(worst, abs(v - ref) / abs(ref))
    return worst


def _pairs(orders):
    return [(n, m) for n, m in itertools.product(orders, orders) if n != m]


def test_float_backend_calibration_fast():
    pairs = _pairs(FAST_ORDERS)
    assert _worst(dv.D, lambda n, m, s: dv.D(n, m, s, backend="mp", dps=25), pairs, FAST_S) < TARGET
    assert _worst(dv.D_prime, lambda n, m, s: dv.D_prime(n, m, s, backend="mp", dps=25), pairs, FAST_S) < TARGET


@pytest.mark.slow
def test_float_backend_calibration():
    """The design's calibration grid: n, m in {0.5, ..., 20}, s in [1e-6, 1e8]."""
    pairs = _pairs(FULL_ORDERS)
    mpD = lambda n, m, s: dv.D(n, m, s, backend="mp", dps=25)
    mpP = lambda n, m, s: dv.D_prime(n, m, s, backend="mp", dps=25)
    mpQ = lambda n, m, s: dv.D_past(n, m, s, backend="mp", dps=25)
    mpQp = lambda n, m, s: dv.D_past_prime(n, m, s, backend="mp", dps=25)
    assert _worst(dv.D, mpD, pairs, FULL_S) < TARGET
    assert _worst(dv.D_prime, mpP, pairs, FULL_S) < TARGET
    sp = [s for s in FULL_S if s <= 1e6]
    assert _worst(dv.D_past, mpQ, pairs, sp) < TARGET
    assert _worst(dv.D_past_prime, mpQp, pairs, sp) < TARGET


@pytest.mark.slow
def test_k_vs_l_and_hazards_calibration():
    worst = 0.0
    for n in FULL_ORDERS:
        for (k, l) in [(1, 2), (2, 5), (3, 1), (1, 1.01), (4, 2)]:
            v = dv.D_kvl(n, k, l, np.array(FULL_S))
            for s, a in zip(FULL_S, v):
                ref = float(dv.D_kvl(n, k, l, s, backend="mp", dps=25))
                worst = max(worst, abs(a - ref) / abs(ref))
    assert worst < TARGET
    for a in FULL_ORDERS:
        h = dv.gamma_hazard(a, np.array(FULL_S))
        r = dv.gamma_reverse_hazard(a, np.array(FULL_S))
        for s, x, y in zip(FULL_S, h, r):
            assert abs(x - float(dv.gamma_hazard(a, s, backend="mp"))) <= 1e-12 * float(dv.gamma_hazard(a, s, backend="mp"))
            ry = float(dv.gamma_reverse_hazard(a, s, backend="mp"))
            if ry > 1e-290:
                assert abs(y - ry) <= 1e-12 * ry


@pytest.mark.parametrize("n,m", [(2, 2.01), (2.0001, 2), (5, 4.999), (1, 1.001), (0.5, 0.6), (10, 10.2)])
def test_near_diagonal(n, m):
    s = np.array([1e-4, 0.5, 1.5, 5, 30, 100, 1e3, 1e5])
    v, p = dv.D(n, m, s), dv.D_prime(n, m, s)
    for x, a, b in zip(s, v, p):
        ra = float(dv.D(n, m, x, backend="mp", dps=30))
        rb = float(dv.D_prime(n, m, x, backend="mp", dps=30))
        assert abs(a - ra) <= TARGET * abs(ra)
        assert abs(b - rb) <= TARGET * abs(rb)


@pytest.mark.parametrize("n,m", [(100, 1), (1, 100), (80, 79), (200, 150), (1, 200), (0.5, 200), (150, 149.7),
                                 (300, 1), (500, 2)])
def test_large_orders(n, m):
    """Includes D > 709 (code review S2) and large near-diagonal orders at small s (N1)."""
    s = np.array([1e-4, 0.5, 1.01, 1.2, 1.5, 2.5, 10, 30, 100, 1e3, 1e5])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        v = dv.D(n, m, s)
    for x, a in zip(s, v):
        ra = float(dv.D(n, m, x, backend="mp", dps=30))
        assert abs(a - ra) <= TARGET * abs(ra)


@pytest.mark.parametrize("n,m", [(2, 1), (3, 1), (1, 3), (0.5, 2), (5, 4.9), (20, 0.5), (0.5, 20)])
def test_regime_seams(n, m):
    """Neighbouring regimes agree at the seams: closed form (or near-diagonal rule) against
    Gauss-Laguerre at s1 = S_SMALL, and Gauss-Laguerre against the asymptotic series at s_asym,
    for D and D' (same s on both sides)."""
    s1 = np.array([dv.S_SMALL])
    if abs(n - m) < dv.NEAR_DIAGONAL:
        left = dv._centred_x_gl(n, m, s1)[0][0]
    else:
        left = dv._D_small(n, m, dv.S_SMALL)
    right = dv._gl_moments(n, m, s1)[0][0]
    assert abs(left - right) <= 5e-12 * abs(right)
    sa = dv.asymptotic_threshold(n, m)
    Dv, mu, lnZ = dv._gl_moments(n, m, np.array([sa]))
    assert abs(Dv[0] - dv.asymptotic_D(n, m, sa)) <= 1e-12 * Dv[0]
    xr = (n - m) * mu - Dv
    p_gl = np.exp(-lnZ) * (Dv - dv.sp_.phi2(xr))
    p_as = dv._asymptotic_D_prime(n, m, np.array([sa]))
    assert abs(p_gl[0] - p_as[0]) <= 5e-11 * abs(p_as[0])


def test_asymptotic_coefficients_exact():
    for (n, m) in [(2, 1), (3, 1), (1, 3), (2.5, 1.3), (10, 3)]:
        c = dv.asymptotic_coeffs(n, m)
        d = mp.mpf(n) - m
        assert c[0] == 0 and abs(c[1]) < mp.mpf(10) ** -25
        assert abs(c[2] - d ** 2 / 2) < mp.mpf(10) ** -25
        assert abs(c[3] - (d ** 2 * (n - 3) - d ** 3 / 3)) < mp.mpf(10) ** -25


@pytest.mark.parametrize("n,m", [(20, 0.5), (0.5, 20), (1, 50), (50, 1), (3, 1)])
def test_asymptotic_series_against_mp(n, m):
    sa = dv.asymptotic_threshold(n, m)
    for f in [1.0, 3.0, 30.0]:
        s = sa * f
        ref = float(dv.D(n, m, s, backend="mp", dps=30))
        assert abs(dv.asymptotic_D(n, m, s) - ref) <= 1e-14 * ref


def test_limits_and_values():
    assert dv.D(3, 1, 0.0) == pytest.approx(1.15242148964, rel=1e-11)
    assert dv.D(2, 1, 0.0) == pytest.approx(1 - float(mp.euler), rel=1e-14)
    assert dv.D(3, 1, np.inf) == 0.0
    assert dv.D_past(3, 1, 0.0) == pytest.approx(math.log(3) + 1 / 3 - 1, rel=1e-14)
    assert dv.D_past(3, 1, np.inf) == pytest.approx(1.15242148964, rel=1e-11)
    assert dv.D_kvl(3, 2, 5, 0.0) == pytest.approx(3 * (math.log(2 / 5) + 5 / 2 - 1), rel=1e-14)
    assert dv.D_kvl(1, 2, 5, 7.3) == pytest.approx(0.583709268126, rel=1e-11)
    # two-term expansion (C6/C19)
    s = 1000.0
    two = 1 / (2 * s ** 2) + (1 * (2 - 3) - 1 / 3) / s ** 3
    assert abs(two - dv.D(2, 1, s)) / dv.D(2, 1, s) == pytest.approx(6.5e-6, rel=0.05)


def test_derivative_at_zero_rule():
    assert dv.D_prime(3, 2, 0.0) == 0.0
    assert dv.D_prime(3, 1, 0.0) == -1.0
    assert dv.D_prime(1, 3, 0.0) == -math.inf
    # the right limits are approached (C23)
    assert dv.D_prime(3, 2, 1e-6) == pytest.approx(-9.9999113e-7, rel=1e-7)
    assert dv.D_prime(3, 1, 1e-6) == pytest.approx(-1.0, rel=1e-5)
    assert dv.D_prime(1, 3, 1e-6) == pytest.approx(-25.476618, rel=1e-7)


def test_derivative_against_finite_difference():
    for (n, m) in [(3, 1), (2, 5), (0.5, 3)]:
        for s in [0.3, 4.0, 60.0]:
            h = 1e-5 * s
            fd = (dv.D(n, m, s + h) - dv.D(n, m, s - h)) / (2 * h)
            assert dv.D_prime(n, m, s) == pytest.approx(fd, rel=1e-6)
            fdp = (dv.D_past(n, m, s + h) - dv.D_past(n, m, s - h)) / (2 * h)
            assert dv.D_past_prime(n, m, s) == pytest.approx(fdp, rel=1e-5, abs=1e-12)


def test_monotone_decreasing_dense_grid():
    """Proposition B: D strictly decreasing, D' < 0 (30 pairs, 200 points, s in [1e-4, 1e4])."""
    s = np.logspace(-4, 4, 200)
    for n in range(1, 7):
        for m in range(1, 7):
            if n == m:
                continue
            v, p = dv.D(n, m, s), dv.D_prime(n, m, s)
            assert np.all(p < 0)
            # non-increasing everywhere; strictly decreasing wherever the change exceeds the
            # double-precision resolution (for min(n, m) >= 2, D is flat to 1e-16 near s = 0)
            dv_ = np.diff(v)
            assert np.all(dv_ <= 4e-16 * v[:-1])
            visible = np.abs(p[:-1] * np.diff(s)) > 1e-13 * v[:-1]
            assert np.all(dv_[visible] < 0)


def test_n_equals_m_and_domain_errors():
    assert dv.D(2, 2, 3.0) == 0.0
    assert np.all(dv.D(2, 2, np.array([0.0, 1.0, np.inf])) == 0.0)
    with pytest.raises(ValueError):
        dv.D(0, 1, 1.0)
    with pytest.raises(ValueError):
        dv.D(1, -2, 1.0)
    with pytest.raises(ValueError):
        dv.D(2, 1, -1.0)
    with pytest.raises(ValueError):
        dv.D_past_prime(2, 1, 0.0)


def test_shapes_preserved():
    s = np.array([[0.5, 2.0], [50.0, 1e5]])
    assert dv.D(3, 1, s).shape == (2, 2)
    assert isinstance(dv.D(3, 1, 2.0), float)
    assert isinstance(dv.D(3, 1, 2.0, backend="mp"), mp.mpf)
    assert len(dv.D(3, 1, [1.0, 2.0], backend="mp")) == 2


@pytest.mark.parametrize("n,m,s", [(0.2, 5, 1e3), (0.2, 5, 1e5), (0.05, 1, 1e5), (0.1, 0.3, 1e3)])
def test_mp_non_integer_orders(n, m, s):
    """Code review S1: the mp backend forms n - m in mp, not in float, so non-integer orders
    whose difference is inexact in binary keep full precision at large s."""
    for f in (dv.D, dv.D_prime):
        a = f(n, m, s, backend="mp", dps=30)
        b = f(n, m, s, backend="mp", dps=60)
        assert abs(a - b) < mp.mpf(10) ** -25 * abs(b)
        assert abs(f(n, m, s) - float(b)) <= 1e-12 * abs(float(b))
    a = dv.D_kvl(0.3, 1, 2, 1e8, backend="mp", dps=30)
    b = dv.D_kvl(0.3, 1, 2, 1e8, backend="mp", dps=60)
    assert abs(a - b) < mp.mpf(10) ** -25 * abs(b)
    # code review round 2, N9: the precision comparison above cannot see float order
    # arithmetic (it is wrong by the same amount at every precision); the float backend can
    assert abs(dv.D_kvl(0.3, 1, 2, 1e8) - float(b)) <= 1e-12 * abs(float(b))


@pytest.mark.parametrize("n,m,s", [(50, 1, 1e-6), (80, 1, 1e-3), (200, 150, 1.0), (200, 150, 1.5)])
def test_past_large_orders_small_s(n, m, s):
    """Code review S3: no overflow in E[ln U | U < s] for large orders at small s."""
    ref = float(dv.D_past(n, m, s, backend="mp", dps=40))
    assert abs(dv.D_past(n, m, s) - ref) <= 1e-12 * ref


def test_mp_past_prime_tiny_s():
    """Code review N4: extra working digits for the 1/s cancellation at small s."""
    for s in ["1e-8", "1e-20", "1e-40"]:
        a = dv.D_past_prime(3, 1, s, backend="mp", dps=30)
        b = dv.D_past_prime(3, 1, s, backend="mp", dps=80)
        assert abs(a - b) < mp.mpf(10) ** -25 * abs(b)
    with pytest.raises(ValueError):
        dv.D_past_prime(3, 1, 0.0, backend="mp")
    with pytest.raises(ValueError):
        dv.D_past_prime(3, 1, -1.0, backend="mp")
    with pytest.raises(ValueError):
        dv.D_kvl(3, 1, 2, -1.0, backend="mp")


@pytest.mark.parametrize("n,m,s", [(1000, 1, 2.5), (1000, 1, 10.0), (1000, 1, 30.0), (250, 1, 2.5)])
def test_large_order_closed_form_fallback(n, m, s):
    """Code review round 2, S5: n >> m with n above about 220 (D > LARGE_D)."""
    ra = float(dv.D(n, m, s, backend="mp", dps=30))
    assert abs(dv.D(n, m, s) - ra) <= TARGET * abs(ra)


@pytest.mark.parametrize("n,m,s", [(300, 299, 20.0), (250, 249, 10.0), (300, 299, 50.0), (300, 1, 10.0)])
def test_large_order_D_prime_bulk(n, m, s):
    """Code review round 2, S5: the D' bulk path uses cond_log_mean_upper, which needs the
    adaptive branch for orders above GL_MAX_ORDER_SPECIAL."""
    ra = float(dv.D_prime(n, m, s, backend="mp", dps=30))
    assert abs(dv.D_prime(n, m, s) - ra) <= 1e-10 * abs(ra)
