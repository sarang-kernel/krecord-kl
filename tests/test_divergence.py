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
            if s < 10:
                # at s = 60, Dbar' is about 1e-22, far below the rounding noise of the
                # difference quotient (panel review B'-N6); it is checked against mp instead
                fdp = (dv.D_past(n, m, s + h) - dv.D_past(n, m, s - h)) / (2 * h)
                assert dv.D_past_prime(n, m, s) == pytest.approx(fdp, rel=1e-5)
            else:
                ref = float(dv.D_past_prime(n, m, s, backend="mp", dps=30))
                assert dv.D_past_prime(n, m, s) == pytest.approx(ref, rel=1e-10)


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
def test_large_order_D_prime_below_bulk(n, m, s):
    """Code review round 2, S5: D' left of the bulk of large orders (D' about 1e-126 to 1e-245)
    uses the adaptive conditional log-mean above GL_MAX_ORDER_SPECIAL."""
    ra = float(dv.D_prime(n, m, s, backend="mp", dps=30))
    assert abs(dv.D_prime(n, m, s) - ra) <= 1e-10 * abs(ra)


# ---------------------------------------------------------------- panel review, round 1
NEAR_PAIRS = [(5, 4.999), (20, 19.99), (1, 1.001), (150, 149.7), (100, 99.9), (1000, 999), (1000, 1000.01)]


@pytest.mark.parametrize("n,m", NEAR_PAIRS)
def test_total_kl_near_diagonal_and_large_orders(n, m):
    """B'-F1: H_tot = ln Gamma(m) - ln Gamma(n) + d psi(n) cancels near the diagonal and at large
    orders (1.6e-5 for (1000, 1000.01) before the fix); it is used at s = 0 and for Dbar at inf."""
    ref = float(dv.total_kl(n, m, backend="mp", dps=40))
    for v in (dv.total_kl(n, m), dv.D(n, m, 0.0), dv.D_past(n, m, math.inf)):
        assert abs(v - ref) <= 1e-13 * abs(ref)


PAST_NEAR = [(2.0001, 2), (5, 4.999), (0.5, 0.5001), (3, 3.00001), (5, 5.0001), (1, 1.001), (0.25, 0.05),
             (60, 59), (80, 79), (1000, 999)]


@pytest.mark.parametrize("n,m", PAST_NEAR)
def test_past_near_diagonal(n, m):
    """B'-F3, C'-F2: the past measure near the diagonal, at any order (up to 6e-5 before the
    centred form; (60, 59) and (1000, 999) through the cancellation-factor test)."""
    for s in [1e-300, 1e-8, 1e-4, 0.5, 1.0, 2.0, 5.0, 20.0, 100.0, 1e4]:
        ref = float(dv.D_past(n, m, s, backend="mp", dps=40))
        assert abs(dv.D_past(n, m, s) - ref) <= 1e-12 * abs(ref)
        refp = float(dv.D_past_prime(n, m, s, backend="mp", dps=40))
        if abs(refp) > 1e-290:
            assert abs(dv.D_past_prime(n, m, s) - refp) <= 1e-11 * abs(refp)


@pytest.mark.parametrize("n,m,s", [(1000, 1, 900), (500, 400, 450), (200, 150, 180), (300, 1, 250),
                                   (500, 1, 400), (1000, 999, 950), (800, 1, 760)])
def test_past_large_orders_near_bulk(n, m, s):
    """C'-F1: just below the bulk of a large order the algebraic-weight quadrature failed
    (6.7e-7 for (500, 400, 450); ZeroDivisionError for (1000, 1, 900))."""
    ref = float(dv.D_past(n, m, s, backend="mp", dps=30))
    assert abs(dv.D_past(n, m, s) - ref) <= 1e-12 * abs(ref)
    refp = float(dv.D_past_prime(n, m, s, backend="mp", dps=30))
    assert abs(dv.D_past_prime(n, m, s) - refp) <= 1e-11 * abs(refp)


@pytest.mark.parametrize("n,m,svals", [(1000, 999, [900, 990, 1000, 1050]), (2000, 1999, [1800, 2000]),
                                       (500, 499, [450, 500]), (240, 239, [230, 240]), (300, 299, [290, 300]),
                                       (100, 99.5, [95, 100]), (60, 59.75, [57, 60]), (1000, 500, [700, 1000])])
def test_D_prime_bulk_large_near_diagonal(n, m, svals):
    """C'-F3: in the bulk of large near-diagonal orders the closed-form derivative lost about four
    digits (1.1e-8 for (1000, 999) at s = 990); the form is now chosen by its error estimate."""
    for s in svals:
        ref = float(dv.D_prime(n, m, s, backend="mp", dps=30))
        assert abs(float(dv.D_prime(n, m, s)) - ref) <= 1e-11 * abs(ref)


@pytest.mark.parametrize("n,m", [(59.5, 60), (60, 59.75), (45, 46), (50, 49), (30, 29.9), (3, 1), (0.5, 1)])
def test_D_prime_mid_range_below_s_asym(n, m):
    """C'-F3 and code review N2: just below s_asym both forms of D' cancel by a factor of about s
    (1.7e-10 for orders 45-60); from about 0.5 s_asym the differentiated series is used."""
    sa = dv.asymptotic_threshold(n, m)
    for f in [0.3, 0.45, 0.5, 0.55, 0.7, 0.9, 0.999]:
        s = f * sa
        ref = float(dv.D_prime(n, m, s, backend="mp", dps=30))
        assert abs(float(dv.D_prime(n, m, s)) - ref) <= TARGET * abs(ref)


@pytest.mark.parametrize("n,k,l", [(0.5, 1, 1 + 1e-7), (150, 1, 1 + 1e-7), (1.023, 0.929, 0.929011),
                                   (0.327, 8.546, 8.544130), (3, 1000, 1001), (3, 10000, 10001), (0.5, 1, 1.001),
                                   (20, 1, 0.8)])
def test_D_kvl_near_one(n, k, l):
    """C'-F13: the closed form of the k-versus-l measure cancels as eps/(l/k - 1)^2 (4.9e-5 for
    (1.023, 0.929, 0.929011)); where it cancels by more than CANCEL_MAX the centred form is used
    (D48).  The s values 1e-10, 1e-12 and 1e-100 cover the orders below 1 (A'-R2-S2)."""
    for s in [1e-100, 1e-12, 1e-10, 1e-8, 0.0326, 0.5, 1.44, 2.0, 30.0, 1e3, 1e8]:
        ref = float(dv.D_kvl(n, k, l, s, backend="mp", dps=40))
        assert abs(dv.D_kvl(n, k, l, s) - ref) <= 1e-11 * abs(ref)


def test_mp_precision_near_diagonal():
    """B'-N1: guard digits for the eps/d^2 cancellation of the mp closed forms."""
    for f in (dv.D, dv.D_past):
        for s in ["0.5", "1e-4"]:
            a = f(2, 2 + 1e-8, s, backend="mp", dps=30)
            b = f(2, 2 + 1e-8, s, backend="mp", dps=90)
            assert abs(a - b) < mp.mpf(10) ** -29 * abs(b)


@pytest.mark.parametrize("n,m,s", [(1000, 999, 999.0), (1000, 999.75, 1000.0), (3000, 2999, 3000.0),
                                   (3000, 2999.75, 3000.0), (10000, 9999.7, 10000.0)])
def test_D_prime_bulk_very_large_orders(n, m, s):
    """A'-N1: the closed-form derivative in the bulk of very large orders (1.4e-5 at (10000, 9999.7))."""
    ref = float(dv.D_prime(n, m, s, backend="mp", dps=30))
    assert abs(float(dv.D_prime(n, m, s)) - ref) <= 1e-12 * abs(ref)


@pytest.mark.parametrize("a,s", [(1000, 900.0), (1200, 700.0), (2000, 1200.0), (5000, 3000.0)])
def test_past_very_large_orders(a, s):
    """A'-S2: ZeroDivisionError from order 750 and nan from order 1024 in the lower log-mean."""
    ref = float(dv.D_past(a, 1, s, backend="mp", dps=30))
    assert abs(dv.D_past(a, 1, s) - ref) <= 1e-13 * abs(ref)
    refp = float(dv.D_past_prime(a, 1, s, backend="mp", dps=30))
    assert abs(dv.D_past_prime(a, 1, s) - refp) <= 1e-11 * abs(refp)


def test_mp_digits_very_near_diagonal():
    """A'-N3: with |n - m| = 1e-12 the mp D had 17 correct digits at dps = 30."""
    a = dv.D(2, 2 + 1e-12, 0.5, backend="mp", dps=30)
    b = dv.D(2, 2 + 1e-12, 0.5, backend="mp", dps=80)
    assert abs(a - b) < mp.mpf(10) ** -29 * abs(b)


@pytest.mark.parametrize("n", [0.05, 0.1, 0.2, 0.5, 0.8])
def test_D_kvl_fractional_orders_tiny_s(n):
    """Panel round 2, B'-R2-S2: for n < 1 the centred k-versus-l quadrature missed the scales between
    v ~ s and v ~ 1 (7.5e-2 at n = 0.1, s = 1e-12); it now integrates on z = ln v."""
    for l in [1.01, 1.1, 0.8]:
        for s in [1e-300, 1e-30, 1e-12, 1e-10]:
            ref = float(dv.D_kvl(n, 1, l, s, backend="mp", dps=40))
            assert abs(dv.D_kvl(n, 1, l, s) - ref) <= 1e-11 * abs(ref)


@pytest.mark.parametrize("n,k,l", [(3, 5, 6), (3, 10, 11), (3, 5, 4), (20, 4, 5), (0.5, 5, 6)])
def test_D_kvl_moderate_ratio_stays_on_closed_form(n, k, l, monkeypatch):
    """Panel round 2, A'-R2-S4: for l/k = 1.2, 1.1, 0.8 and 1.25 the closed or scaled form cancels
    by less than CANCEL_MAX and is accurate, so the 200-fold slower quadrature is not used."""
    s_vals = [1e-6, 0.1, 1.0, 5.0, 100.0, 1e5]
    refs = [float(dv.D_kvl(n, k, l, s, backend="mp", dps=30)) for s in s_vals]
    monkeypatch.setattr(dv, "_kvl_centred", lambda *a: pytest.fail("centred form used"))
    for s, ref in zip(s_vals, refs):
        assert abs(dv.D_kvl(n, k, l, s) - ref) <= 1e-11 * abs(ref)


@pytest.mark.parametrize("n,m,s", [(0.05, 65, 1e-12), (0.5, 100, 1e-12), (1.0, 100, 1e-8), (0.4193, 443.25, 4e-8),
                                   (0.2, 100, 4e-8), (0.9, 300, 1e-8), (100, 0.5, 1e-12), (0.5, 61, 1e-300)])
def test_large_order_partner_of_small_order_tiny_s(n, m, s):
    """Panel round 2, C'-R2-N1: for a weight of order n <= 1 with a partner above 60, the large-order
    quadrature missed the scales between v ~ s and v ~ 1 (D wrong by 0.30 at (0.05, 65, 1e-12)),
    and D' inherited the error; geometric break points resolve them."""
    for f in (dv.D, dv.D_prime):
        ref = float(f(n, m, s, backend="mp", dps=30))
        assert abs(float(f(n, m, s)) - ref) <= 1e-11 * abs(ref)


@pytest.mark.parametrize("n,m,s", [(1, 1000, 1e-300), (2, 1500, 1e-150), (5, 4000, 1e-60),
                                   (10, 7200, 1e-30), (50, 40000, 1e-8)])
def test_D_past_extreme_order_ratio_no_overflow(n, m, s):
    """Panel round 2, A'-R2-N1: where the past measure exceeds about 709 the centred form
    overflowed (inf and nan); above LARGE_D the closed form is kept."""
    for f in (dv.D_past, dv.D_past_prime):
        ref = float(f(n, m, s, backend="mp", dps=30))
        assert abs(f(n, m, s) - ref) <= 1e-12 * abs(ref)


@pytest.mark.parametrize("n,m", [(59.5, 59.245), (60, 59.75), (58.3, 58.05), (55, 54.75), (50, 49.7)])
def test_small_s_closed_form_cancellation_switch(n, m):
    """Panel round 2, B'-R2-N1: just outside |d| = 0.25 at orders 55-60 the small-s closed form
    cancelled by about 7e5 (1.1e-10); it now switches to the centred rule above CANCEL_MAX."""
    for s in [1e-6, 0.5, 1.0]:
        ref = float(dv.D(n, m, s, backend="mp", dps=30))
        assert abs(float(dv.D(n, m, s)) - ref) <= 1e-12 * abs(ref)
