import math
import warnings

import numpy as np
import pytest

from krecord_kl import (ConditioningWarning, Exponential, FiniteRange, Weibull, estimate_residual_kl, invert_D,
                        past_reverse_hazard_bound, power2x, recover_survival, residual_derivative_bound,
                        residual_hazard_bound)
from krecord_kl import divergence as dv

PARENTS = [Exponential(1.5), FiniteRange(2, 3), power2x(), Weibull(2)]
TS = [0.05, 0.2, 0.5, 0.7, 0.9]


@pytest.mark.parametrize("P", PARENTS, ids=lambda p: p.name)
def test_corrected_bounds_hold_for_every_parent(P):
    for t in TS:
        for (n, m) in [(2, 5), (1, 3), (3, 1), (5, 2), (0.5, 2)]:
            b = residual_hazard_bound(P, n, m, 2, t)
            assert b.holds
            assert b.informative == (n < m)
            if n > m:
                assert b.bound <= 0
            assert residual_derivative_bound(P, n, m, 2, t).holds
            pb = past_reverse_hazard_bound(P, n, m, 2, t)
            assert pb.holds
            if n < m:
                assert pb.bound <= 0


def test_derivative_bound_sharper_for_n_less_than_m():
    P = Exponential(1.5)
    for t in TS:
        a = residual_hazard_bound(P, 2, 5, 2, t)
        b = residual_derivative_bound(P, 2, 5, 2, t)
        assert b.bound < a.bound


def test_derivative_bound_finite_for_very_negative_log_rho():
    """Code review N6: rho - 1 - ln rho is finite when ln rho < -700."""
    b = residual_derivative_bound(Exponential(1), 1, 200, 1, 0.5)
    assert math.isfinite(b.bound) and b.holds
    assert b.bound == pytest.approx(995.3699587572866, rel=1e-12)


def test_review_bound_values():
    P = Exponential(1.5)
    b = residual_hazard_bound(P, 2, 5, 2, 0.2)
    assert b.value == pytest.approx(1.4127573, rel=1e-7) and b.bound == pytest.approx(4.8401325, rel=1e-7)
    b = residual_hazard_bound(P, 2, 5, 2, 1.4)
    assert b.value == pytest.approx(0.20507574, rel=1e-7) and b.bound == pytest.approx(0.89621566, rel=1e-7)


@pytest.mark.parametrize("n,m", [(3, 1), (2, 5), (3, 2), (0.5, 4)])
def test_inversion_round_trip(n, m):
    P = Weibull(2)
    t = np.array([0.1, 0.4, 0.8, 1.5, 2.5])
    s = P.s_of_t(t, 2)
    h = dv.D(n, m, s)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ConditioningWarning)
        rec = recover_survival(h, n, m, 2)
    err = np.abs(rec.sf - P.sf(t)) / P.sf(t)
    assert np.all(err <= 1e-13 * np.maximum(rec.cond, 1.0) + 1e-14)


def test_inversion_domain_and_warning():
    with pytest.raises(ValueError):
        invert_D(2, 2, 0.1)
    with pytest.raises(ValueError):
        invert_D(3, 1, 0.0)
    with pytest.raises(ValueError):
        invert_D(3, 1, 2.0)
    assert invert_D(3, 1, dv.total_kl(3, 1)) == 0.0
    with pytest.warns(ConditioningWarning):
        recover_survival(dv.D(3, 2, np.array([1e-7])), 3, 2, 1)


def test_estimator_point_and_boundaries():
    x = Exponential(1.5).rvs(500, rng=3)
    e = estimate_residual_kl(x, 3, 1, 2, 0.7)
    assert e.ci_low <= e.value <= e.ci_high
    assert e.n_exceed == int(np.sum(x > 0.7))
    e0 = estimate_residual_kl(x, 3, 1, 2, 100.0)
    assert e0.value == 0.0 and math.isnan(e0.se_delta)
    e1 = estimate_residual_kl(x, 3, 1, 2, -1.0)
    assert e1.value == pytest.approx(dv.total_kl(3, 1))
    assert math.isnan(e1.se_delta)                      # p_hat = 1 (code review N8)
    assert math.isnan(estimate_residual_kl(x, 1, 3, 2, -1.0).se_delta)
    with pytest.warns(ConditioningWarning):
        estimate_residual_kl(x, 3, 2, 1, 0.01)


@pytest.mark.slow
def test_estimator_coverage():
    """Exact interval coverage >= 0.95 - 3 MC SE: 2000 seeded replications, Exp(1), N = 200,
    t with Fbar(t) = 0.5."""
    rng = np.random.default_rng(20261127)
    P, t, R = Exponential(1.0), math.log(2), 2000
    H = dv.D(3, 1, 2 * t)
    cover = 0
    for _ in range(R):
        e = estimate_residual_kl(P.rvs(200, rng=rng), 3, 1, 2, t)
        cover += e.ci_low <= H <= e.ci_high
    se = math.sqrt(0.95 * 0.05 / R)
    assert cover / R >= 0.95 - 3 * se


# ---------------------------------------------------------------- panel review, round 1
def test_bounds_far_tail():
    """C'-F5: ln(lambda_n/lambda_m) cancelled to about d/s and the proved inequalities were reported
    as violated from s of about 1e7."""
    E = Exponential(1.0)
    for t in [1e6, 1e7, 1e8, 1e9]:
        for (n, m) in [(3, 1), (1, 3)]:
            b = residual_derivative_bound(E, n, m, 1, t)
            assert b.holds and b.bound > 0
            assert b.bound == pytest.approx(b.value, rel=10.0 / t)
            assert residual_hazard_bound(E, n, m, 1, t).holds


def test_invert_D_near_cap():
    """C'-F9: a root just below s_cap was refused when the x4 widening passed the cap."""
    s = invert_D(10, 10.3, 4.5e-25)
    assert float(dv.D(10, 10.3, s)) == pytest.approx(4.5e-25, rel=1e-12)
    with pytest.raises(ValueError, match="above s_cap"):
        invert_D(10, 10.3, 4.5e-25, s_cap=1e6)


def test_cli_domain_error_exit_status(capsys):
    """C'-F12: a domain error is reported as a message with exit status 2."""
    from krecord_kl.cli import main

    assert main(["kl", "--parent", "finite:2,3", "--n", "3", "--m", "1", "--t", "3"]) == 2
    assert "error" in capsys.readouterr().err


@pytest.mark.parametrize("n,m,k,t", [(18, 17, 1, 1.0), (23, 22, 1, 1.5), (61, 60, 2, 0.5)])
def test_recover_survival_accepts_own_values_near_zero(n, m, k, t):
    """A'-S1: for adjacent orders the library's own D(s) near s = 0 exceeded the double-precision
    H_tot, and recover_survival raised ValueError. Now H_tot is exact and the tolerance is 1e-10;
    the inversion returns s = 0 with a ConditioningWarning (kappa is infinite there)."""
    from krecord_kl import residual_kl

    h = residual_kl(Exponential(1.0), n, m, k, t)
    with pytest.warns(ConditioningWarning):
        rec = recover_survival([h], n, m, k)
    assert rec.s[0] == 0.0 and rec.sf[0] == 1.0 and math.isinf(rec.cond[0])


def test_estimator_rejects_nan():
    """A'-N8: a NaN counted in N but never as x > t."""
    x = np.r_[np.random.default_rng(1).exponential(size=500), np.nan]
    with pytest.raises(ValueError, match="NaN"):
        estimate_residual_kl(x, 3, 1, 2, 0.7)


def test_unknown_backend_and_mp_infinity():
    """A'-N8: an unknown backend name raises; the mp D' at s = inf is 0, as in the float backend."""
    with pytest.raises(ValueError, match="backend"):
        dv.D(3, 1, 1.0, backend="quad")
    assert dv.D_prime(3, 1, math.inf, backend="mp") == 0
