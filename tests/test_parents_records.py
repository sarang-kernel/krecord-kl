import math

import mpmath as mp
import numpy as np
import pytest
from scipy import integrate, stats

from krecord_kl import (Exponential, FiniteRange, FromScipy, KRecord, PowerFunction, Uniform, Weibull,
                        power2x)
from krecord_kl import _direct as di

PARENTS = [Exponential(1.5), FiniteRange(2, 3), FiniteRange(1, 2), power2x(), Weibull(2),
           Weibull(0.7, scale=2.0), PowerFunction(0.5, 3.0), Uniform(4.0)]


def _interior(P, num=7):
    hi = P.upper if math.isfinite(P.upper) else 4.0
    return np.linspace(P.lower, hi, num + 2)[1:-1]


@pytest.mark.parametrize("P", PARENTS, ids=lambda p: p.name)
def test_round_trips(P):
    x = _interior(P)
    np.testing.assert_allclose(P.cumhaz_inv(P.cumhaz(x)), x, rtol=1e-12)
    np.testing.assert_allclose(P.neglogcdf_inv(-P.log_cdf(x)), x, rtol=1e-11)
    np.testing.assert_allclose(P.sf(x) + P.cdf(x), 1.0, rtol=1e-14)


@pytest.mark.parametrize("P", PARENTS, ids=lambda p: p.name)
def test_pdf_integrates_and_mp_agrees(P):
    hi = P.upper if math.isfinite(P.upper) else np.inf
    tot = integrate.quad(P.pdf, P.lower, hi, limit=200)[0]
    assert tot == pytest.approx(1.0, abs=1e-8)
    for x in _interior(P, 3):
        assert float(P.mp_log_sf(x)) == pytest.approx(float(P.log_sf(x)), rel=1e-13, abs=1e-15)
        assert float(P.mp_pdf(x)) == pytest.approx(float(P.pdf(x)), rel=1e-13)
        assert float(P.mp_log_cdf(x)) == pytest.approx(float(P.log_cdf(x)), rel=1e-12)


def test_s_of_t_closed_forms():
    """Appendix A table of s(t)."""
    k, t = 2.0, 0.7
    assert Exponential(1.5).s_of_t(t, k) == pytest.approx(k * 1.5 * t)
    assert FiniteRange(2, 3).s_of_t(t, k) == pytest.approx(-k * 2 * math.log(1 - t / 3))
    assert Uniform(3).s_of_t(t, k) == pytest.approx(-k * math.log(1 - t / 3))
    assert Weibull(2).s_of_t(t, k) == pytest.approx(k * t ** 2)
    assert power2x().s_of_t(t, k) == pytest.approx(-k * math.log(1 - t ** 2))


def test_support_ends_and_shapes():
    P = FiniteRange(2, 3)
    assert P.log_sf(3.0) == -np.inf and P.log_sf(-1.0) == 0.0
    assert P.density_shape == "decreasing" and FiniteRange(1, 2).density_shape == "constant"
    assert power2x().density_shape == "increasing" and Weibull(2).density_shape == "neither"
    assert Exponential(1).density_shape == "decreasing"


def test_from_scipy():
    P = FromScipy(stats.expon(scale=1 / 1.5), density_shape="decreasing")
    assert P.s_of_t(0.7, 2) == pytest.approx(Exponential(1.5).s_of_t(0.7, 2), rel=1e-14)
    with pytest.raises(ValueError):
        P.s_of_t(0.7, 2, backend="mp")


@pytest.mark.parametrize("kind", ["upper", "lower"])
@pytest.mark.parametrize("P", [Exponential(1.5), Weibull(2), power2x(), FiniteRange(2, 3)], ids=lambda p: p.name)
def test_record_density_and_sf(P, kind):
    R = KRecord(P, 3, 2, kind=kind)
    hi = P.upper if math.isfinite(P.upper) else np.inf
    assert integrate.quad(R.pdf, P.lower, hi, limit=300)[0] == pytest.approx(1.0, abs=1e-8)
    for x in _interior(P, 3):
        tail = integrate.quad(R.pdf, x, hi, limit=300)[0]
        assert R.sf(x) == pytest.approx(tail, rel=1e-8)
        assert R.hazard(x) == pytest.approx(R.pdf(x) / R.sf(x), rel=1e-10)
        assert R.reverse_hazard(x) == pytest.approx(R.pdf(x) / R.cdf(x), rel=1e-10)


def test_record_hazard_matches_direct():
    P = Exponential(1.5)
    R = KRecord(P, 3, 2)
    for x in [0.2, 0.7, 1.4]:
        assert R.hazard(x) == pytest.approx(float(di.hazard_rec(P, 3, 2, mp.mpf(x))), rel=1e-12)


@pytest.mark.parametrize("kind", ["upper", "lower"])
def test_sampler_gamma_representation(kind):
    """Draws against the record law (1.4)/(1.5) computed independently of the sampler.

    Mapping the draws back to the gamma scale would only invert the sampler's own map
    (panel review A'-N9). Instead the empirical distribution of the draws is compared with
    the CDF obtained by integrating the record density (1.4)/(1.5) in x, which shares no code
    with the gamma representation."""
    R = KRecord(Weibull(2), 3, 2, kind=kind)
    x = R.sample(50000, rng=20261127)
    qs = np.quantile(x, [0.1, 0.3, 0.5, 0.7, 0.9])
    for q in qs:
        F = integrate.quad(lambda u: float(R.pdf(u)), 0.0, float(q), epsabs=1e-13, epsrel=1e-12, limit=200)[0]
        emp = float(np.mean(x <= q))
        se = math.sqrt(F * (1 - F) / x.size)
        assert abs(emp - F) < 5 * se + 1e-12


@pytest.mark.slow
@pytest.mark.parametrize("n,k", [(1, 2), (3, 2), (4, 3)])
def test_definition_simulation_matches_law(n, k):
    """(1.4) and (1.5) against the record definition (C1)."""
    rng = np.random.default_rng(7)
    up = di.simulate_upper_records(lambda g, size: g.exponential(size=size), n, k, 20000, rng)
    lo = di.simulate_lower_records(lambda g, size: g.random(size=size), n, k, 20000, rng)
    assert stats.kstest(k * up, stats.gamma(n).cdf).pvalue > 0.01
    assert stats.kstest(-k * np.log(lo), stats.gamma(n).cdf).pvalue > 0.01


def test_invalid_records():
    with pytest.raises(ValueError):
        KRecord(Exponential(1), 0, 1)
    with pytest.raises(ValueError):
        KRecord(Exponential(1), 1, 1, kind="middle")


# ---------------------------------------------------------------- panel review, round 1
@pytest.mark.parametrize("P", PARENTS, ids=lambda p: p.name)
def test_hazards_against_mp(P):
    """The closed-form and log-space hazards agree with f/Fbar and f/F evaluated in mp."""
    for x in _interior(P):
        xm = mp.mpf(float(x))
        with mp.workdps(40):
            h = P.mp_pdf(xm) / P.mp_sf(xm)
            r = P.mp_pdf(xm) / P.mp_cdf(xm)
        assert P.hazard(x) == pytest.approx(float(h), rel=1e-13)
        assert P.reverse_hazard(x) == pytest.approx(float(r), rel=1e-13)


def test_hazards_far_tail_and_lower_end():
    """B'-F2, C'-F4: the hazards stayed pdf/sf and became nan once Fbar underflowed (s/k > 745);
    C'-F10: at the lower end of the support the right limit is returned."""
    from krecord_kl import residual_kl_derivative

    E = Exponential(1.5)
    assert E.hazard(600.0) == 1.5
    assert Weibull(2).hazard(28.0) == pytest.approx(56.0, rel=1e-15)
    for t in [400.0, 500.0, 600.0]:
        a = residual_kl_derivative(E, 3, 1, 2, t)
        b = float(residual_kl_derivative(E, 3, 1, 2, t, backend="mp", dps=30))
        assert a == pytest.approx(b, rel=1e-12)
    rec = KRecord(E, 3, 2)
    assert math.isfinite(rec.hazard(600.0)) and rec.hazard(600.0) == pytest.approx(3.0, rel=1e-2)
    assert residual_kl_derivative(E, 3, 1, 2, 0.0) == pytest.approx(-3.0, rel=1e-15)
    assert E.hazard(0.0) == 1.5 and FiniteRange(2, 3).hazard(0.0) == pytest.approx(2 / 3)
