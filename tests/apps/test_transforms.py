import math
import warnings

import mpmath as mp
import numpy as np
import pytest
from scipy import special

from krecord_kl import D, D_past, Exponential, Weibull, total_kl
from krecord_kl._direct import H_direct
from krecord_kl.apps.coords import Coordinate, coord_from_exceedances, coord_from_sample
from krecord_kl.apps.transforms import (_grid_image, conditioning_probability, inversion_condition,
                                        lower_residual_kl, measure_from_coord, measure_value, retention_from_coord,
                                        retention_kl, return_period_measure, threshold_sensitivity)

from .checkdata import check_rows

PAIRS = [(2, 1), (1, 2), (3, 1), (1, 3), (3, 2), (2, 3), (6, 5), (5, 6)]


@pytest.mark.parametrize("t", [0.3, 1.0, 2.5])
def test_upper_orientation_against_direct_integration(t):
    P = Exponential(1.3)
    for n, m, k in [(2, 1, 1), (3, 1, 2)]:
        direct = float(H_direct(P, n, m, k, t))
        assert abs(measure_value(n, m, P.s_of_t(t, k), "upper") - direct) <= 1e-10 * max(1, direct)


def _lower_record_kl_direct(rate, n, m, k, t):
    """KL between the laws of the nth and mth lower k-records of Exp(rate), each given X > t, by
    quadrature in x of the lower-record densities k^j (-ln F)^(j-1) F^(k-1) f / Gamma(j)."""
    mp.mp.dps = 30
    a = mp.mpf(rate)
    t = mp.mpf(t)
    nlF = lambda x: -mp.log(-mp.expm1(-a * x))          # -ln F(x), > 0
    F = lambda x: -mp.expm1(-a * x)
    f = lambda x: a * mp.e ** (-a * x)
    dens = lambda j, x: mp.mpf(k) ** j / mp.gamma(j) * nlF(x) ** (j - 1) * F(x) ** (k - 1) * f(x)
    pts = [t, t + 1, t + 5, t + 20, t + 80]
    Zn = mp.quad(lambda x: dens(n, x), pts)
    Zm = mp.quad(lambda x: dens(m, x), pts)
    const = (n - m) * mp.log(k) + mp.loggamma(m) - mp.loggamma(n) - mp.log(Zn) + mp.log(Zm)
    g = lambda x: dens(n, x) / Zn * ((n - m) * mp.log(nlF(x)) + const)
    return float(mp.quad(g, pts))


@pytest.mark.parametrize("t", [0.2, 0.8, 2.0])
def test_lower_orientation_against_direct_integration(t):
    for n, m, k in [(2, 1, 1), (3, 1, 2)]:
        direct = _lower_record_kl_direct(1.0, n, m, k, t)
        assert abs(lower_residual_kl(Exponential(1.0), n, m, k, t) - direct) <= 1e-10 * max(1, direct)


def _claims_kl_direct(i, j, nu, mu_t):
    """KL between the residual laws of the ith and jth largest claims above t, on the V = nu Fbar scale:
    V_j has density g_j(v) on (0, nu); given the claim exceeds t, V_j < mu_t."""
    mp.mp.dps = 30
    gi = lambda v: v ** (i - 1) * mp.e ** (-v) / mp.gamma(i)
    gj = lambda v: v ** (j - 1) * mp.e ** (-v) / mp.gamma(j)
    Zi, Zj = mp.quad(gi, [0, mu_t]), mp.quad(gj, [0, mu_t])
    return float(mp.quad(lambda v: gi(v) / Zi * mp.log((gi(v) / Zi) / (gj(v) / Zj)), [0, mu_t]))


@pytest.mark.parametrize("mu", [0.5, 2.0, 7.0])
def test_poisson_orientation_against_direct_integration(mu):
    for r1, r2 in [(1, 2), (2, 3)]:
        direct = _claims_kl_direct(r1 + 1, r2 + 1, 30.0, mu)
        assert abs(retention_kl(r1, r2, mu) - direct) <= 1e-10 * max(1, direct)


def _coord(kind, lo, v, hi, k=1.0):
    return Coordinate(kind=kind, value=v, ci_low=lo, ci_high=hi, level=0.95, method="known", t=1.0, k=k, prob=0.5,
                      prob_ci=(0.4, 0.6), n_events=None, exposure=None)


@pytest.mark.parametrize("n,m", PAIRS)
def test_endpoint_maps_contain_grid_extremes(n, m):
    for kind, f in (("upper", lambda c: D(n, m, c)), ("lower", lambda c: D_past(n, m, c))):
        for lo, hi in [(0.05, 3.0), (0.5, 40.0), (2.0, math.inf)]:
            est = measure_from_coord(_coord(kind, lo, math.sqrt(lo * min(hi, 1e3)), hi), n, m)
            g_lo, g_hi = _grid_image(f, lo, hi)
            assert est.ci_low <= g_lo + 1e-12 and est.ci_high >= g_hi - 1e-12
            assert abs(est.ci_low - g_lo) <= 1e-12 + 1e-9 * abs(g_lo)
            assert abs(est.ci_high - g_hi) <= 1e-12 + 1e-9 * abs(g_hi)


def test_R5_monotonicity_grid():
    u = np.geomspace(1e-4, 1e3, 60)
    for n, m in PAIRS:
        v = D_past(n, m, u)
        assert np.all(np.diff(v) > -1e-12), (n, m)
        assert abs(v[0] - (math.log(n / m) + m / n - 1)) < 1e-3
        assert abs(v[-1] - total_kl(n, m)) < 1e-9


def test_retention_from_coord_uses_ranks_r_plus_one():
    c = coord_from_exceedances(7, 11.0, t=20.0, n_total=2167)
    a = retention_from_coord(c, 2, 3)
    b = measure_from_coord(c, 3, 4)
    assert (a.value, a.ci_low, a.ci_high) == (b.value, b.ci_low, b.ci_high)
    assert a.cond_prob_n == special.gammainc(3, c.value)
    with pytest.raises(ValueError):
        retention_from_coord(coord_from_sample([1.0, 2.0, 3.0], 2.0), 1, 2)


def test_retention_and_return_period_against_design_checks():
    for r in check_rows("retention_kl"):
        p = r["params"]
        assert abs(retention_kl(int(p["r"]), int(p["r'"]), float(p["mu"])) - float(r["value"])) < 1e-8, r
    for r in check_rows("return_period"):
        p = r["params"]
        v = return_period_measure(int(p["n"]), int(p["m"]), float(p["k"]), float(p["T"]))
        assert abs(v - float(r["value"])) < 1e-8, r


def test_kappa_and_threshold_sensitivity_against_numerical_derivatives():
    P = Weibull(2.0)
    n, m, k, t = 2, 1, 1, 0.9
    s = P.s_of_t(t, k)
    kap = inversion_condition(n, m, s, "upper", k)
    lnh = lambda lnp: math.log(D(n, m, -k * lnp))
    lnp0, h = -s / k, 1e-6
    num = 1 / abs((lnh(lnp0 + h) - lnh(lnp0 - h)) / (2 * h))
    assert abs(kap - num) < 1e-5 * num
    u = P.u_of_t(t, k)
    kl = inversion_condition(n, m, u, "lower", k)
    lnh2 = lambda lnp: math.log(D_past(n, m, -k * lnp))
    num2 = 1 / abs((lnh2(-u / k + h) - lnh2(-u / k - h)) / (2 * h))
    assert abs(kl - num2) < 1e-5 * num2
    dt, rel = threshold_sensitivity(kap, t, P)
    tt = lambda lnh_: float(P.cumhaz_inv(__import__("krecord_kl").invert_D(n, m, math.exp(lnh_)) / k))
    h0 = math.log(D(n, m, s))
    num3 = abs((tt(h0 + 1e-6) - tt(h0 - 1e-6)) / 2e-6)
    assert abs(dt - num3) < 1e-4 * num3 and abs(rel - dt / t) < 1e-15


@pytest.mark.parametrize("kind", ["upper", "lower", "poisson"])
def test_kappa_nan_at_coordinate_ends(kind):
    assert math.isnan(inversion_condition(2, 1, 0.0, kind))
    assert math.isnan(inversion_condition(2, 1, math.inf, kind))


def test_conditioning_probabilities():
    assert conditioning_probability(2, 1.0, "upper") == special.gammaincc(2, 1.0)
    assert conditioning_probability(2, 1.0, "lower") == special.gammainc(2, 1.0)
    assert conditioning_probability(3, math.inf, "upper") == 0.0
