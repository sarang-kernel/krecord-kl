import math

import mpmath as mp
import numpy as np
import pytest
from scipy import special, stats

from krecord_kl import D_past, Exponential, FromScipy
from krecord_kl.apps.insurance import (ecomor_payout, ecomor_premium, lcr_payout, period_order_statistics,
                                       simulate_top_claims, year_block_bootstrap)


def test_payouts_on_a_hand_built_portfolio():
    sizes = [5, 3, 9, 1, 4, 7]
    periods = [1, 1, 1, 2, 2, 3]
    labels, top, counts = period_order_statistics(sizes, periods, 2)
    assert labels.tolist() == [1, 2, 3] and counts.tolist() == [3, 2, 1]
    assert ecomor_payout(top, 2).tolist() == [(9 - 3) + (5 - 3), 4 + 1, 7]   # fewer than r + 1: pays all
    assert lcr_payout(top, 2).tolist() == [14, 5, 7]


def test_simulate_top_claims_against_brute_force():
    rng = np.random.default_rng(1)
    nu = 12.0
    top = simulate_top_claims(Exponential(1.0), nu, 2, 20000, rng=rng)
    brute = []
    for _ in range(20000):
        n = rng.poisson(nu)
        if n >= 2:
            brute.append(np.sort(rng.exponential(size=n))[-2])
    x2 = top[:, 1][np.isfinite(top[:, 1])]
    assert stats.ks_2samp(x2, brute).pvalue > 0.001


@pytest.mark.parametrize("seed", [20261201, 20261231])
def test_ecomor_oracle_R7(seed):
    rng = np.random.default_rng(seed)
    top = simulate_top_claims(Exponential(1.0), 30.0, 3, 20000, rng=rng)
    ok = np.isfinite(top[:, 3])
    pay = ecomor_payout(top[ok], 3)
    assert abs(pay.mean() - 3) < 3 * math.sqrt(3 / pay.size)


def test_proposition_E_by_simulation():
    rng = np.random.default_rng(2)
    nu, t = 3.0, math.log(3.0)           # mu = nu Fbar(t) = 1
    top = simulate_top_claims(Exponential(1.0), nu, 2, 60000, rng=rng)
    v_all = nu * np.exp(-top[:, 1][np.isfinite(top[:, 1])])
    assert stats.kstest(v_all, lambda v: special.gammainc(2, v) / special.gammainc(2, nu)).pvalue > 0.001
    sel = top[:, 1] > t
    v = nu * np.exp(-top[sel, 1])
    assert stats.kstest(v, lambda w: special.gammainc(2, w) / special.gammainc(2, 1.0)).pvalue > 0.001


def _kl_order_stats_direct(sf, pdf, nu, i, j, t, upper):
    """Residual KL of X_(i) against X_(j) given each exceeds t, by quadrature in x."""
    mp.mp.dps = 25
    dens = lambda a, x: (nu * sf(x)) ** (a - 1) * mp.e ** (-nu * sf(x)) / mp.gamma(a) * nu * pdf(x)
    Zi = mp.quad(lambda x: dens(i, x), [t, t + 2, upper])
    Zj = mp.quad(lambda x: dens(j, x), [t, t + 2, upper])
    const = mp.loggamma(j) - mp.loggamma(i) - mp.log(Zi) + mp.log(Zj)
    return float(mp.quad(lambda x: dens(i, x) / Zi * ((i - j) * mp.log(nu * sf(x)) + const), [t, t + 2, upper]))


@pytest.mark.parametrize("claims", ["exponential", "pareto"])
def test_proposition_E_by_direct_integration(claims):
    nu, t = 5.0, 1.5
    if claims == "exponential":
        sf, pdf, up = (lambda x: mp.e ** (-x)), (lambda x: mp.e ** (-x)), t + 80
        mu = nu * math.exp(-t)
    else:
        sf, pdf, up = (lambda x: (1 + x) ** -2), (lambda x: 2 * (1 + x) ** -3), mp.inf
        mu = nu * (1 + t) ** -2
    for i, j in [(2, 3), (3, 4)]:
        direct = _kl_order_stats_direct(sf, pdf, nu, i, j, mp.mpf(t), up)
        assert abs(float(D_past(i, j, mu)) - direct) < 1e-9 * max(1, direct)


def test_one_simulation_gives_all_orders_and_heavy_tail_rules():
    rng = np.random.default_rng(3)
    prem = ecomor_premium(Exponential(1.0), 10.0, 4, 2000, xi=0.0, rng=rng)
    assert sorted({(p.r, p.treaty) for p in prem}) == [(r, t) for r in range(1, 5) for t in ("ecomor", "lcr")]
    gp = FromScipy(stats.genpareto(0.6, scale=1.0), name="genpareto")
    p06 = ecomor_premium(gp, 10.0, 2, 2000, xi=0.6, rng=rng)
    assert all(p.sd is None and p.mc_se_mean is None for p in p06)
    p11 = ecomor_premium(FromScipy(stats.genpareto(1.1, scale=1.0)), 10.0, 2, 2000, xi=1.1, rng=rng)
    assert all(math.isnan(p.mean) for p in p11)
    p03 = ecomor_premium(FromScipy(stats.genpareto(0.3, scale=1.0)), 10.0, 2, 2000, xi=0.3, rng=rng)
    assert all("fourth moment" in p.note for p in p03)
    unknown = ecomor_premium(gp, 10.0, 1, 500, rng=rng)
    assert all("unknown" in p.note for p in unknown)


def test_year_block_bootstrap_keeps_whole_periods():
    rng = np.random.default_rng(4)
    sizes = np.arange(1.0, 13.0)
    periods = np.repeat([1, 2, 3, 4], 3)
    for s, p in year_block_bootstrap(sizes, periods, 20, rng=rng):
        for lab in np.unique(p):
            block = s[p == lab]
            assert block.size == 3 and any(np.array_equal(block, sizes[periods == q]) for q in (1, 2, 3, 4))


def test_heavy_tail_rules_use_the_upper_limit_of_xi():
    # review finding M26 and round 3 (S8): each rule applies when xi-hat or the upper limit reaches its
    # boundary, and the notes of every rule that applies are kept
    from scipy import stats as st
    gp = FromScipy(st.genpareto(0.3, scale=1.0))
    rng = np.random.default_rng(4)
    up = ecomor_premium(gp, 10.0, 1, 2000, xi=0.3, xi_upper=0.7, rng=rng)
    assert all(p.sd is None and p.mc_se_mean is None and math.isfinite(p.mean) for p in up)
    assert all("variance may be infinite" in p.note and "fourth moment" in p.note for p in up)
    mean_rule = ecomor_premium(gp, 10.0, 1, 2000, xi=0.3, xi_upper=1.2, rng=rng)
    assert all(math.isnan(p.mean) and "expected payout may be infinite" in p.note for p in mean_rule)
    low = ecomor_premium(gp, 10.0, 1, 2000, xi=0.1, xi_upper=0.3, rng=rng)
    assert all(p.sd is not None and "fourth moment may be infinite" in p.note for p in low)
    same = ecomor_premium(gp, 10.0, 1, 2000, xi=0.1, xi_upper=0.1, rng=rng)
    assert all(p.note == "" and p.sd is not None for p in same)
    with pytest.raises(ValueError):
        ecomor_premium(gp, 10.0, 1, 100, xi=0.3, xi_upper=0.2, rng=rng)
