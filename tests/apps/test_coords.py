import math

import numpy as np
import pytest
from scipy import optimize, special, stats

from krecord_kl import D, Exponential, Weibull, estimate_residual_kl
from krecord_kl.apps.coords import (coord_from_counts, coord_from_exceedances, coord_from_fit, coord_from_sample,
                                    coord_from_sequences, coord_from_stopping_counts, quantile_from_sample)
from krecord_kl.apps.fitting import bootstrap_fits, fit_parent
from krecord_kl.apps.sequences import CensoredCountError, simulate_record_values, simulate_sequences


@pytest.mark.parametrize("seed", [1, 2, 3])
def test_coord_from_sample_agrees_with_estimate_residual_kl(seed):
    rng = np.random.default_rng(seed)
    x = rng.weibull(1.5, size=150)
    for (n, m, k, t) in [(2, 1, 1, 0.8), (3, 1, 2, 0.5)]:
        c = coord_from_sample(x, t, k, "upper")
        e = estimate_residual_kl(x, n, m, k, t)
        assert abs(c.value - e.s_hat) <= 1e-12 * max(1, e.s_hat)
        assert abs(D(n, m, c.ci_high) - e.ci_low) <= 1e-10 * max(1e-3, e.ci_low)
        assert abs(D(n, m, c.ci_low) - e.ci_high) <= 1e-10 * max(1e-3, e.ci_high)


def test_tie_convention_at_t():
    x = np.array([1.0, 2.0, 2.0, 3.0])
    up = coord_from_sample(x, 2.0, 1, "upper")
    lo = coord_from_sample(x, 2.0, 1, "lower")
    assert up.n_events == 1 and lo.n_events == 3          # upper counts x > t, lower counts x <= t
    assert up.prob + lo.prob == 1.0


def test_phat_zero_and_one():
    x = np.arange(1.0, 11.0)
    c0 = coord_from_sample(x, 20.0, 1, "upper")
    assert c0.value == math.inf and c0.ci_high == math.inf and c0.ci_low > 0
    c1 = coord_from_sample(x, 0.0, 1, "upper")
    assert c1.value == 0.0 and c1.ci_low == 0.0
    l0 = coord_from_sample(x, 0.0, 1, "lower")
    assert l0.value == math.inf and l0.ci_high == math.inf
    l1 = coord_from_sample(x, 20.0, 2, "lower")
    assert l1.value == 0.0 and l1.ci_low == 0.0
    with pytest.raises(ValueError):
        coord_from_sample([1.0, np.nan], 1.0)


@pytest.mark.parametrize("n", [0, 1, 4, 17])
def test_garwood_limits_against_poisson_sums(n):
    c = coord_from_exceedances(n, 1.0, t=1.0)
    if n > 0:
        assert abs(stats.poisson.sf(n - 1, c.ci_low) - 0.025) < 1e-9     # P(N >= n | lo) = a/2
    else:
        assert c.ci_low == 0.0
    assert abs(stats.poisson.cdf(n, c.ci_high) - 0.025) < 1e-9          # P(N <= n | hi) = a/2


def test_negbin_interval_against_direct_root_solution():
    L = np.array([3, 7, 1, 12, 4])
    c = coord_from_counts(L, t=1.0, k=1, kind="lower")
    n, r = int(L.sum()), L.size
    # p_lo: P(at least r successes in n trials | p) = a/2;  p_hi: P(at most r successes in n - 1 trials) ...
    lo = optimize.brentq(lambda p: stats.binom.sf(r - 1, n, p) - 0.025, 1e-12, 1 - 1e-12, xtol=1e-15)
    hi = optimize.brentq(lambda p: stats.binom.cdf(r - 1, n - 1, p) - 0.025, 1e-12, 1 - 1e-12, xtol=1e-15)
    assert abs(c.prob_ci[0] - lo) < 1e-10 and abs(c.prob_ci[1] - hi) < 1e-10
    assert c.method == "negbin-exact" and c.n_events == r and c.exposure == n


def test_stopping_counts_equal_counts():
    rng = np.random.default_rng(5)
    seqs = simulate_sequences(Weibull(3.0), 1, 30, until_passing=0.6, kind="lower", rng=rng)
    a = coord_from_stopping_counts(seqs, 0.6)
    L = [int(q.times[np.argmax(q.values < 0.6)]) for q in seqs]
    b = coord_from_counts(L, 0.6, 1, "lower")
    assert (a.value, a.ci_low, a.ci_high) == (b.value, b.ci_low, b.ci_high)


def test_coord_from_sequences_refuses_fixed_length_with_named_sequence():
    rng = np.random.default_rng(2)
    good = simulate_record_values(Exponential(1), 1, 3, until_passing=2.0, rng=rng)
    bad = simulate_sequences(Exponential(1), 1, 1, n_obs=10, rng=rng)
    with pytest.raises(CensoredCountError, match=r"sequence 3: .*fixed.*use_times=True"):
        coord_from_sequences(good + bad, 1.0)


def test_quantile_ranks_and_none_case():
    x = np.arange(1.0, 101.0)
    q = quantile_from_sample(x, 0.5)
    l_, u_ = q.ranks
    assert l_ == int(stats.binom.ppf(0.025, 100, 0.5)) and u_ == int(stats.binom.ppf(0.975, 100, 0.5)) + 1
    assert q.ci == (x[l_ - 1], x[u_ - 1])
    q2 = quantile_from_sample(x, 0.999)
    assert q2.ci is None and "needs N >=" in q2.note


def test_coord_from_fit_shared_fits_and_failures():
    rng = np.random.default_rng(11)
    x = rng.weibull(2.0, size=80)
    m = fit_parent(x, "weibull")
    fits = bootstrap_fits(m, 60, rng=rng)
    a = coord_from_fit(m, 0.5, 1, "lower", fits=fits)
    b = coord_from_fit(m, 1.2, 2, "upper", fits=fits)
    assert a.ci_low <= a.value <= a.ci_high and b.ci_low <= b.value <= b.ci_high
    assert any("refits failed" in n for n in a.notes)
    assert a.method == "parametric-bootstrap"


def test_coord_from_fit_support_end_rules():
    from scipy import stats as st
    from krecord_kl import FromScipy
    rng = np.random.default_rng(4)
    x = st.genextreme(0.5, loc=1.0, scale=0.3).rvs(size=60, random_state=rng)   # xi = -0.5: finite upper end
    m = fit_parent(x, "gev")
    fits = bootstrap_fits(m, 40, rng=rng)
    far = float(np.max(x)) + 10.0
    up = coord_from_fit(m, far, 1, "upper", fits=fits)
    assert up.value == math.inf and up.ci_low == math.inf
    # xi = +0.5: finite lower end, so a threshold below it gives u = inf in every replicate
    y = st.genextreme(-0.5, loc=1.0, scale=0.3).rvs(size=60, random_state=rng)
    m2 = fit_parent(y, "gev")
    fits2 = bootstrap_fits(m2, 40, rng=rng)
    lo = coord_from_fit(m2, float(np.min(y)) - 10.0, 1, "lower", fits=fits2)
    assert lo.value == math.inf and lo.ci_low == math.inf
    assert any("beyond the fitted end point" in n for n in lo.notes)


@pytest.mark.slow
@pytest.mark.parametrize("R", [5, 50])
def test_pass_t_garwood_coverage(R):
    rng = np.random.default_rng(20261204 + R)
    P = Exponential(1.0)
    t = 1.0
    reps = 2000
    hit = 0
    for _ in range(reps):
        c = coord_from_sequences(simulate_record_values(P, 2, R, until_passing=t, rng=rng), t)
        hit += c.ci_low <= 2.0 <= c.ci_high
    cov = hit / reps
    assert cov >= 0.95 - 3 * math.sqrt(0.95 * 0.05 / reps)


@pytest.mark.slow
def test_fixed_length_coverage_fails():
    from krecord_kl.apps.studies import coverage_study
    rng = np.random.default_rng(20261205)
    r = coverage_study("garwood-fixed", [{"parent": Exponential(1.0), "p": math.exp(-1.0), "R": 50, "k": 2,
                                          "length": 4}], 1000, rng=rng)[0]
    assert r.coverage < 0.8


def test_coordinate_inputs_are_checked():
    from krecord_kl.apps.coords import coord_from_counts, coord_from_sample
    with pytest.raises(ValueError):
        coord_from_sample([1.0, 2.0, 3.0], float("nan"))
    with pytest.raises(ValueError):
        coord_from_counts([3, 4, 5], 1.0, k=1.5)


def test_quantile_sample_size_closed_form_is_the_smallest_valid_size():
    # review finding O19(a): the smallest N with a distribution-free interval was found by a search over N
    # that took minutes for small q; it is now a closed form, checked here against the rank conditions
    a = 0.05

    def valid(n, q):
        lo, hi = int(stats.binom.ppf(a / 2, n, q)), int(stats.binom.ppf(1 - a / 2, n, q)) + 1
        return 1 <= lo and hi <= n
    for q in (0.5, 0.9, 0.99, 0.999, 1e-3, 1e-7):
        res = quantile_from_sample(np.arange(3.0), q)
        n = int(res.note.split(">= ")[1])
        assert valid(n, q) and not valid(n - 1, q)


def test_quantile_without_interval_beyond_double_precision():
    # review finding O25 (round 4): below q of about 1e-16 the integer search walked a floating-point plateau
    # (9 s at 1e-23), and q = 5e-324 raised OverflowError; the closed-form size is now given as 'about'
    import time
    x = np.linspace(1.0, 2.0, 100)
    for q, want in ((1e-23, "about 3.69e+23"), (1e-25, "about 3.69e+25"), (5e-324, "more than 1e308"),
                    (1 - 1e-16, "about 3.32e+16")):
        t0 = time.perf_counter()
        r = quantile_from_sample(x, q)
        assert time.perf_counter() - t0 < 0.5 and r.ci is None and want in r.note


def test_quantile_without_interval_answers_at_once_for_tiny_q():
    # review finding O25: the search for the smallest sample size was driven by binom.ppf, which is not
    # resolved in double precision for q near 0 or 1; at q = 1e-12 it ran for hours
    import re
    import time
    x = np.linspace(1.0, 2.0, 100)
    for q in (1e-9, 1e-12, 1 - 1e-12):
        t0 = time.perf_counter()
        r = quantile_from_sample(x, q)
        assert time.perf_counter() - t0 < 1.0 and r.ci is None
        n = int(re.search(r"needs N >= (\d+)", r.note).group(1))
        la = math.log(0.025)
        ok = lambda m: m * math.log1p(-q) < la and m * math.log(q) <= la
        assert ok(n) and not ok(n - 1)
    # where the binomial quantiles are resolved, the answer is the one they give
    for q, N in ((0.01, 63), (0.001, 50), (0.99, 20)):
        n = int(re.search(r"needs N >= (\d+)", quantile_from_sample(np.arange(1.0, N + 1), q).note).group(1))
        lo, hi = stats.binom.ppf(0.025, n, q), stats.binom.ppf(0.975, n, q) + 1
        assert lo >= 1 and hi <= n
        lo1, hi1 = stats.binom.ppf(0.025, n - 1, q), stats.binom.ppf(0.975, n - 1, q) + 1
        assert not (lo1 >= 1 and hi1 <= n - 1)


def test_record_count_coordinate_flags_tied_records():
    # review finding M34: on rounded data ties among the record values bias the Poisson count
    import warnings
    from krecord_kl.apps.sequences import simulate_sequences

    class _Rounded:                                  # Weibull rounded to 0.1, the parent interface of simulate_sequences
        def rvs(self, size, rng):
            return np.round(1.63 * rng.weibull(5.78, size), 1)
    seqs = simulate_sequences(_Rounded(), 1, 300, until_passing=1.0, kind="lower", rng=np.random.default_rng(3))
    assert sum(q.n_tied for q in seqs) > 0
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        c = coord_from_sequences(seqs, 1.0)
    assert c.method == "poisson (tied records)" and c.notes and any("tied" in str(x.message) for x in w)
    s = coord_from_stopping_counts(seqs, 1.0)
    assert s.method == "negbin-exact" and not s.notes
