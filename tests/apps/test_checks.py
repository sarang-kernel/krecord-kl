import itertools
import math

import numpy as np
import pytest
from scipy import stats

from krecord_kl.apps.checks import (NullCache, _count_records, gate, holm, lag1_rank_test, mann_kendall_test,
                                    matched_parents, poisson_dispersion_test, record_count_test, record_trend_test,
                                    spacing_test, tie_summary, tie_sensitivity)
from krecord_kl.apps.fitting import fit_parent
from krecord_kl.apps.sequences import extract_k_records, record_count_pmf


def test_gate_size_and_power():
    rng = np.random.default_rng(20261201)
    cache = NullCache()
    rej = sum(gate(rng.gumbel(size=100), B=999, rng=rng, cache=cache).verdict == "rejected" for _ in range(2000))
    size = rej / 2000
    assert abs(size - 0.05) < 3 * math.sqrt(0.05 * 0.95 / 2000) + 0.005
    sd = math.pi / math.sqrt(6)
    pw = np.mean([gate(rng.gumbel(size=100) + 0.02 * sd * np.arange(100), B=999, rng=rng, cache=cache).verdict == "rejected"
                  for _ in range(200)])
    assert pw > 0.9


def test_G2_power_against_ar1():
    rng = np.random.default_rng(7)
    cache = NullCache()
    hits = 0
    for _ in range(200):
        e = rng.normal(size=100)
        x = np.empty(100)
        x[0] = e[0]
        for i in range(1, 100):
            x[i] = 0.5 * x[i - 1] + e[i]
        hits += lag1_rank_test(x, 999, rng=rng, cache=cache).p_value <= 0.05
    assert hits / 200 > 0.9


def test_holm():
    assert holm([0.01, 0.04, 0.03]) == pytest.approx([0.03, 0.06, 0.06])
    g = gate(np.random.default_rng(1).gumbel(size=50), B=199, rng=np.random.default_rng(2),
             extra=[record_count_test(np.arange(50.0), rng=np.random.default_rng(3))])
    assert len(g.tests) == 3 and len(g.adjusted) == 3


def test_cached_nulls_independent_of_order_and_equal_fresh_in_law():
    rng = np.random.default_rng(0)
    a, b = rng.normal(size=40), rng.normal(size=60)
    c1, c2 = NullCache(), NullCache()
    p1 = (mann_kendall_test(a, B=999, rng=rng, cache=c1).p_value, mann_kendall_test(b, B=999, rng=rng, cache=c1).p_value)
    p2 = (mann_kendall_test(b, B=999, rng=rng, cache=c2).p_value, mann_kendall_test(a, B=999, rng=rng, cache=c2).p_value)
    assert p1 == (p2[1], p2[0])
    cached = c1.get("mk", 40, None, 999, None)
    fresh = []
    for _ in range(999):
        fresh.append(stats.kendalltau(rng.permutation(40), np.arange(40)).statistic)
    assert stats.ks_2samp(cached, fresh).pvalue > 0.001


def test_no_caching_when_tied():
    cache = NullCache()
    x = np.round(np.random.default_rng(1).normal(size=50), 1)
    r = mann_kendall_test(x, B=199, rng=np.random.default_rng(2), cache=cache)
    assert r.null == "permutation" and len(cache) == 0
    t = np.repeat(np.arange(25), 2)
    r2 = mann_kendall_test(np.random.default_rng(3).normal(size=50), time=t, B=199, rng=np.random.default_rng(4), cache=cache)
    assert r2.null == "permutation" and len(cache) == 0


@pytest.mark.parametrize("k", [1, 2])
def test_record_count_exact_null_by_enumeration(k):
    N = 7
    counts = np.array([_count_records(np.array(p, dtype=float), k, "strict")[0] for p in itertools.permutations(range(N))])
    emp = np.bincount(counts.astype(int), minlength=N - k + 2) / counts.size
    pmf = record_count_pmf(N, k)
    assert np.allclose(emp[:pmf.size], pmf, atol=1e-12)


def test_record_count_permutation_size_on_tied_data():
    rng = np.random.default_rng(9)
    rej = 0
    for _ in range(300):
        x = rng.integers(0, 8, size=40).astype(float)
        rej += record_count_test(x, 1, B=199, rng=rng).p_value <= 0.05
    assert rej / 300 < 0.05 + 3 * math.sqrt(0.05 * 0.95 / 300)


def test_poisson_dispersion_size():
    rng = np.random.default_rng(10)
    rej = sum(poisson_dispersion_test(rng.poisson(5, size=11), B=499, rng=rng).p_value <= 0.05 for _ in range(400))
    assert rej / 400 < 0.05 + 3 * math.sqrt(0.05 * 0.95 / 400)
    od = poisson_dispersion_test(rng.negative_binomial(2, 0.2, size=11), B=999, rng=rng)
    assert od.alternative == "greater"


def test_tie_summary_and_sensitivity():
    s = tie_summary([1.0, 1.0, 2.0, 2.5, 2.5, 2.5])
    assert s == {"n": 6, "distinct": 3, "tied": 5, "max_multiplicity": 3, "resolution": 0.5}
    rng = np.random.default_rng(1)
    x = np.round(rng.normal(size=60), 1)
    out = tie_sensitivity(lambda y: mann_kendall_test(y, B=199, rng=rng, cache=NullCache()), x, B=10, rng=rng)
    assert out["B"] == 10 and out["min"] <= out["median"] <= out["max"]


FAMS = [("exponential", {}), ("weibull", {"c": 2.0}), ("lognormal", {"sigma": 1.0}), ("gamma", {"a": 2.0}),
        ("gev", {"xi": 0.1, "sigma": 0.5}), ("gumbel", {"sigma": 0.5}), ("genpareto", {"xi": 0.3})]


@pytest.mark.parametrize("kind", ["upper", "lower", "poisson"])
def test_matched_parents_hit_the_probability(kind):
    p = 0.3 if kind != "poisson" else 0.9
    out = matched_parents(1.7, p, FAMS, kind=kind, nu=3.0)
    for fam, par in out:
        got = {"upper": float(par.sf(1.7)), "lower": float(par.cdf(1.7)), "poisson": 3.0 * float(par.sf(1.7))}[kind]
        assert abs(got - p) <= 1e-12 * p, fam


@pytest.mark.slow
def test_spacing_test_size():
    rng = np.random.default_rng(20261202)
    from scipy import stats as st
    from krecord_kl import FromScipy
    rej = 0
    for _ in range(60):
        x = st.genextreme(-0.1, loc=10, scale=2).rvs(size=100, random_state=rng)
        m = fit_parent(x, "gev")
        rej += spacing_test(extract_k_records(x, 1), m, B=49, rng=rng).p_value <= 0.05
    assert rej / 60 < 0.05 + 3 * math.sqrt(0.05 * 0.95 / 60)


def test_record_count_orders_distinct_times_equals_plain_test():
    from krecord_kl.apps.checks import record_count_orders, record_count_test
    x = np.random.default_rng(5).normal(size=60)
    t = np.arange(60.0)
    a = record_count_orders(x, t, k=2, M=5, rng=np.random.default_rng(1))
    b = record_count_test(x, k=2, rng=np.random.default_rng(1))
    assert a.statistic == b.statistic and a.p_value == pytest.approx(b.p_value)
    assert a.details["count_min"] == a.details["count_max"]


def test_record_count_orders_ignores_row_order_within_time():
    from krecord_kl.apps.checks import record_count_orders
    g = np.random.default_rng(7)
    x = g.exponential(size=200)
    yr = g.integers(0, 10, size=200).astype(float)
    srt = np.argsort(-x)                         # rows sorted by size, as in a source file
    a = record_count_orders(x, yr, M=50, rng=np.random.default_rng(3))
    b = record_count_orders(x[srt], yr[srt], M=50, rng=np.random.default_rng(3))
    assert abs(a.statistic - b.statistic) <= 1.0
    assert 1 < a.statistic < 20


def test_gate_omits_g2_for_very_short_series():
    from krecord_kl.apps.checks import gate
    g = gate([3.0, 1.0, 2.0], B=99, rng=np.random.default_rng(1))
    assert len(g.tests) == 1 and any("fewer than 4" in n for n in g.notes)
