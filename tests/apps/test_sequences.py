import math

import numpy as np
import pytest
from scipy import stats

from krecord_kl import Exponential, Weibull
from krecord_kl.apps.sequences import (CensoredCountError, count_before_passing, expected_record_count,
                                       extract_k_records, record_count_pmf, record_count_variance,
                                       simulate_record_values, simulate_sequences, coordinate_spacings)

from .checkdata import check_rows


def test_extract_upper_k1_and_survivors():
    s = extract_k_records([3, 1, 4, 1, 5, 9, 2, 6], k=1)
    assert s.values.tolist() == [3, 4, 5, 9]
    assert s.times.tolist() == [1, 3, 5, 6]
    assert s.survivors.tolist() == [1, 1, 0, 2]
    assert s.stopping == ("fixed", None) and s.n_obs == 8


def test_extract_upper_k2_and_k3():
    s = extract_k_records([3, 1, 4, 1, 5, 9, 2, 6], k=2)
    assert s.values.tolist() == [1, 3, 4, 5, 6] and s.times.tolist() == [2, 3, 5, 6, 8]
    s3 = extract_k_records([3, 1, 4, 1, 5, 9, 2, 6], k=3)
    assert s3.values.tolist() == [1, 3, 4, 5] and s3.times.tolist() == [3, 5, 6, 8]   # the tie at obs 4 sets none


def test_extract_lower_strict_and_weak_ties():
    x = [3, 1, 4, 1, 5, 9, 0, 6]
    s = extract_k_records(x, k=1, kind="lower")
    assert s.values.tolist() == [3, 1, 0] and s.n_tied == 1
    w = extract_k_records(x, k=1, kind="lower", ties="weak")
    assert w.values.tolist() == [3, 1, 1, 0]


def test_final_survivor_zero_at_passing_record():
    rng = np.random.default_rng(1)
    for q in simulate_sequences(Weibull(5, 1), 1, 20, until_passing=0.8, kind="lower", rng=rng):
        assert q.survivors[-1] == 0 and q.values[-1] < 0.8 and np.all(q.values[:-1] >= 0.8)
        assert q.n_obs == q.times[-1]


def test_simulated_spacings_and_counts():
    rng = np.random.default_rng(20261201)
    P = Exponential(1.0)
    seqs = simulate_record_values(P, 2, 3000, n_records=6, rng=rng)
    sp = np.concatenate([coordinate_spacings(q, P) for q in seqs])
    assert stats.kstest(sp, "expon").pvalue > 0.001
    seqs = simulate_record_values(P, 2, 4000, until_passing=1.0, rng=rng)
    c = np.array([count_before_passing(q, 1.0) for q in seqs])
    se = math.sqrt(2.0 / c.size)
    assert abs(c.mean() - 2.0) < 4 * se


def test_exactly_one_argument_rules():
    rng = np.random.default_rng(0)
    with pytest.raises(ValueError):
        simulate_record_values(Exponential(1), 1, 1, rng=rng)
    with pytest.raises(ValueError):
        simulate_record_values(Exponential(1), 1, 1, n_records=2, until_passing=1.0, rng=rng)
    with pytest.raises(ValueError):
        simulate_sequences(Exponential(1), 1, 1, rng=rng)
    with pytest.raises(ValueError):
        simulate_sequences(Exponential(1), 1, 1, n_obs=3, until_passing=1.0, rng=rng)


@pytest.mark.parametrize("N,k", [(1, 1), (7, 1), (51, 2), (125, 3), (300, 5)])
def test_record_count_pmf_moments(N, k):
    pmf = record_count_pmf(N, k)
    c = np.arange(pmf.size)
    assert abs(pmf.sum() - 1) < 1e-12
    assert abs((c * pmf).sum() - expected_record_count(N, k)) < 1e-10
    var = ((c - expected_record_count(N, k)) ** 2 * pmf).sum()
    assert abs(var - record_count_variance(N, k)) < 1e-9


def test_record_counts_against_design_checks():
    for r in check_rows("record_count"):
        p = r["params"]
        f = expected_record_count if r["item"] == "mean" else record_count_variance
        assert abs(f(int(p["N"]), int(p["k"])) - float(r["value"])) < 1e-8, r


def test_count_before_passing_refuses_censored_sequences():
    s = extract_k_records([1, 2, 3], 1)
    with pytest.raises(CensoredCountError, match="use_times=True"):
        count_before_passing(s, 2.5)
    rng = np.random.default_rng(3)
    q = simulate_record_values(Exponential(1), 1, 1, n_records=3, rng=rng)[0]
    with pytest.raises(CensoredCountError):
        count_before_passing(q, 1.0)
    q = simulate_record_values(Exponential(1), 1, 1, until_passing=1.0, rng=rng)[0]
    with pytest.raises(CensoredCountError):
        count_before_passing(q, 2.0)      # declared pass level below t
    assert count_before_passing(q, 0.5) >= 0


def test_guard_counterexample_of_R3():
    """k = 1, Fbar(t) = 1/2, fixed length 2: among sequences that passed t, the mean count of
    records at or below t is exactly 1/3, not ln 2."""
    rng = np.random.default_rng(20261201)
    x = rng.exponential(size=(60000, 2))
    t = math.log(2.0)
    counts = []
    for a, b in x:
        s = extract_k_records([a, b], 1)
        if s.values[-1] > t:
            counts.append(int(np.sum(s.values <= t)))
    c = np.asarray(counts)
    assert abs(c.mean() - 1 / 3) < 3 * c.std() / math.sqrt(c.size)


def test_until_passing_is_capped():
    # review finding O19(b): a threshold far in the tail made the record loop run without bound
    with pytest.raises(ValueError, match="max_records"):
        simulate_record_values(Exponential(1.0), 1, 1, until_passing=1e7, rng=np.random.default_rng(0))
    out = simulate_record_values(Exponential(1.0), 1, 2, until_passing=3.0, rng=np.random.default_rng(0))
    assert all(q.values[-1] > 3.0 for q in out)


def test_lower_record_tie_convention_matches_the_sample_coordinate():
    # review finding M27: a lower record value equal to t lies beyond t, as an observation equal to t
    # counts towards F(t) = P(X <= t) in coord_from_sample; the upper kind keeps x > t.
    from krecord_kl.apps.sequences import RecordSequence
    seq = RecordSequence(values=np.array([3.0, 2.0]), times=np.array([1, 4]), survivors=np.array([2, 0]), k=1,
                         kind="lower", n_obs=4, n_exact=4, ties="strict", n_tied=0, stopping=("pass", 2.0))
    assert count_before_passing(seq, 2.0) == 1          # 3 is above t; 2 is at t, so beyond it
    up = RecordSequence(values=np.array([1.0, 2.0, 3.0]), times=np.array([1, 2, 3]), survivors=np.array([0, 0, 0]),
                        k=1, kind="upper", n_obs=3, n_exact=3, ties="strict", n_tied=0, stopping=("pass", 2.0))
    assert count_before_passing(up, 2.0) == 2           # 1 and 2 are at or below t; 3 is beyond
    # discrete data: the simulated lower sequence stops at the first record at or below t0
    from krecord_kl.apps.sequences import simulate_sequences

    class _Discrete:                                    # the parent interface simulate_sequences uses
        def rvs(self, size, rng):
            return rng.integers(1, 6, size=size).astype(float)
    try:
        seqs = simulate_sequences(_Discrete(), 1, 50, until_passing=2.0, kind="lower", rng=np.random.default_rng(1))
    except (AttributeError, TypeError):
        pytest.skip("simulate_sequences needs a library parent")
    assert all(q.values[-1] <= 2.0 and np.all(q.values[:-1] > 2.0) for q in seqs)


def test_one_tie_convention_at_t_for_lower_records():
    # review finding M27: a lower record equal to t has passed t, as x <= t counts as broken in the sample
    from krecord_kl.apps.coords import coord_from_sample
    from krecord_kl.apps.sequences import RecordSequence, passes
    t = 1.0
    assert passes(np.array([1.2, 1.0, 0.9]), t, "lower").tolist() == [False, True, True]
    assert passes(np.array([0.8, 1.0, 1.1]), t, "upper").tolist() == [False, False, True]
    seq = RecordSequence(values=np.array([1.5, 1.2, 1.0]), times=np.array([1, 3, 7]), survivors=np.array([1, 3, 0]),
                         k=1, kind="lower", n_obs=7, n_exact=3, ties="strict", n_tied=0, stopping=("pass", 1.0))
    assert count_before_passing(seq, t) == 2          # 1.5 and 1.2 lie above t; 1.0 has passed it
    c = coord_from_sample(np.array([1.0, 1.0, 1.4, 2.0]), t, 1, "lower")
    assert c.prob == 0.5                              # both values equal to t count as broken
