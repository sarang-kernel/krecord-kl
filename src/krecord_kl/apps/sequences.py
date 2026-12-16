"""Record sequences: extraction from data, simulation, and the record-count law.

Design references: R1 (k-record values form a unit-rate Poisson process on the coordinate
scale), R2 (record times: observation i > k sets a new k-record with probability k/i) and R3
(records-only counts need a declared pass-t stopping rule).
"""
from __future__ import annotations

import heapq
from dataclasses import dataclass

import numpy as np

STOPPING = ("pass", "records", "fixed")
_BLOCK = 4096          # observations drawn per block; fixed, because it fixes how random numbers are used


class CensoredCountError(ValueError):
    """A records-only count was requested from a sequence without a declared pass-t rule."""


@dataclass(frozen=True, eq=False)
class RecordSequence:
    values: np.ndarray                 # k-record values in order of occurrence
    times: np.ndarray | None           # 1-based observation index at which each value became the kth extreme
    survivors: np.ndarray | None       # c_i = times[i+1] - times[i] - 1; last entry = observations after the last record
    k: int
    kind: str                          # "upper" or "lower"
    n_obs: int | None                  # observations seen; None for values-only simulation
    n_exact: int | None                # observations measured exactly
    ties: str                          # "strict" or "weak"
    n_tied: int                        # observations equal to the current kth extreme when they arrived
    stopping: tuple                    # ("pass", t0) | ("records", N) | ("fixed", None)

    def __len__(self):
        return int(self.values.size)


def _check_kind(kind):
    if kind not in ("upper", "lower"):
        raise ValueError(f"kind must be 'upper' or 'lower', got {kind!r}")


def _check_k(k):
    if int(k) != k or k < 1:
        raise ValueError(f"k must be a positive integer, got {k!r}")
    return int(k)


class _Extractor:
    """Incremental k-record extraction (the same rule as extract_k_records)."""

    def __init__(self, k, kind, ties):
        self.k, self.kind, self.ties = k, kind, ties
        self.sign = 1.0 if kind == "upper" else -1.0
        self.heap = []                 # the k most extreme values seen, on the signed scale (min-heap)
        self.i = 0
        self.values, self.times = [], []
        self.n_tied = 0

    def current(self):
        """The current kth extreme on the original scale (None before observation k)."""
        if len(self.heap) < self.k:
            return None
        return self.sign * self.heap[0]

    def push(self, x):
        """Process one observation; returns True if it set a new k-record value."""
        self.i += 1
        y = self.sign * float(x)
        if len(self.heap) < self.k:
            heapq.heappush(self.heap, y)
            if len(self.heap) == self.k:
                self.values.append(self.sign * self.heap[0])
                self.times.append(self.i)
                return True
            return False
        kth = self.heap[0]
        if y == kth:
            self.n_tied += 1
        if y > kth or (y == kth and self.ties == "weak"):
            heapq.heapreplace(self.heap, y)
            self.values.append(self.sign * self.heap[0])
            self.times.append(self.i)
            return True
        return False


def _survivors(times, n_obs):
    t = np.asarray(times, dtype=np.int64)
    if t.size == 0:
        return np.zeros(0, dtype=np.int64)
    nxt = np.append(t[1:], n_obs + 1)
    return nxt - t - 1


def extract_k_records(x, k=1, kind="upper", ties="strict"):
    """k-record values of an observed series (stopping rule ("fixed", None)).

    The k largest (upper) or k smallest (lower) values seen are kept; the first k-record value
    is set at observation k. Under "strict" an observation equal to the current kth extreme does
    not set a record; under "weak" it does."""
    k = _check_k(k)
    _check_kind(kind)
    if ties not in ("strict", "weak"):
        raise ValueError(f"ties must be 'strict' or 'weak', got {ties!r}")
    x = np.asarray(x, dtype=float).ravel()
    if np.isnan(x).any():
        raise ValueError("x contains NaN")
    ex = _Extractor(k, kind, ties)
    for v in x:
        ex.push(v)
    n = int(x.size)
    nrec = len(ex.values)
    return RecordSequence(values=np.asarray(ex.values, dtype=float), times=np.asarray(ex.times, dtype=np.int64),
                          survivors=_survivors(ex.times, n), k=k, kind=kind, n_obs=n,
                          n_exact=(nrec + k - 1) if nrec else min(n, k - 1), ties=ties, n_tied=ex.n_tied,
                          stopping=("fixed", None))


def passes(value, t, kind):
    """Whether a value lies beyond t, the one tie convention of the toolkit (review finding M27).

    Upper: value > t, so that F-bar(t) = P(X > t) counts the values beyond t. Lower: value <= t, so
    that F(t) = P(X <= t) counts them; a fibre that breaks exactly at the proof load t has broken.
    coord_from_sample, coord_from_stopping_counts, count_before_passing and the pass-t stopping rule all
    use this function. Works elementwise on arrays."""
    v = np.asarray(value)
    return v > t if kind == "upper" else v <= t


def simulate_record_values(parent, k, R, *, n_records=None, until_passing=None, kind="upper", rng, max_records=10**6):
    """Record values only, from the Poisson process of R1.

    The values are parent.cumhaz_inv(S_j / k) (upper) or parent.neglogcdf_inv(S_j / k) (lower),
    with S_j the cumulative sums of Exp(1) draws. Exactly one of n_records (stopping
    ("records", N)) and until_passing (stopping ("pass", t0)) must be given. With until_passing, a
    sequence has 1 + Poisson(c0) records, c0 the coordinate of t0; ValueError if c0 exceeds max_records."""
    k = _check_k(k)
    _check_kind(kind)
    if (n_records is None) == (until_passing is None):
        raise ValueError("give exactly one of n_records and until_passing")
    if int(R) != R or R < 1:
        raise ValueError(f"R must be a positive integer, got {R!r}")
    inv = parent.cumhaz_inv if kind == "upper" else parent.neglogcdf_inv
    out = []
    if n_records is not None:
        N = int(n_records)
        if N < 1:
            raise ValueError("n_records must be at least 1")
        S = np.cumsum(rng.exponential(size=(int(R), N)), axis=1)
        for j in range(int(R)):
            out.append(RecordSequence(values=np.asarray(inv(S[j] / k), dtype=float), times=None, survivors=None,
                                      k=k, kind=kind, n_obs=None, n_exact=None, ties="strict", n_tied=0,
                                      stopping=("records", N)))
        return out
    t0 = float(until_passing)
    c0 = parent.s_of_t(t0, k) if kind == "upper" else parent.u_of_t(t0, k)   # coordinate of t0
    if not np.isfinite(c0):
        raise ValueError("until_passing lies beyond the support: the sequence would never stop")
    if c0 > max_records:
        raise ValueError(f"until_passing implies about {c0:.3g} records per sequence, more than max_records = {max_records}")
    for _ in range(int(R)):
        S, total = [], 0.0
        while True:
            total += rng.exponential()
            S.append(total)
            if total > c0:
                break
        vals = np.asarray(inv(np.asarray(S) / k), dtype=float)
        out.append(RecordSequence(values=vals, times=None, survivors=None, k=k, kind=kind, n_obs=None,
                                  n_exact=None, ties="strict", n_tied=0, stopping=("pass", t0)))
    return out


def simulate_sequences(parent, k, R, *, until_passing=None, n_obs=None, kind="upper", rng, max_obs=10**7):
    """Observation-level simulation: draws with parent.rvs in blocks of 4096 and extracts records.

    Exactly one of n_obs (stopping ("fixed", None)) and until_passing (stopping ("pass", t0))
    must be given. A sequence that stops at the record passing t0 has last survivor count 0."""
    k = _check_k(k)
    _check_kind(kind)
    if (n_obs is None) == (until_passing is None):
        raise ValueError("give exactly one of n_obs and until_passing")
    out = []
    for _ in range(int(R)):
        ex = _Extractor(k, kind, "strict")
        if n_obs is not None:
            N = int(n_obs)
            left = N
            while left > 0:
                blk = np.asarray(parent.rvs(_BLOCK, rng), dtype=float)
                for v in blk[:min(left, _BLOCK)]:
                    ex.push(v)
                left -= _BLOCK
            out.append(RecordSequence(values=np.asarray(ex.values, dtype=float),
                                      times=np.asarray(ex.times, dtype=np.int64),
                                      survivors=_survivors(ex.times, N), k=k, kind=kind, n_obs=N,
                                      n_exact=len(ex.values) + k - 1 if ex.values else min(N, k - 1),
                                      ties="strict", n_tied=ex.n_tied, stopping=("fixed", None)))
            continue
        t0 = float(until_passing)
        done = False
        while not done:
            if ex.i >= max_obs:
                raise ValueError(f"max_obs = {max_obs} observations reached before the sequence passed {t0}")
            blk = np.asarray(parent.rvs(_BLOCK, rng), dtype=float)
            for v in blk:
                if ex.push(v) and passes(ex.values[-1], t0, kind):
                    done = True
                    break
        N = ex.i
        out.append(RecordSequence(values=np.asarray(ex.values, dtype=float), times=np.asarray(ex.times, dtype=np.int64),
                                  survivors=_survivors(ex.times, N), k=k, kind=kind, n_obs=N,
                                  n_exact=len(ex.values) + k - 1, ties="strict", n_tied=ex.n_tied,
                                  stopping=("pass", t0)))
    return out


def count_before_passing(seq, t):
    """Number of k-record values at or below t (upper) or above t (lower): the records not beyond t, with
    the tie convention of the sample coordinate (a lower record value equal to t lies beyond t).

    Raises CensoredCountError unless the sequence was run under a declared pass-t rule
    ("pass", t0) with t0 >= t (upper) or t0 <= t (lower): only then is the count Poisson (R3)."""
    rule = seq.stopping
    ok = rule[0] == "pass" and (rule[1] >= t if seq.kind == "upper" else rule[1] <= t)
    if not ok:
        raise CensoredCountError(
            f"sequence with stopping rule {rule!r} (kind {seq.kind}) does not give a Poisson count at t = {t}: "
            "a fixed-length or data-selected sequence is censored, and its record count is biased (design R3). "
            "Use fit_from_records(..., use_times=True) instead, or run the sequences under a declared "
            "('pass', t0) rule that covers t.")
    v = seq.values
    if v.size == 0 or not passes(v[-1], t, seq.kind):
        raise ValueError("malformed sequence: its last record value does not lie beyond t")
    return int(np.sum(~passes(v, t, seq.kind)))


def _check_N(N, k):
    if int(N) != N or N < 0:
        raise ValueError(f"N must be a non-negative integer, got {N!r}")
    return int(N), _check_k(k)


def expected_record_count(N, k=1):
    """E(number of k-record values among N i.i.d. continuous observations) = 1 + sum_{i=k+1}^N k/i."""
    N, k = _check_N(N, k)
    if N < k:
        return 0.0
    i = np.arange(k + 1, N + 1, dtype=float)
    return 1.0 + float(np.sum(k / i))


def record_count_variance(N, k=1):
    """Variance of the number of k-record values: sum_{i=k+1}^N (k/i)(1 - k/i)."""
    N, k = _check_N(N, k)
    if N <= k:
        return 0.0
    q = k / np.arange(k + 1, N + 1, dtype=float)
    return float(np.sum(q * (1 - q)))


def record_count_pmf(N, k=1):
    """Exact Poisson-binomial law of the number of k-record values (R2), by convolution.

    Returns p with p[c] = P(count = c), c = 0, ..., N - k + 1."""
    N, k = _check_N(N, k)
    if N < k:
        return np.array([1.0])
    pmf = np.zeros(N - k + 2)
    pmf[1] = 1.0                       # the first k-record value is set at observation k
    for i in range(k + 1, N + 1):
        q = k / i
        pmf[1:] = pmf[1:] * (1 - q) + pmf[:-1] * q
        pmf[0] *= (1 - q)
    return pmf


def coordinate_spacings(seq, parent):
    """Spacings of the record values on the coordinate scale, the first measured from 0 (R1)."""
    v = np.asarray(seq.values, dtype=float)
    c = parent.s_of_t(v, seq.k) if seq.kind == "upper" else parent.u_of_t(v, seq.k)
    c = np.atleast_1d(np.asarray(c, dtype=float))
    return np.diff(np.concatenate(([0.0], c)))
