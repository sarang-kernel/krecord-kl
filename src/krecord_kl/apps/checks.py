"""Gates, descriptive record statistics, tie handling and matched parents.

The gate (G1 Mann-Kendall, G2 lag-1 rank autocorrelation, Holm) decides whether a series is
reported as stationary; record statistics are descriptive only. A verdict is "not rejected" or
"rejected", never "confirmed".
"""
from __future__ import annotations

import hashlib
import math
from dataclasses import dataclass, field

import numpy as np
from scipy import optimize, stats

from ..parents import Exponential, FromScipy, Weibull
from .sequences import coordinate_spacings, extract_k_records, record_count_pmf

_LONG = 500                  # series longer than this use asymptotic nulls


@dataclass(frozen=True)
class StatResult:
    name: str
    statistic: float
    p_value: float
    alternative: str
    n: int
    null: str
    details: dict = field(default_factory=dict)


@dataclass(frozen=True)
class GateResult:
    tests: tuple
    adjusted: tuple
    alpha: float
    verdict: str
    notes: tuple = ()

    @property
    def lines(self):
        return [f"{t.name}: statistic {t.statistic:.4g}, p = {t.p_value:.4g}, Holm-adjusted {a:.4g}"
                for t, a in zip(self.tests, self.adjusted)]


def stable_hash(text):
    """First 8 bytes of the SHA-256 of a string, read as an integer."""
    return int.from_bytes(hashlib.sha256(str(text).encode("utf-8")).digest()[:8], "big")


class NullCache:
    """Permutation nulls keyed by (statistic, N, k, B), each seeded from its key, so that results
    do not depend on the order in which series are processed. Used only for untied data."""

    def __init__(self):
        self._store = {}

    def get(self, statistic, N, k, B, make):
        key = (statistic, int(N), None if k is None else int(k), int(B))
        if key not in self._store:
            rng = np.random.default_rng(np.random.SeedSequence(stable_hash(repr(key))))
            self._store[key] = np.asarray(make(rng), dtype=float)
        return self._store[key]

    def __len__(self):
        return len(self._store)


def holm(p_values):
    """Holm step-down adjusted p-values, in the input order."""
    p = np.asarray(p_values, dtype=float)
    m = p.size
    order = np.argsort(p, kind="stable")
    adj = np.empty(m)
    run = 0.0
    for r, i in enumerate(order):
        run = max(run, min(1.0, (m - r) * p[i]))
        adj[i] = run
    return [float(v) for v in adj]


def _tied(x):
    x = np.asarray(x)
    return np.unique(x).size < x.size


def _two_sided(T, null):
    null = np.asarray(null, dtype=float)
    B = null.size
    eps = 1e-12 * max(1.0, abs(T))
    ge = int(np.sum(null >= T - eps))
    le = int(np.sum(null <= T + eps))
    return float(min(1.0, 2 * min((1 + ge) / (B + 1), (1 + le) / (B + 1))))


def _perm_batches(rng, base, B, batch=256):
    N = base.size
    done = 0
    while done < B:
        b = min(batch, B - done)
        idx = np.argsort(rng.random((b, N)), axis=1)
        yield base[idx]
        done += b


# ---------------------------------------------------------------- Mann-Kendall (G1)
def _mk_S(X, A):
    """Kendall's S for each row of X against the time-sign matrix A (A_ij = sign(t_j - t_i))."""
    X = np.atleast_2d(X)
    Dm = np.sign(X[:, None, :] - X[:, :, None])
    return np.einsum("bij,ij->b", Dm, A) / 2.0


def _tie_term(v):
    _, c = np.unique(v, return_counts=True)
    return float(np.sum(c * (c - 1) / 2.0))


def mann_kendall_test(x, time=None, B=9999, *, rng, cache=None):
    """G1: two-sided Mann-Kendall test, Kendall's tau-b between x and time (default 1..N).

    N <= 500: randomisation p-value from B permutations of x (exact under exchangeability, ties
    included); the null is cached when x and time are untied. N > 500: scipy's tie-corrected
    asymptotic null."""
    x = np.asarray(x, dtype=float).ravel()
    N = x.size
    tm = np.arange(1, N + 1, dtype=float) if time is None else np.asarray(time, dtype=float).ravel()
    if tm.size != N or N < 3:
        raise ValueError("x and time need the same length, at least 3")
    if N > _LONG:
        r = stats.kendalltau(x, tm, variant="b", method="asymptotic")
        return StatResult("G1 Mann-Kendall", float(r.statistic), float(r.pvalue), "two-sided", N, "asymptotic",
                          {"tau_b": float(r.statistic)})
    A = np.sign(tm[None, :] - tm[:, None])
    n0 = N * (N - 1) / 2.0
    den = math.sqrt((n0 - _tie_term(x)) * (n0 - _tie_term(tm)))
    S = float(_mk_S(x, A)[0])
    tau = S / den if den > 0 else 0.0
    untied = not _tied(x) and not _tied(tm)
    if untied and cache is not None:
        def make(g):
            base = np.arange(N, dtype=float)
            Au = np.sign(base[None, :] - base[:, None])
            return np.concatenate([_mk_S(Xb, Au) for Xb in _perm_batches(g, base, B)]) / n0
        null = cache.get("mk", N, None, B, make)
        kind = "permutation-cached"
    else:
        null = np.concatenate([_mk_S(Xb, A) for Xb in _perm_batches(rng, x, B)]) / den if den > 0 else np.zeros(B)
        kind = "permutation"
    return StatResult("G1 Mann-Kendall", tau, _two_sided(tau, null), "two-sided", N, kind, {"S": S, "tau_b": tau, "B": B})


# ---------------------------------------------------------------- lag-1 rank autocorrelation (G2)
def _lag1(Rk):
    Rk = np.atleast_2d(Rk)
    a, b = Rk[:, :-1], Rk[:, 1:]
    a = a - a.mean(axis=1, keepdims=True)
    b = b - b.mean(axis=1, keepdims=True)
    den = np.sqrt((a * a).sum(axis=1) * (b * b).sum(axis=1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, (a * b).sum(axis=1) / den, 0.0)


def _lag1_null(x, B, rng, cache, nperm):
    N = x.size
    if not _tied(x) and cache is not None:
        return cache.get("lag1", N, None, nperm,
                         lambda g: np.concatenate([_lag1(Xb) for Xb in _perm_batches(g, np.arange(N, dtype=float), nperm)])), True
    rk = stats.rankdata(x)
    return np.concatenate([_lag1(Xb) for Xb in _perm_batches(rng, rk, nperm)]), False


def lag1_rank_test(x, B=9999, *, rng, cache=None, _null=None):
    """G2: two-sided test of the lag-1 rank autocorrelation, the Pearson correlation of the ranks
    (average ranks for ties) of consecutive observations. N <= 500: randomisation p-value; N > 500:
    normal approximation with mean and variance from 999 permutations."""
    x = np.asarray(x, dtype=float).ravel()
    N = x.size
    if N < 4:
        raise ValueError("at least 4 values are needed")
    r = float(_lag1(stats.rankdata(x))[0])
    if N > _LONG:
        null, cached = _null if _null is not None else _lag1_null(x, B, rng, cache, 999)
        mu, sd = float(np.mean(null)), float(np.std(null, ddof=1))
        z = (r - mu) / sd if sd > 0 else 0.0
        return StatResult("G2 lag-1 rank autocorrelation", r, float(2 * stats.norm.sf(abs(z))), "two-sided", N,
                          "asymptotic", {"z": z, "null_mean": mu, "null_sd": sd})
    null, cached = _null if _null is not None else _lag1_null(x, B, rng, cache, B)
    return StatResult("G2 lag-1 rank autocorrelation", r, _two_sided(r, null), "two-sided", N,
                      "permutation-cached" if cached else "permutation", {"B": B})


def gate(x, time=None, alpha=0.05, B=9999, *, rng, cache=None, extra=(), within_period_orders=0):
    """The primary gate: G1 and, when the order within the series is defined, G2, plus any extra
    tests, in one Holm family. Verdict "rejected" if any adjusted p-value is <= alpha."""
    x = np.asarray(x, dtype=float).ravel()
    tests = [mann_kendall_test(x, time, B, rng=rng, cache=cache)]
    notes = []
    if x.size < 4:
        notes.append("G2 omitted: fewer than 4 observations")
    elif time is None:
        tests.append(lag1_rank_test(x, B, rng=rng, cache=cache))
    else:
        tm = np.asarray(time, dtype=float).ravel()
        _, inv, cnt = np.unique(tm, return_inverse=True, return_counts=True)
        if np.all(cnt[inv] > 1):
            notes.append("G2 omitted: no observation has a time of its own")
        else:
            order = np.argsort(tm, kind="stable")
            xs, ts = x[order], tm[order]
            nperm = 999 if x.size > _LONG else B
            shared = _lag1_null(xs, B, rng, cache, nperm)
            M = int(within_period_orders)
            if M > 0 and _tied(ts):
                best = None
                for _ in range(M):
                    key = ts + rng.random(ts.size) * 0.5 * (np.min(np.diff(np.unique(ts))) if np.unique(ts).size > 1 else 1)
                    o2 = np.argsort(key, kind="stable")
                    res = lag1_rank_test(xs[o2], B, rng=rng, cache=cache, _null=shared)
                    if best is None or res.p_value > best.p_value:
                        best = res
                best = StatResult(best.name, best.statistic, best.p_value, best.alternative, best.n, best.null,
                                  {**best.details, "within_period_orders": M, "rule": "largest p-value over orders"})
                tests.append(best)
            else:
                tests.append(lag1_rank_test(xs, B, rng=rng, cache=cache, _null=shared))
    tests += list(extra)
    adj = holm([t.p_value for t in tests])
    verdict = "rejected" if any(a <= alpha for a in adj) else "not rejected"
    return GateResult(tests=tuple(tests), adjusted=tuple(adj), alpha=float(alpha), verdict=verdict, notes=tuple(notes))


# ---------------------------------------------------------------- record statistics (descriptive)
def _count_records(X, k, ties):
    """Number of upper k-record values in each row of X (vectorised over rows)."""
    X = np.atleast_2d(np.asarray(X, dtype=float))
    b, N = X.shape
    if N < k:
        return np.zeros(b)
    if k == 1:
        M = np.maximum.accumulate(X, axis=1)
        new = X[:, 1:] > M[:, :-1] if ties == "strict" else X[:, 1:] >= M[:, :-1]
        return 1.0 + new.sum(axis=1)
    top = np.sort(X[:, :k], axis=1)          # ascending: column 0 is the kth largest
    cnt = np.ones(b)
    rows = np.arange(b)
    for i in range(k, N):
        v = X[:, i]
        kth = top[:, 0]
        rec = v > kth if ties == "strict" else v >= kth
        if rec.any():
            top[rows[rec], 0] = v[rec]
            top[rec] = np.sort(top[rec], axis=1)
            cnt += rec
    return cnt


def _signed(x, kind, direction):
    y = np.asarray(x, dtype=float).ravel()
    if direction == "backward":
        y = y[::-1]
    elif direction != "forward":
        raise ValueError("direction must be 'forward' or 'backward'")
    if kind == "lower":
        y = -y
    elif kind != "upper":
        raise ValueError("kind must be 'upper' or 'lower'")
    return y


def record_count_test(x, k=1, kind="upper", direction="forward", ties="strict", B=9999, *, rng, cache=None):
    """Number of k-record values (one of the four Foster-Stuart counts), with a two-sided p-value:
    exact Poisson-binomial null for untied x (R2), permutation null with the same tie rule for tied x.
    Descriptive."""
    y = _signed(x, kind, direction)
    N = y.size
    c = float(_count_records(y, int(k), ties)[0])
    from .sequences import expected_record_count, record_count_variance
    det = {"expected": expected_record_count(N, k), "variance": record_count_variance(N, k), "k": int(k),
           "kind": kind, "direction": direction}
    name = f"records {kind} {direction} k={k}"
    if not _tied(y):
        pmf = record_count_pmf(N, k)
        ci = int(round(c))
        p = float(min(1.0, 2 * min(pmf[ci:].sum(), pmf[:ci + 1].sum())))
        return StatResult(name, c, p, "two-sided", N, "exact-untied", det)
    null = np.concatenate([_count_records(Xb, int(k), ties) for Xb in _perm_batches(rng, y, int(B))])
    return StatResult(name, c, _two_sided(c, null), "two-sided", N, "permutation", {**det, "B": int(B)})


def record_count_orders(x, time, k=1, kind="upper", direction="forward", ties="strict", B=9999, M=200, *, rng):
    """record_count_test when observations sharing a time have no known order (claims of one year, of one day).
    Rows are sorted by time and, M times, put in a random order within each group of equal times. The null
    does not depend on the order and is computed once (exact for untied x, B permutations otherwise).
    Statistic: the median count over the M orders; p-value: the largest two-sided p-value over them
    (conservative, as for G2). Descriptive."""
    x = np.asarray(x, dtype=float).ravel()
    t = np.asarray(time, dtype=float).ravel()
    if x.size != t.size:
        raise ValueError("x and time must have the same length")
    N = x.size
    M = max(1, int(M))
    rows = np.vstack([_signed(x[np.lexsort((rng.random(N), t))], kind, direction) for _ in range(M)])
    counts = _count_records(rows, int(k), ties)
    from .sequences import expected_record_count, record_count_variance
    det = {"expected": expected_record_count(N, k), "variance": record_count_variance(N, k), "k": int(k), "kind": kind,
           "direction": direction, "orders": M, "count_min": float(counts.min()), "count_max": float(counts.max())}
    name = f"records {kind} {direction} k={k} (random within-time orders)"
    if not _tied(x):
        pmf = record_count_pmf(N, k)
        ps = [float(min(1.0, 2 * min(pmf[int(round(c)):].sum(), pmf[:int(round(c)) + 1].sum()))) for c in counts]
        null_kind = "exact-untied"
    else:
        null = np.concatenate([_count_records(Xb, int(k), ties) for Xb in _perm_batches(rng, rows[0], int(B))])
        ps = [_two_sided(float(c), null) for c in counts]
        null_kind = "permutation"
        det["B"] = int(B)
    return StatResult(name, float(np.median(counts)), float(max(ps)), "two-sided", N, null_kind, det)


def _trend_stat(X, k, ties):
    X = np.atleast_2d(X)
    uf = _count_records(X, k, ties)
    ub = _count_records(X[:, ::-1], k, ties)
    lf = _count_records(-X, k, ties)
    lb = _count_records(-X[:, ::-1], k, ties)
    return (uf - ub) + (lb - lf)


def record_trend_test(x, k=1, ties="strict", B=9999, *, rng, cache=None):
    """(upper forward - upper backward) + (lower backward - lower forward), with a two-sided
    permutation p-value (cached for untied x). Descriptive."""
    x = np.asarray(x, dtype=float).ravel()
    N = x.size
    T = float(_trend_stat(x, int(k), ties)[0])
    if not _tied(x) and cache is not None:
        null = cache.get(f"record_trend_{ties}", N, k, B, lambda g: np.concatenate(
            [_trend_stat(Xb, int(k), ties) for Xb in _perm_batches(g, np.arange(N, dtype=float), int(B))]))
        kind = "permutation-cached"
    else:
        null = np.concatenate([_trend_stat(Xb, int(k), ties) for Xb in _perm_batches(rng, x, int(B))])
        kind = "permutation"
    return StatResult(f"record trend k={k}", T, _two_sided(T, null), "two-sided", N, kind, {"B": int(B)})


def poisson_dispersion_test(counts, B=9999, *, rng):
    """Dispersion of counts per period: sum (n_i - mean)^2 / mean against its exact conditional
    law given the total (equal-probability multinomial), by B draws. Alternative: overdispersion."""
    n = np.asarray(counts, dtype=float).ravel()
    if n.size < 2 or np.any(n < 0):
        raise ValueError("counts must hold at least 2 non-negative values")
    tot = int(round(n.sum()))
    if tot == 0:
        return StatResult("dispersion", math.nan, 1.0, "greater", int(n.size), "conditional-mc", {"note": "no events"})
    mean = tot / n.size
    T = float(np.sum((n - mean) ** 2) / mean)
    sims = rng.multinomial(tot, np.full(n.size, 1.0 / n.size), size=int(B))
    null = np.sum((sims - mean) ** 2, axis=1) / mean
    p = float((1 + np.sum(null >= T - 1e-12 * max(1.0, T))) / (B + 1))
    return StatResult("dispersion", T, p, "greater", int(n.size), "conditional-mc", {"B": int(B), "total": tot})


def spacing_test(seq, model, B=199, *, rng):
    """Kolmogorov-Smirnov distance of the k = 1 record spacings on the coordinate scale from
    Exp(1) (R1), with a parametric-bootstrap null: series of the same length simulated from the
    fitted model, refitted and recomputed."""
    if seq.k != 1:
        raise ValueError("the spacing test is for k = 1 records")
    sp = coordinate_spacings(seq, model.parent)
    T = float(stats.kstest(sp, "expon").statistic)
    null, failed = [], 0
    for _ in range(int(B)):
        try:
            data = model.sample(rng)
            m = model.refit(data)
            s2 = extract_k_records(data, 1, seq.kind, seq.ties)
            null.append(float(stats.kstest(coordinate_spacings(s2, m.parent), "expon").statistic))
        except Exception:
            failed += 1
    null = np.asarray(null)
    p = float((1 + np.sum(null >= T - 1e-12)) / (null.size + 1))
    return StatResult("spacing KS", T, p, "greater", int(sp.size), "parametric-bootstrap",
                      {"B": int(B), "failed": failed})


def tie_summary(x):
    """Numbers of values, distinct values and tied values; the largest multiplicity; the
    smallest positive gap between distinct values (the resolution)."""
    x = np.asarray(x, dtype=float).ravel()
    u, c = np.unique(x, return_counts=True)
    gaps = np.diff(u)
    return {"n": int(x.size), "distinct": int(u.size), "tied": int(np.sum(c[c > 1])),
            "max_multiplicity": int(c.max()) if c.size else 0,
            "resolution": float(gaps.min()) if gaps.size else math.nan}


def tie_sensitivity(test, x, resolution=None, B=200, *, rng):
    """Reruns a test on data jittered uniformly on +-resolution/2; returns the range of p-values.
    A sensitivity run only."""
    x = np.asarray(x, dtype=float).ravel()
    res = tie_summary(x)["resolution"] if resolution is None else float(resolution)
    if not np.isfinite(res) or res <= 0:
        return {"B": 0, "min": math.nan, "median": math.nan, "max": math.nan, "resolution": res}
    ps = np.array([test(x + rng.uniform(-res / 2, res / 2, size=x.size)).p_value for _ in range(int(B))])
    return {"B": int(B), "min": float(ps.min()), "median": float(np.median(ps)), "max": float(ps.max()),
            "resolution": res}


# ---------------------------------------------------------------- matched parents
def matched_parents(t, p, families, kind="upper", nu=None):
    """One parent per (family, settings) with Fbar(t) = p (upper), F(t) = p (lower) or
    nu Fbar(t) = p (poisson; p is mu and nu is required). The settings fix every parameter but
    the solved one."""
    if kind == "poisson":
        if nu is None or nu <= 0:
            raise ValueError("the poisson kind needs nu > 0")
        sf = p / nu
    elif kind == "upper":
        sf = p
    elif kind == "lower":
        sf = 1.0 - p
    else:
        raise ValueError("kind must be 'upper', 'lower' or 'poisson'")
    if not 0 < sf < 1:
        raise ValueError("the matched probability must lie strictly between 0 and 1")
    t = float(t)
    out = []
    for fam, st in families:
        st = dict(st)
        if fam == "exponential":
            par = Exponential(-math.log(sf) / t)
        elif fam == "weibull":
            c = st["c"]
            par = Weibull(c, t / (-math.log(sf)) ** (1.0 / c))
        elif fam == "lognormal":
            s = st["sigma"]
            mu = math.log(t) - s * stats.norm.isf(sf)
            par = FromScipy(stats.lognorm(s, scale=math.exp(mu)), name="lognormal")
        elif fam == "gamma":
            a = st["a"]
            f = lambda ls: stats.gamma.logsf(t, a, scale=math.exp(ls)) - math.log(sf)
            ls = optimize.brentq(f, math.log(t) - 60, math.log(t) + 60, xtol=1e-14, rtol=1e-15, maxiter=500)
            par = FromScipy(stats.gamma(a, scale=math.exp(ls)), name="gamma")
        elif fam == "gev":
            xi, sg = st["xi"], st["sigma"]
            z = stats.genextreme.isf(sf, -xi)
            par = FromScipy(stats.genextreme(-xi, loc=t - sg * z, scale=sg), name="gev")
        elif fam == "gumbel":
            sg = st["sigma"]
            par = FromScipy(stats.gumbel_r(loc=t - sg * stats.gumbel_r.isf(sf), scale=sg), name="gumbel")
        elif fam == "genpareto":
            xi = st["xi"]
            sg = t / (-math.log(sf)) if abs(xi) < 1e-12 else xi * t / (sf ** (-xi) - 1.0)
            if sg <= 0:
                raise ValueError("genpareto: no positive scale matches this probability")
            par = FromScipy(stats.genpareto(xi, scale=sg), name="genpareto")
        else:
            raise ValueError(f"unknown family {fam!r}")
        out.append((fam, par))
    return out
