"""The coordinate layer: one estimated gamma-scale number with its interval.

Kinds: "upper" s = -k ln Fbar(t); "lower" u = -k ln F(t); "poisson" mu = nu Fbar(t). The
reporting template is not a property of a coordinate; the caller that knows where the threshold
came from supplies it.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy import stats

from .sequences import CensoredCountError, count_before_passing, passes

KINDS = ("upper", "lower", "poisson")


@dataclass(frozen=True)
class Coordinate:
    kind: str
    value: float
    ci_low: float
    ci_high: float
    level: float
    method: str
    t: float
    k: float
    prob: float
    prob_ci: tuple
    n_events: int | None
    exposure: float | None
    notes: tuple = ()


@dataclass(frozen=True)
class Quantile:
    q: float
    estimate: float
    ci: tuple | None
    ranks: tuple | None
    level: float
    note: str


__all__ = ["KINDS", "Coordinate", "Quantile", "CensoredCountError", "coord_from_sample", "coord_from_sequences",
           "coord_from_stopping_counts", "coord_from_counts", "coord_from_product_limit", "coord_from_exceedances",
           "coord_value_from_parent", "coord_from_fit", "coord_bootstrap", "quantile_from_sample"]


def _check_level(level):
    if not 0 < level < 1:
        raise ValueError(f"level must lie in (0, 1), got {level!r}")


def _neglog(p, k):
    with np.errstate(divide="ignore"):
        return float(-k * math.log(p)) if p > 0 else math.inf


def _from_prob(kind, p, lo, hi, k, level, method, t, n_events, exposure, notes=()):
    """Coordinate -k ln p with interval [-k ln hi, -k ln lo] (upper or lower kinds)."""
    return Coordinate(kind=kind, value=_neglog(p, k) if p < 1 else 0.0, ci_low=_neglog(hi, k) if hi < 1 else 0.0,
                      ci_high=_neglog(lo, k), level=level, method=method, t=float(t), k=float(k), prob=float(p),
                      prob_ci=(float(lo), float(hi)), n_events=n_events, exposure=exposure, notes=tuple(notes))


def _clopper_pearson(n, N, level):
    ci = stats.binomtest(int(n), int(N)).proportion_ci(confidence_level=level, method="exact")
    return float(ci.low), float(ci.high)


def coord_from_sample(x, t, k=1, kind="upper", level=0.95):
    """Exact (Clopper-Pearson) coordinate from a full sample.

    p = #{x_i > t}/N (upper) or #{x_i <= t}/N (lower)."""
    if kind not in ("upper", "lower"):
        raise ValueError(f"kind must be 'upper' or 'lower', got {kind!r}")
    if not k > 0:
        raise ValueError("k must be positive")
    _check_level(level)
    x = np.asarray(x, dtype=float).ravel()
    if x.size == 0:
        raise ValueError("empty sample")
    if np.isnan(x).any():
        raise ValueError("x contains NaN")
    if not np.isfinite(t):
        raise ValueError("t must be finite")
    N = int(x.size)
    n = int(np.sum(passes(x, t, kind)))   # the tie convention of sequences.passes (review finding M27)
    lo, hi = _clopper_pearson(n, N, level)
    return _from_prob(kind, n / N, lo, hi, k, level, "binomial-exact", t, n, N)


def _poisson_coordinate(n, R, level):
    a = 1 - level
    lo = 0.0 if n == 0 else float(stats.chi2.ppf(a / 2, 2 * n) / 2)
    hi = float(stats.chi2.ppf(1 - a / 2, 2 * n + 2) / 2)
    return n / R, lo / R, hi / R


def coord_from_sequences(seqs, t, level=0.95):
    """Records-only exact coordinate: Garwood interval for the Poisson count of k-record values
    under a declared pass-t stopping rule (R3).

    The Poisson law of the count holds for a continuous parent. When any sequence had tied arrivals (n_tied > 0,
    rounded data), ties among the record values shorten the count and the interval is biased (review finding
    M34): the method is then labelled 'poisson (tied records)' instead of 'poisson-exact', the coordinate carries a
    note, and a warning is issued. coord_from_stopping_counts stays valid on rounded data."""
    _check_level(level)
    seqs = list(seqs)
    if not seqs:
        raise ValueError("no sequences")
    if len({q.k for q in seqs}) != 1 or len({q.kind for q in seqs}) != 1:
        raise ValueError("all sequences must have the same k and kind")
    n = 0
    for j, q in enumerate(seqs):
        try:
            n += count_before_passing(q, t)
        except CensoredCountError as e:
            raise CensoredCountError(f"sequence {j}: {e}") from None
    R = len(seqs)
    k, kind = seqs[0].k, seqs[0].kind
    v, lo, hi = _poisson_coordinate(n, R, level)
    tied = sum(int(getattr(q, "n_tied", 0) or 0) for q in seqs)
    notes, method = (), "poisson-exact"
    if tied:
        method = "poisson (tied records)"
        notes = (f"{tied} tied arrivals among the records: the Poisson law of the record count assumes a continuous "
                 f"parent, and ties shorten the count, so this interval is biased; coord_from_stopping_counts stays "
                 f"valid on rounded data",)
        import warnings
        warnings.warn(notes[0], stacklevel=2)
    return Coordinate(kind=kind, value=v, ci_low=lo, ci_high=hi, level=level, method=method, t=float(t),
                      k=float(k), prob=math.exp(-v / k), prob_ci=(math.exp(-hi / k), math.exp(-lo / k)),
                      n_events=int(n), exposure=float(R), notes=notes)


def coord_from_counts(L, t, k=1, kind="lower", level=0.95):
    """Exact negative-binomial coordinate from stopping counts (design T5).

    L_j is the number of observations until the kth extreme of sequence j first passed t. With
    n = sum L_j trials and r = R k successes the interval for p is
    [Beta^-1(a/2; r, n - r + 1), Beta^-1(1 - a/2; r, n - r)], with upper limit 1 when n = r."""
    if kind not in ("upper", "lower"):
        raise ValueError(f"kind must be 'upper' or 'lower', got {kind!r}")
    _check_level(level)
    if k != int(k) or k < 1:
        raise ValueError("the negative-binomial interval needs an integer k >= 1")
    L = np.asarray(L, dtype=float).ravel()
    if L.size == 0 or np.any(L < k) or np.any(L != np.round(L)):
        raise ValueError("L must hold integer counts, each at least k")
    n = int(L.sum())
    r = int(round(L.size * k))
    a = 1 - level
    lo = float(stats.beta.ppf(a / 2, r, n - r + 1))
    hi = 1.0 if n == r else float(stats.beta.ppf(1 - a / 2, r, n - r))
    return _from_prob(kind, r / n, lo, hi, k, level, "negbin-exact", t, r, float(n))


def coord_from_stopping_counts(seqs, t, level=0.95):
    """Extracts the stopping counts L_j from sequences with times and a pass-t rule covering t,
    and calls coord_from_counts."""
    seqs = list(seqs)
    if not seqs:
        raise ValueError("no sequences")
    if len({q.k for q in seqs}) != 1 or len({q.kind for q in seqs}) != 1:
        raise ValueError("all sequences must have the same k and kind")
    L = []
    for j, q in enumerate(seqs):
        if q.times is None:
            raise ValueError(f"sequence {j} has no record times")
        try:
            count_before_passing(q, t)
        except CensoredCountError as e:
            raise CensoredCountError(f"sequence {j}: {e}") from None
        beyond = passes(q.values, t, q.kind)
        L.append(int(q.times[int(np.argmax(beyond))]))
    return coord_from_counts(L, t, k=seqs[0].k, kind=seqs[0].kind, level=level)


def coord_from_product_limit(sf, t, k=1, kind="lower"):
    """Coordinate from a product-limit step survival function (approximate interval)."""
    if kind not in ("upper", "lower"):
        raise ValueError(f"kind must be 'upper' or 'lower', got {kind!r}")
    s, lo, hi = sf.at(t)
    if kind == "lower":
        p, plo, phi = 1.0 - s, 1.0 - hi, 1.0 - lo
    else:
        p, plo, phi = s, lo, hi
    return _from_prob(kind, p, max(plo, 0.0), min(phi, 1.0), k, sf.level, "product-limit", t, None, None,
                      notes=("approximate (Greenwood, log-log)",))


def coord_from_exceedances(n_exceed, periods, t, n_total=None, level=0.95):
    """Poisson coordinate mu = expected number of claims above t per period: Garwood interval
    divided by the number of periods; with n_total, Fbar(t) among the claims by Clopper-Pearson."""
    _check_level(level)
    n = int(n_exceed)
    Y = float(periods)
    if n < 0 or Y <= 0:
        raise ValueError("n_exceed must be >= 0 and periods > 0")
    v, lo, hi = _poisson_coordinate(n, Y, level)
    notes = ["Poisson model"]
    if n_total is not None:
        p = n / int(n_total)
        plo, phi = _clopper_pearson(n, int(n_total), level)
    else:
        p, plo, phi = math.nan, math.nan, math.nan
        notes.append("Fbar(t) needs n_total")
    return Coordinate(kind="poisson", value=v, ci_low=lo, ci_high=hi, level=level, method="poisson-exact", t=float(t),
                      k=1.0, prob=p, prob_ci=(plo, phi), n_events=n, exposure=Y, notes=tuple(notes))


def coord_value_from_parent(parent, t, k=1, kind="upper", nu=None):
    """The coordinate of a known parent: s_of_t, u_of_t, or nu * sf(t)."""
    if kind == "upper":
        return float(parent.s_of_t(t, k))
    if kind == "lower":
        return float(parent.u_of_t(t, k)) + 0.0
    if kind == "poisson":
        if nu is None:
            raise ValueError("the poisson kind needs nu")
        return float(nu) * float(parent.sf(t))
    raise ValueError(f"kind must be one of {KINDS}, got {kind!r}")


def _prob_of(kind, c, k, nu):
    if kind == "poisson":
        return c / nu
    return math.exp(-c / k) if np.isfinite(c) else 0.0


def coord_from_fit(model, t, k=1, kind="upper", level=0.95, *, fits):
    """Parametric-bootstrap coordinate: point value from model.parent, percentile interval over
    fits.replicates (method "inverted_cdf"). Replicates whose support does not reach t give the
    coordinate at the end of its range (s = inf, u = inf, mu = 0)."""
    _check_level(level)
    nu = model.params.get("nu") if kind == "poisson" else None
    v = coord_value_from_parent(model.parent, t, k, kind, nu)
    reps = np.array([coord_value_from_parent(m.parent, t, k, kind, m.params.get("nu") if kind == "poisson" else None)
                     for m in fits.replicates], dtype=float)
    notes = [f"refits failed: {fits.n_failed}/{fits.n_requested}"]
    if fits.n_requested and fits.n_failed / fits.n_requested > 0.05:
        notes.append("unreliable: more than 5 % of refits failed")
    if reps.size == 0:
        raise ValueError("no converged replicates")
    end = np.isinf(reps) if kind != "poisson" else (reps == 0)
    if end.any():
        notes.append(f"threshold beyond the fitted end point in {int(end.sum())} replicates")
    a = 1 - level
    lo, hi = (float(np.quantile(reps, a / 2, method="inverted_cdf")),
              float(np.quantile(reps, 1 - a / 2, method="inverted_cdf")))
    p = _prob_of(kind, v, k, nu) if kind != "poisson" else float(model.parent.sf(t))
    if kind == "poisson":
        pci = (lo / nu, hi / nu)
    else:
        pci = (_prob_of(kind, hi, k, None), _prob_of(kind, lo, k, None))
    return Coordinate(kind=kind, value=v, ci_low=lo, ci_high=hi, level=level, method="parametric-bootstrap",
                      t=float(t), k=float(k), prob=p, prob_ci=pci, n_events=None, exposure=float(model.n),
                      notes=tuple(notes))


def coord_bootstrap(x, t, k=1, kind="upper", level=0.95, B=999, *, rng):
    """Nonparametric percentile bootstrap of the empirical coordinate (binomial redraws of the
    count); reported only beside the exact interval."""
    base = coord_from_sample(x, t, k, kind, level)
    N = int(base.exposure)
    cnt = rng.binomial(N, base.prob, size=int(B))
    with np.errstate(divide="ignore"):
        reps = np.where(cnt > 0, -k * np.log(np.maximum(cnt, 1) / N), np.inf)
    a = 1 - level
    lo = float(np.quantile(reps, a / 2, method="inverted_cdf"))
    hi = float(np.quantile(reps, 1 - a / 2, method="inverted_cdf"))
    return Coordinate(kind=kind, value=base.value, ci_low=lo, ci_high=hi, level=level,
                      method="nonparametric-bootstrap", t=float(t), k=float(k), prob=base.prob,
                      prob_ci=(math.exp(-hi / k), math.exp(-lo / k)), n_events=base.n_events, exposure=base.exposure,
                      notes=("approximate",))


def _smallest_n(ok, x):
    """Smallest n >= 1 with ok(n), for a condition monotone in n whose boundary lies within a step of x."""
    n = max(1, math.ceil(x))
    while n > 1 and ok(n - 1):
        n -= 1
    while not ok(n):
        n += 1
    return n


def quantile_from_sample(x, q, level=0.95):
    """Sample q-quantile with the distribution-free order-statistic interval [X_(l), X_(u)],
    l = binom.ppf(a/2, N, q), u = binom.ppf(1 - a/2, N, q) + 1; it exists only if 1 <= l and u <= N."""
    _check_level(level)
    if not 0 < q < 1:
        raise ValueError("q must lie in (0, 1)")
    x = np.sort(np.asarray(x, dtype=float).ravel())
    N = x.size
    if N == 0 or np.isnan(x).any():
        raise ValueError("x must be a non-empty sample without NaN")
    est = float(np.quantile(x, q, method="inverted_cdf"))
    a = 1 - level

    def ranks(n):
        return int(stats.binom.ppf(a / 2, n, q)), int(stats.binom.ppf(1 - a / 2, n, q)) + 1
    l_, u_ = ranks(N)
    if 1 <= l_ and u_ <= N:
        return Quantile(q=q, estimate=est, ci=(float(x[l_ - 1]), float(x[u_ - 1])), ranks=(l_, u_), level=level,
                        note=f"distribution-free, ranks {l_} and {u_} of {N}")
    # smallest n with an interval: rank l >= 1 needs (1 - q)^n < a/2, rank u <= n needs q^n <= a/2. Both are
    # decided in log space (review findings O19, O25): binom.ppf is not resolved in double precision for
    # very small q, and a search driven by it ran for hours at q = 1e-12
    la = math.log(a / 2)
    x_l, x_u = la / math.log1p(-q), la / math.log(q)     # float division overflows to inf, without an error
    big = max(x_l, x_u)
    if not big < 2.0 ** 52:
        # beyond 2^52 the conditions cannot be decided integer by integer in double precision, so the closed-form
        # boundary is given as it is (review finding O25); at q = 5e-324 it is infinite
        need = f"about {big:.3g}" if math.isfinite(big) else "more than 1e308"
        return Quantile(q=q, estimate=est, ci=None, ranks=None, level=level,
                        note=f"no distribution-free interval with N = {N}; it needs N of {need}")
    n = max(_smallest_n(lambda m: m * math.log1p(-q) < la, x_l),
            _smallest_n(lambda m: m * math.log(q) <= la, x_u), N + 1)
    return Quantile(q=q, estimate=est, ci=None, ranks=None, level=level,
                    note=f"no distribution-free interval with N = {N}; it needs N >= {n}")
