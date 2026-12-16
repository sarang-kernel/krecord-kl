"""Largest-claims treaties: period order statistics, ECOMOR and LCR payouts, an O(r) simulation
of the top claims (design R6, step 4) and premiums with finiteness rules."""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy import stats

from .fitting import period_labels


@dataclass(frozen=True)
class Premium:
    r: int
    treaty: str
    mean: float
    sd: float | None
    median: float
    q90: float
    mc_se_mean: float | None
    mc_se_median: float
    p_fewer: float
    xi: float | None
    note: str
    xi_upper: float | None = None


def period_order_statistics(sizes, periods, r):
    """(labels, top, counts): top is a (Y, r + 1) array of the largest claims of each period in
    decreasing order, NaN where a period has fewer claims."""
    x = np.asarray(sizes, dtype=float).ravel()
    pr = np.asarray(periods).ravel()
    if x.size != pr.size:
        raise ValueError("sizes and periods need the same length")
    labels = period_labels(pr)
    top = np.full((labels.size, r + 1), np.nan)
    counts = np.zeros(labels.size, dtype=int)
    pos = {lab: i for i, lab in enumerate(labels.tolist())}
    groups = {}
    for v, lab in zip(x, pr.tolist()):
        groups.setdefault(lab, []).append(v)
    for lab, vals in groups.items():
        i = pos[lab]
        v = np.sort(np.asarray(vals))[::-1]
        counts[i] = v.size
        top[i, :min(v.size, r + 1)] = v[:r + 1]
    return labels, top, counts


def ecomor_payout(top, r):
    """sum_{i<=r} (X_(i) - X_(r+1)); with fewer than r + 1 claims the retention is 0."""
    t = np.asarray(top, dtype=float)
    lead = np.nansum(t[:, :r], axis=1)
    ret = np.nan_to_num(t[:, r], nan=0.0)
    n_lead = np.sum(np.isfinite(t[:, :r]), axis=1)
    return lead - n_lead * ret


def lcr_payout(top, r):
    """sum_{i<=r} X_(i)."""
    return np.nansum(np.asarray(top, dtype=float)[:, :r], axis=1)


def simulate_top_claims(parent, nu, r, n_periods, *, rng, chunk=50_000):
    """Top r + 1 claims of n_periods periods with Poisson(nu) claims: X_(j) = cumhaz_inv(ln nu - ln G_j)
    while G_j < nu, NaN otherwise; G_j cumulative sums of Exp(1) draws. Chunked."""
    if nu <= 0:
        raise ValueError("nu must be positive")
    out = np.empty((int(n_periods), r + 1))
    i = 0
    while i < n_periods:
        b = min(chunk, n_periods - i)
        G = np.cumsum(rng.exponential(size=(b, r + 1)), axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            X = np.asarray(parent.cumhaz_inv(np.log(nu) - np.log(G)), dtype=float)
        X[G >= nu] = np.nan
        out[i:i + b] = X
        i += b
    return out


def _median_se(v):
    n = v.size
    z = 1.959963984540054
    lo = int(max(0, math.floor(n / 2 - z * math.sqrt(n) / 2)))
    hi = int(min(n - 1, math.ceil(n / 2 + z * math.sqrt(n) / 2)))
    s = np.sort(v)
    return float((s[hi] - s[lo]) / (2 * z))


def ecomor_premium(parent, nu, r_max, n_periods=200_000, xi=None, *, rng, xi_upper=None):
    """One simulation of the top r_max + 1 claims gives every order r <= r_max for both treaties.

    Heavy-tail rules from xi (default: getattr(parent, "xi", None)): xi >= 1, no mean; xi >= 0.5, no
    standard deviation or Monte Carlo SE of the mean; 0.25 <= xi < 0.5, a note. With xi_upper (the upper
    limit of an interval for xi), the same rules also apply when xi_upper reaches 1, 0.5 or 0.25, with a
    note that the moment may be infinite: the rule then does not switch on the point estimate alone. The
    notes of every rule that applies are joined with "; "."""
    if xi is None:
        xi = getattr(parent, "xi", None)
    if xi_upper is not None and xi is not None and not (xi_upper >= xi):
        raise ValueError("xi_upper must not be below xi")
    top = simulate_top_claims(parent, nu, r_max, n_periods, rng=rng)
    out = []
    for r in range(1, r_max + 1):
        for treaty, f in (("ecomor", ecomor_payout), ("lcr", lcr_payout)):
            v = f(top, r)
            note = ""
            mean = float(np.mean(v))
            sd = float(np.std(v, ddof=1))
            se = sd / math.sqrt(v.size)
            if xi is None:
                note = "xi unknown: heavy-tail rules not applied"
            else:
                up = xi if xi_upper is None else xi_upper
                notes = []
                if xi >= 1:
                    mean = math.nan
                    notes.append("infinite expected payout (xi >= 1)")
                elif up >= 1:
                    mean = math.nan
                    notes.append("expected payout may be infinite (upper limit of xi >= 1)")
                if xi >= 0.5:
                    sd, se = None, None
                    if xi < 1:
                        notes.append("infinite variance (xi >= 0.5)")
                elif up >= 0.5:
                    sd, se = None, None
                    if up < 1:
                        notes.append("variance may be infinite (upper limit of xi >= 0.5)")
                if 0.25 <= xi < 0.5:
                    notes.append("Monte Carlo error unstable (infinite fourth moment)")
                elif xi < 0.25 <= up:
                    notes.append("fourth moment may be infinite (upper limit of xi >= 0.25)")
                note = "; ".join(notes)
            out.append(Premium(r=r, treaty=treaty, mean=mean, sd=sd, median=float(np.median(v)),
                               q90=float(np.quantile(v, 0.9)), mc_se_mean=se, mc_se_median=_median_se(v),
                               p_fewer=float(stats.poisson.cdf(r, nu)), xi=None if xi is None else float(xi), note=note,
                               xi_upper=None if xi_upper is None else float(xi_upper)))
    return out


def year_block_bootstrap(sizes, periods, B, *, rng):
    """B data sets made of whole periods drawn with replacement, relabelled 0..Y-1."""
    x = np.asarray(sizes, dtype=float).ravel()
    pr = np.asarray(periods).ravel()
    labels = period_labels(pr)
    groups = {lab: x[pr == lab] for lab in labels.tolist()}
    out = []
    for _ in range(int(B)):
        pick = rng.integers(0, labels.size, size=labels.size)
        sz = [groups[labels[i].item() if hasattr(labels[i], "item") else labels[i]] for i in pick]
        lab = np.repeat(np.arange(labels.size), [g.size for g in sz])
        out.append((np.concatenate(sz) if sz else np.zeros(0), lab))
    return out
