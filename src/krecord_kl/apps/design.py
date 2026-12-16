"""Design calculations without data: indistinguishability radius (R10), replicate bounds (R8),
thresholds for a target information level (Corollary C), reference tables, efficiency (R9)."""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass

import numpy as np
from scipy import special, stats

from .. import ConditioningWarning, D, invert_D, total_kl
from ..characterization import condition_number
from .transforms import threshold_sensitivity


@dataclass(frozen=True)
class Radius:
    n: float
    m: float
    eps: float
    h_tot_nm: float
    h_tot_mn: float
    s_nm: float
    s_mn: float
    s_two_sided: float
    s_asym: float
    cond_prob_n: float
    cond_prob_m: float
    tv_bound: float
    note: str


@dataclass(frozen=True)
class ReplicateBound:
    n: float
    m: float
    s: float
    alpha: float
    beta: float
    p_n: float
    p_m: float
    values_only: float
    planning_sequences: tuple
    k_indicator: tuple
    sequences_indicator: float
    sequences_all_values: float


@dataclass(frozen=True)
class Threshold:
    h: float
    n: float
    m: float
    k: float
    s_star: float
    p_star: float
    kappa: float
    t_star: float | None
    dt_dlnh: float | None
    note: str


def _x_minus_log1p(x):
    """x - log1p(x) >= 0, without cancellation for small |x| (series below 1e-2)."""
    if abs(x) < 1e-2:
        s, p, sign = 0.0, x * x, 1.0
        for j in range(2, 14):
            s += sign * p / j
            p *= x
            sign = -sign
        return s
    return x - math.log1p(x)


def binary_kl(a, c):
    """b(a || c) = a ln(a/c) + (1 - a) ln((1 - a)/(1 - c)), in nats, for a, c in [0, 1].

    b(a || a) = 0, including a = 0 and a = 1; b(a || c) = inf when c is 0 or 1 and a != c."""
    if not (0 <= a <= 1 and 0 <= c <= 1):
        raise ValueError("need 0 <= a <= 1 and 0 <= c <= 1")
    if a == c:
        return 0.0
    if (c == 0.0 and a > 0) or (c == 1.0 and a < 1):
        return math.inf
    d = c - a
    if 0 < a < 1 and abs(d) < 0.5 * min(a, 1 - a):
        # nearly equal arguments: a g(d/a) + (1 - a) g(-d/(1 - a)) with g(x) = x - log1p(x), two non-negative
        # terms, so the first-order parts no longer cancel (review finding M36)
        return max(0.0, a * _x_minus_log1p(d / a) + (1 - a) * _x_minus_log1p(-d / (1 - a)))
    # a ln(a/c) from the ratio, (1 - a) ln((1 - a)/(1 - c)) with log1p: both stay accurate when a and c
    # are far below 1e-16, where the (c - a) part of the second term matters (review finding O11)
    # Each term is -w log1p(e / w) with e an exact difference: c - a, and (1 - c) - (1 - a) = a - c, where
    # 1 - a and 1 - c are exact for arguments near 1 (Sterbenz); taking the log of a rounded ratio lost up
    # to 4e-4 relative there (review finding M36). A ratio beyond the float range falls back to logs.
    t1 = 0.0
    if a > 0:
        e = (c - a) / a
        if -0.5 < e < math.inf:                 # ratio near 1 or above: log1p is exact enough and in range
            t1 = -a * math.log1p(e)
        else:                                   # c far below a, or a ratio beyond the float range
            t1 = a * (math.log(a) - math.log(c))
    t2 = 0.0
    if a < 1:
        w = 1 - a
        e = (a - c) / w
        t2 = -w * math.log1p(e) if -0.5 < e < math.inf else w * (math.log1p(-a) - math.log1p(-c))
    return max(0.0, float(t1 + t2))


def pinsker_tv_bound(h):
    """Total-variation bound sqrt(h/2) (Pinsker)."""
    if h < 0:
        raise ValueError("h must be non-negative")
    return math.sqrt(h / 2.0)


def _one_sided(n, m, eps):
    ht = float(total_kl(n, m))
    return ht, (0.0 if ht <= eps else float(invert_D(n, m, eps)))


def indistinguishability_radius(n, m, eps):
    """One-sided radii (0 when that direction's H_tot <= eps; invert_D is then not called), the
    two-sided radius, the asymptote |n - m|/sqrt(2 eps), and the conditioning probabilities at the
    two-sided radius."""
    if not eps > 0 or n == m:
        raise ValueError("need eps > 0 and n != m")
    hnm, snm = _one_sided(n, m, eps)
    hmn, smn = _one_sided(m, n, eps)
    s2 = max(snm, smn)
    pn, pm = float(special.gammaincc(n, s2)), float(special.gammaincc(m, s2))
    note = []
    if hnm <= eps:
        note.append(f"radius 0 for ({n:g}, {m:g}): H_tot <= eps")
    if hmn <= eps:
        note.append(f"radius 0 for ({m:g}, {n:g}): H_tot <= eps")
    if min(pn, pm) < 1e-3:
        note.append("a conditioning probability is below 1e-3 at the radius")
    return Radius(n=float(n), m=float(m), eps=float(eps), h_tot_nm=hnm, h_tot_mn=hmn, s_nm=snm, s_mn=smn,
                  s_two_sided=s2, s_asym=abs(n - m) / math.sqrt(2 * eps), cond_prob_n=pn, cond_prob_m=pm,
                  tv_bound=math.sqrt(eps / 2), note="; ".join(note))


def _ratio(num, den):
    return math.inf if den <= 0 else num / den


def replicates_lower_bound(n, m, s, alpha=0.05, beta=0.05):
    """Necessary numbers of replicate units (R8) for the three observation schemes."""
    if not (0 < alpha < 1 and 0 < beta < 1 and alpha + beta < 1):
        raise ValueError("need alpha, beta in (0, 1) with alpha + beta < 1")
    pn, pm = float(special.gammaincc(n, s)), float(special.gammaincc(m, s))
    dnm, dmn = float(D(n, m, s)), float(D(m, n, s))
    b1, b2 = binary_kl(alpha, 1 - beta), binary_kl(beta, 1 - alpha)
    vals = max(_ratio(b1, dnm), _ratio(b2, dmn))
    knm = binary_kl(pn, pm) + pn * dnm
    kmn = binary_kl(pm, pn) + pm * dmn
    seqi = max(_ratio(b1, knm), _ratio(b2, kmn))
    seqa = max(_ratio(b1, float(total_kl(n, m))), _ratio(b2, float(total_kl(m, n))))
    return ReplicateBound(n=float(n), m=float(m), s=float(s), alpha=alpha, beta=beta, p_n=pn, p_m=pm,
                          values_only=vals, planning_sequences=(vals / pn if pn > 0 else math.inf,
                                                                vals / pm if pm > 0 else math.inf),
                          k_indicator=(knm, kmn), sequences_indicator=seqi, sequences_all_values=seqa)


def np_test_size(n, m, s, alpha=0.05, beta=0.05, sims=20000, *, rng, n_max=10**5, chunk=10**6, r_min=None):
    """Smallest number R of residual values (scheme (a) of R8) at which the Neyman-Pearson test of index n
    against index m reaches type I error alpha under n and type II error at most beta under m, by simulation
    (optional item O3 of the applications design).

    On the gamma scale a residual value of the record of index a is G ~ Gamma(a, 1) conditioned on G > s,
    drawn by inversion, G = Q^{-1}(a, U Q(a, s)) with Q the regularized upper incomplete gamma function.
    The likelihood ratio of R values is monotone in T = sum ln G_i (it is a power of prod G_i times a
    constant), so the most powerful test rejects index n when T is on the side of index m. For each R the
    critical value is the alpha-quantile of T under n (the (1 - alpha)-quantile when n < m), estimated from
    `sims` simulated experiments, and the power is the fraction of experiments under m beyond it; R grows
    from the data-processing lower bound of R8 (no test can do with fewer) until the power reaches
    1 - beta, so the result is at least that bound by construction. The answer is a Monte Carlo estimate:
    with 20000 experiments it moved by about 1 between seeds at R near 50, and with 3000 by about 4; all
    R share the same simulated paths, so the first crossing is biased slightly low. Columns are drawn in
    blocks of chunk // sims, so memory stays near 16 * chunk bytes. r_min (default: the bound, rounded
    up) is the smallest R tried; r_min=1 checks the bound instead of assuming it."""
    if not (0 < alpha < 1 and 0 < beta < 1 and alpha + beta < 1):
        raise ValueError("need alpha, beta in (0, 1) with alpha + beta < 1")
    if not (n > 0 and m > 0 and s >= 0) or n == m:
        raise ValueError("need n != m, both positive, and s >= 0")
    sims, n_max, chunk = int(sims), int(n_max), int(chunk)
    if sims < 100:
        raise ValueError("sims must be at least 100")
    lower = replicates_lower_bound(n, m, s, alpha, beta).values_only
    if not math.isfinite(lower):
        raise ValueError("the residual values carry no information at this s (D = 0)")
    r0 = max(1, math.ceil(lower)) if r_min is None else max(1, int(r_min))
    if r0 > n_max:
        raise ValueError(f"the lower bound {lower:.4g} exceeds n_max = {n_max}")
    qn, qm = float(special.gammaincc(n, s)), float(special.gammaincc(m, s))
    if qn <= 0 or qm <= 0:
        raise ValueError("the probability of a residual value underflows at this s")
    sign = 1.0 if n > m else -1.0           # larger T favours the larger index

    def draw(a, q, size):
        u = rng.random(size)
        return sign * np.log(special.gammainccinv(a, u * q))

    tn, tm = np.zeros(sims), np.zeros(sims)
    block = max(1, chunk // sims)
    R = 0
    while R < n_max:
        b = min(block, n_max - R)
        cn = np.cumsum(draw(n, qn, (sims, b)), axis=1) + tn[:, None]
        cm = np.cumsum(draw(m, qm, (sims, b)), axis=1) + tm[:, None]
        for j in range(b):
            if R + j + 1 < r0:
                continue
            c = np.quantile(cn[:, j], alpha, method="inverted_cdf")
            if np.mean(cm[:, j] < c) >= 1.0 - beta:
                return R + j + 1
        tn, tm = cn[:, -1], cm[:, -1]
        R += b
    raise ValueError(f"no R <= n_max = {n_max} reaches power {1 - beta}")


def threshold_for_information(h, n, m, k=1, parent=None):
    """s* = invert_D(n, m, h), p* = exp(-s*/k), kappa = condition_number(n, m, k, s*, h); with a
    parent, t* = parent.cumhaz_inv(s*/k) and dt*/d ln h. Upper residual measure only. Issues
    ConditioningWarning when kappa > 1e6."""
    s = float(invert_D(n, m, h))
    p = math.exp(-s / k)
    kap = float(condition_number(n, m, k, s, h))
    note = []
    if kap > 1e6:
        warnings.warn(f"kappa = {kap:.3g} > 1e6: the threshold is ill conditioned", ConditioningWarning, stacklevel=2)
        note.append("ill conditioned (kappa > 1e6)")
    t_star = dt = None
    if parent is not None:
        t_star = float(parent.cumhaz_inv(s / k))
        dt = threshold_sensitivity(kap, t_star, parent)[0]
    else:
        note.append("no parent: the threshold is the sample quantile at level 1 - p* (Template D)")
    return Threshold(h=float(h), n=float(n), m=float(m), k=float(k), s_star=s, p_star=p, kappa=kap, t_star=t_star,
                     dt_dlnh=dt, note="; ".join(note))


def return_period_table(pairs, k_values, T_values):
    """Data-free rows D_{n,m}(k ln T) with H_tot and both conditioning probabilities."""
    rows = []
    for n, m in pairs:
        for k in k_values:
            for T in T_values:
                s = k * math.log(T)
                rows.append({"n": n, "m": m, "k": k, "T": T, "s": s, "measure": float(D(n, m, s)),
                             "h_tot": float(total_kl(n, m)), "cond_prob_n": float(special.gammaincc(n, s)),
                             "cond_prob_m": float(special.gammaincc(m, s)), "label": "data-free"})
    return rows


def index_offset_table(n_values, j_values, s_values):
    """Log-score penalty D_{n+j,n}(s) of assuming index n when the true index is n + j (Q4.7)."""
    rows = []
    for n in n_values:
        for j in j_values:
            for s in s_values:
                rows.append({"n": n, "j": j, "s": s, "measure": float(D(n + j, n, s)),
                             "h_tot": float(total_kl(n + j, n)), "cond_prob_n": float(special.gammaincc(n + j, s)),
                             "cond_prob_m": float(special.gammaincc(n, s)), "label": "data-free"})
    return rows


def efficiency_table(p_values, k=1):
    """R9 variance ratios at equal numbers of observations: records-only ln(1/p)/(1 - p), and 1
    for the stopping-count design."""
    rows = []
    for p in p_values:
        if not 0 < p < 1:
            raise ValueError("p must lie in (0, 1)")
        rows.append({"p": p, "k": k, "records_only": math.log(1 / p) / (1 - p), "stopping_count": 1.0,
                     "full_sample": 1.0})
    return rows


def tk_isolines(parent, s_levels, k_values):
    """Points of the isolines s = k Lambda(t) in the (t, k) plane: t = parent.cumhaz_inv(s/k)."""
    rows = []
    for s in s_levels:
        for k in k_values:
            rows.append({"s": float(s), "k": float(k), "t": float(parent.cumhaz_inv(s / k))})
    return rows
