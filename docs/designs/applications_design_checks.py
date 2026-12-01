"""Design-phase checks for docs/designs/applications_design.md.

Standard library only (it was run in a control kernel without numpy, scipy or mpmath).
It computes every number that the design document quotes and that is not copied from
an existing repository file, and it validates its own quadrature against reference
values of the repository (tests/data/appendix_a_values.csv and the C15, C21 and C22 rows
of results/verification_results.csv).

Run:  python docs/designs/applications_design_checks.py [--out FILE]
Output: a CSV with columns group, item, params, value, reference, abs_diff, status.
Status rule: deterministic rows pass if abs_diff <= the stated tolerance; simulation rows
carry their Monte Carlo standard error in the params field and pass if |z| <= 3.

Method.  D_{n,m}(s) and Dbar_{n,m}(u) are computed in the centred cumulant form
    D = log1p(E[expm1(Y) - Y]),  Y = -d (X - E X),  X = ln U,  d = n - m,
with U ~ Gamma(n, 1) truncated to (s, inf) for D and to (0, u) for Dbar, by composite
40-point Gauss-Legendre quadrature (upper case in v = U - s, lower case in v = ln(u/U)).
"""
import argparse
import csv
import math
import random
import sys

# ---------------------------------------------------------------- quadrature

def gauss_legendre(n):
    """Nodes and weights on [-1, 1] by Newton iteration on P_n."""
    xs, ws = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = n * (x * p1 - p0) / (x * x - 1.0)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-16:
                break
        xs.append(x)
        ws.append(2.0 / ((1.0 - x * x) * dp * dp))
    return xs, ws


GLX, GLW = gauss_legendre(40)


def _nodes(breaks):
    """Composite rule: list of (v, weight) over consecutive break points."""
    out = []
    for a, b in zip(breaks[:-1], breaks[1:]):
        h, c = 0.5 * (b - a), 0.5 * (b + a)
        for x, w in zip(GLX, GLW):
            out.append((c + h * x, h * w))
    return out


def _centred_kl(nodes, logw, xfun, d):
    """log1p(E[expm1(Y) - Y]) with Y = -d (X - E X) under weights exp(logw(v))."""
    lw = [logw(v) for v, _ in nodes]
    mx = max(lw)
    w = [q * math.exp(l - mx) for (_, q), l in zip(nodes, lw)]
    Z = sum(w)
    xs = [xfun(v) for v, _ in nodes]
    ex = sum(wi * xi for wi, xi in zip(w, xs)) / Z
    acc = 0.0
    for wi, xi in zip(w, xs):
        y = -d * (xi - ex)
        acc += wi * (math.expm1(y) - y)
    return math.log1p(acc / Z)


def digamma(x):
    r = 0.0
    while x < 8.0:
        r -= 1.0 / x
        x += 1.0
    f = 1.0 / (x * x)
    r += math.log(x) - 0.5 / x - f * (1.0 / 12 - f * (1.0 / 120 - f * (1.0 / 252 - f * (1.0 / 240 - f / 132))))
    return r


def H_tot(n, m):
    return math.lgamma(m) - math.lgamma(n) + (n - m) * digamma(n)


def D(n, m, s):
    """Residual KL between Gamma(n,1) and Gamma(m,1) left-truncated at s."""
    d = n - m
    if d == 0:
        return 0.0
    if s == 0:
        return H_tot(n, m)
    V = max(n, 1.0) + 80.0 + 12.0 * math.sqrt(n)
    br = [0.0]
    if s < 1.0:
        j = -48
        while s * 10 ** (j / 8.0) < min(1.0, 0.25):
            br.append(s * 10 ** (j / 8.0))
            j += 1
    v = max(br[-1], 0.0)
    while v < V:
        v = min(V, v + 0.25)
        br.append(v)
    nodes = _nodes(br)
    logw = lambda v: (n - 1) * math.log1p(v / s) - v
    xfun = lambda v: math.log1p(v / s)
    return _centred_kl(nodes, logw, xfun, d)


def Dbar(n, m, u):
    """Past KL between Gamma(n,1) and Gamma(m,1) right-truncated at u (u > 0)."""
    d = n - m
    if d == 0:
        return 0.0
    peak = max(0.0, math.log(u / n))
    V = peak + 90.0 / n + 10.0
    br, v = [0.0], 0.0
    while v < V:
        v = min(V, v + 0.05)
        br.append(v)
    nodes = _nodes(br)
    logw = lambda v: -n * v - u * math.expm1(-v)
    xfun = lambda v: -v
    return _centred_kl(nodes, logw, xfun, d)


def Q_int(n, s):
    """Regularised upper incomplete gamma Gamma(n,s)/Gamma(n) for integer n >= 1."""
    term, tot = 1.0, 1.0
    for j in range(1, n):
        term *= s / j
        tot += term
    return math.exp(-s) * tot


def bisect(f, lo, hi, tol=1e-13, it=400):
    flo = f(lo)
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
        if hi - lo < tol * max(1.0, abs(mid)):
            break
    return 0.5 * (lo + hi)


def invert_D(n, m, h):
    return bisect(lambda s: D(n, m, s) - h, 1e-12, 1e7)


def bin_kl(a, b):
    return a * math.log(a / b) + (1 - a) * math.log((1 - a) / (1 - b))


def pois_cdf(k, mu):
    if k < 0:
        return 0.0
    term = math.exp(-mu)
    tot = term
    for j in range(1, k + 1):
        term *= mu / j
        tot += term
    return min(1.0, tot)


def garwood(N, level=0.95):
    a = 1 - level
    lo = 0.0 if N == 0 else bisect(lambda x: (1 - pois_cdf(N - 1, x)) - a / 2, 1e-12, 10 * N + 50)
    hi = bisect(lambda x: pois_cdf(N, x) - a / 2, 1e-12, 10 * N + 50)
    return lo, hi


def expected_k_records(N, k):
    if N < k:
        return 0.0, 0.0
    mean = 1.0 + sum(k / i for i in range(k + 1, N + 1))
    var = sum((k / i) * (1 - k / i) for i in range(k + 1, N + 1))
    return mean, var

# ---------------------------------------------------------------- simulations

def sim_krecord_count_below(rng, k, t, R):
    """Exp(1) parent: run until the running kth largest exceeds t; count k-record values <= t."""
    counts = []
    for _ in range(R):
        top = sorted(rng.expovariate(1.0) for _ in range(k))  # ascending; top[0] = kth largest
        c = 1 if top[0] <= t else 0
        while top[0] <= t:
            x = rng.expovariate(1.0)
            if x > top[0]:
                top[0] = x
                top.sort()
                if top[0] <= t:
                    c += 1
        counts.append(c)
    return counts


def sim_krecord_count_fixed_length(rng, k, t, L):
    """Same, but stop after L observations (censored count)."""
    top = sorted(rng.expovariate(1.0) for _ in range(k))
    c = 1 if top[0] <= t else 0
    for _ in range(L - k):
        x = rng.expovariate(1.0)
        if x > top[0]:
            top[0] = x
            top.sort()
            if top[0] <= t:
                c += 1
    return c


def poisson_draw(rng, lam):
    # inversion by sequential search (lam moderate)
    u, k, p = rng.random(), 0, math.exp(-lam)
    c = p
    while u > c:
        k += 1
        p *= lam / k
        c += p
    return k


def mean_var(x):
    n = len(x)
    mu = sum(x) / n
    return mu, sum((xi - mu) ** 2 for xi in x) / (n - 1)


def trunc_gamma2_cdf(v, mu):
    """CDF of Gamma(2, 1) truncated to (0, mu)."""
    return (1.0 - math.exp(-v) * (1.0 + v)) / (1.0 - math.exp(-mu) * (1.0 + mu))


def ks_stat(sample, cdf):
    xs = sorted(sample)
    n = len(xs)
    dmax = 0.0
    for i, x in enumerate(xs):
        c = cdf(x)
        dmax = max(dmax, c - i / n, (i + 1) / n - c)
    return dmax

# ---------------------------------------------------------------- main

def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="applications_design_checks.csv")
    a = ap.parse_args(argv)
    rows = []

    def add(group, item, params, value, ref="", tol=None):
        diff, status = "", ""
        if ref != "":
            diff = abs(value - ref)
            status = "OK" if diff <= tol else "FAIL"
        rows.append([group, item, params, repr(value), "" if ref == "" else repr(ref),
                     "" if diff == "" else f"{diff:.3e}", status])

    def addz(group, item, params, value, target, se):
        z = (value - target) / se
        rows.append([group, item, params + f",MC_SE={se:.4g},z={z:.2f}", repr(value), repr(target),
                     f"{abs(value - target):.3e}", "OK" if abs(z) <= 3 else "FAIL"])

    # 1. validation against repository reference values
    V = "validation"
    add(V, "D (H_exp)", "n=3,m=1,s=2.1 (exponential a=1.5,k=2,t=0.7)", D(3, 1, 2.1), 0.214630405436, 1e-11)
    add(V, "D (H_fr)", "n=3,m=1,s=-4 ln(1-0.7/3)", D(3, 1, -4 * math.log(1 - 0.7 / 3)), 0.444293708275, 1e-11)
    add(V, "D (H_weib)", "n=2,m=5,s=1.96", D(2, 5, 1.96), 0.598229129266, 1e-11)
    add(V, "D (H_2x)", "n=4,m=2,s=-3 ln(0.96)", D(4, 2, -3 * math.log(0.96)), 0.713607802862, 1e-11)
    add(V, "D (D_large)", "n=3,m=1,s=100", D(3, 1, 100.0), 0.000197315039002593, 1e-15)
    add(V, "D (prop3_31)", "n=3,m=1,s=1", D(3, 1, 1.0), 0.4676399774, 1e-9)
    add(V, "D (prop3_21)", "n=2,m=1,s=1", D(2, 1, 1.0), 0.1050265006, 1e-9)
    add(V, "s^2 D (s2D_21_1000)", "n=2,m=1,s=1000", 1e6 * D(2, 1, 1000.0), 0.49866991, 1e-7)
    add(V, "H_tot (tot_31)", "n=3,m=1", H_tot(3, 1), 1.15242148964, 1e-10)
    add(V, "Dbar (past_exp)", "n=3,m=1,u=2.4", Dbar(3, 1, 2.4), 0.755238562816, 1e-11)
    add(V, "Dbar (past_weib)", "n=2,m=5,u=0.09", Dbar(2, 5, 0.09), 0.59884521743, 1e-10)
    add(V, "Dbar (C15)", "n=2,m=5,u=1.2 (exponential a=1.5,k=1,t=0.8)", Dbar(2, 5, 1.2), 0.805694817728, 1e-11)
    add(V, "Dbar near 0 (C22)", "n=3,m=1,u=1e-8", Dbar(3, 1, 1e-8), 0.4319456233, 1e-9)

    # 2. binary KL for the replicate lower bound
    B = "replicate_bound"
    for al, be in [(0.05, 0.05), (0.05, 0.20), (0.01, 0.01)]:
        add(B, "d(alpha||1-beta)", f"alpha={al},beta={be}", bin_kl(al, 1 - be))
    dab = bin_kl(0.05, 0.95)
    for (n, m, s) in [(2, 1, 1.0), (2, 1, 5.0), (3, 1, 1.0)]:
        dnm, dmn = D(n, m, s), D(m, n, s)
        need = max(dab / dnm, dab / dmn)
        add(B, "two-sided lower bound N, conditioned values only (alpha=beta=0.05)", f"n={n},m={m},s={s}", need)
        add(B, "P(U_n > s), conditioning probability under index n", f"n={n},s={s}", Q_int(n, s))
        add(B, "P(U_m > s), conditioning probability under index m", f"m={m},s={s}", Q_int(m, s))
        pn, pm = Q_int(n, s), Q_int(m, s)
        Knm = bin_kl(pn, pm) + pn * dnm
        Kmn = bin_kl(pm, pn) + pm * dmn
        add(B, "per-sequence KL with exceedance indicator, K_nm = d(p_n||p_m) + p_n D_nm", f"n={n},m={m},s={s}", Knm)
        add(B, "per-sequence KL with exceedance indicator, K_mn", f"n={n},m={m},s={s}", Kmn)
        add(B, "two-sided lower bound on sequences, exceedance indicator plus values above t", f"n={n},m={m},s={s}", max(dab / Knm, dab / Kmn))
        add(B, "two-sided lower bound on sequences, all values observed (H_tot)", f"n={n},m={m}", max(dab / H_tot(n, m), dab / H_tot(m, n)))

    # 3. indistinguishability radius s_eps (D(s_eps) = eps)
    R = "radius"
    for (n, m) in [(2, 1), (1, 2), (3, 1), (6, 1)]:
        for eps in (0.01, 0.001):
            se = invert_D(n, m, eps)
            add(R, "s_eps", f"n={n},m={m},eps={eps}", se)
            add(R, "|n-m|/sqrt(2 eps)", f"n={n},m={m},eps={eps}", abs(n - m) / math.sqrt(2 * eps))
            add(R, "P(U_n > s_eps)", f"n={n},m={m},eps={eps}", Q_int(n, se))

    for (n, m, eps) in [(3, 2, 0.01), (2, 3, 0.01), (6, 5, 0.1), (5, 6, 0.1)]:
        ht = H_tot(n, m)
        add(R, "H_tot", f"n={n},m={m}", ht)
        if ht > eps:
            se = invert_D(n, m, eps)
            add(R, "s_eps", f"n={n},m={m},eps={eps}", se)
            add(R, "P(U_n > s_eps)", f"n={n},m={m},eps={eps}", Q_int(n, se))
        else:
            add(R, "s_eps (H_tot <= eps, so the radius is 0)", f"n={n},m={m},eps={eps}", 0.0)
    # m-side conditioning probabilities, H_tot of the first-loop pairs, and the two-sided radius
    # (per direction: 0 if H_tot <= eps, else invert_D; two-sided = the larger of the two directions)
    for (n, m) in [(2, 1), (1, 2), (3, 1), (6, 1)]:
        add(R, "H_tot", f"n={n},m={m}", H_tot(n, m))
        for eps in (0.01, 0.001):
            se = invert_D(n, m, eps)
            add(R, "P(U_m > s_eps)", f"n={n},m={m},eps={eps}", Q_int(m, se))
    for (n, m, eps) in [(3, 2, 0.01), (2, 3, 0.01), (5, 6, 0.1)]:
        se = invert_D(n, m, eps)
        add(R, "P(U_m > s_eps)", f"n={n},m={m},eps={eps}", Q_int(m, se))

    def one_sided(n, m, eps):
        return 0.0 if H_tot(n, m) <= eps else invert_D(n, m, eps)

    for (n, m, eps) in [(2, 1, 0.01), (3, 2, 0.01), (6, 5, 0.1)]:
        add(R, "two-sided radius max(s_eps(n,m), s_eps(m,n))", f"n={n},m={m},eps={eps}",
            max(one_sided(n, m, eps), one_sided(m, n, eps)))
    add(R, "H_tot", "n=51,m=50", H_tot(51, 50))
    add(R, "H_tot", "n=50,m=51", H_tot(50, 51))
    # index-offset penalty D_{n+j,n}(s) (the information reading when early records are missing)
    O = "index_offset"
    for n in (1, 2, 5):
        for j in (1, 2, 3):
            for s_ in (1.0, 2.0, 5.0):
                add(O, "D_{n+j,n}(s)", f"n={n},j={j},s={s_}", D(n + j, n, s_))

    # 4. return-period collapse: H at the T-year level = D(k ln T)
    T = "return_period"
    for (n, m) in [(2, 1), (3, 1)]:
        for k in (1, 2):
            for TT in (10, 100):
                add(T, "D(k ln T)", f"n={n},m={m},k={k},T={TT}", D(n, m, k * math.log(TT)))

    # 5. records-only efficiency at equal observation count
    E = "efficiency"
    for p in (0.5, 0.1, 0.01, 0.001):
        add(E, "ln(1/p)/(1-p)", f"p={p}", math.log(1 / p) / (1 - p))

    # 6. expected number of k-records in N observations, and variance
    C = "record_count"
    for N in (51, 63, 100, 125, 2167):
        for k in (1, 2, 3, 5):
            mu, var = expected_k_records(N, k)
            add(C, "mean", f"N={N},k={k}", mu)
            add(C, "variance", f"N={N},k={k}", var)

    # 7. Dbar monotonicity grid and limits
    M = "dbar_monotone"
    pairs = [(2, 1), (3, 1), (1, 2), (2, 3), (3, 4), (6, 7), (2, 6), (5, 2)]
    grid = [10 ** (-4 + 7 * i / 59) for i in range(60)]
    for (n, m) in pairs:
        vals = [Dbar(n, m, u) for u in grid]
        # D-bar reaches H_tot to about 1e-12 for u of a few tens; below that tolerance the
        # differences are quadrature rounding (about 1e-14), so only larger decreases count
        drops = [x - y for x, y in zip(vals[:-1], vals[1:])]
        steps = sum(1 for dlt in drops if dlt > 1e-12)
        add(M, "decreases larger than 1e-12 on 60-point grid u in [1e-4, 1e3]", f"n={n},m={m}", float(steps), 0.0, 0.0)
        add(M, "largest downward step", f"n={n},m={m}", max(0.0, max(drops)))
        add(M, "Dbar(1e-4)", f"n={n},m={m}", vals[0])
        add(M, "ln(n/m)+m/n-1", f"n={n},m={m}", math.log(n / m) + m / n - 1)
        add(M, "Dbar(1e3)", f"n={n},m={m}", vals[-1])
        add(M, "H_tot", f"n={n},m={m}", H_tot(n, m))

    # 8. retention KL for ECOMOR treaties r and r' (Proposition E): Dbar_{r+1,r'+1}(mu)
    P = "retention_kl"
    for (r1, r2) in [(1, 2), (2, 3), (5, 6)]:
        for mu in (0.5, 1.0, 2.0, 5.0, 10.0, 50.0):
            add(P, "Dbar_{r+1,r'+1}(mu)", f"r={r1},r'={r2},mu={mu}", Dbar(r1 + 1, r2 + 1, mu))

    # 9. Monte Carlo checks (seeded)
    S = "simulation"
    rng = random.Random(20261201)
    k, t, Rr = 2, 1.0, 20000
    cnt = sim_krecord_count_below(rng, k, t, Rr)
    mu, var = mean_var(cnt)
    se = math.sqrt(2.0 / Rr)
    addz(S, "mean count of k-records <= t (target s = k t = 2)", f"Exp(1),k=2,t=1,R={Rr}", mu, 2.0, math.sqrt(2.0 / Rr))
    addz(S, "variance of the count (target 2)", f"Exp(1),k=2,t=1,R={Rr}", var, 2.0, math.sqrt((2.0 + 2 * 4.0) / Rr))
    # coverage of the Garwood interval mapped to s, with and without the pass-t stopping rule
    s_true = 2.0
    for reps, Rseq in [(4000, 5), (2000, 50)]:
        cover, cover_cens, tot, tot_c = 0, 0, 0, 0
        for _ in range(reps):
            Nt = sum(sim_krecord_count_below(rng, k, t, Rseq))
            lo, hi = garwood(Nt)
            cover += lo / Rseq <= s_true <= hi / Rseq
            Nc = sum(sim_krecord_count_fixed_length(rng, k, t, 4) for _ in range(Rseq))
            lo, hi = garwood(Nc)
            cover_cens += lo / Rseq <= s_true <= hi / Rseq
            tot += Nt
            tot_c += Nc
        add(S, "coverage, Garwood interval for s, pass-t stopping rule", f"k=2,s=2,R={Rseq} sequences,reps={reps}", cover / reps)
        add(S, "coverage, same, fixed length 4 observations (censored)", f"k=2,s=2,R={Rseq} sequences,reps={reps}", cover_cens / reps)
        add(S, "mean count per sequence, pass-t stopping rule", f"k=2,s=2,R={Rseq},reps={reps}", tot / (reps * Rseq))
        add(S, "mean count per sequence, fixed length 4 (censored)", f"k=2,s=2,R={Rseq},reps={reps}", tot_c / (reps * Rseq))
    # Proposition E: lambda * Fbar(X_(j)) ~ Gamma(j, 1) for Poisson(lambda) claims
    lam, years = 30.0, 20000
    v2, v3, pay = [], [], []
    r = 3
    for _ in range(years):
        Nc = poisson_draw(rng, lam)
        xs = sorted((rng.expovariate(1.0) for _ in range(Nc)), reverse=True)
        if Nc >= 3:
            v2.append(lam * math.exp(-xs[1]))
            v3.append(lam * math.exp(-xs[2]))
        if Nc >= r + 1:
            pay.append(sum(xs[i] - xs[r] for i in range(r)))
    m2, s2 = mean_var(v2)
    m3, s3 = mean_var(v3)
    # Var(S^2) ~ sigma^4 (2 + 6/j)/n for Gamma(j, 1)
    addz(S, "mean of lambda Fbar(X_(2)) (target 2)", f"lambda=30,Exp(1),years={years}", m2, 2.0, math.sqrt(2.0 / len(v2)))
    addz(S, "variance of lambda Fbar(X_(2)) (target 2)", f"lambda=30,Exp(1),years={years}", s2, 2.0, math.sqrt(4.0 * (2 + 3.0) / len(v2)))
    addz(S, "mean of lambda Fbar(X_(3)) (target 3)", f"lambda=30,Exp(1),years={years}", m3, 3.0, math.sqrt(3.0 / len(v3)))
    addz(S, "variance of lambda Fbar(X_(3)) (target 3)", f"lambda=30,Exp(1),years={years}", s3, 3.0, math.sqrt(9.0 * (2 + 2.0) / len(v3)))
    mp, sp = mean_var(pay)
    addz(S, "mean ECOMOR payout, r=3, Exp(1) claims, given N >= 4 (target r = 3)", f"lambda=30,years={years},seed=20261201", mp, 3.0, math.sqrt(3.0 / len(pay)))
    addz(S, "variance of ECOMOR payout given N >= 4 (target r = 3)", f"lambda=30,years={years},seed=20261201", sp, 3.0, math.sqrt(9.0 * (2 + 2.0) / len(pay)))
    # second seed for the ECOMOR oracle
    rng2 = random.Random(20261231)
    pay2 = []
    for _ in range(years):
        Nc = poisson_draw(rng2, lam)
        if Nc >= r + 1:
            xs = sorted((rng2.expovariate(1.0) for _ in range(Nc)), reverse=True)
            pay2.append(sum(xs[i] - xs[r] for i in range(r)))
    mp2, sp2 = mean_var(pay2)
    addz(S, "mean ECOMOR payout, second seed (target 3)", f"lambda=30,years={years},seed=20261231", mp2, 3.0, math.sqrt(3.0 / len(pay2)))
    # Proposition E on the conditioning event, small claim rate: nu = 3, Exp(1), t = ln 3 so mu = 1
    rng3 = random.Random(20261203)
    nu, tt = 3.0, math.log(3.0)
    mu_t = nu * math.exp(-tt)
    cond = []
    trials = 0
    while len(cond) < 20000:
        trials += 1
        Nc = poisson_draw(rng3, nu)
        if Nc >= 2:
            xs = sorted((rng3.expovariate(1.0) for _ in range(Nc)), reverse=True)
            if xs[1] > tt:
                cond.append(nu * math.exp(-xs[1]))
    mean_tg = (2.0 - math.exp(-mu_t) * (mu_t * mu_t + 2 * mu_t + 2)) / (1.0 - math.exp(-mu_t) * (1.0 + mu_t))
    # second moment of Gamma(2) truncated to (0, mu): integral of v^3 e^-v / normaliser
    m2_tg = (6.0 - math.exp(-mu_t) * (mu_t ** 3 + 3 * mu_t ** 2 + 6 * mu_t + 6)) / (1.0 - math.exp(-mu_t) * (1.0 + mu_t))
    sd_tg = math.sqrt(m2_tg - mean_tg ** 2)
    mc, _ = mean_var(cond)
    addz(S, "mean of nu Fbar(X_(2)) given X_(2) > t (target: Gamma(2) truncated to (0, mu))", f"nu=3,Exp(1),t=ln 3,mu=1,n={len(cond)}", mc, mean_tg, sd_tg / math.sqrt(len(cond)))
    ks = ks_stat(cond, lambda v: trunc_gamma2_cdf(v, mu_t))
    rows.append([S, "KS distance of the same against truncated Gamma(2) (5 % critical value 1.358/sqrt(n))",
                 f"n={len(cond)}", repr(ks), repr(1.358 / math.sqrt(len(cond))), "", "OK" if ks <= 1.358 / math.sqrt(len(cond)) else "FAIL"])
    # pass-t guard counterexample: k = 1, Fbar(t) = 1/2, fixed length 2; sequences that happened to pass
    G = "guard"
    add(G, "exact mean count among sequences that passed (fixed length 2, k=1, Fbar(t)=1/2)", "analytic", 1.0 / 3.0)
    add(G, "s = -ln Fbar(t) (target of the count)", "analytic", math.log(2.0))
    rng4 = random.Random(20261204)
    cnts = []
    for _ in range(40000):
        x1, x2 = rng4.random(), rng4.random()   # Uniform(0,1) parent, t = 1/2
        if x1 > 0.5:
            cnts.append(0)
        elif x2 > 0.5:
            cnts.append(1)
    mg, _ = mean_var(cnts)
    addz(G, "simulated mean count among passers (target 1/3)", f"n={len(cnts)}", mg, 1.0 / 3.0, math.sqrt((1 / 3) * (2 / 3) / len(cnts)))

    with open(a.out, "w", newline="\n", encoding="utf-8") as fh:
        wr = csv.writer(fh, lineterminator="\n")
        wr.writerow(["group", "item", "params", "value", "reference", "abs_diff", "status"])
        wr.writerows(rows)
    nfail = sum(1 for r_ in rows if r_[-1] == "FAIL")
    print(f"{len(rows)} rows written to {a.out}; {nfail} FAIL")
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
