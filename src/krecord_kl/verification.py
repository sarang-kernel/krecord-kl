"""Verification suite: checks C1-C24 of the referee review, ported onto the library.

Checks C1-C23 are ported from the review's verification script, which is kept
unchanged in ``scripts/review_verify_kl_krecords.py``.  The check bodies are
textually the same.  The helper names they use resolve as follows:

* the gamma-scale side (``psi``, ``kl_gamma_total``, ``past_closed``, ``J``) goes to
  the library's mp backend (``divergence``, ``special``);
* the printed formulas (``lemma41``, ``lemma42``, ``paper_c``) go to ``paper``;
* the independent side (densities, integration in x, record simulation) goes to
  ``_direct``.

The changes to the bodies are listed in docs/verification.md, section 3:

* draws use ``numpy.random.Generator`` with the documented seeds;
* ``quick=True`` reduces simulation sizes and the dense grid;
* the parent of check C7 (Y = X^2, X ~ Exp(1)) is the identical law Weibull(1/2).

Check C24 is new.  It measures the double-precision backend against the mp backend.

Status vocabulary (column ``status``) states what the check found about the
*paper's* statement, not whether the software works:

* ``OK``: the statement is confirmed;
* ``FAIL``: the statement is refuted, which is an expected outcome for false claims;
* ``info``: a value is recorded without a claim;
* ``decreasing`` / ``NOT monotone``: monotonicity found on the grid;
* ``(4.2) OK``, ``(4.4) OK``, ``neither``: which of (4.2) and (4.4) reproduces H under a
  reading of E(ln nu*).
"""
from __future__ import annotations

import csv
import heapq
import math
import os
import platform
import time

import mpmath as mp
import numpy as np
import scipy

from . import _direct as di
from . import divergence as dv
from . import paper as _paper
from . import parents as _pa
from . import special as sp_
from .parents import Weibull

__all__ = ["run_all", "FIELDS"]

FIELDS = ["check", "paper_item", "params", "paper_value", "direct_value", "status", "note"]
LOG: list = []
ROWS: list = []


def log(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    if _VERBOSE:
        print(s)


def row(check, item, params, paper, truth, status, note=""):
    ROWS.append(dict(check=check, paper_item=item, params=params,
                     paper_value=paper, direct_value=truth, status=status, note=note))


_VERBOSE = False


def _N(n, quick):
    """Simulation size: the review's size, or one tenth of it (at least 2000) in quick mode.

    The C1 rows are Kolmogorov-Smirnov tests at level 0.01; with ten such tests about one run
    in ten shows a chance FAIL at reduced size (docs/verification.md, section 2)."""
    return max(2000, n // 10) if quick else n


# ---------------------------------------------------------------- compatibility layer
class _compat:
    """Library parent with the attribute names used by the review script
    (``name``, ``sf``, ``pdf``, ``lo``, ``hi``, ``f_monotone``)."""

    def __init__(self, parent, name=None):
        self._p = parent
        self.name = name or parent.name
        self.lo = mp.mpf(parent.lower)
        self.hi = mp.inf if math.isinf(parent.upper) else mp.mpf(parent.upper)
        self.f_monotone = parent.density_shape

    def sf(self, x):
        return self._p.mp_sf(x)

    def pdf(self, x):
        return self._p.mp_pdf(x)

    def __getattr__(self, a):
        return getattr(self._p, a)


def exp_parent(a):
    return _compat(_pa.Exponential(a))


def finite_range(a, b):
    return _compat(_pa.FiniteRange(a, b))


def power2x():
    return _compat(_pa.power2x())


def weibull(c):
    return _compat(_pa.Weibull(c))


PARENTS = [exp_parent(1.5), finite_range(2, 3), finite_range(1, 2), power2x(), weibull(2)]

# independent side: densities and integration in x
f_rec, logf_rec, s_of = di.f_rec, di.logf_rec, di.s_of
Sbar_rec, F_rec = di.sf_rec, di.cdf_rec
hazard_rec, rhazard_rec = di.hazard_rec, di.rhazard_rec
H_direct, Hpast_direct, Htotal_direct, psi_direct = di.H_direct, di.Hpast_direct, di.Htotal_direct, di.psi_direct

# gamma-scale side: the library (mp backend, 30 digits)
J = sp_.mp_upper_log_moment


def psi(n, m, s):
    return dv.D(n, m, s, backend="mp", dps=30)


def kl_gamma_total(n, m):
    return dv.total_kl(n, m, backend="mp", dps=30)


def past_closed(n, m, s):
    return dv.D_past(n, m, s, backend="mp", dps=30)


# printed formulas
def lemma41(P, n, m, k, t):
    return _paper.lemma_4_1(P, n, m, k, t).claimed


def lemma42(P, n, k, l, t):
    return _paper.lemma_4_2(P, n, k, l, t).claimed


def paper_c(P, n, m, k, t):
    return _paper.c_printed(P, n, m, k, t)


def true_c(P, n, m, k, t):
    return hazard_rec(P, n, k, t) / hazard_rec(P, m, k, t)


# ---------------------------------------------------------------- C1-C23 (ported bodies)
def _review_main(quick=False):
    _rng = np.random.default_rng(12345)   # review: stdlib random.seed(12345)
    t_vals = [mp.mpf("0.2"), mp.mpf("0.7"), mp.mpf("1.4")]

    # ---- C1 simulation of the k-record definition and eqs (1.4), (1.5)
    log("C1  simulation of upper and lower k-records (definition, eqs 1.4 and 1.5)")
    for (n, k) in [(1, 2), (3, 2), (4, 3)]:
        up, lo = [], []
        for _ in range(_N(20000, quick)):
            # upper: Exp(1) parent, -k log Fbar(Y) = k Y should be Gamma(n,1)
            heap, j, rec = [], 0, 0
            while True:
                j += 1
                x = _rng.exponential()
                if j <= k:
                    heapq.heappush(heap, x)
                    if j == k:
                        rec = 1
                        cur = heap[0]
                        if rec == n:
                            break
                    continue
                if x > heap[0]:
                    heapq.heapreplace(heap, x)
                    if heap[0] > cur:
                        cur = heap[0]
                        rec += 1
                        if rec == n:
                            break
            up.append(k * cur)
            # lower: Uniform(0,1) parent, -k log F(Y) should be Gamma(n,1)
            heap, j, rec = [], 0, 0
            while True:
                j += 1
                x = _rng.random()
                if j <= k:
                    heapq.heappush(heap, -x)
                    if j == k:
                        rec = 1
                        cur = -heap[0]
                        if rec == n:
                            break
                    continue
                if x < -heap[0]:
                    heapq.heapreplace(heap, -x)
                    if -heap[0] < cur:
                        cur = -heap[0]
                        rec += 1
                        if rec == n:
                            break
            lo.append(-k * math.log(cur))
        from scipy import stats
        pu = stats.kstest(up, stats.gamma(n).cdf).pvalue
        pl = stats.kstest(lo, stats.gamma(n).cdf).pvalue
        log(f"    n={n} k={k}: mean upper {sum(up)/len(up):.4f}, mean lower {sum(lo)/len(lo):.4f} "
            f"(Gamma mean {n}); KS p upper {pu:.3f}, lower {pl:.3f}")
        row("C1", "(1.4)/(1.5) and k-record definition", f"n={n},k={k},{_N(20000, quick)} reps; upper: Exp(1) parent, k*Y; lower: Uniform(0,1) parent, -k ln F(Y)",
            "", f"KS p={pu:.3f}/{pl:.3f}", "OK" if min(pu, pl) > 0.01 else "FAIL")

    # ---- C2 Lemma 4.1 and distribution-free reduction
    log("C2  Lemma 4.1 vs direct integration; H(t) = psi(s(t)) for every parent")
    worst = 0
    for P in PARENTS:
        for (n, m, k) in [(3, 1, 2), (2, 5, 1), (4, 2, 3)]:
            for t in t_vals:
                if t >= P.hi:
                    continue
                d = H_direct(P, n, m, k, t)
                L = lemma41(P, n, m, k, t)
                ps = psi_direct(n, m, s_of(P, k, t))
                worst = max(worst, abs(d - L), abs(d - ps))
                row("C2", "Lemma 4.1 / reduction", f"{P.name},n={n},m={m},k={k},t={t}",
                    mp.nstr(L, 12), mp.nstr(d, 12), "OK" if abs(d - L) < 1e-15 and abs(d - ps) < 1e-15 else "FAIL",
                    f"psi(s)={mp.nstr(ps, 12)}")
    log(f"    max |direct - Lemma4.1|, |direct - psi(s)| = {mp.nstr(worst, 3)}")

    # ---- C3 Remark 4.1 (eq 2.6) and Example 4.1 (eq 3.10): meaning of E(ln nu*)
    log("C3  (4.2) and (4.4): which reading of E(ln nu*) reproduces H")
    P = finite_range(2, 3)
    n, m, k, t = 3, 1, 2, mp.mpf("0.7")
    s = s_of(P, k, t)
    d = H_direct(P, n, m, k, t)
    Sn, Sm = Sbar_rec(P, n, k, t), Sbar_rec(P, m, k, t)
    base = mp.log(Sm * mp.gamma(m) / (Sn * mp.gamma(n)))
    readings = {
        "partial expectation (1/Gamma(n)) int_s^inf u^(n-1)e^-u ln u": J(n, s) / mp.gamma(n),
        "conditional E[ln U | U>s], U~Gamma(n,1)": J(n, s) / mp.gammainc(n, s),
        "E ln V, V~Gamma(shape n, scale s)": mp.digamma(n) + mp.log(s),
        "E ln V, V~Gamma(shape n, rate s)": mp.digamma(n) - mp.log(s),
    }
    for name, E in readings.items():
        v26 = base + (n - m) / Sn * E
        v310 = mp.log(mp.gammainc(m, s) / mp.gammainc(n, s)) + (n - m) / mp.gammainc(n, s) * E
        log(f"    {name}: (4.2)={mp.nstr(v26, 10)} (4.4)={mp.nstr(v310, 10)} direct={mp.nstr(d, 10)}")
        row("C3", "(4.2) / (4.4)", f"{P.name},n=3,m=1,k=2,t=0.7 ; E read as {name}",
            f"(4.2):{mp.nstr(v26, 10)} (4.4):{mp.nstr(v310, 10)}", mp.nstr(d, 10),
            "(4.2) OK" if abs(v26 - d) < 1e-12 else ("(4.4) OK" if abs(v310 - d) < 1e-12 else "neither"))
    v310_unnorm = mp.log(mp.gammainc(m, s) / mp.gammainc(n, s)) + (n - m) / mp.gammainc(n, s) * J(n, s)
    log(f"    (4.4) holds only if E(ln nu*) = int_s^inf u^(n-1) e^-u ln u du (no 1/Gamma(n)): {mp.nstr(v310_unnorm, 10)}")

    # ---- C4 Lemma 4.2 and eq 3.9
    log("C4  Lemma 4.2 (k-record vs l-record, same n) vs direct integration")
    for P in PARENTS:
        for (n, k, l) in [(2, 1, 3), (3, 4, 2)]:
            for t in t_vals:
                if t >= P.hi:
                    continue
                d = H_direct(P, n, n, k, t, l=l)
                L = lemma42(P, n, k, l, t)
                row("C4", "Lemma 4.2, (4.3)", f"{P.name},n={n},k={k},l={l},t={t}",
                    mp.nstr(L, 12), mp.nstr(d, 12), "OK" if abs(d - L) < 1e-15 else "FAIL")
    P = finite_range(2, 3)
    n, k, l, t = 3, 2, 5, mp.mpf("0.9")
    sk, sl = s_of(P, k, t), s_of(P, l, t)
    e39 = (mp.log(mp.gammainc(n, sl) * mp.mpf(k) ** n / (mp.gammainc(n, sk) * mp.mpf(l) ** n))
           + (l - k) * mp.gammainc(n + 1, sk) / (k * mp.gammainc(n, sk)))
    d = H_direct(P, n, n, k, t, l=l)
    row("C4", "(4.5)", f"{P.name},n=3,k=2,l=5,t=0.9", mp.nstr(e39, 12), mp.nstr(d, 12),
        "OK" if abs(e39 - d) < 1e-15 else "FAIL")
    tot = n * (mp.log(mp.mpf(k) / l) + mp.mpf(l) / k - 1)
    row("C4", "Lemma 4.2 at t=0", "n=3,k=2,l=5", mp.nstr(tot, 12),
        mp.nstr(H_direct(exp_parent(1), n, n, k, mp.mpf("1e-25"), l=l), 12), "info",
        "limit is n[ln(k/l) + l/k - 1], KL of Gamma(n, rate k) vs Gamma(n, rate l)")

    # ---- C5 characterization proof: H', c(t), (2.14), f(t,y)
    log("C5  characterization proof ingredients")
    P = weibull(2)
    n, m, k = 3, 1, 2
    for t in t_vals:
        Ht = lambda tt: H_direct(P, n, m, k, tt)
        dH = mp.diff(Ht, t)
        ln_, lm = hazard_rec(P, n, k, t), hazard_rec(P, m, k, t)
        rhs = ln_ - lm + ln_ * mp.log(lm / ln_) + ln_ * Ht(t)
        row("C5", "H' identity (proof of Theorem 2.2)", f"{P.name},n=3,m=1,k=2,t={t}",
            mp.nstr(rhs, 12), mp.nstr(dH, 12), "OK" if abs(rhs - dH) < 1e-10 else "FAIL")
        pc, tc = paper_c(P, n, m, k, t), true_c(P, n, m, k, t)
        s = s_of(P, k, t)
        alt = s ** (n - m) * mp.gammainc(m, s) / mp.gammainc(n, s)
        row("C5", "c(t) as printed", f"{P.name},n=3,m=1,k=2,t={t}", mp.nstr(pc, 12), mp.nstr(tc, 12),
            "OK" if abs(pc - tc) < 1e-12 else "FAIL",
            f"s^(n-m) Gu(m,s)/Gu(n,s) = {mp.nstr(alt, 12)}; paper/true = {mp.nstr(pc/tc, 8)}")
        # (2.14) with the true c, and the paper's f(t,y)
        c = lambda tt: true_c(P, n, m, k, tt)
        lam_m = lambda tt: hazard_rec(P, m, k, tt)
        d2H = mp.diff(Ht, t, 2)
        cc, dc, dlm, Hv = c(t), mp.diff(c, t), mp.diff(lam_m, t), Ht(t)
        rhs214 = dlm * (cc - 1 - cc * mp.log(cc) + cc * Hv) + lam_m(t) * (-dc * mp.log(cc) + dc * Hv + cc * dH)
        row("C5", "(2.5), bracket restored, true c", f"{P.name},t={t}",
            mp.nstr(rhs214, 10), mp.nstr(d2H, 10), "OK" if abs(rhs214 - d2H) < 1e-6 else "FAIL")
        den = cc - 1 - cc * mp.log(cc) + cc * Hv
        f_paper = (d2H - lam_m(t) * (dc - dc * mp.log(cc) + dc * Hv)) / den
        f_true = (d2H - lam_m(t) * (-dc * mp.log(cc) + dc * Hv + cc * dH)) / den
        row("C5", "f(t,y) as printed vs lambda_m'", f"{P.name},t={t}",
            mp.nstr(f_paper, 10), mp.nstr(dlm, 10), "OK" if abs(f_paper - dlm) < 1e-6 else "FAIL",
            f"corrected f gives {mp.nstr(f_true, 10)}")
    # c(t) depends on F: two parents, same t
    t = mp.mpf("0.7")
    cs = [(Q.name, mp.nstr(true_c(Q, 3, 1, 2, t), 8)) for Q in [exp_parent(1.5), weibull(2)]]
    row("C5", "c(t) depends on F", "t=0.7,n=3,m=1,k=2", "", str(cs), "info",
        "c(t) is a function of Fbar(t); the IVP argument treats it as common to F1 and F2")

    # ---- C6 monotonicity and limits of psi; characterization by inversion
    log("C6  psi_{n,m}(s): monotone in s?  limits s->0 and s->inf")
    grid = [mp.mpf(x) for x in ["0.001", "0.01", "0.05", "0.1", "0.2", "0.5", "1", "2", "3", "5",
                                 "8", "12", "20", "35", "60", "100"]]
    for (n, m) in [(2, 1), (3, 1), (5, 2), (10, 3), (1, 2), (1, 3), (2, 5), (3, 10)]:
        vals = [psi(n, m, s) for s in grid]
        dec = all(vals[i + 1] < vals[i] for i in range(len(vals) - 1))
        lim0 = kl_gamma_total(n, m)
        asym = vals[-1] * grid[-1] ** 2
        d_ = n - m
        D1000 = psi(n, m, mp.mpf(1000))
        two_term = mp.mpf(d_) ** 2 / (2 * mp.mpf(1000) ** 2) + (d_ ** 2 * (n - 3) - mp.mpf(d_) ** 3 / 3) / mp.mpf(1000) ** 3
        row("C6", "monotonicity of H in t (not in paper)", f"n={n},m={m}",
            "", f"psi(0.001)={mp.nstr(vals[0], 8)} psi(100)={mp.nstr(vals[-1], 6)}",
            "decreasing" if dec else "NOT monotone",
            f"KL(Gamma(n)||Gamma(m))={mp.nstr(lim0, 8)}; s^2 D(s) at s=100: {mp.nstr(asym, 8)}, at s=1000: {mp.nstr(D1000 * 10**6, 8)} vs (n-m)^2/2={(n-m)**2/2}; two-term expansion rel. error at s=1000: {mp.nstr(abs(two_term - D1000) / D1000, 3)}")
        log(f"    n={n} m={m}: decreasing on grid={dec}; psi(0.001)={mp.nstr(vals[0], 8)} vs KL total {mp.nstr(lim0, 8)}; s^2 psi at 100 = {mp.nstr(asym, 6)}")
    # inversion: recover Fbar from H alone
    P = weibull(2)
    n, m, k = 3, 1, 2
    errs = []
    for t in t_vals:
        h = H_direct(P, n, m, k, t)
        s_hat = mp.findroot(lambda s: psi(n, m, s) - h, s_of(P, k, t) * mp.mpf("0.8"))
        Fbar_hat = mp.e ** (-s_hat / k)
        errs.append(abs(Fbar_hat - P.sf(t)))
    row("C6", "characterization by inverting psi", f"{P.name},n=3,m=1,k=2",
        "", f"max |Fbar_hat - Fbar| = {mp.nstr(max(errs), 3)}", "OK" if max(errs) < 1e-15 else "FAIL",
        "Fbar(t) = exp(-psi^{-1}(H(t))/k)")

    # ---- C6b dense monotonicity grid and the equivalent derivative condition
    log("C6b dense grid: psi decreasing in s for all 1 <= n, m <= 6, n != m; s in [1e-4, 1e4]")
    G = 40 if quick else 200
    sgrid = [mp.mpf(10) ** (mp.mpf(-4) + mp.mpf(8) * i / (G - 1)) for i in range(G)]
    n_viol, n_cond_viol, n_pairs = 0, 0, 0
    for n in range(1, 7):
        for m in range(1, 7):
            if n == m:
                continue
            n_pairs += 1
            vals = [psi(n, m, s) for s in sgrid]
            n_viol += sum(1 for i in range(G - 1) if not vals[i + 1] < vals[i])
            # H' < 0  <=>  psi(s) < r - 1 - ln r, r = lambda_m(s) / lambda_n(s) (gamma hazards)
            for s, v in zip(sgrid, vals):
                lam = lambda a: s ** (a - 1) * mp.e ** (-s) / mp.gammainc(a, s)
                r = lam(m) / lam(n)
                if not v < r - 1 - mp.log(r):
                    n_cond_viol += 1
    row("C6", "monotonicity, dense grid", f"{n_pairs} (n,m) pairs, {G} s-points in [1e-4, 1e4]",
        "", f"{n_viol} non-decreasing steps; {n_cond_viol} violations of D < r-1-ln r, i.e. of D' < 0 (all {G} pts/pair)",
        "decreasing" if n_viol == 0 and n_cond_viol == 0 else "NOT monotone")
    log(f"    pairs={n_pairs}, non-decreasing steps={n_viol}, derivative-condition violations={n_cond_viol}")

    # ---- C7 Property 2 (monotone transformation)
    log("C7  Property 2: Y = phi(X)")
    X = exp_parent(1)
    Y = _compat(Weibull(0.5), "Y=X^2, X~Exp(1)")   # Fbar(y) = exp(-sqrt(y)): Weibull(1/2)
    for t in [mp.mpf("0.5"), mp.mpf("2")]:
        hy, hx = H_direct(Y, 3, 1, 2, t), H_direct(X, 3, 1, 2, mp.sqrt(t))
        row("C7", "Property 2, (3.1)", f"phi(x)=x^2,t={t}", mp.nstr(hx, 12), mp.nstr(hy, 12),
            "OK" if abs(hx - hy) < 1e-12 else "FAIL", "the proof's g(y)=f(x)phi'(x) should read f(x)/phi'(x)")

    # ---- C8 Property 3
    log("C8  Property 3 specialised to k-records: n3 <= n1 <= n2 (non-trivial for n3 < n1)")
    P = weibull(2)
    for (n1, n2, n3) in [(3, 5, 1), (2, 4, 1), (4, 6, 2)]:
        for t in t_vals:
            a, b = H_direct(P, n1, n3, 2, t), H_direct(P, n2, n3, 2, t)
            row("C8", "Property 3", f"{P.name},(n1,n2,n3)=({n1},{n2},{n3}),k=2,t={t}",
                f"H(n1/n3)={mp.nstr(a, 8)}", f"H(n2/n3)={mp.nstr(b, 8)}", "OK" if a <= b else "FAIL")
    # direction of the hazard ordering of k-records
    lam = [hazard_rec(P, j, 2, mp.mpf("0.7")) for j in (1, 2, 3, 4)]
    row("C8", "hazard order of k-records", f"{P.name},k=2,t=0.7", "",
        str([mp.nstr(v, 6) for v in lam]), "info", "lambda_{n,k} decreases in n: X_{n,k} increases in hr order")

    # ---- C9 Bound 1 (eq 2.9 / 4.3)
    log("C9  Bound 1: H(t) >= ln(lambda_n/lambda_m) if f increasing, reversed if decreasing")
    for P in PARENTS:
        for (n, m, k) in [(3, 1, 2), (2, 5, 2)]:
            for t in t_vals:
                if t >= P.hi:
                    continue
                h = H_direct(P, n, m, k, t)
                b = mp.log(hazard_rec(P, n, k, t) / hazard_rec(P, m, k, t))
                if n > m:
                    claim = ">=" if P.f_monotone == "increasing" else ("<=" if P.f_monotone == "decreasing" else "none")
                else:
                    claim = "not stated (paper: n>m only)"
                holds_ge = h >= b
                st = {">=": "OK" if holds_ge else "FAIL", "<=": "OK" if not holds_ge else "FAIL"}.get(claim, "info")
                row("C9", "Bound 1, (5.1)/(5.3)", f"{P.name} [{P.f_monotone}],n={n},m={m},k={k},t={t}",
                    f"claim H {claim} {mp.nstr(b, 8)}", mp.nstr(h, 8), st,
                    f"actual: H {'>=' if holds_ge else '<='} bound; bound sign {'<=0' if b <= 0 else '>0'}")

    # ---- C10 Bound 2 (eq 2.10), past KL
    log("C10 Bound 2: past KL <= ln(r_n/r_m) if f increasing, reversed if decreasing")
    for P in PARENTS:
        for (n, m, k) in [(3, 1, 2)]:
            for t in t_vals:
                if t >= P.hi:
                    continue
                hp = Hpast_direct(P, n, m, k, t)
                b = mp.log(rhazard_rec(P, n, k, t) / rhazard_rec(P, m, k, t))
                claim = "<=" if P.f_monotone == "increasing" else (">=" if P.f_monotone == "decreasing" else "none")
                holds_le = hp <= b
                st = {"<=": "OK" if holds_le else "FAIL", ">=": "OK" if not holds_le else "FAIL"}.get(claim, "info")
                row("C10", "Bound 2, (5.4)", f"{P.name} [{P.f_monotone}],n={n},m={m},k={k},t={t}",
                    f"claim Hpast {claim} {mp.nstr(b, 8)}", mp.nstr(hp, 8), st,
                    f"actual: Hpast {'<=' if holds_le else '>='} bound")

    # ---- C11 decomposition (eq 2.8) and total KL
    log("C11 decomposition (4.6) and total KL")
    for P in [exp_parent(1.5), power2x()]:
        n, m, k = 3, 1, 2
        tot = Htotal_direct(P, n, m, k)
        row("C11", "total KL is distribution- and k-free", f"{P.name},n=3,m=1,k=2",
            mp.nstr(kl_gamma_total(n, m), 12), mp.nstr(tot, 12), "OK" if abs(tot - kl_gamma_total(n, m)) < 1e-15 else "FAIL",
            "ln Gamma(m) - ln Gamma(n) + (n-m) digamma(n)")
        t = mp.mpf("0.6")
        Fn, Fm, Sn, Sm = F_rec(P, n, k, t), F_rec(P, m, k, t), Sbar_rec(P, n, k, t), Sbar_rec(P, m, k, t)
        rhs = (Fn * Hpast_direct(P, n, m, k, t) + Fn * mp.log(Fn / Fm)
               + Sn * H_direct(P, n, m, k, t) + Sn * mp.log(Sn / Sm))
        row("C11", "(4.6)", f"{P.name},t=0.6", mp.nstr(rhs, 12), mp.nstr(tot, 12),
            "OK" if abs(rhs - tot) < 1e-15 else "FAIL")

    # ---- C12 Bound 3 (eq 2.12 / 4.4) and Examples 5.1, 5.2
    log("C12 Bound 3: total KL <= ln(f_n(t)/f_m(t)) if f increasing, reversed if decreasing")
    for P in [power2x(), exp_parent(1.5)]:
        n, m, k = 3, 1, 2
        tot = kl_gamma_total(n, m)
        for t in [mp.mpf("0.05"), mp.mpf("0.3"), mp.mpf("0.9"), mp.mpf("3"), mp.mpf("8")]:
            if t >= P.hi:
                continue
            b = mp.log(f_rec(P, n, k, t) / f_rec(P, m, k, t))
            claim = "<=" if P.f_monotone == "increasing" else ">="
            ok = (tot <= b) if claim == "<=" else (tot >= b)
            row("C12", "Bound 3, (5.5)/(5.6)", f"{P.name} [{P.f_monotone}],n=3,m=1,k=2,t={t}",
                f"claim KL {claim} {mp.nstr(b, 8)}", mp.nstr(tot, 8), "OK" if ok else "FAIL")
    # Example 5.1 residual claim
    P = exp_parent(1.5)
    n, m, k, a = 3, 1, 2, mp.mpf("1.5")
    for t in [mp.mpf("0.2"), mp.mpf("1.0"), mp.mpf("3.0")]:
        s = k * a * t
        rhs = mp.log((k * a * t) ** (n - m) * mp.gammainc(m, s) / mp.gammainc(n, s))
        h = H_direct(P, n, m, k, t)
        row("C12", "Example 5.1 (residual, claimed <=)", f"exp(a=1.5),n=3,m=1,k=2,t={t}",
            f"claim H <= {mp.nstr(rhs, 8)}", mp.nstr(h, 8), "OK" if h <= rhs else "FAIL")
    # Example 5.2 residual claim (true but vacuous)
    P = power2x()
    for t in [mp.mpf("0.3"), mp.mpf("0.8")]:
        s = -k * mp.log(1 - t ** 2)
        rhs = mp.log((-k * mp.log(1 - t ** 2)) ** (n - m) * mp.gammainc(m, s) / mp.gammainc(n, s))
        h = H_direct(P, n, m, k, t)
        row("C12", "Example 5.2 (residual, claimed >=)", f"2x,n=3,m=1,k=2,t={t}",
            f"claim H >= {mp.nstr(rhs, 8)}", mp.nstr(h, 8), "OK" if h >= rhs else "FAIL",
            "bound <= 0, so weaker than H >= 0")


def _review_supplementary(quick=False):
    """Checks added after the first run: larger k-record simulation, n = 1 constancy
    of the k-vs-l measure, exact failure thresholds of Examples 5.1 and 5.2."""
    import numpy as np
    from scipy import stats
    rng = np.random.default_rng(20261127)
    log("C1b larger simulation, 100000 replicates, new seed (upper k-records, Exp(1) parent)")
    for (n, k) in [(1, 2), (3, 2), (4, 3)]:
        R1 = _N(100000, quick)
        vals = np.empty(R1)
        for r in range(R1):
            heap = list(rng.exponential(size=k))
            heapq.heapify(heap)
            cur, rec = heap[0], 1
            while rec < n:
                x = rng.exponential()
                if x > heap[0]:
                    heapq.heapreplace(heap, x)
                    cur, rec = heap[0], rec + 1
            vals[r] = k * cur
        p = stats.kstest(vals, stats.gamma(n).cdf).pvalue
        log(f"    n={n} k={k}: mean {vals.mean():.4f} (Gamma mean {n}), KS p {p:.3f}")
        row("C1", "(1.4), second simulation", f"n={n},k={k},{R1} reps,seed 20261127; upper, Exp(1) parent, k*Y", "",
            f"KS p={p:.3f}, mean={vals.mean():.4f}", "OK" if p > 0.01 else "FAIL")
    log("C13 k-vs-l measure for n = 1 is constant in t (proportional hazards)")
    for P in [exp_parent(1.5), weibull(2), power2x()]:
        k, l = 2, 5
        vals = [H_direct(P, 1, 1, k, t, l=l) for t in [mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("0.9")]]
        const = mp.log(mp.mpf(k) / l) + mp.mpf(l) / k - 1
        ok = all(abs(v - const) < 1e-15 for v in vals)
        row("C13", "Lemma 4.2 with n = 1", f"{P.name},k=2,l=5,t=0.1/0.5/0.9",
            mp.nstr(const, 12), str([mp.nstr(v, 12) for v in vals]), "OK" if ok else "FAIL",
            "ln(k/l) + l/k - 1 for every t and every parent")
    log("C14 failure thresholds of Examples 5.1 and 5.2 (n=2, m=1, k=1)")
    kl21 = kl_gamma_total(2, 1)
    t51 = mp.e ** kl21                       # Example 5.1: KL >= ln(a t), a = 1  fails for t > e^{KL}
    t52 = mp.sqrt(1 - mp.e ** (-mp.e ** kl21))  # Example 5.2: KL <= ln(-ln(1-t^2)) fails for t < this
    row("C14", "Example 5.1 second display", "exp(a=1),n=2,m=1,k=1", "KL >= ln t",
        f"KL={mp.nstr(kl21, 10)}; fails for t > {mp.nstr(t51, 8)}", "FAIL", "threshold e^(1-gamma)")
    row("C14", "Example 5.2 second display", "2x,n=2,m=1,k=1", "KL <= ln(-ln(1-t^2))",
        f"fails for t < {mp.nstr(t52, 8)}", "FAIL")
    P = exp_parent(1)
    for t in [mp.mpf("0.5"), mp.mpf("2")]:
        h = H_direct(P, 2, 1, 1, t)
        rhs = mp.log(t / (1 + t))
        row("C14", "Example 5.1 first display", f"exp(a=1),n=2,m=1,k=1,t={t}",
            f"claim H <= ln(t/(1+t)) = {mp.nstr(rhs, 8)}", mp.nstr(h, 8), "OK" if h <= rhs else "FAIL",
            "right side < 0 for every t")
    log(f"    Example 5.1 fails for t > {mp.nstr(t51, 8)}; Example 5.2 fails for t < {mp.nstr(t52, 8)}")

    log("C15 closed form of the past-lifetime measure (not in the paper)")
    for P in [exp_parent(1.5), weibull(2), power2x()]:
        for (n, m, k) in [(3, 1, 2), (2, 5, 1)]:
            for t in [mp.mpf("0.3"), mp.mpf("0.8")]:
                d = Hpast_direct(P, n, m, k, t)
                c = past_closed(n, m, s_of(P, k, t))
                row("C15", "past KL closed form", f"{P.name},n={n},m={m},k={k},t={t}",
                    mp.nstr(c, 12), mp.nstr(d, 12), "OK" if abs(d - c) < 1e-15 else "FAIL",
                    "ln(g(m,s)/g(n,s)) + (n-m) int_0^s u^(n-1)e^-u ln u du / g(n,s), g = lower incomplete gamma")
    log("C16 Bound 3 holds exactly when s = -k ln Fbar(t) >= exp(digamma(n)) (n > m)")
    for (n, m) in [(2, 1), (3, 1), (5, 2)]:
        sstar = mp.e ** mp.digamma(n)
        tot = kl_gamma_total(n, m)
        res = []
        for s in [sstar * mp.mpf("0.99"), sstar * mp.mpf("1.01")]:
            rhs = mp.loggamma(m) - mp.loggamma(n) + (n - m) * mp.log(s)
            res.append(tot <= rhs)
        row("C16", "Bound 3 threshold", f"n={n},m={m}", f"s*={mp.nstr(sstar, 8)}",
            f"holds at 0.99 s*: {res[0]}, at 1.01 s*: {res[1]}", "OK" if res == [False, True] else "FAIL")
    log("C1c n=3 k=2, 1,000,000 replicates, seed 777")
    import numpy as np
    from scipy import stats
    rng = np.random.default_rng(777)
    n, k, R = 3, 2, _N(1_000_000, quick)
    pool = rng.exponential(size=60 * R)
    pi = 0
    vals = np.empty(R)
    for r in range(R):
        heap = [pool[pi], pool[pi + 1]]
        pi += 2
        heapq.heapify(heap)
        rec = 1
        while rec < n:
            x = pool[pi]
            pi += 1
            if x > heap[0]:
                heapq.heapreplace(heap, x)
                rec += 1
        vals[r] = k * heap[0]
    p = stats.kstest(vals, stats.gamma(n).cdf).pvalue
    z = (vals.mean() - n) / math.sqrt(n / R)
    log(f"    mean {vals.mean():.5f} (z={z:+.2f}), var {vals.var():.4f}, KS p {p:.3f}")
    row("C1", "(1.4), third simulation", f"n=3,k=2,{R} reps,seed 777; upper, Exp(1) parent, k*Y", "",
        f"KS p={p:.3f}, mean={vals.mean():.5f} (z={z:+.2f}), var={vals.var():.4f}", "OK" if p > 0.01 else "FAIL")

    log("C17 gamma-scale form of Lemma 4.2")
    worst = mp.mpf(0)
    ncase = 0
    for P in [exp_parent(1.5), weibull(2), finite_range(2, 3), power2x()]:
        for (n, k, l) in [(2, 1, 3), (3, 4, 2), (1, 2, 5)]:
            for t in [mp.mpf("0.2"), mp.mpf("0.7")]:
                s = s_of(P, k, t)
                g = (mp.log(mp.gammainc(n, mp.mpf(l) * s / k) / mp.gammainc(n, s)) + n * mp.log(mp.mpf(k) / l)
                     + (mp.mpf(l) / k - 1) * mp.gammainc(n + 1, s) / mp.gammainc(n, s))
                worst = max(worst, abs(g - H_direct(P, n, n, k, t, l=l)))
                ncase += 1
    row("C17", "Lemma 4.2 on the gamma scale", f"{ncase} cases, 4 parents", "", f"max |diff| = {mp.nstr(worst, 3)}",
        "OK" if worst < 1e-15 else "FAIL", "ln[G(n,ls/k)/G(n,s)] + n ln(k/l) + (l/k-1) G(n+1,s)/G(n,s)")
    log("C18 reverse hazard rates of k-records increase with n (premise of the Property 3 counterexample)")
    P = weibull(2)
    for t in [mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("1.0"), mp.mpf("2.0")]:
        rr = [rhazard_rec(P, j, 2, t) for j in (1, 2, 3)]
        row("C18", "reverse hazard order", f"{P.name},k=2,t={t}", "", str([mp.nstr(v, 6) for v in rr]),
            "OK" if rr[0] < rr[1] < rr[2] else "FAIL", "r_{1,k} < r_{2,k} < r_{3,k}")
    log("C19 integer-n recurrence for J_n and two-term large-s expansion")
    for (n, m) in [(2, 1), (3, 1), (2, 5), (10, 3)]:
        for s in [mp.mpf("0.5"), mp.mpf(100), mp.mpf(10000)]:
            eG = lambda a: mp.factorial(a - 1) * mp.fsum(s ** j / mp.factorial(j) for j in range(a))
            eJ = mp.log(s) + mp.e ** s * mp.expint(1, s)
            for a in range(1, n):
                eJ = s ** a * mp.log(s) + a * eJ + eG(a)
            rec = mp.log(eG(m) / eG(n)) + (n - m) * eJ / eG(n)
            ref = psi(n, m, s)
            d_ = n - m
            two = mp.mpf(d_) ** 2 / (2 * s ** 2) + (d_ ** 2 * (n - 3) - mp.mpf(d_) ** 3 / 3) / s ** 3
            row("C19", "recurrence and expansion", f"n={n},m={m},s={mp.nstr(s, 6)}", mp.nstr(rec, 15), mp.nstr(ref, 15),
                "OK" if abs(rec - ref) / ref < 1e-20 else "FAIL",
                f"two-term expansion rel. error {mp.nstr(abs(two - ref) / ref, 3)}")
    log("C20 double-precision stable form (shifted variable) against the 30-digit value")
    import numpy as np
    from scipy import integrate, special
    def D_stable(n, m, s):
        d = n - m
        w = lambda v: np.exp((n - 1) * np.log1p(v / s) - v)
        q = lambda f: integrate.quad(f, 0, np.inf, epsabs=0, epsrel=1e-13, limit=200)[0]
        Z = q(w)
        return d * q(lambda v: np.log1p(v / s) * w(v)) / Z + np.log(q(lambda v: np.exp(-d * np.log1p(v / s)) * w(v)) / Z)
    for (n, m) in [(3, 1), (2, 5)]:
        for s in [0.01, 1.0, 100.0, 1000.0]:
            a = D_stable(n, m, s)
            ref = psi(n, m, mp.mpf(s))
            row("C20", "stable double-precision form", f"n={n},m={m},s={s}", f"{a:.13e}", mp.nstr(ref, 14),
                "OK" if abs(a - ref) / ref < 1e-9 else "FAIL", f"rel. error {float(abs(a - ref) / ref):.1e}")

    log("C21 Property 3 with reverse hazard rates: counterexample with distinct indices (3, 2, 1)")
    for s in [mp.mpf("0.2"), mp.mpf(1), mp.mpf(5)]:
        a31, a21 = psi(3, 1, s), psi(2, 1, s)
        row("C21", "Property 3 counterexample (n1,n2,n3)=(3,2,1)", f"s={mp.nstr(s, 3)}",
            f"claim D_31 <= D_21", f"D_31={mp.nstr(a31, 10)}, D_21={mp.nstr(a21, 10)}",
            "FAIL" if a31 > a21 else "OK", "(a) holds (n1 > n3); (b) holds for reverse hazards (C18)")
    log("C22 limits of the past measure: s -> 0 gives ln(n/m) + m/n - 1; s -> inf gives H_tot")
    for (n, m) in [(3, 1), (2, 5)]:
        lo, hi = past_closed(n, m, mp.mpf("1e-8")), past_closed(n, m, mp.mpf(80))
        lim0 = mp.log(mp.mpf(n) / m) + mp.mpf(m) / n - 1
        row("C22", "past measure limits", f"n={n},m={m}", f"lim0={mp.nstr(lim0, 10)}, H_tot={mp.nstr(kl_gamma_total(n, m), 10)}",
            f"Hpast(1e-8)={mp.nstr(lo, 10)}, Hpast(80)={mp.nstr(hi, 10)}",
            "OK" if abs(lo - lim0) < 1e-6 and abs(hi - kl_gamma_total(n, m)) < 1e-6 else "FAIL")
    log("C23 derivative D'(s) = lambda_n(s)[D(s) - (r - 1 - ln r)] near s = 0 (conditioning of the inversion)")
    lamG = lambda a, s: s ** (a - 1) * mp.e ** (-s) / mp.gammainc(a, s)
    for (n, m) in [(3, 1), (3, 2), (2, 3), (1, 3)]:
        for s in [mp.mpf("1e-6"), mp.mpf("0.1"), mp.mpf(1)]:
            r = lamG(m, s) / lamG(n, s)
            dD = lamG(n, s) * (psi(n, m, s) - (r - 1 - mp.log(r)))
            row("C23", "D'(s)", f"n={n},m={m},s={mp.nstr(s, 3)}", "", mp.nstr(dD, 8),
                "OK" if dD < 0 else "FAIL", "D'(0+) is 0 when min(n,m) >= 2, -1 when m = 1 < n, -inf when n = 1 < m")



# ---------------------------------------------------------------- C24 (new)
def _closed_scaled_f64(n, m, s):
    """Double-precision closed form with the exact scaled recurrence (integer n, m); the
    'Alternative C' of the design, kept to document its accuracy."""
    from scipy import special

    eG = lambda a: math.factorial(a - 1) * sum(s ** j / math.factorial(j) for j in range(a))
    if s < 700:
        eJ = math.log(s) + special.exp1(s) * math.exp(s)
    else:
        eJ = math.log(s) + sum((-1) ** j * math.factorial(j) / s ** (j + 1) for j in range(12))
    for a in range(1, n):
        eJ = s ** a * math.log(s) + a * eJ + eG(a)
    return math.log(eG(m) / eG(n)) + (n - m) * eJ / eG(n)


def _check_C24(quick=False):
    log("C24 double-precision backend against the mp backend (calibration grid)")
    orders = [0.5, 1, 2, 3, 5, 10, 20] if not quick else [0.5, 2, 5, 20]
    svals = [1e-6, 1e-3, 0.1, 0.5, 1, 1.9, 2.1, 5, 20, 100, 500, 2000, 1e4, 1e5, 1e6, 1e8]
    if quick:
        svals = [1e-6, 0.1, 1, 2.1, 20, 500, 1e5, 1e8]
    worst = {"D": (0.0, None), "D_prime": (0.0, None), "D_past": (0.0, None), "D_kvl": (0.0, None)}
    npts = {k: 0 for k in worst}

    def upd(name, rel, where):
        npts[name] += 1
        if rel > worst[name][0]:
            worst[name] = (rel, where)

    for n in orders:
        for m in orders:
            if n == m:
                continue
            Df = dv.D(n, m, np.array(svals))
            Pf = dv.D_prime(n, m, np.array(svals))
            for s, a, b in zip(svals, Df, Pf):
                ra = float(dv.D(n, m, s, backend="mp", dps=25))
                rb = float(dv.D_prime(n, m, s, backend="mp", dps=25))
                upd("D", abs(a - ra) / abs(ra), (n, m, s))
                upd("D_prime", abs(b - rb) / abs(rb), (n, m, s))
            sp = [x for x in svals if x <= 1e6]
            Qf = dv.D_past(n, m, np.array(sp))
            for s, a in zip(sp, Qf):
                ra = float(dv.D_past(n, m, s, backend="mp", dps=25))
                upd("D_past", abs(a - ra) / abs(ra), (n, m, s))
    for n in orders:
        for (k, l) in [(1, 2), (2, 5), (3, 1), (4, 2)]:
            Kf = dv.D_kvl(n, k, l, np.array(svals))
            for s, a in zip(svals, Kf):
                ra = float(dv.D_kvl(n, k, l, s, backend="mp", dps=25))
                upd("D_kvl", abs(a - ra) / abs(ra), (n, (k, l), s))
    for name, (rel, where) in worst.items():
        log(f"    {name}: max relative error {rel:.2e} over {npts[name]} points (at {where})")
        row("C24", "double-precision backend (not in paper)", f"{name}; orders {orders}; s in [1e-6, 1e8]",
            "target 1e-10", f"max rel. error {rel:.2e} over {npts[name]} points", "OK" if rel <= 1e-10 else "FAIL",
            f"worst at {where}")
    log("C24b closed form with the exact scaled recurrence in double precision, (n, m) = (3, 1)")
    for s in [100.0, 1e3, 1e4, 1e6]:
        ref = float(dv.D(3, 1, s, backend="mp", dps=30))
        a = _closed_scaled_f64(3, 1, s)
        b = float(dv.D(3, 1, s))
        log(f"    s={s:g}: closed form rel. error {abs(a - ref) / ref:.1e}; library {abs(b - ref) / ref:.1e}")
        row("C24", "closed form in double precision (design Alternative C)", f"n=3,m=1,s={s:g}",
            f"{a:.13e}", mp.nstr(mp.mpf(ref), 14), "info",
            f"closed-form rel. error {abs(a - ref) / ref:.1e}; library float backend {abs(b - ref) / ref:.1e}")


# ---------------------------------------------------------------- driver
def run_all(out_dir="results", quick=False, verbose=False):
    """Run checks C1-C24; write ``verification_results.csv`` and ``verification_log.txt`` to
    ``out_dir``.  Returns the list of row dicts."""
    global _VERBOSE
    _VERBOSE = verbose
    LOG.clear()
    ROWS.clear()
    old = mp.mp.dps
    mp.mp.dps = 30
    t0 = time.time()
    try:
        from . import __version__

        log(f"krecord-kl {__version__}; Python {platform.python_version()}; numpy {np.__version__}; "
            f"scipy {scipy.__version__}; mpmath {mp.__version__}; quick={quick}")
        _review_main(quick)
        _review_supplementary(quick)
        _check_C24(quick)
    finally:
        mp.mp.dps = old
    log(f"rows: {len(ROWS)}; wall time {time.time() - t0:.1f} s")
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "verification_results.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        for r in ROWS:
            w.writerow({k: (mp.nstr(v, 15) if isinstance(v, mp.mpf) else v) for k, v in r.items()})
    with open(os.path.join(out_dir, "verification_log.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(LOG) + "\n")
    return list(ROWS)
