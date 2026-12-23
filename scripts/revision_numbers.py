#!/usr/bin/env python
r"""Compute every number printed in the revised manuscript and write them as LaTeX macros.

Usage::

    python scripts/revision_numbers.py [--out-dir manuscript/revised (to-submit)]

Writes ``numbers.tex`` (one ``\setval{key}{printed value}`` per number; the manuscript
prints each through ``\val{key}``) and ``numbers_full.csv`` (key, printed value, value
at 15 significant digits, source).  Theory values come from the ``krecord_kl`` library
on the mp backend at ``DPS`` digits, checked against the double-precision backend.
Application values are read from the committed case-study results in
``results/apps/<case>/`` and from the cross-check files in ``crosscheck/``.  Statements
the manuscript makes about the values are asserted, so the script fails instead of
writing numbers that contradict the text.  The output is deterministic.
"""
from __future__ import annotations

import argparse
import csv
import io
import math
import re
import sys
from decimal import ROUND_HALF_EVEN, Decimal
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import mpmath as mp  # noqa: E402

import krecord_kl as kk  # noqa: E402
from krecord_kl import bounds as kb  # noqa: E402
from krecord_kl import characterization as kc  # noqa: E402
from krecord_kl import measures as km  # noqa: E402
from krecord_kl.parents import Exponential  # noqa: E402

DPS = 30
FLOAT_RTOL = 1e-9
APPS = ROOT / "results" / "apps"


def _dec(x):
    return Decimal(mp.nstr(mp.mpf(x), 25, strip_zeros=False)) if not isinstance(x, (int, Decimal)) else Decimal(x)


def fixed(x, decimals):
    q = _dec(x).quantize(Decimal(1).scaleb(-decimals), rounding=ROUND_HALF_EVEN)
    if q == 0:
        q = abs(q)
    return f"{q:.{decimals}f}"


def sig(x, digits):
    """digits significant digits, positional notation, thin-space thousands."""
    d = _dec(x)
    if d == 0:
        return "0"
    e = d.adjusted()
    q = d.quantize(Decimal(1).scaleb(e - digits + 1), rounding=ROUND_HALF_EVEN)
    s = f"{q:f}"
    neg = s.startswith("-")
    s = s.lstrip("-")
    ip, _, fp = s.partition(".")
    if len(ip) > 4:
        groups = []
        while len(ip) > 3:
            groups.insert(0, ip[-3:])
            ip = ip[:-3]
        groups.insert(0, ip)
        ip = "\\,".join(groups)
    out = ip + ("." + fp if fp else "")
    return ("-" if neg else "") + out


def sci(x, digits):
    d = _dec(x)
    e = d.adjusted()
    m = (d.scaleb(-e)).quantize(Decimal(1).scaleb(-(digits - 1)), rounding=ROUND_HALF_EVEN)
    if abs(m) >= 10:
        m, e = m / 10, e + 1
    mant = f"{m:f}"
    return f"\\ensuremath{{{mant}\\times 10^{{{e}}}}}"


def close(a, b, rtol=FLOAT_RTOL):
    a, b = float(a), float(b)
    return abs(a - b) <= rtol * max(1.0, abs(a), abs(b))


def full(x):
    if isinstance(x, str):          # text keys (commit ids, given strings) stay text (review finding M41)
        return x
    try:
        return mp.nstr(mp.mpf(x), 15)
    except (TypeError, ValueError):
        return str(x)


class Collector:
    def __init__(self):
        self.items = []  # (key, printed, full, source)
        self.keys = set()

    def _add(self, key, printed, value, source):
        assert key not in self.keys, key
        self.keys.add(key)
        self.items.append((key, printed, full(value), source))

    def given(self, key, text):
        self._add(key, str(text), str(text), "input parameter")

    def fix(self, key, x, decimals, source):
        self._add(key, fixed(x, decimals), x, source)

    def sig(self, key, x, digits, source):
        self._add(key, sig(x, digits), x, source)

    def sci(self, key, x, digits, source):
        self._add(key, sci(x, digits), x, source)

    def count(self, key, n, source):
        self._add(key, str(int(n)), int(n), source)

    def text(self, key, text, source):
        self._add(key, text, text, source)


def rows(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def one(rs, **kw):
    hit = [r for r in rs if all(str(r[k]) == str(v) for k, v in kw.items())]
    assert len(hit) == 1, (kw, len(hit))
    return hit[0]


def f(r, col):
    return float(r[col])


# ---------------------------------------------------------------- theory
def theory(c):
    mpD = lambda n, m, s: kk.D(n, m, s, backend="mp", dps=DPS)  # noqa: E731
    for (n, m) in ((3, 1), (2, 1)):
        tot = kk.total_kl(n, m, backend="mp", dps=DPS)
        assert close(tot, kk.total_kl(n, m))
        c.fix(f"thy.tot{n}{m}", tot, 4, f"total_kl({n}, {m}, mp)")
    with mp.workdps(DPS):
        lim = mp.log(3) + mp.mpf(1) / 3 - 1
    Dp = kk.D_past(3, 1, 1e-6, backend="mp", dps=DPS)
    assert abs(float(Dp) - float(lim)) < 1e-5
    c.fix("thy.pastlim31", lim, 4, "ln 3 + 1/3 - 1 (limit of D_past(3, 1, u) as u -> 0)")
    kvl = kk.D_kvl(1, 2, 5, 3.0, backend="mp", dps=DPS)
    with mp.workdps(DPS):
        r = mp.mpf(5) / 2
        assert abs(kvl - (r - 1 - mp.log(r))) < mp.mpf(10) ** -25
    c.fix("thy.kvl125", kvl, 4, "D_kvl(1, 2, 5, s, mp) = r - 1 - ln r, r = 5/2")
    for n in (2, 3, 5):
        with mp.workdps(DPS):
            th = mp.e ** mp.digamma(n)
        c.fix(f"thy.epsi{n}", th, 4, f"exp(psi({n}))")
    # Proposition 5.4 in both directions: H_tot <= ln(f_n/f_m)(t) iff (n - m)(ln s - psi(n)) >= 0
    with mp.workdps(DPS):
        for (n, m) in ((3, 1), (1, 2), (2, 5)):
            th = mp.e ** mp.digamma(n)
            tot = kk.total_kl(n, m, backend="mp", dps=DPS)
            for s_ in (th / 2, th * 2):
                lr = mp.loggamma(m) - mp.loggamma(n) + (n - m) * mp.log(s_)
                assert (tot <= lr) == ((n > m) == (s_ >= th)), (n, m, s_)
    a, b = mpD(3, 1, 1), mpD(2, 1, 1)
    assert a > b
    c.fix("thy.D31at1", a, 4, "D(3, 1, 1, mp)")
    c.fix("thy.D21at1", b, 4, "D(2, 1, 1, mp)")
    # conditioning of the inversion near s = 0 for min(n, m) >= 2
    s0 = 1e-7
    h0 = float(kk.D(3, 2, s0))
    kap = kc.condition_number(3, 2, 1, s0, h0)
    assert 1e6 < kap < 1e7
    c.sci("thy.kappa", kap, 2, "condition_number(3, 2, 1, 1e-7, D(3, 2, 1e-7))")
    c.text("thy.kappaS", "\\ensuremath{10^{-7}}", "input parameter")
    # large-s expansion: coefficients of (2, 1) and the accuracy of the leading term at s = 100
    co = kk.asymptotic_coeffs(2, 1)
    fr = [Fraction(float(x)).limit_denominator(1000) for x in co[2:6]]
    assert fr == [Fraction(1, 2), Fraction(-4, 3), Fraction(13, 4), Fraction(-46, 5)], fr
    for i, q in enumerate(fr, start=2):
        assert abs(float(co[i]) - q.numerator / q.denominator) < 1e-12
    D100 = mpD(3, 1, 100)
    lead = mp.mpf(4) / (2 * 100 ** 2)
    two = lead + (4 * (3 - 3) - mp.mpf(8) / 3) / mp.mpf(100) ** 3
    c.sci("thy.D31at100", D100, 4, "D(3, 1, 100, mp)")
    c.sci("thy.lead31at100", lead, 4, "d^2/(2 s^2) at d = 2, s = 100")
    c.sci("thy.two31at100", two, 4, "two-term expansion at d = 2, n = 3, s = 100")
    assert abs(two - D100) < abs(lead - D100)
    # Example: exponential parent, two pairs, three times (Table 2)
    P = Exponential(rate=1.5)
    c.given("ex.a", "1.5")
    c.given("ex.k", 2)
    for i, t in enumerate(("0.2", "0.7", "1.4"), start=1):
        c.given(f"ex.t{i}", t)
        s = km.gamma_scale_point(P, 2, t, backend="mp", dps=DPS)
        c.fix(f"ex.s{i}", s, 4, f"gamma_scale_point(Exponential(1.5), 2, {t}, mp)")
        for tag, (n, m) in (("A", (2, 5)), ("B", (3, 1))):
            H = km.residual_kl(P, n, m, 2, t, backend="mp", dps=DPS)
            ratio = km.hazard_ratio(P, n, m, 2, t, backend="mp", dps=DPS)
            with mp.workdps(DPS + 10):
                L = mp.log(ratio)
                rho = 1 / ratio
                R = rho - 1 - mp.log(rho)
            b1 = kb.residual_hazard_bound(P, n, m, 2, float(t))
            bd = kb.residual_derivative_bound(P, n, m, 2, float(t))
            assert close(H, km.residual_kl(P, n, m, 2, float(t)))
            assert close(L, b1.bound) and close(R, bd.bound) and b1.holds and bd.holds
            assert H <= R
            if n < m:
                assert 0 < H <= L and R < L
            else:
                assert L <= 0
            c.fix(f"ex.H{tag}{i}", H, 4, f"residual_kl(Exponential(1.5), {n}, {m}, 2, {t}, mp)")
            c.fix(f"ex.L{tag}{i}", L, 4, f"ln hazard_ratio(Exponential(1.5), {n}, {m}, 2, {t}, mp)")
            c.fix(f"ex.R{tag}{i}", R, 4, f"rho - 1 - ln rho at (Exponential(1.5), {n}, {m}, 2, {t})")
    Hkey = km.residual_kl(P, 3, 1, 2, "0.7", backend="mp", dps=DPS)
    c.fix("ex.key", Hkey, 10, "residual_kl(Exponential(1.5), 3, 1, 2, 0.7, mp)")


# ---------------------------------------------------------------- inference and design
def design(c):
    # expected numbers of k-record values among N observations (R2)
    for N in (100,):
        for k in (1, 2):
            e = 1 + sum(Fraction(k, i) for i in range(k + 1, N + 1))
            c.fix(f"des.recN{N}k{k}", mp.mpf(e.numerator) / e.denominator, 3, f"1 + sum k/i, N = {N}, k = {k}")
    # efficiency ratio of records-only to full-sample at equal cost (R9)
    for tag, p in (("a", "0.5"), ("b", "0.1"), ("c", "0.01"), ("d", "0.001")):
        c.given(f"des.p{tag}", p)
        with mp.workdps(DPS):
            pp = mp.mpf(p)
            c.fix(f"des.eff{tag}", mp.log(1 / pp) / (1 - pp), 3, f"ln(1/p)/(1 - p), p = {p}")
    # indistinguishability radius (R10), from the design case study
    rr = rows(APPS / "design/tables/radius.csv")
    r21 = one(rr, n=2, m=1, eps=0.01, sided="one")
    rad = f(r21, "s_eps")
    assert abs(float(kk.D(2, 1, rad)) - 0.01) < 1e-10
    c.given("des.eps", "0.01")
    c.fix("des.radius", rad, 3, "results/apps/design/tables/radius.csv (2, 1, 0.01, one)")
    c.fix("des.asym", f(r21, "asymptote"), 3, "radius.csv asymptote |d|/sqrt(2 eps)")
    c.sig("des.radpn", f(r21, "cond_prob_n"), 3, "radius.csv cond_prob_n")
    c.sig("des.radpm", f(r21, "cond_prob_m"), 3, "radius.csv cond_prob_m")
    r12 = one(rr, n=1, m=2, eps=0.01, sided="one")
    assert f(r12, "s_eps") < rad and close(one(rr, n=1, m=2, eps=0.01, sided="two")["s_eps"], rad)
    c.fix("des.radius12", f(r12, "s_eps"), 3, "radius.csv (1, 2, 0.01, one)")
    d12 = kk.D(1, 2, round(rad, 3), backend="mp", dps=DPS)
    assert d12 < 0.01
    c.sig("des.D12rad", d12, 2, "D(1, 2, radius rounded to 3 decimals, mp)")
    t5150, t5051 = kk.total_kl(51, 50, backend="mp", dps=DPS), kk.total_kl(50, 51, backend="mp", dps=DPS)
    assert t5150 <= 0.01 < t5051
    c.sig("des.tot5150", t5150, 4, "total_kl(51, 50, mp)")
    c.sig("des.tot5051", t5051, 5, "total_kl(50, 51, mp)")
    # necessary numbers of replicates (R8)
    rp = one(rows(APPS / "design/tables/replicates.csv"), n=2, m=1, s=1.0, alpha=0.05, beta=0.05)
    c.given("des.alpha", "0.05")
    c.sig("des.repA", f(rp, "a_values_R"), 4, "replicates.csv a_values_R (2, 1, s = 1, 0.05, 0.05)")
    c.sig("des.repB", f(rp, "b_sequences_R"), 4, "replicates.csv b_sequences_R")
    c.sig("des.repC", f(rp, "c_sequences_R"), 4, "replicates.csv c_sequences_R")
    assert f(rp, "c_sequences_R") < f(rp, "b_sequences_R") < f(rp, "a_values_R")
    c.count("des.npA", int(float(rp["a_np_simulated_R"])), "replicates.csv a_np_simulated_R (optional item O3)")
    c.count("des.npsims", int(float(rp["np_simulations"])), "replicates.csv np_simulations")
    assert int(float(rp["a_np_simulated_R"])) >= f(rp, "a_values_R")
    c.fix("des.npratio", int(float(rp["a_np_simulated_R"])) / f(rp, "a_values_R"), 1, "a_np_simulated_R / a_values_R")
    # coverage study
    cov = rows(APPS / "design/tables/coverage.csv")
    c.count("des.cells", len(cov), "coverage.csv rows")
    def _list(vals):
        v = [f"{x:g}" for x in sorted(vals)]
        return v[0] if len(v) == 1 else ", ".join(v[:-1]) + " and " + v[-1]
    c.text("des.ps", _list({float(r["p"]) for r in cov if r["route"] in ("cp-upper", "np-bootstrap")}), "coverage.csv p (Clopper-Pearson and bootstrap routes)")
    c.text("des.Ns", _list({float(r["N"]) for r in cov if r["route"] in ("cp-upper", "np-bootstrap")}), "coverage.csv N")
    _names = {"exponential(a=1)": "exponential (rate 1)", "weibull(c=2)": "Weibull (shape 2)",
              "lognormal(0,1)": "lognormal (log-mean 0, log-standard deviation 1)", "gev(xi=0.1)": "GEV (shape 0.1)"}
    _par = sorted({r["parent"] for r in cov}, key=list(_names).index)
    c.text("des.parents", ", ".join(_names[x] for x in _par[:-1]) + " and " + _names[_par[-1]], "coverage.csv parents")
    c.text("des.Rs", _list({float(r["R"]) for r in cov if r["route"] in ("garwood-pass", "negbin-stopping")}), "coverage.csv R")
    reps = {r["route"]: int(float(r["reps"])) for r in cov}
    other = {v for k, v in reps.items() if k not in ("gev-return-level", "weibull-param-bootstrap")}
    assert len(other) == 1
    c.count("des.repsmax", other.pop(), "coverage.csv reps (all other routes)")
    c.count("des.repsweib", reps["weibull-param-bootstrap"], "coverage.csv reps (Weibull parametric bootstrap)")
    c.count("des.repsmin", reps["gev-return-level"], "coverage.csv reps (GEV return level)")
    short = [r for r in cov if f(r, "coverage") < f(r, "nominal") - 3 * f(r, "coverage_se")]
    c.count("des.short", len(short), "coverage.csv rows below nominal by more than 3 SE")
    # "four standard routes" in Section S4.4 of the supplementary material (review finding O26)
    assert {"np-bootstrap", "weibull-param-bootstrap", "product-limit", "gev-return-level"} <= {r["route"] for r in cov}
    gf = [r for r in short if r["route"] == "garwood-fixed"]
    npb = sorted((r for r in short if r["route"] == "np-bootstrap"), key=lambda r: int(float(r["N"])))
    assert len(gf) == 1 and len(npb) == 2 and len(short) == 3
    c.fix("des.covGF", f(gf[0], "coverage"), 3, "coverage.csv garwood-fixed")
    c.count("des.covGF.R", int(float(gf[0]["R"])), "coverage.csv garwood-fixed R (short cell)")
    c.count("des.covGF.len", int(float(gf[0]["length"])), "coverage.csv garwood-fixed length")
    gf_all = [r for r in cov if r["route"] == "garwood-fixed"]
    gf_ok = [r for r in gf_all if r is not gf[0]]
    assert len(gf_ok) == 1 and abs(float(gf_ok[0]["p"]) - math.exp(-1)) < 1e-3
    c.count("des.covGF.R2", int(float(gf_ok[0]["R"])), "coverage.csv garwood-fixed R (other cell)")
    c.fix("des.covGF2", f(gf_ok[0], "coverage"), 3, "coverage.csv garwood-fixed coverage (other cell)")
    c.fix("des.covNP50", f(npb[0], "coverage"), 3, "coverage.csv np-bootstrap N = 50")
    c.fix("des.covNP200", f(npb[1], "coverage"), 3, "coverage.csv np-bootstrap N = 200")
    c.count("des.npN50", int(float(npb[0]["N"])), "coverage.csv np-bootstrap N (smaller short cell)")
    c.count("des.npN200", int(float(npb[1]["N"])), "coverage.csv np-bootstrap N (larger short cell)")
    rb = rows(APPS / "design/tables/readback.csv")
    c.sci("des.readback", max(f(r, "rel_error") for r in rb), 2, "readback.csv max rel_error")
    # retention measure of ECOMOR treaties (Proposition E), Table 3
    for i, mu in enumerate(("0.5", "1", "2", "5", "10", "50"), start=1):
        c.given(f"ret.mu{i}", mu)
        for (r, rp_) in ((1, 2), (2, 3), (5, 6)):
            v = kk.D_past(r + 1, rp_ + 1, float(mu), backend="mp", dps=DPS)
            assert close(v, kk.D_past(r + 1, rp_ + 1, float(mu)))
            c.sig(f"ret.r{r}.mu{i}", v, 4, f"D_past({r + 1}, {rp_ + 1}, {mu}, mp)")
    for (r, rp_) in ((1, 2), (2, 3), (5, 6)):
        c.sig(f"ret.tot{r}", kk.total_kl(r + 1, rp_ + 1, backend="mp", dps=DPS), 4, f"total_kl({r + 1}, {rp_ + 1}, mp)")


# ---------------------------------------------------------------- numerics and cross-checks
def numerics(c):
    acc = [r for r in rows(ROOT / "results/diagrams/accuracy_map.csv") if r["rel_error"].strip()]
    # "Five regimes are used" (review finding O26): the branches of the float evaluation drawn in regime_map.csv
    assert len({r["regime"] for r in rows(ROOT / "results/diagrams/regime_map.csv")}) == 5
    wD = max(f(r, "rel_error") for r in acc if r["function"] == "D")
    wP = max(f(r, "rel_error") for r in acc if r["function"] == "D_prime")
    wAll = max(f(r, "rel_error") for r in acc)
    assert wAll == wP and wAll < 1e-10
    svals = [f(r, "s") for r in acc if r["s"].strip()]
    for key, v in (("num.smin", min(svals)), ("num.smax", max(svals))):
        e = round(math.log10(v))
        assert abs(v - 10.0 ** e) < 1e-9 * v
        c.text(key, f"\\ensuremath{{10^{{{e}}}}}", "results/diagrams/accuracy_map.csv, range of s")
    c.sci("num.worstD", wD, 2, "results/diagrams/accuracy_map.csv, D")
    c.sci("num.worstDp", wP, 2, "results/diagrams/accuracy_map.csv, D_prime (largest of all functions)")
    # the extended cases at the edges of the regimes (review of 16 December 2026): largest error of all of them
    ext = rows(ROOT / "results/calibration/extended_cases.csv")
    wExt = max(f(r, "rel_error") for r in ext)
    gExt = {r["group"] for r in ext if f(r, "rel_error") == wExt}
    assert wP < wExt < 1e-10 and gExt == {"D', just below s_asym"}, (wExt, gExt)
    c.sci("num.worstDpExt", wExt, 2, "results/calibration/extended_cases.csv, largest rel_error (D', just below s_asym)")
    R = rows(ROOT / "crosscheck/r/comparison.csv")
    assert all(r["mp_status"] == "ok" for r in R)
    c.count("num.Rpoints", len(R), "crosscheck/r/comparison.csv rows (all mp_status ok)")
    dig = sorted(float(r["digits_mp"]) for r in R)
    med = (dig[len(dig) // 2] + dig[(len(dig) - 1) // 2]) / 2
    c.fix("num.Rmed", med, 1, "median digits_mp")
    A = rows(ROOT / "crosscheck/julia/out/arb_results.csv")
    c.count("num.Arb", len(A), "crosscheck/julia/out/arb_results.csv rows")
    fl = [r for r in A if r["float_ok"].strip().lower() in ("true", "false")]
    bad = [r for r in fl if r["float_ok"].strip().lower() == "false"]
    assert len(bad) == 1 and r_is(bad[0], "Dprime", 240, 239, 1)
    inf_ok = [r for r in fl if r["float_relerr_ball"].strip() == "overflow"]
    assert len(inf_ok) == 3 and all(r["float_ok"].strip().lower() == "true" and r["quantity"] == "corollary_D_bound"
                                    and "beyond the double range" in r["note"] for r in inf_ok)
    nofloat = [r for r in A if r["float_ok"].strip().lower() not in ("true", "false")]
    assert all(r["float_value"].strip() in ("", "nan") for r in nofloat)
    c.count("num.ArbFloat", len(fl), "rows with a float verdict")
    c.count("num.ArbFloatFin", len(fl) - len(bad) - len(inf_ok), "float_ok true with a finite float value")
    c.count("num.ArbInf", len(inf_ok), "float value +inf, exact value beyond the double range (float_ok true)")
    c.count("num.ArbNoFloat", len(nofloat), "rows compared at arbitrary precision only (no float value)")
    mpok = [r for r in A if r["mp_ok"].strip().lower() == "true"]
    mpall = [r for r in A if r["mp_ok"].strip().lower() in ("true", "false")]
    assert len(mpok) == len(mpall)
    c.count("num.ArbMp", len(mpok), "rows with mp_ok true (all mp rows)")
    mperr = max(ball_upper(r["mp_relerr_ball"]) for r in mpok)
    assert mperr < 1e-40
    c.sci("num.ArbMpErr", mperr, 2, "largest upper end of mp_relerr_ball over the mp rows")
    L = rows(ROOT / "crosscheck/lean/audit_axioms.csv")
    std = {"propext", "Classical.choice", "Quot.sound"}
    assert all(set(r["axioms"].split()) <= std for r in L)
    c.count("num.Lean", len(L), "crosscheck/lean/audit_axioms.csv rows (standard axioms only)")
    from krecord_kl import divergence as dv
    # constants quoted in Section S3 of the supplementary material
    assert dv.CANCEL_MAX == 1e3 and dv.NEAR_DIAGONAL == 0.25 and dv.S_SMALL == 1.0
    assert dv.GL_MAX_ORDER == 60.0 and dv.ASYM_TOL == 1e-15 and dv.ASYM_ORDER == 12
    # calibration grid and reference precisions quoted in Section S3 (scripts/calibrate.py, crosscheck/)
    import re
    import importlib.util
    spec = importlib.util.spec_from_file_location("calibrate", ROOT / "scripts/calibrate.py")
    cal = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cal)
    orders = sorted(set(cal.ORDERS))
    assert sorted({float(r["n"]) for r in acc if r["n"].strip() and r["function"] == "D"}) == [float(o) for o in orders]
    c.text("num.orders", "\\{" + ", ".join(f"{o:g}" for o in orders) + "\\}", "scripts/calibrate.py ORDERS")
    c.count("num.npairs", len(orders) * (len(orders) - 1), "ordered pairs of distinct ORDERS")
    c.count("num.nsvals", len(cal.SVALS), "scripts/calibrate.py SVALS")
    src = (ROOT / "scripts/calibrate.py").read_text(encoding="utf-8")
    dps = sorted({int(x) for x in re.findall(r'backend="mp", dps=(\d+)', src)})
    c.count("num.mpdps", min(dps), "scripts/calibrate.py reference precision (digits)")
    rsrc = (ROOT / "crosscheck/r/krecord_mpfr.R").read_text(encoding="utf-8")
    c.count("num.Rbits", int(re.search(r"KR_PREC <- (\d+)L", rsrc).group(1)), "crosscheck/r/krecord_mpfr.R KR_PREC")
    jsrc = "".join(p.read_text(encoding="utf-8") for p in sorted((ROOT / "crosscheck/julia").glob("*.jl")))
    precs = [int(x) for x in re.search(r"const PRECS = \(([0-9, ]+)\)", jsrc).group(1).split(",")]
    c.count("num.Arbbits0", min(precs), "crosscheck/julia PRECS (smallest)")
    c.count("num.Arbbits1", max(precs), "crosscheck/julia PRECS (largest)")


def ball_upper(text):
    """Upper end of |x| for an Arb ball printed as '[mid +/- rad]' or '[+/- rad]'."""
    import re
    m = re.match(r"\[\s*([-+0-9.eE]+)?\s*(?:\+/-\s*([-+0-9.eE]+))?\s*\]", text.strip())
    assert m, text
    mid = abs(float(m.group(1))) if m.group(1) else 0.0
    rad = float(m.group(2)) if m.group(2) else 0.0
    return mid + rad


def r_is(r, q, n, m, s):
    return r["quantity"] == q and float(r["n"]) == n and float(r["m"]) == m and float(r["s"]) == s


# ---------------------------------------------------------------- applications
def reliability(c):
    import re as _re
    _m = _re.search(r"Weibull bootstrap: (\d+) of (\d+) refits converged", (APPS / "reliability/run_log.txt").read_text(encoding="utf-8"))
    c.count("cs1.bootB", int(_m.group(2)), "reliability run_log.txt Weibull bootstrap refits requested")
    assert _m.group(1) == _m.group(2), "the supplement says all Weibull bootstrap refits converged"
    card = {r["field"]: r["value"] for r in rows(APPS / "reliability/tables/data_card.csv")}
    c.count("cs1.N", int(card["n"]), "reliability data_card n")
    co = rows(APPS / "reliability/tables/coordinates.csv")
    cp = one(co, t="1.0", k=1, method="Clopper-Pearson (exact)", n=2, m=1)
    wb = one(co, t="1.0", k=1, method="Weibull parametric bootstrap", n=2, m=1)
    c.given("cs1.t", "1.0")
    for tag, r in (("cp", cp), ("wb", wb)):
        c.sig(f"cs1.F{tag}", f(r, "F"), 3, f"coordinates.csv F ({r['method']})")
        c.sig(f"cs1.F{tag}lo", f(r, "F_low"), 3, "coordinates.csv F_low")
        c.sig(f"cs1.F{tag}hi", f(r, "F_high"), 3, "coordinates.csv F_high")
    c.fix("cs1.M", f(cp, "measure"), 3, "coordinates.csv measure (CP, k = 1, (2, 1))")
    c.fix("cs1.Mlo", f(cp, "measure_low"), 3, "measure_low")
    c.fix("cs1.Mhi", f(cp, "measure_high"), 3, "measure_high")
    assert f(cp, "measure_low") < f(cp, "measure") < f(cp, "measure_high")
    t13 = one(co, t="1.3", k=1, method="Clopper-Pearson (exact)", n=2, m=1)
    c.given("cs1.t2", "1.3")
    c.sig("cs1.F13", f(t13, "F"), 3, "coordinates.csv F at t = 1.3")
    mpar = rows(APPS / "reliability/tables/matched_parents.csv")
    for r in mpar:
        c.text(f"cs1.shape{r['family']}", r["setting"].replace("sigma", "\\sigma"), "matched_parents.csv setting")
    ms = {round(f(r, "measure_21"), 12) for r in mpar}
    assert len(ms) == 1
    c.fix("cs1.matchM", f(mpar[0], "measure_21"), 3, "matched_parents.csv measure_21 (common)")
    for r in mpar:
        c.fix(f"cs1.B1{r['family']}", f(r, "B1_life"), 3, f"matched_parents.csv B1_life ({r['family']})")
    # the Weibull fitted to the strengths, for comparison with the illustrative shapes (review finding O3): two points
    # of its distribution function (coordinates.csv, t = 1.0 and 1.3) give its shape and scale exactly
    wb = {float(r["t"]): f(r, "F") for r in co if r["method"] == "Weibull parametric bootstrap" and r["k"] == "1"}
    H1, H13 = -math.log1p(-wb[1.0]), -math.log1p(-wb[1.3])
    cw = math.log(H13 / H1) / math.log(1.3)
    lw = H1 ** (-1.0 / cw)
    c.fix("cs1.fitc", cw, 2, "Weibull shape from coordinates.csv F at t = 1.0 and 1.3 (fitted Weibull)")
    c.fix("cs1.B1fit", lw * (-math.log(0.99)) ** (1.0 / cw), 3, "B1 life of the fitted Weibull (same source)")
    # "five destructive designs" (O26): T1-T5; T3/ML and T4/ML are estimators of T3 and T4, not designs
    assert {r["design"].split("/")[0] for r in rows(APPS / "reliability/tables/designs.csv")} == {"T1", "T2", "T3", "T4", "T5"}
    # F wanted at several loads (review finding N12): multiload.csv, fitted Weibull, the larger target error
    from krecord_kl.apps.cases import cs1_reliability as _cs1   # settings from the code constants (M10)
    eps, Ks = _cs1.MULTI_EPS[-1], tuple(_cs1.MULTI_K)
    ml = [r for r in rows(APPS / "reliability/tables/multiload.csv")
          if r["parent"] == "Weibull fit" and float(r["target_rel_rmse"]) == eps]
    assert sorted({int(r["n_loads"]) for r in ml}) == sorted(Ks)
    assert all(float(r["t_low"]) == 1.0 and float(r["t_high"]) == 1.3 for r in ml)

    def destroyed(design, K, scheme=None):
        hit = [r for r in ml if r["design"] == design and int(r["n_loads"]) == K and (scheme is None or scheme in r["scheme"])]
        assert len(hit) == 1, (design, K, scheme, len(hit))
        return f(hit[0], "destroyed_mean")
    t4 = {K: destroyed("T4", K) for K in Ks}
    t5 = {K: destroyed("T5", K) for K in Ks}
    ramp = {K: destroyed("T2", K, "one test to the highest load") for K in Ks}
    t1 = {K: destroyed("T1", K) for K in Ks}
    for d_ in (t4, ramp, t1):                       # independent of the number of loads
        assert max(d_.values()) - min(d_.values()) < 1e-9 * max(d_.values())
    k0, k1 = min(Ks), max(Ks)
    assert all(t4[K] > t5[K] for K in Ks if K < k1) and t4[k1] <= t5[k1]   # T4 pays off only at the most loads
    assert ramp[k0] < t1[k0] < t4[k0]               # one ramped test beats both
    c.fix("cs1.mleps", eps, 1, "cs1_reliability.MULTI_EPS: target relative RMSE at each load")
    c.count("cs1.mlKmin", k0, "cs1_reliability.MULTI_K: fewest loads")
    c.count("cs1.mlKmax", k1, "cs1_reliability.MULTI_K: most loads")
    c.count("cs1.mlTfour", round(t4[k0]), "multiload.csv destroyed_mean (T4, any number of loads)")
    c.count("cs1.mlTfiveMin", round(t5[k0]), "multiload.csv destroyed_mean (T5, fewest loads)")
    c.count("cs1.mlTfiveMax", round(t5[k1]), "multiload.csv destroyed_mean (T5, most loads)")
    c.count("cs1.mlramp", round(ramp[k0]), "multiload.csv destroyed_mean (T2, one test to the highest load)")
    c.count("cs1.mlTone", round(t1[k0]), "multiload.csv destroyed_mean (T1, full test)")
    # record-breaking designs that record the values (review finding M33): simulated, independent of K
    pl = {K: destroyed("T3", K) for K in Ks}
    mlw = {K: destroyed("T3/ML", K) for K in Ks}
    for d_ in (pl, mlw):
        assert max(d_.values()) == min(d_.values())
    assert pl[k0] <= 0.5 * t4[k0] and mlw[k0] <= 0.5 * t4[k0]   # "far less" than record counts
    # the simulated sizes are uncertain by about two sequences, 4-8 fibres (review finding O32): printed to the
    # nearest 5 with "about", beside the number of simulated experiments per size
    c.count("cs1.mlTthreePL", 5 * round(pl[k0] / 5), "multiload.csv destroyed_mean (T3, product limit; simulated), nearest 5")
    c.count("cs1.mlTthreeML", 5 * round(mlw[k0] / 5), "multiload.csv destroyed_mean (T3/ML, Weibull record likelihood; simulated), nearest 5")

    def experiments(design):
        b = {r["basis"] for r in ml if r["design"] == design}
        assert len(b) == 1, (design, b)
        return int(re.search(r"\((\d+) experiments\)", b.pop()).group(1))
    c.count("cs1.mlRepsPL", experiments("T3"), "multiload.csv basis (T3): simulated experiments per size")
    c.count("cs1.mlRepsML", experiments("T3/ML"), "multiload.csv basis (T3/ML): simulated experiments per size")


def climate(c):
    cards = rows(APPS / "climate/tables/data_cards.csv")
    for tag, name in (("fcp", "Fort Collins precipitation"), ("ven", "Venice sea level"), ("fct", "Fort Collins TMAX"),
                      ("cpt", "Central Park TMAX"), ("cpp", "Central Park precipitation"), ("pot", "Potomac discharge")):
        r = one(cards, series=name)
        c.count(f"cs2.{tag}.y0", int(r["first_year"]), f"data_cards first_year ({name})")
        c.count(f"cs2.{tag}.y1", int(r["last_year"]), f"data_cards last_year ({name})")
        if tag == "cpt":
            c.count(f"cs2.{tag}.N", int(r["years"]), f"data_cards years ({name})")
    g = rows(APPS / "climate/tables/gates.csv")
    rej = [r for r in g if r["verdict"] == "rejected"]
    assert {r["series"] for r in rej} == {"Venice sea level", "Fort Collins TMAX"}
    # counts written as words in Section S4.2 of the supplementary material (review finding O26): six series, of which the other four passed the
    # gate; three values per year in the r-largest model
    assert len(cards) == 6 and len({r["series"] for r in cards} - {r["series"] for r in rej}) == 4
    from krecord_kl.apps.cases import cs2_climate as _cs2w
    assert max(_cs2w.VENICE_J) == 3
    c.sig("cs2.rejp", max(f(r, "holm_adjusted") for r in rej), 1, "gates.csv Holm-adjusted p (rejected series)")
    g2 = one(g, series="Fort Collins precipitation", test="G2 lag-1 rank autocorrelation")
    c.sig("cs2.fcpG2raw", f(g2, "p_value"), 2, "gates.csv FC precipitation G2 raw p")
    c.sig("cs2.fcpG2holm", f(g2, "holm_adjusted"), 2, "gates.csv FC precipitation G2 Holm p")
    rl = rows(APPS / "climate/tables/return_levels.csv")
    for tag, name, dg in (("fcp", "Fort Collins precipitation", 4), ("cpt", "Central Park TMAX", 4),
                          ("cpp", "Central Park precipitation", 4), ("pot", "Potomac discharge", 5)):
        r = one(rl, series=name, T=100, k=1, n=2, m=1)
        c.sig(f"cs2.{tag}.t100", f(r, "t_hat"), dg, f"return_levels.csv t_hat ({name}, T = 100)")
        c.sig(f"cs2.{tag}.t100lo", f(r, "t_low"), dg, "t_low")
        c.sig(f"cs2.{tag}.t100hi", f(r, "t_high"), dg, "t_high")
        c.sig(f"cs2.{tag}.ex50", f(r, "true_exceedance_q50"), 2, "true_exceedance_q50")
        c.sig(f"cs2.{tag}.ex05", f(r, "true_exceedance_q05"), 2, "true_exceedance_q05")
        c.sig(f"cs2.{tag}.ex95", f(r, "true_exceedance_q95"), 2, "true_exceedance_q95")
        for end in ("low", "high"):          # profile-likelihood interval (optional item O2); an end can be infinite
            v = f(r, f"t_profile_{end}")
            if math.isinf(v):
                c.text(f"cs2.{tag}.p100{end[:2]}", r"\infty" if v > 0 else r"-\infty", f"t_profile_{end} (not reached)")
            else:
                c.sig(f"cs2.{tag}.p100{end[:2]}", v, dg, f"t_profile_{end}")
    exq = [one(rl, series=nm, T=100, k=1, n=2, m=1) for nm in
           ("Fort Collins precipitation", "Central Park TMAX", "Central Park precipitation", "Potomac discharge")]
    plo = min(f(r_, "true_exceedance_q05") for r_ in exq)
    phi = max(f(r_, "true_exceedance_q95") for r_ in exq)
    c.fix("cs2.D21lo", kk.D(2, 1, -math.log(plo)), 4, "D_{2,1}(-ln p) at the smallest 5 % point of the true exceedance (return_levels.csv)")
    c.fix("cs2.D21hi", kk.D(2, 1, -math.log(phi)), 4, "D_{2,1}(-ln p) at the largest 95 % point of the true exceedance (return_levels.csv)")
    r = one(rl, series="Fort Collins precipitation", T=100, k=1, n=2, m=1)
    c.fix("cs2.D21", f(r, "measure_data_free"), 5, "return_levels.csv measure_data_free, (2, 1), T = 100")
    r3 = one(rl, series="Fort Collins precipitation", T=100, k=1, n=3, m=1)
    c.fix("cs2.D31", f(r3, "measure_data_free"), 5, "return_levels.csv measure_data_free, (3, 1), T = 100")
    assert close(f(r, "measure_data_free"), kk.D(2, 1, math.log(100)))
    vr = rows(APPS / "climate/tables/venice_rlargest.csv")
    v3 = one(vr, J=3, trend="linear in location")
    v1 = one(vr, J=1, trend="linear in location")
    assert all(x["residual_gate"] == "not rejected" for x in vr if x["trend"] == "linear in location")
    c.fix("cs2.ven.trend", 100 * f(v3, "mu1_per_year"), 1, "venice_rlargest.csv 100 mu1 (J = 3, trend)")
    c.fix("cs2.ven.trendse", 100 * f(v3, "mu1_se"), 1, "venice_rlargest.csv 100 mu1_se")
    c.fix("cs2.ven.t100", f(v3, "t100_2011"), 1, "t100_2011 (J = 3, trend)")
    c.fix("cs2.ven.t100lo", f(v3, "t100_low"), 1, "t100_low")
    c.fix("cs2.ven.t100hi", f(v3, "t100_high"), 1, "t100_high")
    c.fix("cs2.ven.w1", f(v1, "t100_width"), 1, "t100_width (J = 1, trend)")
    c.fix("cs2.ven.w3", f(v3, "t100_width"), 1, "t100_width (J = 3, trend)")
    from krecord_kl.apps.cases import cs2_climate as _cs2   # sizes from the code constants (review finding M10)
    nperm, bven = _cs2.NPERM[0], _cs2.VENICE_B[0]
    assert abs(min(f(r, "p_value") for r in rej) - 2 / (nperm + 1)) < 1e-12
    c.count("cs2.nperm", nperm, "cs2_climate.NPERM (full mode): permutations of the gate")
    c.count("cs2.ven.B", bven, "cs2_climate.VENICE_B (full mode): Venice r-largest bootstrap size")
    assert any(k == f"t100_{_cs2.VENICE_YEAR}" for k in v3)
    c.count("cs2.ven.year", _cs2.VENICE_YEAR, "cs2_climate.VENICE_YEAR: year of the Venice 100-year level")
    c.count("cs2.powN", _cs2.POWER["N"], "cs2_climate.POWER['N']: annual maxima per simulated series")
    # simulated series per trend, recovered from the binomial standard errors at slope 0 (every column agrees)
    tp0 = next(r for r in rows(APPS / "climate/figures/trend_power.csv") if f(r, "slope") == 0.0)
    nsim = [f(tp0, k) * (1 - f(tp0, k)) / f(tp0, "se_" + k[len("power_"):]) ** 2 for k in tp0 if k.startswith("power_")]
    npow = round(sorted(nsim)[len(nsim) // 2], -1)
    assert all(abs(x - npow) < 0.01 * npow for x in nsim), nsim
    c.count("cs2.powsims", npow, "trend_power.csv: series per trend, p(1 - p)/se^2 at slope 0 in every column")
    gevB = {int(f(r, "bootstrap_B")) for r in rows(APPS / "climate/tables/return_levels.csv") if r["bootstrap_B"].strip()}
    assert len(gevB) == 1, gevB
    c.count("cs2.gevB", gevB.pop(), "return_levels.csv bootstrap_B (all fits)")
    cards = {r["series"]: r for r in rows(APPS / "climate/tables/data_cards.csv")}
    for key, ser in (("cpt", "Central Park TMAX"), ("fct", "Fort Collins TMAX")):
        assert "whole-degree Fahrenheit grid" in cards[ser]["note"], ser
        c.count(f"cs2.{key}.distinct", int(f(cards[ser], "distinct_maxima")), f"data_cards distinct_maxima ({ser})")
    c.count("cs2.fct.N", int(f(cards["Fort Collins TMAX"], "years")), "data_cards years (Fort Collins TMAX)")
    # the text says that no refit failed (review findings M28, O6); every Venice row must agree
    assert all(int(x["bootstrap_failed"]) == 0 for x in vr), [x["bootstrap_failed"] for x in vr]
    from krecord_kl.apps import checks as _checks
    c.count("cs2.long", _checks._LONG, "checks._LONG: series longer than this use asymptotic nulls")
    vg = [r for r in g if r["series"].startswith("Venice standardised residuals") and r["test"].startswith("G2")]
    assert len(vg) == 3 and all(r["verdict"] == "not rejected" for r in vg)
    c.sig("cs2.ven.g2lo", min(f(r, "p_value") for r in vg), 2, "gates.csv Venice residual G2 raw p (min over J)")
    c.sig("cs2.ven.g2hi", max(f(r, "p_value") for r in vg), 2, "gates.csv Venice residual G2 raw p (max over J)")
    ro = rows(APPS / "climate/tables/records_only_fit.csv")
    full_ = one(ro, series="Central Park TMAX", fit="Gumbel, full series")
    rec = one(ro, series="Central Park TMAX", fit="Gumbel, k = 1 records with times")
    c.count("cs2.cpt.nrec", int(rec["values_used"]), "records_only_fit.csv values_used (records)")
    c.fix("cs2.cpt.serec", f(rec, "loc_se"), 2, "records_only_fit.csv loc_se (records)")
    c.fix("cs2.cpt.sefull", f(full_, "loc_se"), 2, "records_only_fit.csv loc_se (full)")
    c.fix("cs2.cpt.gumsigma", f(full_, "sigma"), 2, "records_only_fit.csv sigma (Gumbel, full series, Central Park TMAX)")
    c.fix("cs2.cpt.ratio", f(rec, "loc_se") / f(full_, "loc_se"), 1, "ratio of the two standard errors")
    tp = rows(APPS / "climate/figures/trend_power.csv")
    hi, zero = one(tp, slope="0.02"), one(tp, slope="0.0")
    c.given("cs2.slope", "0.02")
    c.fix("cs2.powG1", f(hi, "power_G1"), 2, "trend_power.csv power_G1 at slope 0.02")
    c.fix("cs2.powRT3", f(hi, "power_record_trend_k3"), 2, "power_record_trend_k3")
    c.fix("cs2.powRC1", f(hi, "power_record_count_k1"), 2, "power_record_count_k1")
    c.fix("cs2.powRT1", f(hi, "power_record_trend_k1"), 2, "power_record_trend_k1")
    assert f(hi, "power_record_trend_k1") < f(hi, "power_record_trend_k3")
    mid = one(tp, slope="0.008")
    c.given("cs2.slopemid", "0.008")
    c.fix("cs2.powG1mid", f(mid, "power_G1"), 2, "power_G1 at slope 0.008")
    c.fix("cs2.powRT3mid", f(mid, "power_record_trend_k3"), 2, "power_record_trend_k3 at slope 0.008")
    c.fix("cs2.powRC1mid", f(mid, "power_record_count_k1"), 2, "power_record_count_k1 at slope 0.008")
    for row in (mid, hi):
        assert f(row, "power_G1") >= f(row, "power_record_trend_k3") > f(row, "power_record_count_k1")
    c.fix("cs2.nulG1", f(zero, "power_G1"), 3, "power_G1 at slope 0")
    c.fix("cs2.nulRT3", f(zero, "power_record_trend_k3"), 3, "power_record_trend_k3 at slope 0")
    c.fix("cs2.nulRC1", f(zero, "power_record_count_k1"), 3, "power_record_count_k1 at slope 0")


def insurance(c):
    _B = {r["bootstrap_B"] for r in rows(APPS / "insurance/tables/premiums.csv") if r["run"] == "main"}
    assert len(_B) == 1, _B
    c.count("cs3.bootB", float(_B.pop()), "premiums.csv bootstrap_B (main runs; parametric and year-block)")
    cards = rows(APPS / "insurance/tables/data_cards.csv")
    for tag, name in (("dan", "Danish fire"), ("sec", "Secura Re")):
        r = one(cards, portfolio=name)
        c.count(f"cs3.{tag}.N", int(r["claims"]), f"data_cards claims ({name})")
        c.count(f"cs3.{tag}.y0", int(r["first_year"]), "first_year")
        c.count(f"cs3.{tag}.y1", int(r["last_year"]), "last_year")
        c.sig(f"cs3.{tag}.rep", f(r, "reporting_threshold"), 2, "reporting_threshold")
    g = rows(APPS / "insurance/tables/gates.csv")
    for tag, name in (("dan", "Danish fire"), ("sec", "Secura Re")):
        g1 = one(g, portfolio=name, test="G1 Mann-Kendall")
        c.sig(f"cs3.{tag}.tau", f(g1, "statistic"), 2, f"gates.csv Kendall tau ({name})")
        c.sci(f"cs3.{tag}.taup", f(g1, "holm_adjusted"), 2, "gates.csv Holm-adjusted p") if f(g1, "holm_adjusted") < 1e-3 \
            else c.sig(f"cs3.{tag}.taup", f(g1, "holm_adjusted"), 1, "gates.csv Holm-adjusted p")
        assert g1["verdict"] == "rejected"
    pr = rows(APPS / "insurance/tables/premiums.csv")
    dm = one(pr, portfolio="Danish fire", threshold="10.0", run="main", r=1, treaty="ecomor")
    sm = [r for r in pr if r["portfolio"] == "Secura Re" and r["run"] == "main" and r["r"] == "1" and r["treaty"] == "ecomor"]
    assert len(sm) == 1
    sm = sm[0]
    c.fix("cs3.dan.xi", f(dm, "xi"), 3, "premiums.csv xi (Danish, u = 10)")
    c.fix("cs3.dan.xilo", f(dm, "xi_low"), 3, "xi_low")
    c.fix("cs3.dan.xihi", f(dm, "xi_high"), 3, "xi_high")
    c.sig("cs3.dan.frac", f(dm, "frac_param_xi_ge_0_5"), 2, "frac_param_xi_ge_0_5")
    sens = sorted((r for r in pr if r["portfolio"] == "Danish fire" and r["run"] != "main" and r["r"] == "1"
                   and r["treaty"] == "ecomor"), key=lambda r: float(r["threshold"]))
    assert [float(r["threshold"]) for r in sens] == [5.0, 20.0]
    c.sig("cs3.dan.u", f(dm, "threshold"), 2, "premiums.csv threshold (Danish main run)")
    c.sig("cs3.dan.u5", f(sens[0], "threshold"), 1, "premiums.csv threshold (Danish sensitivity)")
    c.sig("cs3.dan.u20", f(sens[1], "threshold"), 2, "premiums.csv threshold (Danish sensitivity)")
    c.fix("cs3.dan.xi5", f(sens[0], "xi"), 3, "premiums.csv xi (Danish, sensitivity u = 5)")
    c.fix("cs3.dan.xi20", f(sens[1], "xi"), 3, "premiums.csv xi (Danish, sensitivity u = 20)")
    c.sig("cs3.dan.med", f(dm, "median"), 3, "premiums.csv median (Danish, ECOMOR r = 1)")
    c.sig("cs3.dan.medlo", f(dm, "median_param_low"), 3, "median_param_low")
    c.sig("cs3.dan.medhi", f(dm, "median_param_high"), 3, "median_param_high")
    # profile-likelihood interval of xi (internal review, Dec 2026): scripts/insurance_profile.py
    xp = rows(APPS / "insurance/tables/xi_profile.csv")
    xp10 = one(xp, portfolio="Danish fire", threshold="10")
    assert close(f(xp10, "xi"), f(dm, "xi"), 1e-8) and close(f(xp10, "wald_low"), f(dm, "xi_low"), 1e-5)
    c.fix("cs3.dan.xiplo", f(xp10, "profile_low"), 3, "xi_profile.csv profile_low (Danish, u = 10)")
    c.fix("cs3.dan.xiphi", f(xp10, "profile_high"), 3, "xi_profile.csv profile_high (Danish, u = 10)")
    c.sig("cs3.dan.med5", f(sens[0], "median"), 3, "premiums.csv median (Danish, ECOMOR r = 1, u = 5)")
    c.sig("cs3.dan.med20", f(sens[1], "median"), 3, "premiums.csv median (Danish, ECOMOR r = 1, u = 20)")
    c.count("cs3.gateB", __import__("krecord_kl.apps.cases.cs3_insurance", fromlist=["GATE_B"]).GATE_B[0], "cs3_insurance.GATE_B (Monte Carlo draws of the gate and dispersion tests)")
    c.fix("cs3.sec.xi", f(sm, "xi"), 3, "premiums.csv xi (Secura)")
    c.sig("cs3.sec.u", f(sm, "threshold"), 2, "premiums.csv threshold (Secura)")
    dd = {(r["portfolio"], r["test"]): r for r in g}
    c.count("cs3.disp.lev20", 20, "gates.csv test 'dispersion above 20' (Danish dispersion level)")
    # Beirlant et al. (2004, Sections 6.2.2 and 6.2.4, pp. 192-198): the exponential-Pareto mixture switches to
    # the Pareto tail at the order statistic X_{n-k,n} with k = 95, the k of minimum estimated AMSE of the Hill
    # estimator (Figure 6.12(b)). The book gives the knot only as this order statistic; in the 371 claims it is
    # 2 580 026 EUR. Checked against the data when the data cache is present.
    c.given("cs3.sec.kopt", "95")
    c.text("cs3.sec.knot", "2.58", "Secura claims, order statistic X_{n-95,n} = 2 580 026 EUR (data cache; asserted below when present)")
    sec = ROOT / "data" / "cache" / "processed" / "secura.csv"
    if sec.exists():
        xs = sorted(float(r["size_eur"]) for r in rows(sec))
        assert len(xs) == 371 and xs[len(xs) - 95 - 1] == 2580026.0, "Secura X_{n-95,n} changed"
    assert ("Danish fire", "dispersion above 20") in dd
    for key, port, test in (("dan1", "Danish fire", "dispersion above 1"), ("dan20", "Danish fire", "dispersion above 20")):
        hv = f(dd[(port, test)], "holm_adjusted")
        c.sig(f"cs3.disp.{key}", hv, 1 if hv < 0.01 else 2, f"insurance gates.csv Holm-adjusted p, {port}, {test}")
    assert f(dd[("Danish fire", "dispersion above 1")], "holm_adjusted") < 0.05
    # both reporting-threshold tests sit at the Monte Carlo floor 1/(B + 1), so the text writes p <=
    from krecord_kl.apps.cases import cs3_insurance as _cs3
    for k in (("Danish fire", "dispersion above 1"), ("Secura Re", "dispersion above 1.2")):
        assert abs(f(dd[k], "p_value") - 1.0 / (_cs3.GATE_B[0] + 1)) < 1e-12
    assert f(dd[("Danish fire", "dispersion above 1")], "holm_adjusted") == f(dd[("Secura Re", "dispersion above 1.2")], "holm_adjusted")
    assert all(f(dd[k], "holm_adjusted") > 0.05 for k in dd if k[1].startswith("dispersion above")
               and k[1] not in ("dispersion above 1", "dispersion above 1.2"))
    rt = rows(APPS / "insurance/tables/retention.csv")
    d20 = one(rt, portfolio="Danish fire", t="20.0", r=1, r_prime=2)
    c.given("cs3.t", "20")
    c.sig("cs3.mu", f(d20, "mu"), 3, "retention.csv mu (Danish, t = 20)")
    c.fix("cs3.M", f(d20, "measure"), 3, "retention.csv measure (1, 2)")
    c.fix("cs3.Mlo", f(d20, "measure_low"), 3, "measure_low")
    c.fix("cs3.Mhi", f(d20, "measure_high"), 3, "measure_high")
    c.sig("cs3.mulo", f(d20, "mu_low"), 3, "retention.csv mu_low (Garwood)")
    c.sig("cs3.muhi", f(d20, "mu_high"), 3, "retention.csv mu_high (Garwood)")
    c.sig("cs3.muyblo", f(d20, "mu_yearblock_low"), 3, "retention.csv mu_yearblock_low")
    c.sig("cs3.muybhi", f(d20, "mu_yearblock_high"), 3, "retention.csv mu_yearblock_high")
    mt = rows(APPS / "insurance/tables/matched_tails.csv")
    gp = one(mt, family="genpareto", r=1)
    ln = [r for r in mt if r["family"] != "genpareto" and r["r"] == "1"]
    assert len(ln) == 1
    ln = ln[0]
    assert abs(f(gp, "retention_12") - f(ln, "retention_12")) < 1e-12
    import re as _re
    src3 = (ROOT / "src/krecord_kl/apps/cases/cs3_insurance.py").read_text(encoding="utf-8")
    lsig = float(_re.search(r'\("lognormal", \{"sigma": ([0-9.]+)\}\)', src3).group(1))
    c.sig("cs3.lnsigma", lsig, 1, "cs3_insurance.py matched-tail lognormal sigma")
    c.fix("cs3.matchM", f(gp, "retention_12"), 3, "matched_tails.csv retention_12 (common)")
    c.sig("cs3.medGP", f(gp, "ecomor_median"), 3, "matched_tails.csv ecomor_median (GPD, r = 1)")
    c.sig("cs3.medLN", f(ln, "ecomor_median"), 3, "matched_tails.csv ecomor_median (lognormal, r = 1)")


# commit ids recorded before the history rewrite of decision D100 -> the same commits after it (same src/)
REWRITTEN_COMMITS = {"a57b947": "ba95d66"}


def software(c):
    c.given("sw.version", kk.__version__)
    commits, trees = set(), set()
    for case in ("reliability", "climate", "insurance", "design"):
        pv = {r["key"]: r["value"] for r in rows(APPS / case / "provenance.csv")}
        commits.add(pv["git_commit"][:7])
        trees.add(pv["src_sha256"])
        assert pv.get("git_code_state", "clean") == "clean", (case, pv.get("git_code_state"))
    assert len(commits) == 1, commits
    recorded = commits.pop()
    # D100 rewrote the history on 16 Dec 2026 to remove the manuscripts, which changed every commit id;
    # the cases recorded the id of the old history, and the tag run-<old id> marks the same commit now
    run = REWRITTEN_COMMITS.get(recorded, recorded)
    # the paper cites the run commit, so the code that produced the results must be the code in this tree
    # (review finding O24): src/ of the working tree must equal src/ of the run commit
    if (ROOT / ".git").exists():
        import shutil
        import subprocess
        gitexe = shutil.which("git")
        assert gitexe, "git is needed to compare src/ with the run commit"
        res = subprocess.run([gitexe, "diff", "--quiet", "--no-textconv", run, "--", "src"], cwd=ROOT)
        assert res.returncode == 0, f"src/ differs from the case-run commit {run}; rerun the cases"
    # and, with or without git history, the content hash of the package recorded by every case (O27)
    from krecord_kl.apps.data.provenance import src_tree_sha256
    assert len(trees) == 1 and trees.pop() == src_tree_sha256(ROOT / "src" / "krecord_kl"), \
        "src/ differs from the code that produced results/apps; rerun the cases"
    c.text("sw.runcommit", run, "results/apps/*/provenance.csv git_commit (all four cases), mapped through "
           "the D100 history rewrite (REWRITTEN_COMMITS); src/ equal to it")
    c.text("sw.runtag", f"run-{recorded}", "tag of the run commit: run- and the id recorded in provenance.csv")


def render(c):
    tex = io.StringIO()
    tex.write("% Generated by scripts/revision_numbers.py from the krecord_kl library and the committed\n")
    tex.write("% results (results/apps, results/diagrams, crosscheck). Do not edit.\n")
    tex.write("\\def\\setval#1#2{\\expandafter\\def\\csname val@#1\\endcsname{#2}}\n")
    for key, printed, _, _ in c.items:
        tex.write(f"\\setval{{{key}}}{{{printed}}}\n")
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(["key", "printed", "value", "source"])
    for row in c.items:
        w.writerow(row)
    return tex.getvalue(), out.getvalue()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", default=str(ROOT / "manuscript" / "revised (to-submit)"))
    a = ap.parse_args(argv)
    mp.mp.dps = DPS
    c = Collector()
    theory(c)
    design(c)
    numerics(c)
    reliability(c)
    climate(c)
    insurance(c)
    software(c)
    tex, csv_text = render(c)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "numbers.tex").write_text(tex, encoding="utf-8", newline="\n")
    (out / "numbers_full.csv").write_text(csv_text, encoding="utf-8", newline="\n")
    print(f"wrote {len(c.items)} numbers to {out / 'numbers.tex'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
