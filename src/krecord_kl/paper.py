"""The paper's printed formulas and claims, transcribed exactly, with true values.

Each function evaluates one printed statement of the original draft (source:
``reference/paper_source.tex``; line numbers refer to that file) and returns a
:class:`Claim` that records the statement, the value the printed formula gives,
the true value and whether the printed statement holds.  The functions are
evaluated with the mp backend at ``dps`` digits by default, because several
claims are decided by small differences.

Printed numbering: the source labels differ from the printed numbers; the printed
numbers are used here (see docs/corrections.md, table of labels).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import mpmath as mp

from . import _direct as di
from . import divergence as dv

__all__ = [
    "Claim",
    "c_printed",
    "c_true",
    "c_claim",
    "f_ty_printed",
    "f_ty_corrected",
    "theorem_2_2_proof_checks",
    "lemma_4_1",
    "lemma_4_2",
    "eq_4_2",
    "eq_4_4",
    "E_READINGS",
    "eq_4_5",
    "eq_4_6",
    "eq_5_3_rhs",
    "bound1_claim",
    "bound2_claim",
    "bound3_claim",
    "bound3_threshold",
    "example_5_1",
    "example_5_2",
    "example_thresholds",
    "property3_claim",
]


@dataclass
class Claim:
    """Result of evaluating one printed statement.

    Attributes
    ----------
    statement : the printed statement in words, with its source line
    claimed : value of the printed formula, or the bound the statement asserts
    true : the true value it is compared with
    holds : True / False, or None when the statement makes no claim for these inputs
    note : explanation
    """

    statement: str
    claimed: object
    true: object
    holds: object
    note: str = ""
    extra: dict = field(default_factory=dict)


def _s(P, k, t):
    return -mp.mpf(k) * P.mp_log_sf(mp.mpf(t))


def _H(n, m, s, dps):
    return dv.D(n, m, s, backend="mp", dps=dps)


def _Htot(n, m):
    return mp.loggamma(m) - mp.loggamma(n) + (n - m) * mp.digamma(n)


def _lam(a, s):
    """Gamma(a, 1) hazard at s; the record hazard is k lambda_F(t) times this."""
    return s ** (a - 1) * mp.e ** (-s) / mp.gammainc(a, s)


# ------------------------------------------------------------------ Theorem 2.2 proof
def c_printed(P, n, m, k, t, dps=30):
    """c(t) as printed at line 211:
    (-ln Fbar(t))^(n-m) Gamma(n) Gamma(m; -k ln Fbar(t)) / (Gamma(m) Gamma(n; -k ln Fbar(t)))."""
    with mp.workdps(max(dps, mp.mp.dps) + 10):
        s = _s(P, k, t)
        L = -P.mp_log_sf(mp.mpf(t))
        return +(L ** (n - m) * mp.gamma(n) * mp.gammainc(m, s) / (mp.gamma(m) * mp.gammainc(n, s)))


def c_true(P, n, m, k, t, dps=30):
    """The true c(t) = lambda_{n,k}(t)/lambda_{m,k}(t) = s^(n-m) Gamma(m, s)/Gamma(n, s)."""
    with mp.workdps(max(dps, mp.mp.dps) + 10):
        s = _s(P, k, t)
        return +(s ** (n - m) * mp.gammainc(m, s) / mp.gammainc(n, s))


def c_claim(P, n, m, k, t, dps=30):
    pc, tc = c_printed(P, n, m, k, t, dps), c_true(P, n, m, k, t, dps)
    ratio = pc / tc
    expected = mp.gamma(n) / (mp.gamma(m) * mp.mpf(k) ** (n - m))
    return Claim("c(t) as printed (line 211) equals lambda_{n,k}/lambda_{m,k}", pc, tc,
                 bool(abs(pc - tc) < mp.mpf(10) ** (-dps + 5) * abs(tc)),
                 "printed/true = Gamma(n)/(Gamma(m) k^(n-m))",
                 {"ratio": ratio, "expected_ratio": expected})


def f_ty_printed(kappa2, y, c, dc, kappa):
    """f(t, y) as printed at line 231: (kappa'' - y(c' - c' ln c + c' kappa)) / (c - 1 - c ln c + c kappa)."""
    return (kappa2 - y * (dc - dc * mp.log(c) + dc * kappa)) / (c - 1 - c * mp.log(c) + c * kappa)


def f_ty_corrected(kappa2, y, c, dc, kappa, dkappa):
    """f(t, y) with the correct numerator kappa'' - y(-c' ln c + c' kappa + c kappa')."""
    return (kappa2 - y * (-dc * mp.log(c) + dc * kappa + c * dkappa)) / (c - 1 - c * mp.log(c) + c * kappa)


def theorem_2_2_proof_checks(P, n, m, k, t, dps=30):
    """Evaluate the ingredients of the proof of Theorem 2.2 (lines 179-234) at t.

    Returns a dict of Claims: the first-derivative identity (lines 201-202), (2.5) as printed
    (lines 214-220), (2.5) with the bracket restored, and f(t, y) as printed and corrected
    (line 231), each with the true c(t)."""
    with mp.workdps(max(dps, mp.mp.dps) + 15):
        t = mp.mpf(t)
        H = lambda tt: _H(n, m, _s(P, k, tt), dps + 15)
        lam_r = lambda a, tt: k * P.mp_pdf(tt) / P.mp_sf(tt) * _lam(a, _s(P, k, tt))   # record hazard
        c = lambda tt: lam_r(n, tt) / lam_r(m, tt)
        Hv, dH, d2H = H(t), mp.diff(H, t), mp.diff(H, t, 2)
        ln_, lm = lam_r(n, t), lam_r(m, t)
        cc, dc = c(t), mp.diff(c, t)
        dlm = mp.diff(lambda tt: lam_r(m, tt), t)
        first = ln_ - lm + ln_ * mp.log(lm / ln_) + ln_ * Hv
        printed_25 = cc - 1 + cc * (-mp.log(cc) + Hv) * dlm + lm * (dc + dc * (-mp.log(cc) + Hv) + cc * (-dc / cc + dH))
        restored_25 = dlm * (cc - 1 - cc * mp.log(cc) + cc * Hv) + lm * (-dc * mp.log(cc) + dc * Hv + cc * dH)
        fp = f_ty_printed(d2H, lm, cc, dc, Hv)
        fc = f_ty_corrected(d2H, lm, cc, dc, Hv, dH)
        tol = mp.mpf(10) ** (-(dps // 3))
        out = {
            "first_derivative": Claim("H' = lambda_n - lambda_m + lambda_n ln(lambda_m/lambda_n) + lambda_n H (lines 201-202)",
                                      +first, +dH, bool(abs(first - dH) < tol)),
            "eq_2_5_printed": Claim("(2.5) as printed (lines 214-220)", +printed_25, +d2H,
                                    bool(abs(printed_25 - d2H) < tol), "bracket missing around c - 1 + c(-ln c + H)"),
            "eq_2_5_restored": Claim("(2.5) with the bracket restored, true c", +restored_25, +d2H,
                                     bool(abs(restored_25 - d2H) < tol)),
            "f_ty_printed": Claim("f(t, lambda_{m,k}) as printed (line 231) equals lambda'_{m,k}", +fp, +dlm,
                                  bool(abs(fp - dlm) < tol), "numerator has c' where c kappa' is needed"),
            "f_ty_corrected": Claim("corrected f(t, lambda_{m,k}) equals lambda'_{m,k}", +fc, +dlm,
                                    bool(abs(fc - dlm) < tol)),
        }
    return out


# ------------------------------------------------------------------ Section 4
def lemma_4_1(P, n, m, k, t, dps=30):
    """Lemma 4.1 (lines 313-317), printed form: ln[Fbar_m Gamma(m)/(Fbar_n Gamma(n))]
    + (n-m)/(Fbar_n Gamma(n)) int_s^inf u^(n-1) e^-u ln u du.  Correct."""
    with mp.workdps(max(dps, mp.mp.dps) + 10):
        s = _s(P, k, t)
        Sn, Sm = mp.gammainc(n, s) / mp.gamma(n), mp.gammainc(m, s) / mp.gamma(m)
        val = mp.log(Sm * mp.gamma(m) / (Sn * mp.gamma(n))) + (n - m) / (Sn * mp.gamma(n)) * mp.diff(lambda a: mp.gammainc(a, s), n)
        true = _H(n, m, s, dps)
        return Claim("Lemma 4.1 (lines 313-317)", +val, true, bool(abs(val - true) < mp.mpf(10) ** (-dps + 5)))


def lemma_4_2(P, n, k, l, t, dps=30):
    """Lemma 4.2, (4.3) (lines 353-357): ln[Fbar_{n,l} k^n/(Fbar_{n,k} l^n)] + (l-k) n/(k Fbar_{n,k}) Fbar_{n+1,k}.  Correct."""
    with mp.workdps(max(dps, mp.mp.dps) + 10):
        sk, sl = _s(P, k, t), _s(P, l, t)
        Snk, Snl = mp.gammainc(n, sk) / mp.gamma(n), mp.gammainc(n, sl) / mp.gamma(n)
        Sn1 = mp.gammainc(n + 1, sk) / mp.gamma(n + 1)
        val = mp.log(Snl * mp.mpf(k) ** n / (Snk * mp.mpf(l) ** n)) + (l - k) * n / (k * Snk) * Sn1
        true = dv.D_kvl(n, k, l, sk, backend="mp", dps=dps)
        return Claim("Lemma 4.2, (4.3) (lines 353-357)", +val, true, bool(abs(val - true) < mp.mpf(10) ** (-dps + 5)))


#: readings of E(ln nu*) in (4.2) and (4.4), "nu* ~ Gamma(n; -k ln Fbar(t))" (line 348)
E_READINGS = {
    "partial": "(1/Gamma(n)) int_s^inf u^(n-1) e^-u ln u du (a partial expectation)",
    "conditional": "E[ln V | V > s], V ~ Gamma(n, 1)",
    "scale": "E ln V, V ~ Gamma(shape n, scale s)",
    "rate": "E ln V, V ~ Gamma(shape n, rate s)",
    "unnormalised": "J_n(s) = int_s^inf u^(n-1) e^-u ln u du (no 1/Gamma(n))",
}


def _E(reading, n, s):
    J = mp.diff(lambda a: mp.gammainc(a, s), n)
    return {
        "partial": J / mp.gamma(n),
        "conditional": J / mp.gammainc(n, s),
        "scale": mp.digamma(n) + mp.log(s),
        "rate": mp.digamma(n) - mp.log(s),
        "unnormalised": J,
    }[reading]


def eq_4_2(P, n, m, k, t, reading, dps=30):
    """(4.2), Remark 4.1 (lines 343-348): ln[Fbar_m Gamma(m)/(Fbar_n Gamma(n))] + (n-m)/Fbar_n E(ln nu*)."""
    with mp.workdps(max(dps, mp.mp.dps) + 10):
        s = _s(P, k, t)
        Sn, Sm = mp.gammainc(n, s) / mp.gamma(n), mp.gammainc(m, s) / mp.gamma(m)
        val = mp.log(Sm * mp.gamma(m) / (Sn * mp.gamma(n))) + (n - m) / Sn * _E(reading, n, s)
        true = _H(n, m, s, dps)
        return Claim(f"(4.2) with E(ln nu*) read as {E_READINGS[reading]}", +val, true,
                     bool(abs(val - true) < mp.mpf(10) ** (-12)))


def eq_4_4(P, n, m, k, t, reading, dps=30):
    """(4.4), Example 4.1 (lines 386-390): ln[Gamma(m; s)/Gamma(n; s)] + (n-m)/Gamma(n; s) E(ln nu*)."""
    with mp.workdps(max(dps, mp.mp.dps) + 10):
        s = _s(P, k, t)
        val = mp.log(mp.gammainc(m, s) / mp.gammainc(n, s)) + (n - m) / mp.gammainc(n, s) * _E(reading, n, s)
        true = _H(n, m, s, dps)
        return Claim(f"(4.4) with E(ln nu*) read as {E_READINGS[reading]}", +val, true,
                     bool(abs(val - true) < mp.mpf(10) ** (-12)))


def eq_4_5(a, b, n, k, l, t, dps=30):
    """(4.5), Example 4.1 (lines 392-393), finite range parent, k versus l.  Correct."""
    from .parents import FiniteRange

    P = FiniteRange(a, b)
    with mp.workdps(max(dps, mp.mp.dps) + 10):
        sk, sl = _s(P, k, t), _s(P, l, t)
        val = (mp.log(mp.gammainc(n, sl) * mp.mpf(k) ** n / (mp.gammainc(n, sk) * mp.mpf(l) ** n))
               + (l - k) * mp.gammainc(n + 1, sk) / (k * mp.gammainc(n, sk)))
        true = dv.D_kvl(n, k, l, sk, backend="mp", dps=dps)
        return Claim("(4.5), Example 4.1 (lines 392-393)", +val, true, bool(abs(val - true) < mp.mpf(10) ** (-dps + 5)))


def eq_4_6(P, n, m, k, t, dps=30):
    """(4.6), Remark 4.2 (lines 409-414): H_tot = F_n Hbar + F_n ln(F_n/F_m) + Fbar_n H + Fbar_n ln(Fbar_n/Fbar_m).  Correct."""
    with mp.workdps(max(dps, mp.mp.dps) + 10):
        s = _s(P, k, t)
        Sn, Sm = mp.gammainc(n, s) / mp.gamma(n), mp.gammainc(m, s) / mp.gamma(m)
        Fn, Fm = 1 - Sn, 1 - Sm
        rhs = (Fn * dv.D_past(n, m, s, backend="mp", dps=dps) + Fn * mp.log(Fn / Fm)
               + Sn * _H(n, m, s, dps) + Sn * mp.log(Sn / Sm))
        tot = _Htot(n, m)
        return Claim("(4.6), Remark 4.2 (lines 409-414)", +rhs, +tot, bool(abs(rhs - tot) < mp.mpf(10) ** (-dps + 5)))


# ------------------------------------------------------------------ Section 5 bounds
def eq_5_3_rhs(P, n, m, k, t, dps=30):
    """Right side of (5.3) (line 467): ln(k^(n-m) Gamma(m)/Gamma(n) (-ln Fbar)^(n-m) Fbar_m/Fbar_n).
    It equals ln(lambda_{n,k}/lambda_{m,k}), the right side of (5.1)."""
    with mp.workdps(max(dps, mp.mp.dps) + 10):
        s = _s(P, k, t)
        L = -P.mp_log_sf(mp.mpf(t))
        Sn, Sm = mp.gammainc(n, s) / mp.gamma(n), mp.gammainc(m, s) / mp.gamma(m)
        return +mp.log(mp.mpf(k) ** (n - m) * mp.gamma(m) / mp.gamma(n) * L ** (n - m) * Sm / Sn)


def _direction(shape, increasing, decreasing):
    return {"increasing": increasing, "decreasing": decreasing}.get(shape)


def _r(x, dps):
    """Round x to dps significant digits.  The claim functions compute with guard digits inside
    mp.workdps; a bare unary plus after that block would round to the caller's context instead
    (about 15 digits at the default; found by the R/MPFR cross-check, crosscheck/r)."""
    with mp.workdps(dps):
        return +x


def bound1_claim(P, n, m, k, t, dps=30):
    """Bound 1, (5.1) (lines 437-444): for n > m, H >= ln(lambda_{n,k}/lambda_{m,k}) if f is
    increasing, and the reverse if f is decreasing."""
    with mp.workdps(max(dps, mp.mp.dps) + 10):
        s = _s(P, k, t)
        b = mp.log(_lam(n, s) / _lam(m, s))
        h = _H(n, m, s, dps)
    if n <= m:
        return Claim("Bound 1 (5.1): stated for n > m only", _r(b, dps), h, None,
                     f"actual: H {'<=' if h <= b else '>='} bound")
    rel = _direction(P.density_shape, ">=", "<=")
    if rel is None:
        return Claim(f"Bound 1 (5.1): no claim for density shape '{P.density_shape}'", _r(b, dps), h, None)
    holds = bool(h >= b) if rel == ">=" else bool(h <= b)
    return Claim(f"Bound 1 (5.1): H {rel} ln(lambda_n/lambda_m) [f {P.density_shape}]", _r(b, dps), h, holds,
                 f"bound {'<= 0 (vacuous)' if b <= 0 else '> 0'}")


def bound2_claim(P, n, m, k, t, dps=30):
    """Bound 2, (5.4) (lines 474-478): Hbar <= ln(r_{n,k}/r_{m,k}) if f is increasing, reversed if decreasing."""
    with mp.workdps(max(dps, mp.mp.dps) + 10):
        s = _s(P, k, t)
        r = lambda a: s ** (a - 1) * mp.e ** (-s) / mp.gammainc(a, 0, s)
        b = mp.log(r(n) / r(m))
        hp = dv.D_past(n, m, s, backend="mp", dps=dps)
    rel = _direction(P.density_shape, "<=", ">=")
    if rel is None:
        return Claim(f"Bound 2 (5.4): no claim for density shape '{P.density_shape}'", _r(b, dps), hp, None)
    holds = bool(hp <= b) if rel == "<=" else bool(hp >= b)
    return Claim(f"Bound 2 (5.4): Hbar {rel} ln(r_n/r_m) [f {P.density_shape}]", _r(b, dps), hp, holds)


def bound3_threshold(n):
    """Bound 3 holds (for n > m) exactly when s >= e^{psi(n)}."""
    return mp.e ** mp.digamma(n)


def bound3_claim(P, n, m, k, t, dps=30):
    """Bound 3, (5.5) (lines 482-485): H_tot <= ln(f_{n,k}(t)/f_{m,k}(t)) if f is increasing,
    reversed if decreasing.  ln(f_n/f_m) = ln Gamma(m) - ln Gamma(n) + (n-m) ln s."""
    with mp.workdps(max(dps, mp.mp.dps) + 10):
        s = _s(P, k, t)
        b = mp.loggamma(m) - mp.loggamma(n) + (n - m) * mp.log(s)
        tot = _Htot(n, m)
    rel = _direction(P.density_shape, "<=", ">=")
    if rel is None:
        return Claim(f"Bound 3 (5.5): no claim for density shape '{P.density_shape}'", _r(b, dps), _r(tot, dps), None)
    holds = bool(tot <= b) if rel == "<=" else bool(tot >= b)
    return Claim(f"Bound 3 (5.5): H_tot {rel} ln(f_n(t)/f_m(t)) [f {P.density_shape}]", _r(b, dps), _r(tot, dps), holds,
                 f"for n > m the '<=' form holds iff s >= e^psi(n) = {mp.nstr(bound3_threshold(n), 8)}; s = {mp.nstr(s, 8)}",
                 {"s": _r(s, dps), "threshold": bound3_threshold(n)})


# ------------------------------------------------------------------ examples
def example_5_1(n, m, k, a, t, dps=30):
    """Example 5.1 (lines 508-519), exponential parent with rate a.

    First display: H <= ln((k a t)^(n-m) Gamma(m; s)/Gamma(n; s)), s = k a t.
    Second display: H_tot >= ln((k a t)^(n-m) Gamma(m)/Gamma(n))."""
    with mp.workdps(max(dps, mp.mp.dps) + 10):
        s = mp.mpf(k) * a * mp.mpf(t)
        rhs1 = mp.log(s ** (n - m) * mp.gammainc(m, s) / mp.gammainc(n, s))
        h = _H(n, m, s, dps)
        rhs2 = mp.log(s ** (n - m) * mp.gamma(m) / mp.gamma(n))
        tot = _Htot(n, m)
    return (Claim("Example 5.1, first display: H <= ln((kat)^(n-m) Gamma(m;s)/Gamma(n;s))", _r(rhs1, dps), h, bool(h <= rhs1)),
            Claim("Example 5.1, second display: H_tot >= ln((kat)^(n-m) Gamma(m)/Gamma(n))", _r(rhs2, dps), _r(tot, dps), bool(tot >= rhs2)))


def example_5_2(n, m, k, t, dps=30):
    """Example 5.2 (lines 521-533), f(x) = 2x on (0, 1].

    First display: H >= ln((-k ln(1-t^2))^(n-m) Gamma(m; s)/Gamma(n; s)).
    Second display: H_tot <= ln((-k ln(1-t^2))^(n-m) Gamma(m)/Gamma(n))."""
    with mp.workdps(max(dps, mp.mp.dps) + 10):
        t = mp.mpf(t)
        s = -mp.mpf(k) * mp.log(1 - t ** 2)
        rhs1 = mp.log(s ** (n - m) * mp.gammainc(m, s) / mp.gammainc(n, s))
        h = _H(n, m, s, dps)
        rhs2 = mp.log(s ** (n - m) * mp.gamma(m) / mp.gamma(n))
        tot = _Htot(n, m)
    return (Claim("Example 5.2, first display: H >= ln(s^(n-m) Gamma(m;s)/Gamma(n;s))", _r(rhs1, dps), h, bool(h >= rhs1),
                  "true but vacuous when the right side is negative"),
            Claim("Example 5.2, second display: H_tot <= ln(s^(n-m) Gamma(m)/Gamma(n))", _r(rhs2, dps), _r(tot, dps), bool(tot <= rhs2)))


def example_thresholds(n=2, k=1, a=1):
    """Exact failure thresholds of the second displays (n > m):

    * Example 5.1 fails for t > e^{psi(n)}/(k a);
    * Example 5.2 fails for t < sqrt(1 - exp(-e^{psi(n)}/k))."""
    e = mp.e ** mp.digamma(n)
    return {"example_5_1_fails_above": e / (k * a), "example_5_2_fails_below": mp.sqrt(1 - mp.e ** (-e / k))}


# ------------------------------------------------------------------ Property 3
def property3_claim(P, n1, n2, n3, k, t, rates="reverse", dps=30):
    """Property 3 (lines 271-280): if (a) f_{n1,k}/f_{n3,k} is increasing and (b) the rate of
    X_{n2,k} is at most that of X_{n1,k}, then H(f_{n1,k}/f_{n3,k}; t) <= H(f_{n2,k}/f_{n3,k}; t).

    ``rates="reverse"`` is the printed version (reverse hazard rates, line 273); ``rates="hazard"``
    is the corrected one.  Inside the k-record family f_{n1}/f_{n3} is proportional to
    Lambda^(n1-n3), so (a) holds iff n1 >= n3 (trivially when equal); reverse hazard rates
    increase with n and hazard rates decrease with n, so (b) holds iff n2 <= n1 (reverse) or
    n2 >= n1 (hazard).  Hypothesis (b) is also checked numerically at t."""
    if rates not in ("reverse", "hazard"):
        raise ValueError("rates must be 'reverse' or 'hazard'")
    with mp.workdps(max(dps, mp.mp.dps) + 10):
        s = _s(P, k, t)
        a_holds = n1 >= n3
        if rates == "reverse":
            rr = lambda a: s ** (a - 1) * mp.e ** (-s) / mp.gammainc(a, 0, s)
            b_holds = n2 <= n1
            b_numeric = bool(rr(n2) <= rr(n1))
        else:
            b_holds = n2 >= n1
            b_numeric = bool(_lam(n2, s) <= _lam(n1, s))
        lhs = _H(n1, n3, s, dps) if n1 != n3 else mp.mpf(0)
        rhs = _H(n2, n3, s, dps) if n2 != n3 else mp.mpf(0)
    concl = bool(lhs <= rhs)
    hyp = a_holds and b_holds
    holds = concl if hyp else None
    return Claim(f"Property 3 with {rates} rates: H(n1/n3) <= H(n2/n3)", lhs, rhs, holds,
                 "hypotheses hold" if hyp else "hypotheses fail (no claim)",
                 {"a_holds": a_holds, "b_holds": b_holds, "b_numeric_at_t": b_numeric})
