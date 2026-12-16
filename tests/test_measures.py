"""Proposition A on the t-scale (gamma-scale value against integration in x), the
lower-record duality (Proposition A'), Property 2 and the t-scale API."""
import math

import mpmath as mp
import numpy as np
import pytest

from krecord_kl import (Exponential, FiniteRange, Weibull, k_vs_l_kl, past_kl, power2x, residual_kl,
                        residual_kl_derivative, hazard_ratio, reverse_hazard_ratio, total_kl)
from krecord_kl import _direct as di
from krecord_kl import divergence as dv

PARENTS = [Exponential(1.5), FiniteRange(2, 3), FiniteRange(1, 2), power2x(), Weibull(2)]


@pytest.mark.parametrize("P", PARENTS, ids=lambda p: p.name)
def test_proposition_A_residual(P):
    for (n, m, k) in [(3, 1, 2), (2, 5, 1)]:
        for t in ["0.2", "0.7"]:
            direct = di.H_direct(P, n, m, k, mp.mpf(t))
            gam = residual_kl(P, n, m, k, t, backend="mp", dps=30)
            assert abs(direct - gam) < mp.mpf(10) ** -25
            assert residual_kl(P, n, m, k, float(t)) == pytest.approx(float(direct), rel=1e-11)


@pytest.mark.parametrize("P", PARENTS[:3], ids=lambda p: p.name)
def test_proposition_A_past_and_k_vs_l(P):
    t = mp.mpf("0.6")
    assert abs(past_kl(P, 3, 1, 2, t, backend="mp") - di.Hpast_direct(P, 3, 1, 2, t)) < mp.mpf(10) ** -20
    assert abs(k_vs_l_kl(P, 3, 2, 5, t, backend="mp") - di.H_direct(P, 3, 3, 2, t, l=5)) < mp.mpf(10) ** -20


def test_total_kl_is_parent_and_k_free():
    for P in [Exponential(1.5), power2x()]:
        assert abs(di.Htotal_direct(P, 3, 1, 2) - total_kl(3, 1, backend="mp")) < mp.mpf(10) ** -20


def test_lower_record_duality():
    """Proposition A': for lower k-records, the residual measure at t equals Dbar_{n,m}(u) and
    the past measure equals D_{n,m}(u), with u = -k ln F(t).  Checked by integration in x."""
    P, n, m, k, t = Weibull(2), 3, 1, 2, mp.mpf("0.8")
    u = -k * P.mp_log_cdf(t)

    def f_low(a, x):
        lF = P.mp_log_cdf(x)
        return mp.mpf(k) ** a / mp.gamma(a) * (-lF) ** (a - 1) * mp.e ** ((k - 1) * lF) * P.mp_pdf(x)

    def kl(lo, hi):
        Pn = mp.quad(lambda x: f_low(n, x), [lo, hi])
        Pm = mp.quad(lambda x: f_low(m, x), [lo, hi])
        def g(x):
            a, b = f_low(n, x), f_low(m, x)
            return mp.mpf(0) if a == 0 or b == 0 else a / Pn * mp.log((a / Pn) / (b / Pm))
        return mp.quad(g, [lo, (lo + hi) / 2, hi] if hi != mp.inf else [lo, lo + 1, lo + 5, mp.inf])

    resid = kl(t, mp.inf)
    past = kl(mp.mpf(0), t)
    assert abs(resid - dv.D_past(n, m, u, backend="mp")) < mp.mpf(10) ** -15
    assert abs(past - dv.D(n, m, u, backend="mp")) < mp.mpf(10) ** -15


def test_property_2_monotone_transformation():
    """Y = X^2 with X ~ Exp(1) is Weibull(1/2); H_Y(t) = H_X(sqrt t)."""
    X, Y = Exponential(1.0), Weibull(0.5)
    for t in [0.5, 2.0]:
        assert residual_kl(Y, 3, 1, 2, t) == pytest.approx(residual_kl(X, 3, 1, 2, math.sqrt(t)), rel=1e-14)


def test_derivative_and_ratios():
    P = Weibull(2)
    t = 0.7
    fd = mp.diff(lambda tt: di.H_direct(P, 3, 1, 2, tt), mp.mpf(t))
    assert residual_kl_derivative(P, 3, 1, 2, t) == pytest.approx(float(fd), rel=1e-10)
    assert float(residual_kl_derivative(P, 3, 1, 2, t, backend="mp")) == pytest.approx(float(fd), rel=1e-20)
    assert hazard_ratio(P, 3, 1, 2, t) == pytest.approx(0.19518738314, rel=1e-10)
    r = float(di.rhazard_rec(P, 3, 2, mp.mpf(t)) / di.rhazard_rec(P, 1, 2, mp.mpf(t)))
    assert reverse_hazard_ratio(P, 3, 1, 2, t) == pytest.approx(r, rel=1e-12)


def test_domain_errors_on_t_scale():
    with pytest.raises(ValueError):
        residual_kl(FiniteRange(2, 3), 3, 1, 2, 3.0)
    with pytest.raises(ValueError):
        past_kl(Exponential(1), 3, 1, 2, 0.0)
    assert residual_kl(Exponential(1), 3, 1, 2, 0.0) == pytest.approx(total_kl(3, 1), rel=1e-14)


def test_vectorised_t():
    t = np.linspace(0.1, 2.0, 7)
    v = residual_kl(Exponential(1.5), 3, 1, 2, t)
    assert v.shape == t.shape and np.all(np.diff(v) < 0)


def test_mp_results_carry_requested_precision():
    """Results are returned at max(dps, context precision), not rounded to the context:
    at mpmath's default 15 digits, dps=55 must agree with dps=75 to 50 digits."""
    old = mp.mp.dps
    mp.mp.dps = 15
    try:
        P = Exponential(1.5)
        a = residual_kl(P, 3, 1, 2, "0.7", backend="mp", dps=55)
        b = residual_kl(P, 3, 1, 2, "0.7", backend="mp", dps=75)
        c = dv.D_prime(3, 1, "2.1", backend="mp", dps=55)
        d = dv.D_prime(3, 1, "2.1", backend="mp", dps=75)
        e = past_kl(P, 3, 1, 2, "0.8", backend="mp", dps=55)
        f = past_kl(P, 3, 1, 2, "0.8", backend="mp", dps=75)
        with mp.workdps(80):
            assert abs(a - b) < mp.mpf(10) ** -50 * abs(b)
            assert abs(c - d) < mp.mpf(10) ** -50 * abs(d)
            assert abs(e - f) < mp.mpf(10) ** -50 * abs(f)
    finally:
        mp.mp.dps = old


def test_mp_t_scale_sequences_and_support():
    """A'-S4: the mp t-scale functions map a sequence of t to a flat list, and apply the support
    rule of the float backend (s = 0 below the support; ValueError at or beyond its upper end)."""
    from krecord_kl import Uniform

    E = Exponential(1.5)
    out = residual_kl(E, 3, 1, 2, ["0.2", "0.7"], backend="mp", dps=30)
    assert isinstance(out, list) and len(out) == 2
    assert float(out[1]) == pytest.approx(0.214630405436338, rel=1e-14)
    with pytest.raises(ValueError):
        residual_kl(Uniform(2), 3, 1, 2, "2.5", backend="mp")
    with pytest.raises(ValueError):
        residual_kl(power2x(), 3, 1, 2, "1.5", backend="mp")
    assert float(residual_kl(E, 3, 1, 2, -1, backend="mp")) == pytest.approx(residual_kl(E, 3, 1, 2, -1.0), rel=1e-14)


def test_hazard_ratio_far_tail():
    """A'-N2: the hazard ratio used the cancelling log form (5.1e-9 at s = 1e8)."""
    E = Exponential(1.0)
    for s in [1e6, 1e7, 1e8]:
        exact = s * s / (s * s + 2 * s + 2)        # h_3(s)/h_1(s), with h_1 = 1
        assert hazard_ratio(E, 3, 1, 1, s) == pytest.approx(exact, rel=1e-15)


def test_call_forms_keyword_and_positional_backend():
    """Panel round 2, B'-R2-S1: the README Quick start calls residual_kl by keyword; the mp wrapper
    must keep the function's own signature for keyword and positional calls."""
    P = Exponential(1.5)
    ref = residual_kl(P, 3, 1, 2, 0.7)
    assert residual_kl(P, n=3, m=1, k=2, t=0.7) == ref
    assert residual_kl(P, 3, 1, 2, t=0.7) == ref
    assert residual_kl(P, 3, 1, 2, 0.7, "float") == ref
    assert float(residual_kl(P, 3, 1, 2, "0.7", "mp", 30)) == pytest.approx(ref, rel=1e-14)
    assert float(past_kl(P, 3, 1, 2, "0.7", "mp")) == pytest.approx(past_kl(P, 3, 1, 2, 0.7), rel=1e-13)
    assert float(k_vs_l_kl(P, 3, 2, 3, "0.5", "mp")) == pytest.approx(k_vs_l_kl(P, 3, 2, 3, 0.5), rel=1e-13)


@pytest.mark.parametrize("fn", [residual_kl, past_kl, residual_kl_derivative, hazard_ratio,
                                reverse_hazard_ratio])
def test_all_t_scale_measures_by_keyword(fn):
    """Panel round 2, A'-R2-B1 (same defect as B'-R2-S1): each of the six t-scale measures accepts
    the README's keyword form, a mixed form and the positional mp backend."""
    P = Exponential(1.5)
    ref = fn(P, 3, 1, 2, 0.7)
    assert fn(parent=P, n=3, m=1, k=2, t=0.7) == ref
    assert fn(P, 3, 1, 2, t=0.7) == ref
    assert fn(P, 3, 1, k=2, t=0.7, backend="float") == ref
    assert float(fn(P, 3, 1, 2, "0.7", "mp", 30)) == pytest.approx(ref, rel=1e-12)
    assert float(fn(P, 3, 1, 2, t="0.7", backend="mp")) == pytest.approx(ref, rel=1e-12)


def test_k_vs_l_kl_by_keyword():
    """A'-R2-B1 for the sixth measure, whose third and fourth arguments are k and l."""
    P = Exponential(1.5)
    ref = k_vs_l_kl(P, 3, 2, 5, 0.7)
    assert k_vs_l_kl(P, n=3, k=2, l=5, t=0.7) == ref
    assert k_vs_l_kl(P, 3, 2, l=5, t=0.7) == ref
    assert float(k_vs_l_kl(P, 3, 2, 5, t="0.7", backend="mp")) == pytest.approx(ref, rel=1e-12)
