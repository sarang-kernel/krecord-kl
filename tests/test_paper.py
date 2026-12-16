"""Each printed statement of the paper reproduces the verdict of the referee review."""
import mpmath as mp
import pytest

from krecord_kl import Exponential, FiniteRange, Uniform, Weibull, paper, power2x


def num(x):
    return float(x)


def test_c_printed_ratio():
    for (n, m, k) in [(3, 1, 2), (4, 2, 3), (2, 5, 1)]:
        c = paper.c_claim(Weibull(2), n, m, k, "0.7")
        assert abs(c.extra["ratio"] - c.extra["expected_ratio"]) < mp.mpf(10) ** -20
    c = paper.c_claim(Weibull(2), 3, 1, 2, "0.7")
    assert c.holds is False and num(c.extra["ratio"]) == pytest.approx(0.5, abs=1e-20)
    assert num(c.true) == pytest.approx(0.19518738314, rel=1e-10)


@pytest.mark.parametrize("t,printed", [("0.2", 4.048357061), ("0.7", 10.34155612), ("1.4", 87.92670488)])
def test_theorem_2_2_proof(t, printed):
    r = paper.theorem_2_2_proof_checks(Weibull(2), 3, 1, 2, t)
    assert r["first_derivative"].holds
    assert r["eq_2_5_restored"].holds and not r["eq_2_5_printed"].holds
    assert not r["f_ty_printed"].holds and r["f_ty_corrected"].holds
    assert num(r["f_ty_printed"].claimed) == pytest.approx(printed, rel=1e-9)
    assert num(r["f_ty_corrected"].claimed) == pytest.approx(4.0, rel=1e-12)


@pytest.mark.parametrize("reading,v42,v44", [
    ("partial", 0.4442937083, -0.6074618044),
    ("conditional", 0.657961438, -0.5006279396),
    ("scale", 0.5080317187, -0.5755927992),
    ("rate", 0.2396045753, -0.7098063709),
])
def test_eq_4_2_and_4_4_readings(reading, v42, v44):
    P = FiniteRange(2, 3)
    a, b = paper.eq_4_2(P, 3, 1, 2, "0.7", reading), paper.eq_4_4(P, 3, 1, 2, "0.7", reading)
    assert num(a.claimed) == pytest.approx(v42, rel=1e-9)
    assert num(b.claimed) == pytest.approx(v44, rel=1e-9)
    assert a.holds == (reading == "partial") and b.holds is False
    assert paper.eq_4_4(P, 3, 1, 2, "0.7", "unnormalised").holds


def test_correct_statements():
    for P in [Exponential(1.5), Weibull(2), power2x(), FiniteRange(2, 3)]:
        assert paper.lemma_4_1(P, 3, 1, 2, "0.2").holds
        assert paper.lemma_4_2(P, 2, 1, 3, "0.2").holds
    assert paper.eq_4_5(2, 3, 3, 2, 5, "0.9").holds
    assert num(paper.eq_4_5(2, 3, 3, 2, 5, "0.9").true) == pytest.approx(1.39793556125, rel=1e-10)
    for P in [Exponential(1.5), power2x()]:
        assert paper.eq_4_6(P, 3, 1, 2, "0.6").holds
    # (5.3) right side equals ln(lambda_n/lambda_m)
    P = Exponential(1.5)
    b1 = paper.bound1_claim(P, 3, 1, 2, "0.7")
    assert abs(paper.eq_5_3_rhs(P, 3, 1, 2, "0.7") - b1.claimed) < mp.mpf(10) ** -25


def test_bound1_printed():
    # reversed claim for decreasing f is false (exponential, finite range a = 2)
    for P in [Exponential(1.5), FiniteRange(2, 3)]:
        for t in ["0.2", "0.7", "1.4"]:
            assert paper.bound1_claim(P, 3, 1, 2, t).holds is False
    # for increasing f it holds (and is vacuous)
    c = paper.bound1_claim(power2x(), 3, 1, 2, "0.7")
    assert c.holds is True and c.claimed <= 0
    assert num(paper.bound1_claim(Exponential(1.5), 3, 1, 2, "0.2").claimed) == pytest.approx(-2.2914118, rel=1e-7)
    assert paper.bound1_claim(Weibull(2), 3, 1, 2, "0.7").holds is None
    assert paper.bound1_claim(Exponential(1.5), 2, 5, 2, "0.7").holds is None


def test_bound2_printed():
    c = paper.bound2_claim(Exponential(1.5), 3, 1, 2, "0.7")
    assert c.holds is False
    assert num(c.claimed) == pytest.approx(1.7088682, rel=1e-7)
    assert num(c.true) == pytest.approx(0.71545034, rel=1e-7)


def test_bound3_printed_and_threshold():
    c = paper.bound3_claim(power2x(), 3, 1, 2, "0.3")
    assert c.holds is False and num(c.claimed) == pytest.approx(-4.0291745, rel=1e-7)
    assert num(paper.bound3_claim(power2x(), 3, 1, 2, "0.05").claimed) == pytest.approx(-11.287279, rel=1e-7)
    c = paper.bound3_claim(Exponential(1.5), 3, 1, 2, "3")
    assert c.holds is False and num(c.claimed) == pytest.approx(3.701302, rel=1e-6)
    for n, v in [(2, 1.5262051), (3, 2.5162868), (5, 4.5091906)]:
        assert num(paper.bound3_threshold(n)) == pytest.approx(v, rel=1e-7)


def test_examples():
    a, b = paper.example_5_1(3, 1, 2, 1.5, "1.0")
    assert a.holds is False and num(a.claimed) == pytest.approx(-0.63598877, rel=1e-7)
    assert num(a.true) == pytest.approx(0.13156035, rel=1e-7)
    a, b = paper.example_5_2(3, 1, 2, "0.3")
    assert a.holds is True and num(a.claimed) == pytest.approx(-4.2168238, rel=1e-7)
    assert num(a.true) == pytest.approx(0.97048314, rel=1e-7)
    th = paper.example_thresholds(2, 1, 1)
    assert num(th["example_5_1_fails_above"]) == pytest.approx(1.5262051, rel=1e-7)
    assert num(th["example_5_2_fails_below"]) == pytest.approx(0.88467002, rel=1e-7)
    # the thresholds are exact: the displays switch truth there
    t1 = th["example_5_1_fails_above"]
    assert paper.example_5_1(2, 1, 1, 1, t1 * mp.mpf("0.999"))[1].holds
    assert not paper.example_5_1(2, 1, 1, 1, t1 * mp.mpf("1.001"))[1].holds
    t2 = th["example_5_2_fails_below"]
    assert not paper.example_5_2(2, 1, 1, t2 * mp.mpf("0.999"))[1].holds
    assert paper.example_5_2(2, 1, 1, t2 * mp.mpf("1.001"))[1].holds


def test_property_3():
    W = Weibull(2)
    t = mp.sqrt(mp.mpf("0.5"))         # s = k t^2 = 1
    c = paper.property3_claim(W, 3, 2, 1, 2, t, rates="reverse")
    assert c.holds is False and c.extra["b_numeric_at_t"]
    assert num(c.claimed) == pytest.approx(0.4676399774, rel=1e-9)
    assert num(c.true) == pytest.approx(0.1050265006, rel=1e-9)
    assert paper.property3_claim(W, 2, 1, 1, 2, "0.7", rates="reverse").holds is False
    for (n1, n2, n3) in [(3, 5, 1), (2, 4, 1), (4, 6, 2)]:
        for tt in ["0.2", "0.7", "1.4"]:
            assert paper.property3_claim(W, n1, n2, n3, 2, tt, rates="hazard").holds is True


def test_uniform_example_4_2_has_the_same_defect():
    P = Uniform(3)
    assert paper.eq_4_4(P, 3, 1, 2, "0.7", "partial").holds is False
    assert paper.eq_4_4(P, 3, 1, 2, "0.7", "unnormalised").holds is True


def test_claim_functions_keep_requested_digits():
    """The claim functions rounded their mp results to the caller's context (about 15 digits)
    after leaving their guard-digit block; found by the R/MPFR cross-check (crosscheck/r)."""
    import mpmath as mp
    from krecord_kl import Exponential, paper, power2x

    P, Q = Exponential(1.5), power2x()
    calls = [lambda d: paper.bound1_claim(P, 3, 1, 2, "0.7", dps=d),
             lambda d: paper.bound2_claim(Q, 3, 1, 2, "0.5", dps=d),
             lambda d: paper.bound3_claim(Q, 3, 1, 2, "0.3", dps=d),
             lambda d: paper.example_5_1(3, 1, 2, mp.mpf("1.5"), "1.0", dps=d)[0],
             lambda d: paper.example_5_2(3, 1, 2, "0.5", dps=d)[1]]
    for f in calls:
        a, b = f(40), f(80)
        for x, y in [(a.claimed, b.claimed), (a.true, b.true)]:
            assert abs(x - y) <= mp.mpf(10) ** -38 * abs(y)
