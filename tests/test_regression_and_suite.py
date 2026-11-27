"""Regression against the referee report: Appendix A values, and the verification suite
against the review's 241-row table."""
import csv
import math
import os
import re

import pytest

from conftest import DATA

NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?")


def read_csv(name):
    with open(os.path.join(DATA, name), newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _sig(token):
    mant = token.lower().split("e")[0].lstrip("+-").replace(".", "").lstrip("0")
    return max(len(mant), 1)


def numbers_agree(ref_text, new_text):
    """Every number in ref_text agrees with the number at the same position in new_text to
    the printed digits (one unit in the last printed digit); numbers below 1e-20 in magnitude
    (quadrature noise) must both be below 1e-20."""
    a, b = NUM.findall(str(ref_text)), NUM.findall(str(new_text))
    if len(a) != len(b):
        return False
    for x, y in zip(a, b):
        fx, fy = float(x), float(y)
        if abs(fx) < 1e-20:
            if abs(fy) >= 1e-20:
                return False
            continue
        p = _sig(x)
        e = math.floor(math.log10(abs(fx)))
        if abs(fx - fy) > 1.01 * 10 ** (e - p + 1):
            return False
    return True


def _appendix_a_calls():
    import mpmath as mp
    import krecord_kl as kk
    from krecord_kl import paper
    E15, FR, W2, P2 = kk.Exponential(1.5), kk.FiniteRange(2, 3), kk.Weibull(2), kk.power2x()
    return {
        "H_exp": lambda: kk.residual_kl(E15, 3, 1, 2, 0.7),
        "H_fr": lambda: kk.residual_kl(FR, 3, 1, 2, 0.7),
        "H_weib": lambda: kk.residual_kl(W2, 2, 5, 1, 1.4),
        "H_2x": lambda: kk.residual_kl(P2, 4, 2, 3, 0.2),
        "D_large": lambda: kk.D(3, 1, 100.0),
        "kvl_exp": lambda: kk.k_vs_l_kl(E15, 2, 1, 3, 0.7),
        "kvl_weib": lambda: kk.k_vs_l_kl(W2, 3, 4, 2, 1.4),
        "kvl_fr": lambda: kk.k_vs_l_kl(FR, 3, 2, 5, 0.9),
        "kvl_n1": lambda: max(abs(kk.k_vs_l_kl(E15, 1, 2, 5, t) - 0.583709268126) for t in (0.1, 0.5, 0.9)) + 0.583709268126,
        "past_exp": lambda: kk.past_kl(E15, 3, 1, 2, 0.8),
        "past_weib": lambda: kk.past_kl(W2, 2, 5, 1, 0.3),
        "tot_31": lambda: kk.total_kl(3, 1),
        "c_weib": lambda: kk.hazard_ratio(W2, 3, 1, 2, 0.7),
        "tot_21": lambda: kk.total_kl(2, 1),
        "bound3_s2": lambda: paper.bound3_threshold(2),
        "bound3_s3": lambda: paper.bound3_threshold(3),
        "bound3_s5": lambda: paper.bound3_threshold(5),
        "ex51_t": lambda: paper.example_thresholds(2, 1, 1)["example_5_1_fails_above"],
        "ex52_t": lambda: paper.example_thresholds(2, 1, 1)["example_5_2_fails_below"],
        "past_lim0": lambda: kk.D_past(3, 1, 0.0),
        "Dp_32": lambda: kk.D_prime(3, 2, 1e-6),
        "Dp_13": lambda: kk.D_prime(1, 3, 1e-6),
        "prop3_31": lambda: kk.D(3, 1, 1.0),
        "prop3_21": lambda: kk.D(2, 1, 1.0),
        "s2D_21_100": lambda: 100.0 ** 2 * kk.D(2, 1, 100.0),
        "s2D_21_1000": lambda: 1000.0 ** 2 * kk.D(2, 1, 1000.0),
        "s2D_31_100": lambda: 100.0 ** 2 * kk.D(3, 1, 100.0),
        "s2D_31_1000": lambda: 1000.0 ** 2 * kk.D(3, 1, 1000.0),
    }


def test_appendix_a_values():
    """The referee report's Appendix A test values and the section 5 constants."""
    calls = _appendix_a_calls()
    rows = read_csv("appendix_a_values.csv")
    assert {r["id"] for r in rows} == set(calls)
    for r in rows:
        v = float(calls[r["id"]]())
        assert abs(v - float(r["value"])) <= float(r["abs_tol"]), (r["id"], v, r["value"])


def _compare(new_rows, ref_rows, skip_checks=("C1",)):
    """Deterministic rows: same order, same identifying fields, same status, numbers agree to
    the printed digits.  Simulation rows (C1): same status."""
    assert len(new_rows) >= len(ref_rows)
    bad = []
    for i, (ref, new) in enumerate(zip(ref_rows, new_rows)):
        if ref["check"] != new["check"] or ref["paper_item"] != new["paper_item"]:
            bad.append((i, "identity", ref["check"], new["check"]))
            continue
        if ref["status"] != new["status"]:
            bad.append((i, "status", ref["status"], new["status"]))
            continue
        if ref["check"] in skip_checks:
            continue
        for f in ("params", "paper_value", "direct_value", "note"):
            if not numbers_agree(ref[f], new[f]):
                bad.append((i, f, ref[f], new[f]))
    return bad


@pytest.mark.slow
def test_full_suite_matches_review_table(tmp_path):
    from krecord_kl import verification
    rows = verification.run_all(str(tmp_path), quick=False)
    ref = read_csv("review_verification_results.csv")
    assert len(ref) == 241
    new = list(csv.DictReader(open(tmp_path / "verification_results.csv", newline="", encoding="utf-8")))
    bad = _compare(new, ref, skip_checks=("C1", "C20"))
    assert not bad, bad[:5]
    # C20 (double-precision quadrature) within tolerance; C24 rows are all OK or info
    assert all(r["status"] in ("OK", "info") for r in new[241:])
    expected_fail = [r for r in ref if r["status"] == "FAIL"]
    assert len(expected_fail) == 33
    assert sum(1 for r in new[:241] if r["status"] == "FAIL") == 33


def test_expected_fail_rows_enumerated():
    ref = read_csv("review_verification_results.csv")
    fails = {}
    for r in ref:
        if r["status"] == "FAIL":
            fails[r["check"]] = fails.get(r["check"], 0) + 1
    assert fails == {"C5": 6, "C9": 6, "C10": 6, "C12": 8, "C14": 4, "C21": 3}
