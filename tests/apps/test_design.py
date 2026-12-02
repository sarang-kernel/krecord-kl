import math
import warnings

import pytest

from krecord_kl import ConditioningWarning, D, Weibull
from krecord_kl.apps.design import (binary_kl, efficiency_table, index_offset_table, indistinguishability_radius,
                                    replicates_lower_bound, threshold_for_information)

from .checkdata import check_rows


def test_radius_against_design_checks():
    rows = check_rows("radius")
    by = {}
    for r in rows:
        by.setdefault((r["params"].get("n"), r["params"].get("m"), r["params"].get("eps")), {})[r["item"]] = float(r["value"]) if r["value"] not in ("", "inf") else r["value"]
    checked = 0
    for (n, m, eps), items in by.items():
        if n is None or "s_eps" not in items:
            continue
        rad = indistinguishability_radius(float(n), float(m), float(eps))
        assert abs(rad.s_nm - items["s_eps"]) < 1e-8 * max(1, items["s_eps"]), (n, m, eps)
        checked += 1
    assert checked >= 8


def test_radius_one_and_two_sided():
    r = indistinguishability_radius(6, 5, 0.1)
    assert r.s_nm == 0.0 and abs(r.s_two_sided - 1.001) < 5e-4 and "radius 0" in r.note
    r2 = indistinguishability_radius(2, 1, 0.01)
    assert abs(r2.s_two_sided - 5.802) < 5e-4 and abs(r2.s_asym - 7.0710678) < 1e-6


def test_replicate_bounds_against_design_checks():
    rows = check_rows("replicate_bound")
    for r in rows:
        if r["item"].startswith("d(alpha"):
            a, b = float(r["params"]["alpha"]), float(r["params"]["beta"])
            assert abs(binary_kl(a, 1 - b) - float(r["value"])) < 1e-12
    rb = replicates_lower_bound(2, 1, 1.0)
    assert abs(rb.values_only - 27.376033648828816) < 1e-8
    assert abs(rb.k_indicator[0] - 0.3568) < 5e-5 and abs(rb.k_indicator[1] - 0.3320) < 5e-5
    assert abs(rb.sequences_indicator - 7.983) < 5e-4 and abs(rb.sequences_all_values - 6.268) < 5e-4
    rb5 = replicates_lower_bound(2, 1, 5.0)
    assert abs(rb5.values_only - 222.7) < 0.05 and abs(rb5.sequences_indicator - 118.9) < 0.05


def test_threshold_round_trip_and_warning():
    P = Weibull(2.0)
    th = threshold_for_information(0.05, 2, 1, 1, P)
    assert abs(D(2, 1, P.s_of_t(th.t_star, 1)) - 0.05) < 1e-10
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        threshold_for_information(D(3, 2, 1e-7), 3, 2, 1)       # kappa = 2.296e6 (docs/numerics.md)
        assert any(issubclass(x.category, ConditioningWarning) for x in w)


def test_index_offset_and_efficiency_against_design_checks():
    for r in check_rows("index_offset"):
        p = r["params"]
        row = index_offset_table([float(p["n"])], [float(p["j"])], [float(p["s"])])[0]
        assert abs(row["measure"] - float(r["value"])) < 1e-8, r
    for r in check_rows("efficiency"):
        p = float(r["params"]["p"])
        assert abs(efficiency_table([p])[0]["records_only"] - float(r["value"])) < 1e-12


def test_binary_kl_boundaries():
    assert binary_kl(1.0, 1.0) == 0.0 and binary_kl(0.0, 0.0) == 0.0
    assert binary_kl(0.5, 0.0) == float("inf") and binary_kl(0.5, 1.0) == float("inf")
    with pytest.raises(ValueError):
        binary_kl(0.5, 1.5)


def test_replicates_at_the_ends_of_the_coordinate_scale():
    """At s = 0 the exceedance indicator carries no information and the sequence-level
    divergence is H_tot; far in the tail both conditioning probabilities vanish."""
    import krecord_kl as kk
    rb0 = replicates_lower_bound(2, 1, 0.0)
    assert rb0.k_indicator == pytest.approx((float(kk.total_kl(2, 1)), float(kk.total_kl(1, 2))), rel=1e-12)
    rb_far = replicates_lower_bound(2, 1, 900.0)
    assert rb_far.sequences_indicator == float("inf")


def test_binary_kl_and_indicator_bounds_are_accurate_for_tiny_probabilities():
    # review finding O11: in double precision the (c - a) part of (1 - a) ln((1 - a)/(1 - c)) was lost once a
    # and c fell below 1e-16, and K_mn turned negative from s of about 50
    import mpmath as mp

    def b_mp(a, c):
        return a * mp.log(a / c) + (1 - a) * (mp.log1p(-a) - mp.log1p(-c))
    for s in (40.0, 50.0, 100.0):
        with mp.workdps(60):
            pn, pm = mp.gammainc(2, s, mp.inf, regularized=True), mp.gammainc(1, s, mp.inf, regularized=True)
            assert binary_kl(float(pn), float(pm)) == pytest.approx(float(b_mp(pn, pm)), rel=1e-9)
            assert binary_kl(float(pm), float(pn)) == pytest.approx(float(b_mp(pm, pn)), rel=1e-9)
            knm = b_mp(pn, pm) + pn * mp.mpf(D(2, 1, s, backend="mp", dps=40))
            kmn = b_mp(pm, pn) + pm * mp.mpf(D(1, 2, s, backend="mp", dps=40))
            b1, b2 = b_mp(mp.mpf("0.05"), mp.mpf("0.95")), b_mp(mp.mpf("0.05"), mp.mpf("0.95"))
            ref = float(max(b1 / knm, b2 / kmn))
        rb = replicates_lower_bound(2, 1, s)
        assert rb.k_indicator[0] > 0 and rb.k_indicator[1] > 0
        assert rb.sequences_indicator == pytest.approx(ref, rel=1e-6)
