import math
import warnings

import numpy as np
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


def test_np_test_size_against_the_bound_and_a_normal_approximation():
    # optional item O3: the simulated Neyman-Pearson size of scheme (a) is at least the R8 bound and close to
    # the normal approximation of sum ln G (G a gamma variable truncated at s) for a moderate case
    from scipy import integrate, special as sp, stats as st
    from krecord_kl.apps.design import np_test_size, replicates_lower_bound

    def moments(a, s):
        q = sp.gammaincc(a, s) * sp.gamma(a)
        f = lambda g, j: np.log(g) ** j * g ** (a - 1) * np.exp(-g) / q
        m1 = integrate.quad(f, s, np.inf, args=(1,))[0]
        m2 = integrate.quad(f, s, np.inf, args=(2,))[0]
        return m1, math.sqrt(m2 - m1 * m1)

    for n, m, s, a, b in [(3, 1, 1.0, 0.05, 0.05), (1, 3, 1.0, 0.05, 0.2)]:
        R = np_test_size(n, m, s, a, b, 8000, rng=np.random.default_rng(11))
        assert R >= math.ceil(replicates_lower_bound(n, m, s, a, b).values_only)
        (mn, sn), (mm, sm) = moments(n, s), moments(m, s)
        z = st.norm.ppf
        approx = ((z(1 - a) * sn + z(1 - b) * sm) / abs(mn - mm)) ** 2
        assert abs(R - approx) <= max(2, 0.15 * approx), (R, approx)
    with pytest.raises(ValueError):
        np_test_size(2, 2, 1.0, rng=np.random.default_rng(0))
    with pytest.raises(ValueError):
        np_test_size(2, 1, 1.0, 0.5, 0.5, rng=np.random.default_rng(0))



def test_np_test_size_searched_from_one_is_not_below_the_bound():
    # round 3 (P8, S7): started at R = 1, the search must still end at or above the R8 bound
    from krecord_kl.apps.design import np_test_size, replicates_lower_bound
    for n, m, s, a, b in [(3, 1, 1.0, 0.05, 0.05), (2, 1, 1.0, 0.05, 0.2), (1, 2, 0.5, 0.1, 0.1)]:
        R = np_test_size(n, m, s, a, b, 6000, rng=np.random.default_rng(7), r_min=1)
        assert R >= replicates_lower_bound(n, m, s, a, b).values_only


def test_binary_kl_is_accurate_near_one_and_for_extreme_ratios():
    # review finding M36 (round 4): with both arguments near 1 the log of a rounded ratio lost up to 4e-4
    import mpmath as mp
    from krecord_kl.apps.design import binary_kl
    mp.mp.dps = 60
    rng = np.random.default_rng(36)
    pairs = [(1 - 1e-9, 1 - 3e-9), (1 - 1e-12, 1 - 3e-12), (0.5, 1e-300), (1e-320, 0.5), (0.999, 0.001)]
    pairs += [tuple(1 - 10 ** rng.uniform(-14, -2, 2)) for _ in range(100)]
    for a, c in pairs:
        A, C = mp.mpf(float(a)), mp.mpf(float(c))
        ref = A * mp.log(A / C) + (1 - A) * mp.log((1 - A) / (1 - C))
        assert abs(binary_kl(float(a), float(c)) - float(ref)) <= 1e-13 * float(ref)


def test_binary_kl_is_accurate_for_nearly_equal_arguments():
    # review finding M36: the first-order parts of the two terms cancelled for nearly equal arguments
    import mpmath as mp
    from krecord_kl.apps.design import binary_kl
    mp.mp.dps = 50
    for a, c in ((1e-9, 1e-9 * (1 + 1e-6)), (0.5, 0.5 + 1e-9), (0.25, 0.2499999999), (0.999999, 0.9999991)):
        A, C = mp.mpf(a), mp.mpf(c)
        ref = A * mp.log(A / C) + (1 - A) * mp.log((1 - A) / (1 - C))
        assert abs(binary_kl(a, c) - float(ref)) <= 1e-14 * float(ref)
