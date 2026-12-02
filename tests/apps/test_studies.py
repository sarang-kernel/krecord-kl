import math

import numpy as np
import pytest

from krecord_kl import Exponential, Weibull, FromScipy
from krecord_kl.apps.studies import ROUTES, coverage_study, simulate_destructive_designs


def test_design_loaded_and_destroyed_means():
    P = Weibull(5.0)
    t = 0.7
    F = float(P.cdf(t))
    u = -math.log(F)
    rng = np.random.default_rng(1)
    runs = {r.design: r for r in simulate_destructive_designs(P, t, ["T2", "T4", "T5"], {"T2": [200], "T4": [20],
                                                                                          "T5": [20]}, 200, rng=rng)}
    assert abs(runs["T2"].destroyed_mean - 200 * F) < 4 * math.sqrt(200 * F * (1 - F) / 200)
    assert abs(runs["T5"].loaded_mean - 20 / F) < 0.1 * 20 / F
    assert abs(runs["T4"].destroyed_mean - 20 * (1 + u)) < 0.1 * 20 * (1 + u)     # R1: records per sequence 1 + u
    assert runs["T5"].destroyed_mean == 20


CELLS = {"cp-upper": {"parent": Exponential(1), "p": 0.3, "N": 30}, "cp-lower": {"parent": Exponential(1), "p": 0.3, "N": 30},
         "garwood-pass": {"parent": Exponential(1), "p": 0.3, "R": 5}, "garwood-fixed": {"parent": Exponential(1), "p": 0.3, "R": 5, "length": 4},
         "negbin-stopping": {"parent": Exponential(1), "p": 0.3, "R": 5}, "product-limit": {"parent": Weibull(2), "p": 0.3, "R": 10},
         "garwood-mu": {"parent": Exponential(1), "nu": 3, "p": 0.3, "Y": 11}, "np-bootstrap": {"parent": Exponential(1), "p": 0.3, "N": 30},
         "weibull-param-bootstrap": {"parent": Weibull(2), "p": 0.3, "N": 30},
         "gev-return-level": {"parent": FromScipy(__import__("scipy").stats.genextreme(-0.1, loc=10, scale=2)), "N": 60, "T": 100}}


@pytest.mark.parametrize("route", ROUTES)
def test_each_route_runs_on_one_small_cell(route):
    r = coverage_study(route, [CELLS[route]], 3, rng=np.random.default_rng(2), B=19)[0]
    assert 0 <= r.coverage <= 1 and r.reps == 3 and np.isfinite(r.mean_width)


@pytest.mark.slow
def test_record_fit_with_survivor_counts_reaches_the_optimum():
    """The survivor-count records fit (design T3/ML) uses strictly more information than the
    values-only fit (T4/ML), so at 50 sequences its error must not be larger, and its Wald
    interval must cover near the nominal level. A single start at shape 1 stopped far from the
    maximum in about a quarter of the fits (review findings M2/N2)."""
    from krecord_kl.apps.fitting import parent_from_params
    from krecord_kl.apps.studies import simulate_destructive_designs
    par = parent_from_params("weibull", {"c": 5.781, "scale": 1.628})
    runs = simulate_destructive_designs(par, 1.0, ["T3/ML", "T4/ML"], {"T3/ML": [50], "T4/ML": [50]}, 150,
                                        rng=np.random.default_rng(20261202))
    t3 = next(r for r in runs if r.design == "T3/ML")
    t4 = next(r for r in runs if r.design == "T4/ML")
    assert t3.rel_rmse <= t4.rel_rmse, (t3.rel_rmse, t4.rel_rmse)
    assert getattr(t3, "n_failed", 0) == 0
    assert t3.coverage >= 0.90


def test_excluded_replicates_are_counted_by_cause():
    # review finding M32: replicates with fewer than 5 record values were counted as fits that did not
    # converge, and a row conditional on success was not flagged
    from krecord_kl.apps.cases.cs1_reliability import _basis
    P = Weibull(5.0)
    runs = simulate_destructive_designs(P, 0.7, ["T3/ML"], {"T3/ML": [1]}, 20, rng=np.random.default_rng(2))
    r = runs[0]
    assert r.n_too_few > 0 and r.n_too_few + r.n_failed <= 20
    text = _basis(r, 20)
    assert "with fewer than 5 record values, excluded" in text and "more than 5 % excluded" in text
