"""Each case study end to end in quick mode: every listed output is written and the report lints clean.
Synthetic inputs (marked slow); the real cache as well (marked slow and data, skipped when absent)."""
import numpy as np
import pytest

from krecord_kl.apps.cases import run_case
from krecord_kl.apps.data.provenance import read_manifest
from krecord_kl.apps.data.registry import DEFAULT_CACHE
from krecord_kl.apps.report import lint

OUTPUTS = {
    "reliability": [
        "figures/design_efficiency.csv",
        "figures/design_efficiency.png",
        "figures/ecdf_fits.csv",
        "figures/ecdf_fits.png",
        "figures/index.csv",
        "figures/matched_parents.csv",
        "figures/matched_parents.png",
        "provenance.csv",
        "report.md",
        "run_log.txt",
        "tables/coordinates.csv",
        "tables/data_card.csv",
        "tables/designs.csv",
        "tables/index.csv",
        "tables/matched_parents.csv",
        "tables/multiload.csv",
    ],
    "climate": [
        "figures/index.csv",
        "figures/matched_parents.csv",
        "figures/matched_parents.png",
        "figures/record_break.csv",
        "figures/record_break.png",
        "figures/record_counts.csv",
        "figures/record_counts.png",
        "figures/trend_power.csv",
        "figures/trend_power.png",
        "figures/venice.csv",
        "figures/venice.png",
        "provenance.csv",
        "report.md",
        "run_log.txt",
        "tables/data_cards.csv",
        "tables/fixed_levels.csv",
        "tables/gates.csv",
        "tables/index.csv",
        "tables/record_statistics.csv",
        "tables/records_only_fit.csv",
        "tables/return_levels.csv",
        "tables/venice_rlargest.csv",
    ],
    "insurance": [
        "figures/index.csv",
        "figures/matched_tails.csv",
        "figures/matched_tails.png",
        "figures/premiums.csv",
        "figures/premiums.png",
        "figures/retention_kl.csv",
        "figures/retention_kl.png",
        "figures/tail_fit.csv",
        "figures/tail_fit.png",
        "provenance.csv",
        "report.md",
        "run_log.txt",
        "tables/data_cards.csv",
        "tables/gates.csv",
        "tables/index.csv",
        "tables/matched_tails.csv",
        "tables/premiums.csv",
        "tables/retention.csv",
    ],
    "design": [
        "figures/coverage.csv",
        "figures/coverage.png",
        "figures/efficiency.csv",
        "figures/efficiency.png",
        "figures/index.csv",
        "figures/kappa_map.csv",
        "figures/kappa_map.png",
        "figures/master_curves.csv",
        "figures/master_curves.png",
        "figures/matched_parents.csv",
        "figures/matched_parents.png",
        "figures/tk_isolines.csv",
        "figures/tk_isolines.png",
        "provenance.csv",
        "report.md",
        "run_log.txt",
        "tables/coverage.csv",
        "tables/index.csv",
        "tables/index_offset.csv",
        "tables/radius.csv",
        "tables/readback.csv",
        "tables/replicates.csv",
        "tables/return_period.csv",
    ],
}
REQUIRED = {"reliability": ["glass_fibres"], "climate": ["fort_collins_precip", "venice"],
            "insurance": ["danish_fire", "secura"], "design": []}


def _check(d, case):
    missing = [f for f in OUTPUTS[case] if not (d / f).is_file()]
    assert not missing, missing
    assert lint(d) == []


@pytest.mark.slow
@pytest.mark.parametrize("case", sorted(OUTPUTS))
def test_case_quick_synthetic(tmp_path, case):
    res = run_case(case, out=tmp_path, cache=tmp_path / "no-cache", quick=True, synthetic=True)
    assert res.missing_required == []
    _check(tmp_path / case, case)
    assert "SYNTHETIC" in (tmp_path / case / "report.md").read_text(encoding="utf-8")


@pytest.mark.slow
@pytest.mark.data
@pytest.mark.parametrize("case", sorted(OUTPUTS))
def test_case_quick_real_data(tmp_path, case):
    cached = {r.dataset_id for r in read_manifest(DEFAULT_CACHE)} if DEFAULT_CACHE.exists() else set()
    if not set(REQUIRED[case]) <= cached:
        pytest.skip("required data sets are not cached")
    res = run_case(case, out=tmp_path, cache=DEFAULT_CACHE, quick=True)
    assert res.missing_required == []
    _check(tmp_path / case, case)
    if case == "climate":                 # review finding N31: maxima tied at a fixed level are counted and jittered
        import pandas as pd
        fl = pd.read_csv(tmp_path / case / "tables" / "fixed_levels.csv")
        cp = fl[(fl["series"] == "Central Park TMAX") & (fl["t"] == 35.0) & fl["method"].str.startswith("Clopper")]
        assert (cp["ties_at_t"] > 0).all() and (cp["F_bar_jitter_low"] > cp["F_bar"]).all()
        # review finding M40: both tie conventions are given; the jitter range lies between them
        assert (cp["F_bar_ge"] > cp["F_bar_jitter_high"]).all()
        assert ((cp["F_bar_ge"] - cp["F_bar"]) * 157 - cp["ties_at_t"]).abs().max() < 1e-6
        assert "depends on the tie convention" in (tmp_path / case / "report.md").read_text(encoding="utf-8")


def _row(design, parent, t, size, kind, rmse, cov=float("nan")):
    return {"design": design, "parent": parent, "t": t, "size": size, "kind": kind, "rel_rmse": rmse, "coverage": cov}


def test_reliability_decision_text_is_computed_from_the_designs_table():
    from krecord_kl.apps.cases.cs1_reliability import _check_text
    rows = [_row("T5", "Weibull fit", 1.0, 5, "analytic", 0.40), _row("T5", "Weibull fit", 1.0, 5, "simulated", 0.60),
            _row("T5", "Weibull fit", 1.0, 50, "analytic", 0.10), _row("T5", "Weibull fit", 1.0, 50, "simulated", 0.103),
            _row("T3/ML", "Weibull fit", 1.0, 50, "simulated", 0.1, 0.95),
            _row("T3/ML", "lognormal fit", 1.0, 50, "simulated", 0.2, 0.52)]
    text = _check_text(rows)
    assert "within 3 %" in text and "understate the simulated RMSE of T5 (R = 5) by up to 50 %" in text
    assert "covers 0.95 to 0.95" in text and "falls to 0.52 at t = 1 with 50 sequences" in text


def test_reliability_decision_text_follows_the_sign_of_the_deviation():
    from krecord_kl.apps.cases.cs1_reliability import _check_text
    rows = [_row("T2", "Weibull fit", 1.0, 50, "analytic", 0.50), _row("T2", "Weibull fit", 1.0, 50, "simulated", 0.40),
            _row("T2", "Weibull fit", 1.0, 500, "analytic", 0.10), _row("T2", "Weibull fit", 1.0, 500, "simulated", 0.10),
            _row("T1", "Weibull fit", 1.0, 50, "analytic", 0.30), _row("T1", "Weibull fit", 1.0, 50, "simulated", 0.31),
            _row("T1", "Weibull fit", 1.0, 500, "analytic", 0.10), _row("T1", "Weibull fit", 1.0, 500, "simulated", 0.10)]
    text = _check_text(rows)
    # with no understated design the first clause names its subject (review finding M36)
    assert "At the smallest sizes the analytic values overstate the simulated RMSE for T2 (N = 50) by up to 20 %" in text
    assert "they agree within 3 % for T1 (N = 50)" in text
    assert "understate" not in text and "optimistic" not in text


def test_reliability_decision_text_states_only_what_the_table_shows():
    from krecord_kl.apps.cases.cs1_reliability import _check_text
    # a design simulated at one size has no smallest size; a misspecified coverage above the Weibull-truth
    # minimum does not 'fall' (review finding M30)
    rows = [_row("T4", "Weibull fit", 1.0, 5, "analytic", 0.40), _row("T4", "Weibull fit", 1.0, 5, "simulated", 0.90),
            _row("T5", "Weibull fit", 1.0, 5, "analytic", 0.40), _row("T5", "Weibull fit", 1.0, 5, "simulated", 0.30),
            _row("T5", "Weibull fit", 1.0, 50, "analytic", 0.10), _row("T5", "Weibull fit", 1.0, 50, "simulated", 0.10),
            _row("T3/ML", "Weibull fit", 1.0, 50, "simulated", 0.1, 0.90),
            _row("T3/ML", "lognormal fit", 1.0, 50, "simulated", 0.2, 0.93)]
    text = _check_text(rows)
    assert "T4" not in text and "the analytic values overstate the simulated RMSE for T5 (R = 5) by up to 25 %" in text
    assert "falls to" not in text and "is at least 0.93" in text


def test_multiload_table_puts_record_counts_and_one_ramped_test_at_a_cost_independent_of_the_loads():
    # review finding N12
    from krecord_kl import Weibull
    from krecord_kl.apps.cases.cs1_reliability import MULTI_K, _multiload, _multiload_text
    rows = _multiload(Weibull(5.78, 1.628), "Weibull fit", (5.78, 1.628))
    for eps in (0.1, 0.2):
        def d(design, scheme):
            return [r["destroyed_mean"] for r in rows if r["target_rel_rmse"] == eps and r["design"] == design
                    and r["scheme"].startswith(scheme)]
        assert len(set(d("T4", "record"))) == 1 and len(set(d("T2", "one test"))) == 1
        sep = d("T5", "separate")
        assert sep == sorted(sep) and len(sep) == len(MULTI_K)
    assert "record-count design T4 destroys" in _multiload_text(rows)


def test_grid_note_detects_whole_fahrenheit_values_converted_to_celsius():
    # review finding N31: GHCN TMAX in deg C lies on the whole-degree Fahrenheit grid (steps of 5/9 deg C)
    from krecord_kl.apps.cases.cs2_climate import _grid_note
    on = np.round((np.arange(85.0, 105.0) - 32.0) / 1.8, 1)
    assert "Fahrenheit" in _grid_note(on, "deg C")
    assert _grid_note(np.round(np.linspace(29.0, 41.0, 121), 1), "deg C") == ""
    assert _grid_note(on, "mm") == ""
