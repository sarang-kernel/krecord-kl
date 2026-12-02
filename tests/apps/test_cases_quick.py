"""Each case study end to end in quick mode: every listed output is written and the report lints clean.
Synthetic inputs (marked slow); the real cache as well (marked slow and data, skipped when absent)."""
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
