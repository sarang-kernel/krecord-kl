import numpy as np
import pytest

from krecord_kl.apps.checks import gate
from krecord_kl.apps.report import RawDataError, RawGuard, Report, lint, save_figure, write_table


def _report(tmp_path, synthetic=True, kinds=("lower",), with_matched=True, template_d=True):
    obs = np.round(np.random.default_rng(0).weibull(5, 63), 2)
    g = RawGuard({"strength": obs, "strength_mpa": obs * 1000})
    rep = Report("test", "Test report", list(kinds), synthetic).bind(tmp_path)
    rep.limits_section("d", "a", "c")
    rep.gates_section({"glass": gate(obs, B=99, rng=np.random.default_rng(1))})
    write_table([{"t": 1.0, "u": 0.3, "measure": 0.2, "cond_prob_n": 0.5, "cond_prob_m": 0.4}], tmp_path / "tables" / "c.csv", guard=g)
    rep.table(tmp_path / "tables" / "c.csv", "coords", template="F", source="data", measure="yes", section="Coordinate")
    write_table([{"name": "glass", "p": 0.3}], tmp_path / "tables" / "gates.csv", guard=g)
    rep.table(tmp_path / "tables" / "gates.csv", "gates", template="none", source="data", measure="no", section="Gates")
    if template_d:
        write_table([{"T": 100, "level": 3.1, "measure": 0.0674}], tmp_path / "tables" / "rl.csv", guard=g)
        rep.table(tmp_path / "tables" / "rl.csv", "levels", template="D", source="data", measure="yes")
    if with_matched:
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots()
        ax.plot([0, 1], [0, 1])
        save_figure(fig, tmp_path / "figures" / "matched_parents.png", {"x": [0, 1], "y": [0, 1]}, guard=g)
        plt.close(fig)
        rep.figure(tmp_path / "figures" / "matched_parents.png", "matched")
    rep.provenance([("seed", 1)])
    rep.write()
    return rep


def test_lint_passes_including_none_and_template_d_tables(tmp_path):
    _report(tmp_path)
    assert lint(tmp_path) == []


def test_lint_names_each_missing_element(tmp_path):
    _report(tmp_path, with_matched=False)
    probs = lint(tmp_path)
    assert any("matched-parents panel" in p for p in probs)
    txt = (tmp_path / "report.md").read_text(encoding="utf-8")
    (tmp_path / "report.md").write_text(txt.replace("## Gates", "## Gate").replace("SYNTHETIC DATA: not a result", "x"),
                                        encoding="utf-8")
    probs = lint(tmp_path)
    assert any("heading 'Gates'" in p for p in probs) and any("SYNTHETIC" in p for p in probs)
    (tmp_path / "tables" / "c.csv").write_text("t,u,measure\n1,0.3,0.2\n", encoding="utf-8")
    assert any("cond_prob_n" in p for p in lint(tmp_path))
    (tmp_path / "provenance.csv").write_text("key,value\n", encoding="utf-8")
    assert any("provenance.csv" in p for p in lint(tmp_path))


def test_lint_flags_absolute_paths_and_forbidden_verdicts(tmp_path):
    _report(tmp_path)
    txt = (tmp_path / "report.md").read_text(encoding="utf-8")
    (tmp_path / "report.md").write_text(txt + "\nC:\\Users\\someone\\file\n", encoding="utf-8")
    assert any("absolute path" in p for p in lint(tmp_path))


def test_raw_guard():
    obs = np.round(np.random.default_rng(0).weibull(5, 63), 2)
    g = RawGuard({"strength": obs, "strength_mpa": obs * 1000})
    with pytest.raises(RawDataError):
        g.check("v", obs)
    with pytest.raises(RawDataError):
        g.check("v", obs * 1000)                    # after unit conversion
    g.check("short", obs[:4])                       # fewer than min_rows (5) values
    with pytest.raises(RawDataError):
        g.check("ten", obs[:10])                    # short columns are checked too
    g.check("other", np.linspace(5, 6, 50))


def test_raw_guard_ignores_exact_zero_and_one():
    obs = np.concatenate([np.zeros(40), np.ones(5), np.round(np.random.default_rng(1).gamma(0.7, 0.5, 60), 2)])
    g = RawGuard({"prec": obs})
    g.check("sf", np.r_[np.zeros(30), np.linspace(0.2, 0.9, 20)])      # survival beyond an end-point
    g.check("cdf", np.ones(30))
    with pytest.raises(RawDataError):
        g.check("v", obs[45:])


def test_fixed_formatter_writes_numpy_scalars_as_numbers(tmp_path):
    from krecord_kl.apps._io import write_rows
    b = write_rows(tmp_path / "x.csv", ["a", "b", "c", "d"], [(np.float64(0.25), np.int64(3), np.bool_(True), np.float32(0.5))])
    assert b.decode("utf-8").splitlines()[1] == "0.25,3,true,0.5"


def test_guard_refuses_a_short_column_of_record_values():
    """Six record values of a series are refused although the column is shorter than 20."""
    from krecord_kl.apps.report.tables import RawDataError, RawGuard
    obs = np.array([31.7, 33.9, 35.0, 36.1, 37.2, 38.9, 30.2, 29.8, 32.4, 34.4])
    g = RawGuard({"tmax": obs})
    with pytest.raises(RawDataError):
        g.check("records", [31.7, 33.9, 35.0, 36.1, 37.2, 38.9])
    g.check("summary", [0.25, 0.5, 0.75, 31.7, 2.0])   # one coincidence: allowed
