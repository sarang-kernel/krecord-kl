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


def test_guard_checks_declared_transforms_and_report_text(tmp_path):
    # review finding O13: declared transforms and the report text
    from krecord_kl.apps.cases.common import guard_for
    x = np.array([10.5, 12.25, 13.0, 17.75, 21.5, 30.125, 44.0, 51.5])
    u = 10.0
    plain = RawGuard({"claims": x})
    plain.check("excess", x[x > u] - u)               # not declared: passes
    g = guard_for({}, [("claims", x), ("claims:excess over 10", x[x > u] - u)])
    with pytest.raises(RawDataError):
        g.check("excess", x[x > u] - u)
    with pytest.raises(RawDataError):
        g.check_text("prose", "The claims were 10.5, 12.25, 13.00, 17.75 and 21.50 million.")
    g.check_text("prose", "The median payout is 14.5 (8.43 to 23.4), with 109 exceedances in 11 years.")
    # rain recorded in hundredths: nearly every two-decimal value is an observation, so p-values written
    # with two decimals match by coincidence and are not refused; integers (years) are not read
    coarse = RawGuard({"rain": np.round(np.arange(1, 301) / 100, 2), "year": np.arange(1900.0, 2026.0)})
    coarse.check_text("prose", "p = 0.56, 0.15, 0.78, 0.39, 0.94, 0.03, 0.12, 0.47 and 0.66 for 1931 and 2011.")
    rep = Report("t", "T", ["poisson"], False).bind(tmp_path)
    rep.set_guard(g)
    rep.section("Domain results", "Claims 10.5, 12.25, 13.00, 17.75, 21.50 and 30.125.")
    with pytest.raises(RawDataError):
        rep.write()


def test_text_guard_is_calibrated_on_the_density_of_the_data():
    # review finding O13, round 3: the six weakest values of a sparse sample, written with two significant
    # digits, are refused; unrelated numbers at the data's resolution are refused rarely
    rng = np.random.default_rng(20261206)
    x = np.round(1.63 * rng.weibull(5.78, 63), 2)
    g = RawGuard({"strength": x})
    weakest = ", ".join(f"{v:.2f}" for v in np.unique(x)[:6])
    with pytest.raises(RawDataError):
        g.check_text("prose", f"The weakest fibres broke at {weakest}.")
    g.check_text("prose", f"The weakest fibre broke at {np.unique(x)[0]:.2f}.")      # one value: fewer than 4
    lattice = np.round(np.arange(100, 225) / 100, 2)
    refused = 0
    for n in (5, 8, 10, 15, 25):
        for _ in range(400):
            try:
                g.check_text("prose", " ".join(f"{v:.2f}" for v in rng.choice(lattice, n)))
            except RawDataError:
                refused += 1
    assert refused <= 4                                  # at most 0.2 % of 2000 blocks


def test_text_guard_reads_the_last_number_of_a_sentence():
    # review findings N35, M38, O13 (round 4): a decimal directly before a full stop was not read, so a
    # sentence-final list was judged on one number fewer; version strings stay unread
    rng = np.random.default_rng(20261206)
    x = np.round(1.63 * rng.weibull(5.78, 63), 2)
    g = RawGuard({"strength": x})

    def refused(text):
        try:
            g.check_text("prose", text)
        except RawDataError:
            return True
        return False

    for k in (4, 5, 6):
        vals = ", ".join(f"{v:.2f}" for v in np.unique(x)[:k])
        final, inner = f"The weakest fibres broke at {vals}.", f"The weakest fibres broke at {vals} units."
        assert len(RawGuard._DECIMAL.findall(final)) == k
        assert refused(final) == refused(inner)
    assert [m.group(0) for m in RawGuard._DECIMAL.finditer("at 0.55, 0.74 and 0.93. Version 1.2.3")] == \
        ["0.55", "0.74", "0.93"]
