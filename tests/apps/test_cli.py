"""Command line: every command on synthetic inputs, the Template F fields of coord --measure and the
exit statuses 0, 2, 3, 4 and 5."""
import importlib
from pathlib import Path

import pytest

from krecord_kl.apps.cli import main
from krecord_kl.apps.data.provenance import write_manifest
from krecord_kl.apps.data.registry import DATASETS, DataDrift, DataMissing, ManifestRow

F = importlib.import_module("krecord_kl.apps.data.fetch")
FIX = Path(__file__).resolve().parent / "fixtures"


def run(capsys, *argv):
    code = main(list(argv))
    out, err = capsys.readouterr()
    return code, out, err


def test_help_and_usage(capsys):
    assert run(capsys, "--help")[0] == 0
    assert run(capsys, "nonsense")[0] == 2


def test_data_list_and_show(capsys):
    code, out, _ = run(capsys, "data", "list", "--csv")
    assert code == 0 and out.splitlines()[0] == "id,title,area,required,access,cached"
    assert {ln.split(",")[0] for ln in out.splitlines()[1:]} == set(DATASETS)
    code, out, _ = run(capsys, "data", "show", "venice")
    assert code == 0 and "citation" in out and "terms" in out
    code, _, err = run(capsys, "data", "show", "nope")
    assert code == 2 and err.count("\n") == 1 and "unknown data set" in err


def test_data_fetch_usage_and_outcomes(capsys, tmp_path, monkeypatch):
    assert run(capsys, "data", "fetch")[0] == 2
    assert run(capsys, "data", "fetch", "--required-only", "venice")[0] == 2
    assert run(capsys, "data", "fetch", "--all", "venice")[0] == 2
    assert run(capsys, "data", "fetch", "nope", "--cache", str(tmp_path))[0] == 2

    def missing(did, cache, **kw):
        raise DataMissing("download failed")
    monkeypatch.setattr(F, "fetch", missing)
    assert run(capsys, "data", "fetch", "venice", "--cache", str(tmp_path))[0] == 3

    def drift(did, cache, **kw):
        raise DataDrift("differs")
    monkeypatch.setattr(F, "fetch", drift)
    assert run(capsys, "data", "fetch", "venice", "secura", "--cache", str(tmp_path))[0] == 4
    monkeypatch.setattr(F, "fetch", lambda did, cache, **kw: [object()])
    code, out, _ = run(capsys, "data", "fetch", "--all", "--required-only", "--cache", str(tmp_path))
    assert code == 0 and out.count("status") == sum(s.required for s in DATASETS.values())


def test_data_verify(capsys, tmp_path):
    cache = tmp_path / "cache"
    assert run(capsys, "data", "verify", "--cache", str(cache))[0] == 3            # nothing cached
    f = tmp_path / "cache" / "processed" / "x.csv"
    f.parent.mkdir(parents=True)
    f.write_bytes(b"a\n1\n")
    row = ManifestRow(dataset_id="venice", file="cache/processed/x.csv", role="processed", authority=True,
                      source_url="", access_method="cran-tarball", version_or_end="", retrieved_utc="", bytes=4,
                      md5_published="", sha256="0" * 64, rows=1, columns="a", licence_field="", licence_source="",
                      citation="", transform="", status="ok")
    write_manifest(cache, [row])
    code, out, _ = run(capsys, "data", "verify", "--cache", str(cache))
    assert code == 4 and "does not match" in out


def test_case_list_and_errors(capsys, tmp_path):
    code, out, _ = run(capsys, "case", "list")
    assert code == 0 and all(c in out for c in ("reliability", "climate", "insurance", "design"))
    assert run(capsys, "case", "run", "nope")[0] == 2
    code, out, _ = run(capsys, "case", "run", "reliability", "--out", str(tmp_path / "o"), "--cache",
                       str(tmp_path / "empty"))
    assert code == 3 and "glass_fibres" in out
    assert (tmp_path / "o" / "reliability" / "report.md").is_file()


def test_report_lint(capsys, tmp_path):
    assert run(capsys, "report", "lint", str(tmp_path / "none"))[0] == 2
    bad = tmp_path / "bad"
    bad.mkdir()
    (bad / "report.md").write_text("---\ncase_id: x\n---\n# nothing\n", encoding="utf-8")
    code, out, _ = run(capsys, "report", "lint", str(bad))
    assert code == 5 and "problem" in out


def test_coord_with_measure(capsys):
    s = str(FIX / "sample.csv")
    code, out, _ = run(capsys, "coord", "--sample", s, "--column", "strength", "--t", "1.0", "--kind", "lower",
                       "--measure", "2", "1", "--csv")
    assert code == 0
    head, vals = out.splitlines()[:2]
    rec = dict(zip(head.split(","), vals.split(",")))
    for f in ("template", "threshold", "probability", "probability_low", "probability_high", "u", "u_low", "u_high",
              "measure", "measure_low", "measure_high", "cond_prob_n", "cond_prob_m", "kappa", "statement"):
        assert f in rec
    assert rec["template"] == "F" and rec["threshold"] == "threshold supplied by the user"
    assert rec["values"] == "12" and float(rec["probability"]) == pytest.approx(6 / 12)
    assert "function of F(t) alone" in out
    assert run(capsys, "coord", "--sample", s, "--column", "x", "--t", "1")[0] == 2
    assert run(capsys, "coord", "--sample", str(FIX / "absent.csv"), "--column", "x", "--t", "1")[0] == 2


def test_design_commands(capsys):
    code, out, _ = run(capsys, "design", "radius", "--n", "3", "--m", "1", "--eps", "0.05")
    assert code == 0 and "data-free" in out and "s_two_sided" in out
    code, out, _ = run(capsys, "design", "threshold", "--h", "0.05", "--n", "3", "--m", "1", "--parent", "exp:1.5")
    assert code == 0 and "t_star" in out
    code, _, err = run(capsys, "design", "threshold", "--h", "0.05", "--n", "3", "--m", "1", "--parent", "bogus:1")
    assert code == 2 and "parent" in err
    code, out, _ = run(capsys, "design", "return-period", "--n", "3", "--m", "1", "--k", "1", "--T", "100", "--csv")
    assert code == 0 and float(out.splitlines()[1].split(",")[5]) == pytest.approx(0.06742, abs=5e-6)
    assert run(capsys, "design", "return-period", "--n", "3", "--m", "1", "--k", "1", "--T", "0.5")[0] == 2
