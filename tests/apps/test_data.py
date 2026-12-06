"""Data layer: registry, manifest, verification and drift, the CRAN reader, redirect and header
handling, the .rda, GHCN and USGS readers, and the fixed-format writer. Offline except where marked."""
import dataclasses
import hashlib
import io
import shutil
import tarfile
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import pytest

from krecord_kl.apps._io import sha256_file, write_rows
import importlib

F = importlib.import_module("krecord_kl.apps.data.fetch")      # the package re-exports the function fetch
R = importlib.import_module("krecord_kl.apps.data.readers")
from krecord_kl.apps.data.provenance import read_manifest, write_manifest
from krecord_kl.apps.data.registry import DATASETS, DEFAULT_CACHE, DataDrift, ManifestRow

FIX = Path(__file__).resolve().parent / "fixtures"


def _row(**kw):
    base = dict(dataset_id="glass_fibres", file="cache/processed/glass_fibres.csv", role="processed", authority=False,
                source_url="https://cran.r-project.org/x", access_method="cran-tarball", version_or_end="1.0",
                retrieved_utc="2026-12-01T00:00:00Z", bytes=10, md5_published="", sha256="0" * 64, rows=3,
                columns="strength", licence_field="GPL (>= 2)", licence_source="DESCRIPTION", citation="c",
                transform="t", status="ok")
    base.update(kw)
    return ManifestRow(**base)


def test_every_spec_is_complete():
    assert set(DATASETS) == {"glass_fibres", "venice", "fort_collins_precip", "danish_fire", "secura", "ghcn_daily",
                             "usgs_daily"}
    for did, s in DATASETS.items():
        assert s.id == did
        for f in ("title", "area", "access", "host", "citation", "terms"):
            assert isinstance(getattr(s, f), str) and getattr(s, f).strip(), (did, f)
        assert isinstance(s.required, bool) and isinstance(s.locator, dict) and s.locator
        assert isinstance(s.variables, dict) and s.variables
        assert s.access in F._CAPS
        assert "url" in s.locator or "package" in s.locator


def test_manifest_round_trip(tmp_path):
    rows = [_row(), _row(file="cache/raw/x.tar.gz", role="raw", authority=True, columns="", rows=0,
                         citation='quoted "text", with comma')]
    write_manifest(tmp_path / "cache", rows)
    assert read_manifest(tmp_path / "cache") == rows


def test_fixed_format_writer_is_byte_stable(tmp_path):
    rows = [(1.0, 0.1 + 0.2, "a,b"), (2.5e-300, float("nan"), "c")]
    a = write_rows(tmp_path / "a.csv", ["x", "y", "z"], rows)
    b = write_rows(tmp_path / "b.csv", ["x", "y", "z"], rows)
    assert a == b == (tmp_path / "a.csv").read_bytes()
    assert b"\r\n" not in a


def _finish(cache, df, rows_old=(), accept=False):
    return F._finish_extract(DATASETS["usgs_daily"], cache, list(rows_old), accept, df, [], "2000-12-31", "test")


def test_first_fetch_verification_and_drift_leave_cache_untouched(tmp_path):
    import pandas as pd
    cache = tmp_path / "cache"
    df1 = pd.DataFrame({"date": ["2000-01-01"], "discharge_cfs": [100.0], "approval_status": ["Approved"]})
    rows = _finish(cache, df1)                       # first fetch: nothing pinned yet
    assert [r.status for r in rows] == ["ok"] and rows[0].authority
    write_manifest(cache, rows)
    assert F.verify(cache) == []
    proc = F._processed_path(cache, "usgs_daily")
    before = proc.read_bytes()
    df2 = df1.assign(discharge_cfs=[101.0])
    with pytest.raises(DataDrift):
        _finish(cache, df2, rows)
    assert proc.read_bytes() == before and not proc.with_suffix(".csv.part").exists()
    rows2 = _finish(cache, df2, rows, accept=True)
    assert rows2[-1].status == "drift-accepted" and proc.with_name(proc.name + ".prev").read_bytes() == before
    proc.write_bytes(b"tampered\n")
    write_manifest(cache, rows2)
    assert any("does not match" in p for p in F.verify(cache))


def _tarball(path, pkg="ismev", extra=()):
    import rdata
    tmp = path.parent / "glass.rda"
    rdata.write_rda(str(tmp), {"glass": np.array([0.55, 0.93, 1.25, 1.5, 2.24])}, compression=None)
    files = {f"{pkg}/DESCRIPTION": b"Package: ismev\nVersion: 9.9\nLicense: GPL (>= 2)\n",
             f"{pkg}/data/glass.rda": tmp.read_bytes(),
             f"{pkg}/man/glass.Rd": b"\\name{glass}\\title{Breaking strengths}\\description{Glass fibres.}",
             f"{pkg}/R/other.R": b"x <- 1\n"}
    files.update(dict(extra))
    with tarfile.open(path, "w:gz") as tf:
        for name, data in files.items():
            ti = tarfile.TarInfo(name)
            ti.size = len(data)
            tf.addfile(ti, io.BytesIO(data))
    return path


def test_read_cran_allowlist_cap_and_traversal(tmp_path):
    pytest.importorskip("rdata")
    p = _tarball(tmp_path / "pkg.tar.gz")
    got = R.read_cran(p, ["ismev/DESCRIPTION", "ismev/data/glass.*"])
    assert sorted(got) == ["ismev/DESCRIPTION", "ismev/data/glass.rda"]
    with pytest.raises(ValueError, match="size cap"):
        R.read_cran(p, ["ismev/data/glass.*"], max_member_bytes=10)
    bad = _tarball(tmp_path / "bad.tar.gz", extra=[("ismev/../evil.rda", b"x")])
    with pytest.raises(ValueError, match="rejected member"):
        R.read_cran(bad, ["ismev/*"])


def _offline_cran(monkeypatch, tarball, md5):
    monkeypatch.setattr(F, "_cran_packages", lambda opener, timeout: {"ismev": {"Version": "9.9", "MD5sum": md5}})

    def fake_download(opener, url, dest, cap, timeout, headers=None):
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(tarball, dest)
        b = dest.read_bytes()
        return len(b), hashlib.sha256(b).hexdigest(), hashlib.md5(b).hexdigest(), {}
    monkeypatch.setattr(F, "_download", fake_download)


def test_cran_first_fetch_then_verify_offline(tmp_path, monkeypatch):
    pytest.importorskip("rdata")
    tb = _tarball(tmp_path / "src.tar.gz")
    _offline_cran(monkeypatch, tb, hashlib.md5(tb.read_bytes()).hexdigest())
    cache = tmp_path / "data" / "cache"
    rows = F.fetch("glass_fibres", cache)
    assert {r.role for r in rows} == {"raw", "processed"} and all(r.status == "ok" for r in rows)
    assert F.load("glass_fibres", cache)["strength"].tolist() == [0.55, 0.93, 1.25, 1.5, 2.24]
    assert F.verify(cache) == []
    key = lambda r: r.file
    assert sorted(F.fetch("glass_fibres", cache), key=key) == sorted(rows, key=key)   # verified, not downloaded
    proc = F._processed_path(cache, "glass_fibres")
    proc.write_bytes(proc.read_bytes() + b"9\n")
    with pytest.raises(DataDrift):
        F.fetch("glass_fibres", cache)
    assert proc.read_bytes().endswith(b"9\n")                      # the cached file is left as it is


def test_cran_md5_mismatch_is_drift(tmp_path, monkeypatch):
    pytest.importorskip("rdata")
    tb = _tarball(tmp_path / "src.tar.gz")
    _offline_cran(monkeypatch, tb, "0" * 32)
    cache = tmp_path / "data" / "cache"
    with pytest.raises(DataDrift, match="MD5"):
        F.fetch("glass_fibres", cache)
    assert not list((cache / "raw").rglob("*.tar.gz")) and not list((cache / "raw").rglob("*.part"))


def test_redirects_only_to_https_on_the_same_host():
    h = F._RestrictedRedirect("cran.r-project.org")
    req = urllib.request.Request("https://cran.r-project.org/a")
    for bad in ("https://example.org/a", "http://cran.r-project.org/a"):
        with pytest.raises(urllib.error.HTTPError):
            h.redirect_request(req, None, 302, "Found", {}, bad)
    assert h.redirect_request(req, None, 302, "Found", {}, "https://cran.r-project.org/b").full_url.endswith("/b")
    with pytest.raises(ValueError):
        F._check_url("http://cran.r-project.org/a", "cran.r-project.org")


class _Resp(io.BytesIO):
    headers = {"Link": ""}

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()


class _Opener:
    def __init__(self, body):
        self.body, self.req = body, None

    def open(self, req, timeout):
        self.req = req
        return _Resp(self.body)


def test_key_header_is_unredirected_and_cap_enforced(tmp_path):
    op = _Opener(b"x" * 100)
    n, sha, md5, _ = F._download(op, "https://api.waterdata.usgs.gov/a", tmp_path / "a.csv", 1000, 5, {"X-Api-Key": "k"})
    assert n == 100 and sha == hashlib.sha256(b"x" * 100).hexdigest()
    assert op.req.has_header("X-api-key") and "X-api-key" in op.req.unredirected_hdrs
    assert "X-api-key" not in op.req.headers
    with pytest.raises(ValueError, match="byte cap"):
        F._download(_Opener(b"x" * 100), "https://h/a", tmp_path / "b.csv", 50, 5)
    assert not (tmp_path / "b.csv").exists()


def test_rda_reader_on_fixture(tmp_path):
    pytest.importorskip("rdata")
    p = FIX / "tiny.rda"
    if not p.is_file():
        pytest.skip("fixtures/tiny.rda absent: run tests/apps/fixtures/make_fixtures.py")
    df = R.read_rda_object(p.read_bytes(), "glass", tmp_path)
    assert df.shape == (12, 1) and df.iloc[0, 0] == 0.55
    with pytest.raises(ValueError, match="not found"):
        R.read_rda_object(p.read_bytes(), "other", tmp_path)
    assert not list(tmp_path.glob("*.rda"))                        # the temporary member is removed


def test_ghcn_streaming_reader():
    df = R.read_ghcn_by_station(FIX / "ghcn_tiny.csv.gz", "USX00000001", {"TMAX", "PRCP"}, "2000-12-31")
    assert df.to_dict("list") == {"station": ["USX00000001"] * 4,
                                  "date": ["1999-12-31", "2000-01-01", "2000-01-01", "2000-01-03"],
                                  "element": ["TMAX", "TMAX", "PRCP", "TMAX"], "value": [30.1, -1.2, 25.4, 35.5]}


def test_usgs_page_reader():
    df = R.read_usgs_ogc_csv([FIX / "usgs_page_0.csv", FIX / "usgs_page_1.csv"], "2000-01-03")
    assert df["date"].tolist() == ["2000-01-01", "2000-01-02", "2000-01-03"]
    assert df["discharge_cfs"].iloc[0] == 100.0 and np.isnan(df["discharge_cfs"].iloc[2])
    assert df["approval_status"].tolist() == ["Approved", "Approved", "Provisional"]


@pytest.mark.network
@pytest.mark.parametrize("did", sorted(DATASETS))
def test_fetch_each_data_set(tmp_path, did):
    rows = F.fetch(did, tmp_path / "data" / "cache")
    assert any(r.role == "processed" for r in rows)


@pytest.mark.data
@pytest.mark.parametrize("did", sorted(DATASETS))
def test_load_each_cached_data_set(did):
    if not any(r.dataset_id == did for r in read_manifest(DEFAULT_CACHE)):
        pytest.skip(f"{did} is not cached")
    assert len(F.load(did, DEFAULT_CACHE)) > 0


def test_src_tree_hash_ignores_line_endings_and_sees_every_change(tmp_path):
    # review finding O27: a copy without git history can check that its code is the code of the runs
    import shutil
    from pathlib import Path
    from krecord_kl.apps.data.provenance import src_tree_sha256
    pkg = Path(__file__).resolve().parents[2] / "src" / "krecord_kl"
    copy = tmp_path / "krecord_kl"
    shutil.copytree(pkg, copy, ignore=shutil.ignore_patterns("__pycache__"))
    assert src_tree_sha256(copy) == src_tree_sha256(pkg)
    f = copy / "apps" / "sequences.py"
    f.write_bytes(f.read_bytes().replace(b"\r\n", b"\n").replace(b"\n", b"\r\n"))
    assert src_tree_sha256(copy) == src_tree_sha256(pkg)
    f.write_bytes(f.read_bytes() + b"# changed\r\n")
    assert src_tree_sha256(copy) != src_tree_sha256(pkg)
