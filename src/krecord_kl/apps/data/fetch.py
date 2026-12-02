"""Fetch with provenance: restricted redirects, byte caps, hash pinning and drift detection.

CRAN: the raw tarball's SHA-256 is the authority (MD5 from CRAN's PACKAGES checked on first
fetch; the pinned version is fetched from src/contrib or the Archive afterwards). GHCN and USGS:
the processed extract's SHA-256 is the authority (trust on first use, then pinned).
"""
from __future__ import annotations

import datetime
import gzip
import hashlib
import os
import re
import shutil
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

from .provenance import read_manifest, sha256_file, write_card, write_manifest, write_rows
from .readers import (description_field, rd_sections, read_cran, read_ghcn_by_station, read_rda_object,
                      read_usgs_ogc_csv, transform_cran)
from .registry import DATASETS, DEFAULT_CACHE, DataDrift, DataMissing, ManifestRow

_CAPS = {"cran-tarball": 100 * 2**20, "ghcn-by-station": 200 * 2**20, "usgs-ogc-daily": 200 * 2**20}
_PACKAGES = {}


class _RestrictedRedirect(urllib.request.HTTPRedirectHandler):
    """Follows a redirect only to an HTTPS URL on the data set's host."""

    def __init__(self, host):
        self.host = host

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        u = urllib.parse.urlparse(newurl)
        if u.scheme != "https" or u.hostname != self.host:
            raise urllib.error.HTTPError(newurl, code, f"redirect refused: {newurl}", headers, fp)
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def _opener(host):
    return urllib.request.build_opener(_RestrictedRedirect(host))


def _check_url(url, host):
    u = urllib.parse.urlparse(url)
    if u.scheme != "https" or u.hostname != host:
        raise ValueError(f"refusing {url}: not HTTPS on {host}")


def _download(opener, url, dest, cap, timeout, headers=None):
    """Streams url to dest under a byte cap; returns (bytes, sha256, md5, response headers)."""
    req = urllib.request.Request(url)
    for k, v in (headers or {}).items():
        req.add_unredirected_header(k, v)
    h, m, n = hashlib.sha256(), hashlib.md5(), 0
    dest.parent.mkdir(parents=True, exist_ok=True)
    with opener.open(req, timeout=timeout) as resp, open(dest, "wb") as fh:
        hdrs = dict(resp.headers)
        while True:
            chunk = resp.read(1 << 16)
            if not chunk:
                break
            n += len(chunk)
            if n > cap:
                fh.close()
                dest.unlink(missing_ok=True)
                raise ValueError(f"download of {url} exceeds the byte cap of {cap}")
            h.update(chunk)
            m.update(chunk)
            fh.write(chunk)
    return n, h.hexdigest(), m.hexdigest(), hdrs


def _now():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _cran_packages(opener, timeout):
    if "cran" not in _PACKAGES:
        tmp = Path(os.environ.get("TMP", ".")) if False else None
        req = urllib.request.Request("https://cran.r-project.org/src/contrib/PACKAGES.gz")
        with opener.open(req, timeout=timeout) as resp:
            raw = resp.read(50 * 2**20)
        text = gzip.decompress(raw).decode("utf-8", "replace")
        pk = {}
        for blk in text.split("\n\n"):
            f = {}
            for line in blk.split("\n"):
                if ":" in line and not line.startswith((" ", "\t")):
                    k, v = line.split(":", 1)
                    f[k.strip()] = v.strip()
            if "Package" in f:
                pk[f["Package"]] = f
        _PACKAGES["cran"] = pk
    return _PACKAGES["cran"]


def _rel(cache, path):
    return Path(path).resolve().relative_to(Path(cache).resolve().parent).as_posix()


def _replace_rows(cache, dataset_id, new_rows):
    rows = [r for r in read_manifest(cache) if r.dataset_id != dataset_id] + list(new_rows)
    write_manifest(cache, rows)


def _processed_path(cache, dataset_id):
    return Path(cache) / "processed" / f"{dataset_id}.csv"


def _verify_rows(cache, rows):
    problems = []
    for r in rows:
        p = Path(cache).parent / r.file
        if not p.is_file():
            problems.append(f"{r.dataset_id}: {r.file} is missing")
        elif sha256_file(p) != r.sha256:
            problems.append(f"{r.dataset_id}: {r.file} does not match its pinned SHA-256")
    return problems


def _fetch_cran(spec, cache, rows_old, refresh, accept_drift, timeout):
    loc = spec.locator
    pkg = loc["package"]
    opener = _opener(spec.host)
    raw_old = [r for r in rows_old if r.role == "raw"]
    pinned = raw_old[0] if raw_old else None
    rawdir = Path(cache) / "raw" / spec.id
    if pinned is not None and not refresh:
        p = Path(cache).parent / pinned.file
        if p.is_file():
            probs = _verify_rows(cache, rows_old)
            if probs:
                raise DataDrift("; ".join(probs))
            return rows_old
    md5_pub = ""
    if pinned is not None:
        version = pinned.version_or_end
        urls = [f"https://cran.r-project.org/src/contrib/{pkg}_{version}.tar.gz",
                f"https://cran.r-project.org/src/contrib/Archive/{pkg}/{pkg}_{version}.tar.gz"]
    else:
        info = _cran_packages(opener, timeout)
        if pkg not in info:
            raise DataMissing(f"package {pkg} is not listed in CRAN's PACKAGES")
        version, md5_pub = info[pkg]["Version"], info[pkg].get("MD5sum", "")
        urls = [f"https://cran.r-project.org/src/contrib/{pkg}_{version}.tar.gz"]
    tmp = rawdir / f".{pkg}_{version}.tar.gz.part"
    err = None
    for url in urls:
        _check_url(url, spec.host)
        try:
            nbytes, sha, md5, _ = _download(opener, url, tmp, _CAPS[spec.access], timeout)
            break
        except urllib.error.HTTPError as e:
            err = e
            continue
    else:
        raise DataMissing(f"{spec.id}: download failed ({err})")
    status = "ok"
    if pinned is None:
        if md5_pub and md5 != md5_pub:
            tmp.unlink(missing_ok=True)
            raise DataDrift(f"{spec.id}: MD5 {md5} does not match CRAN's published {md5_pub}")
    elif sha != pinned.sha256:
        if not accept_drift:
            tmp.unlink(missing_ok=True)
            raise DataDrift(f"{spec.id}: downloaded tarball SHA-256 {sha} differs from the pinned {pinned.sha256}")
        status = "drift-accepted"
    final = rawdir / f"{pkg}_{version}.tar.gz"
    obj, rd = loc["object"], loc.get("rd", loc["object"])
    members = read_cran(tmp, [f"{pkg}/DESCRIPTION", f"{pkg}/data/{obj}.*", f"{pkg}/man/{rd}.Rd"])
    data_members = [k for k in members if k.startswith(f"{pkg}/data/")]
    if not data_members:
        tmp.unlink(missing_ok=True)
        raise DataMissing(f"{spec.id}: no member {pkg}/data/{obj}.* in the tarball")
    dm = data_members[0]
    if not re.search(r"\.(rda|RData|rdata)$", dm):
        tmp.unlink(missing_ok=True)
        raise ValueError(f"{spec.id}: unsupported member format {dm}")
    desc = members.get(f"{pkg}/DESCRIPTION", b"").decode("utf-8", "replace")
    licence = description_field(desc, "License")
    rdtext = members.get(f"{pkg}/man/{rd}.Rd", b"").decode("utf-8", "replace")
    df = read_rda_object(members[dm], obj, Path(cache) / "tmp")
    cols, prow, transform = transform_cran(spec.id, df)
    proc = _processed_path(cache, spec.id)
    proc_tmp = proc.with_suffix(".csv.part")
    write_rows(proc_tmp, cols, prow)
    if status == "drift-accepted":
        for old in (final, proc):
            if old.is_file():
                shutil.copy2(old, old.with_name(old.name + ".prev"))
    final.parent.mkdir(parents=True, exist_ok=True)
    os.replace(tmp, final)
    os.replace(proc_tmp, proc)
    when = _now()
    url_used = url
    base = dict(dataset_id=spec.id, access_method=spec.access, version_or_end=version, retrieved_utc=when,
                licence_field=licence, licence_source="DESCRIPTION", citation=spec.citation, status=status)
    rows = [ManifestRow(file=_rel(cache, final), role="raw", authority=True, source_url=url_used, bytes=nbytes,
                        md5_published=md5_pub, sha256=sha, rows=0, columns="", transform="", **base),
            ManifestRow(file=_rel(cache, proc), role="processed", authority=False, source_url=url_used,
                        bytes=proc.stat().st_size, md5_published="", sha256=sha256_file(proc), rows=len(prow),
                        columns=" ".join(cols), transform=transform, **base)]
    sec = rd_sections(rdtext) if rdtext else {}
    extra = {"Help page (" + (f"man/{rd}.Rd" if rdtext else "not found") + ")":
             "\n\n".join(f"**{k}.** {v}" for k, v in sec.items()) or "No help page member was found."}
    write_card(cache, spec, rows, extra)
    return rows


def _fetch_ghcn(spec, cache, rows_old, refresh, accept_drift, timeout):
    pd = __import__("pandas")
    opener = _opener(spec.host)
    loc = spec.locator
    end = loc["end"]
    if rows_old and not refresh:
        probs = _verify_rows(cache, [r for r in rows_old if r.authority])
        if probs:
            raise DataDrift("; ".join(probs))
        return rows_old
    frames, raws = [], []
    for st, els in loc["stations"].items():
        url = loc["url"].format(station=st)
        _check_url(url, spec.host)
        dest = Path(cache) / "raw" / spec.id / f"{st}.csv.gz"
        tmp = dest.with_suffix(".gz.part")
        nbytes, sha, _, _ = _download(opener, url, tmp, _CAPS[spec.access], timeout)
        os.replace(tmp, dest)
        raws.append((dest, url, nbytes, sha))
        frames.append(read_ghcn_by_station(dest, st, els, end))
    df = pd.concat(frames, ignore_index=True)
    return _finish_extract(spec, cache, rows_old, accept_drift, df, raws, end,
                           "rows with a quality flag dropped; tenths scaled to degC and mm; cut at " + end)


def _fetch_usgs(spec, cache, rows_old, refresh, accept_drift, timeout):
    opener = _opener(spec.host)
    loc = spec.locator
    if rows_old and not refresh:
        probs = _verify_rows(cache, [r for r in rows_old if r.authority])
        if probs:
            raise DataDrift("; ".join(probs))
        return rows_old
    headers = {}
    key = os.environ.get("USGS_API_KEY")
    if key:
        headers["X-Api-Key"] = key
    url, pages, total, raws = loc["url"], [], 0, []
    i = 0
    while url:
        _check_url(url, spec.host)
        dest = Path(cache) / "raw" / spec.id / f"page_{i:03d}.csv"
        n, sha, _, hdrs = _download(opener, url, dest, _CAPS[spec.access] - total, timeout, headers)
        total += n
        pages.append(dest)
        raws.append((dest, url, n, sha))
        link = hdrs.get("Link") or hdrs.get("link") or ""
        m = re.search(r'<([^>]+)>\s*;\s*rel="?next"?', link)
        url = m.group(1) if m else None
        i += 1
    df = read_usgs_ogc_csv(pages, loc["end"])
    return _finish_extract(spec, cache, rows_old, accept_drift, df, raws, loc["end"],
                           "pages concatenated; date, discharge_cfs, approval_status; cut at " + loc["end"])


def _finish_extract(spec, cache, rows_old, accept_drift, df, raws, end, transform):
    proc = _processed_path(cache, spec.id)
    tmp = proc.with_suffix(".csv.part")
    cols = list(df.columns)
    write_rows(tmp, cols, [tuple(r) for r in df.itertuples(index=False)])
    sha = sha256_file(tmp)
    old = [r for r in rows_old if r.authority]
    status = "ok"
    if old and old[0].sha256 != sha:
        if not accept_drift:
            tmp.unlink(missing_ok=True)
            raise DataDrift(f"{spec.id}: processed extract SHA-256 {sha} differs from the pinned {old[0].sha256}")
        status = "drift-accepted"
        if proc.is_file():
            shutil.copy2(proc, proc.with_name(proc.name + ".prev"))
    os.replace(tmp, proc)
    when = _now()
    base = dict(dataset_id=spec.id, access_method=spec.access, version_or_end=end, retrieved_utc=when,
                licence_field=spec.terms, licence_source="17 U.S.C. 105", citation=spec.citation, status=status)
    rows = [ManifestRow(file=_rel(cache, p), role="raw", authority=False, source_url=u, bytes=n, md5_published="",
                        sha256=h, rows=0, columns="", transform="", **base) for p, u, n, h in raws]
    rows.append(ManifestRow(file=_rel(cache, proc), role="processed", authority=True, source_url=raws[0][1] if raws else "",
                            bytes=proc.stat().st_size, md5_published="", sha256=sha, rows=len(df), columns=" ".join(cols),
                            transform=transform, **base))
    write_card(cache, spec, rows, {})
    return rows


def fetch(dataset_id, cache=DEFAULT_CACHE, *, refresh=False, accept_drift=False, timeout=60.0):
    """Downloads (or verifies) one data set; returns its manifest rows."""
    if dataset_id not in DATASETS:
        raise ValueError(f"unknown data set {dataset_id!r}; known: {sorted(DATASETS)}")
    spec = DATASETS[dataset_id]
    cache = Path(cache)
    rows_old = [r for r in read_manifest(cache) if r.dataset_id == dataset_id]
    fn = {"cran-tarball": _fetch_cran, "ghcn-by-station": _fetch_ghcn, "usgs-ogc-daily": _fetch_usgs}[spec.access]
    rows = fn(spec, cache, rows_old, refresh, accept_drift, timeout)
    if rows is not rows_old:
        _replace_rows(cache, dataset_id, rows)
    return rows


def fetch_all(cache=DEFAULT_CACHE, *, required_only=False, **kw):
    """Fetches every data set (or the required ones); failures are returned, not raised."""
    out = {}
    for did, spec in DATASETS.items():
        if required_only and not spec.required:
            continue
        try:
            out[did] = fetch(did, cache, **kw)
        except Exception as e:      # recorded per data set
            out[did] = e
    return out


def verify(cache=DEFAULT_CACHE):
    """Problems found when checking every manifest row against its file; empty when all match."""
    rows = read_manifest(cache)
    if not rows:
        return ["manifest is empty or missing"]
    return _verify_rows(cache, [r for r in rows if r.authority or r.role == "processed"])


def load(dataset_id, cache=DEFAULT_CACHE):
    """The processed table of a cached data set as a pandas DataFrame."""
    if dataset_id not in DATASETS:
        raise ValueError(f"unknown data set {dataset_id!r}")
    p = _processed_path(cache, dataset_id)
    if not p.is_file():
        raise DataMissing(f"{dataset_id} is not cached; run: python -m krecord_kl.apps data fetch {dataset_id}")
    pd = __import__("pandas")
    return pd.read_csv(p)
