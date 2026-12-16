"""Readers: CRAN tarball members (in memory, allowlisted, size-capped), .rda objects, GHCN-Daily
by-station files and USGS OGC CSV pages; the transforms from raw objects to processed tables."""
from __future__ import annotations

import csv
import fnmatch
import gzip
import io
import math
import os
import re
import tarfile
import tempfile
import warnings
from pathlib import Path


def _need_pandas():
    try:
        import pandas as pd
    except ImportError as e:  # pragma: no cover
        raise ImportError("pandas is required: pip install -e .[apps]") from e
    return pd


def read_cran(tar_path, members, max_member_bytes=50 * 2**20):
    """Reads allowlisted members of a CRAN source tarball in memory. `members` holds exact names
    or glob patterns such as "<pkg>/data/<name>.*". Member names with '..' or a leading '/' are
    rejected; each member is capped at max_member_bytes. Nothing is extracted to disk."""
    raw = Path(tar_path).read_bytes()
    out = {}
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as tf:
        for m in tf.getmembers():
            if not any(fnmatch.fnmatchcase(m.name, pat) for pat in members):
                continue
            if m.name.startswith("/") or ".." in m.name.split("/"):
                raise ValueError(f"rejected member name {m.name!r}")
            if not m.isfile():
                continue
            if m.size > max_member_bytes:
                raise ValueError(f"member {m.name} exceeds the size cap ({m.size} bytes)")
            fh = tf.extractfile(m)
            out[m.name] = fh.read(max_member_bytes + 1)
            if len(out[m.name]) > max_member_bytes:
                raise ValueError(f"member {m.name} exceeds the size cap")
    return out


def read_rda_object(raw, name, workdir):
    """Parses one object of an .rda/.RData member with the rdata package. The member is written to
    a temporary file in workdir for rdata.read_rda and deleted after parsing. R data frames and
    numeric vectors only; returns a pandas DataFrame."""
    pd = _need_pandas()
    try:
        import rdata
    except ImportError as e:  # pragma: no cover
        raise ImportError("rdata is required to read .rda files: pip install -e .[apps]") from e
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(suffix=".rda", dir=workdir)
    os.close(fd)
    try:
        Path(tmp).write_bytes(raw)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")      # R classes without a constructor (Date) come back as numbers
            obj = rdata.read_rda(tmp)
    finally:
        os.remove(tmp)
    if name not in obj:
        raise ValueError(f"object {name!r} not found; the file holds {sorted(obj)}")
    o = obj[name]
    if isinstance(o, pd.DataFrame):
        return o
    try:
        import numpy as np
        arr = np.asarray(o)
        if arr.dtype.kind in "fiu" and arr.ndim == 1:
            return pd.DataFrame({"value": arr.astype(float)})
    except Exception:
        pass
    raise ValueError(f"object {name!r} has an unsupported type {type(o).__name__}")


def _braced(text, start):
    depth, i = 0, start
    while i < len(text):
        if text[i] == "{" and (i == 0 or text[i - 1] != "\\"):
            depth += 1
        elif text[i] == "}" and text[i - 1] != "\\":
            depth -= 1
            if depth == 0:
                return text[start + 1:i]
        i += 1
    return text[start + 1:]


def rd_sections(text):
    """Title, description, format, source and references of an Rd file, with markup flattened."""
    out = {}
    for sec in ("title", "description", "format", "source", "references"):
        m = re.search(r"\\" + sec + r"\s*\{", text)
        if m:
            body = _braced(text, m.end() - 1)
            body = re.sub(r"\\[a-zA-Z]+\{([^{}]*)\}", r"\1", body)
            body = re.sub(r"\s+", " ", body.replace("\\", "")).strip()
            out[sec] = body
    return out


def description_field(text, field):
    m = re.search(rf"^{field}:\s*(.+(?:\n[ \t].+)*)", text, flags=re.M)
    return re.sub(r"\s+", " ", m.group(1)).strip() if m else ""


def transform_cran(dataset_id, df):
    """Raw R object -> (columns, rows, description of the transform)."""
    import numpy as np
    if dataset_id == "glass_fibres":
        v = np.asarray(df.iloc[:, 0], dtype=float)
        return ["strength"], [(float(x),) for x in v], "numeric vector glass -> column strength (unchanged values)"
    if dataset_id == "venice":
        rows = []
        for year, rec in zip(df.index, df.itertuples(index=False)):
            for rank, val in enumerate(rec, start=1):
                if val is not None and not (isinstance(val, float) and math.isnan(val)):
                    rows.append((int(float(year)), rank, float(val)))
        return ["year", "rank", "sea_level_cm"], rows, \
            "venice2 (years x 10, missing as NA) -> long table year, rank, sea_level_cm; NA cells dropped"
    if dataset_id == "fort_collins_precip":
        rows = [(int(r.year), int(r.month), int(r.day), float(r.Prec)) for r in df.itertuples(index=False)]
        return ["year", "month", "day", "prec_in"], rows, "Fort: columns year, month, day, Prec -> prec_in (inches)"
    if dataset_id == "danish_fire":
        base = np.datetime64("1970-01-01")
        rows = [(str(base + np.timedelta64(int(round(float(d))), "D")), float(l))
                for d, l in zip(df["Date"], df["Loss"])]
        return ["date", "loss_mdkk"], rows, "danishuni: Date (days since 1970-01-01) -> ISO date; Loss -> loss_mdkk"
    if dataset_id == "secura":
        rows = [(int(y), float(s)) for y, s in zip(df["year"], df["size"])]
        return ["year", "size_eur"], rows, "secura: year, size -> year, size_eur"
    raise ValueError(f"no CRAN transform for {dataset_id!r}")


def read_ghcn_by_station(gz_path, station, elements, end):
    """Streams a GHCN-Daily by-station .csv.gz: keeps the station's rows of the given elements up to
    `end` (YYYY-MM-DD), drops rows with a quality flag, and scales tenths to degC or mm."""
    pd = _need_pandas()
    endk = end.replace("-", "")
    rows = []
    with gzip.open(gz_path, "rt", encoding="ascii", newline="") as fh:
        for rec in csv.reader(fh):
            if len(rec) < 6 or rec[0] != station or rec[2] not in elements or rec[1] > endk:
                continue
            if rec[5].strip():
                continue
            d = f"{rec[1][:4]}-{rec[1][4:6]}-{rec[1][6:8]}"
            rows.append((station, d, rec[2], int(rec[3]) / 10.0))
    return pd.DataFrame(rows, columns=["station", "date", "element", "value"])


def read_usgs_ogc_csv(pages, end):
    """Concatenates USGS OGC API CSV pages and keeps date, value and approval status up to `end`."""
    pd = _need_pandas()
    frames = [pd.read_csv(p) for p in pages]
    df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    tcol = "time" if "time" in df.columns else [c for c in df.columns if "date" in c.lower()][0]
    out = pd.DataFrame({"date": df[tcol].astype(str).str[:10], "discharge_cfs": pd.to_numeric(df["value"], errors="coerce"),
                        "approval_status": df.get("approval_status", pd.Series([""] * len(df)))})
    out = out[out["date"] <= end].sort_values("date").drop_duplicates("date").reset_index(drop=True)
    return out
