"""Fixed-format CSV writing and hashing shared by the data and report layers."""
from __future__ import annotations

import csv
import hashlib
import io
import math
from pathlib import Path


def fmt(v):
    """Fixed formatting: floats as repr (17 significant digits), NaN and None empty, booleans as
    true/false; numpy scalars are converted first (numpy 2 scalars repr as np.float64(...))."""
    import numpy as np
    if v is None:
        return ""
    if isinstance(v, (bool, np.bool_)):
        return "true" if bool(v) else "false"
    if isinstance(v, (float, np.floating)):
        f = float(v)
        return "" if math.isnan(f) else repr(f)
    if isinstance(v, np.integer):
        return str(int(v))
    return str(v)

def write_rows(path, columns, rows):
    """CSV with a fixed column order and LF line endings; returns the bytes written."""
    buf = io.StringIO(newline="")
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(columns)
    for r in rows:
        w.writerow([fmt(r[c] if isinstance(r, dict) else r[i]) for i, c in enumerate(columns)])
    data = buf.getvalue().encode("utf-8")
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_bytes(data)
    return data


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()
