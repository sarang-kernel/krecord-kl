"""Tables written as CSV with floats as repr, and the raw-data guard."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from .._io import write_rows


class RawDataError(ValueError):
    """A column about to be written looks like individual observations of a data set."""


class RawGuard:
    """Tripwire against committing observations verbatim: a numeric column with at least min_rows finite
    values (default 5, so short columns such as a handful of record values are checked too) is refused when at least min_matches of them, and at least min_fraction of them, equal
    observations exactly. The fraction keeps coarsely rounded data (two decimals) from matching
    unrelated summaries by coincidence; a column of observations matches almost entirely. Exact 0 and
    1 are not match targets: derived probabilities reach them legitimately (a survival function beyond a
    fitted end-point, a Clopper-Pearson bound with no exceedances), and alone they reveal nothing. The guard
    matches exact values only: it does not detect transformed observations or summaries fine enough to
    reconstruct them, which the case studies avoid by construction (for example a coarse ECDF grid)."""

    def __init__(self, arrays, min_rows=5, min_matches=5, min_fraction=0.5):
        vals = []
        for v in (arrays or {}).values():
            a = np.asarray(v, dtype=float).ravel()
            vals.append(a[np.isfinite(a)])
        obs = np.unique(np.concatenate(vals)) if vals else np.zeros(0)
        self._obs = obs[(obs != 0.0) & (obs != 1.0)]
        self.min_rows, self.min_matches, self.min_fraction = int(min_rows), int(min_matches), float(min_fraction)

    def check(self, name, column):
        try:
            a = np.asarray(column, dtype=float).ravel()
        except (TypeError, ValueError):
            return
        a = a[np.isfinite(a)]
        if a.size < self.min_rows or self._obs.size == 0:
            return
        hits = int(np.isin(a, self._obs).sum())
        if hits >= self.min_matches and hits >= self.min_fraction * a.size:
            raise RawDataError(f"column {name!r}: {hits} of {a.size} values equal observations of the data")


def _columns(rows):
    cols = []
    for r in rows:
        for c in r:
            if c not in cols:
                cols.append(c)
    return cols


def write_table(rows, path, *, guard, exempt=()):
    """Writes rows (dicts) as CSV after the guard has checked every non-exempt column."""
    rows = list(rows)
    cols = _columns(rows)
    for c in cols:
        if c in exempt:
            continue
        guard.check(c, [r.get(c) if isinstance(r.get(c), (int, float, np.floating, np.integer)) else np.nan for r in rows])
    write_rows(Path(path), cols, [{c: r.get(c) for c in cols} for r in rows])
    return Path(path)
