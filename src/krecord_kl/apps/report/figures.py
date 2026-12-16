"""Figures: a PNG at 200 dpi and a CSV of the plotted (computed) values."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from .._io import write_rows


def save_figure(fig, path, data, *, guard, exempt=()):
    """Checks every non-exempt data column with the guard, then writes path (PNG) and the CSV of
    `data` beside it (columns of unequal length are padded with empty cells)."""
    path = Path(path)
    cols = list(data)
    arrays = {c: np.asarray(data[c]).ravel() for c in cols}
    for c in cols:
        if c not in exempt:
            guard.check(c, arrays[c])
    n = max((a.size for a in arrays.values()), default=0)
    rows = []
    for i in range(n):
        rows.append({c: (arrays[c][i].item() if hasattr(arrays[c][i], "item") else arrays[c][i])
                     if i < arrays[c].size else None for c in cols})
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200, metadata={"Software": None})
    csv_path = path.with_suffix(".csv")
    write_rows(csv_path, cols, rows)
    return path, csv_path
