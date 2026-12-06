"""Tables written as CSV with floats as repr, and the raw-data guard."""
from __future__ import annotations

import re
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
    matches exact values only: transforms of the observations are matched only when they are declared to it
    (unit conversions, excesses over thresholds; review finding O13), and summaries fine enough to
    reconstruct the data are avoided by construction (for example a coarse ECDF grid). check_text reads the
    decimal numbers of a block of report text and refuses runs of observations that chance does not explain."""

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

    # positional decimals, not versions such as 1.2.3; a full stop after the number may end the sentence
    # (review findings N35, M38, O13)
    _DECIMAL = re.compile(r"(?<![\w.])[-\u2212]?\d+\.(\d+)(?!\w|\.\d)")

    def check_text(self, name, text, *, min_matches=4, alpha=1e-4, window=25):
        """Refuses a block of report text whose decimal numbers equal observations more often than chance
        allows (review findings O13). Each distinct decimal number v with d decimals is compared with the
        observations on its own lattice, step h = 10^-d: its chance of matching by coincidence is taken as
        the fraction of the 2 * window + 1 lattice points around v that are observations. The block is
        refused when at least min_matches numbers equal observations and the probability of at least that
        many coincidental matches (a Poisson-binomial tail) is at most alpha. A p-value written with two
        decimals beside rain recorded in hundredths matches almost surely by chance and does not count; a
        list of the weakest fibre strengths, where observations are sparse, does. Integers (years, counts)
        and numbers in exponent notation are not read. Where nearly every lattice value is an observation
        (the dense middle of a sample) a listing cannot be told from coincidence and is not detected."""
        if self._obs.size == 0:
            return
        seen, p, hits = set(), [], 0
        for m in self._DECIMAL.finditer(str(text or "")):
            d = len(m.group(1))
            v = float(m.group(0).replace("\u2212", "-"))
            if (v, d) in seen:
                continue
            seen.add((v, d))
            h = 10.0 ** -d
            k = round(v / h)
            lo, hi = np.searchsorted(self._obs, [(k - window - 0.5) * h, (k + window + 0.5) * h])
            near = self._obs[lo:hi]
            on = np.unique(np.round(near[np.abs(near / h - np.round(near / h)) < 1e-6] / h))
            p.append(min(1.0, on.size / (2 * window + 1)))
            hits += int(np.isin(v, self._obs))
        if hits < min_matches:
            return
        tail = _poisson_binomial_tail(p, hits)
        if tail <= alpha:
            raise RawDataError(f"text {name!r}: {hits} of {len(p)} decimal numbers equal observations of the data "
                               f"(chance of so many coincidences {tail:.1e})")

def _poisson_binomial_tail(p, m):
    """P(M >= m) for M the number of successes of independent trials with success probabilities p."""
    dist = np.zeros(len(p) + 1)
    dist[0] = 1.0
    for pi in p:
        dist[1:] = dist[1:] * (1.0 - pi) + dist[:-1] * pi
        dist[0] *= 1.0 - pi
    return float(dist[m:].sum())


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
