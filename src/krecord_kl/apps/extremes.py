"""Series helpers and model-based quantities for annual-maximum series."""
from __future__ import annotations

import numpy as np


def annual_maxima(dates, values, min_fraction=0.9, year_start_month=1, return_dropped=False):
    """Years, maxima and valid fractions; years with fewer than min_fraction valid days are
    dropped. year_start_month=10 gives water years, labelled by the year in which they end."""
    d = np.asarray(dates, dtype="datetime64[D]")
    v = np.asarray(values, dtype=float)
    if d.size != v.size:
        raise ValueError("dates and values need the same length")
    y = d.astype("datetime64[Y]").astype(int) + 1970
    mo = d.astype("datetime64[M]").astype(int) % 12 + 1
    if year_start_month != 1:
        y = y + (mo >= year_start_month)
    years, maxima, frac, dropped = [], [], [], []
    for yy in np.unique(y):
        sel = y == yy
        start = np.datetime64(f"{yy - (1 if year_start_month != 1 else 0)}-{year_start_month:02d}-01")
        end = np.datetime64(f"{yy + (0 if year_start_month != 1 else 1)}-{year_start_month:02d}-01")
        ndays = int((end - start).astype(int))
        ok = np.isfinite(v[sel])
        f = ok.sum() / ndays
        if f < min_fraction or not ok.any():
            dropped.append(int(yy))
            continue
        years.append(int(yy))
        maxima.append(float(np.max(v[sel][ok])))
        frac.append(float(f))
    out = (np.asarray(years), np.asarray(maxima), np.asarray(frac))
    return out + (dropped,) if return_dropped else out


def return_level(parent, T):
    """The T-year level, Fbar(t_T) = 1/T: parent.cumhaz_inv(ln T)."""
    T = np.asarray(T, dtype=float)
    if np.any(T <= 1):
        raise ValueError("T must exceed 1")
    out = parent.cumhaz_inv(np.log(T))
    return float(out) if np.ndim(out) == 0 else np.asarray(out, dtype=float)


def _pct(v, level):
    a = 1 - level
    v = np.asarray(v, dtype=float)
    return (float(np.quantile(v, a / 2, method="inverted_cdf")), float(np.quantile(v, 1 - a / 2, method="inverted_cdf")))


def return_level_interval(fits, T, level=0.95):
    """Percentile interval of the replicates' return levels (approximate)."""
    return _pct([return_level(m.parent, T) for m in fits.replicates], level)


def true_exceedance_at_estimate(model, fits, T):
    """For each replicate, the original fit's survival at the replicate's T-year level."""
    return np.array([float(model.parent.sf(return_level(m.parent, T))) for m in fits.replicates])


def record_break_probability(parent, current, t, L):
    """1 - F(max(t, current))^L: some annual maximum within L years exceeds both t and the record."""
    return float(1.0 - float(parent.cdf(max(t, current))) ** int(L))


def record_break_interval(fits, current, t, L, level=0.95):
    return _pct([record_break_probability(m.parent, current, t, L) for m in fits.replicates], level)
