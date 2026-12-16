"""Library values for the Julia/Arb cross-check.

Evaluates the krecord_kl library (float backend and mp backend) at every
cross-check point and writes ``python_values.csv`` beside this script.  The
point list defined here is the single source of the points: the Julia script
``certify.jl`` reads the same CSV and computes a rigorous Arb enclosure for
each row.

Usage (from the repository root)::

    PYTHONPATH=src python crosscheck/julia/python_values.py [--dps 40]

Columns of python_values.csv
----------------------------
id            row number
group         point family (regime group for D and D')
quantity      D, Dprime, log_hazard_ratio, corollary_D_bound, D_past,
              log_rev_hazard_ratio, D_kvl, H_tot, D_at_zero, residual_kl,
              residual_kl_derivative, bound3_threshold
n, m, k, l    orders and record parameters (binary doubles, repr)
s             gamma-scale point (repr of a binary double); empty for t-scale rows
parent, t, t_kind
              t-scale rows only: parent spec, time, and whether t is the
              binary double nearest the decimal ("double") or the exact
              decimal ("decimal")
regime        the library's evaluation regime for this point (float backend)
float_value   float backend value (repr), or empty
mp_value      mp backend value at ``dps`` digits (50 significant digits printed), or empty
mp_dps        dps passed to the mp backend
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))

import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import krecord_kl as kk  # noqa: E402
from krecord_kl import divergence as dv  # noqa: E402
from krecord_kl import special as sp_  # noqa: E402
from krecord_kl import measures as ms  # noqa: E402
from krecord_kl import paper  # noqa: E402
from krecord_kl.parents import Exponential  # noqa: E402


def s_asym(n, m):
    return dv.asymptotic_threshold(n, m)


def d_points():
    """(group, n, m, s) for D and D'.  Groups follow docs/numerics.md section 3."""
    P = []
    # closed form, 0 < s <= 1, |d| >= 0.25, max(n, m) <= 60
    for s in (1e-300, 1e-6, 1e-3, 0.1, 0.5, 1.0):
        P.append(("small-s closed form", 3.0, 1.0, s))
    P += [("small-s closed form", 2.0, 5.0, 0.01), ("small-s closed form", 2.0, 5.0, 0.5),
          ("small-s closed form", 1.0, 0.5, 1.0), ("small-s closed form", 0.5, 3.0, 0.1),
          ("small-s closed form", 10.0, 3.0, 0.5), ("small-s closed form", 3.0, 2.0, 1e-6),
          ("small-s closed form", 1.0, 3.0, 1e-6)]
    # near-diagonal pairs at small s (centred Gauss-Legendre)
    P += [("near-diagonal small s", 2.0001, 2.0, 0.5), ("near-diagonal small s", 2.0, 2.01, 1e-4),
          ("near-diagonal small s", 1.0, 1.001, 0.1), ("near-diagonal small s", 10.0, 10.2, 0.5),
          ("near-diagonal small s", 0.5, 0.6, 1e-3), ("near-diagonal small s", 5.0, 4.999, 1.0),
          ("near-diagonal small s", 2.0, 1.8, 0.5)]
    # mid range, 1 < s < s_asym, max(n, m) <= 60 (centred Gauss-Laguerre)
    P += [("mid range", 3.0, 1.0, 2.1), ("mid range", 3.0, 1.0, 5.0), ("mid range", 3.0, 1.0, 20.0),
          ("mid range", 2.0, 5.0, 1.9), ("mid range", 2.0, 5.0, 30.0), ("mid range", 10.0, 3.0, 50.0),
          ("mid range", 50.0, 1.0, 20.0), ("mid range", 1.0, 50.0, 10.0), ("mid range", 60.0, 59.0, 60.0),
          ("mid range", 0.5, 1.0, 100.0), ("mid range", 3.0, 2.9, 1.01), ("mid range", 5.0, 4.999, 30.0),
          ("mid range", 20.0, 10.0, 100.0)]
    # just below s_asym (D' series switch region)
    P += [("below s_asym", 40.0, 39.5, 0.999 * s_asym(40.0, 39.5)),
          ("below s_asym", 3.0, 1.0, 0.6 * s_asym(3.0, 1.0)),
          ("below s_asym", 5.0, 1.0, 0.999 * s_asym(5.0, 1.0)),
          ("below s_asym", 60.0, 59.75, 0.999 * s_asym(60.0, 59.75))]
    # beyond s_asym (asymptotic series)
    P += [("beyond s_asym", 3.0, 1.0, 500.0), ("beyond s_asym", 3.0, 1.0, 1e4),
          ("beyond s_asym", 3.0, 1.0, 1e6), ("beyond s_asym", 3.0, 1.0, 1e8),
          ("beyond s_asym", 2.0, 5.0, 2000.0), ("beyond s_asym", 2.0, 5.0, 1e5),
          ("beyond s_asym", 2.0, 1.0, 1e3), ("beyond s_asym", 20.0, 10.0, 1e3),
          ("beyond s_asym", 5.0, 1.0, 1.01 * s_asym(5.0, 1.0)), ("beyond s_asym", 200.0, 150.0, 1e4)]
    # large orders (max(n, m) > 60, adaptive quadrature or closed form where D > 50)
    P += [("large orders", 100.0, 1.0, 50.0), ("large orders", 1.0, 100.0, 1.0),
          ("large orders", 1.0, 200.0, 1.01), ("large orders", 150.0, 149.7, 0.5),
          ("large orders", 80.0, 79.0, 0.5), ("large orders", 300.0, 1.0, 100.0),
          ("large orders", 500.0, 2.0, 600.0), ("large orders", 1000.0, 1.0, 0.5),
          ("large orders", 1000.0, 1.0, 1000.0), ("large orders", 1.0, 1000.0, 1.01),
          ("large orders", 1000.0, 999.0, 990.0), ("large orders", 240.0, 239.0, 1.0),
          ("large orders", 0.5, 200.0, 1e-2), ("large orders", 200.0, 0.5, 1e-2),
          ("large orders", 0.5, 200.0, 1e-300)]
    return P


def past_points():
    return [(3.0, 1.0, 2.1), (3.0, 1.0, 1e-6), (3.0, 1.0, 1e-3), (3.0, 1.0, 100.0),
            (2.0, 5.0, 0.5), (2.0, 5.0, 5.0), (5.0, 3.0, 5.0), (10.0, 3.0, 20.0),
            (2.0001, 2.0, 1e-4), (3.0, 3.00001, 2.0), (500.0, 400.0, 450.0), (20.0, 10.0, 1e-6)]


def kvl_points():
    """(n, k, l, s)."""
    return [(3.0, 2.0, 5.0, 0.5), (1.0, 2.0, 5.0, 1.0), (3.0, 1.0, 1.01, 1e-6), (2.0, 1.0, 1.01, 10.0),
            (3.0, 5.0, 6.0, 2.1), (3.0, 100.0, 101.0, 5.0), (10.0, 2.0, 3.0, 1e3),
            (0.1, 1.0, 2.0, 1e-12), (2.0, 1.0, 1.0 + 1e-7, 0.5), (5.0, 3.0, 2.0, 1e8)]


def htot_pairs():
    return [(3.0, 1.0), (2.0, 1.0), (2.0, 5.0), (0.5, 3.0), (1000.0, 1000.01), (60.0, 59.0)]


def d_regime(n, m, s):
    """Label of the float backend's regime for D (and D') at (n, m, s)."""
    if s == 0:
        return "unconditional value"
    sa = s_asym(n, m)
    big = max(n, m) > dv.GL_MAX_ORDER
    if s <= dv.S_SMALL:
        if big:
            return "adaptive centred (large orders)"
        if abs(n - m) < dv.NEAR_DIAGONAL:
            return "centred Gauss-Legendre (near diagonal)"
        _, amp = dv._D_small_closed(n, m, s)
        return "closed form" if amp <= dv.CANCEL_MAX else "centred Gauss-Legendre (cancellation)"
    if s >= max(sa, dv.S_SMALL):
        return "asymptotic series"
    base = "adaptive centred (large orders)" if big else "centred Gauss-Laguerre"
    sp_series = max(dv.asymptotic_threshold(n, m, tol=dv.PRIME_SERIES_TOL), dv.S_SMALL)
    if s >= sp_series:
        base += "; D' by series"
    return base


def mpstr(v):
    return mp.nstr(v, 50, min_fixed=1, max_fixed=0) if v is not None else ""


def fstr(v):
    return repr(float(v)) if v is not None else ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dps", type=int, default=40)
    ap.add_argument("--out", default=str(HERE / "python_values.csv"))
    a = ap.parse_args()
    dps = a.dps
    rows = []

    def add(group, q, n="", m="", k="", l="", s="", parent="", t="", t_kind="", regime="", fv=None, mv=None):
        rows.append(dict(group=group, quantity=q, n=fstr(n) if n != "" else "", m=fstr(m) if m != "" else "",
                         k=fstr(k) if k != "" else "", l=fstr(l) if l != "" else "",
                         s=fstr(s) if s != "" else "", parent=parent, t=t, t_kind=t_kind, regime=regime,
                         float_value=fstr(fv), mp_value=mpstr(mv), mp_dps=dps if mv is not None else ""))

    t0 = time.time()
    for group, n, m, s in d_points():
        reg = d_regime(n, m, s)
        add(group, "D", n, m, s=s, regime=reg, fv=dv.D(n, m, s), mv=dv.D(n, m, s, backend="mp", dps=dps))
        add(group, "Dprime", n, m, s=s, regime=reg, fv=dv.D_prime(n, m, s),
            mv=dv.D_prime(n, m, s, backend="mp", dps=dps))
        lhr = sp_.log_gamma_hazard_ratio(n, m, s)
        add(group, "log_hazard_ratio", n, m, s=s, regime="special.log_gamma_hazard_ratio", fv=lhr)
        cb = float(sp_.phi2(np.array([-lhr]))[0]) if -lhr < 700 else math.inf
        add(group, "corollary_D_bound", n, m, s=s, regime="phi2(-log_gamma_hazard_ratio)", fv=cb)
    t1 = time.time()
    for n, m, s in past_points():
        add("past measure", "D_past", n, m, s=s, regime="D_past", fv=dv.D_past(n, m, s),
            mv=dv.D_past(n, m, s, backend="mp", dps=dps))
        add("past measure", "log_rev_hazard_ratio", n, m, s=s, regime="special.log_gamma_reverse_hazard_ratio",
            fv=sp_.log_gamma_reverse_hazard_ratio(n, m, s))
    for n, k, l, s in kvl_points():
        add("k versus l", "D_kvl", n, k=k, l=l, s=s, regime="D_kvl", fv=dv.D_kvl(n, k, l, s),
            mv=dv.D_kvl(n, k, l, s, backend="mp", dps=dps))
    for n, m in htot_pairs():
        add("unconditional", "H_tot", n, m, regime="total_kl", fv=dv.total_kl(n, m),
            mv=dv.total_kl(n, m, backend="mp", dps=dps))
        add("unconditional", "D_at_zero", n, m, s=0.0, regime="D at s = 0", fv=dv.D(n, m, 0.0),
            mv=dv.D(n, m, 0.0, backend="mp", dps=dps))
    # the residual example: Exponential(1.5), (n, m, k) = (3, 1, 2), t = 0.7, so s = 2.1
    P = Exponential(1.5)
    add("residual example", "residual_kl", 3.0, 1.0, k=2.0, parent="exp:1.5", t="0.7", t_kind="double",
        regime="measures.residual_kl", fv=ms.residual_kl(P, 3, 1, 2, 0.7))
    add("residual example", "residual_kl", 3.0, 1.0, k=2.0, parent="exp:1.5", t="0.7", t_kind="decimal",
        regime="measures.residual_kl", mv=ms.residual_kl(P, 3, 1, 2, "0.7", backend="mp", dps=dps))
    add("residual example", "residual_kl_derivative", 3.0, 1.0, k=2.0, parent="exp:1.5", t="0.7",
        t_kind="double", regime="measures.residual_kl_derivative", fv=ms.residual_kl_derivative(P, 3, 1, 2, 0.7))
    add("residual example", "residual_kl_derivative", 3.0, 1.0, k=2.0, parent="exp:1.5", t="0.7",
        t_kind="decimal", regime="measures.residual_kl_derivative",
        mv=ms.residual_kl_derivative(P, 3, 1, 2, "0.7", backend="mp", dps=dps))
    for n in (2, 3, 5):
        with mp.workdps(dps):
            mv = paper.bound3_threshold(n)
        add("bound 3 threshold", "bound3_threshold", float(n), regime="paper.bound3_threshold",
            fv=float(mv), mv=mv)
    t2 = time.time()
    fields = ["id", "group", "quantity", "n", "m", "k", "l", "s", "parent", "t", "t_kind", "regime",
              "float_value", "mp_value", "mp_dps"]
    for r in rows:  # certify.jl splits lines on commas: no field may contain a comma or a quote
        for key, val in r.items():
            assert "," not in str(val) and '"' not in str(val), (key, val)
    with open(a.out, "w", newline="\n", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for i, r in enumerate(rows, 1):
            w.writerow(dict(id=i, **r))
    print(f"krecord_kl {getattr(kk, '__version__', '?')}, mpmath {mp.__version__}, numpy {np.__version__}")
    print(f"{len(rows)} rows -> {a.out}; D/D' points {len(d_points())}; "
          f"time D/D' {t1 - t0:.1f} s, rest {t2 - t1:.1f} s")


if __name__ == "__main__":
    main()
