"""Regenerate the calibration tables in results/calibration/.

    python scripts/calibrate.py [--out results/calibration] [--skip-timing]

Every accuracy figure in docs/numerics.md section 1 comes from the files written here:

calibration_grid.csv
    The double-precision functions against the mp backend (25 digits) on the calibration grid:
    orders n, m in {0.5, 1, 2, 3, 5, 10, 20} with n != m, and 16 values of s from 1e-6 to 1e8
    (the past measure for s <= 1e6). D_kvl uses five (k, l) pairs; the gamma hazards use the
    orders above. One row per (function, n, m, s) with the relative error.
calibration_by_s.csv
    The worst relative error per s and function (pivot of the grid).
near_diagonal_and_large_orders.csv
    D and D' (30-digit reference) for 16 near-diagonal and large-order pairs at 11 values of s.
extended_cases.csv
    The regimes added after the panel review: the past measure near the diagonal and for large
    orders near the bulk, D_kvl near l/k = 1, D' in the bulk of large near-diagonal orders and
    just below s_asym, and the unconditional value near the diagonal (40-digit reference).
timing_float.csv, timing_mp.csv
    Time per value of the double-precision D and D' (vectorised over 10^4 values of s, spaced
    logarithmically in [1e-4, 1e8]) and of the mp backend at 30 digits.

The run takes about 40 seconds on one core (33 s of computation in the latest run), most of it
in the mp references; --skip-timing omits the timing tables.
"""
from __future__ import annotations

import argparse
import os
import sys
import time
import warnings

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from krecord_kl import divergence as dv  # noqa: E402

ORDERS = [0.5, 1, 2, 3, 5, 10, 20]
SVALS = [1e-6, 1e-3, 0.1, 0.5, 1, 1.9, 2.1, 5, 20, 100, 500, 2000, 1e4, 1e5, 1e6, 1e8]
KVL_PAIRS = [(1, 2), (2, 5), (3, 1), (1, 1.01), (4, 2)]
NEAR_LARGE = [(2, 2.01), (2.0001, 2), (5, 4.999), (1, 1.001), (0.5, 0.6), (10, 10.2), (3, 2.9), (2, 1.8),
              (100, 1), (1, 100), (80, 79), (200, 150), (1, 200), (150, 200), (0.5, 200), (150, 149.7)]
S_NEAR_LARGE = [1e-4, 0.5, 1.01, 1.2, 1.5, 5, 30, 100, 1e3, 1e5, 1e8]


def _rel(a, ref):
    a, ref = float(a), float(ref)
    return abs(a - ref) / abs(ref) if ref != 0 else abs(a)


def calibration_grid():
    rows = []
    for n in ORDERS:
        for m in ORDERS:
            if n == m:
                continue
            F = {"D": dv.D(n, m, np.array(SVALS)), "D_prime": dv.D_prime(n, m, np.array(SVALS))}
            sp = [x for x in SVALS if x <= 1e6]
            F2 = {"D_past": dv.D_past(n, m, np.array(sp)), "D_past_prime": dv.D_past_prime(n, m, np.array(sp))}
            for i, s in enumerate(SVALS):
                for nm, fm in [("D", dv.D), ("D_prime", dv.D_prime)]:
                    rows.append((nm, n, m, s, _rel(F[nm][i], fm(n, m, s, backend="mp", dps=25))))
            for i, s in enumerate(sp):
                for nm, fm in [("D_past", dv.D_past), ("D_past_prime", dv.D_past_prime)]:
                    rf = float(fm(n, m, s, backend="mp", dps=25))
                    if abs(rf) > 1e-290:      # exponentially small Dbar': relative error not meaningful
                        rows.append((nm, n, m, s, _rel(F2[nm][i], rf)))
    for n in ORDERS:
        for (k, l) in KVL_PAIRS:
            v = dv.D_kvl(n, k, l, np.array(SVALS))
            for s, a in zip(SVALS, v):
                rows.append(("D_kvl", n, f"k={k},l={l}", s, _rel(a, dv.D_kvl(n, k, l, s, backend="mp", dps=25))))
    for a in ORDERS:
        h = dv.gamma_hazard(a, np.array(SVALS))
        rr = dv.gamma_reverse_hazard(a, np.array(SVALS))
        for s, x, y in zip(SVALS, h, rr):
            rows.append(("gamma_hazard", a, "", s, _rel(x, dv.gamma_hazard(a, s, backend="mp"))))
            rm = float(dv.gamma_reverse_hazard(a, s, backend="mp"))
            if rm > 1e-290:
                rows.append(("gamma_reverse_hazard", a, "", s, _rel(y, rm)))
    return pd.DataFrame(rows, columns=["function", "n", "m", "s", "rel_error"])


def near_diagonal_and_large_orders():
    rows = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for (n, m) in NEAR_LARGE:
            Df = dv.D(n, m, np.array(S_NEAR_LARGE))
            Pf = dv.D_prime(n, m, np.array(S_NEAR_LARGE))
            for s, a, b in zip(S_NEAR_LARGE, Df, Pf):
                ra = float(dv.D(n, m, s, backend="mp", dps=30))
                rb = float(dv.D_prime(n, m, s, backend="mp", dps=30))
                rows.append((n, m, s, _rel(a, ra), _rel(b, rb) if abs(rb) > 1e-300 else np.nan, rb))
    return pd.DataFrame(rows, columns=["n", "m", "s", "D_rel", "Dprime_rel", "Dprime_ref"])


def extended_cases():
    """Regimes added after the panel review (docs/reviews.md); 40-digit references."""
    rows = []

    def add(group, fn, args, s, ref):
        ref = float(ref)
        if abs(ref) > 1e-290:
            rows.append((group, fn, str(args), s, _rel(getattr(dv, fn)(*args, s), ref)))

    past_near = [(2.0001, 2), (5, 4.999), (0.5, 0.5001), (3, 3.00001), (5, 5.0001), (1, 1.001), (0.25, 0.05),
                 (60, 59), (80, 79), (1000, 999), (20, 19.99)]
    for (n, m) in past_near:
        for s in [1e-300, 1e-8, 1e-4, 0.5, 1.0, 2.0, 5.0, 20.0, 100.0, 1e4, 1e6]:
            add("past, near diagonal", "D_past", (n, m), s, dv.D_past(n, m, s, backend="mp", dps=40))
            add("past, near diagonal", "D_past_prime", (n, m), s, dv.D_past_prime(n, m, s, backend="mp", dps=40))
    for (n, m, s) in [(1000, 1, 900), (500, 400, 450), (200, 150, 180), (300, 1, 250), (500, 1, 400),
                      (1000, 999, 950), (800, 1, 760)]:
        add("past, large orders near the bulk", "D_past", (n, m), s, dv.D_past(n, m, s, backend="mp", dps=30))
        add("past, large orders near the bulk", "D_past_prime", (n, m), s,
            dv.D_past_prime(n, m, s, backend="mp", dps=30))
    for (n, k, l) in [(0.5, 1, 1 + 1e-7), (150, 1, 1 + 1e-7), (1.023, 0.929, 0.929011), (0.327, 8.546, 8.544130),
                      (3, 1000, 1001), (3, 10000, 10001), (0.5, 1, 1.001), (20, 1, 0.8), (5, 1, 1.2)]:
        for s in [1e-8, 0.0326, 0.5, 1.44, 2.0, 30.0, 1e3, 1e8]:
            add("k versus l, l/k near 1", "D_kvl", (n, k, l), s, dv.D_kvl(n, k, l, s, backend="mp", dps=40))
    # panel review round 2: orders below 1 at small s (A'-R2-S2, B'-R2-S2) and the past measure at
    # extreme order ratios, where it exceeds LARGE_D (A'-R2-N1)
    for (n, k, l) in [(0.5, 5, 4), (0.5, 1, 1.01), (0.3, 10, 11), (0.9, 5, 4), (0.05, 1, 1.01), (0.05, 5, 4)]:
        for s in [1e-300, 1e-100, 1e-20, 1e-12, 1e-10, 1e-9]:
            add("k versus l, orders below 1 at small s", "D_kvl", (n, k, l), s,
                dv.D_kvl(n, k, l, s, backend="mp", dps=40))
    for (n, m, s) in [(1, 1000, 1e-300), (2, 1500, 1e-150), (5, 4000, 1e-60), (10, 7200, 1e-30),
                      (50, 40000, 1e-8)]:
        add("past, extreme order ratios", "D_past", (n, m), s, dv.D_past(n, m, s, backend="mp", dps=30))
        add("past, extreme order ratios", "D_past_prime", (n, m), s,
            dv.D_past_prime(n, m, s, backend="mp", dps=30))
    # panel review round 2, C'-R2-N1: an order at most 1 with a partner above 60, at small s
    for (n, m) in [(0.05, 65), (0.5, 100), (1.0, 100), (0.4193, 443.25), (0.9, 300), (100, 0.5), (1000, 1.0)]:
        for s in [1e-300, 1e-20, 1e-12, 1e-8, 4e-8, 1e-6, 1e-2]:
            add("D and D', order <= 1 with a partner above 60, small s", "D", (n, m), s,
                dv.D(n, m, s, backend="mp", dps=30))
            add("D and D', order <= 1 with a partner above 60, small s", "D_prime", (n, m), s,
                dv.D_prime(n, m, s, backend="mp", dps=30))
    for (n, m, svals) in [(1000, 999, [900, 990, 1000, 1050]), (2000, 1999, [1800, 2000]), (500, 499, [450, 500]),
                          (240, 239, [230, 240]), (300, 299, [290, 300]), (100, 99.5, [95, 100]),
                          (60, 59.75, [57, 60]), (1000, 500, [700, 1000])]:
        for s in svals:
            add("D', bulk of large orders", "D_prime", (n, m), s, dv.D_prime(n, m, s, backend="mp", dps=30))
    for (n, m) in [(59.5, 60), (60, 59.75), (45, 46), (50, 49), (30, 29.9), (3, 1), (0.5, 1), (20, 0.5)]:
        sa = dv.asymptotic_threshold(n, m)
        for f in [0.3, 0.4, 0.45, 0.5, 0.55, 0.7, 0.9, 0.999]:
            s = f * sa
            add("D', just below s_asym", "D_prime", (n, m), s, dv.D_prime(n, m, s, backend="mp", dps=30))
    for (n, m) in [(5, 4.999), (20, 19.99), (1, 1.001), (150, 149.7), (100, 99.9), (1000, 999), (1000, 1000.01)]:
        ref = float(dv.total_kl(n, m, backend="mp", dps=40))
        rows.append(("unconditional value", "total_kl", str((n, m)), 0.0, _rel(dv.total_kl(n, m), ref)))
        rows.append(("unconditional value", "D", str((n, m)), 0.0, _rel(dv.D(n, m, 0.0), ref)))
    return pd.DataFrame(rows, columns=["group", "function", "args", "s", "rel_error"])


def timings():
    ss = np.logspace(-4, 8, 10000)
    perf = []
    for (n, m) in [(3, 1), (2, 5), (10, 3), (2, 2.01)]:
        t0 = time.perf_counter()
        dv.D(n, m, ss)
        t1 = time.perf_counter()
        dv.D_prime(n, m, ss)
        t2 = time.perf_counter()
        perf.append((f"({n}, {m})", round((t1 - t0) / 1e4 * 1e6, 1), round((t2 - t1) / 1e4 * 1e6, 1)))
    mpt = []
    for s in [0.5, 5, 100, 1e4, 1e8]:
        t0 = time.perf_counter()
        dv.D(3, 1, s, backend="mp", dps=30)
        t1 = time.perf_counter()
        dv.D_prime(3, 1, s, backend="mp", dps=30)
        t2 = time.perf_counter()
        mpt.append((s, round((t1 - t0) * 1e3, 1), round((t2 - t1) * 1e3, 1)))
    return (pd.DataFrame(perf, columns=["pair", "D_us_per_value", "Dprime_us_per_value"]),
            pd.DataFrame(mpt, columns=["s", "mp_D_ms", "mp_Dprime_ms"]))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "calibration"))
    ap.add_argument("--skip-timing", action="store_true", help="do not rewrite the timing files")
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)

    def save(df, name, **kw):
        path = os.path.join(args.out, name)
        df.to_csv(path, lineterminator="\n", **kw)
        print(f"{path}: {len(df)} rows")

    t0 = time.time()
    cal = calibration_grid()
    save(cal, "calibration_grid.csv", index=False)
    save(cal.pivot_table(index="s", columns="function", values="rel_error", aggfunc="max"), "calibration_by_s.csv")
    print(cal.groupby("function")["rel_error"].agg(["max", "count"]).to_string())
    ext = near_diagonal_and_large_orders()
    save(ext, "near_diagonal_and_large_orders.csv", index=False)
    xc = extended_cases()
    save(xc, "extended_cases.csv", index=False)
    print(xc.groupby(["group", "function"])["rel_error"].max().to_string())
    if not args.skip_timing:
        tf, tm = timings()
        save(tf, "timing_float.csv", index=False)
        save(tm, "timing_mp.csv", index=False)
        print(tf.to_string(index=False))
        print(tm.to_string(index=False))
    print(f"done in {time.time() - t0:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
