"""Recompute the development measurements quoted in the documentation.

    python scripts/dev_measurements.py [--out results/dev_measurements.csv]

The calibration tables (scripts/calibrate.py) record the accuracy of the library as it is.
The figures recomputed here are the ones that justify its design: the switch points,
quadrature sizes and the failures of the simpler methods that were rejected. Each row
names the document and section that quote the figure. The rejected methods are re-created
here from the library's own building blocks (for example the closed form used beyond its
regime), so every figure can be regenerated.

Figures that describe development history and were not rerun (a timing run stopped at
600 s, the first version of the large-order quadrature, a symbolic expansion stopped after
20 minutes) are labelled as such in the documents.
"""
from __future__ import annotations

import argparse
import math
import os
import sys
import time
import warnings

import mpmath as mp
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from krecord_kl import divergence as dv, special as sp, paper, characterization as ch  # noqa: E402
from krecord_kl.parents import Weibull  # noqa: E402

GRID = [0.5, 1, 2, 3, 5, 10, 20]
GRID_PAIRS = [(n, m) for n in GRID for m in GRID if n != m]
#: pairs for the Gauss-Laguerre size comparison: the grid's extreme pairs, the largest orders
#: of the Gauss-Laguerre regime and non-integer orders
GL_PAIRS = [(3, 1), (1, 3), (2, 5), (5, 2), (0.5, 20), (20, 0.5), (10, 3), (3, 10), (50, 1), (1, 50),
            (60, 59), (59, 60), (2.5, 7.3), (7.3, 2.5), (0.7, 1.9), (1.9, 0.7), (33.3, 12.1), (12.1, 33.3)]


def _rel(a, ref):
    a, ref = float(a), float(ref)
    return abs(a - ref) / abs(ref)


def _gl_D(n, m, s, N):
    """Centred Gauss-Laguerre D at one s with an N-point rule (as divergence._gl_moments)."""
    x, lw = sp.gauss_laguerre(N)
    L = np.log1p(x / s)
    lwt = lw + (n - 1.0) * L
    W = np.exp(lwt - lwt.max())
    W = W / W.sum()
    mu = (W * L).sum()
    Y = -(n - m) * (L - mu)
    return math.log1p((W * sp.phi2(Y)).sum())


def rows():
    out = []

    def add(doc, quantity, value, note=""):
        out.append((doc, quantity, float(value), note))

    ref = {}

    def mpD(n, m, s):
        key = (n, m, s)
        if key not in ref:
            ref[key] = float(dv.D(n, m, s, backend="mp", dps=30))
        return ref[key]

    # numerics.md 3.1 and decisions.md: why S_SMALL = 1 (worst over the 42 grid pairs)
    for s in [0.25, 1.0, 2.0]:
        gl = max(_rel(_gl_D(n, m, s, 80), mpD(n, m, s)) for n, m in GRID_PAIRS)
        cf = max(_rel(dv._D_small(n, m, s), mpD(n, m, s)) for n, m in GRID_PAIRS)
        add("numerics.md 3.1; decisions.md", f"Gauss-Laguerre N=80 at s={s:g}, worst over 42 grid pairs", gl)
        add("numerics.md 3.1; decisions.md", f"closed form at s={s:g}, worst over 42 grid pairs", cf)

    # numerics.md 3.2 item 3, methodology.md: the Gauss-Laguerre size, on s in [2, s_asym]
    for N in (80, 160, 300):
        kept = sp.gauss_laguerre(N)[0].size
        if kept == 0:
            add("numerics.md 3.2; methodology.md", f"Gauss-Laguerre N={N}: usable nodes", 0,
                "numpy's weights all underflow; the rule cannot be used")
            continue
        worst = 0.0
        for n, m in GL_PAIRS:
            sa = dv.asymptotic_threshold(n, m)
            for s in np.geomspace(2.0, 0.99 * sa, 8):
                worst = max(worst, _rel(_gl_D(n, m, float(s), N), mpD(n, m, float(s))))
        add("numerics.md 3.2; methodology.md", f"Gauss-Laguerre N={N} on [2, s_asym], worst over 18 pairs", worst,
            f"{kept} of {N} nodes have representable weights")

    # numerics.md 3.4, decisions.md, methodology.md: the closed form near the diagonal
    add("numerics.md 3.4; decisions.md; methodology.md", "closed form at (2.0001, 2), s=0.5 (d=1e-4)",
        _rel(dv._D_small(2.0001, 2.0, 0.5), mpD(2.0001, 2.0, 0.5)))

    # numerics.md 3.5: the closed form and the near-diagonal rule for large orders at small s
    add("numerics.md 3.5", "closed form at (150, 149.7), s=0.5",
        _rel(dv._D_small(150.0, 149.7, 0.5), mpD(150.0, 149.7, 0.5)))
    add("numerics.md 3.5", "near-diagonal Gauss-Legendre at (2000, 2000.05), s=0.5",
        _rel(dv._centred_x_gl(2000.0, 2000.05, np.array([0.5]))[0][0], mpD(2000.0, 2000.05, 0.5)))

    # numerics.md 3.5: large orders up to 1000 (the sweep of code review round 2, S5)
    big = [(230, 1), (250, 1), (300, 1), (500, 2), (1000, 1), (210, 1), (200, 20), (220, 100), (250, 200),
           (240, 239), (1, 200), (1, 1000), (100, 1), (80, 79), (200, 150)]
    wD = wP = 0.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for n, m in big:
            sa = dv.asymptotic_threshold(n, m)
            for s in [1e-6, 0.5, 1.0, 1.01, 2.5, 10, 30, 100, 300, 1.01 * sa]:
                wD = max(wD, _rel(dv.D(n, m, s), mpD(n, m, s)))
                rp = float(dv.D_prime(n, m, s, backend="mp", dps=30))
                if abs(rp) > 1e-290:
                    wP = max(wP, _rel(dv.D_prime(n, m, s), rp))
    add("numerics.md 3.5", "D, 15 large-order pairs, s from 1e-6 to 1.01 s_asym", wD)
    add("numerics.md 3.5", "D', 15 large-order pairs, s from 1e-6 to 1.01 s_asym", wP)

    # numerics.md 5, decisions.md, methodology.md: the direct form of Dbar' at small s
    n, m, s = 20.0, 10.0, 1e-6
    rn, rm = float(dv.gamma_reverse_hazard(n, s)), float(dv.gamma_reverse_hazard(m, s))
    direct = rm - rn + (n - m) * rn * (math.log(s) - sp.cond_log_mean_lower(n, s))
    add("numerics.md 5; decisions.md; methodology.md", "direct form of Dbar' at (20, 10), s=1e-6",
        _rel(direct, dv.D_past_prime(n, m, s, backend="mp", dps=40)))

    # numerics.md 3.3, decisions.md: cost of the exact series coefficients for a new pair
    dv._asym_coeffs_cached.cache_clear()
    t0 = time.perf_counter()
    dv.asymptotic_coeffs(7.25, 2.5)
    add("numerics.md 3.3; decisions.md", "time for the 12 exact series coefficients of a new pair (s)",
        time.perf_counter() - t0)

    # numerics.md 7: a float input versus the decimal it stands for
    with mp.workdps(40):
        add("numerics.md 7", "float 0.7 minus 7/10", mp.mpf(0.7) - mp.mpf(7) / 10)

    # numerics.md 1, known limits: orders far below the calibrated range (panel review C'-F13,
    # B'-N2); the closed form at s <= 1 cancels as about 1/n
    for (n, m, s) in [(0.000303, 0.641538, 0.005823), (0.001762, 1.55577, 0.698019), (0.02, 0.5, 1.5),
                      (0.01, 1.0, 0.5), (0.05, 1.0, 0.5), (0.1, 1.0, 0.5)]:
        add("numerics.md 1 (known limits)", f"D at (n, m, s) = ({n:g}, {m:g}, {s:g})",
            _rel(dv.D(n, m, s), mpD(n, m, s)), "orders below the calibrated range")
        add("numerics.md 1 (known limits)", f"D' at (n, m, s) = ({n:g}, {m:g}, {s:g})",
            _rel(dv.D_prime(n, m, s), dv.D_prime(n, m, s, backend="mp", dps=30)),
            "orders below the calibrated range")

    # decisions.md D34-D41: the forms replaced after the panel review, re-created from the
    # library's building blocks, against the mp backend
    import scipy.special as sc
    from krecord_kl import bounds as bd

    for (n, m, s) in [(3, 3.00001, 2.0), (2.0001, 2.0, 1e-4), (5, 5.0001, 3.0), (1000, 999, 1e-300)]:
        ref_p = float(dv.D_past(n, m, s, backend="mp", dps=40))
        add("decisions.md D34", f"closed form of Dbar at (n, m, s) = ({n:g}, {m:g}, {s:g})",
            _rel(dv._past_closed(n, m, s)[0], ref_p), "replaced by the centred form")
    for (n, m, s) in [(3, 3.00001, 2.0), (2.0001, 2.0, 0.5)]:
        x = s
        EW = lambda a: math.exp(sp.log_lower_gamma(a + 1.0, x) - sp.log_lower_gamma(a, x)) / x
        ElnW = lambda a: sp.cond_log_mean_lower(a, x) - math.log(x)
        cov = -(EW(m) - EW(n)) - (n - m) * EW(n) * (ElnW(n + 1.0) - ElnW(n))
        add("decisions.md D35", f"uncentred covariance form of Dbar' at ({n:g}, {m:g}, {s:g})",
            _rel(cov, dv.D_past_prime(n, m, s, backend="mp", dps=40)), "replaced by the centred covariance form")
    for (n, m, s) in [(1000, 999, 990.0), (2000, 1999, 2000.0), (240, 239, 240.0)]:
        add("decisions.md D36", f"closed-form D' at ({n:g}, {m:g}, {s:g}) (the former bulk rule)",
            _rel(dv._D_prime_small(n, m, s), dv.D_prime(n, m, s, backend="mp", dps=30)),
            "replaced by the form with the smaller error estimate")
    for (n, m) in [(59.5, 60), (60, 59.75), (45, 46)]:
        sa = dv.asymptotic_threshold(n, m)
        for f in (0.6, 0.999):
            s = f * sa
            Dv, mu, lnZ = dv._gl_moments(n, m, np.array([s]))
            cen = dv._prime_best(n, m, s, float(Dv[0]), float(mu[0]), float(lnZ[0]))
            add("decisions.md D37", f"centred D' at ({n:g}, {m:g}), s = {f:g} s_asym",
                _rel(cen, dv.D_prime(n, m, s, backend="mp", dps=30)), "replaced by the series from about 0.5 s_asym")
    for (n, k, l, s) in [(1.023, 0.929, 0.929011, 1.44), (0.5, 1, 1 + 1e-7, 1.0), (3, 1000, 1001, 30.0)]:
        r = l / k
        closed = (sp.log_upper_gamma(n, r * s) - sp.log_upper_gamma(n, s) - n * math.log(r)
                  + (r - 1.0) * (n + s * math.exp(-sp.log_scaled_upper_gamma(n, s))))
        add("decisions.md D38", f"closed form of D_kvl at (n, k, l, s) = ({n:g}, {k:g}, {l:.9g}, {s:g})",
            _rel(closed, dv.D_kvl(n, k, l, s, backend="mp", dps=40)), "replaced by the centred form")
    for (n, m) in [(1000, 1000.01), (5, 4.999), (20, 19.99)]:
        plain = float(sc.gammaln(m) - sc.gammaln(n) + (n - m) * sc.digamma(n))
        add("decisions.md D39", f"double-precision H_tot formula at ({n:g}, {m:g})",
            _rel(plain, dv.total_kl(n, m, backend="mp", dps=40)), "replaced by the mp value")
    for s in (1e6, 1e7, 1e8):
        plain = (3 - 1) * math.log(s) + sp.log_upper_gamma(1, s) - sp.log_upper_gamma(3, s)
        with mp.workdps(50):
            sm = mp.mpf(s)
            ref = 2 * mp.log(sm) + mp.log(mp.gammainc(1, sm)) - mp.log(mp.gammainc(3, sm))
        add("decisions.md D41", f"plain ln(h_3/h_1) at s = {s:g}", _rel(plain, ref), "replaced by the scaled form")
        add("decisions.md D41", f"scaled ln(h_3/h_1) at s = {s:g}", _rel(bd._log_hazard_ratio(3, 1, s), ref))
    t0 = time.perf_counter()
    for s in (0.5, 2.0, 20.0):
        dv.D_past(2.0001, 2, s)
    add("decisions.md D34", "time per centred Dbar value, (2.0001, 2) (ms)", (time.perf_counter() - t0) / 3 * 1e3)
    t0 = time.perf_counter()
    for s in (0.5, 2.0, 20.0):
        dv.D_kvl(3, 1, 1.01, s)
    add("decisions.md D38", "time per centred D_kvl value, (3, 1, 1.01) (ms)", (time.perf_counter() - t0) / 3 * 1e3)

    # numerics.md 1: the one excluded point, where D' is subnormal
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = float(dv.D_prime(61, 60, 1e-4))
        b = float(dv.D_prime(61, 60, 1e-4, backend="mp", dps=30))
    add("numerics.md 1", "D' at (61, 60, 1e-4): reference value", b, "subnormal")
    add("numerics.md 1", "D' at (61, 60, 1e-4): relative error", _rel(a, b), "subnormal arithmetic")
    add("numerics.md 1", "D' at (61, 60, 1e-4): absolute error", abs(a - b), "subnormal arithmetic")

    # corrections.md (2.5) and theory.md: the printed (2.5) and the condition number
    chk = paper.theorem_2_2_proof_checks(Weibull(2), 3, 1, 2, "0.7")
    add("corrections.md (2.5)", "printed (2.5) at t = 0.7, Weibull(2) parent, (n, m, k) = (3, 1, 2) (check C5)",
        chk["eq_2_5_printed"].claimed)
    add("corrections.md (2.5)", "restored (2.5) at t = 0.7 (equals the numerical second derivative)",
        chk["eq_2_5_restored"].claimed)
    h = float(dv.D(3, 2, 1e-7))
    add("theory.md 5", "condition number kappa for (n, m, k) = (3, 2, 1) at s = 1e-7",
        ch.condition_number(3, 2, 1, 1e-7, h))
    return pd.DataFrame(out, columns=["document", "quantity", "value", "note"])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "dev_measurements.csv"))
    args = ap.parse_args(argv)
    t0 = time.time()
    df = rows()
    df.to_csv(args.out, index=False, lineterminator="\n", float_format="%.10g")
    with pd.option_context("display.max_colwidth", 90, "display.width", 200):
        print(df[["quantity", "value"]].to_string(index=False))
    print(f"{args.out}: {len(df)} rows in {time.time() - t0:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
