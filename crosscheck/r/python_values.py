"""Library values for the R/MPFR cross-check.

Reads crosscheck/r/points.csv (written by points.R) and evaluates every point with the
krecord_kl library, once with the double-precision backend and once with the mp backend at
DPS = 40 significant digits.  Writes crosscheck/r/python_values.csv.

Run from the repository root:  python crosscheck/r/python_values.py

Inputs: n, m, k, l, s and parent parameters are read as binary doubles (the library's
convention, docs/numerics.md section 7); t is passed to the mp backend as a decimal string
(exact decimal) and to the float backend as float(t).
"""
from __future__ import annotations

import csv
import math
import os
import sys
import time
import warnings

sys.path.insert(0, os.path.join(os.getcwd(), "src"))

import mpmath as mp  # noqa: E402

import krecord_kl as kk  # noqa: E402
from krecord_kl import divergence as dv  # noqa: E402
from krecord_kl import measures as ms  # noqa: E402
from krecord_kl import paper  # noqa: E402
from krecord_kl import special as sp  # noqa: E402
from krecord_kl.characterization import condition_number  # noqa: E402
from krecord_kl.cli import parse_parent  # noqa: E402
from krecord_kl.records import KRecord  # noqa: E402

DPS = 40
IN = "crosscheck/r/points.csv"
OUT = "crosscheck/r/python_values.csv"


def fnum(x):
    return float(x) if x not in ("", None) else None


def t_mp(t):
    if t.startswith("sqrt("):
        with mp.workdps(DPS + 30):
            return mp.sqrt(mp.mpf(t[5:-1]))
    return t                                  # decimal string: exact in the mp backend


# The library is called from mpmath's default context (15 digits), as a user would call it:
# its mp functions work at max(dps, context precision) and return dps digits. Arithmetic done
# here on top of its results runs in an explicit context of HI digits.
HI = DPS + 10


def t_float(t):
    if t.startswith("sqrt("):
        return math.sqrt(float(t[5:-1]))
    return float(t)


def evaluate(p, backend):
    """Value of point p (a dict from points.csv) with the given backend; None if not available."""
    q = p["quantity"]
    n, m, k, l, s = (fnum(p[c]) for c in ("n", "m", "k", "l", "s"))
    mpb = backend == "mp"
    kw = {"backend": backend, "dps": DPS}
    P = parse_parent(p["parent"]) if p["parent"] else None
    t = (t_mp(p["t"]) if mpb else t_float(p["t"])) if p["t"] else None

    # gamma scale
    if q == "D":
        return dv.D(n, m, s, **kw)
    if q == "Dprime":
        return dv.D_prime(n, m, s, **kw)
    if q == "Dpast":
        return dv.D_past(n, m, s, **kw)
    if q == "Dpast_prime":
        return dv.D_past_prime(n, m, s, **kw)
    if q == "Dpast0":
        return dv.past_kl_limit_at_zero(n, m, **kw)
    if q == "Dkvl":
        return dv.D_kvl(n, k, l, s, **kw)
    if q == "Htot":
        return dv.total_kl(n, m, **kw)
    if q == "hazard":
        return dv.gamma_hazard(n, s, **kw)
    if q == "rhazard":
        return dv.gamma_reverse_hazard(n, s, **kw)
    if q == "kappa":
        h = dv.D(n, m, s, **kw)
        if mpb:
            Dp = dv.D_prime(n, m, s, **kw)
            with mp.workdps(HI):
                return h / (k * abs(Dp))
        return condition_number(n, m, k, s, h)
    if q == "s2D":
        Dv = dv.D(n, m, s, **kw)
        if mpb:
            with mp.workdps(HI):
                return mp.mpf(s) ** 2 * Dv
        return s * s * Dv
    if q == "twoterm":
        if not mpb:
            return None
        c = dv.asymptotic_coeffs(n, m)
        D = dv.D(n, m, s, **kw)
        with mp.workdps(DPS + 10):
            S = mp.mpf(s)
            return abs(D - (c[2] / S ** 2 + c[3] / S ** 3)) / D
    if q in ("exp_psi", "thr51", "thr52"):
        if not mpb:
            return None
        with mp.workdps(DPS):                  # these helpers have no dps argument
            if q == "exp_psi":
                return paper.bound3_threshold(n)
            th = paper.example_thresholds(n=n, k=k, a=float(P.rate) if q == "thr51" else 1)
            return th["example_5_1_fails_above" if q == "thr51" else "example_5_2_fails_below"]
    if q == "bound3_margin":           # ln(f_n/f_m) at s = factor * e^psi(n), minus H_tot
        if not mpb:
            return None
        with mp.workdps(DPS + 10):
            S = mp.mpf(p["extra"]) * paper.bound3_threshold(n)
            return mp.loggamma(m) - mp.loggamma(n) + (n - m) * mp.log(S) - dv.total_kl(n, m, **kw)

    # t scale
    if q == "s_of_t":
        return ms.gamma_scale_point(P, k, t, **kw)
    if q == "residual_kl":
        return ms.residual_kl(P, n, m, k, t, **kw)
    if q == "past_kl":
        return ms.past_kl(P, n, m, k, t, **kw)
    if q == "k_vs_l_kl":
        return ms.k_vs_l_kl(P, n, k, l, t, **kw)
    if q == "dHdt":
        return ms.residual_kl_derivative(P, n, m, k, t, **kw)
    if q in ("record_hazard", "record_rhazard"):
        if not mpb:
            R = KRecord(P, int(n), k=int(k))
            return float(R.hazard(t) if q == "record_hazard" else R.reverse_hazard(t))
        with mp.workdps(DPS + 10):
            tt = mp.mpf(t)
            S = ms.gamma_scale_point(P, k, t, backend="mp", dps=DPS + 10)
            lamF = P.mp_pdf(tt) / P.mp_sf(tt)
            g = dv.gamma_hazard if q == "record_hazard" else dv.gamma_reverse_hazard
            return k * lamF * g(n, S, backend="mp", dps=DPS + 10)
    if q in ("loghr_t", "logrhr_t"):
        if not mpb:
            r = ms.hazard_ratio(P, n, m, k, t) if q == "loghr_t" else ms.reverse_hazard_ratio(P, n, m, k, t)
            return math.log(r)
        r = (ms.hazard_ratio if q == "loghr_t" else ms.reverse_hazard_ratio)(P, n, m, k, t, **kw)
        with mp.workdps(HI):
            return mp.log(r)
    if q == "bound3_t":
        if not mpb:
            return None
        return paper.bound3_claim(P, n, m, k, t, dps=DPS).claimed
    if q == "eq46":
        return paper.eq_4_6(P, n, m, k, t, dps=DPS).claimed if mpb else None
    if q.startswith("eq42:") or q.startswith("eq44:"):
        if not mpb:
            return None
        f = paper.eq_4_2 if q.startswith("eq42:") else paper.eq_4_4
        return f(P, n, m, k, t, q.split(":")[1], dps=DPS).claimed
    if q.startswith("thm22:"):
        if not mpb:
            return None
        what = q.split(":")[1]
        if what == "c":
            return paper.c_true(P, n, m, k, t, dps=DPS)
        if what == "c_printed":
            return paper.c_printed(P, n, m, k, t, dps=DPS)
        if what == "c_ratio":
            a, b = paper.c_printed(P, n, m, k, t, dps=DPS), paper.c_true(P, n, m, k, t, dps=DPS)
            with mp.workdps(HI):
                return a / b
        chk = paper.theorem_2_2_proof_checks(P, n, m, k, t, dps=DPS)
        return {"first": chk["first_derivative"].claimed, "eq25_printed": chk["eq_2_5_printed"].claimed,
                "eq25_restored": chk["eq_2_5_restored"].claimed, "d2H": chk["eq_2_5_restored"].true,
                "f_printed": chk["f_ty_printed"].claimed, "f_corrected": chk["f_ty_corrected"].claimed,
                "dlam_m": chk["f_ty_printed"].true}[what]
    raise ValueError(f"unknown quantity {q}")


def fmt(v, backend):
    if v is None:
        return ""
    if isinstance(v, (list, tuple)):
        v = v[0]
    if backend == "mp":
        with mp.workdps(DPS + 10):             # never round the value to the default 15 digits
            v = mp.mpf(v)
            if mp.isinf(v) or mp.isnan(v):
                return str(v)
            return mp.nstr(v, DPS + 5, strip_zeros=False, min_fixed=1, max_fixed=0)
    return repr(float(v))


def main():
    with open(IN, newline="") as f:
        pts = list(csv.DictReader(f))
    out = []
    done = {}                                  # identical specifications are evaluated once
    for i, p in enumerate(pts):
        key = tuple(p[c] for c in ("quantity", "n", "m", "k", "l", "s", "parent", "t", "extra"))
        if key in done:
            out.append(dict(done[key], id=p["id"]))
            continue
        rec = {"id": p["id"]}
        done[key] = rec
        for backend in ("float", "mp"):
            t0 = time.perf_counter()
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    with mp.workdps(15):
                        v = evaluate(p, backend)
                rec[f"py_{backend}"] = fmt(v, backend)
                rec[f"py_{backend}_status"] = "ok" if v is not None else "n/a"
            except Exception as e:  # recorded, not raised: compare.R reports it
                rec[f"py_{backend}"] = ""
                rec[f"py_{backend}_status"] = f"error: {type(e).__name__}: {e}"[:200]
            rec[f"py_{backend}_ms"] = f"{1000 * (time.perf_counter() - t0):.1f}"
        out.append(rec)
        if (i + 1) % 50 == 0:
            print(f"{i + 1}/{len(pts)}", flush=True)
    cols = ["id", "py_float", "py_float_status", "py_float_ms", "py_mp", "py_mp_status", "py_mp_ms"]
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    import platform

    import numpy
    import scipy
    meta = {"krecord_kl": getattr(kk, "__version__", "?"), "python": platform.python_version(),
            "mpmath": mp.__version__, "numpy": numpy.__version__, "scipy": scipy.__version__,
            "mp_dps": str(DPS), "points": str(len(out)),
            "unique_specifications": str(len(done)),
            "mp_seconds_total": f"{sum(float(r['py_mp_ms']) for r in done.values()) / 1000:.1f}",
            "float_seconds_total": f"{sum(float(r['py_float_ms']) for r in done.values()) / 1000:.1f}"}
    with open("crosscheck/r/python_values_meta.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["key", "value"])
        w.writerows(meta.items())
    print(f"wrote {OUT}: {len(out)} points; " + ", ".join(f"{k} {v}" for k, v in meta.items()))


if __name__ == "__main__":
    main()
