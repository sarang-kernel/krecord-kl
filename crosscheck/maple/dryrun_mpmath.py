"""Dry run of the Maple algorithm (krecord_kl.mpl, run_maple.mpl) in Python with mpmath.

    python crosscheck/maple/dryrun_mpmath.py [--per-quantity N] [--out crosscheck/maple/dryrun.csv]

No licensed Maple was available when the Maple check was written. This script repeats its formulas,
branches, guard digits and two-precision control line for line, with mpmath's tanh-sinh quadrature
(mp.quad) standing in for Maple's evalf(Int(...)) and mpmath's gammainc, loggamma and digamma for
GAMMA, lnGAMMA and Psi, and compares the results with the R/MPFR values of crosscheck/r. It tests the
mathematics and the numerical plan of the Maple files, not their Maple syntax. Points are taken from
crosscheck/r/points.csv: for each quantity the Maple check covers, up to N (default 6) spread over the
list, plus every point with s below 1e-100 or above 1e6 or an order of 1000 or more, and every point of
the regimes "extended", "large orders" and "near-diagonal" of the R check (where the integrands are hardest).
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import time
from fractions import Fraction

import mpmath as mp

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TARGET = 40
COVERED = {"D", "Dprime", "Dpast", "Dpast_prime", "Dpast0", "Dkvl", "Htot", "hazard", "rhazard", "kappa", "s2D",
           "exp_psi", "bound3_margin", "thr51", "thr52", "s_of_t", "residual_kl", "past_kl", "k_vs_l_kl", "dHdt",
           "record_hazard", "record_rhazard", "loghr_t", "logrhr_t", "bound3_t"}


def _breaks_upper(a, s):
    """Break points of the upper integral over v in [0, inf): the integrand (s+v)^(a-1) e^-v peaks at
    v* = max(0, a-1-s) with a width of about sqrt(a)."""
    vs, w = max(mp.mpf(0), a - 1 - s), mp.sqrt(max(a - 1, mp.mpf(1))) + 1
    pts = [mp.mpf(0)] + [x for x in (vs - 4 * w, vs, vs + 4 * w, vs + 20 * w) if x > 0] + [mp.inf]
    return sorted(set(pts))


def _breaks_lower(a, s):
    """Break points of the lower integral over z in [0, 1], u = s (1 - z): the integrand
    (1-z)^(a-1) e^(s z) falls from z = 0 on the scale L = 1/(a-1-s) when a - 1 > s, and peaks inside at
    z = 1 - (a-1)/s otherwise. The variable is normalised to [0, 1] so that the integral is of order 1
    whatever s is (a quadrature with an absolute tolerance misjudges an interval of length 1e-300)."""
    pts = {mp.mpf(0), mp.mpf(1)}
    if a - 1 > s:
        L = 1 / (a - 1 - s)
        pts |= {x for x in (L, 4 * L, 16 * L, 64 * L, 256 * L) if x < 1}
    elif a > 1:
        zs, w = 1 - (a - 1) / s, (mp.sqrt(a) + 1) / s
        pts |= {x for x in (zs - 4 * w, zs, zs + 4 * w) if 0 < x < 1}
    else:
        pts.add(mp.mpf(1) / 2)
    return sorted(pts)


def _quad(f, pts):
    return mp.fsum(mp.quad(f, [pts[i], pts[i + 1]]) for i in range(len(pts) - 1))


def ig(a, s):
    lnG = mp.log(mp.gammainc(a, s, mp.inf))
    bu = _breaks_upper(a, s)
    I0 = _quad(lambda v: (s + v) ** (a - 1) * mp.exp(-v), bu)
    I1 = _quad(lambda v: (s + v) ** (a - 1) * mp.exp(-v) * mp.log(s + v), bu)
    mu = I1 / I0
    if s <= a + 1:
        # u = s (1 - z): gamma(a, s) = s^a e^-s int_0^1 (1 - z)^(a-1) e^(s z) dz
        bl = _breaks_lower(a, s)
        if a < 1:
            # singular at z = 1: integrate in y = 1 - z (break points [0, 1/2, 1] are symmetric), as kr_ig does
            K0 = _quad(lambda y: y ** (a - 1) * mp.exp(s * (1 - y)), bl)
            K1 = _quad(lambda y: y ** (a - 1) * mp.exp(s * (1 - y)) * mp.log(y), bl)
        else:
            K0 = _quad(lambda z: (1 - z) ** (a - 1) * mp.exp(s * z), bl)
            K1 = _quad(lambda z: (1 - z) ** (a - 1) * mp.exp(s * z) * mp.log(1 - z), bl)   # ln(1 - z), as in Maple
        lng = a * mp.log(s) - s + mp.log(K0)
        lam = mp.log(s) + K1 / K0
    else:
        Gs = mp.gammainc(a, s, mp.inf)
        g = mp.gamma(a) - Gs
        lng = mp.log(g)
        lam = (mp.gamma(a) * mp.digamma(a) - mu * Gs) / g
    return lnG, lng, mu, lam


def htot(n, m):
    return mp.loggamma(m) - mp.loggamma(n) + (n - m) * mp.digamma(n)


def h(a, s):
    if s == 0:
        return mp.mpf(0) if a > 1 else (mp.mpf(1) if a == 1 else mp.inf)
    return mp.exp((a - 1) * mp.log(s) - s - ig(a, s)[0])


def rho(a, s):
    return mp.exp((a - 1) * mp.log(s) - s - ig(a, s)[1])


def D(n, m, s):
    if n == m:
        return mp.mpf(0)
    if s == 0:
        return htot(n, m)
    In, Im = ig(n, s), ig(m, s)
    return Im[0] - In[0] + (n - m) * In[2]


def Dprime(n, m, s):
    In = ig(n, s)
    hn = mp.exp((n - 1) * mp.log(s) - s - In[0])
    return hn - h(m, s) + (n - m) * hn * (In[2] - mp.log(s))


def Dpast(n, m, s):
    In, Im = ig(n, s), ig(m, s)
    return Im[1] - In[1] + (n - m) * In[3]


def Dpast_prime(n, m, s):
    In = ig(n, s)
    rn = mp.exp((n - 1) * mp.log(s) - s - In[1])
    return rho(m, s) - rn + (n - m) * rn * (mp.log(s) - In[3])


def Dpast0(n, m):
    return mp.log(n / m) + m / n - 1


def Dkvl(n, k, l, s):
    r = l / k
    if s == 0:
        return n * (r - 1 - mp.log(r))
    I1, I2 = ig(n, s), ig(n, r * s)
    return I2[0] - I1[0] - n * mp.log(r) + (r - 1) * (n + s * mp.exp((n - 1) * mp.log(s) - s - I1[0]))


def Lam(P, t):
    typ, q1, q2 = P
    if typ == "exp":
        return q1 * t
    if typ == "weibull":
        return (t / q2) ** q1
    if typ == "finite":
        return -q1 * mp.log(1 - t / q2)
    if typ == "power":
        return -mp.log(1 - (t / q2) ** q1)
    raise ValueError(typ)


def lamF(P, t):
    typ, q1, q2 = P
    if typ == "exp":
        return q1
    if typ == "weibull":
        return (q1 / q2) * (t / q2) ** (q1 - 1)
    if typ == "finite":
        return q1 / (q2 - t)
    u = (t / q2) ** q1
    return (q1 / t) * u / (1 - u)


def at(f, d):
    with mp.workdps(d):
        return +f()


def adapt(f, guard):
    d = TARGET + guard
    for _ in range(4):
        v1, v2 = at(f, d), at(f, d + 25)
        if v1 == 0 and v2 == 0:
            return v2, 0.0, d + 25
        if mp.isinf(v2):
            return v2, 0.0, d + 25
        with mp.workdps(d + 25):
            rel = float(abs(v1 - v2) / abs(v2))      # at the working precision, as kr_adapt
        if rel <= 10.0 ** (-TARGET):
            return v2, rel, d + 25
        if _ < 3:
            d = 2 * d
    raise ArithmeticError(f"not converged: two precisions differ by {rel:.2g} at {d + 25} digits")


def dguard(s):
    """Extra digits for a derivative at small s, whose terms are of order 1/s and cancel (kr_dguard)."""
    return int(mp.ceil(-mp.log10(s))) + 5 if s is not None and 0 < s < 1 else 0


def guard(s, dd, mo):
    g = 10
    if s is not None and s > 1:
        g += 2 * int(mp.ceil(mp.log10(s)))
    if s is not None and 0 < s < 1:
        g += 2 * int(mp.ceil(mp.log10(1 + abs(mp.log(s)))))
    if dd is not None and dd != 0 and abs(dd) < 1:
        g += 2 * int(mp.ceil(-mp.log10(abs(dd))))
    if mo is not None:
        g += 2 * int(mp.ceil(mp.log10(1 + abs(mo))))
    return g


class X:
    """An exact input, converted to an mpf at the working precision each time it is used (as Maple
    reads the exact rationals of points_maple.mpl)."""
    def __init__(self, frac, sqrt=False):
        self.f, self.sqrt = frac, sqrt

    def __call__(self):
        v = mp.mpf(self.f.numerator) / self.f.denominator
        return mp.sqrt(v) if self.sqrt else v


def rat(x):
    return mp.mpf(Fraction(float(x)).numerator) / Fraction(float(x)).denominator if x else None


def tval(x):
    if x.startswith("sqrt("):
        return X(Fraction(x[5:-1]), sqrt=True)
    return X(Fraction(x))


def parent(spec):
    typ, _, rest = spec.partition(":")
    par = [p for p in rest.split(",") if p]
    if typ == "uniform":
        typ, par = "finite", ["1", par[0]]
    if len(par) == 1:
        par = par + ["1"]
    return typ, rat(par[0]), rat(par[1])          # doubles, exact at 53 bits


def evaluate(p):
    q = p["quantity"]
    n, m, k, l, s = (rat(p[f]) for f in ("n", "m", "k", "l", "s"))
    dd = (n - m) if n is not None and m is not None else None
    mo = max(x for x in (n, m, mp.mpf(1)) if x is not None)
    if q == "D":
        return adapt(lambda: D(n, m, s), guard(s, dd, mo))
    if q == "Dprime":
        return adapt(lambda: Dprime(n, m, s), guard(s, dd, mo) + 10 + dguard(s))
    if q == "Dpast":
        if s == 0:
            return adapt(lambda: Dpast0(n, m), guard(None, dd, mo))
        return adapt(lambda: Dpast(n, m, s), guard(s, dd, mo))
    if q == "Dpast_prime":
        return adapt(lambda: Dpast_prime(n, m, s), guard(s, dd, mo) + 10 + dguard(s))
    if q == "Dpast0":
        return adapt(lambda: Dpast0(n, m), guard(None, dd, mo))
    if q == "Dkvl":
        return adapt(lambda: Dkvl(n, k, l, s), guard(s, l / k - 1, n))
    if q == "Htot":
        return adapt(lambda: htot(n, m), guard(None, dd, mo))
    if q == "hazard":
        return adapt(lambda: h(n, s), guard(s, None, n))
    if q == "rhazard":
        return adapt(lambda: rho(n, s), guard(s, None, n))
    if q == "kappa":
        return adapt(lambda: D(n, m, s) / (k * abs(Dprime(n, m, s))), guard(s, dd, mo) + 10 + dguard(s))
    if q == "s2D":
        return adapt(lambda: s ** 2 * D(n, m, s), guard(s, dd, mo))
    if q == "exp_psi":
        return adapt(lambda: mp.exp(mp.digamma(n)), 10)
    if q == "bound3_margin":
        x = tval(p["extra"])
        return adapt(lambda: mp.loggamma(m) - mp.loggamma(n) + (n - m) * mp.log(x() * mp.exp(mp.digamma(n))) - htot(n, m), 20)
    P = parent(p["parent"]) if p["parent"] else None
    if q == "thr51":
        return adapt(lambda: mp.exp(mp.digamma(n)) / (k * P[1]), 10)
    if q == "thr52":
        return adapt(lambda: mp.sqrt(1 - mp.exp(-mp.exp(mp.digamma(n)) / k)), 10)
    tx = tval(p["t"]) if p["t"] else None
    st = k * Lam(P, tx())
    if q == "s_of_t":
        return adapt(lambda: k * Lam(P, tx()), 10)
    if q == "residual_kl":
        return adapt(lambda: D(n, m, k * Lam(P, tx())), guard(st, dd, mo))
    if q == "past_kl":
        return adapt(lambda: Dpast(n, m, k * Lam(P, tx())), guard(st, dd, mo))
    if q == "k_vs_l_kl":
        return adapt(lambda: Dkvl(n, k, l, k * Lam(P, tx())), guard(st, l / k - 1, n))
    if q == "dHdt":
        return adapt(lambda: Dprime(n, m, k * Lam(P, tx())) * k * lamF(P, tx()), guard(st, dd, mo) + 10 + dguard(st))
    if q == "record_hazard":
        return adapt(lambda: k * lamF(P, tx()) * h(n, k * Lam(P, tx())), 20)
    if q == "record_rhazard":
        return adapt(lambda: k * lamF(P, tx()) * rho(n, k * Lam(P, tx())), 20)
    if q == "loghr_t":
        return adapt(lambda: (n - m) * mp.log(k * Lam(P, tx())) - ig(n, k * Lam(P, tx()))[0] + ig(m, k * Lam(P, tx()))[0], 20)
    if q == "logrhr_t":
        return adapt(lambda: (n - m) * mp.log(k * Lam(P, tx())) - ig(n, k * Lam(P, tx()))[1] + ig(m, k * Lam(P, tx()))[1], 20)
    if q == "bound3_t":
        return adapt(lambda: mp.loggamma(m) - mp.loggamma(n) + (n - m) * mp.log(k * Lam(P, tx())), 20)
    return None


def sample(rows, per):
    out, by = [], {}
    for r in rows:
        if r["quantity"] in COVERED:
            by.setdefault(r["quantity"], []).append(r)
    for q, rs in by.items():
        step = max(1, len(rs) // per)
        out += rs[::step][:per]
    for r in rows:
        if r["quantity"] in COVERED and r not in out:
            s = float(r["s"]) if r["s"] else None
            big = max(float(r[f]) for f in ("n", "m") if r[f]) if (r["n"] or r["m"]) else 0
            if (s is not None and s > 0 and (s < 1e-100 or s > 1e6)) or big >= 1000 or \
                    r["regime"].startswith(("extended", "large orders", "near-diagonal")):
                out.append(r)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--per-quantity", type=int, default=6)
    ap.add_argument("--out", default=os.path.join(ROOT, "crosscheck", "maple", "dryrun.csv"))
    args = ap.parse_args(argv)
    with open(os.path.join(ROOT, "crosscheck", "r", "points.csv"), encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    ref = {}
    for part in sorted(f for f in os.listdir(os.path.join(ROOT, "crosscheck", "r")) if f.startswith("r_values_part")):
        with open(os.path.join(ROOT, "crosscheck", "r", part), encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                ref[r["id"]] = r["r_value"]
    pts = sample(rows, args.per_quantity)
    out = []
    for p in pts:
        t0 = time.time()
        try:
            v, rel, d = evaluate(p)
            mp.mp.dps = 80
            R = mp.mpf(ref[p["id"]]) if ref.get(p["id"]) else None
            if R is None or mp.isinf(v):
                agree = "" if R is None else ("ok" if mp.isinf(R) and R == v else "DISAGREE")
                digits = ""
            else:
                diff = abs(v - R) / abs(R) if R != 0 else abs(v)
                digits = f"{float(-mp.log10(diff)) if diff > 0 else 80:.1f}"
                agree = "ok" if diff <= mp.mpf(10) ** (-36) else "DISAGREE"
            mp.mp.dps = 15
            out.append({"id": p["id"], "quantity": p["quantity"], "n": p["n"], "m": p["m"], "s": p["s"], "t": p["t"],
                        "value": mp.nstr(v, 45), "rel_err_est": f"{rel:.2e}", "digits_used": d,
                        "digits_vs_mpfr": digits, "status": agree, "seconds": f"{time.time() - t0:.2f}"})
        except Exception as e:      # recorded per point
            out.append({"id": p["id"], "quantity": p["quantity"], "n": p["n"], "m": p["m"], "s": p["s"], "t": p["t"],
                        "value": "", "rel_err_est": "", "digits_used": "", "digits_vs_mpfr": "",
                        "status": f"error: {type(e).__name__}: {e}"[:200], "seconds": f"{time.time() - t0:.2f}"})
        print(out[-1]["id"], out[-1]["quantity"], out[-1]["status"], out[-1]["digits_vs_mpfr"], out[-1]["seconds"], flush=True)
    with open(args.out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    bad = [r for r in out if r["status"] != "ok"]
    print(f"{len(out)} points; {len(out) - len(bad)} agree with MPFR to 1e-36; {len(bad)} not: "
          + ", ".join(f"{r['id']} {r['quantity']} {r['status']}" for r in bad[:10]))
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
