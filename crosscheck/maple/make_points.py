"""Write crosscheck/maple/points_maple.mpl from crosscheck/r/points.csv.

    python crosscheck/maple/make_points.py

Each point becomes a Maple list [id, quantity, n, m, k, l, s, parent, t, extra]. The numeric inputs
n, m, k, l and s are written as the exact rationals of their binary doubles, which is how the library
and the R/MPFR check read them; t is written as the exact decimal it is given as (or sqrt of one), and
`extra` likewise. Absent fields are FAIL. A parent "type:q1[,q2]" becomes ["type", q1, q2], with the
defaults of the R check (uniform:b -> finite with (1, b); weibull and power have scale 1 unless given).
"""
from __future__ import annotations

import csv
import os
import sys
from fractions import Fraction

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC = os.path.join(ROOT, "crosscheck", "r", "points.csv")
OUT = os.path.join(ROOT, "crosscheck", "maple", "points_maple.mpl")


def dbl(x):
    if not x:
        return "FAIL"
    f = Fraction(float(x))
    return f"{f.numerator}/{f.denominator}" if f.denominator != 1 else str(f.numerator)


def dec(x):
    if not x:
        return "FAIL"
    if x.startswith("sqrt(") and x.endswith(")"):
        return f"sqrt({dec(x[5:-1])})"
    f = Fraction(x)                     # the decimal string, exactly
    return f"{f.numerator}/{f.denominator}" if f.denominator != 1 else str(f.numerator)


def parent(spec):
    if not spec:
        return "FAIL"
    typ, _, rest = spec.partition(":")
    par = [p for p in rest.split(",") if p]
    if typ == "uniform":
        typ, par = "finite", ["1", par[0]]
    if typ in ("weibull", "power") and len(par) == 1:
        par = par + ["1"]
    if typ == "exp" and len(par) == 1:
        par = par + ["1"]               # unused second parameter
    return f'["{typ}", {dbl(par[0])}, {dbl(par[1])}]'


def main():
    with open(SRC, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    lines = []
    for r in rows:
        lines.append(f'["{r["id"]}", "{r["quantity"]}", {dbl(r["n"])}, {dbl(r["m"])}, {dbl(r["k"])}, '
                     f'{dbl(r["l"])}, {dbl(r["s"])}, {parent(r["parent"])}, {dec(r["t"])}, {dec(r["extra"])}]')
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("# written by crosscheck/maple/make_points.py from crosscheck/r/points.csv; do not edit\n")
        fh.write("KR_POINTS := [\n" + ",\n".join(lines) + "\n]:\n")
    print(f"wrote {OUT}: {len(rows)} points")
    return 0


if __name__ == "__main__":
    sys.exit(main())
