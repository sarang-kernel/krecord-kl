#!/usr/bin/env python
"""Compute every number printed in the corrected manuscript and write them as LaTeX macros.

Usage::

    python scripts/manuscript_numbers.py [--out-dir manuscript/corrected (record-only)]

The script writes two files into ``--out-dir``:

* ``numbers.tex``: one ``\setval{key}{value}`` line per number; the manuscript prints
  each number through ``\val{key}``;
* ``numbers_full.csv``: the same numbers at 15 significant digits, with the library
  call that produced each one.

Every value is computed with the ``krecord_kl`` library on the mp backend at
``DPS`` significant digits and compared with the double-precision backend.  The
statements the manuscript makes about these values (which bound holds, which one is
sharper, the sign of the bound for n > m) are asserted, so the script fails instead
of writing numbers that contradict the text.  The output is deterministic: running
the script twice gives identical files (``scripts/check_manuscript_numbers.py``
relies on this).
"""
from __future__ import annotations

import argparse
import csv
import io
import sys
from decimal import ROUND_HALF_EVEN, Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import mpmath as mp  # noqa: E402

import krecord_kl as kk  # noqa: E402
from krecord_kl import bounds as kb  # noqa: E402
from krecord_kl import measures as km  # noqa: E402
from krecord_kl.parents import Exponential, power2x  # noqa: E402

DPS = 30          # working precision of the mp backend
DECIMALS = 4      # decimal places printed in the manuscript
FLOAT_RTOL = 1e-9 # agreement required between the mp and float backends

# Example 5.1 and Table 2: exponential parent, two (n, m) pairs, three times.
EX_A = {"a": "1.5", "k": 2, "pairA": (2, 5), "pairB": (3, 1), "t": ("0.2", "0.7", "1.4")}
# Example 5.2 and Table 3: f(x) = 2x on (0, 1], past measure, n > m.
EX_B = {"k": 2, "n": 3, "m": 1, "t": ("0.3", "0.5", "0.7", "0.9")}


def fixed(x, decimals=DECIMALS):
    """Round an mpf to a fixed number of decimal places (half-even), as a string."""
    d = Decimal(mp.nstr(mp.mpf(x), 25, strip_zeros=False))
    q = d.quantize(Decimal(1).scaleb(-decimals), rounding=ROUND_HALF_EVEN)
    if q == 0:
        q = abs(q)  # never print -0.0000
    return f"{q:.{decimals}f}"


def full(x):
    return mp.nstr(mp.mpf(x), 15)


def close(a, b, rtol=FLOAT_RTOL):
    a, b = float(a), float(b)
    return abs(a - b) <= rtol * max(1.0, abs(a), abs(b))


class Collector:
    def __init__(self):
        self.tex = []   # (key, printed string)
        self.rows = []  # (key, full value, source)

    def given(self, key, text):
        """An input parameter, printed as given."""
        self.tex.append((key, str(text)))
        self.rows.append((key, str(text), "input parameter"))

    def value(self, key, x, source):
        self.tex.append((key, fixed(x)))
        self.rows.append((key, full(x), source))


def example_a(c):
    a, k = EX_A["a"], EX_A["k"]
    P = Exponential(rate=float(a))
    c.given("exA.a", a)
    c.given("exA.k", k)
    for tag, (n, m) in (("A", EX_A["pairA"]), ("B", EX_A["pairB"])):
        c.given(f"exA.n{tag}", n)
        c.given(f"exA.m{tag}", m)
        tot = kk.total_kl(n, m, backend="mp", dps=DPS)
        assert close(tot, kk.total_kl(n, m)), (n, m)
        assert close(tot, kk.D(n, m, 0, backend="mp", dps=DPS)), (n, m)
        c.value(f"exA.Tot{tag}", tot, f"total_kl({n}, {m}, backend='mp')")
    for i, t in enumerate(EX_A["t"], start=1):
        c.given(f"exA.t{i}", t)
        s = km.gamma_scale_point(P, k, t, backend="mp", dps=DPS)
        assert close(s, km.gamma_scale_point(P, k, float(t)))
        c.value(f"exA.s{i}", s, f"gamma_scale_point(Exponential({a}), k={k}, t={t}, backend='mp')")
        for tag, (n, m) in (("A", EX_A["pairA"]), ("B", EX_A["pairB"])):
            call = f"(Exponential({a}), n={n}, m={m}, k={k}, t={t}, backend='mp')"
            H = km.residual_kl(P, n, m, k, t, backend="mp", dps=DPS)
            ratio = km.hazard_ratio(P, n, m, k, t, backend="mp", dps=DPS)  # lambda_n / lambda_m
            with mp.workdps(DPS + 10):
                L = mp.log(ratio)                 # ln(lambda_n / lambda_m)
                rho = 1 / ratio                   # lambda_m / lambda_n
                R = rho - 1 - mp.log(rho)         # rho - 1 - ln rho
            # double-precision cross-checks against the library's bound functions
            assert close(H, km.residual_kl(P, n, m, k, float(t)))
            b1 = kb.residual_hazard_bound(P, n, m, k, float(t))
            bd = kb.residual_derivative_bound(P, n, m, k, float(t))
            assert close(L, b1.bound) and close(R, bd.bound) and close(H, bd.value)
            assert b1.holds and bd.holds
            # the statements the manuscript makes about these values
            assert H <= R, ("rho - 1 - ln rho must bound H", n, m, t)
            if n < m:
                assert L > 0 and H <= L and R < L, ("n < m: (5.1) holds and rho bound is sharper", t)
            else:
                assert L <= 0 and H >= L, ("n > m: (5.1) reversed and non-positive", t)
            c.value(f"exA.H{tag}{i}", H, "residual_kl" + call)
            c.value(f"exA.L{tag}{i}", L, "ln hazard_ratio" + call)
            c.value(f"exA.R{tag}{i}", R, "rho - 1 - ln rho, rho = 1/hazard_ratio" + call)


def example_b(c):
    k, n, m = EX_B["k"], EX_B["n"], EX_B["m"]
    P = power2x()
    c.given("exB.k", k)
    c.given("exB.n", n)
    c.given("exB.m", m)
    assert n > m
    for i, t in enumerate(EX_B["t"], start=1):
        c.given(f"exB.t{i}", t)
        call = f"(power2x(), n={n}, m={m}, k={k}, t={t}, backend='mp')"
        s = km.gamma_scale_point(P, k, t, backend="mp", dps=DPS)
        assert close(s, km.gamma_scale_point(P, k, float(t)))
        Hb = km.past_kl(P, n, m, k, t, backend="mp", dps=DPS)
        rr = km.reverse_hazard_ratio(P, n, m, k, t, backend="mp", dps=DPS)
        with mp.workdps(DPS + 10):
            B = mp.log(rr)
        assert close(Hb, km.past_kl(P, n, m, k, float(t)))
        b2 = kb.past_reverse_hazard_bound(P, n, m, k, float(t))
        assert close(B, b2.bound) and b2.holds
        assert Hb <= B and B > 0, ("(5.4) holds and is informative", t)
        c.value(f"exB.s{i}", s, f"gamma_scale_point(power2x(), k={k}, t={t}, backend='mp')")
        c.value(f"exB.Hb{i}", Hb, "past_kl" + call)
        c.value(f"exB.Bd{i}", B, "ln reverse_hazard_ratio" + call)


def render(c):
    tex = io.StringIO()
    tex.write("% Generated by scripts/manuscript_numbers.py from the krecord_kl library.\n")
    tex.write(f"% mp backend at {DPS} significant digits, printed with {DECIMALS} decimals. Do not edit.\n")
    tex.write("\\def\\setval#1#2{\\expandafter\\def\\csname val@#1\\endcsname{#2}}\n")
    for key, text in c.tex:
        tex.write(f"\\setval{{{key}}}{{{text}}}\n")
    out_csv = io.StringIO()
    w = csv.writer(out_csv, lineterminator="\n")
    w.writerow(["key", "value", "source"])
    w.writerows(c.rows)
    return tex.getvalue(), out_csv.getvalue()


def build():
    mp.mp.dps = DPS
    c = Collector()
    example_a(c)
    example_b(c)
    keys = [k for k, _ in c.tex]
    assert len(keys) == len(set(keys)), "duplicate keys"
    return render(c)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", default=str(ROOT / "manuscript" / "corrected (record-only)"))
    args = ap.parse_args(argv)
    tex, csv_text = build()
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "numbers.tex").write_bytes(tex.encode("utf-8"))
    (out / "numbers_full.csv").write_bytes(csv_text.encode("utf-8"))
    print(f"wrote {out / 'numbers.tex'} ({tex.count(chr(10)) - 3} values) and {out / 'numbers_full.csv'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
