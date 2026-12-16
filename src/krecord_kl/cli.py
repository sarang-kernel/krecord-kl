"""Command line: ``python -m krecord_kl <command>``.

Commands
--------
verify [--quick] [--out DIR]
    Run checks C1-C24; write verification_results.csv and verification_log.txt.
values
    Print the referee report's Appendix A test-value table, recomputed.
figures [--out DIR]
    Write the figures (needs matplotlib).
kl --parent SPEC --n N --m M --k K --t T [--mp DPS]
    Print H(t) for one parent.  SPEC is one of exp:RATE, weibull:C[,SCALE], finite:A,B,
    uniform:B, power:C[,B].
"""
from __future__ import annotations

import argparse
import sys

import mpmath as mp

from . import parents as pa
from . import measures as me
from . import divergence as dv

PARENT_GRAMMAR = "exp:RATE | weibull:C[,SCALE] | finite:A,B | uniform:B | power:C[,B]"


def parse_parent(spec):
    """Parse a parent specification such as ``exp:1.5`` or ``finite:2,3``."""
    try:
        name, _, args = spec.partition(":")
        vals = [float(x) for x in args.split(",")] if args else []
        name = name.strip().lower()
        if name == "exp" and len(vals) == 1:
            return pa.Exponential(vals[0])
        if name == "weibull" and len(vals) in (1, 2):
            return pa.Weibull(*vals)
        if name == "finite" and len(vals) == 2:
            return pa.FiniteRange(*vals)
        if name == "uniform" and len(vals) == 1:
            return pa.Uniform(vals[0])
        if name == "power" and len(vals) in (1, 2):
            return pa.PowerFunction(*vals)
    except ValueError:
        pass
    raise SystemExit(f"cannot parse parent '{spec}'; expected {PARENT_GRAMMAR}")


def _values():
    E15, FR, W2, P2 = pa.Exponential(1.5), pa.FiniteRange(2, 3), pa.Weibull(2), pa.power2x()
    rows = [
        ("H(t) = D_{n,m}(s)", "exponential(a=1.5),n=3,m=1,k=2,t=0.7", me.residual_kl(E15, 3, 1, 2, "0.7", backend="mp")),
        ("H(t) = D_{n,m}(s)", "finite-range(a=2,b=3),n=3,m=1,k=2,t=0.7", me.residual_kl(FR, 3, 1, 2, "0.7", backend="mp")),
        ("H(t) = D_{n,m}(s)", "weibull(c=2),n=2,m=5,k=1,t=1.4", me.residual_kl(W2, 2, 5, 1, "1.4", backend="mp")),
        ("H(t) = D_{n,m}(s)", "f(x)=2x on (0,1],n=4,m=2,k=3,t=0.2", me.residual_kl(P2, 4, 2, 3, "0.2", backend="mp")),
        ("D_{n,m}(s), large s", "n=3,m=1,s=100", dv.D(3, 1, 100, backend="mp")),
        ("k vs l, Lemma 4.2", "exponential(a=1.5),n=2,k=1,l=3,t=0.7", me.k_vs_l_kl(E15, 2, 1, 3, "0.7", backend="mp")),
        ("k vs l, Lemma 4.2", "weibull(c=2),n=3,k=4,l=2,t=1.4", me.k_vs_l_kl(W2, 3, 4, 2, "1.4", backend="mp")),
        ("k vs l, (4.5)", "finite-range(a=2,b=3),n=3,k=2,l=5,t=0.9", me.k_vs_l_kl(FR, 3, 2, 5, "0.9", backend="mp")),
        ("k vs l, n = 1 (constant)", "exponential(a=1.5),k=2,l=5", me.k_vs_l_kl(E15, 1, 2, 5, "0.5", backend="mp")),
        ("past measure", "exponential(a=1.5),n=3,m=1,k=2,t=0.8", me.past_kl(E15, 3, 1, 2, "0.8", backend="mp")),
        ("past measure", "weibull(c=2),n=2,m=5,k=1,t=0.3", me.past_kl(W2, 2, 5, 1, "0.3", backend="mp")),
        ("total KL H_tot", "n=3,m=1 (any parent, any k)", dv.total_kl(3, 1, backend="mp")),
        ("hazard ratio c(t)", "weibull(c=2),n=3,m=1,k=2,t=0.7", me.hazard_ratio(W2, 3, 1, 2, "0.7", backend="mp")),
        ("total KL H_tot", "n=2,m=1 (any parent, any k)", dv.total_kl(2, 1, backend="mp")),
    ]
    w = max(len(r[1]) for r in rows)
    for q, p, v in rows:
        print(f"{q:28s} {p:{w}s} {mp.nstr(v, 15)}")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="krecord-kl", description="Residual KL measure between k-record values")
    sub = ap.add_subparsers(dest="cmd", required=True)
    v = sub.add_parser("verify", help="run checks C1-C24")
    v.add_argument("--quick", action="store_true", help="reduced simulation sizes and grids")
    v.add_argument("--out", default="results")
    v.add_argument("--verbose", action="store_true")
    sub.add_parser("values", help="print the Appendix A test values")
    f = sub.add_parser("figures", help="write the figures (needs matplotlib)")
    f.add_argument("--out", default="results/figures")
    k = sub.add_parser("kl", help="H(t) for one parent")
    k.add_argument("--parent", required=True, help=PARENT_GRAMMAR)
    k.add_argument("--n", type=float, required=True)
    k.add_argument("--m", type=float, required=True)
    k.add_argument("--k", type=float, default=1.0)
    k.add_argument("--t", required=True, help="time (decimal string; exact in the mp backend)")
    k.add_argument("--mp", type=int, default=None, metavar="DPS", help="use the mp backend at DPS digits")
    a = ap.parse_args(argv)

    if a.cmd == "verify":
        from .verification import run_all

        rows = run_all(a.out, quick=a.quick, verbose=a.verbose)
        counts = {}
        for r in rows:
            counts[r["status"]] = counts.get(r["status"], 0) + 1
        print(f"{len(rows)} rows written to {a.out}; statuses: {counts}")
        print("('FAIL' means the paper's statement is refuted; see docs/verification.md)")
    elif a.cmd == "values":
        _values()
    elif a.cmd == "figures":
        from .plotting import write_all

        for p in write_all(a.out):
            print(p)
    elif a.cmd == "kl":
        # a domain error (t outside the support, a bad parent specification, ...) is reported
        # as a message with exit status 2, not as a traceback (panel review C'-F12)
        try:
            P = parse_parent(a.parent)
            if a.mp:
                print(mp.nstr(me.residual_kl(P, a.n, a.m, a.k, a.t, backend="mp", dps=a.mp), a.mp))
            else:
                print(repr(me.residual_kl(P, a.n, a.m, a.k, float(a.t))))
        except ValueError as exc:
            print(f"krecord-kl kl: error: {exc}", file=sys.stderr)
            return 2
    return 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
