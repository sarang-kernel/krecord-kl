#!/usr/bin/env python
"""Profile-likelihood intervals for the GPD tail index of the Danish fire losses.

Usage::

    python scripts/insurance_profile.py [--check]

Writes ``results/apps/insurance/tables/xi_profile.csv``: for each threshold of the insurance case
study (10 million DKK, and the sensitivity thresholds 5 and 20), the number of excesses, the maximum
likelihood estimate of xi from ``fit_gpd_tail`` (the fit behind ``premiums.csv``), the 95 % profile
likelihood interval and the 95 % Wald interval. The profile interval is {xi : 2 (l_max - l_p(xi)) <=
chi2_1(0.95)}, with l_p(xi) the GPD log-likelihood maximized over the scale. Near xi = 1/2 the Wald
interval is too symmetric; the paper reports the profile interval (internal review, December 2026).
Needs the data cache (``python -m krecord_kl.apps data fetch danish_fire``). ``--check`` recomputes
and compares with the committed table without writing.
"""
from __future__ import annotations

import argparse
import csv
import io
import math
import sys
import warnings
from pathlib import Path

import numpy as np
from scipy import optimize, stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from krecord_kl.apps.data.fetch import load  # noqa: E402
from krecord_kl.apps.fitting import fit_gpd_tail  # noqa: E402

OUT = ROOT / "results" / "apps" / "insurance" / "tables" / "xi_profile.csv"
THRESHOLDS = (5.0, 10.0, 20.0)
LEVEL = 0.95


def _nll(xi, log_sigma, z):
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        v = float(np.sum(stats.genpareto.logpdf(z, xi, loc=0, scale=math.exp(log_sigma))))
    return -v if math.isfinite(v) else math.inf


def _profile(xi, z, log_sigma0):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = optimize.minimize_scalar(lambda ls: _nll(xi, ls, z), bounds=(log_sigma0 - 6, log_sigma0 + 6),
                                     method="bounded", options={"xatol": 1e-10})
    return -r.fun


def table():
    x = np.asarray(load("danish_fire", cache=ROOT / "data" / "cache")["loss_mdkk"], dtype=float)
    crit = float(stats.chi2.ppf(LEVEL, 1))
    z95 = float(stats.norm.ppf(0.5 + LEVEL / 2))
    out = []
    for u in THRESHOLDS:
        m = fit_gpd_tail(x, u)
        xi, sg, se = m.params["xi"], m.params["sigma"], m.se["xi"]
        z = x[x > u] - u
        lmax = -_nll(xi, math.log(sg), z)

        def g(q):
            return 2 * (lmax - _profile(q, z, math.log(sg))) - crit
        lo = optimize.brentq(g, xi - 2.0, xi, xtol=1e-10)
        hi = optimize.brentq(g, xi, xi + 3.0, xtol=1e-10)
        out.append({"portfolio": "Danish fire", "threshold": f"{u:g}", "n_excess": int(z.size),
                    "xi": f"{xi:.10g}", "profile_low": f"{lo:.6f}", "profile_high": f"{hi:.6f}",
                    "wald_low": f"{xi - z95 * se:.6f}", "wald_high": f"{xi + z95 * se:.6f}", "level": f"{LEVEL:g}"})
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(out[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(out)
    return buf.getvalue()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args(argv)
    text = table()
    if a.check:
        ok = OUT.exists() and OUT.read_text(encoding="utf-8") == text
        print("OK: xi_profile.csv is current" if ok else "STALE: xi_profile.csv")
        return 0 if ok else 1
    OUT.write_bytes(text.encode("utf-8"))
    print(f"wrote {OUT.relative_to(ROOT)}")
    print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
