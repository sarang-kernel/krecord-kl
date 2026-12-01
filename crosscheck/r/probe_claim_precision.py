"""Precision of the `claimed` and `true` values returned by krecord_kl.paper.

Each function is called twice with dps=40: from mpmath's default context (15 digits), as a
user would, and from a 60-digit context. The number of digits on which the two results agree
shows whether the returned value carries the requested 40 digits. Writes
crosscheck/r/claim_precision.csv.

Run from the repository root:  python crosscheck/r/probe_claim_precision.py
"""
import csv
import os
import sys

sys.path.insert(0, os.path.join(os.getcwd(), "src"))
import mpmath as mp  # noqa: E402

from krecord_kl import paper  # noqa: E402
from krecord_kl.cli import parse_parent  # noqa: E402

DPS = 40
cases = [
    ("bound1_claim", lambda: paper.bound1_claim(parse_parent("exp:1.5"), 3, 1, 2, "0.7", dps=DPS)),
    ("bound2_claim", lambda: paper.bound2_claim(parse_parent("exp:1.5"), 3, 1, 2, "0.7", dps=DPS)),
    ("bound3_claim", lambda: paper.bound3_claim(parse_parent("exp:1.5"), 3, 1, 2, "0.9", dps=DPS)),
    ("example_5_1 (first display)", lambda: paper.example_5_1(3, 1, 2, 1.5, "0.2", dps=DPS)[0]),
    ("example_5_2 (first display)", lambda: paper.example_5_2(3, 1, 2, "0.3", dps=DPS)[0]),
    ("eq_4_6", lambda: paper.eq_4_6(parse_parent("exp:1.5"), 3, 1, 2, "0.6", dps=DPS)),
    ("c_printed", lambda: paper.c_printed(parse_parent("weibull:2"), 3, 1, 2, "0.7", dps=DPS)),
]
rows = []
for name, f in cases:
    lo = f()
    with mp.workdps(60):
        hi = f()
    out = {"function": name}
    for attr in ("claimed", "true"):
        a = getattr(lo, attr, lo) if attr == "claimed" or hasattr(lo, attr) else None
        b = getattr(hi, attr, hi) if attr == "claimed" or hasattr(hi, attr) else None
        if a is None or isinstance(a, bool):
            out[f"{attr}_digits_at_default_context"] = ""
            continue
        with mp.workdps(80):
            d = abs(mp.mpf(a) - mp.mpf(b)) / abs(mp.mpf(b))
            out[f"{attr}_digits_at_default_context"] = "all" if d == 0 else mp.nstr(-mp.log10(d), 4)
    rows.append(out)
with open("crosscheck/r/claim_precision.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["function", "claimed_digits_at_default_context", "true_digits_at_default_context"],
                       lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print(r)
