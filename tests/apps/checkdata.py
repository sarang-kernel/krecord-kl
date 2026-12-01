"""Reads docs/designs/applications_design_checks.csv (values computed independently of the library)."""
import csv
import os

_P = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "docs", "designs",
                  "applications_design_checks.csv")


def check_rows(group, item=None):
    with open(_P, newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh) if r["group"] == group and (item is None or r["item"] == item)]
    for r in rows:
        r["params"] = dict(kv.split("=", 1) for kv in r["params"].split(",") if "=" in kv)
    return rows
