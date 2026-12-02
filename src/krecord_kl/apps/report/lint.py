"""Checks a report directory against the reporting rule and the on-disk contract."""
from __future__ import annotations

import csv
import re
from pathlib import Path

from ..transforms import FIXED_SENTENCE
from .markdown import SECTIONS

_ABS = re.compile(r"(?<![\w.])(?:[A-Za-z]:[\\/]|/(?:home|Users|tmp|data|mnt|var|opt|root)/)")
_BANNED = ("confirmed", "admissible", "passed")


NUMPY_REPR = re.compile(r"np\.(?:float|int|uint|bool)\w*\(|np\.(?:True|False)_")

def _read_csv(p):
    with open(p, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _lint_one(d):
    d = Path(d)
    probs = []
    rp = d / "report.md"
    text = rp.read_text(encoding="utf-8")
    m = re.match(r"---\n(.*?)\n---\n", text, flags=re.S)
    head = {}
    if not m:
        probs.append("header block of key: value lines is missing")
    else:
        for ln in m.group(1).splitlines():
            if ": " in ln:
                k, v = ln.split(": ", 1)
                head[k.strip()] = v.strip()
        for k in ("case_id", "kinds", "synthetic"):
            if k not in head:
                probs.append(f"header key {k!r} is missing")
    heads = set(re.findall(r"^## (.+?)\s*$", text, flags=re.M))
    for s in SECTIONS:
        if s not in heads:
            probs.append(f"heading {s!r} is missing")
    for k in [x for x in head.get("kinds", "").split(",") if x]:
        if k not in FIXED_SENTENCE:
            probs.append(f"unknown kind {k!r}")
        elif FIXED_SENTENCE[k] not in text:
            probs.append(f"fixed sentence of kind {k!r} is missing")
    for f in [rp] + sorted(d.glob("tables/*.csv")) + sorted(d.glob("figures/*.csv")):
        if NUMPY_REPR.search(f.read_text(encoding="utf-8", errors="replace")):
            probs.append(f"{f.relative_to(d).as_posix()}: a numpy scalar was written as its repr (np.float64(...))")
    fig_idx, tab_idx = d / "figures" / "index.csv", d / "tables" / "index.csv"
    figs = _read_csv(fig_idx) if fig_idx.is_file() else []
    tabs = _read_csv(tab_idx) if tab_idx.is_file() else []
    if not fig_idx.is_file():
        probs.append("figures/index.csv is missing")
    if not tab_idx.is_file():
        probs.append("tables/index.csv is missing")
    if not any(Path(f["name"]).name in ("matched_parents.png", "matched_tails.png") for f in figs):
        probs.append("matched-parents panel (matched_parents.png or matched_tails.png) is missing")
    for t in tabs:
        tp = d / t["name"]
        if not t.get("template") or t.get("measure") not in ("yes", "no"):
            probs.append(f"table {t['name']}: template or measure flag missing")
        if not tp.is_file():
            probs.append(f"table {t['name']} does not exist")
            continue
        if t.get("measure") == "yes" and t.get("template") in ("F", "data-free"):
            with open(tp, newline="", encoding="utf-8") as fh:
                cols = next(csv.reader(fh), [])
            for c in ("cond_prob_n", "cond_prob_m"):
                if c not in cols:
                    probs.append(f"table {t['name']}: column {c} is missing")
    for f in figs:
        if not (d / f["name"]).is_file():
            probs.append(f"figure {f['name']} does not exist")
        if not (d / f["csv"]).is_file():
            probs.append(f"figure {f['name']} has no CSV")
    g = re.search(r"^## Gates\s*$(.*?)(?=^## |\Z)", text, flags=re.M | re.S)
    if g:
        for ln in g.group(1).splitlines():
            if ln.startswith("Verdict ("):
                if not re.match(r"^Verdict \(.+\): (not rejected|rejected)\s*$", ln):
                    probs.append(f"malformed verdict line: {ln!r}")
                if any(w in ln.lower() for w in _BANNED):
                    probs.append(f"verdict uses a forbidden word: {ln!r}")
    pv = d / "provenance.csv"
    if not pv.is_file() or len(_read_csv(pv)) == 0:
        probs.append("provenance.csv is missing or empty")
    for p in [rp, *(d / "tables").glob("*.csv"), *(d / "figures").glob("*.csv"), pv]:
        if p.is_file() and _ABS.search(p.read_text(encoding="utf-8", errors="replace")):
            probs.append(f"absolute path in {p.relative_to(d).as_posix()}")
    for mm in re.findall(r"missing data set `([^`]+)` \([a-z]+\): ?(.*)", text):
        if not mm[1].strip():
            probs.append(f"missing data set {mm[0]} has no stated reason")
    if head.get("synthetic") == "true" and "## SYNTHETIC DATA: not a result" not in text:
        probs.append("synthetic report lacks the heading 'SYNTHETIC DATA: not a result'")
    return [f"{d.name}: {p}" for p in probs]


def lint(report_dir):
    """Problems found in report_dir (one case) or in each case directory below it; empty when clean."""
    d = Path(report_dir)
    if (d / "report.md").is_file():
        return _lint_one(d)
    cases = sorted(p.parent for p in d.glob("*/report.md"))
    if not cases:
        return [f"{d.as_posix()}: no report.md found"]
    out = []
    for c in cases:
        out += _lint_one(c)
    return out
