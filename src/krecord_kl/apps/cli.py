"""Command line of the applications toolkit: python -m krecord_kl.apps (or krecord-kl-apps).

Exit status: 0 success (a rejecting gate and missing optional data included); 2 usage or domain
error; 3 data missing; 4 data drift; 5 report lint found problems.
"""
from __future__ import annotations

import argparse
import csv
import dataclasses
import io
import math
import sys
from pathlib import Path

PROG = "krecord-kl-apps"
OK, USAGE, MISSING, DRIFT, LINT = 0, 2, 3, 4, 5


class _Usage(Exception):
    """A usage or domain error reported as one line on stderr with exit status 2."""


def _fmt(v):
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, float):
        return "nan" if math.isnan(v) else f"{v:.10g}"
    if isinstance(v, (list, tuple)):
        return "; ".join(_fmt(x) for x in v)
    if isinstance(v, dict):
        return "; ".join(f"{k}: {_fmt(x)}" for k, x in v.items())
    return "" if v is None else str(v)


def _emit(records, as_csv, out=None):
    """Two-column (field, value) blocks, one per record, or CSV with one row per record."""
    out = out or sys.stdout
    records = [dict(r) for r in records]
    if as_csv:
        cols = []
        for r in records:
            cols += [c for c in r if c not in cols]
        w = csv.writer(out, lineterminator="\n")
        w.writerow(cols)
        for r in records:
            w.writerow([_fmt(r.get(c)) for c in cols])
        return
    for i, r in enumerate(records):
        if i:
            out.write("\n")
        width = max((len(str(k)) for k in r), default=0)
        for k, v in r.items():
            out.write(f"{str(k):<{width}}  {_fmt(v)}\n")


def _parser():
    ap = argparse.ArgumentParser(prog=PROG, description="Applications toolkit of krecord-kl: data, case studies, "
                                                        "coordinates and data-free design calculations")
    sub = ap.add_subparsers(dest="cmd", required=True)

    d = sub.add_parser("data", help="registered data sets")
    ds = d.add_subparsers(dest="sub", required=True)
    x = ds.add_parser("list", help="list the registered data sets")
    x.add_argument("--csv", action="store_true")
    x = ds.add_parser("fetch", help="download and verify data sets into the cache")
    x.add_argument("ids", nargs="*", metavar="ID")
    x.add_argument("--all", action="store_true")
    x.add_argument("--required-only", action="store_true")
    x.add_argument("--cache", default=None)
    x.add_argument("--refresh", action="store_true")
    x.add_argument("--accept-drift", action="store_true")
    x = ds.add_parser("verify", help="check every manifest row against its cached file")
    x.add_argument("--cache", default=None)
    x = ds.add_parser("show", help="data card fields and manifest rows of one data set")
    x.add_argument("id", metavar="ID")
    x.add_argument("--csv", action="store_true")

    c = sub.add_parser("case", help="reproducible case studies")
    cs = c.add_subparsers(dest="sub", required=True)
    cs.add_parser("list", help="list the case studies")
    x = cs.add_parser("run", help="run one case study or all of them")
    x.add_argument("id", metavar="ID", help="a case id or 'all'")
    x.add_argument("--out", default="results/apps")
    x.add_argument("--cache", default=None)
    x.add_argument("--seed", type=int, default=None)
    x.add_argument("--quick", action="store_true")
    x.add_argument("--synthetic", action="store_true")

    r = sub.add_parser("report", help="case-study reports")
    rs = r.add_subparsers(dest="sub", required=True)
    x = rs.add_parser("lint", help="check case-study reports")
    x.add_argument("dir", nargs="?", default="results/apps", metavar="DIR")

    x = sub.add_parser("coord", help="coordinate (and measure) at a user-supplied threshold from a sample")
    x.add_argument("--sample", required=True, metavar="FILE", help="UTF-8 CSV with a header row")
    x.add_argument("--column", required=True, metavar="NAME")
    x.add_argument("--t", type=float, required=True)
    x.add_argument("--k", type=float, default=1.0)
    x.add_argument("--kind", choices=("upper", "lower"), default="upper")
    x.add_argument("--level", type=float, default=0.95)
    x.add_argument("--measure", type=float, nargs=2, metavar=("N", "M"))
    x.add_argument("--csv", action="store_true")

    g = sub.add_parser("design", help="data-free design calculations")
    gs = g.add_subparsers(dest="sub", required=True)
    x = gs.add_parser("radius", help="indistinguishability radius of a pair (n, m)")
    for a in ("--n", "--m", "--eps"):
        x.add_argument(a, type=float, required=True)
    x.add_argument("--csv", action="store_true")
    x = gs.add_parser("threshold", help="coordinate (and threshold) at which the measure equals h")
    for a in ("--h", "--n", "--m"):
        x.add_argument(a, type=float, required=True)
    x.add_argument("--k", type=float, default=1.0)
    x.add_argument("--parent", default=None, metavar="SPEC")
    x.add_argument("--csv", action="store_true")
    x = gs.add_parser("return-period", help="the measure at T-year levels, D(n, m, k ln T)")
    for a in ("--n", "--m", "--k"):
        x.add_argument(a, type=float, required=True)
    x.add_argument("--T", type=float, nargs="+", required=True)
    x.add_argument("--csv", action="store_true")
    return ap


def _cache(a):
    from .data.registry import DEFAULT_CACHE
    return Path(a.cache) if getattr(a, "cache", None) else DEFAULT_CACHE


# ------------------------------------------------------------------ data
def _data(a):
    from .data.registry import DATASETS, DEFAULT_CACHE, DataDrift, DataMissing
    from .data.provenance import read_manifest
    if a.sub == "list":
        man = read_manifest(DEFAULT_CACHE) if DEFAULT_CACHE.exists() else []
        cached = {m.dataset_id for m in man if m.role == "processed"}
        _emit([{"id": s.id, "title": s.title, "area": s.area, "required": s.required, "access": s.access,
                "cached": s.id in cached} for s in DATASETS.values()], a.csv)
        return OK
    if a.sub == "show":
        if a.id not in DATASETS:
            raise _Usage(f"unknown data set {a.id!r}; known: {', '.join(sorted(DATASETS))}")
        s = DATASETS[a.id]
        rec = {"id": s.id, "title": s.title, "area": s.area, "required": s.required, "access": s.access,
               "host": s.host, "citation": s.citation, "terms": s.terms, "variables": s.variables,
               "known_issues": list(s.known_issues)}
        man = [dataclasses.asdict(m) for m in (read_manifest(DEFAULT_CACHE) if DEFAULT_CACHE.exists() else [])
               if m.dataset_id == a.id]
        _emit([rec] + man, a.csv)
        return OK
    if a.sub == "verify":
        from .data.fetch import verify
        probs = verify(_cache(a))
        if probs == ["manifest is empty or missing"]:
            print(f"{PROG} data verify: {probs[0]}", file=sys.stderr)
            return MISSING
        _emit([{"problem": p} for p in probs] or [{"status": "every manifest row matches its file"}], False)
        return DRIFT if probs else OK
    # fetch
    from .data.fetch import fetch
    if a.required_only and not a.all:
        raise _Usage("--required-only is valid only with --all")
    if a.all and a.ids:
        raise _Usage("give data set ids or --all, not both")
    if not a.all and not a.ids:
        raise _Usage("give data set ids or --all")
    ids = [i for i, s in DATASETS.items() if s.required or not a.required_only] if a.all else list(a.ids)
    unknown = [i for i in ids if i not in DATASETS]
    if unknown:
        raise _Usage(f"unknown data set(s) {', '.join(unknown)}; known: {', '.join(sorted(DATASETS))}")
    drift = failed = False
    recs = []
    for i in ids:
        try:
            rows = fetch(i, _cache(a), refresh=a.refresh, accept_drift=a.accept_drift)
            recs.append({"id": i, "status": "ok", "files": len(rows)})
        except DataDrift as e:
            drift = True
            recs.append({"id": i, "status": "drift", "detail": str(e)})
        except DataMissing as e:
            failed = True
            recs.append({"id": i, "status": "failed", "detail": str(e)})
        except Exception as e:            # network and parse errors of one data set
            failed = True
            recs.append({"id": i, "status": "failed", "detail": f"{type(e).__name__}: {e}"})
    _emit(recs, False)
    return DRIFT if drift else (MISSING if failed else OK)


# ------------------------------------------------------------------ cases
def _case(a):
    from .cases.common import CASES, MODULES, SEEDS, run_case
    if a.sub == "list":
        import importlib
        recs = []
        for cid in CASES:
            mod = importlib.import_module(f".cases.{MODULES[cid]}", __package__)
            recs.append({"id": cid, "seed": SEEDS[cid], "summary": (mod.__doc__ or "").strip().splitlines()[0]})
        _emit(recs, False)
        return OK
    ids = list(CASES) if a.id == "all" else [a.id]
    bad = [i for i in ids if i not in CASES]
    if bad:
        raise _Usage(f"unknown case {bad[0]!r}; known: {', '.join(CASES)} or all")
    recs, missing = [], False
    for cid in ids:
        res = run_case(cid, out=Path(a.out), cache=_cache(a), seed=a.seed, quick=a.quick, synthetic=a.synthetic)
        missing |= bool(res.missing_required)
        recs.append({"case": cid, "report": res.report.as_posix(), "tables": len(res.tables), "figures": len(res.figures),
                     "seconds": round(res.seconds, 1), "warnings": res.warnings or "none",
                     "missing_required": res.missing_required or "none",
                     "missing_optional": res.missing_optional or "none"})
    _emit(recs, False)
    return MISSING if missing else OK


# ------------------------------------------------------------------ report, coord, design
def _report(a):
    from .report import lint
    p = Path(a.dir)
    if not p.is_dir():
        raise _Usage(f"no such directory: {p.as_posix()}")
    probs = lint(p)
    _emit([{"problem": x} for x in probs] or [{"status": "no problems"}], False)
    return LINT if probs else OK


def _read_column(path, name):
    p = Path(path)
    if not p.is_file():
        raise _Usage(f"no such file: {p.as_posix()}")
    with p.open(encoding="utf-8", newline="") as fh:
        rd = csv.DictReader(fh)
        if rd.fieldnames is None or name not in rd.fieldnames:
            raise _Usage(f"column {name!r} not found; columns: {', '.join(rd.fieldnames or [])}")
        vals = []
        for i, row in enumerate(rd, start=2):
            v = (row.get(name) or "").strip()
            if v == "":
                continue
            try:
                vals.append(float(v))
            except ValueError:
                raise _Usage(f"line {i}: {v!r} is not a number")
    if not vals:
        raise _Usage(f"column {name!r} has no values")
    return vals


def _coord(a):
    from .coords import coord_from_sample
    from .transforms import measure_from_coord
    x = _read_column(a.sample, a.column)
    c = coord_from_sample(x, a.t, a.k, a.kind, a.level)
    name = "s" if a.kind == "upper" else "u"
    rec = {"template": "F", "threshold": "threshold supplied by the user", "t": a.t, "k": a.k, "kind": a.kind,
           "values": len(x), "count": c.n_events, "probability": c.prob, "probability_low": c.prob_ci[0],
           "probability_high": c.prob_ci[1], name: c.value, f"{name}_low": c.ci_low, f"{name}_high": c.ci_high,
           "method": c.method, "level": c.level}
    if a.measure:
        n, m = a.measure
        me = measure_from_coord(c, n, m)
        rec.update({"n": n, "m": m, "measure": me.value, "measure_low": me.ci_low, "measure_high": me.ci_high,
                    "cond_prob_n": me.cond_prob_n, "cond_prob_m": me.cond_prob_m, "kappa": me.kappa,
                    "h_tot": me.h_tot, "statement": me.statement})
    _emit([rec], a.csv)
    return OK


def _design(a):
    from . import design as dz
    if a.sub == "radius":
        rec = {"label": "data-free", **dataclasses.asdict(dz.indistinguishability_radius(a.n, a.m, a.eps))}
        _emit([rec], a.csv)
    elif a.sub == "threshold":
        parent = None
        if a.parent:
            from ..cli import parse_parent
            try:
                parent = parse_parent(a.parent)
            except SystemExit as e:
                raise _Usage(str(e.code) if e.code not in (None, 0, 1, 2) else f"bad parent specification {a.parent!r}")
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            rec = {"label": "data-free" if parent is None else "data-free (parent supplied by the user)",
                   **dataclasses.asdict(dz.threshold_for_information(a.h, a.n, a.m, a.k, parent))}
        _emit([rec], a.csv)
    else:
        if any(not T > 1 for T in a.T):
            raise _Usage("every T must exceed 1")
        _emit(dz.return_period_table([(a.n, a.m)], [a.k], list(a.T)), a.csv)
    return OK


def main(argv: list[str] | None = None) -> int:
    ap = _parser()
    try:
        a = ap.parse_args(argv)
    except SystemExit as e:                     # argparse: --help (0) or a usage error (2)
        return int(e.code or 0)
    # a case run reports only usage errors as status 2; any other failure is a defect and keeps its traceback
    domain = (_Usage,) if a.cmd == "case" else (_Usage, ValueError, ArithmeticError)
    try:
        return {"data": _data, "case": _case, "report": _report, "coord": _coord, "design": _design}[a.cmd](a)
    except domain as e:
        sub = f" {a.sub}" if getattr(a, "sub", None) else ""
        print(f"{PROG} {a.cmd}{sub}: error: {e}", file=sys.stderr)
        return USAGE
