"""Shared machinery of the case studies: context and seeded streams, run log, data loading with
missing-data records, the raw-data guard, provenance, and labelled synthetic stand-ins."""
from __future__ import annotations

import contextlib
import datetime
import importlib
import math
import time
import traceback
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..checks import stable_hash
from ..data.registry import DATASETS, DEFAULT_CACHE, DataMissing

SEEDS = {"reliability": 20261201, "climate": 20261202, "insurance": 20261203, "design": 20261204}
MODULES = {"reliability": "cs1_reliability", "climate": "cs2_climate", "insurance": "cs3_insurance",
           "design": "cs4_design"}


@dataclass
class CaseContext:
    out: Path
    cache: Path
    seed: int
    quick: bool
    synthetic: bool

    def rng(self, section):
        """Generator of a named section: SeedSequence(seed, spawn_key=(stable_hash(section),))."""
        return np.random.default_rng(np.random.SeedSequence(self.seed, spawn_key=(stable_hash(section),)))

    def size(self, full, quick):
        return quick if self.quick else full


@dataclass
class CaseResult:
    case_id: str
    report: Path
    figures: list
    tables: list
    warnings: list
    missing_required: list
    missing_optional: list
    seconds: float


class RunLog:
    """Warnings, missing data sets, refit failures and timings, written to run_log.txt."""

    def __init__(self):
        self.lines = []
        self.timings = []
        self.warnings = []
        self.reductions = []

    def note(self, msg):
        self.lines.append(msg)

    def warn(self, msg):
        self.warnings.append(msg)
        self.lines.append("warning: " + msg)

    @contextlib.contextmanager
    def timed(self, section):
        t0 = time.perf_counter()
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            try:
                yield
            finally:
                seen = set()
                for x in w:
                    key = (x.category.__name__, str(x.message)[:160])
                    if key not in seen:
                        seen.add(key)
                        self.warn(f"{section}: {x.category.__name__}: {str(x.message)[:160]}")
        self.timings.append((section, time.perf_counter() - t0))

    def write(self, path):
        txt = ["# run log", ""] + self.lines + ["", "# timings (s)"] + [f"{s}: {v:.2f}" for s, v in self.timings]
        Path(path).write_bytes(("\n".join(txt) + "\n").encode("utf-8"))


# ------------------------------------------------------------------ synthetic stand-ins (labelled)
def _synthetic(dataset_id, rng):
    import pandas as pd
    if dataset_id == "glass_fibres":
        return pd.DataFrame({"strength": np.round(1.6 * rng.weibull(5.5, 63), 2)})
    if dataset_id == "venice":
        rows = []
        for i, y in enumerate(range(1887, 2012)):
            z = np.sort(70 + 0.25 * i + 12 * rng.gumbel(size=40))[::-1][:10]
            rows += [(y, r + 1, float(np.round(v))) for r, v in enumerate(z)]
        return pd.DataFrame(rows, columns=["year", "rank", "sea_level_cm"])
    if dataset_id == "fort_collins_precip":
        d = np.arange(np.datetime64("1900-01-01"), np.datetime64("2000-01-01"))
        wet = rng.random(d.size) < 0.2
        prec = np.where(wet, np.round(rng.gamma(0.7, 0.5, d.size), 2), 0.0)
        y = d.astype("datetime64[Y]").astype(int) + 1970
        mo = d.astype("datetime64[M]").astype(int) % 12 + 1
        dd = (d - d.astype("datetime64[M]")).astype(int) + 1
        return pd.DataFrame({"year": y, "month": mo, "day": dd, "prec_in": prec})
    if dataset_id == "danish_fire":
        days = np.sort(rng.integers(0, 4018, 2167))
        dates = (np.datetime64("1980-01-01") + days.astype("timedelta64[D]")).astype(str)
        return pd.DataFrame({"date": dates, "loss_mdkk": 1.0 + rng.pareto(1.6, 2167) * 1.5})
    if dataset_id == "secura":
        return pd.DataFrame({"year": np.sort(rng.integers(1988, 2002, 371)),
                             "size_eur": 1.2e6 + np.round(6e5 * rng.pareto(3.0, 371) * 2.0)})
    return None


def load_dataset(ctx, dataset_id, log, report):
    """The processed table, or None with the reason recorded in the report and the run log."""
    spec = DATASETS[dataset_id]
    if ctx.synthetic:
        df = _synthetic(dataset_id, ctx.rng(f"synthetic:{dataset_id}"))
        if df is None:
            report.missing(dataset_id, "not generated in a synthetic run", spec.required)
            log.note(f"missing {dataset_id}: not generated in a synthetic run")
        return df
    from ..data.fetch import load
    try:
        return load(dataset_id, ctx.cache)
    except DataMissing as e:
        report.missing(dataset_id, str(e), spec.required)
        log.note(f"missing {dataset_id}: {e}")
        return None


def guard_for(frames, conversions=()):
    """RawGuard over the protected columns of every loaded data set, plus declared transforms of them
    (unit conversions, excesses over thresholds), given as (name, array) pairs."""
    from ..report import RawGuard
    arrays = {}
    for did, df in frames.items():
        if df is None:
            continue
        for col in DATASETS[did].variables:
            if col in df.columns:
                arrays[f"{did}:{col}"] = np.asarray(df[col], dtype=float)
    for name, arr in conversions:
        arrays[name] = np.asarray(arr, dtype=float)
    return RawGuard(arrays)


def provenance_rows(ctx, case_id, datasets, fixed, log, start, end):
    from ..data.provenance import environment_rows, read_manifest
    rows = environment_rows()
    man = {r.dataset_id: r for r in read_manifest(ctx.cache) if r.authority} if not ctx.synthetic else {}
    for did in datasets:
        if ctx.synthetic:
            rows.append((f"data:{did}", "synthetic"))
        elif did in man:
            rows.append((f"data:{did}", f"sha256 {man[did].sha256} ({man[did].file}, {man[did].version_or_end})"))
        else:
            rows.append((f"data:{did}", "missing: not in the manifest or the cache"))
    rows += [("root_seed", ctx.seed), ("mode", "quick" if ctx.quick else "full"),
             ("data", "synthetic" if ctx.synthetic else "real")]
    rows += [(f"fixed:{k}", v) for k, v in fixed.items()]
    rows += [("reduction", r) for r in log.reductions]
    rows += [("start_utc", start), ("end_utc", end)]
    return rows


def now_utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def run_case(case_id, out=None, cache=DEFAULT_CACHE, seed=None, quick=False, synthetic=False):
    """Runs one case study into out/<case_id>/."""
    if case_id not in MODULES:
        raise ValueError(f"unknown case {case_id!r}; known: {sorted(MODULES)}")
    out = Path(out) if out is not None else Path(DEFAULT_CACHE).parent.parent / "results" / "apps"
    ctx = CaseContext(out=out / case_id, cache=Path(cache), seed=SEEDS[case_id] if seed is None else int(seed),
                      quick=quick, synthetic=synthetic)
    ctx.out.mkdir(parents=True, exist_ok=True)
    mod = importlib.import_module(f".{MODULES[case_id]}", __package__)
    return mod.run(ctx)


CASES = {cid: (lambda ctx, _m=m: importlib.import_module(f".{_m}", __package__).run(ctx)) for cid, m in MODULES.items()}
