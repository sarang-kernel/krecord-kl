"""Case study 2, `climate`: primary gate, fixed-level probabilities, return levels and record-breaking
probabilities for annual maxima of precipitation, sea level, temperature and river discharge.

Quick mode: permutations 999 instead of 9999; jitterings 20 (200); GEV bootstrap 99 (999); spacing-test
null 19 (199); Venice J-largest bootstrap 19 (199); power study 100 series per slope (1000).
"""
from __future__ import annotations

import math
import time

import numpy as np
from matplotlib.ticker import MaxNLocator
from scipy import stats

from ..checks import (NullCache, gate, lag1_rank_test, mann_kendall_test, matched_parents, record_count_test,
                      record_trend_test, spacing_test, tie_sensitivity, tie_summary)
from ..coords import coord_from_fit, coord_from_sample
from ..extremes import (annual_maxima, record_break_interval, record_break_probability, return_level,
                        return_level_profile_interval,
                        return_level_interval, true_exceedance_at_estimate)
from ..fitting import bootstrap_fits, fit_from_records, fit_parent, fit_rlargest_gev, rlargest_location
from ..sequences import expected_record_count, extract_k_records, record_count_pmf
from ..studies import power_study
from ..transforms import conditioning_probability, measure_from_coord, measure_value, return_period_measure
from ..report import PALETTE, Report, apply_style, panel_letter, save_figure, write_table
from ..report.style import SERIES as COLOURS
from ..data.registry import DATASETS
from .common import CaseResult, RunLog, guard_for, load_dataset, now_utc, provenance_rows

NPERM = (9999, 999)        # permutations of the gate tests: full mode, quick mode
VENICE_B = (199, 19)       # parametric bootstrap of the Venice r-largest fits: full, quick
SERIES = (
    {"id": "fort_prcp", "label": "Fort Collins precipitation", "dataset": "fort_collins_precip", "unit": "in",
     "levels": (2.0, 3.0), "detail": "daily precipitation, R package extRemes data set Fort"},
    {"id": "venice", "label": "Venice sea level", "dataset": "venice", "unit": "cm", "levels": (140.0, 160.0),
     "detail": "annual maximum (rank 1) of venice2, R package evd"},
    {"id": "fc_tmax", "label": "Fort Collins TMAX", "dataset": "ghcn_daily", "station": "USC00053005", "element": "TMAX",
     "unit": "deg C", "levels": (35.0, 37.0), "detail": "GHCN-Daily USC00053005 TMAX"},
    {"id": "nyc_tmax", "label": "Central Park TMAX", "dataset": "ghcn_daily", "station": "USW00094728", "element": "TMAX",
     "unit": "deg C", "levels": (35.0, 37.0), "detail": "GHCN-Daily USW00094728 TMAX"},
    {"id": "nyc_prcp", "label": "Central Park precipitation", "dataset": "ghcn_daily", "station": "USW00094728",
     "element": "PRCP", "unit": "mm", "levels": (100.0, 150.0), "detail": "GHCN-Daily USW00094728 PRCP"},
    {"id": "potomac", "label": "Potomac discharge", "dataset": "usgs_daily", "unit": "ft3/s", "levels": (100000.0, 200000.0),
     "detail": "USGS-01646500 daily mean discharge, water years (October to September)"},
)
ORDERS = (1, 2, 3)
PAIRS = ((2, 1), (3, 1))
T_VALUES = (10, 50, 100)
HORIZONS = (10, 30)
POWER = {"N": 100, "slopes": tuple(np.linspace(0.0, 0.02, 6)), "k": (1, 2, 3)}
VENICE_J = (1, 2, 3)
VENICE_YEAR = 2011
MATCH = {"series": "fort_prcp", "level": 3.0, "fallback": 2.0, "lognormal_sigma": 0.5}
FIXED = {"levels": "Fort Collins 2.0 3.0 in; Venice 140 160 cm; TMAX 35 37 deg C; Central Park PRCP 100 150 mm; "
                   "Potomac 100000 200000 ft3/s", "return periods": "10 50 100", "horizons": "10 30 years",
         "orders": "k = 1 2 3; pairs (2,1) (3,1); Venice J = 1 2 3",
         "power study": "N = 100, slopes 0 to 0.02 SD per year in 6 steps, Gumbel noise",
         "matched parents": "GEV (fitted xi, sigma), Gumbel (fitted sigma), lognormal sigma = 0.5 at Fort Collins 3.0 in",
         "gate": "G1 and G2, Holm at 0.05", "level": 0.95}
GATE_TEXT = "gate rejected"
NAMES = {"gev": "GEV", "gumbel": "Gumbel", "lognormal": "lognormal"}


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def _extract(spec, df):
    """years, annual maxima, dropped years, and (Venice) the per-year top values."""
    top = None
    if spec["dataset"] == "fort_collins_precip":
        d = np.array([f"{int(y):04d}-{int(m):02d}-{int(dd):02d}" for y, m, dd in zip(df["year"], df["month"], df["day"])],
                     dtype="datetime64[D]")
        yrs, mx, _, dropped = annual_maxima(d, np.asarray(df["prec_in"], dtype=float), 0.9, return_dropped=True)
    elif spec["dataset"] == "venice":
        yy = np.asarray(df["year"], dtype=int)
        v = np.asarray(df["sea_level_cm"], dtype=float)
        yrs = np.unique(yy)
        top = [np.sort(v[yy == y])[::-1] for y in yrs]
        mx = np.array([z[0] for z in top])
        dropped = []
    elif spec["dataset"] == "ghcn_daily":
        sel = (df["station"] == spec["station"]) & (df["element"] == spec["element"])
        yrs, mx, _, dropped = annual_maxima(np.asarray(df.loc[sel, "date"], dtype="datetime64[D]"),
                                            np.asarray(df.loc[sel, "value"], dtype=float), 0.9, return_dropped=True)
    else:
        yrs, mx, _, dropped = annual_maxima(np.asarray(df["date"], dtype="datetime64[D]"),
                                            np.asarray(df["discharge_cfs"], dtype=float), 0.9, year_start_month=10,
                                            return_dropped=True)
    return np.asarray(yrs, dtype=int), np.asarray(mx, dtype=float), list(dropped), top


def _grid_note(x, unit):
    """A note when maxima in deg C lie on the whole-degree Fahrenheit grid (converted values, steps of 5/9 deg C),
    so that the measured resolution, the smallest gap, understates the grid (review finding N31)."""
    if "C" not in unit or x.size == 0:
        return ""
    f = np.asarray(x, dtype=float) * 1.8 + 32.0
    on = float(np.mean(np.abs(f - np.round(f)) <= 0.09))
    return "values lie on the whole-degree Fahrenheit grid converted to deg C (steps of 5/9 deg C)" if on >= 0.99 else ""


def _gev_fbar(rows, r_):
    """F-bar(t) of the GEV row that matches the Clopper-Pearson row r_."""
    hit = [g for g in rows if g["series"] == r_["series"] and g["t"] == r_["t"] and g["k"] == r_["k"]
           and g["n"] == r_["n"] and g["m"] == r_["m"] and g["method"].startswith("GEV")]
    return float(hit[0]["F_bar"]) if hit else math.nan


def _analyse(ctx, spec, yrs, x, log, nc):
    sid = spec["id"]
    out = {"spec": spec, "years": yrs, "x": x, "N": x.size, "ties": tie_summary(x)}
    Bg = ctx.size(*NPERM)
    with log.timed(f"{sid}: gate"):
        g = gate(x, time=yrs.astype(float), B=Bg, rng=ctx.rng(f"{sid}:gate"), cache=nc)
        out["gate"] = g
        jit = {}
        if out["ties"]["tied"] > 0:
            gj = ctx.rng(f"{sid}:jitter")
            nJ = ctx.size(200, 20)
            jit["G1"] = tie_sensitivity(lambda z: mann_kendall_test(z, time=yrs.astype(float), B=Bg, rng=gj, cache=nc), x,
                                        B=nJ, rng=gj)
            jit["G2"] = tie_sensitivity(lambda z: lag1_rank_test(z, B=Bg, rng=gj, cache=nc), x, B=nJ, rng=gj)
        out["jitter"] = jit
    with log.timed(f"{sid}: record statistics"):
        rec = []
        for k in ORDERS:
            for kind in ("upper", "lower"):
                for direction in ("forward", "backward"):
                    rec.append(record_count_test(x, k, kind, direction, B=Bg, rng=ctx.rng(f"{sid}:rc:{k}:{kind}:{direction}"),
                                                 cache=nc))
            rec.append(record_trend_test(x, k, B=Bg, rng=ctx.rng(f"{sid}:rt:{k}"), cache=nc))
        out["records"] = rec
    with log.timed(f"{sid}: GEV fit and bootstrap"):
        m = fit_parent(x, "gev")
        fits = bootstrap_fits(m, ctx.size(999, 99), rng=ctx.rng(f"{sid}:gev bootstrap"))
        if fits.n_failed:
            log.warn(f"{sid}: {fits.n_failed} of {fits.n_requested} GEV refits failed")
        out["gev"], out["fits"] = m, fits
        seq = extract_k_records(x, 1)
        out["seq"] = seq
        out["spacing"] = spacing_test(seq, m, B=ctx.size(199, 19), rng=ctx.rng(f"{sid}:spacing"))
        out["gumbel"] = fit_parent(x, "gumbel")
        if len(seq) >= 5:
            out["gumbel_records"] = fit_from_records([seq], "gumbel", use_times=True)
        else:
            out["gumbel_records"] = None
    return out


def _venice(ctx, top, yrs, log, nc):
    rows, models, resid = [], {}, {}
    Bv = ctx.size(*VENICE_B)
    for trend in (False, True):
        for J in VENICE_J:
            with log.timed(f"venice: r-largest J={J} trend={trend}"):
                m = fit_rlargest_gev(top, J, trend=trend, years=yrs)
                b = bootstrap_fits(m, Bv, rng=ctx.rng(f"venice:rlargest:{J}:{trend}"))
                t100 = return_level(m.parent, 100)
                reps = np.array([return_level(r.parent, 100) for r in b.replicates])
                lo, hi = (np.quantile(reps, [0.025, 0.975], method="inverted_cdf") if reps.size else (math.nan, math.nan))
                row = {"J": J, "trend": "linear in location" if trend else "none", "mu0": m.params["mu0"],
                       "mu0_se": (m.se or {}).get("mu0", math.nan), "mu1_per_year": m.params["mu1"],
                       "mu1_se": (m.se or {}).get("mu1", math.nan), "sigma": m.params["sigma"],
                       "sigma_se": (m.se or {}).get("sigma", math.nan), "xi": m.params["xi"],
                       "xi_se": (m.se or {}).get("xi", math.nan), "loglik": m.loglik, "converged": m.converged,
                       "t100_2011": t100, "t100_low": float(lo), "t100_high": float(hi), "t100_width": float(hi - lo),
                       "bootstrap_failed": b.n_failed,
                       # the rule of coords.coord_from_fit (review finding M28)
                       "bootstrap_note": ("unreliable: more than 5 % of refits failed" if b.n_failed > 0.05 * b.n_requested
                                          else "")}
                if trend:
                    mx = np.array([z[0] for z in top])
                    mu_y = np.array([rlargest_location(m, y) for y in yrs])
                    w = (mx - mu_y) / m.params["sigma"]
                    xi = m.params["xi"]
                    z = w if abs(xi) < 1e-6 else np.log1p(xi * w) / xi
                    gr = gate(z, time=yrs.astype(float), B=ctx.size(*NPERM), rng=ctx.rng(f"venice:residual gate:{J}"),
                              cache=nc)
                    resid[J] = gr
                    row["residual_gate"] = gr.verdict
                    row["residual_G1_p_adj"] = gr.adjusted[0]
                    row["residual_G2_p_adj"] = gr.adjusted[1] if len(gr.adjusted) > 1 else math.nan
                rows.append(row)
                models[(J, trend)] = m
    return rows, models, resid


def _safe_measure(c, n, m):
    try:
        return measure_from_coord(c, n, m)
    except Exception:
        return None


def run(ctx):
    t_start = time.perf_counter()
    start = now_utc()
    log = RunLog()
    rep = Report("climate", "Case study 2: record extremes in climate and hydrology", ["upper"], ctx.synthetic).bind(ctx.out)
    T, Fd = ctx.out / "tables", ctx.out / "figures"
    dsets = sorted({s["dataset"] for s in SERIES})
    frames = {d: load_dataset(ctx, d, log, rep) for d in dsets}
    guard = guard_for(frames)
    rep.set_guard(guard)   # the report text is checked too (review finding O13)
    apply_style()
    plt = _plt()
    nc = NullCache()
    res, missing_opt = {}, []
    venice_top = None
    for spec in SERIES:
        df = frames.get(spec["dataset"])
        if df is None:
            if not DATASETS[spec["dataset"]].required:
                missing_opt.append(spec["dataset"])
            continue
        yrs, x, dropped, top = _extract(spec, df)
        if x.size < 20:
            log.warn(f"{spec['id']}: only {x.size} annual maxima; skipped")
            continue
        r = _analyse(ctx, spec, yrs, x, log, nc)
        r["dropped"] = dropped
        res[spec["id"]] = r
        if spec["id"] == "venice":
            venice_top = top
    missing_req = [d for d in dsets if frames[d] is None and DATASETS[d].required]
    missing_opt = sorted(set(missing_opt))
    if not res:
        rep.limits_section("No decision: the required data sets are missing.", "Not assessed.", "Not assessed.")
        for s in ("Domain results", "Gates", "Coordinate"):
            rep.section(s, "Not assessed.")
        rep.provenance(provenance_rows(ctx, "climate", dsets, FIXED, log, start, now_utc()))
        p = rep.write()
        log.write(ctx.out / "run_log.txt")
        return CaseResult("climate", p, [], [], log.warnings, missing_req, missing_opt, time.perf_counter() - t_start)
    ok = [sid for sid, r in res.items() if r["gate"].verdict != "rejected"]
    rejected = [sid for sid in res if sid not in ok]
    yexempt = ("first_year", "last_year", "years")

    # ---- Table 2.1 data cards
    rows = []
    for sid, r in res.items():
        sp = r["spec"]
        tz = r["ties"]
        rows.append({"series": sp["label"], "source": sp["detail"], "unit": sp["unit"], "first_year": int(r["years"].min()),
                     "last_year": int(r["years"].max()), "years": int(r["N"]),
                     "dropped_years": " ".join(map(str, r["dropped"])) if r["dropped"] else "none",
                     "tied_maxima": tz["tied"], "distinct_maxima": tz["distinct"], "resolution": tz["resolution"],
                     "licence": DATASETS[sp["dataset"]].terms,
                     "note": "; ".join(p_ for p_ in ({"potomac": "regulation and withdrawals upstream not corrected; all values approved",
                              "fc_tmax": "station moves and inhomogeneities not corrected",
                              "nyc_tmax": "station moves and inhomogeneities not corrected",
                              "nyc_prcp": "station moves and inhomogeneities not corrected"}.get(sid, ""),
                             _grid_note(r["x"], sp["unit"])) if p_)})
    write_table(rows, T / "data_cards.csv", guard=guard, exempt=yexempt + ("resolution", "tied_maxima", "distinct_maxima"))
    rep.table(T / "data_cards.csv", "Data cards: source, first and last year, years dropped for fewer than 90 % valid "
              "days, ties among the annual maxima and their resolution, licence.", template="none", source="data",
              measure="no")

    # ---- Table 2.2 gates
    rows, gates = [], {}
    for sid, r in res.items():
        g = r["gate"]
        gates[r["spec"]["label"]] = g
        for t_, a in zip(g.tests, g.adjusted):
            key = "G1" if t_.name.startswith("G1") else ("G2" if t_.name.startswith("G2") else "")
            j = r["jitter"].get(key)
            rows.append({"series": r["spec"]["label"], "test": t_.name, "statistic": t_.statistic, "p_value": t_.p_value,
                         "holm_adjusted": a, "null": t_.null, "test_rejects": "yes" if a <= g.alpha else "no",
                         "verdict": g.verdict, "jitter_p_min": j["min"] if j else math.nan, "jitter_p_max": j["max"] if j else math.nan,
                         "jitterings": j["B"] if j else 0})
    vrows, vmodels, vres = ([], {}, {})
    if venice_top is not None:
        vrows, vmodels, vres = _venice(ctx, venice_top, res["venice"]["years"], log, nc)
        for J, g in vres.items():
            gates[f"Venice residuals, J = {J} trend fit"] = g
            for t_, a in zip(g.tests, g.adjusted):
                rows.append({"series": f"Venice standardised residuals (J = {J}, trend)", "test": t_.name,
                             "statistic": t_.statistic, "p_value": t_.p_value, "holm_adjusted": a, "null": t_.null,
                             "test_rejects": "yes" if a <= g.alpha else "no", "verdict": g.verdict, "jitter_p_min": math.nan, "jitter_p_max": math.nan, "jitterings": 0})
    write_table(rows, T / "gates.csv", guard=guard, exempt=("jitterings",))
    rep.gates_section(gates, intro=("Primary gate per series: G1 (Mann-Kendall) and G2 (lag-1 rank autocorrelation) "
                                    "with Holm at alpha = 0.05. For tied series the p-values are also shown over "
                                    "random jitterings within the resolution (a sensitivity run only)."))
    rep.table(T / "gates.csv", "G1 and G2 statistics, raw and Holm-adjusted p-values, whether each test rejects at "
              "the Holm-adjusted level (test_rejects), the verdict of the series' family (verdict), and the range of "
              "p-values over jitterings; the Venice standardised residuals of the trend fits follow.",
              template="none", source="data", measure="no", section="Gates")

    # ---- Table 2.3 record statistics
    rows = []
    for sid, r in res.items():
        for t_ in r["records"]:
            rows.append({"series": r["spec"]["label"], "test": t_.name, "k": t_.details.get("k", ""),
                         "statistic": t_.statistic, "expected": t_.details.get("expected", math.nan),
                         "p_value": t_.p_value, "null": t_.null})
        sp_ = r["spacing"]
        rows.append({"series": r["spec"]["label"], "test": "spacing KS (k = 1, GEV)", "k": 1, "statistic": sp_.statistic,
                     "expected": math.nan, "p_value": sp_.p_value, "null": sp_.null})
    write_table(rows, T / "record_statistics.csv", guard=guard, exempt=("k", "statistic"))  # orders and counts
    rep.table(T / "record_statistics.csv", "Descriptive record statistics per series and k: the four Foster-Stuart "
              "counts with their expectations and two-sided p-values (exact for untied series, permutation for "
              "tied), the record trend statistic, and the spacing test of the k = 1 records against the GEV fit.",
              template="none", source="data", measure="no", section="Gates")

    # ---- Table 2.4 fixed levels (Template F)
    rows = []
    for sid, r in res.items():
        sp = r["spec"]
        if sid in rejected:
            rows.append({"series": sp["label"], "note": GATE_TEXT})
            continue
        m, fits, x = r["gev"], r["fits"], r["x"]
        cur = float(x.max())
        for t in sp["levels"]:
            # maxima equal to t make the empirical F-bar(t) a matter of the tie convention (review finding N31):
            # count them and give the range of F-bar(t) over jitterings within the resolution, as case study 1 does
            ties_t = int(np.sum(np.isclose(x, t, rtol=0.0, atol=1e-9)))
            res_ = float(r["ties"]["resolution"]) if np.isfinite(r["ties"]["resolution"]) else 0.0
            if res_ > 0:
                g_ = ctx.rng(f"{sid}:fixed-level jitter:{t}")
                jv = [float(np.mean(x + g_.uniform(-res_ / 2, res_ / 2, x.size) > t)) for _ in range(ctx.size(200, 20))]
                jlo, jhi = min(jv), max(jv)
            else:
                jlo = jhi = math.nan
            brk = {}
            for L in HORIZONS:
                lo, hi = record_break_interval(fits, cur, t, L)
                brk.update({f"break_{L}y": record_break_probability(m.parent, cur, t, L), f"break_{L}y_low": lo,
                            f"break_{L}y_high": hi})
            for k in ORDERS:
                cs = {"Clopper-Pearson (exact)": coord_from_sample(x, t, k, "upper"),
                      "GEV parametric bootstrap": coord_from_fit(m, t, k, "upper", fits=fits)}
                for meth, c in cs.items():
                    empty = not (c.prob > 0 and np.isfinite(c.value))
                    why = "no exceedances" if meth.startswith("Clopper") else "t beyond the fitted upper end-point"
                    for n, mm in PAIRS:
                        me = None if empty else _safe_measure(c, n, mm)
                        rows.append({"series": sp["label"], "t": t, "k": k, "method": meth, "F_bar": c.prob,
                                     "F_bar_low": c.prob_ci[0], "F_bar_high": c.prob_ci[1], "s": c.value,
                                     "s_low": c.ci_low, "s_high": c.ci_high, "n": n, "m": mm,
                                     "measure": me.value if me else math.nan,
                                     "measure_low": me.ci_low if me else math.nan,
                                     "measure_high": me.ci_high if me else math.nan,
                                     "cond_prob_n": me.cond_prob_n if me else math.nan,
                                     "cond_prob_m": me.cond_prob_m if me else math.nan, **brk,
                                     "ties_at_t": ties_t,
                                     "F_bar_ge": float(np.mean(x >= t - 1e-9)) if meth.startswith("Clopper") else math.nan,
                                     "F_bar_jitter_low": jlo if meth.startswith("Clopper") else math.nan,
                                     "F_bar_jitter_high": jhi if meth.startswith("Clopper") else math.nan,
                                     "note": "" if me else (why if empty else "measure not computable")})
    fixed_rows = rows
    write_table(rows, T / "fixed_levels.csv", guard=guard,
                exempt=("t", "k", "n", "m", "F_bar", "F_bar_low", "F_bar_high", "ties_at_t", "F_bar_ge", "F_bar_jitter_low",
                        "F_bar_jitter_high") + tuple(
                    f"break_{L}y{e}" for L in HORIZONS for e in ("", "_low", "_high")))  # probabilities: j/N, 0 at no exceedances
    rep.table(T / "fixed_levels.csv", "At each level t fixed before the data were fetched and each order k: F-bar(t) "
              "(Clopper-Pearson, exact; GEV parametric bootstrap, approximate), s = -k ln F-bar(t), the measure "
              "D_{n,m}(s) with its end-point interval and the conditioning probabilities P(U_n > s) and P(U_m > s); "
              "and the probability that the current record is broken by a value above t within 10 and 30 years, "
              "1 - F(max(t, record))^L, with its approximate (parametric percentile bootstrap) interval; ties_at_t, "
              "the number of annual maxima equal to t, F_bar_ge, the empirical F-bar(t) when maxima equal to t count "
              "as exceedances (F_bar is the share above t), and F_bar_jitter_low and F_bar_jitter_high, the range "
              "of the empirical F-bar(t) over random jitterings within the resolution (review findings N31, M40). A "
              "series "
              "whose gate rejects has one row, 'gate rejected'.", template="F", source="data", measure="yes",
              section="Coordinate")
    tied_lv = [r_ for r_ in rows if r_.get("ties_at_t") and r_["method"].startswith("Clopper") and r_["k"] == 1
               and (r_["n"], r_["m"]) == PAIRS[0]]
    if tied_lv:
        rep.section("Coordinate", " ".join(
            f"{r_['series']}, t = {r_['t']:g}: {r_['ties_at_t']} annual "
            f"{'maximum equals' if r_['ties_at_t'] == 1 else 'maxima equal'} t, so the empirical F-bar(t) "
            f"depends on the tie convention: {r_['F_bar']:.3f} with x > t and {r_['F_bar_ge']:.3f} with x >= t; "
            f"between {r_['F_bar_jitter_low']:.3f} and {r_['F_bar_jitter_high']:.3f} over {ctx.size(200, 20)} "
            f"jitterings within the resolution (GEV: {_gev_fbar(rows, r_):.3f})."
            for r_ in tied_lv))

    # ---- Table 2.5 return levels (Template D)
    rows = []
    for sid, r in res.items():
        sp = r["spec"]
        if sid in rejected:
            rows.append({"series": sp["label"], "note": GATE_TEXT})
            continue
        m, fits = r["gev"], r["fits"]
        for T_ in T_VALUES:
            lo, hi = return_level_interval(fits, T_)
            try:                                                           # optional item O2
                plo, phi = return_level_profile_interval(r["x"], m, T_)
                pnote = ""
            except (ValueError, RuntimeError) as e:                        # xi-hat <= -1, or no feasible start
                plo = phi = math.nan
                pnote = f"; no profile interval ({e})"
                log.warn(f"{sid}: no profile interval at T = {T_}: {e}")
            te = np.asarray(true_exceedance_at_estimate(m, fits, T_), dtype=float)
            q = np.quantile(te, [0.05, 0.5, 0.95], method="inverted_cdf") if te.size else [math.nan] * 3
            for k in ORDERS:
                for n, mm in PAIRS:
                    s = k * math.log(T_)
                    rows.append({"series": sp["label"], "T": T_, "t_hat": return_level(m.parent, T_), "t_low": lo,
                                 "t_high": hi, "t_profile_low": plo, "t_profile_high": phi, "k": k, "n": n, "m": mm, "s": s,
                                 "measure_data_free": return_period_measure(n, mm, k, T_),
                                 "cond_prob_n": conditioning_probability(n, s, "upper"),
                                 "cond_prob_m": conditioning_probability(mm, s, "upper"), "nominal_exceedance": 1 / T_,
                                 "true_exceedance_q05": q[0], "true_exceedance_q50": q[1], "true_exceedance_q95": q[2],
                                 "bootstrap_B": fits.n_requested, "bootstrap_failed": fits.n_failed,
                                 "note": "approximate (parametric percentile bootstrap)" + pnote})
    write_table(rows, T / "return_levels.csv", guard=guard,
                exempt=("T", "k", "n", "m", "nominal_exceedance", "bootstrap_B", "bootstrap_failed"))
    rep.table(T / "return_levels.csv", "GEV T-year levels t-hat_T with approximate (parametric percentile bootstrap) "
              "intervals; the measure at the T-year level, D_{n,m}(k ln T), which is the same for every data set; and "
              "the 5 %, 50 % and 95 % points of the true exceedance probability at the estimated level (nominal 1/T); "
              "the 95 % profile-likelihood interval of the level (t_profile_low, t_profile_high; Coles 2001, section "
              "3.3.3), beside the bootstrap interval (an infinite end: the deviance stays below the chi-squared "
              "point over the whole search range); "
              "and the number of the B GEV refits that failed or did not converge, which are excluded. "
              "A series whose gate rejects has one row, 'gate rejected'.", template="D", source="data", measure="yes")

    # ---- Table 2.6 Venice r-largest
    if vrows:
        write_table(vrows, T / "venice_rlargest.csv", guard=guard, exempt=("J", "converged", "bootstrap_failed"))
        rep.table(T / "venice_rlargest.csv", "Venice r-largest GEV fits (J = 1, 2, 3; without and with a linear trend "
                  "in location): parameters with observed-information standard errors, log-likelihood, the 2011 "
                  "100-year level t_100 with its approximate (parametric percentile bootstrap) interval and width, and "
                  "the gate on the standardised residuals of the trend fits.", template="none", source="data",
                  measure="no")

    # ---- Table 2.7 records-only fit
    rows = []
    for sid, r in res.items():
        sp = r["spec"]
        lab = GATE_TEXT + ": comparison of records-only and full-series fits only" if sid in rejected else ""
        g, gr = r["gumbel"], r["gumbel_records"]
        rows.append({"series": sp["label"], "fit": "Gumbel, full series", "values_used": r["N"], "loc": g.params["loc"],
                     "loc_se": (g.se or {}).get("loc", math.nan), "sigma": g.params["sigma"],
                     "sigma_se": (g.se or {}).get("sigma", math.nan),
                     "t100": math.nan if lab else return_level(g.parent, 100), "converged": g.converged, "note": lab})
        if gr is None:
            rows.append({"series": sp["label"], "fit": "Gumbel, k = 1 records with times", "values_used": len(r["seq"]),
                         "note": "skipped: fewer than 5 records"})
        else:
            rows.append({"series": sp["label"], "fit": "Gumbel, k = 1 records with times", "values_used": len(r["seq"]),
                         "loc": gr.params["loc"], "loc_se": (gr.se or {}).get("loc", math.nan),
                         "sigma": gr.params["sigma"], "sigma_se": (gr.se or {}).get("sigma", math.nan),
                         "t100": math.nan if lab else return_level(gr.parent, 100), "converged": gr.converged,
                         "note": lab})
    write_table(rows, T / "records_only_fit.csv", guard=guard, exempt=("values_used", "converged"))
    rep.table(T / "records_only_fit.csv", "Gumbel fitted from the k = 1 records with their times (the survivor-count "
              "likelihood, correct for a fixed-length series) against the Gumbel fit to the full series: parameters "
              "with observed-information standard errors and the 100-year level; what records alone lose.",
              template="none", source="data", measure="no")

    with log.timed("power study"):
        power = power_study(POWER["N"], POWER["slopes"], ctx.size(1000, 100), POWER["k"], rng=ctx.rng("power study"),
                            cache=nc)
    with log.timed("figures"):
        _figures(ctx, rep, res, rejected, power, vrows, vmodels, venice_top, guard, plt, Fd)
    _text(rep, res, ok, rejected, vrows, power, fixed_rows)
    rep.provenance(provenance_rows(ctx, "climate", dsets, FIXED, log, start, now_utc()))
    path = rep.write()
    log.write(ctx.out / "run_log.txt")
    return CaseResult(case_id="climate", report=path, figures=[f["name"] for f in rep.figures],
                      tables=[t["name"] for t in rep.tables], warnings=log.warnings, missing_required=missing_req,
                      missing_optional=missing_opt, seconds=time.perf_counter() - t_start)


def _cum_records(X):
    X = np.atleast_2d(X)
    M = np.maximum.accumulate(X, axis=1)
    rec = np.ones(X.shape, dtype=bool)
    rec[:, 1:] = X[:, 1:] > M[:, :-1]
    return np.cumsum(rec, axis=1)


def _band(x, B, rng):
    N = x.size
    if tie_summary(x)["tied"] == 0:
        lo, hi = np.empty(N), np.empty(N)
        for j in range(1, N + 1):
            cdf = np.cumsum(record_count_pmf(j, 1))
            lo[j - 1] = np.searchsorted(cdf, 0.025 - 1e-12)
            hi[j - 1] = np.searchsorted(cdf, 0.975 - 1e-12)
        exp_ = np.cumsum(1.0 / np.arange(1, N + 1))
        return exp_, lo, hi, "exact"
    P = np.vstack([rng.permutation(x) for _ in range(int(B))])
    C = _cum_records(P)
    return C.mean(axis=0), np.quantile(C, 0.025, axis=0, method="inverted_cdf"), \
        np.quantile(C, 0.975, axis=0, method="inverted_cdf"), "permutation"


def _grid(n):
    nc = min(3, n)
    return (n + nc - 1) // nc, nc


def _figures(ctx, rep, res, rejected, power, vrows, vmodels, venice_top, guard, plt, Fd):
    ids = list(res)
    nr, ncl = _grid(len(ids))
    # Figure 2.1 record counts
    fig, axs = plt.subplots(nr, ncl, figsize=(7.0, 2.3 * nr), constrained_layout=True, squeeze=False)
    dat = {}
    for i, sid in enumerate(ids):
        ax = axs.flat[i]
        r = res[sid]
        x = r["x"]
        j = np.arange(1, x.size + 1)
        e, lo, hi, kind = _band(x, ctx.size(999, 199), ctx.rng(f"{sid}:record band"))
        cf, cb = _cum_records(x)[0], _cum_records(x[::-1])[0]
        ax.fill_between(j, lo, hi, color=PALETTE["grey"], alpha=0.25, lw=0, step="post")
        ax.plot(j, e, "--", color=PALETTE["grey"], lw=0.8)
        ax.step(j, cf, where="post", color=PALETTE["blue"], label="forward")
        ax.step(j, cb, where="post", color=PALETTE["orange"], label="backward")
        ax.set_title(f"{r['spec']['label']}\n{cf[-1]} fwd, {cb[-1]} bwd; expected {e[-1]:.2g}")
        ax.set_xlabel("years read")
        ax.set_ylabel("upper records")
        panel_letter(ax, "abcdef"[i])
        dat.update({f"{sid}_years_read": j, f"{sid}_forward": cf, f"{sid}_backward": cb, f"{sid}_expected": e,
                    f"{sid}_band_low": lo, f"{sid}_band_high": hi})
    for ax in list(axs.flat)[len(ids):]:
        ax.axis("off")
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    fig.legend(handles=[Line2D([], [], color=PALETTE["blue"], label="forward"),
                        Line2D([], [], color=PALETTE["orange"], label="backward"),
                        Line2D([], [], color=PALETTE["grey"], ls="--", lw=0.8, label="null expectation"),
                        Patch(color=PALETTE["grey"], alpha=0.25, label="95 % null band")],
               loc="outside lower center", ncol=4, fontsize=6, frameon=False)
    save_figure(fig, Fd / "record_counts.png", dat, guard=guard,
                exempt=tuple(k for k in dat if not k.endswith("expected")))  # integer counts and indices
    plt.close(fig)
    rep.figure(Fd / "record_counts.png", "Cumulative number of upper records against the number of years read, forward "
               "from the first year and backward from the last, with the 95 % null band (exact for untied series, "
               "permutation for tied) and its expectation (dashed).", section="Gates")
    # Figure 2.2 power
    fig, ax = plt.subplots(figsize=(3.6, 2.8), constrained_layout=True)
    slopes = np.array(POWER["slopes"])
    dat = {"slope": slopes}
    best = 0.0
    for test, col, ls in (("G1", "black", "-"), ("record count", PALETTE["blue"], None), ("record trend", PALETTE["orange"], None)):
        for k in ((None,) if test == "G1" else POWER["k"]):
            pw = np.array([w["power"] for w in power if w["test"] == test and w["k"] == k])
            se = np.array([w["se"] for w in power if w["test"] == test and w["k"] == k])
            style = ls or {1: "-", 2: "--", 3: ":"}[k]
            lab = "G1 (Mann-Kendall)" if test == "G1" else f"{test}, k = {k}"
            ax.errorbar(slopes, pw, yerr=2 * se, color=col if test != "G1" else "black", ls=style, marker="o", ms=2.5,
                        lw=1, capsize=1.5, label=lab)
            key = "G1" if test == "G1" else f"{test.replace(' ', '_')}_k{k}"
            dat[f"power_{key}"], dat[f"se_{key}"] = pw, se
            if test != "G1":
                best = max(best, pw[-1])
    g1 = dat["power_G1"][-1]
    ax.set_xlabel("trend (standard deviations per year)")
    ax.set_ylabel("rejection rate at 0.05")
    ax.set_title(f"At {slopes[-1]:g} SD/yr: G1 {g1:.2f}, best record test {best:.2f}")
    ax.legend(loc="upper left", fontsize=5.5)
    save_figure(fig, Fd / "trend_power.png", dat, guard=guard, exempt=tuple(dat))  # simulation only, no data
    plt.close(fig)
    rep.figure(Fd / "trend_power.png", f"Power against a linear trend (N = {POWER['N']}, Gumbel noise, "
               f"{ctx.size(1000, 100)} series per slope) of G1, the upper forward record-count test and the record trend "
               "test, k = 1, 2, 3; bars are two Monte Carlo standard errors.", section="Gates")
    # Figure 2.3 record break
    fig, axs = plt.subplots(nr, ncl, figsize=(7.0, 2.3 * nr), constrained_layout=True, squeeze=False)
    dat = {}
    for i, sid in enumerate(ids):
        ax = axs.flat[i]
        r = res[sid]
        sp = r["spec"]
        panel_letter(ax, "abcdef"[i])
        if sid in rejected:
            ax.text(0.5, 0.5, f"{sp['label']}:\n{GATE_TEXT}", ha="center", va="center", transform=ax.transAxes)
            ax.set_axis_off()
            continue
        cur = float(r["x"].max())
        tg = np.linspace(0.8 * min(sp["levels"]), 1.4 * max(max(sp["levels"]), cur), 120)
        dat[f"{sid}_t"] = tg
        for L, col in zip(HORIZONS, (PALETTE["blue"], PALETTE["orange"])):
            p = 1.0 - np.asarray(r["gev"].parent.cdf(np.maximum(tg, cur)), dtype=float) ** L
            R = np.vstack([1.0 - np.asarray(f.parent.cdf(np.maximum(tg, cur)), dtype=float) ** L
                           for f in r["fits"].replicates])
            lo, hi = np.quantile(R, [0.025, 0.975], axis=0, method="inverted_cdf")
            ax.fill_between(tg, lo, hi, color=col, alpha=0.2, lw=0)
            ax.plot(tg, p, color=col, label=f"L = {L} years")
            dat.update({f"{sid}_p_{L}": p, f"{sid}_low_{L}": lo, f"{sid}_high_{L}": hi})
        for t in sp["levels"]:
            ax.axvline(t, color=PALETTE["grey"], ls=":", lw=0.8)
        p30 = dat[f"{sid}_p_30"][0]
        ax.set_title(f"{sp['label']}\nP(broken within 30 yr) = {p30:.2g}")
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.set_xlabel(f"t ({sp['unit']})")
        ax.set_ylabel("P(record broken above t)")
        if i == 0:
            ax.legend(loc="upper right", fontsize=6)
    for ax in list(axs.flat)[len(ids):]:
        ax.axis("off")
    save_figure(fig, Fd / "record_break.png", dat, guard=guard)  # every column checked (review round 3; 0 and 1 are never match targets)
    plt.close(fig)
    rep.figure(Fd / "record_break.png", "Probability that the current record is broken by an annual maximum above t "
               "within L = 10 and 30 years, 1 - F(max(t, record))^L, from the GEV fit with its approximate (parametric "
               "percentile bootstrap) band; dotted lines mark the fixed levels. A series whose gate rejects shows "
               "'gate rejected'.")
    # Figure 2.4 Venice
    if vrows and venice_top is not None:
        r = res["venice"]
        yrs = r["years"]
        fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8), constrained_layout=True)
        axs[0].plot(yrs, r["x"], "o", color=PALETTE["grey"], ms=2.5, mfc="none")
        dat = {"year": yrs}
        for J, col in ((1, PALETTE["blue"]), (3, PALETTE["orange"])):
            mu = np.array([rlargest_location(vmodels[(J, True)], y) for y in yrs])
            axs[0].plot(yrs, mu, color=col, label=f"GEV location, J = {J}")
            dat[f"location_J{J}"] = mu
        m3 = vmodels[(3, True)]
        axs[0].set_title(f"Location trend {100 * m3.params['mu1']:.3g} cm per century (J = 3)")
        axs[0].set_xlabel("year")
        axs[0].set_ylabel("annual maximum sea level (cm)")
        axs[0].legend(loc="upper left", fontsize=6)
        for tr, col, off in (("none", PALETTE["grey"], -0.08), ("linear in location", PALETTE["blue"], 0.08)):
            w = [v for v in vrows if v["trend"] == tr]
            Js = np.array([v["J"] for v in w], dtype=float)
            t1 = np.array([v["t100_2011"] for v in w])
            lo = np.array([v["t100_low"] for v in w])
            hi = np.array([v["t100_high"] for v in w])
            axs[1].errorbar(Js + off, t1, yerr=[t1 - lo, hi - t1], fmt="o", color=col, ms=3, capsize=2,
                            label=f"trend: {tr}")
            dat[f"t100_{tr.split()[0]}"], dat[f"low_{tr.split()[0]}"], dat[f"high_{tr.split()[0]}"] = t1, lo, hi
        wt = [v["t100_width"] for v in vrows if v["trend"] != "none"]
        axs[1].set_title(f"Trend fits: 2011 $t_{{100}}$ interval width\n{wt[0]:.3g} cm (J = 1) to {wt[-1]:.3g} cm (J = 3)")
        axs[1].set_xticks(list(VENICE_J))
        axs[1].set_xlabel("J (largest values per year used)")
        axs[1].set_ylabel("2011 100-year level (cm)")
        axs[1].legend(loc="upper right", fontsize=6)
        panel_letter(axs[0], "a")
        panel_letter(axs[1], "b")
        dat["J"] = np.array(VENICE_J)
        save_figure(fig, Fd / "venice.png", {k: v for k, v in dat.items() if k != "J"}, guard=guard, exempt=("year",))
        plt.close(fig)
        rep.figure(Fd / "venice.png", "Venice annual maxima (drawn in the image only; R package evd, GPL-3) with the "
                   "fitted location of the trend models (a), and the 2011 100-year level with its approximate interval "
                   "against J (b).")
    # Figure 2.5 matched parents
    if MATCH["series"] in res and not np.any(res[MATCH["series"]]["x"] > MATCH["fallback"]):
        fig, ax = plt.subplots(figsize=(3.5, 1.5), constrained_layout=True)
        ax.text(0.5, 0.5, "No annual maximum exceeds the fixed levels:\nno matched parents", ha="center", va="center",
                transform=ax.transAxes)
        ax.set_axis_off()
        save_figure(fig, Fd / "matched_parents.png", {"note": np.array([0.0])}, guard=guard, exempt=("note",))
        plt.close(fig)
        rep.figure(Fd / "matched_parents.png", "Not drawn: no annual maximum exceeds the fixed levels.",
                   section="What it cannot do")
    elif MATCH["series"] in res:
        r = res[MATCH["series"]]
        x = r["x"]
        t0 = MATCH["level"] if np.any(x > MATCH["level"]) else MATCH["fallback"]
        p0 = float(np.mean(x > t0))
        g = r["gev"].params
        fam = [("gev", {"xi": g["xi"], "sigma": g["sigma"]}), ("gumbel", {"sigma": g["sigma"]}),
               ("lognormal", {"sigma": MATCH["lognormal_sigma"]})]
        mp_ = matched_parents(t0, p0, fam, kind="upper")
        xs = np.linspace(0.5 * t0, 3.0 * t0, 200)
        fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8), constrained_layout=True)
        dat = {"x": xs}
        rl = {}
        for (name, par), col in zip(mp_, COLOURS):
            sf = np.asarray(par.sf(xs), dtype=float)
            s = -np.log(np.clip(sf, 1e-300, None))
            meas = measure_value(2, 1, s, "upper")
            axs[0].plot(xs, sf, color=col, label=NAMES[name])
            axs[1].plot(xs, meas, color=col, label=NAMES[name])
            rl[name] = return_level(par, 1000)
            axs[0].axvline(rl[name], color=col, ls=":", lw=0.8)
            dat[f"sf_{name}"], dat[f"measure21_{name}"] = sf, np.asarray(meas, dtype=float)
        for ax in axs:
            ax.axvline(t0, color=PALETTE["grey"], ls="--", lw=0.8)
        axs[0].set_yscale("log")
        axs[0].set_xlabel("annual maximum daily precipitation x (in)")
        axs[0].set_ylabel("P(annual maximum > x)")
        axs[0].set_title("1000-year levels (dotted):\n" + ", ".join(f"{NAMES[k_]} {v:.2g}" for k_, v in rl.items()) + " in")
        axs[0].legend(loc="lower left", fontsize=6)
        axs[1].set_xlabel("threshold t (in)")
        axs[1].set_ylabel(r"$D_{2,1}(s)$, $s = -\ln \bar F(t)$ (nats)")
        axs[1].set_title(f"Equal measure at {t0:g} in, different elsewhere")
        panel_letter(axs[0], "a")
        panel_letter(axs[1], "b")
        save_figure(fig, Fd / "matched_parents.png", dat, guard=guard, exempt=("x",))
        plt.close(fig)
        rep.figure(Fd / "matched_parents.png", f"A GEV (fitted xi and sigma), a Gumbel (fitted sigma) and a lognormal "
                   f"(sigma = 0.5) parent matched to the Fort Collins F-bar({t0:g} in) = {p0:.3g}: the measure agrees at "
                   f"{t0:g} in (b), while the 1000-year levels differ (a).", section="What it cannot do")


def _text(rep, res, ok, rejected, vrows, power, fixed_rows):
    dec = []
    for sid, r in res.items():
        g = r["gate"]
        p = ", ".join(f"{t_.name.split()[0]} p_adj = {a:.2g}" for t_, a in zip(g.tests, g.adjusted))
        dec.append(f"{r['spec']['label']}: gate {g.verdict} ({p}).")
    vtxt = ""
    if vrows:
        rv = [v for v in vrows if v["trend"] != "none"]
        nrej = [v["J"] for v in rv if v.get("residual_gate") == "rejected"]
        vtxt = (" Venice: after a linear trend in location the residual gate is "
                + ("not rejected for every J, so the trend model is reported (Table 2.6)." if not nrej else
                   f"rejected for J = {', '.join(map(str, nrej))}; the trend model is reported only where it is not."))
    rep.limits_section(
        decision=("For each series, whether a stationary analysis can be reported. " + " ".join(dec) + vtxt +
                  (" For " + ", ".join(res[s]["spec"]["label"] for s in rejected) + " non-stationarity is the finding; "
                   "no stationary return levels are reported." if rejected else "")),
        adds=(f"At the T-year level the measure is data-free: D_{{3,1}}(ln 100) = {return_period_measure(3, 1, 1, 100):.4g} "
              f"and, for k = 2, D_{{3,1}}(2 ln 100) = {return_period_measure(3, 1, 2, 100):.4g}. At a fixed level it is a "
              "function of F-bar(t) only (Table 2.4). Trend detection comes from G1, not from the measure or the record "
              "counts (Figure 2.2)."),
        cannot=("Parents that agree at one level have the same measure there and different extreme quantiles "
                "(Figure 2.5); a single series gives about ln N + 0.58 records, so record-count tests have little power and record trend tests are less powerful than a rank test "
                "(Figure 2.2) and records-only fits are imprecise (Table 2.7)."))
    lines = []
    for sid in ok:
        r = res[sid]
        sp = r["spec"]
        rl = return_level(r["gev"].parent, 100)
        lo, hi = return_level_interval(r["fits"], 100)
        fr = [w for w in fixed_rows if w["series"] == sp["label"] and w.get("t") == sp["levels"][0]]
        b30 = fr[0]["break_30y"] if fr else math.nan
        lines.append(f"- **{sp['label']}** ({r['N']} years): t-hat_100 = {rl:.4g} {sp['unit']} (approximate interval "
                     f"{lo:.4g} to {hi:.4g}); P(record broken within 30 years) = {b30:.2g}.")
    for sid in rejected:
        lines.append(f"- **{res[sid]['spec']['label']}**: gate rejected; no stationary return levels.")
    rep.section("Domain results", "\n".join(lines))
    rep.section("Coordinate", "Rows marked 'no exceedances' have F-bar(t) = 0 in the sample and no measure.")
