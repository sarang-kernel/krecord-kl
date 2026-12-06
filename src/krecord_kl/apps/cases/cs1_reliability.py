"""Case study 1, `reliability`: glass-fibre strengths, proof loads and record-breaking tests.

Quick mode: experiments per design and size 100 (T1, T2, T5, T3 product limit, T4 count) and 50
(likelihood fits of T3 and T4) instead of 1000 and 500; data bootstrap B = 99 instead of 999.
"""
from __future__ import annotations

import math
import time

import numpy as np
from scipy import special, stats

from ... import D_past, total_kl
from ..checks import matched_parents, tie_summary
from ..coords import coord_from_fit, coord_from_sample
from ..fitting import bootstrap_fits, fit_parent
from ..report import PALETTE, Report, apply_style, panel_letter, save_figure, write_table
from ..report.style import SERIES
from ..studies import simulate_destructive_designs
from ..transforms import measure_from_coord
from .common import CaseResult, RunLog, guard_for, load_dataset, now_utc, provenance_rows

LOADS = (1.0, 1.3)
ORDERS = (1, 2)
PAIRS = ((2, 1), (3, 1))
ANALYTIC_N = (20, 50, 100, 200, 500)
ANALYTIC_R = (2, 5, 10, 20, 50)
SIM_N = (50, 500)
SIM_R = (5, 50)
MULTI_EPS = (0.1, 0.2)        # target relative RMSE of F-hat(t) at every load (review finding N12)
MULTI_K = (2, 5, 10, 20)      # numbers of loads, evenly spaced over [min(LOADS), max(LOADS)]
FIXED = {"proof loads t": "1.0 1.3 (data units)", "orders k": "1 2", "pairs (n,m)": "(2,1) (3,1)",
         "analytic sizes": "T1,T2 N in 20 50 100 200 500; T3-T5 R in 2 5 10 20 50",
         "simulation sizes": "N in 50 500; R in 5 50", "matched families": "weibull c=2, lognormal sigma=1, gamma a=2",
         "level": 0.95}
Z = stats.norm.ppf(0.975)


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def _analytic(parent, pname, t, weib):
    """Expected fibres loaded and destroyed and relative RMSE of F-hat(t) (R1, R9, Weibull information)."""
    F = float(parent.cdf(t))
    u = -math.log(F)
    rows = []
    for N in ANALYTIC_N:
        if weib is not None:
            c, lam = weib
            w = c * math.log(t / lam)
            var = (math.exp(w - math.exp(w))) ** 2 * (1.10866 - 0.51404 * w + 0.60793 * w * w) / N
            rr = math.sqrt(var) / F
        else:
            rr = math.nan
        rows.append(("T1", N, N, N, rr, "Weibull Fisher information" if weib is not None else "misspecified: simulation only"))
        rows.append(("T2", N, N, N * F, math.sqrt((1 - F) / (N * F)), "binomial (R9)"))
    for R in ANALYTIC_R:
        rows.append(("T3", R, R / F, R * (1 + u), math.nan, "simulation only"))
        rows.append(("T4", R, R / F, R * (1 + u), math.sqrt(u / R), "Poisson count (R9)"))
        rows.append(("T5", R, R / F, R, math.sqrt((1 - F) / R), "geometric counts (R9)"))
    return [{"design": d, "parent": pname, "t": t, "size": n, "kind": "analytic", "loaded_mean": lo, "destroyed_mean": de,
             "rel_rmse": rr, "coverage": math.nan, "coverage_se": math.nan, "mean_width": math.nan, "basis": b}
            for d, n, lo, de, rr, b in rows]




def _t1_coef(t, weib):
    """N times the variance of the Weibull MLE of F(t) (SEV inverse Fisher information)."""
    c, lam = weib
    w = c * math.log(t / lam)
    return (math.exp(w - math.exp(w))) ** 2 * (1.10866 - 0.51404 * w + 0.60793 * w * w)


def _multiload(parent, pname, weib):
    """Fibres loaded and destroyed when F is wanted at K loads to a target relative RMSE at each (review
    finding N12), from the large-sample formulas of _analytic (R1, R9): T1 one full test; T2 either a separate
    pass/fail proof test at each load or one proof test to the highest load with the breaking loads recorded;
    T4 record counts from sequences run until the record passes the lowest load (one set of sequences gives
    every load above it); T5 a separate inverse-sampling test at each load. Sizes are rounded up."""
    rows = []
    for K in MULTI_K:
        loads = np.linspace(min(LOADS), max(LOADS), K)
        F = np.array([float(parent.cdf(t)) for t in loads])
        u = -np.log(F)
        for eps in MULTI_EPS:
            e2 = eps * eps
            cand = []
            if weib is not None:
                N = math.ceil(max(_t1_coef(t, weib) / (f * f) for t, f in zip(loads, F)) / e2)
                cand.append(("T1", "one full test", N, N, N, "Weibull Fisher information"))
            Ns = np.ceil((1 - F) / (F * e2))
            cand.append(("T2", "separate pass/fail test at each load", int(Ns.sum()), float(Ns.sum()),
                         float(np.sum(Ns * F)), "binomial (R9)"))
            N1 = int(Ns.max())
            cand.append(("T2", "one test to the highest load, breaking loads recorded", N1, float(N1),
                         float(N1 * F.max()), "binomial (R9)"))
            R = math.ceil(float(u.max()) / e2)
            cand.append(("T4", "record counts, sequences run past the lowest load", R, R / float(F.min()),
                         R * (1 + float(u.max())), "Poisson count (R9)"))
            Rs = np.ceil((1 - F) / e2)
            cand.append(("T5", "separate inverse-sampling test at each load", int(Rs.sum()), float(np.sum(Rs / F)),
                         float(Rs.sum()), "geometric counts (R9)"))
            for d, scheme, size, lo, de, b in cand:
                rows.append({"parent": pname, "n_loads": K, "t_low": float(loads.min()), "t_high": float(loads.max()),
                             "target_rel_rmse": eps, "design": d, "scheme": scheme, "size": size, "loaded_mean": lo,
                             "destroyed_mean": de, "basis": b})
    return rows


def _multiload_sim(ctx, parent, pname, weibull_truth, design_rows, reps_main, reps_ml):
    """Sequences needed by the record-breaking designs that use the record values (review finding M33): T3 with
    the product-limit estimator and, under the fitted Weibull, T3/ML. One set of sequences run past the lowest load
    serves every load above it, so the size does not depend on K; the relative error is largest at the lowest load,
    so the size is the smallest R whose simulated relative RMSE there meets the target. The search starts from the
    simulated R = 50 row of the designs table scaled as 1/sqrt(R); it steps up by half the scaled shortfall until
    the target is met, or down by the scaled margin until it is missed, and then bisects between the largest size
    that missed it and the smallest that met it."""
    t_low = min(LOADS)
    rows = []
    for design in ("T3", "T3/ML") if weibull_truth else ("T3",):
        ref = [r for r in design_rows if r["design"] == design and r["parent"] == pname and r["t"] == t_low
               and r["kind"] == "simulated" and r["size"] == max(SIM_R)]
        if not ref or not np.isfinite(ref[0]["rel_rmse"]):
            continue
        reps = reps_ml if "/ML" in design else reps_main
        for eps in MULTI_EPS:
            g = ctx.rng(f"multiload:{pname}:{design}:{eps}")
            R = max(2, math.ceil((ref[0]["rel_rmse"] * math.sqrt(max(SIM_R)) / eps) ** 2))
            sim = lambda n: simulate_destructive_designs(parent, t_low, [design], {design: (n,)}, reps, rng=g)[0]
            lo_R, run = None, sim(R)
            if run.rel_rmse <= eps:                            # met at once: step down until missed
                for _ in range(15):
                    Rn = max(2, min(R - 1, math.floor(R * (run.rel_rmse / eps) ** 2)))
                    if Rn >= R:
                        break
                    rn = sim(Rn)
                    if rn.rel_rmse <= eps:
                        R, run = Rn, rn
                    else:
                        lo_R = Rn
                        break
            else:                                              # missed: step up until met
                for _ in range(15):
                    lo_R = R
                    R += max(1, math.ceil(R * ((run.rel_rmse / eps) ** 2 - 1) / 2))
                    run = sim(R)
                    if run.rel_rmse <= eps:
                        break
            while lo_R is not None and R - lo_R > 1:          # the step may overshoot: bisect back
                mid = (lo_R + R) // 2
                r_mid = sim(mid)
                if r_mid.rel_rmse <= eps:
                    R, run = mid, r_mid
                else:
                    lo_R = mid
            for K in MULTI_K:
                rows.append({"parent": pname, "n_loads": K, "t_low": t_low, "t_high": max(LOADS),
                             "target_rel_rmse": eps, "design": design,
                             "scheme": "record values, sequences run past the lowest load", "size": R,
                             "loaded_mean": run.loaded_mean, "destroyed_mean": run.destroyed_mean,
                             "basis": f"simulated at the lowest load ({reps} experiments)",
                             "achieved_rel_rmse": run.rel_rmse})
    return rows


def _multiload_text(rows):
    """Computed summary of the multi-load table for the fitted Weibull at the looser target."""
    w = [r for r in rows if r["parent"] == "Weibull fit" and r["target_rel_rmse"] == max(MULTI_EPS)]
    if not w:
        return ""
    def get(K, d, scheme_start):
        return next(r for r in w if r["n_loads"] == K and r["design"] == d and r["scheme"].startswith(scheme_start))
    K0, K1 = min(MULTI_K), max(MULTI_K)
    t4 = [get(K, "T4", "record") for K in MULTI_K]
    sep = [get(K, "T5", "separate") for K in MULTI_K]
    one = get(K0, "T2", "one test")
    beat = [K for K, a, b in zip(MULTI_K, t4, sep) if a["destroyed_mean"] <= b["destroyed_mean"]]
    text = (f"When F is wanted at several loads between {w[0]['t_low']:g} and {w[0]['t_high']:g} to relative RMSE "
            f"{max(MULTI_EPS):g} at each (Table multiload.csv, fitted Weibull), the record-count design T4 destroys "
            f"{t4[0]['destroyed_mean']:.0f} fibres whatever the number of loads, against {sep[0]['destroyed_mean']:.0f} "
            f"for separate inverse-sampling tests at {K0} loads and {sep[-1]['destroyed_mean']:.0f} at {K1}")
    ks = ", ".join(str(K) for K in MULTI_K[:-1]) + f" and {K1}"
    text += (f"; of the numbers of loads examined ({ks}), it destroys no more than they do at "
             + ", ".join(str(K) for K in beat) if beat
             else f"; it destroys more than they do at every number of loads examined ({ks})")
    text += (f". One proof test to the highest load with the breaking loads recorded destroys "
             f"{one['destroyed_mean']:.0f} fibres for any number of loads, "
             f"{'fewer' if one['destroyed_mean'] < t4[0]['destroyed_mean'] else 'no fewer'} than T4")
    t1 = [r for r in w if r["n_loads"] == K0 and r["design"] == "T1"]
    if t1:
        text += f", and a full test analysed with the Weibull model destroys {t1[0]['destroyed_mean']:.0f}"
    text += "."
    # the record-breaking designs that use the record values (review finding M33)
    rv = {r["design"]: r for r in w if r["n_loads"] == K0 and r["design"] in ("T3", "T3/ML")}
    if rv:
        parts = [f"{rv[d]['destroyed_mean']:.0f}{' fibres' if i == 0 else ''} with "
                 f"{'the product-limit estimator (T3)' if d == 'T3' else 'the Weibull record likelihood (T3/ML)'}"
                 for i, d in enumerate(d_ for d_ in ("T3", "T3/ML") if d_ in rv)]
        fewer = all(r["destroyed_mean"] < t4[0]["destroyed_mean"] for r in rv.values())
        text += (" By simulation at the lowest load, record-breaking designs that record the values of the records "
                 f"destroy, for any number of loads, {' and '.join(parts)}: "
                 f"{'fewer than' if fewer else 'not fewer than'} record counts (T4); one ramped proof test destroys "
                 f"{one['destroyed_mean']:.0f}.")
    return text


def _basis(r, reps):
    """Basis column of a simulated design row: the number of experiments and, by cause, the replicates
    excluded; a row with more than 5 % excluded is conditional on success and says so (review finding M32)."""
    text = f"{reps} simulated experiments"
    if r.n_failed:
        text += f"; {r.n_failed} fits raised or did not converge, excluded"
    if r.n_too_few:
        text += f"; {r.n_too_few} with fewer than 5 record values, excluded"
    if (r.n_failed + r.n_too_few) > 0.05 * reps:
        text += "; more than 5 % excluded: the row describes the successful replicates only"
    return text

def _check_text(design_rows):
    """How the simulated rows of the designs table compare with the analytic (large-sample) rows, and the
    coverage of the record likelihood with survivor counts (T3/ML) under each truth; computed, not fixed
    prose. The verdict for the smallest sizes follows the sign of each design's deviation; a design simulated at
    one size only has no smallest size and is left out; the misspecified coverage 'falls to' its value only when
    that value is below every coverage with the Weibull as truth."""
    an = {(r["design"], r["parent"], r["t"], r["size"]): r for r in design_rows if r["kind"] == "analytic"}
    sims = [r for r in design_rows if r["kind"] == "simulated"]
    large, small = [], {}
    for r in sims:
        a = an.get((r["design"], r["parent"], r["t"], r["size"]))
        if a is None or not (np.isfinite(a["rel_rmse"]) and np.isfinite(r["rel_rmse"])):
            continue
        sizes = sorted({q["size"] for q in sims if q["design"] == r["design"]})
        if len(sizes) < 2:
            continue
        dev = r["rel_rmse"] / a["rel_rmse"] - 1.0
        if r["size"] == sizes[0]:
            key = (r["design"], r["size"])
            if key not in small or abs(dev) > abs(small[key]):
                small[key] = dev
        else:
            large.append(dev)

    def label(keys):
        names = [f"{d} ({'N' if d in ('T1', 'T2') else 'R'} = {s})" for d, s in sorted(keys)]
        return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]
    out = []
    if large:
        out.append(f"At the larger simulated sizes the simulated relative RMSEs agree with the analytic large-sample "
                   f"values to within {100 * max(abs(v) for v in large):.0f} %.")
    if small:
        under = {k: v for k, v in small.items() if v > 0.10}
        over = {k: v for k, v in small.items() if v < -0.10}
        close = {k: v for k, v in small.items() if abs(v) <= 0.10}
        parts = []
        # the first clause names its subject; later clauses refer back to it (review finding M36)
        if under:
            parts.append(f"the analytic values understate the simulated RMSE of {label(under)} by up to "
                         f"{100 * max(under.values()):.0f} %")
        if over:
            parts.append(("they overstate it" if parts else "the analytic values overstate the simulated RMSE")
                         + f" for {label(over)} by up to {100 * -min(over.values()):.0f} %")
        if close:
            parts.append(("they agree" if parts else "the analytic and simulated values agree")
                         + f" within {100 * max(abs(v) for v in close.values()):.0f} % for {label(close)}")
        out.append("At the smallest sizes " + "; ".join(parts) + ".")
    text = " ".join(out)
    ml = [r for r in sims if r["design"] == "T3/ML" and np.isfinite(r["coverage"])]
    wb = [r["coverage"] for r in ml if r["parent"] == "Weibull fit"]
    ln = [r for r in ml if r["parent"] != "Weibull fit"]
    if wb:
        text += (f" With the fitted Weibull as truth, the interval of the record likelihood with survivor counts "
                 f"(T3/ML) covers {min(wb):.3g} to {max(wb):.3g}")
        if ln:
            w = min(ln, key=lambda r: r["coverage"])
            verb = "falls to" if w["coverage"] < min(wb) else "is at least"
            text += (f"; with the lognormal as truth the Weibull likelihood is misspecified, and its coverage {verb} "
                     f"{w['coverage']:.3g} at t = {w['t']:g} with {w['size']} sequences")
        text += "."
    return text.strip()


def run(ctx):
    t_start = time.perf_counter()
    start = now_utc()
    log = RunLog()
    rep = Report("reliability", "Case study 1: glass-fibre strength, proof loads and record-breaking tests",
                 ["lower"], ctx.synthetic).bind(ctx.out)
    T, Fd = ctx.out / "tables", ctx.out / "figures"
    df = load_dataset(ctx, "glass_fibres", log, rep)
    if df is None:
        rep.limits_section("No decision: the required data set is missing.", "Not assessed.", "Not assessed.")
        rep.section("Domain results", "The glass-fibre data set could not be loaded; see Provenance.")
        rep.section("Gates", "Not assessed.")
        rep.section("Coordinate", "Not assessed.")
        rep.provenance(provenance_rows(ctx, "reliability", ["glass_fibres"], FIXED, log, start, now_utc()))
        p = rep.write()
        log.write(ctx.out / "run_log.txt")
        return CaseResult("reliability", p, [], [], log.warnings, ["glass_fibres"], [], time.perf_counter() - t_start)
    x = np.asarray(df["strength"], dtype=float)
    guard = guard_for({"glass_fibres": df})
    rep.set_guard(guard)   # the report text is checked too (review finding O13)
    apply_style()
    plt = _plt()
    B = ctx.size(999, 99)
    reps_main, reps_ml = ctx.size(1000, 100), ctx.size(500, 50)
    ties = tie_summary(x)

    # ---- fits and data card
    with log.timed("fits"):
        fits = {fam: fit_parent(x, fam) for fam in ("weibull", "lognormal", "gamma")}
        wb = fits["weibull"]
        boot = bootstrap_fits(wb, B, rng=ctx.rng("weibull bootstrap"))
        log.note(f"Weibull bootstrap: {len(boot.replicates)} of {boot.n_requested} refits converged")
    card = [{"field": "n", "value": len(x)}, {"field": "minimum", "value": float(x.min())},
            {"field": "maximum", "value": float(x.max())}, {"field": "distinct values", "value": ties["distinct"]},
            {"field": "tied values", "value": ties["tied"]}, {"field": "largest multiplicity", "value": ties["max_multiplicity"]},
            {"field": "resolution", "value": ties["resolution"]}, {"field": "testing order", "value": "none recorded"},
            {"field": "unit", "value": "not stated in the help page (data units)"},
            {"field": "licence", "value": "GPL (>= 2), package ismev (DESCRIPTION)"},
            {"field": "source", "value": "Smith and Naylor (1987), Applied Statistics 36; R package ismev, data set glass"}]
    write_table(card, T / "data_card.csv", guard=guard, exempt=("value",))
    rep.table(T / "data_card.csv", "Data card: declared summary statistics, ties and provenance of the 63 glass-fibre "
              "breaking strengths.", template="none", source="data", measure="no")
    fit_rows = [{"family": f, **{k: v for k, v in m.params.items() if k != "loc"}, "loglik": m.loglik, "converged": m.converged}
                for f, m in fits.items()]

    # ---- Table 1.2 coordinates
    rows = []
    with log.timed("coordinates"):
        for t in LOADS:
            for k in ORDERS:
                cs = {"Clopper-Pearson (exact)": coord_from_sample(x, t, k, "lower"),
                      "Weibull parametric bootstrap": coord_from_fit(wb, t, k, "lower", fits=boot)}
                for meth, c in cs.items():
                    for n, m in PAIRS:
                        me = measure_from_coord(c, n, m)
                        rows.append({"t": t, "k": k, "method": meth, "F": c.prob, "F_low": c.prob_ci[0],
                                     "F_high": c.prob_ci[1], "u": c.value, "u_low": c.ci_low, "u_high": c.ci_high,
                                     "n": n, "m": m, "measure": me.value, "measure_low": me.ci_low,
                                     "measure_high": me.ci_high, "cond_prob_n": me.cond_prob_n,
                                     "cond_prob_m": me.cond_prob_m, "kappa": me.kappa, "h_tot": me.h_tot})
    write_table(rows, T / "coordinates.csv", guard=guard, exempt=("t", "k", "n", "m"))
    rep.table(T / "coordinates.csv", "At each proof load t and record order k: the fraction F(t) of fibres that break "
              "(the domain quantity), the coordinate u = -k ln F(t) with its interval and method, and the residual "
              "measure of lower records D-bar_{n,m}(u) with its end-point interval, the conditioning probabilities "
              "P(U_n < u) and P(U_m < u), and kappa. Thresholds fixed in advance.", template="F", source="data",
              measure="yes", section="Coordinate")
    cp10 = [r for r in rows if r["t"] == 1.0 and r["k"] == 1 and r["method"].startswith("Clopper") and r["n"] == 2][0]
    cp13 = [r for r in rows if r["t"] == 1.3 and r["k"] == 1 and r["method"].startswith("Clopper") and r["n"] == 2][0]

    # ---- jitter sensitivity of F-hat(t)
    rng = ctx.rng("jitter")
    jit = {t: [float(np.mean(x + rng.uniform(-ties["resolution"] / 2, ties["resolution"] / 2, x.size) <= t))
               for _ in range(ctx.size(200, 20))] for t in LOADS}

    # ---- Table 1.3 designs
    design_rows = []
    with log.timed("designs"):
        models = {"Weibull fit": (wb.parent, (wb.params["c"], wb.params["scale"])),
                  "lognormal fit": (fits["lognormal"].parent, None)}
        for pname, (par, weib) in models.items():
            for t in LOADS:
                design_rows += _analytic(par, pname, t, weib)
                sizes = {"T1": SIM_N, "T2": SIM_N, "T3": SIM_R, "T4": SIM_R, "T5": SIM_R, "T3/ML": SIM_R, "T4/ML": SIM_R}
                g = ctx.rng(f"designs:{pname}:{t}")
                runs = simulate_destructive_designs(par, t, ["T1", "T2", "T3", "T4", "T5"], sizes, reps_main, rng=g)
                runs += simulate_destructive_designs(par, t, ["T3/ML", "T4/ML"], sizes, reps_ml, rng=g)
                for r in runs:
                    design_rows.append({"design": r.design, "parent": pname, "t": t, "size": r.size, "kind": "simulated",
                                        "loaded_mean": r.loaded_mean, "destroyed_mean": r.destroyed_mean,
                                        "rel_rmse": r.rel_rmse, "coverage": r.coverage, "coverage_se": r.coverage_se,
                                        "mean_width": r.mean_width,
                                        "basis": _basis(r, reps_ml if '/ML' in r.design else reps_main)})
    write_table(design_rows, T / "designs.csv", guard=guard, exempt=("t", "size"))
    multi_rows = []
    with log.timed("multi-load designs"):
        for pname, (par, weib) in models.items():
            multi_rows += _multiload(par, pname, weib)
            multi_rows += _multiload_sim(ctx, par, pname, weib is not None, design_rows, reps_main, reps_ml)
    write_table(multi_rows, T / "multiload.csv", guard=guard, exempt=("n_loads", "t_low", "t_high", "target_rel_rmse",
                                                                       "size"))
    rep.table(T / "multiload.csv", "F wanted at several loads (review findings N12, M33): fibres loaded and destroyed "
              "for a target relative RMSE of F-hat(t) at every one of K loads evenly spaced over the two proof loads. "
              "T1, T2, T4 and T5 from the large-sample formulas of the designs table (R1, R9); the record-breaking "
              "designs that use the record values (T3, product limit; T3/ML, Weibull record likelihood with survivor "
              "counts, under the fitted Weibull only, where its model holds) by simulation at the lowest load, where "
              "the relative error is largest, with achieved_rel_rmse the simulated value at the size found.",
              template="none", source="data", measure="no")
    rep.table(T / "designs.csv", "Destructive-test designs T1-T5 at each load and size, for the fitted Weibull and "
              "the fitted lognormal as truth: mean fibres loaded and destroyed, relative RMSE of F-hat(t), and the "
              "coverage (with Monte Carlo SE) and mean width of the design's nominal 95 % interval for F(t). Analytic "
              "rows from R1 and R9 (T1 from the Weibull Fisher information); simulated rows check them. T3/ML and "
              "T4/ML are the parametric record likelihoods (with and without survivor counts).", template="none",
              source="data", measure="no")

    # ---- Table 1.4 matched parents
    p10 = cp10["F"]
    mp_ = matched_parents(1.0, p10, [("weibull", {"c": 2.0}), ("lognormal", {"sigma": 1.0}), ("gamma", {"a": 2.0})],
                          kind="lower")
    mrows = []
    for fam, par in mp_:
        u = float(par.u_of_t(1.0, 1))
        mrows.append({"family": fam, "setting": {"weibull": "c = 2", "lognormal": "sigma = 1", "gamma": "a = 2"}[fam],
                      "F_at_1": float(par.cdf(1.0)), "u": u, "measure_21": float(D_past(2, 1, u)),
                      "cond_prob_n": float(special.gammainc(2, u)), "cond_prob_m": float(special.gammainc(1, u)),
                      "B1_life": float(par.neglogcdf_inv(-math.log(0.01))),
                      "B10_life": float(par.neglogcdf_inv(-math.log(0.10)))})
    write_table(mrows, T / "matched_parents.csv", guard=guard)
    rep.table(T / "matched_parents.csv", f"Weibull, lognormal and gamma parents matched to the estimated F(1.0) = "
              f"{p10:.4g}: identical lower-record measure D-bar_{{2,1}}(u) at the load, different B1 and B10 lives.",
              template="F", source="data", measure="yes", section="What it cannot do")

    # ---- figures
    with log.timed("figures"):
        grid = np.linspace(0.4, 2.4, 200)
        ecdf = np.array([np.mean(x <= g) for g in grid])
        band = [stats.binomtest(int(round(e * x.size)), x.size).proportion_ci(method="exact") for e in ecdf]
        # the CSV holds the empirical distribution on a grid of step 0.1, ten times the 0.01 resolution of
        # the data, so the observations cannot be read back from it (review findings M13/O13)
        gcsv = np.round(np.arange(0.4, 2.4 + 1e-9, 0.1), 10)
        ecsv = np.array([np.mean(x <= g) for g in gcsv])
        bcsv = [stats.binomtest(int(round(e * x.size)), x.size).proportion_ci(method="exact") for e in ecsv]
        fig, ax = plt.subplots(figsize=(4.6, 3.0), constrained_layout=True)
        xs = np.sort(x)
        ax.step(xs, np.arange(1, xs.size + 1) / xs.size, where="post", color=PALETTE["black"], lw=0.9,
                label="empirical (63 fibres)")
        ax.fill_between(grid, [b.low for b in band], [b.high for b in band], step="post", color=PALETTE["grey"],
                        alpha=0.25, lw=0, label="pointwise 95 % Clopper-Pearson band")
        data = {"grid": gcsv, "ecdf": ecsv, "band_low": [b.low for b in bcsv], "band_high": [b.high for b in bcsv]}
        for (fam, m), col in zip(fits.items(), SERIES):
            ax.plot(grid, m.parent.cdf(grid), color=col, label=f"{fam} fit")
            data[f"cdf_{fam}"] = m.parent.cdf(gcsv)
        for t in LOADS:
            ax.axvline(t, color=PALETTE["grey"], lw=0.7, ls=":")
            ax.text(t + 0.015, 0.55, f"t = {t:g}", ha="left", va="bottom", fontsize=6, color=PALETTE["grey"])
        ax.set_xlabel("breaking strength (data units)")
        ax.set_ylabel("fraction broken at or below")
        ax.set_title("Empirical distribution of the strengths with three fitted families")
        ax.legend(loc="upper left")
        save_figure(fig, Fd / "ecdf_fits.png", data, guard=guard, exempt=("grid",))
        plt.close(fig)
        rep.figure(Fd / "ecdf_fits.png", "Empirical distribution of the 63 breaking strengths (observations drawn in "
                   "the image only; the CSV gives the empirical distribution, its band and the fitted curves on a grid of "
                   "step 0.1, coarser than the 0.01 resolution of the data; source: Smith and Naylor 1987 via R package ismev, GPL >= 2) with its pointwise "
                   "Clopper-Pearson band and the fitted Weibull, lognormal and gamma distribution functions; dotted "
                   "lines mark the proof loads.")
        # Figure 1.2
        fig, axs = plt.subplots(2, 2, figsize=(7.0, 5.0), constrained_layout=True, sharey="row")
        cols = dict(zip(("T1", "T2", "T3", "T4", "T5"), SERIES))
        figdat = {"design": [], "parent": [], "t": [], "size": [], "kind": [], "loaded": [], "destroyed": [], "rel_rmse": []}
        for i, t in enumerate(LOADS):
            for j, xkey in enumerate(("destroyed_mean", "loaded_mean")):
                ax = axs[i, j]
                for d in ("T1", "T2", "T3", "T4", "T5"):
                    for pname, ls in (("Weibull fit", "-"), ("lognormal fit", "--")):
                        an = [r for r in design_rows if r["design"] == d and r["parent"] == pname and r["t"] == t
                              and r["kind"] == "analytic" and np.isfinite(r["rel_rmse"])]
                        sm = [r for r in design_rows if r["design"] == d and r["parent"] == pname and r["t"] == t
                              and r["kind"] == "simulated"]
                        if an:
                            ax.plot([r[xkey] for r in an], [r["rel_rmse"] for r in an], ls, color=cols[d], lw=1,
                                    label=d if (pname == "Weibull fit" and i == 0 and j == 0) else None)
                        ax.plot([r[xkey] for r in sm], [r["rel_rmse"] for r in sm], "o" if pname == "Weibull fit" else "s",
                                color=cols[d], ms=3.5, mfc="none")
                        for r in an + sm:
                            figdat["design"].append(d); figdat["parent"].append(pname); figdat["t"].append(t)
                            figdat["size"].append(r["size"]); figdat["kind"].append(r["kind"])
                            figdat["loaded"].append(r["loaded_mean"]); figdat["destroyed"].append(r["destroyed_mean"])
                            figdat["rel_rmse"].append(r["rel_rmse"])
                ax.set_xscale("log")
                ax.set_yscale("log")
                ax.set_xlabel("mean fibres destroyed" if j == 0 else "mean fibres loaded")
                if j == 0:
                    ax.set_ylabel(f"relative RMSE of F-hat(t), t = {t:g}")
                panel_letter(ax, "abcd"[2 * i + j])
        axs[0, 0].set_title("Per fibre destroyed: T2 and T5 most precise")
        axs[0, 1].set_title("Per fibre loaded: T1, then T2")
        axs[0, 0].plot([], [], "o", color=cols["T3"], mfc="none", label="T3 (simulated only)")
        axs[0, 0].plot([], [], "-", color=PALETTE["grey"], label="analytic, Weibull truth")
        axs[0, 0].plot([], [], "--", color=PALETTE["grey"], label="analytic, lognormal truth")
        axs[0, 0].plot([], [], "o", color=PALETTE["grey"], mfc="none", label="simulated, Weibull truth")
        axs[0, 0].plot([], [], "s", color=PALETTE["grey"], mfc="none", label="simulated, lognormal truth")
        h, l = axs[0, 0].get_legend_handles_labels()
        fig.legend(h, l, loc="outside lower center", ncol=5, fontsize=6)
        save_figure(fig, Fd / "design_efficiency.png", figdat, guard=guard, exempt=("t", "size"))
        plt.close(fig)
        rep.figure(Fd / "design_efficiency.png", "Relative RMSE of the estimated breaking fraction F(t) against the "
                   "mean number of fibres destroyed (a, c) and loaded (b, d), at t = 1.0 (a, b) and t = 1.3 (c, d): "
                   "analytic curves (lines; T3 has none) and simulated check points, with the fitted Weibull "
                   "(solid, circles) and lognormal (dashed, squares) as truth. T1 fits a Weibull; under the lognormal "
                   "truth it is misspecified, and its error is then dominated by bias and does not fall with N.")
        # Figure 1.3
        tg = np.linspace(0.5, 2.2, 300)
        fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.6), constrained_layout=True)
        dat = {"t": tg}
        for (fam, par), col in zip(mp_, SERIES):
            axs[0].plot(tg, par.cdf(tg), color=col, label=fam)
            axs[1].plot(tg, [float(D_past(2, 1, float(par.u_of_t(v, 1)) + 0.0)) for v in tg], color=col)
            dat[f"cdf_{fam}"] = par.cdf(tg)
        for r, col in zip(mrows, SERIES):
            axs[2].plot([0, r["B1_life"]], [r["family"]] * 2, color=col, lw=1)
            axs[2].plot([r["B1_life"]], [r["family"]], "o", color=col, ms=4)
        for ax in axs[:2]:
            ax.axvline(1.0, color=PALETTE["grey"], lw=0.7, ls=":")
            ax.set_xlabel("load t (data units)")
        axs[0].set_ylabel("fraction broken F(t)")
        axs[0].set_title("Matched at t = 1.0")
        axs[0].legend(loc="upper left")
        axs[1].set_ylabel(r"$\bar D_{2,1}(u(t))$ (nats)")
        axs[1].set_title("so the measure agrees there")
        axs[2].set_xlabel("B1 life (1 % quantile)")
        axs[2].set_title("but the B1 lives differ")
        axs[2].set_xlim(left=0)
        for ax, l in zip(axs, "abc"):
            panel_letter(ax, l)
        dat.update({"family": [r["family"] for r in mrows], "B1": [r["B1_life"] for r in mrows],
                    "B10": [r["B10_life"] for r in mrows]})
        save_figure(fig, Fd / "matched_parents.png", dat, guard=guard)
        plt.close(fig)
        rep.figure(Fd / "matched_parents.png", f"Three parents matched to F(1.0) = {p10:.4g}: their distribution "
                   "functions cross at t = 1.0 (a), so the lower-record measure agrees at that load (b), while their B1 "
                   "lives differ (c).", section="What it cannot do")

    # ---- text
    sim = {(r["design"], r["parent"], r["t"], r["size"]): r for r in design_rows if r["kind"] == "simulated"}
    best = sorted([r for r in design_rows if r["kind"] == "analytic" and r["parent"] == "Weibull fit" and r["t"] == 1.0
                   and np.isfinite(r["rel_rmse"]) and r["design"] in ("T2", "T5")], key=lambda r: r["rel_rmse"])
    rep.limits_section(
        decision=(f"At a single proof load, use the inverse-sampling proof test T5 (or the binomial proof test T2): per "
                  f"fibre destroyed they estimate F(t) with the smallest error, and T5 destroys one fibre per "
                  f"sequence. The record-breaking designs T3 and T4 destroy about 1 + u fibres per sequence (u = "
                  f"{cp10['u']:.3g} at t = 1.0 from the sample, {-math.log(float(fits['weibull'].parent.cdf(1.0))):.3g} "
                  f"under the fitted Weibull used in the simulated rows); the multi-load table below shows "
                  f"whether that pays off when F is wanted at several loads. {_check_text(design_rows)} "
                  f"{_multiload_text(multi_rows)} T4 (records only) is less "
                  f"precise than T5, as R9 predicts."),
        adds=("At a fixed load, the measure D-bar_{n,m}(u) is a function of F(t) alone and adds no statistical "
              "information. The coordinate u = -ln F(t) has a reading of its own: it is the expected number of lower "
              "records above t in one sequence, that is, the extra fibres a record-breaking sequence destroys "
              "compared with T5."),
        cannot=("Parents with the same F(1.0) have the same measure but different B1 and B10 lives (Table 1.4, "
                "Figure 1.3), so the measure cannot replace a lifetime model. The design comparison assumes that "
                "proof loading does not weaken surviving fibres, and with 63 values it rests on fitted models; it is "
                "shown for two families."))
    rep.section("Domain results", (
        f"The fraction of fibres that break is F(1.0) = {cp10['F']:.4g} (exact 95 % interval {cp10['F_low']:.4g} to "
        f"{cp10['F_high']:.4g}) and F(1.3) = {cp13['F']:.4g} ({cp13['F_low']:.4g} to {cp13['F_high']:.4g}). "
        f"Jittering the values within their resolution of {ties['resolution']:g} moves F-hat(1.0) between "
        f"{min(jit[1.0]):.4g} and {max(jit[1.0]):.4g}, and F-hat(1.3) between {min(jit[1.3]):.4g} and "
        f"{max(jit[1.3]):.4g} ({len(jit[1.0])} jitterings; the strict rule x <= t is used throughout).\n\n"
        "Fitted models (maximum likelihood, location 0):\n\n" + "\n".join(
            f"- {r['family']}: " + ", ".join(f"{k} = {v:.4g}" for k, v in r.items() if k not in ("family", "converged"))
            for r in fit_rows)))
    rep.section("Gates", "The data set records no testing order, so the gates G1 and G2 do not apply; only the tie "
                f"summary does ({ties['distinct']} distinct values among {ties['n']}; largest multiplicity "
                f"{ties['max_multiplicity']}).")
    rep.section("Coordinate", f"The Weibull bootstrap used {len(boot.replicates)} converged refits of {boot.n_requested}.")
    end = now_utc()
    rep.provenance(provenance_rows(ctx, "reliability", ["glass_fibres"], FIXED, log, start, end))
    path = rep.write()
    log.write(ctx.out / "run_log.txt")
    return CaseResult(case_id="reliability", report=path, figures=[f["name"] for f in rep.figures],
                      tables=[t["name"] for t in rep.tables], warnings=log.warnings, missing_required=[],
                      missing_optional=[], seconds=time.perf_counter() - t_start)
