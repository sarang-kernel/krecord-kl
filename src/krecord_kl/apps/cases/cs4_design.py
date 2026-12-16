"""Case study 4, `design`: choosing n, m, k and t; inversion; calibration of every interval route.

Uses repository files only. Quick mode divides every repetition count by 10 and uses B = 19
for the bootstraps (exempt from the B >= 199 floor).
"""
from __future__ import annotations

import csv
import math
import re
import time
from pathlib import Path

import numpy as np
from scipy import special, stats

from ... import D, D_past, Exponential, FiniteRange, FromScipy, PowerFunction, Weibull, invert_D, recover_survival, total_kl
from ..checks import matched_parents
from ..coords import coord_from_sample
from ..design import (efficiency_table, index_offset_table, indistinguishability_radius, np_test_size, replicates_lower_bound,
                      return_period_table, tk_isolines)
from ..report import PALETTE, Report, apply_style, panel_letter, save_figure, write_table
from ..report.style import SERIES
from ..sequences import simulate_record_values
from ..studies import coverage_study
from ..transforms import inversion_condition
from .common import CaseResult, RunLog, guard_for, now_utc, provenance_rows

PAIRS = [(2, 1), (1, 2), (3, 1), (6, 1), (3, 2), (2, 3), (6, 5), (5, 6)]
EPS = (0.1, 0.01, 0.001)
FIXED = {"pairs": "(2,1) (1,2) (3,1) (6,1) (3,2) (2,3) (6,5) (5,6)", "eps": "0.1 0.01 0.001",
         "replicate s": "0.5 1 2 5", "alpha,beta": "(0.05,0.05) (0.05,0.2)", "grid p": "0.5 0.1 0.01",
         "grid R": "5 50", "grid N": "50 200", "grid k": "1 2", "parents": "Exponential(1) Weibull(2) lognormal(0,1)",
         "efficiency cells": "p in {0.05, 0.2} x N in {400, 2000}", "level": 0.95}


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def _ref_parent(spec):
    m = re.match(r"exponential\(a=([\d.]+)\)", spec)
    if m:
        return Exponential(float(m.group(1)))
    m = re.match(r"finite-range\(a=([\d.]+),b=([\d.]+)\)", spec)
    if m:
        return FiniteRange(float(m.group(1)), float(m.group(2)))
    m = re.match(r"weibull\(c=([\d.]+)\)", spec)
    if m:
        return Weibull(float(m.group(1)))
    if spec.startswith("f(x)=2x"):
        return PowerFunction(2.0, 1.0)
    raise ValueError(spec)


def _readback(repo_root):
    rows = []
    p = repo_root / "tests" / "data" / "appendix_a_values.csv"
    with open(p, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["quantity"].startswith("H(t) = D_{n,m}(s)"):
                parts = r["parameters"].split(",n=")
                par = _ref_parent(parts[0])
                kv = dict(x.split("=") for x in ("n=" + parts[1]).split(","))
                n, m, k, t = int(kv["n"]), int(kv["m"]), float(kv["k"]), float(kv["t"])
                h = float(r["value"])
                rec = recover_survival([h], n, m, k)
                true = float(par.sf(t))
                rows.append({"id": r["id"], "quantity": r["quantity"], "parent": parts[0], "n": n, "m": m, "k": k, "t": t,
                             "h": h, "s_recovered": float(rec.s[0]), "sf_recovered": float(rec.sf[0]), "sf_true": true,
                             "rel_error": abs(float(rec.sf[0]) - true) / true, "kappa": float(rec.cond[0]),
                             "cond_prob_n": float(special.gammaincc(n, rec.s[0])),
                             "cond_prob_m": float(special.gammaincc(m, rec.s[0]))})
            elif r["quantity"].startswith("D_{n,m}(s), large s"):
                kv = dict(x.split("=") for x in r["parameters"].split(","))
                n, m, s = int(kv["n"]), int(kv["m"]), float(kv["s"])
                h = float(r["value"])
                srec = float(invert_D(n, m, h))
                rows.append({"id": r["id"], "quantity": r["quantity"], "parent": "(coordinate only)", "n": n, "m": m, "k": 1.0,
                             "t": float("nan"), "h": h, "s_recovered": srec, "sf_recovered": math.exp(-srec),
                             "sf_true": math.exp(-s), "rel_error": abs(srec - s) / s,
                             "kappa": float(inversion_condition(n, m, srec, "upper", 1)),
                             "cond_prob_n": float(special.gammaincc(n, srec)), "cond_prob_m": float(special.gammaincc(m, srec))})
    return rows


def _coverage_cells():
    E, Wb = Exponential(1.0), Weibull(2.0)
    LN = FromScipy(stats.lognorm(1.0), name="lognormal(0,1)")
    GEV = FromScipy(stats.genextreme(-0.1, loc=0.0, scale=1.0), name="gev(xi=0.1)")
    ps, Rs, Ns, ks = (0.5, 0.1, 0.01), (5, 50), (50, 200), (1, 2)
    exact = {
        "cp-upper": [{"parent": E, "p": p, "N": N, "k": k} for p in ps for N in Ns for k in ks],
        "cp-lower": [{"parent": Wb, "p": p, "N": N, "k": 1} for p in ps for N in Ns],
        "garwood-pass": [{"parent": E, "p": p, "R": R, "k": k} for p in ps for R in Rs for k in ks],
        "garwood-fixed": [{"parent": E, "p": math.exp(-1.0), "R": R, "k": 2, "length": 4} for R in Rs],
        "negbin-stopping": [{"parent": E, "p": p, "R": R, "k": 1} for p in ps for R in Rs],
        "garwood-mu": [{"parent": E, "nu": 3.0, "p": p, "Y": 11} for p in ps],
    }
    other = {
        "product-limit": [{"parent": par, "p": p, "R": 50} for par in (Wb, LN) for p in (0.5, 0.1)],
        "np-bootstrap": [{"parent": E, "p": p, "N": N, "k": 1} for p in ps for N in Ns],
        "weibull-param-bootstrap": [{"parent": Wb, "p": 0.1, "N": 50, "k": 1}],
        "gev-return-level": [{"parent": GEV, "N": 100, "T": 100}],
    }
    return exact, other


def _efficiency_sim(ctx, reps):
    """Q4.5: variance of s-hat for full sample, records-only (pass-t) and stopping-count designs at
    equal expected numbers of observations, relative to the full sample."""
    rng = ctx.rng("efficiency")
    rows = []
    P = Exponential(1.0)
    for p in (0.05, 0.2):
        t = -math.log(p)
        s = -math.log(p)
        for N in (400, 2000):
            R = max(1, int(round(N * p)))
            full, rec, stop = [], [], []
            for _ in range(reps):
                n = rng.binomial(N, p)
                full.append(-math.log(n / N) if n > 0 else np.nan)
                seqs = simulate_record_values(P, 1, R, until_passing=t, rng=rng)
                rec.append(sum(int(np.sum(q.values <= t)) for q in seqs) / R)
                L = rng.geometric(p, size=R)
                stop.append(-math.log(R / L.sum()))
            vf = np.nanvar(full, ddof=1)
            rows.append({"p": p, "N": N, "R": R, "reps": reps, "var_full": vf,
                         "ratio_records_sim": np.var(rec, ddof=1) / vf, "ratio_records_formula": math.log(1 / p) / (1 - p),
                         "ratio_stopping_sim": np.var(stop, ddof=1) / vf, "ratio_stopping_formula": 1.0, "s": s})
    return rows


def run(ctx):
    t_start = time.perf_counter()
    start = now_utc()
    log = RunLog()
    repo = Path(__file__).resolve().parents[4]
    rep = Report("design", "Case study 4: choosing n, m, k and t; inversion; calibration", ["upper", "lower", "poisson"],
                 ctx.synthetic).bind(ctx.out)
    guard = guard_for({})
    rep.set_guard(guard)   # the report text is checked too (review finding O13)
    apply_style()
    plt = _plt()
    T, F = ctx.out / "tables", ctx.out / "figures"
    q = 10 if ctx.quick else 1
    Bq = 19 if ctx.quick else 199

    # ---- Table 4.1 radius
    with log.timed("radius"):
        rows = []
        for n, m in PAIRS:
            for eps in EPS:
                r = indistinguishability_radius(n, m, eps)
                rows.append({"n": n, "m": m, "eps": eps, "sided": "one", "h_tot": r.h_tot_nm, "s_eps": r.s_nm,
                             "asymptote": r.s_asym, "cond_prob_n": float(special.gammaincc(n, r.s_nm)),
                             "cond_prob_m": float(special.gammaincc(m, r.s_nm)),
                             "note": "radius 0: H_tot <= eps" if r.s_nm == 0 else ""})
        for n, m in [(1, 2), (1, 3), (1, 6), (2, 3), (5, 6)]:
            for eps in EPS:
                r = indistinguishability_radius(n, m, eps)
                rows.append({"n": n, "m": m, "eps": eps, "sided": "two", "h_tot": max(r.h_tot_nm, r.h_tot_mn),
                             "s_eps": r.s_two_sided, "asymptote": r.s_asym, "cond_prob_n": r.cond_prob_n,
                             "cond_prob_m": r.cond_prob_m, "note": r.note})
        write_table(rows, T / "radius.csv", guard=guard)
        rep.table(T / "radius.csv", "Indistinguishability radius s_eps beyond which D_{n,m}(s) < eps (R10), with "
                  "H_tot and the conditioning probabilities at the radius; one-sided rows for each ordered pair, "
                  "two-sided rows for each unordered pair.", template="data-free", source="data-free", measure="yes")

    # ---- Table 4.2 replicates
    with log.timed("replicates"):
        rows = []
        for n, m in [(2, 1), (3, 1)]:
            for s in (0.5, 1.0, 2.0, 5.0):
                for a, b in ((0.05, 0.05), (0.05, 0.2)):
                    rb = replicates_lower_bound(n, m, s, a, b)
                    rows.append({"n": n, "m": m, "s": s, "alpha": a, "beta": b, "cond_prob_n": rb.p_n,
                                 "cond_prob_m": rb.p_m, "a_values_R": rb.values_only,
                                 "a_planning_sequences_n": rb.planning_sequences[0],
                                 "a_planning_sequences_m": rb.planning_sequences[1], "b_K_nm": rb.k_indicator[0],
                                 "b_K_mn": rb.k_indicator[1], "b_sequences_R": rb.sequences_indicator,
                                 "c_sequences_R": rb.sequences_all_values,
                                 "a_np_simulated_R": np_test_size(n, m, s, a, b, ctx.size(20000, 2000),
                                                                  rng=ctx.rng(f"np:{n}:{m}:{s}:{a}:{b}")),
                                 "np_simulations": ctx.size(20000, 2000)})
        write_table(rows, T / "replicates.csv", guard=guard, exempt=("a_np_simulated_R", "np_simulations"))
        rep.table(T / "replicates.csv", "Necessary numbers of replicate units to tell index n from index m (R8), "
                  "for (a) residual values only, (b) one sequence per unit with its exceedance indicator, (c) one "
                  "sequence per unit observed in full; s known. Lower bounds from the data-processing inequality; "
                  "the planning figures of (a) are not bounds. a_np_simulated_R is the smallest number of residual "
                  "values at which the Neyman-Pearson test reaches the stated errors, by simulation with "
                  "np_simulations experiments per index (optional item O3); the search starts at the bound "
                  "a_values_R, so it cannot fall below it.",
                  template="data-free", source="data-free", measure="yes")

    # ---- Table 4.3 readback
    with log.timed("readback"):
        rows = _readback(repo)
        write_table(rows, T / "readback.csv", guard=guard)
        rep.table(T / "readback.csv", "Read-back of the repository's reference values of H(t) = D_{n,m}(s) "
                  "(tests/data/appendix_a_values.csv) to the survival probability by Corollary C (recover_survival), "
                  "against the true Fbar(t) of each parent; a numerical round trip of the library's own values, not "
                  "an audit of independent publications.", template="F", source="data-free", measure="yes",
                  section="Coordinate")

    # ---- Table 4.4 coverage
    exact, other = _coverage_cells()
    cov_rows = []
    with log.timed("coverage, exact routes"):
        for route, cells in exact.items():
            cov_rows += coverage_study(route, cells, max(1, 1000 // q), rng=ctx.rng(f"coverage:{route}"))
    with log.timed("coverage, product limit and nonparametric bootstrap"):
        cov_rows += coverage_study("product-limit", other["product-limit"], max(1, 1000 // q), rng=ctx.rng("coverage:pl"))
        cov_rows += coverage_study("np-bootstrap", other["np-bootstrap"], max(1, 1000 // q), rng=ctx.rng("coverage:npb"), B=Bq)
    with log.timed("coverage, Weibull parametric bootstrap"):
        cov_rows += coverage_study("weibull-param-bootstrap", other["weibull-param-bootstrap"], max(1, 500 // q),
                                   rng=ctx.rng("coverage:wpb"), B=Bq)
    with log.timed("coverage, GEV 100-year level"):
        cov_rows += coverage_study("gev-return-level", other["gev-return-level"], max(1, 100 // q),
                                   rng=ctx.rng("coverage:gev"), B=Bq)
    rows = []
    for r in cov_rows:
        c = dict(r.cell)
        rows.append({"route": r.route, "parent": c.get("parent"), "p": c.get("p"), "N": c.get("N"), "R": c.get("R"),
                     "k": c.get("k"), "nu": c.get("nu"), "Y": c.get("Y"), "length": c.get("length"), "T": c.get("T"),
                     "reps": r.reps, "coverage": r.coverage, "coverage_se": r.coverage_se, "mean_width": r.mean_width,
                     "nominal": 0.95})
    write_table(rows, T / "coverage.csv", guard=guard)
    rep.table(T / "coverage.csv", "Coverage of the true coordinate (or of the true 100-year level) by each route's "
              "nominal 95 % interval, with its Monte Carlo standard error and the mean width of the probability "
              "interval (of the mu interval for garwood-mu, of the level interval for gev-return-level). By "
              "monotonicity, the coverage of the measure interval equals that of the coordinate interval.",
              template="none", source="data-free", measure="no", section="Coordinate")

    # ---- Tables 4.5 and 4.6
    with log.timed("reference tables"):
        rows = index_offset_table([1, 2, 5], [1, 2, 3], [1, 2, 5])
        write_table(rows, T / "index_offset.csv", guard=guard)
        rep.table(T / "index_offset.csv", "Log-score penalty D_{n+j,n}(s) of assuming index n when the true index is "
                  "n + j (Q4.7), with H_tot(n + j, n); cond_prob_n is P(U_{n+j} > s) and cond_prob_m is P(U_n > s).",
                  template="data-free", source="data-free", measure="yes")
        rows = return_period_table([(2, 1), (3, 1)], [1, 2, 3], [10, 50, 100, 1000])
        write_table(rows, T / "return_period.csv", guard=guard)
        rep.table(T / "return_period.csv", "The measure at the T-year return level of an annual-maximum series, "
                  "D_{n,m}(k ln T), whatever the parent (A2), with the conditioning probabilities P(U_n > k ln T) and "
                  "P(U_m > k ln T).", template="data-free", source="data-free", measure="yes")

    # ---- Figure 4.1 master curves
    with log.timed("figures"):
        s = np.geomspace(1e-3, 60, 400)
        fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8), constrained_layout=True)
        data = {"s": s}
        for (n, m), col in zip([(2, 1), (3, 1), (1, 2)], SERIES):
            d, db = D(n, m, s), D_past(n, m, s)
            axs[0].plot(s, d, color=col, label=f"(n, m) = ({n}, {m})")
            axs[1].plot(s, db, color=col)
            data[f"D_{n}{m}"] = d
            data[f"Dbar_{n}{m}"] = db
        for ax, ttl in zip(axs, [r"Residual measure $D_{n,m}(s)$ falls from $H_{tot}$ to 0",
                                 r"Past measure $\bar D_{n,m}(s)$ rises to $H_{tot}$"]):
            ax.set_xscale("log")
            ax.set_xlabel("coordinate s")
            ax.set_title(ttl, pad=18 if ax is axs[0] else 6)
        axs[0].set_ylabel("measure (nats)")
        axs[1].set_ylabel("measure (nats)")
        axs[0].legend(loc="upper right")
        sec = axs[0].secondary_xaxis("top", functions=(lambda v: np.exp(np.clip(v, -700, 700)),
                                                       lambda v: np.log(np.clip(v, 1e-300, None))))
        tks = [1e1, 1e2, 1e4, 1e8, 1e24]               # positions s = ln T on the parent's log axis
        sec.set_xticks(tks, ["$10$", "$10^2$", "$10^4$", "$10^8$", "$10^{24}$"])
        sec.set_xticks([], minor=True)
        sec.tick_params(labelsize=6)
        sec.set_xlabel("return period T = e^s (k = 1)", fontsize=7)
        panel_letter(axs[0], "a")
        panel_letter(axs[1], "b")
        save_figure(fig, F / "master_curves.png", data, guard=guard)
        plt.close(fig)
        rep.figure(F / "master_curves.png", "The fixed curves of the measure against the coordinate for three index "
                   "pairs: the residual measure D_{n,m}(s) (a, Proposition B) and the past measure D-bar_{n,m}(s) "
                   "(b, Proposition B'). The top axis of (a) gives the return period T = e^s for k = 1.")
        # Figure 4.2 kappa map
        sg = np.geomspace(1e-3, 1e3, 61)
        K = np.array([[inversion_condition(n, m, v, "upper", 1) for v in sg] for n, m in PAIRS])
        fig, ax = plt.subplots(figsize=(7.0, 2.6), constrained_layout=True)
        im = ax.pcolormesh(np.arange(sg.size + 1), np.arange(len(PAIRS) + 1), np.log10(K), cmap="viridis", shading="flat")
        ax.set_yticks(np.arange(len(PAIRS)) + 0.5, [f"({n}, {m})" for n, m in PAIRS])
        ticks = [0, 15, 30, 45, 60]
        ax.set_xticks(np.array(ticks) + 0.5, [f"$10^{{{int(round(math.log10(sg[i])))}}}$" for i in ticks])
        ax.set_xlabel("coordinate s")
        ax.set_ylabel("index pair (n, m)")
        ax.set_title(r"$\kappa$ is largest near s = 0 for the adjacent pairs (5, 6) and (6, 5), and grows like s/2 for large s")
        cb = fig.colorbar(im, ax=ax)
        cb.set_label(r"$\log_{10}\kappa$")
        dat = {"s": np.repeat(sg[None, :], len(PAIRS), 0).ravel(), "n": np.repeat([p[0] for p in PAIRS], sg.size),
               "m": np.repeat([p[1] for p in PAIRS], sg.size), "kappa": K.ravel()}
        save_figure(fig, F / "kappa_map.png", dat, guard=guard)
        plt.close(fig)
        rep.figure(F / "kappa_map.png", "Relative condition number kappa = h/(k|D'(s)|) of the inversion of Corollary C "
                   "from the measure to the survival probability, over the coordinate and the index pair (k = 1).")
        # Figure 4.3 coverage
        fig, ax = plt.subplots(figsize=(7.0, 3.2), constrained_layout=True)
        routes = list(dict.fromkeys(r.route for r in cov_rows))
        below = [r for r in cov_rows if r.coverage + 3 * r.coverage_se < 0.95]
        for i, rt in enumerate(routes):
            rr = [r for r in cov_rows if r.route == rt]
            jit = np.linspace(-0.3, 0.3, len(rr)) if len(rr) > 1 else [0.0]
            for j, r in zip(jit, rr):
                low = r in below
                lo_e = min(2 * r.coverage_se, r.coverage)
                hi_e = min(2 * r.coverage_se, 1 - r.coverage)
                ax.errorbar(i + j, r.coverage, yerr=[[lo_e], [hi_e]], fmt="o", ms=3, lw=0.8,
                            color=PALETTE["vermillion"] if low else PALETTE["blue"])
        ax.axhline(0.95, color=PALETTE["grey"], lw=0.8, ls="--")
        ax.text(len(routes) - 0.5, 0.955, "nominal 0.95", fontsize=6, ha="right", va="bottom", color=PALETTE["grey"])
        ax.plot([], [], "o", color=PALETTE["blue"], ms=3, label="consistent with 0.95 or above")
        ax.plot([], [], "o", color=PALETTE["vermillion"], ms=3, label="below 0.95 by more than 3 SE")
        ax.legend(loc="lower left")
        ax.set_xticks(range(len(routes)), [ROUTE_LABEL.get(rt, rt) for rt in routes], rotation=30, ha="right")
        ax.set_ylabel("coverage (bars: 2 Monte Carlo SE)")
        ax.set_ylim(max(0.0, min(r.coverage for r in cov_rows) - 0.08), 1.02)
        ax.set_title(f"Coverage of the nominal 95 % intervals: {len(below)} of {len(cov_rows)} cells fall short by more than 3 SE")
        save_figure(fig, F / "coverage.png", {"route": [r.route for r in cov_rows], "coverage": [r.coverage for r in cov_rows],
                                               "coverage_se": [r.coverage_se for r in cov_rows]}, guard=guard)
        plt.close(fig)
        short = "; ".join(f"{ROUTE_LABEL.get(r.route, r.route)} at {_cell_text(r.cell)}: {r.coverage:.3f}" for r in below) or "none"
        rep.figure(F / "coverage.png", "Estimated coverage of each interval route over the cells of Table 4.4 "
                   f"({cov_rows[0].reps} repetitions per cell for the exact routes). Cells below 0.95 by more than "
                   f"3 Monte Carlo SE (red): {short}.")
    with log.timed("efficiency simulation"):
        eff = _efficiency_sim(ctx, max(1, 1000 // q))
    with log.timed("figures 4.4-4.6"):
        pg = np.geomspace(1e-3, 0.9, 200)
        fig, ax = plt.subplots(figsize=(4.2, 2.9), constrained_layout=True)
        ax.plot(pg, np.log(1 / pg) / (1 - pg), color=PALETTE["blue"], label="records only, formula (R9)")
        ax.axhline(1.0, color=PALETTE["orange"], label="stopping counts, formula (R9)")
        ax.plot([r["p"] for r in eff], [r["ratio_records_sim"] for r in eff], "o", color=PALETTE["blue"], ms=4,
                mfc="none", label="records only, simulated")
        ax.plot([r["p"] for r in eff], [r["ratio_stopping_sim"] for r in eff], "s", color=PALETTE["orange"], ms=4,
                mfc="none", label="stopping counts, simulated")
        ax.set_xscale("log")
        ax.set_xlabel("probability p defining the coordinate")
        ax.set_ylabel("variance ratio to the full sample")
        ax.set_title("Records alone lose information; stopping counts do not")
        ax.legend(loc="upper right")
        save_figure(fig, F / "efficiency.png", {"p_curve": pg, "ratio_records_formula": np.log(1 / pg) / (1 - pg),
                                                 "p_sim": [r["p"] for r in eff], "N_sim": [r["N"] for r in eff],
                                                 "ratio_records_sim": [r["ratio_records_sim"] for r in eff],
                                                 "ratio_stopping_sim": [r["ratio_stopping_sim"] for r in eff]}, guard=guard)
        plt.close(fig)
        rep.figure(F / "efficiency.png", f"Variance of the estimated coordinate at equal expected numbers of "
                   f"observations, relative to the full sample: records-only design (pass-t Poisson count) and "
                   f"stopping-count design; curves from R9, points from {eff[0]['reps']} simulated experiments per cell "
                   f"(p in {{0.05, 0.2}}, N in {{400, 2000}}).")
        # Figure 4.5 matched parents
        tstar, pstar = 1.0, 0.3
        mp_ = matched_parents(tstar, pstar, [("exponential", {}), ("weibull", {"c": 2.0}), ("lognormal", {"sigma": 1.0})])
        tg = np.linspace(0.05, 3.0, 300)
        fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8), constrained_layout=True)
        dat = {"t": tg}
        qrows = []
        for (fam, par), col in zip(mp_, SERIES):
            h = D(2, 1, par.s_of_t(tg, 1))
            axs[0].plot(tg, h, color=col, label=fam)
            dat[f"H21_{fam}"] = h
            qrows.append((fam, float(par.cumhaz_inv(-math.log(0.1))), float(par.cumhaz_inv(-math.log(0.01))), col))
        axs[0].axvline(tstar, color=PALETTE["grey"], lw=0.7, ls=":")
        axs[0].set_xlabel("threshold t")
        axs[0].set_ylabel(r"$H(t) = D_{2,1}(s(t))$ (nats)")
        axs[0].set_title(r"Equal $\bar F(t^*)$ at $t^* = 1$ gives equal H there")
        axs[0].legend()
        for i, (fam, q90, q99, col) in enumerate(qrows):
            axs[1].plot([q90, q99], [i, i], color=col, lw=1)
            axs[1].plot([q90], [i], "o", color=col, ms=4)
            axs[1].plot([q99], [i], "s", color=col, ms=4)
        axs[1].set_yticks(range(len(qrows)), [r[0] for r in qrows])
        axs[1].set_xlabel("quantile (circle: 90 %, square: 99 %)")
        axs[1].set_title("but their upper quantiles differ")
        axs[1].margins(x=0.1, y=0.25)
        panel_letter(axs[0], "a")
        panel_letter(axs[1], "b")
        dat.update({"family": [r[0] for r in qrows], "q90": [r[1] for r in qrows], "q99": [r[2] for r in qrows]})
        save_figure(fig, F / "matched_parents.png", dat, guard=guard)
        plt.close(fig)
        rep.figure(F / "matched_parents.png", "Three parents (exponential, Weibull with c = 2, lognormal with sigma = 1) "
                   "matched to F-bar(1) = 0.3: their H(t) curves cross at t* = 1 (a), while their 90 % and 99 % "
                   "quantiles differ (b). The measure at one threshold cannot tell them apart (Proposition A).",
                   section="What it cannot do")
        # Figure 4.6 tk isolines
        par = Weibull(2.0)
        ks = np.linspace(1, 10, 60)
        fig, ax = plt.subplots(figsize=(4.2, 2.9), constrained_layout=True)
        dat = {"k": ks}
        for sl, col in zip((0.5, 1.0, 2.0, 5.0), SERIES):
            tt = par.cumhaz_inv(sl / ks)
            ax.plot(tt, ks, color=col, label=f"s = {sl:g}:  $D_{{2,1}}$ = {float(D(2, 1, sl)):.3g}")
            dat[f"t_s{sl:g}"] = tt
        ax.set_xlabel("threshold t (Weibull parent, c = 2)")
        ax.set_ylabel("record order k")
        ax.legend(loc="upper right", title="isoline s = k Λ(t)", title_fontsize=7)
        ax.set_title(r"k and t enter only through $s = k\Lambda(t)$")
        save_figure(fig, F / "tk_isolines.png", dat, guard=guard)
        plt.close(fig)
        rep.figure(F / "tk_isolines.png", "Isolines s = k Lambda(t) in the (t, k) plane for the Weibull parent with c = 2, "
                   "each labelled with D_{2,1}(s): along an isoline the measure is constant.")

    # ---- text sections
    rr = {r["id"]: r for r in _readback(repo)}
    worst = max(r["rel_error"] for r in rr.values())
    cov_map = {r.route: [] for r in cov_rows}
    for r in cov_rows:
        cov_map[r.route].append(r.coverage)
    lines = [f"- {rt}: coverage {min(v):.3f} to {max(v):.3f} over {len(v)} cells" for rt, v in cov_map.items()]
    rep.limits_section(
        decision=("Whether the measure can answer a design question at all, and with which (n, m, k, t) and how many "
                  "replicates. The tables give the indistinguishability radius with the conditioning probabilities "
                  "at it (Table 4.1), the necessary numbers of replicates (Table 4.2) and the data-free reference "
                  "values (Tables 4.5 and 4.6). Where a conditioning probability at the radius is below 1e-3, the "
                  "radius lies where the residual laws are seldom observed, and the table says so."),
        adds=("Data-free design numbers: the radius (R10), the replicate bounds (R8), the index-offset penalty "
              "(Q4.7) and the return-period values (A2); and the inversion of a reported value to the survival "
              f"probability (Corollary C), which reproduces the reference values with relative error at most {worst:.2g} "
              "(Table 4.3)."),
        cannot=("It cannot distinguish parents that agree at the threshold: Figure 4.5 matches three parents at "
                "F-bar(1) = 0.3 and their quantiles differ. Every interval is pointwise in the threshold (L5), and "
                "all truths in this case study are synthetic."))
    rep.section("Domain results", "This case study has no domain data; its results are design numbers and "
                "calibration checks.")
    rep.section("Gates", "No time-ordered data are used, so the gates do not apply.")
    rep.section("Coordinate", "Coverage by route (Table 4.4):\n\n" + "\n".join(lines))
    end = now_utc()
    rep.provenance(provenance_rows(ctx, "design", [], FIXED, log, start, end))
    path = rep.write()
    log.write(ctx.out / "run_log.txt")
    return CaseResult(case_id="design", report=path, figures=[f["name"] for f in rep.figures],
                      tables=[t["name"] for t in rep.tables], warnings=log.warnings, missing_required=[],
                      missing_optional=[], seconds=time.perf_counter() - t_start)


ROUTE_LABEL = {"cp-upper": "Clopper-Pearson, upper", "cp-lower": "Clopper-Pearson, lower",
               "garwood-pass": "Garwood, pass-t records", "garwood-fixed": "Garwood, fixed length (R3)",
               "negbin-stopping": "negative binomial (T5)", "product-limit": "product limit (T3)",
               "garwood-mu": "Garwood, claims mu", "np-bootstrap": "nonparametric bootstrap",
               "weibull-param-bootstrap": "Weibull bootstrap", "gev-return-level": "GEV 100-year level"}


def _cell_text(cell):
    return ", ".join(f"{k} = {v}" for k, v in cell.items() if k != "parent")
