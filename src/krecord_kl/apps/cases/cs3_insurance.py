"""Case study 3, `insurance`: ECOMOR and largest-claims (LCR) treaties on the Danish fire losses and
the Secura Re automobile claims.

Quick mode: premium simulation 20 000 periods (2000 per bootstrap replicate) instead of 200 000
(20 000); bootstraps B = 19 instead of 199; within-day orders 20 instead of 200; dispersion and
gate draws B = 999 instead of 9999.
"""
from __future__ import annotations

import math
import time

import numpy as np
from scipy import special, stats

from ... import D_past
from ..checks import NullCache, gate, matched_parents, poisson_dispersion_test, record_count_orders, tie_summary
from ..coords import coord_from_exceedances
from ..fitting import fit_gpd_tail, period_labels
from ..insurance import ecomor_payout, ecomor_premium, lcr_payout, period_order_statistics, year_block_bootstrap
from ..report import PALETTE, Report, apply_style, panel_letter, save_figure, write_table
from ..report.style import SERIES
from ..transforms import retention_from_coord, retention_kl
from .common import CaseResult, RunLog, guard_for, load_dataset, now_utc, provenance_rows

GATE_B = (9999, 999)       # Monte Carlo draws of the gate and dispersion tests: full mode, quick mode
PORTFOLIOS = {
    "danish_fire": {"label": "Danish fire", "unit": "million DKK", "threshold": 10.0, "sensitivity": (5.0, 20.0),
                    "levels": (10.0, 20.0, 50.0), "dispersion_levels": (1.0, 10.0, 20.0, 50.0), "reporting": 1.0,
                    "inflation": "1985 values (adjusted by the source)"},
    "secura": {"label": "Secura Re", "unit": "million EUR", "threshold": 2.5, "sensitivity": (2.0, 3.5),
               "levels": (2.5, 5.0, 7.5), "dispersion_levels": (1.2, 2.5, 5.0, 7.5), "reporting": 1.2,
               "inflation": "inflation-corrected by the source"},
}
TREATY_PAIRS = ((1, 2), (2, 3), (5, 6))
R_MAX = 10
MATCH_LEVEL = 20.0
Z95 = 1.959963984540054         # standard normal 97.5 % point
FIXED = {"GPD thresholds": "Danish 10 (5, 20); Secura 2.5 (2.0, 3.5)", "retention levels":
         "Danish 10 20 50 million DKK; Secura 2.5 5 7.5 million EUR", "treaties": "r = 1..10; pairs (1,2) (2,3) (5,6)",
         "matched tails": "GPD with the fitted xi against lognormal sigma = 1 at mu(20), Danish",
         "gate": "G1, G2 (Danish), dispersion at each level; Holm at 0.05", "level": 0.95}


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def _prepare(did, df):
    if did == "danish_fire":
        x = np.asarray(df["loss_mdkk"], dtype=float)
        d = np.asarray(df["date"], dtype="datetime64[D]")
        time_ = d.astype(int).astype(float)
        years = d.astype("datetime64[Y]").astype(int) + 1970
    else:
        x = np.asarray(df["size_eur"], dtype=float) / 1e6
        years = np.asarray(df["year"], dtype=int)
        time_ = years.astype(float)
    return x, time_, years


def _premium_table(model, nu, xi, n_periods, rng, xi_upper=None):
    return {(p.r, p.treaty): p for p in ecomor_premium(model.parent, nu, R_MAX, n_periods, xi=xi, rng=rng,
                                                       xi_upper=xi_upper)}


def _xi_upper(fit):
    """Upper 95 % Wald limit of xi; the heavy-tail rules of the reported premiums use it (review finding M26),
    so that they do not switch on the point estimate alone. NaN standard error: the point estimate."""
    xi, se = fit.params["xi"], (fit.se or {}).get("xi", math.nan)
    return xi + Z95 * se if math.isfinite(se) else xi


def _portfolio(ctx, did, df, log):
    cfg = PORTFOLIOS[did]
    x, time_, years = _prepare(did, df)
    labels = period_labels(years)
    Y = labels.size
    N = x.size
    out = {"cfg": cfg, "x": x, "years": years, "Y": Y, "N": N, "nu": N / Y, "ties_time": tie_summary(time_),
           "ties_x": tie_summary(x)}
    Bg = ctx.size(*GATE_B)
    # ---- gate family
    with log.timed(f"{did}: gate"):
        counts = {lv: np.array([np.sum((years == y) & (x > lv)) for y in labels]) for lv in cfg["dispersion_levels"]}
        disp = [poisson_dispersion_test(counts[lv], Bg, rng=ctx.rng(f"{did}:dispersion:{lv}")) for lv in cfg["dispersion_levels"]]
        disp = [type(d)(f"dispersion above {lv:g}", d.statistic, d.p_value, d.alternative, d.n, d.null, d.details)
                for d, lv in zip(disp, cfg["dispersion_levels"])]
        g = gate(x, time=time_, B=Bg, rng=ctx.rng(f"{did}:gate"), cache=NullCache(), extra=disp,
                 within_period_orders=ctx.size(200, 20) if did == "danish_fire" else 0)
        out["gate"] = g
        recs = []
        for k in (1, 2, 5):
            for direction in ("forward", "backward"):
                r = record_count_orders(x, time_, k, "upper", direction, B=ctx.size(1999, 199), M=ctx.size(200, 20),
                                        rng=ctx.rng(f"{did}:records:{k}:{direction}"))
                recs.append(r)
        out["records"] = recs
    # ---- tail fits
    with log.timed(f"{did}: GPD fits"):
        fits = {u: fit_gpd_tail(x, u, periods=years) for u in (cfg["threshold"],) + cfg["sensitivity"]}
        out["fits"] = fits
    m = fits[cfg["threshold"]]
    xi, xi_se = m.params["xi"], (m.se or {}).get("xi", math.nan)
    out["xi"], out["xi_ci"] = xi, (xi - Z95 * xi_se, xi + Z95 * xi_se)
    # ---- premiums with both bootstraps
    nP, nB, B = ctx.size(200_000, 20_000), ctx.size(20_000, 2_000), ctx.size(199, 19)
    with log.timed(f"{did}: premiums and bootstraps"):
        base = _premium_table(m, out["nu"], xi, nP, ctx.rng(f"{did}:premium"), xi_upper=_xi_upper(m))
        par_reps, yb_reps, par_xi = [], [], []
        g = ctx.rng(f"{did}:parametric bootstrap")
        # refits that raise or do not converge are excluded and counted (review findings O19, N27)
        par_fail = yb_fail = 0
        for _ in range(B):
            try:
                mb = m.refit(m.sample(g))
                if not mb.converged:
                    par_fail += 1
                    continue
                par_xi.append(mb.params["xi"])
                par_reps.append(_premium_table(mb, mb.params["nu"], mb.params["xi"], nB, g))
            except Exception:
                par_fail += 1
        g = ctx.rng(f"{did}:year-block bootstrap")
        yb_mu = {lv: [] for lv in cfg["levels"]}
        yb_xi = []
        for sz, pr in year_block_bootstrap(x, years, B, rng=g):
            for lv in cfg["levels"]:
                yb_mu[lv].append(np.sum(sz > lv) / Y)
            try:
                mb = fit_gpd_tail(sz, cfg["threshold"], periods=pr)
                if not mb.converged:
                    yb_fail += 1
                    continue
                yb_xi.append(mb.params["xi"])
                yb_reps.append(_premium_table(mb, mb.params["nu"], mb.params["xi"], nB, g))
            except Exception:
                yb_fail += 1
        fails = par_fail + yb_fail
        if fails:
            log.warn(f"{did}: {par_fail} parametric and {yb_fail} year-block bootstrap refits failed or did not converge")
        sens = {u: _premium_table(fits[u], out["nu"], fits[u].params["xi"], nP, ctx.rng(f"{did}:sensitivity:{u}"),
                                  xi_upper=_xi_upper(fits[u]))
                for u in cfg["sensitivity"]}
    labs, top, cnt = period_order_statistics(x, years, R_MAX)
    emp = {(r, tr): float(np.mean(f(top, r))) for r in range(1, R_MAX + 1) for tr, f in (("ecomor", ecomor_payout), ("lcr", lcr_payout))}
    out.update(base=base, par_reps=par_reps, yb_reps=yb_reps, par_xi=np.array(par_xi), yb_xi=np.array(yb_xi), sens=sens,
               emp=emp, yb_mu=yb_mu, B=B, fails=fails, par_fail=par_fail, yb_fail=yb_fail)
    return out


def _mean_text(p):
    if not math.isnan(p.mean):
        return f"{p.mean:.4g}"
    return "infinite" if p.xi is not None and p.xi >= 1 else "not reported (it may be infinite)"


def _pct(v):
    v = np.asarray(v, dtype=float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return (math.nan, math.nan)
    return (float(np.quantile(v, 0.025, method="inverted_cdf")), float(np.quantile(v, 0.975, method="inverted_cdf")))


def run(ctx):
    t_start = time.perf_counter()
    start = now_utc()
    log = RunLog()
    rep = Report("insurance", "Case study 3: ECOMOR and largest-claims treaties", ["poisson"], ctx.synthetic).bind(ctx.out)
    T, Fd = ctx.out / "tables", ctx.out / "figures"
    frames = {did: load_dataset(ctx, did, log, rep) for did in PORTFOLIOS}
    conv = [("secura:size_meur", np.asarray(frames["secura"]["size_eur"], dtype=float) / 1e6)] if frames["secura"] is not None else []
    # declared transforms (review finding O13): the excesses over every GPD threshold are guarded like the claims
    for did_, df_ in frames.items():
        if df_ is not None:
            x_ = _prepare(did_, df_)[0]
            for u_ in (PORTFOLIOS[did_]["threshold"],) + PORTFOLIOS[did_]["sensitivity"]:
                conv.append((f"{did_}:excess over {u_:g}", x_[x_ > u_] - u_))
    guard = guard_for(frames, conv)
    rep.set_guard(guard)   # the report text is checked too (review finding O13)
    apply_style()
    plt = _plt()
    res = {}
    for did, df in frames.items():
        if df is not None:
            res[did] = _portfolio(ctx, did, df, log)
    missing_req = [d for d, f in frames.items() if f is None]
    if not res:
        rep.limits_section("No decision: the required data sets are missing.", "Not assessed.", "Not assessed.")
        for s in ("Domain results", "Gates", "Coordinate"):
            rep.section(s, "Not assessed.")
        rep.provenance(provenance_rows(ctx, "insurance", list(PORTFOLIOS), FIXED, log, start, now_utc()))
        p = rep.write()
        log.write(ctx.out / "run_log.txt")
        return CaseResult("insurance", p, [], [], log.warnings, missing_req, [], time.perf_counter() - t_start)
    rejected = [did for did, r in res.items() if r["gate"].verdict == "rejected"]
    sens_sec = "sensitivity: stationarity or Poisson counts rejected"

    # ---- Table 3.1
    rows = []
    for did, r in res.items():
        c = r["cfg"]
        rows.append({"portfolio": c["label"], "claims": r["N"], "periods": r["Y"], "first_year": int(r["years"].min()),
                     "last_year": int(r["years"].max()), "reporting_threshold": c["reporting"], "unit": c["unit"],
                     "inflation_basis": c["inflation"], "claims_sharing_a_time": r["ties_time"]["tied"],
                     "tied_sizes": r["ties_x"]["tied"], "licence": "GPL (>= 2) (package DESCRIPTION)"})
    write_table(rows, T / "data_cards.csv", guard=guard, exempt=("reporting_threshold",))
    rep.table(T / "data_cards.csv", "Data cards of the two portfolios: claims, periods, reporting threshold, inflation "
              "basis, ties in time and in size, licence.", template="none", source="data", measure="no")

    # ---- Table 3.2
    rows = []
    gates = {}
    for did, r in res.items():
        g = r["gate"]
        gates[r["cfg"]["label"]] = g
        for t_, a in zip(g.tests, g.adjusted):
            rows.append({"portfolio": r["cfg"]["label"], "test": t_.name, "statistic": t_.statistic, "p_value": t_.p_value,
                         "holm_adjusted": a, "null": t_.null, "test_rejects": "yes" if a <= g.alpha else "no",
                         "verdict": g.verdict, "role": "gate"})
        for rc in r["records"]:
            rows.append({"portfolio": r["cfg"]["label"], "test": rc.name, "statistic": rc.statistic, "p_value": rc.p_value,
                         "holm_adjusted": math.nan, "null": rc.null, "test_rejects": "", "verdict": "", "role": "descriptive",
                         "expected": rc.details.get("expected")})
    write_table(rows, T / "gates.csv", guard=guard)
    rep.gates_section(gates, intro=("One Holm family per portfolio at alpha = 0.05: G1 (Kendall's tau between claim size "
                                    "and time), G2 (lag-1 rank autocorrelation; Danish only, the largest p-value over "
                                    "random orders of claims that share a date) and the dispersion test of the yearly "
                                    "counts above each level."))
    rep.table(T / "gates.csv", "Gate tests with raw and Holm-adjusted p-values, whether each test rejects at the "
              "Holm-adjusted level (test_rejects) and the verdict of the portfolio's family (verdict), followed by the "
              "descriptive record counts (k = 1, 2, 5; forward and backward), which do not enter the verdict.",
              template="none", source="data", measure="no", section="Gates")

    # ---- Table 3.3 retention
    rows = []
    for did, r in res.items():
        c = r["cfg"]
        m = r["fits"][c["threshold"]]
        for lv in c["levels"]:
            n = int(np.sum(r["x"] > lv))
            co = coord_from_exceedances(n, r["Y"], lv, n_total=r["N"])
            ybl, ybh = _pct(r["yb_mu"][lv])
            mu_model = r["nu"] * float(m.parent.sf(lv))
            for r1, r2 in TREATY_PAIRS:
                row = {"portfolio": c["label"], "t": lv, "claims_above": n, "mu": co.value, "mu_low": co.ci_low,
                       "mu_high": co.ci_high, "mu_yearblock_low": ybl, "mu_yearblock_high": ybh, "F_bar": co.prob,
                       "F_bar_low": co.prob_ci[0], "F_bar_high": co.prob_ci[1], "mu_model": mu_model, "r": r1, "r_prime": r2}
                if n == 0:
                    row.update({"measure": math.nan, "measure_low": math.nan, "measure_high": math.nan,
                                "cond_prob_n": math.nan, "cond_prob_m": math.nan, "note": "no exceedances"})
                else:
                    me = retention_from_coord(co, r1, r2)
                    row.update({"measure": me.value, "measure_low": me.ci_low, "measure_high": me.ci_high,
                                "cond_prob_n": me.cond_prob_n, "cond_prob_m": me.cond_prob_m, "note": ""})
                rows.append(row)
    ret_rows = rows
    write_table(rows, T / "retention.csv", guard=guard, exempt=("t", "r", "r_prime", "claims_above"))
    rep.table(T / "retention.csv", "At each retention level t (fixed in advance): claims above t, the expected number "
              "of claims above t per year mu with its Garwood interval (Poisson model) and year-block interval "
              "(approximate), F-bar(t) among the claims with its Clopper-Pearson interval, the model mu, and the "
              "retention measure D-bar_{r+1,r'+1}(mu) of treaties r and r' (Proposition E) with its end-point interval "
              "and the conditioning probabilities P(G_{r+1} < mu) and P(G_{r'+1} < mu).", template="F", source="data",
              measure="yes", section="Coordinate")

    # ---- Table 3.4 premiums
    rows = []
    for did, r in res.items():
        c = r["cfg"]
        for u, table in [(c["threshold"], r["base"])] + list(r["sens"].items()):
            main = u == c["threshold"]
            xi_u = r["fits"][u].params["xi"]
            for (rr, tr), p in sorted(table.items()):
                row = {"portfolio": c["label"], "threshold": u, "run": "main" if main else "threshold sensitivity",
                       "r": rr, "treaty": tr, "mean": p.mean, "sd": p.sd, "median": p.median, "q90": p.q90,
                       "mc_se_mean": p.mc_se_mean, "mc_se_median": p.mc_se_median, "p_fewer": p.p_fewer, "xi": xi_u,
                       "xi_upper_rule": p.xi_upper, "note": p.note}
                if main:
                    pm = _pct([rep_[(rr, tr)].median for rep_ in r["par_reps"]])
                    ym = _pct([rep_[(rr, tr)].median for rep_ in r["yb_reps"]])
                    row.update({"median_param_low": pm[0], "median_param_high": pm[1], "median_yearblock_low": ym[0],
                                "median_yearblock_high": ym[1], "empirical_mean_payout": r["emp"][(rr, tr)],
                                "xi_low": r["xi_ci"][0], "xi_high": r["xi_ci"][1],
                                "frac_param_xi_ge_0_5": float(np.mean(r["par_xi"] >= 0.5)) if r["par_xi"].size else math.nan,
                                "frac_param_xi_ge_1": float(np.mean(r["par_xi"] >= 1.0)) if r["par_xi"].size else math.nan,
                                "frac_yearblock_xi_ge_0_5": float(np.mean(r["yb_xi"] >= 0.5)) if r["yb_xi"].size else math.nan,
                                "bootstrap_B": r["B"], "bootstrap_failed_param": r["par_fail"],
                                "bootstrap_failed_yearblock": r["yb_fail"]})
                rows.append(row)
    prem_sec = sens_sec if rejected else "Domain results"
    write_table(rows, T / "premiums.csv", guard=guard,
                exempt=("threshold", "r", "bootstrap_B", "bootstrap_failed_param", "bootstrap_failed_yearblock"))
    rep.table(T / "premiums.csv", "Expected annual payout (none where xi or the upper 95 % Wald limit of xi, column "
              "xi_upper_rule, reaches 1), standard deviation (none where xi or that limit reaches 0.5), median and 90 % quantile with standard errors, the parametric and year-block bootstrap "
              "intervals of the median, P(N < r + 1) (a period with fewer than r + 1 claims has retention 0, so the ECOMOR treaty pays the sum of its claims), and the mean of the empirical yearly payouts, for ECOMOR and LCR "
              "treaties of order r = 1-10; then the threshold-sensitivity runs. The main rows give the number B of "
              "bootstrap replicates and how many parametric and year-block refits failed or did not converge; "
              "those are excluded from the intervals.", template="none", source="data",
              measure="no", section=prem_sec)

    # ---- Table 3.5 matched tails (Danish)
    mt_rows = []
    if "danish_fire" in res:
        r = res["danish_fire"]
        mu20 = float(np.sum(r["x"] > MATCH_LEVEL)) / r["Y"]
        mp_ = matched_parents(MATCH_LEVEL, mu20, [("genpareto", {"xi": r["xi"]}), ("lognormal", {"sigma": 1.0})],
                              kind="poisson", nu=r["nu"])
        gpd_up = _xi_upper(r["fits"][PORTFOLIOS["danish_fire"]["threshold"]])   # the point estimate if its SE is NaN
        for (fam, par), xi_use, xi_up in zip(mp_, (r["xi"], 0.0), (gpd_up, 0.0)):
            prem = {(p.r, p.treaty): p for p in ecomor_premium(par, r["nu"], R_MAX, ctx.size(200_000, 20_000), xi=xi_use,
                                                                 rng=ctx.rng(f"matched:{fam}"), xi_upper=xi_up)}
            for rr in range(1, R_MAX + 1):
                row = {"family": fam, "xi_rule": xi_use, "mu_at_20": r["nu"] * float(par.sf(MATCH_LEVEL)), "r": rr,
                       "ecomor_median": prem[(rr, "ecomor")].median, "ecomor_mean": prem[(rr, "ecomor")].mean,
                       "note": prem[(rr, "ecomor")].note}
                for r1, r2 in TREATY_PAIRS:
                    row[f"retention_{r1}{r2}"] = retention_kl(r1, r2, r["nu"] * float(par.sf(MATCH_LEVEL)))
                row["cond_prob_n"] = float(special.gammainc(2, mu20))
                row["cond_prob_m"] = float(special.gammainc(3, mu20))
                mt_rows.append(row)
        write_table(mt_rows, T / "matched_tails.csv", guard=guard, exempt=("r",))
        rep.table(T / "matched_tails.csv", f"A GPD tail (xi = {r['xi']:.3g}) and a lognormal tail (sigma = 1) matched "
                  f"to the Danish mu(20) = {mu20:.4g} claims per year: identical retention measures (Proposition E), "
                  "different ECOMOR premiums. The conditioning probabilities are those of the pair (1, 2).",
                  template="F", source="data", measure="yes",
                  section=sens_sec if "danish_fire" in rejected else "What it cannot do")
    _figures(ctx, rep, res, ret_rows, mt_rows, guard, plt, Fd, rejected, sens_sec)

    # ---- text
    parts, dom = [], []
    for did, r in res.items():
        c = r["cfg"]
        b = r["base"]
        e1, e5 = b[(1, "ecomor")], b[(5, "ecomor")]
        parts.append(f"{c['label']}: xi-hat = {r['xi']:.3g} (95 % Wald interval {r['xi_ci'][0]:.3g} to {r['xi_ci'][1]:.3g}) "
                     f"above {c['threshold']:g} {c['unit']}; gate {r['gate'].verdict}.")
        dom.append(f"- **{c['label']}** ({r['N']} claims in {r['Y']} years, nu-hat = {r['nu']:.4g} per year). ECOMOR "
                   f"r = 1: median {e1.median:.4g} {c['unit']}, mean {_mean_text(e1)}; "
                   f"r = 5: median {e5.median:.4g}. Empirical mean yearly ECOMOR payout for r = 1: "
                   f"{r['emp'][(1, 'ecomor')]:.4g}." + (f" {e1.note.rstrip('.')}." if e1.note else ""))
    rep.limits_section(
        decision=("The treaty order r through its expected annual cost and spread, and ECOMOR against LCR (Table 3.4). "
                  + " ".join(parts) + (" Because the gate rejects for " + " and ".join(PORTFOLIOS[d]['label'] for d in rejected)
                                       + ", the premiums are reported only as a sensitivity analysis." if rejected else "")),
        adds=("At a retention level defined by its expected exceedance count mu, the retention measure of treaties r and "
              "r' is D-bar_{r+1,r'+1}(mu) for every claim-size law (Proposition E): an exact, distribution-free reading "
              "under Poisson claim counts independent of the sizes (Table 3.3, Figure 3.3)."),
        cannot=("Two tails with the same mu(20) have identical retention measures but different ECOMOR premiums "
                "(Table 3.5, Figure 3.4): the measure says nothing about the size of the payouts. Claims from one "
                "fire may be dependent, which the Poisson model ignores; the year-block intervals are printed "
                "beside the Poisson-model ones for that reason."))
    rep.section("Domain results", "\n".join(dom))
    rep.section("Coordinate", "Retention levels with no exceedances print 'no exceedances' and no measure.")
    end = now_utc()
    rep.provenance(provenance_rows(ctx, "insurance", list(PORTFOLIOS), FIXED, log, start, end))
    path = rep.write()
    log.write(ctx.out / "run_log.txt")
    return CaseResult(case_id="insurance", report=path, figures=[f["name"] for f in rep.figures],
                      tables=[t["name"] for t in rep.tables], warnings=log.warnings, missing_required=missing_req,
                      missing_optional=[], seconds=time.perf_counter() - t_start)


def _figures(ctx, rep, res, ret_rows, mt_rows, guard, plt, Fd, rejected, sens_sec):
    n = len(res)
    # Figure 3.1 tail fit
    fig, axs = plt.subplots(n, 2, figsize=(7.0, 2.6 * n), constrained_layout=True, squeeze=False)
    dat = {}
    for i, (did, r) in enumerate(res.items()):
        c = r["cfg"]
        x = np.sort(r["x"])
        us = np.linspace(c["reporting"], np.quantile(x, 0.98), 50)
        me = np.array([np.mean(x[x > u] - u) for u in us])
        axs[i, 0].plot(us, me, "o-", color=PALETTE["blue"], ms=2.5)
        axs[i, 0].axvline(c["threshold"], color=PALETTE["grey"], ls=":", lw=0.8)
        axs[i, 0].set_xlabel(f"threshold u ({c['unit']})")
        axs[i, 0].set_ylabel("mean excess above u")
        m = r["fits"][c["threshold"]]
        above = us >= c["threshold"]
        slope = float(np.polyfit(us[above], me[above], 1)[0])
        xi0 = m.params["xi"]
        gpd_slope = xi0 / (1 - xi0) if xi0 < 1 else math.inf
        axs[i, 0].set_title(f"{c['label']}: slope {slope:.2g} above {c['threshold']:g} (GPD fit: {gpd_slope:.2g})")
        z = x[x > c["threshold"]] - c["threshold"]
        pp = np.arange(1, z.size + 1) / (z.size + 1)
        xi, sg = m.params["xi"], m.params["sigma"]
        qth = stats.genpareto.ppf(pp, xi, scale=sg)
        axs[i, 1].plot(qth, np.sort(z), "o", color=PALETTE["blue"], ms=2.5, mfc="none")
        lim = [0, max(qth.max(), z.max())]
        axs[i, 1].plot(lim, lim, color=PALETTE["grey"], lw=0.8)
        axs[i, 1].set_xlabel(f"fitted GPD quantile of the excess (xi = {xi:.3g})")
        axs[i, 1].set_ylabel("observed excess")
        axs[i, 1].set_title(f"GPD above {c['threshold']:g} {c['unit']}")
        panel_letter(axs[i, 0], "ac"[i])
        panel_letter(axs[i, 1], "bd"[i])
        dat[f"{did}_threshold_grid"] = us
        dat[f"{did}_mean_excess"] = me
        dat[f"{did}_plotting_position"] = pp
        dat[f"{did}_gpd_quantile"] = qth
    save_figure(fig, Fd / "tail_fit.png", dat, guard=guard, exempt=tuple(k for k in dat if k.endswith("threshold_grid")))
    plt.close(fig)
    rep.figure(Fd / "tail_fit.png", "Mean excess against threshold on a 50-point grid (a, c) and GPD quantile plots of "
               "the excesses above the fixed threshold (b, d; observations drawn in the image only, sources as in the "
               "data cards, GPL >= 2).")
    # Figure 3.2 premiums
    fig, axs = plt.subplots(1, n, figsize=(3.5 * n, 2.9), constrained_layout=True, squeeze=False)
    dat = {"r": np.arange(1, R_MAX + 1)}
    for i, (did, r) in enumerate(res.items()):
        ax = axs[0, i]
        c = r["cfg"]
        rr = np.arange(1, R_MAX + 1)
        for tr, col in (("ecomor", PALETTE["blue"]), ("lcr", PALETTE["orange"])):
            med = np.array([r["base"][(k, tr)].median for k in rr])
            par = np.array([_pct([rp[(k, tr)].median for rp in r["par_reps"]]) for k in rr])
            yb = np.array([_pct([rp[(k, tr)].median for rp in r["yb_reps"]]) for k in rr])
            mean = np.array([r["base"][(k, tr)].mean for k in rr])
            ax.fill_between(rr, par[:, 0], par[:, 1], color=col, alpha=0.2, lw=0)
            ax.plot(rr, yb[:, 0], ":", color=col, lw=0.8)
            ax.plot(rr, yb[:, 1], ":", color=col, lw=0.8)
            ax.plot(rr, med, "-o", color=col, ms=3, label=f"{tr.upper()} median")
            if np.all(np.isfinite(mean)):
                ax.plot(rr, mean, "s", color=col, ms=3, mfc="none", label=f"{tr.upper()} mean")
            dat[f"{did}_{tr}_median"] = med
            dat[f"{did}_{tr}_mean"] = mean
            dat[f"{did}_{tr}_param_low"], dat[f"{did}_{tr}_param_high"] = par[:, 0], par[:, 1]
            dat[f"{did}_{tr}_yearblock_low"], dat[f"{did}_{tr}_yearblock_high"] = yb[:, 0], yb[:, 1]
        ax.set_yscale("log")
        ax.set_xlabel("treaty order r")
        ax.set_ylabel(f"annual payout ({c['unit']})")
        q1 = dat[f"{did}_lcr_median"][0] / dat[f"{did}_ecomor_median"][0]
        q10 = dat[f"{did}_lcr_median"][-1] / dat[f"{did}_ecomor_median"][-1]
        ax.set_title(f"{c['label']}\nLCR/ECOMOR median ratio {q1:.2g} at r = 1, {q10:.2g} at r = 10")
        ax.legend(loc="lower right", fontsize=6)
        panel_letter(ax, "ab"[i])
    save_figure(fig, Fd / "premiums.png", dat, guard=guard, exempt=("r",))
    plt.close(fig)
    rep.figure(Fd / "premiums.png", "Median annual payout of ECOMOR and LCR treaties against the order r (lines), with the "
               "parametric bootstrap band (shaded) and the year-block bootstrap band (dotted); means as open squares "
               "where they are finite.", section=sens_sec if rejected else "Domain results")
    # Figure 3.3 retention measure
    mu = np.geomspace(1e-2, 1e2, 300)
    fig, axs = plt.subplots(1, n, figsize=(3.5 * n, 2.9), constrained_layout=True, squeeze=False)
    dat = {"mu": mu}
    for (r1, r2), col in zip(TREATY_PAIRS, SERIES):
        dat[f"retention_{r1}{r2}"] = retention_kl(r1, r2, mu)
    for i, (did, r) in enumerate(res.items()):
        ax = axs[0, i]
        for (r1, r2), col in zip(TREATY_PAIRS, SERIES):
            ax.plot(mu, dat[f"retention_{r1}{r2}"], color=col, label=f"treaties ({r1}, {r2})")
            for row in [w for w in ret_rows if w["portfolio"] == r["cfg"]["label"] and w["r"] == r1 and w["claims_above"] > 0]:
                y = row["measure"]
                ax.errorbar(row["mu"], y, xerr=[[row["mu"] - row["mu_low"]], [row["mu_high"] - row["mu"]]], fmt="o",
                            color=col, ms=3, lw=0.8, capsize=2)
        ax.set_xscale("log")
        ax.set_xlabel("mu: expected claims above t per year")
        ax.set_ylabel(r"retention measure $\bar D_{r+1,r'+1}(\mu)$ (nats)")
        ax.set_title(f"{r['cfg']['label']}: levels on the data-free curves")
        if i == 0:
            ax.legend(loc="upper left", fontsize=6)
        panel_letter(ax, "ab"[i])
    save_figure(fig, Fd / "retention_kl.png", dat, guard=guard, exempt=("mu",))
    plt.close(fig)
    rep.figure(Fd / "retention_kl.png", "Data-free retention measure of three treaty pairs against mu (Proposition E), with "
               "each portfolio's estimated mu(t) at the fixed retention levels and its Garwood interval.",
               section="Coordinate")
    # Figure 3.4 matched tails
    if mt_rows and "danish_fire" in res:
        r = res["danish_fire"]
        mu20 = float(np.sum(r["x"] > MATCH_LEVEL)) / r["Y"]
        mp_ = matched_parents(MATCH_LEVEL, mu20, [("genpareto", {"xi": r["xi"]}), ("lognormal", {"sigma": 1.0})],
                              kind="poisson", nu=r["nu"])
        xs = np.geomspace(2, 400, 300)
        fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8), constrained_layout=True)
        dat = {"x": xs}
        for (fam, par), col in zip(mp_, (PALETTE["blue"], PALETTE["orange"])):
            lam = r["nu"] * par.sf(xs)
            axs[0].plot(xs, lam, color=col, label=fam)
            dat[f"mu_{fam}"] = lam
            rows = [w for w in mt_rows if w["family"] == fam]
            axs[1].plot([w["r"] for w in rows], [w["ecomor_median"] for w in rows], "-o", color=col, ms=3, label=fam)
            dat[f"ecomor_median_{fam}"] = [w["ecomor_median"] for w in rows]
        axs[0].axvline(MATCH_LEVEL, color=PALETTE["grey"], ls=":", lw=0.8)
        axs[0].set_xscale("log")
        axs[0].set_yscale("log")
        axs[0].set_xlabel("claim size x (million DKK)")
        axs[0].set_ylabel("expected claims above x per year")
        axs[0].set_title(r"Two tails with equal $\mu(20)$")
        axs[0].legend()
        axs[1].set_xlabel("treaty order r")
        axs[1].set_ylabel("median ECOMOR payout (million DKK)")
        d1 = mt_rows[0]["ecomor_median"] / [w for w in mt_rows if w["family"] != mt_rows[0]["family"]][0]["ecomor_median"]
        axs[1].set_title(f"Equal retention measures, yet the r = 1\nmedian premiums differ {d1:.2g}-fold")
        panel_letter(axs[0], "a")
        panel_letter(axs[1], "b")
        save_figure(fig, Fd / "matched_tails.png", dat, guard=guard, exempt=("x",))
        plt.close(fig)
        rep.figure(Fd / "matched_tails.png", "A GPD tail and a lognormal tail matched to the Danish mu(20) (a): their "
                   "retention measures agree at every treaty pair (Table 3.5), while their ECOMOR premiums differ (b).",
                   section=sens_sec if "danish_fire" in rejected else "What it cannot do")
