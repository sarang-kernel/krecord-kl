#!/usr/bin/env python
"""Figures of the revised manuscript, generated from the library and the committed results.

Usage::

    python scripts/revision_figures.py [--out-dir manuscript/revised (to-submit)]

* ``fig_collapse``: H(t) for five parents against t and against s (Theorem 3.1).
* ``fig_monotone``: D_{n,m}(s) with the law d^2/(2 s^2), the past measure D-bar_{n,m}(u), and the
  retention measure of ECOMOR treaties against the expected number of claims above the
  retention (Section 6); computed with the library.
* ``fig_bounds``: H(t) with the hazard bound (Proposition 5.2) and the bound
  rho - 1 - ln rho (Theorem 5.3).
* ``fig_apps``: four panels read from ``results/apps/<case>/`` (case studies 1-4).

Each figure is written as PDF (for the manuscript) and PNG; the plotted series of
``fig_monotone`` and ``fig_apps`` are written beside them as CSV.  The figures are drawn at the
text width of the manuscript (6.6 in), so their type prints at its set size (8-9 pt, serif).
Figures 1 and 3 are drawn here, not with ``krecord_kl.plotting``, so that their labels follow
the numbering of the paper while ``src/`` stays as it was when the case studies were run.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["svg.hashsalt"] = "krecord-kl"
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

import krecord_kl as kk  # noqa: E402
from krecord_kl import bounds as kbd  # noqa: E402
from krecord_kl import parents as pa  # noqa: E402
from krecord_kl.measures import residual_kl  # noqa: E402
from krecord_kl.apps.report.style import PALETTE, SERIES, apply_style, panel_letter  # noqa: E402

APPS = ROOT / "results" / "apps"
PAIRS = [(2, 1), (3, 1), (5, 2), (1, 3), (2, 5)]
TREATIES = [(1, 2), (2, 3), (5, 6)]
WIDTH = 6.6  # \textwidth of the manuscript, in inches
PAPER_RC = {"font.family": "serif", "font.serif": ["DejaVu Serif"], "mathtext.fontset": "dejavuserif",
            "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
            "legend.title_fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8}
ROUTE_NAMES = {  # interval routes of case study 4, in the order of Figure S1(d) of the supplementary material, bottom to top
    "cp-upper": "Clopper–Pearson, upper records", "cp-lower": "Clopper–Pearson, lower records",
    "garwood-pass": "Garwood, stopping rule", "garwood-fixed": "Garwood, fixed length",
    "negbin-stopping": "Negative binomial stopping", "garwood-mu": "Garwood, claim rate",
    "product-limit": "Product limit", "np-bootstrap": "Nonparametric bootstrap",
    "weibull-param-bootstrap": "Weibull parametric bootstrap", "gev-return-level": "GEV return level"}


def paper_style():
    apply_style()
    matplotlib.rcParams.update(PAPER_RC)


def rows(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def save(fig, out, name, table=None, header=None):
    meta = {"Creator": "scripts/revision_figures.py", "CreationDate": None, "ModDate": None}
    fig.savefig(out / f"{name}.pdf", metadata=meta)
    fig.savefig(out / f"{name}.png", dpi=300, metadata={"Software": None})
    plt.close(fig)
    if table is not None:
        with open(out / f"{name}.csv", "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(header)
            for r in table:
                w.writerow([f"{x:.12g}" if isinstance(x, float) else x for x in r])


def fig_collapse(n=3, m=1, k=2):
    paper_style()
    parents = [(pa.Exponential(1.5), "Exponential, rate 1.5"), (pa.Weibull(2), "Weibull, shape 2"),
               (pa.FiniteRange(2, 3), "Finite range, a = 2, b = 3"), (pa.power2x(), "f(x) = 2x on (0, 1]"),
               (pa.Weibull(0.5), "Weibull, shape 0.5")]
    fig, (a, b) = plt.subplots(1, 2, figsize=(WIDTH, 2.9), constrained_layout=True)
    for (P, lab), col in zip(parents, SERIES):
        hi = P.upper if np.isfinite(P.upper) else 3.0
        t = np.linspace(0.0, hi * (0.985 if np.isfinite(P.upper) else 1.0), 200)[1:]
        h = residual_kl(P, n, m, k, t)
        a.plot(t, h, color=col, label=lab)
        b.plot(P.s_of_t(t, k), h, color=col, lw=3.0, alpha=0.45)
    ss = np.logspace(-2, 2, 300)
    b.plot(ss, kk.D(n, m, ss), color="black", lw=0.9, ls="--")
    b.text(9, float(kk.D(n, m, 9.0)) * 1.8, f"$D_{{{n},{m}}}(s)$")
    a.set_xlabel("$t$")
    a.set_ylabel("$H(t)$")
    a.set_title(f"against $t$, $(n,m,k)=({n},{m},{k})$")
    a.set_xlim(0, 3.0)
    a.legend(loc="upper right")
    b.set_xscale("log")
    b.set_yscale("log")
    b.set_xlabel(r"$s=-k\ln\bar F(t)$")
    b.set_ylabel("$H(t)$")
    b.set_title("against $s$: one curve")
    panel_letter(a, "a")
    panel_letter(b, "b")
    return fig


def fig_bounds(k=2):
    paper_style()
    P = pa.Exponential(1.5)
    t = np.linspace(0.03, 2.0, 120)
    fig, axs = plt.subplots(1, 2, figsize=(WIDTH, 2.9), constrained_layout=True)
    for ax, (n, m), title, ylim in [(axs[0], (2, 5), "$n<m$", (0.0, 6.0)),
                                    (axs[1], (3, 1), "$n>m$", (-1.2, 3.0))]:
        hb = [kbd.residual_hazard_bound(P, n, m, k, x) for x in t]
        db = [kbd.residual_derivative_bound(P, n, m, k, x) for x in t]
        ax.plot(t, [b.value for b in hb], color=SERIES[0], label="$H(t)$")
        ax.plot(t, [b.bound for b in hb], color=SERIES[1], ls="--",
                label=r"$\ln(\lambda_{n,k}/\lambda_{m,k})$" + (" (upper)" if n < m else r" (lower, $\leq 0$)"))
        ax.plot(t, [b.bound for b in db], color=SERIES[2], ls="-.", label=r"$\varrho-1-\ln\varrho$ (upper)")
        ax.axhline(0, color="0.5", lw=0.6)
        ax.set_ylim(*ylim)
        ax.set_xlabel("$t$")
        ax.set_ylabel("$H(t)$ and bounds")
        ax.set_title(f"$(n,m)=({n},{m})$, {title}")
        ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="none", framealpha=1.0)
    panel_letter(axs[0], "a")
    panel_letter(axs[1], "b")
    return fig


def fig_monotone():
    paper_style()
    fig, axs = plt.subplots(1, 3, figsize=(WIDTH, 2.9), constrained_layout=True)
    table = []
    s = np.logspace(-3, 3, 241)
    ax = axs[0]
    for (n, m), col in zip(PAIRS, SERIES):
        y = np.asarray(kk.D(n, m, s), dtype=float)
        ax.plot(s, y, color=col, label=f"({n}, {m})")
        ax.plot(s[s >= 5], (n - m) ** 2 / (2 * s[s >= 5] ** 2), color=col, ls="--", lw=0.7)
        table += [("D", n, m, float(a), float(b)) for a, b in zip(s, y)]
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-7, 3)
    ax.set_xlabel("$s$")
    ax.set_ylabel(r"$D_{n,m}(s)$")
    ax.set_title("residual measure")
    ax.legend(title="$(n,m)$", loc="lower left")
    panel_letter(ax, "a")
    ax = axs[1]
    for (n, m), col in zip(PAIRS, SERIES):
        y = np.array([float(kk.D_past(n, m, float(u))) for u in s])
        ax.plot(s, y, color=col)
        ax.axhline(float(kk.total_kl(n, m)), color=col, ls=":", lw=0.7)
        table += [("D_past", n, m, float(a), float(b)) for a, b in zip(s, y)]
    ax.set_xscale("log")
    ax.set_xlabel("$u$")
    ax.set_ylabel(r"$\bar D_{n,m}(u)$")
    ax.set_title("past measure")
    panel_letter(ax, "b")
    ax = axs[2]
    mu = np.logspace(-2, 2, 161)
    for (r, rp), col in zip(TREATIES, SERIES):
        y = np.array([float(kk.D_past(r + 1, rp + 1, float(x))) for x in mu])
        ax.plot(mu, y, color=col, label=f"({r}, {rp})")
        table += [("retention", r + 1, rp + 1, float(a), float(b)) for a, b in zip(mu, y)]
    ax.set_xscale("log")
    ax.set_xlabel(r"$\mu = \nu\bar F(t)$")
    ax.set_ylabel(r"$\bar D_{r+1,r'+1}(\mu)$")
    ax.set_title("ECOMOR retentions")
    ax.legend(title="$(r,r')$", loc="upper left")
    panel_letter(ax, "c")
    return fig, table, ["measure", "n", "m", "coordinate", "value"]


def fig_apps():
    paper_style()
    fig = plt.figure(figsize=(WIDTH, 5.6), layout="constrained")
    top, bottom = fig.subfigures(2, 1)
    axs = np.array([top.subplots(1, 2), bottom.subplots(1, 2, width_ratios=[1.0, 1.3])])
    table = []
    # a: case study 1, matched parents
    ax = axs[0, 0]
    mp_ = rows(APPS / "reliability/figures/matched_parents.csv")
    mt = {r["family"]: r for r in rows(APPS / "reliability/tables/matched_parents.csv")}
    t = np.array([float(r["t"]) for r in mp_])
    for fam, col in zip(("weibull", "lognormal", "gamma"), SERIES):
        y = np.array([float(r[f"cdf_{fam}"]) for r in mp_])
        ax.plot(t, y, color=col, label=f"{fam.capitalize()} (B1 life {float(mt[fam]['B1_life']):.3f})")
        table += [("a", fam, float(a), float(b)) for a, b in zip(t, y)]
    t0 = 1.0
    ax.axvline(t0, color="black", ls=":", lw=0.7)
    ax.set_yscale("log")
    ax.set_xlabel("load $t$")
    ax.set_ylabel("fraction broken $F(t)$")
    meas = {round(float(r["measure_21"]), 4) for r in mt.values()}
    assert len(meas) == 1
    ax.set_title(f"same $F(1)$, same measure {meas.pop():.3f}")
    ax.legend(loc="lower right")
    panel_letter(ax, "a")
    # b: case study 2, power against a trend (curves labelled directly, in empty parts of the panel)
    ax = axs[0, 1]
    tp = rows(APPS / "climate/figures/trend_power.csv")
    sl = np.array([float(r["slope"]) for r in tp])
    for key, lab, col, xy, ha in (("G1", "Mann–Kendall\n(G1)", SERIES[0], (0.0075, 0.92), "right"),
                                  ("record_trend_k3", "Record trend\ntest, k = 3", SERIES[1], (0.0205, 0.50), "right"),
                                  ("record_count_k1", "Upper record\ncount, k = 1", SERIES[2], (0.0205, 0.21), "right")):
        y = np.array([float(r[f"power_{key}"]) for r in tp])
        se = np.array([float(r[f"se_{key}"]) for r in tp])
        ax.errorbar(sl, y, yerr=2 * se, color=col, marker="o", ms=2.5, capsize=1.5)
        ax.text(*xy, lab, color=col, ha=ha, va="center", fontsize=8)
        table += [("b", key, float(a), float(b)) for a, b in zip(sl, y)]
    ax.axhline(0.05, color="black", ls=":", lw=0.7)
    ax.set_xticks([0.0, 0.01, 0.02], ["0", "0.01", "0.02"])
    ax.set_xlabel("trend (SD per year)")
    ax.set_ylabel("rejection rate")
    ax.set_title("power, 100 annual maxima")
    panel_letter(ax, "b")

    # c: case study 3, matched tails
    ax = axs[1, 0]
    mt3 = rows(APPS / "insurance/figures/matched_tails.csv")
    tab3 = rows(APPS / "insurance/tables/matched_tails.csv")
    x = np.array([float(r["x"]) for r in mt3])
    for fam, lab, col in (("genpareto", "GPD", SERIES[0]), ("lognormal", "Lognormal", SERIES[1])):
        y = np.array([float(r[f"mu_{fam}"]) for r in mt3])
        med = [float(r["ecomor_median"]) for r in tab3 if r["family"] == fam and r["r"] == "1"]
        assert len(med) == 1
        ax.plot(x, y, color=col, label=f"{lab}, median {med[0]:.3g}")
        table += [("c", fam, float(a), float(b)) for a, b in zip(x, y)]
    ret = {round(float(r["retention_12"]), 3) for r in tab3 if r["r"] == "1"}
    assert len(ret) == 1
    ax.axvline(20.0, color="black", ls=":", lw=0.7)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("retention $t$ (million DKK)")
    ax.set_ylabel(r"claims per year above $t$, $\mu(t)$")
    ax.set_title(f"same $\\mu(20)$, same measure {ret.pop():.3f}")
    ax.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="none", framealpha=1.0)
    panel_letter(ax, "c")
    # d: case study 4, coverage
    ax = axs[1, 1]
    cov = rows(APPS / "design/tables/coverage.csv")
    routes = list(ROUTE_NAMES)
    assert {r["route"] for r in cov} == set(routes)
    rng = np.random.default_rng(20261204)
    for i, rt in enumerate(routes):
        for r in (r for r in cov if r["route"] == rt):
            c_, se = float(r["coverage"]), float(r["coverage_se"])
            short = c_ < float(r["nominal"]) - 3 * se
            yy = i + rng.uniform(-0.2, 0.2)
            ax.errorbar(c_, yy, xerr=2 * se, fmt="x" if short else "o", ms=3 if short else 2,
                        color=PALETTE["vermillion"] if short else SERIES[0], capsize=0, lw=0.6)
            table.append(("d", rt, c_, se))
    ax.axvline(0.95, color="black", ls=":", lw=0.7)
    ax.set_yticks(range(len(routes)), [ROUTE_NAMES[r] for r in routes])
    ax.set_xlabel("coverage (nominal 95%)", loc="right")
    nshort = sum(float(r["coverage"]) < float(r["nominal"]) - 3 * float(r["coverage_se"]) for r in cov)
    ax.set_title(f"{len(cov)} cells, {nshort} short")
    panel_letter(ax, "d")
    return fig, table, ["panel", "series", "x", "y"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", default=str(ROOT / "manuscript" / "revised (to-submit)"))
    a = ap.parse_args(argv)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    save(fig_collapse(), out, "fig_collapse")
    fig, tab, hdr = fig_monotone()
    save(fig, out, "fig_monotone", tab, hdr)
    save(fig_bounds(), out, "fig_bounds")
    fig, tab, hdr = fig_apps()
    save(fig, out, "fig_apps", tab, hdr)
    print("wrote fig_collapse, fig_monotone, fig_bounds, fig_apps (PDF and PNG) to", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
