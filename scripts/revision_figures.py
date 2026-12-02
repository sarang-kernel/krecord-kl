#!/usr/bin/env python
"""Figures of the revised manuscript, generated from the library and the committed results.

Usage::

    python scripts/revision_figures.py [--out-dir manuscript/revised]

* ``fig_collapse``: ``krecord_kl.plotting.fig_collapse`` (Proposition A).
* ``fig_monotone``: D_{n,m}(s) with the law d^2/(2 s^2) (Proposition B), the past measure
  D-bar_{n,m}(u) (Proposition B'), and the retention measure of ECOMOR treaties against the
  expected number of claims above the retention (Proposition E); computed with the library.
* ``fig_bounds``: ``krecord_kl.plotting.fig_bounds`` (Corollary D and the hazard bound).
* ``fig_apps``: four panels read from ``results/apps/<case>/`` (case studies 1-4).

Each figure is written as PDF (for the manuscript) and PNG; the plotted series of the new
figures are written beside them as CSV.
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
from krecord_kl import plotting as kpl  # noqa: E402
from krecord_kl.apps.report.style import PALETTE, SERIES, apply_style, panel_letter  # noqa: E402

APPS = ROOT / "results" / "apps"
PAIRS = [(2, 1), (3, 1), (5, 2), (1, 3), (2, 5)]
TREATIES = [(1, 2), (2, 3), (5, 6)]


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


def fig_monotone():
    apply_style()
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.6), constrained_layout=True)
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
    ax.set_xlabel("s")
    ax.set_ylabel(r"$D_{n,m}(s)$")
    ax.set_title("residual measure (dashed: $d^2/(2s^2)$)")
    ax.legend(title="(n, m)", fontsize=5.5, title_fontsize=5.5, loc="lower left", frameon=False)
    panel_letter(ax, "a")
    ax = axs[1]
    for (n, m), col in zip(PAIRS, SERIES):
        y = np.array([float(kk.D_past(n, m, float(u))) for u in s])
        ax.plot(s, y, color=col)
        ax.axhline(float(kk.total_kl(n, m)), color=col, ls=":", lw=0.7)
        table += [("D_past", n, m, float(a), float(b)) for a, b in zip(s, y)]
    ax.set_xscale("log")
    ax.set_xlabel("u")
    ax.set_ylabel(r"$\bar D_{n,m}(u)$")
    ax.set_title(r"past measure (dotted: $H_{\rm tot}$)")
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
    ax.legend(title="(r, r')", fontsize=5.5, title_fontsize=5.5, loc="upper left", frameon=False)
    panel_letter(ax, "c")
    return fig, table, ["measure", "n", "m", "coordinate", "value"]


def fig_apps():
    apply_style()
    fig, axs = plt.subplots(2, 2, figsize=(7.0, 5.0), constrained_layout=True)
    table = []
    # a: case study 1, matched parents
    ax = axs[0, 0]
    mp_ = rows(APPS / "reliability/figures/matched_parents.csv")
    mt = {r["family"]: r for r in rows(APPS / "reliability/tables/matched_parents.csv")}
    t = np.array([float(r["t"]) for r in mp_])
    for fam, col in zip(("weibull", "lognormal", "gamma"), SERIES):
        y = np.array([float(r[f"cdf_{fam}"]) for r in mp_])
        ax.plot(t, y, color=col, label=f"{fam} (B1 life {float(mt[fam]['B1_life']):.3f})")
        table += [("a", fam, float(a), float(b)) for a, b in zip(t, y)]
    t0 = 1.0
    ax.axvline(t0, color="black", ls=":", lw=0.7)
    ax.set_yscale("log")
    ax.set_xlabel("load t")
    ax.set_ylabel("fraction broken F(t)")
    meas = {round(float(r["measure_21"]), 4) for r in mt.values()}
    assert len(meas) == 1
    ax.set_title(f"same F(1.0), same measure {meas.pop():.4f}")
    ax.legend(fontsize=5.5, loc="lower right", frameon=False)
    panel_letter(ax, "a")
    # b: case study 2, power against a trend
    ax = axs[0, 1]
    tp = rows(APPS / "climate/figures/trend_power.csv")
    sl = np.array([float(r["slope"]) for r in tp])
    for key, lab, col in (("G1", "Mann-Kendall (G1)", SERIES[0]), ("record_trend_k3", "record trend test, k = 3", SERIES[1]),
                          ("record_count_k1", "upper record count, k = 1", SERIES[2])):
        y = np.array([float(r[f"power_{key}"]) for r in tp])
        se = np.array([float(r[f"se_{key}"]) for r in tp])
        ax.errorbar(sl, y, yerr=2 * se, color=col, marker="o", ms=2.5, capsize=1.5, label=lab)
        table += [("b", key, float(a), float(b)) for a, b in zip(sl, y)]
    ax.axhline(0.05, color="black", ls=":", lw=0.7)
    ax.set_xticks([0.0, 0.005, 0.01, 0.015, 0.02], ["0", "0.005", "0.010", "0.015", "0.020"])
    ax.set_xlabel("trend (SD per year)")
    ax.set_ylabel("rejection rate")
    ax.set_title("power, 100 annual maxima")
    ax.legend(fontsize=5.5, loc="lower right", bbox_to_anchor=(1.0, 0.12), frameon=False)
    panel_letter(ax, "b")
    # c: case study 3, matched tails
    ax = axs[1, 0]
    mt3 = rows(APPS / "insurance/figures/matched_tails.csv")
    tab3 = rows(APPS / "insurance/tables/matched_tails.csv")
    x = np.array([float(r["x"]) for r in mt3])
    for fam, lab, col in (("genpareto", "GPD", SERIES[0]), ("lognormal", "lognormal", SERIES[1])):
        y = np.array([float(r[f"mu_{fam}"]) for r in mt3])
        med = [float(r["ecomor_median"]) for r in tab3 if r["family"] == fam and r["r"] == "1"]
        assert len(med) == 1
        ax.plot(x, y, color=col, label=f"{lab} (ECOMOR r = 1 median {med[0]:.3g})")
        table += [("c", fam, float(a), float(b)) for a, b in zip(x, y)]
    ret = {round(float(r["retention_12"]), 3) for r in tab3 if r["r"] == "1"}
    assert len(ret) == 1
    ax.axvline(20.0, color="black", ls=":", lw=0.7)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("retention t (million DKK)")
    ax.set_ylabel(r"claims per year above t, $\mu(t)$")
    ax.set_title(f"same $\\mu(20)$, same retention measure {ret.pop():.3f}")
    ax.legend(fontsize=5.5, loc="lower left", frameon=False)
    panel_letter(ax, "c")
    # d: case study 4, coverage
    ax = axs[1, 1]
    cov = rows(APPS / "design/tables/coverage.csv")
    routes = sorted({r["route"] for r in cov})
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
    ax.set_yticks(range(len(routes)), routes)
    ax.set_xlabel("estimated coverage of nominal 95 % intervals")
    nshort = sum(float(r["coverage"]) < float(r["nominal"]) - 3 * float(r["coverage_se"]) for r in cov)
    ax.set_title(f"{len(cov)} cells, {nshort} short by design (crosses)")
    panel_letter(ax, "d")
    return fig, table, ["panel", "series", "x", "y"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", default=str(ROOT / "manuscript" / "revised"))
    a = ap.parse_args(argv)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    save(kpl.fig_collapse(), out, "fig_collapse")
    fig, tab, hdr = fig_monotone()
    save(fig, out, "fig_monotone", tab, hdr)
    save(kpl.fig_bounds(), out, "fig_bounds")
    fig, tab, hdr = fig_apps()
    save(fig, out, "fig_apps", tab, hdr)
    print("wrote fig_collapse, fig_monotone, fig_bounds, fig_apps (PDF and PNG) to", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
