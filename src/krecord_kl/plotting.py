"""Figures (needs matplotlib).  ``write_all(out_dir)`` writes every figure as PNG.

* fig_collapse: H(t) for five parents against t, and against s = -k ln Fbar(t). Plotted
  against s, all five lie on the single curve D_{n,m}(s) (Proposition A).
* fig_D_curves: D_{n,m}(s) for several (n, m), with the large-s law (n - m)^2/(2 s^2).
* fig_example_5_1: Example 5.1, the printed bounds against the true values.
* fig_bounds: H(t) with the corrected bounds (hazard bound and Corollary D).
* fig_numerics: relative error of the double-precision backend and of the plain closed form.
"""
from __future__ import annotations

import contextlib
import math
import os

import numpy as np

from . import divergence as dv
from . import paper
from . import parents as pa
from .measures import residual_kl

# Okabe-Ito palette (colour-blind safe)
C = {"blue": "#0072B2", "orange": "#E69F00", "green": "#009E73", "red": "#D55E00",
     "purple": "#CC79A7", "sky": "#56B4E9", "grey": "#7F7F7F", "black": "#000000"}
SIZES = (8, 7, 6)


@contextlib.contextmanager
def _style():
    import matplotlib as mpl

    rc = {"font.size": SIZES[0], "axes.titlesize": SIZES[0], "axes.labelsize": SIZES[0],
          "legend.fontsize": SIZES[1], "xtick.labelsize": SIZES[2], "ytick.labelsize": SIZES[2],
          "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left",
          "savefig.dpi": 300, "figure.dpi": 100, "lines.linewidth": 1.4}
    with mpl.rc_context(rc):
        yield


def _letter(ax, s):
    ax.text(-0.14, 1.06, s, transform=ax.transAxes, fontsize=SIZES[0] + 2, fontweight="bold", va="bottom")


def fig_collapse(n=3, m=1, k=2):
    import matplotlib.pyplot as plt

    parents = [(pa.Exponential(1.5), C["blue"]), (pa.Weibull(2), C["orange"]), (pa.FiniteRange(2, 3), C["green"]),
               (pa.power2x(), C["red"]), (pa.Weibull(0.5), C["purple"])]
    with _style():
        fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.8))
        for P, col in parents:
            hi = P.upper if math.isfinite(P.upper) else 3.0
            t = np.linspace(0.0, hi * (0.985 if math.isfinite(P.upper) else 1.0), 200)[1:]
            h = residual_kl(P, n, m, k, t)
            s = P.s_of_t(t, k)
            a.plot(t, h, color=col, label=P.name)
            b.plot(s, h, color=col, lw=3.0, alpha=0.45)
        ss = np.logspace(-2, 2, 300)
        b.plot(ss, dv.D(n, m, ss), color=C["black"], lw=0.9, ls="--")
        b.text(12, float(dv.D(n, m, 12.0)) * 1.6, f"D$_{{{n},{m}}}$(s)", fontsize=SIZES[1])
        a.set_xlabel("t")
        a.set_ylabel("H(t)")
        a.set_title(f"H(t) differs between parents (n={n}, m={m}, k={k})")
        a.set_xlim(0, 3.0)
        a.legend(frameon=False, loc="upper right")
        b.set_xscale("log")
        b.set_yscale("log")
        b.set_xlabel("s = −k ln F̄(t)")
        b.set_title("Against s, all lie on one curve")
        _letter(a, "a")
        _letter(b, "b")
        fig.tight_layout()
    return fig


def fig_D_curves():
    import matplotlib.pyplot as plt

    pairs = [((2, 1), C["blue"]), ((3, 1), C["orange"]), ((5, 2), C["green"]), ((1, 3), C["red"]), ((2, 5), C["purple"])]
    s = np.logspace(-3, 4, 400)
    with _style():
        fig, ax = plt.subplots(figsize=(3.8, 3.0))
        for (n, m), col in pairs:
            v = dv.D(n, m, s)
            ax.plot(s, v, color=col, label=f"(n, m) = ({n}, {m})")
            ax.plot(s[s > 30], (n - m) ** 2 / (2 * s[s > 30] ** 2), color=col, lw=0.8, ls=":")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("s")
        ax.set_ylabel("D$_{n,m}$(s)")
        ax.set_title("D falls from H$_{tot}$ to 0 like (n−m)²/(2s²)")
        ax.legend(frameon=False, loc="lower left")
        fig.tight_layout()
    return fig


def fig_example_5_1(n=3, m=1, k=2, a=1.5):
    import matplotlib.pyplot as plt
    import mpmath as mp

    t = np.linspace(0.02, 2.5, 160)
    H, rhs1, rhs2 = [], [], []
    for x in t:
        c1, c2 = paper.example_5_1(n, m, k, a, x, dps=20)
        H.append(float(c1.true))
        rhs1.append(float(c1.claimed))
        rhs2.append(float(c2.claimed))
    tot = dv.total_kl(n, m)
    tstar = float(mp.e ** mp.digamma(n)) / (k * a)
    with _style():
        fig, (p, q) = plt.subplots(1, 2, figsize=(7.2, 2.8))
        p.plot(t, H, color=C["blue"], label="true H(t)")
        p.plot(t, rhs1, color=C["red"], ls="--", label="claimed upper bound")
        p.axhline(0, color=C["grey"], lw=0.6)
        p.set_xlabel("t")
        p.set_ylabel(f"n={n}, m={m}, k={k}, a={a}")
        p.set_title("Claimed upper bound lies below H")
        p.legend(frameon=False, loc="lower right")
        q.axhline(tot, color=C["blue"], label="true H$_{tot}$")
        q.plot(t, rhs2, color=C["red"], ls="--", label="claimed lower bound")
        q.axvline(tstar, color=C["grey"], lw=0.6, ls=":", label=f"t* = e$^{{ψ({n})}}$/(ka) = {tstar:.3f}")
        q.set_xlabel("t")
        q.set_title("Claimed lower bound fails for t > t*")
        q.legend(frameon=False, loc="lower right")
        _letter(p, "a")
        _letter(q, "b")
        fig.tight_layout()
    return fig


def fig_bounds(k=2):
    import matplotlib.pyplot as plt

    from . import bounds as bd

    P = pa.Exponential(1.5)
    t = np.linspace(0.03, 2.0, 120)
    with _style():
        fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.0))
        for ax, (n, m), title in [(axs[0], (2, 5), "n < m: two upper bounds"),
                                  (axs[1], (3, 1), "n > m: Corollary D is the upper bound")]:
            hb = [bd.residual_hazard_bound(P, n, m, k, x) for x in t]
            db = [bd.residual_derivative_bound(P, n, m, k, x) for x in t]
            ax.plot(t, [b.value for b in hb], color=C["blue"], label="H(t)")
            ax.plot(t, [b.bound for b in hb], color=C["orange"], ls="--",
                    label="ln(λ$_n$/λ$_m$)" + (" (upper bound)" if n < m else " (lower bound, ≤ 0)"))
            ax.plot(t, [b.bound for b in db], color=C["green"], ls="-.", label="ρ − 1 − ln ρ (Corollary D)")
            ax.axhline(0, color=C["grey"], lw=0.6)
            ax.set_xlabel("t")
            ax.set_title(f"{title} (n={n}, m={m})")
            ax.legend(frameon=False, loc="upper right")
            top = max(b.bound for b in db[5:]) * 1.15
            ax.set_ylim(min(0.0, min(b.bound for b in hb)) if n < m else -1.0, top)
        axs[0].set_ylabel(f"exponential(1.5), k={k}")
        _letter(axs[0], "a")
        _letter(axs[1], "b")
        fig.tight_layout()
    return fig


def fig_numerics():
    import matplotlib.pyplot as plt

    from .verification import _closed_scaled_f64

    s = np.logspace(-4, 7, 70)
    with _style():
        fig, ax = plt.subplots(figsize=(4.2, 3.2))
        for (n, m), col in [((3, 1), C["blue"]), ((2, 5), C["orange"])]:
            ref = np.array([float(dv.D(n, m, x, backend="mp", dps=25)) for x in s])
            lib = np.abs(dv.D(n, m, s) - ref) / ref
            closed = np.array([abs(_closed_scaled_f64(n, m, x) - r) / r for x, r in zip(s, ref)])
            ax.plot(s, np.maximum(lib, 1e-17), color=col, marker="o", ms=2.5, lw=0.8, label=f"library, (n, m) = ({n}, {m})")
            ax.plot(s, np.maximum(closed, 1e-17), color=col, ls="--", lw=0.9, label=f"plain closed form, ({n}, {m})")
        ax.axhline(1e-10, color=C["grey"], lw=0.6, ls=":")
        ax.text(2e-4, 1.5e-10, "target 10$^{-10}$", fontsize=SIZES[1], color=C["grey"])
        ax.set_xscale("log")
        ax.set_yscale("log")
        from matplotlib.ticker import LogLocator
        ax.yaxis.set_major_locator(LogLocator(base=10, numticks=6))
        ax.xaxis.set_major_locator(LogLocator(base=10, numticks=7))
        ax.set_xlabel("s")
        ax.set_ylabel("relative error (lower is better)", labelpad=6)
        ax.set_title("Double-precision accuracy of D")
        ax.legend(frameon=False, loc="upper left")
        fig.tight_layout()
    return fig


FIGURES = {
    "fig_collapse.png": fig_collapse,
    "fig_D_curves.png": fig_D_curves,
    "fig_example_5_1.png": fig_example_5_1,
    "fig_bounds.png": fig_bounds,
    "fig_numerics.png": fig_numerics,
}


def write_all(out_dir="results/figures"):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(out_dir, exist_ok=True)
    out = []
    for name, fn in FIGURES.items():
        fig = fn()
        path = os.path.join(out_dir, name)
        fig.savefig(path, bbox_inches="tight")
        plt.close(fig)
        out.append(path)
    return out
