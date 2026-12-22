#!/usr/bin/env python
"""Draw Figure 1 of the corrected manuscript from library output.

Usage::

    python scripts/manuscript_figure.py [--out-dir manuscript/corrected (record-only)]

Writes ``fig_bounds.pdf`` (included by corrected.tex) and ``fig_bounds.png`` (preview).
The parameters (rate a, k and the two (n, m) pairs) are those of Example 5.1, read
from ``manuscript_numbers.EX_A`` so that the figure and Table 2 cannot disagree.
Curves are evaluated with the double-precision backend of ``krecord_kl``:

* H(t) = residual_kl(Exponential(a), n, m, k, t);
* ln(lambda_n/lambda_m) = ln hazard_ratio(...), bound (5.1);
* rho - 1 - ln rho with rho = 1/hazard_ratio(...).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from krecord_kl import measures as km  # noqa: E402
from krecord_kl.parents import Exponential  # noqa: E402
from manuscript_numbers import EX_A  # noqa: E402

# Okabe-Ito colours: one colour per quantity, the same in both panels.
COL = {"H": "#000000", "hazard": "#E69F00", "rho": "#009E73"}
SIZES = (9, 8, 8)  # base (titles, axis labels, series labels), annotation, ticks


def curves(P, n, m, k, t):
    H = np.array([km.residual_kl(P, n, m, k, x) for x in t])
    ratio = np.array([km.hazard_ratio(P, n, m, k, x) for x in t])
    L = np.log(ratio)
    rho = 1.0 / ratio
    R = rho - 1.0 - np.log(rho)
    assert np.all(H <= R * (1 + 1e-12)), "rho - 1 - ln rho must bound H"
    if n < m:
        assert np.all(H <= L * (1 + 1e-12)) and np.all(R <= L), "n < m: (5.1) holds, rho bound sharper"
    else:
        assert np.all(L <= 0) and np.all(H >= L), "n > m: (5.1) reversed and non-positive"
    return H, L, R


def visible_texts(fig, r):
    """Text artists that are drawn: tick labels only for ticks inside the view limits."""
    ticks = set()
    for ax in fig.axes:
        for axis, lim in ((ax.xaxis, ax.get_xlim()), (ax.yaxis, ax.get_ylim())):
            lo, hi = min(lim), max(lim)
            for tick in axis.get_major_ticks():
                if not (lo - 1e-9 <= tick.get_loc() <= hi + 1e-9):
                    ticks.add(tick.label1)
                    ticks.add(tick.label2)
    return [(t, t.get_window_extent(r)) for t in fig.findobj(matplotlib.text.Text)
            if t.get_text().strip() and t.get_visible() and t not in ticks]


def overlaps(fig):
    r = fig.canvas.get_renderer()
    texts = visible_texts(fig, r)
    bad = [(a.get_text(), b.get_text()) for i, (a, ba) in enumerate(texts)
           for b, bb in texts[i + 1:] if ba.overlaps(bb)]
    fb = fig.bbox
    outside = [t.get_text() for t, bt in texts
               if bt.x0 < fb.x0 - 1 or bt.y0 < fb.y0 - 1 or bt.x1 > fb.x1 + 1 or bt.y1 > fb.y1 + 1]
    return bad, outside


def draw(out_dir):
    plt.rcParams.update({
        "font.size": SIZES[0], "axes.titlesize": SIZES[0], "axes.labelsize": SIZES[0],
        "xtick.labelsize": SIZES[2], "ytick.labelsize": SIZES[2], "legend.fontsize": SIZES[1],
        "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42,
        "font.family": "serif", "font.serif": ["DejaVu Serif"], "mathtext.fontset": "dejavuserif",
        "svg.hashsalt": "krecord-kl", "path.simplify": False,
    })
    a, k = float(EX_A["a"]), EX_A["k"]
    P = Exponential(rate=a)
    t = np.linspace(0.05, 2.5, 200)
    fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.7), constrained_layout=True)
    (nA, mA), (nB, mB) = EX_A["pairA"], EX_A["pairB"]
    panels = (
        (axes[0], (nA, mA), f"(n, m) = ({nA}, {mA}): both bounds lie above H"),
        (axes[1], (nB, mB), f"(n, m) = ({nB}, {mB}): (5.1) is a lower bound"),
    )
    for ax, (n, m), title in panels:
        H, L, R = curves(P, n, m, k, t)
        ax.axhline(0, color="0.75", lw=0.6, zorder=0)
        ax.plot(t, L, color=COL["hazard"], lw=1.3, ls="--", label=r"$\ln(\lambda_{F_{n,k}}/\lambda_{F_{m,k}})$, (5.1)")
        ax.plot(t, R, color=COL["rho"], lw=1.3, ls="-.", label=r"$\rho-1-\ln\rho$")
        ax.plot(t, H, color=COL["H"], lw=1.8, label=r"$H(f_{n,k}/f_{m,k};t)$")
        ax.set_xlabel("$t$")
        ax.set_ylabel("measure and bounds (nats)")
        ax.set_title(title, loc="left")
        ax.set_xlim(0, 2.6)
        if n < m:
            ax.set_ylim(-0.3, 1.04 * float(L[0]))
            handles, labels = ax.get_legend_handles_labels()
            order = [2, 0, 1]
            ax.legend([handles[i] for i in order], [labels[i] for i in order],
                      loc="upper right", frameon=False, handlelength=2.6)
        else:
            ax.set_ylim(-3.0, 2.5)
    for ax, letter in zip(axes, "ab"):
        ax.text(-0.02, 1.02, letter, transform=ax.transAxes, fontsize=SIZES[0] + 2,
                fontweight="bold", va="bottom", ha="right")
    fig.canvas.draw()
    bad, outside = overlaps(fig)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "fig_bounds.pdf", metadata={"CreationDate": None, "Creator": None, "Producer": None})
    fig.savefig(out / "fig_bounds.png", dpi=200)
    plt.close(fig)
    return bad, outside


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", default=str(ROOT / "manuscript" / "corrected (record-only)"))
    args = ap.parse_args(argv)
    bad, outside = draw(args.out_dir)
    if bad or outside:
        print("text overlaps:", bad, "outside figure:", outside)
        return 1
    print("wrote fig_bounds.pdf and fig_bounds.png; no text overlaps")
    return 0


if __name__ == "__main__":
    sys.exit(main())
