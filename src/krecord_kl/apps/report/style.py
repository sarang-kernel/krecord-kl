"""Figure style of the case-study reports: three font sizes mapped to role (8, 7 and 6 pt),
frameless legends, open top and right spines, and a colour-vision-safe palette."""
from __future__ import annotations

# Okabe-Ito colours; each is bound to one entity within a figure and reused for it
PALETTE = {"blue": "#0072B2", "orange": "#E69F00", "green": "#009E73", "vermillion": "#D55E00",
           "purple": "#CC79A7", "sky": "#56B4E9", "yellow": "#F0E442", "grey": "#666666", "black": "#000000"}
SERIES = [PALETTE[c] for c in ("blue", "orange", "green", "purple", "sky", "vermillion", "grey")]


def _mpl():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as e:  # pragma: no cover
        raise ImportError("matplotlib is required for figures: pip install -e .[apps]") from e
    return matplotlib, plt


def apply_style():
    """Sets matplotlib rcParams for every case-study figure."""
    mpl, _ = _mpl()
    from cycler import cycler
    mpl.rcParams.update({
        "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "legend.fontsize": 7, "xtick.labelsize": 6,
        "ytick.labelsize": 6, "axes.titlelocation": "left", "axes.titleweight": "normal",
        "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 200,
        "figure.dpi": 100, "axes.prop_cycle": cycler(color=SERIES), "lines.linewidth": 1.2, "lines.markersize": 3.5,
        "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "svg.hashsalt": "krecord-kl", "path.simplify": False})


def panel_letter(ax, letter):
    """Bold panel letter, top left, outside the axes box."""
    ax.text(-0.12, 1.04, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")
