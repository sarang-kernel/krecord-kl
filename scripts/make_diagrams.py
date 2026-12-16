"""Writes the diagrams of docs/diagrams.md into results/diagrams/ (PNG and the CSV of every plotted
series), each generated from the code or from committed result files:

1. regime_map.png        the evaluation regime of D chosen by krecord_kl.divergence at each (n, m, s);
2. accuracy_map.png      relative errors of the double-precision backend (results/calibration/);
3. dependencies.png      the import graph of src/krecord_kl (parsed with ast);
4. verification.png      the check registry and its statuses (results/verification_results.csv);
5. crosscheck.png        agreement of the R/MPFR, Julia/Arb and Lean cross-checks (crosscheck/).

Run from the repository root: python scripts/make_diagrams.py
"""
import ast
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
OUT = ROOT / "results" / "diagrams"

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch  # noqa: E402

from krecord_kl import divergence as dv  # noqa: E402
from krecord_kl.apps._io import write_rows  # noqa: E402
from krecord_kl.apps.report.style import PALETTE, SERIES, apply_style, panel_letter  # noqa: E402

REGIMES = ["closed form", "centred Gauss-Legendre in ln U (cancellation or near diagonal)",
           "adaptive quadrature (order above 60)", "centred Gauss-Laguerre", "asymptotic series"]
REG_COL = [SERIES[0], SERIES[1], PALETTE["grey"], SERIES[2], SERIES[3]]


def regime_of(n, m, s):
    """The branch of krecord_kl.divergence that evaluates D_{n,m}(s) in double precision (s > 0)."""
    if n == m:
        return -1
    big = max(n, m) > dv.GL_MAX_ORDER
    if s >= max(dv.asymptotic_threshold(n, m), dv.S_SMALL):
        return 4
    if s <= dv.S_SMALL:
        if big:
            return 2
        if abs(n - m) < dv.NEAR_DIAGONAL:
            return 1
        _, amp = dv._D_small_closed(n, m, s)
        return 0 if amp <= dv.CANCEL_MAX else 1
    return 2 if big else 3


def regime_map():
    ns = np.geomspace(0.5, 100.0, 90)
    ss = np.geomspace(1e-6, 1e4, 90)
    cases = [("m = 1", lambda n: 1.0), ("m = n + 1", lambda n: n + 1.0)]
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.0), constrained_layout=True, sharey=True)
    cmap = ListedColormap(REG_COL)
    norm = BoundaryNorm(np.arange(-0.5, 5.5, 1.0), cmap.N)
    rows = []
    for ax, (lab, mf), letter in zip(axs, cases, "ab"):
        Z = np.full((ss.size, ns.size), np.nan)
        sa = np.empty(ns.size)
        for j, n in enumerate(ns):
            m = mf(n)
            sa[j] = max(dv.asymptotic_threshold(n, m), dv.S_SMALL)
            for i, s in enumerate(ss):
                r = regime_of(n, m, s)
                Z[i, j] = r if r >= 0 else np.nan
                rows.append((lab, float(n), float(m), float(s), REGIMES[r] if r >= 0 else "n = m"))
        ax.pcolormesh(ns, ss, Z, cmap=cmap, norm=norm, shading="nearest", rasterized=True)
        ax.plot(ns, sa, color="black", lw=0.8)
        ax.axvline(dv.GL_MAX_ORDER if lab == "m = 1" else dv.GL_MAX_ORDER - 1, color="black", ls=":", lw=0.8)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("order n")
        lo, hi = float(np.min(sa)), float(np.max(sa))
        ax.set_title(f"{lab}: series used above s = {lo:.2g} to {hi:.2g}")
        panel_letter(ax, letter)
    axs[0].set_ylabel("coordinate s")
    handles = [Patch(color=c, label=r) for c, r in zip(REG_COL, REGIMES)]
    fig.legend(handles=handles, loc="outside lower center", ncol=3, fontsize=6, frameon=False)
    return fig, rows, ["case", "n", "m", "s", "regime"]


def accuracy_map():
    import csv
    grid = list(csv.DictReader(open(ROOT / "results/calibration/calibration_grid.csv", encoding="utf-8")))
    bys = list(csv.DictReader(open(ROOT / "results/calibration/calibration_by_s.csv", encoding="utf-8")))
    if any(not r["rel_error"].strip() for r in grid):
        raise ValueError("blank rel_error in results/calibration/calibration_grid.csv")
    # blank cells of the by-s pivot are allowed only where scripts/calibrate.py records no error:
    # D_past is evaluated for s <= 1e6, and D_past_prime and the reverse hazard are skipped where the
    # 25-digit reference is below 1e-290 (s of about 700 and above)
    for r in bys:
        s_ = float(r["s"])
        for c, v in r.items():
            if c == "s" or v.strip():
                continue
            ok = (c == "D_past" and s_ > 1e6) or (c in ("D_past_prime", "gamma_reverse_hazard") and s_ >= 700)
            if not ok:
                raise ValueError(f"unexpected blank {c} at s = {s_:g} in results/calibration/calibration_by_s.csv")
    fig = plt.figure(figsize=(7.0, 3.3), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.25])
    rows = []
    vmin, vmax = -16, -10
    for k, fn in enumerate(("D", "D_prime")):
        ax = fig.add_subplot(gs[0, k])
        sub = [r for r in grid if r["function"] == fn]
        ns = sorted({float(r["n"]) for r in sub})
        ms = sorted({float(r["m"]) for r in sub})
        M = np.full((len(ms), len(ns)), np.nan)
        for r in sub:
            i, j = ms.index(float(r["m"])), ns.index(float(r["n"]))
            e = float(r["rel_error"])
            M[i, j] = np.nanmax([M[i, j], e]) if np.isfinite(M[i, j]) else e
        L = np.log10(np.clip(M, 1e-17, None))
        im = ax.imshow(L, origin="lower", cmap="viridis", vmin=vmin, vmax=vmax, aspect="auto")
        for i in range(len(ms)):
            for j in range(len(ns)):
                if np.isfinite(L[i, j]):
                    ax.text(j, i, f"{L[i, j]:.0f}", ha="center", va="center", fontsize=5,
                            color="white" if L[i, j] < -12.5 else "black")
                    rows.append(("by order pair", fn, ns[j], ms[i], float("nan"), float(M[i, j])))
        ax.set_xticks(range(len(ns)), [f"{v:g}" for v in ns])
        ax.set_yticks(range(len(ms)), [f"{v:g}" for v in ms])
        ax.set_xlabel("order n")
        ax.set_ylabel("order m")
        name = "D" if fn == "D" else "D′"
        ax.set_title(f"{name}: worst {np.nanmax(M):.2g}")
        panel_letter(ax, "ab"[k])
    cb = fig.colorbar(im, ax=fig.axes, location="left", shrink=0.8, pad=0.02)
    cb.set_label("log10 relative error (largest over s)")
    ax = fig.add_subplot(gs[0, 2])
    s = np.array([float(r["s"]) for r in bys])
    names = [c for c in bys[0] if c != "s"]
    worst = 0.0
    for c, col in zip(names, SERIES + [PALETTE["grey"]] * 3):
        v = np.array([float(r[c]) if r[c] else np.nan for r in bys])
        ax.plot(s, v, "-o", ms=2, lw=0.9, color=col, label=c.replace("_", " "))
        worst = max(worst, float(np.nanmax(v))) if np.isfinite(v).any() else worst
        rows += [("by s", c, float("nan"), float("nan"), float(si), float(vi)) for si, vi in zip(s, v)]
    ax.axhline(1e-10, color="black", ls=":", lw=0.8)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("coordinate s")
    ax.set_ylabel("largest relative error")
    ax.set_title(f"Every function below {worst:.2g}")
    ax.legend(fontsize=5, loc="upper center", bbox_to_anchor=(0.45, -0.22), ncol=2, frameon=False)
    panel_letter(ax, "c")
    return fig, rows, ["panel", "function", "n", "m", "s", "rel_error"]


# ------------------------------------------------------------------ import graph
GROUPS = {"krecord_kl.apps.data": "apps.data", "krecord_kl.apps.report": "apps.report", "krecord_kl.apps.cases": "apps.cases"}


def _modules():
    src = ROOT / "src"
    mods = {}
    for p in sorted((src / "krecord_kl").rglob("*.py")):
        parts = list(p.relative_to(src).with_suffix("").parts)
        is_pkg = parts[-1] == "__init__"
        if is_pkg:
            parts = parts[:-1]
        mods[".".join(parts)] = (p, is_pkg)
    return mods


def _imports(mods):
    edges = set()
    for mn, (p, is_pkg) in mods.items():
        pkg = mn if is_pkg else mn.rsplit(".", 1)[0]
        for node in ast.walk(ast.parse(p.read_text(encoding="utf-8"))):
            tgts = []
            if isinstance(node, ast.ImportFrom):
                if node.level:
                    base = pkg.split(".")[: len(pkg.split(".")) - (node.level - 1)]
                    stem = ".".join(base + ([node.module] if node.module else []))
                    tgts = [stem + "." + a.name for a in node.names] if node.module is None else [stem]
                elif node.module and node.module.startswith("krecord_kl"):
                    tgts = [node.module]
            elif isinstance(node, ast.Import):
                tgts = [a.name for a in node.names if a.name.startswith("krecord_kl")]
            for t in tgts:
                while t and t not in mods:
                    t = t.rsplit(".", 1)[0] if "." in t else ""
                if t and t != mn:
                    edges.add((mn, t))
    return edges


def _node(mn):
    for g, lab in GROUPS.items():
        if mn == g or mn.startswith(g + "."):
            return lab
    if mn == "krecord_kl":
        return "krecord_kl (public API)"
    if mn == "krecord_kl.apps":
        return None
    if mn.endswith("__main__"):
        return None
    return mn.replace("krecord_kl.apps.", "apps.").replace("krecord_kl.", "")


def dependencies():
    mods = _modules()
    raw = _imports(mods)
    edges = sorted({(_node(a), _node(b)) for a, b in raw if _node(a) and _node(b) and _node(a) != _node(b)})
    nodes = sorted({x for e in edges for x in e} | {_node(m) for m in mods if _node(m)})
    out = {n: [b for a, b in edges if a == n] for n in nodes}
    level = {}

    def lev(n, seen=()):
        if n in level:
            return level[n]
        if n in seen:
            return 0
        level[n] = 0 if not out[n] else 1 + max(lev(b, seen + (n,)) for b in out[n])
        return level[n]
    for n in nodes:
        lev(n)
    direct = sorted({b for a, b in edges if a.startswith("apps") and not b.startswith("apps")})
    cols = {}
    for n in nodes:
        cols.setdefault(level[n], []).append(n)
    fig, ax = plt.subplots(figsize=(7.0, 5.0), constrained_layout=True)
    pos = {}
    L = max(cols)
    for lv, ns_ in cols.items():
        top = sorted(x for x in ns_ if x.startswith("apps"))
        bot = sorted(x for x in ns_ if not x.startswith("apps"))
        for i, n in enumerate(top):
            pos[n] = (L - lv, 1.0 + i)
        for i, n in enumerate(bot):
            pos[n] = (L - lv, -1.0 - i)
    def colour(n):
        if n.startswith("apps.data") or n.startswith("apps.report") or n.startswith("apps.cases"):
            return SERIES[2]
        if n.startswith("apps"):
            return SERIES[1]
        if n.startswith("krecord_kl"):
            return PALETTE["grey"]
        return SERIES[0]
    for a, b in edges:
        (x0, y0), (x1, y1) = pos[a], pos[b]
        cross = a.startswith("apps") != b.startswith("apps")
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=5, lw=0.5 if cross else 0.4,
                                     color=SERIES[1] if cross else "#999999", alpha=0.8 if cross else 0.45,
                                     shrinkA=12, shrinkB=12, connectionstyle="arc3,rad=0.08"))
    for n, (x, y) in pos.items():
        ax.text(x, y, n, ha="center", va="center", fontsize=5.5,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=colour(n), lw=1.0))
    ax.set_xlim(-0.6, L + 0.6)
    ax.axhline(0, color=PALETTE["grey"], lw=0.5, ls="--")
    ax.text(-0.55, 0.15, "toolkit (krecord_kl.apps)", fontsize=6, color=PALETTE["grey"], va="bottom")
    ax.text(-0.55, -0.15, "library", fontsize=6, color=PALETTE["grey"], va="top")
    ys = [p[1] for p in pos.values()]
    ax.set_ylim(min(ys) - 0.8, max(ys) + 0.8)
    ax.axis("off")
    api_only = direct == ["krecord_kl (public API)"]
    ax.set_title("The toolkit reaches the library only through its public API" if api_only else
                 f"The toolkit imports {len(direct)} library entry points: " + ", ".join(direct), loc="left")
    ax.legend(handles=[Patch(fc="white", ec=SERIES[0], label="library module"),
                       Patch(fc="white", ec=PALETTE["grey"], label="library package interface"),
                       Patch(fc="white", ec=SERIES[1], label="toolkit module"),
                       Patch(fc="white", ec=SERIES[2], label="toolkit subpackage")],
              loc="lower left", fontsize=6, frameon=False)
    rows = [(a, b) for a, b in edges]
    return fig, rows, ["importer", "imported"]


# ------------------------------------------------------------------ verification registry
STATUS_GROUP = {"OK": "confirmed", "FAIL": "printed statement refuted", "info": "value recorded, no claim",
                "decreasing": "monotonicity found (C6)", "NOT monotone": "monotonicity found (C6)",
                "(4.2) OK": "reading of (4.2) or (4.4) (C3)", "(4.4) OK": "reading of (4.2) or (4.4) (C3)",
                "neither": "reading of (4.2) or (4.4) (C3)"}
GROUP_ORDER = ["confirmed", "printed statement refuted", "value recorded, no claim", "monotonicity found (C6)",
               "reading of (4.2) or (4.4) (C3)"]
GROUP_COL = [SERIES[2], SERIES[1], PALETTE["grey"], SERIES[0], SERIES[3]]


def verification():
    import csv
    rows = list(csv.DictReader(open(ROOT / "results/verification_results.csv", encoding="utf-8")))
    checks = sorted({r["check"] for r in rows}, key=lambda c: int(c[1:]))
    counts = {c: {g: 0 for g in GROUP_ORDER} for c in checks}
    for r in rows:
        if r["status"] not in STATUS_GROUP:
            raise ValueError(f"unknown status {r['status']!r} in results/verification_results.csv")
        counts[r["check"]][STATUS_GROUP[r["status"]]] += 1
    items = len({r["paper_item"] for r in rows})
    tot = {g: sum(counts[c][g] for c in checks) for g in GROUP_ORDER}
    fig = plt.figure(figsize=(7.0, 3.6), constrained_layout=True)
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.6])
    ax = fig.add_subplot(gs[0, 0])
    steps = [f"paper source\n{items} printed items", f"printed formulas as claims\n(krecord_kl.paper)",
             f"independent evaluation\n(library, 30-digit mp)", f"{len(rows)} rows in {len(checks)} checks\nC1-C{checks[-1][1:]}",
             f"{tot['confirmed']} confirmed, {tot['printed statement refuted']} refuted,\n"
             f"{len(rows) - tot['confirmed'] - tot['printed statement refuted']} recorded or reported"]
    for i, t in enumerate(steps):
        y = 0.88 - i * 0.2
        ax.add_patch(FancyBboxPatch((0.08, y - 0.07), 0.84, 0.14, boxstyle="round,pad=0.01", fc="white",
                                    ec=SERIES[0], lw=0.9, transform=ax.transAxes))
        ax.text(0.5, y, t, ha="center", va="center", fontsize=6, transform=ax.transAxes)
        if i:
            ax.annotate("", xy=(0.5, y + 0.075), xytext=(0.5, y + 0.12), xycoords=ax.transAxes,
                        arrowprops=dict(arrowstyle="-|>", lw=0.6, color="black"))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.0)
    ax.axis("off")
    ax.set_title("From the paper to a status per row", loc="left")
    panel_letter(ax, "a")
    ax = fig.add_subplot(gs[0, 1])
    left = np.zeros(len(checks))
    yy = np.arange(len(checks))[::-1]
    for g, col in zip(GROUP_ORDER, GROUP_COL):
        v = np.array([counts[c][g] for c in checks])
        ax.barh(yy, v, left=left, color=col, height=0.75, label=g)
        left += v
    ax.set_yticks(yy, checks)
    ax.set_xlabel("rows")
    ax.set_title(f"{tot['printed statement refuted']} of {len(rows)} rows refute a printed statement", loc="left")
    ax.legend(fontsize=5.5, loc="lower right", frameon=False)
    panel_letter(ax, "b")
    out = [(c, g, counts[c][g]) for c in checks for g in GROUP_ORDER]
    return fig, out, ["check", "status_group", "rows"]


# ------------------------------------------------------------------ cross-checks
def _ball_upper(text):
    import re
    t = (text or "").strip()
    m = re.match(r"\[\s*([-+0-9.eE]+)\s*\+/-\s*([0-9.eE+-]+)\s*\]", t)
    if m:
        return abs(float(m.group(1))) + float(m.group(2))
    m = re.match(r"\[\s*\+/-\s*([0-9.eE+-]+)\s*\]", t)
    if m:
        return float(m.group(1))
    return float("nan")


def crosscheck():
    import csv
    R = list(csv.DictReader(open(ROOT / "crosscheck/r/comparison.csv", encoding="utf-8")))
    A = list(csv.DictReader(open(ROOT / "crosscheck/julia/out/arb_results.csv", encoding="utf-8")))
    Lx = list(csv.DictReader(open(ROOT / "crosscheck/lean/audit_axioms.csv", encoding="utf-8")))
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.9), constrained_layout=True, gridspec_kw={"width_ratios": [1.2, 1.2, 1]})
    rows = []
    # a: R/MPFR against the library's mp backend
    ax = axs[0]
    q_order = [q for q in ("D", "Dprime", "Dpast", "Dpast_prime", "Dkvl", "Htot", "residual_kl", "k_vs_l_kl", "past_kl")]
    rng = np.random.default_rng(0)
    dig_all = np.array([float(r["digits_mp"]) for r in R])
    ok = sum(r["mp_status"] == "ok" for r in R)
    for i, q in enumerate(q_order):
        d = np.array([float(r["digits_mp"]) for r in R if r["quantity"] == q])
        ax.plot(d, i + rng.uniform(-0.25, 0.25, d.size), "o", ms=1.8, color=SERIES[0], alpha=0.6, mec="none")
        ax.plot([np.median(d)] * 2, [i - 0.35, i + 0.35], color="black", lw=1)
        rows += [("R/MPFR vs mp", q, float(x)) for x in d]
    ax.set_yticks(range(len(q_order)), [q.replace("_", " ") for q in q_order])
    ax.invert_yaxis()
    ax.set_xlabel("agreeing significant digits")
    ax.set_title(f"R/MPFR: {ok} of {len(R)} within tolerance", loc="left")
    panel_letter(ax, "a")
    # b: Arb enclosures against the double-precision backend
    ax = axs[1]
    qs = [q for q in ("D", "Dprime", "log_hazard_ratio", "corollary_D_bound", "D_past", "D_kvl", "H_tot")]
    worst, n_ok, n_tot, n_over = 0.0, 0, 0, 0
    for i, q in enumerate(qs):
        sub = [r for r in A if r["quantity"] == q]
        for r in sub:
            e = _ball_upper(r["float_relerr_ball"])
            if not np.isfinite(e):
                n_over += 1
                continue
            n_tot += 1
            good = r["float_ok"].strip().lower() == "true"
            n_ok += good
            if good:
                worst = max(worst, e)
            ax.plot(max(e, 1e-18), i + rng.uniform(-0.25, 0.25), "o" if good else "x", ms=2.2 if good else 4,
                    color=SERIES[1] if good else PALETTE["vermillion"],
                    mfc=SERIES[1] if good else "none", alpha=0.7)
            rows.append(("Arb vs float", q, e))
    ax.axvline(1e-10, color="black", ls=":", lw=0.8)
    ax.set_xscale("log")
    ax.set_yticks(range(len(qs)), [q.replace("_", " ") for q in qs])
    ax.invert_yaxis()
    ax.set_xlabel("certified relative error of the float value")
    ax.set_title(f"Arb: {n_ok} of {n_tot} below the 1e-10 target", loc="left")
    panel_letter(ax, "b")
    # c: Lean theorems and their axioms
    ax = axs[2]
    files = sorted({r["file"] for r in Lx}, key=lambda f: -sum(r["file"] == f for r in Lx))
    cnt = [sum(r["file"] == f for r in Lx) for f in files]
    std = {"propext", "Classical.choice", "Quot.sound"}
    only_std = all(set(r["axioms"].split()) <= std for r in Lx)
    ax.barh(range(len(files)), cnt, color=SERIES[2], height=0.7)
    ax.set_yticks(range(len(files)), [f.replace(".lean", "") for f in files])
    ax.invert_yaxis()
    ax.set_xlabel("theorems proved")
    ax.set_title(f"Lean: {len(Lx)} theorems,\n" + ("standard axioms only" if only_std else "non-standard axioms used"),
                 loc="left")
    panel_letter(ax, "c")
    rows += [("Lean theorems", f, float(c)) for f, c in zip(files, cnt)]
    return fig, rows, ["panel", "quantity_or_file", "value"]


def main():
    apply_style()
    OUT.mkdir(parents=True, exist_ok=True)
    for name, make in (("regime_map", regime_map), ("accuracy_map", accuracy_map), ("dependencies", dependencies),
                       ("verification", verification), ("crosscheck", crosscheck)):
        fig, rows, cols = make()
        fig.savefig(OUT / f"{name}.png", dpi=300)
        plt.close(fig)
        write_rows(OUT / f"{name}.csv", cols, rows)
        print(f"wrote results/diagrams/{name}.png and .csv ({len(rows)} rows)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
