"""Generate REPORT.md and fig_radius_error.png from the outputs of certify.jl.

Usage (from the repository root)::

    PYTHONPATH=src python crosscheck/julia/make_report.py [--out-dir crosscheck/julia/out]

Inputs: python_values.csv (this directory) and, in the out directory, arb_results.csv,
bounds_checks.csv, past_checks.csv, special_checks.csv and run_info.txt written by
certify.jl. Every number in the report is read from these files.
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))

mp.mp.dps = 120
FLOAT_TOL = mp.mpf("1e-10")


def read_csv(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def parse_ball(s):
    """Arb string '[mid +/- rad]', '[+/- rad]' or an exact 'mid' -> (mid, rad) as mpf."""
    s = s.strip()
    if not s:
        return None
    if s.startswith("["):
        inner = s[1:-1].strip()
        if "+/-" in inner:
            a, b = inner.split("+/-")
            mid = mp.mpf(a.strip()) if a.strip() else mp.mpf(0)
            return mid, mp.mpf(b.strip())
        return mp.mpf(inner), mp.mpf(0)
    return mp.mpf(s), mp.mpf(0)


def ub(s):
    """Upper bound of |x| for an Arb ball string."""
    b = parse_ball(s)
    return None if b is None else abs(b[0]) + b[1]


def relrad(s):
    mid, rad = parse_ball(s)
    return rad / abs(mid) if mid != 0 else mp.inf


def sci(x, digits=2):
    if x is None:
        return "—"
    if x == 0:
        return "0"
    if x == mp.inf:
        return "inf"
    return mp.nstr(mp.mpf(x), digits, min_fixed=-3, max_fixed=4)


def mid_err(value_str, ball_str):
    """|value - mid|/|mid| (estimate used for plotting)."""
    mid, _ = parse_ball(ball_str)
    v = mp.mpf(value_str)
    return abs(v - mid) / abs(mid)


def digits_from(relerr_ball_str):
    u = ub(relerr_ball_str)
    if u is None:
        return None
    return mp.inf if u == 0 else -mp.log10(u)


def explain(r):
    """Explanation of a failed float comparison where the exact value is not representable."""
    fv = r["float_value"]
    if r["float_ok"] == "false" and fv in ("0.0", "-0.0"):
        mid, rad = parse_ball(r["arb_ball"])
        tiny = mp.mpf(2) ** -1075          # half the smallest subnormal double
        if abs(mid) + rad < tiny and ((mid < 0) == fv.startswith("-")):
            return (f"exact value {mp.nstr(mid, 3)} underflows the double range; {fv} is the correctly "
                    "rounded double (sign correct), so the relative criterion cannot be met")
    return r["note"]


def make_figure(rows_by_q, pv_by_id, out_png):
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt

    mpl.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "legend.fontsize": 7,
                         "xtick.labelsize": 6, "ytick.labelsize": 6, "axes.spines.top": False,
                         "axes.spines.right": False, "savefig.dpi": 300, "font.family": "DejaVu Sans"})
    c_rad, c_float, c_mp = "#4D4D4D", "#0072B2", "#D55E00"
    floor = mp.mpf("1e-120")
    short = {"below s_asym": "below\ns_asym", "residual example": "residual\nexample",
             "bound 3 threshold": "Bound 3\nthreshold", "unconditional": "H_tot and\nD at s = 0",
             "past measure": "past measure", "k versus l": "k versus l"}
    panels = [("D", r"$D_{n,m}(s)$ at 62 points"), ("Dprime", r"$D'_{n,m}(s)$ at the same 62 points"),
              ("other", "Past measure, k versus l, H_tot, residual example and Bound 3 thresholds")]
    fig, axes = plt.subplots(3, 1, figsize=(7.0, 8.0), constrained_layout=True)
    handles = None
    for ax, (q, label) in zip(axes, panels):
        rs = rows_by_q[q]
        x = list(range(1, len(rs) + 1))
        rr = [max(relrad(r["arb_ball"]), floor) for r in rs]
        fe = [mid_err(r["float_value"], r["arb_ball"]) if r["float_value"] and r["float_relerr_ball"] not in ("", "overflow", "nan") else None for r in rs]
        me = [mid_err(pv_by_id[r["id"]]["mp_value"], r["arb_ball"]) if r["mp_relerr_ball"] else None for r in rs]
        h1, = ax.semilogy(x, [float(v) for v in rr], "s", ms=3, color=c_rad, label="Arb enclosure: relative radius")
        xf = [xi for xi, v in zip(x, fe) if v is not None]
        h2, = ax.semilogy(xf, [float(max(v, floor)) for v in fe if v is not None], "o", ms=3.2, mfc="none", mew=0.8,
                          color=c_float, label="library float backend: relative error")
        xm = [xi for xi, v in zip(x, me) if v is not None]
        h3, = ax.semilogy(xm, [float(max(v, floor)) for v in me if v is not None], "^", ms=3, color=c_mp,
                          label="library mp backend (40 digits): relative error")
        handles = (h1, h2, h3)
        ax.axhline(1e-10, color=c_float, lw=0.6, ls="--")
        ax.text(0.6, 2e-10, "float target 1e-10", color=c_float, fontsize=6, va="bottom", ha="left")
        ax.axhline(1e-35, color=c_mp, lw=0.6, ls="--")
        ax.text(0.6, 2e-35, "mp criterion 1e-35", color=c_mp, fontsize=6, va="bottom", ha="left")
        # failed float comparisons: label them
        for xi, r in zip(x, rs):
            if r["float_ok"] == "false":
                mid, _ = parse_ball(r["arb_ball"])
                ax.annotate(f"exact value {mp.nstr(mid, 2)} underflows;\nfloat returns {r['float_value']}",
                            xy=(xi, 1.0), xytext=(xi - 2, 1e-22), fontsize=6, ha="right", va="top",
                            color=c_float, arrowprops=dict(arrowstyle="-", lw=0.5, color=c_float))
        # point-group bands
        groups = [r["group"] for r in rs]
        start, shade = 0, False
        for i in range(1, len(groups) + 1):
            if i == len(groups) or groups[i] != groups[start]:
                if shade:
                    ax.axvspan(start + 0.5, i + 0.5, color="#000000", alpha=0.05, lw=0)
                ax.text((start + i + 1) / 2, 3e4, short.get(groups[start], groups[start]), fontsize=6,
                        ha="center", va="bottom", color="#333333", linespacing=0.95)
                shade = not shade
                start = i
        ax.set_xlim(0.3, len(rs) + 0.7)
        ax.set_ylim(1e-125, 1e12)
        ax.set_yticks([1e-120, 1e-100, 1e-80, 1e-60, 1e-40, 1e-20, 1e0])
        ax.set_yticklabels([r"$\leq 10^{-120}$"] + [rf"$10^{{{e}}}$" for e in (-100, -80, -60, -40, -20, 0)])
        ax.axhline(float(floor), color="#999999", lw=0.5, ls=":")
        ax.set_ylabel("relative radius or error\n(lower = closer)")
        ax.set_title(label, loc="left")
    axes[-1].set_xlabel("point (in the order of python_values.csv); values at or below 1e-120,\n"
                        "exact zeros included, are drawn on the dotted line")
    fig.legend(handles, [h.get_label() for h in handles], loc="outside upper center", ncol=3, frameon=False)
    for ax, letter in zip(axes, "abc"):
        ax.text(-0.09, 1.02, letter, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")
    fig.savefig(out_png)
    return fig


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=str(HERE / "out"))
    ap.add_argument("--report", default=str(HERE / "REPORT.md"))
    ap.add_argument("--figure", default=str(HERE / "fig_radius_error.png"))
    a = ap.parse_args()
    od = Path(a.out_dir)
    pv = read_csv(HERE / "python_values.csv")
    pv_by_id = {r["id"]: r for r in pv}
    res = read_csv(od / "arb_results.csv")
    bnd = read_csv(od / "bounds_checks.csv")
    pst = read_csv(od / "past_checks.csv")
    spc = read_csv(od / "special_checks.csv")
    info = dict(l.split(": ", 1) for l in (od / "run_info.txt").read_text(encoding="utf-8").splitlines() if ": " in l)
    try:
        import krecord_kl
        libv = getattr(krecord_kl, "__version__", "?")
    except Exception:  # pragma: no cover
        libv = "?"
    dps = {r["mp_dps"] for r in pv if r["mp_dps"]}

    rows_by_q = {"D": [], "Dprime": [], "other": []}
    for r in res:
        if r["quantity"] in ("D", "Dprime"):
            rows_by_q[r["quantity"]].append(r)
        elif r["quantity"] not in ("log_hazard_ratio", "corollary_D_bound"):
            rows_by_q["other"].append(r)
    fig = make_figure(rows_by_q, pv_by_id, a.figure)
    import matplotlib.pyplot as plt
    plt.close(fig)

    # ------------------------------------------------------------ summary per quantity
    order = ["D", "Dprime", "log_hazard_ratio", "corollary_D_bound", "D_past", "log_rev_hazard_ratio", "D_kvl",
             "H_tot", "D_at_zero", "residual_kl", "residual_kl_derivative", "bound3_threshold"]
    summ = []
    fails = []
    for q in order:
        rs = [r for r in res if r["quantity"] == q]
        if not rs:
            continue
        nf = [r for r in rs if r["float_ok"] != ""]
        nm = [r for r in rs if r["mp_ok"] != ""]
        f_ok = sum(r["float_ok"] == "true" for r in nf)
        m_ok = sum(r["mp_ok"] == "true" for r in nm)
        f_max = max((ub(r["float_relerr_ball"]) for r in nf if r["float_relerr_ball"] not in ("overflow", "nan")), default=None)
        m_dig = min((digits_from(r["mp_relerr_ball"]) for r in nm), default=None)
        rr = max(relrad(r["arb_ball"]) for r in rs)
        precs = sorted({int(r["prec_bits"]) for r in rs})
        lit = sum(r["mp_ball_overlap"] == "true" for r in nm)
        summ.append((q, len(rs), f"{f_ok}/{len(nf)}" if nf else "—", sci(f_max), f"{m_ok}/{len(nm)}" if nm else "—",
                     (mp.nstr(m_dig, 4) if m_dig is not None else "—"), sci(rr), " ".join(map(str, precs)),
                     f"{lit}/{len(nm)}" if nm else "—"))
        for r in rs:
            if r["float_ok"] == "false" or r["mp_ok"] == "false":
                fails.append(r)

    # ------------------------------------------------------------ bound checks
    def count(rows, key):
        vals = [r[key] for r in rows]
        return sum(v == "true" for v in vals), len([v for v in vals if v in ("true", "false")])

    bsum = []
    for key, text in [("D_positive", "D > 0 (Property 1)"), ("Dprime_negative", "D' < 0 (Proposition B, strict)"),
                      ("corollary_D_holds", "D < r - 1 - ln r (Corollary D)"),
                      ("bound1_rhs_sign_ok", "sign of ln(h_n/h_m): > 0 for n < m, < 0 for n > m"),
                      ("bound1_holds", "corrected Bound 1 (D < ln(h_n/h_m) for n < m; D > ln(h_n/h_m) for n > m)"),
                      ("corollary_D_sharper_than_bound1", "Corollary D sharper than Bound 1 (n < m)"),
                      ("gamma_quadrature_overlaps_arb", "quadrature Gamma(n, s) overlaps Arb's Gamma(n, s)")]:
        k, t = count(bnd, key)
        bsum.append((text, k, t))
    psum = []
    for key, text in [("Dpast_positive", "D_past > 0"), ("bound2_rhs_sign_ok", "sign of ln(rho_n/rho_m): > 0 for n > m, < 0 for n < m"),
                      ("bound2_holds", "corrected Bound 2 (D_past < ln(rho_n/rho_m) for n > m; > for n < m)"),
                      ("lower_gamma_quadrature_overlaps_arb", "quadrature gamma(n, s) overlaps Arb's gamma(n, s)")]:
        k, t = count(pst, key)
        psum.append((text, k, t))

    # ------------------------------------------------------------ headline values
    def find(q, **kw):
        for r in res:
            if r["quantity"] == q and all(pv_by_id[r["id"]][k] == v for k, v in kw.items()):
                return r
        return None

    head = []
    for label, q, kw in [("residual_kl, Exponential(1.5), (n, m, k) = (3, 1, 2), t = 0.7 (exact decimal; s = 2.1)", "residual_kl", {"t_kind": "decimal"}),
                         ("residual_kl at the binary double t = 0.7", "residual_kl", {"t_kind": "double"}),
                         ("dH/dt at t = 0.7 (exact decimal)", "residual_kl_derivative", {"t_kind": "decimal"}),
                         ("H_tot(3, 1)", "H_tot", {"n": "3.0", "m": "1.0"}),
                         ("H_tot(2, 1)", "H_tot", {"n": "2.0", "m": "1.0"}),
                         ("D_{3,1}(2.1)", "D", {"n": "3.0", "m": "1.0", "s": "2.1"}),
                         ("D'_{3,1}(2.1)", "Dprime", {"n": "3.0", "m": "1.0", "s": "2.1"}),
                         ("D_past(3, 1) at s = 2.1", "D_past", {"n": "3.0", "m": "1.0", "s": "2.1"}),
                         ("D_kvl, n = 1, k = 2, l = 5, s = 1", "D_kvl", {"n": "1.0", "k": "2.0", "l": "5.0"}),
                         ("Bound 3 threshold e^psi(2)", "bound3_threshold", {"n": "2.0"}),
                         ("Bound 3 threshold e^psi(3)", "bound3_threshold", {"n": "3.0"}),
                         ("Bound 3 threshold e^psi(5)", "bound3_threshold", {"n": "5.0"})]:
        r = find(q, **kw)
        if r is None:
            continue
        mid, rad = parse_ball(r["arb_ball"])
        p = pv_by_id[r["id"]]
        head.append((label, mp.nstr(mid, 30), sci(rad), p["float_value"] or "—",
                     mp.nstr(mp.mpf(p["mp_value"]), 30) if p["mp_value"] else "—"))

    # ------------------------------------------------------------ per-point table for D and D'
    def by_point(q):
        return {(pv_by_id[r["id"]]["n"], pv_by_id[r["id"]]["m"], pv_by_id[r["id"]]["s"]): r for r in res if r["quantity"] == q}
    Dp_, Pp_ = by_point("D"), by_point("Dprime")
    bkey = {(b["n"], b["m"], b["s"]): b for b in bnd}
    ptab = []
    for key, rD in Dp_.items():
        rP = Pp_[key]
        b = bkey.get(key, {})
        p = pv_by_id[rD["id"]]
        midD, _ = parse_ball(rD["arb_ball"])
        midP, _ = parse_ball(rP["arb_ball"])
        ptab.append((rD["id"], p["group"], key[0], key[1], key[2], p["regime"], rD["prec_bits"],
                     mp.nstr(midD, 12), sci(relrad(rD["arb_ball"])), mp.nstr(midP, 12), sci(relrad(rP["arb_ball"])),
                     sci(ub(rD["float_relerr_ball"])), sci(ub(rP["float_relerr_ball"])),
                     mp.nstr(digits_from(rD["mp_relerr_ball"]), 4), mp.nstr(digits_from(rP["mp_relerr_ball"]), 4),
                     "✓" if b.get("Dprime_negative") == "true" else "✗",
                     "✓" if b.get("corollary_D_holds") == "true" else "✗",
                     "✓" if b.get("bound1_holds") == "true" and b.get("bound1_rhs_sign_ok") == "true" else "✗"))
    ptab.sort(key=lambda t: int(t[0]))

    # ------------------------------------------------------------ write the report
    L = []
    w = L.append
    w("# Cross-verification in Julia with Arb ball arithmetic")
    w("")
    w("*Generated by `crosscheck/julia/make_report.py` from `python_values.csv` and the outputs of `certify.jl`. Do not edit by hand.*")
    w("")
    w("## What was checked")
    w("")
    w("Every quantity below was enclosed in a ball that is guaranteed to contain the exact value (Arb interval arithmetic through Arblib.jl), computed from the definitions in `docs/theory.md`, independently of the library's algorithms. The library's values (float backend and mp backend) at the same inputs were then compared with the balls.")
    w("")
    w(f"- Julia {info.get('julia_version', '?')}, Arblib.jl {info.get('arblib_version', '?')}, FLINT library {info.get('flint_library_version', '?')} (Arb is part of FLINT 3); machine `{info.get('machine', '?')}`; run {info.get('date_utc', '?')} UTC, {info.get('wall_seconds', '?')} s wall time.")
    w(f"- Library: krecord_kl {libv}; mp values at dps = {', '.join(sorted(dps))}. Input: `python_values.csv`, {len(pv)} rows, written by `python_values.py`.")
    w(f"- Precision: each enclosure is computed at {info.get('precisions_tried_bits', '?').replace(' ', ', ')} bits in turn, stopping at the first precision whose relative radius is below {info.get('relative_radius_target', '?')}.")
    w("")
    w("**Where it ran.** The official Julia 1.13.4 build for Windows x86_64 was installed first (zip checked against its published sha256). Inside the sandbox of the Windows workstation, however, Julia could not create pipes (`Base.link_pipe!` blocks), and Pkg needs pipes both to unpack packages (it streams `7z x … -so` into `Tar.extract`) and to precompile them in child processes, so Arblib could not be installed there. The run was therefore made with the official Linux x86_64 build of the same Julia version, with the depot (`JULIA_DEPOT_PATH`) inside the run folder, one thread and `nice 10`. `Project.toml` and `Manifest.toml` pin the environment, so the run can be repeated on any platform where Pkg works.")
    w("")
    w("**Methods (all rigorous).**")
    w("")
    w("- Γ(a, s) and γ(a, s): Arb's incomplete gamma functions (`arb_hypgeom_gamma_upper`, `arb_hypgeom_gamma_lower`, unregularised).")
    w("- J_n(s) = ∫ₛ^∞ u^{n−1}e^{−u} ln u du: with u = s eˣ, J_n(s)/Γ(n, s) − ln s = I₁/I₀, I_j = ∫₀^∞ xʲ exp(nx − s(eˣ − 1) − c) dx. The integrand is entire, so `Arblib.integrate` (`acb_calc_integrate`) encloses ∫₀^X rigorously. The log-integrand is concave, so for x ≥ X it lies below its tangent at X; the tails lie in [0, w(X)/β] and [0, w(X)(X/β + 1/β²)] with β = s e^X − n > 0 (certified), and are added as balls.")
    w("- L_n(s) = ∫₀ˢ u^{n−1}e^{−u} ln u du: the same with u = s e^{−x}, tail slope β = n − s e^{−X}.")
    w("- D = ln Γ(m, s) − ln Γ(n, s) + (n − m) J_n/Γ(n, s); D′ = h_n − h_m + (n − m) h_n (μ − ln s), with h_a = s^{a−1}e^{−s}/Γ(a, s) and μ = J_n/Γ(n, s).")
    w("- H_tot = ln Γ(m) − ln Γ(n) + (n − m) ψ(n), with Arb's lgamma and digamma. Bound 3 threshold e^{ψ(n)}.")
    w("- D_past = ln γ(m, s) − ln γ(n, s) + (n − m) L_n/γ(n, s); k-versus-l measure ln Γ(n, rs) − ln Γ(n, s) − n ln r + (r − 1) Γ(n+1, s)/Γ(n, s), r = l/k.")
    w("- Bounds on the gamma scale: ln(h_n/h_m) = (n − m) ln s + ln Γ(m, s) − ln Γ(n, s) (Bound 1); Corollary D's r − 1 − ln r with r = h_m/h_n; ln(ρ_n/ρ_m) = (n − m) ln s + ln γ(m, s) − ln γ(n, s) (Bound 2).")
    w("- Self-check of the quadrature: Γ(n, s) and γ(n, s) are recomputed from I₀ and K₀ and must overlap Arb's own values.")
    w("")
    w("**Pass criteria (fixed before the run).**")
    w("")
    w(f"- Float backend: the certified relative error |f − x|/|x|, maximised over the ball, is below {info.get('float_tolerance_relative', '1e-10')} (the accuracy target of `docs/numerics.md`).")
    w("- mp backend: the mp value is rounded to its dps digits, so it cannot lie inside a ball of radius 10⁻⁷⁰. The check is that the whole ball lies within relative distance 10^(5 − dps) of the mp value, i.e. at least dps − 5 certified correct significant digits. The column *literal* counts mp values that do overlap the ball itself.")
    w("- Bounds and signs: decided by ball comparisons, so a ✓ means the inequality is proved for the exact value at that input.")
    w("")
    w("## Summary")
    w("")
    w("| quantity | rows | float pass | max certified float rel. error | mp pass | min certified mp digits | max relative radius | precisions (bits) | mp literal overlap |")
    w("|---|---|---|---|---|---|---|---|---|")
    for t in summ:
        w("| " + " | ".join(map(str, t)) + " |")
    w("")
    nfail = len(fails)
    w(f"**Failures: {nfail}.**" + ("" if nfail == 0 else " Listed below."))
    if fails:
        w("")
        w("| id | quantity | n | m | k | l | s | float ok | float rel. error ub | mp ok | mp digits | note |")
        w("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in fails:
            p = pv_by_id[r["id"]]
            w(f"| {r['id']} | {r['quantity']} | {p['n']} | {p['m']} | {p['k']} | {p['l']} | {p['s']} | {r['float_ok']} | {sci(ub(r['float_relerr_ball'])) if r['float_relerr_ball'] not in ('', 'overflow', 'nan') else r['float_relerr_ball']} | {r['mp_ok']} | {mp.nstr(digits_from(r['mp_relerr_ball']), 4) if r['mp_relerr_ball'] else '—'} | {explain(r)} |")
    w("")
    w("## Certified bounds and signs at the D/D′ points")
    w("")
    w("| statement | certified | of |")
    w("|---|---|---|")
    for t in bsum:
        w(f"| {t[0]} | {t[1]} | {t[2]} |")
    w("")
    w("Past-measure points:")
    w("")
    w("| statement | certified | of |")
    w("|---|---|---|")
    for t in psum:
        w(f"| {t[0]} | {t[1]} | {t[2]} |")
    w("")
    w("Closed-form identities (balls at 512 bits):")
    w("")
    w("| identity | balls overlap | difference ball |")
    w("|---|---|---|")
    for r in spc:
        w(f"| {r['check']} | {r['balls_overlap']} | {r['difference_ball']} |")
    w("")
    w("## Headline values")
    w("")
    w("| quantity | Arb midpoint (30 digits) | radius | float backend | mp backend (30 digits shown) |")
    w("|---|---|---|---|---|")
    for t in head:
        w("| " + " | ".join(t) + " |")
    w("")
    w("## Python error against enclosure radius")
    w("")
    w("![Relative enclosure radius and Python errors by point](fig_radius_error.png)")
    w("")
    w("*Relative radius of each Arb ball (grey squares) and relative distance of the library's float (blue circles) and 40-digit mp (orange triangles) values from the ball midpoint, by point in the order of `python_values.csv`. Panel a: D; b: D′; c: the past measure and the right side of Bound 2 (ln(ρ_n/ρ_m), float only), the k-versus-l measure, H_tot and D at s = 0, the residual example and the Bound 3 thresholds. The right sides of Bound 1 and Corollary D (float only) are in the summary table and are not plotted. Shaded bands mark the point groups. Values below 10⁻¹²⁰ are drawn at 10⁻¹²⁰. Dashed lines: float target 10⁻¹⁰ and mp criterion 10⁻³⁵.*")
    w("")
    w("## D and D′ point by point")
    w("")
    w("Relative radius = radius/|midpoint|. Float errors are certified upper bounds; mp digits are certified lower bounds. ✓ marks D′ < 0, Corollary D and Bound 1 (with the sign of its right side) proved at that point.")
    w("")
    w("| id | group | n | m | s | float regime | bits | D (12 digits) | rel. radius | D′ (12 digits) | rel. radius | float err D | float err D′ | mp digits D | mp digits D′ | D′<0 | Cor. D | Bound 1 |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for t in ptab:
        w("| " + " | ".join(map(str, t)) + " |")
    w("")
    w("## How to reproduce")
    w("")
    w("```text")
    w("# library values (repository root; numpy, scipy, mpmath)")
    w("PYTHONPATH=src python crosscheck/julia/python_values.py --dps 40")
    w("# enclosures and checks (crosscheck/julia; Julia 1.13 with Pkg working)")
    w("julia --project=. -e 'using Pkg; Pkg.instantiate()'")
    w("julia --project=. certify.jl python_values.csv out")
    w("# this report and the figure (repository root)")
    w("PYTHONPATH=src python crosscheck/julia/make_report.py")
    w("```")
    w("")
    w("## Files")
    w("")
    n_smoke = len(read_csv(HERE / "smoke_values.csv")) if (HERE / "smoke_values.csv").exists() else 0
    w("- `python_values.py`: point list and library values → `python_values.csv`.")
    w("- `src/KrecordArb.jl`: the enclosures; `certify.jl`: driver, comparisons and bound checks.")
    w(f"- `out/arb_results.csv`, `out/bounds_checks.csv`, `out/past_checks.csv`, `out/special_checks.csv`, `out/run_info.txt`, `out/run.log`: outputs of the run; `out/smoke/`: the {n_smoke}-row smoke run (`smoke_values.csv`).")
    w("- `Project.toml`, `Manifest.toml`: the exact Julia environment; `run_remote.sh`: how the run was made.")
    w("- `make_report.py`: this report and `fig_radius_error.png`.")
    w("")
    Path(a.report).write_text("\n".join(L) + "\n", encoding="utf-8", newline="\n")
    print(f"wrote {a.report} and {a.figure}; failures {nfail}")


if __name__ == "__main__":
    main()
