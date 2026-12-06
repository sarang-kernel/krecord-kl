# Cross-verification in Maple (cancelled; never run in Maple)

**Status (6 December 2026).** No licensed Maple could be obtained, and the check was cancelled
(`docs/decisions.md`, D97). The scripts below are kept as written and dry-run; anyone with Maple can
still run them as described.

This directory holds a third independent evaluation of the gamma-scale quantities, in Maple, beside
the R/MPFR check (`crosscheck/r`) and the Julia/Arb enclosures (`crosscheck/julia`). It was written
without access to a licensed Maple, so **it has not been run in Maple**. Its algorithm was dry-run in
Python with mpmath (`dryrun_mpmath.py`, results in `dryrun.csv`): all 324 points tried, which include
every point of the hardest regimes of the R check, agree with MPFR to at least 62 significant digits.
That tests the formulas, branches, break points, guard digits and precision control, not the Maple
syntax or Maple's own quadrature.

## What it computes

`krecord_kl.mpl` evaluates the measures from Maple's own special functions and quadrature, a route
that neither the library nor the R check takes:

- Γ(a, s), ln Γ(a) and ψ(a) from Maple's `GAMMA`, `lnGAMMA` and `Psi`;
- the conditional log-moments μ_a(s) = E[ln U | U > s] and λ_a(s) = E[ln U | U < s], U ~ Gamma(a, 1),
  by `evalf(Int(...))` on rescaled integrands (header of `krecord_kl.mpl`);
- D, D′, the past measure and its derivative, the k-versus-l measure, H_tot, the gamma hazards, the
  t-scale measures for the four parents of the verification suite, and the derived quantities of the
  bounds and thresholds (861 of the 926 points of `crosscheck/r/points.csv`, of 24 quantity types; a 25th, s(t), has no point).

Each value is computed at two settings of `Digits` (d and d + 25) until they agree to 10⁻⁴⁰ relative.
The paper-claim quantities of Theorem 2.2 and (4.2)–(4.6) and the two-term asymptotic diagnostic (65
points) are not covered; the R check covers them.

**What the dry run cannot show.** It uses mpmath's tanh-sinh quadrature, not Maple's `evalf(Int)`.
`kr_quad` asks Maple for its double-exponential rule (`method = _Dexp`), the same family, on every
piece, including the semi-infinite pieces [b, ∞) of the upper integrals; how Maple's `_Dexp` treats an
infinite range, and whether it handles the end-point singularity y^(a−1) of the lower integrand for
orders below 1 (taken at y = 0, where y is exact) at 75–400 digits, is untested. If Maple refuses a
method or a range, the points fail visibly with an error row. A quadrature that
is wrong in the same way at both precisions passes the two-precision control, so a disagreement with
MPFR in `REPORT_maple.md` is the real test. The dry run also never takes the branch for D′ at s = 0,
since no point has it.

## How to run it (Maple 2025 or later; any recent version should do)

From the repository root:

```text
python crosscheck/maple/make_points.py              # points_maple.mpl (committed; rerun only if points.csv changes)
cmaple -q crosscheck/maple/run_maple.mpl            # maple_values.csv
python crosscheck/maple/compare_maple.py            # comparison_maple.csv and REPORT_maple.md; exit 1 on a disagreement
```

On Windows the command-line Maple is usually
`"C:\Program Files\Maple 2025\bin.X86_64_WINDOWS\cmaple.exe"`. In the Maple GUI, set the current
directory to the repository root (`currentdir("C:/.../krecord-kl")`) and run
`read "crosscheck/maple/run_maple.mpl";`. The run prints its progress every 25 points; expect tens of
minutes (each value needs up to four numerical integrals at two precisions).

A point whose evaluation fails is written with its Maple error message and counted in the report;
`compare_maple.py` then exits with status 1. If the run fails at the start, the likely cause is a
Maple version difference in one of the few library calls used (`fopen`, `fprintf`, `StringTools`,
`evalf(Int(...))`); `krecord_kl.mpl` itself uses only core functions.

## Tolerances

Maple against R/MPFR and against the library's 40-digit backend: 10⁻³⁶ relative (the R check's
tolerance for the mp backend). The library's double-precision backend against Maple: 10⁻¹⁰, the
documented target, excluding values below 10⁻²⁹⁰ in magnitude.

## Files

| File | What it is |
|---|---|
| `krecord_kl.mpl` | the Maple procedures |
| `run_maple.mpl` | evaluates every point and writes `maple_values.csv` |
| `make_points.py` | writes `points_maple.mpl` (exact rational inputs) from `crosscheck/r/points.csv` |
| `points_maple.mpl` | the 926 points as Maple data |
| `compare_maple.py` | the comparison and `REPORT_maple.md` |
| `dryrun_mpmath.py`, `dryrun.csv` | the dry run of the same algorithm in mpmath against the MPFR values |
