# Numerical methods and measured accuracy

This document describes how each function of the gamma-scale core is evaluated, why each method was chosen, how accurate it is, and which failure modes were found on the way.

- Every accuracy figure is a relative error against the mp backend at 25–30 significant digits. The figures come from the files in `results/calibration/` and from check C24 (`results/verification_results.csv`).
- The calibration grid is n, m ∈ {0.5, 1, 2, 3, 5, 10, 20} with n ≠ m (42 pairs), and the 16 values s ∈ {10⁻⁶, 10⁻³, 0.1, 0.5, 1, 1.9, 2.1, 5, 20, 100, 500, 2000, 10⁴, 10⁵, 10⁶, 10⁸}.
- The target is 10⁻¹⁰ for every function.
- Figures are rounded to two significant digits (three for the grid maxima of D and D′). The tables of §1 are generated from the files written by `scripts/calibrate.py`.

## 1. Summary of measured accuracy (double-precision backend)

| Function | Points | Max relative error | Median | Worst at |
|---|---|---|---|---|
| D | 672 | 1.25 × 10⁻¹² | 2.0 × 10⁻¹⁶ | (n, m, s) = (1, 0.5, 1) |
| D′ | 672 | 1.20 × 10⁻¹¹ | 2.4 × 10⁻¹⁶ | (n, m, s) = (0.5, 1, 100) |
| D̄ (past) | 630 | 1.2 × 10⁻¹³ | 3.0 × 10⁻¹⁶ | (n, m, s) = (2, 3, 2.1) |
| D̄′ | 462 | 3.3 × 10⁻¹³ | 1.7 × 10⁻¹⁵ | (n, m, s) = (5, 3, 5) |
| D_kvl (k versus l) | 560 | 6.0 × 10⁻¹³ | 2.6 × 10⁻¹⁶ | (n, k, l) = (2, 1, 1.01), s = 10⁻⁶ |
| h_a (gamma hazard) | 112 | 2.6 × 10⁻¹⁴ | 1.4 × 10⁻¹⁶ | a = 0.5, s = 1 |
| ρ_a (gamma reverse hazard) | 77 | 3.7 × 10⁻¹⁴ | 4.1 × 10⁻¹⁶ | a = 10, s = 500 |

D̄ and D̄′ are tested for s ≤ 10⁶. Points where the reference value is below 10⁻²⁹⁰ (exponentially small D̄′) are excluded, because their relative error is not meaningful. The worst error by s is in `results/calibration/calibration_by_s.csv`:

| s | D | D′ | D̄ | D̄′ | D_kvl |
|---|---|---|---|---|---|
| 10⁻⁶ | 8.4e-16 | 6.1e-15 | 3.3e-14 | 3.9e-15 | 6.0e-13 |
| 10⁻³ | 1.5e-15 | 1.0e-14 | 4.0e-14 | 6.3e-15 | 5.6e-13 |
| 0.1 | 4.9e-15 | 2.7e-15 | 1.2e-14 | 1.5e-14 | 5.0e-13 |
| 0.5 | 2.4e-13 | 2.2e-13 | 4.6e-15 | 9.7e-15 | 4.5e-14 |
| 1 | 1.3e-12 | 1.6e-12 | 2.8e-15 | 3.7e-14 | 2.5e-13 |
| 1.9 | 7.4e-14 | 8.4e-13 | 8.4e-15 | 4.4e-14 | 1.6e-13 |
| 2.1 | 6.8e-14 | 8.7e-13 | 1.2e-13 | 3.1e-13 | 2.0e-13 |
| 5 | 3.6e-14 | 1.2e-12 | 7.2e-14 | 3.3e-13 | 3.2e-15 |
| 20 | 1.5e-14 | 2.9e-12 | 1.7e-14 | 2.0e-13 | 9.7e-15 |
| 100 | 1.6e-15 | 1.2e-11 | 8.4e-16 | 1.2e-14 | 4.4e-14 |
| 500 | 2.1e-16 | 2.1e-16 | 8.4e-16 | 3.7e-14 | 2.3e-14 |
| 2000 | 2.1e-16 | 2.1e-16 | 8.4e-16 | — | 1.4e-14 |
| 10⁴ | 2.6e-16 | 4.0e-16 | 8.4e-16 | — | 1.5e-14 |
| 10⁵ | 3.7e-16 | 4.2e-16 | 8.4e-16 | — | 1.9e-14 |
| 10⁶ | 2.3e-16 | 3.9e-16 | 8.4e-16 | — | 3.1e-14 |
| 10⁸ | 2.2e-16 | 1.8e-16 | — | — | 1.5e-14 |

**Near-diagonal pairs and large orders.** These are tested at s ∈ {10⁻⁴, 0.5, 1.01, 1.2, 1.5, 5, 30, 100, 10³, 10⁵, 10⁸}; the data are in `results/calibration/near_diagonal_and_large_orders.csv`. The maxima of D for the near-diagonal pairs occur at s = 1.01, just above the small-s regime (and for the large orders at s = 10⁻⁴); the maxima of D′ occur at s = 100, and for the large orders at s = 10³, where the centred derivative is used. (80, 79) had 7.2 × 10⁻¹² at s = 0.5 before code review round 1 (N1); large orders now use the adaptive form at s ≤ 1. Large orders up to 1000, including (300, 1), (500, 2) and (1000, 1), are covered by the tests (`test_large_orders`, `test_large_order_closed_form_fallback`) and by the code review probe recorded in §3.5.

| (n, m) | D | D′ |
|---|---|---|
| (2, 2.01), (2.0001, 2), (1, 1.001), (2, 1.8), (3, 2.9), (0.5, 0.6) | ≤ 1.9 × 10⁻¹³ | ≤ 1.2 × 10⁻¹¹ |
| (5, 4.999), (10, 10.2) | ≤ 3.4 × 10⁻¹⁴ | ≤ 9.1 × 10⁻¹² |
| (100, 1), (1, 100), (1, 200), (0.5, 200), (150, 200), (200, 150) | ≤ 1.7 × 10⁻¹⁴ | ≤ 1.6 × 10⁻¹² |
| (80, 79), (150, 149.7) | ≤ 1.1 × 10⁻¹⁴ | ≤ 3.6 × 10⁻¹³ |

**Regimes added after the panel review.** `results/calibration/extended_cases.csv` (546 points, 30–40-digit references) covers the cases the reviews found outside the grid. The table gives the worst relative error per group.

| Group | Function | Worst relative error |
|---|---|---|
| past measure near the diagonal, 11 pairs from (2.0001, 2) to (1000, 999), s from 10⁻³⁰⁰ to 10⁶ | D̄ | 4.2 × 10⁻¹⁴ |
| | D̄′ | 2.4 × 10⁻¹³ |
| past measure for large orders near the bulk, orders 200–1000 | D̄ | 1.4 × 10⁻¹⁴ |
| | D̄′ | 1.5 × 10⁻¹² |
| past measure at extreme order ratios, from (1, 1000) at s = 10⁻³⁰⁰ to (50, 40000) at s = 10⁻⁸ (D50) | D̄ | 1.6 × 10⁻¹³ |
| | D̄′ | 1.9 × 10⁻¹⁵ |
| k-versus-l measure with l/k near 1, down to l/k = 1 + 10⁻⁷ | D_kvl | 2.9 × 10⁻¹⁴ |
| k-versus-l measure for orders 0.05–0.9 at s from 10⁻³⁰⁰ to 10⁻⁹ (D45) | D_kvl | 4.2 × 10⁻¹³ |
| D′ in the bulk of large near-diagonal orders, up to (2000, 1999) | D′ | 6.6 × 10⁻¹⁴ |
| D′ just below s_asym, orders up to 60, s from 0.3 to 0.999 s_asym | D′ | 7.6 × 10⁻¹¹ |
| orders 0.05–1 paired with orders 65–1000 (both orderings), s from 10⁻³⁰⁰ to 10⁻² (D52) | D | 4.5 × 10⁻¹³ |
| | D′ | 3.7 × 10⁻¹⁴ |
| unconditional value near the diagonal, up to (1000, 1000.01) | H_tot, D(n, m, 0) | 0 (to the printed digits) |

**Known accuracy limit: orders far below the calibrated range** (panel review C′-F13, A′-N4; decision D43). For orders below about 0.01 the closed form at s ≤ 1 cancels as about 1/n and misses the target. Measured (`results/dev_measurements.csv`): D and D′ have 7.5 × 10⁻¹¹ and 9.7 × 10⁻¹¹ at (n, m, s) = (0.01, 1, 0.5), 9.0 × 10⁻¹⁰ and 6.4 × 10⁻¹⁰ at (0.000303, 0.641538, 0.005823), and 3.7 × 10⁻⁹ and 5.4 × 10⁻⁹ at (0.001762, 1.55577, 0.698019). At (0.05, 1, 0.5) they are 2.7 × 10⁻¹² and 3.4 × 10⁻¹², and at (0.1, 1, 0.5) 4.8 × 10⁻¹³ and 5.9 × 10⁻¹³. Record orders are integers, so the paper's cases are unaffected.

**Limits that no longer apply.** Two limits listed after code review round 1 were removed by the panel-review fixes:
- D′ for orders 45–60 just below s_asym reached 1.1–1.7 × 10⁻¹⁰ (1.7 × 10⁻¹⁰ for (60, 59.75) at 0.999 s_asym, re-created in `results/dev_measurements.csv`). It is now at most 7.6 × 10⁻¹¹ (D37).
- The past measure near the diagonal had no centred form. The closed form lost up to 6.3 × 10⁻⁵, at (3, 3.00001) and s = 2, and 8.2 × 10⁻⁵ for (1000, 999) at s = 10⁻³⁰⁰ (D34).

One point is excluded: (61, 60) at s = 10⁻⁴. There D′ ≈ −7.2 × 10⁻³¹⁷ is subnormal, and the relative error of 2.7 × 10⁻⁷ is a consequence of subnormal arithmetic. The absolute error is 2 × 10⁻³²³, one subnormal unit (`results/dev_measurements.csv`).

The Arb cross-check (`crosscheck/julia/REPORT.md`) found a second point of the same kind: D′ at (240, 239), s = 1, is −5.05 × 10⁻⁴⁶⁵, below the smallest subnormal double. The float backend returns −0.0, the correctly rounded double with the correct sign. The relative criterion cannot be met there, and the report lists the point as a failure with this explanation.

**Speed.** These were measured on this host (8 logical CPUs, one process), vectorised over 10⁴ values of s spaced logarithmically in [10⁻⁴, 10⁸] (`results/calibration/timing_float.csv` and `timing_mp.csv`). Timings vary with machine load; an earlier run under load gave 31–50 µs for D. They come from `scripts/calibrate.py`, run after the panel-review fixes (the change in D′ comes from the error-estimate choice of form, D36). The centred forms of the past measure and the k-versus-l measure take about 1–8 ms per value (`results/dev_measurements.csv`, single runs over 1000 values of s).
- **Past measure.** The centred form is used near the diagonal, at large orders, and for adjacent integer orders: (n, n − 1) takes it from n = 3 at s = 10⁻⁶, n = 7 at s = 0.5, n = 10 at s = 5 and n = 14 at s = 50. Hence D̄(20, 19) costs 6.1 ms per value against 43 µs for D̄(3, 1).
- **k-versus-l measure.** The centred form is used only where the closed form cancels by more than 10³ (D48). Hence (n, k, l) = (3, 5, 6) costs 36 µs and (3, 100, 101) 5.8 ms per value.
- **Correction.** An earlier version of this paragraph said that only near-diagonal and large-order cases pay for these forms; that was wrong (panel review A′-R2-S4).

| | per value |
|---|---|
| float D, pairs (3, 1), (2, 5), (10, 3) | 12–16 µs |
| float D, near-diagonal (2, 2.01) | 30 µs |
| float D′, pairs (3, 1), (2, 5), (10, 3) | 28–33 µs |
| float D′, near-diagonal (2, 2.01) | 57 µs |
| mp D at 30 digits, (3, 1) | 0.9–15 ms (slowest near s = 100) |
| mp D′ at 30 digits, (3, 1) | 1.7–35 ms |

## 2. Why straightforward code fails

**1. Cancellation in the closed form.**
- D ≈ d²/(2s²) at large s, but the closed form ln[Γ(m, s)/Γ(n, s)] + d J_n/Γ(n, s) is a difference of two terms of size d ln s.
- Even with Γ and J_n exact to double precision, the relative error is of order ε s² ln s/|d|, with ε = 2.2 × 10⁻¹⁶.
- Measured with the exact scaled recurrence (check C24, (n, m) = (3, 1)): 1.5 × 10⁻¹² at s = 100, 8.4 × 10⁻¹⁰ at 10³, 2.0 × 10⁻⁷ at 10⁴ and 1.7 × 10⁻³ at 10⁶. Figure `fig_numerics.png` shows this growth against the library.

![Relative error of D in double precision: the library against the plain closed form, for (3, 1) and (2, 5).](../results/figures/fig_numerics.png)

**2. Underflow.** Γ(a, s) ~ s^{a−1}e^{−s} underflows beyond s ≈ 745 in double precision.

**3. Quadrature of J_n.**
- A generic quadrature of ∫ₛ^∞ u^{n−1}e^{−u} ln u du on [s, s + 1, s + 10, ∞) loses accuracy for s > 50. This happened in the review's first verification draft.
- In the mp backend J_n is computed as ∂Γ(a, s)/∂a by `mpmath.diff`.

**4. The uncentred stable form.**
- D = d E_w ln(1 + V/s) + ln E_w(1 + V/s)^{−d} avoids underflow, but its two terms still cancel.
- It has error 4.2 × 10⁻¹¹ at s = 1000 with adaptive quadrature (C20).

**5. Cancellation in the derivative.**
- D′ = h_n[D − (r − 1 − ln r)] subtracts two quantities of size d²/(2s²) to obtain d²/s³.
- Even in centred form it loses a factor of order s.

## 3. D: regimes and methods

The regime is chosen per point:

| Regime | Condition | Method |
|---|---|---|
| unconditional value | s = 0 | D = H_tot = ln Γ(m) − ln Γ(n) + d ψ(n), in double precision unless its terms cancel by more than a factor of 100 (near the diagonal or at large orders), then from the mp backend at 20 digits (D39) |
| exact | s = ∞ | D = 0 |
| closed form | 0 < s ≤ S_SMALL = 1, \|d\| ≥ 0.25, max(n, m) ≤ 60, cancellation factor ≤ `CANCEL_MAX` | ln Γ(m, s) − ln Γ(n, s) + d E[ln U \| U > s] (below) |
| near-diagonal | 0 < s ≤ 1, max(n, m) ≤ 60, and \|d\| < 0.25 or a closed-form cancellation factor above `CANCEL_MAX` = 10³ (D46) | centred Gauss–Legendre on X = ln U (below) |
| centred Gauss–Laguerre | 1 < s < s_asym(n, m), max(n, m) ≤ 60 | log1p(E_w[e^Y − 1 − Y]) with N = 80 nodes |
| centred adaptive | 0 < s < s_asym(n, m), max(n, m) > 60 | same integrand, `scipy.integrate.quad`; closed form where D > 50 |
| asymptotic | s ≥ s_asym(n, m) | Σ_{j=2}^{12} c_j s^{−j} |

### 3.1 Closed form (small s)

- **ln Γ(a, s)** = ln Q(a, s) + ln Γ(a), using `scipy.special.gammaincc` and `gammaln`; `special.log_upper_gamma`.
- **E[ln U | U > s]** = (ψ(n) − L_n(s)/Γ(n)) / Q(n, s), where L_n is evaluated by the convergent series

  L_n(s) = sⁿ Σ_{j≥0} (−s)^j/j! [ln s/(n + j) − 1/(n + j)²],

  which follows from integrating ∫₀¹ w^{n−1+j} ln w dw = −1/(n + j)² term by term. The series avoids the integrable singularity of the integrand at 0 when n < 1, which a quadrature would meet (design reviewer C, F5). It is used for s ≤ 2, where its alternating terms stay below e^s in size. Code: `special._series_L_over_gamma` and `cond_log_mean_upper`.

**Why S_SMALL = 1.** At s = 0.25, Gauss–Laguerre has error 2.9 × 10⁻⁷ against 6.1 × 10⁻¹⁵ for the closed form. At s = 1 they are 1.6 × 10⁻¹³ and 1.3 × 10⁻¹². At s = 2 they are 7.1 × 10⁻¹⁴ and 1.1 × 10⁻¹². The crossover is near 1. (Worst over the 42 grid pairs; `scripts/dev_measurements.py`, `results/dev_measurements.csv`.)

### 3.2 Centred Gauss–Laguerre (mid-range)

1. **Substitution.** With V = U − s given U > s, the density of V is proportional to w(v) = (1 + v/s)^{n−1}e^{−v} on (0, ∞). Put L = ln(1 + V/s) and Y = −d(L − E_w L). Then

   D = ln E_w e^Y = log1p(E_w[e^Y − 1 − Y]),

   because E_w Y = 0. The integrand e^Y − 1 − Y is non-negative and of size Y²/2, so nothing cancels.
2. **Quadrature.** E_w is computed with the N-point Gauss–Laguerre rule for the weight e^{−v}. The remaining factor (1 + x_i/s)^{n−1} is folded into normalised weights, in log space with the maximum subtracted.
3. **N = 80.** Measured over 18 pairs including (50, 1), (1, 50), (60, 59) and non-integer orders, at 8 points of s ∈ [2, 0.99 s_asym] each: N = 80 gives ≤ 7.1 × 10⁻¹⁴, and N = 160 gives ≤ 1.1 × 10⁻¹². Larger rules are worse because numpy's Laguerre weights underflow; weights that underflow to 0 are dropped (`special.gauss_laguerre`). At N = 300 no weight is representable (`results/dev_measurements.csv`).
4. **e^Y − 1 − Y.** It is evaluated by its Taylor series Σ_{j≥2} Y^j/j! (terms to j = 13) for |Y| < 0.1, and as `expm1(Y) − Y` otherwise (`special.phi2`). Design reviewer Z (F4) showed that the plain `expm1(Y) − Y` loses accuracy as s grows.
5. **Limit.** The rule is calibrated for max(n, m) ≤ 60 (`GL_MAX_ORDER`).

### 3.3 Asymptotic series (large s)

1. **Coefficients.** c_j(n, m) for j ≤ 12 are computed exactly for each pair by truncated power-series arithmetic at 60 digits, and cached (`divergence.asymptotic_coeffs`). The derivation is in `docs/theory.md` §4. Exactness is checked for c₂ = d²/2 and c₃ = d²(n − 3) − d³/3.
2. **Threshold.** The series is used from s_asym(n, m) = (max(|c₁₂|, |c₁₁|)/(|c₂| · 10⁻¹⁵))^{1/10}, where the last two kept terms are below 10⁻¹⁵ of the leading term. On the calibration grid s_asym lies between 102, for (5, 1), and 444, for (20, 10). Off the grid it is 77 for (5, 4.999) and 6983 for (200, 150). Beyond it the series has error ≤ 3.7 × 10⁻¹⁶ (`results/calibration/calibration_by_s.csv`, s ≥ 500).
3. **Why not a generated file.** A symbolic expansion in free n and d to order 12 did not finish in 20 minutes (a development observation; not rerun). The exact per-pair arithmetic takes about 0.02 s for a new pair (`results/dev_measurements.csv`) and is cached.
4. **D′.** The differentiated series is used for D′ from a lower point, where its last kept terms fall below 10⁻¹² of the leading term (`PRIME_SERIES_TOL`, about 0.5 s_asym; §4 and D37).

### 3.4 Near-diagonal pairs at small s

- **Problem.** For |d| small, D = O(d²) but the closed form's terms are O(d), so its relative error is of order ε/d². Measured: 1.8 × 10⁻⁸ at d = 10⁻⁴ ((2.0001, 2) at s = 0.5; `results/dev_measurements.csv`).
- **Method.** On the scale X = ln U, the truncated density is proportional to exp(nx − eˣ) on (ln s, ∞). It is entire and decays doubly exponentially to the right and like e^{nx} to the left. An N = 256 Gauss–Legendre rule on the window

  [max(ln s, ln max(n, 1) − 45/min(n, m) − 5), ln(n + 40√n + 60)]

  converges exponentially.
- **Centring.** D is formed as log1p(E[e^Y − 1 − Y] + E[Y]) − E[Y], with Y = −d(X − μ). The rule's own centring error then cancels. This uses ln E e^{−d(X−μ)} = D − d(EX − μ).
- **Measured:** ≤ 4.7 × 10⁻¹⁵ on the near-diagonal pairs at s ≤ 1, where this rule applies (≤ 1.9 × 10⁻¹³ over all tested s). Code: `divergence._centred_x_gl`.

### 3.5 Large orders

For max(n, m) > 60 the centred form is integrated with `scipy.integrate.quad`, for s ≤ 1 as well as in the mid-range. At small s, the closed form cancels as ε ln Γ(n)/D for large orders, giving about 1.6 × 10⁻¹⁰ for (150, 149.7) at s = 0.5. The near-diagonal Gauss–Legendre rule degrades for orders of about 10³, giving 1.9 × 10⁻⁷ for (2000, 2000.05) at s = 0.5 (both re-created in `results/dev_measurements.csv`). Where D exceeds 50 (`LARGE_D`), the closed form is used instead: the centred form needs e^D, which overflows beyond about 709. A code review found D = inf for (1, 200) at s = 1.01; the closed form is accurate there because D ≫ 1. The closed form must be built on an accurate conditional log-mean. The first version of the fallback took it from the fixed 80-node Gauss–Laguerre rule, which is wrong for n above about 220: 120 % error for (1000, 1) (code review round 2, S5). The fallback now uses the adaptive μ = E[ln(U/s) | U > s] that the centred quadrature has already computed. `special.cond_log_mean_upper` likewise uses adaptive quadrature for orders above 60 (`GL_MAX_ORDER_SPECIAL`), which also covers the D′ bulk path.
- The integrand is evaluated in log space, as exp(Y + l) − (1 + Y)eˡ.
- The range is split at 40√max(n, m) + 40 beyond the mode of the larger order, with break points at both modes.
- The first version split the range at one mode only and returned NaN for (1, 100), because (1 + v/s)^{99} overflowed and the m-weighted mass lay beyond the split point (development history; that version was not kept).
- Historical: the first measurement, before code review round 1, gave ≤ 7.2 × 10⁻¹² for D and ≤ 1.8 × 10⁻¹² for D′ up to n, m = 200; the 7.2 × 10⁻¹² was (80, 79) at s = 0.5, since fixed (N1). The current figures are in §1.
- For orders up to 1000 (15 pairs, including (300, 1), (500, 2), (1000, 1), (1, 1000) and (240, 239), at 10 values of s from 10⁻⁶ to 1.01 s_asym): ≤ 6.4 × 10⁻¹⁴ for D and ≤ 1.1 × 10⁻¹³ for D′ against 30-digit mp (`results/dev_measurements.csv`). D′ was 1.3 × 10⁻¹² there before the error-estimate choice of form (D36).
- The method is slower than the fixed rule.

## 4. D′: regimes

| Condition | Method | Reason |
|---|---|---|
| s = 0 | right limit: 0 (n, m > 1), −1 (m = 1 < n), −∞ otherwise | theory §4 |
| s ≤ 1, \|d\| ≥ 0.25, max(n, m) ≤ 60 | closed form h_n − h_m + d h_n(μ − ln s) | no cancellation, since D = O(1) |
| s ≤ 1, \|d\| < 0.25, max(n, m) ≤ 60 | h_n[D − (eˣ − 1 − x)], x = d(μ − ln s) − D, from the Gauss–Legendre rule; closed form if \|x\| ≥ 30 | the closed form cancels as ε/\|d\| |
| the centred regimes (1 < s below the series switch; any s ≤ 1 for max(n, m) > 60) | the form with the smaller estimated rounding error: centred h_n[D − (eˣ − 1 − x)], about ε h_n [D + φ₂(x) + \|eˣ − 1\|(\|d μ\| + D)], or closed h_n − h_m + d h_n μ with μ = E_w L, about ε(h_n + h_m + \|d h_n μ\|); closed if \|x\| ≥ 30 | the forms are algebraically equal and cancel in different places: the closed form inside the bulk of near-diagonal orders, the centred one where eˣ is large (D36) |
| s ≥ the series switch (last kept terms below 10⁻¹² of the leading term, about 0.5 s_asym) | −Σ j c_j s^{−j−1} | both other forms cancel by a factor of order s there; the series is accurate to about 10⁻¹² (D37) |

The former rule (closed form for 1 < s ≤ max(n, m) + 1 unless |d| < 0.25) lost about four digits in the bulk of large near-diagonal orders: 1.1 × 10⁻⁸ for (1000, 999) at s = 990, 2.3 × 10⁻⁸ for (2000, 1999) at s = 2000 (`results/dev_measurements.csv`). The former switch to the series at s_asym left D′ at up to 1.7 × 10⁻¹⁰ just below it.

h_a = exp(−ln Z_a(s)) is computed through the log-scaled function, because Z_a(s) = eˢ s^{1−a}Γ(a, s) overflows for large a at small s. That overflow was hit at (61, 60) and s = 10⁻⁴ during development.

## 5. D̄ and D̄′ (past measure)

**D̄(s), closed form** = ln γ(m, s) − ln γ(n, s) + d E[ln U | U < s].
- **ln γ(a, s).** For s < a + 1 it uses the series γ(a, s) = e^{−s} s^a Σ_j s^j/(a(a+1)⋯(a+j)), which has no underflow at small s. Otherwise it uses ln Γ(a) + log1p(−Q(a, s)).
- **E[ln U | U < s].**
  - s ≤ 2: by the ratio of the two alternating series (code review S3).
  - Q(n, s) < 1/2: by the complement (ψ(n) − Q E[ln U | U > s])/(1 − Q).
  - otherwise, orders ≤ 60: by quadrature on (0, 1) with algebraic and log weights, which handles the w^{n−1} endpoint exactly.
  - otherwise, orders > 60: by adaptive quadrature in v = ln(s/U), with the weight exp(−n v − s e^{−v}) in log space and the range split around its mode (`special.lower_v_quadrature`). The algebraic-weight rule cannot resolve w^{n−1} for n of a few hundred. The panel reviewers measured 6.7 × 10⁻⁷ for (500, 400) at s = 450 with it, ZeroDivisionError from order 750 and nan from order 1024 (C′-F1, A′-S2); the regression tests `test_past_large_orders_near_bulk` and `test_past_very_large_orders` cover those points.

**D̄(s), centred form** (D34). With v = ln(s/U), γ(m, s)/γ(n, s) = s^{−d} E[e^{dv}], so

D̄ = ln E[e^{dv}] − d E[v] = log1p(E[e^Y − 1 − Y] + E[Y]) − E[Y],   Y = d(v − E v),

with the expectations by the same adaptive quadrature. The e^Y − 1 − Y integrand is formed with the weight in log space, so that e^Y cannot overflow where the weight is negligible.
- **When.** For |d| < 0.25, and wherever the closed form's cancellation factor (|ln γ(m, s)| + |ln γ(n, s)| + |d μ|)/|D̄| exceeds `CANCEL_MAX` = 10³. The second condition catches large orders with |d| small relative to √n: (1000, 999) at s = 10⁻³⁰⁰ lost 8.2 × 10⁻⁵ in the closed form.
- **Why.** The closed form cancels as ε|ln s|/d²: 6.3 × 10⁻⁵ for (3, 3.00001) at s = 2 and 2.4 × 10⁻⁶ for (2.0001, 2) at s = 10⁻⁴ (`results/dev_measurements.csv`).
- **Accuracy.** On the grid, D̄ ≤ 1.2 × 10⁻¹³ (1.4 × 10⁻¹² before code review fix S3). Near the diagonal ≤ 4.2 × 10⁻¹⁴, and for large orders near the bulk ≤ 1.4 × 10⁻¹⁴ (`extended_cases.csv`).
- **Cost.** About 1–8 ms per value, against about 40 µs for the closed form (D34 lists which inputs take it).
- **Extreme order ratios** (D50). Where D̄ exceeds `LARGE_D` = 50 the closed value is kept: the centred form overflows once D̄ exceeds about 709, for example for (1, 1000) at s = 10⁻³⁰⁰. At five such points the worst error is 1.6 × 10⁻¹³ (D̄) and 1.9 × 10⁻¹⁵ (D̄′).

**D̄′.** The direct form ρ_m − ρ_n + dρ_n(ln s − E[ln U | U < s]) has cancelling O(1/s) terms at small s. For (20, 10) at s = 10⁻⁶ its error is 2.5 × 10⁻⁶ (`results/dev_measurements.csv`); with the first version of the conditional log-mean, before code review fix S3, it was 1.4 × 10⁻⁴. The float backend therefore uses, for s ≤ max(n, m, 1), the exact covariance form

D̄′(s) = −(E_m W − E_n W) − d · E_n W · (E_{n+1} ln W − E_n ln W),

where E_a is the expectation for W ∈ (0, 1) with density proportional to w^{a−1}e^{−sw}.
- **Derivation.** d/ds E[g] = −Cov(g, W), and E_n[W^{−d} h]/E_n[W^{−d}] = E_m[h].
- **Evaluation.** For s ≤ 2 these moments come from the series ∫₀¹ w^{b−1}e^{−sw} dw = Σ_j (−s)^j/(j!(b + j)) and its derivative in b.
- **Beyond the bulk** (s > max(n, m, 1)), the true D̄′ is exponentially small, while the covariance form cancels at O(1/s). There the direct form is used instead, because its terms are themselves exponentially small.
- **Near the diagonal** (where D̄ uses its centred form; D35) both forms cancel as ε/d². Inside the bulk the covariance form is centred: with W = e^{−v},

  D̄′ = −[E((W − E W)(e^Y − 1 − Y)) + d Cov(W, ln W) E(e^Y − 1 − Y)] / E[e^Y],

  where every term is O(d²) by itself. Beyond the bulk, D̄′ = ρ_n(e^x − 1 − x − D̄) with x = ln(ρ_m/ρ_n) = −ln E[e^{dv}], the mirror of D′ = h_n[D − (eˣ − 1 − x)]; that form is not used inside the bulk, where ρ_n ≈ n/s multiplies a difference of O(1) terms at small s. The uncentred covariance form had 2.2 × 10⁻⁴ for (3, 3.00001) at s = 2 (`results/dev_measurements.csv`).
- **Measured:** ≤ 3.3 × 10⁻¹³ on the grid; near the diagonal ≤ 2.4 × 10⁻¹³ and for large orders near the bulk ≤ 1.5 × 10⁻¹² (`extended_cases.csv`).

## 6. The k-versus-l measure

With r = l/k:
- **s ≤ max(1, n + 1) or rs ≤ max(1, n + 1):** the closed form ln Γ(n, rs) − ln Γ(n, s) − n ln r + (r − 1)(n + s h_n(s)).
- **Otherwise:** the scaled form −ln r + (r − 1)n + ln[Z_n(rs)/Z_n(s)] − (r − 1) s (Z_n(s) − 1)/Z_n(s), with Z_n(x) − 1 = (n − 1)/x · Z_{n−1}(x) evaluated by the Legendre continued fraction. This avoids the cancellation in Z − 1, which design reviewer Z (F3) estimated at 2.6 × 10⁻⁸ at s = 10⁸ for the plain scaled form.
- **Constant case:** for n = 1 the value r − 1 − ln r is returned, computed as e^y − 1 − y with y = log1p(r − 1) so that it does not cancel near r = 1.
- **Near r = 1** (D38, D48): both forms above cancel as ε/(r − 1)². Each is evaluated together with its cancellation factor Σ|terms|/|value|, and where that exceeds `CANCEL_MAX` = 10³ the centred form below is used. On 2464 points the closed or scaled form's error stayed below 49 × (factor) × ε; it is 2.5 × 10⁻¹² at worst where the factor is ≤ 10³ (`results/dev_measurements.csv`). Until D48 the switch was |r − 1| < 0.25, which sent accurate pairs such as l/k = 1.2 to the quadrature. Under the k-law U = kΛ(X) ~ Gamma(n, 1) given U > s, and the log density ratio is linear in U, so D_kvl = ln E[e^{c(U − E U)}] with c = 1 − r. It is evaluated as log1p(E[e^Y − 1 − Y] + E[Y]) − E[Y], Y = c(V − E V), by adaptive quadrature in V = U − s (`special.upper_v_quadrature`), in about 2–6 ms per value. For n < 1 and s < 1 the quadrature works on the scale z = ln V, where the integrand is smooth (D45; before, n = 0.1 at s = 10⁻¹² was wrong by 7.5 × 10⁻², as measured in the panel review). The closed form had 1.6 × 10⁻⁵ at (n, k, l, s) = (1.023, 0.929, 0.929011, 1.44) and 8 × 10⁻² at l/k = 1 + 10⁻⁷ (`results/dev_measurements.csv`).
- **Measured:** ≤ 6.0 × 10⁻¹³ on the grid (2.5 × 10⁻¹³ under the switch rule of D38, which used the quadrature at more points); ≤ 2.9 × 10⁻¹⁴ for l/k near 1 and ≤ 4.2 × 10⁻¹³ for orders below 1 at s from 10⁻³⁰⁰ to 10⁻⁹ (`extended_cases.csv`). Before the centred form the grid maximum was 2.15 × 10⁻¹¹, at l/k = 1.01. Check C24 measures the k-versus-l measure on four (k, l) pairs (448 points; it omits l/k = 1.01), the calibration grid on five (560 points).

## 7. The mp backend

- **Formulas.** The closed forms are evaluated with `mpmath.gammainc`. All order arithmetic (n − m, n + 1, a − 1) is done in mp numbers. A code review found that forming n − m in double precision lost up to 10 digits at large s for orders whose difference is inexact in binary, such as (0.2, 5) at s = 10⁵. It also found that the past derivative needed −log₁₀ s extra digits at small s. J_n and L_n are computed by `mpmath.diff` of the incomplete gamma functions with respect to the order.
- **Working precision.** It is max(dps, current precision) plus 2 log₁₀ s + 10 digits, and twice that extra for D′, to absorb the cancellation at large s. The rule "never below the current precision" matters: an earlier version worked at a fixed dps, and `mpmath.diff` of the measures (used by `paper.theorem_2_2_proof_checks`) then returned 0 or about 10⁴², because the perturbed argument was rounded back.
- **Output precision.** Results are rounded to max(dps, current precision) on return. An earlier version rounded them to the caller's current precision, so a script at mpmath's default 15 digits received a 53-bit value whatever `dps` it requested. The internal working precision was right; only the result was truncated. The example script exposed it: its "55-digit" value ended in the binary expansion of a double. Now the 55-digit value of CUJ 1, 0.21463040543633825130202384572124419198384965510518545443…, matches an independent evaluation through the exact integer recurrence for J₃ to 57 digits. `tests/test_measures.py::test_mp_results_carry_requested_precision` guards this at the default context precision.
- **Near the diagonal.** The closed forms cancel as ε/d² in mp as well. 2⌈−log₁₀|n − m|⌉ guard digits are added for D, D̄, D̄′ and H_tot (and 2⌈−log₁₀|l/k − 1|⌉ for D_kvl; panel review B′-N1, A′-N3). Before, D(2, 2 + 10⁻¹², 0.5) at 30 digits had 17 correct digits. H_tot also gets ⌈log₁₀(max(n, m) + 1)⌉ digits for the size of ln Γ at large orders.
- **Inputs.** Pass t as a decimal string for an exact decimal input. The float 0.7 differs from 7/10 by −4.4 × 10⁻¹⁷ (`results/dev_measurements.csv`), which changes H at the 17th digit. Orders n, m, k, l and parent parameters are taken as binary doubles in both backends (D44). Record orders and k are integers, so they are exact; a decimal order such as 0.2 is the double nearest 0.2.
- **t outside the support.** As in the float backend, s = 0 for t at or below the lower end and ValueError at or beyond the upper end. A sequence of t gives a flat list (panel review A′-S4).

## 8. Parents: numerically stable forms

- **Cumulative hazard and its inverse.** Λ(x) and Λ⁻¹(y) use `log1p` and `expm1`, for example −a log1p(−x/b) and −b expm1(−y/a) for the finite range.
- **ln F from ln F̄.** ln F = log1p(−F̄) when F̄ < 1/2, and log(−expm1(ln F̄)) otherwise. The second form alone rounds ln F to 0 in the far right tail. That made the lower-record direct integrals NaN, which `tests/test_measures.py::test_lower_record_duality` caught.
- **Parent draws.** Λ⁻¹(E) with E ~ Exp(1). Record draws are Λ⁻¹(G/k) with G ~ Gamma(n, 1). Lower records use (−ln F)⁻¹(G/k).
- **Hazard and reverse hazard** (D40). Closed forms for the built-in families: rate and rate/expm1(rate·x) for the exponential; (c/scale)(x/scale)^{c−1} for the Weibull; a/(b − x) for the finite range; c x^{c−1}/(−b^c expm1(c ln(x/b))) and c/x for the power function. The reverse hazard of the first three is the hazard divided by expm1(Λ). Other parents use exp(ln f − ln F̄) and exp(ln f − ln F), and give nan where the parent's own ln F̄ has underflowed. The former pdf/sf became nan once F̄ underflowed (s/k above about 745), and was 0 at the lower end of the support, where the right limit is now returned. At that end dH/dt and the record hazards are products of right limits; where the product is 0 · ∞ (for example Weibull with c < 1) they are nan (D47).

- **Log hazard ratios of the gamma laws** (D51). ln(h_n/h_m) and ln(ρ_n/ρ_m), the right sides of the corrected bounds and the logarithms of the t-scale `hazard_ratio` and `reverse_hazard_ratio`, are formed as ln E[e^Y] by the centred quadrature where the plain or scaled form would cancel by more than 10³, and the reverse ratio by its series at s ≤ 1. The former forms lost up to 3.1 × 10⁻¹⁰ (at (60, 59, 10⁻³⁰⁰), reverse hazards); now the worst errors over 21 pairs are 3.3 × 10⁻¹³ and 4.9 × 10⁻¹⁴ (`results/dev_measurements.csv`).

## 9. How the accuracy is guarded

| Guard | Test |
|---|---|
| float against mp on the full grid, for D, D′, D̄ and D̄′ | `tests/test_divergence.py::test_float_backend_calibration` (slow) |
| fast subset of the same | `test_float_backend_calibration_fast` |
| k-versus-l and the hazards | `test_k_vs_l_and_hazards_calibration` (slow) |
| near-diagonal and large orders | `test_near_diagonal`, `test_large_orders` |
| seams: closed form or near-diagonal rule against Gauss–Laguerre at s = 1; Gauss–Laguerre against the series at s_asym, for D and D′ | `test_regime_seams` |
| exact c₂, c₃; series against mp above s_asym | `test_asymptotic_coefficients_exact`, `test_asymptotic_series_against_mp` |
| D′ against finite differences | `test_derivative_against_finite_difference` |
| monotonicity on a dense grid, with D′ < 0 everywhere | `test_monotone_decreasing_dense_grid` |
| the suite's own float check | C24 |
| unconditional value near the diagonal and at large orders | `test_total_kl_near_diagonal_and_large_orders` |
| past measure near the diagonal, and for large orders near the bulk | `test_past_near_diagonal`, `test_past_large_orders_near_bulk`, `test_past_very_large_orders` |
| D′ in the bulk of large near-diagonal orders, and just below s_asym | `test_D_prime_bulk_large_near_diagonal`, `test_D_prime_bulk_very_large_orders`, `test_D_prime_mid_range_below_s_asym` |
| k-versus-l measure near l/k = 1, orders below 1 at small s, and the closed-form path for moderate l/k | `test_D_kvl_near_one`, `test_D_kvl_fractional_orders_tiny_s`, `test_D_kvl_moderate_ratio_stays_on_closed_form` |
| past measure at extreme order ratios (above `LARGE_D`) | `test_D_past_extreme_order_ratio_no_overflow` |
| inversion for adjacent and nearby orders 18–30 | `tests/test_bounds_inversion_estimation.py::test_invert_D_adjacent_and_nearby_orders_grid` |
| log hazard ratios of the bounds without cancellation | `test_log_hazard_ratios_without_cancellation` |
| mp digits near the diagonal | `test_mp_precision_near_diagonal`, `test_mp_digits_very_near_diagonal` |
| hazards in the far tail and at the lower end; bounds and hazard ratio at large s | `tests/test_parents_records.py::test_hazards_far_tail_and_lower_end`, `test_hazards_against_mp`; `test_bounds_far_tail`; `tests/test_measures.py::test_hazard_ratio_far_tail` |
| every file in `results/calibration/` | regenerated by `scripts/calibrate.py` |
