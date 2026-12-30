# krecord-kl: a library for the residual Kullback–Leibler measure of k-record values

- **Author:** project maintainer. The architecture was decided by the implementer under the user's delegation of 27 Nov 2026.
- **Status:** Approved after design review. Version 2 incorporates the review of version 1; see `design_review_resolution.md`.
- **Date:** 2026-11-27. Measured figures refreshed on 2026-11-28 to the final run after the code reviews (`docs/reviews.md`); `docs/numerics.md` is the authoritative record.

---

## Overview

krecord-kl is a Python library for every quantity defined in the original draft of "Kullback Leibler Measure Between Two Residual Lifetime Distributions of k-Record Values". It computes the corrected forms of those quantities. It also reproduces the paper's printed formulas, so that their errors can be shown, and it contains the verification suite of the referee review.

The library rests on Proposition A of the review: with s = −k ln F̄(t), every measure in the paper is a fixed function of s that does not depend on the parent F.
- The residual measure is H(t) = D_{n,m}(s).
- The past measure is H̄(t) = D̄_{n,m}(s).
- The k-versus-l measure is D_kvl(n, k, l; s).
- The unconditional divergence is H_tot = D_{n,m}(0).

There are therefore two layers. The first is a gamma-scale core that evaluates these functions of s accurately. The second maps a parent and a time t to s.

## The Problem

The review found the paper's closed forms mostly correct but scattered, and several of its results false. A reader who wants numbers has to assemble formulas from the paper and the referee report, choose normalisations, and write special-function code.

That code fails in ways that are easy to miss:
- The review's first verification script lost accuracy for s above about 50.
- Straight double-precision code leaves about six to seven correct digits at s = 10⁴, and underflows beyond s ≈ 745.
- The derivative D′, which the inversion and the estimator need, cancels even in otherwise stable forms.

The user will be questioned on the paper. They need a reference implementation that does four things:
1. computes every quantity of the paper and of the corrected theory;
2. shows, by executable checks, which printed statements are wrong and by how much;
3. reproduces the referee report's numbers from one command;
4. is documented well enough to explain every method and decision.

## Goals

1. Compute the following for a continuous parent F, real n, m > 0, k, l > 0 and t in the interior of the support:
   - H(t), H̄(t), H_tot and the k-versus-l measure;
   - the hazard and reverse-hazard ratios;
   - the corrected bounds;
   - H′(t).
2. Provide two numerical backends:
   - an arbitrary-precision reference (mpmath);
   - a vectorised double-precision backend (numpy/scipy) with relative error ≤ 10⁻¹⁰ on the calibrated domain, for each of D, D′, D̄, D̄′, D_kvl and the gamma hazards.
3. Upper and lower k-records:
   - density, survival function, hazard and reverse hazard;
   - exact sampling by the gamma representation.
4. Inversion (Corollary C): recover F̄(t) from H(t), with a condition number.
5. Faithful transcriptions of the paper's printed formulas, each quoting its source line, so that tests can show how each fails.
6. A verification suite. It ports checks C1–C23 of the review and adds C24 (double-precision accuracy). It writes a results table and a log from one command.
7. Documentation:
   - corrected theory with complete proofs;
   - corrections with replacement text;
   - numerics with measured accuracy;
   - a check catalogue;
   - methodology and a decision log;
   - an API reference;
   - reproducibility.
8. An extension beyond the paper: a plug-in estimator of H(t) from a sample of the parent, with an exact interval.

## Non-Goals

- No GPU code. Every quantity is a one-dimensional special-function evaluation or a cheap Monte Carlo.
- No discrete parents.
- No general-purpose KL or record-statistics library.
- No re-typesetting of the paper; corrections are given as replacement text.
- No network access at run time.
- No runtime dependencies beyond numpy, scipy and mpmath; matplotlib is optional.

## Critical User Journeys

**CUJ 1: compute the measure for a named parent.**
- Call: `residual_kl(Exponential(1.5), n=3, m=1, k=2, t=0.7)`.
- Result: 0.214630405436… (the review's test value).
- With `backend="mp", dps=55`, the same call returns the value correct to at least 50 digits.

**CUJ 2: reproduce the referee report.**
- Command: `python -m krecord_kl verify --out results/`.
- Output: `results/verification_results.csv` and `results/verification_log.txt`.
- Every deterministic row agrees with the review table to its printed digits, and every status agrees.

**CUJ 3: show that a printed result is false.**
- Call: `paper.bound3_claim(power2x(), n=3, m=1, k=2, t=0.3)`.
- Result: a `Claim` carrying the claimed inequality, the true value and `holds=False`.
- The documentation names the threshold s ≥ e^{ψ(n)}.

**CUJ 4: recover a parent from the measure.**
- Call: `recover_survival(h_values, n, m, k)`.
- Result: F̄(t_i) with relative condition numbers.
- Behaviour: it warns with `ConditioningWarning` where κ = h/(k|D′(s)|) > 10⁶. This happens near s = 0 when min(n, m) ≥ 2.

**CUJ 5: estimate the measure from data.**
- Call: `estimate_residual_kl(sample, n, m, k, t)`.
- Result: Ĥ(t), the exact Clopper–Pearson interval for F̄(t) mapped through p ↦ D(−k ln p), which is increasing in p, and an auxiliary delta-method SE.

## Technical Plan (Architecture)

```text
                   CLI (python -m krecord_kl)          verification.py (checks C1-C24)
                              |                                 |
   +-----------+-----------+--+--------+-------------+          +-- _direct.py (integration in x,
   |           |           |           |             |          |     record-definition simulation)
measures.py  records.py  bounds.py   paper.py   estimation.py   |
(t-scale API) (densities, (corrected (printed    (plug-in,      |
               sampling)   bounds)    formulas)   exact CI)     |
   |           |           |           |             |          |
   +-----+-----+-----------+-----------+-------------+----------+
         |                                    characterization.py (inversion;
     parents.py  (t -> s = -k ln Fbar(t);          needs only D and D')
                  lower records: -k ln F(t))              |
         |                                                |
   divergence.py (gamma-scale functions of s) <-----------+
   D, D', Dbar, Dbar', D_kvl, total_kl, hazards, asymptotic series
         |
   special.py (log incomplete gammas, scaled forms, conditional log-means,
               quadrature rules, e^y - 1 - y)
```

### Key design choices

1. **Gamma-scale core.** Every measure is computed as a function of s, and parents only supply s(t). Direct integration in x lives in the private module `_direct.py`, which is used by the verification suite and the tests.

2. **Two backends behind one signature.** Each core function takes `backend="float"` (the default) or `backend="mp"` with `dps`.
   - **mp backend.**
     - J_n(s) = ∂Γ(a, s)/∂a and L_n(s) = ∂γ(a, s)/∂a are computed by `mpmath.diff`.
     - The working precision is raised internally by about 2 log₁₀ s + 10 digits, to absorb the cancellation at large s.
   - **Float backend.** Regimes were fixed by measurement against the mp backend (`docs/numerics.md`). In the table, s_asym(n, m) is the point where the last two kept terms of the 12-term series fall below 10⁻¹⁵ of the leading term. The table records the regimes as revised after the reviews (decisions D34–D52); `docs/numerics.md` §3–6 is the authoritative description, and the error column comes from `results/calibration/`.

| Function | Regime | Method | Measured worst rel. error |
|---|---|---|---|
| D | s = 0, s = ∞ | exact H_tot, limit 0 | exact |
| D | 0 < s ≤ 1 | closed form; L_n by convergent series; near the diagonal (\|d\| < 0.25) or where the closed form would cancel by more than `CANCEL_MAX` (D46), centred Gauss–Legendre (N = 256) on X = ln U | 1.25 × 10⁻¹²; near-diagonal 4.7 × 10⁻¹⁵ |
| D | 1 < s < s_asym | centred form log1p(E_w[e^Y − 1 − Y]), Gauss–Laguerre N = 80, e^Y − 1 − Y by Taylor series for \|Y\| < 0.1; adaptive quadrature if max(n, m) > 60 (also at s ≤ 1, with geometric break points for orders ≤ 2, D52) | 7 × 10⁻¹⁴ |
| D | s ≥ s_asym (102 to 444 on the calibration grid) | asymptotic series, coefficients exact per (n, m) | 3.7 × 10⁻¹⁶ |
| D′ | below the series switch | the closed-form derivative h_n − h_m + d h_n(μ − ln s) or the centred derivative h_n[D − (eˣ − 1 − x)], x = d μ′ − D, chosen by the estimated rounding error (D36) | 1.2 × 10⁻¹¹ (all regimes) |
| D′ | from about 0.5 s_asym (D37) | differentiated series | 4 × 10⁻¹⁶ |
| D̄ | s > 0 | ln γ(m, s) − ln γ(n, s) + d E[ln U \| U < s], series / complement / scaled quadrature; centred form log1p(A + B) − B near the diagonal and where the closed form would cancel by more than `CANCEL_MAX`, except where D̄ > `LARGE_D` (D34, D50) | 1.2 × 10⁻¹³ |
| D̄′ | s ≤ max(n, m, 1) | covariance form −(E_m W − E_n W) − d E_n W (E_{n+1} ln W − E_n ln W); centred covariance form where D̄ uses its centred form (D35) | 3.3 × 10⁻¹³ (both regimes) |
| D̄′ | beyond | reverse-hazard form; centred reverse-hazard form where D̄ uses its centred form (D35) | — |
| D_kvl | s ≤ max(1, n + 1) | closed form with log-gammas; centred form where it would cancel by more than `CANCEL_MAX` (D38, D48) | 6.0 × 10⁻¹³ (2.1 × 10⁻¹¹ near l/k = 1 before the centred form) |
| D_kvl | beyond | scaled form, Z_n − 1 = (n − 1)/x · Z_{n−1} without cancellation; the same centred-form switch | — |

3. **Parent protocol.** A parent supplies the following:
   - `log_sf`, `log_cdf`, `cumhaz` (= −ln F̄) and its inverse `cumhaz_inv`;
   - `neglogcdf_inv`, the inverse of −ln F, for lower records;
   - `pdf`, `support` and `density_shape`;
   - `mp_log_sf`, `mp_log_cdf` and `mp_pdf` for the mp backend.

   The built-ins are the paper's five families:

| Parent | F̄(x) | Λ(x) | Λ⁻¹(y) | density_shape |
|---|---|---|---|---|
| `Exponential(rate)` | e^{−rate·x} | rate·x | y/rate | decreasing |
| `Weibull(c, scale=1)` | exp(−(x/scale)^c) | (x/scale)^c | scale·y^{1/c} | decreasing if c ≤ 1, else neither |
| `FiniteRange(a, b)`, 0 ≤ x < b | (1 − x/b)^a | −a ln(1 − x/b) | b(1 − e^{−y/a}) | decreasing if a > 1, constant if a = 1, increasing if a < 1 |
| `Uniform(b)` | FiniteRange(1, b) | | | constant |
| `PowerFunction(c, b=1)`, 0 ≤ x < b; `power2x()` = PowerFunction(2, 1) | 1 − (x/b)^c | −ln(1 − (x/b)^c) | b(1 − e^{−y})^{1/c} | increasing if c > 1, constant if c = 1, decreasing if c < 1 |

   - `FromScipy(frozen)` adapts any scipy continuous law, in double precision only; `backend="mp"` raises `ValueError` for it.
   - Other laws are added by subclassing `Parent`.
   - Parent draws are Λ⁻¹(E) with E ~ Exp(1).

4. **Records.** `KRecord(parent, n, k, kind="upper"|"lower")` provides `pdf`, `logpdf`, `sf`, `cdf`, `hazard`, `reverse_hazard`, `to_gamma_scale` and `sample(size, rng)`.
   - Sampling uses the gamma representation: upper records are Λ⁻¹(G/k) and lower records are F⁻¹(e^{−G/k}), with G ~ Gamma(n).
   - The simulation of the record definition, used to validate (1.4) and (1.5), lives in `_direct.py`.

5. **Measures are for upper records**, as in the paper. Proposition A′ (lower records) is stated and proved in `docs/theory.md` and checked by one test.

6. **paper.py.** Each printed formula is transcribed from `reference/paper_source.tex`, quoting its source line, and returns `Claim(statement, claimed, true, holds, note)`. Property 3 is included here as `property3_claim`, since inside the k-record family its hypotheses reduce to an index order.

7. **Verification suite as a port.**
   - `verification.py` ports the check bodies of the review script; the original is kept byte-identical in `scripts/`.
   - Direct integration uses mpmath at 30 digits; the gamma-scale side uses the library's mp backend at 30 digits.
   - C24 measures the float backend.
   - The status vocabulary is defined in `docs/verification.md`. "FAIL" there means that the paper's claim is refuted.

8. **Estimation (extension).**
   - Point estimate: Ĥ = D(−k ln F̂̄(t)), with F̂̄ = #{x_i > t}/N.
   - Interval: the Clopper–Pearson interval [p_lo, p_hi] for F̄(t) mapped through p ↦ D(−k ln p). D is decreasing in s and s = −k ln p is decreasing in p, so the map is increasing: [p_lo, p_hi] maps to [Ĥ_lo, Ĥ_hi]. (Version 2 of this document stated the reverse; corrected after the panel review, C′-F7. The code was always right.)
   - An auxiliary delta-method SE is also reported.

### Measured performance (this host, single process)

- Float D: 12–16 µs per value (30 µs near the diagonal). Float D′: 28–33 µs per value (57 µs near the diagonal). Both are vectorised over 10⁴ values of s (`results/calibration/timing_float.csv`, latest run; timings vary about twofold with machine load).
- mp D at dps = 30: 0.9–15 ms per value.
- An earlier run under machine load gave 31–50 µs, 58–142 µs and 2–37 ms.
- The run time of the verification suite is recorded in `docs/reproducibility.md`.

## Risks and Mitigations

| Risk | Mitigation |
|---|---|
| Cancellation in D at large s (D ≈ d²/(2s²) as a difference of O(ln s) terms) | Centred form with stable e^Y − 1 − Y; asymptotic series beyond s_asym |
| Cancellation in D′ (difference of two O(s⁻²) terms) | Regime split; differentiated series at large s |
| Underflow of Γ(a, s) beyond s ≈ 745 | Log and scaled forms (`log_upper_gamma`, `log_scaled_upper_gamma`) throughout |
| Near-diagonal pairs (closed form loses ε/d²) | Centred Gauss–Legendre on X = ln U for s ≤ 1; centred derivative near the diagonal |
| Integrable singularity of L_n at 0 for n < 1 | Convergent series instead of quadrature |
| Untrusted high-order asymptotic coefficients | Exact c₂, c₃ tests; series against mp above s_asym for corner pairs; seam tests |
| Regime seams producing jumps | Seam tests on bands around s₁ and s_asym, for D and D′ |
| Ill-conditioned inversion near s = 0 when min(n, m) ≥ 2 | Relative condition number κ with a `ConditioningWarning` |
| Estimator SE degenerate where D′ ≈ 0 | Exact interval through monotone D; warning on the auxiliary SE |
| Subnormal results (e.g. D′ ≈ 10⁻³¹⁷ for (61, 60) at s = 10⁻⁴) lose relative precision | Documented; absolute error is below 10⁻³⁰⁰ |
| Orders above 60 | Adaptive quadrature, including the conditional log-mean (code review S5); tested to n = 1000, and to 2000 in `results/calibration/extended_cases.csv`; slower |
| Parents from scipy are only double precision | `backend="mp"` raises for them |

## Alternatives Considered

**A. Integrate in x for every parent.**
- Pros: follows the definitions literally.
- Cons: slower, endpoint singularities, accuracy dependent on the parent, and it hides the parent-independence.
- Outcome: rejected; kept only as an independent check.

**B. A single mpmath backend.**
- Pros: one code path.
- Cons: 0.9–15 ms per value and no vectorisation, which is too slow for grids, inversion and simulation.
- Outcome: kept as the reference backend.

**C. A double-precision closed form only.**
- Cons, measured in check C24: with the exact scaled recurrence it has relative error 1.5 × 10⁻¹² at s = 100, 8.4 × 10⁻¹⁰ at 10³, 2.0 × 10⁻⁷ at 10⁴ and 1.7 × 10⁻³ at 10⁶. Without scaling it underflows past s ≈ 745.
- Outcome: rejected.

**D. R or Julia.**
- Cons: the verification, the special-function tools and the user's environment are Python.
- Outcome: rejected.

**E. GPU Monte Carlo.**
- Cons: the exact gamma representation samples millions of records per second on a CPU, and the checks need about 10⁶.
- Outcome: rejected as unnecessary.

**F. A generated coefficient file (sympy).**
- Cons: symbolic expansion in free n and d to order 12 did not finish in 20 minutes.
- Outcome: replaced by exact per-pair power-series arithmetic (under 0.5 s per pair, cached).

## Phases

| Phase | Content | Pass gate |
|---|---|---|
| P1 | `special.py`, `divergence.py`; calibration and seam tests | float/mp agreement ≤ 10⁻¹⁰ on the grid |
| P2 | `parents.py`, `records.py`, `measures.py`, `_direct.py`; tests | Proposition A for all parents; Appendix A values |
| P3 | `paper.py`, `bounds.py`, `characterization.py`, `estimation.py`; tests | every printed claim reproduces its review verdict |
| P4 | `verification.py`, `cli.py`, `plotting.py`; regression tests | suite agrees with the 241-row table under the stated rules |
| P5 | documentation, examples, packaging; code reviews; drift check | documentation matches code; fresh install runs `values` and `verify --quick` |

## Verification Plan

- **Build:** `pip install -e .`, then `python -m krecord_kl values`.
- **Tests:** `pytest -q` (fast), then `pytest -q -m slow`.
- **Suite:** `python -m krecord_kl verify --out results/`.
  - Deterministic rows must match the review values to their printed digits.
  - Simulation rows must match on status, with the statistic inside its sampling band.
- **Static:** `python -m compileall`.
- **Reviews:** an iterative code-review loop by one reviewer; then a multi-reviewer round on code and documentation by three reviewers working independently; then a drift check of the documentation against the code.
