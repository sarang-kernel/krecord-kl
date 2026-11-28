# Design review of krecord-kl: findings and resolutions

- **Document reviewed:** `docs/designs/krecord_kl_design.md`, version 1 (27 Nov 2026).
- **Result:** version 2 of the same file, which incorporates every resolution below.

**Reviewers.** Three independent reviewers received version 1 together with the referee report, the review's verification script and its results table. C reported that it did not open the results table itself and read the other three files; Z and R read all four. None saw the others' reports. Neutral labels are used:

| Label | Brief |
|---|---|
| **Z** | Scope and architecture ("zoom out") |
| **C** | Numerical soundness, API and tests ("critic") |
| **R** | Implementation readiness: could a new implementer execute the plan without guessing? |

- **C** ran its own numerical checks.
- **Z** and **R** could not run numerical checks, so their accuracy figures are error-propagation estimates. They label these as provisional.

**Resolutions.** Each finding is listed with the reviewer's id: Z-F1 is finding 1 of reviewer Z. It is marked:
- **accepted**: the design changed;
- **partly accepted**: part changed, and the rest is argued;
- **rebutted**: the design was kept, with the reason.

Every numerical resolution rests on a measurement made while building the numerical core. The measurements are in `results/calibration/` and are summarised in `docs/numerics.md`.

## 1. Numerical core

| Finding | Resolution |
|---|---|
| C-F2, Z-F3, R-F5, C-F3: D′, D̄ and the k-versus-l measure had no regime plan; the Appendix A form of D′ cancels at large s | **Accepted.** Each function now has its own regime split and accuracy target (design v2, choice 2; `docs/numerics.md` §3–§6). Measured worst relative errors against the mp backend on the calibration grid (latest run, after the round-2 panel-review fixes): D 1.25 × 10⁻¹², D′ 1.20 × 10⁻¹¹, D̄ 1.2 × 10⁻¹³, D̄′ 3.3 × 10⁻¹³, k-versus-l 6.0 × 10⁻¹³ (2.5 × 10⁻¹³ before D48), gamma hazards 3.7 × 10⁻¹⁴. D′ uses the closed form inside the bulk, the centred derivative h_n[D − (eˣ − 1 − x)] with x = ln(h_m/h_n) between, and the differentiated asymptotic series beyond s_asym. D̄′ uses an exact covariance form for s ≤ max(n, m, 1). |
| Z-F4: the asymptotic regime looks unnecessary once e^Y − 1 − Y is evaluated stably | **Partly accepted.** e^Y − 1 − Y is now evaluated by a Taylor series for \|Y\| < 0.1 (`special.phi2`). With it, Gauss–Laguerre is accurate for D up to s = 10⁸. The series is kept because D′ = h_n[D − (eˣ − 1 − x)] still cancels by a factor of order s: at s = 100 the centred derivative is good only to 1.2 × 10⁻¹¹, and by the reviewers' own estimate it would be good to about 10⁻⁶ at s = 10⁸. The differentiated series has no cancellation. The sympy-generated coefficient file is dropped: c_j(n, m) is computed exactly for each (n, m) by truncated power-series arithmetic at 60 digits, and cached (`divergence.asymptotic_coeffs`). |
| R-F15: sympy breaks the dependency boundary | **Accepted.** Resolved by the previous item; no sympy anywhere. |
| C-F4: the 12-term coefficients are unvalidated | **Accepted.** Tests check c₂ = d²/2 and c₃ = d²(n − 3) − d³/3 exactly. They also check the series against the mp backend just above s_asym for corner pairs, including (20, 0.5), (0.5, 20), (1, 50) and (50, 1). |
| R-F4: s₁, s₂ and N are starting values with no procedure | **Accepted.** The boundaries are fixed by construction and measurement. s₁ = 1, because the closed form and Gauss–Laguerre cross at about 1.6 × 10⁻¹³ there. N = 80, because N = 160 is worse: numpy's weights underflow. s₂ is computed per (n, m) as the point where the last two kept terms fall below 10⁻¹⁵ of the leading term; it lies between 102 and 444 on the calibration grid, and is 6983 for (200, 150). Measured accuracy: Gauss–Laguerre (N = 80) ≤ 7 × 10⁻¹⁴ on s ∈ [2, s₂]; the closed form ≤ 1.25 × 10⁻¹² on s ≤ 1; the series ≤ 3.7 × 10⁻¹⁶ beyond s₂. |
| C-F5: L_n by quadrature is singular for n < 1 and slow | **Accepted.** L_n(s) uses the convergent series s^n Σ_j (−s)^j/j! [ln s/(n + j) − 1/(n + j)²] for s ≤ 2, as suggested. |
| C-F11: no seam-continuity test | **Accepted.** `tests/test_divergence.py::test_regime_seams` evaluates both neighbouring regimes in bands around s₁ and s₂ for D and D′ and asserts that they agree. |
| Z-F13, R-F19: the stated domain is wider than the tested one, n = m is in the grid, and the behaviour at t ≥ b is unspecified | **Accepted.** Near-diagonal pairs were found to lose accuracy in the closed form as ε/d², and now use a centred Gauss–Legendre rule on X = ln U for s ≤ 1. Measured: ≤ 4.7 × 10⁻¹⁵ at s ≤ 1, down to \|d\| = 10⁻⁴. Orders above 60 use adaptive quadrature, tested to n = 1000 after the code review (S5). The calibration grid excludes n = m (D = 0 exactly there). D(n, m, ∞) returns the limit 0. On the t-scale, F̄(t) = 0 raises `ValueError`. |
| Z-F14: wording of "loses six digits" | **Accepted.** |

## 2. Scope and architecture

| Finding | Resolution |
|---|---|
| Z-F1, R-F1: no phases | **Accepted.** Design v2 has five phases, each with a pass gate (design v2, section "Phases"). |
| Z-F2, C-F8, C-F9, R-F19: the estimator is speculative and fragile (delta-method SE degenerates where D′ → 0; the ½/(N+1) adjustment; an under-powered coverage test) | **Partly accepted.** The extension is kept, because the user asked for the ground to be explored, but redesigned along the lines of Z's suggestion. The point estimate is Ĥ = D(−k ln F̂̄(t)) with the plain empirical survival F̂̄ = #{x_i > t}/N; D is defined on [0, ∞], so no adjustment is needed. The interval maps the exact Clopper–Pearson interval for F̄(t) through p ↦ D(−k ln p), which is increasing in p (D decreases in s, and s decreases in p), so the interval's ends map to the ends of the interval for H in the same order. This gives coverage at least nominal without D′. (Corrected after the panel review, C′-F7; this sentence first said "the decreasing function D".) The delta-method SE is reported as auxiliary, with a `ConditioningWarning` where D′ ≈ 0. The bootstrap is dropped. The coverage test uses 2000 seeded replications, an Exponential(1) parent, N = 200 and F̄(t) = 0.5, and asserts coverage ≥ 0.95 − 3 Monte Carlo SE. |
| Z-F5, R-F6, R-F14, C-F6, R-F17: the parent hierarchy duplicates scipy.stats; parametrisations are unpinned; `Power2x` does not exist; parent draws are unspecified | **Partly accepted.** The built-in mp-capable parents are only the paper's five families, each with F̄, Λ and Λ⁻¹ written out: Exponential(rate), Weibull(c, scale = 1), FiniteRange(a, b), Uniform(b) and PowerFunction(c, b = 1). They are needed because the verification runs at 30 digits, which scipy cannot supply. `power2x()` returns PowerFunction(2, 1). Lomax and `Custom` are cut, and the documentation shows how to subclass `Parent`. Property 2 is tested with Weibull(1/2), which is the law of X² for X ~ Exp(1). `FromScipy` covers every other law in double precision, and raises an error if `backend="mp"` is requested. Parent draws are Λ⁻¹(E) with E ~ Exp(1). **Rebutted in part:** `density_shape` stays on the parent, because it is a property of f (increasing, decreasing or neither). The paper's bound claims use it as data about the parent. |
| Z-F6, R-F7: lower records are scope creep; the protocol cannot support them | **Partly accepted.** The measures are upper-record only, as in the paper; `kind` is removed from them. `KRecord(kind="lower")` stays for density (1.5), survival function and sampling, so that check C1 tests (1.5) as the review did. For this the parent protocol gains `log_cdf` and the inverse of −ln F (named `neglogcdf_inv` in the code), with closed forms for the built-ins. Proposition A′ (for lower records, the residual and past measures exchange under u = −k ln F) is stated and proved in `docs/theory.md` and checked by direct integration in one test; it is not part of the API. |
| Z-F7: test-only knobs in the public API | **Accepted** for direct integration and definition simulation, which move to the private module `krecord_kl._direct`. The regime selection is private (`_D_small`, `_gl_moments`, …). **Rebutted in part:** the gamma-scale functions (`D`, `D_prime`, …) remain public, because by Proposition A they are the primary mathematical objects and the paper's measures are thin wrappers of them. |
| Z-F11: duplicate names | **Accepted.** One name each: `total_kl` (the `kl_total_gamma` alias is removed) and `D_kvl` for the k-versus-l measure. The diagram is corrected. |
| Z-F12: altitude | **Partly accepted.** Helper lists and test inventories move to the code and to `docs/verification.md`. The measured regime constants stay in the design as one table, because they are decisions with evidence. |
| Z-F15, R-F8: unmeasured performance numbers; "8 cores" | **Accepted.** Measured on this host (8 logical CPUs, single process): float D 12–16 µs (30 µs near the diagonal) and D′ 28–33 µs (57 µs near the diagonal) per value, vectorised over 10⁴ values of s; mp D 0.9–15 ms per value at dps = 30 (`results/calibration/timing_*.csv`, latest run, on an idle machine, after the round-2 panel-review fixes). Earlier runs gave 21–26 µs, 44–133 µs and 1.5–33 ms, and under machine load 31–50 µs, 58–142 µs and 2–37 ms. The suite is single-process; its measured run time is reported in `docs/reproducibility.md`. |
| Z-F16, C-F7, R-F13: the inversion has an inconsistent conditioning rule and no s-bracket | **Accepted.** `invert_D` checks that 0 < h ≤ H_tot (h = H_tot gives s = 0, and n = m is an error). It seeds s₀ = \|d\|/√(2h) from the leading asymptotic term, expands the bracket geometrically up to a cap of 10¹² (the cap bounds the widening only; since the panel review, C′-F9, the last bracket tried is the cap itself), and solves with `brentq`. The warning uses the relative condition number κ = \|d ln F̄/d ln h\| = h/(k\|D′(s)\|), with default threshold 10⁶. |
| Z-F17: the licence was decided by the implementer | **Rebutted.** The user delegated all decisions for this task and asked not to be asked again. MIT is used and flagged in the delivery note as a choice the user can change. |
| C-F1: no Risks and Mitigations section | **Accepted.** Added. |
| C-F12, Z-F10, R-F16: attribution clauses and a model-family name in a project document | **Accepted.** The attribution clauses are removed from the alternatives. The review stages are described neutrally, and the drafting footer is removed. |

## 3. Verification and tests

| Finding | Resolution |
|---|---|
| Z-F8, R-F3: the acceptance criterion cannot be met (status vocabulary; simulation rows; C24 cited before it existed) | **Accepted.** The status vocabulary is defined once (`docs/verification.md` §1). In it "FAIL" means "the paper's claim is refuted", which is an expected outcome; it does not mean that the software failed. **Deterministic rows:** compared value by value with the review table at its printed digits. **Simulation rows (C1):** compared on status and on the statistic within its sampling band; they use `numpy.random.Generator` with documented seeds. **The 33 expected-FAIL rows** are enumerated by reading the fixture, not retyped. **C24** is a new check that runs in the suite. |
| C-F10, R-F9: the C24 numbers for Alternative C | **Accepted.** They are now produced by check C24 in the suite. The figures quoted in design v2 come from that run: the closed form with the exact scaled recurrence has relative error 1.5 × 10⁻¹² at s = 100, 8.4 × 10⁻¹⁰ at 10³, 2.0 × 10⁻⁷ at 10⁴ and 1.7 × 10⁻³ at 10⁶. |
| Z-F9: reimplement versus port | **Accepted.** `verification.py` ports the check bodies of the review script; the direct-integration helpers are ported into `_direct.py`. The gamma-scale side of each check calls the library. The original script is kept byte-identical in `scripts/review_verify_kl_krecords.py`. The review CSV is the regression fixture (`tests/data/review_verification_results.csv`). |
| R-F2: `paper.py` has no source document | **Accepted.** The paper's LaTeX source, as supplied by the user, is kept in `reference/paper_source.tex`, with a line-numbered copy. Every transcription in `paper.py` quotes its source line. |
| R-F10: the regression fixture is undeclared | **Accepted.** There are two fixtures: `tests/data/review_verification_results.csv` (the 241 review rows), and `tests/data/appendix_a_values.csv` (the referee report's Appendix A test values and the §5 threshold constants, with tolerances). |
| R-F11: the CLI grammar | **Accepted.** `exp:RATE`, `weibull:C[,SCALE]`, `finite:A,B`, `uniform:B` and `power:C[,B]`. `values` prints the Appendix A test-value table. |
| R-F12: exception types and signatures | **Accepted.** Domain errors raise `ValueError`. `ConditioningWarning` (a `UserWarning`) is defined in `krecord_kl.characterization` and re-exported. The full signatures are in `docs/api.md`. |
| R-F18: dps in CUJ 1 | **Accepted.** CUJ 1 uses dps = 55 to obtain 50 digits. |
| R-F8: the verification precision policy | **Accepted.** Direct integration in x uses mpmath at 30 digits, as in the review. The gamma-scale side uses the library's mp backend at 30 digits. The float backend is assessed separately, by C24 and the calibration tests. |
