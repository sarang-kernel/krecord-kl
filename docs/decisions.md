# Decision log

The user delegated every decision of this task to the implementer: "you are free to decide how and what to use". Each entry records the decision, the alternatives, the reason and the evidence. "Measured" means that the number was produced by code in this repository; the file that holds it is named. Entries D1–D9 concern the referee review, and D10 onwards concern the codebase.

## Review

**D1. Verify every claim by direct integration in x, at 30 digits.**
- **Alternatives:** symbolic checks only; double precision.
- **Reason:** several claims are decided by small differences, as in Bound 3 near s = e^{ψ(n)} and the readings of (4.2)/(4.4). An independent computation that follows the paper's definitions literally cannot inherit an error from the reduction it is checking.
- **Evidence:** C2 agrees to better than 10⁻³⁰.

**D2. Compute J_n(s) as ∂Γ(a, s)/∂a.**
- **Alternative:** a plain quadrature of ∫ₛ^∞ u^{n−1}e^{−u} ln u du.
- **Reason:** the quadrature on [s, s + 1, s + 10, ∞) lost accuracy for s > 50. The first review draft quoted s²D(100) values that were wrong for this reason, and two panel reviewers flagged them in round 1. The derivative form agrees with the integer recurrence (C19) to better than 10⁻²⁰.

**D3. Report Property 3 as false with a distinct-index counterexample, (3, 2, 1), in addition to the degenerate (2, 1, 1).**
- **Reason:** a reader might discount (2, 1, 1) because n₂ = n₃. (3, 2, 1) leaves no such escape (C21).

**D4. State Theorem 2.2's proof as circular, not merely incomplete.**
- **Reason:** panel reviewer A asked for this in round 1. The proof assumes c(t) is common to the two candidates, which is equivalent to the injectivity of D. That is the statement to be proved.

**D5. Keep the attribution of ψ(m + 1) − ln m to Ahmadi and Mohtashami Borzadaran (2013), with the direction stated: K(f_{m+1,k} ‖ f_{m,k}).**
- **Alternative:** drop the attribution, as reviewer A asked in round 2.
- **Reason:** a search excerpt of the 2013 paper shows the expression for that direction. The direction is now written out, so a reader can check it.

**D6. Use printed numbers rather than LaTeX labels throughout.**
- **Reason:** the labels (`eq:2.13` and so on) do not match the printed numbers. A reader of the PDF sees only the printed numbers.

**D7. Neutral labels in all records.**
- **Reason:** the user's standing rule. Reviewers are named A/B/C, design reviewers Z/C/R, and code reviewers by round number.

**D8. Cap the review panel at two rounds.**
- **Reason:** the user's instruction to limit the cost of the review.

**D9. Skip the interactive gates of the review workflow.**
- **Reason:** the user prefers decisions batched at the start and not asked again. Every gate decision is recorded here instead.

## Codebase

**D10. Python package with a src layout, named `krecord_kl`, MIT licence.**
- **Alternatives:** R; Julia; a notebook.
- **Reason:** the review's verification and the available special-function tools (mpmath, scipy) are Python.
- **Licence:** MIT is permissive and common for academic code. The user can change it (design reviewer Z, F17).

**D11. Gamma-scale core.** Every measure is a function of s, and parents only supply s(t).
- **Alternative:** integrate in x for every parent.
- **Reason:** Proposition A makes the gamma scale the natural coordinate. One accurate implementation then serves all parents, and the parent-independence is visible in the API.
- **Status of the alternative:** kept as the independent check (`_direct.py`).

**D12. Two backends behind one signature.**
- **Reason:** the mp backend is the reference, and it reproduces the review's 30-digit values. The float backend is needed for grids, inversion and simulation.
- **Evidence (measured):** mp takes 3–32 ms per value at 30 digits; float takes 21–24 µs per value for D (46 µs near the diagonal), vectorised over 10⁴ values (`docs/numerics.md` §1). An earlier run under machine load gave 31–50 µs and 2–37 ms.

**D13. Float regimes for D.**
- **Regimes:** closed form for s ≤ 1; centred Gauss–Laguerre with N = 80 for 1 < s < s_asym(n, m); the asymptotic series beyond.
- **Alternatives:** the closed form everywhere (rejected); the uncentred stable form (C20); adaptive quadrature.
- **Evidence (measured):**
  - The closed form with the exact scaled recurrence has relative error 1.5 × 10⁻¹² at s = 100, 8.4 × 10⁻¹⁰ at 10³, 2.0 × 10⁻⁷ at 10⁴ and 1.7 × 10⁻³ at 10⁶ (C24).
  - At s = 0.25 Gauss–Laguerre has error 2.9 × 10⁻⁷, against 6.1 × 10⁻¹⁵ for the closed form. At s = 1 they are 1.6 × 10⁻¹³ and 1.3 × 10⁻¹². Hence the switch point S_SMALL = 1.
  - N = 160 is worse than N = 80, because numpy's Laguerre weights underflow.

**D14. Evaluate e^Y − 1 − Y by a Taylor series for |Y| < 0.1 (`special.phi2`).**
- **Reason:** design reviewer Z (F4) showed that `expm1(Y) − Y` loses digits as s grows. The series removes the loss.

**D15. Keep the asymptotic series, but compute its coefficients at run time.**
- **Alternatives:** a sympy-generated coefficient file (the design, version 1); dropping the series (reviewer Z, F4).
- **Reasons:**
  - Symbolic expansion in free n and d to order 12 did not finish in 20 minutes.
  - Exact per-pair power-series arithmetic at 60 digits takes under 0.5 s per pair and is cached.
  - The series is still needed for D′. The centred derivative h_n[D − (eˣ − 1 − x)] cancels by a factor of order s: it is good only to 1.2 × 10⁻¹¹ at s = 100, and it degrades further at larger s.

**D16. D′ by regime.**
- **Regimes:**
  - the closed-form derivative inside the bulk, s ≤ max(n, m) + 1, where x = ln(h_m/h_n) can be large and eˣ overflows;
  - the centred derivative between the bulk and s_asym;
  - the differentiated series beyond s_asym;
  - near the diagonal, the centred derivative throughout, because the closed form cancels as ε/|d| there.
- **Evidence (measured):** worst error 1.2 × 10⁻¹¹ (C24).

**D17. Near-diagonal pairs (|n − m| < 0.25) at small s use a centred Gauss–Legendre rule (N = 256) on X = ln U.**
- **Alternative:** adaptive quadrature of the centred form. It was accurate but far too slow. A timing run of 10⁴ values, about 3300 of them in this regime, did not finish within 600 s and was stopped. The Gauss–Legendre rule measured about 140 µs per value.
- **Reason:** the closed form loses accuracy as ε/d², giving 1.8 × 10⁻⁸ at d = 10⁻⁴. The density of X is entire and decays doubly exponentially, so Gauss–Legendre converges exponentially.
- **Evidence (measured):** ≤ 4.7 × 10⁻¹⁵ on six near-diagonal pairs at s ≤ 1 (`results/calibration/near_diagonal_and_large_orders.csv`).

**D18. D̄′: an exact covariance form for s ≤ max(n, m, 1), and the reverse-hazard form beyond.**
- **Reason:** the reverse-hazard form has cancelling O(1/s) terms at small s; its error was 1.4 × 10⁻⁴ at s = 10⁻⁶ for (20, 10). The covariance form has cancelling O(1/s) terms at large s, where the true value is exponentially small.
- **Evidence (measured):** 3.3 × 10⁻¹³ on the calibration grid (4.0 × 10⁻¹³ in the first measurement).

**D19. Orders above 60: adaptive quadrature of the centred form.**
- **Implementation:** the integrand is evaluated in log space, and the range is split around the modes of both weights.
- **Evidence:** the first version returned NaN for (1, 100), because (1 + v/s)^{99} overflowed and the m-weighted mass lay beyond the split point. After the fix: D ≤ 7.2 × 10⁻¹² and D′ ≤ 1.8 × 10⁻¹² for orders up to 200. After the code review fixes (N1, S2, S5): D ≤ 1.7 × 10⁻¹⁴ on the large-order calibration pairs and ≤ 6.4 × 10⁻¹⁴ for orders up to 1000.

**D20. The mp functions never work below the caller's precision.**
- **Reason:** with a fixed working precision, `mpmath.diff` rounded its perturbed s back, and the numerical derivatives in `paper.theorem_2_2_proof_checks` came out as 0 or about 10⁴². With `max(dps, mp.dps) + extra` they reproduce the review's values (4.048357061, 10.34155612, 87.92670488).

**D20a. mp results are rounded to max(dps, current precision) on return, not to the current precision.**
- **Reason:** the earlier rule silently truncated results to 15 digits in scripts that had not raised mpmath's global precision. The quick-start example found it; a regression test now guards it.

**D21. ln F = log1p(−F̄) when F̄ < 1/2.**
- **Reason:** log(−expm1(ln F̄)) rounds to 0 in the far right tail, which made the lower-record direct integrals NaN (found by `test_lower_record_duality`).

**D22. Parents: only the paper's five families as mp-capable classes, plus `FromScipy`.**
- **Alternatives:** Lomax and `Custom` (cut, after reviewer Z, F5).
- **Reason:** verification at 30 digits needs mp implementations, which scipy cannot supply. Property 2 is tested with Weibull(1/2), the law of X² for X ~ Exp(1).
- **Kept:** `density_shape` stays on the parent, because it is a property of f.

**D23. Measures are for upper records only. `KRecord` supports lower records for density, survival and sampling.**
- **Reason:** the paper's measures are for upper records, while (1.5) is checked by C1. Proposition A′ is stated and tested, but it is not part of the API (reviewer Z, F6).

**D24. The verification suite is a textual port of the review script.**
- **Implementation:** the check bodies are unchanged; the helper names resolve to the library through a compatibility layer.
- **Alternative:** reimplementing the checks.
- **Reason:** a port keeps the row texts identical, so the 241-row table compares row by row (reviewer Z, F9). The only edits are seeded numpy draws for the first C1 simulation, sizes in quick mode, the C7 parent (the identical law Weibull(1/2)) and the removal of file writes (`docs/verification.md` §3).
- **Evidence (measured):** 0 mismatches over the deterministic rows; statuses identical.

**D25. Status vocabulary unchanged from the review. "FAIL" means that the paper's claim is refuted.**
- **Alternative:** renaming the statuses.
- **Reason:** keeping them makes rows comparable with the review. The vocabulary is documented, and the 33 expected FAIL rows are enumerated by reading the fixture.

**D26. Estimator interval: Clopper–Pearson mapped through the monotone D.**
- **Alternatives:** the delta method; the bootstrap (design version 1).
- **Reason:** reviewer Z (F2) noted that Ĥ is a monotone function of a binomial proportion, so an exact interval needs no derivative. The delta method degenerates where D′ ≈ 0, so it is reported only as an auxiliary value, with a warning.
- **Evidence (measured):** coverage 0.9575 in a 400-replicate pilot. The test uses 2000 replicates.

**D27. Inversion conditioning by κ = h/(k|D′(s)|), with threshold 10⁶.**
- **Alternative:** an absolute threshold on |D′|, which fires deep in the tail for no reason (reviewers Z, F16, and R, F13).
- **Bracket:** seeded with s₀ = |d|/√(2h) and widened geometrically.

**D28. Corollary D is added to the corrected bounds.**
- **Reason:** it follows directly from Proposition B. For n > m it gives an informative upper bound, where the corrected Bound 1 is vacuous, and for n < m it is sharper than Bound 1.

**D29. No GPU.**
- **Reason:** the gamma representation samples millions of records per second on a CPU, and every quantity is a one-dimensional special-function evaluation.

**D30. Deliver the repository as an archive and a git bundle, together with the key files.**
- **Reason:** the user's existing project folders belong to unrelated projects, so the repository is not written into them.

**D31. Include the paper's LaTeX source in `reference/`.**
- **Reason:** design reviewer R (F2) noted that `paper.py` must transcribe exactly and cite lines, which needs the source in the repository.
- **Caution:** if the repository is published, the source should be removed unless the authors agree.

## Code review fixes

**D32. Orders above 60 use adaptive quadrature for the conditional log-mean E[ln U | U > s] at s > 2 (code review round 2, S5).**
- **Reason:** the fixed 80-node Gauss–Laguerre rule has its largest node at 296.97. The weight (1 + v/s)^{a−1}e^{−v} peaks at v = a − 1 − s with width about √a, so for a above about 220 the mass lies beyond the rule. The threshold 60 matches `GL_MAX_ORDER` in `divergence`, which is where the centred rule was calibrated.
- **Alternatives considered:**
  - Fall back to the closed form only when the centred value is non-finite. Rejected: that leaves the D′ bulk path wrong.
  - A larger Gauss–Laguerre rule. Rejected: any fixed rule fails for some order.
- **Cost:** about two adaptive quadratures per evaluation, only for orders above 60, which were already on the adaptive path.

**D33. The large-order fallback (D > 50) builds the closed form on the adaptive μ that `_quad_moments` returns.**
- **Reason:** the value is identical to a second call of `cond_log_mean_upper` and saves two quadratures. If μ is non-finite, the plain closed form is used.
