# Decision log

The user delegated every decision of this task to the implementer: "you are free to decide how and what to use". Each entry records the decision, the alternatives, the reason and the evidence. "Measured" means that the number was produced by code in this repository; the file that holds it is named (for development figures, `results/dev_measurements.csv`, written by `scripts/dev_measurements.py`). A figure marked "development observation, not rerun" comes from a run whose code was not kept. Entries D1–D9 concern the referee review, and D10 onwards concern the codebase.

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
- **Reason:** a search excerpt of the 2013 paper, seen during the review, showed the expression for that direction. The direction is now written out, so a reader can check it.
- **Later qualification (28 November 2026).** The excerpt was not kept, and a later literature search confirmed only the paper's bibliographic data and abstract (KL between k-record distributions, free of the parent distribution), not the formula. The expression itself follows from H_tot. The documents therefore stated the attribution as unconfirmed and asked for it to be checked against the paper before it was cited for the formula.
- **Resolution (3 December 2026).** The paper's text (the publisher's PDF at koreascience.kr) gives, on p. 7, K(f_{m+1,k} ‖ f_{m,k}) = ψ(m + 1) − log m for two consecutive upper k-records, after the general form (4.8), K(f_{n,k} ‖ f_{m,k}) = log[k^{n−m}Γ(m)/Γ(n)] + (n − m)[ψ(n) − log k], and Remark 2 says that it does not depend on k. The direction matches the one written out here. The attribution is confirmed and is now cited at the formula in both manuscripts. The page was read from a text extraction of the publisher's PDF; the expression agrees with H_tot at n = m + 1, derived independently here.
- **Re-check (6 December 2026).** The publisher's PDF (koreascience.kr, open access) was fetched again and its text extracted: p. 7 reads K(f_{m+1,k} ‖ f_{m,k}) = ψ(m + 1) − log m "for two consecutive upper k-records", (4.8) is on p. 6, and Remark 2 follows on p. 7. This confirms the resolution above.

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
- **Evidence (measured):** mp takes 0.9–15 ms per value at 30 digits; float takes 12–16 µs per value for D (30 µs near the diagonal), vectorised over 10⁴ values (`results/calibration/timing_*.csv`, latest run on an idle machine, `docs/numerics.md` §1). Earlier runs gave 21–26 µs and 1.5–33 ms, and under machine load 31–50 µs and 2–37 ms.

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
- **Alternative:** adaptive quadrature of the centred form. It was accurate but far too slow. A timing run of 10⁴ values, about 3300 of them in this regime, did not finish within 600 s and was stopped; the Gauss–Legendre rule measured about 140 µs per value in that run (development observations, not rerun; the current near-diagonal timing is 41 µs for D, `results/calibration/timing_float.csv`).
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
- **Evidence:** coverage 0.9575 in a 400-replicate pilot (development observation, not rerun). The kept test, `test_estimator_coverage`, uses 2000 replicates (seed 20261127).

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

## Panel review fixes

The ids B′-… and C′-… are those of the panel review (`docs/reviews.md`). The measured figures come from `results/calibration/extended_cases.csv` (written by `scripts/calibrate.py`) and from `results/dev_measurements.csv` (written by `scripts/dev_measurements.py`).

**D34. The past measure has a centred form, used wherever the closed form would cancel (B′-F3, C′-F2).**
- **Form.** With v = ln(s/U) for U ~ Gamma(n, 1) given U < s, γ(m, s)/γ(n, s) = s^{−d} E[e^{dv}], so D̄ = ln E[e^{dv}] − d E[v] = log1p(A + B) − B. Here Y = d(v − E v), A = E[e^Y − 1 − Y] and B = E[Y]; B cancels the quadrature's own centring error. The expectations are adaptive quadratures in v (`special.lower_v_quadrature`), with the weight exp(−n v − s e^{−v}) in log space and the range split around its mode.
- **When.** For |d| < 0.25, and wherever the closed form's cancellation factor (|ln γ(m, s)| + |ln γ(n, s)| + |d μ|)/|D̄| exceeds `CANCEL_MAX` = 10³, about three digits. A fixed threshold on |d| is not enough: at order 1000, d = 1 is effectively near the diagonal (the closed form lost 8.2 × 10⁻⁵ for (1000, 999) at s = 10⁻³⁰⁰).
- **Alternatives considered.** Documenting the limit only (B′'s smallest fix): rejected, because the loss reached 6.3 × 10⁻⁵ at order 3. A centred Gauss–Legendre rule on X = ln U, mirroring the residual measure: rejected, because the weight's left tail decays only like e^{−n v} and a fixed window must be tuned per order.
- **Cost.** About 1 to 8 ms per value, against 43 µs for the closed form at (3, 1). Measured over 1000 values of s in [10⁻⁴, 10⁶]: D̄(5, 4) 1.3 ms, D̄(20, 19) 6.1 ms and D̄′(20, 19) 7.5 ms per value (`results/dev_measurements.csv`, single run).
- **Which inputs pay it.** Near-diagonal pairs, large orders, and also ordinary adjacent integer orders: (n, n − 1) takes the centred form from n = 3 at s = 10⁻⁶, n = 7 at s = 0.5, n = 10 at s = 5 and n = 14 at s = 50 (`results/dev_measurements.csv`). The earlier statement that "only the near-diagonal and large-order cases pay it" was wrong (panel review round 2, A′-R2-S4). The rule is kept, because the closed form at those points cancels by more than 10³; since D50 it is not applied where D̄ exceeds `LARGE_D`.
- **Alternative considered: a higher threshold for the past measure** (proposed by panel reviewers A′ and C′ in round 2). On integer orders n ≤ 40 with m ∈ {n − 2, n − 1, n + 1} and 21 values of s in [10⁻⁶, 10⁴], the closed form's worst error by cancellation factor is (`results/dev_measurements.csv`):

  | Cancellation factor | Points | Worst error |
  |---|---|---|
  | below 10³ | 429 | 4.0 × 10⁻¹³ |
  | 10³ to 10⁴ | 601 | 1.1 × 10⁻¹² |
  | 10⁴ to 10⁵ | 610 | 9.4 × 10⁻¹² |
  | above 10⁵ | 796 | 4.3 × 10⁻¹⁰ |

  A threshold of 10⁴ would therefore be accurate on this grid and would move about a quarter of these points to the fast path. It was not adopted. The error bound that holds in general is about 50 × (factor) × ε (measured for the k-versus-l forms, D48); at 10⁴ that is 10⁻¹⁰, the target itself, while at 10³ it leaves a factor of ten. The cost is documented instead (`docs/numerics.md` §1, "Speed").

**D35. D̄′ near the diagonal uses a centred covariance form inside the bulk and the centred reverse-hazard form beyond it (C′-F2).**
- **Forms.** Inside the bulk (s ≤ max(n, m, 1)): D̄′ = −[E((W − E W)(e^Y − 1 − Y)) + d Cov(W, ln W) E(e^Y − 1 − Y)]/E[e^Y], with W = U/s = e^{−v}. Every term is O(d²) by itself. Beyond the bulk: D̄′ = ρ_n(e^x − 1 − x − D̄) with x = ln(ρ_m/ρ_n) = −ln E[e^{dv}].
- **Reason.** The reverse-hazard form is a difference of two O(1) quantities times ρ_n ≈ n/s at small s. It was wrong by up to 10²⁸⁵ (relative) at s = 10⁻³⁰⁰ in the first attempt. The old covariance form cancels as ε/d².

**D36. D′ chooses between its two forms by their estimated rounding error (C′-F3).**
- **Forms.** h_n[D − (eˣ − 1 − x)] and h_n − h_m + d h_n μ, with x = d μ − D, are the same quantity. Their rounding errors are about ε h_n [D + φ₂(x) + |eˣ − 1|(|d μ| + D)] and ε(h_n + h_m + |d h_n μ|). The smaller one is used at each point.
- **Reason.** The former rule (closed form inside the bulk unless |d| < 0.25) lost about four digits for large near-diagonal orders: 1.1 × 10⁻⁸ for (1000, 999) at s = 990. The rule from first principles replaces two hand-set thresholds.
- **Also.** The closed form now uses the quadrature's μ = E[ln(U/s)] directly, instead of E[ln U] − ln s.

**D37. D′ uses the differentiated asymptotic series from about 0.5 s_asym (C′-F3; resolves code review N2).**
- **Rule.** From the point where the series' last kept terms fall below 10⁻¹² of the leading term (`PRIME_SERIES_TOL`). D keeps the stricter 10⁻¹⁵ threshold.
- **Reason.** Just below s_asym both forms of D′ cancel by a factor of about s: 1.7 × 10⁻¹⁰ for orders 45–60, above the 10⁻¹⁰ target. The series is accurate to about 10⁻¹² there. With tolerance 10⁻¹³ (switch at about 0.63 s_asym) the centred form was still 9 × 10⁻¹¹ just below the switch; 10⁻¹² balances the two errors.

**D38. The k-versus-l measure has a centred form for l/k near 1 (C′-F13; the switch rule was revised in D48).**
- **Form.** Under the k-law U = kΛ(X) ~ Gamma(n, 1) given U > s, and the log density ratio is linear in U. Hence D_kvl = ln E[e^{c(U − E U)}] with c = 1 − l/k, evaluated as log1p(A + B) − B by adaptive quadrature in V = U − s (`special.upper_v_quadrature`). The limit r − 1 − ln r is computed as e^y − 1 − y with y = log1p(r − 1).
- **Reason.** The closed form cancels as ε/(r − 1)²: 4.9 × 10⁻⁵ for (n, k, l) = (1.023, 0.929, 0.929011).
- **When.** At first for |l/k − 1| < 0.25; since D48, wherever the closed or scaled form would cancel by more than `CANCEL_MAX`.

**D39. Near the diagonal or at large orders, H_tot is taken from the mp backend (B′-F1).**
- **Rule.** If the double-precision terms ln Γ(m), ln Γ(n) and d ψ(n) cancel by more than a factor of 100, the value is computed at 20 digits by the mp backend, in about 1 ms.
- **Reason.** H_tot is D at s = 0, D̄ at ∞ and the upper end of the inversion. It lost 1.55 × 10⁻⁵ for (1000, 1000.01) and 4.9 × 10⁻¹⁰ for (5, 4.999).
- **Alternative.** The series Σ_{j≥2} (−d)^j ψ^{(j−1)}(n)/j!: rejected, because it converges only for |d| < n.

**D40. Parent hazards are computed without forming F̄ or F (B′-F2, C′-F4, C′-F10).**
- **Rule.** Closed forms for the built-in families; exp(ln f − ln F̄) for others (with `FromScipy` supplying scipy's `logpdf`); nan where the parent's own ln F̄ has underflowed.
- **Reason.** pdf/sf became nan once F̄ underflowed (s/k > 745), although D′(s) is accurate there. The closed forms also give the right limit at the lower end of the support, where pdf/sf returned 0.

**D41. The hazard ratio in the bounds is formed from the scaled functions beyond the bulk (C′-F5).**
- **Rule.** ln(h_n/h_m) = log1p(Z_m − 1) − log1p(Z_n − 1) for s ≥ max(n, m) + 1.
- **Reason.** The plain form cancels to about d/s and reported Corollary D and Bound 1 as violated from s ≈ 10⁷.

**D42. Calibration and development figures have generating code (B′-F4, C′-F6).**
- **Rule.** `scripts/calibrate.py` writes every file in `results/calibration/`; `scripts/dev_measurements.py` writes `results/dev_measurements.csv`, one row per development figure with the document that quotes it. Figures that describe development history and were not rerun are labelled as such.
- **Reason.** The user asked for the code used and how each result was computed. Before this, the calibration files had been written by hand, without a kept script, and `docs/reproducibility.md` wrongly attributed them to the tests.

**D43. Orders far below the calibrated range are documented as a limit, not fixed (C′-F13).**
- **Reason.** For n ≲ 0.01 at s ≤ 1 the closed form cancels as about 1/n (figures in `docs/numerics.md` §1).
- **Not covered by this limit.** Orders up to 1 with a partner order above 60 at small s failed for a different reason, in the large-order quadrature; that was fixed (D52). Record orders are integers, the paper's measures need n ≥ 1, and the calibrated range starts at 0.5. An expansion in n would be new code for a case outside the intent.

**D44. Orders, k, l and parent parameters are taken as binary doubles in both backends (B′-N7, C′-F11).**
- **Reason.** Record orders and k are integers and therefore exact. t is the only input that is commonly a decimal fraction, and it is accepted as a decimal string by the mp backend. Accepting strings for every parameter would widen the API for no use in the paper. The documents now say so.

**D45. For orders below 1 at s < 1, the upper-tail quadrature works on the scale z = ln v (panel review round 2, B′-R2-S2).**
- **Reason.** The weight (1 + v/s)^{a−1}e^{−v} changes on every scale between v ~ s and v ~ 1 when a < 1. Break points at s and 10s did not resolve it, and the centred k-versus-l form was wrong by 1.9 × 10⁻⁶ at n = 0.5 and 7.5 × 10⁻² at n = 0.1 for s = 10⁻¹² (measured by the reviewer). On the z scale the integrand is smooth (about e^z, then x^{1−a}e^{az}, then doubly exponentially small). After the change the worst error over n ∈ [0.05, 3], four values of l/k and s from 10⁻³⁰⁰ to 2 is 5.4 × 10⁻¹³.

**D46. The small-s closed form of D switches to the centred rule where it would cancel by more than `CANCEL_MAX` (panel review round 2, B′-R2-N1).**
- **Reason.** The same rule as D34 for the past measure. A fixed |d| < 0.25 was not enough at orders 55–60: (59.5, 59.245) reached 1.1 × 10⁻¹⁰ in the closed form (measured by the reviewer). The centred Gauss–Legendre rule of §3.4 handles these pairs; the worst error over 18 pairs at s ≤ 1 is now 1.6 × 10⁻¹², the grid maximum.

**D47. At t equal to the lower end of the support, dH/dt and the record hazards are the products of their factors' right limits (panel review round 2, B′-R2-N2).**
- **Behaviour.** Where that product is 0 · ∞ (for example a Weibull parent with c < 1, where λ_F(0+) = ∞, and n, m > 1, where D′(0+) = 0), the result is nan; the limit depends on the parent and is not computed. Take t slightly inside the support instead.
- **Reason.** The general limit needs the parent's behaviour at the lower end to all orders; the previous behaviour (returning 0 because pdf/sf was 0 there) was right for some parents and wrong for others, for example the exponential.

**D48. The k-versus-l measure takes the centred form only where the closed or scaled form would cancel by more than `CANCEL_MAX` (panel review round 2, A′-R2-S4).**
- **Rule.** The closed form (small s) and the scaled form (large s) are evaluated together with their cancellation factor Σ|terms|/|value| (`divergence._kvl_closed`). Above `CANCEL_MAX` = 10³ the centred form of D38 is used; if the centred value is not finite, the closed value is kept.
- **Reason.** The rule |l/k − 1| < 0.25 of D38 sent pairs such as (k, l) = (5, 6), (10, 11) and (5, 4) to the quadrature, which is about 200 times slower, although the closed form is accurate there. The reviewer measured 5.3 ms against 25 µs per value for (n, k, l) = (3, 5, 6).
- **Evidence** (`results/dev_measurements.csv`). The grid has 2464 points: orders 0.05 to 1000, 14 pairs (k, l) from l/k = 1.0001 to 5, and 16 values of s from 10⁻³⁰⁰ to 10⁸.
  - The closed or scaled form's error never exceeded 49 × (cancellation factor) × ε.
  - Where the factor is ≤ 10³, the closed form's worst error is 2.5 × 10⁻¹².
  - Where the factor is > 10³ (683 points), the centred form's worst error is 4.7 × 10⁻¹².
  - The switched function's worst error is 4.7 × 10⁻¹².
- **Cost now** (over 1000 values of s in [10⁻⁴, 10⁸], single run):

  | (n, k, l) | per value |
  |---|---|
  | (3, 1, 2) | 32 µs |
  | (3, 5, 6) | 36 µs |
  | (3, 10, 11) | 34 µs |
  | (3, 100, 101) | 5.8 ms (still centred) |

- **Accuracy given up.** The calibration grid's D_kvl maximum rises from 2.5 × 10⁻¹³ to 6.0 × 10⁻¹³. The new worst case is (n, k, l) = (2, 1, 1.01) at s = 10⁻⁶, with a cancellation factor of about 400; it is a factor 170 below the target.
- **Alternative considered.** A threshold of 10² keeps the closed form's worst error at 5.0 × 10⁻¹³, but it sends 1297 of the 2464 points to the quadrature. Rejected: the gain is inside the target, and the same constant then serves the past measure and the k-versus-l measure.

**D49. The inversion brackets from s = 10⁻³⁰⁰, not from 0 (panel review round 2, A′-R2-S1).**
- **Problem.** After D39, H_tot = D(0) is exact, while D at 0+ carries the rounding of its closed form, so D − h could change sign between 0 and 10⁻³⁰⁰. brentq on [0, hi] then converged towards 0 by bisection, about 1040 steps against `maxiter` = 500. The reviewer found RuntimeError at 21 of 9570 grid points (orders 19–30 at s = 1.5 and 2), for example `recover_survival(residual_kl(Exponential(1), 20, 21, 1, 1.5), 20, 21, 1)`.
- **Rule.** If D(10⁻³⁰⁰) ≤ h, the root lies below 10⁻³⁰⁰ and 0 is returned. Otherwise the bracket is [10⁻³⁰⁰, hi] with `maxiter` = 1100; at most log₂(hi/10⁻³⁰⁰), about 1000, steps are needed.
- **Evidence** (`results/dev_measurements.csv`):
  - 0 failures on the 720 points 15 ≤ n, m ≤ 30 (n ≠ m), s ∈ {1, 1.5, 2};
  - worst residual |D(root) − h|/h = 7.5 × 10⁻¹⁵;
  - |D(59.5, 60, 10⁻³⁰⁰) − H_tot|/H_tot = 7.0 × 10⁻¹⁵ after D46 (the reviewer measured 2.2 × 10⁻¹¹ at commit a21f001, before D46).
- **Test.** `test_invert_D_adjacent_and_nearby_orders_grid` covers orders 18–30 at s = 1.5 and 2.
- **Consequence for flat D.** For adjacent orders from about 18, D equals H_tot to rounding for s up to about 2, so every s there is a root to double precision. Once D46 made D(0+) agree with H_tot, the inversion of such a value returns a point of this flat region rather than s = 0: for (18, 17) at s = 1 it returned 1.0128. The condition number is above 10⁶ and `recover_survival` warns. The fast-test run after the round-2 fixes caught this in `test_recover_survival_accepts_own_values_near_zero`, which had asserted s = 0. The test now asserts what A′-S1 asked for: no error, D(s) = h to 10⁻¹³ (or s = 0), and the warning.

**D50. Where D̄ exceeds `LARGE_D` the past measure keeps its closed value (panel review round 2, A′-R2-N1).**
- **Problem.** Where D̄ exceeds about 709 (m above about 700 n at small s), the centred form overflows: D_past returned inf and D_past_prime nan, for example for (1, 1000) at s = 10⁻³⁰⁰, where the true value is 992.09.
- **Rule.** The centred form is not used where the closed value is finite and above `LARGE_D` = 50, as for the residual measure (D33); if the centred value is not finite, the closed value is kept. A cancellation factor of 10³ on terms whose sum exceeds 50 still leaves a relative error near 10⁻¹³.
- **Evidence.** At five extreme-ratio points from (1, 1000) at s = 10⁻³⁰⁰ to (50, 40000) at s = 10⁻⁸, the worst error is 1.6 × 10⁻¹³ for D̄ and 1.9 × 10⁻¹⁵ for D̄′ (`results/dev_measurements.csv`; group "past, extreme order ratios" of `results/calibration/extended_cases.csv`).

**D51. The log hazard ratios of the corrected bounds are formed without cancellation (panel review round 2, A′-R2-N2).**
- **Problem.** ln(h_n/h_m) and ln(ρ_n/ρ_m) are the right sides of the corrected Bound 1 and the past bound. The forms in use cancelled in three cases. The errors below are relative errors of the log ratios against mp at 60 digits, from `results/dev_measurements.csv`. The reviewer measured 1.9 × 10⁻¹⁰ for the bound itself at (1000, 999) and s = 999.

  | Case | Point (n, m, s) | Former form | Error |
  |---|---|---|---|
  | Bulk of large near-diagonal orders: the three plain terms are of size n ln s | (1000, 999, 999), upper | plain | 9.5 × 10⁻¹¹ |
  | | (1000, 999, 1000), lower | plain | 1.3 × 10⁻¹⁰ |
  | Small s, reverse hazards at any order: terms of size n \|ln s\| | (60, 59, 10⁻³⁰⁰) | plain | 3.1 × 10⁻¹⁰ |
  | Very near-diagonal orders beyond the bulk | (342.3414, 342.3423, 620) | scaled form log1p(Z_m − 1) − log1p(Z_n − 1) | 4.5 × 10⁻¹¹ |

- **Forms.** Let d = n − m.
  - Upper tail, with U ~ Gamma(n, 1) given U > s and V = U − s. Since Γ(m, s)/Γ(n, s) = E[U^{−d}], ln(h_n/h_m) = ln E[e^Y] with Y = −d log1p(V/s).
  - Lower tail, with v = ln(s/U) given U < s. By the identity of D34, ln(ρ_n/ρ_m) = ln E[e^{dv}].
  - Both are evaluated as E[Y] + log1p(A + B) − B (`special._centred_log_mean_exp`). The normaliser cancels inside the expectation, and the form is accurate both where the result is near 0 and where it is large.
  - These forms are used where the former form would cancel by more than 10³.
  - For the reverse hazards at s ≤ 1, the series γ(a, s) = (s^a/a) Σ_j (−s)^j/j! · a/(a + j) is used instead, with the difference of the two series formed term by term (`special._log_reverse_hazard_ratio_series`).
- **Evidence.** After the change, the errors at the points above are at most 6.3 × 10⁻¹⁵. Over 21 pairs and s from 10⁻³⁰⁰ to 10³ max(n, m), the worst errors are 3.3 × 10⁻¹³ for ln(h_n/h_m) (378 points) and 4.9 × 10⁻¹⁴ for ln(ρ_n/ρ_m) (376 points). One evaluation of the quadrature form takes a few ms (6.0 ms in the recorded single run), against microseconds for the former forms; only the bounds and the t-scale ratio functions use it.
- **Alternative considered.** Documenting the limit, which the reviewer offered: rejected, because the quadrature that the past measure already uses removes it.
- **A note on references.** An mp reference must form n − m in mp arithmetic. For non-integer orders with n/m outside [½, 2], a double-precision n − m is inexact. A first probe made this error and showed a spurious 1.2 × 10⁻¹¹ at (65.8, 694.1, 9.2 × 10⁻²⁷⁹), where the series agrees with an independent ₁F₁ reference to 10⁻¹⁶.

**D52. The large-order quadrature has geometric break points at small s (panel review round 2, C′-R2-N1).**
- **Problem.** For max(n, m) > 60 and s ≤ 1, D comes from the centred form integrated by adaptive quadrature (`divergence._quad_moments`), with break points at the modes of the two weights. For a weight of order n ≤ 1 the weight and ln(1 + v/s) change on every scale between v ~ s and v ~ 1, which those break points do not resolve.
  - D was wrong, for example by 0.30 for (n, m, s) = (0.05, 65, 10⁻¹²) and by 1.7 × 10⁻³ for (0.4193, 443.25, 4 × 10⁻⁸). This was so from code review round 1 onwards and was not covered by any test or calibration point.
  - Since D36, D′ takes D and μ from the same quadrature, so D′ inherited the error (0.45 at the first point). Before D36 the independent closed-form D′ was accurate there.
  - The reviewer found 18 failures in a 448-point scan, all with an order ≤ 1 and a partner above 60.
- **Rule.** For s < 1 and n ≤ 2, break points s, 10s, …, 1 are added (at most 60 intervals, spaced geometrically), and the subdivision limit grows with their number.
- **Evidence.** The scan was rerun with orders {0.05, 0.1, 0.2, 0.4193, 0.5, 0.7, 0.9, 1, 1.1, 1.5, 2, 5} against partners {61, 65, 100, 300, 443.25, 1000}, in both orderings, at 12 values of s from 10⁻³⁰⁰ to 1: 1728 points (development observation; the probe's code was not kept). No point exceeds 10⁻¹⁰. The worst errors are 9.6 × 10⁻¹² for D, at (5, 61, 10⁻³⁰⁰), outside the changed branch, and 1.5 × 10⁻¹³ for D′. The kept checks are the group "D and D′, order ≤ 1 with a partner above 60, small s" of `results/calibration/extended_cases.csv` and `test_large_order_partner_of_small_order_tiny_s`.
- **Cost.** These points took about 15 ms for D and D′ together in the scan (development observation). Only orders ≤ 2 with a partner above 60 at s < 1 take this path.
- **Warnings.** QUADPACK reports roundoff at some of these points although the result is accurate (≤ 4.5 × 10⁻¹³ in the calibration group). The reviewer suggested keeping the warning as the only signal of a failure; it is silenced instead, as in `special.py`, because after the fix it fires on correct values, and the calibration files are the check.

## Applications toolkit (2026-12-01 to 2026-12-02)

The design and its review record are `docs/designs/applications_design.md` and `docs/designs/applications_design_review.md`; the user guide is `docs/apps.md`.

**D53. The toolkit is a subpackage, and the library is unchanged.**
- **Rule.** `krecord_kl.apps` uses the library's public functions only; no file of `src/krecord_kl/` outside `apps/` changes, and `pyproject.toml` changes only by the `apps` extra, the console script and the test markers (acceptance item M7).
- **Alternative considered.** An interactive dashboard. Rejected: a command line and reproducible reports can be checked and rerun.

**D54. Every application reports the domain quantity first.**
- **Problem.** By Propositions A, A′ and E the measure at a fixed threshold is a known function of one probability, so a case study that led with the measure would present a transformation as a finding.
- **Rule.** Each report leads with the breaking fraction, return level, premium or design size; the measure follows with its conditioning probabilities and the fixed sentence of its kind; a matched-parents figure shows what the measure cannot distinguish.

**D55. A pre-registered primary gate decides whether a stationary analysis is reported.**
- **Rule.** G1 and G2 (and, for claims, the dispersion of yearly counts) in one Holm family at 0.05, permutation nulls with B = 9999. A rejection is a finding; the stationary results then appear only as a sensitivity analysis or not at all.
- **Evidence.** Venice and Fort Collins TMAX are rejected (Holm-adjusted p = 0.0004), and both insurance portfolios are rejected (`docs/apps.md`, Results).

**D56. The output guard refuses columns of observations by a count-and-fraction rule** (`docs/apps.md`, deviation 1).
- **Problem.** The design's rule refused any column with a match; coarsely rounded data (two decimals) match unrelated summaries by coincidence, and derived probabilities reach exact 0 and 1.
- **Rule.** At least 20 finite values, of which at least 5 and at least half match; exact 0 and 1 are not match targets. Evidence: `tests/apps/test_report.py::test_raw_guard`, `::test_raw_guard_ignores_exact_zero_and_one`.

**D57. The toolkit fits the Weibull, Gumbel and GEV laws itself** (deviation 2).
- **Problem.** The generic scipy fits took 15–51 ms per fit, and the bootstraps need about 10⁴ fits per case.
- **Rule.** Profile score for the Weibull shape; L-BFGS-B with the analytic gradient from an L-moment start for the GEV. Evidence: never worse than scipy in log-likelihood (largest difference 7 × 10⁻⁸); 8–9 times faster (`docs/apps.md`, Costs).

**D58. Record counts of claims use random orders within each time** (deviation 4).
- **Problem.** The Secura rows are sorted by claim size, so the counts in file order were 1 forward and 370 backward; claims sharing a date or year have no recorded order.
- **Rule.** `checks.record_count_orders`: sort by time, 200 random orders within ties of time, the median count and the largest p-value. Evidence: `tests/apps/test_checks.py::test_record_count_orders_ignores_row_order_within_time`.

**D59. Convergence of the r-largest fit is judged by the gradient** (deviation 3).
- **Problem.** L-BFGS-B reported failure for Venice (J = 3, trend) at an optimum: largest gradient component 1.3 × 10⁻⁴, and a BFGS restart returned the same log-likelihood, −1218.17050336.
- **Rule.** `converged` is the gradient test used by the other fits.

**D60. Numbers are written from Python floats, and the lint rejects numpy reprs.**
- **Problem.** Under numpy 2 the repr of a numpy scalar is `np.float64(…)`, and the fixed formatter used `repr` on any float subclass; Table 2.5 of the first full climate run held 216 such cells. The quick runs had not been inspected for it.
- **Rule.** `_io.fmt` converts numpy scalars first; `report lint` reports any numpy repr in a report or CSV. Evidence: `tests/apps/test_report.py::test_fixed_formatter_writes_numpy_scalars_as_numbers`; the climate case was rerun.

**D61. The records-only likelihood returns −10³⁰⁰ for trial parameters that overflow.**
- **Problem.** In the full reliability run an L-BFGS-B trial step reached a log-shape whose exponential overflowed; `math.exp` raised before the existing guard for non-finite values. The quick runs never reached such a replicate.
- **Rule.** Overflow and domain errors inside the likelihood return −10³⁰⁰, so the optimiser backtracks. Evidence: `tests/apps/test_fitting.py::test_record_likelihood_survives_extreme_trial_parameters`.

## Review round of 2 December 2026

Findings are cited by reviewer label and number (`docs/reviews.md`, "Review round of 2 December 2026").

**D62. Fits are accepted on the Newton decrement and end with safeguarded Newton steps** (M12, N4, O10; supersedes the rule of D59).
- **Problem.** The rule max|∂ℓ/∂θ| < 10⁻³(1 + |ℓ|) depends on the units of the data and loosens as the log-likelihood grows. For a Gumbel sample of the size and scale of the Venice J = 3 fit (n = 375, scale 20) its tolerance is 1.73, and points 0.5 to 2 standard errors from the location estimate passed it (M12).
- **Rule.** A fit is converged when the observed information −H is positive definite and the Newton decrement g′(−H)⁻¹g is below 10⁻⁶. Every fitter (`fit_parent` including the second GEV start, `fit_gpd_tail`, `fit_rlargest_gev`, `fit_from_records`) ends with safeguarded Newton steps from the optimiser's point. The Hessian step floor was raised from 10⁻³ to 10⁻² (superseded by D69, which scales the steps to the curvature). Evidence: `tests/apps/test_fitting.py::test_convergence_rule_is_scale_free`.

**D63. The records-only Weibull fit starts from several shapes** (M2, N2).
- **Problem.** `fit_from_records` started L-BFGS-B once, at shape 1. For the reliability truth (shape 5.78) a fifth to a quarter of fits stopped far below the maximum, so the T3/ML rows of the designs table measured failed optimisations.
- **Rule.** Starts at shapes 1, 2, 5 and 10 with the scale started at the median record value; the best start is polished by Nelder–Mead and finished by Newton steps (D62). Evidence: `tests/apps/test_studies.py::test_record_fit_with_survivor_counts_reaches_the_optimum` (slow); in the full runs at 336e052 the T3/ML rows with the Weibull as truth have coverage 0.938 to 0.948, and no fit failed.

**D64. Failed fits in the design simulations are counted and excluded.**
- **Problem.** A non-converged ML fit entered the RMSE and coverage of its row as if it were an estimate.
- **Rule.** `DesignRun.n_failed` counts fits that did not converge under D62; they are excluded from the row, and the basis column states the count.

**D65. The raw-data guard checks columns from 5 values; order and count columns are exempted by name** (M13, N10, O13).
- **Problem.** With a floor of 20 values the guard never checked short columns, which are the ones most likely to hold record values (a series has 3 to 10 records).
- **Rule.** The floor is 5 values, so a column of 3 or 4 values (a series with that few records) is still not checked; with at least 5 matches required, a lower floor would not change that. Integer columns that hold record orders or claim counts (`r`, `r_prime`, `claims_above`) are exempted by name where they are written, since small integers match observed counts by coincidence. The guard remains an exact-equality tripwire: it does not detect transformed data, and its documentation now says so. Evidence: `tests/apps/test_report.py::test_guard_refuses_a_short_column_of_record_values`.

**D66. The empirical distribution function of case study 1 is written on a 0.1 grid** (M13, O13).
- **Problem.** On a 200-point grid (step about 0.01, the resolution of the glass fibre strengths) the ECDF column determined every observation.
- **Rule.** The CSV behind the ECDF figure uses a grid of step 0.1; the figure caption says so.

**D67. The library version stays 1.0.0; the manuscript names the commit of the case runs** (N11).
- **Problem.** The fixes of this round changed the toolkit (`krecord_kl.apps`) but not the library core, so a version bump of the package would misdescribe the core, while 1.0.0 alone does not identify the toolkit code.
- **Rule.** The availability statement of the revision gives the commit from which all four case studies were run; `scripts/revision_numbers.py` reads it from each `provenance.csv` and asserts that the four agree and that the code state was clean.

**D68. The verification-suite sentence moves from the paper to the documentation** (O12).
- **Problem.** The sentence called all 249 rows of `results/verification_results.csv` checks of the revised formulas, but 33 of them have status FAIL (statements of the submitted paper that the checks refute) and some are informational.
- **Rule.** The paper reports the independent checks (R, Arb, Lean); `docs/verification.md` describes the suite and its statuses.

### Second review round (2 December 2026)

**D69. Finite-difference steps follow each parameter's curvature; GEV and GPD likelihoods use log1p** (O10, M29).
- **Problem.** With steps 10⁻⁴·max(|θᵢ|, 10⁻²) the Newton decrement of D62 was invariant to a change of unit but not to a shift of origin or to tiny raw parameters: a Gumbel location near 0 at a large scale gave no standard error, a Weibull scale below 3 × 10⁻⁶ or an exponential rate below 10⁻⁷ was flagged as not converged, and data whose level is about 5000 times their spread lost every fit and bootstrap refit. Near ξ = 0 the GEV ξξ-curvature was rounding noise, because ln(1 + ξw) was formed before the logarithm and the likelihood switched to the Gumbel limit at |ξ| < 10⁻⁶.
- **Rule.** `fitting._steps` grows a trial step while the second difference is rounding noise, shrinks it while it leaves the parameter space (penalty values ≤ −10⁹ count as outside), and then sets it so that the second difference is about max(10⁻⁶, 10⁻⁹|ℓ|): a fixed fraction of the parameter's standard error. Gradient, Hessian, Newton decrement and standard errors use these steps. The GEV, GPD and r-largest likelihoods use log1p and switch to the limit only at |ξ| < 10⁻¹². Evidence: `test_convergence_and_standard_errors_do_not_depend_on_location_or_units` (shifts 0 to 10⁶ at scale 2 × 10⁵, units 10⁻⁹ to 10¹²: identical verdicts, standard errors equal to 10⁻⁵), `test_gev_curvature_is_smooth_through_the_gumbel_limit` (against a 50-digit second difference at ξ = 0, 10⁻⁹, 10⁻⁷, 10⁻⁵).

**D70. The second GEV start runs from ξ = +0.05 and −0.05** (M11).
- **Problem.** Started at ξ = 0, the second fit did not move, because the objective is flat in ξ inside its Gumbel branch, and the convergence test certified the Gumbel point (its numerical ξ-gradient was 0).
- **Rule.** Both starts are run and the better kept. Evidence: `test_gev_second_start_leaves_the_gumbel_point`.

**D71. The r-largest fit starts from the toolkit's GEV fit of the annual maxima** (M28).
- **Problem.** `scipy.stats.genextreme.fit`, the earlier start, returned ξ near −4 on some bootstrap samples; the fit then stopped at the edge of the support, so the Venice bootstrap "failures" (12 and 7 of 199) were optimiser failures of atypical samples.
- **Rule.** Start from `_fit_gev` of the maxima (an L-moment start); scipy's start is a fallback when that fit does not converge. Venice rows note when more than 5 % of refits fail, the rule of `coords.coord_from_fit`. Evidence: `test_rlargest_refits_converge_from_the_toolkit_start` (60 Venice-like refits, 2 failures with the old start, none now).

**D72. Bootstrap refits that do not converge are excluded and counted everywhere** (O19, N27).
- **Rule.** The insurance parametric and year-block bootstraps now drop refits that do not converge, as the GEV and r-largest bootstraps did; `premiums.csv` gives B and the failures of each scheme, `return_levels.csv` the GEV refit failures, `records_only_fit.csv` the convergence of each fit.

**D73. Excluded design replicates are counted by cause** (M32).
- **Rule.** `DesignRun.n_too_few` counts replicates with fewer than 5 record values; `n_failed` counts fits that raised or did not converge. The basis column names both, and a row with more than 5 % excluded says that it describes the successful replicates only. Evidence: `tests/apps/test_studies.py::test_excluded_replicates_are_counted_by_cause`.

**D74. Bounded work for extreme inputs** (O19, O11).
- **Rule.** `quantile_from_sample` computes the smallest sample size with a distribution-free interval in closed form (rank l ≥ 1 needs (1 − q)ᴺ < α/2, rank u ≤ N needs qᴺ ≤ α/2); `simulate_record_values(until_passing=…)` refuses a threshold whose coordinate exceeds `max_records` (10⁶); `binary_kl` uses the ratio a/c and log1p, so it stays accurate for probabilities far below 10⁻¹⁶. Evidence: `test_quantile_sample_size_closed_form_is_the_smallest_valid_size`, `test_until_passing_is_capped`, `test_binary_kl_and_indicator_bounds_are_accurate_for_tiny_probabilities`.

### Closing the open points (3 December 2026)

**D75. One tie convention at t for samples and records of the lower kind** (M27).
- **Problem.** `coord_from_sample` counts an observation equal to t towards F(t) = P(X ≤ t), but for lower records `count_before_passing` counted a record value equal to t as not yet beyond t, and `coord_from_stopping_counts` and the pass-t stopping rule treated only values below t as beyond it. With ties at t (rounded data) the two coordinates of the same data disagreed.
- **Rule.** For the lower kind a value at or below t lies beyond t everywhere; the upper kind keeps x > t. Since commit c01a9a6 the convention is stated once, in the public function `sequences.passes`, which `coord_from_sample`, `coord_from_stopping_counts`, `count_before_passing` and the pass-t stopping rule call (`test_one_tie_convention_at_t_for_lower_records`). Simulations from continuous parents are unchanged, since ties have probability 0. Evidence: `tests/apps/test_sequences.py::test_lower_record_tie_convention_matches_the_sample_coordinate`.

**D76. The heavy-tail rules of the reported premiums use the upper 95 % limit of ξ; gate tables give a verdict per test** (M26).
- **Problem.** The mean and standard deviation of the payouts were suppressed only when the point estimate ξ̂ reached 1 or 0.5. For the Danish claims ξ̂ = 0.497 with a Wald interval reaching 0.76, so a standard deviation was printed for a law whose variance may well be infinite. The gate tables repeated the family verdict on every row.
- **Rule.** `ecomor_premium(..., xi_upper=...)` applies each rule when ξ̂ or the upper limit reaches its boundary, with a note that the moment may be infinite; the insurance case passes the upper Wald limit of each fit (column `xi_upper_rule`), and the report says "not reported" rather than "infinite" when only the limit reaches 1. Both gate tables have a column `test_rejects` (Holm-adjusted p ≤ α) beside the family `verdict`.

**D77. The record-break figure's data are checked by the raw-data guard.**
- **Problem.** `record_break.csv` was exempted from the guard column by column, on the grounds that its probabilities reach 0 beyond the GEV end-point. Exact 0 and 1 are not match targets of the guard (D65), so the exemption hid nothing it needed to hide and would have let a column of observations through.
- **Rule.** No column of that figure is exempt. The quick synthetic runs pass the guard; the full runs check it on the data.

**D78. Every integer of the manuscripts is generated or classified** (M10, N18).
- **Problem.** The number checker found hard-coded decimals only, so a count or setting written as an integer could drift from the code unseen.
- **Rule.** Check 4 of `scripts/check_manuscript_numbers.py` lists every integer of the body outside mathematics and every integer of 10 or more inside it; each must match a row of `integer_literals.csv` (the literal and the text just before it, with a reason), and every row must match. Settings that the code fixes and the paper printed as literals (the Venice year, the size of the simulated series, the sizes of the bootstrap cells that fall short) are now generated keys.

**D79. The simulated Neyman–Pearson size of scheme (a)** (optional item O3).
- **Rule.** `design.np_test_size` uses the sufficient statistic T = Σ ln G of R residual values (G a Gamma variable truncated at s, drawn by inversion), estimates the α-quantile of T under index n and the power under m from `sims` experiments, and grows R from the data-processing bound of R8. An earlier version, never run, resimulated every R and looped without end when n = m; it was replaced. Table 4.2 has the column `a_np_simulated_R` (20 000 experiments per index in full mode). Evidence: `tests/apps/test_design.py::test_np_test_size_against_the_bound_and_a_normal_approximation` (the result lies above the bound and within 15 % of the normal approximation of T).

**D80. Profile-likelihood intervals of the GEV return level** (optional item O2, return levels only).
- **Rule.** `extremes.return_level_profile_interval` reparametrises the GEV by (z_T, σ, ξ) and profiles over (ln σ, ξ); Table 2.5 gives the interval beside the bootstrap interval. Evidence: `test_return_level_profile_interval_ends_match_a_constrained_fit` (the deviance at each end equals χ²₁(0.95) to 10⁻⁴ under an independent constrained maximisation).
- **Not done.** Profile intervals of the premiums: a premium here is a Monte Carlo median of simulated payouts, not a smooth closed-form function of the parameters, so its profile likelihood would be dominated by simulation noise.

**D81. A single-file HTML edition of the case-study reports** (optional item O1). `scripts/build_reports_html.py`, built on the renderer of `build_docs_html.py`; figures embedded, table paths shown.

**D82. The R/MPFR cross-check is rerun against the current library, and its report states what it measured.**
- **Problem.** The figure titles of `crosscheck/r` asserted a pass in fixed words ("agree to at least 36 digits", although the derived diagnostics agree to 33.4), and the report kept a paragraph about a precision defect of the paper-claim functions that the library had since fixed.
- **Rule.** `compare.R` writes titles from the data (the range and median of the agreement, the count outside tolerance, the largest float error) and writes the claim-precision paragraph from `claim_precision.csv`. The library values were regenerated with the current code (Python 3.13, mpmath 1.4.1); the MPFR values are unchanged.

**D83. A Maple cross-check, ready to run but not run.**
- **Problem.** The user asked for a check in Maple; no licensed Maple was available.
- **Rule.** `crosscheck/maple` evaluates 861 of the 926 points of the R check from Maple's own GAMMA, lnGAMMA, Psi and numerical integration, with a two-precision control, and a Python script compares the result with the library and with MPFR. The algorithm was dry-run in mpmath (`dryrun_mpmath.py`): 324 of 324 points agree with MPFR to at least 62 digits, after the dry run had exposed two quadrature defects that the two-precision control could not see (`docs/verification.md` §6). The Maple syntax and Maple's quadrature are untested until the user runs it (`crosscheck/maple/README.md`).

**D84. Every reference is checked against a registry.** Both bibliography tables now cover every entry (Crossref for 36 of 42 in the revision; RePEc, zbMATH, MathSciNet or citing works for the others; the thesis Goel (2019) through its Shodhganga record, checked on 3 December 2026 after the first pass could not open the handle). The attribution of ψ(m + 1) − ln m to Ahmadi and Mohtashami Borzadaran (2013) is confirmed and cited (D5), and McNeil's (1997) thresholds were checked against his text.

**D85. The report text and declared transforms are checked by the raw-data guard** (O13).
- **Problem.** The guard compared table and figure columns with the observations, also after a declared unit conversion, but did not read the report text and did not know the excesses over the GPD thresholds of case study 3, which are a transform of the claims. Reviewer O accepted this in round 2 only because the limit was stated.
- **Rule.** `Report.set_guard(guard)` makes `Report.write` check every block, extra section and table or figure caption with `RawGuard.check_text`. All four cases set the guard after `guard_for`; case study 3 declares the excesses x − u over its main and sensitivity thresholds as transforms.
- **Calibration (third council round, O13, M35, N32).** The first text rule (a decimal of three or more significant digits matching an observation, at least 5 matches and at least half of the block) missed short listings of coarse values, such as the six weakest fibre strengths with two significant digits, and refused blocks of unrelated three-digit decimals by coincidence in 0.5 % to 22 % of random blocks. It is replaced by a rule on the local density of the data: each distinct decimal number v with d decimals is compared with the observations on its own lattice (step 10^−d); its chance of matching by coincidence is the fraction of the 51 lattice points around v that are observations; a block is refused when at least 4 numbers match and the probability of that many coincidental matches (a Poisson-binomial tail) is at most 10^−4. On the glass-fibre strengths the six weakest values are now refused (chance 1.8 × 10^−6), no block of random two-decimal numbers in [1.00, 2.24] was refused in 12 000 trials, and listings of randomly chosen observations are refused with probability 0 at 4 values, 0.28 at 8, 0.71 at 10 and 1 at 15 (they come mostly from the dense middle of the sample, where a match cannot be told from coincidence). Integers and numbers in exponent notation are not read; `docs/apps.md` states these limits. Evidence: `tests/apps/test_report.py::test_text_guard_is_calibrated_on_the_density_of_the_data` and `::test_guard_checks_declared_transforms_and_report_text`.

**D86. The cost of estimating F at several loads is computed** (N12).
- **Problem.** The revision said that record-breaking designs may pay off when F is wanted at several loads, and that this was not assessed. Reviewer N accepted the wording in round 2; the claim is cheap to settle with the large-sample formulas already in the designs table.
- **Rule.** Case study 1 writes `tables/multiload.csv`: for K = 2, 5, 10 and 20 loads evenly spaced over the two proof loads (1 and 1.3), and a target relative RMSE of 0.1 or 0.2 for F̂ at every load, the fibres loaded and destroyed by each design and testing scheme under both fitted families (R1, R9; constants `MULTI_EPS` and `MULTI_K`). A record-count sequence (T4) run past the lowest load measures F at every load it passes, so its cost does not depend on K; separate tests at each load (T2, T5) cost K times one test; one proof test to the highest load with the breaking loads recorded (T2) also serves every load at once. Under the fitted Weibull at relative RMSE 0.2, T4 destroys 277 fibres for any K, separate inverse-sampling tests 44 at K = 2, 222 at K = 10 and 443 at K = 20, the ramped T2 test 97 and a full test (T1) 174. Record counts therefore pay off only against separate tests at many loads, and never against one ramped test. Third council round (M33): that conclusion first spoke of record-breaking designs in general, but the table held only the record-count design. The designs that record the values of the records were added, sized by simulation at the lowest load (where the relative error is largest) with a two-sided search and bisection: under the fitted Weibull at relative RMSE 0.2 the product-limit estimator (T3) needs 28 sequences and destroys 108 fibres, the Weibull record likelihood with survivor counts (T3/ML) 19 sequences and 73 fibres, for any K; T3/ML is not used under the fitted lognormal, where its model does not hold. They cost far less than record counts, about as much as the ramped test (T3) or less (T3/ML). The decision text of the report and the revision (§9.1) state this from the table; the generator asserts each comparison. Evidence: `tests/apps/test_cases_quick.py::test_multiload_table_puts_record_counts_and_one_ramped_test_at_a_cost_independent_of_the_loads`.

**D87. The sample size needed for a distribution-free quantile interval is decided in log space** (O25).
- **Problem.** `quantile_from_sample` searched for the smallest sample with an interval by stepping n with `binom.ppf`, which is not resolved in double precision for q near 0 or 1; at q = 10^−12 the search ran for hours.
- **Rule.** Rank l ≥ 1 needs (1 − q)^n < α/2 and rank u ≤ n needs q^n ≤ α/2; both are decided with n·log1p(−q) and n·log q, from the closed-form boundary and at most a few steps. Beyond 2^52 these products cannot be decided integer by integer in double precision, so the note gives the closed-form size as "about" (for example about 3.69e+25 at q = 10^−25), and an infinite size as "more than 1e308" (round 4, O25). On 306 configurations where the old search finished, the answer is the same. Evidence: `tests/apps/test_coords.py::test_quantile_without_interval_answers_at_once_for_tiny_q`.

**D88. Counts written as words are classified like integers** (O26).
- **Rule.** `check_manuscript_numbers.py` also reads the number words three to twelve outside mathematics; each occurrence must be listed with a reason in `integer_literals.csv` (25 rows for the revision, 1 for the corrected manuscript). Where a word restates a count taken from the results or the code, the generator asserts it: five evaluation regimes (`results/diagrams/regime_map.csv`), four standard interval routes (`coverage.csv`), six climate series of which four passed the gate, three values per year (`VENICE_J`), five destructive designs (`designs.csv`). "The three are cases the study was designed to expose" became "These are the cases …". The words one and two are not read: they are ordinary words of the text.

**D89. Provenance records a content hash of the code** (O27).
- **Rule.** `provenance.csv` gains `src_sha256`, a SHA-256 over the sorted list of (path, SHA-256) of the package's .py files with line endings normalised; `revision_numbers.py` asserts that all four cases carry the same value and that it equals the hash of the tree it runs in, with or without git history (an unpacked archive can therefore check that its code produced the results). Evidence: `tests/apps/test_data.py::test_src_tree_hash_ignores_line_endings_and_sees_every_change`.

**D90. GEV fitting and profile intervals near xi = −1** (N29, N30).
- **Rule.** The inner maximisation of the profile-likelihood interval returns +∞ for ξ ≤ −1, where the refusal already places the likelihood out of bounds; before, a light-tailed sample could reach ξ = −1.045, raise l̂ above the maximum and narrow the interval (the reviewer's sample: 1.0547–1.2874 before, 1.0528–1.3125 now, each end at deviance 3.8415). `_gev_nll_grad` treats ln σ ≥ 700 as an infeasible point instead of raising OverflowError, and each second GEV start is wrapped so that a numerical failure is skipped with a note. None of the intervals or fits of the case studies changed. Evidence: `tests/apps/test_extremes.py::test_profile_interval_keeps_the_inner_search_inside_xi_above_minus_one`, `::test_gev_fit_returns_instead_of_overflowing` (the reviewer's samples).

**D91. Maxima tied at a fixed level are counted and jittered** (N31).
- **Problem.** The GHCN temperature series lie on the whole-degree Fahrenheit grid converted to °C (steps of 5/9 °C); 35.0 °C is 95 °F, and 20 of the 157 Central Park maxima equal it, so the empirical F̄(35) depends on the tie convention: 0.637 with x > t, 0.662 to 0.726 over 200 jitterings within the resolution, against 0.708 from the GEV fit (full run from 861eefd).
- **Rule.** `fixed_levels.csv` gains `ties_at_t` and the range of the empirical F̄(t) over 200 jitterings within the resolution (`F_bar_jitter_low`, `F_bar_jitter_high`), as case study 1 does for its proof loads; the report states each tied level; the data cards note the Fahrenheit grid, detected from the maxima. The revision does not quote these rows. Round 4 (M40): the jitter range lies between the two conventions and depends on the number of jitterings, so `F_bar_ge`, the empirical F̄(t) with maxima equal to t counted as exceedances (0.764 for Central Park at 35 °C), is added, and the report gives both conventions before the jitter range.

**D92. The record-count coordinate flags tied records** (M34).
- **Problem.** The Poisson law of the record count assumes a continuous parent; on rounded data ties among the record values shorten the count, and `coord_from_sequences` returned its 'exact' interval without a note (reviewer's simulation: at resolution 0.1 the interval excluded the true F).
- **Rule.** When any sequence had tied arrivals, the method is labelled 'poisson (tied records)', the coordinate carries a note and a warning is issued, pointing to `coord_from_stopping_counts`, which stays valid. The case studies simulate from continuous parents, so no result changed. Evidence: `tests/apps/test_coords.py::test_record_count_coordinate_flags_tied_records`.

**D93. Two numerical and wording details** (M36).
- **Rule.** `binary_kl` computes nearly equal arguments as a·g(δ/a) + (1 − a)·g(−δ/(1 − a)) with g(x) = x − log1p(x), so the first-order parts no longer cancel (agreement with 50-digit arithmetic to 10^−15 where the old form lost all digits); the arguments the toolkit uses are far apart, so no reported number changed. Round 4 (M36): with both arguments near 1 and not nearly equal, the logarithm of the rounded ratio a/c still lost up to 4 × 10^−4; each term is now −w·log1p(e/w) with an exact difference e (c − a, and a − c over 1 − a, which is exact near 1), falling back to logarithms when the ratio is far from 1. Against 60-digit arithmetic the largest relative error on 900 pairs near 0, ½ and 1 and at extreme ratios is 1.6 × 10^−14. The generated sentence on the smallest simulated sizes names its subject when no design is understated.

**D94. The Secura knot is the order statistic X_{n−95,n} of Beirlant et al. (2004)** (open item of round 3).
- **Evidence.** The book was read on 6 December 2026. §6.2.2 and Figure 6.12(b) (pp. 192–193) choose k̂ = 95 tail claims by minimum estimated asymptotic mean squared error of the Hill estimator. The exponential–Pareto mixture of §6.2.4 (p. 198) switches to the Pareto tail at X_{n−k̂,n}. The book gives no amount; in the 371 claims of `secura` this order statistic is 2 580 026 EUR (the next claim is 2 602 479 EUR), and the Hill estimate there is 0.271. The data set matches the book's description (371 claims from 1988 to 2001, each at least 1.2 million EUR, corrected for inflation; pp. 25 and 188). A second reading checked the data against the book's own numbers: the non-parametric premiums of Table 6.1 (p. 191) are reproduced to the cent at all five priorities, and 12 of the 371 claims exceed 5 million EUR, as on p. 194, so `secura` is the book's data set. With the knot X_{n−95,n} and the Hill estimate 0.2711, the Hill-based premiums of Table 6.1 agree to 3 × 10⁻⁴ relative (2.6 × 10⁻³ at R = 3 million), and the mixture premiums of Table 6.2 (p. 198), computed with the book's λ̂, to 6 × 10⁻⁵. The book places the change of slope of the mean excess plot "behind 2,500,000" (p. 189), the level of the toolkit's threshold. Evidence: `tests/apps/test_secura_book.py` (data tests).
- **Rule.** The revised manuscript prints the knot as 2.58 million EUR (key `cs3.sec.knot`, before: 2.6 from secondary accounts) with k̂ = 95 (key `cs3.sec.kopt`); `scripts/revision_numbers.py` checks the order statistic whenever the data cache is present. The toolkit's threshold of 2.5 million EUR and its sensitivity runs are unchanged.
- **Not reproduced.** The book's exponential rate λ̂ = 1/955,676.55: its estimator is not stated in Section 6.2, and none of the plausible ones gives it: maximum likelihood truncated at both ends gives 1/1,490,212, the mean excess over 1.2 million of the 276 claims up to the knot 1/585,006, and that of all 371 claims 1/1,030,667. With the book's λ̂, the mixture reproduces Table 6.2 (above), so the knot is not in question.

**D95. LaTeX editions of every document** (user request, 6 December 2026).
- **Rule.** `scripts/build_docs_latex.py` writes one LaTeX file per Markdown document (`latex/documents/`) and compiles two books with LuaLaTeX: `latex/documentation.pdf` (the HTML edition's contents, then every other document except the case-study reports, in parts by kind) and `latex/case-studies.pdf` (the four reports). The build stops if a tracked Markdown document is in neither book. pandoc reads the Markdown as CommonMark with the extensions Python-Markdown lacks turned off; headings keep the HTML edition's ids, so links between documents and to sections resolve. A link to a missing section, a character missing from the fonts or an undefined reference makes the build exit with status 1.
- **Found on the way.** A heading in `docs/designs/applications_design_review.md` followed a table row without a blank line, so the HTML edition showed it as table text (fixed). Placeholders such as `<pkg>` and `<id>` were passed to the browser as HTML tags and hidden; both builders now show them as text.

**D96. Fourth council round: fixes** (findings of M, N and O on 2fbf4c6).
- **Text guard** (N35, M38, O13). The number reader skipped a decimal followed by a full stop, so the last value of a sentence was not read; its look-ahead is now (?!\w|\.\d), which still leaves version strings such as 1.2.3 unread. The limits that remain (.55, 0,55, 0.55GPa) are listed in `docs/apps.md`. Evidence: `tests/apps/test_report.py::test_text_guard_reads_the_last_number_of_a_sentence`.
- **Code** (O25, M36, M40): see D87, D93 and D91. The four cases were rerun from the code commit of these fixes (a57b947); apart from the new column `F_bar_ge` and the tie sentence of case study 2, every table, figure and report is unchanged, except for changes in the last digit (at most 9.1 × 10⁻¹⁶ relative) of two columns of the design case's `replicates.csv`, which come from the new `binary_kl`.
- **Multi-load sizes in the revision** (O32). The simulated sizes of the record-value designs (108 and 73 fibres destroyed) cannot be resolved to one or two sequences with 1000 and 500 experiments per size, so the revision prints them to the nearest 5 with "about" and gives the numbers of experiments (keys `cs1.mlTthreePL`, `cs1.mlTthreeML`, `cs1.mlRepsPL`, `cs1.mlRepsML`); `multiload.csv` keeps the simulated values.
- **LaTeX editions** (N34, N36, N37, N38, M37, M39, O28 to O31). Pipes inside code spans of table rows are escaped before pandoc reads them, and a row whose cell count differs from its header's stops the build (this found a row of `docs/reviews.md` with bare pipes, whose last cells both editions had dropped). Each heading's id is compared with the slug of its text. Fenced code with ~~~, indented code, autolinks and display math over several lines are left alone by the escapes; a placeholder with a space, or one named like an HTML tag but without its closing tag, is shown as text; <sup> and <sub> become super- and subscripts; anything else left out of a document makes the build fail. TeX ligatures are off on every font, so a straight quotation mark stays straight; with PyMuPDF the build checks that the PDFs have no more curly quotes than the sources. Turning the ligatures off also stopped pandoc's `--` and `---` (its LaTeX for en and em dashes) from printing as dashes, which the rebuild of the books showed; pandoc's LaTeX writer now runs without its `smart` extension, which keeps dashes and curly quotes as characters (headings and bookmarks included), and the build fails if a PDF has fewer of them than its sources (`typography_lost`). `\tolerance=1000` lets a line with long inline code be loose rather than run into the margin. Inline code in a heading keeps its text in the PDF bookmark. No table type is smaller than 6 pt: a table of more than 16 columns is set in parts that repeat its first column. The stamp marks a working tree with changes ("-dirty"), and `--check` compares freshly generated LaTeX with the committed files (a slow test runs it).
- **Records** (M41, O33, M36(a)). The round-3 record gives M's three quick runs; text keys of `numbers_full.csv` stay text; test counts are stated for the delivered commit.

**D97. The Maple cross-check is cancelled** (user decision, 6 December 2026).
- **Problem.** No licensed Maple could be obtained (D83).
- **Rule.** The check is cancelled, not deferred. `crosscheck/maple/` stays in the repository as written and dry-run (D83), marked as never run in Maple; the library's values are cross-checked independently by R with MPFR, Julia with Arb and the Lean proofs (`docs/verification.md` §6). No other item is open.

**D98. Publication round: authors, guide, Overleaf bundle and layout review** (decisions of the authors and a layout review, 8–9 December 2026).
- **Problem.** The paper was to be made ready for submission. Sarang Vehale joins the authors; a non-technical account of the corrections was requested; the paper should open in Overleaf; and a layout review of every PDF (the two manuscripts, the marked-up diff and the referee report) found 4 must-fix and 25 should-fix items, with many minor ones.
- **Rule.**
  - Authors: Ritu Goel, Vikas Kumar and Sarang Vehale, the corresponding author. His affiliation, e-mail and ORCID, and the funding statement, are placeholders for the authors to fill in. The revised paper gains author contributions, competing interests (none) and funding. The repository is to be made public on publication.
  - `GUIDE.md` explains in plain language what was wrong in the original draft, how each calculation was corrected and how the proofs were checked, with each claim cross-checked against the draft's line numbers.
  - `scripts/make_overleaf.py` writes `manuscript/revised (to-submit)/krecord-kl-paper-overleaf.zip`, the seven files the paper reads; a test checks that it is current.
  - The figures of the revised paper are drawn at the text width with 8–9 pt serif type. Figures 1 and 3 are drawn by `scripts/revision_figures.py` itself, so that their labels follow the paper's numbering (Figure 3 named "Corollary D", a label of an earlier draft), while `src/` stays as it was when the case studies were run. The measure of the matched parents is printed to three decimals, like the estimate (0.320).
  - The corrected manuscript keeps its minimal-correction policy: only layout and typographical slips are fixed (`manuscript/corrected (record-only)/CHANGES.md`, rows 80–86).
  - The LaTeX builder keeps headings and table lead-ins with their text, and can set plain-text TeX notation such as D_{n,m}(s) as mathematics (`--math-tokens`, used for the referee report).

**D99. The revised paper under 20 pages: a supplementary document** (decision of the authors, 16 December 2026).
- **Problem.** The revised paper had 26 pages at 12 pt with line spread 1.2; it was to be brought under 20 pages for submission.
- **Alternatives:** a smaller font or tighter spacing (rejected by the authors: the layout stays as it is); cutting text or results (rejected: every result is kept); moving material to an appendix of the same file (the page count would not fall); a separate supplementary document (chosen).
- **Rule.**
  - `manuscript/revised (to-submit)/supplement.tex` holds the proofs of Propositions 4.3 and 5.5 and Theorems 4.4 and 6.1 (Section S1; the two propositions moved after the review of the split, to keep the paper at 19 pages), the efficiency of records-only data and the planning quantities (Section S2), the numerical evaluation (Section S3) and the applications in full with Table S1 and Figure S1 (Section S4), with the preamble of the paper and the prefix S on sections, results, tables and figures. The paper keeps every statement and gives a summary with the main numbers where text moved (`manuscript/revised (to-submit)/REVISION_NOTES.md`, Section 9).
  - The documents refer to each other through `xr`, reading committed label files written by `scripts/manuscript_xref.py` (`--check`), so each compiles alone and on Overleaf; the Overleaf bundle ships both documents and both label files. A test checks that every external reference resolves.
  - Each document has its own bibliography of the works it cites. `scripts/check_manuscript_numbers.py --target revised` covers both documents with one `numbers.tex` and one `integer_literals.csv`.
- **Reason:** journals accept supplementary material; it moves the long proofs and the case-study details without changing a result, and the paper still states every theorem and the main numbers of every application.
- **Evidence:** the paper has 19 pages and the supplementary material 11 (pdfTeX, TeX Live 2026, after the review of the split), with no overfull box and no undefined reference or citation in either; the label files are stable after a second round of runs.
  - Decision entries and changelog entries written before 16 December 2026 quote the section, proposition, table and figure numbers of the 26-page version; `manuscript/revised (to-submit)/REVISION_NOTES.md` (Section 9) maps them to the current ones.

**D100. The manuscripts stay out of the repository until the paper is published** (decision of the authors, 16 December 2026).
- **Problem.** The repository on GitHub held the unpublished manuscripts: the revised paper and its supplementary material (PDF, LaTeX and the Overleaf bundle), the corrected manuscript and its marked-up difference, their revision notes, and the source of the submitted draft. A paper that is not yet published must not be exposed to copying.
- **Rule.**
  - `manuscript/` and `reference/` are kept by the authors, not in git: `.gitignore` excludes both folders, and they were removed from the whole history of the repository on GitHub, together with the LaTeX editions of their notes; the tag v1.0.0 and its release point to the rewritten commit. The repository was private, with no other collaborator, fork, clone or view, when this was done.
  - The scripts that build the manuscripts stay in `scripts/`; they need the two folders, which the authors keep with the delivery. The tests of the Overleaf bundle and the cross-reference files skip when `manuscript/` is absent. The LaTeX books contain only tracked documents, so they no longer include the manuscript notes.
  - Once the paper is published, the published version (the journal's or an arXiv version) can be added.
  - The rewrite changed every commit id. The case-study run commit a57b947 is ba95d66 in the new history, with the same `src/`; the tag `run-a57b947` marks it, the revised paper cites both, and the ids in the run logs and `provenance.csv` files stay as recorded (`docs/reproducibility.md`).
- **Reason:** the authors' request; protection of the unpublished work.

**D101. Internal referee review of the revised paper** (22 December 2026).
- **Problem.** A referee-style review found no technical error but expected a referee to question the novelty of the reduction, the weight given to applications that show what the measure cannot add, and the Wald interval of a tail index near 1/2.
- **Rule.**
  - The paper states what is classical (the gamma representation, parent-free information measures of records) and what is new (the analysis of D: strict monotonicity by the dispersive order, the expansion, the bounds, the Poisson-claims extension, the condition number, the planning quantities).
  - Section 9 leads with the data-free planning uses; the data applications are reported as what the measure does not add.
  - Tail indices near 1/2 are reported with profile-likelihood intervals (`scripts/insurance_profile.py`), and the threshold dependence of the estimate and of the payout is stated. The case studies were not rerun: the profile intervals are computed from the cached data with the library's own fit, and the other values come from the run outputs.
  - The paper stays under 20 pages; detail moves to the supplementary material rather than being dropped.
- **Reason:** the authors' request to address every point of the review before submission (`manuscript/revised (to-submit)/REVISION_NOTES.md`, Section 11).

**D102. Authors and title of the revised paper** (decision of the authors, 22 December 2026).
- **Rule.** The revised paper is by Ritu Goel and Sarang Vehale (corresponding author); Vikas Kumar, who co-wrote the original draft and is no longer involved, is thanked in the Acknowledgements, and the author contributions record his part in the original manuscript. The paper keeps the title of the original draft, "Kullback Leibler Measure Between Two Residual Lifetime Distributions Of k-Record Values". The research received no specific grant.
- **Reason:** the authors' instruction.

