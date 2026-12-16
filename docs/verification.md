# Verification: the check suite (C1–C24) and the tests

**Running it.**
- `python -m krecord_kl verify --out results/` runs checks C1–C24. It writes `results/verification_results.csv`, with one row per comparison, and `results/verification_log.txt`, with a narrative log and the package versions.
- `--quick` reduces the simulation sizes and the dense grid.

**Latest full run.** 249 rows in 260.5 s on this host, single process, after the round-2 panel-review fixes (the wall time is the last line of `results/verification_log.txt`; other runs took 258.5 s, 270 s, 277 s, 363 s and 473 s, depending on machine load). `results/verification_results.csv` from this run is byte-identical to the one written before the round-2 fixes. 0 mismatches against the review table. The deterministic rows agree with the review's table to the printed digits (§4).

## 1. Status vocabulary

The `status` column reports what a check found about **the paper's statement**. It does not report whether the software works.

| Status | Meaning |
|---|---|
| `OK` | the statement, or the library's value, is confirmed by the independent computation |
| `FAIL` | the paper's statement is refuted; for a false claim this is the expected outcome |
| `info` | a value is recorded; the paper makes no claim for these inputs (e.g. Bound 1 for n < m, or a density shape that is neither increasing nor decreasing) |
| `decreasing` / `NOT monotone` | the monotonicity found for D on the grid (C6) |
| `(4.2) OK` / `(4.4) OK` / `neither` | which of (4.2) and (4.4) reproduces H under one reading of E(ln ν\*) (C3) |

**Expected FAIL rows.** There are 33: C5 has 6, C9 6, C10 6, C12 8, C14 4 and C21 3. `tests/test_regression_and_suite.py::test_expected_fail_rows_enumerated` reads them from the fixture, so they are never retyped.

## 2. Comparison rules (regression against the review)

The fixture `tests/data/review_verification_results.csv` is the review's 241-row table, copied unchanged.

1. **Order.** Rows 1–241 of a full run correspond, in order, to the 241 rows of the fixture. Each pair must have the same `check`, `paper_item` and `status`.
2. **Deterministic rows** (everything except C1 and C20).
   - Every number in `params`, `paper_value`, `direct_value` and `note` must agree with the number in the same position of the fixture to one unit in the last printed digit.
   - Numbers below 10⁻²⁰ in magnitude are quadrature noise, such as "max |diff| = 8.69e-31". For these, both values must be below 10⁻²⁰.
3. **Simulation rows (C1).** These are compared on status only. The first C1 simulation now uses `numpy.random.Generator` with seed 12345, where the review used the stdlib `random` module with the same seed, so its statistics differ. C1b (seed 20261127) and C1c (seed 777) used numpy in the review, and they reproduce digit for digit.
4. **C20** is a double-precision quadrature, compared on status. It also reproduces digit for digit.
5. **C24** is new. Its rows follow row 241 and must be `OK` or `info`.

**Quick mode.** Simulation sizes are one tenth of the full sizes (at least 2000), and the dense grid has 40 points instead of 200. Each C1 row is a Kolmogorov–Smirnov test at level 0.01. With ten such tests in seven rows, about one run in ten shows a chance FAIL at reduced size. This happened once during development, at one twentieth of the size: p = 0.009 for (n, k) = (4, 3) with 1000 replicates. A 20000-replicate rerun of the same configuration gave p = 0.92.

## 3. The port

`verification.py` was generated from the check bodies of `scripts/review_verify_kl_krecords.py`. The original is kept byte-identical; its SHA-256 is 83561D30A74F25355B9D7453F7078043A8532D49451FDF81F3C21EA0D8A7E84C.

**Helper names.** The helpers the check bodies call resolve to the library through a compatibility layer:

| Review helper | Resolves to |
|---|---|
| `psi`, `kl_gamma_total`, `past_closed`, `J` | the mp backend: `divergence.D`, `total_kl`, `D_past`, `special.mp_upper_log_moment` |
| `lemma41`, `lemma42`, `paper_c` | `paper.lemma_4_1`, `lemma_4_2`, `c_printed` |
| `f_rec`, `Sbar_rec`, `F_rec`, `hazard_rec`, `rhazard_rec`, `H_direct`, `Hpast_direct`, `Htotal_direct`, `psi_direct`, `true_c` | `_direct` (integration in x; independent of the gamma-scale core) |
| `exp_parent`, `finite_range`, `power2x`, `weibull`, `PARENTS` | the library parents, wrapped to expose `name`, `sf`, `pdf`, `lo`, `hi` and `f_monotone` |

**Textual edits (16).**
1. `def main():` became `_review_main(quick)`.
2. `def supplementary():` became `_review_supplementary(quick)`.
3. `random.seed(12345)` became `_rng = np.random.default_rng(12345)`.
4. `random.expovariate(1.0)` became `_rng.exponential()`.
5. `random.random()` became `_rng.random()`.
6. `range(20000)` became `range(_N(20000, quick))`, and the C1 parameter text became `{_N(20000, quick)} reps`.
7. The C7 parent `Parent("Y=X^2, X~Exp(1)", …)` became `_compat(Weibull(0.5), "Y=X^2, X~Exp(1)")`. These are the same law: F̄(y) = exp(−√y).
8. The C6b grid of 200 points became `G` points (200 in a full run, 40 in quick mode).
9. The C6b `range(199)` became `range(G − 1)`.
10. The C6b parameter text "200 s-points" became `{G} s-points`.
11. The C6b note text "(all 200 pts/pair)" became `{G}`.
12. The file writes at the end of `main` were removed; the driver writes the files.
13. The C1b size became `R1 = _N(100000, quick)`.
14. The C1b parameter text became `{R1} reps`.
15. The C1c size became `_N(1_000_000, quick)`, and its pool became `60 * R`.
16. The C1c parameter text became `{R} reps`.

**Precision policy.**
- Direct integration uses mpmath at 30 digits, as in the review.
- The gamma-scale side uses the mp backend at 30 digits.
- The double-precision backend is assessed only by C24 and the calibration tests.

## 4. Catalogue of checks

Each entry gives what is checked, why, how, and the outcome of the latest full run. "Rows" is the number of rows in the results table. Parents are named as in the review: exponential(a), finite-range(a, b), f(x) = 2x on (0, 1], and weibull(c).

| Check | Paper item | Rows | Statuses | What and how | Outcome |
|---|---|---|---|---|---|
| C1 | (1.4), (1.5), k-record definition | 7 | OK 7 | Records simulated from their definition: a heap of the k largest (upper) or smallest (lower) values. k·Y for upper records (Exp(1) parent) and −k ln F(Y) for lower records (Uniform(0, 1) parent) are compared with Gamma(n) by KS tests. (n, k) = (1, 2), (3, 2), (4, 3); 2 × 10⁴ replicates; then 10⁵ replicates (seed 20261127); then (3, 2) with 10⁶ replicates (seed 777). | all p > 0.01; the 10⁶ run gives mean 2.99986, variance 2.9991, p = 0.982 |
| C2 | Lemma 4.1; Proposition A | 42 | OK 42 | H by integration in x, against Lemma 4.1 and against D_{n,m}(s(t)) by quadrature on the u-scale. 5 parents, (n, m, k) ∈ {(3, 1, 2), (2, 5, 1), (4, 2, 3)}, t ∈ {0.2, 0.7, 1.4} within the support. | maximum difference 2.2 × 10⁻³¹ (review run: 8.7 × 10⁻³¹) |
| C3 | Remark 4.1 (4.2), Example 4.1 (4.4) | 4 | (4.2) OK 1, neither 3 | (4.2) and (4.4) evaluated under four readings of E(ln ν\*); finite-range(2, 3), n = 3, m = 1, k = 2, t = 0.7. The fifth reading of `docs/corrections.md` §6 (the unnormalised J_n, under which (4.2) = 2.547804734) is not a C3 row, because the review script had four; `tests/test_paper.py` asserts it. | only the partial expectation satisfies (4.2); (4.4) needs the unnormalised J_n; no reading satisfies both |
| C4 | Lemma 4.2, (4.3), (4.5) | 30 | OK 29, info 1 | k versus l by integration in x against (4.3); 5 parents, (n, k, l) ∈ {(2, 1, 3), (3, 4, 2)}; (4.5) for finite-range(2, 3) with (3, 2, 5) at t = 0.9; the t = 0 limit. | all agree to 10⁻¹⁵; the limit is n[ln(k/l) + l/k − 1] |
| C5 | proof of Theorem 2.2 | 13 | OK 6, FAIL 6, info 1 | At t ∈ {0.2, 0.7, 1.4} for weibull(2), n = 3, m = 1, k = 2: the H′ identity against a numerical derivative; the printed c(t) against λ_n/λ_m; (2.5) with the bracket restored against H″; the printed f(t, y) against λ′_m. One info row shows that c(t) depends on F. | H′ identity OK; restored (2.5) OK; printed c FAIL (ratio 0.5); printed f FAIL (4.048357061, 10.34155612, 87.92670488 against 4.0) |
| C6 | Proposition B, Corollary C (not in the paper) | 10 | decreasing 9, OK 1 | D on 16 points for 8 pairs; the dense grid of 30 pairs × 200 points on [10⁻⁴, 10⁴], with the derivative condition D < r − 1 − ln r; the limits; F̄ recovered from H by inversion. | strictly decreasing; no violations; s²D(100) = 0.48698278 for (2, 1); inversion error 3.0 × 10⁻³¹ |
| C7 | Property 2, (3.1) | 2 | OK 2 | H for Y = X² at t against H for X at √t, with X ~ Exp(1); t ∈ {0.5, 2}. | agree to 12 digits |
| C8 | Property 3 with hazard rates | 10 | OK 9, info 1 | weibull(2), k = 2, (n₁, n₂, n₃) ∈ {(3, 5, 1), (2, 4, 1), (4, 6, 2)}, three t; the hazard order of k-records. | holds; λ_{n,k} decreases in n (2.8, 1.38586, 0.546525, 0.16783 at t = 0.7) |
| C9 | Bound 1, (5.1)/(5.3) | 28 | FAIL 6, OK 2, info 20 | The claim with the paper's f-monotonicity rule; 5 parents, (n, m, k) ∈ {(3, 1, 2), (2, 5, 2)}, three t. | the reversal fails for the exponential and finite-range(2, 3) parents at all t; the increasing case holds but is vacuous |
| C10 | Bound 2, (5.4) | 14 | FAIL 6, OK 2, info 6 | The past measure by integration against ln(r_n/r_m), with the paper's rule; n = 3, m = 1, k = 2. | the reversal fails for the decreasing-f parents |
| C11 | H_tot; (4.6) | 4 | OK 4 | The total KL by integration against ln Γ(m) − ln Γ(n) + (n − m)ψ(n); the decomposition (4.6) at t = 0.6; exponential(1.5) and 2x parents. | 1.15242148964 on all sides |
| C12 | Bound 3 (5.5)/(5.6); Examples 5.1 and 5.2 (residual displays) | 13 | FAIL 8, OK 5 | H_tot against ln(f_n(t)/f_m(t)) at five t for the 2x and exponential(1.5) parents; the first displays of Examples 5.1 and 5.2. | Bound 3 fails exactly where s < e^{ψ(n)} (increasing f) or s > e^{ψ(n)} (decreasing f); the first display of Example 5.1 fails at every t |
| C13 | Lemma 4.2 with n = 1 | 3 | OK 3 | k = 2, l = 5, t ∈ {0.1, 0.5, 0.9}, three parents. | constant 0.583709268126 |
| C14 | Examples 5.1 and 5.2 (second displays) | 4 | FAIL 4 | The exact failure thresholds for n = 2, m = 1, k = 1, and the first display of Example 5.1 at two t. | 5.1 fails for t > 1.5262051; 5.2 fails for t < 0.88467002 |
| C15 | past measure, closed form (not in the paper) | 12 | OK 12 | D̄ against integration in x; 3 parents, 2 (n, m, k), 2 t. | agree to 12 digits |
| C16 | Bound 3 threshold | 3 | OK 3 | Bound 3 at 0.99 s\* and 1.01 s\*, with s\* = e^{ψ(n)}; n ∈ {2, 3, 5}. | fails just below s\* and holds just above |
| C17 | Lemma 4.2 on the gamma scale | 1 | OK 1 | 24 cases, 4 parents. | maximum difference 7.89 × 10⁻³¹ |
| C18 | reverse hazards of k-records | 4 | OK 4 | r_{1,k} < r_{2,k} < r_{3,k}, weibull(2), k = 2, four t. | increasing in n (the premise of the Property 3 counterexample) |
| C19 | integer recurrence; two-term expansion | 12 | OK 12 | The exact scaled recurrence against the mp D at s ∈ {0.5, 100, 10⁴}; error of the two-term expansion. | agree to better than 10⁻²⁰ |
| C20 | double-precision stable form | 8 | OK 8 | The uncentred form with adaptive quadrature (tolerance 10⁻¹³) against 30 digits; (3, 1) and (2, 5); s ∈ {0.01, 1, 100, 1000}. | ≤ 4.2 × 10⁻¹¹ |
| C21 | Property 3 as printed | 3 | FAIL 3 | (n₁, n₂, n₃) = (3, 2, 1), s ∈ {0.2, 1, 5}. | D_{3,1} > D_{2,1}, e.g. 0.4676399774 against 0.1050265006 at s = 1 |
| C22 | limits of the past measure | 2 | OK 2 | D̄ at s = 10⁻⁸ and s = 80, for (3, 1) and (2, 5). | ln(n/m) + m/n − 1 and H_tot |
| C23 | D′ near 0 | 12 | OK 12 | D′ = λ_n[D − (r − 1 − ln r)] at s ∈ {10⁻⁶, 0.1, 1}, for four pairs. | negative; D′(10⁻⁶) = −9.9999113 × 10⁻⁷ for (3, 2) |
| C24 | double-precision backend (new) | 8 | OK 4, info 4 | The float D, D′, D̄ and D_kvl against mp on the calibration grid (orders {0.5, …, 20}; s from 10⁻⁶ to 10⁸, and to 10⁶ for D̄; D_kvl for (k, l) ∈ {(1, 2), (2, 5), (3, 1), (4, 2)}, 448 points; the calibration file adds l/k = 1.01, 560 points); the plain closed form at s ∈ {10², 10³, 10⁴, 10⁶}. | 1.25 × 10⁻¹², 1.20 × 10⁻¹¹, 1.24 × 10⁻¹³, 2.53 × 10⁻¹³; closed form 1.5 × 10⁻¹², 8.4 × 10⁻¹⁰, 2.0 × 10⁻⁷, 1.7 × 10⁻³ |

## 5. Tests

`pytest -q` runs the fast set: 481 tests on 16 December 2026, 296 under `tests/` (the library and the documentation builders, listed below) and 185 under `tests/apps/` (the toolkit, `docs/apps.md`). `pytest -q -m slow` runs the slow set: 21 tests, 8 under `tests/` and 13 for the toolkit. The 14 data tests (4 of them also slow) need the filled cache, the 7 network tests need access to the data hosts, and four of the documentation-builder tests need pandoc. On 9 December 2026 the 517 tests other than the LaTeX check passed on the 8-core Windows host (1978 s, with other builds running; 629 s on 6 December on the idle machine), and the LaTeX check passes at the delivered commit. On 16 December 2026 the 481 fast tests passed (280 s, other builds running). The latest counts and results are recorded in `CHANGELOG.md`.

| File | Tests |
|---|---|
| `test_special.py` | ln Γ(a, x) and ln γ(a, x) against mpmath; Z_a and Z_a − 1; the conditional log-means against `mpmath.diff`; the integer recurrence for J_n; e^y − 1 − y; the quadrature-rule cache |
| `test_divergence.py` | the calibration grid (fast subset; full grid, slow); k versus l and the hazards (slow); near-diagonal and large orders; the panel-review regimes (H_tot, the past measure near the diagonal and at large orders, D′ in the bulk and below s_asym, D_kvl near l/k = 1, mp guard digits); regime seams; exact c₂, c₃; the series against mp; limits and values; D′(0+); D′ and D̄′ against finite differences; monotonicity and D′ < 0 on 6000 points; n = m and domain errors; shapes and types |
| `test_parents_records.py` | Λ and Λ⁻¹ round trips; densities integrate to 1; mp against float; the s(t) closed forms of Appendix A; support ends and density shapes; the scipy adapter; record density, survival function, hazard and reverse hazard against integration (upper and lower); record hazard against the direct formula; the sampler against the record law obtained by integrating the density (1.4)/(1.5) in x, at five quantiles (panel review A′-N9: mapping the draws back to the gamma scale only inverts the sampler); hazards in closed form against mp, in the far tail and at the lower end; the definition simulation against the law (slow) |
| `test_measures.py` | Proposition A for five parents in both backends; the past and k-versus-l measures against integration; H_tot independent of parent and k; Proposition A′ (lower records) by integration; Property 2; the derivative and the hazard ratios; t-scale domain errors; vectorised t; mp sequences of t and the support rule; the hazard ratio in the far tail |
| `test_paper.py` | c(t) ratio Γ(n)/(Γ(m)k^{n−m}) for three (n, m, k); the Theorem 2.2 proof ingredients at three t; (4.2) and (4.4) under every reading; the correct statements (Lemmas 4.1 and 4.2, (4.5), (4.6), (5.3) equal to the right side of (5.1)); Bounds 1–3 with the review values; Examples 5.1 and 5.2, and that the thresholds are exact; Property 3 (the counterexample and the corrected version); Example 4.2 |
| `test_bounds_inversion_estimation.py` | the corrected bounds hold for four parents and five t; Corollary D sharper than Bound 1 for n < m; review values; inversion round trip within κ·ε; inversion domain and warning; inversion near s_cap and of the library's own values near s = 0; the bounds at s up to 10⁹; estimator boundaries, warning and NaN input; backend names; the CLI exit status; exact-interval coverage, 2000 replicates (slow) |
| `test_docs_builders.py` | the HTML and LaTeX builders of the documentation: underscores escaped outside code, math and links; placeholders shown and real tags kept; code of every kind left alone; display math over several lines; pipes in code spans of table rows and the cell count of each row; column widths and table tiers (no table type below 6 pt); long code wrapped; every tracked document placed in a book; heading ids matched to their text; dashes and curly quotes written as characters; a conversion test; plain-text TeX notation set as mathematics (`--math-tokens`); headings and table lead-ins kept with their text; the committed LaTeX files current (slow); the Overleaf bundle of the revised paper and its supplementary material current; the label files through which the paper and the supplementary material refer to each other complete |
| `test_regression_and_suite.py` | the 28 Appendix A and Section 5 values from `tests/data/appendix_a_values.csv`; the full suite against the 241-row table under the rules of §2 (slow); the 33 expected FAIL rows |

## 6. Independent cross-checks

Three implementations outside Python check the library; a fourth, in Maple, was written and dry-run but cancelled without being run (D97). None of them calls its algorithms; each computes from the definitions in `docs/theory.md`. Each folder holds its scripts, pinned environment, raw outputs and a generated `REPORT.md`.

| Check | Folder | Method | What it compares | Result |
|---|---|---|---|---|
| R with MPFR | `crosscheck/r/` | Rmpfr at 256 bits with error control | 926 points: 7 reference values, 563 numeric fields of 235 of the 249 suite rows, 356 points sampled from `results/calibration/` | mp backend: smallest agreement 33.4 digits, median 41.5, none beyond 1e-36. Float backend: largest relative error 7.6e-11 over 841 values, one point excluded (reference below 1e-290). 570 of 570 printed numbers agree. R self-tests 98 of 98. |
| Lean 4 with Mathlib | `crosscheck/lean/` | machine-checked proofs | the elementary algebra and inequalities behind the corrections; analytic facts about the incomplete gamma functions enter as explicit hypotheses | 66 theorems in 7 modules, no `sorry`, axioms only `propext`, `Classical.choice`, `Quot.sound` (Lean 4.36.0, Mathlib v4.36.0) |
| Julia with Arb | `crosscheck/julia/` | ball arithmetic (Arblib.jl 1.8.1, FLINT 3.6.0) at 256–2048 bits | 301 library values: D and D′ at 62 points, the past measure at 12, the k-versus-l measure at 10, H_tot, D at s = 0, the residual example, Bound 3 thresholds | mp backend 163 of 163 within 1e-35 relative (at least 40.98 certified digits). Float backend 298 of 299 within 1e-10; the failure is the underflow case of `docs/numerics.md` §1. Certified at all 62 points: D > 0, D′ < 0, Corollary D, corrected Bound 1. Certified at all 12 past points: corrected Bound 2. |
| Maple | `crosscheck/maple/` | Maple's GAMMA, lnGAMMA, Psi and numerical integration at about 75–100 digits (up to about 400 for derivatives at very small s), with a two-precision control | 861 of the 926 points of the R check (24 quantity types; the paper-claim quantities and the asymptotic diagnostic are left to R) | **Not run; cancelled** (D97): no licensed Maple could be obtained. The same algorithm was dry-run in Python with mpmath (`crosscheck/maple/dryrun_mpmath.py`, `dryrun.csv`): 324 of 324 points agree with MPFR to at least 62 digits; `crosscheck/maple/README.md` says how to run it and compare. |

**What the cross-checks changed.**

- **R.** The R comparison found that `paper.bound1_claim`, `bound2_claim`, `example_5_1` and `example_5_2` returned values good to about 16 digits when called from mpmath's default context, because the result was rounded after leaving the `workdps` block. They now round inside the block (`paper._r`). `tests/test_paper.py::test_claim_functions_keep_requested_digits` checks at least 41 digits at dps = 40. No claim decision depended on the defect, since every decision is made at 12 digits or fewer.
- **Lean.** The Lean proofs needed four hypotheses that `docs/theory.md` used without stating them. They are now stated: 0 < F_{n,k}, F_{m,k} < 1 for (4.6); the integrability conditions in Step 4 of Proposition B; that φ(x) − x is increasing on the support (ln s′, ∞) in Step 3; and 0 < F̄(t) < 1 with f(t) > 0 in Corollary D.
- **Julia.** The Arb check found no disagreement with the mp backend, and the one float result outside 1e-10 is an underflow.
- **R, rerun on 3 December 2026.** The library values were regenerated with the current code (Linux, Python 3.13.18, mpmath 1.4.1, numpy 2.5.3, scipy 1.18.1); the MPFR values were reproduced unchanged, and every comparison is still within tolerance. The figure titles and the claim-precision paragraph of `crosscheck/r/REPORT.md` are now written from the data (D82).
- **Maple dry run.** It found two defects of the first Maple algorithm that the two-precision control could not see, because the quadrature was wrong in the same way at both precisions. (a) At orders near 1000 with s just below the order, the lower incomplete-gamma integral has a peak of width 0.01 at the end of its interval, which the quadrature missed (agreement with MPFR to 4 digits). (b) At s = 10⁻³⁰⁰ the lower integral over [0, s] was judged by an absolute error test and stopped at its first level (agreement to 3 digits; D̄′ off by 292 orders of magnitude). Both integrals are now split at break points around the peak and taken over a variable normalised to [0, 1], and derivatives at small s get extra digits for the cancellation of their terms (D̄′(10⁻³⁰⁰) for (1, 1000) needs 404). In the final dry run all 324 points (every point of the hardest regimes of the R check and up to 6 of each other quantity) agree with MPFR to at least 62 digits.

**Limits.**

- The R check samples the calibration grid: 356 of its points, not all of them.
- The Lean proofs formalise the chain rule for finite types only. The large-s coefficients are checked as polynomial identities, not as asymptotic statements.
- The Arb check does not certify D̄′ or the derivative of the k-versus-l measure, and it uses no orders below 0.01.
- The Lean build and the Julia run were made on a remote Linux host, because neither toolchain could install packages inside the local sandbox. `crosscheck/julia/run_remote.sh` and §2 of `crosscheck/lean/REPORT.md` record how they were run.
