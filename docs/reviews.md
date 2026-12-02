# Reviews of the codebase

This document records the iterative code review, the drift check of the documentation against the code, and the panel review of code and documentation. Reviewers carry neutral labels. Finding ids are those the reviewers assigned.

## Code review

One code reviewer, independent of the development, received the repository as an archive and reviewed it in rounds (up to three were planned; two were run).
- **Round 1:** full review.
- **Later rounds:** the open findings and the changed code only.

Severity scale:
- **blocker:** the intended case is wrong;
- **should:** a real bug that callers will hit within the intent;
- **nit:** everything else.

### Round 1 (2026-11-27, verdict CHANGES, 0 blockers, 4 should, 8 nits)

**Reviewer's scope.**
- **Read:** every module and test.
- **Checked:** every transcription in `paper.py` against the numbered source, and found them all correct with the right line numbers. It diffed the ported checks against the review script; the only differences were the documented ones.
- **Ran:** the fast tests, and numerical probes against the mp backend and independent 40-digit references. The probes covered orders from 0.001 to 2000, near-diagonal pairs, s from 10⁻⁶ to 10⁸, and every regime seam.
- **Not run:** the slow tests and the full suite.

| Id | Severity | Finding | Outcome |
|---|---|---|---|
| S1 | should | The mp backend formed n − m and n + 1 in double precision. For orders whose difference is inexact in binary, the 10⁻¹⁶ error is amplified by the large-s cancellation. For example D(0.2, 5, 10⁵) had relative error 1.7 × 10⁻⁶, and D′(0.02, 0.1, 10⁵) was wrong by a factor of 6. | **Fixed:** all order arithmetic in mp; test `test_mp_non_integer_orders`. After the fix: ≤ 10⁻³¹. |
| S2 | should | For max(n, m) > 60 with D > 709, the adaptive centred form overflowed and returned inf, e.g. D(1, 200, 1.01). | **Fixed:** the closed form is used where D > 50 (`LARGE_D`); test cases added to `test_large_orders`. After the fix: 3 × 10⁻¹⁶. |
| S3 | should | `cond_log_mean_lower` overflowed for orders of about 50 and above at small s, so D̄(50, 1, 10⁻⁶) raised OverflowError. | **Fixed:** ratio of the two alternating series; test `test_past_large_orders_small_s`. After the fix: ≤ 9 × 10⁻¹⁴ at three of the four failing points, but 6.0 × 10⁻¹⁰ at (60, 59, 10⁻⁴), where the closed form cancels (development observation of the fix's probe; the figure first written here omitted it). Since the centred past form of the panel review (D34) all four are ≤ 3.0 × 10⁻¹⁴ (`results/dev_measurements.csv`). |
| S4 | should | Process and tooling wording in three documents broke the project's naming rule. | **Fixed:** reworded. |
| N1 | nit | Large orders at s ≤ 1 used the closed form (1.6 × 10⁻¹⁰ for (150, 149.7)) or the near-diagonal rule (1.9 × 10⁻⁷ for (2000, 2000.05)). | **Fixed:** large orders use the adaptive form at s ≤ 1. |
| N2 | nit | D′ for orders 45–60 just below s_asym was 1.1–1.7 × 10⁻¹⁰. | **Declined as code; documented** in `numerics.md` §1. |
| N3 | nit | Past-measure accuracy for large near-diagonal orders was not bounded. | **Declined as code; documented.** |
| N4 | nit | The mp past derivative lost −log₁₀ s digits at small s. | **Fixed:** extra working digits; test `test_mp_past_prime_tiny_s`. |
| N5 | nit | The mp branches of D̄′ and D_kvl skipped input validation; s = 0 gave ZeroDivisionError and s < 0 a complex value. | **Fixed:** validation added; the same test covers it. |
| N6 | nit | `residual_derivative_bound` returned inf when ln ρ < −700. | **Fixed:** test added. |
| N7 | nit | For array input the mp backend returns a flat list. | **Declined as code; documented** in `api.md`. |
| N8 | nit | The delta-method SE was 0 or nan without meaning when p̂ = 1. | **Fixed:** nan for p̂ ∈ {0, 1}; assertion added. |

**After round 1.**
- Fast tests: 145 passed.
- The commit also normalised all files to LF line endings. Ignoring end-of-line characters, the behaviour diff is 144 insertions and 43 deletions.

## Code review, round 2 (commit 4ec00e5)

- **Scope:** the full diff from 9033790 to 4ec00e5, with the changed regime dispatcher reread in context.
- **What was run:** the fast tests (145 passed). The changed paths were probed against independent mp references, with the order arithmetic done in mp and J and L computed by numerical differentiation at 10 to 20 extra digits. The probe points were:
  - large orders up to 1000, at s from 10⁻⁶ to 1.01 s_asym;
  - near-diagonal large orders at small s;
  - D̄ for 8 pairs at s ≤ 2;
  - mp non-integer orders;
  - mp D_kvl.

  The new mp tests were also run against the round-1 code, to check that they detect the old bug.
- **Not run:** the slow tests, and points at extreme s (10⁻³⁰⁰ and subnormal) on the new large-order small-s path.
- **Verdict:** changes requested. All 12 round-1 findings were resolved (N2, N3 and N7 as documented limits). Two new findings:

| Id | Severity | Finding | Outcome |
|---|---|---|---|
| S5 | should | **Regression from the S2 fix.** Wherever D > 50, the large-order path fell back to the closed form, whose conditional log-mean E[ln U \| U > s] used a fixed 80-node Gauss–Laguerre rule. The largest node is 296.97. For n ≫ m with n above about 220, the n-weighted mass lies beyond that node, and D was silently wrong: 2.7 × 10⁻² for (300, 1) at s = 2.5, 0.52 for (500, 2), and 1.2 (120 %) for (1000, 1). The unchanged D′ bulk path had the same root cause: 4.8 × 10⁻⁴ for (300, 299) at s = 20, where D′ is about 10⁻¹²⁶. | **Fixed at the root:** `special.cond_log_mean_upper` uses adaptive quadrature on the same weight for a > 60 (`GL_MAX_ORDER_SPECIAL`). Both fallbacks build the closed form on the adaptive log-mean μ, which `_quad_moments` has already computed (`divergence._D_closed_from_mu`). Tests: (300, 1) and (500, 2) added to `test_large_orders` at s ∈ {2.5, 10, 30}; new tests `test_large_order_closed_form_fallback` and `test_large_order_D_prime_bulk`. Nine of the ten new cases fail on 4ec00e5. After the fix, the worst relative error over 15 large-order pairs × 10 values of s (10⁻⁶ to 1.01 s_asym) is 6.4 × 10⁻¹⁴ for D and 1.3 × 10⁻¹² for D′. |
| N9 | nit | `test_mp_non_integer_orders` compared mp D_kvl only between 30 and 60 digits. That cannot detect the S1 class of bug, because float order arithmetic is wrong by the same amount at every precision. | **Fixed:** the float D_kvl is now also compared with the 60-digit mp value (tolerance 10⁻¹²). On the round-1 code the mp value was off by 3.3 × 10⁻⁷, so the assertion would fail there. |

**Note on the record.** The reviewer wrote that the round-1 code gave ≤ 1.5 × 10⁻¹⁵ "at these same points". For (1000, 1) that is not so: there the centred form returned inf, which the S2 fallback was introduced to handle. The regression claim stands for (230–500, ·). For (1000, 1) the round-1 result was a non-finite value, not an accurate one.

**After round 2.** Fast tests: 155 passed.

## Drift check of the documentation against the code (2026-11-28, on 35b985b)

**Method.**
- **API.** `docs/api.md` was parsed for every function reference written with its arguments (80 references) and every constant. Each name was looked up in its module, or in `Parent` and `KRecord` for methods, and its argument names were compared with `inspect.signature`. The public names of every module were checked for an entry in `api.md`.
- **Numbers.** Every document, the README, the changelog and the code comments were searched for the figures that the review fixes and the regenerated results could have changed: test counts, run times, timings, accuracy maxima and the old function name. Each hit was checked against the regenerated files:
  - `results/verification_results.csv` and `results/verification_log.txt`;
  - `results/calibration/calibration_grid.csv`, `calibration_by_s.csv` and `near_diagonal_and_large_orders.csv`.
- **Regenerated tables.** The three tables of `numerics.md` §1 were generated from the calibration files, not retyped.
- **Results used:**
  - slow tests: 7 passed in 352 s;
  - suite: 249 rows in 270 s, 0 mismatches against the review table;
  - fast tests: 155 passed;
  - figures: the five figures regenerated byte-identical.

Only divergences are listed. Every item was fixed in the same commit.

### docs/api.md
- `divergence.LARGE_D`, `special.GL_NODES` and the new `special.GL_MAX_ORDER_SPECIAL` were not documented.
- `cli.main` and `cli.parse_parent` were not documented.
- The description of `cond_log_mean_upper` did not state its method switch for orders above 60.
- All 80 signature references matched the code.

### docs/numerics.md
- §1 summary: D̄ was given as 1.41 × 10⁻¹² at (20, 10, 0.1). The regenerated value is 1.2 × 10⁻¹³ at (2, 3, 2.1); the code review fix S3 lowered it. The D̄′ and hazard rows had no "worst at" entry.
- §1 by-s table: the D̄ column at s ≤ 0.1 was 10× to 15× too high, for the same reason.
- §1 near-diagonal table:
  - the list of s values omitted 1.01 and 1.2, which the calibration file contains, and the near-diagonal maxima of D occur at s = 1.01 (1.9 × 10⁻¹³, not 8.6 × 10⁻¹⁴);
  - (80, 79) was given as 7.2 × 10⁻¹². Since N1 it is 9.8 × 10⁻¹⁵;
  - (0.5, 200) and (150, 149.7) are in the file but were missing from the table.
- §3.4: "≤ 8.6 × 10⁻¹⁴" for the near-diagonal rule. That rule applies at s ≤ 1, where the measured maximum is 4.7 × 10⁻¹⁵.
- §5: D̄ "≤ 1.4 × 10⁻¹²" on the grid; it is now 1.2 × 10⁻¹³.
- The speed paragraph did not say on which code version the timings were measured.

### docs/designs/krecord_kl_design.md
- The parent protocol named `cdf_inv_log`; the code has `neglogcdf_inv`.
- The regime table gave 1.3 × 10⁻¹² and "near-diagonal 7 × 10⁻¹⁵" for s ≤ 1, 2.2 × 10⁻¹⁶ for the series, 1.4 × 10⁻¹² for D̄ and 4.0 × 10⁻¹³ for D̄′. The final values are 1.25 × 10⁻¹², 4.7 × 10⁻¹⁵, 3.7 × 10⁻¹⁶, 1.2 × 10⁻¹³ and 3.3 × 10⁻¹³.
- Performance gave the timings of a run under machine load (31–50 µs, 58–142 µs, 2–37 ms) as the measurement, in two places.
- The risk table said that orders above 60 were tested to n = 200; they are tested to 1000, and the conditional log-mean is now adaptive there.

### docs/designs/design_review_resolution.md
- The same stale figures, for D (7.2 × 10⁻¹²), D̄, D̄′, the near-diagonal rule, the series and the timings.
- The tested order range was also stale (n = 200).

### docs/decisions.md
- D12 (timings), D17 (near-diagonal accuracy), D18 (D̄′ accuracy) and D19 (large orders) quoted superseded measurements. The first measurement is kept where it explains the decision.

### docs/verification.md, docs/methodology.md, docs/reproducibility.md, README.md
- Test counts were 131 fast and 138 in total; they are 155 and 162.
- Run times were 40 s for the fast tests, about 8 minutes for the slow tests and 363 s for the suite; they are about 6 minutes for the slow tests and 270 s for the suite. For the fast tests this record first gave 45 s, a figure that traces to no recorded run; the documents now say "about 1 minute", and the recorded fast runs are 57.9 s (reviewer B′ at 25516a5), 72.8 s (B′ at a21f001) and 38.4 s (C′ at a21f001). The earlier figures came from a run under machine load.
- `verification.md` §3 row C24 gave D̄ as 1.41 × 10⁻¹²; the regenerated suite gives 1.24 × 10⁻¹³.
- The README quoted 1.4 × 10⁻¹² for the past measure.

### docs/index.md, docs/theory.md, docs/corrections.md, CHANGELOG.md
- No drift detected. The figures that `theory.md` and `corrections.md` quote are asserted by tests (`tests/data/appendix_a_values.csv`, `test_paper.py`, `test_bounds_inversion_estimation.py`), and the full suite reproduces them.

## Panel review, round 1 (commit 25516a5)

Three independent reviewers, A′, B′ and C′, each received the archive and a git bundle of commit 25516a5, the referee report and the same brief: review the code and the documentation together, hold every figure to its source, and check that the documentation meets the user's request (the corrected parts, how each decision was made, what was done, the code used, how each result was computed). They worked in parallel and did not see each other's reports. Reviewer A′ numbered its findings B-S1 … B-N9; they are cited here as A′-S1 … A′-N9.

| Member | Score | Verdict | Findings |
|---|---|---|---|
| A′ | 8/10 | changes requested | 4 should, 9 nits |
| B′ | 7/10 | changes requested | 4 should, 7 nits |
| C′ | 8/10 | changes requested | 7 should, 6 nits |

No blocker was found. All three re-derived the mathematics of `theory.md` and `corrections.md` (Propositions A, A′ and B, the derivative formula and its limits, Corollaries C and D, the corrected properties and bounds, the thresholds) and found it right; C′ recomputed every number of those two documents independently at 40–50 digits, and A′ checked the 93 figures with five or more decimals against `results/`.

**What the members ran** (each declared its coverage):
- **A′:** the mp backend against an independent series reference (176 points, 9.3 × 10⁻³²) and the integer recurrence; about 3600 float probes (seams, random orders 0.01–60, s down to 10⁻³⁰⁰, orders to 10⁴); the t-scale measures against integration in x; the inversion on 9570 points; the documentation against `results/`; selected tests against the earlier commits. Not run: the fast tests (they could not be run in the reviewer's environment, and the reviewer did not try another way), the slow tests, the suite, the command line and the examples. Not read line by line: `verification.py`, `plotting.py`, the design documents outside the regime table.
- **B′:** the fast tests (155 passed, 57.9 s), the two examples, 976 float-against-mp probes, an independent centred-quadrature reference (45 digits, 5 points), the documentation against `results/`. Not run: the slow tests and the suite. Read in part: the design document, `cli.py`, `verification.py`.
- **C′:** every module, test and document; about 1500 probes against the mp backend and against independent quadratures of the defining integrals; the examples, `kl` and `values` commands; the test collection (155 fast, 7 slow). Not run: the fast tests, the slow tests and the suite. Read in part: `verification.py` (diffed against the review script), `plotting.py`.

Their probing was sampled, not exhaustive: an absence of findings in an area is not evidence of correctness there.

**Findings, merged by topic.**

| Topic | Ids | Finding | Outcome |
|---|---|---|---|
| unconditional value | B′-F1, A′-S1 | H_tot in double precision cancels near the diagonal and at large orders (1.55 × 10⁻⁵ for (1000, 1000.01)); `invert_D` then rejected the library's own D near s = 0 for adjacent orders from about 18 | **Fixed** (D39): mp value where the terms cancel by more than 100; `invert_D` tolerance 10⁻¹⁰. Tests `test_total_kl_near_diagonal_and_large_orders`, `test_recover_survival_accepts_own_values_near_zero` |
| past measure, large orders | C′-F1, A′-S2 | the algebraic-weight quadrature of E[ln U \| U < s] fails for large orders near the bulk: 6.7 × 10⁻⁷ for (500, 400, 450), ZeroDivisionError from order 750, nan from 1024 | **Fixed**: adaptive quadrature in v = ln(s/U) for orders above 60 (`special.lower_v_quadrature`). Now ≤ 1.4 × 10⁻¹⁴ for D̄ and 1.5 × 10⁻¹² for D̄′ (`extended_cases.csv`). Tests `test_past_large_orders_near_bulk`, `test_past_very_large_orders` |
| past measure near the diagonal | B′-F3, C′-F2, A′-N5 | the closed and covariance forms cancel as ε/d² at any order (up to 6.3 × 10⁻⁵ at order 3; 0.80 for (2, 2.000001) at s = 10⁻³⁰⁰) | **Fixed** (D34, D35): centred forms of D̄ and D̄′, also used wherever the closed form's cancellation factor exceeds 10³. Now ≤ 4.2 × 10⁻¹⁴ and 2.4 × 10⁻¹³. Test `test_past_near_diagonal` |
| D′ in the bulk | C′-F3, A′-N1 | the closed-form derivative lost about four digits in the bulk of large near-diagonal orders (1.1 × 10⁻⁸ for (1000, 999) at s = 990; 1.4 × 10⁻⁵ for (10000, 9999.7)) | **Fixed** (D36): the form with the smaller estimated rounding error. Now ≤ 6.6 × 10⁻¹⁴. Tests `test_D_prime_bulk_large_near_diagonal`, `test_D_prime_bulk_very_large_orders` |
| D′ just below s_asym | C′-F3 | the documented limit (1.7 × 10⁻¹⁰ for orders 45–60) peaks at s ≈ order as well; the test named "bulk" sampled far left of the bulk | **Fixed** (D37): the series from about 0.5 s_asym; now ≤ 7.6 × 10⁻¹¹. The test was renamed `test_large_order_D_prime_below_bulk` and a bulk test added. Test `test_D_prime_mid_range_below_s_asym` |
| k-versus-l near l/k = 1 | C′-F13, A′-N5, B′-N2 | the closed form cancels as ε/(l/k − 1)² (4.9 × 10⁻⁵ for (1.023, 0.929, 0.929011)) | **Fixed** (D38): centred form; now ≤ 1.7 × 10⁻¹⁴, and the grid maximum fell from 2.15 × 10⁻¹¹ to 2.5 × 10⁻¹³ (6.0 × 10⁻¹³ since D48, round 2). Test `test_D_kvl_near_one` |
| very small orders | C′-F13, A′-N4, B′-N2 | below the calibrated range the closed form at s ≤ 1 cancels as about 1/n | **Documented** (D43): limit "orders below about 0.01", with measured values in `numerics.md` §1 |
| parent hazards | B′-F2, C′-F4, C′-F10 | pdf/sf is nan once F̄ underflows (s/k > 745), so dH/dt and the record hazards were nan; at the lower end of the support pdf/sf returned 0 instead of the right limit | **Fixed** (D40): closed-form and log-space hazards. Tests `test_hazards_against_mp`, `test_hazards_far_tail_and_lower_end` |
| bounds at large s | C′-F5, A′-N2 | ln(λ_n/λ_m) cancels to about d/s; proved inequalities were reported as violated from s ≈ 10⁷; `hazard_ratio` likewise | **Fixed** (D41): scaled form, shared by the bounds and `hazard_ratio`. Tests `test_bounds_far_tail`, `test_hazard_ratio_far_tail` |
| provenance of figures | B′-F4, C′-F6, A′-S3 | no code wrote `results/calibration/`; `reproducibility.md` attributed the tables to the tests; several development figures had no code | **Fixed** (D42): `scripts/calibrate.py`, `scripts/dev_measurements.py` (64 rows, each with the document that quotes it); the remaining development observations are labelled "not rerun"; the provenance rule is restated in `methodology.md` and `decisions.md` |
| estimator wording | C′-F7 | the design document said that the lower end of the interval for F̄ maps to the upper end for H; the map p ↦ D(−k ln p) is increasing | **Fixed** in the design document and the resolution record (the code was right) |
| mp precision near the diagonal | B′-N1, A′-N3 | the mp closed forms lose digits as ε/d² (17 correct digits at dps = 30 for \|n − m\| = 10⁻¹²) | **Fixed**: 2⌈−log₁₀\|d\|⌉ guard digits. Tests `test_mp_precision_near_diagonal`, `test_mp_digits_very_near_diagonal` |
| mp t-scale functions | A′-S4 | a sequence of t raised TypeError; t outside the support raised TypeError or a different error than the float backend | **Fixed**: sequences are mapped; the float backend's support rule. Test `test_mp_t_scale_sequences_and_support` |
| edge cases | A′-N8, C′-F9, C′-F12 | an unknown backend name fell back to float; mp D′(∞) raised; NaN samples counted in N; `s_cap` refused roots just below it; the CLI printed a traceback for a domain error | **Fixed**. Tests `test_unknown_backend_and_mp_infinity`, `test_estimator_rejects_nan`, `test_invert_D_near_cap`, `test_cli_domain_error_exit_status` |
| tests | B′-N6, A′-N9 | the finite-difference check of D̄′ at s = 60 was vacuous; the sampler test only inverted the sampler's own map | **Fixed**: D̄′(60) against mp; the sampler against the integrated record density |
| orders as doubles | B′-N7, C′-F11 | orders, k, l and parameters are cast to double, so only t is exact in the mp backend; the README's 55-digit call printed 15 digits | **Documented** (D44); the README uses `mp.nstr` |
| stale or unclear statements | B′-N2, B′-N3, B′-N4, B′-N5, A′-N6, A′-N7, C′-F8, C′-F12 | orders "up to 200"; C6 described as a float inversion; the panel round promised before it existed; the past measure's s range; the series bound 2.2 × 10⁻¹⁶ (3.7 × 10⁻¹⁶ measured); C2's 8.69 × 10⁻³¹ (2.2 × 10⁻³¹ in this run); "with a fresh context"; the letter C for two roles; "§5" and "four readings" for §6 and five; an unmarked historical figure; `cdf_inv`; the two D_kvl maxima not reconciled | **Fixed** in the documents named |

## Panel review, round 2 (commit a21f001)

The same three members received the archive, a git bundle and the diff 25516a5..a21f001 (the round-1 fixes), with the same rules as in round 1. Each was asked to mark every one of its round-1 findings resolved or open, with evidence, to probe the new code for regressions (in particular the new fallbacks, thresholds and regime switches), and to run the fast tests if it could. Each member continued from its own round-1 review and did not see the others' reports. Ids: A′ numbered its findings B2-B1 … B2-N5, cited here as A′-R2-B1 … A′-R2-N5; B′ and C′ numbered theirs R2-S1 …, cited as B′-R2-… and C′-R2-….

| Member | Score | Verdict | Findings |
|---|---|---|---|
| A′ | 6/10 | changes requested | 1 blocker, 4 should, 5 nits |
| B′ | 8/10 | changes requested ("with them, this approves") | 2 should, 2 nits |
| C′ | 9/10 | changes requested | 2 should, 3 nits |

**Round-1 findings.**
- **B′:** all 11 resolved or documented.
- **C′:** all 13 resolved.
- **A′:** 10 of 13 resolved, plus two that were resolved with a residue.
  - A′-S1 was only partly resolved; see A′-R2-S1 below.
  - A′-N4 remains documented (D43).
  - A′-N5 was resolved for the past measure and for k-versus-l orders ≥ 1, but regressed for orders below 1 (A′-R2-S2).
  - A′-N2 was resolved beyond the bulk, with a residue inside it (A′-R2-N2).
  - A′-S4 was resolved, but its fix caused A′-R2-B1.

**What the members ran** (each declared its coverage):
- **A′:** about 1700 D and D′ points, 740 past-measure points, 3000 k-versus-l points, the 9570-point inversion grid and 117 bound points, all against mp; the t-scale measures against integration in x; `scripts/calibrate.py --skip-timing` and `scripts/dev_measurements.py` into scratch folders. The calibration files were reproduced bit for bit; 61 of the 64 development rows agreed to 10⁻⁶, and the other three are timings. In-memory trials of its proposed fixes.
  - **Not run:** the tests, which could not be run in its environment in round 1; it did not try another way. Also the suite, the examples, the figures and the HTML edition.
  - **Not read in full:** the design-document diffs, `build_docs_html.py` and `plotting.py`.
- **B′:** the fast tests at a21f001 (**232 passed, 7 deselected, 72.8 s**); the two examples and the `kl` command; about 1000 float-against-mp points on the changed regimes; mp guard digits; parent hazards at the support ends; the bounds to t = 10¹².
  - **Not run:** the slow tests, the suite, the two scripts, the figures and the HTML edition.
  - **Read only by grep:** api.md, reproducibility.md, verification.md, methodology.md and the design documents.
- **C′:** the fast tests at a21f001 (**232 passed, 7 deselected, 38.4 s**; collection 239 = 232 fast + 7 slow). `scripts/calibrate.py --skip-timing` (34–41 s; the four files byte-identical) and `scripts/dev_measurements.py` (61 of 64 rows equal; the other three are timings). `scripts/build_docs_html.py` (13 documents, 110 internal links, 0 dead). The examples and the `kl` command. About 3500 probes against mp and against independent quadratures, including the round-1 code in a separate process for comparison.
  - **Not run:** the slow tests, the suite and the figures.

As in round 1, the probing was sampled: an absence of findings in an area is not evidence of correctness there.

**Findings, merged by topic.**

| Topic | Ids | Finding | Outcome |
|---|---|---|---|
| keyword calls of the t-scale measures | A′-R2-B1, B′-R2-S1 | the wrapper added for mp sequences (A′-S4) took t as the last positional argument, so keyword calls and a positional `backend` raised TypeError; the first line of the README quick start failed | **Fixed**: the wrapper binds the function's own signature. Tests `test_call_forms_keyword_and_positional_backend`, `test_all_t_scale_measures_by_keyword`, `test_k_vs_l_kl_by_keyword` |
| k-versus-l, orders below 1 at small s | B′-R2-S2, A′-R2-S2 | the centred form's quadrature missed the scales between v ~ s and v ~ 1 for n < 1 (1.9 × 10⁻⁶ at n = 0.5, up to 0.3 at n = 0.05, s ≤ 10⁻¹⁰) | **Fixed** (D45): the z = ln v scale; now ≤ 4.2 × 10⁻¹³ for orders 0.05–0.9 at s from 10⁻³⁰⁰ to 10⁻⁹ (`extended_cases.csv`). Tests `test_D_kvl_fractional_orders_tiny_s`, `test_D_kvl_near_one` (now also at s = 10⁻¹⁰⁰, 10⁻¹², 10⁻¹⁰) |
| small-s closed form of D | B′-R2-N1 | the fixed switch \|d\| < 0.25 left a closed-form cancellation of about 7 × 10⁵ at orders 55–60 (1.1 × 10⁻¹⁰) | **Fixed** (D46): switch by cancellation factor. Test `test_small_s_closed_form_cancellation_switch` |
| derivative at the lower end of the support | B′-R2-N2, A′-R2-N3 | dH/dt and the record hazards at t = lower are products of right limits, nan where the product is 0 · ∞ | **Documented** (D47, api.md) |
| inversion next to s = 0 | A′-R2-S1 | with H_tot exact and D(0+) rounded, brentq from 0 failed to converge at 21 of 9570 grid points | **Fixed** (D49): bracket from 10⁻³⁰⁰. Test `test_invert_D_adjacent_and_nearby_orders_grid` |
| cost of the centred forms | A′-R2-S4, C′-R2-N3 | the documents said that only near-diagonal and large-order cases pay for them; adjacent integer orders pay too, and the k-versus-l measure used the quadrature at l/k = 1.2 | **Fixed**: the k-versus-l measure switches by cancellation factor (D48); the past measure's onsets and costs are documented (D34, numerics §1). A higher threshold for the past measure was measured and not adopted (D34). Test `test_D_kvl_moderate_ratio_stays_on_closed_form` |
| past measure at extreme order ratios | A′-R2-N1 | the centred form overflowed where D̄ > 709 (inf and nan for (1, 1000) at s = 10⁻³⁰⁰) | **Fixed** (D50). Test `test_D_past_extreme_order_ratio_no_overflow` |
| log hazard ratios of the bounds | A′-R2-N2 | ln(h_n/h_m) lost digits in the bulk of large near-diagonal orders (1.9 × 10⁻¹⁰ in the bound at (1000, 999, 999)) | **Fixed** (D51). Fixing it also showed the same loss in ln(ρ_n/ρ_m) at small s (3.1 × 10⁻¹⁰ at (60, 59, 10⁻³⁰⁰)) and beyond the bulk for very near-diagonal orders; both forms now ≤ 3.3 × 10⁻¹³. Test `test_log_hazard_ratios_without_cancellation` |
| large orders paired with an order ≤ 1 at small s | C′-R2-N1 | the large-order quadrature missed the scales between v ~ s and v ~ 1 (D wrong by 0.30 at (0.05, 65, 10⁻¹²)); since D36, D′ inherited the error | **Fixed** (D52): geometric break points. Test `test_large_order_partner_of_small_order_tiny_s`; calibration group in `extended_cases.csv` (≤ 4.5 × 10⁻¹³) |
| test counts | A′-R2-S3, C′-R2-N2 | the README count was stale, and no test result was recorded for a21f001 | **Fixed**: the README refers to this record; the counts are below |
| scripts | A′-R2-N4, C′-R2-N4 | pandas was declared nowhere; the `calibrate.py` docstring said 10 minutes; the documents quoted 277 s for the suite while the committed log says 258.5 s | **Fixed**: the `calibration` extra and the environment table; the docstring; the suite's run time is quoted from its log |
| design document | C′-R2-N5 | the regime table still described the pre-panel rules | **Fixed**: rows updated; `numerics.md` is named as the authoritative description |
| wording | A′-R2-N5 | two phrases described the tooling rather than the work | **Fixed** |

**Test runs.**
- **At a21f001:** 239 tests collected (232 fast, 7 slow). B′ and C′ each ran the fast set: 232 passed. The maintainer's own run at a21f001 could not be run in the maintainer's environment without the user's approval.
- **After the round-2 fixes** (maintainer, commit 5877202 plus the test change below): 10 test functions were added for the round-2 findings, most of them parametrised; 284 tests are collected (277 fast, 7 slow).
  - The first fast run stopped at one failure. `test_recover_survival_accepts_own_values_near_zero[18-17-1-1.0]` asserted s = 0, but the inversion now returns a point of the region where D is flat to rounding (s = 1.0128 for a true s = 1; decision D49, "Consequence for flat D"). The test was restated to its purpose: no error, D(s) = h to 10⁻¹³, and the conditioning warning.
  - Fast set: **277 passed** in 106.7 s. Slow set: **7 passed** in 428.6 s.
  - Verification suite: 249 rows in 260.5 s; 0 mismatches against the review's 241-row table on the deterministic rows; `results/verification_results.csv` byte-identical to the file of a21f001.
  - Examples run; the five figures regenerate byte-identically.

## Proof review of theory.md §11 (2026-12-02)

**Scope.** Propositions B′ (R5) and E (R6), which the applications design marks "derived here", and the statements R1–R4 and R7–R10, before any case study was scored on them (acceptance item M2 of `docs/designs/applications_design.md`).

**Reviewer.** Reviewer L, independent of the author and of the earlier design reviewers; read-only (the section and the full `theory.md`), no code run.

**Verdict.** accept with minor revisions. No proof step is wrong; two steps of Proposition E had gaps; references, definitions and status labels were missing in places.

| Item | Assessment |
|---|---|
| R5 step 1 (reversed hazard strictly decreasing) | correct |
| R5 step 2 (centred form and finiteness) | correct with a gap |
| R5 step 3 (dispersive order) | correct |
| R5 step 4 (Chebyshev covariance; boundedness of B; integrability) | correct |
| R5 step 5 (both limits) | correct |
| Prop. E step 1 (survival function of the jth largest claim) | correct |
| Prop. E step 2 (V_j given X_(j) > t has the law of G_j given G_j < mu(t)) | correct with a gap |
| Prop. E step 3 (invariance / injectivity) | correct with a gap |
| Prop. E step 4 (Poisson-process representation and simulation) | correct |
| Prop. E closing statement (retention measure of treaties r and r') | correct |
| Section 11.1 (R1) | correct |
| Section 11.2 (R2) | correct |
| Section 11.3 (R3 coverage and counterexample) | correct |
| Section 11.4 (R4 orientation table) | correct |
| Section 11.7 (R7 ECOMOR oracle) | correct |
| Section 11.8 (R8 inequality and the three units) | correct |
| Section 11.9 (R9 variance ratio) | correct |
| Section 11.10 (R10 definition and numbers) | correct |

| Finding | Severity | Location | Issue (summary) | Resolution |
|---|---|---|---|---|
| F1 | should-fix | 11.6, Proposition E, steps 1-2 | the law of V_j was read off the survival function alone | **Applied.** Step 1 is now the Poisson-process representation; step 2 derives {V_j < μ} ⊆ {X₍ⱼ₎ > t} ⊆ {V_j ≤ μ} and P(V_j = μ) = 0; the "interior of the support" restriction is gone. |
| F2 | should-fix | 11.6, Proposition E, step 3 | injectivity argued from F-mass without absolute continuity of the order-statistic laws | **Applied.** Step 3 gives the density of X₍ⱼ₎ with respect to dF and the countable F-null intervals of constancy of F̄. |
| F3 | should-fix | 11.2 (R2) and 11.7 (R7) | R2 and R7 marked classical without a reference | **Applied.** R2 cites Rényi (1962) and Arnold, Balakrishnan and Nagaraja (1998); R7 cites Thépaut (1950) for the treaty and gives the one-line memorylessness proof (citations confirmed by a literature search on 2026-12-02). |
| F4 | nit | 11.5, statement and steps 2 and 4 | n, m > 0 not stated; finiteness of E X_b and E φ(Y) not fully justified | **Applied.** n, m > 0 stated; E|X_b| < ∞ and E|φ(Y)| < ∞ justified. |
| F5 | nit | 11.6, closing table remark | the limit remark mixed index pairs and treaty labels | **Applied.** The remark names H_tot(r + 1, r′ + 1) for each row and the three limits. |
| F6 | nit | 11.1 (R1), first sentence | joint-law statement attributed to the 1976 paper | **Applied.** The 1976 paper is cited for the definition and marginal laws, the book for the joint-law statement. |
| F7 | nit | 11.8 (R8) | p_n, p_m undefined; fixed R not stated; "s known" too strong | **Applied.** p_a defined; R fixed in advance; the "s known" sentence replaced. |
| F8 | nit | 11.10 (R10) | radius not defined; one- or two-sided unclear; conditioning probabilities undefined | **Applied.** r_ε defined; the (2, 1) example is one- and two-sided (D_{1,2}(5.802) = 0.0094, recomputed); the conditioning probabilities defined; H_tot(50, 51) = 0.010033 stated (recomputed). |
| F9 | nit | 11.3 (R3) and section preamble | "exact" for a conservative interval; missing status labels; the preamble anticipated the review | **Applied.** "Exact (conservative)" with Garwood (1936); status labels on R4, R6 and R10; the preamble states the outcome of this review. |
| F10 | nit | 11.9 (R9) | efficiency restoration shown for k = 1 only | **Applied.** The general-k sentence (checked by hand: Var(ŝ) ≈ k(1 − p)/R at N = Rk/p) and "equal expected numbers of observations". |

**Checks after the revision.** The numbers quoted in the new text were recomputed with the library: D_{1,2}(5.802015) = 0.00938, H_tot(50, 51) = 0.010033, H_tot(51, 50) = 0.009967, and H_tot(2, 3), H_tot(3, 4), H_tot(6, 7) = 0.270363, 0.175828, 0.085642, equal to the retention measures at μ = 50 for treaties (1, 2), (2, 3), (5, 6).
