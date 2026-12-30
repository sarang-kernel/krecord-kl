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
| S5 | should | **Regression from the S2 fix.** Wherever D > 50, the large-order path fell back to the closed form, whose conditional log-mean E[ln U \| U > s] used a fixed 80-node Gauss–Laguerre rule. The largest node is 296.97. For n ≫ m with n above about 220, the n-weighted mass lies beyond that node, and D was silently wrong: 2.7 × 10⁻² for (300, 1) at s = 2.5, 0.52 for (500, 2), and 1.2 (120 %) for (1000, 1). The unchanged D′ bulk path had the same root cause: 4.8 × 10⁻⁴ for (300, 299) at s = 20, where D′ is about 10⁻¹²⁶. | **Fixed at the root:** `special.cond_log_mean_upper` uses adaptive quadrature on the same weight for a > 60 (`GL_MAX_ORDER_SPECIAL`). Both fallbacks build the closed form on the adaptive log-mean μ, which `_quad_moments` has already computed (`divergence._D_closed_from_mu`). Tests: (300, 1) and (500, 2) added to `test_large_orders` at s ∈ {2.5, 10, 30}; new tests `test_large_order_closed_form_fallback` and `test_large_order_D_prime_bulk` (renamed `test_large_order_D_prime_below_bulk` in a21f001). Nine of the ten new cases fail on 4ec00e5. After the fix, the worst relative error over 15 large-order pairs × 10 values of s (10⁻⁶ to 1.01 s_asym) is 6.4 × 10⁻¹⁴ for D and 1.3 × 10⁻¹² for D′. |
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
| k-versus-l near l/k = 1 | C′-F13, A′-N5, B′-N2 | the closed form cancels as ε/(l/k − 1)² (4.9 × 10⁻⁵ for (1.023, 0.929, 0.929011)) | **Fixed** (D38): centred form; now ≤ 1.7 × 10⁻¹⁴ at the reviewer's points (at worst 2.9 × 10⁻¹⁴ over the l/k-near-1 cases of `extended_cases.csv`, `docs/numerics.md` §1), and the grid maximum fell from 2.15 × 10⁻¹¹ to 2.5 × 10⁻¹³ (6.0 × 10⁻¹³ since D48, round 2). Test `test_D_kvl_near_one` |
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
| F4 | nit | 11.5, statement and steps 2 and 4 | n, m > 0 not stated; finiteness of E X_b and E φ(Y) not fully justified | **Applied.** n, m > 0 stated; E\|X_b\| < ∞ and E\|φ(Y)\| < ∞ justified. |
| F5 | nit | 11.6, closing table remark | the limit remark mixed index pairs and treaty labels | **Applied.** The remark names H_tot(r + 1, r′ + 1) for each row and the three limits. |
| F6 | nit | 11.1 (R1), first sentence | joint-law statement attributed to the 1976 paper | **Applied.** The 1976 paper is cited for the definition and marginal laws, the book for the joint-law statement. |
| F7 | nit | 11.8 (R8) | p_n, p_m undefined; fixed R not stated; "s known" too strong | **Applied.** p_a defined; R fixed in advance; the "s known" sentence replaced. |
| F8 | nit | 11.10 (R10) | radius not defined; one- or two-sided unclear; conditioning probabilities undefined | **Applied.** r_ε defined; the (2, 1) example is one- and two-sided (D_{1,2}(5.802) = 0.0094, recomputed); the conditioning probabilities defined; H_tot(50, 51) = 0.010033 stated (recomputed). |
| F9 | nit | 11.3 (R3) and section preamble | "exact" for a conservative interval; missing status labels; the preamble anticipated the review | **Applied.** "Exact (conservative)" with Garwood (1936); status labels on R4, R6 and R10; the preamble states the outcome of this review. |
| F10 | nit | 11.9 (R9) | efficiency restoration shown for k = 1 only | **Applied.** The general-k sentence (checked by hand: Var(ŝ) ≈ k(1 − p)/R at N = Rk/p) and "equal expected numbers of observations". |

**Checks after the revision.** The numbers quoted in the new text were recomputed with the library: D_{1,2}(5.802015) = 0.00938, H_tot(50, 51) = 0.010033, H_tot(51, 50) = 0.009967, and H_tot(2, 3), H_tot(3, 4), H_tot(6, 7) = 0.270363, 0.175828, 0.085642, equal to the retention measures at μ = 50 for treaties (1, 2), (2, 3), (5, 6).

## Council review of the revision, round 1 (2026-12-02, commit 8a8e351)

Three reviewers, M, N and O, read the corrected and revised manuscripts, the toolkit code and its documentation, with the results of the case studies, independently. Reviewer M also executed the library and toolkit code; reviewers N and O checked numbers with their own independent code.

| Reviewer | Verdict | Score (of 10) | Blockers | Should-fix | Nits |
|---|---|---|---|---|---|
| M | CHANGES | 6 | 2 | 12 | 13 |
| N | CHANGES | 7 | 2 | 11 | 11 |
| O | CHANGES | 6 | 1 | 15 | 6 |

The three reviewers agreed on the two blockers: the n < m clause of Proposition 5.4 was false (M1, N1, O1), and the T3/ML rows of the reliability designs table measured failed optimisations (M2, N2; O8 reported the same rows as undercoverage). Both are fixed. Decisions D62–D68 record the rules adopted; the case studies were rerun from commit 336e052.

| Id | Severity | Finding | Disposition |
|---|---|---|---|
| M1 | blocker | The clause 'for n<m the same holds with both inequalities reversed' is false. | **Applied.** Proposition 5.4 corrected: for n < m, H_tot ≤ ln[f_n/f_m] iff s ≤ e^{ψ(n)}; the generator asserts both directions on either side of e^{ψ(n)} for three pairs. |
| M2 | blocker | The T3/ML rows of the designs table (relative RMSE 0.6873 and 0.5165, coverage 0.778 and 0.74) measure failed optimisations, not the record likelihood with survivor co… | **Applied** (D63, D64). Several starts with a Nelder–Mead polish and a Newton finish; failed fits counted and excluded (none failed in the full runs). Recomputed at 336e052, Weibull truth, t = 1.0: relative RMSE 0.524 and 0.117, coverage 0.938 and 0.948 for 5 and 50 sequences. The report's decision text is now computed from the table and states that the analytic rows are optimistic at 5 sequences and that the Weibull likelihood undercovers when misspecified (0.53, lognormal truth, 50 sequences). |
| M3 | should | 'It is also the radius in the other direction, since D_{1,2}(5.802)=0.0094<epsilon' contradicts Definition 7.5 and the uniqueness statement in the same paragraph. | **Applied.** Definition 7.5 adds the two-sided radius; the text gives ρ_ε(1, 2) and shows that ρ_ε(2, 1) is the two-sided radius. |
| M4 | should | 'A single series therefore contains few records, and tests built on them have little power (Section 9.2)' is stronger than what Section 9.2 reports. | **Applied.** The sentence now says that tests built on record counts alone have little power and that record trend tests are less powerful than a rank test; the power paragraph gives an intermediate trend. |
| M5 | should | The protocol says the gate uses permutation p-values. | **Applied.** Protocol (4) states the permutation size and the normal nulls for series longer than 500. |
| M6 | should | 'the yearly counts are over-dispersed' holds only at the reporting thresholds, not at the levels the analysis uses. | **Applied.** Over-dispersion is reported at the reporting thresholds only, with the Holm-adjusted p-value; not rejected at the retention levels. |
| M7 | should | The contribution list claims 'a new bound in terms of the hazard ratio alone', and the t-scale derivative identity of Proposition 4.2 carries no attribution; | **Applied.** "New" removed; the derivative identity attributed to the general setting of Ebrahimi and Kirmani. |
| M8 | should | 'a data-free divergence between the retentions of ECOMOR treaties' (abstract and contribution list) is inaccurate. | **Applied.** The abstract and contribution list say the divergence depends on the portfolio only through the expected number of claims above the threshold. |
| M9 | should | The matched-parent numbers (B1 lives 0.317, 0.362, 0.288; | **Applied.** The shapes are stated as illustrative (Weibull c = 2, lognormal σ = 1, gamma a = 2). This disposition first said that the fitted Weibull's B1 life stood beside them, which the text did not yet contain; it was added in round 2 (O3). |
| M10 | should | The rule 'every number comes from code' is not met, and the checker cannot detect it. | **Partly applied.** Computed counts and analysis settings that the code fixes are generated or asserted; the checker still finds decimals only (REVISION_NOTES §3). Extending it to all integers is left open. |
| M11 | should | In the Gumbel branch of _gev_nll_grad (/xi/<1e-6) the xi-component of the gradient has the wrong sign, which disables the documented second start of the GEV fit. | **Applied.** Sign corrected; `test_gev_gradient_matches_finite_difference_near_gumbel_limit`. |
| M12 | should | _converged accepts points far from the maximum: its tolerance max/grad/ < 1e-3 (1+/loglik/) grows with the sample and depends on the unit of the data. | **Applied** (D62). Newton decrement below 10⁻⁶ with −H positive definite; `test_convergence_rule_is_scale_free`. |
| M13 | should | 'Raw observations are never written to a CSV' does not hold for figures/ecdf_fits.csv: its grid and ecdf columns determine all 63 strengths exactly. | **Applied** (D66). ECDF on a 0.1 grid; the guarantee reworded to "no verbatim copy". |
| M14 | should | replicates_lower_bound fails at both ends of its domain with an error about arguments the caller did not pass. | **Applied.** `replicates_lower_bound` and `binary_kl` handle s = 0 and underflow at large s; `test_replicates_at_the_ends_of_the_coordinate_scale`, `test_binary_kl_boundaries`. |
| M15 | nit | The description of the regimes omits one branch, and the regime map does not 'call the library's own branch rules'. | **Applied.** Section 8 and `docs/diagrams.md` describe five regimes, including adaptive quadrature for orders above 60 at every s below s_asym; the map is said to repeat the library's rules with its constants. |
| M16 | nit | docs/diagrams.md says 3 of the 301 Arb rows overflow in the float backend; | **Applied.** `docs/diagrams.md`: 273 of 276 rows drawn; 3 Corollary D bounds beyond the double range. |
| M17 | nit | 'Holm-adjusted p=0.0004 for both tests' is the floor of the procedure, not an estimate. | **Applied.** p-values at the permutation floor are written as bounds (p ≤ floor). |
| M18 | nit | 'The gate applied to the standardized residuals does not reject' omits that G2 is borderline and that the permutation null ignores the fitted parameters. | **Applied.** The Venice text gives the raw G2 p-values of the residual gate and says the residual tests are approximate because the parameters are estimated. |
| M19 | nit | The records-only standard error 0.65 is an observed-information value from 6 records and understates the uncertainty. | **Applied.** The records-only standard error is marked approximate (observed information). |
| M20 | nit | Three statements of the expansion are not proved as written. | **Applied.** Proposition 4.3: coefficients are polynomials; Watson's lemma named; the series "in general divergent", with the reason. |
| M21 | nit | 'For every continuous F' is wider than the definitions support, and the hazard-ratio forms of the corrected manuscript lack the condition that the revision has. | **Applied.** Revised: the dF reading is stated where H is defined. Corrected: hypotheses added to Bounds 1 and 2 (CHANGES row 71). |
| M22 | nit | 'V_j=T(X_(j))=G_j' is written as a pathwise identity, but G_j is introduced as the partial sums of independent exponentials. | **Applied.** Theorem 6.1(i) states the construction and an equality in joint law. |
| M23 | nit | Proposition 7.4 has no proof; | **Applied.** Proof of Proposition 7.4 added; Proposition 7.6(c) reworded; REVISION_NOTES numbering corrected. |
| M24 | nit | Two loose sentences. | **Applied.** Conditioning sentence; the list of routes checked; the read-back described as a round trip of reference values. |
| M25 | nit | Citation and formatting details. | **Applied.** Venice series cited to evd `venice2`; Thapliyal and Taneja moved to order statistics; both limits of the ξ interval to three decimals. |
| M26 | nit | The heavy-tail rule switches on the point estimate, and the gate table repeats the family verdict on every row. | **Declined for now.** The manuscript quotes only medians, so it is unaffected; suppressing the SD when the upper ξ limit reaches 0.5, and a per-test verdict column in `gates.csv`, are left as follow-ups. |
| M27 | nit | Smaller points in the toolkit and the reports. | **Partly applied.** Non-finite t rejected; the decision text gives u from the sample and from the fitted Weibull; the repetitions per cell are stated. The two tie conventions at t are documented but not unified. |
| N1 | blocker | The n<m clause of Proposition 5.4 is false. | **Applied** (as M1). |
| N2 | blocker | The T3/ML rows of the reliability case study are wrong. | **Applied** (as M2). |
| N3 | should | In the Gumbel branch, the analytic gradient of the GEV negative log-likelihood with respect to xi has the wrong sign. | **Applied** (as M11). |
| N4 | should | The convergence rule max/dl/dtheta/ < 1e-3(1+/l/) works on the natural parameter scale, so its strictness depends on the units of the data. | **Applied** (as M12). Excluded bootstrap refits are reported where they occur (Venice J = 1 and J = 3). |
| N5 | should | 'It is also the radius in the other direction, since D_{1,2}(5.802) = 0.0094 < epsilon' is false under the paper's own definition of rho_epsilon. | **Applied** (as M3). |
| N6 | should | Attribution: the derivative identity D' = h_n[D - (rho-1-ln rho)] (t-form H' = lambda_{n,k}[H - (rho-1-ln rho)]) is the record-case form of the standard identity K'(t)… | **Applied** (as M7). |
| N7 | should | Citation: 'the sea level at Venice, 1887-2011 (Smith 1986; | **Applied** (as M25). |
| N8 | should | The protocol overstates what the gate tests and how. | **Applied.** Protocol (4) says the gate tests a monotone trend and lag-1 rank dependence, and where it does not apply. |
| N9 | should | 'The yearly counts are over-dispersed' reads as a rejection of the Poisson model behind Theorem 6.1. | **Applied** (as M6). |
| N10 | should | The output guard never checks a column with fewer than 20 finite values (min_rows=20). | **Partly applied** (D65). Columns from 5 values are checked; `test_guard_refuses_a_short_column_of_record_values`. Declared transforms (excesses over thresholds) are not added; the documentation states the limit. |
| N11 | should | 'The Python package krecord-kl (version 1.0.0) computes every quantity in this paper': version 1.0.0 is the earlier library without krecord_kl.apps. | **Applied** (D67). The availability statement names the commit of the case runs. |
| N12 | should | 'Record-breaking designs pay off only when F is wanted at several loads' is not supported by any computation: only single loads were compared. | **Applied.** "May pay off when F is wanted at several loads, which was not assessed"; no multi-load computation was added. |
| N13 | should | Corrected manuscript: 'For every continuous F ... | **Applied** (as M21, corrected manuscript). |
| N14 | nit | 'V_j = T(X_(j)) = G_j on {N>=j} = {G_j<nu}, up to a null event' asserts an almost-sure identity between variables on different probability spaces, since G_j is defined… | **Applied** (as M22). |
| N15 | nit | Small imprecisions in the theory: (a) the c_j are polynomials in n and d, not merely rational functions; | **Applied** (as M20). |
| N16 | nit | 'Holm-adjusted p = 0.0004 for both tests' presents the resolution floor of the permutation test (2 x 2/(9999+1)) as an exact p-value. | **Applied** (as M17). |
| N17 | nit | Figure 4d draws crosses for cells that are short by more than 3 SE, but the caption says crosses 'mark the cells designed to fail'. | **Applied.** The Figure 4 caption says that crosses mark cells more than three standard errors below 0.95; the text names the designed cells. |
| N18 | nit | Some numbers in the text are not generated or asserted, because the checker's regex finds only decimals. | **Partly applied** (as M10). |
| N19 | nit | The numerics paragraph says that for s <= 1 the closed form or centred Gauss-Legendre is used. | **Applied** (as M15). |
| N20 | nit | 'Reading the examples of Section 3 back through Theorem 5.1': the read-back uses tests/data/appendix_a_values.csv (the submitted paper's examples) plus a coordinate-on… | **Applied** (as M24). |
| N21 | nit | Citations: Thapliyal and Taneja (2015) is on order statistics but is cited among entropies of records. | **Applied.** Thapliyal and Taneja moved; Arnold, Balakrishnan and Nagaraja (1998) cited for general k. |
| N22 | nit | Wording: 'u ... | **Applied.** "Expected number"; the abstract says non-increasing in t. |
| N23 | nit | Toolkit edge cases: (a) gate() on a series of length 3 raises from G2 (which needs N >= 4) instead of omitting G2 with a note, as it does for all-tied times. | **Applied.** `gate` omits G2 below 4 values; `coord_from_counts` requires integer k; `test_gate_omits_g2_for_very_short_series`, `test_coordinate_inputs_are_checked`. |
| N24 | nit | Corrected manuscript: the proof sketch of Proposition 2.2 justifies the strict 'Cov(g'(A),B) > 0' by 'non-decreasing ... | **Applied.** Corrected Proposition 2.2 proof (strict tangent inequality, citations) and Property 3(a) (CHANGES rows 70, 72). |
| O1 | blocker | For n<m the proposition says the equivalence holds 'with both inequalities reversed'. | **Applied** (as M1). |
| O2 | should | 'It is also the radius in the other direction, since D_{1,2}(radius)=0.0094<eps' is false as written. | **Applied** (as M3). |
| O3 | should | Section 6 and Fig. | **Applied** (as M9). |
| O4 | should | The text says the gate 'rejects for both portfolios' and that 'the yearly counts are over-dispersed'. | **Applied** (as M6). |
| O5 | should | 'Holm-adjusted p=0.0004 for both tests' (the rejected climate series) is the resolution floor of a 9999-permutation test, not an estimate: the smallest attainable two-… | **Applied** (as M17). |
| O6 | should | 'The gate applied to the standardized residuals does not reject' (Venice) is true only after Holm: G2 raw p=0.0428/0.035/0.0346 for J=1/2/3 (adjusted 0.0856/0.070/0.06… | **Applied** (as M18). |
| O7 | should | 'Only 3 of 53 cells fell short ... | **Applied.** The coverage sentence says no shortfall of more than three standard errors was detectable at the stated repetitions, and names the designed cells. |
| O8 | should | In a well-specified Weibull simulation the records-only maximum-likelihood interval for F(t) (T3/ML) covers 0.778 at R=5 and 0.74 at R=50 (500 simulated experiments) i… | **Applied through M2.** With the Weibull as truth the recomputed coverage is 0.938 to 0.948; the remaining undercoverage (0.53) is under the misspecified lognormal truth, and the report says so. |
| O9 | should | The xi component of the analytic gradient in the Gumbel-limit branch has the wrong sign. | **Applied** (as M11). |
| O10 | should | The convergence rule max/grad/ < 1e-3(1+/ll/) uses a numerical gradient in the raw parameters (mu, ln sigma, xi) and is not invariant to the units of the data. | **Applied** (as M12). |
| O11 | should | replicates_lower_bound/binary_kl raise ValueError at s=0 (p_n=p_m=1, and binary_kl requires 0<c<1) and whenever gammaincc underflows to 0 for the smaller order (s of a… | **Applied** (as M14). |
| O12 | should | 'A further suite of 249 checks in 24 groups compares the formulas of Sections 3-5 with direct numerical integration at 30 digits and with simulation' counts every row… | **Applied** (D68). The sentence is removed from the paper. |
| O13 | should | The raw-data guard is an exact-equality tripwire with min_rows=20: tables of fewer than 20 rows are never checked and free-text sections are unguarded. | **Partly applied** (as M13, N10). Free text is not guarded; the documentation says so. |
| O14 | should | (a) The abstract/introduction say D is 'strictly decreasing in t', whereas Theorem B gives non-increasing in t (strict only where F-bar is strictly decreasing). | **Applied.** (a) non-increasing in t; (b) real values limited to Sections 3–5. |
| O15 | should | docs/diagrams.md says '3 of the 301 rows overflow in the float backend and are not drawn', while the manuscript reports 2 rows with no float verdict (301-299) plus the… | **Applied** (as M16). |
| O16 | should | Fig. | **Applied** (as N17); `revision_numbers.py` asserts which cells fall short. |
| O17 | nit | 'Reading the examples of Section 3 back through Theorem C recovered F-bar(t) with a largest relative error of 1.4e-12' is a numerical round trip of the library's own r… | **Applied** (as M24). |
| O18 | nit | SplicedGPD._cum returns NaN for xi<0 beyond the finite end point u-sigma/xi (log1p of a value <= -1) instead of +inf; | **Applied.** The spliced GPD returns +∞ beyond its end point; `test_spliced_gpd_cumulative_hazard_beyond_end_point_is_infinite`. |
| O19 | nit | (a) quantile_from_sample loops up to 1e8 iterations for extreme q. | **Declined for now.** (a) and (b) concern inputs the case studies do not reach; (c) failure counts are reported where refits fail (Venice). Left as follow-ups. |
| O20 | nit | accuracy_map's 'worst error' skips rows with a blank rel_error (if r['rel_error'].strip()), so a row with no error value cannot lower the stated bound; | **Applied.** `make_diagrams.py` raises on an unknown status and on blank calibration cells outside the cases `calibrate.py` leaves blank by design. |
| O21 | nit | Citation accuracy: (a) Venice 1887-2011 is cited to Smith (1986) and Coles (2001), whose analyses used the 1931-1981 record; | **Applied.** (a), (b) as M25; (c) the web-search basis of the Shakil et al. entry is stated in CHANGES row 64; (d) the text says the thresholds were fixed before the fits. |
| O22 | nit | Corrected manuscript: formulas checked and correct (Property 3 with hazard rates, (2.5) with c(t)=s^{n-m}Gamma(m;s)/Gamma(n;s), Bound 1/2 and (5.5), Prop 2.1/2.2/Cor 2… | **Applied** (as N13, N24, plus "non-increasing" in the corrected abstract). The Zahedi and Shakil citation is left as the authors wrote it (CHANGES, items not applied). |

## Council review of the revision, round 2 (2026-12-02, commit 6be8d47)

The same three reviewers received the dispositions above, the diff from 8a8e351 and the revised files, and checked each round-1 finding. Reviewer M executed the library and toolkit code (the library core of commit 0109696, with synthetic Venice-like samples); reviewers N and O checked numbers with their own code. All three worked read-only and none rendered the PDF pages.

| Reviewer | Verdict | Score (of 10) | Round-1 findings open | New findings |
|---|---|---|---|---|
| M | APPROVE | 8 | M10, M11, M23 partly; M26 by agreement | M28–M32 |
| N | APPROVE | 9 | N10, N18 partly | N25–N28 |
| O | CHANGES | 8 | O3, O6, O10, O11, O19, O21 partly | O23, O24 |

Three findings were should-fix: the finite-difference steps of the convergence rule were proportional to |θᵢ|, so the rule and the standard errors depended on a shift of origin and on tiny raw parameters (O10, M29); the second GEV start did not move from the Gumbel point (M11); and the Venice bootstrap "failures" were optimiser failures caused by scipy's start (M28). All three are fixed (D69–D71), and the four case studies were rerun. No Venice refit fails now; with the failed refits included, the 100-year interval of the J = 1 trend model widens from 26.9 to 27.7 cm, so their exclusion had narrowed it, as N27 expected.

| Id | Severity | Finding (summary) | Disposition |
|---|---|---|---|
| O10 | should | Finite-difference steps 10⁻⁴·max(\|θᵢ\|, 10⁻²) in the raw parameters: a Gumbel location near 0 at a large scale gives no covariance, a tiny Weibull scale or exponential rate is flagged as not converged, the GEV ξξ-curvature near ξ = 0 is rounding noise. | **Applied** (D69). Curvature-scaled steps (`fitting._steps`) and log1p likelihoods; `test_convergence_and_standard_errors_do_not_depend_on_location_or_units`, `test_gev_curvature_is_smooth_through_the_gumbel_limit` (50-digit reference at ξ = 0, 10⁻⁹, 10⁻⁷, 10⁻⁵). |
| M29 | should | The rule is invariant to a change of unit but not to a shift of origin; data at a high level fail every fit. | **Applied** (as O10). The test includes shifts up to 10⁶ at scale 2 × 10⁵ and the reviewer's three cases. |
| M11 | should | The second GEV start, at ξ = 0, is a no-op, and the rule certifies the Gumbel point. | **Applied** (D70). Starts at ξ = ±0.05; `test_gev_second_start_leaves_the_gumbel_point`. |
| M28 | should | The 12 and 7 failed Venice refits are failures of scipy's start, not samples without a maximum; excluding them is not neutral. | **Applied** (D71). Start from the toolkit's GEV fit of the maxima, scipy as fallback; `test_rlargest_refits_converge_from_the_toolkit_start`. No refit fails in the rerun; the 5 % rule of `coord_from_fit` is applied to the Venice rows. |
| M10 | nit | Three typed settings unasserted or asserted against prose. | **Applied.** The generator reads the permutation and bootstrap sizes from `cs2_climate.NPERM` and `VENICE_B` and the normal-null length from `checks._LONG`. |
| M23 | nit | "sequences observed in full" after Proposition 7.6. | **Applied.** "record values observed without truncation". |
| M26 | nit | SD rule and per-test gate verdicts in the insurance report. | **Deferred by agreement** (the manuscript quotes medians only). |
| M30 | nit | The decision text's judgements are fixed prose. | **Applied** (with N25, O23). The clause follows the sign of each design's deviation and names the designs; designs simulated at one size are left out; "falls to" is printed only below the Weibull-truth minimum; tests for both signs and for both guards. |
| M31 | nit | Four wording points. | **Applied.** (a) "about" the worst Δp; (b) Theorem 6.1(i) states the law of (V₁, …, V_N; N); (c) 2/(B + 1) for G1 and G2, 1/(B + 1) for the dispersion test; (d) "at the reporting thresholds". |
| M32 | nit | Excluded fits: cause mislabelled, rows conditional on success without a flag, records-only fit without convergence. | **Applied** (D73). `n_too_few` and `n_failed` counted apart; rows with more than 5 % excluded say so; `records_only_fit.csv` has a `converged` column. |
| N10 | nit | Columns of 3 or 4 values are never checked by the output guard. | **Applied as documented.** `docs/apps.md` and D65 state that columns of fewer than 5 values are not checked; small-integer columns are exempted by name. |
| N18 | nit | A few literals not tied to code; REVISION_NOTES overstates the Proposition 5.4 assertion. | **Applied.** `checks._LONG` asserted; `\val{cs3.disp.lev20}` in the dispersion sentence; REVISION_NOTES says "two points either side of e^{ψ(n)} for three pairs". |
| N25 | nit | "so the analytic rows are optimistic for small designs" does not follow the signs. | **Applied** (as M30). |
| N26 | nit | The new start guard tests finiteness, but failures map to finite sentinels. | **Applied.** Starts and best points are tested with `_inside` (values ≤ −10⁹ are outside); `test_penalty_values_count_as_outside_the_parameter_space`. |
| N27 | nit | Excluded refits reported only for Venice; J = 1 exceeds the 5 % rule. | **Applied** (D72). Failure counts in `return_levels.csv` and `premiums.csv`; no refit fails in the rerun (above). |
| N28 | nit | The permutation floor is 2/(B + 1) for the two-sided G1 and G2. | **Applied.** |
| O3 | nit | The fitted Weibull's B1 life, claimed in the M9 disposition, is not in the paper. | **Applied.** The paper gives the fitted shape and B1 life (`cs1.fitc`, `cs1.B1fit`, computed from `coordinates.csv`); the M9 disposition is corrected. |
| O6 | nit | The J = 1 versus J = 3 narrowing is presented without the failure rate and without a fit check of the r-largest model for J = 3. | **Applied.** No refit fails now; the comparison is stated under the r-largest model, with the caveat that its adequacy for three values per year was checked only through the residual gate, and that Belzile and Davison (2022) found the spacings for r = 3 suggestive of misspecification on the series extended to 2019 and used r = 2 (checked against their text). |
| O11 | nit | `binary_kl` loses the (c − a) term below 10⁻¹⁶; K_mn turns negative from s ≈ 50. | **Applied** (D74). log1p form; test at s = 40, 50, 100 against 60-digit values. |
| O19 | nit | (a) `quantile_from_sample` loops for extreme q; (b) `until_passing` has no cap; (c) insurance bootstraps keep non-converged refits. | **Applied** (D72, D74). Closed-form smallest N, a cap of 10⁶ records, exclusion and counts in `premiums.csv`; tests for each. |
| O21 | nit | The provenance of the GPD thresholds was dropped. | **Applied.** The paper and `docs/apps.md` give the levels of McNeil (1997) and Beirlant et al. (2004, §6.2.4) and keep "not selected by a formal procedure"; these choices were checked through secondary accounts only. |
| O23 | nit | The decision text's conclusion ignores the sign it computes. | **Applied** (as M30). |
| O24 | nit | Nothing checks that the released source equals that of the run commit. | **Applied.** `revision_numbers.py` asserts `git diff --quiet <run commit> -- src` (working tree against the run commit). |

## Drift check after the second review round (2026-12-02, commit 7ab5e5e)

The documents were checked against the code after the fixes D69–D74 and the rerun of the case studies.

- **Behaviour changed in this round** (finite-difference steps, the second GEV start, the r-largest start, failed refits, `binary_kl`, `quantile_from_sample`, `simulate_record_values`): no document describes the earlier behaviour except the decision log and the review records, which describe it as superseded. `docs/api_apps.md` was regenerated (`max_records`, `DesignRun.n_too_few`) and `gen_api_apps.py --check` passes.
- **Numbers quoted from the runs** (`docs/apps.md`, results section): the Venice interval for one value per year (27.7 cm), the over-dispersion results at the reporting thresholds and at the retention levels, and the wording of the design replicates were corrected; every other number agrees with the tables of the run from 7ab5e5e.
- **Counts and timings**: test counts (442 fast; 27 slow and data) and run times updated in `CHANGELOG.md`, `docs/reproducibility.md` and `docs/verification.md`.
- **Generated manuscript numbers**: `check_manuscript_numbers.py` passes for both manuscripts; the run commit cited by the revision is 7ab5e5e, and `src/` of the working tree equals that commit.
- **Terms**: no local path, user name or session identifier in any file or commit message of the history (see `docs/reproducibility.md`, Repository history).

## Review of the closing round, round 1 (2026-12-03, commit aa64b60)

Three reviewers, P, Q and S, read the changes since bf039ba (decisions D75–D84) on a frozen copy. All three ran the fast tests or parts of them and probed the new functions in their own copies; none could run Maple, and the case studies on data could not run (no data cache). Q also read the two cited papers' texts.

| Reviewer | Verdict | Score (of 10) | Blockers | Should-fix | Nits |
|---|---|---|---|---|---|
| P | CHANGES | 7 | 0 | 3 | 6 |
| Q | CHANGES | 7 | 0 | 3 | 4 |
| S | CHANGES | 7.5 | 0 | 3 | 6 |

All three found the same two defects: the Maple algorithm's lower integrals failed at s = 10⁻³⁰⁰ without the two-precision control noticing (P2, Q1), and the integer check skipped integers before a full stop and after a control word such as `\ln100` (P3, Q2, S3). Two found that the profile interval could end too early for fitted ξ below about −0.5 (P1, Q3).

| Id | Severity | Finding (summary) | Disposition |
|---|---|---|---|
| P1, Q3 | should | The profile interval's lower end was too high for light tails (an infeasible start left Nelder–Mead on a plateau, read as a large deviance), depended on the unit of the data, and the 50 σ̂ reach returned ±∞ for heavy tails where the profile was not flat. | **Applied.** Nelder–Mead runs from the three best feasible starts (the warm start, the estimate, a start near the Gumbel limit, which is always feasible, and a grid), with a restart; steps grow by 1.5 from σ̂ and the reach is 50 times the larger of σ̂ and \|z_T − μ̂\|; ξ̂ ≤ −1 is refused (S4). Both reviewers' failing cases now end at deviance 3.8415 under an independent constrained fit, and heavy tails give finite ends; `test_return_level_profile_interval_light_tail_and_unit_invariance`, `test_return_level_profile_interval_refuses_an_unbounded_likelihood`. The Table 2.5 caption says what an infinite end means. |
| P2, Q1 | should | The Maple dry run disagreed with MPFR at the four past-measure points with s = 10⁻³⁰⁰, and the two-precision control reported them as converged; `dryrun.csv` was not committed. | **Applied.** The lower integrals are taken over z ∈ [0, 1] (u = s(1 − z)) with break points, in both the Maple code and the dry run; derivatives at small s get ⌈−log₁₀ s⌉ + 5 extra digits. The full dry run (324 points) agrees with MPFR to at least 62 digits at every point; `dryrun.csv` is committed and the outcome is stated in the README, `docs/verification.md` and D83. |
| P3, Q2, S3 | should | Check 4 skipped integers before a full stop and after a control word, and a row with a short context could cover new occurrences silently. | **Applied.** Look-ahead `(?!\w\|\.\d)`, control words separated from digits before scanning, and a `count` column that each row must match exactly. Eight newly visible integers were classified (two section numbers, four step numbers, two return periods T = 100). |
| S2 | should | `kr_adapt` formed the relative difference inside `evalf[10]`, which would round both values to 10 digits first and make the control vacuous. | **Applied.** The difference is formed at the higher working precision; the dry run does the same. |
| S1, P4, Q4 | should/nit | The Maple coverage is 861 points, not 856. | **Applied** (861 points of 24 quantity types; the 25th, s(t), has no point). |
| P5 | nit | Maple details the dry run does not test: (a) a value whose precisions never agreed was written as "ok"; (b) the default quadrature is not the dry run's; (c) exact rationals reach GAMMA and the integrands; (d) the D′ branch at s = 0. | **(a)–(c) applied:** status "not converged" (counted as a failure by `compare_maple.py`), `method = _Dexp` (the dry run's tanh-sinh), floats at the top of `kr_ig`. **(d) declined:** in the remaining cases D′(0+) is −∞ (for m < n ≤ 1 the term −h_m ~ −s^{m−1}/Γ(m) dominates; for n < m, h_n(n − m)(−ln s) does); reviewer Q confirmed the branch's limits. |
| P6 | nit | The matched-tails table still applied the heavy-tail rule to ξ̂ only. | **Applied.** The GPD row passes the upper limit. |
| P7 | nit | A reliability report sentence said "at or above t". | **Applied** ("above t"). |
| P8, Q6, S7 | nit | The Monte Carlo spread of `np_test_size` was understated, and "at least the bound" holds by construction. | **Applied.** The docstring gives the spread at 20 000 and 3000 experiments and the low bias of the first crossing; the Table 4.2 caption says the search starts at the bound; a new argument `r_min` lets the test search from R = 1 (`test_np_test_size_searched_from_one_is_not_below_the_bound`). |
| P9 | nit | Two record wordings (a session reference in the Goel (2019) row; "every function" in the claim-precision paragraph). | **Applied.** |
| Q5 | nit | A blank line split the cross-check table of `docs/verification.md`. | **Applied.** |
| Q7 | nit | D5 named the reading tool. | **Applied.** "A text extraction of the publisher's PDF". |
| S4 | nit | ξ̂ ≤ −1 gave a wrong interval silently. | **Applied** (refused; see P1). |
| S5 | nit | `dryrun.csv` was missing; the README overstated what the dry run shows. | **Applied.** Committed; the README names the singular-integrand risk of Maple's own quadrature and the untested D′ branch at s = 0. |
| S6 | nit | `build_reports_html.py` wrote a temporary file into `results/apps/`. | **Applied.** `build_docs_html.render` takes the text directly. |
| S8 | nit | The fourth-moment note was dropped when the variance note applied. | **Applied.** The notes of every rule that applies are joined; a limit of 0.25 or more adds a fourth-moment note; `test_heavy_tail_rules_use_the_upper_limit_of_xi`. |
| S9 | nit | An HTML entity and two registry author fields in the bibliography tables. | **Applied.** Entities decoded; a `note` column records where the registry's author field differs from the manuscripts. |

Reviewer Q read the two papers through the publishers' PDFs: Ahmadi and Mohtashami Borzadaran (2013) gives (4.8) on p. 6 and K(f_{m+1,k} ‖ f_{m,k}) = ψ(m + 1) − log m with Remark 2 on p. 7; McNeil (1997) gives the straightening above 10 "and perhaps again above 20" on p. 128, Table I on p. 133 and "between four and ten" on p. 132.

## Review of the closing round, round 2 (2026-12-03, commit 481182f)

The same reviewers received the dispositions above and the diff from aa64b60, and checked each finding; each ran the fast tests (449 passed) or the affected test files in its own copy, P the four quick synthetic case runs, and Q and P reran parts of the dry run.

| Reviewer | Verdict | Score (of 10) | Round-1 findings open | New findings |
|---|---|---|---|---|
| P | APPROVE | 9 | none (P5 (d) withdrawn: the limit argument holds) | P10–P12 (nits) |
| Q | APPROVE | 9 | none | Q8, Q9 (nits) |
| S | APPROVE | 8.5 | none | S10 (nit) |

| Id | Severity | Finding (summary) | Disposition |
|---|---|---|---|
| P10 | nit | The climate case did not catch the profile function's new refusals (ξ̂ ≤ −1, no feasible start), which would abort the case. | **Applied.** Both are caught; the row gets NaN ends, a note, and a warning in the run log. |
| P11, Q8 | nit | The matched-tails call passed max(upper Wald limit, ξ̂), which is NaN when the standard error is NaN, and `ecomor_premium` would raise. | **Applied.** It uses `_xi_upper` of the fit, which falls back to ξ̂. |
| P12, Q9 | nit | The working precision of the Maple check reaches about 400 digits for derivatives at small s; the README still spoke of Maple's default quadrature. | **Applied.** "About 75–100 digits, up to about 400"; the README names the forced `_Dexp` method on the semi-infinite pieces and the singular end as untested in Maple. |
| S10 | nit | Maple's `ln(1 − z)` and the dry run's `log1p(−z)` differ near the ends; for orders below 1, 1 − z can round to 0 at the singular end. | **Applied.** For orders below 1 the lower integral is taken in y = 1 − z (singular end at y = 0, exact), in both files; the dry run now uses ln(1 − z) as Maple does for orders of 1 or more. The final dry run is recorded in `crosscheck/maple/dryrun.csv`. |

All three approve; no finding is open.

## Follow-up after the closing round (2026-12-03, commit c01a9a6)

Two items that the second council round had accepted as stated limits were closed after all, and one record was corrected. No reviewer was involved; the council's third round (below) reviewed them.

| Id | Severity | Finding (summary) | Disposition |
|---|---|---|---|
| O13 | should | The raw-data guard did not read free text and did not know transformed values. | **Applied** (D85). `Report.set_guard` checks every block, extra section and caption; case study 3 declares the excesses over its thresholds. Integers and decimals of one or two significant digits are not matched in text (stated in `docs/apps.md`). |
| N12 | should | 'Record-breaking designs pay off when F is wanted at several loads' was not supported by a computation. | **Applied** (D86). `tables/multiload.csv` computes the cost for 2 to 20 loads; the report and §9.1 of the revision state the comparison from generated numbers. |
| M27 | nit | One tie convention at t. | **Applied further** (D75): the convention is stated once, in `sequences.passes`, and used by every caller. |

## Council review of the revision, round 3 (2026-12-06, commit 1749353)

The three council reviewers of rounds 1 and 2 (M, N and O) read the changes since their round-2 snapshot (57f29d3, renamed 6be8d47 by the history rebuild): the round-2 fixes, the closing round with its own reviewers (P, Q, S) and the follow-up (D69 to D86). For the first time each received the whole repository and the data cache, so each ran the fast tests (452 passed) and case studies on the real data: M three quick runs (reliability, climate, insurance) and the full climate case (all 8 tables and the report identical to the committed ones), N three quick runs, O four quick runs. None ran the slow, data or network tests or Maple (no licence); M and O could not view the PDF pages (text extraction only), and N viewed one page. Every reviewer recomputed numbers independently: the four profile-likelihood intervals of Table 4 against an independent constrained profile (deviance 3.8415 at every end), the simulated Neyman-Pearson size (power 0.949 at 53 and 0.952 at 54 residual values, 100 000 experiments), every number of the multi-load table, and the tie convention on rounded data.

| Reviewer | Verdict | Score (of 10) | Earlier findings still open | New findings |
|---|---|---|---|---|
| M | APPROVE | 9 | none of M10, M11, M23, M26, M28-M32 | M33, M34 (should); M35, M36 (nits) |
| N | APPROVE | 8 | none of N10, N18, N25-N28, N12 | N29, N31 (should); N30, N32, N33 (nits) |
| O | APPROVE | 9 | none; O13 restated as a calibration nit | O25, O26, O27 (nits); O13 (nit) |

| Id | Severity | Finding (summary) | Disposition |
|---|---|---|---|
| M33 | should | 'Record-breaking designs pay off only against separate tests at many loads' was shown only for the record-count design; the reviewer's simulations of T3 (about 105 fibres) and T3/ML (about 75) contradicted it. | **Applied** (D86). The multi-load table adds T3 and T3/ML, sized by simulation at the lowest load: 108 and 73 fibres at relative RMSE 0.2, for any number of loads. The report, D86, the design document and §9.1 of the revision now restrict the conclusion to record counts and give both figures (two generated keys). |
| M34 | should | The record-count (Poisson) coordinate is biased on rounded data by ties among records, without a note. | **Applied** (D92). `coord_from_sequences` labels the interval 'poisson (tied records)', adds a note and warns; the limit is in `docs/apps.md`. |
| M35, N32, O13 | nit | The text-guard rule was misdescribed, and it missed short listings of coarse values (the six weakest fibre strengths) while refusing blocks of unrelated three-digit decimals in up to 22 % of random blocks. | **Applied** (D85). New rule on the local density of the observations (Poisson-binomial chance at most 10⁻⁴, at least 4 matches); six weakest strengths refused, no false refusal in 12 000 random blocks; detection rates and limits stated in `docs/apps.md`. |
| M36 | nit | (a) Stale test counts; (b) a generated sentence without antecedent; (c) `binary_kl` imprecise for nearly equal arguments. | **Applied** (D93): counts updated in CHANGELOG, `docs/reproducibility.md` and `docs/verification.md`; the first clause names its subject; `binary_kl` in the form a·g(δ/a) + (1 − a)·g(−δ/(1 − a)), accurate to 10⁻¹⁵ against 50-digit arithmetic. |
| N29 | should | The profile interval's inner search could enter ξ < −1 and narrow the interval (1 of 36 light-tailed samples). | **Applied** (D90). The inner objective is +∞ for ξ ≤ −1; the reviewer's sample now gives 1.0528–1.3125 (was 1.0547–1.2874); regression test on that sample. The Table 4 intervals are unchanged. |
| N30 | nit | `fit_parent(x, 'gev')` could raise OverflowError from the second start. | **Applied** (D90). ln σ ≥ 700 is an infeasible point; a failing start is skipped with a note; regression test on the reviewer's sample. |
| N31 | should | 20 of 157 Central Park maxima equal the fixed level 35.0 °C (95 °F), so the empirical coordinate depends on the tie convention; the data card gave the resolution as 0.5. | **Applied** (D91). `fixed_levels.csv` gains `ties_at_t` and the jitter range of F̄(t) (0.662–0.726 against 0.637 with x > t and 0.708 from the GEV); the report states it; the data cards note the whole-degree Fahrenheit grid. |
| N33 | nit | §9.1 said 'lower records at or above t'. | **Applied.** 'above t'. |
| O25 | nit | `quantile_from_sample` could run for hours at q = 10⁻¹². | **Applied** (D87). Log-space conditions; same answers on 306 configurations; regression test. |
| O26 | nit | Counts written as words were outside the number checker. | **Applied** (D88). The checker reads three to twelve; 26 occurrences classified; the generator asserts the five that restate computed counts; 'The three are cases …' reworded. |
| O27 | nit | Without git history the source could not be tied to the run commit. | **Applied** (D89). `src_sha256` in `provenance.csv`, checked by the generator with or without git. |

The code fixes are commits 861eefd and 6911342; the four cases were rerun from 6911342 and the revision regenerated (280 numbers; against the reviewed snapshot only the two new keys and the run commit differ). The dead statement in the data fetcher noted during the follow-up was removed in the same commit. The fixes of this round were verified here (tests, reviewers' samples, reruns); they were not sent back to the reviewers.


## Council review of the revision, round 4 (2026-12-06, commit 2fbf4c6)

The same three council reviewers (M, N and O) read the round-3 fixes, which they had not seen (861eefd, 6911342), and the work of 6 December: the LaTeX editions (D95), the Secura knot checked against Beirlant et al. (2004) (D94) and the record fixes. Each received the repository, the data cache, the changes bundle, the two LaTeX books, the revised manuscript and the referee report with its PDF. Each ran the fast tests (467 passed, with the documentation builders and pandoc) and recomputed the Secura order statistic from the data (X_{n−95,n} = 2 580 026 EUR, as in D94). M ran the reliability case in full mode (all six tables and the report identical to the committed ones), the four quick real-data case tests, and compared every word and decimal number of the 44 documents with the PDF text; N ran the climate case in quick mode, regenerated the LaTeX files (identical to the committed ones) and compared the PDF text with the sources; O ran the four cases in quick mode, `report lint` and `data verify`, and checked the PDFs by text extraction and page geometry. None could compile LuaLaTeX, so the PDFs were checked as delivered; none ran the slow, data (apart from M's four quick case tests) or network tests or Maple (no licence). One of O's comparisons was blocked by a safety check and not retried.

| Reviewer | Verdict | Score (of 10) | Earlier findings still open | New findings |
|---|---|---|---|---|
| M | APPROVE | 9 | M36 partly (test counts; binary_kl near 1) | M37 (should); M38 to M41 (nits) |
| N | APPROVE | 8 | none of N29 to N33 | N34 (should); N35 to N38 (nits) |
| O | APPROVE | 9 | O13 and O25 partly, as nits | O28 to O33 (nits) |

| Id | Severity | Finding (summary) | Disposition |
|---|---|---|---|
| N34 | should | Two rows of the Lean theorem table lost cells in the LaTeX edition: pandoc split them at pipes inside code spans. | **Applied** (D96). Pipes in code spans of table rows are escaped before pandoc reads them; a row whose cell count differs from its header's stops the build. The check found a row of `docs/reviews.md` with bare pipes whose last cells both editions had dropped; escaped. |
| M37 | should | Straight double quotes were typeset as closing curly quotes in the PDFs. | **Applied** (D96). TeX ligatures off on every font (`\defaultfontfeatures` did not reach the roman and sans families); the build checks with PyMuPDF that the PDFs have no more curly quotes than the sources, and that they lose no dash or curly quote (with the ligatures off, pandoc's `--` and `---` printed as hyphens until its LaTeX writer ran without `smart`, which keeps the characters); the PDFs are rebuilt. |
| N35, M38, O13 | nit | The text guard did not read a decimal followed by a full stop. | **Applied** (D96). Look-ahead `(?!\w|\.\d)`; regression test; the remaining limits (.55, 0,55, 0.55GPa) are listed in `docs/apps.md`. |
| O25 | nit | `quantile_from_sample` slowed down below q of about 10⁻²³ and raised OverflowError at q = 5 × 10⁻³²⁴. | **Applied** (D87). Beyond 2^52 the closed-form size is given as "about" at once; regression test. |
| M36 | nit | (a) Test counts stale again; (c) `binary_kl` lost up to 4 × 10⁻⁴ with both arguments near 1. | **Applied** (D93, D96): counts given for the delivered commit; each term of `binary_kl` from log1p of an exact difference, 1.6 × 10⁻¹⁴ against 60-digit arithmetic on 900 pairs. |
| M40 | nit | The tie sentence gave only a jitter range, not the two conventions. | **Applied** (D91). `F_bar_ge` added (0.764 for Central Park at 35 °C) and stated beside 0.637. |
| M41 | nit | The round-3 record miscounted M's quick runs; text keys of `numbers_full.csv` were written as numbers (6911342.0). | **Applied.** |
| N36 | nit | Heading ids were matched by order and level only. | **Applied** (D96). Each id is compared with the slug of the heading text; test with the reviewer's constructed document. |
| N37, M39, O29 | nit | Escapes did not know ~~~ or indented code; placeholders with a space or a tag name, <sup>/<sub>, autolinks and display math over several lines were mishandled, and the build still exited with 0. | **Applied** (D96), with tests; a code block containing `\end{Verbatim}` remains a stated limit. |
| N38, O30 | nit | The books' stamp named a commit older than their content; nothing detected stale LaTeX files. | **Applied** (D96). The stamp marks a dirty tree; the delivered books are built from a clean commit; `--check` and a slow test compare the committed LaTeX with a fresh conversion. |
| O28 | nit | Inline code vanished from 121 PDF bookmarks. | **Applied** (D96). Code in headings stays pandoc's own, which gives the bookmark its text. |
| O31 | nit | Tables of more than 18 columns were set at 4.6 pt; a few lines ran into the margin. | **Applied** (D96). No table type below 6 pt; tables of more than 16 columns are set in parts that repeat the first column. |
| O32 | nit | The simulated sizes 108 and 73 were printed more precisely than 1000 and 500 experiments per size resolve. | **Applied** (D96). The revision prints about 110 and about 75, with the experiment counts. |
| O33 | nit | The fast-test count was stale (467, not 460). | **Applied** with M36(a). |

The code fixes are commit a57b947; the four cases were rerun from it in full mode (f4a5a3e): apart from the new column and sentence of case study 2 and last-digit changes in two columns of `replicates.csv` (at most 9.1 × 10⁻¹⁶ relative), every table, figure and report is unchanged. The revision has 283 generated numbers; against the reviewed snapshot the multi-load sizes (now rounded), the two experiment counts and the run commit differ. The fixes of this round were verified here (tests, the reviewers' probes, reruns, rebuilt PDFs); they were not sent back to the reviewers.

## Review of the split into paper and supplementary material, round 1 (2026-12-16, commit 3518ea0)

Three council reviewers (A, B and C) read the 19-page paper and the 10-page supplementary material and traced their numbers. Each received both PDFs, the repository archive, the git bundle and the data cache. A ran `check_manuscript_numbers.py` and the documentation-builder tests, checked the archive, data and provenance hashes and re-derived the proofs by hand; B compared all 283 printed values with `numbers.tex`, their sources and the PDF text, recomputed 76 values independently and checked every cross-reference, bibliography and the git history of the split; C ran the same two checks, matched every printed number of both PDFs to `numbers.tex`, the results and the run logs, and recomputed the worked example, Tables 2 and 3 and the planning numbers. No reviewer could compile LaTeX or rerun the case studies or the slow tests on this host. Separately, every value of `numbers_full.csv` was traced: the 199 case-study values to the run outputs (177 equal to a value in the case's tables, figures or report, the others recomputed or code constants), 46 theory, example and retention values recomputed by direct integration in x at 30 to 60 digits, the calibration and cross-check counts recounted, and the source hash and the seven data hashes of the four provenance files checked against the code and the data cache.

| Reviewer | Verdict | Score (of 10) | Findings |
|---|---|---|---|
| A | CHANGES | 8 | A1 to A5 (should); A6 to A14 (nits) |
| B | CHANGES | 8 | B1 (blocker, wording); B2 to B4 (should); B5 to B11 (nits) |
| C | CHANGES | 8 | C1 to C5 (should); C6 to C14 (nits) |

| Ids | Severity | Finding (summary) | Disposition |
|---|---|---|---|
| B1, A6, C6 | blocker | Section 7.3 attributed both planning quantities to Theorem 4.1; the replicate bounds come from the data-processing inequality. | **Applied.** Theorem 4.1 gives the radius (a value of s); the data-processing inequality gives the bounds. |
| A1, B3, C1 | should | The insurance summary said the Poisson model is rejected; it is rejected only at the reporting threshold, not at the retentions used. | **Applied** in Section 9. |
| A5, B2, C2 | should | The summaries dropped that the matched parents and the lognormal sigma are fixed for illustration. | **Applied** in Section 9. |
| A3, C9, B8 | should | The paper did not announce the supplementary material; its opening note mentioned S-equations, which do not exist. | **Applied.** One sentence in the Introduction; the note drops "equations" and points to the notation of Section 2. Bare S-references are kept, since the prefix is now announced. |
| A2, B5 | should | Section S4.4 pointed to Section 7 for the planning quantities, now in Section S2. | **Applied.** |
| A4 | should | Figure S1 was printed inside the reference list. | **Applied.** The figure now sits within Section S4.2, on a page of its own, before the references. |
| B4 | should | The extended calibration cases reach 7.6 × 10⁻¹¹ for D′; the documents gave only the grid value. | **Applied.** New generated number `num.worstDpExt`, stated in Sections 8 and S3. |
| C3 | should | Figure 1 shows five parents from the families of Table 1 (Weibull twice), not the parents of Table 1. | **Applied** in Example 3.4 and in `integer_literals.csv`. |
| C5 | should | The temperature maxima are heavily tied, against the continuity assumption. | **Applied.** Section S4.2 states the grid and the distinct values (new numbers) and calls these record statistics descriptive. |
| C4 | should | Tag v1.0.0 holds the 26-page paper; the 19-page paper and its builders are on a later commit. | **Open for the authors:** a tag on the final commit is recommended; v1.0.0 is not moved. |
| A10, B6, C7 | nit | "Provided as supplementary material" named the software. | **Applied.** "A separate software archive". |
| A7, C11 | nit | The protocol named Theorem 3.1 as monotone; the library does not evaluate only the centred form. | **Applied** in both documents. |
| A8, B7 | nit | G_i was undefined in Section S2.2. | **Applied.** U_i, the residual values on the gamma scale. |
| A9 | nit | Two simulation sizes were not stated. | **Applied.** New numbers `cs2.powsims` and `cs2.gevB`. |
| A11 | nit | The supplementary material used the Clopper–Pearson and Garwood intervals without citing them. | **Applied.** |
| A12 | nit | A lead-in and Table 3 were separated from their text. | **Resolved** by the reflow. |
| A13 | nit | Two medians of the order-1 treaty were given without saying why they differ. | **Applied** in Section S4.3. |
| A14, B10, C13 | nit | Stale reasons in `integer_literals.csv`; an unverified page range; historical records use the old numbering; denominators of the cross-check figure. | **Applied** (reasons, open point, a note in D99); the figure's denominators are explained in `docs/diagrams.md` §5. |
| B9 | nit | The Secura knot was labelled an input parameter; the permutation and bootstrap sizes are not in the provenance files. | **Applied** for the knot. The sizes need a rerun of case study 2 to enter `provenance.csv`; they are code constants named in `numbers_full.csv` and agree with the outputs (p-value floor 2/10 000). Left for the next run. |
| B11, C8 | nit | Placeholders for affiliation, e-mail, ORCID and funding. | **Open for the authors.** |
| C10, C12, C14 | nit | μ used for two quantities; the strict increase of the hazard rate was cited, not shown; the k- versus l-record example omitted n = 1. | **Applied.** |

The added text made the paper 20 pages; the proofs of Propositions 4.3 and 5.5 moved to Section S1, and the paper has 19 pages again, the supplementary material 11. `REVISION_NOTES.md` (Section 10) lists the changes.

## Review of the split, round 2 (2026-12-16, commit 3bce48c)

The same reviewers (A, B and C) checked the round-1 fixes from the diff, the archive at 3bce48c and the rebuilt PDFs; each reran `check_manuscript_numbers.py --target revised` (passes; 289 keys at that commit) and traced the six new numbers to their sources. C rechecked the expansion of Proposition 4.3 for non-integer orders at 50 digits. A full test run at 3bce48c (all but the 7 network tests: 512 tests, slow and data tests included, 13 minutes) passed apart from the two currency checks of the Overleaf bundle and the LaTeX editions, which failed only because the record files were edited during the run; both pass at the final commit.

| Reviewer | Verdict | Score (of 10) | Round-1 findings | New findings |
|---|---|---|---|---|
| A | APPROVE | 9 | all resolved | A15 to A20 (nits) |
| B | APPROVE | 9 | resolved; B9 partly (sizes deferred to the next run of case study 2, accepted); B11 open for the authors | B15, B16 (nits) |
| C | APPROVE | 9 | resolved; C4 and C8 open for the authors | C15 to C19 (nits) |

| Ids | Severity | Finding (summary) | Disposition |
|---|---|---|---|
| B16, C15, A20 | nit | Bibliography counts in `REVISION_NOTES.md`, the count of generated numbers in `GUIDE.md` and one registry reason were stale. | **Applied** (34 and 16 references, 8 shared; 290 numbers). |
| B15, C16 | nit | The pointer after Proposition 5.5 misnamed the argument; the moved proof did not say why the residual laws are stochastically ordered. | **Applied.** "By splitting the log-likelihood ratio and a stochastic ordering"; S1.3 cites the likelihood-ratio ordering of Section 5. |
| C17 | nit | Figure S1 is on a page of its own within S4.2; the round-1 record said it precedes S4.2. | **Applied** to the record above. |
| C18 | nit | The extended-calibration value followed "the largest" in one sentence of Section 8. | **Applied.** A separate sentence. |
| C19 | nit | The paper pointed to Section S1 for four proofs. | **Applied.** Pointers to S1.1, S1.2, S1.3 and S1.4. |
| A15, A16, A17 | nit | S1.1 used U and X_s undefined; S1.2 named the density of ln U f and F_X; X_i in S2.2 clashed with Section 2. | **Applied.** S1.1 defines U and X_s; S1.2 uses w and W, as in the paper; U_i is defined through the residual value of unit i. |
| A18 | nit | The GEV row of Table S1 is fitted to tied, rounded values. | **Applied.** S4.2 says the fit treats the rounded values as exact and that the grid step is small against the Gumbel scale of the series (new number `cs2.cpt.gumsigma`). |
| A19 | nit | The citation years ran into the intervals; "retentions" was plural. | **Applied.** |

## Internal referee review (2026-12-22)

One reviewer read both documents as a referee of a Q1 journal would, checked every proof by hand and recomputed more than 60 printed values independently (30 to 45 digits). Verdict: no technical error; major revision on positioning and significance. Every point was addressed (D101; `REVISION_NOTES.md` Section 11).

| Point | Finding | Outcome |
|---|---|---|
| Major 1 | The reduction is a short consequence of the classical gamma representation; novelty must be stated | Abstract and new paragraph *Relation to earlier work* |
| Major 2 | The applications mostly show what the measure cannot add | Section 9 leads with planning; data applications condensed |
| Major 3 | Danish tail index 0.497, near 1/2, with a Wald interval; threshold dependence not stated | Profile-likelihood interval 0.275 to 0.819; estimate and payout at 5, 10 and 20 million DKK |
| Major 4 | The availability statement promises a software archive | Archive prepared for the submission |
| Minor 1 | Past measure integrated over (0, t) | Now over (-inf, t) |
| Minor 2 | Theorem 4.1, Step 6 relied on the later expansion | Direct argument |
| Minor 3 | Proposition 4.2 has an integrated form | Added after Proposition 4.2 |
| Minor 4 | Section 8 credited Lean with confirming the evaluation | Reworded |
| Minor 5 | Conclusion quoted the grid error only | Quotes 7.6e-11 |
| Minor 6 | Gate p-value floors unexplained | Explained in Section S4 |
| Minor 7 | Measure at the estimated 100-year level | Range 0.0097 to 0.0221 in Section S4.2 |
| Minor 8 | Stopping rule behind 1 + u fibres | Stated in Section S4.1 |
| Minor 9 | Shakil et al. (2008) pages | Confirmed from the article PDF |

## Second referee review: are the claims proved? (2026-12-22)

The authors asked that every point be settled by a proof, not by rewording. The review re-read both documents for statements without a complete argument.

| Point | Finding | Outcome |
|---|---|---|
| 1 | Proposition 4.3: the proof in Section S1.1 was a sketch, and "in general divergent" was asserted | Full proof with explicit remainder bounds; divergence proved for (1, 2) from a closed form |
| 2 | The integral form after Proposition 4.2 was stated without proof | Proved in new Section S1.5 |
| 3 | "Monotonicity is not a general property of residual divergences" had no example | Explicit example in the Introduction, checked numerically |
| 4 | The identity for residual divergences lost its hypotheses in the first round | Restated for absolutely continuous laws at continuity points of the densities |
| 5 | Step 6 of the proof of Theorem 4.1 compressed two cases into one clause | Both cases written out |
| 6 | W had three meanings in the supplement | Renamed |
| 7 | Author details were placeholders | Filled in from the authors' data |

## Third referee review and final review before submission (2026-12-23)

Every statement and proof of the paper and the supplementary material was re-derived by hand. All hold; the points found were presentation only.

| Point | Finding | Outcome |
|---|---|---|
| 1 | In Section S1.1 the moment order was called k, the letter of the record order | Renamed r (summation index of the E_1 series: i) |
| 2 | Corollary 3.2(c) used the undefined notation H(f_{n,k}/f_{n,l}; t) | Defined as H_{k,l}(t) |
| 3 | Proposition 7.1 did not cover a lower Clopper–Pearson limit of 0 | Convention D_{n,m}(∞) = 0 stated |
| 4 | The abstract said the applications "show" a consequence of Theorem 3.1 | "Illustrate" |
| 5 | The Introduction said four proofs are in the supplement; there are five | "The remaining proofs" |
| 6 | The paper reached 20 pages | End matter grouped under "Declarations"; back at 19 pages |

A final review after the fixes found nothing further.

## Readability and reference check (2026-12-30)

At the authors' request Sections 4 and 6 of the revised paper were rewritten for readers outside the field: each result is followed by a reading in words, the proof of Theorem 4.1 is outlined in three ideas in the main text and given in full in the supplementary material, and Section 6 starts from two elementary facts about Poisson claim counts. No result changed.

All 48 references were checked against Crossref (41), JSTOR, Numdam/EuDML, zbMATH, the Journal of Statistical Research archive, Shodhganga and citing articles. None is fabricated, retracted or corrected.

