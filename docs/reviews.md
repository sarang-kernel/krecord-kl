# Reviews of the codebase

This document records the iterative code review, the final panel round on code and documentation, and the drift check of the documentation against the code. Reviewers carry neutral labels. Finding ids are those the reviewers assigned.

## Code review

One code reviewer, with a fresh context, received the repository as an archive and reviewed it in up to three rounds.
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
| S3 | should | `cond_log_mean_lower` overflowed for orders of about 50 and above at small s, so D̄(50, 1, 10⁻⁶) raised OverflowError. | **Fixed:** ratio of the two alternating series; test `test_past_large_orders_small_s`. After the fix: ≤ 9 × 10⁻¹⁴. |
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
