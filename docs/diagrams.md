# Diagrams generated from the code

`python scripts/make_diagrams.py` writes every figure below into `results/diagrams/`, with the CSV of every plotted series beside it. Nothing is drawn by hand: the regime map repeats the library's branch rules with the library's constants, the dependency diagram parses the imports of `src/krecord_kl`, and the other figures read committed result files.

## 1. Evaluation regimes of D

![Evaluation regimes of D](../results/diagrams/regime_map.png)

The branch of `krecord_kl.divergence` that evaluates D_{n,m}(s) in double precision, at 90 × 90 points of (n, s) for m = 1 (a) and for adjacent orders m = n + 1 (b). The classifier `regime_of` in the script repeats the tests of `_float_D_and_prime`, with the library's own constants and functions (`GL_MAX_ORDER`, `NEAR_DIAGONAL`, `CANCEL_MAX`, `S_SMALL`, `asymptotic_threshold`, `_D_small_closed`). When an order exceeds 60 (`GL_MAX_ORDER`, dotted), adaptive quadrature of the centred form is used at every s below s_asym, including s ≤ 1; there the library falls back to the closed form when D exceeds 50 (`LARGE_D`), a case the map does not separate. Otherwise, for s ≤ 1 the closed form is used, unless it would cancel by more than 10³ (`CANCEL_MAX`) or the orders are within 0.25 of each other (`NEAR_DIAGONAL`); then a centred Gauss–Legendre rule in ln U is used. For 1 < s < s_asym a centred Gauss–Laguerre rule is used. Above s_asym (black line, `asymptotic_threshold`) the asymptotic series is used. `docs/numerics.md` describes each branch.

## 2. Accuracy of the double-precision backend

![Accuracy of the double-precision backend](../results/diagrams/accuracy_map.png)

Relative errors against the arbitrary-precision backend from `results/calibration/`: the largest over the 16 values of s for each pair of orders, for D (a) and D′ (b), printed in each cell as a power of ten (n = m has no measure); and the largest over all pairs at each s, for every calibrated function (c), against the target 10⁻¹⁰ (dotted).

## 3. Import graph

![Import graph](../results/diagrams/dependencies.png)

The imports between the modules of `src/krecord_kl`, parsed with `ast`; the toolkit's subpackages `apps.data`, `apps.report` and `apps.cases` are drawn as one node each. Columns are dependency levels (a module's column is one more than the deepest module it imports). Highlighted arrows cross from the toolkit to the library: they reach the package interface, `parents` (parent laws), `characterization` (inversion and condition numbers) and `cli` (the parent grammar of `design threshold --parent`).

## 4. Verification registry

![Verification registry](../results/diagrams/verification.png)

The path from the paper to a status per row (a) and the statuses of the 249 rows of `results/verification_results.csv` by check (b), grouped as in `docs/verification.md`: "confirmed" is `OK`; "printed statement refuted" is `FAIL`, the 33 expected rows; "value recorded, no claim" is `info`; C6 reports the monotonicity found and C3 which reading of (4.2) and (4.4) reproduces H.

## 5. Cross-checks

![Cross-checks](../results/diagrams/crosscheck.png)

(a) Agreeing significant digits between the library's mp backend and the independent R/MPFR implementation, for the nine measures shown: 731 of the 926 points of `crosscheck/r/comparison.csv` (black ticks: medians). The other 195 points (hazard rates, t-scale bound terms and the checks of the paper's printed formulas) are within tolerance as well and are counted in the title, but not drawn. (b) Certified upper bound on the relative error of the double-precision value, from the Arb ball enclosures of `crosscheck/julia/out/arb_results.csv`, for seven quantities, D, D′, the log hazard ratio, the Corollary D bound, D̄, D_kvl and H_tot (the other 25 of the 301 rows are not drawn: 12 of the log reverse-hazard ratio, 6 of D at s = 0, 3 of the Bound 3 threshold and 2 each of the residual KL and its derivative); the cross is D′(240, 239, 1), where the double-precision value underflows to −0.0 (273 of the 276 rows of these seven quantities are drawn; the other 3 are values of the Corollary D bound beyond the double range, where the float value is +∞ and the Arb enclosure confirms the overflow). (c) Theorems proved in Lean 4 per file of `crosscheck/lean/`, from `audit_axioms.csv`; every theorem depends only on `propext`, `Classical.choice` and `Quot.sound`.
