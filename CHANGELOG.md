# Changelog

## 1.0.0 (2026-11-27)

First release.

- **Gamma-scale core.** The functions D, D′, D̄, D̄′, the k-versus-l measure, the unconditional divergence and the gamma hazards.
  - Double-precision backend with regime selection; measured ≤ 1.2 × 10⁻¹¹ relative error on the calibration grid (2.2 × 10⁻¹¹ before the panel review).
  - Arbitrary-precision (mpmath) backend.
  - Exact per-pair coefficients of the asymptotic series.
- **Parents.** Exponential, Weibull, finite range, uniform, power function, and an adapter for scipy.stats laws.
- **Records.** Upper and lower k-records: density, survival function, hazard and reverse hazard, and exact sampling.
- **Measures on the t-scale.** Residual, past and k-versus-l measures, the derivative, and the hazard ratios.
- **Corrected bounds,** including Corollary D.
- **Inversion** (Corollary C), with condition numbers.
- **Plug-in estimator** with an exact interval.
- **The paper's printed formulas** as `Claim` records, each reproducing its review verdict.
- **Verification suite** C1–C24, ported from the review script. It reproduces the review's 241-row table, with no mismatch over the deterministic rows.
- **Command line**: `verify`, `values`, `figures` and `kl`. Five figures.
- **Documentation**: theory with proofs, corrections with LaTeX replacement text, numerics, verification, methodology, decisions, API and reproducibility.
- **Code review.** Two rounds of fixes are recorded in `docs/reviews.md`:
  - mp order arithmetic in mp;
  - large-order overflow, and the conditional log-mean for orders above 60;
  - past-measure overflow at small s;
  - input validation;
  - estimator edge cases.
- **Panel review** (`docs/reviews.md`, decisions D34–D44):
  - centred forms for the past measure near the diagonal and the k-versus-l measure near l/k = 1;
  - D′ chooses its form by the estimated rounding error, and uses the asymptotic series from about 0.5 s_asym;
  - adaptive quadrature for the lower conditional log-mean at large orders;
  - the unconditional value from the mp backend where its double-precision terms cancel;
  - parent hazards without underflow; the bounds and the hazard ratio stable at large s;
  - mp guard digits near the diagonal; mp t-scale functions accept sequences and follow the support rule;
  - input checks (backend names, NaN samples), the inversion cap, the command-line exit status;
  - `scripts/calibrate.py` and `scripts/dev_measurements.py`, and `scripts/build_docs_html.py` for a single-file HTML edition of the documentation.
