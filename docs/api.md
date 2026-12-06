# API reference

Everything listed here is importable from `krecord_kl`, unless a module is named.

## Conventions

**Backends.**
- Functions with a `backend` argument accept `"float"` (the default: vectorised double precision) or `"mp"` (mpmath, at `dps` significant digits). Any other name raises `ValueError`.
- The mp backend returns `mpmath.mpf` values. For array input it returns a flat Python list of them, in C order; the shape of a multi-dimensional input is not kept. This holds for the gamma-scale functions and for the t-scale measures (a sequence of t).
- Print mp results with `mp.nstr(value, digits)`: the repr of an mpf follows the context precision, not `dps`.
- The mp functions never work below the caller's current precision, so they can be differentiated with `mpmath.diff`.

**Exact decimal inputs.** A Python float such as `0.7` is not exactly 7/10. For a decimal-exact result in the mp backend, pass the time as a string, for example `t="0.7"`. Orders n, m, k, l and parent parameters are taken as binary doubles in both backends (record orders and k are integers, hence exact); a decimal order such as 0.2 is the double nearest 0.2.

**Errors and warnings.**
- Domain errors raise `ValueError`. Examples: non-positive orders, negative s, F̄(t) = 0 on the t-scale (t at or beyond the upper end of the support, in both backends), F(t) = 0 for the past measure, a NaN in an estimator sample, an unknown backend name. A time below the support gives s = 0 in both backends.
- `ConditioningWarning` (a `UserWarning`) flags a poorly conditioned inversion or standard error.

**Symbols.**
- s = −k ln F̄(t) is the gamma-scale point.
- d = n − m.
- h_a and ρ_a are the hazard and reverse hazard of Gamma(a, 1).

## Gamma-scale core (`krecord_kl.divergence`)

| Function | Returns | Notes |
|---|---|---|
| `D(n, m, s, backend="float", dps=30)` | D_{n,m}(s), the KL divergence between Gamma(n, 1) and Gamma(m, 1) left-truncated at s | s may be an array or `inf`; D(n, n, ·) = 0 |
| `D_prime(n, m, s, backend="float", dps=30)` | dD/ds = h_n[D − (r − 1 − ln r)], r = h_m/h_n | at s = 0, returns the right limit: 0 if n, m > 1, −1 if m = 1 < n, −inf otherwise |
| `D_past(n, m, s, backend="float", dps=30)` | D̄_{n,m}(s) = ln[γ(m, s)/γ(n, s)] + d L_n(s)/γ(n, s) | s = 0 gives ln(n/m) + m/n − 1; s = inf gives H_tot; centred form near the diagonal, at large orders and wherever the closed form would cancel by more than `CANCEL_MAX`, except where D̄ > `LARGE_D` (1–8 ms per value; D34, D50) |
| `D_past_prime(n, m, s, backend="float", dps=30)` | dD̄/ds | s > 0 |
| `D_kvl(n, k, l, s, backend="float", dps=30)` | k-versus-l measure ln[Γ(n, ls/k)/Γ(n, s)] + n ln(k/l) + (l/k − 1)Γ(n+1, s)/Γ(n, s) | s = −k ln F̄(t); centred form only where the closed or scaled form would cancel by more than `CANCEL_MAX`, which happens near l/k = 1 (2–6 ms per value, against about 30–40 µs otherwise; D48) |
| `total_kl(n, m, backend="float", dps=30)` | H_tot = ln Γ(m) − ln Γ(n) + d ψ(n) | free of k and the parent; the float backend takes the mp value where the terms cancel by more than 100 |
| `past_kl_limit_at_zero(n, m, ...)` | ln(n/m) + m/n − 1 | |
| `gamma_hazard(a, s, backend="float", dps=30)` | h_a(s) = 1/Z_a(s) | |
| `gamma_reverse_hazard(a, s, backend="float", dps=30)` | ρ_a(s) | |
| `asymptotic_coeffs(n, m, order=12)` | tuple of mpf c_0 … c_order of D ~ Σ c_j s^{−j} | c₂ = d²/2, c₃ = d²(n − 3) − d³/3 |
| `asymptotic_threshold(n, m, order=12, tol=1e-15)` | s from which the float backend uses the series | |
| `asymptotic_D(n, m, s, order=12)` | the truncated series (float) | |

Module constants:
- `S_SMALL = 1.0`: the upper end of the closed-form regime.
- `GL_MAX_ORDER = 60`: the largest order handled by Gauss–Laguerre; larger orders use adaptive quadrature.
- `NEAR_DIAGONAL = 0.25`: below this |n − m|, the small-s regime uses the centred Gauss–Legendre rule.
- `ASYM_ORDER = 12`, `ASYM_TOL = 1e-15`.
- `LARGE_D = 50.0`: for orders above `GL_MAX_ORDER`, where D exceeds this value the closed form built on the adaptive conditional log-mean replaces the centred form, which needs e^D and overflows beyond about 709 (code review S2 and S5).
- `PRIME_SERIES_TOL = 1e-12`: D′ uses the differentiated asymptotic series from the point where its last kept terms fall below this fraction of the leading term (about 0.5 s_asym).
- `CANCEL_MAX = 1e3`: the past measure uses its centred form where the closed form would cancel by more than this factor (and always for |n − m| < `NEAR_DIAGONAL`), except where the closed value exceeds `LARGE_D` (D50). The k-versus-l measure (D48) and the small-s closed form of D (D46) use the same factor.

## Special functions (`krecord_kl.special`)

These are scalar double-precision routines plus mpmath helpers.

- `log_upper_gamma(a, x)`, `log_lower_gamma(a, x)`: ln Γ(a, x) and ln γ(a, x), without underflow.
- `log_scaled_upper_gamma(a, x)`, `scaled_upper_gamma(a, x)`: ln Z_a(x) and Z_a(x), with Z_a(x) = eˣ x^{1−a} Γ(a, x).
- `scaled_upper_gamma_minus_one(a, x)`: Z_a(x) − 1, without cancellation.
- `cond_log_mean_upper(a, x)` = E[ln U | U > x] and `cond_log_mean_lower(a, x)` = E[ln U | U < x], for U ~ Gamma(a, 1). For x > 2, `cond_log_mean_upper` uses Gauss–Laguerre for a ≤ `GL_MAX_ORDER_SPECIAL` and adaptive quadrature above it.
- `phi2(y)`: eʸ − 1 − y without cancellation (vectorised).
- `log_gamma_hazard_ratio(n, m, s)`: ln(h_n(s)/h_m(s)), from the scaled functions beyond the bulk, and as the centred ln E[e^Y] under the upper-tail quadrature where the plain or scaled form would cancel by more than 10³ (D51; used by the bounds and `hazard_ratio`).
- `log_gamma_reverse_hazard_ratio(n, m, s)`: ln(ρ_n(s)/ρ_m(s)), by a series at s ≤ 1 and otherwise as for the hazards, with the lower-tail quadrature (D51; used by the past bound and `reverse_hazard_ratio`).
- `lower_v_quadrature(a, x)` and `upper_v_quadrature(a, x)`: adaptive quadrature for U ~ Gamma(a, 1) given U < x (in v = ln(x/U)) or U > x (in v = U − x). Each returns a function `E(g)` giving E[g(v)], with `E.phi2(yfun, mult=None)` for E[mult(v)(e^Y − 1 − Y)] formed in log space and `E.lnZ` for the log normaliser.
- `gauss_laguerre(N=80)`: Gauss–Laguerre nodes and log-weights (cached, read-only).
- `gauss_legendre(N=256)`: Gauss–Legendre nodes and weights (cached, read-only).
- `mp_upper_gamma`, `mp_lower_gamma`, `mp_upper_log_moment` (J_a), `mp_lower_log_moment` (L_a).

Module constants:
- `GL_NODES = 80`: the default number of Gauss–Laguerre nodes.
- `GL_MAX_ORDER_SPECIAL = 60.0`: the largest order for which `cond_log_mean_upper` uses the fixed Gauss–Laguerre rule. Above it the weight's mass can lie beyond the largest node, 296.97 (code review S5).

## Parents (`krecord_kl.parents`)

| Class | Parameters | F̄(x) | `density_shape` |
|---|---|---|---|
| `Exponential(rate=1.0)` | rate > 0 | e^{−rate·x} | decreasing |
| `Weibull(c, scale=1.0)` | c, scale > 0 | exp(−(x/scale)^c) | decreasing if c ≤ 1, else neither |
| `FiniteRange(a, b)` | a, b > 0; support [0, b) | (1 − x/b)^a | decreasing / constant / increasing for a > 1 / = 1 / < 1 |
| `Uniform(b=1.0)` | = FiniteRange(1, b) | 1 − x/b | constant |
| `PowerFunction(c, b=1.0)` | support [0, b) | 1 − (x/b)^c | increasing / constant / decreasing for c > 1 / = 1 / < 1 |
| `power2x()` | — | PowerFunction(2, 1), i.e. f(x) = 2x | increasing |
| `FromScipy(frozen, density_shape="neither", name=None)` | a frozen scipy.stats law | its logsf | given; double precision only |

`PAPER_PARENTS` is the tuple of the review's five parents.

**Common methods.** All vectorised over x.
- `log_sf`, `log_cdf`, `sf`, `cdf`, `pdf`, `cumhaz` (Λ), `hazard`, `reverse_hazard`. The hazards are computed without forming F̄ or F (closed forms for the built-in families, exp(ln f − ln F̄) otherwise), so they stay finite where F̄ underflows; `hazard` at the lower end of the support is the right limit (it may be ∞, for example Weibull with c < 1; `residual_kl_derivative` and `KRecord.hazard` are then nan at t = lower when the other factor is 0, D47). In general dH/dt at t = lower is returned only where the product of the two right limits is determinate; where it is 0 · ∞ the result is nan, and the derivative should be taken at a t slightly inside the support (panel review A′-R2-N3: for example Weibull(0.5) with (3, 2, 2), PowerFunction(0.5, 2) with (3, 2, 1), and Weibull(2) with (1, 3, 2)).
- `cumhaz_inv(y)` (Λ⁻¹) and `neglogcdf_inv(y)` (the inverse of −ln F).
- `support()`.
- `rvs(size, rng=None)`: draws Λ⁻¹(E) with E ~ Exp(1).
- `s_of_t(t, k, backend="float", dps=30)` = −k ln F̄(t), and `u_of_t(t, k, ...)` = −k ln F(t). Both backends give s = 0 below the support and s = inf at or above its upper end.
- mp versions: `mp_log_sf`, `mp_log_cdf`, `mp_pdf`, `mp_sf` and `mp_cdf`.

**Adding a parent.** Subclass `Parent` and implement:
- `_log_sf`, `_log_cdf`, `_pdf`, `_cumhaz_inv` and `_neglogcdf_inv`, each on the interior of the support (numpy arrays);
- optionally `_logpdf`, `_hazard` and `_reverse_hazard` (closed forms that avoid underflow);
- optionally `mp_log_sf`, `mp_log_cdf` and `mp_pdf`;
- the attributes `name`, `lower`, `upper` and `density_shape`.

Set `mp_capable = False` if there is no mp implementation.

## Records (`krecord_kl.records`)

`KRecord(parent, n, k=1, kind="upper"|"lower")`: the nth upper or lower k-record.

**Methods:**
- `pdf`, `logpdf`, `sf`, `cdf`;
- `hazard` = k λ_F(x) h_n(s) for upper records, and k r_F(x) ρ_n(u) for lower records;
- `reverse_hazard`;
- `to_gamma_scale(x)`: kΛ(x) for upper records, −k ln F(x) for lower records;
- `sample(size, rng=None)`: exact draws by the gamma representation.

## Measures on the t-scale (`krecord_kl.measures`, upper records)

| Function | Value |
|---|---|
| `residual_kl(parent, n, m, k, t, backend="float", dps=30)` | H(f_{n,k}/f_{m,k}; t) = D_{n,m}(s) |
| `past_kl(parent, n, m, k, t, ...)` | H̄(t) = D̄_{n,m}(s) (needs F(t) > 0) |
| `k_vs_l_kl(parent, n, k, l, t, ...)` | H(f_{n,k}/f_{n,l}; t) |
| `residual_kl_derivative(parent, n, m, k, t, ...)` | dH/dt = D′(s) · k λ_F(t) |
| `hazard_ratio(parent, n, m, k, t, ...)` | λ_{n,k}/λ_{m,k} = s^{n−m}Γ(m, s)/Γ(n, s) (the correct c(t)) |
| `reverse_hazard_ratio(parent, n, m, k, t, ...)` | r_{n,k}/r_{m,k} = s^{n−m}γ(m, s)/γ(n, s) |
| `gamma_scale_point(parent, k, t, ...)` | s; raises `ValueError` if F̄(t) = 0 |
| `total_kl(n, m)` | as in the core |

## Corrected bounds (`krecord_kl.bounds`)

Each function returns `Bound(statement, bound, value, holds, informative)`.

| Function | Statement |
|---|---|
| `residual_hazard_bound(parent, n, m, k, t)` | H ≤ ln(λ_n/λ_m) for n < m (informative); H ≥ ln(λ_n/λ_m) for n > m (vacuous) |
| `past_reverse_hazard_bound(parent, n, m, k, t)` | H̄ ≤ ln(r_n/r_m) for n > m (informative); H̄ ≥ ln(r_n/r_m) for n < m (vacuous) |
| `residual_derivative_bound(parent, n, m, k, t)` | Corollary D: H ≤ ρ − 1 − ln ρ, ρ = λ_m/λ_n, for every n ≠ m |

## Characterisation (`krecord_kl.characterization`)

- `invert_D(n, m, h, s_cap=1e12)`: the s with D_{n,m}(s) = h, for 0 < h ≤ H_tot. h up to H_tot(1 + 10⁻¹⁰) is accepted, and h ≥ H_tot gives s = 0. The bracket starts at s = 10⁻³⁰⁰; if D(10⁻³⁰⁰) ≤ h the root lies below it and 0 is returned (D49). `s_cap` bounds the widening of the bracket (the last bracket tried is `s_cap` itself); a root found below the seed is returned even above `s_cap`.
- `recover_survival(h_values, n, m, k, cond_warn=1e6)`: returns `Recovery(sf, s, cond)`, with cond = κ = h/(k|D′(s)|).
- `condition_number(n, m, k, s, h)`.
- `ConditioningWarning`.

## Estimation (`krecord_kl.estimation`)

`estimate_residual_kl(sample, n, m, k, t, level=0.95)` returns `Estimate(value, ci_low, ci_high, level, se_delta, s_hat, sf_hat, n_exceed, n_sample)`. A sample containing NaN raises `ValueError`.
- The interval is the exact Clopper–Pearson interval for F̄(t), mapped through the increasing map p ↦ D(−k ln p).

## Printed formulas (`krecord_kl.paper`)

Every function returns `Claim(statement, claimed, true, holds, note, extra)`.
- `holds` is `True`, `False`, or `None` when the statement makes no claim for the given inputs.
- All functions evaluate in the mp backend at `dps=30` by default.

| Function | Printed item |
|---|---|
| `c_printed`, `c_true`, `c_claim(P, n, m, k, t)` | c(t), line 211 |
| `f_ty_printed`, `f_ty_corrected` | f(t, y), line 231 |
| `theorem_2_2_proof_checks(P, n, m, k, t)` | dict of Claims: first-derivative identity, (2.5) printed and with the bracket restored, f(t, y) printed and corrected |
| `lemma_4_1(P, n, m, k, t)` | Lemma 4.1 |
| `lemma_4_2(P, n, k, l, t)` | Lemma 4.2, (4.3) |
| `eq_4_2(P, n, m, k, t, reading)`, `eq_4_4(...)`, `E_READINGS` | (4.2) and (4.4) under each reading of E(ln ν\*) |
| `eq_4_5(a, b, n, k, l, t)` | (4.5) |
| `eq_4_6(P, n, m, k, t)` | (4.6) |
| `eq_5_3_rhs(P, n, m, k, t)` | right side of (5.3) |
| `bound1_claim`, `bound2_claim`, `bound3_claim(P, n, m, k, t)` | Bounds 1–3 with the paper's f-monotonicity rules |
| `bound3_threshold(n)` | e^{ψ(n)} |
| `example_5_1(n, m, k, a, t)`, `example_5_2(n, m, k, t)` | the two displays of each example |
| `example_thresholds(n=2, k=1, a=1)` | the exact failure thresholds |
| `property3_claim(P, n1, n2, n3, k, t, rates="reverse"\|"hazard")` | Property 3 as printed and corrected |

## Verification (`krecord_kl.verification`)

`run_all(out_dir="results", quick=False, verbose=False)` runs checks C1–C24, writes `verification_results.csv` and `verification_log.txt`, and returns the rows. `FIELDS` lists the CSV columns.

## Plotting (`krecord_kl.plotting`, needs matplotlib)

- `write_all(out_dir)` writes `fig_collapse.png`, `fig_D_curves.png`, `fig_example_5_1.png`, `fig_bounds.png` and `fig_numerics.png`.
- Each figure function (`fig_collapse()` and so on) returns a matplotlib Figure.

## Command line

```text
python -m krecord_kl verify [--quick] [--out DIR] [--verbose]
python -m krecord_kl values
python -m krecord_kl figures [--out DIR]
python -m krecord_kl kl --parent SPEC --n N --m M [--k K] --t T [--mp DPS]
```

SPEC is one of `exp:RATE`, `weibull:C[,SCALE]`, `finite:A,B`, `uniform:B` or `power:C[,B]`. The same commands are installed as the `krecord-kl` console script. In Python, `krecord_kl.cli.main(argv=None)` runs the same commands (it returns the exit status), and `krecord_kl.cli.parse_parent(spec)` turns a SPEC string into a parent object. A domain error in `kl` (for example t outside the support) is printed as one line on stderr, with exit status 2.

## Scripts (`scripts/`)

- `calibrate.py [--out DIR] [--skip-timing]`: writes every file in `results/calibration/`.
- `dev_measurements.py [--out FILE]`: writes `results/dev_measurements.csv`, the development measurements quoted in the documents.
- `build_docs_html.py [--out FILE] [--commit ID]`: the single-file HTML edition of the documentation.
- `build_reports_html.py [--out FILE] [--commit ID]`: the single-file HTML edition of the four case-study reports (D81).
- `build_docs_latex.py [--pandoc PATH] [--lualatex PATH] [--no-pdf]`: the LaTeX editions, one LaTeX file per Markdown document under `latex/documents/` and the two books `latex/documentation.pdf` and `latex/case-studies.pdf`; `--one FILE.md [--out FILE.tex] [--pdf]` converts a single Markdown file into a self-contained LaTeX document (D95).
- `review_verify_kl_krecords.py`: the review's verification script, unchanged.
