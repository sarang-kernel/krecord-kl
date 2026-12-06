# Lean 4 cross-check: machine-checked proofs of the elementary results behind the corrections

This folder is a Lean 4 project (`KRecordKL`) that proves, with Mathlib, the elementary
algebra and inequalities on which `docs/theory.md` and `docs/corrections.md` rest. Analytic facts
about the incomplete gamma functions that are not formalised enter every theorem as explicit
hypotheses. There are no axioms and no `sorry`.

## 1. Result

| Quantity | Value | Source |
|---|---|---|
| Modules | 7 (`Phi`, `ChainRule`, `Bounds`, `UpperGamma`, `CorollaryD`, `LargeS`, `PropB`) | `KRecordKL.lean` |
| Theorems | 66 | `audit_axioms.csv` (one row per `theorem`) |
| Build | `Build completed successfully (18266 jobs).`, exit code 0 | `logs/build_b5.log` |
| Axioms of every theorem | exactly `propext`, `Classical.choice`, `Quot.sound` (66 of 66) | `audit_output.txt`, `audit_axioms.csv` |
| `sorryAx` | none | `audit_axioms.csv` (status `ok` for all 66) |
| Custom axioms | none | same |
| `sorry` / `admit` / `axiom` keywords in the sources | none | `audit.py` keyword scan (printed `keyword hits []`) |

The three axioms are Lean's standard ones; every Mathlib result about real numbers depends on them.

## 2. Versions and where it was built

| Component | Version | Source |
|---|---|---|
| elan | 4.5.0 (36ddaff58 2026-11-30) | `logs/setup.log` |
| Lean | 4.36.0, commit 611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9 (`lean-toolchain`: `leanprover/lean4:v4.36.0`) | `logs/setup.log` |
| Lake | 5.0.0-src+611c117 | `logs/setup.log` |
| Mathlib | tag `v4.36.0`, commit fc4f59e577feb1a4956671bc04ac18aaaf8cd842 | `lake-manifest.json` |
| Mathlib prebuilt cache | 9117 files downloaded and decompressed (`lake exe cache get`) | `logs/setup.log` |

v4.36.0 was the newest non-rc Mathlib release tag when the project was set up
(`git ls-remote --tags` on 1 December 2026).

**Build host.** The sandboxed shell on the local Windows machine could not be started during this
work (every attempt failed while arming the folder grants). The install and the build were
therefore run on a remote Linux build host (CPU only, `nice -n 10`, pinned to 16 cores with
`taskset -c 0-15`), in the run folder

    $RUN/

(`$RUN` stands for that run folder; host-specific paths in `logs/` and `remote/` were replaced by
`$RUN` and `$DATA_ROOT` before the files were added to the repository), which holds `elan/` (ELAN_HOME and toolchains), `cache/` (XDG_CACHE_HOME, MATHLIB_CACHE_DIR),
`lean/` (this project with its `.lake`), the scripts and the logs. The folder is kept in place.
The sources in this folder are the single source of truth. After the last build (b5) and the
axiom audit, `sha256sum` on the host was run on each of the 11 source files, and every hash
matched the SHA-256 of the local copy. Before each build the sources were uploaded as one
tarball whose SHA-256 was checked on arrival.

## 3. How to reproduce

    # inside crosscheck/lean, with elan on PATH
    lake exe cache get        # prebuilt Mathlib
    lake build                # builds KRecordKL
    python3 audit.py lake     # #print axioms for every theorem, keyword scan, statements

`audit.py` collects every `theorem` from `KRecordKL/*.lean`, writes `Audit.lean`
(`#print axioms` for each) and `Statements.lean` (`#check @name` for each), runs both with
`lake env lean`, and writes `audit_output.txt`, `audit_axioms.csv` and `statements_output.txt`.
It exits with code 1 if any theorem depends on `sorryAx` or on an axiom other than the three
standard ones, if a keyword `sorry`, `admit` or `axiom` occurs outside comments, or if Lean
reports an error. `remote/setup_lean.sh` and `remote/build_lean.sh` are the scripts that were run on
the build host.

## 4. Conventions

All statements are on the gamma scale `s = -k ln F̄(t)`, with `d = n - m`, as in
`docs/theory.md` §1. The incomplete gamma values enter as real numbers or as abstract functions
`ℝ → ℝ`:

* `Dval n m Gn Gm μ = ln(Gm/Gn) + (n - m) μ`, with `Gn = Γ(n,s)`, `Gm = Γ(m,s)`,
  `μ = J_n(s)/Γ(n,s) = E[ln U | U > s]`; with `γ` in place of `Γ` and `μbar = E[ln U | U < s]` it is
  the past measure `D̄`.
* `Dfun n m Gn Gm J u = ln(Gm u / Gn u) + (n - m) J(u)/Gn(u)`, with functions `Gn = Γ(n,·)`,
  `Gm = Γ(m,·)`, `J = J_n`.
* `haz a s G = s^(a-1) e^(-s)/G` and `hfun a G u = u^(a-1) e^(-u)/G(u)`: the hazard rate `h_a`
  of Gamma(a, 1) (with `G = γ`: the reverse hazard rate). On the t-scale
  `λ_{a,k}(t) = c · h_a(s)` with `c = k λ_F(t) > 0`, the same for both orders.
* `phi ρ = ρ - 1 - ln ρ`.
* `upperGamma a s = ∫_s^∞ e^(-u) u^(a-1) du` (the only incomplete gamma function defined as an
  integral here).

Real powers are `Real.rpow`, so `n`, `m`, `k` are real, as in the library.

## 5. Theorems

Each row gives the Lean name (namespace `KRecordKL`), the informal statement, the hypotheses
beyond positivity of the quantities that are divided by or logged, and where the result is used.
"T" is `docs/theory.md`, "C" is `docs/corrections.md`. The elaborated statements are in
`statements_output.txt`.

### (a) `ρ - 1 - ln ρ` (`KRecordKL/Phi.lean`, 6 theorems)

| Lean name | Statement | Hypotheses | Used in |
|---|---|---|---|
| `phi_nonneg` | `ρ - 1 - ln ρ ≥ 0` | `ρ > 0` | T §6 Corollary D (the bound is non-negative); T §2(c) limits of the k-versus-l measure |
| `phi_eq_zero_iff` | `ρ - 1 - ln ρ = 0 ↔ ρ = 1` | `ρ > 0` | same |
| `phi_pos_of_ne_one` | `ρ - 1 - ln ρ > 0` | `ρ > 0`, `ρ ≠ 1` | same |
| `phi_one` | `phi 1 = 0` | none | used by `phi_eq_zero_iff` |
| `phi_lt_neg_log` | `ρ - 1 - ln ρ < -ln ρ` | `ρ < 1` | T §6 "for n < m … Corollary D is sharper than Bound 1"; C §7 Bound 1 replacement text |
| `neg_log_eq_log_inv` | `-ln ρ = ln ρ⁻¹` | none | rewriting Bound 1 as `ln(λ_n/λ_m)` with `ρ = λ_m/λ_n` |

### (b) Corrected bounds, Bound 3, examples (`KRecordKL/Bounds.lean`, 19 theorems; `KRecordKL/UpperGamma.lean`, 5 theorems)

| Lean name | Statement | Hypotheses (analytic inputs in bold) | Used in |
|---|---|---|---|
| `log_rpow_mul_div` | `ln(s^d Gm/Gn) = d ln s + ln(Gm/Gn)` | `s, Gm, Gn > 0` | all bounds |
| `haz_ratio` | `h_n(s)/h_m(s) = s^(n-m) Γ(m,s)/Γ(n,s)` | `s, Gn, Gm > 0` | T §6 Bound 1; C §2 corrected `c(t)`; C §7 |
| `density_ratio` | `f_{n,k}/f_{m,k} = k^(n-m) Γ(m)/Γ(n) · Λ^(n-m)` from the record density (1.4) | `k, Λ, F̄, f, Γ(n), Γ(m) > 0` | T §6 "Monotone likelihood ratio", (5.2) |
| `mlr_increasing` | `Λ ↦ C Λ^d` strictly increasing on `[0,∞)` | `d > 0`, `C > 0` | T §6, C §7 item 1 ("if f is increasing" is superfluous) |
| `mlr_decreasing` | `Λ ↦ C Λ^d` strictly decreasing on `(0,∞)` | `d < 0`, `C > 0` | same |
| `bound1_gamma` | `D_{n,m}(s) ≤ ln(s^(n-m) Γ(m,s)/Γ(n,s))` | `n ≤ m`; **`ln s ≤ μ`** | T §6 Bound 1 corrected; C §7 replacement text |
| `bound1_corrected` | `H(t) ≤ ln(λ_{n,k}(t)/λ_{m,k}(t))` | `n ≤ m`, `c > 0`; **`ln s ≤ μ`** | same (t-scale form) |
| `bound1_rhs_nonneg` | the right side of Bound 1 is `≥ 0` | **`s^(m-n) Γ(n,s) ≤ Γ(m,s)`** (true for `n ≤ m`) | T §6 "with a positive right side" |
| `bound1_reverse_vacuous` | for `n ≥ m`: `ln(λ_n/λ_m) ≤ H` and `ln(λ_n/λ_m) ≤ 0` | `m ≤ n`; **`ln s ≤ μ`**, **`s^(n-m) Γ(m,s) ≤ Γ(n,s)`** | T §6 "For n > m the inequality reverses … weaker than H ≥ 0"; C §7 item 2; C9 |
| `example51_first_display_false` | a positive `H` is not `≤ ln(λ_n/λ_m)` when the latter is `≤ 0` | **`H > 0`** (Property 1 / Proposition B), **`s^(n-m) Γ(m,s) ≤ Γ(n,s)`** | T §9 Example 5.1 first display; C §8; C12, C14 |
| `bound2_gamma` | `D̄_{n,m}(s) ≤ ln(s^(n-m) γ(m,s)/γ(n,s))` | `m ≤ n`; **`μbar ≤ ln s`** | T §6 Bound 2 corrected; C §7 replacement text; C10 |
| `bound2_corrected` | `H̄(t) ≤ ln(r_{n,k}(t)/r_{m,k}(t))` | `m ≤ n`, `c > 0`; **`μbar ≤ ln s`** | same (t-scale form) |
| `log_density_ratio` | `ln(f_{n,k}/f_{m,k}) = ln Γ(m) - ln Γ(n) + (n - m) ln(kΛ)` | `k, Λ, Γ(m), Γ(n) > 0` | T §6 Bound 3; C §7 Bound 3 |
| `bound3_iff` | for `n > m`: `H_tot ≤ ln(f_n/f_m) ↔ e^{ψ(n)} ≤ s` | `s > 0`, `m < n`; `H_tot = ln Γ(m) - ln Γ(n) + (n - m) ψ(n)` is written out in the statement | T §6 Bound 3 ("holds exactly when s ≥ e^{ψ(n)}"); C §7; C16 |
| `bound3_reverse_iff` | for `n > m`: `H_tot ≥ ln(f_n/f_m) ↔ s ≤ e^{ψ(n)}` | `s > 0`, `m < n` | T §9 Example 5.1 second display; C §8 |
| `bound3_rhs_surjective` | `ln Γ(m) - ln Γ(n) + d ln s` takes every real value on `s > 0` | `d ≠ 0` | T §6 "takes every real value as t varies" |
| `bound3_false` | for every constant `H_tot` there are `s > 0` with the right side below it and `s > 0` with it above | `d ≠ 0` | T §6 "Bound 3 is false"; C §7 |
| `example51_threshold` | `k a t ≤ e^{ψ(n)} ↔ t ≤ e^{ψ(n)}/(k a)` | `k, a > 0` | T §9 Example 5.1 ("fails for t > e^{ψ(n)}/(ka)"); C14 |
| `example52_threshold` | for `0 ≤ t < 1`: `c ≤ -k ln(1 - t²) ↔ t ≥ √(1 - e^{-c/k})` | `k > 0` | T §9 Example 5.2 (with `c = e^{ψ(n)}`); C14 |
| `integrableOn_upperGamma` | `u ↦ e^{-u} u^{a-1}` is integrable on `(s, ∞)` | `a > 0`, `s ≥ 0` | from Mathlib's `Real.GammaIntegral_convergent` |
| `upperGamma_pos` | `Γ(a, s) > 0` | `a > 0`, `s ≥ 0` | positivity inputs of the bounds |
| `upperGamma_comparison` | `s^(n-m) Γ(m, s) ≤ Γ(n, s)` | `0 < m ≤ n`, `s > 0` | T §6 "because Γ(n, s) ≥ s^{n−m}Γ(m, s)" |
| `bound1_reverse_vacuous_upperGamma` | `bound1_reverse_vacuous` with `Gn, Gm` the integrals | `0 < m ≤ n`, `s > 0`; **`ln s ≤ μ`** | T §6, C §7 item 2 |
| `bound1_rhs_nonneg_upperGamma` | `bound1_rhs_nonneg` with `Gn, Gm` the integrals | `0 < n ≤ m`, `s > 0` | T §6 |

### (b) Derivative formula and Corollary D (`KRecordKL/CorollaryD.lean`, 9 theorems)

| Lean name | Statement | Hypotheses (analytic inputs in bold) | Used in |
|---|---|---|---|
| `hfun_pos` | `h_a(s) > 0` | `s > 0`, `Γ(a,s) > 0` | Corollary D |
| `log_hazard_ratio` | `ln(h_m/h_n) = (m - n) ln s - ln(Γ(m,s)/Γ(n,s))` | `s, Γ(n,s), Γ(m,s) > 0` | T §4 derivative formula, step 2 |
| `mu_minus_log_identity` | `d(μ - ln s) = D + ln r`, `r = h_m/h_n` | same | T §4 step 2 |
| `derivative_forms_agree` | `h_n - h_m + d h_n (μ - ln s) = h_n [D - (r - 1 - ln r)]` | same | T §4 steps 1–3 |
| `hasDerivAt_Dfun` | `D'(s) = h_n(s) [D(s) - (r - 1 - ln r)]` | **`Γ(n,·)' = -s^{n-1}e^{-s}`, `Γ(m,·)' = -s^{m-1}e^{-s}`, `J_n' = -s^{n-1}e^{-s} ln s` at `s`** (fundamental theorem of calculus); `s > 0` | T §4 derivative formula; the paper's first-derivative identity (lines 201–202); C §2; C5 |
| `hasDerivAt_nonpos_of_antitoneOn` | a function non-increasing near `x` with derivative `f'` at `x` has `f' ≤ 0` | none | Corollary D ("By Proposition B, D′ ≤ 0") |
| `corollaryD` | `D_{n,m}(s) ≤ r - 1 - ln r` | the derivative hypotheses above; **`D` non-increasing on `(0,∞)`** (Proposition B, weak form); `s > 0` | T §6 Corollary D; C §7 Bound 1 replacement text |
| `corollaryD_tscale` | `H(t) ≤ ρ - 1 - ln ρ`, `ρ = λ_{m,k}(t)/λ_{n,k}(t)` | same, and `c = k λ_F(t) > 0` | T §6 Corollary D (t-scale) |
| `corollaryD_sharper_than_bound1` | `ρ < 1` and `ρ - 1 - ln ρ < -ln ρ` | **`s^(m-n) Γ(n,s) < Γ(m,s)`** (strict comparison; for `n < m`) | T §6 "for n < m … sharper than Bound 1" |

### (c) Decomposition (4.6), the chain rule for KL (`KRecordKL/ChainRule.lean`, 4 theorems)

| Lean name | Statement | Hypotheses | Used in |
|---|---|---|---|
| `block_identity` | `P · KL(p|S ‖ q|S) + P ln(P/Q) = Σ_S p ln(p/q)` | `P = p(S) ≠ 0`, `Q = q(S) ≠ 0`, `p x ≠ 0 → q x ≠ 0` on `S` | building block |
| `kl_chain_rule` | `KL(p‖q) = P·KL(p|S‖q|S) + P ln(P/Q) + P'·KL(p|Sᶜ‖q|Sᶜ) + P' ln(P'/Q')` on a finite type split into `S` and `Sᶜ` | nonzero block masses; absolute continuity | T §2(f); C §1 item 3; C §6 Remark 4.2; C11 |
| `mass_compl` | `p(Sᶜ) = 1 - p(S)` | `Σ p = 1` | `eq_4_6` |
| `eq_4_6` | `H_tot = F_n H̄ + F_n ln(F_n/F_m) + (1 - F_n) H + (1 - F_n) ln((1 - F_n)/(1 - F_m))` | `p`, `q` probability vectors, `q > 0`, `0 < F_n, F_m < 1` | T §2(f), (4.6) verbatim |

Here `S` plays `{X ≤ t}`, `Sᶜ` plays `{X > t}`, `F_a = F_{a,k}(t)` is the mass of `S`, `H̄` is the
past part and `H` the residual part. The first two terms are the divergence of the indicator of
`{X ≤ t}`. **The continuous case is the same algebra:** the proof uses only
`ln(xy) = ln x + ln y` for `x, y ≠ 0`, distributivity and `∫_S + ∫_{Sᶜ} = ∫`, so with sums replaced
by integrals against the densities `f_{n,k}`, `f_{m,k}` each step holds unchanged (given that the
three divergences are finite). The measure-theoretic version is not formalised here.

### (d) Large-s coefficients (`KRecordKL/LargeS.lean`, 16 theorems)

| Lean name | Statement | Hypotheses | Used in |
|---|---|---|---|
| `gbinom_zero`, `gbinom_one`, `gbinom_two`, `gbinom_three` | values of the generalised binomial coefficient `C(a, i)` for `i ≤ 3` | none | binomial series |
| `numCoeff_00` … `numCoeff_30` (9 theorems) | coefficients `C(n-1, i)(i+j)!` of `N_j(ε)` for `i + j ≤ 3` | none | (H1) |
| `large_s_moments` | `E[V] = 1 + (n-1)ε + (n-1)(n-3)ε² + …`, `E[V²] = 2 + 4(n-1)ε + …`, `E[V³] = 6 + …` | (H1) | T §4 large-s expansion |
| `large_s_coefficients` | `c₁ = 0`, `c₂ = d²/2`, `c₃ = d²(n - 3) - d³/3` | (H1)–(H5) below | T §4: `D = d²/(2s²) + [d²(n − 3) − d³/3]/s³ + O(s⁻⁴)`; C §2 Proposition B replacement text; C6, C19 |
| `large_s_coefficients_2_1` | for `(n, m) = (2, 1)`: `c₂ = 1/2`, `c₃ = -4/3` | none | T §4 example "(2, 1) gives 1/2, −4/3, …" |

The expansions, taken as hypotheses on the coefficients up to order `ε³` (`ε = 1/s`, `V = U - s`
given `U > s`):

* (H1) `N₀ · E[V^j] = N_j` coefficientwise, with `N_j = Σ_i C(n-1, i)(i + j)! εⁱ`;
* (H2) `E[(1 + εV)^{-d}] = Σ_j C(-d, j) ε^j E[V^j]`;
* (H3) `E[ln(1 + εV)] = Σ_j (-1)^{j+1}/j · ε^j E[V^j]`;
* (H4) `ln(1 + X) = X - X²/2 + X³/3 - …` for `X` without constant term;
* (H5) `D = ln E[(1 + εV)^{-d}] + d E[ln(1 + εV)]`.

The conclusion is an identity of polynomials in `n` and `m`.

### (e) Sign argument of Proposition B (`KRecordKL/PropB.lean`, 7 theorems)

| Lean name | Statement | Hypotheses (analytic inputs in bold) | Used in |
|---|---|---|---|
| `centred_cumulant` | `ln E exp(-d(X - EX)) = d EX + ln E e^{-dX}` on a probability space | **`e^{-dX}` integrable** | T §4 Step 1 |
| `D_eq_centred_cumulant` | `ln(Γ(m,s)/Γ(n,s)) + d μ = ln E exp(-d(X_s - EX_s))` | **`E e^{-dX_s} = Γ(m,s)/Γ(n,s)`**, **`EX_s = μ`**, integrability | T §4 Step 1 |
| `chebyshev_monotoneOn` | `E[f(Y) β(Y)] ≥ 0` for `f` monotone, `β` monotone on a set `K` carrying `Y`, `E β(Y) = 0` | integrability of `β(Y)` and `f(Y)β(Y)` | T §4 Step 4 (Chebyshev) |
| `propB_sign_integral` | `E exp(-d(Y - EY)) < E exp(-d(φ(Y) - Eφ(Y)))` | `d ≠ 0`; **`φ(y) - y` strictly increasing on `K`** (Step 3); **`Y` not a.s. constant**; **integrability** of `Y`, `φ(Y)`, `g(A)`, `g(A + B)`, `g'(A) B` | T §4 Steps 4–5 |
| `propB_sign` | `D(s') < D(s)` in the form `ln E exp(-d(X - EX))`, `X_{s'} = Y`, `X_s = φ(Y)` | same | T §4 Step 5 |
| `propB_strictAnti` | `D` strictly decreasing on `[0, ∞)` | `d ≠ 0`; **for every `0 ≤ s < s'` a `PropBInput`**: the law of `X_{s'}`, the map `φ` with `X_s =d φ(X_{s'})`, the facts above, and `D(s)`, `D(s')` in centred cumulant form | T §4 Proposition B; C §2 replacement text; C6 |
| `strictMonoOn_sub_id` | `φ' > 1` on the interior of a convex `K` implies `φ(x) - x` strictly increasing on `K` | `φ` continuous on `K`, differentiable on its interior | T §4 Step 3, last implication |

The proof follows the document: the tangent inequality for `g(x) = e^{-dx}` (from
`e^x ≥ 1 + x`, strict for `x ≠ 0`) gives `E g(A + B) ≥ E g(A) + E[g'(A) B]`; `g'(A)` and `B` are
non-decreasing functions of `Y`, so `E[g'(A) B] ≥ 0` (Chebyshev, proved by a crossing-point
argument at `y₀ = sup{y ∈ K : β(y) < 0}`); and the remainder `g(A + B) - g(A) - g'(A)B` has
positive integral because `B ≠ 0` with positive probability, which follows from the strict
monotonicity of `φ(y) - y` and the non-degeneracy of `Y`. Both signs of `d` are covered.

## 6. What is proved, what is assumed, what is out of scope

**Proved (no hypotheses beyond the statement):**
`ρ - 1 - ln ρ ≥ 0` with equality only at 1; the hazard-ratio, density-ratio and log identities;
monotone likelihood ratio; the exact range of validity of Bound 3 and its falsity; the thresholds
of Examples 5.1 and 5.2; the chain rule (4.6) for finitely supported distributions; Chebyshev's
covariance inequality for one variable; the tangent-inequality and strictness argument of
Proposition B; the polynomial algebra of `c₁, c₂, c₃`; `Γ(a, s) > 0` and
`s^{n-m} Γ(m, s) ≤ Γ(n, s)` from the integral definition.

**Assumed (explicit hypotheses):**
1. `E[ln U | U > s] ≥ ln s` and `E[ln U | U < s] ≤ ln s` (Bounds 1 and 2).
2. For the abstract-function forms: positivity of `Γ(n,s)`, `Γ(m,s)`, `γ(n,s)`, `γ(m,s)`; the
   comparison `s^{n-m} Γ(m,s) ≤ Γ(n,s)` (proved separately for the integral in `UpperGamma`); its
   strict form for Corollary D's sharpness.
3. The derivatives of `Γ(n,·)`, `Γ(m,·)`, `J_n` at `s` (Corollary D).
4. Proposition B in weak form (`D` non-increasing) for Corollary D.
5. For Proposition B: the dispersive-order coupling `X_s =d φ(X_{s'})` with `φ(y) - y` strictly
   increasing on the support (Steps 2–3: log-concavity of `exp(n x - eˣ)`, increasing hazard,
   quantile comparison), the integrability of the five quantities, non-degeneracy, and the
   identifications `E e^{-dX_s} = Γ(m,s)/Γ(n,s)`, `E X_s = μ`.
6. For the large-s coefficients: the formal power-series expansions (H1)–(H5).
7. `H > 0` in `example51_first_display_false`.

**Out of scope (not formalised):** the incomplete gamma functions beyond the two facts in
`UpperGamma` (in particular `J_n`, the derivatives, `γ`); Proposition A (the gamma-scale
reduction and invariance of KL under a common bijection); Steps 2–3 of Proposition B; the
strict-derivative remark `D'(s) < 0`; the limits `D(0) = H_tot`, `D(s) → 0`; Corollary C
(inversion); the asymptotic (non-convergent) nature of the large-s series and its remainder; the
measure-theoretic chain rule; Property 3; the k-versus-l measure; the estimator of §10.

## 7. Findings on the documents

No statement in `docs/theory.md` or `docs/corrections.md` that was formalised turned out to be
false. The algebra of `c₂ = d²/2` and `c₃ = d²(n - 3) - d³/3`, the derivative formula, the
identity `d(μ - ln s) = D + ln r`, the Bound 3 threshold `s ≥ e^{ψ(n)}` and the Example 5.2
threshold `t ≥ √(1 − exp(−e^{ψ(n)}/k))` are all confirmed exactly. Four places are imprecise:

1. **Corollary D needs `s > 0`.** T §6 states `H(t) ≤ ρ - 1 - ln ρ` "for every n ≠ m". At `s = 0`
   (`F̄(t) = 1`) the ratio `r = h_m(0)/h_n(0)` is `0/0`, `0` or `∞` depending on `n` and `m`, and
   on the t-scale `ρ = λ_m/λ_n` also needs `λ_F(t) > 0`. The Lean statement assumes `s > 0` and
   `c = k λ_F(t) > 0`; the text should say "for every t with `0 < F̄(t) < 1` and `f(t) > 0`".
2. **Proposition B, Step 4, uses more integrability than Step 1 states.** Step 1 checks that
   `E e^{-dX_s}` is finite; Step 4 also needs `E|g'(A) B| < ∞` and `E|φ(Y)| < ∞` to split
   `E g(A + B)`. These hold for truncated gamma laws (all moments of `U` and `U^{-d}` are finite),
   but the text does not say so. `propB_sign_integral` lists them as hypotheses.
3. **Proposition B, Step 3: `φ` lives on the support.** `φ = Q_s ∘ Q_{s'}^{-1}` is defined on the
   support `(ln s', ∞)` of `X_{s'}`, so "`φ(x) − x` strictly increasing" holds there, not on ℝ.
   The Lean statements use a set `K` carrying `Y`; the argument is unaffected.
4. **(4.6) needs `0 < F_{n,k}(t), F_{m,k}(t) < 1`** for the conditional (past and residual) laws
   to exist; T §2(f) leaves this implicit. `eq_4_6` assumes it.

In addition, T §6 says the right side of the corrected Bound 1 is positive for `n < m`. The
formalised statements prove `≥ 0` (`bound1_rhs_nonneg_upperGamma`); strict positivity needs the
strict integral comparison for `s > 0`, which is true but not formalised.

## 8. Files

| File | Content |
|---|---|
| `lakefile.toml`, `lean-toolchain`, `lake-manifest.json` | project, toolchain pin, resolved dependency revisions |
| `KRecordKL.lean` | root module |
| `KRecordKL/Phi.lean` | (a) |
| `KRecordKL/Bounds.lean`, `KRecordKL/UpperGamma.lean` | (b) bounds, Bound 3, examples, incomplete-gamma facts |
| `KRecordKL/CorollaryD.lean` | (b) derivative formula and Corollary D |
| `KRecordKL/ChainRule.lean` | (c) |
| `KRecordKL/LargeS.lean` | (d) |
| `KRecordKL/PropB.lean` | (e) |
| `audit.py` | axiom audit, keyword scan, statement listing |
| `Audit.lean`, `audit_output.txt`, `audit_axioms.csv` | `#print axioms` for all 66 theorems and its parsed table |
| `Statements.lean`, `statements_output.txt` | elaborated statement of every theorem |
| `logs/setup.log` | elan, toolchain and Mathlib cache installation |
| `logs/build_b1.log` … `logs/build_b5.log` | the five builds: b1 failed (renamed Mathlib lemmas, a `simp` normal form, a dependent rewrite), b2 failed (a misplaced `omit`), b3–b5 succeeded |
| `remote/setup_lean.sh`, `remote/build_lean.sh` | scripts run on the build host |

Build outputs (`.lake/`, `.olean` files) are not included; they remain in the run folder on the
build host.
