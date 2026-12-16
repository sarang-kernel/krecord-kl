import Mathlib

/-!
# Exact algebra of the large-s coefficients `c₂ = d²/2`, `c₃ = d²(n - 3) - d³/3`

`docs/theory.md` §4 (large-s expansion). With `ε = 1/s` and `V = U - s` given `U > s`,
`U ~ Gamma(n, 1)`, the law of `V` has density proportional to `(1 + εv)^(n-1) e^(-v)`, and

  D = ln E[(1 + εV)^(-d)] + d E[ln(1 + εV)],   d = n - m.

The expansions used there are, as formal power series in `ε`:

* (H1) `E[V^j] = N_j/N_0`, `N_j = Σ_i C(n-1, i) (i + j)! ε^i` (binomial series of
  `(1 + εv)^(n-1)` integrated term by term against `e^(-v)`); as power series this is
  `N_0 · E[V^j] = N_j`, i.e. a Cauchy-product identity for the coefficients;
* (H2) `E[(1 + εV)^(-d)] = Σ_j C(-d, j) ε^j E[V^j]` (binomial series);
* (H3) `E[ln(1 + εV)] = Σ_j (-1)^(j+1)/j · ε^j E[V^j]` (logarithmic series);
* (H4) `ln(1 + X) = X - X²/2 + X³/3 - …` for a series `X` without constant term;
* (H5) `D = ln E[(1 + εV)^(-d)] + d E[ln(1 + εV)]`.

These are taken as hypotheses on the coefficients up to order `ε³`; the theorem is the exact
polynomial algebra in `n, m` that turns them into `c₁ = 0`, `c₂ = d²/2`, `c₃ = d²(n - 3) - d³/3`.
Analytic justification of the term-by-term expansion (it is asymptotic, not convergent) is out
of scope.
-/

namespace KRecordKL

/-- Generalised binomial coefficient `C(a, i) = a (a - 1) ⋯ (a - i + 1) / i!`. -/
noncomputable def gbinom (a : ℝ) : ℕ → ℝ
  | 0 => 1
  | i + 1 => gbinom a i * (a - i) / (i + 1)

theorem gbinom_zero (a : ℝ) : gbinom a 0 = 1 := rfl

theorem gbinom_one (a : ℝ) : gbinom a 1 = a := by
  simp [gbinom]

theorem gbinom_two (a : ℝ) : gbinom a 2 = a * (a - 1) / 2 := by
  simp [gbinom]
  ring

theorem gbinom_three (a : ℝ) : gbinom a 3 = a * (a - 1) * (a - 2) / 6 := by
  simp [gbinom]
  ring

/-- Coefficient of `ε^i` in `N_j(ε) = Σ_i C(n-1, i) (i + j)! ε^i`. -/
noncomputable def numCoeff (n : ℝ) (j i : ℕ) : ℝ := gbinom (n - 1) i * (Nat.factorial (i + j) : ℝ)

theorem numCoeff_00 (n : ℝ) : numCoeff n 0 0 = 1 := by simp [numCoeff, gbinom]
theorem numCoeff_01 (n : ℝ) : numCoeff n 0 1 = n - 1 := by simp [numCoeff, gbinom]
theorem numCoeff_02 (n : ℝ) : numCoeff n 0 2 = (n - 1) * (n - 2) := by
  have hf : ((Nat.factorial (2 + 0) : ℕ) : ℝ) = 2 := by norm_num [Nat.factorial]
  rw [numCoeff, gbinom_two, hf]
  ring
theorem numCoeff_10 (n : ℝ) : numCoeff n 1 0 = 1 := by simp [numCoeff, gbinom]
theorem numCoeff_11 (n : ℝ) : numCoeff n 1 1 = 2 * (n - 1) := by
  simp [numCoeff, gbinom_one, Nat.factorial]
  ring
theorem numCoeff_12 (n : ℝ) : numCoeff n 1 2 = 3 * (n - 1) * (n - 2) := by
  simp [numCoeff, gbinom_two, Nat.factorial]
  ring
theorem numCoeff_20 (n : ℝ) : numCoeff n 2 0 = 2 := by
  simp [numCoeff, gbinom, Nat.factorial]
theorem numCoeff_21 (n : ℝ) : numCoeff n 2 1 = 6 * (n - 1) := by
  simp [numCoeff, gbinom_one, Nat.factorial]
  ring
theorem numCoeff_30 (n : ℝ) : numCoeff n 3 0 = 6 := by
  simp [numCoeff, gbinom, Nat.factorial]

/-- **Large-s coefficients.** Let `μ_{j,i}` be the coefficient of `ε^i` in `E[V^j]`, `e_k`, `l_k`,
`g_k` and `c_k` the coefficients of `ε^k` in `E[(1 + εV)^(-d)]`, `E[ln(1 + εV)]`,
`ln E[(1 + εV)^(-d)]` and `D`. If they satisfy the expansions (H1)–(H5) up to order `ε³`, then
`c₁ = 0`, `c₂ = d²/2` and `c₃ = d²(n - 3) - d³/3`, with `d = n - m`. -/
theorem large_s_coefficients (n m : ℝ)
    (μ10 μ11 μ12 μ20 μ21 μ30 : ℝ)
    -- (H1) `N_0 · E[V^j] = N_j`, coefficients of `ε^i`, `i + j ≤ 3`
    (hM10 : μ10 * numCoeff n 0 0 = numCoeff n 1 0)
    (hM11 : μ10 * numCoeff n 0 1 + μ11 * numCoeff n 0 0 = numCoeff n 1 1)
    (hM12 : μ10 * numCoeff n 0 2 + μ11 * numCoeff n 0 1 + μ12 * numCoeff n 0 0
      = numCoeff n 1 2)
    (hM20 : μ20 * numCoeff n 0 0 = numCoeff n 2 0)
    (hM21 : μ20 * numCoeff n 0 1 + μ21 * numCoeff n 0 0 = numCoeff n 2 1)
    (hM30 : μ30 * numCoeff n 0 0 = numCoeff n 3 0)
    -- (H2) binomial series of `(1 + εV)^(-d)`
    (e1 e2 e3 : ℝ)
    (hE1 : e1 = gbinom (-(n - m)) 1 * μ10)
    (hE2 : e2 = gbinom (-(n - m)) 1 * μ11 + gbinom (-(n - m)) 2 * μ20)
    (hE3 : e3 = gbinom (-(n - m)) 1 * μ12 + gbinom (-(n - m)) 2 * μ21
      + gbinom (-(n - m)) 3 * μ30)
    -- (H3) logarithmic series of `ln(1 + εV)`
    (l1 l2 l3 : ℝ)
    (hL1 : l1 = μ10) (hL2 : l2 = μ11 - μ20 / 2) (hL3 : l3 = μ12 - μ21 / 2 + μ30 / 3)
    -- (H4) `ln(1 + X)` for `X = e1 ε + e2 ε² + e3 ε³ + …`
    (g1 g2 g3 : ℝ)
    (hG1 : g1 = e1) (hG2 : g2 = e2 - e1 ^ 2 / 2) (hG3 : g3 = e3 - e1 * e2 + e1 ^ 3 / 3)
    -- (H5) `D = ln E[(1 + εV)^(-d)] + d E[ln(1 + εV)]`
    (c1 c2 c3 : ℝ)
    (hC1 : c1 = g1 + (n - m) * l1) (hC2 : c2 = g2 + (n - m) * l2)
    (hC3 : c3 = g3 + (n - m) * l3) :
    c1 = 0 ∧ c2 = (n - m) ^ 2 / 2 ∧ c3 = (n - m) ^ 2 * (n - 3) - (n - m) ^ 3 / 3 := by
  rw [numCoeff_00, numCoeff_10] at hM10
  rw [numCoeff_01, numCoeff_00, numCoeff_11] at hM11
  rw [numCoeff_02, numCoeff_01, numCoeff_00, numCoeff_12] at hM12
  rw [numCoeff_00, numCoeff_20] at hM20
  rw [numCoeff_01, numCoeff_00, numCoeff_21] at hM21
  rw [numCoeff_00, numCoeff_30] at hM30
  have h10 : μ10 = 1 := by linarith
  have h11 : μ11 = n - 1 := by rw [h10] at hM11; linarith
  have h12 : μ12 = (n - 1) * (n - 3) := by
    rw [h10, h11] at hM12
    linear_combination hM12
  have h20 : μ20 = 2 := by linarith
  have h21 : μ21 = 4 * (n - 1) := by
    rw [h20] at hM21
    linear_combination hM21
  have h30 : μ30 = 6 := by linarith
  rw [gbinom_one] at hE1 hE2 hE3
  rw [gbinom_two] at hE2 hE3
  rw [gbinom_three] at hE3
  subst hC1 hC2 hC3 hG1 hG2 hG3 hL1 hL2 hL3 hE1 hE2 hE3
  rw [h10, h11, h12, h20, h21, h30]
  refine ⟨by ring, by ring, by ring⟩

/-- The values of the moment coefficients implied by (H1): `E[V] = 1 + (n-1) ε + (n-1)(n-3) ε²
+ O(ε³)`, `E[V²] = 2 + 4(n-1) ε + O(ε²)`, `E[V³] = 6 + O(ε)`. -/
theorem large_s_moments (n μ10 μ11 μ12 μ20 μ21 μ30 : ℝ)
    (hM10 : μ10 * numCoeff n 0 0 = numCoeff n 1 0)
    (hM11 : μ10 * numCoeff n 0 1 + μ11 * numCoeff n 0 0 = numCoeff n 1 1)
    (hM12 : μ10 * numCoeff n 0 2 + μ11 * numCoeff n 0 1 + μ12 * numCoeff n 0 0
      = numCoeff n 1 2)
    (hM20 : μ20 * numCoeff n 0 0 = numCoeff n 2 0)
    (hM21 : μ20 * numCoeff n 0 1 + μ21 * numCoeff n 0 0 = numCoeff n 2 1)
    (hM30 : μ30 * numCoeff n 0 0 = numCoeff n 3 0) :
    μ10 = 1 ∧ μ11 = n - 1 ∧ μ12 = (n - 1) * (n - 3) ∧ μ20 = 2 ∧ μ21 = 4 * (n - 1) ∧
      μ30 = 6 := by
  rw [numCoeff_00, numCoeff_10] at hM10
  rw [numCoeff_01, numCoeff_00, numCoeff_11] at hM11
  rw [numCoeff_02, numCoeff_01, numCoeff_00, numCoeff_12] at hM12
  rw [numCoeff_00, numCoeff_20] at hM20
  rw [numCoeff_01, numCoeff_00, numCoeff_21] at hM21
  rw [numCoeff_00, numCoeff_30] at hM30
  have h10 : μ10 = 1 := by linarith
  have h11 : μ11 = n - 1 := by rw [h10] at hM11; linarith
  have h12 : μ12 = (n - 1) * (n - 3) := by
    rw [h10, h11] at hM12
    linear_combination hM12
  have h20 : μ20 = 2 := by linarith
  have h21 : μ21 = 4 * (n - 1) := by
    rw [h20] at hM21
    linear_combination hM21
  have h30 : μ30 = 6 := by linarith
  exact ⟨h10, h11, h12, h20, h21, h30⟩

/-- Check against the library's exact coefficients for `(n, m) = (2, 1)`
(`docs/theory.md` §4 quotes `1/2, -4/3, …`). -/
theorem large_s_coefficients_2_1 :
    ((2 : ℝ) - 1) ^ 2 / 2 = 1 / 2 ∧ ((2 : ℝ) - 1) ^ 2 * (2 - 3) - ((2 : ℝ) - 1) ^ 3 / 3 = -4 / 3 := by
  norm_num

end KRecordKL
