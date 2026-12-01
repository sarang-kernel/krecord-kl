import Mathlib

/-!
# The function `ρ - 1 - log ρ`

`phi ρ = ρ - 1 - log ρ` is the right side of Corollary D (`docs/theory.md` §6), the
`s → ∞` limit of the k-versus-l measure (§2(c)), and the value of that measure for `n = 1`.

* `phi_nonneg`        : `0 ≤ ρ - 1 - log ρ` for `ρ > 0`;
* `phi_eq_zero_iff`   : equality holds exactly at `ρ = 1`;
* `phi_pos_of_ne_one` : strict positivity for `ρ ≠ 1`;
* `phi_lt_neg_log`    : for `ρ < 1`, `ρ - 1 - log ρ < -log ρ` (Corollary D is sharper than
                        the corrected Bound 1 when `n < m`).
-/

namespace KRecordKL

open Real

/-- `phi ρ = ρ - 1 - log ρ`. -/
noncomputable def phi (ρ : ℝ) : ℝ := ρ - 1 - Real.log ρ

theorem phi_one : phi 1 = 0 := by simp [phi]

/-- (a) `ρ - 1 - log ρ ≥ 0` for every `ρ > 0`. -/
theorem phi_nonneg {ρ : ℝ} (hρ : 0 < ρ) : 0 ≤ phi ρ := by
  have h := Real.log_le_sub_one_of_pos hρ
  unfold phi
  linarith

/-- (a) strict form: `ρ - 1 - log ρ > 0` for `ρ > 0`, `ρ ≠ 1`. -/
theorem phi_pos_of_ne_one {ρ : ℝ} (hρ : 0 < ρ) (h1 : ρ ≠ 1) : 0 < phi ρ := by
  have h := Real.log_lt_sub_one_of_pos hρ h1
  unfold phi
  linarith

/-- (a) equality case: for `ρ > 0`, `ρ - 1 - log ρ = 0` if and only if `ρ = 1`. -/
theorem phi_eq_zero_iff {ρ : ℝ} (hρ : 0 < ρ) : phi ρ = 0 ↔ ρ = 1 := by
  constructor
  · intro h
    by_contra h1
    have := phi_pos_of_ne_one hρ h1
    linarith
  · rintro rfl
    exact phi_one

/-- For `ρ < 1`, `ρ - 1 - log ρ < -log ρ`. With `ρ = λ_{m,k}/λ_{n,k}` and `n < m` the
right side is the corrected Bound 1, `log (λ_{n,k}/λ_{m,k}) = -log ρ`, so Corollary D is
strictly sharper. -/
theorem phi_lt_neg_log {ρ : ℝ} (h1 : ρ < 1) : phi ρ < -Real.log ρ := by
  unfold phi
  linarith

/-- `-log ρ = log ρ⁻¹`: the corrected Bound 1 written with `ρ = λ_m/λ_n`. -/
theorem neg_log_eq_log_inv (ρ : ℝ) : -Real.log ρ = Real.log ρ⁻¹ := by
  rw [Real.log_inv]

end KRecordKL
