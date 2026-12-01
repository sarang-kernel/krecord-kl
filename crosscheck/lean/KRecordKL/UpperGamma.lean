import KRecordKL.Bounds

/-!
# Two facts about the upper incomplete gamma integral, proved from the integral

`upperGamma a s = ∫_s^∞ e^(-u) u^(a-1) du = Γ(a, s)`. Mathlib's `Real.GammaIntegral_convergent`
gives integrability on `(0, ∞)` for `a > 0`; from it:

* `upperGamma_pos`        : `Γ(a, s) > 0` for `a > 0`, `s ≥ 0`;
* `upperGamma_comparison` : `s^(n-m) Γ(m, s) ≤ Γ(n, s)` for `0 < m ≤ n`, `s > 0`
  (integrand comparison `u^(n-1) ≥ s^(n-m) u^(m-1)` for `u > s`).

These discharge the hypotheses `0 < Γ(·, s)` and `s^(n-m) Γ(m,s) ≤ Γ(n,s)` of the Bound 1
statements in `KRecordKL.Bounds` (`bound1_reverse_vacuous_upperGamma`,
`bound1_rhs_nonneg_upperGamma`). The remaining input there, `E[ln U | U > s] ≥ ln s`, stays a
hypothesis.
-/

namespace KRecordKL

open MeasureTheory Set Real

/-- Upper incomplete gamma function `Γ(a, s) = ∫_s^∞ e^(-u) u^(a-1) du`. -/
noncomputable def upperGamma (a s : ℝ) : ℝ := ∫ u in Ioi s, Real.exp (-u) * u ^ (a - 1)

theorem integrableOn_upperGamma {a s : ℝ} (ha : 0 < a) (hs : 0 ≤ s) :
    IntegrableOn (fun u => Real.exp (-u) * u ^ (a - 1)) (Ioi s) :=
  (Real.GammaIntegral_convergent ha).mono_set (Ioi_subset_Ioi hs)

/-- `Γ(a, s) > 0` for `a > 0` and `s ≥ 0`. -/
theorem upperGamma_pos {a s : ℝ} (ha : 0 < a) (hs : 0 ≤ s) : 0 < upperGamma a s := by
  unfold upperGamma
  have hint := integrableOn_upperGamma ha hs
  have hnn : 0 ≤ᵐ[volume.restrict (Ioi s)] fun u => Real.exp (-u) * u ^ (a - 1) := by
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with u hu
    have hu0 : 0 < u := lt_of_le_of_lt hs hu
    have := Real.rpow_pos_of_pos hu0 (a - 1)
    simp only [Pi.zero_apply]
    positivity
  rw [setIntegral_pos_iff_support_of_nonneg_ae hnn hint]
  have hsub : Ioi s ⊆ Function.support (fun u => Real.exp (-u) * u ^ (a - 1)) ∩ Ioi s := by
    intro u hu
    have hu0 : 0 < u := lt_of_le_of_lt hs hu
    refine ⟨?_, hu⟩
    have := Real.rpow_pos_of_pos hu0 (a - 1)
    exact (mul_pos (Real.exp_pos _) this).ne'
  calc (0 : ENNReal) < volume (Ioi s) := by rw [Real.volume_Ioi]; exact ENNReal.zero_lt_top
    _ ≤ _ := measure_mono hsub

/-- `s^(n-m) Γ(m, s) ≤ Γ(n, s)` for `0 < m ≤ n` and `s > 0`. -/
theorem upperGamma_comparison {n m s : ℝ} (hm : 0 < m) (hmn : m ≤ n) (hs : 0 < s) :
    s ^ (n - m) * upperGamma m s ≤ upperGamma n s := by
  have hn : 0 < n := lt_of_lt_of_le hm hmn
  unfold upperGamma
  rw [← integral_const_mul]
  apply setIntegral_mono_on (Integrable.const_mul (integrableOn_upperGamma hm hs.le) _)
    (integrableOn_upperGamma hn hs.le) measurableSet_Ioi
  intro u hu
  have hu0 : 0 < u := lt_trans hs hu
  have h1 : u ^ (n - 1) = u ^ (n - m) * u ^ (m - 1) := by
    rw [← Real.rpow_add hu0]
    congr 1
    ring
  have h2 : s ^ (n - m) ≤ u ^ (n - m) := Real.rpow_le_rpow hs.le (le_of_lt hu) (by linarith)
  have h3 : 0 ≤ Real.exp (-u) * u ^ (m - 1) := by
    have := Real.rpow_pos_of_pos hu0 (m - 1)
    positivity
  rw [h1]
  nlinarith [mul_le_mul_of_nonneg_right h2 h3]

/-- **Bound 1 for `n ≥ m` is vacuous**, with the incomplete-gamma inputs proved; only
`E[ln U | U > s] ≥ ln s` is assumed. -/
theorem bound1_reverse_vacuous_upperGamma {n m s μ : ℝ} (hm : 0 < m) (hmn : m ≤ n) (hs : 0 < s)
    (hμ : Real.log s ≤ μ) :
    Real.log (s ^ (n - m) * upperGamma m s / upperGamma n s)
        ≤ Dval n m (upperGamma n s) (upperGamma m s) μ ∧
      Real.log (s ^ (n - m) * upperGamma m s / upperGamma n s) ≤ 0 :=
  bound1_reverse_vacuous hs (upperGamma_pos (lt_of_lt_of_le hm hmn) hs.le)
    (upperGamma_pos hm hs.le) hmn hμ (upperGamma_comparison hm hmn hs)

/-- The right side of the corrected Bound 1 (`n ≤ m`) is non-negative, with the
incomplete-gamma inputs proved. -/
theorem bound1_rhs_nonneg_upperGamma {n m s : ℝ} (hn : 0 < n) (hnm : n ≤ m) (hs : 0 < s) :
    0 ≤ Real.log (s ^ (n - m) * upperGamma m s / upperGamma n s) :=
  bound1_rhs_nonneg hs (upperGamma_pos hn hs.le) (upperGamma_comparison (n := m) (m := n) hn hnm hs)

end KRecordKL
