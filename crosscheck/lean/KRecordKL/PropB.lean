import Mathlib

/-!
# The sign argument of Proposition B

`docs/theory.md` §4, Proposition B: for `n ≠ m`, `D_{n,m}` is strictly decreasing.

The proof there has five steps. Steps 1, 4 and 5 are proved here; Steps 2 and 3 (log-concavity
of the density of `ln U`, increasing hazard rate, dispersive order) are the analytic input and
enter as hypotheses:

* **Step 1 (centred cumulant form)** `centred_cumulant`, `D_eq_centred_cumulant`:
  `ln E exp(-d(X - EX)) = d EX + ln E e^(-dX)`, so `D = ln(Γ(m,s)/Γ(n,s)) + d μ`
  equals `ln E exp(-d(X_s - EX_s))` once `E e^(-dX_s) = Γ(m,s)/Γ(n,s)` and `EX_s = μ`.
* **Step 3, last implication** `strictMonoOn_sub_id`: `φ' > 1` on an interval implies that
  `φ(x) - x` is strictly increasing there.
* **Step 4 (Chebyshev covariance + tangent inequality)** `chebyshev_monotoneOn`,
  `propB_sign_integral`: with `Y ~ X_{s'}`, `A = Y - EY`, `B = φ(Y) - Y - E[φ(Y) - Y]`,
  `g(x) = e^(-dx)`: `E g(A + B) ≥ E g(A) + E[g'(A) B]`, `E[g'(A) B] ≥ 0`, and the first
  inequality is strict because `B` is non-degenerate.
* **Step 5** `propB_sign`, `propB_strictAnti`: `D(s) > D(s')`, hence `D` strictly decreasing.

Hypotheses (analytic input): `X_s` is realised as `φ(Y)` with `Y ~ X_{s'}` (dispersive order,
Step 3), `φ(y) - y` strictly increasing on a set `K` carrying `Y`, the integrability of the
quantities whose expectations appear (Step 1's finiteness), and non-degeneracy of `Y`.
-/

namespace KRecordKL

open MeasureTheory Real Set

variable {Ω : Type*} [MeasurableSpace Ω]

/-- **Step 1.** `ln E exp(-d(X - EX)) = d EX + ln E e^(-dX)` on a probability space. -/
theorem centred_cumulant (ν : Measure Ω) [IsProbabilityMeasure ν] (X : Ω → ℝ) (d : ℝ)
    (hX : Integrable (fun ω => Real.exp (-d * X ω)) ν) :
    Real.log (∫ ω, Real.exp (-d * (X ω - ∫ ω', X ω' ∂ν)) ∂ν)
      = d * (∫ ω, X ω ∂ν) + Real.log (∫ ω, Real.exp (-d * X ω) ∂ν) := by
  set mX := ∫ ω', X ω' ∂ν
  have e : ∀ ω, Real.exp (-d * (X ω - mX)) = Real.exp (d * mX) * Real.exp (-d * X ω) := by
    intro ω
    rw [← Real.exp_add]
    congr 1
    ring
  simp_rw [e]
  rw [integral_const_mul, Real.log_mul (Real.exp_pos _).ne' (integral_exp_pos hX).ne',
    Real.log_exp]

/-- **Step 1, gamma form.** If `E e^(-dX_s) = Γ(m,s)/Γ(n,s)` and `E X_s = μ`, then the closed form
`ln(Γ(m,s)/Γ(n,s)) + d μ` equals `ln E exp(-d(X_s - EX_s))`. -/
theorem D_eq_centred_cumulant (ν : Measure Ω) [IsProbabilityMeasure ν] (X : Ω → ℝ)
    {d Gn Gm μ : ℝ} (hX : Integrable (fun ω => Real.exp (-d * X ω)) ν)
    (hexp : ∫ ω, Real.exp (-d * X ω) ∂ν = Gm / Gn) (hmean : ∫ ω, X ω ∂ν = μ) :
    Real.log (Gm / Gn) + d * μ = Real.log (∫ ω, Real.exp (-d * (X ω - ∫ ω', X ω' ∂ν)) ∂ν) := by
  rw [centred_cumulant ν X d hX, hexp, hmean]
  ring

/-- **Chebyshev's covariance inequality, one variable.** If `f` is monotone, `β` is monotone on a
set `K` that carries `Y` almost surely, and `E β(Y) = 0`, then `E[f(Y) β(Y)] ≥ 0`. -/
theorem chebyshev_monotoneOn (ν : Measure Ω) [IsProbabilityMeasure ν] (Y : Ω → ℝ) {K : Set ℝ}
    (hYK : ∀ᵐ ω ∂ν, Y ω ∈ K) {f β : ℝ → ℝ} (hf : Monotone f) (hβ : MonotoneOn β K)
    (hβint : Integrable (fun ω => β (Y ω)) ν)
    (hfβint : Integrable (fun ω => f (Y ω) * β (Y ω)) ν)
    (hmean : ∫ ω, β (Y ω) ∂ν = 0) :
    0 ≤ ∫ ω, f (Y ω) * β (Y ω) ∂ν := by
  set S : Set ℝ := {y | y ∈ K ∧ β y < 0} with hSdef
  by_cases hS : S.Nonempty
  · by_cases hbdd : BddAbove S
    · -- crossing point `y0 = sup S`: `β ≤ 0` left of it and `β ≥ 0` right of it (on `K`)
      set y0 := sSup S with hy0
      have key : ∀ y ∈ K, 0 ≤ (f y - f y0) * β y := by
        intro y hyK
        rcases lt_or_ge y y0 with h | h
        · obtain ⟨y', hy'S, hyy'⟩ := exists_lt_of_lt_csSup hS h
          have hβy : β y ≤ β y' := hβ hyK hy'S.1 hyy'.le
          have hβy0 : β y ≤ 0 := le_trans hβy hy'S.2.le
          have hfy : f y ≤ f y0 := hf h.le
          nlinarith
        · rcases eq_or_lt_of_le h with h' | h'
          · rw [← h', sub_self, zero_mul]
          · have hnot : ¬ β y < 0 := fun hy => absurd (le_csSup hbdd ⟨hyK, hy⟩) (not_le.mpr h')
            push Not at hnot
            have hfy : f y0 ≤ f y := hf h
            nlinarith
      have hint2 : Integrable (fun ω => f y0 * β (Y ω)) ν := hβint.const_mul (f y0)
      have h0 : 0 ≤ ∫ ω, (f (Y ω) * β (Y ω) - f y0 * β (Y ω)) ∂ν := by
        apply integral_nonneg_of_ae
        filter_upwards [hYK] with ω hω
        have := key (Y ω) hω
        simp only [Pi.zero_apply]
        nlinarith
      rw [integral_sub hfβint hint2, integral_const_mul, hmean, mul_zero, sub_zero] at h0
      exact h0
    · -- `S` unbounded above: then `β < 0` on all of `K`, contradicting `E β(Y) = 0`
      exfalso
      have hneg : ∀ y ∈ K, β y < 0 := by
        intro y hyK
        rw [not_bddAbove_iff] at hbdd
        obtain ⟨y', hy'S, hyy'⟩ := hbdd y
        exact lt_of_le_of_lt (hβ hyK hy'S.1 hyy'.le) hy'S.2
      have hnn : 0 ≤ᵐ[ν] fun ω => -β (Y ω) := by
        filter_upwards [hYK] with ω hω
        simp only [Pi.zero_apply]
        linarith [hneg (Y ω) hω]
      have hz : ∫ ω, -β (Y ω) ∂ν = 0 := by rw [integral_neg, hmean, neg_zero]
      have hae0 := (integral_eq_zero_iff_of_nonneg_ae hnn hβint.neg).mp hz
      obtain ⟨ω, h1, h2⟩ := (hae0.and hYK).exists
      have h3 := hneg (Y ω) h2
      simp only [Pi.zero_apply] at h1
      linarith
  · -- `S` empty: `β ≥ 0` on `K`, so `β(Y) = 0` a.s. and the integral vanishes
    have hnn : 0 ≤ᵐ[ν] fun ω => β (Y ω) := by
      filter_upwards [hYK] with ω hω
      simp only [Pi.zero_apply]
      by_contra hc
      push Not at hc
      exact hS ⟨Y ω, hω, hc⟩
    have hae0 := (integral_eq_zero_iff_of_nonneg_ae hnn hβint).mp hmean
    have hzero : ∫ ω, f (Y ω) * β (Y ω) ∂ν = 0 := by
      apply integral_eq_zero_of_ae
      filter_upwards [hae0] with ω hω
      simp only [Pi.zero_apply] at hω ⊢
      rw [hω, mul_zero]
    rw [hzero]

/-- **Step 4–5, integral form.** Let `Y ~ X_{s'}` on a probability space, carried by `K`, let
`φ(y) - y` be strictly increasing on `K` (so that `φ(Y) ~ X_s`, Step 3), `d ≠ 0`, and `Y`
non-degenerate. Then

  E exp(-d(Y - EY)) < E exp(-d(φ(Y) - Eφ(Y))). -/
theorem propB_sign_integral (ν : Measure Ω) [IsProbabilityMeasure ν] (Y : Ω → ℝ) {K : Set ℝ}
    (hYK : ∀ᵐ ω ∂ν, Y ω ∈ K) (φ : ℝ → ℝ) {d : ℝ} (hd : d ≠ 0)
    (hφ : StrictMonoOn (fun x => φ x - x) K)
    (hY : Integrable Y ν) (hφY : Integrable (fun ω => φ (Y ω)) ν)
    (hgA : Integrable (fun ω => Real.exp (-d * (Y ω - ∫ ω', Y ω' ∂ν))) ν)
    (hgAB : Integrable (fun ω => Real.exp (-d * (φ (Y ω) - ∫ ω', φ (Y ω') ∂ν))) ν)
    (hcov : Integrable (fun ω => (-d * Real.exp (-d * (Y ω - ∫ ω', Y ω' ∂ν))) *
        (φ (Y ω) - Y ω - (∫ ω', φ (Y ω') ∂ν - ∫ ω', Y ω' ∂ν))) ν)
    (hnd : ∀ c : ℝ, ¬ (∀ᵐ ω ∂ν, Y ω = c)) :
    ∫ ω, Real.exp (-d * (Y ω - ∫ ω', Y ω' ∂ν)) ∂ν
      < ∫ ω, Real.exp (-d * (φ (Y ω) - ∫ ω', φ (Y ω') ∂ν)) ∂ν := by
  set a := ∫ ω', Y ω' ∂ν with ha
  set b := ∫ ω', φ (Y ω') ∂ν with hb
  -- `g'(A)` as a function of `y`, and `B` as a function of `y`
  set G : ℝ → ℝ := fun y => -d * Real.exp (-d * (y - a)) with hG
  set β : ℝ → ℝ := fun y => φ y - y - (b - a) with hβ
  have hGmono : Monotone G := by
    intro x y hxy
    simp only [hG]
    rcases lt_or_gt_of_ne hd with hneg | hpos
    · have h1 : -d * (x - a) ≤ -d * (y - a) := by nlinarith
      have h2 : Real.exp (-d * (x - a)) ≤ Real.exp (-d * (y - a)) := Real.exp_le_exp.mpr h1
      nlinarith
    · have h1 : -d * (y - a) ≤ -d * (x - a) := by nlinarith
      have h2 : Real.exp (-d * (y - a)) ≤ Real.exp (-d * (x - a)) := Real.exp_le_exp.mpr h1
      nlinarith
  have hβmono : StrictMonoOn β K := by
    intro x hx y hy hxy
    have h' : φ x - x < φ y - y := hφ hx hy hxy
    simp only [hβ]
    linarith
  have i1 : Integrable (fun ω => φ (Y ω) - Y ω) ν := hφY.sub hY
  have i2 : Integrable (fun _ : Ω => b - a) ν := integrable_const _
  have hβint : Integrable (fun ω => β (Y ω)) ν := i1.sub i2
  have hβmean : ∫ ω, β (Y ω) ∂ν = 0 := by
    simp only [hβ]
    rw [integral_sub i1 i2, integral_sub hφY hY, integral_const]
    simp [ha, hb]
  have hcov' : Integrable (fun ω => G (Y ω) * β (Y ω)) ν := hcov
  have hcheb : 0 ≤ ∫ ω, G (Y ω) * β (Y ω) ∂ν :=
    chebyshev_monotoneOn ν Y hYK hGmono hβmono.monotoneOn hβint hcov' hβmean
  -- tangent-inequality remainder `T = g(A + B) - g(A) - g'(A) B ≥ 0`
  have hTeq : ∀ ω, Real.exp (-d * (φ (Y ω) - b))
      = Real.exp (-d * (Y ω - a)) * Real.exp (-d * β (Y ω)) := by
    intro ω
    rw [← Real.exp_add]
    congr 1
    simp only [hβ]
    ring
  have hTnn : ∀ ω, 0 ≤ Real.exp (-d * (φ (Y ω) - b)) - Real.exp (-d * (Y ω - a))
      - G (Y ω) * β (Y ω) := by
    intro ω
    rw [hTeq ω]
    have h1 := Real.add_one_le_exp (-d * β (Y ω))
    have h2 := Real.exp_pos (-d * (Y ω - a))
    have h3 := mul_le_mul_of_nonneg_left h1 h2.le
    simp only [hG]
    nlinarith
  have hTpos : ∀ ω, β (Y ω) ≠ 0 → 0 < Real.exp (-d * (φ (Y ω) - b))
      - Real.exp (-d * (Y ω - a)) - G (Y ω) * β (Y ω) := by
    intro ω hβω
    rw [hTeq ω]
    have h1 := Real.add_one_lt_exp (mul_ne_zero (neg_ne_zero.mpr hd) hβω)
    have h2 := Real.exp_pos (-d * (Y ω - a))
    have h3 := mul_lt_mul_of_pos_left h1 h2
    simp only [hG]
    nlinarith
  have iAB_A : Integrable (fun ω => Real.exp (-d * (φ (Y ω) - b))
      - Real.exp (-d * (Y ω - a))) ν := hgAB.sub hgA
  have hTint : Integrable (fun ω => Real.exp (-d * (φ (Y ω) - b))
      - Real.exp (-d * (Y ω - a)) - G (Y ω) * β (Y ω)) ν := iAB_A.sub hcov'
  have hTint_pos : 0 < ∫ ω, (Real.exp (-d * (φ (Y ω) - b))
      - Real.exp (-d * (Y ω - a)) - G (Y ω) * β (Y ω)) ∂ν := by
    rcases (integral_nonneg hTnn).lt_or_eq with h | h
    · exact h
    · exfalso
      have hae := (integral_eq_zero_iff_of_nonneg hTnn hTint).mp h.symm
      have hβae : ∀ᵐ ω ∂ν, β (Y ω) = 0 := by
        filter_upwards [hae] with ω hω
        by_contra hc
        have := hTpos ω hc
        simp only [Pi.zero_apply] at hω
        linarith
      obtain ⟨ω0, hω0β, hω0K⟩ := (hβae.and hYK).exists
      apply hnd (Y ω0)
      filter_upwards [hβae, hYK] with ω hωβ hωK
      exact hβmono.injOn hωK hω0K (by rw [hωβ, hω0β])
  have hsplit : ∫ ω, (Real.exp (-d * (φ (Y ω) - b))
      - Real.exp (-d * (Y ω - a)) - G (Y ω) * β (Y ω)) ∂ν
      = ∫ ω, Real.exp (-d * (φ (Y ω) - b)) ∂ν - ∫ ω, Real.exp (-d * (Y ω - a)) ∂ν
        - ∫ ω, G (Y ω) * β (Y ω) ∂ν := by
    rw [integral_sub iAB_A hcov', integral_sub hgAB hgA]
  linarith

/-- **Step 5.** Under the hypotheses of `propB_sign_integral`, `D(s') < D(s)` in the centred
cumulant form `D = ln E exp(-d(X - EX))`, with `X_{s'} = Y` and `X_s = φ(Y)`. -/
theorem propB_sign (ν : Measure Ω) [IsProbabilityMeasure ν] (Y : Ω → ℝ) {K : Set ℝ}
    (hYK : ∀ᵐ ω ∂ν, Y ω ∈ K) (φ : ℝ → ℝ) {d : ℝ} (hd : d ≠ 0)
    (hφ : StrictMonoOn (fun x => φ x - x) K)
    (hY : Integrable Y ν) (hφY : Integrable (fun ω => φ (Y ω)) ν)
    (hgA : Integrable (fun ω => Real.exp (-d * (Y ω - ∫ ω', Y ω' ∂ν))) ν)
    (hgAB : Integrable (fun ω => Real.exp (-d * (φ (Y ω) - ∫ ω', φ (Y ω') ∂ν))) ν)
    (hcov : Integrable (fun ω => (-d * Real.exp (-d * (Y ω - ∫ ω', Y ω' ∂ν))) *
        (φ (Y ω) - Y ω - (∫ ω', φ (Y ω') ∂ν - ∫ ω', Y ω' ∂ν))) ν)
    (hnd : ∀ c : ℝ, ¬ (∀ᵐ ω ∂ν, Y ω = c)) :
    Real.log (∫ ω, Real.exp (-d * (Y ω - ∫ ω', Y ω' ∂ν)) ∂ν)
      < Real.log (∫ ω, Real.exp (-d * (φ (Y ω) - ∫ ω', φ (Y ω') ∂ν)) ∂ν) :=
  Real.log_lt_log (integral_exp_pos hgA)
    (propB_sign_integral ν Y hYK φ hd hφ hY hφY hgA hgAB hcov hnd)

/-- Analytic input of Proposition B for one pair `s < s'`: the law `ν` of `X_{s'}` on `ℝ`,
carried by `K`; a map `φ` with `X_s =d φ(X_{s'})` and `φ(y) - y` strictly increasing on `K`
(Step 3); integrability (Step 1); non-degeneracy; and `D(s)`, `D(s')` in centred cumulant form
(Step 1). -/
structure PropBInput (d Ds Ds' : ℝ) where
  ν : Measure ℝ
  isProb : IsProbabilityMeasure ν
  K : Set ℝ
  hK : ∀ᵐ y ∂ν, y ∈ K
  φ : ℝ → ℝ
  hφ : StrictMonoOn (fun x => φ x - x) K
  hY : Integrable (fun y : ℝ => y) ν
  hφY : Integrable (fun y => φ y) ν
  hgA : Integrable (fun y => Real.exp (-d * (y - ∫ z, z ∂ν))) ν
  hgAB : Integrable (fun y => Real.exp (-d * (φ y - ∫ z, φ z ∂ν))) ν
  hcov : Integrable (fun y => (-d * Real.exp (-d * (y - ∫ z, z ∂ν))) *
    (φ y - y - (∫ z, φ z ∂ν - ∫ z, z ∂ν))) ν
  hnd : ∀ c : ℝ, ¬ (∀ᵐ y ∂ν, y = c)
  hDs : Ds = Real.log (∫ y, Real.exp (-d * (φ y - ∫ z, φ z ∂ν)) ∂ν)
  hDs' : Ds' = Real.log (∫ y, Real.exp (-d * (y - ∫ z, z ∂ν)) ∂ν)

/-- **Proposition B.** If `d = n - m ≠ 0` and the analytic input `PropBInput` is available for
every pair `0 ≤ s < s'`, then `D` is strictly decreasing on `[0, ∞)`. -/
theorem propB_strictAnti {D : ℝ → ℝ} {d : ℝ} (hd : d ≠ 0)
    (hin : ∀ s s', 0 ≤ s → s < s' → Nonempty (PropBInput d (D s) (D s'))) :
    StrictAntiOn D (Set.Ici 0) := by
  intro s hs s' _ hss'
  obtain ⟨I⟩ := hin s s' hs hss'
  have := I.isProb
  have key := propB_sign I.ν (fun y => y) I.hK I.φ hd I.hφ I.hY I.hφY I.hgA I.hgAB I.hcov I.hnd
  calc D s' = _ := I.hDs'
    _ < _ := key
    _ = D s := I.hDs.symm

/-- **Step 3, last implication.** If `φ` is continuous on a convex set `K`, differentiable on its
interior with `φ' > 1` there, then `φ(x) - x` is strictly increasing on `K`. -/
theorem strictMonoOn_sub_id {φ : ℝ → ℝ} {K : Set ℝ} (hK : Convex ℝ K) (hc : ContinuousOn φ K)
    (hdiff : DifferentiableOn ℝ φ (interior K)) (hd : ∀ x ∈ interior K, 1 < deriv φ x) :
    StrictMonoOn (fun x => φ x - x) K := by
  apply strictMonoOn_of_deriv_pos hK (hc.sub continuousOn_id)
  intro x hx
  have hφd : DifferentiableAt ℝ φ x := hdiff.differentiableAt (isOpen_interior.mem_nhds hx)
  have h := (hφd.hasDerivAt.sub (hasDerivAt_id x)).deriv
  rw [h]
  linarith [hd x hx]

end KRecordKL
