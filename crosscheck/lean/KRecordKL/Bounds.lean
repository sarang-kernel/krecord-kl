import KRecordKL.Phi

/-!
# Algebra and inequalities behind the corrected Bounds 1–3 and Examples 5.1, 5.2

Notation (`docs/theory.md` §1, §6). On the gamma scale `s = -k ln F̄(t) > 0`, with `d = n - m`:

* `Gn = Γ(n, s)`, `Gm = Γ(m, s)` (upper incomplete gamma values, positive numbers here);
* `μ = J_n(s)/Γ(n, s) = E[ln U | U > s]`, `U ~ Gamma(n, 1)`;
* `D_{n,m}(s) = ln(Gm/Gn) + d μ` (`Dval`);
* `h_a(s) = s^(a-1) e^(-s) / Γ(a, s)` (`haz`), and `λ_{a,k}(t) = c · h_a(s)` with the common
  factor `c = k λ_F(t) > 0`;
* for the past measure: `gn = γ(n, s)`, `gm = γ(m, s)`, `μbar = E[ln U | U < s]`, and the
  reverse hazard rate `r_{a,k}(t) = c · s^(a-1) e^(-s) / γ(a, s)` (again `haz`, with `γ`).

The incomplete gamma functions are not formalised. The analytic facts used are hypotheses:

* `log s ≤ μ` (because `U > s`), `μbar ≤ log s` (because `U < s`);
* `s^(m-n) Γ(n,s) ≤ Γ(m,s)` for `n ≤ m` (integrand comparison `u^(m-1) ≥ s^(m-n) u^(n-1)`).
-/

namespace KRecordKL

open Real

/-- `D_{n,m}(s) = ln(Γ(m,s)/Γ(n,s)) + (n - m) μ` with the gamma values as numbers. The same
expression with `γ` in place of `Γ` and `μbar` in place of `μ` is the past measure `D̄`. -/
noncomputable def Dval (n m Gn Gm μ : ℝ) : ℝ := Real.log (Gm / Gn) + (n - m) * μ

/-- Hazard rate of `Gamma(a, 1)` at `s`, with `G = Γ(a, s)`; with `G = γ(a, s)` it is the
reverse hazard rate. -/
noncomputable def haz (a s G : ℝ) : ℝ := s ^ (a - 1) * Real.exp (-s) / G

theorem log_rpow_mul_div {s d Gm Gn : ℝ} (hs : 0 < s) (hGm : 0 < Gm) (hGn : 0 < Gn) :
    Real.log (s ^ d * Gm / Gn) = d * Real.log s + Real.log (Gm / Gn) := by
  rw [mul_div_assoc, Real.log_mul (Real.rpow_pos_of_pos hs d).ne' (div_pos hGm hGn).ne',
    Real.log_rpow hs]

/-- `h_n(s)/h_m(s) = s^(n-m) Γ(m,s)/Γ(n,s)`: the hazard ratio of the corrected Bound 1. -/
theorem haz_ratio {n m s Gn Gm : ℝ} (hs : 0 < s) (hGn : 0 < Gn) (hGm : 0 < Gm) :
    haz n s Gn / haz m s Gm = s ^ (n - m) * Gm / Gn := by
  have key : s ^ (n - m) = s ^ (n - 1) / s ^ (m - 1) := by
    rw [← Real.rpow_sub hs]
    congr 1
    ring
  have h1 : s ^ (n - 1) ≠ 0 := (Real.rpow_pos_of_pos hs _).ne'
  have h2 : s ^ (m - 1) ≠ 0 := (Real.rpow_pos_of_pos hs _).ne'
  have he : Real.exp (-s) ≠ 0 := (Real.exp_pos _).ne'
  have hGn' : Gn ≠ 0 := hGn.ne'
  have hGm' : Gm ≠ 0 := hGm.ne'
  unfold haz
  rw [key]
  field_simp

/-- The record-density ratio (5.2): with `f_{a,k} = k^a/Γ(a) · Λ^(a-1) F̄^(k-1) f`,
`f_{n,k}/f_{m,k} = k^(n-m) Γ(m)/Γ(n) · Λ^(n-m)`. Here `gn = Γ(n)`, `gm = Γ(m)`. -/
theorem density_ratio {n m k Λ Fb f gn gm : ℝ} (hk : 0 < k) (hΛ : 0 < Λ) (hFb : 0 < Fb)
    (hf : 0 < f) (hgn : 0 < gn) (hgm : 0 < gm) :
    (k ^ n / gn * Λ ^ (n - 1) * Fb ^ (k - 1) * f) / (k ^ m / gm * Λ ^ (m - 1) * Fb ^ (k - 1) * f)
      = k ^ (n - m) * (gm / gn) * Λ ^ (n - m) := by
  have ek : k ^ (n - m) = k ^ n / k ^ m := Real.rpow_sub hk n m
  have eΛ : Λ ^ (n - m) = Λ ^ (n - 1) / Λ ^ (m - 1) := by
    rw [← Real.rpow_sub hΛ]
    congr 1
    ring
  have h1 : k ^ m ≠ 0 := (Real.rpow_pos_of_pos hk _).ne'
  have h2 : Λ ^ (m - 1) ≠ 0 := (Real.rpow_pos_of_pos hΛ _).ne'
  have h3 : Fb ^ (k - 1) ≠ 0 := (Real.rpow_pos_of_pos hFb _).ne'
  have h4 : k ^ n ≠ 0 := (Real.rpow_pos_of_pos hk _).ne'
  have h5 : Λ ^ (n - 1) ≠ 0 := (Real.rpow_pos_of_pos hΛ _).ne'
  have hf' : f ≠ 0 := hf.ne'
  have hgn' : gn ≠ 0 := hgn.ne'
  have hgm' : gm ≠ 0 := hgm.ne'
  rw [ek, eΛ]
  field_simp

/-- Monotone likelihood ratio: for `d = n - m > 0` the ratio `C Λ^d` is strictly increasing in
`Λ ≥ 0`, whatever the parent density; the hypothesis "f increasing" is not needed. -/
theorem mlr_increasing {d C : ℝ} (hd : 0 < d) (hC : 0 < C) :
    StrictMonoOn (fun Λ : ℝ => C * Λ ^ d) (Set.Ici 0) := by
  intro x hx y _ hxy
  exact mul_lt_mul_of_pos_left (Real.rpow_lt_rpow hx hxy hd) hC

/-- For `d = n - m < 0` the ratio `C Λ^d` is strictly decreasing in `Λ > 0`. -/
theorem mlr_decreasing {d C : ℝ} (hd : d < 0) (hC : 0 < C) :
    StrictAntiOn (fun Λ : ℝ => C * Λ ^ d) (Set.Ioi 0) := by
  intro x hx y _ hxy
  exact mul_lt_mul_of_pos_left (Real.rpow_lt_rpow_of_neg hx hxy hd) hC

/-! ## Bound 1 -/

/-- **Corrected Bound 1, gamma scale** (`n ≤ m`): `D_{n,m}(s) ≤ ln(s^(n-m) Γ(m,s)/Γ(n,s))`.
Analytic input: `log s ≤ μ`. -/
theorem bound1_gamma {n m s Gn Gm μ : ℝ} (hs : 0 < s) (hGn : 0 < Gn) (hGm : 0 < Gm)
    (hnm : n ≤ m) (hμ : Real.log s ≤ μ) :
    Dval n m Gn Gm μ ≤ Real.log (s ^ (n - m) * Gm / Gn) := by
  rw [log_rpow_mul_div hs hGm hGn]
  unfold Dval
  have : (n - m) * μ ≤ (n - m) * Real.log s := mul_le_mul_of_nonpos_left hμ (by linarith)
  linarith

/-- **Corrected Bound 1** (`n ≤ m`): `H(t) ≤ ln(λ_{n,k}(t)/λ_{m,k}(t))`, with
`λ_{a,k}(t) = c · h_a(s)`, `c = k λ_F(t) > 0`. -/
theorem bound1_corrected {n m s Gn Gm μ c : ℝ} (hs : 0 < s) (hGn : 0 < Gn) (hGm : 0 < Gm)
    (hc : 0 < c) (hnm : n ≤ m) (hμ : Real.log s ≤ μ) :
    Dval n m Gn Gm μ ≤ Real.log ((c * haz n s Gn) / (c * haz m s Gm)) := by
  rw [mul_div_mul_left _ _ hc.ne', haz_ratio hs hGn hGm]
  exact bound1_gamma hs hGn hGm hnm hμ

/-- The right side of the corrected Bound 1 is non-negative for `n ≤ m`.
Analytic input: `s^(m-n) Γ(n,s) ≤ Γ(m,s)`. -/
theorem bound1_rhs_nonneg {n m s Gn Gm : ℝ} (hs : 0 < s) (hGn : 0 < Gn)
    (hG : s ^ (m - n) * Gn ≤ Gm) : 0 ≤ Real.log (s ^ (n - m) * Gm / Gn) := by
  apply Real.log_nonneg
  rw [le_div_iff₀ hGn, one_mul]
  have h : s ^ (n - m) * s ^ (m - n) = 1 := by
    rw [← Real.rpow_add hs, show n - m + (m - n) = 0 by ring, Real.rpow_zero]
  have hp : 0 < s ^ (n - m) := Real.rpow_pos_of_pos hs _
  calc Gn = s ^ (n - m) * (s ^ (m - n) * Gn) := by rw [← mul_assoc, h, one_mul]
    _ ≤ s ^ (n - m) * Gm := mul_le_mul_of_nonneg_left hG hp.le

/-- **Bound 1 for `n ≥ m` is vacuous.** The reverse inequality `ln(λ_n/λ_m) ≤ H` holds, and its
left side is `≤ 0`, so it is weaker than `H ≥ 0`.
Analytic inputs: `log s ≤ μ` and `s^(n-m) Γ(m,s) ≤ Γ(n,s)`. -/
theorem bound1_reverse_vacuous {n m s Gn Gm μ : ℝ} (hs : 0 < s) (hGn : 0 < Gn) (hGm : 0 < Gm)
    (hmn : m ≤ n) (hμ : Real.log s ≤ μ) (hG : s ^ (n - m) * Gm ≤ Gn) :
    Real.log (s ^ (n - m) * Gm / Gn) ≤ Dval n m Gn Gm μ ∧
      Real.log (s ^ (n - m) * Gm / Gn) ≤ 0 := by
  constructor
  · rw [log_rpow_mul_div hs hGm hGn]
    unfold Dval
    have : (n - m) * Real.log s ≤ (n - m) * μ := mul_le_mul_of_nonneg_left hμ (by linarith)
    linarith
  · have hp : 0 < s ^ (n - m) := Real.rpow_pos_of_pos hs _
    apply Real.log_nonpos
    · positivity
    · rw [div_le_one hGn]
      exact hG

/-- **Example 5.1, first display, `n > m`.** A positive `H` cannot be bounded above by the
non-positive `ln(λ_n/λ_m)`: the display is false at every `t`.
Inputs: `0 < H` (Property 1 / Proposition B) and `s^(n-m) Γ(m,s) ≤ Γ(n,s)`. -/
theorem example51_first_display_false {n m s Gn Gm H : ℝ} (hs : 0 < s) (hGn : 0 < Gn)
    (hGm : 0 < Gm) (hG : s ^ (n - m) * Gm ≤ Gn) (hH : 0 < H) :
    ¬ H ≤ Real.log (s ^ (n - m) * Gm / Gn) := by
  have hp : 0 < s ^ (n - m) := Real.rpow_pos_of_pos hs _
  have h0 : Real.log (s ^ (n - m) * Gm / Gn) ≤ 0 := by
    apply Real.log_nonpos
    · positivity
    · rw [div_le_one hGn]
      exact hG
  intro h
  linarith

/-! ## Bound 2 (past measure) -/

/-- **Corrected Bound 2, gamma scale** (`n ≥ m`): `D̄_{n,m}(s) ≤ ln(s^(n-m) γ(m,s)/γ(n,s))`.
Analytic input: `μbar ≤ log s`. -/
theorem bound2_gamma {n m s gn gm μbar : ℝ} (hs : 0 < s) (hgn : 0 < gn) (hgm : 0 < gm)
    (hmn : m ≤ n) (hμ : μbar ≤ Real.log s) :
    Dval n m gn gm μbar ≤ Real.log (s ^ (n - m) * gm / gn) := by
  rw [log_rpow_mul_div hs hgm hgn]
  unfold Dval
  have : (n - m) * μbar ≤ (n - m) * Real.log s := mul_le_mul_of_nonneg_left hμ (by linarith)
  linarith

/-- **Corrected Bound 2** (`n ≥ m`): `H̄(t) ≤ ln(r_{n,k}(t)/r_{m,k}(t))`, with
`r_{a,k}(t) = c · s^(a-1) e^(-s)/γ(a,s)`, `c = k λ_F(t) > 0`. -/
theorem bound2_corrected {n m s gn gm μbar c : ℝ} (hs : 0 < s) (hgn : 0 < gn) (hgm : 0 < gm)
    (hc : 0 < c) (hmn : m ≤ n) (hμ : μbar ≤ Real.log s) :
    Dval n m gn gm μbar ≤ Real.log ((c * haz n s gn) / (c * haz m s gm)) := by
  rw [mul_div_mul_left _ _ hc.ne', haz_ratio hs hgn hgm]
  exact bound2_gamma hs hgn hgm hmn hμ

/-! ## Bound 3 -/

/-- `ln(f_{n,k}(t)/f_{m,k}(t)) = ln Γ(m) - ln Γ(n) + (n - m) ln s` with `s = kΛ(t)`:
the right side of Bound 3 on the gamma scale. -/
theorem log_density_ratio {n m k Λ gm gn : ℝ} (hk : 0 < k) (hΛ : 0 < Λ) (hgm : 0 < gm)
    (hgn : 0 < gn) :
    Real.log (k ^ (n - m) * (gm / gn) * Λ ^ (n - m))
      = Real.log gm - Real.log gn + (n - m) * Real.log (k * Λ) := by
  have h1 : 0 < k ^ (n - m) := Real.rpow_pos_of_pos hk _
  have h2 : 0 < Λ ^ (n - m) := Real.rpow_pos_of_pos hΛ _
  have h3 : 0 < gm / gn := div_pos hgm hgn
  rw [Real.log_mul (mul_pos h1 h3).ne' h2.ne', Real.log_mul h1.ne' h3.ne', Real.log_rpow hk,
    Real.log_rpow hΛ, Real.log_div hgm.ne' hgn.ne', Real.log_mul hk.ne' hΛ.ne']
  ring

/-- **Bound 3, exact range** (`n > m`). With `H_tot = ln Γ(m) - ln Γ(n) + (n - m) ψ(n)`
(`lgm = ln Γ(m)`, `lgn = ln Γ(n)`, `ψn = ψ(n)`), the printed form
`H_tot ≤ ln(f_{n,k}(t)/f_{m,k}(t))` holds exactly when `s ≥ e^{ψ(n)}`. -/
theorem bound3_iff {n m s ψn lgm lgn : ℝ} (hs : 0 < s) (hmn : m < n) :
    lgm - lgn + (n - m) * ψn ≤ lgm - lgn + (n - m) * Real.log s ↔ Real.exp ψn ≤ s := by
  have hd : 0 < n - m := by linarith
  rw [← Real.le_log_iff_exp_le hs]
  constructor
  · intro h
    have h' : (n - m) * ψn ≤ (n - m) * Real.log s := by linarith
    exact le_of_mul_le_mul_left h' hd
  · intro h
    have := mul_le_mul_of_nonneg_left h hd.le
    linarith

/-- The reversed form `H_tot ≥ ln(f_{n,k}/f_{m,k})` (`n > m`) holds exactly when `s ≤ e^{ψ(n)}`. -/
theorem bound3_reverse_iff {n m s ψn lgm lgn : ℝ} (hs : 0 < s) (hmn : m < n) :
    lgm - lgn + (n - m) * Real.log s ≤ lgm - lgn + (n - m) * ψn ↔ s ≤ Real.exp ψn := by
  have hd : 0 < n - m := by linarith
  rw [← Real.log_le_iff_le_exp hs]
  constructor
  · intro h
    have h' : (n - m) * Real.log s ≤ (n - m) * ψn := by linarith
    exact le_of_mul_le_mul_left h' hd
  · intro h
    have := mul_le_mul_of_nonneg_left h hd.le
    linarith

/-- The right side of Bound 3, `ln Γ(m) - ln Γ(n) + d ln s`, takes every real value as `s` ranges
over `(0, ∞)` when `d ≠ 0`, while `H_tot` is a constant. -/
theorem bound3_rhs_surjective {d lgm lgn : ℝ} (hd : d ≠ 0) (y : ℝ) :
    ∃ s, 0 < s ∧ lgm - lgn + d * Real.log s = y := by
  refine ⟨Real.exp ((y - lgm + lgn) / d), Real.exp_pos _, ?_⟩
  rw [Real.log_exp]
  field_simp
  ring

/-- **Bound 3 is false** (either direction): for every constant `Htot` and `d ≠ 0` there are
points `s > 0` where `ln Γ(m) - ln Γ(n) + d ln s` lies strictly below `Htot`, and points where it
lies strictly above. -/
theorem bound3_false {d lgm lgn : ℝ} (hd : d ≠ 0) (Htot : ℝ) :
    (∃ s, 0 < s ∧ lgm - lgn + d * Real.log s < Htot) ∧
      (∃ s, 0 < s ∧ Htot < lgm - lgn + d * Real.log s) := by
  obtain ⟨s1, hs1, e1⟩ := bound3_rhs_surjective (lgm := lgm) (lgn := lgn) hd (Htot - 1)
  obtain ⟨s2, hs2, e2⟩ := bound3_rhs_surjective (lgm := lgm) (lgn := lgn) hd (Htot + 1)
  exact ⟨⟨s1, hs1, by linarith⟩, ⟨s2, hs2, by linarith⟩⟩

/-! ## Example thresholds -/

/-- **Example 5.1** (exponential(a), `s = k a t`): `s ≤ e^{ψ(n)}` exactly when
`t ≤ e^{ψ(n)}/(k a)`, so the second display fails for `t > e^{ψ(n)}/(k a)`. -/
theorem example51_threshold {k a t ψn : ℝ} (hk : 0 < k) (ha : 0 < a) :
    k * a * t ≤ Real.exp ψn ↔ t ≤ Real.exp ψn / (k * a) := by
  rw [le_div_iff₀ (mul_pos hk ha), mul_comm t]

/-- **Example 5.2** (`f = 2x` on `(0,1]`, `s = -k ln(1 - t²)`): for `0 ≤ t < 1`,
`c ≤ s` exactly when `t ≥ √(1 - exp(-c/k))`. With `c = e^{ψ(n)}` this is the threshold
`t ≥ √(1 - exp(-e^{ψ(n)}/k))` of the second display. -/
theorem example52_threshold {k t c : ℝ} (hk : 0 < k) (ht0 : 0 ≤ t) (ht1 : t < 1) :
    c ≤ -k * Real.log (1 - t ^ 2) ↔ Real.sqrt (1 - Real.exp (-c / k)) ≤ t := by
  have hpos : 0 < 1 - t ^ 2 := by nlinarith
  have e1 : c ≤ -k * Real.log (1 - t ^ 2) ↔ Real.log (1 - t ^ 2) ≤ -c / k := by
    rw [le_div_iff₀ hk]
    constructor <;> intro h <;> linarith
  rw [e1, Real.log_le_iff_le_exp hpos]
  constructor
  · intro h
    have h2 : 1 - Real.exp (-c / k) ≤ t ^ 2 := by linarith
    calc Real.sqrt (1 - Real.exp (-c / k)) ≤ Real.sqrt (t ^ 2) := Real.sqrt_le_sqrt h2
      _ = t := Real.sqrt_sq ht0
  · intro h
    have h2 : 1 - Real.exp (-c / k) ≤ t ^ 2 := by
      rcases le_or_gt (1 - Real.exp (-c / k)) 0 with h0 | h0
      · nlinarith [sq_nonneg t]
      · have hsq := Real.sq_sqrt h0.le
        have hm := mul_le_mul h h (Real.sqrt_nonneg _) ht0
        nlinarith
    linarith

end KRecordKL
