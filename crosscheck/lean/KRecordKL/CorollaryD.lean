import KRecordKL.Phi

/-!
# The derivative formula and Corollary D

`docs/theory.md` §4 (derivative formula) and §6 (Corollary D). Let `Gn = Γ(n, ·)`,
`Gm = Γ(m, ·)` and `J = J_n` be functions of `s`, and

  D(u) = ln(Gm(u)/Gn(u)) + (n - m) J(u)/Gn(u),   h_a(u) = u^(a-1) e^(-u)/Γ(a, u).

The incomplete gamma functions are not formalised. Their derivatives (fundamental theorem of
calculus for `∫_s^∞`) and positivity are hypotheses:

  Gn'(s) = -s^(n-1) e^(-s),  Gm'(s) = -s^(m-1) e^(-s),  J'(s) = -s^(n-1) e^(-s) ln s.

From these the derivative formula `D'(s) = h_n(s) [D(s) - (r - 1 - ln r)]`, `r = h_m/h_n`, is
proved (`hasDerivAt_Dfun`). Corollary D then follows from Proposition B (`D` non-increasing,
a hypothesis here; its sign argument is in `KRecordKL.PropB`).
-/

namespace KRecordKL

open Real Set Filter Topology

/-- `D_{n,m}(u) = ln(Gm u / Gn u) + (n - m) J(u)/Gn(u)`. -/
noncomputable def Dfun (n m : ℝ) (Gn Gm J : ℝ → ℝ) (u : ℝ) : ℝ :=
  Real.log (Gm u / Gn u) + (n - m) * (J u / Gn u)

/-- `h_a(u) = u^(a-1) e^(-u) / G(u)` with `G = Γ(a, ·)`. -/
noncomputable def hfun (a : ℝ) (G : ℝ → ℝ) (u : ℝ) : ℝ := u ^ (a - 1) * Real.exp (-u) / G u

theorem hfun_pos {a s : ℝ} {G : ℝ → ℝ} (hs : 0 < s) (hG : 0 < G s) : 0 < hfun a G s := by
  unfold hfun
  have := Real.rpow_pos_of_pos hs (a - 1)
  positivity

/-- `ln(h_m/h_n) = (m - n) ln s - ln(Γ(m,s)/Γ(n,s))`. -/
theorem log_hazard_ratio {n m s : ℝ} {Gn Gm : ℝ → ℝ} (hs : 0 < s) (hGn : 0 < Gn s)
    (hGm : 0 < Gm s) :
    Real.log (hfun m Gm s / hfun n Gn s) = (m - n) * Real.log s - Real.log (Gm s / Gn s) := by
  have h1 : s ^ (n - 1) ≠ 0 := (Real.rpow_pos_of_pos hs _).ne'
  have h2 : s ^ (m - 1) ≠ 0 := (Real.rpow_pos_of_pos hs _).ne'
  have he : Real.exp (-s) ≠ 0 := (Real.exp_pos _).ne'
  have hGn' : Gn s ≠ 0 := hGn.ne'
  have hGm' : Gm s ≠ 0 := hGm.ne'
  have key : hfun m Gm s / hfun n Gn s = s ^ (m - n) * (Gm s / Gn s)⁻¹ := by
    have e : s ^ (m - n) = s ^ (m - 1) / s ^ (n - 1) := by
      rw [← Real.rpow_sub hs]
      congr 1
      ring
    unfold hfun
    rw [e]
    field_simp
  have hp : 0 < s ^ (m - n) := Real.rpow_pos_of_pos hs _
  rw [key, Real.log_mul hp.ne' (inv_ne_zero (div_ne_zero hGm' hGn')), Real.log_inv,
    Real.log_rpow hs]
  ring

/-- The two intermediate forms of `docs/theory.md` §4 agree with the final one:
`h_n - h_m + d h_n (μ - ln s) = h_n [D - (r - 1 - ln r)]`, where `μ = J/Γ(n,s)`. -/
theorem derivative_forms_agree {n m s : ℝ} {Gn Gm J : ℝ → ℝ} (hs : 0 < s) (hGn : 0 < Gn s)
    (hGm : 0 < Gm s) :
    hfun n Gn s - hfun m Gm s + (n - m) * hfun n Gn s * (J s / Gn s - Real.log s)
      = hfun n Gn s * (Dfun n m Gn Gm J s - phi (hfun m Gm s / hfun n Gn s)) := by
  have hn : hfun n Gn s ≠ 0 := (hfun_pos (a := n) hs hGn).ne'
  have hGn' : Gn s ≠ 0 := hGn.ne'
  unfold phi Dfun
  rw [log_hazard_ratio hs hGn hGm]
  field_simp
  ring

/-- `d(μ - ln s) = D + ln r` (`docs/theory.md` §4, step 2), pure algebra. -/
theorem mu_minus_log_identity {n m s : ℝ} {Gn Gm J : ℝ → ℝ} (hs : 0 < s) (hGn : 0 < Gn s)
    (hGm : 0 < Gm s) :
    (n - m) * (J s / Gn s - Real.log s)
      = Dfun n m Gn Gm J s + Real.log (hfun m Gm s / hfun n Gn s) := by
  rw [log_hazard_ratio hs hGn hGm]
  unfold Dfun
  ring

/-- **Derivative formula** (first-derivative identity of the paper's proof of Theorem 2.2,
lines 201–202, on the gamma scale):

  D'(s) = h_n(s) [D(s) - (r - 1 - ln r)],  r = h_m(s)/h_n(s).

Hypotheses: the derivatives of `Γ(n, ·)`, `Γ(m, ·)`, `J_n` at `s` and positivity of the gamma
values. -/
theorem hasDerivAt_Dfun {n m s : ℝ} {Gn Gm J : ℝ → ℝ} (hs : 0 < s)
    (hGn : HasDerivAt Gn (-(s ^ (n - 1) * Real.exp (-s))) s)
    (hGm : HasDerivAt Gm (-(s ^ (m - 1) * Real.exp (-s))) s)
    (hJ : HasDerivAt J (-(s ^ (n - 1) * Real.exp (-s) * Real.log s)) s)
    (hGnpos : 0 < Gn s) (hGmpos : 0 < Gm s) :
    HasDerivAt (Dfun n m Gn Gm J)
      (hfun n Gn s * (Dfun n m Gn Gm J s - phi (hfun m Gm s / hfun n Gn s))) s := by
  have hq := hGm.div hGn hGnpos.ne'
  have hlog := hq.log (div_pos hGmpos hGnpos).ne'
  have hJq := (hJ.div hGn hGnpos.ne').const_mul (n - m)
  have hD := hlog.add hJq
  rw [← derivative_forms_agree hs hGnpos hGmpos]
  have h1 : s ^ (n - 1) ≠ 0 := (Real.rpow_pos_of_pos hs _).ne'
  have h2 : s ^ (m - 1) ≠ 0 := (Real.rpow_pos_of_pos hs _).ne'
  have he : Real.exp (-s) ≠ 0 := (Real.exp_pos _).ne'
  have hGn' : Gn s ≠ 0 := hGnpos.ne'
  have hGm' : Gm s ≠ 0 := hGmpos.ne'
  show HasDerivAt (fun u => Real.log (Gm u / Gn u) + (n - m) * (J u / Gn u)) _ s
  convert hD using 1
  simp only [Pi.div_apply]
  unfold hfun
  field_simp
  ring

/-- A function that is non-increasing on a neighbourhood of `x` and has derivative `f'` at `x`
has `f' ≤ 0`. -/
theorem hasDerivAt_nonpos_of_antitoneOn {f : ℝ → ℝ} {f' x : ℝ} {U : Set ℝ} (hU : U ∈ 𝓝 x)
    (hf : AntitoneOn f U) (hd : HasDerivAt f f' x) : f' ≤ 0 := by
  have ht := hasDerivAt_iff_tendsto_slope.mp hd
  have hxU : x ∈ U := mem_of_mem_nhds hU
  apply le_of_tendsto ht
  have hU' : ∀ᶠ y in 𝓝[≠] x, y ∈ U := nhdsWithin_le_nhds hU
  filter_upwards [hU', self_mem_nhdsWithin] with y hyU hyx
  have hyx' : y ≠ x := hyx
  rw [slope_def_field]
  rcases lt_or_gt_of_ne hyx' with h | h
  · have hle : f x ≤ f y := hf hyU hxU h.le
    exact div_nonpos_iff.mpr (Or.inl ⟨by linarith, by linarith⟩)
  · have hle : f y ≤ f x := hf hxU hyU h.le
    exact div_nonpos_iff.mpr (Or.inr ⟨by linarith, by linarith⟩)

/-- **Corollary D, gamma scale.** For `s > 0`, `D_{n,m}(s) ≤ r - 1 - ln r` with
`r = h_m(s)/h_n(s)`.
Hypotheses: the derivative facts of `hasDerivAt_Dfun`, positivity of `Γ(n,s)`, `Γ(m,s)`, and
Proposition B in its weak form (`D` non-increasing on `(0, ∞)`). -/
theorem corollaryD {n m s : ℝ} {Gn Gm J : ℝ → ℝ} (hs : 0 < s)
    (hGn : HasDerivAt Gn (-(s ^ (n - 1) * Real.exp (-s))) s)
    (hGm : HasDerivAt Gm (-(s ^ (m - 1) * Real.exp (-s))) s)
    (hJ : HasDerivAt J (-(s ^ (n - 1) * Real.exp (-s) * Real.log s)) s)
    (hGnpos : 0 < Gn s) (hGmpos : 0 < Gm s)
    (hB : AntitoneOn (Dfun n m Gn Gm J) (Set.Ioi 0)) :
    Dfun n m Gn Gm J s ≤ phi (hfun m Gm s / hfun n Gn s) := by
  have hd := hasDerivAt_Dfun hs hGn hGm hJ hGnpos hGmpos
  have hle := hasDerivAt_nonpos_of_antitoneOn (Ioi_mem_nhds hs) hB hd
  have hh := hfun_pos (a := n) hs hGnpos
  by_contra hc
  push Not at hc
  have := mul_pos hh (sub_pos.mpr hc)
  linarith

/-- **Corollary D on the t-scale.** With `λ_{a,k}(t) = c · h_a(s)`, `c = k λ_F(t) > 0`, and
`ρ = λ_{m,k}(t)/λ_{n,k}(t)`: `H(t) = D_{n,m}(s) ≤ ρ - 1 - ln ρ`. -/
theorem corollaryD_tscale {n m s c : ℝ} {Gn Gm J : ℝ → ℝ} (hs : 0 < s) (hc : 0 < c)
    (hGn : HasDerivAt Gn (-(s ^ (n - 1) * Real.exp (-s))) s)
    (hGm : HasDerivAt Gm (-(s ^ (m - 1) * Real.exp (-s))) s)
    (hJ : HasDerivAt J (-(s ^ (n - 1) * Real.exp (-s) * Real.log s)) s)
    (hGnpos : 0 < Gn s) (hGmpos : 0 < Gm s)
    (hB : AntitoneOn (Dfun n m Gn Gm J) (Set.Ioi 0)) :
    Dfun n m Gn Gm J s ≤ phi ((c * hfun m Gm s) / (c * hfun n Gn s)) := by
  rw [mul_div_mul_left _ _ hc.ne']
  exact corollaryD hs hGn hGm hJ hGnpos hGmpos hB

/-- For `n < m`, `ρ = h_m/h_n < 1` when `Γ(m,s) > s^(m-n) Γ(n,s)` (strict integrand comparison
for `s > 0`), so Corollary D is strictly sharper than the corrected Bound 1
`H ≤ ln(h_n/h_m) = -ln ρ`. -/
theorem corollaryD_sharper_than_bound1 {n m s : ℝ} {Gn Gm : ℝ → ℝ} (hs : 0 < s)
    (hGn : 0 < Gn s) (hGm : 0 < Gm s) (hG : s ^ (m - n) * Gn s < Gm s) :
    hfun m Gm s / hfun n Gn s < 1 ∧
      phi (hfun m Gm s / hfun n Gn s) < -Real.log (hfun m Gm s / hfun n Gn s) := by
  have h1 : s ^ (n - 1) ≠ 0 := (Real.rpow_pos_of_pos hs _).ne'
  have h2 : s ^ (m - 1) ≠ 0 := (Real.rpow_pos_of_pos hs _).ne'
  have he : Real.exp (-s) ≠ 0 := (Real.exp_pos _).ne'
  have key : hfun m Gm s / hfun n Gn s = s ^ (m - n) * Gn s / Gm s := by
    have e : s ^ (m - n) = s ^ (m - 1) / s ^ (n - 1) := by
      rw [← Real.rpow_sub hs]
      congr 1
      ring
    unfold hfun
    rw [e]
    field_simp
  have hlt : hfun m Gm s / hfun n Gn s < 1 := by
    rw [key, div_lt_one hGm]
    exact hG
  exact ⟨hlt, phi_lt_neg_log hlt⟩

end KRecordKL
