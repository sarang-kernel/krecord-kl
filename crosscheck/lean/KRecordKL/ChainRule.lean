import Mathlib

/-!
# Decomposition (4.6): the chain rule for Kullback–Leibler divergence

The paper's Remark 4.2, (4.6), reads (`docs/theory.md` §2(f))

  H_tot = F_n H̄ + F_n ln(F_n/F_m) + F̄_n H + F̄_n ln(F̄_n/F̄_m),

with `F_a = F_{a,k}(t)`, `H̄` the past measure and `H` the residual measure. It is the chain
rule for KL divergence applied to the partition `{X ≤ t}`, `{X > t}`: the divergence of the
indicator of `{X ≤ t}` (the two `ln` terms) plus the mixture of the conditional divergences.

Here the identity is proved for finitely supported distributions on a finite type `α`
partitioned into a finite set `S` (playing `{X ≤ t}`) and its complement `Sᶜ` (playing
`{X > t}`). The proof uses only `log (x * y) = log x + log y` for `x, y ≠ 0`, distributivity
and `∑_S + ∑_{Sᶜ} = ∑`; the continuous case is the same algebra with sums replaced by integrals.
-/

namespace KRecordKL

open Finset

variable {α : Type*} [Fintype α] [DecidableEq α]

/-- Mass of `p` on `S`. -/
noncomputable def mass (p : α → ℝ) (S : Finset α) : ℝ := ∑ x ∈ S, p x

/-- `∑_{x ∈ S} p x log (p x / q x)`. -/
noncomputable def klOn (p q : α → ℝ) (S : Finset α) : ℝ :=
  ∑ x ∈ S, p x * Real.log (p x / q x)

/-- KL divergence `∑_x p x log (p x / q x)`. -/
noncomputable def kl (p q : α → ℝ) : ℝ := ∑ x, p x * Real.log (p x / q x)

/-- KL divergence between the conditional laws `p(· | S)` and `q(· | S)`. -/
noncomputable def condKL (p q : α → ℝ) (S : Finset α) : ℝ :=
  ∑ x ∈ S, (p x / mass p S) * Real.log ((p x / mass p S) / (q x / mass q S))

omit [Fintype α] [DecidableEq α] in
/-- One block of the chain rule: `P · KL(p|S ‖ q|S) + P log (P/Q) = ∑_S p log (p/q)`,
with `P = p(S)`, `Q = q(S)`. Only `P, Q ≠ 0` and absolute continuity on `S` are needed. -/
theorem block_identity (p q : α → ℝ) (S : Finset α)
    (hP : mass p S ≠ 0) (hQ : mass q S ≠ 0) (hac : ∀ x ∈ S, p x ≠ 0 → q x ≠ 0) :
    mass p S * condKL p q S + mass p S * Real.log (mass p S / mass q S) = klOn p q S := by
  have hterm : ∀ x ∈ S,
      mass p S * ((p x / mass p S) * Real.log ((p x / mass p S) / (q x / mass q S)))
        = p x * Real.log (p x / q x) - p x * Real.log (mass p S / mass q S) := by
    intro x hx
    by_cases hpx : p x = 0
    · simp [hpx]
    · have hqx : q x ≠ 0 := hac x hx hpx
      have e : (p x / mass p S) / (q x / mass q S) = (p x / q x) * (mass p S / mass q S)⁻¹ := by
        field_simp
      rw [e, Real.log_mul (div_ne_zero hpx hqx) (inv_ne_zero (div_ne_zero hP hQ)), Real.log_inv]
      field_simp
      ring
  unfold condKL klOn
  rw [Finset.mul_sum, Finset.sum_congr rfl hterm, Finset.sum_sub_distrib, ← Finset.sum_mul]
  have hm : ∑ x ∈ S, p x = mass p S := rfl
  rw [hm]
  ring

/-- **Chain rule (4.6), finite form.** For `p, q : α → ℝ`, a set `S` and its complement, with
nonzero block masses and `p x ≠ 0 → q x ≠ 0`:

  KL(p ‖ q) = P·KL(p|S ‖ q|S) + P log(P/Q) + P'·KL(p|Sᶜ ‖ q|Sᶜ) + P' log(P'/Q'),

where `P = p(S)`, `Q = q(S)`, `P' = p(Sᶜ)`, `Q' = q(Sᶜ)`. -/
theorem kl_chain_rule (p q : α → ℝ) (S : Finset α)
    (hP : mass p S ≠ 0) (hQ : mass q S ≠ 0) (hP' : mass p Sᶜ ≠ 0) (hQ' : mass q Sᶜ ≠ 0)
    (hac : ∀ x, p x ≠ 0 → q x ≠ 0) :
    kl p q = mass p S * condKL p q S + mass p S * Real.log (mass p S / mass q S)
      + (mass p Sᶜ * condKL p q Sᶜ + mass p Sᶜ * Real.log (mass p Sᶜ / mass q Sᶜ)) := by
  rw [block_identity p q S hP hQ (fun x _ => hac x),
    block_identity p q Sᶜ hP' hQ' (fun x _ => hac x)]
  unfold kl klOn
  exact (Finset.sum_add_sum_compl S _).symm

/-- The complement mass of a probability vector: `p(Sᶜ) = 1 - p(S)`. -/
theorem mass_compl (p : α → ℝ) (S : Finset α) (hsum : ∑ x, p x = 1) :
    mass p Sᶜ = 1 - mass p S := by
  have h := Finset.sum_add_sum_compl S p
  unfold mass
  linarith

/-- **(4.6) in the paper's notation.** Let `p` and `q` be probability vectors on `α` (the laws of
`X_{n,k}` and `X_{m,k}`), with `q` positive, and let `S` be the event `{X ≤ t}`. Write
`Fn = p(S)`, `Fm = q(S)`, `Hbar = KL(p|S ‖ q|S)` (past part) and `H = KL(p|Sᶜ ‖ q|Sᶜ)`
(residual part). If `0 < Fn < 1` and `0 < Fm < 1`, then

  H_tot = Fn·Hbar + Fn ln(Fn/Fm) + (1 - Fn)·H + (1 - Fn) ln((1 - Fn)/(1 - Fm)). -/
theorem eq_4_6 (p q : α → ℝ) (S : Finset α)
    (hp1 : ∑ x, p x = 1) (hq1 : ∑ x, q x = 1) (hq : ∀ x, 0 < q x)
    (hFn0 : 0 < mass p S) (hFn1 : mass p S < 1) (hFm0 : 0 < mass q S) (hFm1 : mass q S < 1) :
    kl p q = mass p S * condKL p q S + mass p S * Real.log (mass p S / mass q S)
      + (1 - mass p S) * condKL p q Sᶜ
      + (1 - mass p S) * Real.log ((1 - mass p S) / (1 - mass q S)) := by
  have hc := kl_chain_rule p q S hFn0.ne' hFm0.ne'
    (by rw [mass_compl p S hp1]; exact sub_ne_zero.mpr (ne_of_gt hFn1))
    (by rw [mass_compl q S hq1]; exact sub_ne_zero.mpr (ne_of_gt hFm1))
    (fun x _ => (hq x).ne')
  rw [hc, mass_compl p S hp1, mass_compl q S hq1]
  ring

end KRecordKL
