# Theory: the residual Kullback–Leibler measure of k-record values, corrected and completed

This document states and proves every result the library implements. It covers the results of the original draft that are correct, the corrected forms of those that are not, and the new results found during the review (Propositions A, A′ and B, Corollaries C and D). Wherever a result is checked numerically, the check identifier (C1–C24) refers to `docs/verification.md`, and the code location is given.

Equation numbers such as (2.1) or (5.3) are the paper's **printed** numbers. The LaTeX labels in the source differ; `docs/corrections.md` §0 has the table of labels.

---

## 1. Setting and notation

| Symbol | Meaning |
|---|---|
| F, F̄ = 1 − F, f | parent distribution, survival function and density (F continuous) |
| Λ(x) = −ln F̄(x) | cumulative hazard of the parent; λ_F = f/F̄ is its hazard rate |
| X_{n,k} | nth upper k-record value of an i.i.d. sequence from F |
| f_{n,k}, F̄_{n,k} | density and survival function of X_{n,k} |
| Γ(a, s) = ∫ₛ^∞ u^{a−1}e^{−u} du | upper incomplete gamma function (unregularised) |
| γ(a, s) = Γ(a) − Γ(a, s) | lower incomplete gamma function |
| J_a(s) = ∫ₛ^∞ u^{a−1}e^{−u} ln u du | equal to ∂Γ(b, s)/∂b at b = a |
| L_a(s) = ∫₀ˢ u^{a−1}e^{−u} ln u du | equal to ∂γ(b, s)/∂b at b = a |
| ψ | digamma function; γ_E = 0.5772… is Euler's constant |
| h_a(s) = s^{a−1}e^{−s}/Γ(a, s) | hazard rate of Gamma(a, 1) |
| ρ_a(s) = s^{a−1}e^{−s}/γ(a, s) | reverse hazard rate of Gamma(a, 1) |
| λ_{n,k} = f_{n,k}/F̄_{n,k}, r_{n,k} = f_{n,k}/F_{n,k} | hazard and reverse hazard rates of X_{n,k} |
| d = n − m | |
| s = s(t) = −k ln F̄(t) = kΛ(t) | the gamma-scale point of t |

**The paper's measures:**

- **Residual measure (2.1):**
  H(t) = H(f_{n,k}/f_{m,k}; t) = ∫ₜ^∞ (f_{n,k}/F̄_{n,k}(t)) ln[(f_{n,k}(x)/F̄_{n,k}(t)) / (f_{m,k}(x)/F̄_{m,k}(t))] dx.
- **Past-lifetime measure H̄(t):** the same integral over (0, t), with F_{n,k}(t) and F_{m,k}(t) in place of F̄_{n,k}(t) and F̄_{m,k}(t).
- **Unconditional divergence:** H_tot = H(f_{n,k}/f_{m,k}).
- **k-versus-l measure:** H(f_{n,k}/f_{n,l}; t), the residual measure between the nth k-record and the nth l-record.

**Record laws.**
- Upper k-records (paper (1.4)): f_{n,k}(x) = kⁿ/Γ(n) · Λ(x)^{n−1} F̄(x)^{k−1} f(x).
- Lower k-records (paper (1.5)): the same with −ln F in place of Λ and F in place of F̄.

The orders n, m and the parameters k, l are positive integers in the record model. Every formula below holds for real n, m, k, l > 0, and the library accepts real values.

---

## 2. Proposition A: reduction to the gamma scale

**Lemma 2.1 (gamma representation).** U = kΛ(X_{n,k}) has the Gamma(n, 1) law. Consequently F̄_{n,k}(t) = Γ(n, kΛ(t))/Γ(n).

*Proof.* Take the density (1.4) and substitute u = kΛ(x). Then du = k f(x)/F̄(x) dx and F̄(x)^k = e^{−u}, so

f_{n,k}(x) dx = (1/Γ(n)) (kΛ)^{n−1} F̄^k · (k f/F̄) dx = u^{n−1}e^{−u}/Γ(n) du.

Intervals on which F is flat carry no mass under F, and they carry none under f_{n,k} either. The substitution is therefore one-to-one on a set of full measure. Integrating the density over (t, ∞) gives the survival function. ∎

This is the classical representation: X_{n,k} has the law of Λ⁻¹(G/k) with G ~ Gamma(n, 1). The library uses it as its sampler (`KRecord.sample`). Check C1 tests it against a simulation of the record definition (`_direct.simulate_upper_records`, `simulate_lower_records`).

**Proposition A.** For every continuous F, every n, m, k > 0 and every t with F̄(t) > 0,

H(t) = D_{n,m}(s), with s = −k ln F̄(t), where

**D_{n,m}(s) = ln[Γ(m, s)/Γ(n, s)] + (n − m) J_n(s)/Γ(n, s).**

D_{n,m}(s) is the Kullback–Leibler divergence between Gamma(n, 1) and Gamma(m, 1), both left-truncated at s.

*Proof.*
1. By Lemma 2.1, the map x ↦ u = kΛ(x) sends both X_{n,k} and X_{m,k} to gamma variables, U_n ~ Gamma(n, 1) and U_m ~ Gamma(m, 1). The map is the same for both, because it depends only on F and k.
2. The event {X > t} coincides, up to a null set, with {U > s}.
3. The residual laws are the laws given the event, so they map to the truncated laws of U_n and U_m given U > s.
4. KL divergence is invariant under a common bijection of the sample space. Here the bijection is the restriction of the map to the support, which is strictly increasing there.
5. Hence H(t) is the divergence between the truncated gammas. With g_a(u) = u^{a−1}e^{−u}, it equals

   E[ ln( (g_n(U)/Γ(n, s)) / (g_m(U)/Γ(m, s)) ) | U > s ] = ln[Γ(m, s)/Γ(n, s)] + (n − m) E[ln U | U > s],

   where U ~ Gamma(n, 1). Finally, E[ln U | U > s] = J_n(s)/Γ(n, s). ∎

The paper's Lemma 4.1 (line 316) is this formula with Γ(m) F̄_{m,k}(t) written for Γ(m, s); it is correct.
- **Checks:** C2 (42 cases; direct integration in x agrees to better than 10⁻³⁰) and `tests/test_measures.py::test_proposition_A_residual`.
- **Code:** `divergence.D` is D_{n,m}, and `measures.residual_kl` composes it with `Parent.s_of_t`.

**Consequences.**

**(a) Distribution-free in s.**
- H depends on F only through F̄(t).
- It depends on k and F only through the product kΛ(t).
- If k is unknown, H determines only F̄(t)^k.
- Figure `fig_collapse.png` shows H(t) for five parents. Against t the curves differ; against s they lie on the single curve D_{3,1}.


![H(t) for five parents with (n, m, k) = (3, 1, 2): against t the curves differ; against s = −k ln F̄(t) they lie on D_3,1(s).](../results/figures/fig_collapse.png)

**(b) Unconditional divergence.** At s = 0 the truncation is void, and

H_tot = D_{n,m}(0) = ln Γ(m) − ln Γ(n) + (n − m) ψ(n),

using E ln U = ψ(n). This is free of k and of F.
- For n = m + 1 it equals ψ(m + 1) − ln m, which is K(f_{m+1,k} ‖ f_{m,k}) for two consecutive upper k-records. Ahmadi and Mohtashami Borzadaran (2013, p. 7) give the same expression, K(f_{m+1,k} ‖ f_{m,k}) = ψ(m + 1) − log m, for consecutive upper k-records (checked against the paper's text on 3 December 2026; decision D5).
- Values: 1.15242148964 for (3, 1), and 1 − γ_E = 0.4227843351 for (2, 1) (C11, C14).
- Code: `total_kl`.

**(c) The k-versus-l measure.** With s = −k ln F̄(t), the nth l-record satisfies −k ln F̄(X_{n,l}) = (k/l) G′ with G′ ~ Gamma(n, 1). On the k-scale it is therefore Gamma(n) with rate r = l/k. The same computation as in the proof gives

H(f_{n,k}/f_{n,l}; t) = ln[Γ(n, rs)/Γ(n, s)] − n ln r + (r − 1) Γ(n+1, s)/Γ(n, s),

since E[U | U > s] = Γ(n+1, s)/Γ(n, s). This is the paper's Lemma 4.2, (4.3), written on the gamma scale; Lemma 4.2 is correct.
- **Limits:** n(r − 1 − ln r) at s = 0, and r − 1 − ln r as s → ∞. For n = 1 the value is r − 1 − ln r = ln(k/l) + l/k − 1 for every s. This is the proportional-hazards case: the first k-record has hazard kλ_F. For k = 2 and l = 5 the value is 0.583709268126 (C13).
- **Checks:** C4, C17. **Code:** `D_kvl`, `k_vs_l_kl`.

**(d) Past-lifetime measure.** By the same argument on {U < s},

H̄(t) = D̄_{n,m}(s) = ln[γ(m, s)/γ(n, s)] + (n − m) L_n(s)/γ(n, s).

- **Limits.** As s → 0, write U = sW, with W ~ Beta(n, 1) in the limit. Then D̄ tends to KL(Beta(n, 1) ‖ Beta(m, 1)) = ln(n/m) + m/n − 1, which is 0.431945622 for (3, 1). As s → ∞, D̄ tends to H_tot.
- **Checks:** C15, C22. **Code:** `D_past`, `past_kl`.

**(e) Property 2 of the paper follows at once.** Let Y = φ(X) with φ strictly increasing. Then Ḡ(y) = F̄(φ⁻¹(y)), so the s of Y at t equals the s of X at φ⁻¹(t). Differentiability of φ is not needed. **Check:** C7, using X ~ Exp(1) and Y = X², which is Weibull(1/2).

**(f) Decomposition (4.6).** It is the chain rule for KL divergence applied to the partition {X ≤ t}, {X > t}, for t with 0 < F_{n,k}(t), F_{m,k}(t) < 1 (so that the past and residual laws exist):

H_tot = F_{n,k} H̄ + F_{n,k} ln(F_{n,k}/F_{m,k}) + F̄_{n,k} H + F̄_{n,k} ln(F̄_{n,k}/F̄_{m,k}).

It is correct (C11). **Code:** `paper.eq_4_6`.

---

## 3. Proposition A′: lower records

For lower k-records, put u = −k ln F(x). Then −k ln F(X^L_{n,k}) ~ Gamma(n, 1), by the proof of Lemma 2.1 with F in place of F̄. Since u is *decreasing* in x:
- the event {X > t} becomes {U < u(t)};
- the event {X < t} becomes {U > u(t)}.

**Proposition A′.** For lower k-records, the residual measure at t equals D̄_{n,m}(u(t)), and the past measure equals D_{n,m}(u(t)), with u(t) = −k ln F(t).

The proof is that of Proposition A with the inequality reversed. It is checked by direct integration in `tests/test_measures.py::test_lower_record_duality`.

The paper defines the lower-record density (1.5) but never uses it. The library implements lower records for their density, survival function and sampler (`KRecord(kind="lower")`). The paper's measures are upper-record measures, and the library's measure functions are upper-record only.

---

## 4. Proposition B: monotonicity in t, and the large-s expansion

**Proposition B.** Let n, m > 0 with n ≠ m. Then D_{n,m}(s) is strictly decreasing on [0, ∞). It falls from H_tot at s = 0 to 0 as s → ∞. Consequently H(t) is non-increasing in t, and strictly decreasing wherever F̄ is strictly decreasing.

*Proof.*

**Step 1: centred cumulant form.** Let U ~ Gamma(n, 1). Let X_s be the law of ln U given U > s, and X_0 that of ln U. The density ratio of the two truncated gammas is proportional to u^{m−n} = e^{−d ln u}. Hence

D_{n,m}(s) = d E[X_s] + ln E[e^{−d X_s}] = ln E exp(−d (X_s − E X_s)).

These expectations are finite:
- for s > 0, because e^{−dX} = U^{−d} with U > s > 0, and U has all moments;
- for s = 0, because E U^{−d} = Γ(m)/Γ(n) < ∞ when m > 0.

Step 4 below also uses E|g′(A) B| < ∞ and E|φ(Y)| < ∞ for g(x) = e^{−dx}; these hold for the same reason, since every moment of U and of U^{−d} is finite under the truncated gamma laws (the Lean formalisation in `crosscheck/lean/` states them as hypotheses).

**Step 2: log-concavity.** ln U has density proportional to exp(n x − eˣ). Its log has second derivative −eˣ < 0, so it is strictly log-concave. A strictly log-concave density has a strictly increasing hazard rate, h(x) = f(x)/(1 − F(x)).

**Step 3: dispersive order.** Truncation at a = ln s does not change the hazard rate on (a, ∞). Let Q_s be the quantile function of X_s, and let p ∈ (0, 1). Differentiating 1 − F_s(Q_s(p)) = 1 − p gives

dQ_s/dp = 1 / [(1 − p) h(Q_s(p))].

For s < s′, the law X_{s′} is X truncated at a larger point, so Q_{s′}(p) > Q_s(p) for every p. Since h is strictly increasing, dQ_{s′}/dp < dQ_s/dp. This means X_{s′} precedes X_s in the dispersive order. Equivalently, X_s has the law of φ(X_{s′}), where φ = Q_s ∘ Q_{s′}⁻¹ has φ′ > 1, so φ(x) − x is strictly increasing on the support (ln s′, ∞) of X_{s′}, where φ is defined.

**Step 4: Chebyshev's covariance inequality.**
- Let Y ~ X_{s′}, and put A = Y − E Y and B = φ(Y) − Y − E[φ(Y) − Y].
- Then A + B = φ(Y) − E φ(Y), which has the law of X_s − E X_s.
- For a convex g, the tangent inequality g(A + B) ≥ g(A) + g′(A) B holds. Since E B = 0, taking expectations gives

  E g(A + B) ≥ E g(A) + Cov(g′(A), B).

- g′(A) and B are non-decreasing functions of the single variable Y, so their covariance is non-negative (Chebyshev).
- If g is strictly convex, the tangent inequality is strict wherever B ≠ 0. B is non-degenerate because φ(y) − y is strictly increasing and Y is non-degenerate. Hence E g(A + B) > E g(A).

**Step 5.** Take g(x) = e^{−dx}, which is strictly convex for d ≠ 0. Step 4 gives E exp(−d(X_s − EX_s)) > E exp(−d(X_{s′} − EX_{s′})), that is, D(s) > D(s′). This holds for either sign of d, and for s = 0 as well, since Step 3 holds with X_0 untruncated.

**Step 6: limits.** D(0) = H_tot by §2(b). D(s) → 0 by the expansion below. ∎

**Remark (strict derivative).** D is smooth, and Proposition B gives D′ ≤ 0. The stronger statement **D′(s) < 0 for every s > 0** follows from the infinitesimal form of Step 4.
- Take s′ = s + ε and write a = ln s.
- The truncated distribution function satisfies ∂F_a(y)/∂a = −h(a)(1 − F_a(y)).
- Hence ∂φ_ε(y)/∂ε at ε = 0 equals −h(a)/(s h(y)). So B_ε/ε → β(Y) = −h(ln s)/(s h(Y)) + const, which is strictly increasing in Y because h is.
- Step 4 gives D(s) − D(s + ε) ≥ ln(1 + Cov(g′(A_ε), B_ε)/E g(A_ε)).
- Dividing by ε and letting ε → 0 gives −D′(s) ≥ Cov(g′(A₀), β(Y₀))/E g(A₀) > 0. The limit is justified by dominated convergence, using the gamma moment bounds of Step 1.
- The covariance of two strictly increasing functions of a non-degenerate variable is strictly positive.

Corollary C does not need this remark. Corollary D needs only D′ ≤ 0, which follows from Proposition B. Check C6 found no violation of D′ < 0 at 6000 points (30 pairs, 200 points for s in [10⁻⁴, 10⁴]).

**Derivative formula.**
1. Differentiate the closed form, using
   - d ln Γ(a, s)/ds = −h_a(s);
   - dJ_n/ds = −s^{n−1}e^{−s} ln s;
   - d(J_n/Γ(n, s))/ds = h_n(s)(μ(s) − ln s), where μ(s) = E[ln U | U > s].

   This gives D′ = h_n − h_m + d h_n (μ − ln s).
2. From the closed form, d(μ − ln s) = D − ln[s^{d} Γ(m, s)/Γ(n, s)] = D + ln r, with r = h_m/h_n.
3. Substituting,

**D′(s) = h_n(s) [D(s) − (r − 1 − ln r)], r = h_m(s)/h_n(s).**

On the t-scale this reads H′(t) = λ_{n,k}[H(t) − (ρ − 1 − ln ρ)] with ρ = λ_{m,k}/λ_{n,k}, because λ_{a,k}(t) = kλ_F(t) h_a(s). This is the first-derivative identity in the paper's proof of Theorem 2.2 (lines 201–202); it is correct (C5).

**Right limit at s = 0.** As s → 0, h_a(s) ~ s^{a−1}/Γ(a), μ → ψ(n), and h_n ln s → 0 for n > 1. Hence:
- D′(0+) = 0 if n, m > 1;
- D′(0+) = −1 if m = 1 < n;
- D′(0+) = −∞ otherwise.

Check C23 gives D′(10⁻⁶) = −9.9999113 × 10⁻⁷ for (3, 2), −1.0 for (3, 1) and −25.476618 for (1, 3). **Code:** `D_prime`, `residual_kl_derivative`.

**Large-s expansion.**
- Write ε = 1/s and V = U − s given U > s. V has density proportional to w(v) = (1 + εv)^{n−1} e^{−v} on (0, ∞), and X_s = ln s + ln(1 + εV). By Step 1,

  D = ln E[(1 + εV)^{−d}] + d E[ln(1 + εV)].

- Expand (1 + εv)^{n−1} as a binomial series and integrate term by term against e^{−v}. This gives the moments of V as formal power series in ε:

  E[V^j] = Σ_i C(n−1, i) εⁱ (i + j)! / Σ_i C(n−1, i) εⁱ i!.

- Substituting these into the binomial series of (1 + εV)^{−d} and the logarithmic series of ln(1 + εV), and taking the logarithm of a power series with constant term 1, gives D = Σ_{j≥2} c_j(n, m) ε^j.
- The first two coefficients are

  **c₂ = d²/2, c₃ = d²(n − 3) − d³/3,**

  so D = d²/(2s²) + [d²(n − 3) − d³/3]/s³ + O(s⁻⁴).
- The moments grow factorially, so the series is asymptotic, not convergent.
- The library computes c₀, …, c₁₂ exactly for each (n, m) by this power-series arithmetic at 60 digits (`divergence.asymptotic_coeffs`). Example: (n, m) = (2, 1) gives 1/2, −4/3, 13/4, −46/5, ….
- The series is used only beyond the point where its last two kept terms fall below 10⁻¹⁵ of the leading term (`asymptotic_threshold`).
- **Checks:** C6 and C19; `tests/test_divergence.py::test_asymptotic_coefficients_exact` and `test_asymptotic_series_against_mp`.
- Figure `fig_D_curves.png` shows D_{n,m}(s) for five pairs, from H_tot at s = 0 to the d²/(2s²) law at large s.

![D_n,m(s) for (2, 1), (3, 1), (5, 2), (1, 3) and (2, 5).](../results/figures/fig_D_curves.png)

---

## 5. Corollary C: characterisation by inversion (replaces Theorem 2.2's proof)

**Corollary C.** Let F be continuous. Let n ≠ m and k be known, and suppose H(t) is known for t in the interior of the support. Then

F̄(t) = exp(−D_{n,m}⁻¹(H(t))/k),

so H determines F.

*Proof.* By Proposition B, D_{n,m} is a continuous strictly decreasing bijection from [0, ∞) onto (0, H_tot]. By Proposition A, H(t) = D_{n,m}(kΛ(t)). So Λ(t) = D⁻¹(H(t))/k, and Λ determines F. ∎

This needs no smoothness of F beyond continuity, and no Lipschitz condition.

**Conditioning.**
1. F̄ = e^{−s/k} gives dF̄/ds = −F̄/k, and ds/dh = 1/D′(s).
2. Hence the relative condition number of the map h ↦ F̄ is

   **κ = |d ln F̄ / d ln h| = h / (k |D′(s)|).**

3. Near s = 0 with min(n, m) ≥ 2, D′(0+) = 0 and κ is unbounded. For (n, m, k) = (3, 2, 1), κ = 2.3 × 10⁶ at s = 10⁻⁷ (`results/dev_measurements.csv`).
4. In the far tail, κ ≈ s/(2k) grows only linearly.

**Code.** `invert_D` and `recover_survival`.
- The bracket is seeded with s₀ = |d|/√(2h), from the leading asymptotic term, and widened geometrically; `s_cap` bounds the widening only.
- A `ConditioningWarning` is issued when κ > 10⁶.
- Check C6 inverts D for a Weibull parent with a 30-digit root find on the mp backend (`mpmath.findroot`) and recovers F̄ with error below 10⁻³⁰. The double-precision `invert_D` is tested separately, by `tests/test_bounds_inversion_estimation.py::test_inversion_round_trip` (tolerance 10⁻¹³ max(κ, 1)) and `test_invert_D_near_cap`.

**Why the paper's proof fails** (details in `docs/corrections.md` §2):
- It treats c(t) = λ_{n,k}/λ_{m,k} as known and common to the two candidate distributions. In fact c(t) is a function of the unknown F through s(t). Showing that c is common requires that H determine s, which is the injectivity of D, the statement to be proved.
- The printed c(t), the bracket in (2.5) and the printed f(t, y) are also wrong.

---

## 6. Corrected bounds and Corollary D

All the bounds below hold for every continuous F. None of them needs a condition on the shape of f.

**Monotone likelihood ratio.** By (5.2), f_{n,k}(x)/f_{m,k}(x) = k^{n−m} Γ(m)/Γ(n) · Λ(x)^{n−m}.
- This is increasing in x for n > m, and decreasing for n < m, whatever f is.
- The paper's "if f is increasing" hypothesis is therefore superfluous. Its proof never uses it.

**Bound 1, corrected.** Write the residual measure as the expectation, under the residual law of X_{n,k}, of ln[f_{n,k}(X)/f_{m,k}(X)] + ln[F̄_{m,k}(t)/F̄_{n,k}(t)].
- For n < m the ratio is at most its value at t, so

  **H(t) ≤ ln[λ_{n,k}(t)/λ_{m,k}(t)] (n < m),**

  with a positive right side.
- For n > m the inequality reverses: H(t) ≥ ln(λ_{n,k}/λ_{m,k}). But here ln(λ_{n,k}/λ_{m,k}) = ln[s^{n−m}Γ(m, s)/Γ(n, s)] ≤ 0, because Γ(n, s) ≥ s^{n−m}Γ(m, s). So this bound is weaker than H ≥ 0.
- The paper's "reversed for decreasing f" clause is false. For the exponential with rate 1.5, n = 3, m = 1, k = 2, H = 0.6613224 at t = 0.2, against a claimed upper bound of −2.2914118 (C9).
- **Code:** `residual_hazard_bound`.

**Bound 2, corrected.** On (0, t) the same ratio is at most its value at t when n > m, so

**H̄(t) ≤ ln[r_{n,k}(t)/r_{m,k}(t)] (n > m),**

with r_{n,k}/r_{m,k} = s^{n−m} γ(m, s)/γ(n, s). The paper omits n > m and imposes an unneeded condition on f. Its reversed claim is false: for the exponential with rate 1.5, n = 3, m = 1, k = 2 and t = 0.7, H̄ = 0.71545034 while the claimed lower bound is 1.7088682 (C10). **Code:** `past_reverse_hazard_bound`.

**Corollary D (new).**
- By Proposition B, D′ ≤ 0. The derivative formula then gives D(s) ≤ r − 1 − ln r. On the t-scale,

  **H(t) ≤ ρ − 1 − ln ρ, with ρ = λ_{m,k}(t)/λ_{n,k}(t), for every n ≠ m and every t with 0 < F̄(t) < 1 and f(t) > 0** (so that s > 0 and λ_F(t) > 0; at s = 0 the ratio of the gamma hazards is 0/0, 0 or ∞).

- For n < m we have ρ < 1, and ρ − 1 − ln ρ < −ln ρ, so Corollary D is sharper than Bound 1.
- For n > m it is the only informative upper bound, since Bound 1 is then vacuous.
- Figure `fig_bounds.png` shows both cases. **Code:** `residual_derivative_bound`.

![The residual measure H(t) with its corrected bounds for n < m and for n > m (exponential(1.5) parent, k = 2).](../results/figures/fig_bounds.png)

**Bound 3 is false and should be replaced by the exact value.**
- The paper claims H_tot ≤ ln(f_{n,k}(t)/f_{m,k}(t)) if f is increasing, with the reverse if f is decreasing.
- But H_tot is a constant (§2(b)), while ln(f_{n,k}/f_{m,k}) = ln Γ(m) − ln Γ(n) + (n − m) ln s takes every real value as t varies.
- For n > m, comparing with H_tot = ln Γ(m) − ln Γ(n) + d ψ(n) shows that the "≤" form holds **exactly when s ≥ e^{ψ(n)}**.
- The threshold is 1.5262051 for n = 2, 2.5162868 for n = 3 and 4.5091906 for n = 5 (C16).
- The proof fails because it substitutes the lower bound (5.1) for H into the term +F̄_{n,k}H of (4.6) while deriving an upper bound.

---

## 7. Corrected Properties 1–3

**Property 1 (positivity).**
- H(t) ≥ 0, with equality if and only if the two residual densities coincide on (t, ∞).
- For k-records, f_{n,k}/f_{m,k} ∝ Λ^{n−m} is not constant on (t, ∞) when n ≠ m and F̄(t) > 0.
- Hence H(t) > 0 if and only if n ≠ m. By Proposition B, H > 0 is immediate anyway.

**Property 2 (monotone transformations).** This is correct, and it follows from Proposition A (§2(e)). In the paper's proof, line 263 should read g(y) = f(φ⁻¹(y))/φ′(φ⁻¹(y)).

**Property 3, corrected.** The paper states it with reverse hazard rates (line 273). In that form it is false:
- Take n₁ = 2 and n₂ = n₃ = 1. Hypothesis (a) holds, because f_{2,k}/f_{1,k} ∝ Λ is increasing.
- Hypothesis (b) holds, because reverse hazard rates of k-records increase with n: X_{n,k} ≤_lr X_{n+1,k}.
- But the conclusion H(f_{2,k}/f_{1,k}) ≤ 0 contradicts Property 1.
- A counterexample with distinct indices is (3, 2, 1): D_{3,1}(1) = 0.4676399774 > D_{2,1}(1) = 0.1050265006 (C21).

With **hazard rates** the property holds. The proof:
1. Split ln(f₂ᵗ/f₃ᵗ) = ln(f₁ᵗ/f₃ᵗ) + ln(f₂ᵗ/f₁ᵗ). Taking the expectation under f₂ᵗ gives H(f_{n₂,k}/f_{n₃,k}; t) = E₂[ln(f₁ᵗ/f₃ᵗ)] + H(f_{n₂,k}/f_{n₁,k}; t).
2. Drop the second term, which is ≥ 0.
3. Hypothesis (b) with hazard rates makes the residual law of X_{n₂,k} stochastically larger than that of X_{n₁,k}. By (a), ln(f₁ᵗ/f₃ᵗ) is increasing, so E₂[ln(f₁ᵗ/f₃ᵗ)] ≥ E₁[ln(f₁ᵗ/f₃ᵗ)] = H(f_{n₁,k}/f_{n₃,k}; t). ∎

Inside the k-record family the hypotheses are an index order:
- (a) holds if and only if n₁ ≥ n₃;
- λ_{n,k} decreases in n, so (b) holds if and only if n₂ ≥ n₁.

The corrected property therefore says that **D_{n,n₃}(s) is non-decreasing in n for n ≥ n₃** (C8). **Code:** `paper.property3_claim`.

---

## 8. Remark 4.1, (4.2), Example 4.1, (4.4) and Example 4.2

The paper writes "ν\* ~ Γ(n; −k ln F̄(t))" (line 348), which does not define a distribution. Each of (4.2) and (4.4) holds under one reading of E(ln ν\*), but no single reading makes both hold:
- (4.2) holds when E(ln ν\*) is the partial expectation J_n(s)/Γ(n);
- (4.4) holds only when E(ln ν\*) is the unnormalised J_n(s).

The table in `docs/corrections.md` §6 gives the values under five readings; check C3 records four of them (the review script's four), and `tests/test_paper.py` asserts the fifth. The correct statement, in all three places, is

H(t) = ln[Γ(m, s)/Γ(n, s)] + (n − m) E[ln V | V > s], V ~ Gamma(n, 1).

**Code:** `paper.eq_4_2` and `paper.eq_4_4`, with `reading` ∈ {"partial", "conditional", "scale", "rate", "unnormalised"}.

---

## 9. The examples on the gamma scale

| Parent | F̄(x) | s(t) |
|---|---|---|
| exponential(a) | e^{−ax} | kat |
| finite range(a, b), 0 ≤ t < b | (1 − x/b)^a | −ka ln(1 − t/b) |
| uniform(b) | 1 − x/b | −k ln(1 − t/b) |
| Weibull(c) | exp(−x^c) | kt^c |
| f(x) = 2x on (0, 1] | 1 − x² | −k ln(1 − t²) |

By Proposition A, every example of the paper is D_{n,m} evaluated at the s(t) of this table.

**Example 5.1 (exponential).**
- The first display bounds H above by ln[(kat)^{n−m} Γ(m, s)/Γ(n, s)] = ln(λ_{n,k}/λ_{m,k}). For n > m this right side is ≤ 0, so the display is false at every t (C12, C14).
- The second display, H_tot ≥ ln[(kat)^{n−m}Γ(m)/Γ(n)], holds exactly when ln(kat) ≤ ψ(n). So it fails for t > e^{ψ(n)}/(ka). For n = 2 and k = a = 1 the threshold is e^{1−γ_E} = 1.5262051.

**Example 5.2 (f = 2x).**
- The first display is true but vacuous, since its right side is ≤ 0.
- The second display holds exactly when s ≥ e^{ψ(n)}, that is, for t ≥ √(1 − exp(−e^{ψ(n)}/k)). For n = 2 and k = 1 it fails for t < 0.88467002 (C14).

**Code.** `paper.example_5_1`, `paper.example_5_2` and `paper.example_thresholds`. Figure `fig_example_5_1.png` shows Example 5.1.

![Example 5.1: the printed bounds against the true values.](../results/figures/fig_example_5_1.png)

---

## 10. The plug-in estimator (extension)

By Proposition A, H(t) depends on the data only through p = F̄(t).
- From an i.i.d. sample of size N, the natural estimate is Ĥ = D(−k ln p̂), with p̂ = #{x_i > t}/N.
- The map p ↦ D(−k ln p) is increasing on [0, 1], because D is decreasing in s and s is decreasing in p.
- Therefore the exact Clopper–Pearson interval [p_lo, p_hi] for p maps to an interval [D(−k ln p_lo), D(−k ln p_hi)] for H. Its coverage is at least the nominal level, because the event p ∈ [p_lo, p_hi] is the same event as H ∈ [D(−k ln p_lo), D(−k ln p_hi)].
- The delta-method standard error |D′(ŝ)| k √((1 − p̂)/(N p̂)) is reported as auxiliary. It understates the uncertainty where D′ ≈ 0.

`tests/test_bounds_inversion_estimation.py::test_estimator_coverage` checks the coverage with 2000 seeded replications. **Code:** `estimate_residual_kl`.


---

## 11. The applications toolkit: mathematical basis (R1–R10)

The subpackage `krecord_kl.apps` (`docs/apps.md`) rests on the statements below. Each carries a status:
- *repository*: proved in §§2–10 and checked in `docs/verification.md`;
- *classical*: a standard result, with a reference;
- *derived here*: proved in this section. No literature search beyond the cited sources was made, so the label does not claim novelty.

Propositions B′ (R5) and E (R6) were checked by a reviewer independent of the author before the case studies were scored on them. The verdict was "accept with minor revisions": no step was wrong, two steps of Proposition E had gaps, and references and definitions were missing; all ten findings were applied (`docs/reviews.md`, "Proof review of theory.md §11").

"Checks: group …" refers to the independent values in `docs/designs/applications_design_checks.csv`, computed by `docs/designs/applications_design_checks.py` without the library.

### 11.1 R1: k-record values form a Poisson process on the coordinate scale (classical)

k-record values were defined, and their marginal laws derived, by Dziubdziela and Kopociński (1976, *Applicationes Mathematicae* 15, 187–190). For continuous F, the upper k-record values have the joint law of the ordinary upper records of the law with survival function F̄^k (Arnold, Balakrishnan and Nagaraja, *Records*, Wiley 1998, chapter on k-records). Hence kΛ(X_{1,k}) < kΛ(X_{2,k}) < … are the points of a unit-rate Poisson process on (0, ∞). Consequences:
- the spacings, measured from 0, are i.i.d. Exp(1);
- under a pass-t stopping rule, the number of k-record values at or below t is Poisson with mean s(t);
- given the current k-record value x, the next one exceeds t > x with probability (F̄(t)/F̄(x))^k.

For lower records, −k ln F replaces kΛ. Record *times* are not those of the F̄^k process (R2).

**Code and tests.** `apps.sequences.simulate_sequences`, `apps.sequences.coordinate_spacings`, `apps.checks.spacing_test`; `tests/apps/test_sequences.py::test_simulated_spacings_and_counts`, `tests/apps/test_checks.py::test_spacing_test_size`.

### 11.2 R2: record times (classical)

Under i.i.d. continuous sampling, observation i > k sets a new upper k-record value with probability k/i, independently over i (its relative rank among the first i observations is uniform and independent of the earlier ranks; Rényi 1962, *Annales scientifiques de l'Université de Clermont* 8, 7–13, for k = 1, and Arnold, Balakrishnan and Nagaraja 1998 for k-records); the first k-record value is set at observation k. The number of k-record values among N observations is therefore Poisson-binomial, with mean 1 + Σ_{i=k+1}^{N} k/i and variance Σ_{i=k+1}^{N} (k/i)(1 − k/i). The same holds for lower records and for the reversed series. The law is distribution-free; ties invalidate it, and the toolkit then uses permutation nulls with an explicit tie rule.

| N | k = 1 | k = 2 | k = 3 | k = 5 |
|---|---|---|---|---|
| 51 | 4.519 | 7.038 | 9.056 | 12.18 |
| 63 | 4.728 | 7.457 | 9.685 | 13.22 |
| 100 | 5.187 | 8.375 | 11.06 | 15.52 |
| 125 | 5.410 | 8.819 | 11.73 | 16.63 |
| 2167 | 8.259 | 14.52 | 20.28 | 30.88 |

A series of 100 annual maxima has about five ordinary records, so tests built on the records of one series have little power (case study 2, Figure 2.2).

**Code and tests.** `apps.sequences.expected_record_count`, `record_count_variance`, `record_count_pmf`; `apps.checks.record_count_test`, `record_count_orders`; `tests/apps/test_sequences.py::test_record_count_pmf_moments`, `::test_record_counts_against_design_checks`, `tests/apps/test_checks.py::test_record_count_exact_null_by_enumeration`.

### 11.3 R3: records-only exact (conservative) interval (derived here, from R1)

Let R independent sequences from the same F each run under a *declared* pass-t stopping rule. By R1 the total count N_t of k-record values at or below t is Poisson(R·s(t)). The Garwood interval [L, U] for R·s (Garwood 1936, *Biometrika* 28, 437–442) gives [L/R, U/R] for s with coverage at least nominal (it is conservative because the count is discrete), and the interval for the measure maps the end points.

The hypothesis is a property of the experiment, not of the data. A sequence observed for a fixed length that happened to pass t does not satisfy it: with k = 1, F̄(t) = 1/2 and length 2, the mean count among sequences that passed is exactly 1/3, against s = ln 2. The code therefore accepts only sequences whose stopping rule was declared, and refuses censored ones.

**Code and tests.** `apps.coords.coord_from_sequences`; `tests/apps/test_coords.py::test_pass_t_garwood_coverage`, `tests/apps/test_sequences.py::test_guard_counterexample_of_R3`, `::test_count_before_passing_refuses_censored_sequences`.

### 11.4 R4: orientation (repository, with R5 and R6)

| Data | Coordinate | Measure | Source |
|---|---|---|---|
| upper k-records, threshold t | s = −k ln F̄(t) | D_{n,m}(s), decreasing in s | Proposition A |
| lower k-records, threshold t | u = −k ln F(t) | D̄_{n,m}(u), increasing in u | Proposition A′, R5 |
| largest claims of a Poisson(ν) period, retention t | μ = νF̄(t) | D̄_{r+1,r′+1}(μ) | R6 |

Every map is monotone, so intervals are mapped through their end points.

**Tests.** `tests/apps/test_transforms.py::test_upper_orientation_against_direct_integration`, `::test_lower_orientation_against_direct_integration`, `::test_poisson_orientation_against_direct_integration`, `::test_endpoint_maps_contain_grid_extremes`.

### 11.5 R5, Proposition B′ (derived here): D̄ is increasing

For n, m > 0 with n ≠ m, D̄_{n,m}(u) is strictly increasing on (0, ∞), from ln(n/m) + m/n − 1 at 0+ to H_tot as u → ∞.

*Proof.* Let X = ln U with U ~ Gamma(n, 1); X is the log of the index-n variable.
1. **Reversed hazard.** X has density f(x) = exp(nx − eˣ)/Γ(n). Let F_X be its distribution function and q = f/F_X its reversed hazard. (ln f)′(x) = n − eˣ is strictly decreasing, and f(y) → 0 as y → −∞. Hence f(x) = ∫_{−∞}^x (ln f)′(y) f(y) dy > (ln f)′(x) F_X(x), that is, f(x)² > f′(x) F_X(x). So q′ = (f′F_X − f²)/F_X² < 0, and q is strictly decreasing. (Log-concavity alone gives only a non-increasing q; Bagnoli and Bergstrom 2005, *Economic Theory* 26, 445–469.)
2. **Centred form.** For b = ln u, let X_b be X conditioned on X ≤ b. The density ratio of Gamma(m, 1) to Gamma(n, 1), both truncated to (0, u), is proportional to e^{−dX} with d = n − m. Hence D̄(u) = d E[X_b] + ln E[e^{−dX_b}] = ln E exp(−d(X_b − E X_b)). The expectations are finite: X_b ≤ b, and the density of X is O(e^{nx}) as x → −∞, so E|X_b| < ∞; and E[U^{−d}; U < u] = (1/Γ(n)) ∫₀^u v^{m−1}e^{−v} dv = γ(m, u)/Γ(n) < ∞ for m > 0.
3. **Dispersive order.** The quantile function of X_b is Q_b(p) = F_X⁻¹(p F_X(b)). Differentiating F_X(Q_b(p)) = p F_X(b) gives dQ_b/dp = 1/(p·q(Q_b(p))).
   - For b < b′ we have Q_b(p) < Q_{b′}(p) for every p in (0, 1).
   - Since q is strictly decreasing, dQ_b/dp < dQ_{b′}/dp.
   - So X_{b′} has the law of φ(X_b), with φ = Q_{b′} ∘ Q_b⁻¹ and φ′ > 1. In particular φ(x) − x is strictly increasing.
4. **Chebyshev step.** This repeats `docs/theory.md` §4, step 4, with the roles of the two truncation points exchanged.
   - Let Y ~ X_b, A = Y − E Y and B = φ(Y) − Y − E[φ(Y) − Y]. Then A + B has the law of X_{b′} − E X_{b′}.
   - For g(x) = e^{−dx}, which is strictly convex since d ≠ 0, the tangent inequality g(A + B) ≥ g(A) + g′(A)B holds, with equality only where B = 0.
   - B is bounded. By step 3, φ(x) − x is monotone on (−∞, b), with finite limits: (1/n) ln(F_X(b′)/F_X(b)) as x → −∞, because F_X(x) ~ e^{nx}/(nΓ(n)) there, and b′ − b as x → b. Since |g′| = |d| g, E|g′(A)B| ≤ |d| sup|B| E g(A), and E g(A) = e^{d E X_b} E[e^{−dX_b}] is finite by step 2. So every expectation below exists; in particular E|φ(Y)| = E|X_{b′}| < ∞ by the remark in step 2, so B can be centred.
   - Taking expectations, with E B = 0, gives E g(A + B) ≥ E g(A) + Cov(g′(A), B).
   - g′ is increasing (g″ = d²e^{−dx} > 0) and A is increasing in Y, so g′(A) is non-decreasing in Y. B is strictly increasing in Y. Chebyshev's covariance inequality therefore gives Cov(g′(A), B) ≥ 0.
   - B is non-degenerate, so the tangent inequality is strict with positive probability, and E g(A + B) > E g(A).
   - That is, D̄(u′) > D̄(u) for u′ > u, for either sign of d.
5. **Limits.** D̄(u) = ln[γ(m, u)/γ(n, u)] + d E[ln U | U < u].
   - As u → ∞, γ(a, u) → Γ(a) and, by dominated convergence, E[ln U | U < u] → ψ(n). So D̄ → ln Γ(m) − ln Γ(n) + dψ(n) = H_tot.
   - As u → 0, γ(a, u) = (u^a/a)(1 + O(u)), so ln[γ(m, u)/γ(n, u)] = −d ln u + ln(n/m) + O(u). Write E[ln U | U < u] = ln u + E[ln W], with W = U/u given U < u. W has density proportional to w^{n−1}e^{−uw} on (0, 1); for u ≤ 1 it is bounded by n e w^{n−1}, so by dominated convergence E[ln W] → ∫₀¹ n w^{n−1} ln w dw = −1/n.
   - Hence D̄(u) → ln(n/m) − d/n = ln(n/m) + m/n − 1, which is KL(Beta(n, 1) ‖ Beta(m, 1)) (`docs/theory.md` §2(d)). ∎

Check: on a 60-point grid of u in [10⁻⁴, 10³] for eight pairs, no decrease larger than 10⁻¹² occurred. The largest downward step, 1.377 × 10⁻¹⁴ (pair (2, 6)), is quadrature rounding where D̄ has reached H_tot. The end values match the limits. For (n, m) = (3, 1): D̄(10⁻⁴) = 0.431958 against the limit 0.431946, and D̄(10³) = 1.152421490 against H_tot = 1.152421490 (checks: group `dbar_monotone`).

With R5, every map in the orientation table is monotone, so intervals are mapped through their end points. A regression test compares the end-point images with a 65-point grid (`tests/apps/test_transforms.py::test_endpoint_maps_contain_grid_extremes`).

**Code and tests.** `D_past`; `tests/apps/test_transforms.py::test_R5_monotonicity_grid`.

### 11.6 R6, Proposition E: order statistics of a Poisson number of claims (derived here; classical representation)

Let a period have N ~ Poisson(ν) claims, with i.i.d. continuous sizes X₁, X₂, … from F, independent of N. Let X₍ⱼ₎ be the jth largest claim; it is undefined when N < j, which happens with probability P(Poisson(ν) < j). Let T(x) = νF̄(x), which is non-increasing and continuous, and let G₁ < G₂ < … be the cumulative sums of i.i.d. Exp(1) variables. The statements are for t with F̄(t) > 0, so that μ(t) = T(t) > 0.

1. **Poisson-process representation.** Since F is continuous, F̄(X_i) is uniform on (0, 1). The points T(X_i), i ≤ N, are therefore N i.i.d. uniform points on (0, ν) with N ~ Poisson(ν): a unit-rate Poisson process on (0, ν) (mapping and marking theorems), whose points in increasing order are G₁ < G₂ < … while G_j < ν. Because T is non-increasing, the jth largest claim is mapped to the jth smallest point, up to the null event of ties: V_j := T(X₍ⱼ₎) = G_j on {N ≥ j} = {G_j < ν}.
2. **The conditioning event.** If X₍ⱼ₎ ≤ t then V_j ≥ μ(t), and if X₍ⱼ₎ > t then V_j ≤ μ(t), because T is non-increasing. Hence {V_j < μ(t)} ⊆ {X₍ⱼ₎ > t} ⊆ {V_j ≤ μ(t)}, and P(V_j = μ(t)) = 0 since G_j is continuous. So, up to a null event, {X₍ⱼ₎ > t} = {G_j < μ(t)}, with P(X₍ⱼ₎ > t) = P(G_j < μ(t)) = P(Poisson(μ(t)) ≥ j) > 0, and on this event V_j has the law of G_j given G_j < μ(t), that is Gamma(j, 1) truncated to (0, μ(t)).
3. **Invariance of the divergence.** By the change of variable v = νF̄(x) in the Gamma(j, 1) density, the law of X₍ⱼ₎ on {N ≥ j} has density ν^j F̄(x)^{j−1} e^{−νF̄(x)}/(j − 1)! with respect to dF, so it and its conditional law given X₍ⱼ₎ > t are absolutely continuous with respect to F. The maximal intervals on which F̄ is constant are countable and F-null; off their union T is injective, and that union is null under both conditional laws. KL divergence is invariant under a common map that is injective and bimeasurable on a set of full measure under both laws. Hence the KL divergence between the laws of X₍ᵢ₎ and X₍ⱼ₎, each given that it exceeds t, equals that between Gamma(i, 1) and Gamma(j, 1) truncated to (0, μ(t)), which is D̄_{i,j}(μ(t)).
4. **Simulation.** By step 1, X₍ⱼ₎ = F̄⁻¹(G_j/ν) while G_j < ν, with F̄⁻¹ the generalised inverse, so the top r + 1 claims of a period are simulated in O(r) operations.

The ECOMOR retention of a treaty of order r is X₍ᵣ₊₁₎ (the treaty pays the excess of the r largest claims over the (r + 1)th; Thépaut 1950, *Bulletin Trimestriel de l'Institut des Actuaires Français* 49, 273–343). The KL divergence between the residual laws of the retentions of treaties r and r′ above t is therefore D̄_{r+1,r′+1}(μ(t)).

Status: step 1 is the classical Poisson-process representation of the largest claims (Poisson–gamma duality and the mapping theorem); steps 2 and 3, as a statement about treaty retentions, are derived here.

Checks (checks: group `simulation`):
- **Without truncation** (ν = 30, Exp(1) claims, 20 000 periods): νF̄(X₍₂₎) had mean 2.008 (z = 0.81) and variance 1.978 (z = −0.69), against 2. νF̄(X₍₃₎) had mean 3.003 (z = 0.24) and variance 2.971 (z = −0.69), against 3.
- **On the conditioning event**, which case study 3 uses (ν = 3, t = ln 3, so μ = 1; 20 000 periods with X₍₂₎ > t):
  - νF̄(X₍₂₎) had mean 0.6046, against 0.6078 for Gamma(2, 1) truncated to (0, 1) (z = −1.82);
  - the Kolmogorov–Smirnov distance to that law was 0.008445, below the 5 % critical value 0.009603.

Values of D̄_{r+1,r′+1}(μ) (checks: group `retention_kl`):

| Treaties (r, r′) | μ = 0.5 | μ = 1 | μ = 2 | μ = 5 | μ = 10 | μ = 50 |
|---|---|---|---|---|---|---|
| (1, 2) | 0.1090 | 0.1245 | 0.1571 | 0.2367 | 0.2691 | 0.2704 |
| (2, 3) | 0.05227 | 0.05960 | 0.07623 | 0.1309 | 0.1723 | 0.1758 |
| (5, 6) | 0.01387 | 0.01538 | 0.01894 | 0.03462 | 0.06890 | 0.08564 |

Row (r, r′) tends to H_tot(r + 1, r′ + 1) as μ grows; at μ = 50 the three rows agree with H_tot(2, 3) = 0.2704, H_tot(3, 4) = 0.1758 and H_tot(6, 7) = 0.08564 to the digits shown (checks: group `dbar_monotone`).

**Code and tests.** `apps.insurance.ecomor_premium` (simulation by step 4), `apps.transforms.retention_kl`, `retention_from_coord`; `tests/apps/test_insurance.py::test_proposition_E_by_simulation`, `::test_proposition_E_by_direct_integration`, `tests/apps/test_transforms.py::test_retention_from_coord_uses_ranks_r_plus_one`, `::test_retention_and_return_period_against_design_checks`.

### 11.7 R7: ECOMOR oracle (classical; proof given)

For Exp(a) claim sizes, given N ≥ r + 1 and the (r + 1)th largest claim x, the r larger claims are i.i.d. from F truncated to (x, ∞), that is x + Exp(a) by memorylessness. Their excesses over x are therefore r i.i.d. Exp(a) variables, and the ECOMOR payout, the sum of those excesses (the treaty of Thépaut 1950), is Gamma(r) with rate a. **Test.** `tests/apps/test_insurance.py::test_ecomor_oracle_R7`.

### 11.8 R8: necessary number of replicates (classical inequality, applied here)

For a test on a number R of i.i.d. units fixed in advance, with laws P_n (index n) and P_m (index m), type I error α and type II error β with α + β < 1, the data-processing inequality gives

  R ≥ max{ b(α‖1 − β)/K(P_n‖P_m), b(β‖1 − α)/K(P_m‖P_n) }

(Cover and Thomas, *Elements of Information Theory*, 2nd edition, 2006), with b the binary KL divergence. The unit depends on what is observed: (a) one residual value above t, K = D_{n,m}(s); (b) one sequence with the exceedance indicator and, if it exceeded, the value, K = b(p_n‖p_m) + p_n D_{n,m}(s) by the chain rule (§2(f)); (c) one sequence with its record value in full, K = H_tot. Here p_a = Γ(a, s)/Γ(a) is the probability that the record of index a exceeds t. K in (a) and (b) is evaluated at the true s; (c) does not depend on s or F; the bounds hold for any test whose error rates hold at that F. **Code and test.** `apps.design.replicates_lower_bound`; `tests/apps/test_design.py::test_replicate_bounds_against_design_checks`.

### 11.9 R9: efficiency of records-only and stopping-count designs (derived here, asymptotic)

With p the probability that defines the coordinate, a full sample of N observations gives Var(ŝ) ≈ k²(1 − p)/(Np). R sequences under the pass-t rule cost on average Rk/p observations and give Var(ŝ) = s/R. At equal expected numbers of observations the variance ratio of records-only to full sample is ln(1/p)/(1 − p): 1.386 at p = 0.5, 2.558 at 0.1, 4.652 at 0.01 and 6.915 at 0.001. The numbers of observations each sequence needed, which a records-only analysis discards, restore full efficiency: for k = 1 the count is geometric with mean 1/p, and p̂ = R/ΣL_j has Var(ln p̂) ≈ (1 − p)/R. For general k the count is negative binomial with mean k/p, and p̂ = Rk/ΣL_j gives Var(ŝ) ≈ k(1 − p)/R, again equal to the full-sample variance at N = Rk/p. Valid for Np and R·s large; case study 4 checks it by simulation. **Code and test.** `apps.design.efficiency_table`; `tests/apps/test_design.py::test_index_offset_and_efficiency_against_design_checks`.

### 11.10 R10: indistinguishability radius (repository: Proposition B)

For one direction (n, m), the radius is r_ε(n, m) = inf{s ≥ 0 : D_{n,m}(s′) ≤ ε for all s′ ≥ s}, on the coordinate scale (map it to t through s = −k ln F̄(t) for the parent in use). Because D_{n,m} decreases strictly from H_tot to 0 (Proposition B), r_ε = 0 if H_tot(n, m) ≤ ε, since the residual laws are then within ε at every threshold, and otherwise r_ε is the s_ε that solves D_{n,m}(s) = ε. The two-sided radius is the larger of the two one-sided radii. The asymptote |n − m|/√(2ε) is not accurate at moderate ε: for (2, 1) and ε = 0.01 the one-sided radius is 5.802, against 7.071, and it is also the two-sided radius of {1, 2}, since D_{1,2}(5.802) = 0.0094 < 0.01. Adjacent large indices behave differently: H_tot(51, 50) = 0.009967 ≤ 0.01 and H_tot(50, 51) = 0.010033, so at ε = 0.01 their residual laws are within ε at every threshold in one direction and nearly so in the other. The radius is therefore never printed without H_tot and both conditioning probabilities, P(U_n > r_ε) = Γ(n, r_ε)/Γ(n) and P(U_m > r_ε) = Γ(m, r_ε)/Γ(m). **Code and tests.** `apps.design.indistinguishability_radius`; `tests/apps/test_design.py::test_radius_one_and_two_sided`, `::test_radius_against_design_checks`.
