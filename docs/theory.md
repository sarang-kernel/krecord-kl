# Theory: the residual Kullback–Leibler measure of k-record values, corrected and completed

This document states and proves every result the library implements. It covers the results of Goel and Kumar that are correct, the corrected forms of those that are not, and the new results found during the review (Propositions A, A′ and B, Corollaries C and D). Wherever a result is checked numerically, the check identifier (C1–C24) refers to `docs/verification.md`, and the code location is given.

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
- For n = m + 1 it equals ψ(m + 1) − ln m, which is K(f_{m+1,k} ‖ f_{m,k}) for two consecutive upper k-records. The same expression is attributed to Ahmadi and Mohtashami Borzadaran (2013); that attribution is not confirmed against the paper's text (decision D5).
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
