# Corrections: every item of the paper, its status, and replacement text

This document goes through the paper in order. Each item gets a status:

| Status | Meaning |
|---|---|
| **correct** | the item holds as printed |
| **correct, with a defect in its proof or statement** | the result holds, but its proof or wording is faulty |
| **false** | the item does not hold |
| **minor** | language, typesetting or references |

For each item the document gives the reason, the check that settles it, the library function that evaluates the printed form (where there is one), and LaTeX replacement text. Line numbers refer to `reference/paper_source.tex`; the line-numbered copy is `reference/paper_source_numbered.txt`. Proofs of every replacement are in `docs/theory.md`. Checks C1–C24 are catalogued in `docs/verification.md`.

## 0. Printed numbers and source labels

The LaTeX labels do not match the printed numbers. This repository uses the printed numbers throughout.

| Source label | Printed as | Line |
|---|---|---|
| `eq:1.1`–`eq:1.5` | (1.1)–(1.5) | 71–99 |
| `eq:2.1`, `eq:2.2`, `eq:2.3` | (2.1), (2.2), (2.3) | 120, 131, 146 |
| `eq:2.13` | (2.4) | 157 |
| `eq:4.1` | Theorem 2.1 | 168 |
| `eq:4.2` | Lemma 2.1 | 173 |
| (no label) | Theorem 2.2 (characterisation) | 176 |
| `eq:2.14` | (2.5) | 214 |
| `eq:2.4` | (3.1) | 242 |
| `eq:2.5` | Lemma 4.1 | 313 |
| `eq:2.6` | (4.2), Remark 4.1 | 345 |
| `eq:2.7` | Lemma 4.2 | 353 |
| `eq:3.8` | (4.3) | 355 |
| `eq:3.10` | (4.4) | 387 |
| `eq:3.9` | (4.5) | 392 |
| `eq:2.8` | (4.6), Remark 4.2 | 412 |
| `eq:2.9` | (5.1) | 438 |
| `eq:2.11` | (5.2) | 447 |
| `eq:4.3` | (5.3) | 466 |
| `eq:2.10` | (5.4) | 475 |
| `eq:2.12` | (5.5) | 483 |
| `eq:4.4` | (5.6) | 502 |

## Summary

| Item | Status | Check | Library |
|---|---|---|---|
| (1.4), (1.5) and the k-record definition | correct | C1 | `KRecord`, `_direct.simulate_*_records` |
| Theorem 2.1 | correct (standard), attribution wrong | — | — |
| Lemma 2.1 | **false** as stated | counterexample y² | — |
| Theorem 2.2 (characterisation) | statement true; **proof invalid** | C5, C6 | `paper.theorem_2_2_proof_checks`, `recover_survival` |
| first-derivative identity (lines 201–202) | correct | C5 | `D_prime` |
| c(t) (line 211) | **false** (factor Γ(n)/(Γ(m)k^{n−m})) | C5 | `paper.c_printed`, `paper.c_claim` |
| (2.5) | **bracket missing**; correct when restored | C5 | `paper.theorem_2_2_proof_checks` |
| f(t, y) (line 231) | **false** | C5 | `paper.f_ty_printed` |
| Property 1 | correct; equality condition needs restating | — | — |
| Property 2, (3.1) | correct; one line of the proof is wrong | C7 | `residual_kl` |
| Property 3 | **false** with reverse hazard rates; true with hazard rates | C8, C18, C21 | `paper.property3_claim` |
| Lemma 4.1 | correct | C2 | `paper.lemma_4_1`, `D` |
| Remark 4.1, (4.2) | holds only under one reading of E(ln ν\*) | C3 | `paper.eq_4_2` |
| Lemma 4.2, (4.3) | correct (argument of F̄_{n+1,k} missing) | C4, C17 | `paper.lemma_4_2`, `D_kvl` |
| Example 4.1, (4.4) | **inconsistent with (4.2)** | C3 | `paper.eq_4_4` |
| Example 4.1, (4.5) | correct | C4 | `paper.eq_4_5` |
| Example 4.2 | same defect as (4.4) | — | `paper.eq_4_4` with `Uniform` |
| Remark 4.2, (4.6) | correct | C11 | `paper.eq_4_6` |
| Bound 1, (5.1)/(5.3) | f-condition superfluous; vacuous for n > m; **reversal false** | C9 | `paper.bound1_claim`, `residual_hazard_bound` |
| Bound 2, (5.4) | needs n > m only; **reversal false** | C10 | `paper.bound2_claim`, `past_reverse_hazard_bound` |
| Bound 3, (5.5)/(5.6) | **false** (holds iff s ≥ e^{ψ(n)}) | C12, C16 | `paper.bound3_claim` |
| Example 5.1 | **both displays false** | C12, C14 | `paper.example_5_1` |
| Example 5.2 | first display vacuous; **second false** for t < 0.88467002 | C12, C14 | `paper.example_5_2` |

---

## 1. Introduction, motivation and references

1. **Prior distribution-free results are not cited.**
   - Shakil, Singh and Kibria (2008, J. Statist. Res. 42(2)) show that the KL divergence between record-value distributions is distribution-free.
   - Ahmadi and Mohtashami Borzadaran (2013, "Kullback–Leibler information in view of an extended version of k-records", Commun. Stat. Appl. Methods 20(1), 1–13) do the same for k-records. For two consecutive upper k-records the KL is K(f_{m+1,k} ‖ f_{m,k}) = ψ(m + 1) − ln m (H_tot with n = m + 1, `docs/theory.md`). That the 2013 paper states this expression rests on a search excerpt seen during the review that was not kept; a later search confirmed the paper's title, journal, pages and abstract, not the formula. Check it against the paper before citing it for the formula (D5).

   The paper's own measure reduces to these at t = 0 (theory §2(b)).
2. **Credit for the measures.** The residual measure is due to Ebrahimi and Kirmani (1996), and the past-lifetime measure H̄ to Di Crescenzo and Longobardi (2004, Statist. Probab. Lett. 67, 173–182).
3. **(4.6) is the chain rule for KL** applied to the partition {X ≤ t}, {X > t}. Say so, or cite a source that states it.
4. **Motivation (lines 56, 68–70).** The claims about ecology, genetics and "registered distributions" are not used later, and the sentence at line 68 cannot be parsed. Either support them or remove them.
5. **References.**
   - "Mosayeb, M. and Borzadaran G.R., M. (2013)" should be Ahmadi, M. and Mohtashami Borzadaran, G. R. (2013).
   - Goel, Taneja and Kumar, "(2017), accepted", is published: J. Inf. Optim. Sci. 39(5) (2018), 1149–1161.
   - Shannon (1948) is pp. 379–423, not 379–432 (line 558).
   - Goel (2019) is never cited.
   - The two Ebrahimi and Kirmani (1996) papers need the labels 1996a and 1996b.
   - The remaining bibliographic items are listed in §10.

**Replacement text for the novelty statement:**

```latex
The Kullback--Leibler divergence between the distributions of two record values is
distribution-free \cite{ShakilSinghKibria2008}, and the same holds for $k$-record values,
for which $K(f_{m+1,k}\,\|\,f_{m,k})=\psi(m+1)-\ln m$ \cite{AhmadiBorzadaran2013}.
We study the residual measure of \cite{EbrahimiKirmani1996a} for $k$-record values and
show that it depends on the parent distribution only through $\bar F(t)$:
$H(f_{n,k}/f_{m,k};t)=D_{n,m}(-k\ln\bar F(t))$, where $D_{n,m}$ is the divergence between
two left-truncated gamma laws (Proposition~A). From this we obtain monotonicity in $t$
(Proposition~B), a characterisation by inversion (Corollary~C), closed forms for the
past-lifetime measure of \cite{DiCrescenzoLongobardi2004}, and corrected bounds.
```

Note on `\cite{AhmadiBorzadaran2013}` here: the expression is right (it is H_tot with n = m + 1), but its attribution to the 2013 paper is unconfirmed (see §1 and D5). If it cannot be confirmed in the paper, cite the 2013 paper only for distribution-freeness and drop the citation after the formula.

## 2. Theorem 2.1, Lemma 2.1 and Theorem 2.2 (lines 155–234)

**Theorem 2.1 and Lemma 2.1 (lines 166–175).**
- These are standard results of Picard–Lindelöf type, and lines 166–167 attribute them to "Gupta and Kirmani (2008)". Cite an ODE text instead.
- **Lemma 2.1 is false as stated.** On the convex set ℝ², the function f(x, y) = y² has a continuous ∂f/∂y but is not Lipschitz. The lemma needs ∂f/∂y bounded on D, or a conclusion that is only local, which suffices for uniqueness.
- The Lipschitz constant is called k, which clashes with the record parameter; rename it L.
- The Lipschitz inequality at line 170 has an unclosed parenthesis.

**Theorem 2.2 (line 176).**
- **Missing hypotheses.** The statement needs n ≠ m (for n = m, H ≡ 0), n, m and k fixed and known, F continuous, and t in the interior of the support. The ODE route also assumes differentiability that is never stated.
- At line 223 the superscript (i) is attached only to f_{n,k}, although f_{m,k} also depends on F_i.

**The proof is circular (lines 179–234).**
- c(t) = λ_{n,k}(t)/λ_{m,k}(t) is a function of the unknown F, through s(t). The proof treats it as known and common to the candidates F₁ and F₂.
- Illustration (C5): at t = 0.7 with n = 3, m = 1, k = 2, c = 0.41564562 for an exponential(1.5) parent and 0.19518738 for a Weibull(2) parent.
- To show c₁ = c₂ one needs that H determines s, that is, that D_{n,m} is injective. That is the statement to be proved, and once it is known no ODE is needed.

**c(t) (line 211) is wrong.**
- The correct expression is c(t) = s^{n−m}Γ(m, s)/Γ(n, s). The printed one equals this times Γ(n)/(Γ(m)k^{n−m}).
- C5 gives a printed/true ratio of exactly 0.5 for n = 3, m = 1, k = 2. `tests/test_paper.py::test_c_printed_ratio` checks the factor for three (n, m, k).
- The paper's own (5.3) uses the correct ratio.

**(2.5) (lines 214–220) has a missing bracket.**
- The factor multiplying λ′_{m,k} must be [c − 1 − c ln c + cH]. As printed, only c(−ln c + H) multiplies λ′_{m,k}.
- With the bracket restored and the correct c, (2.5) matches the numerical second derivative (C5). At t = 0.7 (Weibull(2) parent, (n, m, k) = (3, 1, 2), as in C5), both sides equal 1.815336706, while the printed form gives 4.229774557 (`paper.theorem_2_2_proof_checks`; both values in `results/dev_measurements.csv`).

**The printed f(t, y) (line 231) is wrong.**
- The numerator must be κ″ − y(−c′ ln c + c′κ + cκ′); the printed form has c′ in place of cκ′.
- With the correct c, for a Weibull(2) parent and n = 3, m = 1, k = 2, the true λ′_{m,k} is 4.0. The printed f(t, λ_{m,k}) gives 4.048357061, 10.34155612 and 87.92670488 at t = 0.2, 0.7 and 1.4. The corrected numerator gives 4.0 (C5).

**The argument does not reach F.**
- No common initial value λ^{(1)}_{m,k}(t₀) = λ^{(2)}_{m,k}(t₀) is established.
- Line 233 concludes equality of the derivatives λ′, not of λ.
- The last step, "hazard rate characterises the distribution", applies to X_{m,k}. To reach F one must add that F̄_{m,k}(t) = Γ(m, kΛ(t))/Γ(m) is strictly monotone in Λ(t).

**The denominator.** The denominator c − 1 − c ln c + cH of f(t, y) equals H′/λ_{m,k}, which on the gamma scale is D′(s)/h_m(s).
- By Proposition B it is ≤ 0, and by the strict-derivative remark it is < 0.
- The paper does not address it. Corollary C does not need it.

**Replacement for lines 155–175 and 179–234.** Replace the ODE preliminaries and the proof with Propositions A and B and Corollary C:

```latex
\begin{proposition}[Gamma-scale reduction]\label{prop:A}
Let $F$ be continuous and $s=-k\ln\bar F(t)$. For every $t$ with $\bar F(t)>0$,
\[
H(f_{n,k}/f_{m,k};t)=D_{n,m}(s),\qquad
D_{n,m}(s)=\ln\frac{\Gamma(m,s)}{\Gamma(n,s)}+(n-m)\,\frac{1}{\Gamma(n,s)}\int_s^\infty u^{n-1}e^{-u}\ln u\,du ,
\]
where $\Gamma(a,s)=\int_s^\infty u^{a-1}e^{-u}\,du$. $D_{n,m}(s)$ is the Kullback--Leibler
divergence between $\mathrm{Gamma}(n,1)$ and $\mathrm{Gamma}(m,1)$, both truncated to $(s,\infty)$.
\end{proposition}
\begin{proof}
The map $x\mapsto u=-k\ln\bar F(x)$ carries $X_{n,k}$ to $U_n\sim\mathrm{Gamma}(n,1)$ and
$X_{m,k}$ to $U_m\sim\mathrm{Gamma}(m,1)$, and $\{X>t\}$ to $\{U>s\}$. The divergence is
invariant under a common bijection of the sample space, and the divergence between the
truncated gamma laws is the displayed expression.
\end{proof}

\begin{proposition}[Monotonicity]\label{prop:B}
For $n\neq m$, $D_{n,m}$ is strictly decreasing on $[0,\infty)$, from
$D_{n,m}(0)=\ln\Gamma(m)-\ln\Gamma(n)+(n-m)\psi(n)$ to $0$, and
$D_{n,m}(s)=\frac{(n-m)^2}{2s^2}+\frac{(n-m)^2(n-3)-(n-m)^3/3}{s^3}+O(s^{-4})$.
\end{proposition}
\begin{proof}
With $X_s$ the law of $\ln U$ given $U>s$, $U\sim\mathrm{Gamma}(n,1)$, and $d=n-m$,
$D_{n,m}(s)=\ln E\exp\{-d(X_s-EX_s)\}$. The density of $\ln U$ is proportional to
$\exp(nx-e^x)$, which is strictly log-concave, so its hazard rate is strictly increasing.
Hence for $s<s'$, $X_{s'}$ is smaller than $X_s$ in the dispersive order:
$X_s\stackrel{d}{=}\varphi(X_{s'})$ with $\varphi(x)-x$ strictly increasing. Writing
$A=Y-EY$ and $B=\varphi(Y)-Y-E[\varphi(Y)-Y]$ for $Y\sim X_{s'}$, convexity of
$g(x)=e^{-dx}$ gives $Eg(A+B)\ge Eg(A)+\operatorname{Cov}(g'(A),B)>Eg(A)$, because
$g'(A)$ and $B$ are non-decreasing functions of $Y$ and $B$ is non-degenerate.
Hence $D_{n,m}(s)>D_{n,m}(s')$.
\end{proof}

\begin{corollary}[Characterisation]\label{cor:C}
Let $F$ be continuous, let $n\neq m$ and $k$ be known, and suppose $H(f_{n,k}/f_{m,k};t)$ is
known for $t$ in the interior of the support. Then
$\bar F(t)=\exp\{-D_{n,m}^{-1}(H(f_{n,k}/f_{m,k};t))/k\}$, so $H$ determines $F$.
\end{corollary}
```

## 3. Property 1 (line 240)

- **Status:** correct; the equality condition needs restating.
- **Equality.** For a residual KL, equality holds if and only if the two residual densities coincide on (t, ∞). For k-records, the ratio f_{n,k}/f_{m,k} ∝ Λ^{n−m} is not constant there when n ≠ m.
- **Forward reference.** The justification refers to H(f_{n,k}/f_{m,k}), which is written out only in Remark 4.2 (line 418).

```latex
\item For each $t$ with $\bar F(t)>0$, $H(f_{n,k}/f_{m,k};t)\ge 0$, with equality if and only
if $n=m$. Indeed $H$ is a Kullback--Leibler divergence, and $f_{n,k}/f_{m,k}\propto
(-\ln\bar F)^{\,n-m}$ is not constant on $(t,\infty)$ when $n\neq m$.
```

## 4. Property 2, (3.1) (lines 241–270)

**Status:** correct, with a defect in its proof (C7).
- **The proof.** Line 263 has g(y) = f(x)φ′(x). The correct density is g(y) = f(φ⁻¹(y))/φ′(φ⁻¹(y)). The conclusion survives, because the proof uses only g(y)dy = f(x)dx.
- **Simpler proof.** By Proposition A the property is immediate, since Ḡ(y) = F̄(φ⁻¹(y)). A strictly increasing φ suffices; differentiability is not needed.
- **Typesetting.** φ⁻¹t should be φ⁻¹(t) (line 266), and "where letters have the usual meaning" (line 245) should name g_{n,k} and Ḡ_{n,k}.

```latex
\begin{proof}
Since $\bar G(y)=\bar F(\varphi^{-1}(y))$, we have $-k\ln\bar G(t)=-k\ln\bar F(\varphi^{-1}(t))$,
and the result follows from Proposition~\ref{prop:A}.
\end{proof}
```

## 5. Property 3 (lines 271–308)

**Status:** false as printed (reverse hazard rates); true with hazard rates.
- **(2, 1, 1).** Take n₁ = 2 and n₂ = n₃ = 1. (a) holds, and (b) holds because reverse hazard rates of k-records increase with n. C18 shows this for a Weibull(2) parent with k = 2: r_{1,k} < r_{2,k} < r_{3,k}, for example 3.08299, 6.72399 and 10.5391 at t = 0.5. But the conclusion H(f_{2,k}/f_{1,k}; t) ≤ 0 contradicts Property 1.
- **(3, 2, 1).** D_{3,1}(1) = 0.4676399774 > D_{2,1}(1) = 0.1050265006 (C21).
- **Where the proof fails.** Line 307 claims that "(b) implies X^{(t)}_{n₂,k} is stochastically larger". That holds for hazard rates, not reverse hazard rates.
- **With hazard rates.** The proof is valid, and inside the k-record family the hypotheses reduce to n₃ ≤ n₁ ≤ n₂ (C8; theory §7).
- **Symbols.** The property calls the reverse hazard rates λ_{f_{n,k}}, a symbol used elsewhere for hazard rates (§9).

```latex
\item Let $X_{n_1,k}$, $X_{n_2,k}$, $X_{n_3,k}$ be upper $k$-record values with hazard rates
$\lambda_{n_i,k}$. If (a) $f_{n_1,k}/f_{n_3,k}$ is increasing and (b)
$\lambda_{n_2,k}(x)\le\lambda_{n_1,k}(x)$ for all $x$, then
$H(f_{n_1,k}/f_{n_3,k};t)\le H(f_{n_2,k}/f_{n_3,k};t)$. Within the $k$-record family (a)
holds if and only if $n_1\ge n_3$, and (b) if and only if $n_2\ge n_1$; the property
states that $D_{n,n_3}(s)$ is non-decreasing in $n\ge n_3$.
```

## 6. Section 4: Lemma 4.1, Remark 4.1, Lemma 4.2, Examples 4.1 and 4.2, Remark 4.2

**Lemma 4.1 (lines 313–317).**
- Correct (C2: 42 cases, maximum difference 2.2 × 10⁻³¹ in this repository's run, `results/verification_log.txt`; 8.7 × 10⁻³¹ in the review's run).
- "Let … are" should be "Let … be".
- The displayed equation has no label.

**Remark 4.1, (4.2), and Example 4.1, (4.4).** These cannot both hold with one definition of E(ln ν\*), and "ν\* ~ Γ(n; −k ln F̄(t))" (line 348) does not define a distribution. The test case is a finite-range parent with a = 2 and b = 3, n = 3, m = 1, k = 2 and t = 0.7, where the true H is 0.4442937083 (C3):

| Reading of E(ln ν\*) | (4.2) gives | (4.4) gives |
|---|---|---|
| (1/Γ(n)) J_n(s), a partial expectation | 0.4442937083 (correct) | −0.6074618044 (a negative KL) |
| E[ln V \| V > s], V ~ Gamma(n, 1) | 0.657961438 | −0.5006279396 |
| E ln V, V ~ Gamma(shape n, scale s) | 0.5080317187 | −0.5755927992 |
| E ln V, V ~ Gamma(shape n, rate s) | 0.2396045753 | −0.7098063709 |
| J_n(s), unnormalised | 2.547804734 | 0.4442937083 (correct) |

- (4.4) is introduced with "Hence from (4.2)" (line 386).
- Example 4.2 (lines 397–401) repeats the form of (4.4) for the uniform parent and has the same defect.

```latex
H(f_{n,k}/f_{m,k};t)=\ln\frac{\Gamma(m,s)}{\Gamma(n,s)}+(n-m)\,E\left[\ln V\mid V>s\right],
\qquad V\sim\mathrm{Gamma}(n,1),\quad s=-k\ln\bar F(t),
```

followed by: "that is, $E[\ln V\mid V>s]$ is the mean of $\ln V$ for a standard gamma variable with shape $n$ conditioned to exceed $s$." Use this form in (4.2), (4.4) and Example 4.2.

**Lemma 4.2, (4.3) (lines 353–357).**
- Correct (C4: 29 cases; C17: the gamma-scale form, 24 cases).
- F̄_{n+1,k} lacks its argument (t).
- The proof sits inside the `lemma` environment (lines 358–382), so it typesets in italics.
- l has no stated range.
- For n = 1 the measure is the constant ln(k/l) + l/k − 1 (C13); this is worth stating.

**Example 4.1, (4.5) (lines 392–393).**
- Correct (C4).
- The example calls F(x) = 1 − (1 − x/b)^a the survival function, which is F̄(x) = (1 − x/b)^a.
- The condition a > 1 conflicts with a = 1 in Example 4.2; the actual requirement is a > 0.
- "Γ n" should be Γ(n) (line 385).

**Remark 4.2, (4.6) (lines 409–414).** Correct (C11: 1.15242148964 on both sides, two parents). It is the chain rule for KL divergence; say so.

## 7. Section 5: Bounds 1–3

**Bound 1, (5.1) and (5.3) (lines 437–472).**
1. **The hypothesis on f is superfluous.** f_{n,k}/f_{m,k} ∝ Λ^{n−m} is increasing for n > m for every F. The proof never uses the monotonicity of f.
2. **For n > m the bound is always true and always vacuous.** ln(λ_{n,k}/λ_{m,k}) ≤ 0.
3. **The reversal (line 444, lines 469–472) is false.** For an exponential(1.5) parent with n = 3, m = 1, k = 2 (C9):

| t | H(t) | ln(λ_{n,k}/λ_{m,k}) |
|---|---|---|
| 0.2 | 0.6613224 | −2.2914118 |
| 0.7 | 0.21463041 | −0.87792226 |
| 1.4 | 0.078330977 | −0.46346301 |

   The finite-range parent with a = 2 (decreasing f) fails in the same way at all three values of t.
4. **The useful form is n < m.** For an exponential(1.5) parent with n = 2, m = 5, k = 2: at t = 0.2, H = 1.4127573 ≤ 4.8401325; at t = 1.4, H = 0.20507574 ≤ 0.89621566.
5. **Typesetting.** λ_{F_{n,k}(t)} should be λ_{F_{n,k}}(t) (lines 440, 444, 461, 476).

```latex
\item For every continuous $F$ and $n<m$,
\[
H(f_{n,k}/f_{m,k};t)\le\ln\frac{\lambda_{F_{n,k}}(t)}{\lambda_{F_{m,k}}(t)}
=\ln\frac{s^{\,n-m}\,\Gamma(m,s)}{\Gamma(n,s)},\qquad s=-k\ln\bar F(t).
\]
For $n>m$ the reverse inequality holds but its right side is non-positive, so it is
weaker than $H\ge 0$. Moreover, for every $n\neq m$,
$H(f_{n,k}/f_{m,k};t)\le\rho-1-\ln\rho$ with $\rho=\lambda_{F_{m,k}}(t)/\lambda_{F_{n,k}}(t)$
(a consequence of Proposition~\ref{prop:B}); for $n<m$ this is sharper than the first bound.
```

**Bound 2, (5.4) (lines 474–481).**
- The bound needs n > m and nothing about f.
- The reversed claim is false: for an exponential(1.5) parent with n = 3, m = 1, k = 2 and t = 0.7, H̄ = 0.71545034, while the claimed lower bound is 1.7088682 (C10).
- H̄ needs its own numbered definition, and the past measure needs its closed form.

```latex
\item For every continuous $F$ and $n>m$,
\[
\bar H(f_{n,k}/f_{m,k};t)\le\ln\frac{r_{F_{n,k}}(t)}{r_{F_{m,k}}(t)}
=\ln\frac{s^{\,n-m}\,\gamma(m,s)}{\gamma(n,s)},
\]
where $\bar H(f_{n,k}/f_{m,k};t)=\ln\frac{\gamma(m,s)}{\gamma(n,s)}+(n-m)\frac{1}{\gamma(n,s)}
\int_0^s u^{n-1}e^{-u}\ln u\,du$ and $\gamma(a,s)=\Gamma(a)-\Gamma(a,s)$.
```

**Bound 3, (5.5) and (5.6) (lines 482–505).**
- The proof combines bounds in the wrong direction: it substitutes the lower bound (5.1) into +F̄_{n,k}H while deriving an upper bound (line 494).
- The claim is false for every parent. H_tot is constant, while ln(f_{n,k}(t)/f_{m,k}(t)) = ln Γ(m) − ln Γ(n) + (n − m) ln s takes every real value. For n > m, (5.6) holds exactly when s ≥ e^{ψ(n)}. The threshold is 1.5262051 for n = 2, 2.5162868 for n = 3 and 4.5091906 for n = 5 (C16).
- **Examples (C12).** For f(x) = 2x with n = 3, m = 1, k = 2, H_tot = 1.1524215, while the right side is −11.287279 at t = 0.05 and −4.0291745 at t = 0.3. For an exponential(1.5) parent with the reversed form, the right side is 3.701302 at t = 3, which exceeds H_tot.

Replacement: delete Bound 3 and state the exact value.

```latex
\item The unconditional divergence does not depend on $F$ or on $k$:
\[
H(f_{n,k}/f_{m,k})=\ln\Gamma(m)-\ln\Gamma(n)+(n-m)\,\psi(n),
\]
which for $n=m+1$ reduces to $\psi(m+1)-\ln m$ \cite{AhmadiBorzadaran2013}.
```

Note on `\cite{AhmadiBorzadaran2013}` here: the expression is right (it is H_tot with n = m + 1), but its attribution to the 2013 paper is unconfirmed (see §1 and D5). If it cannot be confirmed in the paper, cite the 2013 paper only for distribution-freeness and drop the citation after the formula.

## 8. Examples 5.1 and 5.2 (lines 508–534)

**Example 5.1 (exponential).**
- For n > m the first display bounds a positive quantity by a negative one. For an exponential(1.5) parent with n = 3, m = 1, k = 2 and t = 1.0: H = 0.13156035, against the claimed upper bound −0.63598877 (C12).
- For n = 2, m = 1 and k = a = 1 the right side is ln(t/(1 + t)) < 0 at every t.
- For n < m the same display is the valid bound of §7.
- The second display fails for t > e^{ψ(n)}/(ka), which is e^{1−γ_E} = 1.5262051 for n = 2 and k = a = 1 (C14).
- "a ≥ 0" should be "a > 0", and line 518 has an unbalanced parenthesis.

**Example 5.2 (f = 2x).**
- The first display is true but vacuous: its right side is −4.2168238 at t = 0.3, where H = 0.97048314 (n = 3, m = 1, k = 2; C12).
- The second display fails for t < 0.88467002 (n = 2, m = 1, k = 1; C14).
- "x ε (0, 1]" should use ∈.

**Replacement.** Present the examples as the table of s(t) in `docs/theory.md` §9, with one figure of H(t) and the corrected bounds (see `results/figures/fig_bounds.png`).

## 9. Notation (major for readability)

- **Γ(a; z) is never defined.** Define it at first use (line 211) as the unregularised upper incomplete gamma, together with F̄_{n,k}(t) = Γ(n; −k ln F̄(t))/Γ(n).
- **Hazard and reverse hazard rates have no formulas, and the symbols clash.** λ means the hazard rate at lines 191 and 444 but the reverse hazard rate at line 273, and r is a third symbol (line 476).
- **k has two meanings:** the record parameter and the Lipschitz constant (line 170).
- **f has two meanings:** the parent density and the ODE right side (line 231).
- **H has four meanings:** Shannon entropy (1.2), KL divergence (1.1), residual entropy (line 141) and the record measures.
- **Unused material:** (2.2) and the residual entropy are never used again.
- **The abstract's "keeping the record times fixed"** should read "keeping the record index n fixed".

## 10. Minor comments

**Language**
- "Let … is/are" should be "Let … be" (lines 177, 314, 354).
- "a increasing" and "a exponentially" (lines 437, 509).
- "The above expression give" (line 350).
- "not actual a metric" and "phenomenons" (lines 74, 78).
- "growth of φ" should be "graph of φ" (line 164), and the interval I is undefined.
- "x ε I" should use ∈ (lines 166, 171, 523).
- The openers "Keeping in mind", "taking this in to mind" and "Considering the importance" are repeated (lines 56, 119, 536).
- "refer to …" is used as a clause (lines 104, 106, 421).
- Lines 166–167 announce the theorem and lemma twice.
- Use one spelling: "Kullback–Leibler".

**LaTeX**
- `amsmath` is loaded twice (lines 2–3).
- `epsfig`, `makeidx` and `\makeindex` are unused.
- There is a `\newpage` before the title (line 45).
- Labels do not match the printed numbers (§0), and theorems carry `eq:` labels.
- Commented-out drafts remain throughout; one cites "Ebrahimi et al. (2004)", which is not in the bibliography (line 114).
- No `\cite` command is used with the numbered `thebibliography`.

**References**
- "chracterization" (line 547).
- "Raqab, M. Z. Awad, A. M." lacks "and"; "Tata M." lacks a comma; "SHIMA" is in capitals.
- Asha and Chacko, volume 45(16), appears to be the 2016 volume; check it.
- Dziubdziela and Kopociński appeared in Zastosowania Matematyki (Applicationes Mathematicae) 15, 187–190.
- Damaged characters at lines 543, 551 and 559.
- Consider citing the authors' related k-record papers: R. Goel, H. C. Taneja and V. Kumar, "Measure of entropy for past lifetime and k-record statistics", Physica A 503 (2018), 623–631, doi:10.1016/j.physa.2018.02.200, on past entropy; and R. Goel, H. C. Taneja and V. Kumar, "Measure of inaccuracy and k-record statistics", Bull. Calcutta Math. Soc. 110 (2018), 151–166 (Zbl 1397.62166), on inaccuracy. The Physica A entry was checked against its Crossref record (doi:10.1016/j.physa.2018.02.200: title, volume 503, pages 623–631, authors Goel, Taneja and Kumar) on 2 December 2026. The Bull. Calcutta Math. Soc. entry is not in Crossref; it rests on a web search of 28 November 2026 and was not checked against a journal record.
- Consider adding MSC 94A17.
