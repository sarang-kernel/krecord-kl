# Brainstorm reports (seven fresh-context reviewers, one per EGM lens)
Input: `brainstorm_input.md`. Each reviewer saw only its persona text, a task adapter and the input (two lenses also saw `docs/api.md`). Four reviewers were rerun once after their first reply was cut off at the length limit; the complete second replies are given.


---

## Design Critic Brainstormer

# Design Critic Brainstormer report: residual KL of k-record values, applications toolkit

## 1. Verdicts on the claims

### Section 2 (checked because Section 3 and U4.x depend on it)

| Claim | Verdict | Notes |
|---|---|---|
| k-record density | Correct | Equals the nth ordinary-record density of the law with cumulative hazard kΛ. |
| Proposition A | Correct | Y = kΛ(X) maps X_{n,k} to Gamma(n,1). "X > t" becomes "Y > s". KL is invariant under the bijection. The formula follows from log-ratio = (n−m) ln y + ln Γ(m,s) − ln Γ(n,s). This needs Γ(·,s) to be the upper incomplete gamma and J_n(s) = ∫_s^∞ ln y · y^{n−1}e^{−y} dy. The direction is KL(law of X_{n,k} ‖ law of X_{m,k}); state it explicitly. |
| Proposition A′ | Correct by symmetry | For lower records, the residual event becomes a right-truncation in u. |
| Proposition B, endpoints | Correct | The value at 0 (H_tot) is correct. |
| Proposition B, asymptote | Correct to leading order | Given Y > s, Y − s is approximately Exp(1 − (n−1)/s). The KL between two exponentials then gives (n−m)²/(2s²). |
| Proposition B, strict monotonicity | Asserted, not proved here | Corollaries C and D both rest on it. Require a proof reference or a dense numerical check over (n, m, s) in the test suite. |
| Corollary C | Correct | D′(0+) = 0 when min(n,m) ≥ 2 is confirmed. Use the residual-KL derivative K′ = λ_F K − λ_F ln(λ_F/λ_G) + λ_F − λ_G; both gamma hazards tend to 0 at s = 0. If one index is 1, D′(0+) is −1 or −∞, so it is well conditioned. κ = h/(k\|D′(s)\|) is the correct relative condition number. Missing: κ also grows at large s, since κ ≈ s/(2k) = −½ ln F̄(t). Mild, but it should be stated. |
| Corollary D | Correct, given Proposition B | It follows directly from K′ ≤ 0 in the derivative identity above. The hazards are evaluated at t. |
| Lemma 4.2, n = 1 | Correct | It is the KL between Exp(k) and Exp(l) in the Λ scale. Memorylessness gives independence from t and F. |
| Clopper–Pearson mapped through D(−k ln p) | Correct, coverage ≥ nominal | The map is increasing in p. Edge cases: p̂ = 0 gives H = 0; p̂ = 1 gives H_tot. |

### Section 3

| Claim | Verdict | Notes |
|---|---|---|
| k-records equal ordinary records of F̄^k; kΛ(X_{n,k}) is a unit-rate Poisson process | Correct | Applies to continuous F. |
| (a) i.i.d. Exp(1) spacings; (b) N(t) ~ Poisson(kΛ(t)) | Correct | (b) holds only if the sequence is observed until the k-record process passes t. A sequence truncated earlier gives a censored count. Interpreting s(t) as "the expected number of k-records ≤ t" is correct and is the most useful fact in the document. |
| Record indicators independent, P = k/i for i > k | Correct, statement incomplete | The first k-record occurs at time k with probability 1. The expected count in N observations is 1 + k(H_N − H_k) ≈ 1 + k ln(N/k), not Σ k/i alone. Distribution-free under i.i.d. continuous sampling; ties break it. |
| Record-breaking stress testing | Substantively correct | The likelihood exponent (k_i − 1 versus k_i) depends on whether k_i counts the next record-breaker. Pin down the convention against the original paper before coding. A single sequence has only Poisson(Λ(t)) records ≤ t, so F(t) cannot be estimated consistently at a fixed t; replication is required. Correct. |
| ECOMOR description and "running (r+1)th largest is the (r+1)-record process" | Correct as stated, misused | ECOMOR settles on the order statistics at the end of a period (random claim count, reset each period). It does not use the record history. See the U3 finding. |

### U4.3: correct as an inequality, weak as a use case

- **The inequality.** N·D(P‖Q) ≥ d(1−α ‖ β) = d(α ‖ 1−β), so the direction is right with index n as the null. The reverse bound N ≥ d(β ‖ 1−α)/D_{m,n}(s) also holds. Report the maximum of the two.
- **What N counts.** "Independent observations" must mean independent replicate sequences, each contributing one X_{n,k} conditioned on exceeding t. N is not raw data points, and sequences that do not exceed t are discarded. State this, or the bound is misread by orders of magnitude.
- **The question is artificial.** In any real record sequence the index is known by counting.

### U4.5: correct, under conditions the concept omits

1. **Stopping rule.** Each sequence must run until the k-record process passes t. Otherwise N_t is not Poisson.
2. **Independence and k.** The R sequences must be independent, and k must be known.
3. **Endpoint swap.** D is decreasing in s, so the Garwood upper limit for Rs gives the lower limit for H.
4. **Orientation.** Stress tests use lower records. There the count is of lower k-records at or above t, with u = −k ln F(t). The residual measure is then D̄_{n,m}(u) (Proposition A′), not D. The concept applies D everywhere.
5. **Bias.** N_t/R is unbiased for s, but Ĥ is biased, because D is convex-like in this range. The interval is unaffected.

## 2. Findings by severity

### Blocker

**B1. H(t) is a known, fixed, monotone relabelling of s = kΛ(t) in almost every use case** (U1.1, U2.1, U2.3, U3.1, U3.2, U4.2, U4.4, U4.5).
- Each "estimate H(t)" case is an F̄(t) estimate passed through D. Parametric vs nonparametric, GEV, GPD and r-largest comparisons are all F̄(t)-estimation questions with known answers. The "precision gain from r > 1" is in Coles ch. 3.
- U3.2's isolines are the level sets of F̄^k. U4.4 is a tautology.

Suggestion:
- Every case study reports F̄(t), s and its interval first, then H as a derived column.
- Keep H as the headline only where a decision consumes nats. Candidates:
  - (i) sample-size bounds (U4.3);
  - (ii) indistinguishability or pooling with an explicit Pinsker or total-variation conversion;
  - (iii) design targets (U4.1/U4.2).
- Demote U4.4 to a unit test. Merge U3.2 into a one-paragraph remark.
- Add to each report the sentence: "This number carries no information beyond F̄(t)."

**B2. The i.i.d. hypothesis fails in the flagship datasets, and the theory is exact only under it.**
- Venice sea levels have a known linear trend; Coles models it explicitly.
- Station temperature and flow records are affected by warming, regulation and land use.
- Danish fire claims involve inflation, exposure growth and a reporting threshold.
- Daily precipitation and flows are heavily tied (quantised), which breaks continuity and the k/i law.

Suggestion:
- Make U2.2 (tie-aware record-count test plus spacing test) a gate that every Area 2/3 case must pass or explicitly fail.
- Detrend or use a trend-covariate GEV where needed, and state that H is then conditional on the model.
- Specify a tie rule: strict vs weak records, or jitter with sensitivity analysis.
- Reframe: in climate, the established use of records is detecting non-stationarity (record rate vs Σ k/i). That is a sharper Area 2 question than H at a design threshold.

### Major

**M1. U3.3 pooling rule is a wrong statistical claim as written.**
- A small KL between the marginal residual laws of X_{n,k} and X_{m,k} says nothing directly about pooling for an excess-of-loss layer. Layer pricing depends on the claim law F above t, not on record-value laws.
- Record values in one sequence are strongly dependent.
- KL bounds expectations only of bounded payoffs, via Pinsker: |ΔE| ≤ L·√(2ε) for a layer of width L. For unbounded layers it bounds nothing.
- Also, D → 0 as s → ∞ for every pair, so "pool above t" is close to a tautology.

Suggestion: drop U3.3, or restate it as a bounded-layer total-variation bound with the Pinsker constant and an explicit statement about dependence.

**M2. The insurance mapping (U3.1) does not reach a treaty quantity.**
- The ECOMOR premium is E[Σ_{i≤r} (X_{(i)} − X_{(r+1)})] over a period with random claim count. It is not a functional of the residual KL between record indices.
- The k-versus-l measure at n = 1 is the constant ln(k/l) + l/k − 1. It cannot discriminate treaties with r and r′ at any t.
- The common Danish set is already thresholded at 1 M DKK (2167 claims, 1980–1990), so F is conditional.

Suggestion:
- Make the case compute the actual ECOMOR premium under the GPD fit.
- Use the Poisson-process representation for the retention dynamics.
- Present H only as a supplementary "how different are the r- and r′-treaty retentions beyond t" figure, using n ≥ 2.
- State the 1 M threshold.

**M3. U1.2 cost model is wrong and incomplete.**
- "About ln N destroyed" holds only for k = 1. For k-records the expected count is 1 + k(H_N − H_k).
- A records-only replicate that passes a lower-tail proof load t needs about k/F(t) specimens loaded. At F(t) = 0.01 that is 100k specimens per sequence.
- Survivors have been proof-loaded to the current record. Possible damage (load-history effects) makes them not "unused".

Suggestion: define cost as a triple (specimens loaded, specimens destroyed, test time). Compare:
- full testing: Var(ŝ) ≈ k²(1 − p)/(Np);
- R replicate sequences: Var(ŝ) = s/R;
at equal destroyed count and at equal loaded count. State the proof-load-damage assumption.

**M4. U4.5 and U1.x orientation is inconsistent.**
- Area 1 uses lower records, so it needs D̄ and u (Proposition A′).
- U4.5 is written for upper records and D.

Suggestion: require explicit `kind` handling and the endpoint swap in the design. Add an offline test that simulates R lower-record sequences via the Poisson representation and checks coverage.

**M5. The model checks (U1.3, U2.2) have little power, and U1.3 is not exact.**
- One sequence of N = 100 annual maxima yields about 5 records for k = 1.
- Spacings computed with Λ fitted from the same records are not Exp(1). A naive KS test is anti-conservative (Lilliefors effect).

Suggestion: use a parametric bootstrap for the null distribution, pool spacings across replicate sequences or stations, and report power curves in the report.

**M6. U4.3 is mis-specified as a practical question.** See the verdict above. Suggestion: report max(d(α‖1−β)/D_{n,m}, d(β‖1−α)/D_{m,n}) in units of conditioned replicate sequences. Pair it with an achievable rate (Stein exponent, or simulated Neyman–Pearson tests on Gamma-truncated laws) so users see how loose the bound is.

**M7. Data and licensing traps.**
- **R package data.** Fort Collins (`extRemes::Fort`), Venice (`ismev`/`evd`) and Danish (`evir::danish`, with a dates attribute) are in GPL CRAN packages, and the provenance of the underlying data differs. Record both. Reading `.rda` files needs `pyreadr` or R, which violates the numpy/scipy/mpmath constraint.
- **CASdatasets.** It holds the multivariate Danish data and is not on CRAN, so it needs a network grant.
- **NOAA GHCN-Daily.** Some non-US stations carry WMO Resolution 40 redistribution limits.
- **NOAA and USGS hosts.** Both need network grants.

Suggestion: vendor small CSV snapshots with SHA-256 checksums, source URL, retrieval date and licence. Use US-only stations. Keep conversion scripts out of the runtime dependency set. Tests read only the snapshots.

**M8. Simulation economics.** Coverage studies built on raw i.i.d. sequences are wasteful in the lower tail, at about k/F(t) draws per replicate. On 1.5 GiB of memory, mpmath-heavy loops will also dominate runtime. Suggestion:
- Simulate record values directly as a unit-rate Poisson process mapped back through (kΛ)⁻¹.
- Simulate inter-record times only when cost matters, using independent Bernoulli(k/i) indicators or their geometric representation.
- Vectorise D through scipy, and reserve mpmath for reference tests.

### Nit

- **N1. Expected record count.** Use 1 + k(H_N − H_k) everywhere (U1.2, U2.2).
- **N2. Proposition B monotonicity.** Cite a proof or add a property test. Corollaries C and D inherit it.
- **N3. Conditioning of κ.** State that κ ≈ s/(2k) also grows at large s, not only near 0.
- **N4. U4.2 target range.** Targets h ≥ H_tot have no solution, and h near H_tot is ill-conditioned when min(n,m) ≥ 2. Validate inputs and report κ alongside t*.
- **N5. Samaniego–Whitaker likelihood.** Fix the k_i indexing convention in the design and test it against a published worked example.
- **N6. Numerical accuracy range.** The quoted 10⁻¹² accuracy covers orders 0.5–20. Confirm the s range the case studies actually hit, for example k = r + 1 with s up to about k ln N, and check for Γ(n,s) underflow at large s.
- **N7. Completion metric.** "About 90 % of a complete system" has no metric. Define the deliverable checklist instead.

## 3. The three changes to make first

1. **Re-centre every case study on F̄(t) and s.**
   - Each report leads with F̄(t), s = kΛ(t) ("expected number of k-records below t") and the interval. H is shown as a labelled transform.
   - Keep only use cases where a decision consumes KL: U4.1, U4.2, a corrected U4.3, and a Pinsker-bounded version of U3.3.
   - Demote U4.4 to a test, and cut U3.2 to a remark.
2. **Add an i.i.d. and ties gate as stage 0 of every data case study.** This means the U2.2 record-count and spacing tests, tie-aware and with bootstrap nulls. Handle trends explicitly (Venice, climate, claims) and add a non-stationarity record-rate case to Area 2.
3. **Fix the stated maths before any code is written.**
   - Lower-record orientation (D̄ and u) in Area 1 and U4.5.
   - The stopping-rule condition for U4.5.
   - The k-record count formula and the cost triple in U1.2.
   - Withdraw or restate U3.3.
   - Redefine U4.3's N as conditioned replicate sequences, reporting the two-direction bound.


---

## Codebase Details Brainstormer

# Codebase Details Brainstormer: review of `brainstorm_input.md` (Mode: BRAINSTORM)

**Overall verdict.** Proposition A is the most important fact in the document, and the use-case list has not yet absorbed it. Most use cases estimate F̄(t) and then report it through a fixed curve, D. Section 3 also shows that s = kΛ(t) is the expected number of k-records at or below t. That is a directly interpretable quantity that H only re-encodes.

---

## 1. Verdicts on the claims

### Section 3, record processes

**Claim 3.1: equivalence with ordinary records of F̄^k, the unit-rate Poisson process, and consequences (a) and (b).**
**Correct**, for continuous F and an infinite i.i.d. sequence.
- The stated density f_{n,k} is consistent with it: change variables y = kΛ(x), so that dy = kλ(x) dx and e^{−y} = F̄^k. You recover exactly the Gamma(n, 1) density.
- For (a), the first point kΛ(X_{1,k}) is itself Exp(1), because X_{1,k} is the minimum of the first k observations. So "spacings" must include the first point, measured from 0.
- For (b), the claim needs a stated observation scheme. It is exact only if the sequence is observed until the running kth largest first exceeds t. With a fixed finite length, the observed count is right-censored: it is at most the Poisson count. Section 3 and U4.5 both omit this, and it decides whether U2.1 works at all (see B3).

**Claim 3.2: the new-record indicator at observation i is Bernoulli(k/i), independent across i, and distribution-free.**
**Correct for i > k, but the sum as written is wrong at the start.**
- The first k-record occurs at i = k with probability 1. So the expected count up to N is 1 + Σ_{i=k+1}^{N} k/i.
- Writing Σ k/i over i = 1 … N overstates the count by k·H_k − 1. For k = 3 that is 4.5 extra records.
- "Distribution-free" holds only for continuous F. Rounded daily precipitation, streamflow and claim amounts produce ties, which break both the exact null and the indicators.
- A subtlety the case studies should state: for k > 1, the new k-record value is generally not the observation that triggered it. The new kth largest is either the old (k−1)th largest or the new value.

**Claim 3.3: record-breaking destructive testing.**
**Substantively correct, with two caveats.**
- Citations: Samaniego and Whitaker, JASA 1986 (parametric) and Naval Research Logistics 1988 (nonparametric); Gulati and Padgett, the 2003 Springer monograph.
- The likelihood Π f(r_i)[1 − F(r_i)]^{k_i − 1} is right only under the convention that k_i counts the record specimen itself. Samaniego and Whitaker write the exponent as k_i, where k_i is the number of survivors. The last record's survivor count is truncated by the stopping rule. State the convention in the document.
- The symbol k_i clashes with the k of k-records. Rename it.
- The literature does not support "consistent … except in the extreme tail". A single sequence identifies essentially nothing nonparametrically, because the records pile up towards the lower endpoint at a rate of about ln N. Consistency of the nonparametric MLE comes from the number of replicated sequences tending to infinity. Rephrase as: "nonparametric consistency requires replicated sequences".

**Claim 3.4: ECOMOR.**
- Thépaut 1950, and the definition of the treaty, are correct.
- The statement that the running (r+1)th largest is the (r+1)-record process is also correct.
- What the treaty pays on is the terminal value at the end of the period: the order statistic X_{(r+1):N(T)}, for a random claim count N(T). That is not X_{n,k} at a fixed index n (see M3).

### U4.3: lower bound on the sample size

**Correct as an inequality, with a direction caveat.**
- Derivation: apply data processing to the test indicator. This gives N·KL(P‖Q) ≥ d(1−α ‖ β), and d(1−α ‖ β) = d(α ‖ 1−β) by complement symmetry.
- This uses P = the residual law of index n (the null, with error α) and D_{n,m} = KL(f_n ‖ f_m). The roles must match.
- Swapping the roles gives a second valid bound, d(β ‖ 1−α)/D_{m,n}(s). Report the maximum of the two.
- The bound is trivial when α + β ≥ 1.
- It is necessary, not sufficient. Stein's lemma, β ≈ exp(−N·D) at fixed α, is the more useful asymptotic statement.

**Practical problems.**
- An "independent observation" here is one draw of X_{n,k} given X_{n,k} > t. In practice that costs one whole replicate record sequence run to index n, and the draw is retained only with probability Γ(n, s)/Γ(n).
- The real cost is therefore N/P(X_{n,k} > t), which differs between n and m.
- The question "is this value the nth or the mth record?" rarely arises, because the index is usually known.

### U4.5: records-only exact interval

**Correct under three conditions, and none of them is in the text:**
1. Each of the R sequences is i.i.d. from the same continuous F, and the sequences are independent.
2. Each sequence is observed until its running kth largest exceeds t, so the count is not censored.
3. k is known.

Given these, N_t ~ Poisson(R·s). The Garwood interval for R·s, divided by R and mapped through D, has coverage at least nominal, because D is strictly decreasing (Proposition B).

Corrections to the text:
- **The endpoints swap.** The lower limit for s gives the upper limit for H. When N_t = 0, the upper limit for H is H_tot.
- **The point estimate is biased.** D(N_t/R) is biased by Jensen's inequality, and N_t = 0 gives Ĥ = H_tot. Report the interval as the primary output.
- **The precision is very low.** The coefficient of variation of ŝ is 1/√(R·s). For a single station (R = 1) and s of a few units, the interval spans most of [0, H_tot].
- **Simulation reuse.** `KRecord.sample` draws only marginals. Validating U4.5 needs joint record sequences: take cumulative sums of Exp(1) draws and map them through `parent.cumhaz_inv(y/k)`, or `neglogcdf_inv` for lower records.

### Section 2: items touched in passing

- **Lemma 4.2 at n = 1.** I verified algebraically that D_kvl collapses to ln(k/l) + l/k − 1. The constant does not depend on the data.
- **Proposition A′.** The mapping is consistent: for lower records the gamma scale u decreases in x, so the event {X > t} becomes {U < u}, which is the past measure.
- **Monotonicity of D̄ in u is not stated anywhere** (see M2).

---

## 2. Findings by severity

### Blockers

**B1. The use cases mostly re-express F̄(t). Affects U1.1, U2.1, U2.3, U3.1, U3.2, and the read-back part of U4.2.**
- By Proposition A, each of these estimates F̄(t) or s and reports D(s). The interval is the interval for s mapped through a fixed curve.
- Nats are not a unit an engineer, hydrologist or actuary acts on.
- Every gain claimed (for example "gain in precision of H from r > 1" in U2.3) is the delta-method image of a gain in precision for F̄(t).
- **Suggestion.** For each case study, state the decision being made and which quantity drives it.
  - Make s = kΛ(t) (the expected number of records below t) and F̄(t) the primary outputs. Report H as a derived column.
  - Add a fixed "what H adds here" line.
  - Keep H central only where the question is stated in information units: U4.1, U4.3, and a corrected U3.3.
  - Merge U3.2 (isolines are just the curves F̄(t)^k = constant) and U4.4 into a single invariance demonstration.

**B2. "Domain-neutral model checking" through H is impossible by construction. Affects Area 4 and U1.3.**
- H cannot distinguish any two parents that agree at F̄(t), so no check based on H can test a model.
- **Suggestion.** Rename Area 4 to "information-scale design and inversion".
  - Do model checking only with record counts, record times and gamma-scale spacings, as in U2.2 and U1.3.
  - State explicitly that H is not a diagnostic.

**B3. U2.1 records-only intervals are censored at design thresholds, and the series are non-stationary.**
- Design thresholds such as the 100-year level usually lie above the observed kth largest of the annual-maximum series. N_t is then right-censored, and U4.5 does not apply.
- With R = 1 per station, the interval is close to uninformative.
- Stations are not identically distributed replicates, and they are spatially dependent.
- **Suggestion.**
  - Restrict records-only inference to thresholds the kth largest has already crossed.
  - Otherwise, use the full record likelihood with record times, treating the count as censored.
  - Run the i.i.d. gate (U2.2) first, and abandon a case study that fails it rather than reporting H anyway.

### Major

**M1. U1.2 omits the obvious design, proof testing.**
- To estimate F(t) at a proof load t, load every specimen to t. Only the N·F(t) weak specimens break, and the count is Binomial(N, F(t)). This is exact.
- At a single t, proof testing dominates a records-only design for both precision and specimens destroyed.
- The destruction figure is also wrong for k > 1. The expected number destroyed is 1 + Σ_{i=k+1}^{N} k/i ≈ k(1 + ln(N/k)). For k = 1 it is H_N ≈ ln N + 0.577, not ln N.
- Records-only estimation at a low proof load needs on the order of k/F(t) specimens, so that the running kth smallest drops below t.
- **Suggestion.** Compare three designs on precision of F̄(t), specimens tested and specimens destroyed:
  - proof test (binomial);
  - record-breaking with survivor counts (the Samaniego–Whitaker likelihood or NPMLE);
  - record counts only.

**M2. U1.1 for lower records has no library estimator, and its interval method is unproven.**
- `estimate_residual_kl` and the `measures` module cover upper records only.
- The lower-record residual measure is D̄(u) with u = −k ln F(t). It has to be built from `D_past` and `u_of_t` in the new subpackage, since the library is frozen.
- Mapping Clopper–Pearson limits for F(t) through p ↦ D̄(−k ln p) is valid only if D̄ is monotone in u. Proposition B covers D, not D̄. The endpoints suggest increasing behaviour (D̄(0) = ln(n/m) + m/n − 1, rising to H_tot) but do not prove it.
- **Suggestion.** Prove or numerically certify the monotonicity of D̄ over the orders used. Until then, take the minimum and maximum of D̄ over the u-interval.
  - `D_past` costs 1–8 ms per value in the centred regime. Budget this for any coverage simulation.

**M3. Area 3: the measures have no contractual or pricing role, and the k-versus-l comparison is partly constant. Affects U3.1.**
- The ECOMOR payout depends on order statistics of a random claim count within one period, not on the nth record.
- "H(t) at a retention t" treats a random retention as fixed.
- The k-versus-l measure at n = 1 is ln(k/l) + l/k − 1, which is free of the data, so a treaty comparison through it says nothing about the portfolio.
- **Suggestion.** Reframe U3.1 around E and Var of Σ_{i≤r}(X_{(i)} − X_{(r+1)}) under a Poisson claim count with a GPD tail.
  - Use the k-record process only to describe how the retention evolves within the year.
  - If D_kvl stays, use n ≥ 2 and say what decision it informs.
  - Benchmark D_kvl at the adjacent l/k ratios you plan to use: the centred form costs 2–6 ms per value.

**M4. U3.3 pooling: a KL threshold does not control layer losses.**
- Pinsker's inequality gives total variation ≤ √(ε/2). For a layer payout bounded by L, this gives |ΔE| ≤ L·√(ε/2).
- For an unbounded layer with a heavy tail, a small KL gives no control of expected losses.
- **Suggestion.** State the rule through total variation, for bounded layers only.
  - Give the threshold explicitly, s_ε ≈ |n − m|/√(2ε), from D ≈ (n−m)²/(2s²). Confirm it with `invert_D`.
  - Define what "pooling indices" means operationally, and which estimator uses it.

**M5. Spacing and count tests: low power, estimated parameters, ties. Affects U1.3 and U2.2.**
- A single sequence has about ln N spacings, so the power is negligible.
- Spacings computed with a fitted Weibull or GEV are not exactly Exp(1). A Lilliefors-type correction (parametric bootstrap) is needed.
- **Suggestion.**
  - Base the count test on its exact null distribution: a Poisson-binomial with p_i = k/i for i > k, plus 1 at i = k.
  - Also use backward record counts (Foster–Stuart style).
  - Handle ties explicitly, either by randomised tie-breaking or by excluding tied values.
  - Use replicated sequences for spacing-based checks.

**M6. Data traps.**

| Dataset | Problem |
|---|---|
| Venice (`ismev`/`evd`) | A well-known linear trend (subsidence), so it is not i.i.d. |
| Danish fire | Only claims above 1 MDKK are included. Inflation and exposure change over 1980–1990, and several claims fall on the same date, so the within-day order is arbitrary. |
| GHCN-Daily | Some non-US station data carry redistribution restrictions. The full archive does not fit in memory at 1.5 GiB; fetch per-station files. |
| USGS | The legacy water services are being migrated. Confirm the endpoint and pin a snapshot. |
| R packages generally | Package datasets are distributed under GPL. Check the licence of the underlying data before vendoring derived CSV files into offline test fixtures. |

- **Suggestion.** Keep a provenance manifest per dataset: source URL, access date, SHA-256, licence, preprocessing (detrending, deflation, tie rule). Fail the case study if the i.i.d. gate rejects and no adjustment is applied.

**M7. U4.3 assumes the residual records are directly observable.**
- **Suggestion.** Express the cost in replicate sequences, N/P(X_{n,k} > t), report both directions of the bound, and add the Stein exponent.
- When F is unknown, s is estimated and the test becomes composite. State that the bound assumes a known s.

**M8. Library edge cases when using fitted parents through `FromScipy`. Affects U2 and U3.**
- A GEV or GPD fit with a negative shape parameter has a finite upper endpoint. A design threshold beyond it gives F̄ = 0, and `s_of_t`/`residual_kl` raise `ValueError`.
- `FromScipy` is double precision only, so the mp cross-checks are not available for fitted parents.
- **Suggestion.** Catch the error and report "threshold beyond the fitted endpoint" as a case-study outcome. Use profile-likelihood intervals for F̄(t) rather than a delta method near the endpoint.

**M9. Reproducibility and debuggability of the generated reports (the persona's dimension, adapted).**
- If the inputs to a report are not recorded, a report changes and nobody can tell why.
- **Suggestion.** Embed in every report:
  - the library version and git commit;
  - data hashes;
  - RNG seeds;
  - parameter values;
  - the regime used by `D` (closed form, quadrature or series);
  - any `ConditioningWarning` raised.
- Give the command line a `--manifest` output and log the condition number κ next to every inverted value.

### Nits

- **N1.** "about ln N" should be H_N ≈ ln N + γ for k = 1, and about k(1 + ln(N/k)) in general.
- **N2.** U4.2: a distribution-free order-statistic interval for the quantile at level p* = exp(−D⁻¹(h)/k) exists only when N is large relative to 1/p*. For extreme levels it does not exist; say so.
- **N3.** In U4.2, Corollary C's poor conditioning near s = 0 when min(n, m) ≥ 2 applies to the read-back of H as well. Use `recover_survival`, which reports κ.
- **N4.** "About 90 % of a complete system" has no measurable definition. Replace it with an acceptance list: commands, tests and reports.
- **N5.** U2.3: the r-largest values per year are within-year order statistics, not k-records of the annual maxima. Keep the two objects separate in the text.
- **N6.** Missing use cases where records-only inference is genuinely needed:
  - historical and paleoflood perception-threshold data;
  - athletic or engineering "best ever" series;
  - next-record prediction: given the current record x, kΛ(X_{n+1,k}) − kΛ(x) ~ Exp(1);
  - trend tests from record times alone.

---

## 3. The three changes to make first

1. **Re-anchor every use case on a decision.**
   - Make s = kΛ(t) and F̄(t) the primary outputs, and H a derived column with a "what H adds" line.
   - Merge U3.2 and U4.4 into one invariance demonstration.
   - Rename Area 4 and drop H as a model-checking tool (B1, B2).
2. **Specify the observation scheme for all records-only inference.**
   - State the stopping rule, replicates and censoring.
   - Use the full record likelihood with record times when the count is censored.
   - Add the proof-test and survivor-count baselines to U1.2.
   - Prove or certify the monotonicity of D̄ before reusing the mapped Clopper–Pearson interval for lower records (B3, M1, M2).
3. **Put a data and assumption gate in front of every case study.**
   - Run the exact Poisson-binomial record test (correct sum, tie handling) and a trend check.
   - Keep a provenance and licence manifest.
   - Reformulate Area 3 around the ECOMOR payout, and restate pooling in total-variation terms for bounded layers (M3–M6).


---

## Skeptical Architect Brainstormer

# Skeptical Architect brainstorm report: residual KL of k-records, applications toolkit

I did no code search, so "existing library" means only what the input lists. Numerical spot checks were done by hand at s = 1 and are marked as such.

## 1. Verdicts on the claims

**Section 3, record-process facts: correct, with three missing conditions.**
- **Equivalence and Poisson process.** The k-record values of F have the same joint law as the ordinary records of the law with survival function F̄^k. This is a known result. The points kΛ(X_{n,k}) therefore form a unit-rate Poisson process, spacings (a) are i.i.d. Exp(1), and the count (b) is Poisson(s(t)). All of this is right.
- **Record probability k/i.** The rank of observation i among the first i is uniform, and these ranks are independent across i. So the probability k/i and the independence are right. The expected record count is k + k(H_N − H_k), where H_N is the harmonic number. This needs continuity, i.e. no ties.
- **Missing condition 1: ties.** Rounded rainfall, flow and claim data have ties, so "distribution-free" fails exactly on the planned datasets.
- **Missing condition 2: censoring.** Statement (b) is a statement about the infinite process. A sequence of length N only reveals the process up to S_N = kΛ(X_{(N−k+1):N}). If s(t) is not safely below S_N, the count is censored. See finding B3.
- **Missing condition 3: serial dependence and trend.** The k/i law is the null hypothesis only. Dependence or trend change it, which is the point of the test but not of the F̄ interpretation.
- **Record-breaking tests.** The statement that one record sequence permits consistent nonparametric estimation only in the extreme tail is right. For fixed t the number of records below t stays O(1) as N grows. The "about ln N destroyed" figure is the right order for k = 1, and about k ln(N/k) for general k. The likelihood product needs its indexing and the final censored gap spelled out. Also, every specimen is still loaded to a high level, so the plan silently assumes loading does not damage survivors.

**Proposition A: correct.** The transformation kΛ(X) is monotone, so KL is invariant. The truncated Gamma densities have ratio x^{n−m}Γ(m,s)/Γ(n,s), which gives the stated formula. Hand check at s = 1:
- D_{2,1}(1) ≈ 0.105 and D_{1,2}(1) ≈ 0.097.
- These are consistent with Corollary D (bounds 0.307 and 0.193).

**Proposition A′ (lower records): the statement is right but ambiguously worded.** Lower records live in v = −k ln F(x). Conditioning on X > t restricts v to (0, u), which is the doubly-truncated (past) Gamma measure. Please state the conditioning side explicitly.

**Proposition B: correct as written, but incomplete for lower records.** H_tot is right, and the (n−m)²/(2s²) asymptotics are right, since the two tails look like exponentials with rate difference (n−m)/s. The claim covers the upper-record map only. The past map D̄ is not covered:
- As u → 0, D̄ does **not** go to 0. It tends to ln(n/m) + m/n − 1, and to H_tot as u → ∞.
- Monotonicity of D̄ in u is not stated in the input. The Clopper–Pearson mapping and the inversion need it for lower records, which is the U1.1 use case.

**Corollary C: correct.** Because D is strictly decreasing, the inversion exists only for h in (0, H_tot). The input does not say this. Where D′(0) = 0 (min(n,m) ≥ 2), the inversion is flat and ill-conditioned. For min(n,m) = 1 it is fine.

**Corollary D: plausible but unproven in the input.** My own derivation gives only ρ − 1 for monotone hazard ratios, while the input claims the stronger ρ − 1 − ln ρ. Spot checks at s = 1 pass. Ask for a proof before it is quoted in documentation, and say where ρ is evaluated (at t).

**Lemma 4.2, n = 1: correct, and fatal for its use case.** The constant ln(k/l) + l/k − 1 follows from memorylessness. A quantity independent of F and t carries no data information.

**U4.3: the bound is valid but not sharp, and the sample size is mis-stated.**
- **Why it is valid.** If the type I error under P_n is α and the type II error under P_m is β, then N·KL(P_n‖P_m) ≥ d(1−α‖β) = d(α‖1−β). This is correct.
- **Better bound.** The reverse direction also holds, N·D_{m,n} ≥ d(β‖1−α). The valid bound is N ≥ max of the two, which is stronger than the single-direction statement.
- **Condition.** It needs α + β < 1.
- **Sample size.** N counts conditional observations, i.e. replicate record values that exceed t. The number of replicates actually needed is N·Γ(n)/Γ(n,s), at least.
- **Sharpness.** The bound is a necessary condition and is typically loose. Chernoff information or Hellinger gives a sharper two-sided answer. Label it a lower bound and compare with a simulated exact test.

**U4.5: mathematically correct, operationally unsafe as written.**
- **What is right.** The total count N_t over R independent complete replicates is Poisson(R·s). Ĥ = D(N_t/R) is right, with D evaluated at s itself, not at −k ln of anything. D is decreasing, so the Garwood endpoints swap. Coverage is at least nominal.
- **What is missing.** Each replicate must be observed past s (finding B3). Real replicates do not exist for climate or insurance data. Also, the interval is just a Poisson interval for s relabelled, as the next section explains.

## 2. Findings by severity

### Blockers

**B1. For most use cases H(t) merely re-expresses F̄(t).**
Fix n, m, k. By A + B + C, H is a strictly monotone function of the single number F̄(t). Every interval for H is the interval for F̄(t) pushed through D. That covers the following:
- **U1.1, U2.1, U3.1, U4.5.** The Clopper–Pearson interval for p, or the Poisson interval for s, is the real result.
- **U4.2.** Inversion is a tautology (`recover_survival` already exists).
- **U4.4.** Proposition A demonstration is a four-line unit test, not a case study.
- **U3.2.** The isolines are the curves kΛ(t) = const. This is one 1-D function D(s) re-plotted.

The area-level questions (reliability proof load, design flood, retention) are answered by F̄(t) alone, so H adds only a unit change. H answers a question only when that question is "how many nats separate index n from index m beyond t". That is U4.1, U4.3, U1.2 and the dating use case below.
- **Suggestion:** triage the use cases into "H is the question" and "H is a relabel". Keep the first group as case studies and demote the second to a one-line table. Every report should print F̄(t), s and H together, so the reader sees that H adds no information beyond F̄(t). State this in the headline of the toolkit.

**B2. The ECOMOR mapping is wrong for fixed indices.**
- **What ECOMOR needs.** The retention is the (r+1)th largest claim at the end of the period, with a random claim count.
- **What the record process gives.** That value is the last (r+1)-record before the period ends, with random index R_N ≈ k ln(N/k). The retention law is a mixture over a random index, not the fixed-n law.
- **Where H lives.** Comparing "nth k-record" with "nth l-record" compares different calendar times. The treaty comparison is r versus r′ at the same N, which concerns order statistics X_{(N−r)}.
- **n = 1.** For n = 1 the k-versus-l measure is the data-free constant above.
- **Suggestion:** drop U3.1's k-versus-l comparison, or recast it explicitly on the end-of-period order statistic with a random-index mixture. The Danish fire data remain a fine dataset for a threshold/F̄(t) demonstration.

**B3. Records-only estimation needs an observation model.**
- **Censoring.** The Poisson count is exact only if each sequence is observed until its running k-th extreme passes level s. A fixed-length sequence truncates the process at S_N ≈ k ln(N/k). The truncated count biases ŝ downward and Ĥ upward when s approaches S_N.
- **Fix.** Use a stopping rule (observe until the process passes t), or a censored likelihood.
- **Replicates.** Replicate sequences exist only in experiments and simulation. Climate and insurance data have a single realization (R = 1, about 5 records for 100 annual maxima), where the interval is uselessly wide.
- **Suggestion:** specify the sampling scheme in U4.5, and restrict it to reliability and simulation use. Give a worked example for ln N destroyed specimens against a budget-matched binomial comparison. A rough variance sketch at equal specimens tested suggests that records-only costs a factor of about ln(1/p) in variance, but that is my estimate and needs checking.

### Major

**M1. Lower records are not covered by the proven machinery.** See the Proposition B verdict. U1.1 (strength at a proof load) is the first use case and relies on lower records.
- **Suggestion:** before building, state and numerically verify monotonicity of D̄ in u, and its range [ln(n/m) + m/n − 1, H_tot). Without it, the exact interval mapping fails for lower records.

**M2. U3.3 pooling has an exact, stronger replacement.**
- **Poisson memorylessness.** For the first k-record above t, kΛ(X) − s is exactly Exp(1) for every F and t. The j-th record above t is exactly Gamma(j) shifted by s. This is a distribution-free exact statement with no ε.
- **What H measures.** H(t) measures the gap caused by fixing the absolute index n, not the index counted from t. That is why it vanishes when s ≫ |n−m|.
- **Pinsker.** A small KL gives total variation below sqrt(ε/2). This bounds layer-price differences only for a **bounded** layer limit L, with error at most L·sqrt(ε/2). For unbounded XL tails it gives nothing.
- **Dependence.** Records are nested in time and not independent samples from F, so "pooling" them is not a POT pooling.
- **Suggestion:** replace the pooling rule with the exact memorylessness statement, citing Pinsker only for capped layers.

**M3. Two of the model-check use cases are classical and independent of H.**
- **U1.3 and U2.2.** Exponential-spacing tests and record-count tests against Σ k/i are the Foster–Stuart (1954) and Glick (1978) tradition, reviewed in Arnold, Balakrishnan and Nagaraja, *Records* (1998). Climate applications are Rahmstorf and Coumou (2011) and related work.
- **Power.** With a fitted Weibull the spacings need a parametric bootstrap, since the fitted parameters are not free of the data. With about ln N records per sequence, power is low.
- **Venice.** The Venice sea-level series has a clear trend. It is only a demonstration that the i.i.d. check rejects.
- **Suggestion:** present these as companion diagnostics and cite the literature, not as H applications.

**M4. Tail extrapolation by GPD or GEV adds nothing beyond ln F̄(t).** Since H depends on t only through s = kΛ(t), a GPD fit matters only through the extrapolated F̄(t), and there H ≈ (n−m)²/(2s²) is tiny. At non-extrapolated t, the empirical p̂ with the Clopper–Pearson interval is sufficient. A GEV/GPD parametric fit gives precision gains for p̂, which is a worthwhile but separate question: it is about estimating F̄(t), not about H.
- **Suggestion:** treat U2.3 (r-largest GEV) honestly as "better F̄ estimation", and measure the gain in the F̄(t) interval width, not in H.

**M5. Data and licensing traps.**
- **Ties.** Daily rainfall, discharge and claim amounts are rounded, so ties are real. Either add random tie-breaking or state that the record machinery does not apply. Rounded data also violate the continuity assumption of Proposition A.
- **Dependence and non-stationarity.** Daily data are autocorrelated. Annual maxima may have a trend. Inflation adjustment in the Danish data is part of its provenance.
- **Licensing.** CRAN packages are GPL for code, but datasets can carry their own provenance, and those licences must be read from each package's DESCRIPTION. Likely candidates:
  - Danish fire losses (in `evir`/`fitdistrplus`, originally Copenhagen Re via McNeil)
  - Venice (`ismev`, from Coles's book)
  - Fort Collins (`extRemes`, Colorado Climate Center)
- **Public-domain US government data.** NOAA GHCN-Daily and USGS are US government data and fine. USGS values may be provisional or revised. Fetch single stations, not the bulk archive, and record the access date and station IDs.
- **Reading `.rda`.** This needs R or `pyreadr`, which is outside the numpy/scipy/mpmath runtime. Convert once to CSV and commit small, licence-checked fixtures so tests run offline.

### Nits

- **N1.** Define "given both exceed t": two separate conditionings, not a joint one.
- **N2.** KL is asymmetric. State which direction H uses everywhere, since U4.3 depends on it.
- **N3.** The inversion and the estimator are undefined at the boundary cases. Document p̂ = 0 (s = ∞, H = 0) and p̂ = 1 (s = 0, H = H_tot).
- **N4.** Reuse more of what exists. `estimate_residual_kl`, `invert_D`, `recover_survival` and `FromScipy` already cover the estimator and the inversion. `scipy.stats.binomtest(...).proportion_ci(method='exact')`, the chi-square quantile (Garwood) and `scipy.stats.genextreme`, `genpareto` and `weibull_min` cover the interval and fitting needs. Only the r-largest GEV likelihood needs new code.
- **N5.** "About 90 % of a complete system" with package, CLI, tests and generated reports is far more than a reparametrization of one probability warrants.

## 3. Missing use cases and sharper questions

- **Record dating.** Given a single record value from a series with a lost start, which index does it have? Records are logarithmic in time, so index n corresponds to a time scale of about exp(n/k). The data discriminate n from m with exactly the power D_{n,m}(s) describes, so the answer is "within a factor of about e per index step, at best". This is the one place where H is the actual question, and U4.3 gets a real motivation from it.
- **Trend detection by record counts.** Power of the Σk/i test against a trend alternative, simulated, is a standard and useful question.
- **Test design with sequential stopping.** In record-breaking destructive tests, how long to continue before H(t) at the current operating point falls below ε, so further records carry no discriminating information?
- **Fisher information.** For reliability and Weibull parameters, compare designs by Fisher information about the shape parameter, not by H.

## 4. Simpler alternative

Replace four case studies and a full CLI by:
1. **A short reading guide** that states Proposition A and its consequences, with F̄(t) always co-reported.
2. **Two tools:** the record-count/i.i.d. diagnostic and the records-only exact interval with a design calculator, including the censoring rule.
3. **One or two case studies** where H is genuinely the question: record dating and U4.3, plus the budget-matched U1.2 comparison.
4. **A data demonstration** on one open dataset (NOAA or USGS), explicitly labelled as an F̄(t) analysis.

U4.4, U4.2 and U3.2 become unit tests or one figure.

## 5. The three changes I would make first

1. **Triage the use cases and mandate co-reporting of F̄(t).** Mark each use case as "H is the question" or "H is a relabel of F̄(t)" and cut or demote the second group. State the relabel fact in the toolkit's front matter.
2. **Fix the ECOMOR and k-versus-l framing and the records-only observation model.** Drop the n = 1 k-versus-l comparison and the fixed-index ECOMOR reading. In U4.5, specify the stopping or censoring rule and restrict it to settings with real replicates.
3. **Verify before building.** Numerically check monotonicity and range of D̄ for lower records, prove or test Corollary D, and test U4.3 in both KL directions against a simulated exact test. If any of these fails, U1.1, U4.3 and the lower-record estimator change shape.


---

## Comprehension Brainstormer

# Review of the residual-KL applications concept (Mode: BRAINSTORM)

I checked every mathematical claim by hand and wrote no code. Items marked "check" are my own derivations or inferences, not verified against the library.

## 1. Verdicts on the claims

**Section 2**

- **Density and Proposition A: correct.** With s = kΛ(x), the change of variables gives s ~ Gamma(n,1). KL is invariant under monotone reparametrisation, and the Γ(n) factors cancel in the truncated ratio. This gives the stated D_{n,m}(s), and the s = 0 limit gives H_tot = ln Γ(m) − ln Γ(n) + (n−m)ψ(n).
- **Proposition B: asymptotics check out.** I verified D ≈ (n−m)²/(2s²) and, for n=1, m=2, the closed form ln(1+s) − E ln(s+Z) with H_tot = γ. Strict monotonicity I did not prove. Require a numerical monotonicity test over a grid of (n,m,s) in the test suite.
- **Proposition A′: true but badly worded.** "The residual measure of lower records is the past measure D̄, and the past measure is D" is unparseable. By my derivation:
  - Lower-residual conditions the gamma to (0,u), which gives D̄(u).
  - Lower-past conditions to (u,∞), which gives D(u).
  - Upper-past gives D̄(s).
  - D̄ is *increasing*. By my calculation, D̄(0+) = ln(n/m) + m/n − 1 > 0 (a Beta(n,1) vs Beta(m,1) KL), not 0. So Corollary C needs its own domain statement for D̄: the range is [D̄(0+), H_tot), not [0, H_tot).
- **Corollary C and its condition number: correct.** κ = h/(k|D′|) is the relative condition number of F̄ with respect to h. D′(0+) = 0 for min(n,m) ≥ 2 holds because both hazards vanish at 0.
- **Corollary D: plausible.** The identity D = E_{X_n}[ρ(Y) − 1 − ln ρ(Y)] with ρ = λ_m/λ_n follows from writing the log-ratio through hazards. The bound then needs ρ(y) to be monotone towards 1. That is not automatic from likelihood-ratio ordering, so state it as a hypothesis or prove it. It also has no computational use, since D is available exactly.
- **The k-vs-l constant for n = 1 is correct.** The two laws are Exp(k) and Exp(l) on the Λ-scale, and memorylessness gives ln(k/l) + l/k − 1. The same argument shows the n-th k-vs-l measure also depends on F only through Λ(t).

**Section 3**

- **k-records as ordinary records of F̄^k: correct** (marginals match, and the transition (F̄(y)/F̄(x))^k gives the joint law).
  - kΛ(X_{n,k}) is a unit-rate Poisson process, the spacings are i.i.d. Exp(1), and N(t) ~ Poisson(kΛ(t)). All correct.
  - Caveat: the count is Poisson only if the sequence runs until the running kth largest exceeds t. For a fixed-length sequence the count is censored and biased low (see finding M2).
- **Probability k/i of a new k-record at observation i: correct** for i > k, independent across i, and valid only for continuous F (no ties). Expected count by time N is 1 + k(H_N − H_k) ≈ k ln(N/k) + 1.
- **"Destroys about ln N of N": right for k = 1 only.** In general it is about k ln(N/k) + 1.
- **Samaniego–Whitaker likelihood: index mismatch.**
  - The survivor factor should involve the *previous* record, [1−F(r_{i−1})]^{k_i−1} f(r_i), unless k_i is defined as survivors *after* record i.
  - It also needs the right-censored tail segment after the last record.
  - Using "k_i" collides with the record order k. Rename it (c_i).
- **ECOMOR link: wrong as stated.** See finding B2.

**Use cases**

- **U4.3: correct in form, conditionally.**
  - N·KL(P‖Q) ≥ d(α‖1−β) holds by tensorisation plus data processing. But D_{n,m} ≠ D_{m,n}, so the orientation must be explicit. The valid bound is N ≥ max{d(α‖1−β)/D_{n,m}, d(β‖1−α)/D_{m,n}}.
  - It is vacuous when α+β ≥ 1.
  - It is only a necessary N, and the loose bound is unnecessary here. The likelihood ratio is ∝ y^{n−m}, monotone, so the Neyman–Pearson test is a threshold test on Σ ln yᵢ. Exact power is computable by simulation or convolution.
  - "N independent observations" is undefined operationally: see finding M1.
- **U4.5: correct if three conditions hold.** The argument of D is s, so Ĥ = D(N_t/R) is right for upper records.
  - The Poisson total is Poisson(R·s) only for R independent sequences from the *same* F, each run to the stopping time.
  - D is decreasing, so interval endpoints swap.
  - N_t = 0 gives Ĥ = H_tot, which is the badly conditioned end.
  - For lower records the map is D̄ with the opposite monotonicity.
- **U3.3: the arithmetic is right but the inference is wrong.** See finding B3.

## 2. Findings, by severity

**B1 (Blocker): H(t) is a re-expression of F̄(t) in every estimation use case.**
- Given n, m, k, H = D(−k ln F̄(t)) is a known strictly monotone bijection. Proposition A and Corollary C are the same fact stated twice.
- U1.1, U2.1, U2.3 and U3.1's "H(t) at a retention" gain nothing over a CI for F̄(t). Mapping an exact interval through D adds no inferential content. Because D is flat for large s, H is a *worse* scale for precision: relative error on H blows up like s/(2k).
- Also, "cannot tell apart two parents with the same F̄(t)" is true only pointwise. The whole curve t ↦ H(t) identifies F̄ completely.
- Suggestion:
  - Make s = kΛ(t) = −ln P(X_{1,k} > t) the primary reported quantity. It is the expected number of k-records below t and the natural parameter of the Poisson record process.
  - Label each use case "re-expression" or "genuinely uses the interpretation". H is justified only where the question is *distinguishability of record indices*: U4.1, U4.3, U3.3, U3.2.
  - Reduce U4.4 to a unit test and one figure.

**B2 (Blocker): The ECOMOR identification is not valid.**
- ECOMOR's retention is the (r+1)th largest claim *within a treaty year* with a random claim count N_year. That is an order statistic X_{N−r:N}.
- The k-record value X_{n,k} is indexed by *record number* n, not by time. At a random time the running kth largest is X_{L,k}, with L the random record count. A fixed-(n,m) H does not describe the retention law.
- The k-record process also never resets, unlike a treaty year.
- The n = 1 k-vs-l measure is the constant ln(k/l) + l/k − 1, independent of F and t, so "compare treaties r vs r′" via n = 1 shows nothing.
- Suggestion: model ECOMOR directly. The Rényi representation gives r largest excesses over the (r+1)th in the Λ-scale as i.i.d.-exponential-type spacings. Premium is then a tail integral, with a GPD fit for F̄. Drop the k-record framing for U3.1 unless the treaty is redefined as cumulative.

**B3 (Blocker): Conditioning events in U3.3 (and the conditioning in U4.3) have negligible probability.**
- Residual laws are conditional on X_{n,k} > t and X_{m,k} > t. The probability is Γ(n,s)/Γ(n) ≈ e^{−s}s^{n−1}/Γ(n).
- The threshold for D < ε is s* ≈ |n−m|/√(2ε). For ε = 0.01 and gap 5, s* ≈ 35, so the event has probability about 10⁻¹³.
- The pooling rule is therefore arithmetically right but practically vacuous. It also must hold over all index pairs in the pool, because D grows like (n−m)², and in both KL directions (Pinsker for TV).
- Suggestion: report P(X_{n,k} > t) next to every H(t). Express U3.3 as a pooling radius in (s, index gap, ε), and add the numbers showing where it is non-vacuous.

**M1 (Major): U4.3 asks an artificial question.**
- In practice the record index is observed (you count records). "Tell index n from m from the value" is meaningful only for unlabeled values or blind attribution.
- Define the experiment: R independent replicate sequences, and only those with X_n > t retained, which is a random subset of size about R·Γ(n,s)/Γ(n). Total R needed is N divided by that probability.
- Suggestion: replace the bound by an exact Neyman–Pearson power table, and keep the KL bound only as a cross-check.

**M2 (Major): Replicate sequences and censoring in U1.2 and U4.5.**
- Public data almost never contains replicated record-breaking tests.
- Permuting one sample gives dependent pseudo-replicates, so the exact Poisson interval will not have its coverage. Simulation-based studies need independent seeds.
- Stations or specimens with different F have different s_j, so the total count is Poisson(Σ s_j), not Poisson(R·s). Pooling across stations is invalid.
- Fixed-length sequences censor the count unless P(Bin(N, F̄(t)) < k) is negligible. State the stopping rule. For U1.2, say whether the protocol has a stopping rule.
- Suggestion: add a "design validity" section and a simulation check of coverage under permutation and censoring.

**M3 (Major): Destructive-test physics and the k > 1 protocol.**
- "Load to the current minimum; survivors are not destroyed" ignores damage accumulation: survivors have been stressed. That breaks i.i.d. strength if survivors are reused or if the loading order is not randomised.
- The Samaniego–Whitaker protocol is k = 1. A k-record protocol (loading to the current kth-lowest break) needs an explicit definition and a reference. If none exists, say so.
- For k = 1, H collapses to D_{n,m}(−ln F(t)) and the k-dimension of U3.2 is trivial.
- The natural design metrics are in s, not H:
  - expected destroyed ≈ k ln(N/k) + 1,
  - Fisher information per destroyed specimen for records-only vs full-sample, using Var(ŝ) = s/R vs k²(1−p)/(RNp).
  - Compare these directly.

**M4 (Major): U1.3 and U2.2 are not distribution-free as written.**
- The Σ k/i record-count test is distribution-free (continuous F) but has little power. For annual maxima with N ≈ 60–100 and k = 1, the expected count is about 5, so it cannot detect realistic trends. Foster–Stuart-type alternatives are better, and k-records raise the count.
- Gamma-spacing checks need F known. With a fitted Weibull the exponential test needs parametric-bootstrap calibration; Kolmogorov–Smirnov with plug-in parameters is invalid.
- Suggestion: include a power study, calibrate by parametric bootstrap, and disclose the number of records per sequence (about 5–10) so that the readers see the weakness.

**M5 (Major): Climate use cases.**
- Annual maxima are not i.i.d. under trend, regulation or urbanisation.
- Daily flows are serially dependent.
- GHCN values are rounded to tenths (ties), so the k/i law does not apply.
- Venice (r-largest per year): the r largest within a year are block order statistics and *not* a k-record process. U2.3's "gain in precision from r > 1" is the generic r-largest-GEV result (Smith 1986) for F̄. H adds nothing.
- Suggestion: replace U2.1/U2.3 H-estimation by the record-count and Poisson-intensity question under trend, which is where record theory is genuinely informative. Handle ties explicitly (detect, break or stop).

**M6 (Major): Ambiguity of "residual"/"past"/D/D̄ and asymmetry.**
- Define a 2×2 table: {upper, lower} × {residual, past} ↔ {D, D̄}, each with its argument (s or u) and monotonicity.
- D_{n,m} ≠ D_{m,n}. The API should use explicit names (e.g. `n_true`, `m_alt`) or return both.
- The existing estimator is stated for upper records; the lower-record versions (D_past, monotone the other way) need their own CP-mapped intervals.

**M7 (Major): U4.1 is circular.**
- n, m, k are arbitrary labels, so "choose them for a target information level" has no objective.
- Suggestion: say what is being decided. For example, choose k (number retained/ECOMOR r) so that indices become exchangeable above t, or so that they remain distinguishable. Otherwise drop it.

**M8 (Major): Data and licence traps.**
- NOAA GHCN-Daily and USGS NWIS: US-government sources, citation requested, but they need a network grant. USGS also flags provider-restricted stations.
- Fort Collins (extRemes), Venice (ismev/evd) and Danish fire (evir/QRM/fitdistrplus) come from CRAN packages under GPL. The package licence does not necessarily cover the original data provenance (the Danish losses came from a reinsurer, McNeil 1997). Record the original source and its terms, not just the package.
- The Danish data has many tied values.
- Tests must run offline. Commit only tiny, redistributable fixtures or synthetic equivalents; keep the real-data paths behind a flag that fails with a clear message.

**N1 (Nit): Symbol collisions.** The index n vs sample size N; m vs the survivor counts; k (record order) vs k_i. Add a notation table.

**N2 (Nit): Accuracy claim.** D is a difference of two logarithmic terms that cancels to O(1/s²). Relative accuracy of 10⁻¹² probably degrades for s ≳ 10³ (roughly s²·ε). Test against mpmath in the large-s regime and document the valid range.

**N3 (Nit): Exact intervals.** Clopper–Pearson at one t has coverage ≥ nominal but is not simultaneous over t, so curves with bands need a different construction (e.g. DKW or Poisson-process bands).

**N4 (Nit): Edge-case behaviour.**
- n = m must raise an error (H ≡ 0).
- p̂ = 0 gives Ĥ = 0 with a finite upper limit.
- p̂ = 1 gives H_tot at the badly conditioned end (min(n,m) ≥ 2).
- Inverting a reported H of low precision should warn using κ.

**N5 (Nit): Scope.** "About 90 % of a complete system" is not an acceptance criterion. Replace it with a checklist (CLI subcommands, test types, report artifacts). With 1.5 GiB per process, keep mpmath out of bootstrap inner loops; use scipy `gammaincc` with an interpolated D table.

**Missing or sharper use cases**
- Record-count trend detection with a power analysis (k-records increase power).
- Records-only vs full-sample Fisher-information efficiency (in s).
- ECOMOR via the Rényi spacing representation.
- A disclosure case: a published H(t) reveals F̄(t) exactly (Corollary C), and its precision loss is quantified by κ.

## 3. The three changes I would make first

1. **Reframe around s.** Add one sentence to the anchored hypothesis: "H(t) is a known monotone relabelling of F̄(t) given (n, m, k); it carries exactly the information in F̄(t)." Put s = kΛ(t) = −ln P(X_{1,k} > t) first in every report and CLI output. Tag each use case as "re-expression" or "uses the index-distinguishability meaning", and drop or demote the re-expression ones (U2.3, U3.1's H(t), U4.4).
2. **Repair the ECOMOR and replicate-sequence foundations.** Replace the ECOMOR k-record identification with the actual treaty-year order-statistic model. State the stopping rule, the independence requirement and the same-F requirement for the record-count interval, and add simulation checks of coverage under permutation and censoring.
3. **Fix U4.3 and U3.3 so they ask real questions.** Give orientation-explicit exact Neyman–Pearson power computed over the retained subset, and report P(X_{n,k} > t) beside every H and every pooling threshold. In the same pass, add the D/D̄ × upper/lower table, with the domain of D̄ stated.


---

## Implementation Readiness Brainstormer

# Implementation Readiness Brainstorm Report: residual KL of k-records, applications toolkit

All checks below are analytic. I did not run the library. I did spot-check the n=2, m=1 asymptotics of D by hand and they match the documented c₂ and c₃.

## 1. Verdicts on the claims

**Section 3, record process facts**
- **k-record values equal ordinary records of 1 − F̄^k: correct** as a statement about values. The densities match, and k-records form a Markov chain with the same transition law. The record times are not those of an ordinary record sequence from 1 − F̄^k: the probability of a new record at i is k/i, not 1/i. Say so explicitly, because readers will conflate them.
- **kΛ(X_{n,k}) is a unit-rate Poisson process, with i.i.d. Exp(1) spacings and N(t) ~ Poisson(s(t)): correct.** Sanity check: P(N(t) = 0) = e^{−s} = F̄(t)^k, which is P(min of the first k exceeds t).
- **New k-record at observation i has probability k/i, independent for i > k: correct** for continuous F. The first record is at i = k (T₁ = k), so the count is 1 + Σ_{i>k} k/i ≈ k ln(N/k) + k, not Σ k/i alone.
- **"Distribution-free":** this holds for the count and the record times only. The gamma spacings kΛ(X_n) − kΛ(X_{n−1}) need F, so they are **not** distribution-free. U2.2 conflates the two.
- **Record-breaking likelihood Π f(r_i)[1 − F(r_i)]^{k_i−1}:** this is correct only for one indexing of k_i. A survivor of a lower-record test was screened at the previous record level, so its factor is [1 − F(r_{i−1})]. Fix the convention in the design and test it against a simulated likelihood.
- **One sequence cannot give consistent nonparametric estimation outside the extreme tail:** correct.

**Section 2, measure facts**
- **Proposition A (H = D_{n,m}(s), s = −k ln F̄(t)): correct.**
  - KL is invariant under the monotone map x ↦ kΛ(x).
  - The truncated-gamma KL formula follows from E ln u under the truncation.
  - It holds for any continuous F.
- **Proposition B: consistent.**
  - H_tot is the untruncated gamma KL.
  - The derivative identity D′ = h_n[D − (r − 1 − ln r)] makes strict monotonicity equivalent to Corollary D.
  - D ~ d²/(2s²) matches my hand expansion.
  - I did not prove Corollary D for all n ≠ m. Add a property test on a dense (n, m, s) grid.
- **Corollary C: correct**, but note what κ measures. κ = h/(k|D′|) is the condition number of ln F̄ with respect to relative error in h. It is the inversion that is ill-conditioned near s = 0. The forward map is merely flat there.
- **Lemma 4.2 for n = 1: correct.** Exp(k) against Exp(l) after memoryless truncation gives ln(k/l) + l/k − 1.
- **Proposition A′:** the algebra is correct, but the library's t-scale functions are upper-record only. Lower-record measures need the toolkit to call `D` and `D_past` directly with u = −k ln F(t) (or reflect the parent). Also confirm that D̄(s) is monotone before relying on "exact interval by monotone mapping". The docs state monotonicity only for D, not D̄.
- **Clopper–Pearson mapped through the increasing map p ↦ D(−k ln p): valid.** Beware that the interval for H is narrow whenever s is near 0 and n, m ≥ 2, because D is flat there. Coverage is fine, but a narrow H interval does not mean F̄ is well known.

**U4.3 (N ≥ d(α‖1−β)/D_{n,m}(s)): correct as a necessary condition, but incomplete.**
- With P the index-n law, A the "accept P" region, P^N(A) = 1 − α and Q^N(A) = β, data processing gives N·KL(P‖Q) ≥ d(1−α‖β) = d(α‖1−β). The symmetry of d makes this correct.
- It is one-sided. The same argument under Q gives N ≥ d(β‖1−α)/D_{m,n}(s), and a test must satisfy both, so state the maximum. D is asymmetric.
- It is a lower bound only. It is within a modest constant of Stein's ln(1/β)/D for small errors (d ≈ 2.65 nats at α = β = 0.05, against ln 20 ≈ 3.0).
- "N independent observations" are draws from the residual law of the nth record. A replicate sequence gives one nth record, and it exceeds t only with probability Γ(n, s)/Γ(n). The cost is therefore N_total ≈ N / that probability, so say so in the statement.
- It answers "can I tell index n from m", and no use case needs that when the index is observed. See finding 6.

**U4.5 (Ĥ = D(N_t/R), exact Poisson interval): correct under two conditions the concept does not state.**
- Each of the R sequences must be run until the running k-th largest exceeds t, which takes about k/F̄(t) observations. A sequence cut at a fixed length N_seq censors the count and biases it low.
- The R sequences must be independent. See finding 3.
- D is decreasing in s, so the interval endpoints swap. Ĥ = D(ŝ) is a plug-in estimator, biased at order 1/R.

## 2. Does H(t) help, or does it re-express F̄(t)?

By Proposition A and Corollary C, for fixed (n, m, k), H(t) = φ(F̄(t)) with φ strictly monotone. Any estimator, interval, sample size or test about H(t) at a given t is a binomial or Poisson problem about F̄(t) or s, in other units. H earns its place only where the question is about distinguishing record indices, orders k and l, or truncation depth. That is, only where the answer is a function of s alone. The honest summary is that s = kΛ(t) is the useful object: the expected number of k-records at or below t, a distribution-free depth coordinate. H is D_{n,m} evaluated at that depth.

| Use case | Verdict |
|---|---|
| U1.1 | Re-expression. Report p̂ with Clopper–Pearson. H is an optional unit change. |
| U1.2 | H irrelevant. The real question is the precision of F(t) per specimen destroyed and per specimen loaded. Keep it, drop H. |
| U1.3 | H irrelevant, and spacing-based checks have low power with about ln N records. For Weibull, X^c spacings are i.i.d. exponential, so this reduces to a classical exponentiality test. |
| U2.1 | Re-expression. The engineering quantity is the return level. |
| U2.2 | The count test is valuable. The "gamma spacings" part is not distribution-free. |
| U2.3 | Precision gain from r > 1 is classical (Smith 1986, Tawn 1988). H adds a delta-method rescaling, nothing more. |
| U3.1 | Mis-modelled. See finding 2. |
| U3.2 | Trivial: isolines of s = const mean F̄(t)^k = const. A figure, not a case study. |
| U3.3 | Genuinely H-native, but see finding 5. |
| U4.1 | Trivial inversion with no stated objective. |
| U4.2 | Inversion plus a quantile interval. The H-specific content is only the conditioning warning. |
| U4.3 | H-native, but with no use case. |
| U4.4 | A unit test and a documentation example, not a case study. |
| U4.5 | H-native, and the best statistical object here, under the conditions above. |

## 3. Findings

### Blocker

**1. No use case where H does work F̄ does not.**
Proposition A is the hypothesis, but the use-case list does not draw its consequence. As written, four case studies would show that H is a relabelling of exceedance probability.
- Suggestion: restructure around s.
  - Make a "record-depth" layer the core: s, expected record count, and master curves D_{n,m}(s) with closed-form thresholds s_ε ≈ |n − m|/√(2ε), plus first-order corrections.
  - Label each use case "H-native" or "F̄ in disguise". Ship the disguised ones as short recipes, and put the case-study effort where H is native.
  - The "what it cannot do" section should lead with: H is blind to tail shape at fixed F̄(t).

**2. U3.1 mis-models ECOMOR.**
- The retention is the (r+1)th largest claim at year end. That is the current value of the running (r+1)th largest, which is the latest (r+1)-record. Its index is random, about k ln(N/k) + 1, and depends on the data. The fixed-index laws f_{n,k} are the wrong objects.
- Under a Poisson claim count with mean λ, the exact representation is simple. P(X_{(j)} > x) = P(Poisson(λF̄(x)) ≥ j), so λF̄(X_{(j)}) ~ Gamma(j, 1) exactly.
- The comparison of treaties r and r′ beyond t is therefore a truncated gamma KL in the variable λF̄. It is D̄_{r+1,r′+1}(λF̄(t)) via `D_past`, with no record machinery. The k-versus-l measure is the wrong tool here.
- Danish fire losses are about 2,167 claims over 11 years, roughly 200 per year, so the Poisson-year model is directly usable.
- Suggestion: rebuild U3.1 on this representation. Use it as a test oracle: for exponential claims the ECOMOR payout Σ_{i≤r}(X_{(i)} − X_{(r+1)}) is exactly Gamma(r) (Kremer 1982). Drop the k-versus-l framing for ECOMOR, or restate it for r versus r′ on the λF̄ scale.

**3. Replicate sequences are not available from real data.**
U4.5, and U1.2 and U1.1 in their record-only variants, need R independent record sequences. Public data are single full samples. Permuting one sample gives dependent replicates, so the Poisson interval has no coverage guarantee.
- Suggestion: make record-only studies simulation-based, with a coverage experiment (on the order of 10⁴ replications) on known parents. Use real data only for full-sample estimation, labelled as such.
- If you do permute, use a permutation distribution of the count as a calibrated test (N_t from permutations of one fixed sample is a valid null reference for the i.i.d. hypothesis). Do not use it as a Poisson interval.
- State the stopping rule (run until the kth exceedance of t) in the library docs for the estimator.

### Major

**4. U2.2 gamma spacings are not distribution-free.**
Fitting F from the data and then testing spacings needs adjusted critical values (a parametric bootstrap).
- Suggestion: split U2.2 into (a) the distribution-free record-count and record-time test, and (b) a bootstrap-calibrated spacing test.
- With N = 100 annual maxima and k = 1 there are about 5 records, so power is poor. Add power curves against a linear trend, and cite the climate record-statistics literature (Foster–Stuart, Glick, Benestad, Wergen–Krug). This record-count trend test is the strongest missing area-2 use case.

**5. U3.3 pooling conflates record indices with layer claims.**
- An excess-of-loss layer is priced from all claims above t, not from the sparse record subsample. Showing that residual laws of record indices n and m agree beyond t says the record process is memoryless in kΛ-scale. That is the same fact behind peaks-over-threshold and Pickands–Balkema–de Haan.
- Suggestion: reframe U3.3 as a threshold-stability diagnostic for the record process, or drop the layer-pricing language. The ε–threshold has a near-closed form, so show the closed form against the exact D.

**6. U4.3 and U4.1 lack an application.**
Telling index n from index m matters only for unlabelled record values from sequences of unknown stage. Sharper questions:
- How many replicate sequences are needed to detect a trend or change-point from records?
- How many replicates are needed to separate k from l, such as ECOMOR treaties r and r′?
- Suggestion: state U4.3 as a two-sided bound with the exceedance-probability factor included. Tie it to one of these questions.

**7. U1.2 has the wrong comparator.**
Comparing against "testing every specimen" ignores the real alternatives: a proof-load test at t (binomial, destroying about M·F(t)) and staircase designs such as Bruceton or Dixon–Mood.
- At equal destroyed specimens, records-only gives the relative standard error of ln p about ln(1/p)/√(destroyed), against about 1/√(destroyed) for a proof test at t. That is a factor ln(1/p) worse. Records-only wins only when destruction is the dominant cost and t is not fixed in advance. Check this carefully in the case study.
- The time between records has infinite mean (P(wait > j) ≈ 1/j). The cost is loading, not destroying: about k/F(t) loadings per sequence.
- Survivors loaded to record levels may be damaged, so the iid assumption can fail physically.
- Suggestion: the design study should report destroyed count, loaded count, and wall-clock cost, against these comparators.

**8. Data and licensing traps.**
- Ties break continuity. Danish losses (in millions of DKK, left-truncated at 1 million), daily precipitation at 0.01 inch resolution, and USGS discharge are heavily rounded. Declare strict or weak records, report the number of ties, and run a jitter sensitivity analysis.
- Venice sea levels (51 years, strongly trending) will fail the i.i.d. check. Present that as a feature (the test working), not an error.
- GPL data packages: `extRemes` (Fort Collins), `ismev` (Venice), `evir` and `fitdistrplus` (Danish). Do not vendor them into a differently licensed library. Download at run time with checksums, and have tests use synthetic fixtures. Check each package's current CRAN status before depending on it (I cannot confirm `evir`'s status from here).
- GHCN-Daily and USGS NWIS are US federal data, but they are on hosts outside CRAN and PyPI and need a network grant. USGS provisional values get revised. Gauges change and rivers are regulated, so stationarity is doubtful.
- Area 1 has no confirmed public fibre- or specimen-strength dataset. This is the largest data risk. I cannot confirm from here which CRAN or PyPI packages ship one. Plan for a published table or a clearly labelled simulation.
- Reading `.rda` files without R needs `pyreadr` or `rdata`. Note this as a dependency beyond numpy, scipy and mpmath.

### Minor and nits

**9. Gaps in the library for the toolkit.**
- Lower-record measures need wrappers (Proposition A′).
- Check D̄ monotonicity numerically before using it as an interval map.
- For R-sequence simulation the toolkit needs a vectorised float path. The mp backend is milliseconds per value and cannot drive 10⁴ replications.
- The float and mp results are documented as agreeing to about 10⁻¹². Add a cross-check test at the toolkit level for any new combination of functions.

**10. Memory and compute.** 1.5 GiB per process and 8 cores shared is fine for the above, but parallel bootstraps should use chunked arrays.

**11. U4.4 and U3.2 as standalone case studies** are too thin. Put them in the "limits" chapter.

**12. Record count formula.** Use 1 + Σ_{i>k} k/i, not Σ k/i.

**13. U4.2 quantile interval.** Distribution-free order-statistic intervals need N ≳ 1/F̄(t*) and become unbounded above beyond the sample range. State that for the large-s regime.

## 4. Three changes I would make first

1. **Rebuild the concept around s.** Make the core deliverable the record-depth coordinate and the master curves D_{n,m}(s), with a clear split between H-native and F̄-in-disguise use cases (finding 1). Cut or fold the disguised ones into short recipes.
2. **Replace U3.1 with the Poisson-gamma model of ECOMOR on the λF̄ scale**, validated against the exponential-claims Gamma(r) oracle (finding 2).
3. **Fix the data-generating protocol for record experiments.** Specify the stopping rule, require independent replicates, handle ties, make record-only studies simulation-based with coverage tests, and add the record-count trend test with power curves (findings 3, 4, 8). Check D̄ monotonicity and the two-sided U4.3 bound in the same pass.


---

## Structural Brainstormer

# Structural Brainstormer report: residual KL measure of k-records (BRAINSTORM mode)

I did no computation. All checks below are by derivation from the input text. I did not read the library or its API reference beyond what the input quotes.

## 1. Verdicts on the claims

**Section 3 (record processes)**
- **Same joint law as ordinary records of survival F̄^k.** Correct for the record *values*, not the record times. The marginal density matches: with G = F̄^k, Λ_G = kΛ and g = kF̄^{k−1}f, so the density is k^n Λ^{n−1} F̄^{k−1} f / Γ(n).
- **(a) Spacings of kΛ(X_{n,k}) are i.i.d. Exp(1).** Correct. The first point kΛ(X_{1,k}) is also Exp(1), because X_{1,k} is the minimum of k observations. So the spacings are Exp(1) from zero.
- **(b) N(t) is Poisson with mean s(t) = kΛ(t).** Correct. N(t) includes the initial record X_{1,k}. It is a *complete* count only if the sequence is observed until the running k-th largest exceeds t (see U4.5).
- **Observation i produces a k-record with probability k/i, independently.** Correct for i > k, given exchangeability and no ties. The total count up to N is 1 + Σ_{i>k} k/i. The input's "Σ k/i" omits the start-up "1" and the lower limit i = k+1. This is a nit, but it will cause off-by-one test failures.
- **"Records-only testing destroys about ln N specimens."** Correct only for k = 1. In general it is about 1 + k ln(N/k).

**Section 2 (facts about the measure)**
- **Proposition A.** Correct. The residual laws of kΛ(X_{n,k}) are Gamma(n,1) and Gamma(m,1) truncated at s, and KL is invariant under the monotone map x ↦ kΛ(x). The ratio of the truncated densities is x^{n−m}Γ(m,s)/Γ(n,s), which gives exactly the stated formula (no extra Γ(m)/Γ(n) term). Its s = 0 limit matches H_tot.
- **Proposition A′.** Consistent, but the direction matters, and Proposition B is stated only for the upper case. For lower records, the residual measure is the doubly-bounded D̄ on (0,u). As u → 0, D̄ tends to a non-zero constant, ln(n/m) − 1 + m/n. It does not vanish. D̄ is not "D with another argument". I have not verified that D̄ is monotone in u. Treat it as a property test, not an assumption.
- **Proposition B, large-s asymptotics.** Verified. Gamma hazards are about 1 − (n−1)/s, so ρ ≈ 1 + (n−m)/s and D ≈ (n−m)²/(2s²). Strict monotonicity I did not prove; make it a property test.
- **Corollary C.** Correct as an algebraic statement. In relative terms, inversion is benign in the tail: s ≈ |n−m|/√(2H), so the relative error in s is half the relative error in H. It is poorly conditioned only for H near H_tot, which is the bulk, where nobody wants it.
- **Corollary D.** Plausible. It is exact for exponential residuals and leading-order tight at large s (both sides ≈ (n−m)²/(2s²)). I did not prove it for all s.
- **k-versus-l measure for n = 1.** Correct. The residual hazards are kλ and lλ, which are proportional, so in the Λ scale the residual laws are memoryless Exp(k) and Exp(l). The result is the constant ln(k/l) + l/k − 1, independent of F, t and the data.
- **Exact interval via Clopper–Pearson.** Correct. The map is monotone, so coverage is at least nominal, but only for a *pre-specified* t and independent observations.

**U4.3 (sample-size lower bound).** The inequality is a valid necessary condition, with caveats.
- The data-processing bound is N·D ≥ d(1−α‖β). Since d(a‖b) = d(1−a‖1−b), this equals d(α‖1−β).
- It is informative only when α + β < 1.
- Both directions D_{n,m} and D_{m,n} are valid, so take the maximum.
- It is a lower bound for known F, and hence also for unknown F (known F makes testing easier). It is not a sample-size rule. It is asymptotically tight only in the Chernoff–Stein sense.
- "Independent observations" must be *draws from the conditional law given > t*. Replicate sequences give unconditional draws, and discarding those below t costs a factor 1/Γ̄_n(s)/Γ(n). The counts of retained draws are themselves informative about n versus m, so the bound is not the right one for any realistic design.
- Practical question: record indices are *observed* (you count records), so "tell n from m" is not a real inference problem. See finding M5.

**U4.5 (records-only interval).** Correct when the count is complete. Over R replicate sequences, N_t ~ Poisson(Rs), so ŝ = N_t/R and Ĥ = D(ŝ), with the Garwood interval mapped through the decreasing D (endpoints swap). It also handles N_t = 0 gracefully, since D(0) = H_tot is finite. The caveats are finding M3.

## 2. Findings, ordered by severity

### Blocker

**B1. For most use cases, H(t) merely re-expresses F̄(t).**
By Propositions A and C, H(t) = D(−k ln F̄(t)) is a bijection of F̄(t) for fixed (n, m, k). Every interval, estimate or test for H is the corresponding one for F̄(t), mapped through D. A hydrologist's "design threshold t" is a return-period question. At the T-year level, s = k ln T and H = D(k ln T) is fully known with no data at all. Re-expression cases:
- U1.1, U2.1, U2.3: estimation of F̄(t), perhaps with a precision gain.
- U3.2: the isolines are the level sets of kΛ(t), which is a one-line plot.
- U4.2, U4.4: Proposition C, Proposition A.
- U4.5: Poisson-rate estimation of s.

The case studies would present known tail-probability inference as new findings.

*Suggestion:* add a gate for every use case: "State a question whose answer is a function of H that is not already an answer about F̄(t)". Use cases that fail the gate are labelled "estimation of F̄(t) in the H scale" and shortened to a worked example. Cases that pass are those about *discriminating record laws* or *information remaining above t*: U3.3, U4.1, U4.3, the k-versus-l measure, and the s-axis interpretation. Give the documentation the single sentence "H(t) is a decreasing function of the expected number of k-records already below t". That is the honest content of the measure.

**B2. U3 ties ECOMOR to the wrong object.**
The ECOMOR retention is the (r+1)-th largest claim *at the end of a fixed period*. That is the running (r+1)-th largest *evaluated at that time*, and equals X_{J,k} with J the *random* number of records so far. Its law is an order-statistic law (X_{N−r:N} with random N), not the law of X_{n,k} for fixed n. So H between X_{n,k} and X_{m,k} does not describe any treaty quantity. Using the k-versus-l measure at n = 1 gives the constant ln(k/l) + l/k − 1, which is a pure function of the two treaty parameters and contains no information about the Danish data.

*Suggestion:* either (i) reframe U3 as "k-records of the claim stream as a *monitoring* device", or (ii) compute the treaty comparison on the actual retention laws (order statistics with Poisson counts) and drop the claim that H describes it. Run the n ≥ 2 versions of the k-versus-l measure only if a concrete decision depends on them.

### Major

**M1. U3.3 pooling rule is self-defeating.**
D < ε needs s ≳ |n−m|/√(2ε). For adjacent indices and ε = 0.01 that is s ≈ 7 (F̄ ≈ 10⁻³ at k = 1). For indices 10 apart it is s ≈ 70 (F̄ ≈ 10⁻³⁰ at k = 1, about 10⁻⁶ at k = 5). Also, pooling record indices in a layer above t is an inferior way to estimate the excess distribution: peaks-over-threshold on all exceedances uses N·F̄(t) points, whereas records supply about k ln N points.
*Suggestion:* recast as "how far into the tail does the Poisson/Exp(1) regime hold in the s scale", with a table of s* versus ε, and drop the "layer pricing" language.

**M2. U1.1 / U1.2 use lower records, but the monotone mapping and the stated estimator are for upper records.**
For lower records the count is of records *at or above* t, with mean −k ln F(t), and the relevant function is D̄. The existing `estimate_residual_kl` is documented for the upper case (p̂ = #{x > t}/N).
*Suggestion:* before design, confirm D̄'s monotonicity, its u → 0 limit and the direction of the interval mapping, and either add a lower-record estimator in the toolkit (not the library) or run strength data through the reflection x ↦ −x, stated explicitly.

**M3. U4.5 completeness and efficiency.**
(i) Each replicate sequence must run until the running k-th largest exceeds t. Otherwise the count is censored and the Poisson interval is not valid. (ii) The expected cost per replicate is about k/F̄(t) observations, which can be enormous for small F̄(t). (iii) At equal total observations, the full-sample estimator has variance about k(1−p)/R versus k·ln(1/p)/R for records only. So the records-only estimator is worse by a factor ln(1/p)/(1−p), and the case study must say so. (iv) The Samaniego–Whitaker survivor counts (k_i) carry additional information that U4.5 discards.
*Suggestion:* state the stopping rule, provide a Monte Carlo coverage check with and without censoring, and report the efficiency ratio against p̂.

**M4. U2 data traps (dependence, ties, stationarity).**
- Daily data are serially dependent and seasonal, ties arise from rounding (0.1 mm, whole °F), and precipitation has a mass at zero. All break continuity and independence of the k/i law. Weak versus strict record conventions change counts.
- Annual maxima of a warming climate are not identically distributed. Record counts are a *trend detector*, and U2.2 should be a first-class use case, not a pre-check: excess upper records in the observed Σ k/i is the classical climate signature. Add the variance Σ (k/i)(1 − k/i) and note that independence is needed for the variance, not just the mean.
- Venice: the dataset is an r-largest-per-year set with trend and storm clustering. The within-year r (block size) and the across-year k are different parameters. U2.3 conflates them.
- Licences: NOAA and USGS data are US-government open data. The Fort Collins and Venice datasets are most readily obtained from CRAN packages (extRemes, ismev), which are GPL. Bundling them as test fixtures inside a package with a different licence is a licence-compatibility question. Fetching them at test time breaks the "tests run offline" constraint.
- Danish fire losses: claims are reported only above a 1 M DKK threshold (so F̄ is conditional), have simultaneous claims from single events (record order ambiguous), and are inflation-adjusted to one year (the adjustment is itself an assumption).

*Suggestion:* a data card per data set (source, access method, licence, size, checksum, known violations). Offline tests use tiny synthetic fixtures. Real data are fetched by an optional script and never bundled unless the licence is verified.

**M5. U4.3 and U4.1 pose an artificial problem.**
Record indices are labelled by occurrence, so "distinguish n from m" is never an inference task. Where the measure *could* matter is "how many replicate sequences are needed to detect departure from the assumed F̄(t) (or a trend) from the record process", for which the Poisson rate and its Fisher information R/s are the right tools.
*Suggestion:* keep U4.3 as a bound with the conditional-sampling assumption stated. Replace U4.1 with "choose the (t, k) operating point that keeps s in a target range", which is a trivial calculation. Do not build a design module around it.

**M6. U4.2 distribution-free interval fails exactly where the tool is wanted.**
The threshold t* is a quantile at exceedance level exp(−s*/k). For small H, s* is large (H = 0.001, n−m = 1 gives s ≈ 22, F̄ ≈ 3·10⁻¹⁰ at k = 1), far beyond any sample range, and the order-statistic interval does not exist.
*Suggestion:* the module must return "no distribution-free interval available" when N·exceedance < about 1/α, and optionally offer a GPD-tail interval labelled as model-based.

**M7. Architecture and dependency coupling.**
The library has numpy, scipy and mpmath as runtime dependencies. A toolkit that includes data fetchers (NOAA, USGS, CRAN), plotting, report generation and a CLI inside the same distribution would pull in pandas/requests/matplotlib and licence-bearing data, and every change to a data host becomes a library release.
*Maintainability requirement:* one-way dependency (the toolkit imports the library, never the reverse), a separate optional extra or separate distribution for data access and reporting, and a pure-numerical core (record counts, Poisson/Garwood intervals, exponentialisation, D wrappers) with no I/O. Pin the library API surface actually used (the list in `docs/api.md`) in a contract test, since "must not be changed in the design phase" means any later change would silently break the toolkit.

### Nit

- **N1.** U1.3: the Exp(1)-spacing test with estimated Weibull parameters is not distribution-free, so the null distribution needs a parametric bootstrap. A single sequence has about ln N points, so power is tiny. Use replicate sequences.
- **N2.** U3.2: the isolines are k·Λ(t) = const, which is trivial. A single figure in the documentation is enough.
- **N3.** U4.4 is a property test, not a use case. Put it in the test suite (three families matched at F̄(t), compare H to tolerance) and cite it in documentation.
- **N4.** The "about 90 % of a complete system" target is not measurable. Replace it with a checklist (package, CLI, tests, generated reports).
- **N5.** Simulate record sequences from the unit Poisson process (cumulative Exp(1) spacings mapped through F̄^{-1}(exp(−s/k))) instead of raw i.i.d. streams. This is O(records) rather than O(N), which matters for the 1.5 GiB limit and for coverage studies at tiny F̄(t). Use `SeedSequence` spawning for reproducible parallel runs on shared cores.
- **N6.** The intervals are conditional on t fixed in advance. Choosing t from the data (an empirical quantile, say) voids the coverage guarantee, and this should be stated in each case study.

## 3. The three changes I would make first

1. **Add the "not-just-F̄" gate (B1) and cut the portfolio accordingly.** Keep the four areas only where a use case passes the gate. Present the rest as a single re-expression table ("question → F̄(t) answer → H answer"). Lead the documentation with "H(t) = D(expected number of k-records below t)", plus the return-period collapse H(t_T) = D(k ln T). This protects the toolkit's stated goal of saying plainly what the measure cannot do.
2. **Fix or drop the ECOMOR link (B2).** Decide whether area 3 is about *records as a monitoring process* or about *treaty retention laws*. In the second case, use the correct order-statistic laws, and do not claim H describes them.
3. **Settle the lower-record and observation-scheme conventions before any code (M2, M3, M4).** Specify: direction of counts for lower records, a verified D̄ with its u → 0 limit, the stopping rule for complete record counts, tie and dependence handling, and a data card per source. Split the numerical core from the data and reporting layer (M7) so the licence and network issues cannot leak into the library.


---

## Inventive Catalyst Brainstormer

# Inventive Catalyst Brainstormer: review of the k-record residual KL applications concept

The concept contains one real invariant and several false compromises. The invariant is Proposition A. By the persona's own rules it is an immutable bound, not a contradiction to engineer away. The false compromises are elsewhere: in the test designs, the records-only estimators and the insurance framing.

## 1. Verdicts on the claims

### Section 3: record processes

**Equivalence with ordinary records of F̄^k, and the unit-rate Poisson process of kΛ(X_{n,k}): correct for continuous F.**
- The first point kΛ(X_{1,k}) is Exp(1), because X_{1,k} is the minimum of the first k observations and has survival F̄^k.
- Consequence (a), i.i.d. Exp(1) spacings with the first spacing taken from 0: correct.
- Consequence (b), N(t) ~ Poisson(kΛ(t)): correct only for an unbounded sequence, or one observed until the k-record process passes t. With a finite series the count is right-censored. This matters for U2.1 and U4.5 (see below).

**Probability k/i of a new k-record at observation i > k, independent across i: correct (continuous i.i.d.).**
- The k-th observation always creates the first k-record value.
- The expected count among N observations is therefore 1 + Σ_{i=k+1}^{N} k/i, not Σ k/i as written in U2.2.
- The exact null distribution is Poisson-binomial with variance Σ (k/i)(1 − k/i).
- "Distribution-free" holds only with no ties. Rounded station data have ties.

**Record-breaking destructive testing: substantially correct, with two fixes.**
- The likelihood Π f(r_i)[1 − F(r_i)]^{k_i − 1} is right only if k_i counts the trials up to and including the next record-breaker. Define k_i explicitly, and state how the run after the last record is censored.
- "Destroys about ln N" holds for k = 1, where the count is ln N + γ. For k-records the k smallest so far must be known, so all of the first k specimens are broken. Specimens destroyed ≈ k + k ln(N/k), not ln N.
- The single-sequence non-identifiability statement and the need for replicates are consistent with Samaniego and Whitaker (1986, 1988) and with Gulati and Padgett.

**ECOMOR: definition correct; the mapping to the k-record process is only partly correct.**
- Thépaut's treaty pays Σ_{i ≤ r}(X_(i) − X_(r+1)) within a treaty period.
- The running (r+1)th largest is indeed the (r+1)-record process. However, the retention resets each period.
- The (r+1)-record process of the whole 1980–1990 Danish sequence is therefore not the ECOMOR retention of any treaty.

### Section 2 claims I checked in passing

These all check out:
- **Proposition A:** KL is invariant under the monotone map x ↦ kΛ(x), giving left-truncated Gamma(n) versus Gamma(m).
- **H_tot:** uses E ln Gamma(n) = ψ(n).
- **Large-s asymptote (n − m)²/(2s²):** the truncated gammas behave like exponentials with rates 1 − (n−1)/s and 1 − (m−1)/s.
- **κ = h/(k|D′|):** correct.
- **D′(0+) = 0 iff min(n, m) ≥ 2:** correct.
- **n = 1 k-versus-l constant:** correct, Exp(k) versus Exp(l) on the Λ scale.
- **Clopper–Pearson mapped through the increasing map p ↦ D(−k ln p):** correct.

One addition: for n > 1 the k-versus-l measure depends on F only through Λ(t). It therefore inherits Proposition A as well.

### U4.3, the sample-size bound: correct, with stated conventions, but weak in practice

The derivation holds if:
- α = P_n(decide m) and β = P_m(decide n), and
- D_{n,m} is KL(law n ‖ law m).

Then the data-processing inequality and additivity give N·D_{n,m}(s) ≥ d(1 − α ‖ β) = d(α ‖ 1 − β).

Caveats:
- (i) A sharper necessary condition is N ≥ max(d(α‖1−β)/D_{n,m}, d(β‖1−α)/D_{m,n}). The swapped-roles bound is also valid.
- (ii) Each "observation" must be an independent draw from the residual law. That requires independent replicate sequences conditioned on X > t.
- (iii) Conditioning on exceeding t discards the exceedance event, which itself carries information about the index. The unconditional test needs fewer samples.
- (iv) The underlying question, "was this value the nth or the mth k-record?", almost never arises. In real record data the index is observed.

### U4.5, the records-only exact interval: correct only under a stopping rule; biased otherwise

What is correct:
- N_t summed over R independent sequences is Poisson(R·s), so s ≈ N_t/R.
- The Garwood interval mapped through D gives at least nominal coverage. Because D is decreasing, the endpoints swap.

What it requires:
- Each sequence must be observed until its k-record process passes t.
- With fixed-length series (every climate and claims case), the count is truncated downward. That pushes ŝ down and Ĥ up, and the interval loses coverage.
- The replicates must be independent. Neighbouring stations are spatially correlated, so they are not.
- Ties must be absent.
- For lower records (Area 1), use u = −k ln F(t) and Proposition A′ consistently.

## 2. Findings, ordered by severity

### Blocker

**B1. U3.1 treaty comparison via the k-versus-l measure is data-free or decision-irrelevant.**
- *Contradiction:* generality of H versus decision relevance.
- *What goes wrong:* for n = 1 the measure is the constant ln(k/l) + l/k − 1, whatever the portfolio. For n > 1 it is a function of Λ(t) alone. Neither tells a reinsurer anything about the price or risk of an r versus r′ treaty. The expected ECOMOR payment depends on the whole tail above the random retention (mean-excess behaviour), not on F̄ at one point. The retention is also per period (see section 1).
- *Suggestion:* reframe U3.1 around the decision quantity.
  - Fit a GPD tail plus Poisson frequency per year.
  - Simulate annual ECOMOR payments for r and r′.
  - Report H only as a side column.
  - State explicitly that the n = 1 k-versus-l value is identical for every portfolio.
- *Pattern:* Segmentation, splitting pricing (whole-tail) from information measure (point-wise).
- *Trade-off:* a simulation layer to maintain and threshold-choice sensitivity to report.

**B2. U4.5 and the "records-only" intervals in U2.1 are invalid on fixed-length series.**
- *Contradiction:* fixed observation window versus unbiased records-only count.
- *What goes wrong:* at design thresholds (for example a 100-year level), a 50–150-year series often has not seen its k-record pass t. The count is censored, and R = 1 per station.
- *Suggestion:* restrict the Poisson estimator to settings with a pass-t stopping rule. Those are simulated designs and replicated destructive tests. For fixed-length series, use the censored likelihood instead. Label the station "records-only" interval as infeasible beyond the observed range rather than reporting it.
- *Pattern:* Beforehand Cushioning, a guard that refuses estimation when the stopping condition fails.
- *Trade-off:* fewer reportable cells, and extra validation logic.

### Major

**M1. Proposition A makes every estimation case a re-expression of F̄(t). This is an invariant, not a defect to engineer around.**

Per use case:

| Use case | Does H help? |
|---|---|
| U1.1, U2.1, U2.3, U3.1, U4.5 | Re-expression of F̄(t) only |
| U4.2 | Re-expression; its CI is a plain quantile CI |
| U1.3, U2.2 | Useful, and need no H at all |
| U4.1, U4.3 | Use H genuinely, but answer synthetic questions |
| U3.2 | Tautology: isolines are F̄(t)^k = const, i.e. equal expected k-record counts |
| U3.3 | See M5 |
| U4.4 | Tautology |

- *Suggestion:*
  - Make s(t) = kΛ(t) the single estimand of the toolkit, interpretable as the expected number of k-records at or below t.
  - Provide one estimator interface: binomial/Clopper–Pearson, Poisson record count, parametric (Weibull/GEV/GPD), and the Samaniego–Whitaker NPMLE.
  - Derive H, F̄ and t* as pure monotone transforms, so intervals propagate for free.
  - Every case study leads with F̄(t) and its interval, then shows H.
- *IFR:* adding H costs zero extra statistics.
- *Pattern:* Intermediary, a `SurvivalEstimate` object that all transforms consume.
- *Trade-off:* one more abstraction, and an API on top of a library that must stay unchanged.

**M2. U1.2 omits the dominant simple design: proof-test every specimen at t.**

For a single threshold, H(t) depends only on F(t). Take N ≈ k/F(t) specimens:
- **Proof testing:** destroys about N·F(t) ≈ k specimens and gives sd(ln F̂) ≈ 1/√k.
- **Records-only:** destroys about k(1 + ln(1/F(t))) specimens and gives sd(ln F̂) ≈ √(ln(1/F(t))/k).

Proof testing therefore wins on both cost and precision.

- *Suggestion:*
  - Add proof testing as the baseline.
  - Compare designs per destroyed specimen and per total load application.
  - Keep record-breaking designs for multi-threshold or whole-curve estimation, where they can win.
  - State the no-damage assumption for survivors, which applies to both designs. Survivor damage from loading is the practical trap.

**M3. The i.i.d. gate (U2.2) has no failure branch.**
- *What goes wrong:* temperature, and Venice in particular, carry trends. Coles' Venice analysis already uses a linear trend. Record-count excess is the climate literature's main use of records (Benestad; Wergen and Krug). Once U2.2 rejects the i.i.d. hypothesis, all of U2.1 and U2.3 are invalid.
- *Suggestion:*
  - Make a failed check a result: excess record rate, with forward and backward records combined.
  - Gate H computations on passing the check, or detrend first and say so.
  - Fix the expectation formula to 1 + Σ_{i=k+1}^N k/i.
  - Define tie handling (strict versus weak records). Ties change k-record counts materially in rounded data.
- *Pattern:* Blessing in Disguise.
- *Trade-off:* branching report logic.

**M4. U2.3 measures a classical result and conflates two concepts.** The precision gain from r-largest values (Smith 1986; Coles) is a gain in F̄(t). It says nothing specific about H. r-largest-per-year data are also not k-records. Keep it as a short demonstration only if U2.2 passes after detrending. Otherwise drop it.

**M5. The U3.3 pooling rule is unsound for loss quantities.**
- *What goes wrong:*
  - KL < ε gives total variation ≤ √(ε/2) (Pinsker). That bounds expected-layer differences only for a bounded layer, at most L·√(ε/2) for a layer of width L.
  - It gives no bound for an unlimited excess-of-loss layer with a heavy tail.
  - Pooling conditional laws also ignores that P(X_{n,k} > t) differs by index.
- *Suggestion:* state the TV and layer-width bound explicitly. Use the threshold s ≥ |n − m|/√(2ε) from the asymptote, and restrict the rule to bounded layers.

**M6. Data, licence and dependency traps.**
- **GHCN-Daily:** some non-US station data carry WMO Resolution 40 restrictions.
- **USGS:** the legacy NWIS web services are being migrated or retired, so the access method may change before 2027.
- **R package data:** Fort Collins (extRemes), Venice (evd/ismev) and Danish (evir/fExtremes; CASdatasets is not on CRAN) are mostly GPL, and some packages have been archived.
- **.rda files:** reading them needs `pyreadr` or `rdata`, which are outside the stated dependency set.
- *Suggestion:*
  - Keep a licence ledger.
  - Fetch and cache at report time rather than vendoring GPL data.
  - Use synthetic fixtures for the offline tests.
  - Decide the .rda reader now.
- *Pattern:* Preliminary Action, a one-time cached extraction.
- *Trade-off:* cache staleness and a network grant.

**M7. U1.3 and the spacing tests need calibrated nulls.** With estimated Weibull parameters, the Exp(1) spacing tests have a parametric-bootstrap null, not a textbook one. One sequence gives only about ln N spacings, so power is near zero. Require replicates and report power.

### Nit

- **N1. U4.4 is an identity.** Move it to the test suite. Replace it with a real "cannot do" case: Weibull and GPD matched at F̄(t) that differ greatly in return levels and expected layer loss.
- **N2. Lower-records orientation.** U1.1 must use the lower-record residual measure D̄_{n,m}(u) with u = −k ln F(t) (Proposition A′). Orientation slips are likely here; add a test.
- **N3. Numerical accuracy at large s.** The 10⁻¹² accuracy claim is stated for orders, not for s. For large s (high thresholds), D ~ 10⁻⁶ or smaller and the formula ln Γ(m,s)/Γ(n,s) + … suffers cancellation. Test relative accuracy up to s of about 10³. Vectorize or cache D before bootstrap loops; mpmath inside loops will hurt on shared cores.
- **N4. Reading published H values back (U4.2).** This requires n, m, k, the KL direction and the log base. A sharper use case is a literature audit: show that published residual-KL tables for different parents collapse onto D_{n,m}(s).
- **N5. U4.1 has no stated purpose.** Tie it to U4.3, or drop it.

## 3. The three changes I would make first

1. **Re-centre the toolkit on s(t) = kΛ(t)** as the single estimand, using one estimator interface with exact or likelihood intervals. H, F̄ and t* become derived transforms. Each case study names the decision quantity, and H appears only where it informs something F̄ does not. Demote U3.2, U4.4 and U2.3.
2. **Fix the statistical designs.**
   - Enforce the stopping-rule and independence conditions on U4.5, and use censored likelihoods for fixed series.
   - Add the proof-test baseline and the corrected destroyed-specimen count k(1 + ln(N/k)) to U1.2.
   - Make U2.2 a gate with a nonstationarity branch and a tie rule.
3. **Rebuild Area 3 around per-period ECOMOR payments,** simulated from a GPD tail plus Poisson frequency. Drop the n = 1 k-versus-l treaty comparison. Restrict pooling (U3.3) to bounded layers with an explicit total-variation bound. In parallel, start the data licence and access ledger.
