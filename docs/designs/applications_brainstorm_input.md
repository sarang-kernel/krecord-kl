# Brainstorm input: applications of the residual KL measure of k-record values

Date: 2026-12-01. Status: input to a brainstorm; nothing here is decided.

## 1. Anchored hypothesis

Build an applications toolkit, as a subpackage of an existing Python library (`krecord_kl`), with four reproducible case studies, one per area: (1) reliability and destructive stress testing, (2) climate and hydrology record extremes, (3) insurance large claims (k largest claims, ECOMOR-type treaties), (4) domain-neutral model checking and record design. The toolkit and the case studies must state plainly what the measure can and cannot do. The basis is Proposition A: the measure H(t) depends on the parent distribution only through its survival probability F̄(t), so it cannot tell apart two parents with the same F̄(t). Target: about 90 % of a complete system (package, command line, tests, generated reports); no dashboard and no service.

## 2. Facts about the measure (from the existing library and its documents)

- k-records (Dziubdziela and Kopociński): X_{n,k} is the nth value taken by the running kth largest observation of an i.i.d. sequence from a continuous F. Density f_{n,k}(x) = kⁿ/Γ(n) Λ(x)^{n−1} F̄(x)^{k−1} f(x), Λ = −ln F̄.
- The paper's measure is the residual Kullback–Leibler divergence H(t) between the laws of X_{n,k} and X_{m,k} given that both exceed t.
- **Proposition A.** With s = −k ln F̄(t), H(t) = D_{n,m}(s) = ln[Γ(m, s)/Γ(n, s)] + (n − m) J_n(s)/Γ(n, s), the KL divergence between Gamma(n, 1) and Gamma(m, 1) both left-truncated at s. This holds for every continuous F.
- **Proposition A′ (lower records).** With u = −k ln F(t), the residual measure of lower k-records is the past measure D̄_{n,m}(u), and the past measure is D_{n,m}(u).
- **Proposition B.** D_{n,m} is strictly decreasing in s, from H_tot = ln Γ(m) − ln Γ(n) + (n − m)ψ(n) at s = 0 to 0, with D ≈ (n − m)²/(2s²) for large s. H_tot does not depend on F or k.
- **Corollary C.** F̄(t) = exp(−D⁻¹(H(t))/k): the measure determines F̄(t) when n ≠ m and k are known. The inversion is poorly conditioned near s = 0 when min(n, m) ≥ 2 (D′(0+) = 0); condition number κ = h/(k|D′(s)|).
- **Corollary D.** H(t) ≤ ρ − 1 − ln ρ with ρ = λ_{m,k}/λ_{n,k} (ratio of the two record hazards), for every n ≠ m.
- k-versus-l measure (Lemma 4.2): residual KL between the nth k-record and the nth l-record; for n = 1 it is the constant ln(k/l) + l/k − 1, whatever F and t.
- Existing estimator: from an i.i.d. sample of size N, Ĥ = D(−k ln p̂) with p̂ = #{x_i > t}/N, and an exact interval: the Clopper–Pearson interval for p mapped through the increasing map p ↦ D(−k ln p). Coverage is at least nominal.
- Library functions (docs/api.md): `D`, `D_prime`, `D_past`, `D_past_prime`, `D_kvl`, `total_kl`, `gamma_hazard`; parents `Exponential`, `Weibull`, `FiniteRange`, `Uniform`, `PowerFunction`, `FromScipy`; `KRecord(parent, n, k, kind)` with `sample`; `residual_kl`, `past_kl`, `k_vs_l_kl`, `residual_kl_derivative`, `hazard_ratio`, `reverse_hazard_ratio`, `gamma_scale_point`; bounds `residual_hazard_bound`, `past_reverse_hazard_bound`, `residual_derivative_bound`; `invert_D`, `recover_survival`, `condition_number`; `estimate_residual_kl`. Double-precision accuracy about 10⁻¹² relative on orders 0.5–20. Runtime deps: numpy, scipy, mpmath.

## 3. Facts about record processes (classical, to be checked in the design)

- The k-record values of F have the same joint law as the ordinary record values of the law with survival function F̄^k. Hence the points kΛ(X_{1,k}) < kΛ(X_{2,k}) < … form a unit-rate Poisson process. Consequences: (a) the spacings kΛ(X_{n,k}) − kΛ(X_{n−1,k}) are i.i.d. Exp(1); (b) the number N(t) of k-record values at or below t is Poisson with mean s(t) = kΛ(t). So s(t) is the expected number of k-records at or below t.
- Under i.i.d. sampling, observation i (i > k) produces a new k-record with probability k/i, independently across i. The record count is therefore distribution-free under the i.i.d. hypothesis.
- Record-breaking data in destructive stress testing (Samaniego and Whitaker 1986, 1988; Gulati and Padgett): specimens are loaded sequentially to the current minimum breaking load; only specimens that break below it are destroyed and measured. With the counts of survivors, the likelihood is Π f(r_i)[1 − F(r_i)]^{k_i − 1}. From one record sequence, consistent nonparametric estimation is impossible except in the extreme tail; replicated sequences are required.
- ECOMOR (Thépaut 1950): the reinsurer pays the part of the r largest claims that exceeds the (r + 1)th largest claim, a random retention. The running (r + 1)th largest claim is the (r + 1)-record process of the claim sequence.

## 4. Candidate use cases (to be stress-tested)

**Area 1, reliability and destructive stress testing.**
- U1.1 Fibre or specimen strength data (full sample): estimate H(t) at a proof load t for lower k-records, parametric (Weibull) and nonparametric, with the exact interval.
- U1.2 Record-breaking test design: how many specimens must be tested, and how many replicate record sequences run, to estimate F̄(t), hence H(t), to a given precision, compared with testing every specimen? Records-only testing destroys about ln N specimens out of N.
- U1.3 Model check of a Weibull fit using the gamma-scale spacings of the record sequence.

**Area 2, climate and hydrology.**
- U2.1 Station records (NOAA GHCN-Daily, USGS daily flows, Fort Collins precipitation in a CRAN package): k-records of annual maxima, H(t) at a design threshold t, with intervals from the full annual-maximum series and from the records only.
- U2.2 Distribution-free i.i.d. check before any of this: record counts against Σ k/i; gamma spacings.
- U2.3 Venice sea levels (r largest values per year): r-largest GEV fit for F̄, and the gain in precision of H(t) from using r > 1.

**Area 3, insurance large claims.**
- U3.1 Danish fire losses (dated claims): k-records of the claim sequence with k = r + 1 (the ECOMOR retention), GPD tail for F̄, H(t) at a retention t; the k-versus-l measure to compare treaties with r and r′.
- U3.2 Information isolines in the (t, k) plane: H depends on t and k only through s = kΛ(t).
- U3.3 Pooling rule: beyond the threshold where D_{n,m}(s) < ε, the residual laws of different record indices differ by less than ε nats, so the indices can be pooled for an excess-of-loss layer above t.

**Area 4, domain-neutral model checking and record design.**
- U4.1 Choosing n, m and k for a target information level at an operating point.
- U4.2 Inversion (Corollary C): from a target information level h to a threshold t* = F̄⁻¹(exp(−D⁻¹(h)/k)), with a distribution-free interval for t* from order statistics; reading a reported H value back as F̄(t).
- U4.3 A lower bound on the number of independent observations needed to tell index n from index m with error rates α, β: N ≥ d(α‖1 − β)/D_{n,m}(s), from the data-processing inequality (d is the binary KL).
- U4.4 Demonstration of Proposition A: two fitted families matched at F̄(t) give the same H(t).
- U4.5 Records-only exact interval: Ĥ = D(N_t/R) from the count N_t of k-records at or below t in R replicate sequences, with the exact Poisson interval mapped through D.

## 5. Constraints

- Python, numpy/scipy/mpmath; the library under `src/krecord_kl` must not be changed in the design phase.
- Public data only, with source, access method, size and licence recorded; CRAN and PyPI reachable; other hosts need a network grant.
- Tests run offline. Reports are generated files (Markdown, PNG, CSV). No dashboard, no web service.
- The machine has about 1.5 GiB per process and 8 cores, shared.
