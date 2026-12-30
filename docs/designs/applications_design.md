# Applications toolkit and case studies for the residual KL measure of k-record values

* **Author:** project maintainer. The designer made every choice in this document under the user's delegation of 1 December 2026. Choices with more than one defensible answer are listed in §"Fixed Choices" and §"Alternatives Considered".
* **Status:** Version 3, after the design review and the re-audit of version 2 recorded in `applications_design_review.md`.
* **Date:** 2026-12-01
* **Predecessor:** `applications_concepts_brief.md`, the brainstorm of 1 December 2026. The seven brainstorm reports are in `applications_brainstorm_reports.md`.
* **Numbers.** Every number in this document comes from one of three sources, named where it is used:
  - (a) the standard-library script `docs/designs/applications_design_checks.py` and its output `applications_design_checks.csv`, cited as "checks: group *g*";
  - (b) a repository file, cited by path;
  - (c) a data provider's or package's documentation read on 2026-12-01, cited by source.
* **How the checks were run.** The script was run on 2026-12-01 with Python 3.14.7 (standard library only, seeds in the script), in a process that did not need the sandboxed scientific kernels; those kernels could not be started in this session (§"Data Sources").
  - The script's quadrature agrees with 13 reference values of the repository within each row's stated tolerance (checks: group `validation`).
  - Simulation rows pass when |z| ≤ 3, with the Monte Carlo standard error printed in the row.
  - Design parameters (thresholds, sizes, seeds) are choices of this document, not measurements; they are listed in §"Fixed Choices".

--------------------------------------------------------------------------------

## Overview

`krecord_kl` computes the residual Kullback–Leibler (KL) measure of the original draft between the nth and the mth upper k-record values of a parent distribution F, with the corrections of the referee review (`docs/corrections.md`). Its central fact is Proposition A (`docs/theory.md` §2): for every continuous F, the measure H(t) equals a fixed function D_{n,m} of s = −k ln F̄(t). Section "Definitions and Notation" below restates every object this design uses.

This design adds a subpackage, `krecord_kl.apps`, and four reproducible case studies:
1. reliability and destructive stress testing (glass-fibre strengths);
2. climate and hydrology record extremes (Fort Collins precipitation and Venice sea levels from CRAN packages; optionally NOAA GHCN-Daily stations and a USGS gauge);
3. insurance large claims, with largest-claims (LCR) and ECOMOR treaties (Danish fire losses, Secura Re automobile claims);
4. domain-neutral record design and model checking (synthetic parents and the review's reference values).

The toolkit is a Python package with a command line, tests and generated reports (Markdown, PNG, CSV). It is not a dashboard and not a service.

The design rests on one consequence of Proposition A. **For fixed (n, m, k), H(t) is a known monotone function of the single number F̄(t).** Every measure, bound, threshold and inversion is therefore a data-free transform of one estimated gamma-scale coordinate. The statistics (coordinate estimates, gates, model fits, domain quantities) are standard methods. Each case study leads with the quantity a practitioner decides on, then the coordinate, and only then the measure, with a fixed statement of what the measure adds and what it does not.

## Definitions and Notation

**The measures** (repository: `docs/theory.md` §1–2, `docs/api.md`).

| Object | Definition |
|---|---|
| Γ(a, x), γ(a, x) | upper and lower incomplete gamma functions, unregularised: Γ(a, x) = ∫ₓ^∞ u^{a−1}e^{−u} du, γ(a, x) = Γ(a) − Γ(a, x) |
| J_a(s), L_a(s) | ∫ₛ^∞ u^{a−1}e^{−u} ln u du and ∫₀ˢ u^{a−1}e^{−u} ln u du |
| D_{n,m}(s) (`D`) | ln[Γ(m, s)/Γ(n, s)] + (n − m) J_n(s)/Γ(n, s): the KL divergence of Gamma(n, 1) from Gamma(m, 1), both truncated to (s, ∞) (the *residual* measure on the gamma scale) |
| D̄_{n,m}(s) (`D_past`) | ln[γ(m, s)/γ(n, s)] + (n − m) L_n(s)/γ(n, s): the same divergence for both laws truncated to (0, s) (the *past* measure) |
| H_tot(n, m) (`total_kl`) | D_{n,m}(0) = ln Γ(m) − ln Γ(n) + (n − m)ψ(n), with ψ the digamma function |
| D_kvl(n, k, l, s) (`D_kvl`) | the residual KL between the nth upper k-record and the nth upper l-record, written on the k-scale |
| D′, D̄′ (`D_prime`, `D_past_prime`) | derivatives with respect to the coordinate |
| KL direction | every D_{n,m} is KL(law of index n ‖ law of index m); D_{n,m} ≠ D_{m,n} |

**Results used** (repository, proved in `docs/theory.md`).
- **Proposition A.** For upper k-records, H(t) = D_{n,m}(s) with s = −k ln F̄(t), for every continuous F.
- **Proposition A′.** For lower k-records, with u = −k ln F(t), the residual measure is D̄_{n,m}(u) and the past measure is D_{n,m}(u).
- **Proposition B.** D_{n,m} is strictly decreasing on [0, ∞), from H_tot to 0, with D ≈ (n − m)²/(2s²) for large s.
- **Corollary C.** F̄(t) = exp(−D⁻¹(H(t))/k). The relative condition number of this inversion is κ = h/(k|D′(s)|).
- **Corollary D.** H(t) ≤ ρ − 1 − ln ρ, with ρ the ratio of the two record hazards at t.
- **Exact interval** (`estimate_residual_kl`). The Clopper–Pearson interval for F̄(t), mapped through the increasing map p ↦ D(−k ln p).

**Parent interface used by the toolkit** (`docs/api.md`, "Parents"):
- `sf`, `cdf`, `pdf`, `hazard`;
- `cumhaz` (Λ = −ln F̄) and its inverse `cumhaz_inv`, and `neglogcdf_inv` (the inverse of −ln F);
- `s_of_t(t, k)`, which returns ∞ at or beyond the upper end of the support, and `u_of_t(t, k)`, which returns ∞ at or below the lower end and 0 at or above the upper end;
- `rvs(size, rng)`;
- the attributes `name`, `lower`, `upper`, `density_shape` and `mp_capable`.

**Symbols of this design.**

| Symbol | Meaning |
|---|---|
| n, m | record indices (positive integers in the record model) |
| k, l | record orders; for treaties, r is the treaty order and r + 1 the rank of the retention |
| N | number of observations in a sample or series |
| R | number of replicate record sequences |
| Y | number of periods (years) |
| ν | expected number of claims per period (Poisson rate) |
| s, u, μ | coordinates (next table) |
| p | the probability that the coordinate is built from: F̄(t), F(t), or F̄(t) of a claim |
| b(a‖c) | binary KL divergence a ln(a/c) + (1 − a) ln((1 − a)/(1 − c)) |
| G_j | a Gamma(j, 1) variable |
| L1–L5, A1–A5 | the limits and additions of §"What the Measure Adds and What It Does Not" |
| T1–T5 | the destructive-test designs of Area 1 |
| O1–O4 | optional items of §"Acceptance Criteria" |

**Glossary.**
- **Gate:** the pre-registered test (or tests) a series must not reject before the case study reports stationary results.
- **Pass-t stopping rule:** a record sequence is observed until its running kth extreme first passes t (exceeds t for upper records, falls below t for lower records).
- **Matched-parents panel:** two or more distributions with the same probability at the threshold, which therefore have the same measure, compared on a quantity that differs.
- **B1 and B10 lives:** the 1 % and 10 % quantiles of a strength or lifetime distribution.
- **LCR:** the reinsurer pays the r largest claims of a period.
- **ECOMOR:** the reinsurer pays the part of the r largest claims that exceeds the (r + 1)th largest (Thépaut 1950).
- **Foster–Stuart counts:** the numbers of upper and lower records of a series and of its time reversal.

## The Problem

The paper and the review give formulas, and the library evaluates them accurately, but there is no account of what the measure is for. The brainstorm (seven fresh-context reviewers, `applications_brainstorm_reports.md`) found that the obvious applications do not survive Proposition A. Each of the following estimates F̄(t) and reports it in nats:

| Dropped application | Why it reduces to estimating F̄(t) |
|---|---|
| H(t) at a design load (reliability) | at a fixed load, H is a known function of F(t) |
| H(t) at a design flood or return level | H(t_T) = D(k ln T) whatever the data; the data only locate t_T |
| "Gain in precision of H from using the r largest values per year" | it is the gain in precision of F̄(t), mapped through a fixed curve |
| ECOMOR treaties compared by the k-versus-l measure at a fixed record index | the retention is a period-end order statistic with a random index; at index 1 the k-versus-l value is the constant ln(k/l) + l/k − 1 |
| Isolines of H in the (t, k) plane | they are the curves kΛ(t) = constant |
| A pooling rule for excess-of-loss layers where H < ε | a small KL bounds only bounded payoffs, and the conditioning event is improbable there (R10) |
| A demonstration that H is the same for parents with equal F̄(t) | it is Proposition A; kept as a figure, not a case study |

A toolkit built on these would present tail-probability inference as a new method.

At the same time, the gamma-scale structure behind the measure is useful:
- s(t) = −k ln F̄(t) is the expected number of upper k-record values at or below t;
- record counts give distribution-free statistics under the i.i.d. hypothesis;
- complete record counts give exact intervals from records alone;
- the measure has a few operational readings (a log-likelihood ratio per observation, a total-variation bound, a necessary number of replicates, distribution-free reference values).

The user also wants a working system: a package, a command line, tests and reports that a reader can run again on public data and get the same tables.

The design therefore has five aims:
- (a) say plainly what the measure does and does not add;
- (b) use the library's functions for every measure;
- (c) estimate the one number the measure depends on, with correct uncertainty, from full samples or from records only;
- (d) run on public data with recorded provenance and licences;
- (e) be about 90 % of a complete, testable system, as defined in §"Acceptance Criteria".

## What the Measure Adds and What It Does Not

This section is binding on every use case, report and command-line output.

**Proposition A, restated for users.** For fixed n ≠ m and k, H(t) = D_{n,m}(s(t)), where D_{n,m} is a fixed decreasing curve (Proposition B) and s(t) = −k ln F̄(t). Two consequences follow:
1. At one threshold t, H(t) depends on the parent only through F̄(t). Two parents with the same F̄(t) have the same H(t), however different their tails, so H(t) cannot discriminate them.
2. As a curve over t, H determines F̄ (Corollary C). This is the same information as F̄ itself.

**The coordinates.** The argument of the fixed curve is called the *coordinate*. There are three kinds. Each is an expected count, so it can be read without the measure.

| Kind | Coordinate | Meaning | Residual event | Residual measure | Past measure |
|---|---|---|---|---|---|
| upper k-records | s = −k ln F̄(t) | expected number of upper k-record values ≤ t | X > t ↔ U > s | D_{n,m}(s), decreasing from H_tot to 0 (Proposition B) | D̄_{n,m}(s) |
| lower k-records | u = −k ln F(t) | expected number of lower k-record values ≥ t | X > t ↔ U < u | D̄_{n,m}(u), increasing from ln(n/m) + m/n − 1 to H_tot (Propositions A′ and B′) | D_{n,m}(u) |
| jth largest of a Poisson(ν) number of claims per period | μ = νF̄(t) | expected number of claims above t per period | X₍ⱼ₎ > t ↔ V_j < μ | D̄_{i,j}(μ) (Proposition E, R6) | not used |

Here U ~ Gamma(n, 1) on the coordinate scale, and V_j = νF̄(X₍ⱼ₎) has the law of G_j on (0, ν) (R6). The k-versus-l measure D_kvl(n, k, l, s) is also a function of s.

**What the measure adds.**

- **A1. A data-free transform.** Once the coordinate and its interval are estimated, the measure needs no further statistics: its interval is the image of the coordinate's interval (end points mapped, since every map in the orientation table is monotone), and the bounds and the inversion follow directly. The toolkit makes this explicit, with one estimation step and one transform step.

- **A2. Distribution-free reference values.**
  - H_tot depends on neither F nor k.
  - At a T-year return level t_T of an annual-maximum series, F̄(t_T) = 1/T, so the measure there is D_{n,m}(k ln T) with no data at all. For (n, m, k) = (2, 1, 1) it is 0.04019 at T = 10 and 0.01454 at T = 100 (checks: group `return_period`). The data only locate t_T.
  - At the level exceeded on average μ times per period, the retention measure of treaties r and r′ is D̄_{r+1,r′+1}(μ), whatever the claim-size law.

- **A3. An information scale with three operational readings.**
  1. *Log-likelihood ratio.* H is the expected log-likelihood ratio, in nats, per observation, between the residual laws of index n and index m. Equivalently, it is the expected log-score penalty for forecasting the residual law of index n with that of index m. This penalty matters when the index is uncertain, for example when the early records of a series are missing (use case Q4.7).
  2. *Total-variation bound.* By Pinsker's inequality, the total-variation distance between the two residual laws is at most sqrt(H/2). For a quantity whose values lie in an interval of length L, the two expectations therefore differ by at most L·sqrt(H/2). It bounds nothing for unbounded quantities, such as unlimited excess-of-loss layers.
  3. *Necessary number of replicates.* With the data-processing inequality, H gives a necessary number of replicates to tell index n from index m (R8). Record indices are usually observed by counting, so this arises only when the index is uncertain.

- **A4. Design guidance on n, m, k and t.**
  - k and t enter only through s = kΛ(t): doubling k has the same effect on the measure as squaring F̄(t).
  - The *indistinguishability radius* s_ε beyond which H < ε (R10) is computed by `invert_D` and printed together with the probability of the conditioning event.
  - A target information level h converts to a threshold by Corollary C: t* is the parent quantile at survival level exp(−D⁻¹(h)/k). Two sensitivities go with it: the condition number κ for F̄, and dt*/d ln h = κ/hazard(t*) for t*, in data units (§"Technical Plan (Architecture)", `design.py`).

- **A5. Inversion of reported values.** A reported value of H with known (n, m, k) implies F̄(t) (Corollary C, `recover_survival`), with κ as its error amplification.

**What the measure does not add.**

- **L1.** No information about the parent beyond the probability at the chosen threshold. Every case study contains a matched-parents panel: two or three families with the same probability at the threshold have the same measure but different values of a quantity a practitioner uses (a B1 life, a 1000-year level, a treaty premium). The panel reports the values.
- **L2.** No model check. Goodness of fit and stationarity are assessed with standard tests, record counts and gamma-scale spacings, never with H.
- **L3.** No domain quantity. Reliability at a proof load, return levels and treaty premiums are computed by standard methods and reported first.
- **L4.** No robustness. Trends, serial dependence, ties and data-driven thresholds break the exact statements.
  - The toolkit tests for trends and lag-1 serial dependence (§"Use Cases by Area", gates).
  - It detects ties and handles them by a rule, with a permutation null.
  - It labels data-driven thresholds.
- **L5.** No simultaneous inference. All intervals are pointwise in t. The exact coverage statements need the threshold fixed before the data are fetched.

**Reporting rule.** There are two templates.

*Template F (threshold fixed in advance: a proof load, an absolute climate level, a retention level).* Every table row and command-line result shows, in this order:
1. the domain quantity, where the case has one;
2. the coordinate with its interval and method;
3. the probability p with its interval;
4. the measure with its interval;
5. the conditioning probabilities of both indices (P(U_n > s) = Γ(n, s)/Γ(n) and P(U_m > s) for the upper residual measure, and the analogues for the other kinds);
6. κ, only in rows that show an inversion or a threshold.

*Template D (threshold chosen from the data, such as a fitted return level t̂_T or a target-information threshold t̂*).* Rows show:
1. the level with its interval;
2. the data-free measure value (D(k ln T), or the target h) as a constant, with no interval;
3. the bootstrap distribution of the true exceedance probability at the estimated level, labelled "threshold chosen from the data".

Template D rows carry no conditioning probabilities, because the measure there is a data-free constant, not an estimate.

*Data-free tables (reference values with no estimate, such as the return-period table).* Rows show the coordinate, the measure, H_tot and both conditioning probabilities, labelled "data-free".

**Fixed sentences.** Each report contains the sentence for every kind it uses:
- *upper:* "For fixed n, m and k, the measure at a fixed threshold t is a function of F̄(t) alone, through s = −k ln F̄(t); it carries no information about the parent beyond F̄(t)."
- *lower:* "For fixed n, m and k, the measure at a fixed threshold t is a function of F(t) alone, through u = −k ln F(t); it carries no information about the parent beyond F(t)."
- *poisson:* "For fixed treaty orders, the retention measure at a fixed level t is a function of μ(t) = νF̄(t) alone, the expected number of claims above t per period; it carries no information about the claim-size law beyond μ(t), and it assumes Poisson claim counts independent of the claim sizes."

## Goals

1. **The subpackage `krecord_kl.apps`**, with four parts:
   - a numerical core with no input or output: coordinates, transforms, record sequences, gates, fitting, design, insurance and extremes;
   - a data layer: registry, fetch, readers and provenance;
   - a report layer;
   - a command line.

   The library outside `apps/` is not changed, except the packaging metadata in `pyproject.toml`.

2. **Coordinate estimates with intervals** for the three coordinate kinds:
   - *from full samples:* nonparametric (exact binomial) and parametric (maximum likelihood with a parametric bootstrap from the fitted model's own sampler);
   - *from records only:*
     - nonparametric: an exact Poisson count under a declared pass-t stopping rule, and a product limit with survivor counts;
     - parametric: record likelihoods matched to the observation scheme;
   - *from claim counts:* exact Poisson.

3. **Transforms** for the residual measure of each coordinate kind, with end-point intervals, the conditioning probabilities of both indices, and condition numbers. Past measures stay in the library; no case study uses them.

4. **Gates:**
   - a pre-registered primary gate per series: a Mann–Kendall trend test and a lag-1 rank-autocorrelation test, with randomisation p-values and a Holm correction;
   - a Poisson dispersion test per level for claim counts;
   - descriptive record-count statistics;
   - a tie summary;
   - a bootstrap-calibrated spacing test.

5. **Design calculations:**
   - the indistinguishability radius;
   - the replicate bounds for three observation schemes (R8);
   - the threshold for a target information level, with κ and the sensitivity of the threshold;
   - the return-period table;
   - the index-offset penalty table;
   - the efficiency of records-only and stopping-count designs.

6. **Insurance:**
   - period order statistics;
   - ECOMOR and LCR payouts;
   - an O(r) simulation of the top claims from a fitted model;
   - premiums with finiteness checks;
   - the retention measure by Proposition E.

7. **Four case studies,** one per area. Each produces:
   - a Markdown report;
   - the figures and tables listed in §"Case Studies";
   - the derived data behind each figure as CSV;
   - a provenance file.

   Each report follows the reporting rule.

8. **Public data only,** with source, access method, size, licence and checksum recorded. Data are fetched and cached, not committed. Committed files contain no individual observations.

9. **Offline tests.** Tests run offline on synthetic fixtures. Network tests are marked and deselected by default.

10. **Acceptance:** all must-have items of §"Acceptance Criteria" pass.

## Non-Goals

- **Product form:** no dashboard, web service, notebook server or live data feed.
- **Library scope:**
  - no change to the library outside `apps/`, other than `pyproject.toml`;
  - lower-record t-scale measures stay outside the library core (the toolkit provides wrappers);
  - past measures (D̄ for upper records, D for lower records) are not exposed by the toolkit, because no case study uses them;
  - thresholds for a target information level are computed for upper records only, because the library inverts D and not D̄.
- **Use of H:** H is not used as a goodness-of-fit statistic, a pricing quantity or a return-level estimator.
- **Statistical models:**
  - non-stationary record models go no further than detection, with one exception: the linear trend in location of the Venice r-largest fit, which the literature uses (Smith 1986; Coles 2001);
  - no discrete-data record theory: ties are detected and handled by rules;
  - no spatial pooling of stations and no multivariate extremes;
  - no Bayesian inference;
  - GPD thresholds and GEV block sizes are not chosen automatically.
- **Insurance:** no premium loadings, capital or solvency calculations.
- **Testing protocol:** damage to survivors in proof and record-breaking tests is not modelled.
- **Verification:** the new functions are not cross-verified in R, Julia or Lean in this phase; that is a separate track.

## Mathematical Basis Used by the Toolkit

Each statement carries a status:
- *Repository* means proved in `docs/theory.md` and checked in `docs/verification.md`.
- *Classical* means a standard result with a reference.
- *Derived here* means introduced in this design with a proof or proof sketch. The implementation phase copies the proof into `docs/theory.md` §11 and adds the named test. A reviewer independent of the author then checks the proof before any case study is scored on it (§"Acceptance Criteria", M2).

For these statements no literature search beyond the cited sources was made, so "derived here" does not claim novelty.

**R0. Repository results.** Propositions A, A′ and B; Corollaries C and D; the k-versus-l measure; the exact interval of `estimate_residual_kl`. Status: repository.

**R1. k-record values form a Poisson process on the coordinate scale.** For continuous F, the sequence of upper k-record values has the same joint law as the sequence of ordinary upper record values of the law with survival function F̄^k (Dziubdziela and Kopociński 1976). The points kΛ(X_{1,k}) < kΛ(X_{2,k}) < … therefore form a unit-rate Poisson process on (0, ∞). Consequences:
- the spacings, measured from 0, are i.i.d. Exp(1);
- under the pass-t stopping rule, the number N(t) of k-record values at or below t is Poisson with mean s(t);
- given the current k-record value x, the next one exceeds t > x with probability (F̄(t)/F̄(x))^k, whatever the index (Markov property).

For lower records, the same holds with −k ln F in place of kΛ. Record *times* are not those of the F̄^k record process (R2).

Status: classical (Arnold, Balakrishnan and Nagaraja, *Records*, Wiley 1998). Check: in 20 000 simulated sequences (Exp(1) parent, k = 2, t = 1, so s = 2), the mean count was 2.0005 (z = 0.05) and the variance 2.0275 (z = 1.23) (checks: group `simulation`).

**R2. Record times.** Under i.i.d. continuous sampling, observation i > k sets a new upper k-record value with probability k/i, independently over i. The first k-record value is set at observation k.
- The number of k-record values among N observations therefore has a Poisson-binomial law, with mean 1 + Σ_{i=k+1}^{N} k/i and variance Σ_{i=k+1}^{N} (k/i)(1 − k/i).
- The same holds for lower records and for the time-reversed series.
- The law is distribution-free under i.i.d. continuous sampling; ties invalidate it.

Status: classical (Arnold, Balakrishnan and Nagaraja 1998). Expected counts (checks: group `record_count`):

| N | k = 1 | k = 2 | k = 3 | k = 5 |
|---|---|---|---|---|
| 51 | 4.519 | 7.038 | 9.056 | 12.18 |
| 63 | 4.728 | 7.457 | 9.685 | 13.22 |
| 100 | 5.187 | 8.375 | 11.06 | 15.52 |
| 125 | 5.410 | 8.819 | 11.73 | 16.63 |
| 2167 | 8.259 | 14.52 | 20.28 | 30.88 |

A series of 100 annual maxima therefore has about 5 ordinary records. Tests built on the records of one series have little power, which Figure 2.2 quantifies.

**R3. Records-only exact interval.** Consider R independent sequences from the same F, each run under a *declared* pass-t stopping rule. By R1, the total count N_t of k-record values at or below t (upper) is Poisson(R·s(t)). The Garwood interval [L, U] for R·s gives [L/R, U/R] for s, with coverage at least nominal. The interval for the measure maps the end points (the order swaps for the decreasing D).

The hypothesis is a property of the experiment, not of the data.
- A sequence observed for a fixed length that *happened* to pass t does not satisfy it.
- Keeping only such sequences biases the count. With k = 1, F̄(t) = 1/2 and fixed length 2, the mean count among sequences that passed is exactly 1/3, against s = ln 2 = 0.6931; a simulation of 29 992 passing sequences gave 0.3307 (z = −0.98) (checks: group `guard`).

Status: derived here, from R1.

Check (k = 2, s = 2; checks: group `simulation`):

| Sequences R | Repetitions | Coverage, declared pass-t rule | Coverage, fixed length 4 (censored) | Mean count per sequence, pass-t / censored |
|---|---|---|---|---|
| 5 | 4000 | 0.9775 | 0.9855 | 2.0097 / 1.599 |
| 50 | 2000 | 0.948 | 0.4625 | 2.006 / 1.594 |

The censored count is biased low. With 5 sequences, the wide interval hides the bias. With 50 sequences, coverage falls to 0.46 for this censoring length; the size of the loss depends on the length.

The coverage 0.948 at R = 50 is within one Monte Carlo standard error (about 0.005) of 0.95. The code accepts only sequences whose stopping rule was declared (§"Technical Plan (Architecture)", `sequences.py`).

**R4. Orientation.** The coordinate table in §"What the Measure Adds and What It Does Not" combines Propositions A and A′ (repository) with Proposition E (R6). The library's t-scale measures are for upper records only. The toolkit composes `D_past` and `D` with:
- u = −k ln F(t) (`Parent.u_of_t`) for lower records;
- μ for claims.

**R5. Proposition B′ (derived here): D̄ is increasing.** For n ≠ m, D̄_{n,m}(u) is strictly increasing on (0, ∞), from ln(n/m) + m/n − 1 at 0+ to H_tot as u → ∞.

*Proof.* Let X = ln U with U ~ Gamma(n, 1); X is the log of the index-n variable.
1. **Reversed hazard.** X has density f(x) = exp(nx − eˣ)/Γ(n). Let F_X be its distribution function and q = f/F_X its reversed hazard. (ln f)′(x) = n − eˣ is strictly decreasing, and f(y) → 0 as y → −∞. Hence f(x) = ∫_{−∞}^x (ln f)′(y) f(y) dy > (ln f)′(x) F_X(x), that is, f(x)² > f′(x) F_X(x). So q′ = (f′F_X − f²)/F_X² < 0, and q is strictly decreasing. (Log-concavity alone gives only a non-increasing q; Bagnoli and Bergstrom 2005, *Economic Theory* 26, 445–469.)
2. **Centred form.** For b = ln u, let X_b be X conditioned on X ≤ b. The density ratio of Gamma(m, 1) to Gamma(n, 1), both truncated to (0, u), is proportional to e^{−dX} with d = n − m. Hence D̄(u) = d E[X_b] + ln E[e^{−dX_b}] = ln E exp(−d(X_b − E X_b)). The expectations are finite because X_b is bounded above and E[U^{−d}; U < u] = (1/Γ(n)) ∫₀^u v^{m−1}e^{−v} dv = γ(m, u)/Γ(n) < ∞ for m > 0.
3. **Dispersive order.** The quantile function of X_b is Q_b(p) = F_X⁻¹(p F_X(b)). Differentiating F_X(Q_b(p)) = p F_X(b) gives dQ_b/dp = 1/(p·q(Q_b(p))).
   - For b < b′ we have Q_b(p) < Q_{b′}(p) for every p in (0, 1).
   - Since q is strictly decreasing, dQ_b/dp < dQ_{b′}/dp.
   - So X_{b′} has the law of φ(X_b), with φ = Q_{b′} ∘ Q_b⁻¹ and φ′ > 1. In particular φ(x) − x is strictly increasing.
4. **Chebyshev step.** This repeats `docs/theory.md` §4, step 4, with the roles of the two truncation points exchanged.
   - Let Y ~ X_b, A = Y − E Y and B = φ(Y) − Y − E[φ(Y) − Y]. Then A + B has the law of X_{b′} − E X_{b′}.
   - For g(x) = e^{−dx}, which is strictly convex since d ≠ 0, the tangent inequality g(A + B) ≥ g(A) + g′(A)B holds, with equality only where B = 0.
   - B is bounded. By step 3, φ(x) − x is monotone on (−∞, b), with finite limits: (1/n) ln(F_X(b′)/F_X(b)) as x → −∞, because F_X(x) ~ e^{nx}/(nΓ(n)) there, and b′ − b as x → b. Since |g′| = |d| g, E|g′(A)B| ≤ |d| sup|B| E g(A), and E g(A) = e^{d E X_b} E[e^{−dX_b}] is finite by step 2. So every expectation below exists.
   - Taking expectations, with E B = 0, gives E g(A + B) ≥ E g(A) + Cov(g′(A), B).
   - g′ is increasing (g″ = d²e^{−dx} > 0) and A is increasing in Y, so g′(A) is non-decreasing in Y. B is strictly increasing in Y. Chebyshev's covariance inequality therefore gives Cov(g′(A), B) ≥ 0.
   - B is non-degenerate, so the tangent inequality is strict with positive probability, and E g(A + B) > E g(A).
   - That is, D̄(u′) > D̄(u) for u′ > u, for either sign of d.
5. **Limits.** D̄(u) = ln[γ(m, u)/γ(n, u)] + d E[ln U | U < u].
   - As u → ∞, γ(a, u) → Γ(a) and, by dominated convergence, E[ln U | U < u] → ψ(n). So D̄ → ln Γ(m) − ln Γ(n) + dψ(n) = H_tot.
   - As u → 0, γ(a, u) = (u^a/a)(1 + O(u)), so ln[γ(m, u)/γ(n, u)] = −d ln u + ln(n/m) + O(u). Write E[ln U | U < u] = ln u + E[ln W], with W = U/u given U < u. W has density proportional to w^{n−1}e^{−uw} on (0, 1); for u ≤ 1 it is bounded by n e w^{n−1}, so by dominated convergence E[ln W] → ∫₀¹ n w^{n−1} ln w dw = −1/n.
   - Hence D̄(u) → ln(n/m) − d/n = ln(n/m) + m/n − 1, which is KL(Beta(n, 1) ‖ Beta(m, 1)) (`docs/theory.md` §2(d)). ∎

Check: on a 60-point grid of u in [10⁻⁴, 10³] for eight pairs, no decrease larger than 10⁻¹² occurred. The largest downward step, 1.377 × 10⁻¹⁴ (pair (2, 6)), is quadrature rounding where D̄ has reached H_tot. The end values match the limits. For (n, m) = (3, 1): D̄(10⁻⁴) = 0.431958 against the limit 0.431946, and D̄(10³) = 1.152421490 against H_tot = 1.152421490 (checks: group `dbar_monotone`).

With R5, every map in the orientation table is monotone, so intervals are mapped through their end points. A regression test compares the end-point images with a 65-point grid (§"Tests").

**R6. Proposition E: order statistics of a Poisson number of claims.** Let a period have N ~ Poisson(ν) claims, with i.i.d. continuous sizes from F independent of N. Let X₍ⱼ₎ be the jth largest claim; it is undefined when N < j, which happens with probability P(Poisson(ν) < j). The statements below are for t with F̄(t) > 0, so that μ(t) = νF̄(t) > 0 and P(X₍ⱼ₎ > t) = P(G_j ≤ μ(t)) > 0 for both indices.
1. For x in the interior of the support, X₍ⱼ₎ > x exactly when at least j claims exceed x. The number of claims above x is Poisson(νF̄(x)), so P(X₍ⱼ₎ > x) = P(Poisson(νF̄(x)) ≥ j) = P(G_j ≤ νF̄(x)).
2. Hence, on the event {X₍ⱼ₎ > t}, V_j = νF̄(X₍ⱼ₎) has the law of G_j given G_j < μ(t), with μ(t) = νF̄(t).
3. KL divergence is invariant under a common map that is injective on a set of full measure under both laws. The map x ↦ νF̄(x) is non-increasing and is flat only on intervals that carry no F-mass, so it is injective on a set of full measure under both laws (as in `docs/theory.md` Lemma 2.1). So the KL divergence between the residual laws of X₍ᵢ₎ and X₍ⱼ₎, each given that it exceeds t, is D̄_{i,j}(μ(t)).
4. Jointly, νF̄(X₍₁₎) < νF̄(X₍₂₎) < … are the points of a unit-rate Poisson process on (0, ν). The top r + 1 claims can therefore be simulated in O(r) operations: X₍ⱼ₎ = F̄⁻¹(G_j/ν) while G_j < ν, with G_j the cumulative sums of Exp(1) draws.

The ECOMOR retention of a treaty of order r is X₍ᵣ₊₁₎. The KL divergence between the residual laws of the retentions of treaties r and r′ above t is therefore D̄_{r+1,r′+1}(μ(t)).

Status:
- Steps 1 and 4 are the classical Poisson-process representation of the largest claims (Poisson–gamma duality and the mapping theorem).
- Step 3 is derived here as a statement about treaty retentions.

Checks (checks: group `simulation`):
- **Without truncation** (ν = 30, Exp(1) claims, 20 000 periods): νF̄(X₍₂₎) had mean 2.008 (z = 0.81) and variance 1.978 (z = −0.69), against 2. νF̄(X₍₃₎) had mean 3.003 (z = 0.24) and variance 2.971 (z = −0.69), against 3.
- **On the conditioning event**, which CS3 uses (ν = 3, t = ln 3, so μ = 1; 20 000 periods with X₍₂₎ > t):
  - νF̄(X₍₂₎) had mean 0.6046, against 0.6078 for Gamma(2, 1) truncated to (0, 1) (z = −1.82);
  - the Kolmogorov–Smirnov distance to that law was 0.008445, below the 5 % critical value 0.009603.

Values of D̄_{r+1,r′+1}(μ) (checks: group `retention_kl`):

| Treaties (r, r′) | μ = 0.5 | μ = 1 | μ = 2 | μ = 5 | μ = 10 | μ = 50 |
|---|---|---|---|---|---|---|
| (1, 2) | 0.1090 | 0.1245 | 0.1571 | 0.2367 | 0.2691 | 0.2704 |
| (2, 3) | 0.05227 | 0.05960 | 0.07623 | 0.1309 | 0.1723 | 0.1758 |
| (5, 6) | 0.01387 | 0.01538 | 0.01894 | 0.03462 | 0.06890 | 0.08564 |

At μ = 50 the values equal H_tot of the pair (for example H_tot(2, 3) = 0.2704; checks: group `dbar_monotone`).

**R7. ECOMOR oracle.** For Exp(a) claim sizes, given N ≥ r + 1, the r largest claims minus the (r + 1)th are distributed as the order statistics of r i.i.d. Exp(a) variables (memorylessness). Their sum, the ECOMOR payout, is therefore Gamma(r) with rate a. Status: classical.

Check (r = 3, a = 1, ν = 30, 20 000 periods, given N ≥ 4; checks: group `simulation`):
- seed 20261201: mean 2.969 (z = −2.56) and variance 2.953 (z = −1.10), against 3;
- seed 20261231: mean 3.007 (z = 0.54).

**R8. Necessary number of replicates to tell index n from index m.** Consider a test that uses R i.i.d. units, each with law P_n under index n or P_m under index m. Let α be its type I error under n and β its type II error under m, with α + β < 1. The data-processing inequality applied to the test's decision gives

  R ≥ max{ b(α‖1 − β)/K(P_n‖P_m), b(β‖1 − α)/K(P_m‖P_n) },

where K is the KL divergence of the law of one unit (Cover and Thomas, *Elements of Information Theory*, 2nd edition, Wiley 2006). The unit depends on what is observed. Let p_a = Γ(a, s)/Γ(a) be the probability that the record of index a exceeds t.

- **(a) Residual values only.** Each unit is one value above t: K = D_{n,m}(s) or D_{m,n}(s). Collecting R such values needs on average R/p_n sequences under index n and R/p_m under index m. That is a planning figure, not a bound: a test could also use whether each sequence exceeded t.
- **(b) One sequence per unit, recording whether its record exceeded t and, if so, its value.** By the chain rule for KL (`docs/theory.md` §2(f)), K(P_n‖P_m) = b(p_n‖p_m) + p_n D_{n,m}(s), and symmetrically for (m, n).
- **(c) One sequence per unit, recording its record value in full.** Then K = H_tot.

All three assume s known, that is, F and k known. Values for α = β = 0.05, where b(0.05‖0.95) = 2.650 nats (checks: group `replicate_bound`):

| (n, m, s) | p_n, p_m | (a) values R ≥ | (b) K_{n,m}, K_{m,n} | (b) sequences R ≥ | (c) sequences R ≥ |
|---|---|---|---|---|---|
| (2, 1, 1) | 0.7358, 0.3679 | 27.38 | 0.3568, 0.3320 | 7.983 | 6.268 |
| (2, 1, 5) | 0.04043, 0.006738 | 222.7 | 0.03984, 0.02228 | 118.9 | 6.268 |
| (3, 1, 1) | 0.9197, 0.3679 | 6.359 | 1.107, 1.120 | 2.394 | 2.300 |

At (2, 1, 5), most of the information that separates the indices is in the exceedance indicator, which is tail-probability information. The toolkit reports all three schemes and rounds R up. Other values: b(0.05‖0.80) = 1.342 and b(0.01‖0.99) = 4.503. The exact Neyman–Pearson sample size by simulation is optional item O3.

**R9. Efficiency of records-only and stopping-count designs.** Take upper records of order k, or lower records with F in place of F̄, and let p be the probability defining the coordinate.
- A full sample of N observations gives Var(ŝ) ≈ k²(1 − p)/(Np) (delta method on the binomial p̂).
- R sequences under the pass-t rule cost on average Rk/p observations (negative binomial) and give Var(ŝ) = s/R. At equal numbers of observations, the variance ratio of records-only to full sample is ln(1/p)/(1 − p). It is 1.386 at p = 0.5, 2.558 at 0.1, 4.652 at 0.01 and 6.915 at 0.001 (checks: group `efficiency`).
- The same experiment also yields the number of observations each sequence needed, which a records-only analysis discards. For k = 1 that count is geometric with mean 1/p, and the estimate p̂ = R/ΣL_j has Var(ln p̂) ≈ (1 − p)/R. At equal observations it matches the full sample. An inverse-sampling proof test (design T5 of Area 1) records exactly these counts while destroying one specimen per sequence.

Status: derived here, asymptotic, and valid for Np and R·s large; case study 4 checks it by simulation with Np ≥ 20.

**R10. Indistinguishability radius.** For one direction (n, m), the radius is 0 if H_tot(n, m) ≤ ε: the residual laws are then within ε at every threshold. Otherwise it is the s_ε that solves D_{n,m}(s) = ε (`invert_D`). The two-sided radius is the larger of the two one-sided radii; a direction whose H_tot is at most ε contributes 0, and `invert_D` is not called for it.

The asymptote |n − m|/√(2ε) is not accurate at moderate ε: for (2, 1) and ε = 0.01 the radius is 5.802, against an asymptote of 7.071. One-sided values (checks: group `radius`):

| (n, m) | ε | H_tot(n, m) | s_ε | abs(n − m)/√(2ε) | P(U_n > s_ε) | P(U_m > s_ε) |
|---|---|---|---|---|---|---|
| (2, 1) | 0.01 | 0.4228 | 5.802 | 7.071 | 0.02055 | 0.003021 |
| (1, 2) | 0.01 | 0.5772 | 5.577 | 7.071 | 0.003785 | 0.02490 |
| (3, 2) | 0.01 | 0.2296 | 6.479 | 7.071 | 0.04370 | 0.01148 |
| (2, 3) | 0.01 | 0.2704 | 6.253 | 7.071 | 0.01395 | 0.05157 |
| (3, 1) | 0.01 | 1.152 | 13.40 | 14.14 | 1.578 × 10⁻⁴ | 1.514 × 10⁻⁶ |
| (6, 1) | 0.01 | 3.743 | 36.54 | 35.36 | 8.480 × 10⁻¹¹ | 1.355 × 10⁻¹⁶ |
| (2, 1) | 0.001 | 0.4228 | 21.05 | 22.36 | 1.589 × 10⁻⁸ | 7.205 × 10⁻¹⁰ |
| (6, 5) | 0.1 | 0.09668 | 0 (H_tot ≤ ε) | — | 1 | 1 |
| (5, 6) | 0.1 | 0.1033 | 1.001 | — | 0.9963 | 0.9994 |

Two-sided radii from the same group: 5.802 for {1, 2} at ε = 0.01, 6.479 for {2, 3} at ε = 0.01, and 1.001 for {5, 6} at ε = 0.1.

For small indices (n, m ≤ 3) and for large gaps, the radius lies where the conditioning events are improbable: at most 0.044 for index n and 0.052 for index m in the table. Adjacent large indices behave differently. H_tot(51, 50) = 0.009967 and H_tot(50, 51) = 0.01003 (checks: group `radius`), so for ε = 0.01 their residual laws are within ε, or nearly so, at every threshold. The radius is therefore never printed without H_tot and both conditioning probabilities.

## Use Cases by Area

Library function names are those of `docs/api.md`. Toolkit names, prefixed `apps.`, are specified in §"Technical Plan (Architecture)". Every area uses the same subsections.

**The primary gate** (applies to every time-ordered series). Two tests are pre-registered for each series, at family-wise level α = 0.05 with the Holm correction:
- **G1:** the two-sided Mann–Kendall trend test (Kendall's τ between the series and time);
- **G2:** the two-sided lag-1 Spearman rank-autocorrelation test.

For series of at most 500 values, both use randomisation p-values from B = 9999 random permutations of the series. These are exact under exchangeability, ties included. The strict tie rule applies to record statistics.
- **Verdict.** "Not rejected" if neither test rejects, otherwise "rejected". A report never says "confirmed" or "admissible".
- **Descriptive statistics.** The record counts (upper and lower, forward and backward, k ∈ {1, 2, 3}), the two-sided record trend statistic (Foster–Stuart type) and the spacing test (k = 1) are reported as descriptive statistics with their own p-values. They do not enter the verdict. Record-count p-values use the exact law of R2 for untied series and a permutation null for tied series.
- **Ties.** Jittering within the data's resolution is a sensitivity run only.
- **Long series.** For series longer than 500 values (the Danish claim stream), G1 uses the tie-corrected normal approximation of `scipy.stats.kendalltau`. G2 uses a normal approximation whose mean and variance are estimated from 999 permutations; these are shared across within-day orders, because the multiset of values does not change.

### Area 1: Reliability and Destructive Stress Testing

#### Questions
- **Q1.1 (domain).** At the proof loads t ∈ {1.0, 1.3} (units of the data set; §"Fixed Choices"), what fraction F(t) of glass fibres breaks, and how uncertain is it?
- **Q1.2 (design).** Which test design estimates F(t) with the fewest fibres destroyed, and which with the fewest loaded? The designs:
  - **T1, full destructive testing of N fibres.** Each strength is measured; the estimate is the Weibull maximum-likelihood F(t).
  - **T2, proof test at t of N fibres.** The number of breaks is Binomial(N, F(t)).
  - **T3, record-breaking test with survivor counts** (k = 1, lower records, R sequences under the pass-t rule). Each fibre is loaded up to the current minimum breaking load. It either breaks, giving a new lower record that is measured, or survives and is right-censored at that load.
  - **T4, the same protocol, record values only.** The Poisson count of lower records at or above t.
  - **T5, inverse-sampling proof test** (R sequences). Fibres are proof-loaded at t one at a time until the first break. A fibre that survives is not destroyed, by the assumption stated under Caveats. The count L_j of fibres loaded is geometric with mean 1/F(t).
- **Q1.3 (measure, reported only).** The residual measure of lower records, D̄_{n,m}(u) with u = −k ln F(t), for (n, m) ∈ {(2, 1), (3, 1)} and k ∈ {1, 2}.

#### Inputs
- The glass-fibre strengths (data set `glass_fibres`, 63 values, no testing order).
- Fitted Weibull (two parameters, location 0), lognormal and gamma models.

#### Computation
- **Coordinate, full sample.**
  - Nonparametric: `apps.coords.coord_from_sample(x, t, k, kind="lower")` gives u and F̂(t) = #{x_i ≤ t}/N, with the Clopper–Pearson interval.
  - Parametric: `apps.fitting.fit_parent(x, "weibull")`, then `apps.fitting.bootstrap_fits(model, B, rng=...)`, then `apps.coords.coord_from_fit(model, t, k, kind="lower", fits=...)`. The replicates are shared by every (t, k).
- **Measure.**
  - `apps.transforms.measure_from_coord(coord, n, m)` calls the library's `D_past(n, m, u)` at the coordinate and at the two end points of its interval.
  - For a fitted parent, `apps.transforms.lower_residual_kl(parent, n, m, k, t)` composes `Parent.u_of_t` with `D_past`.
- **Designs T1–T5.** `apps.studies.simulate_destructive_designs(parent, t, designs, sizes, reps, rng=...)` simulates them from the fitted Weibull and, separately, from the fitted lognormal. It records fibres loaded and destroyed and the estimate and interval of each design. The estimators:
  - T3: the product limit `apps.fitting.product_limit_from_records`, and the parametric `apps.fitting.fit_from_records(seqs, "weibull", use_times=True)`, whose times give the survivor counts;
  - T4: `apps.coords.coord_from_sequences`, and the values-only `fit_from_records(seqs, "weibull")` (RMSE only);
  - T5: `apps.coords.coord_from_counts` on the simulated counts (`apps.coords.coord_from_stopping_counts` for observed sequences);
  - intervals: T1 and the parametric T3 use Wald intervals for F(t) from `FittedModel.cov` by the delta method, on the logit scale; T2 uses Clopper–Pearson, the T3 product limit its Greenwood interval, T4 Garwood, and T5 the exact negative-binomial interval;
  - analytic rows of Table 1.3: T2, T4 and T5 from R9. T1 from the Weibull Fisher information: with w = c ln(t/λ), Var F̂(t) ≈ (e^{w − eʷ})² (1.10866 − 0.51404 w + 0.60793 w²)/N. The coefficients are the inverse of the information I = [[1, 1 − γ_E], [1 − γ_E, (1 − γ_E)² + π²/6]] of the log-strength (smallest extreme value) model in (ln λ, 1/c). A simulation of 4000 replicates (N = 200, c = 5, seed 20261201) gave standard deviations of F̂(t) 0.989 and 1.005 times this value at F(t) = 0.1 and 0.5. T3 has no analytic row; its row reads "simulation only".
- **Matched parents.** `apps.checks.matched_parents(t=1.0, p=F̂(1.0), families=[("weibull", {"c": 2}), ("lognormal", {"sigma": 1}), ("gamma", {"a": 2})], kind="lower")`, with the B1 and B10 lives of each.

#### Estimation of F(t) and u

| | nonparametric | parametric |
|---|---|---|
| full sample | binomial F̂(t), exact Clopper–Pearson (T2; T1 data) | Weibull maximum likelihood from all N strengths (T1), parametric bootstrap |
| records only | T3: product limit (Kaplan–Meier) on breaks and survivors, Greenwood interval with the log–log transform (`scipy.stats.ecdf`), approximate; T4: Poisson count of lower records ≥ t, Garwood interval; T5: geometric stopping counts, exact negative-binomial interval | T3: record-breaking likelihood Σ ln f(r_i) + c_i ln F̄(r_i), where c_i fibres survived load r_i before the next break (Samaniego and Whitaker 1986); T4: values-only record likelihood |

#### Uncertainty
- Exact intervals, mapped by their end points to u and to D̄:
  - Clopper–Pearson (T1 data, T2);
  - Garwood (T4);
  - the exact negative-binomial interval (T5): the Clopper–Pearson form with beta quantiles, for R breaks in ΣL_j trials.
- Greenwood (T3, approximate). Its coverage is checked in CS4.
- Parametric bootstrap (B = 999 refits) for the Weibull fit to the data.
- Design comparison: the relative root-mean-square error of F̂(t), and the coverage and mean width of each design's interval. Both metrics are defined when F̂(t) = 0.

#### Outputs
Tables 1.1–1.4 and Figures 1.1–1.3 (§"Case Studies").

#### Decision supported
Which design to use, and how many fibres, to estimate F(t) at a proof load. With p = F(t) and k = 1, R1 and R9 give the expected answer before any simulation:
- **T2 and T5.** Var(ln F̂) ≈ (1 − p)/(number destroyed) for both: T2 destroys Np fibres on average, and T5 destroys R. They are equal per fibre loaded and per fibre destroyed.
- **T3.** In a record-breaking sequence, every fibre before the final break is known to exceed t: a survivor exceeded a load at least t, and a record that did not end the sequence was at least t. T3's data therefore contain T5's counts, and T3 is at least as informative about F(t). But it destroys on average 1 + u fibres per sequence, against 1 for T5.
- **T4.** Var(û) = u/R. It is less precise than T5 by about the factor u/(1 − p).

At a single proof load, the inverse-sampling proof test T5 (or T2) is therefore the design to use. The record-breaking designs T3 and T4 are worth their extra destroyed fibres only when F is wanted at several loads, since one sequence measures F at every load it passes. (Computed later, D86: record counts (T4) beat only separate tests at many loads, and never one proof test to the highest load with the breaking loads recorded; the designs that record the values of the records (T3, T3/ML) cost about as much as that test or less.) The simulation checks these expectations at two sizes per design; it is not the source of the conclusion.

#### What the measure adds here
- At a fixed load, D̄ is a function of F(t) alone; it adds no statistical information.
- The coordinate u, the expected number of lower records at or above t, is the extra number of fibres a record-breaking sequence destroys, compared with T5.
- The matched-parents panel shows that equal D̄ goes with different B1 lives, and Table 1.4 reports by how much.

#### Caveats
- The data set has no testing order, so gates G1 and G2 do not apply; only the tie summary does.
- Values are given to two decimals and repeat. The strict record rule is used, with a jitter sensitivity run.
- Designs T2–T5 assume that loading a surviving fibre does not weaken it.
- With 63 values, the design comparison rests on fitted models; results are shown for two families.

### Area 2: Climate and Hydrology Record Extremes

#### Questions
- **Q2.1 (gate, a result in its own right).** Is each annual-maximum series consistent with i.i.d. sampling, by the primary gate? How do the record statistics and the gate tests compare in power (Figure 2.2)?
- **Q2.2 (domain, fixed thresholds; Template F).** At absolute levels fixed before the data are fetched (§"Fixed Choices"), what are F̄(t), s and the probability that the current record (k = 1) is broken by a value above t within L ∈ {10, 30} years, 1 − F(max(t, x))^L? This probability is model-based, with a bootstrap interval; it uses F, not the measure.
- **Q2.3 (domain, data-chosen thresholds; Template D).** For series whose gate is not rejected:
  - the T-year levels t̂_T for T ∈ {10, 50, 100}, with intervals;
  - the data-free value D_{n,m}(k ln T), printed once;
  - the bootstrap distribution of the true exceedance probability at t̂_T.
- **Q2.4 (Venice).**
  - Does the gate reject on the raw series, as the known trend predicts?
  - After a fit with a linear trend in location, does the gate reject on the standardised residuals?
  - How do the J-largest fits (J = 1, 2, 3, the r-largest method of Smith 1986) change the interval for the 2011 level t_100?

#### Inputs
- **Required.**
  - `fort_collins_precip`: daily precipitation 1900–1999, which gives 100 annual maxima.
  - `venice`: the ten largest sea levels per year, 1887–2011 (`venice2`).
- **Optional** (network; item O4).
  - `ghcn_daily`: annual maxima of TMAX at USC00053005 (Fort Collins) and of TMAX and PRCP at USW00094728 (New York Central Park), to 2025. The Fort Collins PRCP series is not used, because the required `Fort` series probably comes from the same gauge.
  - `usgs_daily`: water-year maxima of daily mean discharge at USGS-01646500.
  - If an optional set cannot be fetched, its sections are skipped, and the report and `run_log.txt` say so.

#### Computation
- **Annual maxima.** `apps.extremes.annual_maxima(dates, values, min_fraction=0.9)`. Years with less than 90 % valid days are dropped and listed.
- **Gate.**
  - `apps.checks.gate(x, alpha=0.05, B=9999, rng=...)`, which runs G1 and G2 with Holm.
  - Descriptive statistics: `apps.checks.record_count_test`, `apps.checks.record_trend_test` and `apps.checks.tie_summary`; `apps.checks.spacing_test` for the k = 1 records against the GEV fit.
- **Fits.**
  - `apps.fitting.fit_parent(maxima, "gev")`, using `scipy.stats.genextreme` through the library's `FromScipy`, and `apps.fitting.bootstrap_fits(model, B=999, rng=...)`, whose replicates every later step shares.
  - `apps.fitting.fit_rlargest_gev(top, J, trend=True, years=...)`.
- **Coordinates and levels.**
  - Fixed levels: `apps.coords.coord_from_sample(maxima, t, k)` (exact) and `apps.coords.coord_from_fit(model, t, k, fits=...)` (bootstrap).
  - Return levels: `apps.extremes.return_level(model.parent, T)`, with `apps.extremes.return_level_interval(fits, T)`.
  - The true exceedance probability at t̂_T: `apps.extremes.true_exceedance_at_estimate(model, fits, T)`. For each replicate it evaluates the original fit's F̄ at that replicate's t̂_T, with the original fit standing in for the true parent (the parametric bootstrap principle).
- **Record-breaking probability.** `apps.extremes.record_break_probability(model.parent, x, t, L)` = 1 − F(max(t, x))^L, with `apps.extremes.record_break_interval(fits, x, t, L)`.
- **Measure.**
  - `apps.transforms.measure_from_coord` at the fixed levels;
  - `apps.transforms.return_period_measure(n, m, k, T)` = the library's `D(n, m, k·ln T)`, printed once (Table 4.6).

#### Estimation of F̄(t) and s

| | nonparametric | parametric |
|---|---|---|
| full series | empirical F̄(t) at the fixed levels, exact Clopper–Pearson | GEV; J-largest GEV with trend (Venice); parametric bootstrap from `model.sample` |
| records only | not possible: there is one sequence per series (R = 1), and the pass-t rule does not hold for a fixed-length series (R3); the code refuses | k = 1 record likelihood with record times and the censored final run (the correct likelihood for a fixed-length series), with a two-parameter Gumbel model and standard errors from the observed information; shown against the full-series Gumbel fit to show what records alone lose; skipped if fewer than 5 records |

#### Uncertainty
- Exact Clopper–Pearson at the fixed levels.
- Parametric bootstrap (B = 999) for return levels and record-breaking probabilities.
- Randomisation p-values (B = 9999) for G1 and G2. For the descriptive record counts, exact Poisson-binomial p-values for untied series and permutation p-values for tied ones.
- Return-level and record-breaking intervals are always labelled "approximate (parametric percentile bootstrap)". CS4 gives a rough coverage check of the 100-year GEV level from 100 values (Table 4.4), with its Monte Carlo standard error.

#### Outputs
Tables 2.1–2.7 and Figures 2.1–2.5 (§"Case Studies").

#### Decision supported
For each series, whether a stationary analysis can be reported. The verdict follows the primary gate:
- **"Not rejected":**
  - the levels t̂_T with their intervals;
  - the probabilities at the fixed levels;
  - the chance that the current record is broken above them within 10 or 30 years.
- **"Rejected":** non-stationarity is the finding. No stationary return levels are reported for that series. For Venice, the trend-in-location model is reported if its residual gate is not rejected.

#### What the measure adds here
- At a return-period threshold, the measure is the data-free value D(k ln T). For example D_{3,1}(ln 100) = 0.06742, and D_{3,1}(2 ln 100) = 0.02008 for k = 2 (checks: group `return_period`).
- At the fixed levels it is a function of F̄(t).
- Trend detection comes from G1, not from H or from record counts.

#### Caveats
- **Ties.** GHCN values are in tenths of °C and tenths of mm. The resolution of the `Fort` series is read from the data by `tie_summary`.
- **Data quality.**
  - Station moves and inhomogeneities are not corrected. They can trigger G1, and the report says so.
  - Provisional USGS values are kept and flagged by their `approval_status`.
  - River regulation at the USGS gauge is noted in its data card.
- **Low power.** One sequence gives about five records per 100 years (R2), so record statistics have low power (Figure 2.2).

### Area 3: Insurance Large Claims (LCR and ECOMOR Treaties)

#### Questions
- **Q3.1 (gates).** One Holm family per portfolio, at α = 0.05:
  - **G1** on the claim stream: Kendall's τ between claim size and date (Danish) or year (Secura). Shared dates and years are ties in time, which τ-b handles.
  - **G2** on the claim stream (Danish only): the lag-1 rank autocorrelation. Claims on the same date are put in random order 200 times, and the largest p-value is used, which is conservative. Secura has only years, so G2 is not defined for it and is omitted with a note.
  - **Dispersion** of the yearly counts at each level t ∈ {1, 10, 20, 50} million DKK (1 is the reporting threshold), or {1.2, 2.5, 5, 7.5} million EUR for Secura. The test is the exact conditional (multinomial) Monte Carlo test with B = 9999, and its alternative is overdispersion.
- **Q3.2 (domain).** For an ECOMOR treaty of order r ∈ {1, …, 10}, and for LCR:
  - the expected annual payout;
  - its median and 90 % quantile;
  - its standard deviation, where it is finite.
- **Q3.3 (measure; Template F).** At the levels t ∈ {10, 20, 50} million DKK, and {2.5, 5, 7.5} million EUR for Secura:
  - μ(t), the expected number of claims above t per year;
  - F̄(t) for a claim above the reporting threshold;
  - the retention measure D̄_{r+1,r′+1}(μ(t)) (Proposition E) for (r, r′) ∈ {(1, 2), (2, 3), (5, 6)}.

  A level with no exceedances prints "no exceedances" and no measure row.
- **Q3.4 (what it cannot do).** A generalised Pareto (GPD) tail and a lognormal tail matched at μ(20) have the same retention measure but different ECOMOR premiums.

#### Inputs
- `danish_fire`: 2167 dated losses above 1 million DKK, 1980–1990, inflation-adjusted to 1985.
- `secura`: 371 automobile claims above 1.2 million EUR, 1988–2001, with year (replication).

#### Computation
- **Gates:** `apps.checks.gate(sizes, time=dates, extra=[dispersion tests], within_period_orders=200, rng=...)` and `apps.checks.tie_summary`. The time-ordered k-record counts are descriptive monitoring statistics (R2).
- **Data payouts:** `apps.insurance.period_order_statistics(sizes, periods, r)`, `apps.insurance.ecomor_payout(top, r)` and `apps.insurance.lcr_payout(top, r)` give the empirical yearly payouts.
- **Model.**
  - ν̂ is the number of claims per year.
  - `apps.fitting.fit_gpd_tail(x, threshold=10.0, periods=years)` gives a spliced parent, empirical below 10 and GPD above, with the claim rate. Sensitivity runs use thresholds 5 and 20; for Secura the thresholds are 2.5, then 2.0 and 3.5.
- **Premiums.**
  - `apps.insurance.ecomor_premium(model.parent, nu, r_max=10, n_periods=..., rng=...)` returns every order r ≤ 10 for both treaties from one O(r) simulation, `apps.insurance.simulate_top_claims` (R6, step 4).
  - Their uncertainty comes from two bootstraps, both always reported:
    - the parametric bootstrap of (ν, GPD) through `model.sample`, which redraws the yearly counts as Poisson (label "Poisson model");
    - the year-block bootstrap `apps.insurance.year_block_bootstrap`, which resamples whole years and refits (label "approximate: 11 blocks" for the Danish data).
- **Coordinate.**
  - `apps.coords.coord_from_exceedances(n_exceed, periods=11, t=t, n_total=2167)`: exact Garwood for μ, plus Clopper–Pearson for F̄(t) among claims above the reporting threshold.
  - The year-block interval for μ, always printed beside it.
  - Model-based μ: `apps.coords.coord_value_from_parent(model.parent, t, kind="poisson", nu=ν̂)`.
- **Measure.** `apps.transforms.retention_from_coord(coord, r1, r2)`. This is `measure_from_coord(coord, r1 + 1, r2 + 1)`, and gives the end-point interval and both conditioning probabilities. The numeric `retention_kl(r1, r2, mu)` draws the data-free curves of Figure 3.3.
- **Matched tails.** `apps.checks.matched_parents(t=20, p=μ̂(20), families=[("genpareto", {"xi": ξ̂}), ("lognormal", {"sigma": 1.0})], kind="poisson", nu=ν̂)`. Their premiums are computed with `xi=ξ̂` (GPD) and `xi=0` (lognormal).

#### Estimation of F̄(t) and μ

| | nonparametric | parametric |
|---|---|---|
| full sample | exceedance counts per year: exact Garwood interval for μ (Poisson model) and year-block interval; Clopper–Pearson for F̄(t) | GPD tail above the threshold with ν̂; parametric bootstrap of (ν, GPD) and year-block bootstrap |
| records only | not used for inference (one sequence); time-ordered record counts are descriptive | not used (one fixed-length sequence; see Area 2) |

#### Uncertainty
- For μ: exact Garwood, labelled "Poisson model", and the year-block interval, labelled "approximate". The Garwood interval is mapped by its end points to D̄.
- For premiums: both bootstraps with B = 199, and the Monte Carlo standard error of each simulated mean where the variance is finite.

#### Outputs
Tables 3.1–3.5 and Figures 3.1–3.4 (§"Case Studies").

#### Decision supported
The treaty order r through its expected annual cost and spread, and ECOMOR compared with LCR. Three rules govern the output:
- **Heavy tails.**
  - If the fitted GPD shape is ξ̂ ≥ 0.5, the payout variance is infinite. Standard deviations and Monte Carlo standard errors of means are not reported; the median and 90 % quantile are, with order-statistic standard errors.
  - If 0.25 ≤ ξ̂ < 0.5, means are reported with the note "Monte Carlo error unstable (infinite fourth moment)".
  - If ξ̂ ≥ 1, the expected payout is infinite and no mean premium is reported.
  - Bootstrap replicates with ξ ≥ 0.5 and with ξ ≥ 1 are counted, and their fractions are printed.
- **Rejected gate.** If the Holm family rejects, premiums appear only in a section labelled "sensitivity: stationarity or Poisson counts rejected", and the gate result is the primary output.
- **Dispersion.** Whichever test result occurs, both intervals for μ are shown, so the choice of interval does not depend on a low-power test (11 years).

The retention measure only says how distinguishable two treaties' random retentions are above a level. The treaty order is set by contract, so no decision rests on it. It does not price a treaty, as the matched-tails panel shows.

#### What the measure adds here
An exact, distribution-free reading at a retention level defined by its expected exceedance count μ, under Poisson counts independent of sizes. At the same μ, the retention measure is the same for every claim-size law (R6).

#### Caveats
- **What the data cover.** The Danish data hold only claims above 1 million DKK, so F is the law of those claims and ν is their rate. The data are inflation-adjusted to 1985 values by their source; no further adjustment is made. Claims from one fire event may be dependent, and several claims share a date.
- **Secura.** The package documentation (ReIns 1.0.16, consulted on 2026-12-01) describes a data frame of 371 observations with two variables, year and size. If the fetched object has no year column, the Secura sections are limited to marginal tail fits and exceedance fractions, and the data card says so. The Secura share of M5 then scores 0, with the reason recorded.

### Area 4: Domain-Neutral Record Design and Model Checking

#### Questions
- **Q4.1 (choosing n, m, k, t).**
  - From which coordinate value are the residual laws of indices n and m within ε nats (R10)?
  - How probable are the conditioning events of both indices there?
  - How do k and t trade off along the isolines s = kΛ(t) = constant?
- **Q4.2 (replicates; R8).** How many replicate units are at least needed to tell index n from index m, under the three observation schemes?
- **Q4.3 (inversion; Corollary C; Template D).**
  - Which threshold t* gives a target information level h of the upper residual measure? How sensitive is it (κ for F̄, and dt*/d ln h for t*)? Does a distribution-free interval for t* exist? Such an interval needs order statistics on both sides of the quantile level.
  - Read-back: read the review's reference values (`tests/data/appendix_a_values.csv`) back to F̄(t), and compare with the true F̄(t) of their parents.
- **Q4.4 (calibration).** Do the intervals cover? The routes checked are the ten of `apps.studies.ROUTES` (§"Technical Plan (Architecture)"):
  - Clopper–Pearson mapped to D (full sample, upper) and to D̄ (lower);
  - Garwood mapped to D under a declared pass-t rule, and its failure on fixed-length sequences (R3);
  - the negative-binomial interval of stopping counts (T5);
  - the Greenwood product-limit interval of the record-breaking test (T3);
  - Garwood for μ (claims);
  - the nonparametric bootstrap of the coordinate (`coord_bootstrap`);
  - the parametric bootstrap (Weibull, N = 50), and a rough check of the GEV 100-year level from 100 values.
- **Q4.5 (efficiency).** Records-only, stopping-count and full-sample designs: the R9 formulas against simulation, with Np ≥ 20: cells p ∈ {0.05, 0.2} × N ∈ {400, 2000}, 1000 repetitions per design and cell.
- **Q4.6 (Proposition A).** Three parents with equal F̄(t*): their H(t) curves cross at t*, and their quantiles differ.
- **Q4.7 (unknown index).** When the early records of a series are missing, the index of an observed record is uncertain. How large is the log-score penalty D_{n+j,n}(s) of assuming index n when the true index is n + j? Examples (checks: group `index_offset`):
  - D_{2,1}(1) = 0.1050 and D_{2,1}(5) = 0.01275;
  - D_{6,5}(5) = 0.02838;
  - D_{4,1}(1) = 1.086.

#### Inputs
- Library parents: `Exponential`, `Weibull`, `FiniteRange`, `PowerFunction`, and `FromScipy` for lognormal and GEV.
- `tests/data/appendix_a_values.csv`.

#### Computation
- `apps.design.indistinguishability_radius`, `apps.design.replicates_lower_bound` and `apps.design.index_offset_table`.
- `apps.design.threshold_for_information`, which uses `invert_D` and `condition_number` (upper records only), and `apps.coords.quantile_from_sample`.
- `recover_survival` for the read-back.
- `apps.design.efficiency_table`.
- `apps.studies.coverage_study(route, cells, reps, rng=...)` for each route, built on `apps.sequences`, `apps.coords`, `apps.fitting` and `estimate_residual_kl`.
- `apps.checks.matched_parents`.

#### Estimation
Every route of the estimation tables of Areas 1–3 is run on synthetic data with known truth. Bias, interval coverage and interval width are compared.

#### Uncertainty
Each estimated coverage is printed with its Monte Carlo standard error, sqrt(p(1 − p)/reps).

#### Outputs
Tables 4.1–4.6 and Figures 4.1–4.6.

#### Decision supported
Whether the measure can answer a given question at all; if it can, which (n, m, k, t) and how many replicates are needed. The toolkit states when it cannot, for example when:
- the radius lies where a conditioning probability is below 10⁻³;
- H_tot ≤ ε, so no threshold is needed;
- no distribution-free interval for t* exists.

#### What the measure adds here
- The design numbers of A2–A4: reference values, the radius, the replicate bounds, the threshold for a target h, and the index-offset penalty.
- These are functions of the coordinate and of (n, m, k), computed without data.

#### Caveats
- All truths are synthetic.
- Coverage estimates carry Monte Carlo error.
- The read-back is a numerical round trip of the library's own reference values, not an audit of independent publications.

## Fixed Choices

Every threshold, order and resampling size below is fixed in this design, before any data are fetched. Each is a module constant of its case study and is listed in its `provenance.csv`. A threshold not in this table, or one computed from the data, is reported under Template D.

| Choice | Value | Basis |
|---|---|---|
| CS1 proof loads t | 1.0 and 1.3 (data units; the unit is recorded from the help page at fetch) | inside the strength range of the glass-fibre data, from general knowledge of the data set before fetch |
| CS1 orders and pairs | k ∈ {1, 2}; (n, m) ∈ {(2, 1), (3, 1)} | the smallest non-trivial cases |
| CS1 design sizes | analytic table (R9): T1, T2 at N ∈ {20, 50, 100, 200, 500} fibres, T3–T5 at R ∈ {2, 5, 10, 20, 50} sequences; simulation check at N ∈ {50, 500} and R ∈ {5, 50} | spans small laboratory series to large programmes; the simulation checks the formulas, it does not replace them |
| CS2 absolute levels | Fort Collins annual maximum daily precipitation 2.0 and 3.0 in; Venice annual maximum 140 and 160 cm; GHCN TMAX 35 and 37 °C (both stations); GHCN PRCP 100 and 150 mm (Central Park); USGS 01646500 100 000 and 200 000 ft³/s | round values in the upper part of each series' range, from general knowledge of the climatology before fetch; the report states this basis |
| CS2 return periods and horizons | T ∈ {10, 50, 100}; L ∈ {10, 30} years | conventional choices |
| CS2 power study | N = 100; linear trends 0 to 0.02 standard deviations per year in 6 steps; Gumbel noise | a slope of 0.02 SD per year is 2 SD over the series; a reviewer's rough estimate puts Mann–Kendall power near 1 there, and Figure 2.2 measures it |
| CS2 matched parents | GEV with the fitted ξ̂ and σ̂, Gumbel with the fitted σ̂, and lognormal with σ = 0.5, matched at the fixed Fort Collins level 3.0 in with the empirical F̄(3.0) (2.0 in if no annual maximum exceeds 3.0 in) | settings fix all parameters but the solved one (§"Technical Plan (Architecture)", `matched_parents`); a fixed level keeps the figure independent of the gate result, and the fitted values serve only as shape settings |
| CS2 orders | k ∈ {1, 2, 3} (record statistics); J ∈ {1, 2, 3} (Venice r-largest) | a conservative choice: the r-largest model assumes that the J largest values of a year come from separate, independent events |
| CS3 GPD threshold | Danish 10 million DKK (sensitivity 5 and 20); Secura 2.5 million EUR (sensitivity 2.0 and 3.5) | taken from prior analyses of these data sets (for the Danish data, McNeil 1997, *ASTIN Bulletin* 27(1), 117–137, whose bibliographic details and use of these data were confirmed by web search on 2026-12-01; for Secura, Beirlant et al. 2004). That these analyses used these thresholds is from general knowledge and is checked in P0 |
| CS3 retention levels | Danish t ∈ {10, 20, 50} million DKK; Secura t ∈ {2.5, 5, 7.5} million EUR | the GPD threshold and two higher round values; for Secura the third level is kept below the largest claims as recalled by a reviewer (about 8 million EUR, unverified); a level with no exceedances prints "no exceedances" and no measure row |
| CS3 matched tails | GPD with the fitted ξ̂ against lognormal with σ = 1, both matched at μ(20) | one light and one heavy tail |
| CS3 treaties | r ∈ {1, …, 10}; pairs (r, r′) ∈ {(1, 2), (2, 3), (5, 6)} | small and moderate orders; the simulation cost grows linearly in r |
| Gate | G1 and G2 at α = 0.05 with Holm; B = 9999 permutations | pre-registered; see §"Use Cases by Area" |
| Bootstraps on data | B = 999 for Weibull and GEV refits; B = 199 for the r-largest GEV, the spacing test and premiums (both bootstraps); quick mode is exempt from the B ≥ 199 floor | the cost table of §"Case Studies" |
| Root seeds | CS1 20261201, CS2 20261202, CS3 20261203, CS4 20261204 | fixed; each section's stream from `SeedSequence(seed, spawn_key=(stable_hash(section),))` |
| Interval level | 0.95 throughout | convention |

## Data Sources

No third-party data are committed to the repository. The fetcher downloads each data set into `data/cache/` (ignored by git) and records a manifest row with its SHA-256. It also writes a data card. The data cards and the manifest are committed.

Committed result files contain derived quantities only, never individual observations (§"Technical Plan (Architecture)", report layer).

**Obtainability in this session.** Every sandboxed kernel of this design session failed to start, with a sandbox start-up error on each of 7 attempts, so no download could be executed. Each source below was checked against its own documentation by web search on 2026-12-01. The first implementation task (phase P0) is `python -m krecord_kl.apps data fetch --all`. It records the outcome per data set in the manifest, including the CRAN package versions and `License` fields. A case is re-scoped before any code is written for it if its data cannot be fetched.

| ID | Content | Source and citation | Access method | Size (documented) | Licence or terms | Host | Status |
|---|---|---|---|---|---|---|---|
| `glass_fibres` | breaking strengths of 1.5 cm glass fibres | CRAN package `ismev`, data set `glass`; Smith and Naylor (1987), *Applied Statistics* 36, 358–369 (the `ismev` help page prints 358–396) | CRAN source tarball, member `ismev/data/glass.*` | 63 values (CRAN reference manual) | package `License` field, recorded from DESCRIPTION at fetch; the data were published in a journal article | cran.r-project.org | required |
| `venice` | the ten largest sea levels per year (cm) | CRAN package `evd`, data set `venice2` (1887–2011; `venice`, 1931–1981, is its subset); Smith (1986), *Journal of Hydrology* 86, 27–43; named in the user's brief | CRAN source tarball, member `evd/data/venice2.*` | 125 × 10; 1935 has six values and 1922 only the maximum (CRAN reference manual) | DESCRIPTION `License`, recorded at fetch | cran.r-project.org | required |
| `fort_collins_precip` | daily precipitation at one Fort Collins, Colorado gauge (inches) | CRAN package `extRemes`, data set `Fort`; Katz, Parlange and Naveau (2002), *Advances in Water Resources* 25, 1287–1304 | CRAN source tarball, member `extRemes/data/Fort.*` | 36 524 rows; columns obs, tobs, month, day, year, Prec (CRAN reference manual) | GPL (≥ 2) as listed for the package; DESCRIPTION recorded at fetch | cran.r-project.org | required |
| `danish_fire` | dated fire losses above 1 million DKK, 1980–1990, inflation-adjusted to 1985 (million DKK) | CRAN package `fitdistrplus`, data set `danishuni`; collected at Copenhagen Reinsurance | CRAN source tarball, member `fitdistrplus/data/danishuni.*` | 2167 rows; columns Date, Loss (CRAN reference manual) | DESCRIPTION `License`, recorded at fetch; the help page names the reinsurer as the original source | cran.r-project.org | required |
| `secura` | automobile claims above 1.2 million EUR, 1988–2001, inflation-corrected (EUR) | CRAN package `ReIns`, data set `secura`; Beirlant, Goegebeur, Segers and Teugels (2004), *Statistics of Extremes*, Wiley | CRAN source tarball, member `ReIns/data/secura.*` | 371 rows; columns year, size (`man/secura.Rd`) | DESCRIPTION `License`, recorded at fetch | cran.r-project.org | required |
| `ghcn_daily` | daily TMAX (tenths of °C) at USC00053005 (Fort Collins, CO) and USW00094728 (New York Central Park), and daily PRCP (tenths of mm) at USW00094728, to 2025-12-31 | NOAA NCEI, GHCN-Daily version 3 (Menne et al. 2012, *Journal of Atmospheric and Oceanic Technology* 29, 897–910) | `https://www.ncei.noaa.gov/pub/data/ghcn/daily/by_station/<ID>.csv.gz`, with fields per [readme-by_station.txt](https://www.ncei.noaa.gov/pub/data/ghcn/daily/readme-by_station.txt) (ID, date YYYYMMDD, element, value, M, Q and S flags, observation time); station metadata from `ghcnd-stations.txt` | known after fetch | US federal data, no copyright in the US (17 U.S.C. §105); US stations only, because the [GHCN-Daily readme](https://www.ncei.noaa.gov/pub/data/ghcn/daily/readme.txt) notes redistribution limits on some non-US data | www.ncei.noaa.gov (needs a network grant) | optional (O4) |
| `usgs_daily` | daily mean discharge (ft³/s) at USGS-01646500 | USGS Water Data APIs, collection `daily`, parameter 00060, statistic 00003 | `https://api.waterdata.usgs.gov/ogcapi/v0/collections/daily/items?monitoring_location_id=USGS-01646500&parameter_code=00060&statistic_id=00003&f=csv&limit=50000`, paged | known after fetch | US federal data; provisional values may be revised | api.waterdata.usgs.gov (needs a network grant) | optional (O4) |

Notes:
- **Fort Collins.** The `extRemes` gauge and GHCN station USC00053005 are probably the same Colorado State University gauge. The GHCN precipitation of that station is therefore not used; only its TMAX is (optional).
- **USGS services.** USGS retires the legacy WaterServices in the first quarter of 2027, after a decommissioning campaign from November 2026 to February 2027 ([USGS notice of 7 January 2026](https://waterdata.usgs.gov/blog/api-waterservices-decom/)). One guide gives 22 February 2027 as the shut-down date. Only the new Water Data APIs are used.

**Access and security rules.**
- **All downloads.**
  - The fetcher uses `urllib.request` with its default user agent and one opener per data set.
  - A redirect handler follows a redirect only to an HTTPS URL on the data set's `host`, and refuses any other.
  - Every download is streamed to a temporary file in the cache under a byte cap: 100 MB for a CRAN tarball, 200 MB for a GHCN file, 200 MB in total for the USGS pages.
  - The SHA-256 is computed and compared with the manifest, and only then is the file moved into place. A failed or drifting download therefore never replaces a cached file.
- **CRAN.**
  - `DatasetSpec` holds the package version expected at design time, which is recorded as unknown until P0. The first fetch reads `https://cran.r-project.org/src/contrib/PACKAGES` for the current `Version` and `MD5sum`, downloads `src/contrib/<pkg>_<version>.tar.gz`, checks the MD5 sum, and writes the version, the MD5 and the SHA-256 to the manifest.
  - Later fetches download that pinned version. They try `src/contrib/` first and `src/contrib/Archive/<pkg>/` once CRAN has moved on, and check the pinned SHA-256; Archive files have no published MD5.
  - For CRAN, the hash of the raw tarball is the authority.
  - The tarball is read in memory with `tarfile`. Only an allowlist of members is read (`<pkg>/DESCRIPTION`, `<pkg>/data/<name>.*`, `<pkg>/man/<name>.Rd`), with `extractfile`, each capped at 50 MB. Member names with `..` or a leading `/` are rejected. Nothing is extracted to disk, except that `read_rda_object` writes one `.rda` member to a temporary file in `workdir` for `rdata` and deletes it after parsing.
  - `.rda` and `.RData` members are parsed with the pure-Python, MIT-licensed `rdata` package, and `.csv` and `.txt` members with the `csv` module. Other formats raise an error that names the format, for P0 to resolve.
  - The `License` field of `DESCRIPTION` and the source paragraph of `man/<name>.Rd` are copied into the data card.
- **GHCN-Daily.**
  - The `.csv.gz` file is decompressed as a stream and read line by line. Only the rows of the needed station, elements and years are kept, so memory stays far below the process limit.
  - Rows with a non-blank quality flag are dropped, values are scaled to °C and mm, and a year is kept if at least 90 % of its days are present.
  - The processed extract ends at 2025-12-31. The raw file changes as NOAA appends days, so for GHCN the hash of the processed extract is the authority. Quality-control revisions can change that hash, and `DataDrift` detects it.
- **USGS.**
  - Pages are followed by their `next` links. Each link must be an HTTPS URL on `api.waterdata.usgs.gov`.
  - The approval status is kept as a column.
  - The processed extract ends on 2025-09-30, the end of water year 2025, and its hash is the authority.
  - If the service requires an API key, it is read from the environment variable `USGS_API_KEY`. It is sent with `Request.add_unredirected_header("X-Api-Key", ...)`, so it is never forwarded on a redirect, and it is never placed in a URL or written to a file.
- **Processed files.** They are written by the toolkit's own writer: the `csv` module, a fixed column order, LF line endings, and floats as `repr` (17 significant digits). Their hashes therefore do not depend on the pandas version.
- **First fetch.** For GHCN and USGS the first fetch is trust-on-first-use, and its SHA-256 is then pinned. For CRAN, the MD5 sum published by CRAN is checked first.
- **No synthetic stand-ins.** A data set that cannot be fetched is listed as missing; its sections are skipped, and the reason is written to the report and to `run_log.txt`. Synthetic data are used only by the tests and by `case run --synthetic`, whose reports are labelled as such.

## Critical User Journeys (CUJs)

### CUJ 1: Reproduce the four case studies
- **Given:**
  - a fresh clone and `pip install -e .[apps,plot,test]`;
  - network access to cran.r-project.org, plus www.ncei.noaa.gov and api.waterdata.usgs.gov for the optional sets.
- **When:** the user runs `python -m krecord_kl.apps data fetch --all` and then `python -m krecord_kl.apps case run all`.
- **Then:**
  - `data/manifest.csv` has one verified row per raw and processed file.
  - `results/apps/<case>/` holds:
    - `report.md`;
    - every figure and table listed in §"Case Studies", each figure with its CSV of derived values;
    - `provenance.csv`;
    - `run_log.txt`.
  - `python -m krecord_kl.apps report lint results/apps` exits with status 0.
  - A second run on the same cache, in the same environment, reproduces every table byte for byte.

### CUJ 2: An analyst's own sample
- **Given:** a CSV file with a column of strengths.
- **When:**
  - The user runs `python -m krecord_kl.apps coord --sample strengths.csv --column x --t 1.3 --k 1 --kind lower`. The output includes u, its interval and the method.
  - Adding `--measure 2 1` to the same command also prints the measure for (n, m) = (2, 1).
- **Then:** the output follows Template F, labelled "threshold supplied by the user":
  - the coordinate and its interval;
  - F(t) and its interval;
  - D̄ and its interval;
  - the conditioning probabilities of both indices;
  - the fixed sentence of the lower kind.

### CUJ 3: A records-only interval is refused when it would be wrong
- **Given:** R record sequences, one of which was observed for a fixed length (stopping ("fixed", None)), or whose declared pass level lies below t.
- **When:** `apps.coords.coord_from_sequences(seqs, t)` is called.
- **Then:** it raises `CensoredCountError`. The message:
  - names the sequence and its stopping rule;
  - explains that a fixed-length or data-selected sequence does not give a Poisson count (R3);
  - suggests `fit_from_records(..., use_times=True)` instead.

### CUJ 4: Design questions without data
- **When:** the user runs `python -m krecord_kl.apps design radius --n 2 --m 1 --eps 0.01`, `design threshold --h 0.05 --n 2 --m 1 --parent weibull:2` or `design return-period --n 3 --m 1 --k 1 --T 100`.
- **Then:** each prints its values together with H_tot and the conditioning probabilities of both indices. In addition:
  - the radius prints both one-sided radii, the two-sided radius and the asymptote, and "radius 0" for a direction with H_tot ≤ ε;
  - the threshold prints κ and dt*/d ln h.
- The replicate bounds, the index-offset table and the efficiency table are Python calls (`apps.design.replicates_lower_bound`, `index_offset_table`, `efficiency_table`), shown in `docs/apps.md`.

### CUJ 5: Offline tests
- **Given:** no network.
- **When:** the user runs `pytest -q tests/apps`.
- **Then:** every selected test runs on synthetic fixtures and passes within 3 minutes. Tests marked `network`, `data` or `slow` (including the quick-mode case runs) are deselected by the default `addopts`; `-m network`, `-m data` and `-m slow` run them.

## Technical Plan (Architecture)

### Layers

```text
   command line (python -m krecord_kl.apps ...)            case studies (apps/cases/cs1..cs4)
            |                                                        |
            +----------------------+---------------------------------+
            |                      |                                 |
   report layer (apps/report)   data layer (apps/data)               |
   style, figures, tables,      registry, fetch, readers,            |
   markdown, lint               provenance                           |
   [matplotlib, pandas]         [rdata; fetch time only]             |
            |                      |                                 |
            +----------------------+---------------------------------+
                                   |
      numerical core (no input or output; numpy, scipy and the library only)
      sequences -> fitting -> coords -> transforms -> design;  checks;  insurance;  extremes;  studies
                                   |
      krecord_kl library (unchanged):
        krecord_kl: D, D_prime, D_past, D_past_prime, total_kl, invert_D, recover_survival,
                    estimate_residual_kl, ConditioningWarning, Parent, Exponential, Weibull,
                    FiniteRange, PowerFunction, FromScipy
        krecord_kl.characterization: condition_number
        krecord_kl._direct (tests only): H_direct, Hpast_direct
```

**Rules.**
1. **One-way dependency.** `apps` imports the library, never the reverse. A contract test (`tests/apps/test_contract.py`) pins, by module path and with `inspect.signature`:
   - every library name the toolkit uses, including `krecord_kl.characterization.condition_number` and the two `_direct` functions the tests use;
   - the `Parent` hooks that toolkit parents implement (`_log_sf`, `_log_cdf`, `_pdf`, `_cumhaz_inv`, `_neglogcdf_inv`) and the attributes `name`, `lower`, `upper`, `density_shape` and `mp_capable`.
2. **The numerical core imports only numpy, scipy and the library.**
   - A test checks, in a fresh subprocess (`python -c "import krecord_kl.apps, sys; ..."`), that importing `krecord_kl.apps` does not import pandas, matplotlib or `rdata`.
   - The data and report layers import their optional dependencies lazily. When one is missing, they raise `ImportError` with the install command (`pip install -e .[apps]`).
   - Functions that need scipy ≥ 1.11 (`scipy.stats.ecdf`) check the version when called and raise `ImportError` with the same command.
3. **Statistics on data live in `sequences`, `fitting`, `coords`, `checks` and `studies`.**
   - `insurance` and `extremes` hold data helpers (period order statistics, annual maxima) and model-based quantities.
   - `transforms` and `design` take numbers, coordinates and parents, never data.
   - The order-statistic interval for a quantile is in `coords`.
4. **Every measure is computed by a library function** (`D`, `D_past`, `D_prime`, `D_past_prime`, `total_kl`, `invert_D`, `condition_number`), including the values at the coordinates 0 and ∞, which the library accepts. The toolkit's own numerical code covers record sequences, likelihoods, intervals, gates and simulation.
5. **Intervals for measures are mapped through their end points.** Each map of the orientation table is monotone (Proposition B, R5). Bootstraps resample coordinates only, and their percentile end points are order statistics of the replicates (`numpy.quantile(..., method="inverted_cdf")`), so mapping commutes with taking percentiles. D or D̄ is evaluated at the point value and at the two end points.
6. **Simulation.**
   - Record values are simulated from the Poisson-process representation (R1), and the top claims from R6, step 4.
   - Observation-level simulation is used where whole series or loaded and destroyed counts are needed: designs T1–T5, the power study, spacing-test nulls and coverage studies.
   - Random numbers come from `numpy.random.Generator` objects made from `numpy.random.SeedSequence` children. Each case study has a fixed root seed (§"Fixed Choices"), and each named section derives its child from the root seed and a stable hash of the section name. Adding a section therefore does not change the streams of the others.
7. **Committed results contain derived values only.**
   - Tables hold estimates, summary statistics and parameters.
   - Figure CSVs hold the computed curves and summary values. Plotted observations are omitted from the CSVs, and the PNGs may show them (§"Report layer").
   - A guard in `save_figure` and `write_table` catches accidental inclusion of observations; it is a tripwire, not a proof.

### Numerical core: package layout and public API

All paths are relative to the repository root. Signatures use Python type hints (valid at run time on Python ≥ 3.10, the library's `requires-python`); `ArrayLike` is anything `numpy.asarray` accepts. Every public function validates its inputs and raises `ValueError` with a one-line message on a domain error, as the library does. Dataclasses with array fields use `eq=False`.

**`src/krecord_kl/apps/__init__.py`.** Re-exports the public names of the core modules with `__all__`, and sets `__version__ = krecord_kl.__version__`. It imports nothing from `data`, `report` or `cases`.

**`src/krecord_kl/apps/sequences.py`: record sequences (R1, R2).**

```python
STOPPING = ("pass", "records", "fixed")

@dataclass(frozen=True, eq=False)
class RecordSequence:
    values: np.ndarray                 # k-record values in order of occurrence
    times: np.ndarray | None           # 1-based observation index at which each value became the kth extreme; None if values only
    survivors: np.ndarray | None       # c_i = times[i+1] - times[i] - 1; last entry = observations after the last record
    k: int
    kind: str                          # "upper" or "lower"
    n_obs: int | None                  # observations seen (fibres loaded); None for values-only simulation
    n_exact: int | None                # observations measured exactly (fibres broken)
    ties: str                          # "strict" or "weak"
    n_tied: int                        # observations equal to the current kth extreme when they arrived
    stopping: tuple[str, float | int | None]   # ("pass", t0) | ("records", N) | ("fixed", None)

def extract_k_records(x: ArrayLike, k: int = 1, kind: str = "upper", ties: str = "strict") -> RecordSequence: ...
def simulate_record_values(parent: Parent, k: int, R: int, *, n_records: int | None = None,
                           until_passing: float | None = None, kind: str = "upper",
                           rng: np.random.Generator) -> list[RecordSequence]: ...
def simulate_sequences(parent: Parent, k: int, R: int, *, until_passing: float | None = None,
                       n_obs: int | None = None, kind: str = "upper", rng: np.random.Generator,
                       max_obs: int = 10**7) -> list[RecordSequence]: ...
def count_before_passing(seq: RecordSequence, t: float) -> int: ...
def expected_record_count(N: int, k: int = 1) -> float: ...
def record_count_variance(N: int, k: int = 1) -> float: ...
def record_count_pmf(N: int, k: int = 1) -> np.ndarray: ...
def coordinate_spacings(seq: RecordSequence, parent: Parent) -> np.ndarray: ...
```

Behaviour:
- **`extract_k_records`.**
  - Keeps the k largest (upper) or k smallest (lower) values seen. The first k-record value is set at observation k.
  - Under "strict", an observation equal to the current kth extreme does not set a record; under "weak", it does.
  - The stopping rule is ("fixed", None), because an observed series has a fixed length.
- **`simulate_record_values`.**
  - Draws the Poisson process of R1: E_i ~ Exp(1), with cumulative sums S_j. The values are `parent.cumhaz_inv(S_j / k)` (upper) or `parent.neglogcdf_inv(S_j / k)` (lower).
  - Exactly one of `n_records` (stopping ("records", N)) and `until_passing` (stopping ("pass", t0)) must be given; otherwise `ValueError`.
  - Times and survivors are None.
- **`simulate_sequences`.**
  - Draws observations with `parent.rvs` in blocks of 4096 and extracts records as above.
  - Exactly one of `n_obs` (stopping ("fixed", None)) and `until_passing` (stopping ("pass", t0)) must be given; otherwise `ValueError`.
  - When the sequence stops at the record that passes t0, the last survivor count is 0.
  - `max_obs` guards against p ≈ 0 and raises `ValueError` when reached.
  - The block size is fixed, because it determines how random numbers are consumed and hence reproducibility.
- **`count_before_passing`.**
  - Returns the number of k-record values at or below t (upper) or at or above t (lower).
  - Raises `CensoredCountError` unless the declared stopping rule is ("pass", t0) with t0 ≥ t (upper) or t0 ≤ t (lower).
  - It then asserts that the last value lies beyond t. A failure means a malformed sequence and raises `ValueError`. Sequences are never selected or dropped by their outcome.
- **`record_count_pmf`.** The exact Poisson-binomial law of R2 for untied data, by convolution, in O(N²) operations.
- **`coordinate_spacings`.** The differences of kΛ(values) (upper) or −k ln F(values) (lower), the first measured from 0.

**`src/krecord_kl/apps/fitting.py`: models.**

```python
FAMILIES = ("exponential", "weibull", "lognormal", "gamma", "gev", "gumbel", "genpareto")

@dataclass(eq=False)
class FittedModel:
    family: str
    params: dict[str, float]           # includes "nu" when the model carries a claim rate
    parent: Parent                     # library parent used by every transform
    loglik: float
    n: int
    method: str                        # "mle" | "mle-records" | "mle-rlargest" | "spliced-gpd"
    converged: bool
    cov: np.ndarray | None             # observed-information covariance of the free parameters
    se: dict[str, float] | None        # square roots of the diagonal of cov
    refit: Callable[[Any], "FittedModel"]          # same family, method and fixed settings (contract table)
    sample: Callable[[np.random.Generator], Any]   # one data set of the original shape (contract table)
    notes: tuple[str, ...] = ()

@dataclass(eq=False)
class BootstrapFits:
    model: FittedModel
    replicates: list[FittedModel]      # converged refits only
    n_requested: int
    n_failed: int                      # refits that raised or did not converge

@dataclass(frozen=True, eq=False)
class StepSurvival:                    # always on the original scale: sf(x) = P(X > x), right-continuous
    x: np.ndarray
    sf: np.ndarray
    ci_low: np.ndarray
    ci_high: np.ndarray
    level: float
    def at(self, t: float) -> tuple[float, float, float]: ...   # (sf, ci_low, ci_high) at t

class SplicedGPD(Parent):
    name = "spliced-gpd"
    density_shape = "neither"
    mp_capable = False
    lower: float                       # smallest observation
    upper: float                       # inf if xi >= 0, else threshold - sigma / xi
    threshold: float                   # u
    p_above: float                     # #{x > u} / N
    xi: float
    sigma: float
    knots: np.ndarray                  # v_1 < ... < v_K, the distinct observations below u
    log_sf_knots: np.ndarray           # 0 at v_1, then ln S_i (see behaviour)

def fit_parent(x: ArrayLike, family: str, floc: float | None | str = "auto") -> FittedModel: ...
def fit_gpd_tail(x: ArrayLike, threshold: float, periods: ArrayLike | None = None) -> FittedModel: ...
def fit_rlargest_gev(top: Sequence[np.ndarray], J: int, *, trend: bool = False,
                     years: ArrayLike | None = None) -> FittedModel: ...
def fit_from_records(seqs: Sequence[RecordSequence], family: str, use_times: bool = False) -> FittedModel: ...
def bootstrap_fits(model: FittedModel, B: int, *, rng: np.random.Generator) -> BootstrapFits: ...
def product_limit_from_records(seqs: Sequence[RecordSequence], level: float = 0.95) -> StepSurvival: ...
```

**Contract of `sample` and `refit`** (every bootstrap calls `model.refit(model.sample(rng))`):

| method | `sample(rng)` returns | `refit` accepts and keeps fixed |
|---|---|---|
| "mle" | `np.ndarray` of shape (N,) | the same array type; family and `floc` |
| "spliced-gpd" without periods | `np.ndarray` of shape (N,) | threshold |
| "spliced-gpd" with periods | `tuple[np.ndarray, np.ndarray]`: sizes and period labels, with Poisson(ν̂) claims per period over the original periods | threshold, period labels |
| "mle-rlargest" | `tuple[list[np.ndarray], np.ndarray]`: the top J_y values of each year, decreasing, and the years | J, trend, the years and each year's J_y |
| "mle-records" | `list[RecordSequence]` with the original k, kind and stopping rules (and lengths, for ("fixed", None)) | family, `use_times` |

Behaviour:
- **`fit_parent`.** `floc="auto"` means:

  | family | location |
  |---|---|
  | exponential, weibull, lognormal, gamma | fixed at 0; raises if min(x) ≤ 0 |
  | genpareto | fixed at 0 (the data are excesses) |
  | gev, gumbel | free |

  A float fixes the location at that value, and None leaves it free.
  - The Weibull uses `scipy.stats.weibull_min.fit(x, floc=0)`. If task P1.0 finds it too slow for the bootstrap sizes, it is replaced by `scipy.optimize.brentq` on the one-dimensional profile score for the shape. The bracket starts at [0.02, 50] and is widened by factors of 2 up to [10⁻⁴, 10³]; the test against scipy then applies.
  - The other families use `scipy.stats.<dist>.fit`. scipy's `genextreme` uses c = −ξ, and `params` stores ξ.
  - **Convergence.** `converged` is true when the log-likelihood is finite and the gradient, by central differences with relative step 10⁻⁵, has a largest component below 10⁻³·(1 + |ℓ|). For GEV fits, a second start from the Gumbel fit (ξ = 0) is tried only when the first fit fails the convergence rule, and the larger log-likelihood is kept; P1.0 records how often this happens.
  - `cov` is the inverse of the negative Hessian of ℓ, by central differences; it is None if that Hessian is not positive definite.
  - Exponential and Weibull return the library's `Exponential` and `Weibull` (mp-capable); the other families return `FromScipy(frozen, name=...)`.
- **`fit_gpd_tail`.**
  - Fits the GPD to x − u for x > u (scipy `genpareto`, location 0).
  - Returns a `SplicedGPD` parent. Below u it uses the knots v_1 < … < v_K, the distinct observations below u, with counts n_i and cumulative counts C_i:
    - ln F̄ = 0 at v_1, the lower end of the support;
    - for i ≥ 2, ln S_i with S_i = 1 − (C_{i−1} + n_i/2)/N;
    - ln F̄ = ln p_above at u.

    These values decrease strictly: S_2 < 1, S_{i+1} < S_i, and S_K > p_above. Between knots, ln F̄ is linear, so the hazard is constant on each segment, f = F̄·(slope of −ln F̄), and `_log_cdf` = log1p(−F̄). This needs K ≥ 2; otherwise `ValueError`.
  - Above u: F̄(x) = p_above·(1 + ξ(x − u)/σ)^{−1/ξ}, or the exponential form when |ξ| < 10⁻⁶.
  - `_cumhaz_inv` and `_neglogcdf_inv` are closed form above u and piecewise linear in the knots below it.
  - With `periods` (one label per claim), `params["nu"]` is the number of claims per period.
- **`fit_rlargest_gev`.**
  - Maximises the r-largest likelihood of Smith (1986). For year y with ordered values z₁ ≥ … ≥ z_{J_y}, where J_y = min(J, values available in year y), the log-likelihood is

    ℓ_y = −(1 + ξ(z_{J_y} − μ_y)/σ)^{−1/ξ} − J_y ln σ − (1/ξ + 1) Σ_{j≤J_y} ln(1 + ξ(z_j − μ_y)/σ).

  - For |ξ| < 10⁻⁶, the Gumbel limit is used: ℓ_y = −exp(−(z_{J_y} − μ_y)/σ) − J_y ln σ − Σ_j (z_j − μ_y)/σ.
  - With `trend=True`, μ_y = μ₀ + μ₁(y − ȳ).
  - The optimiser is Nelder–Mead started from the J = 1 GEV fit, then L-BFGS-B. Points outside the support return the finite penalty 10¹⁰. `converged` is the L-BFGS-B success flag together with the gradient rule above.
  - The returned parent is the GEV of the annual maximum in the reference year (the last year when `trend=True`).
  - `sample` draws the top J_y values of each year from the fitted point process. With Λ_y(z) = (1 + ξ(z − μ_y)/σ)^{−1/ξ}, the values Λ_y(Z₁) < Λ_y(Z₂) < … are a unit-rate Poisson process, so Z_j = Λ_y⁻¹(G_j), with G_j the cumulative sums of Exp(1) draws; Z₁ has the fitted GEV law.
- **`fit_from_records`.** Families: "exponential", "weibull" and "gumbel". It raises `ValueError` if fewer than 5 record values are given in total.
  - **`use_times=False`** (values only; record values without times). Each sequence must stop at a record: stopping ("pass", t0) or ("records", N).

    ℓ(θ) = Σ_j [N_j ln k + Σ_i ln λ_θ(r_ij) + k ln F̄_θ(r_{j,N_j})] for upper records, with the reversed hazard and F for lower records.

    It raises `ValueError` for stopping ("fixed", None), because the values-only likelihood is then misspecified. The exponential case has the closed form â = ΣN_j/(kΣr_{j,N_j}).
  - **`use_times=True`** (k = 1). Uses the survivor counts:

    ℓ(θ) = Σ_j Σ_i [ln f_θ(r_ij) + c_ij ln G_θ(r_ij)], with G = F for upper records and G = F̄ for lower records.

    This is the correct likelihood for every stopping rule, including a fixed-length series, whose last c counts the final run. For the record-breaking test, c_ij fibres survived load r_ij (Samaniego and Whitaker 1986).
  - **Optimisation.** L-BFGS-B on the logarithms of positive parameters, with gradient tolerance 10⁻⁸ and the convergence rule above. For upper records it starts from the exponential closed form (Weibull: shape 1; Gumbel: location and scale from the record values' mean and standard deviation). Lower records have no closed form, so the Weibull start is shape 1 with the exponential rate from `scipy.optimize.brentq` on the one-dimensional exponential score.
- **`bootstrap_fits`.**
  - Draws B data sets with `model.sample` and refits each.
  - Refits that raise or do not converge are counted in `n_failed` and excluded.
  - The fraction is reported by every consumer, and above 5 % the derived intervals are labelled "unreliable". Excluding failed refits can bias the interval, which is why the fraction is always printed.
- **`product_limit_from_records`** (k = 1, `times` required).
  - Each record is an exact observation, and each survivor is censored at its load: right-censored for lower records, left-censored for upper records.
  - Upper records are reflected (x ↦ −x) for `scipy.stats.ecdf(scipy.stats.CensoredData(...))`, and the result is mapped back. The returned `StepSurvival` is on the original scale, with sf(x) = P(X > x).
  - Intervals come from `confidence_interval(method="log-log")` (Greenwood variance) and are approximate; CS4 checks their coverage.

**`src/krecord_kl/apps/coords.py`: the coordinate layer.**

```python
KINDS = ("upper", "lower", "poisson")

@dataclass(frozen=True)
class Coordinate:
    kind: str                 # "upper": s = -k ln Fbar(t); "lower": u = -k ln F(t); "poisson": mu = nu * Fbar(t)
    value: float
    ci_low: float
    ci_high: float
    level: float
    method: str               # "binomial-exact" | "poisson-exact" | "negbin-exact" | "product-limit"
                              # | "parametric-bootstrap" | "nonparametric-bootstrap" | "known"
    t: float
    k: float                  # record order; 1.0 for kind "poisson"
    prob: float               # Fbar(t) ("upper", "poisson") or F(t) ("lower"); NaN when not estimable
    prob_ci: tuple[float, float]
    n_events: int | None      # exceedances, records counted, Rk stopping successes, or claims above t
    exposure: float | None    # N observations, R sequences, sum of L_j, or Y periods
    notes: tuple[str, ...] = ()

@dataclass(frozen=True)
class Quantile:
    q: float                  # probability level of F
    estimate: float
    ci: tuple[float, float] | None
    ranks: tuple[int, int] | None
    level: float
    note: str

class CensoredCountError(ValueError): ...

def coord_from_sample(x: ArrayLike, t: float, k: float = 1, kind: str = "upper", level: float = 0.95) -> Coordinate: ...
def coord_from_sequences(seqs: Sequence[RecordSequence], t: float, level: float = 0.95) -> Coordinate: ...
def coord_from_stopping_counts(seqs: Sequence[RecordSequence], t: float, level: float = 0.95) -> Coordinate: ...
def coord_from_counts(L: ArrayLike, t: float, k: float = 1, kind: str = "lower", level: float = 0.95) -> Coordinate: ...
def coord_from_product_limit(sf: StepSurvival, t: float, k: float = 1, kind: str = "lower") -> Coordinate: ...
def coord_from_exceedances(n_exceed: int, periods: float, t: float, n_total: int | None = None,
                           level: float = 0.95) -> Coordinate: ...
def coord_value_from_parent(parent: Parent, t: float, k: float = 1, kind: str = "upper",
                            nu: float | None = None) -> float: ...
def coord_from_fit(model: FittedModel, t: float, k: float = 1, kind: str = "upper", level: float = 0.95, *,
                   fits: BootstrapFits) -> Coordinate: ...
def coord_bootstrap(x: ArrayLike, t: float, k: float = 1, kind: str = "upper", level: float = 0.95,
                    B: int = 999, *, rng: np.random.Generator) -> Coordinate: ...
def quantile_from_sample(x: ArrayLike, q: float, level: float = 0.95) -> Quantile: ...
```

The reporting template (F, D or data-free) is not a property of a coordinate. It is supplied by the caller that knows where the threshold came from: `Report.table(..., template=...)`, with no default (§"Report layer").

Behaviour:
- **`coord_from_sample`.**
  - p̂ = #{x_i > t}/N (upper) or #{x_i ≤ t}/N (lower), with the Clopper–Pearson interval of `scipy.stats.binomtest(n, N).proportion_ci(confidence_level=level, method="exact")`.
  - The coordinate interval is [−k ln p_hi, −k ln p_lo].
  - p̂ = 0 gives the value ∞ and ci_high = ∞; p̂ = 1 gives 0 and ci_low = 0.
  - NaN in x raises `ValueError`.
  - Ties at t: upper counts x_i > t and lower counts x_i ≤ t. The lower kind is therefore not the reflection of the upper kind when values equal t, and a test checks both conventions.
  - The value and interval agree with `estimate_residual_kl` (test).
- **`coord_from_sequences`.**
  - All sequences must have the same k and kind, and a declared stopping rule ("pass", t0) that covers t (`count_before_passing`); otherwise `CensoredCountError` is raised.
  - The total count n is then Poisson(R·c), and the private `_poisson_coordinate` gives the Garwood interval [chi2.ppf(α/2, 2n)/2, chi2.ppf(1 − α/2, 2n + 2)/2]/R, with lower limit 0 when n = 0.
  - prob = exp(−value/k).
- **`coord_from_counts`** (T5).
  - L_j is the number of observations until the kth extreme of sequence j first passed t, for R sequences.
  - With n = ΣL_j trials and r = Rk successes, the exact interval for p is [Beta⁻¹(α/2; r, n − r + 1), Beta⁻¹(1 − α/2; r, n − r)], with the upper limit 1 when n = r. It is mapped to the coordinate.
- **`coord_from_stopping_counts`.** Extracts L_j from sequences that carry `times` and a stopping rule ("pass", t0) covering t, and calls `coord_from_counts`.
- **`coord_from_product_limit`.** F(t) = 1 − sf(t) (lower) or F̄(t) = sf(t) (upper), with the interval mapped from the step function's interval; method "product-limit", approximate.
- **`coord_from_exceedances`.**
  - μ̂ = n/Y, with the Garwood interval divided by Y.
  - With `n_total`, prob = n/n_total with the Clopper–Pearson interval. Otherwise prob is NaN, and a note says that F̄(t) needs `n_total`.
- **`coord_from_fit`.**
  - The point value comes from `model.parent`: `s_of_t`, `u_of_t`, or `params["nu"] * sf(t)` for the poisson kind.
  - The interval is the percentile interval (`method="inverted_cdf"`) of the same coordinate over `fits.replicates`. One `BootstrapFits` serves every t and k of a case.
  - `n_failed`/`n_requested` goes into `notes`.
  - **Support ends.** A replicate whose fitted support does not reach t gives the coordinate at the end of its range:
    - upper: s = ∞ when the support ends below t, mapped to D = 0;
    - lower: u = ∞ when the support starts above t, mapped to D̄ = H_tot;
    - poisson: μ = 0 when the support ends below t, mapped to D̄ = ln(n/m) + m/n − 1.
- **`coord_bootstrap`.** The nonparametric percentile bootstrap of the empirical coordinate (binomial redraws of the count), reported only beside the exact interval.
- **`quantile_from_sample`.**
  - The q-quantile of the sample (`numpy.quantile`, method "inverted_cdf").
  - The distribution-free interval [X₍ₗ₎, X₍ᵤ₎] uses l = binom.ppf(α/2, N, q) and u = binom.ppf(1 − α/2, N, q) + 1. It exists only if 1 ≤ l and u ≤ N. Otherwise ci is None, and `note` gives the smallest N for which it would exist.

**`src/krecord_kl/apps/transforms.py`: the data-free layer.**

```python
ORIENTATION: dict[str, str] = {"upper": "D", "lower": "Dbar", "poisson": "Dbar"}   # residual measures only
FIXED_SENTENCE: dict[str, str]        # the three sentences of the reporting rule, keyed by kind

@dataclass(frozen=True)
class MeasureEstimate:
    n: float
    m: float
    kind: str
    value: float
    ci_low: float
    ci_high: float
    level: float
    coord: Coordinate
    cond_prob_n: float                # probability of the conditioning event under index n, at the point value
    cond_prob_m: float                # the same under index m
    kappa: float                      # relative condition number of the inversion to the probability; NaN at a coordinate of 0 or ∞
    h_tot: float                      # total_kl(n, m)
    statement: str                    # FIXED_SENTENCE[kind]

def measure_value(n: float, m: float, c: float | ArrayLike, kind: str = "upper") -> float | np.ndarray: ...
def measure_from_coord(coord: Coordinate, n: float, m: float) -> MeasureEstimate: ...
def retention_from_coord(coord: Coordinate, r1: int, r2: int) -> MeasureEstimate: ...
def retention_kl(r1: int, r2: int, mu: float | ArrayLike) -> float | np.ndarray: ...
def conditioning_probability(a: float, c: float, kind: str = "upper") -> float: ...
def inversion_condition(n: float, m: float, c: float, kind: str = "upper", k: float = 1) -> float: ...
def threshold_sensitivity(kappa: float, t: float, parent: Parent) -> tuple[float, float | None]: ...
def lower_residual_kl(parent: Parent, n: float, m: float, k: float, t: float) -> float: ...
def return_period_measure(n: float, m: float, k: float, T: float | ArrayLike) -> float | np.ndarray: ...
```

Behaviour:
- **`measure_value`.** Dispatches through `ORIENTATION` to the library's `D` (upper) or `D_past` (lower, poisson), including the coordinates 0 and ∞. An unknown kind raises `ValueError`.
- **`measure_from_coord`.** Maps the end points: [D(ci_high), D(ci_low)] for the decreasing D, and [D̄(ci_low), D̄(ci_high)] for the increasing D̄ (R5). It fills both conditioning probabilities and the statement of the kind.
- **`retention_from_coord`** = `measure_from_coord(coord, r1 + 1, r2 + 1)` for a poisson coordinate: treaty orders r in, order-statistic ranks r + 1 used. **`retention_kl`** is the numeric form, `D_past(r1 + 1, r2 + 1, mu)`, for data-free curves. These are the only two places where treaty orders appear.
- **`conditioning_probability(a, c, kind)`.** For index a:
  - P(U_a > c) = `scipy.special.gammaincc(a, c)` for the upper kind;
  - P(U_a < c) = `gammainc(a, c)` for the lower kind;
  - P(G_a < μ) = `gammainc(a, μ)` for the poisson kind, the probability that the a-th largest claim exceeds t.
- **`inversion_condition`.** κ = |d ln p/d ln h|:
  - h/(k|D′(c)|) for the upper kind (`krecord_kl.characterization.condition_number`);
  - h/(k|D̄′(c)|) for the lower kind (`D_past_prime`);
  - h/(μ|D̄′(μ)|) for the poisson kind.
  - At a coordinate of 0 or ∞ it returns NaN, without calling `D_prime` or `D_past_prime`: their derivatives are not documented there (`docs/api.md`).
- **`threshold_sensitivity`** (upper kind). Returns:
  - the absolute sensitivity dt/d ln h = κ/hazard(t), in data units, which does not depend on the origin of the scale;
  - the relative form κ/(t·hazard(t)) when t > 0, and None otherwise. Reports print the relative form only for ratio-scale variables: strengths, precipitation, discharge and claim sizes.
- **`lower_residual_kl`** = `D_past(n, m, parent.u_of_t(t, k))`.
- **`return_period_measure`** = `D(n, m, k * ln T)`.
- A private helper `_grid_image(f, lo, hi, grid=65)` exists only for the tests. They check that the end-point maps contain the grid extremes and agree with them to grid tolerance, including at the coordinate ∞.

**`src/krecord_kl/apps/checks.py`: gates, descriptive record statistics, matched parents.**

```python
@dataclass(frozen=True)
class StatResult:
    name: str
    statistic: float
    p_value: float
    alternative: str          # "two-sided" | "greater"
    n: int
    null: str                 # "permutation" | "permutation-cached" | "exact-untied" | "asymptotic" | "conditional-mc"
    details: dict

@dataclass(frozen=True)
class GateResult:
    tests: tuple[StatResult, ...]     # G1, G2 (if defined) and any extra tests of the same Holm family
    adjusted: tuple[float, ...]       # Holm-adjusted p-values
    alpha: float
    verdict: str                      # "not rejected" | "rejected"

class NullCache: ...                  # permutation nulls keyed by (statistic, N, k, B)

def holm(p_values: Sequence[float]) -> list[float]: ...
def mann_kendall_test(x: ArrayLike, time: ArrayLike | None = None, B: int = 9999, *, rng: np.random.Generator,
                      cache: NullCache | None = None) -> StatResult: ...
def lag1_rank_test(x: ArrayLike, B: int = 9999, *, rng: np.random.Generator,
                   cache: NullCache | None = None) -> StatResult: ...
def gate(x: ArrayLike, time: ArrayLike | None = None, alpha: float = 0.05, B: int = 9999, *, rng: np.random.Generator,
         cache: NullCache | None = None, extra: Sequence[StatResult] = (), within_period_orders: int = 0) -> GateResult: ...
def record_count_test(x: ArrayLike, k: int = 1, kind: str = "upper", direction: str = "forward", ties: str = "strict",
                      B: int = 9999, *, rng: np.random.Generator, cache: NullCache | None = None) -> StatResult: ...
def record_trend_test(x: ArrayLike, k: int = 1, ties: str = "strict", B: int = 9999, *, rng: np.random.Generator,
                      cache: NullCache | None = None) -> StatResult: ...
def poisson_dispersion_test(counts: ArrayLike, B: int = 9999, *, rng: np.random.Generator) -> StatResult: ...
def spacing_test(seq: RecordSequence, model: FittedModel, B: int = 199, *, rng: np.random.Generator) -> StatResult: ...
def tie_summary(x: ArrayLike) -> dict: ...
def tie_sensitivity(test: Callable[[np.ndarray], StatResult], x: ArrayLike, resolution: float | None = None,
                    B: int = 200, *, rng: np.random.Generator) -> dict: ...
def matched_parents(t: float, p: float, families: Sequence[tuple[str, dict]], kind: str = "upper",
                    nu: float | None = None) -> list[tuple[str, Parent]]: ...
```

Behaviour:
- **Two-sided p-values.** For a statistic T with permuted or exact null values, the one-sided p-values are P(T_null ≥ T) and P(T_null ≤ T), with the (1 + count)/(B + 1) form for permutation nulls. The two-sided p-value is twice the smaller, capped at 1.
- **Cached nulls.**
  - A null is cached only when both x and `time` are untied. It then depends only on (statistic, N, k).
  - The cache seeds each null from `SeedSequence` with entropy from a stable hash of (statistic, N, k, B), independent of the caller's generator. Results therefore do not depend on the order in which series are processed.
  - Tied data get a fresh null per series, from the caller's generator.
- **`mann_kendall_test`.** Kendall's τ-b between x and `time` (default 1…N), so tied times are allowed. For N > 500 it uses `scipy.stats.kendalltau`, with its asymptotic tie-corrected normal null (null "asymptotic").
- **`lag1_rank_test`.** The Spearman correlation of (x_i, x_{i+1}). For N > 500 it uses a normal approximation whose mean and variance come from 999 permutations.
- **`gate`.**
  - Runs G1, and G2 when the order within the series is defined. It adds the `extra` tests (CS3: the dispersion tests) to the same Holm family; the verdict is "rejected" if any adjusted p-value is ≤ α.
  - `within_period_orders = M > 0` applies to G2 only: it randomises the order of observations that share a time M times and reports the largest p-value, which is conservative. G1 does not depend on that order. The permutation moments of G2 are shared across the M orders, because the multiset of values is unchanged.
  - G2 is omitted, with a note, when no observation has a time of its own (Secura's years).
- **`record_count_test`.**
  - The statistic is the number of k-record values; `direction="backward"` reverses x. Upper and lower kinds give the four Foster–Stuart counts.
  - For untied x, the null is `record_count_pmf(N, k)` (null "exact-untied"). For tied x, it is a permutation null with the same tie rule (null "permutation").
  - The result is descriptive.
- **`record_trend_test`.**
  - The statistic is (upper forward − upper backward) + (lower backward − lower forward), with a two-sided permutation p-value.
  - The result is descriptive.
- **`poisson_dispersion_test`.**
  - The statistic is Σ(n_i − n̄)²/n̄. Its null is the exact conditional law given the total (multinomial with equal cell probabilities), estimated with B draws.
  - The alternative is overdispersion ("greater"), the departure that makes the Garwood interval too narrow.
- **`spacing_test`** (k = 1 records).
  - The Kolmogorov–Smirnov distance of the coordinate spacings from Exp(1).
  - Its null is a parametric bootstrap that simulates series of the same length from the fitted model, refits and recomputes the statistic.
- **`tie_summary`.** The number of values, distinct values and tied values, the largest multiplicity, and the smallest positive gap (resolution).
- **`tie_sensitivity`.** Adds uniform noise on ±resolution/2 and reruns the test. It reports the minimum, median and maximum p-value. Jittered data are untied, so the test callables of the case studies share one `NullCache`: the null of each (statistic, N) is computed once and serves every jittering.
- **`matched_parents`.** Builds one parent per (family, settings) with F̄(t) = p (upper), F(t) = p (lower), or νF̄(t) = p (poisson: here p is μ, and `nu` is required). The settings dict fixes every parameter but one, and that one is solved:

  | family | settings | solved |
  |---|---|---|
  | exponential | {} | rate, in closed form |
  | weibull | {"c"} | scale, in closed form |
  | lognormal | {"sigma"} | location, in closed form |
  | gamma | {"a"} | scale, by `scipy.optimize.brentq` |
  | gev | {"xi", "sigma"} | location, in closed form |
  | gumbel | {"sigma"} | location, in closed form |
  | genpareto | {"xi"} (location 0) | scale, in closed form |

  The result is a library parent (`Exponential`, `Weibull`) or `FromScipy`. A test checks the probabilities at t to 10⁻¹² relative. CS2 matches the GEV with the fitted ξ̂ and σ̂, the Gumbel with the fitted σ̂ and the lognormal with σ = 0.5, at a fixed level (§"Fixed Choices"). CS3 matches the GPD with ξ̂ and the lognormal with σ = 1.

**`src/krecord_kl/apps/design.py`: design calculations (R8–R10, Corollary C).**

```python
@dataclass(frozen=True)
class Radius:
    n: float
    m: float
    eps: float
    h_tot_nm: float
    h_tot_mn: float
    s_nm: float               # one-sided radius of D_{n,m}: 0 if h_tot_nm <= eps
    s_mn: float               # one-sided radius of D_{m,n}: 0 if h_tot_mn <= eps
    s_two_sided: float        # max(s_nm, s_mn)
    s_asym: float             # abs(n - m) / sqrt(2 eps)
    cond_prob_n: float        # P(U_n > s) at the reported radius
    cond_prob_m: float
    tv_bound: float           # sqrt(eps / 2)
    note: str

@dataclass(frozen=True)
class ReplicateBound:
    n: float
    m: float
    s: float
    alpha: float
    beta: float
    p_n: float
    p_m: float
    values_only: float                    # scheme (a): residual values needed
    planning_sequences: tuple[float, float]   # values_only / p_n and values_only / p_m (planning figures, not bounds)
    k_indicator: tuple[float, float]      # scheme (b): b(p_n||p_m) + p_n D_nm, and its mirror
    sequences_indicator: float            # scheme (b) bound
    sequences_all_values: float           # scheme (c) bound, with H_tot

@dataclass(frozen=True)
class Threshold:
    h: float
    n: float
    m: float
    k: float
    s_star: float
    p_star: float
    kappa: float
    t_star: float | None
    dt_dlnh: float | None
    note: str

def binary_kl(a: float, c: float) -> float: ...
def indistinguishability_radius(n: float, m: float, eps: float) -> Radius: ...
def replicates_lower_bound(n: float, m: float, s: float, alpha: float = 0.05, beta: float = 0.05) -> ReplicateBound: ...
def threshold_for_information(h: float, n: float, m: float, k: float = 1, parent: Parent | None = None) -> Threshold: ...
def return_period_table(pairs: Sequence[tuple[float, float]], k_values: Sequence[float],
                        T_values: Sequence[float]) -> list[dict]: ...
def index_offset_table(n_values: Sequence[float], j_values: Sequence[float], s_values: Sequence[float]) -> list[dict]: ...
def efficiency_table(p_values: Sequence[float], k: float = 1) -> list[dict]: ...
def tk_isolines(parent: Parent, s_levels: Sequence[float], k_values: Sequence[float]) -> list[dict]: ...
def pinsker_tv_bound(h: float) -> float: ...
def np_test_size(n: float, m: float, s: float, alpha: float = 0.05, beta: float = 0.05, sims: int = 20000, *,
                 rng: np.random.Generator, n_max: int = 10**5, chunk: int = 10**6) -> int: ...   # optional item O3
```

Behaviour:
- **`indistinguishability_radius`.**
  - Each direction is computed separately: 0 if its H_tot ≤ ε, otherwise `invert_D` of that direction. `invert_D` is never called with ε > H_tot.
  - Both one-sided radii and the two-sided maximum are returned. The conditioning probabilities are taken at the two-sided radius.
  - Table 4.1 shows one-sided rows; the tests check both forms. For example, (6, 5) at ε = 0.1 has s_nm = 0 and s_two_sided = 1.001 (checks: group `radius`).
- **`replicates_lower_bound`.** All three schemes of R8, with `binary_kl` for the numerators. A scheme whose divergence is 0 gives ∞.
- **`threshold_for_information`** (upper residual measure only, since the library inverts D and not D̄).
  - s* = `invert_D(n, m, h)`, p* = exp(−s*/k) and κ = `condition_number(n, m, k, s*, h)`.
  - With a parent: t* = `parent.cumhaz_inv(s*/k)` and dt_dlnh from `threshold_sensitivity`.
  - Without one: the case study calls `coords.quantile_from_sample(x, 1 − p*)` and reports under Template D.
  - The function itself issues `krecord_kl.ConditioningWarning` when κ > 10⁶; `invert_D` and `condition_number` do not warn.
- **`index_offset_table`.** D_{n+j,n}(s) for the grid of n, j and s (Q4.7), with H_tot(n + j, n).
- **`efficiency_table`.** The R9 ratios ln(1/p)/(1 − p), and the ratio 1 of the stopping-count design.
- **`np_test_size`** (optional).
  - Simulates Σ ln U under both laws, U ~ Gamma(n) given U > s and U ~ Gamma(m) given U > s, by `scipy.stats.gamma.isf` of uniform draws.
  - Draws are made in chunks of at most `chunk` values, so memory stays bounded.
  - The smallest N whose Neyman–Pearson test at level α has power ≥ 1 − β is found by doubling, then bisection.

**`src/krecord_kl/apps/insurance.py`: largest-claims treaties (R6, R7).**

```python
@dataclass(frozen=True)
class Premium:
    r: int
    treaty: str               # "ecomor" | "lcr"
    mean: float               # NaN when the expected payout is infinite (xi >= 1)
    sd: float | None          # None when the variance is infinite (xi >= 0.5)
    median: float
    q90: float
    mc_se_mean: float | None  # None when xi >= 0.5
    mc_se_median: float       # order-statistic (binomial) standard error
    p_fewer: float            # P(N < r + 1)
    xi: float | None
    note: str                 # e.g. "Monte Carlo error unstable (infinite fourth moment)" for 0.25 <= xi < 0.5

def period_order_statistics(sizes: ArrayLike, periods: ArrayLike, r: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]: ...
def ecomor_payout(top: np.ndarray, r: int) -> np.ndarray: ...
def lcr_payout(top: np.ndarray, r: int) -> np.ndarray: ...
def simulate_top_claims(parent: Parent, nu: float, r: int, n_periods: int, *, rng: np.random.Generator,
                        chunk: int = 50_000) -> np.ndarray: ...
def ecomor_premium(parent: Parent, nu: float, r_max: int, n_periods: int = 200_000, xi: float | None = None, *,
                   rng: np.random.Generator) -> list[Premium]: ...
def year_block_bootstrap(sizes: ArrayLike, periods: ArrayLike, B: int, *,
                         rng: np.random.Generator) -> list[tuple[np.ndarray, np.ndarray]]: ...
```

Behaviour:
- **`period_order_statistics`.** Returns:
  - the period labels;
  - a (Y, r + 1) array of the largest claims of each period in decreasing order, with NaN where a period has fewer claims;
  - the counts per period.
- **Payout convention** (the design's convention).
  - ECOMOR pays Σ_{i≤r}(X₍ᵢ₎ − X₍ᵣ₊₁₎), and LCR pays Σ_{i≤r} X₍ᵢ₎.
  - When a period has fewer than r + 1 claims, the retention is 0, and ECOMOR pays every claim of the period. The same convention is stated in [arXiv:1905.05527](https://arxiv.org/abs/1905.05527), checked by web search on 2026-12-01 (background: Albrecher, Beirlant and Teugels 2017).
- **`simulate_top_claims`.**
  - Draws E_1, …, E_{r+1} ~ Exp(1) with cumulative sums G_j.
  - X₍ⱼ₎ = `parent.cumhaz_inv(ln ν − ln G_j)` where G_j < ν, and NaN otherwise.
  - Works in chunks of 50 000 periods, which bounds memory; the chunk size is fixed for reproducibility.
- **`ecomor_premium`.** One simulation of the top r_max + 1 claims gives every order r ≤ r_max and both treaties: means, medians, 90 % quantiles and standard errors. The heavy-tail rules of Area 3 use `xi`, which defaults to `getattr(parent, "xi", None)` (`SplicedGPD.xi` for a fitted tail). Parents built by `matched_parents` are `FromScipy` objects with no `xi`, so CS3 passes ξ̂ for the matched GPD and 0 for the lognormal. With `xi` None, no heavy-tail rule fires, and the note says that ξ is unknown.
- **`year_block_bootstrap`.** Resamples whole periods with replacement and returns B (sizes, periods) data sets for `refit`. Its intervals are labelled "approximate", because they are calibrated poorly with few periods.

**`src/krecord_kl/apps/extremes.py`: series helpers and model-based quantities.**

```python
def annual_maxima(dates: ArrayLike, values: ArrayLike, min_fraction: float = 0.9,
                  year_start_month: int = 1) -> tuple[np.ndarray, np.ndarray, np.ndarray]: ...
def return_level(parent: Parent, T: float | ArrayLike) -> float | np.ndarray: ...
def return_level_interval(fits: BootstrapFits, T: float, level: float = 0.95) -> tuple[float, float]: ...
def true_exceedance_at_estimate(model: FittedModel, fits: BootstrapFits, T: float) -> np.ndarray: ...
def record_break_probability(parent: Parent, current: float, t: float, L: int) -> float: ...
def record_break_interval(fits: BootstrapFits, current: float, t: float, L: int, level: float = 0.95) -> tuple[float, float]: ...
```

- **`annual_maxima`.** Returns years, maxima and the valid fraction of each year; years below `min_fraction` are dropped. With `year_start_month=10` it gives USGS water years, labelled by the calendar year in which they end (1 October Y − 1 to 30 September Y is water year Y).
- **`return_level`** is `parent.cumhaz_inv(ln T)`. `return_level_interval` takes the percentile interval of the replicates' return levels.
- **`true_exceedance_at_estimate`.** Returns, for each replicate b, F̄_θ̂(t̂_T⁽ᵇ⁾): the original fit's survival at the replicate's return level, with the original fit standing in for the true parent.
- **`record_break_probability`** is 1 − F(max(t, current))^L: the probability that, within L future years, some annual maximum exceeds both the current record and t (k = 1, i.i.d. years). `record_break_interval` takes its percentile interval over the replicates.

**`src/krecord_kl/apps/studies.py`: simulation studies of CS1 and CS4.**

```python
DESIGNS = ("T1", "T2", "T3", "T4", "T5")
ROUTES = ("cp-upper", "cp-lower", "garwood-pass", "garwood-fixed", "negbin-stopping", "product-limit",
          "garwood-mu", "np-bootstrap", "weibull-param-bootstrap", "gev-return-level")

@dataclass(frozen=True)
class DesignRun:
    design: str
    parent: str
    t: float
    size: int                 # N for T1, T2; R for T3-T5
    loaded_mean: float
    destroyed_mean: float
    rel_rmse: float
    coverage: float | None
    coverage_se: float | None
    mean_width: float | None

@dataclass(frozen=True)
class CoverageRow:
    route: str
    cell: dict                # parent, p, N or R, k, nu, Y as applicable
    reps: int
    coverage: float
    coverage_se: float        # sqrt(c (1 - c) / reps)
    mean_width: float

def simulate_destructive_designs(parent: Parent, t: float, designs: Sequence[str], sizes: Mapping[str, Sequence[int]],
                                 reps: int, *, rng: np.random.Generator) -> list[DesignRun]: ...
def coverage_study(route: str, cells: Sequence[dict], reps: int, *, rng: np.random.Generator,
                   B: int | None = None) -> list[CoverageRow]: ...
def power_study(N: int, slopes: Sequence[float], reps: int, k_values: Sequence[int], *,
                rng: np.random.Generator, cache: NullCache) -> list[dict]: ...
```

- **`simulate_destructive_designs`.**
  - T1 and T2 draw N strengths. T1 fits the Weibull, and T2 counts the breaks below t.
  - T3 and T4 run the record-breaking protocol under the pass-t rule (`simulate_sequences` with k = 1, kind "lower").
  - T5 draws geometric counts of fibres loaded until the first break; it destroys one fibre per sequence. The counts go to `coord_from_counts`.
  - Destroyed counts are the measured observations: N for T1, the breaks for T2 and T5, and the records for T3 and T4.
- **`coverage_study`.** Each route simulates from a known parent, computes the route's interval and records coverage of the true coordinate. By monotonicity, the coverage of the measure interval equals that of the coordinate interval.
- **`power_study`.** Simulates Gumbel noise plus a linear trend, and records the rejection rates of G1, of the record-count test and of the record trend test, for k ∈ `k_values`.

### Data layer

**`src/krecord_kl/apps/data/`**: `registry.py`, `fetch.py`, `readers.py`, `provenance.py`.

```python
@dataclass(frozen=True)
class DatasetSpec:
    id: str
    title: str
    area: str
    required: bool                     # False for ghcn_daily and usgs_daily (item O4)
    access: str                        # "cran-tarball" | "ghcn-by-station" | "usgs-ogc-daily"
    locator: dict                      # cran: package, version (None until P0), object, members;
                                       # ghcn: stations, elements per station, end; usgs: site, parameter, statistic, end
    host: str
    citation: str
    terms: str                         # as known at design time; replaced by the recorded field at fetch
    variables: dict                    # column -> unit; the columns RawGuard protects
    known_issues: tuple[str, ...]

@dataclass(frozen=True)
class ManifestRow:
    dataset_id: str
    file: str
    role: str                          # "raw" | "processed"
    authority: bool                    # True for the file whose hash decides drift (CRAN: raw; GHCN, USGS: processed)
    source_url: str                    # no credentials are ever placed in a URL
    access_method: str
    version_or_end: str                # CRAN package version, or the end date of the extract
    retrieved_utc: str
    bytes: int
    md5_published: str                 # CRAN current files only, from PACKAGES; "" otherwise
    sha256: str
    rows: int
    columns: str
    licence_field: str
    licence_source: str                # e.g. "DESCRIPTION" or "17 U.S.C. 105"
    citation: str
    transform: str
    status: str                        # "ok" | "drift-accepted" | "failed: <reason>"

DATASETS: dict[str, DatasetSpec]       # the seven data sets of §"Data Sources"
DEFAULT_CACHE: Path                    # <repository root>/data/cache, found by walking up to pyproject.toml; else ./data/cache
class DataMissing(FileNotFoundError): ...
class DataDrift(RuntimeError): ...

def fetch(dataset_id: str, cache: Path = DEFAULT_CACHE, *, refresh: bool = False, accept_drift: bool = False,
          timeout: float = 60.0) -> list[ManifestRow]: ...
def fetch_all(cache: Path = DEFAULT_CACHE, *, required_only: bool = False, **kw) -> dict[str, list[ManifestRow] | Exception]: ...
def verify(cache: Path = DEFAULT_CACHE) -> list[str]: ...
def load(dataset_id: str, cache: Path = DEFAULT_CACHE) -> "pandas.DataFrame": ...
def read_cran(tar_path: Path, members: Sequence[str], max_member_bytes: int = 50 * 2**20) -> dict[str, bytes]: ...
def read_rda_object(raw: bytes, name: str, workdir: Path) -> "pandas.DataFrame": ...
def read_ghcn_by_station(gz_path: Path, station: str, elements: Sequence[str], end: str) -> "pandas.DataFrame": ...
def read_usgs_ogc_csv(pages: Sequence[Path], end: str) -> "pandas.DataFrame": ...
```

Behaviour of `fetch`:
- **Without a cached file,** or with `refresh=True`, it downloads under the rules of §"Data Sources". The download goes to a temporary file under a byte cap; the hash is computed; the processed table is written by the fixed-format writer; then both files are moved into place.
- **With a manifest row,** it compares the hash of the authority file. A mismatch raises `DataDrift` and leaves the cached files untouched, unless `accept_drift` is set. In that case the new files replace the old ones, which are kept as `<name>.prev`, and the row is written with status "drift-accepted".
- **With no manifest row** (first fetch), the row is written with status "ok".
- **With a cached file and no `refresh`,** it only verifies the file.

`read_rda_object` writes the member to a temporary file in `workdir` for `rdata.read_rda` and deletes it after parsing (rdata 1.0.0 was released on PyPI on 15 August 2025, and 1.1.0 on 11 June 2026). It converts R data frames and numeric vectors only.

### Report layer

**`src/krecord_kl/apps/report/`**: `style.py`, `figures.py`, `tables.py`, `markdown.py`, `lint.py`.

```python
def apply_style() -> None: ...
def save_figure(fig, path: Path, data: Mapping[str, ArrayLike], *, guard: "RawGuard",
                exempt: Sequence[str] = ()) -> tuple[Path, Path]: ...
def write_table(rows: Sequence[Mapping], path: Path, *, guard: "RawGuard", exempt: Sequence[str] = ()) -> Path: ...

class RawGuard:
    def __init__(self, arrays: Mapping[str, ArrayLike], min_rows: int = 20, min_matches: int = 5): ...
    def check(self, name: str, column: ArrayLike) -> None: ...      # raises RawDataError

class RawDataError(ValueError): ...

class Report:
    def __init__(self, case_id: str, title: str, kinds: Sequence[str], synthetic: bool): ...
    def limits_section(self, decision: str, adds: str, cannot: str) -> None: ...
    def gates_section(self, gates: Mapping[str, GateResult]) -> None: ...
    def section(self, heading: str, text: str) -> None: ...
    def table(self, path: Path, caption: str, *, template: str, source: str) -> None: ...   # no defaults
    def figure(self, path: Path, caption: str) -> None: ...
    def missing(self, dataset_id: str, reason: str, required: bool) -> None: ...
    def provenance(self, rows: Sequence[Mapping]) -> None: ...
    def write(self, path: Path) -> Path: ...

def lint(report_dir: Path) -> list[str]: ...
```

Behaviour:
- **`RawGuard`.**
  - Holds the columns listed in each loaded data set's `DatasetSpec.variables`, both as stored and after the reader's unit conversions.
  - `check` raises `RawDataError` for a value column with at least `min_rows` values of which at least `min_matches` equal observations exactly.
  - Columns named in `exempt` are not checked: labels, years, fixed thresholds and declared summary statistics (n, minimum, maximum, quantiles).
- **`save_figure`.** Writes the PNG at 200 dpi and a CSV of the plotted values, after the guard has checked them.
- **Plotted observations.** Figures that show observations (Figures 1.1, 2.4a and 3.1b) draw them in the PNG only. Their captions name the data source and licence. P0 checks for each data set that its licence allows such figures, and replaces a figure by a summary-only version where it does not.
- **`write_table`.** Writes CSV with floats as `repr` (17 significant digits); `report.md` shows rounded copies. Cross-environment comparisons use the CSVs.
- **On-disk contract read by `lint`.**
  - `report.md` starts with a block of `key: value` lines between two `---` lines: `case_id`, `kinds` (comma-separated) and `synthetic` (true or false).
  - `tables/index.csv` lists every table with the columns name, caption, template ("F", "D", "data-free" or "none"), measure ("yes" or "no") and source ("data" or "data-free"). Tables without a measure, such as `gates.csv`, the data cards, `designs.csv`, `premiums.csv` and `venice_rlargest.csv`, have template "none" and measure "no".
  - `figures/index.csv` lists every figure with its CSV.
  - The Gates section contains one line per series of the form `Verdict (<series>): not rejected` or `Verdict (<series>): rejected`.
- **`lint` checks.** For each `report.md`:
  - The headings "Decision", "Domain results", "Gates", "Coordinate", "What the measure adds", "What it cannot do" and "Provenance" are present.
  - The fixed sentence of every kind listed in `kinds` is present.
  - A matched-parents panel is present, as a figure named `matched_parents.png` or `matched_tails.png`.
  - Every table in `tables/index.csv` has a template and a measure flag. Every table with measure "yes" and template "F" or "data-free" has the columns `cond_prob_n` and `cond_prob_m`. Template D tables show a data-free constant and need neither (the reporting rule, Template D).
  - Inside the Gates section, no verdict line uses "confirmed", "admissible" or "passed".
  - Every listed figure and table exists, and each figure has its CSV.
  - `provenance.csv` is non-empty.
  - No absolute paths appear.
  - Every missing data set has a stated reason.
  - A report with `synthetic: true` carries the heading "SYNTHETIC DATA: not a result".

### Case studies module

**`src/krecord_kl/apps/cases/`**: `common.py`, `cs1_reliability.py`, `cs2_climate.py`, `cs3_insurance.py`, `cs4_design.py`.

```python
@dataclass
class CaseContext:
    out: Path
    cache: Path
    seed: int
    quick: bool
    synthetic: bool                    # tests and `case run --synthetic` only; reports are labelled
    def rng(self, section: str) -> np.random.Generator: ...
        # default_rng(SeedSequence(seed, spawn_key=(stable_hash(section),)))

@dataclass
class CaseResult:
    case_id: str
    report: Path
    figures: list[Path]
    tables: list[Path]
    warnings: list[str]
    missing_required: list[str]
    missing_optional: list[str]
    seconds: float

CASES: dict[str, Callable[[CaseContext], CaseResult]]   # "reliability", "climate", "insurance", "design"
```

- `quick=True` uses the quick-mode sizes of the cost table (§"Case Studies"); the reduction factors are listed in each module's docstring.
- `stable_hash` is the first 8 bytes of the SHA-256 of the section name, read as an integer.

### Command line

`src/krecord_kl/apps/cli.py` with `main(argv: list[str] | None = None) -> int`, `src/krecord_kl/apps/__main__.py`, and the console script `krecord-kl-apps`.

```text
python -m krecord_kl.apps data list [--csv]
python -m krecord_kl.apps data fetch (ID ... | --all [--required-only]) [--cache DIR] [--refresh] [--accept-drift]
python -m krecord_kl.apps data verify [--cache DIR]
python -m krecord_kl.apps data show ID [--csv]
python -m krecord_kl.apps case list
python -m krecord_kl.apps case run (ID | all) [--out DIR] [--cache DIR] [--seed N] [--quick] [--synthetic]
python -m krecord_kl.apps report lint [DIR]
python -m krecord_kl.apps coord --sample FILE --column NAME --t T [--k K] [--kind upper|lower] [--level L]
                                [--measure N M] [--csv]
python -m krecord_kl.apps design radius --n N --m M --eps E [--csv]
python -m krecord_kl.apps design threshold --h H --n N --m M [--k K] [--parent SPEC] [--csv]
python -m krecord_kl.apps design return-period --n N --m M --k K --T T [T ...] [--csv]
```

- **Inputs and defaults.**
  - `--sample FILE` is a UTF-8 CSV file with a header row, comma-delimited; `--column` names the column.
  - The default `DIR` of `report lint` is `results/apps`; the default cache is `DEFAULT_CACHE`; the default `--out` is `results/apps`.
  - `--required-only` is valid only with `--all`.
  - `data show ID` prints the data card fields and the manifest rows of the data set.
- **Parents.** SPEC uses the grammar of the existing command line (`krecord_kl.cli.parse_parent`: exp, weibull, finite, uniform, power). `parse_parent` raises `SystemExit` on a bad specification; `main` catches it and returns 2 with its message.
- **Output.** Every command prints a two-column table (field, value), or CSV with `--csv`. `coord --measure` prints the fields of Template F, labelled "threshold supplied by the user", and the fixed sentence of its kind. The `design` commands print data-free rows.
- **Other design calculations** (replicate bounds, index-offset table, efficiency table) and the gate and record statistics are Python calls, shown in `docs/apps.md`.
- **Exit status.**
  - 0: success, including a gate that rejects, and a `case run` with optional data sets missing (recorded in the report);
  - 2: usage or domain error (one line on stderr, as in the library's `kl` command);
  - 3: data missing: `case run` when a required data set of the requested case is not cached, or `data fetch` when a requested download failed;
  - 4: data drift detected (`data fetch`, `data verify`);
  - 5: `report lint` found problems.

### Data layout and provenance

```text
data/
  README.md                 how to fetch; the no-vendoring rule; licences; hosts that need network access
  manifest.csv              committed; one ManifestRow per raw and processed file
  cards/<id>.md             committed; one data card per data set
  cache/                    ignored by git
    raw/<id>/<file>         CRAN tarball, GHCN csv.gz, USGS CSV pages
    processed/<id>.csv      tidy table, fixed-format writer, LF line endings
results/apps/<case>/
  report.md                 with the key: value header block
  figures/index.csv, figures/<name>.png and figures/<name>.csv   (computed values only)
  tables/index.csv, tables/<name>.csv                            (estimates and summaries only)
  provenance.csv
  run_log.txt               warnings (for example ConditioningWarning), missing data sets, refit failures, timings
tests/apps/fixtures/        synthetic only: fixtures/*.csv, fixtures/*.csv.gz, fixtures/tiny.rda,
                            generated by tests/apps/fixtures/make_fixtures.py
```

**Data card (`data/cards/<id>.md`).** Contents:
- title;
- source and citation;
- access method with the exact URL pattern;
- licence and terms, with where they were read;
- variables and units;
- size;
- known issues (ties, truncation, trends, revisions, regulation, station moves);
- the transform from raw to processed;
- how the case studies use the data set.

**`provenance.csv` per case.** Rows of (key, value):
- the krecord_kl version and git commit (`git rev-parse HEAD` if available, else "unknown");
- the platform, and the versions of Python, numpy, scipy, mpmath, pandas, matplotlib and rdata;
- every dataset_id with the SHA-256 of its authority file, or "missing: <reason>";
- the root seed;
- every fixed choice the case uses (§"Fixed Choices"), and any reduction made under the cost-table rule;
- quick or full, and synthetic or real;
- the start and end time.

**Reproducibility.** Byte-identical tables are expected only for a second run in the same environment (platform and package versions as in `provenance.csv`). Across environments, the full-precision CSV values are compared: closed forms to 10⁻⁹ relative, and simulated quantities to 3 Monte Carlo standard errors.

## Case Studies

Each case study is one module in `src/krecord_kl/apps/cases/`. It writes to `results/apps/<case>/`, and its report follows the reporting rule and the gate rule. The figure and table names below are fixed, and `lint` and the tests check for them.

Every report has these sections:
1. Decision;
2. Domain results;
3. Gates;
4. Coordinate;
5. What the measure adds;
6. What it cannot do (with the matched-parents panel);
7. Provenance.

### CS1 `reliability`: Glass-Fibre Strength, Proof Loads and Record-Breaking Tests

- **Root seed:** 20261201.
- **Fixed choices:** §"Fixed Choices". The design check uses 1000 simulated experiments per design, size, parent and load for T1, T2 and T5, and 500 for the likelihood fits of T3 and T4 (100 and 50 in quick mode). The data bootstrap uses B = 999 (99 in quick mode).

| Output | Content |
|---|---|
| Table 1.1 `data_card.csv` | n, minimum and maximum (declared summary statistics), `tie_summary`, the absence of testing order, licence and source |
| Table 1.2 `coordinates.csv` (Template F) | for each t, k and method (Clopper–Pearson; Weibull parametric bootstrap): F(t) with interval, u with interval, D̄_{n,m}(u) with interval, `cond_prob_n` and `cond_prob_m`, κ |
| Table 1.3 `designs.csv` | analytic rows (R9 for T2, T4 and T5; the Weibull Fisher information for T1; "simulation only" for T3) for every size of §"Fixed Choices", and simulated rows at the check sizes. Each row gives, for one design T1–T5, parent, load and size: mean fibres loaded and destroyed, relative RMSE of F̂(t), and the coverage with Monte Carlo SE and mean width of the design's interval (Wald for T1 and parametric T3, §"Use Cases by Area", Area 1) |
| Table 1.4 `matched_parents.csv` | Weibull, lognormal and gamma matched at F̂(1.0): parameters, D̄_{2,1}(u) (identical), B1 and B10 lives (different) |
| Table 1.5 `multiload.csv` (added later, D86) | F wanted at K = 2, 5, 10, 20 loads over [1.0, 1.3] to relative RMSE 0.1 or 0.2 at each: size, mean fibres loaded and destroyed for each design and testing scheme (separate tests at each load, one test to the highest load, record counts) under both fitted families, from the large-sample formulas of Table 1.3 |
| Figure 1.1 `ecdf_fits.png` | the empirical distribution function with its pointwise Clopper–Pearson band (CSV: band on a 200-point grid), fitted Weibull, lognormal and gamma, proof loads marked |
| Figure 1.2 `design_efficiency.png` | relative RMSE of F̂(t) against fibres destroyed (panel a) and against fibres loaded (panel b): analytic curves with the simulated check points; five designs, two parent models |
| Figure 1.3 `matched_parents.png` | panel a: the three distribution functions crossing at t = 1.0; panel b: D̄_{2,1} against t for the three, equal at 1.0; panel c: B1 lives |

### CS2 `climate`: Gates, Fixed-Level Probabilities, Return Levels and Record-Breaking Probabilities

- **Root seed:** 20261202.
- **Fixed choices:** §"Fixed Choices".
- **Resampling:**
  - permutations B = 9999 (999 in quick mode);
  - jitterings 200 (20);
  - GEV bootstrap B = 999 (99), shared within a series;
  - spacing-test null B = 199 (19);
  - Venice J-largest bootstrap B = 199 (19).
- **Power study (Figure 2.2):** as fixed, with 1000 series per slope (100 in quick mode).

| Output | Content |
|---|---|
| Table 2.1 `data_cards.csv` | per series: source, first and last year, dropped years, ties and resolution, licence |
| Table 2.2 `gates.csv` | per series (and the Venice residuals): G1 and G2 statistics, raw and Holm-adjusted p-values, verdict; range of p-values over jitterings |
| Table 2.3 `record_statistics.csv` (descriptive) | per series and k: the four Foster–Stuart counts with their expectations (R2) and two-sided p-values (null "exact-untied" or "permutation"); record trend statistic and p-value; spacing test (k = 1) |
| Table 2.4 `fixed_levels.csv` (Template F) | per series whose gate is not rejected (a series whose gate rejects gets one row labelled "gate rejected"), and per fixed level: F̄(t) (Clopper–Pearson; GEV bootstrap), s for k = 1, 2, 3, D_{n,m}(s) with interval, `cond_prob_n` and `cond_prob_m`; probability that the current record is broken above t within L = 10 and 30 years, with its approximate interval |
| Table 2.5 `return_levels.csv` (Template D) | per series whose gate is not rejected (a series whose gate rejects gets one row labelled "gate rejected"): t̂_T with approximate interval for T = 10, 50, 100; the data-free D_{n,m}(k ln T) as a constant; the 5 %, 50 % and 95 % points of `true_exceedance_at_estimate` |
| Table 2.6 `venice_rlargest.csv` | J = 1, 2, 3, with and without trend: parameters with standard errors, log-likelihood, t_100 in 2011 with approximate interval and its width; gate on the standardised residuals |
| Table 2.7 `records_only_fit.csv` | Gumbel fitted from the k = 1 records with times against the Gumbel fit to the full series: parameters with observed-information standard errors, and t_100 for series whose gate is not rejected; a series whose gate rejects gets the parameters only, labelled "gate rejected: comparison of records-only and full-series fits only"; "skipped: fewer than 5 records" where it applies |
| Figure 2.1 `record_counts.png` | per series: cumulative upper record count against year, with the 95 % null band (exact for untied series, permutation for tied), forward and backward |
| Figure 2.2 `trend_power.png` | power against trend slope of G1 (Mann–Kendall), the record-count test and the record trend test, k = 1, 2, 3 |
| Figure 2.3 `record_break.png` | for series whose gate is not rejected (a series whose gate rejects gets a panel labelled "gate rejected"): P(record broken above t within L years) against t, with band, L = 10 and 30 |
| Figure 2.4 `venice.png` | panel a: annual maxima with the fitted trend (observations in the PNG only); panel b: width of the t_100 interval against J |
| Figure 2.5 `matched_parents.png` | GEV (fitted ξ̂ and σ̂), Gumbel (fitted σ̂) and lognormal (σ = 0.5) matched at the fixed Fort Collins level of §"Fixed Choices": equal D_{n,m}(s) at that level, different 1000-year levels |

### CS3 `insurance`: ECOMOR and Largest-Claims Treaties

- **Root seed:** 20261203.
- **Fixed choices:** §"Fixed Choices".
- **Resampling and simulation:**
  - premium simulation: 200 000 periods for the point estimate (20 000 in quick mode), and 20 000 per bootstrap replicate (2000);
  - parametric and year-block bootstraps, B = 199 each (19);
  - within-day orders 200 (20);
  - dispersion-test draws B = 9999 (999).
- **Rejected gate:** if the Holm family rejects, Tables 3.4 and 3.5 and Figure 3.2 move to the section "sensitivity: stationarity or Poisson counts rejected".

| Output | Content |
|---|---|
| Table 3.1 `data_cards.csv` | both portfolios: claims, periods, reporting threshold, inflation basis, ties in dates, licence |
| Table 3.2 `gates.csv` | G1, G2 (largest p-value over within-day orders; Danish only) and the dispersion test at each level, with Holm-adjusted p-values and verdict; descriptive record counts for k = 1, 2, 5 |
| Table 3.3 `retention.csv` (Template F) | per level t: claims above t ("no exceedances" where 0); μ̂ with the Garwood interval (Poisson model) and the year-block interval (approximate); F̄(t) with Clopper–Pearson interval; model μ; D̄_{r+1,r′+1}(μ) with interval for the three treaty pairs; `cond_prob_n` and `cond_prob_m` |
| Table 3.4 `premiums.csv` | r = 1–10, ECOMOR and LCR: mean (or "infinite"), sd (or "infinite variance"), median and q90 with standard errors, Monte Carlo SE of the mean where defined, the two bootstrap intervals of the median, P(N < r + 1), the mean of the empirical yearly payouts; ξ̂ with interval; fractions of replicates with ξ ≥ 0.5 and ξ ≥ 1; the threshold sensitivity runs |
| Table 3.5 `matched_tails.csv` | GPD (ξ̂) and lognormal (σ = 1) tails with equal μ(20): retention measure (identical) and ECOMOR premiums (different) |
| Figure 3.1 `tail_fit.png` | panel a: mean excess against threshold on a 50-point grid; panel b: GPD quantile plot above the threshold (observations in the PNG only) |
| Figure 3.2 `premiums.png` | ECOMOR and LCR median and mean payout against r, with both bootstrap bands |
| Figure 3.3 `retention_kl.png` | D̄_{r+1,r′+1}(μ) against μ (data-free curves from `retention_kl`), with the data's μ̂(t) and intervals marked |
| Figure 3.4 `matched_tails.png` | the two tails crossing at t = 20; their premiums against r |

### CS4 `design`: Choosing n, m, k and t; Inversion; Calibration

- **Root seed:** 20261204.
- **Coverage repetitions:**
  - 1000 per cell for the exact routes, the product-limit route and the nonparametric bootstrap (B = 199);
  - 500 for the Weibull parametric bootstrap (B = 199, N = 50);
  - 100 for the rough check of the GEV 100-year level (B = 199, N = 100). Its coverage SE is about 0.02, so it detects only gross undercoverage.
  - Quick mode divides each by 10 and is exempt from the B ≥ 199 floor.
- **Parents:** Exponential(1), Weibull(2) and lognormal(0, 1).
- **Grid:** p ∈ {0.5, 0.1, 0.01}; R ∈ {5, 50}; N ∈ {50, 200}; k ∈ {1, 2}.

| Output | Content |
|---|---|
| Table 4.1 `radius.csv` (data-free) | one-sided rows of R10 for (n, m) ∈ {(2, 1), (1, 2), (3, 1), (6, 1), (3, 2), (2, 3), (6, 5), (5, 6)} and ε ∈ {0.1, 0.01, 0.001}, with H_tot, `cond_prob_n`, `cond_prob_m` and asymptotes; two-sided radii for the unordered pairs |
| Table 4.2 `replicates.csv` (data-free) | the three schemes of R8 for (n, m) ∈ {(2, 1), (3, 1)}, s ∈ {0.5, 1, 2, 5}, (α, β) ∈ {(0.05, 0.05), (0.05, 0.2)}; with O3, the simulated Neyman–Pearson size |
| Table 4.3 `readback.csv` | every reference value of quantity H(t) = D_{n,m}(s) in `tests/data/appendix_a_values.csv` (28 rows in all, of several quantities), read back to F̄(t) by `recover_survival` and compared with the true F̄(t) of its parent, with κ |
| Table 4.4 `coverage.csv` | coverage with Monte Carlo SE and mean width for each route of `studies.ROUTES` and each cell |
| Table 4.5 `index_offset.csv` (data-free) | D_{n+j,n}(s) for n ∈ {1, 2, 5}, j ∈ {1, 2, 3}, s ∈ {1, 2, 5}, with both conditioning probabilities |
| Table 4.6 `return_period.csv` (data-free) | D_{n,m}(k ln T) for (n, m) ∈ {(2, 1), (3, 1)}, k ∈ {1, 2, 3}, T ∈ {10, 50, 100, 1000}, with P(U_n > k ln T) and P(U_m > k ln T) |
| Figure 4.1 `master_curves.png` | D_{n,m}(s) and D̄_{n,m}(s) against the coordinate, with a second axis giving T = e^{s/k} for k = 1 |
| Figure 4.2 `kappa_map.png` | log₁₀ κ over (s, pair) |
| Figure 4.3 `coverage.png` | coverage against nominal, including the failure of the fixed-length count (R3) |
| Figure 4.4 `efficiency.png` | variance ratios of R9 against p, formula and simulation |
| Figure 4.5 `matched_parents.png` | three parents with equal F̄(t*): H(t) curves crossing at t*, and their quantiles |
| Figure 4.6 `tk_isolines.png` | isolines s = kΛ(t) in the (t, k) plane for one parent, labelled with D values |

### Cost Table

The counts follow from the fixed choices. The `D_past` unit cost is the documented 1–8 ms per value (`docs/api.md`), taken at its upper end. Every other unit cost is an assumption made for planning, not a measurement. The GEV fit cost is the largest uncertainty, and task P1.0 measures all of them on the target host. The GEV unit cost covers one start; the second start runs only after a failed first fit (`fit_parent`).

If a measured unit cost makes a case exceed its budget, sizes are reduced in this order, and each reduction is recorded in `provenance.csv`:
1. optional series;
2. design and coverage repetitions;
3. bootstrap B, keeping B ≥ 199 for data bootstraps in full mode.

The budgets are 30 minutes (1800 s) in full mode and 2 minutes in quick mode, per case, on one process.

| Case | Item | Count | Unit | Unit cost (s) | Basis of unit cost | Full (s) | Quick factor |
|---|---|---|---|---|---|---|---|
| CS1 | Weibull bootstrap of the data, shared by every t and k (B = 999) | 999 | Weibull fit | 0.002 | assumed | 2.0 | 1/10 |
| CS1 | T1 Weibull fits: 2 parents × N ∈ {50, 500} × 1000 experiments | 4 000 | Weibull fit | 0.002 | assumed | 8.0 | 1/10 |
| CS1 | T3 likelihood fits with times: 2 parents × 2 loads × R ∈ {5, 50} × 500 | 4 000 | record-likelihood fit | 0.02 | assumed | 80.0 | 1/10 |
| CS1 | T4 values-only likelihood fits: 2 parents × 2 loads × 2 sizes × 500 | 4 000 | record-likelihood fit | 0.02 | assumed | 80.0 | 1/10 |
| CS1 | T3 product-limit estimates: 2 parents × 2 loads × R ∈ {5, 50} × 1000 | 8 000 | product-limit estimate | 0.001 | assumed | 8.0 | 1/10 |
| CS1 | Wald intervals of T1 and parametric T3 (Hessian by central differences): 4 000 + 4 000 | 8 000 | Hessian | 0.002 | assumed | 16.0 | 1/10 |
| CS1 | record-breaking sequences simulated (T3, T4): 2 × 2 × (5 + 50) × 1000 | 220 000 | sequence | 5e-05 | assumed | 11.0 | 1/10 |
| CS1 | T2 and T5 experiments (binomial and geometric draws): 2 × 2 × 2 sizes × 1000 each | 16 000 | experiment | 0.0001 | assumed | 1.6 | 1/10 |
| CS1 | D̄ values: Table 1.2 end points (48) and Figure 1.3 curves (3 × 100) | 348 | D_past value | 0.008 | docs/api.md (1–8 ms) | 2.8 | 1/2 |
| CS2 | GEV bootstrap B = 999: 2 required series | 1 998 | GEV fit | 0.03 | assumed | 59.9 | 1/10 |
| CS2 | GEV bootstrap B = 999: 4 optional series | 3 996 | GEV fit | 0.03 | assumed | 119.9 | 1/10 |
| CS2 | spacing-test null B = 199 (k = 1): 6 series | 1 194 | GEV fit | 0.03 | assumed | 35.8 | 1/10 |
| CS2 | Venice J-largest: 6 fits, and bootstrap B = 199 of the 3 trend models | 603 | r-largest fit | 0.1 | assumed | 60.3 | 1/10 |
| CS2 | gate permutations B = 9999: 2 tests × 7 series (no cache for tied data) | 139 986 | statistic, N ≤ 125 | 0.0002 | assumed | 28.0 | 1/10 |
| CS2 | cached nulls for the jittered (untied) series: 2 tests × 7 values of N × 9999, once each | 139 986 | statistic, N ≤ 125 | 0.0002 | assumed | 28.0 | 1/10 |
| CS2 | jitter reruns of G1 and G2 against the cached nulls: 200 × 2 tests × 7 series | 2 800 | statistic, N ≤ 125 | 0.0002 | assumed | 0.6 | 1/10 |
| CS2 | record trend test under permutation (tied series): 3 k × 7 series × 9999, four counts per permutation | 209 979 | permutation, N ≤ 125 | 0.0002 | assumed | 42.0 | 1/10 |
| CS2 | `record_count_test` under permutation (tied series): 4 counts × 3 k × 7 series × 9999, one call per count | 839 916 | permutation, N ≤ 125 | 0.0002 | assumed | 168.0 | 1/10 |
| CS2 | power study: 6 slopes × 1000 series, cached nulls | 6 000 | series, all tests | 0.002 | assumed | 12.0 | 1/10 |
| CS3 | GPD refits: (parametric + year-block) × B = 199 × 2 portfolios | 796 | GPD fit | 0.02 | assumed | 15.9 | 1/10 |
| CS3 | top-claim values: (2 × 200 000 + 4 × 199 × 20 000) periods × 11 claims | 179 520 000 | cumhaz_inv value | 2e-07 | assumed | 35.9 | 1/10 |
| CS3 | G2: 200 within-day orders and 999 permutations for its moments (Danish) | 1 199 | statistic, N = 2167 | 0.005 | assumed | 6.0 | 1/10 |
| CS3 | Secura G1, fresh permutation null (tied years): 9999 | 9 999 | statistic, N = 371 | 0.001 | assumed | 10.0 | 1/10 |
| CS3 | dispersion tests: 3 levels × 2 portfolios × 9999 | 59 994 | statistic, one count per period | 5e-05 | assumed | 3.0 | 1/10 |
| CS3 | threshold-sensitivity premiums: 4 × 200 000 periods × 11 claims (the 4 GPD refits are negligible) | 8 800 000 | cumhaz_inv value | 2e-07 | assumed | 1.8 | 1/10 |
| CS3 | matched-tails premiums (Table 3.5): 2 parents × 200 000 periods × 11 claims | 4 400 000 | cumhaz_inv value | 2e-07 | assumed | 0.9 | 1/10 |
| CS3 | D̄ values: 2 portfolios × 3 levels × 3 pairs × 3, and 3 curves × 100 points | 354 | D_past value | 0.008 | docs/api.md (1–8 ms) | 2.8 | 1/2 |
| CS4 | Weibull parametric-bootstrap coverage: 500 repetitions × B = 199 (N = 50) | 99 500 | Weibull fit | 0.002 | assumed | 199.0 | 1/10 |
| CS4 | GEV 100-year level rough check: 100 repetitions × B = 199 (N = 100) | 19 900 | GEV fit | 0.03 | assumed | 597.0 | 1/10 |
| CS4 | exact routes: about 30 cells × 1000 repetitions | 30 000 | interval | 0.0005 | assumed | 15.0 | 1/10 |
| CS4 | efficiency simulation (Q4.5): 3 designs × 4 cells × 1000 repetitions | 12 000 | experiment | 0.0005 | assumed | 6.0 | 1/10 |
| CS4 | nonparametric bootstrap route: 6 cells × 1000 repetitions (B = 199 binomial redraws each) | 6 000 | repetition | 0.001 | assumed | 6.0 | 1/10 |
| CS4 | product-limit route: 4 cells × 1000 repetitions, R = 50 sequences each | 200 000 | sequence and its share of the fit | 0.0001 | assumed | 20.0 | 1/10 |
| CS4 | master curves and κ map: 4 pairs × 200 points of D̄, 600 points of D′ | 1 400 | D_past value | 0.008 | docs/api.md (1–8 ms) | 11.2 | 1/2 |

| Case | Full mode, sum of items (s) | Quick mode, sum of items (s) | Budget full / quick (s) |
|---|---|---|---|
| CS1 | 209 | 22 | 1800 / 120 |
| CS2 | 555 | 55 | 1800 / 120 |
| CS3 | 76 | 9 | 1800 / 120 |
| CS4 | 854 | 90 | 1800 / 120 |

## Tests

All toolkit tests live in `tests/apps/`, in 14 test files, and run offline unless marked.

**Markers.** There is one marker mechanism. `pyproject.toml` registers `slow` (existing), `network` and `data`, and sets `addopts = "-m 'not slow and not network and not data'"`. A later `-m` on the command line replaces it, so `pytest -m slow`, `pytest -m network` and `pytest -m data` run the deselected tests. The default selection must finish within 3 minutes.

**Discrete tests and tolerances.**
- For tests with discrete or Monte Carlo nulls, "correct size" means a rejection rate ≤ α + 3 Monte Carlo SE over the seeded repetitions.
- "Recovers parameters" means within 3 standard errors.
- "Mean score ≈ 0" means within 3 Monte Carlo SE of 0.
- Probabilities are compared to 10⁻¹² relative.

| File | Tests |
|---|---|
| `test_contract.py` | every library name used by `apps` exists at its module path with the expected parameters, including `krecord_kl.characterization.condition_number` and `krecord_kl._direct.H_direct` and `Hpast_direct`; the `Parent` hooks and attributes used by toolkit parents; in a subprocess, importing `krecord_kl.apps` does not import pandas, matplotlib or rdata |
| `test_sequences.py` | `extract_k_records` on hand-built sequences (k = 1, 2, 3; strict and weak ties; upper and lower; survivor counts, including the final 0 at a passing record); `simulate_record_values` spacings Exp(1) and counts Poisson(s) (seeded, Kolmogorov–Smirnov p > 0.001); the exactly-one-argument rules; `record_count_pmf` sums to 1 and has the mean and variance of R2; `count_before_passing` raises for ("fixed", None), for ("records", N) and for a pass level that does not cover t; the guard counterexample of R3 (mean count 1/3 among passing sequences of length 2, within 3 SE) |
| `test_coords.py` | `coord_from_sample` agrees with `estimate_residual_kl` (value and interval through `D`) on random samples; the tie convention at t for both kinds; p̂ = 0 and p̂ = 1 for each kind; Garwood limits against `scipy.stats.poisson` sums; the negative-binomial interval of `coord_from_counts` against a direct root solution of its defining equations, and `coord_from_stopping_counts` equal to it on sequences with the same counts; `quantile_from_sample` ranks and the None case; `coord_from_fit` with a shared `BootstrapFits`, failure counting and the support-end rules per kind; slow: pass-t Garwood coverage ≥ 0.95 − 3 SE at R = 5 and 50, and fixed-length coverage < 0.8 at R = 50 |
| `test_transforms.py` | every orientation row against direct integration (`_direct.H_direct` for upper records; an mpmath quadrature in the test for lower records and claims) at three points to 10⁻¹⁰; end-point maps contain the `_grid_image` extremes and agree with them to grid tolerance for eight pairs, including the coordinate ∞; the R5 monotonicity grid; `retention_from_coord` equals `measure_from_coord` with ranks r + 1; `retention_kl` and `return_period_measure` against `applications_design_checks.csv` to 10⁻⁸ absolute (that script matches the repository's reference values to 2.5 × 10⁻⁹ or better); κ and `threshold_sensitivity` against numerical derivatives; κ is NaN at the coordinates 0 and ∞ for each kind |
| `test_checks.py` | `gate` size under i.i.d. Gumbel series (N = 100, 2000 series) and power > 0.9 against a trend of 0.02 SD per year; G2 power against AR(1) with φ = 0.5; Holm with extra tests; cached nulls are independent of call order and equal fresh nulls in distribution on untied data; no caching when x or time is tied; `record_count_test` exact p-values on small N by enumeration, and permutation p-values with correct size on tied data; `poisson_dispersion_test` size; slow: `spacing_test` size; `matched_parents` probabilities at t for every family of the table |
| `test_fitting.py` | `fit_parent` recovers parameters from 10⁴ simulated values; the Weibull fit equals `scipy.stats.weibull_min.fit(floc=0)` to 10⁻⁶ in log-likelihood; `cov` against the bootstrap covariance on a large sample (within 20 %); `fit_gpd_tail` is continuous and strictly decreasing, and `cumhaz_inv` inverts `cumhaz` to 10⁻¹⁰; `fit_rlargest_gev` with J = 1 equals the GEV fit to 10⁻⁶ in log-likelihood, and its ξ → 0 branch is continuous; the `sample`/`refit` contract for each method; `fit_from_records`: the exponential closed form, agreement with numerical optimisation, `use_times=True` against brute-force simulation of the record-breaking protocol (mean score within 3 SE of 0), refusal of values-only fits on fixed-length series and of fewer than 5 records; `product_limit_from_records` equals Kaplan–Meier on the equivalent censored data, on the original scale for both kinds |
| `test_design.py` | the one-sided and two-sided radii against the check values, including s_nm = 0 and s_two_sided = 1.001 for (6, 5) at ε = 0.1; the three R8 schemes against the check values; `binary_kl`; `threshold_for_information` round trip and its `ConditioningWarning`; `index_offset_table` and `efficiency_table` against the check values |
| `test_insurance.py` | payouts on a hand-built portfolio, including periods with fewer than r + 1 claims; `simulate_top_claims` against brute-force Poisson simulation (two-sample KS on X₍₂₎); the R7 oracle conditional on N ≥ r + 1 (mean r/a, variance r/a²) on two seeds; Proposition E by simulation, untruncated and on the conditioning event (KS against truncated Gamma(j)); Proposition E by direct integration of the residual KL of X₍₂₎ against X₍₃₎ for exponential and Pareto claims; one simulation gives all r ≤ r_max; the heavy-tail rules (ξ ≥ 0.25, 0.5, 1), also for a `FromScipy` GPD with `xi` passed explicitly; `year_block_bootstrap` keeps whole periods |
| `test_extremes.py` | annual maxima with missing days, and water years with their labels; `record_break_probability` against simulation; `return_level`; `true_exceedance_at_estimate` on an exponential model with a known answer |
| `test_studies.py` | `simulate_destructive_designs` loaded and destroyed means against R1 and R9 at one size; each route of `ROUTES` runs on one small cell |
| `test_data.py` | every `DatasetSpec` complete; manifest round trip; SHA-256 verification, `DataDrift` with cached files untouched, and the first-fetch path; `read_cran` on a synthetic tarball: allowlist, size cap, rejection of path traversal, MD5 check; the redirect handler refuses another host and non-HTTPS; the key header is unredirected; `.rda` reader on `fixtures/tiny.rda` (skipped if rdata is absent); GHCN streaming and USGS snippets; the fixed-format writer gives the same bytes across runs; marked `network`: `fetch` of each data set; marked `data`: `load` of each cached data set |
| `test_report.py` | `lint` passes on a synthetic report, including a table with template "none" and a Template D table without conditioning-probability columns, and fails with a named message for each missing element of the on-disk contract; `RawGuard` refuses a column of observations (also after unit conversion) and accepts exempt and short columns; the "SYNTHETIC DATA" heading is required for synthetic runs |
| `test_cli.py` | every command on synthetic inputs: output fields, the Template F fields and fixed sentence of `coord --measure`, exit statuses 0, 2 (including a bad parent specification), 3, 4 and 5 |
| `test_cases_quick.py` (marked `slow`) | each case with `quick=True, synthetic=True` into a temporary directory: every listed output, and `lint` passes; marked `data` as well: the same on the real cache, skipped when the cache is absent |

The existing 277 fast and 7 slow tests are unchanged and must still pass.

## Acceptance Criteria

**Definition of "90 %".** The score is the sum of the points of the items that pass. An item scores only if it passes completely, except M5, which is scored per share.

The must-have items carry 90 of 100 points, and the optional items the other 10, which may be deferred. "90 % complete" means a score of at least 90 from the must-have items alone. That requires every must-have item, and every share of M5, to pass. A missing required data set therefore keeps the toolkit below 90 %, even if all other work is done.

Run times refer to the target host class: Windows, 8 logical cores shared, one process under 1.5 GiB.

**Must-have (90 points).**

| # | Points | Criterion | How it is checked |
|---|---|---|---|
| M1 | 10 | `src/krecord_kl/apps/` has every module of §"Technical Plan (Architecture)"; `pip install -e .[apps]` succeeds; `import krecord_kl.apps` loads no optional dependency (checked in phase P1) | `test_contract.py`; an install in a clean environment |
| M2 | 15 | Every function of the core API exists with its behaviour: every test of `test_sequences.py`, `test_coords.py`, `test_transforms.py`, `test_checks.py`, `test_fitting.py`, `test_design.py`, `test_insurance.py`, `test_extremes.py` and `test_studies.py` passes, including the oracles (R2 law; R3 coverage and refusal; R5 grid; R6 by simulation and by integration; R7; the orientation table against direct integration; the R8 and R10 values). Precondition: the proofs of R5 (Proposition B′) and R6 (Proposition E) are written out in `docs/theory.md` §11 and checked by a reviewer independent of their author, with the review recorded | `pytest -q tests/apps`; `pytest -q -m "slow and not data" tests/apps`; the proof-review record |
| M3 | 10 | Seven data specs. `data fetch --all --required-only` writes verified manifest rows for the five CRAN data sets. `data verify` passes. Data cards are complete, with the licence field read from DESCRIPTION. Readers and security rules are tested offline | `test_data.py`; the manifest in the commit |
| M4 | 10 | Every command of §"Command line", with its exit statuses and the reporting-rule fields | `test_cli.py` |
| M5 | 30 | Each share runs end to end on real data (`case run <id>`). It writes its outputs, with data CSVs, `provenance.csv` and `run_log.txt`, within the budgets of the cost table. The shares and their outputs:<br>CS1 glass, 7.5: all CS1 outputs.<br>CS2 Fort Collins, 3.75: Tables 2.1–2.5 and 2.7 for Fort Collins, and Figures 2.1, 2.2, 2.3 and 2.5.<br>CS2 Venice, 3.75: the Venice rows of Tables 2.1–2.3 and 2.7, Table 2.6 and Figure 2.4.<br>CS3 Danish, 5: all CS3 outputs for the Danish data.<br>CS3 Secura, 2.5: the Secura rows of Tables 3.1–3.4.<br>CS4, 7.5: all CS4 outputs; it uses only repository files.<br>A series whose gate rejects contributes rows labelled "gate rejected" to Tables 2.4, 2.5 and 2.7 and a "gate rejected" panel to Figure 2.3, in place of stationary results; the share passes when those rows and panels are present.<br>A share whose required data set could not be fetched scores 0, and so does the Secura share if the fetched object has no year column; there is no synthetic fallback | `case run all`; `test_cases_quick.py`; `run_log.txt` timings |
| M6 | 5 | `report lint results/apps` exits 0 | `test_report.py`; the lint run |
| M7 | 5 | The library is unchanged and free of regressions. `git diff` touches no file of `src/krecord_kl/` outside `apps/`. `pyproject.toml` changes only in the extra `apps` (scipy ≥ 1.11, pandas ≥ 1.5, matplotlib ≥ 3.6, rdata ≥ 1.0), the console script, the markers and `addopts`. The existing 277 fast and 7 slow tests pass | `git diff --stat`; `pytest -q`; `pytest -q -m slow` |
| M8 | 5 | Documentation: `docs/apps.md` (user guide: the limits section of this design, the CUJs, the commands), `docs/api_apps.md` (every public function), `data/README.md`, `docs/theory.md` §11 (R1–R10), and rows in `docs/index.md` and `README.md` | a drift report of the documents against the code |

**Optional (10 points).**

| # | Points | Item |
|---|---|---|
| O1 | 2 | A single-file HTML edition of the four reports with embedded figures, as `scripts/build_docs_html.py` does for the documentation |
| O2 | 2 | Profile-likelihood intervals for return levels and premiums, beside the bootstrap |
| O3 | 2 | `np_test_size`, and its column in Table 4.2 |
| O4 | 4 | The optional data sets: the GHCN-Daily (three series: TMAX at both stations, PRCP at Central Park) and USGS sections of CS2, run end to end within the budget |

## Non-Functional Requirements

- **Security.**
  - Only public data are used.
  - Downloads use the default user agent. CRAN tarballs are checked against CRAN's MD5 sums, and every file is pinned by SHA-256.
  - Tarball members are read in memory from an allowlist, under a size cap.
  - An API key is read from the environment and sent in a header that is not forwarded on redirects. It is never written to a file or placed in a URL.
  - Redirects are followed only to HTTPS URLs on the data set's host, and every download has a byte cap.
  - The toolkit has no telemetry.
- **Performance.**
  - Each case study runs within 30 minutes in full mode and 2 minutes in quick mode.
  - The default (fast) toolkit tests run within 3 minutes; the quick-mode case runs are marked `slow`.
- **Memory.**
  - One process uses less than 1.5 GiB.
  - Simulations are chunked: 4096 observations per block, and 50 000 periods per chunk of top claims.
- **Licensing.** No third-party data are committed. Committed results contain derived values only. Licence fields and sources are recorded per data set.
- **Rollout and rollback.** The subpackage is additive. Removing the following restores the current library:
  - `src/krecord_kl/apps/`, `tests/apps/`, `data/` and `results/apps/`;
  - `docs/apps.md`, `docs/api_apps.md` and the §11 of `docs/theory.md`;
  - the additions to `pyproject.toml`, `.gitignore`, `docs/index.md`, `README.md` and `CHANGELOG.md`.
  - The design record under `docs/designs/` (`applications_design.md`, `applications_design_review.md`, `applications_design_checks.py`, `applications_design_checks.csv`) predates the implementation and is kept.

## Risks and Mitigations

| Risk | Effect | Mitigation |
|---|---|---|
| Readers take H as new information about F | misleading reports | reporting rule, fixed sentences, matched-parents panels, `lint` |
| i.i.d. fails (trends in Venice, climate, claims) | exact statements invalid | the pre-registered gate; a rejected gate is a result; the Venice trend is modelled only in the r-largest fit, with a residual gate |
| Serial dependence (clustered fire claims, persistent climate) | intervals too narrow | G2 in the gate; the year-block bootstrap for claim counts |
| Ties (rounded data) | the R2 law and continuity fail | permutation nulls (exact with ties) for series of at most 500 values, and tie-corrected asymptotic nulls above; strict record rule; jitter only as sensitivity |
| Censored record counts | records-only intervals wrong (coverage 0.4625 in R3) | declared stopping rules; `CensoredCountError`; the times likelihood suggested |
| Low power of record statistics (about 5 records per 100 values) | gates miss trends | record statistics only descriptive; G1 in the gate; Figure 2.2 reports power; the verdict is "not rejected", never "confirmed" |
| Thresholds chosen from data | exact coverage lost | thresholds fixed in §"Fixed Choices"; Template D for any threshold chosen from the data |
| Many intervals per report | some fail to cover by chance | L5 stated in every report; no claim of simultaneous coverage |
| The proof of Proposition B′ or E is wrong | wrong intervals for lower records, or a wrong retention measure | proofs reviewed before M2 counts; R5 grid and R6 simulation and integration tests; `_grid_image` regression test |
| Heavy tails (GPD ξ ≥ 0.5 or ≥ 1) | infinite variance or mean; meaningless premium SDs | the heavy-tail rules of Area 3; replicates with ξ ≥ 1 counted and reported |
| Overdispersed claim counts | Garwood interval for μ and Poisson-based premium intervals too narrow | dispersion tests in the Holm family; the year-block intervals always printed beside the Poisson-model ones |
| Secura object lacks the year column | CS3 replication incomplete | the conditional guard of Area 3; the data card says so |
| A fixed level has no exceedances (Secura 7.5 million EUR) | an empty measure row | "no exceedances" printed and no measure row |
| CRAN moves a package to the Archive, or a new version changes a data set | fetch breaks or results change | the version and SHA-256 pinned at first fetch; the Archive path; `DataDrift` with explicit acceptance |
| The processed-file hash changes with a library upgrade | false drift | fixed-format writer; raw-file hash as the authority for CRAN |
| A redirect sends the API key to another host | credential leak | unredirected header; redirect handler restricted to HTTPS on the data set's host |
| Cached permutation nulls depend on processing order | results change when optional series are added | nulls seeded from their key, independent of the caller's generator |
| Data hosts unreachable, or network grants refused | case studies incomplete | CRAN data cover every area; optional sets scored separately (O4); no synthetic stand-ins |
| USGS services change: legacy WaterServices retired in the first quarter of 2027; API keys | fetch breaks | only the Water Data APIs; `USGS_API_KEY` from the environment, in a header; the extract pinned by end date and SHA-256 |
| GHCN files updated daily; quality-control revisions | hash drift | the extract is cut at 2025-12-31; `DataDrift` with explicit acceptance |
| WMO Resolution 40 limits on some non-US GHCN data | redistribution limits | US stations only |
| `.rda` format changes or unsupported objects; data stored in other formats inside the tarball | reader fails | reader used at fetch time only; processed CSV cached; supported formats listed; a failing data set is listed with the reason |
| A fitted GEV or GPD whose support does not reach t | the coordinate is at the end of its range | the per-kind rule of `coord_from_fit` (s = ∞ or u = ∞, or μ = 0), reported as "threshold beyond the fitted end point" |
| `FromScipy` parents are double precision only | no mp cross-check for fitted models | mp checks only for library parents; fitted models are checked by simulation |
| Measured unit costs exceed the planning assumptions (the GEV fit above all) | budgets missed | the measurement task P1.0 and the reduction order of the cost table |
| Excluding non-converged refits biases bootstrap intervals | intervals too narrow or shifted | the failure fraction printed beside every interval; "unreliable" above 5 % |
| Survivors weakened by proof loading (CS1) | design comparison optimistic for T2–T5 | assumption stated in the report; modelling it is out of scope |
| Index convention of the record-breaking likelihood | biased estimates | fixed in `fit_from_records`; tested against brute-force simulation |
| The cited GPD threshold for the Danish data is wrong | the "prior analyses" basis is misstated | the citation is checked in P0; the threshold stays fixed, and only its stated basis would change |

## Alternatives Considered

Each alternative is followed by the decision and the trade-off that decided it.

### Alternative A: Report H as the Headline Statistic of Every Case Study
- **Pros:** follows the paper's emphasis; a uniform presentation.
- **Cons:** at a threshold, H is a function of F̄(t) alone, so each such result is tail-probability inference in other units.
- **Decision:** not adopted. The coordinate is the primary estimand (an expected count, readable without the measure), and H is derived from it. A uniform headline was given up in order to report plainly that H adds nothing beyond F̄(t).

### Alternative B: The Fixed-Index k-Record Model of the ECOMOR Retention, Comparing Treaties with the k-versus-l Measure
- **Pros:** uses the paper's objects directly.
- **Cons:** the retention is a period-end order statistic with a random record index. At n = 1 the k-versus-l value is the constant ln(k/l) + l/k − 1, with no dependence on data.
- **Decision:** not adopted. Proposition E applies the same gamma-scale method to the right object, at the cost of a new proof to review.

### Alternative C: A Pooling Rule for Excess-of-Loss Layers Where D < ε
- **Pros:** a simple decision rule.
- **Cons:** by Pinsker's inequality, KL bounds only bounded payoffs. For (2, 1) at ε = 0.01 the radius lies where the conditioning probabilities are 0.02055 (index n) and 0.003021 (index m), and for (3, 1) where they are 1.578 × 10⁻⁴ and 1.514 × 10⁻⁶ (R10).
- **Decision:** not adopted. A table (the radius with both conditioning probabilities and H_tot) is used instead of a rule, because the rule would not control layer prices.

### Alternative D: Records-Only Intervals on Public Series, Using Permutations of One Sample as Replicates
- **Pros:** gives "replicates" from existing data.
- **Cons:** permuted sequences are dependent, and fixed-length sequences are censored (R3: coverage 0.4625).
- **Decision:** not adopted. Records-only inference is restricted to designs with a declared stopping rule. For observed series, the times likelihood is the correct likelihood.

### Alternative E: The Grid Image Interval without Proposition B′
- **Pros:** needs no monotonicity proof.
- **Cons:** a 65-point grid does not bound a non-monotone image between grid points, so the claim of validity without monotonicity is false.
- **Decision:** not adopted. Proposition B′ is proved (R5), intervals are mapped by their end points, and the grid is kept only as a regression test.

### Alternative F: Bootstrap H Directly instead of the Coordinate
- **Pros:** one resampling loop per measure.
- **Cons:** by monotonicity, the percentile intervals are the images of the coordinate's, so nothing is gained. Each measure costs B library evaluations, up to 999 × 8 ms ≈ 8 s per value at the documented `D_past` cost (`docs/api.md`), and the coordinate is hidden from the reader.
- **Decision:** not adopted. Coordinates are bootstrapped and end points mapped.

### Alternative G: A pandas-Based Numerical Core
- **Pros:** convenient grouping and I/O.
- **Cons:** a heavier import, and a dependency the library does not need. The core's contract (numpy, scipy and the library only) could no longer be tested.
- **Decision:** not adopted. pandas is used only in the data and report layers, imported lazily.

### Alternative H: Profile Likelihood as the Primary Interval for Return Levels and Premiums
- **Pros:** better small-sample behaviour than the percentile bootstrap for long return periods.
- **Cons:** more code per family and model, and no uniform route through the coordinate layer.
- **Decision:** kept as optional item O2. CS4 measures the bootstrap's coverage, and CS2 labels return levels "approximate" if it undercovers.

### Alternative I: pooch, or Another Download Manager
- **Pros:** mature caching and hash checks.
- **Cons:** an additional dependency, and the allowlisted in-memory tar reading, CRAN MD5 lookup and URL redaction would still have to be written. The standard library covers the rest.
- **Decision:** not adopted. This trades convenience for one dependency fewer, and keeps the allowlist, redirect and redaction code in the project, where it is tested.

### Alternative J: An External Extreme-Value Package for GEV, GPD and r-Largest Fits
- **Pros:** tested fitting code.
- **Cons:** an additional dependency whose models would need adapters to the library's `Parent` interface, and it does not provide the record-specific estimators.
- **Decision:** not adopted. scipy distributions and toolkit likelihoods are used, with tests against scipy fits.

### Alternative K: Commit the Data Sets to the Repository
- **Pros:** offline reproducibility from a clone.
- **Cons:** the CRAN data sets ship in packages under their own licences (GPL for some, as known at design time; confirmed in P0) and come from separate original sources; the repository is MIT.
- **Decision:** not adopted. Data are fetched, cached and checked by SHA-256, and tests use synthetic fixtures.

### Alternative L: Read `.rda` Files through an R Installation or a Compiled Reader
- **Pros:** complete support of R objects.
- **Cons:** adds R, or compiled wheels, to the toolchain.
- **Decision:** not adopted. `rdata` (pure Python, MIT) is used at fetch time only.

### Alternative M: A Minimal Toolkit (Transform Layer and One Case Study)
- **Pros:** less code and faster delivery.
- **Cons:** does not cover the four requested areas.
- **Decision:** not adopted. The four case studies are kept, and each puts the domain quantity first and keeps the measure sections short where H only relabels F̄(t).

### Alternative N: A Separate Distribution `krecord-kl-apps`
- **Pros:** isolates the library's release cycle from data hosts.
- **Cons:** the user asked for a subpackage.
- **Decision:** not adopted. The layering, the optional extra and the contract test give most of the isolation.

## Open Questions

1. **Obtainability.** No download was executed in this design session (§"Data Sources"). Task P0 records the outcome per data set. A case whose required data cannot be fetched is re-scoped before P3.
2. **Proof review.** The proofs of Proposition B′ (R5) and Proposition E (R6) need an independent review (precondition of M2).
3. **Literature attribution.**
   - Is the product-limit estimator for record-breaking data with survivor counts the nonparametric estimator of Samaniego and Whitaker (1988)? Until this is checked, it is described as the Kaplan–Meier estimator applied to the censored data.
   - The Danish GPD threshold citation is to be checked in P0.
4. **Secura structure.** Does the fetched object have the year column documented in its help page?
5. **USGS access.** Is an API key needed for the paged daily-values query at this volume?
6. **Secura levels.** Is the largest Secura claim above 7.5 million EUR? If it is not, the third level prints "no exceedances".

## Additional Resources

**Repository.**
- `README.md`, `docs/theory.md`, `docs/api.md`, `docs/numerics.md`, `docs/corrections.md`, `docs/designs/krecord_kl_design.md`, `tests/data/appendix_a_values.csv`;
- `docs/designs/applications_design_checks.py` and its output `applications_design_checks.csv`;
- `docs/designs/applications_design_review.md`.

**How the references were checked.**
- *Retrieved in this session* (web search on 2026-12-01, or a repository file): McNeil (1997); Samaniego and Whitaker (1986, 1988); Smith (1986); Smith and Naylor (1987, journal and pages); Katz, Parlange and Naveau (2002, journal and pages); Menne et al. (2012); arXiv:1905.05527; the rdata releases; the USGS notice; the GHCN readmes; Dziubdziela and Kopociński (1976), from `docs/corrections.md`.
- *From general knowledge, not retrieved*, to be checked against the sources in P0: all other entries below, and the titles of Smith and Naylor (1987), Katz, Parlange and Naveau (2002) and Menne et al. (2012).

**Source paper.** The original draft, Kullback Leibler measure between two residual lifetime distributions of k-record values. Manuscript (`reference/paper_source.tex`).

**Records.**
- Arnold, B. C., Balakrishnan, N. and Nagaraja, H. N. (1998). *Records*. Wiley.
- Dziubdziela, W. and Kopociński, B. (1976). Limiting properties of the k-th record values. *Zastosowania Matematyki* 15, 187–190.
- Foster, F. G. and Stuart, A. (1954). Distribution-free tests in time-series based on the breaking of records. *Journal of the Royal Statistical Society B* 16, 1–22.
- Samaniego, F. J. and Whitaker, L. R. (1986). On estimating population characteristics from record-breaking observations. I. Parametric results. *Naval Research Logistics Quarterly* 33, 531–543.
- Samaniego, F. J. and Whitaker, L. R. (1988). II. Nonparametric results. *Naval Research Logistics* 35, 221–236.
- Gulati, S. and Padgett, W. J. (2003). *Parametric and Nonparametric Inference from Record-Breaking Data*. Springer.

**Extremes and data.**
- Smith, R. L. (1986). Extreme value theory based on the r largest annual events. *Journal of Hydrology* 86, 27–43.
- Smith, R. L. and Naylor, J. C. (1987). A comparison of maximum likelihood and Bayesian estimators for the three-parameter Weibull distribution. *Applied Statistics* 36, 358–369.
- Coles, S. (2001). *An Introduction to Statistical Modeling of Extreme Values*. Springer.
- Katz, R. W., Parlange, M. B. and Naveau, P. (2002). Statistics of extremes in hydrology. *Advances in Water Resources* 25, 1287–1304.
- Menne, M. J. et al. (2012). An overview of the Global Historical Climatology Network-Daily database. *Journal of Atmospheric and Oceanic Technology* 29, 897–910.
- McNeil, A. J. (1997). Estimating the tails of loss severity distributions using extreme value theory. *ASTIN Bulletin* 27, 117–137.
- Beirlant, J., Goegebeur, Y., Segers, J. and Teugels, J. (2004). *Statistics of Extremes: Theory and Applications*. Wiley.

**Reinsurance.**
- Thépaut, A. (1950). Une nouvelle forme de réassurance: le traité d'excédent du coût moyen relatif (ECOMOR). *Bulletin Trimestriel de l'Institut des Actuaires Français* 49, 273.
- Albrecher, H., Beirlant, J. and Teugels, J. L. (2017). *Reinsurance: Actuarial and Statistical Aspects*. Wiley.

**Inference.**
- Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or fiducial limits illustrated in the case of the binomial. *Biometrika* 26, 404–413.
- Garwood, F. (1936). Fiducial limits for the Poisson distribution. *Biometrika* 28, 437–442.
- Mann, H. B. (1945). Nonparametric tests against trend. *Econometrica* 13, 245–259.
- Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics* 6, 65–70.
- Kaplan, E. L. and Meier, P. (1958). Nonparametric estimation from incomplete observations. *Journal of the American Statistical Association* 53, 457–481.
- Cover, T. M. and Thomas, J. A. (2006). *Elements of Information Theory*, 2nd edition. Wiley (data-processing and Pinsker inequalities).
- Bagnoli, M. and Bergstrom, T. (2005). Log-concave probability and its applications. *Economic Theory* 26, 445–469.
- Shaked, M. and Shanthikumar, J. G. (2007). *Stochastic Orders*. Springer (dispersive order).

**Services.**
- NOAA NCEI GHCN-Daily `readme.txt` and `readme-by_station.txt`;
- USGS Water Data APIs documentation and the [WaterServices decommissioning notice](https://waterdata.usgs.gov/blog/api-waterservices-decom/).

## Future Improvements

- **Non-stationary record models.** Record counts under a drifting parent, as a model rather than a gate.
- **Censored records-only intervals.** Exact intervals for counts censored by a fixed series length.
- **Cross-verification.** R5 and R6 checked in other systems, in the separate verification track.
- **Dependent claims.** Cluster models for claims from one event.

--------------------------------------------------------------------------------

## Detailed Implementation Plan

The work is split into phases with pass gates. No file outside the list below changes.

| Phase | Content | Pass gate |
|---|---|---|
| P0 (parallel with P1) | fetch spike: `data fetch --all` with network grants; record per data set the outcome, CRAN versions, `License` fields, member formats, the Secura columns and the Fort Collins overlap; check the Danish threshold citation | a manifest row (ok or failed with reason) for every data set; re-scoping decisions recorded |
| P1 | P1.0: measure the unit costs of the cost table on the target host, including `scipy.stats.weibull_min.fit` and `genextreme.fit`. Then the numerical core (`sequences`, `fitting`, `coords`, `transforms`, `checks`, `design`, `insurance`, `extremes`, `studies`) and its tests; proofs of R5 and R6 in `docs/theory.md` §11 and their independent review | M1, M2 |
| P2 | data layer, data cards, manifest | M3 |
| P3 | report layer and the four case studies | M5, M6 |
| P4 | command line and documentation | M4, M8 |
| P5 | review: one code reviewer in an iterative loop, then three reviewers working independently, then a drift report of the documents against the code; M7 | all must-have items |

### Target Files to Create/Modify

#### 1. `src/krecord_kl/apps/` core modules (Create)
- **Type / Scope:** the numerical core: `__init__.py`, `sequences.py`, `fitting.py`, `coords.py`, `transforms.py`, `checks.py`, `design.py`, `insurance.py`, `extremes.py`, `studies.py`.
- **Proposed Changes:** the classes and functions of §"Numerical core: package layout and public API", with the behaviour specified there.

#### 2. `src/krecord_kl/apps/data/` (Create)
- **Type / Scope:** the data layer: `__init__.py`, `registry.py`, `fetch.py`, `readers.py`, `provenance.py`.
- **Proposed Changes:** `DatasetSpec`, `DATASETS` (seven entries), `ManifestRow`, `DEFAULT_CACHE`, `fetch`, `fetch_all`, `verify`, `load`, the readers, the restricted redirect handler, the fixed-format writer, `DataMissing` and `DataDrift`.

#### 3. `src/krecord_kl/apps/report/` (Create)
- **Type / Scope:** the report layer: `__init__.py`, `style.py`, `figures.py`, `tables.py`, `markdown.py`, `lint.py`.
- **Proposed Changes:** `apply_style`, `save_figure`, `write_table`, `RawGuard`, `Report` and `lint`. The fixed sentences come from `transforms.FIXED_SENTENCE`.

#### 4. `src/krecord_kl/apps/cases/` (Create)
- **Type / Scope:** the case studies: `__init__.py`, `common.py`, `cs1_reliability.py`, `cs2_climate.py`, `cs3_insurance.py`, `cs4_design.py`.
- **Proposed Changes:**
  - `CaseContext`, `CaseResult` and `CASES`;
  - one `run(ctx) -> CaseResult` per module, producing exactly the outputs of §"Case Studies";
  - the fixed choices as module constants, and the quick-mode factors in the docstring.

#### 5. `src/krecord_kl/apps/__main__.py` and `cli.py` (Create)
- **Proposed Changes:** `main(argv) -> int` with the commands and exit statuses of §"Command line".

#### 6. `tests/apps/` (Create)
- **Proposed Changes:** the 14 test files of §"Tests", `conftest.py` (path set-up only), and `fixtures/make_fixtures.py` with its committed synthetic fixtures (`fixtures/*.csv`, `fixtures/*.csv.gz`, `fixtures/tiny.rda`).

#### 7. `data/README.md`, `data/manifest.csv`, `data/cards/<id>.md` (Create)
- **Proposed Changes:** as in §"Data layout and provenance". The manifest is written by the first fetch and committed.

#### 8. `results/apps/<case>/...` (Create, generated)
- **Proposed Changes:** produced by `case run all` on real data and committed: reports, figures, figure CSVs, tables, provenance and run logs.

#### 9. `.gitignore` and `pyproject.toml` (Modify)
- **Proposed Changes:**
  - `.gitignore`: add `data/cache/`.
  - `pyproject.toml`:
    - add `apps = ["scipy>=1.11", "pandas>=1.5", "matplotlib>=3.6", "rdata>=1.0"]` to `[project.optional-dependencies]`;
    - add `krecord-kl-apps = "krecord_kl.apps.cli:main"` to `[project.scripts]`;
    - register the markers `network` and `data`;
    - set `addopts = "-m 'not slow and not network and not data'"`.

#### 10. Documentation (Create or Modify)
- **Proposed Changes:**
  - create `docs/apps.md` and `docs/api_apps.md`;
  - add §11 "Record processes and applications" to `docs/theory.md`: R1–R10, with full proofs of R5 and R6 and their check identifiers;
  - add rows to `docs/index.md`;
  - add a README section "Applications toolkit" with the commands of CUJ 1;
  - add a `CHANGELOG.md` entry.

#### 11. `docs/designs/` (Create, this phase)
- **Proposed Changes:** `applications_design.md` (this document), `applications_design_review.md` (the review record), and `applications_design_checks.py` with its output `applications_design_checks.csv`.

### Verification Plan

- **Build:** `pip install -e .[apps,plot,test]`; `python -m krecord_kl.apps --help`; `python -m krecord_kl.apps case list`.
- **Unit tests:**
  - `pytest -q tests/apps`;
  - `pytest -q -m "slow and not data" tests/apps` (the slow tests that need no cache);
  - `pytest -q -m network tests/apps` (with network grants);
  - `pytest -q -m data tests/apps` (with a filled cache);
  - the existing suites `pytest -q` and `pytest -q -m slow`.
- **Static:** `python -m compileall src/krecord_kl/apps`.
- **End to end:** `python -m krecord_kl.apps data fetch --all`; `data verify`; `case run all`; `report lint results/apps`.
- **Reproducibility:** a second `case run all` on the same cache in the same environment, followed by a byte comparison of `results/apps/*/tables/*.csv`.
- **Reviews:** P5 as above.
