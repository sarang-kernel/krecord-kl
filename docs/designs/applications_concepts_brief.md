# Applications toolkit and case studies for the residual KL measure of k-records (krecord_kl.apps)

* **Author:** project maintainer (brief compiled under the user's delegation of 1 December 2026)
* **Date:** 2026-12-01
* **Status:** brainstorm output; input to `docs/designs/applications_design.md`

## Overview

The user wants applications of the paper's methods in four areas (reliability and destructive stress testing; climate and hydrology record extremes; insurance large claims with ECOMOR-type treaties; domain-neutral model checking and record design), built as a toolkit inside `krecord_kl` with four reproducible case studies. The toolkit is a package, a command line, tests and generated reports; there is no dashboard and no service.

The concept was stress-tested by seven fresh-context brainstorm reviewers, one per EGM lens: Design Critic, Codebase Details, Skeptical Architect, Comprehension, Implementation Readiness, Structural and Inventive Catalyst. Each received the same input (`brainstorm_input.md`); the Codebase Details and Implementation Readiness reviewers also received `docs/api.md`. The first replies of four reviewers were cut off at the length limit; those four were run again once with a larger limit and returned complete reports. All seven reports are kept beside this brief (`brainstorm_reports.md`).

## Analysis

**1. The central objection, raised by all seven reviewers.** For fixed (n, m, k), Proposition A makes H(t) a known, strictly monotone function of one number, the survival probability F̄(t). Every estimate, interval, sample size or test of H(t) at a given t is therefore an estimate, interval, sample size or test of F̄(t), relabelled. Use cases U1.1, U2.1, U2.3, U3.1, U3.2, U4.2 and U4.4 of the input estimated F̄(t) and reported it in nats. A toolkit built around those cases would present tail-probability inference as if it were new.

**2. What survives the objection.** The reviewers agreed on a smaller, honest content:
- *The gamma-scale coordinate is interpretable.* s(t) = −k ln F̄(t) is the expected number of upper k-record values at or below t (the k-record values form a unit-rate Poisson process on that scale). For lower records the coordinate is u(t) = −k ln F(t). Reports should lead with this coordinate and with F̄(t), and show H as a derived column.
- *Once the coordinate is estimated, everything else is a data-free transform.* All statistics live in one estimation layer; the measure, its exact interval (by the image of the coordinate's interval), the bounds and the inversion add no statistical step.
- *Distribution-free benchmarks exist.* H_tot does not depend on F or k; at a return-period level t_T (F̄(t_T) = 1/T) the measure is D(k ln T) with no data at all; the data only locate t_T.
- *The measure has operational meanings, but narrow ones.* It is the expected log-likelihood ratio per observation between the residual laws of two record indices (or two treaty orders); by Pinsker's inequality it bounds the total-variation distance by sqrt(H/2), which bounds differences of bounded quantities only; by the data-processing inequality it gives a necessary (lower-bound) number of replicates to tell two indices apart. Record indices are usually observed, so the last question is rare.
- *Insurance has an exact gamma-scale structure of its own.* With a Poisson(λ) number of claims per period, λF̄(X₍ⱼ₎) of the jth largest claim is Gamma(j, 1). The ECOMOR retention of a treaty of order r is X₍ᵣ₊₁₎, so the residual KL between the retentions of treaties r and r′ above a level t is D̄_{r+1,r′+1}(μ(t)), with μ(t) = λF̄(t) the expected number of claims above t per period. This is the paper's method applied to the right object (proposed here as Proposition E; it needs a written proof).

**3. Claims of the input that were corrected.**
- The expected number of k-records among N observations is 1 + Σ_{i=k+1}^{N} k/i, not Σ k/i; the destroyed-specimen count of a record-breaking test is therefore about k(1 + ln(N/k)) for general k, not ln N.
- The Poisson count N(t) of k-records at or below t is exact only if each sequence is observed until its running kth extreme passes t. On fixed-length series (every climate and claims series) the count is censored and the interval fails.
- Area 1 uses lower records; there the residual measure is D̄_{n,m}(u) (Proposition A′), not D. Proposition B covers D only; monotonicity of D̄ is not established in the repository. Until it is, an interval for D̄ must be the image of the coordinate interval (minimum and maximum), which is valid without monotonicity.
- ECOMOR settles on period-end order statistics with a random claim count; it is not the nth k-record for a fixed n, and the k-versus-l measure at n = 1 is the data-free constant ln(k/l) + l/k − 1. The fixed-index framing of U3.1 was dropped.
- The U3.3 pooling rule ("pool record indices above the threshold where D < ε for an excess-of-loss layer") does not control layer prices: small KL bounds only bounded payoffs (Pinsker), and the conditioning event is improbable where D is small.
- U4.3 must take the maximum of the two directions of the data-processing bound, count conditioned replicate sequences, and include the conditioning probability.
- Survivor counts in record-breaking tests clash with the record order k in notation; they are renamed c_i, and the convention (survivors after record i, tested at load r_i) must be fixed against Samaniego and Whitaker (1986).
- Gamma-scale spacing tests are not distribution-free once parameters are fitted; they need a parametric-bootstrap null. Record counts are distribution-free under i.i.d. continuous sampling, but ties break that.

**4. Data traps.** Venice sea levels have a strong trend; daily precipitation, discharge and claims are rounded (ties); the Danish fire losses are claims above 1 million DKK, inflation-adjusted, with several claims on one date; GHCN-Daily non-US stations can carry WMO Resolution 40 restrictions; the legacy USGS WaterServices are being retired (to February 2027) in favour of the Water Data APIs; CRAN data sets ship in GPL packages and are read from `.rda` files, which needs a reader outside numpy/scipy/mpmath.

**5. Architecture concerns.** Keep a pure numerical core with no I/O; keep data access and reporting in optional layers; make the dependency one-way (the toolkit imports the library, never the reverse); pin the library functions the toolkit uses in a contract test; simulate record values from the Poisson-process representation (cost proportional to the number of records, not to the sequence length).

**6. Ideal final result (Inventive Catalyst).** Adding H costs no extra statistics: a single coordinate-estimate object feeds every transform, and intervals propagate by taking images.

## Goals vs. Non-Goals

* **In-scope goals:**
  - A subpackage `krecord_kl.apps` with a coordinate layer (all estimation), a transform layer (all measures, data-free), record-sequence tools, i.i.d./ties gates, fitting, design calculations, an insurance module, data access with provenance, report generation and a command line.
  - Four case studies, one per area, each leading with the domain decision quantity and the coordinate, showing H as a derived quantity with a fixed statement of what it adds, and including a matched-parents panel that shows what it cannot do.
  - Exact intervals where they exist (binomial for full samples; Poisson for complete record counts and for claim counts), bootstrap intervals otherwise.
  - Public data with recorded source, access method, size, licence and checksum; offline tests on synthetic fixtures.
* **Out-of-scope non-goals:**
  - Dashboards, services, live data feeds.
  - Non-stationary record models beyond detection (trend is reported, not modelled, except the Venice trend in location used by the r-largest fit).
  - Using H as a goodness-of-fit statistic or as a pricing quantity.
  - Changes to the library core under `src/krecord_kl` (the toolkit adds a subpackage only).

## Alternatives Weighed

* **H as the headline statistic of every case study.** Rejected by author: it re-expresses F̄(t) (all seven reviewers).
* **Fixed-index k-record model of the ECOMOR retention, with the k-versus-l measure comparing treaties.** Rejected by author: the retention is a period-end order statistic with a random index, and the n = 1 k-versus-l value carries no data; replaced by the Poisson order-statistic representation (Proposition E).
* **Pooling rule for excess-of-loss layers from small D.** Rejected by author: Pinsker bounds only bounded payoffs, and the conditioning event is improbable where D is small; kept only as an indistinguishability-radius table that prints the conditioning probability.
* **Records-only intervals on public series, with pseudo-replicates from permutations of one sample.** Rejected by author: permuted replicates are dependent and the count is censored; records-only inference is used in simulated designs and in replicated test protocols only.
* **Mapping the Clopper–Pearson interval through D̄ as if D̄ were monotone.** Rejected by author until a proof is written and reviewed; the image of the interval is used instead.
* **Vendoring the CRAN data sets into the repository.** Rejected by author: GPL package data and separate provenance; data are fetched, cached and checked by SHA-256.
* **Reading `.rda` files with an R installation.** Rejected by author: adds a heavy runtime; a pure-Python MIT-licensed reader (`rdata`, PyPI) is used at fetch time only.
* **One or two case studies only (Skeptical Architect).** Rejected by author: the user asked for four areas; instead each study shortens the parts where H only relabels F̄(t).
* **A separate distribution for the toolkit.** Rejected by author: the user asked for a subpackage; optional extras keep the core light.

## Key Decisions & Staging for Next Steps

1. The primary estimand of the toolkit is the gamma-scale coordinate: s (upper records), u (lower records) or μ (Poisson claim counts). H, D̄, bounds, thresholds and inversions are derived from it.
2. Every report prints, in this order: the domain decision quantity; the coordinate with its interval; F̄(t) (or F(t)); then H with its interval, the conditioning probability and the condition number κ; then the fixed sentence that H carries no information beyond F̄(t) at that t.
3. Every data case study starts with a gate: tie summary, exact record-count test (forward and backward), permutation trend test, dispersion test for counts where relevant. A failed gate is reported as a result.
4. Area 3 is rebuilt on period-end order statistics with Poisson counts (Proposition E) and an O(r) simulation of the top claims for ECOMOR premiums, validated against the exponential-claims oracle (payout Gamma(r)).
5. Area 1 compares four test designs (full destructive, proof test at t, record-breaking with survivor counts, record values only) by precision of F(t) per specimen destroyed and per specimen loaded.
6. Records-only intervals require the pass-t stopping rule; the code refuses censored counts.
7. New mathematical statements used by the toolkit (record-process facts, Proposition B′ for D̄, Proposition E) are listed with their status, a proof or proof sketch, and the test that checks them.
8. A stdlib-only check script computes every number quoted in the design (`docs/designs/applications_design_checks.py`).
