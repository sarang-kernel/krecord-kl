# Design review record: applications toolkit and case studies
* **Target:** `docs/designs/applications_design.md`.
* **Versions reviewed:** version 1 (stages 5–7), version 1.1 (stages 8–9). The resolved text is version 2.
* **Date:** 2026-12-01.
* **Status:** resolved. Open items are listed in §"Open items".
* **Reviewers:** independent fresh-context reviewers, identified here by neutral labels (Reviewer A to Reviewer J). None saw another's report, except where stated.
* **Complete reports:** `applications_design_review_reports.md`. Brainstorm: `applications_brainstorm_input.md`, `applications_brainstorm_reports.md` and `applications_concepts_brief.md`.
## Process

| Stage | Version | Label | Persona | Context given |
|---|---|---|---|---|
| Brainstorm | brief | seven lenses | design critic, codebase details, inventive catalyst, skeptical architect, comprehension, implementation readiness, structural | `applications_brainstorm_input.md`; `docs/api.md` for two lenses |
| 5 | 1 | Reviewer A | zoom out (skeptical architect) | target, `docs/api.md`, `docs/theory.md`, check results |
| 5 | 1 | Reviewer B | inventive catalyst | the same |
| 6 | 1 | Reviewer C | comprehension | target only |
| 7 | 1 | Reviewer D | design critic, with the feature-specification and derivation standards | target, `docs/api.md`, `docs/theory.md`, check results |
| 7 | 1 | Reviewer E | structural | the same |
| 7 | 1 | Reviewer F | style | the same |
| 8 | 1.1 | Reviewer G | zoom out | full target, `docs/api.md`, and the reports of Reviewers A and B |
| 9 | 1.1 | Reviewer H | implementation readiness | Technical Plan to end; library source files; `docs/api.md` |
| 9 | 1.1 | Reviewer I | codebase details | the same |
| 9 | 1.1 | Reviewer J | style | Technical Plan to end |
| re-audit | 2 | Reviewer K | independent re-audit: resolutions, proofs of R5 and R6, API, acceptance and costs | version 2, this record, the reviewers' reports (first 40 lines), library source and `docs/api.md` |

## Deviations from the review process

1. **No approval gates.** The section-approval gates and the brainstorm's clarifying questions were skipped. The user asked for decisions to be batched at the start of the task, and the run was uninterrupted. Every choice with more than one defensible answer is recorded in §"Fixed Choices" or §"Alternatives Considered" of the design.
2. **Stages 5–7 in parallel.** They ran in parallel on version 1, and no reviewer read another's report.
3. **Retries.** A first attempt that came back truncated was run once more with the same input and a larger output allowance. This happened for four brainstorm lenses, for Reviewers A, C, D and F, and for Reviewer I. Each finding recorded here comes from a complete second report.
4. **Re-audit of version 2 deferred, then run.** The design session ran out of review budget before it could run the bounded re-audit. In its place, a mechanical check confirmed that version 2 contains the text required by each of the 28 Blocker and Major resolutions of round 2 that change the text; the other two Major items, CJ-5 and CJ-32, are contests. The re-audit was then run as round 3, before any code was written (§"Round 3").
5. **No downloads.** The sandboxed scientific kernels could not be started in this session, so no data set was downloaded. Every number in the design comes from the standard-library check script, a repository file, or provider documentation (design header).

## Comprehension paraphrase (Reviewer C, on version 1)

Reviewer C's summary of what the design proposes, quoted as written:

> The design adds a subpackage `krecord_kl.apps` to an existing Python library. It also adds four reproducible case studies: reliability, climate and hydrology, insurance, and a domain-neutral design study. The central claim is that, for fixed (n, m, k), the measure H(t) is a fixed monotone function of F̄(t). The toolkit therefore estimates one "coordinate" (s, u or μ, an expected count) with a proper interval, and maps it through the library's measure functions.
>
> Every report must state what the measure adds, what it cannot do, and a fixed sentence. The code has layers: numerical core, data layer, report layer, command line, and cases. Data come from CRAN packages, NOAA and USGS and are fetched, hashed and cached rather than committed. Done is defined by a 100-point rubric in which "about 90 %" means all must-have items.

The paraphrase matches the intended design. Two points in it led to changes:
- "about 90 %" means all must-have items (CI-25, CJ-52);
- `D_past` was "never defined" (CI-20).

## Round 1: consolidated findings on version 1 (stages 5–7)

Dispositions: PROPOSE FIX (changed as described), CONTEST (kept, with the reason), DECLINE (not changed, with the reason), ESCALATE (decision passed to the lead). No round-1 item was escalated.

| ID | Severity | Sources | Finding | Disposition | Resolution |
|---|---|---|---|---|---|
| CI-1 | Blocker | D-F1, A-Z5, B-F4, C-F4, F-E7 | The replicate bound "N / P(U_n > s)" of R8 is not a necessary condition: the exceedance indicator carries information, and the conditioning probability differs under each index | PROPOSE FIX | R8 rewritten for three observation schemes with both directions and s known stated: (a) residual values only, with R/p_n and R/p_m as planning figures; (b) indicator and values, K = b(p_n‖p_m) + p_n D_{n,m}; (c) all values, K = H_tot (checks: group replicate_bound) |
| CI-2 | Blocker | A-Z1, A-Z2, B-F7, C-F7, D-F7, F-E3, F-E4, C-N10, F-E14 | The gate had no decision rule or multiplicity control; the promised serial-dependence test did not exist; the record trend test was one-sided; ties were handled by jitter | PROPOSE FIX | Pre-registered gate: G1 two-sided Mann–Kendall and G2 lag-1 rank autocorrelation, randomisation p-values (B = 9999), Holm at 0.05, verdict "not rejected"/"rejected"; record statistics two-sided and descriptive; permutation nulls with ties, jitter as sensitivity only; Venice residual gate |
| CI-3 | Major | B-F1, B-F2, D-F11, C-N2, F-E6, A-Z20 | The grid image interval was claimed valid without monotonicity, which is false; bootstrapping the measure was costly | PROPOSE FIX | Proposition B′ proved in full (R5); intervals mapped by end points; the grid kept only as a regression test; bootstraps resample coordinates only |
| CI-4 | Major | A-Z4, D-F3, F-E21 | The binding fixed sentence was wrong for lower records and claims; prob was NaN for claims | PROPOSE FIX | One fixed sentence per kind; coord_from_exceedances(n_total) gives F̄(t) with a Clopper–Pearson interval |
| CI-5 | Major | A-Z3, A-Z7, C-F6, D-F4, F-E5 | Return-level rows printed a tautological "s at t_T"; thresholds were chosen from the data; the CS2 headline interval was never calibrated | PROPOSE FIX | Templates F and D; CS2 levels fixed as absolute values before fetch; return levels reported under Template D with the bootstrap distribution of the true exceedance probability; a CS4 coverage check of the GEV return level |
| CI-6 | Major | A-Z8, C-F9, D-F5, F-E1 | Run-time budgets were not supported by an operation count | PROPOSE FIX | Cost table with operation counts, the documented D_past cost and labelled unit-cost assumptions; cached permutation nulls; reduced B and repetitions; measurement task P1.0; reduction order |
| CI-7 | Major | A-Z6, D-F2, C-N3 | The pass-t guard checked the data instead of the stopping rule, and all_passed = True was an unsafe default | PROPOSE FIX | Declared RecordSequence.stopping; all_passed removed; R3 states the counterexample (mean 1/3 against s = ln 2 = 0.6931; simulated 0.3307; checks: group guard) |
| CI-8 | Major | B-F3, C-F14 | The parametric bootstrap drew from the wrong object for structured fits | PROPOSE FIX | Every bootstrap uses model.sample and model.refit; claims redraw Poisson counts |
| CI-9 | Major | B-F5, D-F8 | The values-only record likelihood is misspecified for fixed-length series | PROPOSE FIX | k = 1 likelihood with times and the final censored run for observed series; values-only fits refused for fixed length; at least 5 records |
| CI-10 | Major | D-F9, C-F8, C-N13, F-E8 | Design D4 was a strawman; the metric failed at zero counts; D1 and D2 were equivalent nonparametrically | PROPOSE FIX | Stopping-count design added; relative RMSE with interval coverage and width; sizes by R (revised again in round 2, CJ-6) |
| CI-11 | Major | A-Z9, A-Z11, A-Z14, A-Z15, B-F6, F-E19 | Specified API without consumers; a synthetic stand-in for real data; components outside the measure | PROPOSE FIX | kvl_from_coord, lower_past_kl, rlargest_by_year, the Nelson–Aalen estimator, carbon_fibres, the synthetic fallback and a duplicate power study removed; np_test_size and GHCN/USGS made optional (the command line was trimmed in round 2, CJ-4; Z5 and Z9 carried into CJ-5 and CJ-6) |
| CI-12 | Major | C-F5, D-F6 | Radius conclusions over-generalised | PROPOSE FIX | Statements restricted to small indices and large gaps; H_tot ≤ ε gives radius 0; adjacent large indices shown (H_tot(51, 50) = 0.009967) |
| CI-13 | Nit | A-Z20, F-E22 | Proposition E wording and novelty overstated | PROPOSE FIX | Each law conditioned on its own event; undefined when N < j; small-rate conditional check added; "derived here" with no claim of novelty |
| CI-14 | Nit | C-N1, F-E2, A-Z19, C-N4, F-E17 | R7 misstated a classical fact; simulation checks lacked tolerances | PROPOSE FIX | R7: order statistics of r i.i.d. Exp(a) given N ≥ r + 1; z-scores printed; a second seed (z = 0.54) |
| CI-15 | Nit | B-F9, C-F3 | Where and how the check numbers were computed was not stated | PROPOSE FIX | Header states the three sources of numbers and how the check script ran |
| CI-16 | Major | D-F10, F-E10 | CS3 had no path for a failed Poisson gate | PROPOSE FIX | Exact conditional dispersion tests per level; failure paths; heavy-tail rules (ξ ≥ 0.5, ξ ≥ 1) |
| CI-17 | Major | D-F12 | Security gaps: key in URL, unverified first fetch, unbounded tar reading | PROPOSE FIX | Key in a header with URL redaction; CRAN MD5 from PACKAGES; allowlisted in-memory tar reading with a size cap (extended in round 2, CJ-28) |
| CI-18 | Major | A-Z16, F-E11 | Figure CSVs would republish raw data | PROPOSE FIX | Figure CSVs hold computed values only, with a guard (redesigned in round 2, CJ-3) |
| CI-19 | Blocker | E-S1, E-S2, E-S3, E-S4, E-S5, E-S6, E-S7, E-S8, E-S9, E-S10, E-S11, E-S12, E-S13, E-S14, E-S15, D-F13, F-E16, A-Z21, C-N12 | Structure: rejections attributed without discussion, missing trade-offs and architecture alternatives, misnested sections, duplicate scope sections, a broken table header, wrong cross-references, lint against M6, asymmetric area templates, uncited claims, invalid stubs, headings, CUJ 2 placeholder | PROPOSE FIX | Decisions with concrete trade-offs; architecture alternatives added; sections renested and merged; R10 header repaired; R8 cross-reference; lint accepts matched_tails; symmetric H4 template for all areas; links for USGS and arXiv; ': ...' stubs; title-case headings; CUJ 2 rewritten |
| CI-20 | Major | C-F1, C-F2, D-F15 | Core objects undefined; justification rested on unseen documents; symbol collisions | PROPOSE FIX | Definitions and notation block, dropped-applications table and glossary; collisions resolved (ν claim rate, b(·‖·), q reversed hazard; L1–L5, A1–A5, T1–T5, O1–O4) |
| CI-21 | Nit | F-S1 to F-S11 (style table) | Style calibrations | PROPOSE FIX | Applied |
| CI-22 | Nit | C-F11, F-E18, C-F13, F-E9, C-N5, C-N6, C-N7, C-N8, C-N9, F-E15, F-E20, F-E23, F-E24, A-Z18, D-F14, D-F16, D-F17, B-F10 | Miscellaneous: discrete test sizes, matched_parents families, markers, κ for claims, integer indices, data facts from documentation, r-largest hazards, s_of_t at the end point, byte reproducibility, record-breaking probability without a horizon, references, threshold honesty, internal inconsistencies | PROPOSE FIX | Size criterion ≤ α + 3 SE; gev and gumbel families with settings; one marker mechanism; κ defined per kind; integer domains; documentation sources dated; ξ → 0 branch, finite penalty, c = −ξ, J_y; s_of_t = ∞ mapped to 0; reproducibility within one environment; P(record broken above t within L years); references added (source paper, Foster–Stuart, Garwood, Clopper–Pearson, Pinsker); thresholds' basis stated; the 1.377 × 10⁻¹⁴ value corrected |
| CI-23 | Nit | F-E13 | The Secura table structure is unverified | CONTEST (guard added) | The package documentation (ReIns 1.0.16) describes year and size; a conditional guard limits the Secura sections if the year column is absent |
| CI-24 | Major | C-F12 | No use case where the information reading is operationally needed | PROPOSE FIX | Q4.7: the log-score penalty of an unknown record index (checks: group index_offset) |
| CI-25 | Major | F-E12, C-N11, A-Z17 | Acceptance logic circular; proof review not a gate; partial M5 scoring undefined; no data spike | PROPOSE FIX | All must-have items must pass; M5 weights per data set; proof-review precondition of M2; P0 fetch spike in parallel with P1 (refined in round 2, CJ-52) |
| CI-26 | Major | A-Z12, C-F10 | Architecture statement and layering rules contradicted the plan | PROPOSE FIX | Layering rules restated; the quantile interval moved to coords (refined in round 2, CJ-43) |
| CI-27 | Major | A-Z10 | Repeated demonstration and a heavy reporting rule | DECLINE (mostly) | The reporting rule is the binding guard against reading H as new information and stays; repeated restatements were trimmed |
| CI-28 | Major | A-Z13, B-F8 | Hand-built infrastructure where standard tools exist | DECLINE (pooch) and PROPOSE FIX (scipy) | pooch recorded as an alternative not adopted (the allowlist, MD5 lookup and redaction would still be needed); scipy binomtest(...).proportion_ci(method="exact") and ecdf used; scipy ≥ 1.11 in the extra |

## Round 2: consolidated findings on version 1.1 (stages 8–9)

Reviewer G checked the round-1 resolutions. By its account, Z1–Z4, Z6–Z8, Z12, Z13 and Z15–Z20 of Reviewer A, and F1–F5, F7, F9 and most of F10 of Reviewer B, were resolved. It also verified by hand R8 row (2, 1, 1), the binary-KL constants, the R9 ratios, several R10 values, the R3 guard value 1/3, the R6 truncated mean, κ, and every step of the R5 proof. Reviewer I recomputed the cost-table arithmetic, the acceptance totals, the negative-binomial, Garwood and order-statistic intervals, the exponential closed form, the r-largest likelihood and the top-claims simulation, and found them correct. Items Reviewer G found only partly resolved are CJ-4, CJ-5, CJ-6 and CJ-15 below.

| ID | Severity | Sources | Finding | Disposition | Resolution in version 2 |
|---|---|---|---|---|---|
| CJ-1 | Major | G-N8, H-IR-01, I-F2 | Two-sided radius default contradicts the (6, 5) test; the mixed case calls invert_D above H_tot; H_tot(6, 1) missing | PROPOSE FIX | Radius defined per direction (0 if H_tot ≤ ε, invert_D otherwise); Radius returns both one-sided radii and the two-sided maximum; R10 table one-sided with H_tot(6, 1) = 3.743 and P(U_m > s_ε) added; two-sided radius 1.001 for {5, 6} at ε = 0.1 (checks: group radius, rerun) |
| CJ-2 | Major | G-N1, I-F15, H-IR-13, I-F28 | A coordinate cannot know its reporting template; the measure command cannot fill Template F | PROPOSE FIX | template removed from Coordinate and MeasureEstimate; Report.table(template=..., source=...) with no default; the measure command deleted; coord --measure prints Template F labelled "threshold supplied by the user" |
| CJ-3 | Blocker | J-F1, G-N2, H-IR-11, I-F3, J-F22 | RawGuard value matching rejects required outputs (range, thresholds, years) and misses transformed copies; PNGs of observations | PROPOSE FIX | Guard limited to declared DatasetSpec.variables, also after unit conversion, columns with ≥ 20 rows and ≥ 5 matches; exempt label, year, threshold and summary columns; described as a tripwire; PNGs may show observations, with the licence of each data set checked in P0 |
| CJ-4 | Major | G-N5, H-IR-25, I-F5 | Command line larger than the journeys; missing details; parse_parent raises SystemExit | PROPOSE FIX | Commands reduced to data, case, report lint, coord (--measure), design radius, threshold and return-period; the rest are Python calls in docs/apps.md; --csv, input format, defaults and data show fields specified; SystemExit from parse_parent mapped to exit 2 |
| CJ-5 | Major | G-N4 | The R8 replicate machinery is still must-have although the document calls the question marginal | CONTEST (partly fixed) | replicates_lower_bound is a closed form of a few lines and the only quantitative reading of A3(3) in the design area the user asked for; it stays in M2 with Table 4.2; its command was removed (CJ-4) and np_test_size stays optional (O3) |
| CJ-6 | Major | G-N3, J-F7 | CS1 design grid simulates a known answer; T5 run under the record-breaking protocol makes the T2 comparison an artefact | PROPOSE FIX | T5 redefined as the inverse-sampling proof test (1 fibre destroyed per sequence); the decision follows from R1 and R9 (T2 = T5; T3 contains T5's counts but destroys 1 + u per sequence); analytic table for all sizes, simulation check at two sizes per design; parametric fits at 500 experiments |
| CJ-7 | Major | G-N6, J-F35 | Past side and values-only record likelihood have no consumer | PROPOSE FIX (past side); CONTEST (values-only) | side parameter and past rows removed (Non-Goals); the values-only likelihood is kept because the brief requires a records-only parametric route for record values without times; consumer added: T4 parametric RMSE in Table 1.3 |
| CJ-8 | Nit | G-N7 | Two treaty index conventions; retention_kl cannot produce a Template F row | PROPOSE FIX | retention_from_coord(coord, r1, r2) wraps measure_from_coord with ranks r + 1; retention_kl documented as the numeric form for curves; the only two places treaty orders appear |
| CJ-9 | Nit | G-N9, J-F34 | Within-day orders wasted on G1; G2 null specified twice | PROPOSE FIX | Orders randomised for G2 only, largest p-value stated as conservative; one G2 null (permutation moments for N > 500), shared across orders |
| CJ-10 | Nit | G-N10 | Power-study slope grid saturates | PROPOSE FIX | Slopes 0 to 0.02 SD per year in 6 steps; the reviewer's estimate is labelled as such and Figure 2.2 measures the power |
| CJ-11 | Nit | G-N11 | Fort Collins precipitation analysed twice with unequal thresholds | PROPOSE FIX | GHCN PRCP at USC00053005 and the splice dropped; TMAX kept; O4 now three GHCN series and USGS |
| CJ-12 | Nit | G-N12 | A Secura level may lie above every claim | PROPOSE FIX | Third Secura level 7.5 million EUR (basis stated as unverified); rule: no exceedances prints "no exceedances" and no measure row; open question 6 |
| CJ-13 | Nit | G-N13 | Hand-built Weibull fit may duplicate scipy | PROPOSE FIX | scipy weibull_min.fit(floc=0) first; the brentq profile solver only if P1.0 finds scipy too slow |
| CJ-14 | Nit | G-N14 | Technical plan drops to code-level constants | CONTEST | Block and chunk sizes determine random-number consumption and therefore reproducibility; the implementation-readiness reviewer asked for more such settings (IR-20); kept, with the reason stated where it matters |
| CJ-15 | Nit | G-N15, H-IR-24, I-F23, J-F23, J-F25 | Bookkeeping: test-file count, SplicedGPD attributes, overview wording, premium count, premium API granularity | PROPOSE FIX | Test files counted from the table (14); SplicedGPD lists name, lower, upper, density_shape, mp_capable and hooks; overview says every measure is a transform of one estimated coordinate; premium count covers two portfolios; ecomor_premium(r_max) returns all orders and both treaties |
| CJ-16 | Major | H-IR-02 | SplicedGPD knot convention inconsistent; a flat segment below u | PROPOSE FIX | Knots v_1 < … < v_K below u with ln F̄ = 0 at v_1, S_i = 1 − (C_{i−1} + n_i/2)/N and p_above at u; strictly decreasing (shown); piecewise-constant hazard; K ≥ 2 required |
| CJ-17 | Major | H-IR-03 | Data shapes of sample and refit unspecified per method | PROPOSE FIX | Contract table per method (mle, spliced-gpd with and without periods, mle-rlargest, mle-records) with the settings refit keeps fixed |
| CJ-18 | Major | H-IR-04, I-F7, I-F8, I-F14, J-F13, J-F16, J-F17, J-F30, I-F33 | Missing procedures: standard errors, return-level and record-break intervals, true F̄ at t̂_T, year-block bootstrap, premium intervals, design and coverage simulations, convergence, the approximate label, Monte Carlo SE under heavy tails | PROPOSE FIX | FittedModel.cov and se (observed information); BootstrapFits; extremes.return_level_interval, record_break_interval, true_exceedance_at_estimate (defined); insurance.year_block_bootstrap; studies module with DESIGNS, ROUTES, coverage_study, power_study; converged rule; return levels always labelled approximate, GEV cell a rough check at B = 199; mc_se_mean None for ξ ≥ 0.5 and a note for 0.25 ≤ ξ < 0.5 |
| CJ-19 | Major | H-IR-05, J-F7, I-F38 | Bootstraps recomputed per call; cost table incomplete | PROPOSE FIX | One BootstrapFits per model shared by every t and k; one premium simulation for all r and both treaties; cost table recomputed with T2/T4/T5, sequence simulation, permutation record statistics, product-limit and nonparametric routes, year-block refits and the G2 null |
| CJ-20 | Nit | H-IR-19, H-IR-20, I-F39 | floc for genpareto and numerical settings unspecified | PROPOSE FIX | Per-family floc table; Weibull bracket; record-likelihood optimiser, start and tolerance; GEV second start; convergence rule |
| CJ-21 | Major | H-IR-06, I-F1, J-F3, J-F20 | Record-count p-values called exact on tied series; "exact with ties" claimed above N = 500 | PROPOSE FIX | record_count_test uses a permutation null for tied data (null "permutation") and the R2 law only for untied data ("exact-untied"); two-sided rule defined; risk row says exact for N ≤ 500 and asymptotic above |
| CJ-22 | Major | H-IR-07, J-F19 | Null cache ignores tied times and makes results depend on processing order | PROPOSE FIX | Cache only when x and time are untied; key (statistic, N, k, B); each cached null seeded from its key, independent of the caller's generator |
| CJ-23 | Major | H-IR-08, I-F6, J-F6 | matched_parents under-determined for GEV and Gumbel; poisson argument ambiguous | PROPOSE FIX | Per-family table of fixed settings and the solved parameter; for the poisson kind p is μ and nu is required; CS2 and CS3 settings fixed in §Fixed Choices |
| CJ-24 | Major | H-IR-09, I-F16, I-F17, J-F4, J-F5 | Threshold inversion offered for the lower kind without a D̄ inverse; κ_t not translation invariant | PROPOSE FIX | threshold_for_information restricted to the upper residual measure (Non-Goals); threshold_sensitivity returns dt/d ln h = κ/hazard(t) in data units, and the relative form only for t > 0 on ratio-scale variables |
| CJ-25 | Major | H-IR-10, I-F19, I-F20, J-F10 | lint depends on information not on disk; data-free tables; the ban on "passed" is too broad | PROPOSE FIX | On-disk contract: key: value header block, tables/index.csv with template and source, figures/index.csv, verdict line format; data-free template; the word check limited to verdict lines in the Gates section |
| CJ-26 | Major | I-F18, J-F10 | Only the conditioning probability of index n is reported | PROPOSE FIX | MeasureEstimate.cond_prob_n and cond_prob_m; reporting rule item 5, lint columns and R10 table updated |
| CJ-27 | Major | H-IR-12, I-F36 | Exit status for missing data undefined | PROPOSE FIX | Exit 3 only for a missing required data set of the requested case or a failed requested download; optional missing data recorded with exit 0 |
| CJ-28 | Major | I-F4, J-F11 | API key can follow a redirect; next links and download sizes unchecked; manifest wording | PROPOSE FIX | Redirects only to HTTPS on the data set's host; add_unredirected_header for the key; next links validated; byte caps on every download; GHCN streamed line by line |
| CJ-29 | Major | I-F12, J-F14, J-F13 | CS3 Holm family undefined; behaviour on rejection; interval choice depends on a low-power test | PROPOSE FIX | gate(extra=...) puts the dispersion tests in one Holm family per portfolio; rejected family moves premiums to a sensitivity section; Garwood and year-block intervals always both printed; premiums get both bootstraps |
| CJ-30 | Major | I-F9, H-IR-21 | StepSurvival scale after reflection unspecified | PROPOSE FIX | StepSurvival always on the original scale with sf(x) = P(X > x); coord_from_product_limit maps by kind |
| CJ-31 | Major | I-F11 | sys.modules import check depends on test order | PROPOSE FIX | Check run in a fresh subprocess |
| CJ-32 | Major | I-F13 | _direct and the appendix file may not exist | CONTEST (with evidence; pinning added) | Both exist in the repository archive: src/krecord_kl/_direct.py defines H_direct and Hpast_direct, and tests/data/appendix_a_values.csv has 28 rows (read in this session); the contract test now pins the two _direct functions |
| CJ-33 | Nit | I-F21 | Lower-kind tie convention differs from reflected upper | PROPOSE FIX | Convention stated (upper x > t, lower x ≤ t) and tested with ties at t |
| CJ-34 | Nit | I-F22 | Percentile method must commute with the monotone map | PROPOSE FIX | Rule 5: order-statistic percentiles (method inverted_cdf) |
| CJ-35 | Nit | I-F24 | TestResult is collected by pytest | PROPOSE FIX | Renamed StatResult |
| CJ-36 | Nit | I-F25 | Frozen dataclasses with array fields | PROPOSE FIX | eq=False on dataclasses with array fields |
| CJ-37 | Nit | H-IR-14, I-F26 | condition_number is not a top-level library name | PROPOSE FIX | Module paths in the layer diagram and the contract test (krecord_kl.characterization.condition_number), confirmed in __init__.py |
| CJ-38 | Nit | H-IR-15 | invert_D and condition_number do not warn | PROPOSE FIX | threshold_for_information issues ConditioningWarning itself (confirmed: only recover_survival warns in characterization.py) |
| CJ-39 | Nit | H-IR-16 | Support-end rule wrong for the poisson kind | PROPOSE FIX | Per-kind rule in coord_from_fit (s = ∞, u = ∞, μ = 0) with the mapped values |
| CJ-40 | Major | H-IR-17, J-F2 | count_before_passing reads as a data filter | PROPOSE FIX | Declared rule checked; the last-value check is an assertion that raises; no sequence is dropped by outcome |
| CJ-41 | Nit | H-IR-18 | simulate_sequences argument rule and last survivor | PROPOSE FIX | Exactly-one rule stated; last survivor count 0 at a passing record |
| CJ-42 | Nit | H-IR-22, I-F27 | CaseContext.rng cannot spawn per section | PROPOSE FIX | CaseContext.rng(section) from SeedSequence(seed, spawn_key=(stable_hash(section),)); no Generator.spawn needed |
| CJ-43 | Nit | H-IR-23, J-F27 | Rules 3 and 6 contradicted by the plan | PROPOSE FIX | Rules amended: insurance and extremes hold data helpers; series simulation allowed for power, spacing and coverage studies |
| CJ-44 | Major | H-IR-26, I-F29, I-F30, J-F12 | First-fetch path, refresh, processed-hash drift and CRAN Archive pinning | PROPOSE FIX | fetch behaviour specified (temporary file, compare, move); fixed-format writer; authority file per access kind; CRAN version and SHA-256 pinned at first fetch, Archive path for later fetches; risk rows added |
| CJ-45 | Major | I-F10, J-F8 | Quick-mode case tests break the 3-minute fast-suite budget | PROPOSE FIX | test_cases_quick.py marked slow; NFR and CUJ 5 updated |
| CJ-46 | Minor | I-F31, J-F32 | rdata>=1.0 may not exist | CONTEST (with evidence) | PyPI release history: rdata 1.0.0 released 15 August 2025 and 1.1.0 on 11 June 2026 (web search, 2026-12-01); recorded in the design |
| CJ-47 | Minor | I-F32, J-F31 | arXiv:1905.05527 convention unverified | CONTEST (partly fixed) | The convention was checked by web search in this design session; the design now states it as its own convention and cites the paper as agreeing |
| CJ-48 | Nit | I-F34 | np_test_size memory | PROPOSE FIX | Chunked draws (chunk parameter) |
| CJ-49 | Nit | I-F35 | Default cache path relative to the working directory | PROPOSE FIX | DEFAULT_CACHE resolved from the repository root |
| CJ-50 | Nit | I-F37 | Water-year label unspecified | PROPOSE FIX | Labelled by the calendar year in which the water year ends |
| CJ-51 | Nit | I-F40 | scipy 1.11 features without a guard | PROPOSE FIX | Version check when called, with the install command |
| CJ-52 | Major | J-F9 | "90 %" definition and M5 per-share scoring inconsistent; outputs not assigned to shares; M1 phase | PROPOSE FIX | Score defined; 90 % requires every must-have item and every M5 share; each output assigned to a share; M1 gated in P1; M2 mapped to test files |
| CJ-53 | Major | J-F15 | R7 oracle ignores the fewer-claims convention | PROPOSE FIX | Test states the oracle conditional on N ≥ r + 1 |
| CJ-54 | Major | J-F18 | "Exact" overclaims for the times likelihood; product-limit coverage untested | PROPOSE FIX | Wording "the correct likelihood"; product-limit route added to CS4 coverage; Greenwood labelled approximate |
| CJ-55 | Major | J-F21 | Cross-environment tolerance cannot be checked from %.6g CSVs | PROPOSE FIX | CSVs written with repr floats (17 significant digits); markdown shows rounded copies |
| CJ-56 | Nit | J-F24 | Private names in the public API listing; grid wording | PROPOSE FIX | _poisson_coordinate and _grid_image moved to behaviour notes; wording "contain the grid extremes and agree to grid tolerance", including ∞ |
| CJ-57 | Nit | J-F25 | Contract test should pin Parent hooks | PROPOSE FIX | Hooks and attributes pinned |
| CJ-58 | Nit | J-F26 | synthetic comment contradicts case run --synthetic | PROPOSE FIX | Comment and data-source rule updated |
| CJ-59 | Nit | J-F28 | Values at coordinates 0 and ∞ computed by toolkit code | PROPOSE FIX | Rule 4: the library is called at 0 and ∞ (it accepts both) |
| CJ-60 | Nit | J-F29 | Rollback list incomplete | PROPOSE FIX | Rollback lists every created and modified path |
| CJ-61 | Nit | J-F32 | Python 3.10 type syntax | CONTEST (with evidence) | pyproject.toml sets requires-python = ">=3.10" (read); X \| None annotations are valid at run time from Python 3.10 |
| CJ-62 | Nit | J-F33 | Vague test tolerances | PROPOSE FIX | Numeric meanings stated (3 SE; 10⁻¹² relative) |
| CJ-63 | Nit | J style table | Six style and caveat lines (drop, calibrate, rewrite) | PROPOSE FIX | All six applied: legacy-service sentence dropped; "honesty" and "Simplicity was traded" rewritten; "full control" and "GPL for some" calibrated; the 90 % label defined |

**Mechanical check of version 2.** For each Blocker and Major item of round 2, version 2 was searched for the text its resolution requires (for example `s_two_sided` and 3.743 for CJ-1, the `sample`/`refit` contract table for CJ-17, `add_unredirected_header` for CJ-28). Round 2 has 30 Blocker and Major items. Two are contests (CJ-5, CJ-32), and the text required by the other 28 was found in every case; for CJ-2 it is found in its final wording, `Report.table(..., template=...)`. All § references resolve to headings, and no removed API name remains. This check shows that each change is present. It does not show that each change is right, which is the purpose of open item 1.

## Round 3: re-audit of version 2

Reviewer K, independent of the author and of Reviewers A–J, checked four things against version 2: every Blocker and Major resolution of rounds 1 and 2 (52 items), the proofs of Propositions B′ (R5) and E (R6) step by step, the core API against the library source and `docs/api.md`, and the acceptance points and every cost-table row and sum.

**Verdict:** changes requested, score 7.5 of 10, no Blockers. The reviewer found 7 should-fix findings and 12 nits.

- **Resolutions.** All 52 resolutions are present. Six are partial: CJ-25 (RA-1), CI-6 and CJ-19 (RA-4), CJ-52 (RA-2, RA-3), CJ-18 (RA-6), CJ-54 (RA-10) and CJ-23 (RA-12).
- **Proofs.** Both proofs are correct. B′ needed four small repairs (RA-15) and E two sentences (RA-16).
- **API.** No name clashes. Every library name the design calls exists with the signature used.
- **Points and costs.** The points add up (90 + 10, M5 shares 30), and every cost row and sum was arithmetically correct. The gaps were uncosted work (RA-4).

**Limits of the re-audit.**

- The reviewer ran no code; about 20 numerical checks and the cost arithmetic were done by hand.
- It read the library from the delivered folder copy, not the archive. Afterwards, the author confirmed by SHA-256 that every file the reviewer cited (`parents.py`, `characterization.py`, `__init__.py`, `cli.py`, `_direct.py`, `docs/api.md`, `tests/data/appendix_a_values.csv`) is identical to the repository.
- Of the reviewers' reports file, only the first 40 lines were read; the findings were taken from this record.
- `pyproject.toml` and `tests/conftest.py` were not accessible to it.

Every finding is applied in version 3:

| ID | Severity | Location (version 2) | Finding | Disposition |
|---|---|---|---|---|
| RA-1 | should | §Report layer, on-disk contract and lint checks, lines 1584 and 1591; Reporting rule Template D, lines 180-183; Table 2.5, line 1753 (resolution of CJ-25 partial) | tables/index.csv cannot describe a table that is not a measure table, and lint as specified rejects outputs that the design itself requires, so M6 cannot pass. | Applied. `tables/index.csv` gains a measure column and the template value "none"; conditioning probabilities are required only for measure tables under template F or data-free; Template D is stated to carry none; `test_report.py` tests both cases. |
| RA-2 | should | §Area 2 Decision supported, line 572; §Fixed Choices CS2 matched parents, line 735; Figure 2.5, line 1760; lint matched-panel check, line 1590; M5 Fort Collins share, line 1903 (CJ-52 partial) | If the Fort Collins gate rejects, which is a legitimate outcome, the specified Fort Collins outputs cannot be produced. Lint and the M5 share then fail on a scientific result, not on a defect. | Applied. CS2 matched parents are anchored at the fixed level 3.0 in (2.0 in if no annual maximum exceeds it) with the empirical F̄; M5 states that "gate rejected" rows and panels satisfy a share; Tables 2.4, 2.5 and Figure 2.3 say what a rejected series gets. |
| RA-3 | should | Table 2.7 records_only_fit, line 1755; Area 2 Decision supported, line 572; M5 Venice share, line 1903 | Table 2.7 reports stationary Gumbel fits and t_100 for every series, Venice included, and the Venice share requires those rows. This contradicts the rule that a series whose gate rejects gets no stationary return levels. Venice is expected to reject (Q2.4). | Applied, second option. Table 2.7 prints t_100 only for series whose gate is not rejected; a rejected series gets the parameters only, labelled. The Venice share keeps Table 2.7. |
| RA-4 | should | §Cost Table, lines 1813-1854, against lines 1741, 1033, 1248-1249, 1474-1476, 615 and 680 (CI-6 and CJ-19 partial) | Several computations that the design specifies are not in the cost table. One of them exceeds the 1800 s budget unless a cache rule that the design does not state is used. | Applied. Eight rows added (T3 product limit, Wald intervals, cached nulls and reruns for jittering, four separate `record_count_test` calls, Secura G1, dispersion tests, threshold-sensitivity and matched-tails premiums, the Q4.5 simulation, whose cells are now fixed). `tie_sensitivity` shares a `NullCache`. The second GEV start runs only after a failed fit. New sums: 209/22, 555/55, 76/9 and 854/90 s, all within budget. |
| RA-5 | should | Area 1 Computation, lines 466-468; Table 1.3, line 1729; Figure 1.2, line 1732 | The design comparison needs, for every design T1-T5, analytic rows and the coverage and width of the design's interval. No analytic variance is given for T1 or T3, and no interval method is given for T1 or for the parametric T3 fit. | Applied. Wald intervals from `FittedModel.cov` (delta method, logit scale) for T1 and parametric T3; the T1 analytic row from the Weibull Fisher information, with coefficients computed and checked by a 4000-replicate simulation (ratios 0.989 and 1.005); T3 "simulation only". |
| RA-6 | should | insurance.ecomor_premium behaviour, line 1414; Matched tails, line 626; Table 3.5, line 1779; Premium.xi, line 1388 (CJ-18 partial) | The heavy-tail rules read ξ from SplicedGPD.xi. The matched-tails premiums of Table 3.5 and Figure 3.4 are computed for FromScipy parents (a GPD and a lognormal) built by matched_parents, which have no xi, so the rules have no ξ there. | Applied. `ecomor_premium` takes `xi`, defaulting to the parent's attribute; CS3 passes ξ̂ for the matched GPD and 0 for the lognormal; tested. |
| RA-7 | should | transforms.MeasureEstimate.kappa, line 1178; inversion_condition, lines 1187 and 1201-1204; support-end rules, lines 1132 and 1151-1154; tests, lines 1210 and 1873 | kappa is a required float computed at the point value. The coordinate can be 0 or ∞ (p̂ = 1 or 0, and the support-end rules), where the derivative that kappa uses is undefined or not documented. | Applied. κ is NaN at a coordinate of 0 or ∞, without derivative calls; tested per kind at both ends. |
| RA-8 | nit | §Fixed Choices, Root seeds, line 743; Rule 6, line 887; CaseContext.rng, lines 1611-1612 (CJ-42) | Fixed Choices says that children come 'by numpy.random.SeedSequence.spawn', which depends on the order of sections. This contradicts the CJ-42 resolution. | Applied. |
| RA-9 | nit | §Definitions and Notation, Parent interface, line 58 | u_of_t is described as returning ∞ at or beyond the upper end of the support. It returns 0 there, and ∞ at or below the lower end. | Applied. |
| RA-10 | nit | Alternative D, line 1994 (CJ-54 partial) | One use of 'exact' for the times likelihood remains after CJ-54 replaced it with 'the correct likelihood'. | Applied. |
| RA-11 | nit | §Non-Functional Requirements, Rollout and rollback, lines 1933-1936; Target file 11, lines 2177-2178 (CJ-60 partial) | The rollback list leaves out the created files under docs/designs/. | Applied. The design record is listed and kept on rollback. |
| RA-12 | nit | §Fixed Choices, CS2 matched parents, line 735; matched_parents table, lines 1283-1293 (CJ-23) | For the GEV, the per-family table requires the settings {xi, sigma}, but the CS2 fixed choice names only σ̂. | Applied. The matched GEV uses ξ̂ and σ̂. |
| RA-13 | nit | fitting.fit_from_records, Optimisation, line 1068 | Starting values are given through the exponential closed form, which exists only for upper records. T4 needs a values-only Weibull fit to lower records. | Applied. Lower-record Weibull start: shape 1, rate by `brentq` on the exponential score. |
| RA-14 | nit | coords.coord_from_stopping_counts, lines 1113 and 1140-1142; studies.simulate_destructive_designs T5, line 1474 | The T5 estimator takes RecordSequence objects with times, but the design simulation draws T5 as raw geometric counts. No public function takes the counts. | Applied. `coord_from_counts` added; `coord_from_stopping_counts` wraps it; the T5 simulation uses it. |
| RA-15 | nit | R5 Proposition B' proof, steps 1-5, lines 329-342 | The proof is correct. It is complete after four small repairs. | Applied. All four repairs written into R5: strictness of q from (ln f)′ decreasing and f(−∞) = 0; boundedness of B and integrability of g′(A)B; the factor 1/Γ(n); a direct limit at u → 0 by dominated convergence (and at u → ∞). |
| RA-16 | nit | R6 Proposition E proof, steps 1-4, lines 348-354 | The proof is correct. Two short sentences are missing. | Applied. The statement requires F̄(t) > 0; step 3 states injectivity on a set of full measure, as in Lemma 2.1. |
| RA-17 | nit | Area 3 Caveats, Secura, line 659; M5 Secura share, line 1903 | If the fetched Secura object has no year column, the guard limits Secura to marginal fits. The share's Tables 3.2-3.4 then cannot be produced, and M5 does not say how that share scores. | Applied, second option. The Secura share scores 0, with the reason recorded, if no year column is present; the marginal fits are still reported. |
| RA-18 | nit | M2 check command, line 1900; test_cases_quick.py, line 1883 | pytest -q -m slow tests/apps also selects the real-cache variant of test_cases_quick.py, which is marked both slow and data. Offline, that variant fails unless it skips. | Applied, both options. M2 uses `-m "slow and not data"`; the data variant skips when the cache is absent. |
| RA-19 | nit | Data Sources, CRAN rule, line 778; read_rda_object, line 1542 | The design says 'nothing is extracted to disk', but read_rda_object writes the member to a temporary file. | Applied. The temporary `.rda` file is stated, with its deletion. |

## Traceability matrix

Every finding of every report maps to a consolidated item.

| Reviewer | Findings | Mapping to consolidated items |
|---|---|---|
| Reviewer A | 21 | Z5 → CI-1; Z1, Z2 → CI-2; Z20 → CI-3; Z4 → CI-4; Z3, Z7 → CI-5; Z8 → CI-6; Z6 → CI-7; Z9, Z11, Z14, Z15 → CI-11; Z20 → CI-13; Z19 → CI-14; Z16 → CI-18; Z21 → CI-19; Z18 → CI-22; Z17 → CI-25; Z12 → CI-26; Z10 → CI-27; Z13 → CI-28 |
| Reviewer B | 10 | F4 → CI-1; F7 → CI-2; F1, F2 → CI-3; F3 → CI-8; F5 → CI-9; F6 → CI-11; F9 → CI-15; F10 → CI-22; F8 → CI-28 |
| Reviewer C | 27 | F4 → CI-1; F7, N10 → CI-2; N2 → CI-3; F6 → CI-5; F9 → CI-6; N3 → CI-7; F14 → CI-8; F8, N13 → CI-10; F5 → CI-12; N1, N4 → CI-14; F3 → CI-15; N12 → CI-19; F1, F2 → CI-20; F11, F13, N5, N6, N7, N8, N9 → CI-22; F12 → CI-24; N11 → CI-25; F10 → CI-26 |
| Reviewer D | 17 | F1 → CI-1; F7 → CI-2; F11 → CI-3; F3 → CI-4; F4 → CI-5; F5 → CI-6; F2 → CI-7; F8 → CI-9; F9 → CI-10; F6 → CI-12; F10 → CI-16; F12 → CI-17; F13 → CI-19; F15 → CI-20; F14, F16, F17 → CI-22 |
| Reviewer E | 15 | S1, S2, S3, S4, S5, S6, S7, S8, S9, S10, S11, S12, S13, S14, S15 → CI-19 |
| Reviewer F | 25 | E7 → CI-1; E3, E4, E14 → CI-2; E6 → CI-3; E21 → CI-4; E5 → CI-5; E1 → CI-6; E8 → CI-10; E19 → CI-11; E22 → CI-13; E2, E17 → CI-14; E10 → CI-16; E11 → CI-18; E16 → CI-19; S1–S11 (style table) → CI-21; E9, E15, E18, E20, E23, E24 → CI-22; E13 → CI-23; E12 → CI-25 |
| Reviewer G | 15 | N8 → CJ-1; N1 → CJ-2; N2 → CJ-3; N5 → CJ-4; N4 → CJ-5; N3 → CJ-6; N6 → CJ-7; N7 → CJ-8; N9 → CJ-9; N10 → CJ-10; N11 → CJ-11; N12 → CJ-12; N13 → CJ-13; N14 → CJ-14; N15 → CJ-15 |
| Reviewer H | 26 | IR-01 → CJ-1; IR-13 → CJ-2; IR-11 → CJ-3; IR-25 → CJ-4; IR-24 → CJ-15; IR-02 → CJ-16; IR-03 → CJ-17; IR-04 → CJ-18; IR-05 → CJ-19; IR-19, IR-20 → CJ-20; IR-06 → CJ-21; IR-07 → CJ-22; IR-08 → CJ-23; IR-09 → CJ-24; IR-10 → CJ-25; IR-12 → CJ-27; IR-21 → CJ-30; IR-14 → CJ-37; IR-15 → CJ-38; IR-16 → CJ-39; IR-17 → CJ-40; IR-18 → CJ-41; IR-22 → CJ-42; IR-23 → CJ-43; IR-26 → CJ-44 |
| Reviewer I | 40 | F2 → CJ-1; F15, F28 → CJ-2; F3 → CJ-3; F5 → CJ-4; F23 → CJ-15; F7, F8, F14, F33 → CJ-18; F38 → CJ-19; F39 → CJ-20; F1 → CJ-21; F6 → CJ-23; F16, F17 → CJ-24; F19, F20 → CJ-25; F18 → CJ-26; F36 → CJ-27; F4 → CJ-28; F12 → CJ-29; F9 → CJ-30; F11 → CJ-31; F13 → CJ-32; F21 → CJ-33; F22 → CJ-34; F24 → CJ-35; F25 → CJ-36; F26 → CJ-37; F27 → CJ-42; F29, F30 → CJ-44; F10 → CJ-45; F31 → CJ-46; F32 → CJ-47; F34 → CJ-48; F35 → CJ-49; F37 → CJ-50; F40 → CJ-51 |
| Reviewer J | 36 | F1, F22 → CJ-3; F7 → CJ-6; F35 → CJ-7; F34 → CJ-9; F23, F25 → CJ-15; F13, F16, F17, F30 → CJ-18; F7 → CJ-19; F3, F20 → CJ-21; F19 → CJ-22; F6 → CJ-23; F4, F5 → CJ-24; F10 → CJ-25; F10 → CJ-26; F11 → CJ-28; F13, F14 → CJ-29; F2 → CJ-40; F27 → CJ-43; F12 → CJ-44; F8 → CJ-45; F32 → CJ-46; F31 → CJ-47; F9 → CJ-52; F15 → CJ-53; F18 → CJ-54; F21 → CJ-55; F24 → CJ-56; F25 → CJ-57; F26 → CJ-58; F28 → CJ-59; F29 → CJ-60; F32 → CJ-61; F33 → CJ-62; style table → CJ-63 |

## Reconciliation with the concepts brief

The brainstorm's concepts brief (`applications_concepts_brief.md`) set out four positions:
- frame every use case around Proposition A;
- use the coordinate (an expected count) as the estimand;
- use declared stopping rules for records-only intervals;
- use Proposition E for the ECOMOR retention.

Version 2 keeps all four. The round-2 changes refine the brief and do not contradict it. One conclusion changed. The proof-test baseline of the brief is now the inverse-sampling proof test T5, and the CS1 decision follows from R1 and R9: at a single load, T5 is as precise as T2, while a record-breaking test destroys u more fibres per sequence. The simulation now checks that conclusion instead of producing it.

## Open items

1. **Re-audit of version 2.** Done (round 3); every finding is applied in version 3.
2. **Proof review.** Reviewer K checked the proofs of Propositions B′ (R5) and E (R6) and found them correct after small repairs, which version 3 applies (RA-15, RA-16). M2 still requires the repaired proofs, once written into `docs/theory.md` §11, to be confirmed by a reviewer independent of their author, and the review to be recorded.
3. **Obtainability (P0).** Every data set must be downloaded and its manifest row recorded, including CRAN versions, `License` fields, member formats, the Secura columns and the largest Secura claim.
4. **Citations to check in P0.**
   - Whether McNeil (1997) used the threshold of 10 million DKK. Its bibliographic details were confirmed by web search on 2026-12-01.
   - Whether the record-breaking product-limit estimator is the estimator of Samaniego and Whitaker (1988).
   - The references that the design's §"Additional Resources" marks as not retrieved in this session.
5. **USGS access.** Whether an API key is needed.

**Status: resolved.** Every finding of the three rounds has a disposition, and the design is at version 3. The open items above are tasks for the implementation phase, not unresolved review findings.
