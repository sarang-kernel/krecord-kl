# Review reports: applications toolkit design

The complete reports of the ten reviewers, as returned. Line numbers refer to the version each reviewer read (version 1 for Reviewers A–F, version 1.1 for Reviewers G–J); those versions are not kept in the repository. The resolution of every finding is in `applications_design_review.md`.

## Reviewer A (stage 5, zoom out, on version 1)

### REVIEW: `docs/designs/applications_design.md` (Zoom-Out audit)

**Mode:** REVIEW. I have no tools, so the design was read against the pasted library docs and the checks CSV only. Every claim about code behaviour is marked *reviewer inference*, and I could not run any code search for reuse.

**What I verified by hand against the CSV and the theory text.** I found no numerical errors in the items below.
- The R2 expected-count table, R9 variance ratios, R10 radius table, R6 retention table and the R8 numbers all match the CSV.
- The R8 bound is correctly derived: data processing in both directions, with d(a‖b) symmetric under complement.
- R1, R2, R3, R6 steps 1–4 and R9 are mathematically sound.
- The R5 proof sketch (reversed hazard, dispersive order, Chebyshev) is the correct mirror of Proposition B.

The findings are about decision logic, scope, specification gaps and reuse, not formulas.

---

#### Findings

##### Z1. Gate verdict is undefined
**Severity:** Blocker
**Lines:** 294, 341–345, 1033, 1130–1133, 82

CS2's whole "decision supported" is "gate passes, so report return levels; gate fails, so report none". Table 2.2 has a "gate verdict" column. Nowhere is the rule stated.

Per series the design computes up to 3 k-values × upper/lower × forward/backward record-count tests, plus a trend test and jitter ranges. That is about 13 p-values, strongly correlated, with no declared primary test, no α and no multiplicity handling. The implementer would have to invent the rule, and the rule decides which results are published.

**Fix:** Name one primary gate before any data are seen. For example: the permutation trend test at k = 1, plus a lag-1 autocorrelation test, α = 0.05. Report the other tests as descriptive, without a verdict. If several are combined, use Holm. Put the rule in the Reporting section and have `lint` check for it.

##### Z2. N4 promises a serial-dependence test that does not exist, and the standard trend test is missing
**Severity:** Major
**Lines:** 82, 107, 704–720, 156

N4 says "the toolkit tests for the first three" (trends, serial dependence, ties). `checks.py` has no serial-dependence test. The design itself says record tests have "little power" (line 156), yet uses them as the primary admissibility gate.

The standard hydrology gate is Mann–Kendall, which is Kendall's τ against time (`scipy.stats.kendalltau`, reviewer inference on its adequacy). It is more powerful than record counts and is one line of code.

**Fix:** Add `kendalltau`-based trend and lag-1 autocorrelation gates. Keep the record counts as a diagnostic whose low power is shown (Fig 2.2). Correct line 82 to say what is actually tested.

##### Z3. CS2 thresholds are data-driven, contradicting the design's own exactness rules
**Severity:** Major
**Lines:** 83, 331, 1028, 1134, 66, 296–298

N5 and the risk row at 1134 say exact statements need t fixed before the data are seen. CS2's t values are the T-year levels t_T. These are estimated from the data, and no fixed absolute t is listed among the fixed parameters.

At t_T the coordinate is k ln T by construction (line 66). So the "coordinate with interval" in the reporting rule is degenerate there. The uncertainty belongs to t_T, not to s.

The nonparametric row "exact Clopper–Pearson inside the observed range" therefore has no defined t.

**Fix:** Either fix a small grid of absolute levels per series, or drop the exact-interval row from CS2. State plainly that return levels are model-based, and label them "chosen from the data".

##### Z4. The binding "fixed sentence" is false for two of the three coordinate kinds
**Severity:** Major
**Lines:** 93, 56–58, 1313

The sentence reads "the measure is a function of F̄(t) alone". That holds only for upper records at fixed k.
- For lower records (CS1) it is a function of F(t).
- For claims (CS3) it is a function of μ = λF̄(t), so it depends on λ.
- In every case it depends on k through kΛ(t).

`lint` enforces this exact string, so two of four reports would carry a false disclaimer in the one place the design insists on honesty.

**Fix:** Use one sentence per kind: F̄(t)^k, F(t)^k and λF̄(t), each "alone, for fixed k and λ". Make the string a dictionary keyed by kind, and have `lint` check the right one.

##### Z5. The replicate bound (R8) answers a question nobody has, and its probability division is inconsistent
**Severity:** Major
**Lines:** 71, 207–217, 434, 817–831, 1067, 413 (Q4.2)

- **It measures a wasteful protocol.** The bound concerns a test that uses only residual observations above t. A real discrimination test would also use the exceedance count, whose rate Γ(n,s)/Γ(n) differs between indices. The "necessary N" is therefore for a protocol that discards information. The design concedes the scenario is rare (line 71: "this question arises only when early records are missing").
- **It needs F.** The Neyman–Pearson statistic Σ ln U_i uses U = kΛ(X). That requires F known, which contradicts the "distribution-free" framing.
- **The division is inconsistent.** `cond_prob` is Γ(n,s)/Γ(n) only (line 807). Under the m-direction of the max, the retention probability is Γ(m,s)/Γ(m).
- **Wrong cross-reference.** Line 71 cites "R7" (the ECOMOR oracle); it should be R8.

**Fix:** Drop `np_test_size`, Table 4.2 and Q4.2. If kept, state "known F, exceedances only", use the probability belonging to each direction, and fix the cross-reference.

##### Z6. The flagship safety guard has an unsafe default
**Severity:** Major
**Lines:** 587–588, 607, 502–505

`coord_from_record_counts(..., all_passed: bool = True)` raises `CensoredCountError` only if the caller passes False. The failure mode this prevents gave coverage 0.46 (R3), and the default bypasses it. CUJ 3 is only protected on the `coord_from_sequences` path.

**Fix:** Remove the `all_passed` parameter. Make the counts function private, or require the caller to pass the sequences. Do not offer the unguarded entry point publicly.

##### Z7. The headline interval of CS2 is never calibrated
**Severity:** Major
**Lines:** 334, 423, 1062, 1229 (N2)

Q4.4 lists "the parametric bootstrap" as a coverage route, but CS4's parents are Exponential, Weibull(2) and lognormal. There is no GEV, no n ≈ 100, no extrapolation to T = 100.

Percentile bootstrap intervals for 100-year GEV levels at n ≈ 100 are a known weak spot (*reviewer inference* from the literature). That is exactly the interval CS2 publishes. Profile likelihood, which is the standard fix, is relegated to nice-to-have.

**Fix:** Add one coverage cell to Table 4.4: GEV with ξ ≈ 0.1, n = 100, T = 100, bootstrap against profile. If the bootstrap undercovers, label every CS2 level "approximate".

##### Z8. The run-time budget does not hold up
**Severity:** Major (*reviewer inference*, arithmetic from the document's own parameters)
**Lines:** 554, 1013, 1028, 1062, 1111, 1216

- **CS1:** 2000 experiments × 4 designs × 5 sizes × 2 parent models is 80,000 experiments. Several need parametric fits, and Table 1.3 asks for interval coverage per design.
- **CS2 power study:** 11 slopes × 3 k × 2000 series is 66,000 tests. At B = 9999 that is about 6.6 × 10⁸ permutation evaluations.
- **CS4 bootstrap coverage:** line 554 puts one 999-replicate D̄ bootstrap at up to 8 s. At 4000 repetitions that is about 9 hours on D̄ alone.

The 30-minute-per-case criterion (M5) is unlikely to hold.

**Fix:**
- For untied data the trend-test null depends only on (N, k), so simulate it once and reuse it everywhere.
- Run bootstrap coverage with a few hundred repetitions and report the MC SE.
- Re-state the budget after profiling in P1.

##### Z9. Two case-study components are outside what the measure does
**Severity:** Major
**Lines:** 246–250, 281, 299–302, 1019–1022, 1035, 1039, 121–122, 1152, 467

- **CS1 Q1.2 (D1–D4 simulation).** It re-derives that the proof test beats record-breaking designs at a fixed load, which R9 already says. It does so with 80,000 simulations unrelated to the measure.
- **Venice r-largest with trend (Q2.4, Table 2.4, Fig 2.4).** This replicates Smith (1986) and Coles ch. 7. It contradicts the design's own non-goal and out-of-scope lines ("one exception"), and it needs a hand-rolled optimiser (`fit_rlargest_gev`).
- **`carbon_fibres`.** It is carried in the registry, data card and tests for a nice-to-have worth 2 points.

**Fix:**
- Keep Q1.1 and Q1.3 for CS1.
- Show the D2/D3 trade-off as one analytic R9 table plus a single simulation check.
- Defer Venice r-largest and `carbon_fibres` to a follow-up.

##### Z10. The same demonstration is repeated and the reporting rule is heavy
**Severity:** Major
**Lines:** 79, 85–91, 1020, 1023, 1040, 1053, 1057, 1074, 1068, 1066

- **Matched parents.** A matched-parents panel appears in all four cases (Tables 1.4 and 3.5; Figs 1.3, 2.5, 3.4, 4.5). They show one fact, already proven in Proposition A.
- **Reporting rule.** The six-item rule applies to every row, including κ for results that are never inverted.
- **Tables 4.1 and 4.3.** They restate R10 and the library's own inversion verification (C6).

**Fix:** One matched-parents module and figure, in CS4, linked from the other reports. Reduce the per-row rule to coordinate with interval, probability with interval, and measure with interval. Put the conditioning probability and κ in an optional column. Drop the audit table, or point it at C6.

##### Z11. Specified API with no consumer
**Severity:** Major (*reviewer inference*, by absence in the case and CUJ lists)
**Lines:** 107, 687, 720, 767, 639, 644, 863, 596, 794, 1223

These are specified but I cannot find them in any case, table, figure or CUJ:
- `spacing_test` and `coordinate_spacings` (although Goal 4 lists the spacing test);
- `nelson_aalen_from_record_values` (its attribution is itself an open question);
- `kvl_from_coord` and `lower_past_kl`;
- `rlargest_by_year`;
- `coord_bootstrap`, which is "for comparison" only.

**Fix:** Delete them from the first version and add them when a case needs them. That removes about 7 functions and their tests.

##### Z12. The architecture statement does not match the plan
**Severity:** Major
**Lines:** 28, 546, 817–835, 704–720, 838, 858

Line 28 says all statistics live in one estimation layer. Rule 3 (line 546) says `transforms` and `design` never take data. But `design.threshold_for_information(sample=…)` takes a sample and builds quantile intervals. `np_test_size` simulates. `checks`, `insurance` and `extremes` all contain statistics.

**Fix:** Restate the layering as "inference in coords, fitting, checks; `transforms` is the only data-free module". Move the order-statistic interval to `coords`, or drop `sample=` from `design`. Correct line 28 to match.

##### Z13. Hand-built infrastructure where standard tools exist
**Severity:** Major (*reviewer inference* on the exact scipy and pooch features)
**Lines:** 886–898, 991, 790–791, 600, 1336

- **Data layer.** The manifest, SHA-256 verification, drift detection, `.prev` files and `--accept-drift` re-implement what a download-cache package such as `pooch` provides (a 3-line hash table per file). Only the CRAN-tarball reader and the GHCN/USGS parsers are new.
- **Kaplan–Meier and Greenwood.** The design computes Greenwood standard errors itself. `scipy.stats.ecdf(...).sf.confidence_interval()` should already give Greenwood-based bands.
- **Clopper–Pearson.** `scipy.stats.binomtest(...).proportion_ci(method='exact')` replaces the hand formula (line 600). The text also says "the same formula as `estimate_residual_kl`". Call the library path, not a copy.
- **Dependency pin.** `rdata>=1.0` (line 1336) may not resolve; check it.

**Fix:** Use the above, and check each pin before P1.

##### Z14. CLI and report layer are larger than the journeys need
**Severity:** Major
**Lines:** 947–970, 904–925

There are 15 commands and 5 exit codes. `measure --value C --ci LO HI` asks a user to type a coordinate into a CLI. The report layer adds a `Report` class and a linter that checks headings and absolute paths.

**Fix:** The reproduction journey (CUJ 1) needs `data fetch|verify`, `case run` and `report lint`. Put CUJ 2–4 in `docs/apps.md` as three-line Python snippets. Replace the Report class with templates and a `pytest` check of the required headings.

##### Z15. A synthetic stand-in for real data inside a "public data" case study
**Severity:** Major
**Lines:** 484, 1137, 941, 1111

If GHCN or USGS cannot be fetched, a report is generated from a model fitted to Fort Collins and presented under another station's name. Even with a first-paragraph disclaimer, derived statistics from invented data appear under a real-station section.

**Fix:** Skip the section with the reason in `run_log.txt` and score M5 zero for it. Keep `synthetic=True` for tests only.

##### Z16. Figure CSVs would republish the raw data
**Severity:** Major (*reviewer inference* on the licence of the underlying data)
**Lines:** 111, 908, 1008, 1020, 1039, 1329 vs 454, 1136, 1186–1189

Every figure ships with "the data behind it". For the empirical-CDF figure (1.1) and the annual-maxima panel (2.4) that is the raw glass-fibre strengths and Venice maxima. The risk row (line 1136) and Alternative F say no third-party data are committed.

**Fix:** Figure CSVs hold derived arrays only. Exclude per-observation points, or confirm each licence at fetch before anything under `results/` is committed.

##### Z17. No data-availability spike before the numerics
**Severity:** Major
**Lines:** 456, 1221, 1257–1258

No download was ever executed (line 456). The plan runs the first fetch in P2, after the whole numerical core. Dataset names, sizes and licences are all unconfirmed (kind (c), line 7). M5 is 30 of the 90 points.

**Fix:** Make a half-day fetch spike the first task, in parallel with P1. Cut or re-scope any case whose host or object name fails before code is written.

##### Z18. "Next record exceeds t_T" has no time horizon
**Severity:** Nit
**Lines:** 297, 322, 1038

By R1 the probability is (F̄(t_T)/F̄(x))^k. For ordinary i.i.d. records the waiting time to the next record has infinite mean (*classical, from memory*). So the quantity is not operationally interpretable. It is also, again, F̄ in other clothes.

**Fix:** Replace it with "probability that the next L years contain a value above t_T", which is 1 − (1 − 1/T)^L for annual maxima. That needs no new statistics.

##### Z19. R7's check sits 2.5 standard errors off its target and is judged by an absolute tolerance
**Severity:** Nit (*reviewer inference*)
**Lines:** 205, CSV rows 155–160

The mean ECOMOR payout over 20,000 periods is 2.969 against 3. For Gamma(3,1) the SE of the mean is sqrt(3/20000) = 0.0122, so the deviation is about 2.5 SE. The script marks it "OK" because of an absolute tolerance, not an SE rule. It is probably chance, since P(N < 4) ≈ 0 at λ = 30. But the design quotes this check as the oracle (line 205, test at line 1090).

**Fix:** Judge simulation checks by |diff| ≤ 3 SE, rerun this one with a different seed, and quote the SE in the text.

##### Z20. R5's image interval is not as rigorous as stated, and "new" is overstated for Proposition E
**Severity:** Nit
**Lines:** 181, 1135, 1184, 183–189

- **R5 image interval.** A 65-point grid min/max is "valid without monotonicity" only approximately. If D̄ is monotone, as the evidence suggests, the grid is dead code. If it is not, the grid can miss a bump between points. The 60-point numerical check also has no resolving power on the plateau, where D̄ is within rounding of H_tot.
- **R6 (Proposition E).** It is the Poisson mapping theorem plus Poisson thinning, which are classical. The "new" label inflates the proof burden. Line 60's "V ~ Gamma(j,1)" should say "truncated to (0, λ)", and step 3's "given both exceed t" should say each conditioned on its own event.

**Fix:** Use end points plus the assertion test, and raise if they disagree. Reword the E labels.

##### Z21. Bookkeeping slips
**Severity:** Nit
**Lines:** 603, 1319 vs 1081–1095, 1113 vs 1338, 1292, 738 vs 265, 615 vs 389, 856, 495

- **Edge cases.**
  - p̂ = 0 giving "the measure 0" (line 603) holds for the upper kind only; for lower records D̄(∞) is H_tot.
  - Bootstrap sample size: "original size" (line 615) versus the Poisson-count bootstrap of (λ, GPD) (line 389). μ needs Poisson variation in N, so sample size cannot be fixed.
- **Counts and wording.**
  - "14 test files" (line 1319) against 13 listed in §"Tests".
  - Changing `addopts` (line 1338) goes beyond what M7 permits.
  - `SplicedGPD` omits the required `density_shape`/`name`/`lower`/`upper` attributes (api.md, "Adding a parent").
  - `"weibull"` in `matched_parents` returns three parents (line 738), but line 265 calls it as one family.
- **Unverifiable items.**
  - The arXiv:1905.05527 citation for the payout convention (line 856) cannot be confirmed here.
  - Byte-for-byte reproducibility (line 495) holds only for a fixed numpy, scipy and BLAS stack. State that, or compare with a tolerance.
- **Secura (*reviewer inference*).** The largest Secura claim is, as I recall, below 10 million EUR. If so, μ̂(10) is 0 (line 1045), the interval is [0, ·], and the D̄ image uses the μ → 0 limit. Check at fetch.

---

#### The three most important fixes

1. **Make the CS2 decision rule defined and valid (Z1, Z2, Z3).** Write one pre-declared primary gate (Mann–Kendall plus autocorrelation, with α), fix the thresholds before data, and separate "fixed t, exact interval" from "model-based return level". CS2's whole decision currently has no rule.
2. **Shrink to what the measure supports (Z5, Z9–Z11, Z14, Z15).** Drop the R8 sample-size machinery, the CS1 design grid, the Venice r-largest and `carbon_fibres`, the dead API, the repeated matched-parents panels, most of the CLI, and the synthetic fallback. Do a fetch spike first (Z17). This removes roughly a third of the specified surface.
3. **Repair the guards and disclaimers that carry the design's honesty claim (Z4, Z6, Z7, Z8).** Write the fixed sentence per coordinate kind, remove the `all_passed=True` bypass, add the missing GEV bootstrap-coverage cell, and re-budget run times with the distribution-free trend-null shortcut.

## Reviewer B (stage 5, inventive catalyst, on version 1)

### Inventive Catalyst review: `docs/designs/applications_design.md`

**Mode:** REVIEW (strategic audit). **Standard:** Zoom Out.

**Prerequisite check.** Passed. The objective is stated at lines 30–42: an applications toolkit that says plainly what the measure adds, estimates the one coordinate it depends on with correct uncertainty, and runs on public data with provenance.

The central architectural move is sound. One estimation layer feeds one data-free transform layer (lines 28, 63, 543–547). This is a correct Segmentation that removes the main contradiction: featuring the measure versus misleading readers. The findings below are places where the design re-accepts a compromise its own structure already dissolves, or where a stated guarantee does not hold.

---

#### F1: The image-interval grid claims a guarantee it does not give, and adds a cost the design does not need

- **Severity:** Major
- **Affected Scope:** R5 (line 181); Goals (line 107); `interval_image` (lines 638, 651–655); Alternative E (lines 1181–1184); Risk table (line 1135).
- **False Compromise:** The design trades "rely on unproven monotonicity of D̄" against "evaluate D̄ on a 65-point grid". It then calls the grid image "valid without monotonicity". It is not.
  - For a continuous non-monotone function, the true image of [lo, hi] is [min, max] over the whole interval.
  - A finite grid only approximates that image from inside, so it can under-cover.
  - The guarding test at line 181 is circular. If the extremes always fall at the end points, the grid is dead code. If they do not, the "valid" claim is the thing that failed.
- **Why it matters:**
  - Every D̄ interval for lower records and for retentions (CS1 and CS3) carries this unearned guarantee.
  - Each interval also costs about 65 `D_past` calls at 1–8 ms each, which is roughly 0.5 s per interval.
- **Proposed Resolution:** Preliminary Action.
  - The sketch at lines 173–177 mirrors Proposition B step by step and is complete as far as I can check: log-concavity, then the quantile derivative 1/(p·r(Q_b)), then dispersive order, then the Chebyshev step.
  - Write the proof first, in P1, and map end points only, as `estimate_residual_kl` already does.
  - Keep the grid as a test (R5 grid, line 1085), not as production logic.
  - If the proof is not ready in time, say "grid approximation", not "valid".
- **Secondary Liabilities:** Correctness now rests on a reviewed proof. An error would be silent in production, so the grid regression test must stay.

#### F2: The slow-bootstrap risk is self-inflicted; the transform layer already removes it

- **Severity:** Major
- **Affected Scope:** Rule 6 (line 554); Risk table (line 1144); A1 (line 63).
- **False Compromise:** The design accepts "a 999-replicate bootstrap of one D̄ value costs at most about 8 s" as inevitable and mitigates it with quick modes. A1 itself says the measure's interval is the image of the coordinate's interval. Percentile intervals are equivariant under monotone maps.
- **Why it matters:**
  - It adds runtime to CS1–CS3 and pressure on the 30-minute and 2-minute budgets of M5.
  - It also breaks the stated layering, because statistics leak into `transforms`, against Rule 3.
- **Proposed Resolution:** Segmentation, already in the architecture.
  - Bootstrap only the coordinate inside `coords`.
  - Map the two percentile end points through D or D̄: two library calls instead of 999.
  - Remove per-replicate measure evaluation from every case module.
- **Secondary Liabilities:** Exactness needs monotonicity (D: Proposition B; D̄: F1). Until B′ is proved, the end points must go through the same interval-image path.

#### F3: The parametric bootstrap draws from the wrong object for structured fits

- **Severity:** Major
- **Affected Scope:** `coord_from_fit` (line 615); `FittedModel.sample` (line 755); `fit_rlargest_gev` (lines 777–781); Table 2.4 (line 1035); records fits (lines 332, 390).
- **What is wrong:**
  - Bootstrap samples are drawn with `model.parent.rvs`. That draws i.i.d. annual maxima from the reference-year GEV.
  - The r-largest-with-trend fit needs r-largest matrices with the trend.
  - The record-likelihood fits need record sequences.
  - `FittedModel.sample`, which exists for exactly this purpose ("draws a data set of the original shape"), is not used.
- **Why it matters:** Table 2.4 and Figure 2.4b compare t_100 interval widths across r. That comparison is the whole point of Q2.4, and it would be computed from the wrong resampling model.
- **Proposed Resolution:** Inversion of dependency.
  - The bootstrap should call `model.sample(rng)` followed by `model.refit`.
  - Each fitting routine then owns its own data-generating shape.
  - The coordinate layer stays shape-agnostic.
- **Secondary Liabilities:** Every fit family must implement and test `sample`, including the trend and r-largest structure and declustering.

#### F4: The Neyman–Pearson sample size and the replicate bound quietly assume a known parent, and condition only on index n

- **Severity:** Major
- **Affected Scope:** R8 (lines 207–211); `np_test_size` (lines 829–831); Q4.2 (line 414); Table 4.2 (line 1067).
- **What is wrong:**
  - The NP statistic Σ ln U_i, with U = kΛ(X), requires the parent's Λ. With F unknown, the hypotheses are composite and the simulated size is not attainable. The data-processing bound is unaffected; the "size the exact test needs" is not.
  - The expected-sequences factor uses only P(U_n > s). Under the alternative the factor is P(U_m > s). For (n, m, s) = (2, 1, 5) that is e⁻⁵ ≈ 0.0067 against 0.0404, so about 6 times as many sequences. This is my arithmetic, not a check-script value.
- **Why it matters:** Table 4.2 would present an optimistic, known-F answer as the needed design size.
- **Proposed Resolution:**
  - State "F known" as the premise of `np_test_size`.
  - Report sequences under both hypotheses, or their maximum.
  - Alternatively, demote the function (see F6).
- **Secondary Liabilities:** One more column. The known-F label narrows the result's applicability.

#### F5: The records-only likelihood is not the likelihood for fixed-length series

- **Severity:** Major (reviewer inference)
- **Affected Scope:** Line 332 (CS2 records-only cell); line 390 (CS3); `fit_from_records` (lines 783–785).
- **What is wrong:**
  - The values-only form k^N Π λ(r_i) F̄(r_N)^k is exact under the pass-t stopping rule (line 784).
  - Annual-maximum and claim series stop at a fixed number of observations, not at a record.
  - There the number of records and the final censored run carry information about θ that this form omits.
- **Why it matters:** "What records alone lose" (line 332) would mix information loss with misspecification bias.
- **Proposed Resolution:** Blessing in Disguise.
  - The series has record times, so use the record-breaking likelihood with times and the censored final run. For k = 1 this is the survivor form already specified at line 786.
  - Alternatively, label the comparison "approximate, ignores stopping".
- **Secondary Liabilities:** The likelihood needs times (`RecordSequence.times`) and an extra code path for general k.

#### F6: Speculative design machinery for a question the document says rarely arises

- **Severity:** Major (YAGNI under the Zoom Out standard)
- **Affected Scope:** Line 71 ("Record indices are usually observed by counting, so this question arises only when early records are missing"); Goals item 5 (line 109); lines 414, 816–818, 958; Table 4.2.
- **False Compromise:** The design accepts building and testing replicate bounds, NP simulation, CLI commands and a must-have table for a use case it itself calls marginal. The apparent reason is "four areas were requested" (Alternative H). But CS4 can satisfy that request with data-free tables.
- **Why it matters:**
  - It adds code, tests and acceptance weight inside M2 and M4.
  - F4 shows the machinery is also the least sound part of the design.
- **Proposed Resolution:** Trimming / Segmentation.
  - Keep the radius, return-period, inversion and calibration studies in CS4.
  - Move `replicates_lower_bound`, `np_test_size` and their CLI command to nice-to-have.
- **Secondary Liabilities:** CS4 loses one illustrative table. Acceptance points must be re-weighted.

#### F7: The stationarity gate has no decision rule and no multiplicity control

- **Severity:** Major
- **Affected Scope:** Q2.1 (line 294); gate calls (lines 313–316); line 337; decision rule (lines 341–343); Table 2.2 "gate verdict" (line 1033); CS3 gates (lines 357–359).
- **What is wrong:**
  - The test family per series is large and unspecified: four record counts × k ∈ {1, 2, 3}, a permutation trend test, and a p-value range over jitterings.
  - Yet a binary verdict decides whether return levels are reported at all.
  - Under low power (R2), the verdict is weak licence to proceed, and it applies pre-test selection to the downstream intervals.
- **Proposed Resolution:** Segmentation of confirmatory and descriptive tests.
  1. Pre-register one confirmatory statistic per series: `record_trend_test` at a fixed k, with a fixed α. It already combines the four Foster–Stuart counts.
  2. Define how the jitter p-value range enters: for example, use the maximum p-value.
  3. Report all other tests as descriptive.
- **Secondary Liabilities:** Less flexibility. A pre-registered k may be suboptimal for some series.

#### F8: The data layer reinvents a standard fetch-and-verify tool

- **Severity:** Nit (Leverage Existing)
- **Affected Scope:** Lines 454–485, 886–902 and 1309.
- **What is wrong:** A bespoke urllib-based fetcher with SHA-256 manifest, cache, drift detection and re-download is planned. The Python ecosystem has `pooch`, which provides registry-based fetch, a hash-verified cache and custom downloaders.
- **Proposed Resolution:** Intermediary.
  - Use `pooch` for raw files: hashes, cache and retries.
  - Keep only the processed-extract manifest, the data cards and the CRAN, GHCN and USGS readers as custom code.
- **Secondary Liabilities:**
  - Adds a dependency to the `apps` extra.
  - Paged USGS downloads still need a custom downloader.
  - Some of the manifest semantics (`drift-accepted`, `.prev`) must be layered on top.

#### F9: Where the check numbers were computed is not stated

- **Severity:** Nit
- **Affected Scope:** Line 7 versus lines 456 and 1221.
- **What is wrong:** Every number is cited to the check-script output. The document also states that every sandboxed kernel failed on all 7 attempts.
- **Proposed Resolution:** State where and how `applications_design_checks.py` was run (environment, versions), or record it in the CSV header.
- **Secondary Liabilities:** None.

#### F10: Internal inconsistencies to fix before implementation

- **Severity:** Nit
- **Items:**
  - **Line 603 vs line 650:** "p̂ = 0 gives … the measure 0" is wrong for the lower kind, where u = ∞ gives D̄ = H_tot.
  - **Line 332 vs line 765:** `fit_from_records(seq, "gev", k)` is called, but the signature has no k argument.
  - **Line 1040 vs line 738:** Figure 2.5 matches GEV and Gumbel, but `matched_parents` offers neither family.
  - **Line 1319:** says "14 test files"; the table at lines 1081–1095 lists 13.
  - **Line 60:** says V ~ Gamma(j, 1). It is Gamma(j) only on {G_j < λ} (Proposition E step 4), which is the case on the conditioning event.
  - **R7 (line 205) and line 1090:** the Gamma(r, a) oracle holds given N ≥ r + 1. Under the payout convention of line 856 the unconditional law differs, which is negligible at λ = 30. The test should condition or state this.
  - **Line 1034 ("s at t_T"):** this is identically k ln T under the fitted model, so the column is trivial or confusing.
  - **Lines 1079 and 1338:** `network` and `data` tests are both deselected by `addopts` and skipped by a custom option. That is a double gate; pick one. Also, `-m slow` on the command line replaces the `addopts` marker expression (reviewer inference about pytest behaviour).

---

#### Three most important fixes

1. **F1 + F2:** Prove Proposition B′ in P1 and map coordinate intervals (exact or percentile) through their end points. This removes the unearned "valid without monotonicity" claim, the per-replicate D̄ cost and the circular test in one change.
2. **F3:** Make every parametric bootstrap use `model.sample`/`model.refit` instead of `parent.rvs`. Otherwise the Venice r-largest comparison (Table 2.4) and the records-only fits are resampled from the wrong model.
3. **F7 (with F4–F6):** Give the stationarity gate one pre-registered confirmatory test and a stated verdict rule. In the same pass, label the NP sample size as known-F, report sequences under both hypotheses, and demote the replicate and NP machinery to nice-to-have.

## Reviewer C (stage 6, comprehension, on version 1)

### Comprehension review: `applications_design.md` (lines 1–1362)

#### What this proposes

The design adds a subpackage `krecord_kl.apps` to an existing Python library. It also adds four reproducible case studies: reliability, climate and hydrology, insurance, and a domain-neutral design study. The central claim is that, for fixed (n, m, k), the measure H(t) is a fixed monotone function of F̄(t). The toolkit therefore estimates one "coordinate" (s, u or μ, an expected count) with a proper interval, and maps it through the library's measure functions.

Every report must state what the measure adds, what it cannot do, and a fixed sentence. The code has layers: numerical core, data layer, report layer, command line, and cases. Data come from CRAN packages, NOAA and USGS and are fetched, hashed and cached rather than committed. Done is defined by a 100-point rubric in which "about 90 %" means all must-have items.

#### How the existing system works, per this document

The library evaluates D_{n,m}(s), the KL divergence between Gamma(n,1) and Gamma(m,1) both truncated to u > s (lines 13–17). Here s = −k ln F̄(t), and the result holds whatever the parent. Companion functions are `D_past` (a "past" version, apparently truncated to u ≤ s; inferred from lines 171–179, never defined), `D_kvl`, `invert_D`, `recover_survival`, `condition_number` and `estimate_residual_kl` (Clopper–Pearson). It also has `Parent` classes exposing hazard inverses and sampling.

The document says the library's t-scale measures cover upper records only. Lower records and claims are handled by wrappers that use the same curves. The document's own new claims are Proposition B′ (D̄ increasing, a proof sketch) and Proposition E (order statistics of a Poisson number of claims). Everything else rests on repository documents the reader cannot see.

I recomputed these by hand and they agree with the document:
- The binary-KL values in R8.
- H_tot for (3,1), (2,3), (3,4) and (5,6).
- The D̄ limit at 0⁺.
- The record-count means (H₁₀₀ = 5.187, and the k = 2, N = 51 entry 7.038).
- The R9 ratios.
- P(U₂ > 5.802) ≈ 0.0205.
- The values D_{2,1}(1) ≈ 0.105 and D_{1,2}(1) ≈ 0.097, which reproduce N ≥ 27.38.
- The R1 and R6 mappings.
- The Proposition B′ proof steps 1–3. Step 4 (convex order of centred variables) also holds, by a covariance (Chebyshev) argument.

#### Findings

**F1 – Major – Core objects are not defined in the document (lines 13–17, 24, 48–60, 75, 134, 171, 417, 730, 1020).**
- *What is wrong.* The measure's own definition is incomplete:
  - D̄ (`D_past`), "residual" versus "past", and the k-versus-l measure `D_kvl` are never defined. D̄ can only be reverse-engineered from R5.
  - J_n(s) (line 15) and D′ (line 75) are undefined, and H_tot is used at line 56 but defined at line 66.
  - Propositions A, A′, B and Corollaries C and D are cited by name, with only fragments of their content restated.
  - "Gate", "Foster–Stuart counts", "B10 life", "the review", "referee review", "the original draft" and "the lead" are undefined.
  - The `Parent` interface (`cumhaz_inv`, `neglogcdf_inv`, `u_of_t`, `s_of_t`, `rvs`, `mp_capable`) is used throughout but never described.
- *Why it matters.* A new reader cannot check line 15, the orientation table or the R5 limits. They also cannot tell what `SplicedGPD` must implement (lines 774, 1292).
- *Fix.* Add a half-page "Definitions" block near the top:
  - D, D̄ and H_tot as explicit formulas.
  - A one-line statement each of Propositions A, A′, B, B′ and Corollary C.
  - The `Parent` methods the toolkit relies on.
  - A glossary for gate, matched-parents panel, pass-t rule, B1/B10 life, ECOMOR and LCR.

**F2 – Major – Key justification rests on unseen documents (lines 31–32, 1163, 6).**
- *What is wrong.* "The obvious applications do not survive Proposition A" and "all seven brainstorm reviewers" appeal to `brainstorm_reports.md`. The document never names the applications that were dropped.
- *Why it matters.* The document's whole framing is that it replaced an earlier, wrong design. A reader cannot judge whether the replacement is complete.
- *Fix.* Add 3–4 bullets naming each discarded application and the one-line reason it reduces to F̄(t) inference.

**F3 – Major – Provenance of the numbers is contradictory (lines 7, 142, 456) (reviewer inference).**
- *What is wrong.* Line 456 says every sandboxed kernel failed to start (7 attempts). Line 7 says all numbers come from a script whose output includes 20 000-sequence simulations and quadrature checks.
- *Why it matters.* The reader cannot tell where, when and with which Python, numpy, scipy and seed the checks ran. That undermines every "(checks: group …)" citation.
- *Fix.* State how the script was actually executed. Record versions, seed and the SHA-256 of `applications_design_checks.csv`. If some numbers were not machine-produced, say so.

**F4 – Major – R8 and Q4.2 conflate truncation with a choice to condition (lines 69–71, 207–217, 807–809).**
- *What is wrong.* R8 treats observations as drawn from the residual law, "so the expected number of replicate sequences is at least N divided by [Γ(n,s)/Γ(n)]". That is a bound only for tests that discard sequences whose record did not exceed t, and it uses the index-n probability alone.
- *Why it matters.* The exceedance indicator itself differs between the two hypotheses, and the values below t carry information too. Take (n,m,s) = (2,1,1):
  - p₂ = 0.7358 and p₁ = 0.3679, and d(p₂‖p₁) ≈ 0.279 nats per sequence, against D_{2,1}(1) ≈ 0.105 for the conditioned value.
  - Per-sequence KL, indicator plus conditioned value, is ≈ 0.356. The two-sided data-processing bound is then ≈ 8 sequences, not 27.38/0.7358 ≈ 37.
  - If values below t are observed, the relevant per-observation information is the full H_tot, which is larger still.
  - So `ReplicateBound.n_sequences` (line 808) is not a necessary bound for tests that use all the data, and "necessary" (line 211) is false as stated.
- *Fix.* Define the scenario explicitly. If t truncates the data (records below t are unobserved), use the full per-sequence KL, indicator included. If not, bound with H_tot. Rename the current quantity "sequences needed by a test that uses only conditioned records". Also say s is assumed known, which is not true in practice.

**F5 – Major – Radius conclusions are over-generalised (lines 173, 226, 236; own table lines 197–203) (reviewer inference).**
- *What is wrong.* "Below 0.021 for adjacent indices" and "indistinguishable only where the conditioning event has almost no probability" are drawn from (2,1), (1,2), (3,1) and (6,1).
- *Why it matters.* For adjacent indices at larger n the opposite happens:
  - The document's own R6 table gives D̄_{6,7} ≤ H_tot = 0.0856 for every μ. At ε = 0.1 the radius is 0 and the conditioning probability is 1.
  - For (3,2) at ε = 0.01 my estimate is s_ε ≈ 6.4 and P(U₃ > s_ε) ≈ 0.046, above 0.021.
  - This matters for CS3, where r runs to 10, and for the rejection of Alternative C.
- *Fix.* Restrict the claim to the tabulated pairs. Add the high-n adjacent case, which Table 4.1 can show with (6,5) or (7,6) and ε = 0.1. State that the radius can be 0 (the whole range is already within ε).

**F6 – Major – The reporting rule is vacuous or contradicted for return-level rows (lines 66, 83, 85–91, 298, 345, 1032–1035, 1134).**
- *What is wrong.* At the fitted T-year level the coordinate is s = k ln T by construction, so "coordinate with interval" (rule item 2) and "s at t_T" (line 1034) have zero width, and the measure is a constant.
- *Why it matters.* The uncertainty is entirely in t_T. But t_T is data-derived, and line 1134 says data-driven thresholds lose exact coverage.
- *Fix.* For return-period rows report t_T with its interval and D(k ln T) labelled as a constant. Drop "s at t_T" and say the rule's items 2–4 do not apply there. Where t is fixed in advance (a proof load, a retention), keep the rule as written.

**F7 – Major – The gate verdict rule is undefined, though CS2 hinges on it (lines 294, 341–343, 1033, 1133).**
- *What is wrong.* The α level is not stated. Nothing says how forward and backward tests are combined across k = 1–3, how the jitter p-value range (min, median, max) becomes pass or fail, or whether any multiplicity correction applies.
- *Why it matters.* "If the gate passes, report return levels; if it fails, do not" is the case study's decision. With about 5 records per 100 values (line 156) a pass is mostly weakness. Line 1133 acknowledges this, yet the decision text still says "admissible".
- *Fix.* Write the rule down: α, the combining rule, the jitter rule (for example use the maximum p-value). Report an overall "not rejected" statement, not "admissible", and state the power at the tested slopes from Figure 2.2.

**F8 – Major – The design metric and the R9 comparison break down at small counts (lines 222, 277, 1013, 1019, 1022, 1062, 1073) (reviewer inference).**
- *What is wrong.* The design comparison uses the standard deviation of ln F̂(t) over simulated experiments.
  - With F(1.0) of roughly 0.05–0.1 and N = 20, an empirical count of zero occurs with probability around 0.12–0.35, so ln F̂ = −∞ and the sd is undefined.
  - CS4's grid includes p = 0.01 with N = 50, so Np = 0.5 and most replications give ŝ = ∞. The R9 delta-method formula is asymptotic and needs Np ≫ 1.
  - The grid pairs R ∈ {5, 50} with N ∈ {50, 200}, but equal-observation matching needs R ≈ Np/k, which is not an integer or nonzero there.
- *Fix.* Use a metric defined at zero counts: relative RMSE of F̂, or the mean width of the exact interval with its coverage. Choose (p, N) with Np ≥ about 20 for the formula-versus-simulation check, and define how N maps to R for the random-length designs.

**F9 – Major – Run-time and acceptance are likely unreachable as specified (lines 1013, 1028, 1062, 1084, 1111, 1216) (reviewer inference; I could not run code).**
- *What is wrong.* Coverage of the parametric bootstrap needs reps × B refits: 4000 × 999 ≈ 4×10⁶ fits per scenario. At 5–20 ms per scipy fit that is several hours to about a day per scenario, against a 30-minute cap for the whole case.
  - Quick mode (400 × 99 ≈ 4×10⁴ fits) is still several minutes against the 2-minute cap.
  - CS1 asks for a coverage figure per design and size for parametric designs. The interval type for those designs is not stated, and a nested bootstrap would be 2000 × 999 fits per cell.
  - The CS2 trend-power study, 2000 series × 11 slopes × 3 values of k × B = 9999 permutations ≈ 6.6×10⁸ permutations, is slow for k > 1 in Python.
  - M5 awards 30 points for finishing in these budgets.
- *Fix.*
  - For permutation tests, cache the null distribution per (N, k) once. Without ties it depends only on ranks.
  - Use small nested bootstraps (for example 200 reps × 199 refits) or analytic intervals for coverage studies.
  - Specify the interval used for each design in CS1.
  - Give a per-case time estimate from a measured fit cost before fixing the 30-minute criterion.

**F10 – Major – Internal contradictions between layering rules, lint and acceptance (lines 28, 98, 546, 720, 819–835, 921–926, 1112, 1129).**
- *What is wrong.*
  - Rule 3 and line 28 say all statistics live in `coords` and `fitting`, and that `transforms` and `design` never take data. But `checks` is a statistics module, and `design.threshold_for_information(sample=…)` takes a sample and builds order-statistic intervals.
  - M6 and the Risks table say `lint` verifies the reporting rule and the matched-parents panel. The `lint` spec checks only headings, the fixed sentence, figure and table existence, provenance and absolute paths.
- *Why it matters.* The contract test and the risk mitigation both rely on checks the specification does not contain.
- *Fix.* Reword Rule 3 to the real split, for example "estimation of coordinates lives in `coords`, `fitting` and `checks`". Either add the reporting-rule and matched-panel checks to `lint` (for example required column names in the CSVs) or remove the claims from M6 and the Risks table.

**F11 – Major – A specified test will fail by construction (line 1087).**
- *What is wrong.* "`record_count_test` size under the null … rejection rate within 3 MC SE of α." The test is exact and discrete, with about 5–15 records. Its attainable sizes jump, so the realised rate is ≤ α and can be far below it.
- *Fix.* Test that the rate is ≤ α + 3 SE, and separately that p-values are super-uniform (P(p ≤ x) ≤ x at the atoms).

**F12 – Major – No use case where the information reading is operationally needed (lines 71, 189, 363–364, 399).**
- *What is wrong.* Line 71 says the data-processing reading matters only "when early records are missing or values are unlabelled". No case study implements that scenario. CS3's Q3.3 compares the retentions of treaties r and r′. These are always rank-labelled, so no one has to tell them apart, and line 399 says the result "does not price a treaty".
- *Why it matters.* Most of the effort, and three of four case studies, exist to estimate F̄(t) or run record gates, with H as a function evaluation. The one situation where (n, m) is a real unknown is left out.
- *Fix.* Add one use case in which the first records of a long climate or reliability series are unobserved, so the index n is unknown. Alternatively, shrink CS3's retention-KL part to a documented table and state plainly that the quantity has no decision use.

**F13 – Major – `matched_parents` cannot build the parents the case studies need (lines 427, 738, 1040, 1074).**
- *What is wrong.* The family list is exponential, Weibull, lognormal, gamma and genpareto. CS2 Figure 2.5 and Q4.6 need "GEV, Gumbel and lognormal". Gumbel is also a GEV special case, so "GEV versus Gumbel" needs a defined fitted ξ. The Weibull, exponential and lognormal parameter formulas (line 738) are for survival p. The text says "or F(t) = p for the lower kind", but for lower kind the scale needs −ln(1 − p).
- *Fix.* Add "gev" and "gumbel", with the equations that fix the extra parameters. Give the lower-kind and Poisson-kind formulas explicitly.

**F14 – Major – The bootstrap specification is inconsistent (lines 615, 755, 389, 777–781) (reviewer inference).**
- *What is wrong.* `coord_from_fit` bootstraps with `model.parent.rvs` at the original size (line 615), while `FittedModel.sample` exists to draw "a data set of the original shape" (line 755). For the spliced GPD, the r-largest trend fit and the records-based fits, an iid draw from the parent is the wrong bootstrap. For Danish data, "bootstrap of (λ, GPD)" does not say whether the claim count is redrawn as Poisson. Percentile bootstrap intervals for a 100-year level from N = 100 are known to undercover. Q4.4 does list a bootstrap coverage check.
- *Fix.* Specify that `coord_from_fit` uses `model.sample`, and describe each family's sampler (including random N for the spliced model). Report the CS4 coverage of the 100-year-level bootstrap in CS2's text.

**N1 – Nit – R7 misstates a classical fact (line 205).** "The r largest claims minus the (r+1)th are i.i.d. Exp(a)" is wrong. They are the order statistics of r i.i.d. Exp(a) variables. Their sum is Gamma(r, a), so the conclusion holds. Fix the wording before it is copied into `docs/theory.md`.

**N2 – Nit – "Valid without monotonicity" is overstated (lines 181, 651–655, 1184).** A 65-point grid minimum and maximum is an approximation. An interior extremum between grid points can be missed. The end-point test is a good safeguard. Say "valid up to grid resolution unless monotonicity is proved".

**N3 – Nit – Misuse-prone defaults and signatures (lines 587–588, 603, 767).**
- `all_passed=True` is the permissive default of the guard that prevents the censored-count error. Make it required.
- `p̂ = 0` gives "value ∞ (and the measure 0)", which reads as "indistinguishable" when the data say nothing. Report only the interval in that case.
- `nelson_aalen_from_record_values` takes `k` but not the record kind.

**N4 – Nit – Simulation checks lack tolerances (lines 142, 191–193, 205).** Only R3 gives an MC SE. R7's mean of 2.969 is about 2.5 SE below 3 (SE ≈ 0.012 at 20 000 periods), and the text calls it agreement. State a tolerance rule for every simulated check.

**N5 – Nit – Pytest markers conflict (lines 514, 1079, 1338, 1355).** `addopts = "-m 'not slow and not network and not data'"` deselects those tests, but CUJ5 says they are skipped with reason "network". `--run-network` duplicates the marker mechanism. A command-line `-m` replaces `addopts`, so `-m slow` could pull in data-dependent slow tests. Choose one mechanism and spell out the combined expression.

**N6 – Nit – κ is not always a probability sensitivity (lines 75, 633, 657).** For the Poisson kind κ is taken against μ, which is not a probability. The comment on line 633 says "the probability". Say "against F̄(t) (via μ = λF̄(t))".

**N7 – Nit – Non-integer indices are silently allowed (lines 577, 587, 637, 669).** `n`, `m` and `k` are floats in the API, but record order is integer in `RecordSequence` and in R1 and R2. State the allowed domain and say what a fractional k means.

**N8 – Nit – Data-set facts depend on documentation never fetched (lines 7, 307, 461, 780).**
- CS2 uses 1887–2011 (the `venice2` data set), but the 1935 six-value year belongs to `venice`.
- From my recollection `evd` and `ismev` differ in which Venice object has 10 columns. This is unverified, so check at fetch time.
- Several sizes are "kind (c)", as line 7 itself says.

**N9 – Nit – `fit_rlargest_gev` implementation hazards (lines 777–779).**
- The log-likelihood divides by ξ, so it needs the ξ → 0 (Gumbel) branch.
- L-BFGS-B does not tolerate −∞ objectives. Use a finite penalty.
- scipy's genextreme shape is c = −ξ. Note the convention.

**N10 – Nit – The trend test is one-sided with no `alternative` parameter (lines 731–735).** It cannot detect a downward trend. Add `alternative`, or state the limitation in CS2.

**N11 – Nit – Partial scoring for M5 is undefined (line 1111).** CS2 has four data sets but "7.5 per case". "Scores 0 for that data set's sections" has no allocation.

**N12 – Nit – CUJ2 needs manual copy-paste (lines 498–499).** The user must copy the printed coordinate and interval into a second `measure` call. Add `--measure N M` to `coord`, or let `measure` read the coordinate output.

**N13 – Nit – D1 and D2 are equivalent for nonparametric F̂(t) (lines 246–250, 281).** Full destructive testing and a proof test give the same binomial estimate per fibre loaded. D2 dominates on fibres destroyed. This is analytic, so simulate only the parametric and records-based designs.

#### Three most important fixes

1. **F4, with F1 and F2.** Make the document stand alone and correct the R8 "necessary sequences" claim.
   - Add the definitions block and the dropped-applications list.
   - Redo R8 for the scenario actually meant (truncated or untruncated). In the truncated case include the exceedance indicator's information. At (2,1,1) that gives about 8 sequences, not 37.
2. **F8 and F9.** Fix the evaluation design before building.
   - Replace sd ln F̂ with a metric defined at zero counts, and pick (p, N) with Np ≳ 20.
   - Cache permutation nulls and size the bootstrap and coverage studies from a measured per-fit cost, so the 30- and 2-minute budgets are reachable. Otherwise M5 cannot be met.
3. **F6, F7 and F5.** Make the CS2 decision and the radius claims correct.
   - Define the gate verdict rule (α, combining rule, jitter rule) and drop "admissible" for "not rejected".
   - Rewrite the CS2 reporting rule for t_T rows.
   - Restrict the radius statements to what the tables show, and add the high-n adjacent case where the radius is 0.

## Reviewer D (stage 7, design critic, on version 1)

### Design Critic review: `docs/designs/applications_design.md` (lines 1–1250)

Mode: REVIEW. Standards applied: Feature Specification Standard to the whole document, and the Derivation standard to "Mathematical basis". Nothing was executed; items marked *reviewer inference* depend on hand calculation, on code I could not run, or on my recollection of the public data sets.

**Overall:** not ready. One stated result (the sequence-count bound in R8) is false, the enforcement of the R3 hypothesis is unsound, and the 30-minute acceptance budget is contradicted by the document's own Monte Carlo sizes. The Proposition A framing is honest in most places, but the binding "fixed sentence" is wrong for two of the three coordinate kinds.

#### 1. Verdicts on R0–R10

| Stmt | Verdict | Note |
|---|---|---|
| R0 | True (repository) | Consistent with `theory.md` §2–6, §10. κ is the conditioning of h ↦ F̄, not of h ↦ t* (see F14). |
| R1 | True | Poisson-process representation, the Poisson count under pass-t and the Markov property all follow from Lemma 2.1 applied to F̄^k. |
| R2 | True | Indicators are independent Bernoulli(k/i); mean and variance are right. |
| R3 | True as stated; enforcement unsound | The hypothesis is a stopping rule, but the code checks a data condition (F2). "New" is generous for a one-line corollary of R1. |
| R4 | True | Given A′ and R6. |
| R5 | True | I checked the sketch: the quantile-derivative identity, the dispersive order and the reuse of Step 4 of Proposition B are valid for either sign of d. |
| R6 | True with changed wording | Step 3 must read "each given that it exceeds t" (two marginal residual laws), not "given that both exceed t". X₍ⱼ₎ is undefined with probability P(N < j), and the statement should say so. |
| R7 | True, conditional on N ≥ r + 1 | The excesses are an unordered i.i.d. Exp(a) sample. Cross-referenced wrongly from line 71. |
| R8 | Bound on N true; sequence bound **false** | Counterexample in F1. |
| R9 | True (asymptotic) | But the comparison omits an estimator that the same design gives for free (F9). |
| R10 | Table true; general remark **false** | For (n, m) = (51, 50), H_tot = ψ(51) − ln 50 ≈ 0.00997 < 0.01. The radius is 0 and the conditioning probability is 1 (F6). |

#### 2. Quoted numbers against the check CSV

All quoted values in lines 66, 74, 142, 150–154, 164–165, 192–193, 199–203, 205, 214–217, 222, 230–234, 345, 1132, 1173 and 1178 match the CSV to the printed digits. Three exceptions:

- **Line 179:** "the largest downward step was 1.24 × 10⁻¹⁴" is the (3, 1) value. The largest over the eight pairs is 1.377 × 10⁻¹⁴, for (2, 6).
- **Line 205:** the ECOMOR mean 2.969 against 3 is about 2.6 Monte Carlo standard errors away (SE ≈ √(3/20000) ≈ 0.012), yet it is marked OK with no stated tolerance.
- **Line 7:** "within the stated tolerances", but no tolerance is stated anywhere in the document.

#### 3. Findings

##### Blocker

**F1. Blocker. Lines 71, 211, 215–217, 414, 804–808, 1067.**
- **What:** "The expected number of replicate sequences is at least N divided by that probability" is not a necessary condition. A test may also use whether each sequence's record exceeded t, which the conditioned-sample bound discards. The per-sequence divergence is d(F̄_n(t)‖F̄_m(t)) + F̄_n(t)·D_{n,m}(s), by the chain rule that is (4.6) in `theory.md`.
- **Counterexample, (n, m, s) = (2, 1, 5):** the document implies at least 222.7/0.0404 ≈ 5,500 sequences. The exceedance probabilities are 0.0404 and 0.0067, so the binary term alone is about 0.039 nats per sequence and the valid lower bound is about 66 sequences. About 400 sequences with a count threshold give both error rates near 0.01 (*reviewer inference*, Poisson approximation).
- **Second error:** the conditioning probability is Γ(n, s)/Γ(n) only under hypothesis n. Under m it is Γ(m, s)/Γ(m). For (2, 1, 1) the binding direction is D_{1,2}, where the probability is 0.368, not the quoted 0.7358.
- **Why it matters:** Table 4.2, `ReplicateBound.n_sequences` and reading A3 overstate the necessary effort by up to two orders of magnitude. It is also a framing failure: most of the information that distinguishes the indices is tail-probability information.
- **Fix:** state the per-sequence bound with the chain-rule divergence. Keep the conditioned-N bound only for the case where conditioned values are the sole data, and say so. Report both conditioning probabilities and round N up.

##### Major

**F2. Major. Lines 138, 158, 167, 502–505, 587–588, 607–611, 676, 683.**
- **What:** R3 needs the pass-t *stopping rule*. The code checks that each sequence *happened to pass* t, and `all_passed` defaults to `True`.
- **Counterexample:** k = 1, F̄(t) = 0.5, fixed length 2. Among sequences that passed, the mean count is 1/3 against s = 0.693.
- **Why it matters:** CUJ 3 invites the user to drop the offending sequence and rerun, which produces exactly this selection bias with an "exact" label.
- **Fix:** carry the stopping rule as a declared attribute of the design, with no default. Refuse sequences from `extract_k_records` on fixed-length data. Document that discarding non-passing sequences is invalid. Add the counterexample as a test.

**F3. Major. Lines 93, 401, 612, 85–91, 922.**
- **What:** the binding sentence "the measure is a function of F̄(t) alone" is wrong for two of the three kinds. For lower records it is F(t). For claims it is λF̄(t), so the measure depends on the claim rate too. It also omits "for fixed (n, m, k)".
- **Related:** `coord_from_exceedances` returns `prob = NaN`, so item 3 of the reporting rule cannot be met on the nonparametric claims route. "Exact, distribution-free" (line 401) holds only under a homogeneous Poisson count and sizes independent of N.
- **Fix:** one sentence per kind, selected by `Coordinate.kind` and linted per kind. State the Poisson and independence assumptions wherever "distribution-free" appears.

**F4. Major. Lines 66, 298, 319–325, 1034.**
- **What:** D(k ln T) is data-free only at the true t_T. At the estimated t̂_T, the measure is D(kΛ(t̂_T)), which is random. Table 2.3 prints the "data-free" value beside "s at t_T" with a bootstrap interval. Under the fitted model that s equals k ln T by construction, and the interval is for a data-chosen threshold, which N5 forbids.
- **Fix:** print D(k ln T) once as a constant with no interval. Separately report the bootstrap distribution of the true exceedance probability at t̂_T, labelled "threshold chosen from the data".

**F5. Major. Lines 418–423, 1028, 1062, 1101, 1111, 1216.**
- **What (*reviewer inference*):** the 30-minute and 2-minute budgets are not supported by an operation count, and the nested loops contradict them.
  - CS4 coverage of the parametric bootstrap costs 4000 × 999 ≈ 4 million MLE refits per configuration, over up to 36 configurations.
  - The CS2 power study costs 11 × 2000 × 3 × 9999 ≈ 6.6 × 10⁸ permutation evaluations.
  - Quick mode at one tenth still needs about 40,000 refits per configuration.
- **Why it matters:** the only cost estimate in the design (line 554) covers D̄ alone. M5 carries 30 of the 90 points and looks unachievable as specified.
- **Fix:** add a cost table per case (loops × unit cost). Use a double-bootstrap shortcut or a smaller B inside coverage loops. Cache permutation null distributions per (N, k), which is valid because the null is distribution-free. Set the budget from the table.

**F6. Major. Lines 226, 236, 1173.**
- **What:** "Residual laws of different indices become indistinguishable only where the conditioning event has almost no probability" and "below 0.021 for adjacent indices" are true only for the tabulated pairs. See the R10 counterexample above. Also H_tot(6, 5) ≈ 0.097 < 0.1, so ε = 0.1 in Table 4.1 gives radius 0 for some adjacent pairs.
- **Fix:** restrict the claim to pairs with H_tot > ε. Add a table row where H_tot ≤ ε and say what the radius means there.

**F7. Major. Lines 294, 313–314, 341–343, 728–734, 1033.**
- **What:** the gate has no decision rule. Twelve dependent one-sided tests per series (k ∈ {1, 2, 3}, upper and lower, forward and backward) are run with no level, no combination rule and no multiplicity control. `alternative="greater"` on backward counts cannot reject for an upward trend. The trend statistic is one-sided upward, so a downward trend passes (a regulated river, for example).
- **Why it matters:** "gate verdict" decides whether return levels are reported at all.
- **Fix:** define one pre-registered statistic per series (the two-sided Foster–Stuart trend statistic by permutation) and a level. Report the other counts as descriptive only.

**F8. Major. Lines 332, 390, 765, 783–785.**
- **What:** the values-only likelihood is exact only when the sequence stops at a record. Areas 2 and 3 apply it to fixed-length series, where the last record is not a stopping time, so it is misspecified. A three-parameter GEV is also fitted to about five records (R2). The call `fit_from_records(seq, "gev", k)` does not match the signature at line 765.
- **Fix:** for fixed-length series use the likelihood with record times, or drop the comparison. Reconcile the signature. State a minimum record count for a fit.

**F9. Major. Lines 246–250, 262–264, 281, 219–224.**
- **What:** design D4 is a strawman. Under pass-t with k = 1, the experimenter knows the number of fibres loaded per sequence, which is geometric. The inverse-binomial estimate from that count has Var(ln F̂) ≈ (1 − p)/R, against ln(1/p)/R for the record count. R9's ratio measures the cost of discarding a count the design necessarily collects.
- **Fix:** add the stopping-count estimator as a fifth design, or state that D4 assumes the count is unavailable and explain when that happens.

**F10. Major. Lines 357–360, 377, 380, 394–395, 738.**
- **What:** CS3 has no path for a failed Poisson gate. Area 2 specifies one; Area 3 does not, although R6 and the Garwood intervals depend on it. The Danish yearly counts trend upward, so failure is likely (*reviewer inference*, from recollection of the data).
- **Related:** published GPD fits at threshold 10 give a shape near 0.5 (*reviewer inference*). The payout standard deviation and the "Monte Carlo SE" are then infinite or unstable, and bootstrap refits with shape ≥ 1 have no mean.
- **Fix:** specify what CS3 reports when the gate fails. Report a finiteness check on the fitted shape and switch to quantile summaries when the shape is ≥ 0.5.

**F11. Major. Lines 107, 181, 638, 651–655, 1184.**
- **What:** "valid without monotonicity" is false. The minimum and maximum over 67 points can miss an interior extremum, so the interval can be too narrow. An infinite end point also has no geometric grid.
- **Why it matters:** the risk row at line 1135 relies on this claim. Practical risk is low, because R5 is true.
- **Fix:** write out the R5 proof (it holds), map end points, and delete the grid. Otherwise bound the image with a derivative bound from `D_past_prime`.

**F12. Major. Lines 471–473, 483, 896–898, 991, 1215.**
- **What:** three security gaps.
  - If the USGS key is sent as a query parameter, it lands in `source_url` in the committed manifest.
  - The first fetch is trust-on-first-use with no checksum.
  - Untrusted tarballs and `.rda` files are parsed with no stated path or size limits.
- **Fix:** send the key as a header only and redact URLs before writing them. Verify the CRAN `MD5sum` from `PACKAGES`. Read tar members in memory with a name allowlist and a size cap.

**F13. Major. Lines 1159–1209, 30–42.**
- **What:** every rejection reads "Rejected by author" with no linked discussion. H and I give "the user asked" as the reason, which is not a technical trade-off. Two alternatives are missing:
  - a small transform-and-design layer with one case study, given that the document itself says the measure adds nothing in three of four areas;
  - using existing packages for Kaplan–Meier, GEV and GPD fitting instead of re-implementing them in a KL library.
- **Why it matters:** `fitting`, `insurance` and `extremes` are unrelated to the measure, and each is a correctness liability.
- **Fix:** add both alternatives with cost and risk reasons. Link the delegation and the brainstorm reports.

##### Nit

**F14. Nit.**
- Line 75 and line 813: κ is the conditioning of F̄, not of t*; the threshold also needs the quantile density.
- Line 71: "R7" should be R8.
- Line 179: the 1.24 × 10⁻¹⁴ value (see section 2).
- Line 205: state the Monte Carlo SE and rerun with a second seed.
- Lines 215–217: N should be an integer.
- Lines 621–625 and 956: `--kind poisson --side past` has no orientation entry.
- Line 762: the `floc=0.0` default conflicts with the GEV case.

**F15. Nit, notation (standard §2).** Several symbols carry more than one meaning:
- N: sample size, claim count and Garwood count (line 608).
- n: record index and sample size in `TestResult` and `FittedModel`.
- r: treaty order, reversed hazard (line 175) and r-largest.
- μ: coordinate and GEV location (line 777).
- u: coordinate and GPD threshold (line 774).
- d: binary KL (line 132) and n − m (line 177, undefined there).
- λ: claim rate and hazard (line 783).
- N1–N5: limits (lines 79–83) and nice-to-have items (lines 1120–1123).

**F16. Nit, references (standard §6).**
- The original draft, the paper the toolkit exists for, is not in the list.
- Foster–Stuart, Garwood, Clopper–Pearson, Pinsker and arXiv:1905.05527 are used but not listed.
- The 1988 Samaniego–Whitaker paper appeared in *Naval Research Logistics*, not the *Quarterly*.
- Proposition E should cite the classical Poisson-process treatment of largest claims and state the difference.

**F17. Nit, scope and honesty.**
- **Thresholds "fixed now" (lines 245, 361, 1224):** t = 10, 20, 50 and the GPD threshold 10 are the literature's values for a much-analysed data set, and t = 1.3 appears to coincide with a rounded data value (*reviewer inference*). Say "taken from prior analyses", not "fixed before the data are seen".
- **Next-record probability (lines 297, 342):** it has no time horizon and equals 1 once the current record exceeds t. Say so, and report the L-year exceedance probability beside it.
- **Duplicate series (lines 304–305):** the Fort Collins gauge appears twice.
- **"Audit" (lines 417, 1068):** this is a numerical round trip.
- **Unused functions:** `spacing_test`, `nelson_aalen_from_record_values`, `coord_bootstrap` and `kvl_from_coord` have no case-study output.

#### 4. Is each use case framed honestly around Proposition A?

| Area | Verdict |
|---|---|
| 1 Reliability | Honest ("nothing statistical", line 283). Weakened by the D4 strawman (F9). |
| 2 Climate | Mostly honest. Table 2.3 blurs the data-free value with an estimate at a data-chosen threshold (F4). The next-record probability is presented as decision-relevant without a time scale (F17). |
| 3 Insurance | Partly. "Nothing else" is right, but the fixed sentence is false here because the measure depends on λ (F3). "Distribution-free" hides the Poisson assumption. The question "how distinguishable are two treaties' retentions" has no decision behind it, since the treaty order is contractual. For (5, 6) at t = 50 the conditioning event is very rare (*reviewer inference*). |
| 4 Design | Honest in intent. R8 overstates what the measure requires by ignoring tail-probability information (F1). The R10 remark is overgeneralised (F6). |

Sections A1–A5 and N1–N5 are otherwise accurate statements of Proposition A and its limits.

#### 5. Three most important fixes

1. **Correct R8 (F1).** Replace the sequence-count "necessary" bound with the chain-rule per-sequence bound, give both conditioning probabilities, and regenerate Table 4.2.
2. **Make the R3 safeguard enforce the design, not the data (F2),** and make the binding sentence and reporting rule correct for each coordinate kind (F3).
3. **Budget the Monte Carlo work (F5)** and specify the gate decision rule and the failed-gate path for CS2 and CS3 (F7, F10) before any implementation starts.

## Reviewer E (stage 7, structural, on version 1)

### Structural review: `docs/designs/applications_design.md` (lines 1–1250)

**Mode:** REVIEW. **Target Standard:** Feature Specification Standard. Rendering-dependent findings are marked *reviewer inference*, because no Markdown renderer was run.

#### Blueprint mapping

| Required area (Standard) | Target heading | Line | Status |
|---|---|---|---|
| Problem Statement | `## The Problem` | 30 | Present, under a different name |
| Goals & Non-Goals | `## Goals`, `## Non-Goals` | 95, 116 | Present |
| Proposed Architecture | `## Technical Plan (Architecture)` | 516 | Present |
| Alternatives Considered | `## Alternatives Considered` | 1159 | Present, but fails the Alternatives Rule (S1) |
| Risks & Mitigations | `## Risks and mitigations` | 1125 | Present, under a different name |

The hierarchy is one H1 (line 1) followed by H2 sections. H3 is used for areas, CUJs, layers, case studies and alternatives. No H1→H3 skip occurs, but there is one misnesting (S4).

---

#### Findings

##### S1: Every rejection is attributed to the maintainer without a link
- **Severity:** Blocker
- **Lines:** 1164, 1169, 1174, 1179, 1184, 1189, 1194, 1197, 1203, 1209
- **What is wrong:** All ten alternatives end with "Rejected by author." Line 3 identifies the author as the project maintainer. No issue, discussion or PR is linked.
- **Why it matters:** The Alternatives Rule explicitly forbids attributing a rejection to a maintainer without a link. The section fails the standard as written, even where the technical reasons are sound.
- **Fix:** Remove the "Rejected by author" attribution. Let each rejection stand on its stated trade-off, or link the decision record.

##### S2: Several rejection rationales give no concrete trade-off
- **Severity:** Major
- **Lines:** 1194 (G), 1198–1199 (H), 1203–1204 (I), 1208–1210 (J)
- **What is wrong:**
  - G's rejection restates the chosen option rather than weighing the stated con (toolchain cost) against the lost "complete support."
  - H and I rest on "the user asked for…", an unlinked request, not a technical or scope trade-off.
  - J is not a viable alternative at all, since the service is being retired. It belongs in Risks, which already covers it at line 1138.
- **Why it matters:** The standard requires rejection rationales to state concrete technical or scope trade-offs.
- **Fix:**
  - G: state what `rdata` cannot read, and that a failure is listed per data set (line 1141).
  - H: state the scope cost explicitly.
  - I: state the release-coupling trade-off measured against the contract test.
  - J: move it to Risks, or reframe it as "pin to legacy API" with the dated retirement as the cost.

##### S3: The central architectural decision has no evaluated alternatives
- **Severity:** Major
- **Lines:** 28, 63, 543–555 (the architecture); 1159–1210 (the alternatives)
- **What is wrong:** The defining design choice is unexamined. That choice is one estimation layer feeding one data-free transform layer, with a numpy/scipy-only core. The same is true of the interval methods (Clopper–Pearson, Garwood, percentile bootstrap against profile likelihood, which is deferred to N2 at line 1121). The listed alternatives cover framing, data handling and one interval detail (E), but not the architecture.
- **Why it matters:** The standard fails a specification that "proposes a single path" for its proposed architecture.
- **Fix:** Add at least one architectural alternative with its rejection reason. Examples:
  - a pandas-based core;
  - measures computed inside estimators;
  - bootstrap of H directly rather than the image of the coordinate interval.

##### S4: Misnested H3 sections under Open Questions
- **Severity:** Major
- **Lines:** 1228 (`### Additional Resources`), 1243 (`### Future Improvements`)
- **What is wrong:** Both are H3 children of `## Open Questions` (line 1219), but neither is part of it.
- **Why it matters:** The table of contents nests references and roadmap under open questions, so a reader scanning for unresolved items finds unrelated material.
- **Fix:** Promote both to H2.

##### S5: Duplicate scope sections that have already drifted apart
- **Severity:** Major
- **Lines:** 116–126 (`## Non-Goals`), 1149–1157 (`## Out of scope`)
- **What is wrong:** The two lists overlap heavily but are not identical:
  - "Out of scope" adds automatic GPD threshold and block-size choice (1157), lower-record measures in the core (1154), and survivor damage modelling (1155).
  - "Non-Goals" alone carries the library-unchanged rule (119) and the ban on H as a goodness-of-fit statistic, pricing quantity or return-level estimator (120).
- **Why it matters:** Two sources of truth for scope. The acceptance and review step ("drift report", line 1114) has no single list to check against.
- **Fix:** Merge into one `## Non-Goals` section and delete `## Out of scope`, or replace it with a one-line pointer.

##### S6: Broken table header in R10 (radius table)
- **Severity:** Major (*reviewer inference*, rendering not run)
- **Lines:** 228
- **What is wrong:** The header cell `|n − m|/√(2ε)` contains literal pipe characters. That yields 7 header cells against 5 delimiter cells (line 229). Under GFM a header/delimiter count mismatch means the block does not render as a table.
- **Why it matters:** The table is the quantitative basis for dropping the pooling rule (line 236) and for Alternative C (line 1173). Readers would see raw text.
- **Fix:** Escape the pipes (`\|n − m\|/√(2ε)`) or write `abs(n − m)/√(2ε)`.

##### S7: Wrong internal cross-reference, R7 instead of R8
- **Severity:** Major
- **Lines:** 71
- **What is wrong:** A3's third reading cites "§'Mathematical basis', R7" for the necessary number of observations. R7 (line 205) is the ECOMOR oracle; the data-processing sample-size bound is R8 (line 207).
- **Why it matters:** The binding "what the measure adds" section points readers to the wrong result.
- **Fix:** Change R7 to R8.

##### S8: The lint specification and acceptance criterion M6 disagree
- **Severity:** Major
- **Lines:** 921–925 (`lint` checks), 1112 (M6), 79 (N1), 1053 and 1057 (CS3 `matched_tails`)
- **What is wrong:**
  - M6 says `lint` verifies the "matched-parents panel", but the `lint` specification at 921–925 has no such check.
  - CS3 names its panel `matched_tails`, so a name-based check would fail CS3.
  - The lint heading "What it cannot do" (922) does not match the binding section's vocabulary, "What the measure does not add" (line 78).
- **Why it matters:** M6 carries 5 points and cannot be verified against the specified behaviour.
- **Fix:**
  - Add the matched-panel check to the `lint` bullet list, with an accepted-name list (`matched_parents`, `matched_tails`).
  - Align the heading vocabulary across 78, 913 and 922.

##### S9: Use-case areas do not follow a symmetric template
- **Severity:** Major
- **Lines:** 242–289 (Area 1), 291–352 (Area 2), 354–408 (Area 3), 410–450 (Area 4)
- **What is wrong:**
  - Areas 1–3 share the sub-sections Questions, Inputs, Computation, Estimation table, Uncertainty, Outputs, Decision supported, What the measure adds here, and Caveats.
  - Area 4 omits "What the measure adds here" and "Caveats".
  - Area 4 replaces the Estimation table with a one-line "Estimation." paragraph (441).
  - All sub-sections are bold pseudo-headings, so none appear in the table of contents.
- **Why it matters:** Line 28 promises that every case leads with a fixed statement of what the measure adds and cannot do. Area 4 breaks that promise, and the pseudo-headings defeat navigation in a 1250-line document.
- **Fix:**
  - Add the two missing blocks to Area 4. Caveats could include synthetic-only truth and Monte Carlo error.
  - Convert the bold labels to H4 headings, consistently across all four areas.

##### S10: Load-bearing external claims are uncited
- **Severity:** Major
- **Lines:** 466, 856, 1138, 1208, 1241
- **What is wrong:**
  - "USGS notices" is cited without a URL or date, and the retirement window is inconsistent: "by February 2027" (466) against "between November 2026 and February 2027" (1208).
  - `arXiv:1905.05527` (856) is an unlinked bare identifier.
  - The document contains no Markdown links at all. Every repository reference is inline code only (for example lines 6, 13, 1230).
- **Why it matters:** The access design and Alternative J rest on the retirement claim. A fresh reader cannot verify it.
- **Fix:**
  - Link the USGS notice with its date, and reconcile the two dates.
  - Link the arXiv paper.
  - Convert repository paths in "Additional Resources" to relative links.

##### S11: Lazy continuation line merges into the last bullet
- **Severity:** Nit (*reviewer inference*)
- **Lines:** 101–102
- **What is wrong:** "The library outside `apps/` is not changed." is indented 3 spaces, less than the nested bullet's content column. CommonMark will render it as a continuation of "a command line."
- **Fix:** Indent it to align with the item text of Goal 1, preceded by a blank line, or make it its own bullet.

##### S12: Signatures in `python` blocks are not valid Python
- **Severity:** Nit
- **Lines:** 586–595, 637–646, 678–687, 712–723, 762–767, 815–824, 841–851, 861–865, 886–891, 907–918
- **What is wrong:** The `def … -> T` lines have no trailing `:`/`...`. Line 842 also has an indented comment under a bodiless `def`.
- **Fix:** Append `: ...` to each signature, or tag the blocks as `text` or pseudo-code.

##### S13: Heading names and capitalisation are inconsistent
- **Severity:** Nit
- **Lines:**
  - Sentence case: 30, 44, 128, 238, 452, 1006, 1099, 1125, 1149.
  - Title case: 1159, 1213, 1219, 486.
  - Section references that do not match their headings exactly: 58 and 71 cite §"Mathematical basis" (heading at 128 is "Mathematical basis used by the toolkit"); 114 cites §"Acceptance criteria" (heading at 1099); 240 cites §"Technical Plan" (heading at 516).
- **Fix:** Pick one case style. Use the exact heading text in every § reference. Consider renaming line 30 to "Problem Statement" and line 1125 to "Risks & Mitigations" to match the blueprint.

##### S14: Section order and separators are irregular
- **Severity:** Nit
- **Lines:** 1159 (Alternatives after Risks and Out of scope), 1211 (horizontal rule), 1213 (NFR after Alternatives)
- **What is wrong:** Non-Functional Requirements sits after a horizontal rule, as if it were an appendix. Yet it carries binding performance targets that duplicate M5 (1111).
- **Fix:** Move NFR next to Acceptance criteria, or next to Risks. Remove the separator at 1211.

##### S15: CLI placeholder in CUJ 2 does not match the grammar
- **Severity:** Nit
- **Lines:** 499 against 956
- **What is wrong:** CUJ 2 uses `--value U`, while the grammar uses `--value C`. `U` already denotes a gamma variable throughout the document.
- **Fix:** Use `C` in CUJ 2.

---

#### Three most important fixes
1. **S1 and S2:** Remove the unlinked "Rejected by author" attributions, and give G, H, I and J concrete trade-off rationales. Without this the document fails the Alternatives Rule outright.
2. **S3:** Add evaluated alternatives for the core architecture (the estimation/transform split and the interval methods), so that the proposed architecture is not a single unexamined path.
3. **S5, S4 and S8:** Restore single sources of truth.
   - Merge Non-Goals with Out of scope.
   - Promote Additional Resources and Future Improvements to H2.
   - Align the `lint` specification with M6 and the CS3 `matched_tails` naming.

## Reviewer F (stage 7, style, on version 1)

### Review of `applications_design.md`: residual-KL toolkit and case studies

The mathematical core holds up on re-derivation. This covers Proposition E, the R1 and R2 record-process facts, R8 (the data-processing bound), R9 (efficiency), the R10 radius table, and the κ formulas for all three coordinate kinds. I also re-checked every table value I could against `applications_design_checks.csv`, and each one matches. Most problems are in the statistical protocol around the math: validity claims, undefined estimators, compute budgets, and acceptance logic. Items marked **[reviewer inference]** depend on code, data, or timings I could not run or see.

Each finding below gives its id, severity, lines, what is wrong, why it matters, and a fix.

#### Blocker

**E1. The M5 time limits cannot be met by CS2 and CS4 as specified. [reviewer inference, arithmetic only]**
- **Lines:** 1028, 1062, 1111, 1216, 314, 554.
- **What:** The CS2 power study uses 11 slopes × 3 values of k × 2000 series, each with a B = 9999 permutation test. That is 6.6 × 10⁸ permuted series. At an optimistic 10 µs each, this is about 110 minutes against the 30-minute limit.
  - Quick mode (200 series, B = 999) is 6.6 × 10⁶ permutations, which is over a minute at 10 µs and several minutes at a more realistic 50 µs, against the 2-minute limit.
  - CS4 (line 1062) fixes 4000 coverage repetitions but gives no B for the "parametric bootstrap" route in Q4.4 (line 423). With B = 999 that is 4 × 10⁶ refits per configuration. At about 5 ms per Weibull maximum-likelihood fit, that is more than 5 hours per configuration.
  - Line 554 budgets only one bootstrap of one D̄ value (8 s). It does not cover the 65-point `interval_image` grid (line 638), which costs 67 D̄ evaluations per repetition in the centred regime at 1–8 ms each.
  - The CS3 premium bootstrap (B = 999 × 200 000 periods × 3 threshold models) is plausible but unestimated.
- **Why it matters:** Criterion M5 carries 30 of the 90 points and has a hard time limit.
- **Fix:**
  - The record statistics are rank-based, so under continuity their null depends only on (N, k). Precompute one null table per (N, k) and use it for every series and every jittering. Permute only when ties are present.
  - Give CS4 an explicit B and repetition count for bootstrap coverage (for example B = 199 and 1000 repetitions, vectorised for closed-form families).
  - Use end-point mapping in the coverage studies, with one separate test that the grid and end-point results agree.
  - Put a measured per-call cost table in the design before fixing the parameters.

#### Major

**E2. R7 states a false fact; the conclusion is right.**
- **Lines:** 205, 1090.
- **What:** "The r largest claims minus the (r+1)th are i.i.d. Exp(a)." They are the order statistics of r i.i.d. Exp(a) variables, so they are ordered and dependent. The payout is Gamma(r, a) because the sum of order statistics equals the sum of the variables.
- **Why:** The statement is the stated basis of a test oracle.
- **Fix:** Write "given X₍ᵣ₊₁₎, the excesses are the order statistics of r i.i.d. Exp(a); their sum is Gamma(r, a)." Also state that the oracle holds only on N ≥ r+1, and that `test_insurance.py` must condition on that event.

**E3. N4 claims a serial-dependence test that the API does not contain.**
- **Lines:** 82, 706–721, 1130.
- **What:** N4 says the toolkit "tests for the first three" breakers (trends, serial dependence, ties). `checks.py` has tie, count, trend, dispersion and spacing tests, but nothing for serial dependence. The record-count tests have little power against serial dependence.
- **Why:** Serial dependence is the main threat to the exact statements in the climate and insurance cases. Fire-event clustering is named at line 406.
- **Fix:** Either add a rank-based serial-dependence gate (a runs test or a rank autocorrelation test with a permutation null) to `checks.py` and Table 2.2, or change N4 to "tests for trends and ties; serial dependence is labelled, not tested."

**E4. No pre-specified gate verdict.**
- **Lines:** 294, 341–343, 1033, 1133.
- **What:** Table 2.2 reports record-count tests for 3 values of k × upper/lower × forward/backward, plus a trend test and a jitter range. The text never says how these become "gate passes" or "gate fails". Yet the verdict decides whether return levels are reported (lines 341–343).
- **Why:** These tests are strongly correlated across k and have low power (about 5 records per 100 values, line 156). Without a rule the verdict is a free choice after seeing the data.
- **Fix:** Name one primary statistic (the permutation trend test at k = 1). Fix α, say whether the other tests are descriptive, and say how the jitter range enters (for example "fail if the median jittered p < α"). Report "not rejected" for a pass, as line 1133 already requires.

**E5. A data-chosen return level is paired with an "exact" coordinate, and "s at t_T" is tautological.**
- **Lines:** 298, 320–324, 1033, 83, 1134.
- **What:**
  - `coord_from_sample` is used "exactly" at t_T. If t_T comes from the data or the fitted GEV, the Clopper–Pearson coverage statement is lost. N5 itself requires t fixed before the data are seen.
  - At an empirical t_T the point estimate is exactly 1/T by construction.
  - Table 2.3 lists "s at t_T". By definition this equals k ln T, so the entry is either vacuous or, under bootstrap refits at the fixed point estimate t̂_T, a different quantity (the tail probability at that fixed level).
- **Why:** This contradicts the document's own "H(t_T) needs no data" statement (line 298).
- **Fix:** Use exact intervals only at thresholds fixed before the data are fetched, for example physical thresholds listed in the case module. For t_T, report the bootstrap interval of the level, and define any "s at t̂_T" explicitly as the bootstrap distribution of s(t̂_T). Label t_T "chosen from the data", as line 1134 requires for data-driven thresholds.

**E6. "Valid without monotonicity" is overstated for `interval_image`.**
- **Lines:** 181, 654, 1135, 1184.
- **What:** A grid maximum and minimum is an inner approximation for a non-monotone function. An interior extremum between grid points can be missed, so the claim holds only up to grid resolution. The "extremes at the end points" test checks the monotone case only.
- **Why:** The coverage guarantee behind lines 1135 and 1184 is the reason B′ is not needed for correctness.
- **Fix:** State the claim as "valid up to grid resolution". Make it rigorous by checking the sign of `D_past_prime` on the grid, or by adding a Lipschitz margin. Alternatively, say plainly that the interval relies on the numerical monotonicity evidence of R5 until the proof is reviewed.

**E7. The R8 sequence count is asymmetric and assumes s is known.**
- **Lines:** 211, 807–809, 71.
- **What:**
  - `n_sequences = n_conditioned / P(U_n > s)` uses only the index-n conditioning probability. Under the alternative (index m), a usable observation needs a sequence whose mth record exceeds t, with probability P(U_m > s).
  - The two probabilities can differ by an order of magnitude. At s = 5, (n, m) = (2, 1) gives 0.0404 against e⁻⁵ = 0.0067.
  - The bound also assumes s is known, that is, F and k are known.
- **Why:** The bound is presented as a design quantity, and it under-states sequences under the m-hypothesis.
- **Fix:** Report the expected sequences under each hypothesis (`cond_prob_n` and `cond_prob_m`, as `Radius` already does) and use the larger for planning. State "s known" beside the bound. Line 71 already admits the bound is rarely binding in practice, so also say whether the replicate bound can go.

**E8. CS1's design comparison has an undefined estimator and size mapping.**
- **Lines:** 277, 1013, 1019, 246–250.
- **What:**
  - The metric is "sd of ln F̂(t)". For D1 and D2 at N = 20, F̂(1.0) = 0 occurs with probability about 0.12–0.18, since F(1.0) ≈ 0.1. At N = 50 it is about 1–2%. Then ln F̂ = −∞ and the sd is undefined.
  - "Total size N" is given for all four designs, but D3 and D4 are parametrised by R sequences and have random cost. The mapping of N to R is unstated.
  - "Coverage of the design's interval" does not say which interval is meant for D3 and D4.
- **Why:** This is the case study's central output (Fig 1.2).
- **Fix:** Use a finite-sample metric such as RMSE of F̂ relative to F, or sd of ln F̂ conditional on a non-zero count with the zero-count rate reported alongside. Parametrise D3 and D4 by R and plot against realised mean cost. Name the interval per design: Clopper–Pearson (D1, D2), Greenwood on a log scale (D3), Garwood (D4).

**E9. `matched_parents` has no families for Figure 2.5.**
- **Lines:** 738, 744, 1040.
- **What:** Figure 2.5 needs "GEV, Gumbel and lognormal". The `matched_parents` family list is exponential, Weibull, lognormal, gamma, genpareto. "gev" appears in `FAMILIES` (line 744) but not in the list at line 738, and Gumbel is in neither.
- **Why:** M5 requires every listed figure.
- **Fix:** Add "gev" (shape fixed, scale and location solved to match the level) and "gumbel" to `matched_parents`. Gumbel is the GEV with ξ = 0.

**E10. The Poisson gate does not test what Proposition E and the Garwood intervals need.**
- **Lines:** 358, 719, 389, 393, 407.
- **What:** Q3.1 tests yearly counts of claims above 1 million. Proposition E and the Garwood interval for μ need Poisson counts above each retention t.
  - At t = 50 the mean is below one per year, so the χ²(Y−1) approximation of the dispersion test is poor (it needs mean counts of roughly 5 or more).
  - With 11 years the test also has little power against the clustering named at line 406.
- **Why:** The exact Garwood intervals and the premium bootstrap inherit any overdispersion silently.
- **Fix:** Apply the gate at each t, with an exact conditional test (a multinomial Monte Carlo). Add a year-block bootstrap or negative-binomial sensitivity run for μ and the premiums. Label the Garwood intervals "Poisson model" in the tables.

**E11. Figure CSVs would republish the raw GPL data.**
- **Lines:** 111, 1008, 1136, 454.
- **What:** Every figure is saved with a data CSV (Fig 1.1 ECDF points, record counts, mean-excess plots). Line 1136 says "results and derived statistics only are committed", but several plotted-data CSVs are sorted copies of the raw observations (the 63 strengths, the 2167 losses).
- **Why:** This works against the no-vendoring rule (Alternative F) and the licence mitigation.
- **Fix:** Either do not commit `results/apps/**/figures/*.csv` that carry per-observation values, or add a lint rule and a git-ignore for them. Say which files in `results/` are committed.

**E12. The acceptance logic is circular, and the proof review is not a gate.**
- **Lines:** 42, 1101–1114, 1111, 1135, 1222.
- **What:**
  - "About 90 % complete" is defined as passing items worth 90 of 100 points. That is a label, not a measurement.
  - M5 says a case scores "0 for that data set's sections", but there are no per-data-set weights, and CS2 has four data sets.
  - Line 1135 says proofs are reviewed before use, and Open Question 2 says CS3 needs R6 reviewed. M8 checks only a "drift report against this design", not proof correctness.
- **Fix:**
  - Rename the criterion to "all must-have items pass".
  - Give per-data-set weights for M5 (for example 7.5 divided by the data sets of that case).
  - Make "R6 proof reviewed" a precondition for CS3 scoring and "R5 reviewed or flagged" a precondition for the end-point shortcut.

**E13. The Secura table structure is unverified. [reviewer inference]**
- **Lines:** 368–369, 408, 464, 1045.
- **What:** The design assumes `ReIns::secura` has columns year and size. My recollection, which I could not check, is that the object holds claim sizes only. CS3's replication, the Secura thresholds and the "years only" period statistics all depend on a year column.
- **Fix:** Make the Secura sections conditional on the reader finding a year column. Otherwise run only marginal tail fits and exceedance counts, with no period statistics, and say so in the data card and report.

**E14. Ties are handled by jitter where a valid permutation null exists, and "exact" is misapplied.**
- **Lines:** 144, 313, 314, 731–735, 1131.
- **What:** R2 says ties invalidate the Poisson-binomial law, so the design reruns tests under 200 jitterings. But the permutation null of the same statistics is exact under exchangeability even with ties (with the strict rule), because it conditions on the observed values.
- **Fix:** Offer a permutation null as the primary p-value for tied data, and keep the jitter run as sensitivity. Also call the trend test's p-value a Monte Carlo randomisation p-value; "exact" at line 733 should read "randomisation-exact".

#### Nits (statistical and technical)

**E15. `s_of_t` behaviour: the risk row contradicts `api.md`.** Line 1142 says `s_of_t` raises `ValueError` when the fitted end point is below t. `api.md` says `s_of_t` returns inf at or above the upper end of the support, and the measures and `gamma_scale_point` raise. In a bootstrap, replicates with F̄(t) = 0 should map to s = ∞ (measure 0), not abort. State that mapping. The same lines should specify what happens when scipy refits fail to converge in some of the 999 replicates.

**E16. Wrong cross-reference at line 71.** The necessary sample size is R8, not R7 (R7 is the ECOMOR oracle).

**E17. Simulation checks have no stated tolerances, and one is borderline.** Line 7 says agreement is "within the stated tolerances", but the document states none for the simulations.
- R7's mean is 2.969 against 3 with 20 000 periods. The standard error is about 0.012, so the deviation is 2.6 SE. That may be chance, but a 1-in-100 deviation in one of about 14 checks deserves a second seed.
- Add z-scores to the CSV, and say where the script was run. Lines 456–457 report that all 7 sandbox starts failed, so the origin of the CSV is not stated.

**E18. A test is mis-specified.** Line 1087 requires the null rejection rate of `record_count_test` to be "within 3 MC SE of α". The test is discrete and conservative, so its achieved size is below α. Assert "rate ≤ α + 3 SE" and that the p-values are stochastically no smaller than uniform.

**E19. Layering contradiction and dead API.**
- Rule 3 (line 546) says `transforms` and `design` never take data. But `threshold_for_information` takes `sample` (line 819), and `np_test_size` and `efficiency_table` contain simulation.
- Several functions have no use case or case-study table: `spacing_test`, `kvl_from_coord`, `lower_past_kl`, `rlargest_by_year`. N2 (line 81) says goodness of fit uses gamma-scale spacings, but no case study applies them.
- M2 requires "every function". Cut the unused ones or add a use.

**E20. Wording and formula slips in the fitting section.**
- CUJ 3 and risk row 1132 call `fit_from_records` a "censored likelihood". Line 784 describes an exact form that ends at a record. State which, and whether the likelihood is conditional on the number of records. I believe record values are independent of record times for k = 1, but I cannot confirm it for k > 1.
- The r-largest log-likelihood at line 777 uses r. It should use r_y per year, because of the 1935 and 1922 cases handled at line 780.

**E21. Reporting rule item 3 cannot be satisfied for claims.** `coord_from_exceedances` leaves `prob` as NaN (line 612). Table 3.3 then cannot show "F̄(t) with its interval". Derive F̄(t) from the exceedance fraction among all claims, with its own Clopper–Pearson interval.

**E22. "New" status needs hedging.** R3, R5, R6 and R9 are labelled "new". The Poisson-process view of top order statistics and the Garwood interval for a Poisson count are close to classical. Write "not located in the literature checked" unless a search was done.

**E23. CUJ 1 overstates reproducibility.** "Byte for byte" holds only in the same environment (BLAS threading, scipy version). It should be limited to tables, in the same environment. `provenance.csv` itself carries timestamps and the commit.

**E24. The next-record probability has no time dimension.** The quantity (F̄(t_T)/F̄(x))^k at lines 297 and 322 gives the chance that the next k-record exceeds t_T. Record times are heavy-tailed, so this is not a per-year risk. The reader's decision is unclear; say what it supports, or drop it.

#### Style and calibration findings

For caveats, the recommended action is DROP, CALIBRATE or RELOCATE.

| Id | Sev. | Lines | Issue | Action |
|---|---|---|---|---|
| S1 | Nit | 38, 69 | "honest operational readings", "three honest readings" are subjective. Name the three readings instead. | CALIBRATE |
| S2 | Nit | 32 | "obvious applications do not survive Proposition A". State which applications and which of the seven reports found it. | CALIBRATE |
| S3 | Nit | 79, 1040 | "very different values" of a quantity. Give the expected ratio, or fill it from the CS output. | CALIBRATE |
| S4 | Nit | 283, 346, 401 | "Nothing statistical", "It adds nothing else", "Nothing else." Replace with the specific non-claim already stated in N1. | DROP |
| S5 | Nit | 156 | "a result to report, not a defect to hide" is rhetoric. The preceding sentence carries the fact. | DROP |
| S6 | Nit | 42 | "about 90 % of a complete system" is unmeasurable (see E12). | CALIBRATE |
| S7 | Nit | 7 | "Every number in this document comes from one of three sources." Design parameters (B, thresholds, seeds) and the "277 + 7 tests" count (line 1097) have no cited source. | CALIBRATE |
| S8 | Nit | 3 | "each choice with more than one defensible answer is listed". The GPD thresholds, k sets, B and the strict-tie rule are not. | CALIBRATE |
| S9 | Nit | 116–126, 1149–1157 | Non-Goals and Out of scope largely duplicate each other. Merge, or keep one and cross-reference. | DROP |
| S10 | Nit | 348–351, 405 | Caveat fragments with no reader decision: "Station moves and inhomogeneities", "River regulation", "Provisional USGS values", "Inflation adjustment". Say what the operator does: keep or drop provisional values (`approval_status` is already retained, line 481) and which inflation index applies. | RELOCATE to the data card or the step that filters. |
| S11 | Nit | 1161–1209 | "Rejected by author:" repeats ten times and adds no information. Delete the prefix and keep the reason. | DROP |

KEEP examples, which are backed by evidence: line 156 (the expected-count table), line 167 (the censored-count collapse), and line 1133 ("not rejected", never "confirmed").

#### Three most important fixes

1. **Make the compute budget real (E1).** Use rank-based null tables for the record statistics, give CS4's bootstrap coverage an explicit B and repetition count, and put measured per-call costs in the document before M5 timings are fixed.
2. **Fix the CS2 gate protocol (E3, E4, E5, E14).** Add a serial-dependence gate or drop the claim, pre-specify one primary gate statistic and α, use exact intervals only at pre-fixed thresholds, and use the randomisation null where ties exist.
3. **Fix the estimator definitions that make results undefined or overstated (E6, E7, E8, E10).**
   - Calibrate the `interval_image` claim.
   - Report sequence counts under both hypotheses.
   - Replace the undefined sd of ln F̂ with a finite-sample metric.
   - Apply the Poisson gate at each retention level.

## Reviewer G (stage 8, zoom out, on version 1.1)

### Zoom-Out re-review of `docs/designs/applications_design.md` v1.1

**Mode:** REVIEW. I had no tools, so I ran no code and no code search. Findings that depend on data values, scipy internals or run-time behaviour are marked *reviewer inference*.

**Context sufficiency:** passes. The objective and its motivation are stated at lines 89–118.

#### Status of first-round findings

**Resolved; not repeated here:**
- Reviewer A: Z1, Z2, Z3, Z4, Z6, Z7, Z8, Z12, Z15, Z16 (the intent; see N2 for the mechanism), Z17, Z18, Z19, Z20. Z13 is resolved, and the pooch question is recorded as Alternative I.
- Reviewer B: F1, F2, F3, F4, F5, F7, F9, and most of F10.

**Partly resolved or open; carried into the findings below:**
- Z5/F6: the replicate machinery is still a must-have (N4).
- Z9: the CS1 design grid is kept and enlarged (N3).
- Z14: the command line grew rather than shrank (N5).
- Z21/F10: the test-file count and the `SplicedGPD` attributes are still wrong, and the Secura level is still unchecked (N12, N15).

**Checked by hand, no error found:**
- R8: row (2, 1, 1) and the binary-KL constants 2.650, 1.342 and 4.503.
- R9: the variance ratios.
- R10: P(U₂ > 5.802) = 0.0205, H_tot(51, 50) = 0.009967, and H_tot(5, 6) and H_tot(6, 5).
- R3: the guard value 1/3.
- R6: the truncated mean 0.6078.
- Corollary C: κ, and κ_t.
- R5: every step of the proof, including the Beta(n, 1) limit.

---

#### Findings

##### N1. A coordinate cannot know which reporting template applies
- **Severity:** Major (new in v1.1)
- **Lines:** 1022, 1036–1047, 1105, 1126, 1433
- **What is wrong:**
  - `Coordinate.template` is supposed to be "F" (threshold fixed in advance) or "D" (threshold chosen from the data), and `MeasureEstimate` copies it.
  - No `coord_*` signature takes the threshold's origin. `coord_from_sample(x, t, …)` cannot tell whether t = 1.3 was fixed in advance or was a fitted t̂_T.
  - The template is therefore either defaulted or guessed.
  - The same label is also passed separately to `Report.table(path, caption, template)`, so the fact is stored in two places.
- **Why it matters:** The Template F/D distinction is the design's main safeguard against presenting data-chosen thresholds as exact. A default of "F" silently mislabels Template D rows, which is the failure the rule exists to prevent.
- **Fix:** Remove `template` from `Coordinate` and `MeasureEstimate`. Keep it only where the caller knows it: the table or report call, with no default. Alternatively, add a required `threshold_source` argument, with no default, to every `coord_*` function. Do one, not both.

##### N2. `RawGuard` matches values, which will reject legitimate tables and miss real leaks
- **Severity:** Major (new; *reviewer inference* on the data values)
- **Lines:** 860, 1419–1426, 1444–1446
- **What is wrong:**
  - The guard raises if more than 5 % of a column's values equal an observation exactly. Many legitimate columns will trip it:
    - Fixed thresholds equal data values. The document says the glass strengths have two decimals and repeat (line 506); I recall 1.30 among them, which would make CS1's t = 1.3 column 100 % "raw". Venice levels of 140 and 160 cm are integers in an integer-cm series.
    - Year columns in Tables 2.1 and 3.1 equal the loaded `year` columns of Fort Collins and Secura.
  - It also has false negatives. Observations that have been sorted, rescaled (inches to mm) or rounded pass unchecked.
- **Why it matters:** This is a bespoke heuristic sitting on the path of every committed output. Its failure in either direction is silent until a case study runs.
- **Fix:** Enforce the rule structurally instead:
  - `save_figure` and `write_table` accept a declared set of label and parameter columns, which are exempt.
  - The guard checks only the remaining value columns, and only those with at least about N/4 rows.
  - Keep the `test_report.py` check that a column of observations is refused.

##### N3. The CS1 design study answers a question the design already answers analytically, and T5 is defined badly
- **Severity:** Major (carried over from Z9 and made worse)
- **Lines:** 441–446, 460–465, 490–497, 1585, 1588, 1685–1686
- **What is wrong:**
  - Lines 490–497 state the result in advance, from R1 and R9. The simulation only confirms it.
  - The largest CS1 cost item, 20 000 record-likelihood fits (400 s), feeds only one RMSE column. T3's interval is Greenwood.
  - T5 uses only L_j, the number of fibres loaded until the first break below t. That statistic can be collected by proof-testing each fibre at t under inverse sampling, which destroys 1 fibre per sequence, not 1 + u.
  - So "at equal fibres destroyed, T2 is better by about 1 + u" (line 494) is an artefact of running T5 under the record-breaking protocol.
- **Why it matters:** This is simulation machinery, an extra estimator path and the largest share of the CS1 budget, spent on a comparison whose answer is known and partly an artefact of the setup.
- **Fix:**
  - Replace the grid with an analytic R9 table and one seeded simulation check per design at a single size.
  - Redefine T5 as an inverse-sampling proof test, or drop it as a variant of T2.
  - Remove the parametric T3 fits from the grid.

##### N4. The replicate-bound machinery is still a must-have
- **Severity:** Major (carried over from Z5 and F6; partly resolved)
- **Lines:** 150, 216–218, 378–396, 658, 1237–1249, 1266, 1504, 1659, 1747
- **What is wrong:**
  - The correctness problems are fixed: both directions are now handled and "s known" is stated.
  - The scope problem is not. Line 150 says the question arises only when the record index is uncertain.
  - Only `np_test_size` moved to optional item O3. `replicates_lower_bound`, `ReplicateBound`, Table 4.2, `design replicates`, CUJ 4 and part of M2 remain mandatory.
- **Why it matters:** Must-have points are spent on a use case the document itself calls marginal.
- **Fix:** Move all of R8's code, its table and its command into O3, together with `np_test_size`. Keep R8 as a theory note in `docs/theory.md` §11.

##### N5. The command line grew instead of shrinking
- **Severity:** Major (carried over from Z14)
- **Lines:** 795–797, 1492–1511, 1749
- **What is wrong:**
  - There are 17 commands, worth 10 points (M4).
  - `measure --value … --ci …` duplicates `coord … --measure N M`.
  - It also cannot fill the "method" field that Template F requires (line 174), because the user types only numbers.
  - `check gate`, `check records` and four of the six `design` subcommands serve no CUJ beyond CUJ 4's examples.
- **Why it matters:** Each command is a surface to test (`test_cli.py`) and to document (M8), and adds no capability the Python API lacks.
- **Fix:**
  - Keep `data`, `case`, `report lint`, `coord` (with `--measure`), and `design radius` and `design threshold`.
  - Delete `measure`.
  - Show the rest as Python snippets in `docs/apps.md`.

##### N6. Two specified generalities have no consumer
- **Severity:** Major (YAGNI; partly new)
- **Lines:** 1084–1087, 1107–1112, 1501–1502, 988–992, 1725
- **What is wrong:**
  - **The past side.** `side="past"` runs through `ORIENTATION`, `measure_value`, `conditioning_probability`, `inversion_condition` and the `--side` option. No case study, table or CUJ uses a past measure, and the conditioning probability for the past side is never defined.
  - **The values-only record likelihood.** `fit_from_records(use_times=False)` has no consumer. T4 uses the Poisson count, and CS2 and T3 use `use_times=True`. It exists only for its own test.
- **Why it matters:** These are code paths and tests built for speculative needs.
- **Fix:** Delete both paths. Add them when a case needs them.

##### N7. Two treaty index conventions for the same measure
- **Severity:** Nit (new)
- **Lines:** 619, 1109, 1115, 1134
- **What is wrong:**
  - `retention_kl(r1, r2, mu)` adds 1 to the treaty orders internally. `measure_from_coord(coord, n, m)` on a poisson coordinate expects the order-statistic ranks.
  - Area 3 says `retention_kl` gives "end-point intervals", but it takes plain numbers and returns no interval, conditioning probability or fixed sentence.
- **Why it matters:** The two entry points invite an off-by-one error, and the one that CS3 is said to call cannot produce a Template F row.
- **Fix:** Keep one entry point. Make it `measure_from_coord`, with the poisson kind taking treaty orders, and delete `retention_kl`, or make `retention_kl` a one-line wrapper documented as such.

##### N8. The two-sided radius default contradicts the table and the test
- **Severity:** Nit (new)
- **Lines:** 405, 418–419, 1265, 1281, 1726, 814
- **What is wrong:**
  - The default is `two_sided=True`, and two-sided is the larger of the two directions. For pair (6, 5) at ε = 0.1 that is the (5, 6) radius, 1.001, not 0.
  - Yet the R10 table row and `test_design.py` expect "radius 0 for (6, 5) at ε = 0.1".
  - Separately, the H_tot cell for (6, 1) is "—". By my arithmetic it is −ln 120 + 5ψ(6) ≈ 3.743.
- **Fix:** Label the R10 rows "one-sided" and call the test with `two_sided=False`, or change the expected value to 1.001. Fill in the missing H_tot.

##### N9. Within-day orderings are wasted on G1, and G2's null is specified twice
- **Severity:** Nit (new)
- **Lines:** 435, 590, 1186, 1189, 1696
- **What is wrong:**
  - Kendall's τ-b between claim size and date does not depend on the order within a day, so 200 orderings of G1 are pointless. Only G2 depends on the order.
  - Line 435 says G2 uses `scipy.stats.spearmanr`. Line 1186 says G2 uses permutation-estimated moments.
- **Fix:** Randomise the within-day order for G2 only. Keep the null of line 1186, because `spearmanr`'s p-value assumes independent pairs, and lag-1 pairs overlap.

##### N10. The power-study slope grid saturates
- **Severity:** Nit (new; *reviewer inference*, back-of-envelope)
- **Lines:** 1601–1605, 1617
- **What is wrong:** With N = 100, a slope of 0.01 SD per year is already 1 SD over the series. My estimate puts Mann–Kendall power near 0.75 at 0.01 and near 1 from 0.02 upward. Four of the five non-zero steps then show nothing for G1.
- **Fix:** Use slopes from 0 to 0.02 SD per year.

##### N11. Fort Collins precipitation is analysed twice, with slightly different thresholds
- **Severity:** Nit (new)
- **Lines:** 529, 721, 751, 1797
- **What is wrong:**
  - The required CRAN `Fort` series, the optional GHCN USC00053005 PRCP series and a spliced extension are probably the same gauge.
  - Their fixed levels differ: 2.0 and 3.0 in (50.8 and 76.2 mm) against 50 and 75 mm.
- **Why it matters:** Near-duplicate results with near-equal but unequal thresholds will confuse readers. The splice adds logic and a risk row.
- **Fix:** Drop GHCN Fort Collins PRCP and the splice; keep its TMAX if wanted. Alternatively, use identical thresholds in both units.

##### N12. A Secura retention level may lie above every claim
- **Severity:** Nit (carried over from Z21; *reviewer inference*)
- **Lines:** 725, 1637
- **What is wrong:** As I recall, the largest Secura claim is below 8 million EUR. At t = 10 million EUR the count would then be 0, μ̂ = 0, and the measure row would be conditioned on an event of probability 0.
- **Fix:** State the rule now, before fetch: a level with no exceedances prints "no exceedances" and no measure row.

##### N13. The hand-built Weibull profile fit may duplicate scipy
- **Severity:** Nit (*reviewer inference* on recent scipy versions)
- **Lines:** 965, 1725
- **What is wrong:** Recent scipy versions may already override `weibull_min.fit` with a profile-score solver when the location is fixed. The design's own test compares the hand-built fit against that scipy call.
- **Fix:** In P1.0, time `weibull_min.fit(floc=0)`. Write the `brentq` version only if scipy's fit is too slow.

##### N14. The technical plan drops to code level
- **Severity:** Nit
- **Lines:** 910, 984, 1315, 1331, 1409, 1420, 1444
- **What is wrong:** The plan fixes implementation details such as:
  - block size 4096, and 50 000-period chunks of 4.4 MB;
  - Nelder–Mead followed by L-BFGS-B, with a 10¹⁰ penalty;
  - 200 dpi and `%.6g`;
  - `tarfile`/`extractfile` call names and LF line endings.
- **Why it matters:** These details will drift from the code. The plan already needs a documents-against-code drift report (M8, P5).
- **Fix:** Keep the signatures, the data flow and the safety rules here. Move the constants and algorithm choices to docstrings and `docs/api_apps.md`.

##### N15. Bookkeeping slips
- **Severity:** Nit
- **Items:**
  - **Test-file count, still unfixed.** Line 1986 says 14 test files; the table at lines 1718–1732 lists 13.
  - **`SplicedGPD` attributes, still unfixed.** Lines 946–953 omit `name`, `lower`, `upper` and `density_shape`, which `docs/api.md` ("Adding a parent") requires.
  - **Overview claim.** Line 30 says "all statistics … happen in one estimation step". Gates, fits, return levels and premiums are also statistics. It should say that every *measure* is a transform of one estimated coordinate.
  - **Premium simulation count.** Line 1695 counts the 200 000-period point estimate once, but there are two portfolios. The correct total is about 92 M values, not 89.8 M, which is negligible.
  - **Premium API granularity.** `ecomor_premium` takes a single r (line 1316), but the cost row assumes one shared simulation for r = 1–10 and both treaties. Have it take `r_max` and return all orders and both treaties from one simulation.

---

#### Three most important fixes

1. **N1:** Make the Template F/D label come from the caller, never from a coordinate default, and store it in one place.
2. **N2:** Replace `RawGuard`'s value matching with declared exempt columns plus a length threshold. As specified, it will reject the threshold and year columns of real tables.
3. **N3, N4 and N5:** Cut the remaining scope. Reduce the CS1 design grid to the analytic R9 table plus single checks, and redefine or drop T5. Move the R8 replicate machinery to optional. Delete the `measure` command and trim the command line to the commands the journeys use.

## Reviewer H (stage 9, implementation readiness, on version 1.1)

### Implementation Readiness Review: `docs/designs/applications_design.md` v1.1, lines 824–2027

**Mode:** REVIEW

**Re-review status:** No first-round reports were attached, so I cannot check which version-1 findings were resolved. Every finding below is assessed against v1.1 as written. Some may repeat first-round points I could not see.

**Basis:** Findings rest on the target text and the attached library sources (`__init__.py`, `parents.py`, `characterization.py`, `estimation.py`, `cli.py`, `pyproject.toml`, `docs/api.md`). Findings marked "reviewer inference" rest on hand arithmetic or on library and third-party behaviour that I could not execute.

---

##### IR-01
- **Severity:** Major
- **Affected scope:** Lines 1229, 1281 (`indistinguishability_radius`), 1265 (`two_sided=True` default), 1658 (Table 4.1), 1726 (`test_design.py`: "radius 0 for (6, 5) at ε = 0.1").
- **What is wrong:** The stated rule and the stated test contradict each other.
  - The rule sets s_eps = 0 only when max(H_tot(n,m), H_tot(m,n)) ≤ ε, and the default is two-sided.
  - By hand: H_tot(6,5) = −ln 5 + ψ(6) ≈ 0.0967, and H_tot(5,6) = ln 5 − ψ(5) ≈ 0.1033. (Reviewer inference.)
  - At ε = 0.1 the two-sided radius for (6,5) is therefore positive, not 0. The test expects 0.
  - Line 1281 also says "otherwise s_eps = invert_D(n, m, eps); when two-sided, the larger of the two directions". In a mixed case, the direction with H_tot ≤ ε would call `invert_D` with h > H_tot. The library raises `ValueError` for that unless h is within 1e-10 relative of H_tot.
- **Why it matters:** The implementer must choose between the default sidedness and the per-direction rule, and the specified test fails under the specified behaviour. Table 4.1 lists (6,5) and (5,6) as separate rows, which suggests the intended table is one-sided.
- **Fix:**
  - Define the radius per direction: s_dir = 0 if H_tot,dir ≤ ε, else `invert_D(dir, ε)`. The two-sided value is the maximum over directions.
  - State which sidedness Table 4.1 and the test use.
  - Correct the (6,5) test expectation, or make it one-sided D_{6,5}.

##### IR-02
- **Severity:** Major
- **Affected scope:** Lines 946–953, 972 (`SplicedGPD` body), 1725 ("continuous and strictly decreasing").
- **What is wrong:** The body definition is internally inconsistent.
  1. Line 972 says F̄ = 1 at the smallest observation. But `log_sf_knots` (line 952) is "ln of the empirical survival fraction at each knot", which at the smallest knot is ln((N−1)/N) under the usual #{x > knot}/N.
  2. Under that convention, the largest knot below u has empirical F̄ = #{x > knot_last}/N. When no observation equals u, this equals `p_above`.
  3. With ln F̄ linear from knot_last to u and continuity at u, F̄ is then flat on [knot_last, u].
  4. A flat segment contradicts the "strictly decreasing" test and makes `_cumhaz_inv` ill-defined there.
- **Why it matters:** The implementer must invent the survival convention at the knots. The CS3 parent, its sampler and the bootstrap all depend on that choice.
- **Fix:** State the exact knot values and interpolation. For example, use plotting positions F̄(x_(i)) = (N − i + 1)/(N + 1), or use #{x ≥ knot}/N with ln F̄(min x) = 0 imposed. Show that the sequence is strictly decreasing into u. Specify `_pdf` and `_log_cdf` on the body.

##### IR-03
- **Severity:** Major
- **Affected scope:** Lines 933–934 (`FittedModel.refit`/`sample` typed `Any`), 968, 976, 986, 1072.
- **What is wrong:** The data shape that `sample` returns and `refit` accepts is not specified for each method.
  - "mle": an array of N values.
  - "spliced-gpd" with periods: a (sizes, periods) pair?
  - "mle-rlargest": a ragged per-year list, plus years when `trend=True`?
  - "mle-records": a list of `RecordSequence`?
- **Why it matters:** `coord_from_fit` (and therefore every parametric bootstrap in CS1–CS4) calls `model.refit(model.sample(rng))`. Without a fixed contract each fitter invents its own shape, and the generic bootstrap cannot be tested.
- **Fix:** Add a table giving, for each `method`, the exact Python type of the `sample` output and the `refit` input. Examples: `np.ndarray` shape (N,); `tuple[np.ndarray, np.ndarray]`; `list[np.ndarray]` plus `np.ndarray` of years; `list[RecordSequence]`. Also state which fixed settings `refit` carries over: `threshold`, `floc`, `J`, `trend`, `use_times`, the stopping rule.

##### IR-04
- **Severity:** Major
- **Affected scope:** Lines 1612–1615 (Tables 2.4–2.7), 1585 (Table 1.3), 1637–1638 (Tables 3.3, 3.4), 1661 (Table 4.4), 1787.
- **What is wrong:** Several mandated outputs need computations for which no function, signature or method is specified:
  - **Table 2.7 "parameters with standard errors".** `FittedModel` has no covariance or SE field, and no method is named (observed information, Hessian from which optimiser, or bootstrap).
  - **Table 2.5 "bootstrap distribution of the true F̄ at t̂_T".** No function, and the definition is ambiguous: evaluate F̄ of the original fit at each replicate's t̂_T, or the reverse?
  - **Return-level and record-break-probability bootstrap intervals** (Tables 2.4, 2.5, 2.6 and Figure 2.3). No function exists; `coord_from_fit` covers coordinates only.
  - **Year-block bootstrap for μ** (Table 3.3, line 1787). No signature, block definition or B mapping.
  - **Bootstrap interval of the median premium and "threshold sensitivity"** (Table 3.4). Undefined.
  - **Design simulations T1–T5** (Table 1.3) and **"every interval route of Q4.4"** (Table 4.4). No core function and no list of routes or cells within this scope.
- **Why it matters:** These carry M5 (30 points). Under the Zero-Decision Rule the implementer would be designing statistical procedures in the case modules.
- **Fix:**
  - Add core functions with signatures, for example `bootstrap_fit(model, B, rng) -> list[FittedModel]`, `year_block_bootstrap(counts, periods, B, rng)`, and `return_level_interval(...)`.
  - Add an SE method on `FittedModel`.
  - Add an explicit list of the T1–T5 and Q4.4 routes, or cite exact line numbers where they are defined.

##### IR-05
- **Severity:** Major
- **Affected scope:** Lines 1044–1045, 1072 (`coord_from_fit` per (t, k)), 1316 (`ecomor_premium` per (r, treaty)), cost table lines 1684, 1688–1690, 1695.
- **What is wrong:** The API performs B fresh refits for each call. The tables need many (t, k) combinations, and the cost table counts one bootstrap per series. Examples:
  - **Table 2.4** needs several fixed levels × k = 1, 2, 3 per series. With 3 levels this is about 9 × 999 GEV fits per series, against 999 costed.
  - **Spacing test** (Table 2.3) runs per series *and k*; it is costed for 7 series only.
  - **Table 3.4** needs r = 1–10 × 2 treaties. Separate `ecomor_premium` calls multiply the 18 s line by 20.
- **Why it matters:** Either the implementer silently restructures the API to share replicates (a design decision), or the CS2 budget estimate is wrong by a multiple. CS2 is then near or over 1800 s at the assumed 0.03 s per GEV fit.
- **Fix:**
  - Specify replicate sharing. For example, `coord_from_fit` accepts precomputed `replicates: Sequence[FittedModel]`, and `ecomor_premium` returns all r ≤ r_max and both treaties from one `simulate_top_claims` draw.
  - Recompute the cost table rows under the specified structure.

##### IR-06
- **Severity:** Major
- **Affected scope:** Lines 1191–1194 (`record_count_test` exact null), 1166 (no `rng`/`B`), 1611 (Table 2.3 "exact two-sided p-values"), 1788 (risk mitigation "permutation nulls, which are exact with ties").
- **What is wrong:** `record_count_pmf` is the continuous-data Poisson-binomial law. CS2 series are rounded and tied (line 1610). Under ties with the strict rule, record indicators are no longer independent with probability k/i, so the "exact" p-value is not exact. The risk table claims tie handling by permutation, but this test has no permutation path and no `rng`.
- **Why it matters:** Table 2.3 would print p-values labelled exact that are not. The mitigation in line 1788 is untrue for this test.
- **Fix:**
  - Use a permutation null (with `rng`, `B` and `cache`) whenever `tie_summary` shows ties.
  - Alternatively, label the result "exact under continuity" and always add `tie_sensitivity`.
  - State the rule in the Behaviour section and in the Table 2.3 caption.

##### IR-07
- **Severity:** Major
- **Affected scope:** Lines 1158, 1181–1185 (`NullCache` keyed by (statistic, N, k), "untied data only"), 1161 (`time` argument).
- **What is wrong:** The null of Kendall's τ-b between x and `time` also depends on the tie pattern of `time`, not only on ties in x. Secura has tied years, N ≈ hundreds and is therefore under 500, so it takes the permutation path. A cache keyed only by (statistic, N, k) and gated only on untied x would reuse a null computed for untied times.
- **Why it matters:** This gives a wrong G1 p-value for any series with tied times. The implementer has to discover the condition.
- **Fix:** Cache only when both x and `time` are untied. Alternatively, include a hash of the time tie pattern in the key. State this in line 1181.

##### IR-08
- **Severity:** Major
- **Affected scope:** Lines 1175–1176, 1207–1217 (`matched_parents`), 1620 (Figure 2.5).
- **What is wrong:** "The free scale or location is solved." For ("gev", {"xi"}) and ("gumbel", {}), two parameters (location and scale) remain free and there is only one constraint, F̄(t) = p. The same applies to "genpareto" if its location is not fixed. The fixed parameter is not specified.
- **Why it matters:** The matched-parents panels are lint-required in every report, and Figure 2.5 uses GEV and Gumbel. The implementer must invent the second constraint.
- **Fix:** For each family, state which parameter is fixed and to what value. For example, GEV/Gumbel scale = 1 or the fitted scale with location solved; GPD location 0 with scale solved. Alternatively, add a second matching condition with its formula. Also state whether the caller passes μ or μ/ν as `p` for the poisson kind (line 1207 is ambiguous).

##### IR-09
- **Severity:** Major
- **Affected scope:** Lines 1267–1268, 1284–1288 (`threshold_for_information(kind=...)`).
- **What is wrong:** `kind="lower"` is accepted, but s* is always `invert_D(...)`. Under `ORIENTATION`, a lower *residual* measure is D̄, which needs a D̄ inverse. The library has no `invert_D_past` in the attached `characterization.py`. The `side` parameter is missing. `kappa_t(κ, t*, parent)` on line 1286 omits `kind`, so the lower case falls to the upper default.
- **Why it matters:** The implementer must decide whether lower means "past" (a D row), or must write a D̄ inverter. Writing one breaks Rule 4 on line 854.
- **Fix:**
  - Either restrict `kind` to the D rows (upper residual, lower past) and add `side`,
  - or specify a D̄ inversion (brentq on `D_past` with a stated bracket) and amend Rule 4.
  - Pass `kind` to `kappa_t`.

##### IR-10
- **Severity:** Major
- **Affected scope:** Lines 1428–1439 (`Report`, `lint(report_dir)`), 1447–1456.
- **What is wrong:** `lint` reads `report.md` files from disk. The checks depend on information held only in the `Report` object:
  - `kinds` (which fixed sentences are required);
  - which tables are "measure tables" and their template label;
  - which text is a "gate verdict";
  - whether the run was synthetic.

  The markdown serialisation that carries this information is not specified.
- **Why it matters:** Two components (the writer and the linter) must agree on a format that the plan leaves to the implementer. M6 and `test_report.py` depend on it.
- **Fix:** Specify the on-disk contract. One option is YAML front matter with `case_id`, `kinds` and `synthetic`; fixed table-caption syntax with `[Template F]`/`[Template D]`; a fixed column name such as `cond_prob`; and a fixed verdict line format in the Gates section. Alternatively, have `lint` read `provenance.csv` for kinds and synthetic status.

##### IR-11
- **Severity:** Major
- **Affected scope:** Lines 1422–1425, 1445 (`RawGuard`), 1583 (Table 1.1 "n, range"), 1609 (Table 2.1 "years").
- **What is wrong:** Several mandated tables cannot be written as specified.
  - Table 1.1 must contain the range (min and max) of the glass data. These are exact observations: 2 of 2 values in that column, above 5 %.
  - Table 2.1's year spans equal values of the loaded year column.
  - `RawGuard` holds every numeric column of the loaded data sets. Any integer summary that coincides with an observation (years, small counts) can trigger `RawDataError`.
- **Why it matters:** CS1 and CS2 fail with an error by design, and the implementer must invent an exemption.
- **Fix:** Define the guard's scope precisely. For example:
  - guard only columns with at least M values (say 20);
  - exclude the date/year columns from the guarded arrays;
  - add an explicit `allow=` parameter listing summary columns permitted to equal observations (min, max, start year, end year).

##### IR-12
- **Severity:** Major
- **Affected scope:** Lines 1498, 1515–1520 (exit status 3), 1435, 1750, 1762.
- **What is wrong:** It is undefined whether `case run` exits 3 when a data set is missing, or exits 0 after writing a `missing` section. Optional data sets (O4) are expected to be absent in normal runs.
- **Why it matters:** If "missing → 3", every CS2 run without GHCN or USGS fails the run and M5 automation. If "missing → 0", exit 3 has no defined trigger for `case run`. Either way the implementer must decide.
- **Fix:** Specify the rule. For example:
  - exit 3 only when a *required* data set of the requested case is missing;
  - optional missing data sets are recorded via `Report.missing` with exit 0;
  - list which commands can return 3 and 4.

##### IR-13
- **Severity:** Major
- **Affected scope:** Lines 1502, 1514 (`measure` command, "printed only together with the fields of Template F or D").
- **What is wrong:** `measure` takes a user-supplied coordinate (`--value`, `--ci`) with no way to state whether the threshold was fixed in advance or chosen from data. It also lacks the fields Template F or D requires (level, method, exposure). `Coordinate.template` cannot be filled.
- **Why it matters:** The reporting rule forces a template, but the input carries none. The implementer must choose a default or invent options.
- **Fix:** Add `--template F|D` (required) and `--level`, with stated defaults for the other `Coordinate` fields (for example `method="known"`, `exposure=None`). List the printed fields for this command.

---

##### IR-14
- **Severity:** Nit
- **Affected scope:** Lines 843–844, 854, 1285 (`condition_number`).
- **What is wrong:** `condition_number` is not exported from `krecord_kl`. The attached `__init__.py` imports only `ConditioningWarning`, `invert_D` and `recover_survival` from `characterization`. It must be imported from `krecord_kl.characterization`.
- **Fix:** State the module path for every library name the contract test pins. The same applies to the private `_direct` module used in `test_transforms.py` (line 1723); pin it in the contract test or avoid it.

##### IR-15
- **Severity:** Nit
- **Affected scope:** Line 1288.
- **What is wrong:** The text says "a `ConditioningWarning` from the library is passed on when κ > 10⁶". Neither `invert_D` nor `condition_number` warns; only `recover_survival` does.
- **Fix:** State that `threshold_for_information` itself issues `ConditioningWarning` when κ > 10⁶.

##### IR-16
- **Severity:** Nit
- **Affected scope:** Lines 1803, 1074, 1123.
- **What is wrong:** The risk table says an end point below t maps to "D = 0". For the poisson kind (CS3, GPD with ξ < 0) the coordinate is μ = 0, not ∞. That maps to D̄ = ln(n/m) + m/n − 1, not 0.
- **Fix:** State the per-kind result:
  - upper: s = ∞;
  - lower: u = ∞ when the support starts above t;
  - poisson: μ = 0, with its D̄ value.

##### IR-17
- **Severity:** Nit
- **Affected scope:** Lines 915, 1060.
- **What is wrong:** Line 1060 says "data are never inspected to decide whether it qualifies". Line 915 adds the data condition "and the sequence did pass t".
- **Fix:** State that the check is an assertion that raises and never filters sequences, or drop it, since the stopping rule guarantees passage.

##### IR-18
- **Severity:** Nit
- **Affected scope:** Lines 890–892, 911.
- **What is wrong:** For `simulate_sequences`, the "exactly one of `n_obs` and `until_passing`" rule is not stated (it is stated only for `simulate_record_values`). The value of the last `survivors` entry when stopping at a passing record is also unspecified.
- **Fix:** Add both rules.

##### IR-19
- **Severity:** Nit
- **Affected scope:** Lines 955, 964.
- **What is wrong:** `floc="auto"` does not cover "genpareto". The meaning of `floc=None` versus a float is not stated.
- **Fix:** Add a per-family `floc` table.

##### IR-20
- **Severity:** Nit
- **Affected scope:** Lines 965, 984, 987–995.
- **What is wrong:** Several numerical settings are unspecified:
  - the `brentq` bracket for the Weibull profile score;
  - the convergence criterion that sets `converged` for the r-largest fit;
  - the optimiser, starting values and convergence rule for `fit_from_records` (Weibull and Gumbel have no closed form).

  The cost table (line 1686) assumes 0.02 s per record fit without a named method.
- **Fix:** Specify each of them.

##### IR-21
- **Severity:** Nit
- **Affected scope:** Lines 999–1000, 1039.
- **What is wrong:** For upper records the product-limit estimate is built on −x. Converting the result back, and which `kind` to pass to `coord_from_product_limit`, are not stated.
- **Fix:** State that `StepSurvival` is always returned on the original scale, and give the mapping.

##### IR-22
- **Severity:** Nit
- **Affected scope:** Lines 1470, 859.
- **What is wrong:** `CaseContext.rng` is typed `np.random.Generator` but described as `SeedSequence(seed)` with spawned children. `Generator.spawn` requires numpy ≥ 1.25, while the library pins numpy ≥ 1.24 (reviewer inference about the numpy version). The section order that defines child order is also unstated.
- **Fix:** Store a `SeedSequence` in `CaseContext`, and fix the child index per named section in each module.

##### IR-23
- **Severity:** Nit
- **Affected scope:** Lines 853, 858.
- **What is wrong:** Two architecture rules are contradicted elsewhere in the plan:
  - **Rule 3** places data statistics only in `sequences`, `fitting`, `coords` and `checks`, yet `insurance.period_order_statistics` and `extremes.annual_maxima` take data.
  - **Rule 6** restricts observation-level simulation to T1–T5, yet `spacing_test` (line 1203), the power study (line 1601) and CS4 coverage simulate full series.
- **Fix:** Amend both rules.

##### IR-24
- **Severity:** Nit
- **Affected scope:** Line 1986.
- **What is wrong:** "The 14 test files of §Tests". The table on lines 1720–1732 lists 13. The committed fixture filenames are also not listed, which the file-boundary standard requires.
- **Fix:** Correct the count to 13 and list the fixture paths, or declare a glob under `tests/apps/fixtures/`.

##### IR-25
- **Severity:** Nit
- **Affected scope:** Lines 1492–1514.
- **What is wrong:** Several command-line details are missing:
  - `--csv` is described but absent from every command synopsis;
  - the format of `--sample FILE` is unstated (CSV with a header? the delimiter?);
  - the default `DIR` for `report lint` is unstated;
  - the output fields of `data show` are unstated;
  - the interaction of `--required-only` with explicit IDs is unstated.
- **Fix:** Add these details to the command-line section.

##### IR-26
- **Severity:** Nit
- **Affected scope:** Line 1408.
- **What is wrong:** Several `fetch` behaviours are not specified:
  - what happens on the first fetch (no manifest row yet);
  - the meaning of `--refresh`;
  - whether a drifting file is written before `DataDrift` is raised.
- **Fix:** Specify write-to-temporary, compare, then commit, and the first-run path.

---

#### Three most important fixes

1. **Specify the missing statistical procedures and share bootstrap replicates (IR-04, IR-05).**
   - Add signatures and methods for parameter standard errors, return-level and record-break bootstraps, the "true F̄ at t̂_T" distribution, the year-block bootstrap, the T1–T5 design simulation and the Q4.4 coverage routes.
   - Restructure `coord_from_fit` and `ecomor_premium` to reuse replicates, then recompute the cost table.
2. **Fix the internal contradictions that make specified tests or outputs fail (IR-01, IR-02, IR-11).**
   - Make the radius rule per-direction and state the sidedness of the (6,5) test.
   - Give the `SplicedGPD` body a strictly decreasing knot convention.
   - Define a `RawGuard` scope that lets Tables 1.1 and 2.1 be written.
3. **Pin the cross-component contracts (IR-03, IR-10, IR-12).**
   - Fix the `sample`/`refit` data types for each fit method.
   - Fix the on-disk report format that `lint` parses.
   - Define the exit-status rule for missing required versus optional data.

## Reviewer I (stage 9, codebase details, on version 1.1)

### Codebase Details audit: `applications_design.md` v1.1, lines 824–2027

**Scope and limits.** I have no tools, so I could not run or open anything. Findings that rest on code I could not run, or on library files not attached (`_direct`, `tests/data/...`), are marked *reviewer inference*. No first-round report was attached, so I cannot say which earlier points the revision resolved. I list only what is wrong in the text as it stands.

No Blockers. The cost-table arithmetic, the M-point totals (90 + 10) and the M5 weights (30) all recompute correctly. The negative-binomial interval (1065), Garwood interval (1061), order-statistic interval (1078), exponential closed form (1725), r-largest likelihood (980–986) and top-claims simulation (1330) are correct as stated.

#### Major

**F1. `record_count_test` uses the exact null even when the data have ties.**
- **Lines:** 1191–1194, 1611, 1616 against 1788 and 1181–1182.
- **Problem:** `record_count_test` is specified with the exact null `record_count_pmf(N, k)`, and Tables 2.3 and Fig 2.1 call the p-values and band "exact". The R2 law fails with ties, which the Risk table (1788) says is mitigated by permutation nulls. Only `record_trend_test` and the mean-based tests get a permutation null; `record_count_test` has a `ties` argument but no tie-aware null. Fort Collins, Venice (integer cm) and GHCN data are rounded, so ties are certain.
- **Why it matters:** The reported "exact" p-values are not exact for the data sets they are printed for. A pointwise band from a discrete pmf is also conservative, not "exact 95 %".
- **Fix:**
  - Switch to a permutation null (cached only when untied) when `tie_summary` shows ties.
  - Set `TestResult.null` accordingly.
  - Say in the tables that "exact" applies to untied series only.
  - Define the two-sided discrete p-value (for example twice the smaller tail, capped at 1).

**F2. The test "radius 0 for (6,5) at ε = 0.1" contradicts the default two-sided radius.** *(hand calculation, reviewer inference)*
- **Lines:** 1229, 1281, 1726, 1658.
- **Problem:**
  - H_tot(6,5) = ψ(6) − ln 5 ≈ 0.09668, which is ≤ 0.1.
  - H_tot(5,6) = ln 5 − ψ(5) ≈ 0.10332, which is > 0.1.
  - With `two_sided=True` (the default) the radius is the larger of the two directions, so `s_eps` is small but positive.
  - The `Radius` comment itself says `s_eps` is 0 only when max(h_tot_nm, h_tot_mn) ≤ ε.
  - The test, and probably the Table 4.1 narrative, holds only one-sided.
- **Related problem:** `invert_D` raises `ValueError` when h > H_tot·(1 + 10⁻¹⁰) (library `characterization.py`). Line 1281 handles "both directions ≤ ε" but not the mixed case, where one direction must give 0 and not call `invert_D`.
- **Fix:**
  - State the per-direction rule: a direction with H_tot ≤ ε contributes 0, and `invert_D` is not called for it.
  - Fix the test to say which mode gives 0.
  - Add (5,6) at ε = 0.1 as a positive two-sided case. It is also a worst-case κ example, since D′(0) = 0 for min(n, m) ≥ 2.

**F3. `RawGuard` gives false positives on required outputs and misses transformed observations.**
- **Lines:** 1445, 860, 1584 (Table 1.1), 1588, 1612, 1778.
- **Problem:** The guard raises when more than 5 % of a column's values equal an observation exactly.
  - Table 1.1 `data_card.csv` holds "range" (the min and max, which are observations). A 2-value column is 100 % equal and would raise.
  - Fixed thresholds t (round numbers) will collide with rounded data. A 3-row `t` column with one collision is 33 %.
  - Integer-valued series (Venice cm, GHCN tenths) collide on any integer grid.
  - Conversely, a sorted, standardised or plotting-position column passes the guard while still revealing the data. The ECDF band on a 200-point grid (1587) is a near-complete encoding of the sample.
  - "`save_figure` and `write_table` enforce this" (860) therefore overstates.
- **Fix:**
  - Apply the guard only to columns of length ≥ some floor (for example 20).
  - Allow declared `parameter` columns (t, ranges).
  - Add a rank-correlation or sortedness check against the observations.
  - Reword rule 7 to say the guard is a tripwire, not enforcement.
  - Separately, say whether PNGs that plot observations (1445, 1619, 1640) are acceptable under the licence rule (1778). A PNG is also a redistribution of the points.

**F4. The API key can be forwarded on a redirect.** *(reviewer inference about `urllib`)*
- **Lines:** 1406, 1768, 1799, 1373.
- **Problem:** `fetch` uses `urllib.request` with the key "sent in a header". The default `HTTPRedirectHandler` copies custom headers to the redirect target, which may be another host. `ManifestRow.source_url` is redacted, but the key itself can leak. Nothing says `fetch` checks that the final URL is HTTPS and on `DatasetSpec.host`.
- **Fix:**
  - Use `add_unredirected_header`, or a redirect handler that drops auth headers on host change.
  - Reject non-HTTPS redirects and hosts outside `DatasetSpec.host`.
  - Cap the download size, not only the member size (1397, 1399). The whole tarball and gz are held in memory.

**F5. `parse_parent` reuse does not give exit status 2.**
- **Lines:** 1513, 1518.
- **Problem:** The library's `parse_parent` raises `SystemExit("cannot parse parent ...")`, which exits with status 1. It does not raise `ValueError`. A `main` that maps only `ValueError` to 2 will exit 1. `test_cli` (1731) promises 0, 2, 3, 4 and 5.
- **Also:** The grammar has no lognormal, gamma, GEV or GPD, so `design threshold --parent` cannot express the fitted families of CS2 and CS3.
- **Fix:** Catch `SystemExit` around the call and map it to 2, or write a toolkit parser. State which families `--parent` supports.

**F6. `matched_parents` is underdetermined for two-parameter families.**
- **Lines:** 1175–1217, 1620, 1639, 1668.
- **Problem:** One constraint (probability p at t) fixes one free parameter. The GEV `{"xi": ξ}` and Gumbel `{}` entries have two free parameters (μ and σ), so a second parameter must be fixed. This is not stated. The "different 1000-year levels" in Fig 2.5 depend entirely on that choice.
- **Fix:** Add a per-family rule (for example scale fixed at the fitted σ, location solved), or take a `fixed` dict.

**F7. The CS4 coverage study cannot support the "approximate" label rule.**
- **Lines:** 1651, 1613, 1852, 1678.
- **Problem:**
  - The GEV 100-year coverage uses 100 repetitions, so the coverage SE is about 0.022 and cannot separate 0.93 from 0.95.
  - It uses B = 99, where the 2.5th percentile is an interpolated rank, while CS2 uses B = 999. It therefore tests a different procedure than the one applied.
  - No threshold defines "undercoverage" (1613).
  - Line 1678 keeps B ≥ 199 for data bootstraps, but 1651 and quick mode use B = 99 and 19.
- **Fix:**
  - Define the rule, for example label "approximate" if the upper 95 % limit of coverage is below 0.93.
  - Run the GEV cell at B = 199 with enough repetitions (cost about 600 s for 100 repetitions; do the arithmetic for the budget).
  - Exempt quick mode explicitly from the B ≥ 199 floor.

**F8. The Monte Carlo SE of the premium mean is meaningless for ξ ≥ 0.5.**
- **Lines:** 1306, 1333, 1638.
- **Problem:** For ξ ≥ 0.5 the variance is infinite, and `sd` is set to `None`, but `mc_se: float` is still reported for the mean. The CLT does not apply, so the SE is misleading. Danish fire tail fits sit near ξ̂ ≈ 0.5 in the literature (McNeil 1997; from memory, *reviewer inference*), so the borderline case is the main case.
- **Fix:** Make `mc_se` `float | None`. Use a quantile-based SE for ξ ≥ 0.5, and mark the mean "unstable" when ξ̂ ≥ 0.5 or the bootstrap fraction with ξ ≥ 0.5 is non-trivial.

**F9. `StepSurvival` does not record reflection for upper records.**
- **Lines:** 943–944, 999, 1039, 1066.
- **Problem:** For upper records the data are reflected (x ↦ −x) before `scipy.stats.ecdf`, which only handles right-censoring (*reviewer inference*, from memory of the scipy docs). `StepSurvival` has no `reflected` flag. `coord_from_product_limit(sf, t, k, kind="lower")` computes F(t) = 1 − sf(t), which would be wrong for a reflected object. It also does not say whether the left-limit or right-limit convention applies at t (P(−X < −t) against P(−X ≤ −t)).
- **Fix:** Add `reflected: bool` and an interval convention to `StepSurvival`. Have `coord_from_product_limit` derive F̄ or F from it. Add a test with an upper-record data set.

**F10. The fast-test budget conflicts with `test_cases_quick.py`.**
- **Lines:** 1773, 1732, 1708, 1680.
- **Problem:** Each case in quick mode is budgeted up to 120 s (planning sums 43 + 36 + 4 + 57 = 140 s, all unit costs "assumed"). These run in the default (unmarked) suite, together with `gate` size on 2000 series, `spacing_test` and others. The NFR is "fast toolkit tests within 3 minutes".
- **Fix:** Give the synthetic quick cases a tighter size (for example 1/50), or mark `test_cases_quick.py` slow and say so. Alternatively relax the NFR.

**F11. Importing `krecord_kl.apps` and checking `sys.modules` is order-dependent.**
- **Lines:** 852, 1720.
- **Problem:** In a pytest process, other test modules (`test_data`, `test_report`) import pandas and matplotlib, so the check can fail or pass depending on collection order.
- **Fix:** Run the check in a subprocess (`python -c "import krecord_kl.apps, sys; assert 'pandas' not in sys.modules"`).

**F12. `matched_parents` and the other data-dependent lints rest on a thin gate definition for CS3.**
- **Lines:** 1187–1190, 1636–1637, 1198–1200.
- **Problem:**
  - Table 3.2 says Holm-adjusted p-values include the dispersion test, but `gate` runs only G1 and G2. The Holm family is undefined.
  - Table 3.3 switches to the year-block interval "where the dispersion test rejects". That is a data-dependent choice, made on about 11 years where the test has little power.
  - The year-block bootstrap on 11 blocks is itself poorly calibrated.
  - Nothing says what CS3 does when G1 or G2 rejects. CS2 conditions on "gate not rejected"; CS3 does not.
- **Fix:** Show both intervals always. State the Holm family. State the CS3 behaviour when the gate rejects, and flag the 11-block bootstrap as approximate.

**F13. The `_direct` module is not in the attached library.** *(reviewer inference)*
- **Lines:** 1723, 849.
- **Problem:** The tests use "the library's `_direct` module" as the direct-integration oracle. It is not exported or documented in the attached `__init__.py` or `api.md`. If it is a private or test-only file, a private dependency is not pinned by the contract test (which pins public names). `tests/data/appendix_a_values.csv` (1660, 1898) is also not visible here.
- **Fix:** Confirm both exist. Add `_direct`'s used functions to the contract test, or move the oracle into `tests/apps/`.

#### Minor

**F14. `FittedModel` carries no standard errors.**
- **Lines:** 925–935; Table 2.7 (1615), Table 3.4 (1638).
- **Problem:** The tables need "parameters with standard errors" and "ξ̂ with interval". No source is named (bootstrap, observed information).
- **Fix:** Add `se: dict | None`, or say they come from `refit(sample())` replicates.

**F15. `coord_from_*` have no `template` argument.**
- **Lines:** 1022, 1036–1047.
- **Problem:** `Coordinate.template` is mandatory, and lint requires it. Each constructor must guess "F" or "D". Return levels (Template D) built through `coord_from_fit` could be silently labelled "F".
- **Fix:** Add a required `template` argument.

**F16. `threshold_for_information(kind="lower")` and the `ORIENTATION` table disagree.**
- **Lines:** 1083–1087, 1267, 1285–1286.
- **Problem:** The function uses `invert_D` for both kinds. In the table, the lower-residual row is D̄, and the library has no `invert_D_past`. `kind="lower"` here silently means the lower-past row.
- **Fix:** Add a `side` argument or document the restriction. Say there is no D̄ inversion, and that Template D thresholds for poisson cannot be derived this way.

**F17. `kappa_t` raises for t ≤ 0.**
- **Lines:** 1132.
- **Problem:** The location-free families (GEV, Gumbel) and any series with negative or zero t, such as temperature, are valid inputs. The relative condition number t·hazard(t) is not translation-invariant.
- **Fix:** Report κ/hazard(t) (absolute) as well, or define it relative to a scale.

**F18. `conditioning_probability(n, c, ...)` uses n only.**
- **Lines:** 1101, 1110, 1127, 1232–1233.
- **Problem:** `Radius` carries `cond_prob_n` and `cond_prob_m`; `MeasureEstimate` carries one. P(U_n > c) and P(U_m > c) differ. The lint column is singular (1451).
- **Fix:** Say which is reported, or report both.

**F19. Data-free tables have no template or conditioning column.**
- **Lines:** 1451, 1663, 1662, 1613.
- **Problem:** Lint requires both for every measure table, but Tables 4.5, 4.6 and the data-free column in 2.5 have no coordinate to condition on.
- **Fix:** Define the conditioning probability P(U_n > k ln T) for the return-period tables and a "none" template. Alternatively exempt them from lint.

**F20. The lint ban on the word "passed" will cause false failures.**
- **Lines:** 1452.
- **Problem:** The design uses "passed" in the record-passing sense (the kth extreme passed t, "survivors passed the load"), so a report may legitimately contain it.
- **Fix:** Scope the check to the gate-verdict sentence or section, not the whole file.

**F21. The lower-kind reflection test mishandles ties.**
- **Lines:** 1054, 1722.
- **Problem:** Lower uses #{x ≤ t} (P(X ≤ t)). Reflected upper uses #{−x > −t} = #{x < t}. The two differ when ties sit at t, as they will with rounded data. The test uses random continuous samples, so it passes while the semantic gap remains.
- **Fix:** Add a tie-at-t case and say which convention applies.

**F22. The percentile map needs a stated quantile method.**
- **Lines:** 855, 1841.
- **Problem:** "Percentile endpoints mapped through monotone D" holds exactly only for order-statistic quantiles. `numpy.percentile` with the default linear interpolation does not commute with a nonlinear map.
- **Fix:** Specify `method="inverted_cdf"` or the exact rank, as at 1078.

**F23. `SplicedGPD` and other `Parent` subclasses lack required methods.**
- **Lines:** 946–975.
- **Problem:** Only `_cumhaz_inv` and `_neglogcdf_inv` are specified. The library's `Parent` also needs `_log_sf`, `_log_cdf`, `_pdf`, `name`, `lower`, `upper` and `density_shape` (`parents.py`; `api.md` "Adding a parent"). `hazard` and `reverse_hazard`, used by `kappa_t`, fall back to `_logpdf` via `np.log(_pdf)` (*reviewer inference*).
- **Fix:** List them, including the piecewise-constant hazard region below u.

**F24. The `TestResult` class name is collected by pytest.** *(reviewer inference)*
- **Lines:** 1148, 1161 onward.
- **Problem:** A class named `Test*` imported into a test module triggers a collection warning and may fail under `-W error`.
- **Fix:** Rename (for example `StatResult`).

**F25. Frozen dataclasses with array fields.**
- **Lines:** 874, 937.
- **Problem:** `RecordSequence` and `StepSurvival` are `frozen=True` with `ndarray` fields. The generated `__eq__` and `__hash__` raise on use (*reviewer inference*).
- **Fix:** Use `eq=False`.

**F26. `condition_number` is not a top-level library name.**
- **Lines:** 843, 849, 854.
- **Problem:** Line 843 lists it among `krecord_kl` names. `__init__.py` exports `ConditioningWarning`, `invert_D` and `recover_survival` only. Its import path is `krecord_kl.characterization.condition_number`.
- **Fix:** State the module path in the diagram and contract test.

**F27. `CaseContext.rng` cannot "spawn one child per section".**
- **Lines:** 1470, 859.
- **Problem:** The field is a single `Generator`; no spawn method or `SeedSequence` is stored.
- **Fix:** Store the `SeedSequence` and add `child(name)`. Key children by section name, so adding a section does not shift later streams.

**F28. The CLI `measure` command cannot build a valid `MeasureEstimate`.**
- **Lines:** 1502, 1514.
- **Problem:** It takes `--value`, `--ci`, `--n`, `--m` but no template, t or `--level`. The output rule demands a Template F or D label. `--csv` (1514) is not in the grammar.
- **Fix:** Add `--template F|D` (required) and `--level`, and add `--csv` to the grammar. `measure_from_coord` with `kind="poisson", side="past"` is not in `ORIENTATION` (1083–1087), so it should raise `ValueError`, not `KeyError`.

**F29. The processed-file hash can drift without the data changing.**
- **Lines:** 1407–1408, 1555.
- **Problem:** SHA-256 of the processed CSV depends on pandas and float formatting. `DataDrift` (exit 4) would fire on a library upgrade.
- **Fix:** Fix the writer's format (explicit `float_format`, column order, dtype) and hash the raw file as the authority.

**F30. CRAN pinning is missing from the Risk table.** *(reviewer inference)*
- **Lines:** 1409, 1768, 1799–1802.
- **Problem:** CRAN moves superseded versions to `Archive/`, where the PACKAGES MD5 does not apply. The Risk table covers GHCN and USGS but not this case.
- **Fix:** Pin to the Archive path, or record the MD5 at first fetch.

**F31. The `rdata>=1.0` pin may not exist.** *(reviewer inference)*
- **Lines:** 1752, 1998, 1872.
- **Problem:** I recall `rdata` releases only in the 0.x series (about 0.11). If no 1.0 exists, `pip install -e .[apps]` fails and M1 fails.
- **Fix:** Check PyPI and pin to a real minimum.

**F32. The `arXiv:1905.05527` citation is unverified.** *(reviewer inference)*
- **Lines:** 1327.
- **Problem:** I cannot confirm that it states the "fewer than r + 1 claims" convention. The convention changes premiums, since `p_fewer` mass is paid every claim.
- **Fix:** Cite a book page or a primary source, and state that this is a modelling choice.

#### Nit

- **F33.** Line 1678 vs 1651/quick modes: see F7.
- **F34.** `np_test_size` (1275, 1292): `sims = 20000` at `n_max = 10⁵` implies 2×10⁹ draws if not chunked, which breaks the 1.5 GiB limit. Use a CLT or chunk it.
- **F35.** `fetch` default `cache=Path("data/cache")` (1392, 1394) is relative to the working directory. Say "repository root" or resolve it.
- **F36.** CLI exit status for a `data fetch` that fails on the network (not 3 "missing"?) and for optional data missing in `case run` is unspecified (1516–1520).
- **F37.** `annual_maxima` (1339–1345): the year label for water years (October start) is unspecified.
- **F38.** Cost table (1682–1701): items for designs T2, T4 and T5 in Table 1.3, and the observation-level simulation itself, are not costed (*reviewer inference*; the 4× slack to the 1800 s budget makes it low risk). The GEV fit at 0.03 s is optimistic if `scipy.stats.genextreme.fit` is used (often tens to 100+ ms), which would affect CS2 and CS4.
- **F39.** `fit_parent("genpareto")` is in `FAMILIES` (922) but its `floc` behaviour is not stated (964).
- **F40.** `scipy>=1.11` (`ecdf`, `CensoredData`) is declared only in the extra. The core modules do not guard against scipy 1.10 (library minimum, `pyproject.toml`), and `fitting` fails late (999–1000).

#### Three most important fixes

1. **F1:** Use a tie-aware permutation null for `record_count_test`, and drop "exact" for tied series.
2. **F2:** Define the two-sided radius per direction, handling the mixed case where H_tot(6,5) < 0.1 < H_tot(5,6), and correct the "(6,5) at ε = 0.1 gives 0" test.
3. **F3:** Redesign `RawGuard`. It currently raises on required outputs such as the Table 1.1 range and on round thresholds, and it misses sorted or standardised observations.

## Reviewer J (stage 9, style, on version 1.1)

### Style review: `applications_design.md` v1.1, lines 824–2027

**Scope.** I reviewed only the pasted lines. No first-round report was attached, so I cannot confirm which round-1 points were resolved. Every finding below is new relative to this text. The "Mathematical basis" section (R1–R10, Propositions B′ and E) is outside my lines, so claims that depend on it are marked *reviewer inference*. I could not run code, so library behaviour and scipy behaviour are also inference.

#### Blocker

**F1. `RawGuard` cannot pass the outputs the design requires.** *(Reviewer inference on implementation.)*
- **Lines:** 860, 1422–1446, 1583 (Table 1.1 "range"), 1616 (Fig 2.1 year axis), 1078 (order-statistic interval), 1778.
- **Wrong:** `check` raises when more than 5 % of a column's values equal an observation exactly. Several specified outputs match observations exactly:
  - Table 1.1 reports the data range, which is the min and max.
  - Fixed levels `t` may coincide with recorded values (glass strengths are rounded).
  - `quantile_from_sample` bounds X₍ₗ₎ and X₍ᵤ₎ are observations by construction.
  - Year and count columns in the Fig 2.1 CSV equal the data set's year column.
  - Any table with fewer than 20 rows trips the threshold on one coincidence.
- **Also:** Table 1.1 "range" contradicts rule 7 (line 860), "never individual records".
- **Why it matters:** `case run` and M5/M6 fail as specified. The guard also does not enforce "derived values only", as lines 860 and 1778 claim. A rounded or rescaled copy of the data passes.
- **Fix:**
  - Apply the guard only to variables declared in `DatasetSpec.variables`, and only to columns with at least 20 rows and at least 5 matches.
  - Whitelist columns of index, year and level type.
  - Replace "enforce" with "guard against accidental inclusion".
  - Replace the min/max in Table 1.1 with n and the tie summary, or state the exception.

#### Major

**F2. `count_before_passing` filters on the realised outcome, which contradicts the guard principle.**
- **Lines:** 915 ("and the sequence did pass t"), 1060 ("A sequence's data are never inspected").
- **Wrong:** For a ("pass", t0 ≥ t) rule the sequence passes t by construction, so the clause is either redundant or a data-dependent filter. A data-dependent filter reintroduces the R3 bias (coverage 0.4625).
- **Fix:** Make it an integrity assertion (raise on a malformed sequence). Say explicitly that no sequence is dropped by outcome.

**F3. `record_count_test` uses the untied exact null for data that have ties.**
- **Lines:** 1192, 1611 ("exact two-sided p-values"), 1788, 1182.
- **Wrong:** `record_count_pmf` holds for untied exchangeable data. Fort Collins (rounded) and Venice (cm) have ties, and the risk table says permutation nulls cover ties. The spec does not.
- **Also:** The two-sided p-value for a discrete pmf is not defined (twice the smaller tail, or the sum of probabilities ≤ the observed one).
- **Fix:** When `tie_summary` shows ties, use a permutation null (null = "permutation"). Define the two-sided rule. Add a tied-data test.

**F4. Threshold inversion is specified only for D, but the interface allows the lower kind.** *(Reviewer inference on the library.)*
- **Lines:** 1285–1286, 1086, 1123, 1111–1113, 1113 (`kappa_t` signature).
- **Wrong:**
  - For `kind="lower"` the residual measure is D̄ (ORIENTATION, line 1085), but `threshold_for_information` calls `invert_D` and `condition_number`, which are D-side functions. The library list (line 843) has no D̄ inverse.
  - `kappa_t(κ, t*, parent)` omits `kind`, so the lower kind silently uses the upper hazard.
  - D̄ ranges over [ln(n/m)+m/n−1, H_tot) (line 1123), so inversion has no solution for h below that floor. This is not handled.
- **Fix:** Restrict the function to the upper kind, or specify a D̄ inverse with its range and an error below the floor. Pass `kind` through. Test both.

**F5. `kappa_t` is not translation invariant and raises for t ≤ 0.**
- **Line:** 1132.
- **Wrong:** κ_t = κ/(t·hazard) depends on the origin of the measurement scale. Celsius and Kelvin give different values. Series that cross zero or use a datum offset (temperature, Venice sea level) raise `ValueError` or report a unit-dependent number.
- **Fix:** Report the absolute sensitivity (dt/d ln h = κ/hazard, in data units) or scale it by a spread such as σ̂. Drop the t ≤ 0 restriction.

**F6. `matched_parents` is underdetermined for GEV and Gumbel (and unclear for GPD).**
- **Lines:** 1207–1216, 1620 (Fig 2.5).
- **Wrong:** One probability constraint fixes only one of location and scale. Shape is given for GEV, but Gumbel has two free parameters. The text says "the free scale or location", and the second constraint is not stated.
- **Why it matters:** Fig 2.5 claims equal D(k ln 100) with different 1000-year levels, which depends on what is held fixed.
- **Fix:** State the second constraint for each family (for example, equal mean, or equal 10-year level). Test it.

**F7. The cost table omits large items, so the budget evidence is incomplete.** *(Reviewer inference on unit costs.)*
- **Lines:** 1682–1701, 1579, 1649–1650, 1186, 1589.
- **Omitted:**
  - Fits and simulation for designs T2, T4 and T5. Only T1 and T3 are listed, while line 1579 says 1000 experiments per design.
  - Observation-level simulation (blocks of 4096 per sequence).
  - The CS4 nonparametric-bootstrap coverage: 1000 repetitions × B = 199 × several cells.
  - Fig 1.3 panel b D̄ curves, although CS3 counts its curves.
  - Venice fits without trend.
  - The N > 500 lag-1 test's 999 permutations (Danish N = 2167), per order or once per series. The spec does not say which (lines 1186, 1696).
  - O3 `np_test_size`: up to 10⁵ × 2·10⁴ draws per N.
- **Fix:** Add rows or state why they are negligible. Say whether the lag-1 null is shared across within-day orders (it can be, because the multiset is unchanged).

**F8. The fast-suite budget conflicts with the quick-mode case tests.**
- **Lines:** 1774, 1732, 1705–1708.
- **Wrong:** `test_cases_quick.py` runs four cases with `quick=True, synthetic=True`. By the design's own table that is about 43 + 36 + 4 + 57 ≈ 140 s, before any other test. The requirement is that the whole fast suite runs within 3 minutes. Only the `data`-marked variant is deselected.
- **Fix:** Mark the quick-case tests `slow`, or define a smoke factor (for example 1/100) for tests.

**F9. The "90 %" definition and M5 scoring are inconsistent.**
- **Lines:** 1738, 1750, 1954–1959.
- **Wrong:**
  - "90 % complete when every must-have item passes" conflicts with M5 being "scored per data set". After a partial M5 the sum is below 90 while "every item passes" is false. It is unclear which governs.
  - CS4 (7.5 points) uses no fetched data set, yet the text says an unfetched data set scores 0.
  - M5 requires every figure and table of a case. Cross-cutting items (Fig 2.2 power, Fig 2.5, Table 2.7) are not tied to a data set.
  - M1 has no phase gate (P1 lists M2 and the contract test only).
- **Also:** M2's "every function exists with its behaviour" has no mapping to checks.
- **Fix:** State the pass threshold in one sentence. Assign each M5 output to a share. Assign M1 to a phase. Rename "90 % complete" to "must-have set complete".

**F10. The reporting rule does not fit data-free outputs, and `cond_prob` covers only one side.**
- **Lines:** 1451, 1514, 1662–1663, 1100–1104, 1127.
- **Wrong:**
  - `lint` requires a template label and a conditioning-probability column on "every measure table". Tables 4.5 and 4.6 (and `design return-period`, `index-offset`, `efficiency`) are data-free and have neither.
  - `MeasureEstimate.cond_prob` is the n-side probability only. For (2, 1) at s ≈ 5.8, P(U₂>s) ≈ 0.021 while P(U₁>s) ≈ 0.003. The m-side is the rarer event and is not shown. `Radius` has both (lines 1230–1231).
- **Fix:** Define "measure table" (for example, a table with `source = data`). Give data-free tables `template = "data-free"` and the fields that apply. Report both cond_prob_n and cond_prob_m in `MeasureEstimate`.

**F11. The fetch layer lacks safeguards for the API key and redirects.** *(Reviewer inference on `urllib`.)*
- **Lines:** 1406, 1399–1400, 1773, 1373.
- **Wrong:**
  - `urllib.request` carries custom headers (the API key) across redirects, including to other hosts.
  - USGS page links come from response bodies (`pages`). The spec does not say they are checked against `DatasetSpec.host`.
  - The CRAN and USGS downloads have no byte cap (only GHCN has 500 MiB).
  - That 500 MiB cap is large against the 1.5 GiB process limit once parsed.
- **Also:** The manifest column says "query parameter api_key removed", while line 1770 says the key is sent in a header. State which.
- **Fix:** Use a redirect handler that strips the key and refuses other hosts. Validate next-page hosts. Add download caps, and lower the GHCN cap to match memory.

**F12. CRAN pinning does not match how CRAN serves files.** *(Reviewer inference.)*
- **Lines:** 1362, 1378, 1768, 1408.
- **Wrong:**
  - The locator names a package with no version. CRAN moves superseded tarballs to the Archive, and the published MD5 in `PACKAGES` covers current files only. A hash-pinned fetch of "current" will raise `DataDrift` when the package updates, and Archive URLs have no MD5.
  - The processed CSV hash depends on pandas float formatting. A pandas upgrade could look like data drift.
- **Fix:** Put the expected version in `DatasetSpec` and say which source the MD5 comes from. Write processed CSVs with a fixed `float_format` or the `csv` module, and note this.

**F13. CS3 premium intervals ignore the overdispersion that the dispersion test targets.**
- **Lines:** 1638, 976, 1795, 1631.
- **Wrong:** `sample` draws Poisson(ν̂) counts per period. Table 3.3 gets the year-block interval where overdispersion is found, but the premium "bootstrap interval of the median" (Table 3.4) and the simulated mean and median use a Poisson ν. The mitigation (line 1795) names only the Garwood interval.
- **Fix:** State which interval applies to premiums when the test rejects (year-block bootstrap of ν and sizes). Label the Poisson interval accordingly.

**F14. The Holm family in CS3 is undefined.**
- **Lines:** 1188, 1636.
- **Wrong:** `gate` runs only G1 and G2. Table 3.2 reports the dispersion test at each level "Holm-adjusted", so the adjusted family is built outside the API.
- **Fix:** Add the dispersion tests to `GateResult` or state the family. Say whether the gate verdict includes them.

**F15. The R7 test oracle ignores the N ≤ r convention.** *(Reviewer inference on R7.)*
- **Lines:** 1727, 1326–1327.
- **Wrong:** "Mean r/a, variance r/a²" holds for the ECOMOR payout of exponential claims given N ≥ r+1. The stated convention pays all claims when N < r+1, so the unconditional mean is lower by a computable amount.
- **Fix:** State the oracle conditional on N ≥ r+1, or use ν large enough that P(N<r+1) is below the tolerance. Alternatively use the exact unconditional mean.

**F16. `converged` has no defined source for scipy fits, and dropping replicates biases the interval.**
- **Lines:** 931, 964–965, 1073.
- **Wrong:** `scipy.stats.<dist>.fit` returns no convergence flag, and `genextreme.fit` can land on poor optima. Dropping non-converged replicates truncates one tail of the percentile interval.
- **Fix:** Define `converged` (for example, a gradient check or a multi-start log-likelihood comparison). Report the dropped count in the table, and treat above 5 % as a warning as the spec does.

**F17. The rule for labelling return levels "approximate" has no threshold, and the check does not match the application.**
- **Lines:** 1613, 1651, 1699, 1852.
- **Wrong:** The coverage study uses 100 repetitions with B = 99. At 100 repetitions the coverage SE is about 0.022, so undercoverage of 0.05 or less is hard to detect. B = 99 differs from B = 999 and B = 199 in the applications. "Undercoverage" has no numeric criterion.
- **Fix:** State the criterion (for example, coverage < 0.95 − 2 SE). Raise the repetitions or B, or label the result as a rough check.

**F18. The product-limit interval's validity is untested, and "exact" overclaims.**
- **Lines:** 997, 1000, 1725, 1889.
- **Wrong:** Line 997 calls the times likelihood "exact for every stopping rule". It is a correct likelihood, not an exact inference. The test only compares with Kaplan–Meier output (equality, not coverage). Greenwood/log-log intervals assume independent censoring, and record-breaking censoring depends on past values.
- **Action (CALIBRATE):** Replace "exact" with "uses the correct likelihood". Add a coverage simulation, or label the interval approximate in output.

**F19. The cached permutation nulls make results depend on run order.**
- **Lines:** 1158, 1181–1182, 1185.
- **Wrong:** The cache key (statistic, N, k) omits B, the seed and the time-tie structure. The first caller's random stream fixes the null for every later series of the same N (Fort Collins and the power study share N = 100). Adding or removing optional series (O4) changes required results. Tied times (claims on one date) change the null, but "untied data" refers ambiguously to x or to time.
- **Fix:** Seed each cached null from a hash of (statistic, N, k, B) via `SeedSequence`, independent of the caller's `rng`. Define "untied" for both x and time.

**F20. "Permutation nulls are exact with ties" does not hold for the largest series.**
- **Lines:** 1788, 1184, 1186.
- **Wrong:** For N > 500 (the Danish claims, N ≈ 2167, which has ties) the nulls are asymptotic or normal approximations from 999 permutations.
- **Action (CALIBRATE):** "Permutation nulls (exact with ties) for N ≤ 500; tie-corrected asymptotic nulls above".

**F21. The reproducibility tolerance cannot be checked from the CSVs.**
- **Lines:** 1420, 1561.
- **Wrong:** Tables are written with `%.6g`, but cross-environment closed-form values are compared at 10⁻⁹ relative.
- **Fix:** State that comparisons use in-memory values, or write full precision, or loosen the tolerance to 10⁻⁵.

**F22. PNGs plot observations, which conflicts with "derived values only".**
- **Lines:** 1445, 860, 1778, 1865.
- **Wrong:** Observations are drawn in the committed PNGs (Fig 2.4, 3.1b, 1.1). A PNG can be digitised, so the licensing statement is not literally true. The CSV omission only removes the convenient form.
- **Fix:** Either state that plotted observations in PNGs are accepted (and check each licence at P0), or plot summaries only.

#### Nit

- **F23. Test-file count.** Line 1986 says 14 test files. The tests table lists 13 (`conftest.py` is not a test file).
- **F24. Private names in the public block.** `_grid_image` (lines 1117, 1136) and `_poisson_coordinate` (line 1049) sit in the public API listing. Move them to the module notes. Line 1723 says end-point maps "equal" `_grid_image`. Say "agree to grid tolerance and contain the grid extremes", and cover the ∞ coordinate.
- **F25. Parent hooks.** `SplicedGPD` relies on `_cumhaz_inv` and `_neglogcdf_inv` (line 973) and on `u_of_t`, `rvs` and `cumhaz_inv`. The contract test (line 849) should pin the `Parent` abstract methods as well as function signatures.
- **F26. `CaseContext.synthetic`.** The comment says "tests only" (line 1469). Line 1486 also allows `case run --synthetic`.
- **F27. Rule 3 omits modules.** Rule 3 (line 853) places data statistics in four modules but not `insurance` or `extremes`, which also take data.
- **F28. Rule 4 versus line 1123.** The ∞ and 0 coordinate values of D and D̄ are computed in toolkit code. Rule 4 says every measure is a library call. Delegate to the library, or test against it.
- **F29. Rollback is incomplete.** Line 1779 omits `tests/apps/`, `.gitignore`, the docs, the README and the CHANGELOG, all of which are in item list #9–#10.
- **F30. Heavy-tail rule.** Line 1333 keys `sd` and `mean` to the point estimate of ξ. The Monte Carlo SE of the mean is unreliable when ξ is just below 0.5 (infinite fourth moment). Flag it there.
- **F31. Unverifiable citation.** The arXiv:1905.05527 convention reference (line 1327) is beyond what I could check. Label it as the design's convention if the content is not confirmed.
- **F32. Version pins.** `rdata>=1.0` (line 1998) and Python 3.10+ type syntax (`np.ndarray | None`, lines 875–884) need checking against the released versions and `requires-python`.
- **F33. Vague test wording.** "mean score ≈ 0" (line 1725) and "recovers parameters" (line 1725) need numeric tolerances. "to 10⁻¹²" at line 1724 should be relative for small p.
- **F34. Max-p over within-day orders.** The "largest p-value over orders" (line 1189) is conservative. Say so.
- **F35. Undefined measure.** `ORIENTATION` has no ("poisson", "past") row. Specify the error.

#### Style and caveat findings

| Lines | Issue | Action |
|---|---|---|
| 1799 | "Using the legacy service would fail after its retirement" restates the row's cause and gives no decision. | DROP |
| 1817 | "honesty about what the data inform" is subjective. | Rewrite: "against reporting that H adds nothing beyond F̄(t)". |
| 1857 | "full control of the security rules" overclaims. | CALIBRATE: "keeps the allowlist and redaction code in the project". |
| 1865 | "GPL for some" is stated as fact before P0 reads the DESCRIPTION fields. | CALIBRATE: "as known at design time; confirmed in P0". |
| 1738 | "90 % complete" is a score label, not a measurable state. | See F9. |
| 1827 | "Simplicity was traded for the fact that …" is awkward. | Rewrite: "adopted a table instead of a rule because …". |

#### Three most important fixes

1. **F1:** Redefine `RawGuard` scope and the Table 1.1 range. As written, the required outputs make the cases fail, and the guard does not deliver the licensing claim.
2. **F3/F19/F20:** Make the nulls valid and reproducible. Use a tie-aware permutation null for record counts, seed the cached nulls independently of run order, and replace "exact with ties" with the N ≤ 500 and N > 500 split.
3. **F4/F6/F10:** Close the measure-layer gaps: lower-kind threshold inversion and `kappa_t` kind, full constraints for `matched_parents`, and a lint/CLI rule that fits data-free tables and shows both conditioning probabilities.
