# Applications toolkit (`krecord_kl.apps`)

The subpackage `krecord_kl.apps` turns the corrected theory into tools for record data, and runs four reproducible case studies on public data. It leaves the library itself unchanged: no file of `src/krecord_kl/` outside `apps/` differs from version 1.0.0.

**What the measure can and cannot do.** By Proposition A, the residual measure of k-record values at a threshold t depends on the parent law only through F̄(t), through s = −k ln F̄(t); Propositions A′ and E give the same for lower records (u = −k ln F(t)) and for the largest claims of a Poisson period (μ = νF̄(t)). The measure is therefore a known, data-free function of one probability. Every case study reports that probability as the domain quantity, maps its interval through the monotone measure (`docs/theory.md` §11.4), and shows with matched parents what the measure cannot tell apart. Trend detection, return levels, premiums and design sizes come from the domain methods, not from the measure.

Contents: [installation](#installation) · [data](#data) · [case studies](#case-studies) · [results](#results-of-the-full-runs) · [command line](#command-line) · [Python use](#python-use) · [costs](#costs) · [deviations from the design](#deviations-from-the-design) · [limitations](#limitations). The API reference is [api_apps.md](api_apps.md); the mathematics is [theory.md](theory.md) §11; the design is [designs/applications_design.md](designs/applications_design.md).

## Installation

```text
pip install -e ".[apps]"      # scipy >= 1.11, pandas >= 1.5, matplotlib >= 3.6, rdata >= 1.0
pytest -q                     # fast tests (library and toolkit)
pytest -q -m "slow and not data" tests/apps     # every case study on synthetic inputs
pytest -q -m data tests/apps  # with a filled data cache
```

## Data

Seven public data sets are registered in `apps.data.registry.DATASETS`. `data fetch` downloads each over HTTPS from its host only (redirects to another host or to plain HTTP are refused), caps the download size, checks CRAN's published MD5 on a first fetch, and pins the SHA-256 of every raw and processed file in `data/manifest.csv`. A later fetch verifies the pinned files; a mismatch is data drift (exit status 4) and leaves the cached files untouched unless `--accept-drift` is given. Each data set gets a card in `data/cards/<id>.md` (source, licence and where it was read, variables, size, known issues, transform, use).

| id | area | required | source | terms |
|---|---|---|---|---|
| `glass_fibres` | reliability | yes | CRAN package ismev 1.43, object `glass` | GPL (>= 2) |
| `venice` | climate | yes | CRAN package evd 2.3-7.1, object `venice2` | GPL-3 |
| `fort_collins_precip` | climate | yes | CRAN package extRemes 2.2-1, object `Fort` | GPL (>= 2) |
| `danish_fire` | insurance | yes | CRAN package fitdistrplus 1.2-6, object `danishuni` | GPL (>= 2) |
| `secura` | insurance | yes | CRAN package ReIns 1.0.16, object `secura` | GPL (>= 2) |
| `ghcn_daily` | climate | no | www.ncei.noaa.gov, to 2025-12-31 | US federal data (17 U.S.C. 105); US stations only |
| `usgs_daily` | climate | no | api.waterdata.usgs.gov, to 2025-09-30 | US federal data; provisional values may be revised |


```text
python -m krecord_kl.apps data list                  # registered sets and whether they are cached
python -m krecord_kl.apps data fetch --all            # or: data fetch venice secura ...; --required-only
python -m krecord_kl.apps data verify                 # every pinned file against its SHA-256
python -m krecord_kl.apps data show danish_fire       # card fields and manifest rows
```

The optional GHCN-Daily and USGS series need network access to `www.ncei.noaa.gov` and `api.waterdata.usgs.gov`; a USGS key, if present in the environment variable `USGS_API_KEY`, is sent in a header that is not forwarded on redirects. A case study whose optional data are missing runs without them and says so in its report and run log.

## Case studies

| Case | Seed | Data | Question | Tables | Figures |
|---|---|---|---|---|---|
| `reliability` | 20261201 | glass fibres | the fraction of fibres that break below a proof load, and which destructive design estimates it best per fibre loaded or destroyed | 1.1–1.4 | 1.1–1.3 |
| `climate` | 20261202 | Fort Collins precipitation, Venice sea level; optional GHCN-Daily TMAX and PRCP, USGS discharge | is a stationary analysis justified (primary gate), and if so: fixed-level probabilities, return levels and the chance that the current record is broken | 2.1–2.7 | 2.1–2.5 |
| `insurance` | 20261203 | Danish fire losses, Secura Re claims | ECOMOR and largest-claims treaty premiums, and the retention measure of treaty pairs (Proposition E) | 3.1–3.5 | 3.1–3.4 |
| `design` | 20261204 | none (data-free) | radii, replicate bounds, thresholds for a target measure, efficiency of records-only designs, coverage of every interval route | 4.1–4.6 | 4.1–4.6 |

Each case writes `results/apps/<case>/` with `report.md`, `tables/*.csv` (estimates and summaries only, with `tables/index.csv`), `figures/*.png` with the CSV of every plotted series (and `figures/index.csv`), `provenance.csv` (versions, git commit, SHA-256 of every input, seeds, fixed choices, start and end times) and `run_log.txt` (warnings, missing data, refit failures, timings). Every random stream is `SeedSequence(seed, spawn_key=(stable_hash(section),))`, so a section's numbers do not depend on which other sections ran.

```text
python -m krecord_kl.apps case run all                 # full sizes, into results/apps
python -m krecord_kl.apps case run climate --quick     # reduced resampling sizes
python -m krecord_kl.apps case run insurance --synthetic --quick --out /tmp/x   # no data needed
python -m krecord_kl.apps report lint                  # check every report in results/apps
```

**Quick and synthetic modes.** `--quick` reduces every resampling size by about a factor of ten (each module's docstring lists the sizes); results then differ in the Monte Carlo digits. `--synthetic` replaces each data set by a generated stand-in with the same columns; the report then carries a "SYNTHETIC DATA" heading and its numbers mean nothing about the real data.

**The report contract.** `report lint` checks, for every report: the header block (case id, kinds, synthetic flag); the seven headings Decision, Domain results, Gates, Coordinate, What the measure adds, What it cannot do, Provenance; the fixed sentence of each kind of measure used; a matched-parents (or matched-tails) figure; conditioning-probability columns in every measure table that uses a fixed or data-free threshold; well-formed gate verdicts; no absolute paths; a non-empty provenance table; and the synthetic heading where it applies. Tables carry their template: **F**, a threshold fixed before the data were fetched (`docs/designs/applications_design.md`, "Fixed Choices"); **D**, a threshold chosen from the data (for example a fitted return level), where the measure is the data-free D(k ln T) and the honest uncertainty is that of the true exceedance probability; **data-free**; or **none** for tables without a measure.

**The primary gate.** A stationary analysis is reported only for a series whose gate is not rejected: G1 (Mann–Kendall, Kendall's τ against time) and G2 (lag-1 rank autocorrelation) in one Holm family at α = 0.05, with permutation nulls (B = 9999) that respect ties, so that the smallest p-value a permutation null can give is 2/(B + 1) for the two-sided G1 and G2 and 1/(B + 1) for the one-sided dispersion test; p-values at that floor are reported as bounds. Series longer than 500 values use asymptotic nulls instead (G1: the tie-corrected normal null of Kendall's τ; G2: a normal approximation with moments from 999 permutations), so their p-values can fall below the floor. For claims, the dispersion of the yearly counts above each level joins the family. A rejection is reported as a finding, and the stationary results then appear only as a sensitivity analysis or not at all.

**The output guard.** No CSV column is a verbatim copy of the observations. `apps.report.RawGuard` is an exact-equality tripwire: it refuses a numeric column with at least 5 finite values of which at least 5, and at least half, equal observations of the loaded data exactly (also after a declared unit conversion). Columns of fewer than 5 values, such as the 3 or 4 records of a short series, are not checked. It also checks declared transforms (case study 3 declares the excesses over its thresholds) and the report text (D85): every block, extra section and caption is read, and a block is refused when at least 4 of its decimal numbers equal observations (or declared transforms) and so many matches are unlikely to be coincidences, given how dense the observations are on each number's decimal lattice (chance at most 10⁻⁴). A two-decimal p-value beside rain recorded in hundredths therefore does not count, while a list of the weakest fibre strengths, where observations are sparse, is refused. On the glass-fibre data, no block of random two-decimal numbers was refused in 12 000 trials; listings of randomly chosen observations, mostly from the dense middle of the sample, are refused with probability 0.28 at 8 values, 0.71 at 10 and 1 at 15. It does not detect undeclared transforms or unit changes, and in the text it does not read integers, numbers in exponent notation, decimals without a leading digit (.55), comma decimals (0,55) or decimals with a unit written against them (0.55GPa); a decimal at the end of a sentence is read (D96). The empirical distribution function of case study 1 is written on a grid of step 0.1, coarser than the resolution of the data, so the observations cannot be read back from it. Fixed choices and integer counts are exempted by name at each call; exact 0 and 1 are never counted as matches, because derived probabilities reach them legitimately. Observations may appear in PNG images (scatter points, quantile plots); the figure captions say so and name the source and licence.


## Command line

```text
python -m krecord_kl.apps data list [--csv]
python -m krecord_kl.apps data fetch (ID ... | --all [--required-only]) [--cache DIR] [--refresh] [--accept-drift]
python -m krecord_kl.apps data verify [--cache DIR]
python -m krecord_kl.apps data show ID [--csv]
python -m krecord_kl.apps case list
python -m krecord_kl.apps case run (ID | all) [--out DIR] [--cache DIR] [--seed N] [--quick] [--synthetic]
python -m krecord_kl.apps report lint [DIR]
python -m krecord_kl.apps coord --sample FILE --column NAME --t T [--k K] [--kind upper|lower] [--level L] [--measure N M] [--csv]
python -m krecord_kl.apps design radius --n N --m M --eps E [--csv]
python -m krecord_kl.apps design threshold --h H --n N --m M [--k K] [--parent SPEC] [--csv]
python -m krecord_kl.apps design return-period --n N --m M --k K --T T [T ...] [--csv]
```

The console script `krecord-kl-apps` is the same program. Every command prints (field, value) blocks, or CSV with `--csv`. `coord --measure` prints the Template F fields, labelled "threshold supplied by the user", with the fixed sentence of its kind; the `design` commands print data-free rows. `--parent` uses the grammar of the library's command line (`exp:RATE`, `weibull:C[,SCALE]`, `finite:A,B`, `uniform:B`, `power:C[,B]`).

| Exit status | Meaning |
|---|---|
| 0 | success, including a rejecting gate and missing optional data |
| 2 | usage or domain error, one line on stderr (for `case run`, usage errors only) |
| 3 | data missing: a required data set of the case is not cached, a requested download failed, or the manifest is empty (`data verify`) |
| 4 | data drift (`data fetch`, `data verify`) |
| 5 | `report lint` found problems |

Example (the 12 values of `tests/apps/fixtures/sample.csv`):

```text
$ python -m krecord_kl.apps coord --sample tests/apps/fixtures/sample.csv --column strength --t 1.0 --kind lower --measure 2 1
template          F
threshold         threshold supplied by the user
t                 1
k                 1
kind              lower
values            12
count             6
probability       0.5
probability_low   0.2109446382
probability_high  0.7890553618
u                 0.6931471806
u_low             0.2369187936
u_high            1.556159558
method            binomial-exact
level             0.95
n                 2
m                 1
measure           0.2323552155
measure_low       0.2064233335
measure_high      0.2803934051
cond_prob_n       0.1534264097
cond_prob_m       0.5
kappa             4.079584257
h_tot             0.4227843351
statement         For fixed n, m and k, the measure at a fixed threshold t is a function of F(t) alone, through u = −k ln F(t); it carries no information about the parent beyond F(t).
```

## Results of the full runs

Every number below is read from `results/apps/<case>/tables/*.csv` or `figures/*.csv` of the committed full runs; the reports give the complete tables and the figures. Intervals are 95 %.

### Case study 1: reliability (`results/apps/reliability/report.md`)

- Fraction of the 63 fibres that break at or below the proof load: F̂(1.0) = 0.0952 (Clopper–Pearson 0.0358–0.196); the Weibull fit gives 0.058 (0.0253–0.105). At t = 1.3: 0.238 (0.14–0.362).
- The residual measure of lower records at t = 1.0 (k = 1, (n, m) = (2, 1)) is D̄_{2,1}(u) = 0.32 (0.284–0.359), the image of the F interval; it adds no information about the fibres beyond F(1.0).
- Design: per fibre destroyed, the binomial proof test T2 and the inverse-sampling proof test T5 estimate F(t) most precisely; the record-breaking designs T3 and T4 destroy about 1 + u fibres per sequence; when F is wanted at several loads between 1 and 1.3 (relative RMSE 0.2 at each, fitted Weibull), a record-count design destroys 277 fibres whatever the number of loads, against 44 for separate inverse-sampling tests at 2 loads and 443 at 20, while one proof test to the highest load with the breaking loads recorded destroys 97; record-breaking designs that record the values of the records destroy 108 (product limit, T3) and 73 (Weibull record likelihood, T3/ML) for any number of loads (simulated at the lowest load; Tables 1.3 and 1.5, Figure 1.3; D86).
- Weibull, lognormal and gamma parents matched at F(1.0) = 0.0952 have the same measure 0.3201 but B1 lives 0.317 (weibull), 0.362 (lognormal), 0.288 (gamma).

### Case study 2: climate and hydrology (`results/apps/climate/report.md`)

- Series: Fort Collins precipitation 1900–1999 (100 years); Venice sea level 1887–2011 (125 years); Fort Collins TMAX 1895–2025 (131 years); Central Park TMAX 1869–2025 (157 years); Central Park precipitation 1869–2025 (157 years); Potomac discharge 1931–2025 (95 years).
- Primary gate: rejected for Venice sea level, Fort Collins TMAX (Holm-adjusted p = 0.0004, 0.0004 for the larger of G1 and G2); not rejected for Fort Collins precipitation, Central Park TMAX, Central Park precipitation, Potomac discharge. For Fort Collins precipitation, G2 is close: raw p = 0.028, Holm-adjusted 0.055, and 0.026–0.032 over the jitterings.
- 100-year levels (GEV, approximate parametric percentile bootstrap intervals) and the true exceedance probability at the estimate (median and 5–95 % points, nominal 0.01): Fort Collins precipitation 5.099 (3.782–7.239), 0.01 (0.003–0.029); Central Park TMAX 40.46 (39.59–41.32), 0.011 (0.0034–0.025); Central Park precipitation 188.7 (153.8–230.2), 0.011 (0.0039–0.026); Potomac discharge 387,530 ft³/s (278,300–562,350), 0.011 (0.0028–0.03). The profile-likelihood intervals (O2) are shifted upwards: 3.927–7.996, 39.79–41.79, 161.4–240.7 and 299,000–596,710 ft³/s.
- Probability that the current record is broken within 30 years (GEV; interval): Fort Collins precipitation 0.37 (0.068–0.66); Central Park TMAX 0.11 (3.2e-05–0.31); Central Park precipitation 0.15 (0.012–0.35); Potomac discharge 0.18 (0.012–0.48).
- Venice: a linear trend in location of 30.7 cm per century (J = 3; standard error 2.1 cm per century); the gate on the standardised residuals is not rejected for J = 1, 2, 3. The 2011 100-year level is 177.6 cm (167.2–188.6) with J = 3, and, under the r-largest model, the interval narrows from 27.7 cm (J = 1) to 21.4 cm (J = 3); none of the 199 bootstrap refits failed.
- Records alone: for Central Park TMAX the Gumbel location from its 6 records has standard error 0.65 °C against 0.13 °C from all 157 maxima (4.9 times larger); for Fort Collins precipitation and Potomac discharge there are fewer than 5 records and the fit is skipped.
- Power at a trend of 0.02 SD per year (N = 100): G1 1.00, record trend test (k = 3) 0.91, upper record count (k = 1) 0.10; at no trend the rejection rates are 0.054, 0.056 and 0.030 (nominal 0.05).
- The measure at the T-year level is data-free: D_{2,1}(ln 100) = 0.01454 and D_{3,1}(ln 100) = 0.06742, whatever the series.

### Case study 3: insurance (`results/apps/insurance/report.md`)

- Danish fire: gate rejected. Claim size trends with time (Kendall τ = −0.088, Holm-adjusted p = 4.2e-09), and the yearly counts of claims above the reporting threshold of 1 million DKK are over-dispersed (Holm-adjusted p ≤ 0.0005, the floor of the permutation null); at the levels 10, 20 and 50 million DKK over-dispersion is not rejected (smallest Holm-adjusted p = 0.298). The premiums are therefore reported only as a sensitivity analysis.
- Secura Re: gate rejected. Claim size trends with time (Kendall τ = 0.11, Holm-adjusted p = 0.01), and the yearly counts of claims above the reporting threshold of 1.2 million EUR are over-dispersed (Holm-adjusted p ≤ 0.0005); at the levels 2.5, 5 and 7.5 million EUR over-dispersion is not rejected (smallest Holm-adjusted p = 0.141). The premiums are therefore reported only as a sensitivity analysis.
- Danish fire, GPD above 10 million DKK: ξ̂ = 0.497 (Wald interval 0.23 to 0.764); the share of parametric bootstrap replicates with ξ ≥ 0.5 is 0.44, and at the sensitivity thresholds ξ̂ = 0.632 (u = 5), 0.684 (u = 20). ECOMOR r = 1: median annual payout 14.5 million DKK (parametric 8.43–23.4, year-block 8.6–21), mean 38.2, empirical mean 49.4. No standard deviation is reported, since the upper Wald limit of ξ (0.764) exceeds 0.5 (D76); at u = 20 the upper limit exceeds 1 and no mean is reported either.
- Secura Re, GPD above 2.5 million EUR: ξ̂ = 0.221 (Wald interval −0.0342 to 0.477); the share of parametric bootstrap replicates with ξ ≥ 0.5 is 0.01, and at the sensitivity thresholds ξ̂ = 0.107 (u = 2), −0.0849 (u = 3.5). ECOMOR r = 1: median annual payout 0.8 million EUR (parametric 0.532–1.1, year-block 0.485–1.05), mean 1.4, empirical mean 0.854.
- Retention measure of treaties (1, 2), D̄_{2,3}(μ), at the fixed levels (Garwood interval for μ mapped through the measure): Danish fire t = 10: μ̂ = 9.91 claims per year, measure 0.269 (0.265–0.27); Danish fire t = 20: μ̂ = 3.27 claims per year, measure 0.197 (0.167–0.228); Danish fire t = 50: μ̂ = 0.636 claims per year, measure 0.113 (0.102–0.135); Secura Re t = 2.5: μ̂ = 7.21 claims per year, measure 0.261 (0.25–0.267); Secura Re t = 5: μ̂ = 0.857 claims per year, measure 0.12 (0.107–0.141); Secura Re t = 7.5: μ̂ = 0.0714 claims per year, measure 0.0965 (0.0946–0.106).
- A GPD tail and a lognormal tail matched to the Danish μ(20) = 3.27 have the same retention measure for treaties (1, 2), 0.197, but median ECOMOR payouts for r = 1 of 13.7 and 7.25 million DKK.

### Case study 4: design (`results/apps/design/report.md`)

- Indistinguishability radius of (2, 1) at ε = 0.01: s = 5.802 (asymptote 7.071), where the conditioning probabilities are 0.0206 and 0.00302.
- Replicates needed to tell index 2 from 1 at s = 1 with α = β = 0.05: 27.38 residual values, 7.983 sequences with exceedance indicators, 6.268 sequences with all record values observed (R8). The simulated Neyman–Pearson test of the residual values (O3) needs 54, about twice the bound; across Table 4.2 the ratio is 1.5 to 2.2.
- Read-back of the paper's examples through the coordinate: largest relative error of the recovered F̄(t) 1.4e-12; H(0.7) = 0.21463 for Exponential(1.5), (n, m, k) = (3, 1, 2).
- Coverage of the nominal 95 % intervals over 53 cells: 3 fall short by more than 3 Monte Carlo SE, all of them failures the design meant to expose: garwood-fixed at p = 0.37, R = 50, fixed length 4: 0.425; np-bootstrap at p = 0.01, N = 50: 0.377; np-bootstrap at p = 0.01, N = 200: 0.882. Every other route covers.


## Python use

```python
import numpy as np
from krecord_kl.apps.coords import coord_from_sample
from krecord_kl.apps.transforms import measure_from_coord, retention_kl, return_period_measure
from krecord_kl.apps.checks import gate, record_count_test, record_count_orders, NullCache
from krecord_kl.apps.design import replicates_lower_bound, indistinguishability_radius, efficiency_table

x = np.random.default_rng(1).gumbel(size=100)                 # annual maxima, say
g = gate(x, time=np.arange(1926, 2026), B=9999, rng=np.random.default_rng(2), cache=NullCache())
print(g.verdict, g.adjusted)                                  # the primary gate (G1, G2, Holm)

c = coord_from_sample(x, t=3.0, k=1, kind="upper")            # exact Clopper-Pearson coordinate s
me = measure_from_coord(c, 2, 1)                              # D_{2,1}(s) with its end-point interval
print(c.prob, c.prob_ci, me.value, (me.ci_low, me.ci_high), me.cond_prob_n, me.cond_prob_m)

print(return_period_measure(3, 1, 1, 100))                    # D_{3,1}(ln 100), the same for every data set
print(retention_kl(1, 2, 3.27))                               # treaties (1, 2) at mu = 3.27 claims per year
print(indistinguishability_radius(2, 1, 0.01).s_nm)           # 5.802
print(replicates_lower_bound(2, 1, 1.0))                      # three observation schemes (R8)
```

`record_count_test` gives the four Foster–Stuart counts with exact Poisson-binomial p-values for untied data; `record_count_orders` handles observations that share a time (claims of one day or year) by random orders within each time. `apps.fitting` has the full-sample, tail, r-largest and records-only fits; `apps.extremes` the annual maxima, return levels and record-breaking probabilities; `apps.insurance` the ECOMOR and LCR simulation by the Poisson-process representation (R6, step 4). Every function is listed in [api_apps.md](api_apps.md).

## Costs

Unit costs on the current code (Windows, Python 3.11.16, numpy 2.4.6, scipy 1.17.1; the minimum over repeats, measured on 2026-12-02 with one other process running):

| Operation | Time |
|---|---|
| Weibull fit, glass fibres (N = 63) | 1.71 ms |
| scipy weibull_min.fit, same data | 14.6 ms |
| GEV fit, Fort Collins maxima (N = 100) | 6.24 ms |
| scipy genextreme.fit, same data | 51.3 ms |
| GPD tail fit, Danish losses above 10 | 26.5 ms |
| r-largest GEV fit, Venice (125 years, J = 3, trend) | 286 ms |
| records-only Weibull fit with times (R = 5 sequences) | 9.23 ms |
| D_past, one value | 98.1 µs |
| G1 permutation null, N = 100, per permutation (9999 batched) | 130 µs |
| spliced-GPD cumhaz_inv, per value (10^6 vectorised) | 115 ns |

The Weibull, Gumbel and GEV fits are the toolkit's own maximum-likelihood fits (a profile score for the Weibull shape; L-BFGS-B with the analytic gradient from an L-moment start for the GEV). They replace the generic scipy fits for speed; `tests/apps/test_fitting.py` checks that they never reach a lower log-likelihood than scipy (largest difference found 7 × 10⁻⁸). Before vectorisation the r-largest fit took 4.2 s and the records-only fit 99 ms.

**Full runs** (commit a57b947, code tree clean, 6 December 2026, after the fourth review round, the four cases run concurrently on the 8-core Windows host): reliability 1579 s, climate 468 s, insurance 202 s, design 1212 s; the simulated sizes of the multi-load table take most of the reliability run, and the coverage simulations most of the design run. At commit 6911342 (the same day, before the fourth round) they took 1644, 504, 222 and 1257 s. At commit c01a9a6 (3 December, same host, under heavier load) they took 1904, 947, 387 and 2552 s. At commit 19ac045 (2-core Linux) they took 532, 308, 221 and 602 s. At commit 7ab5e5e (8 cores, Windows) they took 955, 525, 249 and 1109 s; at commit 336e052, before the second review round, they took 997, 1038, 276 and 1050 s, and at commit f7667e9, before the first, 579, 819, 171 and 682 s; the increase over f7667e9 is expected from the Newton steps that now end every fit and from the four starts of the records-only fit. The climate case takes about half as long since the fitting changes of the second review round; the cause was not profiled. Timings of concurrent runs vary with the load of the machine. The design estimated 209, 555, 76 and 854 s for single runs.

## Deviations from the design

The design is `docs/designs/applications_design.md` (version 3). The implementation departs from it as follows; each departure is tested.

1. **Output guard.** The design refuses a column whose values match observations. The rule implemented is: at least 5 finite values, of which at least 5 and at least half equal observations exactly (D65; the floor was 20 values until the review round of 2 December 2026). The fraction keeps coarsely rounded data (two decimals) from matching unrelated summaries by coincidence. Exact 0 and 1 are never match targets, since derived probabilities reach them (a survival function beyond a fitted end-point, a Clopper–Pearson bound with no exceedances). Fixed choices and integer counts are exempted by name.
2. **Fits.** `fit_parent` uses the toolkit's own maximum-likelihood fits for the Weibull, Gumbel and GEV families instead of `scipy.stats` generic fits (section [Costs](#costs)); they are tested against scipy.
3. **Convergence.** A fit is accepted when the observed information is positive definite and the Newton decrement is below 10⁻⁶, after safeguarded Newton steps from the optimiser's point (D62). The optimiser's own success flag does not decide convergence (for the GEV it only triggers a Nelder–Mead restart): L-BFGS-B can stop on line-search precision at an optimum (Venice, J = 3 with trend), which the design's rule reported as non-convergence. The earlier gradient rule, max|∂ℓ/∂θ| < 10⁻³(1 + |ℓ|), depended on the units of the data and was replaced. The finite-difference steps behind the decrement and the standard errors follow each parameter's curvature (D69), so the verdict and the standard errors are the same under a shift of origin or a change of unit; the GEV, GPD and r-largest likelihoods use log1p near ξ = 0.
4. **Record counts of claims.** Claims that share a date (Danish) or a year (Secura) have no recorded order, and the Secura rows are sorted by size. Their record counts use `record_count_orders`: rows sorted by time, 200 random orders within each time, the median count and the largest p-value (as for G2). The design named `record_count_test`, which reads the rows in file order.
5. **Figure 2.1** plots the cumulative record counts against the number of years read (forward from the first year, backward from the last), so that both directions share one null band.
6. **Fixed levels without exceedances.** Where F̄(t) = 0 in the sample, or t lies beyond the fitted upper end-point, Table 2.4 prints "no exceedances" or "t beyond the fitted upper end-point" and no measure, as the design asks for claims (Table 3.3).
7. **Command line.** `data verify` returns 3 (data missing) when the manifest is empty; for `case run` only usage errors return 2, and any other failure keeps its traceback.
8. **Synthetic Fort Collins series.** The generated daily amounts were scaled up (gamma scale 0.5 instead of 0.25) so that the synthetic annual maxima reach the fixed levels and every code path runs.
9. **Optional items.** O1 (a single-file HTML edition of the four reports: `scripts/build_reports_html.py`), O2 for the return levels (profile-likelihood intervals in Table 2.5, D80) and O3 (the simulated Neyman–Pearson size in Table 4.2, D79) were added on 3 December 2026; O4 was part of the first runs. Profile intervals of the premiums (the rest of O2) were not made: a premium is a Monte Carlo median, not a smooth function of the parameters.
10. **Full runs.** The committed full runs (2026-12-06, code commit a57b947, code tree clean) ran as four concurrent processes on an 8-core machine, so their run-log timings include contention.
11. **Records-only fits.** The design starts L-BFGS-B once, from the exponential closed form (Weibull shape 1). `fit_from_records` now starts the Weibull fit at shapes 1, 2, 5 and 10 with the scale at the median record value, polishes the best start with Nelder–Mead and ends with Newton steps (D63); the single start stopped far from the optimum in a fifth to a quarter of the T3/ML replicates.
12. **Failed fits in the design study.** `DesignRun` has fields `n_failed` and `n_too_few`, not in the design: fits that raise or do not converge, and replicates with fewer than 5 record values, are counted separately, excluded from their row and named in the basis column (D64, D73).
13. **ECDF grid.** The design writes the Clopper–Pearson band of Figure 1.1 on a 200-point grid; the CSV uses a grid of step 0.1, coarser than the resolution of the data, so that the observations cannot be read back from it (D66).
14. **Short series.** `gate` omits G2, with a note, for fewer than 4 observations, where the lag-1 rank correlation is not defined; the design omits it only when no observation has a time of its own.
15. **Second GEV start.** The design does not fix the starts of the GEV fit. `fit_parent` runs a second start from ξ = +0.05 and from ξ = −0.05 and keeps the better fit (D70); a start at ξ = 0 does not move, since the objective is flat in ξ inside its Gumbel branch.
16. **r-largest start.** The design names `scipy.stats.genextreme.fit` of the annual maxima as the start of the r-largest fit. The toolkit's own GEV fit of the maxima is used instead, with scipy's start as a fallback (D71): scipy's start reached ξ near −4 on some bootstrap samples, and those refits failed.
17. **Failed bootstrap refits.** The design does not say what a bootstrap does with a refit that does not converge. Every bootstrap excludes it and the tables count it: `return_levels.csv`, `venice_rlargest.csv` (with a note when more than 5 % fail, the rule of `coord_from_fit`) and `premiums.csv` (per scheme) (D72).
18. **Tie convention of the lower kind.** The design states the convention for samples (upper x > t, lower x ≤ t). Record counts and the pass-t rule of the lower kind now follow it too: a lower record value equal to t lies beyond t (D75).
19. **Heavy-tail rules.** The design switches the moment rules of the premiums on ξ̂. The insurance case switches them on the upper 95 % Wald limit of ξ as well (D76).

## Limitations

- **The measure itself.** At a fixed threshold it is a known function of one probability (Propositions A, A′, E). Every case study therefore gets its information from that probability and from the domain methods; the measure adds an interpretable, data-free scale and the conditioning probabilities, not new evidence about the parent.
- **One series, few records.** A series of N values has about ln N + 0.58 records, so record statistics have little power against trends (Figure 2.2), and records-only fits are imprecise (Table 2.7).
- **Stationarity.** The primary gate tests monotone trend and lag-1 dependence only; a series can pass it and still change in ways the gate does not test. Station moves and inhomogeneities are not corrected; the Potomac record is affected by regulation and withdrawals upstream.
- **Claims.** The Poisson model ignores dependence between claims from one event; the year-block intervals are printed beside the model intervals for that reason. The GPD thresholds (10 M DKK for the Danish claims, the level McNeil (1997) chose from a mean-excess plot; €2.5 M for Secura, near the knot of the exponential–Pareto mixture of Beirlant et al. (2004, §6.2.4, p. 198), the order statistic X_{n−95,n} = €2.58 M, where k̂ = 95 minimises the estimated asymptotic mean squared error of the Hill estimator (§6.2.2, Figure 6.12(b))) were fixed before the fits, not selected by a formal procedure here (McNeil's choice was checked against his text: his mean excess plot straightens above 10 and perhaps again above 20 million DKK, pp. 127–130, and he also discusses thresholds between 4 and 10, p. 132; the Secura knot was checked against the book on 6 December 2026, pp. 192–198, and X_{n−95,n} computed from the 371 claims; the book places the change of slope of the mean excess plot behind 2,500,000 EUR, p. 189, and its Tables 6.1 and 6.2 are reproduced from the cached data, `tests/apps/test_secura_book.py`); the sensitivity runs use 5 and 20 M DKK and €2.0 M and €3.5 M, and the Danish ξ̂ lies close to 0.5, where the variance of the payouts becomes infinite.
- **Rounded data.** The record-count (Poisson) coordinate assumes a continuous parent: on rounded data ties among the record values shorten the count and bias the interval, so `coord_from_sequences` then labels it 'poisson (tied records)', adds a note and warns (D92); the stopping-count coordinate stays valid. At a fixed level that sits on an atom of rounded data the empirical F̄(t) depends on the tie convention; `fixed_levels.csv` counts the maxima equal to t and gives the range over jitterings within the resolution (D91; Central Park TMAX at 35 °C, on the whole-degree Fahrenheit grid).
- **Approximate intervals.** Return-level and record-breaking intervals are parametric percentile bootstrap intervals; case study 4 checks the coverage of the 100-year GEV level from 100 values only roughly (Table 4.4).
