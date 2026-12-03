---
case_id: insurance
kinds: poisson
synthetic: false
---

# Case study 3: ECOMOR and largest-claims treaties

## Decision

The treaty order r through its expected annual cost and spread, and ECOMOR against LCR (Table 3.4). Danish fire: xi-hat = 0.497 (95 % Wald interval 0.23 to 0.764) above 10 million DKK; gate rejected. Secura Re: xi-hat = 0.221 (95 % Wald interval -0.0343 to 0.477) above 2.5 million EUR; gate rejected. Because the gate rejects for Danish fire and Secura Re, the premiums are reported only as a sensitivity analysis.


## Domain results

**Table `tables/data_cards.csv`.** Data cards of the two portfolios: claims, periods, reporting threshold, inflation basis, ties in time and in size, licence.

| portfolio | claims | periods | first_year | last_year | reporting_threshold | unit | inflation_basis | claims_sharing_a_time | tied_sizes | licence |
|---|---|---|---|---|---|---|---|---|---|---|
| Danish fire | 2167 | 11 | 1980 | 1990 | 1 | million DKK | 1985 values (adjusted by the source) | 948 | 746 | GPL (>= 2) (package DESCRIPTION) |
| Secura Re | 371 | 14 | 1988 | 2001 | 1.2 | million EUR | inflation-corrected by the source | 371 | 2 | GPL (>= 2) (package DESCRIPTION) |

![Mean excess against threshold on a 50-point grid (a, c) and GPD quantile plots of the excesses above the fixed threshold (b, d; observations drawn in the image only, sources as in the data cards, GPL >= 2).](figures/tail_fit.png)

*Figure `figures/tail_fit.png`.* Mean excess against threshold on a 50-point grid (a, c) and GPD quantile plots of the excesses above the fixed threshold (b, d; observations drawn in the image only, sources as in the data cards, GPL >= 2).

- **Danish fire** (2167 claims in 11 years, nu-hat = 197 per year). ECOMOR r = 1: median 14.53 million DKK, mean 38.2; r = 5: median 66.78. Empirical mean yearly ECOMOR payout for r = 1: 49.36. variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment).
- **Secura Re** (371 claims in 14 years, nu-hat = 26.5 per year). ECOMOR r = 1: median 0.7999 million EUR, mean 1.401; r = 5: median 4.549. Empirical mean yearly ECOMOR payout for r = 1: 0.8537. fourth moment may be infinite (upper limit of xi >= 0.25).


## Gates

One Holm family per portfolio at alpha = 0.05: G1 (Kendall's tau between claim size and time), G2 (lag-1 rank autocorrelation; Danish only, the largest p-value over random orders of claims that share a date) and the dispersion test of the yearly counts above each level.
Verdict (Danish fire): rejected
- G1 Mann-Kendall: statistic -0.08842, p = 6.969e-10, Holm-adjusted 4.181e-09
- G2 lag-1 rank autocorrelation: statistic 0.01292, p = 0.5118, Holm-adjusted 1
- dispersion above 1: statistic 48.58, p = 0.0001, Holm-adjusted 0.0005
- dispersion above 10: statistic 8.367, p = 0.6012, Holm-adjusted 1
- dispersion above 20: statistic 17.17, p = 0.0745, Holm-adjusted 0.298
- dispersion above 50: statistic 7.143, p = 0.912, Holm-adjusted 1

Verdict (Secura Re): rejected
- G1 Mann-Kendall: statistic 0.1109, p = 0.0026, Holm-adjusted 0.0104
- dispersion above 1.2: statistic 54.7, p = 0.0001, Holm-adjusted 0.0005
- dispersion above 2.5: statistic 20.29, p = 0.0884, Holm-adjusted 0.1768
- dispersion above 5: statistic 23, p = 0.0469, Holm-adjusted 0.1407
- dispersion above 7.5: statistic 13, p = 1, Holm-adjusted 1
- note: G2 omitted: no observation has a time of its own

**Table `tables/gates.csv`.** Gate tests with raw and Holm-adjusted p-values, whether each test rejects at the Holm-adjusted level (test_rejects) and the verdict of the portfolio's family (verdict), followed by the descriptive record counts (k = 1, 2, 5; forward and backward), which do not enter the verdict.

| portfolio | test | statistic | p_value | holm_adjusted | null | test_rejects | verdict | role | expected |
|---|---|---|---|---|---|---|---|---|---|
| Danish fire | G1 Mann-Kendall | -0.08842 | 6.969e-10 | 4.181e-09 | asymptotic | yes | rejected | gate |  |
| Danish fire | G2 lag-1 rank autocorrelation | 0.01292 | 0.5118 | 1 | asymptotic | no | rejected | gate |  |
| Danish fire | dispersion above 1 | 48.58 | 0.0001 | 0.0005 | conditional-mc | yes | rejected | gate |  |
| Danish fire | dispersion above 10 | 8.367 | 0.6012 | 1 | conditional-mc | no | rejected | gate |  |
| Danish fire | dispersion above 20 | 17.17 | 0.0745 | 0.298 | conditional-mc | no | rejected | gate |  |
| Danish fire | dispersion above 50 | 7.143 | 0.912 | 1 | conditional-mc | no | rejected | gate |  |
| Danish fire | records upper forward k=1 (random within-time orders) | 8 | 1 |  | permutation |  |  | descriptive | 8.259 |
| Danish fire | records upper backward k=1 (random within-time orders) | 8 | 1 |  | permutation |  |  | descriptive | 8.259 |
| Danish fire | records upper forward k=2 (random within-time orders) | 15 | 0.992 |  | permutation |  |  | descriptive | 14.52 |
| Danish fire | records upper backward k=2 (random within-time orders) | 11 | 0.564 |  | permutation |  |  | descriptive | 14.52 |
| Danish fire | records upper forward k=5 (random within-time orders) | 27 | 0.504 |  | permutation |  |  | descriptive | 30.88 |
| Danish fire | records upper backward k=5 (random within-time orders) | 31 | 1 |  | permutation |  |  | descriptive | 30.88 |
| Secura Re | G1 Mann-Kendall | 0.1109 | 0.0026 | 0.0104 | permutation | yes | rejected | gate |  |
| Secura Re | dispersion above 1.2 | 54.7 | 0.0001 | 0.0005 | conditional-mc | yes | rejected | gate |  |
| Secura Re | dispersion above 2.5 | 20.29 | 0.0884 | 0.1768 | conditional-mc | no | rejected | gate |  |
| Secura Re | dispersion above 5 | 23 | 0.0469 | 0.1407 | conditional-mc | no | rejected | gate |  |
| Secura Re | dispersion above 7.5 | 13 | 1 | 1 | conditional-mc | no | rejected | gate |  |
| Secura Re | records upper forward k=1 (random within-time orders) | 4 | 1 |  | permutation |  |  | descriptive | 6.495 |
| Secura Re | records upper backward k=1 (random within-time orders) | 12 | 0.612 |  | permutation |  |  | descriptive | 6.495 |
| Secura Re | records upper forward k=2 (random within-time orders) | 7 | 1 |  | permutation |  |  | descriptive | 10.99 |
| Secura Re | records upper backward k=2 (random within-time orders) | 18 | 0.391 |  | permutation |  |  | descriptive | 10.99 |
| Secura Re | records upper forward k=5 (random within-time orders) | 16 | 0.926 |  | permutation |  |  | descriptive | 22.06 |
| Secura Re | records upper backward k=5 (random within-time orders) | 27 | 0.885 |  | permutation |  |  | descriptive | 22.06 |


## Coordinate

**Table `tables/retention.csv`.** At each retention level t (fixed in advance): claims above t, the expected number of claims above t per year mu with its Garwood interval (Poisson model) and year-block interval (approximate), F-bar(t) among the claims with its Clopper-Pearson interval, the model mu, and the retention measure D-bar_{r+1,r'+1}(mu) of treaties r and r' (Proposition E) with its end-point interval and the conditioning probabilities P(G_{r+1} < mu) and P(G_{r'+1} < mu). (Template F: threshold fixed in advance)

| portfolio | t | claims_above | mu | mu_low | mu_high | mu_yearblock_low | mu_yearblock_high | F_bar | F_bar_low | F_bar_high | mu_model | r | r_prime | measure | measure_low | measure_high | cond_prob_n | cond_prob_m | note |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Danish fire | 10 | 109 | 9.909 | 8.136 | 11.95 | 8.727 | 11.64 | 0.0503 | 0.04148 | 0.06036 | 9.909 | 1 | 2 | 0.269 | 0.2654 | 0.2701 | 0.9995 | 0.997 |  |
| Danish fire | 10 | 109 | 9.909 | 8.136 | 11.95 | 8.727 | 11.64 | 0.0503 | 0.04148 | 0.06036 | 9.909 | 2 | 3 | 0.1721 | 0.1652 | 0.1749 | 0.997 | 0.989 |  |
| Danish fire | 10 | 109 | 9.909 | 8.136 | 11.95 | 8.727 | 11.64 | 0.0503 | 0.04148 | 0.06036 | 9.909 | 5 | 6 | 0.06839 | 0.05691 | 0.07766 | 0.9294 | 0.864 |  |
| Danish fire | 20 | 36 | 3.273 | 2.292 | 4.531 | 2.091 | 4.455 | 0.01661 | 0.01166 | 0.02293 | 3.357 | 1 | 2 | 0.1967 | 0.1666 | 0.2278 | 0.8381 | 0.6351 |  |
| Danish fire | 20 | 36 | 3.273 | 2.292 | 4.531 | 2.091 | 4.455 | 0.01661 | 0.01166 | 0.02293 | 3.357 | 2 | 3 | 0.09986 | 0.08149 | 0.123 | 0.6351 | 0.4136 |  |
| Danish fire | 20 | 36 | 3.273 | 2.292 | 4.531 | 2.091 | 4.455 | 0.01661 | 0.01166 | 0.02293 | 3.357 | 5 | 6 | 0.02465 | 0.02013 | 0.03167 | 0.1139 | 0.04918 |  |
| Danish fire | 50 | 7 | 0.6364 | 0.2559 | 1.311 | 0.2727 | 1 | 0.00323 | 0.0013 | 0.006644 | 0.6577 | 1 | 2 | 0.1132 | 0.1018 | 0.1345 | 0.134 | 0.02686 |  |
| Danish fire | 50 | 7 | 0.6364 | 0.2559 | 1.311 | 0.2727 | 1 | 0.00323 | 0.0013 | 0.006644 | 0.6577 | 2 | 3 | 0.0542 | 0.04895 | 0.06452 | 0.02686 | 0.00413 |  |
| Danish fire | 50 | 7 | 0.6364 | 0.2559 | 1.311 | 0.2727 | 1 | 0.00323 | 0.0013 | 0.006644 | 0.6577 | 5 | 6 | 0.01426 | 0.01319 | 0.01641 | 5.363e-05 | 4.817e-06 |  |
| Secura Re | 2.5 | 101 | 7.214 | 5.876 | 8.766 | 5.5 | 9.071 | 0.2722 | 0.2276 | 0.3206 | 7.214 | 1 | 2 | 0.2612 | 0.2495 | 0.2672 | 0.994 | 0.9748 |  |
| Secura Re | 2.5 | 101 | 7.214 | 5.876 | 8.766 | 5.5 | 9.071 | 0.2722 | 0.2276 | 0.3206 | 7.214 | 2 | 3 | 0.1586 | 0.1439 | 0.1684 | 0.9748 | 0.9287 |  |
| Secura Re | 2.5 | 101 | 7.214 | 5.876 | 8.766 | 5.5 | 9.071 | 0.2722 | 0.2276 | 0.3206 | 7.214 | 5 | 6 | 0.05022 | 0.04054 | 0.06126 | 0.7258 | 0.5817 |  |
| Secura Re | 5 | 12 | 0.8571 | 0.4429 | 1.497 | 0.2143 | 1.571 | 0.03235 | 0.01682 | 0.05582 | 0.6086 | 1 | 2 | 0.12 | 0.1073 | 0.1406 | 0.2119 | 0.05599 |  |
| Secura Re | 5 | 12 | 0.8571 | 0.4429 | 1.497 | 0.2143 | 1.571 | 0.03235 | 0.01682 | 0.05582 | 0.6086 | 2 | 3 | 0.05744 | 0.05147 | 0.06758 | 0.05599 | 0.01145 |  |
| Secura Re | 5 | 12 | 0.8571 | 0.4429 | 1.497 | 0.2143 | 1.571 | 0.03235 | 0.01682 | 0.05582 | 0.6086 | 5 | 6 | 0.01493 | 0.0137 | 0.01705 | 0.0002657 | 3.201e-05 |  |
| Secura Re | 7.5 | 1 | 0.07143 | 0.001808 | 0.398 | 0 | 0.2143 | 0.002695 | 6.824e-05 | 0.01493 | 0.1242 | 1 | 2 | 0.09653 | 0.09459 | 0.106 | 0.002433 | 5.758e-05 |  |
| Secura Re | 7.5 | 1 | 0.07143 | 0.001808 | 0.398 | 0 | 0.2143 | 0.002695 | 6.824e-05 | 0.01493 | 0.1242 | 2 | 3 | 0.04655 | 0.04567 | 0.05086 | 5.758e-05 | 1.024e-06 |  |
| Secura Re | 7.5 | 1 | 0.07143 | 0.001808 | 0.398 | 0 | 0.2143 | 0.002695 | 6.824e-05 | 0.01493 | 0.1242 | 5 | 6 | 0.0127 | 0.01252 | 0.01358 | 1.735e-10 | 1.768e-12 |  |

![Data-free retention measure of three treaty pairs against mu (Proposition E), with each portfolio's estimated mu(t) at the fixed retention levels and its Garwood interval.](figures/retention_kl.png)

*Figure `figures/retention_kl.png`.* Data-free retention measure of three treaty pairs against mu (Proposition E), with each portfolio's estimated mu(t) at the fixed retention levels and its Garwood interval.

Retention levels with no exceedances print 'no exceedances' and no measure.


## What the measure adds

At a retention level defined by its expected exceedance count mu, the retention measure of treaties r and r' is D-bar_{r+1,r'+1}(mu) for every claim-size law (Proposition E): an exact, distribution-free reading under Poisson claim counts independent of the sizes (Table 3.3, Figure 3.3).

> For fixed treaty orders, the retention measure at a fixed level t is a function of μ(t) = νF̄(t) alone, the expected number of claims above t per period; it carries no information about the claim-size law beyond μ(t), and it assumes Poisson claim counts independent of the claim sizes.


## What it cannot do

Two tails with the same mu(20) have identical retention measures but different ECOMOR premiums (Table 3.5, Figure 3.4): the measure says nothing about the size of the payouts. Claims from one fire may be dependent, which the Poisson model ignores; the year-block intervals are printed beside the Poisson-model ones for that reason.


## sensitivity: stationarity or Poisson counts rejected

**Table `tables/premiums.csv`.** Expected annual payout (none where xi or the upper 95 % Wald limit of xi, column xi_upper_rule, reaches 1), standard deviation (none where xi or that limit reaches 0.5), median and 90 % quantile with standard errors, the parametric and year-block bootstrap intervals of the median, P(N < r + 1) (a period with fewer than r + 1 claims has retention 0, so the ECOMOR treaty pays the sum of its claims), and the mean of the empirical yearly payouts, for ECOMOR and LCR treaties of order r = 1-10; then the threshold-sensitivity runs. The main rows give the number B of bootstrap replicates and how many parametric and year-block refits failed or did not converge; those are excluded from the intervals.

| portfolio | threshold | run | r | treaty | mean | sd | median | q90 | mc_se_mean | mc_se_median | p_fewer | xi | xi_upper_rule | note | median_param_low | median_param_high | median_yearblock_low | median_yearblock_high | empirical_mean_payout | xi_low | xi_high | frac_param_xi_ge_0_5 | frac_param_xi_ge_1 | frac_yearblock_xi_ge_0_5 | bootstrap_B | bootstrap_failed_param | bootstrap_failed_yearblock |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Danish fire | 10 | main | 1 | ecomor | 38.2 |  | 14.53 | 82.95 |  | 0.05605 | 5.504e-84 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 8.431 | 23.44 | 8.597 | 21.01 | 49.36 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 1 | lcr | 73.02 |  | 48.61 | 130.5 |  | 0.08219 | 5.504e-84 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 35.85 | 68.01 | 37.74 | 61.84 | 80.06 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 2 | ecomor | 57.48 |  | 30.84 | 119.8 |  | 0.08563 | 5.449e-82 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 19.14 | 48.08 | 19.78 | 43.66 | 62.93 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 2 | lcr | 107.8 |  | 80.88 | 183.3 |  | 0.1263 | 5.449e-82 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 61.7 | 110 | 64.43 | 100.1 | 110.8 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 3 | ecomor | 72.04 |  | 44.42 | 143.9 |  | 0.1109 | 3.596e-80 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 28.96 | 67.26 | 30.3 | 61.2 | 74.54 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 3 | lcr | 133 |  | 105.4 | 218 |  | 0.1408 | 3.596e-80 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 82.51 | 140.2 | 85.24 | 128 | 134.7 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 4 | ecomor | 84.15 |  | 56.2 | 162.3 |  | 0.1208 | 1.78e-78 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 38 | 83.24 | 39.8 | 75.36 | 84.19 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 4 | lcr | 153.3 |  | 125.7 | 244.7 |  | 0.1502 | 1.78e-78 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 99.76 | 164.5 | 102.6 | 151 | 154.7 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 5 | ecomor | 94.86 |  | 66.78 | 177.6 |  | 0.127 | 7.051e-77 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 46.6 | 96.66 | 49.33 | 87.66 | 93.76 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 5 | lcr | 170.6 |  | 143 | 266.6 |  | 0.1591 | 7.051e-77 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 114.4 | 184.9 | 117.9 | 170.4 | 172.4 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 6 | ecomor | 104.7 |  | 76.58 | 191.2 |  | 0.1402 | 2.327e-75 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 55.09 | 109.7 | 58.1 | 98.74 | 106.2 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 6 | lcr | 185.8 |  | 158.4 | 285.1 |  | 0.1764 | 2.327e-75 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 127.4 | 202.6 | 131.2 | 186.9 | 188.1 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 7 | ecomor | 113.8 |  | 85.6 | 203.5 |  | 0.1496 | 6.583e-74 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 63.22 | 121.3 | 66.64 | 108.8 | 116.7 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 7 | lcr | 199.3 |  | 172.1 | 301.4 |  | 0.179 | 6.583e-74 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 139.5 | 218.1 | 143.5 | 202.4 | 201.8 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 8 | ecomor | 122.6 |  | 94.43 | 214.4 |  | 0.1531 | 1.63e-72 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 70.55 | 132.7 | 75.03 | 118.6 | 124.5 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 8 | lcr | 211.5 |  | 184.4 | 316.1 |  | 0.1871 | 1.63e-72 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 149.9 | 231.8 | 154.8 | 216.5 | 213.9 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 9 | ecomor | 130.9 |  | 102.9 | 224.8 |  | 0.1599 | 3.586e-71 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 77.4 | 142.3 | 83 | 127.2 | 133.3 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 9 | lcr | 222.6 |  | 195.7 | 329.4 |  | 0.2067 | 3.586e-71 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 159.2 | 244.5 | 164.9 | 229.4 | 225.1 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 10 | ecomor | 139 |  | 111.1 | 235.1 |  | 0.1732 | 7.102e-70 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 84.13 | 151.5 | 90.69 | 136 | 140.7 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 10 | main | 10 | lcr | 232.8 |  | 206.1 | 341.5 |  | 0.2 | 7.102e-70 | 0.497 | 0.7641 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 168.7 | 255.9 | 174.3 | 241.2 | 235.3 | 0.2299 | 0.7641 | 0.4372 | 0 | 0.5126 | 199 | 0 | 0 |
| Danish fire | 5 | threshold sensitivity | 1 | ecomor | 66.4 |  | 18.01 | 123.8 |  | 0.0706 | 5.504e-84 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 1 | lcr | 104.5 |  | 54.3 | 179.8 |  | 0.1188 | 5.504e-84 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 2 | ecomor | 91.25 |  | 37.65 | 174.7 |  | 0.1251 | 5.449e-82 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 2 | lcr | 142.6 |  | 88.29 | 242.7 |  | 0.1566 | 5.449e-82 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 3 | ecomor | 108.2 |  | 53.12 | 204 |  | 0.1413 | 3.596e-80 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 3 | lcr | 168.3 |  | 113 | 279.6 |  | 0.1826 | 3.596e-80 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 4 | ecomor | 121.5 |  | 65.71 | 225.9 |  | 0.163 | 1.78e-78 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 4 | lcr | 188.3 |  | 132.9 | 306.7 |  | 0.1999 | 1.78e-78 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 5 | ecomor | 132.7 |  | 76.82 | 242.1 |  | 0.1775 | 7.051e-77 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 5 | lcr | 205 |  | 149.6 | 328.4 |  | 0.2151 | 7.051e-77 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 6 | ecomor | 142.5 |  | 86.52 | 256.2 |  | 0.1815 | 2.327e-75 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 6 | lcr | 219.5 |  | 164.1 | 346.6 |  | 0.2226 | 2.327e-75 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 7 | ecomor | 151.3 |  | 95.31 | 268.2 |  | 0.181 | 6.583e-74 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 7 | lcr | 232.3 |  | 177.1 | 362 |  | 0.2288 | 6.583e-74 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 8 | ecomor | 159.2 |  | 103.3 | 278.8 |  | 0.1922 | 1.63e-72 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 8 | lcr | 243.9 |  | 188.8 | 375.6 |  | 0.2347 | 1.63e-72 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 9 | ecomor | 166.5 |  | 110.7 | 288.3 |  | 0.2067 | 3.586e-71 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 9 | lcr | 254.4 |  | 199.6 | 388 |  | 0.2166 | 3.586e-71 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 10 | ecomor | 173.3 |  | 117.6 | 297.2 |  | 0.2123 | 7.102e-70 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 5 | threshold sensitivity | 10 | lcr | 264.2 |  | 209.5 | 399.4 |  | 0.2252 | 7.102e-70 | 0.6315 | 0.8503 | infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 1 | ecomor |  |  | 14.25 | 105.2 |  | 0.06014 | 5.504e-84 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 1 | lcr |  |  | 46.77 | 154.5 |  | 0.08929 | 5.504e-84 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 2 | ecomor |  |  | 29.32 | 145.3 |  | 0.092 | 5.449e-82 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 2 | lcr |  |  | 77.67 | 208.2 |  | 0.1297 | 5.449e-82 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 3 | ecomor |  |  | 41.41 | 168.7 |  | 0.1099 | 3.596e-80 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 3 | lcr |  |  | 101.5 | 241.8 |  | 0.1424 | 3.596e-80 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 4 | ecomor |  |  | 52.14 | 186 |  | 0.1271 | 1.78e-78 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 4 | lcr |  |  | 121.6 | 267 |  | 0.1591 | 1.78e-78 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 5 | ecomor |  |  | 62.17 | 199.9 |  | 0.1404 | 7.051e-77 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 5 | lcr |  |  | 139.1 | 288.1 |  | 0.1687 | 7.051e-77 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 6 | ecomor |  |  | 71.84 | 212.3 |  | 0.1481 | 2.327e-75 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 6 | lcr |  |  | 154.7 | 306.3 |  | 0.1661 | 2.327e-75 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 7 | ecomor |  |  | 81.3 | 223.9 |  | 0.1513 | 6.583e-74 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 7 | lcr |  |  | 168.8 | 322.7 |  | 0.1679 | 6.583e-74 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 8 | ecomor |  |  | 90.51 | 235.1 |  | 0.1595 | 1.63e-72 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 8 | lcr |  |  | 181.5 | 337.1 |  | 0.1888 | 1.63e-72 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 9 | ecomor |  |  | 99.38 | 245.9 |  | 0.1694 | 3.586e-71 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 9 | lcr |  |  | 193 | 350.4 |  | 0.1968 | 3.586e-71 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 10 | ecomor |  |  | 107.9 | 255.7 |  | 0.1644 | 7.102e-70 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |
| Danish fire | 20 | threshold sensitivity | 10 | lcr |  |  | 203.6 | 362.5 |  | 0.2015 | 7.102e-70 | 0.6842 | 1.223 | expected payout may be infinite (upper limit of xi >= 1); infinite variance (xi >= 0.5) |  |  |  |  |  |  |  |  |  |  |  |  |  |

*60 further rows in the CSV.*

**Table `tables/matched_tails.csv`.** A GPD tail (xi = 0.497) and a lognormal tail (sigma = 1) matched to the Danish mu(20) = 3.273 claims per year: identical retention measures (Proposition E), different ECOMOR premiums. The conditioning probabilities are those of the pair (1, 2). (Template F: threshold fixed in advance)

| family | xi_rule | mu_at_20 | r | ecomor_median | ecomor_mean | note | retention_12 | retention_23 | retention_56 | cond_prob_n | cond_prob_m |
|---|---|---|---|---|---|---|---|---|---|---|---|
| genpareto | 0.497 | 3.273 | 1 | 13.67 | 36.39 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| genpareto | 0.497 | 3.273 | 2 | 29.23 | 54.72 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| genpareto | 0.497 | 3.273 | 3 | 42.06 | 68.45 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| genpareto | 0.497 | 3.273 | 4 | 53.11 | 79.9 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| genpareto | 0.497 | 3.273 | 5 | 63 | 89.93 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| genpareto | 0.497 | 3.273 | 6 | 72.09 | 98.97 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| genpareto | 0.497 | 3.273 | 7 | 80.37 | 107.2 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| genpareto | 0.497 | 3.273 | 8 | 88.07 | 114.9 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| genpareto | 0.497 | 3.273 | 9 | 95.32 | 122.1 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| genpareto | 0.497 | 3.273 | 10 | 102.2 | 129 | variance may be infinite (upper limit of xi >= 0.5); Monte Carlo error unstable (infinite fourth moment) | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| lognormal | 0 | 3.273 | 1 | 7.25 | 12.68 |  | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| lognormal | 0 | 3.273 | 2 | 16.47 | 22.56 |  | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| lognormal | 0 | 3.273 | 3 | 24.93 | 31.21 |  | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| lognormal | 0 | 3.273 | 4 | 32.83 | 39.15 |  | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| lognormal | 0 | 3.273 | 5 | 40.2 | 46.58 |  | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| lognormal | 0 | 3.273 | 6 | 47.17 | 53.59 |  | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| lognormal | 0 | 3.273 | 7 | 53.94 | 60.33 |  | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| lognormal | 0 | 3.273 | 8 | 60.44 | 66.79 |  | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| lognormal | 0 | 3.273 | 9 | 66.71 | 73.05 |  | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |
| lognormal | 0 | 3.273 | 10 | 72.77 | 79.1 |  | 0.1967 | 0.09986 | 0.02465 | 0.8381 | 0.6351 |

![Median annual payout of ECOMOR and LCR treaties against the order r (lines), with the parametric bootstrap band (shaded) and the year-block bootstrap band (dotted); means as open squares where they are finite.](figures/premiums.png)

*Figure `figures/premiums.png`.* Median annual payout of ECOMOR and LCR treaties against the order r (lines), with the parametric bootstrap band (shaded) and the year-block bootstrap band (dotted); means as open squares where they are finite.

![A GPD tail and a lognormal tail matched to the Danish mu(20) (a): their retention measures agree at every treaty pair (Table 3.5), while their ECOMOR premiums differ (b).](figures/matched_tails.png)

*Figure `figures/matched_tails.png`.* A GPD tail and a lognormal tail matched to the Danish mu(20) (a): their retention measures agree at every treaty pair (Table 3.5), while their ECOMOR premiums differ (b).


## Provenance

The environment, data hashes, seeds and fixed choices are in `provenance.csv`; warnings and timings are in `run_log.txt`.
