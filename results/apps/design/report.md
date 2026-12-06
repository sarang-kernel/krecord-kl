---
case_id: design
kinds: upper,lower,poisson
synthetic: false
---

# Case study 4: choosing n, m, k and t; inversion; calibration

## Decision

Whether the measure can answer a design question at all, and with which (n, m, k, t) and how many replicates. The tables give the indistinguishability radius with the conditioning probabilities at it (Table 4.1), the necessary numbers of replicates (Table 4.2) and the data-free reference values (Tables 4.5 and 4.6). Where a conditioning probability at the radius is below 1e-3, the radius lies where the residual laws are seldom observed, and the table says so.


## Domain results

**Table `tables/radius.csv`.** Indistinguishability radius s_eps beyond which D_{n,m}(s) < eps (R10), with H_tot and the conditioning probabilities at the radius; one-sided rows for each ordered pair, two-sided rows for each unordered pair. (data-free)

| n | m | eps | sided | h_tot | s_eps | asymptote | cond_prob_n | cond_prob_m | note |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 1 | 0.1 | one | 0.4228 | 1.052 | 2.236 | 0.7167 | 0.3493 |  |
| 2 | 1 | 0.01 | one | 0.4228 | 5.802 | 7.071 | 0.02055 | 0.003021 |  |
| 2 | 1 | 0.001 | one | 0.4228 | 21.05 | 22.36 | 1.589e-08 | 7.205e-10 |  |
| 1 | 2 | 0.1 | one | 0.5772 | 0.9676 | 2.236 | 0.38 | 0.7477 |  |
| 1 | 2 | 0.01 | one | 0.5772 | 5.577 | 7.071 | 0.003785 | 0.0249 |  |
| 1 | 2 | 0.001 | one | 0.5772 | 20.76 | 22.36 | 9.658e-10 | 2.101e-08 |  |
| 3 | 1 | 0.1 | one | 1.152 | 3.599 | 4.472 | 0.303 | 0.02736 |  |
| 3 | 1 | 0.01 | one | 1.152 | 13.4 | 14.14 | 0.0001578 | 1.514e-06 |  |
| 3 | 1 | 0.001 | one | 1.152 | 44.03 | 44.72 | 7.663e-17 | 7.555e-20 |  |
| 6 | 1 | 0.1 | one | 3.743 | 12.05 | 11.18 | 0.01971 | 5.841e-06 |  |
| 6 | 1 | 0.01 | one | 3.743 | 36.54 | 35.36 | 8.48e-11 | 1.355e-16 |  |
| 6 | 1 | 0.001 | one | 3.743 | 113.1 | 111.8 | 1.241e-41 | 7.697e-50 |  |
| 3 | 2 | 0.1 | one | 0.2296 | 1.272 | 2.236 | 0.8636 | 0.6369 |  |
| 3 | 2 | 0.01 | one | 0.2296 | 6.479 | 7.071 | 0.0437 | 0.01148 |  |
| 3 | 2 | 0.001 | one | 0.2296 | 21.93 | 22.36 | 7.877e-08 | 6.857e-09 |  |
| 2 | 3 | 0.1 | one | 0.2704 | 1.204 | 2.236 | 0.6611 | 0.8785 |  |
| 2 | 3 | 0.01 | one | 0.2704 | 6.253 | 7.071 | 0.01395 | 0.05157 |  |
| 2 | 3 | 0.001 | one | 0.2704 | 21.64 | 22.36 | 9.075e-09 | 1.029e-07 |  |
| 6 | 5 | 0.1 | one | 0.09668 | 0 | 2.236 | 1 | 1 | radius 0: H_tot <= eps |
| 6 | 5 | 0.01 | one | 0.09668 | 8.516 | 7.071 | 0.1484 | 0.07368 |  |
| 6 | 5 | 0.001 | one | 0.09668 | 24.57 | 22.36 | 1.978e-06 | 3.841e-07 |  |
| 5 | 6 | 0.1 | one | 0.1033 | 1.001 | 2.236 | 0.9963 | 0.9994 |  |
| 5 | 6 | 0.01 | one | 0.1033 | 8.289 | 7.071 | 0.08423 | 0.1662 |  |
| 5 | 6 | 0.001 | one | 0.1033 | 24.28 | 22.36 | 4.919e-07 | 2.504e-06 |  |
| 1 | 2 | 0.1 | two | 0.5772 | 1.052 | 2.236 | 0.3493 | 0.7167 |  |
| 1 | 2 | 0.01 | two | 0.5772 | 5.802 | 7.071 | 0.003021 | 0.02055 |  |
| 1 | 2 | 0.001 | two | 0.5772 | 21.05 | 22.36 | 7.205e-10 | 1.589e-08 | a conditioning probability is below 1e-3 at the radius |
| 1 | 3 | 0.1 | two | 1.848 | 3.599 | 4.472 | 0.02736 | 0.303 |  |
| 1 | 3 | 0.01 | two | 1.848 | 13.4 | 14.14 | 1.514e-06 | 0.0001578 | a conditioning probability is below 1e-3 at the radius |
| 1 | 3 | 0.001 | two | 1.848 | 44.03 | 44.72 | 7.555e-20 | 7.663e-17 | a conditioning probability is below 1e-3 at the radius |
| 1 | 6 | 0.1 | two | 7.674 | 12.05 | 11.18 | 5.841e-06 | 0.01971 | a conditioning probability is below 1e-3 at the radius |
| 1 | 6 | 0.01 | two | 7.674 | 36.54 | 35.36 | 1.355e-16 | 8.48e-11 | a conditioning probability is below 1e-3 at the radius |
| 1 | 6 | 0.001 | two | 7.674 | 113.1 | 111.8 | 7.697e-50 | 1.241e-41 | a conditioning probability is below 1e-3 at the radius |
| 2 | 3 | 0.1 | two | 0.2704 | 1.272 | 2.236 | 0.6369 | 0.8636 |  |
| 2 | 3 | 0.01 | two | 0.2704 | 6.479 | 7.071 | 0.01148 | 0.0437 |  |
| 2 | 3 | 0.001 | two | 0.2704 | 21.93 | 22.36 | 6.857e-09 | 7.877e-08 | a conditioning probability is below 1e-3 at the radius |
| 5 | 6 | 0.1 | two | 0.1033 | 1.001 | 2.236 | 0.9963 | 0.9994 | radius 0 for (6, 5): H_tot <= eps |
| 5 | 6 | 0.01 | two | 0.1033 | 8.516 | 7.071 | 0.07368 | 0.1484 |  |
| 5 | 6 | 0.001 | two | 0.1033 | 24.57 | 22.36 | 3.841e-07 | 1.978e-06 | a conditioning probability is below 1e-3 at the radius |

**Table `tables/replicates.csv`.** Necessary numbers of replicate units to tell index n from index m (R8), for (a) residual values only, (b) one sequence per unit with its exceedance indicator, (c) one sequence per unit observed in full; s known. Lower bounds from the data-processing inequality; the planning figures of (a) are not bounds. a_np_simulated_R is the smallest number of residual values at which the Neyman-Pearson test reaches the stated errors, by simulation with np_simulations experiments per index (optional item O3); the search starts at the bound a_values_R, so it cannot fall below it. (data-free)

| n | m | s | alpha | beta | cond_prob_n | cond_prob_m | a_values_R | a_planning_sequences_n | a_planning_sequences_m | b_K_nm | b_K_mn | b_sequences_R | c_sequences_R | a_np_simulated_R | np_simulations |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | 1 | 0.5 | 0.05 | 0.05 | 0.9098 | 0.6065 | 15.08 | 16.58 | 24.87 | 0.4028 | 0.4402 | 6.579 | 6.268 | 31 | 20000 |
| 2 | 1 | 0.5 | 0.05 | 0.2 | 0.9098 | 0.6065 | 10.85 | 11.93 | 17.89 | 0.4028 | 0.4402 | 4.331 | 3.303 | 18 | 20000 |
| 2 | 1 | 1 | 0.05 | 0.05 | 0.7358 | 0.3679 | 27.38 | 37.21 | 74.42 | 0.3568 | 0.332 | 7.983 | 6.268 | 54 | 20000 |
| 2 | 1 | 1 | 0.05 | 0.2 | 0.7358 | 0.3679 | 19.69 | 26.77 | 53.54 | 0.3568 | 0.332 | 5.743 | 3.303 | 32 | 20000 |
| 2 | 1 | 2 | 0.05 | 0.05 | 0.406 | 0.1353 | 60.04 | 147.9 | 443.6 | 0.2426 | 0.1819 | 14.56 | 6.268 | 116 | 20000 |
| 2 | 1 | 2 | 0.05 | 0.2 | 0.406 | 0.1353 | 43.19 | 106.4 | 319.2 | 0.2426 | 0.1819 | 10.48 | 3.303 | 67 | 20000 |
| 2 | 1 | 5 | 0.05 | 0.05 | 0.04043 | 0.006738 | 222.7 | 5509 | 3.305e+04 | 0.03984 | 0.02228 | 118.9 | 6.268 | 439 | 20000 |
| 2 | 1 | 5 | 0.05 | 0.2 | 0.04043 | 0.006738 | 160.2 | 3963 | 2.378e+04 | 0.03984 | 0.02228 | 85.56 | 3.303 | 258 | 20000 |
| 3 | 1 | 0.5 | 0.05 | 0.05 | 0.9856 | 0.6065 | 3.685 | 3.739 | 6.076 | 1.145 | 1.444 | 2.314 | 2.3 | 8 | 20000 |
| 3 | 1 | 0.5 | 0.05 | 0.2 | 0.9856 | 0.6065 | 2.651 | 2.69 | 4.371 | 1.145 | 1.444 | 1.321 | 1.164 | 5 | 20000 |
| 3 | 1 | 1 | 0.05 | 0.05 | 0.9197 | 0.3679 | 6.359 | 6.914 | 17.29 | 1.107 | 1.12 | 2.394 | 2.3 | 13 | 20000 |
| 3 | 1 | 1 | 0.05 | 0.2 | 0.9197 | 0.3679 | 4.575 | 4.974 | 12.44 | 1.107 | 1.12 | 1.701 | 1.164 | 7 | 20000 |
| 3 | 1 | 2 | 0.05 | 0.05 | 0.6767 | 0.1353 | 13.69 | 20.22 | 101.1 | 0.9255 | 0.659 | 4.022 | 2.3 | 26 | 20000 |
| 3 | 1 | 2 | 0.05 | 0.2 | 0.6767 | 0.1353 | 9.846 | 14.55 | 72.75 | 0.9255 | 0.659 | 2.893 | 1.164 | 16 | 20000 |
| 3 | 1 | 5 | 0.05 | 0.05 | 0.1247 | 0.006738 | 51.76 | 415.2 | 7682 | 0.2604 | 0.1062 | 24.95 | 2.3 | 99 | 20000 |
| 3 | 1 | 5 | 0.05 | 0.2 | 0.1247 | 0.006738 | 37.24 | 298.7 | 5526 | 0.2604 | 0.1062 | 17.95 | 1.164 | 59 | 20000 |

**Table `tables/index_offset.csv`.** Log-score penalty D_{n+j,n}(s) of assuming index n when the true index is n + j (Q4.7), with H_tot(n + j, n); cond_prob_n is P(U_{n+j} > s) and cond_prob_m is P(U_n > s). (data-free)

| n | j | s | measure | h_tot | cond_prob_n | cond_prob_m | label |
|---|---|---|---|---|---|---|---|
| 1 | 1 | 1 | 0.105 | 0.4228 | 0.7358 | 0.3679 | data-free |
| 1 | 1 | 2 | 0.04831 | 0.4228 | 0.406 | 0.1353 | data-free |
| 1 | 1 | 5 | 0.01275 | 0.4228 | 0.04043 | 0.006738 | data-free |
| 1 | 2 | 1 | 0.4676 | 1.152 | 0.9197 | 0.3679 | data-free |
| 1 | 2 | 2 | 0.2282 | 1.152 | 0.6767 | 0.1353 | data-free |
| 1 | 2 | 5 | 0.05881 | 1.152 | 0.1247 | 0.006738 | data-free |
| 1 | 3 | 1 | 1.086 | 1.977 | 0.981 | 0.3679 | data-free |
| 1 | 3 | 2 | 0.5867 | 1.977 | 0.8571 | 0.1353 | data-free |
| 1 | 3 | 5 | 0.1529 | 1.977 | 0.265 | 0.006738 | data-free |
| 2 | 1 | 1 | 0.1222 | 0.2296 | 0.9197 | 0.7358 | data-free |
| 2 | 1 | 2 | 0.06144 | 0.2296 | 0.6767 | 0.406 | data-free |
| 2 | 1 | 5 | 0.01571 | 0.2296 | 0.1247 | 0.04043 | data-free |
| 2 | 2 | 1 | 0.4928 | 0.7205 | 0.981 | 0.7358 | data-free |
| 2 | 2 | 2 | 0.2772 | 0.7205 | 0.8571 | 0.406 | data-free |
| 2 | 2 | 5 | 0.07242 | 0.7205 | 0.265 | 0.04043 | data-free |
| 2 | 3 | 1 | 1.056 | 1.34 | 0.9963 | 0.7358 | data-free |
| 2 | 3 | 2 | 0.6732 | 1.34 | 0.9473 | 0.406 | data-free |
| 2 | 3 | 5 | 0.1875 | 1.34 | 0.4405 | 0.04043 | data-free |
| 5 | 1 | 1 | 0.09473 | 0.09668 | 0.9994 | 0.9963 | data-free |
| 5 | 1 | 2 | 0.07999 | 0.09668 | 0.9834 | 0.9473 | data-free |
| 5 | 1 | 5 | 0.02838 | 0.09668 | 0.616 | 0.4405 | data-free |
| 5 | 2 | 1 | 0.3411 | 0.3444 | 0.9999 | 0.9963 | data-free |
| 5 | 2 | 2 | 0.3072 | 0.3444 | 0.9955 | 0.9473 | data-free |
| 5 | 2 | 5 | 0.1266 | 0.3444 | 0.7622 | 0.4405 | data-free |
| 5 | 3 | 1 | 0.6962 | 0.6998 | 1 | 0.9963 | data-free |
| 5 | 3 | 2 | 0.6517 | 0.6998 | 0.9989 | 0.9473 | data-free |
| 5 | 3 | 5 | 0.3122 | 0.6998 | 0.8666 | 0.4405 | data-free |

**Table `tables/return_period.csv`.** The measure at the T-year return level of an annual-maximum series, D_{n,m}(k ln T), whatever the parent (A2), with the conditioning probabilities P(U_n > k ln T) and P(U_m > k ln T). (data-free)

| n | m | k | T | s | measure | h_tot | cond_prob_n | cond_prob_m | label |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 1 | 1 | 10 | 2.303 | 0.04019 | 0.4228 | 0.3303 | 0.1 | data-free |
| 2 | 1 | 1 | 50 | 3.912 | 0.01876 | 0.4228 | 0.09824 | 0.02 | data-free |
| 2 | 1 | 1 | 100 | 4.605 | 0.01454 | 0.4228 | 0.05605 | 0.01 | data-free |
| 2 | 1 | 1 | 1000 | 6.908 | 0.007465 | 0.4228 | 0.007908 | 0.001 | data-free |
| 2 | 1 | 2 | 10 | 4.605 | 0.01454 | 0.4228 | 0.05605 | 0.01 | data-free |
| 2 | 1 | 2 | 50 | 7.824 | 0.006031 | 0.4228 | 0.00353 | 0.0004 | data-free |
| 2 | 1 | 2 | 100 | 9.21 | 0.004537 | 0.4228 | 0.001021 | 0.0001 | data-free |
| 2 | 1 | 2 | 1000 | 13.82 | 0.002189 | 0.4228 | 1.482e-05 | 1e-06 | data-free |
| 2 | 1 | 3 | 10 | 6.908 | 0.007465 | 0.4228 | 0.007908 | 0.001 | data-free |
| 2 | 1 | 3 | 50 | 11.74 | 0.002945 | 0.4228 | 0.0001019 | 8e-06 | data-free |
| 2 | 1 | 3 | 100 | 13.82 | 0.002189 | 0.4228 | 1.482e-05 | 1e-06 | data-free |
| 2 | 1 | 3 | 1000 | 20.72 | 0.00103 | 0.4228 | 2.172e-08 | 1e-09 | data-free |
| 3 | 1 | 1 | 10 | 2.303 | 0.1904 | 1.152 | 0.5954 | 0.1 | data-free |
| 3 | 1 | 1 | 50 | 3.912 | 0.08774 | 1.152 | 0.2513 | 0.02 | data-free |
| 3 | 1 | 1 | 100 | 4.605 | 0.06742 | 1.152 | 0.1621 | 0.01 | data-free |
| 3 | 1 | 1 | 1000 | 6.908 | 0.0337 | 1.152 | 0.03177 | 0.001 | data-free |
| 3 | 1 | 2 | 10 | 4.605 | 0.06742 | 1.152 | 0.1621 | 0.01 | data-free |
| 3 | 1 | 2 | 50 | 7.824 | 0.02699 | 1.152 | 0.01577 | 0.0004 | data-free |
| 3 | 1 | 2 | 100 | 9.21 | 0.02008 | 1.152 | 0.005263 | 0.0001 | data-free |
| 3 | 1 | 2 | 1000 | 13.82 | 0.009441 | 1.152 | 0.0001102 | 1e-06 | data-free |
| 3 | 1 | 3 | 10 | 6.908 | 0.0337 | 1.152 | 0.03177 | 0.001 | data-free |
| 3 | 1 | 3 | 50 | 11.74 | 0.01283 | 1.152 | 0.0006528 | 8e-06 | data-free |
| 3 | 1 | 3 | 100 | 13.82 | 0.009441 | 1.152 | 0.0001102 | 1e-06 | data-free |
| 3 | 1 | 3 | 1000 | 20.72 | 0.004351 | 1.152 | 2.365e-07 | 1e-09 | data-free |

![The fixed curves of the measure against the coordinate for three index pairs: the residual measure D_{n,m}(s) (a, Proposition B) and the past measure D-bar_{n,m}(s) (b, Proposition B'). The top axis of (a) gives the return period T = e^s for k = 1.](figures/master_curves.png)

*Figure `figures/master_curves.png`.* The fixed curves of the measure against the coordinate for three index pairs: the residual measure D_{n,m}(s) (a, Proposition B) and the past measure D-bar_{n,m}(s) (b, Proposition B'). The top axis of (a) gives the return period T = e^s for k = 1.

![Relative condition number kappa = h/(k|D'(s)|) of the inversion of Corollary C from the measure to the survival probability, over the coordinate and the index pair (k = 1).](figures/kappa_map.png)

*Figure `figures/kappa_map.png`.* Relative condition number kappa = h/(k|D'(s)|) of the inversion of Corollary C from the measure to the survival probability, over the coordinate and the index pair (k = 1).

![Estimated coverage of each interval route over the cells of Table 4.4 (1000 repetitions per cell for the exact routes). Cells below 0.95 by more than 3 Monte Carlo SE (red): Garwood, fixed length (R3) at p = 0.36787944117144233, R = 50, k = 2, length = 4: 0.425; nonparametric bootstrap at p = 0.01, N = 50, k = 1: 0.377; nonparametric bootstrap at p = 0.01, N = 200, k = 1: 0.882.](figures/coverage.png)

*Figure `figures/coverage.png`.* Estimated coverage of each interval route over the cells of Table 4.4 (1000 repetitions per cell for the exact routes). Cells below 0.95 by more than 3 Monte Carlo SE (red): Garwood, fixed length (R3) at p = 0.36787944117144233, R = 50, k = 2, length = 4: 0.425; nonparametric bootstrap at p = 0.01, N = 50, k = 1: 0.377; nonparametric bootstrap at p = 0.01, N = 200, k = 1: 0.882.

![Variance of the estimated coordinate at equal expected numbers of observations, relative to the full sample: records-only design (pass-t Poisson count) and stopping-count design; curves from R9, points from 1000 simulated experiments per cell (p in {0.05, 0.2}, N in {400, 2000}).](figures/efficiency.png)

*Figure `figures/efficiency.png`.* Variance of the estimated coordinate at equal expected numbers of observations, relative to the full sample: records-only design (pass-t Poisson count) and stopping-count design; curves from R9, points from 1000 simulated experiments per cell (p in {0.05, 0.2}, N in {400, 2000}).

![Isolines s = k Lambda(t) in the (t, k) plane for the Weibull parent with c = 2, each labelled with D_{2,1}(s): along an isoline the measure is constant.](figures/tk_isolines.png)

*Figure `figures/tk_isolines.png`.* Isolines s = k Lambda(t) in the (t, k) plane for the Weibull parent with c = 2, each labelled with D_{2,1}(s): along an isoline the measure is constant.

This case study has no domain data; its results are design numbers and calibration checks.


## Gates

No time-ordered data are used, so the gates do not apply.


## Coordinate

**Table `tables/readback.csv`.** Read-back of the repository's reference values of H(t) = D_{n,m}(s) (tests/data/appendix_a_values.csv) to the survival probability by Corollary C (recover_survival), against the true Fbar(t) of each parent; a numerical round trip of the library's own values, not an audit of independent publications. (Template F: threshold fixed in advance)

| id | quantity | parent | n | m | k | t | h | s_recovered | sf_recovered | sf_true | rel_error | kappa | cond_prob_n | cond_prob_m |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| H_exp | H(t) = D_{n,m}(s) | exponential(a=1.5) | 3 | 1 | 2 | 0.7 | 0.2146 | 2.1 | 0.3499 | 0.3499 | 1.244e-12 | 0.824 | 0.6496 | 0.1225 |
| H_fr | H(t) = D_{n,m}(s) | finite-range(a=2,b=3) | 3 | 1 | 2 | 0.7 | 0.4443 | 1.063 | 0.5878 | 0.5878 | 2.544e-13 | 0.6186 | 0.9078 | 0.3455 |
| H_weib | H(t) = D_{n,m}(s) | weibull(c=2) | 2 | 5 | 1 | 1.4 | 0.5982 | 1.96 | 0.1409 | 0.1409 | 4.794e-13 | 1.727 | 0.4169 | 0.9509 |
| H_2x | H(t) = D_{n,m}(s) | f(x)=2x on (0,1] | 4 | 2 | 3 | 0.2 | 0.7136 | 0.1225 | 0.96 | 0.96 | 1.388e-12 | 2.223 | 1 | 0.9931 |
| D_large | D_{n,m}(s), large s | (coordinate only) | 3 | 1 | 1 |  | 0.0001973 | 100 | 3.72e-44 | 3.72e-44 | 2.842e-16 | 50.34 | 1.898e-40 | 3.72e-44 |

**Table `tables/coverage.csv`.** Coverage of the true coordinate (or of the true 100-year level) by each route's nominal 95 % interval, with its Monte Carlo standard error and the mean width of the probability interval (of the mu interval for garwood-mu, of the level interval for gev-return-level). By monotonicity, the coverage of the measure interval equals that of the coordinate interval.

| route | parent | p | N | R | k | nu | Y | length | T | reps | coverage | coverage_se | mean_width | nominal |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cp-upper | exponential(a=1) | 0.5 | 50 |  | 1 |  |  |  |  | 1000 | 0.974 | 0.005032 | 0.2869 | 0.95 |
| cp-upper | exponential(a=1) | 0.5 | 50 |  | 2 |  |  |  |  | 1000 | 0.964 | 0.005891 | 0.2867 | 0.95 |
| cp-upper | exponential(a=1) | 0.5 | 200 |  | 1 |  |  |  |  | 1000 | 0.958 | 0.006343 | 0.1423 | 0.95 |
| cp-upper | exponential(a=1) | 0.5 | 200 |  | 2 |  |  |  |  | 1000 | 0.96 | 0.006197 | 0.1424 | 0.95 |
| cp-upper | exponential(a=1) | 0.1 | 50 |  | 1 |  |  |  |  | 1000 | 0.967 | 0.005649 | 0.1806 | 0.95 |
| cp-upper | exponential(a=1) | 0.1 | 50 |  | 2 |  |  |  |  | 1000 | 0.973 | 0.005126 | 0.1803 | 0.95 |
| cp-upper | exponential(a=1) | 0.1 | 200 |  | 1 |  |  |  |  | 1000 | 0.954 | 0.006624 | 0.08715 | 0.95 |
| cp-upper | exponential(a=1) | 0.1 | 200 |  | 2 |  |  |  |  | 1000 | 0.969 | 0.005481 | 0.08775 | 0.95 |
| cp-upper | exponential(a=1) | 0.01 | 50 |  | 1 |  |  |  |  | 1000 | 0.981 | 0.004317 | 0.08826 | 0.95 |
| cp-upper | exponential(a=1) | 0.01 | 50 |  | 2 |  |  |  |  | 1000 | 0.985 | 0.003844 | 0.08739 | 0.95 |
| cp-upper | exponential(a=1) | 0.01 | 200 |  | 1 |  |  |  |  | 1000 | 0.981 | 0.004317 | 0.03293 | 0.95 |
| cp-upper | exponential(a=1) | 0.01 | 200 |  | 2 |  |  |  |  | 1000 | 0.987 | 0.003582 | 0.03316 | 0.95 |
| cp-lower | weibull(c=2) | 0.5 | 50 |  | 1 |  |  |  |  | 1000 | 0.96 | 0.006197 | 0.2865 | 0.95 |
| cp-lower | weibull(c=2) | 0.5 | 200 |  | 1 |  |  |  |  | 1000 | 0.952 | 0.00676 | 0.1423 | 0.95 |
| cp-lower | weibull(c=2) | 0.1 | 50 |  | 1 |  |  |  |  | 1000 | 0.972 | 0.005217 | 0.1823 | 0.95 |
| cp-lower | weibull(c=2) | 0.1 | 200 |  | 1 |  |  |  |  | 1000 | 0.963 | 0.005969 | 0.08808 | 0.95 |
| cp-lower | weibull(c=2) | 0.01 | 50 |  | 1 |  |  |  |  | 1000 | 0.988 | 0.003443 | 0.08814 | 0.95 |
| cp-lower | weibull(c=2) | 0.01 | 200 |  | 1 |  |  |  |  | 1000 | 0.981 | 0.004317 | 0.03266 | 0.95 |
| garwood-pass | exponential(a=1) | 0.5 |  | 5 | 1 |  |  |  |  | 1000 | 0.994 | 0.002442 | 0.66 | 0.95 |
| garwood-pass | exponential(a=1) | 0.5 |  | 5 | 2 |  |  |  |  | 1000 | 0.985 | 0.003844 | 0.5058 | 0.95 |
| garwood-pass | exponential(a=1) | 0.5 |  | 50 | 1 |  |  |  |  | 1000 | 0.958 | 0.006343 | 0.2356 | 0.95 |
| garwood-pass | exponential(a=1) | 0.5 |  | 50 | 2 |  |  |  |  | 1000 | 0.96 | 0.006197 | 0.1666 | 0.95 |
| garwood-pass | exponential(a=1) | 0.1 |  | 5 | 1 |  |  |  |  | 1000 | 0.98 | 0.004427 | 0.3151 | 0.95 |
| garwood-pass | exponential(a=1) | 0.1 |  | 5 | 2 |  |  |  |  | 1000 | 0.958 | 0.006343 | 0.21 | 0.95 |
| garwood-pass | exponential(a=1) | 0.1 |  | 50 | 1 |  |  |  |  | 1000 | 0.963 | 0.005969 | 0.08659 | 0.95 |
| garwood-pass | exponential(a=1) | 0.1 |  | 50 | 2 |  |  |  |  | 1000 | 0.951 | 0.006826 | 0.06088 | 0.95 |
| garwood-pass | exponential(a=1) | 0.01 |  | 5 | 1 |  |  |  |  | 1000 | 0.964 | 0.005891 | 0.06779 | 0.95 |
| garwood-pass | exponential(a=1) | 0.01 |  | 5 | 2 |  |  |  |  | 1000 | 0.968 | 0.005566 | 0.03736 | 0.95 |
| garwood-pass | exponential(a=1) | 0.01 |  | 50 | 1 |  |  |  |  | 1000 | 0.944 | 0.007271 | 0.01303 | 0.95 |
| garwood-pass | exponential(a=1) | 0.01 |  | 50 | 2 |  |  |  |  | 1000 | 0.943 | 0.007332 | 0.008803 | 0.95 |
| garwood-fixed | exponential(a=1) | 0.3679 |  | 5 | 2 |  |  | 4 |  | 1000 | 0.987 | 0.003582 | 0.4955 | 0.95 |
| garwood-fixed | exponential(a=1) | 0.3679 |  | 50 | 2 |  |  | 4 |  | 1000 | 0.425 | 0.01563 | 0.161 | 0.95 |
| negbin-stopping | exponential(a=1) | 0.5 |  | 5 | 1 |  |  |  |  | 1000 | 0.981 | 0.004317 | 0.588 | 0.95 |
| negbin-stopping | exponential(a=1) | 0.5 |  | 50 | 1 |  |  |  |  | 1000 | 0.953 | 0.006693 | 0.1989 | 0.95 |
| negbin-stopping | exponential(a=1) | 0.1 |  | 5 | 1 |  |  |  |  | 1000 | 0.955 | 0.006556 | 0.1909 | 0.95 |
| negbin-stopping | exponential(a=1) | 0.1 |  | 50 | 1 |  |  |  |  | 1000 | 0.956 | 0.006486 | 0.05327 | 0.95 |
| negbin-stopping | exponential(a=1) | 0.01 |  | 5 | 1 |  |  |  |  | 1000 | 0.962 | 0.006046 | 0.02144 | 0.95 |
| negbin-stopping | exponential(a=1) | 0.01 |  | 50 | 1 |  |  |  |  | 1000 | 0.946 | 0.007147 | 0.00562 | 0.95 |
| garwood-mu | exponential(a=1) | 0.5 |  |  |  | 3 | 11 |  |  | 1000 | 0.977 | 0.00474 | 1.539 | 0.95 |
| garwood-mu | exponential(a=1) | 0.1 |  |  |  | 3 | 11 |  |  | 1000 | 0.979 | 0.004534 | 0.7507 | 0.95 |
| garwood-mu | exponential(a=1) | 0.01 |  |  |  | 3 | 11 |  |  | 1000 | 0.996 | 0.001996 | 0.3901 | 0.95 |
| product-limit | weibull(c=2) | 0.5 |  | 50 |  |  |  |  |  | 1000 | 0.956 | 0.006486 | 0.1938 | 0.95 |
| product-limit | weibull(c=2) | 0.1 |  | 50 |  |  |  |  |  | 1000 | 0.946 | 0.007147 | 0.05389 | 0.95 |
| product-limit | lognormal(0,1) | 0.5 |  | 50 |  |  |  |  |  | 1000 | 0.95 | 0.006892 | 0.1942 | 0.95 |
| product-limit | lognormal(0,1) | 0.1 |  | 50 |  |  |  |  |  | 1000 | 0.943 | 0.007332 | 0.05381 | 0.95 |
| np-bootstrap | exponential(a=1) | 0.5 | 50 |  | 1 |  |  |  |  | 1000 | 0.962 | 0.006046 | 0.2781 | 0.95 |
| np-bootstrap | exponential(a=1) | 0.5 | 200 |  | 1 |  |  |  |  | 1000 | 0.948 | 0.007021 | 0.1406 | 0.95 |
| np-bootstrap | exponential(a=1) | 0.1 | 50 |  | 1 |  |  |  |  | 1000 | 0.961 | 0.006122 | 0.16 | 0.95 |
| np-bootstrap | exponential(a=1) | 0.1 | 200 |  | 1 |  |  |  |  | 1000 | 0.952 | 0.00676 | 0.08396 | 0.95 |
| np-bootstrap | exponential(a=1) | 0.01 | 50 |  | 1 |  |  |  |  | 1000 | 0.377 | 0.01533 | 0.02904 | 0.95 |
| np-bootstrap | exponential(a=1) | 0.01 | 200 |  | 1 |  |  |  |  | 1000 | 0.882 | 0.0102 | 0.02422 | 0.95 |
| weibull-param-bootstrap | weibull(c=2) | 0.1 | 50 |  | 1 |  |  |  |  | 500 | 0.94 | 0.01062 | 0.1304 | 0.95 |
| gev-return-level | gev(xi=0.1) |  | 100 |  |  |  |  |  | 100 | 100 | 0.93 | 0.02551 | 4.894 | 0.95 |

Coverage by route (Table 4.4):

- cp-upper: coverage 0.954 to 0.987 over 12 cells
- cp-lower: coverage 0.952 to 0.988 over 6 cells
- garwood-pass: coverage 0.943 to 0.994 over 12 cells
- garwood-fixed: coverage 0.425 to 0.987 over 2 cells
- negbin-stopping: coverage 0.946 to 0.981 over 6 cells
- garwood-mu: coverage 0.977 to 0.996 over 3 cells
- product-limit: coverage 0.943 to 0.956 over 4 cells
- np-bootstrap: coverage 0.377 to 0.962 over 6 cells
- weibull-param-bootstrap: coverage 0.940 to 0.940 over 1 cells
- gev-return-level: coverage 0.930 to 0.930 over 1 cells


## What the measure adds

Data-free design numbers: the radius (R10), the replicate bounds (R8), the index-offset penalty (Q4.7) and the return-period values (A2); and the inversion of a reported value to the survival probability (Corollary C), which reproduces the reference values with relative error at most 1.4e-12 (Table 4.3).

> For fixed n, m and k, the measure at a fixed threshold t is a function of F̄(t) alone, through s = −k ln F̄(t); it carries no information about the parent beyond F̄(t).
> For fixed n, m and k, the measure at a fixed threshold t is a function of F(t) alone, through u = −k ln F(t); it carries no information about the parent beyond F(t).
> For fixed treaty orders, the retention measure at a fixed level t is a function of μ(t) = νF̄(t) alone, the expected number of claims above t per period; it carries no information about the claim-size law beyond μ(t), and it assumes Poisson claim counts independent of the claim sizes.


## What it cannot do

![Three parents (exponential, Weibull with c = 2, lognormal with sigma = 1) matched to F-bar(1) = 0.3: their H(t) curves cross at t* = 1 (a), while their 90 % and 99 % quantiles differ (b). The measure at one threshold cannot tell them apart (Proposition A).](figures/matched_parents.png)

*Figure `figures/matched_parents.png`.* Three parents (exponential, Weibull with c = 2, lognormal with sigma = 1) matched to F-bar(1) = 0.3: their H(t) curves cross at t* = 1 (a), while their 90 % and 99 % quantiles differ (b). The measure at one threshold cannot tell them apart (Proposition A).

It cannot distinguish parents that agree at the threshold: Figure 4.5 matches three parents at F-bar(1) = 0.3 and their quantiles differ. Every interval is pointwise in the threshold (L5), and all truths in this case study are synthetic.


## Provenance

The environment, data hashes, seeds and fixed choices are in `provenance.csv`; warnings and timings are in `run_log.txt`.
