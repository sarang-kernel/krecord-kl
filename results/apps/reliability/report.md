---
case_id: reliability
kinds: lower
synthetic: false
---

# Case study 1: glass-fibre strength, proof loads and record-breaking tests

## Decision

At a single proof load, use the inverse-sampling proof test T5 (or the binomial proof test T2): per fibre destroyed they estimate F(t) with the smallest error, and T5 destroys one fibre per sequence. The record-breaking designs T3 and T4 destroy about 1 + u fibres per sequence (u = 2.35 at t = 1.0 from the sample, 2.85 under the fitted Weibull used in the simulated rows); the multi-load table below shows whether that pays off when F is wanted at several loads. At the larger simulated sizes the simulated relative RMSEs agree with the analytic large-sample values to within 6 %. At the smallest sizes the analytic values understate the simulated RMSE of T4 (R = 5) and T5 (R = 5) by up to 65 %; they agree within 3 % for T1 (N = 50) and T2 (N = 50). With the fitted Weibull as truth, the interval of the record likelihood with survivor counts (T3/ML) covers 0.938 to 0.948; with the lognormal as truth the Weibull likelihood is misspecified, and its coverage falls to 0.53 at t = 1 with 50 sequences. When F is wanted at several loads between 1 and 1.3 to relative RMSE 0.2 at each (Table multiload.csv, fitted Weibull), the record-count design T4 destroys 277 fibres whatever the number of loads, against 44 for separate inverse-sampling tests at 2 loads and 443 at 20; of the numbers of loads examined (2, 5, 10 and 20), it destroys no more than they do at 20. One proof test to the highest load with the breaking loads recorded destroys 97 fibres for any number of loads, fewer than T4, and a full test analysed with the Weibull model destroys 174. By simulation at the lowest load, record-breaking designs that record the values of the records destroy, for any number of loads, 108 fibres with the product-limit estimator (T3) and 73 with the Weibull record likelihood (T3/ML): fewer than record counts (T4); one ramped proof test destroys 97. T4 (records only) is less precise than T5, as R9 predicts.


## Domain results

**Table `tables/data_card.csv`.** Data card: declared summary statistics, ties and provenance of the 63 glass-fibre breaking strengths.

| field | value |
|---|---|
| n | 63 |
| minimum | 0.55 |
| maximum | 2.24 |
| distinct values | 49 |
| tied values | 25 |
| largest multiplicity | 4 |
| resolution | 0.01 |
| testing order | none recorded |
| unit | not stated in the help page (data units) |
| licence | GPL (>= 2), package ismev (DESCRIPTION) |
| source | Smith and Naylor (1987), Applied Statistics 36; R package ismev, data set glass |

**Table `tables/multiload.csv`.** F wanted at several loads (review findings N12, M33): fibres loaded and destroyed for a target relative RMSE of F-hat(t) at every one of K loads evenly spaced over the two proof loads. T1, T2, T4 and T5 from the large-sample formulas of the designs table (R1, R9); the record-breaking designs that use the record values (T3, product limit; T3/ML, Weibull record likelihood with survivor counts, under the fitted Weibull only, where its model holds) by simulation at the lowest load, where the relative error is largest, with achieved_rel_rmse the simulated value at the size found.

| parent | n_loads | t_low | t_high | target_rel_rmse | design | scheme | size | loaded_mean | destroyed_mean | basis | achieved_rel_rmse |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Weibull fit | 2 | 1 | 1.3 | 0.1 | T1 | one full test | 696 | 696 | 696 | Weibull Fisher information |  |
| Weibull fit | 2 | 1 | 1.3 | 0.1 | T2 | separate pass/fail test at each load | 1945 | 1945 | 170.5 | binomial (R9) |  |
| Weibull fit | 2 | 1 | 1.3 | 0.1 | T2 | one test to the highest load, breaking loads recorded | 1625 | 1625 | 387.3 | binomial (R9) |  |
| Weibull fit | 2 | 1 | 1.3 | 0.1 | T4 | record counts, sequences run past the lowest load | 285 | 4914 | 1096 | Poisson count (R9) |  |
| Weibull fit | 2 | 1 | 1.3 | 0.1 | T5 | separate inverse-sampling test at each load | 172 | 1961 | 172 | geometric counts (R9) |  |
| Weibull fit | 2 | 1 | 1.3 | 0.2 | T1 | one full test | 174 | 174 | 174 | Weibull Fisher information |  |
| Weibull fit | 2 | 1 | 1.3 | 0.2 | T2 | separate pass/fail test at each load | 487 | 487 | 42.67 | binomial (R9) |  |
| Weibull fit | 2 | 1 | 1.3 | 0.2 | T2 | one test to the highest load, breaking loads recorded | 407 | 407 | 97.01 | binomial (R9) |  |
| Weibull fit | 2 | 1 | 1.3 | 0.2 | T4 | record counts, sequences run past the lowest load | 72 | 1241 | 277 | Poisson count (R9) |  |
| Weibull fit | 2 | 1 | 1.3 | 0.2 | T5 | separate inverse-sampling test at each load | 44 | 497.7 | 44 | geometric counts (R9) |  |
| Weibull fit | 5 | 1 | 1.3 | 0.1 | T1 | one full test | 696 | 696 | 696 | Weibull Fisher information |  |
| Weibull fit | 5 | 1 | 1.3 | 0.1 | T2 | separate pass/fail test at each load | 4166 | 4166 | 432 | binomial (R9) |  |
| Weibull fit | 5 | 1 | 1.3 | 0.1 | T2 | one test to the highest load, breaking loads recorded | 1625 | 1625 | 387.3 | binomial (R9) |  |
| Weibull fit | 5 | 1 | 1.3 | 0.1 | T4 | record counts, sequences run past the lowest load | 285 | 4914 | 1096 | Poisson count (R9) |  |
| Weibull fit | 5 | 1 | 1.3 | 0.1 | T5 | separate inverse-sampling test at each load | 435 | 4196 | 435 | geometric counts (R9) |  |
| Weibull fit | 5 | 1 | 1.3 | 0.2 | T1 | one full test | 174 | 174 | 174 | Weibull Fisher information |  |
| Weibull fit | 5 | 1 | 1.3 | 0.2 | T2 | separate pass/fail test at each load | 1044 | 1044 | 108.2 | binomial (R9) |  |
| Weibull fit | 5 | 1 | 1.3 | 0.2 | T2 | one test to the highest load, breaking loads recorded | 407 | 407 | 97.01 | binomial (R9) |  |
| Weibull fit | 5 | 1 | 1.3 | 0.2 | T4 | record counts, sequences run past the lowest load | 72 | 1241 | 277 | Poisson count (R9) |  |
| Weibull fit | 5 | 1 | 1.3 | 0.2 | T5 | separate inverse-sampling test at each load | 110 | 1058 | 110 | geometric counts (R9) |  |
| Weibull fit | 10 | 1 | 1.3 | 0.1 | T1 | one full test | 696 | 696 | 696 | Weibull Fisher information |  |
| Weibull fit | 10 | 1 | 1.3 | 0.1 | T2 | separate pass/fail test at each load | 8066 | 8066 | 865.8 | binomial (R9) |  |
| Weibull fit | 10 | 1 | 1.3 | 0.1 | T2 | one test to the highest load, breaking loads recorded | 1625 | 1625 | 387.3 | binomial (R9) |  |
| Weibull fit | 10 | 1 | 1.3 | 0.1 | T4 | record counts, sequences run past the lowest load | 285 | 4914 | 1096 | Poisson count (R9) |  |
| Weibull fit | 10 | 1 | 1.3 | 0.1 | T5 | separate inverse-sampling test at each load | 872 | 8125 | 872 | geometric counts (R9) |  |
| Weibull fit | 10 | 1 | 1.3 | 0.2 | T1 | one full test | 174 | 174 | 174 | Weibull Fisher information |  |
| Weibull fit | 10 | 1 | 1.3 | 0.2 | T2 | separate pass/fail test at each load | 2019 | 2019 | 216.8 | binomial (R9) |  |
| Weibull fit | 10 | 1 | 1.3 | 0.2 | T2 | one test to the highest load, breaking loads recorded | 407 | 407 | 97.01 | binomial (R9) |  |
| Weibull fit | 10 | 1 | 1.3 | 0.2 | T4 | record counts, sequences run past the lowest load | 72 | 1241 | 277 | Poisson count (R9) |  |
| Weibull fit | 10 | 1 | 1.3 | 0.2 | T5 | separate inverse-sampling test at each load | 222 | 2064 | 222 | geometric counts (R9) |  |
| Weibull fit | 20 | 1 | 1.3 | 0.1 | T1 | one full test | 696 | 696 | 696 | Weibull Fisher information |  |
| Weibull fit | 20 | 1 | 1.3 | 0.1 | T2 | separate pass/fail test at each load | 15914 | 15914 | 1734 | binomial (R9) |  |
| Weibull fit | 20 | 1 | 1.3 | 0.1 | T2 | one test to the highest load, breaking loads recorded | 1625 | 1625 | 387.3 | binomial (R9) |  |
| Weibull fit | 20 | 1 | 1.3 | 0.1 | T4 | record counts, sequences run past the lowest load | 285 | 4914 | 1096 | Poisson count (R9) |  |
| Weibull fit | 20 | 1 | 1.3 | 0.1 | T5 | separate inverse-sampling test at each load | 1741 | 1.599e+04 | 1741 | geometric counts (R9) |  |
| Weibull fit | 20 | 1 | 1.3 | 0.2 | T1 | one full test | 174 | 174 | 174 | Weibull Fisher information |  |
| Weibull fit | 20 | 1 | 1.3 | 0.2 | T2 | separate pass/fail test at each load | 3985 | 3985 | 434.2 | binomial (R9) |  |
| Weibull fit | 20 | 1 | 1.3 | 0.2 | T2 | one test to the highest load, breaking loads recorded | 407 | 407 | 97.01 | binomial (R9) |  |
| Weibull fit | 20 | 1 | 1.3 | 0.2 | T4 | record counts, sequences run past the lowest load | 72 | 1241 | 277 | Poisson count (R9) |  |
| Weibull fit | 20 | 1 | 1.3 | 0.2 | T5 | separate inverse-sampling test at each load | 443 | 4064 | 443 | geometric counts (R9) |  |
| Weibull fit | 2 | 1 | 1.3 | 0.1 | T3 | record values, sequences run past the lowest load | 95 | 1642 | 365.6 | simulated at the lowest load (1000 experiments) | 0.09934 |
| Weibull fit | 5 | 1 | 1.3 | 0.1 | T3 | record values, sequences run past the lowest load | 95 | 1642 | 365.6 | simulated at the lowest load (1000 experiments) | 0.09934 |
| Weibull fit | 10 | 1 | 1.3 | 0.1 | T3 | record values, sequences run past the lowest load | 95 | 1642 | 365.6 | simulated at the lowest load (1000 experiments) | 0.09934 |
| Weibull fit | 20 | 1 | 1.3 | 0.1 | T3 | record values, sequences run past the lowest load | 95 | 1642 | 365.6 | simulated at the lowest load (1000 experiments) | 0.09934 |
| Weibull fit | 2 | 1 | 1.3 | 0.2 | T3 | record values, sequences run past the lowest load | 28 | 484 | 107.5 | simulated at the lowest load (1000 experiments) | 0.193 |
| Weibull fit | 5 | 1 | 1.3 | 0.2 | T3 | record values, sequences run past the lowest load | 28 | 484 | 107.5 | simulated at the lowest load (1000 experiments) | 0.193 |
| Weibull fit | 10 | 1 | 1.3 | 0.2 | T3 | record values, sequences run past the lowest load | 28 | 484 | 107.5 | simulated at the lowest load (1000 experiments) | 0.193 |
| Weibull fit | 20 | 1 | 1.3 | 0.2 | T3 | record values, sequences run past the lowest load | 28 | 484 | 107.5 | simulated at the lowest load (1000 experiments) | 0.193 |
| Weibull fit | 2 | 1 | 1.3 | 0.1 | T3/ML | record values, sequences run past the lowest load | 64 | 1109 | 246 | simulated at the lowest load (500 experiments) | 0.09587 |
| Weibull fit | 5 | 1 | 1.3 | 0.1 | T3/ML | record values, sequences run past the lowest load | 64 | 1109 | 246 | simulated at the lowest load (500 experiments) | 0.09587 |
| Weibull fit | 10 | 1 | 1.3 | 0.1 | T3/ML | record values, sequences run past the lowest load | 64 | 1109 | 246 | simulated at the lowest load (500 experiments) | 0.09587 |
| Weibull fit | 20 | 1 | 1.3 | 0.1 | T3/ML | record values, sequences run past the lowest load | 64 | 1109 | 246 | simulated at the lowest load (500 experiments) | 0.09587 |
| Weibull fit | 2 | 1 | 1.3 | 0.2 | T3/ML | record values, sequences run past the lowest load | 19 | 326.6 | 73.17 | simulated at the lowest load (500 experiments) | 0.1944 |
| Weibull fit | 5 | 1 | 1.3 | 0.2 | T3/ML | record values, sequences run past the lowest load | 19 | 326.6 | 73.17 | simulated at the lowest load (500 experiments) | 0.1944 |
| Weibull fit | 10 | 1 | 1.3 | 0.2 | T3/ML | record values, sequences run past the lowest load | 19 | 326.6 | 73.17 | simulated at the lowest load (500 experiments) | 0.1944 |
| Weibull fit | 20 | 1 | 1.3 | 0.2 | T3/ML | record values, sequences run past the lowest load | 19 | 326.6 | 73.17 | simulated at the lowest load (500 experiments) | 0.1944 |
| lognormal fit | 2 | 1 | 1.3 | 0.1 | T2 | separate pass/fail test at each load | 1545 | 1545 | 160.8 | binomial (R9) |  |
| lognormal fit | 2 | 1 | 1.3 | 0.1 | T2 | one test to the highest load, breaking loads recorded | 1335 | 1335 | 430.7 | binomial (R9) |  |
| lognormal fit | 2 | 1 | 1.3 | 0.1 | T4 | record counts, sequences run past the lowest load | 267 | 3830 | 978.1 | Poisson count (R9) |  |
| lognormal fit | 2 | 1 | 1.3 | 0.1 | T5 | separate inverse-sampling test at each load | 162 | 1559 | 162 | geometric counts (R9) |  |

*36 further rows in the CSV.*

**Table `tables/designs.csv`.** Destructive-test designs T1-T5 at each load and size, for the fitted Weibull and the fitted lognormal as truth: mean fibres loaded and destroyed, relative RMSE of F-hat(t), and the coverage (with Monte Carlo SE) and mean width of the design's nominal 95 % interval for F(t). Analytic rows from R1 and R9 (T1 from the Weibull Fisher information); simulated rows check them. T3/ML and T4/ML are the parametric record likelihoods (with and without survivor counts).

| design | parent | t | size | kind | loaded_mean | destroyed_mean | rel_rmse | coverage | coverage_se | mean_width | basis |
|---|---|---|---|---|---|---|---|---|---|---|---|
| T1 | Weibull fit | 1 | 20 | analytic | 20 | 20 | 0.5896 |  |  |  | Weibull Fisher information |
| T2 | Weibull fit | 1 | 20 | analytic | 20 | 1.16 | 0.9012 |  |  |  | binomial (R9) |
| T1 | Weibull fit | 1 | 50 | analytic | 50 | 50 | 0.3729 |  |  |  | Weibull Fisher information |
| T2 | Weibull fit | 1 | 50 | analytic | 50 | 2.9 | 0.57 |  |  |  | binomial (R9) |
| T1 | Weibull fit | 1 | 100 | analytic | 100 | 100 | 0.2637 |  |  |  | Weibull Fisher information |
| T2 | Weibull fit | 1 | 100 | analytic | 100 | 5.8 | 0.403 |  |  |  | binomial (R9) |
| T1 | Weibull fit | 1 | 200 | analytic | 200 | 200 | 0.1865 |  |  |  | Weibull Fisher information |
| T2 | Weibull fit | 1 | 200 | analytic | 200 | 11.6 | 0.285 |  |  |  | binomial (R9) |
| T1 | Weibull fit | 1 | 500 | analytic | 500 | 500 | 0.1179 |  |  |  | Weibull Fisher information |
| T2 | Weibull fit | 1 | 500 | analytic | 500 | 29 | 0.1802 |  |  |  | binomial (R9) |
| T3 | Weibull fit | 1 | 2 | analytic | 34.48 | 7.695 |  |  |  |  | simulation only |
| T4 | Weibull fit | 1 | 2 | analytic | 34.48 | 7.695 | 1.193 |  |  |  | Poisson count (R9) |
| T5 | Weibull fit | 1 | 2 | analytic | 34.48 | 2 | 0.6863 |  |  |  | geometric counts (R9) |
| T3 | Weibull fit | 1 | 5 | analytic | 86.21 | 19.24 |  |  |  |  | simulation only |
| T4 | Weibull fit | 1 | 5 | analytic | 86.21 | 19.24 | 0.7546 |  |  |  | Poisson count (R9) |
| T5 | Weibull fit | 1 | 5 | analytic | 86.21 | 5 | 0.4341 |  |  |  | geometric counts (R9) |
| T3 | Weibull fit | 1 | 10 | analytic | 172.4 | 38.47 |  |  |  |  | simulation only |
| T4 | Weibull fit | 1 | 10 | analytic | 172.4 | 38.47 | 0.5336 |  |  |  | Poisson count (R9) |
| T5 | Weibull fit | 1 | 10 | analytic | 172.4 | 10 | 0.3069 |  |  |  | geometric counts (R9) |
| T3 | Weibull fit | 1 | 20 | analytic | 344.8 | 76.95 |  |  |  |  | simulation only |
| T4 | Weibull fit | 1 | 20 | analytic | 344.8 | 76.95 | 0.3773 |  |  |  | Poisson count (R9) |
| T5 | Weibull fit | 1 | 20 | analytic | 344.8 | 20 | 0.217 |  |  |  | geometric counts (R9) |
| T3 | Weibull fit | 1 | 50 | analytic | 862.1 | 192.4 |  |  |  |  | simulation only |
| T4 | Weibull fit | 1 | 50 | analytic | 862.1 | 192.4 | 0.2386 |  |  |  | Poisson count (R9) |
| T5 | Weibull fit | 1 | 50 | analytic | 862.1 | 50 | 0.1373 |  |  |  | geometric counts (R9) |
| T1 | Weibull fit | 1 | 50 | simulated | 50 | 50 | 0.3693 | 0.945 | 0.007209 | 0.08885 | 1000 simulated experiments |
| T1 | Weibull fit | 1 | 500 | simulated | 500 | 500 | 0.1204 | 0.943 | 0.007332 | 0.02689 | 1000 simulated experiments |
| T2 | Weibull fit | 1 | 50 | simulated | 50 | 2.966 | 0.5592 | 0.979 | 0.004534 | 0.1475 | 1000 simulated experiments |
| T2 | Weibull fit | 1 | 500 | simulated | 500 | 28.97 | 0.1826 | 0.958 | 0.006343 | 0.04285 | 1000 simulated experiments |
| T3 | Weibull fit | 1 | 5 | simulated | 85.18 | 19.27 | 0.6904 | 0.941 | 0.007451 | 0.1305 | 1000 simulated experiments |
| T3 | Weibull fit | 1 | 50 | simulated | 868.1 | 192.5 | 0.1404 | 0.957 | 0.006415 | 0.03188 | 1000 simulated experiments |
| T4 | Weibull fit | 1 | 5 | simulated | 84.91 | 19.29 | 1.015 | 0.967 | 0.005649 | 0.2231 | 1000 simulated experiments |
| T4 | Weibull fit | 1 | 50 | simulated | 859.3 | 192.6 | 0.2489 | 0.941 | 0.007451 | 0.05669 | 1000 simulated experiments |
| T5 | Weibull fit | 1 | 5 | simulated | 85.16 | 5 | 0.7183 | 0.945 | 0.007209 | 0.118 | 1000 simulated experiments |
| T5 | Weibull fit | 1 | 50 | simulated | 860.7 | 50 | 0.1397 | 0.96 | 0.006197 | 0.03176 | 1000 simulated experiments |
| T3/ML | Weibull fit | 1 | 5 | simulated | 88.38 | 19.41 | 0.5244 | 0.938 | 0.01078 | 0.09694 | 500 simulated experiments |
| T3/ML | Weibull fit | 1 | 50 | simulated | 862.4 | 191.7 | 0.1166 | 0.948 | 0.009929 | 0.0259 | 500 simulated experiments |
| T4/ML | Weibull fit | 1 | 5 | simulated | 85.81 | 19.3 | 0.8603 |  |  |  | 500 simulated experiments |
| T4/ML | Weibull fit | 1 | 50 | simulated | 851.9 | 191.2 | 0.2308 |  |  |  | 500 simulated experiments |
| T1 | Weibull fit | 1.3 | 20 | analytic | 20 | 20 | 0.3259 |  |  |  | Weibull Fisher information |
| T2 | Weibull fit | 1.3 | 20 | analytic | 20 | 4.767 | 0.3997 |  |  |  | binomial (R9) |
| T1 | Weibull fit | 1.3 | 50 | analytic | 50 | 50 | 0.2061 |  |  |  | Weibull Fisher information |
| T2 | Weibull fit | 1.3 | 50 | analytic | 50 | 11.92 | 0.2528 |  |  |  | binomial (R9) |
| T1 | Weibull fit | 1.3 | 100 | analytic | 100 | 100 | 0.1458 |  |  |  | Weibull Fisher information |
| T2 | Weibull fit | 1.3 | 100 | analytic | 100 | 23.83 | 0.1788 |  |  |  | binomial (R9) |
| T1 | Weibull fit | 1.3 | 200 | analytic | 200 | 200 | 0.1031 |  |  |  | Weibull Fisher information |
| T2 | Weibull fit | 1.3 | 200 | analytic | 200 | 47.67 | 0.1264 |  |  |  | binomial (R9) |
| T1 | Weibull fit | 1.3 | 500 | analytic | 500 | 500 | 0.06518 |  |  |  | Weibull Fisher information |
| T2 | Weibull fit | 1.3 | 500 | analytic | 500 | 119.2 | 0.07994 |  |  |  | binomial (R9) |
| T3 | Weibull fit | 1.3 | 2 | analytic | 8.391 | 4.868 |  |  |  |  | simulation only |
| T4 | Weibull fit | 1.3 | 2 | analytic | 8.391 | 4.868 | 0.8468 |  |  |  | Poisson count (R9) |
| T5 | Weibull fit | 1.3 | 2 | analytic | 8.391 | 2 | 0.6171 |  |  |  | geometric counts (R9) |
| T3 | Weibull fit | 1.3 | 5 | analytic | 20.98 | 12.17 |  |  |  |  | simulation only |
| T4 | Weibull fit | 1.3 | 5 | analytic | 20.98 | 12.17 | 0.5355 |  |  |  | Poisson count (R9) |
| T5 | Weibull fit | 1.3 | 5 | analytic | 20.98 | 5 | 0.3903 |  |  |  | geometric counts (R9) |
| T3 | Weibull fit | 1.3 | 10 | analytic | 41.96 | 24.34 |  |  |  |  | simulation only |
| T4 | Weibull fit | 1.3 | 10 | analytic | 41.96 | 24.34 | 0.3787 |  |  |  | Poisson count (R9) |
| T5 | Weibull fit | 1.3 | 10 | analytic | 41.96 | 10 | 0.276 |  |  |  | geometric counts (R9) |
| T3 | Weibull fit | 1.3 | 20 | analytic | 83.91 | 48.68 |  |  |  |  | simulation only |
| T4 | Weibull fit | 1.3 | 20 | analytic | 83.91 | 48.68 | 0.2678 |  |  |  | Poisson count (R9) |

*96 further rows in the CSV.*

![Empirical distribution of the 63 breaking strengths (observations drawn in the image only; the CSV gives the empirical distribution, its band and the fitted curves on a grid of step 0.1, coarser than the 0.01 resolution of the data; source: Smith and Naylor 1987 via R package ismev, GPL >= 2) with its pointwise Clopper-Pearson band and the fitted Weibull, lognormal and gamma distribution functions; dotted lines mark the proof loads.](figures/ecdf_fits.png)

*Figure `figures/ecdf_fits.png`.* Empirical distribution of the 63 breaking strengths (observations drawn in the image only; the CSV gives the empirical distribution, its band and the fitted curves on a grid of step 0.1, coarser than the 0.01 resolution of the data; source: Smith and Naylor 1987 via R package ismev, GPL >= 2) with its pointwise Clopper-Pearson band and the fitted Weibull, lognormal and gamma distribution functions; dotted lines mark the proof loads.

![Relative RMSE of the estimated breaking fraction F(t) against the mean number of fibres destroyed (a, c) and loaded (b, d), at t = 1.0 (a, b) and t = 1.3 (c, d): analytic curves (lines; T3 has none) and simulated check points, with the fitted Weibull (solid, circles) and lognormal (dashed, squares) as truth. T1 fits a Weibull; under the lognormal truth it is misspecified, and its error is then dominated by bias and does not fall with N.](figures/design_efficiency.png)

*Figure `figures/design_efficiency.png`.* Relative RMSE of the estimated breaking fraction F(t) against the mean number of fibres destroyed (a, c) and loaded (b, d), at t = 1.0 (a, b) and t = 1.3 (c, d): analytic curves (lines; T3 has none) and simulated check points, with the fitted Weibull (solid, circles) and lognormal (dashed, squares) as truth. T1 fits a Weibull; under the lognormal truth it is misspecified, and its error is then dominated by bias and does not fall with N.

The fraction of fibres that break is F(1.0) = 0.09524 (exact 95 % interval 0.03576 to 0.1959) and F(1.3) = 0.2381 (0.1398 to 0.3621). Jittering the values within their resolution of 0.01 moves F-hat(1.0) between 0.09524 and 0.09524, and F-hat(1.3) between 0.2222 and 0.2381 (200 jitterings; the strict rule x <= t is used throughout).

Fitted models (maximum likelihood, location 0):

- weibull: c = 5.781, scale = 1.628, loglik = -15.21
- lognormal: mu = 0.3811, sigma = 0.2578, loglik = -28
- gamma: a = 17.44, scale = 0.0864, loglik = -23.95


## Gates

The data set records no testing order, so the gates G1 and G2 do not apply; only the tie summary does (49 distinct values among 63; largest multiplicity 4).


## Coordinate

**Table `tables/coordinates.csv`.** At each proof load t and record order k: the fraction F(t) of fibres that break (the domain quantity), the coordinate u = -k ln F(t) with its interval and method, and the residual measure of lower records D-bar_{n,m}(u) with its end-point interval, the conditioning probabilities P(U_n < u) and P(U_m < u), and kappa. Thresholds fixed in advance. (Template F: threshold fixed in advance)

| t | k | method | F | F_low | F_high | u | u_low | u_high | n | m | measure | measure_low | measure_high | cond_prob_n | cond_prob_m | kappa | h_tot |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1 | Clopper-Pearson (exact) | 0.09524 | 0.03576 | 0.1959 | 2.351 | 1.63 | 3.331 | 2 | 1 | 0.3201 | 0.2843 | 0.3591 | 0.6808 | 0.9048 | 6.984 | 0.4228 |
| 1 | 1 | Clopper-Pearson (exact) | 0.09524 | 0.03576 | 0.1959 | 2.351 | 1.63 | 3.331 | 3 | 1 | 0.7489 | 0.6513 | 0.8688 | 0.4175 | 0.9048 | 5.704 | 1.152 |
| 1 | 1 | Weibull parametric bootstrap | 0.058 | 0.02528 | 0.1049 | 2.847 | 2.255 | 3.678 | 2 | 1 | 0.3413 | 0.3156 | 0.3701 | 0.7769 | 0.942 | 8.567 | 0.4228 |
| 1 | 1 | Weibull parametric bootstrap | 0.058 | 0.02528 | 0.1049 | 2.847 | 2.255 | 3.678 | 3 | 1 | 0.812 | 0.7362 | 0.9061 | 0.5418 | 0.942 | 6.618 | 1.152 |
| 1 | 2 | Clopper-Pearson (exact) | 0.09524 | 0.03576 | 0.1959 | 4.703 | 3.261 | 6.662 | 2 | 1 | 0.3941 | 0.3567 | 0.4153 | 0.9483 | 0.9909 | 10.91 | 0.4228 |
| 1 | 2 | Clopper-Pearson (exact) | 0.09524 | 0.03576 | 0.1959 | 4.703 | 3.261 | 6.662 | 3 | 1 | 0.9977 | 0.8609 | 1.1 | 0.848 | 0.9909 | 6.605 | 1.152 |
| 1 | 2 | Weibull parametric bootstrap | 0.058 | 0.02528 | 0.1049 | 5.695 | 4.51 | 7.356 | 2 | 1 | 0.4079 | 0.3905 | 0.4183 | 0.9775 | 0.9966 | 19.89 | 0.4228 |
| 1 | 2 | Weibull parametric bootstrap | 0.058 | 0.02528 | 0.1049 | 5.695 | 4.51 | 7.356 | 3 | 1 | 1.06 | 0.9827 | 1.118 | 0.9229 | 0.9966 | 10.43 | 1.152 |
| 1.3 | 1 | Clopper-Pearson (exact) | 0.2381 | 0.1398 | 0.3621 | 1.435 | 1.016 | 1.967 | 2 | 1 | 0.2739 | 0.2506 | 0.3017 | 0.4202 | 0.7619 | 5.048 | 0.4228 |
| 1.3 | 1 | Clopper-Pearson (exact) | 0.2381 | 0.1398 | 0.3621 | 1.435 | 1.016 | 1.967 | 3 | 1 | 0.6243 | 0.5664 | 0.6975 | 0.175 | 0.7619 | 4.509 | 1.152 |
| 1.3 | 1 | Weibull parametric bootstrap | 0.2383 | 0.1545 | 0.3306 | 1.434 | 1.107 | 1.867 | 2 | 1 | 0.2738 | 0.2558 | 0.2966 | 0.4199 | 0.7617 | 5.047 | 0.4228 |
| 1.3 | 1 | Weibull parametric bootstrap | 0.2383 | 0.1545 | 0.3306 | 1.434 | 1.107 | 1.867 | 3 | 1 | 0.6242 | 0.5789 | 0.6839 | 0.1748 | 0.7617 | 4.508 | 1.152 |
| 1.3 | 2 | Clopper-Pearson (exact) | 0.2381 | 0.1398 | 0.3621 | 2.87 | 2.032 | 3.935 | 2 | 1 | 0.3422 | 0.3049 | 0.3772 | 0.7806 | 0.9433 | 4.326 | 0.4228 |
| 1.3 | 2 | Clopper-Pearson (exact) | 0.2381 | 0.1398 | 0.3621 | 2.87 | 2.032 | 3.935 | 3 | 1 | 0.8148 | 0.7062 | 0.9318 | 0.5471 | 0.9433 | 3.333 | 1.152 |
| 1.3 | 2 | Weibull parametric bootstrap | 0.2383 | 0.1545 | 0.3306 | 2.868 | 2.214 | 3.735 | 2 | 1 | 0.3422 | 0.3137 | 0.3717 | 0.7803 | 0.9432 | 4.322 | 0.4228 |
| 1.3 | 2 | Weibull parametric bootstrap | 0.2383 | 0.1545 | 0.3306 | 2.868 | 2.214 | 3.735 | 3 | 1 | 0.8145 | 0.7307 | 0.9119 | 0.5466 | 0.9432 | 3.331 | 1.152 |

The Weibull bootstrap used 999 converged refits of 999.


## What the measure adds

At a fixed load, the measure D-bar_{n,m}(u) is a function of F(t) alone and adds no statistical information. The coordinate u = -ln F(t) has a reading of its own: it is the expected number of lower records above t in one sequence, that is, the extra fibres a record-breaking sequence destroys compared with T5.

> For fixed n, m and k, the measure at a fixed threshold t is a function of F(t) alone, through u = −k ln F(t); it carries no information about the parent beyond F(t).


## What it cannot do

**Table `tables/matched_parents.csv`.** Weibull, lognormal and gamma parents matched to the estimated F(1.0) = 0.09524: identical lower-record measure D-bar_{2,1}(u) at the load, different B1 and B10 lives. (Template F: threshold fixed in advance)

| family | setting | F_at_1 | u | measure_21 | cond_prob_n | cond_prob_m | B1_life | B10_life |
|---|---|---|---|---|---|---|---|---|
| weibull | c = 2 | 0.09524 | 2.351 | 0.3201 | 0.6808 | 0.9048 | 0.3169 | 1.026 |
| lognormal | sigma = 1 | 0.09524 | 2.351 | 0.3201 | 0.6808 | 0.9048 | 0.3616 | 1.028 |
| gamma | a = 2 | 0.09524 | 2.351 | 0.3201 | 0.6808 | 0.9048 | 0.2876 | 1.03 |

![Three parents matched to F(1.0) = 0.09524: their distribution functions cross at t = 1.0 (a), so the lower-record measure agrees at that load (b), while their B1 lives differ (c).](figures/matched_parents.png)

*Figure `figures/matched_parents.png`.* Three parents matched to F(1.0) = 0.09524: their distribution functions cross at t = 1.0 (a), so the lower-record measure agrees at that load (b), while their B1 lives differ (c).

Parents with the same F(1.0) have the same measure but different B1 and B10 lives (Table 1.4, Figure 1.3), so the measure cannot replace a lifetime model. The design comparison assumes that proof loading does not weaken surviving fibres, and with 63 values it rests on fitted models; it is shown for two families.


## Provenance

The environment, data hashes, seeds and fixed choices are in `provenance.csv`; warnings and timings are in `run_log.txt`.
