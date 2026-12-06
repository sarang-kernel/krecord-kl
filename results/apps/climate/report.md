---
case_id: climate
kinds: upper
synthetic: false
---

# Case study 2: record extremes in climate and hydrology

## Decision

For each series, whether a stationary analysis can be reported. Fort Collins precipitation: gate not rejected (G1 p_adj = 0.59, G2 p_adj = 0.055). Venice sea level: gate rejected (G1 p_adj = 0.0004, G2 p_adj = 0.0004). Fort Collins TMAX: gate rejected (G1 p_adj = 0.0004, G2 p_adj = 0.0004). Central Park TMAX: gate not rejected (G1 p_adj = 0.17, G2 p_adj = 0.74). Central Park precipitation: gate not rejected (G1 p_adj = 0.38, G2 p_adj = 0.38). Potomac discharge: gate not rejected (G1 p_adj = 0.98, G2 p_adj = 0.59). Venice: after a linear trend in location the residual gate is not rejected for every J, so the trend model is reported (Table 2.6). For Venice sea level, Fort Collins TMAX non-stationarity is the finding; no stationary return levels are reported.


## Domain results

**Table `tables/data_cards.csv`.** Data cards: source, first and last year, years dropped for fewer than 90 % valid days, ties among the annual maxima and their resolution, licence.

| series | source | unit | first_year | last_year | years | dropped_years | tied_maxima | distinct_maxima | resolution | licence | note |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Fort Collins precipitation | daily precipitation, R package extRemes data set Fort | in | 1900 | 1999 | 100 | none | 42 | 78 | 0.01 | package License field (recorded from DESCRIPTION at fetch) |  |
| Venice sea level | annual maximum (rank 1) of venice2, R package evd | cm | 1887 | 2011 | 125 | none | 101 | 61 | 1 | package License field (recorded from DESCRIPTION at fetch) |  |
| Fort Collins TMAX | GHCN-Daily USC00053005 TMAX | deg C | 1895 | 2025 | 131 | 1893 1894 | 130 | 14 | 0.5 | US federal data (17 U.S.C. 105); US stations only | station moves and inhomogeneities not corrected; values lie on the whole-degree Fahrenheit grid converted to deg C (steps of 5/9 deg C) |
| Central Park TMAX | GHCN-Daily USW00094728 TMAX | deg C | 1869 | 2025 | 157 | none | 155 | 16 | 0.5 | US federal data (17 U.S.C. 105); US stations only | station moves and inhomogeneities not corrected; values lie on the whole-degree Fahrenheit grid converted to deg C (steps of 5/9 deg C) |
| Central Park precipitation | GHCN-Daily USW00094728 PRCP | mm | 1869 | 2025 | 157 | none | 63 | 122 | 0.2 | US federal data (17 U.S.C. 105); US stations only | station moves and inhomogeneities not corrected |
| Potomac discharge | USGS-01646500 daily mean discharge, water years (October to September) | ft3/s | 1931 | 2025 | 95 | 1930 | 16 | 86 | 100 | US federal data; provisional values may be revised | regulation and withdrawals upstream not corrected; all values approved |

**Table `tables/return_levels.csv`.** GEV T-year levels t-hat_T with approximate (parametric percentile bootstrap) intervals; the measure at the T-year level, D_{n,m}(k ln T), which is the same for every data set; and the 5 %, 50 % and 95 % points of the true exceedance probability at the estimated level (nominal 1/T); the 95 % profile-likelihood interval of the level (t_profile_low, t_profile_high; Coles 2001, section 3.3.3), beside the bootstrap interval (an infinite end: the deviance stays below the chi-squared point over the whole search range); and the number of the B GEV refits that failed or did not converge, which are excluded. A series whose gate rejects has one row, 'gate rejected'. (Template D: threshold chosen from the data)

| series | T | t_hat | t_low | t_high | t_profile_low | t_profile_high | k | n | m | s | measure_data_free | cond_prob_n | cond_prob_m | nominal_exceedance | true_exceedance_q05 | true_exceedance_q50 | true_exceedance_q95 | bootstrap_B | bootstrap_failed | note |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Fort Collins precipitation | 10 | 2.814 | 2.445 | 3.206 | 2.487 | 3.352 | 1 | 2 | 1 | 2.303 | 0.04019 | 0.3303 | 0.1 | 0.1 | 0.06797 | 0.1014 | 0.1485 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Fort Collins precipitation | 10 | 2.814 | 2.445 | 3.206 | 2.487 | 3.352 | 1 | 3 | 1 | 2.303 | 0.1904 | 0.5954 | 0.1 | 0.1 | 0.06797 | 0.1014 | 0.1485 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Fort Collins precipitation | 10 | 2.814 | 2.445 | 3.206 | 2.487 | 3.352 | 2 | 2 | 1 | 4.605 | 0.01454 | 0.05605 | 0.01 | 0.1 | 0.06797 | 0.1014 | 0.1485 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Fort Collins precipitation | 10 | 2.814 | 2.445 | 3.206 | 2.487 | 3.352 | 2 | 3 | 1 | 4.605 | 0.06742 | 0.1621 | 0.01 | 0.1 | 0.06797 | 0.1014 | 0.1485 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Fort Collins precipitation | 10 | 2.814 | 2.445 | 3.206 | 2.487 | 3.352 | 3 | 2 | 1 | 6.908 | 0.007465 | 0.007908 | 0.001 | 0.1 | 0.06797 | 0.1014 | 0.1485 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Fort Collins precipitation | 10 | 2.814 | 2.445 | 3.206 | 2.487 | 3.352 | 3 | 3 | 1 | 6.908 | 0.0337 | 0.03177 | 0.001 | 0.1 | 0.06797 | 0.1014 | 0.1485 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Fort Collins precipitation | 50 | 4.32 | 3.388 | 5.673 | 3.498 | 6.173 | 1 | 2 | 1 | 3.912 | 0.01876 | 0.09824 | 0.02 | 0.02 | 0.00808 | 0.02044 | 0.04531 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Fort Collins precipitation | 50 | 4.32 | 3.388 | 5.673 | 3.498 | 6.173 | 1 | 3 | 1 | 3.912 | 0.08774 | 0.2513 | 0.02 | 0.02 | 0.00808 | 0.02044 | 0.04531 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Fort Collins precipitation | 50 | 4.32 | 3.388 | 5.673 | 3.498 | 6.173 | 2 | 2 | 1 | 7.824 | 0.006031 | 0.00353 | 0.0004 | 0.02 | 0.00808 | 0.02044 | 0.04531 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Fort Collins precipitation | 50 | 4.32 | 3.388 | 5.673 | 3.498 | 6.173 | 2 | 3 | 1 | 7.824 | 0.02699 | 0.01577 | 0.0004 | 0.02 | 0.00808 | 0.02044 | 0.04531 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Fort Collins precipitation | 50 | 4.32 | 3.388 | 5.673 | 3.498 | 6.173 | 3 | 2 | 1 | 11.74 | 0.002945 | 0.0001019 | 8e-06 | 0.02 | 0.00808 | 0.02044 | 0.04531 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Fort Collins precipitation | 50 | 4.32 | 3.388 | 5.673 | 3.498 | 6.173 | 3 | 3 | 1 | 11.74 | 0.01283 | 0.0006528 | 8e-06 | 0.02 | 0.00808 | 0.02044 | 0.04531 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Fort Collins precipitation | 100 | 5.099 | 3.782 | 7.239 | 3.927 | 7.996 | 1 | 2 | 1 | 4.605 | 0.01454 | 0.05605 | 0.01 | 0.01 | 0.002998 | 0.01036 | 0.02877 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Fort Collins precipitation | 100 | 5.099 | 3.782 | 7.239 | 3.927 | 7.996 | 1 | 3 | 1 | 4.605 | 0.06742 | 0.1621 | 0.01 | 0.01 | 0.002998 | 0.01036 | 0.02877 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Fort Collins precipitation | 100 | 5.099 | 3.782 | 7.239 | 3.927 | 7.996 | 2 | 2 | 1 | 9.21 | 0.004537 | 0.001021 | 0.0001 | 0.01 | 0.002998 | 0.01036 | 0.02877 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Fort Collins precipitation | 100 | 5.099 | 3.782 | 7.239 | 3.927 | 7.996 | 2 | 3 | 1 | 9.21 | 0.02008 | 0.005263 | 0.0001 | 0.01 | 0.002998 | 0.01036 | 0.02877 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Fort Collins precipitation | 100 | 5.099 | 3.782 | 7.239 | 3.927 | 7.996 | 3 | 2 | 1 | 13.82 | 0.002189 | 1.482e-05 | 1e-06 | 0.01 | 0.002998 | 0.01036 | 0.02877 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Fort Collins precipitation | 100 | 5.099 | 3.782 | 7.239 | 3.927 | 7.996 | 3 | 3 | 1 | 13.82 | 0.009441 | 0.0001102 | 1e-06 | 0.01 | 0.002998 | 0.01036 | 0.02877 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Venice sea level |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  | gate rejected |
| Fort Collins TMAX |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  | gate rejected |
| Central Park TMAX | 10 | 38.38 | 37.96 | 38.79 | 37.99 | 38.86 | 1 | 2 | 1 | 2.303 | 0.04019 | 0.3303 | 0.1 | 0.1 | 0.07419 | 0.1025 | 0.1354 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park TMAX | 10 | 38.38 | 37.96 | 38.79 | 37.99 | 38.86 | 1 | 3 | 1 | 2.303 | 0.1904 | 0.5954 | 0.1 | 0.1 | 0.07419 | 0.1025 | 0.1354 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park TMAX | 10 | 38.38 | 37.96 | 38.79 | 37.99 | 38.86 | 2 | 2 | 1 | 4.605 | 0.01454 | 0.05605 | 0.01 | 0.1 | 0.07419 | 0.1025 | 0.1354 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park TMAX | 10 | 38.38 | 37.96 | 38.79 | 37.99 | 38.86 | 2 | 3 | 1 | 4.605 | 0.06742 | 0.1621 | 0.01 | 0.1 | 0.07419 | 0.1025 | 0.1354 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park TMAX | 10 | 38.38 | 37.96 | 38.79 | 37.99 | 38.86 | 3 | 2 | 1 | 6.908 | 0.007465 | 0.007908 | 0.001 | 0.1 | 0.07419 | 0.1025 | 0.1354 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park TMAX | 10 | 38.38 | 37.96 | 38.79 | 37.99 | 38.86 | 3 | 3 | 1 | 6.908 | 0.0337 | 0.03177 | 0.001 | 0.1 | 0.07419 | 0.1025 | 0.1354 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park TMAX | 50 | 39.93 | 39.22 | 40.61 | 39.37 | 40.95 | 1 | 2 | 1 | 3.912 | 0.01876 | 0.09824 | 0.02 | 0.02 | 0.009362 | 0.02153 | 0.0396 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park TMAX | 50 | 39.93 | 39.22 | 40.61 | 39.37 | 40.95 | 1 | 3 | 1 | 3.912 | 0.08774 | 0.2513 | 0.02 | 0.02 | 0.009362 | 0.02153 | 0.0396 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park TMAX | 50 | 39.93 | 39.22 | 40.61 | 39.37 | 40.95 | 2 | 2 | 1 | 7.824 | 0.006031 | 0.00353 | 0.0004 | 0.02 | 0.009362 | 0.02153 | 0.0396 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park TMAX | 50 | 39.93 | 39.22 | 40.61 | 39.37 | 40.95 | 2 | 3 | 1 | 7.824 | 0.02699 | 0.01577 | 0.0004 | 0.02 | 0.009362 | 0.02153 | 0.0396 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park TMAX | 50 | 39.93 | 39.22 | 40.61 | 39.37 | 40.95 | 3 | 2 | 1 | 11.74 | 0.002945 | 0.0001019 | 8e-06 | 0.02 | 0.009362 | 0.02153 | 0.0396 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park TMAX | 50 | 39.93 | 39.22 | 40.61 | 39.37 | 40.95 | 3 | 3 | 1 | 11.74 | 0.01283 | 0.0006528 | 8e-06 | 0.02 | 0.009362 | 0.02153 | 0.0396 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park TMAX | 100 | 40.46 | 39.59 | 41.32 | 39.79 | 41.79 | 1 | 2 | 1 | 4.605 | 0.01454 | 0.05605 | 0.01 | 0.01 | 0.003388 | 0.01135 | 0.02544 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park TMAX | 100 | 40.46 | 39.59 | 41.32 | 39.79 | 41.79 | 1 | 3 | 1 | 4.605 | 0.06742 | 0.1621 | 0.01 | 0.01 | 0.003388 | 0.01135 | 0.02544 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park TMAX | 100 | 40.46 | 39.59 | 41.32 | 39.79 | 41.79 | 2 | 2 | 1 | 9.21 | 0.004537 | 0.001021 | 0.0001 | 0.01 | 0.003388 | 0.01135 | 0.02544 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park TMAX | 100 | 40.46 | 39.59 | 41.32 | 39.79 | 41.79 | 2 | 3 | 1 | 9.21 | 0.02008 | 0.005263 | 0.0001 | 0.01 | 0.003388 | 0.01135 | 0.02544 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park TMAX | 100 | 40.46 | 39.59 | 41.32 | 39.79 | 41.79 | 3 | 2 | 1 | 13.82 | 0.002189 | 1.482e-05 | 1e-06 | 0.01 | 0.003388 | 0.01135 | 0.02544 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park TMAX | 100 | 40.46 | 39.59 | 41.32 | 39.79 | 41.79 | 3 | 3 | 1 | 13.82 | 0.009441 | 0.0001102 | 1e-06 | 0.01 | 0.003388 | 0.01135 | 0.02544 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 10 | 118.9 | 108.7 | 129.3 | 109.9 | 131.5 | 1 | 2 | 1 | 2.303 | 0.04019 | 0.3303 | 0.1 | 0.1 | 0.07356 | 0.1027 | 0.1374 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 10 | 118.9 | 108.7 | 129.3 | 109.9 | 131.5 | 1 | 3 | 1 | 2.303 | 0.1904 | 0.5954 | 0.1 | 0.1 | 0.07356 | 0.1027 | 0.1374 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 10 | 118.9 | 108.7 | 129.3 | 109.9 | 131.5 | 2 | 2 | 1 | 4.605 | 0.01454 | 0.05605 | 0.01 | 0.1 | 0.07356 | 0.1027 | 0.1374 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 10 | 118.9 | 108.7 | 129.3 | 109.9 | 131.5 | 2 | 3 | 1 | 4.605 | 0.06742 | 0.1621 | 0.01 | 0.1 | 0.07356 | 0.1027 | 0.1374 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 10 | 118.9 | 108.7 | 129.3 | 109.9 | 131.5 | 3 | 2 | 1 | 6.908 | 0.007465 | 0.007908 | 0.001 | 0.1 | 0.07356 | 0.1027 | 0.1374 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 10 | 118.9 | 108.7 | 129.3 | 109.9 | 131.5 | 3 | 3 | 1 | 6.908 | 0.0337 | 0.03177 | 0.001 | 0.1 | 0.07356 | 0.1027 | 0.1374 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 50 | 166.3 | 141.1 | 194.1 | 146.2 | 201.9 | 1 | 2 | 1 | 3.912 | 0.01876 | 0.09824 | 0.02 | 0.02 | 0.009728 | 0.02141 | 0.04134 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 50 | 166.3 | 141.1 | 194.1 | 146.2 | 201.9 | 1 | 3 | 1 | 3.912 | 0.08774 | 0.2513 | 0.02 | 0.02 | 0.009728 | 0.02141 | 0.04134 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 50 | 166.3 | 141.1 | 194.1 | 146.2 | 201.9 | 2 | 2 | 1 | 7.824 | 0.006031 | 0.00353 | 0.0004 | 0.02 | 0.009728 | 0.02141 | 0.04134 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 50 | 166.3 | 141.1 | 194.1 | 146.2 | 201.9 | 2 | 3 | 1 | 7.824 | 0.02699 | 0.01577 | 0.0004 | 0.02 | 0.009728 | 0.02141 | 0.04134 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 50 | 166.3 | 141.1 | 194.1 | 146.2 | 201.9 | 3 | 2 | 1 | 11.74 | 0.002945 | 0.0001019 | 8e-06 | 0.02 | 0.009728 | 0.02141 | 0.04134 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 50 | 166.3 | 141.1 | 194.1 | 146.2 | 201.9 | 3 | 3 | 1 | 11.74 | 0.01283 | 0.0006528 | 8e-06 | 0.02 | 0.009728 | 0.02141 | 0.04134 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 100 | 188.7 | 153.8 | 230.2 | 161.4 | 240.7 | 1 | 2 | 1 | 4.605 | 0.01454 | 0.05605 | 0.01 | 0.01 | 0.003891 | 0.01071 | 0.0262 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 100 | 188.7 | 153.8 | 230.2 | 161.4 | 240.7 | 1 | 3 | 1 | 4.605 | 0.06742 | 0.1621 | 0.01 | 0.01 | 0.003891 | 0.01071 | 0.0262 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 100 | 188.7 | 153.8 | 230.2 | 161.4 | 240.7 | 2 | 2 | 1 | 9.21 | 0.004537 | 0.001021 | 0.0001 | 0.01 | 0.003891 | 0.01071 | 0.0262 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 100 | 188.7 | 153.8 | 230.2 | 161.4 | 240.7 | 2 | 3 | 1 | 9.21 | 0.02008 | 0.005263 | 0.0001 | 0.01 | 0.003891 | 0.01071 | 0.0262 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 100 | 188.7 | 153.8 | 230.2 | 161.4 | 240.7 | 3 | 2 | 1 | 13.82 | 0.002189 | 1.482e-05 | 1e-06 | 0.01 | 0.003891 | 0.01071 | 0.0262 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Central Park precipitation | 100 | 188.7 | 153.8 | 230.2 | 161.4 | 240.7 | 3 | 3 | 1 | 13.82 | 0.009441 | 0.0001102 | 1e-06 | 0.01 | 0.003891 | 0.01071 | 0.0262 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Potomac discharge | 10 | 2.045e+05 | 1.748e+05 | 2.403e+05 | 1.784e+05 | 2.464e+05 | 1 | 2 | 1 | 2.303 | 0.04019 | 0.3303 | 0.1 | 0.1 | 0.06482 | 0.1034 | 0.148 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Potomac discharge | 10 | 2.045e+05 | 1.748e+05 | 2.403e+05 | 1.784e+05 | 2.464e+05 | 1 | 3 | 1 | 2.303 | 0.1904 | 0.5954 | 0.1 | 0.1 | 0.06482 | 0.1034 | 0.148 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Potomac discharge | 10 | 2.045e+05 | 1.748e+05 | 2.403e+05 | 1.784e+05 | 2.464e+05 | 2 | 2 | 1 | 4.605 | 0.01454 | 0.05605 | 0.01 | 0.1 | 0.06482 | 0.1034 | 0.148 | 999 | 0 | approximate (parametric percentile bootstrap) |
| Potomac discharge | 10 | 2.045e+05 | 1.748e+05 | 2.403e+05 | 1.784e+05 | 2.464e+05 | 2 | 3 | 1 | 4.605 | 0.06742 | 0.1621 | 0.01 | 0.1 | 0.06482 | 0.1034 | 0.148 | 999 | 0 | approximate (parametric percentile bootstrap) |

*14 further rows in the CSV.*

**Table `tables/venice_rlargest.csv`.** Venice r-largest GEV fits (J = 1, 2, 3; without and with a linear trend in location): parameters with observed-information standard errors, log-likelihood, the 2011 100-year level t_100 with its approximate (parametric percentile bootstrap) interval and width, and the gate on the standardised residuals of the trend fits.

| J | trend | mu0 | mu0_se | mu1_per_year | mu1_se | sigma | sigma_se | xi | xi_se | loglik | converged | t100_2011 | t100_low | t100_high | t100_width | bootstrap_failed | bootstrap_note | residual_gate | residual_G1_p_adj | residual_G2_p_adj |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | none | 105.3 | 1.878 | 0 |  | 19.36 | 1.278 | -0.1464 | 0.04177 | -555.6 | true | 170.1 | 154.9 | 182.1 | 27.24 | 0 |  |  |  |  |
| 2 | none | 110.5 | 1.459 | 0 |  | 17.64 | 0.7862 | -0.1535 | 0.02853 | -962.5 | true | 168.6 | 156.9 | 179.5 | 22.59 | 0 |  |  |  |  |
| 3 | none | 113.7 | 1.288 | 0 |  | 16.45 | 0.5961 | -0.1577 | 0.02152 | -1296 | true | 167.5 | 155.6 | 178.3 | 22.63 | 0 |  |  |  |  |
| 1 | linear in location | 106.9 | 1.456 | 0.3415 | 0.03821 | 15.04 | 0.9841 | -0.1092 | 0.03888 | -526 | true | 182.4 | 169.3 | 197.1 | 27.72 | 0 |  | not rejected | 0.9096 | 0.0856 |
| 2 | linear in location | 109.1 | 1.143 | 0.3095 | 0.02568 | 13.89 | 0.6559 | -0.1036 | 0.03058 | -909.8 | true | 179.2 | 167.6 | 190.3 | 22.73 | 0 |  | not rejected | 0.4322 | 0.07 |
| 3 | linear in location | 111 | 1.022 | 0.3068 | 0.02089 | 13.14 | 0.5192 | -0.1083 | 0.02374 | -1218 | true | 177.6 | 167.2 | 188.6 | 21.38 | 0 |  | not rejected | 0.4008 | 0.0692 |

**Table `tables/records_only_fit.csv`.** Gumbel fitted from the k = 1 records with their times (the survivor-count likelihood, correct for a fixed-length series) against the Gumbel fit to the full series: parameters with observed-information standard errors and the 100-year level; what records alone lose.

| series | fit | values_used | loc | loc_se | sigma | sigma_se | t100 | converged | note |
|---|---|---|---|---|---|---|---|---|---|
| Fort Collins precipitation | Gumbel, full series | 100 | 1.399 | 0.0606 | 0.5785 | 0.04736 | 4.06 | true |  |
| Fort Collins precipitation | Gumbel, k = 1 records with times | 4 |  |  |  |  |  |  | skipped: fewer than 5 records |
| Venice sea level | Gumbel, full series | 125 | 103.8 | 1.815 | 19.17 | 1.249 |  | true | gate rejected: comparison of records-only and full-series fits only |
| Venice sea level | Gumbel, k = 1 records with times | 9 | 91.74 | 7.081 | 15.16 | 3.239 |  | true | gate rejected: comparison of records-only and full-series fits only |
| Fort Collins TMAX | Gumbel, full series | 131 | 35.13 | 0.1321 | 1.425 | 0.08959 |  | true | gate rejected: comparison of records-only and full-series fits only |
| Fort Collins TMAX | Gumbel, k = 1 records with times | 6 | 35.31 | 0.3784 | 0.7673 | 0.1535 |  | true | gate rejected: comparison of records-only and full-series fits only |
| Central Park TMAX | Gumbel, full series | 157 | 35.19 | 0.1333 | 1.579 | 0.09507 | 42.45 | true |  |
| Central Park TMAX | Gumbel, k = 1 records with times | 6 | 34.61 | 0.6496 | 1.141 | 0.2539 | 39.86 | true |  |
| Central Park precipitation | Gumbel, full series | 157 | 66.95 | 1.834 | 21.92 | 1.4 | 167.8 | true |  |
| Central Park precipitation | Gumbel, k = 1 records with times | 5 | 67.69 | 11.05 | 22.88 | 5.419 | 172.9 | true |  |
| Potomac discharge | Gumbel, full series | 95 | 9.336e+04 | 4853 | 4.534e+04 | 3788 | 3.019e+05 | true |  |
| Potomac discharge | Gumbel, k = 1 records with times | 3 |  |  |  |  |  |  | skipped: fewer than 5 records |

![Probability that the current record is broken by an annual maximum above t within L = 10 and 30 years, 1 - F(max(t, record))^L, from the GEV fit with its approximate (parametric percentile bootstrap) band; dotted lines mark the fixed levels. A series whose gate rejects shows 'gate rejected'.](figures/record_break.png)

*Figure `figures/record_break.png`.* Probability that the current record is broken by an annual maximum above t within L = 10 and 30 years, 1 - F(max(t, record))^L, from the GEV fit with its approximate (parametric percentile bootstrap) band; dotted lines mark the fixed levels. A series whose gate rejects shows 'gate rejected'.

![Venice annual maxima (drawn in the image only; R package evd, GPL-3) with the fitted location of the trend models (a), and the 2011 100-year level with its approximate interval against J (b).](figures/venice.png)

*Figure `figures/venice.png`.* Venice annual maxima (drawn in the image only; R package evd, GPL-3) with the fitted location of the trend models (a), and the 2011 100-year level with its approximate interval against J (b).

- **Fort Collins precipitation** (100 years): t-hat_100 = 5.099 in (approximate interval 3.782 to 7.239); P(record broken within 30 years) = 0.37.
- **Central Park TMAX** (157 years): t-hat_100 = 40.46 deg C (approximate interval 39.59 to 41.32); P(record broken within 30 years) = 0.11.
- **Central Park precipitation** (157 years): t-hat_100 = 188.7 mm (approximate interval 153.8 to 230.2); P(record broken within 30 years) = 0.15.
- **Potomac discharge** (95 years): t-hat_100 = 3.875e+05 ft3/s (approximate interval 2.783e+05 to 5.624e+05); P(record broken within 30 years) = 0.18.
- **Venice sea level**: gate rejected; no stationary return levels.
- **Fort Collins TMAX**: gate rejected; no stationary return levels.


## Gates

Primary gate per series: G1 (Mann-Kendall) and G2 (lag-1 rank autocorrelation) with Holm at alpha = 0.05. For tied series the p-values are also shown over random jitterings within the resolution (a sensitivity run only).
Verdict (Fort Collins precipitation): not rejected
- G1 Mann-Kendall: statistic 0.03605, p = 0.5866, Holm-adjusted 0.5866
- G2 lag-1 rank autocorrelation: statistic -0.2302, p = 0.0276, Holm-adjusted 0.0552

Verdict (Venice sea level): rejected
- G1 Mann-Kendall: statistic 0.4576, p = 0.0002, Holm-adjusted 0.0004
- G2 lag-1 rank autocorrelation: statistic 0.5497, p = 0.0002, Holm-adjusted 0.0004

Verdict (Fort Collins TMAX): rejected
- G1 Mann-Kendall: statistic 0.3988, p = 0.0002, Holm-adjusted 0.0004
- G2 lag-1 rank autocorrelation: statistic 0.3683, p = 0.0002, Holm-adjusted 0.0004

Verdict (Central Park TMAX): not rejected
- G1 Mann-Kendall: statistic 0.09676, p = 0.0852, Holm-adjusted 0.1704
- G2 lag-1 rank autocorrelation: statistic 0.01827, p = 0.7352, Holm-adjusted 0.7352

Verdict (Central Park precipitation): not rejected
- G1 Mann-Kendall: statistic 0.0634, p = 0.2328, Holm-adjusted 0.3768
- G2 lag-1 rank autocorrelation: statistic 0.09951, p = 0.1884, Holm-adjusted 0.3768

Verdict (Potomac discharge): not rejected
- G1 Mann-Kendall: statistic -0.004036, p = 0.9756, Holm-adjusted 0.9756
- G2 lag-1 rank autocorrelation: statistic 0.09735, p = 0.2934, Holm-adjusted 0.5868

Verdict (Venice residuals, J = 1 trend fit): not rejected
- G1 Mann-Kendall: statistic -0.00671, p = 0.9096, Holm-adjusted 0.9096
- G2 lag-1 rank autocorrelation: statistic 0.176, p = 0.0428, Holm-adjusted 0.0856

Verdict (Venice residuals, J = 2 trend fit): not rejected
- G1 Mann-Kendall: statistic 0.04826, p = 0.4322, Holm-adjusted 0.4322
- G2 lag-1 rank autocorrelation: statistic 0.1834, p = 0.035, Holm-adjusted 0.07

Verdict (Venice residuals, J = 3 trend fit): not rejected
- G1 Mann-Kendall: statistic 0.05161, p = 0.4008, Holm-adjusted 0.4008
- G2 lag-1 rank autocorrelation: statistic 0.184, p = 0.0346, Holm-adjusted 0.0692

**Table `tables/gates.csv`.** G1 and G2 statistics, raw and Holm-adjusted p-values, whether each test rejects at the Holm-adjusted level (test_rejects), the verdict of the series' family (verdict), and the range of p-values over jitterings; the Venice standardised residuals of the trend fits follow.

| series | test | statistic | p_value | holm_adjusted | null | test_rejects | verdict | jitter_p_min | jitter_p_max | jitterings |
|---|---|---|---|---|---|---|---|---|---|---|
| Fort Collins precipitation | G1 Mann-Kendall | 0.03605 | 0.5866 | 0.5866 | permutation | no | not rejected | 0.5634 | 0.6202 | 200 |
| Fort Collins precipitation | G2 lag-1 rank autocorrelation | -0.2302 | 0.0276 | 0.0552 | permutation | no | not rejected | 0.026 | 0.0322 | 200 |
| Venice sea level | G1 Mann-Kendall | 0.4576 | 0.0002 | 0.0004 | permutation | yes | rejected | 0.0002 | 0.0002 | 200 |
| Venice sea level | G2 lag-1 rank autocorrelation | 0.5497 | 0.0002 | 0.0004 | permutation | yes | rejected | 0.0002 | 0.0002 | 200 |
| Fort Collins TMAX | G1 Mann-Kendall | 0.3988 | 0.0002 | 0.0004 | permutation | yes | rejected | 0.0002 | 0.0002 | 200 |
| Fort Collins TMAX | G2 lag-1 rank autocorrelation | 0.3683 | 0.0002 | 0.0004 | permutation | yes | rejected | 0.0002 | 0.0002 | 200 |
| Central Park TMAX | G1 Mann-Kendall | 0.09676 | 0.0852 | 0.1704 | permutation | no | not rejected | 0.0518 | 0.1306 | 200 |
| Central Park TMAX | G2 lag-1 rank autocorrelation | 0.01827 | 0.7352 | 0.7352 | permutation | no | not rejected | 0.4244 | 0.9988 | 200 |
| Central Park precipitation | G1 Mann-Kendall | 0.0634 | 0.2328 | 0.3768 | permutation | no | not rejected | 0.2212 | 0.2472 | 200 |
| Central Park precipitation | G2 lag-1 rank autocorrelation | 0.09951 | 0.1884 | 0.3768 | permutation | no | not rejected | 0.1712 | 0.194 | 200 |
| Potomac discharge | G1 Mann-Kendall | -0.004036 | 0.9756 | 0.9756 | permutation | no | not rejected | 0.9254 | 0.9698 | 200 |
| Potomac discharge | G2 lag-1 rank autocorrelation | 0.09735 | 0.2934 | 0.5868 | permutation | no | not rejected | 0.2756 | 0.3256 | 200 |
| Venice standardised residuals (J = 1, trend) | G1 Mann-Kendall | -0.00671 | 0.9096 | 0.9096 | permutation-cached | no | not rejected |  |  | 0 |
| Venice standardised residuals (J = 1, trend) | G2 lag-1 rank autocorrelation | 0.176 | 0.0428 | 0.0856 | permutation-cached | no | not rejected |  |  | 0 |
| Venice standardised residuals (J = 2, trend) | G1 Mann-Kendall | 0.04826 | 0.4322 | 0.4322 | permutation-cached | no | not rejected |  |  | 0 |
| Venice standardised residuals (J = 2, trend) | G2 lag-1 rank autocorrelation | 0.1834 | 0.035 | 0.07 | permutation-cached | no | not rejected |  |  | 0 |
| Venice standardised residuals (J = 3, trend) | G1 Mann-Kendall | 0.05161 | 0.4008 | 0.4008 | permutation-cached | no | not rejected |  |  | 0 |
| Venice standardised residuals (J = 3, trend) | G2 lag-1 rank autocorrelation | 0.184 | 0.0346 | 0.0692 | permutation-cached | no | not rejected |  |  | 0 |

**Table `tables/record_statistics.csv`.** Descriptive record statistics per series and k: the four Foster-Stuart counts with their expectations and two-sided p-values (exact for untied series, permutation for tied), the record trend statistic, and the spacing test of the k = 1 records against the GEV fit.

| series | test | k | statistic | expected | p_value | null |
|---|---|---|---|---|---|---|
| Fort Collins precipitation | records upper forward k=1 | 1 | 4 | 5.187 | 0.783 | permutation |
| Fort Collins precipitation | records upper backward k=1 | 1 | 2 | 5.187 | 0.12 | permutation |
| Fort Collins precipitation | records lower forward k=1 | 1 | 6 | 5.187 | 0.6256 | permutation |
| Fort Collins precipitation | records lower backward k=1 | 1 | 8 | 5.187 | 0.1352 | permutation |
| Fort Collins precipitation | record trend k=1 |  | 4 |  | 0.4006 | permutation |
| Fort Collins precipitation | records upper forward k=2 | 2 | 6 | 8.375 | 0.4648 | permutation |
| Fort Collins precipitation | records upper backward k=2 | 2 | 5 | 8.375 | 0.2372 | permutation |
| Fort Collins precipitation | records lower forward k=2 | 2 | 10 | 8.375 | 0.4098 | permutation |
| Fort Collins precipitation | records lower backward k=2 | 2 | 9 | 8.375 | 0.6844 | permutation |
| Fort Collins precipitation | record trend k=2 |  | 0 |  | 1 | permutation |
| Fort Collins precipitation | records upper forward k=3 | 3 | 7 | 11.06 | 0.2052 | permutation |
| Fort Collins precipitation | records upper backward k=3 | 3 | 7 | 11.06 | 0.2048 | permutation |
| Fort Collins precipitation | records lower forward k=3 | 3 | 14 | 11.06 | 0.2536 | permutation |
| Fort Collins precipitation | records lower backward k=3 | 3 | 12 | 11.06 | 0.6718 | permutation |
| Fort Collins precipitation | record trend k=3 |  | -2 |  | 0.8264 | permutation |
| Fort Collins precipitation | spacing KS (k = 1, GEV) | 1 | 0.333 |  | 0.45 | parametric-bootstrap |
| Venice sea level | records upper forward k=1 | 1 | 9 | 5.41 | 0.116 | permutation |
| Venice sea level | records upper backward k=1 | 1 | 7 | 5.41 | 0.5048 | permutation |
| Venice sea level | records lower forward k=1 | 1 | 6 | 5.41 | 0.893 | permutation |
| Venice sea level | records lower backward k=1 | 1 | 10 | 5.41 | 0.0362 | permutation |
| Venice sea level | record trend k=1 |  | 6 |  | 0.2184 | permutation |
| Venice sea level | records upper forward k=2 | 2 | 12 | 8.819 | 0.2292 | permutation |
| Venice sea level | records upper backward k=2 | 2 | 7 | 8.819 | 0.6758 | permutation |
| Venice sea level | records lower forward k=2 | 2 | 7 | 8.819 | 0.6618 | permutation |
| Venice sea level | records lower backward k=2 | 2 | 13 | 8.819 | 0.1198 | permutation |
| Venice sea level | record trend k=2 |  | 11 |  | 0.0666 | permutation |
| Venice sea level | records upper forward k=3 | 3 | 15 | 11.73 | 0.2638 | permutation |
| Venice sea level | records upper backward k=3 | 3 | 7 | 11.73 | 0.1374 | permutation |
| Venice sea level | records lower forward k=3 | 3 | 9 | 11.73 | 0.4844 | permutation |
| Venice sea level | records lower backward k=3 | 3 | 18 | 11.73 | 0.0382 | permutation |
| Venice sea level | record trend k=3 |  | 17 |  | 0.0124 | permutation |
| Venice sea level | spacing KS (k = 1, GEV) | 1 | 0.3685 |  | 0.39 | parametric-bootstrap |
| Fort Collins TMAX | records upper forward k=1 | 1 | 6 | 5.456 | 0.4216 | permutation |
| Fort Collins TMAX | records upper backward k=1 | 1 | 3 | 5.456 | 0.51 | permutation |
| Fort Collins TMAX | records lower forward k=1 | 1 | 4 | 5.456 | 1 | permutation |
| Fort Collins TMAX | records lower backward k=1 | 1 | 6 | 5.456 | 0.3558 | permutation |
| Fort Collins TMAX | record trend k=1 |  | 5 |  | 0.152 | permutation |
| Fort Collins TMAX | records upper forward k=2 | 2 | 9 | 8.912 | 0.3762 | permutation |
| Fort Collins TMAX | records upper backward k=2 | 2 | 4 | 8.912 | 0.206 | permutation |
| Fort Collins TMAX | records lower forward k=2 | 2 | 7 | 8.912 | 1 | permutation |
| Fort Collins TMAX | records lower backward k=2 | 2 | 13 | 8.912 | 0.0108 | permutation |
| Fort Collins TMAX | record trend k=2 |  | 11 |  | 0.0238 | permutation |
| Fort Collins TMAX | records upper forward k=3 | 3 | 11 | 11.87 | 0.5436 | permutation |
| Fort Collins TMAX | records upper backward k=3 | 3 | 6 | 11.87 | 0.2146 | permutation |
| Fort Collins TMAX | records lower forward k=3 | 3 | 9 | 11.87 | 0.9692 | permutation |
| Fort Collins TMAX | records lower backward k=3 | 3 | 16 | 11.87 | 0.011 | permutation |
| Fort Collins TMAX | record trend k=3 |  | 12 |  | 0.0342 | permutation |
| Fort Collins TMAX | spacing KS (k = 1, GEV) | 1 | 0.2272 |  | 0.865 | parametric-bootstrap |
| Central Park TMAX | records upper forward k=1 | 1 | 6 | 5.637 | 0.5746 | permutation |
| Central Park TMAX | records upper backward k=1 | 1 | 4 | 5.637 | 0.9216 | permutation |
| Central Park TMAX | records lower forward k=1 | 1 | 5 | 5.637 | 0.976 | permutation |
| Central Park TMAX | records lower backward k=1 | 1 | 6 | 5.637 | 0.4704 | permutation |
| Central Park TMAX | record trend k=1 |  | 3 |  | 0.4472 | permutation |
| Central Park TMAX | records upper forward k=2 | 2 | 10 | 9.273 | 0.3042 | permutation |
| Central Park TMAX | records upper backward k=2 | 2 | 8 | 9.273 | 0.9782 | permutation |
| Central Park TMAX | records lower forward k=2 | 2 | 7 | 9.273 | 1 | permutation |
| Central Park TMAX | records lower backward k=2 | 2 | 8 | 9.273 | 0.7862 | permutation |
| Central Park TMAX | record trend k=2 |  | 3 |  | 0.5866 | permutation |
| Central Park TMAX | records upper forward k=3 | 3 | 15 | 12.41 | 0.072 | permutation |
| Central Park TMAX | records upper backward k=3 | 3 | 10 | 12.41 | 1 | permutation |

*36 further rows in the CSV.*

![Cumulative number of upper records against the number of years read, forward from the first year and backward from the last, with the 95 % null band (exact for untied series, permutation for tied) and its expectation (dashed).](figures/record_counts.png)

*Figure `figures/record_counts.png`.* Cumulative number of upper records against the number of years read, forward from the first year and backward from the last, with the 95 % null band (exact for untied series, permutation for tied) and its expectation (dashed).

![Power against a linear trend (N = 100, Gumbel noise, 1000 series per slope) of G1, the upper forward record-count test and the record trend test, k = 1, 2, 3; bars are two Monte Carlo standard errors.](figures/trend_power.png)

*Figure `figures/trend_power.png`.* Power against a linear trend (N = 100, Gumbel noise, 1000 series per slope) of G1, the upper forward record-count test and the record trend test, k = 1, 2, 3; bars are two Monte Carlo standard errors.


## Coordinate

**Table `tables/fixed_levels.csv`.** At each level t fixed before the data were fetched and each order k: F-bar(t) (Clopper-Pearson, exact; GEV parametric bootstrap, approximate), s = -k ln F-bar(t), the measure D_{n,m}(s) with its end-point interval and the conditioning probabilities P(U_n > s) and P(U_m > s); and the probability that the current record is broken by a value above t within 10 and 30 years, 1 - F(max(t, record))^L, with its approximate (parametric percentile bootstrap) interval; ties_at_t, the number of annual maxima equal to t, F_bar_ge, the empirical F-bar(t) when maxima equal to t count as exceedances (F_bar is the share above t), and F_bar_jitter_low and F_bar_jitter_high, the range of the empirical F-bar(t) over random jitterings within the resolution (review findings N31, M40). A series whose gate rejects has one row, 'gate rejected'. (Template F: threshold fixed in advance)

| series | t | k | method | F_bar | F_bar_low | F_bar_high | s | s_low | s_high | n | m | measure | measure_low | measure_high | cond_prob_n | cond_prob_m | break_10y | break_10y_low | break_10y_high | break_30y | break_30y_low | break_30y_high | ties_at_t | F_bar_ge | F_bar_jitter_low | F_bar_jitter_high | note |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Fort Collins precipitation | 2 | 1 | Clopper-Pearson (exact) | 0.29 | 0.2036 | 0.3893 | 1.238 | 0.9435 | 1.592 | 2 | 1 | 0.08466 | 0.06391 | 0.111 | 0.649 | 0.29 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 | 0.29 | 0.29 | 0.29 |  |
| Fort Collins precipitation | 2 | 1 | Clopper-Pearson (exact) | 0.29 | 0.2036 | 0.3893 | 1.238 | 0.9435 | 1.592 | 3 | 1 | 0.387 | 0.2987 | 0.4901 | 0.8712 | 0.29 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 | 0.29 | 0.29 | 0.29 |  |
| Fort Collins precipitation | 2 | 1 | GEV parametric bootstrap | 0.2804 | 0.2062 | 0.3514 | 1.272 | 1.046 | 1.579 | 2 | 1 | 0.08226 | 0.06452 | 0.1006 | 0.6369 | 0.2804 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 |  |  |  |  |
| Fort Collins precipitation | 2 | 1 | GEV parametric bootstrap | 0.2804 | 0.2062 | 0.3514 | 1.272 | 1.046 | 1.579 | 3 | 1 | 0.3771 | 0.3013 | 0.4505 | 0.8636 | 0.2804 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 |  |  |  |  |
| Fort Collins precipitation | 2 | 2 | Clopper-Pearson (exact) | 0.29 | 0.2036 | 0.3893 | 2.476 | 1.887 | 3.183 | 2 | 1 | 0.03645 | 0.02554 | 0.05199 | 0.2923 | 0.0841 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 | 0.29 | 0.29 | 0.29 |  |
| Fort Collins precipitation | 2 | 2 | Clopper-Pearson (exact) | 0.29 | 0.2036 | 0.3893 | 2.476 | 1.887 | 3.183 | 3 | 1 | 0.1727 | 0.1205 | 0.2452 | 0.55 | 0.0841 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 | 0.29 | 0.29 | 0.29 |  |
| Fort Collins precipitation | 2 | 2 | GEV parametric bootstrap | 0.2804 | 0.2062 | 0.3514 | 2.543 | 2.091 | 3.158 | 2 | 1 | 0.03513 | 0.02585 | 0.04561 | 0.2785 | 0.0786 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 |  |  |  |  |
| Fort Collins precipitation | 2 | 2 | GEV parametric bootstrap | 0.2804 | 0.2062 | 0.3514 | 2.543 | 2.091 | 3.158 | 3 | 1 | 0.1664 | 0.122 | 0.2158 | 0.5327 | 0.0786 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 |  |  |  |  |
| Fort Collins precipitation | 2 | 3 | Clopper-Pearson (exact) | 0.29 | 0.2036 | 0.3893 | 3.714 | 2.83 | 4.775 | 2 | 1 | 0.02031 | 0.01373 | 0.03025 | 0.115 | 0.02439 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 | 0.29 | 0.29 | 0.29 |  |
| Fort Collins precipitation | 2 | 3 | Clopper-Pearson (exact) | 0.29 | 0.2036 | 0.3893 | 3.714 | 2.83 | 4.775 | 3 | 1 | 0.09523 | 0.0635 | 0.1431 | 0.2831 | 0.02439 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 | 0.29 | 0.29 | 0.29 |  |
| Fort Collins precipitation | 2 | 3 | GEV parametric bootstrap | 0.2804 | 0.2062 | 0.3514 | 3.815 | 3.137 | 4.737 | 2 | 1 | 0.01949 | 0.0139 | 0.02609 | 0.1061 | 0.02204 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 |  |  |  |  |
| Fort Collins precipitation | 2 | 3 | GEV parametric bootstrap | 0.2804 | 0.2062 | 0.3514 | 3.815 | 3.137 | 4.737 | 3 | 1 | 0.09129 | 0.06436 | 0.1232 | 0.2665 | 0.02204 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 |  |  |  |  |
| Fort Collins precipitation | 3 | 1 | Clopper-Pearson (exact) | 0.09 | 0.04198 | 0.164 | 2.408 | 1.808 | 3.17 | 2 | 1 | 0.03785 | 0.02569 | 0.05483 | 0.3067 | 0.09 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 | 0.09 | 0.09 | 0.09 |  |
| Fort Collins precipitation | 3 | 1 | Clopper-Pearson (exact) | 0.09 | 0.04198 | 0.164 | 2.408 | 1.808 | 3.17 | 3 | 1 | 0.1793 | 0.1212 | 0.258 | 0.5676 | 0.09 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 | 0.09 | 0.09 | 0.09 |  |
| Fort Collins precipitation | 3 | 1 | GEV parametric bootstrap | 0.08016 | 0.0399 | 0.1207 | 2.524 | 2.114 | 3.221 | 2 | 1 | 0.0355 | 0.0251 | 0.04498 | 0.2825 | 0.08016 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 |  |  |  |  |
| Fort Collins precipitation | 3 | 1 | GEV parametric bootstrap | 0.08016 | 0.0399 | 0.1207 | 2.524 | 2.114 | 3.221 | 3 | 1 | 0.1682 | 0.1184 | 0.2128 | 0.5377 | 0.08016 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 |  |  |  |  |
| Fort Collins precipitation | 3 | 2 | Clopper-Pearson (exact) | 0.09 | 0.04198 | 0.164 | 4.816 | 3.616 | 6.341 | 2 | 1 | 0.01354 | 0.008625 | 0.02114 | 0.04711 | 0.0081 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 | 0.09 | 0.09 | 0.09 |  |
| Fort Collins precipitation | 3 | 2 | Clopper-Pearson (exact) | 0.09 | 0.04198 | 0.164 | 4.816 | 3.616 | 6.341 | 3 | 1 | 0.06261 | 0.03917 | 0.09926 | 0.141 | 0.0081 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 | 0.09 | 0.09 | 0.09 |  |
| Fort Collins precipitation | 3 | 2 | GEV parametric bootstrap | 0.08016 | 0.0399 | 0.1207 | 5.047 | 4.229 | 6.443 | 2 | 1 | 0.01256 | 0.008397 | 0.01663 | 0.03886 | 0.006426 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 |  |  |  |  |
| Fort Collins precipitation | 3 | 2 | GEV parametric bootstrap | 0.08016 | 0.0399 | 0.1207 | 5.047 | 4.229 | 6.443 | 3 | 1 | 0.05789 | 0.03809 | 0.07748 | 0.1207 | 0.006426 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 |  |  |  |  |
| Fort Collins precipitation | 3 | 3 | Clopper-Pearson (exact) | 0.09 | 0.04198 | 0.164 | 7.224 | 5.424 | 9.511 | 2 | 1 | 0.006917 | 0.004287 | 0.01117 | 0.005995 | 0.000729 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 | 0.09 | 0.09 | 0.09 |  |
| Fort Collins precipitation | 3 | 3 | Clopper-Pearson (exact) | 0.09 | 0.04198 | 0.164 | 7.224 | 5.424 | 9.511 | 3 | 1 | 0.03113 | 0.01893 | 0.05127 | 0.02502 | 0.000729 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 | 0.09 | 0.09 | 0.09 |  |
| Fort Collins precipitation | 3 | 3 | GEV parametric bootstrap | 0.08016 | 0.0399 | 0.1207 | 7.571 | 6.343 | 9.664 | 2 | 1 | 0.006382 | 0.004168 | 0.008621 | 0.004415 | 0.0005151 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 |  |  |  |  |
| Fort Collins precipitation | 3 | 3 | GEV parametric bootstrap | 0.08016 | 0.0399 | 0.1207 | 7.571 | 6.343 | 9.664 | 3 | 1 | 0.02863 | 0.01839 | 0.03915 | 0.01918 | 0.0005151 | 0.1405 | 0.02303 | 0.3004 | 0.3651 | 0.0675 | 0.6576 | 0 |  |  |  |  |
| Venice sea level |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  | gate rejected |
| Fort Collins TMAX |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  | gate rejected |
| Central Park TMAX | 35 | 1 | Clopper-Pearson (exact) | 0.6369 | 0.5565 | 0.7121 | 0.4511 | 0.3395 | 0.5861 | 2 | 1 | 0.1957 | 0.1644 | 0.2292 | 0.9243 | 0.6369 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 20 | 0.7643 | 0.6624 | 0.7261 |  |
| Central Park TMAX | 35 | 1 | Clopper-Pearson (exact) | 0.6369 | 0.5565 | 0.7121 | 0.4511 | 0.3395 | 0.5861 | 3 | 1 | 0.7584 | 0.6697 | 0.842 | 0.9891 | 0.6369 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 20 | 0.7643 | 0.6624 | 0.7261 |  |
| Central Park TMAX | 35 | 1 | GEV parametric bootstrap | 0.7076 | 0.6494 | 0.766 | 0.3459 | 0.2666 | 0.4317 | 2 | 1 | 0.227 | 0.2009 | 0.2564 | 0.9523 | 0.7076 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 20 |  |  |  |  |
| Central Park TMAX | 35 | 1 | GEV parametric bootstrap | 0.7076 | 0.6494 | 0.766 | 0.3459 | 0.2666 | 0.4317 | 3 | 1 | 0.837 | 0.7723 | 0.9019 | 0.9947 | 0.7076 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 20 |  |  |  |  |
| Central Park TMAX | 35 | 2 | Clopper-Pearson (exact) | 0.6369 | 0.5565 | 0.7121 | 0.9022 | 0.6791 | 1.172 | 2 | 1 | 0.1157 | 0.08963 | 0.1472 | 0.7717 | 0.4057 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 20 | 0.7643 | 0.6624 | 0.7261 |  |
| Central Park TMAX | 35 | 2 | Clopper-Pearson (exact) | 0.6369 | 0.5565 | 0.7121 | 0.9022 | 0.6791 | 1.172 | 3 | 1 | 0.5074 | 0.4073 | 0.6159 | 0.9368 | 0.4057 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 20 | 0.7643 | 0.6624 | 0.7261 |  |
| Central Park TMAX | 35 | 2 | GEV parametric bootstrap | 0.7076 | 0.6494 | 0.766 | 0.6918 | 0.5332 | 0.8634 | 2 | 1 | 0.145 | 0.1203 | 0.1756 | 0.847 | 0.5007 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 20 |  |  |  |  |
| Central Park TMAX | 35 | 2 | GEV parametric bootstrap | 0.7076 | 0.6494 | 0.766 | 0.6918 | 0.5332 | 0.8634 | 3 | 1 | 0.6089 | 0.5243 | 0.7029 | 0.9668 | 0.5007 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 20 |  |  |  |  |
| Central Park TMAX | 35 | 3 | Clopper-Pearson (exact) | 0.6369 | 0.5565 | 0.7121 | 1.353 | 1.019 | 1.758 | 2 | 1 | 0.07689 | 0.05674 | 0.1032 | 0.6081 | 0.2584 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 20 | 0.7643 | 0.6624 | 0.7261 |  |
| Central Park TMAX | 35 | 3 | Clopper-Pearson (exact) | 0.6369 | 0.5565 | 0.7121 | 1.353 | 1.019 | 1.758 | 3 | 1 | 0.3546 | 0.2667 | 0.4606 | 0.8447 | 0.2584 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 20 | 0.7643 | 0.6624 | 0.7261 |  |
| Central Park TMAX | 35 | 3 | GEV parametric bootstrap | 0.7076 | 0.6494 | 0.766 | 1.038 | 0.7998 | 1.295 | 2 | 1 | 0.1013 | 0.08066 | 0.1287 | 0.7219 | 0.3543 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 20 |  |  |  |  |
| Central Park TMAX | 35 | 3 | GEV parametric bootstrap | 0.7076 | 0.6494 | 0.766 | 1.038 | 0.7998 | 1.295 | 3 | 1 | 0.4534 | 0.3704 | 0.5538 | 0.9126 | 0.3543 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 20 |  |  |  |  |
| Central Park TMAX | 37 | 1 | Clopper-Pearson (exact) | 0.293 | 0.2232 | 0.3708 | 1.228 | 0.992 | 1.5 | 2 | 1 | 0.08541 | 0.06848 | 0.1058 | 0.6527 | 0.293 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 0 | 0.293 | 0.2548 | 0.293 |  |
| Central Park TMAX | 37 | 1 | Clopper-Pearson (exact) | 0.293 | 0.2232 | 0.3708 | 1.228 | 0.992 | 1.5 | 3 | 1 | 0.3901 | 0.3187 | 0.4707 | 0.8734 | 0.293 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 0 | 0.293 | 0.2548 | 0.293 |  |
| Central Park TMAX | 37 | 1 | GEV parametric bootstrap | 0.2802 | 0.2252 | 0.3422 | 1.272 | 1.072 | 1.491 | 2 | 1 | 0.08222 | 0.06897 | 0.0981 | 0.6367 | 0.2802 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 0 |  |  |  |  |
| Central Park TMAX | 37 | 1 | GEV parametric bootstrap | 0.2802 | 0.2252 | 0.3422 | 1.272 | 1.072 | 1.491 | 3 | 1 | 0.3769 | 0.3207 | 0.4409 | 0.8635 | 0.2802 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 0 |  |  |  |  |
| Central Park TMAX | 37 | 2 | Clopper-Pearson (exact) | 0.293 | 0.2232 | 0.3708 | 2.455 | 1.984 | 3 | 2 | 1 | 0.03686 | 0.02784 | 0.04881 | 0.2966 | 0.08585 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 0 | 0.293 | 0.2548 | 0.293 |  |
| Central Park TMAX | 37 | 2 | Clopper-Pearson (exact) | 0.293 | 0.2232 | 0.3708 | 2.455 | 1.984 | 3 | 3 | 1 | 0.1747 | 0.1316 | 0.2305 | 0.5554 | 0.08585 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 0 | 0.293 | 0.2548 | 0.293 |  |
| Central Park TMAX | 37 | 2 | GEV parametric bootstrap | 0.2802 | 0.2252 | 0.3422 | 2.544 | 2.145 | 2.981 | 2 | 1 | 0.0351 | 0.02809 | 0.04415 | 0.2783 | 0.07852 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 0 |  |  |  |  |
| Central Park TMAX | 37 | 2 | GEV parametric bootstrap | 0.2802 | 0.2252 | 0.3422 | 2.544 | 2.145 | 2.981 | 3 | 1 | 0.1663 | 0.1328 | 0.2089 | 0.5325 | 0.07852 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 0 |  |  |  |  |
| Central Park TMAX | 37 | 3 | Clopper-Pearson (exact) | 0.293 | 0.2232 | 0.3708 | 3.683 | 2.976 | 4.5 | 2 | 1 | 0.02056 | 0.01508 | 0.02816 | 0.1178 | 0.02515 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 0 | 0.293 | 0.2548 | 0.293 |  |
| Central Park TMAX | 37 | 3 | Clopper-Pearson (exact) | 0.293 | 0.2232 | 0.3708 | 3.683 | 2.976 | 4.5 | 3 | 1 | 0.09647 | 0.07004 | 0.1331 | 0.2884 | 0.02515 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 0 | 0.293 | 0.2548 | 0.293 |  |
| Central Park TMAX | 37 | 3 | GEV parametric bootstrap | 0.2802 | 0.2252 | 0.3422 | 3.817 | 3.217 | 4.472 | 2 | 1 | 0.01948 | 0.01523 | 0.02515 | 0.106 | 0.022 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 0 |  |  |  |  |
| Central Park TMAX | 37 | 3 | GEV parametric bootstrap | 0.2802 | 0.2252 | 0.3422 | 3.817 | 3.217 | 4.472 | 3 | 1 | 0.09123 | 0.07074 | 0.1186 | 0.2662 | 0.022 | 0.03676 | 1.063e-05 | 0.1181 | 0.1063 | 3.189e-05 | 0.3141 | 0 |  |  |  |  |
| Central Park precipitation | 100 | 1 | Clopper-Pearson (exact) | 0.2038 | 0.1438 | 0.2754 | 1.591 | 1.29 | 1.939 | 2 | 1 | 0.06397 | 0.05023 | 0.08103 | 0.528 | 0.2038 | 0.05228 | 0.003869 | 0.1339 | 0.1488 | 0.01156 | 0.3504 | 0 | 0.2038 | 0.2038 | 0.2038 |  |
| Central Park precipitation | 100 | 1 | Clopper-Pearson (exact) | 0.2038 | 0.1438 | 0.2754 | 1.591 | 1.29 | 1.939 | 3 | 1 | 0.2989 | 0.2371 | 0.372 | 0.7858 | 0.2038 | 0.05228 | 0.003869 | 0.1339 | 0.1488 | 0.01156 | 0.3504 | 0 | 0.2038 | 0.2038 | 0.2038 |  |
| Central Park precipitation | 100 | 1 | GEV parametric bootstrap | 0.199 | 0.1478 | 0.2482 | 1.614 | 1.394 | 1.912 | 2 | 1 | 0.06286 | 0.05115 | 0.07442 | 0.5203 | 0.199 | 0.05228 | 0.003869 | 0.1339 | 0.1488 | 0.01156 | 0.3504 | 0 |  |  |  |  |
| Central Park precipitation | 100 | 1 | GEV parametric bootstrap | 0.199 | 0.1478 | 0.2482 | 1.614 | 1.394 | 1.912 | 3 | 1 | 0.294 | 0.2413 | 0.3442 | 0.7796 | 0.199 | 0.05228 | 0.003869 | 0.1339 | 0.1488 | 0.01156 | 0.3504 | 0 |  |  |  |  |
| Central Park precipitation | 100 | 2 | Clopper-Pearson (exact) | 0.2038 | 0.1438 | 0.2754 | 3.181 | 2.579 | 3.879 | 2 | 1 | 0.02557 | 0.019 | 0.03445 | 0.1737 | 0.04154 | 0.05228 | 0.003869 | 0.1339 | 0.1488 | 0.01156 | 0.3504 | 0 | 0.2038 | 0.2038 | 0.2038 |  |
| Central Park precipitation | 100 | 2 | Clopper-Pearson (exact) | 0.2038 | 0.1438 | 0.2754 | 3.181 | 2.579 | 3.879 | 3 | 1 | 0.1206 | 0.08893 | 0.1632 | 0.3839 | 0.04154 | 0.05228 | 0.003869 | 0.1339 | 0.1488 | 0.01156 | 0.3504 | 0 | 0.2038 | 0.2038 | 0.2038 |  |
| Central Park precipitation | 100 | 2 | GEV parametric bootstrap | 0.199 | 0.1478 | 0.2482 | 3.229 | 2.787 | 3.824 | 2 | 1 | 0.02502 | 0.01942 | 0.03091 | 0.1675 | 0.0396 | 0.05228 | 0.003869 | 0.1339 | 0.1488 | 0.01156 | 0.3504 | 0 |  |  |  |  |
| Central Park precipitation | 100 | 2 | GEV parametric bootstrap | 0.199 | 0.1478 | 0.2482 | 3.229 | 2.787 | 3.824 | 3 | 1 | 0.118 | 0.09096 | 0.1463 | 0.3739 | 0.0396 | 0.05228 | 0.003869 | 0.1339 | 0.1488 | 0.01156 | 0.3504 | 0 |  |  |  |  |
| Central Park precipitation | 100 | 3 | Clopper-Pearson (exact) | 0.2038 | 0.1438 | 0.2754 | 4.772 | 3.869 | 5.818 | 2 | 1 | 0.01374 | 0.009954 | 0.01908 | 0.04887 | 0.008467 | 0.05228 | 0.003869 | 0.1339 | 0.1488 | 0.01156 | 0.3504 | 0 | 0.2038 | 0.2038 | 0.2038 |  |
| Central Park precipitation | 100 | 3 | Clopper-Pearson (exact) | 0.2038 | 0.1438 | 0.2754 | 4.772 | 3.869 | 5.818 | 3 | 1 | 0.06358 | 0.04547 | 0.0893 | 0.1453 | 0.008467 | 0.05228 | 0.003869 | 0.1339 | 0.1488 | 0.01156 | 0.3504 | 0 | 0.2038 | 0.2038 | 0.2038 |  |

*38 further rows in the CSV.*

Central Park TMAX, t = 35: 20 annual maxima equal t, so the empirical F-bar(t) depends on the tie convention: 0.637 with x > t and 0.764 with x >= t; between 0.662 and 0.726 over 200 jitterings within the resolution (GEV: 0.708). Potomac discharge, t = 100000: 1 annual maximum equals t, so the empirical F-bar(t) depends on the tie convention: 0.526 with x > t and 0.537 with x >= t; between 0.526 and 0.537 over 200 jitterings within the resolution (GEV: 0.538).

Rows marked 'no exceedances' have F-bar(t) = 0 in the sample and no measure.


## What the measure adds

At the T-year level the measure is data-free: D_{3,1}(ln 100) = 0.06742 and, for k = 2, D_{3,1}(2 ln 100) = 0.02008. At a fixed level it is a function of F-bar(t) only (Table 2.4). Trend detection comes from G1, not from the measure or the record counts (Figure 2.2).

> For fixed n, m and k, the measure at a fixed threshold t is a function of F̄(t) alone, through s = −k ln F̄(t); it carries no information about the parent beyond F̄(t).


## What it cannot do

![A GEV (fitted xi and sigma), a Gumbel (fitted sigma) and a lognormal (sigma = 0.5) parent matched to the Fort Collins F-bar(3 in) = 0.09: the measure agrees at 3 in (b), while the 1000-year levels differ (a).](figures/matched_parents.png)

*Figure `figures/matched_parents.png`.* A GEV (fitted xi and sigma), a Gumbel (fitted sigma) and a lognormal (sigma = 0.5) parent matched to the Fort Collins F-bar(3 in) = 0.09: the measure agrees at 3 in (b), while the 1000-year levels differ (a).

Parents that agree at one level have the same measure there and different extreme quantiles (Figure 2.5); a single series gives about ln N + 0.58 records, so record-count tests have little power and record trend tests are less powerful than a rank test (Figure 2.2) and records-only fits are imprecise (Table 2.7).


## Provenance

The environment, data hashes, seeds and fixed choices are in `provenance.csv`; warnings and timings are in `run_log.txt`.
