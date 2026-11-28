# Reproducibility

## Environment used for the recorded results

| Item | Value |
|---|---|
| Operating system | Windows (native), 8 logical CPUs, 16 GiB RAM, no GPU |
| Python | 3.11.16 |
| numpy | 2.4.6 |
| scipy | 1.17.1 |
| mpmath | 1.3.0 |
| matplotlib | 3.11.2 (figures only) |
| markdown | 3.11.4 (HTML edition of the documentation only) |
| pandas | 2.3.3 (`scripts/calibrate.py` and `scripts/dev_measurements.py` only) |
| pytest | 9.2.0 |
| krecord-kl | 1.0.0 |

The suite writes the versions it ran with into the first line of `results/verification_log.txt`.

## Installation

```text
pip install -e .            # core: numpy, scipy, mpmath
pip install -e .[plot,test] # adds matplotlib and pytest
pip install -e .[docs]      # adds markdown, for scripts/build_docs_html.py
pip install -e .[calibration]  # adds pandas, for scripts/calibrate.py and scripts/dev_measurements.py
```

The package needs no network access at run time.

## Commands and recorded run times

| Command | Output | Run time on the host above |
|---|---|---|
| `python -m krecord_kl values` | the Appendix A table, recomputed at 30 digits | a few seconds |
| `python -m krecord_kl verify --out results/` | `results/verification_results.csv` (249 rows) and `results/verification_log.txt` | 260.5 s in the latest run, from `results/verification_log.txt` (258–473 s, depending on machine load) |
| `python -m krecord_kl verify --quick --out results/quick` | the same at reduced sizes | about 5 minutes; quick mode reduces only the simulations and the dense grid, while the run time is dominated by the 30-digit integrations |
| `python -m krecord_kl figures --out results/figures` | 5 PNG figures | 25–40 s |
| `python scripts/build_docs_html.py` | `docs_html/krecord-kl-documentation.html`: the README and the 12 documents in one file, with the 5 figures embedded and the links between documents working offline | about 10 s |
| `python scripts/calibrate.py` | the six files in `results/calibration/` | about 40 s (33 s of computation in the latest run) |
| `python scripts/dev_measurements.py` | `results/dev_measurements.csv`: 64 development measurements, each with the document that quotes it | about 15 s |
| `pytest -q` | 277 fast tests | 107 s in the latest run (38–107 s, depending on machine load) |
| `pytest -q -m slow` | 7 slow tests, including a full suite run against the review table | 429 s in the latest run |

The calibration tables in `results/calibration/` are written by `scripts/calibrate.py` (panel review B′-F4, C′-F6; until then they had been written by hand, without a kept script, and this paragraph wrongly attributed them to the calibration tests, which only assert maxima):
- `calibration_grid.csv`: every point of the calibration grid;
- `calibration_by_s.csv`: worst error per s and function;
- `near_diagonal_and_large_orders.csv`: D and D′ for 16 near-diagonal and large-order pairs;
- `extended_cases.csv`: the regimes added after the panel review;
- `timing_float.csv` and `timing_mp.csv`.

The development measurements that justify the design (switch points, rule sizes, the errors of the forms that were replaced) are written by `scripts/dev_measurements.py` to `results/dev_measurements.csv`. A few development observations were not rerun and are labelled so in the documents: a timing run stopped at 600 s (decisions D17), a 400-replicate coverage pilot (D26), the KS checks over eight seeds in phase P2 (methodology), a symbolic expansion stopped after 20 minutes, and the behaviour of first versions that were not kept.

## Seeds

Every random draw uses `numpy.random.Generator`.

| Use | Seed |
|---|---|
| C1, first simulation (2 × 10⁴ replicates per configuration) | 12345 |
| C1b (10⁵ replicates) | 20261127 |
| C1c (10⁶ replicates) | 777 |
| `test_sampler_gamma_representation` | 20261127 |
| `test_definition_simulation_matches_law` | 7 |
| `test_estimator_coverage` (2000 replicates, N = 200) | 20261127 |
| `test_estimator_point_and_boundaries` | 3 |

C1b and C1c reproduce the review's statistics digit for digit: they used the same numpy generator and seeds. The first C1 simulation used the stdlib generator in the review, so its p-values differ; both runs pass.

## Determinism

- **Deterministic rows.** Everything except the simulations depends only on the library versions. Across these versions the results are bitwise reproducible.
- **Simulations.** These depend on numpy's generator streams, which numpy keeps stable within a major version.
- **Platform.** Platform differences in libm can change the last digit of double-precision results, but not the 12-digit values compared in the regression tests.

## Known limits

- The float backend is calibrated for orders in [0.5, 20] on the full grid. It is also measured (`results/calibration/near_diagonal_and_large_orders.csv`, `extended_cases.csv`, `results/dev_measurements.csv`) and tested for:
  - near-diagonal pairs down to |n − m| = 10⁻⁴ for D, D′, D̄ and D̄′ (10⁻¹² for the mp D);
  - l/k down to 1 + 10⁻⁷ for the k-versus-l measure;
  - orders up to 1000, and 10⁴ for D′ in the bulk.
- For orders below about 0.01 the float backend misses the 10⁻¹⁰ target at s ≤ 1 (up to 3.7 × 10⁻⁹ measured; `docs/numerics.md` §1). Other untested ranges have not been measured.
- Results below about 10⁻³⁰⁰ (subnormal numbers) lose relative precision.
- Parents from scipy (`FromScipy`) are available only in double precision.
- In the mp backend, pass t as a decimal string to make the input exact.
