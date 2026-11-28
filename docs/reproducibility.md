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
| pytest | 9.2.0 |
| krecord-kl | 1.0.0 |

The suite writes the versions it ran with into the first line of `results/verification_log.txt`.

## Installation

```text
pip install -e .            # core: numpy, scipy, mpmath
pip install -e .[plot,test] # adds matplotlib and pytest
pip install -e .[docs]      # adds markdown, for scripts/build_docs_html.py
```

The package needs no network access at run time.

## Commands and recorded run times

| Command | Output | Run time on the host above |
|---|---|---|
| `python -m krecord_kl values` | the Appendix A table, recomputed at 30 digits | a few seconds |
| `python -m krecord_kl verify --out results/` | `results/verification_results.csv` (249 rows) and `results/verification_log.txt` | 270 s |
| `python -m krecord_kl verify --quick --out results/quick` | the same at reduced sizes | about 5 minutes; quick mode reduces only the simulations and the dense grid, while the run time is dominated by the 30-digit integrations |
| `python -m krecord_kl figures --out results/figures` | 5 PNG figures | 25–40 s |
| `python scripts/build_docs_html.py` | `docs_html/krecord-kl-documentation.html`: the README and the 12 documents in one file, with the 5 figures embedded and the links between documents working offline | about 10 s |
| `pytest -q` | 155 fast tests | about 45 s |
| `pytest -q -m slow` | 7 slow tests, including a full suite run against the review table | about 6 minutes |

The calibration tables in `results/calibration/` were produced by the code in the calibration tests, run at full grid size:
- `calibration_grid.csv`: every point;
- `calibration_by_s.csv`: worst error per s and function;
- `near_diagonal_and_large_orders.csv`;
- `timing_float.csv` and `timing_mp.csv`.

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

- The float backend is calibrated for orders in [0.5, 20] on the full grid, and tested for near-diagonal pairs down to |n − m| = 10⁻⁴ and orders up to 200. Outside these ranges it is expected to work but has not been measured.
- Results below about 10⁻³⁰⁰ (subnormal numbers) lose relative precision.
- Parents from scipy (`FromScipy`) are available only in double precision.
- In the mp backend, pass t as a decimal string to make the input exact.
