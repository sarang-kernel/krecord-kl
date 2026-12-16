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
| markdown | 3.11.4 (HTML and LaTeX editions of the documentation only) |
| pandoc | 3.12.1 (LaTeX editions only) |
| LuaLaTeX | LuaTeX 1.24.0, TeX Live 2026 (TinyTeX), with fontspec, unicode-math, pdflscape; DejaVu Serif, Sans and Sans Mono, Latin Modern Math (LaTeX editions only) |
| pandas | 2.3.3 (`scripts/calibrate.py` and `scripts/dev_measurements.py` only) |
| pytest | 9.2.0 |
| krecord-kl | 1.0.0 |

The suite writes the versions it ran with into the first line of `results/verification_log.txt`.

**Final runs (recorded results).** The case studies were run from commit a57b947 (6 December 2026, code tree clean), after the fourth council round, and before that from 6911342 (the same day, after the third round) and c01a9a6 (3 December), on the 8-core Windows host (Windows 10.0.26200, 16 GiB RAM) with Python 3.11.16, numpy 2.4.6, scipy 1.17.1, mpmath 1.3.0, pandas 2.3.3, matplotlib 3.11.2, rdata 1.1.0 and pytest 9.2.0, from the local data cache, whose files match the SHA-256 pinned in `data/manifest.csv`; the manuscripts were built with pdfTeX 3.141592653-2.6-1.40.29 (TeX Live 2026). The committed `results/apps/` are from the run of a57b947.

**Commit ids after the history rewrite.** On 16 December 2026 the history of the repository was rewritten to remove the manuscripts (D100), which changed every commit id. The ids named in this documentation, in the run logs and in `results/apps/*/provenance.csv` before that date are those of the old history. The run commit a57b947 is ba95d66 in the new history and carries the tag `run-a57b947`; its `src/` is identical, as the content hash `src_sha256` recorded by every case confirms. The revised paper cites ba95d66 and the tag, and `scripts/revision_numbers.py` maps the recorded id to the new one before it compares `src/` with the run commit.

**Runs of 3 December 2026 on Linux.** The tests, the R/MPFR comparison, the case studies (from commit 19ac045), the manuscripts and the Maple dry run of that day ran on Linux (2 logical CPUs, 8 GiB RAM) with Python 3.13.18, numpy 2.5.3, scipy 1.18.1, mpmath 1.4.1, pandas 3.0.5, matplotlib 3.11.2, rdata 1.1.0 and pytest 9.1.1; R 4.5.3 with Rmpfr 1.1-1, gmp 0.7-5.1 and ggplot2 4.0.3; and pdfTeX 3.141592653-2.6-1.40.25 (TeX Live 2023) for the PDFs. The data were fetched again that day: every raw and processed file matched the SHA-256 pinned in `data/manifest.csv`, except the raw GHCN and USGS downloads, which had grown at the source; their processed extracts, which are the pinned authority (cut at 2025-12-31 and 2025-09-30), matched.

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
| `python scripts/build_docs_html.py` | `docs_html/krecord-kl-documentation.html`: the README, `docs/index.md` and the 16 documents it lists in one file, with the 10 figures embedded and the links between documents working offline | about 10 s |
| `python scripts/calibrate.py` | the six files in `results/calibration/` | about 40 s (33 s of computation in the latest run) |
| `python scripts/dev_measurements.py` | `results/dev_measurements.csv`: 64 development measurements, each with the document that quotes it | about 15 s |
| `pytest -q` | 481 fast tests (296 under `tests/`, 185 under `tests/apps/`) | 73 s for the 477 fast tests of 6 December 2026 on the Windows host above; 27 s for the 449 tests of 3 December on the Linux machine below |
| `pytest -q -m slow` | 21 slow tests (8 library, including a full suite run against the review table and the check that the committed LaTeX files are current; 13 toolkit) | the 517 tests other than the LaTeX check (`-m "slow or data or network or not slow"`) in 1978 s on the Windows host above with other builds running (9 December 2026; 629 s for 514 tests on the idle machine on 6 December); 217 s for the slow, data and network tests on the Linux machine of 3 December |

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

## Applications toolkit

**Environment.** As above, with pandas 2.3.3, matplotlib 3.11.2 and rdata 1.1.0 (`pip install -e ".[apps]"`). Every case writes the versions it ran with, the git commit and whether the code tree was clean to its `provenance.csv`.

**Data.** `python -m krecord_kl.apps data fetch --all` downloads the seven data sets; `data/manifest.csv` pins the SHA-256 of every raw and processed file, and a later fetch or `data verify` reports any difference as drift. The CRAN packages are pinned by version (ismev 1.43, evd 2.3-7.1, extRemes 2.2-1, fitdistrplus 1.2-6, ReIns 1.0.16); the GHCN-Daily extract ends on 2025-12-31 and the USGS extract on 2025-09-30.

**Commands and recorded run times** (commit a57b947, 6 December 2026; the four cases ran concurrently on the 8-core Windows host above; at commit 6911342 on the same host they took 1644, 504, 222 and 1257 s; at commit c01a9a6 on the same host they took 1904, 947, 387 and 2552 s; at commit 19ac045 on the 2-core Linux machine they took 532, 308, 221 and 602 s, and at commit 7ab5e5e on the Windows host 955, 525, 249 and 1109 s):

| Command | Time |
|---|---|
| `python -m krecord_kl.apps case run reliability` | 1579 s |
| `python -m krecord_kl.apps case run climate` | 468 s |
| `python -m krecord_kl.apps case run insurance` | 202 s |
| `python -m krecord_kl.apps case run design` | 1212 s |
| `python -m krecord_kl.apps case run <case> --quick` | 20–135 s per case |
| `python scripts/build_reports_html.py` (writes `docs_html/krecord-kl-case-studies.html`, the four reports in one file with the figures embedded; optional item O1) | a few seconds |
| `python scripts/build_docs_latex.py` (writes `latex/documents/`, one LaTeX file per Markdown document, and compiles `latex/documentation.pdf` and `latex/case-studies.pdf`, with up to three LuaLaTeX passes each; D95, D96) | about 100 s; about 15 s with `--no-pdf` or `--check` |
| `pytest -q tests/apps` (fast) | about 85 s (185 tests) |
| `pytest -q -m "slow and not data" tests/apps` | about 3 minutes |

**LaTeX editions.** pandoc and LuaLaTeX are found through `--pandoc` and `--lualatex`, the variables `PANDOC` and `LUALATEX`, or the PATH. LuaLaTeX keeps its font cache in `TEXMFCACHE`. Where that folder lies outside the working directory and TeX may write only below it, LuaTeX's `io.open` returns nothing for the cache file and the font loader stops with "no writeable cache path"; setting `openout_any=a` for the build lifts that restriction (this was needed in the sandbox of the Windows host). The build exits with status 1 if a link points to a missing section, a character is missing from the fonts or a reference is undefined.

**Seeds.** Case study 1 uses 20261201, case study 2 20261202, case study 3 20261203 and case study 4 20261204 (`--seed` overrides). Each section draws from `numpy.random.default_rng(SeedSequence(seed, spawn_key=(stable_hash(section),)))`, with `stable_hash` a SHA-256 of the section name, so a section's numbers do not depend on which other sections ran.

**Determinism.** Rerunning a case with the same seed, data and versions reproduces every table, figure, figure-data file and the report byte for byte; only `provenance.csv` (start and end times) and `run_log.txt` (timings) differ. This was checked on 2026-12-02 by rerunning the insurance case into a separate directory (16 of 18 files identical, the two others as stated) and by rerunning all four cases from commit f7667e9 (identical tables and figures to the previous full runs). On 3 December 2026 the four cases were run from 19ac045 on Linux; every table and figure-data file agreed with the run from 7ab5e5e on Windows to within 1.5 × 10⁻⁶ relative (the largest difference is in the bootstrap band of the record-break figure; the column of read-back errors, themselves of order 10⁻¹², is excepted), apart from the new columns and notes of this round, so none of the revision's previously generated numbers changed. The final runs from c01a9a6 on Windows were compared with the Linux runs in the same way: of 48 table and figure-data files, 17 are byte-identical and the others agree to within 1.5 × 10⁻⁶ relative (again the bootstrap band of the record-break figure; read-back errors excepted); the only additions are the multi-load table of case study 1 and its row in `index.csv`. The climate and insurance reports are byte-identical; the reliability report differs by the multi-load text, the design report by three read-back errors of order 10⁻¹³ to 10⁻¹⁶. All 270 numbers of the revision generated before this change are unchanged. After the third council round the cases were run from 861eefd and then from 6911342, whose source differs only in the size search of the multi-load table: the climate, insurance and design results of both runs are identical to each other and, apart from the new columns and notes of that round (ties at the fixed levels, the Fahrenheit-grid note), to the run from c01a9a6; the existing rows of the multi-load table are unchanged, and it gains the simulated rows of T3 and T3/ML. Every number of the revision generated before that round is unchanged. After the second review round the four cases were run from 30cb12f, 07c6ed2 and 7ab5e5e, whose source differs only in the wording rule of the reliability decision text; all three runs gave byte-identical tables, figures, figure-data files and reports.

## Repository history

On 2 December 2026 the commits from f7667e9 onward were rebuilt to remove a local file-system path that an earlier version of `scripts/gen_api_apps.py` had written into `docs/api_apps.md` (the default data cache; the generator now writes `DEFAULT_CACHE`). Nothing else changed: the source, tests, scripts and data of every commit, its message, its author and its dates are as before, except that the commit identifiers cited in the documents, the generated number files, the provenance files and the commit messages were mapped to the new identifiers. The manuscripts compiled before that date (`revised.pdf` in the older commits) and the review records outside this repository cite the old identifiers:

| Old identifier | New identifier |
|---|---|
| 7607188 | f7667e9 |
| 8476993 | 03c45ae |
| 29e5810 | f9d5a13 |
| 69c60c6 | b12201f |
| c8296dd | 8a8e351 |
| 527326a | 7739261 |
| 408c87e | 0dd0df0 |
| c3f0cc4 | 336e052 |
| 099d3fb | 2830100 |
| 57f29d3 | 6be8d47 |
| 539dc43 | 9d6f006 |
| 97617c9 | c857e52 |
| 0c84436 | 30cb12f |
| 2f4b525 | 07c6ed2 |
| ba1fc67 | 5bb801f |
| f0f4256 | 5e0bb6e |

The case studies were rerun from the rebuilt history afterwards, so the committed results and the paper cite a commit of this repository.

## Known limits

- The float backend is calibrated for orders in [0.5, 20] on the full grid. It is also measured (`results/calibration/near_diagonal_and_large_orders.csv`, `extended_cases.csv`, `results/dev_measurements.csv`) and tested for:
  - near-diagonal pairs down to |n − m| = 10⁻⁴ for D, D′, D̄ and D̄′ (10⁻¹² for the mp D);
  - l/k down to 1 + 10⁻⁷ for the k-versus-l measure;
  - orders up to 1000, and 10⁴ for D′ in the bulk.
- For orders below about 0.01 the float backend misses the 10⁻¹⁰ target at s ≤ 1 (up to 3.7 × 10⁻⁹ measured; `docs/numerics.md` §1). Other untested ranges have not been measured.
- Results below about 10⁻³⁰⁰ (subnormal numbers) lose relative precision.
- Parents from scipy (`FromScipy`) are available only in double precision.
- In the mp backend, pass t as a decimal string to make the input exact.
