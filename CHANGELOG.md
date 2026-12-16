# Changelog

## Unreleased (2026-12-16)

- **Run commit after the history rewrite (D100):** the rewrite changed every commit id, so the case-study run commit a57b947 is now ba95d66 (same `src/`), tagged `run-a57b947`. `scripts/revision_numbers.py` maps the recorded id before it compares `src/` with the run commit, and the revised paper cites the new id and the tag (291 generated numbers); `docs/reproducibility.md` explains the old ids in the run logs.
- **Manuscripts out of the repository (D100):** the manuscripts (`manuscript/`) and the source of the submitted draft (`reference/`) are no longer tracked and were removed from the whole history on GitHub until the paper is published; `.gitignore` excludes them, the manuscript tests skip without them, and the LaTeX books no longer include the manuscript notes.
- **Supplementary material (D99):** the revised paper is brought from 26 to 19 pages, references and statements included, with no change of font, spacing or text width and no result dropped. The proofs of Proposition 4.3, Theorem 4.4, Proposition 5.5 and Theorem 6.1, the efficiency of records-only data and the planning quantities, the numerical evaluation and the applications in full (with the climate table and the applications figure, now Table S1 and Figure S1) move to `manuscript/revised/supplement.tex` (11 pages, Sections S1 to S4); the paper keeps every statement and summarises the moved text with its main numbers. The two documents refer to each other through `xr` and committed label files written by the new `scripts/manuscript_xref.py` (`--check`), so each compiles alone, on Overleaf too; `scripts/make_overleaf.py` ships both documents and both label files, and `scripts/check_manuscript_numbers.py --target revised` checks both. `REVISION_NOTES.md` (Section 9) lists what moved where. A stale comment of `scripts/revision_numbers.py` now names the retention table as Table 3.
- **Review of the split (2026-12-16):** three reviewers read both documents and traced their numbers to the results and run logs; no number, cross-reference or reference was wrong. Fixes: the summaries of Sections 7.3 and 9 now state what the supplementary material qualifies (the replicate bounds come from the data-processing inequality, not Theorem 4.1; the matched parents are illustrative; the Poisson model is rejected only at the reporting threshold); the Introduction announces the supplementary material; the extended calibration worst case (7.6 × 10⁻¹¹) is stated; the ties of the temperature maxima and two simulation sizes are disclosed; seven new generated numbers (290 in all); two further proofs moved to Section S1 to keep the paper at 19 pages; `docs/reviews.md` records the round.
- **Documentation website:** `scripts/build_site.py` builds a wiki-style static site of the documentation, results and code, without the manuscripts.
- **Tests** (2026-12-16, on the Windows host): 519 tests, 481 of them fast (296 under `tests/`, 185 under `tests/apps/`); the new test checks the label files of the paper and its supplementary material. The 481 fast tests pass (280 s, other builds running) and the LaTeX check passes after the rebuild of the LaTeX editions; the library is unchanged, so the slow, data and network tests were not rerun.

## 1.0.0 (2026-12-09)

The version submitted with the paper. The library core is unchanged since the case-study runs (a57b947).

- **Publication round (2026-12-08 and 2026-12-09):** Sarang Vehale joins Ritu Goel and Vikas Kumar as third and corresponding author (placeholders for affiliation, e-mail, ORCID and funding), and the revised paper gains author contributions, competing interests and funding statements. `GUIDE.md` is a non-technical guide to the corrections and the proofs. `scripts/make_overleaf.py` writes the Overleaf bundle of the paper. A layout review of every PDF led to: the revised paper's figures redrawn at text width with 8–9 pt serif type, Figure 3 relabelled to the paper's numbering, method names in Figure 4(d), one rounding for the matched-parent measure (0.320), the bibliography order, line-break and spelling fixes; layout and typographical fixes in the corrected manuscript (CHANGES rows 80–86); in the referee report, formulas set as mathematics, a broken list and a garbled formula repaired. The LaTeX builder keeps headings and table lead-ins with their text (D98).
- **Tests** (2026-12-09, on the Windows host): 518 tests: 480 fast (295 under `tests/`, 17 of them for the documentation builders and the Overleaf bundle, and 185 under `tests/apps/`), 21 slow, 14 data (4 of them also slow) and 7 network; the three new tests are builder tests. The 517 tests other than the LaTeX check pass (1978 s, with other builds running on the machine; one builder test, updated for the spacing block now placed before each heading, was rerun on its own afterwards), and the LaTeX check passes at the delivered commit.

### Earlier entries of 1.0.0 (2026-12-06)

Closing the points left open on 2 December 2026 (decisions D75–D96). The library core is unchanged.

- **Secura data against the book (2026-12-06):** the cached claims reproduce the non-parametric premiums of Table 6.1 of Beirlant et al. (2004) to the cent, the Hill-based premiums to 3 × 10⁻⁴ (2.6 × 10⁻³ at one priority) and the mixture premiums of Table 6.2 to 6 × 10⁻⁵, with the knot X_{n−95,n} the revision prints; three data tests pin these values (D94). The book's λ̂ is still not reproduced, and D94 now names the three estimates tried.

- **Maple cross-check cancelled (2026-12-06):** no licensed Maple could be obtained, so the check is cancelled (D97); `crosscheck/maple/` stays as written and dry-run, never run in Maple. Nothing else is open.

- **Fourth council round (2026-12-06; code commit a57b947, results f4a5a3e):** the three council reviewers approve (9, 8 and 9 of 10; `docs/reviews.md`). Fixes (D96): the LaTeX editions keep table cells with pipes in code (N34) and straight quotation marks (M37), print dashes as dashes, check heading ids against their text, leave every kind of code alone, keep placeholders and inline code in bookmarks, set no table type below 6 pt (wide tables in parts), mark a dirty stamp and gain `--check`; the text guard reads the last number of a sentence; `quantile_from_sample` answers beyond 2^52 at once (D87); `binary_kl` is accurate near 1 (D93); `fixed_levels.csv` gives both tie conventions (D91); the revision prints the simulated multi-load sizes as about 110 and 75 with their experiment counts. The four cases were rerun from a57b947 with unchanged results apart from the new column; the revision has 283 generated numbers.

- **LaTeX editions and the last open items (2026-12-06):** every Markdown document has a LaTeX file of its own (`latex/documents/`), and `scripts/build_docs_latex.py` compiles the books `latex/documentation.pdf` and `latex/case-studies.pdf` (D95). The Secura knot of Beirlant et al. (2004) is checked against the book: it is the order statistic X_{n−95,n}, 2.58 million EUR in these data, and the revision prints that value (281 generated numbers; D94). The 2013 formula of Ahmadi and Mohtashami Borzadaran was checked again against the publisher's PDF (D5); the year of Asha and Chacko (2016) is confirmed by Crossref, and the bibliography tables cite the journal's contents page for Shakil, Singh and Kibria (2008). A heading of the design-review record that the HTML edition showed as table text, and placeholders such as `<id>` that it hid, are fixed. The Lean report states which files were hashed and when.

- **Third council round (2026-12-06; commits 861eefd and 6911342):** the three council reviewers approve (`docs/reviews.md`). Fixes: the multi-load table adds the designs that record the values of the records (T3 108 and T3/ML 73 fibres at relative RMSE 0.2), and the conclusion of §9.1 now concerns record counts only (D86); the report-text guard is calibrated on the density of the observations (D85); `quantile_from_sample` decides in log space (D87); number words are classified by the checker (D88); `provenance.csv` records a content hash of the code (D89); the profile interval stays in ξ > −1 and the GEV fit no longer overflows (D90); maxima tied at a fixed level are counted and jittered, and the temperature cards note the Fahrenheit grid (D91); the record-count coordinate flags tied records (D92); `binary_kl` is accurate for nearly equal arguments (D93). The four cases were rerun from 6911342; the revision has 280 generated numbers, of which only the two new ones and the run commit changed.

- **Follow-up (commit c01a9a6 and after):** the tie convention at t is one public function, `sequences.passes` (D75); the raw-data guard reads the report text and knows the excesses over the GPD thresholds (D85, finding O13); case study 1 computes the cost of estimating F at several loads (`tables/multiload.csv`, D86, finding N12), and the revision states the result from generated numbers (278 in all); the four cases were rerun from c01a9a6 on the Windows host and agree with the Linux runs from 19ac045 to within 1.5 × 10⁻⁶ relative; the thesis Goel (2019) is checked through its Shodhganga record; display (2.5) of the corrected manuscript no longer overflows the line.

- **Toolkit:** the lower-kind tie convention of record counts and the pass-t rule now match the sample coordinate (D75); the heavy-tail rules of the reported premiums switch on the upper 95 % limit of ξ, and both gate tables give a verdict per test (D76); the record-break figure's data are checked by the raw-data guard (D77); the optional items O1 (HTML edition of the case reports), O2 for return levels (profile-likelihood intervals) and O3 (simulated Neyman–Pearson size, replacing an untested version that looped when n = m) are added (D79–D81).
- **Manuscripts:** every integer of both manuscripts is generated or classified with a reason by the number checker (D78); the attribution of ψ(m + 1) − ln m to Ahmadi and Mohtashami Borzadaran (2013, p. 7) is confirmed against the paper and cited (D5); McNeil's thresholds were checked against his text; both bibliography tables cover every reference (D84).
- **Cross-checks:** the R/MPFR comparison was rerun against the current library, with figure titles and the claim-precision paragraph written from the data (D82); a Maple check is ready to run, with a dry run of its algorithm in mpmath that agrees with MPFR at all 324 points tried (D83).
- **Review:** a closing review round of two passes; all three reviewers approve (`docs/reviews.md`).
- **Case studies:** all four rerun from commit 19ac045 with the data fetched again (every pinned file matched); the previously generated numbers of the revision are unchanged, and the revision gains the simulated Neyman–Pearson size and the profile-likelihood intervals.
- **Tests** (2026-12-06, after the round-4 fixes, on the Windows host): 515 tests: 477 fast (292 under `tests/`, 14 of them for the documentation builders, and 185 under `tests/apps/`; 73 s alone), 21 slow (8 library, including the check that the committed LaTeX files are current; 13 toolkit), 14 data (4 of them also slow; 3 of them check the Secura data against the book) and 7 network. The 514 tests other than the LaTeX check pass together in 629 s, and the LaTeX check passes at the delivered commit. Earlier: at the run commit 6911342, 494 tests passed in 768 s; on 3 December, at 055b027 on the Linux machine, 449 fast tests passed in 27 s and the 20 slow, 7 data and 7 network tests in 217 s.

## 2026-12-02

The library (`src/krecord_kl/` outside `apps/`) is unchanged; the version number stays 1.0.0.

- **Corrected manuscript** (`manuscript/corrected/`): the paper's errors corrected on the gamma scale, with a change list, a difference document and the numbers it quotes, each traced to the library.
- **Full revision** (`manuscript/revised/`): the paper restructured around the reduction to the gamma scale (Theorems 3.1, 4.1, 4.4, 5.1, 5.3 and 6.1), with sections on inference and design, numerical evaluation and four applications. Its 255 numbers come from `scripts/revision_numbers.py` and its four figures from `scripts/revision_figures.py`; `scripts/check_manuscript_numbers.py --target revised` checks both. `REVISION_NOTES.md` records where each item of the submitted version went.
- **Diagrams** (`scripts/make_diagrams.py`, `docs/diagrams.md`, `results/diagrams/`): evaluation regimes from the library's branch rules, accuracy maps from the calibration files, the import graph, the verification registry and the cross-check agreement.
- **Cross-checks** (`crosscheck/`, `docs/verification.md` §6): R with MPFR, Lean 4 proofs of the algebraic identities, and Julia with Arb ball arithmetic (301 values certified; the mp backend agrees to at least 41 digits).
- **Applications toolkit** `krecord_kl.apps` (`docs/apps.md`, `docs/api_apps.md`):
  - record sequences, coordinates s, u and μ with exact and bootstrap intervals, the measures through their monotone maps, the primary gate (G1, G2, Holm) and record statistics, fits (full-sample, GPD tail, r-largest, records-only), extremes, ECOMOR and LCR treaties, data-free design calculations, simulation studies;
  - a data layer for seven public data sets with pinned SHA-256, drift detection, restricted redirects and data cards;
  - a report layer with an output guard against writing observations, a report contract and its lint;
  - four reproducible case studies (reliability, climate and hydrology, insurance, design) with full runs in `results/apps/` (rerun from commit 07c6ed2 after the second review round of 2 December 2026);
  - the command line `krecord-kl-apps` (`python -m krecord_kl.apps`).
- **Theory** (`docs/theory.md` §11): the mathematical basis R1–R10 of the toolkit, with Propositions B′ (the past measure is increasing) and E (the retention measure of ECOMOR treaties); both proofs were reviewed independently and the review's findings applied (`docs/reviews.md`).
- **Defects found and fixed while building the toolkit** (decisions D58–D61): record counts read Secura's size-sorted rows as a time order; the r-largest fit reported a converged optimum as not converged; the records-only likelihood raised on an overflowing trial step; numpy scalars were written as `np.float64(…)` in one table. The return-period axis of `results/apps/design/figures/master_curves.png` placed its ticks at the wrong positions and is fixed.
- **Defects fixed after the review round of 2 December 2026** (decisions D62–D68, `docs/reviews.md`):
  - toolkit: the records-only Weibull fit started once, at shape 1, and stopped far below the maximum in a fifth to a quarter of fits, so the T3/ML rows of the reliability designs table measured failed fits; the convergence rule depended on the units of the data; the ξ-gradient of the GEV fit had the wrong sign on its Gumbel branch; the spliced GPD returned a finite cumulative hazard beyond its end point; the binary Kullback–Leibler divergence and the replicate bounds failed at the ends of the scale; the output guard skipped columns of fewer than 20 values, and the ECDF of case study 1 allowed the observations to be read back;
  - revised manuscript: the n < m clause of Proposition 5.4 had the wrong direction; the radius sentence, the Arb counts and the description of the evaluation regimes were corrected; attributions, gates, p-value floors and the matched-parent shapes were reworded (`manuscript/revised/REVISION_NOTES.md` §5);
  - corrected manuscript: hypotheses of the bounds, the strictness step of Proposition 2.2 and monotonicity wording (`manuscript/corrected/CHANGES.md`, rows 69–76).
- **Defects fixed after the second review round** (decisions D69–D74, `docs/reviews.md`):
  - toolkit: the finite-difference steps of the convergence rule and the standard errors were proportional to |θᵢ|, so both depended on a shift of origin and failed for tiny raw parameters, and the GEV ξξ-curvature near ξ = 0 was rounding noise; the second GEV start did not leave the Gumbel point; the r-largest fit started from scipy's GEV fit, which made 12 and 7 of the 199 Venice bootstrap refits fail; the insurance bootstraps kept non-converged refits; the records-only start guard could not detect the likelihood's finite failure values; `binary_kl` lost accuracy below 10⁻¹⁶; `quantile_from_sample` could loop for hours at extreme q and `simulate_record_values(until_passing=…)` had no cap; design replicates excluded for too few records were counted as failed fits; the reliability decision text printed fixed judgements;
  - results: refit failures are counted in `return_levels.csv`, `venice_rlargest.csv` and `premiums.csv`, and `records_only_fit.csv` reports convergence; no refit fails in the rerun;
  - revised manuscript: the Venice comparison is stated under the r-largest model with a caveat on its adequacy (Belzile and Davison, 2022); the GPD thresholds are traced to McNeil (1997) and Beirlant et al. (2004); the fitted Weibull's B1 life is given beside the illustrative shapes; `scripts/revision_numbers.py` asserts that `src/` equals the source of the case-run commit.
- **History**: the commits from f7667e9 onward were rebuilt to remove a local file-system path from old versions of `docs/api_apps.md`; cited identifiers were mapped (`docs/reproducibility.md`, Repository history).
- **Tests** (2026-12-02, on the source and tests of the current head): 442 fast tests pass (278 under `tests/`, 164 under `tests/apps/`) in 212 s; the 27 slow and data tests (20 slow: 7 library, 13 toolkit; 7 data) pass in 1310 s. The two runs were concurrent with each other and with other work, so their times are longer than the 72 s and 677 s of the run before the second review round. The 7 network tests were not rerun (the data were fetched on 2026-12-01). Before the first review round of 2 December the counts were 422 fast and 26 slow and data tests; before the second, 431 and 27.

## 1.0.0 (2026-11-27)

First release.

- **Gamma-scale core.** The functions D, D′, D̄, D̄′, the k-versus-l measure, the unconditional divergence and the gamma hazards.
  - Double-precision backend with regime selection; measured ≤ 1.2 × 10⁻¹¹ relative error on the calibration grid (2.2 × 10⁻¹¹ before the panel review).
  - Arbitrary-precision (mpmath) backend.
  - Exact per-pair coefficients of the asymptotic series.
- **Parents.** Exponential, Weibull, finite range, uniform, power function, and an adapter for scipy.stats laws.
- **Records.** Upper and lower k-records: density, survival function, hazard and reverse hazard, and exact sampling.
- **Measures on the t-scale.** Residual, past and k-versus-l measures, the derivative, and the hazard ratios.
- **Corrected bounds,** including Corollary D.
- **Inversion** (Corollary C), with condition numbers.
- **Plug-in estimator** with an exact interval.
- **The paper's printed formulas** as `Claim` records, each reproducing its review verdict.
- **Verification suite** C1–C24, ported from the review script. It reproduces the review's 241-row table, with no mismatch over the deterministic rows.
- **Command line**: `verify`, `values`, `figures` and `kl`. Five figures.
- **Documentation**: theory with proofs, corrections with LaTeX replacement text, numerics, verification, methodology, decisions, API and reproducibility.
- **Code review.** Two rounds of fixes are recorded in `docs/reviews.md`:
  - mp order arithmetic in mp;
  - large-order overflow, and the conditional log-mean for orders above 60;
  - past-measure overflow at small s;
  - input validation;
  - estimator edge cases.
- **Panel review** (`docs/reviews.md`, decisions D34–D44):
  - centred forms for the past measure near the diagonal and the k-versus-l measure near l/k = 1;
  - D′ chooses its form by the estimated rounding error, and uses the asymptotic series from about 0.5 s_asym;
  - adaptive quadrature for the lower conditional log-mean at large orders;
  - the unconditional value from the mp backend where its double-precision terms cancel;
  - parent hazards without underflow; the bounds and the hazard ratio stable at large s;
  - mp guard digits near the diagonal; mp t-scale functions accept sequences and follow the support rule;
  - input checks (backend names, NaN samples), the inversion cap, the command-line exit status;
  - `scripts/calibrate.py` and `scripts/dev_measurements.py`, and `scripts/build_docs_html.py` for a single-file HTML edition of the documentation.
- **Panel review, round 2** (`docs/reviews.md`, decisions D45–D51):
  - the t-scale measures accept keyword arguments again (the mp sequence wrapper binds the function's own signature);
  - the upper-tail quadrature works on z = ln v for orders below 1 at s < 1;
  - the small-s closed form of D and the k-versus-l closed form switch to their centred forms by cancellation factor; moderate l/k such as 1.2 stay on the fast closed form;
  - the past measure keeps its closed value above `LARGE_D` (no overflow at extreme order ratios);
  - the inversion brackets from s = 10⁻³⁰⁰ (no convergence failure next to s = 0);
  - the log hazard ratios of the bounds are formed without cancellation;
  - `pandas` is listed as the `calibration` extra; the documented costs of the centred forms and the run times are corrected.
