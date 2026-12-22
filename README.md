# krecord-kl

This is a reference implementation of the residual Kullback–Leibler measure between k-record values, as defined by Goel and Kumar in "Kullback Leibler Measure Between Two Residual Lifetime Distributions of k-Record Values". It includes the corrections from the internal review of that paper before submission, the full revision of the paper by Goel and Vehale, and its complete verification.

**New to the project?** Start with [`GUIDE.md`](GUIDE.md): a plain-language account of what was wrong in the paper, how it was corrected, why the corrections are right and how everything was checked.

**Authors.** The software, documentation and repository are by Sarang Vehale (corresponding author of the revised paper); the paper is by Ritu Goel and Sarang Vehale (Vikas Kumar co-wrote the original draft). See `CITATION.cff` for how to cite the software.

## The idea in one line

With s = −k ln F̄(t), the paper's residual measure is

  H(f_{n,k}/f_{m,k}; t) = D_{n,m}(s) = ln[Γ(m, s)/Γ(n, s)] + (n − m) J_n(s)/Γ(n, s),

the KL divergence between Gamma(n, 1) and Gamma(m, 1), both truncated below at s. This holds whatever the parent distribution F is (Proposition A). Everything else follows from this:

- D is strictly decreasing in s (Proposition B).
- H determines F (Corollary C).
- The past and k-versus-l measures, and the unconditional divergence, have closed forms.
- Several printed results of the paper are false; the corrected forms are in `docs/corrections.md`.

## Quick start

```python
import mpmath as mp
from krecord_kl import Exponential, power2x, residual_kl, total_kl, paper

residual_kl(Exponential(1.5), n=3, m=1, k=2, t=0.7)                  # 0.21463040543632...
mp.nstr(residual_kl(Exponential(1.5), 3, 1, 2, "0.7", backend="mp", dps=55), 55)  # 55 digits; t as a string is exact
total_kl(3, 1)                                                        # 1.15242148963699...
paper.bound3_claim(power2x(), 3, 1, 2, "0.3").holds                   # False: Bound 3 is refuted
```

From the command line:

```text
python -m krecord_kl kl --parent exp:1.5 --n 3 --m 1 --k 2 --t 0.7
python -m krecord_kl values            # Appendix A of the referee report, recomputed
python -m krecord_kl verify --out results/
python -m krecord_kl figures --out results/figures
python scripts/build_docs_html.py    # single-file HTML edition of the documentation (needs markdown)
python scripts/build_docs_latex.py   # LaTeX editions: a .tex file per document and two PDF books (needs pandoc, LuaLaTeX)
```

## What is in the repository

| Path | Contents |
|---|---|
| `src/krecord_kl/` | the library: gamma-scale core with double-precision and arbitrary-precision backends, parents, records, measures, corrected bounds, inversion, estimator, the paper's printed formulas, the verification suite, figures, command line |
| `tests/` | the fast and slow test sets and the regression fixtures; the test counts and the latest result are recorded in `docs/reviews.md` |
| `docs/` | theory with proofs, corrections, numerics, verification, methodology, decisions, API, reproducibility; start at `docs/index.md` |
| `results/` | the latest verification run, calibration tables, development measurements (`dev_measurements.csv`) and figures |
| `scripts/review_verify_kl_krecords.py` | the review's original verification script, kept unchanged |
| `scripts/calibrate.py`, `scripts/dev_measurements.py` | regenerate every file in `results/calibration/` and `results/dev_measurements.csv` |
| `scripts/build_docs_html.py` | builds `docs_html/krecord-kl-documentation.html`, a single-file edition of the README and every document, with the figures embedded |
| `scripts/build_docs_latex.py`, `latex/` | the LaTeX editions: one LaTeX file per Markdown document in `latex/documents/`, and the books `latex/documentation.pdf` (every document except the case-study reports) and `latex/case-studies.pdf` (D95) |
| `reference/` | the paper's LaTeX source as supplied, with a line-numbered copy (all line references in this repository refer to it); kept by the authors; not in the public repository until the paper is published |
| `examples/` | `quickstart.py`, `reproduce_paper.py`, `estimation_demo.py` |
| `src/krecord_kl/apps/` | the applications toolkit: record sequences, coordinates and measures, the primary gate and record statistics, fits, extremes, insurance treaties, design calculations, the data layer, the report layer, four case studies and the command line `krecord-kl-apps` (`docs/apps.md`) |
| `data/` | `manifest.csv` (SHA-256 of every downloaded and processed file), one card per data set in `cards/`, and the local cache `data/cache/` (not committed; `python -m krecord_kl.apps data fetch --all` fills it) |
| `results/apps/` | the four case studies on the real data: reports, tables, figures with their data, provenance and run logs |
| `manuscript/corrected (record-only)/` | the corrected manuscript (`corrected.tex`, `corrected.pdf`), the change list, the difference document and the numbers it quotes; kept by the authors; not in the public repository until the paper is published |
| `manuscript/revised (to-submit)/` | the full revision built on the gamma-scale results, with an applications section (`revised.tex`, `revised.pdf`) and its supplementary material (`supplement.tex`, `supplement.pdf`), their generated numbers and figures, and `REVISION_NOTES.md`; kept by the authors; not in the public repository until the paper is published |
| `crosscheck/` | independent cross-checks of the core values: R with MPFR, Lean 4 proofs of the algebraic identities, Julia with Arb ball arithmetic, and a Maple check that was written and dry-run but never run in Maple (cancelled, D97; `docs/verification.md` §6) |

## Installation and tests

```text
pip install -e .[plot,test]
pytest -q            # fast tests (about 2 minutes)
pytest -q -m slow    # slow tests (about 7 minutes), including the full suite against the review table
```

The runtime dependencies are numpy, scipy and mpmath. matplotlib is needed only for figures.

## Applications

`pip install -e ".[apps]"` adds the applications toolkit. It fetches seven public data sets (glass-fibre strengths, Venice sea levels, Fort Collins precipitation, Danish fire losses, Secura Re claims, and optionally GHCN-Daily and USGS discharge series), and runs four case studies in reliability, climate and hydrology, reinsurance, and data-free design:

```text
python -m krecord_kl.apps data fetch --all
python -m krecord_kl.apps case run all          # reports in results/apps/<case>/report.md
python -m krecord_kl.apps report lint
```

Each case study reports the domain quantity first (a breaking fraction, a return level, a premium, a design size), gates every stationary analysis on a trend and dependence test, and shows what the measure adds and what it cannot do. The guide is `docs/apps.md`.

## Accuracy

The double-precision backend agrees with the 25-digit backend to within 1.3 × 10⁻¹² for D, 1.2 × 10⁻¹¹ for D′, 1.2 × 10⁻¹³ for the past measure and 6.0 × 10⁻¹³ for the k-versus-l measure. This was measured on n, m ∈ {0.5, …, 20} and s ∈ [10⁻⁶, 10⁸] (s ≤ 10⁶ for the past measure). Near-diagonal pairs, l/k near 1 and orders up to 1000 are measured separately and stay within 1.5 × 10⁻¹² (D′ just below the series switch: 7.6 × 10⁻¹¹). Orders up to 1 paired with orders above 60 at small s are also measured (≤ 4.5 × 10⁻¹³). Orders below about 0.01 are a documented limit. See `docs/numerics.md`. Mp results are mpf numbers; print them with `mp.nstr(value, digits)`, because their repr follows the context precision. Orders, k, l and parent parameters are taken as binary doubles; only t can be given as an exact decimal string.

## Licence

MIT (see `LICENSE`). The manuscripts (`manuscript/`) and the source of the submitted paper (`reference/`) belong to their authors and are not covered by this licence. They are not in the public repository until the paper is published (decision D100): `.gitignore` keeps both folders out of git, and the scripts that build the manuscripts stay in `scripts/`.
