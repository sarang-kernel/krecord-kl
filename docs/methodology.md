# Methodology: how the review was done and how the codebase was built

This document records the process from the first reading of the paper to the delivered repository: what was done, in what order, by which method, and how each decision was reached. Reviewers are identified by neutral labels.

| Labels | Who |
|---|---|
| R1–R7 | the seven independent single-pass reviewers of the paper |
| A, B, C | the three members of the review panel of the paper |
| Z, C, R | the three design reviewers |
| code reviewer, rounds 1–2 | the iterative code review |
| panel A′, B′, C′ | the final multi-reviewer round on code and documentation |

The letter C names both a member of the paper's review panel and a design reviewer; the text always writes "design reviewer C" for the second. Finding ids of the code panel carry a prime (A′-S1, B′-F1, C′-F1).

The decision log is `docs/decisions.md`.

## Part I. The referee review

### I.1 Input

The input was the LaTeX source of the original draft, "Kullback Leibler Measure Between Two Residual Lifetime Distributions of k-Record Values", supplied by the user. A line-numbered copy (`reference/paper_source_numbered.txt`) was made first, so that every comment could cite a line. The printed equation numbers were mapped to the LaTeX labels (`docs/corrections.md` §0), because the two disagree throughout.

### I.2 First reading and the derivation standard

The paper was read in full, and every displayed formula was re-derived by hand before any numerical work. A derivation standard was written down and given to every reviewer:
- re-derive each claimed equation;
- test each inequality at the boundary of its stated hypotheses;
- report a counterexample with exact parameter values;
- distinguish a false statement from a defective proof of a true one.

The central observation came from this first pass: the substitution u = −k ln F̄(x) maps both record laws to gamma laws, so every measure in the paper is a function of s = −k ln F̄(t) alone. This is Proposition A, and the rest of the review was organised around it.

### I.3 Numerical verification

A verification script (`scripts/review_verify_kl_krecords.py`, kept byte-identical) checks every formula and claim against direct numerical integration of the defining integrals in x, using mpmath at 30 digits.
- **Checks C1–C19** were written in the first pass: simulation of the record definition, every lemma and example, the proof ingredients of Theorem 2.2, the monotonicity of D, and the bounds.
- **Checks C20–C23** were added after the reviews described below: the double-precision stable form, the distinct-index counterexample to Property 3, the limits of the past measure, and D′ near 0.
- **Failure mode found.** A plain quadrature of J_n(s) on [s, s + 1, s + 10, ∞) lost accuracy for s above about 50, and the first draft quoted wrong values of s²D(100). J_n is now computed as ∂Γ(a, s)/∂a, which agrees with the exact integer recurrence to better than 10⁻²⁰ (C19).

The script produced a 241-row results table, `tests/data/review_verification_results.csv`, which is now the regression fixture of this repository.

### I.4 Independent reviewers (R1–R7)

Seven reviewers, each with a different brief, read the paper and the draft report independently. None saw the others' reports or the author's conclusions. Each received the derivation standard. Their briefs and principal contributions:

| Reviewer | Brief | Principal contributions |
|---|---|---|
| R1 | scope and framing | found independently that Lemma 4.1 reduces every measure to one function of −k ln F̄(t), so that the paper's structure is "upside down"; c(t) depends on F, so the ODE argument fails; the printed f(t, y) drops cκ′; Bound 3 is false and H_tot is constant |
| R2 | inventive alternatives | the gamma-scale reduction (independently); an error in c(t); the f-monotonicity hypothesis of Bound 1 is superfluous |
| R3 | comprehension | the notation gaps of §9 of the corrections |
| R4 | soundness | Lemma 2.1 false (the y² counterexample); a Property 3 counterexample; the Example 5.1 thresholds |
| R5 | structure | the proof of Bound 3 combines bounds in the wrong direction |
| R6 | style | tone and concision; the language items in §10 of `docs/corrections.md` |
| R7 | implementation readiness | the Bound 3 threshold s ≥ e^{ψ(n)}; the proof of Lemma 4.2 sits inside the lemma environment |

Every finding was checked numerically before it entered the report. Findings that could not be confirmed were dropped.

### I.5 Review panel (A, B, C)

A panel of three independent reviewers scored the report out of 10 and gave a verdict, in two rounds.

| Round | A | B | C |
|---|---|---|---|
| 1 | 7, changes requested | 7, changes requested | 8, changes requested |
| 2 | 9, changes requested (approve once two items are fixed) | 9, approve | 9, approve |

**Round 1 blockers:**
- the s²D(100) values, which A and B both flagged; the cause was the J_n quadrature (§I.3);
- A asked for the Theorem 2.2 issue to be stated as circularity, not incompleteness.

Both were fixed. The values were recomputed with the derivative form of J_n and confirmed by the recurrence.

**Round 2.** Of A's two remaining items, one was fixed. The other, the attribution of ψ(m + 1) − ln m, was kept with the direction of the divergence stated explicitly, on the evidence of a search excerpt of the cited paper (decision D5). The panel was capped at two rounds by the user's cost instruction (D8).

### I.6 Output of the review

**Files.**
- The referee report (major revision), with a self-contained HTML version for forwarding.
- The figure.
- The verification script, its results table and its log.
- The consolidated review record and the panel ledger.

**Principal findings.** Proposition A; Proposition B (new, with proof); Corollary C, which replaces the invalid proof of Theorem 2.2; Property 3 false as printed; (4.2) and (4.4) inconsistent; Bounds 1 and 2 needing correction; Bound 3 and both examples false.

## Part II. The codebase

### II.1 Requirements

The user asked for three things:
- documentation of everything, in full detail, including the corrected parts and how decisions were made;
- a codebase for the paper, with free choice of design and tools;
- a report back when done.

They granted all approvals, and offered a GPU, which was not needed (D29).

### II.2 Design, version 1

A design document was drafted to a feature-specification template. It covers:
- the overview and the problem;
- goals and non-goals;
- critical user journeys;
- the architecture, with key design choices;
- alternatives considered;
- non-functional requirements;
- a file-by-file implementation plan and a verification plan.

Its central choice is the gamma-scale core with two backends (D11, D12).

### II.3 Design review (Z, C, R)

Three reviewers received design version 1, the referee report, the review script and the results table. They worked independently:

| Reviewer | Brief | Findings |
|---|---|---|
| Z | scope and architecture | 10 major, 7 nits |
| C | numerical soundness, API and tests | 6 major, 6 nits; ran its own numerical checks |
| R | implementation readiness | 3 blockers, 13 major, 3 nits |

Z and R could not run numerical checks, so they labelled their accuracy figures as estimates.

Every finding was resolved by acceptance, partial acceptance or a reasoned rebuttal. The resolutions are recorded in `docs/designs/design_review_resolution.md`, and design version 2 incorporates them. The most consequential:
- the regime plan was extended to D′, D̄, D̄′ and the k-versus-l measure;
- the asymptotic coefficients are computed at run time, not generated with sympy;
- test-only knobs were moved into a private module;
- the verification suite became a port, with a defined status vocabulary and comparison rules;
- the estimator interval became the exact binomial interval mapped through D;
- a Risks and Mitigations section and a phase plan were added.

### II.4 Implementation, phase by phase

**Phase P1: numerical core** (`special.py`, `divergence.py`). The regimes were fixed by measurement against the mp backend, not chosen in advance. The measurements and the problems they exposed:
1. **Small s.** The closed form was compared with Gauss–Laguerre on s ∈ [0.25, 2] for 42 pairs. They cross near s = 1, hence S_SMALL = 1 (D13).
2. **Mid-range.** Gauss–Laguerre on the centred form, at N = 80, 160 and 300, for s ∈ [2, s_asym] and 18 pairs including (50, 1) and (1, 50). N = 80 gave ≤ 7 × 10⁻¹⁴; larger N was worse, because the weights underflow.
3. **Asymptotic series.** The symbolic derivation did not finish (development observation, not rerun). Exact per-pair arithmetic reproduced c₂ and c₃ and reached about 10⁻¹⁴ at s = 100 (D15).
4. **D′.** The cancellation predicted by reviewers C and R was confirmed, and D′ was given its own regime split (D16).
5. **D̄′.** At small s the direct form had an error of 1.4 × 10⁻⁴ for (20, 10) (2.5 × 10⁻⁶ with the conditional log-mean of code review fix S3; `results/dev_measurements.csv`); fixed by a covariance form (D18).
6. **Near the diagonal.** The closed form lost accuracy as ε/d², giving 1.8 × 10⁻⁸ at d = 10⁻⁴; fixed by Gauss–Legendre on X = ln U (D17).
7. **Overflow.** Z_a(s) overflowed for large a at small s; fixed with log-scaled forms.

**Phase P2: parents, records, measures, direct integration.** Every Appendix A value of the referee report was reproduced to its printed 12 digits, in both backends. The gamma-representation sampler was confirmed by KS tests over eight seeds (development observation, not rerun; the kept test compares the sampler with the integrated record density, `docs/verification.md` §5).

**Phase P3: printed formulas, bounds, inversion, estimator.**
- Every printed claim reproduced its review verdict. Examples: c(t) ratio 0.5; the ten (4.2)/(4.4) values; f(t, y) giving 4.048357061, 10.34155612 and 87.92670488; the thresholds 1.5262051 and 0.88467002; the (3, 2, 1) counterexample.
- One defect was found in this phase: numerical differentiation through the mp core returned 0 or about 10⁴², because the mp functions worked at a fixed precision below that of `mpmath.diff`. Fixed by D20.

**Phase P4: verification suite, command line, figures.**
- **Construction.** The suite was generated by a textual transformation of the review script's check bodies, with 16 recorded edits (`docs/verification.md` §3).
- **Quick run** (reduced sizes): 249 rows in 325 s. One chance KS failure occurred at the smallest simulation size; quick sizes were raised to one tenth of the full sizes (`docs/verification.md` §2).
- **Full run:** 249 rows in 270 s (260.5 s after the round-2 panel-review fixes, from `results/verification_log.txt`; 473 s once on a loaded machine), with 0 mismatches against the review table over the deterministic rows and identical statuses.
- **Figures.** The five figures were checked for text overlaps and inspected visually. The layout was revised once.

**Phase P5: tests and documentation.**
- **Fast tests:** 277 in 107 s; slow tests: 7 in 429 s (latest run, after the round-2 panel-review fixes). The counts are recorded in `docs/reviews.md`.
- **Slow tests:** the calibration grids, the definition simulation, the estimator coverage (2000 replications) and the full suite against the review table.
- **Defects found by the tests and fixed:**
  - a NaN for orders (1, 100), from overflow in the large-order quadrature (D19);
  - loss of ln F in the far tail (D21);
  - three test-design errors: the seam test compared different s, the strict-decrease test ignored the double-precision resolution near s = 0, and a coefficient test was more precise than its reference.

### II.5 Code review and final checks

These steps follow the implementation. Their outcome is recorded in `docs/reviews.md`:
1. An iterative code review by one reviewer, planned for up to three rounds; two were run. Each finding is fixed or rebutted, and the full test suite is re-run after each round. The fixes of round 2 were reviewed by the panel instead of a third round.
2. A final round by a panel of three independent reviewers, on the code and the documentation together.
3. A drift check of every document against the code: function names, signatures, constants and quoted numbers.

### II.6 Principles applied throughout

- **No number without a run.** Every number in the documentation was produced by code in this repository (the library, the tests, the verification suite, `scripts/calibrate.py` or `scripts/dev_measurements.py`), or copied from the review's results table. The exceptions are a few development observations that were not rerun, which are labelled so (`docs/reproducibility.md`), and figures measured by a reviewer, which are attributed. Numbers from the design reviewers that were estimates are not used.
- **Independent checks.** Each gamma-scale result is checked against integration in x. Each double-precision regime is checked against the mp backend, and each regime seam against its neighbour.
- **Faithful transcription.** Printed formulas are transcribed with their source lines and evaluated, not paraphrased.
- **Corrections carry their evidence.** Every correction names the check that settles it.
