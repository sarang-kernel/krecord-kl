# Documentation map

| Document | Read it for |
|---|---|
| [../GUIDE.md](../GUIDE.md) | a plain-language account for non-specialists: what was wrong in the paper, how it was corrected, why the corrections are right, and how everything was checked |
| [theory.md](theory.md) | the corrected theory with complete proofs: Propositions A, A′ and B, Corollaries C and D, the derivative formula, the large-s expansion, the corrected properties and bounds, the examples on the gamma scale, the estimator, and (§11) the mathematical basis of the applications toolkit with Propositions B′ and E |
| [corrections.md](corrections.md) | every item of the paper in order, with its status, the check that settles it, the library function that evaluates the printed form, and LaTeX replacement text; the table of printed numbers against source labels |
| [numerics.md](numerics.md) | how each function is evaluated, the regimes and their constants, the measured accuracy and speed, and the failure modes found during development |
| [verification.md](verification.md) | the status vocabulary, the comparison rules against the review, the port of the review script, the catalogue of checks C1–C24, and the test inventory |
| [methodology.md](methodology.md) | how the review was done and how the codebase was designed, reviewed, built and tested, in order |
| [decisions.md](decisions.md) | every decision, with its alternatives, reasons and evidence |
| [reviews.md](reviews.md) | the code reviews and the final checks of the documentation against the code |
| [api.md](api.md) | every public function, with its signature and behaviour |
| [apps.md](apps.md) | the applications toolkit: data, the four case studies and their results, the command line, costs, deviations from the design |
| [api_apps.md](api_apps.md) | every public function of the toolkit (generated from the code) |
| `manuscript/revised (to-submit)/REVISION_NOTES.md` (kept by the authors until the paper is published) | the full revision of the paper: where each item of the submitted version went, the new results and the open points for the authors |
| [diagrams.md](diagrams.md) | figures generated from the code: evaluation regimes, accuracy maps, the import graph, the verification registry and the cross-checks |
| [reproducibility.md](reproducibility.md) | environment, versions, commands, run times and seeds |
| [designs/krecord_kl_design.md](designs/krecord_kl_design.md) | the design (version 2) |
| [designs/design_review_resolution.md](designs/design_review_resolution.md) | the design-review findings and how each was resolved |
| [designs/applications_design.md](designs/applications_design.md) | the applications design (version 3), with its review record in `designs/applications_design_review.md` |

## Where to start

- **For questions about the paper:** `corrections.md` (summary table first), then `theory.md`.
- **For questions about how a number was computed:** `numerics.md`, then the check in `verification.md`.
- **For questions about why something was done:** `decisions.md`.
- **For using the measure on data:** `apps.md`, then the case-study reports in `results/apps/`.
