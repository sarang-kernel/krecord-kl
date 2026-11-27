# Documentation map

| Document | Read it for |
|---|---|
| [theory.md](theory.md) | the corrected theory with complete proofs: Propositions A, A′ and B, Corollaries C and D, the derivative formula, the large-s expansion, the corrected properties and bounds, the examples on the gamma scale, and the estimator |
| [corrections.md](corrections.md) | every item of the paper in order, with its status, the check that settles it, the library function that evaluates the printed form, and LaTeX replacement text; the table of printed numbers against source labels |
| [numerics.md](numerics.md) | how each function is evaluated, the regimes and their constants, the measured accuracy and speed, and the failure modes found during development |
| [verification.md](verification.md) | the status vocabulary, the comparison rules against the review, the port of the review script, the catalogue of checks C1–C24, and the test inventory |
| [methodology.md](methodology.md) | how the review was done and how the codebase was designed, reviewed, built and tested, in order |
| [decisions.md](decisions.md) | every decision, with its alternatives, reasons and evidence |
| [reviews.md](reviews.md) | the code reviews and the final checks of the documentation against the code |
| [api.md](api.md) | every public function, with its signature and behaviour |
| [reproducibility.md](reproducibility.md) | environment, versions, commands, run times and seeds |
| [designs/krecord_kl_design.md](designs/krecord_kl_design.md) | the design (version 2) |
| [designs/design_review_resolution.md](designs/design_review_resolution.md) | the design-review findings and how each was resolved |

## Where to start

- **For questions about the paper:** `corrections.md` (summary table first), then `theory.md`.
- **For questions about how a number was computed:** `numerics.md`, then the check in `verification.md`.
- **For questions about why something was done:** `decisions.md`.
