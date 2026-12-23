# A plain-language guide to the krecord-kl project

**Author:** Sarang Vehale, December 2026. The paper it describes is by Ritu Goel and Sarang Vehale (corresponding author); Vikas Kumar co-wrote the original draft.

This guide is for readers who are not specialists. It explains what the project is, what was wrong in the original draft of the paper, how it was corrected, why the corrections are right, and how everything was checked. The technical details are in the documents it points to.

## 1. What this project is

Ritu Goel and Vikas Kumar wrote a draft paper, "Kullback Leibler Measure Between Two Residual Lifetime Distributions of k-Record Values". Before it was sent to any journal, every formula, example and proof in it was checked in an internal review. Several results turned out to be false, and several proofs did not work. This project:

- lists every problem, with the evidence for it (`docs/corrections.md`);
- corrects the paper in two forms: a minimally corrected version with the original structure (`manuscript/corrected (record-only)/`), and a full revision for submission (`manuscript/revised (to-submit)/`);
- proves every corrected statement (`docs/theory.md` and the revised paper);
- checks all of it by computer, in several independent ways (`docs/verification.md`);
- adds new results and four applications: three to public data (glass-fibre strengths, climate and river records, insurance claims) and one, by simulation, to the design of studies based on records (`docs/apps.md`, `results/apps/`);
- provides the software that computes every number (`src/krecord_kl/`).

In this guide, "the original draft" is the version given for internal review. The project's technical documents call it "the submitted version"; it was not submitted to a journal.

## 2. The subject of the paper, in everyday words

- **Records.** Watch a sequence of measurements, such as yearly flood heights or insurance claims. A *record* is a value larger than every earlier one. A *k-record* follows the k-th largest value instead of the largest; with k = 1 it is an ordinary record.
- **Residual lifetime.** Given that something has already lasted, or exceeded a level t, what does the rest of its behaviour look like?
- **The Kullback–Leibler (KL) measure.** A number that says how easily two probability distributions can be told apart. It is zero when they are identical and grows as they differ; it is never negative. It is not symmetric: comparing A with B generally gives a different number from comparing B with A. The paper always compares the n-th record with the m-th, in that order, and some results change direction when n is smaller than m.
- **The paper's measure** compares the n-th and the m-th k-record above a level t: how different is an "early" record from a "later" one, once both exceed t?
- **Two special functions.** Γ is the gamma function, which extends the factorial (Γ(n) = (n − 1)! for whole numbers n), and ψ, the digamma function, is the derivative of ln Γ.

## 3. The one fact that unlocks everything

Measure every value by how far into the tail it lies, on the scale u = −k ln F̄(x), where F̄(x) is the probability of exceeding x. On this scale the n-th k-record of **any** continuous distribution behaves exactly like a standard gamma variable with shape n. The KL measure does not change when both distributions are re-expressed on the same scale. So the paper's measure, for any continuous parent distribution, equals the KL measure between two gamma distributions cut off below at one number,

  **s = −k ln F̄(t).**

The parent distribution enters only through s.

*Worked example.* Take an exponential parent with rate 1.5, and n = 3, m = 1, k = 2, t = 0.7. Then F̄(0.7) = e^(−1.05), so s = 2 × 1.05 = 2.1. The measure equals the gamma-scale divergence at s = 2.1, which is 0.21463040543…, the same value the paper's integrals give when they are evaluated directly.

In the revised paper this is Theorem 3.1. Most of the corrections and new results follow from it; the insurance result (Theorem 6.1) applies the same idea to the largest of a random number of claims.

**Conditions.** The results need a continuous parent distribution and two different record orders (n ≠ m). To recover the parent from the measure, k must also be known; otherwise the measure gives only F̄(t)^k. Discrete parents are not covered.

## 4. What was wrong in the original draft, and how it was fixed

Line numbers refer to the LaTeX source of the original draft (`reference/paper_source.tex`). Every number quoted here was recomputed to 30 significant digits; `docs/corrections.md` gives each check and its result. Unless stated otherwise, the test cases use n = 3, m = 1 and k = 2, with the exponential parent of rate 1.5 from section 3, a Weibull parent with shape 2 (F̄(x) = e^(−x²)) in the checks of Theorem 2.2, and a finite-range parent with a = 2, b = 3 at t = 0.7 for (4.4).

### Results that are false as printed

| Item | What the draft says | What is true | How we know |
|---|---|---|---|
| Bound 3, (5.5) and (5.6) (lines 482–505) | For an increasing density, the overall divergence is at most ln[f_n(t)/f_m(t)]; for a decreasing density, at least that much | False for every parent. The overall divergence is a fixed number, ln Γ(m) − ln Γ(n) + (n − m)ψ(n), for example 1.1524 for n = 3, m = 1, while the right side takes every real value as t varies. For n > m the inequality holds exactly when s ≥ e^ψ(n) (1.5262, 2.5163 and 4.5092 for n = 2, 3 and 5) | For f(x) = 2x the right side is −11.29 at t = 0.05, far below 1.1524. The proof puts a lower bound into a step that needs an upper bound (line 491) |
| Examples 5.1 and 5.2 (lines 508–534) | Bounds for the exponential parent and for f(x) = 2x | Example 5.1: both displays false. Example 5.2: the first display is true but says nothing (its right side is negative); the second is false whenever s = −k ln(1 − t²) is below e^ψ(n), for example for t < 0.88467 when n = 2, m = 1 and k = 1 | Exponential parent at t = 1: the measure is 0.13156, but the claimed upper bound is −0.63599, a negative number |
| The reversed halves of Bounds 1 and 2 (lines 444 and 478) | The inequality reverses for a decreasing density | False | Exponential parent at t = 0.7: the measure is 0.21463, the claimed upper bound −0.87792; for the past measure, 0.71545 against a claimed lower bound of 1.70887 |
| Property 3 (lines 271–308) | An ordering result stated with reverse hazard rates | False; it holds with ordinary hazard rates | With reverse hazard rates the hypotheses hold for the record orders 2, 1 and 1, and the conclusion would then say that the divergence between two different record laws is at most zero; Property 1 says it is positive. For records 3, 2 and 1 the claimed order is reversed: 0.4676 against 0.1050 |
| Lemma 2.1 | A continuous derivative implies the Lipschitz property on a convex set | False as stated | Counterexample f(x, y) = y² on the whole plane |
| (4.4) and Example 4.2 | A formula with the symbol E(ln ν*) | Inconsistent with (4.2): the symbol is used with two meanings | Under the reading that makes (4.2) right, (4.4) gives −0.607, a negative "divergence", where the true value is 0.444 |

### Correct results whose proofs did not work

- **Theorem 2.2 (the measure determines the parent distribution).** The statement is true once its missing conditions are added (the two record orders differ, k is known and the parent is continuous), but the proof is circular. It treats the ratio c(t) as known, but c(t) depends on the unknown parent: at t = 0.7 it is 0.416 for the exponential parent and 0.195 for the Weibull one. The proof also has three formula errors:
  - c(t) on line 211 is off by the factor Γ(n)/(Γ(m)k^(n−m)), exactly 0.5 in the test case;
  - (2.5) on line 216 has a missing bracket: at t = 0.7 the second derivative of the measure is 1.8153, while the printed form gives 4.2298;
  - f(t, y) on line 231 has the wrong numerator: the true derivative is 4.0, while the printed form gives 4.05, 10.34 and 87.93 at t = 0.2, 0.7 and 1.4.

  The fix is a new, short proof that needs no differential equation (section 5).
- **Property 2.** One line of its proof uses a wrong density formula. The result survives, and now follows in one line from section 3.

### Results that are correct as printed

The record densities (1.4) and (1.5), Property 1 (the measure is never negative), Lemma 4.1 (the formula used to compute the measure), Lemma 4.2 and (4.5) (comparing k- and l-records) and the decomposition (4.6) are correct; they need only small fixes to wording or notation.

### Smaller items

Missing hypotheses, undefined symbols, several letters used with more than one meaning (k, f, H and λ), language errors, and bibliographic errors: a wrong author name, two wrong years, a wrong page range, an uncited item and missing references to earlier work. Each is listed in `docs/corrections.md`, and each change to the paper's text is listed in `manuscript/corrected (record-only)/CHANGES.md`.

## 5. Why the corrections are right: the proofs in plain words

- **The reduction (Theorem 3.1).** On the tail scale u, k-record values form a Poisson process, so the n-th k-record is a gamma variable with shape n. A KL measure is unchanged when both distributions are transformed by the same one-to-one map.
- **The measure decreases as t grows (Theorem 4.1).** Raising the cut-off s makes both cut gamma distributions crowd just above s, so they look more and more alike. Formally, the logarithm of a gamma variable has a log-concave density, so cutting it off higher makes it less spread out in a precise sense (the dispersive order), and that makes the divergence strictly smaller.
- **The measure determines the parent (Theorem 5.1).** Because the gamma-scale divergence is strictly decreasing, each value of the measure belongs to exactly one s. Knowing the measure at t gives s, and therefore F̄(t) = e^(−s/k). The revision also gives a condition number: how strongly errors in the measure carry over to F̄.
- **Bound 3 replaced (Proposition 5.4).** The exact condition (s ≥ e^ψ(n) when n > m, and s ≤ e^ψ(n) when n < m) follows by comparing a constant with a monotone function of s.
- **Bounds 1 and 2 restated (Proposition 5.2), with a sharper bound (Theorem 5.3).** These follow from the reduction and from monotonicity.
- **Property 3 restated (Proposition 5.5).** Proved with ordinary hazard rates, it says that, with the earlier record fixed, the divergence never decreases as the index of the later record increases.

### The three central results in plain words

All three results are about one number, written D. D says how easy it is to tell apart two record values (say the 1st and the 3rd record), if we only look at what happens beyond a level t. A large D means they are easy to tell apart; D = 0 means they cannot be told apart at all. The level t enters only through one quantity, s: roughly, how far out into the tail t lies. For ordinary records, s is the natural logarithm of one over the chance of exceeding t. For example, at the "100-year level" (a level exceeded once in 100 years on average) s = ln 100 ≈ 4.6.

**Theorem 4.1: the further out you look, the harder it is to tell the records apart.** D falls steadily as s grows, and approaches zero. For the 3rd against the 1st record: D = 1.1524 with no cut-off, 0.4676 at s = 1, and only about 0.0002 at s = 100. At the 100-year level, D is 0.01454 for the 2nd against the 1st record.
*Why.* Picture the two records' distributions as two hills of different shape. If you keep only the part of each hill beyond a far-out level, both leftover pieces look the same: a slope falling away from that level. The proof makes "look the same" precise in two steps. First, the further out the cut, the narrower the leftover piece is on a logarithmic scale (in technical terms, the pieces are ordered in "dispersion"). Second, a narrower piece leaves less room for the two records to differ (a classical inequality of Chebyshev about averages). Together these give "D always goes down", with no exceptions.

**Proposition 4.2: how fast D falls.** At each level, compare the two records' failure rates (for each record, the chance that its value ends just beyond the level, given that it has reached the level). This gives a "local difference" at that point. The proposition says three things:
- D falls at a speed set by how far D is below this local difference.
- D can never be larger than the local difference. This is the simple upper bound of Theorem 5.3, which needs nothing but the two failure rates at t.
- Equivalently, D is just the average of the local difference over everything beyond the level.

So D summarises, in one number, how different the two records' failure rates are from the level onwards.

**Proposition 4.3: a quick formula far out in the tail.** Far out, D is approximately (difference of the record numbers)² / (2 × s²). For the 3rd against the 1st record the difference is 2, so at s = 100 the formula gives 4 / 20000 = 0.0002, against the exact 0.0001973. Adding the next term of the formula gives 0.0001973, correct to all four digits. A useful rule of thumb follows: doubling s divides D by about four. One warning: adding more and more terms does not keep improving the answer. For some pairs of records, such as the 1st against the 2nd, the full series diverges, so only the first one or two terms should be used.

The full proofs are in the revised paper, its supplementary material and `docs/theory.md`. The newest results (Theorems 4.4 and 6.1) went through a separate proof review before the applications used them.

## 6. How everything was checked

1. **Every formula against direct computation.** Each formula, example and inequality of the original draft was evaluated by numerical integration at 30-digit precision, for five parent distributions; the record densities were also checked by simulation. The verification table has 249 rows (checks C1–C24, `docs/verification.md`).
2. **Three independent implementations**, which share no code with the project's own:
   - R with MPFR (high-precision arithmetic): at all 926 test points the project's 30-digit values agree to at least 33 digits, and its fast double-precision values to within 10^−10;
   - Julia with Arb (ball arithmetic, which proves its own error bounds): certified enclosures of 301 values; all 163 high-precision values agree with them to better than 10^−35 relative error (the enclosures themselves are certified to at least 40.98 digits), and the double-precision values to within 10^−10 at 298 of 299 points (the exception is a value too small for double precision);
   - Lean 4 (a proof assistant): 66 theorems on the algebra behind the corrections, machine-checked with no unproved steps.

   A planned fourth check in Maple was cancelled because no licence could be obtained.
3. **519 automated tests.** All pass; the slowest ones rerun the complete verification table and shortened versions of the four case studies.
4. **Every decimal number in the revised paper and its supplementary material, and every count computed from data or simulation (290 numbers in all), is generated by code** from the software and the stored results. A check script confirms that they regenerate exactly and that no decimal is typed by hand; the few integers typed in the text, such as record orders and simulation sizes, are listed with reasons in a checked file.
5. **Outside sources checked against their originals.** For example, the Secura insurance claims reproduce the non-parametric premiums of Table 6.1 of Beirlant et al. (2004) to the cent.
6. **Four rounds of structured review** of the code and manuscripts by three separate reviewers, each working from a fresh copy. Every finding and what was done about it is recorded in `docs/reviews.md`.

## 7. What is new in the revised paper

- The reduction to the gamma scale (Section 3).
- How the measure changes with the level t: the original draft did not address this. The revision proves that the measure never increases as t grows, and strictly decreases on the gamma scale (Theorem 4.1). It also gives the large-s expansion and shows that the past-lifetime measure increases (Section 4).
- The characterization with a condition number, and corrected and sharper bounds (Section 5).
- The same idea for the largest insurance claims, which gives a divergence between the retentions of ECOMOR reinsurance treaties (Section 6).
- Exact intervals and planning quantities (Section 7; the planning quantities in full in Section S2 of the supplementary material). Because the measure falls to zero as the level rises, it gives a level beyond which an early and a later record can no longer be told apart, and the number of repeated experiments needed to tell them apart below it.
- A fast numerical method in ordinary double precision, accurate to about 10^−11 and checked against three independent implementations (Section 8, in full in Section S3 of the supplementary material).
- Four applications (Section 9, in full in Section S4 of the supplementary material).

## 8. The four applications

1. **Reliability:** breaking strengths of glass fibres.
2. **Climate and hydrology:** six series of yearly maxima: Venice sea levels, rainfall and temperature at Fort Collins (Colorado) and at Central Park (New York), and Potomac river flow.
3. **Insurance:** Danish fire losses and Secura Re claims.
4. **Designing studies based on records**, by simulation.

The lesson they share: at a fixed level the measure is a known function of one number, a probability or, for the reinsurance treaties, the expected number of claims above the level. It is a useful, distribution-free scale for planning, but it cannot tell apart parent distributions that share that number. Evidence about the parent must come from estimating that number itself.

## 9. Where to find things

The manuscripts and the original draft named below are kept by the authors and are not in the public repository until the paper is published.

| What | Where |
|---|---|
| The revised paper (for submission) and its supplementary material | `manuscript/revised (to-submit)/revised.pdf` (19 pages) and `supplement.pdf` (11 pages), LaTeX sources `revised.tex` and `supplement.tex`; Overleaf upload `krecord-kl-paper-overleaf.zip` |
| The minimally corrected paper and its marked-up difference | `manuscript/corrected (record-only)/corrected.pdf`, `diff.pdf` |
| Where each item of the original draft went in the revision | `manuscript/revised (to-submit)/REVISION_NOTES.md` |
| Every correction, item by item | `docs/corrections.md` |
| Proofs | `docs/theory.md` |
| Checks and cross-checks | `docs/verification.md`, `crosscheck/` |
| Applications | `docs/apps.md`, `results/apps/` |
| All documents as two PDF books | `latex/documentation.pdf`, `latex/case-studies.pdf` |
| Decisions and reviews | `docs/decisions.md`, `docs/reviews.md` |

The internal review of the draft that started the project is delivered beside the repository as `referee_report.pdf`.
