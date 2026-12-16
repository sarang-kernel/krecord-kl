"""Evaluate every printed statement of the paper that the review found false, and the
corrected versions, printing claimed value, true value and verdict."""
import mpmath as mp

from krecord_kl import Exponential, FiniteRange, Weibull, paper, power2x
from krecord_kl.bounds import residual_derivative_bound, residual_hazard_bound

mp.mp.dps = 30


def show(c):
    v = {True: "holds", False: "FALSE", None: "no claim"}[c.holds]
    print(f"  [{v:8s}] {c.statement}\n             printed/claimed = {mp.nstr(c.claimed, 10)}   true = {mp.nstr(c.true, 10)}"
          + (f"   ({c.note})" if c.note else ""))


print("Theorem 2.2, proof ingredients (Weibull(2), n=3, m=1, k=2, t=0.7):")
show(paper.c_claim(Weibull(2), 3, 1, 2, "0.7"))
for c in paper.theorem_2_2_proof_checks(Weibull(2), 3, 1, 2, "0.7").values():
    show(c)

print("\n(4.2) and (4.4) under each reading of E(ln nu*) (finite range a=2, b=3, n=3, m=1, k=2, t=0.7):")
for r in ["partial", "conditional", "scale", "rate", "unnormalised"]:
    show(paper.eq_4_2(FiniteRange(2, 3), 3, 1, 2, "0.7", r))
    show(paper.eq_4_4(FiniteRange(2, 3), 3, 1, 2, "0.7", r))

print("\nProperty 3 (reverse hazard rates as printed; hazard rates corrected):")
show(paper.property3_claim(Weibull(2), 3, 2, 1, 2, mp.sqrt(mp.mpf("0.5")), rates="reverse"))
show(paper.property3_claim(Weibull(2), 3, 5, 1, 2, "0.7", rates="hazard"))

print("\nBounds 1-3 as printed:")
show(paper.bound1_claim(Exponential(1.5), 3, 1, 2, "0.7"))
show(paper.bound2_claim(Exponential(1.5), 3, 1, 2, "0.7"))
show(paper.bound3_claim(power2x(), 3, 1, 2, "0.3"))
print(f"  Bound 3 threshold e^psi(n): n=2 {mp.nstr(paper.bound3_threshold(2), 8)}, n=3 {mp.nstr(paper.bound3_threshold(3), 8)}")

print("\nExamples 5.1 and 5.2:")
for c in paper.example_5_1(3, 1, 2, 1.5, "1.0"):
    show(c)
for c in paper.example_5_2(3, 1, 2, "0.3"):
    show(c)
th = paper.example_thresholds(2, 1, 1)
print(f"  Example 5.1 second display fails for t > {mp.nstr(th['example_5_1_fails_above'], 8)}; "
      f"Example 5.2 second display fails for t < {mp.nstr(th['example_5_2_fails_below'], 8)}")

print("\nCorrected bounds (exponential(1.5), k=2, t=0.2):")
for b in [residual_hazard_bound(Exponential(1.5), 2, 5, 2, 0.2), residual_derivative_bound(Exponential(1.5), 2, 5, 2, 0.2),
          residual_hazard_bound(Exponential(1.5), 3, 1, 2, 0.2), residual_derivative_bound(Exponential(1.5), 3, 1, 2, 0.2)]:
    print(f"  {b.statement:55s} H = {b.value:.8f}  bound = {b.bound:.8f}  holds={b.holds}  informative={b.informative}")
