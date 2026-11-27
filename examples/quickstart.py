"""Quick start: the residual KL measure for several parents, its parent-independence,
the derivative, the inversion, and the two backends."""
import mpmath as mp
import numpy as np

from krecord_kl import (D, Exponential, FiniteRange, Weibull, power2x, recover_survival, residual_kl,
                        residual_kl_derivative, total_kl)

n, m, k = 3, 1, 2

print("H(t) for four parents at t = 0.7 (n=3, m=1, k=2):")
for P in [Exponential(1.5), Weibull(2), FiniteRange(2, 3), power2x()]:
    s = P.s_of_t(0.7, k)
    print(f"  {P.name:24s} s = {s:.6f}   H = {residual_kl(P, n, m, k, 0.7):.12f}   D(s) = {D(n, m, s):.12f}")

print(f"\nunconditional divergence (any parent, any k): {total_kl(n, m):.12f}")
print(f"55 digits: {mp.nstr(residual_kl(Exponential(1.5), n, m, k, '0.7', backend='mp', dps=55), 55)}")
print(f"dH/dt at t = 0.7, Weibull(2): {residual_kl_derivative(Weibull(2), n, m, k, 0.7):.12f}")

t = np.array([0.1, 0.5, 1.0, 2.0])
P = Weibull(2)
rec = recover_survival(residual_kl(P, n, m, k, t), n, m, k)
print("\nrecovering Fbar(t) from H(t) (Corollary C):")
for ti, a, b, c in zip(t, rec.sf, P.sf(t), rec.cond):
    print(f"  t = {ti:4.1f}  recovered {a:.15f}  true {b:.15f}  condition number {c:.3g}")
