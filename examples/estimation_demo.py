"""Estimating H(t) from a sample of the parent (extension): point estimate, exact interval,
auxiliary delta-method SE, and a small coverage simulation."""
import math

import numpy as np

from krecord_kl import Exponential, estimate_residual_kl, residual_kl

P, n, m, k, t = Exponential(1.0), 3, 1, 2, math.log(2)       # Fbar(t) = 1/2
H = residual_kl(P, n, m, k, t)
rng = np.random.default_rng(1)
e = estimate_residual_kl(P.rvs(400, rng=rng), n, m, k, t)
print(f"true H = {H:.6f}; estimate {e.value:.6f}, exact 95% interval [{e.ci_low:.6f}, {e.ci_high:.6f}], "
      f"delta-method SE {e.se_delta:.6f} (N = {e.n_sample}, {e.n_exceed} exceed t)")

R, N, cover = 500, 200, 0
for _ in range(R):
    est = estimate_residual_kl(P.rvs(N, rng=rng), n, m, k, t)
    cover += est.ci_low <= H <= est.ci_high
print(f"coverage of the exact interval over {R} samples of size {N}: {cover / R:.3f} (nominal 0.95; "
      f"Monte Carlo SE {math.sqrt(0.95 * 0.05 / R):.3f})")
