"""krecord-kl: the residual Kullback-Leibler measure between k-record values.

Reference implementation for Goel and Kumar, "Kullback Leibler Measure Between Two
Residual Lifetime Distributions of k-Record Values", together with the corrections
of its referee review.  Everything rests on Proposition A: with s = -k ln Fbar(t),
the paper's residual measure is H(t) = D_{n,m}(s), the Kullback-Leibler divergence
between Gamma(n, 1) and Gamma(m, 1) left-truncated at s, whatever the parent F.

Quick start::

    >>> from krecord_kl import Exponential, residual_kl
    >>> round(residual_kl(Exponential(1.5), n=3, m=1, k=2, t=0.7), 12)
    0.214630405436

See docs/index.md for the documentation map.
"""

__version__ = "1.0.0"

from .divergence import (  # noqa: E402
    D,
    D_kvl,
    D_past,
    D_past_prime,
    D_prime,
    asymptotic_coeffs,
    asymptotic_D,
    gamma_hazard,
    gamma_reverse_hazard,
    total_kl,
)
from .parents import (  # noqa: E402
    Exponential,
    FiniteRange,
    FromScipy,
    Parent,
    PowerFunction,
    Uniform,
    Weibull,
    power2x,
)
from .records import KRecord  # noqa: E402
from .measures import (  # noqa: E402
    hazard_ratio,
    k_vs_l_kl,
    past_kl,
    residual_kl,
    residual_kl_derivative,
    reverse_hazard_ratio,
)
from .bounds import (  # noqa: E402
    Bound,
    past_reverse_hazard_bound,
    residual_derivative_bound,
    residual_hazard_bound,
)
from .characterization import ConditioningWarning, invert_D, recover_survival  # noqa: E402
from .estimation import Estimate, estimate_residual_kl  # noqa: E402
from . import paper  # noqa: E402

__all__ = [
    "__version__",
    "D", "D_prime", "D_past", "D_past_prime", "D_kvl", "total_kl",
    "gamma_hazard", "gamma_reverse_hazard", "asymptotic_coeffs", "asymptotic_D",
    "Parent", "Exponential", "Weibull", "FiniteRange", "Uniform", "PowerFunction", "power2x", "FromScipy",
    "KRecord",
    "residual_kl", "past_kl", "k_vs_l_kl", "residual_kl_derivative", "hazard_ratio", "reverse_hazard_ratio",
    "Bound", "residual_hazard_bound", "past_reverse_hazard_bound", "residual_derivative_bound",
    "ConditioningWarning", "invert_D", "recover_survival",
    "Estimate", "estimate_residual_kl",
    "paper",
]
