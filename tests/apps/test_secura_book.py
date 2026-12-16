"""The cached Secura claims against the published analysis of Beirlant et al. (2004), Section 6.2 (D94).

The book's values below are typed from its Tables 6.1 (p. 191) and 6.2 (p. 198), from p. 194 (12 of the
371 claims exceed 5 million EUR) and from Section 6.2.4 (k = 95, lambda = 1/955,676.55). Agreement of the
non-parametric premiums to the cent shows that the cached data set is the book's; the Hill-based and the
mixture premiums then check the knot X_{n-95,n} that the revision prints.
"""
import importlib

import numpy as np
import pytest
from scipy import integrate

from krecord_kl.apps.data.provenance import read_manifest
from krecord_kl.apps.data.registry import DEFAULT_CACHE

F = importlib.import_module("krecord_kl.apps.data.fetch")

pytestmark = pytest.mark.data

K_HAT = 95
LAMBDA_HAT = 1 / 955_676.55
LOWER = 1_200_000.0
# Table 6.1: priority R -> (non-parametric estimate (6.1), Hill-based estimate (6.4)); None where the book has "-"
TABLE_6_1 = {
    3_000_000: (161_728.1, 163_367.4),
    3_500_000: (108_837.2, 108_227.2),
    4_000_000: (74_696.3, 75_581.4),
    4_500_000: (53_312.3, 55_065.8),
    5_000_000: (35_888.0, 41_481.6),
    7_500_000: (None, 13_944.5),
    10_000_000: (None, 6_434.0),
}
# Table 6.2: priority R -> net premium under the exponential-Pareto mixture of Section 6.2.4
TABLE_6_2 = {1_250_000: 944_217.8, 1_500_000: 734_371.6, 1_750_000: 571_314.1,
             2_000_000: 444_275.5, 2_250_000: 344_965.2, 2_500_000: 267_000.7}


@pytest.fixture(scope="module")
def claims():
    if not DEFAULT_CACHE.exists() or not any(r.dataset_id == "secura" for r in read_manifest(DEFAULT_CACHE)):
        pytest.skip("secura is not cached")
    d = F.load("secura", DEFAULT_CACHE)
    return d, np.sort(d["size_eur"].to_numpy(float))


def _knot_and_hill(x):
    n = len(x)
    knot = x[n - K_HAT - 1]                      # X_{n-k,n}
    return knot, float(np.mean(np.log(x[n - K_HAT:])) - np.log(knot))


def test_secura_is_the_data_set_of_the_book(claims):
    d, x = claims
    assert len(x) == 371 and x[0] >= LOWER                         # pp. 25 and 188
    assert (d["year"].min(), d["year"].max()) == (1988, 2001)
    assert int(np.sum(x > 5_000_000)) == 12                          # p. 194: 12/371
    for r, (book, _) in TABLE_6_1.items():
        if book is not None:
            assert np.mean(np.clip(x - r, 0, None)) == pytest.approx(book, abs=0.05)


def test_secura_knot_and_hill_premiums(claims):
    _, x = claims
    knot, h = _knot_and_hill(x)
    assert knot == 2_580_026.0 and h == pytest.approx(0.2711, abs=5e-5)
    n = len(x)
    for r, (_, book) in TABLE_6_1.items():
        premium = r * (K_HAT / n) * (r / knot) ** (-1 / h) / (1 / h - 1)  # (6.4)
        # at most 3.0e-4 relative, except 2.6e-3 at R = 3 million
        assert premium == pytest.approx(book, rel=3e-3 if r == 3_000_000 else 4e-4)


def test_secura_mixture_premiums_with_the_rate_of_the_book(claims):
    _, x = claims
    knot, h = _knot_and_hill(x)
    n = len(x)

    def survival(u):
        body = (1 - np.exp(-LAMBDA_HAT * (u - LOWER))) / (1 - np.exp(-LAMBDA_HAT * (knot - LOWER)))
        return 1 - (n - K_HAT) / n * body

    tail = (K_HAT / n) * knot / (1 / h - 1)       # integral of the Pareto part above the knot
    for r, book in TABLE_6_2.items():
        premium = integrate.quad(survival, r, knot, limit=200)[0] + tail
        assert premium == pytest.approx(book, rel=1e-4)
