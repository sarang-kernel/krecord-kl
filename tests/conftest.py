import os
import sys

import mpmath as mp
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(os.path.dirname(HERE), "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)

DATA = os.path.join(HERE, "data")


def pytest_configure(config):
    config.addinivalue_line("markers", "slow: long-running test (full grids, simulations, full suite)")
    config.addinivalue_line("markers", "network: needs network access to the data hosts")
    config.addinivalue_line("markers", "data: needs the data cache filled by `data fetch`")


@pytest.fixture(autouse=True)
def _mp_precision():
    old = mp.mp.dps
    mp.mp.dps = 30
    yield
    mp.mp.dps = old
