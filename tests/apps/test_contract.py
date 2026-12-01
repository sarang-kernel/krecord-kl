"""The toolkit's contract with the library: names, signatures, Parent hooks, import isolation."""
import inspect
import os
import subprocess
import sys

import numpy as np

import krecord_kl
from krecord_kl import _direct, characterization


def _params(f):
    return list(inspect.signature(f).parameters)


def test_library_names_and_signatures():
    assert _params(krecord_kl.D)[:3] == ["n", "m", "s"]
    assert _params(krecord_kl.D_prime)[:3] == ["n", "m", "s"]
    assert _params(krecord_kl.D_past)[:3] == ["n", "m", "s"]
    assert _params(krecord_kl.D_past_prime)[:3] == ["n", "m", "s"]
    assert _params(krecord_kl.total_kl)[:2] == ["n", "m"]
    assert _params(krecord_kl.invert_D)[:3] == ["n", "m", "h"]
    assert _params(krecord_kl.recover_survival)[:4] == ["h_values", "n", "m", "k"]
    assert _params(krecord_kl.estimate_residual_kl)[:5] == ["sample", "n", "m", "k", "t"]
    assert _params(characterization.condition_number) == ["n", "m", "k", "s", "h"]
    assert _params(_direct.H_direct)[:5] == ["P", "n", "m", "k", "t"]
    assert _params(_direct.Hpast_direct)[:5] == ["P", "n", "m", "k", "t"]
    assert issubclass(krecord_kl.ConditioningWarning, Warning)
    for name in ("Parent", "Exponential", "Weibull", "FiniteRange", "PowerFunction", "FromScipy"):
        assert hasattr(krecord_kl, name)


def test_parent_hooks_of_toolkit_parents():
    from krecord_kl.apps.fitting import SplicedGPD
    x = np.concatenate([np.linspace(1, 9, 50), np.linspace(10.5, 40, 20)])
    p = SplicedGPD(x, 10.0, 0.3, 4.0)
    for hook in ("_log_sf", "_log_cdf", "_pdf", "_cumhaz_inv", "_neglogcdf_inv"):
        assert callable(getattr(p, hook))
    for attr in ("name", "lower", "upper", "density_shape", "mp_capable"):
        assert hasattr(p, attr)
    assert isinstance(p, krecord_kl.Parent) and p.mp_capable is False


def test_core_import_loads_no_optional_dependency():
    code = ("import sys, krecord_kl.apps; bad = [m for m in ('pandas', 'matplotlib', 'rdata') if m in sys.modules];"
            " print(','.join(bad)); sys.exit(1 if bad else 0)")
    env = dict(os.environ)
    src = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "src")
    env["PYTHONPATH"] = src + os.pathsep + env.get("PYTHONPATH", "")
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=env)
    assert r.returncode == 0, r.stdout + r.stderr


def test_version_is_the_library_version():
    import krecord_kl.apps as apps
    assert apps.__version__ == krecord_kl.__version__
