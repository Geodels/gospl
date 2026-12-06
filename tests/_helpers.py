"""
Helpers shared by more than one tests/test_*.py module.

Imported as `from _helpers import ...`; tests/conftest.py puts this directory on
sys.path so the import also works under `--import-mode=importlib`.
"""

from __future__ import annotations

import atexit
import os
import shutil
import tempfile
from pathlib import Path

import pytest

_SRC_FIXTURES = Path(__file__).parent / "fixtures"


def _private_fixtures_dir() -> Path:
    """Per-process copy of the tracked fixture INPUTS (yml/npz, ~2 MB).

    Every fixture YAML writes its model output relative to its own directory
    (`output: dir:`), and `Model.__init__` rmtree's + recreates that directory
    at step 0. Running models straight out of tests/fixtures therefore (a)
    litters the source tree with output dirs and (b) races under
    `pytest -n N`: two workers instantiating `minimal.yml` delete each
    other's output (FileExistsError / FileNotFoundError). Each process -- the
    serial run, or each xdist worker -- gets its own copy, removed at exit.

    Set GOSPL_TEST_FIXTURES_INPLACE=1 to run in tests/fixtures instead (e.g.
    to inspect a test's model output afterwards).
    """
    if os.environ.get("GOSPL_TEST_FIXTURES_INPLACE"):
        return _SRC_FIXTURES
    worker = os.environ.get("PYTEST_XDIST_WORKER", "main")
    dst = Path(tempfile.mkdtemp(prefix=f"gospl-fixtures-{worker}-"))
    for f in _SRC_FIXTURES.iterdir():
        if f.is_file():                 # inputs only; subdirs are old outputs
            shutil.copy2(f, dst / f.name)
    atexit.register(shutil.rmtree, dst, ignore_errors=True)
    return dst


# The directory every test must use for fixture inputs (never the literal
# tests/fixtures path -- see _private_fixtures_dir).
FIXTURES_DIR = _private_fixtures_dir()





def _gw_model(fixture):
    """Load a groundwater fixture from tests/fixtures (skip if absent)."""
    import os
    from gospl.model import Model

    fx = str(FIXTURES_DIR)
    if not os.path.exists(os.path.join(fx, fixture)):
        pytest.skip(f"{fixture} fixture not present")
    cwd = os.getcwd()
    os.chdir(fx)
    try:
        return Model(fixture, verbose=False, showlog=False)
    finally:
        os.chdir(cwd)


def _strata_parser(stratNb):
    """
    Bare parser primed for `_extraStrata`: it reads `self.input`,
    `self.phi0s`/`self.z0s` (set by `_readCompaction` upstream), and
    `self.stratNb` (set by `_readTime` upstream). See `_bare_parser`.
    """
    # Imported lazily: conftest imports this module, and a module-level
    # importorskip here would abort the whole session when gospl is absent.
    inputparser = pytest.importorskip("gospl.tools.inputparser")
    parser = inputparser.ReadYaml.__new__(inputparser.ReadYaml)
    parser.input = {}
    parser.phi0s = 0.49
    parser.z0s = 3700.0
    parser.stratNb = stratNb
    return parser


# Wall-clock budget for one nested `mpirun` model run in tests/test_parallel.py.
# Each takes ~5-15 s locally, so a run that exceeds this has almost certainly
# DEADLOCKED (AGENTS.md > MPI contract, the #1 parallel deadlock class); failing
# fast here beats waiting out the old 600 s per test. Raise it on a very slow
# or oversubscribed machine with GOSPL_TEST_MPI_TIMEOUT=<seconds>.
MPI_TIMEOUT = float(os.environ.get("GOSPL_TEST_MPI_TIMEOUT", "240"))


def mpi_child_env():
    """Environment for a nested `mpirun` launched from inside pytest.

    pytest imported gospl (-> petsc4py.init -> MPI_Init), which under OpenMPI
    exports OMPI_*/PMIX_*/PRTE_*/OPAL_* into this process. If they leak into
    the child `mpirun` it believes it is already inside an MPI job and silently
    refuses to launch (rc=1, empty output). MPICH is unaffected, but the conda
    package and HPC container both use OpenMPI. OPAL_PREFIX is preserved so
    mpirun can still locate its own libraries.
    """
    env = {
        k: v for k, v in os.environ.items()
        if not k.startswith(("OMPI_", "PMIX_", "PRTE_", "OPAL_"))
    }
    if "OPAL_PREFIX" in os.environ:
        env["OPAL_PREFIX"] = os.environ["OPAL_PREFIX"]
    # GitHub's ubuntu runners: 4 vCPUs, 2 physical cores, one OpenMPI slot per
    # physical core; allow oversubscription so np>2 tests can launch.
    env["OMPI_MCA_rmaps_base_oversubscribe"] = "1"
    return env


def write_landlocked_case(dst, connected, tag, end=None):
    """Write the landlocked-basin test case into `dst` and return the YAML name.

    Flat 16 km domain (`flatbig` mesh), sea at 0 m along the open west edge,
    two bowls whose floors are 44 m below sea level: B (y = 4500) closed by
    land above sea level, C (y = 12000) linked to the sea by a channel 5 m
    deep. Rain 1 m/yr, evaporation 20 m/yr around B (a closed lake). `end`
    sets the end time and output interval (default: the fixture's one step).
    Used by tests/test_flow.py and tests/test_parallel.py (`sea: connected`).
    """
    import numpy as np

    dst = Path(dst)
    d = dict(np.load(FIXTURES_DIR / "flatbig.npz"))
    x, y = d["v"][:, 0], d["v"][:, 1]
    z = 2.0e-3 * (x - 3000.0)
    for yc in (4500.0, 12000.0):
        z = z - 60.0 * np.exp(-((x - 11000.0) ** 2 + (y - yc) ** 2) / 1500.0 ** 2)
    chan = (np.abs(y - 12000.0) < 400.0) & (x < 11000.0)
    z[chan] = np.minimum(z[chan], -5.0)
    d["z"] = z
    np.savez(dst / "ll.npz", **d)
    rb = np.hypot(x - 11000.0, y - 4500.0)
    np.savez(dst / "evap.npz", e=np.where(rb < 5000.0, 20.0, 0.0))
    text = (FIXTURES_DIR / "flat_wall.yml").read_text()
    text = text.replace("['flatbig','v','c','z']", "['ll','v','c','z']")
    text = text.replace("bc: 'wwww'", "bc: 'wwwo'")
    text = text.replace("    position: -1000.\n", "    position: 0.\n"
                        + ("    connected: True\n" if connected else ""))
    text = text.replace("    uniform: 1.\n", "    uniform: 1.\n    evap_map: ['evap','e']\n")
    text = text.replace("dir: 'flat_wall'", "dir: 'll_%s'" % tag)
    if end is not None:
        text = text.replace("    end: 5.e3\n    tout: 5.e3\n",
                            "    end: %r\n    tout: %r\n" % (float(end), float(end)))
    name = "ll_%s.yml" % tag
    (dst / name).write_text(text)
    return name
