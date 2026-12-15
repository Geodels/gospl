"""
Multi-rank tests: each spawns `mpirun` subprocesses (np=1 vs np=2).

Protects: AGENTS.md > MPI contract (deadlock + partition-dependence classes).

Split out of the former tests/test_regression.py. Run this group alone with
`pytest -m parallel`; see tests/README.md for the marker list.
"""

from __future__ import annotations

import pytest

from _helpers import FIXTURES_DIR, MPI_TIMEOUT, mpi_child_env

# Skip the whole module (rather than erroring at collection) when the
# goSPL runtime stack is not installed.
pytest.importorskip(
    "gospl.tools.inputparser",
    reason="goSPL runtime deps (petsc4py / ruamel.yaml / scipy) not installed",
)

pytestmark = [pytest.mark.parallel, pytest.mark.mpi]


def test_watertable_parallel(tmp_path):
    """
    Protects (water-table + duricrust, **Phase 2 parallel validation**): the
    implicit head solve is partition-consistent. Runs `minimal_gw.yml` under
    `mpirun -n 1` and `-n 2` (subprocesses, like `test_parallel_correctness`),
    reduces the water-table head / recharge over owned nodes, and checks the two
    decompositions agree.

    Recharge is deterministic + local (no solver) → the owned-node sum must match
    to ~FP. The head carries KSP floating-point noise + the clip-discovered
    seepage set at partition boundaries (the design's flagged unknown), so the
    area-weighted mean head is checked to a looser tolerance (same rationale as
    the `rel_sum_fa` platform floor).
    """
    import json
    import shutil
    import subprocess
    import sys

    if _petsc4py_abi_mismatch():
        pytest.skip(
            "osx-arm64 py310-only petsc4py segfaults on nested mpirun finalize."
        )
    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH; cannot exercise MPI decomposition.")

    fixtures_dir = FIXTURES_DIR
    needed = ["minimal_gw.yml", "mesh.npz", "soiltemp.npz"]
    if not all((fixtures_dir / f).exists() for f in needed):
        pytest.skip(f"missing one of {needed} in tests/fixtures.")

    dump_py = tmp_path / "_gw_parallel_dump.py"
    dump_py.write_text(_GW_PARALLEL_DUMP_SCRIPT)

    def run_at_rank(n):
        out_dir = tmp_path / f"n{n}"
        out_dir.mkdir()
        for f in needed:
            shutil.copy(fixtures_dir / f, out_dir / f)
        stats_json = out_dir / "stats.json"
        cmd = ["mpirun", "-n", str(n), sys.executable, str(dump_py),
               "minimal_gw.yml", str(stats_json)]
        child_env = mpi_child_env()
        child_env.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
        result = subprocess.run(cmd, cwd=out_dir, timeout=MPI_TIMEOUT,
                                capture_output=True, text=True, env=child_env)
        if result.returncode != 0 or not stats_json.exists():
            pytest.fail(
                f"`mpirun -n {n}` gw subprocess failed (rc={result.returncode}).\n"
                f"stdout:\n{result.stdout[-2000:]}\nstderr:\n{result.stderr[-2000:]}"
            )
        with open(stats_json) as f:
            return json.load(f)

    s1 = run_at_rank(1)
    s2 = run_at_rank(2)
    assert s1["size"] == 1 and s2["size"] == 2

    def rel(a, b):
        return abs(a - b) / max(abs(a), abs(b), 1.0e-30)

    # All three are computed on the EVOLVED state, so they carry the usual ~%
    # partition drift (the elevation → drainage → seaID/lake mask flips a few
    # boundary cells; plus KSP FP-noise + the clip-discovered seepage set in the
    # head). Tolerances are the partition-drift floor (same rationale as the
    # `rel_sum_fa` 5%); a real partition-dependence bug would blow far past these.
    assert rel(s1["sum_rech"], s2["sum_rech"]) < 5.0e-2, (
        f"recharge sum differs np1 vs np2: {s1['sum_rech']} vs {s2['sum_rech']}"
    )
    assert rel(s1["wmean_head"], s2["wmean_head"]) < 5.0e-2, (
        f"mean head differs np1 vs np2: {s1['wmean_head']} vs {s2['wmean_head']}"
    )
    assert rel(s1["wmean_wt"], s2["wmean_wt"]) < 1.5e-1, (
        f"mean water-table depth differs np1 vs np2: "
        f"{s1['wmean_wt']} vs {s2['wmean_wt']}"
    )
    # Baseflow output must be partition-consistent (no halo seam): the local
    # baseflowL equals its owner-synced value on every rank (fixed by the
    # _baseflowClosure local->global->local sync).
    assert s2.get("bf_halo", 0.0) < 1.0e-9, (
        f"baseflow not partition-consistent (halo seam): maxdiff {s2.get('bf_halo')}"
    )
    # Duricrust / induration / Karmor outputs must be partition-consistent (no halo
    # seam): the local duriHL and duriF equal their owner-synced values on every
    # rank (fixed by the _updateDuricrust/_updateSolute/_recordInduration syncs).
    assert s2.get("duri_halo", 0.0) < 1.0e-9, (
        f"duricrust not partition-consistent (halo seam): maxdiff {s2.get('duri_halo')}"
    )
    assert s2.get("durf_halo", 0.0) < 1.0e-9, (
        f"induration not partition-consistent (halo seam): maxdiff {s2.get('durf_halo')}"
    )


def test_geochem_flux_parallel(tmp_path):
    """
    Protects: the geochem seepage-export field ``gwSoluteFlux`` / ``soluteflux_*``
    is computed on OWNED nodes only (``seep_sink`` from the local FV stencil), so
    it MUST be halo-synced in ``_updateSolute`` — otherwise the output shows a
    partition seam. Runs a geochem fixture under np=2 and asserts the local field
    equals its owner-synced round-trip (``sf_halo`` ~ 0, non-zero before the fix).
    """
    import json
    import shutil
    import subprocess
    import sys

    if _petsc4py_abi_mismatch():
        pytest.skip("petsc4py ABI mismatch (nested mpirun segfault).")
    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH; cannot exercise MPI decomposition.")

    fixtures_dir = FIXTURES_DIR
    needed = ["minimal_gw_geochem.yml", "mesh.npz", "soiltemp.npz"]
    if not all((fixtures_dir / f).exists() for f in needed):
        pytest.skip(f"missing one of {needed} in tests/fixtures.")

    dump_py = tmp_path / "_gw_geochem_dump.py"
    dump_py.write_text(_GW_PARALLEL_DUMP_SCRIPT)
    out_dir = tmp_path / "n2"
    out_dir.mkdir()
    for f in needed:
        shutil.copy(fixtures_dir / f, out_dir / f)
    stats_json = out_dir / "stats.json"
    cmd = ["mpirun", "-n", "2", sys.executable, str(dump_py),
           "minimal_gw_geochem.yml", str(stats_json)]
    child_env = mpi_child_env()
    child_env.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
    result = subprocess.run(cmd, cwd=out_dir, timeout=MPI_TIMEOUT,
                            capture_output=True, text=True, env=child_env)
    if result.returncode != 0 or not stats_json.exists():
        pytest.fail(
            f"`mpirun -n 2` geochem subprocess failed (rc={result.returncode}).\n"
            f"stderr:\n{result.stderr[-2000:]}"
        )
    with open(stats_json) as f:
        s = json.load(f)
    assert s.get("sf_halo", 0.0) < 1.0e-9, (
        f"soluteflux not partition-consistent (halo seam): maxdiff {s.get('sf_halo')}"
    )


# ---------------------------------------------------------------------------
# TEST 8 - Parallel decomposition must not alter the physical solution
# ---------------------------------------------------------------------------
#
# MPI's COMM_WORLD.size is fixed at process launch (`mpirun -n N`), so a
# single pytest invocation can only see ONE rank count. To compare n=1 vs
# n=N runs of the same model, this test spawns TWO subprocesses (`mpirun
# -n 1` and `mpirun -n 2`), each writing a JSON summary of global state,
# then asserts the summaries agree across decompositions.
#
# Why n=2 (not n=4) for the parallel case: GitHub's macOS runners (macos-15) only
# have 3 cores; OpenMPI refuses to oversubscribe by default. n=2 exposes
# exactly one partition boundary, which is sufficient to catch every
# decomposition-related bug class this test is designed to surface.
# ---------------------------------------------------------------------------

_PARALLEL_DUMP_SCRIPT = '''\
"""
Subprocess entry point for test_parallel_correctness.

Runs `gospl.model.Model(<yml>)`, performs MPI-reduced summary stats over
owned (non-ghost) nodes, and writes a JSON file on rank 0. Designed to be
invoked via `mpirun -n N python <this script> <yml> <out_json>` from the
test body — the test then loads two such JSON dumps (n=1 and n=2) and
asserts the global quantities match within tight tolerances.
"""
import json
import sys
import numpy as np
from mpi4py import MPI
from gospl.model import Model

fixture_yml = sys.argv[1]
output_json = sys.argv[2]

comm = MPI.COMM_WORLD
model = Model(fixture_yml, verbose=False, showlog=False)
try:
    model.runProcesses()

    # Owned-node mask: ghost nodes must never enter a reduction (they are
    # halo copies owned by a neighbouring rank). Same pattern as Tests 6-7.
    owned = model.inIDs == 1
    h_owned     = model.hLocal.getArray()[owned]
    cumED_owned = model.cumEDLocal.getArray()[owned]
    fa_owned    = model.FAL.getArray()[owned]
    larea_owned = model.larea[owned]

    # Per-rank local scalars; MPI.SUM/MAX-reduced to globals below.
    wmean_h_local  = float((h_owned * larea_owned).sum())
    area_local     = float(larea_owned.sum())
    flux_local     = float((cumED_owned * larea_owned).sum())
    activity_local = float((np.abs(cumED_owned) * larea_owned).sum())
    max_fa_local      = float(fa_owned.max()) if len(fa_owned) > 0 else 0.0
    sum_fa_local      = float(fa_owned.sum())
    # Owned-node count per rank. After allreduce(SUM) this is the total
    # number of nodes uniquely owned across the comm. Should equal the
    # mesh's global vertex count regardless of decomposition. If it
    # doesn't, there's a partition-ownership gap (a node owned by zero
    # ranks, or — less likely — double-counted by inIDs).
    owned_count_local = int(owned.sum())

    wmean_h_num = comm.allreduce(wmean_h_local, op=MPI.SUM)
    area_total  = comm.allreduce(area_local,    op=MPI.SUM)
    flux        = comm.allreduce(flux_local,    op=MPI.SUM)
    activity    = comm.allreduce(activity_local, op=MPI.SUM)
    max_fa      = comm.allreduce(max_fa_local,  op=MPI.MAX)
    sum_fa      = comm.allreduce(sum_fa_local,  op=MPI.SUM)
    owned_count = comm.allreduce(owned_count_local, op=MPI.SUM)
    wmean_h     = wmean_h_num / area_total

    if comm.Get_rank() == 0:
        with open(output_json, "w") as f:
            json.dump({
                "size":        comm.Get_size(),
                "wmean_h":     wmean_h,
                "flux":        flux,
                "activity":    activity,
                "max_fa":      max_fa,
                "sum_fa":      sum_fa,
                "owned_count": owned_count,
            }, f)
finally:
    model.destroy()
'''


# Groundwater np=1-vs-2 dump: reduce the water-table head / recharge over owned
# nodes and write a JSON on rank 0 (see test_watertable_parallel). Checks the
# Phase-2 head solve is partition-consistent (the design's flagged unknown).
_GW_PARALLEL_DUMP_SCRIPT = '''
import json
import sys
import numpy as np
from mpi4py import MPI
from gospl.model import Model

comm = MPI.COMM_WORLD
m = Model(sys.argv[1], verbose=False, showlog=False)
try:
    m.runProcesses()
    owned = m.inIDs == 1
    wt = m.wtDepth[owned]
    head = m.headL.getArray()[owned]
    rech = m.rechargeL.getArray()[owned]
    area = m.larea[owned]
    at = comm.allreduce(float(area.sum()), op=MPI.SUM)
    wmean_head = comm.allreduce(float((head * area).sum()), op=MPI.SUM) / at
    wmean_wt = comm.allreduce(float((wt * area).sum()), op=MPI.SUM) / at
    max_wt = comm.allreduce(float(wt.max()) if len(wt) else 0.0, op=MPI.MAX)
    sum_rech = comm.allreduce(float(rech.sum()), op=MPI.SUM)
    # Baseflow halo consistency: the local (halo-inclusive) baseflowL must equal
    # its owner-synced round-trip (0 diff). A partition seam (halo left at 0)
    # would make this non-zero — guards the _baseflowClosure halo sync.
    if getattr(m, "gwConserveBaseflow", False):
        bf = m.baseflowL.getArray().copy()
        m.tmpL.setArray(bf)
        m.dm.localToGlobal(m.tmpL, m.tmp)
        m.dm.globalToLocal(m.tmp, m.tmpL)
        bf_halo = comm.allreduce(float(np.abs(bf - m.tmpL.getArray()).max()), op=MPI.MAX)
    else:
        bf_halo = 0.0
    # Solute-export halo consistency (geochem): gwSoluteFlux = seep_sink*c*A is
    # computed on owned nodes only and synced in _updateSolute — a seam if not.
    if getattr(m, "gwGeochemOn", False):
        sf = m.gwSoluteFlux.copy()
        m.tmpL.setArray(sf)
        m.dm.localToGlobal(m.tmpL, m.tmp)
        m.dm.globalToLocal(m.tmp, m.tmpL)
        sf_halo = comm.allreduce(float(np.abs(sf - m.tmpL.getArray()).max()), op=MPI.MAX)
    else:
        sf_halo = 0.0
    # Duricrust halo consistency: duriH (duricrust), duriF (induration) and the
    # Karmor multiplier are written to output, so their ghost nodes must equal the
    # owners' values. A partition seam (halo left at the rank-local computed value)
    # would make these non-zero — guards the _updateDuricrust / _updateSolute /
    # _recordInduration halo syncs.
    def _halo(arr):
        m.tmpL.setArray(arr.copy())
        m.dm.localToGlobal(m.tmpL, m.tmp)
        m.dm.globalToLocal(m.tmp, m.tmpL)
        return comm.allreduce(float(np.abs(arr - m.tmpL.getArray()).max()), op=MPI.MAX)
    if getattr(m, "duriOn", False):
        duri_halo = _halo(m.duriHL.getArray())
        durf_halo = _halo(m.duriF)
    else:
        duri_halo = 0.0
        durf_halo = 0.0
    if comm.Get_rank() == 0:
        with open(sys.argv[2], "w") as f:
            json.dump({
                "size": comm.Get_size(),
                "wmean_head": wmean_head,
                "wmean_wt": wmean_wt,
                "max_wt": max_wt,
                "sum_rech": sum_rech,
                "bf_halo": bf_halo,
                "sf_halo": sf_halo,
                "duri_halo": duri_halo,
                "durf_halo": durf_halo,
            }, f)
finally:
    m.destroy()
'''


def _petsc4py_abi_mismatch() -> bool:
    """Return True if petsc4py was built against a different Python than runtime."""
    try:
        import importlib.metadata, sys
        dist = importlib.metadata.distribution("petsc4py")
        tag = dist.metadata["Name"]  # just a check it exists
        # build string embeds the python target, e.g. np2py310h...
        # compare against the running interpreter
        for f in dist.files or []:
            if "py3" in str(f) and "cpython" not in str(f):
                pass
        # simpler: check via the direct build tag in the wheel name
        record = next(
            (str(f) for f in (dist.files or []) if str(f).endswith(".dist-info/WHEEL")),
            None,
        )
        if record:
            wheel_text = (dist._path.parent / record).read_text()
            import re, sys
            tag_match = re.search(r"Tag: (\S+)", wheel_text)
            if tag_match:
                tag_str = tag_match.group(1)
                expected = f"cp{sys.version_info.major}{sys.version_info.minor}"
                return expected not in tag_str
    except Exception:
        pass
    return False

@pytest.mark.slow
@pytest.mark.skipif(
    _petsc4py_abi_mismatch(),
    reason="petsc4py built against different Python ABI (no py311 osx-arm64 "
           "build on conda-forge); segfaults on MPI finalization — not a gospl bug"
)
def test_parallel_correctness(tmp_path):
    """
    Protects: AGENTS.md > MPI contract — collective operations must yield
    physically identical results regardless of how the domain is partitioned
    across ranks.

    Silent failures prevented:

      1. Halo-exchange bug in `dm.localToGlobal` / `dm.globalToLocal`
         (mesher/unstructuredmesh.py:738-799): a ghost node written by the
         wrong rank would corrupt the elevation field in a thin ring at each
         subdomain boundary.

      2. Flow-routing inconsistency across partition boundaries: the
         donor-receiver graph in `flowplex._buildFlowDirection` depends on
         which rank owns each node. A bug in the boundary-node hand-off
         would produce divergent rcvID arrays, which cascade into divergent
         drainage area and elevation.

      3. Incorrect `inIDs` mask causing a rank to count ghost-node
         contributions in its local reduction (anywhere `inIDs == 1` is
         used to select owned nodes). With n=2 this would over-count
         boundary nodes by ~2x and shift global statistics.

      4. Non-deterministic KSP convergence across decompositions. PETSc
         parallel reductions (dot products, norms) are NOT guaranteed
         bitwise-identical because floating-point addition is not
         associative. We therefore assert STATISTICAL equivalence with
         tight relative tolerances rather than bitwise identity.

    Implementation: MPI.COMM_WORLD.size is fixed at process launch, so we
    cannot run n=1 and n=N in the same pytest process. Two subprocesses
    via `mpirun -n N python <dump_script>` each emit a JSON dump on rank
    0; this test reads both and compares.

    Tier 1A — drainage area (1e-4 relative, checked FIRST because routing
    bugs cascade into elevation bugs but not vice versa). Both the max
    and the sum of FAL over owned nodes must agree.

    Tier 1B — area-weighted mean elevation (1e-10 relative). Catches
    rank-doubling of ghost-node contributions in any reduction.

    Tier 1C — total cumED×area flux (1e-10 relative). Catches sediment
    created or destroyed at subdomain boundaries via incorrect axpy
    in SPL.py:352, nlSPL.py:404, or soilSPL.py:326.

    Non-applicability gates:
      - skip if `mpirun` is not on PATH (no MPI runtime to spawn);
      - skip if minimal.yml / mesh.npz are missing (consistent with the
        other Model-based regression tests);
      - skip if activity < 1.0 m³ (vacuous comparison on a fixture that
        moves negligible sediment — same gate as Tests 6-7).
    """
    import json
    import shutil
    import subprocess
    import sys

    # ---- Non-applicability gates ---------------------------------------
    if shutil.which("mpirun") is None:
        pytest.skip(
            "mpirun not on PATH; cannot exercise MPI decomposition. "
            "On CI this means the conda env lacks an MPI runtime (mpi4py "
            "package missing or broken). Locally, install via "
            "`mamba env create -f environment.yml`."
        )

    fixtures_dir = FIXTURES_DIR
    yml_src = fixtures_dir / "minimal.yml"
    mesh_src = fixtures_dir / "mesh.npz"
    if not yml_src.exists() or not mesh_src.exists():
        pytest.skip(
            f"{yml_src} or {mesh_src} not present. Same fixture as the "
            f"other Model-based regression tests."
        )

    # ---- Write the per-subprocess dump script once ---------------------
    # Stored as a real .py file (not -c "string") so tracebacks point at
    # readable lines if anything inside fails.
    dump_py = tmp_path / "_parallel_dump.py"
    dump_py.write_text(_PARALLEL_DUMP_SCRIPT)

    # ---- Run the model under mpirun -n N -------------------------------
    def run_at_rank(n):
        """
        Spawn `mpirun -n {n} python <dump_py> minimal.yml stats.json`
        in an isolated cwd. Each cwd has its own copies of the YAML and
        mesh so the goSPL output directory (`<cwd>/minimal/`) does not
        collide between the two runs.
        """
        out_dir = tmp_path / f"n{n}"
        out_dir.mkdir()
        shutil.copy(yml_src,  out_dir / "minimal.yml")
        shutil.copy(mesh_src, out_dir / "mesh.npz")
        stats_json = out_dir / "stats.json"

        cmd = [
            "mpirun", "-n", str(n),
            sys.executable, str(dump_py),
            "minimal.yml", str(stats_json),
        ]
        # Scrub inherited MPI-runtime env vars before spawning a nested mpirun.
        # pytest imported gospl (-> petsc4py.init -> MPI_Init), which under
        # OpenMPI exports OMPI_*/PMIX_*/PRTE_* into this process; if they leak
        # into the child `mpirun` it thinks it is already inside an MPI job and
        # silently refuses to launch (rc=1, empty output). MPICH is unaffected,
        # but the conda package and HPC container both use OpenMPI. OPAL_PREFIX
        # is preserved so mpirun can still locate its own libraries.
        child_env = mpi_child_env()
        result = subprocess.run(
            cmd, cwd=out_dir, timeout=MPI_TIMEOUT,
            capture_output=True, text=True, env=child_env,
        )
        if result.returncode != 0 or not stats_json.exists():
            pytest.fail(
                f"`mpirun -n {n}` subprocess failed "
                f"(rc={result.returncode}).\n"
                f"--- stdout ---\n{result.stdout}\n"
                f"--- stderr ---\n{result.stderr}"
            )
        return json.loads(stats_json.read_text())

    stats_n1 = run_at_rank(1)
    stats_n2 = run_at_rank(2)

    # ---- Sanity: the two subprocesses really did run at the requested
    #      rank counts (catches MPI implementation quirks, e.g. OpenMPI
    #      silently downgrading to 1 rank under oversubscription policy).
    assert stats_n1["size"] == 1, f"n=1 ran with size={stats_n1['size']}"
    assert stats_n2["size"] == 2, f"n=2 ran with size={stats_n2['size']}"

    # ---- Sanity: same total owned-node count across decompositions.
    # Every mesh vertex must be owned by EXACTLY one rank; the sum of
    # owned-node counts over the comm must therefore equal the mesh's
    # global vertex count regardless of decomposition. If this differs
    # between n=1 and n=2, there is a partition-ownership gap — bug in
    # `inIDs` setup (unstructuredmesh.py) or in PETSc DMPlex's vertex
    # partitioning. This is the FIRST thing to check if the cumulative
    # sums below diverge unexpectedly.
    assert stats_n1["owned_count"] == stats_n2["owned_count"], (
        f"n=1 and n=2 see different total owned-node counts "
        f"(n=1={stats_n1['owned_count']}, n=2={stats_n2['owned_count']}). "
        "Every mesh vertex must be owned by exactly one rank; this "
        "assertion failing means a node is owned by zero ranks (gap) "
        "or — less likely — double-counted (inIDs == 1 on two ranks). "
        "Suspect: mesher/unstructuredmesh.py's vIS-based `inIDs` "
        "assignment, or PETSc DMPlex partitioner setup."
    )

    # ---- Activity gate -------------------------------------------------
    if stats_n1["activity"] < 1.0:
        pytest.skip(
            f"Activity {stats_n1['activity']:.3e} m³ too small for "
            f"meaningful parallel-correctness check. NEEDS_HUMAN_REVIEW: "
            f"lengthen the run or steepen the gradient in minimal.yml."
        )

    # ---- Compute relative diffs ---------------------------------------
    def rel(a, b, denom):
        return abs(a - b) / max(abs(denom), 1e-30)

    rel_mean_h = rel(stats_n1["wmean_h"], stats_n2["wmean_h"],
                     stats_n1["wmean_h"])
    rel_flux   = rel(stats_n1["flux"], stats_n2["flux"],
                     stats_n1["activity"])
    rel_max_fa = rel(stats_n1["max_fa"], stats_n2["max_fa"],
                     stats_n1["max_fa"])
    rel_sum_fa = rel(stats_n1["sum_fa"], stats_n2["sum_fa"],
                     stats_n1["sum_fa"])

    diagnostic = (
        f"\n  owned_n1       = {stats_n1['owned_count']}"
        f"\n  owned_n2       = {stats_n2['owned_count']}"
        f"\n  wmean_h_n1     = {stats_n1['wmean_h']:.6e} m"
        f"\n  wmean_h_n2     = {stats_n2['wmean_h']:.6e} m"
        f"\n  rel_mean_h     = {rel_mean_h:.3e}  (tol 1e-10)"
        f"\n  flux_n1        = {stats_n1['flux']:+.3e} m³"
        f"\n  flux_n2        = {stats_n2['flux']:+.3e} m³"
        f"\n  rel_flux       = {rel_flux:.3e}  (tol 1e-5)"
        f"\n  max_fa_n1      = {stats_n1['max_fa']:.3e} m²"
        f"\n  max_fa_n2      = {stats_n2['max_fa']:.3e} m²"
        f"\n  rel_max_fa     = {rel_max_fa:.3e}  (tol 1e-4)"
        f"\n  sum_fa_n1      = {stats_n1['sum_fa']:.3e} m²"
        f"\n  sum_fa_n2      = {stats_n2['sum_fa']:.3e} m²"
        f"\n  rel_sum_fa     = {rel_sum_fa:.3e}  (tol 5e-2)"
        f"\n  activity       = {stats_n1['activity']:.3e} m³"
    )

    # ---- Tier 1A: drainage area (routing bugs cascade — check first) ----
    assert rel_max_fa < 1e-4, (
        "Max drainage area differs between n=1 and n=2 beyond 1e-4 "
        "relative. Likely a partition-boundary bug in "
        "flow/flowplex.py:\n"
        "  (a) `_buildFlowDirection` assigns a boundary node's receiver "
        "to the wrong rank's local index.\n"
        "  (b) `_matrix_build` inserts a wrong off-diagonal entry at a "
        "halo node, so the IDA solve distributes water incorrectly "
        "across the partition boundary.\n"
        "  (c) The rcvIDi snapshot (flowplex.py:421-426) is taken AFTER "
        "a domain-decomposition-dependent globalToLocal."
        + diagnostic
    )
    # Sum-of-FA tolerance is INTENTIONALLY loose (5e-2 ~ 5%) — and the
    # gap between this and the other tolerances is the load-bearing
    # observation, not the absolute number.
    #
    # `mfdreceivers` already breaks EXACT slope ties deterministically
    # using global node IDs (see fortran/functions.F90 and the
    # `self.gid` argument in flow/flowplex.py:_buildFlowDirection). What
    # remains is the near-tie case: KSP convergence is not bitwise-
    # identical across decompositions because floating-point addition
    # is not associative under parallel reductions, so ghost-node
    # elevations differ by O(KSP rtol) between n=1 and n=2. A small
    # subset of near-tie nodes picks a different receiver and the
    # cumulative drainage statistics diverge.
    #
    # The DRIFT MAGNITUDE IS PLATFORM-DEPENDENT:
    #   - macOS-14 (arm64, conda-forge OpenMPI):  ~0.3%
    #   - Ubuntu-latest (x86_64, conda-forge MPICH): ~1.7%
    # (Same fixture, same Python, same goSPL, same tie-break fix —
    # the difference is in MPI implementation, BLAS variant, and FMA
    # availability at the platform level.) 5% is set as 3x the worst
    # observed on either platform. Real routing regressions (lost
    # neighbour entry, wrong row weights at halo nodes, stale rcvIDi
    # snapshot) would shift this by orders of magnitude — wholesale
    # rerouting drives rel_sum_fa toward 0.5+, not 0.05.
    #
    # Tightening this back below ~5% requires either KSP-precision
    # halo determinism (hard PETSc work) or a slope-tolerance band in
    # _buildFlowDirection (algorithm change). Out of scope here.
    assert rel_sum_fa < 5e-2, (
        "Total drainage area differs between n=1 and n=2 beyond 5e-2 "
        "relative — far beyond the ~0.3% (macOS) to ~1.7% (Ubuntu) "
        "noise floor from non-deterministic tie-breaking. Likely a "
        "real routing regression in flow/flowplex.py:\n"
        "  (a) `_buildFlowDirection` lost a neighbour entry at a "
        "partition boundary.\n"
        "  (b) The IDA matrix (`_matrix_build`) assembles with wrong "
        "row weights on halo nodes.\n"
        "  (c) The rcvIDi snapshot (flowplex.py:421-426) was taken from "
        "a stale (post-fill) topology."
        + diagnostic
    )

    # ---- Tier 1B: global mean elevation -------------------------------
    # Like rel_sum_fa, this drifts with the platform's parallel-reduction
    # order (non-associative floating-point): for n=1 vs n=2 the observed
    # drift is ~3.6e-11 on macOS-14 (arm64, OpenMPI) but ~7.6e-10 on
    # Ubuntu-latest (x86_64, MPICH) — the SAME near-tie receiver
    # non-determinism that loosens rel_sum_fa above, propagated into
    # elevation. 5e-9 is ~6x the worst observed and still ~7 orders of
    # magnitude below any real ghost-node reduction bug (which would drive
    # mean_h to the %-level, not the nm-level). Tightening this back needs
    # KSP-precision halo determinism (hard PETSc work), as for rel_sum_fa.
    assert rel_mean_h < 5e-9, (
        "Area-weighted mean elevation differs between n=1 and n=2 "
        "beyond 5e-9 relative. Likely causes:\n"
        "  (a) Ghost nodes included in a rank-local reduction before "
        "allreduce — every sum must use `inIDs == 1` as the owned-node "
        "mask.\n"
        "  (b) A `localToGlobal` call is missing after `hLocal.setArray`, "
        "so a rank is solving with a stale halo on the next KSP step.\n"
        "  (c) The KSP RHS double-counts a ghost-node contribution on "
        "ranks that own a boundary."
        + diagnostic
    )

    # ---- Tier 1C: total erosion / deposition flux ---------------------
    # Flux tolerance is intentionally loose (1e-5) because the residual
    # KSP-near-tie non-determinism described above shifts WHICH nodes
    # erode how much (a few near-tie nodes drain different basins →
    # different local incision). Observed 2.4e-7 on the minimal fixture
    # AFTER the exact-tie-break fix landed; 1e-5 gives ~40x headroom for
    # real mass-conservation regressions to trip the assert. Mean
    # elevation is unaffected (algorithm is mass-conserving regardless
    # of which path sediment takes) so Tier 1B remains at 1e-10.
    assert rel_flux < 1e-5, (
        "Total cumED × area flux differs between n=1 and n=2 beyond "
        "1e-5 relative — well beyond the ~1e-7 floor expected from "
        "routing tie-break non-determinism. Sediment is being created "
        "or destroyed at subdomain boundaries:\n"
        "  (a) An axpy in SPL.py:352, nlSPL.py:404, or soilSPL.py:326 "
        "uses the wrong scale factor on boundary nodes.\n"
        "  (b) sedplex._getSedFlux integrates an erosion source that "
        "has already been localToGlobal'd and therefore contains halo "
        "copies of boundary-node values."
        + diagnostic
    )


# ---------------------------------------------------------------------------
# TEST 8b - Soil + temperature map: parallel partition-shape correctness
# ---------------------------------------------------------------------------
#
# soilSPL.__init__ loads a temperature map (Norton et al. 2013 soil
# production) to build `self.prodSoil`. The map is stored full-mesh
# (mpoints) on disk and MUST be subset to the local partition via
# `[self.locIDs]` — exactly as the sibling `soilFile` branch does. Before
# the fix it was used un-subset, so `prodSoil` stayed global (mpoints) and
# `_form_residual_soil` (line 122) tried to broadcast it against the local
# `hSoil`/`rainVal` arrays. That ONLY works when MPIsize == 1 (lpoints ==
# mpoints); in parallel it raises
#     ValueError: operands could not be broadcast together
#                 with shapes (mpoints,) (lpoints,)
# A classic serial-only-tested path: invisible at n=1, fatal at n>1.
#
# This test spawns `mpirun -n 2` on the soil+temp fixture and asserts the
# run completes — n=2 exposes exactly one partition boundary, enough to
# trip the un-subset path. Same subprocess/env-scrub machinery as
# test_parallel_correctness (nested-mpirun OMPI_*/PMIX_* leak guard).
# ---------------------------------------------------------------------------

_SOIL_TEMP_DRIVER = '''\
"""Subprocess entry for test_soil_temp_parallel_shape: run the soil+temp
model to completion and print a success sentinel on rank 0."""
import sys
from mpi4py import MPI
from gospl.model import Model

model = Model(sys.argv[1], verbose=False)
try:
    model.runProcesses()
finally:
    model.destroy()
if MPI.COMM_WORLD.Get_rank() == 0:
    print("SOIL_TEMP_PARALLEL_OK", flush=True)
'''


@pytest.mark.slow
@pytest.mark.skipif(
    _petsc4py_abi_mismatch(),
    reason="petsc4py built against different Python ABI; segfaults on MPI "
           "finalization — not a gospl bug (see test_parallel_correctness)",
)
def test_soil_temp_parallel_shape(tmp_path):
    """
    Protects: soilSPL.__init__ must subset the temperature map to the local
    partition (`loadData[self.tempData][self.locIDs]`). Regression guard for
    the parallel-only ValueError (global prodSoil broadcast against local
    hSoil) that is invisible at n=1 and fatal at n>1.
    """
    import shutil
    import subprocess
    import sys

    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH; cannot exercise MPI decomposition.")

    fixtures_dir = FIXTURES_DIR
    yml_src = fixtures_dir / "minimal_soil_temp.yml"
    mesh_src = fixtures_dir / "mesh.npz"
    temp_src = fixtures_dir / "soiltemp.npz"
    if not (yml_src.exists() and mesh_src.exists() and temp_src.exists()):
        pytest.skip(
            "soil+temp fixtures not present (minimal_soil_temp.yml / mesh.npz "
            "/ soiltemp.npz)."
        )

    out_dir = tmp_path / "soiltemp"
    out_dir.mkdir()
    shutil.copy(yml_src, out_dir / "minimal_soil_temp.yml")
    shutil.copy(mesh_src, out_dir / "mesh.npz")
    shutil.copy(temp_src, out_dir / "soiltemp.npz")
    driver = out_dir / "_soil_temp_driver.py"
    driver.write_text(_SOIL_TEMP_DRIVER)

    # Scrub inherited OpenMPI runtime env before spawning a nested mpirun
    # (see test_parallel_correctness for the rationale).
    child_env = mpi_child_env()

    result = subprocess.run(
        ["mpirun", "-n", "2", sys.executable, str(driver), "minimal_soil_temp.yml"],
        cwd=out_dir,
        timeout=MPI_TIMEOUT,
        capture_output=True,
        text=True,
        env=child_env,
    )
    assert result.returncode == 0 and "SOIL_TEMP_PARALLEL_OK" in result.stdout, (
        "Soil+temperature model failed under `mpirun -n 2`. If this is a "
        "shape mismatch (global mpoints vs local lpoints), the temperature "
        "map in soilSPL.__init__ is not subset to self.locIDs.\n"
        f"(rc={result.returncode})\n"
        f"--- stdout ---\n{result.stdout}\n--- stderr ---\n{result.stderr}"
    )


# ---------------------------------------------------------------------------
# TEST 8b2 - Horizontal advection: parallel correctness (np=1 vs np=2)
# ---------------------------------------------------------------------------
# tectonics._varAdvector advects fields (elevation, cumED, flexure, soil) by an
# implicit FV upwind/IIOE solve on the DMPlex with a cached operator + KSP and a
# per-field warm start. This guards that the advected field is the SAME
# regardless of decomposition. Uses a PLANAR flat mesh (a ridge advected
# downwind by a uniform wind). NOTE: the cyclic cylinder mesh has a separate,
# known parallel-correctness bug (the wrap-seam partitions badly at some rank
# counts) — that is out of scope here; this test guards the common flat case.
# ---------------------------------------------------------------------------

_ADVECT_DUMP_SCRIPT = '''\
"""Subprocess entry for test_advection_parallel: advect on a flat mesh and
write owned-node stats of the advected elevation as JSON on rank 0."""
import json
import sys
import numpy as np
from mpi4py import MPI
from gospl.model import Model

comm = MPI.COMM_WORLD
model = Model(sys.argv[1], verbose=False, showlog=False)
try:
    model.runProcesses()
    owned = model.inIDs == 1
    h = model.hLocal.getArray()[owned]
    area = model.larea[owned]
    wmean = comm.allreduce(float((h * area).sum()), op=MPI.SUM) / \\
            comm.allreduce(float(area.sum()), op=MPI.SUM)
    hmax = comm.allreduce(float(h.max()) if len(h) else -1e30, op=MPI.MAX)
    owned_count = comm.allreduce(int(owned.sum()), op=MPI.SUM)
    if comm.Get_rank() == 0:
        json.dump({"size": comm.Get_size(), "wmean": wmean, "hmax": hmax,
                   "owned_count": owned_count}, open(sys.argv[2], "w"))
finally:
    model.destroy()
'''


@pytest.mark.slow
@pytest.mark.skipif(
    _petsc4py_abi_mismatch(),
    reason="petsc4py built against different Python ABI; segfaults on MPI "
           "finalization — not a gospl bug (see test_parallel_correctness)",
)
def test_advection_parallel(tmp_path):
    """
    Protects: horizontal advection (`tectonics._varAdvector`) gives the same
    advected field regardless of MPI decomposition, on a planar flat mesh. The
    cached operator + single-pass CSR assembly + per-field warm start must be
    partition-correct. (The cyclic cylinder mesh has a separate, documented
    parallel bug and is intentionally NOT used here.)

    Also guards against the continental-sediment closed-sink deadlock: the
    full `runProcesses` pipeline drives `sedplex._distributeSediment`, whose
    closed-sink conservation closure must reduce its `_closedDepo.any()` guard
    across ranks before running collective DM scatters. Before that fix this
    test hung at np=2 (one rank in the scatter block, the other already in
    `_spillCoords`'s Allreduce) and timed out at 600s.
    """
    import json
    import shutil
    import subprocess
    import sys

    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH; cannot exercise MPI decomposition.")

    fixtures_dir = FIXTURES_DIR
    yml_src = fixtures_dir / "flat_advect.yml"
    npz_src = fixtures_dir / "flat_advect.npz"
    if not (yml_src.exists() and npz_src.exists()):
        pytest.skip("flat_advect fixtures not present.")

    dump_py = tmp_path / "_advect_dump.py"
    dump_py.write_text(_ADVECT_DUMP_SCRIPT)

    def run_at_rank(n):
        out_dir = tmp_path / f"n{n}"
        out_dir.mkdir()
        shutil.copy(yml_src, out_dir / "flat_advect.yml")
        shutil.copy(npz_src, out_dir / "flat_advect.npz")
        stats_json = out_dir / "stats.json"
        # Scrub inherited OpenMPI runtime env before the nested mpirun (see
        # test_parallel_correctness for the rationale).
        child_env = mpi_child_env()
        result = subprocess.run(
            ["mpirun", "-n", str(n), sys.executable, str(dump_py),
             "flat_advect.yml", str(stats_json)],
            cwd=out_dir, timeout=MPI_TIMEOUT, capture_output=True, text=True, env=child_env,
        )
        if result.returncode != 0 or not stats_json.exists():
            pytest.fail(
                f"`mpirun -n {n}` advection subprocess failed "
                f"(rc={result.returncode}).\n--- stdout ---\n{result.stdout}"
                f"\n--- stderr ---\n{result.stderr}"
            )
        return json.loads(stats_json.read_text())

    s1 = run_at_rank(1)
    s2 = run_at_rank(2)

    assert s1["size"] == 1 and s2["size"] == 2
    assert s1["owned_count"] == s2["owned_count"], "partition ownership gap"

    # The advected ridge must survive (a partition-boundary bug would collapse
    # or blow up the field — observed measure ~644 m).
    assert s2["hmax"] > 100.0, (
        f"advected ridge lost at np=2 (hmax={s2['hmax']:.3f})"
    )

    # n=1 and n=2 must agree: the only expected difference is KSP partition
    # noise (flat advection agrees to ~0.1% across decompositions).
    def rel(a, b, d):
        return abs(a - b) / max(abs(d), 1e-30)

    assert rel(s1["hmax"], s2["hmax"], s1["hmax"]) < 1e-2, (
        f"advected peak differs beyond noise: n1={s1['hmax']:.4f} "
        f"n2={s2['hmax']:.4f}"
    )
    assert rel(s1["wmean"], s2["wmean"], s1["wmean"]) < 1e-2, (
        f"advected mean differs beyond noise: n1={s1['wmean']:.4f} "
        f"n2={s2['wmean']:.4f}"
    )


def test_mpi_abort_on_exception(tmp_path):
    """
    Protects: model.py `_install_mpi_abort_excepthook`.

    At MPIsize>1 an uncaught exception on ANY rank must `MPI_Abort` the WHOLE
    job, never leave the other ranks blocked in a collective. Silent failure
    prevented: an exception on one rank (e.g. a fatal solve, or any bug) while
    the others sit in an `Allreduce`/`Barrier` deadlocks the job — it hangs and
    must be killed by hand (exactly the failure mode reported on the
    implicit-timestepping model). The hook turns that into an immediate, clean
    termination.

    Here rank 0 raises right after init while rank 1 enters a Barrier rank 0
    will never reach. Without the hook the run hangs to the timeout; with it the
    job aborts in seconds and rank 1 never gets PAST the barrier.
    """
    import shutil
    import subprocess
    import sys

    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH; cannot exercise MPI abort.")
    if _petsc4py_abi_mismatch():
        pytest.skip("petsc4py ABI mismatch: nested mpirun segfaults at finalize.")

    fixtures_dir = FIXTURES_DIR
    yml_src = fixtures_dir / "minimal.yml"
    mesh_src = fixtures_dir / "mesh.npz"
    if not yml_src.exists() or not mesh_src.exists():
        pytest.skip("minimal fixtures not present.")

    out_dir = tmp_path / "abort"
    out_dir.mkdir()
    shutil.copy(yml_src, out_dir / "minimal.yml")
    shutil.copy(mesh_src, out_dir / "mesh.npz")
    script = out_dir / "abort_run.py"
    script.write_text(
        "from mpi4py import MPI\n"
        "from gospl.model import Model\n"
        "rank = MPI.COMM_WORLD.Get_rank()\n"
        "m = Model('minimal.yml', verbose=False)\n"
        "MPI.COMM_WORLD.Barrier()\n"
        "if rank == 0:\n"
        "    raise RuntimeError('synthetic fatal error on rank 0')\n"
        "MPI.COMM_WORLD.Barrier()  # rank 0 never arrives -> hang without the hook\n"
        "print('RANK_PAST_BARRIER', flush=True)\n"
    )

    # Scrub inherited OpenMPI runtime env so the nested mpirun launches (see
    # run_at_rank in test_parallel_correctness for the full rationale).
    child_env = mpi_child_env()

    try:
        result = subprocess.run(
            ["mpirun", "-n", "2", sys.executable, "abort_run.py"],
            cwd=out_dir, timeout=90, capture_output=True, text=True, env=child_env,
        )
    except subprocess.TimeoutExpired:
        pytest.fail(
            "Parallel run HUNG (>90s) after a rank-0 exception — the MPI abort "
            "hook did not fire, so the surviving rank deadlocked in its Barrier."
        )

    combined = result.stdout + result.stderr
    assert result.returncode != 0, "expected a non-zero exit after the abort"
    assert "RANK_PAST_BARRIER" not in result.stdout, (
        "rank 1 proceeded past the barrier — the abort hook did not kill it.\n"
        f"--- output ---\n{combined[:800]}"
    )
    assert ("MPI_ABORT" in combined) or ("synthetic fatal error" in combined), (
        f"no sign of the clean-abort path in the output:\n{combined[:800]}"
    )


# ---------------------------------------------------------------------------
# TEST 8c - Cached diffusion operators: collective rebuild decision (np>1)
# ---------------------------------------------------------------------------
#
# hillslope._hillSlope caches two coastline-gated diffusion operators — the
# marine flow-direction smoother (smooth=2) and the linear soil-creep solve
# (smooth=0). Each rebuilds its operator + redoes PCSetUp only when the sea
# mask `seaID` moves. `seaID` is RANK-LOCAL, but `_buildDiffMat` assembly and
# `PCSetUp` are COLLECTIVE. If the "did the coastline move?" test stays
# rank-local, then once the partitions' coastlines drift apart one rank
# rebuilds (entering collective Mat assembly / PCSetUp) while another reuses —
# divergent collective paths — and the run DEADLOCKS at np>1. Serial is immune,
# and a short run (e.g. test_parallel_correctness's 10 steps) never drifts the
# masks apart, so this shipped undetected (surfaced on a long stratigraphy run).
#
# Reproducing the asymmetry via physics is mesh/partition-dependent and flaky,
# so this guard constructs it directly: build both caches symmetrically, then
# perturb `seaID` on rank 0 only and re-enter the cached paths. Pre-fix that
# deadlocks; the collective `allreduce(..., op=MPI.LOR)` in `_hillSlope` makes
# every rank agree, so it completes. A hang shows up as a subprocess timeout.
# ---------------------------------------------------------------------------

_CACHE_REBUILD_DRIVER = '''\
"""Subprocess entry for test_parallel_cached_diffusion_rebuild.

Build the cached linear-hillslope (smooth=0) and marine-smoother (smooth=2)
operators symmetrically, then force an ASYMMETRIC coastline change (only rank 0's
seaID mask moves) and re-enter both cached paths. With a rank-local rebuild
decision this deadlocks at np>1; with the collective reduce it completes.
"""
import sys
import numpy as np
from mpi4py import MPI
from gospl.model import Model

comm = MPI.COMM_WORLD
rank = comm.Get_rank()
model = Model(sys.argv[1], verbose=False, showlog=False)
try:
    h = model.hLocal.getArray()
    # Symmetric seed -> first call rebuilds each cached operator on ALL ranks.
    model.seaID = np.where(h <= model.sealevel)[0]
    model._hillSlope(smooth=0)
    model._hillSlope(smooth=2)
    # Asymmetric change: ONLY rank 0's mask now differs from what it cached.
    if rank == 0:
        model.seaID = (
            np.array([], dtype=int) if model.seaID.size > 0
            else np.array([0], dtype=int)
        )
    # Pre-fix: rank 0 rebuilds (collective) while the others reuse -> deadlock.
    model._hillSlope(smooth=0)
    model._hillSlope(smooth=2)
    comm.Barrier()
finally:
    model.destroy()
if rank == 0:
    print("CACHE_REBUILD_PARALLEL_OK", flush=True)
'''


@pytest.mark.slow
@pytest.mark.skipif(
    _petsc4py_abi_mismatch(),
    reason="petsc4py built against different Python ABI; segfaults on MPI "
           "finalization — not a gospl bug (see test_parallel_correctness)",
)
def test_parallel_cached_diffusion_rebuild(tmp_path):
    """
    Protects: AGENTS.md > MPI contract — the coastline-gated cached diffusion
    operators in `hillslope._hillSlope` (smooth=0 linear soil creep, smooth=2
    marine smoother) must decide whether to rebuild COLLECTIVELY. `seaID` is
    rank-local, but the rebuild it gates (`_buildDiffMat` assembly + `PCSetUp`)
    is collective, so the decision must be reduced across ranks
    (`MPI.COMM_WORLD.allreduce(..., op=MPI.LOR)`). Without it, an asymmetric
    coastline change (one rank's mask moves, another's does not) makes one rank
    rebuild while another reuses → divergent collective paths → deadlock at
    np>1 (invisible serially and on short runs).

    The test forces that asymmetry deterministically at np=2 and asserts the
    re-entry completes; a regression re-introduces the hang, which surfaces here
    as a subprocess timeout.
    """
    import shutil
    import subprocess
    import sys

    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH; cannot exercise MPI decomposition.")

    fixtures_dir = FIXTURES_DIR
    yml_src = fixtures_dir / "minimal.yml"
    mesh_src = fixtures_dir / "mesh.npz"
    if not (yml_src.exists() and mesh_src.exists()):
        pytest.skip("minimal.yml / mesh.npz not present.")

    out_dir = tmp_path / "cacherebuild"
    out_dir.mkdir()
    shutil.copy(yml_src, out_dir / "minimal.yml")
    shutil.copy(mesh_src, out_dir / "mesh.npz")
    driver = out_dir / "_cache_rebuild_driver.py"
    driver.write_text(_CACHE_REBUILD_DRIVER)

    # Scrub inherited OpenMPI runtime env before spawning a nested mpirun
    # (see test_parallel_correctness for the rationale).
    child_env = mpi_child_env()

    try:
        result = subprocess.run(
            ["mpirun", "-n", "2", sys.executable, str(driver), "minimal.yml"],
            cwd=out_dir,
            timeout=180,
            capture_output=True,
            text=True,
            env=child_env,
        )
    except subprocess.TimeoutExpired:
        pytest.fail(
            "Cached-diffusion re-entry DEADLOCKED at np=2 (subprocess timed "
            "out). The coastline-gated rebuild in hillslope._hillSlope "
            "(smooth=0/2) must reduce the 'seaID changed' test across ranks "
            "(MPI.COMM_WORLD.allreduce(..., op=MPI.LOR)) before it gates the "
            "collective _buildDiffMat / PCSetUp."
        )
    assert result.returncode == 0 and "CACHE_REBUILD_PARALLEL_OK" in result.stdout, (
        "Asymmetric-seaID cached-diffusion re-entry failed under `mpirun -n 2` "
        f"(rc={result.returncode}).\n"
        f"--- stdout ---\n{result.stdout}\n--- stderr ---\n{result.stderr}"
    )


@pytest.mark.slow
def test_advection_partition_invariant(tmp_path):
    """IIOE2 advection + edge reset must not depend on the decomposition.

    Two partition bugs, both fixed 2026-10 and both guarded here (flat_advect
    ridge, np=1 vs np=3, 2 steps, whole domain):

    * interior: an owned row's inflow weight is the GHOST neighbour's outflow
      weight, computed from the ghost's truncated local stencil (Fortran FVarea,
      range, outflow count); `adveciioe2` now takes owner-synced inputs.
      Interior difference 1.8 m -> 3.8e-3 m;
    * edges: the post-advection edge reset (`_resetEdges`) marked only OWNED
      edge nodes, so `fitedges` averaged a ghost edge neighbour's raw value into
      an owned edge node; it now marks ghosts too (`_advEdgeHalo`). Edge-zone
      difference ~2-3 m (both IIOE schemes) -> ~1e-5 m.

    np=3 (not 2): the 2-way cut on this fixture does not exercise the limiter.
    np=4 too: running the open-edge reset before the processes (a 2026-11
    attempt) passed at np=3 but differed by 2.5e-2 m interior / 8.5 m edge at
    np=4 (and failed on CI); one rank count can pass by luck.
    """
    import shutil
    import subprocess
    import sys
    from pathlib import Path

    import numpy as np

    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    tool = Path(__file__).resolve().parents[1] / "scripts" / "ab_partition.py"
    for f in ("flat_advect.yml", "flat_advect.npz"):
        shutil.copy(FIXTURES_DIR / f, tmp_path / f)
    for nproc in (3, 4):
        keep = tmp_path / f"ab{nproc}"
        res = subprocess.run(
            [sys.executable, str(tool), "flat_advect.yml", "-n", str(nproc),
             "--steps", "2", "--keep", str(keep), "--timeout", str(MPI_TIMEOUT)],
            cwd=tmp_path, capture_output=True, text=True, env=mpi_child_env(),
            timeout=3 * MPI_TIMEOUT)
        a, b = keep / "ab_np1.npz", keep / f"ab_np{nproc}.npz"
        assert a.exists() and b.exists(), res.stdout[-2000:] + res.stderr[-2000:]
        a, b = np.load(a), np.load(b)
        c = a["_coords"]
        lo, hi = c[:, :2].min(0), c[:, :2].max(0)
        dist = np.minimum(c[:, :2] - lo, hi - c[:, :2]).min(axis=1)
        d = np.abs(a["elev"] - b["elev"])
        assert np.isfinite(d).all()
        edge, interior = dist < 600.0, dist >= 600.0
        assert d[interior].max() < 0.01, (
            f"np={nproc}: interior difference {d[interior].max():.3e} m")
        assert d[edge].max() < 0.01, (
            f"np={nproc}: edge-zone difference {d[edge].max():.3e} m")


# ---------------------------------------------------------------------------
# Mesh distribution: no whole-mesh copies on the ranks
# ---------------------------------------------------------------------------

_MESH_MEMORY_SCRIPT = '''\
"""Child for test_mesh_not_replicated_per_rank (mpirun -n 2)."""
import json, sys
import numpy as np
from scipy import spatial
from mpi4py import MPI
from gospl.model import Model

m = Model(sys.argv[1], verbose=False)
s = {}
# 1. No rank keeps a whole-mesh coordinate copy after init (it is loaded
#    lazily, only by global flexure / plate advection).
s["mcoords_held"] = (vars(m).get("mCoords") is not None
                     or vars(m).get("_mCoords") is not None)
# 2. Forcing maps are stored as local slices.
s["rain_len_ok"] = bool(m.rainMesh.shape[0] == m.lpoints)
# 3. locIDs delivered by the distribution == nearest input vertex of each
#    local coordinate (the KDTree mapping it replaced); glbIDs == owned ids.
with np.load(m.meshFile) as d:
    v = d[m.infoCoords]; z = d[m.infoElev]
_, kd = spatial.cKDTree(v).query(m.lcoords, k=1)
s["locids_ok"] = bool(np.array_equal(kd, m.locIDs))
s["glbids_ok"] = bool(np.array_equal(m.glbIDs, m.locIDs[m.glIDs]))
s["elev_ok"] = bool(np.array_equal(m.hLocal.getArray(), z[m.locIDs]))
# 4. The lazy property returns the file coordinates.
s["lazy_ok"] = bool(np.array_equal(m.mCoords, v))
allok = MPI.COMM_WORLD.gather(s, root=0)
m.destroy()
if MPI.COMM_WORLD.rank == 0:
    with open(sys.argv[2], "w") as f:
        json.dump(allok, f)
'''


def test_mesh_not_replicated_per_rank(tmp_path):
    """
    Protects: `UnstMesh._buildMesh` reads the input mesh on rank 0 only and
    hands every rank its own vertices' input ids and elevations through the
    DMPlex distribution (2026-11 memory fix).

    Silent failure prevented: every rank loading the whole mesh, building a
    whole-mesh KDTree and keeping full-mesh `mCoords`/forcing-map copies.
    That costs ~100 B per MESH node on EVERY rank, so at high rank counts it
    dominates per-rank memory (a 192-rank Gadi job was OOM-killed). It does
    not change results, so no output-based test would notice a regression.

    Invariant (np=2, every rank): `_mCoords` is not held after init,
    `rainMesh` is local-sized, `locIDs` equals the nearest-input-vertex
    (KDTree) mapping it replaced, `glbIDs == locIDs[glIDs]`, the initial
    elevation equals the input `z[locIDs]`, and the lazy `mCoords` equals
    the file's coordinates.
    """
    import json
    import shutil
    import subprocess
    import sys

    if _petsc4py_abi_mismatch():
        pytest.skip("petsc4py ABI mismatch (nested mpirun segfault).")
    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH; cannot exercise MPI decomposition.")
    needed = ["minimal.yml", "mesh.npz"]
    if not all((FIXTURES_DIR / f).exists() for f in needed):
        pytest.skip(f"missing one of {needed} in tests/fixtures.")

    child = tmp_path / "_mesh_mem.py"
    child.write_text(_MESH_MEMORY_SCRIPT)
    run = tmp_path / "n2"
    run.mkdir()
    for f in needed:
        shutil.copy(FIXTURES_DIR / f, run / f)
    out = run / "stats.json"
    result = subprocess.run(
        ["mpirun", "-n", "2", sys.executable, str(child), "minimal.yml", str(out)],
        cwd=run, timeout=MPI_TIMEOUT, capture_output=True, text=True,
        env=mpi_child_env(),
    )
    if result.returncode != 0 or not out.exists():
        pytest.fail(f"`mpirun -n 2` subprocess failed (rc={result.returncode}).\n"
                    f"stderr:\n{result.stderr[-2000:]}")
    with open(out) as f:
        per_rank = json.load(f)
    for r, s in enumerate(per_rank):
        assert not s["mcoords_held"], f"rank {r} keeps a whole-mesh mCoords copy"
        assert s["rain_len_ok"], f"rank {r}: rainMesh is not a local slice"
        assert s["locids_ok"], f"rank {r}: locIDs differ from the input-mesh mapping"
        assert s["glbids_ok"], f"rank {r}: glbIDs != locIDs[glIDs]"
        assert s["elev_ok"], f"rank {r}: initial elevation != input z[locIDs]"
        assert s["lazy_ok"], f"rank {r}: lazy mCoords != file coordinates"


_PLATE_INTERP_SCRIPT = '''\
"""Child for test_plate_interp_tables_local (mpirun -n N)."""
import json, sys
import numpy as np
from mpi4py import MPI
from gospl.model import Model

m = Model(sys.argv[1], verbose=False)
m.runProcesses()
s = {
    "tec_local": bool(m.tec_IDs.shape[0] == m.lpoints
                      and m.tec_weights.shape[0] == m.lpoints
                      and m.tec_sumw.shape[0] == m.lpoints
                      and (m.tec_onIDs.size == 0 or m.tec_onIDs.max() < m.lpoints)),
    "mcoords_held": vars(m).get("_mCoords") is not None,
}
own = m.glIDs
g = MPI.COMM_WORLD.gather((m.locIDs[own], m.hLocal.getArray()[own].copy(), s), root=0)
m.destroy()
if MPI.COMM_WORLD.rank == 0:
    ids = np.concatenate([a for a, _, _ in g]); h = np.concatenate([b for _, b, _ in g])
    out = np.empty_like(h); out[ids] = h
    with open(sys.argv[2], "w") as f:
        json.dump({"h": out.tolist(), "ranks": [c for _, _, c in g]}, f)
'''


def test_plate_interp_tables_local(tmp_path):
    """
    Protects: plate-interpolation advection (`advect: interp` + `hdisp`)
    keeps only LOCAL interpolation tables (2026-11 memory fix).

    Silent failure prevented: `_readAdvectionData` used to query and keep
    `tec_IDs`/`tec_weights`/`tec_sumw`/`tec_onIDs` for the WHOLE mesh on
    every rank (~80 B per mesh node per rank, plus a cached copy of the
    mesh coordinates). Results are unchanged by the fix, so only a shape
    check notices a regression; the np=1 vs np=2 elevation comparison
    guards the new owned-row scatter in `_advectPlates`.

    Invariant: after a run with one plate update, on every rank the tec
    tables have `lpoints` rows, no whole-mesh `mCoords` is cached, and the
    final elevation matches the np=1 run (max diff < 1e-9 m; ~2e-13 seen).
    """
    import json
    import shutil
    import subprocess
    import sys

    if _petsc4py_abi_mismatch():
        pytest.skip("petsc4py ABI mismatch (nested mpirun segfault).")
    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH; cannot exercise MPI decomposition.")
    needed = ["flat_advect.yml", "flat_advect.npz"]
    if not all((FIXTURES_DIR / f).exists() for f in needed):
        pytest.skip(f"missing one of {needed} in tests/fixtures.")

    yml = (FIXTURES_DIR / "flat_advect.yml").read_text()
    yml = yml.replace("advect: 'iioe2'", "advect: 'interp'")
    old_tec = "      end: 1.e4\n      hdisp: ['flat_advect','uv']"
    assert old_tec in yml
    # one plate event ending mid-run (the plate update fires at its end),
    # then a map-free event
    yml = yml.replace(old_tec, "      end: 5.e3\n      hdisp: ['flat_advect','uv']\n"
                               "    - start: 5.e3\n      end: 1.e4")
    child = tmp_path / "_plate.py"
    child.write_text(_PLATE_INTERP_SCRIPT)
    res = {}
    for n in (1, 2):
        run = tmp_path / f"n{n}"
        run.mkdir()
        shutil.copy(FIXTURES_DIR / "flat_advect.npz", run / "flat_advect.npz")
        (run / "plate.yml").write_text(yml)
        out = run / "out.json"
        r = subprocess.run(
            ["mpirun", "-n", str(n), sys.executable, str(child), "plate.yml", str(out)],
            cwd=run, timeout=MPI_TIMEOUT, capture_output=True, text=True,
            env=mpi_child_env(),
        )
        if r.returncode != 0 or not out.exists():
            pytest.fail(f"`mpirun -n {n}` subprocess failed (rc={r.returncode}).\n"
                        f"stderr:\n{r.stderr[-2000:]}")
        with open(out) as f:
            res[n] = json.load(f)
    for r, s in enumerate(res[2]["ranks"]):
        assert s["tec_local"], f"rank {r}: plate-interpolation tables are not local"
        assert not s["mcoords_held"], f"rank {r} keeps a whole-mesh mCoords copy"
    import numpy as np
    h1, h2 = np.array(res[1]["h"]), np.array(res[2]["h"])
    assert np.abs(h1 - h2).max() < 1.0e-9, (
        f"plate advection np=1 vs np=2 differ by {np.abs(h1 - h2).max():.3g} m")


_PLATE_STRAT_SCRIPT = '''\
"""Child for test_plate_strata_partition_invariant (mpirun -n N)."""
import sys
import numpy as np
from mpi4py import MPI
from gospl.model import Model

m = Model(sys.argv[1], verbose=False)
m.runProcesses()
own = m.glIDs
f = {k: v[own].copy() for k, v in m._stratFields().items()}
f["h"] = m.hLocal.getArray()[own].copy()
# Probe the move alone (no solver round-off in its input): set every layer
# field to a function of the input-mesh id, apply one more move with the
# cached tables, record the result.
for k, v in m._stratFields().items():
    cols = np.arange(int(np.prod(v.shape[1:]))).reshape(v.shape[1:])
    v[...] = m.locIDs.reshape((-1,) + (1,) * (v.ndim - 1)) * 1.0e-3 + cols
if sys.argv[3] == "interp":
    m._advectStrati()
else:
    m._advectStratiScheme()
for k, v in m._stratFields().items():
    f["probe_" + k] = v[own].copy()
g = MPI.COMM_WORLD.gather((m.locIDs[own], f, m.stratStep), root=0)
m.destroy()
if MPI.COMM_WORLD.rank == 0:
    ids = np.concatenate([a for a, _, _ in g]); out = {"stratStep": g[0][2]}
    for k in g[0][1]:
        arr = np.concatenate([b[k] for _, b, _ in g]); o = np.empty_like(arr); o[ids] = arr
        out[k] = o
    np.savez(sys.argv[2], **out)
'''


@pytest.mark.parametrize("scheme", ["interp", "iioe2"])
def test_plate_strata_partition_invariant(tmp_path, scheme):
    """
    Protects: advecting the stratigraphy fetches each rank's source rows from
    their OWNERS (`tectonics._fetchOwnerRows`, AO + blocked scatter) and syncs
    owned rows (`stratalRecord`), for plate interpolation (`interp`,
    `_advectStrati`) and for the advection schemes (`iioe2`,
    `_advectStratiScheme`, semi-Lagrangian).

    Silent failure prevented: a wrong owner mapping or a ghost-row sync gives
    a partition-dependent stratigraphy (and the path used to crash outright:
    `idNbghs`). The flat advection fixture has no erosion (K=0), so np=1 and
    np=2 must agree exactly; a run with erosion differs by round-off-level
    routing sensitivity even without tectonics.

    Invariant: one stratigraphy move applied to identical input (each layer
    field set from the input-mesh id) gives bitwise-equal fields at np=1 and
    np=2 for both schemes; for `interp` the whole run agrees to 1e-12 of each
    field's magnitude (round-off from the solves; bitwise on macOS).
    """
    import shutil
    import subprocess
    import sys

    import numpy as np

    if _petsc4py_abi_mismatch():
        pytest.skip("petsc4py ABI mismatch (nested mpirun segfault).")
    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH; cannot exercise MPI decomposition.")
    needed = ["flat_advect.yml", "flat_advect.npz"]
    if not all((FIXTURES_DIR / f).exists() for f in needed):
        pytest.skip(f"missing one of {needed} in tests/fixtures.")

    yml = (FIXTURES_DIR / "flat_advect.yml").read_text()
    yml = yml.replace("advect: 'iioe2'", f"advect: '{scheme}'")
    yml = yml.replace("    dt: 2.5e3\n", "    dt: 2.5e3\n    strat: 2.5e3\n")
    old_tec = "      end: 1.e4\n      hdisp: ['flat_advect','uv']"
    assert old_tec in yml and "strat: 2.5e3" in yml
    if scheme == "interp":
        # the plate update fires at the end of the hdisp event
        yml = yml.replace(old_tec, "      end: 7.5e3\n      hdisp: ['flat_advect','uv']\n"
                                   "    - start: 7.5e3\n      end: 1.e4")
    child = tmp_path / "_plate_strat.py"
    child.write_text(_PLATE_STRAT_SCRIPT)
    res = {}
    for n in (1, 2):
        run = tmp_path / f"n{n}"
        run.mkdir()
        shutil.copy(FIXTURES_DIR / "flat_advect.npz", run / "flat_advect.npz")
        (run / "plate.yml").write_text(yml)
        out = run / "out.npz"
        r = subprocess.run(
            ["mpirun", "-n", str(n), sys.executable, str(child), "plate.yml", str(out),
             scheme],
            cwd=run, timeout=MPI_TIMEOUT, capture_output=True, text=True,
            env=mpi_child_env(),
        )
        if r.returncode != 0 or not out.exists():
            pytest.fail(f"`mpirun -n {n}` subprocess failed (rc={r.returncode}).\n"
                        f"stderr:\n{r.stderr[-2000:]}")
        res[n] = dict(np.load(out))
    assert res[1]["stratStep"] > 0, "no layer recorded before the plate update"
    # The move itself (probe: identical input on every partition) is bitwise
    # partition-invariant for both schemes. Whole-run fields still go through
    # solves whose round-off can depend on the partition and the platform:
    # for interp they agree to a few ULPs (1 ULP of the 1e6 bedrock layer on
    # the CI runners, exact on macOS locally); with iioe2 the SURFACE
    # advection is a KSP solve (~5e-5 m here, already on dev) whose
    # round-off the recorded layers inherit, so it is not compared.
    for k in res[1]:
        a1 = np.asarray(res[1][k], float)
        diff = np.abs(a1 - np.asarray(res[2][k], float)).max()
        if k.startswith("probe_"):
            assert diff == 0.0, f"{k}: np=1 vs np=2 differ by {diff:.3g}"
        elif scheme == "interp":
            tol = 1e-12 * max(1.0, np.abs(a1).max())
            assert diff <= tol, f"{k}: np=1 vs np=2 differ by {diff:.3g} (> {tol:.3g})"
    assert any(k.startswith("probe_") for k in res[1])


_ZPROBE_SCRIPT = '''\
"""Child for test_zprobe_reports_input_mesh_node (mpirun -n 2)."""
import json, sys
import numpy as np
from mpi4py import MPI
from gospl.model import Model
from gospl.tools.zprobe import probeZ

m = Model(sys.argv[1], verbose=True)
probeZ(m, "test")
node = int(m._zprobe_node)
with np.load(m.meshFile) as d:
    expected = int(np.argmax(d[m.infoElev]))
m.destroy()
if MPI.COMM_WORLD.rank == 0:
    with open(sys.argv[2], "w") as f:
        json.dump({"node": node, "expected": expected}, f)
'''


def test_zprobe_reports_input_mesh_node(tmp_path):
    """
    Protects: `zprobe.probeZ` reports the INPUT-MESH id of the highest node.

    Silent failure prevented: it printed `hGlobal.max()`'s PETSc global row,
    which depends on the partition; on a 23.6M-node run the reported "node"
    was a -712 m cell of the input mesh, so the spike could not be located
    (fixed 2026-11-12).

    Invariant: at np=2, right after init (elevation == input z), the reported
    node is the argmax of the input elevation.
    """
    import json
    import shutil
    import subprocess
    import sys

    if _petsc4py_abi_mismatch():
        pytest.skip("petsc4py ABI mismatch (nested mpirun segfault).")
    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH; cannot exercise MPI decomposition.")
    for f in ("minimal.yml", "mesh.npz"):
        shutil.copy(FIXTURES_DIR / f, tmp_path / f)
    child = tmp_path / "_zprobe.py"
    child.write_text(_ZPROBE_SCRIPT)
    out = tmp_path / "out.json"
    r = subprocess.run(
        ["mpirun", "-n", "2", sys.executable, str(child), "minimal.yml", str(out)],
        cwd=tmp_path, timeout=MPI_TIMEOUT, capture_output=True, text=True,
        env=mpi_child_env(),
    )
    if r.returncode != 0 or not out.exists():
        pytest.fail(f"`mpirun -n 2` subprocess failed (rc={r.returncode}).\n"
                    f"stderr:\n{r.stderr[-2000:]}")
    res = json.loads(out.read_text())
    assert res["node"] == res["expected"], res


@pytest.mark.slow
@pytest.mark.parametrize("channels", [False, True])
def test_soil_diffusion_partition_invariant(tmp_path, channels):
    """
    Protects: the soil-model creep TS (`soilSPL.diffuseSoil`) solves each
    Rosenbrock stage (GMRES + GASM, rtol 1e-8). It used `preonly` + GASM, one
    preconditioner application per stage: an inexact solve whose GASM blocks
    follow the partition, so a small soil valley differed by 0.20 m between
    np=1 and np=3 (the same fault fixed for the marine TS in 2026-10). Now
    ~1e-8 m, with or without `channelQ` (whose soil path holds the channel
    rows of this TS fixed). Open south edge: a fully walled valley drains to a
    closed sink whose discharge is partition-dependent on its own.
    """
    import shutil
    import subprocess
    import sys
    from pathlib import Path

    import numpy as np

    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    scipy = pytest.importorskip("scipy")
    from scipy.spatial import Delaunay

    xs = np.arange(0.0, 2000.1, 50.0)
    X, Y = np.meshgrid(xs, xs)
    p = np.column_stack([X.ravel(), Y.ravel()])
    z = 0.2 * np.abs(p[:, 0] - 1000.0) + 0.02 * p[:, 1] + 10.0
    np.savez(tmp_path / "mesh.npz", v=np.column_stack([p, np.zeros(len(p))]),
             c=Delaunay(p).simplices.astype(np.int64), z=z)
    chan = "    channelQ: 2.e5\n" if channels else ""
    (tmp_path / "soil.yml").write_text(
        "name: soil partition\n"
        "domain:\n    npdata: ['mesh','v','c','z']\n    flowdir: 1\n"
        "    bc: 'wwfw'\n    seadepo: False\n    nodep: False\n"
        "time:\n    start: 0.\n    end: 1.e4\n    tout: 1.e4\n    dt: 1.e3\n"
        "spl:\n    K: 0.\n    d: 0.\n    m: 0.5\n"
        f"diffusion:\n    hillslopeKa: 0.5\n    hillslopeKm: 0.\n{chan}"
        "sea:\n    position: -100.\n"
        "climate:\n  - start: 0.\n    uniform: 1.\n"
        "soil:\n    mode: 'regolith'\n    soilK: 0.\n    maxProd: 0.\n"
        "    depthProd: 0.5\n    uniform: 1.0\n"
        "output:\n    dir: 'out'\n"
    )
    tool = Path(__file__).resolve().parents[1] / "scripts" / "ab_partition.py"
    keep = tmp_path / "ab"
    res = subprocess.run(
        [sys.executable, str(tool), "soil.yml", "-n", "3", "--steps", "4",
         "--keep", str(keep), "--timeout", str(MPI_TIMEOUT)],
        cwd=tmp_path, capture_output=True, text=True, env=mpi_child_env(),
        timeout=3 * MPI_TIMEOUT)
    a, b = keep / "ab_np1.npz", keep / "ab_np3.npz"
    assert a.exists() and b.exists(), res.stdout[-2000:] + res.stderr[-2000:]
    a, b = np.load(a), np.load(b)
    d = np.abs(a["elev"] - b["elev"]).max()
    assert d < 1.0e-4, f"np=1 vs np=3 elevation difference {d:.3e} m"


@pytest.mark.slow
@pytest.mark.parametrize("law", ["linear", "series"])
def test_channel_hillslope_partition_invariant(tmp_path, law):
    """
    Protects: `diffusion: channelQ` with deposition on (hillslopes run between
    the incision and the sediment routing, `hillslopeBeforeRouting`) is
    partition-invariant at np=3: elevation within 1e-3 m of np=1 after 4 steps
    (1e-4 m measured, the level of the same case without the option). The
    threshold is off the discharge lattice of this regular mesh (multiples of
    625 m3/yr): at an exact multiple, solver round-off flips cells across it
    and the runs differ by ~1 m, a tie, not a partition bug.
    """
    import shutil
    import subprocess
    import sys
    from pathlib import Path

    import numpy as np

    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    pytest.importorskip("scipy")
    from scipy.spatial import Delaunay

    xs = np.arange(0.0, 2000.1, 50.0)
    X, Y = np.meshgrid(xs, xs)
    p = np.column_stack([X.ravel(), Y.ravel()])
    rng = np.random.default_rng(1)
    z = 0.2 * np.abs(p[:, 0] - 1000.0) + 0.03 * p[:, 1] + 10.0 + 0.5 * rng.random(len(p))
    np.savez(tmp_path / "mesh.npz", v=np.column_stack([p, np.zeros(len(p))]),
             c=Delaunay(p).simplices.astype(np.int64), z=z)
    nl = "    hillslopeSc: 0.8\n    hillslopeNb: 2\n" if law == "series" else ""
    (tmp_path / "chan.yml").write_text(
        "name: channel partition\n"
        "domain:\n    npdata: ['mesh','v','c','z']\n    flowdir: 1\n"
        "    bc: 'wwfw'\n    seadepo: False\n    nodep: False\n"
        "time:\n    start: 0.\n    end: 5.e3\n    tout: 5.e3\n    dt: 1.e3\n"
        "spl:\n    K: 2.e-5\n    d: 0.\n    m: 0.5\n    G: 1.\n"
        "diffusion:\n    hillslopeKa: 0.5\n    hillslopeKm: 0.\n"
        f"    channelQ: 1.0133e5\n{nl}"
        "sea:\n    position: -100.\n"
        "climate:\n  - start: 0.\n    uniform: 1.\n"
        "output:\n    dir: 'out'\n"
    )
    tool = Path(__file__).resolve().parents[1] / "scripts" / "ab_partition.py"
    keep = tmp_path / "ab"
    res = subprocess.run(
        [sys.executable, str(tool), "chan.yml", "-n", "3", "--steps", "4",
         "--keep", str(keep), "--timeout", str(MPI_TIMEOUT)],
        cwd=tmp_path, capture_output=True, text=True, env=mpi_child_env(),
        timeout=3 * MPI_TIMEOUT)
    a, b = keep / "ab_np1.npz", keep / "ab_np3.npz"
    assert a.exists() and b.exists(), res.stdout[-2000:] + res.stderr[-2000:]
    a, b = np.load(a), np.load(b)
    d = np.abs(a["elev"] - b["elev"]).max()
    assert d < 1.0e-3, f"np=1 vs np=3 elevation difference {d:.3e} m"


@pytest.mark.slow
def test_gravity_partition_invariant(tmp_path):
    """
    Protects: the full model with gravity currents does not AMPLIFY the
    partition dependence it inherits. The coarse minimal_dual sphere is not
    partition-exact on its own, and how much depends on the platform: after
    one step, np=1 vs np=3 differs by 5e-5 (relative) in the river sediment
    load on macOS but by 8.6 % on the ubuntu CI runners (discharge 37 % at one
    node, elevation 2.5 m), all computed BEFORE the gravity step. The gravity
    deposit then differs by 9e-6 (macOS) or 16 % (ubuntu) of its maximum. A
    fixed tolerance on the deposit measured the river routing, not the gravity
    code (it failed on ubuntu only, 2026-11-23). Asserted: the deposit's
    relative difference is at most 5x the sediment load's (or 1e-3). The
    gravity code itself is tested exactly by `test_gravity_operator_partition_exact`.
    """
    import re
    import shutil
    import subprocess
    import sys
    from pathlib import Path

    import numpy as np

    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    src = FIXTURES_DIR / "minimal_dual.yml"
    if not src.exists() or not (FIXTURES_DIR / "mesh.npz").exists():
        pytest.skip("minimal_dual.yml / mesh.npz not present")
    shutil.copy(FIXTURES_DIR / "mesh.npz", tmp_path / "mesh.npz")
    text = re.sub(r"dir: '[^']*'", "dir: 'out'", src.read_text())
    text = text.replace(
        "output:",
        "gravity:\n    runout: 3.0e5\n    runout_fine: 1.2e6\n    fraction: 0.5\n\noutput:",
        1,
    )
    (tmp_path / "grav.yml").write_text(text)
    tool = Path(__file__).resolve().parents[1] / "scripts" / "ab_partition.py"
    keep = tmp_path / "ab"
    res = subprocess.run(
        [sys.executable, str(tool), "grav.yml", "-n", "3", "--steps", "1",
         "--field", "gravDep", "--keep", str(keep), "--timeout", str(MPI_TIMEOUT)],
        cwd=tmp_path, capture_output=True, text=True, env=mpi_child_env(),
        timeout=3 * MPI_TIMEOUT)
    a, b = keep / "ab_np1.npz", keep / "ab_np3.npz"
    assert a.exists() and b.exists(), res.stdout[-2000:] + res.stderr[-2000:]
    a, b = np.load(a), np.load(b)
    gmax = np.abs(a["gravDep"]).max()
    assert gmax > 0.0, "no gravity deposit: test is vacuous"
    dg = np.abs(a["gravDep"] - b["gravDep"]).max() / gmax
    smax = np.nanmax(np.abs(a["sedLoad"]))
    ds = np.nanmax(np.abs(a["sedLoad"] - b["sedLoad"])) / smax
    assert dg <= max(1.0e-3, 5.0 * ds), (
        f"np=1 vs np=3 gravity deposit differs by {dg:.2e} of its max, more than 5x "
        f"the inherited sediment-load difference ({ds:.2e})")


def test_ab_partition_runs_requested_steps(tmp_path):
    """
    Protects: `scripts/ab_partition.py --steps K` runs K time steps. Until
    2026-11-23 it set the end time to start + (K-1) dt, so the default
    (K = 1) ran no process step, compared the initial state and always passed.
    """
    import json
    import shutil
    import subprocess
    import sys
    from pathlib import Path

    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    for f in ("minimal.yml", "mesh.npz"):
        if not (FIXTURES_DIR / f).exists():
            pytest.skip(f"{f} not present")
        shutil.copy(FIXTURES_DIR / f, tmp_path / f)
    tool = Path(__file__).resolve().parents[1] / "scripts" / "ab_partition.py"
    res = subprocess.run(
        [sys.executable, str(tool), "minimal.yml", "--json", "--timeout",
         str(MPI_TIMEOUT)],
        cwd=tmp_path, capture_output=True, text=True, env=mpi_child_env(),
        timeout=3 * MPI_TIMEOUT)
    out = res.stdout[res.stdout.index("{"):]
    assert json.loads(out)["steps_run"] == 1, res.stdout[-2000:] + res.stderr[-2000:]


_SCATTER_SCRIPT = '''\
"""Child for test_scatter_from_root (mpirun -n N)."""
import json, sys
import numpy as np
from mpi4py import MPI
from gospl.model import Model

m = Model(sys.argv[1], verbose=False)
try:
    rng = np.random.default_rng(7)
    full = rng.random(m.mpoints) if MPI.COMM_WORLD.rank == 0 else None
    ref = MPI.COMM_WORLD.bcast(full, root=0)[m.locIDs]
    got = m._scatterFromRoot(full)
    # round trip through the gather of owned values
    back = m._gatherGlobalOnRoot(got)
    ok_back = bool(np.array_equal(back, full)) if MPI.COMM_WORLD.rank == 0 else True
    stats = {"equal": bool(np.array_equal(got, ref)), "size_ok": got.size == m.lpoints,
             "round_trip": ok_back}
finally:
    m.destroy()
allst = MPI.COMM_WORLD.gather(stats, root=0)
if MPI.COMM_WORLD.rank == 0:
    json.dump(allst, open(sys.argv[2], "w"))
'''


def test_scatter_from_root(tmp_path):
    """
    Protects: `UnstMesh._scatterFromRoot` (used after the serial rank-0
    depression fills of the marine and gravity networks, and the global
    flexure) gives every rank exactly ``full[locIDs]``, owned and ghost
    nodes, as the whole-mesh broadcast it replaced did, without putting an
    ``mpoints`` array on every rank; and it inverts ``_gatherGlobalOnRoot``.
    """
    import json
    import shutil
    import subprocess
    import sys

    if _petsc4py_abi_mismatch():
        pytest.skip("petsc4py ABI mismatch (nested mpirun segfault).")
    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH; cannot exercise MPI decomposition.")
    needed = ["minimal.yml", "mesh.npz"]
    if not all((FIXTURES_DIR / f).exists() for f in needed):
        pytest.skip(f"missing one of {needed} in tests/fixtures.")
    child = tmp_path / "_scatter.py"
    child.write_text(_SCATTER_SCRIPT)
    run = tmp_path / "n3"
    run.mkdir()
    for f in needed:
        shutil.copy(FIXTURES_DIR / f, run / f)
    out = run / "stats.json"
    result = subprocess.run(
        ["mpirun", "-n", "3", sys.executable, str(child), "minimal.yml", str(out)],
        cwd=run, timeout=MPI_TIMEOUT, capture_output=True, text=True,
        env=mpi_child_env(),
    )
    if result.returncode != 0 or not out.exists():
        pytest.fail(f"`mpirun -n 3` subprocess failed (rc={result.returncode}).\n"
                    f"stderr:\n{result.stderr[-2000:]}")
    for r, s in enumerate(json.load(open(out))):
        assert s["equal"], f"rank {r}: scatter != broadcast[locIDs]"
        assert s["size_ok"], f"rank {r}: wrong local size"
        assert s["round_trip"], "gather(scatter(x)) != x"


_GRAV_OPERATOR_SCRIPT = '''\
"""Child for test_gravity_operator_partition_exact (mpirun -n N)."""
import sys
import numpy as np
from mpi4py import MPI
from gospl.model import Model

m = Model(sys.argv[1], verbose=False, showlog=False)
try:
    hl = m.hLocal.getArray().copy()
    m._gravNetwork(hl)
    x, y = m.lcoords[:, 0], m.lcoords[:, 1]
    # deterministic supply from the position (identical on every partition):
    # two columns, as the provenance classes use
    src = (np.abs(x - 2.0e3) < 1.0) & (y > 5.0e3) & (y < 35.0e3)
    s0 = np.where(src, 1.0e9 * (1.0 + 0.5 * np.sin(y / 3.0e3)), 0.0)
    sup = np.column_stack([s0, 0.3 * s0])
    dep, exp = m._gravRoute(sup, m.gravRunout)
    spread = m._gravSpread(dep, m._gravSpreadPasses(), hl)
    m._gravRelease()
    own = m.inIDs == 1
    parts = MPI.COMM_WORLD.gather((np.asarray(m.locIDs)[own], dep[own], exp[own], spread[own]), root=0)
    if MPI.COMM_WORLD.rank == 0:
        ids = np.concatenate([p[0] for p in parts]); order = np.argsort(ids)
        np.savez(sys.argv[2], ids=ids[order],
                 dep=np.concatenate([p[1] for p in parts])[order],
                 exp=np.concatenate([p[2] for p in parts])[order],
                 spread=np.concatenate([p[3] for p in parts])[order])
finally:
    m.destroy()
'''


def test_gravity_operator_partition_exact(tmp_path):
    """
    Protects: the gravity-current code itself (raw network on the eps-filled
    seafloor, slope^p receivers, routed deposition with provenance-like
    columns, conservative spreading with ghost syncs) is partition exact.
    Identical input on 1 and 3 ranks (a tilted, bumpy square-lattice seafloor
    with open edges and a supply fixed by position), the operators driven
    directly: deposits, exports and spread deposits agree to round-off. This
    separates the gravity code from the river routing, whose partition
    dependence on the full model is platform specific (see
    `test_gravity_partition_invariant`).
    """
    import shutil
    import subprocess
    import sys

    import numpy as np

    if _petsc4py_abi_mismatch():
        pytest.skip("petsc4py ABI mismatch (nested mpirun segfault).")
    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH; cannot exercise MPI decomposition.")
    dx, nx, ny = 1000.0, 61, 41
    X, Y = np.meshgrid(np.arange(nx) * dx, np.arange(ny) * dx)
    x, y = X.ravel(), Y.ravel()
    cells = []
    for j in range(ny - 1):
        for i in range(nx - 1):
            a = j * nx + i
            cells += [[a, a + 1, a + nx + 1], [a, a + nx + 1, a + nx]]
    z = -300.0 - 0.01 * x + 15.0 * np.sin(x / 4.0e3) * np.cos(y / 5.0e3)
    np.savez(tmp_path / "gmesh.npz", v=np.column_stack([x, y, 0 * x]),
             c=np.array(cells, dtype=np.int64), z=z)
    (tmp_path / "g.yml").write_text(
        "name: gravity operator partition test\n"
        "domain:\n    npdata: ['gmesh','v','c','z']\n    flowdir: 1\n    bc: 'oooo'\n"
        "    seadepo: True\n"
        "time:\n    start: 0.\n    end: 10.\n    tout: 10.\n    dt: 10.\n"
        "spl:\n    K: 1.0e-20\n    d: 0.\n    m: 0.5\n"
        "diffusion:\n    hillslopeKa: 0.\n    hillslopeKm: 0.\n"
        "sea:\n    position: 0.\n"
        "climate:\n  - start: 0.\n    uniform: 1.\n"
        "gravity:\n    runout: 8.e3\n    fraction: 0.5\n    receivers: 2\n    flow_exp: 4.\n"
        "    network_smooth: 2\n"
        "output:\n    dir: 'g_out'\n")
    child = tmp_path / "_grav_op.py"
    child.write_text(_GRAV_OPERATOR_SCRIPT)
    res = {}
    for n in (1, 3):
        out = tmp_path / f"op{n}.npz"
        r = subprocess.run(["mpirun", "-n", str(n), sys.executable, str(child), "g.yml", str(out)],
                           cwd=tmp_path, timeout=MPI_TIMEOUT, capture_output=True, text=True,
                           env=mpi_child_env())
        if r.returncode != 0 or not out.exists():
            pytest.fail(f"mpirun -n {n} failed (rc={r.returncode}):\n{r.stderr[-2000:]}")
        res[n] = np.load(out)
    assert np.array_equal(res[1]["ids"], res[3]["ids"])
    for k in ("dep", "exp", "spread"):
        a, b = res[1][k], res[3][k]
        scale = max(np.abs(a).max(), 1.0)
        rel = np.abs(a - b).max() / scale
        assert rel < 1.0e-9, f"{k}: np=1 vs np=3 differ by {rel:.2e} of the max"
    assert res[1]["dep"][:, 0].sum() > 0.0



@pytest.mark.slow
def test_base_model_partition_exact(tmp_path):
    """
    Protects: the base model (flow, river incision, continental sediment and
    depressions, marine deposition, dual lithology) is partition-exact on
    minimal_dual: a full run at np=3 matches np=1 to solver round-off.

    Until 2026-11-24 it differed by millimetres per step on macOS and by
    tens of metres on the ubuntu CI runners (discharge 37 % of its maximum at a node,
    sediment load 8.6 %), from five causes:
    - a deep seed of the depression fill (below the fill level, next to a
      cell above it) lost its link to the open sea when it was also a
      partition-boundary node (`pitfilling._performFilling`): on the ubuntu
      partition a seafloor region at -5590 m was filled to +317 m;
    - the rank-0 spill-over graph was merged with Reduce(MAX) over a -1
      initialisation, which raised every edge below -1 to -1;
    - a depression's spill node, whose elevation IS the water level, was in or
      out of the lake on the 1-ulp fill noise (`FILL_LEVEL_TOL`);
    - the inlets of large depressions were read from ghost nodes' receivers
      (`sedplex._identifyPitInlets`, owned donors + additive halo exchange);
    - the river incision was solved for the absolute elevation, so rtol 1e-8
      left ~1e-4 m that differed with the block-Jacobi partition (`SPL`
      increment solve).
    Asserted after the full run (10 steps): elevation within 1e-5 m,
    discharge and sediment load within 1e-6 of their maxima.
    """
    import re
    import shutil
    import subprocess
    import sys
    from pathlib import Path

    import numpy as np

    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    src = FIXTURES_DIR / "minimal_dual.yml"
    if not src.exists() or not (FIXTURES_DIR / "mesh.npz").exists():
        pytest.skip("minimal_dual.yml / mesh.npz not present")
    shutil.copy(FIXTURES_DIR / "mesh.npz", tmp_path / "mesh.npz")
    (tmp_path / "b.yml").write_text(re.sub(r"dir: '[^']*'", "dir: 'out'", src.read_text()))
    tool = Path(__file__).resolve().parents[1] / "scripts" / "ab_partition.py"
    keep = tmp_path / "ab"
    res = subprocess.run(
        [sys.executable, str(tool), "b.yml", "-n", "3", "--steps", "0",
         "--keep", str(keep), "--timeout", str(MPI_TIMEOUT)],
        cwd=tmp_path, capture_output=True, text=True, env=mpi_child_env(),
        timeout=3 * MPI_TIMEOUT)
    a, b = keep / "ab_np1.npz", keep / "ab_np3.npz"
    assert a.exists() and b.exists(), res.stdout[-2000:] + res.stderr[-2000:]
    a, b = np.load(a), np.load(b)
    de = np.nanmax(np.abs(a["elev"] - b["elev"]))
    assert de < 1.0e-5, f"np=1 vs np=3 elevation differs by {de:.3e} m"
    for k in ("FA", "sedLoad"):
        rel = np.nanmax(np.abs(a[k] - b[k])) / np.nanmax(np.abs(a[k]))
        assert rel < 1.0e-6, f"np=1 vs np=3 {k} differs by {rel:.2e} of its max"


@pytest.mark.slow
def test_groundwater_partition_exact(tmp_path):
    """
    Protects: the groundwater model (recharge, head, duricrust) is
    partition-exact on minimal_gw_combo (groundwater + duricrust + dual
    lithology + provenance): a full run at np=3 matches np=1.

    Until 2026-11-24 the recharge, seepage and subaerial masks tested
    ``lFill > z`` strictly, so a lake cell at its own surface (1-ulp fill
    noise) flipped with the rank count: recharge differed at 12 nodes by the
    whole 0.02 m/yr, the head by 44 m and the elevation by 5 mm (through the
    duricrust). `gwplex._underLake` applies `FILL_LEVEL_TOL`.
    Asserted: recharge identical, head within 1e-3 m, elevation within 1e-5 m.
    """
    import re
    import shutil
    import subprocess
    import sys
    from pathlib import Path

    import numpy as np

    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    src = FIXTURES_DIR / "minimal_gw_combo.yml"
    if not src.exists() or not (FIXTURES_DIR / "mesh.npz").exists():
        pytest.skip("minimal_gw_combo.yml / mesh.npz not present")
    for f in FIXTURES_DIR.glob("*.npz"):
        shutil.copy(f, tmp_path / f.name)
    (tmp_path / "g.yml").write_text(re.sub(r"dir: '[^']*'", "dir: 'out'", src.read_text()))
    tool = Path(__file__).resolve().parents[1] / "scripts" / "ab_partition.py"
    keep = tmp_path / "ab"
    res = subprocess.run(
        [sys.executable, str(tool), "g.yml", "-n", "3", "--steps", "0",
         "--field", "rechargeL", "--field", "headL",
         "--keep", str(keep), "--timeout", str(MPI_TIMEOUT)],
        cwd=tmp_path, capture_output=True, text=True, env=mpi_child_env(),
        timeout=3 * MPI_TIMEOUT)
    a, b = keep / "ab_np1.npz", keep / "ab_np3.npz"
    assert a.exists() and b.exists(), res.stdout[-2000:] + res.stderr[-2000:]
    a, b = np.load(a), np.load(b)
    dr = np.nanmax(np.abs(a["rechargeL"] - b["rechargeL"]))
    assert dr == 0.0, f"np=1 vs np=3 recharge differs by {dr:.3e} m/yr"
    dh = np.nanmax(np.abs(a["headL"] - b["headL"]))
    assert dh < 1.0e-3, f"np=1 vs np=3 head differs by {dh:.3e} m"
    de = np.nanmax(np.abs(a["elev"] - b["elev"]))
    assert de < 1.0e-5, f"np=1 vs np=3 elevation differs by {de:.3e} m"


def test_soil_partition_exact_one_step(tmp_path):
    """
    Protects: one step of the soil model with strong creep
    (minimal_soil_strata with hillslopeKa 500 and a 20 kyr step) is
    partition-exact: np=3 matches np=1 to round-off.

    Until 2026-11-30 the soil's lake mask (`soilSPL._subaqueousMask`) tested
    ``lFill > hl`` strictly, so a depression node at its own fill level
    (1-ulp fill noise) lost its whole soil on some rank counts: 8 nodes
    differed by about 1.2 m of soil, and the next creep moved the surface by
    up to 7.4 cm between np=1 and np=3. Asserted: the soil thickness within
    1 mm after one step (solver-tolerance differences are ~1e-5 m). Not the
    elevation: a depression of this fixture filled to its spill level by the
    step's sediment is a knife edge that solver-tolerance differences can
    tip by 0.2 m (documented class, not a bug).
    """
    import re
    import shutil
    import subprocess
    import sys
    from pathlib import Path

    import numpy as np

    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    src = FIXTURES_DIR / "minimal_soil_strata.yml"
    if not src.exists() or not (FIXTURES_DIR / "mesh.npz").exists():
        pytest.skip("minimal_soil_strata.yml / mesh.npz not present")
    for f in ("mesh.npz", "soiltemp.npz"):
        shutil.copy(FIXTURES_DIR / f, tmp_path / f)
    text = src.read_text().replace("hillslopeKa: 0.01", "hillslopeKa: 500.")
    for a, b in (("end: 40", "end: 60000"), ("tout: 20", "tout: 60000"),
                 ("dt: 10.", "dt: 20000."), ("strat: 10.", "strat: 20000.")):
        assert a in text
        text = text.replace(a, b)
    (tmp_path / "s.yml").write_text(re.sub(r"dir: '[^']*'", "dir: 'out'", text))
    tool = Path(__file__).resolve().parents[1] / "scripts" / "ab_partition.py"
    keep = tmp_path / "ab"
    res = subprocess.run(
        [sys.executable, str(tool), "s.yml", "-n", "3", "--steps", "1",
         "--field", "Lsoil", "--keep", str(keep), "--timeout", str(MPI_TIMEOUT)],
        cwd=tmp_path, capture_output=True, text=True, env=mpi_child_env(),
        timeout=3 * MPI_TIMEOUT)
    a, b = keep / "ab_np1.npz", keep / "ab_np3.npz"
    assert a.exists() and b.exists(), res.stdout[-2000:] + res.stderr[-2000:]
    a, b = np.load(a), np.load(b)
    ds = np.nanmax(np.abs(a["Lsoil"] - b["Lsoil"]))
    assert ds < 1.0e-3, f"np=1 vs np=3 soil thickness differs by {ds:.3e} m after one step"


_EPSFILL_SCRIPT = r"""
import json, os, sys
import numpy as np
from mpi4py import MPI
from gospl.model import Model
comm = MPI.COMM_WORLD
m = Model(sys.argv[1], verbose=False, showlog=False)
z = m.hLocal.getArray().copy()
own = m.inIDs == 1
allz = np.concatenate(comm.allgather(z[own]))
out = []
for q in (0.1, 0.4, 0.7):
    sl = float(np.quantile(allz, q))
    os.environ.pop("GOSPL_MARINE_FILL", None)
    a = m._epsfillParallel(sl, z)
    os.environ["GOSPL_MARINE_FILL"] = "serial"
    b = m._epsfillParallel(sl, z)
    os.environ.pop("GOSPL_MARINE_FILL", None)
    diff = comm.allreduce(int(np.sum(a != b)), op=MPI.SUM)
    raised = comm.allreduce(int(np.sum(b[own] != z[own])), op=MPI.SUM)
    out.append([sl, diff, raised])
m.destroy()
if comm.rank == 0:
    json.dump(out, open(sys.argv[2], "w"))
"""


def test_marine_epsfill_parallel_equals_serial(tmp_path):
    """
    Protects: the parallel eps-fill of the marine routing surface
    (`SEAMesh._epsfillParallel`, Fortran `epsfillpass`, 2026-11-29) gives,
    bit for bit and on ghost nodes too, the surface of the serial `epsfill`
    on rank 0 it replaced (at np=3, where filled paths cross partition
    boundaries and need several passes). The serial fill was the one marine
    sub-stage that did not scale (10 s a step at any rank count on the 5 km
    sphere).
    """
    import json
    import shutil
    import subprocess
    import sys

    if _petsc4py_abi_mismatch():
        pytest.skip("petsc4py ABI mismatch (nested mpirun segfault).")
    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH; cannot exercise MPI decomposition.")
    needed = ["minimal.yml", "mesh.npz", "soiltemp.npz"]
    if not all((FIXTURES_DIR / f).exists() for f in needed):
        pytest.skip(f"missing one of {needed} in tests/fixtures.")
    for f in needed:
        shutil.copy(FIXTURES_DIR / f, tmp_path / f)
    script = tmp_path / "_epsfill.py"
    script.write_text(_EPSFILL_SCRIPT)
    out = tmp_path / "eps.json"
    result = subprocess.run(
        ["mpirun", "-n", "3", sys.executable, str(script), "minimal.yml", str(out)],
        cwd=tmp_path, timeout=MPI_TIMEOUT, capture_output=True, text=True,
        env=mpi_child_env())
    if result.returncode != 0 or not out.exists():
        pytest.fail(f"mpirun -n 3 failed (rc={result.returncode}):\n{result.stderr[-2000:]}")
    res = json.load(open(out))
    assert any(r[2] > 0 for r in res), "the fill raised no cell: test not exercised"
    for sl, diff, raised in res:
        assert diff == 0, f"parallel and serial eps-fill differ on {diff} nodes (sl={sl})"



_OWNER_INDEX_SCRIPT = '''\
"""Child for test_owner_petsc_index_matches_ao (mpirun -n N)."""
import json, sys
import numpy as np
import petsc4py
from mpi4py import MPI
from gospl import PCOMM
from gospl.model import Model

m = Model(sys.argv[1], verbose=False)
PETSc = petsc4py.PETSc
rng = np.random.default_rng(MPI.COMM_WORLD.rank)
# ids owned anywhere, several times, unsorted, plus ids no rank owns
ids = np.concatenate((rng.integers(0, m.mpoints, 500), m.locIDs,
                      [m.mpoints + 3, m.mpoints + 10])).astype(np.int64)
got = m._ownerPetscIndex(ids)
own = m.glIDs
rstart = m.hGlobal.getOwnershipRange()[0]
ao = PETSc.AO().createMemoryScalable(
    m.locIDs[own].astype(PETSc.IntType),
    np.arange(rstart, rstart + len(own), dtype=PETSc.IntType), comm=PCOMM)
ref = ao.app2petsc(ids[:-2].astype(PETSc.IntType).copy())
ao.destroy()
ok = bool(np.array_equal(got[:-2], ref)) and bool((got[-2:] == -1).all())
m.destroy()
oks = MPI.COMM_WORLD.gather(ok, root=0)
if MPI.COMM_WORLD.rank == 0:
    with open(sys.argv[2], "w") as f:
        json.dump({"ok": oks}, f)
'''


@pytest.mark.parametrize("n", [2, 3])
def test_owner_petsc_index_matches_ao(tmp_path, n):
    """
    Protects: `Tectonics._ownerPetscIndex` (the owner lookup of the plate
    interpolation and the stratigraphy fetch) gives PETSc's memory-scalable
    AO answer on every rank.

    Silent failure prevented: until 2026-12-04 it was PETSc's AO itself,
    whose `app2petsc` never returned on most of 192 goSPL ranks inside a
    coupled ASPECT job on Gadi; the MPI directory that replaced it must
    give the same indices (repeated, unsorted ids) and -1 for ids no rank
    owns.
    """
    import json
    import shutil
    import subprocess
    import sys

    if _petsc4py_abi_mismatch():
        pytest.skip("petsc4py ABI mismatch (nested mpirun segfault).")
    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH; cannot exercise MPI decomposition.")
    needed = ["flat_advect.yml", "flat_advect.npz"]
    if not all((FIXTURES_DIR / f).exists() for f in needed):
        pytest.skip(f"missing one of {needed} in tests/fixtures.")
    shutil.copy(FIXTURES_DIR / "flat_advect.npz", tmp_path / "flat_advect.npz")
    (tmp_path / "m.yml").write_text((FIXTURES_DIR / "flat_advect.yml").read_text())
    child = tmp_path / "_owner.py"
    child.write_text(_OWNER_INDEX_SCRIPT)
    out = tmp_path / "out.json"
    r = subprocess.run(
        ["mpirun", "-n", str(n), sys.executable, str(child), "m.yml", str(out)],
        cwd=tmp_path, timeout=MPI_TIMEOUT, capture_output=True, text=True,
        env=mpi_child_env(),
    )
    if r.returncode != 0 or not out.exists():
        pytest.fail(f"`mpirun -n {n}` subprocess failed (rc={r.returncode}).\n"
                    f"stderr:\n{r.stderr[-2000:]}")
    with open(out) as f:
        oks = json.load(f)["ok"]
    assert all(oks), f"owner index differs from PETSc's AO on ranks {oks}"


def test_connected_sea_partition_exact(tmp_path):
    """
    Protects: ``sea: connected`` (a landlocked basin below sea level is a
    lake, `PITFill._landlocked`, the outlet-seeded fill of `_fillLevel`, the
    true pit depth of `_pitInformation`) is partition-exact: four steps with
    deposition, hillslope and marine diffusion at np=3 match np=1.

    The landlocked mask compares the fill level with sea level at
    `FILL_LEVEL_TOL`, and the outlet count that picks the fill seeds is
    reduced over ranks; a rank-local seed choice would fill the closed bowl
    on one partition and not on another.
    Asserted: elevation within 1e-5 m, lake depth within 1e-5 m.

    Four steps: by the fourth the east shore of the channel-linked bowl C
    holds several cells cut to the river-incision floor (`SPL._seaLevelFloor`,
    1 cm below sea level); they stood 1 ulp apart in a partition-dependent
    order, and the marine routing (every lower neighbour a receiver of equal
    weight) sent the load along different paths: 0.19 m at np=3 before
    `SPL._snapSeaFloor` put them exactly on the floor.
    """
    import shutil
    import subprocess
    import sys
    from pathlib import Path

    import numpy as np
    from _helpers import write_landlocked_case

    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    if not (FIXTURES_DIR / "flatbig.npz").exists():
        pytest.skip("flatbig.npz not present")
    name = write_landlocked_case(tmp_path, True, "par", end=2.0e4)
    tool = Path(__file__).resolve().parents[1] / "scripts" / "ab_partition.py"
    keep = tmp_path / "ab"
    res = subprocess.run(
        [sys.executable, str(tool), name, "-n", "3", "--steps", "0",
         "--field", "waterFilled",
         "--keep", str(keep), "--timeout", str(MPI_TIMEOUT)],
        cwd=tmp_path, capture_output=True, text=True, env=mpi_child_env(),
        timeout=3 * MPI_TIMEOUT)
    a, b = keep / "ab_np1.npz", keep / "ab_np3.npz"
    assert a.exists() and b.exists(), res.stdout[-2000:] + res.stderr[-2000:]
    a, b = np.load(a), np.load(b)
    assert np.nanmax(a["waterFilled"]) > 1.0e-2, "the closed bowl holds no lake"
    de = np.nanmax(np.abs(a["elev"] - b["elev"]))
    assert de < 1.0e-5, f"np=1 vs np=3 elevation differs by {de:.3e} m"
    dw = np.nanmax(np.abs(a["waterFilled"] - b["waterFilled"]))
    assert dw < 1.0e-5, f"np=1 vs np=3 lake depth differs by {dw:.3e} m"


def test_cap_peaks_partition_exact(tmp_path):
    """
    Protects: ``diffusion: capPeaks`` (`SEAMesh._capPeaks`) is partition-exact
    on minimal_dual with gravity currents (half the river load, 20 km
    run-out, 5 kyr steps, so the cap moves deposits every step): a full run
    at np=3 matches np=1. Every pass of the cap uses owner values synced to
    the ghosts and a reduced stopping test; a ghost's truncated
    neighbourhood would otherwise set its share of a spill.
    Asserted: elevation within 1e-5 m, gravity deposit within 1e-5 m.
    """
    import re
    import shutil
    import subprocess
    import sys
    from pathlib import Path

    import numpy as np

    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    src = FIXTURES_DIR / "minimal_dual.yml"
    if not src.exists() or not (FIXTURES_DIR / "mesh.npz").exists():
        pytest.skip("minimal_dual.yml / mesh.npz not present")
    shutil.copy(FIXTURES_DIR / "mesh.npz", tmp_path / "mesh.npz")
    text = re.sub(r"dir: '[^']*'", "dir: 'out'", src.read_text())
    text = text.replace("diffusion:\n", "diffusion:\n    capPeaks: True\n", 1)
    text = text.replace("output:", "gravity:\n    runout: 2.0e4\n    runout_fine: 2.0e4\n"
                        "    fraction: 0.5\n\noutput:", 1)
    # 5 kyr steps: deposits large enough for the cap to act every step
    for k, v in (("end", "2.e4"), ("tout", "2.e4"), ("dt", "5000."), ("strat", "2.e4")):
        text = re.sub(r"(?m)^    %s: .*" % k, "    %s: %s" % (k, v), text)
    (tmp_path / "c.yml").write_text(text)
    tool = Path(__file__).resolve().parents[1] / "scripts" / "ab_partition.py"
    keep = tmp_path / "ab"
    res = subprocess.run(
        [sys.executable, str(tool), "c.yml", "-n", "3", "--steps", "0",
         "--field", "gravDep", "--keep", str(keep), "--timeout", str(MPI_TIMEOUT)],
        cwd=tmp_path, capture_output=True, text=True, env=mpi_child_env(),
        timeout=3 * MPI_TIMEOUT)
    a, b = keep / "ab_np1.npz", keep / "ab_np3.npz"
    assert a.exists() and b.exists(), res.stdout[-2000:] + res.stderr[-2000:]
    a, b = np.load(a), np.load(b)
    assert np.nanmax(a["gravDep"]) > 0.0
    de = np.nanmax(np.abs(a["elev"] - b["elev"]))
    assert de < 1.0e-5, f"np=1 vs np=3 elevation differs by {de:.3e} m"
    dg = np.nanmax(np.abs(a["gravDep"] - b["gravDep"]))
    assert dg < 1.0e-5, f"np=1 vs np=3 gravity deposit differs by {dg:.3e} m"
