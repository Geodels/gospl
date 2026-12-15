"""
Flow routing: flow-accumulation KSP, pit graph, downstream cascade, evaporation.

Protects: AGENTS.md > Flow-accumulation KSP, Input-mesh contract.

Split out of the former tests/test_regression.py. Run this group alone with
`pytest -m flow`; see tests/README.md for the marker list.
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
import pytest

# Skip the whole module (rather than erroring at collection) when the
# goSPL runtime stack is not installed.
pytest.importorskip(
    "gospl.tools.inputparser",
    reason="goSPL runtime deps (petsc4py / ruamel.yaml / scipy) not installed",
)

pytestmark = [pytest.mark.flow]


def test_pit_unifyLabels_unionfind():
    """
    Protects: PITFill._unifyLabels — the union-find that collapses cross-rank
    depression-label equivalence pairs to one canonical id per connected
    component (replacing the iterative sort_ids fixpoint). Guarantees:
      - canonical id is the component MINIMUM (deterministic, partition-free),
      - multi-hop chains and merges-via-shared-node fully collapse,
      - labels not in any pair (and the -1 border sentinel) pass through.
    Pure function (self unused), so call it unbound with no Model/mesh.
    """
    pitfilling = pytest.importorskip("gospl.flow.pitfilling")
    PITFill = pitfilling.PITFill

    def unify(pairs, label):
        df = (pd.DataFrame(pairs, columns=["p1", "p2"]) if pairs
              else pd.DataFrame({"p1": [], "p2": []}))
        return PITFill._unifyLabels(None, df, np.asarray(label, dtype=int))

    # multi-hop chain 1-4-7 collapses to min (1); separate comp {2,6}->2;
    # merge via shared node 8: {3,5,8}->3; lone label 9 and -1 unchanged.
    label = np.array([1, 4, 7, 2, 6, 3, 5, 8, 9, -1])
    expected = np.array([1, 1, 1, 2, 2, 3, 3, 3, 9, -1])
    out = unify([(1, 4), (4, 7), (2, 6), (3, 8), (5, 8)], label)
    assert np.array_equal(out, expected), f"{out} != {expected}"

    # order/direction independence: shuffled pairs (some p1>p2) give the same
    # canonical mapping — union-find is symmetric and roots to the component min.
    out2 = unify([(5, 8), (8, 3), (7, 4), (4, 1), (6, 2)], label)
    assert np.array_equal(out2, expected), f"{out2} != {expected}"

    # empty pair set is a no-op
    assert np.array_equal(unify([], label), label)


# ---------------------------------------------------------------------------
# TEST 2c - channel-evap hook reduces FA (DESIGN_EVAPORATION.md §4 T1)
# ---------------------------------------------------------------------------


@pytest.mark.slow
def test_evap_reduces_FA(minimal_model, minimal_model_with_evap):
    """
    Protects: DESIGN_EVAPORATION.md §2.1 — channel-evap hook subtracts
    evap from rainA at flowplex.py:429 before the IDA solve. Because FA
    is linear in the IDA right-hand side, halving rainfall via evap
    should roughly halve FA.

    Silent failure prevented: a future refactor that drops the
    flowplex.py hook, or reverses its sign, would leave FA unchanged
    when evap is enabled. evapLoss would also stay at zero, no error.

    The two model fixtures load the same `minimal.yml`; only the second
    has uniform evap injected = 50% of the uniform rain rate (so the
    expected reduction is ~50%, allowing tolerance for the IDA solver
    and any non-linearities introduced by pit filling).
    """
    # Baseline run — no evap.
    minimal_model.runProcesses()
    fa_baseline = float(minimal_model.FAG.sum())
    assert minimal_model.evapLoss == 0.0, (
        "evapLoss should be zero when evapdata is None"
    )
    assert fa_baseline > 0, "Baseline FA should be positive"

    # With-evap run — same YAML + injected uniform evap.
    minimal_model_with_evap.runProcesses()
    fa_with_evap = float(minimal_model_with_evap.FAG.sum())
    assert minimal_model_with_evap.evapLoss > 0, (
        "evapLoss should accumulate when channel-evap hook fires; got "
        f"{minimal_model_with_evap.evapLoss}"
    )
    # Generous bound: 50% evap should drop FA below 70% of baseline.
    assert fa_with_evap < 0.7 * fa_baseline, (
        f"channel-evap did not meaningfully reduce FA. "
        f"baseline={fa_baseline:.3e}, with_evap={fa_with_evap:.3e}, "
        f"ratio={fa_with_evap / fa_baseline:.3f}"
    )


# ---------------------------------------------------------------------------
# TEST 2d - lake-evap dominates → no lake forms (DESIGN_EVAPORATION.md §4 T2)
# ---------------------------------------------------------------------------


@pytest.mark.slow
def test_lake_not_formed_when_evap_dominates(minimal_model):
    """
    Protects: DESIGN_EVAPORATION.md §2.2 — lake-evap hook in
    `_distributeDownstream` AND the partial-fill mask refinement at
    flowplex.py:346 (the `(inV > 0)` clause).

    With evap = 100x rain, the combined effect of channel-evap and
    lake-evap hooks must prevent every lake from forming. `waterFilled`
    is "depth above hl" after `flowAccumulation` (line 486), so a missing
    lake means waterFilled == 0 everywhere.

    Two silent failures this guards against:
      1. The lake-evap hook is missing — water would reach pits, eV < 0,
         partial-fill branch would raise waterFilled to a positive value.
      2. The mask refinement at line 346 is missing — pits with
         inV=0-after-evap would erroneously go through the partial-fill
         branch and end up with waterFilled bumped by the epsilon nudge
         from pitfilling.py:567 (~1e-3 m).
    """
    import pandas as pd

    if minimal_model.raindata is None:
        pytest.skip("minimal.yml has no rainfall")
    rUni = minimal_model.raindata.at[0, "rUni"]
    if pd.isnull(rUni):
        pytest.skip("minimal.yml rain is not uniform")

    # Massive evap: 100x rain. Channel-evap consumes most cells'
    # rainfall; whatever survives meets lake-evap's max-fill budget.
    minimal_model.evapdata = pd.DataFrame(
        [{"start": 0.0, "eUni": 100.0 * float(rUni),
          "eMap": None, "eKey": None}]
    )
    minimal_model.evapNb = -1
    minimal_model.evapVal = None
    minimal_model.evapMesh = None
    minimal_model.evapLoss = 0.0

    minimal_model.runProcesses()

    # The hooks fired (evapLoss accumulated).
    assert minimal_model.evapLoss > 0, (
        "evapLoss should be > 0 with massive evap; got "
        f"{minimal_model.evapLoss}"
    )

    # No lake anywhere. Tolerance 1e-6 m is well below the 1e-3 m
    # epsilon nudge that the partial-fill bug would produce.
    max_depth = float(np.max(minimal_model.waterFilled))
    assert max_depth < 1e-6, (
        "Lakes should not form with massive evap. Max waterFilled "
        f"depth = {max_depth:.3e} m. If close to 1e-3, the "
        "(inV > 0) mask refinement at flowplex.py:346 may be missing."
    )


# ---------------------------------------------------------------------------
# TEST 2e - water balance with evap (DESIGN_EVAPORATION.md §4 T3)
# ---------------------------------------------------------------------------


@pytest.mark.slow
def test_water_balance_with_evap(minimal_model):
    """
    Protects: water-mass conservation through the evap accumulator.

    Strategy: with evap = 100x rain, the channel-evap clamp at
    `min(rainA, evapVal * larea)` consumes every cell's runoff exactly
    once (lake-evap then sees inV == 0 and contributes nothing). So
    `self.evapLoss` after the run must equal the total water that
    entered the system, accurate to floating-point.

    Total input = (rainVal × larea, summed over owned land cells) ×
    (tEnd − tStart). The fixture must use uniform rain (constant in
    space) and a steady time-series (constant in time over the run) for
    this prediction to hold; the test skips otherwise.

    Silent failure prevented: an off-by-one in the `self.dt` multiplier
    inside the channel-evap hook (e.g. multiplying twice or forgetting
    altogether) would skew `evapLoss` by a factor of `dt` or `1/dt`
    relative to input. A wrong sign on `channelLoss` would underflow
    to zero. Both would fail this assertion immediately.

    Edge cases NOT covered:
      - Mixed channel + lake evap under moderate rates — requires a
        fixture with a known closed depression and tuned rates to
        guarantee the lake-evap hook fires. Out of scope for v1.
      - Time-varying evap (multiple climate rows). Requires per-step
        bookkeeping the current accumulator does not expose.
    """
    import pandas as pd
    from mpi4py import MPI

    if minimal_model.raindata is None:
        pytest.skip("minimal.yml has no rainfall")
    rUni = minimal_model.raindata.at[0, "rUni"]
    if pd.isnull(rUni):
        pytest.skip("minimal.yml rain is not uniform; need scalar rain for budget")
    if len(minimal_model.raindata) > 1:
        pytest.skip("minimal.yml has time-varying rain; T3 needs steady forcing")

    # Massive evap: channel-evap clamp consumes all rain at every cell
    # every step. Lake-evap never fires (inV = 0 after subtraction).
    minimal_model.evapdata = pd.DataFrame(
        [{"start": 0.0, "eUni": 100.0 * float(rUni),
          "eMap": None, "eKey": None}]
    )
    minimal_model.evapNb = -1
    minimal_model.evapVal = None
    minimal_model.evapMesh = None
    minimal_model.evapLoss = 0.0

    # Drive a single flowAccumulation call directly. We avoid runProcesses
    # because (a) model.py:240 and 255 call flowAccumulation TWICE per
    # step (pre-SPL and pre-sedChange), each firing the evap hook with a
    # different mid-step seaID — the integrated budget over both calls
    # isn't predictable from a single final-state seaID snapshot; (b)
    # applyForces fires at the END of each iteration (model.py:273-274),
    # so the FIRST step's flowAcc would skip the hook entirely on
    # un-primed forcing. Calling these two methods explicitly accumulates
    # exactly one step's worth of evap against a stable seaID, which is
    # the smallest case that proves the unit-conversion and accumulator
    # math is sound.
    minimal_model.applyForces()       # populate rainVal, evapVal, sealevel
    minimal_model.flowAccumulation()  # accumulate evap once; set seaID

    # Total water input (m^3) over the run = ∫∫ rainVal × dA × dt.
    # Constant uniform rain → factor out: rainVal × land_area × duration.
    rainVal = minimal_model.rainVal
    larea = minimal_model.larea
    owned = minimal_model.inIDs == 1
    is_land = np.ones(len(rainVal), dtype=bool)
    is_land[minimal_model.seaID] = False

    # One flowAcc call accumulates evap over exactly one dt.
    duration = float(minimal_model.dt)
    rain_rate_local = float(np.sum((rainVal * larea)[owned & is_land]))
    input_local = rain_rate_local * duration
    input_total = MPI.COMM_WORLD.allreduce(input_local, op=MPI.SUM)
    rain_rate_total = MPI.COMM_WORLD.allreduce(rain_rate_local, op=MPI.SUM)

    if input_total < 1.0:
        pytest.skip(
            f"Total water input {input_total:.3e} m^3 below 1 m^3 — "
            f"fixture too small for a meaningful balance check"
        )

    # evapLoss is rank-local (each rank accumulates its own cells).
    evap_total = MPI.COMM_WORLD.allreduce(
        float(minimal_model.evapLoss), op=MPI.SUM
    )

    rel_error = abs(evap_total - input_total) / input_total
    diagnostic = (
        f"\n  dt          = {minimal_model.dt}"
        f"\n  duration    = {duration} (one flowAcc call)"
        f"\n  rain_rate   = {rain_rate_total:.6e} m^3/yr (global)"
        f"\n  input_total = {input_total:.6e} m^3"
        f"\n  evap_total  = {evap_total:.6e} m^3"
        f"\n  rel_error   = {rel_error:.3e}"
        f"\n  evap/input  = {evap_total / input_total:.6f}"
    )
    assert rel_error < 1.0e-4, (
        "Water mass not conserved through evap accumulator." + diagnostic
        + "\nCheck the channel-evap hook's `* self.dt` factor at "
        + "flowplex.py and the lakeLoss accumulation in "
        + "_distributeDownstream."
    )


# ---------------------------------------------------------------------------
# TEST 2f - losing-stream evaporation (debited from accumulated discharge)
# ---------------------------------------------------------------------------


@pytest.mark.slow
def test_evap_losing_stream(minimal_model):
    """
    Protects: the opt-in "losing stream" mode (`flowplex._losingStreamSolve`) —
    evaporation debited from the **accumulated discharge**, not just the local
    runoff. With high evaporation downstream (lower-elevation half) and none
    upstream, the source-side hook can only remove the small LOCAL runoff there
    (the through-flowing river keeps its discharge), whereas the losing-stream
    hook evaporates the through-flow and strongly reduces downstream FA. Both
    keep FA >= 0 and conserve water (evaporated <= total rain that fell).
    """
    import numpy as np
    from mpi4py import MPI

    m = minimal_model
    m.applyForces()
    rainVal = m.rainVal.copy()
    larea = m.larea
    owned = m.inIDs == 1
    rain_total = MPI.COMM_WORLD.allreduce(
        float(np.sum((rainVal * larea)[owned])), op=MPI.SUM)
    if rain_total < 1.0:
        pytest.skip("fixture too small for a meaningful losing-stream check")

    # Baseline (no evap) to locate the actual channel cells (high discharge);
    # evaporating LAKE-interior cells would do nothing (their FA is 0), so the
    # losing-stream effect must be tested on the through-flowing channels.
    m.evapVal = None
    m.evapStream = False
    m.evapLoss = 0.0
    m.flowAccumulation()
    fa0 = m.FAL.getArray().copy()
    fa_base = float(m.FAG.sum())
    pos = fa0[owned & (fa0 > 0.0)]
    if pos.size < 5:
        pytest.skip("no channels in the fixture")
    thr = np.percentile(pos, 90)            # top-decile discharge = main channels
    evap = np.where(fa0 > thr, 50.0 * rainVal, 0.0)   # strong channel evaporation
    evap[m.seaID] = 0.0

    # Source-side (current default): evaporates only the LOCAL runoff of those
    # cells, so the through-flowing river keeps most of its discharge.
    m.applyForces()
    m.evapVal = evap.copy()
    m.evapStream = False
    m.evapLoss = 0.0
    m.flowAccumulation()
    fa_src = float(m.FAG.sum())
    loss_src = MPI.COMM_WORLD.allreduce(float(m.evapLoss), op=MPI.SUM)

    # Losing-stream: evaporates the ACCUMULATED discharge passing through.
    m.applyForces()                       # reset the runoff source (bL)
    m.evapVal = evap.copy()
    m.evapStream = True
    m.evapLoss = 0.0
    m.flowAccumulation()
    fa_los = float(m.FAG.sum())
    loss_los = MPI.COMM_WORLD.allreduce(float(m.evapLoss), op=MPI.SUM)
    famin = MPI.COMM_WORLD.allreduce(float(m.FAL.getArray().min()), op=MPI.MIN)

    assert famin >= -1.0e-9, "losing-stream FA went negative"
    assert loss_los > 0.0, "no evaporation accumulated in losing-stream mode"
    # Can't evaporate more water than fell as rain (conservation bound).
    assert loss_los <= rain_total * m.dt * (1.0 + 1.0e-6)
    # Losing-stream removes MORE than source-side and cuts downstream FA further.
    assert loss_los > loss_src
    assert fa_los < fa_src < fa_base


@pytest.mark.parametrize("stream", [False, True])
def test_evap_stream_key_reaches_the_model(stream, tmp_path):
    """
    Protects: the YAML key `evap_stream: True` of a climate event.

    Silent failure prevented: the parser set `evapStream` and
    `UnstMesh.__init__`, which runs after it, reset it to False, so the
    losing-stream mode could not be switched on from an input file (found
    2026-12-04: a river losing 1,000 m3/s to evaporation kept all of it).
    `test_evap_losing_stream` sets the attribute by hand and could not see
    it. Builds a Model from a YAML and checks the flag and that a river
    crossing cells with evaporation above rain loses water only in the
    losing-stream mode.
    """
    from mpi4py import MPI

    from gospl.model import Model

    fix = os.path.join(os.path.dirname(__file__), "fixtures")
    if not os.path.exists(os.path.join(fix, "mesh.npz")):
        pytest.skip("fixture mesh not present")
    yml = tmp_path / "evap.yml"
    yml.write_text(
        "name: evap stream\n"
        "domain:\n    npdata: ['%s','v','c','z']\n    flowdir: 2\n    bc: '1111'\n"
        "time:\n    start: 0.\n    end: 10.\n    tout: 10.\n    dt: 10.\n"
        "spl:\n    K: 4.0e-6\n    d: 0.\n    m: 0.5\n"
        "sea:\n    position: -100.\n"
        "climate:\n  - start: 0.\n    uniform: 1.\n    evap_uniform: 1.5\n%s"
        "output:\n    dir: '%s'\n"
        % (os.path.join(fix, "mesh"), "    evap_stream: True\n" if stream else "",
           tmp_path / "out")
    )
    m = Model(str(yml), verbose=False, showlog=False)
    try:
        assert m.evapStream is stream
        m.applyForces()
        m.flowAccumulation()
        fa = MPI.COMM_WORLD.allreduce(
            float(m.FAL.getArray()[m.inIDs == 1].sum()), op=MPI.SUM)
        # evaporation above rain everywhere: no local runoff at all, so the
        # discharge is zero either way, but the losing-stream mode debits
        # the through-flow and must account for the same rain, not more
        rain = MPI.COMM_WORLD.allreduce(
            float((m.rainVal * m.larea)[m.inIDs == 1].sum()), op=MPI.SUM)
        loss = MPI.COMM_WORLD.allreduce(float(m.evapLoss), op=MPI.SUM)
        assert fa <= 1.0e-6 * rain
        assert loss <= rain * m.dt * (1.0 + 1.0e-9)
    finally:
        m.destroy()


@pytest.mark.slow
@pytest.mark.parametrize("mode", ["channel", "losing", "ice"])
def test_runoff_source_applied_once_per_step(
    mode, minimal_model, minimal_ice_model
):
    """
    Protects: the per-step runoff forcing `bL` is READ by `flowAccumulation`,
    never written back (the net source goes to `_srcL`/`_srcG`).

    `Model.runProcesses` calls `flowAccumulation` twice per step (before SPL
    and before sedChange). It used to write the evaporated runoff (source-side
    channel evap, or the losing-stream `rainA - s`) and the ice precipitation
    split + meltwater back into `bL`, so the second call evaporated the water
    again (FA x0.67 with evap = 25 % of rain) and re-applied the ice split.
    The second call's FA is what is written to disk. Also checks that
    `evapLoss` counts one call's evaporation per step, not both.
    """
    from mpi4py import MPI

    m = minimal_ice_model if mode == "ice" else minimal_model
    rUni = m.raindata.at[0, "rUni"]
    if pd.isnull(rUni):
        pytest.skip("fixture rain is not uniform")
    if mode != "ice":
        m.evapdata = pd.DataFrame(
            [{"start": 0.0, "eUni": 0.25 * float(rUni),
              "eMap": None, "eKey": None}]
        )
        m.evapNb = -1
        m.evapVal = None
        m.evapMesh = None
        m.evapStream = mode == "losing"
    m.evapLoss = 0.0
    m.applyForces()
    if mode == "ice":
        m.iceAccumulation()

    def gsum(arr):
        return MPI.COMM_WORLD.allreduce(float(arr[m.inIDs == 1].sum()), op=MPI.SUM)

    b0 = gsum(m.bL.getArray())
    m.flowAccumulation()
    fa1 = m.FAL.getArray().copy()
    loss1 = MPI.COMM_WORLD.allreduce(float(m.evapLoss), op=MPI.SUM)
    m.flowAccumulation()
    fa2 = m.FAL.getArray().copy()
    loss2 = MPI.COMM_WORLD.allreduce(float(m.evapLoss), op=MPI.SUM)

    assert gsum(m.bL.getArray()) == b0, "flowAccumulation modified bL"
    np.testing.assert_allclose(fa2, fa1, rtol=1e-8, atol=1e-6 * fa1.max())
    if mode != "ice":
        assert loss1 > 0.0
        assert loss2 == pytest.approx(loss1, rel=1e-12), (
            "evapLoss counted the second flowAccumulation call again"
        )


def _singular_flow_system(ncycles, rhs_all=False):
    """Build a standalone singular `(I - W^T)`-like system for the fatal-solve
    recovery test. N=1000 identity matrix with `ncycles` disjoint 2-cycles
    (rows 2k, 2k+1): the 2x2 block ``[[1,-1],[-1,1]]`` is singular (null vector
    [1,1]), so Richardson cannot converge on a block whose RHS has a component
    along that null space -- exactly the knife-edge un-drainable configuration
    the fatal flow solve hits. Returns (A, b, x) with x seeded to b.
    """
    import petsc4py
    PETSc = petsc4py.PETSc
    N = 1000
    A = PETSc.Mat().create(PETSc.COMM_WORLD)
    A.setSizes(((None, N), (None, N)))
    A.setType("aij")
    A.setPreallocationNNZ((2, 2))
    A.setUp()
    istart, iend = A.getOwnershipRange()
    for gi in range(istart, iend):
        A.setValue(gi, gi, 1.0)
    for k in range(ncycles):
        i, j = 2 * k, 2 * k + 1
        if istart <= i < iend:
            A.setValue(i, j, -1.0)
        if istart <= j < iend:
            A.setValue(j, i, -1.0)
    A.assemble()
    b = A.createVecLeft()
    b.set(0.0)
    if rhs_all:
        for k in range(ncycles):
            i = 2 * k
            if istart <= i < iend:
                b.setValue(i, 1.0)
    elif istart <= 0 < iend:
        b.setValue(0, 1.0)
    b.assemble()
    x = b.duplicate()
    b.copy(result=x)
    return A, b, x


def test_fatal_flow_solve_ponds_small_undrained_region(minimal_model):
    """
    Protects: the fatal flow-accumulation discharge solve must RECOVER from a
    small, knife-edge un-drained region (pond it and continue) but still ABORT
    on a genuinely broken (large / non-finite) system
    (flowplex._solve_KSP2, fatal=True).

    Silent failure prevented: a near-flat region whose MFD tie-break forms a
    near-cycle makes `(I - W^T)` locally singular over O(100) cells. That is a
    floating-point knife-edge -- a restart's float32 elevation truncation, or a
    different partition, perturbs it away -- yet the fatal main solve used to
    abort the whole (potentially many-hour) run over it. It now ponds a small
    finite region (discharge -> local runoff `b`, plus a hard clamp on any cell
    whose discharge exceeds the total domain runoff, which no physical cell can)
    and continues, exactly as the non-fatal benign path does; it still aborts a
    large region or a non-finite RHS/matrix (a real broken state).

    The mesh cannot reproduce the knife-edge deterministically, so this drives
    `_solve_KSP2(fatal=True)` directly with a standalone singular matrix.
    """
    from mpi4py import MPI

    model = minimal_model
    cap = int(model._undrained_benign_cap)

    # --- SMALL region (1 singular cell): must POND, not abort ---
    A, b, x = _singular_flow_system(ncycles=1)
    try:
        raised = False
        try:
            model._solve_KSP2(A, b, x, fatal=True)
        except RuntimeError:
            raised = True
        total_runoff = float(b.sum())
        xmax = x.max()[1]
        xfinite = bool(np.isfinite(x.norm()))
    finally:
        A.destroy(); b.destroy(); x.destroy()

    assert not raised, (
        "fatal flow solve aborted on a SMALL un-drained region; it should pond "
        "those cells and continue (knife-edge routing degeneracy recovery)."
    )
    assert xfinite, "ponded discharge is not finite."
    # Every cell ponded/clamped to a physical value: no cell drains more than
    # the total domain runoff (the null-space blow-up is removed).
    assert xmax <= total_runoff + 1.0e-6, (
        f"ponded discharge {xmax:.3e} exceeds total runoff {total_runoff:.3e}: "
        f"the null-space blow-up was not clamped."
    )

    # --- LARGE region (> benign cap singular cells): must ABORT ---
    A, b, x = _singular_flow_system(ncycles=cap + 50, rhs_all=True)
    try:
        raised = False
        try:
            model._solve_KSP2(A, b, x, fatal=True)
        except RuntimeError:
            raised = True
    finally:
        A.destroy(); b.destroy(); x.destroy()

    assert raised, (
        f"fatal flow solve did NOT abort on a LARGE un-drained region "
        f"(> {cap} cells); a genuinely broken discharge must still abort."
    )


def test_undrained_cap_env_override(minimal_model):
    """
    Protects: `GOSPL_UNDRAINED_CAP` resolves the un-drained-region cap
    (`flowplex._undrainedCap`) as a fraction (< 1) or an absolute node count
    (>= 1), and rejects a malformed value instead of silently reverting.

    Why the knob exists: the default cap is `max(256, 0.5% of mpoints)`, tuned
    so a knife-edge micro-cycle ponds and a broken partition still aborts. A
    wide, genuinely closed near-flat basin (an endorheic interior at fine
    resolution) can make `(I - W^T)` singular over far more cells than that,
    and the FATAL main discharge solve then aborts a long run over a region
    that physically just ponds. This lets the cap be raised deliberately. It
    can NOT mask a NaN source or a broken operator: those trip the separate
    non-finite RHS/matrix checks and abort at any cap.

    The value gates COLLECTIVE branches (`benign` / `pond_fatal`), so it is
    broadcast from rank 0 and must be identical everywhere.
    """
    model = minimal_model
    mpoints = int(model.mpoints)
    default = max(256, int(0.005 * mpoints))

    assert model._undrainedCap() == default, (
        "with the variable unset the cap must be the 0.5%-of-mesh default."
    )

    previous = os.environ.get("GOSPL_UNDRAINED_CAP")
    try:
        # Absolute node count (>= 1).
        os.environ["GOSPL_UNDRAINED_CAP"] = "100000"
        assert model._undrainedCap() == 100000

        # Fraction of the mesh (< 1).
        os.environ["GOSPL_UNDRAINED_CAP"] = "0.02"
        assert model._undrainedCap() == int(round(0.02 * mpoints))

        # A fraction small enough to round below one cell still leaves a
        # usable cap: a zero cap would make EVERY solve failure fatal.
        os.environ["GOSPL_UNDRAINED_CAP"] = "1.0e-12"
        assert model._undrainedCap() == 1

        # Malformed / non-positive values must fail loudly, not revert to the
        # default -- silently ignoring the knob would read as "I raised the cap
        # and it still aborted".
        for bad in ("not-a-number", "-5", "0"):
            os.environ["GOSPL_UNDRAINED_CAP"] = bad
            with pytest.raises(ValueError):
                model._undrainedCap()
    finally:
        if previous is None:
            os.environ.pop("GOSPL_UNDRAINED_CAP", None)
        else:
            os.environ["GOSPL_UNDRAINED_CAP"] = previous

    # The model's own cap is untouched by the probing above.
    assert model._undrained_benign_cap == default


# ---------------------------------------------------------------------------
# TEST 12 - Downstream cascade: relative residual floor vs stagnation break
# ---------------------------------------------------------------------------
#
# Pure-logic test (no Model, no PETSc) — instantiates FAMesh via `__new__`
# to bypass the heavy init and exercises the cascade progress tracker
# directly. Runs in microseconds; belongs to the fast tier.
# ---------------------------------------------------------------------------


def _cascade_tracker(rel_floor=1.0e-3, patience=3, rel_improve=1.0e-3):
    """
    Bare FAMesh carrying only the cascade-tracker state (no mesh, no PETSc).
    """
    from gospl.flow.flowplex import FAMesh

    fa = FAMesh.__new__(FAMesh)
    fa._cascade_rel_floor = rel_floor
    fa._cascade_patience = patience
    fa._cascade_rel_improve = rel_improve
    fa._cascadeResetProgress()
    return fa


def test_cascade_relative_residual_floor():
    """
    Protects: `flowplex._cascadeStopReason` — the OUTER downstream-routing loop
    must stop once the residual flux is a negligible fraction of its initial
    value ("floor", calm), and must keep reporting a genuine plateau loudly
    ("stall"), and must be able to fall back to the pre-floor behaviour.

    Silent failure prevented: the only other cheap exit from that loop is
    ABSOLUTE (`_distributeDownstream` skips the solve below `maxarea`, i.e. ~1 m
    of water over the largest cell). On a coarse mesh that threshold is reached
    only after the cascade has chased a residual already 5-6 orders of magnitude
    below where it started, each extra pass paying a full `fMat` rebuild + KSP
    solve to route a physically irrelevant trickle (measured on a 10 km / np=8
    run: 5 of 18 passes, ~17% of the flow-accumulation wall-time, for 0.005% of
    the cascade flux). Regressing the floor silently restores that cost; getting
    its precedence wrong instead re-labels a normal completion as the loud
    "cascade stalled ... un-drainable" warning (or vice versa, hiding a real
    un-drainable pocket behind a calm message).

    Every input is a global `Vec.sum` in production, so the decision is a pure
    function of globally-identical scalars — that is what keeps the caller's
    `break` collective-consistent, and it is why this can be tested without MPI.
    """
    # --- 1. A steadily-shrinking residual runs until it crosses the floor ---
    fa = _cascade_tracker(rel_floor=1.0e-3)
    assert fa._cascadeStopReason(1.0e13) is None, (
        "the first pass only seeds the baseline; it can never stop the loop."
    )
    assert fa._cascadeStopReason(1.0e12) is None, "1e-1 of initial: keep routing."
    assert fa._cascadeStopReason(1.0e11) is None, "1e-2 of initial: keep routing."
    assert fa._cascadeStopReason(5.0e9) == "floor", (
        "residual fell to 5e-4 of the initial flux (below the 1e-3 floor) but "
        "the cascade did not take the calm converged-enough exit."
    )

    # --- 2. A plateau at HIGH residual is still the loud stagnation break ---
    fa = _cascade_tracker(rel_floor=1.0e-3, patience=3)
    assert fa._cascadeStopReason(3.79e12) is None
    reasons = [fa._cascadeStopReason(3.79e12) for _ in range(3)]
    assert reasons == [None, None, "stall"], (
        f"a frozen residual must trip the stagnation break exactly on the "
        f"patience-th non-improving pass, got {reasons}."
    )

    # --- 3. The floor OUTRANKS the stagnation break (calm beats loud) ---
    # A residual that is both negligible AND no longer shrinking is a completed
    # cascade, not an un-drainable pocket: it must NOT raise the loud warning.
    fa = _cascade_tracker(rel_floor=1.0e-3, patience=1)
    assert fa._cascadeStopReason(1.0e13) is None
    assert fa._cascadeStopReason(1.0e6) == "floor"
    assert fa._cascadeStopReason(1.0e6) == "floor", (
        "a negligible, plateaued residual was reported as a stalled "
        "un-drainable pocket; the floor must take precedence."
    )

    # --- 4. rel_floor = 0 restores the pre-floor (stagnation-only) behaviour ---
    fa = _cascade_tracker(rel_floor=0.0)
    seq = [1.0e13, 1.0e12, 1.0e11, 1.0e10, 1.0e-6]
    assert [fa._cascadeStopReason(r) for r in seq] == [None] * len(seq), (
        "with GOSPL_CASCADE_REL_FLOOR=0 the loop must behave exactly as before "
        "the floor existed (only the stagnation break and the absolute "
        "maxarea/step-cap exits stop it)."
    )

    # --- 5. The baseline is per-cascade: reset must re-arm the floor ---
    # flowAccumulation runs the cascade twice per timestep (water, then again
    # after erosion) and sedplex runs it for sediment. A second cascade legiti-
    # mately STARTS with a small residual; if the baseline leaked across calls
    # it would "floor" on its very first comparison and skip real routing.
    fa = _cascade_tracker(rel_floor=1.0e-3)
    fa._cascadeStopReason(1.0e13)
    fa._cascadeStopReason(1.0e9)          # would floor
    fa._cascadeResetProgress()
    assert fa._cascade_resid0 is None, "reset must clear the residual baseline."
    assert fa._cascadeStopReason(1.0e9) is None, (
        "after a reset the next cascade must re-baseline on its own first pass, "
        "not inherit the previous cascade's (much larger) initial residual."
    )
    assert fa._cascadeStopReason(1.0e8) is None, (
        "1e-1 of the NEW baseline must keep routing."
    )


def _fan_mesh(degree):
    """A single central vertex of the requested degree, ringed by triangles."""
    angle = np.linspace(0.0, 2.0 * np.pi, degree, endpoint=False)
    coords = np.zeros((degree + 1, 3), dtype=np.float64)
    coords[1:, 0] = np.cos(angle)
    coords[1:, 1] = np.sin(angle)
    cells = np.array(
        [[0, 1 + i, 1 + (i + 1) % degree] for i in range(degree)], dtype=np.int32
    )
    return coords, cells


def test_globalngbhs_reports_over_degree_vertices():
    """
    Protects: `globalngbhs` must NOT write past the fixed 12-slot global
    neighbour table `FVgnID(nt, 12)`, and must tell the caller when a vertex
    could not be stored in full.

    Silent failure prevented: the routine used to append with
    `nb = FVgnNb(n) + 1; FVgnID(n, nb) = ...` and no bound check, so a vertex
    of degree > 12 wrote outside the array. That is the `faceVel` bug class
    (see AGENTS.md > Intentional surprises): a heap overflow that macOS
    tolerates silently and glibc turns into a wandering SIGABRT at the next
    malloc, nowhere near the real culprit. goSPL's own meshes are degree <= 8,
    so only an externally generated or locally refined input mesh triggers it.

    The contract now: the excess connections are dropped rather than written,
    `nover` counts the vertices that overflowed, `FVgnNb` is clamped to 12 so
    a caller that ignores `nover` still cannot walk the table out of bounds,
    and `UnstMesh._buildMesh` raises on `nover > 0`.
    """
    fortran = pytest.importorskip(
        "gospl._fortran", reason="goSPL Fortran extension not built"
    )

    for degree in (6, 12):
        coords, cells = _fan_mesh(degree)
        assert fortran.globalngbhs(len(coords), cells) == 0, (
            f"a degree-{degree} vertex fits in the 12-slot table and must not "
            f"be reported as an overflow."
        )

    for degree in (13, 20):
        coords, cells = _fan_mesh(degree)
        nover = fortran.globalngbhs(len(coords), cells)
        assert nover == 1, (
            f"a degree-{degree} vertex overflows the 12-slot table; expected "
            f"exactly 1 over-degree vertex, got {nover}."
        )
        # The table must still be walkable: epsfill loops `k = 1, FVgnNb(i)`
        # and indexes FVgnID(i, k), so an unclamped count would read out of
        # bounds here. Elevations are strictly increasing away from the centre,
        # so the fill is a no-op and only the traversal is under test.
        elev = np.zeros(len(coords), dtype=np.float64)
        elev[0] = -1.0
        elev[1:] = 1.0 + 0.1 * np.arange(degree)
        filled = fortran.epsfill(elev.min() + 0.01, elev)
        assert np.isfinite(filled).all()
        assert (filled >= elev).all()


def _chain_flow_system(n, seed=7):
    """A well-posed but long SFD routing system: one drainage chain of `n`
    cells to an outlet, with the cell order randomly permuted (as mesh order is
    relative to drainage order). (I - W^T) is non-singular and its solution is
    the accumulated runoff along the chain, but ILU(0) in this ordering is
    inexact and fgmres(30) needs ~n iterations: the implicit_timestepping
    plateau failure (733-cell chains)."""
    import petsc4py
    PETSc = petsc4py.PETSc
    rng = np.random.default_rng(seed)
    perm = rng.permutation(n)            # perm[k] = matrix index of chain cell k
    A = PETSc.Mat().createAIJ([n, n], nnz=2, comm=PETSc.COMM_WORLD)
    for k in range(n):
        A.setValue(perm[k], perm[k], 1.0)
        if k > 0:                        # cell k-1 drains into cell k
            A.setValue(perm[k], perm[k - 1], -1.0)
    A.assemble()
    b = A.createVecLeft()
    b.set(1.0)                           # unit runoff everywhere
    x = b.duplicate()
    b.copy(result=x)
    exact = np.empty(n)
    exact[perm] = np.arange(1, n + 1, dtype=float)
    return A, b, x, exact


def _fresh_flow_ksps(m):
    """The cached flow KSPs were set up on the model's mesh-sized matrix; a
    standalone system of another size needs fresh ones (destroy_DMPlex skips
    the None attributes at teardown)."""
    for name in ("_ksp_main", "_ksp_fallback", "_ksp_exact", "_ksp_dag"):
        k = getattr(m, name, None)
        if k is not None:
            k.destroy()
        setattr(m, name, None)


def test_long_chain_routing_solve_rescued_exactly(minimal_model):
    """
    Protects: flowplex._solveIDAExact. A long, well-posed routing chain that
    the primary fgmres+ILU cannot converge within the cascade cap used to be
    ZEROED by the bounded fallback (implicit_timestepping: 1949 cells' routed
    water dropped each step). The exact block-factor rescue must solve it, set
    the sticky switch, and solve the next one directly.
    """
    from mpi4py import MPI

    if MPI.COMM_WORLD.Get_size() > 1:
        pytest.skip("serial standalone matrix")
    m = minimal_model
    m._dag_on = False          # the ILU primary + rescue path (cyclic blocks)
    assert m._ida_exact is False, "fresh model must start on the primary solver"
    _fresh_flow_ksps(m)
    A, b, x, exact = _chain_flow_system(3000)
    try:
        m._solve_KSP(True, A, b, x, fatal=False, seed=True)
        got = x.getArray()
        assert np.allclose(got, exact, rtol=1e-6), (
            "routing solve not recovered: max |err| %.3e" % np.abs(got - exact).max())
        assert m._ida_exact is True, "a successful rescue must switch to exact"
        # Next routing solve goes straight to the exact solver.
        x.set(0.0)
        b.copy(result=x)
        m._solve_KSP(True, A, b, x, fatal=False, seed=True)
        assert np.allclose(x.getArray(), exact, rtol=1e-6)
        assert m._ksp_exact_last.getIterationNumber() <= 2
    finally:
        A.destroy(); b.destroy(); x.destroy()


def test_stalled_primary_hands_over_to_exact_rescue(minimal_model):
    """
    Protects: flowplex._kspStallTest. On a long drainage chain fgmres(30) +
    ILU in mesh order stalls; the fatal discharge solve kept grinding its whole
    5000-iteration budget before the exact rescue (hours on a pre-filled
    500k-node surface, 2026-11-28). The stall test must stop the primary
    within about STALL_WINDOW iterations, and the rescue must solve it.
    """
    from mpi4py import MPI
    from gospl.tools.constants import STALL_WINDOW

    if MPI.COMM_WORLD.Get_size() > 1:
        pytest.skip("serial standalone matrix")
    m = minimal_model
    m._dag_on = False          # the ILU primary + rescue path (cyclic blocks)
    m._ida_exact = False
    _fresh_flow_ksps(m)
    A, b, x, exact = _chain_flow_system(20000)
    try:
        m._solve_KSP(True, A, b, x, fatal=True, seed=True)
        its = m._ksp_main.getIterationNumber()
        assert its <= STALL_WINDOW + 30, (
            "the stalled primary ran %d iterations before the rescue" % its)
        assert m._ida_exact is True, "the stall must hand over to the exact rescue"
        assert np.allclose(x.getArray(), exact, rtol=1e-6)
    finally:
        A.destroy(); b.destroy(); x.destroy()


def test_drainage_order_primary_solves_long_chain(minimal_model):
    """
    Protects: flowplex._DAGBlockPC (docs/DESIGN_DAG_SOLVER.md, D2). With the
    drainage-order solve as the primary, a long permuted chain (which the ILU
    primary stalls on) is solved exactly in one or two iterations, without the
    ILU primary and without turning on the sticky LU rescue.
    """
    from mpi4py import MPI

    if MPI.COMM_WORLD.Get_size() > 1:
        pytest.skip("serial standalone matrix")
    m = minimal_model
    m._dag_on = True
    m._ida_exact = False
    _fresh_flow_ksps(m)
    A, b, x, exact = _chain_flow_system(20000)
    try:
        m._solve_KSP(True, A, b, x, fatal=True, seed=True)
        assert np.allclose(x.getArray(), exact, rtol=1e-10)
        assert m._ksp_dag is not None and m._ksp_dag.getIterationNumber() <= 2
        assert m._ksp_main is None or m._ksp_main.getIterationNumber() == 0
        assert m._ida_exact is False
    finally:
        A.destroy(); b.destroy(); x.destroy()


def test_drainage_order_detects_a_cycle():
    """
    Protects: fortran dagorder/dagsweep. A drainage tree is ordered completely
    and swept exactly; a 2-cycle leaves rows unordered (the caller then keeps
    the LU / ILU path).
    """
    import scipy.sparse as sp
    from gospl._fortran import dagorder, dagsweep

    n = 2000
    rng = np.random.default_rng(3)
    rcv = np.minimum(np.arange(n) + 1 + rng.integers(0, 5, n), n - 1)
    rcv[-1] = n - 1
    W = sp.csr_matrix((np.where(rcv != np.arange(n), 0.5 + 0.5 * rng.random(n), 0.0),
                       (np.arange(n), rcv)), shape=(n, n))
    perm = rng.permutation(n)
    A = (sp.identity(n, format="csr") - W.T).tocsr()[perm][:, perm]
    A.sort_indices()
    b = rng.random(n)
    ia, ja = A.indptr.astype(np.int32), A.indices.astype(np.int32)
    order, nord = dagorder(ia, ja, A.data)
    assert nord == n
    x = dagsweep(ia, ja, A.data, order, nord, b)
    assert np.allclose(A @ x, b, rtol=1e-12, atol=1e-12)
    C = A.tolil()
    C[0, 1] = -0.5
    C[1, 0] = -0.5
    C = C.tocsr()
    C.sort_indices()
    _, nord2 = dagorder(C.indptr.astype(np.int32), C.indices.astype(np.int32), C.data)
    assert nord2 < n


def test_stall_test_only_stops_stagnating_routing_solves(minimal_model):
    """
    Protects: flowplex._kspStallTest. A converging residual is never stopped,
    a stagnating one is stopped once STALL_WINDOW iterations show less than a
    (1 - STALL_FACTOR) reduction, and nothing is stopped when the test is off
    (non-routing solves).
    """
    from gospl.tools.constants import STALL_WINDOW
    from gospl.flow.flowplex import STALL_REASON

    m = minimal_model

    def run(res, on=True):
        m._stall_on, m._stall_hist, m._stalled = on, {}, False
        for its, r in enumerate(res):
            reason = m._kspStallTest(None, its, r)
            if reason:
                m._stall_on = False
                return its, reason
        m._stall_on = False
        return None, 0

    conv = [1.0e6 * 0.98 ** k for k in range(3 * STALL_WINDOW)]
    assert run(conv) == (None, 0)
    flat = [1.0e6 * (1.0 - 1.0e-4 * k) for k in range(3 * STALL_WINDOW)]
    assert run(flat) == (STALL_WINDOW, STALL_REASON)
    assert m._stalled is True
    assert run(flat, on=False) == (None, 0)


def test_sediment_routing_solve_rescued_not_zeroed(minimal_model):
    """
    Protects: the upstream-integration sediment solves (`sedplex._getSedFlux`,
    vSed/vSedF/vSedP) are ROUTING solves and get the exact-factor rescue
    (`_solve_KSP(..., route=True)`).

    Silent failure prevented: they called `_solve_KSP(False, fMati, ...)`
    without a seed, so no rescue: on a fine global mesh (23.6M nodes, long
    drainage chains) the primary failed, the 500-iteration fallback could not
    reach the chain ends, and the WHOLE sediment flux was zeroed every step
    (sediment load 0, almost no deposition), reported as "0 isolated
    un-drained cell(s) ... benign" (fixed 2026-11-12; docs/dev/FIXED_BUGS.md).

    Invariant: (1) a 3000-cell permuted chain solved the way _getSedFlux calls
    it equals the exact solution; (2) every solve on `fMati` during a model
    step passes route=True.
    """
    from mpi4py import MPI

    if MPI.COMM_WORLD.Get_size() > 1:
        pytest.skip("serial standalone matrix")
    m = minimal_model
    _fresh_flow_ksps(m)
    A, b, x, exact = _chain_flow_system(3000)
    try:
        m._solve_KSP(False, A, b, x, route=True)
        got = x.getArray()
        assert got.any(), "sediment routing solve was zeroed"
        assert np.allclose(got, exact, rtol=1e-6), (
            "sediment routing solve wrong: max |err| %.3e" % np.abs(got - exact).max())
    finally:
        A.destroy(); b.destroy(); x.destroy()

    _fresh_flow_ksps(m)          # drop the 3000-row operators cached above
    calls = []
    orig = m._solve_KSP

    def spy(guess, matrix, vector1, vector2, fatal=False, seed=False, route=None):
        if matrix is getattr(m, "fMati", None):
            calls.append(route)
        return orig(guess, matrix, vector1, vector2, fatal=fatal, seed=seed, route=route)

    m._solve_KSP = spy
    try:
        m._getSedFlux()
    finally:
        del m._solve_KSP
    assert calls, "no solve on fMati in _getSedFlux"
    assert all(r is True for r in calls), calls


def test_singular_routing_solve_still_falls_back(minimal_model):
    """
    A genuinely singular region (2-cycles) must NOT be "rescued": the exact
    solver fails too and the sticky switch stays off. Since 2026-11 the small
    region is then made of local sinks and the solve repaired (see
    test_singular_routing_solve_repaired_not_zeroed), so the result is finite
    and keeps the source volume.
    """
    m = minimal_model
    _fresh_flow_ksps(m)
    A, b, x = _singular_flow_system(ncycles=20, rhs_all=True)
    try:
        m._solve_KSP(True, A, b, x, fatal=False, seed=True)
        assert m._ida_exact is False
        assert np.all(np.isfinite(x.getArray()))
        # x is a through-flux; the conserved quantity is what the sinks trap:
        # every source sits on a closed cycle, so all of it is ponded.
        from mpi4py import MPI
        assert m._routingPond is not None
        trapped = MPI.COMM_WORLD.allreduce(float(m._routingPond.sum()))
        assert abs(trapped - b.sum()) < 1e-8 * b.sum()
    finally:
        m._routingPond = None
        A.destroy(); b.destroy(); x.destroy()


def _chain_into_cycle_system(big=1.0):
    """N=1000 routing system: a 10-cell chain (200..209, b=1 each) drains into
    a closed 2-cycle (100 <-> 101); cell 500 is an isolated source (b=big)."""
    import petsc4py
    PETSc = petsc4py.PETSc
    N = 1000
    A = PETSc.Mat().create(PETSc.COMM_WORLD)
    A.setSizes(((None, N), (None, N)))
    A.setType("aij")
    A.setPreallocationNNZ((3, 3))
    A.setUp()
    lo, hi = A.getOwnershipRange()
    for gi in range(lo, hi):
        A.setValue(gi, gi, 1.0)
    edges = [(100, 101), (101, 100)] + [(i, i + 1) for i in range(200, 209)]
    edges.append((209, 100))
    for src, dst in edges:                  # row dst receives from column src
        if lo <= dst < hi:
            A.setValue(dst, src, -1.0)
    A.assemble()
    b = A.createVecLeft()
    b.set(0.0)
    for i in range(200, 210):
        if lo <= i < hi:
            b.setValue(i, 1.0)
    if lo <= 500 < hi:
        b.setValue(500, big)
    b.assemble()
    x = b.duplicate()
    b.copy(result=x)
    return A, b, x


def test_singular_routing_solve_repaired_not_zeroed(minimal_model):
    """
    Protects: flowplex._pondRoutingRegion. A non-fatal routing solve whose
    failure is confined to a few cells (a closed flow cycle) used to be
    DISCARDED whole (zeroed): on a 10 km global run (G 0.1) a 3-cell cycle
    dropped the first pass of the continental sediment cascade, about a
    quarter of that step's routed sediment. The cycle cells must instead
    become local sinks: everything else routes normally, and the sink keeps
    the volume flowing into it (here the 10-cell chain's 10 units).
    """
    from mpi4py import MPI
    m = minimal_model
    _fresh_flow_ksps(m)
    A, b, x = _chain_into_cycle_system()
    try:
        m._solve_KSP(True, A, b, x, fatal=False, seed=True)
        pond = m._routingPond               # owned rows, or None if zeroed
        lo, hi = x.getOwnershipRange()
        xa = x.getArray()

        def g(i):
            v = xa[i - lo] if lo <= i < hi else 0.0
            return MPI.COMM_WORLD.allreduce(v, op=MPI.SUM)

        assert pond is not None, "the solve was zeroed, not repaired"
        assert abs(g(209) - 10.0) < 1e-6, "chain end lost its routed volume"
        assert abs(g(500) - 1.0) < 1e-9, "isolated source lost"
        trapped = MPI.COMM_WORLD.allreduce(float(pond.sum()), op=MPI.SUM)
        assert abs(trapped - 10.0) < 1e-6, (
            "cycle should trap the chain's 10 units, got %g" % trapped)
    finally:
        m._routingPond = None
        A.destroy(); b.destroy(); x.destroy()


def test_singular_routing_solve_repaired_when_no_cell_flagged(minimal_model):
    """
    Protects: flowplex._pondRoutingRegion growing its region. When the flow
    entering a cycle is small next to ||b|| (here one source of 1e6 elsewhere),
    no cell exceeds the loose residual threshold (1e-3 ||b||) and the log read
    "0 un-drained cell(s) localised: its result is discarded (zeroed)" on a
    10 km global run, dropping the whole cascade pass, the big source with it.
    The repair must find the cycle at the solver's own tolerance and keep
    everything.
    """
    from mpi4py import MPI
    m = minimal_model
    _fresh_flow_ksps(m)
    A, b, x = _chain_into_cycle_system(big=1.0e6)
    try:
        m._solve_KSP(True, A, b, x, fatal=False, seed=True)
        pond = m._routingPond
        lo, hi = x.getOwnershipRange()
        xa = x.getArray()

        def g(i):
            v = xa[i - lo] if lo <= i < hi else 0.0
            return MPI.COMM_WORLD.allreduce(v, op=MPI.SUM)

        assert pond is not None, "the solve was zeroed, not repaired"
        assert abs(g(500) - 1.0e6) < 1e-3, "the large source was dropped"
        trapped = MPI.COMM_WORLD.allreduce(float(pond.sum()), op=MPI.SUM)
        assert abs(trapped - 10.0) < 1e-6, (
            "cycle should trap the chain's 10 units, got %g" % trapped)
    finally:
        m._routingPond = None
        A.destroy(); b.destroy(); x.destroy()


def test_routing_repair_reports_the_cells(minimal_model, capsys):
    """
    Protects: flowplex._reportRoutingRegion. When a mesh-sized routing solve
    needs the pond repair, the flagged cells must be printed with their
    input-mesh ids and upstream donors, so the un-drainable structure can be
    located on the mesh (the 10 km G 0.2 run failed on cells nobody could see).
    """
    import petsc4py
    PETSc = petsc4py.PETSc
    m = minimal_model
    try:
        _fresh_flow_ksps(m)
        n_loc = m.hGlobal.getLocalSize()
        A = PETSc.Mat().createAIJ(
            [(n_loc, PETSc.DECIDE), (n_loc, PETSc.DECIDE)], nnz=3,
            comm=PETSc.COMM_WORLD,
        )
        lo, hi = A.getOwnershipRange()
        for gi in range(lo, hi):
            A.setValue(gi, gi, 1.0)
        i, j = 0, 1                          # a 2-cycle on the first two rows
        if lo <= i < hi:
            A.setValue(i, j, -1.0)
        if lo <= j < hi:
            A.setValue(j, i, -1.0)
        A.assemble()
        b = m.hGlobal.duplicate()
        b.set(0.0)
        if lo <= 0 < hi:
            b.setValue(0, 1.0)
        if lo <= 5 < hi:
            b.setValue(5, 1.0)
        b.assemble()
        x = b.duplicate()
        b.copy(result=x)
        m._solve_KSP(True, A, b, x, fatal=False, seed=True)
        out = capsys.readouterr().out
        A.destroy(); b.destroy(); x.destroy()
    finally:
        m._routingPond = None
        m.destroy()
    assert "routing repair region" in out, out[-2000:]
    assert " node " in out and "donors [" in out, out[-2000:]


def test_no_flat_mfd_cycle_on_roundoff_plateau(minimal_model):
    """
    Protects: flowplex._routingSurface. The fill runs on ``h - level`` and is
    shifted back with ``lFill += level``; with ``level`` near the global
    minimum the round trip leaves 1-ulp noise between ``h`` and ``lFill``
    (14% of a global mesh 1 ulp below, 14% above). The flat router reads
    ``lFill`` and MFD read ``h``, so a flat cell was sent to a 1-ulp-higher
    neighbour that MFD sent straight back: closed 2-cell flow cycles that made
    the sediment cascade singular (10 km global run, 150 m DEM plateaus).
    No flat-routed cell's receiver may route back to it. (Clamping
    ``lFill >= h`` instead removed the cycles but split the plateaus into
    ~1e5 isolated flat sinks: do not reintroduce it.)
    """
    from mpi4py import MPI

    m = minimal_model
    try:
        h = m.hLocal.getArray().copy()
        land = h > 0.0
        assert land.sum() > 20
        ulp = np.nextafter(150.0, 200.0)
        h[land] = 150.0
        idx = np.where(land)[0]
        h[idx[::3]] = ulp                     # 1-ulp micro-relief on the plateau
        h[np.argmin(h)] = -5700.0             # deep minimum -> large shift
        m.hLocal.setArray(h)
        m.dm.localToGlobal(m.hLocal, m.hGlobal)
        m.dm.globalToLocal(m.hGlobal, m.hLocal)
        hl = m.hLocal.getArray().copy()

        m.fillElevation(sed=True)
        m._buildFlowDirection(hl)
        owned = m.inIDs == 1
        cyc = 0
        for i in np.where(owned & (m.wghtVal[:, 0] == 1.0)
                          & (m.rcvID[:, 0] == m.flatDirs))[0]:
            c = m.rcvID[i, 0]
            if c < 0 or c == i:
                continue
            back = (m.rcvID[c] == i) & (m.wghtVal[c] > 0.0)
            cyc += int(back.any())
        cyc = MPI.COMM_WORLD.allreduce(cyc, op=MPI.SUM)
        assert cyc == 0, "%d flat-routed cells are routed back to" % cyc
    finally:
        m.destroy()


def test_stale_warm_start_guess_is_reset(minimal_model):
    """
    Protects: flowplex._warmStartGuard. Callers that pass a scratch Vec as
    the solution start from whatever the last kernel left in it. On the first
    step of goSPL-examples glacial_erosion, _glacialMeltwater's tmp1 held a
    guess so far off that the KSP declared DIVERGED_DTOL before its first
    iteration (the system was the identity: no ice yet). A guess worse than
    zero (||b - A x0|| > ||b||) must be reset, and the solve must converge.
    """
    import petsc4py
    PETSc = petsc4py.PETSc
    m = minimal_model
    _fresh_flow_ksps(m)
    n = 2000
    A = PETSc.Mat().createAIJ([n, n], nnz=1, comm=PETSc.COMM_WORLD)
    lo, hi = A.getOwnershipRange()
    for i in range(lo, hi):
        A.setValue(i, i, 1.0)
    A.assemble()
    b = A.createVecLeft()
    b.set(3.0)
    for seed in (False, True):
        x = b.duplicate()
        x.set(1.0e15)                     # stale scratch content
        try:
            m._solve_KSP(True, A, b, x, fatal=False, seed=seed)
            assert m._ksp_main.getConvergedReason() > 0, (
                "seed=%s: stale guess not reset (reason %d)"
                % (seed, m._ksp_main.getConvergedReason()))
            assert np.allclose(x.getArray(), 3.0)
        finally:
            x.destroy()
    A.destroy(); b.destroy()


def test_zero_guess_routing_ignores_the_solution_vec(minimal_model):
    """
    Protects: flowplex._solve_KSP with guess=False on the drainage-order path
    (`_solveIDAExact`, which always warm-starts). A zero-guess routing solve
    must not depend on what its solution Vec held: `_routeLithologies` routes
    each lithology into the same Vec, so a lithology with no source started
    from the previous one's flux, failed the true-residual test (one
    `ksp_primary_failed` per step on goSPL-examples volcanic_field) and the
    others carried that flux as noise at the solve tolerance (2026-12-03).
    """
    import petsc4py
    PETSc = petsc4py.PETSc
    m = minimal_model
    _fresh_flow_ksps(m)
    n = 400                                   # one drainage chain: (I - W^T)
    A = PETSc.Mat().createAIJ([n, n], nnz=2, comm=PETSc.COMM_WORLD)
    lo, hi = A.getOwnershipRange()
    for i in range(lo, hi):
        A.setValue(i, i, 1.0)
        if i > 0:
            A.setValue(i, i - 1, -0.9)
    A.assemble()
    calls = []
    real = m._solveIDAExact

    def spy(*a, **k):
        r = real(*a, **k)
        calls.append(r)
        return r

    m._solveIDAExact = spy
    b = A.createVecLeft()
    x = b.duplicate()
    try:
        ref = None
        for src in (1.0, 0.0):
            b.set(src)
            outs = []
            for stale in (0.0, 1.0e14):
                x.set(stale)
                calls.clear()
                m._solve_KSP(False, A, b, x, route=True)
                assert calls and calls[0] is not None and calls[0] >= 0, (
                    "source %g, stale %g: drainage-order solve failed (%s)" % (src, stale, calls))
                outs.append(x.getArray().copy())
            np.testing.assert_array_equal(outs[0], outs[1])
            if src == 0.0:
                assert np.all(outs[0] == 0.0)
    finally:
        del m._solveIDAExact
        A.destroy(); b.destroy(); x.destroy()


def test_receiver_distances_match_their_receivers(incising_model):
    """
    Protects: fortran mfdreceivers (and mfdrcvrs). When a node has more
    downslope neighbours than flow directions, the slopes are quicksorted with
    the neighbour ids carried along, but the edge lengths `dst` were NOT, so
    `dist(k, n)` was the length of whichever neighbour sat in that slot of the
    (partition-dependent) FVnID order, sometimes not a receiver at all. The
    receivers and weights were right; the distances fed the wrong slope into
    every SPL eroder (distRcvi). Found by the 2026-10 parallel-invariance
    audit (glacial_erosion, flow_direction/input-mfd).

    On a flat mesh every stored receiver distance must equal the Euclidean
    distance from the node to that receiver.
    """
    m = incising_model
    assert m.flatModel
    xy = m.lcoords
    rcv, w, d = m.rcvIDi, m.wghtVali, m.distRcvi
    k = np.repeat(np.arange(m.lpoints)[:, None], rcv.shape[1], axis=1)
    use = (w > 0) & (rcv != k) & (m.inIDs == 1)[:, None]
    assert use.any()
    # the sort branch must be exercised: nodes using every flow direction
    assert ((w > 0).sum(axis=1) == rcv.shape[1]).any()
    true = np.linalg.norm(xy[k[use]] - xy[rcv[use]], axis=1)
    bad = ~np.isclose(d[use], true, rtol=1e-9, atol=1e-9)
    assert not bad.any(), (
        "%d of %d receiver distances do not match their receiver (max rel err %.2e)"
        % (bad.sum(), use.sum(), np.max(np.abs(d[use] - true) / true)))


def test_landlocked_lowest_point_is_filled(tmp_path, monkeypatch):
    """
    Protects: on a flat model with the sea below the whole mesh, the lowest
    point is the bottom of a closed basin, not an outlet. The depression fill
    took `max(minh, sealevel + oFill)` as its level, so that point became a
    fill seed: every basin draining to it emptied through it, it was never
    filled and, with subsidence, became an ever deeper hole (a rift basin:
    -461 m against -62 m around it after 3 Myr, 2026-11-25). The open edges
    are the outlets of a landlocked model.
    """
    from mpi4py import MPI
    from gospl.model import Model
    from gospl.flow.flowplex import FAMesh
    from _helpers import FIXTURES_DIR

    d = dict(np.load(FIXTURES_DIR / "flatbig.npz"))
    xy = d["v"][:, :2]
    c = 0.5 * (xy.min(axis=0) + xy.max(axis=0))
    r2 = ((xy - c) ** 2).sum(axis=1)
    d["z"] = 100.0 + 1.0e-5 * r2                  # a bowl: lowest at the centre
    np.savez(tmp_path / "bowl.npz", **d)
    text = (FIXTURES_DIR / "flat_wall.yml").read_text()
    text = text.replace("['flatbig','v','c','z']", "['bowl','v','c','z']")
    text = text.replace("bc: 'wwww'", "bc: 'oooo'").replace("position: -1000.", "position: -10000.")
    text = text.replace("dir: 'flat_wall'", "dir: 'bowl_out'")
    (tmp_path / "bowl.yml").write_text(text)
    monkeypatch.chdir(tmp_path)
    m = Model("bowl.yml", verbose=False, showlog=False)
    try:
        FAMesh.flowAccumulation(m)
        h = m.hLocal.getArray()
        own = m.inIDs == 1
        hmin = MPI.COMM_WORLD.allreduce(float(h[own].min()), op=MPI.MIN)
        at_min = own & (h <= hmin + 1.0e-9)
        # the bowl's bottom is in a depression, filled well above itself
        ok = bool((m.pitIDs[at_min] > -1).all() and (m.lFill[at_min] > h[at_min] + 1.0).all())
        assert MPI.COMM_WORLD.allreduce(ok, op=MPI.LAND)
    finally:
        m.destroy()


def test_losing_stream_evaporates_lake_spill(tmp_path, monkeypatch):
    """
    Protects: in the losing-stream mode (`evap_stream`), the water a lake
    spills evaporates on its way downstream (`FAMesh._losingSpillSolve`).

    Silent failure prevented: the spill was routed by a plain linear solve,
    so below a lake a river kept its whole discharge across any arid cell
    (the Nile below Lake Nasser kept 3,100 m3/s across the Egyptian desert
    in a global run, 2026-12-04). A ramp draining west, a bowl in the wet
    east half (no evaporation) that fills and spills, an arid west half
    (evaporation 50 m/yr, rain 1 m/yr): the source-side mode delivers all
    the spill to the open west edge, the losing-stream mode must lose nearly
    all of it.
    """
    from mpi4py import MPI
    from gospl.model import Model
    from _helpers import FIXTURES_DIR

    d = dict(np.load(FIXTURES_DIR / "flatbig.npz"))
    x, y = d["v"][:, 0], d["v"][:, 1]
    bowl = 5.0 * np.exp(-((x - 12000.0) ** 2 + (y - 8000.0) ** 2) / 2000.0 ** 2)
    d["z"] = 100.0 + 1.0e-3 * x - bowl
    np.savez(tmp_path / "ramp.npz", **d)
    np.savez(tmp_path / "evap.npz", e=np.where(x < 8000.0, 50.0, 0.0))
    out = {}
    for stream in (False, True):
        text = (FIXTURES_DIR / "flat_wall.yml").read_text()
        text = text.replace("['flatbig','v','c','z']", "['ramp','v','c','z']")
        text = text.replace("bc: 'wwww'", "bc: 'wwwo'")
        text = text.replace("    uniform: 1.\n", "    uniform: 1.\n    evap_map: ['evap','e']\n"
                            + ("    evap_stream: True\n" if stream else ""))
        text = text.replace("dir: 'flat_wall'", "dir: 'ramp_%d'" % stream)
        (tmp_path / "ramp.yml").write_text(text)
        monkeypatch.chdir(tmp_path)
        m = Model("ramp.yml", verbose=False, showlog=False)
        try:
            assert m.evapStream is stream
            m.applyForces()
            m.flowAccumulation()
            if len(m.pitParams) == 0:
                pytest.skip("the bowl is not a depression on this mesh")
            own = (m.inIDs == 1) & (m.lcoords[:, 0] < 1.0)
            out[stream] = MPI.COMM_WORLD.allreduce(
                float(m.FAL.getArray()[own].sum()), op=MPI.SUM)
        finally:
            m.destroy()
    assert out[False] > 0.0, "the lake does not spill to the west edge"
    # the arid half can evaporate far more than the flow (50 m/yr over half
    # the domain): the spill must be nearly all gone. Without the spill
    # evaporation only what the main solve routes is lost (0.36 left).
    assert out[True] < 0.2 * out[False], out


def test_losing_stream_water_budget_closes(tmp_path, monkeypatch):
    """
    Protects: the losing-stream sink is taken only from water that reaches
    a cell (`FAMesh._arrivingWater`), so rain = outflow + evaporation.

    Silent failure prevented: the Picard loop estimated the arriving water
    as `q + s` from the clipped discharge, so a cell left dry kept the sink
    of the previous pass (q = 0 gave arriving = s). Its capacity counted as
    used and as evaporated although no water reached it: `evapLoss` booked
    phantom evaporation, and the lake-spill passes found no capacity left
    downstream (the Nile kept 3,860 m3/s from Aswan to the delta in a
    global run, 2026-12-04). A ramp draining west, rain 1 m/yr, evaporation
    50 m/yr in the west half: the rivers dry out there, and the budget must
    close.
    """
    from mpi4py import MPI
    from gospl.model import Model
    from _helpers import FIXTURES_DIR

    d = dict(np.load(FIXTURES_DIR / "flatbig.npz"))
    x = d["v"][:, 0]
    d["z"] = 100.0 + 1.0e-3 * x
    np.savez(tmp_path / "ramp.npz", **d)
    np.savez(tmp_path / "evap.npz", e=np.where(x < 8000.0, 50.0, 0.0))
    text = (FIXTURES_DIR / "flat_wall.yml").read_text()
    text = text.replace("['flatbig','v','c','z']", "['ramp','v','c','z']")
    text = text.replace("bc: 'wwww'", "bc: 'wwwo'")
    text = text.replace("    uniform: 1.\n", "    uniform: 1.\n    evap_map: ['evap','e']\n"
                        "    evap_stream: True\n")
    text = text.replace("dir: 'flat_wall'", "dir: 'ramp_budget'")
    (tmp_path / "ramp.yml").write_text(text)
    monkeypatch.chdir(tmp_path)
    m = Model("ramp.yml", verbose=False, showlog=False)
    try:
        m.applyForces()
        m.evapLoss = 0.0
        m._evapPassLoss = 0.0
        m.flowAccumulation()
        own = m.inIDs == 1
        # the only depressions are single nodes in the corners of the open
        # west edge; fillFA holds their inflow (FA is zero on lake cells)
        pit = own & (m.pitIDs > -1)
        assert MPI.COMM_WORLD.allreduce(bool((m.lcoords[pit, 0] > 1.0).any()),
                                        op=MPI.LOR) is False
        S = lambda a: MPI.COMM_WORLD.allreduce(float(a[own].sum()), op=MPI.SUM)
        rain = S(m.bL.getArray())                              # m3/yr
        west = own & (m.lcoords[:, 0] < 1.0)
        out = MPI.COMM_WORLD.allreduce(float(m.fillFAL.getArray()[west].sum()),
                                       op=MPI.SUM)
        evap = m.evapLoss / m.dt
        cap = S(m.evapVal * m.larea)
    finally:
        m.destroy()
    assert cap > 5.0 * rain, "the arid half must be able to dry the rivers"
    # phantom evaporation (before the fix) made evap several times the rain
    assert abs(rain - out - evap) <= 1.0e-3 * rain, (rain, out, evap)


@pytest.mark.parametrize("ratio", [0.5, 2.0])
def test_lake_evaporation_not_counted_twice(minimal_model, ratio):
    """
    Protects: `FAMesh._potentialLakeEvap` debits only what a lake cell has
    not already evaporated.

    Silent failure prevented: every cell first loses min(P, E) * area to the
    channel evaporation; the lake budget then removed the full E * area of
    every depression cell again from the water reaching the lake, so a lake
    evaporated up to 2E. In a wet basin (P > E, the Congo in an IPSL run,
    P - E = +1.1 m/yr) the lakes lost water they should have kept and never
    spilled to the sea. Now, with uniform P and E: P > E gives no extra lake
    evaporation; E > P gives exactly sum((E - P) * area * dt) over the lake
    cells.
    """
    import pandas as pd
    from mpi4py import MPI

    m = minimal_model
    if m.raindata is None or pd.isnull(m.raindata.at[0, "rUni"]):
        pytest.skip("minimal.yml rain is not uniform")
    rain = float(m.raindata.at[0, "rUni"])
    m.evapdata = pd.DataFrame([{"start": 0.0, "eUni": ratio * rain, "eMap": None, "eKey": None}])
    m.evapNb, m.evapVal, m.evapMesh, m.evapLoss = -1, None, None, 0.0
    m.applyForces()
    m.flowAccumulation()
    if len(m.pitParams) == 0:
        pytest.skip("no depression on the fixture mesh")
    budget = m._potentialLakeEvap()
    land = (m.pitIDs >= 0) & (m.inIDs == 1)
    if ratio < 1.0:
        assert np.all(budget <= 1.0e-9 * max(1.0, rain)), (
            "P > E: lakes must not evaporate more (max extra %.3e m3)" % budget.max())
    else:
        rainCell = m.rainVal * m.larea
        expect = np.maximum(m.evapVal * m.larea - rainCell, 0.0)[land].sum() * m.dt
        expect = MPI.COMM_WORLD.allreduce(expect, op=MPI.SUM)
        assert budget.sum() == pytest.approx(expect, rel=1.0e-9), (budget.sum(), expect)


def test_equilibrium_lake_level_unit():
    """
    Protects: `FAMesh._equilibriumLakeLevel`.

    A depression whose inflow does not exceed its evaporation at the sill
    holds a closed lake at the level where the evaporation of the flooded
    cells equals the inflow, capped at the level the step's inflow fills.
    Before, such a lake evaporated all its inflow and was shown dry.
    """
    from gospl.flow.flowplex import FAMesh

    f = FAMesh.__new__(FAMesh)
    # one depression: sill at 100 m, depth 50 m -> levels 60, 70, 80, 90, 100
    f.pitParams = np.array([[1.0e9, 100.0, 50.0]])
    f.filled_lvl = np.array([[60.0, 70.0, 80.0, 90.0, 100.0]])
    curve = np.array([[1.0e6, 2.0e6, 4.0e6, 8.0e6, 1.6e7]])      # evaporation at each level
    # a large depression: the step's inflow fills it well above the balance
    f.filled_vol = np.array([[1.0e5, 2.0e5, 4.0e5, 8.0e5, 1.0e9]])
    # inflow 3e6 (evaporation-limited): between 70 (2e6) and 80 (4e6) -> 75 m
    assert f._equilibriumLakeLevel(np.array([3.0e6]), curve)[0] == pytest.approx(75.0)
    # inflow above the sill evaporation: spills, not a closed lake
    assert np.isnan(f._equilibriumLakeLevel(np.array([2.0e7]), curve)[0])
    # volume-limited: balance at 92.5 m, but 1e7 of inflow fills only to 60 m
    f.filled_vol = np.array([[1.0e7, 4.0e7, 9.0e7, 1.6e8, 1.0e9]])
    assert f._equilibriumLakeLevel(np.array([1.0e7]), curve)[0] == pytest.approx(60.0)


def test_closed_lakes_are_not_dry(minimal_model):
    """
    Protects: closed (evaporation-balanced) lakes stand at their equilibrium
    level in `waterFilled`, end to end.

    Evaporation 50x the rain on depression cells only (none elsewhere): the
    catchments deliver their rain, the lake surfaces evaporate it. Before,
    every non-spilling depression was dry (waterFilled = 0); now the closed
    lakes have water, and the evaporation of each at its level balances its
    inflow (all of it evaporates: no water leaves a closed depression).
    """
    import pandas as pd

    m = minimal_model
    if m.raindata is None or pd.isnull(m.raindata.at[0, "rUni"]):
        pytest.skip("minimal.yml rain is not uniform")
    m.applyForces()
    m.flowAccumulation()                       # find the depressions
    if len(m.pitParams) == 0:
        pytest.skip("no depression on the fixture mesh")
    rain = float(m.raindata.at[0, "rUni"])
    evap = np.where(m.pitIDs >= 0, 50.0 * rain, 0.0)
    m.evapdata = pd.DataFrame([{"start": 0.0, "eUni": None, "eMap": None, "eKey": None}])
    m.evapVal = evap
    m.evapLoss = 0.0
    m.flowAccumulation()
    from mpi4py import MPI
    depth = MPI.COMM_WORLD.allreduce(float(np.max(m.waterFilled)), op=MPI.MAX)
    assert depth > 0.0, "closed lakes are dry"


@pytest.mark.parametrize("stream", [False, True])
def test_lake_evaporates_water_spilled_from_upstream(stream, tmp_path, monkeypatch):
    """
    Protects: a lake evaporates the water upstream lakes spill into it in the
    later passes of the overspill cascade, from what is left of its budget
    (`FAMesh._distributeDownstream`, `_lakeEvapLeft`).

    Silent failure prevented: the lake budget was debited only on the first
    pass (the catchment's own runoff) and the rest was dropped, so water
    spilled from an upstream depression crossed an evaporating lake
    untouched. In the global runs Lake Turkana spilled the Omo into the Nile
    through the Sobat (Sobat 1013 m3/s at Nasir against 429, Nile 4270 m3/s
    at Aswan; 2026-12-05). A ramp draining west, rain only on its east part,
    a wet bowl there that fills and spills westwards into an arid lake that
    can evaporate ten times the domain's rain: nothing may reach the west
    edge (23 % of the rain did in the default mode; this small case does not
    leak in the losing-stream mode, the global run did: one flow
    accumulation from its 20 kyr state, Sobat 1013 -> 393 m3/s).
    """
    from mpi4py import MPI
    from gospl.model import Model
    from _helpers import FIXTURES_DIR

    d = dict(np.load(FIXTURES_DIR / "flatbig.npz"))
    x, y = d["v"][:, 0], d["v"][:, 1]
    up = 5.0 * np.exp(-((x - 12000.0) ** 2 + (y - 8000.0) ** 2) / 1500.0 ** 2)
    dn = 8.0 * np.exp(-((x - 4000.0) ** 2) / 1500.0 ** 2 - (y - 8000.0) ** 2 / 6000.0 ** 2)
    d["z"] = 100.0 + 1.0e-3 * x - up - dn
    np.savez(tmp_path / "ramp.npz", **d)
    np.savez(tmp_path / "rain.npz", r=np.where(x > 6500.0, 1.0, 0.0))
    np.savez(tmp_path / "evap.npz", e=np.where(dn > 0.5, 50.0, 0.0))
    text = (FIXTURES_DIR / "flat_wall.yml").read_text()
    text = text.replace("['flatbig','v','c','z']", "['ramp','v','c','z']")
    text = text.replace("bc: 'wwww'", "bc: 'wwwo'")
    text = text.replace("    uniform: 1.\n", "    map: ['rain','r']\n    evap_map: ['evap','e']\n"
                        + ("    evap_stream: True\n" if stream else ""))
    text = text.replace("dir: 'flat_wall'", "dir: 'chain_%d'" % stream)
    (tmp_path / "ramp.yml").write_text(text)
    monkeypatch.chdir(tmp_path)
    m = Model("ramp.yml", verbose=False, showlog=False)
    try:
        m.applyForces()
        m.flowAccumulation()
        if len(m.pitParams) < 2:
            pytest.skip("the two bowls are not depressions on this mesh")
        own = m.inIDs == 1
        S = lambda a: MPI.COMM_WORLD.allreduce(float(a), op=MPI.SUM)
        rain = S(m.bL.getArray()[own].sum())
        west = own & (m.lcoords[:, 0] < 1.0)
        out = S(m.fillFAL.getArray()[west].sum())
        lake = own & (np.exp(-((m.lcoords[:, 0] - 4000.0) ** 2) / 1500.0 ** 2
                             - (m.lcoords[:, 1] - 8000.0) ** 2 / 6000.0 ** 2) > 0.1)
        budget = S((m.evapVal * m.larea)[lake].sum())
    finally:
        m.destroy()
    assert budget > 5.0 * rain, "the lake must be able to evaporate all the rain"
    assert out <= 1.0e-4 * rain, (out, rain)


def _landlocked_case(tmp_path, monkeypatch, connected, tag):
    """Landlocked-basin case (`_helpers.write_landlocked_case`): sea at 0 m
    along the open west edge, bowl B closed by land above sea level, bowl C
    linked to the sea by a channel. Returns the model after one flow
    accumulation (caller destroys it)."""
    from gospl.model import Model
    from _helpers import write_landlocked_case

    name = write_landlocked_case(tmp_path, connected, tag)
    monkeypatch.chdir(tmp_path)
    m = Model(name, verbose=False, showlog=False)
    m.applyForces()
    m.flowAccumulation()
    return m


def _at(m, x0, y0):
    """Value getter at the node nearest (x0, y0), reduced over ranks."""
    from mpi4py import MPI
    own = m.inIDs == 1
    dist = np.hypot(m.lcoords[:, 0] - x0, m.lcoords[:, 1] - y0)
    dist = np.where(own, dist, np.inf)
    i = int(np.argmin(dist))
    best = MPI.COMM_WORLD.allreduce((float(dist[i]), MPI.COMM_WORLD.rank), op=MPI.MINLOC)

    def get(arr):
        v = float(arr[i]) if MPI.COMM_WORLD.rank == best[1] else 0.0
        return MPI.COMM_WORLD.allreduce(v, op=MPI.SUM)
    return get, i, MPI.COMM_WORLD.rank == best[1]


def test_connected_sea_survives_a_deep_hole(tmp_path, monkeypatch):
    """
    Protects: the seeds of the depression fill of a global mesh with
    ``sea: connected`` (``PITFill._fillLevel``, ``sea: seed_depth``). The
    lowest point used to be the only seed: a single hole deeper than the
    deepest trench (a glacial-till spike that collapsed to -13.7 km on a
    continent's edge, 2026-12-10) seeded the fill from land, the ocean behind
    a sill above sea level became a lake, and the pelagic rain, carbonate and
    gravity currents stopped. Every cell deeper than ``seed_depth`` (-3000 m)
    now seeds the fill. A sphere: ocean at -4000 m, a continent at +500 m with
    a -12 km hole and a basin 500 m below sea level behind its rim; the ocean
    must stay sea and the basin a lake.
    """
    from scipy.spatial import ConvexHull
    from gospl.model import Model

    n, R = 3000, 6378137.0
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n)
    th = np.pi * (1 + 5 ** 0.5) * k
    u = np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
    v = R * u
    cells = ConvexHull(v).simplices.astype(np.int32)
    ang = lambda c: np.degrees(np.arccos(np.clip(u @ np.asarray(c, float), -1, 1)))
    z = np.full(n, -4000.0)
    z[ang([0, 0, 1]) < 40.0] = 500.0                       # continent
    basin = ang([np.sin(np.radians(15)), 0, np.cos(np.radians(15))]) < 8.0
    z[basin] = -500.0                                      # landlocked basin
    hole = int(np.argmin(ang([-np.sin(np.radians(20)), 0, np.cos(np.radians(20))])))
    z[hole] = -12000.0                                     # the deepest point, on land
    np.savez(tmp_path / "sph.npz", v=v, c=cells, z=z)
    (tmp_path / "sph.yml").write_text("""name: deep hole
domain:
    npdata: ['sph','v','c','z']
    flowdir: 5
time:
    start: 0.
    end: 2500.
    tout: 2500.
    dt: 2500.
spl:
    K: 1.e-12
    d: 0.
    m: 0.5
sea:
    position: 0.
    connected: True
climate:
  - start: 0.
    uniform: 1.
output:
    dir: 'out'
""")
    monkeypatch.chdir(tmp_path)
    m = Model("sph.yml", verbose=False, showlog=False)
    try:
        m.applyForces()
        m.flowAccumulation()
        from mpi4py import MPI
        h = m.hLocal.getArray()
        own = m.inIDs == 1
        ll = m._landlocked(h)
        ocean = own & (h < -3500.0)
        lake = own & (h > -600.0) & (h < -400.0)
        S = lambda b: MPI.COMM_WORLD.allreduce(int(b.sum()), op=MPI.SUM)
        nocean, nll_ocean = S(ocean), S(ocean & ll)
        nlake, nll_lake = S(lake), S(lake & ll)
    finally:
        m.destroy()
    assert nocean > 1000 and nlake > 0
    assert nll_ocean == 0, "the ocean became a lake (%d of %d cells)" % (nll_ocean, nocean)
    assert nll_lake == nlake, "the basin behind its rim is not a lake"


@pytest.mark.parametrize("connected", [False, True])
def test_landlocked_basin_is_a_lake(connected, tmp_path, monkeypatch):
    """
    Protects: with ``sea: connected`` a basin below sea level closed by a sill
    above it is a lake whose closed level follows its evaporation balance,
    below sea level; a basin linked to the sea is sea (`PITFill._landlocked`,
    `_fillLevel`, the true depth in `_pitInformation`).

    Silent failure prevented: the depression tables started at sea level
    (the cells below it clipped to it), so the evaporation-balanced level of
    a landlocked basin could not fall below sea level: the Caspian stood at
    +3.6 m over 715,000 km2 instead of about -28 m (2026-12-06). Without the
    option this stays the behaviour (checked here), so earlier runs are
    unchanged.
    """
    m = _landlocked_case(tmp_path, monkeypatch, connected, "c%d" % connected)
    try:
        get, i, mine = _at(m, 11000.0, 4500.0)
        hB = get(m.hLocal.getArray())
        levelB = hB + get(m.waterFilled)            # waterFilled is the lake depth
        # evaporation balance of the closed lake B (`_lakeLevelExact`): the
        # lowest level whose flooded cells evaporate the water it received
        from mpi4py import MPI
        pit = int(get(m.pitIDs.astype(float)))
        cap = m.evapVal * m.larea
        if getattr(m, "_evapTaken", None) is not None:
            cap = np.maximum(cap - m._evapTaken, 0.0)
        cap = cap * m.dt
        inB = (m.pitIDs == pit) & (m.inIDs == 1)
        hh = m.hLocal.getArray()

        def evap(level):
            return MPI.COMM_WORLD.allreduce(float(cap[inB & (hh < level)].sum()), op=MPI.SUM)
        evB, evBelow = evap(levelB), evap(levelB - 1.0e-6)
        water = float(m._lakeWater[pit]) if getattr(m, "_lakeWater", None) is not None else 0.0
        getC, iC, mineC = _at(m, 11000.0, 12000.0)
        seaC = getC(np.isin(np.arange(m.lpoints), m.seaID).astype(float))
        seaB = get(np.isin(np.arange(m.lpoints), m.seaID).astype(float))
        m.getHillslope()
        hsB = get(np.isin(np.arange(m.lpoints), m.seaID).astype(float))
        hsC = getC(np.isin(np.arange(m.lpoints), m.seaID).astype(float))
    finally:
        m.destroy()
    assert hB < -40.0
    assert seaC == 1.0 and hsC == 1.0, "the bowl linked to the sea is sea"
    if connected:
        assert seaB == 0.0, "the landlocked bowl is not sea in the flow routing"
        assert hB < levelB < -1.0, ("a lake whose balance is below sea level", hB, levelB)
        assert hsB == 0.0, "a lake floor is not marine for the hillslopes"
        # the level is solved on the cells (_lakeLevelExact), not
        # interpolated in the 5-level table spanning the whole bowl
        assert water > 0.0
        assert evBelow < water <= evB, ("not the evaporation level", evBelow, water, evB)
    else:
        # without the option the deepest cell of the flat model seeds the
        # fill and every cell below sea level is marine for the hillslopes
        assert hsB == 1.0


def test_dry_depression_cells_keep_their_discharge(tmp_path, monkeypatch):
    """
    Protects: the cells of a depression that a lake does not cover (above a
    partly filled or an evaporation-closed lake, below the spill) keep their
    discharge. The end of `flowAccumulation` zeroed the discharge where
    `hl <= waterFilled + FILL_LEVEL_TOL` inside a depression, and a dry cell
    keeps `waterFilled = hl`, so every slope draining into such a lake had no
    discharge and never eroded (a rift's inner escarpments, 2026-12-15).

    A bowl with open edges and the sea below it (a landlocked basin): its
    depression is the whole bowl, up to the edges. Evaporation of 20 m/yr
    within 3 km of the centre closes the lake there (it evaporates more than
    the bowl's rain); the slopes beyond 5 km are dry and have no evaporation,
    so their discharge is at least their own rain.
    """
    from mpi4py import MPI
    from gospl.model import Model
    from gospl.flow.flowplex import FAMesh
    from _helpers import FIXTURES_DIR

    d = dict(np.load(FIXTURES_DIR / "flatbig.npz"))
    xy = d["v"][:, :2]
    c = 0.5 * (xy.min(axis=0) + xy.max(axis=0))
    r = np.sqrt(((xy - c) ** 2).sum(axis=1))
    d["z"] = 100.0 + 1.0e-2 * r                   # a cone: lowest at the centre
    np.savez(tmp_path / "bowl.npz", **d)
    np.savez(tmp_path / "evap.npz", e=np.where(r < 3000.0, 20.0, 0.0))
    text = (FIXTURES_DIR / "flat_wall.yml").read_text()
    text = text.replace("['flatbig','v','c','z']", "['bowl','v','c','z']")
    text = text.replace("bc: 'wwww'", "bc: 'oooo'").replace("position: -1000.", "position: -10000.")
    text = text.replace("    uniform: 1.\n", "    uniform: 1.\n    evap_map: ['evap','e']\n")
    text = text.replace("dir: 'flat_wall'", "dir: 'bowl_out'")
    (tmp_path / "bowl.yml").write_text(text)
    monkeypatch.chdir(tmp_path)
    m = Model("bowl.yml", verbose=False, showlog=False)
    try:
        m.applyForces()
        FAMesh.flowAccumulation(m)
        own = m.inIDs == 1
        h = m.hLocal.getArray()
        fa = m.FAL.getArray()
        rlocal = np.sqrt(((m.lcoords[:, :2] - c) ** 2).sum(axis=1))
        # the bowl's depression: the pit of its lowest point (single-node
        # pits of the irregular fixture mesh are full lakes at their spill)
        hmin = MPI.COMM_WORLD.allreduce(float(h[own].min()), op=MPI.MIN)
        at_min = own & (h <= hmin + 1.0e-9)
        pid = MPI.COMM_WORLD.allreduce(int(m.pitIDs[at_min].max()) if at_min.any() else -1, op=MPI.MAX)
        assert pid > -1, "the bowl's bottom is not in a depression"
        inpit = own & (m.pitIDs == pid)
        dry = inpit & (m.waterFilled <= 1.0e-6) & (rlocal > 5000.0)
        wet = inpit & (m.waterFilled > 1.0e-6)
        ndry = MPI.COMM_WORLD.allreduce(int(dry.sum()), op=MPI.SUM)
        nwet = MPI.COMM_WORLD.allreduce(int(wet.sum()), op=MPI.SUM)
        assert ndry > 0 and nwet > 0, "the fixture needs a closed lake and dry depression cells"
        # own rain at least (m3/yr): the discharge of a dry cell
        low = dry & (fa < 0.5 * m.larea * 1.0)
        nlow = MPI.COMM_WORLD.allreduce(int(low.sum()), op=MPI.SUM)
        assert nlow == 0, "%d of %d dry depression cells have no discharge" % (nlow, ndry)
    finally:
        m.destroy()


def _fibonacci_sphere(tmp_path, n):
    """A Fibonacci sphere of ``n`` nodes triangulated by its convex hull, flat
    at -4000 m, and a one-step input file: ``tmp_path/fib.yml``."""
    from scipy.spatial import ConvexHull

    R = 6378137.0
    k = np.arange(n) + 0.5
    th = np.arccos(1.0 - 2.0 * k / n)
    ph = np.pi * (1.0 + 5.0 ** 0.5) * k
    v = R * np.c_[np.cos(ph) * np.sin(th), np.sin(ph) * np.sin(th), np.cos(th)]
    cells = ConvexHull(v).simplices.astype(np.int32)
    np.savez(tmp_path / "fib.npz", v=v, c=cells, z=np.full(n, -4000.0))
    (tmp_path / "fib.yml").write_text("""name: fibonacci sphere
domain:
    npdata: ['fib','v','c','z']
    flowdir: 5
time:
    start: 0.
    end: 1.e4
    tout: 1.e4
    dt: 1.e4
spl:
    K: 1.e-6
    d: 0.
    m: 0.5
sea:
    position: 0.
climate:
  - start: 0.
    uniform: 1.
output:
    dir: 'out'
""")
    return R


@pytest.mark.slow
def test_right_angled_triangles_have_a_voronoi_area(tmp_path, monkeypatch):
    """
    Protects: a node whose mesh triangles are right-angled has its full
    finite-volume (Voronoi) area on a sphere (Fortran ``striarea``, called by
    ``definetin``).

    Silent failure prevented: a right triangle's circumcentre is the midpoint
    of its hypotenuse, so the sub-triangle (node, edge midpoint, circumcentre)
    that ``definetin`` adds to the node's area is flat, and the spherical
    excess formula gave 0/0 = NaN. The node's area became NaN, then 1 m2 in
    Python (3e9 m2 in truth), with no neighbour links: on the 163,842-node
    Fibonacci sphere (locally square near the equator) 40 such nodes made the
    linear hillslope matrix singular and the elevation reached 1e21 m in one
    step, then NaN (the ASPECT plume/slab pilots, 2026-12-15). Now these
    sub-triangles have zero area: every area is positive and they tile the
    sphere.
    """
    from gospl.model import Model
    from mpi4py import MPI

    R = _fibonacci_sphere(tmp_path, 163842)
    monkeypatch.chdir(tmp_path)
    m = Model("fib.yml", verbose=False, showlog=False)
    try:
        own = m.inIDs == 1
        area = m.larea[own]
        amin = MPI.COMM_WORLD.allreduce(float(area.min()), op=MPI.MIN)
        tot = MPI.COMM_WORLD.allreduce(float(area.sum()), op=MPI.SUM)
        nnan = MPI.COMM_WORLD.allreduce(int(m._areaNaN[own].sum()), op=MPI.SUM)
    finally:
        m.destroy()
    assert nnan == 0
    assert amin > 0.5 * 4.0 * np.pi * R ** 2 / 163842
    assert abs(tot / (4.0 * np.pi * R ** 2) - 1.0) < 1.0e-4


def test_mesh_with_unusable_cell_areas_is_rejected(tmp_path, monkeypatch):
    """
    Protects: goSPL stops at start-up with an input-mesh error naming the
    nodes when a node's finite-volume area is undefined, not positive or tiny
    (`UnstMesh._checkMeshAreas`, `MESH_AREA_REL_MIN`).

    Silent failure prevented: an undefined area was set to 1 m2 without a
    word, and the run blew up a few steps later, far from the cause (in a
    coupled ASPECT job it hung or inverted ASPECT's mesh).
    """
    from gospl.model import Model

    _fibonacci_sphere(tmp_path, 3000)
    monkeypatch.chdir(tmp_path)
    m = Model("fib.yml", verbose=False, showlog=False)
    try:
        m._checkMeshAreas()                    # a good mesh passes
        i = m.glIDs[0]
        node = int(m.locIDs[i])
        m._areaNaN[i] = True
        with pytest.raises(ValueError, match="input-mesh node %d " % node):
            m._checkMeshAreas()
        m._areaNaN[i] = False
        m.larea[i] = 1.0                       # tiny against ~1.7e10 m2
        with pytest.raises(ValueError, match="no usable finite-volume"):
            m._checkMeshAreas()
    finally:
        m.destroy()
