"""
Sediment routing and marine deposition: mass conservation, marine diffusion, oFill.

Protects: AGENTS.md > Fixed (marine leak, steep-bathymetry clamp, oFill).

Split out of the former tests/test_regression.py. Run this group alone with
`pytest -m sediment`; see tests/README.md for the marker list.
"""

from __future__ import annotations

import numpy as np
import pytest

# Skip the whole module (rather than erroring at collection) when the
# goSPL runtime stack is not installed.
pytest.importorskip(
    "gospl.tools.inputparser",
    reason="goSPL runtime deps (petsc4py / ruamel.yaml / scipy) not installed",
)

pytestmark = [pytest.mark.sediment]


# ---------------------------------------------------------------------------
# TEST 6 - True mass conservation on a closed sphere
# ---------------------------------------------------------------------------


# @pytest.mark.xfail(
#     strict=True,
#     reason=(
#         "Discovered 2026-06 on a global sphere fixture: ~25% of "
#         "redistributed sediment vanishes per run, with dV_surface == "
#         "dV_cumED (h<->cumED sync is correct). Suspects: (1) seaplex."
#         "_distOcean discards residual `sinkVol` when the convergence "
#         "loop exits (seaplex.py:340-417); (2) seaplex._matOcean builds "
#         "a dMat1 with zero columns at true sinks, so sediment that "
#         "lands at a saturated ocean-basin floor is annihilated by the "
#         "next dMat1.mult. Fix in a separate sprint; strict=True means "
#         "the suite WILL fail once the leak is closed, forcing this "
#         "marker to be removed and turning the test into a permanent "
#         "regression guard. See diagnostic numbers in the assertion "
#         "messages below for the original baseline."
#     ),
# )
@pytest.mark.slow
def test_mass_conservation(minimal_model):
    """
    Protects: TRUE sediment conservation on a closed domain.

    Silent failure prevented: any kernel that creates or destroys
    sediment mass — or scales an erosion/deposition rate by the wrong
    factor — will drift the global cumED integral away from zero on a
    closed sphere. The previous skeleton only verified that hGlobal
    and cumED moved in lockstep; it would pass green if BOTH were
    wrong in the same way (e.g. a doubled scaling applied to both
    `hGlobal.axpy` and `cumED.axpy` calls).

    Strong invariants on a closed sphere with no tectonics, compaction,
    flexure, or paleo-Z resetting:

        |dV_cumED|   / total_activity < TOLERANCE
        |dV_surface| / total_activity < TOLERANCE

    where `total_activity = sum(|cumED_change| * larea)` is the volume
    of sediment redistributed during the run. Using activity (not 1.0)
    as the scale makes the bound meaningful: we want 0.01 % imbalance
    against the mass that actually moved, not against 1 m^3.

    Non-applicability gate: this test SKIPS cleanly when the fixture
    has any kernel that writes hGlobal WITHOUT a paired cumED update
    (tectonic uplift via `upsub`, compaction, flexure, paleo-Z reset).
    Those processes are not bugs; they are real h-modifiers outside
    the sediment budget. To exercise this test, the fixture must be a
    closed sphere with only sediment-conserving kernels active.
    """
    model = minimal_model

    # ---- Gate: this strong test only applies on a closed domain ----
    reasons = []
    if getattr(model, "flatModel", True):
        reasons.append("flatModel=True (2D plane, has boundary outflux)")
    if getattr(model, "tecdata", None) is not None:
        reasons.append("tectonics is active (upsub adds/removes mass without cumED)")
    if getattr(model, "flexOn", False):
        reasons.append("flexure is active (hGlobal moves without cumED)")
    if getattr(model, "stratNb", 0) > 0:
        reasons.append("stratigraphy is active (compaction shrinks h without cumED)")
    if getattr(model, "paleoZ", None) is not None:
        reasons.append("paleoZ reset is active (overwrites h below sea level)")
    if reasons:
        pytest.skip(
            "Strong mass conservation requires a closed sphere with no "
            "non-sediment h-writers. This fixture has: "
            + "; ".join(reasons)
            + ". NEEDS_HUMAN_REVIEW: either commit a second clean-sphere "
            "fixture (tests/fixtures/closed_sphere.yml) and bind it to "
            "this test via its own fixture, or extend the budget below "
            "to subtract dV_tectonic / dV_compaction / dV_flexure."
        )

    # ---- Run and capture state ----
    h_before = model.hLocal.getArray().copy()
    cumED_before = model.cumEDLocal.getArray().copy()
    larea = model.larea
    owned = model.inIDs == 1

    model.runProcesses()

    h_after = model.hLocal.getArray().copy()
    cumED_after = model.cumEDLocal.getArray().copy()

    dh = h_after - h_before
    dED = cumED_after - cumED_before

    # ---- Reduce over owned cells across ranks ----
    from mpi4py import MPI
    dV_surface_local = float(np.sum((dh * larea)[owned]))
    dV_cumED_local = float(np.sum((dED * larea)[owned]))
    activity_local = float(np.sum((np.abs(dED) * larea)[owned]))

    dV_surface = MPI.COMM_WORLD.allreduce(dV_surface_local, op=MPI.SUM)
    dV_cumED = MPI.COMM_WORLD.allreduce(dV_cumED_local, op=MPI.SUM)
    total_activity = MPI.COMM_WORLD.allreduce(activity_local, op=MPI.SUM)

    if total_activity < 1.0:
        pytest.skip(
            f"Total sediment activity ({total_activity:.3e} m^3) is below "
            f"1 m^3 over the run. The fixture did not move enough sediment "
            f"for a conservation check to be meaningful. "
            f"NEEDS_HUMAN_REVIEW: lengthen the run or steepen the gradient."
        )

    # ---- Tolerance pinned 2026-11-25 against tests/fixtures/minimal.yml ----
    # 1e-6 relative against total_activity (the closure is ~4e-9). It was
    # 1e-4 while DEPOSIT_FLOOR was 1 mm: the routed marine deposit discarded
    # every sub-mm cell, 4.3e-5 of the activity here, and this bound trips
    # on that. Before raising it: demonstrate that a 1% scaling error in
    # SPL (multiply `-Eb * self.dt` by 1.01) still trips the assertion.
    # Tighten, don't loosen.
    TOLERANCE = 1.0e-6

    rel_cumED = abs(dV_cumED) / total_activity
    rel_surface = abs(dV_surface) / total_activity

    diagnostic = (
        f"\n  total_activity = {total_activity:.3e} m^3 "
        f"(sediment redistributed)\n"
        f"  dV_cumED       = {dV_cumED:+.3e} m^3  "
        f"(relative {rel_cumED:.3e})\n"
        f"  dV_surface     = {dV_surface:+.3e} m^3  "
        f"(relative {rel_surface:.3e})\n"
        f"  tolerance      = {TOLERANCE:.0e}"
    )

    # ---- Strong invariant A: sediment closure ----
    assert rel_cumED < TOLERANCE, (
        f"Sediment is being created or destroyed: cumED integral does "
        f"not close to zero on a closed sphere. Either a kernel is "
        f"scaling its `cumED.axpy` term incorrectly, or the SPL / "
        f"sed / hillslope kernels are not internally mass-conserving."
        + diagnostic
    )

    # ---- Strong invariant B: surface volume closure ----
    assert rel_surface < TOLERANCE, (
        f"Surface volume is drifting on a closed sphere with no "
        f"tectonics/compaction/flexure: a kernel is writing to "
        f"hGlobal without a matching cumED update, OR the sediment "
        f"kernels are not internally mass-conserving."
        + diagnostic
    )


# ---------------------------------------------------------------------------
# TEST 7 - Sediment conservation must hold under evaporation
# ---------------------------------------------------------------------------


@pytest.mark.slow
def test_sediment_balance_with_evap(minimal_model_with_evap):
    """
    Protects: DESIGN_EVAPORATION.md §2.5 — the evap feature couples to
    sediment ONLY one-way (reduced FA → reduced erosion → reduced
    sediment flux). The sediment pit-fill machinery in sedplex.py uses
    its own pitVol state read fresh at sedplex.py:648, which is
    invariant under whatever the water-side `_distributeDownstream`
    did with its local `pitVol`. This test verifies that decoupling
    still holds when evap is active.

    Silent failures prevented:
      1. A future refactor that promotes `pitVol` from a local var to
         `self.pitVol` inside flowplex.py would corrupt sediment's view
         of the pit (sedplex reads `self.pitParams[:, 0]` at line 648,
         but if the water side has already modified it, sediment over-
         or under-deposits).
      2. A future "improvement" that subtracts `self.evapLoss` from the
         sediment budget (mistakenly trying to balance water leaks
         against sediment) would create or destroy sediment mass.
      3. A future refactor that makes lake-removal write to `cumED`
         (treating "removed lake water" as if it deposited sediment)
         would create mass from nothing.

    Strategy: identical to test_mass_conservation, but with evap injected
    via the `minimal_model_with_evap` fixture (uniform evap = 0.5 × rUni).
    If sediment closure remains within 1e-4 relative, the decoupling is
    intact.
    """
    model = minimal_model_with_evap

    # ---- Same gate as test_mass_conservation: closed-sphere only ----
    reasons = []
    if getattr(model, "flatModel", True):
        reasons.append("flatModel=True (2D plane, has boundary outflux)")
    if getattr(model, "tecdata", None) is not None:
        reasons.append("tectonics is active (upsub adds/removes mass without cumED)")
    if getattr(model, "flexOn", False):
        reasons.append("flexure is active (hGlobal moves without cumED)")
    if getattr(model, "stratNb", 0) > 0:
        reasons.append("stratigraphy is active (compaction shrinks h without cumED)")
    if getattr(model, "paleoZ", None) is not None:
        reasons.append("paleoZ reset is active (overwrites h below sea level)")
    if reasons:
        pytest.skip(
            "Strong mass conservation requires a closed sphere with no "
            "non-sediment h-writers. This fixture has: "
            + "; ".join(reasons)
        )

    # ---- Run and capture state ----
    h_before = model.hLocal.getArray().copy()
    cumED_before = model.cumEDLocal.getArray().copy()
    larea = model.larea
    owned = model.inIDs == 1

    model.runProcesses()

    h_after = model.hLocal.getArray().copy()
    cumED_after = model.cumEDLocal.getArray().copy()

    dh = h_after - h_before
    dED = cumED_after - cumED_before

    from mpi4py import MPI
    dV_surface_local = float(np.sum((dh * larea)[owned]))
    dV_cumED_local = float(np.sum((dED * larea)[owned]))
    activity_local = float(np.sum((np.abs(dED) * larea)[owned]))

    dV_surface = MPI.COMM_WORLD.allreduce(dV_surface_local, op=MPI.SUM)
    dV_cumED = MPI.COMM_WORLD.allreduce(dV_cumED_local, op=MPI.SUM)
    total_activity = MPI.COMM_WORLD.allreduce(activity_local, op=MPI.SUM)

    if total_activity < 1.0:
        pytest.skip(
            f"Sediment activity {total_activity:.3e} m^3 too small for a "
            f"meaningful check. With 50% evap reducing erosion, this can "
            f"happen on fixtures where the no-evap version barely cleared "
            f"the threshold. NEEDS_HUMAN_REVIEW: lower the fixture evap "
            f"rate in conftest.py::minimal_model_with_evap, or use a "
            f"steeper-gradient fixture."
        )

    # Same tolerance as test_mass_conservation (see that test).
    TOLERANCE = 1.0e-6

    rel_cumED = abs(dV_cumED) / total_activity
    rel_surface = abs(dV_surface) / total_activity

    # Sanity: with evap enabled, evapLoss should be > 0.
    evap_total = MPI.COMM_WORLD.allreduce(float(model.evapLoss), op=MPI.SUM)

    diagnostic = (
        f"\n  evap_total     = {evap_total:.3e} m^3 (sanity > 0)"
        f"\n  total_activity = {total_activity:.3e} m^3 "
        f"(sediment redistributed)"
        f"\n  dV_cumED       = {dV_cumED:+.3e} m^3  "
        f"(relative {rel_cumED:.3e})"
        f"\n  dV_surface     = {dV_surface:+.3e} m^3  "
        f"(relative {rel_surface:.3e})"
        f"\n  tolerance      = {TOLERANCE:.0e}"
    )

    # Sanity check: the fixture is supposed to have evap on. If evapLoss
    # is zero, the fixture is broken and the test below is meaningless.
    assert evap_total > 0.0, (
        "Fixture minimal_model_with_evap did not accumulate any evap "
        "this run. The fixture or applyForces wiring may be broken; "
        "test_sediment_balance_with_evap cannot prove the decoupling "
        "if evap never fires." + diagnostic
    )

    assert rel_cumED < TOLERANCE, (
        "Sediment mass is being created or destroyed when evap is "
        "active. The evap feature has leaked into the sediment side. "
        "Check that:\n"
        "  (a) flowplex.py:_distributeDownstream still modifies the "
        "LOCAL `pitVol` var (not `self.pitParams[:, 0]`).\n"
        "  (b) sedplex.py:648 still re-initialises sediment's pitVol "
        "from `self.pitParams[:, 0]` (water-side hasn't touched it).\n"
        "  (c) No new caller has added `self.evapLoss` into a cumED "
        "or hGlobal axpy."
        + diagnostic
    )

    assert rel_surface < TOLERANCE, (
        "Surface volume drifting on closed sphere with evap. Same "
        "diagnosis as the cumED case." + diagnostic
    )


# ---------------------------------------------------------------------------
# TEST 8d - Cached marine TS: per-call step-counter reset
# ---------------------------------------------------------------------------
#
# hillslope._diffuseImplicit (marine diffusion) and soilSPL.diffuseSoil reuse a
# cached PETSc TS. `ts.setTime(0.0)` resets the clock each call but NOT the step
# counter (`getStepNumber()`), so without an explicit `ts.setStepNumber(0)` the
# counter accumulates across calls. `ts.setMaxSteps(self.tsStep)` then acts as a
# CUMULATIVE cap: after ~tsStep total substeps (a few hundred model steps at the
# default tsStep=2000) the cap is already exceeded on entry, TSSolve returns
# immediately, and the marine deposit is left un-diffused — silently. (It also
# made the verbose substep/iteration counts grow without bound.)
#
# This guard runs the marine fixture for several steps and asserts the per-call
# TS step count stays bounded (independent per call) instead of accumulating.
# ---------------------------------------------------------------------------


def test_marine_ts_step_counter_resets(minimal_model):
    """
    Protects: hillslope._diffuseImplicit must `ts.setStepNumber(0)` each call so
    the cached TS's `setMaxSteps(tsStep)` is a PER-CALL budget, not a cumulative
    cap that eventually stops marine diffusion silently. Without the reset,
    `getStepNumber()` grows monotonically across the reused TS (7, 14, 21, ...).
    """
    m = minimal_model
    if getattr(m, "flatModel", False):
        pytest.skip("needs a marine domain (global sphere) to run _diffuseImplicit")

    m.marineSolver = "ts"        # picard is the default since 2026-11-25
    orig = m._diffuseImplicit
    counts = []

    def wrap(*args, **kwargs):
        out = orig(*args, **kwargs)
        if getattr(m, "_ts_marine", None) is not None:
            counts.append(m._ts_marine.getStepNumber())
        return out

    m._diffuseImplicit = wrap
    try:
        m.runProcesses()
    finally:
        m.destroy()

    if len(counts) < 3:
        pytest.skip(
            f"marine diffusion ran only {len(counts)} time(s); too few to "
            f"distinguish per-call from cumulative step counts."
        )

    # Per-call (fixed): counts stay ~flat -> max ~ min. Cumulative (bug): counts
    # grow ~linearly with the call index -> max == N*min. The 2x bound clears the
    # mild physical drift in substep count while failing hard on accumulation.
    assert max(counts) <= 2 * min(counts), (
        "Cached marine TS step counter accumulates across calls "
        f"(getStepNumber per call = {counts}). hillslope._diffuseImplicit must "
        "call ts.setStepNumber(0) each invocation; otherwise setMaxSteps(tsStep) "
        "is a cumulative cap that silently stops marine diffusion on long runs."
    )


# ---------------------------------------------------------------------------
# TEST 8e - Opt-in lagged-diffusivity (Picard) marine solver
# ---------------------------------------------------------------------------
#
# `diffusion: marineSolver: picard` selects hillslope._diffuseImplicitPicard
# (lagged-diffusivity backward-Euler with linear solves) instead of the default
# adaptive non-linear TS. It is an opt-in approximation: on the minimal fixture
# it matches the TS deposit to ~1e-5; on large stiff marine inputs it is much
# faster (no kink rejections) at a small deposit difference. This test checks
# (a) the opt-in is parsed, (b) the Picard run conserves mass, and (c) its
# deposit matches the default TS on the minimal fixture (closed sphere).
# ---------------------------------------------------------------------------


def test_marine_picard_solver(minimal_model, minimal_picard_model):
    """
    Protects: the opt-in `diffusion: marineSolver: picard` path
    (inputparser._extraHillslope -> hillslope._diffuseImplicitPicard). Asserts
    the flag is parsed, the Picard marine/lake diffusion conserves mass, and its
    cumulative erosion/deposition matches the default TS solver on the minimal
    closed-sphere fixture (the approximation is exact there).
    """
    mp = minimal_picard_model
    assert getattr(mp, "marineSolver", "ts") == "picard", (
        "diffusion.marineSolver: picard was not parsed into self.marineSolver"
    )

    def _run(m):
        try:
            m.runProcesses()
            owned = m.inIDs == 1
            ed = m.cumEDLocal.getArray()[owned]
            la = m.larea[owned]
            ednorm = float(np.sum(ed ** 2)) ** 0.5
            vol = float(np.sum(ed * la))
            act = float(np.sum(np.abs(ed) * la))
            return ednorm, abs(vol) / max(act, 1.0e-30)
        finally:
            m.destroy()

    if getattr(minimal_model, "flatModel", False):
        pytest.skip("needs a closed sphere (flatModel=False) for mass conservation")

    ed_pic, mass_pic = _run(mp)
    ed_ts, mass_ts = _run(minimal_model)

    # Mass conservation on the closed sphere (same gate as test_mass_conservation).
    assert mass_pic < 1.0e-4, (
        f"Picard marine solver breaks mass conservation (rel {mass_pic:.2e})."
    )
    # Deposit must match the default TS solver to a tight tolerance on the
    # minimal fixture (the lagged-diffusivity approximation is exact here).
    rel = abs(ed_pic - ed_ts) / max(ed_ts, 1.0e-30)
    assert rel < 1.0e-2, (
        f"Picard deposit diverges from the TS solver on the minimal fixture "
        f"(cumED rel diff {rel:.2e} > 1e-2): ed_pic={ed_pic:.6e} "
        f"ed_ts={ed_ts:.6e}. The opt-in approximation should be near-exact here."
    )


def test_marine_diffusion_conserves_on_steep_bathymetry(minimal_model):
    """
    Protects: mass conservation of the marine sediment diffusion
    (`seaplex.seaChange` -> `hillslope._diffuseOcean`) on steep seafloor relief.

    Silent failure prevented: `_diffuseImplicit` / `_diffuseImplicitPicard`
    solve the marine diffusion on the ABSOLUTE seafloor (`bed + deposit`) and
    then clamp the result to >= 0 (a fresh deposit cannot erode the pre-existing
    bed). Over steep bathymetry that clamp is asymmetric -- it keeps the
    basin-fill half of the otherwise volume-conserving smoothing and discards
    the paired highs-erosion half -- so the diffused deposit can carry several
    times its input volume, i.e. marine sediment appears from nowhere and breaks
    the global mass budget (observed ~5-8x on a real-Earth run). `_diffuseOcean`
    rescales the (>=0) diffused deposit back to the incoming marine volume,
    mirroring the per-pit rescale the continental large-pit path already uses
    (`sedplex._diffuseLargePit`; dep.rst "A final per-pit mass rescale absorbs
    any boundary drift introduced by the diffusion").

    Why `test_mass_conservation` did not catch this: its backing fixture
    (minimal.yml) uses a tiny `nlK`/`dt` so its marine deposit barely diffuses,
    and it deposits little marine sediment overall, so the clamped volume stays
    under the 1e-4 budget tolerance. This test drives `_diffuseOcean` directly
    with a THIN deposit on the mesh's natural STEEP bathymetry and a strong
    diffusivity, where the pre-fix clamp inflates the volume by ~2x.
    """
    from mpi4py import MPI

    model = minimal_model
    if getattr(model, "flatModel", False):
        pytest.skip("needs a sphere fixture with submarine relief")

    owned = model.inIDs == 1
    larea = model.larea

    # Natural (steep) mesh bathymetry as the bed; raise sea level so a large
    # steep-relief region is submarine. A THIN deposit on that steep relief is
    # what drives the absolute-surface diffusion below the pre-deposition bed.
    bed = model.hLocal.getArray().copy()
    model.sealevel = 2000.0
    model.seaID = bed < model.sealevel

    n_sea = MPI.COMM_WORLD.allreduce(int(np.sum(model.seaID & owned)), op=MPI.SUM)
    if n_sea < 10:
        pytest.skip(
            f"fixture has too few submarine cells ({n_sea}) at sealevel=2000 "
            f"for a meaningful steep-bathymetry marine-diffusion test"
        )

    # Strong marine diffusion so the deposit spreads far over the steep bed and
    # the clamp actually fires (with the fixture's tiny nlK/dt it would not).
    model.dt = 5.0e4
    model.nlK = 5.0e4

    dh = np.zeros(model.lpoints)
    dh[model.seaID] = 5.0                      # thin deposit (m)
    vin = MPI.COMM_WORLD.allreduce(
        float(np.sum((dh * larea)[owned])), op=MPI.SUM
    )
    assert vin > 0.0

    # Run ONLY the marine diffusion; it writes the applied deposit into self.tmp.
    model._diffuseOcean(dh)
    model.dm.globalToLocal(model.tmp, model.tmpL)
    applied = model.tmpL.getArray().copy()
    vout = MPI.COMM_WORLD.allreduce(
        float(np.sum((applied * larea)[owned])), op=MPI.SUM
    )

    rel = abs(vout - vin) / vin
    # Pre-fix this is ~1.0 (deposit volume ~doubles); the rescale drives it to 0.
    assert rel < 1.0e-6, (
        f"marine diffusion does not conserve volume on steep bathymetry: "
        f"Vin={vin:.4e} Vout={vout:.4e} ratio={vout / vin:.3f} rel={rel:.3e}. "
        f"The _diffuseOcean mass-conservation rescale is missing or wrong."
    )

    # Physical: a fresh marine deposit must never erode the pre-existing bed.
    min_applied = MPI.COMM_WORLD.allreduce(
        float(np.min(applied[owned])) if owned.any() else 0.0, op=MPI.MIN
    )
    assert min_applied >= -1.0e-9, (
        f"marine diffusion eroded the pre-existing bed (min deposit "
        f"{min_applied:.3e} m < 0)."
    )


@pytest.mark.slow
def _steep_marine_setup(model, dt=5.0e4, nlK=5.0e4):
    """Raise sea level over the fixture's natural relief (steep bathymetry)."""
    bed = model.hLocal.getArray().copy()
    model.sealevel = 2000.0
    model.seaID = bed < model.sealevel
    model.dt = dt
    model.nlK = nlK
    return bed


@pytest.mark.parametrize("solver", ["ts", "picard"])
def test_marine_diffusion_bare_bed_does_not_shed(minimal_model, solver):
    """
    Protects: the upslope (donor) face diffusivity of the marine/lake deposit
    diffusion (`hillslope._donorDiffCoeffs`, used by the TS residual/Jacobian
    and the Picard operator).

    Silent failure prevented: with the averaged face diffusivity
    `0.5*(Cd_k + Cd_n)` a bare cell above a deposit lost BED material into it;
    the >= 0 clip dropped that loss and kept the gain, so a 5 m deposit on
    steep bathymetry came out at 2.17x its volume with a 456 m peak, under BOTH
    solvers. `_diffuseOcean`'s mass rescale then scaled every deposit by ~0.5
    (seen as `Marine diffusion mass rescale: 0.51` on a 10 km global run).
    The raw solver output must conserve volume BEFORE any rescale.
    """
    from mpi4py import MPI

    model = minimal_model
    if getattr(model, "flatModel", False):
        pytest.skip("needs a sphere fixture with submarine relief")
    try:
        _steep_marine_setup(model)
        owned = model.inIDs == 1
        dh = np.zeros(model.lpoints)
        dh[model.seaID] = 5.0
        model.marineSolver = solver
        model.picardSub, model.picardIts = 40, 4
        vin = MPI.COMM_WORLD.allreduce(float(np.sum((dh * model.larea)[owned])))
        nd = model._diffuseImplicit(dh, model.seaID, model.nlK, label="marine")
        vout = MPI.COMM_WORLD.allreduce(float(np.sum((nd * model.larea)[owned])))
        peak = MPI.COMM_WORLD.allreduce(float(nd[owned].max()), op=MPI.MAX)
    finally:
        model.destroy()

    # Pre-fix: vout/vin = 2.17 (both solvers), peak 452-457 m.
    assert abs(vout / vin - 1.0) < 1.0e-6, (
        f"{solver}: raw marine diffusion volume ratio {vout / vin:.4f} != 1; "
        f"bare bed is shedding material into the deposit (face diffusivity)."
    )
    assert peak < 100.0, f"{solver}: 5 m deposit diffused to a {peak:.1f} m peak"


def test_marine_picard_supply_limited(minimal_model):
    """
    Protects: the supply limiter of the Picard deposit diffusion
    (`_donorDiffCoeffs(limit=(avail, dt_sub))` in `_diffuseImplicitPicard`).

    Silent failure prevented: with a large diffusion number `Cd*dt_sub/dx^2`
    (fine meshes: 10 km cells, `nonlinKm 2e4`) a deposit cell on a steep slope
    exported more than its deposit in one sub-step, cut below its bed, and the
    `>= 0` clip created volume: `Marine diffusion mass rescale` read 0.36-0.53
    on a 10 km global run even with the donor face diffusivity. Here a 5 m
    deposit with `nlK = 5e6` came out at 3.27x its volume without the limiter.
    """
    from mpi4py import MPI

    model = minimal_model
    if getattr(model, "flatModel", False):
        pytest.skip("needs a sphere fixture with submarine relief")
    try:
        _steep_marine_setup(model, nlK=5.0e6)
        owned = model.inIDs == 1
        dh = np.zeros(model.lpoints)
        dh[model.seaID] = 5.0
        model.marineSolver = "picard"
        model.picardSub, model.picardIts = 40, 4
        vin = MPI.COMM_WORLD.allreduce(float(np.sum((dh * model.larea)[owned])))
        nd = model._diffuseImplicit(dh, model.seaID, model.nlK, label="marine")
        vout = MPI.COMM_WORLD.allreduce(float(np.sum((nd * model.larea)[owned])))
    finally:
        model.destroy()

    assert abs(vout / vin - 1.0) < 1.0e-3, (
        f"Picard diffusion volume ratio {vout / vin:.4f} != 1 at a large "
        f"diffusion number: deposit cells drain below their bed (supply limiter)."
    )


def test_marine_fortran_coefficients_match_numpy(minimal_model):
    """
    Protects: `hillslope._donorDiffCoeffsF` (Fortran `donordiff`). The Picard
    solver takes its coefficients from it (`need_res=False`); they must equal
    the NumPy `_donorDiffCoeffs` ones exactly, with and without the supply
    limiter, including equal-elevation ties and closed (Cd = 0) faces.
    """
    model = minimal_model
    rng = np.random.default_rng(5)
    try:
        h = model.hLocal.getArray().copy()
        for trial in range(3):
            Cd = np.where(rng.random(model.lpoints) < 0.4, 0.0,
                          1.0e-4 + rng.random(model.lpoints))
            hh = h.copy()
            if trial == 2:
                hh[rng.random(model.lpoints) < 0.3] = 1.0      # ties
            for lim in (None, (rng.random(model.lpoints) * 0.01, 50.0)):
                c1, _ = model._donorDiffCoeffs(hh, Cd, limit=lim)
                c2, r2 = model._donorDiffCoeffs(hh, Cd, limit=lim, need_res=False)
                assert r2 is None
                assert np.array_equal(c1, c2), (
                    "Fortran coefficients differ from NumPy by %.3e"
                    % np.abs(c1 - c2).max())
    finally:
        model.destroy()


def test_marine_jacobi_matches_assembled_solve(minimal_model):
    """
    Protects: `hillslope._diffuseJacobi` (matrix-free Picard solve). On a
    diagonally dominant system it must give the assembled KSP solution to its
    error bound, and refuse (return False, nothing done) when the contraction
    q is too large, so the caller assembles the matrix.
    """
    import petsc4py
    from mpi4py import MPI
    from gospl.tools.constants import JACOBI_QMAX

    model = minimal_model
    try:
        h = model.hLocal.getArray().copy()
        Cd = np.zeros(model.lpoints)
        Cd[model.seaID] = 1.0
        if MPI.COMM_WORLD.allreduce(len(model.seaID)) == 0:
            pytest.skip("fixture has no sea")
        nlC, _ = model._donorDiffCoeffs(h, Cd)
        Wmax = MPI.COMM_WORLD.allreduce(float(np.abs(nlC[:, 0]).max()), op=MPI.MAX)
        for dt, expect in ((0.2 / max(Wmax, 1e-30), True), (50.0 / max(Wmax, 1e-30), False)):
            coeffs = dt * nlC
            coeffs[:, 0] += 1.0
            b = model.hGlobal.duplicate()
            model.hl.setArray(h + 1.0)
            model.localToGlobal(model.hl, b)
            x = b.duplicate()
            b.copy(result=x)
            solved = model._diffuseJacobi(coeffs, b, x, model.hl)
            assert solved is expect, "q < %g decides the path" % JACOBI_QMAX
            if solved:
                M = model._assembleDiffMatCSR(coeffs)
                ksp = petsc4py.PETSc.KSP().create(petsc4py.PETSc.COMM_WORLD)
                ksp.setType("preonly" if MPI.COMM_WORLD.Get_size() == 1 else "gmres")
                ksp.getPC().setType("lu" if MPI.COMM_WORLD.Get_size() == 1 else "bjacobi")
                ksp.setTolerances(rtol=1e-14)
                ksp.setOperators(M, M)
                y = b.duplicate()
                ksp.solve(b, y)
                err = MPI.COMM_WORLD.allreduce(
                    float(np.abs(x.getArray() - y.getArray()).max()), op=MPI.MAX)
                assert err < 1.0e-6, "Jacobi vs exact solve: %.3e m" % err
                ksp.destroy(); M.destroy(); y.destroy()
            b.destroy(); x.destroy()
    finally:
        model.destroy()


def test_marine_cascade_sweep_matches_iterative(minimal_model, monkeypatch):
    """
    Protects: `seaplex._distOceanSweep` (Fortran `oceansweep`). The one-pass
    drainage-order marine cascade must give the converged deposits of the
    iterative `_distOcean` cascade (to round-off and its residual threshold)
    at every call of a model run, on any number of ranks.
    """
    from mpi4py import MPI
    import gospl.sed.seaplex as sp

    model = minimal_model
    orig = sp.SEAMesh._distOcean
    diffs, used = [], []

    def both(self, sedflux, provFlux=None):
        if provFlux is not None:
            return orig(self, sedflux, provFlux=provFlux)
        self._oceanSweepOn = False
        ref = orig(self, sedflux.copy())
        self._oceanSweepOn = True
        got = orig(self, sedflux.copy())
        used.append(getattr(self, "_oceanPasses", 0) > 0)
        tot = MPI.COMM_WORLD.allreduce(float(np.abs(ref[self.glIDs]).sum()))
        d = MPI.COMM_WORLD.allreduce(float(np.abs(got - ref)[self.glIDs].sum()))
        diffs.append(d / max(tot, 1e-30))
        return got

    monkeypatch.setattr(sp.SEAMesh, "_distOcean", both)
    try:
        model.runProcesses()
    finally:
        model.destroy()
    assert diffs, "the fixture never routed marine sediment"
    assert all(used), "the sweep fell back to the iterative cascade"
    # the iterative cascade stops at a residual of 1e-6 of the routed volume
    assert max(diffs) < 2.0e-6, "sweep vs iterative: relative L1 %.3e" % max(diffs)


def test_marine_linear_solver_one_solve(minimal_model):
    """
    Protects: `diffusion: marineSolver: linear` (one backward-Euler solve a
    step, diffusivity frozen at the routed deposit). It must take a single
    sub-step and conserve the deposit volume like the Picard solver.
    """
    from mpi4py import MPI

    model = minimal_model
    try:
        if MPI.COMM_WORLD.allreduce(len(model.seaID)) == 0:
            pytest.skip("fixture has no sea")
        owned = model.inIDs == 1
        dh = np.zeros(model.lpoints)
        dh[model.seaID] = 2.0
        model.marineSolver = "linear"
        vin = MPI.COMM_WORLD.allreduce(float(np.sum((dh * model.larea)[owned])))
        nd = model._diffuseImplicit(dh, model.seaID, model.nlK, label="marine")
        vout = MPI.COMM_WORLD.allreduce(float(np.sum((nd * model.larea)[owned])))
        assert model._picardNsub == 1
    finally:
        model.destroy()
    assert abs(vout / vin - 1.0) < 1.0e-3, "linear marine solve volume ratio %.5f" % (vout / vin)


def test_marine_ts_failure_falls_back_to_picard(minimal_model):
    """
    Protects: `_diffuseImplicit` falls back to the Picard solver when the
    adaptive TS gives up (`DIVERGED_STEP_REJECTED`), instead of raising
    PETSc error 91 and aborting the run (seen on a 10 km global run with
    `marineSolver: ts`). The fallback is sticky (`marineSolver` -> picard).
    """
    model = minimal_model
    if getattr(model, "flatModel", False):
        pytest.skip("needs a sphere fixture with submarine relief")
    try:
        bed = _steep_marine_setup(model, dt=5.0e5, nlK=5.0e6)
        dh = np.zeros(model.lpoints)
        dh[model.seaID & (bed > 1000.0)] = 500.0
        model.marineSolver = "ts"           # picard is the default since 2026-11-25
        model._diffuseImplicit(dh, model.seaID, model.nlK, label="marine")
        assert model.marineSolver == "ts"
        # Any rejected step now exhausts the TS.
        model._ts_marine.setMaxStepRejections(0)
        nd = model._diffuseImplicit(dh, model.seaID, model.nlK, label="marine")
        solver = model.marineSolver
    finally:
        model.destroy()

    assert solver == "picard", "TS failure did not switch to the Picard solver"
    assert np.all(np.isfinite(nd)) and nd.min() >= 0.0


def test_ofill_is_relative_to_sea_level(minimal_model):
    """
    Protects: `oFill` means the SAME thing everywhere — a depth below sea level.
    `pitfilling.fillElevation` / `fillIceElevation` compute the depression-fill
    cut-off as `max(minh, sealevel + oFill)`, and `seaplex._matOcean` must hand
    `epsfill` the same `sealevel + oFill` (recorded as `_oceanFillLevel`).

    Silent failure prevented: `_matOcean` used to treat `self.oFill` as an
    ABSOLUTE elevation. That is the same number only when the sea level is 0 —
    which is true of every fixture, benchmark and Earth example, so nothing here
    would ever have caught it — and it diverges by `sealevel` otherwise.

    Why it is not cosmetic: `epsfill` only eps-fills the cells AT OR ABOVE its
    cut-off (everything below is pre-flagged in its seeding loop and never
    revisited). A cut-off placed above sea level therefore skips the ENTIRE
    marine domain, so every closed bathymetric pocket on the shelf survives into
    the marine flow-direction surface and river sediment is trapped at the coast
    instead of routing basinward. A model with a deep datum hits this with a
    perfectly reasonable-looking YAML: `sea: position: -2200` with
    `oFill: -1500` gave a cut-off of -1500 m, i.e. 700 m ABOVE sea level.

    The `minimal` fixture is a global sphere with `sea: position: -100.`; the
    test sets `oFill: -5000.` so it decides the cut-off (above the smoothed
    minimum floor, -5653 m): the correct cut-off is -5100 m, the old absolute
    reading gave -5000 m.
    """
    model = minimal_model
    # Since 2026-11-12 the global cut-off floor is the SMOOTHED surface's
    # minimum + 0.1 (-5653 m on this fixture, whose raw -16 km needle smoothing
    # raises), so the default oFill (-6000 -> -6100) no longer decides it. Use
    # an oFill that does: sealevel + oFill = -5100 m (relative, correct) vs
    # -5000 m (absolute reading, the old bug).
    model.oFill = -5000.0
    # `_matOcean` runs inside `seaChange`, so the marine path has to execute
    # once. The minimal fixture is a short global-sphere run with deposition on.
    model.runProcesses()

    level = getattr(model, "_oceanFillLevel", None)
    assert level is not None, (
        "`seaplex._matOcean` no longer records `_oceanFillLevel`; the oFill "
        "contract is then untestable from here — re-add it or update this test."
    )

    expected = model.sealevel + model.oFill
    assert expected > -5653.0, "oFill must dominate the smoothed-minimum floor here"
    assert level == pytest.approx(expected), (
        f"marine eps-fill cut-off is {level} m but `sealevel + oFill` gives "
        f"{expected} m (sealevel={model.sealevel}, oFill={model.oFill})."
    )

    # Guard the specific regression: the raw (absolute) oFill must NOT be used.
    assert model.sealevel != 0.0, (
        "this fixture must keep a non-zero sea level or the test cannot "
        "distinguish the relative reading from the absolute one."
    )
    assert level != pytest.approx(model.oFill), (
        "the marine eps-fill cut-off equals the raw `oFill`, i.e. it is being "
        "read as an absolute elevation again (the pre-fix behaviour)."
    )


def _icosphere(level, radius):
    """Regular icosphere (no degenerate cells), unit triangles scaled to radius."""
    t = (1 + 5 ** 0.5) / 2
    v = [np.array(p, float) for p in (
        [-1, t, 0], [1, t, 0], [-1, -t, 0], [1, -t, 0], [0, -1, t], [0, 1, t],
        [0, -1, -t], [0, 1, -t], [t, 0, -1], [t, 0, 1], [-t, 0, -1], [-t, 0, 1])]
    v = [p / np.linalg.norm(p) for p in v]
    f = [[0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11], [1, 5, 9], [5, 11, 4],
         [11, 10, 2], [10, 7, 6], [7, 1, 8], [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8],
         [3, 8, 9], [4, 9, 5], [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1]]
    for _ in range(level):
        cache, nf = {}, []

        def mid(a, b):
            key = (min(a, b), max(a, b))
            if key not in cache:
                p = v[a] + v[b]
                v.append(p / np.linalg.norm(p))
                cache[key] = len(v) - 1
            return cache[key]
        for a, b, c in f:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            nf += [[a, ab, ca], [b, bc, ab], [c, ca, bc], [ab, bc, ca]]
        f = nf
    return np.array(v) * radius, np.array(f, dtype=np.int32)


def test_marine_epsfill_seeded_on_global_mesh(tmp_path):
    """
    Protects: on a global mesh `seaplex._matOcean` takes the eps-fill cut-off
    from the SMOOTHED surface it fills (`_hillSlope(smooth=2)`).

    Silent failure prevented: the cut-off was `hGlobal.min() + 0.1` (raw
    elevation). Smoothing raises the deepest cell by more than 0.1 m whenever
    it is a sharp low, so no cell seeded `epsfill`, which then returned the
    surface unchanged: the marine routing ran on unfilled bathymetry with
    hundreds of terminal sinks, and river loads were force-deposited km-thick
    in the first shallow pit (a 23.6M-node Earth run; fixed 2026-11-12,
    docs/dev/FIXED_BUGS.md).

    Invariant: a sphere whose deepest point is a one-cell low, under shallow
    pits: epsfill is seeded (some cell is below the cut-off), it changes the
    surface, and at most a handful of terminal sinks remain.
    """
    import os

    from gospl.model import Model
    from gospl.sed import seaplex

    R = 6378137.0
    v, c = _icosphere(4, R)                      # 2562 nodes
    lat = np.arcsin(v[:, 2] / R)
    lon = np.arctan2(v[:, 1], v[:, 0])
    z = -3000.0 + 2500.0 * np.cos(lat) * np.cos(lon)          # a continent around lon 0
    rng = np.random.default_rng(3)
    ocean = np.where(z < -500.0)[0]
    pits = rng.choice(ocean, 40, replace=False)
    z[pits] -= 300.0                                          # shallow closed pockets
    deep = ocean[np.argmin(z[ocean])]
    z[deep] -= 1500.0                                         # sharp one-cell deepest point
    np.savez(tmp_path / "sph.npz", v=v, c=c, z=z)
    (tmp_path / "sph.yml").write_text("""name: marine epsfill seeding
domain:
    npdata: ['sph','v','c','z']
    flowdir: 5
    seadepo: True
time:
    start: 0.
    end: 1000.
    tout: 1000.
    dt: 1000.
spl:
    K: 1.e-6
    d: 0.
    m: 0.5
diffusion:
    hillslopeKa: 0.1
    hillslopeKm: 1.0
sea:
    position: 0.
climate:
  - start: 0.
    uniform: 1.
output:
    dir: 'out'
""")
    seen = {}
    orig = seaplex.SEAMesh._epsfillParallel

    def spy(self, minh, elev):
        out = orig(self, minh, elev)
        seen.setdefault("seeds", int((np.asarray(elev) < minh).sum()))
        seen.setdefault("changed", int((np.asarray(out) != np.asarray(elev)).sum()))
        return out

    cwd = os.getcwd()
    os.chdir(tmp_path)
    seaplex.SEAMesh._epsfillParallel = spy
    model = None
    try:
        model = Model("sph.yml", verbose=False)
        model.runProcesses()
        nsink = int((model.is_sink_local & (model.inIDs == 1)).sum())
    finally:
        seaplex.SEAMesh._epsfillParallel = orig
        if model is not None:
            model.destroy()
        os.chdir(cwd)
    assert seen.get("seeds", 0) > 0, "epsfill got no seed below its cut-off (no fill at all)"
    assert seen["changed"] > 0, "epsfill left the marine routing surface unchanged"
    assert nsink <= 5, f"{nsink} terminal sinks left on the marine routing surface"


def test_coupled_deposition_block_solves_are_direct(minimal_model):
    """
    Protects: the coupled two-field deposition solves (`SPL._coupledEDSystem`,
    `seaplex._depMarineSystem`) apply their block preconditioners once per
    outer iteration (`fieldsplit_{h,q}_ksp_type preonly`), set through the
    options database.

    Silent failure prevented: the `subksps[i].setType("preonly")` calls ran
    before `setFromOptions` switched the split to Schur, so they never took
    effect: both blocks ran GMRES (rtol 1e-5, up to 10,000 its) inside every
    outer iteration. Results were unchanged, so only the cost showed: the SPL
    solve grew from ~300 s to ~5,000 s per step on a 23.6M-node mesh (fixed
    2026-11-12, docs/dev/FIXED_BUGS.md).

    Invariant: with G > 0 and Gmar > 0 on the minimal sphere, no GMRES
    orthogonalisation happens inside either coupled solve (outer TFQMR,
    preonly blocks), and both solves run.
    """
    import sys

    import petsc4py

    PETSc = petsc4py.PETSc
    import gospl.eroder.SPL  # noqa: F401
    from gospl.sed import seaplex
    SPLmod = sys.modules["gospl.eroder.SPL"]

    model = minimal_model
    model.fDepa = 0.1
    model.Gmar = 0.5
    PETSc.Log.begin()
    orth = PETSc.Log.Event("KSPGMRESOrthog")
    counts = {}

    def counted(name, f):
        def g(self, *a, **k):
            before = orth.getPerfInfo().get("count", 0)
            out = f(self, *a, **k)
            counts.setdefault(name, []).append(orth.getPerfInfo().get("count", 0) - before)
            return out
        return g

    spl_orig = SPLmod.SPL.__dict__["_coupledEDSystem"]
    sea_orig = seaplex.SEAMesh.__dict__["_depMarineSystem"]
    SPLmod.SPL._coupledEDSystem = counted("spl", spl_orig)
    seaplex.SEAMesh._depMarineSystem = counted("marine", sea_orig)
    try:
        model.runProcesses()
    finally:
        SPLmod.SPL._coupledEDSystem = spl_orig
        seaplex.SEAMesh._depMarineSystem = sea_orig
    assert counts.get("spl"), "the coupled SPL deposition solve never ran (G > 0)"
    assert counts.get("marine"), "the coupled marine deposition solve never ran (Gmar > 0)"
    assert max(counts["spl"]) == 0, f"GMRES iterations inside the SPL coupled solve: {counts['spl']}"
    assert max(counts["marine"]) == 0, f"GMRES iterations inside the marine solve: {counts['marine']}"


def test_routing_pond_is_deposited_in_place(minimal_model):
    """
    Protects: sedplex._keepRoutingPond. When a cascade routing solve is
    repaired (flowplex._pondRoutingRegion), the volume its local sinks trap
    must join the closed-sink deposit (minus cells already counted as pit
    sinks), not vanish.
    """
    from mpi4py import MPI

    m = minimal_model
    try:
        m.flowAccumulation()
        n_owned = m.hGlobal.getLocalSize()
        pond = np.zeros(n_owned)
        pond[: min(5, n_owned)] = 2.0              # owned rows of a global Vec
        m._routingPond = pond
        m._closedDepo = np.zeros(m.lpoints)
        m._keepRoutingPond(1.0)
        got = MPI.COMM_WORLD.allreduce(float(m._closedDepo.sum()))
        # expected: the ponded rows mapped to local, owned, non-sink nodes
        m._pondG.setArray(pond)
        m.dm.globalToLocal(m._pondG, m._pondL)
        loc = m._pondL.getArray() * m.inIDs
        want = MPI.COMM_WORLD.allreduce(float(loc[~m.lsink].sum()))
        assert want > 0.0
        assert abs(got - want) < 1e-12 * want
        assert m._routingPond is None
    finally:
        m.destroy()


def _channel_valley_run(tmp_path, name, extra, nodep=True, steps=5, soil=False):
    """V-shaped valley (2 x 2 km, 50 m), walls, uniform rain, no fluvial
    erosion, hillslope diffusion only. Returns (model volume before, after,
    hillslope volume handed to the rivers, valley-floor max rise)."""
    import os
    from mpi4py import MPI
    from scipy.spatial import Delaunay
    from gospl.model import Model

    wd = tmp_path / name
    wd.mkdir()
    xs = np.arange(0.0, 2000.1, 50.0)
    X, Y = np.meshgrid(xs, xs)
    p = np.column_stack([X.ravel(), Y.ravel()])
    # valley along x = 1000 m, draining south (y = 0)
    z = 0.2 * np.abs(p[:, 0] - 1000.0) + 0.02 * p[:, 1] + 10.0
    np.savez(wd / "mesh.npz", v=np.column_stack([p, np.zeros(len(p))]),
             c=Delaunay(p).simplices.astype(np.int64), z=z)
    (wd / "in.yml").write_text(
        "name: channel diffusion\n"
        "domain:\n    npdata: ['mesh','v','c','z']\n    flowdir: 1\n"
        f"    bc: 'wwww'\n    seadepo: False\n    nodep: {nodep}\n"
        f"time:\n    start: 0.\n    end: {steps * 1000.0}\n    tout: {steps * 1000.0}\n    dt: 1.e3\n"
        "spl:\n    K: 0.\n    d: 0.\n    m: 0.5\n"
        f"diffusion:\n    hillslopeKa: 0.5\n    hillslopeKm: 0.\n{extra}"
        "sea:\n    position: -100.\n"
        "climate:\n  - start: 0.\n    uniform: 1.\n"
        + ("soil:\n    mode: 'regolith'\n    soilK: 0.\n    maxProd: 0.\n"
           "    depthProd: 0.5\n    uniform: 1.0\n" if soil else "")
        + "output:\n    dir: 'out'\n"
    )
    cwd = os.getcwd()
    os.chdir(wd)
    try:
        m = Model("in.yml", verbose=False, showlog=False)
        try:
            assert bool(getattr(m, "cptSoil", False)) == soil
            own = m.inIDs == 1
            area = m.larea[own]
            z0 = m.hLocal.getArray()[own].copy()
            # valley-floor cells that are channels (discharge >= 2e5 m3/yr)
            floor = own & (np.abs(m.lcoords[:, 0] - 1000.0) < 1.0) & (m.FAL.getArray() >= 2.0e5)
            zf0 = m.hLocal.getArray()[floor].copy()
            m.runProcesses()
            z1 = m.hLocal.getArray()[own].copy()
            zf1 = m.hLocal.getArray()[floor].copy()
            v0 = MPI.COMM_WORLD.allreduce(float((z0 * area).sum()))
            v1 = MPI.COMM_WORLD.allreduce(float((z1 * area).sum()))
            out = MPI.COMM_WORLD.allreduce(float(getattr(m, "hillDelivered", 0.0)))
            rise = MPI.COMM_WORLD.allreduce(float((zf1 - zf0).max()) if zf0.size else -1e30, op=MPI.MAX)
        finally:
            m.destroy()
    finally:
        os.chdir(cwd)
    return v0, v1, out, rise


@pytest.mark.parametrize("law", ["linear", "series", "soil"])
def test_channel_cells_excluded_from_diffusion(tmp_path, law):
    """
    Protects: `diffusion: channelQ` (2026-11). Hillslope diffusion acted on
    every land cell, channel cells included, so hillslopes filled the
    one-cell-wide rivers and the channel steepness grew as the mesh was
    refined (k_s 30.5 / 41.6 / 66.4 at 200 / 100 / 50 m instead of U/K = 25;
    25.1 / 25.2 / 25.4 with channelQ). With the option, cells whose discharge
    reaches channelQ are held fixed, so the valley floor is not filled, and
    the volume the hillslopes lose equals what is handed to the rivers
    (`hillDelivered`, removed here since deposition is off).
    """
    pytest.importorskip("scipy")
    nl = "    hillslopeSc: 0.6\n    hillslopeNb: 2\n" if law == "series" else ""
    soil = law == "soil"      # the soil model's own creep solve
    v0, v1, out, rise = _channel_valley_run(tmp_path, f"chan_{law}", nl + "    channelQ: 2.e5\n",
                                            soil=soil)
    assert out > 0.0, "nothing was handed to the rivers"
    # closes to the diffusion solve's tolerance (an iterative solve is not
    # exactly volume-conserving); a bookkeeping error would be O(out)
    assert abs((v1 - v0) + out) < 1e-5 * out, (
        f"volume change {v1 - v0:.6e} m3 vs delivered {out:.6e} m3")
    assert rise <= 1e-9, f"valley floor raised by {rise:.3e} m"
    # without the option the floor is filled by the hillslopes
    _, _, out0, rise0 = _channel_valley_run(tmp_path, f"plain_{law}", nl, soil=soil)
    assert out0 == 0.0 and rise0 > 1e-3, f"reference floor rise {rise0:.3e} m"


def test_channel_cells_reach_the_river_load(tmp_path):
    """With deposition on, the delivered volume joins the routed source of the
    same step (`sedplex._getSedFlux`; the hillslopes run before the routing)."""
    pytest.importorskip("scipy")
    v0, v1, out, _ = _channel_valley_run(tmp_path, "routed", "    channelQ: 2.e5\n",
                                         nodep=False, steps=3)
    assert out > 0.0


def test_channel_q_option_checks():
    """channelQ must be > 0; dual lithology, provenance and the soil model are
    all supported."""
    from gospl.tools.inputparser import ReadYaml
    from gospl.sed.hillslope import hillSLP

    parser = ReadYaml.__new__(ReadYaml)
    parser.input = {"diffusion": {"hillslopeKa": 0.1, "hillslopeKm": 0.1, "channelQ": 0.0}}
    with pytest.raises(ValueError, match="channelQ"):
        parser._extraHillslope()
    parser.input = {"diffusion": {"hillslopeKa": 0.1, "hillslopeKm": 0.1}}
    parser._extraHillslope()
    assert parser.hillChannelQ is None
    for flag in ("stratLith", "provOn", "cptSoil"):
        obj = hillSLP.__new__(hillSLP)
        obj.hillChannelQ = 1.0e6
        setattr(obj, flag, True)
        obj._checkChannelOptions()     # supported: no error


def _fixture_with_channels(tmp_path, yml_name, quantile=0.9, kd=None):
    """Copy a fixture (YAML + mesh) to tmp_path and enable `channelQ` at the
    given quantile of the initial discharge, so a share of the cells are
    channels. Returns the model (caller destroys it)."""
    import os
    import shutil
    from gospl.model import Model
    from mpi4py import MPI
    from _helpers import FIXTURES_DIR

    src = FIXTURES_DIR / yml_name
    if not src.exists() or not (FIXTURES_DIR / "mesh.npz").exists():
        pytest.skip(f"{yml_name} / mesh.npz not present")
    shutil.copy(FIXTURES_DIR / "mesh.npz", tmp_path / "mesh.npz")
    text = src.read_text()
    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        (tmp_path / "probe.yml").write_text(text)
        m = Model("probe.yml", verbose=False, showlog=False)
        try:
            fa = m.FAL.getArray()[m.inIDs == 1]
            land = m.hLocal.getArray()[m.inIDs == 1] > 0.0
            vals = np.concatenate(MPI.COMM_WORLD.allgather(fa[land]))
        finally:
            m.destroy()
        q = float(np.quantile(vals, quantile))
        assert "diffusion:\n" in text
        text = text.replace("diffusion:\n", f"diffusion:\n    channelQ: {q}\n", 1)
        if kd is not None:
            # a hillslope diffusivity large enough for the supply to the
            # channels to be a measurable share of the sediment budget
            import re
            text = re.sub(r"hillslopeKa: [^\n]*", f"hillslopeKa: {kd}", text, count=1)
        (tmp_path / "chan.yml").write_text(text)
        return Model("chan.yml", verbose=False, showlog=False)
    finally:
        os.chdir(cwd)


@pytest.mark.slow
def test_channel_cells_dual_fine_conservation(tmp_path):
    """
    Protects: `channelQ` with dual lithology. The hillslope supply handed to
    the rivers carries the fine fraction of the eroded donors
    (`_channelComposition`) into the fine routing: with channels active and
    strong diffusion, the fine eroded must equal the fine deposited, with no
    fine supply left unrouted at the end of the run (the hillslopes run before
    the routing; same tolerance as test_dual_fine_conservation).
    """
    import os
    from mpi4py import MPI

    # strong diffusion so the channel supply is a measurable share of the
    # fine budget (needs the hillslope fine-fraction fix of 2026-11)
    m = _fixture_with_channels(tmp_path, "minimal_dual.yml", quantile=0.5, kd=1.0e7)
    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        if getattr(m, "flatModel", True):
            pytest.skip("fine conservation needs a closed sphere")
        m.runProcesses()
        ero = MPI.COMM_WORLD.allreduce(m._fineEroded, op=MPI.SUM)
        dep = MPI.COMM_WORLD.allreduce(m._fineDeposited, op=MPI.SUM)
        out = MPI.COMM_WORLD.allreduce(m.hillDelivered, op=MPI.SUM)
        # fine supply not yet routed: none, the routing follows the hillslopes
        pend = MPI.COMM_WORLD.allreduce(
            float(np.sum((m._hillDelivFine * m.larea)[m.inIDs == 1])) * m.dt)
    finally:
        m.destroy()
        os.chdir(cwd)
    assert ero > 0.0 and out > 1.0e-2 * ero, "channel supply too small; test is vacuous"
    assert pend == 0.0, f"fine supply left unrouted: {pend:.3e} m3"
    rel = abs(dep - ero) / ero
    assert rel < 5.0e-3, (
        f"fine eroded {ero:.4e} vs deposited {dep:.4e} ({rel:.2e})")


@pytest.mark.slow
def test_channel_cells_provenance_conservation(tmp_path):
    """
    Protects: `channelQ` with provenance. The hillslope supply handed to the
    rivers carries its source classes into the class routing: with a single
    source class every layer must stay 100 % that class and the classes must
    still partition the layer thickness (as test_provenance_conservation).
    """
    import os
    from mpi4py import MPI

    m = _fixture_with_channels(tmp_path, "minimal_prov.yml")
    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        m.runProcesses()
        out = MPI.COMM_WORLD.allreduce(m.hillDelivered, op=MPI.SUM)
        top = m.stratStep + 1
        H = m.stratH[:, :top].copy()
        P = m.stratP[:, :top, :].copy()
    finally:
        m.destroy()
        os.chdir(cwd)
    assert out > 0.0, "no hillslope supply reached a channel; test is vacuous"
    assert float(np.abs(P[:, :, 0]).max()) == 0.0
    relH = max(float(H.sum()), 1.0)
    assert float(np.abs(P[:, :, 1] - H).sum()) / relH < 1.0e-6
    assert float(np.abs(P.sum(axis=2) - H).sum()) / relH < 1.0e-6


@pytest.mark.slow
def test_channel_cells_total_sediment_conserved(tmp_path):
    """
    Protects: with stratigraphy the routed source is SOLID volume, so the bulk
    hillslope supply to channel cells is converted with the eroded donors'
    solid fraction (`_channelComposition`). Routing it as bulk would deposit
    more than was eroded. On a closed sphere the volume change must vanish to
    1e-4 of the activity, with no supply left unrouted at the end of the run:
    the hillslopes run before the routing, so their supply is deposited in the
    same step (with the former one-step lag the last step's supply was still
    pending and the gap was 0.9e-3 to 2.9e-3).
    """
    import os
    from mpi4py import MPI

    m = _fixture_with_channels(tmp_path, "minimal_dual.yml", quantile=0.5, kd=1.0e7)
    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        if getattr(m, "flatModel", True):
            pytest.skip("mass conservation needs a closed sphere")
        owned = m.inIDs == 1
        before = m.cumEDLocal.getArray().copy()
        m.runProcesses()
        dED = m.cumEDLocal.getArray() - before
        dV = MPI.COMM_WORLD.allreduce(float(np.sum((dED * m.larea)[owned])))
        act = MPI.COMM_WORLD.allreduce(float(np.sum((np.abs(dED) * m.larea)[owned])))
        out = MPI.COMM_WORLD.allreduce(m.hillDelivered, op=MPI.SUM)
        # supply not yet routed: none, the routing follows the hillslopes
        pend = m._hillDelivG.dot(m.areaGlobal) * m.dt
    finally:
        m.destroy()
        os.chdir(cwd)
    assert act > 0.0 and out > 1.0e-3 * act, (
        f"supply to channels {out:.3e} m3 too small vs activity {act:.3e}")
    assert pend == 0.0, f"supply left unrouted: {pend:.3e} m3"
    assert abs(dV) / act < 1.0e-4, f"|sum dcumED|/activity = {abs(dV) / act:.2e}"


def test_continental_sweep_matches_rounds(minimal_model):
    """
    Protects: `sedplex._distributeSedimentSweep` (Fortran `sedsweep`). The
    one-pass continental cascade through depressions must keep the same
    volume in every depression as the iterative rounds (`GOSPL_SED_SWEEP=0`
    path, `_moveDownstream`), deliver the same load to the sea and the
    outlets, and leave the load identical outside depressions, at every call
    of a model run, on any number of ranks.
    """
    from mpi4py import MPI
    import gospl.sed.sedplex as sp

    model = minimal_model
    orig = sp.SEDMesh._distributeSediment
    rec = []

    def both(self, hl):
        # a heavier load than the fixture's, so that depressions overflow
        snap = (self.lsink.copy(), self.pitVol.copy(), self.sedFilled.copy(),
                self.vSedLocal.getArray().copy() * 1.0e3)
        res = {}
        for on in (False, True):
            self.lsink = snap[0].copy()
            self.pitVol = snap[1].copy()
            self.sedFilled = snap[2].copy()
            self.vSedLocal.setArray(snap[3])
            self._sedSweepOn = on
            self._sedSweepPasses = 0
            orig(self, hl)
            res[on] = (self.pitVol.copy(), self.vSedLocal.getArray().copy(),
                       self._sedSweepPasses)
        own = self.inIDs == 1
        cap = self.pitParams[:, 0]
        kept = cap - res[False][0]
        dk = float(np.abs(res[True][0] - res[False][0]).sum())
        out = (self.pitIDs < 0) & own
        dl = MPI.COMM_WORLD.allreduce(
            float(np.abs(res[True][1] - res[False][1])[out].max(initial=0.0)), op=MPI.MAX)
        lmax = MPI.COMM_WORLD.allreduce(
            float(np.abs(res[False][1])[own].max(initial=0.0)), op=MPI.MAX)
        rec.append((dk / max(float(kept.sum()), 1e-30), dl / max(lmax, 1e-30),
                    res[True][2], len(cap)))
        return None

    model._sedSweepOn = True
    sp.SEDMesh._distributeSediment = both
    try:
        model.runProcesses()
    finally:
        sp.SEDMesh._distributeSediment = orig
        model.destroy()
    assert rec, "the fixture never ran the continental cascade"
    assert any(r[2] > 0 for r in rec), "no depression overflowed: the sweep never ran"
    assert max(r[0] for r in rec) < 1.0e-6, "kept volumes differ: %s" % rec
    assert max(r[1] for r in rec) < 1.0e-6, "load outside depressions differs: %s" % rec


def _fixture_with(tmp_path, yml_name, section, line):
    """Copy a fixture (YAML + mesh) to tmp_path with one extra key in a
    section and return the model (caller destroys it, from tmp_path)."""
    import os
    import shutil
    from gospl.model import Model
    from _helpers import FIXTURES_DIR

    src = FIXTURES_DIR / yml_name
    if not src.exists() or not (FIXTURES_DIR / "mesh.npz").exists():
        pytest.skip(f"{yml_name} / mesh.npz not present")
    shutil.copy(FIXTURES_DIR / "mesh.npz", tmp_path / "mesh.npz")
    text = src.read_text()
    assert f"{section}:\n" in text
    text = text.replace(f"{section}:\n", f"{section}:\n    {line}\n", 1)
    (tmp_path / "opt.yml").write_text(text)
    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        return Model("opt.yml", verbose=False, showlog=False)
    finally:
        os.chdir(cwd)


def _closed_budget(m):
    """Run the model; return (|sum dcumED| / activity, activity)."""
    from mpi4py import MPI

    owned = m.inIDs == 1
    before = m.cumEDLocal.getArray().copy()
    m.runProcesses()
    dED = m.cumEDLocal.getArray() - before
    dV = MPI.COMM_WORLD.allreduce(float(np.sum((dED * m.larea)[owned])))
    act = MPI.COMM_WORLD.allreduce(float(np.sum((np.abs(dED) * m.larea)[owned])))
    return abs(dV) / max(act, 1e-30), act


def test_reuseflow_routes_once_and_conserves(tmp_path):
    """
    Protects: `domain: reuseflow` (one flow accumulation a step; the
    sediment follows the flow routed before the incision). The second
    accumulation must be skipped, the incision must leave `fMati` for the
    sediment load, and the marine input must not count twice the load that
    passes through a cell eroded below sea level since the routing
    (`seaplex.seaChange`, `_loadInit`): on a closed sphere the volume change
    must vanish like with two accumulations.
    """
    import os
    import gospl.flow.flowplex as fp

    m = _fixture_with(tmp_path, "minimal.yml", "domain", "reuseflow: True")
    cwd = os.getcwd()
    os.chdir(tmp_path)
    calls = []
    orig = fp.FAMesh.flowAccumulation

    def count(self):
        calls.append(1)
        return orig(self)

    fp.FAMesh.flowAccumulation = count
    try:
        if getattr(m, "flatModel", True):
            pytest.skip("mass conservation needs a closed sphere")
        assert m.reuseFlow
        steps = int(round((m.tEnd - m.tNow) / m.dt))
        rel, act = _closed_budget(m)
    finally:
        fp.FAMesh.flowAccumulation = orig
        m.destroy()
        os.chdir(cwd)
    assert len(calls) == steps, f"{len(calls)} flow accumulations for {steps} steps"
    assert act > 0.0
    assert rel < 1.0e-4, f"|sum dcumED|/activity = {rel:.2e}"


def test_marine_route_every(tmp_path):
    """
    Protects: `diffusion: marineRouteEvery` (the marine routing operator
    and coast distance rebuilt every N steps, reused in between). The build
    must run once every N steps and the reused operator must conserve volume
    on a closed sphere; the key accepts whole numbers >= 1 only.
    """
    import os
    import gospl.sed.seaplex as sea

    m = _fixture_with(tmp_path, "minimal.yml", "diffusion", "marineRouteEvery: 3")
    cwd = os.getcwd()
    os.chdir(tmp_path)
    calls = []
    orig = sea.SEAMesh._matOcean

    def count(self):
        calls.append(1)
        return orig(self)

    sea.SEAMesh._matOcean = count
    try:
        if getattr(m, "flatModel", True):
            pytest.skip("mass conservation needs a closed sphere")
        assert m.marineRouteEvery == 3
        steps = int(round((m.tEnd - m.tNow) / m.dt))
        rel, act = _closed_budget(m)
    finally:
        sea.SEAMesh._matOcean = orig
        m.destroy()
        os.chdir(cwd)
    assert len(calls) == -(-steps // 3), f"{len(calls)} builds for {steps} steps"
    assert act > 0.0
    assert rel < 1.0e-4, f"|sum dcumED|/activity = {rel:.2e}"
    for bad in ("0", "1.5"):
        with pytest.raises(ValueError):
            _fixture_with(tmp_path, "minimal.yml", "diffusion", f"marineRouteEvery: {bad}")


def test_reuseflow_marine_input_counted_once(minimal_model):
    """
    Protects: `seaplex._marineInput` with `domain: reuseflow`. The load was
    routed before the incision, so a cell eroded below sea level since then
    still passes it on to the next sea cell: summing the load over the sea
    cells would count it twice (+13 % marine input on the first step of a
    500k-node margin, 2026-11-28). It must enter the sea once.
    """
    m = minimal_model
    try:
        sea = np.where((m.lFill <= m.sealevel) & (m.inIDs == 1))[0]
        if len(sea) == 0:
            pytest.skip("fixture has no sea")
        s = r = None
        for c in sea:
            nb = m.FVmesh_ngbID[c]
            nb = nb[(nb >= 0) & (m.lFill[np.maximum(nb, 0)] <= m.sealevel)]
            if len(nb):
                s, r = int(c), int(nb[0])
                break
        assert s is not None
        m.sinkIDs = m.lFill <= m.sealevel
        m.wghtVali = np.zeros_like(m.wghtVali)
        m.rcvIDi = np.tile(np.arange(m.lpoints)[:, None], (1, m.rcvIDi.shape[1]))
        m.rcvIDi[s, 0] = r
        m.wghtVali[s, 0] = 1.0
        load = np.zeros(m.lpoints)
        load[[s, r]] = 1.0          # through-flux of 1 m3/yr crossing s into r
        m.vSedLocal.setArray(load)
        m._loadInit = load.copy()
        m.reuseFlow = True
        sedFlux, passL = m._marineInput()
        assert passL[s] and not passL[r]
        assert abs(sedFlux.sum() - m.dt) < 1e-9 * m.dt, sedFlux.sum() / m.dt
        m.reuseFlow = False
        sedFlux, _ = m._marineInput()
        assert abs(sedFlux.sum() - 2.0 * m.dt) < 1e-9 * m.dt
    finally:
        m.destroy()


def test_pit_micro_tilt_conserves_volume(tmp_path):
    """
    Protects: `SEDMesh._addPitMicroTilt` keeps each depression's deposited
    volume.

    Silent failure prevented: the tilt (1e-6 x distance to the spill point)
    had its per-pit mean removed by node count and its negative side clipped
    at zero. On a depression thousands of km wide the tilt reached metres
    against a centimetre deposit, so most of the negative side was clipped
    and the pit gained up to 140 times its deposit: a closed sphere under a
    0.5 % uplift pattern gained 2 % more volume a step than the uplift
    (fixed 2026-12-04, docs/dev/FIXED_BUGS.md).

    Invariant: on a closed sphere (no sea) whose plain gets cm-scale
    depressions from a patterned uplift, the volume change of a step is the
    uplift volume, and the tilt was exercised.
    """
    import os

    from scipy.spatial import ConvexHull

    from gospl.model import Model
    from gospl.sed.sedplex import SEDMesh

    n, R = 3000, 6378137.0
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n)
    th = np.pi * (1 + 5 ** 0.5) * k
    v = R * np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
    c = ConvexHull(v).simplices.astype(np.int32)
    z = 500.0 + 2000.0 * np.exp(-(((v[:, 0] / R - 1.0) ** 2 + (v[:, 1] / R) ** 2
                                   + (v[:, 2] / R) ** 2) / 0.05))
    np.savez(tmp_path / "sph.npz", v=v, c=c, z=z)
    (tmp_path / "sph.yml").write_text("""name: pit micro-tilt volume
domain:
    npdata: ['sph','v','c','z']
    flowdir: 5
time:
    start: 0.
    end: 5000.
    tout: 5000.
    dt: 2500.
spl:
    K: 1.e-6
    d: 0.
    m: 0.5
sea:
    position: -1000.
climate:
  - start: 0.
    uniform: 1.
output:
    dir: 'out'
""")
    seen = []
    orig = SEDMesh._addPitMicroTilt

    def spy(self, delta, sel):
        out = orig(self, delta, sel)
        seen.append(float(np.abs(out - delta).max()))
        return out

    cwd = os.getcwd()
    os.chdir(tmp_path)
    SEDMesh._addPitMicroTilt = spy
    model = None
    try:
        model = Model("sph.yml", verbose=False, showlog=False)
        own = model.getOwnedNodes()
        A = model.larea[own]
        x = model.lcoords / np.linalg.norm(model.lcoords, axis=1)[:, None]
        lon, lat = np.arctan2(x[:, 1], x[:, 0]), np.arcsin(x[:, 2])
        up = 2.0e-3 * (1.0 + 0.005 * np.sin(3 * lon) * np.cos(2 * lat))
        model.setTectonics(upsub=up)
        for _ in range(2):
            h0 = model.getField("elev")[own].copy()
            model.advance(model.tNow + model.dt)
            dv = (A * (model.getField("elev")[own] - h0)).sum()
            uv = (A * up[own]).sum() * model.dt
            assert abs(dv - uv) <= 1.0e-6 * uv, (dv, uv)   # 2e-2 before the fix
    finally:
        SEDMesh._addPitMicroTilt = orig
        if model is not None:
            model.destroy()
        os.chdir(cwd)
    assert seen and max(seen) > 0.0



_PIT_FILL_CHILD = r"""
import numpy as np
from mpi4py import MPI
from gospl import COMM
from gospl.model import Model
if MPI.COMM_WORLD.rank == 0:
    from scipy.spatial import ConvexHull
    n, R = 4000, 6378137.0
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n)
    th = np.pi * (1 + 5 ** 0.5) * k
    v = R * np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
    c = ConvexHull(v).simplices.astype(np.int32)
    d2 = (v[:, 0] / R - 1.0) ** 2 + (v[:, 1] / R) ** 2 + (v[:, 2] / R) ** 2
    d2s = (v[:, 0] / R + 1.0) ** 2 + (v[:, 1] / R) ** 2 + (v[:, 2] / R) ** 2
    # a bowl on land and an ocean on the other side (the fill starts there)
    z = 1000.0 - 800.0 * np.exp(-d2 / 0.02) - 4000.0 * np.exp(-d2s / 0.5)
    np.savez("bowl.npz", v=v, c=c, z=z)
    open("bowl.yml", "w").write('''name: partial pit fill
domain:
    npdata: ['bowl','v','c','z']
    flowdir: 5
time:
    start: 0.
    end: 1000.
    tout: 1000.
    dt: 1000.
spl:
    K: 1.e-6
    d: 0.
    m: 0.5
sea:
    position: -1000.
climate:
  - start: 0.
    uniform: 1.
output:
    dir: 'out'
''')
MPI.COMM_WORLD.Barrier()
model = Model("bowl.yml", verbose=False, showlog=False)
try:
    model.fillElevation(sed=True)
    hl = model.hLocal.getArray().copy()
    own = model.inIDs == 1
    p = int(np.argmax(model.pitParams[:, 0]))
    vol = model.pitParams[p, 0]
    assert vol > 1.0e12, vol                       # the bowl
    sel = np.zeros(len(model.pitParams), dtype=bool)
    sel[p] = True
    for frac in (0.1, 0.37, 0.8):
        depo = np.zeros(len(model.pitParams))
        depo[p] = frac * vol
        delta = model._bottomUpDelta(hl, depo, sel)
        got = COMM.allreduce(float(model.larea[own] @ delta[own]))
        # the table level left 0.5-10 % of the volume out before the fix
        assert abs(got - depo[p]) <= 1.0e-9 * depo[p], (frac, got / depo[p])
        # every rank, with or without nodes in the bowl, gets the same level:
        # a rank without any reduced an int64 bincount and read the sums back
        # as integers (np=6 here: 4 ranks own none of the bowl)
        lvl = model._pitLevelExact(hl, depo, np.array([p]), model.pitParams[:, 1])[p]
        allv = COMM.allgather(float(lvl))
        assert all(v == allv[0] for v in allv), (frac, allv)
    # the pit micro-tilt's balance sums have the same reduction
    from gospl.sed.sedplex import wsum
    assert wsum(np.array([], dtype=np.int64), np.array([]), 3).dtype == np.float64
finally:
    model.destroy()
if MPI.COMM_WORLD.rank == 0:
    open("ok", "w").write("ok")
"""


@pytest.mark.parametrize("nproc", [1, pytest.param(3, marks=pytest.mark.mpi),
                                   pytest.param(6, marks=pytest.mark.mpi)])
def test_partial_pit_fill_lays_down_its_volume(tmp_path, nproc):
    """
    Protects: `SEDMesh._bottomUpDelta` lays down in a partly filled
    depression exactly the volume routed into it, at np=1, 3 and 6
    (`_pitLevelExact` is collective), and every rank gets the same level.

    Silent failure prevented: the lake level came from the depression's
    5-level volume table by linear interpolation. The volume under a level
    grows faster than linearly in a bowl, so the interpolated level was too
    low and the deposit short; the rest was dropped. On the present-day
    global run it lost 4 % of the partly filled pits' deposit, about 1 %
    of the eroded sediment each step (2 % over 50 kyr of a coupled ASPECT
    run; fixed 2026-12-04, docs/dev/FIXED_BUGS.md).

    Invariant: for a bowl on a closed sphere, the bottom-up deposit of
    10 %, 37 % and 80 % of the bowl's volume holds that volume to 1e-9
    (0.995 of it at 10 % before the fix).

    Also (2026-12-05): ``np.bincount`` with weights returns int64 on an
    empty input, so a rank owning no node of the pit sent integers to the
    level's ``Allreduce`` (the other ranks: doubles) and read the sums back
    as integers; at 16 ranks the pit micro-tilt's balance sums came back as
    -3.9e-297 on every rank. ``sedplex.wsum`` returns float64; at np=6 four
    ranks own none of the bowl and their level differed before the fix.
    """
    import shutil
    import subprocess
    import sys

    from _helpers import MPI_TIMEOUT, mpi_child_env

    if nproc > 1 and shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    (tmp_path / "child.py").write_text(_PIT_FILL_CHILD)
    cmd = ([sys.executable] if nproc == 1 else
           ["mpirun", "-n", str(nproc), sys.executable]) + ["child.py"]
    r = subprocess.run(cmd, cwd=tmp_path, env=mpi_child_env(), capture_output=True,
                       text=True, timeout=MPI_TIMEOUT)
    assert r.returncode == 0 and (tmp_path / "ok").exists(), r.stdout[-3000:] + r.stderr[-3000:]


_LARGE_LAKE_CHILD = r"""
import numpy as np
from mpi4py import MPI
from gospl import COMM
from gospl.model import Model
if MPI.COMM_WORLD.rank == 0:
    from scipy.spatial import ConvexHull
    n, R = 20000, 6378137.0
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n)
    th = np.pi * (1 + 5 ** 0.5) * k
    v = R * np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
    c = ConvexHull(v).simplices.astype(np.int32)
    d2 = (v[:, 0] / R - 1.0) ** 2 + (v[:, 1] / R) ** 2 + (v[:, 2] / R) ** 2
    d2s = (v[:, 0] / R + 1.0) ** 2 + (v[:, 1] / R) ** 2 + (v[:, 2] / R) ** 2
    rng = np.random.default_rng(1)
    z = (1000.0 - 800.0 * np.minimum(1.0, 3.0 * np.exp(-d2 / 0.02))
         + np.where(3.0 * np.exp(-d2 / 0.02) > 1.0, rng.uniform(-1.0, 1.0, n), 0.0)
         - 4000.0 * np.exp(-d2s / 0.5))
    np.savez("basin.npz", v=v, c=c, z=z)
    open("basin.yml", "w").write('''name: large lake fill
domain:
    npdata: ['basin','v','c','z']
    flowdir: 5
time:
    start: 0.
    end: 1000.
    tout: 1000.
    dt: 1000.
spl:
    K: 1.e-6
    d: 0.
    m: 0.5
sea:
    position: -1000.
climate:
  - start: 0.
    uniform: 1.
output:
    dir: 'out'
''')
MPI.COMM_WORLD.Barrier()
model = Model("basin.yml", verbose=False, showlog=False)
try:
    model.fillElevation(sed=True)
    hl = model.hLocal.getArray().copy()
    own = model.inIDs == 1
    p = int(np.argmax(model.pitParams[:, 0]))
    vol = model.pitParams[p, 0]
    floor = COMM.allreduce(float(model.larea[own & (model.pitIDs == p) & (hl < 202.0)].sum()))
    sel = np.zeros(len(model.pitParams), dtype=bool)
    sel[p] = True
    for FRAC in (1.0e-5, 1.0e-1):
      depo = np.zeros(len(model.pitParams))
      depo[p] = FRAC * vol
      delta = model._diffuseLargePit(hl, depo, sel)
      inp = own & (model.pitIDs == p)
      above = COMM.allreduce(float(np.max((hl + delta - model.lFill)[inp], initial=-np.inf)), op=MPI.MAX)
      got = COMM.allreduce(float(model.larea[own] @ delta[own]))
      dmax = COMM.allreduce(float(delta[own].max()), op=MPI.MAX)
      # old code: 74 m above the surface at 1e-1, 55 x the floor mean at 1e-5
      assert above <= 1.0e-9, (FRAC, above)
      assert dmax <= 20.0 * depo[p] / floor, (FRAC, dmax, depo[p] / floor)
      assert abs(got - depo[p]) <= 1.0e-9 * depo[p], got / depo[p]
finally:
    model.destroy()
if MPI.COMM_WORLD.rank == 0:
    open("ok", "w").write("ok")
"""


@pytest.mark.parametrize("nproc", [1, pytest.param(3, marks=pytest.mark.mpi)])
def test_large_lake_fill_spreads_below_the_surface(tmp_path, nproc):
    """
    Protects: `SEDMesh._diffuseLargePit` (large, deep, partly filled
    depressions) spreads a small deposit over the lake floor and never
    above the lake surface (`lFill`), at np=1 and np=3.

    Silent failures prevented (2026-12-05, the Black Sea of a global run
    when the 10 km mesh closed it off as a lake): (1) the lake level was the
    table level, linear in the volume above the deepest node, a few cm above
    it when a step's deposit is small against the lake, so that node got
    almost the whole deposit (single-node spikes of 300-390 m on the deep
    floor, one or two new ones a step); (2) the inlet pile and the lake
    diffusion were not bounded by the lake surface: the Bosporus and Kerch
    nodes (inlets and spill points) rose 0.1 m a step above the water and
    lifted the lake with them.

    Invariant: a basin with a rough (+-1 m) floor 800 m below its rim, deposit
    of 1e-5 and 1e-1 of its volume: the volume is kept to 1e-9, nothing lies
    above `lFill`, and the largest deposit is at most 20 times the mean layer
    on the floor (55 times and 74 m above the surface before the fix).
    """
    import shutil
    import subprocess
    import sys

    from _helpers import MPI_TIMEOUT, mpi_child_env

    if nproc > 1 and shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    (tmp_path / "child.py").write_text(_LARGE_LAKE_CHILD)
    cmd = ([sys.executable] if nproc == 1 else
           ["mpirun", "-n", str(nproc), sys.executable]) + ["child.py"]
    r = subprocess.run(cmd, cwd=tmp_path, env=mpi_child_env(), capture_output=True,
                       text=True, timeout=MPI_TIMEOUT)
    assert r.returncode == 0 and (tmp_path / "ok").exists(), r.stdout[-3000:] + r.stderr[-3000:]


_LOW_LAKE_CHILD = _LARGE_LAKE_CHILD.split("MPI.COMM_WORLD.Barrier()")[0] + r"""MPI.COMM_WORLD.Barrier()
model = Model("basin.yml", verbose=False, showlog=False)
try:
    model.applyForces()
    model.flowAccumulation()                   # receivers for the inlets
    model.fillElevation(sed=True)
    hl = model.hLocal.getArray().copy()
    own = model.inIDs == 1
    p = int(np.argmax(model.pitParams[:, 0]))
    vol = model.pitParams[p, 0]
    inp = model.pitIDs == p
    model.nl_pit_inlet_bias = 0.8
    sel = np.zeros(len(model.pitParams), dtype=bool)
    sel[p] = True
    LW = 400.0                                 # floor ~200 m, rim 1000 m
    for case in ("lake", "dry"):
        if case == "lake":
            model._waterSurf = np.where(inp & (hl < LW), LW, hl)
        else:
            model._waterSurf = hl.copy()
        for FRAC in (1.0e-3, 2.0e-2):
            depo = np.zeros(len(model.pitParams))
            depo[p] = FRAC * vol
            delta = model._diffuseLargePit(hl, depo, sel)
            got = COMM.allreduce(float(model.larea[own] @ delta[own]))
            assert abs(got - depo[p]) <= 1.0e-9 * depo[p], (case, FRAC, got / depo[p])
            if case == "lake":
                # nothing on the dry slopes, nothing above the water
                top = np.maximum(LW, hl)
                above = COMM.allreduce(float(np.max((hl + delta - top)[own & inp], initial=-np.inf)),
                                       op=MPI.MAX)
                assert above <= 1.0e-9, (case, FRAC, above)
            else:
                # bottom-up only: nothing on the upper half of the basin
                rim = COMM.allreduce(float(np.max(delta[own & inp & (hl > 600.0)], initial=0.0)),
                                     op=MPI.MAX)
                assert rim <= 1.0e-9, (case, FRAC, rim)
finally:
    model.destroy()
if MPI.COMM_WORLD.rank == 0:
    open("ok", "w").write("ok")
"""


@pytest.mark.parametrize("nproc", [1, pytest.param(3, marks=pytest.mark.mpi)])
def test_large_pit_deposit_stays_in_its_lake(tmp_path, nproc):
    """
    Protects: `SEDMesh._diffuseLargePit` with a lake below the spill level
    of its depression (`_pitWaterState`, shoreline inlets of
    `_identifyPitInlets`), and a dry depression, at np=1 and np=3.

    Silent failure prevented (2026-12-16, the rift of a coupled ASPECT run):
    a closed rift whose evaporating lake stood 4.7 km below the crests (the
    spill level) took its inlets on the rim, so `pitInletBias` (0.8) put
    80 % of every deposit on the top of the border scarps, 125 m a step,
    far above the water; ASPECT's outward motion then carried the pile onto
    the shoulders as km-thick wedges.

    Invariant: in a basin with its floor at ~200 m and its rim at 1000 m,
    with the water at 400 m and `pitInletBias` 0.8, the deposit (1e-3 and
    2e-2 of the basin volume) keeps its volume to 1e-9 and nothing lies
    above the water; with no water at all, nothing lands above 600 m.
    """
    import shutil
    import subprocess
    import sys

    from _helpers import MPI_TIMEOUT, mpi_child_env

    if nproc > 1 and shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    (tmp_path / "child.py").write_text(_LOW_LAKE_CHILD)
    cmd = ([sys.executable] if nproc == 1 else
           ["mpirun", "-n", str(nproc), sys.executable]) + ["child.py"]
    r = subprocess.run(cmd, cwd=tmp_path, env=mpi_child_env(), capture_output=True,
                       text=True, timeout=MPI_TIMEOUT)
    assert r.returncode == 0 and (tmp_path / "ok").exists(), r.stdout[-3000:] + r.stderr[-3000:]


_PIT_SLOPE_CHILD = _LARGE_LAKE_CHILD.split("MPI.COMM_WORLD.Barrier()")[0] + r"""MPI.COMM_WORLD.Barrier()
model = Model("basin.yml", verbose=False, showlog=False)
try:
    model.applyForces()
    model.flowAccumulation()
    model.fillElevation(sed=True)
    hl = model.hLocal.getArray().copy()
    own = model.inIDs == 1
    p = int(np.argmax(model.pitParams[:, 0]))
    vol = model.pitParams[p, 0]
    inp = model.pitIDs == p
    model.nl_pit_inlet_bias = 0.8
    sel = np.zeros(len(model.pitParams), dtype=bool)
    sel[p] = True
    LW = 400.0
    model._waterSurf = np.where(inp & (hl < LW), LW, hl)
    ngb = model.FVmesh_ngbID
    valid = ngb >= 0
    nb = np.where(valid, ngb, 0)
    dist = np.where(valid, np.linalg.norm(model.lcoords[:, None] - model.lcoords[nb], axis=2), np.inf)
    S = 5.0e-4
    model.nl_pit_slope = S
    depo = np.zeros(len(model.pitParams))
    depo[p] = 2.0e-2 * vol
    delta = model._diffuseLargePit(hl, depo, sel)
    got = COMM.allreduce(float(model.larea[own] @ delta[own]))
    assert abs(got - depo[p]) <= 1.0e-9 * depo[p], got / depo[p]
    assert delta.min() >= 0.0
    z = hl + delta
    above = COMM.allreduce(float(np.max((z - np.maximum(LW, hl))[own & inp], initial=-np.inf)), op=MPI.MAX)
    assert above <= 1.0e-9, above
    # the deposit surface is nowhere steeper than S toward the pit
    # (1 mm per neighbour distance of tolerance: the passes stop at 1 mm)
    slope = np.where(valid & inp[nb] & inp[:, None], (z[:, None] - z[nb] - 2.0e-3) / dist, 0.0).max(axis=1)
    worst = COMM.allreduce(float(np.max(slope[own & inp & (delta > 1.0e-2)], initial=0.0)), op=MPI.MAX)
    assert worst <= S * (1.0 + 1.0e-6), worst
finally:
    model.destroy()
if MPI.COMM_WORLD.rank == 0:
    open("ok", "w").write("ok")
"""


_PIT_SLOPE_DEPTH_CHILD = _PIT_SLOPE_CHILD.split("    delta = model._diffuseLargePit")[0] + r"""    import os
    from gospl.tools.constants import PIT_SLOPE_REL_FLOOR
    D = 20.0
    S = 2.0e-3
    model.nl_pit_slope = S
    # GOSPL_TEST_DEPTH_OFF=1: the same bound with the option off (it must fail)
    model.nl_pit_slope_depth = 0.0 if os.environ.get("GOSPL_TEST_DEPTH_OFF") else D
    delta = model._diffuseLargePit(hl, depo, sel)
    got = COMM.allreduce(float(model.larea[own] @ delta[own]))
    assert abs(got - depo[p]) <= 1.0e-9 * depo[p], got / depo[p]
    assert delta.min() >= 0.0
    z = hl + delta
    above = COMM.allreduce(float(np.max((z - np.maximum(LW, hl))[own & inp], initial=-np.inf)), op=MPI.MAX)
    assert above <= 1.0e-9, above
    # each edge no steeper than S max(exp(-d/D), floor), d the edge's mean
    # depth on the FINAL surface (the limit used the start surface, deeper,
    # so a stricter limit: this bound holds); 2 mm per edge of tolerance
    dep = np.where(inp, np.maximum(LW - z, 0.0), 0.0)
    dedge = 0.5 * (dep[:, None] + dep[nb])
    lim = S * np.maximum(np.exp(-dedge / D), PIT_SLOPE_REL_FLOOR)
    ex = np.where(valid & inp[nb] & inp[:, None], (z[:, None] - z[nb] - 2.0e-3) / dist - lim, -np.inf).max(axis=1)
    worst = COMM.allreduce(float(np.max(ex[own & inp & (delta > 1.0e-2)], initial=-np.inf)), op=MPI.MAX)
    if MPI.COMM_WORLD.rank == 0:
        print("worst excess over the depth limit", worst, flush=True)
    assert worst <= 1.0e-9, worst
finally:
    model.destroy()
if MPI.COMM_WORLD.rank == 0:
    open("ok", "w").write("ok")
"""


@pytest.mark.parametrize("nproc", [1, pytest.param(3, marks=pytest.mark.mpi)])
def test_large_pit_deposit_slope_depth(tmp_path, nproc):
    """
    Protects: the depth-dependent lake-front slope of
    `SEDMesh._pitSlopeLimit` (`diffusion: pitSlopeDepth`), at np=1 and np=3.

    Silent failure prevented (2026-12-17, coupled rift lake): with one slope
    at every depth the limited lake fronts are planes, straight lines on a
    section; with `pitSlopeDepth` the limit falls with depth below the water
    (`pitSlope exp(-d / pitSlopeDepth)`, floored at `PIT_SLOPE_REL_FLOOR`), so
    the fronts curve towards a flat toe.

    Invariant: in the basin of `test_large_pit_deposit_slope_limit`
    (`pitSlope` 2e-3, `pitSlopeDepth` 20 m) the deposit keeps its volume to
    1e-9, stays non-negative and below the water, and no edge of the pit
    with a deposit is steeper than the limit at its final depth. With the
    option off the same check fails (deep fronts at the full `pitSlope`).
    """
    import shutil
    import subprocess
    import sys

    from _helpers import MPI_TIMEOUT, mpi_child_env

    if nproc > 1 and shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    (tmp_path / "child.py").write_text(_PIT_SLOPE_DEPTH_CHILD)
    cmd = ([sys.executable] if nproc == 1 else
           ["mpirun", "-n", str(nproc), sys.executable]) + ["child.py"]
    r = subprocess.run(cmd, cwd=tmp_path, env=mpi_child_env(), capture_output=True,
                       text=True, timeout=MPI_TIMEOUT)
    assert r.returncode == 0 and (tmp_path / "ok").exists(), r.stdout[-3000:] + r.stderr[-3000:]


@pytest.mark.parametrize("nproc", [1, pytest.param(3, marks=pytest.mark.mpi)])
def test_large_pit_deposit_slope_limit(tmp_path, nproc):
    """
    Protects: `SEDMesh._pitSlopeLimit` (`diffusion: pitSlope`), at np=1 and
    np=3.

    Silent failure prevented (2026-12-16, the rift of a coupled ASPECT run):
    the deposit of a large lake piled on the same shoreline nodes step after
    step, so its margin wedges grew straight up against the border faults
    (fronts of 40-50 degrees), whatever `nlPitK`.

    Invariant: in the basin of `test_large_pit_deposit_stays_in_its_lake`
    (water at 400 m, `pitInletBias` 0.8, deposit 2e-2 of the basin volume,
    which slopes up to 1.24e-3 without the limit), with `pitSlope` 5e-4 the
    deposit keeps its volume to 1e-9, stays non-negative and below the water,
    and no node with a deposit stands more than 5e-4 above a neighbour of
    the pit.
    """
    import shutil
    import subprocess
    import sys

    from _helpers import MPI_TIMEOUT, mpi_child_env

    if nproc > 1 and shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    (tmp_path / "child.py").write_text(_PIT_SLOPE_CHILD)
    cmd = ([sys.executable] if nproc == 1 else
           ["mpirun", "-n", str(nproc), sys.executable]) + ["child.py"]
    r = subprocess.run(cmd, cwd=tmp_path, env=mpi_child_env(), capture_output=True,
                       text=True, timeout=MPI_TIMEOUT)
    assert r.returncode == 0 and (tmp_path / "ok").exists(), r.stdout[-3000:] + r.stderr[-3000:]


def test_pit_slope_option_checks(tmp_path):
    """`diffusion: pitSlope` must be a slope >= 0 (0 = off, the default), and
    `pitSlopeDepth` a depth >= 0 (0 = the same slope at every depth)."""
    from gospl.tools.inputparser import ReadYaml

    base = ("name: t\ndomain:\n    npdata: ['m','v','c','z']\n"
            "time:\n    start: 0.\n    end: 1.\n    tout: 1.\n    dt: 1.\n")
    ry = ReadYaml.__new__(ReadYaml)
    import ruamel.yaml as yaml
    for val, ok in (("0.", True), ("0.1", True), ("-0.1", False)):
        ry.input = yaml.YAML(typ="safe", pure=True).load(base + "diffusion:\n    pitSlope: %s\n" % val)
        ry.nlK = 10.0
        if ok:
            ry._extraHillslope()
            assert ry.nl_pit_slope == float(val)
        else:
            with pytest.raises(ValueError):
                ry._extraHillslope()
    for val, ok in (("0.", True), ("50.", True), ("-1.", False)):
        ry.input = yaml.YAML(typ="safe", pure=True).load(
            base + "diffusion:\n    pitSlope: 0.1\n    pitSlopeDepth: %s\n" % val)
        ry.nlK = 10.0
        if ok:
            ry._extraHillslope()
            assert ry.nl_pit_slope_depth == float(val)
        else:
            with pytest.raises(ValueError):
                ry._extraHillslope()


# ---------------------------------------------------------------------------
# River incision stops at sea level (SPL._seaLevelFloor, 2026-12-13)
# ---------------------------------------------------------------------------


def _island_case(path, spl, soil=""):
    """11 x 11 grid of 10 km cells at -2700 m with one cell at -103 m and sea
    level at -120 m: a reef top exposed by a lowstand as a one-cell island
    next to a deep slope (the 10 km global run, 154.26 E 8.13 N)."""
    dx, n = 1.0e4, 11
    X, Y = np.meshgrid(np.arange(n) * dx, np.arange(n) * dx)
    x, y = X.ravel(), Y.ravel()
    cells = []
    for j in range(n - 1):
        for i in range(n - 1):
            a = j * n + i
            cells += [[a, a + 1, a + n + 1], [a, a + n + 1, a + n]]
    z = np.full(x.size, -2700.0)
    island = (n // 2) * n + n // 2
    z[island] = -103.0
    np.savez(path / "isl.npz", v=np.column_stack([x, y, np.zeros_like(x)]),
             c=np.array(cells, dtype=np.int64), z=z)
    (path / "isl.yml").write_text(
        "name: island\n"
        "domain:\n    npdata: ['isl','v','c','z']\n    flowdir: 6\n    bc: 'wwww'\n"
        "    seadepo: True\n"
        "time:\n    start: 0.\n    end: 5000.\n    tout: 5000.\n    dt: 5000.\n"
        "spl:\n    K: 7.7e-5\n    d: 0.\n    m: 0.5\n" + spl +
        "diffusion:\n    hillslopeKa: 0.\n    hillslopeKm: 0.\n"
        "sea:\n    position: -120.\n"
        "climate:\n  - start: 0.\n    uniform: 1.5\n" + soil +
        "output:\n    dir: 'isl_out'\n")
    return "isl.yml", island


@pytest.mark.slow
@pytest.mark.parametrize("case", ["spl", "spl_ed", "nlspl", "nlspl_ed", "soil"])
def test_river_incision_stops_at_sea_level(tmp_path, monkeypatch, case):
    """
    Protects: `SPL._seaLevelFloor`. The implicit stream-power solves measure
    the slope to the receivers; a cell that drains to the sea has sea-floor
    receivers, and nothing kept a land cell above sea level. A reef top
    exposed as a one-cell island 17 m high, 10 km from a -2700 m slope, was
    cut to -221 m in one 5 kyr step (n = 2.5, K 7.7e-5); in the 10 km global
    calibration run such cells lost up to 470 m in one lowstand. Every SPL
    kernel (linear, non-linear, soil; with and without deposition, `G`) must
    stop at sea level.
    """
    from gospl.model import Model

    monkeypatch.chdir(tmp_path)
    spl = {
        "spl": "    G: 0.\n",
        "spl_ed": "    G: 0.1\n",
        "nlspl": "    n: 2.5\n    G: 0.\n",
        "nlspl_ed": "    n: 2.5\n    G: 0.1\n",
        "soil": "    n: 2.5\n    G: 0.1\n",
    }[case]
    soil = ("soil:\n    soilK: 8.0e-6\n    maxProd: 50.e-6\n    depthProd: 0.5\n"
            "    uniform: 1.0\n") if case == "soil" else ""
    yml, island = _island_case(tmp_path, spl, soil)
    m = Model(yml, verbose=False, showlog=False)
    try:
        loc = np.where(m.locIDs == island)[0]
        m.runProcesses()
        h = m.hLocal.getArray()[loc]
        ed = m.cumEDLocal.getArray()[loc]
        # eroded, but not below the -120 m sea level: stopped 1 cm below it
        # (SEA_FLOOR_OFFSET), and the soil creep after the incision moves
        # the cell by ~5e-5 m
        assert np.all(ed < -1.0), ed
        assert np.all(h >= -120.0 - 1.5e-2), h
    finally:
        m.destroy()


def test_enclosed_sea_sink_overflow_fills_its_depression(tmp_path, monkeypatch):
    """
    Protects: what a terminal sink of the marine routing receives beyond its
    room fills the closed depression it lies in (`SEAMesh._sinkOverflowFill`)
    instead of standing on the sink. An enclosed sea fed more than it holds
    (a rift floor just below sea level taking the load of its flanks, with
    `oFill: 0`) had it all on its sink cells: towers of tens of km in the
    coupled rift of the aspect-gospl-global study (2026-12-15).

    A cone with open edges, its centre 20 m below sea level (an enclosed sea
    of 1 km radius), `oFill: 0`, K 1e-4: one step erodes far more than the
    sea holds. Before the fix the sink took 2,555 m; now the deposit fills
    the cone's depression flat (74 m) and the volume is conserved.
    """
    import h5py
    from mpi4py import MPI
    from gospl.model import Model
    from _helpers import FIXTURES_DIR

    d = dict(np.load(FIXTURES_DIR / "flatbig.npz"))
    xy = d["v"][:, :2]
    c = 0.5 * (xy.min(axis=0) + xy.max(axis=0))
    r = np.sqrt(((xy - c) ** 2).sum(axis=1))
    d["z"] = -20.0 + 2.0e-2 * r
    np.savez(tmp_path / "cone.npz", **d)
    text = (FIXTURES_DIR / "flat_wall.yml").read_text()
    text = text.replace("['flatbig','v','c','z']", "['cone','v','c','z']")
    text = text.replace("bc: 'wwww'", "bc: 'oooo'").replace("position: -1000.", "position: 0.")
    text = text.replace("K: 2.e-6", "K: 1.e-4").replace("G: 1.0", "G: 0.")
    text = text.replace("    hillslopeKm: 0.1", "    hillslopeKm: 0.1\n    oFill: 0.")
    text = text.replace("dir: 'flat_wall'", "dir: 'cone_out'")
    (tmp_path / "cone.yml").write_text(text)
    monkeypatch.chdir(tmp_path)
    m = Model("cone.yml", verbose=False, showlog=False)
    try:
        m.runProcesses()
        own = m.inIDs == 1
        ed = m.cumEDLocal.getArray()
        dmax = MPI.COMM_WORLD.allreduce(float(ed[own].max()), op=MPI.MAX)
        ero = MPI.COMM_WORLD.allreduce(float((-np.minimum(ed, 0.0) * m.larea)[own].sum()), op=MPI.SUM)
        dep = MPI.COMM_WORLD.allreduce(float((np.maximum(ed, 0.0) * m.larea)[own].sum()), op=MPI.SUM)
    finally:
        m.destroy()
    assert ero > 0.0
    # the cone's relief within its sea: a fill of the depression stays well
    # below the hundreds of metres (2.5 km before) of a sink tower
    assert dmax < 200.0, "marine deposit of %.0f m on a sink" % dmax
    assert abs(dep - ero) <= 1.0e-2 * ero, "deposited %.4g m3 of %.4g eroded" % (dep, ero)
