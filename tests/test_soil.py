"""
Soil / regolith production, gating and hillslope coupling.

Protects: docs/DESIGN_SOIL_REGOLITH.md.

Split out of the former tests/test_regression.py. Run this group alone with
`pytest -m soil`; see tests/README.md for the marker list.
"""

from __future__ import annotations

import numpy as np
import pytest

from _helpers import FIXTURES_DIR

# Skip the whole module (rather than erroring at collection) when the
# goSPL runtime stack is not installed.
pytest.importorskip(
    "gospl.tools.inputparser",
    reason="goSPL runtime deps (petsc4py / ruamel.yaml / scipy) not installed",
)

pytestmark = [pytest.mark.soil]


def test_soil_subaerial_gate(minimal_ice_soil_model):
    """
    Protects: `Lsoil` is a **subaerial** regolith cover. `soilSPL._subaqueousMask`
    flags marine nodes (`seaID`) AND ponded continental lakes (`pitIDs > -1` with
    `lFill > hl`), and every `Lsoil` write-back (the soil solve + `updateSoilThickness`)
    holds soil at 0 there. This is the coherent subaerial gate that replaced the
    former marine-only add-then-zero (marine deposition added soil that only the
    next fluvial solve wiped, at `seaID` only — continental lakes kept a spurious
    cover). See `DESIGN_SOIL_REGOLITH.md` §3/§5.

    Three-part guard: (a) end-to-end, no soil survives on marine (`seaID`) nodes
    after a full run; (b) a deterministic unit check that a *ponded continental*
    cell is flagged subaqueous (independent of whether the fixture has natural
    lakes) while a non-pit / non-ponded cell is not; (c) ice-covered land is
    **frozen inert** — a soil increment does not change it, and it is preserved
    (not zeroed, unlike the subaqueous case).
    """
    from mpi4py import MPI

    m = minimal_ice_soil_model
    assert m.cptSoil
    m.runProcesses()

    soil = m.Lsoil.getArray()
    assert np.isfinite(soil).all() and (soil >= -1.0e-9).all()

    # (a) marine gate — seaID is stable across the step, so soil must be 0 there.
    assert (soil[m.seaID] == 0.0).all(), "soil left on submarine (seaID) nodes"
    assert MPI.COMM_WORLD.allreduce(len(m.seaID), op=MPI.SUM) > 0, (
        "no marine nodes on the fixture — marine gate not exercised"
    )

    # (b) lake gate — force a synthetic ponded continental cell (a non-marine node
    # made an in-pit cell whose fill/spill level sits above the bed) and confirm
    # the mask flags it; a non-pit node at the same elevation must NOT be flagged.
    hl = m.hLocal.getArray().copy()
    pit_save, fill_save = m.pitIDs.copy(), m.lFill.copy()
    try:
        land = np.ones(m.lpoints, dtype=bool)
        land[m.seaID] = False
        idx = np.where(land)[0]
        if len(idx) > 0:
            j = int(idx[0])
            m.pitIDs[j], m.lFill[j] = 0, hl[j] + 5.0   # ponded 5 m below spill
            assert m._subaqueousMask(hl)[j], (
                "ponded continental lake node not flagged subaqueous"
            )
            m.pitIDs[j] = -1                            # not in a pit anymore
            assert not m._subaqueousMask(hl)[j], (
                "non-pit continental node wrongly flagged subaqueous"
            )
    finally:
        m.pitIDs[:], m.lFill[:] = pit_save, fill_save

    # (c) ice-freeze gate — cover one land cell with ice, apply a uniform +0.5 m
    # soil increment, and confirm the ice cell is preserved unchanged (frozen
    # inert) while a non-ice land cell takes the increment. Distinguishes freeze
    # (preserve) from the subaqueous zero.
    assert getattr(m, "iceOn", False), "fixture is not ice-enabled"
    hl = m.hLocal.getArray()
    land_idx = np.where(~m._subaqueousMask(hl))[0]
    assert len(land_idx) >= 2, "need >=2 subaerial land cells to exercise (c)"
    L0 = m.Lsoil.getArray().copy()
    ice_save = m.iceHL.getArray().copy()
    try:
        j = int(land_idx[0])                            # will be ice-covered
        L0[j] = max(L0[j], 0.3)                         # ensure a nonzero column to preserve
        m.Lsoil.setArray(L0)
        m.iceHL.setArray(np.where(np.arange(m.lpoints) == j, 1.0, 0.0))
        m.tmp.set(0.5)                                  # +0.5 m soil increment everywhere
        m.updateSoilThickness()
        L1 = m.Lsoil.getArray()
        assert np.isclose(L1[j], L0[j]), "soil under ice not frozen (changed)"
        assert L1[j] > 0.0, "frozen ice soil was zeroed (should be preserved)"
        k = int(land_idx[1])                            # non-ice land cell (if not subaqueous)
        if not m._subaqueousMask(hl)[k]:
            assert L1[k] >= L0[k], "non-ice land soil should not lose the increment"
    finally:
        m.iceHL.setArray(ice_save)
        m.Lsoil.setArray(L0)
        m.dm.localToGlobal(m.Lsoil, m.Gsoil)


def test_soil_mode_regolith():
    """
    Protects: soil `mode: regolith` (DESIGN_SOIL_REGOLITH.md Option 2.5, step 2)
    on the intended config — soil + stratigraphy (`time: strat:` → `stratNb>0`).

    In regolith mode `Lsoil` is the WEATHERING-produced regolith only; deposited
    sediment (fluvial transport-limited, lake/pit, marine) is NOT routed into
    `Lsoil` — it lives in the stratigraphy and carries its own SOFT erodibility
    there: a freshly deposited layer gets `stratK = Ksoil/K` (so the SPL bedrock
    term `Kbr·stratK = Ksoil`, i.e. fresh sediment erodes like soil). In lumped
    mode the deposit becomes soil instead, so its `stratK` stays `1.0`.

    Default `mode: lumped` is byte-identical (`regolithSoil=False` → every gate
    takes the legacy branch; the full suite staying green confirms it). Regolith
    mode changes soil BOOKKEEPING (and the *next* step's deposit erodibility), not
    the current step's elevation SOLVE — the depositional growth is removed
    post-solve, the deposition→soil calls are skipped, and the fresh `stratK` is
    written after the erosion solve. So one step from an identical initial state
    gives **identical elevations**, while `Lsoil ≤` the lumped `Lsoil`.
    """
    import os
    from gospl.model import Model

    fx = str(FIXTURES_DIR)
    if not os.path.exists(os.path.join(fx, "minimal_soil_strata.yml")):
        pytest.skip("minimal_soil_strata.yml fixture not present")

    cwd = os.getcwd()
    os.chdir(fx)
    try:
        A = Model("minimal_soil_strata.yml", verbose=False, showlog=False)  # lumped
        B = Model("minimal_soil_strata.yml", verbose=False, showlog=False)  # regolith
    finally:
        os.chdir(cwd)

    try:
        assert A.cptSoil and A.stratNb > 0, "fixture must be soil + stratigraphy"
        assert A.regolithSoil is False, "default soil mode must be lumped"
        B.regolithSoil = True                     # regolith mode

        A.tEnd = A.tNow + 0.5 * A.dt              # exactly one step each
        B.tEnd = B.tNow + 0.5 * B.dt
        A.runProcesses()
        B.runProcesses()

        La, Lb = A.Lsoil.getArray(), B.Lsoil.getArray()
        ha, hb = A.hGlobal.getArray(), B.hGlobal.getArray()

        # (1) regolith mode does not perturb the FIRST-step elevation solve.
        assert np.allclose(ha, hb, rtol=1.0e-9, atol=1.0e-6), (
            "regolith mode changed the elevation solve (should be bookkeeping-only)"
        )
        # (2) regolith soil never exceeds lumped soil (deposition not added).
        assert (Lb <= La + 1.0e-9).all(), "regolith Lsoil exceeds lumped somewhere"
        # (3) finite, non-negative, subaerial gate intact.
        assert np.isfinite(Lb).all() and (Lb >= -1.0e-9).all()
        assert (Lb[B.seaID] == 0.0).all()
        # (4) fresh deposits carry the soft erodibility Ksoil/K in regolith mode,
        #     and stay at 1.0 (never Ksoil/K) in lumped mode.
        ratio = B.Ksoil / B.K
        assert not np.isclose(ratio, 1.0), "fixture must have Ksoil != K to distinguish"
        assert np.isclose(B.stratK, ratio).any(), (
            "no freshly deposited layer carries the soft stratK = Ksoil/K"
        )
        assert not np.isclose(A.stratK, ratio).any(), (
            "lumped-mode deposit stratK should be 1.0, never Ksoil/K"
        )
    finally:
        A.destroy()
        B.destroy()


def test_soil_hillslope_conservation(minimal_ice_soil_model):
    """
    Protects (soil step 4 — hillslope↔soil coupling audit, DESIGN_SOIL_REGOLITH.md
    §5): in a soil run the hillslope step delegates to soil creep
    (`getHillslope` → `diffuseSoil`, so there is no double-count with the plain
    `_hillSlope`/`_hillSlopeNL` path), and that creep is a well-behaved regolith
    transport:

      (1) **conserves volume** — divergence-form diffusion, so the net elevation
          change integrates to ~0 on a closed sphere (no borders);
      (2) **moves the soil with the surface** — ΔLsoil == Δelevation (the creep
          increment is added to both `Lsoil` and `hGlobal`);
      (3) **leaves the bedrock unchanged** — `lHbed = h − Lsoil` is preserved
          (creep moves soil, not rock).

    Guards against a future regression that decouples soil from elevation, moves
    bedrock by creep, or reinstates a double hillslope+soil diffusion.
    """
    m = minimal_ice_soil_model
    assert m.cptSoil
    assert len(m.idBorders) == 0, "expected a closed sphere (no boundary flux)"

    m.tEnd = m.tNow + 0.5 * m.dt
    m.runProcesses()                          # populate realistic soil / elevation

    area = m.larea
    L0 = m.Lsoil.getArray().copy()
    h0 = m.hLocal.getArray().copy()
    sub0 = m._subaqueousMask(h0)
    m.diffuseSoil()                           # isolated soil-creep step
    dh = m.hLocal.getArray() - h0             # elevation change from creep
    dL = m.Lsoil.getArray() - L0              # soil change
    dbed = (m.hLocal.getArray() - m.Lsoil.getArray()) - (h0 - L0)  # lHbed change
    # A node whose under-water status changes during the creep (a depression
    # node the creep moves across FILL_LEVEL_TOL below its fill level) gains
    # or loses its soil through the subaqueous mask, not through the creep:
    # compare soil and elevation changes on the other nodes, and keep such
    # flips rare (one node of the fixture, 0.6 nm from its fill level).
    same = sub0 == m._subaqueousMask(m.hLocal.getArray())
    assert np.count_nonzero(~same) <= max(1, m.lpoints // 200), np.count_nonzero(~same)
    dL, dbed = dL[same], dbed[same]
    dh_all = dh
    dh = dh[same]

    activity = float(np.sum(np.abs(dh_all) * area))
    assert activity > 0.0, "soil creep did nothing — test not exercised"
    # (1) volume-conserving creep on the closed sphere (net ≈ 0), all nodes.
    net = float(np.sum(dh_all * area))
    assert abs(net) / activity < 1.0e-3, "soil creep is not volume-conserving"
    # (2) soil follows the surface.
    assert np.max(np.abs(dL - dh)) < 1.0e-6, "soil change != elevation change"
    # (3) bedrock unchanged by creep.
    assert np.max(np.abs(dbed)) < 1.0e-6, "soil creep moved the bedrock (lHbed changed)"


@pytest.mark.parametrize("case", ["soil", "soil_ngmres", "nlspl_ed", "nlspl_ed_qn"])
def test_snes_converge_on_the_residual(tmp_path, monkeypatch, case):
    """
    Protects: the soil-aware SPL and the non-linear SPL with deposition
    converge on their residual, not on PETSc's default step-size test.

    Until 2026-11-24 their SNES kept PETSc's ``stol = 1e-8``: the quasi-Newton
    solves stopped with ``CONVERGED_SNORM_RELATIVE`` when the line-search step
    became small, with the residual still ~1e-2 (relative ~2e-3), far from
    ``rtol``/``atol`` = 1e-6. The answer was only as accurate as where the step
    collapsed, which depends on the partition (a carbonate run with the soil
    model differed by 7e-4 m between np=1 and np=3). ``stol = 0`` makes them
    stop on the residual (or the iteration limit, then the fallbacks).

    Since 2026-11-29 the soil default is the Newton solve
    (`_solveSoilNewton`), which stops on the residual by construction
    (reason 2, or 3 within the fallback's relaxed tolerance); ``soil_ngmres``
    keeps the SNES check.
    """
    import re
    import shutil

    from gospl.model import Model

    monkeypatch.chdir(tmp_path)
    for f in ("mesh.npz", "soiltemp.npz"):
        shutil.copy(FIXTURES_DIR / f, tmp_path / f)
    if case.startswith("soil"):
        yml = "minimal_soil_strata.yml"
        text = (FIXTURES_DIR / yml).read_text()
        if case == "soil_ngmres":
            text = re.sub(r"(\nsoil:\n)", "\\1    solver: ngmres\n", text, count=1)
            assert "solver: ngmres" in text
        (tmp_path / yml).write_text(text)
        attr = "_snes_soil"
    else:
        text = (FIXTURES_DIR / "minimal.yml").read_text()
        text = text.replace("    m: 0.5", "    n: 1.5\n    m: 0.5", 1)
        text = re.sub(r"    G: [0-9.e+-]+", "    G: 1.", text)
        if case == "nlspl_ed_qn":
            text = text.replace("    n: 1.5\n", "    n: 1.5\n    solver: qn\n", 1)
        yml = "nled.yml"
        (tmp_path / yml).write_text(text)
        attr = "_snes_ed"
    m = Model(yml, verbose=False, showlog=False)
    try:
        m.runProcesses()
        if case == "soil":
            assert m.soil_solver == "newton"
            assert m._soilNewtonReason in (2, 3), (
                f"soil Newton stopped with reason {m._soilNewtonReason}")
            return
        if case == "nlspl_ed":
            assert m.nlspl_solver == "newton"
            assert m._nlNewtonReason in (2, 3), (
                f"non-linear SPL Newton stopped with reason {m._nlNewtonReason}")
            return
        snes = getattr(m, attr)
        assert snes is not None
        reason = snes.getConvergedReason()
        # When the primary fails (< 0) its fallback finishes the step (the
        # quasi-Newton primary of the soil solve can diverge on a stiff step
        # and ngmres take over): check the solver that finished it.
        fb = getattr(m, attr + "_fb", None)
        if reason < 0 and fb is not None:
            attr, reason = attr + "_fb", fb.getConvergedReason()
        # 2 = CONVERGED_FNORM_ABS, 3 = CONVERGED_FNORM_RELATIVE (4 = SNORM)
        assert reason in (2, 3), f"{attr} stopped with reason {reason}"
    finally:
        m.destroy()


def _soil_model(tmp_path, monkeypatch, extra=""):
    import shutil

    from gospl.model import Model

    monkeypatch.chdir(tmp_path)
    for f in ("mesh.npz", "soiltemp.npz"):
        shutil.copy(FIXTURES_DIR / f, tmp_path / f)
    yml = "minimal_soil_strata.yml"
    text = (FIXTURES_DIR / yml).read_text()
    if extra:
        text = text.replace("\nsoil:\n", "\nsoil:\n" + extra, 1)
    (tmp_path / yml).write_text(text)
    return Model(yml, verbose=False, showlog=False)


def test_soil_newton_jacobian(tmp_path, monkeypatch):
    """
    Protects: `soilSPL._soilJacobian` is the derivative of the soil-SPL
    residual (`_form_residual_soil`), checked against finite differences on
    every row, without deposition (the Jacobian leaves out the flux ``Qt``,
    which the coupled solve carries). A wrong sign or a missing term (the
    soil/bedrock switch ``c'``, the slope coefficients) fails it; with it the
    Newton solve converges quadratically (2026-11-29).
    """
    m = _soil_model(tmp_path, monkeypatch)
    try:
        m.runProcesses()   # sets the step state (hOldArray, soilH, Kbr, ...)
        m.fDepa = 0.0
        m.fDep = np.zeros_like(m.fDep)
        x = m.hGlobal.duplicate()
        m.hGlobal.copy(result=x)
        # a state inside the step: part of the soil eroded, slopes kept
        rng = np.random.default_rng(0)
        xa = x.getArray()
        xa -= 0.3 + 0.01 * rng.random(len(xa))
        x.setArray(xa)
        J = m._soilJacobian(x)
        v = x.duplicate()
        v.setArray(rng.standard_normal(len(xa)) * 1.0e-3)
        Jv = x.duplicate()
        J.mult(v, Jv)
        F0, F1 = x.duplicate(), x.duplicate()
        m._form_residual_soil(None, x, F0)
        eps = 1.0e-4
        xe = x.duplicate()
        x.copy(result=xe)
        xe.axpy(eps, v)
        m._form_residual_soil(None, xe, F1)
        fd = (F1.getArray() - F0.getArray()) / eps
        jv = Jv.getArray()
        scale = np.abs(fd).max()
        assert scale > 0.0
        # relative to the largest entry; the clips (S >= 0, hSoil >= 0) make
        # a few rows non-smooth: allow them, but not a systematic error
        err = np.abs(jv - fd) / scale
        assert np.median(err) < 1.0e-6, np.median(err)
        assert (err > 1.0e-3).mean() < 0.01, (err > 1.0e-3).mean()
        for vec in (J, v, Jv, F0, F1, xe, x):
            vec.destroy()
    finally:
        m.destroy()


def test_soil_newton_matches_snes(tmp_path, monkeypatch):
    """
    Protects: the Newton soil solve (default since 2026-11-29) finds the same
    solution as the ``ngmres`` SNES it replaced, on the same system and from
    the same state (``GOSPL_NEWTON_COMPARE`` solves both each step), to the
    SNES tolerance; and it converges on the residual.
    """
    monkeypatch.setenv("GOSPL_NEWTON_COMPARE", "1")
    m = _soil_model(tmp_path, monkeypatch)
    try:
        m.runProcesses()
        assert m._soilNewtonReason in (2, 3)
        assert getattr(m, "_newtonCompareDiff", None) is not None
        assert m._newtonCompareDiff < 1.0e-2, m._newtonCompareDiff
    finally:
        m.destroy()


def test_newton_falls_back_to_the_alternative_direction(tmp_path, monkeypatch):
    """
    Protects: `SPL._newtonSPL` retries an iteration with ``jacobian_alt``
    when the line search fails on the first Jacobian. The soil law passes
    its erodibility frozen at the current state (a Picard step): at the start
    of a step bare-bedrock cells sit on the clip of the soil thickness, where
    the Newton derivative is one-sided; on the goSPL-examples
    mixed_carbonate_clastic margin with ``G > 0`` the first direction did not
    descend from the 4th step on and every step fell back to the SNES (soil
    cost +91 % of the base step instead of +21 %, 2026-11-29). Here the first
    Jacobian is made wrong on purpose (sign flipped, an ascent direction).
    """
    m = _soil_model(tmp_path, monkeypatch)
    try:
        m.runProcesses()
        m.fDepa = 0.0          # no routed flux: the residual needs no fMati
        m.fDep = np.zeros_like(m.fDep)

        def wrong(h):
            J = m._soilJacobian(h)
            J.scale(-1.0)
            return J

        x = m.hGlobal.duplicate()
        args = (x, m.hOld, m._form_residual_soil, wrong, lambda: None,
                m.soil_rtol, m.soil_atol, 20, "soilnewton_", "test")
        r, _ = m._newtonSPL(*args)
        assert r < 0, "a wrong Jacobian alone must fail the line search"
        r, its = m._newtonSPL(*args, jacobian_alt=lambda h: m._soilJacobian(h, frozen=True))
        assert r in (2, 3), (r, its)
        x.destroy()
    finally:
        m.destroy()


class _StubSolver:
    """SNES/KSP stand-in: a failed solve with zero iterations."""
    def getConvergedReason(self):
        return -3
    def getIterationNumber(self):
        return 0
    def getKSP(self):
        return _StubSolver()


class _FailingTS:
    """Stand-in for the soil creep TS whose solve gives up (the converged
    reason of DIVERGED_STEP_REJECTED), to exercise the fallback."""
    def __getattr__(self, name):
        return lambda *a, **k: None
    def getTime(self):
        return 0.0
    def getConvergedReason(self):
        return -5
    def getStepRejections(self):
        return 10
    def getSNESFailures(self):
        return 10
    def getKSPIterations(self):
        return 0
    def getSNES(self):
        return _StubSolver()


def _soil_events(summ, kinds):
    import json
    return [e for l in open(summ) for e in json.loads(l).get("events", [])
            if e["kind"] in kinds]


def test_soil_newton_failure_substeps_without_snes(tmp_path, monkeypatch):
    """
    Protects: a soil Newton solve that fails over the full step goes straight
    to Newton sub-steps, from 2 (`_adaptiveSubstepSoil`), without the SNES
    pair, which never rescued such a step in the 10 km global runs and cost
    up to 200 iterations; every recovered step then took 4 sub-steps.
    """
    from gospl.model import Model
    m = _soil_model(tmp_path, monkeypatch)
    m.destroy()
    summ = tmp_path / "summary.jsonl"
    m = Model("minimal_soil_strata.yml", verbose=False, showlog=False, summary=str(summ))
    try:
        assert m.soil_solver == "newton"
        real = m._solveSoilNewton
        calls = {"n": 0}

        def first_fails(x, guess):
            calls["n"] += 1
            if calls["n"] == 1:
                return -2, 5
            return real(x, guess)

        m._solveSoilNewton = first_fails
        m.tEnd = m.tStart + m.dt
        m.runProcesses()
        assert np.isfinite(m.hGlobal.getArray()).all()
    finally:
        m.destroy()
    ev = _soil_events(summ, {"soil_newton_failed", "soil_snes_fallback", "soil_substep"})
    kinds = [e["kind"] for e in ev]
    assert "soil_snes_fallback" not in kinds, kinds
    sub = [e for e in ev if e["kind"] == "soil_substep"]
    assert sub and sub[0]["converged"] and sub[0]["substeps"] == 2, sub


def test_soil_newton_failure_last_resort_snes(tmp_path, monkeypatch):
    """
    Protects: when every Newton solve fails (full step and all sub-steps), the
    SNES pair is tried over the full step before the step is discarded, so
    the former fallback is kept as the last resort.
    """
    from gospl.model import Model
    m = _soil_model(tmp_path, monkeypatch)
    m.destroy()
    summ = tmp_path / "summary.jsonl"
    m = Model("minimal_soil_strata.yml", verbose=False, showlog=False, summary=str(summ))
    try:
        m._solveSoilNewton = lambda x, guess: (-2, 3)
        m.tEnd = m.tStart + m.dt
        m.runProcesses()
        assert np.isfinite(m.hGlobal.getArray()).all()
        assert m._snes_soil is not None
    finally:
        m.destroy()
    ev = _soil_events(summ, {"soil_newton_failed", "soil_substep"})
    nfail = sum(e["kind"] == "soil_newton_failed" for e in ev)
    assert nfail == 1 + 4, nfail      # the full step, then the first sub-step of N = 2, 4, 8, 16
    sub = [e for e in ev if e["kind"] == "soil_substep"]
    assert sub and sub[0]["substeps"] in (0, 1), sub


def test_soil_newton_coupled_solve_settings(tmp_path, monkeypatch):
    """
    Protects: the coupled elevation/flux solves inside the soil Newton
    (`SPL._coupledSolve` with prefix ``soilnewton_``, G > 0) default to the
    lower Schur factorisation and a relative tolerance of 1e-7 (2026-11-30:
    -9 to -22 % of the soil erosion on a 473k-node sphere, same converged
    solution), while the linear SPL solve (``spl_ed_``) keeps the full
    factorisation; a user value in the options database is kept.
    """
    import petsc4py
    m = _soil_model(tmp_path, monkeypatch)
    opts = petsc4py.PETSc.Options()
    try:
        assert m.fDepa > 0, "the fixture must have G > 0 to use the coupled solve"
        m.tEnd = m.tStart + m.dt
        m.runProcesses()
        assert opts.getString("soilnewton_pc_fieldsplit_schur_fact_type") == "lower"
        assert opts.getReal("soilnewton_ksp_rtol") == 1.0e-7
        if opts.hasName("spl_ed_pc_fieldsplit_schur_fact_type"):
            assert opts.getString("spl_ed_pc_fieldsplit_schur_fact_type") == "full"
    finally:
        m.destroy()


def test_soil_lake_mask_uses_fill_tolerance(tmp_path, monkeypatch):
    """
    Protects: the ponded-lake part of the soil's subaqueous mask
    (`soilSPL._subaqueousMask`) counts a depression node as under water only
    when its fill level is more than ``FILL_LEVEL_TOL`` above it, as
    `gwplex._underLake` does. The fill leaves 1-ulp noise between ``lFill``
    and the elevation that depends on the partition; the strict
    ``lFill > hl`` removed the whole soil of a node sitting at its own fill
    level on some rank counts only (8 nodes, then 7 cm of creep, on a soil
    fixture at np=3; 2026-11-30).
    """
    from gospl.tools.constants import FILL_LEVEL_TOL
    m = _soil_model(tmp_path, monkeypatch)
    try:
        hl = m.hLocal.getArray().copy()
        land = np.where(hl > m.sealevel + 10.0)[0][:3]
        assert len(land) == 3
        m.pitIDs = np.full(m.lpoints, -1, dtype=int)
        m.pitIDs[land] = 0
        m.lFill = hl.copy()
        m.lFill[land[0]] = np.nextafter(hl[land[0]], np.inf)        # 1 ulp: AT its fill
        m.lFill[land[1]] = hl[land[1]] + 0.5 * FILL_LEVEL_TOL       # within the tolerance
        m.lFill[land[2]] = hl[land[2]] + 1.0                        # 1 m of lake
        sub = m._subaqueousMask(hl)
        assert not sub[land[0]] and not sub[land[1]], "a node at its fill level counted as a lake"
        assert sub[land[2]], "a node 1 m under its lake level not counted as a lake"
    finally:
        m.destroy()


def test_soil_creep_ts_falls_back_to_picard(tmp_path, monkeypatch):
    """
    Protects: when the adaptive Rosenbrock TS of the soil creep
    (``creepSolver: ts``) gives up (``DIVERGED_STEP_REJECTED``), `diffuseSoil`
    redoes the step with the Picard creep (`_soilCreepPicard`) and keeps it
    for the rest of the run, instead of aborting. On the 5.9M-node sphere of
    the scaling campaign the TS failed in the third step and every soil job
    died; its backward-Euler fallback failed too (2026-11-29).
    """
    (tmp_path / "a").mkdir(); (tmp_path / "b").mkdir()
    m = _soil_model(tmp_path / "a", monkeypatch, extra="    creepSolver: ts\n")
    try:
        m.runProcesses()
        h_ref = m.hGlobal.getArray().copy()
    finally:
        m.destroy()
    m = _soil_model(tmp_path / "b", monkeypatch, extra="    creepSolver: ts\n")
    try:
        m._ts_soil = _FailingTS()
        m.runProcesses()
        assert m._soilCreepFallback, "the failed TS did not switch to the Picard creep"
        assert m._soilCreepNsub >= 1
        h_fb = m.hGlobal.getArray().copy()
        m._ts_soil = None      # the stand-in has nothing to destroy
    finally:
        m.destroy()
    assert np.isfinite(h_fb).all()
    assert np.abs(h_fb - h_ref).max() < 1.0e-2, np.abs(h_fb - h_ref).max()


def test_soil_creep_solver_option(tmp_path, monkeypatch):
    """
    Protects: ``soil: creepSolver`` defaults to ``picard`` and rejects an
    unknown value with a clear message (the creep keys are read by
    `inputparser._readSoil`).
    """
    m = _soil_model(tmp_path, monkeypatch)
    try:
        assert m.creepSolver == "picard"
        assert (m.creepDz, m.creepDiff, m.creepSub, m.creepIts) == (0.2, 0.25, 200, 1)
    finally:
        m.destroy()
    with pytest.raises(ValueError, match="creepSolver"):
        _soil_model(tmp_path, monkeypatch, extra="    creepSolver: euler\n")


class _FailingKSP:
    """Stand-in for the Picard creep KSP whose solve fails."""
    def __getattr__(self, name):
        return lambda *a, **k: None
    def getConvergedReason(self):
        return -3
    def getIterationNumber(self):
        return 1000


def test_soil_creep_picard_failure_keeps_the_surface(tmp_path, monkeypatch):
    """
    Protects: when a linear solve of the Picard soil creep fails (the Jacobi
    sweeps do not apply and the KSP diverges), `_soilCreepPicard` restores the
    step-start surface (no creep this step), reports the state
    (`_soilCreepDiagnostics`: non-finite counts, ranges, residual) in the run
    summary and the run goes on, instead of aborting or keeping a diverged
    iterate.
    """
    import json
    from gospl.model import Model
    m = _soil_model(tmp_path, monkeypatch)
    m.destroy()
    summ = tmp_path / "summary.jsonl"
    m = Model("minimal_soil_strata.yml", verbose=False, showlog=False, summary=str(summ))
    try:
        m._diffuseJacobi = lambda *a, **k: False
        m._ksp_soilpic = _FailingKSP()
        m.runProcesses()
        assert np.isfinite(m.hGlobal.getArray()).all()
        m._ksp_soilpic = None
    finally:
        m.destroy()
    ev = [e for l in open(summ) for e in json.loads(l).get("events", [])
          if e["kind"] == "soil_creep_failed"]
    assert ev, "the failed creep solve was not reported"
    assert ev[0]["nonfinite_soil"] == 0 and "residual_norm" in ev[0]
    assert ev[0]["ksp_reason"] == -3


def test_soil_creep_picard_matches_ts(tmp_path, monkeypatch):
    """
    Protects: the Picard soil creep (`_soilCreepPicard`, the default since
    2026-11-29) integrates the creep of a step as accurately as the adaptive
    TS it replaced: from the same step-start state, within 3 % rms of the
    creep of a tight TS (atol 1e-6 m), with the sub-step count set by the
    surface change (`_soilCreepSubsteps`, ``creepDz``).

    Silent failure prevented: with the diffusion-number bound alone, the
    count was 1 on the soil_generation example while the creep moved the
    surface by 9 m against a soil decay depth of 0.7 m; the lagged diffusivity
    then put the creep 35 % rms off (``creepDz: 0`` reproduces it here).
    """
    extra = "    creepSolver: picard\n"
    m = _soil_model(tmp_path, monkeypatch, extra=extra)
    m.destroy()
    yml = tmp_path / "minimal_soil_strata.yml"
    text = yml.read_text().replace("hillslopeKa: 0.01", "hillslopeKa: 500.")
    text = text.replace("end: 40", "end: 20000").replace("tout: 20", "tout: 20000")
    text = text.replace("dt: 10.", "dt: 20000.").replace("strat: 10.", "strat: 20000.")
    yml.write_text(text)
    from gospl.model import Model
    res = {}
    for cdz in (0.2, 0.0):
        m = Model(str(yml), verbose=False, showlog=False)
        m.creepDz = cdz
        orig = m._soilCreepPicard

        def probe(x, m=m, orig=orig, cdz=cdz):
            x0 = x.duplicate(); x.copy(x0)
            ts = m._soilCreepTS()
            ts.setTolerances(atol=1e-6, rtol=0.0)
            ts.setTime(0.0); ts.setStepNumber(0)
            ts.setTimeStep(m.dt / 100.0); ts.setMaxTime(m.dt); ts.setMaxSteps(100000)
            y = x0.duplicate(); x0.copy(y)
            ts.solve(y)
            assert ts.getConvergedReason() > 0
            ok = orig(x)
            inc = y.getArray() - x0.getArray()
            err = x.getArray() - y.getArray()
            res[cdz] = (float(np.sqrt(np.mean(err ** 2) / np.mean(inc ** 2))),
                        float(np.abs(inc).max()), m._soilCreepNsub)
            x0.destroy(); y.destroy()
            return ok

        m._soilCreepPicard = probe
        try:
            m.runProcesses()
        finally:
            m.destroy()
    rel, incmax, nsub = res[0.2]
    assert incmax > 0.1, f"the creep is too small to test ({incmax} m)"
    assert rel < 0.03, f"Picard creep {rel:.3f} rms off the TS creep ({nsub} sub-steps): {res}"
    assert res[0.0][0] > 0.03, res[0.0]


def _nled_model(tmp_path, monkeypatch):
    """The minimal fixture with the non-linear law (n = 1.5) and deposition."""
    import re
    import shutil

    from gospl.model import Model

    monkeypatch.chdir(tmp_path)
    for f in ("mesh.npz", "soiltemp.npz"):
        shutil.copy(FIXTURES_DIR / f, tmp_path / f)
    text = (FIXTURES_DIR / "minimal.yml").read_text()
    text = text.replace("    m: 0.5", "    n: 1.5\n    m: 0.5", 1)
    text = re.sub(r"    G: [0-9.e+-]+", "    G: 1.", text)
    (tmp_path / "nled.yml").write_text(text)
    return Model("nled.yml", verbose=False, showlog=False)


def test_nlspl_newton_jacobian(tmp_path, monkeypatch):
    """
    Protects: `nlSPL._edJacobian` is the derivative of the transport-limited
    non-linear SPL residual (`_form_residual_ed`), checked against finite
    differences without the deposition term (the Jacobian leaves out the flux
    ``Qt``, which the coupled solve carries). A wrong slope exponent or
    coefficient fails it; with it the Newton solve converges in 2 iterations
    on a global mesh (2026-11-29). The check runs inside a step, after the
    solve: the residual needs ``fMati``, which the step frees afterwards.
    """
    m = _nled_model(tmp_path, monkeypatch)
    errs = []
    orig = m._solveNL_ed

    def solve_then_check():
        orig()
        if errs:
            return
        x = m._snes_ed_x
        keep, keepK = m.fDep, m.Kbr
        m.fDep = np.zeros_like(keep)
        # a stronger law so that the slope term, not the identity, dominates
        m.Kbr = keepK * 1.0e4
        rng = np.random.default_rng(0)
        J = m._edJacobian(x)
        v = x.duplicate()
        v.setArray(rng.standard_normal(x.getLocalSize()) * 1.0e-3)
        Jv = x.duplicate()
        J.mult(v, Jv)
        F0, F1, xe = x.duplicate(), x.duplicate(), x.duplicate()
        m._form_residual_ed(None, x, F0)
        eps = 1.0e-4
        x.copy(result=xe)
        xe.axpy(eps, v)
        m._form_residual_ed(None, xe, F1)
        # the erosion part only (the identity part is exact by construction)
        va = v.getArray()
        fd = (F1.getArray() - F0.getArray()) / eps - va
        jv = Jv.getArray() - va
        errs.append((np.abs(fd).max(), np.abs(jv - fd)))
        for vec in (J, v, Jv, F0, F1, xe):
            vec.destroy()
        m.fDep, m.Kbr = keep, keepK
        # the step reads the eroded thickness from tmp, which the residual used
        m.tmp.waxpy(-1.0, m.hOld, x)

    m._solveNL_ed = solve_then_check
    try:
        m.runProcesses()
        assert errs, "the non-linear SPL with deposition did not run"
        scale, adiff = errs[0]
        assert scale > 0.0
        err = adiff / scale
        assert np.median(err) < 1.0e-4, np.median(err)   # FD truncation ~2e-6
        assert (err > 1.0e-3).mean() < 0.01, (err > 1.0e-3).mean()
    finally:
        m.destroy()


def test_nlspl_newton_matches_snes(tmp_path, monkeypatch):
    """
    Protects: the Newton solve of the non-linear SPL with deposition (default
    since 2026-11-29) finds the same solution as the ``qn`` SNES it replaced,
    on the same system and from the same state (``GOSPL_NEWTON_COMPARE``
    solves both each step), to the SNES tolerance.
    """
    monkeypatch.setenv("GOSPL_NEWTON_COMPARE", "1")
    m = _nled_model(tmp_path, monkeypatch)
    try:
        m.runProcesses()
        assert m._nlNewtonReason in (2, 3)
        assert getattr(m, "_newtonCompareDiff", None) is not None
        assert m._newtonCompareDiff < 1.0e-2, m._newtonCompareDiff
    finally:
        m.destroy()


def test_soil_depth_prod_required():
    """
    Protects: `soil: depthProd` (the production decay depth `Hs`).

    Silent failure prevented: it defaulted to 0, so the production law
    `exp(-h/Hs)` produced no soil and the maximum soil thickness
    `-ln(bedrockConv) * Hs` was 0, with no message. It is now required and
    positive.
    """
    from gospl.tools.inputparser import ReadYaml

    for soil in ({"soilK": 1.0e-5}, {"soilK": 1.0e-5, "depthProd": 0.0}):
        parser = ReadYaml.__new__(ReadYaml)       # skip the file/IO bootstrap
        parser.input = {"soil": soil}
        with pytest.raises(ValueError, match="depthProd"):
            parser._readSoilInfo()
