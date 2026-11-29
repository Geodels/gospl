import os
import gc
import sys
import petsc4py
from gospl.tools.petscgc import safe_garbage_cleanup
from gospl.tools import runsummary as _rs
import numpy as np
import numpy_indexed as npi

from mpi4py import MPI
from time import process_time

from gospl.tools.constants import BEDROCK_EXPOSED, ICE_COVER_MIN, FILL_LEVEL_TOL

if "READTHEDOCS" not in os.environ:
    from gospl._fortran import fctcoeff
    from gospl._fortran import local_spl
    from gospl._fortran import local_spl_coeff
    from gospl._fortran import jacobiancoeff

MPIrank = petsc4py.PETSc.COMM_WORLD.Get_rank()


class soilSPL(object):
    """
    The class computes river incision expressed using a **stream power formulation** function of river discharge and slope also **accounting for soil production**.

    A non-linear diffusion of soil based on soil thickness is also implemented in this class.

    If the user has turned-on the sedimentation capability, this class will solve implicitly the **stream power formulation** accounting for a sediment transport/deposition term (`Yuan et al, 2019 <https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2018JF004867>`_).
    """

    def __init__(self, *args, **kwargs):
        """
        Initialisation of `soilSPL` class.
        """

        # Regolith soil mode is only fully meaningful with stratigraphy on: it
        # keeps deposited sediment OUT of Lsoil, expecting the stratigraphy
        # (stratK) to carry that sediment's (soft) erodibility. Stratigraphy is
        # enabled purely by the stratal time step `time: strat:` (which sets
        # stratNb>0) — NOT by a `strata:` block (that is only for initial layers).
        # Without it `_surfaceK` returns 1.0, so a fresh deposit erodes at raw
        # bedrock K (harder than lumped mode would make it). Warn rather than
        # hard-fail: erosional/low-deposition runs can still use regolith mode
        # sensibly. See DESIGN_SOIL_REGOLITH.md §5.
        if (
            getattr(self, "regolithSoil", False)
            and getattr(self, "cptSoil", False)
            and getattr(self, "stratNb", 0) == 0
            and MPIrank == 0
        ):
            print(
                "[soil] WARNING: mode 'regolith' without stratigraphy — deposited "
                "sediment has no soft-erodibility home and will erode as bedrock. "
                "Define a stratal time step ('time: strat:', which sets stratNb>0) "
                "so deposits are recorded with soft stratK, or use mode 'lumped'.",
                flush=True,
            )

        # Soil-SPL SNES controls. These are normally set from the YAML soil
        # block by the input parser; fall back to robust defaults when soilSPL
        # is built standalone (e.g. unit tests).
        self.soil_rtol = getattr(self, "soil_rtol", 1.0e-6)
        self.soil_atol = getattr(self, "soil_atol", 1.0e-6)
        self.soil_maxit = getattr(self, "soil_maxit", 500)
        self.soil_pc = getattr(self, "soil_pc", "hypre")
        self.soil_solver = getattr(self, "soil_solver", "newton")
        self.soil_newton_maxit = getattr(self, "soil_newton_maxit", 50)
        self._soilNewtonReason = None

        # Cached SNES + helper vectors for the soil-aware SPL solver; created
        # lazily on first call and reused across timesteps.
        self._snes_soil = None
        self._snes_soil_f = None
        self._snes_soil_x = None

        # Robustness fallback SNES (L-BFGS quasi-Newton); created lazily and
        # only used on timesteps where the primary solver fails to converge.
        self._snes_soil_fb = None
        self._snes_soil_fb_f = None

        # Cached TS for the non-linear soil diffusion (rosw scheme); created
        # lazily on first call and reused across timesteps.
        self._ts_soil = None
        # Picard soil creep (`_soilCreepPicard`): KSP used when the Jacobi
        # sweeps do not apply, right-hand side and step-start Vecs; the
        # adaptive TS (creepSolver: ts) switches to it when it gives up
        self._ksp_soilpic = None
        self._soilPicB = None
        self._soilPicX0 = None
        self._soilCreepNsub = 0
        self._soilCreepFallback = False
        # channel cells held fixed in the soil creep (`channelQ`), or None
        self._soilChan = None
        self._ts_soil_x = None

        # Maximum soil (regolith) thickness — the depth at which soil production
        # has decayed to a fraction `Sperc` (= soil.bedrockConv) of its surface
        # rate, i.e. `-ln(Sperc)*Hs`. Applied as a clip in the two Lsoil
        # write-backs. When `Sperc == 0` (bedrockConv: 0, meaning "no bedrock-
        # conversion depth") there is NO maximum: use +inf so the clips
        # (`nHsoil > soil_transition`) are no-ops — a true no-cap. (Was 100.0 m,
        # which silently imposed a large-but-finite cap on a `bedrockConv: 0` run.)
        if self.Sperc > 0:
            self.soil_transition = -np.log(self.Sperc) * self.Hs
        else:
            self.soil_transition = np.inf
        self.Gsoil = self.hGlobal.duplicate()
        self.Lsoil = self.hLocal.duplicate()
        self.lHbed = self.hLocal.duplicate()
        self.gHbed = self.hGlobal.duplicate()

        # Allocate initial soil thicknesses
        if self.soilFile is not None:
            loadData = np.load(self.soilFile)
            soilH = loadData[self.soilData]
            self.Lsoil.setArray(soilH[self.locIDs])
            self.localToGlobal(self.Lsoil, self.Gsoil)
        else:
            # Create an uniform soil thickness distribution
            self.Gsoil.set(self.cstSoilH)
            self.Lsoil.set(self.cstSoilH)

        # Initialise the bedrock elevation (base of the soil/regolith mantle,
        # lHbed = z − Lsoil) from the start. It is refreshed each soil step
        # (diffuseSoil), but the groundwater `aquifer_base: from_soil` coupling
        # reads it on the first step — before the first soil update — so it must
        # already hold a valid value here rather than an empty duplicate.
        self.lHbed.waxpy(-1.0, self.Lsoil, self.hLocal)
        self.gHbed.waxpy(-1.0, self.Gsoil, self.hGlobal)

        # If temperatures dataset is provided then compute the corresponding soil production rate
        if self.tempFile is not None:
            Tref = self.tempRef + 273.15
            loadData = np.load(self.tempFile)
            # Subset the full-mesh temperature map to this rank's local nodes
            # (mirrors the soilFile branch above). Without [self.locIDs] the
            # derived prodSoil stays global (mpoints) and broadcasts against
            # the local hSoil/rainVal arrays only when MPIsize==1; in parallel
            # (lpoints < mpoints) it raises a ValueError shape mismatch.
            T = loadData[self.tempData][self.locIDs] + 273.15  # Conversion to Kelvin
            # Compute Arrhenius term, including Ea / R T0 term
            R = 8.314  # Gas constant (J/mol/K)
            Arr_terms = self.energyAct * (1./Tref - 1./T) / R
            self.prodSoil = self.P0 * np.exp(Arr_terms)
        else:
            self.prodSoil = self.P0 * np.ones(len(self.locIDs))

        return

    def _form_residual_soil(self, snes, h, F):
        """
        The nonlinear system (SNES) at each time step is solved iteratively by assessing the residual of the SPL equation accounting for erosion, deposition (transport-limited) and soil production.

        Parameters:
        -----------
        snes : PETSc.SNES: The snes object.
        h : PETSc.Vec: The current solution vector (h^{n+1}) at the new time step.
        F : PETSc.Vec: The residual vector to be filled.
        """

        # Current state
        self.dm.globalToLocal(h, self.hl)
        h_array = self.hl.getArray()

        # Compute slope
        S = local_spl(self.flowDir, h_array, self.rcvIDi,
                      self.distRcvi, self.wghtVali)
        S[S < 0.] = 0.

        # Compute upstream sediment flux
        if self.fDepa > 0:
            self.tmp.waxpy(-1.0, h, self.hOld)
            self.tmp1.pointwiseMult(self.tmp, self.areaGlobal)
            self.tmp1.scale(1. / self.dt)
            self._solve_KSP(True, self.fMati, self.tmp1, self.tmp, dag=True)
            self.dm.globalToLocal(self.tmp, self.tmpL)
            Qt = self.tmpL.getArray()
            self._soilQtNeg = Qt < 0.
            Qt[Qt < 0.] = 0.
            Qt[self.seaID] = 0.

        # Compute soil thickness based on changes in elevation and soil production rates
        hSoil = self.soilH + h_array - self.hOldArray
        hSoil[hSoil < 0] = 0.
        # Regolith mode: the fluvial transport-limited DEPOSITION part of the
        # elevation change is sediment (stratigraphy), not weathering regolith,
        # so record its growth to be removed from Lsoil at write-back (erosion
        # still strips soil). Recomputed each residual eval; the eval at the SNES
        # solution is the one used. See DESIGN_SOIL_REGOLITH.md §5.
        if self.regolithSoil:
            self._soilDepoGrowth = np.maximum(0.0, h_array - self.hOldArray)
        if self.tempFile is not None:
            # In this case, the soil production needs to be scaled with local rainfall as the soil production parameter refers here to the precipitation factor a0 in Norton et al. (2013) EQ. 8
            # http://dx.doi.org/10.1016/j.geomorph.2013.08.030
            hSoil += self.dt * self.prodSoil * self.rainVal * np.exp(-hSoil / self.Hs)
        else:
            hSoil += self.dt * self.prodSoil * np.exp(-hSoil / self.Hs)
        self.nsoilH = hSoil.copy()

        # Residuals based on the equation
        # h(t+dt) (1-G) - h(t) (1-G) + dt * K * A^m * S^n - dt * G * Qt / Area = 0
        res = (h_array - self.hOldArray) * (1.0 - self.fDep)
        res += self.Kbr * np.exp(-hSoil / self.h_star) * S**self.spl_n
        res += self.K_soil * (1.0 - np.exp(-hSoil / self.h_star)) * S**self.spl_n
        if self.fDepa > 0:
            res -= self.fDep * self.dt * Qt / self.larea

        # Residual vector
        F.setArray(res[self.glIDs])

        return

    def _monitorsoil(self, snes, its, norm):
        """
        Non-linear SPL with soil production solver convergence evaluation.
        """

        if MPIrank == 0 and its % 10 == 0:
            print(f"  ---  Non-linear soil SPL solver iteration {its}, Residual norm: {norm}", flush=True)

    def _build_soil_snes(self, primary=True):
        """
        Construct (and return) a soil-SPL SNES solver and its residual vector.

        Two configurations are available:

        * **primary** (``primary=True``) -- a Nonlinear GMRES accelerator
          (``ngmres``) right-preconditioned by Nonlinear Richardson
          (``nrichardson``). No Jacobian is set, so the Richardson sweep takes
          plain residual steps (``x - lambda F(x)``) and the ``cg`` KSP and its
          preconditioner configured below are not applied. Since 2026-11-29
          this pair is the fallback of the Newton solve (`_solveSoilNewton`),
          or the primary with ``soil: solver: ngmres | qn``.
        * **fallback** (``primary=False``) -- a limited-memory quasi-Newton
          solver (``qn``, L-BFGS) with a matrix-free critical-point line search.
          It builds an approximate Jacobian from secant updates (no analytic
          Jacobian required) and is markedly more robust for stiff problems; it
          runs only when the primary solver fails to converge.

        Each SNES gets its own PETSc options prefix so per-solver options (e.g.
        the line-search type) do not leak into the model's other SNES/KSP
        objects.

        :arg primary: select the primary (True) or fallback (False) solver.

        :return: the configured ``(SNES, residual Vec)`` pair.
        """

        opts = petsc4py.PETSc.Options()
        snes = petsc4py.PETSc.SNES().create(comm=petsc4py.PETSc.COMM_WORLD)
        f = self.hGlobal.duplicate()
        snes.setFunction(self._form_residual_soil, f)
        if self.verbose:
            snes.setMonitor(self._monitorsoil)

        if primary:
            prefix = "soilspl_"
            # with the Newton solve first, the SNES pair is its fallback
            solver = "qn" if self.soil_solver == "newton" else self.soil_solver
            snes.setTolerances(rtol=self.soil_rtol, atol=self.soil_atol,
                               max_it=self.soil_maxit,
                               stol=0.0)
        else:
            prefix = "soilsplfb_"
            # The fallback only runs when the primary has already stalled, so
            # use the *other* method (the two are complementary: a fast
            # quasi-Newton vs the globally-convergent multigrid-preconditioned
            # accelerator), with a relaxed relative tolerance and a larger
            # iteration budget as a last resort.
            solver = "qn" if self.soil_solver == "ngmres" else "ngmres"
            snes.setTolerances(rtol=max(self.soil_rtol * 100.0, 1.0e-4),
                               atol=self.soil_atol,
                               max_it=max(2 * self.soil_maxit, 200),
                               stol=0.0)
        snes.setOptionsPrefix(prefix)

        if solver == "ngmres":
            snes.setType("ngmres")
            # Nonlinear right-preconditioner: one Richardson sweep per outer
            # iteration is what engages the Krylov solve + multigrid PC.
            npc = snes.getNPC()
            npc.setType("nrichardson")
            npc.setTolerances(max_it=1)
            ksp = npc.getKSP()
            ksp.setType("cg")
            pc = ksp.getPC()
            pc.setType(self.soil_pc)
            if self.soil_pc == "hypre":
                opts["pc_hypre_type"] = "boomeramg"
                pc.setFromOptions()
            ksp.setTolerances(rtol=1.0e-6)
        else:
            # Limited-memory quasi-Newton (L-BFGS): builds curvature from secant
            # updates (no analytic Jacobian) and typically converges in far
            # fewer iterations than the ngmres accelerator on this stiff
            # residual. Critical-point line search is matrix-free (the 'bt'
            # backtracking search requires a Jacobian, which qn does not form).
            snes.setType("qn")
            opts[prefix + "snes_qn_type"] = "lbfgs"
            opts[prefix + "snes_linesearch_type"] = "cp"

        snes.setFromOptions()
        return snes, f

    def _soilErodibility(self, PA, surfK):
        """
        (Re)build the dt-scaled stream-power erodibility coefficients ``Kbr``
        (bedrock) and ``K_soil`` (soil layer) for the CURRENT ``self.dt`` and
        ``self.hOldArray``. The erosion limiter follows the current elevation
        (drop to the receiver), so this is recomputed per sub-step by the
        adaptive sub-stepper as well as once for the full step.
        """
        dh = (self.hOldArray[:, None] - self.hOldArray[self.rcvIDi]).max(axis=1)
        elimiter = np.divide(dh, dh + 1.0e-2, out=np.zeros_like(dh),
                             where=dh != 0)
        if self.sedfacVal is not None:
            self.Kbr = self.K * surfK * self.sedfacVal * (self.rainVal ** self.coeffd)
        else:
            self.Kbr = self.K * surfK * (self.rainVal ** self.coeffd)
        self.Kbr *= self.dt * (PA ** self.spl_m) * elimiter
        self.Kbr[self.seaID] = 0.0
        self.K_soil = self.Ksoil * self.dt * (PA ** self.spl_m) * elimiter
        self.K_soil[self.seaID] = 0.0

    def _soilSNESsolve(self, x, guess, snes=True, newton=True):
        """
        Solve the soil-SPL SNES into ``x`` from initial guess ``guess``: the
        primary solver, then the complementary quasi-Newton / ngmres fallback on
        failure (same primary→fallback net as the flow KSP). Returns the final
        converged reason (``>= 0`` converged, ``< 0`` both failed). Prints only
        the informational "fallback recovered" line; the caller decides what to
        do on an outright failure (sub-step, then discard).

        With ``soil: solver: newton``: ``snes=False`` returns after a failed
        Newton solve without trying the SNES pair (`_solveSoil` sub-steps
        first: in the 10 km global runs the pair never rescued a step a Newton
        solve had failed, and cost up to 200 iterations); ``newton=False``
        skips the Newton solve (the last resort of `_adaptiveSubstepSoil`).
        """
        if self.soil_solver == "newton" and newton:
            r, its = self._solveSoilNewton(x, guess)
            self._soilNewtonReason = r
            if r >= 0:
                _rs.record(self, "soil_newton", its=int(its), relaxed=bool(r == 3))
                return r
            _rs.record(self, "soil_newton_failed", reason=int(r), its=int(its),
                       rel_residual=float(getattr(self, "_newtonRel", -1.0)))
            if not snes:
                return r
            if MPIrank == 0:
                print("Soil SPL: Newton solve did not converge (reason %d after "
                      "%d its); SNES fallback." % (r, its), flush=True)
        if self.soil_solver == "newton" and self._snes_soil is None:
            self._snes_soil, self._snes_soil_f = self._build_soil_snes(primary=True)
        guess.copy(result=x)
        self._snes_soil.solve(None, x)
        r = self._snes_soil.getConvergedReason()
        if r < 0:
            if self._snes_soil_fb is None:
                self._snes_soil_fb, self._snes_soil_fb_f = self._build_soil_snes(
                    primary=False
                )
            r0, it0 = r, self._snes_soil.getIterationNumber()
            guess.copy(result=x)
            self._snes_soil_fb.solve(None, x)
            r = self._snes_soil_fb.getConvergedReason()
            _rs.record(self, "soil_snes_fallback", primary_reason=int(r0),
                       primary_its=int(it0), reason=int(r),
                       its=int(self._snes_soil_fb.getIterationNumber()))
            if MPIrank == 0 and r >= 0:
                pn = "qn" if self.soil_solver == "newton" else self.soil_solver
                fn = "qn" if pn == "ngmres" else "ngmres"
                print(
                    "Soil SPL: primary (%s) stalled (reason %d after %d its); "
                    "%s fallback converged (reason %d, %d its)."
                    % (pn, r0, it0, fn, r, self._snes_soil_fb.getIterationNumber()),
                    flush=True,
                )
        return r

    def _soilJacobian(self, x, frozen=False):
        """
        Jacobian of the soil-SPL residual (`_form_residual_soil`) at the
        global elevation ``x``, without the dependence of the upstream
        sediment flux ``Qt`` (the coupled solve carries it) and of the clips
        (``hSoil >= 0``, ``Qt >= 0``):

        .. math::

            J_{ii} = (1 - f_{dep}) + c'_i S_i^n + c_i\\, n S_i^{n-1} \\sum_k w_k / d_k,
            \\qquad J_{ik} = -c_i\\, n S_i^{n-1} w_k / d_k

        with :math:`c = K_{br} e + K_s (1 - e)`, :math:`e = \\exp(-h_s / h^*)`
        and :math:`c' = (K_s - K_{br})\\, e\\, (\\partial h_s / \\partial h) / h^*`
        (the soil thins as the surface is lowered). Where soil is less erodible
        than bedrock :math:`c' < 0` can make the diagonal small: that term is
        then limited to half the rest of the diagonal (a quasi-Newton step;
        the line search keeps the iteration descending). Only owned rows are
        set.

        Uses the scratch local Vec ``hl``.

        :arg x: global Vec, current elevation
        :arg frozen: leave out :math:`c'` (the erodibility frozen at ``x``:
            a Picard step), the fallback direction of `SPL._newtonSPL`
        :return: assembled PETSc matrix (the caller destroys it); its diagonal
            includes ``fDep`` (``1 + ...``), as the erosion matrix of
            `SPL._coupledSolve`.
        """
        self.dm.globalToLocal(x, self.hl)
        h = self.hl.getArray()
        hs0 = self.soilH + h - self.hOldArray
        pos = hs0 > 0.0
        hs0 = np.where(pos, hs0, 0.0)
        if self.tempFile is not None:
            prod = self.dt * self.prodSoil * self.rainVal
        else:
            prod = self.dt * self.prodSoil
        ep = np.exp(-hs0 / self.Hs)
        hs = hs0 + prod * ep
        dhs = np.where(pos, 1.0 - prod * ep / self.Hs, 0.0)
        e = np.exp(-hs / self.h_star)
        c = self.Kbr * e + self.K_soil * (1.0 - e)
        dc = (self.K_soil - self.Kbr) * e * dhs / self.h_star

        S, coeffs = local_spl_coeff(self.flowDir, h, self.rcvIDi,
                                    self.distRcvi, self.wghtVali)
        n = self.spl_n
        Sn = np.zeros_like(S)
        dSn = np.zeros_like(S)
        up = S > 0.0
        Sn[up] = S[up] ** n
        dSn[up] = n * S[up] ** (n - 1.0)
        rest = (1.0 - self.fDep) + c * dSn * coeffs[:, 0]
        soilTerm = 0.0 if frozen else np.maximum(dc * Sn, -0.5 * rest)
        diag = rest + soilTerm + self.fDep
        off = (c * dSn)[:, None] * coeffs[:, 1:]
        return self._receiverMatrix(diag, self.rcvIDi[:, : self.flowDir],
                                    off[:, : self.flowDir], owned_only=True)

    def _solveSoilNewton(self, x, guess):
        """
        Newton solve of the soil-SPL residual (`_form_residual_soil`) into
        ``x`` (from the current elevation), the default soil solver since
        November 2026 (``soil: solver: newton``).

        Each iteration solves :math:`J \\delta = -F` with the Jacobian of
        `_soilJacobian`: in drainage order (`_solve_KSP`, ``dag=True``)
        without deposition, or with the coupled erosion-deposition solve of
        `SPL._coupledSolve` (the upstream sediment flux as the second field)
        with ``G > 0``; then a backtracking line search on the residual norm.
        Converged on the residual 2-norm as the SNES solvers (``rtol``,
        ``atol`` of the ``soil`` block).

        The ``ngmres`` + ``nrichardson`` and ``qn`` solvers it replaces stalled
        on global meshes, where the erodibility switches from the soil to the
        bedrock value within a step (on a 370,830-node sphere, 500 ``ngmres``
        iterations every step, each with a routing solve, and up to 350 s a
        step).

        The iteration is `SPL._newtonSPL` (scratch Vecs listed there).

        :arg x: global Vec receiving the solution
        :arg guess: global Vec, starting elevation
        :return: ``(reason, iterations)``: reason ``2`` converged (``rtol``,
            ``atol``), ``3`` stagnated within the relaxed tolerance of the SNES
            fallback (``max(100 rtol, 1e-4)`` relative), ``< 0`` not converged
            (the caller falls back to the SNES solvers).
        """
        return self._newtonSPL(
            x, guess, self._form_residual_soil, self._soilJacobian,
            lambda: self._soilQtNeg, self.soil_rtol, self.soil_atol,
            self.soil_newton_maxit, "soilnewton_", "soil",
            jacobian_alt=lambda h: self._soilJacobian(h, frozen=True))

    def _adaptiveSubstepSoil(self, x, PA, surfK):
        """
        Adaptive sub-stepping for the soil-SPL solve when the full-Δt SNES
        diverges. The divergence is a stiffness problem: a de-armoured node that
        has just captured a large discharge demands an enormous single-step
        incision (``Kbr·Sⁿ`` with ``Kbr ∝ Δt·A^m``), so the slope term overshoots
        and the residual grows. Because ``Kbr ∝ Δt``, splitting the step into
        ``N`` increments of ``Δt/N`` cuts the demanded per-solve incision by
        ``N`` until the residual is smooth enough to converge; summing the
        increments recovers the FULL step's erosion (unlike simply discarding).

        Escalates ``N`` over ``_soilSubstepN`` (default 4, 8, 16); accepts the
        first ``N`` whose every sub-step converges. If none does, the step is
        discarded (revert to the prior elevation) as a last resort. On success
        the step-start bookkeeping (``hOld``/``hOldArray``/``soilH``/``dt``) is
        restored and one final residual evaluation rebuilds ``nsoilH`` /
        ``_soilDepoGrowth`` consistently with the full step (used by the soil
        update). Returns the final reason (``0`` sub-stepped OK, ``-1``
        discarded).
        """
        dt_full = self.dt
        hstart = self.hOld.getArray().copy()          # step-start (owned) elevation
        hOldArray0 = self.hOldArray.copy()
        soilH0 = self.soilH.copy()

        converged, used = False, 0
        # Newton failures go straight to sub-steps (no SNES pair), from 2
        # sub-steps: every recovered step of the 10 km global runs needed 4
        # sub-steps of ~18 Newton iterations after the pair had failed.
        nlist = (2, 4, 8, 16) if self.soil_solver == "newton" else (4, 8, 16)
        for N in getattr(self, "_soilSubstepN", nlist):
            x.setArray(hstart)                        # running elevation ← step start
            self.soilH = soilH0.copy()
            self.dt = dt_full / N
            ok = True
            for _ in range(N):
                x.copy(result=self.hOld)              # sub-step start = current elevation
                self.dm.globalToLocal(self.hOld, self.hOldLocal)
                self.hOldArray = self.hOldLocal.getArray().copy()
                self._soilErodibility(PA, surfK)      # Kbr/K_soil at Δt/N + current elev
                if self._soilSNESsolve(x, self.hOld, snes=False) < 0:
                    ok = False
                    break
                self.soilH = self.nsoilH.copy()       # soil carried across sub-steps
            if ok:
                converged, used = True, N
                break

        # Restore full-step bookkeeping (step-start state, full Δt) so the eroded
        # thickness `x − hOld` and the soil update reflect the whole step.
        self.dt = dt_full
        self.hOld.setArray(hstart)
        self.dm.globalToLocal(self.hOld, self.hOldLocal)
        self.hOldArray = hOldArray0
        self.soilH = soilH0
        if not converged and self.soil_solver == "newton":
            # the SNES pair over the full step (Newton's former fallback)
            self._soilErodibility(PA, surfK)
            if self._soilSNESsolve(x, self.hOld, newton=False) >= 0:
                converged, used = True, 1
        if not converged:
            x.setArray(hstart)                        # last resort: no erosion this step
        # Rebuild nsoilH / _soilDepoGrowth (Kbr-independent) at the final
        # elevation with the full-Δt production convention.
        self._form_residual_soil(self._snes_soil, x, self.tmp)
        _rs.record(self, "soil_substep", converged=bool(converged), substeps=int(used))
        if MPIrank == 0:
            if converged:
                print(
                    "  Soil SPL: full-Δt solve diverged — converged via %d "
                    "sub-steps (Δt/%d); fluvial erosion retained." % (used, used),
                    flush=True,
                )
            else:
                print(
                    "  Soil SPL: still diverged after sub-stepping — discarded "
                    "(no fluvial erosion this step).",
                    flush=True,
                )
        return 0 if converged else -1

    def _solveSoil(self):
        """
        Solves the non-linear stream power law for the transport limited and soil case. This calls the following *private function*:

        - _form_residual_soil

        .. note::

            PETSc SNES approach is used to solve the nonlinear equation without forming an analytic Jacobian. The primary solver is a Nonlinear GMRES accelerator (``ngmres``) right-preconditioned by Nonlinear Richardson (``nrichardson``), whose Krylov solve uses a Preconditioned Conjugate Gradient (``cg``) method with a multi-grid preconditioner (HYPRE BoomerAMG by default). If the primary solver stalls on the stiff soil-production residual, a limited-memory quasi-Newton fallback (``qn``, L-BFGS) with a critical-point line search is used. The iteration budget, tolerances and preconditioner are configurable through the YAML ``soil`` block (``maxIter``, ``rtol``, ``atol``, ``pcType``).
        """

        self.hOldArray = self.hLocal.getArray().copy()

        # Get soil thickness from previous time step
        self.soilH = self.Lsoil.getArray().copy()
        # Consider bedrock exposed when soil thickness is below 10 cm
        self.soilH[self.soilH < BEDROCK_EXPOSED] = 0.0

        # Upstream-averaged mean annual precipitation rate based on drainage area
        PA = self.FAL.getArray()

        # Per-node erodibility multiplier from the top of the local
        # stratigraphic column (1.0 = use self.K as-is). Only scales the
        # *bedrock* SPL coefficient; the soil-layer K is governed by
        # `self.Ksoil` and is left unchanged.
        # Fold in the dual-lithology erodibility blend (1.0 everywhere when
        # single-fraction, so behaviour is unchanged): K_eff = K*surfK*litK.
        surfK = self._surfaceK() * self._surfaceLithoK()

        # Dimensionless depositional coefficient fDep = fDepa*area / PA (step-
        # constant — depends on drainage area, not on Δt or the evolving
        # elevation). Floor the denominator at the cap value (num/0.99) so a
        # denormal-tiny PA — more likely with evaporation reducing the discharge —
        # does not overflow to inf before the 0.99 cap; bit-identical to dividing
        # then clamping.
        num = self.fDepa * self.larea
        self.fDep = np.divide(
            num, np.maximum(PA, num / 0.99),
            out=np.zeros_like(PA), where=PA != 0,
        )
        self.fDep[self.seaID] = 0.
        self.fDep[self.fDep > 0.99] = 0.99
        if self.flatModel:
            self.fDep[self.outletIDs] = 0.

        # dt-scaled erodibility (erosion limiter + Kbr / K_soil) for the full step.
        self._soilErodibility(PA, surfK)

        if self._snes_soil_x is None:
            self._snes_soil_x = self.hGlobal.duplicate()
        if self._snes_soil is None and self.soil_solver != "newton":
            self._snes_soil, self._snes_soil_f = self._build_soil_snes(primary=True)

        x = self._snes_soil_x
        r = self._soilSNESsolve(x, self.hGlobal, snes=False)

        # When the full-Δt solve diverges (both primary and fallback), retry with
        # adaptive sub-stepping — Δt/N increments make the demanded per-solve
        # incision small enough to converge, and summing them recovers the full
        # step's erosion. Only a still-diverging step (after sub-stepping) is
        # discarded. See `_adaptiveSubstepSoil`.
        if r < 0:
            self._adaptiveSubstepSoil(x, PA, surfK)

        if os.environ.get("GOSPL_NEWTON_COMPARE") and self.soil_solver == "newton":
            # trace only: the same system solved by the ngmres SNES from the
            # same state, and the difference of the two solutions
            if getattr(self, "_cmp_snes", None) is None:
                keep = self.soil_solver
                self.soil_solver = "ngmres"
                self._cmp_snes, self._cmp_f = self._build_soil_snes(primary=True)
                self.soil_solver = keep
            y = x.duplicate()
            self.hGlobal.copy(result=y)
            self._cmp_snes.solve(None, y)
            rc = self._cmp_snes.getConvergedReason()
            y.axpy(-1.0, x)
            dmax = y.norm(petsc4py.PETSc.NormType.INFINITY)
            y.destroy()
            self._newtonCompareDiff = max(getattr(self, "_newtonCompareDiff", 0.0), dmax)
            self._form_residual_soil(None, x, self.tmp)
            if MPIrank == 0:
                print("  [soil compare] ngmres reason %d its %d: max |x_ngmres - x_newton| = %.3e m"
                      % (rc, self._cmp_snes.getIterationNumber(), dmax), flush=True)

        if os.environ.get("GOSPL_NEWTON_TRACE"):
            # residual at the start and at the solution (the last evaluation
            # is at the solution, so nsoilH stays consistent)
            Ft = self.hGlobal.duplicate()
            self._form_residual_soil(None, self.hGlobal, Ft)
            f0t = Ft.norm()
            self._form_residual_soil(None, x, Ft)
            f1t = Ft.norm()
            fit = Ft.norm(petsc4py.PETSc.NormType.INFINITY)
            Ft.destroy()
            if MPIrank == 0:
                print("  [soil solve] %s reason %d: |F| %.4e -> %.4e (rel %.2e), |F|inf %.3e"
                      % (self.soil_solver, r, f0t, f1t, f1t / f0t, fit), flush=True)

        # Get eroded sediment thicknesses
        self.tmp.waxpy(-1.0, self.hOld, x)

        # Update soil thicknesses
        nHsoil = self.nsoilH.copy()
        # Regolith mode: remove the fluvial transport-limited DEPOSITION growth
        # (post-solve, so the SNES residual — and its smoothness — is untouched).
        # Lsoil then reflects weathering production + erosion only; the deposit is
        # tracked by the stratigraphy. Erosion (negative elevation change) still
        # strips soil via nsoilH. See DESIGN_SOIL_REGOLITH.md §5.
        if self.regolithSoil:
            nHsoil = nHsoil - self._soilDepoGrowth
        # No subaerial soil under standing water (marine seaID OR a ponded
        # continental lake). Extends the former marine-only mask to lakes for a
        # coherent subaerial gate — the rainfall-scaled production term would
        # otherwise leave a spurious cover on submerged nodes.
        nHsoil[self._subaqueousMask(self.hOldArray)] = 0.0
        nHsoil[nHsoil < BEDROCK_EXPOSED] = 0.
        # Limit soil thickness
        nHsoil[nHsoil > self.soil_transition] = self.soil_transition
        # Ice-covered land: freeze the regolith inert (preserve the prior column,
        # no production). Applied LAST so the preserved value is not re-clipped.
        ice = self._iceFrozenMask(self.hOldArray)
        nHsoil[ice] = self.Lsoil.getArray()[ice]
        self.Lsoil.setArray(nHsoil)
        self.localToGlobal(self.Lsoil, self.Gsoil)

        safe_garbage_cleanup()

        return

    def _getEroDepRateSoil(self):
        """
        This function computes erosion deposition rates in metres per year and associated soil evolution. This is done on the filled elevation.

        The approach is based on **BasicHySa** governing equations from Terrainbento (as described in Appendix B20 from `Barnhart et al. (2019) <https://gmd.copernicus.org/articles/12/1267/2019/gmd-12-1267-2019.pdf>`_).

        .. note::

           The approach uses a continuous layer of soil-alluvium, which influences both hillslope and river-induced erosion. It relies on the SPACE algorithm of `Shobe et al. (2017) <https://gmd.copernicus.org/articles/10/4577/2017/>`_.
        """

        t0 = process_time()

        # Build the SPL erosion arrays. Snapshot the flexure load reference only
        # at the start of a flexure interval so the load accumulates across
        # skipped steps (flex_interval).
        if self.flexOn and self.flexCount % self.flex_interval == 0:
            self.hLocal.copy(result=self.hOldFlex)

        self._solveSoil()

        # Update erosion/deposition rate (thickness convention: positive
        # for deposition, negative for incision; same sign as cumED and
        # the on-disk EDrate field). See SPL.py for the convention note.
        E = self.tmp.getArray().copy()
        E = np.divide(E, self.dt)
        self.Eb.setArray(E)
        self.dm.globalToLocal(self.Eb, self.EbLocal)
        E = self.EbLocal.getArray().copy()
        if self.flatModel:
            E[self.outletIDs] = 0.0
        E[self.lsink] = 0.0
        self.EbLocal.setArray(E)
        self.localToGlobal(self.EbLocal, self.Eb)

        if MPIrank == 0 and self.verbose:
            print(
                "Finalise erosion deposition rates (%0.02f seconds)" % (process_time() - t0),
                flush=True,
            )

        return

    def _subaqueousMask(self, hl):
        """
        Boolean mask (``lpoints``) of **subaqueous** nodes — under standing water —
        where subaerial soil is suppressed. ``self.Lsoil`` is a *subaerial* regolith
        cover, so it is held at 0 on this mask; sediment deposited under water is
        tracked by the stratigraphy, not as soil.

        Two contributions:

        - **marine** — ``self.seaID`` (filled level at/below sea level);
        - **ponded continental lake** — a depression node (``pitIDs > -1``) whose
          fill/spill level sits more than ``FILL_LEVEL_TOL`` above the bed
          (``lFill > hl + FILL_LEVEL_TOL``), i.e. its accommodation is still
          water-filled (a lake fills to its spillover before emerging; see
          ``DESIGN_SOIL_REGOLITH.md`` §3). A node within that distance of its
          fill level is AT it, not under water: the fill leaves 1-ulp noise
          between ``lFill`` and the elevation that depends on the partition,
          and the strict ``lFill > hl`` removed the whole soil of such a node
          on some rank counts and not others (8 nodes, 7 cm of creep at the
          next step on a soil fixture at np=3; 2026-11-30). Same tolerance and
          sense as ``gwplex._underLake``.

        Purely local (per-node) — no collective. Falls back to a marine-only mask
        if the pit fields are not yet populated (bare ``STRAMesh.__new__`` stubs).
        """
        sub = np.zeros(self.lpoints, dtype=bool)
        sub[self.seaID] = True
        pitIDs = getattr(self, "pitIDs", None)
        lFill = getattr(self, "lFill", None)
        if pitIDs is not None and lFill is not None:
            sub |= (pitIDs > -1) & (lFill > hl + FILL_LEVEL_TOL)
        return sub

    def _iceFrozenMask(self, hl):
        """
        Boolean mask (``lpoints``) of ice-covered LAND where soil is held **frozen
        inert** — the pre-existing regolith is *preserved* (not zeroed) and no new
        pedogenic soil is produced, since subaerial weathering does not operate
        beneath ice (frozen, insulated from the atmosphere, no biota / rain
        infiltration). This differs from the subaqueous case (marine / ponded lake),
        where soil is held at 0: ice can preserve a buried regolith for a long time,
        so glaciation freezes the soil column rather than removing it. Glacial
        erosion / till are handled separately by the ice model.

        Ice-covered ⇔ ``iceOn`` and ``iceHL > ICE_COVER_MIN``, restricted to LAND
        (subaqueous cells are excluded — an ice shelf over sea/lake stays a
        subaqueous, soil-free cell). Purely local; empty when ice is off.
        """
        ice = np.zeros(self.lpoints, dtype=bool)
        if not getattr(self, "iceOn", False):
            return ice
        iceHL = getattr(self, "iceHL", None)
        if iceHL is None:
            return ice
        ice = iceHL.getArray() > ICE_COVER_MIN
        ice &= ~self._subaqueousMask(hl)          # subaqueous (zero) wins over ice
        return ice

    def updateSoilThickness(self, deposition=True):
        """
        Updates soil thickness through time from the increment in ``self.tmp``.

        ``Lsoil`` is a **subaerial** regolith cover, so the increment is not
        retained at subaqueous nodes (marine or ponded lake) — see
        ``_subaqueousMask`` — and is frozen under ice (``_iceFrozenMask``). These
        gates run in every mode, so callers invoke this unconditionally.

        ``deposition`` distinguishes the two kinds of increment:

        - **deposition=True** (lake/pit, marine): in **regolith mode** the deposit
          is stratigraphy, not soil, so the increment is **skipped** (the gates
          still run — a cell newly ponded by this step's deposition is re-zeroed
          consistently with lumped mode). In lumped mode it is added.
        - **deposition=False** (soil creep / hillslope transport): always added —
          creep moves the weathering regolith itself, in both modes.
        """

        self.dm.globalToLocal(self.tmp, self.tmpL)
        prevL = self.Lsoil.getArray().copy()
        if deposition and getattr(self, "regolithSoil", False):
            nHsoil = prevL.copy()                       # regolith: deposit is strata, not soil
        else:
            nHsoil = prevL + self.tmpL.getArray()

        hl = self.hLocal.getArray()
        # No subaerial soil under standing water (marine or ponded lake).
        nHsoil[self._subaqueousMask(hl)] = 0.0

        # Limit soil thickness
        nHsoil[nHsoil < 0.] = 0.
        nHsoil[nHsoil > self.soil_transition] = self.soil_transition

        # Ice-covered land: freeze the regolith inert (no deposition-into-soil
        # increment under ice — glacial till is tracked by the stratigraphy).
        ice = self._iceFrozenMask(hl)
        nHsoil[ice] = prevL[ice]

        self.Lsoil.setArray(nHsoil)
        self.localToGlobal(self.Lsoil, self.Gsoil)

        return

    def erodepSPLsoil(self):
        """
        Modified **stream power law** model used to represent erosion by rivers also taking into account the role played by sediments in modulating erosion and deposition rate, considering **non-linear slope dependency** and accounting for soil production.

        It calls the private function `_getEroDepRateSoil` described above. Once erosion/deposition rates have been calculated, the function computes local thicknesses and soil evolution for the considered time step and update local elevation and cumulative erosion, deposition values.
        """

        t0 = process_time()

        # Computes the erosion deposition rates based on flow accumulation
        self.Eb.set(0.0)
        self.hGlobal.copy(result=self.hOld)
        self.dm.globalToLocal(self.hOld, self.hOldLocal)
        self._getEroDepRateSoil()
        self._glacialAbrasion()

        # Get erosion / deposition thicknesses (Eb is in thickness rate
        # convention: positive deposition, negative incision). See SPL.py.
        Eb = self.Eb.getArray().copy()
        self.tmp.setArray(Eb * self.dt)
        self.cumED.axpy(1.0, self.tmp)
        self.dm.globalToLocal(self.cumED, self.cumEDLocal)
        self.hGlobal.axpy(1.0, self.tmp)
        self.dm.globalToLocal(self.hGlobal, self.hLocal)
        self.tmp1.pointwiseMult(self.tmp, self.areaGlobal)

        # Update stratigraphic layers
        if self.stratNb > 0:
            self.erodeStrat()
            self.deposeStrat()
            # Route only the NET eroded sediment (gross erosion minus what was
            # just deposited in place); see STRAMesh._netRoutedSource.
            self._netRoutedSource()

        # Update erosion/deposition rates
        self.dm.globalToLocal(self.tmp, self.tmpL)
        add_rate = self.tmpL.getArray() / self.dt
        self.EbLocal.setArray(add_rate)

        # Destroy flow matrices (with `domain: reuseflow` the sediment
        # routing still needs fMati: `_getSedFlux` destroys it)
        if self.nodep or not getattr(self, "reuseFlow", False):
            self.fMati.destroy()
        self.fMat.destroy()

        if MPIrank == 0 and self.verbose:
            print(
                "Get Erosion Deposition values (%0.02f seconds)" % (process_time() - t0),
                flush=True,
            )

        if self.memclear:
            del Eb
            gc.collect()

        return

    def _evalFunctionSoil(self, ts, t, x, xdot, f):
        """
        The non-linear system for soil diffusion is solved iteratively using PETSc time stepping and SNES solution and is based on Rosenbrock W-scheme (``rosw``).

        Here again, we evaluate the residual function on a DMPlex for an implicit time-stepping method.

        Parameters:
        -----------
        ts : PETSc.TS: The time-stepper object.
        t : float: The current time.
        x : PETSc.Vec: The current solution vector (h^{n+1}) at the new time step.
        xdot : PETSc.Vec: The time derivative approximation (h^{n+1} - h^n) / dt.
        f : PETSc.Vec: The residual vector to be filled.
        """

        self.dm.globalToLocal(x, self.hl)
        with self.hl as hl, self.lHbed as zb, xdot as hdot:
            dh = hl - zb
            dh[dh < 0.1] = 0.0
            Cd = self.minDiff + np.multiply(self.Cd, (1.0 - np.exp(-dh / self.H0)))
            nlvec = fctcoeff(hl, Cd)
            if self._soilChan is not None:
                nlvec[self._soilChan] = 0.0      # channel cells held fixed
            f.setArray(hdot + nlvec[self.glIDs])

        return

    def _evalJacobianSoil(self, ts, t, x, xdot, a, A, B):
        """
        The non-linear system for soil diffusion is solved iteratively using PETSc time stepping and SNES solution and is based on Rosenbrock W-scheme (``rosw``).

        Here, we define the Jacobian matrix A and the preconditioner matrix B on a DMPlex.

        Parameters:
        -----------
        ts : PETSc.TS: The time-stepper object.
        t : float: The current time.
        x : PETSc.Vec: The current solution vector (h^{n+1}) at the new time step.
        xdot : PETSc.Vec: The time derivative approximation (h^{n+1} - h^n) / dt.
        a : float:  The shift factor for implicit methods.
        A : PETSc.Mat: The Jacobian matrix to be filled.
        B : PETSc.Mat: The preconditioner matrix to be filled.
        """

        self.dm.globalToLocal(x, self.hl)

        with self.hl as hl, self.lHbed as zb:
            dh = hl - zb
            dh[dh < 0.1] = 0.0
            Cd = self.minDiff + np.multiply(self.Cd, (1.0 - np.exp(-dh / self.H0)))

            # Coefficient derivatives
            Cp = np.multiply(self.Cd, np.exp(-dh / self.H0) / self.H0)
            nlC = jacobiancoeff(hl, Cd, Cp)

            # Assemble ONLY the rows this rank OWNS (self.glIDs). Looping over
            # all self.lpoints rows would also set the GHOST rows, whose stencil
            # is computed here from an INCOMPLETE neighbour set (the ghost's full
            # neighbourhood is not all present on this rank). Those off-process
            # ghost-row values collide under INSERT_VALUES with the owning rank's
            # correct values, leaving the boundary rows of the Jacobian
            # partition-dependent -- which drove an isolated elevation spike at
            # sub-domain boundaries (np=1 clean, np>1 spiked). Owned-row-only
            # assembly (mirroring _evalJacobianMardDiff) makes the matrix
            # partition-invariant. The diagonal column for owned row r is r
            # itself; its off-diagonal columns are r's FV neighbours.
            ngb_cols = self.FVmesh_ngbID[self.glIDs, :]
            cols_2d = np.column_stack([self.glIDs[:, None], ngb_cols]).astype(
                petsc4py.PETSc.IntType
            )
            vals_2d = np.column_stack(
                [(a + nlC[self.glIDs, 0])[:, None], nlC[self.glIDs, 1:]]
            )
            if self._soilChan is not None:
                ch = self._soilChan[self.glIDs]
                vals_2d[ch, 0] = a
                vals_2d[ch, 1:] = 0.0
            # One local-CSR block for the owned rows (ghost rows left empty),
            # the missing neighbours (-1) dropped as setValuesLocal drops
            # them: the same entries as the former row-by-row loop, which cost
            # seconds a call in Python on large partitions.
            keep = cols_2d >= 0
            counts = np.zeros(self.lpoints, dtype=petsc4py.PETSc.IntType)
            counts[self.glIDs] = keep.sum(axis=1)
            order = np.argsort(self.glIDs, kind="stable")
            indptr = np.zeros(self.lpoints + 1, dtype=petsc4py.PETSc.IntType)
            np.cumsum(counts, out=indptr[1:])
            idx = cols_2d[order][keep[order]].astype(petsc4py.PETSc.IntType)
            val = vals_2d[order][keep[order]]
            B.setValuesLocalCSR(indptr, idx, val)
            B.assemble()

            if A != B:
                A.assemble()

        return True

    def _evalSolutionSoil(self, t, x):
        """
        Evaluate the initial solution of the SNES system.
        """

        assert t == 0.0, "only for t=0.0"
        x.setArray(self.h.getArray())

        return

    def _soilChannelSupply(self, x):
        """
        `diffusion: channelQ` with the soil model: hand the soil the creep
        delivered to the fixed channel cells to the river load.

        The creep is integrated by an adaptive TS, so the time-integrated flux
        into each channel cell is not available, but the total is exact: the
        channel rows did not change, so the volume lost by the non-channel
        cells is what flowed into the channels. It is shared among the channel
        cells in proportion to the inflow each receives in the final state
        (``-fctcoeff`` at ``x``). A channel cell with a net outflow there
        keeps that loss (taken from its elevation) and the gains are scaled so
        that gains minus losses equal the total; when the final state gives no
        usable split, the total is shared by cell area. The supply is bulk
        soil, routed as such (deposit-equivalent ratio one), with the fine
        fraction of the donors' surface composition (dual lithology) and the
        channel cell's own source class (provenance).

        Collective (reductions, halo syncs); called on every rank whenever the
        option is on. Modifies ``x`` at the owned channel cells. Scratch:
        ``self.tmpL``, ``self.tmp1`` and ``self.hl``.
        """
        comm = MPI.COMM_WORLD
        chan = self._soilChan
        own = np.zeros(self.lpoints, dtype=bool)
        own[self.glIDs] = True
        ids = np.where(chan & own)[0]
        area = self.larea[ids]
        # elevation before (self.h) and after (x) the creep, with ghosts
        self.dm.globalToLocal(self.h, self.tmpL)
        h0 = self.tmpL.getArray().copy()
        self.dm.globalToLocal(x, self.hl)
        h1 = self.hl.getArray().copy()
        lost = comm.allreduce(
            -float(((h1 - h0) * self.larea)[own & ~chan].sum()), op=MPI.SUM)
        # inflow rate at the final state (fctcoeff = -div(Cd grad h))
        dh = h1 - self.lHbed.getArray()
        dh[dh < 0.1] = 0.0
        Cd = self.minDiff + np.multiply(self.Cd, (1.0 - np.exp(-dh / self.H0)))
        inflow = -fctcoeff(h1, Cd)[ids]
        g = np.maximum(inflow, 0.0) * area * self.dt        # m3 over the step
        lo = np.maximum(-inflow, 0.0) * area * self.dt
        G = comm.allreduce(float(g.sum()), op=MPI.SUM)
        L = comm.allreduce(float(lo.sum()), op=MPI.SUM)
        A = comm.allreduce(float(area.sum()), op=MPI.SUM)
        if G > 0.0 and lost + L >= 0.0:
            lvol = lo
            gvol = g * ((lost + L) / G)
        elif lost < 0.0 and L > 0.0:
            # net flow out of the channels: take it from the cells losing it
            gvol = np.zeros_like(g)
            lvol = lo * min(1.0, -lost / L)
        else:
            gvol = np.zeros_like(g)
            lvol = np.zeros_like(lo)
            if lost > 0.0 and A > 0.0:
                gvol = lost * area / A
        h1[ids] -= lvol / area
        self.hl.setArray(h1)
        self.localToGlobal(self.hl, x)
        self.hillDelivered += float(gvol.sum())
        if self.nodep:
            return
        rate = np.zeros(self.lpoints)
        rate[ids] = gvol / area / self.dt
        self.tmpL.setArray(rate)
        self.localToGlobal(self.tmpL, self.tmp1)
        self._hillDelivG.axpy(1.0, self.tmp1)
        if self._hillDelivFine is not None:
            # donors' surface fine fraction, weighted by their slope into c
            self.tmpL.setArray(1.0 - self._surfaceComposition())
            self.localToGlobal(self.tmpL, self.tmp1)
            self.dm.globalToLocal(self.tmp1, self.tmpL)
            ff = self.tmpL.getArray().copy()
            ngb = self.FVmesh_ngbID[ids, : self.maxnb]
            nb = np.where(ngb >= 0, ngb, ids[:, None])
            w = np.where(ngb >= 0, np.maximum(h1[nb] - h1[ids][:, None], 0.0), 0.0)
            ws = w.sum(axis=1)
            fc = np.divide((w * ff[nb]).sum(axis=1), ws, out=ff[ids].copy(),
                           where=ws > 0.0)
            self._hillDelivFine[ids] += rate[ids] * fc
            if getattr(self, "_hillDelivL", None) is not None:
                # several lithologies: the donors' surface mix in each group
                S = self._litNodeShares(None)
                wn = np.divide(w, ws[:, None], out=np.zeros_like(w), where=ws[:, None] > 0.0)
                sh = self._litMix(wn, ff[nb], S, nb, ids)
                for l in range(self.litNb):
                    g = fc if self.litFine[l] else (1.0 - fc)
                    self._hillDelivL[ids, l] += rate[ids] * g * sh[:, l]
        if self._hillDelivProv is not None:
            self._hillDelivProv[ids, self.source_class[ids]] += rate[ids]
        return

    @staticmethod
    def _soilCreepPC(pc):
        """
        Preconditioner of the stage solves of the adaptive soil creep TS
        (``soil: creepSolver: ts``): hypre BoomerAMG when PETSc has hypre
        (since 2026-11-29), GASM otherwise.

        :arg pc: PETSc PC of the stage KSP
        """
        if petsc4py.PETSc.Sys.hasExternalPackage("hypre"):
            pc.setType("hypre")
            pc.setHYPREType("boomeramg")
        else:
            pc.setType("gasm")

    def _soilCreepSubsteps(self, hl, Cd):
        """
        Number of backward-Euler sub-steps of the Picard soil creep
        (`_soilCreepPicard`) for this step, the larger of two bounds:

        - the surface change: ``ceil(dz / (creepDz * H0))``, ``dz`` the largest
          explicit elevation change over the step, ``|L(Cd) h| * dt`` at the
          step-start state, ``H0`` the soil decay depth. The diffusivity
          depends on the soil thickness, so a sub-step that moves the surface
          by a good part of ``H0`` lags it badly: on the soil_generation
          example (5 kyr steps, 9 m of creep where 0.5 m of soil is
          produced) one sub-step was 35 % rms off the creep of a tight
          reference, 55 sub-steps 1 %, as the adaptive TS.
        - the diffusion number: ``ceil(D / creepDiff)``, ``D = (max Cd +
          minDiff) * dt * max_i sum_j W_ij`` (``W`` the finite-volume face
          weights).

        At least 1 and at most ``creepSub``. The maxima are reduced over the
        ranks (collective), so every rank takes the same count.

        :arg hl: local surface at the start of the step (lpoints)
        :arg Cd: local creep diffusivity at that state (lpoints)
        :return: number of sub-steps
        """
        nmax = max(1, int(getattr(self, "creepSub", 200)))
        own = self.inIDs == 1
        if self._soilChan is not None:
            own = own & ~self._soilChan
        if self._fvFaceW is None:
            g = jacobiancoeff(self.hLocal.getArray(), np.ones(self.lpoints),
                              np.zeros(self.lpoints))
            self._fvFaceW = -g[:, 1 : 1 + self.FVmesh_ngbID.shape[1]]
        W = self._fvFaceW
        S = np.where((W > 0.0) & (self.FVmesh_ngbID >= 0), W, 0.0).sum(axis=1)
        dz = np.abs(fctcoeff(hl, Cd)) * self.dt
        loc = np.zeros(3)
        if own.any():
            loc[:] = (float(S[own].max()), float(np.max(self.Cd[own])),
                      float(dz[own].max()))
        MPI.COMM_WORLD.Allreduce(MPI.IN_PLACE, loc, op=MPI.MAX)
        n = 1
        cdiff = float(getattr(self, "creepDiff", 0.25) or 0.0)
        if cdiff > 0.0:
            D = (loc[1] + self.minDiff) * loc[0] * self.dt
            n = max(n, int(np.ceil(D / cdiff)))
        cdz = float(getattr(self, "creepDz", 0.2) or 0.0)
        if cdz > 0.0 and self.H0 > 0.0:
            n = max(n, int(np.ceil(loc[2] / (cdz * self.H0))))
        return int(min(nmax, n))

    def _soilCreepPicard(self, x):
        r"""
        Soil creep over the step by lagged-diffusivity (Picard) backward Euler,
        the default creep integrator since 2026-11-29 (``soil: creepSolver:
        picard``) and the fallback of the adaptive TS (``creepSolver: ts``).

        The step is split into `_soilCreepSubsteps` sub-steps; in each, the
        diffusivity :math:`C_d(h_s) = minDiff + C_d (1 - e^{-h_s/H_0})` is
        frozen at the current iterate and the linear system
        :math:`(I + \Delta t_{sub} L(C_d)) h^{k+1} = h^{start}` is solved
        ``creepIts`` times (1 by default: the first-order time error dominates and more iterations do not reduce it), ``L`` being the finite-volume operator of the TS
        residual (``jacobiancoeff`` with no derivative term: the same face
        diffusivities as ``fctcoeff``). Channel cells (``channelQ``) are
        identity rows. Each system is solved matrix-free by Jacobi sweeps with
        an error bound (`_diffuseJacobi`) when diagonally dominant enough,
        else by the cached KSP ``_ksp_soilpic`` (Richardson + ``bjacobi``,
        ``soilpicard_``). No line search and no adaptive rejection: the TS
        and its Newton-based fallback failed every step of the 10 km global
        soil runs at 48 to 192 ranks (2026-11-29).

        Collective. Scratch: ``self.hl``.

        :arg x: global Vec, the state at the start of the step (overwritten by
            the state at its end)
        :return: True, or False if a KSP solve failed (``x`` is then the
            step-start state)
        """
        zb = self.lHbed.getArray().copy()

        def diffusivity(hl):
            dh = hl - zb
            dh[dh < 0.1] = 0.0
            return self.minDiff + np.multiply(self.Cd, (1.0 - np.exp(-dh / self.H0)))

        self.dm.globalToLocal(x, self.hl)
        h0 = self.hl.getArray().copy()
        nsub = self._soilCreepSubsteps(h0, diffusivity(h0))
        npic = max(1, int(getattr(self, "creepIts", 1)))
        dt_sub = self.dt / nsub
        self._soilCreepNsub = nsub
        if self._soilPicB is None:
            self._soilPicB = x.duplicate()
            self._soilPicX0 = x.duplicate()
        b = self._soilPicB
        x.copy(result=self._soilPicX0)
        K = self.FVmesh_ngbID.shape[1]
        noface = self.FVmesh_ngbID < 0
        zero = np.zeros(self.lpoints)
        ch = self._soilChan
        for _ in range(nsub):
            x.copy(result=b)
            for _ in range(npic):
                self.dm.globalToLocal(x, self.hl)
                hl = self.hl.getArray().copy()
                Cd = diffusivity(hl)
                coeffs = dt_sub * jacobiancoeff(hl, Cd, zero)[:, : 1 + K]
                coeffs[:, 1:][noface] = 0.0
                coeffs[:, 0] += 1.0
                if ch is not None:
                    coeffs[ch, :] = 0.0
                    coeffs[ch, 0] = 1.0
                if self._diffuseJacobi(coeffs, b, x, self.hl):
                    continue
                if self._ksp_soilpic is None:
                    self._ksp_soilpic = self._makeDiffusionKSP("soilpicard_")
                M = self._assembleDiffMatCSR(coeffs)
                self._ksp_soilpic.setOperators(M, M)
                self._ksp_soilpic.solve(b, x)
                M.destroy()
                r = self._ksp_soilpic.getConvergedReason()
                if r < 0:
                    self._soilPicX0.copy(result=x)
                    diag = self._soilCreepDiagnostics(x)
                    diag["ksp_reason"] = int(r)
                    diag["ksp_its"] = int(self._ksp_soilpic.getIterationNumber())
                    _rs.record(self, "soil_creep_failed", **diag)
                    if MPIrank == 0:
                        print("[soil] Picard creep solve failed (KSP reason %d): no "
                              "creep this step. State: %s" % (r, diag), flush=True)
                    return False
        return True

    @staticmethod
    def _tsSolverState(ts):
        """
        Last convergence reasons and iteration counts of a TS's SNES and KSP
        (the same on every rank), to tell which solve made the TS fail.

        :arg ts: PETSc TS
        :return: dict
        """
        snes = ts.getSNES()
        ksp = snes.getKSP()
        return {"ts_rejected": int(ts.getStepRejections()),
                "ts_snes_failures": int(ts.getSNESFailures()),
                "snes_reason": int(snes.getConvergedReason()),
                "snes_its": int(snes.getIterationNumber()),
                "ksp_reason": int(ksp.getConvergedReason()),
                "ksp_its": int(ksp.getIterationNumber()),
                "ksp_total_its": int(ts.getKSPIterations())}

    def _soilCreepDiagnostics(self, x):
        """
        Collective diagnostics of the soil creep state, printed when both creep
        integrators fail: non-finite counts and ranges of the elevation, soil
        thickness, bedrock surface and diffusivity, and the residual 2-norm and
        max-norm at ``x``.

        :arg x: global Vec, the state to check
        :return: dict of global values (identical on every rank)
        """
        own = self.glIDs
        h = self.hLocal.getArray()[own]
        hs = self.Lsoil.getArray()[own]
        zb = self.lHbed.getArray()[own]
        cd = np.asarray(self.Cd)[own]
        loc = np.array([np.sum(~np.isfinite(h)), np.sum(~np.isfinite(hs)),
                        np.sum(~np.isfinite(zb)), np.sum(~np.isfinite(cd))],
                       dtype=np.float64)
        MPI.COMM_WORLD.Allreduce(MPI.IN_PLACE, loc, op=MPI.SUM)

        def rng(a):
            a = a[np.isfinite(a)]
            lo = np.array([a.min() if a.size else np.inf])
            hi = np.array([a.max() if a.size else -np.inf])
            MPI.COMM_WORLD.Allreduce(MPI.IN_PLACE, lo, op=MPI.MIN)
            MPI.COMM_WORLD.Allreduce(MPI.IN_PLACE, hi, op=MPI.MAX)
            return float(lo[0]), float(hi[0])

        f = x.duplicate()
        z = x.duplicate()
        z.set(0.0)
        self._evalFunctionSoil(None, 0.0, x, z, f)
        fn = f.norm()
        fi = f.norm(petsc4py.PETSc.NormType.INFINITY)
        f.destroy()
        z.destroy()
        return {"nonfinite_elev": int(loc[0]), "nonfinite_soil": int(loc[1]),
                "nonfinite_bedrock": int(loc[2]), "nonfinite_Cd": int(loc[3]),
                "soil_range": rng(hs), "elev_range": rng(h), "Cd_range": rng(cd),
                "residual_norm": float(fn), "residual_max": float(fi)}

    def _soilCreepTS(self):
        """
        The adaptive Rosenbrock TS of the soil creep (``soil: creepSolver:
        ts``, the default until 2026-11-29), created on first use and cached
        (``_ts_soil``): residual `_evalFunctionSoil`, Jacobian
        `_evalJacobianSoil`, each stage solved by GMRES with `_soilCreepPC`.

        :return: the PETSc TS
        """
        if self._ts_soil is None:
            ts = petsc4py.PETSc.TS().create(comm=petsc4py.PETSc.COMM_WORLD)
            # arkimex: IMEX Runge-Kutta schemes | rosw: Rosenbrock W-schemes
            ts.setType("rosw")
            ts.setIFunction(self._evalFunctionSoil, self.tmp1)
            ts.setIJacobian(self._evalJacobianSoil, self._dmMat())
            ts.setExactFinalTime(petsc4py.PETSc.TS.ExactFinalTime.MATCHSTEP)
            # Allow an unlimited number of failures (step rejected and retried)
            ts.setMaxSNESFailures(-1)
            # A failed solve returns a negative converged reason instead of
            # raising, so diffuseSoil can fall back to the Picard creep.
            ts.setErrorIfStepFails(False)
            # SNES nonlinear solver
            snes = ts.getSNES()
            snes.setTolerances(max_it=10)
            # KSP linear solver. rosw is a linearly-implicit Rosenbrock-W
            # method: each stage is ONE linear solve with no Newton correction,
            # so the stage system must actually be solved. It was `preonly` +
            # gasm (one preconditioner application per stage), the inexact,
            # partition-dependent setup fixed for the marine TS in 2026-10:
            # 0.2 m between np=1 and np=3 on a small soil valley. Krylov-
            # converge it instead, same GASM preconditioner (2026-11).
            ksp = snes.getKSP()
            ksp.setType("gmres")
            ksp.setTolerances(rtol=1.0e-8, atol=1.0e-10, max_it=1000)
            self._soilCreepPC(ksp.getPC())
            ts.setFromOptions()
            self._ts_soil = ts
        return self._ts_soil

    def diffuseSoil(self):
        r"""
        Soil creep over the step: the non-linear diffusion

        .. math::
          \frac{\partial h}{\partial t}= \nabla \cdot \left( C_d (1 - e^{-h_s/H_0}) \nabla h \right)

        of the surface :math:`h`, :math:`h_s` the soil thickness. Integrated
        by lagged-diffusivity backward Euler (`_soilCreepPicard`, ``soil:
        creepSolver: picard``, the default since 2026-11-29) or by the
        adaptive Rosenbrock TS (`_soilCreepTS`, ``creepSolver: ts``, with
        `_evalFunctionSoil` and `_evalJacobianSoil`), which switches to the
        Picard creep for the rest of the run if it gives up.
        """

        t0 = process_time()

        # Get diffusion soil coefficient
        self.Cd = np.full(self.lpoints, self.Cda, dtype=np.float64)
        self.Cd[self.seaID] = self.Cdm
        # Dual-lithology (Phase 7): scale soil diffusivity by the surface
        # composition so fine-rich soil diffuses faster (neutral when single-
        # fraction / no contrast).
        if self.stratLith:
            self.Cd = self.Cd * self._surfaceLithoD()

        # Remove the soil thickness from the elevation
        self.hLocal.copy(result=self.hl)
        self.localToGlobal(self.hl, self.h)
        self.gHbed.waxpy(-1.0, self.Gsoil, self.hGlobal)
        self.lHbed.waxpy(-1.0, self.Lsoil, self.hLocal)

        if self._ts_soil_x is None:
            self._ts_soil_x = self.tmp1.duplicate()
        x = self._ts_soil_x
        self._evalSolutionSoil(0.0, x)
        # Channel cells (`diffusion: channelQ`) are held fixed in the creep;
        # what the hillslopes deliver to them joins the river load.
        self._soilChan = self._channelMask()

        if getattr(self, "creepSolver", "picard") == "ts" and not self._soilCreepFallback:
            ts = self._soilCreepTS()
            # Soil thicknesses are meters; mm-level absolute tolerance is plenty.
            # rtol = 0: the TS state is the absolute surface, so a relative
            # tolerance scaled the allowed error with the elevation (0.2 m on a
            # 200 m surface); against a tight reference the elevation error was
            # 0.30 m max / 4.4 cm mean with rtol = 1e-3 and is 0.10 m / 3.5 mm
            # with rtol = 0, for ~15 % more time (2026-11).
            ts.setTolerances(atol=1e-3, rtol=0.0)
            ts.setTime(0.0)
            # Reset the step COUNTER (setTime only resets the clock): the cached
            # TS keeps getStepNumber() across calls, and setMaxSteps below would
            # become a cumulative cap that leaves the soil un-diffused.
            ts.setStepNumber(0)
            ts.setTimeStep(self.dt / 100.0)
            ts.setMaxTime(self.dt)
            ts.setMaxSteps(self.tsStep)
            ts.solve(x)
            # The adaptive TS can give up (DIVERGED_STEP_REJECTED): on the
            # 5.9M-node sphere of the scaling campaign it did so in the third
            # step (2026-11-29). The step is then redone from its start by the
            # Picard creep, and every later step too (sticky): the converged
            # reason is global, so every rank takes the same branch.
            if ts.getConvergedReason() < 0:
                st = self._tsSolverState(ts)
                _rs.record(self, "soil_creep_fallback",
                           reason=int(ts.getConvergedReason()), **st)
                if MPIrank == 0:
                    print("[soil] adaptive TS creep failed (reason %d after %d "
                          "rejected steps); Picard creep for the rest of the run. "
                          "Solvers at the failure: %s"
                          % (ts.getConvergedReason(), ts.getStepRejections(), st),
                          flush=True)
                self._soilCreepFallback = True
                self._evalSolutionSoil(0.0, x)
                self._soilCreepPicard(x)
            elif MPIrank == 0 and self.verbose:
                print("Soil creep TS: steps %d (%d rejected, %d SNES fails), "
                      "nonlinear its %d, linear its %d"
                      % (ts.getStepNumber(), ts.getStepRejections(),
                         ts.getSNESFailures(), ts.getSNESIterations(),
                         ts.getKSPIterations()), flush=True)
        else:
            self._soilCreepPicard(x)
            if MPIrank == 0 and self.verbose:
                print("Soil creep Picard: %d sub-steps" % self._soilCreepNsub,
                      flush=True)
        if self._soilChan is not None:
            self._soilChannelSupply(x)
        if MPIrank == 0 and self.verbose:
            print("Nonlinear soil diffusion solution (%0.02f seconds)"
                  % (process_time() - t0), flush=True)

        # Get diffused sediment thicknesses
        self.dh.waxpy(-1.0, self.hGlobal, x)
        self.dm.globalToLocal(self.dh, self.tmpL)
        chgSoil = self.tmpL.getArray().copy()
        self.tmpL.setArray(chgSoil)
        self.localToGlobal(self.tmpL, self.tmp)

        safe_garbage_cleanup()

        # Update cumulative erosion and deposition as well as elevation
        self.cumED.axpy(1.0, self.tmp)
        self.dm.globalToLocal(self.cumED, self.cumEDLocal)
        self.hGlobal.axpy(1.0, self.tmp)
        self.dm.globalToLocal(self.hGlobal, self.hLocal)

        # Update soil thickness. Soil creep TRANSPORTS the weathering regolith
        # itself (not a deposit), so it is applied in both modes — deposition=False.
        self.updateSoilThickness(deposition=False)

        # Update erosion/deposition rates
        self.dm.globalToLocal(self.tmp, self.tmpL)
        add_rate = self.tmpL.getArray() / self.dt
        self.tmpL.setArray(add_rate)
        self.EbLocal.axpy(1.0, self.tmpL)

        # Update stratigraphic layer parameters
        if self.stratNb > 0:
            # creep deposit composition from the donors' surface material
            # (dual lithology; no erodeStrat on this path)
            self._hillslopeFineFraction(eroded=False)
            self.deposeStrat()

        if MPIrank == 0 and self.verbose:
            print(
                "Diffuse Soil Sediments (%0.02f seconds)"
                % (process_time() - t0),
                flush=True,
            )

        return
