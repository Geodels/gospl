import os
import gc
import sys
import petsc4py

from gospl import PCOMM
from gospl.tools.petscgc import safe_garbage_cleanup
from gospl.tools import runsummary as _rs
import numpy as np
import numpy_indexed as npi

from mpi4py import MPI
from time import process_time

if "READTHEDOCS" not in os.environ:
    from gospl._fortran import local_spl
    from gospl._fortran import local_spl_coeff

MPIrank = PCOMM.Get_rank()


class nlSPL(object):
    """
    The class computes river incision expressed using a **stream power formulation** function of river discharge and slope with non-linear slope dependency.
    If the user has turned-on the sedimentation capability, this class also solves implicitly the **stream power formulation** accounting for a sediment transport/deposition term (`Yuan et al, 2019 <https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2018JF004867>`_).
    """

    def __init__(self, *args, **kwargs):
        """
        Initialisation of `nlSPL` class.
        """

        # SNES controls; normally set from the YAML spl block by the input
        # parser, with robust defaults when nlSPL is built standalone.
        self.snes_rtol = getattr(self, "snes_rtol", 1.0e-6)
        self.snes_atol = getattr(self, "snes_atol", 1.0e-6)
        self.snes_maxit = getattr(self, "snes_maxit", 500)
        self.nlspl_solver = getattr(self, "nlspl_solver", "newton")
        self.nlspl_newton_maxit = getattr(self, "nlspl_newton_maxit", 50)
        self._nlNewtonReason = None
        self.nlspl_pc = getattr(self, "nlspl_pc", "hypre")

        # Cached SNES + helper vectors for the two non-linear solvers; created
        # lazily on first call and reused across timesteps to avoid per-call
        # SNES/KSP/PC create+destroy overhead.
        self._snes_ed = None
        self._snes_ed_f = None
        self._snes_ed_x = None
        # Robustness fallback for the transport-limited solver (created lazily,
        # only used on timesteps where the primary fails to converge).
        self._snes_ed_fb = None
        self._snes_ed_fb_f = None
        self._snes_nl = None
        self._snes_nl_f = None
        self._snes_nl_x = None
        self._snes_nl_J = None

        return

    def _form_residual(self, snes, h, F):
        """
        The nonlinear system (SNES) at each time step is solved iteratively by assessing the residual of the detachment-limited SPL equation.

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
        S[S < 0] = 0.

        # Residuals based on the equation: h(t+dt) - h(t) + dt * K * A^m * S^n = 0
        res = h_array - self.hOldArray + self.Kbr * S**self.spl_n

        # Residual vector
        F.setArray(res[self.glIDs])

        return

    def _form_residual_ed(self, snes, h, F):
        """
        The nonlinear system (SNES) at each time step is solved iteratively by assessing the residual of the SPL equation accounting for erosion and deposition (transport-limited).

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
        self.tmp.waxpy(-1.0, h, self.hOld)
        self.tmp1.pointwiseMult(self.tmp, self.areaGlobal)
        self.tmp1.scale(1. / self.dt)
        self._solve_KSP(True, self.fMati, self.tmp1, self.tmp, dag=True)
        self.dm.globalToLocal(self.tmp, self.tmpL)
        Qt = self.tmpL.getArray()
        self._splQtNeg = Qt < 0.
        Qt[Qt < 0.] = 0.

        # Residuals based on the equation
        # h(t+dt) (1-G) - h(t) (1-G) + dt * K * A^m * S^n - dt * G * Qt / Area = 0
        res = (h_array - self.hOldArray) * (1.0 - self.fDep)
        res += self.Kbr * S**self.spl_n
        res -= self.fDep * self.dt * Qt / self.larea

        # Residual vector
        F.setArray(res[self.glIDs])

        return

    def _monitor(self, snes, its, norm):
        """
        Non-linear SPL solver convergence evaluation.
        """

        if MPIrank == 0 and its % 50 == 0:
            print(f"  ---  Non-linear SPL solver iteration {its}, Residual norm: {norm}", flush=True)

    def _form_jacobian(self, snes, h, J, P):
        """
        For the detachment-limited case, the Jacobian is calculated and provided to the nonlinear system (SNES).

        Parameters:
        -----------
        snes : PETSc.SNES: The snes object.
        h : PETSc.Vec: The current solution vector (h^{n+1}) at the new time step.
        J : PETSc.Mat: The Jacobian matrix to be filled.
        P : PETSc.Mat: The preconditioner matrix to be filled.
        """

        # Current state
        self.dm.globalToLocal(h, self.hl)
        h_array = self.hl.getArray()

        # Compute slope and coefficients
        S, coeffs = local_spl_coeff(self.flowDir, h_array, self.rcvIDi,
                                    self.distRcvi, self.wghtVali)
        derivatives = np.zeros(self.lpoints)
        S[S < 0] = 0.
        coeffs[S == 0, :] = 0.
        ids = np.where(S > 0)[0]
        derivatives[ids] = self.spl_n * self.Kbr * np.power(S[ids], self.spl_n - 1.0)

        # Build Jacobian matrix
        for row in range(self.lpoints):
            P.setValuesLocal(row, row, 1.0 + derivatives[row] * coeffs[row, 0])
            cols = self.rcvIDi[row, :]
            P.setValuesLocal(row, cols, derivatives[row] * coeffs[row, 1:])
        P.assemble()

        if J != P:
            J.assemble()

        return True

    def _edJacobian(self, x):
        """
        Jacobian of the transport-limited non-linear SPL residual
        (`_form_residual_ed`) at the global elevation ``x``, without the
        dependence of the upstream flux ``Qt`` (the coupled solve carries it)
        and of the clip ``Qt >= 0``:

        .. math::

            J_{ii} = (1 - f_{dep}) + K_i\\, n S_i^{n-1} \\sum_k w_k / d_k,
            \\qquad J_{ik} = -K_i\\, n S_i^{n-1} w_k / d_k

        (``K_i`` the dt-scaled ``Kbr``), on the receivers below the node; zero
        where the slope is zero. Only owned rows are set.

        Uses the scratch local Vec ``hl``.

        :arg x: global Vec, current elevation
        :return: assembled PETSc matrix (the caller destroys it); its diagonal
            includes ``fDep``, as the erosion matrix of `SPL._coupledSolve`.
        """
        self.dm.globalToLocal(x, self.hl)
        h = self.hl.getArray()
        S, coeffs = local_spl_coeff(self.flowDir, h, self.rcvIDi,
                                    self.distRcvi, self.wghtVali)
        n = self.spl_n
        dSn = np.zeros_like(S)
        up = S > 0.0
        dSn[up] = n * S[up] ** (n - 1.0)
        g = self.Kbr * dSn
        diag = (1.0 - self.fDep) + g * coeffs[:, 0] + self.fDep
        off = g[:, None] * coeffs[:, 1:]
        return self._receiverMatrix(diag, self.rcvIDi[:, : self.flowDir],
                                    off[:, : self.flowDir], owned_only=True)

    def _build_ed_snes(self, primary=True):
        """
        Construct (and return) the transport-limited SPL SNES and its residual
        vector. Mirrors ``soilSPL._build_soil_snes``: the bare ``ngmres``
        accelerator ignores its KSP/PC and stalls (~200 iterations) on this
        stiff residual, so the primary defaults to a limited-memory quasi-Newton
        solver (``qn``, L-BFGS), with the *complementary* solver (an
        ``ngmres``+``nrichardson`` multigrid-preconditioned accelerator) as the
        robustness fallback when the primary fails to converge.

        :arg primary: select the primary (True) or fallback (False) solver.

        :return: the configured ``(SNES, residual Vec)`` pair.
        """

        opts = petsc4py.PETSc.Options()
        snes = petsc4py.PETSc.SNES().create(comm=PCOMM)
        f = self.hGlobal.duplicate()
        snes.setFunction(self._form_residual_ed, f)
        if self.verbose:
            snes.setMonitor(self._monitor)

        if primary:
            prefix = "nlspled_"
            # with the Newton solve first, the SNES pair is its fallback
            solver = "qn" if self.nlspl_solver == "newton" else self.nlspl_solver
            snes.setTolerances(rtol=self.snes_rtol, atol=self.snes_atol,
                               max_it=self.snes_maxit,
                               stol=0.0)
        else:
            prefix = "nlspledfb_"
            solver = "qn" if self.nlspl_solver == "ngmres" else "ngmres"
            snes.setTolerances(rtol=max(self.snes_rtol * 100.0, 1.0e-4),
                               atol=self.snes_atol,
                               max_it=max(2 * self.snes_maxit, 200),
                               stol=0.0)
        snes.setOptionsPrefix(prefix)

        if solver == "ngmres":
            snes.setType("ngmres")
            # Nonlinear right-preconditioner so the Krylov solve + multigrid PC
            # actually engage (a bare ngmres ignores them).
            npc = snes.getNPC()
            npc.setType("nrichardson")
            npc.setTolerances(max_it=1)
            ksp = npc.getKSP()
            ksp.setType("cg")
            pc = ksp.getPC()
            pc.setType(self.nlspl_pc)
            if self.nlspl_pc == "hypre":
                opts["pc_hypre_type"] = "boomeramg"
                pc.setFromOptions()
            ksp.setTolerances(rtol=1.0e-6)
        else:
            snes.setType("qn")
            opts[prefix + "snes_qn_type"] = "lbfgs"
            opts[prefix + "snes_linesearch_type"] = "cp"

        snes.setFromOptions()
        return snes, f

    def _solveNL_ed(self):
        """
        Solves the non-linear stream power law for the transport limited case. This calls the following *private function*:

        - _form_residual_ed

        .. note::

            PETSc SNES approach is used to solve the nonlinear equation above over the considered time step. In this implementation of the SNES, we do not form the Jacobian and PETSc calculates it based on the residual function. A Nonlinear Generalized Minimum Residual method is used ``ngmres``, a Preconditioned Conjugate Gradient ``cg`` method is defined for the KSP and the preconditioner allows for multi-grid methods based on the HYPRE BoomerAMG approach.
        """

        self.hOldArray = self.hLocal.getArray().copy()

        # Upstream-averaged mean annual precipitation rate based on drainage area
        PA = self.FAL.getArray()

        # Define erosion limiter to prevent formation of flat
        dh = (self.hOldArray[:, None] - self.hOldArray[self.rcvIDi]).max(axis=1)
        elimiter = np.divide(dh, dh + 1.0e-2, out=np.zeros_like(dh),
                             where=dh != 0)

        # Per-node erodibility multiplier from the top of the local
        # stratigraphic column (1.0 = use self.K as-is). Bedrock layers
        # imposed via the initial-strata `stratK` field show up here.
        # Fold in the dual-lithology erodibility blend (1.0 everywhere when
        # single-fraction, so behaviour is unchanged): K_eff = K*surfK*litK.
        surfK = self._surfaceK() * self._surfaceLithoK()

        # Incorporate the effect of local mean annual precipitation rate on erodibility
        if self.sedfacVal is not None:
            self.Kbr = self.K * surfK * self.sedfacVal * (self.rainVal ** self.coeffd)
        else:
            self.Kbr = self.K * surfK * (self.rainVal ** self.coeffd)
        self.Kbr *= self.dt * (PA ** self.spl_m) * elimiter
        self.Kbr[self.seaID] = 0.0

        # Dimensionless depositional coefficient fDep = fDepa*area / PA. Floor
        # the denominator at the cap value (num/0.99) so a denormal-tiny PA — far
        # more likely with evaporation reducing the discharge — does not overflow
        # to inf before the 0.99 cap; bit-identical to dividing then clamping.
        num = self.fDepa * self.larea
        self.fDep = np.divide(
            num, np.maximum(PA, num / 0.99),
            out=np.zeros_like(PA), where=PA != 0,
        )
        self.fDep[self.seaID] = 0.
        self.fDep[self.fDep > 0.99] = 0.99
        if self.flatModel:
            self.fDep[self.outletIDs] = 0.

        if self._snes_ed_x is None:
            self._snes_ed_x = self.hGlobal.duplicate()
        x = self._snes_ed_x

        if self.nlspl_solver == "newton":
            # Newton with the analytic Jacobian (`SPL._newtonSPL`); the SNES
            # pair below only when it does not converge
            r, its = self._newtonSPL(
                x, self.hGlobal, self._form_residual_ed, self._edJacobian,
                lambda: self._splQtNeg, self.snes_rtol, self.snes_atol,
                self.nlspl_newton_maxit, "nlsplnewton_", "nlspl")
            self._nlNewtonReason = r
            if r >= 0 and os.environ.get("GOSPL_NEWTON_COMPARE"):
                # check only: the same system solved by the SNES from the step
                # start, and the largest difference of the two solutions
                if self._snes_ed is None:
                    self._snes_ed, self._snes_ed_f = self._build_ed_snes(primary=True)
                y = x.duplicate()
                self.hGlobal.copy(result=y)
                self._snes_ed.solve(None, y)
                y.axpy(-1.0, x)
                dmax = y.norm(petsc4py.PETSc.NormType.INFINITY)
                y.destroy()
                self._form_residual_ed(None, x, self.tmp)
                self._newtonCompareDiff = max(getattr(self, "_newtonCompareDiff", 0.0), dmax)
                if MPIrank == 0:
                    print("  [nlspl compare] SNES reason %d its %d: max |x_snes - x_newton| = %.3e m"
                          % (self._snes_ed.getConvergedReason(),
                             self._snes_ed.getIterationNumber(), dmax), flush=True)
            if r >= 0:
                _rs.record(self, "nlspl_newton", its=int(its), relaxed=bool(r == 3))
                self.tmp.waxpy(-1.0, self.hOld, x)
                safe_garbage_cleanup()
                return
            _rs.record(self, "nlspl_newton_failed", reason=int(r), its=int(its))
            if MPIrank == 0:
                print("Non-linear SPL (transport): Newton solve did not converge "
                      "(reason %d after %d its); SNES fallback." % (r, its), flush=True)

        if self._snes_ed is None:
            self._snes_ed, self._snes_ed_f = self._build_ed_snes(primary=True)

        snes = self._snes_ed
        self.hGlobal.copy(result=x)
        snes.solve(None, x)
        r = snes.getConvergedReason()

        # Robustness net: on non-convergence, retry from the same initial guess
        # with the complementary solver (only runs on timesteps where the
        # primary failed). Mirrors soilSPL._solveSoil.
        if r < 0:
            if self._snes_ed_fb is None:
                self._snes_ed_fb, self._snes_ed_fb_f = self._build_ed_snes(
                    primary=False
                )
            fb = self._snes_ed_fb
            r0, it0 = r, snes.getIterationNumber()
            self.hGlobal.copy(result=x)
            fb.solve(None, x)
            r = fb.getConvergedReason()
            _rs.record(self, "nlspl_snes_fallback", primary_reason=int(r0),
                       primary_its=int(it0), reason=int(r),
                       its=int(fb.getIterationNumber()))
            if MPIrank == 0:
                if r >= 0:
                    print(
                        "Non-linear SPL (transport): primary stalled (reason %d "
                        "after %d its); fallback converged (reason %d, %d its)."
                        % (r0, it0, r, fb.getIterationNumber()),
                        flush=True,
                    )
                else:
                    print(
                        "Non-linear SPL SNES (transport) failed to converge: "
                        "primary (reason %d) and fallback (reason %d) both "
                        "diverged; continuing with the best iterate." % (r0, r),
                        flush=True,
                    )

        # Get eroded sediment thicknesses
        self.tmp.waxpy(-1.0, self.hOld, x)
        safe_garbage_cleanup()

        return

    def _solveNL(self):
        """
        Solves the non-linear stream power law for the detachment limited case. This calls the following *private functions*:

        - _form_residual
        - _form_jacobian

        .. note::

            PETSc SNES approach is used to solve the nonlinear equation above over the considered time step. In this implementation of the SNES, we provide the Jacobian. A Nonlinear Generalized Minimum Residual method is used ``nrichardson``, a Generalized Minimum Residual method is used ``gmres`` for the KSP and the preconditioner allows for multi-grid methods based on the HYPRE BoomerAMG approach.
        """

        self.hOldArray = self.hLocal.getArray().copy()

        # Upstream-averaged mean annual precipitation rate based on drainage area
        PA = self.FAL.getArray()

        # Define erosion limiter to prevent formation of flat
        dh = (self.hOldArray[:, None] - self.hOldArray[self.rcvIDi]).max(axis=1)
        elimiter = np.divide(dh, dh + 1.0e-2, out=np.zeros_like(dh),
                             where=dh != 0)

        # Per-node erodibility multiplier from the top of the local
        # stratigraphic column (1.0 = use self.K as-is).
        # Fold in the dual-lithology erodibility blend (1.0 everywhere when
        # single-fraction, so behaviour is unchanged): K_eff = K*surfK*litK.
        surfK = self._surfaceK() * self._surfaceLithoK()

        # Incorporate the effect of local mean annual precipitation rate on erodibility
        if self.sedfacVal is not None:
            self.Kbr = self.K * surfK * self.sedfacVal * (self.rainVal ** self.coeffd)
        else:
            self.Kbr = self.K * surfK * (self.rainVal ** self.coeffd)
        self.Kbr *= self.dt * (PA ** self.spl_m) * elimiter
        self.Kbr[self.seaID] = 0.0

        if self._snes_nl is None:
            snes = petsc4py.PETSc.SNES().create(comm=PCOMM)
            snes.setTolerances(rtol=self.snes_rtol, atol=self.snes_atol,
                               max_it=self.snes_maxit,
                               stol=0.0)
            if self.verbose:
                snes.setMonitor(self._monitor)
            self._snes_nl_f = self.hGlobal.duplicate()
            snes.setFunction(self._form_residual, self._snes_nl_f)
            self._snes_nl_J = self.dm.createMatrix()
            self._snes_nl_J.setOption(self._snes_nl_J.Option.NEW_NONZERO_LOCATIONS, True)
            snes.setJacobian(self._form_jacobian, self._snes_nl_J)
            snes.setType('nrichardson')
            ksp = snes.getKSP()
            ksp.setType("gmres")
            pc = ksp.getPC()
            pc.setType("hypre")  # hypre or gamg
            petsc_options = petsc4py.PETSc.Options()
            petsc_options['pc_hypre_type'] = 'boomeramg'
            ksp.getPC().setFromOptions()
            ksp.setTolerances(rtol=1.0e-6)
            self._snes_nl_x = self.hGlobal.duplicate()
            self._snes_nl = snes

        snes = self._snes_nl
        x = self._snes_nl_x
        self.hGlobal.copy(result=x)
        snes.solve(None, x)
        r = snes.getConvergedReason()
        if r < 0:
            _rs.record(self, "nlspl_snes_failed", reason=int(r),
                       its=int(snes.getIterationNumber()))
        if r < 0 and MPIrank == 0:
            print(
                "Non-linear SPL SNES failed to converge after %d iterations (reason %d)"
                % (snes.getIterationNumber(), r),
                flush=True,
            )

        # Get eroded sediment thicknesses
        self.tmp.waxpy(-1.0, self.hOld, x)
        safe_garbage_cleanup()

        return

    def _getEroDepRateNL(self):
        r"""
        This function computes erosion deposition rates in metres per year. This is done on the filled elevation. We use the filled-limited elevation to ensure that erosion/deposition is not going to be underestimated by small depressions which are likely to be filled (either by sediments or water) during a single time step.

        The simplest law to simulate fluvial incision is based on the detachment-limited stream power law, in which erosion rate  depends on drainage area :math:`A`, net precipitation :math:`P` and local slope :math:`S` and takes the form:

        .. math::

          E = − \kappa P^d (PA)^m S^n

        :math:`\kappa` is a dimensional coefficient describing the erodibility of the channel bed as a function of rock strength, bed roughness and climate, :math:`d`, :math:`m` and :math:`n` are dimensionless positive constants.

        A similar approach is used to compute ice induced erosion where the ice flow accumulation is defined based on downstream nodes and is smoothed to better represent the erosion induced by glaciers. The ice-induced erosion uses the stream power law equation with a eordibility coefficient which is user defined. Under glacier terminus point, melted glacier flow is added to river flow accumulation likewise is the glacier-induced transported sediment flux.

        Default formulation assumes :math:`d = 0`, :math:`m = 0.5` and :math:`n = 1`. The precipitation exponent :math:`d` allows for representation of climate-dependent chemical weathering of river bed across non-uniform rainfall.

        .. important::

            Here, the coefficient `n` can be fixed by the user to value different than 1.0 and the equation is also dependent on `m`, `d` and the erodibility :math:`\kappa`.

        In addition, an alternative method to the purely detachment-limited approach consists in accounting for the role played by sediment in modulating erosion and deposition rates. It follows the model of `Yuan et al, 2019 <https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2018JF004867>`_, whereby the deposition flux depends on a deposition coefficient :math:`G` and is proportional to the ratio between cell area :math:`\mathrm{\Omega}` and water discharge :math:`\mathrm{Q}=\bar{P}A`.
        """

        t0 = process_time()

        # Build the SPL erosion arrays. Snapshot the flexure load reference only
        # at the start of a flexure interval so the load accumulates across
        # skipped steps (flex_interval).
        if self.flexOn and self.flexCount % self.flex_interval == 0:
            self.hLocal.copy(result=self.hOldFlex)

        if self.fDepa == 0:
            self._solveNL()
        else:
            self._solveNL_ed()

        # Update erosion/deposition rate (thickness convention: positive
        # for deposition, negative for incision; same sign as cumED and
        # the on-disk EDrate field). See SPL.py for the convention note.
        self._seaLevelFloor()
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

    def erodepSPLnl(self):
        """
        Modified **stream power law** model used to represent erosion by rivers also taking into account the role played by sediments in modulating erosion and deposition rate and considering **non-linear slope dependency**.

        It calls the private function `_getEroDepRateNL` described above. Once erosion/deposition rates have been calculated, the function computes local thicknesses for the considered time step and update local elevation and cumulative erosion, deposition values.
        """

        t0 = process_time()

        # Computes the erosion deposition rates based on flow accumulation
        self.Eb.set(0.0)
        self.hGlobal.copy(result=self.hOld)
        self.dm.globalToLocal(self.hOld, self.hOldLocal)
        self._getEroDepRateNL()
        self._glacialAbrasion()

        # Get erosion / deposition thicknesses (Eb is in thickness rate
        # convention: positive deposition, negative incision). See SPL.py.
        Eb = self.Eb.getArray().copy()
        self.tmp.setArray(Eb * self.dt)
        self.cumED.axpy(1.0, self.tmp)
        self.hGlobal.axpy(1.0, self.tmp)
        self._snapSeaFloor()
        self.dm.globalToLocal(self.cumED, self.cumEDLocal)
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
