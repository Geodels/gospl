import os
import gc
import sys
import petsc4py
import numpy as np
import numpy_indexed as npi

from mpi4py import MPI

from gospl import COMM, PCOMM
from gospl.tools.constants import SEA_FLOOR_OFFSET, FILL_LEVEL_TOL
from time import process_time

if "READTHEDOCS" not in os.environ:
    from gospl._fortran import mfdreceivers

MPIrank = PCOMM.Get_rank()
MPIcomm = PCOMM


class SPL(object):
    """
    The class computes river incision expressed using a **stream power formulation** function of river discharge and slope.

    .. note::
        This class assumes that the stream power law is defined such that it varies linearly with slope (*i.e.*, ``n`` exponent set to 1.). In such case, a linear expression is used and is most simpler to compute than for the non-linear case.

    If the user has turned-on the sedimentation capability, this class solves implicitly the **stream power formulation** accounting for a sediment transport/deposition term (`Yuan et al, 2019 <https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2018JF004867>`_).
    """

    def __init__(self, *args, **kwargs):
        """
        The initialisation of `SPL` class consists in the declaration of PETSc vectors.
        """

        # Petsc vectors
        self.hOld = self.hGlobal.duplicate()
        self.hOldLocal = self.hLocal.duplicate()
        self.hOldFlex = self.hLocal.duplicate()
        self.Eb = self.hGlobal.duplicate()
        self.stepED = self.hGlobal.duplicate()
        self.EbLocal = self.hLocal.duplicate()
        self.newH = self.hGlobal.duplicate()
        self.EbLocal.set(0.)

        # Work Vecs of the Newton solves of the soil-aware and non-linear laws
        # (`_newtonSPL`), created on first use
        self._sn_F = None
        self._sn_dx = None
        self._sn_x = None
        self._sn_rhs = None
        self._sn_zero = None

        return

    def _eroMats(self, hOldArray):
        """
        Builds the erosion matrices used to solve implicitly the stream power equations for the river and ice processes.

        :arg hOldArray: local elevation array from previous time step

        :return: eMat, PA where the first is a sparse PETSc matrices related to river and glacial erosion and PA is the flow/ice accumulation rate.
        """

        # Upstream-averaged mean annual precipitation rate based on drainage area
        PA = self.FAL.getArray()

        # Per-node erodibility multiplier from the top of the local
        # stratigraphic column (1.0 = use self.K as-is). Bedrock layers
        # imposed via the initial-strata `stratK` field show up here.
        # Fold in the dual-lithology erodibility blend (1.0 everywhere when
        # single-fraction, so behaviour is unchanged): K_eff = K*surfK*litK.
        surfK = self._surfaceK() * self._surfaceLithoK()

        # Incorporate the effect of local mean annual precipitation rate on erodibility
        if self.sedfacVal is not None:
            Kbr = self.K * surfK * self.sedfacVal * (self.rainVal ** self.coeffd)
        else:
            Kbr = self.K * surfK * (self.rainVal ** self.coeffd)
        Kbr *= self.dt * (PA ** self.spl_m)
        Kbr[self.seaID] = 0.0

        # Erosion matrix: diagonal 1 + sum_k c_k, off-diagonal -c_k in the
        # column of receiver k, with c_k = Kbr * limiter_k / dist_k * w_k.
        # Assembled in one CSR pass (FAMesh._receiverMatrix); the diagonal
        # is summed in the order of the former per-direction axpy's.
        wght = self.wghtVali.copy()
        nodes = np.arange(self.lpoints)
        wght[self.seaID, :] = 0.0
        diag = np.ones(self.lpoints)
        offv = np.zeros((self.lpoints, self.flowDir))
        for k in range(0, self.flowDir):

            # Define erosion limiter to prevent formation of flat
            dh = hOldArray - hOldArray[self.rcvIDi[:, k]]
            limiter = np.divide(dh, dh + 1.0e-2, out=np.zeros_like(dh), where=dh != 0)

            # Bedrock erosion processes SPL computation (maximum bedrock incision)
            data = np.divide(
                Kbr * limiter,
                self.distRcvi[:, k],
                out=np.zeros_like(PA),
                where=self.distRcvi[:, k] != 0,
            )
            data = np.multiply(data, -wght[:, k])
            data[self.rcvIDi[:, k].astype(np.int64) == nodes] = 0.0
            offv[:, k] = data
            diag = diag - data
        eMat = self._receiverMatrix(diag, self.rcvIDi[:, : self.flowDir], offv)

        if self.memclear:
            del dh, limiter, wght, data
            gc.collect()

        return eMat, PA

    def _coupledEDSystem(self, eMat):
        r"""
        Setup matrix for the coupled linear system in which the SPL model takes into account sediment deposition.

        .. note::

            The approach follows `Yuan et al, 2019 <https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2018JF004867>`_, where the deposition flux depends on a deposition coefficient :math:`G` and is proportional to the ratio between cell area :math:`A` and flow accumulation :math:`FA`.

        The approach considers the local balance between erosion and deposition and is based on sediment flux resulting from net upstream erosion.

        .. math::

            \mathrm{\frac{\eta_i^{t+\Delta t}-\eta_i^t}{\Delta t}} =  \mathrm{-\kappa P^d_i \sqrt{Q_i} \frac{\eta_i^{t+\Delta t} - \eta_{rcv}^{t+\Delta t}}{\lambda_{i,rcv}}} + \mathrm{G' Q_{s_i} / \Omega_i}

        where :math:`\mathrm{\lambda_{i,rcv}}` is the length of the edges connecting the considered vertex to its receiver and :math:`\mathrm{\Omega_i}` is the area (voronoi) of the node :math:`i`.

        :math:`\mathrm{Q_{s_i}}` is the upstream incoming sediment flux in m3/yr and :math:`\mathrm{G'}` is equal to :math:`\mathrm{G \Omega_i / \bar{P}A}`.

        The upstream incoming sediment flux is obtained from the total sediment flux :math:`\mathrm{Q_{t_i}}` where:

        .. math::

            \mathrm{Q_{t_i}^{t+\Delta t} - \sum_{ups} w_{i,j} Q_{t_u}^{t+\Delta t}}= \mathrm{(\eta_i^{t} - \eta_i^{t+\Delta t}) \frac{\Delta t}{\Omega_i}}

        which gives:

        .. math::

            \mathrm{Q_{s_i}} = \mathrm{Q_{t_i}} - \mathrm{(\eta_i^{t} - \eta_i^{t+\Delta t}) \frac{\Delta t}{\Omega_i}}

        This system of coupled equations is solved implicitly using PETSc by assembling the matrix and vectors using the nested submatrix and subvectors and by using the ``fieldsplit`` preconditioner combining two separate preconditioners for the collections of variables.

        :arg eMat: erosion matrix (from the purely-erosive SPL model)
        """

        # Right-hand sides: (1 - fDep) hOld and hOld * area / dt
        self.tmpL.setArray(1. - self.fDep)
        self.localToGlobal(self.tmpL, self.tmp)
        self.tmp.pointwiseMult(self.tmp, self.hOld)
        self.tmp1.pointwiseMult(self.hOld, self.areaGlobal)
        self.tmp1.scale(1. / self.dt)

        # Update the solution
        self.newH = self._coupledSolve(eMat, self.tmp, self.tmp1)

        return

    def _coupledSolve(self, eMat, rhs_h, rhs_q, prefix="spl_ed_", fdepq=None):
        """
        Solve the coupled erosion-deposition system of `_coupledEDSystem`
        for given right-hand sides:

        .. math::

            \\begin{bmatrix} E - \\mathrm{diag}(f_{dep}) & -\\mathrm{diag}(f_{dep} \\Delta t / \\Omega) \\\\ \\mathrm{diag}(\\Omega / \\Delta t) & F \\end{bmatrix}
            \\begin{bmatrix} h \\\\ q \\end{bmatrix} =
            \\begin{bmatrix} r_h \\\\ r_q \\end{bmatrix}

        with :math:`E` the erosion matrix and :math:`F` the upstream-integration
        matrix ``fMati``. The soil Newton solve (`soilSPL._solveSoilNewton`)
        uses it with its Jacobian in place of :math:`E`.

        :arg eMat: erosion matrix (diagonal including the identity)
        :arg rhs_h: global Vec, right-hand side of the elevation rows
        :arg rhs_q: global Vec, right-hand side of the flux rows
        :arg prefix: PETSc options prefix of the solve
        :arg fdepq: ``f_dep`` of the flux coupling (the upper-right block),
            when it differs from ``self.fDep`` (a Jacobian where the flux is
            clipped); ``None`` uses ``self.fDep``

        :return: the elevation part of the solution (a global Vec)
        """

        # Define submatrices. A00 = eMat - diag(fDep): the diagonal of a copy
        # of eMat is shifted (the same sums as diag(-fDep).axpy(eMat), whose
        # different nonzero patterns made the axpy the slow path: 20 s a step
        # on the 10 km sphere with the soil Newton).
        A00 = eMat.duplicate(copy=True)
        dA = A00.getDiagonal()
        dA.setArray(dA.getArray() + (-self.fDep[self.glIDs]))
        A00.setDiagonal(dA)
        dA.destroy()
        A01 = self._matrix_build_diag(
            -(self.fDep if fdepq is None else fdepq) * self.dt / self.larea)
        A10 = self._matrix_build_diag(self.larea / self.dt)

        # Assemble the matrix for the coupled system
        mats = [[A00, A01], [A10, self.fMati]]
        sysMat = petsc4py.PETSc.Mat().createNest(mats=mats, comm=MPIcomm)
        sysMat.assemblyBegin()
        sysMat.assemblyEnd()

        # Clean up submatrix handles. The nest holds its own references;
        A00.destroy()
        A01.destroy()
        A10.destroy()

        # Create nested vectors
        rhs_vec = petsc4py.PETSc.Vec().createNest([rhs_h, rhs_q], comm=MPIcomm)
        rhs_vec.setUp()
        hq_vec = rhs_vec.duplicate()

        # Define solver and precondition conditions
        ksp = petsc4py.PETSc.KSP().create(PCOMM)
        # Options prefix so the coupled solve can be tuned from the command line
        # without editing code, e.g. `-spl_ed_pc_fieldsplit_type additive` or
        # `-spl_ed_fieldsplit_h_pc_type hypre`.
        ksp.setOptionsPrefix(prefix)
        ksp.setType(petsc4py.PETSc.KSP.Type.TFQMR)
        ksp.setOperators(sysMat)
        ksp.setTolerances(rtol=self.rtol)

        pc = ksp.getPC()
        pc.setType("fieldsplit")
        nested_IS = sysMat.getNestISs()
        pc.setFieldSplitIS(('h', nested_IS[0][0]), ('q', nested_IS[0][1]))

        # Schur-complement fieldsplit. The erosion (h) and sediment-flux (q)
        # blocks are near-triangular M-matrices that the per-block ILU solves
        # almost exactly, so a Schur factorisation captures the full
        # erosion<->deposition coupling and converges in ~2 outer iterations --
        # versus ~120 for the default additive (block-diagonal) split, which
        # only sees part of the coupling. This changes only the preconditioner,
        # so the solution (to `rtol`) is unchanged. Defaults are injected into
        # the options DB guarded by `hasName`, so they can still be overridden
        # via PETSC_OPTIONS / `-spl_ed_*`.
        opts = petsc4py.PETSc.Options()
        # Inside the soil Newton solve (`soilnewton_`) each linear solve only
        # gives a Newton direction: a relative tolerance of 1e-7 and the lower
        # Schur factorisation (one A00 solve per application instead of two)
        # are enough, and the iteration converges to the same solution (one
        # step from the same state within 1.3 cm, the Newton tolerance; 473k-node
        # sphere with G = 2: soil erosion -9 % on 4 ranks, -22 % on 12, outer
        # iterations 19-21 -> 17; 2026-11-30). 1e-6 was as fast but left 1e-5 m
        # partition differences in the Newton result (2e-7 m with 1e-7). The
        # linear SPL solve (`spl_ed_`) is the final answer and keeps the tight
        # tolerance and full factorisation.
        newton = prefix == "soilnewton_"
        if newton and not opts.hasName(prefix + "ksp_rtol"):
            opts.setValue(prefix + "ksp_rtol", "1e-7")
        for key, val in (
            (prefix + "pc_fieldsplit_type", "schur"),
            (prefix + "pc_fieldsplit_schur_fact_type", "lower" if newton else "full"),
            (prefix + "pc_fieldsplit_schur_precondition", "selfp"),
            # Block solves. They MUST go through the options database: the
            # `subksps[i].setType("preonly")` calls below run before
            # `setFromOptions` switches the split to Schur, so they never took
            # effect and both blocks ran GMRES (rtol 1e-5, up to 10,000 its)
            # inside every outer iteration. On the routing (q) block, with long
            # drainage chains, that cost grew step after step (~300 s -> ~5,000
            # s per step on a 23.6M-node mesh; fixed 2026-11-12). h: one ILU
            # application per rank block; q: EXACT per-rank LU (the routing
            # block is a permuted triangular matrix per rank, as for the flow
            # rescue). Same solution as before (checked against MUMPS).
            (prefix + "fieldsplit_h_ksp_type", "preonly"),
            (prefix + "fieldsplit_h_pc_type", "gasm"),
            (prefix + "fieldsplit_q_ksp_type", "preonly"),
            (prefix + "fieldsplit_q_pc_type", "bjacobi"),
            (prefix + "fieldsplit_q_sub_pc_type", "lu"),
            (prefix + "fieldsplit_q_sub_pc_factor_shift_type", "nonzero"),
        ):
            if not opts.hasName(key):
                opts.setValue(key, val)

        subksps = pc.getFieldSplitSubKSP()
        subksps[0].setType("preonly")
        subksps[0].getPC().setType("gasm")
        subksps[1].setType("preonly")
        subksps[1].getPC().setType("gasm")

        # Apply the Schur defaults (and any `-spl_ed_*` overrides).
        ksp.setFromOptions()

        ksp.solve(rhs_vec, hq_vec)
        r = ksp.getConvergedReason()
        # Note: on KSP divergence we log and continue. The downstream newH may
        # be inaccurate; operators should monitor this warning in long runs.
        if r < 0:
            KSPReasons = self._make_reasons(petsc4py.PETSc.KSP.ConvergedReason())
            if MPIrank == 0:
                print(
                    "Transport-limited SPL KSP (TFQMR/fieldsplit) failed to "
                    "converge after iterations",
                    ksp.getIterationNumber(),
                    flush=True,
                )
                print("with reason: ", KSPReasons[r], flush=True)
        else:
            if MPIrank == 0 and self.verbose:
                print(
                    "LinearSolver converge after %d iterations"
                    % ksp.getIterationNumber(),
                    flush=True,
                )

        # The elevation part of the solution
        out = hq_vec.getSubVector(nested_IS[0][0])

        # Clean up
        subksps[0].destroy()
        subksps[1].destroy()
        nested_IS[0][0].destroy()
        nested_IS[1][0].destroy()
        nested_IS[0][1].destroy()
        nested_IS[1][1].destroy()
        pc.destroy()
        ksp.destroy()
        sysMat.destroy()
        hq_vec.destroy()
        rhs_vec.destroy()

        return out

    def _newtonSPL(self, x, guess, residual, jacobian, qtneg, rtol, atol,
                   maxit, prefix, tag, jacobian_alt=None):
        """
        Newton solve of an implicit stream-power residual into ``x``, shared by
        the soil-aware law (`soilSPL._solveSoilNewton`) and the non-linear
        law with deposition (`nlSPL._solveNL_ed`).

        Each iteration solves :math:`J \\delta = -F` with the Jacobian given by
        ``jacobian``: in drainage order (`_solve_KSP`, ``dag=True``) without
        deposition, or with the coupled erosion-deposition solve
        (`_coupledSolve`, the upstream sediment flux as the second field) with
        ``G > 0``, its flux coupling dropped where the residual clips the flux
        to zero (``qtneg``); then a backtracking line search on the residual
        2-norm. The Jacobians have the receiver-stencil structure of the linear
        stream power matrix.

        Stops on the residual 2-norm (``atol``, or ``rtol`` relative to the
        start), or, when the line search stagnates on the non-smooth parts of
        the residual (receivers entering or leaving the slope, a switch of
        erodibility) or ``maxit`` is reached, accepts the iterate within the
        relaxed tolerance of the SNES fallbacks, ``max(100 rtol, 1e-4)``
        relative.

        The residual uses the scratch Vecs ``tmp``, ``tmp1``, ``tmpL``, ``hl``;
        the solve its own ``_sn_F``, ``_sn_dx``, ``_sn_x``, ``_sn_rhs``,
        ``_sn_zero`` (shared by the two laws). ``GOSPL_NEWTON_TRACE=1`` prints
        each iteration.

        :arg x: global Vec receiving the solution
        :arg guess: global Vec, starting elevation
        :arg residual: ``residual(snes, h, F)`` filling the global Vec ``F``
        :arg jacobian: ``jacobian(h)`` returning an assembled matrix whose
            diagonal includes ``fDep`` (as the erosion matrix of
            `_coupledSolve`)
        :arg qtneg: callable returning the local mask of the clipped flux at
            the last residual evaluation (used with ``G > 0``)
        :arg rtol: relative tolerance
        :arg atol: absolute tolerance
        :arg maxit: maximum number of iterations
        :arg prefix: PETSc options prefix of the coupled solve
        :arg tag: label of the trace lines
        :arg jacobian_alt: optional second Jacobian (same signature), tried
            for the iteration when the line search fails on the first one. The
            soil law passes its erodibility frozen at the current state (a
            Picard step): at the start of a step bare-bedrock cells sit
            exactly on the clip of the soil thickness, where the Newton
            derivative is one-sided and can point the wrong way.

        :return: ``(reason, iterations)``: ``2`` converged, ``3`` accepted
            within the relaxed tolerance, ``< 0`` not converged (the caller
            falls back to its SNES solvers).
        """
        if self._sn_F is None:
            self._sn_F = self.hGlobal.duplicate()
            self._sn_dx = self.hGlobal.duplicate()
            self._sn_x = self.hGlobal.duplicate()
            self._sn_rhs = self.hGlobal.duplicate()
            self._sn_zero = self.hGlobal.duplicate()
        F, dx, xt, rhs = self._sn_F, self._sn_dx, self._sn_x, self._sn_rhs
        self._sn_zero.set(0.0)
        relaxed = max(rtol * 100.0, 1.0e-4)
        trace = bool(os.environ.get("GOSPL_NEWTON_TRACE"))

        guess.copy(result=x)
        residual(None, x, F)
        fn = F.norm()
        f0 = fn
        for it in range(maxit + 1):
            if fn <= atol or fn <= rtol * f0:
                return 2, it
            if it == maxit or not np.isfinite(fn):
                self._newtonRel = fn / f0 if f0 > 0.0 else 0.0
                if np.isfinite(fn) and fn <= relaxed * f0:
                    return 3, it
                return -1, it
            accepted = False
            for jac in (jacobian, jacobian_alt):
                if jac is None:
                    continue
                if jac is not jacobian:
                    # the line search failed: restore the state at x first
                    residual(None, x, F)
                J = jac(x)
                F.copy(result=rhs)
                rhs.scale(-1.0)
                if self.fDepa > 0:
                    # no flux coupling where the residual clips the flux to zero
                    fdepq = np.where(qtneg(), 0.0, self.fDep)
                    sol = self._coupledSolve(J, rhs, self._sn_zero, prefix=prefix,
                                             fdepq=fdepq)
                    sol.copy(result=dx)
                    sol.destroy()
                else:
                    dx.set(0.0)
                    self._solve_KSP(False, J, rhs, dx, dag=True)
                J.destroy()
                # Backtracking line search on ||F|| (Armijo, halving)
                lam = 1.0
                for _ in range(8):
                    x.copy(result=xt)
                    xt.axpy(lam, dx)
                    residual(None, xt, F)
                    fnew = F.norm()
                    if np.isfinite(fnew) and fnew <= (1.0 - 1.0e-4 * lam) * fn:
                        accepted = True
                        break
                    lam *= 0.5
                if accepted:
                    break
            if not accepted:
                # restore the residual state at the last iterate
                residual(None, x, F)
                self._newtonRel = fn / f0 if f0 > 0.0 else 0.0
                if fn <= relaxed * f0:
                    return 3, it
                return -2, it
            if trace:
                # collectives on every rank, the print on rank 0
                finf = F.norm(petsc4py.PETSc.NormType.INFINITY)
                if MPIrank == 0:
                    print("  [%s newton] it %d |F| %.4e -> %.4e lambda %g |F|inf %.3e"
                          % (tag, it, fn, fnew, lam, finf), flush=True)
            xt.copy(result=x)
            fn = fnew
        return -1, maxit

    def _seaLevelFloor(self):
        """
        Keeps the river incision of a step above sea level where the river
        drains to the sea: a cell above sea level at the start of the step
        that would end below it, and whose receivers are sea cells (or cells
        of this kind, up the drainage), stops ``SEA_FLOOR_OFFSET`` (1 cm)
        below sea level. The implicit stream-power solve measures the slope
        to the receivers, and a cell that drains to the sea has sea-floor
        receivers, possibly kilometres deeper: without the floor, a reef top
        exposed by a lowstand as a one-cell island next to a deep slope was
        cut 100 m below sea level in one 5 kyr step. A cell
        that drains to a depression below sea level (a landlocked basin of
        ``sea: connected``) keeps its incision. The cap is 1 cm below sea
        level: at sea level the cell's next step (land or sea) would follow
        the partition, and 1 mm is the clinoform limit of the marine
        deposition at the coast (``clinoH``), where the deposit room is zero
        plus round-off.
        The eroded volume, and so the routed sediment, follows the capped
        change.

        The drainage chain is grown with halo exchanges until no rank adds a
        cell (collective; every rank calls it, the loop count is reduced).

        Scratch Vecs: reads and rewrites ``self.tmp`` (global, the step's
        elevation change); uses ``self.tmpL`` and ``self.tmp1``; reads
        ``self.hOldLocal``.
        """

        self._seaFloorG = None
        sl = self.sealevel
        self.dm.globalToLocal(self.tmp, self.tmpL)
        dh = self.tmpL.getArray().copy()
        h0 = self.hOldLocal.getArray()
        cand = (h0 > sl) & (h0 + dh < sl)
        if not COMM.allreduce(bool(cand[self.glIDs].any()), op=MPI.LOR):  # mpi-lint: ok reduced over ranks
            return

        rcv = self.rcvIDi[:, : self.flowDir].astype(np.int64)
        flows = self.wghtVali[:, : self.flowDir] > 0.0
        mask = np.zeros(self.lpoints, dtype=bool)
        mask[self.seaID] = True
        on = cand & (flows & mask[rcv]).any(axis=1)
        while True:
            self.tmpL.setArray(on.astype(np.float64))
            self.localToGlobal(self.tmpL, self.tmp1)
            self.dm.globalToLocal(self.tmp1, self.tmpL)
            on = self.tmpL.getArray() > 0.5
            grow = cand & ~on & (flows & on[rcv]).any(axis=1)
            if not COMM.allreduce(bool(grow[self.glIDs].any()), op=MPI.LOR):
                break
            on = on | grow

        floor = sl - SEA_FLOOR_OFFSET - h0
        dh[on] = np.maximum(dh[on], floor[on])
        # owned cells held at the floor: `_snapSeaFloor` puts them exactly on
        # it once the wrapper has added the change to the elevation
        self._seaFloorG = np.flatnonzero((on & (dh == floor))[self.glIDs])
        self.tmp.setArray(dh[self.glIDs])
        self.tmpL.set(0.0)
        self.tmp1.set(0.0)

        return

    def _snapSeaFloor(self):
        """
        Puts the cells held by `_seaLevelFloor` exactly at
        ``sealevel - SEA_FLOOR_OFFSET``. The floored elevation ``h0 + dh``
        (then ``Eb dt``) carries the rounding of the step-start elevation
        ``h0``, which differs between partitions at round-off, so neighbouring
        floored cells stood 1 ulp apart in an order that followed the
        partition; the marine routing (`_matOcean`, every lower neighbour is a
        receiver of equal weight) then sent the river load along different
        paths at np=1 and np=3. Called by the SPL wrappers right after the
        elevation and ``cumED`` updates, before their ``globalToLocal``; only cells within
        ``FILL_LEVEL_TOL`` of the floor move, and ``cumED`` and the step
        change ``self.tmp`` move with them. Rank-local (owned entries).

        Scratch Vecs: adjusts ``self.tmp`` (the step's thickness change).
        """
        idx = getattr(self, "_seaFloorG", None)
        self._seaFloorG = None
        if idx is None or idx.size == 0:
            return
        target = self.sealevel - SEA_FLOOR_OFFSET
        hG = self.hGlobal.getArray()
        d = target - hG[idx]
        ok = np.abs(d) <= FILL_LEVEL_TOL
        idx, d = idx[ok], d[ok]
        hG[idx] = target
        self.cumED.getArray()[idx] += d
        self.tmp.getArray()[idx] += d
        return

    def _getEroDepRate(self):
        r"""
        This function computes erosion deposition rates in metres per year. This is done on the filled elevation. We use the filled-limited elevation to ensure that erosion/deposition is not going to be underestimated by small depressions which are likely to be filled (either by sediments or water) during a single time step.

        The simplest law to simulate fluvial incision is based on the detachment-limited stream power law, in which erosion rate  depends on drainage area :math:`A`, net precipitation :math:`P` and local slope :math:`S` and takes the form:

        .. math::

          E = − \kappa P^d (PA)^m S^n

        :math:`\kappa` is a dimensional coefficient describing the erodibility of the channel bed as a function of rock strength, bed roughness and climate, :math:`d`, :math:`m` and :math:`n` are dimensionless positive constants.

        A similar approach is used to compute ice induced erosion where the ice flow accumulation is defined based on downstream nodes and is smoothed to better represent the erosion induced by glaciers. The ice-induced erosion uses the stream power law equation with a eordibility coefficient which is user defined. Under glacier terminus point, melted glacier flow is added to river flow accumulation likewise is the glacier-induced transported sediment flux.

        Default formulation assumes :math:`d = 0`, :math:`m = 0.5` and :math:`n = 1`. The precipitation exponent :math:`d` allows for representation of climate-dependent chemical weathering of river bed across non-uniform rainfall.

        .. important::

            Here, the coefficient `n` is fixed and the equation is tuned based on `m`, `d` and the erodibility :math:`\kappa`.

        The erosion rate is solved by an implicit time integration method, the matrix system is based on the receiver distributions and is assembled from local Compressed Sparse Row (**CSR**) matrices into a global PETSc matrix. The PETSc *scalable linear equations solvers* (**KSP**) is used with both an iterative method and a preconditioner and erosion rate solution is obtained using PETSc Richardson solver (`richardson`) with block Jacobian preconditioning (`bjacobi`).

        In addition, an alternative method to the purely detachment-limited approach consists in accounting for the role played by sediment in modulating erosion and deposition rates. It follows the model of `Yuan et al, 2019 <https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2018JF004867>`_, whereby the deposition flux depends on a deposition coefficient :math:`G` and is proportional to the ratio between cell area :math:`\mathrm{\Omega}` and water discharge :math:`\mathrm{Q}=\bar{P}A`.
        """

        t0 = process_time()
        # Build the SPL erosion arrays
        hOldArray = self.hLocal.getArray().copy()
        # Snapshot the flexure load reference only at the start of a flexure
        # interval so the load accumulates across skipped steps (flex_interval).
        if self.flexOn and self.flexCount % self.flex_interval == 0:
            self.hLocal.copy(result=self.hOldFlex)
        eMat, PA = self._eroMats(hOldArray)

        # Solve SPL erosion implicitly for fluvial and glacial erosion
        if self.fDepa == 0:
            t1 = process_time()
            # Solve for the elevation CHANGE, eMat d = hOld - eMat hOld, then
            # stepED = hOld + d. The solver's relative tolerance then applies to
            # one step's erosion, not to the whole elevation field: solved for
            # the absolute elevation (thousands of metres), rtol 1e-8 left an
            # error of ~1e-4 m that the partition-dependent block-Jacobi
            # preconditioner made differ between rank counts (2026-11-24).
            eMat.mult(self.hOld, self.tmp1)
            self.tmp1.aypx(-1.0, self.hOld)
            self.tmp.set(0.0)
            self._solve_KSP(False, eMat, self.tmp1, self.tmp, dag=True)
            self.hOld.copy(result=self.stepED)
            self.stepED.axpy(1.0, self.tmp)
            eMat.destroy()
            if MPIrank == 0 and self.verbose:
                print(
                    "Solve SPL erosion (%0.02f seconds)" % (process_time() - t1),
                    flush=True,
                )
        # Accounting for continental sediment deposition
        else:
            t1 = process_time()
            # Dimensionless depositional coefficient fDep = fDepa*area / PA.
            # PA (discharge) can be a denormal-tiny positive at near-stagnant
            # cells; `where=PA != 0` would then divide by it and overflow to inf
            # (the RuntimeWarning) before the 0.99 cap below clamps it. Floor the
            # denominator at the value where fDep reaches the cap (PA_floor =
            # num/0.99): for PA <= PA_floor the ratio is exactly 0.99 (what the
            # clamp gave anyway), for larger PA it is unchanged, and PA == 0 still
            # yields 0 via the `where` mask — so the result is bit-identical, only
            # the overflow is gone.
            num = self.fDepa * self.larea
            PA_floor = num / 0.99
            self.fDep = np.divide(
                num, np.maximum(PA, PA_floor),
                out=np.zeros_like(PA), where=PA != 0,
            )
            self.fDep[self.seaID] = 0.
            # Cap fDep to keep the coupled (I - W^T) Q + (1-fDep) h block
            # well-conditioned; values approaching 1 lead to a singular system.
            self.fDep[self.fDep > 0.99] = 0.99
            # Diagnostic (verbose, collective): the fraction of subaerial cells
            # sitting AT the cap. `fDep = G*area/PA` reaches 0.99 once a cell's
            # discharge drops to `G*area/0.99`, which as a multiple of the
            # cell's OWN runoff is `G/(0.99*rain)` -- the cell area cancels, so
            # the criterion is resolution-independent. At G=2 with 2 m/yr rain
            # that ratio is 1.01, so the whole headwater network pins at the cap
            # and the h-block diagonal sits at `1 - fDep = 0.01`: a
            # near-singular coupled system whose solve time climbs step after
            # step and which can dump a trunk-river load onto a few cells. At
            # G=0.5 the ratio is 0.25 and nothing saturates. Keep G <~ rain/2.
            _nsat = COMM.allreduce(
                int(((self.fDep >= 0.99) & (self.inIDs == 1)).sum()), op=MPI.SUM
            )
            _nsub = COMM.allreduce(
                int(((self.fDep > 0.0) & (self.inIDs == 1)).sum()), op=MPI.SUM
            )
            if MPIrank == 0 and self.verbose:
                print(
                    "  fDep at the 0.99 cap on %d / %d subaerial cells (%.1f%%)"
                    % (_nsat, _nsub, 100.0 * _nsat / max(_nsub, 1)),
                    flush=True,
                )
            if self.flatModel:
                self.fDep[self.outletIDs] = 0.
            self._coupledEDSystem(eMat)
            eMat.destroy()
            if MPIrank == 0 and self.verbose:
                print(
                    "Solve SPL accounting for sediment deposition (%0.02f seconds)" % (process_time() - t1),
                    flush=True,
                )
            self.tmp.waxpy(-1.0, self.hOld, self.newH)

        # Update erosion/deposition rate. Convention: thickness rate
        # (m/yr) — positive for deposition, negative for incision. Same
        # sign convention as cumED and the on-disk `EDrate` output field.
        # self.tmp here holds (stepED - hOld), i.e. the elevation change
        # from one SPL substep: negative at incising nodes, positive at
        # depositional ones, so dividing by dt gives the desired sign
        # directly with no inversion.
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

        if self.memclear:
            del PA, hOldArray, E
            gc.collect()

        if MPIrank == 0 and self.verbose:
            print(
                "Finalise erosion deposition rates (%0.02f seconds)" % (process_time() - t0),
                flush=True,
            )

        return

    def _glacialAbrasion(self):
        r"""
        Velocity-based glacial abrasion.

        Adds a bed-lowering term :math:`E_g = K_g\,|u_b|^{l}` (m/yr) to the
        erosion-deposition rate ``self.Eb`` as an incision (negative, the Eb
        thickness-rate convention), where :math:`u_b` is the basal sliding
        speed (``self.iceUbL``, Phase 2). The eroded material then flows into the
        sediment system through the standard ``Eb·dt`` → cumED / hGlobal /
        erodeStrat path in the SPL wrappers (no separate bookkeeping).

        No-op unless ice is on with ``Kg > 0`` or ``Kl > 0`` (the latter adds
        lateral valley-wall erosion via ``_glacialLateralErosion``). Masked to
        subaerial cells (abrasion is subglacial; no marine abrasion) and to ice
        presence (``iceUbL`` is already zero where there is no ice).
        """
        # When till handling is on, abrasion is routed to till (deposited as
        # moraine in the ablation zone) by iceplex.glacialTill instead of
        # straight into the fluvial sediment system — mutually exclusive here.
        if not self.iceOn or self.ice_till_on or (
            not self._iceKgActive() and self.ice_Kl <= 0.0
        ):
            return
        ub = self.iceUbL.getArray()
        # Vertical abrasion under sliding ice + lateral valley-wall abrasion.
        abr = self.ice_Kg * np.power(np.maximum(ub, 0.0), self.ice_abr_l)
        abr = abr + self._glacialLateralErosion()
        abr[self.seaID] = 0.0
        self.tmpL.setArray(-abr)                 # incision (negative), local
        self.localToGlobal(self.tmpL, self.tmp)
        self.Eb.axpy(1.0, self.tmp)              # Eb += (-abrasion)
        self.dm.globalToLocal(self.Eb, self.EbLocal)
        return

    def erodepSPL(self):
        """
        Modified **stream power law** model used to represent erosion by rivers also taking into account the role played by sediment in modulating erosion and deposition rate.

        It calls the private function `_getEroDepRate` described above. Once erosion/deposition rates have been calculated, the function computes local thicknesses for the considered time step and update local elevation and cumulative erosion, deposition values.

        """

        t0 = process_time()

        # Computes the erosion deposition rates based on flow accumulation
        self.Eb.set(0.0)
        self.hGlobal.copy(result=self.hOld)
        self.dm.globalToLocal(self.hOld, self.hOldLocal)
        self._getEroDepRate()
        self._glacialAbrasion()

        # Get erosion / deposition thicknesses (Eb is in thickness rate
        # convention: positive deposition, negative incision; so Eb*dt is
        # the signed thickness change directly, no inversion needed).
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
