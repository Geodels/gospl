import os
import gc
import sys
import petsc4py
from gospl.tools.petscgc import safe_garbage_cleanup
from gospl.tools import runsummary as _rs
from gospl.tools.constants import FILL_LEVEL_TOL, STALL_WINDOW, STALL_FACTOR
import numpy as np
import numpy_indexed as npi
import scipy.sparse

from mpi4py import MPI

from gospl import COMM, PCOMM
from time import process_time

if "READTHEDOCS" not in os.environ:
    from gospl._fortran import mfdreceivers, dagorder, dagsweep

MPIrank = PCOMM.Get_rank()
MPIcomm = PCOMM
# KSP divergence reason returned by _kspStallTest (stalled routing solve).
STALL_REASON = petsc4py.PETSc.KSP.ConvergedReason.DIVERGED_BREAKDOWN


def csr_for_fortran(ia, ja, aa):
    """
    CSR arrays for the Fortran sweep kernels (dagorder, dagsweep, sedsweep,
    oceansweep, fracsweep): int32 indices, float64 values, and a one-element
    zero entry when the block has no non-zero (f2py rejects zero-length
    arrays; the kernels skip a zero entry and empty rows). A rank whose
    partition has no flow edges (an all-sea or all-sink block) gives such a
    block.
    """
    ia = np.asarray(ia, dtype=np.int32)
    ja = np.asarray(ja, dtype=np.int32)
    aa = np.asarray(aa, dtype=np.float64)
    if ja.size == 0:
        ja = np.zeros(1, dtype=np.int32)
        aa = np.zeros(1, dtype=np.float64)
    return ia, ja, aa


class _DAGBlockPC(object):
    """
    PETSc ``PCSHELL`` context: block Jacobi with the rank's diagonal block
    inverted EXACTLY by one sweep in drainage order (Fortran ``dagsweep``),
    the same preconditioner as ``bjacobi`` + ``lu`` without the factorisation
    (docs/DESIGN_DAG_SOLVER.md). ``prepare`` takes the block of a matrix and
    its order (``dagorder``) before the solve; ``apply`` is rank-local.
    """

    def __init__(self):
        self.csr = None
        self.order = None
        self.nord = 0
        self.n = 0

    def prepare(self, matrix):
        """Order the rank's diagonal block of ``matrix``. Rank-local.

        :return: True when the block is acyclic (every row ordered).
        """
        D = matrix.getDiagonalBlock()
        self.csr = csr_for_fortran(*D.getValuesCSR())
        self.n = len(self.csr[0]) - 1
        self.order, self.nord = dagorder(*self.csr)
        return self.nord == self.n

    def setUp(self, pc):
        return

    def apply(self, pc, x, y):
        y.setArray(dagsweep(self.csr[0], self.csr[1], self.csr[2], self.order,
                            self.nord, x.getArray(readonly=True)))


class FAMesh(object):
    """
    This class calculates **drainage area** in an implicit, iterative manner using PETSc solvers. It accounts for multiple flow direction paths (SFD to MFD) based on user input declaration.

    .. note::

        The class follows the parallel approach described in `Richardson et al., 2014 <https://agupubs.onlinelibrary.wiley.com/doi/full/10.1002/2013WR014326>`_.
    """

    def __init__(self, *args, **kwargs):
        """
        The initialisation of `FAMesh` class consists in the declaration of PETSc vectors and matrices.
        """

        # KSP solver parameters. rtol=1e-8 is ample for discharge used as a
        # flow-accumulation proxy; the previous 1e-10 was so tight that a cold
        # start on a high-resolution global mesh (long strictly-downhill MFD
        # chains -> Richardson needs ~longest-path-in-hops iterations) could
        # exceed max_it and fall through to the fgmres fallback.
        self.rtol = 1.0e-8

        # Cached KSP/PC objects: created lazily on first solve and reused
        # across timesteps so we avoid the create/destroy churn (~5-10ms per
        # solve). PETSc auto-detects matrix changes via setOperators and
        # rebuilds the preconditioner factor when necessary.
        self._ksp_main = None
        self._ksp_fallback = None
        # Exact-block rescue solver for the (I - W^T) routing systems and its
        # sticky switch (see _solveIDAExact). Off until a primary IDA solve
        # fails and the rescue converges; the decision is global (KSP reasons
        # are identical on every rank), so every rank switches together.
        # GOSPL_FLOW_IDA_EXACT=1 forces it on from the start, =0 disables it.
        self._ksp_exact = None
        _ex = os.environ.get("GOSPL_FLOW_IDA_EXACT", "")
        self._ida_exact = _ex == "1"
        self._ida_exact_allowed = _ex != "0"
        # Drainage-order block solve inside the exact rescue (`_DAGBlockPC`,
        # docs/DESIGN_DAG_SOLVER.md) instead of LU factors; LU is kept for a
        # block with a cycle. GOSPL_FLOW_DAG=0 keeps LU everywhere.
        self._ksp_dag = None
        self._dag_pc = None
        self._ksp_exact_last = None
        self._dag_on = os.environ.get("GOSPL_FLOW_DAG", "1") != "0"
        # Stall test of the primary on ROUTING solves (see _kspStallTest):
        # set per call by _solve_KSP, read by the KSP convergence callback.
        self._stall_on = False
        self._stall_hist = {}
        self._stalled = False
        # Volume trapped by the last routing solve that had to pond a small
        # un-drainable region (local array, None otherwise); read once by the
        # sediment cascade (`_takeRoutingPond`). See `_pondRoutingRegion`.
        self._routingPond = None
        self._pondG = None
        self._pondL = None

        # An (I - W^T) solve that fails to converge on only a SMALL fraction of
        # rows is the benign isolated-pocket / micro-cycle case (genuinely
        # un-drainable cells that just pond; discharge there is clamped >=0, mass
        # conserved, and a filled pit overspills its excess downstream — bounded,
        # NOT the unbounded escarpment-style pile-up, which was a *spill* failure
        # with no valid outlet). It is expected on a partitioned and/or near-flat
        # mesh (the flat-terrain IDA worst case, rho(W^T)~1) and no solver can
        # converge it, so it is reported CALMLY. A failure spanning MORE than the
        # cap is a real problem (NaN source, broken partition — which un-drains a
        # LARGE fraction, e.g. a whole rank's region) and keeps the full loud
        # diagnostic. The cap is RELATIVE to the global mesh size (with an
        # absolute floor) so the same physical fraction reads as benign on a tiny
        # test mesh and a multi-million-node global run: e.g. a near-flat 290k
        # plateau ponds ~0.2% of nodes (~636) — calm under the 0.5% cap (~1450)
        # — while a genuine drainage break (>>1%) stays loud. 0.5% sits well
        # above observed benign ponding yet far below any real failure.
        self._undrained_benign_cap = self._undrainedCap()

        # Iteration cap for the NON-fatal IDA cascade solves (sediment/water
        # downstream routing). The well-posed bulk converges in O(100s) of
        # fgmres iterations; a partition-dependent near-singular cell (an
        # isolated pocket / residual cross-partition cycle) can NEVER reach rtol,
        # so without a tight bound fgmres grinds the full primary budget (5000)
        # on that one cell before the bounded fallback -- which is the dominant
        # cause of the erratic `sed` wall-time at some rank counts (measured: a
        # single capped solve = ~5500 iters at np=16 vs ~205/solve at np=8 on a
        # 9.2M mesh). The fatal flow-accumulation solve keeps the full budget
        # (it MUST converge); only the degrade-gracefully cascade solves are
        # capped here. The pinning of undrained cells (which removes the singular
        # rows entirely) is the deeper fix; this cap is the cheap backstop.
        self._cascade_max_it = 1000

        # Hard cap on the OUTER downstream-routing loop (`while excess`) in
        # flowAccumulation. Each iteration rebuilds fMat and solves the cascade;
        # a partition that cuts a closed, un-drainable pocket leaves residual
        # flux above threshold forever, so the loop never exits. Unbounded, it
        # both burns wall-time AND piles up deferred-destroy PETSc objects until
        # the collective garbage collector (GarbageKeyAllReduceIntersect) over-
        # flows its key count and aborts the whole run (observed at 5 km / 144
        # ranks: a 1473-node pocket on that partition only). The loop is meant to
        # converge well within ~100 steps -- step 100 already force-fills with
        # lFill as a last resort -- so anything beyond this is non-convergence:
        # cap it, leave the residual ponded (those cells ARE un-drainable), and
        # warn loudly. Partition-INVARIANT outcome (other rank counts that never
        # form the pocket exit in a few steps; this one ponds it). Env override
        # GOSPL_CASCADE_MAX_STEPS for diagnostics.
        self._cascade_max_steps = int(os.environ.get("GOSPL_CASCADE_MAX_STEPS", 100))

        # Early stagnation break for that same loop. The hard step cap above is
        # only a backstop: the crash it guards against fires LONG before 100
        # passes (observed at 5 km / 144 ranks ~10-15 passes in, where the
        # collective PETSc garbage collector overflows mid-cascade). So instead
        # of waiting for the cap, watch the residual downstream flux: a drainable
        # basin's residual shrinks every pass, an un-drainable pocket plateaus.
        # After `_cascade_patience` consecutive passes that fail to shrink the
        # residual by at least `_cascade_rel_improve` (relative), declare the
        # pocket un-drainable, leave it ponded, and stop -- typically within ~3-5
        # passes, well short of the overflow window. A genuinely (slowly)
        # converging basin never plateaus, so this never truncates real progress.
        # `_cascade_resid` is a global Vec.sum (identical on every rank), so the
        # break is collective-consistent. Env GOSPL_CASCADE_PATIENCE.
        self._cascade_patience = int(os.environ.get("GOSPL_CASCADE_PATIENCE", 3))
        self._cascade_rel_improve = 1.0e-3
        self._cascade_resid = 0.0

        # Relative residual FLOOR for the same loop -- the converged-enough exit,
        # complementary to the stagnation break above. The only other cheap exit
        # is ABSOLUTE (`_distributeDownstream` skips the solve once the residual
        # flux drops under `maxarea`, i.e. ~1 m of water over the largest cell),
        # which on a coarse mesh (larea ~1e8 m2) is reached only after the cascade
        # has chased a residual already 5-6 orders of magnitude below where it
        # started -- several extra passes (each a full fMat rebuild + KSP solve)
        # that route a physically irrelevant trickle. So also stop once the
        # residual falls below `_cascade_rel_floor` of the FIRST pass's residual:
        # the leftover is ponded exactly like the stagnation case, but it is a
        # calm, expected exit rather than a failure (measured on a 10 km / np=8
        # global-scale run with evaporation: 4 of 18 passes dropped, ~17% off the
        # flow-accumulation wall-time, for 0.005% of the cascade flux left
        # ponded). Set 0 to disable (pre-2026-08 behaviour). Both `resid` and the
        # captured `resid0` are global `Vec.sum` values -- identical on every rank
        # -- so this break is collective-consistent (no np>1 desync).
        # Env GOSPL_CASCADE_REL_FLOOR.
        self._cascade_rel_floor = float(
            os.environ.get("GOSPL_CASCADE_REL_FLOOR", 1.0e-3)
        )
        # Per-call progress state of the cascade tracker (reset by
        # `_cascadeResetProgress` at the top of every cascade).
        self._cascade_resid0 = None
        self._cascade_best = None
        self._cascade_stall = 0

        # Identity matrix construction
        self.II = np.arange(0, self.lpoints + 1, dtype=petsc4py.PETSc.IntType)
        self.JJ = np.arange(0, self.lpoints, dtype=petsc4py.PETSc.IntType)
        self.iMat = self._matrix_build_diag(np.ones(self.lpoints))

        # Petsc vectors
        self.fillFAL = self.hLocal.duplicate()
        self.FAG = self.hGlobal.duplicate()
        self.FAL = self.hLocal.duplicate()

        return

    def _undrainedCap(self):
        """
        Resolve the un-drained-region cap, i.e. how many cells may fail to
        converge in an `(I - W^T)` solve before the failure stops being treated
        as benign ponding. Below it, a non-fatal solve reports calmly and the
        FATAL main discharge solve ponds the region and continues; above it the
        run gets the loud diagnostic and the main solve aborts.

        Default `max(256, 0.5% of mpoints)`, overridable with the environment
        variable ``GOSPL_UNDRAINED_CAP``:

        - a value **< 1** is a FRACTION of the global mesh (``0.02`` = 2%),
        - a value **>= 1** is an absolute node count (``100000``).

        Raise it when a large, genuinely closed region (a wide near-flat
        endorheic basin, whose flat routing makes `(I - W^T)` singular over a
        big block) aborts a run you would rather let pond: the ponded cells
        keep their own runoff, mass is conserved, and the converged discharge
        everywhere else is kept. It is a deliberate "I know this basin does not
        drain" switch, NOT a way to paper over a NaN source or a broken
        partition — those trip the non-finite RHS/matrix checks instead and
        still abort at any cap.

        The value gates COLLECTIVE branches (`benign` / `pond_fatal` in
        `_solve_KSP2`), so every rank must hold exactly the same number. The
        environment is normally uniform across ranks, but rank 0's value is
        broadcast so that a non-uniform environment cannot desync the branch
        (see AGENTS.md > MPI contract).

        :return: the resolved cap, as an int, identical on every rank.
        """

        default = max(256, int(0.005 * self.mpoints))
        raw = os.environ.get("GOSPL_UNDRAINED_CAP")
        if raw is None:
            return default

        # Parse on rank 0 only, so a malformed value produces ONE diagnostic
        # and one shared decision; the raise below is driven by the broadcast
        # result, so every rank raises together (a lone-rank raise would leave
        # the others in the next collective — the #1 deadlock class).
        cap = None
        if MPIrank == 0:
            try:
                value = float(raw)
            except ValueError:
                value = float("nan")
            if np.isfinite(value) and value > 0.0:
                cap = int(round(value * self.mpoints)) if value < 1.0 else int(value)
                cap = max(1, cap)
        cap = COMM.bcast(cap, root=0)
        if cap is None:
            raise ValueError(
                "GOSPL_UNDRAINED_CAP='%s' is not a positive number. Use a "
                "fraction of the mesh (e.g. 0.02 for 2%%) or an absolute node "
                "count (e.g. 100000)." % raw
            )
        # getattr: a bare `__new__` stub (the test pattern used elsewhere) has
        # no `verbose`, and this helper must stay callable on one.
        if MPIrank == 0 and getattr(self, "verbose", False):
            print(
                "[flow] un-drained region cap set to %d node(s) by "
                "GOSPL_UNDRAINED_CAP=%s (default %d)" % (cap, raw, default),
                flush=True,
            )
        return cap

    def _matrix_build(self, nnz=(1, 1)):
        """
        Creates a sparse PETSc matrix.

        .. note::

            To achieve good performance during matrix assembly, the function preallocates the matrix storage.

        :arg nnz: array containing the number of nonzeros in the various rows

        :return: sparse PETSc matrix
        """

        matrix = petsc4py.PETSc.Mat().create(comm=MPIcomm)
        matrix.setType("aij")
        matrix.setSizes(self.sizes)
        matrix.setLGMap(self.lgmap_row, self.lgmap_col)
        matrix.setFromOptions()
        matrix.setPreallocationNNZ(nnz)

        return matrix

    def _matrix_build_diag(self, V, nnz=(1, 1)):
        """
        Builds a PETSc diagonal matrix based on a given array `V`

        :arg V: diagonal data array
        :arg nnz: array containing the number of nonzero blocks

        :return: sparse PETSc matrix
        """

        matrix = self._matrix_build()

        # Define diagonal matrix
        matrix.assemblyBegin()
        matrix.setValuesLocalCSR(
            self.II,
            self.JJ,
            V,
        )
        matrix.assemblyEnd()

        return matrix

    def _receiverMatrix(self, diag, rcv, vals, owned_only=False):
        """
        Single-pass CSR assembly of a receiver-stencil matrix: ``diag`` on the
        diagonal and ``vals[:, k]`` in column ``rcv[:, k]`` of each local row
        (every local row).

        One pass, instead of an identity plus one temporary matrix per flow
        direction summed with ``Mat.axpy`` (a new non-zero pattern at each
        ``axpy``, ~45 ms per call on 500k nodes). Entries that fall on the
        same column of a row (the zero self-receiver entries on the diagonal)
        are summed first, in the order diagonal then direction 0, 1, ..., the
        order of such ``axpy`` sums, so the matrix is identical to theirs
        entry by entry.
        Explicit zeros are kept, so the non-zero pattern is the same too, and
        negative columns are dropped, as ``setValues`` ignores them.

        :arg diag: ``(lpoints,)`` diagonal values.
        :arg rcv: ``(lpoints, K)`` local receiver (column) indices.
        :arg vals: ``(lpoints, K)`` values in those columns.
        :arg owned_only: leave the ghost rows empty (their owner sets them).
            Needed when the row values depend on the current state through
            the receivers (a Jacobian): a ghost's receivers can be off the
            partition, and an inserted ghost row would collide with the
            owner's (AGENTS.md, MPI contract #2).

        :return: assembled PETSc matrix (the caller owns and destroys it).
        """

        n, K = rcv.shape
        rows = np.repeat(np.arange(n), K + 1)
        cols = np.empty((n, K + 1), dtype=np.int64)
        cols[:, 0] = np.arange(n)
        cols[:, 1:] = rcv
        data = np.empty((n, K + 1), dtype=np.float64)
        data[:, 0] = diag
        data[:, 1:] = vals
        cols = cols.ravel()
        # A negative column (a ghost node without a local receiver) is
        # ignored by PETSc's setValues: drop it the same way.
        keep = cols >= 0
        if owned_only:
            own = np.zeros(n, dtype=bool)
            own[self.glIDs] = True
            keep &= own[rows]
        A = scipy.sparse.coo_matrix(
            (data.ravel()[keep], (rows[keep], cols[keep])), shape=(n, n)
        ).tocsr()
        A.sort_indices()
        matrix = self._matrix_build(nnz=(K + 1, K + 1))
        matrix.assemblyBegin()
        matrix.setValuesLocalCSR(
            A.indptr.astype(petsc4py.PETSc.IntType),
            A.indices.astype(petsc4py.PETSc.IntType),
            A.data,
        )
        matrix.assemblyEnd()

        return matrix

    def _make_reasons(self, reasons):
        """
        Provides reasons for PETSc error...
        """

        return dict(
            [(getattr(reasons, r), r) for r in dir(reasons) if not r.startswith("_")]
        )

    def _solve_KSP2(self, matrix, vector1, vector2, fatal=False, route=False):
        """
        Solution of Krylov subspace iterative method (PETSc *scalable linear equations solvers* - **KSP**) implemented using the Flexible Generalized Minimal Residual method (`fgmres`) with Additive Schwarz preconditioning (`asm`).

        .. note::

            This function is used if the KSP convergence failed using the PETSc Richardson solver with block Jacobian preconditioning.

        :arg matrix: PETSc sparse matrix used by the KSP solver composed of diagonal terms set to unity (identity matrix) and off-diagonal terms (weights between 0 and 1). The weights are calculated based on the number of downslope neighbours (*i.e.*, user-defined number of flow directions) and are proportional to the slope.
        :arg vector1: PETSc vector corresponding to the local volume of water available for runoff during a given time step (*e.g.* voronoi area times local precipitation rate).
        :arg vector2: PETSc vector corresponding to the unknown flow discharge values.

        :return: vector2 PETSc vector of the new flow discharge values
        """
        if self._ksp_fallback is None:
            ksp = petsc4py.PETSc.KSP().create(PCOMM)
            # Fallback = plain Richardson with NO preconditioner: the IDA
            # fixed-point x <- b + W^T x. The primary's bjacobi is fast but, on
            # this non-normal (I - W^T) operator, its per-rank blocks DESTABILISE
            # the iteration at some partitions -> the primary diverges and the
            # solve lands here. The unpreconditioned iteration converges whenever
            # the mesh drains (rho(W^T) < 1), INDEPENDENT of partition, so it
            # cleanly and cheaply recovers those bjacobi-destabilised-but-solvable
            # solves. This replaces the old fgmres+asm fallback, which on this
            # operator either stalled (DIVERGED_MAX_IT), broke down (BiCGStab
            # NANORINF), or -- when it did converge -- was so expensive it caused
            # the erratic-scaling sed/sea blow-ups (e.g. P=240 sed=112 s with NO
            # failure, just costly fallback). A genuinely singular sub-block (an
            # undrained micro-region) still cannot converge; it grinds to the
            # bounded max_it (cheap mat-vecs) and degrades gracefully (zeroed)
            # for non-fatal callers, or aborts for the fatal main solve.
            ksp.setType("richardson")
            ksp.getPC().setType("none")
            # With the fgmres default primary (robust, monotone), this fallback
            # is reached only by a genuinely (near-)singular sub-region that no
            # method can converge. So bound max_it TIGHTLY: it just confirms
            # non-convergence cheaply, then degrades gracefully (zeroed -> finite
            # and bounded) for non-fatal callers. A large cap here only added a
            # grind at the partitions where the singular region appears -- and
            # since fgmres already recovers every SOLVABLE case, the fallback
            # never needs deep iteration, so 500 is ample to confirm and stop.
            ksp.setTolerances(rtol=1.0e-6, divtol=1.e20, max_it=500)
            ksp.setInitialGuessNonzero(True)
            ksp.setOptionsPrefix("flowaccfb_")
            ksp.setFromOptions()
            self._ksp_fallback = ksp

        ksp = self._ksp_fallback
        ksp.setOperators(matrix, matrix)
        ksp.solve(vector1, vector2)
        r = ksp.getConvergedReason()
        if r < 0:
            # Both the primary and fallback KSP diverged. This helper is shared
            # by many solves (flow accumulation, sediment routing, hillslope,
            # SPL, tectonics, ice). The converged reason is global (identical
            # on every rank), so every rank reaches this branch together.
            KSPReasons = self._make_reasons(petsc4py.PETSc.KSP.ConvergedReason())
            its = ksp.getIterationNumber()
            # Localize the un-converged region FIRST (one matvec). With a finite
            # RHS+matrix and a cleaned guess, a persistent failure means the
            # operator is (near-)rank-deficient on those rows -- a drainage region
            # that never reaches a sink. The nodes carrying the largest residual
            # ARE that region. Wrapped defensively so the diagnostic can never
            # itself break the run; `nbad` stays -1 (-> loud, the safe default)
            # if it cannot be computed.
            worst_id, worst_val, nbad = -1, float("nan"), -1
            # Local boolean mask (owned rows) of the un-drained cells, captured
            # so the fatal-solve recovery below can pond exactly those cells.
            bad_mask_local = None
            try:
                resid = vector1.duplicate()
                matrix.mult(vector2, resid)        # A x
                resid.aypx(-1.0, vector1)          # b - A x
                resid.abs()
                worst_id, worst_val = resid.max()  # (global index, value)
                bnorm = vector1.norm()
                thr = 1.0e-3 * bnorm if bnorm > 0.0 else 1.0e-3
                bad_mask_local = (resid.getArray() > thr).copy()  # owned rows
                nbad = int(np.count_nonzero(bad_mask_local))
                nbad = COMM.allreduce(nbad, op=MPI.SUM)
                resid.destroy()
            except Exception:
                pass
            # Every rank must agree before the mask gates a collective repair.
            have_mask = COMM.allreduce(
                bad_mask_local is not None, op=MPI.LAND
            )
            # Map the worst node's PETSc global index (partition-dependent) to
            # its INPUT-MESH id (`locIDs`, what an npz row / ParaView shows) and
            # coordinates. Only its owner rank can, so reduce: the allreduce is
            # OUTSIDE any try/guard and every rank reaches it (`r < 0` is global).
            where = np.full(4, -np.inf)
            try:
                hit = np.where((self.lgmap_col.indices == worst_id)
                               & (self.inIDs == 1))[0]
                if hit.size:
                    k = hit[0]
                    where[0] = float(self.locIDs[k])
                    where[1:] = self.lcoords[k]
            except Exception:
                pass
            COMM.Allreduce(MPI.IN_PLACE, where, op=MPI.MAX)
            worst_mesh_id = int(where[0]) if np.isfinite(where[0]) else -1
            worst_xyz = where[1:] if worst_mesh_id >= 0 else None
            # A TINY un-drained region on a non-fatal (I - W^T) solve is the
            # benign isolated-pocket / micro-cycle case (the cells just pond;
            # discharge there is clamped >=0, mass conserved) -- expected and
            # unconvergeable, so report it calmly. The fatal main solve, or a
            # large region (a real failure), gets the full loud diagnostic plus
            # the RHS/matrix-finite probe (a non-finite RHS = a NaN source to
            # hunt upstream, distinct from a convergence stall). `nbad` is global
            # (Allreduced) and `fatal` is identical on every rank, so the branch
            # is collective-consistent.
            benign = (not fatal) and (0 <= nbad <= self._undrained_benign_cap)
            # A non-fatal ROUTING solve over a small region is repaired instead
            # of discarded (see _pondRoutingRegion); global decision.
            repair = benign and route and have_mask
            repaired = False
            if repair:
                repaired = self._pondRoutingRegion(
                    matrix, vector1, vector2, bad_mask_local
                )
            # The RHS / matrix finiteness probes use Vec.norm / Mat.norm, which
            # are COLLECTIVE (each does an MPI_Allreduce). They MUST run on every
            # rank -- computing them inside `if MPIrank == 0` blocks rank 0 in the
            # Allreduce waiting for ranks that skipped it, while those ranks march
            # on to the next collective: a deadlock (and the source of the np>1
            # hang / `garbage_cleanup` MPI_ERR_BUFFER on a non-benign un-drained
            # region). `benign` is identical on every rank (`fatal` is a shared
            # arg, `nbad` is Allreduced), so this guard is collective-consistent;
            # only the print below is rank-0-local.
            rhs_finite = mat_finite = True
            if not benign:
                rhs_finite = bool(np.isfinite(vector1.norm()))
                mat_finite = bool(
                    np.isfinite(matrix.norm(petsc4py.PETSc.NormType.FROBENIUS))
                )
            # Recovery for the FATAL main discharge solve. A SMALL, finite
            # un-drained region is a knife-edge flow-routing degeneracy: a
            # near-flat region whose MFD tie-break forms a near-cycle makes
            # (I - W^T) locally singular over O(100) cells. It is exactly what a
            # restart's float32 elevation truncation -- or a different partition
            # -- perturbs away, so aborting a 55-min run over so few cells is
            # disproportionate. Instead pond those cells (local sinks: discharge
            # = their own runoff, nothing passed downstream) and KEEP the
            # converged discharge on the other ~mpoints cells (their residual is
            # <= thr). Abort ONLY on a genuine global failure: a LARGE region
            # (> the benign cap), a non-finite RHS (NaN source) / matrix, or a
            # region that could not be localized (nbad < 0 / no mask). `nbad`,
            # `rhs_finite`, `mat_finite` and the cap are all global, and `fatal`
            # is a shared arg, so `pond_fatal` is identical on every rank -> the
            # raise / pond branch is collective-consistent (no np>1 deadlock).
            pond_fatal = (
                fatal
                and rhs_finite
                and mat_finite
                and 0 <= nbad <= self._undrained_benign_cap
                and bad_mask_local is not None
            )
            _rs.record(
                self, "flow_ksp_fallback_failed", fatal=bool(fatal), nbad=nbad,
                cap=int(self._undrained_benign_cap), its=its,
                worst_mesh_id=worst_mesh_id,
                worst_xyz=None if worst_xyz is None else [float(v) for v in worst_xyz],
                outcome=("repaired" if repaired else "benign" if benign
                         else "ponded" if pond_fatal
                         else "abort" if fatal else "zeroed"),
                rhs_finite=rhs_finite, mat_finite=mat_finite,
            )
            if MPIrank == 0:
                if repaired:
                    print(
                        "[flow] routing solve: %d un-drained cell(s) made local "
                        "sinks (%d round(s)) and the rest re-solved (trapped "
                        "volume kept)" % self._pondInfo,
                        flush=True,
                    )
                elif benign:
                    # Say what actually happens: a non-fatal solve's result is
                    # DISCARDED (zeroed below), not ponded. Until 2026-11 this
                    # read "left as local sinks (benign: they pond, mass
                    # conserved)", which hid a sediment flux zeroed every step.
                    print(
                        "[flow] non-fatal routing solve did not converge "
                        "(%d un-drained cell(s) localised): its result is "
                        "discarded (zeroed) this time step" % nbad,
                        flush=True,
                    )
                elif pond_fatal:
                    print(
                        "[flow] main discharge solve: %d un-drained cell(s) "
                        "ponded as local sinks (recovered, mass conserved) -- "
                        "knife-edge routing degeneracy, continuing" % nbad,
                        flush=True,
                    )
                else:
                    print(
                        "KSP (richardson/none fallback) failed to converge after",
                        its,
                        "iterations with reason:",
                        KSPReasons.get(r, r),
                        "(RHS finite: %s, matrix finite: %s)"
                        % (rhs_finite, mat_finite),
                        flush=True,
                    )
                    if nbad >= 0:
                        print(
                            "  [flowKSP] worst residual %.3e at input-mesh node "
                            "%d (xyz %s; PETSc global row %d); "
                            "%d nodes exceed 1e-3*||b|| (the un-drained region) "
                            "vs a benign cap of %d — raise it with "
                            "GOSPL_UNDRAINED_CAP to pond this region instead"
                            % (worst_val, worst_mesh_id,
                               "n/a" if worst_xyz is None else
                               "(%.6g, %.6g, %.6g)" % tuple(worst_xyz),
                               worst_id, nbad, self._undrained_benign_cap),
                            flush=True,
                        )
            if fatal and not pond_fatal:
                # Genuine global failure of the main flow-accumulation discharge
                # solve (large un-drained region, non-finite RHS/matrix, or
                # un-localizable): a zero/garbage discharge here would silently
                # feed a no-river state into the erosion/sediment routines, so
                # abort. Raising on every rank is collective -> no deadlock.
                raise RuntimeError(
                    "Flow-accumulation KSP failed to converge (reason %s) after "
                    "%d iterations; aborting rather than continuing with zero "
                    "discharge." % (KSPReasons.get(r, r), its)
                )
            if pond_fatal:
                # Pond the un-drained cells in place; keep the rest of the
                # (converged) discharge. A local sink accumulates only its own
                # runoff b_i (already >= 0) and passes nothing downstream, so a
                # spurious null-space blow-up there can't leak into erosion.
                #
                # Pond two sets: (1) the residual-flagged cells (`bad_mask_local`
                # -- where the near-cycle imbalance shows up), AND (2) any cell
                # whose discharge exceeds the TOTAL domain runoff `Sum(b)`. The
                # latter is a hard physical bound (no cell can drain more water
                # than exists) that catches the self-consistent-but-inflated
                # interior of a cycle, which balances locally (small residual, so
                # (1) misses it) yet holds an unphysical b/eps discharge. The
                # global outlet sits at ~Sum(b) and is (correctly) not flagged.
                # `vector1.sum()` is collective (all ranks); the array ops are
                # rank-local.
                total_runoff = float(vector1.sum())
                arr = vector2.getArray()
                b = vector1.getArray()
                pond = bad_mask_local.copy()
                if total_runoff > 0.0:
                    pond |= arr > total_runoff
                arr[pond] = np.maximum(b[pond], 0.0)
                vector2.setArray(arr)
            elif not repaired:
                # Auxiliary / iterative-cascade (non-fatal) solves degrade
                # gracefully: drop this solve's contribution (zero) and continue.
                vector2.set(0.0)
        safe_garbage_cleanup()

        return vector2

    def _solve_KSP(self, guess, matrix, vector1, vector2, fatal=False, seed=False,
                   route=None, dag=None):
        """
        PETSc *scalable linear equations solvers* (**KSP**) component provides Krylov subspace iterative method and a preconditioner. Here, flow accumulation solution is obtained using PETSc Richardson solver (`richardson`) with block Jacobian preconditioning (`bjacobi`).

        .. note::

            The solver choice was made based on the convergence results from `Richardson et al. (2014) <https://agupubs.onlinelibrary.wiley.com/doi/full/10.1002/2013WR014326>`_ but can be changed if better solver and preconditioner combinations are found.

        Using such iterative method allows for an initial guess to be provided. When this initial guess is close to the solution, the number of iterations required for convergence dramatically decreases. Here the flow discharge solution from previous time step can be passed as an initial `guess` to the solver as discharge often exhibits little change between successive time intervals.

        :arg guess: Boolean specifying if the iterative KSP solver initial guess is nonzero (when provided it corresponds to the previous flow discharge values).
        :arg matrix: PETSc sparse matrix used by the KSP solver composed of diagonal terms set to unity (identity matrix) and off-diagonal terms (weights between 0 and 1). The weights are calculated based on the number of downslope neighbours (based on the chosen number of flow direction directions) and are proportional to the slope.
        :arg vector1: PETSc vector corresponding to the local volume of water available for runoff during a given time step (*e.g.* voronoi area times local precipitation rate).
        :arg vector2: PETSc vector corresponding to the unknown flow discharge values.
        :arg route: the system is an ``(I - W^T)`` ROUTING solve, so a failed
            primary may be rescued with exact block factors (`_solveIDAExact`,
            sticky for the rest of the run) before the bounded fallback.
            Defaults to ``seed`` (every seeded solve is a routing solve). The
            upstream-integration sediment solves (`sedplex._getSedFlux`) pass
            ``route=True`` without a seed: without the rescue, on a fine global
            mesh (long drainage chains) the primary fails, the 500-iteration
            fallback cannot reach the chain ends, and the whole sediment flux
            is zeroed every step (no sediment load, no deposition).

        :arg dag: try the drainage-order solve first (`_DAGBlockPC`) on a
            matrix whose off-diagonal graph is acyclic: every routing solve,
            and the SPL erosion matrix and the other ``fMati`` integrations
            (which pass ``dag=True`` without the routing rescue/repair).
            Defaults to ``routing``. A matrix with a cycle uses the usual path.

        :return: vector2 PETSc vector of the new flow discharge values
        """

        routing = seed if route is None else bool(route)
        use_dag = routing if dag is None else bool(dag)
        self._routingPond = None

        if self._ksp_main is None:
            ksp = petsc4py.PETSc.KSP().create(PCOMM)
            # Primary solver + preconditioner (override via env GOSPL_FLOW_KSP /
            # GOSPL_FLOW_PC). The (I - W^T) matrix is ill-conditioned (rho ~ 1
            # from long flat drainage chains) so it NEEDS acceleration: bjacobi
            # provides it. The historical choice was STATIONARY Richardson, but
            # its per-rank blocks DESTABILISE at some partitions (spectral radius
            # > 1 -> diverge -> slow fallback -> erratic scaling). 'fgmres'
            # minimises the residual monotonically so it CANNOT diverge that way,
            # while still benefiting from bjacobi -- validated fast AND stable at
            # every rank count (e.g. P=240: 180s -> 50s, no fallback). So
            # 'fgmres'+'bjacobi' is now the default; 'richardson' remains
            # available via the env var.
            flow_ksp = os.environ.get("GOSPL_FLOW_KSP", "fgmres")
            flow_pc = os.environ.get("GOSPL_FLOW_PC", "bjacobi")
            ksp.setType(flow_ksp)
            ksp.getPC().setType(flow_pc)
            if MPIrank == 0:
                print(
                    "[flow] primary KSP: %s + %s" % (flow_ksp, flow_pc),
                    flush=True,
                )
            # Iteration budget. fgmres (the default) converges the well-posed
            # bulk in O(100s) of passes; a tiny singular sub-region (a few
            # genuinely undrained nodes) can NEVER reach rtol, so without a bound
            # fgmres grinds the full budget failing to fix just those nodes --
            # the residual sed/sea blow-ups at some partitions. Cap it modestly:
            # the bulk is solved well within 5000 and the result is accepted as
            # best-effort on max_it (see _solve_KSP). Stationary Richardson (the
            # GOSPL_FLOW_KSP=richardson escape hatch) propagates one hop/pass, so
            # it still needs the larger ~longest-flow-path budget.
            self._primary_max_it = 100000 if flow_ksp == "richardson" else 5000
            ksp.setTolerances(rtol=self.rtol, max_it=self._primary_max_it)
            # Shift zero/negative pivots in the per-rank ILU sub-solver so the
            # block-Jacobi PCSetUp cannot fail (DIVERGED_PCSETUP_FAILED) on a
            # degenerate / ocean-only partition at higher rank counts. Scoped
            # by an options prefix so it touches only this solver.
            ksp.setOptionsPrefix("flowacc_")
            petsc4py.PETSc.Options()["flowacc_sub_pc_factor_shift_type"] = "nonzero"
            ksp.setFromOptions()
            ksp.addConvergenceTest(self._kspStallTest)
            self._ksp_main = ksp

        ksp = self._ksp_main
        if guess:
            ksp.setInitialGuessNonzero(True)
            # Cold-start seed (opt-in via seed=True). Applies ONLY to solves on
            # the substochastic (I - W^T) flow matrix (flow accumulation +
            # downstream water/sediment routing), where the solution satisfies
            # x = b + W^T x >= b element-wise, so the RHS b is a valid lower
            # bound. On a cold start (no previous-step solution, vector2 == 0)
            # Richardson would otherwise propagate the solution one hop per
            # iteration over the full network and exceed max_it on a high-
            # resolution global mesh. Do NOT enable for other systems
            # (hillslope/SPL/tectonics/ice) where b is not a valid lower bound.
            if seed and vector2.norm() == 0.0:
                vector1.copy(vector2)
            # Guard against a stale warm-start guess. Several callers pass a
            # scratch Vec (`tmp`, `tmp1`) as the solution and so start from
            # whatever the last kernel left in it. A guess whose residual is
            # larger than a zero guess's (||b - A x0|| > ||b||) can only hurt:
            # with a big enough one the KSP declares DIVERGED_DTOL before its
            # first iteration (_glacialMeltwater did, every first step). Reset
            # it to the lower bound b for (I - W^T) routing solves, else to 0.
            # Collective (every rank calls _solve_KSP); one matvec per call.
            self._warmStartGuard(matrix, vector1, vector2, seed)
        else:
            # guess=False is a ZERO initial guess. The KSP is cached, so a
            # flag set by an earlier warm-started call would otherwise stay on
            # and start this solve from whatever the solution Vec holds: the
            # per-species river routing started silica (no source) from the
            # carbonate solution (~1e14) and left ~1e-4 of noise at the
            # relative tolerance, different on every partition (2026-11-24).
            ksp.setInitialGuessNonzero(False)
        # Cap the iteration budget per call: the fatal flow-accumulation solve
        # keeps the full primary budget (it must converge); the non-fatal IDA
        # cascade solves (seed=True) are capped so a near-singular cell can't
        # grind the full budget before the bounded fallback. seed=False solves
        # (hillslope/SPL/tectonics/ice) keep the full budget.
        ksp.setTolerances(
            rtol=self.rtol,
            max_it=(self._cascade_max_it if (seed and not fatal)
                    else self._primary_max_it),
        )
        ksp.setOperators(matrix, matrix)
        key = "fatal" if fatal else ("cascade" if seed else ("route" if routing else "other"))
        r = None
        if use_dag and self._dag_on and self._ida_exact_allowed and not (
                routing and self._ida_exact):
            # Drainage-order solve first (docs/DESIGN_DAG_SOLVER.md, phase D2):
            # exact block inverses by one sweep, so the routing system needs
            # one iteration serially and about one per partition crossing in
            # parallel. None when a block has a cycle: the ILU primary below.
            # `_solveIDAExact` always warm-starts from the solution Vec, so a
            # zero-guess call (guess=False) zeroes it first. Without this the
            # drainage-order solve started from whatever the Vec held: the
            # per-lithology routing (`_routeLithologies`) started each
            # lithology from the previous one's flux, which left noise at the
            # solve tolerance and, for a lithology with no source yet, failed
            # the true-residual test every step (2026-12-03).
            if not guess:
                vector2.set(0.0)
            r = self._solveIDAExact(matrix, vector1, vector2, key, dag_only=True)
            if r is not None and r < 0:
                # Not solved (true residual too large): the usual path below.
                vector1.copy(vector2)                 # clean lower-bound guess
                r = None
        if r is not None:
            pass
        elif routing and self._ida_exact:
            # Sticky: an earlier routing solve in this run needed the exact
            # rescue, so go straight to it (the primary would grind first).
            if not guess:
                vector2.set(0.0)              # zero initial guess, as above
            r = self._solveIDAExact(matrix, vector1, vector2, key)
        else:
            self._stall_on = routing and self._ida_exact_allowed
            self._stall_hist = {}
            self._stalled = False
            try:
                ksp.solve(vector1, vector2)
            finally:
                self._stall_on = False
            r = ksp.getConvergedReason()
            _rs.count_ksp(self, key, ksp.getIterationNumber(), r)
            if self._stalled:
                _rs.record(self, "flow_ksp_stall", solve=key,
                           its=int(ksp.getIterationNumber()))
            if r >= 0 and routing and not self._trueResidualOK(
                matrix, vector1, vector2
            ):
                # A "converged" primary on a singular routing block (a closed
                # flow cycle): fgmres + shifted ILU can stop with a converged
                # reason while the iterate is a null-space blow-up (2e13 on a
                # 2-cell cycle). Treat it as failed so it is rescued/repaired.
                r = -100
            if r < 0 and routing and self._ida_exact_allowed:
                # Rescue a failed ROUTING solve exactly before treating it as
                # un-drainable. On a long single-file drainage chain (a wide
                # plateau: 733 cells to the outlet on implicit_timestepping)
                # the system is perfectly well posed, but fgmres(30) + ILU in
                # mesh order needs ~a path length of iterations and runs out;
                # the bounded fallback then ZEROED the solve. Exact local
                # factors solve the DAG-structured blocks directly.
                vector1.copy(vector2)                 # clean lower-bound guess
                r = self._solveIDAExact(matrix, vector1, vector2, key)
                if r >= 0:
                    self._ida_exact = True
                    _rs.record(self, "flow_ksp_exact_rescue", solve=key,
                               its=int(self._ksp_exact_last.getIterationNumber()))
                    if MPIrank == 0 and self.verbose:
                        print(
                            "[flow] routing solve did not converge with the "
                            "primary KSP; solved with exact block factors "
                            "(%d its). Using them for the rest of the run."
                            % self._ksp_exact_last.getIterationNumber(),
                            flush=True,
                        )
        if r < 0:
            # The primary failed (max_it on a near-singular sub-region, or a
            # genuine breakdown). Do NOT accept the iterate: on a near-singular
            # system the SOLUTION is unbounded (huge null-space component) even
            # when the residual looks small, so accepting fgmres's best-effort
            # injects huge values that compound through the cascade (the 1e29
            # blow-up). Restart the fallback from a clean, BOUNDED guess -- the
            # seed lower-bound b for seeded solves, else a finite warm iterate
            # (drop a non-finite one) -- and let the bounded fallback finish (it
            # zeroes a non-convergent solve, keeping everything finite).
            if seed or routing:
                vector1.copy(vector2)
            elif not np.isfinite(vector2.norm()):
                vector2.set(0.0)
            vector2 = self._solve_KSP2(matrix, vector1, vector2, fatal=fatal,
                                       route=routing)
        safe_garbage_cleanup()

        return vector2

    def _pondRoutingRegion(self, matrix, vector1, vector2, bad):
        """
        Repair a non-fatal ``(I - W^T)`` routing solve that failed on a SMALL
        un-drainable region (a flow cycle or closed pocket) instead of
        discarding it.

        Cells of the region become local sinks: their columns are removed from
        the operator (nothing flows out of them; their diagonal stays 1), which
        makes the system non-singular, and it is re-solved with the exact
        solver. Every other cell gets its correct routed value; a sink keeps
        its own source plus what flows into it from outside the region, and
        that volume is stored in ``self._routingPond`` (owned rows) so the
        sediment cascade can deposit it in place (`_takeRoutingPond`).

        The region starts from ``bad`` (owned rows above the loose residual
        threshold of `_solve_KSP2`; may be empty) and grows over a few rounds:
        after each failed re-solve, cells whose residual exceeds the solver's
        own acceptance level (``1e2 * rtol * ||b||``) are added. That covers a
        cycle whose inflow is small next to ``||b||`` (it fails the KSP but
        flags no cell at the loose threshold: the "0 un-drained cell(s)" case)
        and a cycle only partly flagged at first. It stops when the region
        would exceed the benign cap. Zeroing the whole solve instead would, on
        a 10 km global run (G 0.1-0.2), drop a full pass of the continental
        sediment cascade for one cycle (a quarter of that step's sediment).

        Collective. Returns True when a re-solve converged (global); on
        failure the caller zeroes the solve as before.
        """
        comm = COMM
        mask = np.asarray(bad, dtype=bool).copy()
        bnorm = vector1.norm()
        tight = 1.0e2 * self.rtol * max(bnorm, 1.0e-300)
        resid = vector1.duplicate()
        ok = False
        rounds = 0
        for rounds in range(1, 5):
            keep = np.ones(len(mask))
            keep[mask] = 0.0
            d = vector1.duplicate()
            d.setArray(keep)
            e = vector1.duplicate()
            e.setArray(1.0 - keep)
            M = matrix.duplicate(copy=True)
            M.diagonalScale(R=d)                 # drop the sinks' columns
            M.setDiagonal(e, addv=petsc4py.PETSc.InsertMode.ADD_VALUES)
            vector1.copy(vector2)
            if self._ida_exact_allowed:
                r = self._solveIDAExact(M, vector1, vector2, "pond",
                                        keep_iterate=True)
            else:
                ksp = self._ksp_main
                ksp.setOperators(M, M)
                ksp.solve(vector1, vector2)
                r = ksp.getConvergedReason()
            if r >= 0:
                ok = True
            else:
                M.mult(vector2, resid)
                resid.aypx(-1.0, vector1)        # b - M x
                ra = np.abs(resid.getArray())
                grow = (ra > tight) | ~np.isfinite(ra)
                grow &= ~mask
                n_new = comm.allreduce(int(np.count_nonzero(grow)), op=MPI.SUM)
                n_tot = comm.allreduce(
                    int(np.count_nonzero(mask | grow)), op=MPI.SUM
                )
                mask |= grow
            M.destroy()
            d.destroy()
            e.destroy()
            if ok or n_new == 0 or n_tot > self._undrained_benign_cap:
                break
        resid.destroy()
        self._pondInfo = (
            comm.allreduce(int(np.count_nonzero(mask)), op=MPI.SUM), rounds
        )
        self._reportRoutingRegion(matrix, vector1, vector2, mask)
        if not ok:
            if MPIrank == 0:
                print(
                    "[flow] routing repair failed after %d round(s) (%d cell(s) "
                    "made sinks); the solve is discarded (zeroed)"
                    % (rounds, self._pondInfo[0]),
                    flush=True,
                )
            return False
        arr = np.zeros(len(mask))
        arr[mask] = vector2.getArray()[mask]
        self._routingPond = arr              # owned rows; mapped on take
        return True

    def _reportRoutingRegion(self, matrix, vector1, vector2, mask, nmax=40):
        """
        Diagnostic for a routing solve that needed the pond repair: print the
        flagged cells so the un-drainable structure can be found on the input
        mesh. One line per cell (up to ``nmax``, rank 0): input-mesh id,
        lon/lat (sphere) or x/y (flat), elevation, depression-filled and
        sediment-filled surfaces, pit id, pit-sink flag, the system's source
        ``b`` and solution ``x``, and the cell's UPSTREAM donors from its matrix
        row (``-A_ij = W_ji``: input-mesh id and weight), which is where a flow
        cycle shows up. Collective (one gather). Only for mesh-sized systems.
        """
        comm = COMM
        if vector1.getSize() != self.hGlobal.getSize():
            return
        lines = []
        try:
            rstart, _ = matrix.getOwnershipRange()
            l2g = self.lgmap_col.indices
            g2l = {int(g): k for k, g in enumerate(l2g)}
            h = self.hLocal.getArray()
            fill = getattr(self, "lFill", None)
            sedf = getattr(self, "sedFilled", None)
            pit = getattr(self, "pitIDs", None)
            sink = getattr(self, "lsink", None)
            ba = vector1.getArray()
            xa = vector2.getArray()
            for j in np.where(mask)[0][:nmax]:
                gi = rstart + int(j)
                k = g2l.get(gi)
                if k is None:
                    continue
                c = self.lcoords[k]
                if getattr(self, "flatModel", False):
                    where = "x %.0f y %.0f" % (c[0], c[1])
                else:
                    r = np.linalg.norm(c)
                    where = "lon %.3f lat %.3f" % (
                        np.degrees(np.arctan2(c[1], c[0])),
                        np.degrees(np.arcsin(c[2] / r)),
                    )
                cols, vals = matrix.getRow(gi)
                donors = []
                for cc, vv in zip(cols, vals):
                    if int(cc) == gi or vv == 0.0:
                        continue
                    kk = g2l.get(int(cc))
                    mid = int(self.locIDs[kk]) if kk is not None else -1
                    donors.append("%d:%.3g" % (mid, -vv))
                lines.append(
                    "  node %d %s z %.3f fill %s sedfill %s pit %s sink %s "
                    "b %.4g x %.4g donors [%s]" % (
                        int(self.locIDs[k]), where, h[k],
                        "%.3f" % fill[k] if fill is not None else "-",
                        "%.3f" % sedf[k] if sedf is not None else "-",
                        int(pit[k]) if pit is not None else "-",
                        bool(sink[k]) if sink is not None else "-",
                        ba[j], xa[j], " ".join(donors),
                    )
                )
        except Exception as exc:              # diagnostics must never break a run
            lines = ["  (diagnostic failed on this rank: %s)" % exc]
        allines = comm.gather(lines, root=0)
        if MPIrank == 0:
            flat = [ln for part in allines for ln in part]
            print("[flow] routing repair region (%d cell(s), first %d):"
                  % (self._pondInfo[0], min(len(flat), nmax)), flush=True)
            for ln in flat[:nmax]:
                print(ln, flush=True)

    def _takeRoutingPond(self):
        """
        Return and clear the volume trapped by the last routing solve's pond
        repair (local array, owned nodes only), or None. The flag is set by a
        global decision, so every rank gets an array or every rank gets None;
        collective when it is not None. Only for solves on mesh-sized
        (DM) vectors.
        """
        pond = self._routingPond
        self._routingPond = None
        if pond is None:
            return None
        if self._pondG is None:
            self._pondG = self.hGlobal.duplicate()
            self._pondL = self.hLocal.duplicate()
        self._pondG.setArray(pond)
        self.dm.globalToLocal(self._pondG, self._pondL)  # collective
        return self._pondL.getArray() * self.inIDs

    def _trueResidualOK(self, matrix, vector1, vector2):
        """
        True when ``||b - A x|| <= 1e2 * rtol * ||b||`` and finite: the same
        acceptance test the exact rescue applies. Collective (one matvec, two
        norms).
        """
        work = getattr(self, "_kspWork", None)
        if work is None or work.getSize() != vector1.getSize():
            if work is not None:
                work.destroy()
            work = vector1.duplicate()
            self._kspWork = work
        matrix.mult(vector2, work)
        work.aypx(-1.0, vector1)
        rnorm, bnorm = work.norm(), vector1.norm()
        return bool(np.isfinite(rnorm)
                    and rnorm <= 1.0e2 * self.rtol * max(bnorm, 1.0e-300))

    def _warmStartGuard(self, matrix, vector1, vector2, seed):
        """
        Reset ``vector2`` if, as a starting guess, it is worse than zero:
        ``||b - A x0|| > ||b||``. Collective. Uses a cached work Vec (rebuilt
        when the system size changes).
        """
        work = getattr(self, "_kspWork", None)
        if work is None or work.getSize() != vector1.getSize():
            if work is not None:
                work.destroy()
            work = vector1.duplicate()
            self._kspWork = work
        matrix.mult(vector2, work)
        work.aypx(-1.0, vector1)                     # b - A x0
        bnorm = vector1.norm()
        rnorm = work.norm()
        if not np.isfinite(rnorm) or rnorm > bnorm:
            if seed:
                vector1.copy(vector2)
            else:
                vector2.set(0.0)
            _rs.record(self, "ksp_stale_guess_reset", seed=bool(seed),
                       ratio=float(rnorm / bnorm) if bnorm > 0 else -1.0)

    def _kspStallTest(self, ksp, its, rnorm):
        """
        Extra convergence test of the primary KSP (added after PETSc's
        default): stop a ROUTING solve that has stalled, so it goes to the
        exact block-factor rescue (`_solveIDAExact`) at once instead of after
        the whole ``_primary_max_it`` budget.

        On a long single-file drainage chain (a nearly flat, pre-filled
        surface) fgmres(30) + ILU in mesh order cannot carry information
        along the chain: on a 500k-node square filled with a 0.1 mm gradient
        the residual fell by 2 % in 150 iterations and then not at all, at ~2 s
        an iteration, so the 5000-iteration budget took hours before the
        rescue. The solve is declared stalled when, after
        ``STALL_WINDOW`` iterations, the residual is above
        ``STALL_FACTOR`` times its value ``STALL_WINDOW`` iterations earlier.
        A converging solve gains far more than that over 120 iterations (the
        bulk converges in O(100) iterations), so it is not stopped. ``rnorm``
        is a global norm, so every rank stops together. Only active while
        ``self._stall_on`` (routing solves with the rescue allowed).

        :return: ``STALL_REASON`` (a divergence) to stop, else 0.
        """
        if not self._stall_on:
            return 0
        h = self._stall_hist
        h[its] = float(rnorm)
        old = h.get(its - STALL_WINDOW)
        if old is not None and rnorm > STALL_FACTOR * old:
            self._stalled = True
            return STALL_REASON
        return 0

    def _solveIDAExact(self, matrix, vector1, vector2, key, keep_iterate=False,
                       dag_only=False):
        """
        Solve an ``(I - W^T)`` routing system with EXACT per-rank block
        factors: ``fgmres`` + ``bjacobi`` with an ``lu`` sub-solver
        (``flowaccx_`` prefix, cached as ``self._ksp_exact``).

        Why it works where the primary does not: with the drainage graph
        acyclic, each rank's diagonal block is a permuted triangular matrix, so
        its LU factors are cheap (little fill) and exact, and the Krylov method
        only has to propagate information across PARTITION seams: 1 iteration
        serially, O(10) at np=4, against roughly one iteration per cell along
        the longest flow path for ILU in mesh order. It costs more than ILU
        when paths are short (multi-direction routing on rough terrain), which
        is why it is a rescue + sticky switch rather than the default.

        A genuinely singular region (a cycle or closed pocket) still fails here
        and continues to the bounded fallback (`_solve_KSP2`), which ponds or
        zeroes it.

        With ``self._dag_on`` (default) the block factors are replaced by a
        sweep in drainage order (`_DAGBlockPC`: the same exact block inverse,
        O(nnz) instead of an LU factorisation, ~3x to 10x cheaper) whenever no
        rank's block has a cycle (a global ``LAND``); a block with a cycle
        uses the LU factors. With ``dag_only`` a block with a cycle
        returns ``None`` without solving (the caller keeps its own path).

        Collective. Returns the converged reason (global), or ``None``.
        """
        ksp = None
        if self._dag_on:
            if self._dag_pc is None:
                self._dag_pc = _DAGBlockPC()
            acyclic = COMM.allreduce(
                bool(self._dag_pc.prepare(matrix)), op=MPI.LAND)
            if acyclic:
                if self._ksp_dag is None:
                    kd = petsc4py.PETSc.KSP().create(PCOMM)
                    kd.setType("fgmres")
                    pc = kd.getPC()
                    pc.setType("python")
                    pc.setPythonContext(self._dag_pc)
                    kd.setOptionsPrefix("flowdag_")
                    kd.setTolerances(rtol=self.rtol, max_it=self._cascade_max_it)
                    kd.setFromOptions()
                    self._ksp_dag = kd
                ksp = self._ksp_dag
        if ksp is None and dag_only:
            return None
        if ksp is None and self._ksp_exact is None:
            ksp = petsc4py.PETSc.KSP().create(PCOMM)
            ksp.setType("fgmres")
            ksp.getPC().setType("bjacobi")
            ksp.setOptionsPrefix("flowaccx_")
            opts = petsc4py.PETSc.Options()
            if not opts.hasName("flowaccx_sub_pc_type"):
                opts["flowaccx_sub_pc_type"] = "lu"
            if not opts.hasName("flowaccx_sub_pc_factor_shift_type"):
                opts["flowaccx_sub_pc_factor_shift_type"] = "nonzero"
            ksp.setTolerances(rtol=self.rtol, max_it=self._cascade_max_it)
            ksp.setFromOptions()
            self._ksp_exact = ksp
        if ksp is None:
            ksp = self._ksp_exact
        self._ksp_exact_last = ksp
        ksp.setInitialGuessNonzero(True)
        ksp.setOperators(matrix, matrix)
        ksp.solve(vector1, vector2)
        r = ksp.getConvergedReason()
        if r >= 0:
            # Accept a rescue only if the TRUE residual is small. On a
            # genuinely singular block (a closed 2-cycle, an inconsistent
            # right-hand side) a Krylov method can stop with a "converged"
            # reason (e.g. a happy breakdown) without solving anything; the
            # sticky switch would then lock in a wrong answer for the rest of
            # the run (seen on ubuntu CI, not on macOS). Collective.
            work = getattr(self, "_kspWork", None)
            if work is None or work.getSize() != vector1.getSize():
                if work is not None:
                    work.destroy()
                work = vector1.duplicate()
                self._kspWork = work
            matrix.mult(vector2, work)
            work.aypx(-1.0, vector1)                 # b - A x
            rnorm, bnorm = work.norm(), vector1.norm()
            if not np.isfinite(rnorm) or rnorm > 1.0e2 * self.rtol * max(bnorm, 1e-300):
                r = -100                             # not actually solved
        _rs.count_ksp(self, key + ("_dag" if ksp is self._ksp_dag else "_exact"),
                      ksp.getIterationNumber(), r)
        if r < 0 and not keep_iterate:
            # Leave a clean, bounded guess for the fallback.
            vector1.copy(vector2)
        return r

    def matrixFlow(self, flowdir, dep=None):
        """
        This function defines the flow direction matrices.

        .. note::

            The matrix is built incrementally looping through the number of flow direction paths defined by the user. It proceeds by assembling a local Compressed Sparse Row (**CSR**) matrix to a global PETSc matrix.

            When setting up the flow matrix in PETSc, we preallocate the non-zero entries of the matrix before starting filling in the values. Using PETSc sparse matrix storage scheme has the advantage that matrix-vector multiplication is extremely fast.

        The matrix coefficients consist of weights (comprised between 0 and 1) and calculated based on the number of downslope neighbours and proportional to the slope.

        :arg flow: boolean to compute matrix for either downstream water or sediment transport
        :arg dep: deposition flux coefficient in case where the sediment transport/deposition term is considered.
        """

        if dep is None:
            wght = self.wghtVal
        else:
            wght = np.multiply(self.wghtVal, dep.reshape((len(dep), 1)))
        rcv = self.rcvID[:, :flowdir]
        nodes = np.arange(self.lpoints)
        data = -wght[:, :flowdir]
        data = np.where(rcv.astype(np.int64) == nodes[:, None], 0.0, data)
        self.fMat = self._receiverMatrix(np.ones(self.lpoints), rcv, data)
        indptr = None

        if self.memclear:
            del data, indptr, nodes
            gc.collect()

        # Store flow accumulation matrix
        self.fMat.transpose()
        safe_garbage_cleanup()

        return

    def _routingSurface(self, h, tol=FILL_LEVEL_TOL):
        """
        Surface used to route flow: ``h``, except that a cell within ``tol``
        (1 nm) of its depression-filled surface ``lFill`` takes ``lFill``.

        ``lFill`` comes back from the shifted-frame fill with 1-ulp noise
        (``pitfilling._unshiftFill``). The flat router (`_dirFlats`) works on
        ``lFill`` and MFD on ``h``, so on a flat a cell 1 ulp above its
        ``lFill`` was MFD-routed back to the flat cell that the flat router
        had sent to it: closed 2-cell cycles, singular routing systems and
        discarded sediment-cascade passes (10 km global run, 150 m DEM
        plateaus). With the two rules reading the same values on flats, a
        cycle is impossible: a flat cell i is sent to c only if
        lFill(c) <= lFill(i), and c can MFD back only if its routing value
        exceeds lFill(i), which needs h(c) more than ``tol`` above lFill(c),
        but lFill >= h up to round-off. Element-wise on halo-synced arrays.
        """
        lf = getattr(self, "lFill", None)
        if lf is None or lf.shape != np.shape(h):
            return h
        close = np.abs(h - lf) <= tol
        if not close.any():
            return h
        hr = np.array(h, dtype=np.float64, copy=True)
        hr[close] = lf[close]
        return hr

    def _buildFlowDirection(self, h, down=True, matrix=True):
        """
        This function builds from neighbouring slopes the flow directions. It calls a fortran subroutine that locally computes for each vertice:

        - the indices of receivers (downstream) nodes depending on the desired number of flow directions (SFD to MFD).
        - the distances to the receivers based on mesh resolution.
        - the associated weights calculated based on the number of receivers and proportional to the slope.

        :arg h: elevation in the form of a Numpy Array
        :arg down: boolean to indicate whether the filled elevation needs to be considered or not.
        :arg matrix: also assemble the flow matrix ``self.fMat`` (False: the
            receiver arrays only, for the sediment sweep through depressions)
        """

        # Get open marine regions
        self.seaID = np.where(self.lFill <= self.sealevel)[0]

        # Route on a surface consistent with the flat directions (see
        # _routingSurface): round-off between h and lFill must not create
        # slopes the flat router cannot see.
        h = self._routingSurface(h)

        # Define multiple flow directions for unfilled elevation.
        # `self.gid` is the per-node global ID; passed in to make the
        # slope-tie-break in mfdreceivers deterministic across MPI
        # decompositions (see fortran/functions.F90 and AGENTS.md).
        self.donRcvs, self.distRcv, self.wghtVal = mfdreceivers(
            self.flowDir, self.flowExp, h, self.sealevel, self.gid
        )

        self.rcvID = self.donRcvs.copy()
        self.rcvID[self.ghostIDs, :] = -1
        self.distRcv[self.ghostIDs, :] = 0
        self.wghtVal[self.ghostIDs, :] = 0

        if down:
            sum_weight = np.sum(self.wghtVal, axis=1)
            ids = (
                (h == self.lFill)
                & (self.pitIDs > -1)
                & (self.flatDirs > -1)
                & (sum_weight == 0.0)
            )
            ids = ids.nonzero()[0]
            self.rcvID[ids, :] = np.tile(ids, (self.flowDir, 1)).T
            self.rcvID[ids, 0] = self.flatDirs[ids]
            self.wghtVal[ids, :] = 0.0
            self.wghtVal[ids, 0] = 1.0

        # Set draining-border nodes (open / fixed outlets only — `outletIDs`
        # excludes true-wall edges so those behave as interior, retaining flow
        # and letting sediment deposit against them).
        if self.flatModel:
            self.rcvID[self.outletIDs, :] = np.tile(self.outletIDs, (self.flowDir, 1)).T
            self.distRcv[self.outletIDs, :] = 0.0
            self.wghtVal[self.outletIDs, :] = 0.0

        # Get local nodes with no receivers as boolean array
        sum_weight = np.sum(self.wghtVal, axis=1)
        lsink = sum_weight == 0.0

        # We don't consider open sea nodes and draining borders as sinks (wall
        # edges ARE allowed to be sinks so deposition contains the sediment).
        lsink[self.outletIDs] = False
        lsink[self.seaID] = False
        lsink = lsink.astype(int) * self.inIDs

        self.lsink = lsink == 1

        if matrix:
            self.matrixFlow(self.flowDir)

        return

    def _potentialLakeEvap(self):
        """
        Per-pit evaporation volume (m^3) for one timestep with the lake full
        to its sill (the whole depression): the budget a lake must exceed to
        spill. A lake that spills covers its sill area, so this is the right
        surface for the spill test; a closed lake's level is set separately
        (``_equilibriumLakeLevel``).

        Surface = Σ larea over cells with pitIDs >= 0 (the lake's potential
        extent at spillover). Each cell contributes the evaporation it has not
        already lost to the channel (or losing-stream) evaporation of the same
        call, ``max(E * larea - taken, 0)``, so a lake cell never evaporates
        more than ``E * larea`` in total (it evaporated up to twice that). The `inIDs == 1` mask prevents MPI halo
        double-counting; the per-pit total is then Allreduce-summed across
        ranks so every rank ends up with the same evap budget array.

        See DESIGN_EVAPORATION.md §1 D3 and the technical guide
        (``flow.rst``, Evaporation, lakes and endorheic basins).

        :return: numpy array of shape (nbpits,) with per-pit evap m^3
        """
        out = np.zeros(len(self.pitParams), dtype=np.float64)
        if self.evapVal is None:
            return out
        isPitCell = (self.pitIDs >= 0) & (self.inIDs == 1)
        if isPitCell.any():
            # Only what the cell has not evaporated yet: the channel loss (or,
            # in losing-stream mode, the sink taken from the passing water)
            # already removed part of each cell's E * area from its own rain.
            # Debiting the full E * area again evaporated up to twice E over a
            # lake, so a wet basin (P > E) never filled and spilled.
            taken = getattr(self, "_evapTaken", None)
            cap = self.evapVal * self.larea
            if taken is not None:
                cap = np.maximum(cap - taken, 0.0)
            cellEvap = cap * self.dt
            grp = npi.group_by(self.pitIDs[isPitCell])
            uIDs = grp.unique
            _, vol = grp.sum(cellEvap[isPitCell])
            ids = uIDs > -1
            out[uIDs[ids]] = vol[ids]
        COMM.Allreduce(MPI.IN_PLACE, out, op=MPI.SUM)
        return out

    def _lakeEvapCurve(self, hl):
        """
        Net lake evaporation (m^3 over the step) of each depression when its
        water stands at each level of its depth-volume table
        (``filled_lvl``, 5 levels from the bottom to the sill): the sum over
        its cells lying below that level of what they have not already
        evaporated (``max(E * larea - taken, 0) * dt``, as in
        ``_potentialLakeEvap``). The last column is the sill-level budget.
        Collective (one Allreduce); call it on every rank.

        :arg hl: local elevation array
        :return: array (nbpits, 5)
        """
        npit = len(self.pitParams)
        curve = np.zeros((npit, 5), dtype=np.float64)
        if self.evapVal is not None and npit > 0:
            taken = getattr(self, "_evapTaken", None)
            cap = self.evapVal * self.larea
            if taken is not None:
                cap = np.maximum(cap - taken, 0.0)
            cap = cap * self.dt
            pit = (self.pitIDs >= 0) & (self.inIDs == 1)
            ids = self.pitIDs[pit]
            h = hl[pit]
            c = cap[pit]
            for k in range(5):
                below = h < self.filled_lvl[ids, k]
                curve[:, k] = np.bincount(ids[below], weights=c[below], minlength=npit)[:npit]
        COMM.Allreduce(MPI.IN_PLACE, curve, op=MPI.SUM)
        return curve

    def _equilibriumLakeLevel(self, inV0, curve, closed=None, hl=None):
        """
        Water level of a depression whose inflow does not exceed its
        evaporation at the sill: the level where the net evaporation of the
        flooded cells equals the inflow (a closed, endorheic lake, area
        ``inflow / (E - P)``), capped at the level the step's inflow can fill
        (depth-volume table). Linear between the table levels, from the
        bottom of the depression (no evaporation) upwards.

        :arg inV0: inflow of each depression over the step (m^3), before
            evaporation
        :arg curve: ``_lakeEvapCurve`` (nbpits, 5)
        :arg closed: optional mask of the depressions left with nothing to
            spill (after evaporation and the groundwater exchange)
        :arg hl: local elevation; with ``sea: connected`` the evaporation
            level is then solved exactly on the cells (``_lakeLevelExact``)
            instead of interpolated in the table, whose 5 levels span the
            whole depth of a landlocked basin below sea level (214 m apart
            for the Caspian). Collective when given; every rank passes it.
        :return: level of each depression (m; NaN where not a closed lake)
        """
        npit = len(inV0)
        lvl = np.full(npit, np.nan)
        if closed is None:
            closed = curve[:, -1] >= inV0
        closed = closed & (inV0 > 0.0) & (self.pitParams[:, 0] > 0.0)
        if not closed.any():
            return lvl
        bottom = self.pitParams[:, 1] - self.pitParams[:, 2]
        L = np.column_stack([bottom, self.filled_lvl])               # 6 levels
        E = np.column_stack([np.zeros(npit), curve])
        V = np.column_stack([np.zeros(npit), self.filled_vol])
        exact = hl is not None and getattr(self, "seaConnected", False)
        ids = np.where(closed)[0]
        lo = np.empty(len(ids))
        hi = np.empty(len(ids))
        lv_v = np.empty(len(ids))
        for j, i in enumerate(ids):
            lv_e = np.interp(inV0[i], E[i], L[i]) if E[i, -1] > 0 else L[i, -1]
            lv_v[j] = np.interp(inV0[i], V[i], L[i])
            lvl[i] = min(lv_e, lv_v[j])
            # table interval holding the evaporation level (bracket)
            k = min(int(np.searchsorted(E[i], inV0[i])), 5)
            lo[j], hi[j] = L[i, max(k - 1, 0)], L[i, k]
        if exact:
            lv_e = self._lakeLevelExact(hl, inV0, ids, lo, hi)
            # the volume table counts the basin below sea level as already
            # full (zero there), so the level the inflow fills is at least
            # sea level: below it only the evaporation sets the level
            lvl[ids] = np.minimum(lv_e, np.maximum(lv_v, self.sealevel))
        return lvl

    def _lakeLevelExact(self, hl, inV0, pits, lo, hi):
        """
        Level of each closed lake in ``pits`` where the net evaporation of
        its flooded cells (``max(E * larea - taken, 0) * dt`` summed over its
        owned cells below the level, as in ``_lakeEvapCurve``) reaches its
        inflow ``inV0``: the lowest level whose flooded cells evaporate at
        least the inflow, by bisection in the table interval
        ``[lo, hi]`` (60 halvings, to below 1e-12 of the interval). Used
        with ``sea: connected``. Collective (one ``Allreduce`` per halving,
        the same count on every rank); ``pits`` must be the same on every
        rank.

        :arg hl: local elevation
        :arg inV0: per-pit inflow over the step (m^3)
        :arg pits: indices of the closed pits
        :arg lo: per closed pit, lower end of the bracket (m)
        :arg hi: per closed pit, upper end of the bracket (m)
        :return: level of each pit in ``pits`` (m)
        """
        n = len(pits)
        if n == 0 or self.evapVal is None:
            return hi.copy()
        taken = getattr(self, "_evapTaken", None)
        cap = self.evapVal * self.larea
        if taken is not None:
            cap = np.maximum(cap - taken, 0.0)
        cap = cap * self.dt
        pos = np.full(len(self.pitParams), -1, dtype=np.int64)
        pos[pits] = np.arange(n)
        node = (self.inIDs == 1) & (self.pitIDs >= 0)
        node[node] = pos[self.pitIDs[node]] >= 0
        k = pos[self.pitIDs[node]]
        h = hl[node]
        c = cap[node]
        target = inV0[pits]
        lo = lo.copy()
        hi = hi.copy()
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            below = h < mid[k]
            ev = np.bincount(k[below], weights=c[below], minlength=n).astype(np.float64)
            COMM.Allreduce(MPI.IN_PLACE, ev, op=MPI.SUM)
            up = ev >= target
            hi = np.where(up, mid, hi)
            lo = np.where(up, lo, mid)
        return hi

    def _distributeDownstream(self, pitVol, FA, hl, step):
        """
        In cases where rivers flow in depressions, they might fill the sink completely and overspill or remain within the depression, forming a lake. This function computes the excess of water (if any) able to flow dowstream.

        .. important::

            The excess water is then added to the downstream flow accumulation (`FA`) and used to estimate rivers' erosion.

        :arg pitVol: volume of depressions
        :arg FA: excess flow accumulation array
        :arg hl: current elevation array
        :arg step: downstream distribution step

        :return: pitVol, excess, nFA (updated volume in each depression, boolean set to True is excess flow remains to be distributed and new flow accumulation values)
        """

        excess = False

        # Remove points belonging to other processors
        FA = np.multiply(FA, self.inIDs)

        # Get volume incoming in each depression
        grp = npi.group_by(self.pitIDs[self.lsink])
        uID = grp.unique
        _, vol = grp.sum(FA[self.lsink])
        inV = np.zeros(len(self.pitParams), dtype=np.float64)
        ids = uID > -1
        inV[uID[ids]] = vol[ids]

        # Combine incoming volume globally
        COMM.Allreduce(MPI.IN_PLACE, inV, op=MPI.SUM)
        # Water entering each lake over the step, summed over the cascade
        # passes (the catchment, then what upstream lakes spill): the
        # discharge shown on lake cells in the `fillFA` output.
        if step == 0 or getattr(self, "_lakeIn", None) is None \
                or len(self._lakeIn) != len(inV):
            self._lakeIn = np.zeros(len(inV), dtype=np.float64)
        self._lakeIn += inV

        # Lake-surface evaporation (technical guide flow.rst, Evaporation,
        # lakes and endorheic basins). Each depression has one sill-level
        # budget per outer step (what its cells have not already evaporated),
        # computed on the first pass (step==0). Every pass debits the water
        # reaching the depression from what is left of it: the catchment's
        # runoff on the first pass, and on the later passes what upstream
        # lakes spill into it. Until 2026-12-05 only the first pass was
        # debited and the rest of the budget was dropped, so water spilled
        # from an upstream depression crossed an evaporating lake untouched
        # (Lake Turkana spilled the Omo into the Nile through the Sobat). When
        # the budget exceeds the inflow the lake is closed: lakeLoss is
        # clamped at inV, the partial-fill branch below skips it (inV > 0
        # mask) and its level is set from the balance (_equilibriumLakeLevel)
        # further down. inV and the budget are global (Allreduced), so every
        # rank takes the same branch.
        lakeLvl = None
        lakeCurve = None
        lakeLoss = None
        if self.evapVal is not None:
            if step == 0:
                evapBudget = self._potentialLakeEvap()
                # A depression spills only if its inflow exceeds the
                # evaporation over its full (sill-level) surface; otherwise it
                # holds a closed lake at the level where evaporation balances
                # the inflow.
                lakeCurve = self._lakeEvapCurve(hl)
                lakeLoss = np.minimum(inV, evapBudget)
                self._lakeEvapLeft = evapBudget - lakeLoss
                self._lakeCurve = lakeCurve
                self._lakeWater = np.zeros(len(inV), dtype=np.float64)
            elif getattr(self, "_lakeEvapLeft", None) is not None \
                    and len(self._lakeEvapLeft) == len(inV):
                lakeCurve = self._lakeCurve
                lakeLoss = np.minimum(inV, self._lakeEvapLeft)
                self._lakeEvapLeft = self._lakeEvapLeft - lakeLoss
            if lakeLoss is not None:
                inV = inV - lakeLoss
                self.evapLoss += lakeLoss.sum()

        # Lake ↔ aquifer volume coupling (opt-in `lake_exchange`; DESIGN §15).
        # The signed across-bed groundwater flux (self.gwLakeFlux, m³/yr, from the
        # previous step's water-table solve) is aggregated per lake once per outer
        # step (step==0), MPI-reduced with the same partition-invariant group_by
        # pattern as the surface inflow above. Positive = the aquifer DISCHARGES
        # into the lake (added to inflow, a gaining lake); negative = the lake
        # LEAKS into the aquifer (debited and clamped at the available water, like
        # evaporation, so a losing lake cannot go negative).
        if getattr(self, "gwLakeExchange", False) and step == 0:
            gwFlux = self.gwLakeFlux * self.dt               # m³ over the step
            isPit = (self.pitIDs >= 0) & (self.inIDs == 1)
            gwV = np.zeros(len(self.pitParams), dtype=np.float64)
            if isPit.any():
                g = npi.group_by(self.pitIDs[isPit])
                gu = g.unique
                _, gv = g.sum(gwFlux[isPit])
                gids = gu > -1
                gwV[gu[gids]] = gv[gids]
            COMM.Allreduce(MPI.IN_PLACE, gwV, op=MPI.SUM)
            gain = np.maximum(gwV, 0.0)
            loss = np.minimum(inV + gain, np.maximum(-gwV, 0.0))
            inV = inV + gain - loss
            self.gwLakeInflow += float((gain - loss).sum())

        # Closed lakes: the water reaching the surface (inflow, plus the
        # groundwater gain, minus the leakage) all evaporates and nothing is
        # left to spill; the lake stands where evaporation balances it.
        if lakeCurve is not None:
            # level from all the water the lake received in this outer step
            water = inV + lakeLoss
            self._lakeWater += water
            closed = inV <= 0.0
            if step > 0:
                # only the lakes this pass reached; the others keep their level
                closed &= water > 0.0
            lakeLvl = self._equilibriumLakeLevel(self._lakeWater, lakeCurve, closed=closed, hl=hl)

        # Get excess volume to distribute downstream
        eV = inV - pitVol
        if (eV > 0.0).any():
            eIDs = eV > 0.0
            pitVol[eIDs] = 0.0
            spillIDs = self.pitInfo[eIDs, 0]
            localSpill = np.where(self.pitInfo[eIDs, 1] == MPIrank)[0]
            localPts = spillIDs[localSpill]
            nFA = np.zeros(self.lpoints, dtype=np.float64)
            nFA[localPts] = eV[eIDs][localSpill]
            ids = np.isin(self.pitIDs, np.where(eV > 0.0)[0])
            self.waterFilled[ids] = self.lFill[ids]
            self._lakeCell[ids] = True

        # Update unfilled depressions volumes and assign water level in depressions
        # NOTE: the (inV > 0.0) clause excludes pits where lake-evap fully
        # consumed the inflow (inV becomes 0 after the subtraction above).
        # Without it, eV = -pitVol drives pitVol → 0 here, incorrectly
        # marking a "dry" depression as filled-to-spillover.
        if (eV < 0.0).any():
            eIDs = np.where((eV < 0.0) & (inV > 0.0))[0]
            pitVol[eIDs] += eV[eIDs]
            nid = np.absolute(self.filled_vol[eIDs] - pitVol[eIDs][:, None]).argmin(
                axis=1
            )
            fill_lvl = self.filled_lvl[eIDs, nid]
            if getattr(self, "seaConnected", False):
                # a landlocked basin below sea level counts as full up to sea
                # level (its volume table is zero there): a lake that is not
                # closed by evaporation stands at least at sea level
                fill_lvl = np.maximum(fill_lvl, self.sealevel)
            # Vectorised replacement of the per-pit Python loop. Build a
            # pit-id → fill-level lookup and apply it in one pass over nodes.
            in_eIDs = np.isin(self.pitIDs, eIDs)
            pit_fill_lvl = np.zeros(len(self.pitParams))
            pit_fill_lvl[eIDs] = fill_lvl
            node_lvl = pit_fill_lvl[self.pitIDs]
            mask = in_eIDs & (self.waterFilled <= node_lvl)
            self.waterFilled[mask] = node_lvl[mask]
            # lake cells with the tolerance of the final lake test: a cell
            # within 1 ulp of the level is in the lake on every partition
            self._lakeCell |= in_eIDs & (hl <= node_lvl + FILL_LEVEL_TOL)

        # Closed (evaporation-balanced) lakes: all their inflow evaporates, so
        # they hold no routed water, but their surface stands at the level
        # where evaporation balances the inflow instead of being shown dry.
        if lakeLvl is not None:
            okl = ~np.isnan(lakeLvl)
            if okl.any():
                pitLvl = np.where(okl, lakeLvl, -np.inf)
                node_lvl = np.full(self.lpoints, -np.inf)
                inpit = self.pitIDs > -1
                node_lvl[inpit] = pitLvl[self.pitIDs[inpit]]
                mask = (hl < node_lvl) & (self.waterFilled < node_lvl)
                self.waterFilled[mask] = node_lvl[mask]
                self._lakeCell |= inpit & (hl <= node_lvl + FILL_LEVEL_TOL)

        # In case there is still remaining water flux to distribute downstream
        if (eV > 1.0e-3).any():  # TODO-REFACTOR: value 1e-3 (the former DEPOSIT_FLOOR) but distinct role (water-routing convergence threshold); do not replace  # mpi-lint: ok eV = inV - pitVol is global (inV Allreduced, pitVol from pitParams)
            if step == 100:
                self.fMat.destroy()
                self._buildFlowDirection(self.lFill)
            else:
                self.fMat.destroy()
                self._buildFlowDirection(self.waterFilled)
            self.tmpL.setArray(nFA / self.dt)
            self.localToGlobal(self.tmpL, self.tmp)
            # Skip the KSP solve for negligible residual fluxes: comparing
            # total residual flux (m^3/yr) against the largest cell area is a
            # cheap "less than 1 m of water over the biggest cell" guard.
            # Capture the residual flux (global Vec.sum) driving this pass so the
            # outer loop can detect stagnation (un-drainable pocket) and break.
            resid = self.tmp.sum()
            self._cascade_resid = float(resid)
            if resid > self.maxarea[0]:
                excess = True
                if self.evapVal is not None and self.evapStream:
                    # losing streams: the spilled water evaporates on its way
                    nFA = self._losingSpillSolve(nFA / self.dt) * self.dt
                else:
                    self._solve_KSP(True, self.fMat, self.tmp, self.tmp1, seed=True)
                    self.dm.globalToLocal(self.tmp1, self.tmpL)
                    nFA = self.tmpL.getArray().copy() * self.dt
                FA = nFA.copy()
                # under water = more than FILL_LEVEL_TOL below the water level:
                # a spill node IS at the level, and the 1-ulp fill noise
                # decided its discharge per partition with a strict `<`
                FA[hl < self.waterFilled - FILL_LEVEL_TOL] = 0.0
                self.tmpL.setArray(FA / self.dt)
                self.FAL.axpy(1.0, self.tmpL)
            else:
                nFA = None
        else:
            nFA = None

        return excess, pitVol, nFA

    def _cascadeResetProgress(self):
        """
        Resets the per-call progress state of the downstream-cascade tracker
        (`_cascadeStopReason`). Called once at the top of each cascade, before
        the first pass.

        Scratch Vecs: none.
        """

        self._cascade_resid0 = None
        self._cascade_best = None
        self._cascade_stall = 0

        return

    def _cascadeStopReason(self, resid):
        """
        Decides whether the OUTER downstream-routing loop (`while excess` in
        `flowAccumulation`) should stop, given this pass's residual downstream
        flux. Two independent reasons, both leaving the residual **ponded**:

        - ``"floor"`` -- the residual has dropped below `_cascade_rel_floor` of
          the FIRST pass's residual: the cascade has done its job and what is
          left is an irrelevant trickle. A calm, expected exit (the remaining
          passes would each pay a full `fMat` rebuild + KSP solve to route it).
        - ``"stall"`` -- the residual failed to shrink by `_cascade_rel_improve`
          for `_cascade_patience` consecutive passes: an un-drainable pocket
          (physically a closed basin). Reported loudly by the caller.

        .. important::

            `resid` is a global `Vec.sum` (identical on every rank) and every
            threshold is a config scalar, so the returned reason is the same on
            every rank -- the caller's `break` stays collective-consistent (see
            AGENTS.md > MPI contract). Do NOT feed a rank-local quantity in.

        Scratch Vecs: none.

        :arg resid: global residual downstream flux of the pass just completed

        :return: None (keep going), "floor" or "stall"
        """

        # First pass: nothing to compare against, so it only seeds the baselines.
        if self._cascade_resid0 is None:
            self._cascade_resid0 = resid
            self._cascade_best = resid
            self._cascade_stall = 0
            return None

        # Converged-enough exit, tested BEFORE stagnation: a residual this far
        # below where it started is negligible whether or not it is still
        # shrinking, and "floor" reports calmly where "stall" reports loudly.
        if (
            self._cascade_rel_floor > 0.0
            and resid < self._cascade_rel_floor * self._cascade_resid0
        ):
            return "floor"

        if resid < self._cascade_best * (1.0 - self._cascade_rel_improve):
            self._cascade_best = resid
            self._cascade_stall = 0
            return None

        self._cascade_stall += 1
        if self._cascade_stall >= self._cascade_patience:
            return "stall"

        return None

    def _runoffWork(self):
        """
        Cached local/global Vec pair holding the net runoff source of the
        discharge solve (``bL`` after evaporation, the ice precipitation split
        and meltwater). Kept apart from ``bL``/``bG`` so the per-step forcing is
        never overwritten by a ``flowAccumulation`` call. Created on first use
        (collective: every rank calls ``flowAccumulation``).
        """
        if getattr(self, "_srcL", None) is None:
            self._srcL = self.bL.duplicate()
            self._srcG = self.bG.duplicate()
        return self._srcL, self._srcG

    def _losingStreamSolve(self, rainA):
        r"""
        "Losing stream" flow accumulation: evaporation is debited from the
        **accumulated discharge** as the water flows, so a river can shrink and
        dry out downstream (`FA -> 0`).

        Each cell evaporates up to ``e_i = evapVal_i · larea_i`` (m³/yr) of the
        water passing through it; the discharge **leaving** the cell is
        ``q_i = max(0, inflow_i + runoff_i − e_i)``. With ``arriving_i = (Wᵀq)_i
        + rainA_i`` this is the bounded fixed point ``q = max(0, Wᵀq + rainA −
        e)`` with the actual evaporated sink ``s_i = min(e_i, arriving_i)``.

        Solved by Picard iteration over the cached FA KSP: each pass solves the
        SAME linear `(I − Wᵀ) q = rainA − s` system (fast `fgmres`) and refines
        the sink ``s``; the drying then propagates one reach downstream per pass.
        Converges in a couple of passes for modest evaporation, more where
        rivers genuinely dry out (cap ``_evap_stream_maxit``). Water-conserving:
        the evaporated volume ``Σ s · dt`` (owned nodes) is added to
        ``self.evapLoss``. Writes the converged discharge to ``self.FAL`` /
        ``self.FAG``.

        Scratch Vecs: the runoff work Vecs (`_runoffWork`) and ``tmp1``
        (`_arrivingWater`).

        :arg rainA: local runoff source array (m³/yr), sea cells already zeroed.
        """
        e = self.evapVal * self.larea                 # per-cell capacity (m³/yr)
        e[self.seaID] = 0.0
        owned = self.inIDs == 1
        s = np.zeros_like(rainA)
        maxit = getattr(self, "_evap_stream_maxit", 20)
        q = rainA.copy()
        prev = None
        converged = False
        srcL, srcG = self._runoffWork()
        for it in range(maxit):
            srcL.setArray(rainA - s)
            self.localToGlobal(srcL, srcG)
            # First pass MUST converge (fatal); the refinement passes degrade
            # gracefully on the bounded fallback if a near-singular cell stalls.
            self._solve_KSP(True, self.fMat, srcG, self.FAG,
                            fatal=(it == 0), seed=True)
            self.dm.globalToLocal(self.FAG, self.FAL)
            q = self.FAL.getArray().copy()
            np.clip(q, 0.0, None, out=q)
            # The water actually arriving at each cell is Wᵀq⁺ + rainA, from the
            # CLIPPED discharge: Wᵀq⁺ = q⁺ − (I − Wᵀ)q⁺ (one product). The
            # shortcut q + s, exact only while no q is clipped, kept a sink on
            # cells left dry (q⁺ = 0 gave arriving = s): their capacity counted
            # as used and as evaporated, though no water reached them, and the
            # lake-spill passes could no longer take it (the Nile kept its
            # discharge below Aswan, 2026-12-04). Then the actual sink is capped
            # at what is available to evaporate.
            arriving = self._arrivingWater(q, rainA, srcL, srcG)
            s = np.minimum(e, arriving)
            self._evapTaken = s
            tot = COMM.allreduce(float(s[owned].sum()), op=MPI.SUM)
            if prev is not None and abs(tot - prev) <= 1.0e-4 * max(prev, 1.0):
                converged = True
                break
            prev = tot
        # evaporation capacity left on each cell, for the water lakes spill
        # downstream (`_losingSpillSolve`)
        self._evapRemain = np.clip(e - s, 0.0, None)
        # Write back the converged, clamped discharge so every downstream
        # consumer sees a non-negative FA.
        self.FAL.setArray(q)
        self.localToGlobal(self.FAL, self.FAG)
        self.evapLoss += (prev if prev is not None else 0.0) * self.dt
        if MPIrank == 0 and self.verbose and not converged:
            print(
                "  --- losing-stream evaporation did not fully converge after "
                "%d passes (residual evap change tracked); continuing." % maxit,
                flush=True,
            )
        return

    def _losingSpillSolve(self, src):
        r"""
        Routes the water a lake spills downstream in the losing-stream mode:
        the same bounded fixed point as `_losingStreamSolve`,
        ``q = max(0, Wᵀq + src − s)`` with ``s = min(c, arriving)``, where the
        capacity ``c`` is the evaporation each cell has left after the main
        discharge solve and the earlier spill passes (``self._evapRemain``,
        updated here). Without it the water below a lake would keep its
        discharge across any arid cell (the Nile below Lake Nasser).

        Scratch Vecs: ``tmp``, ``tmp1``, ``tmpL`` (``tmpL`` holds the last
        solution on exit, like the linear spill solve).

        :arg src: local spill source (m³/yr), zero outside the spill nodes.
        :return: local discharge of the spilled water (m³/yr), non-negative.
        """
        # cells of a depression evaporate through the lake budget instead
        cap = np.where(self.pitIDs > -1, 0.0, self._evapRemain)
        owned = self.inIDs == 1
        s = np.zeros_like(src)
        q = src.copy()
        prev = None
        for it in range(getattr(self, "_evap_stream_maxit", 20)):
            self.tmpL.setArray(src - s)
            self.localToGlobal(self.tmpL, self.tmp)
            self._solve_KSP(True, self.fMat, self.tmp, self.tmp1, seed=True)
            self.dm.globalToLocal(self.tmp1, self.tmpL)
            q = np.clip(self.tmpL.getArray().copy(), 0.0, None)
            # arriving water from the clipped discharge (see _losingStreamSolve)
            s = np.minimum(cap, self._arrivingWater(q, src, self.tmpL, self.tmp))
            tot = COMM.allreduce(float(s[owned].sum()), op=MPI.SUM)
            if prev is not None and abs(tot - prev) <= 1.0e-4 * max(prev, 1.0):
                prev = tot
                break
            prev = tot
        self._evapRemain = np.where(self.pitIDs > -1, self._evapRemain, cap - s)
        self.evapLoss += (prev if prev is not None else 0.0) * self.dt
        self.tmpL.setArray(q)
        return q

    def _arrivingWater(self, q, src, wL, wG):
        r"""
        Water arriving at each cell in a losing-stream pass (m³/yr):
        ``Wᵀq + src`` for the non-negative discharge ``q``, computed as
        ``q + src − (I − Wᵀ)q`` with one product by ``self.fMat``. Collective.

        Scratch Vecs: ``wL``/``wG`` (a local and a global work Vec, returned
        holding the product) and ``self.tmp1``.

        :arg q: local non-negative discharge (m³/yr).
        :arg src: local source of the pass (m³/yr).
        :arg wL: local work Vec.
        :arg wG: global work Vec.
        :return: local arriving water (m³/yr), non-negative.
        """
        wL.setArray(q)
        self.localToGlobal(wL, wG)
        self.fMat.mult(wG, self.tmp1)
        self.dm.globalToLocal(self.tmp1, wL)
        return np.clip(q + src - wL.getArray(), 0.0, None)

    def flowAccumulation(self):
        """
        This function is the **main entry point** for flow accumulation computation.

        .. note::

            Flow accumulation (`FA`) calculations are a core component of landscape evolution models as they are often used as proxy to estimate flow discharge, sediment load, river width, bedrock erosion, and sediment deposition. Until recently, 

        goSPL model computes the flow discharge from `FA` and the net precipitation rate using a **parallel implicit drainage area (IDA) method** proposed by `Richardson et al., 2014 <https://agupubs.onlinelibrary.wiley.com/doi/full/10.1002/2013WR014326>`_ but adapted to unstructured grids.

        It calls the following *private functions*:

        1. _buildFlowDirection
        2. _solve_KSP
        3. _distributeDownstream

        """

        t0 = process_time()

        # Compute depressions information
        # Sub-phase profiling (no-op when profiling off): pit-filling vs flow-
        # direction build vs the FA KSP solve vs the downstream-routing loop,
        # to localise the high-rank `flow` plateau. These nest under the "flow"
        # phase, so they double-count there (shows as negative "unaccounted").
        self.profiler.start("flow_fill")
        self.fillElevation(sed=False)
        self.profiler.stop("flow_fill")
        pitVol = self.pitParams[:, 0].copy()

        # Build flow direction and downstream matrix
        self.profiler.start("flow_dir")
        hl = self.hLocal.getArray().copy()

        self._buildFlowDirection(hl, False)
        self.wghtVali = self.wghtVal.copy()
        self.rcvIDi = self.rcvID.copy()
        self.distRcvi = self.distRcv.copy()
        self.fMati = self.fMat.copy()
        self.lsinki = self.lsink.copy()

        # Evaporation bookkeeping: flowAccumulation runs twice per step (before
        # SPL and before sedChange), and each call recomputes the same step's
        # channel + lake evaporation from the unchanged forcing `bL`. Only the
        # latest call counts, so drop the previous call's contribution (reset to
        # 0 by applyForces at each new step) before this call adds its own.
        self.evapLoss -= getattr(self, "_evapPassLoss", 0.0)
        evapLoss0 = self.evapLoss

        # Get amount of water or ice. `bL` is the per-step forcing built once by
        # applyForces; it is READ here and never written back (the net source
        # goes to `_srcL`/`_srcG`), so the evaporation debit and the ice
        # precipitation split below are applied exactly once per call.
        rainA = self.bL.getArray().copy()
        rainA[self.seaID] = 0.
        # Channel evaporation (DESIGN_EVAPORATION.md §2.1). evapVal is m/yr,
        # larea is m^2, rainA is m^3/yr — same units. channelLoss is clamped
        # at the available rain so an arid cell cannot produce negative
        # runoff; the unused evap capacity is silently dropped (the
        # groundwater path is out of scope). In "losing stream" mode the
        # evaporation is applied to the ACCUMULATED discharge instead (in the
        # solve below), so skip the source-side debit here to avoid double
        # counting.
        if self.evapVal is not None and not self.evapStream:
            channelLoss = np.minimum(rainA, self.evapVal * self.larea)
            rainA = rainA - channelLoss
            self._evapTaken = channelLoss
            self.evapLoss += channelLoss.sum() * self.dt
        if self.iceOn:
            # ELA / ice-cap altitude: per-vertex maps when in spatial /
            # time-series mode, otherwise the uniform time scalars. The
            # accumulation ramp is hardened against degenerate (iceH <= elaH)
            # cells so the precipitation split never divides by zero.
            elaH = self.elaMesh.copy() if self.elaMesh is not None else self.elaH(self.tNow)
            iceH = self.iceMesh.copy() if self.iceMesh is not None else self.iceH(self.tNow)
            denom = iceH - elaH
            safe = np.where(denom > 0.0, denom, 1.0)
            tmp = np.where(denom > 0.0, (hl - elaH) / safe, 0.0)
            tmp = np.clip(tmp, 0.0, 1.0)
            rainA = np.multiply(rainA, 1. - tmp)
            # Re-inject glacial meltwater (iceMeltRiverL, set in iceplex):
            # discharge-conserving by default — the precipitation that fell as
            # ice above the ELA is routed down-glacier and released here as
            # liquid water where the ice melts out, so Σ meltwater == Σ glacial
            # accumulation. Without this the meltwater would be lost and
            # downstream basins would under-predict discharge.
            rainA = rainA + self.iceMeltRiverL.getArray()
            rainA[self.seaID] = 0.

        #  Solve flow/ice accumulation
        self.profiler.stop("flow_dir")
        self.profiler.start("flow_ksp")
        if self.evapVal is not None and self.evapStream:
            # "Losing stream": evaporate from the accumulated discharge.
            self._losingStreamSolve(rainA)
        else:
            srcL, srcG = self._runoffWork()
            srcL.setArray(rainA)
            self.localToGlobal(srcL, srcG)
            # seed=True: cold-start the discharge from the runoff vector b (valid
            # lower bound on the (I - W^T) system) so init does not blow past
            # max_it -> DIVERGED_MAX_IT. fatal=True: a failed discharge solve
            # here would silently zero all rivers and feed a degenerate state
            # into erosion/sediment, so abort instead.
            self._solve_KSP(True, self.fMat, srcG, self.FAG, fatal=True, seed=True)
            self.dm.globalToLocal(self.FAG, self.FAL)
        self.profiler.stop("flow_ksp")

        # Volume of water flowing downstream
        self.profiler.start("flow_dist")
        self.waterFilled = hl.copy()
        # cells a lake covers this step (set where `_distributeDownstream`
        # raises `waterFilled` to a lake level). A dry cell keeps
        # `waterFilled = hl`, so the level test alone cannot tell it from a
        # cell at the lake's surface.
        self._lakeCell = np.zeros(self.lpoints, dtype=bool)
        if (pitVol > 0.0).any():  # mpi-lint: ok pitVol is global (per-pit, from pitParams)
            FA = self.FAL.getArray().copy() * self.dt
            excess = True
            step = 0
            # Progress tracking (see __init__ + `_cascadeStopReason`): break as
            # soon as the residual downstream flux either stops shrinking (an
            # un-drainable pocket -- loud) or drops to a negligible fraction of
            # its initial value (converged enough -- calm), rather than grinding
            # to the hard step cap (the backstop on the `while`). Continuing past
            # either point wastes wall-time and, at scale, overflows the
            # collective PETSc garbage collector.
            self._cascadeResetProgress()
            stalled = False
            floored = False
            while excess and step <= self._cascade_max_steps:
                t1 = process_time()
                excess, pitVol, FA = self._distributeDownstream(pitVol, FA, hl, step)
                if MPIrank == 0 and self.verbose:
                    print(
                        "Downstream flow computation step %d (%0.02f seconds)"
                        % (step, process_time() - t1),
                        flush=True,
                    )
                step += 1
                # Progress check only while flux remains to route. The decision
                # is driven by `_cascade_resid`, a global Vec.sum, so the reason
                # (and hence the break) is identical on every rank and stays
                # collective-consistent. See `_cascadeStopReason`.
                if excess:
                    reason = self._cascadeStopReason(self._cascade_resid)
                    if reason == "floor":
                        floored = True
                        break
                    if reason == "stall":
                        stalled = True
                        break

            # Converged-enough exit (relative residual floor): the leftover flux
            # is a negligible fraction of what the cascade started with, so it is
            # ponded like any closed-basin residue -- but this is the EXPECTED
            # outcome, not a failure, so it is reported calmly under -v only and
            # deliberately excluded from the loud branch below.
            if floored and MPIrank == 0 and self.verbose:
                print(
                    "[flow] downstream cascade complete after %d passes; residual "
                    "flux %.3e m3/yr (%.2e of the initial %.3e) left ponded"
                    % (step, self._cascade_resid,
                       self._cascade_resid / self._cascade_resid0
                       if self._cascade_resid0 else 0.0,
                       self._cascade_resid0 or 0.0),
                    flush=True,
                )
            # Non-convergence: either the residual plateaued (stagnation break,
            # the common case) or the hard step cap was hit. Either way the
            # residual flux stays ponded in those cells -- physically correct,
            # they are closed/un-drainable basins on this partition -- instead of
            # spinning the loop and overflowing the PETSc garbage collector.
            # Report loudly; the converged-reason path is unaffected (OUTER loop).
            if (excess or stalled) and not floored and MPIrank == 0:
                if stalled:
                    why = "stalled after %d passes (residual flux no longer " \
                          "shrinking)" % step
                else:
                    why = "did not converge after %d passes" % self._cascade_max_steps
                print(
                    "[flow] downstream cascade %s; residual flux left ponded as "
                    "closed basins (un-drainable on this partition)." % why,
                    flush=True,
                )

            _rs.record(
                self, "flow_cascade", passes=step,
                outcome=("floor" if floored else "stall" if stalled
                         else "max_steps" if excess else "drained"),
                resid=float(self._cascade_resid or 0.0)
                if getattr(self, "_cascade_resid", None) is not None else 0.0,
                resid0=float(self._cascade_resid0 or 0.0),
            )

            # Get overall water flowing donwstream accounting for filled depressions
            FA = self.FAL.getArray().copy()
            # lake cells: at (within FILL_LEVEL_TOL) or below the water level,
            # as the inclusive `<=` always meant; without the tolerance a cell
            # at the level (a spill node) was in or out of the lake on the
            # 1-ulp fill noise, differently per partition. Only the cells a
            # lake covers (`_lakeCell`): a dry cell of a depression (above a
            # partly filled or evaporation-closed lake, below the spill) has
            # `waterFilled = hl`, passed the level test and lost its discharge,
            # so the slopes draining into such a lake never eroded.
            ids = (hl <= self.waterFilled + FILL_LEVEL_TOL) & (self.pitIDs > -1) & self._lakeCell
            FA[ids] = 0.0
            self.FAL.setArray(FA)
            self.localToGlobal(self.FAL, self.FAG)
            self.dm.globalToLocal(self.FAG, self.FAL)
            # `fillFA` on lake cells: the water flowing into the lake (m3/yr;
            # through-flow for a lake that spills, evaporated for a closed
            # one). FAL stays zero there (no channel flow, no erosion). It was
            # 10 % of the global maximum discharge on every lake cell, which
            # drew every lake as a major river in the outputs.
            lakeQ = getattr(self, "_lakeIn", None)
            if lakeQ is not None and len(lakeQ) == len(self.pitParams):
                FA[ids] = lakeQ[self.pitIDs[ids]] / self.dt
            else:
                FA[ids] = 0.0
            self.fillFAL.setArray(FA)
        else:
            self.FAL.copy(result=self.fillFAL)

        # fgmres (unlike the IDA fixed-point Richardson) does not preserve the
        # non-negativity of discharge, so even a converged solve can leave tiny
        # negative values. Discharge is physically >= 0 and feeds fractional
        # powers downstream (PA ** spl_m in the SPL eroders), where a negative
        # base produces NaN. Clamp the final discharge fields at the source so
        # every consumer (SPL / nlSPL / soilSPL / sediment) is protected. No-op
        # under Richardson (which never produces negatives).
        for vec in (self.FAL, self.fillFAL):
            arr = vec.getArray().copy()
            if (arr < 0.0).any():
                np.clip(arr, 0.0, None, out=arr)
                vec.setArray(arr)

        # River dissolved load (groundwater geochemistry `river_load`): keep
        # the step's final water surface, on which `gwplex._routeRiverSolute`
        # routes the solute (spilling lakes pass it on, closed or partly
        # filled ones keep it). Only when that option is on.
        if getattr(self, "gwRiverLoad", False):
            self._soluteSurf = self.waterFilled.copy()

        # Keep the water surface (m): the large-depression deposit
        # (`sedplex._diffuseLargePit`) puts its inlet pile at the shoreline of
        # a lake that stands below its spill level, not on the depression's rim.
        self._waterSurf = self.waterFilled.copy()

        # Get water level
        self.waterFilled -= hl
        self.profiler.stop("flow_dist")

        # This call's channel + lake evaporation (see the bookkeeping note above).
        self._evapPassLoss = self.evapLoss - evapLoss0

        if MPIrank == 0 and self.verbose:
            print(
                "Compute Flow Accumulation (%0.02f seconds)" % (process_time() - t0),
                flush=True,
            )

        return
