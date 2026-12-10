import os
import gc
import sys
import petsc4py
from gospl.tools.petscgc import safe_garbage_cleanup
from gospl.tools.zprobe import reportVolume
import numpy as np
import scipy.sparse

from mpi4py import MPI

from gospl import COMM, PCOMM
from time import process_time

from gospl.tools.constants import JACOBI_ATOL, JACOBI_MAXIT, JACOBI_QMAX, MARINE_SMOOTH_N_LAND, MARINE_SMOOTH_N_SEA

if "READTHEDOCS" not in os.environ:
    from gospl._fortran import sethillslopecoeff
    from gospl._fortran import stencilmvm
    from gospl._fortran import ilu0fact
    from gospl._fortran import ilu0solvem
    from gospl._fortran import richilu0
    from gospl._fortran import hillslp_nl
    from gospl._fortran import cellslope
    from gospl._fortran import jacobiancoeff
    from gospl._fortran import jacobidiff
    from gospl._fortran import donordiff

MPIrank = PCOMM.Get_rank()


def _rowsum(a):
    """Sum of each row of a 2-D array, the columns added in order. Unlike
    ``a.sum(axis=1)`` the rounding does not depend on the number of rows
    (NumPy picks its reduction order from the array shape), so a row gives
    the same sum on any partition and in any subset of rows."""
    s = a[:, 0].copy()
    for k in range(1, a.shape[1]):
        s += a[:, k]
    return s


class hillSLP(object):
    """
    This class encapsulates all the functions related to hillslope (soil creep) processes (both linear and non-linear cases are implemented).
    """

    def __init__(self, *args, **kwargs):
        """
        The initialisation of `hillSLP` class consists in the declaration of several PETSc vectors.
        """

        self.dlim = False
        self.Dlimit = 5.
        self.dexp = 0.05
        self.minDiff = 1.e-4

        # Jacobian matrix of the TS integrators (marine `ts`, soil creep),
        # created on first use (`_dmMat`): dm.createMatrix() preallocates the
        # whole mesh adjacency, 8.6 s at 5.9M nodes, for runs that never use it.
        self.mat = None

        self.h = self.hGlobal.duplicate()
        self.hl = self.hLocal.duplicate()
        self.dh = self.hGlobal.duplicate()

        # Cached SNES + helper vectors for the non-linear hillslope solver;
        # created lazily on first call and reused across timesteps.
        self._snes_hill = None
        self._snes_hill_f = None
        self._snes_hill_x = None
        self._snes_hill_sG = None
        self._snes_hill_sL = None

        # Cached TS for marine non-linear diffusion (rosw scheme); created
        # lazily on first call and reused across timesteps.
        self._ts_marine = None
        self._ts_marine_x = None

        # Lagged-diffusivity (Picard) alternative to the marine/lake diffusion
        # TS (opt-in via self.marineSolver == 'picard'); cached linear KSP.
        self._ksp_picard = None

        # Cached linear KSP for diffusing the per-class provenance deposit
        # thickness through the SAME marine diffusion as the total (so the
        # source label follows the sediment into the far field instead of the
        # diffused tail getting a domain-average mix). Created lazily only when
        # provenance is on; see _diffuseProvTracers.
        self._ksp_provdiff = None
        # Tracer columns of the marine diffusion solved together
        # (`_diffuseColumns`); GOSPL_COLUMN_BATCH=0 keeps one KSP per column.
        self._colBatchOn = os.environ.get("GOSPL_COLUMN_BATCH", "1") != "0"
        # Tracer columns carried by the face fluxes of the Picard marine
        # diffusion (`_carryColumns`, 2026-12-10); GOSPL_MARINE_COLFLUX=0 keeps
        # the separate column diffusion (`_diffuseProvTracers`).
        self._colFluxOn = os.environ.get("GOSPL_MARINE_COLFLUX", "1") != "0"
        self._colCarry = None
        self._colB = None
        self._colX = None
        self._colG = None
        self._colL = None

        # FV face weights vDist/(eLgt*area) per (node, neighbour slot), mesh
        # geometry only; built lazily by _donorDiffCoeffs (plain numpy array).
        self._fvFaceW = None
        # Owner-synced supply-limiter ratio (_donorDiffCoeffs limit=...).
        self._limL = None
        self._limG = None

        # Cached marine-morphology smoothing operator (_hillSlope smooth=2) and
        # its KSP. The smoothing diffusivity is mesh-size-based and timestep-
        # independent, so the operator depends only on the (fixed) mesh and the
        # land/sea mask; it is built once and reused, and rebuilt only when the
        # coastline (seaID) moves. _smooth_pc_ready tracks whether the cached
        # preconditioner is valid for the current operator.
        self._smoothMat = None
        self._ksp_smooth = None
        self._smooth_seaID = None
        self._smooth_pc_ready = False

        # Cached LINEAR-hillslope operator (_hillSlope smooth=0) + its KSP. Same
        # invariance as the marine smoother: with constant Cda/Cdm (no dual
        # lithology) the operator (I - Cd*dt*L) depends only on the fixed mesh
        # and the land/sea mask, so it is built once, the PC reused, and rebuilt
        # only when the coastline moves. NOT used under dual lithology (Cd is
        # then step-varying via _surfaceLithoD).
        self._hillMat = None
        self._ksp_hill_lin = None
        self._hill_seaID = None
        self._hill_pc_ready = False

        # Channel cells excluded from the hillslope diffusion (`channelQ`,
        # see `_channelDiffusion`): the mask the cached operator was built
        # with, the unmasked operator coefficients (to measure what the
        # hillslopes deliver to each channel cell), and the delivered volume
        # rate (m/yr, global Vec) added to this step's routed load (the
        # hillslopes run before the routing, `hillslopeBeforeRouting`).
        self._hill_chan = None
        self._hillCoeffs = None
        self._hillDelivG = None
        self._hillDelivFine = None   # fine part (dual lithology), local m/yr
        self._hillDelivProv = None   # per-class part (provenance), local m/yr
        self._hillDelivL = None      # per-lithology part (several lithologies)
        self._chanIds = None         # owned channel cells of the last solve
        # owner -> ghost sync pair for `_hillslopeFineFraction` (dual only)
        self._ffG = None
        self._ffL = None
        if getattr(self, "stratLith", False):
            self._ffG = self.hGlobal.duplicate()
            self._ffL = self.hLocal.duplicate()
        self._chanRate = None        # their bulk delivery rate (m/yr)
        self.hillDelivered = 0.0     # rank-local cumulative volume (m3)
        if getattr(self, "hillChannelQ", None) is not None:
            self._checkChannelOptions()
            self._hillDelivG = self.hGlobal.duplicate()
            self._hillDelivG.set(0.0)
            if getattr(self, "stratLith", False):
                self._hillDelivFine = np.zeros(self.lpoints)
            if getattr(self, "provOn", False):
                self._hillDelivProv = np.zeros((self.lpoints, self.provNb))
            if getattr(self, "_litMulti", False):
                self._hillDelivL = np.zeros((self.lpoints, self.litNb))

        return

    def _dmMat(self):
        """
        The Jacobian matrix of the TS integrators (marine ``ts`` solver, soil
        creep), a ``dm.createMatrix()`` with the mesh adjacency, created on
        first use and kept for the run (destroyed in ``destroy_DMPlex``).

        :return: the matrix (``self.mat``)
        """
        if self.mat is None:
            self.mat = self.dm.createMatrix()
            self.mat.setOption(self.mat.Option.NEW_NONZERO_LOCATIONS, True)
        return self.mat

    def _litNodeShares(self, eroded):
        """
        Several lithologies: each node's share of every lithology in its size
        group, ``(lpoints, litNb)``, from what the node eroded in this step
        (``thL`` over the fine or coarse group eroded) where ``eroded`` is True
        and the group eroded something, else from its surface layer. Synced
        from the owners. Collective. Scratch: ``tmpL`` / ``tmp1``.
        """
        fl = self._surfaceLithFractions()
        fsurf = self._fineGroup(fl)
        csurf = np.clip(1.0 - fsurf, 0.0, 1.0)
        S = np.zeros((self.lpoints, self.litNb))
        for l in range(self.litNb):
            sden = fsurf if self.litFine[l] else csurf
            surf = np.divide(fl[l], sden, out=np.zeros(self.lpoints), where=sden > 0.0)
            if eroded is not None:
                eden = self.thFine if self.litFine[l] else self.thCoarse
                ero = np.divide(self.thL[l], eden, out=np.zeros(self.lpoints),
                                where=eden > 0.0)
                S[:, l] = np.where(eroded & (eden > 0.0), ero, surf)
            else:
                S[:, l] = surf
            self.tmpL.setArray(S[:, l])
            self.localToGlobal(self.tmpL, self.tmp1)
            self.dm.globalToLocal(self.tmp1, self.tmpL)
            S[:, l] = self.tmpL.getArray()
        return S

    def _litMix(self, wn, ffn, S, nb, own):
        """
        Several lithologies: group shares of a mix of donors. ``wn`` (n, k)
        donor weights, ``ffn`` (n, k) the donors' fine fractions, ``S`` the
        node shares (``_litNodeShares``), ``nb`` (n, k) donor ids and ``own``
        (n,) the receiving nodes (their own shares where no donor carries the
        group). Returns ``(n, litNb)``. Rank-local.
        """
        out = np.zeros((len(own), self.litNb))
        for l in range(self.litNb):
            wg = wn * (ffn if self.litFine[l] else (1.0 - ffn))
            ws = wg.sum(axis=1)
            out[:, l] = np.divide((wg * S[nb, l]).sum(axis=1), ws,
                                  out=S[own, l].copy(), where=ws > 0.0)
        return out

    def _hillSlope(self, smooth=0):
        r"""
        This function computes hillslope using a **linear** diffusion law commonly referred to as **soil creep**:

        .. math::
          \frac{\partial z}{\partial t}= \kappa_{D} \nabla^2 z

        in which :math:`\kappa_{D}` is the diffusion coefficient and can be defined with different values for the marine and land environments (set with `hillslopeKa` and `hillslopeKm` in the YAML input file). It encapsulates, in a simple formulation, processes operating on superficial sedimentary layers. Main controls on variations of :math:`\kappa_{D}` include substrate, lithology, soil depth, climate and biological activity.

        .. note::
            The hillslope processes in goSPL are considered to be happening at the same rate for coarse and fine sediment sizes.

        :arg smooth: smoothing mode. ``0`` (default) computes linear soil-creep
            hillslope and updates the elevation in place. ``1`` returns a one-off
            smoothed copy of the ice-surface proxy used to derive glacial flow
            directions. ``2`` returns a smoothed bathymetry used **only** to
            derive coherent marine flow directions in ``_matOcean`` — it never
            alters the elevation. The ``smooth=2`` operator uses a mesh-size-
            based, timestep-independent diffusivity (see
            ``MARINE_SMOOTH_N_*``) and is cached + reused across steps, rebuilt
            only when the coastline moves.

        .. note::
            This method uses scratch Vecs ``self.tmp`` / ``self.tmpL`` (and, for
            ``smooth=1``, ``self.tmp1`` as the input field). ``smooth=0`` also
            uses ``self.hOld``.
        """

        if smooth == 0:
            if self.Cda == 0.0 and self.Cdm == 0.0:
                return

        t0 = process_time()

        # --- smooth=2: marine-morphology smoothing (flow-direction finding) ---
        # The diffusivity is mesh-size-based: per-node Kd = N * cell_area, with N
        # a dimensionless smoothing number (MARINE_SMOOTH_N_*). Because the FV
        # Laplacian stencil scales as Kd / Δx^2, this is both timestep- and
        # resolution-independent. The operator then depends only on the fixed
        # mesh and the land/sea mask, so it is cached and its preconditioner
        # reused; it is rebuilt only when the coastline (seaID) moves.
        if smooth == 2:
            # The rebuild test is rank-local (seaID is per-partition), but the
            # rebuild + PCSetUp it gates are COLLECTIVE — so the decision MUST be
            # reduced across ranks (logical OR), or one rank rebuilds while
            # another reuses and the collective Mat assembly / PCSetUp deadlocks.
            rebuild = self._smoothMat is None or not np.array_equal(
                self.seaID, self._smooth_seaID
            )
            rebuild = COMM.allreduce(rebuild, op=MPI.LOR)
            if rebuild:
                Cd = np.full(self.lpoints, MARINE_SMOOTH_N_LAND, dtype=np.float64)
                Cd[self.seaID] = MARINE_SMOOTH_N_SEA
                if self._smoothMat is not None:
                    self._smoothMat.destroy()
                self._smoothMat = self._buildDiffMat(Cd * self.larea)
                self._smooth_seaID = self.seaID.copy()
                self._smooth_pc_ready = False
            self._solveSmooth(self.hGlobal, self.tmp)
            self.dm.globalToLocal(self.tmp, self.tmpL)
            return self.tmpL.getArray().copy()

        # --- smooth=1: ice-surface smoothing (always rebuilt; ice path) ---
        # The diffusivity is the physical Ka/Km (optionally lithology-scaled).
        if smooth == 1:
            Cd = np.full(self.lpoints, self.Cda, dtype=np.float64)
            Cd[self.seaID] = self.Cdm
            # Dual-lithology (Phase 7): scale the diffusivity by the surface
            # composition so fines diffuse faster (1.0 everywhere when single-
            # fraction / no contrast, so behaviour is unchanged).
            if self.stratLith:
                Cd = Cd * self._surfaceLithoD()
            diffMat = self._buildDiffMat(Cd * self.dt)
            if self.tmp1.max()[1] > 0:
                self._solve_KSP(True, diffMat, self.tmp1, self.tmp)
            else:
                self.tmp1.copy(result=self.tmp)
            diffMat.destroy()
            self.dm.globalToLocal(self.tmp, self.tmpL)
            return self.tmpL.getArray().copy()

        # --- smooth=0: linear soil creep (updates elevation) ---
        self.hGlobal.copy(result=self.hOld)
        if self.stratLith:
            # Dual lithology makes Cd step-varying (surface composition evolves),
            # so the operator is rebuilt every step and uses the shared flow KSP.
            Cd = np.full(self.lpoints, self.Cda, dtype=np.float64)
            Cd[self.seaID] = self.Cdm
            Cd = Cd * self._surfaceLithoD()
            chan = self._channelMask()
            diffMat = self._buildDiffMat(Cd * self.dt, fixed=chan, keep=chan is not None)
            self._solve_KSP(True, diffMat, self.hOld, self.hGlobal)
            diffMat.destroy()
            if chan is not None:
                self._channelDiffusion(chan)
        else:
            # Constant Cda/Cdm ⇒ the operator (I - Cd*dt*L) is mesh+mask-
            # invariant: cache it and reuse the factorised PC, rebuilding only
            # when the coastline (seaID) moves. Mirrors the marine smoother
            # (smooth=2); bit-faithful to the previous per-step build+solve.
            # Collective rebuild decision (see smooth=2 above): seaID is rank-
            # local but _buildDiffMat + PCSetUp are collective, so reduce the
            # "coastline moved" test across ranks or the solve deadlocks at np>1.
            chan = self._channelMask()
            rebuild = self._hillMat is None or not np.array_equal(
                self.seaID, self._hill_seaID
            )
            if chan is not None:
                # the channel mask changes as the drainage evolves: same
                # collective rebuild rule as the coastline
                rebuild = rebuild or not np.array_equal(chan, self._hill_chan)
            rebuild = COMM.allreduce(rebuild, op=MPI.LOR)
            if rebuild:
                Cd = np.full(self.lpoints, self.Cda, dtype=np.float64)
                Cd[self.seaID] = self.Cdm
                if self._hillMat is not None:
                    self._hillMat.destroy()
                self._hillMat = self._buildDiffMat(
                    Cd * self.dt, fixed=chan, keep=chan is not None
                )
                self._hill_seaID = self.seaID.copy()
                self._hill_chan = None if chan is None else chan.copy()
                self._hill_pc_ready = False
            if self._ksp_hill_lin is None:
                self._ksp_hill_lin = self._makeDiffusionKSP("hilllin_")
            ksp = self._ksp_hill_lin
            ksp.setOperators(self._hillMat, self._hillMat)
            ksp.getPC().setReusePreconditioner(self._hill_pc_ready)
            self._hill_pc_ready = True
            ksp.solve(self.hOld, self.hGlobal)
            safe_garbage_cleanup()
            if chan is not None:
                self._channelDiffusion(chan)

        # Update cumulative erosion/deposition and elevation
        self.tmp.waxpy(-1.0, self.hOld, self.hGlobal)
        self.cumED.axpy(1.0, self.tmp)
        self.dm.globalToLocal(self.cumED, self.cumEDLocal)
        self.dm.globalToLocal(self.hGlobal, self.hLocal)

        if self.memclear:
            del Cd
            gc.collect()

        if self.stratNb > 0:
            self.erodeStrat()
            self._channelComposition()
            self._hillslopeProvFraction()
            self._hillslopeFineFraction()
            self.deposeStrat()

        if MPIrank == 0 and self.verbose:
            print(
                "Compute Linear Hillslope Processes (%0.02f seconds)" % (process_time() - t0),
                flush=True,
            )
        safe_garbage_cleanup()

        return

    def _checkChannelOptions(self):
        """
        Combinations `diffusion: channelQ` does not support (none at present:
        the hillslope laws, stratigraphy, dual lithology, provenance and the
        soil model are all handled). Kept as the single place to refuse one.
        """
        unsupported = []
        if unsupported:
            raise ValueError(
                "diffusion: channelQ is not yet supported with "
                + ", ".join(unsupported) + "."
            )

    def _channelMask(self):
        """
        Local mask of the channel cells excluded from the hillslope diffusion
        (`diffusion: channelQ`, m3/yr): land cells whose discharge reaches the
        threshold. None when the option is off. Uses the local discharge
        (`FAL`, halo-synced), so ghost entries match their owners.
        """
        if self._hillDelivG is None:
            return None
        chan = self.FAL.getArray() >= self.hillChannelQ
        chan[self.seaID] = False
        return chan

    def _channelDiffusion(self, chan, flux=None):
        """
        Hand the hillslope supply of the channel cells to the river load.

        The channel cells were held at their elevation during the diffusion
        solve (identity rows). The volume the hillslopes delivered to each
        one is ``d = dt * div(q)`` at the cell: for the linear law
        ``d = hOld - (A h)`` with the unmasked operator row ``A``
        (`_hillCoeffs`), for the non-linear laws ``dt * flux`` (the kernel's
        flux divergence, passed in ``flux``). Positive ``d`` (material
        received) is added, as a rate, to the routed sediment source of the
        same step (`sedplex._getSedFlux`, which runs after the hillslopes
        when the option is set), or leaves the domain when
        deposition is off (`nodep`); negative ``d`` (a channel cell that
        would have lost material to a lower neighbour) is taken from the cell
        itself, so the volume budget is exact.

        Collective (halo syncs): called on every rank whenever the option is
        on. Scratch Vecs: writes ``self.tmp`` / ``self.tmpL`` (the delivered
        rate, before it is added to `_hillDelivG`); the caller overwrites
        ``self.tmp`` right after.
        """
        self.dm.globalToLocal(self.hGlobal, self.hLocal)
        h = self.hLocal.getArray().copy()
        own = np.zeros(self.lpoints, dtype=bool)
        own[self.glIDs] = True
        ids = np.where(chan & own)[0]
        if flux is not None:
            d = self.dt * flux[ids]
        else:
            ngb = self.FVmesh_ngbID[ids, : self.maxnb]
            coef = self._hillCoeffs[ids]
            nb = np.where(ngb >= 0, ngb, ids[:, None])
            ah = coef[:, 0] * h[ids] + (coef[:, 1 : self.maxnb + 1] * h[nb]).sum(axis=1)
            d = h[ids] - ah          # h[ids] is still hOld (identity rows)
        loss = np.minimum(d, 0.0)
        gain = np.maximum(d, 0.0)
        h[ids] += loss
        self.hLocal.setArray(h)
        self.localToGlobal(self.hLocal, self.hGlobal)
        self.dm.globalToLocal(self.hGlobal, self.hLocal)
        self.hillDelivered += float((gain * self.larea[ids]).sum())
        self._chanIds = ids
        self._chanRate = gain / self.dt
        if not self.nodep and self.stratNb == 0:
            # bulk source, like Eb in _getSedFlux; with stratigraphy the
            # routed source is solid volume: see _channelComposition
            rate = np.zeros(self.lpoints)
            rate[ids] = self._chanRate
            self.tmpL.setArray(rate)
            self.localToGlobal(self.tmpL, self.tmp)
            self._hillDelivG.axpy(1.0, self.tmp)
        return

    def _channelComposition(self):
        """
        With stratigraphy: turn the bulk delivery of each channel cell
        (`_channelDiffusion`) into the total, fine and per-class parts of the
        routed source of the same step, from the material its upslope neighbours
        eroded in this diffusion step. The routed source with stratigraphy is
        the deposit-equivalent thickness of `erodeStrat` (eroded solid over one
        minus the fresh-deposit porosity), not the in-situ bulk.

        Called between ``erodeStrat`` (which gives each eroding node's solid
        eroded thickness ``thCoarse``/``thFine`` and classes ``provEro``) and
        ``deposeStrat``. For a channel cell ``c`` the donors are its higher
        neighbours ``j``, weighted by their creep flux into ``c``,
        ``w_cj = a_cj * max(h_j - h_c, 0)`` (``a`` the FV stencil weight), and
        restricted to those that eroded. The routed rate is the bulk rate
        times the donors' ratio of deposit-equivalent to in-situ eroded
        thickness, split by their fine fraction and class mix. A cell with no
        eroding donor uses a ratio of one, its own surface composition and its
        bedrock class. Donor values are synced from their
        owners (collective; every rank calls it whenever the option is on).

        Scratch Vecs: ``self.tmpL`` / ``self.tmp1`` (not ``self.tmp``, which
        holds the step's elevation change read by ``deposeStrat``).
        """
        if self._chanIds is None or self.nodep or self.stratNb == 0:
            return
        dual = self._hillDelivFine is not None
        prov = self._hillDelivProv is not None

        def sync(arr):
            self.tmpL.setArray(arr)
            self.localToGlobal(self.tmpL, self.tmp1)
            self.dm.globalToLocal(self.tmp1, self.tmpL)
            return self.tmpL.getArray().copy()

        self.dm.globalToLocal(self.hOld, self.tmpL)
        h = self.hLocal.getArray().copy()
        bulk = np.maximum(self.tmpL.getArray() - h, 0.0) / self.dt   # eroded bulk rate
        solid = self.thCoarse + (self.thFine if dual else 0.0)
        frac = np.divide(solid, bulk, out=np.zeros_like(bulk), where=bulk > 0.0)
        frac = sync(np.minimum(frac, 1.0))
        eroding = sync(np.where(bulk > 0.0, 1.0, 0.0)) > 0.5
        if dual:
            ff = sync(np.divide(self.thFine, solid, out=np.zeros_like(solid), where=solid > 0.0))
        if prov:
            ptot = self.provEro.sum(axis=1)
            pf = np.divide(self.provEro, ptot[:, None], out=np.zeros_like(self.provEro),
                           where=ptot[:, None] > 0.0)
            pf = np.column_stack([sync(pf[:, c]) for c in range(self.provNb)])

        ids, rate = self._chanIds, self._chanRate
        Cd = np.full(self.lpoints, self.Cda, dtype=np.float64)
        Cd[self.seaID] = self.Cdm
        if dual:
            Cd = Cd * self._surfaceLithoD()
        a = -sethillslopecoeff(self.lpoints, Cd * self.dt)[ids, 1 : 1 + self.maxnb]
        ngb = self.FVmesh_ngbID[ids, : self.maxnb]
        nb = np.where(ngb >= 0, ngb, ids[:, None])
        w = np.where((a > 0.0) & (ngb >= 0) & eroding[nb],
                     a * np.maximum(h[nb] - h[ids][:, None], 0.0), 0.0)
        wsum = w.sum(axis=1)
        has = wsum > 0.0
        wn = np.divide(w, wsum[:, None], out=np.zeros_like(w), where=has[:, None])

        sfrac = np.where(has, (wn * frac[nb]).sum(axis=1), 1.0)
        srate = rate * sfrac
        full = np.zeros(self.lpoints)
        full[ids] = srate
        self.tmpL.setArray(full)
        self.localToGlobal(self.tmpL, self.tmp1)
        self._hillDelivG.axpy(1.0, self.tmp1)
        if dual:
            own_f = 1.0 - self._surfaceComposition()[ids]
            fcell = np.where(has, (wn * ff[nb]).sum(axis=1), own_f)
            self._hillDelivFine[ids] += srate * fcell
            if self._hillDelivL is not None:
                S = self._litNodeShares(eroding)
                sh = self._litMix(wn, ff[nb], S, nb, ids)
                for l in range(self.litNb):
                    g = fcell if self.litFine[l] else (1.0 - fcell)
                    self._hillDelivL[ids, l] += srate * g * sh[:, l]
        if prov:
            pcell = (wn[:, :, None] * pf[nb]).sum(axis=1)
            none = ~has | (pcell.sum(axis=1) <= 0.0)
            pcell[none] = 0.0
            pcell[none, self.source_class[ids[none]]] = 1.0
            pcell /= pcell.sum(axis=1, keepdims=True)
            self._hillDelivProv[ids] += srate[:, None] * pcell
        return

    def _buildDiffMat(self, Kd, fixed=None, keep=False):
        """
        Assemble the implicit linear-diffusion operator :math:`(I - L)` for the
        finite-volume Laplacian, given per-node coefficients ``Kd`` (m², i.e. a
        diffusivity × time, or the mesh-size-based marine-smoothing coefficient
        ``N · cell_area``).

        Shared by the linear hillslope (``smooth=0``), the ice-surface smoothing
        (``smooth=1``) and the cached marine-smoothing operator (``smooth=2``).

        :arg Kd: per-node diffusion coefficient array (``lpoints``, m²).

        :return: the assembled PETSc diffusion matrix (caller owns it; the
            ``smooth=0/1`` callers destroy it after the solve, the ``smooth=2``
            caller caches it).
        """

        diffCoeffs = sethillslopecoeff(self.lpoints, Kd)
        if keep:
            # unmasked rows, used to measure the flux into fixed channel cells
            self._hillCoeffs = diffCoeffs.copy()
        if self.flatModel:
            diffCoeffs[self.outletIDs, 1:] = 0.0
            diffCoeffs[self.outletIDs, 0] = 1.0
        if fixed is not None:
            # channel cells (`channelQ`): identity rows, held at their elevation
            diffCoeffs[fixed, 1:] = 0.0
            diffCoeffs[fixed, 0] = 1.0

        return self._assembleDiffMat(diffCoeffs)

    def _assembleDiffMat(self, coeffs):
        """
        Assemble a PETSc finite-volume stencil matrix from a per-node
        coefficient array ``coeffs`` of shape ``(lpoints, 1 + maxnb)``: column 0
        is the diagonal, columns ``1..maxnb`` are the off-diagonal entries for
        the ``maxnb`` neighbours in ``self.FVmesh_ngbID``. Used by
        ``_buildDiffMat`` (``sethillslopecoeff`` output) and the lagged-
        diffusivity marine solver (``jacobiancoeff`` output, scaled to
        ``I + dt·L``).

        :arg coeffs: ``(lpoints, 1+maxnb)`` diagonal + neighbour coefficients.

        :return: the assembled PETSc matrix (caller owns / destroys it).
        """

        # One CSR pass (FAMesh._receiverMatrix) instead of one matrix per
        # neighbour summed with Mat.axpy: entries are summed in the same order
        # (diagonal, then neighbour 1, 2, ...), zero entries redirected to the
        # diagonal as before, so the matrix is identical (the 12 axpy's were
        # 0.12 s a step on a 100k margin, rebuilt whenever the coast moves).
        cols = self.FVmesh_ngbID[:, : self.maxnb].astype(np.int64).copy()
        data = coeffs[:, 1 : 1 + self.maxnb]
        zero = data == 0.0
        cols[zero] = np.broadcast_to(
            np.arange(self.lpoints)[:, None], cols.shape)[zero]
        return self._receiverMatrix(coeffs[:, 0], cols, data)

    def _donorDiffCoeffs(self, h, Cd, Cp=None, limit=None, need_res=True):
        r"""
        Finite-volume operator of the deposit diffusion
        :math:`\nabla\cdot(C_d\nabla h)` with an **upslope (donor) face
        diffusivity**: the flux across a face takes the diffusivity of the
        higher of its two cells, the one material leaves. Used by the marine
        and lake diffusion (TS residual/Jacobian, Picard, provenance tracers).

        The Fortran ``fctcoeff``/``jacobiancoeff`` average the two cells
        (``0.5*(ck+cn)``). With ``Cd`` set by the local deposit thickness, a
        bare cell above a deposit then sheds BED material at half the deposit's
        diffusivity; ``_diffuseOcean`` clips the bed loss to zero and keeps the
        gain downslope, so on steep bathymetry the diffused deposit carried ~2x
        its input volume and the mass rescale halved every deposit. With the
        donor rule a bare cell keeps only ``minDiff`` and cannot lose bed.
        Each face flux is computed once from shared halo values, so the scheme
        is conservative and partition-independent (owned rows only are used).
        Ties (equal ``h``) take the larger diffusivity on both sides.

        :arg h: local surface ``bed + deposit`` (lpoints), halo-synced
        :arg Cd: local diffusivity (lpoints); ``Cd == 0`` closes the face
        :arg Cp: optional ``dCd/dh`` (lpoints) for the Newton Jacobian
        :arg limit: optional ``(avail, dt)``: supply limiter. A cell cannot
            export more fresh deposit in ``dt`` than the ``avail`` thickness it
            carries: its outgoing faces are scaled by
            ``R = min(1, avail / (dt * outflow))``, with ``R`` synced from the
            owner to the ghosts (a ghost's outflow sees a truncated
            neighbourhood). Without it a thin deposit on a steep slope with a
            large ``Cd*dt/dx^2`` drains below its bed in one sub-step and the
            ``>= 0`` clip creates volume (rescale ~0.4-0.5 on a 10 km global
            run). Collective when given.

        :arg need_res: compute the residual. Without it (and without ``Cp``)
            the coefficients come from the Fortran ``donordiff``: the same
            operations in the same order, so identical coefficients, ~2.5x
            faster (the Picard solver builds up to 40 operators a step). Its
            residual would differ by an ulp (the compiler fuses ``v*dz`` into
            the sum), so it is not computed there (``None`` is returned).

        :return: ``coeffs`` (lpoints, 1+K) of ``L`` (col 0 diagonal, cols
            ``1..K`` the ``FVmesh_ngbID`` neighbours) and the residual
            ``L h`` (lpoints, or None without ``need_res``).
        """

        ngb = self.FVmesh_ngbID
        if self._fvFaceW is None:
            g = jacobiancoeff(h, np.ones(self.lpoints), np.zeros(self.lpoints))
            self._fvFaceW = -g[:, 1 : 1 + ngb.shape[1]]
        if Cp is None and not need_res:
            return self._donorDiffCoeffsF(h, Cd, limit), None

        # Rows with Cd == 0 have every face closed (`gate`), so their
        # coefficients and residual are exact zeros: build the (rows, K)
        # arrays on the rows with Cd > 0 only (the marine/lake cells). Row
        # sums add the K columns in order (`_rowsum`): NumPy's `sum(axis=1)`
        # changes its order with the array size, so the old sums depended on
        # the number of local nodes (1-ulp, partition-dependent).
        act = np.where(Cd > 0.0)[0]
        W = self._fvFaceW[act]
        ngb = ngb[act]
        valid = (W > 0.0) & (ngb >= 0)
        nn = np.where(valid, ngb, 0)

        hk = h[act, None]
        hn = h[nn]
        ck = Cd[act, None]
        cn = Cd[nn]
        gate = valid & (ck > 0.0) & (cn > 0.0)
        donor_k = (hk > hn) | ((hk == hn) & (ck >= cn))
        cf = np.where(donor_k, ck, cn)
        v = np.where(gate, cf * W, 0.0)
        dz = hk - hn
        if limit is not None:
            avail, dtl = limit
            out = np.zeros(self.lpoints)
            out[act] = dtl * _rowsum(np.where(donor_k, v * np.maximum(dz, 0.0), 0.0))
            R = np.ones(self.lpoints)
            over = out > avail
            R[over] = np.maximum(avail[over], 0.0) / out[over]
            if self._limG is None:
                self._limL = self.hLocal.duplicate()
                self._limG = self.hGlobal.duplicate()
            self._limL.setArray(R)
            self.localToGlobal(self._limL, self._limG)
            self.dm.globalToLocal(self._limG, self._limL)
            R = self._limL.getArray().copy()
            v = v * np.where(donor_k, R[act, None], R[nn])

        coeffs = np.zeros((self.lpoints, 1 + ngb.shape[1]))
        coeffs[act, 0] = _rowsum(v)
        coeffs[act, 1:] = -v
        if Cp is not None:
            # d/dh of the donor's Cd(h) term: W * Cp_donor * (h_k - h_n).
            dflux = np.where(gate, W * dz, 0.0)
            pk = Cp[act, None]
            pn = Cp[nn]
            coeffs[act, 0] += _rowsum(np.where(donor_k, pk * dflux, 0.0))
            coeffs[act, 1:] += np.where(donor_k, 0.0, pn * dflux)
        res = np.zeros(self.lpoints)
        res[act] = _rowsum(v * dz)

        return coeffs, res

    def _donorDiffCoeffsF(self, h, Cd, limit=None):
        """
        Coefficients of ``_donorDiffCoeffs`` (no Jacobian term, no residual)
        from the Fortran ``donordiff``: identical values. With ``limit`` the
        first call gives each row's outflow, the limiter ``R`` is synced from
        the owners to the ghosts as in the NumPy path (collective), and a
        second call applies it.

        :arg h: local surface (lpoints), halo-synced
        :arg Cd: local diffusivity (lpoints)
        :arg limit: optional ``(avail, dt)`` supply limiter
        :return: ``coeffs`` (lpoints, 1+K)
        """
        if self._fvFaceW is None:
            g = jacobiancoeff(h, np.ones(self.lpoints), np.zeros(self.lpoints))
            self._fvFaceW = -g[:, 1 : 1 + self.FVmesh_ngbID.shape[1]]
        if getattr(self, "_fvNgbT", None) is None:
            # (faces, nodes) Fortran views of the row-major (nodes, faces)
            # arrays: no copy, a node's faces are contiguous.
            self._fvNgbT = np.ascontiguousarray(self.FVmesh_ngbID, dtype=np.int32).T
            self._fvFaceWT = np.ascontiguousarray(self._fvFaceW).T
        ones = np.ones(self.lpoints)
        if limit is None:
            coeffs, _ = donordiff(h, Cd, self._fvFaceWT, self._fvNgbT, ones, 0.0, 0)
            return coeffs.T
        avail, dtl = limit
        _, out = donordiff(h, Cd, self._fvFaceWT, self._fvNgbT, ones, dtl, 0)
        R = np.ones(self.lpoints)
        over = out > avail
        R[over] = np.maximum(avail[over], 0.0) / out[over]
        if self._limG is None:
            self._limL = self.hLocal.duplicate()
            self._limG = self.hGlobal.duplicate()
        self._limL.setArray(R)
        self.localToGlobal(self._limL, self._limG)
        self.dm.globalToLocal(self._limG, self._limL)
        R = self._limL.getArray().copy()
        coeffs, _ = donordiff(h, Cd, self._fvFaceWT, self._fvNgbT, R, dtl, 1)
        return coeffs.T

    def _assembleDiffMatCSR(self, coeffs):
        """
        Single-pass CSR assembly of the FV stencil matrix from ``coeffs``
        ``(lpoints, 1+maxnb)`` (col 0 = diagonal, cols ``1..maxnb`` = neighbour
        entries for ``self.FVmesh_ngbID``). Equivalent to ``_assembleDiffMat``
        (diag + per-neighbour axpy) but builds the matrix in ONE
        ``setValuesLocalCSR`` pass — ``ADD_VALUES`` sums shared columns exactly,
        mirroring ``seaplex._matOcean`` (#450). Much cheaper than the 12-axpy
        loop, used in the Picard hot loop (`_diffuseImplicitPicard`), which
        rebuilds the operator every iteration.

        ``_assembleDiffMat`` (the cached smoother / linear-hillslope operators,
        #457 / #459) is not this function: it sums each entry in the order of
        the former per-neighbour axpy's (``FAMesh._receiverMatrix``), so those
        operators stay bit-identical; this one uses ADD_VALUES.

        :arg coeffs: ``(lpoints, 1+maxnb)`` diagonal + neighbour coefficients.

        :return: the assembled PETSc matrix (caller owns / destroys it).
        """

        nnz = 1 + self.maxnb
        nodes = np.arange(self.lpoints, dtype=petsc4py.PETSc.IntType)
        ngb = self.FVmesh_ngbID[:, : self.maxnb].astype(petsc4py.PETSc.IntType).copy()
        offvals = coeffs[:, 1 : 1 + self.maxnb].copy()
        # Redirect zero-valued neighbour entries to the diagonal so the column
        # index is always valid (adds 0 under ADD_VALUES) — matches the
        # `indices[ids] = ids` trick in _assembleDiffMat.
        zero = offvals == 0.0
        ngb[zero] = np.broadcast_to(nodes[:, None], ngb.shape)[zero]

        cols = np.empty((self.lpoints, nnz), dtype=petsc4py.PETSc.IntType)
        cols[:, 0] = nodes
        cols[:, 1:] = ngb
        vals = np.empty((self.lpoints, nnz), dtype=np.float64)
        vals[:, 0] = coeffs[:, 0]
        vals[:, 1:] = offvals
        indptr = np.arange(
            0, self.lpoints * nnz + 1, nnz, dtype=petsc4py.PETSc.IntType
        )

        M = self._matrix_build(nnz=(nnz, nnz))
        M.assemblyBegin()
        M.setValuesLocalCSR(
            indptr,
            cols.ravel(),
            vals.ravel(),
            addv=petsc4py.PETSc.InsertMode.ADD_VALUES,
        )
        M.assemblyEnd()

        return M

    def _makeDiffusionKSP(self, prefix):
        """
        Create a cached KSP for a linear diffusion / smoothing solve: PETSc
        Richardson + block-Jacobi (matching ``flowplex._solve_KSP``), nonzero
        initial guess, with the per-rank ILU pivots shifted so the block-Jacobi
        ``PCSetUp`` cannot fail on a degenerate / ocean-only partition. The
        options prefix scopes that shift (and any user override) to this solver
        only. Shared by the cached marine smoother (``_solveSmooth``) and the
        cached linear hillslope (``_hillSlope`` smooth=0).

        :arg prefix: PETSc options prefix for this KSP (e.g. ``"marsmooth_"``).

        :return: the configured PETSc KSP (caller caches and owns it).
        """

        ksp = petsc4py.PETSc.KSP().create(PCOMM)
        ksp.setType("richardson")
        ksp.getPC().setType("bjacobi")
        ksp.setTolerances(rtol=self.rtol)
        ksp.setInitialGuessNonzero(True)
        ksp.setOptionsPrefix(prefix)
        petsc4py.PETSc.Options()[f"{prefix}sub_pc_factor_shift_type"] = "nonzero"
        ksp.setFromOptions()

        return ksp

    def _solveSmooth(self, rhs, sol):
        """
        Solve one implicit step of the cached marine-smoothing diffusion
        operator (see ``_hillSlope`` ``smooth=2``).

        The operator (``self._smoothMat``) is rebuilt only when the coastline
        moves, so the block-Jacobi/ILU preconditioner is factorised once and
        **reused** across every step with an unchanged land/sea mask — that
        factorisation (not the 1-iteration Richardson solve) was the dominant
        per-step cost of the previous build-from-scratch approach.

        :arg rhs: PETSc global Vec — the field to smooth (read).
        :arg sol: PETSc global Vec — the smoothed result (written; scratch
            ``self.tmp`` at the call site).
        """

        if self._ksp_smooth is None:
            self._ksp_smooth = self._makeDiffusionKSP("marsmooth_")

        ksp = self._ksp_smooth
        ksp.setOperators(self._smoothMat, self._smoothMat)
        # Reuse the factorised preconditioner unless the operator was just
        # rebuilt (coastline moved) — then PCSetUp runs once for the new matrix.
        # (setReusePreconditioner lives on the PC, not the KSP, in petsc4py.)
        ksp.getPC().setReusePreconditioner(self._smooth_pc_ready)
        self._smooth_pc_ready = True
        ksp.solve(rhs, sol)
        safe_garbage_cleanup()

        return

    def _diff_nl_monitor(self, snes, its, norm):
        """
        Non-linear diffusion solver convergence evaluation.
        """

        if MPIrank == 0 and its % 5 == 0:
            print(f"  ---  Non-linear hillslope solver iteration {its}, Residual norm: {norm}", flush=True)

    def _form_residual_nl_hillslope(self, snes, h, F):
        """
        The nonlinear system (SNES) at each time step is solved iteratively by assessing the residual of the hillslope equation.

        Parameters:
        -----------
        snes : PETSc.SNES: The snes object.
        h : PETSc.Vec: The current solution vector (h^{n+1}) at the new time step.
        F : PETSc.Vec: The residual vector to be filled.

        Scratch Vecs: writes ``self.hl`` (the local iterate). The slope
        magnitude goes through the dedicated ``_snes_hill_sG``/``_snes_hill_sL``
        pair, not a shared scratch Vec.
        """

        # Current state
        self.dm.globalToLocal(h, self.hl)
        h_array = self.hl.getArray()

        # Gradient magnitude per node (the law's slope S). A ghost's value is
        # computed on a truncated neighbourhood, so take every node's value
        # from its owner before a face reads it (collective: every rank runs
        # the residual).
        slp = cellslope(self.lpoints, h_array)
        self._snes_hill_sG.setArray(slp[self.glIDs])
        self.dm.globalToLocal(self._snes_hill_sG, self._snes_hill_sL)
        slp = self._snes_hill_sL.getArray()

        if self.K_sc == 0:
            val = hillslp_nl(self.lpoints, h_array, self.Cd_nl, slp, self.K_nl, -1)
        else:
            val = hillslp_nl(self.lpoints, h_array, self.Cd_nl, slp, self.K_sc, self.K_nb)

        if self.flatModel:
            val[self.outletIDs] = 0.
        if getattr(self, "_nlChan", None) is not None:
            # channel cells (`channelQ`) are held fixed; keep their flux
            # divergence for `_channelDiffusion`
            self._nlFlux = val.copy()
            val[self._nlChan] = 0.

        # Residuals
        res = h_array - self.hOldArray - self.dt * val

        # Residual vector
        F.setArray(res[self.glIDs])

        return

    def _hillSlopeNL(self):
        r"""
        This function computes hillslope using a **non-linear** diffusion law:

        .. math::
          \frac{\partial h}{\partial t}= \nabla \cdot \left( C_d(h) \nabla h \right)

        Three flux laws are available based on user defined parameters (S the
        gradient magnitude, see ``cellslope``):

        1. power law ``q = D S^p`` (``hillslopenl: p``), the non-critical model of `Wang et al. (2024) <https://www.sciencedirect.com/science/article/pii/S0169555X24001053>`_;
        2. truncated Taylor series ``q = D S [1 + (S/Sc)^2 + ... + (S/Sc)^(2(N-1))]`` (``hillslopeSc``, ``hillslopeNb: N``), `Barnhart et al. (2019) <https://gmd.copernicus.org/articles/12/1267/2019/gmd-12-1267-2019.pdf>`_ Eq. 14;
        3. critical-slope law ``q = D S / (1 - (S/Sc)^2)`` (``hillslopeNb: 0``), Roering et al. (1999), with ``S/Sc`` capped at 0.8.

        Validated against exact steady ridges in ``benchmarks/test_hillslope_nonlinear.py``.

        .. note::
            The SNES forms no Jacobian: it is a limited-memory quasi-Newton (L-BFGS) with a matrix-free critical-point line search (options prefix ``hillnl_``).
        """

        t0 = process_time()

        self.hGlobal.copy(result=self.hOld)
        self.Cd_nl = np.full(self.lpoints, self.Cda, dtype=np.float64)
        self.Cd_nl[self.seaID] = self.Cdm
        # Dual-lithology (Phase 7): scale the non-linear diffusivity by the
        # surface composition so fines diffuse faster (neutral when single-
        # fraction / no contrast).
        if self.stratLith:
            self.Cd_nl = self.Cd_nl * self._surfaceLithoD()
        self.hOldArray = self.hLocal.getArray().copy()
        self._nlChan = self._channelMask()

        if self._snes_hill is None:
            snes = petsc4py.PETSc.SNES().create(comm=PCOMM)
            snes.setTolerances(rtol=self.snes_rtol, atol=self.snes_atol,
                               max_it=self.snes_maxit,
                               stol=0.0)
            if self.verbose:
                snes.setMonitor(self._diff_nl_monitor)
            self._snes_hill_f = self.hGlobal.duplicate()
            self._snes_hill_sG = self.hGlobal.duplicate()
            self._snes_hill_sL = self.hLocal.duplicate()
            snes.setFunction(self._form_residual_nl_hillslope, self._snes_hill_f)
            # Limited-memory quasi-Newton (L-BFGS) with the matrix-free
            # critical-point line search, as in soilSPL/nlSPL. The previous
            # bare `ngmres` ignored its KSP/PC and aborted inside its SVD
            # ("SVD generated inconsistent output") at the first step on a
            # 10 m mesh (diffusion number ~10), for the Taylor-series law
            # before and after the 2026-11 flux-law fix.
            prefix = "hillnl_"
            snes.setOptionsPrefix(prefix)
            snes.setType("qn")
            petsc_options = petsc4py.PETSc.Options()
            if not petsc_options.hasName(prefix + "snes_qn_type"):
                petsc_options[prefix + "snes_qn_type"] = "lbfgs"
            if not petsc_options.hasName(prefix + "snes_linesearch_type"):
                petsc_options[prefix + "snes_linesearch_type"] = "cp"
            snes.setFromOptions()
            self._snes_hill_x = self.hGlobal.duplicate()
            self._snes_hill = snes

        snes = self._snes_hill
        x = self._snes_hill_x
        self.hGlobal.copy(result=x)
        snes.solve(None, x)
        r = snes.getConvergedReason()
        if r < 0 and MPIrank == 0:
            print(
                "Non-linear hillslope SNES failed to converge after %d iterations (reason %d)"
                % (snes.getIterationNumber(), r),
                flush=True,
            )

        x.copy(result=self.hGlobal)
        if self._nlChan is not None:
            # flux into the fixed channel cells at the converged state
            self._form_residual_nl_hillslope(snes, x, self._snes_hill_f)
            self._channelDiffusion(self._nlChan, flux=self._nlFlux)

        # Update cumulative erosion/deposition and elevation
        self.tmp.waxpy(-1.0, self.hOld, self.hGlobal)
        self.cumED.axpy(1.0, self.tmp)
        self.dm.globalToLocal(self.cumED, self.cumEDLocal)
        self.dm.globalToLocal(self.hGlobal, self.hLocal)

        if self.stratNb > 0:
            self.erodeStrat()
            self._channelComposition()
            self._hillslopeProvFraction()
            self._hillslopeFineFraction()
            self.deposeStrat()

        if MPIrank == 0 and self.verbose:
            print(
                "Compute Non-Linear Hillslope Processes (%0.02f seconds)" % (process_time() - t0),
                flush=True,
            )
        safe_garbage_cleanup()

    def _hillslopeFineFraction(self, eroded=True):
        r"""
        Dual lithology: set the fine fraction of the hillslope-creep deposit
        (``depoFineFrac``, read by ``deposeStrat``) from the material that
        arrived by creep, instead of the value the last river, pit or marine
        deposition left there.

        For each node that gained elevation in the step, the fine fraction is
        the creep-flux-weighted mix of its higher neighbours' material,

        .. math::
            f_i = \frac{\sum_j a_{ij}\,\max(z_j - z_i, 0)\,f_j}
                       {\sum_j a_{ij}\,\max(z_j - z_i, 0)},

        with ``a_ij`` the FV creep stencil weight, ``z`` the pre-diffusion
        elevation and ``f_j`` the fine fraction (deposit-equivalent bulk) of
        what donor ``j`` lost: its eroded ``thFine / (thCoarse + thFine)``
        when ``eroded`` (called after ``erodeStrat``) and the donor eroded,
        else its surface composition (the soil-model creep path, which does
        not call ``erodeStrat``). A deposit with no higher neighbour keeps its
        own surface composition. Until 2026-11 hillslope deposits used the
        stale routed value, which created fine sediment under strong
        diffusion (+2.4 % at Ka = 1e5, +19 % at 1e7 on the dual fixture).

        Reads the step's elevation change from ``self.tmp`` (not modified).
        Scratch: ``self.tmpL`` and the cached ``_ffG``/``_ffL`` pair.
        Collective (owner -> ghost sync); called on every rank.
        """
        if not getattr(self, "stratLith", False):
            return
        self.dm.globalToLocal(self.tmp, self.tmpL)
        dz = self.tmpL.getArray().copy()
        zOld = self.hLocal.getArray() - dz
        surf = 1.0 - self._surfaceComposition()
        if eroded:
            tot = self.thCoarse + self.thFine
            ff = np.where(tot > 0.0, np.divide(self.thFine, tot, out=np.zeros_like(tot),
                                                where=tot > 0.0), surf)
        else:
            ff = surf.copy()
        self._ffL.setArray(ff)
        self.localToGlobal(self._ffL, self._ffG)
        self.dm.globalToLocal(self._ffG, self._ffL)
        ff = self._ffL.getArray().copy()

        Cd = np.full(self.lpoints, self.Cda, dtype=np.float64)
        Cd[self.seaID] = self.Cdm
        Cd = Cd * self._surfaceLithoD()
        a = -sethillslopecoeff(self.lpoints, Cd * self.dt)[:, 1 : 1 + self.maxnb]
        ngb = self.FVmesh_ngbID[:, : self.maxnb]
        nb = np.where(ngb >= 0, ngb, np.arange(self.lpoints)[:, None])
        w = np.where((a > 0.0) & (ngb >= 0),
                     a * np.maximum(zOld[nb] - zOld[:, None], 0.0), 0.0)
        wsum = w.sum(axis=1)
        mix = np.divide((w * ff[nb]).sum(axis=1), wsum,
                        out=surf.copy(), where=wsum > 0.0)
        dep = dz > 0.0
        self.depoFineFrac[dep] = np.clip(mix[dep], 0.0, 1.0)
        if getattr(self, "_litMulti", False):
            S = self._litNodeShares(None if not eroded else
                                    (self.thCoarse + self.thFine) > 0.0)
            own = np.arange(self.lpoints)
            wsum_ = np.where(wsum > 0.0, wsum, 1.0)
            sh = self._litMix(w / wsum_[:, None], ff[nb], S, nb, own)
            for l in range(self.litNb):
                self.litShare[l][dep] = np.clip(sh[dep, l], 0.0, 1.0)
        return

    def _hillslopeProvFraction(self):
        r"""
        In-model provenance: set the per-class composition of the hillslope-creep
        **deposit** (``depoProvFrac``, read by ``deposeStrat``) to the flux-
        weighted mix of the material eroded from the upslope neighbours that fed
        each deposition node — threading provenance through the hillslope
        diffusion the same way it is threaded through the river/marine routing.

        Called **between** ``erodeStrat`` (which produces ``provEro``, the per-
        class composition of the material stripped from each eroding node) and
        ``deposeStrat`` (which lays the creep deposit down). For each node that
        gained elevation this step (``Δh > 0``) the deposited material arrived by
        diffusive creep from its higher neighbours, so its composition is

        .. math::
            \mathrm{depoProvFrac}_i = \frac{\sum_j a_{ij}\,\max(z_j - z_i, 0)\,
            c_j}{\sum_j a_{ij}\,\max(z_j - z_i, 0)}

        with ``a_ij`` the FV creep stencil weight (``sethillslopecoeff``, the same
        operator the diffusion solve used), ``z`` the pre-diffusion elevation and
        ``c_j`` the eroded composition at the donor ``j`` (``provEro`` normalised,
        ghost-synced so cross-partition donors carry their owner's value). Creep
        is short-range (small ``Cd``), so this is dominated by the immediately
        higher neighbours — the physically-derived alternative to the bedrock-
        ``source_class`` fallback in ``deposeStrat``. Deposition nodes with no
        higher contributing neighbour are left to that fallback (zeroed here).

        Uses ``self.tmpL`` / ``self.tmp1`` as scratch; deliberately does NOT
        touch ``self.tmp`` (which holds Δh, read by ``erodeStrat``/``deposeStrat``).
        """

        if not getattr(self, "provOn", False):
            return

        nC = self.provNb
        maxnb = self.maxnb

        # Pre-diffusion elevation (incl. ghosts) and this step's elevation change.
        self.dm.globalToLocal(self.hOld, self.tmpL)
        zOld = self.tmpL.getArray().copy()
        dz = self.hLocal.getArray() - zOld

        # Donor (eroded) composition per node, ghost-synced so cross-partition
        # neighbours carry their owner's value (provEro owned rows are exact).
        prov = self.provEro
        ptot = prov.sum(axis=1)
        comp = np.divide(
            prov, ptot[:, None], out=np.zeros_like(prov), where=ptot[:, None] > 0.0
        )
        for c in range(nC):
            self.tmpL.setArray(comp[:, c])
            self.localToGlobal(self.tmpL, self.tmp1)
            self.dm.globalToLocal(self.tmp1, self.tmpL)
            comp[:, c] = self.tmpL.getArray()

        # FV creep stencil weights a_ij (>= 0) = -off-diagonal of (I - L), the
        # same operator the diffusion solve used. Rebuilt from Cd here (the
        # cached non-dual operator does not keep Cd around).
        Cd = np.full(self.lpoints, self.Cda, dtype=np.float64)
        Cd[self.seaID] = self.Cdm
        if self.stratLith:
            Cd = Cd * self._surfaceLithoD()
        coeffs = sethillslopecoeff(self.lpoints, Cd * self.dt)
        a = -coeffs[:, 1 : 1 + maxnb]
        ngb = self.FVmesh_ngbID[:, :maxnb]
        selfidx = np.arange(self.lpoints)

        # Flux-weighted inflow composition from the higher (donor) neighbours.
        num = np.zeros((self.lpoints, nC))
        den = np.zeros(self.lpoints)
        for k in range(maxnb):
            w = a[:, k]
            j = ngb[:, k].copy()
            bad = w <= 0.0
            j[bad] = selfidx[bad]                  # f == 0 there; keep index valid
            f = w * np.maximum(zOld[j] - zOld, 0.0)
            den += f
            num += f[:, None] * comp[j, :]

        # Assign the routed composition at deposition nodes; nodes with no
        # contributing higher neighbour are zeroed so deposeStrat falls back to
        # the in-situ bedrock source_class.
        depo = dz > 0.0
        self.depoProvFrac[depo, :] = 0.0
        good = depo & (den > 0.0)
        self.depoProvFrac[good, :] = num[good, :] / den[good, None]
        return

        return

    def getHillslope(self):
        """
        This function is the main entry point to compute linear and non-linear hillslope processes. 
        """

        h = self.hLocal.getArray().copy()
        sea = h <= self.sealevel
        if getattr(self, "seaConnected", False):
            sea &= ~self._landlocked(h)        # landlocked basins are lakes
        self.seaID = np.where(sea)[0]

        # Specify the hillslope diffusion law to use
        if self.cptSoil:
            self.diffuseSoil()
            return

        if self.K_nl == 1.0 and self.K_sc == 0.0:
            self._hillSlope(smooth=0)
        else:
            self._hillSlopeNL()

        # Update layer elevation
        if self.stratNb > 0:
            self.elevStrat()
        if self.memclear:
            del h
            gc.collect()

        # Update erosion/deposition rates
        self.dm.globalToLocal(self.tmp, self.tmpL)
        add_rate = self.tmpL.getArray() / self.dt
        self.tmpL.setArray(add_rate)
        self.EbLocal.axpy(1.0, self.tmpL)

        if self.memclear:
            del add_rate
            gc.collect()

        return

    def hillslopeBeforeRouting(self):
        """
        Hillslope step run between the river incision and the sediment
        routing (`Model.runProcesses`, only with `diffusion: channelQ` and
        deposition on), so the volume the hillslopes deliver to channel cells
        (`_hillDelivG`, `_hillDelivFine`, `_hillDelivProv`) is routed by this
        step's `sedChange` instead of the next one.

        With stratigraphy, the hillslope `erodeStrat` overwrites the eroded
        thicknesses of the river step (`thCoarse`, `thFine`, `provEro`) that
        `sedplex._getSedFlux` routes next; they are saved and restored around
        the hillslope step (the `glacialTill` pattern).
        """
        saved = {}
        if self.stratNb > 0:
            for key in ("thCoarse", "thFine", "provEro", "thL"):
                val = getattr(self, key, None)
                if val is not None:
                    saved[key] = val.copy()
        self.getHillslope()
        for key, val in saved.items():
            setattr(self, key, val)

        return

    def _evalFunctionMardDiff(self, ts, t, x, xdot, f):
        """
        The non-linear system for freshly-deposited marine sediments diffusion at each time step is solved iteratively using PETSc time stepping and SNES solution and is based on Rosenbrock W-scheme (``rosw``).

        Here we evaluate the residual function on a DMPlex for an implicit time-stepping method.

        Parameters:
        -----------
        ts : PETSc.TS: The time-stepper object.
        t : float: The current time.
        x : PETSc.Vec: The current solution vector (h^{n+1}) at the new time step.
        xdot : PETSc.Vec: The time derivative approximation (h^{n+1} - h^n) / dt.
        f : PETSc.Vec: The residual vector to be filled.
        """

        self.dm.globalToLocal(x, self.hl)
        with self.hl as hl, self.hLocal as zb, xdot as hdot:
            dh = hl - zb
            dh[dh < 0.1] = 0.0
            if self.dlim:
                Cd = self.minDiff_vec + np.multiply(self.Cd, dh / (dh + self.Dlimit))
            else:
                Cd = self.minDiff_vec + np.multiply(self.Cd, (1.0 - np.exp(-self.dexp * dh)))
            _, nlvec = self._donorDiffCoeffs(hl, Cd)
            f.setArray(hdot + nlvec[self.glIDs])

        return

    def _evalJacobianMardDiff(self, ts, t, x, xdot, a, A, B):
        """
        The non-linear system for freshly-deposited marine sediments diffusion at each time step is solved iteratively using PETSc time stepping and SNES solution and is based on Rosenbrock W-scheme (``rosw``).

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

        with self.hl as hl, self.hLocal as zb:
            dh = hl - zb
            dh[dh < 0.1] = 0.0
            if self.dlim:
                Cd = self.minDiff_vec + np.multiply(self.Cd, dh / (dh + self.Dlimit))
            else:
                Cd = self.minDiff_vec + np.multiply(self.Cd, (1.0 - np.exp(-self.dexp * dh)))

            # Coefficient derivatives
            if self.dlim:
                Cp = np.multiply(self.Cd, self.Dlimit / (dh + self.Dlimit)**2)
            else:
                Cp = np.multiply(self.Cd, self.dexp * np.exp(-self.dexp * dh))
            nlC, _ = self._donorDiffCoeffs(hl, Cd, Cp)
            diag = a + nlC[:, 0]
            offdiag = nlC[:, 1:]
            # Combine the diagonal and off-diagonal columns into one array for setting values in the matrix
            ngb_cols = self.FVmesh_ngbID[self.glIDs, :]
            cols_2d = np.column_stack([self.glIDs[:, None], ngb_cols]).astype(
                petsc4py.PETSc.IntType
            )
            vals_2d = np.column_stack([diag[self.glIDs, None], offdiag[self.glIDs]])
            for i, row in enumerate(self.glIDs):
                B.setValuesLocal(row, cols_2d[i], vals_2d[i])
            B.assemble()

            if A != B:
                A.assemble()

        return True

    def _evalSolutionMardDiff(self, t, x):
        """
        Evaluate the initial solution of the SNES system.
        """

        assert t == 0.0, "only for t=0.0"
        x.setArray(self.h.getArray())

        return

    def _diffuseOcean(self, dh, provThick=None):
        r"""
        For river-transported sediments reaching the marine realm, this function computes the related marine deposition diffusion. It is based on a non-linear diffusion approach.

        .. math::
          \frac{\partial h}{\partial t}= \nabla \cdot \left( C_d(h) \nabla h \right)

        It calls the following *private functions*:

        - _evalFunctionMardDiff
        - _evalJacobianMardDiff
        - _evalSolutionMardDiff

        .. note::

            PETSc SNES and time stepping TS approaches are used to solve the non-linear equation above over the considered time step.

        :arg dh: Numpy Array of incoming marine depositional thicknesses
        :arg provThick: optional per-class incoming deposit thickness
            ``(lpoints, provNb)`` with ``Σ_c provThick == dh``. When given, the
            per-class thickness is diffused by the SAME marine operator (see
            ``_diffuseProvTracers``) so the source label follows the sediment as
            it spreads, and the post-diffusion composition is stored in
            ``self._marDiffProv``.
        """

        t0 = process_time()
        # With the Picard solver the columns ride the solve's own face fluxes
        # (`_carryColumns`): `_colCarry` holds their volumes and is advanced
        # in each sub-step. The TS solver leaves it untouched (then the
        # separate column diffusion of `_diffuseProvTracers` is used).
        carry = (provThick is not None and self._colFluxOn
                 and getattr(self, "marineSolver", "ts") in ("picard", "linear"))
        self._colCarry = provThick * self.larea[:, None] if carry else None
        self._colCarried = False
        ndepo = self._diffuseImplicit(
            dh, self.seaID, self.nlK, label="marine"
        )
        carried = self._colCarry if self._colCarried else None
        self._colCarry = None

        # Mass conservation. `_diffuseImplicit` solves the diffusion on the
        # ABSOLUTE seafloor (`bed + dh`) and clamps its result to >= 0 (a fresh
        # deposit cannot erode the pre-existing bed). Over steep marine
        # bathymetry that clamp is asymmetric: it keeps the basin-fill half of
        # the otherwise volume-conserving smoothing and discards the paired
        # highs-erosion half, so the returned deposit can carry several times
        # the incoming volume (observed ~5x on a real-Earth run) -- deposited
        # sediment appearing from nowhere and breaking the mass budget. The
        # continental large-pit path absorbs the identical drift with a mass
        # rescale (`sedplex._diffuseLargePit`; see dep.rst "A final per-pit mass
        # rescale absorbs any boundary drift introduced by the diffusion") but
        # the marine path had none. Rescale the (>=0) diffused deposit so its
        # volume matches the incoming marine deposit volume. This is a no-op
        # once deposits sit on gentle slopes (the clamp then discards ~nothing).
        # Since 2026-11-12 the operator uses an upslope face diffusivity
        # (`_donorDiffCoeffs`), so a bare cell no longer sheds bed and the raw
        # output conserves volume to ~1e-8: the rescale is a safety net and
        # should print ~1. A value far from 1 points to a bug.
        owned = self.inIDs == 1
        vin = COMM.allreduce(
            float(np.sum((dh * self.larea)[owned])), op=MPI.SUM
        )
        vout = COMM.allreduce(
            float(np.sum((ndepo * self.larea)[owned])), op=MPI.SUM
        )
        if vout > 0.0:
            scale = vin / vout
            # Diagnostic: this is the ONE global amplifier in the marine path.
            # scale < 1 is the expected case (the >= 0 clamp inflated the
            # deposit over steep bathymetry). scale > 1 means the clamped solve
            # LOST volume, so the rescale is multiplying every marine deposit
            # up -- a factor well above 1 turns a normal clinoform into a
            # needle at its thickest cell.
            if MPIrank == 0 and getattr(self, "verbose", False):
                print(
                    "  Marine diffusion mass rescale: %.6g (in %.4e m3, "
                    "out %.4e m3)" % (scale, vin, vout),
                    flush=True,
                )
            ndepo = ndepo * scale
            if provThick is not None:
                provThick = provThick * scale

        self.tmpL.setArray(ndepo)
        self.localToGlobal(self.tmpL, self.tmp)

        if carried is not None:
            q = carried / self.larea[:, None]
            q[q < 0.0] = 0.0
            if vout > 0.0:
                q *= scale
            self._marDiffProv = q
        elif provThick is not None:
            self._diffuseProvTracers(ndepo, provThick)

        if MPIrank == 0 and self.verbose:
            print(
                "Marine diffusion total (%0.02f seconds)" % (process_time() - t0),
                flush=True,
            )

        if self.memclear:
            del ndepo
            gc.collect()
        safe_garbage_cleanup()

        return

    def _diffuseColumns(self, coeffs, cols, nsub):
        """
        ``nsub`` backward-Euler sub-steps ``M x_new = x_old`` of several
        columns at once, with ``M`` the stencil ``coeffs`` (the operator of
        ``_diffuseProvTracers``), by the iteration of its KSP (Richardson,
        block-Jacobi ILU(0) in natural ordering, warm start from the previous
        sub-step, stopped when the preconditioned residual is below ``rtol``
        times the preconditioned right-hand side, PETSc's default test) but
        on all columns together, one fused iteration per call (Fortran
        ``richilu0``: residual, ILU(0) solve and update; ``ilu0fact`` factorises
        once per call), each sub-step started from the linear extrapolation of
        the last two. Equal to the per-column solves to their tolerance.
        Collective (one halo update per column and one reduction per
        iteration).

        Scratch Vecs: none (halo updates through its own ``_colG``/``_colL``,
        since the caller holds results in the shared ones).

        :arg coeffs: stencil (lpoints, 1 + maxnb): diagonal, then neighbours
        :arg cols: initial columns (lpoints, nC), local
        :arg nsub: number of sub-steps
        :return: columns after the sub-steps (lpoints, nC), ghosts synced,
            or None when the factorisation fails on a rank (zero pivot)
        """
        own = self.glIDs
        nown = len(own)
        nb = self.maxnb
        pos = -np.ones(self.lpoints, dtype=np.int64)
        pos[own] = np.arange(nown)
        # Fortran (k, n) arrays as transposed views of C-ordered (n, k) ones:
        # no copy at each call (f2py copies arrays that are not in Fortran
        # order)
        cC = np.ascontiguousarray(coeffs[:, : 1 + nb], dtype=np.float64)
        c = cC.T
        ngbC = np.ascontiguousarray(self.FVmesh_ngbID[:, :nb], dtype=np.int32)
        ngb = ngbC.T
        # owned diagonal block in owned (global) order, sorted columns
        nbo = self.FVmesh_ngbID[own, :nb].astype(np.int64)
        pc = np.where(nbo >= 0, pos[np.maximum(nbo, 0)], -1)
        vals = coeffs[own, 1 : 1 + nb]
        keep = (pc >= 0) & (vals != 0.0)
        rows = np.concatenate((np.arange(nown), np.repeat(np.arange(nown), nb)[keep.ravel()]))
        colsb = np.concatenate((np.arange(nown), pc.ravel()[keep.ravel()]))
        data = np.concatenate((coeffs[own, 0], vals.ravel()[keep.ravel()]))
        B = scipy.sparse.coo_matrix((data, (rows, colsb)), shape=(nown, nown)).tocsr()
        B.sum_duplicates()
        B.sort_indices()
        ia = B.indptr.astype(np.int32)
        ja = B.indices.astype(np.int32)
        lu, dptr, ok = ilu0fact(ia, ja, np.asarray(B.data, dtype=np.float64))
        if not COMM.allreduce(bool(ok == 1), op=MPI.LAND):
            return None
        rows_own = own.astype(np.int32)
        nC = cols.shape[1]
        X = np.array(cols, dtype=np.float64, order="C")      # (lpoints, nC)
        par = COMM.Get_size() > 1

        # private halo vectors: the caller (_diffuseOcean) keeps results in
        # the shared scratch Vecs across this call
        if par and self._colG is None:
            self._colG = self.hGlobal.duplicate()
            self._colL = self.hLocal.duplicate()

        def sync(X):
            if par:
                for k in range(nC):
                    self._colG.setArray(X[own, k])
                    self.dm.globalToLocal(self._colG, self._colL)
                    X[:, k] = self._colL.getArray()
            return X

        X = sync(X)
        rtol = self.rtol
        XT = X.T                                              # (nC, lpoints), Fortran order
        prev = None
        for _ in range(nsub):
            BT = np.asfortranarray(XT[:, own])               # right-hand side x_old
            xk = X.copy()
            if prev is not None:
                # start from the linear extrapolation of the last two
                # sub-steps (closer than x_old; the converged result is the same)
                X += X - prev
                XT = X.T
            prev = xk
            pb = ilu0solvem(ia, ja, lu, dptr, BT)
            tt = COMM.allreduce((pb * pb).sum(axis=1), op=MPI.SUM)
            ttol = np.maximum(rtol * np.sqrt(tt), 1.0e-50)
            for _it in range(10000):
                # one iteration, x updated in place (the stopping test is on
                # the correction just applied: at most one more iteration than
                # the per-column KSP, which tests before updating)
                zn, _ = richilu0(c, ngb, rows_own, XT, BT, ia, ja, lu, dptr)
                if par:
                    X = sync(X)
                    XT = X.T
                zn = np.sqrt(COMM.allreduce(zn, op=MPI.SUM))
                if np.all(zn <= ttol):
                    break
        return X

    def _carryColumns(self, nlC, h, zb, dt_sub):
        r"""
        Move the tracer columns of the marine diffusion (provenance classes,
        lithologies, coarse clastic) with the face fluxes of one Picard
        sub-step, each face carrying the composition of the cell it leaves.

        The sub-step solved :math:`(I + \Delta t\, L) h^{k+1} = h^k` with
        ``L`` = ``nlC`` (``_donorDiffCoeffs``: row ``i``, face to neighbour
        ``n``, ``nlC[i, 1+p] = -v_{in}``), so the volume crossing the face is
        :math:`F_{in} = \Delta t\, A_i v_{in} (h_i^{k+1} - h_n^{k+1})` (out of
        ``i`` when positive; the finite-volume faces are symmetric, so row
        ``n`` sees the same volume). With :math:`D_i` the deposit volume at
        the end of the sub-step, :math:`O_i` its outflow and :math:`I_{ni}` the
        inflow from ``n``, the total obeys :math:`D_i + O_i - \sum_n I_{ni} =
        V_i` (the deposit at the start). Each column ``c`` takes the same
        balance with the outflow at the cell's END-of-sub-step composition
        :math:`g_{c,i}` (implicit upwind: material passing through a cell in
        the sub-step leaves with the mix it arrived with):

        .. math::
            (D_i + O_i)\, g_{c,i} - \sum_n I_{ni}\, g_{c,n} = V_{c,i},

        a downhill (acyclic) transport system like the flow routing, solved
        per column in drainage order (``_solve_KSP`` with ``dag``). Its
        solution is non-negative, conserves each column exactly (to the
        solve tolerance), and its columns add up to the deposit
        (:math:`\sum_c g_c = 1` where :math:`D > 0`): the material keeps its
        label wherever the seafloor slope moves it, and a deposit sliding into
        a trench takes the composition of the slope it came from. An explicit
        update with the start composition over-drained cells that receive and
        pass on material in the same sub-step (export above the start volume).

        The separate column diffusion it replaces (``_diffuseProvTracers``,
        kept for the ``ts`` solver and ``GOSPL_MARINE_COLFLUX=0``) spreads a
        column by its own thickness gradient, not by the seafloor slope: on the
        10 km Earth mesh trenches filled with 100 m a step held almost no
        column, and the lithology balance of ``SEAMesh._marineLitShare`` then
        put the surplus carbonate mud there (99.8 % ``carb_mud`` in the Middle
        America trench, 2026-12-10).

        Advances ``self._colCarry`` (volumes, ``(lpoints, nC)``) in place;
        owned rows assembled, ghosts synced. Collective. Scratch: none (its own
        ``_colG``/``_colL``/``_colB``/``_colX``).

        :arg nlC: the sub-step's operator ``L`` (lpoints, 1 + K)
        :arg h: the sub-step's solution, local and halo-synced
        :arg zb: the bed under the deposit (local)
        :arg dt_sub: sub-step (yr)
        """
        V = self._colCarry
        own = self.glIDs
        if self._colG is None:
            self._colG = self.hGlobal.duplicate()
            self._colL = self.hLocal.duplicate()
        if getattr(self, "_colB", None) is None:
            self._colB = self.hGlobal.duplicate()
            self._colX = self.hGlobal.duplicate()

        K = nlC.shape[1] - 1
        ngb = self.FVmesh_ngbID[:, :K]
        valid = ngb >= 0
        nn = np.where(valid, ngb, 0)
        v = np.where(valid, -nlC[:, 1:], 0.0)
        # volume through each face (local rows; only the owned rows are used)
        F = dt_sub * self.larea[:, None] * v * (h[:, None] - h[nn])
        outF = np.where(F > 0.0, F, 0.0).sum(axis=1)
        inF = np.where(F < 0.0, -F, 0.0)
        D = np.maximum(h - zb, 0.0) * self.larea
        den = D + outF
        ok = den > 0.0
        w = np.divide(inF, den[:, None], out=np.zeros_like(inF), where=ok[:, None])
        M = self._carryMatrix(ngb, valid, w)
        rden = np.divide(1.0, den, out=np.zeros_like(den), where=ok)
        # One drainage order for all the columns (the matrix is the same):
        # the first column goes through the exact drainage-order solve
        # (`_solveIDAExact`, which orders the blocks and sets up its KSP), the
        # others reuse that KSP and order. A block with a cycle (not expected:
        # the fluxes go downhill) falls back to `_solve_KSP` per column.
        fast = False
        for c in range(V.shape[1]):
            self._colB.setArray((V[:, c] * rden)[own])
            self._colX.set(0.0)
            if c == 0:
                r = self._solveIDAExact(M, self._colB, self._colX, "colcarry",
                                        dag_only=True)
                fast = r is not None and r >= 0
                if r is not None and r < 0:
                    self._colX.set(0.0)
                if not fast:
                    self._solve_KSP(False, M, self._colB, self._colX, route=False,
                                    dag=True)
            elif fast:
                self._ksp_dag.solve(self._colB, self._colX)
                if self._ksp_dag.getConvergedReason() < 0:
                    self._colX.set(0.0)
                    self._solve_KSP(False, M, self._colB, self._colX, route=False,
                                    dag=True)
            else:
                self._solve_KSP(False, M, self._colB, self._colX, route=False, dag=True)
            self.dm.globalToLocal(self._colX, self._colL)
            g = np.maximum(self._colL.getArray(), 0.0)
            V[:, c] = g * D
        M.destroy()
        self._colCarried = True
        return

    def _carryMatrix(self, ngb, valid, w):
        """
        ``I - W`` of ``_carryColumns`` (``W[i, n] = w[i, p]`` for the
        neighbour ``n`` of face ``p``) assembled in one CSR pass on the OWNED
        rows only (ghost rows empty: their values come from a truncated
        neighbourhood), like ``_assembleDiffMatCSR``: a fixed 1 + K entries a
        row, zero entries on the diagonal column (``ADD_VALUES`` adds 0).

        :arg ngb: local neighbour ids (lpoints, K)
        :arg valid: ``ngb >= 0``
        :arg w: weights (lpoints, K)
        :return: the assembled PETSc matrix (caller destroys it)
        """
        own = self.glIDs
        K = ngb.shape[1]
        nnz = 1 + K
        IT = petsc4py.PETSc.IntType
        cnt = np.zeros(self.lpoints, dtype=IT)
        cnt[own] = nnz
        indptr = np.zeros(self.lpoints + 1, dtype=IT)
        np.cumsum(cnt, out=indptr[1:])
        rows = own.astype(IT)
        vals = -w[own]
        cols = np.where(valid[own] & (vals != 0.0), ngb[own], rows[:, None]).astype(IT)
        # rows in local order: the owned rows sorted by local id
        order = np.argsort(rows, kind="stable")
        C = np.empty((len(own), nnz), dtype=IT)
        A = np.empty((len(own), nnz), dtype=np.float64)
        C[:, 0] = rows
        C[:, 1:] = cols
        A[:, 0] = 1.0
        A[:, 1:] = vals
        M = self._matrix_build(nnz=(nnz, nnz))
        M.assemblyBegin()
        M.setValuesLocalCSR(indptr, C[order].ravel(), A[order].ravel(),
                            addv=petsc4py.PETSc.InsertMode.ADD_VALUES)
        M.assemblyEnd()
        return M

    def _diffuseProvTracers(self, ndepo, provThick):
        r"""
        In-model provenance (B2b-marine, diffusion lockstep): spread each source
        class's deposit thickness with the SAME marine diffusion operator the
        total just used, so the source label rides along as ``_diffuseOcean``
        moves sediment into the far field. Without this the diffused tail (the
        ~80-90% of marine nodes that ``_distOcean`` never deposited at but
        diffusion reaches) would fall back to the domain-average mix — the
        residual far-field smearing.

        The marine diffusivity ``Cd(h)`` depends on the **total** deposited
        surface, not on the class, so once the total solve has fixed the
        deposited state every class diffuses through the *same* linear operator
        ``M = I + Δt_sub·L(Cd)`` (built from ``jacobiancoeff`` exactly as the
        Picard solver does). Each class is advanced with ``picardSub``
        backward-Euler **sub-steps** of ``dt/picardSub`` (NOT one step of the
        full ``dt``): a single large implicit step is far more dissipative than
        the true diffusion, which would over-blur the composition relative to the
        adaptively sub-stepped total deposit — diluting the focused source of a
        thick proximal clinoform lens with its neighbours' classes. Sub-stepping
        ``BE(dt/n)^n`` tracks the true diffusion closely, so the composition
        spreads at the same rate the thickness did. The per-class result is read
        off as ``_marDiffProv[:, c] = q_c``; ``_marineProvFraction`` then
        normalises ``q_c / Σ_c q_c`` per node (composition is a ratio, so all
        that matters is that every class spreads identically — guaranteed by the
        shared operator).

        :arg ndepo: post-diffusion total deposit thickness (m), from the total
            marine solve (defines the converged ``Cd`` field).
        :arg provThick: per-class incoming deposit thickness ``(lpoints, nC)``.
        """

        mask = self.seaID
        nC = provThick.shape[1]
        nsub = self._picardSubsteps(mask, self.nlK)
        dt_sub = self.dt / nsub

        # Converged marine diffusivity at the post-diffusion deposit state,
        # identical formula/gating to _diffuseImplicitPicard (dhdep<0.1 -> 0).
        Cd0 = np.zeros(self.lpoints)
        Cd0[mask] = self.nlK
        minDiff_vec = np.zeros(self.lpoints)
        minDiff_vec[mask] = self.minDiff
        dhdep = ndepo.copy()
        dhdep[dhdep < 0.1] = 0.0
        Cd = minDiff_vec + np.multiply(Cd0, 1.0 - np.exp(-self.dexp * dhdep))

        hloc = self.hLocal.getArray() + ndepo            # post-diffusion surface
        nlC, _ = self._donorDiffCoeffs(hloc, Cd)
        coeffs = dt_sub * nlC
        coeffs[:, 0] += 1.0                              # M = I + dt_sub * L(Cd)
        q = self._diffuseColumns(coeffs, provThick, nsub) if self._colBatchOn else None
        if q is not None:
            q[q < 0.0] = 0.0
            self._marDiffProv = q
            return
        M = self._assembleDiffMatCSR(coeffs)

        if self._ksp_provdiff is None:
            self._ksp_provdiff = self._makeDiffusionKSP("provdiff_")
        ksp = self._ksp_provdiff
        ksp.setOperators(M, M)

        rhs = self.tmp.duplicate()
        sol = self.tmp.duplicate()
        q = np.zeros((self.lpoints, nC), dtype=np.float64)
        for c in range(nC):
            self.tmpL.setArray(provThick[:, c])
            self.localToGlobal(self.tmpL, sol)        # h^start (sub-step RHS)
            for _ in range(nsub):
                sol.copy(result=rhs)                     # BE: M sol = sol_prev
                ksp.solve(rhs, sol)
            self.dm.globalToLocal(sol, self.tmpL)
            qc = self.tmpL.getArray().copy()
            qc[qc < 0.0] = 0.0
            q[:, c] = qc
        rhs.destroy()
        sol.destroy()
        M.destroy()
        self._marDiffProv = q
        return

    def _diffuseImplicit(self, dh, mask, Cd_val, label="diffusion"):
        """
        Solve the non-linear thickness diffusion equation

        .. math::
            \\partial_t h = \\nabla \\cdot (C_d(h) \\nabla h)

        on the cells indicated by ``mask`` for one global timestep ``self.dt``.
        Cells outside ``mask`` get a zero diffusion coefficient and therefore
        do not move. The cached PETSc TS (rosw) solver is reused across calls;
        ``self.Cd`` and ``self.minDiff_vec`` are swapped in-place so the same
        solver can be applied to marine sediments, lake sediments, or any
        other sub-domain.

        :arg dh: per-node initial deposit thickness (m)
        :arg mask: bool array (lpoints) or integer index array; cells where
                   diffusion is active.
        :arg Cd_val: scalar non-linear diffusion coefficient (m^2/yr)
        :arg label: log label (e.g. "marine" or "lake") for the timing print

        :return: ndepo - smoothed deposit thickness (m), zeroed where negative
        """

        # Opt-in: lagged-diffusivity (Picard) linear solver instead of the
        # adaptive non-linear TS (see _diffuseImplicitPicard). Default 'ts'.
        if getattr(self, "marineSolver", "ts") in ("picard", "linear"):
            return self._diffuseImplicitPicard(dh, mask, Cd_val, label=label)

        t0 = process_time()

        self._dmMat().zeroEntries()

        self.Cd = np.zeros(self.lpoints)
        self.Cd[mask] = Cd_val

        self.minDiff_vec = np.zeros(self.lpoints)
        self.minDiff_vec[mask] = self.minDiff

        self.hl.setArray(dh)
        self.hl.axpy(1.0, self.hLocal)
        self.localToGlobal(self.hl, self.h)

        # Cached TS (rosw IMEX) shared across all _diffuseImplicit callers.
        if self._ts_marine is None:
            ts = petsc4py.PETSc.TS().create(comm=PCOMM)
            ts.setType("rosw")
            ts.setIFunction(self._evalFunctionMardDiff, self.tmp1)
            ts.setIJacobian(self._evalJacobianMardDiff, self._dmMat())
            ts.setExactFinalTime(petsc4py.PETSc.TS.ExactFinalTime.MATCHSTEP)
            ts.setMaxSNESFailures(-1)
            # A failed step returns a negative converged reason instead of
            # raising, so _diffuseImplicit can fall back to the Picard solver.
            ts.setErrorIfStepFails(False)
            snes = ts.getSNES()
            snes.setTolerances(max_it=10)
            # rosw is a linearly-implicit Rosenbrock-W method: each stage is ONE
            # linear solve with no Newton correction afterwards, so the stage
            # system must actually be solved. It used to be `preonly` + gasm,
            # i.e. a single preconditioner application per stage: an inexact
            # solve the TS error estimator cannot see. That under-diffused
            # (effective D 0.97 / 0.87 of the true value at dt = 1e3 / 5e3 yr)
            # and, because the GASM blocks follow the partition, gave a
            # different answer at each rank count (D error 0.26 at np=2).
            # Krylov-converge it instead (same GASM as preconditioner);
            # rtol 1e-8 sits well below the TS's own error tolerances.
            # Guard: benchmarks/test_marine_diffusion.py.
            ksp = snes.getKSP()
            ksp.setType("gmres")
            ksp.setTolerances(rtol=1.0e-8, atol=1.0e-12, max_it=1000)
            pc = ksp.getPC()
            pc.setType("gasm")
            ts.setFromOptions()
            self._ts_marine = ts
            self._ts_marine_x = self.tmp1.duplicate()
            self._ts_marine_atol = self.tmp1.duplicate()

        ts = self._ts_marine
        x = self._ts_marine_x
        # Note: do NOT call ts.reset() here. TSReset destroys the TS's
        # internal Jacobian reference (the link we set up via setIJacobian
        # at TS creation), causing PCSetUp_GASM to fail with PETSc error 56
        # on the next solve. The TS internal state is fine to reuse across
        # calls; setTime / setTimeStep below override the previous timing.
        # Per-node error tolerance on the DEPOSIT, not the surface: the TS
        # state is the absolute surface `bed + deposit`, so a scalar rtol acts
        # on |bed + deposit| and lets the allowed error grow with water depth
        # (0.5 m per step for a deposit at 5000 m depth vs 5 mm near the
        # coast). Instead tol_i = 5e-3 m + 1e-4 * |deposit_i| as a vector atol
        # with rtol = 0, so the error control is independent of bathymetry, and
        # the 0.01 % relative part (deposit-relative now) keeps the "peak"
        # overshoot artefacts seen with 1e-3/1e-3 suppressed. The 5 mm floor
        # was tested down to 0.1 mm (2026-11-25): no change of the results nor
        # of the np=1 vs np=3 differences on the test sphere and on a 47,700-
        # node margin, ~16 % more time. Guard:
        # benchmarks/test_marine_diffusion.py (depth invariance).
        self.tmpL.setArray(5.0e-3 + 1.0e-4 * np.abs(dh))
        self.localToGlobal(self.tmpL, self._ts_marine_atol)
        ts.setTolerances(rtol=0.0, atol=self._ts_marine_atol)
        ts.setTime(0.0)
        # Reset the step COUNTER too (setTime only resets the clock). The TS is
        # cached and reused, and getStepNumber() is NOT reset by setTime, so
        # without this it accumulates across calls — making setMaxSteps below a
        # *cumulative* cap that, after ~tsStep total substeps (a few hundred
        # model steps at the default tsStep=2000), is already exceeded on entry,
        # so TSSolve returns immediately and the marine deposit is left
        # un-diffused (silent). It also made the verbose substep/iteration
        # counts grow without bound (they were cumulative, not per-call).
        ts.setStepNumber(0)
        # Initial dt close to the controller's typical equilibrium for
        # marine diffusion; minor over-large warmup is corrected by the
        # adaptive controller within a step or two.
        ts.setTimeStep(self.dt / 100.0)
        ts.setMaxTime(self.dt)
        ts.setMaxSteps(self.tsStep)

        tstart = ts.getTime()
        self._evalSolutionMardDiff(tstart, x)

        ts.solve(x)
        # The adaptive TS can give up (DIVERGED_STEP_REJECTED after its maximum
        # number of rejected steps) on thick deposits over steep relief, where
        # the diffusivity switches on sharply at 0.1 m of deposit. It used to
        # abort the run. Fall back to the Picard solver instead, for this and
        # every later call (sticky): the converged reason is global, so every
        # rank takes the same branch.
        if ts.getConvergedReason() < 0:
            if MPIrank == 0:
                print(
                    "[%s] adaptive TS diffusion failed (reason %d after %d "
                    "rejected steps); using the Picard solver (picardSub=%d, "
                    "picardIts=%d) for the rest of the run"
                    % (
                        label,
                        ts.getConvergedReason(),
                        ts.getStepRejections(),
                        int(getattr(self, "picardSub", 20)),
                        int(getattr(self, "picardIts", 2)),
                    ),
                    flush=True,
                )
            self.marineSolver = "picard"
            return self._diffuseImplicitPicard(dh, mask, Cd_val, label=label)
        if MPIrank == 0 and self.verbose:
            print(
                "Nonlinear diffusion solution (%s, %0.02f seconds)"
                % (label, process_time() - t0),
                flush=True,
            )
            print(
                "steps %d (%d rejected, %d SNES fails), nonlinear its %d, linear its %d"
                % (
                    ts.getStepNumber(),
                    ts.getStepRejections(),
                    ts.getSNESFailures(),
                    ts.getSNESIterations(),
                    ts.getKSPIterations(),
                ),
                flush=True,
            )

        # Extract resulting deposit thickness
        x.copy(result=self.h)
        self.dh.waxpy(-1.0, self.hGlobal, self.h)
        self.dm.globalToLocal(self.dh, self.tmpL)
        ndepo = self.tmpL.getArray().copy()
        ndepo[ndepo < 0.0] = 0.0

        return ndepo

    def _diffuseJacobi(self, coeffs, bG, xG, xL):
        """
        Matrix-free solve of ``M x = b`` for a diagonally dominant
        finite-volume diffusion operator given row by row (``coeffs``: column
        0 the diagonal, ``1..K`` the ``FVmesh_ngbID`` neighbours), by Jacobi
        sweeps (Fortran ``jacobidiff``) instead of an assembled PETSc matrix
        and KSP (the Picard marine diffusion solves up to 40 such systems a
        step).

        Jacobi contracts the error by ``q = max_i sum_j |M_ij| / M_ii`` per
        sweep (max norm), so after a sweep that changed ``x`` by at most
        ``d`` the error is at most ``q/(1-q) d``: the sweeps stop when that
        bound is below ``JACOBI_ATOL`` (metres; the KSP it replaces stopped at
        a relative residual of 1e-8, ~3e-6 m a node on a 100k margin). Used
        only when ``q < JACOBI_QMAX``; ``q`` and ``d`` are reduced over the
        ranks, so every rank takes the same path and the same number of
        sweeps. Rows without off-diagonal entries (land) are solved once;
        the sweeps update the owned diffusing rows and sync the ghosts, so
        the iterates do not depend on the partition. Collective.

        :arg coeffs: ``(lpoints, 1+K)`` rows of ``M``
        :arg bG: right-hand side (global Vec)
        :arg xG: initial guess and solution (global Vec)
        :arg xL: local work Vec of ``xG`` (overwritten)
        :return: True if solved, False if ``q >= JACOBI_QMAX`` (nothing done)
        """
        diag = coeffs[:, 0]
        own = self.inIDs == 1
        off = np.abs(coeffs[:, 1:]).sum(axis=1)
        ok = own & (diag != 0.0)
        qloc = float((off[ok] / np.abs(diag[ok])).max()) if ok.any() else 0.0
        q = COMM.allreduce(qloc, op=MPI.MAX)
        if q >= JACOBI_QMAX:
            return False
        if getattr(self, "_jacNgb", None) is None:
            self._jacNgb = np.ascontiguousarray(self.FVmesh_ngbID, dtype=np.int32).T
        cT = np.ascontiguousarray(coeffs).T
        b = np.zeros(self.lpoints)
        b[self.glIDs] = bG.getArray()
        self.dm.globalToLocal(xG, xL)
        x = xL.getArray().copy()
        alone = ok & (off == 0.0)                   # identity-like rows: exact
        x[alone] = b[alone] / diag[alone]
        rows = np.where(ok & (off > 0.0))[0].astype(np.int32)
        fac = q / (1.0 - q) if q > 0.0 else 0.0
        nsw = 0
        while True:
            x, dloc = jacobidiff(cT, self._jacNgb, b, x, rows)
            xG.setArray(x[self.glIDs])
            self.dm.globalToLocal(xG, xL)
            x = xL.getArray().copy()
            nsw += 1
            d = COMM.allreduce(float(dloc), op=MPI.MAX)
            if fac * d <= JACOBI_ATOL or nsw >= JACOBI_MAXIT:
                break
        self._jacobiSweeps = getattr(self, "_jacobiSweeps", 0) + nsw
        return True

    def _picardSubsteps(self, mask, Cd_val):
        """
        Number of backward-Euler sub-steps of the Picard marine/lake diffusion
        (and of the provenance tracers that follow it) for this step.

        With ``diffusion: picardDiff`` (a target diffusion number per
        sub-step), the step's largest diffusion number over the diffusing
        cells, ``D = (Cd_val + minDiff) * dt * max_i sum_j W_ij`` (``W`` the
        finite-volume face weights, ``Cd_val + minDiff`` the largest possible
        diffusivity), sets ``ceil(D / picardDiff)`` sub-steps, never more than
        ``picardSub`` and at least 1. The maximum is reduced over the ranks
        (collective), so every rank takes the same number. Without
        ``picardDiff`` the count is ``picardSub``.

        :arg mask: cells where the diffusion acts (indices or booleans)
        :arg Cd_val: diffusion coefficient (m2/yr)
        :return: number of sub-steps
        """
        if getattr(self, "marineSolver", "picard") == "linear":
            return 1
        nmax = max(1, int(getattr(self, "picardSub", 20)))
        target = getattr(self, "picardDiff", None)
        if not target:
            return nmax
        if self._fvFaceW is None:
            g = jacobiancoeff(self.hLocal.getArray(), np.ones(self.lpoints),
                              np.zeros(self.lpoints))
            self._fvFaceW = -g[:, 1 : 1 + self.FVmesh_ngbID.shape[1]]
        W = self._fvFaceW
        S = np.where((W > 0.0) & (self.FVmesh_ngbID >= 0), W, 0.0).sum(axis=1)
        m = np.zeros(self.lpoints, dtype=bool)
        m[mask] = True
        m &= self.inIDs == 1
        local = float(S[m].max()) if m.any() else 0.0
        smax = COMM.allreduce(local, op=MPI.MAX)
        D = (float(Cd_val) + self.minDiff) * smax * self.dt
        return int(min(nmax, max(1, int(np.ceil(D / float(target))))))

    def _diffuseImplicitPicard(self, dh, mask, Cd_val, label="diffusion"):
        r"""
        Lagged-diffusivity (Picard) alternative to ``_diffuseImplicit`` for the
        non-linear thickness diffusion :math:`\partial_t h = \nabla\cdot(C_d(h)
        \nabla h)` over one model step.

        Instead of the adaptive non-linear TS, this takes ``self.picardSub``
        backward-Euler sub-steps of size ``dt/picardSub``; within each sub-step
        it freezes the diffusivity :math:`C_d(h^k)` and solves the resulting
        **linear** system :math:`(I + \Delta t_{sub} L(C_d^k)) h^{k+1} = h^{start}`
        with ``self.picardIts`` Picard updates. The operator ``L`` comes from
        ``_donorDiffCoeffs`` without the derivative term, so it is the exact
        linear :math:`\nabla\cdot(C_d\nabla)` operator of the TS residual,
        including the upslope face diffusivity and the "no flux across a
        zero-diffusivity face" marine-mask gating.

        Each solve is linear (a cached richardson+bjacobi KSP, no SNES) and,
        because :math:`C_d` is frozen, smooth — so it avoids the error-estimate
        rejections the adaptive TS hits at the :math:`C_d` kink (``dh<0.1``).
        ``picardSub`` is the accuracy/speed knob. Same signature / return as
        ``_diffuseImplicit``.

        :arg dh: per-node initial deposit thickness (m)
        :arg mask: cells where diffusion is active
        :arg Cd_val: scalar non-linear diffusion coefficient (m^2/yr)
        :arg label: log label

        :return: ndepo - smoothed deposit thickness (m), zeroed where negative
        """

        t0 = process_time()
        nsub = self._picardSubsteps(mask, Cd_val)
        self._picardNsub = nsub
        npic = int(getattr(self, "picardIts", 2))
        if getattr(self, "marineSolver", "picard") == "linear":
            # One backward-Euler step with the diffusivity frozen at the routed
            # deposit: a single linear solve per goSPL step (FastScape-like
            # cost); ~3 % rms deposit error from one step at a diffusion
            # number of 2, against ~0.25 % with the default Picard.
            nsub, npic = 1, 1
        dt_sub = self.dt / nsub

        Cd0 = np.zeros(self.lpoints)
        Cd0[mask] = Cd_val
        minDiff_vec = np.zeros(self.lpoints)
        minDiff_vec[mask] = self.minDiff
        zb = self.hLocal.getArray().copy()         # pre-deposition bed

        # Deposited surface h = bed + dh (global self.h, local self.hl).
        self.hl.setArray(dh)
        self.hl.axpy(1.0, self.hLocal)
        self.localToGlobal(self.hl, self.h)

        if self._ksp_picard is None:
            self._ksp_picard = self._makeDiffusionKSP("marpicard_")
        ksp = self._ksp_picard

        nsolve = 0
        for _ in range(nsub):
            self.h.copy(result=self.tmp1)          # h^start (BE right-hand side)
            self.dm.globalToLocal(self.h, self.hl)
            hstart = self.hl.getArray().copy()
            for _ in range(npic):
                self.dm.globalToLocal(self.h, self.hl)
                hloc = self.hl.getArray()
                dhdep = hloc - zb
                dhdep[dhdep < 0.1] = 0.0
                Cd = minDiff_vec + np.multiply(
                    Cd0, 1.0 - np.exp(-self.dexp * dhdep)
                )
                # Linear operator L = div(Cd grad .), same as the TS residual
                # (Kp=0 -> no derivative term); 13-col (diag, 12 neighbours).
                # Supply limit: no cell exports more than the deposit it
                # held at the start of the sub-step.
                nlC, _ = self._donorDiffCoeffs(
                    hloc, Cd, limit=(np.maximum(hstart - zb, 0.0), dt_sub),
                    need_res=False,
                )
                coeffs = dt_sub * nlC
                coeffs[:, 0] += 1.0                # M = I + dt_sub * L
                if not self._diffuseJacobi(coeffs, self.tmp1, self.h, self.hl):
                    M = self._assembleDiffMatCSR(coeffs)
                    ksp.setOperators(M, M)
                    ksp.solve(self.tmp1, self.h)
                    M.destroy()
                nsolve += 1
            if self._colCarry is not None:
                self.dm.globalToLocal(self.h, self.hl)
                self._carryColumns(nlC, self.hl.getArray(), zb, dt_sub)

        # Deposit thickness relative to the pre-deposition elevation.
        self.dh.waxpy(-1.0, self.hGlobal, self.h)
        self.dm.globalToLocal(self.dh, self.tmpL)
        ndepo = self.tmpL.getArray().copy()
        ndepo[ndepo < 0.0] = 0.0

        if MPIrank == 0 and self.verbose:
            print(
                "Nonlinear diffusion (Picard %s, %0.02f seconds): %d linear "
                "solves (%d sub-steps x %d Picard)"
                % (label, process_time() - t0, nsolve, nsub, npic),
                flush=True,
            )
        safe_garbage_cleanup()

        return ndepo
