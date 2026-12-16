import os
import gc
import sys
import petsc4py
from gospl.tools.petscgc import safe_garbage_cleanup
from gospl.tools.zprobe import probeZ, reportVolume
import numpy as np
import numpy_indexed as npi
import scipy.sparse

from mpi4py import MPI

from gospl import COMM, PCOMM
from time import process_time

if "READTHEDOCS" not in os.environ:
    from gospl._fortran import setmaxnb
    from gospl._fortran import dagorder
    from gospl._fortran import sedsweep
    from gospl._fortran import sedsweepc
    from gospl._fortran import pitslopeexc
    from gospl._fortran import pitslopepull
    from gospl._fortran import pitslopeloop
from gospl.flow.flowplex import csr_for_fortran
from gospl.tools.constants import FILL_LEVEL_TOL, PIT_SLOPE_MAXPASS, PIT_SLOPE_REL_FLOOR

MPIrank = PCOMM.Get_rank()


def wsum(idx, weights, n):
    """
    Sum of ``weights`` per index, as float64, of length ``n``: ``np.bincount``
    with weights, but never an integer array. ``np.bincount`` returns int64
    when its input is EMPTY, even with float weights (numpy 1.26), and a rank
    owning none of the indexed nodes then sends integers to an ``Allreduce``
    that the other ranks reduce as doubles: mpi4py takes the MPI type from
    each rank's own buffer, and the sums come back as garbage (the pit
    micro-tilt's balance sums at 16 ranks, -3.9e-297). Use it for
    every per-index sum that is reduced across ranks.
    """
    return np.bincount(idx, weights=weights, minlength=n).astype(np.float64, copy=False)


class SEDMesh(object):
    """
    This class encapsulates all the functions related to sediment transport and deposition in the continental domain.
    """

    def __init__(self, *args, **kwargs):
        """
        The initialisation of `SEDMesh` class consists in the declaration of several PETSc vectors.
        """

        # Petsc vectors
        self.tmp = self.hGlobal.duplicate()
        self.tmpL = self.hLocal.duplicate()
        self.tmp1 = self.hGlobal.duplicate()
        self.Qs = self.hGlobal.duplicate()
        self.QsL = self.hLocal.duplicate()
        self.nQs = self.hLocal.duplicate()

        self.vSed = self.hGlobal.duplicate()
        self.vSedLocal = self.hLocal.duplicate()

        # Continental cascade through depressions in one drainage-order sweep
        # (`_distributeSedimentSweep`); GOSPL_SED_SWEEP=0 keeps the iterative
        # cascade (one routing solve per spill-over round).
        self._sedSweepOn = os.environ.get("GOSPL_SED_SWEEP", "1") != "0"
        self._sedSweepPasses = 0
        self._sedSweepGens = 0

        # Does the domain have a drainable outlet (any open / fixed edge)? Global
        # flag (reduced across ranks; fixed for the run). It decides what happens
        # to sediment that reaches a flow-TERMINAL stray sink which is not a
        # labelled pit (`lsink & pitID<0`) during the cascade:
        #   - CLOSED domain (sphere = no borders, or all-wall = no outlet): the
        #     sediment can neither drain nor fill a pit, so it is deposited in
        #     place to conserve mass (the `_closedDepo` closure from PR #473).
        #   - OPEN domain: it would have drained to the boundary, so it LEAVES
        #     the domain (discarded). Depositing it in place instead needles a
        #     single near-flat edge node into a km-scale spike (e.g. a 9 km
        #     pillar on a shallow edge pocket), which then stalls the SPL / soil
        #     SNES. See AGENTS.md > Fixed.
        self._domainHasOutlet = bool(
            COMM.allreduce(len(self.outletIDs) > 0, op=MPI.LOR)
        )

        # Dual-lithology fine sediment flux (m3/yr). vSed carries the TOTAL
        # (coarse+fine) sediment; vSedF carries the fine sub-flux, both routed
        # by the same upstream-integration operator. fineFrac is the per-node
        # fine fraction of the routed flux (= arriving-sediment composition at
        # sinks), used by deposeStrat. Allocated unconditionally (negligible)
        # and registered in destroy_DMPlex; only populated when stratLith.
        self.vSedF = self.hGlobal.duplicate()
        self.vSedFLocal = self.hLocal.duplicate()
        self.fineFrac = np.zeros(self.lpoints, dtype=np.float64)
        # depoFineFrac is the per-node fine fraction actually used by
        # deposeStrat. It starts each step as the routed arriving composition
        # (fineFrac) and is overridden inside pits by _pitFineFraction (3b:
        # fine biased to the depocenter, coarse to the margins/inlet).
        # _totFlux snapshots the pre-cascade total routed flux (vSedLocal is
        # later mutated by the pit cascade) so per-pit fine fractions stay valid.
        self.depoFineFrac = np.zeros(self.lpoints, dtype=np.float64)
        # Per-pit fine volume RETAINED through the cascade under coarse-settles-
        # first (filled pits keep coarse, fine overspills); reset each step in
        # _distributeSediment and used by _pitFineFraction. _routedFine carries
        # the fine overspill routed downstream by _moveDownstream.
        self._pitRetFine = np.zeros(1, dtype=np.float64)
        self._routedFine = np.zeros(self.lpoints, dtype=np.float64)

        # Several lithologies (DESIGN_CARBONATES.md 2.7, `strata: lithologies:`):
        # each lithology's flux is routed and threaded through the cascade like
        # the fine flux, so each one gets its share of its size group (fine-like
        # or coarse-like) at every deposit. _litFlux (lpoints, litNb, m3/yr)
        # mirrors vSedFLocal per lithology; _pitRetL is the per-pit retained
        # volume per lithology and _routedL the routed overspill. vSedLG/vSedLL
        # are the solve's vectors (registered in destroy_DMPlex). Dual
        # lithology (one lithology) never uses them.
        self._litMulti = bool(self.stratLith) and getattr(self, "litNb", 0) > 1
        self.vSedLG = None
        self.vSedLL = None
        if self._litMulti:
            self.vSedLG = self.hGlobal.duplicate()
            self.vSedLL = self.hLocal.duplicate()
            self._litFlux = np.zeros((self.lpoints, self.litNb), dtype=np.float64)
            self._pitRetL = np.zeros((1, self.litNb), dtype=np.float64)
            self._routedL = np.zeros((self.lpoints, self.litNb), dtype=np.float64)

        # In-model provenance tracers (opt-in `provenance:`; DESIGN_PROVENANCE.md
        # §6). One routed sub-flux per source class (vSedP[c], mirroring vSedF),
        # the arriving/deposited per-node composition (provFrac/depoProvFrac),
        # and per-class mass-balance diagnostics. Allocated only when provOn.
        if self.provOn:
            self.vSedP = [self.hGlobal.duplicate() for _ in range(self.provNb)]
            self.vSedPLocal = self.hLocal.duplicate()
            self.provFrac = np.zeros((self.lpoints, self.provNb), dtype=np.float64)
            self.depoProvFrac = np.zeros((self.lpoints, self.provNb), dtype=np.float64)
            self._provEroded = np.zeros(self.provNb, dtype=np.float64)
            self._provDeposited = np.zeros(self.provNb, dtype=np.float64)
            # B2b-pit: per-pit retained provenance (accumulated through the
            # cascade in _moveDownstream, used by _pitProvFraction) and the
            # provenance overspill routed downstream each iteration.
            self._pitRetProv = np.zeros((1, self.provNb), dtype=np.float64)
            self._routedProv = np.zeros((self.lpoints, self.provNb), dtype=np.float64)

        # Get the maximum number of neighbours on the mesh
        maxnb = np.zeros(1, dtype=np.int64)
        maxnb[0] = setmaxnb(self.lpoints)
        COMM.Allreduce(MPI.IN_PLACE, maxnb, op=MPI.MAX)
        self.maxnb = maxnb[0]

        return

    def _keepRoutingPond(self, scale):
        """
        Add the volume trapped by the last routing solve's pond repair
        (`flowplex._pondRoutingRegion`) to the closed-sink deposit, so a small
        un-drainable region keeps the sediment that flows into it instead of
        losing it. Sink cells are skipped: their volume is already counted by
        their pit on the next cascade pass. Rank-local (the deposit itself is
        applied collectively in `_distributeSediment`).

        :arg scale: factor converting the solve's units to a volume (m3)
        """
        pond = self._takeRoutingPond()
        if pond is not None and getattr(self, "_closedDepo", None) is not None:
            keep = ~self.lsink
            self._closedDepo[keep] += scale * pond[keep]

    def _getSedFlux(self):
        """
        This function computes sediment flux in cubic metres per year from incoming rivers. Like for the computation of the flow discharge and erosion rates, the sediment flux is solved by an implicit time integration method, the matrix system is the one obtained from the receiver distributions over the unfilled elevation mesh for the flow discharge (`fMat`).

        The PETSc *scalable linear equations solvers* (**KSP**) is used here again with an iterative method obtained from PETSc Richardson solver (`richardson`) with block Jacobian preconditioning (`bjacobi`).
        """
        t0 = process_time()

        # Stratigraphic layers exist
        if self.stratNb > 0:
            # thCoarse is already an erosion-positive rate (m/yr) from
            # stratplex.erodeStrat; use as-is. In dual-lithology mode the
            # transported sediment is the TOTAL (coarse + fine) so the
            # deposition machinery handles all eroded volume.
            if self.stratLith:
                self.tmpL.setArray(self.thCoarse + self.thFine)
            else:
                self.tmpL.setArray(self.thCoarse)
            self.localToGlobal(self.tmpL, self.tmp)
        else:
            # Eb is in the thickness-rate convention (positive deposition,
            # negative incision); the upstream-integration solve below
            # wants an erosion-positive source so that vSed (m^3/yr)
            # accumulates as positive sediment flux downstream. Negate.
            self.Eb.copy(result=self.tmp)
            self.tmp.scale(-1.0)

        # Material the hillslopes delivered to channel cells (`diffusion:
        # channelQ`, hillslope._channelDiffusion; the hillslopes run before
        # this routing when the option is set) joins the routed load, then the
        # store is emptied. Erosion-positive rate (m/yr), like the source above.
        if getattr(self, "_hillDelivG", None) is not None:
            self.tmp.axpy(1.0, self._hillDelivG)
            self._hillDelivG.set(0.0)

        # Get the volume of sediment transported in m3/yr
        self.tmp.pointwiseMult(self.tmp, self.areaGlobal)
        self._solve_KSP(False, self.fMati, self.tmp, self.vSed, route=True)
        # Volume (m3 over the step) trapped by an un-drainable region of this
        # solve, deposited in place by _distributeSediment.
        pond = self._takeRoutingPond()
        self._sedFluxPond = None if pond is None else pond * self.dt

        # Dual lithology: route the fine sub-flux through the SAME operator
        # (linear, so this is exact), then snapshot the per-node fine fraction
        # of the routed (upstream-integrated) flux — i.e. the composition of
        # sediment arriving at each node. Done before fMati is destroyed.
        if self.stratNb > 0 and self.stratLith:
            fine = self.thFine
            if getattr(self, "_hillDelivFine", None) is not None:
                # fine part of the hillslope supply to channel cells
                # (`channelQ`, hillslope._channelComposition), then emptied
                fine = fine + self._hillDelivFine
                self._hillDelivFine[:] = 0.0
            self.tmpL.setArray(fine)
            self.localToGlobal(self.tmpL, self.tmp)
            self.tmp.pointwiseMult(self.tmp, self.areaGlobal)
            self._solve_KSP(False, self.fMati, self.tmp, self.vSedF, route=True)
            self.dm.globalToLocal(self.vSed, self.vSedLocal)
            self.dm.globalToLocal(self.vSedF, self.vSedFLocal)
            vtot = self.vSedLocal.getArray()
            vfin = self.vSedFLocal.getArray()
            self.fineFrac = np.divide(
                vfin, vtot, out=np.zeros_like(vtot), where=vtot > 0.0
            )
            np.clip(self.fineFrac, 0.0, 1.0, out=self.fineFrac)
            # Seed the deposit composition with the arriving (routed) fine
            # fraction; _updateSinks (pits, coarse-settles-first) and seaChange
            # (marine) refine it.
            self.depoFineFrac = self.fineFrac.copy()
            if getattr(self, "_litMulti", False):
                self._routeLithologies(vtot, vfin)

        # Provenance: route each source class's eroded sub-flux through the SAME
        # operator (linear, exact, Σ over classes == total). provFrac is the
        # arriving per-node composition; depoProvFrac (no settling bias — a
        # passive tracer) is what deposeStrat lays down. (Through-flux routing;
        # the pit-cascade redistribution refinement is B2b.)
        if self.provOn:
            self.dm.globalToLocal(self.vSed, self.vSedLocal)
            vtot = self.vSedLocal.getArray()
            hprov = getattr(self, "_hillDelivProv", None)
            for c in range(self.provNb):
                if hprov is not None:
                    self.tmpL.setArray(self.provEro[:, c] + hprov[:, c])
                else:
                    self.tmpL.setArray(self.provEro[:, c])
                self.localToGlobal(self.tmpL, self.tmp)
                self.tmp.pointwiseMult(self.tmp, self.areaGlobal)
                self._solve_KSP(False, self.fMati, self.tmp, self.vSedP[c], route=True)
                self.dm.globalToLocal(self.vSedP[c], self.vSedPLocal)
                self.provFrac[:, c] = np.divide(
                    self.vSedPLocal.getArray(), vtot,
                    out=np.zeros(self.lpoints), where=vtot > 0.0,
                )
            np.clip(self.provFrac, 0.0, 1.0, out=self.provFrac)
            self.depoProvFrac = self.provFrac.copy()
            if hprov is not None:
                hprov[:] = 0.0

        self.fMati.destroy()

        # Update local vector
        self.dm.globalToLocal(self.vSed, self.vSedLocal)
        if MPIrank == 0 and self.verbose:
            print(
                "Update Sediment Load (%0.02f seconds)" % (process_time() - t0),
                flush=True,
            )
        safe_garbage_cleanup()

        return

    def _routeLithologies(self, vtot, vfin):
        """
        Several lithologies: route each lithology's eroded flux (``thL``, plus
        its part of the hillslope supply to channel cells, ``_hillDelivL``)
        through the same operator as the total, keep it in ``_litFlux`` and set
        the arriving share of each lithology in its size group (``litShare``).
        Collective (one routing solve per lithology). Call inside
        ``_getSedFlux``, while ``fMati`` exists.

        :arg vtot: routed total flux (local, m3/yr)
        :arg vfin: routed fine flux (local, m3/yr)
        """
        hdl = getattr(self, "_hillDelivL", None)
        self._litFlux = np.zeros((self.lpoints, self.litNb), dtype=np.float64)
        for l in range(self.litNb):
            src = self.thL[l] if hdl is None else self.thL[l] + hdl[:, l]
            self.tmpL.setArray(src)
            self.localToGlobal(self.tmpL, self.tmp)
            self.tmp.pointwiseMult(self.tmp, self.areaGlobal)
            self._solve_KSP(False, self.fMati, self.tmp, self.vSedLG, route=True)
            self.dm.globalToLocal(self.vSedLG, self.vSedLL)
            self._litFlux[:, l] = self.vSedLL.getArray()
        np.maximum(self._litFlux, 0.0, out=self._litFlux)
        if hdl is not None:
            hdl[:] = 0.0
        self._setLitShare(self._litFlux, vtot - vfin)

    def _setLitShare(self, vol, coarse, sel=None):
        """
        Share of each lithology in its size group from per-lithology volumes
        ``vol`` (n, litNb): fine-like over the sum of the fine-like ones
        (exactly 1 in total wherever they carry anything), coarse-like over
        the coarse group volume ``coarse`` (coarse clastic + coarse-like),
        capped so the coarse-like shares never exceed 1 together. Written into
        ``litShare`` at the nodes ``sel`` (all by default). Rank-local.
        """
        if sel is None:
            sel = slice(None)
        fine = np.array(self.litFine)
        fsum = vol[:, fine].sum(axis=1)
        csum = vol[:, ~fine].sum(axis=1)
        cden = np.maximum(coarse, csum)
        for l in range(self.litNb):
            den = fsum if self.litFine[l] else cden
            self.litShare[l][sel] = np.divide(
                vol[:, l], den, out=np.zeros_like(den), where=den > 0.0
            )

    def _pitInflow(self, vSed, vSedF, vSedP=None, vSedL=None, keep=True):
        """
        Sediment volume reaching each depression through its sink nodes
        (``self.lsink``), summed over ranks, after removing the volume that
        reaches a flow-terminal node which is not a labelled depression (kept
        in ``_closedDepo`` on a closed domain, lost on an open one). Shared by
        the iterative cascade (``_moveDownstream``) and its first pass in
        ``_distributeSedimentSweep``. Collective (``Allreduce``).

        :arg vSed: sediment volume at each node (m3, total)
        :arg vSedF: fine part (ignored without dual lithology)
        :arg vSedP: per-class provenance volumes (ignored without tracers)
        :arg vSedL: per-lithology volumes (ignored with one lithology)
        :arg keep: add the stray-sink volume to ``_closedDepo`` (False: only
            compute the inflows)

        :return: vSed, vSedF, vSedP, vSedL (owned nodes, stray sinks zeroed)
            and the per-depression inflows inV, inVf, inVp, inVl (None with
            one lithology)
        """
        dual = self.stratLith
        prov = getattr(self, "provOn", False)
        lit = vSedL is not None

        # Remove points belonging to other processors
        vSed = np.multiply(vSed, self.inIDs)
        if dual:
            vSedF = np.multiply(vSedF, self.inIDs)
        if prov:
            vSedP = vSedP * self.inIDs[:, None]
        if lit:
            vSedL = vSedL * self.inIDs[:, None]

        # Flow-TERMINAL stray sinks: flow-terminal nodes that are not a labelled
        # depression (and, via `lsink`, not an outlet or below sea level) — e.g.
        # a near-flat low pocket the flat-routing could not connect to its
        # outlet. The per-pit accounting below excludes pit-id -1, so this
        # sediment must be handled here. Either way it is removed from the routed
        # flux; whether it is DEPOSITED depends on the domain (see
        # `_domainHasOutlet` in __init__):
        #   - CLOSED domain (no outlet): deposit in place to conserve mass.
        #   - OPEN domain: it would have drained to the boundary, so it LEAVES
        #     the domain (discarded). Depositing it would needle a single
        #     near-flat edge node into a km-scale spike (-> SPL/soil SNES stall).
        closed = getattr(self, "_closedDepo", None)
        if closed is not None:
            csink = self.lsink & (self.pitIDs < 0)
            if csink.any():
                if keep and not self._domainHasOutlet:
                    self._closedDepo[csink] += vSed[csink]
                vSed = vSed.copy()
                vSed[csink] = 0.0
                if dual:
                    vSedF = vSedF.copy()
                    vSedF[csink] = 0.0
                if prov:
                    vSedP = vSedP.copy()
                    vSedP[csink, :] = 0.0
                if lit:
                    vSedL = vSedL.copy()
                    vSedL[csink, :] = 0.0

        # Get volume incoming in each depression
        grp = npi.group_by(self.pitIDs[self.lsink])
        uID = grp.unique
        _, vol = grp.sum(vSed[self.lsink])
        inV = np.zeros(len(self.pitParams), dtype=np.float64)
        ids = uID > -1
        inV[uID[ids]] = vol[ids]
        COMM.Allreduce(MPI.IN_PLACE, inV, op=MPI.SUM)

        inVf = np.zeros(len(self.pitParams), dtype=np.float64)
        if dual:
            _, volf = grp.sum(vSedF[self.lsink])
            inVf[uID[ids]] = volf[ids]
            COMM.Allreduce(MPI.IN_PLACE, inVf, op=MPI.SUM)
            inVf = np.minimum(inVf, inV)

        # Provenance entering each pit (per class). Proportional tracer: the pit
        # retains and overspills each class in proportion to its incoming mix.
        inVp = np.zeros((len(self.pitParams), self.provNb), dtype=np.float64)
        if prov:
            for c in range(self.provNb):
                _, volp = grp.sum(vSedP[self.lsink, c])
                inVp[uID[ids], c] = volp[ids]
            COMM.Allreduce(MPI.IN_PLACE, inVp, op=MPI.SUM)

        inVl = None
        # Each lithology entering each pit; it follows its size group (the
        # pit keeps the same fraction of it as of its group).
        if lit:
            inVl = np.zeros((len(self.pitParams), self.litNb), dtype=np.float64)
            for l in range(self.litNb):
                _, voll = grp.sum(vSedL[self.lsink, l])
                inVl[uID[ids], l] = voll[ids]
            COMM.Allreduce(MPI.IN_PLACE, inVl, op=MPI.SUM)

        return vSed, vSedF, vSedP, vSedL, inV, inVf, inVp, inVl

    def _moveDownstream(self, vSed, vSedF, step, vSedP=None, vSedL=None):
        """
        In cases where river sediment fluxes drain into depressions, they might fill the sink completely and overspill or be deposited in it. This function computes the excess of sediment (if any) able to flow dowstream.

        .. important::

            The excess sediment volume is then added to the downstream sediment flux (`vSed`).

        Dual lithology: the fine sub-volume ``vSedF`` is threaded in lockstep so
        overspill is **fine-enriched** — coarse settles first (retained up to the
        pit capacity), so a filled pit keeps a coarse-enriched deposit and the
        excess that overspills carries the remaining fine. The fine overspill is
        routed through the same flow matrix as the total (linear); the per-pit
        retained fine is accumulated in ``self._pitRetFine`` (used by
        ``_pitFineFraction``) and the routed-downstream fine is returned in
        ``self._routedFine``.

        :arg vSed: excess sediment volume array (total)
        :arg vSedF: excess fine sediment volume array (ignored when single)
        :arg step: downstream distribution step

        :return: (excess, sedFilled_changed) where excess is True when sediment
            still needs to be redistributed, and sedFilled_changed is True when
            at least one pit saturated this iteration (signalling that the
            flow direction matrix should be rebuilt next call).
        """
        excess = False
        sedFilled_changed = False
        dual = self.stratLith
        prov = getattr(self, "provOn", False)
        lit = vSedL is not None

        vSed, vSedF, vSedP, vSedL, inV, inVf, inVp, inVl = self._pitInflow(
            vSed, vSedF, vSedP, vSedL)
        if lit:
            nvSedL = np.zeros((self.lpoints, self.litNb), dtype=np.float64)

        nvSed = np.zeros(self.lpoints, dtype=np.float64)
        nvSedF = np.zeros(self.lpoints, dtype=np.float64)
        nvSedP = np.zeros((self.lpoints, self.provNb), dtype=np.float64)

        # Get excess volume to distribute downstream
        eV = inV - self.pitVol
        if (eV > 0.0).any():
            eIDs = eV > 0.0
            spillIDs = self.pitInfo[eIDs, 0]
            localSpill = np.where(self.pitInfo[eIDs, 1] == MPIrank)[0]
            localPts = spillIDs[localSpill]
            nvSed[localPts] = eV[eIDs][localSpill]
            if dual:
                # Coarse settles first: the pit retains its capacity, coarse
                # filling it before fine, so the retained deposit is coarse-
                # enriched and the overspill (eV) is fine-enriched.
                coarse_in = inV - inVf
                ret_coarse = np.minimum(coarse_in, self.pitVol)
                ret_fine = np.clip(self.pitVol - ret_coarse, 0.0, inVf)
                ovf_fine = inVf - ret_fine
                self._pitRetFine[eIDs] += ret_fine[eIDs]
                nvSedF[localPts] = ovf_fine[eIDs][localSpill]
                if lit:
                    rf = np.divide(ret_fine, inVf, out=np.zeros_like(inVf), where=inVf > 0.0)
                    rc = np.divide(ret_coarse, coarse_in, out=np.zeros_like(inVf),
                                   where=coarse_in > 0.0)
                    rl = np.where(np.array(self.litFine)[None, :], rf[:, None], rc[:, None])
                    retL = inVl * np.clip(rl, 0.0, 1.0)
                    self._pitRetL[eIDs] += retL[eIDs]
                    nvSedL[localPts] = (inVl - retL)[eIDs][localSpill]
            if prov:
                # Proportional: retained = pitVol fraction of the incoming mix,
                # overspill = the rest (each class in the pit's composition).
                ret_frac = np.divide(
                    self.pitVol, inV, out=np.zeros_like(inV), where=inV > 0.0
                )
                ret_prov = inVp * ret_frac[:, None]
                ovf_prov = inVp - ret_prov
                self._pitRetProv[eIDs] += ret_prov[eIDs]
                nvSedP[localPts] = ovf_prov[eIDs][localSpill]
            self.pitVol[eIDs] = 0.0
            ids = np.isin(self.pitIDs, np.where(eV > 0.0)[0])
            self.sedFilled[ids] = self.lFill[ids]
            sedFilled_changed = True

        # Update unfilled depressions volumes (retain all incoming)
        eIDs = eV < 0
        self.pitVol[eIDs] -= inV[eIDs]
        self.pitVol[self.pitVol < 0] = 0.0
        if dual:
            self._pitRetFine[eIDs] += inVf[eIDs]
        if prov:
            self._pitRetProv[eIDs] += inVp[eIDs]      # unfilled pits retain all
        if lit:
            self._pitRetL[eIDs] += inVl[eIDs]

        self._routedFine = np.zeros(self.lpoints, dtype=np.float64)
        self._routedProv = np.zeros((self.lpoints, self.provNb), dtype=np.float64)
        if lit:
            self._routedL = np.zeros((self.lpoints, self.litNb), dtype=np.float64)
        # In case there is still remaining sediment flux to distribute downstream
        if (eV > 1.0e-3).any():  # TODO-REFACTOR: value 1e-3 (the former DEPOSIT_FLOOR) but distinct role (sediment-routing convergence threshold); do not replace  # mpi-lint: ok eV = inV - pitVol is global (inV Allreduced, pitVol from pitParams)
            # Only rebuild the flow direction matrix when the topography has
            # actually changed (a pit saturated this iteration), or on the
            # very first iteration when no matrix exists yet, or on the
            # special step==100 fallback that switches to lFill. Otherwise
            # reuse the matrix built on the previous iteration.
            need_rebuild = (
                sedFilled_changed or step == 0 or step == 100
            )
            if need_rebuild:
                if step > 0 and self.fMat is not None:
                    self.fMat.destroy()
                if step == 100:
                    self._buildFlowDirection(self.lFill)
                else:
                    self._buildFlowDirection(self.sedFilled)
            self.tmpL.setArray(nvSed)
            self.localToGlobal(self.tmpL, self.tmp)
            if self.tmp.sum() > 0.5 * self.maxarea[0]:
                excess = True
                # seed=True: the sediment cascade solves the SAME substochastic
                # (I - W^T) system as flow accumulation, so on a cold start
                # (first step, no warm tmp1) the runoff/sediment RHS is a valid
                # lower-bound guess. Without it the step-1 solve propagates one
                # hop/iteration over the full network and grinds to max_it on a
                # high-resolution global mesh (~10x slower first sediment step).
                self._solve_KSP(True, self.fMat, self.tmp, self.tmp1, seed=True)
                self._keepRoutingPond(1.0)
                self.dm.globalToLocal(self.tmp1, self.tmpL)
                if dual:
                    # Route the fine overspill through the SAME matrix (linear).
                    self.nQs.setArray(nvSedF)
                    self.localToGlobal(self.nQs, self.tmp)
                    self._solve_KSP(True, self.fMat, self.tmp, self.tmp1, seed=True)
                    self.dm.globalToLocal(self.tmp1, self.nQs)
                    self._routedFine = self.nQs.getArray().copy()
                if prov:
                    # Route each class's overspill through the SAME matrix.
                    for c in range(self.provNb):
                        self.nQs.setArray(nvSedP[:, c])
                        self.localToGlobal(self.nQs, self.tmp)
                        self._solve_KSP(True, self.fMat, self.tmp, self.tmp1, seed=True)
                        self.dm.globalToLocal(self.tmp1, self.nQs)
                        self._routedProv[:, c] = self.nQs.getArray().copy()
                if lit:
                    # Route each lithology's overspill through the SAME matrix.
                    for l in range(self.litNb):
                        self.nQs.setArray(nvSedL[:, l])
                        self.localToGlobal(self.nQs, self.tmp)
                        self._solve_KSP(True, self.fMat, self.tmp, self.tmp1, seed=True)
                        self.dm.globalToLocal(self.tmp1, self.nQs)
                        self._routedL[:, l] = self.nQs.getArray().copy()
            # Note: matrix lifecycle moved to _distributeSediment so we don't
            # destroy/rebuild on every iteration when the topography is stable.

        return excess, sedFilled_changed

    def _distributeSedimentSweep(self, hl, vSed, vSedF, vSedP=None, vSedL=None):
        """
        Continental sediment cascade through depressions in one pass along
        the drainage order, instead of one flow-direction build and routing
        solve per spill-over round (``_moveDownstream``).

        The river load reaching each depression is taken as in the first
        round (``_pitInflow`` on the sinks of the initial routing); if no
        depression overflows, nothing is routed (False is returned and the
        first round of the iterative cascade finishes the job). Otherwise
        each depression above sea level becomes one capacity node, fed by its
        sink cells, that keeps ``min(arrival, volume)`` and sends the rest on
        from its spill node: along the spill node's receivers on the
        depression-filled surface ``lFill`` (cells of its own depression
        excluded), or to the spill node itself when that lies outside it.
        Cells outside depressions route on ``lFill``; cells inside one route
        on the initial receivers (``rcvIDi``) down to its sinks. With dual
        lithology the fine part settles last (coarse first), first within the
        depression's own catchment load, then within what reaches it from
        upstream, as in the rounds. What a depression keeps depends only on
        its total arrival, so on the acyclic network one sweep (Fortran
        ``dagorder`` + ``sedsweep``) gives what the rounds converge to. In
        parallel a depression's node lives on the rank of its spill node;
        each rank sweeps its owned nodes with the arrivals from other ranks of
        the previous pass (to its cells through the halo, to its depressions
        through a reduced per-depression array), and the passes repeat until
        these arrivals stop changing.

        Differences with the rounds (``GOSPL_SED_SWEEP=0``): the volumes kept
        are the same, except that the rounds drop an overspill below half a
        cell area and the sweep delivers it; ``sedLoad`` on the cells of a
        filled depression at its fill level shows the load on its way to the
        bottom rather than along the flat surface to the spill node; with
        dual lithology a depression that receives spill-over in several rounds
        settles them together. Provenance classes follow the total (Fortran
        ``sedsweepc``) into ``_pitRetProv``; several lithologies follow
        their size group into ``_pitRetL`` and add their spill-over load to
        ``_litFlux``.

        Scratch Vecs: ``self.tmp``, ``self.tmp1``, ``self.tmpL``,
        ``self.nQs`` (left at zero). Collective.

        :arg hl: local elevation before deposition
        :arg vSed: sediment volume at each node (m3, from the load solve)
        :arg vSedF: fine part (None without dual lithology)

        :return: True when done; False when no depression overflows or a
            rank's network has a cycle (nothing is changed and the caller runs
            the iterative cascade)
        """

        dual = self.stratLith
        # No depression overflows with the initial load: nothing is routed
        # (the iterative cascade stops after its first round).
        _, _, _, _, inV0, inVf0, inVp0, inVl0 = self._pitInflow(vSed, vSedF, vSedP,
                                                                vSedL, keep=False)
        if not (inV0 - self.pitParams[:, 0] > 1.0e-3).any():  # TODO-REFACTOR: value 1e-3 (the former DEPOSIT_FLOOR) but distinct role (sediment-routing convergence threshold, as in _moveDownstream); do not replace  # mpi-lint: ok inV0 Allreduced, pitParams global
            return False
        lsink0 = self.lsink.copy()
        own = self.glIDs
        nown = len(own)
        npit = len(self.pitParams)
        cap0 = self.pitParams[:, 0].copy()
        # Only depressions above sea level are capacity nodes: the cells of a
        # submarine one are sea nodes, which the cascade never routes into.
        top = np.full(npit, -np.inf)
        ip = self.pitIDs >= 0
        np.maximum.at(top, self.pitIDs[ip], self.lFill[ip])
        COMM.Allreduce(MPI.IN_PLACE, top, op=MPI.MAX)
        land = top > self.sealevel
        pid = np.where(ip, self.pitIDs, -1)
        pid[ip] = np.where(land[self.pitIDs[ip]], self.pitIDs[ip], -1)

        # Routing surface of the cells outside depressions: the surface of
        # the second round, with the depressions that overflow with their own
        # catchment load filled and the others still open.
        nd = self.flowDir
        known = land & (inV0 - cap0 > 0.0)
        S = hl.copy()
        f0 = (pid >= 0) & known[np.maximum(pid, 0)]
        S[f0] = self.lFill[f0]
        self._buildFlowDirection(S, matrix=False)
        rcv = self.rcvID[:, :nd].astype(np.int64)
        wgt = self.wghtVal[:, :nd].copy()
        lsinkS = self.lsink.copy()
        pos = -np.ones(self.lpoints, dtype=np.int64)
        pos[own] = np.arange(nown)
        locpit = np.where((self.pitInfo[:, 1] == MPIrank) & land)[0]
        pnode = -np.ones(npit, dtype=np.int64)
        pnode[locpit] = nown + np.arange(len(locpit))
        N = nown + len(locpit)

        # Fixed flow edges (source node, receiver local id, weight): cells
        # outside depressions on that surface, cells of a depression on the
        # initial receivers (unfilled surface) down to its sinks; sinks feed
        # the depression's node (local, or remote on the spill node's rank).
        rcvi = self.rcvIDi[:, :nd].astype(np.int64)
        wgti = self.wghtVali[:, :nd]
        inpit = own[pid[own] >= 0]
        sink = inpit[lsink0[inpit]]
        flow = inpit[~lsink0[inpit]]
        donor = own[pid[own] < 0]
        fs = np.concatenate((np.repeat(pos[donor], nd), np.repeat(pos[flow], nd)))
        fd = np.concatenate((rcv[donor].ravel(), rcvi[flow].ravel()))
        fw = np.concatenate((wgt[donor].ravel(), wgti[flow].ravel()))
        ok = (fd >= 0) & (fw > 0.0)
        fs, fd, fw = fs[ok], fd[ok], fw[ok]
        ok = fd != own[fs]
        fs, fd, fw = fs[ok], fd[ok], fw[ok]
        ps = pid[sink]
        pt = pnode[ps]
        rsrc, rpit = pos[sink][pt < 0], ps[pt < 0]
        rw = np.ones(len(rsrc))

        # Overflow edges of a depression's node, set once the depression is
        # known to overflow (an open depression's spill node drains into it):
        # its spill node's receivers on the surface where it is filled (its
        # own cells excluded), or the spill node when that lies outside it.
        spill = self.pitInfo[locpit, 0].astype(np.int64)
        inside = pid[spill] == locpit
        sprcv = -np.ones((len(locpit), nd), dtype=np.int64)
        spw = np.zeros((len(locpit), nd))

        def setSpill(sel, rcvA, wgtA):
            k = np.where(sel & inside)[0]
            sprcv[k] = rcvA[spill[k]]
            spw[k] = np.where(pid[np.maximum(sprcv[k], 0)] == locpit[k][:, None],
                              0.0, wgtA[spill[k]])
            k = np.where(sel & ~inside)[0]
            sprcv[k, 0] = spill[k]
            spw[k, 0] = 1.0

        setSpill(known[locpit], rcv, wgt)

        def graph():
            hs = np.repeat(pnode[locpit], nd)
            hd = sprcv.ravel()
            hw = spw.ravel()
            ok = (hd >= 0) & (hw > 0.0)
            cs = np.concatenate((fs, hs[ok]))
            cd = np.concatenate((fd, hd[ok]))
            cw = np.concatenate((fw, hw[ok]))
            src = np.concatenate((cs, pos[sink][pt >= 0]))
            tgt = np.concatenate((pos[cd], pt[pt >= 0]))
            w = np.concatenate((cw, np.ones(int((pt >= 0).sum()))))
            loc = tgt >= 0
            gh = ~loc[:len(cs)]
            A = scipy.sparse.coo_matrix(
                (w[loc], (tgt[loc], src[loc])), shape=(N, N)
            ).tocsr()
            A.sort_indices()
            ia, ja, aa = csr_for_fortran(A.indptr, A.indices, A.data)
            order, nord = dagorder(ia, ja, aa)
            acyc = COMM.allreduce(bool(nord == N), op=MPI.LAND)
            return acyc, (ia, ja, aa, order, nord), (cs[gh], cd[gh], cw[gh])

        # First round: the load the initial routing brings to each
        # depression (and the stray sinks), as in `_moveDownstream`.
        base = np.zeros(N)
        basef = np.zeros(N)
        base[pnode[locpit]] = inV0[locpit]
        basef[pnode[locpit]] = inVf0[locpit]
        cap = np.zeros(N)
        cap[pnode[locpit]] = cap0[locpit]

        def remote(out, outf):
            pr = np.zeros(npit)
            prf = np.zeros(npit)
            if rsrc.size:
                np.add.at(pr, rpit, rw * out[rsrc])
                if dual:
                    np.add.at(prf, rpit, rw * outf[rsrc])
            COMM.Allreduce(MPI.IN_PLACE, pr, op=MPI.SUM)
            if dual:
                COMM.Allreduce(MPI.IN_PLACE, prf, op=MPI.SUM)
            return pr, prf

        def sweep(G, gh):
            ia, ja, aa, order, nord = G
            gsrc, gdst, gw = gh
            ext = base.copy()
            extf = basef.copy()
            npass = 0
            while True:
                res = sedsweep(ia, ja, aa, order, nord, ext, extf, base, basef, cap)
                arr, arrf, dep, depf, out, outf = res
                npass += 1
                if COMM.Get_size() == 1 or npass > 500:
                    break
                send = np.zeros(self.lpoints)
                np.add.at(send, gdst, gw * out[gsrc])
                self.tmpL.setArray(send)
                self.tmp.set(0.0)
                self.localToGlobal(self.tmpL, self.tmp,
                                   addv=petsc4py.PETSc.InsertMode.ADD_VALUES)
                pr, prf = remote(out, outf)
                ext2 = base.copy()
                ext2[:nown] += self.tmp.getArray()
                ext2[pnode[locpit]] += pr[locpit]
                if dual:
                    sendf = np.zeros(self.lpoints)
                    np.add.at(sendf, gdst, gw * outf[gsrc])
                    self.nQs.setArray(sendf)
                    self.tmp1.set(0.0)
                    self.localToGlobal(self.nQs, self.tmp1,
                                       addv=petsc4py.PETSc.InsertMode.ADD_VALUES)
                    extf2 = basef.copy()
                    extf2[:nown] += self.tmp1.getArray()
                    extf2[pnode[locpit]] += prf[locpit]
                else:
                    extf2 = extf
                ch = COMM.allreduce(
                    float(np.abs(ext2 - ext).max(initial=0.0)), op=MPI.MAX)
                sc = COMM.allreduce(
                    float(np.abs(ext2).max(initial=0.0)), op=MPI.MAX)
                ext, extf = ext2, extf2
                if ch <= 1.0e-12 * max(sc, 1.0):
                    break
            return res, npass

        # Sweep. If a depression without overflow edges overflows, give
        # every such depression its spill node's receivers on the surface with
        # all depressions filled (no edge can then lead back into it) and
        # sweep again: at most two sweeps and two flow-direction builds.
        npass = 0
        for gen in range(2):
            acyc, G, gh = graph()
            if not acyc:
                self.lsink = lsink0
                return False
            (arr, arrf, dep, depf, out, outf), n_ = sweep(G, gh)
            npass += n_
            if gen == 1:
                break
            tot = np.zeros(npit)
            tot[locpit] = arr[pnode[locpit]]
            COMM.Allreduce(MPI.IN_PLACE, tot, op=MPI.SUM)
            new = land & (tot - cap0 > 0.0) & ~known
            if not new.any():  # mpi-lint: ok tot Allreduced, cap0 and known global
                break
            S = hl.copy()
            S[pid >= 0] = self.lFill[pid >= 0]
            self._buildFlowDirection(S, matrix=False)
            setSpill(~known[locpit], self.rcvID[:, :nd].astype(np.int64),
                     self.wghtVal[:, :nd])
        self.lsink = lsinkS
        self._sedSweepPasses = npass
        self._sedSweepGens = gen + 1

        # Provenance classes and lithologies: one more pass (and passes across
        # ranks) carries them through the converged network, each kept at a
        # depression in the two stages of its group (Fortran `sedsweepc`):
        # the total for a class, the fine or coarse part for a lithology.
        keptP = keptL = None
        npc = 0 if vSedP is None else inVp0.shape[1]
        nlc = 0 if vSedL is None else inVl0.shape[1]
        if npc + nlc > 0:
            G, (gsrc, gdst, gw) = G, gh
            ia, ja, aa, order, nord = G
            nc = npc + nlc
            grp = np.zeros(nc, dtype=np.int32)
            inC = np.zeros((npit, nc))
            if npc:
                inC[:, :npc] = inVp0
            if nlc:
                inC[:, npc:] = inVl0
                grp[npc:] = np.where(np.array(self.litFine), 1, 2)
            fstc = np.zeros((nc, N))
            fstc[:, pnode[locpit]] = inC[locpit].T
            extc = fstc.copy()
            ncp = 0
            while True:
                arrc, depc, outc = sedsweepc(ia, ja, aa, order, nord, arr, arrf, dep,
                                             depf, base, basef, extc, fstc, grp)
                ncp += 1
                if COMM.Get_size() == 1 or ncp > 500:
                    break
                ext2 = fstc.copy()
                for c in range(nc):
                    send = np.zeros(self.lpoints)
                    np.add.at(send, gdst, gw * outc[c, gsrc])
                    self.tmpL.setArray(send)
                    self.tmp.set(0.0)
                    self.localToGlobal(self.tmpL, self.tmp,
                                       addv=petsc4py.PETSc.InsertMode.ADD_VALUES)
                    ext2[c, :nown] += self.tmp.getArray()
                prc = np.zeros((npit, nc))
                if rsrc.size:
                    np.add.at(prc, rpit, (rw * outc[:, rsrc]).T)
                COMM.Allreduce(MPI.IN_PLACE, prc, op=MPI.SUM)
                ext2[:, pnode[locpit]] += prc[locpit].T
                ch = COMM.allreduce(
                    float(np.abs(ext2 - extc).max(initial=0.0)), op=MPI.MAX)
                sc = COMM.allreduce(
                    float(np.abs(ext2).max(initial=0.0)), op=MPI.MAX)
                extc = ext2
                if ch <= 1.0e-12 * max(sc, 1.0):
                    break
            keptC = np.zeros((npit, nc))
            keptC[locpit] = depc[:, pnode[locpit]].T
            COMM.Allreduce(MPI.IN_PLACE, keptC, op=MPI.SUM)
            if npc:
                keptP = keptC[:, :npc]
            if nlc:
                keptL = keptC[:, npc:]
        csink0 = lsink0 & (self.pitIDs < 0)
        if not self._domainHasOutlet:
            self._closedDepo[csink0] += np.multiply(vSed, self.inIDs)[csink0]

        # Per-depression totals: kept, fine kept, full or not. A depression
        # without a spill node (no rank) keeps up to its volume, the rest is
        # lost as in the iterative cascade.
        pr, prf = remote(out, outf)
        tot = np.zeros(npit)
        totf = np.zeros(npit)
        kept = np.zeros(npit)
        keptf = np.zeros(npit)
        tot[locpit] = arr[pnode[locpit]]
        totf[locpit] = arrf[pnode[locpit]]
        kept[locpit] = dep[pnode[locpit]]
        keptf[locpit] = depf[pnode[locpit]]
        for v in (tot, totf, kept, keptf):
            COMM.Allreduce(MPI.IN_PLACE, v, op=MPI.SUM)
        orphan = (self.pitInfo[:, 1] < 0) & land
        if orphan.any():
            o = np.where(orphan)[0]
            tot[o] = inV0[o] + pr[o]
            totf[o] = np.minimum(inVf0[o] + prf[o], tot[o])
            d1 = np.minimum(inV0[o], cap0[o])
            d2 = np.minimum(pr[o], cap0[o] - d1)
            kept[o] = d1 + d2
            keptf[o] = (d1 - np.minimum(inV0[o] - inVf0[o], d1)) + (
                d2 - np.minimum(pr[o] - prf[o], d2))
        full = tot - cap0 > 0.0
        self.pitVol = cap0 - kept
        self.pitVol[full] = 0.0
        self.pitVol[self.pitVol < 0] = 0.0
        if dual:
            self._pitRetFine = keptf
        if keptP is not None:
            if orphan.any():
                # no spill node: each class kept as the total is
                fr = np.divide(kept, tot, out=np.zeros_like(kept), where=tot > 0.0)
                keptP[orphan] = (inVp0[orphan] + 0.0) * fr[orphan, None]
            self._pitRetProv = keptP
        if keptL is not None:
            if orphan.any():
                # no spill node: each lithology kept as its size group is
                frf = np.divide(keptf, totf, out=np.zeros_like(keptf), where=totf > 0.0)
                frc = np.divide(kept - keptf, tot - totf, out=np.zeros_like(kept),
                                where=(tot - totf) > 0.0)
                fl = np.where(np.array(self.litFine)[None, :], frf[:, None], frc[:, None])
                keptL[orphan] = inVl0[orphan] * fl[orphan]
            self._pitRetL = keptL
        if full.any():
            self.sedFilled[np.isin(pid, np.where(full)[0])] = self.lFill[
                np.isin(pid, np.where(full)[0])]

        # Stray flow-terminal nodes of the second-round surface keep what
        # reaches them on a closed domain (as the next round would).
        csink = self.lsink & (pid < 0)
        if not self._domainHasOutlet and csink.any():
            self._closedDepo[own] += np.where(csink[own], arr[:nown], 0.0)

        # Load carried by the spill-over (m3/yr) added to `sedLoad`: the
        # arrival at each node outside depressions, the overflow at a spill
        # node inside its depression; zero under a filled surface.
        for whole, part in ((self.vSedLocal, arr), (self.vSedFLocal, arrf)):
            if part is arrf and not dual:
                continue
            thr = np.zeros(self.lpoints)
            thr[own] = part[:nown]
            vo = out if part is arr else outf
            sA = spill[inside]
            ov = vo[pnode[locpit[inside]]]
            thr[sA] = np.where(ov > 0.0, ov, thr[sA])
            thr[hl < self.sedFilled] = 0.0
            self.tmp.setArray(thr[own])
            self.dm.globalToLocal(self.tmp, self.tmpL)
            self.tmpL.scale(1.0 / self.dt)
            whole.axpy(1.0, self.tmpL)

        # Each lithology's spill-over load added to `_litFlux` (m3/yr), as the
        # total's: arrival outside depressions, overflow at a spill node.
        if nlc:
            for l in range(nlc):
                c = npc + l
                thr = np.zeros(self.lpoints)
                thr[own] = arrc[c, :nown]
                sA = spill[inside]
                ov = outc[c, pnode[locpit[inside]]]
                thr[sA] = np.where(ov > 0.0, ov, thr[sA])
                thr[hl < self.sedFilled] = 0.0
                self.tmp.setArray(thr[own])
                self.dm.globalToLocal(self.tmp, self.tmpL)
                self._litFlux[:, l] += self.tmpL.getArray() / self.dt

        self.tmp.set(0.0)
        self.tmp1.set(0.0)
        self.tmpL.set(0.0)
        self.nQs.set(0.0)
        return True

    def _distributeSediment(self, hl):
        """
        This function finds the continental sediment volumes to distribute downstream (down to the ocean or sinks) for a given iteration.

        :arg hl: local elevation prior deposition
        """

        t0 = process_time()

        # Define the volume to distribute
        self.vSedLocal.copy(result=self.QsL)
        self.localToGlobal(self.QsL, self.Qs)

        # Get the volumetric sediment rate (m3/yr) to distribute during the time step and convert it in volume (m3)
        vSed = self.QsL.getArray().copy() * self.dt

        # Dual lithology: distribute the fine sub-volume in lockstep so the
        # coarse-settles-first overspill in _moveDownstream is conservative.
        # vSedFLocal mirrors vSedLocal EXACTLY (it is NOT zeroed): it keeps the
        # initial fine flux and accumulates the residual overspill, so at the
        # marine sinks it ends up as the post-cascade fine reaching the sea.
        if self.stratLith:
            vSedF = self.vSedFLocal.getArray().copy() * self.dt
            self._pitRetFine = np.zeros(len(self.pitParams), dtype=np.float64)
        else:
            vSedF = None

        # Provenance: thread each class's sub-flux through the cascade so a pit's
        # retained mix (and its overspill into downstream pits) is exact.
        # _pitRetProv accumulates the per-pit retained provenance for
        # _pitProvFraction; no separate accumulator is needed.
        if self.provOn:
            vSedP = np.zeros((self.lpoints, self.provNb), dtype=np.float64)
            for c in range(self.provNb):
                self.dm.globalToLocal(self.vSedP[c], self.vSedPLocal)
                vSedP[:, c] = self.vSedPLocal.getArray() * self.dt
            self._pitRetProv = np.zeros(
                (len(self.pitParams), self.provNb), dtype=np.float64
            )
        else:
            vSedP = None

        # Several lithologies: thread each lithology's volume like the fine.
        if getattr(self, "_litMulti", False):
            vSedL = self._litFlux * self.dt
            self._pitRetL = np.zeros((len(self.pitParams), self.litNb), dtype=np.float64)
        else:
            vSedL = None

        # Drop any matrix from the prior context; _moveDownstream will rebuild
        # on iteration 0 and only rebuild thereafter when sedFilled changes.
        if self.fMat is not None:
            self.fMat.destroy()
        self.fMat = None

        # Accumulator for sediment that reaches CLOSED terminal sinks (no pit, no
        # outlet, above sea) during the cascade — deposited after the loop so a
        # closed (wall) domain conserves mass. Empty on open/marine domains.
        self._closedDepo = np.zeros(self.lpoints, dtype=np.float64)
        sfp = getattr(self, "_sedFluxPond", None)
        if sfp is not None:
            keep = ~self.lsink                   # sinks are counted by their pit
            self._closedDepo[keep] += sfp[keep]
            self._sedFluxPond = None

        step = 0
        excess = True
        if self._sedSweepOn:
            excess = not self._distributeSedimentSweep(hl, vSed, vSedF, vSedP, vSedL)
        max_iters = 5000
        while excess:
            if step >= max_iters:
                if MPIrank == 0:
                    print(
                        "Continental sediment routing did not converge after "
                        "%d iterations; continuing." % max_iters,
                        flush=True,
                    )
                break
            t1 = process_time()
            excess, _ = self._moveDownstream(vSed, vSedF, step, vSedP=vSedP,
                                             vSedL=vSedL)
            if excess:
                vSed = self.tmpL.getArray().copy()
                nvSed = vSed.copy()
                nvSed[hl < self.sedFilled] = 0.0
                self.tmpL.setArray(nvSed / self.dt)
                vSed[self.outletIDs] = 0.0
                self.vSedLocal.axpy(1.0, self.tmpL)
                if self.stratLith:
                    # Mirror the residual-flux accumulation for the fine pile.
                    vSedF = self._routedFine.copy()
                    nvSedF = vSedF.copy()
                    nvSedF[hl < self.sedFilled] = 0.0
                    self.tmpL.setArray(nvSedF / self.dt)
                    vSedF[self.outletIDs] = 0.0
                    self.vSedFLocal.axpy(1.0, self.tmpL)
                if self.provOn:
                    # Carry the routed provenance overspill to the next pit
                    # (downstream-lake chains), matching the total's treatment.
                    vSedP = self._routedProv.copy()
                    vSedP[self.outletIDs, :] = 0.0
                if vSedL is not None:
                    # Mirror the fine's residual-flux accumulation per lithology.
                    vSedL = self._routedL.copy()
                    nvL = vSedL.copy()
                    nvL[hl < self.sedFilled, :] = 0.0
                    self._litFlux += nvL / self.dt
                    vSedL[self.outletIDs, :] = 0.0
            if MPIrank == 0 and self.verbose:
                print(
                    "Downstream sediment flux computation step %d (%0.02f seconds)"
                    % (step, process_time() - t1),
                    flush=True,
                )
            step += 1

        # Diagnostic (verbose): continental-routing cascade iteration count
        # (number of spillover rounds), surfaced only when notably high.
        if MPIrank == 0 and self.verbose and step > 20:
            print(
                "[sed] continental routing cascade ran %d iterations" % step,
                flush=True,
            )

        # Final cleanup of the cached flow matrix
        if self.fMat is not None:
            self.fMat.destroy()
            self.fMat = None

        # Conservation closure for CLOSED (wall) sinks: deposit the sediment the
        # cascade routed to closed terminal sinks that are not a labelled pit
        # (collected in `_closedDepo` inside _moveDownstream — flow-terminal
        # nodes that are not a pit, an outlet, or below sea level, e.g. the low
        # corner of an all-wall box). No-op on open / marine domains. NOTE: this
        # does NOT make a fully-closed multi-step domain conserve once its basins
        # saturate — see the "wall" boundary note in the docs / AGENTS.
        # Whether ANY rank has closed-sink sediment to deposit must be decided
        # collectively: the block below runs DM scatters (localToGlobal /
        # globalToLocal), which are collective over the comm. On an open domain
        # a closed flow-terminal node (interior pit-less low point) can land on
        # one rank but not another, so a rank-local `_closedDepo.any()` guard
        # would let one rank enter the scatters while another skips ahead to
        # `_updateSinks` -> deadlock. Reduce the flag with LOR so every rank
        # takes the same branch; ranks with no closed sink contribute zeros.
        has_closed = self._closedDepo is not None and bool(self._closedDepo.any())
        has_closed = COMM.allreduce(has_closed, op=MPI.LOR)
        if has_closed:
            delta = np.zeros(self.lpoints)
            nz = self._closedDepo > 0.0
            delta[nz] = self._closedDepo[nz] / self.larea[nz]   # volume -> thickness
            # Diagnostic: this deposit is deliberately UNBOUNDED (it exists so a
            # closed domain conserves mass), so a stray flow-terminal cell can
            # take a whole trunk-river load and needle the topography.
            reportVolume(self, "closed-sink deposit", delta,
                         note="(unbounded; stray flow-terminal cells)")
            # Applied by _updateSinks together with the pit/lake infill, so it
            # goes through deposeStrat (layer, dual fine fraction, provenance).
            # Until 2026-11-12 it was added to cumED/hGlobal here directly and
            # the stratigraphy never recorded it.
            self._closedDelta = delta
        else:
            self._closedDelta = None

        self.localToGlobal(self.vSedLocal, self.vSed)
        if self.stratLith:
            self.localToGlobal(self.vSedFLocal, self.vSedF)

        if MPIrank == 0 and self.verbose:
            print(
                "Distribute Continental Sediments (%0.02f seconds)"
                % (process_time() - t0),
                flush=True,
            )

        return

    def _bottomUpDelta(self, hl, depo, pit_select):
        """
        Compute per-node deposit thickness for the pits flagged in
        `pit_select` using the bottom-up rule: lake surface stays horizontal
        at the level matching the deposited volume.

        :arg hl: local elevation prior deposition
        :arg depo: per-pit deposited volume (m^3)
        :arg pit_select: boolean array (num_pits) selecting which pits to fill

        The table level (5 levels per pit) is only a first guess: the
        volume under a level grows faster than linearly, so the interpolated
        level of a partly filled pit was too low and laid down less than
        ``depo`` (4 % of the partly filled pits' deposit on a global run, the
        rest lost). ``_pitLevelExact`` solves it. Collective: every rank must
        call it (``depo`` and ``pit_select`` are global).

        :return: per-node delta thickness (m); zero outside selected pits
        """

        num_pits = len(self.pitParams)
        target_lvl = np.full(num_pits, -np.inf, dtype=np.float64)
        active = np.where(pit_select & (depo > 0))[0]
        for p in active:
            pit_min = self.pitParams[p, 1] - self.pitParams[p, 2]
            vols = np.concatenate(([0.0], self.filled_vol[p]))
            lvls = np.concatenate(([pit_min], self.filled_lvl[p]))
            target_lvl[p] = np.interp(depo[p], vols, lvls)
        # partly filled pits (level inside the table): exact level
        part = active[depo[active] < self.filled_vol[active, -1]]
        target_lvl = self._pitLevelExact(hl, depo, part, target_lvl)

        node_target_lvl = np.full(self.lpoints, -np.inf, dtype=np.float64)
        in_pit = self.pitIDs >= 0
        node_target_lvl[in_pit] = target_lvl[self.pitIDs[in_pit]]

        surface = np.minimum(node_target_lvl, self.lFill)
        delta = np.maximum(0.0, surface - hl)

        # Mask out non-selected pits
        if active.size > 0:
            sel_node = np.isin(self.pitIDs, active)
        else:
            sel_node = np.zeros(self.lpoints, dtype=bool)
        delta[~sel_node] = 0.0
        return delta

    def _pitLevelExact(self, hl, depo, pits, lvl):
        """
        Level of each pit in ``pits`` at which the bottom-up fill
        ``sum(larea * max(min(level, lFill) - hl, 0))`` over its owned cells
        equals ``depo`` (to 1e-10 relative + 1e-6 m3): safeguarded Newton (slope = the
        flooded area below ``lFill``, bisection when a step leaves the
        bracket), starting from the table level in ``lvl``. The volume is
        piecewise linear in the level, so a few iterations suffice. Collective
        (one ``Allreduce`` and one ``LAND`` reduction per iteration, every
        rank iterates the same number of times); ``pits`` must be the same
        on every rank.

        :arg hl: local elevation prior deposition
        :arg depo: per-pit deposited volume (m^3)
        :arg pits: indices of the pits to solve
        :arg lvl: per-pit level (m), first guess; updated copy returned

        :return: per-pit level (m)
        """

        lvl = lvl.copy()
        n = pits.size
        if n == 0:
            return lvl
        num_pits = len(self.pitParams)
        pos = np.full(num_pits, -1, dtype=np.int64)
        pos[pits] = np.arange(n)
        node = (self.inIDs == 1) & (self.pitIDs >= 0)
        node[node] = pos[self.pitIDs[node]] >= 0
        k = pos[self.pitIDs[node]]
        h = hl[node]
        cap = self.lFill[node]
        a = self.larea[node]

        target = depo[pits]
        lo = self.pitParams[pits, 1] - self.pitParams[pits, 2]
        hi = self.pitParams[pits, 1].copy()
        L = np.clip(lvl[pits], lo, hi)
        for _ in range(100):
            s = np.minimum(L[k], cap)
            wet = s > h
            free = wet & (L[k] < cap)
            buf = np.concatenate((
                wsum(k[wet], ((s - h) * a)[wet], n),
                wsum(k[free], a[free], n),
            ))
            COMM.Allreduce(MPI.IN_PLACE, buf, op=MPI.SUM)
            err = buf[:n] - target
            area = buf[n:]
            done = np.abs(err) <= 1.0e-10 * target + 1.0e-6
            if COMM.allreduce(bool(done.all()), op=MPI.LAND):
                break
            lo = np.where(err < 0.0, np.maximum(lo, L), lo)
            hi = np.where(err > 0.0, np.minimum(hi, L), hi)
            Ln = 0.5 * (lo + hi)
            ok = area > 0.0
            Ln[ok] = L[ok] - err[ok] / area[ok]
            out = (Ln <= lo) | (Ln >= hi)
            Ln[out] = 0.5 * (lo[out] + hi[out])
            L = np.where(done, L, Ln)
        lvl[pits] = L
        return lvl

    def _spillCoords(self):
        """
        Globally-known XYZ coordinates of each pit's spill point.

        Each rank knows its own spill points (those it owns); we publish the
        full table by zero-filling the others and Allreducing with SUM.

        :return: (num_pits, 3) numpy array of spill coordinates
        """
        num_pits = len(self.pitParams)
        spill_xyz = np.zeros((num_pits, 3), dtype=np.float64)
        spill_idx = self.pitInfo[:, 0].astype(int)
        spill_owner = self.pitInfo[:, 1].astype(int)
        my_pits = np.where(spill_owner == MPIrank)[0]
        if my_pits.size > 0:
            valid = spill_idx[my_pits] >= 0
            mp = my_pits[valid]
            spill_xyz[mp] = self.lcoords[spill_idx[mp]]
        COMM.Allreduce(MPI.IN_PLACE, spill_xyz, op=MPI.SUM)
        return spill_xyz

    def _addPitMicroTilt(self, delta, pit_select):
        """
        Tilt each lake's deposited surface very slightly toward its spill
        point so the next flow-routing step doesn't have to deal with large
        flat areas. The tilt (~1e-6 m/m) is bounded by half of each node's
        deposit and balanced per pit by area, so each pit keeps its volume.

        :arg delta: per-node deposit thickness from bottom-up fill
        :arg pit_select: boolean array (num_pits) selecting tilted pits

        :return: tilted delta (same shape, mass preserved per pit)
        """
        num_pits = len(self.pitParams)
        # pit_select is globally consistent (built from pitParams / pitVol
        # which are MPI-reduced), so this early-exit is collective-safe.
        # We must NOT add an early-exit on sel_node.any() below: that mask is
        # local-only, so ranks with zero locally-selected cells would skip
        # the Allreduce inside _spillCoords and the per-pit reduce while
        # other ranks wait, causing a hang.
        if not pit_select.any():  # mpi-lint: ok pit_select is global (pitParams / pitVol)
            return delta

        active_pit = np.where(pit_select)[0]
        sel_node = np.isin(self.pitIDs, active_pit) & (delta > 0)

        spill_xyz = self._spillCoords()

        # Distance from each selected node to its pit's spill
        in_pit = self.pitIDs >= 0
        pit_safe = np.where(in_pit, self.pitIDs, 0)
        diff_xyz = self.lcoords - spill_xyz[pit_safe]
        dist = np.linalg.norm(diff_xyz, axis=1)

        # Per-pit area-weighted mean distance over selected owned nodes
        # (MPI reduced).
        sel_local_owned = sel_node & (self.inIDs == 1)
        ids = self.pitIDs[sel_local_owned]
        a = self.larea[sel_local_owned]
        local_sum = wsum(ids, a * dist[sel_local_owned], num_pits)
        local_area = wsum(ids, a, num_pits)
        COMM.Allreduce(MPI.IN_PLACE, local_sum, op=MPI.SUM)
        COMM.Allreduce(MPI.IN_PLACE, local_area, op=MPI.SUM)
        # explicit masks, not np.divide(..., where=): on Gadi (2026-12-04)
        # the balancing ratios below came out infinite for pits without a
        # negative side, with divide-by-zero warnings on every rank, and
        # 0 x inf made those pits NaN
        mean_dist = np.zeros(num_pits)
        m = local_area > 0
        mean_dist[m] = local_sum[m] / local_area[m]

        # Slope coefficient: ~1e-6 m/m. Lake surface is higher far from the
        # spill, lower near it -- gentle gradient pointing toward outlet.
        # The tilt is bounded by half the node's deposit, so it never removes
        # more than the node received; on a depression thousands of km wide
        # 1e-6 x distance reaches metres against a centimetre deposit, and
        # clipping the negative side created volume (2026-12-04).
        slope_coeff = 1.0e-6
        tilt = np.zeros_like(delta)
        tilt[sel_node] = np.clip(slope_coeff * (dist[sel_node] - mean_dist[pit_safe[sel_node]]),
                                 -0.5 * delta[sel_node], 0.5 * delta[sel_node])

        # Balance the tilt per pit: scale down whichever side (raised or
        # lowered volume) is larger, so the pit's volume is unchanged and the
        # bounds above still hold.
        pos = wsum(ids, a * np.maximum(tilt[sel_local_owned], 0.0), num_pits)
        neg = wsum(ids, a * np.maximum(-tilt[sel_local_owned], 0.0), num_pits)
        COMM.Allreduce(MPI.IN_PLACE, pos, op=MPI.SUM)
        COMM.Allreduce(MPI.IN_PLACE, neg, op=MPI.SUM)
        # pos and neg are sums of non-negative terms; on Gadi (2026-12-04) and
        # at 16 ranks on a Mac they came back invalid because a rank without
        # selected nodes reduced an int64 bincount (see wsum, fixed
        # 2026-12-05). The ratios stay guarded: taken only where both sides
        # are positive and finite, anything else is reported (pos, neg are
        # the same on every rank)
        bad = ~(np.isfinite(pos) & np.isfinite(neg) & (pos >= 0.0) & (neg >= 0.0))
        if bad.any() and MPIrank == 0:  # mpi-lint: ok print only, pos/neg are global
            k = np.where(bad)[0][:5]
            print("[sediment] pit micro-tilt: %d pit(s) with invalid balance sums, e.g. "
                  "pits %s pos %s neg %s" % (int(bad.sum()), k.tolist(), pos[k].tolist(),
                                             neg[k].tolist()), flush=True)
        ok = ~bad & (pos > 0.0) & (neg > 0.0)
        fpos = np.ones(num_pits)
        fneg = np.ones(num_pits)
        m = ok & (pos > neg)
        fpos[m] = neg[m] / pos[m]
        m = ok & (neg > pos)
        fneg[m] = pos[m] / neg[m]
        # one-sided pits (no lowered or no raised node): no tilt
        one = ~ok
        fpos[one] = 0.0
        fneg[one] = 0.0
        tilt[sel_node] *= np.where(tilt[sel_node] > 0.0, fpos[pit_safe[sel_node]],
                                   fneg[pit_safe[sel_node]])
        bad = ~np.isfinite(tilt)
        if bad.any():  # mpi-lint: ok rank-local print only
            print("[sediment] pit micro-tilt: %d non-finite value(s) on rank %d set to 0"
                  % (int(bad.sum()), MPIrank), flush=True)
            tilt[bad] = 0.0
        return delta + tilt

    def _identifyPitInlets(self, wet=None, low=None):
        """
        Identify cells that receive flow from a donor outside their own pit.
        These are the natural inlets where upstream sediment enters a
        depression, used as the initial-pile location for the non-linear
        diffusion path in large/deep partially-filled pits.

        With ``wet`` (lake cells, per node) and ``low`` (per pit: its water
        stands below the spill level), the inlets of a ``low`` pit are its
        lake cells that receive flow from a dry cell (inside or outside the
        pit): the shoreline where the rivers reach the water. The rim of such
        a depression lies above the water, often far above it (a closed basin
        where evaporation keeps the lake low), and a pile there built
        stratigraphy on dry slopes.

        Donors are OWNED nodes only: a ghost's initial receivers (``rcvIDi``)
        come from its truncated local neighbourhood and can be wrong, and an
        owned-destination filter would drop an inlet whose donor is owned by
        another rank, so the inlet set (hence where a pit's deposit piles up)
        would change with the partition. Each rank
        counts the crossings of its owned donors into every local destination,
        ghost or owned, and the counts are added to the destination's owner
        (``localToGlobal`` with ``ADD_VALUES``), then sent back to the ghosts.

        Scratch Vecs: ``self.tmp``, ``self.tmpL`` (overwritten). Collective.

        :return: boolean array (lpoints) marking inlet cells (owned and ghost)
        """

        if not hasattr(self, "rcvIDi"):
            return np.zeros(self.lpoints, dtype=bool)

        flowDir = self.rcvIDi.shape[1]
        src = np.repeat(np.arange(self.lpoints), flowDir)
        dst = self.rcvIDi.flatten().astype(int)
        # Drop self-loops (cells with no defined receiver)
        good = src != dst
        src = src[good]
        dst = dst[good]

        src_pit = self.pitIDs[src]
        dst_pit = self.pitIDs[dst]
        dst_in_pit = dst_pit >= 0
        cross_pit = src_pit != dst_pit
        owned_src = self.inIDs[src] == 1
        if wet is not None and low is not None and low.any():
            dlow = np.zeros(dst.size, dtype=bool)
            dlow[dst_in_pit] = low[dst_pit[dst_in_pit]]
            shore = wet[dst] & ~wet[src]
            cross_pit = np.where(dlow, shore, cross_pit)
        inlet_edges = dst_in_pit & cross_pit & owned_src

        cnt = np.zeros(self.lpoints, dtype=np.float64)
        np.add.at(cnt, dst[inlet_edges], 1.0)
        self.tmp.set(0.0)
        self.tmpL.setArray(cnt)
        self.localToGlobal(self.tmpL, self.tmp, addv=petsc4py.PETSc.InsertMode.ADD_VALUES)
        self.dm.globalToLocal(self.tmp, self.tmpL)
        return self.tmpL.getArray() > 0.5

    def _pitWaterState(self, hl):
        """
        Water in each depression, from the water surface of the step's last
        flow accumulation (`flowplex`, ``self._waterSurf``).

        :arg hl: local elevation prior deposition

        :return: ``wet`` (per node: a pit cell under water), ``low`` (per pit:
            it holds water whose surface stands more than ``FILL_LEVEL_TOL``
            below the spill level, a lake closed by evaporation or still
            filling), ``dry`` (per pit: no cell under water) and ``level`` (per
            pit: the water surface, -inf without water). ``None, None, None,
            None`` before any flow accumulation. Collective (three
            reductions).
        """

        ws = getattr(self, "_waterSurf", None)
        have = COMM.allreduce(ws is not None and len(ws) == self.lpoints, op=MPI.LAND)
        if not have:  # mpi-lint: ok `have` is reduced with LAND, the same on every rank
            return None, None, None, None
        num_pits = len(self.pitParams)
        inp = self.pitIDs >= 0
        wet = inp & (ws > hl + FILL_LEVEL_TOL)
        own = wet & (self.inIDs == 1)
        nwet = wsum(self.pitIDs[own], np.ones(int(own.sum())), num_pits)
        COMM.Allreduce(MPI.IN_PLACE, nwet, op=MPI.SUM)
        # per pit: [water surface, gap below the spill level], maxima
        mx = np.full((2, num_pits), -np.inf)
        np.maximum.at(mx[0], self.pitIDs[own], ws[own])
        np.maximum.at(mx[1], self.pitIDs[own], (self.lFill - ws)[own])
        COMM.Allreduce(MPI.IN_PLACE, mx, op=MPI.MAX)
        low = (nwet > 0) & (mx[1] > FILL_LEVEL_TOL)
        return wet, low, nwet == 0, mx[0]

    def _diffuseLargePit(self, hl, depo, pit_select):
        """
        Deposit sediment in large/deep partially-filled pits.

        The initial deposit shape is a bathymetric bottom-up fill (most of the
        volume distributed proportional to water depth below the target lake
        level) combined with a small inlet bias that seeds delta progradation.
        Marine-style non-linear diffusion then refines the surface, and a
        per-pit rescale at the end enforces exact volume conservation.

        :arg hl: local elevation prior deposition
        :arg depo: per-pit deposited volume
        :arg pit_select: boolean array (num_pits) selecting diffused pits

        :return: per-node delta thickness (m)
        """

        num_pits = len(self.pitParams)
        active = np.where(pit_select & (depo > 0))[0]
        if active.size == 0:  # mpi-lint: ok active = pit_select & depo, both global per-pit
            return np.zeros(self.lpoints, dtype=np.float64)

        # Build node-level mask for selected pits
        sel_node = np.isin(self.pitIDs, active)

        # Water in the pits: a lake below its spill level gets its inlets at
        # its shoreline and no deposit above its surface; a dry pit fills
        # bottom-up (no inlet pile). Without a flow accumulation (wet None)
        # every pit keeps the rim inlets.
        wet, low, dry, lake_lvl = self._pitWaterState(hl)
        if wet is None:
            low = np.zeros(num_pits, dtype=bool)
            dry = np.zeros(num_pits, dtype=bool)

        # Identify inlets among selected pits
        inlet_mask = self._identifyPitInlets(wet=wet, low=low) & sel_node

        # Per-pit inlet count (globally)
        inlet_count = np.zeros(num_pits, dtype=np.float64)
        own_inlet = inlet_mask & (self.inIDs == 1)    # ghosts would count twice
        if own_inlet.any():
            ids = self.pitIDs[own_inlet]
            grp = npi.group_by(ids)
            up, cnts = grp.sum(np.ones_like(ids, dtype=np.float64))
            inlet_count[up] = cnts
        COMM.Allreduce(MPI.IN_PLACE, inlet_count, op=MPI.SUM)

        # Pits in the active set that have no detected inlet on any rank
        # (rare; can happen for orphan basins with all-flat boundaries) fall
        # back to the highest in-pit cell as a one-cell pile.
        no_inlet = active[(inlet_count[active] == 0) & ~dry[active]]
        if no_inlet.size > 0:  # mpi-lint: ok no_inlet from active, the Allreduced inlet_count and dry
            # Batched two-step reduction so the cost is independent of
            # len(no_inlet). Step 1 finds the global max elevation per pit;
            # step 2 finds which rank held that max (lowest rank wins ties).
            # The previous element-wise MAX over [elev, rank, idx] was
            # incorrect because the rank field maxes independently of elev,
            # so only the highest MPIrank ever wrote, regardless of which
            # rank actually owned the highest cell.
            mpisize = COMM.Get_size()
            local_top_elev = np.full(num_pits, -np.inf, dtype=np.float64)
            local_top_idx = np.full(num_pits, -1, dtype=np.int64)
            for p in no_inlet:
                cand = (self.pitIDs == p) & (self.inIDs == 1)
                if low[p]:
                    cand &= wet                # the highest cell under water
                pit_local = np.where(cand)[0]
                if pit_local.size > 0:
                    k = np.argmax(hl[pit_local])
                    local_top_elev[p] = hl[pit_local[k]]
                    local_top_idx[p] = pit_local[k]

            # Step 1: max elevation per pit, globally
            global_top_elev = local_top_elev.copy()
            COMM.Allreduce(
                MPI.IN_PLACE, global_top_elev, op=MPI.MAX
            )

            # Step 2: each rank publishes its rank if it owns a cell whose
            # elevation matches the global max for that pit; sentinel mpisize
            # otherwise. MIN reduction picks the lowest-ranked match (stable
            # tie-break).
            winner = np.full(num_pits, mpisize, dtype=np.int64)
            for p in no_inlet:
                if (
                    local_top_idx[p] >= 0
                    and abs(local_top_elev[p] - global_top_elev[p]) < 1.0e-12
                ):
                    winner[p] = MPIrank
            COMM.Allreduce(MPI.IN_PLACE, winner, op=MPI.MIN)

            # Only the winner rank writes the inlet mask + bumps inlet_count
            for p in no_inlet:
                if (
                    int(winner[p]) == MPIrank
                    and local_top_idx[p] >= 0
                ):
                    inlet_mask[int(local_top_idx[p])] = True
                    inlet_count[p] = 1.0
            # Step 3: sync inlet_count so all ranks see the bumps
            COMM.Allreduce(MPI.IN_PLACE, inlet_count, op=MPI.MAX)

        # Initial deposit shape: (1 - bias_frac) of each pit's volume is
        # distributed proportional to local water depth below the target lake
        # level (a bottom-up bathymetric fill), and bias_frac is concentrated
        # at the inlets to seed delta progradation. Starting the diffusion
        # solver from a near-final lake-floor geometry avoids the rim-only
        # blocky artefact produced by a pure inlet-point pile. The fraction
        # is configurable via the `nlPitInletBias` YAML key (clamped [0, 1]).
        bias_frac = self.nl_pit_inlet_bias
        bias_p = np.where(dry, 0.0, bias_frac)       # dry pits: bottom-up only

        # Target lake water level per active pit: the level at which the
        # bottom-up fill holds depo, solved by _pitLevelExact from the table
        # level (as the bottom-up path does). The table level alone, linear
        # in the volume between the deepest node and the first table level,
        # sat a few cm above the deepest node when a step's deposit is small
        # against the lake: that node was then the only one under water, got
        # the whole (1 - bias) part of the deposit (100-400 m in one step on
        # the Black Sea floor of a global run), and the diffusion left a
        # single-node spike at the deepest point of the lake every step
        # (2026-12-05). Collective: active is the same on every rank.
        target_lvl = np.full(num_pits, -np.inf, dtype=np.float64)
        for p in active:
            pit_min = self.pitParams[p, 1] - self.pitParams[p, 2]
            vols = np.concatenate(([0.0], self.filled_vol[p]))
            lvls = np.concatenate(([pit_min], self.filled_lvl[p]))
            target_lvl[p] = np.interp(depo[p], vols, lvls)
        target_lvl = self._pitLevelExact(hl, depo, active, target_lvl)

        in_pit = self.pitIDs >= 0
        pit_safe = np.where(in_pit, self.pitIDs, 0)
        node_lvl = np.where(in_pit, target_lvl[pit_safe], -np.inf)
        water_depth = np.maximum(0.0, node_lvl - hl)
        water_depth[~sel_node] = 0.0

        # Per-pit sum of water_depth * area over owned cells, MPI-reduced.
        denom = np.zeros(num_pits, dtype=np.float64)
        owned = (self.inIDs == 1) & sel_node
        if owned.any():
            ids = self.pitIDs[owned]
            grp = npi.group_by(ids)
            up, sums = grp.sum((water_depth * self.larea)[owned])
            denom[up] = sums
        COMM.Allreduce(MPI.IN_PLACE, denom, op=MPI.SUM)

        # Bathymetric baseline: thick where the lake is deep, thin near rim.
        delta_init = np.zeros(self.lpoints, dtype=np.float64)
        denom_node = denom[pit_safe]
        ok = (denom_node > 0) & sel_node
        delta_init[ok] = (
            (1.0 - bias_p[pit_safe[ok]])
            * depo[pit_safe[ok]]
            * water_depth[ok]
            / np.maximum(denom_node[ok], 1e-30)
        )

        # Inlet bias: bias_frac * depo[p] / (n_inlets * area). For pits where
        # the bathymetric baseline is degenerate (denom == 0) fall back to
        # the original inlet-only behaviour so all the volume is still placed.
        bias_at_inlet = np.where(denom > 0, bias_p, 1.0)
        if inlet_mask.any():
            iIDs = np.where(inlet_mask)[0]
            for c in iIDs:
                p = self.pitIDs[c]
                if inlet_count[p] > 0:
                    delta_init[c] += (
                        bias_at_inlet[p]
                        * depo[p]
                        / (inlet_count[p] * self.larea[c])
                    )

        # Run non-linear diffusion over the selected pit cells. Diffusion is
        # zero outside this mask so deposit cannot spread out of the basin.
        delta_smooth = self._diffuseImplicit(
            delta_init, sel_node, self.nl_pit_K, label="lake"
        )

        # Per-pit mass rescale: enforce sum(delta_smooth * larea) == depo[p]
        # Compute global sum per pit
        actual_vol = np.zeros(num_pits, dtype=np.float64)
        owned = (self.inIDs == 1) & sel_node
        if owned.any():
            ids = self.pitIDs[owned]
            vol_per_node = (delta_smooth * self.larea)[owned]
            grp = npi.group_by(ids)
            up, sums = grp.sum(vol_per_node)
            actual_vol[up] = sums
        COMM.Allreduce(MPI.IN_PLACE, actual_vol, op=MPI.SUM)

        with np.errstate(divide="ignore", invalid="ignore"):
            scale = np.where(
                actual_vol > 0, depo / np.maximum(actual_vol, 1e-30), 1.0
            )
        in_pit = self.pitIDs >= 0
        pit_safe = np.where(in_pit, self.pitIDs, 0)
        node_scale = scale[pit_safe]
        node_scale[~sel_node] = 0.0
        delta_smooth = delta_smooth * node_scale

        # No deposit above the lake surface (lFill): the inlet pile and the
        # diffusion are not bounded by it, and on a global run the inlets of
        # the Black Sea lake (its spill points at the Bosporus and the Kerch
        # Strait) rose 0.1 m a step above the water, lifting the spill and
        # the lake with it (+7.7 m in 70 kyr; 2026-12-05). What lies above
        # the surface is laid down bottom-up on the deposited surface at its
        # exact level, so each pit keeps its volume. Collective.
        # A lake standing below its spill level (closed by evaporation, or
        # still filling) caps the deposit at its water surface instead: above
        # it lie the dry slopes of the depression (2026-12-16).
        owned = (self.inIDs == 1) & sel_node
        over = np.maximum(hl + delta_smooth - self.lFill, 0.0)
        if low.any():
            nlow = sel_node & low[pit_safe]
            cap = np.maximum(np.minimum(lake_lvl[pit_safe], self.lFill), hl)
            over = np.where(nlow, np.maximum(hl + delta_smooth - cap, 0.0), over)
        over[~sel_node] = 0.0
        excess = wsum(self.pitIDs[owned], (over * self.larea)[owned], num_pits)
        COMM.Allreduce(MPI.IN_PLACE, excess, op=MPI.SUM)
        part = np.where(excess > 0.0)[0]
        if part.size > 0:  # mpi-lint: ok excess is Allreduced, the same on every rank
            delta_smooth -= over
            h2 = hl + delta_smooth
            lvl = self._pitLevelExact(h2, excess, part, target_lvl)
            node_lvl = np.where(np.isin(self.pitIDs, part), lvl[pit_safe], -np.inf)
            delta_smooth += np.maximum(0.0, np.minimum(node_lvl, self.lFill) - h2)

        # Largest slope of the deposit (diffusion: pitSlope, opt-in): the
        # step's deposit otherwise piles on the same shoreline nodes step
        # after step, and the lake-margin wedges grow straight up against the
        # border faults (fronts of 40-50 degrees in a coupled rift).
        if self.nl_pit_slope > 0.0:
            wl = None
            if self.nl_pit_slope_depth > 0.0:
                # water surface of each node: the fill level, or the surface
                # of a lake standing below its spill
                wl = np.array(self.lFill, dtype=np.float64)
                if low.any():
                    nlow = sel_node & low[pit_safe]
                    wl = np.where(nlow, np.minimum(lake_lvl[pit_safe], wl), wl)
            delta_smooth = self._pitSlopeLimit(hl, delta_smooth, sel_node, wl)

        return delta_smooth

    def _pitSlopeLimit(self, hl, delta, sel, wl=None):
        r"""
        Limit the slope of the deposit surface of the diffused depressions
        (``diffusion: pitSlope``, :math:`S_c`, opt-in). On the surface
        :math:`z = h + \delta`, a node with a deposit whose drop to a
        neighbour of the same pit exceeds :math:`S_c d_{ij}` (:math:`d_{ij}`
        the distance between them) passes half of its largest excess, at
        most its deposit, to those neighbours in proportion to their excess.
        Repeated (synchronous passes) until no node moves more than 1 mm, at
        most ``PIT_SLOPE_MAXPASS`` passes. Only the step's deposit moves,
        never more than a node holds, and only between nodes of the same pit,
        so each pit keeps its volume exactly and nothing rises above the
        source (so above the water). Material reaching the foot of a steep
        front stays there, so the front builds forward at :math:`S_c`.

        With ``diffusion: pitSlopeDepth`` (:math:`D > 0`) the limit of the
        edge :math:`ij` decreases with its depth below the water surface,
        :math:`S_c \max(e^{-d_{ij}/D}, f)` (:math:`f` =
        ``PIT_SLOPE_REL_FLOOR``), :math:`d_{ij}` the mean depth of the two
        nodes on the surface at the start of the call (fixed during the
        passes, and the same for :math:`ij` and :math:`ji`, so the volume
        stays exact): fronts steep near the shore and flatter towards the
        toe. The kernels take the edge threshold :math:`S_{ij} d_{ij}` in
        place of the distance and a slope of 1.

        The passes are the Fortran kernels ``pitslopeexc`` (each node's move
        and excess sum) and ``pitslopepull`` (what each node receives). On
        one rank all passes run in Fortran (``pitslopeloop``); on several,
        each pass syncs the moves, the excess sums and the deposit to the
        ghosts, so the result does not depend on the partition. Collective:
        syncs and one ``LOR`` reduction per pass, the same number of passes on
        every rank. Scratch: ``self.tmpL``, ``self.tmp1`` (through
        ``_gravSync``).

        :arg hl: local elevation before the deposit (m)
        :arg delta: deposit thickness (m, local array)
        :arg sel: nodes of the diffused pits (local boolean array)
        :arg wl: water surface of each node (m, local array), for
            ``pitSlopeDepth``; None: the same limit at every depth
        :return: the deposit thickness after the moves (owner-synced)
        """
        sync = self._gravSync
        S = self.nl_pit_slope
        ngb = self.FVmesh_ngbID
        valid = ngb >= 0
        nb = np.where(valid, ngb, 0)
        owned = self.inIDs == 1
        a = getattr(self, "_capArea", None)
        if a is None or len(a) != self.lpoints:
            # owner areas on the ghosts (the mesh does not change)
            a = self._capArea = sync(self.larea.copy())
        dist = getattr(self, "_pitSlopeDist", None)
        if dist is None or dist.shape != ngb.shape:
            dist = np.linalg.norm(self.lcoords[:, None, :] - self.lcoords[nb], axis=2)
            dist = self._pitSlopeDist = np.where(valid, dist, 0.0)
        pid = np.where(sel, self.pitIDs, -1).astype(np.float64)
        pid = np.rint(sync(pid)).astype(np.int64)
        same = (valid & (pid[:, None] >= 0) & (pid[nb] == pid[:, None])).astype(np.int32)
        ngb32 = np.where(valid, ngb, -1).astype(np.int32)
        h = sync(np.asarray(hl, dtype=np.float64))
        d = sync(np.asarray(delta, dtype=np.float64))
        if wl is not None and self.nl_pit_slope_depth > 0.0:
            # per-edge threshold S(depth) * dist, passed as the distance with S = 1
            w = sync(np.asarray(wl, dtype=np.float64))
            dep = np.maximum(w - (h + d), 0.0)
            dedge = 0.5 * (dep[:, None] + dep[nb])
            fac = np.maximum(np.exp(-dedge / self.nl_pit_slope_depth), PIT_SLOPE_REL_FLOOR)
            dist = np.where(valid, S * fac * dist, 0.0)
            S = 1.0
        tol = 1.0e-3
        if COMM.Get_size() == 1:
            d, npass, moved = pitslopeloop(h, d, same, ngb32, dist, a, S, tol, PIT_SLOPE_MAXPASS)
        else:
            moved = 0.0
            npass = 0
            for npass in range(PIT_SLOPE_MAXPASS):
                t, esum = pitslopeexc(h, d, same, ngb32, dist, S, tol)
                if not COMM.allreduce(bool((t[owned] > 0.0).any()), op=MPI.LOR):
                    break
                moved += float((t * a)[owned].sum())
                t = sync(t)
                esum = sync(esum)
                d = sync(pitslopepull(h, d, same, ngb32, dist, a, S, t, esum))
            moved = COMM.allreduce(moved, op=MPI.SUM)
        if self.verbose and MPIrank == 0:
            print("[pitSlope] %d passes, %0.4g km3 moved down lake fronts"
                  % (npass, moved * 1.0e-9), flush=True)
        return np.maximum(d, 0.0)

    def _pitFineFraction(self, hl, delta, depo):
        """
        Dual-lithology (3b + fine-enriched overspill): set the per-node fine
        fraction of the continental pit/lake deposit so fine settles toward the
        depocenter and coarse builds the inlet/margins, conserving each pit's
        RETAINED fine volume.

        Composition only — the deposit geometry ``delta`` is NOT modified, so
        model dynamics (elevations, flow) are untouched; the worst case of a
        bug here is a wrong recorded composition, caught by the per-fraction
        invariant + fine-conservation tests.

        Mechanism:
          - Per-pit retained fine fraction ``ff_pit = _pitRetFine / depo`` —
            the fine actually kept in the pit under coarse-settles-first
            (accumulated through the cascade by ``_moveDownstream``); a pit that
            overspilled keeps a coarse-enriched deposit, the excess fine having
            travelled downstream.
          - Bathymetric depth ``d = max(lFill − hl, 0)`` is the depocenter
            proxy (deep at the centre, shallow at the rim/inlet — independent
            of where the deposit piled).
          - The split STRENGTH is the per-fraction inlet-bias contrast
            ``seg = clip(pitInletBias.coarse − pitInletBias.fine, −1, 1)``:
            coarse is pulled to the inlet/rim and fine to the depocenter, so
            their contrast sets how strongly the composition tracks depth.
            ``coarse == fine`` ⇒ no segregation (uniform ``ff_pit``);
            ``coarse > fine`` ⇒ fine concentrates in the deep depocenter (the
            geological norm, e.g. ``{coarse: 0.5, fine: 0.0}``); the
            full-strength end ``coarse − fine == 1`` recovers the pure
            depth-proportional profile.
          - Fine fraction is biased toward the depocenter via the shape factor
            ``1 + seg·(d/d̄ − 1)`` about the deposit-weighted mean depth ``d̄``,
            so ``Σ(delta·larea·ffrac) == ff_pit·Σ(delta·larea) ==``
            the fine volume retained in the pit.

        :arg hl: pre-deposition local elevation
        :arg delta: per-node continental deposit thickness (local)
        :arg depo: per-pit deposited (retained) volume (m^3)
        """
        num_pits = len(self.pitParams)
        in_pit = self.pitIDs >= 0
        owned = (self.inIDs == 1) & in_pit

        # ---- per-pit retained fine fraction (coarse-settles-first) ----
        ff_pit = np.divide(
            self._pitRetFine, depo, out=np.zeros(num_pits), where=depo > 0
        )
        np.clip(ff_pit, 0.0, 1.0, out=ff_pit)

        # ---- deposit-weighted mean bathymetric depth per pit ----
        depth = np.maximum(self.lFill - hl, 0.0)
        dw = np.zeros(num_pits, dtype=np.float64)   # Σ delta*larea
        dwd = np.zeros(num_pits, dtype=np.float64)  # Σ delta*larea*depth
        if owned.any():
            ids = self.pitIDs[owned]
            grp = npi.group_by(ids)
            up = grp.unique
            dl = (delta * self.larea)[owned]
            dw[up] = grp.sum(dl)[1]
            dwd[up] = grp.sum(dl * depth[owned])[1]
        COMM.Allreduce(MPI.IN_PLACE, dw, op=MPI.SUM)
        COMM.Allreduce(MPI.IN_PLACE, dwd, op=MPI.SUM)

        depthbar = np.divide(dwd, dw, out=np.zeros(num_pits), where=dw > 0)

        # ---- per-node biased fine fraction (depocenter-weighted) ----
        # Segregation strength = the per-fraction inlet-bias contrast
        # (strata.pitInletBias). coarse - fine == 1 recovers the pure
        # depth-proportional profile; == 0 gives a uniform composition; < 0
        # inverts it (fine to the rim). The shape factor (d/d̄ - 1) has
        # deposit-weighted mean 0, so the per-pit fine volume is conserved for
        # ANY strength (mean ffrac stays ff_pit).
        seg = float(
            np.clip(self.pit_inlet_bias_coarse - self.pit_inlet_bias_fine, -1.0, 1.0)
        )
        pit_safe = np.where(in_pit, self.pitIDs, 0)
        ffp = ff_pit[pit_safe]
        db = depthbar[pit_safe]
        shape = np.where(db > 0.0, depth / np.maximum(db, 1.0e-30) - 1.0, 0.0)
        ffrac = np.where(in_pit & (db > 0.0), ffp * (1.0 + seg * shape), 0.0)
        np.clip(ffrac, 0.0, 1.0, out=ffrac)
        self.depoFineFrac[in_pit] = ffrac[in_pit]

        if getattr(self, "_litMulti", False):
            # Each pit's retained mix of lithologies, uniform within the pit:
            # each lithology's part of its group's retained volume.
            self._setPitLitShare(depo, pit_safe, in_pit)

        return

    def _setPitLitShare(self, depo, pit_safe, in_pit):
        """
        Several lithologies: share of each lithology in its size group for the
        deposit of every pit, from the per-pit retained volumes ``_pitRetL``
        (global per pit). The coarse group retained is the pit deposit minus
        its retained fine. Rank-local.
        """
        coarse = np.maximum(depo - self._pitRetFine, 0.0)
        share = np.zeros((len(depo), self.litNb), dtype=np.float64)
        fine = np.array(self.litFine)
        fsum = self._pitRetL[:, fine].sum(axis=1)
        cden = np.maximum(coarse, self._pitRetL[:, ~fine].sum(axis=1))
        for l in range(self.litNb):
            den = fsum if self.litFine[l] else cden
            share[:, l] = np.divide(self._pitRetL[:, l], den, out=np.zeros_like(den),
                                    where=den > 0.0)
        for l in range(self.litNb):
            self.litShare[l][in_pit] = share[pit_safe, l][in_pit]

    def _pitProvFraction(self, depo):
        """
        Provenance (B2b-pit): set the per-node source composition of the
        continental pit/lake deposit to each pit's RETAINED provenance mix,
        tracked through the overspill cascade by ``_moveDownstream``.

        Unlike the dual-lithology fine fraction there is **no depocenter bias**
        — provenance is a passive label, so every node in a pit records the same
        retained mix. ``_pitRetProv[pit, :]`` sums over classes to the pit's
        retained volume ``depo[pit]`` (the cascade conserves each class), so the
        per-pit fractions ``_pitRetProv / depo`` sum to 1 and ``depoProvFrac``
        stays summed-to-1 — ``stratP`` partitions ``stratH`` machine-exactly.

        Composition only — the deposit geometry is untouched.

        :arg depo: per-pit deposited (retained) volume (m^3)
        """
        num_pits = len(self.pitParams)
        in_pit = self.pitIDs >= 0

        # Per-pit retained provenance fraction (overspill-chain aware).
        ffp = np.divide(
            self._pitRetProv,
            depo[:, None],
            out=np.zeros((num_pits, self.provNb)),
            where=depo[:, None] > 0,
        )
        # Guard rounding: renormalise rows with deposit to sum to 1.
        rsum = ffp.sum(axis=1)
        good = rsum > 0
        ffp[good] /= rsum[good][:, None]

        pit_safe = np.where(in_pit, self.pitIDs, 0)
        self.depoProvFrac[in_pit, :] = ffp[pit_safe][in_pit, :]

        return

    def _updateSinks(self, hl):
        """
        Update depression elevations based on incoming sediment volumes.

        Three-path algorithm depending on the pit's fill state and size:
          1. Pit fully filled (depo >= pitVolume) -- bottom-up to lFill (rim).
          2. Partial fill, pit small/shallow (volume below `nl_pit_volume` OR
             depth below `nl_pit_depth`) -- bottom-up + per-pit micro-tilt
             toward the spill point so the lake surface is not perfectly flat
             (avoids large flats in the next flow-routing step).
          3. Partial fill, pit large AND deep -- inlet-pile initial condition
             + marine-style non-linear diffusion. Produces emergent
             clinoform-like deposit progradation from the inlets.

        :arg hl: local elevation prior deposition
        """

        depo = self.pitParams[:, 0] - self.pitVol
        depo[depo < 0] = 0.0
        pit_volume = self.pitParams[:, 0]
        pit_depth = self.pitParams[:, 2]

        # Path classification
        active = depo > 0
        full_fill = active & (depo >= pit_volume - 1.0e-6)
        partial = active & ~full_fill
        is_large = (pit_volume >= self.nl_pit_volume) & (
            pit_depth >= self.nl_pit_depth
        )
        diffuse_path = partial & is_large
        bottomup_path = (full_fill | (partial & ~is_large))

        # Path 1+2: bottom-up
        delta = self._bottomUpDelta(hl, depo, bottomup_path)

        if bottomup_path.any():
            delta = self._addPitMicroTilt(delta, bottomup_path)

        # Path 3: large/deep partial fill via diffusion
        if diffuse_path.any():
            delta_diff = self._diffuseLargePit(hl, depo, diffuse_path)
            delta = delta + delta_diff

        # Dual lithology (3b): bias the deposit composition within pits — fine
        # to the depocenter, coarse to the inlet/margins, using the cascade-
        # tracked retained fine (coarse-settles-first). Geometry (delta) is
        # unchanged; only self.depoFineFrac (read by deposeStrat) is set.
        if self.stratLith:
            self._pitFineFraction(hl, delta, depo)

        # Provenance (B2b-pit): record each pit's retained source mix (uniform
        # within the pit; cascade-tracked overspill keeps downstream-lake chains
        # exact). Geometry unchanged; only self.depoProvFrac (read by
        # deposeStrat) is set.
        if self.provOn:
            self._pitProvFraction(depo)

        # Robustness guard (B): a pit fills bottom-up toward its spill rim
        # (`lFill`), which is bounded by the surrounding relief — so pit
        # deposition can never physically raise a node above the highest existing
        # terrain. If a transient upstream instability corrupts the fill level
        # (e.g. a de-armoured high-discharge node whose soil-SPL solve diverged),
        # `delta` can otherwise pile hundreds of km into an isolated deep pit and
        # spike the topography. Cap the deposited thickness so the new elevation
        # never exceeds the pre-deposition global maximum; legitimate basin fills
        # (toward a rim well below the highest peak) are far under this bound and
        # untouched.
        gmax = self.hGlobal.max()[1]
        cur = self.hLocal.getArray()               # current elevation (post continental depo)
        capped = np.minimum(delta, np.maximum(gmax - cur, 0.0))
        # Diagnostic: how much the guard had to clip. A large clipped volume
        # means the fill demanded an unphysical level (corrupted upstream
        # state) -- and note the guard is only as good as `gmax`: if an earlier
        # UNBOUNDED stage already spiked the topography this cap is useless.
        reportVolume(self, "pit-fill clipped", delta - capped,
                     note="(gmax = %.2f m)" % gmax)
        delta = capped

        # Closed-sink deposit from the cascade (stray flow-terminal cells and
        # routing-repair volume, _distributeSediment). Those cells are not pit
        # cells, so `delta` is zero there; adding it here sends it through
        # deposeStrat with the rest of the continental deposit. Not capped by
        # the pit guard above: it is mass the cascade already removed.
        cd = getattr(self, "_closedDelta", None)
        if cd is not None:
            delta = delta + cd
            self._closedDelta = None

        # Apply deposit
        reportVolume(self, "pit/lake infill", delta)
        self.tmpL.setArray(delta)
        self.localToGlobal(self.tmpL, self.tmp)
        self.cumED.axpy(1.0, self.tmp)
        self.hGlobal.axpy(1.0, self.tmp)
        self.dm.globalToLocal(self.cumED, self.cumEDLocal)
        self.dm.globalToLocal(self.hGlobal, self.hLocal)
        probeZ(self, "  pit/lake infill")

        # Update soil thickness (both modes — updateSoilThickness applies the
        # subaqueous/ice gates; in regolith mode it skips the deposition increment
        # since pit/lake infill is stratigraphy, not soil). DESIGN_SOIL_REGOLITH.md §5.
        if self.cptSoil:
            self.updateSoilThickness()

        # Update stratigraphic layer parameters
        if self.stratNb > 0:
            self.deposeStrat()
            self.elevStrat()

        # In case there is other sediment type
        self.pitParams[:, 0] = self.pitVol.copy()

        return

    def sedChange(self):
        """
        This function is the main entry point to perform continental river-induced deposition. It calls the private functions:

        - _getSedFlux
        - _distributeSediment
        - _updateSinks

        """

        # Find Continental Sediment Fluxes
        self._getSedFlux()
        if self.reuseFlow:
            # load routed before the incision (seaChange removes what passes
            # through cells eroded below sea level since)
            self._loadInit = self.vSedLocal.getArray().copy()
            self._loadInitF = self.vSedFLocal.getArray().copy()

        # Compute depressions information as elevations changed due to erosion
        self.fillElevation(sed=True)
        hl = self.hLocal.getArray().copy()
        self.lsink = self.lsinki.copy()
        self.pitVol = self.pitParams[:, 0].copy()

        # Distribute inland sediments
        self.sedFilled = hl.copy()
        self._distributeSediment(hl)

        self._updateSinks(hl)

        return
