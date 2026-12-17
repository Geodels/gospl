import re
import os
import gc
import sys
import h5py
import glob
import shutil
import petsc4py
import numpy as np

from mpi4py import MPI

from gospl import COMM, PCOMM
from time import process_time

from gospl.tools.constants import DISCHARGE_FLOOR


# Fields written in double precision: the ones a restart reads back
# (readData). In single precision the restored surface lost the 1-ulp tilts of
# the depression fill and broke near-ties on flat ground, so the flow, and the
# whole run, diverged after a restart (2026-11-24). The other outputs are for
# viewing and stay single precision.
_RESTART_F64 = ("elev", "erodep", "EDrate", "sedLoad", "sedLoadF", "FA", "fillFA",
                "iceH", "flexIso", "gravDep", "soilH", "wtable", "duricrust", "coastEro", "karstDiss")
_F64_XMF = re.compile(r'Precision="4" (Dimensions="[^"]*">[^<]*:/(?:%s)</DataItem>)'
                      % "|".join(_RESTART_F64))

MPIrank = PCOMM.Get_rank()
MPIsize = PCOMM.Get_size()
MPIcomm = COMM


class WriteMesh(object):
    """
    Class for writing model outputs. The outputs are written as hdf5 files for each mesh partition.

    .. note::

        The model outputs are all located in an user-defined output folder (`dir` key in the inputfile documentation) and consist of a time series file named `gospl.xdmf` and 2 other folders (`h5` and `xmf`).

    The `XDMF` file is the main entry point for visualising the output and should be sufficient for most users. This file can easely be opened within `Paraview <https://www.paraview.org/download/>`_.
    """

    def __init__(self):
        """
        Initialise model outputs parameters.
        """

        self.step = 0
        self.stratStep = 1
        self.file = "gospl"

        # HDF5 dataset compression options, applied to every create_dataset via
        # `**self._h5opts`. Driven by the YAML `output: compression:` setting
        # (parsed in inputparser._readOut -> self.outCompress):
        #   "gzip" (default)  -> {"compression": "gzip"}  (historical behaviour)
        #   int 0..9          -> gzip at that level (trade CPU for file size)
        #   "none"/False/None -> {}  (uncompressed: fastest I/O, largest files)
        # gzip is CPU-serial per dataset and can dominate wall-clock at scale
        # and high output cadence; disabling it trades disk for speed.
        comp = getattr(self, "outCompress", "gzip")
        if comp in (None, False, "none", "None", ""):
            self._h5opts = {}
        elif isinstance(comp, bool):  # True -> default gzip
            self._h5opts = {"compression": "gzip"}
        elif isinstance(comp, int):
            self._h5opts = {"compression": "gzip", "compression_opts": comp}
        else:
            self._h5opts = {"compression": comp}

        if MPIrank == 0:
            self._createOutputDir()

        # Sync the chosen output dir to all processors
        self.outputDir = MPIcomm.bcast(self.outputDir, root=0)

        # In case of a restarting simulation, get the corresponding time
        # values according to the restarting step (or checkpoint)
        self._rst = None
        if getattr(self, "_ckptDir", None) is not None:
            # restart from a checkpoint (`checkpoint`): the counters as they
            # were, the forcing replayed in `_restartForcing`
            st = self._ckptState
            self.step = int(st["step"])
            self.tNow = float(st["tNow"])
            self.rStart = self.tNow
            self.saveTime = float(st["saveTime"])
            self.stratStep = int(st["stratStep"])
            self.saveStrat = float(st["saveStrat"])
            self._rst = st
        elif self.rStep > 0:
            self.step = self.rStep + 1
            # The state of the continuous run when it wrote output rStep (at
            # the top of a step, before that step opens its layer): rStep * n
            # layers above the basement, and the next layer due now. readData
            # then takes the layer count from the file. (It was rStep * n + 1
            # with the next layer one interval later: a restarted run skipped
            # one layer and its compaction, and diverged from the continuous
            # run; 2026-11-24.)
            if self.strat > 0:
                n = int(self.tout / self.strat)
                self.stratStep = self.rStep * n
            self.tNow = self.tStart + self.rStep * self.tout
            self.rStart = self.tStart + self.rStep * self.tout
            self.saveTime = self.tNow + self.tout
            self.saveStrat = self.tEnd + self.tout
            if self.strat > 0:
                self.saveStrat = self.tNow
            self._rst = self._replayCounters()
        else:
            self.rStart = self.tStart

        if self.strataFile is not None:
            self.stratStep = self.initLay

        # Petsc vectors
        self.upsG = self.hGlobal.duplicate()
        self.upsL = self.hLocal.duplicate()

        return

    # ------------------------------------------------------------------
    # Checkpoint and restart at any time
    # ------------------------------------------------------------------
    CKPT_STATE = "gospl_state.json"

    def checkpoint(self, path):
        """
        Write the model state at the current time to the folder ``path``, so
        that ``Model(input, restart=path)`` continues the run from there as if
        it had not stopped (any time, not only an output time; on any number
        of MPI ranks, see `_openRestart`). Call it between steps (`runStep` /
        `advance`). COLLECTIVE.

        The folder holds the restart fields of the outputs (double precision,
        one file per rank, plus the stratigraphy) and ``gospl_state.json``:
        the time, the start time of the previous step, the output and layer
        counters, the flexure interval counter, the event counter of each
        forcing table and the plate-motion state. A plate-interpolation
        displacement due now is applied first (`flushTectonics`).

        :arg path: checkpoint folder (created if needed)
        """
        import json

        self.flushTectonics()
        if self.tNow <= self.tEnd and (self.saveTime == self.tStart or self.tNow >= self.saveTime):
            # the output due now is written first, as the next `runStep`
            # would (paleo-elevation fit, then `visModel`; both idempotent at
            # a given time): the restarted run does not write it again with
            # its discharge recomputed on the restored surface, and a run
            # that stops here keeps its output at this time (2026-12)
            self.updatePaleoZ()
            self.visModel()
        if MPIrank == 0:
            os.makedirs(path, exist_ok=True)
        MPIcomm.Barrier()
        self._outputMesh(ckpt=path)
        if self.flexOn:
            h5file = os.path.join(path, "%s.p%d.h5" % (self.file, MPIrank))
            with h5py.File(h5file, "a") as f:
                f.create_dataset("hOldFlex", data=self.hOldFlex.getArray()[:, None])
        state = {
            "version": 1, "nprocs": MPIsize, "tNow": self.tNow,
            "tPrev": getattr(self, "_tPrev", None), "dt": self.dt,
            "step": self.step, "saveTime": self.saveTime,
            "stratStep": self.stratStep, "saveStrat": self.saveStrat,
            "flexCount": getattr(self, "flexCount", None),
            "rainNb": getattr(self, "rainNb", -1), "evapNb": getattr(self, "evapNb", -1),
            "sedfactNb": getattr(self, "sedfactNb", -1), "teNb": getattr(self, "teNb", -1),
            "tecNb": getattr(self, "tecNb", -1), "plateStep": bool(getattr(self, "plateStep", False)),
            "tecExternal": bool(getattr(self, "_tecExternal", False)),
        }
        if MPIrank == 0:
            with open(os.path.join(path, self.CKPT_STATE), "w") as f:
                json.dump(state, f, indent=1)
        MPIcomm.Barrier()
        if MPIrank == 0 and self.verbose:
            print("Checkpoint written at %.6g yr in %s" % (self.tNow, path), flush=True)

    @staticmethod
    def readCheckpointState(path):
        """The ``gospl_state.json`` of a checkpoint folder (rank 0 reads,
        every rank gets it). COLLECTIVE."""
        import json

        st = None
        if MPIrank == 0:
            f = os.path.join(path, WriteMesh.CKPT_STATE)
            if not os.path.exists(f):
                raise ValueError("not a goSPL checkpoint (no %s): %s" % (WriteMesh.CKPT_STATE, path))
            with open(f) as fh:
                st = json.load(fh)
        st = MPIcomm.bcast(st, root=0)
        return st

    def _replayCounters(self):
        """
        Restart from output ``rstep``: the counters the continuous run had at
        the restart time, from the selection rules of the forcing tables
        replayed over the start times of the steps before it (the rain,
        evaporation, erodibility-factor and Te tables advance at most one
        event at the end of a step, at the step's start time; the tectonic
        events at the start of a step, ``start < t + dt``). Trimming the
        tables instead would drop the event active at the restart time when
        it is not the last one (a climate change at 150 yr applied from a
        restart at 100 yr).
        """

        def advance(df, nb, t, strict=False):
            if df is None:
                return nb
            if nb == -1:
                return 0
            if nb < len(df) - 1:
                s = df.at[nb + 1, "start"]
                if (s < t + self.dt) if strict else (s <= t):
                    return nb + 1
            return nb

        tables = {"rainNb": getattr(self, "raindata", None),
                  "evapNb": getattr(self, "evapdata", None),
                  "sedfactNb": getattr(self, "sedfacdata", None),
                  "teNb": getattr(self, "tedata", None)}
        nb = {k: (0 if df is not None else -1) for k, df in tables.items()}
        tec = getattr(self, "tecdata", None)
        tecNb = -1
        t, tprev, n = self.tStart, None, 0
        tol = 1.0e-6 * self.dt
        rNow = self.tNow
        while t < rNow - tol:
            tecNb = advance(tec, tecNb, t, strict=True)
            for k, df in tables.items():
                nb[k] = advance(df, nb[k], t)
            tprev = t
            t += self.dt
            n += 1
        st = dict(nb)
        st.update(tPrev=tprev, tecNb=tecNb, plateStep=None, tecExternal=False,
                  flexCount=n - 1)
        return st

    def _restartForcing(self):
        """
        At a restart, after the fields are read back: replay the forcing
        update the continuous run made at the end of its last step (at that
        step's start time, `UnstMesh._forcingUpdate`, with each event counter
        one below its value so the active event is selected and its maps
        loaded again; the sea level of that step, then the next one), reload
        the tectonic event that was active (at the restart time: the plate
        remap schedule resumes, a displacement already applied is not applied
        again) and the flexure interval counter.
        """

        st = self._rst
        if st is None:
            return
        tPrev = st.get("tPrev")
        if tPrev is not None:
            now = self.tNow
            for k in ("rainNb", "evapNb", "sedfactNb", "teNb"):
                if k in st and hasattr(self, k):
                    setattr(self, k, max(int(st[k]) - 1, -1))
            if hasattr(self, "_iceSeriesIdx"):
                self._iceSeriesIdx = None
            self.tNow = float(tPrev)
            self.sealevel = self.seafunction(self.tNow)
            self._seaInit = True
            self._forcingUpdate()
            if self.flexOn and getattr(self, "tedata", None) is not None:
                self._updateTe()
            self.tNow = now
        if st.get("flexCount") is not None and self.flexOn:
            self.flexCount = int(st["flexCount"])
        if st.get("tecExternal"):
            self._tecExternal = True
        elif getattr(self, "tecdata", None) is not None and int(st.get("tecNb", -1)) >= 0:
            self._loadTecEvent(int(st["tecNb"]))
            # A single plate displacement due at or before now was applied
            # before the checkpoint (flushed) or before the output (rstep):
            # not again. (A remap schedule resumes after now by itself.)
            if st.get("plateStep") is False or (
                self.plateStep and self._remapT is None
                and self.plateTimer <= self.tNow + 1.0e-6 * self.dt
            ):
                self.plateStep = False

    def visModel(self):
        """
        Main function to write model outputs on disk.
        """

        # Output time step for first step
        if self.saveTime == self.tStart:
            self._outputMesh()
            self._outputSoluteBudget()
            self.saveTime += self.tout

        # Output time step after start time
        elif self.tNow >= self.saveTime:
            self._outputMesh()
            self._outputSoluteBudget()
            self.saveTime += self.tout

        return

    def _outputSoluteBudget(self):
        """
        Append the domain-integrated **solute budget** (Level-B geochemistry) to a
        ``<outputDir>/gw_solute_budget.csv`` time series — the per-tracer scalars
        that are NOT mesh fields (so cannot be gridded output): cumulative
        dissolved / precipitated / ocean-exported mass, and, with river routing /
        marine coupling, the per-step river flux delivered to the ocean and the
        cumulative marine reservoir. This is where to read ``gwOceanFlux`` &c.

        ``gwDissolved``/``gwPrecip``/``gwOceanFlux`` are per-rank partial sums, so
        they are reduced to global totals here (collective — all ranks call);
        rank 0 writes the row. Called once per output step from ``visModel``.
        """
        if not getattr(self, "gwGeochemOn", False):
            return
        nsp = int(self.gwNspecies)
        diss = np.zeros(nsp); prec = np.zeros(nsp); ocn = np.zeros(nsp)
        MPIcomm.Allreduce(np.ascontiguousarray(self.gwDissolved), diss, op=MPI.SUM)
        MPIcomm.Allreduce(np.ascontiguousarray(self.gwPrecip), prec, op=MPI.SUM)
        MPIcomm.Allreduce(np.ascontiguousarray(self.gwOceanFlux), ocn, op=MPI.SUM)
        river = getattr(self, "gwRiverLoad", False)
        marine = getattr(self, "gwMarineCoupling", False)
        if MPIrank != 0:
            return
        path = os.path.join(self.outputDir, "gw_solute_budget.csv")
        names = [str(n) for n in self.gwGeoName]
        first = not getattr(self, "_soluteBudgetOpened", False)
        fresh = first and self.rStep == 0
        self._soluteBudgetOpened = True
        if first and not fresh and os.path.exists(path):
            # restarted: the rows from this time on were written by the run
            # that went on (or an earlier restart); drop them so that the file
            # is that of the continuous run (2026-12-13)
            tcut = float("%.6g" % self.tNow)
            with open(path) as fcsv:
                lines = fcsv.readlines()
            keep = lines[:1] + [ln for ln in lines[1:]
                                if ln.strip() and float(ln.split(",", 1)[0]) < tcut]
            with open(path, "w") as fcsv:
                fcsv.writelines(keep)
        header = fresh or not os.path.exists(path)
        with open(path, "w" if fresh else "a") as fcsv:
            if header:
                cols = ["time"]
                for nm in names:
                    cols += ["dissolved_" + nm, "precipitated_" + nm, "oceanflux_" + nm]
                    if river:
                        cols += ["riverToOcean_" + nm]
                    if marine:
                        cols += ["marine_" + nm]
                fcsv.write(",".join(cols) + "\n")
            row = ["%.6g" % self.tNow]
            for k, nm in enumerate(names):
                row += ["%.6g" % diss[k], "%.6g" % prec[k], "%.6g" % ocn[k]]
                if river:
                    row += ["%.6g" % self.riverSoluteToOceanSp[k]]
                if marine:
                    row += ["%.6g" % self.marineSolute[k]]
            fcsv.write(",".join(row) + "\n")
        return

    def _createOutputDir(self):
        """
        Create a directory to store outputs. By default the folder will be called `output`. If a folder name is specified in the YAML input file, this name will be used.

        .. note::

            The input option `makedir` gives the ability to delete any existing output folder with the same name (if set to `False`) or to create a new folder with the given dir name plus a number at the end (*e.g.* `outputDir_XX` if set to `True` with `XX` the run number). It prevents overwriting on top of previous runs.

        """

        # Get output directory
        # os.path.join keeps an absolute `dir` as given (cwd + "/" + dir
        # did not: "/data/run" became "<cwd>/data/run").
        if self.outputDir is not None:
            self.outputDir = os.path.join(os.getcwd(), self.outputDir)
        else:
            self.outputDir = os.path.join(os.getcwd(), "output")

        if self.rStep == 0 and getattr(self, "_ckptDir", None) is None:
            if self.makedir:
                if os.path.exists(self.outputDir):
                    # Find the first free numeric suffix (handles gaps in the
                    # numbering caused by manual deletion of intermediate dirs).
                    base = self.outputDir
                    n = 0
                    while os.path.exists(f"{base}_{n}"):
                        n += 1
                    self.outputDir = f"{base}_{n}"
            else:
                if os.path.exists(self.outputDir):
                    shutil.rmtree(self.outputDir, ignore_errors=True)

            os.makedirs(self.outputDir)
            os.makedirs(self.outputDir + "/h5")
            os.makedirs(self.outputDir + "/xmf")
        else:
            # a restart (output step or checkpoint) continues in the run's
            # folder and keeps its earlier outputs; created if absent (a
            # restart into another folder). Until 2026-12 a checkpoint restart
            # deleted the folder (or, with `makedir`, wrote to a new one): a
            # chain of coupled jobs kept only its last job's outputs.
            for sub in ("", "/h5", "/xmf"):
                os.makedirs(self.outputDir + sub, exist_ok=True)

        shutil.copy(self.finput, self.outputDir)

        return

    def _outputStrat(self, ckpt=None):
        """
        Saves mesh local stratigraphic information stored in the DMPlex as HDF5 file. The following variables will be recorded:

        - elevation at time of deposition, considered to be to the current elevation for the top stratigraphic layer `stratZ`.
        - thickness of each stratigrapic layer `stratH` accounting for both erosion & deposition events.
        - porosity of sediment `phiS` in each stratigraphic layer computed at center of each layer.

        .. important::

            It is worth mentioning that the stratigraphic architecture is only outputed as HDF5 files and does not record the XMF and XDMF files. A set of post-processing scripts are then required to extract the information and visualise the stratigraphic records at any specific time step.
        """

        t = process_time()
        h5file = (
            self.outputDir
            + "/h5/stratal."
            + str(self.step)
            + ".p"
            + str(MPIrank)
            + ".h5"
        )
        if ckpt is not None:
            h5file = os.path.join(ckpt, "stratal.p%d.h5" % MPIrank)
        with h5py.File(h5file, "w") as f:

            # Write stratal layers elevations per layers
            f.create_dataset(
                "stratZ",
                shape=(self.lpoints, self.stratStep + 1),
                dtype="float64",
                **self._h5opts,
            )
            f["stratZ"][:, : self.stratStep + 1] = self.stratZ[:, : self.stratStep + 1]

            # Write stratal layers thicknesses per layers
            f.create_dataset(
                "stratH",
                shape=(self.lpoints, self.stratStep + 1),
                dtype="float64",
                **self._h5opts,
            )
            f["stratH"][:, : self.stratStep + 1] = self.stratH[:, : self.stratStep + 1]

            # Write porosity values for coarse sediments
            f.create_dataset(
                "phiS",
                shape=(self.lpoints, self.stratStep + 1),
                dtype="float64",
                **self._h5opts,
            )
            f["phiS"][:, : self.stratStep + 1] = self.phiS[:, : self.stratStep + 1]

            # Per-layer erodibility multiplier (applied on top of self.K
            # in the SPL evaluation when the layer is exposed). Always 1.0
            # for layers deposited by goSPL; can be non-uniform when the
            # initial-strata file supplies a `stratK` field.
            if self.stratK is not None:
                f.create_dataset(
                    "stratK",
                    shape=(self.lpoints, self.stratStep + 1),
                    dtype="float64",
                    **self._h5opts,
                )
                f["stratK"][:, : self.stratStep + 1] = self.stratK[
                    :, : self.stratStep + 1
                ]

            # Lithology piles (dual-lithology fine fraction = lithology 0, as
            # stratHf / phiF). Only written when the piles are allocated
            # (readStratLayers); single-fraction outputs are unchanged.
            if getattr(self, "stratHL", None) is not None:
                for l in range(self.litNb):
                    hk, pk = self._litOutKeys(l)
                    for key, arr in ((hk, self.stratHL[l]), (pk, self.phiL[l])):
                        f.create_dataset(
                            key,
                            shape=(self.lpoints, self.stratStep + 1),
                            dtype="float64",
                            **self._h5opts,
                        )
                        f[key][:, : self.stratStep + 1] = arr[:, : self.stratStep + 1]

            # Diagenetic induration archive (0..1 per layer). Only written when
            # the groundwater/duricrust feature is on (self.stratDuri allocated);
            # restored on restart. Model memory — the crust integrates over My.
            if getattr(self, "stratDuri", None) is not None:
                f.create_dataset(
                    "stratDuri",
                    shape=(self.lpoints, self.stratStep + 1),
                    dtype="float64",
                    **self._h5opts,
                )
                f["stratDuri"][:, : self.stratStep + 1] = self.stratDuri[
                    :, : self.stratStep + 1
                ]

            # Level-B crust chemistry archive: per-layer dominant solute species
            # (stratCrustType) and, with provenance, dominant source region
            # (stratCrustSource). Integer codes stored as float64 (-1 = no
            # crust). Only written when geochemistry is on; restored on restart.
            if getattr(self, "stratCrustType", None) is not None:
                f.create_dataset(
                    "stratCrustType",
                    shape=(self.lpoints, self.stratStep + 1),
                    dtype="float64",
                    **self._h5opts,
                )
                f["stratCrustType"][:, : self.stratStep + 1] = self.stratCrustType[
                    :, : self.stratStep + 1
                ]
            if getattr(self, "stratCrustSource", None) is not None:
                f.create_dataset(
                    "stratCrustSource",
                    shape=(self.lpoints, self.stratStep + 1),
                    dtype="float64",
                    **self._h5opts,
                )
                f["stratCrustSource"][:, : self.stratStep + 1] = self.stratCrustSource[
                    :, : self.stratStep + 1
                ]

            # In-model provenance: per-layer per-class thickness (lpoints,
            # layers, classes). Only written when provenance tracers are on.
            if getattr(self, "provOn", False):
                f.create_dataset(
                    "stratP",
                    shape=(self.lpoints, self.stratStep + 1, self.provNb),
                    dtype="float64",
                    **self._h5opts,
                )
                f["stratP"][:, : self.stratStep + 1, :] = self.stratP[
                    :, : self.stratStep + 1, :
                ]

        MPIcomm.Barrier()

        if MPIrank == 0 and self.verbose:
            print(
                "Creating stratal outputfile \
                  (%0.02f seconds)"
                % (process_time() - t),
                flush=True,
            )

        return

    def _outputMesh(self, ckpt=None):
        """
        Saves mesh local information stored in the DMPlex to HDF5 file. If the file already exists, it will be overwritten. Mesh characteristics are recorded for each partition. The following variables will be available:

        - surface elevation `elev`.
        - cumulative erosion & deposition values `erodep`.
        - erosion & deposition rate values `EDrate` for the considered time step.
        - flow accumulation `FA`.
        - flow accumulation `fillFA` considering pit filling.
        - river sediment load `sedLoad`.
        - soil thickness `soilH` if soil production is considered.
        - uplift subsidence values if vertical tectonic forcing is considered `uplift`.
        - flexural isostasy rebound `flexIso` if flexure is considered.
        - precipitation maps based on forcing conditions `rain` (could also correspond to the orographic rain if the functionality is turned on).

        """

        t = process_time()
        if self.step == 0 and ckpt is None:
            topology = self.outputDir + "/h5/topology.p" + str(MPIrank) + ".h5"
            with h5py.File(topology, "w") as f:
                f.create_dataset(
                    "coords",
                    shape=(self.lpoints, 3),
                    dtype="float32",
                    **self._h5opts,
                )
                f["coords"][:, :] = self.lcoords
                f.create_dataset(
                    "cells",
                    shape=(len(self.lcells[:, 0]), 3),
                    dtype="int32",
                    **self._h5opts,
                )
                f["cells"][:, :] = self.lcells + 1
            self.elems = MPIcomm.gather(len(self.lcells[:, 0]), root=0)
            self.nodes = MPIcomm.gather(self.lpoints, root=0)

        h5file = (
            self.outputDir
            + "/h5/"
            + self.file
            + "."
            + str(self.step)
            + ".p"
            + str(MPIrank)
            + ".h5"
        )
        if ckpt is not None:
            h5file = os.path.join(ckpt, "%s.p%d.h5" % (self.file, MPIrank))
        with h5py.File(h5file, "w") as f:
            f.create_dataset(
                "elev",
                shape=(self.lpoints, 1),
                dtype="float64",
                **self._h5opts,
            )
            f["elev"][:, 0] = self.hLocal.getArray()
            f.create_dataset(
                "erodep",
                shape=(self.lpoints, 1),
                dtype="float64",
                **self._h5opts,
            )
            f["erodep"][:, 0] = self.cumEDLocal.getArray()
            f.create_dataset(
                "EDrate",
                shape=(self.lpoints, 1),
                dtype="float64",
                **self._h5opts,
            )
            data = self.EbLocal.getArray().copy()
            f["EDrate"][:, 0] = data
            if not self.fast:
                f.create_dataset(
                    "waterFill",
                    shape=(self.lpoints, 1),
                    dtype="float32",
                    **self._h5opts,
                )
                f["waterFill"][:, 0] = self.waterFilled
            f.create_dataset(
                "fillFA",
                shape=(self.lpoints, 1),
                dtype="float64",
                **self._h5opts,
            )
            data = self.fillFAL.getArray().copy()
            data[data <= DISCHARGE_FLOOR] = DISCHARGE_FLOOR
            if not self.fast:
                data[self.seaID] = 1.0
            f["fillFA"][:, 0] = data
            f.create_dataset(
                "FA",
                shape=(self.lpoints, 1),
                dtype="float64",
                **self._h5opts,
            )
            data = self.FAL.getArray().copy()
            data[data <= DISCHARGE_FLOOR] = DISCHARGE_FLOOR
            if not self.fast:
                data[self.seaID] = 1.0
            f["FA"][:, 0] = data

            if self.iceOn:
                f.create_dataset(
                    "iceH",
                    shape=(self.lpoints, 1),
                    dtype="float64",
                    **self._h5opts,
                )
                data = self.iceHL.getArray().copy()
                data[data <= DISCHARGE_FLOOR] = DISCHARGE_FLOOR
                if not self.fast:
                    data[self.seaID] = 1.0
                f["iceH"][:, 0] = data

                # Basal sliding speed (m/yr): the abrasion driver and a
                # diagnostic of ice dynamics.
                f.create_dataset(
                    "iceUb",
                    shape=(self.lpoints, 1),
                    dtype="float32",
                    **self._h5opts,
                )
                f["iceUb"][:, 0] = self.iceUbL.getArray().copy()

                # Ablation meltwater (m^3/yr) re-injected into the rivers: the
                # glacial contribution to downstream discharge.
                f.create_dataset(
                    "iceMelt",
                    shape=(self.lpoints, 1),
                    dtype="float32",
                    **self._h5opts,
                )
                f["iceMelt"][:, 0] = self.iceMeltRiverL.getArray().copy()

                # Glacial abrasion rate E_g = Kg|u_b|^l (m/yr); zero where
                # abrasion is off (Kg = 0).
                f.create_dataset(
                    "iceAbr",
                    shape=(self.lpoints, 1),
                    dtype="float32",
                    **self._h5opts,
                )
                f["iceAbr"][:, 0] = self.iceAbrL.getArray().copy()
                # Ice discharge (m^3/yr) from the diagnostic 'mfd' flow model
                # (the ELA accumulation routed downhill).
                f.create_dataset(
                    "iceFA",
                    shape=(self.lpoints, 1),
                    dtype="float32",
                    **self._h5opts,
                )
                f["iceFA"][:, 0] = self.iceFAL.getArray().copy()

            if self.flexOn:
                f.create_dataset(
                    "flexIso",
                    shape=(self.lpoints, 1),
                    dtype="float64",
                    **self._h5opts,
                )
                f["flexIso"][:, 0] = self.localFlex
            if getattr(self, "coastOn", False) and getattr(self, "coastEro", None) is not None:
                f.create_dataset(
                    "coastEro",
                    shape=(self.lpoints, 1),
                    dtype="float64",
                    **self._h5opts,
                )
                f["coastEro"][:, 0] = self.coastEro
            if getattr(self, "karstOn", False) and getattr(self, "karstDiss", None) is not None:
                f.create_dataset(
                    "karstDiss",
                    shape=(self.lpoints, 1),
                    dtype="float64",
                    **self._h5opts,
                )
                f["karstDiss"][:, 0] = self.karstDiss
            if getattr(self, "_tempExt", None) is not None:
                # surface temperature set by a coupled climate model
                # (`Model.setTemperature`), for viewing
                f.create_dataset(
                    "temperature",
                    shape=(self.lpoints, 1),
                    dtype="float32",
                    **self._h5opts,
                )
                f["temperature"][:, 0] = self._tempExt
            # Carbonate state carried from one step to the next, kept for a
            # restart only (no XDMF entry): the previous step's clastic
            # deposition rate (`sedrate`), the mud throughflow (`turbidity`,
            # source transport) and the pelagic deposits below the
            # settling floor carried over (`_pelCarry`, carbonate and clay).
            if getattr(self, "carbOn", False):
                f.create_dataset("carbSedRate", data=np.asarray(
                    self._carbSedRate, dtype=np.float64)[:, None], **self._h5opts)
                if getattr(self, "_turbTransport", False):
                    r = getattr(self, "_turbRate", None)
                    f.create_dataset("turbRate", data=(np.zeros(self.lpoints) if r is None
                                                       else np.asarray(r, dtype=np.float64))[:, None],
                                     **self._h5opts)
            if getattr(self, "pelOn", False) and getattr(self, "_pelCarry", None) is not None:
                f.create_dataset("pelCarry", data=np.asarray(self._pelCarry, dtype=np.float64),
                                 **self._h5opts)
            if getattr(self, "waveOn", False) and getattr(self, "waveE", None) is not None:
                f.create_dataset(
                    "waveE",
                    shape=(self.lpoints, 1),
                    dtype="float32",
                    **self._h5opts,
                )
                f["waveE"][:, 0] = self.waveE
            if getattr(self, "sstOn", False) and getattr(self, "_sstMaps", None) is not None:
                f.create_dataset(
                    "sst",
                    shape=(self.lpoints, 1),
                    dtype="float32",
                    **self._h5opts,
                )
                f["sst"][:, 0] = self._sst()
            if getattr(self, "pelOn", False):
                f.create_dataset(
                    "pelDep",
                    shape=(self.lpoints, 1),
                    dtype="float32",
                    **self._h5opts,
                )
                f["pelDep"][:, 0] = self.pelDep
            if getattr(self, "carbOn", False):
                f.create_dataset(
                    "carbProd",
                    shape=(self.lpoints, 1),
                    dtype="float32",
                    **self._h5opts,
                )
                f["carbProd"][:, 0] = self.carbProd
            if getattr(self, "gravOn", False):
                f.create_dataset(
                    "gravDep",
                    shape=(self.lpoints, 1),
                    dtype="float64",
                    **self._h5opts,
                )
                f["gravDep"][:, 0] = self.gravDep
            if self.cptSoil:
                f.create_dataset(
                    "soilH",
                    shape=(self.lpoints, 1),
                    dtype="float64",
                    **self._h5opts,
                )
                f["soilH"][:, 0] = self.Lsoil.getArray().copy()
            if getattr(self, "gwOn", False):
                # Net groundwater recharge (m/yr) — the water-table source term.
                f.create_dataset(
                    "recharge",
                    shape=(self.lpoints, 1),
                    dtype="float32",
                    **self._h5opts,
                )
                f["recharge"][:, 0] = self.rechargeL.getArray().copy()
                # Water-table head (m) and depth below the surface (m). Under the
                # sea the head is pinned to the surface (h = z, a boundary
                # condition), so marine nodes carry the physical values there —
                # `wtable = z` and `wtdepth = 0` (a flat sea surface, not a
                # spurious deep water table). These are the raw fields.
                f.create_dataset(
                    "wtable",
                    shape=(self.lpoints, 1),
                    dtype="float64",
                    **self._h5opts,
                )
                f["wtable"][:, 0] = self.headL.getArray().copy()
                f.create_dataset(
                    "wtdepth",
                    shape=(self.lpoints, 1),
                    dtype="float32",
                    **self._h5opts,
                )
                f["wtdepth"][:, 0] = self.wtDepth.copy()
                if getattr(self, "gwConserveBaseflow", False):
                    # Seepage-return (baseflow) discharge to the rivers (m^3/yr).
                    # It is a LAND flux (feeds rivers); the closure already
                    # excludes marine seepage nodes, but a few coastal nodes can
                    # flip land->sea between the groundwater step and this output
                    # (seaID is recomputed after erosion), so zero the marine
                    # nodes here to keep baseflow strictly on land in the output.
                    bflow = self.baseflowL.getArray().copy()
                    bflow[self.seaID] = 0.0
                    f.create_dataset(
                        "baseflow",
                        shape=(self.lpoints, 1),
                        dtype="float32",
                        **self._h5opts,
                    )
                    f["baseflow"][:, 0] = bflow
                if getattr(self, "duriOn", False):
                    # Duricrust thickness (m), induration degree (0..1) and the
                    # erodibility armoring multiplier Karmor = 1 - armor_max*duriF.
                    f.create_dataset(
                        "duricrust",
                        shape=(self.lpoints, 1),
                        dtype="float64",
                        **self._h5opts,
                    )
                    f["duricrust"][:, 0] = self.duriHL.getArray().copy()
                    f.create_dataset(
                        "induration",
                        shape=(self.lpoints, 1),
                        dtype="float32",
                        **self._h5opts,
                    )
                    f["induration"][:, 0] = self.duriF.copy()
                    f.create_dataset(
                        "Karmor",
                        shape=(self.lpoints, 1),
                        dtype="float32",
                        **self._h5opts,
                    )
                    f["Karmor"][:, 0] = self.duriKarmor.copy()
                if getattr(self, "gwGeochemOn", False):
                    # Level-B geochemistry: total dissolved solute concentration
                    # (summed over tracers) and the baseflow-carried export flux.
                    f.create_dataset(
                        "solute",
                        shape=(self.lpoints, 1),
                        dtype="float32",
                        **self._h5opts,
                    )
                    f["solute"][:, 0] = self.gwSolute.sum(axis=1)
                    f.create_dataset(
                        "soluteflux",
                        shape=(self.lpoints, 1),
                        dtype="float32",
                        **self._h5opts,
                    )
                    f["soluteflux"][:, 0] = self.gwSoluteFlux.copy()
                    if self.gwNspecies > 1:
                        # Dominant crust-forming tracer per node (−1 = no crust);
                        # small ints stored as float32 for the generic XDMF path.
                        f.create_dataset(
                            "crust_type",
                            shape=(self.lpoints, 1),
                            dtype="float32",
                            **self._h5opts,
                        )
                        f["crust_type"][:, 0] = self.gwCrustType.astype("float32")
                    if getattr(self, "provOn", False):
                        # Dominant source-rock class of the crust (solute-source
                        # provenance, −1 = no crust).
                        f.create_dataset(
                            "crust_source",
                            shape=(self.lpoints, 1),
                            dtype="float32",
                            **self._h5opts,
                        )
                        f["crust_source"][:, 0] = self.gwCrustSource.astype("float32")
                    if getattr(self, "gwRiverLoad", False):
                        # River dissolved load: solute routed down the surface
                        # network (m³/yr), accumulating downstream to the coast.
                        f.create_dataset(
                            "riverSolute",
                            shape=(self.lpoints, 1),
                            dtype="float32",
                            **self._h5opts,
                        )
                        f["riverSolute"][:, 0] = self.riverSolute.copy()
                        if getattr(self, "gwMarineCoupling", False):
                            # Per-node solute entering the ocean at coast/outlet
                            # exits this step (marine coupling, m³/yr).
                            f.create_dataset(
                                "marineSoluteInput",
                                shape=(self.lpoints, 1),
                                dtype="float32",
                                **self._h5opts,
                            )
                            f["marineSoluteInput"][:, 0] = self.marineSoluteInput.copy()
                            # Marine reservoir per species (global, the same on
                            # every rank): model memory, drawn down by the
                            # carbonate burial (carbonate_supply), so restored
                            # on restart.
                            f.create_dataset("marineSolute",
                                             data=np.asarray(self.marineSolute,
                                                             dtype=np.float64))
                    if self.gwNspecies > 1:
                        # Per-species fields, named by tracer: concentration,
                        # crust contribution, groundwater seepage export, and —
                        # with river routing on — the routed river dissolved load.
                        river = getattr(self, "gwRiverLoad", False)
                        for k in range(self.gwNspecies):
                            nm = str(self.gwGeoName[k]).replace(" ", "_")
                            perk = [
                                ("solute_%s" % nm, self.gwSolute[:, k]),
                                ("crust_%s" % nm, self.gwCrustBySpecies[:, k]),
                                ("soluteflux_%s" % nm, self.gwSoluteFluxSp[:, k]),
                            ]
                            if river:
                                perk.append(
                                    ("riverSolute_%s" % nm, self.riverSoluteSp[:, k])
                                )
                            for field, arr in perk:
                                f.create_dataset(
                                    field,
                                    shape=(self.lpoints, 1),
                                    dtype="float32",
                                    **self._h5opts,
                                )
                                f[field][:, 0] = arr

            f.create_dataset(
                "sedLoad",
                shape=(self.lpoints, 1),
                dtype="float64",
                **self._h5opts,
            )
            data = self.vSedLocal.getArray().copy()
            data[data <= DISCHARGE_FLOOR] = DISCHARGE_FLOOR
            f["sedLoad"][:, 0] = data
            # Dual-lithology fine sediment load (m3/yr). `sedLoad` is the TOTAL
            # (coarse+fine) flux; `sedLoadF` is the fine sub-flux, so coarse =
            # sedLoad - sedLoadF. Only written when dual lithology is enabled.
            if self.stratLith:
                f.create_dataset(
                    "sedLoadF",
                    shape=(self.lpoints, 1),
                    dtype="float64",
                    **self._h5opts,
                )
                dataF = self.vSedFLocal.getArray().copy()
                dataF[dataF <= DISCHARGE_FLOOR] = DISCHARGE_FLOOR
                f["sedLoadF"][:, 0] = dataF
                # Surface exposed fine fraction (mud share of the topmost
                # non-empty stratigraphic layer): the in-place composition,
                # directly viewable in ParaView. Complements sedLoadF (the
                # fine *flux*). 1 - coarse fraction from _surfaceComposition.
                f.create_dataset(
                    "surfFineFrac",
                    shape=(self.lpoints, 1),
                    dtype="float32",
                    **self._h5opts,
                )
                f["surfFineFrac"][:, 0] = 1.0 - self._surfaceComposition()
            if self.upsub is not None:
                f.create_dataset(
                    "uplift",
                    shape=(self.lpoints, 1),
                    dtype="float32",
                    **self._h5opts,
                )
                f["uplift"][:, 0] = self.upsub
            if self.rainVal is not None:
                f.create_dataset(
                    "rain",
                    shape=(self.lpoints, 1),
                    dtype="float32",
                    **self._h5opts,
                )
                f["rain"][:, 0] = self.rainVal
            if self.evapdata is not None and self.evapVal is not None:
                f.create_dataset(
                    "evap",
                    shape=(self.lpoints, 1),
                    dtype="float32",
                    **self._h5opts,
                )
                f["evap"][:, 0] = self.evapVal
            # state carried between steps that the fields above do not hold
            # exactly (restart only)
            self._writeCarriedState(f)
            if self.memclear:
                del data
                gc.collect()

        if self.stratNb > 0 and self.stratStep > 0:
            self._outputStrat(ckpt)

        if ckpt is not None:
            # a checkpoint (`checkpoint`): the fields only, no XMF, no step
            MPIcomm.Barrier()
            return

        if MPIrank == 0:
            self._save_DMPlex_XMF()
            self._save_XDMF()

        MPIcomm.Barrier()
        if MPIrank == 0 and self.verbose:
            print(
                "Creating outputfile (%0.02f seconds)" % (process_time() - t),
                flush=True,
            )

        if MPIrank == 0:
            print("+++ Output Simulation Time: %0.02f years" % (self.tNow), flush=True)

        self.step += 1

        return

    # per-rank partial sums over owned nodes (reduced when written): summed
    # over the old ranks and given to the new rank 0 at a restart on another
    # number of ranks; other non-node values are global (taken from rank 0)
    _RESTART_SUMS = ("gwDissolved", "gwPrecip", "gwOceanFlux", "gwLakeInflow")

    def _restartPaths(self, kind, nprocs):
        """Files of a restart (``kind`` "main" or "strat") written on
        ``nprocs`` ranks: a checkpoint folder or the outputs of ``rstep``."""
        ckpt = getattr(self, "_ckptDir", None)
        out = []
        for k in range(nprocs):
            if ckpt is not None:
                name = ("%s.p%d.h5" % (self.file, k)) if kind == "main" else ("stratal.p%d.h5" % k)
                out.append(os.path.join(ckpt, name))
            else:
                base = self.file if kind == "main" else "stratal"
                out.append("%s/h5/%s.%d.p%d.h5" % (self.outputDir, base, self.step - 1, k))
        return out

    def _restartNprocs(self):
        """Number of ranks the restart files were written on. COLLECTIVE."""
        st = getattr(self, "_ckptState", None)
        if st is not None and "nprocs" in st:
            return int(st["nprocs"])
        n = None
        if MPIrank == 0:
            n = len(glob.glob("%s/h5/%s.%d.p*.h5" % (self.outputDir, self.file, self.step - 1)))
        return int(MPIcomm.bcast(n, root=0))

    def _openRestart(self, kind):
        """
        The restart file of this rank (an open ``h5py.File``), or, when the
        restart files were written on another number of ranks, a reader that
        assembles this rank's rows from all of them (`_RemapRestart`).
        """
        n = self._restartNprocs()
        paths = self._restartPaths(kind, n)
        if n == MPIsize:
            if not os.path.exists(paths[MPIrank]):
                raise ValueError("Restart file is missing... (%s)" % paths[MPIrank])
            return h5py.File(paths[MPIrank], "r")
        if kind == "main" or getattr(self, "_restartMaps", None) is None:
            self._restartMaps = _RemapRestart.build(self._restartPaths("main", n), self.locIDs)
            if MPIrank == 0 and self.verbose:
                print("Restart written on %d ranks, read on %d: rows redistributed" % (n, MPIsize),
                      flush=True)
        return _RemapRestart(paths, self._restartMaps, self.lpoints, self._RESTART_SUMS)

    def _carriedState(self):
        """
        State carried from one step to the next that the viewing fields of
        the outputs do not hold exactly, written to the ``restart`` group of
        every output and checkpoint (`_writeCarriedState`) and restored by
        `readData`: ``(name, kind)`` with kind ``vec`` (a local PETSc Vec),
        ``array`` or ``scalar`` (attributes of the model).

        - sediment composition of the last routing: ``fineFrac``,
          ``depoFineFrac`` (dual lithology), ``litShare`` (several
          lithologies), ``provFrac``, ``depoProvFrac``, ``_lastDepoProvFrac``
          (provenance); the transport-limited river deposit of the next
          step's erosion is recorded with them (``G > 0``);
        - ice: the raw thickness ``iceHL`` (``iceH`` is written floored and
          with 1 m on the sea, for viewing) and, with flexure, the ice already
          loaded on the plate ``iceFlex`` (an older output without it: taken
          as ``iceHL``, the state of a flexure solved every step);
        - flexure: the volcanic load of the current flexure interval
          ``volcLoad`` (volcanic events);
        - carbonate: the time since each node was flooded ``_carbAge``
          (factories with a ``colonisation`` time; an older output without
          it: the nodes under the sea are taken as colonised);
        - groundwater: the surface of the last groundwater update
          ``gwZlast`` (duricrust breakdown), the water-table depth of that
          update ``wtDepth``, the across-bed lake flux ``gwLakeFlux`` (read by
          the next step's cascade) and its running total, the recharge and
          baseflow ``rechargeL``/``baseflowL`` (the next step's runoff source
          with ``conserve_baseflow``);
        - geochemistry: the solute concentrations ``gwSolute``, the
          dissolvable pools ``gwSourcePool``, the crust per tracer and its type
          (and per source class and its dominant class with provenance), the
          cumulative budgets.
        """
        out = []
        # composition of the sediment routed in the previous step: the river
        # deposit of the next step's erosion (transport-limited, G > 0) is
        # recorded with it before the routing of that step refreshes it
        if getattr(self, "stratLith", False):
            out += [("fineFrac", "array"), ("depoFineFrac", "array")]
            if getattr(self, "litNb", 1) > 1:
                out.append(("litShare", "array"))
        if getattr(self, "provOn", False):
            out += [("provFrac", "array"), ("depoProvFrac", "array"),
                    ("_lastDepoProvFrac", "array")]
        if getattr(self, "iceOn", False):
            out.append(("iceHL", "vec"))
            if getattr(self, "flexOn", False):
                out.append(("iceFlex", "vec"))
        if getattr(self, "volcLoad", None) is not None:
            out.append(("volcLoad", "array"))
        if getattr(self, "_carbAge", None) is not None:
            out.append(("_carbAge", "array"))
        if getattr(self, "gwOn", False):
            out += [("gwZlast", "array"), ("wtDepth", "array"), ("gwLakeFlux", "array"),
                    ("gwLakeInflow", "scalar"), ("rechargeL", "vec"), ("baseflowL", "vec")]
            if getattr(self, "gwGeochemOn", False):
                out += [("gwSolute", "array"), ("gwSourcePool", "array"),
                        ("gwCrustBySpecies", "array"), ("gwCrustType", "array"),
                        ("gwDissolved", "array"), ("gwPrecip", "array"),
                        ("gwOceanFlux", "array")]
                if getattr(self, "provOn", False):
                    out += [("gwCrustProv", "array"), ("gwCrustSource", "array")]
                if getattr(self, "gwRiverLoad", False):
                    out += [("riverSoluteToOcean", "scalar"),
                            ("riverSoluteToOceanSp", "array"), ("riverSoluteLost", "array"),
                            ("riverSoluteTrapped", "array")]
        return [(n, k) for n, k in out if getattr(self, n, None) is not None]

    def _writeCarriedState(self, f):
        """Write `_carriedState` to the ``restart`` group of an open HDF5 file,
        with the input-mesh index of each local row (``locIDs``) and the rows
        this rank owns (``owned``), so a restart on another number of ranks
        can redistribute the rows."""
        g = f.create_group("restart")
        g.create_dataset("locIDs", data=np.asarray(self.locIDs, dtype=np.int64))
        g.create_dataset("owned", data=(np.asarray(self.inIDs) == 1).astype(np.int8))
        for name, kind in self._carriedState():
            v = getattr(self, name)
            if kind == "vec":
                v = v.getArray().copy()
            g.create_dataset(name, data=np.asarray(v))

    def _readCarriedState(self, hf):
        """Restore `_carriedState` from the ``restart`` group of an output or
        checkpoint (from a file without that group, the state restarts from
        the viewing fields, approximately)."""
        if "restart" not in hf:
            return
        g = hf["restart"]
        if "iceFlex" not in g and "iceHL" in g and getattr(self, "iceFlex", None) is not None:
            self.iceFlex.setArray(np.asarray(g["iceHL"][()], dtype=np.float64))
        for name, kind in self._carriedState():
            if name not in g:
                continue
            data = g[name][()]
            if kind == "vec":
                getattr(self, name).setArray(np.asarray(data, dtype=np.float64))
            elif kind == "scalar":
                setattr(self, name, float(data))
            else:
                cur = getattr(self, name)
                setattr(self, name, np.asarray(data, dtype=np.asarray(cur).dtype).copy())

    def readData(self):
        """
        When a simulation restarts, variables from previous HDF5 output files are read and assigned to the restarting run.

        The following variables are used:

        - surface elevation `elev`.
        - cumulative erosion & deposition values `erodep`.
        - erosion & deposition values `EDrate` for the considered time step.
        - flow accumulation `fillFA` considering pit filling.
        - river sediment load `sedLoad`.
        - flexural isostasy induced tectonics `flexIso`.
        - soil thickness `soilH`.

        .. note::

            If stratigraphy is turned on, the function also reads underlying stratigraphic information.

        """

        with self._openRestart("main") as hf:
            self.hLocal.setArray(np.array(hf["/elev"])[:, 0])
            self.localToGlobal(self.hLocal, self.hGlobal)
            self.cumEDLocal.setArray(np.array(hf["/erodep"])[:, 0])
            self.localToGlobal(self.cumEDLocal, self.cumED)
            self.vSedLocal.setArray(np.array(hf["/sedLoad"])[:, 0])
            self.localToGlobal(self.vSedLocal, self.vSed)
            # Restart-safe restore of the fine sediment load (dual lithology).
            # Older single-fraction outputs have no /sedLoadF; the field is
            # recomputed each step in _getSedFlux anyway, so a missing dataset
            # just leaves the init zeros.
            if self.stratLith and "/sedLoadF" in hf:
                self.vSedFLocal.setArray(np.array(hf["/sedLoadF"])[:, 0])
                self.localToGlobal(self.vSedFLocal, self.vSedF)
            self.EbLocal.setArray(np.array(hf["/EDrate"])[:, 0])
            self.localToGlobal(self.EbLocal, self.Eb)
            self.FAL.setArray(np.array(hf["/FA"])[:, 0])
            self.fillFAL.setArray(np.array(hf["/fillFA"])[:, 0])
            self.localToGlobal(self.FAL, self.FAG)
            self.elems = MPIcomm.gather(len(self.lcells[:, 0]), root=0)
            self.nodes = MPIcomm.gather(len(self.lcoords[:, 0]), root=0)

            if self.iceOn:
                if "/iceH" in hf:
                    self.iceHL.setArray(np.array(hf["/iceH"])[:, 0])
                else:
                    self.iceHL.set(0.)

            if self.flexOn:
                if "/flexIso" in hf:
                    self.localFlex = np.array(hf["/flexIso"])[:, 0]
                else:
                    self.localFlex = np.zeros(self.lpoints)
                if "/hOldFlex" in hf:
                    # load reference of the current flexure interval (checkpoint)
                    self.hOldFlex.setArray(np.array(hf["/hOldFlex"])[:, 0])

            if getattr(self, "gravOn", False):
                # Cumulative gravity-current deposit (older outputs lack it).
                if "/gravDep" in hf:
                    self.gravDep = np.array(hf["/gravDep"], dtype=np.float64)[:, 0]
                else:
                    self.gravDep = np.zeros(self.lpoints)

            # Carbonate and wave state (older outputs lack it: the defaults of
            # a new run are kept).
            if getattr(self, "coastOn", False) and "/coastEro" in hf:
                self.coastEro = np.array(hf["/coastEro"], dtype=np.float64)[:, 0]
            if getattr(self, "karstOn", False) and "/karstDiss" in hf:
                self.karstDiss = np.array(hf["/karstDiss"], dtype=np.float64)[:, 0]
            if getattr(self, "carbOn", False):
                if "/carbSedRate" in hf:
                    self._carbSedRate = np.array(hf["/carbSedRate"], dtype=np.float64)[:, 0]
                if getattr(self, "_turbTransport", False) and "/turbRate" in hf:
                    self._turbRate = np.array(hf["/turbRate"], dtype=np.float64)[:, 0]
            if getattr(self, "pelOn", False) and "/pelCarry" in hf:
                self._pelCarry = np.array(hf["/pelCarry"], dtype=np.float64)

            if self.cptSoil:
                if "/soilH" in hf:
                    self.Lsoil.setArray(np.array(hf["/soilH"])[:, 0])
                else:
                    self.Lsoil.set(0.)
                self.localToGlobal(self.Lsoil, self.Gsoil)

            # Groundwater / duricrust state is model memory (the water table and
            # the crust integrate over My), so restore it like cumED/soilH. A run
            # restarted from an output without these datasets falls back to the
            # dry-start / uncemented init, so the restore stays robust.
            if getattr(self, "gwOn", False):
                if getattr(self, "gwMarineCoupling", False) and "/marineSolute" in hf:
                    self.marineSolute[:] = np.array(hf["/marineSolute"], dtype=np.float64)
                if "/wtable" in hf:
                    self.headL.setArray(np.array(hf["/wtable"])[:, 0])
                    self.localToGlobal(self.headL, self.headG)
                    z = self.hLocal.getArray()
                    # Bounded by the aquifer thickness (see _solveHead).
                    self.wtDepth = np.clip(
                        z - self.headL.getArray(), 0.0,
                        np.maximum(z - self._gwZbed(z), 0.0),
                    )
                if getattr(self, "duriOn", False) and "/duricrust" in hf:
                    self.duriHL.setArray(np.array(hf["/duricrust"])[:, 0])
                    self.localToGlobal(self.duriHL, self.duriHG)
                    # Rebuild the induration / armor multiplier from duriH.
                    self.duriF = self.duriHL.getArray() / float(self.duriMaxThick)
                    self.duriKarmor = 1.0 - self.duriArmorMax * self.duriF

            # the exact carried state (after the fields above, which it refines)
            self._readCarriedState(hf)

        if self.stratNb > 0 and self.stratStep > 0:
            with self._openRestart("strat") as hf:
                # as many layers as the output holds (basement included)
                nL = hf["/stratH"].shape[1]
                self.stratStep = nL - 1
                self.stratZ.fill(0.0)
                self.stratZ[:, :nL] = np.array(hf["/stratZ"])
                self.stratH.fill(0.0)
                self.stratH[:, :nL] = np.array(hf["/stratH"])
                self.phiS.fill(0.0)
                self.phiS[:, :nL] = np.array(hf["/phiS"])
                if "/stratK" in hf and self.stratK is not None:
                    # Restart-safe restore of per-layer K multipliers.
                    # Older outputs without this dataset fall back to the
                    # initialised 1.0 array (no scaling), preserving
                    # behaviour for any pre-existing restart files.
                    self.stratK.fill(1.0)
                    self.stratK[:, :nL] = np.array(hf["/stratK"])
                # Dual-lithology fine-fraction fields. Restarting a dual run
                # from a single-fraction output (no /stratHf dataset) falls
                # back to all-coarse zeros, so the restore stays robust.
                if getattr(self, "stratHL", None) is not None:
                    for l in range(self.litNb):
                        hk, pk = self._litOutKeys(l)
                        for key, arr in ((hk, self.stratHL[l]), (pk, self.phiL[l])):
                            arr.fill(0.0)
                            if "/" + key in hf:
                                arr[:, :nL] = np.array(hf["/" + key])
                # Diagenetic induration archive. Restarting a groundwater run
                # from an output without /stratDuri falls back to uncemented
                # zeros (the readStratLayers init), so the restore stays robust.
                if self.stratDuri is not None and "/stratDuri" in hf:
                    self.stratDuri.fill(0.0)
                    self.stratDuri[:, :nL] = np.array(hf["/stratDuri"])
                # Level-B crust chemistry archive. Falls back to the empty
                # (-1 = no crust) init from readStratLayers when the output
                # predates the field, so the restore stays robust.
                if self.stratCrustType is not None and "/stratCrustType" in hf:
                    self.stratCrustType.fill(-1.0)
                    self.stratCrustType[:, :nL] = np.array(
                        hf["/stratCrustType"]
                    )
                if self.stratCrustSource is not None and "/stratCrustSource" in hf:
                    self.stratCrustSource.fill(-1.0)
                    self.stratCrustSource[:, :nL] = np.array(
                        hf["/stratCrustSource"]
                    )
                # In-model provenance: restore per-layer per-class thickness.
                # Restarting a provenance run from an output without /stratP
                # falls back to the bedrock-seeded stratP (set in
                # readStratLayers), so the restore stays robust.
                if getattr(self, "provOn", False) and "/stratP" in hf:
                    self.stratP.fill(0.0)
                    self.stratP[:, :nL, :] = np.array(hf["/stratP"])

        return

    def _save_DMPlex_XMF(self):
        """
        Saves mesh local information stored in the HDF5 to XmF file. The XMF files are XML schema explaining how to read `gospl` data files.

        The XmF file is written by a single processor (rank 0) and contains each partition HDF5 files in blocks. The variables described for the HDF5 file (function `_outputMesh` above) are all accessible from this file.
        """

        xmf_file = self.outputDir + "/xmf/" + self.file + str(self.step) + ".xmf"

        f = open(xmf_file, "w")

        # Header for xml file
        f.write('<?xml version="1.0" encoding="UTF-8"?>\n')
        f.write('<!DOCTYPE Xdmf SYSTEM "Xdmf.dtd">\n')
        f.write('<Xdmf Version="2.0" xmlns:xi="http://www.w3.org/2001/XInclude">\n')
        f.write(" <Domain>\n")
        f.write('    <Grid GridType="Collection" CollectionType="Spatial">\n')
        f.write('      <Time Type="Single" Value="%0.02f"/>\n' % self.saveTime)

        for p in range(MPIsize):
            pfile = (
                "h5/" + str(self.file) + "." + str(self.step) + ".p" + str(p) + ".h5"
            )
            tfile = "h5/topology.p" + str(p) + ".h5"
            f.write('      <Grid Name="Block.%s">\n' % (str(p)))
            f.write(
                '         <Topology Type="Triangle" NumberOfElements="%d" BaseOffset="1">\n'
                % self.elems[p]
            )
            f.write('          <DataItem Format="HDF" DataType="Int" ')
            f.write('Dimensions="%d 3">%s:/cells</DataItem>\n' % (self.elems[p], tfile))
            f.write("         </Topology>\n")

            f.write('         <Geometry Type="XYZ">\n')
            f.write(
                '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
            )
            f.write(
                'Dimensions="%d 3">%s:/coords</DataItem>\n' % (self.nodes[p], tfile)
            )
            f.write("         </Geometry>\n")

            f.write('         <Attribute Type="Scalar" Center="Node" Name="Z">\n')
            f.write(
                '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
            )
            f.write('Dimensions="%d 1">%s:/elev</DataItem>\n' % (self.nodes[p], pfile))
            f.write("         </Attribute>\n")

            f.write('         <Attribute Type="Scalar" Center="Node" Name="ED">\n')
            f.write(
                '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
            )
            f.write(
                'Dimensions="%d 1">%s:/erodep</DataItem>\n' % (self.nodes[p], pfile)
            )
            f.write("         </Attribute>\n")
            if not self.fast:
                f.write(
                    '         <Attribute Type="Scalar" Center="Node" Name="waterFill">\n'
                )
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/waterFill</DataItem>\n'
                    % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")

            f.write('         <Attribute Type="Scalar" Center="Node" Name="EDrate">\n')
            f.write(
                '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
            )
            f.write(
                'Dimensions="%d 1">%s:/EDrate</DataItem>\n' % (self.nodes[p], pfile)
            )
            f.write("         </Attribute>\n")

            f.write('         <Attribute Type="Scalar" Center="Node" Name="FA">\n')
            f.write(
                '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
            )
            f.write(
                'Dimensions="%d 1">%s:/FA</DataItem>\n' % (self.nodes[p], pfile)
            )
            f.write("         </Attribute>\n")

            f.write('         <Attribute Type="Scalar" Center="Node" Name="fillFA">\n')
            f.write(
                '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
            )
            f.write(
                'Dimensions="%d 1">%s:/fillFA</DataItem>\n' % (self.nodes[p], pfile)
            )
            f.write("         </Attribute>\n")

            if self.iceOn:
                f.write('         <Attribute Type="Scalar" Center="Node" Name="iceUb">\n')
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/iceUb</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")

                f.write('         <Attribute Type="Scalar" Center="Node" Name="iceH">\n')
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/iceH</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")

                f.write('         <Attribute Type="Scalar" Center="Node" Name="iceMelt">\n')
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/iceMelt</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")

                f.write('         <Attribute Type="Scalar" Center="Node" Name="iceAbr">\n')
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/iceAbr</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")

                f.write('         <Attribute Type="Scalar" Center="Node" Name="iceFA">\n')
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/iceFA</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")

            if self.flexOn:
                f.write('         <Attribute Type="Scalar" Center="Node" Name="flexIso">\n')
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/flexIso</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")

            if getattr(self, "coastOn", False) and getattr(self, "coastEro", None) is not None:
                f.write('         <Attribute Type="Scalar" Center="Node" Name="coastEro">\n')
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/coastEro</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")
            if getattr(self, "karstOn", False) and getattr(self, "karstDiss", None) is not None:
                f.write('         <Attribute Type="Scalar" Center="Node" Name="karstDiss">\n')
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/karstDiss</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")
            if getattr(self, "_tempExt", None) is not None:
                f.write('         <Attribute Type="Scalar" Center="Node" Name="temperature">\n')
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/temperature</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")

            if getattr(self, "waveOn", False) and getattr(self, "waveE", None) is not None:
                f.write('         <Attribute Type="Scalar" Center="Node" Name="waveE">\n')
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/waveE</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")

            if getattr(self, "sstOn", False) and getattr(self, "_sstMaps", None) is not None:
                f.write('         <Attribute Type="Scalar" Center="Node" Name="sst">\n')
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/sst</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")

            if getattr(self, "pelOn", False):
                f.write('         <Attribute Type="Scalar" Center="Node" Name="pelDep">\n')
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/pelDep</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")

            if getattr(self, "carbOn", False):
                f.write('         <Attribute Type="Scalar" Center="Node" Name="carbProd">\n')
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/carbProd</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")

            if getattr(self, "gravOn", False):
                f.write('         <Attribute Type="Scalar" Center="Node" Name="gravDep">\n')
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/gravDep</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")

            if self.cptSoil:
                f.write('         <Attribute Type="Scalar" Center="Node" Name="soilH">\n')
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/soilH</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")

            if getattr(self, "gwOn", False):
                _gwnames = ["recharge", "wtable", "wtdepth"]
                if getattr(self, "gwConserveBaseflow", False):
                    _gwnames += ["baseflow"]
                if getattr(self, "duriOn", False):
                    _gwnames += ["duricrust", "induration", "Karmor"]
                if getattr(self, "gwGeochemOn", False):
                    _gwnames += ["solute", "soluteflux"]
                    if self.gwNspecies > 1:
                        _gwnames += ["crust_type"]
                    if getattr(self, "provOn", False):
                        _gwnames += ["crust_source"]
                    if getattr(self, "gwRiverLoad", False):
                        _gwnames += ["riverSolute"]
                        if getattr(self, "gwMarineCoupling", False):
                            _gwnames += ["marineSoluteInput"]
                    if self.gwNspecies > 1:
                        # Per-species fields (must match the HDF5 datasets above).
                        river = getattr(self, "gwRiverLoad", False)
                        for k in range(self.gwNspecies):
                            nm = str(self.gwGeoName[k]).replace(" ", "_")
                            _gwnames += [
                                "solute_%s" % nm,
                                "crust_%s" % nm,
                                "soluteflux_%s" % nm,
                            ]
                            if river:
                                _gwnames += ["riverSolute_%s" % nm]
                for _gwname in _gwnames:
                    f.write(
                        '         <Attribute Type="Scalar" Center="Node" Name="%s">\n'
                        % _gwname
                    )
                    f.write(
                        '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                    )
                    f.write(
                        'Dimensions="%d 1">%s:/%s</DataItem>\n'
                        % (self.nodes[p], pfile, _gwname)
                    )
                    f.write("         </Attribute>\n")

            f.write('         <Attribute Type="Scalar" Center="Node" Name="SL">\n')
            f.write(
                '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
            )
            f.write(
                'Dimensions="%d 1">%s:/sedLoad</DataItem>\n' % (self.nodes[p], pfile)
            )
            f.write("         </Attribute>\n")

            if self.stratLith:
                f.write(
                    '         <Attribute Type="Scalar" Center="Node" Name="SLf">\n'
                )
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/sedLoadF</DataItem>\n'
                    % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")

                f.write(
                    '         <Attribute Type="Scalar" Center="Node" Name="surfFineFrac">\n'
                )
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/surfFineFrac</DataItem>\n'
                    % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")

            if self.upsub is not None:
                f.write(
                    '         <Attribute Type="Scalar" Center="Node" Name="vTec">\n'
                )
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/uplift</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")
            if self.rainVal is not None:
                f.write(
                    '         <Attribute Type="Scalar" Center="Node" Name="Rain">\n'
                )
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/rain</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")
            if self.evapdata is not None and self.evapVal is not None:
                f.write(
                    '         <Attribute Type="Scalar" Center="Node" Name="Evap">\n'
                )
                f.write(
                    '          <DataItem Format="HDF" NumberType="Float" Precision="4" '
                )
                f.write(
                    'Dimensions="%d 1">%s:/evap</DataItem>\n' % (self.nodes[p], pfile)
                )
                f.write("         </Attribute>\n")

            f.write('         <Attribute Type="Scalar" Center="Node" Name="sea">\n')
            f.write(
                '          <DataItem ItemType="Function" Function="$0 * 0.00000000000000001 + %f" Dimensions="%d 1">\n'
                % (self.sealevel, self.nodes[p])
            )
            f.write(
                '           <DataItem Format="HDF" NumberType="Float" Precision="4" '
            )
            f.write(
                'Dimensions="%d 1">%s:/erodep</DataItem>\n' % (self.nodes[p], pfile)
            )
            f.write("          </DataItem>\n")
            f.write("         </Attribute>\n")

            f.write("      </Grid>\n")

        f.write("    </Grid>\n")
        f.write(" </Domain>\n")
        f.write("</Xdmf>\n")
        f.close()

        # The fields a restart reads back are stored in double precision
        # (_RESTART_F64): declare them so, the others stay single precision.
        with open(xmf_file) as fx:
            txt = fx.read()
        txt = _F64_XMF.sub(r'Precision="8" \1', txt)
        with open(xmf_file, "w") as fx:
            fx.write(txt)

        return

    def _save_XDMF(self):
        """
        This function writes the XDmF file which is calling the XmF files above. The XDmF file represents the *time series* of the model outputs and can be directly loaded and visualised with `Paraview <https://www.paraview.org/download/>`_.

        .. note::

            For a brief overview of the approach used to record `gospl` outputs, user can read this `visit documentation <https://www.visitusers.org/index.php?title=Using_XDMF_to_read_HDF5>`_
        """

        xdmf_file = self.outputDir + "/" + self.file + ".xdmf"
        with open(xdmf_file, "w") as f:
            f.write('<?xml version="1.0" encoding="UTF-8"?>\n')
            f.write('<!DOCTYPE Xdmf SYSTEM "Xdmf.dtd">\n')
            f.write('<Xdmf Version="2.0" xmlns:xi="http://www.w3.org/2001/XInclude">\n')
            f.write(" <Domain>\n")
            f.write('    <Grid GridType="Collection" CollectionType="Temporal">\n')

            for s in range(self.step + 1):
                xmf_file = "xmf/" + self.file + str(s) + ".xmf"
                f.write(
                    '      <xi:include href="%s" xpointer="xpointer(//Xdmf/Domain/Grid)"/>\n'
                    % xmf_file
                )

            f.write("    </Grid>\n")
            f.write(" </Domain>\n")
            f.write("</Xdmf>\n")

        return


class _RemapRestart(object):
    """
    Read-only view of restart files written on another number of ranks, with
    the interface `WriteMesh.readData` uses of an ``h5py.File`` (``in``,
    ``[name]``, the ``restart`` group): a per-node dataset (first dimension
    the old rank's number of local rows) comes back as this rank's local
    array, each node from the old rank that owned it (``restart/locIDs`` and
    ``restart/owned`` of each file); per-rank partial sums are summed over
    the old ranks on the new rank 0 (zero elsewhere); other values are taken
    from the old rank 0. Each rank reads every old file, one dataset at a
    time, and keeps its own rows only.
    """

    def __init__(self, paths, maps, lpoints, sums, prefix=""):
        self.paths, self.maps, self.lpoints = paths, maps, lpoints
        self.sums, self.prefix = sums, prefix

    @staticmethod
    def build(paths, myids):
        """Per old file: (rows to take, local positions, old row count)."""
        myids = np.asarray(myids, dtype=np.int64)
        order = np.argsort(myids, kind="stable")
        srt = myids[order]
        maps, covered = [], np.zeros(len(myids), dtype=bool)
        for p in paths:
            if not os.path.exists(p):
                raise ValueError("Restart file is missing... (%s)" % p)
            with h5py.File(p, "r") as f:
                if "restart" not in f or "locIDs" not in f["restart"]:
                    raise ValueError(
                        "%s has no restart/locIDs (written before 2026-12): restart it on "
                        "the number of ranks that wrote it" % p)
                ids = f["restart/locIDs"][()]
                own = f["restart/owned"][()].astype(bool)
            rows = np.where(own)[0]
            idx = np.searchsorted(srt, ids[rows])
            ok = idx < len(srt)
            ok[ok] = srt[idx[ok]] == ids[rows][ok]
            pos = order[idx[ok]]
            covered[pos] = True
            maps.append((rows[ok], pos, len(ids)))
        if not covered.all():
            raise ValueError("restart files do not cover %d of this rank's nodes"
                             % int((~covered).sum()))
        return maps

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def _key(self, key):
        return self.prefix + key.lstrip("/")

    def __contains__(self, key):
        with h5py.File(self.paths[0], "r") as f:
            return self._key(key) in f

    def __getitem__(self, key):
        k = self._key(key)
        with h5py.File(self.paths[0], "r") as f:
            if isinstance(f[k], h5py.Group):
                return _RemapRestart(self.paths, self.maps, self.lpoints, self.sums,
                                     prefix=k + "/")
            first = f[k][()]
        name = k.split("/")[-1]
        nold0 = self.maps[0][2]
        if np.ndim(first) >= 1 and np.shape(first)[0] == nold0:
            out = None
            for p, (rows, pos, nold) in zip(self.paths, self.maps):
                with h5py.File(p, "r") as f:
                    data = f[k][()]
                if out is None:
                    out = np.zeros((self.lpoints,) + data.shape[1:], dtype=data.dtype)
                if len(rows):
                    out[pos] = data[rows]
            return out
        if name in self.sums:
            tot = np.zeros_like(np.asarray(first, dtype=np.float64))
            for p in self.paths:
                with h5py.File(p, "r") as f:
                    tot = tot + np.asarray(f[k][()], dtype=np.float64)
            return tot if MPIrank == 0 else np.zeros_like(tot)
        return np.asarray(first)
