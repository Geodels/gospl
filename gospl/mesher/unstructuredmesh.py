import os
os.environ["VTK_USE_VISKORES"] = "0"
import gc
import sys
import vtk
vtk.vtkObject.GlobalWarningDisplayOff()

import warnings
import petsc4py
from gospl.tools.petscgc import safe_garbage_cleanup
import numpy as np
import pandas as pd

from mpi4py import MPI

from gospl import COMM, PCOMM
from time import process_time

from vtk.util import numpy_support  # type: ignore

from gospl.tools.constants import MISSING_DATA_SENTINEL, MESH_AREA_REL_MIN

if "READTHEDOCS" not in os.environ:
    from gospl._fortran import globalngbhs
    from gospl._fortran import freeglobalngbhs
    from gospl._fortran import definetin
    from gospl._fortran import setcurvedmesh
    from gospl._fortran import updatearea

MPIrank = PCOMM.Get_rank()
MPIsize = PCOMM.Get_size()
MPIcomm = COMM


class UnstMesh(object):
    """
    This class defines the 2D or spherical mesh characteristics and builds a PETSc DMPlex that encapsulates this unstructured mesh, with interfaces for both topology and geometry. The PETSc DMPlex is used for parallel redistribution and for load balancing.

    .. note::

        goSPL is built around a **Finite-Volume** method (FVM) for representing and evaluating  partial differential equations. It requires the definition of several mesh variables such as:

            - the number of neighbours surrounding every node,
            - the cell area defined using Voronoi area,
            - the length of the edge connecting every nodes, and
            - the length of the Voronoi faces shared by each node with his neighbours.

    In addition to mesh defintions, the class declares several functions related to forcing conditions (*e.g.* paleo-precipitation maps, tectonic (vertical and horizontal) displacements, stratigraphic layers...). These functions are defined within the `UnstMesh` class as they rely heavily on the mesh structure.

    .. important::

        The grid (2D or spherical) requires locally-orthogonal Voronoi/Delaunay staggering, or an unstructured C-grid type numerical formulation as described in `Engwirda 2017 <https://arxiv.org/pdf/1611.08996>`_

    Finally a function to clean all PETSc variables is defined and called at the end of a simulation.
    """

    def __init__(self):
        """
        The initialisation of `UnstMesh` class calls the private function **_buildMesh**.
        """

        self.upsub = None
        self.rainVal = None
        self.evapVal = None
        self.evapLoss = 0.0
        # Evaporation mode: False (default) = source-side channel evap (local
        # runoff only); True = "losing stream" (evaporation debited from the
        # ACCUMULATED discharge as it flows, so a river can dry out downstream).
        # Set from any climate event's `evap_stream: True` by the parser,
        # which runs before this mixin: only default it here (resetting it
        # made the YAML key a no-op until 2026-12-04).
        if not hasattr(self, "evapStream"):
            self.evapStream = False
        self.sedfacVal = None
        self.memclear = False
        self.southPts = None

        # Cached Gatherv metadata (per-rank owned counts/displacements and the
        # assembled owned global ids on rank 0) for `_gatherGlobalOnRoot`; the
        # partition is fixed for the run so it is computed once on first use.
        self._rootGather = None
        self._rootScatter = None

        # Define the mesh variables and build PETSc DMPLEX.
        self._buildMesh()

        return

    @property
    def mCoords(self):
        """
        Coordinates of the whole input mesh (``mpoints`` x 3), loaded from
        the mesh file on first use and cached on the rank that asked.

        Only the global-flexure DH grid (rank 0) and the plate-advection
        interpolation (`tectonics._readAdvectionData`, every rank) need the
        whole mesh; everything else works on the local partition. Loading on
        demand keeps those ~24 B per mesh node off every rank of a run that
        uses neither.
        """
        if getattr(self, "_mCoords", None) is None:
            with np.load(self.meshFile) as data:
                self._mCoords = data[self.infoCoords]
        return self._mCoords

    @mCoords.setter
    def mCoords(self, value):
        self._mCoords = value

    def _meshfrom_cell_list(self, dim, cells, coords):
        """
        Creates a DMPlex from a list of cells and coordinates.

        .. note::

            PETSc DMPlex requires to be initialised on one processor before load balancing.

        :arg dim: topological dimension of the mesh
        :arg cells: vertices of each cell
        :arg coords: coordinates of each vertex
        """

        if MPIrank == 0:
            cells = np.asarray(cells, dtype=np.int32)
            coords = np.asarray(coords, dtype=np.float64)
            MPIcomm.bcast(cells.shape, root=0)
            MPIcomm.bcast(coords.shape, root=0)
            # Provide the actual data on rank 0.
            self.dm = petsc4py.PETSc.DMPlex().createFromCellList(
                dim, cells, coords, comm=PCOMM
            )
            del cells, coords
        else:
            cell_shape = list(MPIcomm.bcast(None, root=0))
            coord_shape = list(MPIcomm.bcast(None, root=0))
            cell_shape[0] = 0
            coord_shape[0] = 0
            self.dm = petsc4py.PETSc.DMPlex().createFromCellList(
                dim,
                np.zeros(cell_shape, dtype=np.int32),
                np.zeros(coord_shape, dtype=np.float64),
                comm=PCOMM,
            )

        return

    def _meshStructure(self):
        """
        Defines the mesh structure and the associated voronoi parameters used in the Finite Volume method.

        .. important::
            The mesh structure is built locally on a single partition of the global mesh.

        Once the voronoi definitions have been obtained a call to the fortran subroutine `definetin` is performed to order each node and the dual mesh components, it records:

        - all cells surrounding a given vertice,
        - all edges connected to a given vertice,
        - the triangulation edge lengths,
        - the voronoi edge lengths.
        """

        # Create mesh structure and voronoi parameters used for
        # Centroidal Voronoi Tessellation and Spherical Centroidal Voronoi
        # Tessellation
        t0 = process_time()
        Tmesh = self.initVoronoi(self.lcoords, self.lcells)
        larea = np.abs(self.control_volumes)
        cvNaN = np.isnan(larea)
        larea[cvNaN] = 1.0

        # Voronoi and simplices declaration
        self.create_edges()
        cc = self.cell_circumcenters
        if not self.flatModel:
            # Ensure voronoi points are properly set on the sphere
            radius = np.linalg.norm(self.lcoords[0])
            cc = cc * (radius / np.linalg.norm(cc, axis=1)).reshape((len(cc), 1))

        edges_nodes = self.edges["nodes"]
        cells_nodes = self.cells["nodes"]
        cells_edges = self.cells["edges"]

        # Select the FV geometry / advection-velocity branch from a GLOBALLY
        # consistent flag (sphere -> curved/spherical; flat plane OR cylinder ->
        # euclidean — a cylinder is intrinsically flat). This replaces the
        # Fortran's legacy per-rank inference from a single node's z-coordinate,
        # which is partition-dependent and broke cyclic runs at MPIsize>1.
        # `flatModel` is already set (see `_buildMesh`) and is partition-invariant.
        setcurvedmesh(0 if self.flatModel else 1)

        # Finite volume discretisation
        self.FVmesh_ngbID, self.larea = definetin(
            self.lcoords,
            cells_nodes,
            cells_edges,
            edges_nodes,
            cc.T,
        )
        # cells whose finite-volume area is not defined (checked once the
        # areas are final, `_checkMeshAreas`)
        self._areaNaN = np.isnan(self.larea)
        self.larea[self._areaNaN] = 1.0
        issues = np.zeros(1)
        issues[0] = np.max(np.abs(larea - self.larea))
        COMM.Allreduce(MPI.IN_PLACE, issues, op=MPI.MAX)
        if MPIrank == 0 and issues[0] > 1.e2 and self.flatModel:
            print(
                "\n--------------\n"
                "Warning:\n"
                "Some issues have been encountered in the Finite Volume declaration.\n"
                "This is likely due to your initial grid discretisation. Use some of\n"
                "the meshing approaches proposed in the pre-processing workflow.\n"
                "Your grid needs to be a Delaunay with optimal voronoi (C-grid).\n"
                "--------------\n",
                flush=True
            )
        if issues[0] > 1.e2 and self.flatModel:
            self.larea = larea.copy()
            self._areaNaN = cvNaN
            updatearea(larea)

        self.maxarea = np.zeros(1, dtype=np.float64)
        self.maxarea[0] = self.larea.max()
        COMM.Allreduce(MPI.IN_PLACE, self.maxarea, op=MPI.MAX)

        del Tmesh, edges_nodes, cells_nodes, cells_edges, cc, larea
        # The Voronoi intermediates are only needed above (definetin has
        # copied what it needs into the Fortran tables).
        self.releaseVoronoi()
        gc.collect()

        if MPIrank == 0 and self.verbose:
            print(
                "FV discretisation (%0.02f seconds)" % (process_time() - t0), flush=True
            )

        return

    def _generateVTKmesh(self, points, cells):
        """
        A global VTK mesh is generated to compute the distance between mesh vertices and coastlines position.

        .. note::
            The distance to the coastline for every marine vertices is used to define a maximum shelf slope during deposition.

            The coastline contours are efficiently obtained from VTK contouring function.
        """

        self.vtkMesh = vtk.vtkUnstructuredGrid()

        # Define mesh vertices
        vtk_points = vtk.vtkPoints()
        vtk_array = numpy_support.numpy_to_vtk(points, deep=True)
        vtk_points.SetData(vtk_array)
        self.vtkMesh.SetPoints(vtk_points)

        # Define mesh cells
        cell_types = []
        cell_offsets = []
        cell_connectivity = []
        len_array = 0
        numcells, num_local_nodes = cells.shape
        cell_types.append(np.empty(numcells, dtype=np.ubyte))
        cell_types[-1].fill(vtk.VTK_TRIANGLE)
        cell_offsets.append(
            np.arange(
                len_array,
                len_array + numcells * (num_local_nodes + 1),
                num_local_nodes + 1,
                dtype=np.int64,
            )
        )
        cell_connectivity.append(
            np.c_[
                num_local_nodes * np.ones(numcells, dtype=cells.dtype), cells
            ].flatten()
        )
        len_array += len(cell_connectivity[-1])
        cell_types = np.concatenate(cell_types)
        cell_offsets = np.concatenate(cell_offsets)
        cell_connectivity = np.concatenate(cell_connectivity)

        # Connectivity
        connectivity = numpy_support.numpy_to_vtkIdTypeArray(
            cell_connectivity.astype(np.int64), deep=1
        )
        cell_array = vtk.vtkCellArray()
        cell_array.SetCells(len(cell_types), connectivity)

        self.vtkMesh.SetCells(
            numpy_support.numpy_to_vtk(
                cell_types, deep=1, array_type=vtk.vtkUnsignedCharArray().GetDataType()
            ),
            numpy_support.numpy_to_vtk(
                cell_offsets, deep=1, array_type=vtk.vtkIdTypeArray().GetDataType()
            ),
            cell_array,
        )

        # Cleaning function parameters here...
        del vtk_points, vtk_array, connectivity, numcells, num_local_nodes
        del cell_array, cell_connectivity, cell_offsets, cell_types
        gc.collect()

        return

    def _buildMesh(self):
        """
        This function is at the core of the `UnstMesh` class. It encapsulates both mesh construction (triangulation and voronoi representation for the Finite Volume discretisation), PETSc DMPlex distribution and several PETSc vectors allocation.

        The function relies on several private functions from the class:

        - _generateVTKmesh
        - _meshfrom_cell_list
        - _meshStructure
        - _readErosionDeposition
        - readStratLayers

        .. note::

            It is worth mentionning that partitioning and field distribution from global to local PETSc DMPlex takes a lot of time for large mesh.
        """

        # Read mesh attributes from file. Only rank 0 reads the input mesh: it
        # builds the serial DMPlex and the global neighbour table, and every
        # other rank receives its own vertices' input ids and elevations
        # through the DMPlex distribution below. (Until 2026-11 every rank
        # loaded the whole file, kept an int64 copy of the cells and built a
        # whole-mesh KDTree to recover `locIDs`: ~100 B per MESH node on every
        # rank, which dominated per-rank memory at high rank counts.)
        t0 = process_time()
        self._mCoords = None
        mCoords = gZ = mCells = None
        npts = 0
        if MPIrank == 0:
            loadData = np.load(self.meshFile)
            mCoords = loadData[self.infoCoords]
            gZ = loadData[self.infoElev]
            mCells = loadData[self.infoCells]
            npts = len(mCoords)
            del loadData
        self.mpoints = COMM.bcast(npts, root=0)

        # Global mesh vertex neighbours on rank 0, for the degree check below;
        # the table is freed right after it (`freeglobalngbhs`: 13 integers per
        # mesh node, ~1.2 GB on a 23.7M-node mesh) and rebuilt only by the
        # serial marine fill fallback (`SEAMesh._epsfillParallel` with
        # GOSPL_MARINE_FILL=serial). `nover` is the number of vertices whose degree exceeds the 12
        # slots the Fortran table provides: their extra connections are dropped,
        # which silently breaks the marine routing surface, so treat it as a
        # fatal input-mesh error. The count is bcast (collective on every rank)
        # so every rank raises the same error instead of rank 0 raising alone.
        nover = 0
        if MPIrank == 0:
            nover = globalngbhs(self.mpoints, mCells.astype(int))
            freeglobalngbhs()
        self._globalNgbBuilt = False
        nover = COMM.bcast(nover, root=0)
        if nover > 0:
            raise ValueError(
                "Input mesh '%s' has %d vertices with more than 12 neighbours. "
                "goSPL's finite-volume neighbour tables are fixed at 12 slots "
                "per vertex, so those connections cannot be stored; "
                "re-generate the mesh with a lower maximum vertex degree."
                % (self.meshFile, nover)
            )
        self.vtkMesh = None
        self.flatModel = False
        # Cyclic (periodic) boundary support: cyclicBC is True when at least one
        # edge pair is periodic (the input mesh is then a cylinder); cyclicPts
        # holds the seam node ids so horizontal advection can keep them interior.
        self.cyclicBC = False
        self.cyclicPts = None
        if MPIrank == 0 and self.verbose:
            print(
                "Reading mesh information (%0.02f seconds)" % (process_time() - t0),
                flush=True,
            )

        # Create DMPlex (serial on rank 0; the other ranks pass nothing)
        t0 = process_time()
        self._meshfrom_cell_list(2, mCells, mCoords)
        del mCells, mCoords
        gc.collect()
        if MPIrank == 0 and self.verbose:
            print("Create DMPlex (%0.02f seconds)" % (process_time() - t0), flush=True)

        # Define one degree of freedom on the nodes
        t0 = process_time()
        self.dm.setNumFields(1)
        origSect = self.dm.createSection(1, [1, 0, 0])
        origSect.setFieldName(0, "points")
        origSect.setUp()
        self.dm.setDefaultSection(origSect)
        # Two vertex fields carried through the distribution: the input-mesh
        # index and the input elevation. On the serial DMPlex (rank 0 only)
        # vertex k of the section IS input vertex k (createFromCellList keeps
        # the input order), so after distribution each rank holds, for every
        # local vertex (owned + overlap), its exact input-mesh id: this is
        # `locIDs`, previously recovered by a nearest-neighbour KDTree query
        # on the whole mesh. Ids are float64-exact below 2**53.
        origVec = self.dm.createGlobalVector()
        zVec = origVec.duplicate()
        if MPIrank == 0:
            origVec.setArray(np.arange(self.mpoints, dtype=np.float64))
            zVec.setArray(gZ)
        gZ = None
        if MPIrank == 0 and self.verbose:
            print(
                "Define one DoF on the nodes (%0.02f seconds)" % (process_time() - t0),
                flush=True,
            )

        # Distribute to other processors if any
        t0 = process_time()
        if MPIsize > 1:
            partitioner = self.dm.getPartitioner()
            partitioner.setType(partitioner.Type.PARMETIS)
            partitioner.setFromOptions()
            sf = self.dm.distribute(overlap=self.overlap)
            newSect, newVec = self.dm.distributeField(sf, origSect, origVec)
            zSect, newZ = self.dm.distributeField(sf, origSect, zVec)
            self.dm.setDefaultSection(newSect)
            lids = newVec.getArray().copy()
            lz = newZ.getArray().copy()
            newSect.destroy()
            newVec.destroy()
            zSect.destroy()
            newZ.destroy()
            sf.destroy()
        else:
            lids = origVec.getArray().copy()
            lz = zVec.getArray().copy()
        MPIcomm.Barrier()
        origVec.destroy()
        zVec.destroy()
        origSect.destroy()
        if MPIrank == 0 and self.verbose:
            print(
                "Distribute DMPlex (%0.02f seconds)" % (process_time() - t0), flush=True
            )

        # Define local vertex & cells
        t0 = process_time()
        self.gcoords = self.dm.getCoordinates().array.reshape(-1, 3)
        self.lcoords = self.dm.getCoordinatesLocal().array.reshape(-1, 3)
        self.gpoints = self.gcoords.shape[0]
        self.lpoints = self.lcoords.shape[0]

        cStart, cEnd = self.dm.getHeightStratum(0)
        nlocal_cells = cEnd - cStart
        self.lcells = np.zeros((nlocal_cells, 3), dtype=petsc4py.PETSc.IntType)

        # For an uninterpolated 2D DMPlex, `getCone(c)` is the same 3
        # vertices as `getTransitiveClosure(c)[0][-3:]` and is ~5x cheaper
        # per call (no closure expansion). We probe the first cell to
        # confirm both calls agree (same values in the same order, which
        # preserves cell orientation downstream); if they don't, fall
        # back to the original closure walk.
        use_cone = False
        if nlocal_cells > 0:
            closure0 = self.dm.getTransitiveClosure(cStart)[0][-3:]
            cone0 = self.dm.getCone(cStart)
            if len(cone0) == 3 and np.array_equal(cone0, closure0):
                use_cone = True

        if use_cone:
            for c in range(cStart, cEnd):
                self.lcells[c - cStart, :] = self.dm.getCone(c) - cEnd
        else:
            point_closure = None
            for c in range(cStart, cEnd):
                point_closure = self.dm.getTransitiveClosure(c)[0]
                self.lcells[c - cStart, :] = point_closure[-3:] - cEnd
            if point_closure is not None:
                del point_closure
        gc.collect()
        if MPIrank == 0 and self.verbose:
            print(
                "Defining local DMPlex (%0.02f seconds)" % (process_time() - t0),
                flush=True,
            )

        # Build local VTK mesh
        if self.clinSlp > 0.0:
            t0 = process_time()
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore")
                self._generateVTKmesh(self.lcoords, self.lcells)
            if MPIrank == 0 and self.verbose:
                print(
                    "Generate VTK mesh (%0.02f seconds)" % (process_time() - t0),
                    flush=True,
                )

        # From mesh values to local and global ones...
        t0 = process_time()
        # Input-mesh id of every local vertex, delivered by the distribution
        # above (one value per vertex, in local vertex order = lcoords order).
        if lids.shape[0] != self.lpoints:
            raise RuntimeError(
                "Distributed vertex-id field has %d entries for %d local "
                "vertices" % (lids.shape[0], self.lpoints)
            )
        self.locIDs = lids.astype(np.int64)
        lz = lz.reshape(-1)

        # Local/Global mapping
        self.lgmap_row = self.dm.getLGMap()
        l2g = self.lgmap_row.indices.copy()
        offproc = l2g < 0
        l2g[offproc] = -(l2g[offproc] + 1)
        self.lgmap_col = petsc4py.PETSc.LGMap().create(
            l2g, comm=PCOMM
        )
        # Per-local-node PARTITION-INVARIANT id used by `mfdreceivers` /
        # `mfdrcvrs` (and the flat-router) to break exact ties deterministically
        # — without it, quicksort picks a different receiver on different
        # partitions for the same node and cascades into rank-count-dependent
        # drainage. It MUST be the same physical-node id under ANY decomposition.
        # The PETSc DMPlex global id (`l2g`) is consistent across ranks WITHIN a
        # run, but PETSc RENUMBERS it per partition, so it is NOT invariant
        # across rank counts (this caused partition-dependent flow at np>1). The
        # input-mesh index (`locIDs`, delivered by the distribution) IS
        # invariant — use it.
        # int32 because f2py declares the Fortran arg as default integer.
        self.gid = self.locIDs.astype(np.int32)

        # Vertex part of an unique partition
        vIS = self.dm.getVertexNumbering()
        self.inIDs = np.zeros(self.lpoints, dtype=int)
        self.inIDs[vIS.indices >= 0] = 1
        # glIDs are the indices part of a local partition which are not ghosts
        self.glIDs = np.where(self.inIDs == 1)[0]
        # ghostIDs are the shadow nodes indices on each partition
        self.ghostIDs = np.where(self.inIDs == 0)[0]
        # Input-mesh ids of the GLOBAL-vector entries: PETSc's global vector
        # holds the owned vertices in local order, so they are the owned
        # local ids (gcoords == lcoords[glIDs]). Checked, collectively, since
        # every global-vector write below relies on it.
        self.glbIDs = self.locIDs[self.glIDs]
        ok = (self.gcoords.shape[0] == self.glIDs.shape[0]
              and np.array_equal(self.gcoords, self.lcoords[self.glIDs]))
        if not COMM.allreduce(ok, op=MPI.LAND):
            raise RuntimeError(
                "Global vertex order does not match the owned local vertices; "
                "cannot map the input mesh onto the distributed DMPlex."
            )

        # Local mesh boundary points in 2D model
        localBound = self._get_boundary()
        idLocal = np.where(vIS.indices >= 0)[0]
        self.idBorders = np.where(np.isin(idLocal, localBound))[0]
        # outletIDs: the boundary nodes that drain the domain (open / fixed
        # edges). Wall ('w') edges are excluded below so their nodes behave as
        # interior (no-flux, sediment-containing). Defaults to all borders;
        # narrowed inside the flat-model block when any edge is a wall. The
        # routing/pit-filling code uses outletIDs (not idBorders) for the
        # boundary drain/discard treatment.
        self.outletIDs = self.idBorders
        # Boundary nodes pinned/reset by horizontal advection: the real domain
        # edges, but never a cyclic seam (it must advect across freely). Equals
        # idBorders unless an edge pair is cyclic.
        self.advectBorders = self.idBorders
        nib = np.zeros(1, dtype=np.int64)
        nib[0] = len(self.idBorders)
        COMM.Allreduce(MPI.IN_PLACE, nib, op=MPI.MAX)
        if nib[0] > 0:
            self.flatModel = True
            # boundCond chars (normalised in the parser) -> edge flag:
            #   'o' open  -> 0 : non-rising free-outflow base-level outlet. Each
            #                    step its nodes are reset to min(current,
            #                    min(interior neighbours)) (`_drainOpenEdges`):
            #                    the edge follows incision/subsidence DOWN but is
            #                    never raised by an aggrading interior, so it
            #                    keeps base-level control and always drains;
            #   'f' fixed -> 1 : fixed base-level outlet held at natural
            #                    elevation (drains — the historic behaviour);
            #   'c' cyclic-> 2 : periodic (wrap provided by the cylinder mesh);
            #   'w' wall  -> 3 : true no-flux wall — its edge nodes are EXCLUDED
            #                    from `outletIDs` below so they behave as interior
            #                    nodes (sediment is contained, not drained).
            # Only 'o' is reset in `applyForces` (via `_drainOpenEdges`).
            # Edge order is [North, East, South, West] (N=ymax, E=xmax, S=ymin,
            # W=xmin).
            _bc = {'o': 0, 'f': 1, 'c': 2, 'w': 3}
            self.north = _bc[self.boundCond[0]]
            self.east = _bc[self.boundCond[1]]
            self.south = _bc[self.boundCond[2]]
            self.west = _bc[self.boundCond[3]]
            # Domain bounds from the local coordinates (every vertex is local
            # on some rank, so the reduced min/max are the mesh's exactly).
            lc = self.lcoords
            xmin = COMM.allreduce(lc[:, 0].min() if len(lc) else np.inf, op=MPI.MIN)
            xmax = COMM.allreduce(lc[:, 0].max() if len(lc) else -np.inf, op=MPI.MAX)
            ymin = COMM.allreduce(lc[:, 1].min() if len(lc) else np.inf, op=MPI.MIN)
            ymax = COMM.allreduce(lc[:, 1].max() if len(lc) else -np.inf, op=MPI.MAX)
            # Use np.isclose so boundary detection survives any future
            # coordinate transformation that introduces float drift.
            tol = 1.0e-9
            self.southPts = np.where(np.isclose(self.lcoords[:, 1], ymin, atol=tol))[0]
            self.northPts = np.where(np.isclose(self.lcoords[:, 1], ymax, atol=tol))[0]
            self.eastPts = np.where(np.isclose(self.lcoords[:, 0], xmax, atol=tol))[0]
            self.westPts = np.where(np.isclose(self.lcoords[:, 0], xmin, atol=tol))[0]

            # True no-flux walls (flag 3): drop their edge nodes from outletIDs
            # so they are treated as interior — flow accumulates and sediment
            # deposits against the wall instead of draining out. idBorders is
            # left intact (it still drives flatModel detection).
            wall_pts = [
                pts for flag, pts in (
                    (self.south, self.southPts), (self.east, self.eastPts),
                    (self.north, self.northPts), (self.west, self.westPts),
                ) if flag == 3 and pts is not None and len(pts) > 0
            ]
            if wall_pts:
                wall_nodes = np.unique(np.concatenate(wall_pts))
                self.outletIDs = np.setdiff1d(self.idBorders, wall_nodes)

            # Cyclic (periodic) edges (flag 2): the input mesh is a cylinder, so
            # the seam nodes are NOT a real boundary — they must stay interior for
            # horizontal advection (otherwise the advection Dirichlet would pin
            # them and block transport across the seam).
            cyc_pts = [
                pts for flag, pts in (
                    (self.south, self.southPts), (self.east, self.eastPts),
                    (self.north, self.northPts), (self.west, self.westPts),
                ) if flag == 2 and pts is not None and len(pts) > 0
            ]
            if cyc_pts:
                self.cyclicBC = True
                self.cyclicPts = np.unique(np.concatenate(cyc_pts))
                self.advectBorders = np.setdiff1d(self.idBorders, self.cyclicPts)

        del idLocal
        vIS.destroy()

        # Local/Global vectors
        self.hGlobal = self.dm.createGlobalVector()
        self.hLocal = self.dm.createLocalVector()
        self.sizes = self.hGlobal.getSizes(), self.hGlobal.getSizes()

        self.hGlobal.setArray(lz[self.glIDs])
        self.hLocal.setArray(lz)

        if MPIrank == 0 and self.verbose:
            print(
                "Local/global mapping (%0.02f seconds)" % (process_time() - t0),
                flush=True,
            )

        # Create mesh structure
        self._meshStructure()

        # Get local mesh borders not included in the shadow regions for parallel pit filling
        masknodes = ~np.isin(self.lcells, self.ghostIDs)
        tmp2 = np.sum(masknodes.astype(int), axis=1)
        out = np.where(np.logical_and(tmp2 > 0, tmp2 < 3))[0]
        ptscells = self.lcells[out, :].flatten()
        self.idLBounds = np.setdiff1d(ptscells, self.ghostIDs)

        # Define cumulative erosion deposition arrays
        self._readErosionDeposition()

        self.sealevel = self.seafunction(self.tNow)
        self.areaGlobal = self.hGlobal.duplicate()
        self.areaLocal = self.hLocal.duplicate()
        self.areaLocal.setArray(self.larea)
        self.localToGlobal(self.areaLocal, self.areaGlobal)
        self.dm.globalToLocal(self.areaGlobal, self.areaLocal)
        self.larea = self.areaLocal.getArray().copy()
        self._checkMeshAreas()

        # Forcing event number
        self.bG = self.hGlobal.duplicate()
        self.bL = self.hLocal.duplicate()
        self.rainNb = -1
        self.evapNb = -1
        self.flexNb = -1
        self.teNb = -1
        self.sedfactNb = -1

        del tmp2, lids, lz
        del l2g, offproc, out, ptscells
        gc.collect()

        # Build stratigraphic data if any
        if self.stratNb > 0:
            self.readStratLayers()

        return

    def _checkMeshAreas(self):
        """
        Stops with an input-mesh error when a node's finite-volume (Voronoi)
        area is not usable: not defined (NaN from ``definetin``), not
        positive, or below ``MESH_AREA_REL_MIN`` times the mean area. Such a
        node was given an area of 1 m2 and no neighbour links, and its
        diffusion and routing rows are wrong by orders of magnitude: a run
        then blows up a few steps later, far from the cause. Checked on the
        owned nodes once the areas are final (after the halo exchange).
        Collective: every rank takes the same decision and raises the same
        error.
        """

        own = self.glIDs
        area = self.larea[own]
        tot = np.array([area.sum(), float(len(own))])
        COMM.Allreduce(MPI.IN_PLACE, tot, op=MPI.SUM)
        mean = tot[0] / max(tot[1], 1.0)
        bad = (self._areaNaN[own] | ~np.isfinite(area) | (area <= 0.0)
               | (area < MESH_AREA_REL_MIN * mean))
        nbad = COMM.allreduce(int(bad.sum()), op=MPI.SUM)
        if nbad == 0:
            return
        ids = own[bad][:10]
        rows = [(int(self.locIDs[i]), tuple(float(c) for c in self.lcoords[i]),
                 "NaN" if self._areaNaN[i] else "%.3g" % self.larea[i]) for i in ids]
        rows = sorted(sum(COMM.allgather(rows), []))[:10]
        lines = "\n".join("    input-mesh node %d at (%.6g, %.6g, %.6g): area %s"
                          % (n, x, y, z, a) for n, (x, y, z), a in rows)
        raise ValueError(
            "Input mesh '%s': %d nodes have no usable finite-volume (Voronoi) area "
            "(undefined, not positive or below %g times the mean area %.4g m2). "
            "The mesh has degenerate triangles or nodes whose Voronoi cell "
            "cannot be built; fix or re-generate it (first ones listed):\n%s"
            % (self.meshFile, nbad, MESH_AREA_REL_MIN, mean, lines)
        )

    def _gatherGlobalOnRoot(self, local_full):
        r"""
        Assemble a full-mesh (``mpoints``) array on rank 0 from the *owned*
        nodes of a local (``lpoints``) array. Returns the global array on rank
        0 and ``None`` on every other rank.

        It is used instead of the ``np.zeros(self.mpoints) + sentinel;
        arr[self.locIDs] = local; Allreduce(MPI.MAX)`` idiom for fields that
        are only consumed on rank 0 (the serial flexure / orography solves).
        With it, non-root ranks never allocate an ``mpoints``-sized array, and
        the data moved is a single ``Gatherv`` of the owned values
        (~``mpoints`` total) instead of an ``mpoints``-sized ``Allreduce`` on
        every rank — both the per-rank memory and the communication cost of
        these phases do not grow with the global mesh size on every process.

        The owned nodes (``self.glIDs``) — not ``self.locIDs`` — are gathered:
        each global vertex is owned by exactly one rank, so they tile
        ``0..mpoints-1`` with no overlap, and the result is identical to the
        ``MAX`` reduction because a ghost node always carries the same value as
        its owner.

        :arg local_full: an ``lpoints`` (local, with ghosts) array.

        :return: the assembled ``mpoints`` array on rank 0, ``None`` elsewhere.
        """

        comm = COMM
        vals = np.ascontiguousarray(local_full[self.glIDs], dtype=np.float64)

        # Partition-invariant gather metadata: compute once and reuse.
        if self._rootGather is None:
            counts = np.array(comm.allgather(vals.size), dtype="i")
            displs = np.zeros_like(counts)
            displs[1:] = np.cumsum(counts)[:-1]
            gids = np.ascontiguousarray(self.locIDs[self.glIDs], dtype=np.int64)
            all_gids = (
                np.empty(int(counts.sum()), dtype=np.int64)
                if MPIrank == 0
                else None
            )
            comm.Gatherv(
                gids,
                [all_gids, counts, displs, MPI.INT64_T] if MPIrank == 0 else None,
                root=0,
            )
            if MPIrank == 0:
                # Sanity: the owned nodes must tile the global mesh exactly.
                if all_gids.size != self.mpoints or np.unique(all_gids).size != self.mpoints:
                    raise RuntimeError(
                        "owned nodes do not tile the global mesh "
                        "(%d gathered, %d unique, mpoints=%d)"
                        % (all_gids.size, np.unique(all_gids).size, self.mpoints)
                    )
            self._rootGather = (counts, displs, all_gids)

        counts, displs, all_gids = self._rootGather
        recv = (
            np.empty(int(counts.sum()), dtype=np.float64) if MPIrank == 0 else None
        )
        comm.Gatherv(
            vals,
            [recv, counts, displs, MPI.DOUBLE] if MPIrank == 0 else None,
            root=0,
        )
        if MPIrank == 0:
            gathered = np.empty(self.mpoints, dtype=np.float64)
            gathered[all_gids] = recv
            return gathered
        return None

    def _scatterFromRoot(self, full):
        r"""
        Inverse of ``_gatherGlobalOnRoot``: from a full-mesh (``mpoints``)
        array held on rank 0, give every rank its LOCAL values (``lpoints``,
        owned and ghost nodes, in local order) with one ``Scatterv``.

        It is used instead of ``COMM.bcast(full, root=0)[self.locIDs]``, which
        puts a whole-mesh array on every rank (memory per rank growing with the
        mesh, against the "No whole-mesh arrays on every rank" rule) and moves
        ``mpoints`` values to each of them; here each rank receives only its
        ``lpoints`` values. Rank 0 caches the concatenated local ids of all
        ranks (one int64 per local node of every rank, gathered once).

        :arg full: the ``mpoints`` array on rank 0 (ignored elsewhere).

        :return: the local ``lpoints`` array on every rank. Collective.
        """
        comm = COMM
        if self._rootScatter is None:
            counts = np.array(comm.allgather(int(self.lpoints)), dtype="i")
            displs = np.zeros_like(counts)
            displs[1:] = np.cumsum(counts)[:-1]
            ids = np.ascontiguousarray(self.locIDs, dtype=np.int64)
            all_ids = (
                np.empty(int(counts.sum()), dtype=np.int64) if MPIrank == 0 else None
            )
            comm.Gatherv(
                ids,
                [all_ids, counts, displs, MPI.INT64_T] if MPIrank == 0 else None,
                root=0,
            )
            self._rootScatter = (counts, displs, all_ids)
        counts, displs, all_ids = self._rootScatter
        send = (
            np.ascontiguousarray(np.asarray(full, dtype=np.float64)[all_ids])
            if MPIrank == 0 else None
        )
        out = np.empty(self.lpoints, dtype=np.float64)
        comm.Scatterv(
            [send, counts, displs, MPI.DOUBLE] if MPIrank == 0 else None,
            out,
            root=0,
        )
        return out

    def _set_DMPlex_boundary_points(self, label):
        """
        In case of a 2D mesh, this function finds the points that join the edges that have been marked as "boundary" faces in the directed acyclic graph (DAG) then sets them as boundaries.
        """

        self.dm.createLabel(label)
        self.dm.markBoundaryFaces(label)

        # pStart, pEnd = self.dm.getDepthStratum(0)  # points
        eStart, eEnd = self.dm.getDepthStratum(1)  # edges
        edgeIS = self.dm.getStratumIS(label, 1)

        if edgeIS and eEnd - eStart > 0:
            edge_mask = np.logical_and(edgeIS.indices >= eStart, edgeIS.indices < eEnd)
            boundary_edges = edgeIS.indices[edge_mask]

            # Query the DAG  (directed acyclic graph) for points that join an edge
            for edge in boundary_edges:
                vertices = self.dm.getCone(edge)
                # mark the boundary points
                for vertex in vertices:
                    self.dm.setLabelValue(label, vertex, 1)

        edgeIS.destroy()

        return

    def _get_boundary(self, label="boundary"):
        """
        In case of a 2D mesh, this function finds the nodes on the boundary from the DM.
        """

        label = "boundary"
        self._set_DMPlex_boundary_points(label)

        pStart, pEnd = self.dm.getDepthStratum(0)

        labels = []
        for i in range(self.dm.getNumLabels()):
            labels.append(self.dm.getLabelName(i))

        if label not in labels:
            raise ValueError("There is no {} label in the DM".format(label))

        stratSize = self.dm.getStratumSize(label, 1)
        if stratSize > 0:
            labelIS = self.dm.getStratumIS(label, 1)
            pt_range = np.logical_and(labelIS.indices >= pStart, labelIS.indices < pEnd)
            indices = labelIS.indices[pt_range] - pStart
            labelIS.destroy()
        else:
            indices = np.zeros((0,), dtype=np.int32)

        return indices

    def _readErosionDeposition(self):
        """
        Reads existing cumulative erosion depostion from a previous experiment as defined in the YAML input file following the `nperodep` key.

        This functionality can be used when restarting from a previous simulation in which the mesh has been modified either to account for horizontal advection or to refine/coarsen a specific region during a given time period.
        """

        # Build PETSc vectors
        self.cumED = self.hGlobal.duplicate()
        self.cumED.set(0.0)
        self.cumEDLocal = self.hLocal.duplicate()
        self.cumEDLocal.set(0.0)

        # Read mesh value from file
        if self.dataFile is not None:
            fileData = np.load(self.dataFile)
            gED = fileData["ed"]
            del fileData

            self.cumEDLocal.setArray(gED[self.locIDs])
            self.cumED.setArray(gED[self.glbIDs])
            del gED
            gc.collect()

        return

    def localToGlobal(self, lvec, gvec, addv=None):
        """
        Local to global copy of a DM vector: ``self.dm.localToGlobal`` with the
        default ``INSERT_VALUES`` done as a direct copy of the owned entries.

        The global vector holds the owned vertices in local order (checked
        collectively in ``_meshStructure``: ``gcoords == lcoords[glIDs]``), so
        the insert is ``gvec[:] = lvec[glIDs]``, the values PETSc's
        ``DMLocalToGlobal`` writes (ghost entries are not sent with
        ``INSERT_VALUES``), bit for bit. It costs 0.4 ms instead of 18 ms on
        500k nodes (PETSc 3.21, one rank): with ~13 calls a step that was
        ~0.23 s per step. It is rank-local (no communication); the additive
        mode (``ADD_VALUES``) still goes through PETSc, which sums the ghost
        contributions on their owners and is collective.

        :arg lvec: local PETSc vector (with ghosts).
        :arg gvec: global PETSc vector (owned entries).
        :arg addv: PETSc insert mode; ``None`` or ``INSERT_VALUES`` for the copy.
        """

        if (addv is not None and addv != petsc4py.PETSc.InsertMode.INSERT_VALUES) \
                or getattr(self, "glIDs", None) is None:
            if addv is None:
                self.dm.localToGlobal(lvec, gvec)
            else:
                self.dm.localToGlobal(lvec, gvec, addv=addv)
            return
        gvec.setArray(lvec.getArray(readonly=True)[self.glIDs])

    def _forcingUpdate(self):
        """
        Sea level, climate (rain or orographic rain, evaporation), erodibility
        factor and glacier maps for the next step (`applyForces`; replayed at
        a restart, see `WriteMesh._restartForcing`).
        """

        t0 = process_time()
        # Sea level: the first call (model set-up, at the start time or at a
        # restart) takes the level of the current time; every later call runs
        # at the end of a step, before the time advances, and takes the level
        # of the next step. (The test was tNow == tStart: a restarted run took
        # the level one step ahead, and the step after the start reused the
        # start level; 2026-11-24.)
        if not getattr(self, "_seaInit", False):
            self.sealevel = self.seafunction(self.tNow)
            self.oldsealevel = self.sealevel.copy()
            self._seaInit = True
        else:
            self.oldsealevel = self.sealevel.copy()
            self.sealevel = self.seafunction(self.tNow + self.dt)

        # Climate information
        if self.oroOn:
            self.cptOrography()
        else:
            self._updateRain()

        # Evaporation forcing (independent of orographic vs uniform rain;
        # populates self.evapVal which the flow solver consumes downstream).
        if self.evapdata is not None:
            self._updateEvap()
        # New step's forcing: the next flowAccumulation call starts a new
        # evaporation budget (see the bookkeeping note in flowAccumulation).
        self._evapPassLoss = 0.0

        # Erodibility factor information
        if self.sedfacdata is not None:
            self._updateEroFactor()

        # Glacier-geometry maps (per-vertex / time-series hela/hice/hterm).
        if self.iceOn and self._iceTimeSeries is not None:
            self._updateIce()

        if MPIrank == 0 and self.verbose:
            print(
                "Update Climatic Forces (%0.02f seconds)" % (process_time() - t0),
                flush=True,
            )

        return

    def applyForces(self, tectonics=True):
        """
        Finds the different values for climatic, tectonic and sea-level forcing that will be applied at any given time interval during the simulation.

        :arg tectonics: also apply the uplift/subsidence
            (`applyVerticalForcing`). `Model.runProcesses` passes False at the
            end of a step: it applies the uplift at the START of each step
            instead. The open-edge reset below always runs here, at the end of
            the step.
        """

        self._forcingUpdate()

        if tectonics:
            self.applyVerticalForcing()

        # Assign mesh boundaries: open ('o') edges are reset to a free-outflow
        # base level each step (see _drainOpenEdges). Fixed ('f') / wall ('w') /
        # cyclic ('c') edges keep their current elevation here. This stays at
        # the END of the step: run before the processes (2026-11 attempt), its
        # running minimum leaves exactly flat runs of edge nodes in which
        # 1e-5 m solver noise decides which outlet captures a river, a
        # partition dependence (test_advection_partition_invariant).
        if self.flatModel:
            tmp = self.hLocal.getArray().copy()
            tmp = self._drainOpenEdges(tmp)
            self.hLocal.setArray(tmp)
            self.localToGlobal(self.hLocal, self.hGlobal)
            # Ghost copies of open edge nodes were reset from a truncated
            # local neighbourhood: take the owners' values back.
            self.dm.globalToLocal(self.hGlobal, self.hLocal)

        return

    def applyVerticalForcing(self):
        """
        Uplift/subsidence of one step (`applyTectonics`, at the `upsub` rate
        `getTectonics` selected for the step).

        `Model.runProcesses` calls it at the START of every step, right after
        `getTectonics` and before the surface processes, so each output is the
        state after a complete step (uplift and erosion both applied). Run at
        the END of the step, after the processes, it would leave in each
        output one un-eroded `U*dt` on top of the eroded surface, an
        operator-splitting offset that makes the steady relief depend on `dt`
        (~6 % between dt = 0.5 and 5 kyr in the implicit_timestepping
        example). With uplift first, a steady state is `dt`-independent and a
        pure-uplift run outputs exactly `z0 + U*t`.
        """

        # Start from a halo-consistent elevation: this runs right after the
        # horizontal advection, and the uplift reads hLocal, ghosts included
        # (collective, on every rank).
        self.dm.globalToLocal(self.hGlobal, self.hLocal)

        # Tectonic forcing
        self.applyTectonics()

        return

    def _drainOpenEdges(self, tmp):
        """
        Reset every open ('o') boundary node to a non-rising free-outflow base
        level.

        An open edge represents free outflow to a deep/low base level. It must
        provide **base-level control**: it may follow the domain DOWN (incision,
        tectonic subsidence) but must never be pushed UP by sediment that piles
        against it. An edge set to the neighbour **average** (a "smooth" open
        boundary that simply tracks the interior in BOTH directions) is fine
        on a steady or incising edge, but on an **aggrading downstream** edge
        the average (and even the neighbour minimum) rises with the aggrading plain,
        the edge loses base-level control, the outward drainage gradient
        vanishes, and sediment ponds just inside the edge → a closed-sink
        deposition runaway (tens-of-km spurious peaks on the low, downstream
        open edge of an escarpment-retreat model).

        The reset:

        1. Candidate elevation = **minimum** of the node's interior (non-open)
           neighbours, so the edge is never a barrier to its own neighbours and
           stays bounded by real topography (no ``MISSING_DATA_SENTINEL`` slope
           blow-up). ``min`` is order-independent ⇒ partition-invariant.
        2. For **subaerial** edges (candidate at/above sea level) the edge is set
           to ``min(current elevation, candidate)`` — a per-node running minimum.
           Open edge nodes never erode/deposit (``E``/``fDep`` are zeroed on
           ``outletIDs``) and feel only tectonics + this reset, so their stored
           value is the previous base level. Taking the min lets incision and
           tectonic subsidence lower the edge while **blocking aggradation from
           raising it** — the missing base-level control. Tectonic uplift still
           propagates (it raises the stored value in ``applyTectonics`` before
           this reset).
        3. For **marine** edges (the edge itself below sea level) the
           min-of-neighbours reset is dropped and the edge simply **holds its
           current elevation** (like a fixed edge). Below base level an open edge
           is a marine depocenter, not a subaerial outflow: the min-neighbour
           reset pulls it down to its deepest adjacent basin node, deepening it
           relative to the aggrading basin and manufacturing accommodation — a
           spurious sediment wedge against the edge (e.g. the lateral edges of a
           prograding shelf). Holding the elevation removes that artefact;
           tectonic subsidence is still reflected (it is applied before this
           reset). The subaerial branch (rule 2) is untouched, so the escarpment
           base-level control is preserved exactly.

        This gives 'o' a distinct, stable meaning vs 'f': open is a low
        free-outflow base level that a subaerial domain can incise toward but
        cannot aggrade away; below sea level 'o' holds its base level like 'f'
        (the free-outflow concept is subaerial). 'f' holds its prescribed
        per-node elevation everywhere.

        Operates in place on ``tmp`` (a copy of the ``hLocal`` array) and
        returns it; no scratch Vec is touched.
        """
        open_pts = [
            pts for flag, pts in (
                (self.north, self.northPts), (self.east, self.eastPts),
                (self.south, self.southPts), (self.west, self.westPts),
            ) if flag == 0 and pts is not None and len(pts) > 0
        ]
        if not open_pts:
            return tmp

        open_nodes = np.unique(np.concatenate(open_pts))
        ngb = self.FVmesh_ngbID                       # (n, K) local ids, -1 pad
        is_open = np.zeros(tmp.shape[0], dtype=bool)
        is_open[open_nodes] = True
        # Interior nodes already carry a valid elevation; open nodes are filled
        # below. A label-correcting sweep first fills open nodes that have at
        # least one interior neighbour, then propagates to any open node whose
        # neighbours are ALL open (corners) from its now-filled open neighbours.
        assigned = ~is_open
        vals = tmp.copy()
        pending = open_nodes
        for _ in range(open_nodes.size + 1):
            nb = ngb[pending]                         # (m, K)
            valid = nb >= 0
            nb_idx = np.where(valid, nb, 0)
            usable = valid & assigned[nb_idx]
            cand = np.where(usable, vals[nb_idx], np.inf)
            mn = cand.min(axis=1)
            ok = np.isfinite(mn)
            vals[pending[ok]] = mn[ok]
            assigned[pending[ok]] = True
            pending = pending[~ok]
            if pending.size == 0:
                break

        # Apply the candidate (interior-neighbour minimum), gated by base level:
        #
        #  * SUBAERIAL (candidate >= sea level): running minimum
        #    ``min(current, candidate)`` — the edge follows the domain DOWN but
        #    is never raised by an aggrading interior. This is the escarpment
        #    base-level control (rule 2 in the docstring).
        #  * MARINE (candidate < sea level): track the neighbour minimum directly
        #    (allowed to rise too). Below base level an open edge is a
        #    depocenter, not an outflow; pinning it at a historical low while the
        #    basin aggrades only manufactures accommodation and piles a spurious
        #    sediment wedge against the edge. Tracking removes that step while
        #    leaving the edge a (deep) marine outlet. The subaerial branch is
        #    untouched, so the escarpment fix is preserved exactly.
        cur = tmp[open_nodes]
        runmin = np.minimum(cur, vals[open_nodes])
        marine = cur < self.sealevel
        tmp[open_nodes] = np.where(marine, cur, runmin)
        return tmp

    def applyTectonics(self):
        """
        Finds the different values for tectonic forces that will be applied at any given time interval during the simulation.
        """

        t0 = process_time()

        # Vertical displacement of the step: the `upsub` rate and the volcanic
        # thickness emplaced in the step (`Tectonics._volcanicStep`, which also
        # adds its flexural load to `volcLoad`).
        dz = None
        volc = None
        if self.upsub is not None:
            dz = self.upsub * self.dt
        if getattr(self, "volcOn", False) and hasattr(self, "_volcSrc"):
            volc = self._volcanicStep()
            if volc is not None:
                dz = volc if dz is None else dz + volc

        if dz is not None:
            # Define vertical displacements
            tmp = self.hLocal.getArray().copy()
            self.hLocal.setArray(tmp + dz)
            self.localToGlobal(self.hLocal, self.hGlobal)
            # The flexural load is the elevation change since the reference
            # `hOldFlex`, which the eroder snapshots at the start of a flexure
            # interval, after that step's vertical forcing. Imposed vertical
            # motion is not a load (volcanics load through `volcLoad`), so on
            # the later steps of an interval the reference moves with it.
            # Until 2026-12 it did not: with `flexure: interval` > 1 the uplift
            # of every step but the first of an interval loaded the plate.
            if self.flexOn and self.flexCount % self.flex_interval != 0:
                self.hOldFlex.setArray(self.hOldFlex.getArray() + dz)
        if volc is not None:
            # stratigraphy (lithology, in-place K, provenance class) and the
            # geochemistry source pool of the emplaced material
            self._volcanicRecord()

        if MPIrank == 0 and self.verbose:
            print(
                "Update Tectonic Forces (%0.02f seconds)" % (process_time() - t0),
                flush=True,
            )

        return

    def _updateRain(self):
        """
        Finds current rain values for the considered time interval and computes the **volume** of water available for runoff on each vertex.

        .. note::

            It is worth noting that the precipitation maps are considered as runoff water. If one wants to account for evaporation and infiltration you will need to modify the precipitation maps accordingly as a pre-processing step.

        """

        nb = self.rainNb
        if nb < len(self.raindata) - 1:
            if self.raindata.at[nb + 1, "start"] <= self.tNow:  # + self.dt:
                nb += 1

        if nb > self.rainNb or nb == -1:
            if nb == -1:
                nb = 0

            self.rainNb = nb
            if pd.isnull(self.raindata["rUni"][nb]):
                if pd.isnull(self.raindata["rzA"][nb]):
                    loadData = np.load(self.raindata.at[nb, "rMap"])
                    rainVal = loadData[self.raindata.at[nb, "rKey"]][self.locIDs]
                    self.rainA = None
                    self.rainB = None
                    del loadData
                else:
                    self.rainA = self.raindata.at[nb, "rzA"]
                    self.rainB = self.raindata.at[nb, "rzB"]
            else:
                self.rainA = None
                self.rainB = None
                rainVal = np.full(self.lpoints, self.raindata.at[nb, "rUni"])
            
            if self.rainA is None:
                rainVal[rainVal < 0] = 0.0
                # Local slice only (indexed by locIDs above): a full-mesh
                # copy per rank is ~8 B per mesh node for nothing.
                self.rainMesh = rainVal

        if self.rainA is None:
            self.rainVal = self.rainMesh.copy()
        else:
            tmp = self.hLocal.getArray().copy()
            self.rainVal = tmp  * self.rainA + self.rainB
            self.rainVal[self.rainVal < 0] = 0.0

        self._setRunoffSource()

        return

    def _setRunoffSource(self):
        """
        Builds the per-step runoff source ``bL``/``bG`` (m³/yr) from
        ``self.rainVal``. The single place ``bL`` is written, shared by the
        rain-table path (`_updateRain`) and orographic rain
        (`cptOrography`), so both get the groundwater recharge/baseflow
        adjustment. `flowAccumulation` only reads ``bL``.
        """
        src = self.rainVal * self.larea                         # runoff source (m³/yr)
        if getattr(self, "gwOn", False) and getattr(self, "gwConserveBaseflow", False):
            # Groundwater baseflow re-injection (DESIGN_WATERTABLE_DURICRUST.md §3
            # step 7): the recharge that infiltrated LEAVES surface runoff and
            # returns to the drainage network as seepage discharge at the seepage
            # nodes (`baseflowL`) — both from the previous step's water-table solve
            # (updateGroundwater runs after flowAccumulation). Net-neutral globally
            # (Σ baseflow ≈ Σ recharge) but it moves discharge from the recharge
            # uplands to the springs/rivers where the table meets the surface, so
            # rivers are physically baseflow-fed (mirrors the ice `iceMeltRiverL`
            # re-injection). Applied HERE — the single per-step `bL` reset — so the
            # two per-step `flowAccumulation` calls both see it exactly once (the
            # recharge subtraction is not idempotent, unlike the seaID zeroing).
            src = np.maximum(src - self.rechargeL.getArray() * self.larea, 0.0)
            src = src + self.baseflowL.getArray()
        self.bL.setArray(src)
        self.localToGlobal(self.bL, self.bG)

        return

    def _updateIce(self):
        """
        Refresh the glacier-geometry fields (terminus / ELA / ice-cap altitude)
        for the current time from the ``_iceTimeSeries`` built in the input
        parser — the ice analogue of ``_updateRain``.

        Each interval supplies, per field, either a uniform scalar or a
        per-vertex ``[file, key]`` map; both are materialised here to LOCAL
        arrays (``elaMesh`` / ``iceMesh`` / ``termMesh``, ``lpoints`` long,
        already indexed by ``locIDs``) which ``iceAccumulation`` reads. Maps are (re)loaded only when the active interval
        changes (step changes, like the precipitation maps).
        """
        ts = self._iceTimeSeries

        # Active interval: the latest event whose start time is at or before now.
        nb = 0
        for k in range(len(ts)):
            if ts[k]["start"] <= self.tNow:
                nb = k
            else:
                break
        if nb == self._iceSeriesIdx:
            return
        self._iceSeriesIdx = nb

        iv = ts[nb]
        self.elaMesh = self._resolveIceField(iv["hela"])
        self.iceMesh = self._resolveIceField(iv["hice"])
        self.termMesh = self._resolveIceField(iv["hterm"])

        return

    def _resolveIceField(self, field):
        """
        Materialise one glacier-geometry field (a ``(scalar, map_spec)`` pair,
        exactly one non-None) to a local (``lpoints``) array.
        """
        scalar, spec = field
        if spec is not None:
            return self._loadIceMap(spec, "ice map")[self.locIDs]
        return np.full(self.lpoints, scalar, dtype=np.float64)

    def _updateEvap(self):
        """
        Finds current evaporation values for the considered time interval
        and stores them as a per-node m/yr numpy array on `self.evapVal`.

        Mirrors `_updateRain` but only supports two source types:
        a `eUniform` scalar (m/yr) or an `eMap`+`eKey` pair pointing to a
        per-node array in an .npz file. Elevation-banded evaporation is
        intentionally not supported in v1 (see DESIGN_EVAPORATION.md D4).

        .. note::

            Evaporation is treated as a within-step sink at two points in
            the flow solver: (i) subtracted from rainfall before the IDA
            solve (channel runoff), and (ii) subtracted from per-pit inflow
            inside `_distributeDownstream` before the spillover decision
            (lake-surface evap). Lakes that cannot sustain themselves
            against the local evap budget simply do not form. The same
            cell-area assumption is used on land and over lake surfaces;
            users who need a stronger lake-surface rate should encode the
            spatial pattern directly in `eMap`.
        """

        nb = self.evapNb
        if nb < len(self.evapdata) - 1:
            if self.evapdata.at[nb + 1, "start"] <= self.tNow:
                nb += 1

        if nb > self.evapNb or nb == -1:
            if nb == -1:
                nb = 0

            self.evapNb = nb
            if pd.isnull(self.evapdata["eUni"][nb]):
                loadData = np.load(self.evapdata.at[nb, "eMap"])
                evapVal = loadData[self.evapdata.at[nb, "eKey"]][self.locIDs]
                del loadData
            else:
                evapVal = np.full(self.lpoints, self.evapdata.at[nb, "eUni"])

            evapVal[evapVal < 0] = 0.0
            self.evapMesh = evapVal

        self.evapVal = self.evapMesh.copy()

        return

    def _updateEroFactor(self):
        """
        Finds current erodibility factor values for the considered time interval.

        .. note::

            It is worth noting that the erodibility factor is an indice representing different lithological classes (see `Moosdorf et al., 2018 <https://www.sciencedirect.com/science/article/pii/S0143622817306859>`_).

        """

        nb = self.sedfactNb
        if nb < len(self.sedfacdata) - 1:
            if self.sedfacdata.at[nb + 1, "start"] <= self.tNow:  # + self.dt:
                nb += 1

        if nb > self.sedfactNb or nb == -1:
            if nb == -1:
                nb = 0

            self.sedfactNb = nb
            if pd.isnull(self.sedfacdata["sUni"][nb]):
                loadData = np.load(self.sedfacdata.at[nb, "sMap"])
                sedfacVal = loadData[self.sedfacdata.at[nb, "sKey"]][self.locIDs]
                del loadData
            else:
                sedfacVal = np.full(self.lpoints, self.sedfacdata.at[nb, "sUni"])
            sedfacVal[sedfacVal < 0.1] = 0.1
            self.sedFacMesh = sedfacVal

        self.sedfacVal = self.sedFacMesh.copy()

        return

    def destroy_DMPlex(self):
        """
        Destroys PETSc DMPlex objects and associated PETSc local/global Vectors and Matrices at the end of the simulation.
        """

        t0 = process_time()

        self.hLocal.destroy()
        self.hGlobal.destroy()
        self.hOldFlex.destroy()
        self.h.destroy()
        self.hl.destroy()
        self.dh.destroy()
        self.FAG.destroy()
        self.FAL.destroy()
        self.fillFAL.destroy()
        self.cumED.destroy()
        self.cumEDLocal.destroy()
        self.vSed.destroy()
        self.vSedLocal.destroy()
        self.vSedF.destroy()
        self.vSedFLocal.destroy()
        # Several lithologies: the per-lithology routing vectors.
        for name in ("vSedLG", "vSedLL"):
            v = getattr(self, name, None)
            if v is not None:
                v.destroy()
        if getattr(self, "provOn", False):
            for v in self.vSedP:
                v.destroy()
            self.vSedPLocal.destroy()
        self.areaGlobal.destroy()
        self.bG.destroy()
        self.bL.destroy()
        self.hOld.destroy()
        self.hOldLocal.destroy()
        self.Qs.destroy()
        self.newH.destroy()
        self.tmpL.destroy()
        self.tmp.destroy()
        self.QsL.destroy()
        self.nQs.destroy()
        self.tmp1.destroy()
        self.stepED.destroy()
        self.Eb.destroy()
        self.EbLocal.destroy()
        if self.iceOn:
            self.iceHL.destroy()
            self.iceMeltL.destroy()
            self.iceMeltRiverL.destroy()
            self.iceUbL.destroy()
            self.iceAbrL.destroy()
            self.iceFAL.destroy()
            self.iceFAG.destroy()
            if getattr(self, "iceMat", None) is not None:
                self.iceMat.destroy()
            if self.flexOn:
                self.iceFlex.destroy()

        if getattr(self, "gwOn", False):
            self.headL.destroy()
            self.headG.destroy()
            self.duriHL.destroy()
            self.duriHG.destroy()
            self.rechargeL.destroy()
            self.baseflowL.destroy()
            if getattr(self, "gwGeochemOn", False):
                self.soluteL.destroy()
                self.soluteG.destroy()
                if getattr(self, "gwRiverLoad", False):
                    self.riverSoluteL.destroy()
                    self.riverSoluteG.destroy()

        self.iMat.destroy()
        self.lgmap_col.destroy()
        self.lgmap_row.destroy()
        self.dm.destroy()
        self.zMat.destroy()
        if self.mat is not None:
            self.mat.destroy()

        # Cached KSP/SNES/TS helpers (created lazily on first use)
        for name in (
            "_ksp_main", "_ksp_fallback", "_ksp_exact", "_ksp_dag", "_kspWork",
            "_pondG", "_pondL",
            "_srcL", "_srcG",
            "_snes_ed", "_snes_ed_f", "_snes_ed_x",
            "_snes_ed_fb", "_snes_ed_fb_f",
            "_snes_nl", "_snes_nl_f", "_snes_nl_x", "_snes_nl_J",
            "_snes_soil", "_snes_soil_f", "_snes_soil_x",
            "_snes_soil_fb", "_snes_soil_fb_f",
            "_sn_F", "_sn_dx", "_sn_x", "_sn_rhs", "_sn_zero", "_cmp_snes", "_cmp_f",
            "_snes_hill", "_snes_hill_f", "_snes_hill_x",
            "_snes_hill_sG", "_snes_hill_sL",
            "_hillDelivG",
            "_ffG", "_ffL",
            "_ts_marine", "_ts_marine_x", "_ts_marine_atol",
            "_smoothMat", "_ksp_smooth",
            "_hillMat", "_ksp_hill_lin",
            "_ksp_picard", "_ksp_provdiff", "_limL", "_limG",
            "_flexLm", "_flexA", "_flexKSP",
            "_ts_soil", "_ts_soil_x", "_ksp_soilpic", "_soilPicB", "_soilPicX0", "_efL", "_efG",
            "_advMatLeft", "_advMatRight", "_advKSP", "_carryG",
            "_oroAc", "_oroAf", "_oroKSP", "_oroQc", "_oroQs",
            "_gwMat", "_ksp_gw",
            # carbonate open-water index (carbplex._carbBuildOp)
            "_carbMat", "_ksp_carb", "_clayMat", "_ksp_clay",
            # wave energy (waveplex)
            "_waveMat", "_ksp_wave", "_ksp_wave_dag", "_waveSmMat", "_ksp_wavesm",
            # geochemistry plume of the carbonate factories (carbplex)
            "_plumeMat", "_ksp_plume",
            "_soluteMat", "_ksp_solute", "_ksp_solute_lu",
            "dMat1", "_colG", "_colL", "_colB", "_colX",
        ):
            obj = getattr(self, name, None)
            if obj is not None:
                obj.destroy()

        safe_garbage_cleanup()

        del self.lcoords, self.lcells, self.inIDs

        del self.stratH, self.stratZ, self.phiS

        if not self.fast:
            del self.distRcv, self.wghtVal, self.rcvID

        gc.collect()

        if MPIrank == 0 and self.verbose:
            print(
                "Cleaning Model Dataset (%0.02f seconds)" % (process_time() - t0),
                flush=True,
            )

        if self.showlog:
            self.log.view()

        if MPIrank == 0:
            print(
                "\n+++\n+++ Total run time (%0.02f seconds)\n+++"
                % (process_time() - self.modelRunTime),
                flush=True,
            )

        return
