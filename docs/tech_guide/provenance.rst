.. _provenance:

================================================
Sediment provenance & source-to-sink attribution
================================================

goSPL ships a post-processing tool (:mod:`gospl.analyse.provenance`) that
attributes the sediment **deposited in sink basins** to user-defined
**source-rock types**, per basin and per pixel (mesh node), with transport
distance and an optional **copper-fertility** layer. It answers questions such
as *"what fraction of the sediment in this basin came from each source
province, and by what pathway?"* — the source-to-sink ingredient for, e.g.,
detrital copper prospectivity.

.. contents:: On this page
   :local:
   :depth: 1

The full design (data model, algorithm, caveats, and the planned in-model
variant) is in ``docs/DESIGN_PROVENANCE.md``.

Two approaches
--------------

#. **Standalone tracking** (implemented, described below): post-process an
   existing goSPL run — re-derive the flow network and route the eroded material
   to the sinks. No re-run; flexible; gives distances and pathways. Approximate
   (it sees the *net* erosion/deposition per output step).
#. **In-model provenance tracers** (see :ref:`below <prov-inmodel>`):
   generalise the dual-lithology two-fraction machinery to *N* provenance
   classes for exact, recycling-aware percentages — at the cost of re-running.

Standalone method
-----------------

For each output step the **net** ``erodep`` change gives the eroded volume
(sources) and the deposited volume (sinks). The eroded material — **recycled**
from the local deposited pile plus fresh bedrock of the node's source class — is
routed downstream and laid down where the model deposits, carrying its
provenance composition and travelled distance:

#. **Erode** — at nodes losing material, draw provenance from the stored deposit
   pile first (recycling cannibalised sediment) then from the bedrock source
   class.
#. **Route** — push the per-class flux down the **ice/water-style flow network**
   re-derived from the filled surface :math:`s`. Routing is
   **multiple-flow-direction** by default (flux splits across all lower
   neighbours by slope, so one source can feed several basins), with single
   steepest descent optional.
#. **Deposit** — capture the model's deposition volume at each node with the
   passing composition; sediment reaching the basins / sea settles there.

Conservation holds within each step. The routing is a topological sweep
(O(N+E)); it is provided as a single kernel used both as the pure-Python
reference and, when ``numba`` is installed, as a compiled fast path
(``method='auto'``).

Partitioned output
~~~~~~~~~~~~~~~~~~~

goSPL writes one HDF5 per MPI partition per step. Provenance routing is global,
so :class:`~gospl.analyse.provenance.GosplOutput` reassembles each field onto the
**global input-mesh** ordering by mapping every partition's local nodes to the
global vertices with a KDTree — the same local↔global map goSPL builds at load.
The per-vertex ``source_class`` / ``basin_id`` arrays are supplied in that global
ordering.

Inputs
------

================ =========  ====================================================
input            required   meaning
================ =========  ====================================================
mesh ``v``       yes        global vertex coordinates (defines the ordering)
mesh ``c``       yes        triangular cells (routing connectivity)
``source_class`` yes        source-rock class per vertex, in ``[0, n_classes)``
                            (point-in-polygon of the source shapefiles; outside
                            vertices get a background class — not -1)
goSPL output     yes        ``elev`` + ``erodep`` series (via ``GosplOutput``)
``area``         no         area per vertex; default 1 in the Python API, the
                            triangle-based area (:func:`~gospl.analyse.provenance.vertex_area`)
                            in ``gospl-provenance`` when ``--cells`` is given
                            (since December 2026), so volumes are in m3
``basin_id``     no         sink-basin label per vertex (-1 = not a sink) —
                            needed **only** for the per-basin roll-up
``cu_weight``    no         copper fertility per class — for the Cu layer
================ =========  ====================================================

Use :func:`~gospl.analyse.provenance.classes_from_shapefile` to build
``source_class`` / ``basin_id`` from polygon shapefiles (needs ``geopandas``).

Outputs
-------

Results are written **per output step** so the provenance evolution is preserved:

- ``<prefix>.h5``: HDF5 with ``/mesh/{coords,cells}`` and a ``/step_<s>/`` group
  per step holding ``fractions`` (share of each class in all the deposit so
  far), ``dominant`` (the leading source, -1 where nothing was deposited),
  ``step_fractions`` and ``step_dominant`` (the same for the deposit of that
  step only), ``distance`` (mean transport distance, m), ``deposit``
  (cumulative deposited thickness, m), ``rock`` (the source class map used for
  the step) and ``cu_fraction``. Shares ignore round-off: a node with less than
  1 nm of deposit counts as no deposit;
- ``<prefix>.xdmf``: an XDMF temporal wrapper so the HDF5 opens directly in
  **ParaView** as a time series (every field above, with each class's
  ``frac_class<c>`` and ``step_frac_class<c>``);
- ``<prefix>_classes.csv``: per step and class, the fresh bedrock eroded, the
  sediment deposited and exported (left the domain, or into sinks the
  routing does not see) during the step, and the deposit stored at its end
  (volumes, m3 with ``--cells``). In the first step the bedrock eroded equals
  deposited + exported for each class; later, recycled deposit adds to the
  last two;
- ``<prefix>_basins.csv``: per-basin % through time (with ``--basins``);
- ``<prefix>_grids/provenance_<s>.nc``: regular NetCDF grids, with ``--grid``
  (see below);
- ``DIR/*.vtu`` and ``DIR/provenance.pvd``, with ``--vtu-out DIR``: one ``.vtu``
  file per step on the run's mesh (needs the triangles: ``--cells``, or the
  ``--vtu`` input), with ``rock``, ``dominant``, ``step_dominant``,
  ``distance``, ``deposit``, ``cu_fraction`` and each class's share as
  ``frac_<code>`` and ``step_frac_<code>`` point data, named after the rock
  codes of the maps (``frac_120``); the files take the names of the input
  ``.vtu`` files (``250.vtu`` ...), else ``provenance_<s>.vtu``, and the model
  time when it is known. ParaView opens the ``.pvd`` as a time series.

Running it
----------

From a **terminal**::

    python -m gospl.analyse.provenance \
        --mesh-npz input/mesh.npz:v --cells input/mesh.npz:c \
        --h5dir output/h5 --steps 0:50 \
        --source input/source.npz:rock --basins input/sinks.npz:basin \
        --cu-weights 1,0,0.3 --routing mfd --method auto \
        --out-prefix provenance

From a **Jupyter notebook**, drive the API directly::

    from gospl.analyse.provenance import GosplOutput, ProvenanceTracker
    import numpy as np
    v = np.load("input/mesh.npz")["v"]; c = np.load("input/mesh.npz")["c"]
    src = np.load("input/source.npz")["rock"]
    reader = GosplOutput("output/h5", v)
    t = ProvenanceTracker(v, src, n_classes=int(src.max() + 1), cells=c,
                          basin_id=np.load("input/sinks.npz")["basin"])
    for s in range(51):
        t.step(reader.field(s, "elev"), reader.field(s, "erodep"))
    pct = t.basin_percentages()          # {basin: % per source class}
    frac = t.pixel_fractions()           # per-node composition

Source maps that change through time
------------------------------------

A geological map often changes through the run: plate reconstructions (e.g.
Pandora) give one map per time slice, and the surface geology evolves as units
are exhumed or buried. The tracker follows it with **one tracker for the whole
run whose map is replaced before each step**: fresh bedrock eroded during a
step takes the class exposed then, while sediment deposited earlier keeps the
class it was given and carries it when it is eroded again. Do not run each
step as an independent run: the deposits stored at the start of a step, which
carry this memory, would be lost.

From a terminal, give one map per output step, in time order, with ``--maps``
instead of ``--source``::

    gospl-provenance --mesh-npz mesh.npz:v --cells mesh.npz:c \
        --h5dir run/h5 --steps 0:100 \
        --maps "geology/geol_*Ma.nc" --map-var rock \
        --grid 0.25 --out-prefix prov/rocks

**A run given as .vtu files.** When the run is available as merged VTK files
(one ``.vtu`` per output on the same mesh, for example ``250.vtu`` ...
``1000.vtu``, written from a goSPL run by ``gospl-vtu``, :ref:`outputs_vtu`),
give them with ``--vtu`` instead of ``--mesh-npz``/``--cells``/``--h5dir``: the mesh (points and triangles) comes from the first file, ``elev``
and ``erodep`` from each, and the steps are numbered from the file names (not
alphabetically: ``1000.vtu`` comes after ``999.vtu``; names with decimals such
as ``250.1.vtu`` are ordered by their value and numbered 0, 1, ..., the values
kept in the output as ``step_value``). Only those two arrays are read from each
file, and the results are identical to those from the HDF5 outputs. With the maps stored as an array of the same files::

    gospl-provenance --vtu "run/*.vtu" --maps "run/*.vtu" --map-var geology \
        --grid 0.25 --out-prefix prov/rocks

The per-node results are then on the points of the ``.vtu`` files, in their
order, and ``--vtu-out prov/vtu`` writes them back as ``.vtu`` files with the
same names, to open next to the run in ParaView. On a 1.48M-point global mesh a step takes a few seconds.

**Map formats.** Each map can be

- a **regular NetCDF grid** (``.nc``): the variable ``--map-var`` is sampled at
  each mesh vertex from the *nearest* grid cell, since rock types are
  categories and must never be interpolated
  (:func:`~gospl.analyse.provenance.sample_grid_codes`). A global mesh is
  sampled in longitude/latitude (``--map-x``/``--map-y``, default ``lon``/``lat``;
  a 0 to 360 grid is handled), a flat mesh with the x, y of its vertices in the
  grid's coordinates (``--map-x x --map-y y``);
- a ``.vtu`` file on the run's mesh with a point-data or cell-data array
  ``--map-var`` (cell data, one value per triangle, turned into one class per
  vertex as below);
- an ``.npz`` array ``--map-key`` with **one code per vertex** of the input
  mesh (the ``npdata`` ordering, or the points of the ``.vtu`` files);
- an ``.npz`` array with **one code per triangle** of the input mesh
  (``--map-per-cell``; the triangles of the ``.vtu`` files with ``--vtu``): each
  vertex takes the most common code of the triangles around it (:func:`~gospl.analyse.provenance.cell_to_vertex_classes`).

The codes can be any numbers (e.g. lithology codes of the maps): one lookup
built from all the maps numbers them ``0..K-2`` in increasing order, so a code
keeps its class at every step, and vertices without data (NaN or
``--map-nodata``) get the last class, "other". The lookup is written to
``<prefix>_classes.txt`` and stored in the HDF5 (``class_code``).

**Pairing maps and steps.** Output step ``s`` closes the interval that starts
at output ``s-1``. ``--map-at start`` (default) uses the map of the start of
each interval (map ``s-1`` for the erosion between outputs ``s-1`` and ``s``),
``--map-at end`` the map of its end; with N output steps, ``start`` needs N-1
maps and ``end`` N (the first is skipped). Maps are matched to steps by their
order: by the number in their names when they all have one (``geol_250.nc``
... ``geol_1000.nc``), alphabetically otherwise.

**NetCDF grids.** ``--grid SPACING`` (degrees for a global mesh, e.g. ``--grid
0.25``) also writes ``<prefix>_grids/provenance_<s>.nc`` per step on a regular
grid built with the ``gospl-grid`` machinery
(:func:`~gospl.analyse.provenance.grid_provenance`), in longitude/latitude for a
global mesh and in the mesh x/y otherwise:

=================== ================= ======================================================= ==================================================
variable            dimensions        content                                                 gridding
=================== ================= ======================================================= ==================================================
``rock``            lat, lon          rock class of the map used for the interval             nearest mesh node (classes are never interpolated)
``dominant``        lat, lon          main source class of all the deposit so far (-1: none)  nearest mesh node
``step_dominant``   lat, lon          main source class of the interval's deposit (-1: none)  nearest mesh node
``fractions``       class, lat, lon   share of each source class in all the deposit so far    interpolated, renormalised to sum to 1, NaN without deposit
``step_fractions``  class, lat, lon   the same for the interval's deposit                     as ``fractions``
``distance``        lat, lon          mean transport distance of the deposit (m)              interpolated in the triangles
``deposit``         lat, lon          cumulative deposited thickness (m)                      interpolated in the triangles
=================== ================= ======================================================= ==================================================

The ``class`` dimension carries a ``class_code`` coordinate with the rock codes
of the maps (``<prefix>_classes.txt``), so in xarray the share of code 120 is
``ds.fractions.where(ds.class_code == "120", drop=True)``. ``--grid-latlim``
crops the polar rows (default 89.9). With ``--vtu`` the triangles come from the
``.vtu`` files; with ``--mesh-npz``, ``--cells`` must come from the same file.

In Python, the same loop::

    import glob
    import numpy as np
    from gospl.analyse.provenance import (GosplOutput, ProvenanceTracker,
                                          read_class_maps, vertex_area)
    m = np.load("mesh.npz"); v, c = m["v"], m["c"]
    maps, codes = read_class_maps(sorted(glob.glob("geology/geol_*.nc")), v, c,
                                  var="rock")
    reader = GosplOutput("run/h5", v)
    t = ProvenanceTracker(v, maps[0], len(codes) + 1, cells=c,
                          area=vertex_area(v, c))
    for i, s in enumerate(range(101)):
        t.source_class = maps[max(i - 1, 0)]       # map of the interval's start
        t.step(reader.field(s, "elev"), reader.field(s, "erodep"))
        # t.step_bedrock / t.step_dep / t.step_exported: this step, per class

**Reading the results.** ``rock`` shows the map used at each step;
``step_dominant`` and ``step_frac_class<c>`` where each rock's sediment was laid
down during that step, ``dominant`` and ``frac_class<c>`` the make-up of the
whole deposit so far, ``distance`` how far it travelled. The class budget in
``<prefix>_classes.csv`` gives, per rock type and step, how much was eroded,
deposited, exported and stored: the time series of each rock's fate.

**Caveats.** As for a single map, the tracker sees the net erosion and
deposition between two outputs (not each model step), so a map per output step
is the finest the geology can change; a map that changes between outputs is
seen only at the outputs. The run's outputs must use the same input mesh as
the maps (goSPL keeps its vertices fixed and moves the fields with the plates,
so this holds with plate motion).

Performance
-----------

The flow-graph build is vectorised; the sequential routing sweep is a Numba-JIT
kernel when ``numba`` is available (``pip install "gospl[analysis]"``), several
times faster than pure Python on large meshes for an identical result.

Caveats
-------

- It is a **reconstruction** from the *net* erosion/deposition per *output* step,
  not the compute timestep — sub-step erode-then-redeposit is invisible. Exact
  volumes need the in-model tracer.
- Routing directions are re-derived from the saved filled elevation.
- **Provenance is not prospectivity:** the Cu layer is a fertility-weighted
  detritus proxy (which Cu-fertile sediment lands where), upstream of the
  ore-forming process (hydrodynamic concentration, facies, redox). Combine it
  with grain size (dual lithology) and depositional setting for a favourability
  layer.

.. _prov-inmodel:

In-model provenance tracers
---------------------------

For **conservation-exact, recycling-aware** provenance, goSPL can carry *N*
source-rock classes through its own erosion → transport → deposition →
stratigraphy, generalising the dual-lithology two-fraction machinery (the routed
sub-flux ``vSedF``, the per-layer composition ``stratHf``). Each stratigraphic
layer stores its source composition, so provenance percentages per pixel and per
layer are read directly off the saved stratigraphy — no post-processing
reconstruction. Provenance is a **passive label** (no erodibility / diffusivity /
porosity / sorting feedback), so it simply rides the total-sediment routing.

Enabled by a ``provenance:`` block (requires stratigraphy, ``time: strat``):

.. code:: yaml

    provenance:
        classes: 3                          # number of source-rock classes
        source: ['input/source', 'rock']    # per-vertex int class in [0, classes)
        # uniform: 0                         #   ... or a single class everywhere

(The copper fertility ``cu_weight`` is **not** a model input — it is supplied to
the post-processing :mod:`gospl.analyse.provenance` tool via ``--cu-weights``;
see the *Inputs* table above.)

How it works:

- **State** ``stratP[node, layer, class]`` — the per-class thickness in every
  layer (Σ over classes == the layer thickness ``stratH``), seeded so each
  initial layer and the bedrock carry the node's ``source`` class.
- **Erosion** (``erodeStrat``) splits the eroded sediment by the consumed layers'
  composition; eroded bedrock is attributed to the node's source class.
- **Transport** (``_getSedFlux``) routes each class sub-flux through the same
  upstream-integration operator as the total (linear, so the sub-fluxes sum to
  the total exactly).
- **Deposition** (``deposeStrat``) lays the deposit into the layer composition
  with the arriving (routed) fractions. Each depositing environment gets a
  spatially-resolved source mix:

  - **Marine** — the per-class sediment delivered to the sea is routed through
    the clinoform cascade *and* carried by the face fluxes of the marine
    diffusion (``_distOcean`` + ``_carryColumns``; implicit upwind, each face
    takes the composition of the cell it leaves; before 2026-12-10 the classes
    were diffused separately with ``_diffuseProvTracers``, which left them
    behind where the seafloor slope moved the deposit, and which the ``ts``
    marine solver still uses), so each offshore cell carries the
    source that actually drained to it rather than an ocean-wide average
    (``_marineProvFraction``).
  - **Continental pit / lake** — each depression keeps its cascade-retained mix,
    tracked through the overspill so downstream-lake chains stay exact
    (``_pitProvFraction``).
  - **Hillslope creep** — a creep deposit takes the flux-weighted eroded
    composition of its higher (donor) neighbours (``_hillslopeProvFraction``);
    locally-derived deposits with no eroding upslope neighbour fall back to the
    in-situ bedrock source class.

  A depositing node left with no arriving composition falls back to its bedrock
  source class, and every depositing node is renormalised so the layer is
  exactly partitioned (no missing-source cells).
- **Sediment made in the sea** — with carbonate production (``carbonate:``)
  or pelagic rain (``pelagic:``) on, one class is added after the user's
  (index ``classes``, ``provMarine``): the reef framework, the loose carbonate
  routed in the sea and the pelagic carbonate and hemipelagic clay (settled or
  resuspended) are recorded in it. It has no source region, so it is deposited
  but never eroded from bedrock, and the user classes keep their eroded /
  deposited balance (before, the carbonate took the composition of the river
  load or of the bedrock under it). ``stratP`` then has ``classes + 1``
  columns.
- **Advection, compaction & I/O** — ``stratP`` is advected with the pile under
  horizontal tectonics, rescaled by ``getCompaction`` when burial compacts the
  layer (compaction is composition-neutral), and written to / restored from the
  stratal HDF5 (the ``stratP`` dataset).

**Conservation** is structural: ``stratP`` partitions ``stratH`` exactly for any
number of sources — with a single source every layer stays 100 % that class. All
three sinks (marine, pit/lake, hillslope) carry a spatially-resolved delivered
source mix; the recorded composition matches the eroded supply to ~1e-6 and the
per-class partition stays machine-exact.

.. note::

    The **standalone** tool (above) and the **in-model** tracers answer the same
    question from opposite ends: the standalone post-processes an existing run
    (flexible, approximate, no re-run); the in-model tracers are exact and
    recycling-aware but require running with ``provenance:`` enabled.
