.. _inputfile:

==============================
Required input file parameters
==============================

.. contents:: On this page
   :local:
   :depth: 1


.. note::

  Input files for  goSPL are based on `YAML`_ syntax.
  The YAML structure is shown through indentation (one or more spaces) and sequence items are denoted by a dash.


Initial mesh definition and simulation declaration
---------------------------------------------------

.. grid:: 1
    :padding: 3

    .. grid-item-card::  
        
        **Declaration example**:

        .. code:: yaml

            name: Description of your simulation run

            domain:
                npdata: ['input/mesh','v','c','z']
                flowdir: 5
                bc:'ofof'
                fast: False
                seadepo: True
                nperodep: 'input/erodep20Ma'
                npstrata: 'input/sed20Ma'
                advect: 'iioe2'

        The following parameters are **required**:

        a. the initial spherical or 2D surface mesh ``npdata`` (**.npz** file). This file contains the following keys: ``v`` the mesh vertices coordinates, ``z`` the vertice elevations, ``c`` the mesh cells. **No vertex may have more than 12 neighbours**: goSPL's finite-volume neighbour tables are fixed at 12 slots per vertex, and a mesh that exceeds it is rejected at start-up with an explicit error rather than being silently truncated. Near-uniform Delaunay meshes (icosahedral refinement, `jigsaw`, `stripy`) stay well under that limit; a strongly refined or hand-edited triangulation may not. goSPL also checks the finite-volume (Voronoi) area of every node at start-up: a node whose area cannot be built (a degenerate triangle) or is below a millionth of the mean area stops the run with an error that lists the first such nodes (input-mesh index and coordinates).
        b. the flow direction method to be used ``flowdir``: the number of downstream receivers of each node, an integer from 1 (single flow direction, SFD) up to the number of neighbours (multiple flow direction, MFD; default 8)

        The planet geometry defaults to **Earth** but can be overridden to model another body (both optional): ``radius`` is the planet radius in metres (default ``6378137.0``) used for the spherical-mesh geometry, and ``gravity`` is the surface gravity in m/s\ :sup:`2` (default ``9.81``) used by the flexural-isostasy solver. For example a Mars run would set ``radius: 3389500.0`` and ``gravity: 3.71``.

        In addition the following optional parameters could be set:

        c. boundary conditions (``bc``) when not running a global model: a 4-character string, one per edge in the order **north, east, south, west** (N at ``y = ymax``, E at ``x = xmax``, S at ``y = ymin``, W at ``x = xmin``). Each character is:

           - ``o`` — **open**: a deep base-level outlet (the edge is held below sea level); water and the sediment it carries drain out across it.
           - ``f`` — **fixed**: a base-level outlet at the natural edge elevation; flow and sediment still leave the domain there (this is *not* a no-flux wall).
           - ``w`` — **wall**: a true no-flux wall; flow is contained and sediment deposits against the edge instead of draining out.

           Digits are also accepted: ``0`` is read as ``o`` (open) and ``1`` as ``f`` (fixed). The default is ``'oooo'``. For example ``'ofof'`` opens north/south with fixed east/west; ``'wfwf'`` walls north/south with fixed east/west.

           .. note::

              The ``w`` (wall) boundary contains flow, and deposits the sediment that reaches the closed edge. A domain that is *fully* enclosed by walls (no ``o``/``f``/marine exit anywhere) conserves sediment over a single step, but **not** indefinitely once its basins fill: goSPL's spill-based sediment cascade cannot aggrade a fully-closed basin (it assumes excess always spills toward an outlet). Combine walls with at least one ``o``/``f`` edge (or a marine area) for a fully mass-conserving long run.
        d. the ``fast`` key allows you to run a model without applying any surface processes on top. This is used to check your input files prior to run your simulation with all options. By default it is set to *False*.
        e. ``seadepo`` performing marine deposition or not. By default it is set to *True*.
        f. to start a simulation using a previous erosion/deposition map use the ``nperodep`` key and specify a file (**.npz** format with the erosion deposition defined with the key ``ed``) containing for each vertex of the mesh the cumulative erosion deposition values in metres. 
        g. to start a simulation using an initial stratigraphic layer use the ``npstrata`` key (**.npz** file) and specify a file containing for each vertex of the mesh the stratigraphic layer thickness ``strataH``, the elevation at time of deposition ``strataZ``, and the porosities of the sediment ``phiS``. An optional ``stratK`` key (same ``(mesh_points, init_layers)`` shape) may be provided to impose a **per-layer erodibility multiplier**. When the layer is exposed at the surface, the effective SPL erodibility becomes ``K * stratK`` where ``K`` is the value declared in the ``spl`` block. Values ``< 1`` model softer-than-default bedrock; values ``> 1`` model more resistant lithologies; the default (key absent, or value ``1.0``) keeps the SPL behaviour unchanged. Sediment eroded from such a layer and re-deposited downstream loses the multiplier and reverts to ``1.0`` (i.e. the YAML-default ``K``).

        h. when dual lithology is enabled (``strata: dual: True``), two further optional keys (same ``(mesh_points, init_layers)`` shape) let each initial layer carry its **own per-vertex coarse/fine composition**: ``strataHf`` is the fine-fraction bulk thickness of each layer (so the coarse thickness is ``strataH - strataHf``, and the per-layer fine fraction is ``strataHf / strataH``), and ``phiF`` is the per-layer fine porosity. Because both arrays are indexed by vertex **and** by layer, the initial sand/mud distribution can vary freely across the mesh and with depth (see the per-vertex recipe in the note below). ``strataHf`` is clamped to ``[0, strataH]`` on load; if it is absent the initial column is all-coarse (a rank-0 warning is printed under dual lithology), and if ``phiF`` is absent it defaults to the fine surface porosity ``phi0f``. These keys are ignored (with a warning) when dual lithology is off. The required fields (``strataH``/``strataZ``/``phiS``) and the shape consistency of every layer array are validated on load, so a missing field or a mismatched shape stops the run with a clear error rather than failing cryptically later. Running with ``-v`` prints a one-line summary of the stratigraphy setup (mode, compaction curves, layer count, whether a per-vertex composition was supplied, and the bedrock-floor model).
        i. ``advect`` define the advection scheme used when applying horizontal displacements. Choices are ``upwind``, ``iioe1``, ``iioe2`` and ``interp``  (go to the technical `information <../tech_guide/tecto.html#horizontal-advection>`_ in the documentation for more information).
        j. ``interp_remap`` (optional, only with ``advect: 'interp'``, a number of mesh spacings > 0) applies each tectonic event's displacement in remaps of about this many mesh spacings instead of once at the end of the event. The remap interval is the whole number of time steps (at least one) over which the event's fastest node moves ``interp_remap`` spacings (printed with ``-v``); if that interval is as long as the event, the event is applied once at its end. With this key the interpolation always uses **barycentric weights** in the displaced mesh triangles (inverse-distance weights only where no displaced triangle covers a node), so regions moving slower than the fastest nodes, where the velocity varies in space, also move at their own speed. **Use** ``interp_remap: 1`` **whenever horizontal motion should carry the drainage**: in the lateral-motion test of the technical guide, remaps of 0.5 to 5 spacings moved the valleys by the imposed 4 km, while remaps of a tenth of a cell smoothed them away and the per-step Eulerian schemes lost them.

           **Example.** A 200 m mesh moved east at up to 4 mm/yr for 1 Myr, with ``dt = 5`` kyr. ``interp_remap`` goes in the ``domain`` block; the motion itself is a ``tectonics`` event with ``hdisp`` (rates in m/yr, one row per mesh vertex, here ``(0.004, 0, 0)``):

           .. code:: yaml

               domain:
                   npdata: ['data/mesh','v','c','z']
                   advect: 'interp'
                   interp_remap: 0.5     # remap every ~half mesh spacing

               time:
                   start: 0.
                   end: 1.e6
                   dt: 5.e3

               tectonics:
                 - start: 0.
                   end: 1.e6
                   hdisp: ['data/mesh','h']   # (vx, vy, vz) in m/yr
                   upsub: ['data/mesh','t']   # optional uplift rate (m/yr)

           goSPL then computes, at the start of the event, ``nstep = round(interp_remap × Δx / (v_max × dt))`` = round(0.5 × 200 / (0.004 × 5000)) = 5 steps, i.e. a remap every ``tsub = 25`` kyr. The surface is remapped at 25, 50, 75, … , 1000 kyr (40 remaps), each moving every node by ``v × 25 kyr`` (100 m for the fastest ones), at the start of the step that begins at that time, so the output written at that time already shows the moved surface. ``Δx`` is the square root of the mean cell area and ``v_max`` the largest speed of the event. With ``interp_remap: 1`` it would be every 50 kyr (20 remaps of 200 m); without the key, a single remap of 4 km at 1 Myr. When ``interp_remap × Δx`` is covered in less than one step (fast plates, long ``dt``), the interval is one step and each remap moves more than requested; run with ``-v`` to see the interval actually used (e.g. ``Plate interpolation remapped every 25000 yr (0.50 mesh spacings)``).
        k. ``reuseflow`` (optional, default *False*, only with deposition on, ``nodep: False``): when *True*, the sediment is routed with the flow directions, depressions and discharge of the flow accumulation done at the start of the step, before the river incision, as FastScape does, instead of a second flow accumulation on the eroded surface. This removes one of the two flow accumulations of each step (on a 500,000-node margin on 4 ranks, 1.255 to 1.081 s a step, -14 %). The volumes are unchanged to within a few tenths of a percent, but the sediment follows the drainage of the start of the step: after one step on that margin the deposits differed from the default by 0.18 m rms in the sea (2.5 % of the deposit, the same as a 1 % change of the erodibility ``K``) and 0.07 m on land. The discharge written to the outputs is then the one of the start of the step. Use it for exploratory or long runs where the speed matters more than the exact pathway of a step's sediment.

.. warning::

  It is worth noting that all the input files require to run a goSPL simulation must be defined as numpy zip array (**.npz**). This allows to directly and efficiently load the dataset during initialisation. This is specially efficient when running large models. 
  
.. note::

  It is also possible to have only one **.npz** file containing the required keys. For example you could set an input file containing the following keys: ``v`` the mesh vertices coordinates, ``z`` the vertice elevations, ``c`` the mesh cells, and ``ed`` the erosion deposition node values and call it for both the ``npdata`` and ``nperodep`` parameters.

.. note::

  **Setting a per-vertex initial coarse/fine distribution (dual lithology).**
  To prescribe how sand (coarse) and mud (fine) are distributed across the mesh
  at the start of a dual-lithology run, build the ``npstrata`` file with the
  optional ``strataHf`` (and ``phiF``) arrays alongside the mandatory
  ``strataH``/``strataZ``/``phiS``. Every array is shaped
  ``(mesh_points, init_layers)`` — one row per global mesh vertex, one column
  per initial layer (deepest layer first). The per-vertex, per-layer fine
  fraction is simply ``strataHf / strataH``:

  .. code-block:: python

     import numpy as np

     mpoints, nlayers = mesh_vertices, 3
     strataH = np.full((mpoints, nlayers), 50.0)          # 50 m thick layers
     strataZ = np.zeros((mpoints, nlayers))               # deposition elevation
     phiS    = np.full((mpoints, nlayers), 0.49)          # coarse porosity

     # Per-vertex fine fraction (e.g. muddier basin centre, sandier margins):
     fine_frac = my_spatial_fine_fraction(mpoints, nlayers)   # in [0, 1]
     strataHf  = fine_frac * strataH                          # fine bulk thickness
     phiF      = np.full((mpoints, nlayers), 0.63)            # fine porosity

     np.savez("input/init_strata",
              strataH=strataH, strataZ=strataZ, phiS=phiS,
              strataHf=strataHf, phiF=phiF)

  Reference it with ``npstrata: 'input/init_strata'`` and enable
  ``strata: dual: True``. Add ``strata: bedrock_sentinel: True`` to place a
  dedicated, infinite bedrock reservoir (composition ``bedrock_coarse_frac``)
  *beneath* these finite layers, so erosion that exhumes the whole initial pile
  then taps bedrock rather than the deepest supplied layer.


.. _fillpits:

Conditioning the initial topography (optional)
-----------------------------------------------

goSPL does **not** need a depression-free input mesh: it fills depressions
internally at every step (see :ref:`dep`) and deliberately keeps the *unfilled*
surface as the real elevation, so lakes and endorheic basins are physical
features of the run rather than defects. Pre-filling the input is therefore an
explicit change of initial condition, not a fix, and it is worth doing only when
you actually want a drainage-consistent starting DEM, for instance to remove the
interpolation artefacts of a resampled global dataset, or to clear a wide,
nearly flat pocket that would otherwise pond for the whole simulation (the
``[flow] downstream cascade stalled …`` case discussed in :ref:`flow`).

The helper ``scripts/fill_mesh_pits.py`` does this on the ``npdata`` file
directly, using the same priority-flood + :math:`\mathrm{\epsilon}` kernel the
model runs internally::

    # global mesh, ocean as the base level
    python scripts/fill_mesh_pits.py input/mesh.npz -o input/mesh_filled.npz \
        --sea-level 0. --check

    # planar mesh, domain edges as outlets, with a physical increment
    python scripts/fill_mesh_pits.py input/flat.npz -o input/flat_filled.npz \
        --borders --backend python --epsilon 1.e-4 --check

It reports how many nodes were raised, the maximum fill thickness and (with
``--check``) the number of interior sinks before and after, then writes a new
**.npz** with every other array preserved. Use ``--out-key zfill`` to add the
filled field alongside the original elevation instead of replacing it.

``--check`` is also useful on its own, as a diagnostic. Interior sinks are the
cells with no strictly lower neighbour, which are what seed the flat routing
that can make the flow operator singular over a large block and abort a run
with an un-drained-region message (see :ref:`flow`). A count in the tens of
thousands says the input topography is the problem rather than the solver.

Keeping the real basins
^^^^^^^^^^^^^^^^^^^^^^^^

Filling everything is rarely what you want on a continental mesh: it deletes
genuine endorheic basins along with the artefacts. Three limits restrict the
fill to the small depressions, and a depression exceeding **any** limit given
is left at its original elevation:

- ``--max-depth`` metres, the deepest fill in the depression,
- ``--max-volume`` m\ :sup:`3`, the fill volume it would take,
- ``--max-cells``, how many cells it spans.

Every depression is measured and the three largest are printed even when no
limit is set, so a first run tells you where to put one:

.. code-block:: none

    depressions filled: 1336
      largest #1: depth 199.967 m, volume 3.988e+06 m3, 9 cells
      ...
    kept 18 depression(s) unfilled (220 cells, 6.997e+07 m3 of fill not applied)

Reverting is exact and local: a kept basin returns to its input elevation, and
everything else is bit-identical to the unrestricted fill, because each other
depression's fill level was fixed by its own spill path. The kept basins do of
course remain sinks, so ``--check`` will report them afterwards; that is the
point of keeping them.

.. note::

  A depression is measured as a connected component of the raised cells, so
  two depressions that become contiguous once filled (a small pit spilling
  into a large basin) are measured together as one. That errs toward keeping
  the pair, which is the safe direction here. Cell areas use the barycentric
  dual (a third of each incident triangle) rather than the Voronoi areas goSPL
  builds internally; on a near-uniform Delaunay mesh the two agree to within a
  few percent, well inside what a volume threshold needs.

Geometric drainage on a filled flat
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Flow accumulation computed over a filled flat often shows obviously artificial
patterns: parallel bands, or a fan radiating from one point. That is inherent
to Priority-Flood + :math:`\mathrm{\epsilon}`. The increment is applied in the
order the flood reached each cell, so the resulting surface descends along the
flood tree, which spreads outward from the flat's spill point and has nothing
to do with the surrounding terrain.

**Changing** ``--epsilon`` **does not help.** It rescales that gradient without
reshaping it, so the flow directions are unchanged: measured over four orders
of magnitude (:math:`\mathrm{10^{-6}}` to :math:`\mathrm{10^{-2}}` m), every
flow direction on a test flat was identical and the fill surfaces correlated to
1.000000.

``--flat-resolve`` replaces the flood-order gradient with Garbrecht & Martz
(1997), which combines two distance fields across each flat, one measured from
the cells where water enters (touching higher ground) and one to the cells
where it leaves (touching lower ground). The flat then drains toward its outlet
while tilting away from its inflow rim, so the pattern is set by the terrain
around the flat rather than by the flood order::

    python scripts/fill_mesh_pits.py mesh.npz -o mesh_filled.npz \
        --sea-level 0. --flat-resolve --epsilon 1.e-4 --check

``--epsilon`` then sets the resolved gradient rather than the flood increment,
and ``--flat-tol`` (default :math:`\mathrm{10^{-6}}` m) is the elevation window
within which cells count as one flat.

Be clear about what this buys. It removes the *geometric* signature and orients
the flow using real information, and on a large flat it also concentrates the
drainage into channels (peak drainage area rose 73 % on a 610-cell test flat).
On a small flat it mostly just changes which cells carry the flow. It cannot
invent real drainage: on a flat that exists only because the source data was
clipped or NODATA-filled, every pattern is fabricated, and fixing the source
data beats any flat-resolution algorithm.

Checking the result: flow accumulation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``--flow-accum`` computes steepest-descent flow accumulation, the number of
cells draining through each cell, directly on the filled surface and stores it
in the output file. It is the quick way to see whether the drainage looks sane
before committing a mesh to a simulation::

    python scripts/fill_mesh_pits.py mesh.npz -o mesh_filled.npz \
        --sea-level 0. --flat-resolve --flow-accum

The array lands under ``flowacc`` (``--flow-accum-key`` to rename), so it can
be read straight back for plotting::

    import numpy as np
    d = np.load("mesh_filled.npz")
    acc = d["flowacc"]                  # upstream cell count per vertex
    plt.tripcolor(d["v"][:, 0], d["v"][:, 1], d["c"], np.log10(acc))

Use ``--flow-accum-area`` to accumulate cell area in m\ :sup:`2` rather than a
count. It is fast: a few seconds on a ten-million-node mesh with ``numba``
installed, and the topological sweep falls back to pure Python without it
(2.3 s versus 0.1 s at 11.5M cells, measured), the same ``auto`` contract the
analysis tools use.

.. note::

  This is **single-flow-direction**, while goSPL routes multiple directions, so
  it is a mesh QC view rather than a preview of the model's discharge. SFD is
  the better choice here precisely because it concentrates flow into single
  threads, which makes an artificial drainage pattern on a filled flat obvious
  instead of smearing it out.

.. note::

  Two properties are guaranteed and regression-tested
  (``test_flat_resolve_is_sink_free_and_reshapes_drainage``): resolution never
  lowers a cell, and it never leaves a cell without a lower neighbour. The
  second is easy to lose. A flat's rise is capped at half the smallest
  elevation gap to *any* neighbouring flat, in both directions, so that two
  stacked flats cannot climb into each other; and the fill underneath keeps a
  token increment, because on an exactly-zero-increment fill a basin can come
  out precisely level with the ground it drains through, leaving the way out
  unrecoverable from the surface.

A priority-flood needs outlets, and the three ways of declaring them are:

- ``--sea-level Z``: every node strictly below ``Z`` is an outlet. This is the
  model's own seeding (it uses ``sealevel + oFill`` for the marine routing
  surface).
- ``--borders``: the mesh hull nodes, detected as the edges that belong to a
  single triangle. The natural choice for a planar mesh.
- ``--outlets IDS``: explicit node indices, from a ``.npy`` file or a comma
  separated list.

Outlets are never raised, whichever mode is used, so a closed basin that dips
below ``--sea-level`` remains a sink by construction. ``--outlet-mode`` then
sets what an outlet means to the cells above it: ``elevation`` (default) seeds
the flood at each outlet's own height, the classic DEM convention in which an
interior cell must be raised over the rim before it can drain; ``absorbing``
treats outlets as bottomless, which is what goSPL itself does on a planar mesh
because flow leaves an open or fixed edge regardless of its elevation.

.. warning::

  **Choose the increment to match how the result is stored.** The default
  ``fortran`` backend is the model's own kernel and raises each cell by one
  floating-point ULP, which is about :math:`\mathrm{10^{-13}}` m at an
  elevation of 1000 m. That is enough to order a descent inside a double
  precision calculation, which is all the model needs, but it does **not**
  survive being written at lower precision: rounding a ULP-filled surface to
  float32 restores essentially every depression it removed. When the filled
  elevation is written to disk and read back, use ``--backend python`` with a
  physical ``--epsilon`` (``1.e-4`` m is ample), and keep the array in
  ``float64``. The two backends agree on which cells are depressions; they
  differ only in the size of the increment.


Setting model temporal evolution
--------------------------------

.. grid:: 1
    :padding: 3

    .. grid-item-card::  
        

        **Declaration example**:

        .. code:: yaml

            time:
                start: -20000000.
                end: 0.
                dt: 250000.
                tout: 1000000.
                rstep: 25
                strat: 500000.

        ``time`` is also a required component of every input file. The following parameters are needed:

        a. ``start`` is the model start time in years,
        b. ``end`` is the model end time in years,
        c. ``dt`` is the model internal time step (the approach in goSPL uses an implicit time step).
        d. ``tout`` is the output interval used to create model outputs.

        The following parameters are **optional**:

        e. to restart a simulation use the ``rstep`` key and specify the **output** number to restart from (the run continues from time ``start + rstep * tout``, in the same output folder; the outputs can be read on another number of processors). To restart at any time, not only at an output, see the checkpoints of :ref:`running_restart`.
        f. ``strat`` is the stratigraphic timestep interval used to update the stratigraphic record.


.. important::

  In cases where the specify ``dt`` and ``strat`` parameters are greater than ``tout``, they will automatically be rescaled to match with the output interval. When turned-on the stratal records will be output at the same time as the output ones, but the file will potentially contain multiple stratigraphic layers per output if ``tout`` is a multiple of ``strat``.

Output folder definition
-------------------------

.. grid:: 1
    :padding: 3

    .. grid-item-card::  
        
        **Declaration example**:

        .. code:: yaml

            output:
                dir: 'forward'
                makedir: False

        Finally, you will need to specify the output folder, with 2 possible parameters:

        a. ``dir`` gives the output directory name.

        The following parameter is **optional**:

        b. the option ``makedir`` gives the ability to delete any existing output folder with the same name (if set to *False* - default value) or to create a new folder with the given `dir` name plus a number at the end (*e.g.* outputDir_XX if set to *True* with XX the run number). It allows you to avoid overwriting on top of previous runs.

.. _`YAML`: https://circleci.com/blog/what-is-yaml-a-beginner-s-guide/
