.. _optfile2:


==============================
Tectonic related parameters
==============================

.. contents:: On this page
   :local:
   :depth: 1


Tectonic forcing parameters
----------------------------

.. grid:: 1
    :padding: 3

    .. grid-item-card::  
        
        **Declaration example**:

        .. code:: yaml

            tectonics:
                - start: -20000000.
                  end: -19000000.
                  upsub: ['data/uplift20Ma','t']
                - start: -18000000.
                  end: -17000000.
                  upsub: ['data/uplift18Ma','t']
                  hdisp: ['data/hdisp18Ma', 'hxyz']

        It defines the tectonic forcing conditions from a sequence of events defined by a starting and ending time (``start`` and ``end``) and either a vertical rate only forcing (*e.g.* uplift and/or subsidence defined with ``upsub``) or a fully 3D displacement rate ``hdisp``. **These displacement rates are set in metres per year**. 

        .. important::

          For horizontal advection the user needs to define the ``advect`` key in the ``domain`` `section <../user_guide/inputfile.html#initial-mesh-definition-and-simulation-declaration>`_ of the input file. The advection scheme could either be ``upwind``, ``iioe1``, ``iioe2`` or ``interp``  (go to the technical `information <../tech_guide/tecto.html#horizontal-advection>`_ in the documentation for more information). 


.. important::

  Here again, these forcing files are defined as numpy zip array (**.npz**). These files use specific keys to identify the tectonic forcing that are specified by the user in the input file. For vertical only condition, the displacements (in m/yr) is a **1D vector** with values on each node of the grid. For the horizontal condition, the key is a **3D array** containing the displacement rates along the x, y and z axis (in m/yr). When the horizontal advection is for 2D grids, the provided displacements also need to be in 3D but with the third dimension set to 0.0.

Volcanic emplacement
^^^^^^^^^^^^^^^^^^^^

An event may also lay down volcanic material (lava flows, ignimbrites, volcanic edifices) with ``volcanic``, a map of the **thickness in metres** emplaced over the event, and optionally its density ``volcanic_density`` (kg/m³, default 2800):

.. code:: yaml

    tectonics:
        - start: -2.e6
          end: -1.5e6
          volcanic: ['data/volc_unit1', 'th']
          volcanic_density: 2700.
        - start: -1.e6
          end: -0.8e6
          volcanic: ['data/volc_unit2', 'th']

The thickness is added to the surface uniformly in time between ``start`` and ``end`` (a time step that straddles an end gets its share, so the total is the map whatever ``dt``), like an ``upsub`` rate of ``thickness / (end - start)``. The difference with ``upsub`` is the flexure: imposed uplift and subsidence are taken as already compensated and never load the plate, while the volcanic material does, as a load ``thickness × volcanic_density × g`` (with ``flexure`` on; see the technical `information <../tech_guide/tecto.html#flexural-isostasy>`_). Its later erosion unloads the plate as any erosion does, at the ``rhoc`` of the ``flexure`` block: set ``rhoc`` close to ``volcanic_density`` when the volcanic pile is a large part of what is eroded. Several events may overlap, an event may combine ``volcanic`` with ``upsub`` and ``hdisp``, and negative values of a map are ignored. When the tectonic rates are set from a coupled code (``setTectonics``), the ``tectonics`` events of the input, ``volcanic`` included, are ignored.

By default the material joins the surface as bedrock: it erodes with the bedrock erodibility and no stratigraphic layer records it. Four optional keys of the event give it its own properties:

.. code:: yaml

    strata:
        dual: True
        lithologies:
          - {name: basalt, size: coarse, phi0: 0.0, z0: 1000., k_factor: 0.5,
             diff_factor: 0.5, bedrock_frac: 0.0}

    provenance:
        classes: 3
        map: ['data/rock_classes', 'c']       # classes 0 and 1: the basement

    tectonics:
        - start: -2.e6
          end: -1.5e6
          volcanic: ['data/volc_unit1', 'th']
          volcanic_density: 2900.
          volcanic_lithology: basalt          # recorded as this lithology
          volcanic_K: 0.2                      # erodibility multiplier while in place
          volcanic_class: 2                    # provenance (rock) class
          volcanic_pool: [0.0, 0.3]            # weatherable fraction per geochemistry species

- ``volcanic_lithology``: the material is laid in the stratigraphic layer of the time of emplacement as this lithology (one of ``strata: lithologies``, or ``coarse``; needs ``strata: dual: True``). The lithology sets its porosity (``phi0: 0.`` for rock that does not compact), its erodibility factor ``k_factor`` and diffusivity factor ``diff_factor``. Erosion then removes the most recent layers first (the volcanics are buried by later sediment and exhumed by its erosion), and the eroded volcanic material travels and deposits as that lithology (volcaniclastic sediment), with the same ``k_factor``.
- ``volcanic_K``: an erodibility multiplier of the volcanic rock while it is in place (the layer's ``stratK``; needs ``volcanic_lithology``). It does not follow the eroded material, so a resistant lava can have a low ``volcanic_K`` while the lithology's ``k_factor`` describes its reworked sediment. Sediment deposited in the same stratigraphic layer is averaged with it by thickness: choose a ``strat`` interval short enough to separate the volcanic units from the sediment between them.
- ``volcanic_class``: the provenance class of the material (needs ``provenance`` and ``volcanic_lithology``; without it the material takes the bedrock class of the node), so its sediment is traced from source to sink. Give the volcanics a class of their own (``classes`` one more than the basement classes).
- ``volcanic_pool``: one value per species of the groundwater geochemistry (``groundwater: geochem:``), the volume of each species released by the complete weathering of one volume of the rock; ``thickness × cell area × value`` is added to the species' weatherable pool where the material is emplaced.

With ``volcanic_class`` and the geochemistry's ``weatherability_from: surface_class``, the ``weatherability_by_class`` tables set what the volcanic surface releases while it is exposed (for example silica and alkalinity from a basalt) and what it stops releasing when it is buried or eroded away.

.. note::

  There is no requirement to impose continuous tectonics forcing and you might chose to have periods without displacement by making discontinuous events using the ``start`` and ``end`` keys. An event may also carry no map at all (only ``start`` and ``end``), for instance to stop the motion after a plate stage; such an event leaves both vertical and horizontal displacements off for its duration. Between the ``end`` of an event and the ``start`` of the next, and after the ``end`` of the last event, there is no displacement either. (Until December 2026 an event went on until the next one started, and the last one until the end of the run: an ``upsub`` rate kept raising the surface through a gap. Runs with gaps between their events, or a last event ending before the run, change.)

.. note::

  On a **cyclic** (periodic) 2D model the mesh is a cylinder, but ``hdisp`` is still given in the flat frame, ``(vx, vy, 0)`` in m/yr: goSPL maps it around the cylinder so that fields wrap across the periodic seam.

.. note::

  When applying horizontal displacement using the ``interp`` scheme (mainly used in global simulation to represent plate movements), the horizontal movements are performed at the end of the period (i.e., at the specified ``end`` time), unless ``domain: interp_remap`` is set: the displacement is then applied in remaps of about ``interp_remap`` mesh spacings through the period (the interval is a whole number of time steps, printed with ``-v``). In the other cases, the horizontal displacement is done at every timestep (specified by ``dt``).

  With every scheme, the horizontal motion moves the surface fields (elevation, cumulative erosion/deposition, flexure, soil) **and**, when stratigraphy is recorded, the stratigraphic layers with all their properties (thickness, elevation at deposition, porosity, ``stratK``, and the dual-lithology, provenance and duricrust records when those options are on). See the technical `information <../tech_guide/tecto.html#horizontal-advection>`_ for how the layers are moved and its limitations.


.. Plate forcing parameters
.. ----------------------------

.. Alternatively to the horizontal advection velocity rates proposed in the previous section, one might use the following approach where the plate advection parameters required for interpolation are already set. 

.. .. note::
..     This approach does not need to build a `SciPy cKDTree <https://docs.scipy.org/doc/scipy/reference/generated/scipy.spatial.cKDTree.html>`_ to perform the inverse weighting distance interpolation as the neighborhing fields are already pre-calculated.


.. .. grid:: 1
..     :padding: 3

..     .. grid-item-card::  
        
..         **Declaration example**:

..         .. code:: python

..             plates:
..                 - start: -20000000.
..                   plate: 'plate20Ma'
..                   upsub: 'vdisp20Ma'
..                 - start: -15000000.
..                   plate: 'plate15Ma'
..                   upsub: 'vdisp15Ma'
..                 - start: -10000000.
..                   plate: 'plate10Ma'
..                   upsub: 'vdisp10Ma'

..         Plate related horizontal displacements ``plate`` are performed at specified ``start`` time whereas vertical displacements (``upsub``) are done at ``dt`` intervals. Like above, the ``upsub`` are set in metres per year. Both files are numpy zip arrays (**.npz**) and require specific keys. 

..         .. important::

..             1. For the plate advection information file ``plate``:
..                 - ``clust``: the cluster of nodes used for interpolation,
..                 - ``cngbh`` the indices of the nodes in the considered cluster neighborhood,
..                 - ``dngbh`` the distances between the advected nodes and the mesh,
..                 - ``ingbh`` the nodes that remain at the same position after advection.
..             2. For the vertical displacements mesh ``upsub``:
..                 - ``t`` the uplift/subsidence tectonic rates,
..                 - ``z`` the paleo-elevation values 

..             There is no requirement to impose both of these files and in the ``upsub`` mesh you can specify either ``z`` or ``t`` or both. If you do define ``z`` then your simulation is forced to fit with the paleo-elevation values.


Flexural isostasy definition
-----------------------------------

This function computes the flexural isostasy equilibrium based on topographic change. It accounts for flexural isostatic rebound associated with erosional loading/unloading, solving the thin-elastic-plate biharmonic equation
:math:`D\,\nabla^4 w + \Delta\rho\,g\,w = q` with :math:`D = E\,T_e^3/[12(1-\nu^2)]`.

goSPL provides two solvers, selected by ``method``:

- ``'fem'`` (**flat / 2D models, default**) — a parallel finite-volume biharmonic solve **directly on the unstructured mesh**: no regular grid, no gather-to-root, no external dependency, and spatially-varying elastic thickness handled in a single linear solve. This is the only flat-model solver (it replaced the former ``'FD'`` and ``'FFT'`` approaches; those keys are no longer accepted).
- ``'global'`` — a spherical-harmonic solve for global (sphere) models, run serially on the root rank.

.. grid:: 1
    :padding: 3

    .. grid-item-card::

        **Declaration example** (flat / 2D model):

        .. code:: yaml

            flexure:
              method: 'fem'
              thick: 30.e3
              rhoc: 2300.0
              rhoa: 3300.0
              young: 65e9
              nu: 0.25
              bcN: "Mirror"
              bcE: "0Slope0Shear"
              bcS: "Mirror"
              bcW: "0Slope0Shear"
              solver: mumps        # optional: 'mumps' (default) | 'superlu_dist'

        where:

        a. ``method``: ``'fem'`` for flat/2D models or ``'global'`` for global (spherical) models. Optional: without it the method follows the mesh (``'fem'`` on a flat mesh, ``'global'`` on a sphere); a method set for the other kind of mesh stops at start-up with a message.
        b. ``thick`` effective elastic plate thickness :math:`T_e` in m (uniform; spatially/temporally variable :math:`T_e` is set with the ``temap`` key below).
        c. ``rhoc`` sediment/crust (load) density in kg/m³,
        d. ``rhoa`` asthenospheric (mantle) density in kg/m³,
        e. ``young``  Young's Modulus in Pa,
        f. ``nu`` Poisson ratio,
        g. ``bcN``, ``bcE``, ``bcS``, ``bcW`` North, East, South and West boundary conditions (``'fem'`` only — see the boundary-condition note below).
        h. ``solver`` (``'fem'`` on several processors only): the parallel direct solver of the plate equation, ``mumps`` (default) or ``superlu_dist``. MUMPS schedules its work dynamically, so two identical runs on several processors differ by about 4e-9 m of deflection; a run with deposition can amplify that to visible differences after a few steps, as it amplifies any round-off. ``superlu_dist`` reproduces the same run to about 2e-13 m, at about 3 times the flexure time and 1.3 GB more memory per processor (500,000-node mesh on 4 processors). One processor is always reproducible.

        The following keys apply to **both** methods:

        h. ``interval``: apply flexure only every ``interval`` goSPL steps, accumulating the load in between (default ``1`` = every step). The elastic response is instantaneous, so this only coarsens the temporal resolution of the loading history. (Until December 2026 the ``upsub`` uplift of every step but the first of an interval was counted as a load; it no longer is, as with ``interval: 1``. Until 2026-12-10 the ice load of the glacial model counted only the last step's change of ice of an interval, and ice that melted away did not unload the plate; the whole interval's change is now loaded.)

        The load is the change of the surface by erosion and deposition (density ``rhoc``), the ice (``ice:``, 910 kg/m³) and the volcanic material of the ``tectonics`` events (``volcanic``, its own density). The imposed vertical motion (``upsub``) is not a load.

        For the ``'global'`` ``method`` (spherical-harmonic solve) the following additional keys are available:

        i. ``ninterp``: number of source points for the mesh ↔ Driscoll–Healy grid interpolation (default ``4``; unused by ``'fem'``).
        j. ``res_deg``: resolution (degrees) of the Driscoll–Healy grid (default ``0.25``). The deflection is long-wavelength, so a coarser grid (e.g. ``0.5`` or ``1.0``) is markedly cheaper with little change to the result — the cheapest speed-up for the serial global solve.
        k. ``maxIter``: maximum Anderson/Picard iterations for the **varying-Te** (``temap``) iterative solve (default ``50``).
        l. ``tol``: relative convergence tolerance ``|dw|/|w|`` for that iteration (default ``5.e-4``).
        m. ``relax``: under-relaxation factor (0–1) for the varying-Te update (default ``1.0``; lower damps strong Te contrasts).

        .. note::

          The varying-Te global solve warm-starts each step from the previous step's converged deflection, so after the first step it typically needs noticeably fewer iterations. With a constant ``thick`` (no ``temap``) the global solve is a single spectral pass and ``maxIter``/``tol``/``relax`` are unused.

        .. note::

          For flat/2D (``'fem'``) models the per-side boundary conditions ``bcN/bcE/bcS/bcW`` (default ``0Slope0Shear``) can be:

            - ``0Slope0Shear``: zero slope and zero shear at the edge (``∂w/∂n = 0``, ``∂³w/∂n³ = 0``) — the natural boundary; use it (or ``Mirror``) when the load is far from the edge.
            - ``Mirror``: reflective/symmetry boundary. For a thin plate this is identical to ``0Slope0Shear`` and uses the same (natural) treatment.
            - ``0Displacement0Slope``: clamped edge (``w = 0`` and ``∂w/∂n = 0``).

          ``0Moment0Shear`` and ``Periodic`` are not available with the ``'fem'`` solver.

        .. note::

          The ``'fem'`` solver caches its operator and factorisation and reuses them every step (serial direct LU / parallel MUMPS), so it is fast even on small meshes; only the surface load changes between steps. Its result is influenced by the boundary condition (see ``bcN``/``bcE``/``bcS``/``bcW`` below) only where the flexural wavelength approaches the domain size (the deflection reaches the edges); away from the edges the interior solution is insensitive to the choice.


In addition, it is possible to define a spatially-variable (and time-varying) lithospheric elastic thickness with the ``temap`` key below, where specific maps can be added through time during the run. This works with both ``'fem'`` and ``'global'`` methods (for ``'fem'`` the varying :math:`T_e` is still a single linear solve). Each event gives either a ``map`` or a ``uniform`` value (0 is allowed: local, Airy isostasy); before the first event the plate keeps the ``thick`` of the ``flexure`` block.

.. grid:: 1
    :padding: 3

    .. grid-item-card::  
        
        **Declaration example**:

        .. code:: yaml

            temap:
              - start: 250.e6
                map: ['input/temap1', 'te']
              - start: 251.e6
                map: ['input/temap2', 'te']

Here again, the elastic maps files are provided as numpy zip array (**.npz**).
