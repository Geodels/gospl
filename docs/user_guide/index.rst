.. _user_guide:

================
User Guide
================

This user guide explains the different parameters available in goSPL input file.

.. note::

    **Start here: which modules do I need?** Choose a regional or a global model and the
    processes you want to simulate: the chooser shows what each one needs, the closest
    example, the main parameters with their usual values, an estimate of the time and memory
    of your run, and writes a skeleton input file you can download. The units, defaults and
    usual ranges of every input key, and the meaning and units of every output field, are on
    the two reference pages.

    .. grid:: 1
        :gutter: 2
        :class-row: gospl-center-row

        .. grid-item::
            :columns: 12 12 6 6

            .. button-ref:: module_chooser
                :ref-type: ref
                :color: secondary
                :expand:
                :class: gospl-start-btn

                Which modules do I need?

    .. grid:: 1 1 2 2
        :gutter: 2
        :class-row: gospl-center-row

        .. grid-item::
            :columns: 12 12 5 5

            .. button-ref:: input_reference
                :ref-type: ref
                :color: primary
                :outline:
                :expand:

                Input parameters: units and ranges

        .. grid-item::
            :columns: 12 12 5 5

            .. button-ref:: output_reference
                :ref-type: ref
                :color: primary
                :outline:
                :expand:

                Output fields: units and ranges

    Ready-to-run models, regional and global, are in the :ref:`examples gallery <examples>`
    (from the goSPL-examples :examples:`repository <.>`): how to build the inputs (meshes,
    rain, tectonic maps), run a model and look at the results. Every function of the code is
    described in the :ref:`API reference <api_ref>`.


Input file
---------------------

.. grid:: 1
    :padding: 2

    .. grid-item-card::  
        
        The code is primarily a **parallel global scale landscape evolution model**, built to simulate **topography and basins** dynamics. The following processes are considered:

        - **river incision** and **deposition** using stream power law (detachment- & transport-limited),
        - continental **deposition** in depressions,
        - **marine deposition** at river mouth,
        - **hillslope processes** (linear and non-linear) in both marine and inland areas,
        - **soil / regolith** production, weathering and transport,
        - **groundwater** (implicit water table) driving a generic **duricrust** that armors erodibility, with optional **conservative solute geochemistry** (multi-tracer dissolution → transport → precipitation → river/ocean export),
        - **ice sheets and glacial erosion** (glacial abrasion, till/moraine deposition, meltwater and ice loading),
        - **dual-lithology** (coarse/fine) sediment tracking and **sediment provenance** (source-to-sink attribution),
        - **sediment compaction** as stratigraphic layers geometry and properties change,
        - spatially and temporally varying **tectonics** (horizontal and vertical displacements),
        - spatially and temporally varying **precipitation** grids as well as **orographic** rain and sea-level fluctuations,
        - possibility to account for **flexural** isostasy driven by changes in surface loading.


Required parameters
^^^^^^^^^^^^^^^^^^^^

.. grid:: 1
    :padding: 3

    .. grid-item-card::  
        :text-align: center
        
        **Mesh and temporal definition**
        ^^^

        Imposing initial nesh conditions and simulation duration.

        +++

        .. button-ref:: inputfile
            :color: secondary
            :click-parent:

            Learn more.


Parameters related to surface processes
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^


.. grid:: 1
    :padding: 3

    .. grid-item-card::  
        :text-align: center
        
        **Surface processes parameters**
        ^^^

        Definition of the stream power law and hillslope parameters.

        +++

        .. button-ref:: surfproc
            :color: secondary
            :click-parent:

            Learn more.


Groundwater, duricrust and geochemistry
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. grid:: 1
    :padding: 3

    .. grid-item-card::
        :text-align: center

        **Water table, duricrust and solute geochemistry**
        ^^^

        An implicit water table, a crust that hardens the surface, and the
        dissolution, transport and export of solutes down the rivers to the
        ocean.

        +++

        .. button-ref:: gw_user
            :color: secondary
            :click-parent:

            Learn more.

Marine sedimentary systems
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. grid:: 1
    :padding: 3

    .. grid-item-card::
        :text-align: center

        **Gravity currents, carbonate platforms and reefs**
        ^^^

        Turbidity currents beyond the clinoforms, benthic carbonate production,
        pelagic carbonate and hemipelagic clay, with set-up by mesh resolution.

        +++

        .. button-ref:: marine_systems
            :color: secondary
            :click-parent:

            Learn more.


Optional parameters related to climate
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. grid:: 1
    :padding: 3

    .. grid-item-card::  
        :text-align: center
        
        **Climate-related conditions**
        ^^^

        Imposing precipitation and sea-level.

        +++

        .. button-ref:: optfile1
            :color: secondary
            :click-parent:

            Learn more.


Optional parameters related to tectonics
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. grid:: 1
    :padding: 3

    .. grid-item-card::  
        :text-align: center
        
        **Adding tectonic forcing**
        ^^^

        Imposing tectonic conditions on your mesh.

        +++

        .. button-ref:: optfile2
            :color: secondary
            :click-parent:

            Learn more.


Running goSPL
^^^^^^^^^^^^^

.. grid:: 1
    :padding: 3

    .. grid-item-card::
        :text-align: center

        **Launching a simulation**
        ^^^

        The ``gospl`` command (``mpirun -np 8 gospl -i input.yml``) and the
        equivalent Python ``Model`` API.

        +++

        .. button-ref:: running
            :color: secondary
            :click-parent:

            Learn more.


Coupling with other models
^^^^^^^^^^^^^^^^^^^^^^^^^^

.. grid:: 1
    :padding: 3

    .. grid-item-card::
        :text-align: center

        **goSPL driven by another code**
        ^^^

        The step-by-step Python API, goSPL on part of the MPI ranks, and the
        coupling with ASPECT (one way through files, two ways with goSPL's
        ASPECT plugin).

        +++

        .. button-ref:: coupling
            :color: secondary
            :click-parent:

            Learn more.


Model outputs
^^^^^^^^^^^^^

.. grid:: 1
    :padding: 3

    .. grid-item-card::
        :text-align: center

        **Output variables & visualisation**
        ^^^

        The fields goSPL writes, what they mean, and how to view them in ParaView.

        +++

        .. button-ref:: outputs
            :color: secondary
            :click-parent:

            Learn more.



Performance on HPC
^^^^^^^^^^^^^^^^^^^

.. grid:: 1
    :padding: 3

    .. grid-item-card::
        :text-align: center

        **Strong-scaling benchmarks**
        ^^^

        Speedup and parallel efficiency on global meshes (10, 8, 5 km).

        +++

        .. button-ref:: hpc_scaling
            :color: secondary
            :click-parent:

            Learn more.

.. grid:: 1
    :padding: 3

    .. grid-item-card::
        :text-align: center

        **Cost of the options**
        ^^^

        Time per step and memory of each process added to a basic run, to
        plan a more complex model.

        +++

        .. button-ref:: option_cost
            :color: secondary
            :click-parent:

            Learn more.

.. toctree::
    :maxdepth: 3
    :hidden:

    reference/modules
    inputfile
    surfproc
    groundwater
    marine
    optfile1
    optfile2
    running
    coupling/index
    outputs
    reference/inputs
    reference/outputs_ref
    hpc_scaling
    cost
    fastscape
