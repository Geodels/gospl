.. _coupling:

==============================
Coupling with other models
==============================

goSPL can be driven by another code: a geodynamic model that gives it the
tectonic motion of the surface and takes back the change of the topography, a
climate model, or a script of yours. This section explains the ways to do it.

.. list-table::
   :header-rows: 1
   :widths: 24 38 38

   * - Approach
     - What it does
     - Use it for
   * - :ref:`Step-by-step Python API <coupling_api>`
     - Your program creates the goSPL ``Model``, sets the tectonic rates in
       memory, advances goSPL to a time, reads its fields; goSPL can run on
       part of the MPI ranks of the job.
     - Any model you can call from Python or exchange arrays with; the base
       of the ASPECT coupling.
   * - :ref:`ASPECT, one way through files <coupling_aspect_oneway>`
     - ``scripts/aspect_to_gospl.py`` turns the surface velocities of an
       ASPECT run into goSPL ``tectonics`` events.
     - Landscape evolution driven by a finished ASPECT run, without feedback.
   * - :ref:`ASPECT, two way <coupling_aspect>`
     - goSPL's ASPECT plugin (mesh deformation model ``gospl``): at every
       ASPECT step goSPL receives the surface velocity and returns the change
       of the topography, which moves ASPECT's surface.
     - Feedback between erosion, deposition and deformation (load, rift
       shoulders, basins), on boxes and spherical shells.
   * - :ref:`MINOTAUR temperature <coupling_minotaur>`
     - ``gospl.coupling.minotaur`` recomputes the surface air temperature of
       every goSPL node with the MINOTAUR climate emulator from goSPL's
       evolving surface, CO2 and solar constant.
     - Soil production, weathering and carbonates under a climate that follows
       the topography (global meshes).

A coupled run can stop and restart at any time from a checkpoint, on the same
or another number of processors (:ref:`running_restart`).

.. toctree::
    :maxdepth: 2

    python_api
    aspect
    minotaur
