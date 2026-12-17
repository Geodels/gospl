.. _coupling_api:

==========================================
Driving goSPL step by step (Python API)
==========================================

Another code (a geodynamic model, a climate model, a script) can drive goSPL
step by step and give it the tectonic rates at every coupling interval,
instead of the ``tectonics`` events of the input file. The functions below are
methods of the goSPL ``Model`` (:ref:`model_ref`).

A coupling loop
---------------

.. code-block:: python

    from gospl.model import Model

    model = Model("input.yml", verbose=False)
    ids = model.getLocalIDs()          # input-mesh index of each local node
    t = model.time
    while t < model.tEnd:
        t_next = t + 50.0e3            # coupling interval: whole time steps
        upsub, hdisp = rates_from_the_other_code(t, t_next)   # whole mesh, m/yr
        model.setTectonics(upsub=upsub[ids], hdisp=hdisp[ids])
        t = model.advance(t_next)
        elev = model.getField("elev")  # this rank's nodes, local order
    model.finalise()
    model.destroy()

Running
-------

- ``runStep()`` runs one time step: the output due at the current time, every
  process of the step, then the time advances by ``dt``. It returns ``False``
  at the end time (whose last output it writes).
- ``advance(t)`` runs steps until the model time reaches ``t`` (whole steps:
  choose intervals that are a whole number of ``dt``) or the end time, and
  returns the time reached.
- ``finalise()`` writes the end-of-run reports (``--profile``,
  ``--summary``), once, before ``destroy()``.
- ``runProcesses()`` is a loop over ``runStep()``, so a run driven this way
  gives the same result as the input file's run, and the outputs are written
  at the same times.

Tectonic rates from memory
--------------------------

``setTectonics(upsub=None, hdisp=None, duration=None, whole=False)`` sets the
vertical rate ``upsub`` (m/yr) and the horizontal rate ``hdisp`` (m/yr,
``(n, 3)``: ``(vx, vy, 0)`` on a flat mesh, the Cartesian velocity on a
sphere) from the next step on, until the next call.

- The arrays hold this rank's nodes in local order (``lpoints``;
  ``getLocalIDs()`` gives their input-mesh indices), or the whole input mesh
  with ``whole=True``. ``localFromOwned(values)`` builds the local array from
  values given at the owned nodes only (the ghost copies take their owners'
  values).
- Once it is called, the ``tectonics`` events of the input file are ignored.
- With the Eulerian schemes (``advect: upwind``, ``iioe1``, ``iioe2``) the
  surface moves at every step. With ``advect: interp`` the horizontal rates
  must cover the whole mesh (``whole=True``) and ``duration`` (years, whole
  time steps) gives the interval over which the displacement is applied (at
  its end, or in ``interp_remap`` remaps); ``flushTectonics()`` applies a
  displacement due at the current time at once, so the elevation read just
  after ``advance`` includes it.

Set in memory or read from files, the same rates give bitwise the same run
(``tests/test_coupling.py``).

Temperature from memory
-----------------------

``setTemperature(temp, sst=False, whole=False)`` sets the surface air
temperature (degC, same layout as ``setTectonics``) from the next step on,
until the next call, in place of the soil ``tempMap``: the soil production
follows the temperature law (Arrhenius factor with ``activation`` and
``tempRef``, times the rainfall), the duricrust weathering takes its
Arrhenius factor from it and, with ``sst=True``, the carbonate and pelagic
``temperature`` responses read it as the sea-surface temperature (the input
still needs its ``sst:`` block). It is written to the outputs as
``temperature``; a restart does not save it, so the driving program sets it
again. The same field set in memory or read as the ``tempMap`` gives bitwise
the same run. :ref:`coupling_minotaur` uses it.

Reading the fields
------------------

- ``getField(name)`` returns a copy of ``elev``, ``erodep``, ``EDrate``,
  ``FA`` or ``fillFA`` on this rank's nodes (local order).
- ``getOwnedNodes()`` gives the local indices of the nodes the rank owns (the
  others are ghost copies of nodes owned by another rank): the owned rows of
  every rank give each input-mesh node once.
- ``model.time`` is the current model time (yr).

Call every method on every MPI rank: ``runStep``, ``advance``, ``finalise``,
``localFromOwned``, and ``setTectonics`` / ``flushTectonics`` with
``advect: interp`` are collective.

goSPL on part of the ranks
--------------------------

In a coupled job goSPL can run on a subset of the MPI ranks, the other code on
the rest, whoever initialised PETSc. Give goSPL its communicator with
``gospl.set_comm`` *before* importing any other goSPL module; goSPL then runs
all its collectives and creates all its PETSc objects on it (``gospl.COMM``
for mpi4py, ``gospl.PCOMM`` for petsc4py):

.. code-block:: python

    from mpi4py import MPI

    world = MPI.COMM_WORLD
    color = 0 if world.rank < 8 else 1        # 8 ranks for goSPL
    comm = world.Split(color, world.rank)
    if color == 0:
        import gospl
        gospl.set_comm(comm)                  # before any other goSPL import
        from gospl.model import Model
        model = Model("input.yml", verbose=False)
        ...                                   # exchange with the other ranks on `world`
    else:
        ...                                   # the other code, on `comm`

This works when PETSc is already initialised on all the ranks by the other
code (for example ASPECT, whose deal.II initialises PETSc when it is built
with it): goSPL then shares that PETSc library, so petsc4py must be built
against it. Without ``set_comm``, goSPL uses PETSc's world communicator,
``MPI_COMM_WORLD`` unless the program called ``petsc4py.init(comm=...)``
before importing goSPL. ``set_comm`` refuses to run once goSPL's modules are
imported (they bind the communicator then). Two goSPL models on the two
halves of a 4-rank job, or one model on one rank of it, give bitwise the
results of each model run alone
(``tests/test_coupling.py::test_models_on_part_of_the_ranks``).

Checkpoints
-----------

``model.checkpoint(path)`` between steps writes the state at the current time,
and ``Model("input.yml", restart=path)`` continues from it, on the same or
another number of processors (:ref:`running_restart`). A coupling program
checkpoints goSPL together with its own state.
