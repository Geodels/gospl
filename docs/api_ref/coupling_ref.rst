.. _coupling_ref:

========
Coupling
========

goSPL driven by another code. The step API of :class:`~model.Model`
(``runStep``, ``advance``, ``getField``, ``localFromOwned``, ``shiftElevation``) and
``setTectonics``/``flushTectonics``/``movedErodep``/``setCarried``/``getCarried`` of the tectonics class are the goSPL side;
``gospl.set_comm`` runs goSPL on part of the ranks of a job
(:ref:`coupling_api`).

ASPECT
------

ASPECT loads this module through goSPL's ASPECT plugin, the mesh deformation
model ``gospl`` (``contrib/aspect`` in the goSPL repository, compiled against
ASPECT as a shared library; see its ``README.md`` and :ref:`coupling_aspect`).

.. automodule:: coupling.aspect

.. autofunction:: coupling.aspect.configure
.. autofunction:: coupling.aspect.initialize
.. autofunction:: coupling.aspect.set_mesh_information
.. autofunction:: coupling.aspect.get_grid_x
.. autofunction:: coupling.aspect.get_grid_y
.. autofunction:: coupling.aspect.get_grid_z
.. autofunction:: coupling.aspect.get_initial_topography
.. autofunction:: coupling.aspect.update_until
.. autofunction:: coupling.aspect.checkpoint_model_grid
.. autofunction:: coupling.aspect.load_model_grid
.. autofunction:: coupling.aspect.start_after_restart
.. autofunction:: coupling.aspect.write_output
.. autofunction:: coupling.aspect.finalize
.. autofunction:: coupling.aspect.get_model

A stand-in for ASPECT
---------------------

.. automodule:: coupling.mock_aspect

.. autofunction:: coupling.mock_aspect.run
.. autofunction:: coupling.mock_aspect.load_module
.. autofunction:: coupling.mock_aspect.box_surface
.. autofunction:: coupling.mock_aspect.profile_surface
.. autofunction:: coupling.mock_aspect.sphere_surface
