.. _mesh_ref:

==============
Class UnstMesh
==============

.. autoclass:: mesher.unstructuredmesh.UnstMesh

   .. rubric:: Initialise

   .. autosummary::

      ~UnstMesh.__init__

   .. rubric:: Public Methods

   .. autosummary::

      ~UnstMesh.applyForces
      ~UnstMesh.localToGlobal
      ~UnstMesh.applyTectonics
      ~UnstMesh.applyVerticalForcing
      ~UnstMesh.destroy_DMPlex

   .. rubric:: Properties

   .. autosummary::

      ~UnstMesh.mCoords

   .. rubric:: Private Methods

   .. autosummary::

      ~UnstMesh._meshfrom_cell_list
      ~UnstMesh._meshStructure
      ~UnstMesh._generateVTKmesh
      ~UnstMesh._buildMesh
      ~UnstMesh._checkMeshAreas
      ~UnstMesh._gatherGlobalOnRoot
      ~UnstMesh._set_DMPlex_boundary_points
      ~UnstMesh._get_boundary
      ~UnstMesh._readErosionDeposition
      ~UnstMesh._updateRain
      ~UnstMesh._forcingUpdate
      ~UnstMesh._updateIce
      ~UnstMesh._resolveIceField
      ~UnstMesh._updateEvap
      ~UnstMesh._updateEroFactor
      ~UnstMesh._scatterFromRoot
      ~UnstMesh._drainOpenEdges
      ~UnstMesh._setRunoffSource

Public functions
---------------------

.. automethod:: mesher.unstructuredmesh.UnstMesh.applyForces
.. automethod:: mesher.unstructuredmesh.UnstMesh.localToGlobal
.. automethod:: mesher.unstructuredmesh.UnstMesh.applyTectonics
.. automethod:: mesher.unstructuredmesh.UnstMesh.applyVerticalForcing
.. automethod:: mesher.unstructuredmesh.UnstMesh.destroy_DMPlex


Properties
---------------------

.. autoattribute:: mesher.unstructuredmesh.UnstMesh.mCoords

Private functions
---------------------

.. automethod:: mesher.unstructuredmesh.UnstMesh._meshfrom_cell_list
.. automethod:: mesher.unstructuredmesh.UnstMesh._meshStructure
.. automethod:: mesher.unstructuredmesh.UnstMesh._generateVTKmesh
.. automethod:: mesher.unstructuredmesh.UnstMesh._buildMesh
.. automethod:: mesher.unstructuredmesh.UnstMesh._checkMeshAreas
.. automethod:: mesher.unstructuredmesh.UnstMesh._gatherGlobalOnRoot
.. automethod:: mesher.unstructuredmesh.UnstMesh._set_DMPlex_boundary_points
.. automethod:: mesher.unstructuredmesh.UnstMesh._get_boundary
.. automethod:: mesher.unstructuredmesh.UnstMesh._readErosionDeposition
.. automethod:: mesher.unstructuredmesh.UnstMesh._updateRain
.. automethod:: mesher.unstructuredmesh.UnstMesh._forcingUpdate
.. automethod:: mesher.unstructuredmesh.UnstMesh._updateIce
.. automethod:: mesher.unstructuredmesh.UnstMesh._resolveIceField
.. automethod:: mesher.unstructuredmesh.UnstMesh._updateEvap
.. automethod:: mesher.unstructuredmesh.UnstMesh._updateEroFactor
.. automethod:: mesher.unstructuredmesh.UnstMesh._scatterFromRoot
.. automethod:: mesher.unstructuredmesh.UnstMesh._drainOpenEdges
.. automethod:: mesher.unstructuredmesh.UnstMesh._setRunoffSource
