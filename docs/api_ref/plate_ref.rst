.. _plate_ref:


=================
Class Tectonics
=================

.. autoclass:: mesher.tectonics.Tectonics

   .. rubric:: Initialise

   .. autosummary::

      ~Tectonics.__init__

   .. rubric:: Public Methods

   .. autosummary::

      ~Tectonics.getTectonics
      ~Tectonics.updatePaleoZ
      ~Tectonics.setTectonics
      ~Tectonics.flushTectonics
      ~Tectonics.movedErodep
      ~Tectonics.setCarried
      ~Tectonics.getCarried

   .. rubric:: Private Methods

   .. autosummary::

      ~Tectonics._buildAdvecMat
      ~Tectonics._advectorIIOE2
      ~Tectonics._varAdvector
      ~Tectonics._readAdvectionData
      ~Tectonics._horizontalRates
      ~Tectonics._loadTecEvent
      ~Tectonics._volcanicStep
      ~Tectonics._volcanicRecord
      ~Tectonics._volcCheck
      ~Tectonics._remapInterval
      ~Tectonics._barycentricTables
      ~Tectonics._nextRemap
      ~Tectonics._advectPlates
      ~Tectonics._advectStrati
      ~Tectonics._advectStratiScheme
      ~Tectonics._fetchOwnerRows
      ~Tectonics._ownerPetscIndex
      ~Tectonics._cylinderDisplace
      ~Tectonics._cylinderVelocity
      ~Tectonics._advSolve
      ~Tectonics._iioe2Halo
      ~Tectonics._iioe2MassNeutral
      ~Tectonics._advectField
      ~Tectonics._advectCarried
      ~Tectonics._advEdgeRows
      ~Tectonics._advResetNodes
      ~Tectonics._resetEdges

Public functions
---------------------

.. automethod:: mesher.tectonics.Tectonics.getTectonics
.. automethod:: mesher.tectonics.Tectonics.updatePaleoZ
.. automethod:: mesher.tectonics.Tectonics.setTectonics
.. automethod:: mesher.tectonics.Tectonics.flushTectonics
.. automethod:: mesher.tectonics.Tectonics.movedErodep
.. automethod:: mesher.tectonics.Tectonics.setCarried
.. automethod:: mesher.tectonics.Tectonics.getCarried


Private functions
---------------------

.. automethod:: mesher.tectonics.Tectonics._buildAdvecMat
.. automethod:: mesher.tectonics.Tectonics._advectorIIOE2
.. automethod:: mesher.tectonics.Tectonics._varAdvector
.. automethod:: mesher.tectonics.Tectonics._readAdvectionData
.. automethod:: mesher.tectonics.Tectonics._horizontalRates
.. automethod:: mesher.tectonics.Tectonics._loadTecEvent
.. automethod:: mesher.tectonics.Tectonics._volcanicStep
.. automethod:: mesher.tectonics.Tectonics._volcanicRecord
.. automethod:: mesher.tectonics.Tectonics._volcCheck
.. automethod:: mesher.tectonics.Tectonics._remapInterval
.. automethod:: mesher.tectonics.Tectonics._barycentricTables
.. automethod:: mesher.tectonics.Tectonics._nextRemap
.. automethod:: mesher.tectonics.Tectonics._advectPlates
.. automethod:: mesher.tectonics.Tectonics._advectStrati
.. automethod:: mesher.tectonics.Tectonics._advectStratiScheme
.. automethod:: mesher.tectonics.Tectonics._fetchOwnerRows
.. automethod:: mesher.tectonics.Tectonics._ownerPetscIndex
.. automethod:: mesher.tectonics.Tectonics._cylinderDisplace
.. automethod:: mesher.tectonics.Tectonics._cylinderVelocity
.. automethod:: mesher.tectonics.Tectonics._advSolve
.. automethod:: mesher.tectonics.Tectonics._iioe2Halo
.. automethod:: mesher.tectonics.Tectonics._iioe2MassNeutral
.. automethod:: mesher.tectonics.Tectonics._advectField
.. automethod:: mesher.tectonics.Tectonics._advectCarried
.. automethod:: mesher.tectonics.Tectonics._advEdgeRows
.. automethod:: mesher.tectonics.Tectonics._advResetNodes
.. automethod:: mesher.tectonics.Tectonics._resetEdges
