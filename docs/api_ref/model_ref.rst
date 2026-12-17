.. _model_ref:


===========
Class Model
===========

.. autoclass:: model.Model

   .. rubric:: Initialise

   .. autosummary::

      ~Model.__init__

   .. rubric:: Public Methods

   .. autosummary::

      ~Model.runProcesses
      ~Model.runStep
      ~Model.advance
      ~Model.finalise
      ~Model.getLocalIDs
      ~Model.getOwnedNodes
      ~Model.getField
      ~Model.setTemperature
      ~Model.localFromOwned
      ~Model.shiftElevation
      ~Model.destroy

   .. rubric:: Private Methods

   .. autosummary::

      ~Model._endReports


Public functions
---------------------

.. automethod:: model.Model.runProcesses
.. automethod:: model.Model.runStep
.. automethod:: model.Model.advance
.. automethod:: model.Model.finalise
.. automethod:: model.Model.getLocalIDs
.. automethod:: model.Model.getOwnedNodes
.. automethod:: model.Model.getField
.. automethod:: model.Model.setTemperature
.. automethod:: model.Model.localFromOwned
.. automethod:: model.Model.shiftElevation
.. automethod:: model.Model.destroy


Private functions
---------------------

.. automethod:: model.Model._endReports
