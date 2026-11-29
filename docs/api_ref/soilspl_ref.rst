.. _soilspl_ref:


==============
Class soilSPL
==============

.. autoclass:: eroder.soilSPL.soilSPL

   .. rubric:: Initialise

   .. autosummary::

      ~soilSPL.__init__

   .. rubric:: Public Methods

   .. autosummary::

      ~soilSPL.updateSoilThickness
      ~soilSPL.erodepSPLsoil
      ~soilSPL.diffuseSoil
      ~soilSPL._soilCreepPC
      ~soilSPL._soilCreepPicard
      ~soilSPL._soilCreepSubsteps
      ~soilSPL._soilCreepTS
      ~soilSPL._soilCreepDiagnostics
      ~soilSPL._tsSolverState
      ~soilSPL._soilChannelSupply

   .. rubric:: Private Methods

   .. autosummary::

      ~soilSPL._form_residual_soil
      ~soilSPL._monitorsoil
      ~soilSPL._build_soil_snes
      ~soilSPL._soilErodibility
      ~soilSPL._soilSNESsolve
      ~soilSPL._soilJacobian
      ~soilSPL._solveSoilNewton
      ~soilSPL._adaptiveSubstepSoil
      ~soilSPL._solveSoil
      ~soilSPL._getEroDepRateSoil
      ~soilSPL._evalFunctionSoil
      ~soilSPL._evalJacobianSoil
      ~soilSPL._evalSolutionSoil
      ~soilSPL._subaqueousMask
      ~soilSPL._iceFrozenMask

Public functions
---------------------

.. automethod:: eroder.soilSPL.soilSPL.updateSoilThickness
.. automethod:: eroder.soilSPL.soilSPL.erodepSPLsoil
.. automethod:: eroder.soilSPL.soilSPL.diffuseSoil
.. automethod:: eroder.soilSPL.soilSPL._soilCreepPC
.. automethod:: eroder.soilSPL.soilSPL._soilCreepPicard
.. automethod:: eroder.soilSPL.soilSPL._soilCreepSubsteps
.. automethod:: eroder.soilSPL.soilSPL._soilCreepTS
.. automethod:: eroder.soilSPL.soilSPL._soilCreepDiagnostics
.. automethod:: eroder.soilSPL.soilSPL._tsSolverState
.. automethod:: eroder.soilSPL.soilSPL._soilChannelSupply


Private functions
---------------------

.. automethod:: eroder.soilSPL.soilSPL._form_residual_soil
.. automethod:: eroder.soilSPL.soilSPL._monitorsoil
.. automethod:: eroder.soilSPL.soilSPL._build_soil_snes
.. automethod:: eroder.soilSPL.soilSPL._soilErodibility
.. automethod:: eroder.soilSPL.soilSPL._soilSNESsolve
.. automethod:: eroder.soilSPL.soilSPL._soilJacobian
.. automethod:: eroder.soilSPL.soilSPL._solveSoilNewton
.. automethod:: eroder.soilSPL.soilSPL._adaptiveSubstepSoil
.. automethod:: eroder.soilSPL.soilSPL._solveSoil
.. automethod:: eroder.soilSPL.soilSPL._getEroDepRateSoil
.. automethod:: eroder.soilSPL.soilSPL._evalFunctionSoil
.. automethod:: eroder.soilSPL.soilSPL._evalJacobianSoil
.. automethod:: eroder.soilSPL.soilSPL._evalSolutionSoil
.. automethod:: eroder.soilSPL.soilSPL._subaqueousMask
.. automethod:: eroder.soilSPL.soilSPL._iceFrozenMask
