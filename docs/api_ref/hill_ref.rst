.. _hill_ref:


==============
Class hillSLP
==============

.. autoclass:: sed.hillslope.hillSLP

   .. rubric:: Initialise

   .. autosummary::

      ~hillSLP.__init__
      ~hillSLP._dmMat

   .. rubric:: Public Methods

   .. autosummary::

      ~hillSLP.getHillslope
      ~hillSLP.hillslopeBeforeRouting

   .. rubric:: Private Methods

   .. autosummary::

      ~hillSLP._hillSlope
      ~hillSLP._buildDiffMat
      ~hillSLP._channelMask
      ~hillSLP._channelDiffusion
      ~hillSLP._channelComposition
      ~hillSLP._checkChannelOptions
      ~hillSLP._assembleDiffMat
      ~hillSLP._assembleDiffMatCSR
      ~hillSLP._donorDiffCoeffs
      ~hillSLP._makeDiffusionKSP
      ~hillSLP._solveSmooth
      ~hillSLP._diff_nl_monitor
      ~hillSLP._form_residual_nl_hillslope
      ~hillSLP._hillSlopeNL
      ~hillSLP._hillslopeFineFraction
      ~hillSLP._evalFunctionMardDiff
      ~hillSLP._evalJacobianMardDiff
      ~hillSLP._evalSolutionMardDiff
      ~hillSLP._diffuseOcean
      ~hillSLP._diffuseImplicit
      ~hillSLP._diffuseImplicitPicard
      ~hillSLP._litNodeShares
      ~hillSLP._litMix
      ~hillSLP._picardSubsteps
      ~hillSLP._diffuseJacobi
      ~hillSLP._donorDiffCoeffsF
      ~hillSLP._hillslopeProvFraction
      ~hillSLP._diffuseColumns
      ~hillSLP._carryColumns
      ~hillSLP._carryMatrix
      ~hillSLP._diffuseProvTracers

Public functions
---------------------

.. automethod:: sed.hillslope.hillSLP.getHillslope
.. automethod:: sed.hillslope.hillSLP.hillslopeBeforeRouting


Private functions
---------------------

.. automethod:: sed.hillslope.hillSLP._dmMat
.. automethod:: sed.hillslope.hillSLP._hillSlope
.. automethod:: sed.hillslope.hillSLP._buildDiffMat
.. automethod:: sed.hillslope.hillSLP._channelMask
.. automethod:: sed.hillslope.hillSLP._channelDiffusion
.. automethod:: sed.hillslope.hillSLP._channelComposition
.. automethod:: sed.hillslope.hillSLP._checkChannelOptions
.. automethod:: sed.hillslope.hillSLP._assembleDiffMat
.. automethod:: sed.hillslope.hillSLP._assembleDiffMatCSR
.. automethod:: sed.hillslope.hillSLP._donorDiffCoeffs
.. automethod:: sed.hillslope.hillSLP._makeDiffusionKSP
.. automethod:: sed.hillslope.hillSLP._solveSmooth
.. automethod:: sed.hillslope.hillSLP._diff_nl_monitor
.. automethod:: sed.hillslope.hillSLP._form_residual_nl_hillslope
.. automethod:: sed.hillslope.hillSLP._hillSlopeNL
.. automethod:: sed.hillslope.hillSLP._hillslopeFineFraction
.. automethod:: sed.hillslope.hillSLP._evalFunctionMardDiff
.. automethod:: sed.hillslope.hillSLP._evalJacobianMardDiff
.. automethod:: sed.hillslope.hillSLP._evalSolutionMardDiff
.. automethod:: sed.hillslope.hillSLP._diffuseOcean
.. automethod:: sed.hillslope.hillSLP._diffuseImplicit
.. automethod:: sed.hillslope.hillSLP._diffuseImplicitPicard
.. automethod:: sed.hillslope.hillSLP._litNodeShares
.. automethod:: sed.hillslope.hillSLP._litMix
.. automethod:: sed.hillslope.hillSLP._picardSubsteps
.. automethod:: sed.hillslope.hillSLP._diffuseJacobi
.. automethod:: sed.hillslope.hillSLP._donorDiffCoeffsF
.. automethod:: sed.hillslope.hillSLP._hillslopeProvFraction
.. automethod:: sed.hillslope.hillSLP._diffuseColumns
.. automethod:: sed.hillslope.hillSLP._carryColumns
.. automethod:: sed.hillslope.hillSLP._carryMatrix
.. automethod:: sed.hillslope.hillSLP._diffuseProvTracers
