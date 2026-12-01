"""
Coupling goSPL with other codes.

- ``gospl.coupling.aspect``: the module ASPECT's Python surface-process
  plugin loads (two-way coupling, see ``docs/DESIGN_ASPECT_COUPLING.md``).
- ``gospl.coupling.mock_aspect``: a stand-in for ASPECT that drives that
  module exactly as ASPECT does, to test a coupled set-up without ASPECT.

Importing this package does not import the model: goSPL's communicator must be
set first (``gospl.set_comm``), which the ASPECT module does when ASPECT calls
its ``initialize``.
"""
