# The module ASPECT's `gospl` plugin loads (Script path ./, Script name
# gospl_surface): goSPL's coupling functions, configured for this example.
import numpy as np

from gospl.coupling.aspect import *  # noqa: F401,F403


def erodibility_from_strain_rate(model, fields):
    """Called at each ASPECT step with ASPECT's fields on goSPL's nodes
    (`List of additional ASPECT quantities = strain rate` in shell_3d.prm):
    rock deforming faster than 1e-15 /s is up to 3 times more erodible (fault
    damage); goSPL's erodibility K is multiplied by this factor."""
    sr = fields["strain rate"]
    model.sedfacVal = 1.0 + 2.0 * np.clip(sr / 1.0e-15, 0.0, 1.0)


# Spherical shell: ASPECT's outer radius (shell_3d.prm); goSPL's mesh has the
# Earth's radius, its horizontal velocities are scaled to keep the angular one.
configure(input="gospl_globe.yml", outer_radius=6336.0e3,  # noqa: F405
          fields_hook=erodibility_from_strain_rate)
