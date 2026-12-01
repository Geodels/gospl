# The module ASPECT's `gospl` plugin loads (Script path ./, Script name
# gospl_surface): goSPL's coupling functions, configured for this example.
from gospl.coupling.aspect import *  # noqa: F401,F403

# 2-D ASPECT box: the profile runs along goSPL's x axis; goSPL's elevation 0
# is ASPECT's undeformed top.
configure(input="gospl_rift.yml", profile_axis="x", datum=0.0)  # noqa: F405
