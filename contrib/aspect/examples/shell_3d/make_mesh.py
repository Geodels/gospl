"""
goSPL global mesh for the 3-D spherical-shell example: a quasi-uniform
(Fibonacci) sphere of goSPL's radius, triangulated by its convex hull, with
an initial topography of continents and oceans (a few long wavelengths, up to
about 3 km, sea level 0) plus 5 m of reproducible noise.

    python make_mesh.py [npoints]     # default 40962 nodes (~110 km)
"""
import sys

import numpy as np
from scipy.spatial import ConvexHull

n = int(sys.argv[1]) if len(sys.argv) > 1 else 40962
R = 6378137.0
k = np.arange(n) + 0.5
phi = np.arccos(1.0 - 2.0 * k / n)               # colatitude
lon = np.pi * (1.0 + 5.0 ** 0.5) * k
v = R * np.column_stack([np.cos(lon) * np.sin(phi), np.sin(lon) * np.sin(phi), np.cos(phi)])
cells = ConvexHull(v).simplices.astype(np.int32)
lat = 0.5 * np.pi - phi
z = (2500.0 * np.sin(2.0 * lon) * np.cos(lat) ** 2 + 1500.0 * np.sin(3.0 * lat)
     - 800.0 + np.random.default_rng(42).random(n) * 5.0)
np.savez("globe_mesh.npz", v=v, c=cells, z=z)
print("globe_mesh.npz: %d nodes, %d triangles, %.0f %% above sea level"
      % (n, len(cells), 100.0 * (z > 0).mean()))
