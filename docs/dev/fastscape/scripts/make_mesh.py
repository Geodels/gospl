"""Square 100 x 100 km mesh for a FastScape-like comparison.

A regular nx x nx grid (as FastScape uses), each node moved by 1e-3 of the
spacing so the Delaunay triangulation is not degenerate, flat at 100 m with
5 cm of noise (seeds the drainage), uniform uplift `t` (m/yr), zero on the
edges (fixed base level, as FastScape's fixed boundaries).

    python make_mesh.py 317 mesh_100k     # 100,489 nodes, dx 317 m
    python make_mesh.py 708 mesh_500k     # 501,264 nodes, dx 141 m
"""
import sys
import numpy as np
from scipy.spatial import Delaunay

nx, name = int(sys.argv[1]), sys.argv[2]
L, U = 1.0e5, 1.0e-3
rng = np.random.default_rng(42)
x = np.linspace(0.0, L, nx)
X, Y = np.meshgrid(x, x)
dx = x[1] - x[0]
edge = (X == 0) | (X == L) | (Y == 0) | (Y == L)
jx = np.where(edge, 0.0, rng.uniform(-1e-3, 1e-3, X.shape) * dx)
jy = np.where(edge, 0.0, rng.uniform(-1e-3, 1e-3, X.shape) * dx)
xy = np.column_stack([(X + jx).ravel(), (Y + jy).ravel()])
tri = Delaunay(xy)
v = np.column_stack([xy, np.zeros(len(xy))])
z = 100.0 + rng.normal(0.0, 0.05, len(xy))
t = np.where(edge.ravel(), 0.0, U)
deg = np.bincount(tri.simplices.ravel(), minlength=len(xy))
np.savez(name, v=v, c=tri.simplices.astype(np.int32), z=z, t=t)
print("%s: %d nodes, %d triangles, dx %.1f m, max degree %d"
      % (name, len(xy), len(tri.simplices), dx, deg.max()))
