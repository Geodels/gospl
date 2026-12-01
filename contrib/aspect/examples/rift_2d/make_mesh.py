"""
goSPL mesh for the 2-D rift example: a flat strip along ASPECT's profile,
0 to 200 km in x (ASPECT's box) and 0 to 20 km in y, 1 km spacing, regular
triangles; initial elevation 0 (ASPECT's undeformed top, ``datum`` 0) with
up to 5 m of reproducible noise, like the FastScape and Landlab tests.

    python make_mesh.py          # writes rift_mesh.npz
"""
import numpy as np

dx = 1000.0
nx, ny = 201, 21
x, y = np.meshgrid(np.arange(nx) * dx, np.arange(ny) * dx)
v = np.column_stack([x.ravel(), y.ravel(), np.zeros(x.size)])
cells = []
for j in range(ny - 1):
    for i in range(nx - 1):
        a = j * nx + i
        b, c, d = a + 1, a + nx, a + nx + 1
        cells += [[a, b, d], [a, d, c]]
z = np.random.default_rng(42).random(len(v)) * 5.0
np.savez("rift_mesh.npz", v=v, c=np.asarray(cells, dtype=np.int32), z=z)
print("rift_mesh.npz: %d nodes, %d triangles" % (len(v), len(cells)))
