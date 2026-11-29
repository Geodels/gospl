#!/usr/bin/env python3
"""
Per-node maps for the feature variants of the scaling campaign, built from the
coordinates of a global mesh (no other data needed):

    prov   provenance class 0-3: northern / southern hemisphere, poleward or
           equatorward of 30 degrees (four source regions of similar size)
    sst    sea-surface temperature (degC), 29 cos(lat)^1.5 (as the
           carbonate_global example of goSPL-examples)
    prod   pelagic carbonate rain (m/Myr), 1 + 12 exp(-(lat/20)^2)

Written next to the mesh as ``features.npz``; the overlays in ``variants/``
read it as ``@MESH@/features``.

    python make_feature_maps.py /scratch/do20/$USER/new_scaling/vars_10/mesh.npz [...]
"""

import os
import sys

import numpy as np


def build(mesh):
    with np.load(mesh) as d:
        v = d["v"]
    r = np.sqrt((v ** 2).sum(axis=1))
    lat = np.degrees(np.arcsin(np.clip(v[:, 2] / r, -1.0, 1.0)))
    prov = (lat < 0).astype(np.int32) * 2 + (np.abs(lat) < 30.0).astype(np.int32)
    sst = 29.0 * np.cos(np.radians(lat)) ** 1.5
    prod = 1.0 + 12.0 * np.exp(-(lat / 20.0) ** 2)
    out = os.path.join(os.path.dirname(os.path.abspath(mesh)), "features.npz")
    np.savez(out, prov=prov, sst=sst, prod=prod)
    counts = np.bincount(prov, minlength=4)
    print("%s: %d nodes, provenance classes %s -> %s" % (mesh, len(v), counts.tolist(), out))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    for m in sys.argv[1:]:
        build(m)
