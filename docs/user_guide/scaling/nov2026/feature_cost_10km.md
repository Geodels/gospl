# Feature cost, 10km mesh

Median step time (s) and ratio to the model without the feature, same rank count; memory in GB (rank 0 / largest other rank).

| variant | 48 ranks | 96 ranks | 192 ranks | speedup 48 -> 192 | memory at 192 ranks | phases that grew most (s/step at 192 ranks) |
|---|---|---|---|---|---|---|
| default | 21.06 (1.00x) | 11.01 (1.00x) | 6.86 (1.00x) | 3.07 | 6.4 / 0.8 | - |
| carbonate | 65.32 (3.10x) | 31.01 (2.82x) | 14.98 (2.18x) | 4.36 | 6.4 / 0.8 | sea +4.90, carbonate +2.23, sed +0.72 |
| dual | 26.39 (1.25x) | 11.91 (1.08x) | 6.89 (1.00x) | 3.83 | 6.4 / 0.8 | sed +0.16, hillslope +0.05, erosion +0.04 |
| fast | 14.79 (0.70x) | 7.08 (0.64x) | 4.55 (0.66x) | 3.25 | 6.4 / 0.8 | - |
| gravity | 24.97 (1.19x) | 12.48 (1.13x) | 7.67 (1.12x) | 3.25 | 6.4 / 0.8 | sea +0.43, sed +0.19, hillslope +0.05 |
| groundwater | 30.42 (1.44x) | 14.99 (1.36x) | 8.60 (1.25x) | 3.54 | 6.4 / 0.8 | groundwater +2.11 |
| provenance | 43.85 (2.08x) | 20.99 (1.91x) | 10.80 (1.57x) | 4.06 | 6.4 / 0.8 | sea +3.33, sed +0.72, hillslope +0.12 |
| reuseflow | 20.36 (0.97x) | 10.61 (0.96x) | 6.24 (0.91x) | 3.26 | 6.4 / 0.8 | sed +0.05 |
| soil | 107.58 (5.11x) | 48.86 (4.44x) | 23.63 (3.45x) | 4.55 | 6.4 / 0.7 | erosion +16.23, sea +0.52, hillslope +0.18 |
| waves | 69.89 (3.32x) | 31.98 (2.91x) | 15.81 (2.31x) | 4.42 | 6.4 / 0.8 | sea +5.08, carbonate +2.25, sed +0.75 |
