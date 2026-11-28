# goSPL performance work and comparison with FastScape (November 2026)

Full record of the November 2026 performance work (branch `perf/flow-routing`, merged
into `feat/gravity-carbonates-karst`) and of the timing comparison with FastScape. The
online documentation shows the main results (`docs/user_guide/fastscape.rst`); this file
keeps everything: every rank count, the variance, the methods, the dead ends and the
accuracy checks of the options. The scripts, raw logs and figures it refers to are in
`docs/dev/fastscape/` (see its README); paths below that name a log or a script refer to
that folder. The sections are in the order the work was done; the comparison with
1 / 4 / 8 ranks and the explanation of what the two codes solve are near the end.

# goSPL core timing for a FastScape comparison (2026-11-27)

Machine: Apple M4 Max (16 cores, 64 GB), macOS; goSPL `dev` @ 29d4454.

Set-up (`run_bench.py`): 100 x 100 km square, regular grid jittered by 1e-3 dx and
Delaunay-triangulated (`make_mesh.py`), SFD routing (`flowdir: 1`), open edges,
`nodep: True` and `seadepo: False` (detachment-limited, no deposition, no sea),
`spl: K 2e-5, m 0.5, n 1, d 0`, `diffusion: hillslopeKa 0.01`, rain 1 m/yr, uplift
1 mm/yr (0 on the edges), dt 1 kyr, 21 steps, outputs only at the start and the end.
Timing as `scripts/option_cost.py`: median wall time of steps 2-21 from the
`--summary` records; peak RSS per rank (`ru_maxrss`).

Three starting surfaces:
- **flat**: 100 m plus 5 cm noise, full of small depressions;
- **dev**: the same after 1 Myr spin-up (`spinup.py`, dt 5 kyr), a dissected landscape;
- **nopit**: the flat surface pre-filled once (`scripts/fill_mesh_pits.py`, see below).

## Summary: current state (branch `perf/flow-routing`, 2026-11-28)

goSPL after the optimisations (commits `2a4bcbc` one-pass matrices + direct local-to-global
copy + stall test, `aa4d7f5` drainage-order solver; then, uncommitted, the depression-fill
work and the single-flow-direction receiver search). Median s/step; "original" is `dev` @
29d4454; FastScape is serial (fastscapelib-fortran 2.8.4).

| Case | original np=1 / 4 / 8 | now np=1 / 4 / 8 | speed-up np=1 | FastScape | now np=1 / 4 / 8 ÷ FastScape |
|---|---|---|---|---|---|
| 100k flat | 0.631 / 0.242 / 0.137 | 0.176 / 0.071 / 0.060 | 3.6x | 0.034 | 5.2 / 2.1 / 1.8 |
| 500k flat | 6.647 / 1.972 / 1.662 | 0.914 / 0.369 / 0.278 | 7.3x | 0.194 | 4.7 / 1.9 / 1.4 |
| 100k dev | 0.212 / 0.068 / 0.051 | 0.083 / 0.031 / 0.028 | 2.6x | 0.025 | 3.3 / 1.2 / 1.1 |
| 500k dev | 1.288 / 0.446 / 0.316 | 0.592 / 0.232 / 0.174 | 2.2x | 0.138 | 4.3 / 1.7 / 1.3 |
| 100k nopit | 0.431 / 0.130 / 0.094 | 0.124 / 0.051 / 0.038 | 3.5x | 0.028 | 4.4 / 1.8 / 1.4 |
| 500k nopit | 1.758 / 0.643 / 0.453 | 0.782 / 0.309 / 0.220 | 2.2x | 0.164 | 4.8 / 1.9 / 1.3 |

Set-up of the 500k model (np=1): 15-60 s (pre-filled: 63 s to hours) -> 8 s.
Peak RSS rank 0, np=1: 500k dev 3656 -> 3182 MB, flat 3671 -> 3557, nopit 3492 -> 3126;
100k dev 1117 -> 999. FastScape: 74-486 MB.

Where a step goes now (500k, np=1, s): dissected: fill 0.153, flow directions 0.099, discharge
solve 0.054, depression cascade 0.157, SPL 0.084, hillslope 0.031; noisy flat: fill 0.424,
directions 0.108, solve 0.048, cascade 0.186, SPL 0.099. Full per-phase numbers:
`bench_after_rcv.txt` (and `bench_after_fill.txt` before the receiver change).

Results: bit-identical to the previous commit at each optimisation step except the
drainage-order solver, which is exact where the iterative solves stopped at `rtol` 1e-8
(elevation within 1e-8 m after 6 steps on the 100k cases vs ILU, within 7e-6 m for MFD
at np=3 once the SPL matrix is also solved exactly). References: `ref/` (current),
`ref_orig/` (original `dev`).

The sections below are the history, in order.

| Mesh | Surface | np | Median step (s) | Flow accum. (s) | SPL (s) | Hillslope (s) | Peak RSS rank 0 / other (MB) | Init (s) |
|---|---|---|---|---|---|---|---|---|
| 100,489 | flat | 1 | 0.631 | 0.566 | 0.042 | 0.006 | 1234 | 2.2 |
| 100,489 | flat | 4 | 0.242 | 0.214 | 0.016 | 0.002 | 897 / 843 | 1.5 |
| 501,264 | flat | 1 | 6.647 | 6.342 | 0.216 | 0.031 | 3671 | 15.5 |
| 501,264 | flat | 4 | 1.972 | 1.869 | 0.080 | 0.009 | 1806 / 1564 | 7.6 |
| 100,489 | dev | 1 | 0.212 | 0.154 | 0.040 | 0.006 | 1117 | 1.8 |
| 100,489 | dev | 4 | 0.068 | 0.049 | 0.015 | 0.002 | 849 / 810 | 1.3 |
| 501,264 | dev | 1 | 1.288 | 0.976 | 0.224 | 0.032 | 3656 | 59.7 |
| 501,264 | dev | 4 | 0.446 | 0.336 | 0.084 | 0.009 | 1786 / 1415 | 20.4 |

Flow accumulation split (`--summary` phases, median s/step), 500k:
flat np=1: fill 0.91, directions 0.16, IDA solve 0.07, depression cascade (`flow_dist`) 5.20;
dev np=1: fill 0.44, directions 0.14, solve 0.11, cascade 0.28.
On the flat noisy surface the cascade KSP takes 420-470 iterations a step.

Stage profiles (`scripts/stage_profile.py`): `runs/<case>/stage_profile.txt`.
Per-run data: `runs/<case>/result.json`, `summary.jsonl`.

## FastScape on the same set-up (`fastscape_bench.py`, 2026-11-27)

fastscapelib-fortran 2.8.4 called directly (mamba env `fastscape`; xarray-simlab 0.5
does not run with that env's numpy 2.5 / zarr 3). Same grid and initial surface
(the goSPL mesh's z on its regular nx x nx grid), bc 1111 (fixed borders), single
flow direction (p = 0) with FastScape's depression handling (lakes found: 11.5k /
96.6k flooded nodes on the flat surface), Kf 2e-5, m 0.5, n 1, G 0, Kd 0.01, uplift
1 mm/yr (0 on the borders), dt 1 kyr, 21 steps, median of steps 2-21. "dev": its own
1 Myr spin-up (dt 5 kyr; 100k: z 99.8-610 m, mean 260; goSPL 99.8-638, mean 282).
Serial (FastScape has no MPI).

| Nodes | Surface | FastScape step (s) | of which routing+SPL / diffusion | Peak RSS (MB) | goSPL np=1 (s) | goSPL np=4 (s) | goSPL np=1 / FastScape |
|---|---|---|---|---|---|---|---|
| 100,489 | flat | 0.034 | 0.032 / 0.0022 | 74 | 0.631 | 0.242 | 19x |
| 501,264 | flat | 0.194 | 0.182 / 0.012 | 278 | 6.647 | 1.972 | 34x |
| 100,489 | dev | 0.025 | | 116 | 0.212 | 0.068 | 8.5x |
| 501,264 | dev | 0.138 | | 486 | 1.288 | 0.446 | 9.3x |

FastScape's routine timer (`fastscape_debug`) lumps flow routing into "SPL".

## Pit-free start (`*_nopit.npz`, 2026-11-27)

The flat noisy surface pre-filled once with `scripts/fill_mesh_pits.py --borders
--backend python --epsilon 1e-4` (priority flood, 0.1 mm increment; 51 % / 57 % of the
nodes raised by at most 0.24 / 0.28 m). Same file for both models (a node draining on
the mesh also drains on FastScape's 8-neighbour grid).

| Nodes | FastScape (s) | goSPL np=1 (s) | goSPL np=4 (s) | np=1 / FastScape | goSPL flow: fill / cascade / directions / solve (s, np=1) | goSPL SPL (s) |
|---|---|---|---|---|---|---|
| 100,489 | 0.028 | 0.431 | 0.130 | 15x | 0.078 / 0.156 / 0.028 / 0.041 | 0.039 |
| 501,264 | 0.164 | 1.758 | 0.643 | 11x | 0.888 / 0.298 / 0.146 / 0.103 | 0.217 |

Peak RSS: FastScape 76 / 365 MB; goSPL np=1 1068 / 3492 MB, np=4 rank 0 816 / 1950 MB.
goSPL fills the surface every step (`flow_fill`) even when it has no pit; at 500k that
pass is half of the flow accumulation.

## 8 ranks (2026-11-27)

| Case | np=1 | np=4 | np=8 | speed-up np=8 | goSPL np=8 / FastScape | peak RSS np=8 rank 0 / other (MB) |
|---|---|---|---|---|---|---|
| 100k flat | 0.631 | 0.242 | 0.137 | 4.6 | 4.0x | 807 / 713 |
| 500k flat | 6.647 | 1.972 | 1.662 | 4.0 | 8.6x | 1884 / 1380 |
| 100k dev | 0.212 | 0.068 | 0.051 | 4.2 | 2.0x | 811 / 731 |
| 500k dev | 1.288 | 0.446 | 0.316 | 4.1 | 2.3x | 1891 / 1354 |
| 100k nopit | 0.431 | 0.130 | 0.094 | 4.6 | 3.4x | 813 / 721 |
| 500k nopit | 1.758 | 0.643 | 0.453 | 3.9 | 2.8x | 1907 / 1410 |

500k flat np=8: the depression cascade (`flow_dist`) 1.27 of 1.66 s barely scales
(1.44 s at np=4). 500k nopit np=8: fill 0.22, cascade 0.10, directions 0.03, solve 0.03,
SPL 0.056 s.

## After the first optimisations (branch `perf/flow-routing`, 2026-11-28)

Single-pass CSR assembly of the flow and SPL matrices, direct local-to-global copy,
stall test on the primary routing solve. Median s/step, 500k nodes:

| Case | np=1 before → after | np=4 before → after | set-up np=1 |
|---|---|---|---|
| dissected | 1.288 → 0.958 (−26 %) | 0.446 → 0.309 (−31 %) | 59.7 → 9.6 s |
| pre-filled | 1.758 → 1.400 (−20 %) | 0.643 → 0.524 (−19 %) | 63 s (or hours) → 9.4 s |
| noisy flat | 6.647 → 4.122 (−38 %) | 1.972 → 1.208 (−39 %) | 15.5 → 15.1 s |

100k dissected np=1: 0.212 → 0.150. Outputs bit-identical on `refcheck.py` (SFD and MFD,
np=1 and 3). LU ordering of the exact rescue (`-flowaccx_sub_pc_factor_mat_ordering_type`,
500k dissected np=1, s/step): nd 0.954 (default), natural 0.882, rcm 0.946, 1wd 0.922,
qmd 29.7. Remaining per step (500k dissected np=1): exact LU routing solves ~0.18 s,
Fortran fill 0.16 s, flow directions 0.13 s, flat-routing bookkeeping 0.08 s.

## Drainage-order solver (commit `aa4d7f5`, 2026-11-28)

Routing systems and the SPL matrix solved by one exact pass per rank's block in drainage
order (`docs/DESIGN_DAG_SOLVER.md`). Median s/step, 500k:

| Case | before | now np=1 | before np=4 | now np=4 | np=8 |
|---|---|---|---|---|---|
| dissected | 0.954 | 0.823 | 0.306 | 0.274 | 0.216 |
| pre-filled | 1.396 | 1.295 | 0.524 | 0.500 | |
| noisy flat | 4.075 | 1.347 | 1.231 | 0.525 | |

100k dissected: 0.114 (np=1), 0.041 (np=4).

## Depression fill (uncommitted, 2026-11-28)

`fillElevation` per step (500k, np=1): dissected 0.337 -> 0.151 s, noisy flat 0.751 ->
0.416 s. Changes: `pits_cons` (Fortran linear search per node, 0.26 s on the flat
surface) -> sorted lookup; `_dirFlats` and the spill selection build their (n, 12)
neighbour tests on pit rows only; `wpush` (watershed graph) finds a pair through a hash
index instead of scanning the graph (`fill_tile` 0.156 -> 0.101 s). A moving-hole heap was
tried and gave nothing (reverted). Bit-identical on `refcheck.py`.

## Routing overhead (uncommitted, 2026-11-28)

Per step at 500k (np=1) the routing overhead was ~0.37 s: two flow-direction builds
(~120 ms each: Fortran `mfdreceivers` 60 ms, matrix 55 ms) and three routing solves (~43 ms
each, of which 24 ms is the drainage-order preparation). Measured per flow-matrix build:
SciPy CSR 13 ms, PETSc insertion + assembly 25 ms, transpose 11 ms; building the matrix
straight from owned rows with global columns (`createAIJ(csr=...)`) gave an identical
matrix but no gain (19 vs 17 ms at np=3, 45 vs 40 ms at np=1), so the matrix build is left
as it is. `mfdreceivers` with one flow direction now ranks the neighbours on
`fexp*log(dz) - log(L)` (one log instead of a pow), falling back to the exact `pow` path
when the two best are within 1e-9 or `dz**fexp` could underflow: 60 -> 38 ms per call,
bit-identical (refcheck, 272 tests, fcheck). Step (500k np=1): dissected 0.633 -> 0.592,
pre-filled 0.817 -> 0.782, noisy flat 0.954 -> 0.914.

## Scenarios with FastScape's options, 4 ranks (2026-11-28)

Options both models have (`run_bench.py --scenario`, `fastscape_bench.py --scenario`):
`base` (SFD, erosion only, dissected surface), `mfd` (goSPL `flowdir 6`, FastScape
`p = -1`), `ed` (erosion + deposition: goSPL `spl G 1`, FastScape `g1 = g2 = 1`), `flex`
(goSPL `flexure fem` Te 20 km, FastScape `flexure` after each step, Te 20 km), `marine`
(margin with the south below sea level: goSPL marine deposition, FastScape marine
parameters, diffusivity 10 m2/yr), `all` (MFD + G + marine + flexure on the margin),
`dual` (marine with two lithologies: goSPL `strata: dual`, FastScape sand/silt with
their own porosity and diffusivity). goSPL on 4 ranks, FastScape serial (no MPI).
Median s/step; "cfaa9f9" from the frozen snapshot (`compare_np4.sh`), "now" with the
Jacobi Picard solve and Fortran coefficients (commit fb63ac1).

| Scenario | 100k goSPL cfaa9f9 | 100k now | 100k FastScape | 500k goSPL cfaa9f9 | 500k now | 500k FastScape | 500k now ÷ FastScape |
|---|---|---|---|---|---|---|---|
| base | 0.030 | | 0.027 | 0.253 | | 0.146 | 1.7 |
| mfd | 0.056 | | 0.029 | 0.417 | | 0.157 | 2.7 |
| ed | 0.123 | | 0.052 | 0.886 | | 0.300 | 3.0 |
| flex | 0.039 | | 0.039 | 0.262 | | 0.192 | 1.4 |
| marine | 0.353 | 0.293 | 0.052 | 4.609 | 2.230 | 0.335 | 6.7 |
| all | 0.517 | 0.455 | 0.088 | 5.511 | 3.164 | 0.466 | 6.8 |
| dual | 0.480 | 0.342 | 0.052 | 3.785 | 2.538 | 0.292 | 8.7 |

Peak RSS (MB, goSPL rank 0 / FastScape): 500k marine 1850 / 1070, all 2999 / 897.
At 500k the marine diffusion number of a step is ~2 (141 m cells), so the adaptive
Picard count stays at its cap of 20 sub-steps; the marine stage (`sea`) is still 1.35 s
of the 2.23 s marine step (diffusion ~0.9 s, marine cascade `_distOcean` ~0.56 s).

## Final comparison, 1 / 4 / 8 ranks (goSPL c8e5840, 2026-11-28)

Frozen snapshot of `c8e5840` (`compare_final.sh`, `compare_np8.sh`; logs
`compare_final.log`, `compare_np8.log`). FastScape serial. Median s/step; ratio = goSPL ÷
FastScape. Marine runs use the defaults (`picardDiff` 0.25, Picard with Jacobi solves).

| Size | Scenario | FastScape | goSPL np=1 | np=4 | np=8 | ratio np=1 / 4 / 8 |
|---|---|---|---|---|---|---|
| 100k | base | 0.028 | 0.083 | 0.030 | 0.026 | 3.0 / 1.1 / 0.9 |
| 100k | mfd | 0.029 | 0.146 | 0.056 | 0.041 | 5.0 / 1.9 / 1.4 |
| 100k | ed | 0.053 | 0.314 | 0.125 | 0.109 | 5.9 / 2.4 / 2.1 |
| 100k | flex | 0.039 | 0.123 | 0.039 | 0.034 | 3.2 / 1.0 / 0.9 |
| 100k | marine | 0.053 | 0.490 | 0.213 | 0.187 | 9.2 / 4.0 / 3.5 |
| 100k | all | 0.089 | 0.917 | 0.377 | 0.298 | 10.3 / 4.2 / 3.3 |
| 100k | dual | 0.052 | 0.662 | 0.260 | 0.247 | 12.7 / 5.0 / 4.8 |
| 500k | base | 0.152 | 0.591 | 0.229 | 0.181 | 3.9 / 1.5 / 1.2 |
| 500k | mfd | 0.156 | 1.060 | 0.419 | 0.320 | 6.8 / 2.7 / 2.1 |
| 500k | ed | 0.308 | 2.163 | 0.886 | 0.708 | 7.0 / 2.9 / 2.3 |
| 500k | flex | 0.200 | 0.837 | 0.265 | 0.210 | 4.2 / 1.3 / 1.05 |
| 500k | marine | 0.279 | 3.409 | 1.353 | 1.240 | 12.2 / 4.8 / 4.4 |
| 500k | all | 0.469 | 5.656 | 2.298 | 2.091 | 12.1 / 4.9 / 4.5 |
| 500k | dual | 0.297 | 4.256 | 1.757 | 1.473 | 14.3 / 5.9 / 5.0 |

500k on 4 ranks against `cfaa9f9` (morning of 2026-11-28): marine 4.609 -> 1.353 s,
all 5.511 -> 2.298 s, dual 3.785 -> 1.757 s; the non-marine scenarios unchanged.
Peak RSS goSPL rank 0 (MB), 500k: np=1 3312 (base) to 6944 (all), np=8 1588-2631 (other
ranks 1068-2194); FastScape 299-882. 8 ranks gain little over 4 on the marine cases: the
margin puts the sea on a few ranks (load imbalance) and the eps-fill is serial.

## Marine scenarios with `marineSolver: linear` (goSPL 2c5d766, 2026-11-28)

`compare_linear.sh` (log `compare_linear.log`). Median s/step; in brackets the default
Picard (`picardDiff` 0.25) from the final comparison above; ratio = linear ÷ FastScape.

| Size | Scenario | FastScape | linear np=1 | np=4 | np=8 | ratio np=1 / 4 / 8 |
|---|---|---|---|---|---|---|
| 100k | marine | 0.053 | 0.459 (0.490) | 0.198 (0.213) | 0.183 (0.187) | 8.7 / 3.7 / 3.5 |
| 100k | all | 0.089 | 0.864 (0.917) | 0.363 (0.377) | 0.302 (0.298) | 9.7 / 4.1 / 3.4 |
| 100k | dual | 0.052 | 0.622 (0.662) | 0.246 (0.260) | 0.225 (0.247) | 12.0 / 4.7 / 4.3 |
| 500k | marine | 0.279 | 2.426 (3.409) | 1.061 (1.353) | 0.891 (1.240) | 8.7 / 3.8 / 3.2 |
| 500k | all | 0.469 | 4.760 (5.656) | 1.939 (2.298) | 1.745 (2.091) | 10.1 / 4.1 / 3.7 |
| 500k | dual | 0.297 | 3.263 (4.256) | 1.333 (1.757) | 1.208 (1.473) | 11.0 / 4.5 / 4.1 |

With one solve a step the marine diffusion is no longer the main cost. 500k marine on 4
ranks (1.04 s): flow accumulation 0.36 (run twice a step with deposition: fill 0.10,
cascade 0.12, solve 0.08, directions 0.06), marine stage 0.32, continental sediment
routing 0.21, hillslope 0.09, incision 0.03.

## Continental cascade in one pass, `reuseflow`, `marineRouteEvery` (2026-11-28)

**One-pass cascade through depressions** (`sedplex._distributeSedimentSweep`, now the
default). Per-step comparison with the rounds from the same state (`probe_sweep.py`, both
paths at every call, run continuing on the rounds): every depression keeps the same volume
and the load to the sea and the outlets is the same, to round-off, on the 100k margin
(marine, all = MFD + G + flexure, dual) at np=1 and np=3; on the flat noisy 100k mesh with
G = 1 (~3,000 depressions) the kept volume differs by ~1e-4 (the rounds drop a spill-over
below half a cell area; with that threshold off, round-off). Cascade time: 500k margin np=4
0.109 -> 0.064 s a step; 100k margin np=1 0.10-0.15 -> 0.03-0.05 s.

A free 21-step dual run at np=1 departs from the rounds at step 17 (deposited volume of the
step 1.708e9 vs 1.642e9 m3): a knife-edge lake event. The default (rounds) run with
`GOSPL_FLOW_DAG=0` and the np=3 runs (sweep on or off) take the same branch, np=2 / np=4 the
other. Not a sweep effect.

**Calibration of final-state comparisons (100k margin marine, 21 steps, erodep rms):**
sweep off vs on 0.009 m, np=4 vs np=1 0.05 m, K x 1.01: 8.4 m in the sea (ref 33 m), 1.8 m on
land (ref 25 m). The marine deposit lobes move with any small change of input, so 21-step
final states mostly measure that; one-step differences are the informative metric.

**`domain: reuseflow`** (one flow accumulation a step). One-step differences against the
default (outputs every step, `cmp_runs.py ... <step>`), erodep rms in the sea / on land:

| step | reuseflow | K x 1.01 |
|---|---|---|
| 1 | 0.18 / 0.07 m (ref 7.2 / 2.7) | 0.18 / 0.02 m |
| 2 | 0.67 / 0.06 m | 0.81 / 0.04 m |
| 3 | 1.07 / 0.08 m | 1.16 / 0.05 m |

Before the `_marineInput` fix the marine input of step 1 was 13 % too high (load passing
through cells eroded below sea level counted twice). 21 steps: deposit and erosion totals
within 0.1-0.7 %.

**`diffusion: marineRouteEvery`**: first reused step 3.3 m rms in the sea (ref 12 m, 27 %, max
81 m: relocated lobes, volumes conserved); N = 5: 3.3 / 4.5 / 6.2 / 7.3 m after 1-4 reused
steps (36 %). About 4x the K x 1.01 effect. Not recommended on such margins.

**Timing, 500k margin marine, np=4, s/step:** default 1.255, reuseflow 1.081,
marineRouteEvery 2 1.161, 5 1.090, reuseflow + marineRouteEvery 5 0.924, linear 0.982,
linear + reuseflow 0.788 (FastScape 0.279).

## goSPL vs FastScape, 1 / 4 / 8 ranks (goSPL 4a49db3, 2026-11-28)

goSPL commit `4a49db3` (one-pass cascades, `reuseflow` and `marineRouteEvery` options),
timed from a frozen snapshot (`snapshot_sweep`, `compare_sweep.sh`, log
`compare_sweep.log`; the 500k-node margin runs at 8 ranks re-timed on an idle machine,
`rerun_np8_500k.sh`, `compare_sweep_np8.log`). FastScape (fastscapelib-fortran 2.8.4, one
core) times from `compare_final.log` (unchanged code, same machine). Median time of a
step over 21 steps of 1 kyr; ratio = goSPL / FastScape. Apple M4 Max, macOS.

![goSPL vs FastScape](fastscape/figures/fig_fastscape_comparison.png)

The figures show 1 and 4 ranks (8 ranks are in the tables). `fig_fastscape_comparison.png`
(default settings) is made by `make_fastscape_figure.py`
(`--variant reuse` or `linreuse` for the options); the tables by
`make_fastscape_table.py`.


![goSPL fastest configuration vs FastScape](fastscape/figures/fig_fastscape_comparison_fastest.png)

**Default settings, s/step (ratio to FastScape):**

| Nodes | Scenario | FastScape 1 core | goSPL 1 rank | 4 ranks | 8 ranks |
|---|---|---|---|---|---|
| 100k | base | 0.028 | 0.086 (3.1x) | 0.030 (1.1x) | 0.028 (1.0x) |
| 100k | mfd | 0.029 | 0.150 (5.2x) | 0.055 (1.9x) | 0.042 (1.4x) |
| 100k | ed | 0.053 | 0.324 (6.1x) | 0.123 (2.3x) | 0.110 (2.1x) |
| 100k | flex | 0.039 | 0.123 (3.2x) | 0.039 (1.0x) | 0.039 (1.0x) |
| 100k | marine | 0.052 | 0.471 (9.0x) | 0.204 (3.9x) | 0.186 (3.5x) |
| 100k | all | 0.088 | 0.848 (9.6x) | 0.350 (4.0x) | 0.310 (3.5x) |
| 100k | dual | 0.052 | 0.601 (11.6x) | 0.238 (4.6x) | 0.243 (4.7x) |
| 500k | base | 0.152 | 0.603 (4.0x) | 0.227 (1.5x) | 0.182 (1.2x) |
| 500k | mfd | 0.156 | 1.073 (6.9x) | 0.424 (2.7x) | 0.337 (2.2x) |
| 500k | ed | 0.314 | 2.136 (6.8x) | 0.870 (2.8x) | 0.695 (2.2x) |
| 500k | flex | 0.199 | 0.864 (4.3x) | 0.264 (1.3x) | 0.208 (1.0x) |
| 500k | marine | 0.275 | 3.360 (12.2x) | 1.278 (4.7x) | 1.201 (4.4x) |
| 500k | all | 0.476 | 5.447 (11.4x) | 2.189 (4.6x) | 2.005 (4.2x) |
| 500k | dual | 0.295 | 3.992 (13.5x) | 1.601 (5.4x) | 1.386 (4.7x) |

Options (goSPL, s/step and ratio to FastScape):

| Nodes | Scenario | ranks | default | reuseflow | linear + reuseflow |
|---|---|---|---|---|---|
| 100k | ed | 1 | 0.324 (6.1x) | 0.258 (4.8x) | n/a |
| 100k | ed | 4 | 0.123 (2.3x) | 0.100 (1.9x) | n/a |
| 100k | ed | 8 | 0.110 (2.1x) | 0.088 (1.6x) | n/a |
| 100k | marine | 1 | 0.471 (9.0x) | 0.377 (7.2x) | 0.348 (6.6x) |
| 100k | marine | 4 | 0.204 (3.9x) | 0.169 (3.2x) | 0.154 (2.9x) |
| 100k | marine | 8 | 0.186 (3.5x) | 0.156 (3.0x) | 0.137 (2.6x) |
| 100k | all | 1 | 0.848 (9.6x) | 0.803 (9.1x) | 0.771 (8.7x) |
| 100k | all | 4 | 0.350 (4.0x) | 0.331 (3.7x) | 0.312 (3.5x) |
| 100k | all | 8 | 0.310 (3.5x) | 0.266 (3.0x) | 0.250 (2.8x) |
| 100k | dual | 1 | 0.601 (11.6x) | 0.514 (9.9x) | 0.494 (9.5x) |
| 100k | dual | 4 | 0.238 (4.6x) | 0.204 (3.9x) | 0.192 (3.7x) |
| 100k | dual | 8 | 0.243 (4.7x) | 0.195 (3.8x) | 0.176 (3.4x) |
| 500k | ed | 1 | 2.136 (6.8x) | 1.696 (5.4x) | n/a |
| 500k | ed | 4 | 0.870 (2.8x) | 0.686 (2.2x) | n/a |
| 500k | ed | 8 | 0.695 (2.2x) | 0.569 (1.8x) | n/a |
| 500k | marine | 1 | 3.360 (12.2x) | 2.861 (10.4x) | 1.871 (6.8x) |
| 500k | marine | 4 | 1.278 (4.7x) | 1.087 (4.0x) | 0.783 (2.9x) |
| 500k | marine | 8 | 1.201 (4.4x) | 1.066 (3.9x) | 0.709 (2.6x) |
| 500k | all | 1 | 5.447 (11.4x) | 5.339 (11.2x) | 4.223 (8.9x) |
| 500k | all | 4 | 2.189 (4.6x) | 2.081 (4.4x) | 1.730 (3.6x) |
| 500k | all | 8 | 2.005 (4.2x) | 1.918 (4.0x) | 1.539 (3.2x) |
| 500k | dual | 1 | 3.992 (13.5x) | 3.646 (12.3x) | 2.564 (8.7x) |
| 500k | dual | 4 | 1.601 (5.4x) | 1.525 (5.2x) | 1.028 (3.5x) |
| 500k | dual | 8 | 1.386 (4.7x) | 1.266 (4.3x) | 0.935 (3.2x) |

Peak RSS (MB), goSPL rank 0 / largest other rank, default; FastScape:

| Nodes | Scenario | FastScape | goSPL 1 rank | 4 ranks | 8 ranks |
|---|---|---|---|---|---|
| 100k | base | 88 | 1083/1083 | 810/743 | 802/669 |
| 100k | mfd | 82 | 1352/1352 | 874/831 | 840/760 |
| 100k | ed | 97 | 1267/1267 | 858/844 | 826/764 |
| 100k | flex | 108 | 1510/1510 | 916/848 | 893/742 |
| 100k | marine | 103 | 1351/1351 | 876/876 | 845/772 |
| 100k | all | 264 | 2185/2185 | 1160/1115 | 1003/904 |
| 100k | dual | 99 | 1568/1568 | 879/866 | 856/787 |
| 500k | base | 299 | 3507/3507 | 1799/1375 | 1573/1036 |
| 500k | mfd | 305 | 3398/3398 | 2308/2015 | 1935/1472 |
| 500k | ed | 398 | 3690/3690 | 2093/1785 | 1842/1348 |
| 500k | flex | 433 | 6374/6374 | 2394/2035 | 1971/1462 |
| 500k | marine | 882 | 3992/3992 | 2130/1786 | 1848/1601 |
| 500k | all | 512 | 7450/7450 | 3365/3093 | 2363/2175 |
| 500k | dual | 669 | 5038/5038 | 2440/2106 | 2046/1621 |

## What the two codes solve, and how to read the timings

The scenarios switch on the same options in both codes (single or multiple flow
directions, erosion with deposition `G`, flexure, marine deposition, two
lithologies) on meshes of the same number of nodes. They compare two different
numerical approaches, not the same computation done twice. The FastScape timings
are not an artefact of a poorly configured run: FastScape was called directly
(fastscapelib-fortran), with the options of each scenario, and for the problems it
solves its algorithms are close to optimal.

**What the timings include.** Each value is the median wall time of a step over 21
steps of 1 kyr, from a frozen copy of the code; the first step (which sets up
solvers and caches) is not counted, and outputs are written only before the first
and after the last step. Model set-up, input reading and output writing (including
the stratigraphy files) are therefore not included, for either code: quote the
values as time per computed step. The stratigraphic layers built during the dual
scenario (one every 3 kyr) are computation and are included.

**Run-to-run variance.** Repeated runs on the idle machine (`variance.log`) agree
within 1 to 3 % at 1 and 4 ranks (100k marine at 1 rank: 0.471, 0.464, 0.458 s;
500k marine at 4 ranks: 1.278, 1.266, 1.280 s; 500k base at 4 ranks: 0.227, 0.228,
0.228 s) and within about 7 % at 8 ranks on this 12-performance-core laptop (500k
all: 2.005, 2.056, 2.149 s). The 500k-node margin runs at 8 ranks of the first pass
overlapped other jobs and were 4 to 18 % slower; they were re-timed on the idle
machine (`compare_sweep_np8.log`) and only the re-timed values are used. The
FastScape timings come from the earlier comparison on the same machine; repeated
FastScape runs there agreed within 4 %.

**FastScape** (fastscapelib-fortran 2.8.4, read from its source, November 2026)
works on a regular grid (8 neighbours, implicit indexing) and runs on one core.
- Flow routing: steepest descent (or multiple directions) and the stack of Braun
  and Willett (2013), in O(n). Closed depressions are handled by Cordonnier et
  al.'s (2019) algorithm (`LocalMinima`): basins are linked through their sills by
  a minimum spanning tree and the receivers re-connected, so every node drains to
  the boundary in one pass; lakes get a nearly flat water surface.
- Stream power law: implicit, solved in one pass down the stack (n = 1); with
  deposition (`G`) a Gauss-Seidel iteration on the elevation. Sediment reaching a
  lake fills it up to its volume and the rest passes on in the same pass; the
  lake deposit is applied after the iteration, in proportion to the water depth.
- Hillslope diffusion: implicit, by alternating-direction (ADI) tridiagonal solves.
- Marine: the continental flux is summed down the stack to the coast, spread
  across the shelf by multiple flow directions up to a shelf surface (slope 1e-4
  below sea level), then a coupled silt and sand diffusion is solved by ADI,
  iterated to convergence (Yuan et al.).
- Flexure: spectral solution with sine FFTs on the grid (`Flexure2D`).

**goSPL** works on an unstructured Voronoi/Delaunay mesh (variable resolution,
flat or spherical) distributed over MPI ranks with PETSc.
- Every process reads neighbours through index tables (up to 12 per node) and
  exchanges halo values between ranks; the flow and sediment accumulations are
  sparse linear systems (since November 2026 solved in one pass along the
  drainage order inside each rank, with a few passes across ranks).
- Depressions are filled by a parallel priority flood that returns each lake's
  volume, spill point and filling curve; river sediment fills lakes up to their
  volume, and the deposit geometry depends on the lake (bottom-up fill, or inlet
  deltas spread by a non-linear diffusion in large deep lakes).
- Marine: river sediment is routed across the shelf on a smoothed,
  depression-filled seafloor, each cell keeping up to a clinoform surface, then
  spread by a non-linear diffusion whose coefficient depends on the fresh deposit
  (implicit, adaptive sub-steps), with two lithologies, porosity and compaction
  tracked in the stratigraphy.
- Flexure: finite elements on the mesh, solved by a parallel direct solver.
- The flow is accumulated twice a step by default (before the incision and on the
  eroded surface before the deposition); `domain: reuseflow` does it once, as
  FastScape.

**Reading the results.**
- On one core FastScape is faster in every scenario: by 3x to 4x for single flow
  direction and flexure, 5x to 7x for multiple flow directions and erosion with
  deposition, and 9x to 13.5x for the marine and dual-lithology scenarios (table
  above). On a regular grid its O(n) stack algorithms, ADI solves and FFT flexure
  have very little overhead per node; goSPL pays for the unstructured mesh
  (indirect addressing, larger stencils), for the PETSc and MPI machinery, and for
  general sparse solves where a structured grid allows a direct sweep.
- With 4 to 8 ranks goSPL comes within 1.0x to 5.4x of FastScape on one core with
  the default settings, and within 1.0x to 3.6x in its fastest configuration
  (`marineSolver: linear` and `domain: reuseflow`); it is not faster than FastScape
  per core in any scenario.
- 8 ranks bring little over 4 in the marine scenarios (500k nodes: 1.28 to 1.20 s a
  step): the marine stage scales poorly (a serial depression fill of the marine
  routing surface on rank 0, and the deposition concentrated on the ranks that hold
  the coast).
- Memory: FastScape needs about 0.1 to 0.9 GB; goSPL 0.8 to 1.5 GB per rank at 100k
  nodes and 1 to 7.5 GB at 500k, of which about 0.55 GB per rank is the fixed cost of
  importing PETSc, MPI and the Python libraries (table above).
- The gap is largest where the two codes do the most different work: the marine
  and dual-lithology scenarios (goSPL's clinoform routing, non-linear diffusion
  with sub-steps and stratigraphy against FastScape's shelf filling and ADI
  diffusion), and erosion with deposition (goSPL's coupled linear solve against
  FastScape's Gauss-Seidel sweeps). The codes are closest where the work is alike: single
  flow direction and flexure.
- The comparison is about cost only: we did not compare the landscapes the two
  codes produce, which differ by construction (grid against mesh, different
  marine and lake models). FastScape's marine and lake models are simpler by
  construction (shelf filling and a linear two-fraction diffusion; lakes filled in
  proportion to their depth within the routing pass), so the 9x to 13.5x of the
  marine and dual-lithology scenarios at one core are not a like-for-like speed
  comparison: they compare a simpler model with a more detailed one. The
  single-flow, multiple-flow and flexure scenarios are the closest to like-for-like.
- goSPL is built for what a regular serial grid cannot do: global spherical and
  variable-resolution meshes, millions of nodes on many ranks, and processes that
  FastScape does not include (lake volumes and deltas, stratigraphy with
  compaction, groundwater, ice, carbonates, gravity currents). FastScape is the
  faster tool for regional problems on a regular grid that fit its processes.

## Feature-branch processes after the performance merge (2026-11-28)

Branch `perf/feat-merge` (worktree `../gospl-featmerge`): `feat/gravity-carbonates-karst`
merged with `perf/flow-routing`, plus feature-side changes (gravity routing in one
drainage-order pass with all columns, `fracsweep`; wave energy with the drainage-order
solver; carbonate plume and clay-decay operators cached, plume on hypre; lithologies and
provenance carried through the continental and marine one-pass cascades; lithology
balancing stops on convergence). Each change has a guard against the old path at np=1
and np=3. Profiles: `bench_feature/prof_feature.py` on the goSPL-examples
`mixed_carbonate_clastic` margin (47,672 nodes, 700 m cells, 6 steps of 5 kyr, one
rank; `prof_before.txt` = feature branch as it is, with the same compiled extension;
`prof_after.txt`).

| Case | feature branch (s/step) | merged (s/step) | change |
|---|---|---|---|
| mixed (carbonates, dual lithology, flexure) | 3.32 | 2.08 | -37 % |
| gravity currents | 4.36 | 2.47 | -43 % |
| waves + coastal erosion | 3.64 | 2.20 | -40 % |

Gravity routing: 0.54 s a step -> negligible (one pass instead of 1 + up to 20 capped
+ one per column solves, for each route). What remains: the marine diffusion,
1.24-1.31 s of the step (Picard 0.72-0.80 s, lithology columns 0.49-0.55 s): with
`nonlinKm: 1000` on 700 m cells the diffusion number caps the sub-steps at 20, the
Jacobi path is rejected (contraction > 0.5), and each sub-step takes 2 Picard solves and
one solve per lithology column (~130 KSP solves a step, 6-10 Richardson + ILU iterations
each). MUMPS for these solves was slower (2.0 -> 6.5 s a step).

**Tracer columns of the marine diffusion solved together** (`hillslope._diffuseColumns`,
Fortran `richilu0` + `ilu0fact`, perf `93e8421`, merged): the same Richardson + ILU(0)
iteration as the per-column KSP on all columns at once, each sub-step started from the
linear extrapolation of the last two. Mixed carbonate margin, one rank:
`_diffuseProvTracers` 0.515 -> 0.399 s a step, step 2.108 -> 1.877 s (-11 %;
`GOSPL_COLUMN_BATCH=0` for the per-column path). Equal to the per-column solves to their
tolerance (2e-6 m on 10 m deposits). Two pitfalls on the way: f2py copied the C-ordered
`(columns, nodes)` arguments at every call (first version slower than the KSP), and the
halo updates first went through the shared `self.tmp`, which the caller holds across the
call (np>1 only: the carbonate and lithology partition tests differed by 3 to 30 m).
