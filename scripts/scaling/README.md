# goSPL parallel-scaling harness

Tools to measure how goSPL scales across CPU counts and where the wall-clock
time goes. Built around the wall-clock phase profiler (`gospl/tools/profiler.py`,
enabled with `Model(..., profile=True)` or YAML `output: profile: true`).

| File | Role |
|---|---|
| `run_scaling.py` | mpirun/srun entry point: runs a capped number of steps with profiling, writes `scaling_p<N>.json` (timings + speedup inputs + peak RSS). `--steps` caps downward only (never past the input's forcing range); `--verbose` enables per-phase + solver monitors; `--set ATTR=VALUE` overrides model attributes (e.g. `--set soil_solver=qn`) without editing the YAML. |
| `local_sweep.sh` | **Workstation** driver: runs ranks 1–6 (default) sequentially under `mpirun`, writes `scaling_p<N>.json`, then auto-runs `analyze_scaling.py`. The local counterpart of `submit_sweep.sh`. |
| `gadi.pbs` | PBS job for **one** rank count on NCI Gadi (native module build; project `do20` by default). Launches `RANKS` MPI ranks — deliberately **not** `NCPUS` (a reserved Gadi variable auto-set to the node core count, which silently shadowed any override above 48) — and sets `I_MPI_HYDRA_BRANCH_COUNT` so Intel-MPI spans multiple nodes (without it, >48-rank jobs all ran on one node and overwrote `scaling_p0048.json`). Runs the driver given by `DRIVER` (PBS runs a spooled copy of the job script, so it cannot find the driver next to itself); `YAMLSET` edits the input, `GOSPL_ENV` sets environment switches. |
| `submit_sweep.sh` | qsub's `gadi.pbs` once per rank count, sizing each job's `ncpus`/`mem` (whole-node memory by default, `MEM_MODE=fullnode`), optionally chaining them (`DEPEND=1`); `VARIANT`/`YAMLSET`/`GOSPL_ENV` for a variant of the input; `DRYRUN=1` prints the qsub commands. |
| `campaign.sh` | The three global meshes of the user guide (10, 8, 5 km) at the rank counts of the published sweeps, for one or more variants (`default`, `reuseflow`, `fast`, `nodag`). |
| `make_feature_maps.py` | Builds `features.npz` next to a global mesh (provenance classes, sea-surface temperature, pelagic carbonate rain from the node coordinates) for the feature variants. |
| `variants/*.yml` | Overlays merged into the input for the feature variants (`--overlay`). |
| `inputs/input_<res>km.yml` | The inputs of the published sweeps, with paths relative to their folder (put them next to `vars_<res>/`). |
| `feature_cost.py` | Cost of each feature variant against the default at the same rank counts. |
| `compare_published.py` | Compares a new sweep with the sweep published in the user guide (`docs/user_guide/scaling/scaling_<res>km.csv`): same number of steps, set-up step included, plus the new median step and memory of rank 0 and the other ranks. |
| `analyze_scaling.py` | Reads all `scaling_p*.json`, computes speedup/efficiency, writes CSV + Markdown + plots to `results/scaling/`. |
| `plot_scaling.py` | Plots speedup + efficiency from a `scaling_summary.csv` **alone** (when the per-run `scaling_p*.json` are no longer around). Baselines to the smallest rank count; overlays the Amdahl-absolute curve if present. |

## What it measures

- **Strong scaling**: same problem, more ranks → speedup `S(p)=T(base)/T(p)` and
  efficiency `E(p)=S·base/p`.
- **Per-phase wall time** (`flow`, `erosion`, `sed`, `sea`, `hillslope`,
  `flexure`, `ice`, `till`, `strat`, `forcing`, `tectonics`, `output`) with a
  cross-rank **load-imbalance** ratio (`max/mean`; 1.0 = balanced).
- **Peak RSS per rank** — surfaces the global-array (`mpoints`) memory patterns
  that don't shrink as you add ranks.

`--io off` (the default) pushes the output cadence past the shortened end time
so the numbers reflect compute + communication, not HDF5 bandwidth. Do one
sweep with `--io on` to quantify the I/O share.

## Quick local check (workstation)

Easiest — the 1→6 rank sweep + analysis in one go (run from the input's dir):

```bash
STEPS=5 IO=off bash scripts/scaling/local_sweep.sh input.yml
# -> scaling_results/scaling_p000N.json + scaling_results/summary/{csv,md,png}
```

Or drive `run_scaling.py` directly (e.g. to profile / tune a single config):

```bash
# one step, verbose, force a solver choice without editing the YAML:
mpirun -n 1 python scripts/scaling/run_scaling.py \
    -i input.yml --steps 1 --io off --outdir /tmp/sc --verbose --set soil_solver=qn
```

> The bundled fixtures (~3.8k nodes) are **far too small** to scale past a few
> ranks — partitions become dominated by halo/communication. Use them only to
> check the harness runs. For real numbers, point `-i` at a
> production-resolution global-sphere input. On a single workstation, strong
> scaling also plateaus at a few cores (shared memory bandwidth); the true
> verdict needs a multi-node HPC run.

## On NCI Gadi

### November 2026 campaign (project do20)

The sweeps in the user guide (`docs/user_guide/hpc_scaling.rst`) were measured
before the November 2026 changes (drainage-order solves, one-pass sediment
cascades, memory that scales with the partition). To redo them with the current
code:

1. **Build the branch on Gadi**, in a new virtual environment so the production
   one is left alone (the recipe of `docs/getting_started/installHPC.rst`, native
   install; the Fortran kernels changed, so the extension must be rebuilt):

   ```bash
   module load intel-mpi/2021.13.0 hdf5/1.12.1p petsc/3.21.3 \
               netcdf/4.9.2p intel-mkl/2023.2.0 python3/3.11.7
   export PYTHONPATH="${PYTHONPATH:-}:/apps/petsc/3.21.3/lib/mpich/Intel"
   export PYTHONNOUSERSITE=1      # before pip: see below
   python3 -m venv --system-site-packages ~/gospl-nov26
   source ~/gospl-nov26/bin/activate
   python3 -m pip install --no-cache-dir "numpy<2" "astropy<8" "packaging>=25" \
       ninja meson meson_python mpi4py netCDF4 h5py vtk xarray ruamel.yaml \
       numpy-indexed pyshtools
   python3 -m pip check           # no broken requirements
   git clone -b feat/gravity-carbonates-karst https://github.com/Geodels/gospl.git gospl-nov26-src
   cd gospl-nov26-src && python3 -m pip install --no-deps --no-build-isolation .
   cd ~ && python3 -c "import mpi4py, petsc4py, h5py, netCDF4, vtk, ruamel.yaml, numpy_indexed, pyshtools, gospl; print(gospl.__file__, mpi4py.__file__)"
   ```

   Two traps, both met on the first install (2026-11-29), and documented in
   `docs/getting_started/installHPC.rst` (*Installing a development branch*):
   without `PYTHONNOUSERSITE=1`, `pip` skips packages already in `~/.local`,
   which the jobs then cannot import (`No module named 'mpi4py'`, the jobs set
   `PYTHONNOUSERSITE=1`); without `"numpy<2"`, `pyshtools` pulls astropy 8 and
   numpy 2 into the venv, which Gadi's petsc4py 3.21 and the goSPL build (made
   against numpy 1.26) cannot use. The printed paths must be in `~/gospl-nov26`
   or the system Python, never in `~/.local`.

2. **Put the data in one folder on `/scratch/do20`** (here `/scratch/do20/$USER/new_scaling`): the inputs of the
   published sweeps (`scripts/scaling/inputs/input_10km.yml`, `input_8km.yml`,
   `input_5km.yml`, with paths relative to their folder;
   the June 2026 originals are in the git history) and the mesh folders
   `vars_10/`, `vars_8/`, `vars_5/` (`mesh.npz`, 0.4 to 1.6 GB). Then build the
   maps of the feature variants next to each mesh (provenance classes,
   sea-surface temperature, pelagic carbonate rain, all from the node
   coordinates):

   ```bash
   cd /scratch/do20/$USER/new_scaling
   cp ~/gospl-nov26-src/scripts/scaling/inputs/input_*km.yml .
   python3 ~/gospl-nov26-src/scripts/scaling/make_feature_maps.py vars_*/mesh.npz
   ```

   Each job writes its outputs to `scaling_<res>_<variant>/out_p<N>` (a copy of
   the input with the output folder changed, and the variant's overlays
   merged), so jobs that run at the same time never share an output folder.

3. **Check the submission, run one job, then submit** (from the data folder):

   ```bash
   cd /scratch/do20/$USER/new_scaling
   export GOSPL_VENV=$HOME/gospl-nov26/bin/activate
   C=~/gospl-nov26-src/scripts/scaling/campaign.sh
   DRYRUN=1 $C                  # print the qsub commands (check -P do20)
   RESOLUTIONS=10km PARTS=scaling RANKS_10KM=48 $C   # one test job first
   #   -> scaling_10km_default/scaling_p0048.json, log ends "[gadi_scaling] done"
   $C                           # strong scaling of the three meshes + feature costs
   PARTS=scaling $C             # only the strong scaling
   PARTS=features $C            # only the feature costs
   FEATURES="gravity carbonate" FEATURE_RANKS="96" PARTS=features $C
   ```

   - **Strong scaling** (`PARTS=scaling`): the three meshes at the rank counts
     of the published sweeps (16 to 288 ranks at 10 km, 24 to 384 at 8 km, 96
     to 528 at 5 km), variant `default` (`VARIANTS` adds others, e.g.
     `reuseflow`, `fast`, `nodag`).
   - **Feature costs** (`PARTS=features`): the 10 km mesh (`FEATURE_RES`) at 48,
     96 and 192 ranks (`FEATURE_RANKS`), one sweep per variant: `dual`,
     `provenance`, `gravity`, `carbonate`, `waves` (carbonate + waves + coastal
     erosion), `groundwater`, `soil`, `reuseflow`, `fast` (reuseflow +
     `marineSolver: linear`). On the 370k-node global test mesh at 4 ranks the
     soil step took up to 350 s with the former SNES solver and about 8 s with
     the Newton solve of 2026-11-29 (2.4 s without soil). The feature variants are overlays merged into
     the input (`variants/*.yml`, `--overlay` of `run_scaling.py`; `@MESH@`
     stands for the mesh folder). The reference is the `default` sweep of the
     scaling part at the same rank counts.

   Each run does 6 steps (`STEPS`): the first sets up the solvers and is left
   out of the median step time. Every job asks for the whole memory of its
   nodes (`MEM_MODE=fullnode`, 190 GB a node): below 48 ranks the job then has
   its node to itself (no other job shares the memory bandwidth; Gadi charges
   the whole node), and rank 0, which builds the serial mesh, has room.

4. **Analyse** (login node, same modules and venv):

   ```bash
   S=~/gospl-nov26-src/scripts/scaling
   for d in scaling_10km_default scaling_8km_default scaling_5km_default; do
       python $S/analyze_scaling.py $d -o $d/summary     # median step (default)
   done
   python $S/compare_published.py scaling_10km_default --res 10 --old-steps 3 \
       --png compare_10km.png
   python $S/feature_cost.py . --res 10km --md feature_cost.md --png feature_cost.png
   ```

   `analyze_scaling.py --metric run` gives the metric of the published sweeps
   (the whole timed run, set-up step included). `feature_cost.py` gives, for
   each variant, the median step and its ratio to `default` at each rank
   count, its speedup from 48 to 192 ranks, the memory of rank 0 and of the
   other ranks, and the phases that grew most.

5. **Update the docs**: copy each `summary/scaling_summary.csv` to
   `docs/user_guide/scaling/scaling_<res>km.csv` (keep the old files, e.g. as
   `scaling_<res>km_2026-06.csv`, for the comparison), run
   `python docs/user_guide/scaling/make_scaling_figure.py`, and update the
   tables and text of `docs/user_guide/hpc_scaling.rst` and the paragraph of
   `docs/tech_guide/benchmarks.rst` (Parallel scaling); the feature costs go
   to the same page.

### One sweep by hand

```bash
SCALING_PROJECT=do20 GOSPL_VENV=$HOME/gospl-nov26/bin/activate RES=10km STEPS=6 \
WALLTIME_MAP="16=01:30:00,24=01:00:00" WALLTIME=00:30:00 \
    ./submit_sweep.sh /scratch/do20/$USER/new_scaling/input_10km.yml 16 24 48 96 144
```

Counts above 48 must be whole nodes (96, 144, ...). `DEPEND=1` chains the jobs
(one at a time). After the jobs finish:
`python analyze_scaling.py scaling_10km_default -o scaling_10km_default/summary`.

## Plotting the results

`analyze_scaling.py` writes the plots directly. If you only kept the summary CSV
(the per-run `scaling_p*.json` are gone), regenerate the speedup/efficiency
figure from the CSV alone:

```bash
python plot_scaling.py scaling_summary.csv scaling.png
```

> **No 1-CPU baseline needed.** A production global model is memory-infeasible at
> low rank counts (before November 2026 the 5.9M-node mesh needed ~6.5 GB on its
> heaviest rank and could not start under ~16 ranks). Both `analyze_scaling.py` and
> `plot_scaling.py` therefore **baseline to the smallest rank count in the
> sweep** (`p0`): speedup `S(p)=T(p0)/T(p)`, efficiency `E(p)=S·p0/p`, ideal line
> `p/p0`. State "baseline = `p0` ranks" in any caption. Efficiency can read
> **>100 %** at the first few steps up from `p0` when the `p0` run is itself
> memory-bandwidth bound — that is real (superlinear) and expected; the
> Amdahl-absolute columns (`*_abs_amdahl`) give the extrapolated vs-1-rank view
> that avoids the artifact.

## Reading the results

- **Efficiency falling off a cliff at some p** → that's where communication /
  serial sections dominate. Cross-reference the per-phase plot: a phase whose
  *mean* time stops dropping (or grows) with more ranks is the culprit.
- **High imbalance (`max/mean` ≫ 1)** on a phase → load imbalance (uneven
  partition work, e.g. all the ocean/ice on a few ranks).
- **`rss_max_mb_per_rank` flat or rising with p** → a global-sized
  (`mpoints`) allocation that doesn't decompose (the known flexure / advection /
  marine `_matOcean` patterns — see the parallel-performance plan).

Use `--steps` large enough that per-step cost dwarfs init, but small enough to
keep the sweep cheap; 20–50 steps is usually plenty.
