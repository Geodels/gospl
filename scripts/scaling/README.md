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
   python3 -m venv --system-site-packages ~/gospl-nov26
   source ~/gospl-nov26/bin/activate
   # ... the pip install lines of installHPC.rst ...
   git clone -b feat/gravity-carbonates-karst https://github.com/Geodels/gospl.git gospl-nov26-src
   cd gospl-nov26-src && python3 -m pip install --no-deps --no-build-isolation .
   python3 -c "import gospl; print(gospl.__version__, gospl.__file__)"
   ```

2. **Use the inputs of the published sweeps** (same meshes, time step and
   processes): `input_10km.yml`, `input_8km.yml`, `input_5km.yml` with the mesh
   folders `vars_10/`, `vars_8/`, `vars_5/` (`mesh.npz`, 0.4 to 1.6 GB), in a
   folder on `/scratch/do20`; `campaign.sh` picks them up from the current
   folder. Each job writes its outputs to
   `scaling_<res>_<variant>/out_p<N>` (a copy of the input with the output
   folder changed), so jobs that run at the same time never share an output
   folder, and nothing is written next to the input.

3. **Check the submission, then submit** (from the input folder):

   ```bash
   cd /scratch/do20/$USER/scaling
   export GOSPL_VENV=$HOME/gospl-nov26/bin/activate
   DRYRUN=1 ~/gospl-nov26-src/scripts/scaling/campaign.sh    # print the qsub commands
   ~/gospl-nov26-src/scripts/scaling/campaign.sh             # the three meshes
   # a variant on one mesh only, e.g. the fastest settings:
   RESOLUTIONS=10km VARIANTS=fast ~/gospl-nov26-src/scripts/scaling/campaign.sh
   ```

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
   ```

   `analyze_scaling.py --metric run` gives the metric of the published sweeps
   (the whole timed run, set-up step included).

5. **Update the docs**: copy each `summary/scaling_summary.csv` to
   `docs/user_guide/scaling/scaling_<res>km.csv` (keep the old files, e.g. as
   `scaling_<res>km_2026-06.csv`, for the comparison), run
   `python docs/user_guide/scaling/make_scaling_figure.py`, and update the
   tables and text of `docs/user_guide/hpc_scaling.rst` and the paragraph of
   `docs/tech_guide/benchmarks.rst` (Parallel scaling).

### One sweep by hand

```bash
PROJECT=do20 GOSPL_VENV=$HOME/gospl-nov26/bin/activate RES=10km STEPS=6 \
WALLTIME_MAP="16=01:30:00,24=01:00:00" WALLTIME=00:30:00 \
    ./submit_sweep.sh /scratch/do20/$USER/scaling/input_10km.yml 16 24 48 96 144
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
