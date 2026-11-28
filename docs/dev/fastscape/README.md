# FastScape comparison and performance kit (November 2026)

Copied from the working folder `bench_fastscape/` used for the work recorded in
`docs/dev/FASTSCAPE_COMPARISON.md`. The meshes (`mesh_*.npz`, `*_margin.npz`) and run
outputs are not kept: `make_mesh.py` and `spinup.py` regenerate the meshes.

- `scripts/make_mesh.py`, `spinup.py`: the 100k / 500k-node square meshes (pit-free,
  dissected after a spin-up) and the margin meshes.
- `scripts/run_bench.py`: goSPL timing of a scenario (`--scenario base|mfd|ed|flex|marine|all|dual`,
  `-n` ranks); median step time from the `--summary` record, peak memory per rank. Uses
  `option_cost_feat.py` (copy of `scripts/option_cost.py` of the feature branch).
  Environment variables: `GOSPL_SNAPSHOT` (time a frozen copy of the code),
  `REUSE_FLOW`, `MARINE_EVERY`, `MARINE_SOLVER`, `PICARD_*`, `SPL_K`, `TAG`, `TOUT`.
- `scripts/fastscape_bench.py`: the same scenarios with fastscapelib-fortran 2.8.4
  called directly; run with the Python of a `fastscape` environment (xarray-simlab 0.5
  does not work with its numpy 2.5 / zarr 3).
- `scripts/compare_final.sh`, `compare_sweep.sh`, `compare_linear.sh`,
  `rerun_np8_500k.sh`: the comparison runs (logs in `logs/`: one line per run, time per
  step and peak memory).
- `scripts/make_fastscape_figure.py` (`--ranks 4`, `--variant default|reuse|linreuse|fastest`)
  and `make_fastscape_table.py`: the figures (`figures/`) and tables from the logs.
- `scripts/refcheck.py`: bitwise check of a code change against saved references at
  np=1 and np=3; `cmp_runs.py`: field differences between two runs;
  `probe_sweep.py`: the one-pass continental cascade against the iterative rounds
  from the same state at every step; `sed_profile.py`: time per sub-stage;
  `prof_feature.py`: cProfile of a feature-branch case (`logs/prof_before.txt`,
  `prof_after.txt`).

The scripts were run from the working folder; paths inside them (snapshots, mesh
names, the goSPL-examples location) may need adjusting to rerun them elsewhere.
