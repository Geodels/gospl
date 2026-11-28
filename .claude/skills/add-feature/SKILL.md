---
name: add-feature
description: Add a new opt-in physical process, model option, output field, forcing or solver to goSPL without breaking the init order, MPI safety, the destroy list or byte-identical behaviour when off. Use when implementing a new feature, a new YAML key/block, a new output or a new PETSc solver.
---

# Add a feature to goSPL

Read the root `AGENTS.md` and the subsystem `AGENTS.md` for every directory you will
touch. Step-specific guides: `docs/HOW_TO_ADD_FORCING.md`, `docs/HOW_TO_ADD_OUTPUT.md`.

## 1. Design
- Opt-in, behind a flag parsed from YAML; **byte-identical when off**. Write down the
  conservation law or analytical limit it should satisfy: that is your test.
- Long features get a `docs/DESIGN_<NAME>.md` with phases (see the existing ones).

## 2. Parse the input (`gospl/tools/inputparser.py`, high-risk)
- New block → a `_readX` / `_extraX` method in the chain; the `_extra*` methods are
  mandatory continuations, so call yours from the right parent.
- Defaults via `self._get_param(...)` or `section.get(key, default)`; never
  `try/except KeyError` for a default. Required keys keep their diagnostic + raise.
- A new forcing DataFrame column is read by NAME (`df.at[nb, col]`), never `iloc`.
- Constants go in `gospl/tools/constants.py` AND the AGENTS.md Magic numbers table.

## 3. State and init order (`gospl/model.py`)
- Allocate in the mixin's `__init__` ONLY when the flag is on; set cached solver /
  operator attributes to `None` unconditionally so `destroy_DMPlex` is safe.
- Check the init-order table (AGENTS.md > The Model god-class): you may only read
  attributes set by earlier mixins. Never switch the chain to `super()`.
- Every persistent Vec/Mat/KSP/SNES/TS → the `destroy_DMPlex` list in
  `mesher/unstructuredmesh.py`.

## 4. Numerics
- Hot-path solver → CACHED pattern (create lazily, store `self._x`, own options
  prefix, never destroy per step). Nested fieldsplit → AD-HOC (create/destroy per
  call). Add the row to the AGENTS.md solver table.
- Assembly: owned rows only, or one of the three safe patterns (MPI contract #2).
- Collectives on every rank; a rank-local decision gating one is reduced first.
  Run `python scripts/lint_mpi_collectives.py`.
- Scratch Vecs (`tmp`, `tmpL`, `tmp1`, `h`, `hl`, `dh`, ...): document which you use in
  the docstring and leave them in a defined state.
- Erosion code reads the `i`-suffix drainage arrays (`rcvIDi`, `wghtVali`, `fMati`).
- Keep `Eb`/`EbLocal` in the thickness-rate convention (positive = deposition).

## 5. Outputs and restart
Follow `docs/HOW_TO_ADD_OUTPUT.md`: HDF5 dataset AND XDMF entry, gated on the flag;
restore model-memory state in `outmesh.readData` (robust to older outputs that lack
it). Add a `gospl/tools/runsummary.py` event or field if the feature has a solver
outcome worth surfacing.

## 6. Tests (in the module for the subsystem, see tests/README.md)
- Opt-in parse + allocation test; off-path byte-identity test.
- Conservation / invariant test that is red without the feature's key line.
- `mpi`-marked np=1 vs np=2 test if the feature communicates
  (`tests/test_parallel.py`), and `python scripts/ab_partition.py` on its fixture.
- An analytical benchmark in `benchmarks/` if a closed form exists
  (`benchmarks/AGENTS.md`).
- `pytest tests/ -n 4` and `pytest benchmarks/ -m benchmark` green.

## 6b. Performance (speed and memory)
Follow AGENTS.md > Performance of a new process. In short:
- Measure with the feature on vs off and vs `dev`: two mesh sizes (100k, 500k),
  1/4/8 ranks, time per step and per sub-stage (`--profile`,
  `scripts/stage_profile.py` with the new methods added, `cProfile` on one
  rank), memory per rank (`scripts/mem_profile.py` at two rank counts), from a
  frozen snapshot on an idle machine; against FastScape where it has the process.
- Optimise the largest sub-stage first: drainage-order sweeps instead of
  iterated passes, one-pass CSR assembly, cached operators with a collective
  rebuild decision, matrix-free iterations with an error bound, active rows
  only, Fortran kernels with contiguous inner loops, no whole-mesh arrays per
  rank, no needless collectives or serial rank-0 stages.
- Verify each optimisation: bit-identical at np=1 and np=3 where it should be,
  otherwise a one-step difference calibrated against a small physical
  perturbation. A faster but less accurate path is an opt-in with its measured
  error. Record the numbers in the docs and the changelog.

## 7. Docs
- **Inputs** (user guide, `docs/user_guide/surfproc.rst`, `marine.rst`,
  `carbonates.rst` or the relevant page): every key with its meaning, unit and default, what it does to
  the result, and a commented example block.
- **Governing equations** (`docs/tech_guide/`): the law, its parameters and units,
  the discretisation and solver, the benchmark or test that checks it.
- **Solver** (`docs/tech_guide/solvers.rst`): the default (method, preconditioner,
  tolerances, fallback), the alternatives you TESTED and how they compared, and
  how to select them (input keys or `PETSC_OPTIONS` with the solver's prefix).
- **Outputs** (`docs/user_guide/outputs.rst`): every new field (name, meaning,
  units, when written), restart-only datasets included.
- **Cost** (`docs/user_guide/cost.rst`): add the option to
  `VARIANTS` in `scripts/option_cost.py`, rerun it and `scripts/option_scaling.py`,
  refresh the tables, figures and text.
- Every new method in BOTH the `autosummary` and `automethod` lists of its
  `docs/api_ref/*_ref.rst`. Update the subsystem `AGENTS.md`, add a
  `docs/dev/CHANGELOG_DEV.md` row.
