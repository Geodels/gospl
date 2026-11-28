# DESIGN: drainage-order (DAG) solve of the routing systems

Branch `perf/flow-routing`, 2026-11-28. Status: D1-D3 done (D4 docs done with them).

## 1. Why

Every routing system of goSPL is `(I - W^T) q = b`: the discharge (fatal solve), the
depression-overflow cascade, the sediment loads (`sedplex._getSedFlux`), the ice discharge,
the river solutes. `W` holds the receiver weights of each node (single or multiple flow
directions), so the matrix is a permuted triangular matrix whenever the drainage graph is
acyclic: sorted so that every donor comes before its receivers, it is lower triangular, and
`q` follows from ONE sweep, `q_r = b_r + sum_{donors i} w_ir q_i`, in O(nnz). This is what
FastScape does with its stack (Braun & Willett 2013).

goSPL solves it instead with Krylov iterations:

- the primary `fgmres(30)` + ILU(0) in mesh order needs roughly one iteration per cell along
  the longest flow path (hundreds), and stalls on single-file chains (FIXED_BUGS, 2026-11-28);
- the exact rescue (`_solveIDAExact`, sticky) factors each rank's block with LU: exact, one
  iteration serially, but the factorisation costs ~90 ms per solve on 500k nodes (`nd`
  ordering; `qmd` 30x more), two solves a step.

Benchmark (500k-node square, SPL + hillslope, one rank): the routing solves take ~0.18 s of
a 0.96 s step; serial FastScape's whole step is 0.14 s.

## 2. Method

Block Jacobi across ranks with an EXACT local solve in drainage order, inside the existing
Krylov method:

- `fgmres` + `PCSHELL`; the shell applies the inverse of the rank's diagonal block (owned
  rows and columns, `Mat.getDiagonalBlock()`), computed by a topological sweep instead of LU.
  Mathematically the same preconditioner as `bjacobi` + `lu`, so the iteration counts are the
  same (1 serially, the number of partition crossings along the longest path in parallel);
  only the cost of a block solve changes (O(nnz), no factorisation).
- The order is found once per matrix (`setUp`, Kahn's algorithm on the non-zero off-diagonal
  entries: a row waits for the rows of its non-zero columns) and reused at every application.
  Zero-valued entries (padded receivers of weight 0) are not dependencies, so they cannot
  create false cycles.
- Generic: row `r` gives `x_r = (b_r - sum_{j != r} a_rj x_j) / a_rr`, so the same kernel solves
  any matrix whose off-diagonal graph is acyclic (later: the SPL erosion matrix, phase D3).

## 3. Cycles

A cycle (a closed 2-cycle on flats, the singular blocks of FIXED_BUGS) leaves rows that Kahn
never reaches. `dagorder` reports how many rows it ordered; if any rank has a cycle (global
`LOR`), the solve uses the existing LU path for that matrix, so the rescue, the repair
(`_pondRoutingRegion`) and the bounded fallback keep their behaviour.

## 4. Kernels (`fortran/functions.F90` + `.pyf`)

- `dagorder(ia, ja, aa, order, nord, n, nnz)`: CSR in (0-based `ia`/`ja` from SciPy/PETSc),
  `order` (0-based row ids, donors first) and `nord` (rows ordered; `< n` means a cycle).
  Counting-sort transpose of the dependency graph, then a FIFO queue. O(n + nnz), two
  `(n)` work arrays and one `(nnz)`.
- `dagsweep(ia, ja, aa, order, nord, b, x, n, nnz)`: one pass in `order`.
  Rows not ordered keep `x = b / a_rr` (only reached if called on a cyclic block).

No fixed-width table, no module state: nothing for `definetin` to free.

## 5. Phases

- **D1** kernels, `_DAGBlockPC`, used inside `_solveIDAExact` instead of `lu` (env
  `GOSPL_FLOW_DAG=0` keeps LU). Check: same solutions as LU to round-off on the benchmark set
  and the test suite; timing.
- **D2** the DAG path as the PRIMARY routing solver (it is cheaper than ILU fgmres even on
  short multi-direction paths: one sweep per iteration, no restarts), the ILU primary kept
  behind an option. Partition checks (`scripts/ab_partition.py -n 2/3/4`), `pytest -m mpi`.
- **D3** the SPL erosion matrix (`SPL._eroMats`: rows depend on their receivers) with the
  same kernel.
- **D4** docs: `solvers.rst`, `flow/AGENTS.md`, CHANGELOG, benchmark tables.

## 6. Results (500k-node square, SPL + hillslope, M4 Max, median s/step)

| Case | before (LU rescue, ILU primary) | D1 (sweep in the rescue) | D2 (sweep first) | D3 (+ SPL) |
|---|---|---|---|---|
| dissected np=1 | 0.954 | 0.851 | 0.853 | 0.823 |
| pre-filled np=1 | 1.396 | 1.338 | 1.309 | 1.295 |
| noisy flat np=1 | 4.075 | 4.062 | 1.374 | 1.347 |
| dissected np=4 | 0.306 | 0.281 | 0.280 | 0.274 |
| noisy flat np=4 | 1.231 | 1.203 | 0.527 | 0.525 |

Final fields vs LU: elevation within 1e-10 m, discharge 1e-15 relative (D1); vs the ILU
primary: elevation within 1e-8 m, discharge 1e-8 relative (its `rtol`, D2). Peak memory
rank 0 at np=1: 3.7 -> 3.2 GB (no LU factors). Partition check (`ab_partition`, 100k
dissected, np=1 vs 2/3/4): routing fields equal to 1e-16; the remaining 2e-5 m in
`cumED` comes from the hillslope diffusion and is unchanged by D1-D3. Kernels: 18 ms to
order and 9.5 ms to sweep a 500k-node tree (SciPy LU 290 ms).

The solves that use it: every routing solve (`seed=True` or `route=True`), and with
`dag=True` the SPL matrix (`SPL._getEroDepRate`) and the `fMati` integrations that are not
flagged as routing (`nlSPL`, `soilSPL`, groundwater river solutes).
