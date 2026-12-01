"""
goSPL — parallel landscape-evolution model.

Single PETSc initialization site. Until 2026-06 every submodule called
``petsc4py.init(sys.argv)`` at module import time (15 files); that pattern
was harmless (the call is idempotent) but obscured where PETSc state was
actually being created. The audit (REFACTOR_AUDIT.md §1.2) flagged this
as worth consolidating; AGENTS.md > MPI contract notes the same.

Because Python runs ``gospl/__init__.py`` before any submodule of the
``gospl`` package, this single call guarantees PETSc is initialised
before any module-level code in submodules executes (e.g.
``MPIrank = petsc4py.PETSc.COMM_WORLD.Get_rank()`` in flowplex.py, which
runs at import time and requires PETSc to be live).

Do NOT re-introduce ``petsc4py.init`` in submodules. If you need PETSc
in a new file, just ``import petsc4py`` and use ``petsc4py.PETSc.X``
directly — init is guaranteed by the time your module loads.
"""

import sys

import petsc4py

petsc4py.init(sys.argv)

# goSPL's communicator. Every goSPL collective (mpi4py and PETSc) runs on
# PETSc's world communicator: MPI_COMM_WORLD by default, or a sub-
# communicator when the program initialises PETSc on one BEFORE importing
# goSPL, so goSPL can run on part of the ranks of a coupled job:
#
#     sub = MPI.COMM_WORLD.Split(color, key)
#     if color == 0:
#         import petsc4py
#         petsc4py.init(sys.argv, comm=sub)   # goSPL's init is then a no-op
#         from gospl.model import Model
#
# Use `from gospl import COMM` for raw mpi4py collectives (Allreduce, bcast,
# gather, Barrier, Abort), never `MPI.COMM_WORLD`, and
# `petsc4py.PETSc.COMM_WORLD` to create PETSc objects (both are this
# communicator). `tests/test_contracts.py` forbids `MPI.COMM_WORLD` in the
# model code.
COMM = petsc4py.PETSc.COMM_WORLD.tompi4py()

# goSPL forwards the program argv to PETSc so PETSc command-line options work,
# but that also makes PETSc report the app's own argparse flags (e.g. `-i`,
# `--verbose`) as "unused options" at finalize. Silence that spurious check —
# it is pure noise for goSPL and keeps the CLI output clean. (Set the env var
# `PETSC_OPTIONS="-options_left 1"` before import to re-enable it.)
petsc4py.PETSc.Options().setValue("options_left", "0")

# --- version ---
try:
    from importlib.metadata import version, PackageNotFoundError
    __version__ = version("gospl")
except PackageNotFoundError:
    __version__ = "unknown"
