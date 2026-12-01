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

# goSPL's communicator. Every goSPL collective runs on it: `COMM` (mpi4py)
# for raw collectives (Allreduce, bcast, gather, Barrier, Abort) and `PCOMM`
# (petsc4py) to create PETSc objects; never `MPI.COMM_WORLD` or
# `PETSc.COMM_WORLD` in the model code (`tests/test_contracts.py`).
#
# By default it is PETSc's world communicator: MPI_COMM_WORLD, or the
# communicator a program gave `petsc4py.init(comm=...)` before importing
# goSPL. A coupled program in which PETSc is already initialised on all the
# ranks (e.g. ASPECT with a deal.II built with PETSc) runs goSPL on part of
# them with `set_comm`, before importing any goSPL module:
#
#     import gospl
#     gospl.set_comm(sub)                    # mpi4py or petsc4py communicator
#     from gospl.model import Model
COMM = petsc4py.PETSc.COMM_WORLD.tompi4py()
PCOMM = petsc4py.PETSc.COMM_WORLD


def set_comm(comm):
    """
    Run goSPL on the communicator ``comm`` (an ``mpi4py`` or ``petsc4py``
    communicator) instead of PETSc's world communicator: every goSPL
    collective and PETSc object then lives on it, whoever initialised PETSc.
    Call it on the ranks of ``comm`` only, before importing any other goSPL
    module (they bind the communicator when they are imported).

    :arg comm: the communicator of the ranks that run goSPL
    """
    global COMM, PCOMM
    bound = sorted(name for name, mod in list(sys.modules.items())
                   if name.startswith("gospl.") and mod is not None
                   and ("COMM" in vars(mod) or "PCOMM" in vars(mod)))
    if bound:
        raise RuntimeError(
            "gospl.set_comm must be called before importing goSPL's modules "
            "(already imported: %s)" % ", ".join(bound))
    if isinstance(comm, petsc4py.PETSc.Comm):
        PCOMM = comm
        COMM = comm.tompi4py()
    else:
        COMM = comm
        PCOMM = petsc4py.PETSc.Comm(comm)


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
