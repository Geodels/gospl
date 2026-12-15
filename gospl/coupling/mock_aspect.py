"""
A stand-in for ASPECT that drives a surface-process module exactly as
ASPECT's ``gospl`` mesh-deformation plugin (``contrib/aspect/gospl.cc``) and
its ``landlab`` plugin do (``ParallelUnstructuredInterface``, ASPECT
2026-11), to develop and test a coupled set-up without building ASPECT:

- the first ``n_ranks`` ranks of the job run the module; it is imported on
  them only, and ``initialize`` receives ``None`` on one rank or the Fortran
  handle of their communicator;
- ``set_mesh_information(info)``, then ``get_grid_x/y/z(dim)``: the
  evaluation points (box: x, y on the top surface; shell: x, y, z); ``info``
  holds the undeformed positions of ASPECT's surface nodes (``surface
  points``, flat, and ``dimension``), as the ``gospl`` plugin sends them
  (``mesh_info=False``: ``None``, as ASPECT's ``landlab`` plugin);
- ``get_initial_topography(dim)`` deforms ASPECT's initial surface;
- each time step: ``update_until(solution, aux)`` with the velocity (m/s),
  pressure, temperature at the evaluation points and ASPECT's time and step
  (s); the returned change divided by the step is the mesh velocity, along
  ``-g``;
- each node of ASPECT's surface takes the value of the NEAREST evaluation
  point, as ASPECT does;
- checkpoints (``checkpoint_model_grid``) and restarts (``initialize``,
  ``load_model_grid``, then the evaluation points), as ASPECT calls them;
  a restart from a checkpoint without the module's state (an ASPECT-alone
  spin-up) calls ``start_after_restart`` instead of ``load_model_grid``.

The velocity is a function of the points and time (ASPECT's solution is not
computed): ``velocity(points, t)`` -> ``(n, dim)`` m/s. ASPECT's surface is
a set of nodes (``surface``, undeformed positions); the mock moves them and
returns their final displacement.

    from gospl.coupling import mock_aspect
    res = mock_aspect.run("gospl_surface.py", velocity, times, surface, dim=3)

Run it under ``mpirun`` with as many ranks as the ASPECT job would have.
"""

import importlib.util
import os

import numpy as np

YEAR = 60.0 * 60.0 * 24.0 * 365.2425


def load_module(script):
    """Import the module ASPECT would load (a path to a ``.py`` file)."""
    name = os.path.splitext(os.path.basename(script))[0]
    spec = importlib.util.spec_from_file_location(name, script)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def box_surface(xmin, xmax, ymin, ymax, nx, ny, top):
    """Nodes of a 3-D box's top surface (a regular nx x ny grid at height
    ``top``)."""
    x, y = np.meshgrid(np.linspace(xmin, xmax, nx), np.linspace(ymin, ymax, ny))
    return np.column_stack([x.ravel(), y.ravel(), np.full(x.size, float(top))])


def profile_surface(xmin, xmax, nx, top):
    """Nodes of a 2-D box's top surface."""
    return np.column_stack([np.linspace(xmin, xmax, nx), np.full(nx, float(top))])


def sphere_surface(n, radius):
    """``n`` quasi-uniform nodes (Fibonacci lattice) on a sphere."""
    k = np.arange(n) + 0.5
    phi = np.arccos(1.0 - 2.0 * k / n)
    th = np.pi * (1.0 + 5.0 ** 0.5) * k
    return radius * np.column_stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi),
                                     np.cos(phi)])


def run(script, velocity, times, surface, dim=3, spherical=False, n_ranks=1,
        module=None, finalize=True, world=None, on_step=None, checkpoint_at=None,
        resume=None, checkpoint_dir="gospl_checkpoints", fields=None, mesh_info=True,
        module_state=True, mesh_degree=None):
    """
    Drive the module through ASPECT's calls.

    :arg script: path of the module ASPECT loads (``Script path`` + ``Script name``)
    :arg velocity: ``velocity(points, t)`` -> ``(n, dim)`` m/s at the
        evaluation points (positions in m, ``t`` in s)
    :arg times: ASPECT's model times (s), the first one the start (step 0,
        whose step size is 0)
    :arg surface: ``(m, dim)`` undeformed positions of ASPECT's surface nodes
    :arg dim: ASPECT's dimension (2 or 3)
    :arg spherical: ASPECT's geometry is a spherical shell
    :arg n_ranks: ``MPI ranks for goSPL``: the first ranks of the job
    :arg module: an already imported module (instead of ``script``)
    :arg finalize: call the module's ``finalize`` at the end
    :arg world: the job's communicator (default ``MPI.COMM_WORLD``)
    :arg on_step: optional ``on_step(k, t)``, called after each step on the
        module's ranks (e.g. to read the surface model's state)
    :arg checkpoint_at: step numbers after which ASPECT writes a checkpoint
        (``checkpoint_model_grid`` with that number as the ID; the mock saves
        its own surface in ``checkpoint_dir/mock_<k>.npz``)
    :arg resume: a checkpoint ID to restart from, as ASPECT does:
        ``initialize``, ``load_model_grid``, then the evaluation points; the
        surface comes from the checkpoint and the steps continue after it
    :arg module_state: with ``resume``, the checkpoint holds the module's
        state (``load_model_grid``); ``False``: it was written by a run
        without the module (an ASPECT-alone spin-up), the ``gospl`` plugin
        then calls ``start_after_restart`` instead. The mock's own
        ``checkpoint_dir/mock_<k>.npz`` (``disp``, ``initial``, ``dh_sum``)
        must exist either way
    :arg fields: other solution fields to send, ``{name: f(points, t)}`` (e.g.
        ``{"strain rate": ...}`` for ``List of additional ASPECT quantities``,
        or a compositional field by its name); pressure and temperature are
        sent as zeros unless given here
    :arg mesh_info: send the surface nodes to ``set_mesh_information``
        (the ``gospl`` plugin), or ``None`` (``landlab``)
    :arg mesh_degree: degree of ASPECT's mesh deformation elements sent with
        the surface nodes (the ``gospl`` plugin sends it; ``None``: not sent,
        as an older build): ``surface`` is then read as their support
        points, ``degree + 1`` per cell
    :arg checkpoint_dir: the checkpoint folder the plugin passes to the
        module (``<ASPECT output>/gospl_checkpoints/`` with the ``gospl``
        plugin, ``landlab_checkpoints/`` with ``landlab``)
    :return: on the job's first rank, a dict with ``displacement`` (final
        displacement of the surface nodes along ``-g``, m), ``initial``
        (their initial one), ``points`` and ``dh`` (all evaluation points and
        the change returned at each, summed over the steps) and ``history``;
        ``None`` on the other ranks
    """
    from mpi4py import MPI
    from scipy.spatial import cKDTree

    world = MPI.COMM_WORLD if world is None else world
    rank = world.Get_rank()
    runs = rank < n_ranks
    sub = world.Split(1 if runs else 0, rank)
    mod = None
    pts = np.zeros((0, dim))
    if runs:
        mod = module if module is not None else load_module(script)
        mod.initialize(None if n_ranks == 1 else MPI.Comm.py2f(sub))
        if resume is not None and module_state:
            mod.load_model_grid({"Output directory": checkpoint_dir,
                                 "Resume checkpoint ID": int(resume)})
        elif resume is not None:
            mod.start_after_restart({})
        info = None
        if mesh_info:
            info = {"surface points": np.ascontiguousarray(np.asarray(surface, dtype=np.float64)
                                                           .ravel()),
                    "dimension": dim}
            if mesh_degree is not None:
                info["degree"] = int(mesh_degree)
        mod.set_mesh_information(info)
        gx = np.asarray(mod.get_grid_x(dim), dtype=np.float64)
        cols = [gx]
        if dim == 3:
            cols.append(np.asarray(mod.get_grid_y(dim), dtype=np.float64))
        if dim == 3 and spherical:
            cols.append(np.asarray(mod.get_grid_z(dim), dtype=np.float64))
        if not spherical:
            # box: the points lie on the undeformed top surface
            top = float(np.max(np.asarray(surface)[:, dim - 1]))
            cols.append(np.full(len(gx), top))
        pts = np.column_stack(cols) if len(gx) else np.zeros((0, dim))

    # ASPECT: each surface node takes the value of the nearest evaluation point
    allpts = world.gather(pts, root=0)
    near = None
    if rank == 0:
        allpts = np.concatenate(allpts)
        near = cKDTree(allpts).query(np.asarray(surface, dtype=np.float64))[1]

    def gathered(vals):
        v = world.gather(np.asarray(vals, dtype=np.float64) if runs else np.zeros(0), root=0)
        return np.concatenate(v) if rank == 0 else None

    disp = None
    k0 = 0
    if resume is None:
        z0 = gathered(mod.get_initial_topography(dim) if runs else None)
        if rank == 0:
            disp = z0[near].copy()
            initial = disp.copy()
            dh_sum = np.zeros(len(allpts))
    else:
        # ASPECT's mesh (its deformed surface) comes from its checkpoint
        k0 = int(resume) + 1
        if rank == 0:
            with np.load(os.path.join(checkpoint_dir, "mock_%d.npz" % int(resume))) as d:
                disp, initial, dh_sum = d["disp"].copy(), d["initial"].copy(), d["dh_sum"].copy()
    history = []
    names = ["x velocity", "y velocity"] + (["z velocity"] if dim == 3 else [])
    t_prev = times[k0 - 1] if k0 > 0 else times[0]
    for k, t in enumerate(times):
        if k < k0:
            continue
        dt = float(t - t_prev) if k > 0 else 0.0
        dh = None
        if runs:
            v = (np.asarray(velocity(pts, t), dtype=np.float64).reshape(len(pts), dim)
                 if len(pts) else np.zeros((0, dim)))
            solution = {n: np.ascontiguousarray(v[:, i]) for i, n in enumerate(names)}
            solution["pressure"] = np.zeros(len(pts))
            solution["temperature"] = np.zeros(len(pts))
            for name, f in (fields or {}).items():
                solution[name] = (np.asarray(f(pts, t), dtype=np.float64).reshape(len(pts))
                                  if len(pts) else np.zeros(0))
            aux = {"ASPECT dimension": dim, "ASPECT model time": float(t),
                   "ASPECT timestep size": dt, "ASPECT timestep number": float(k),
                   "ASPECT output directory": "./"}
            dh = mod.update_until(solution, aux)
            if on_step is not None:
                on_step(k, t)
        dh = gathered(dh)
        if rank == 0:
            dh_sum += dh
            one_over_dt = 1.0 / dt if dt > 0.0 else 1.0
            vel = dh[near] * one_over_dt          # mesh velocity along -g
            disp += vel * dt
            history.append({"time": float(t), "dt": dt, "returned": float(dh.sum()),
                            "displacement": disp.copy()})
        if checkpoint_at is not None and k in list(np.atleast_1d(checkpoint_at)):
            if runs:
                mod.checkpoint_model_grid({"Current checkpoint ID": int(k),
                                           "Output directory": checkpoint_dir})
            if rank == 0:
                os.makedirs(checkpoint_dir, exist_ok=True)
                np.savez(os.path.join(checkpoint_dir, "mock_%d.npz" % k), disp=disp,
                         initial=initial, dh_sum=dh_sum)
            world.Barrier()
        t_prev = t
    if runs and finalize and hasattr(mod, "finalize"):
        mod.finalize()
    world.Barrier()
    if finalize:
        # the module's communicator is this one (its handle was passed):
        # free it only once the module is done with it
        sub.Free()
    if rank != 0:
        return None
    return {"displacement": disp, "initial": initial, "points": allpts, "dh": dh_sum,
            "near": near, "history": history}
