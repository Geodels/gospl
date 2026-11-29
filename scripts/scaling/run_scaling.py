#!/usr/bin/env python3
"""
goSPL parallel-scaling driver.

Runs a goSPL model for a bounded number of timesteps with the wall-clock phase
profiler enabled, then writes one machine-readable JSON record per MPI rank
count. Feed several of those records (from runs at different ``mpirun -np``) to
``analyze_scaling.py`` to get strong-/weak-scaling speedup, efficiency and a
per-phase breakdown.

Why a dedicated driver (rather than just running the model)?
  * It **caps the step count** (``--steps``) so a scaling sweep costs a fixed,
    small amount of compute regardless of the input's ``time:end``.
  * It can **isolate compute from I/O** (``--io off``) by pushing the output
    cadence past the (shortened) end time, so the scaling numbers reflect the
    solver/communication cost, not HDF5 write bandwidth. Run once with
    ``--io on`` to measure the I/O contribution too.
  * It records **peak RSS per rank** alongside the timings, so you can see the
    memory-per-rank trend (the global-array anti-patterns show up here).

Invocation (under mpirun/srun)::

    mpirun -np 8 python run_scaling.py -i input.yml --steps 20 --io off \
        --outdir scaling_results

Produces ``scaling_results/scaling_p0008.json``.

Since November 2026 the record also holds the wall time of every step (from the
per-step run summary, ``scaling_p0008.steps.jsonl``), so the analysis can use
the median step without the first one (solver set-up), and the peak RSS of rank 0
and of the other ranks separately (rank 0 builds the serial mesh). The model runs
from a copy of the input (``scaling_p0008.yml``) whose output folder is
``<outdir>/out_p0008``, so jobs of a sweep that run at the same time never share
an output folder; ``--yaml section.key=value`` edits that copy (a model option,
e.g. ``--yaml domain.reuseflow=true``).

All ranks participate (the profiler reduction is collective); only rank 0
writes the JSON.
"""

import os
import sys
import json
import time
import argparse
import platform
import resource

from mpi4py import MPI

# goSPL writes to the cwd-relative paths in the YAML, so run from the input's
# directory (the PBS/Slurm wrappers cd there).
from gospl.model import Model


def _peak_rss_mb():
    """Peak resident set size of this process, in MiB (platform-aware)."""
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # ru_maxrss is bytes on macOS, kibibytes on Linux.
    if platform.system() == "Darwin":
        return rss / (1024.0 * 1024.0)
    return rss / 1024.0


def _install_stage_timers():
    """Wrap the methods listed in scripts/stage_profile.py (``_TARGETS``) with
    wall-clock timers accumulating into a dict (this rank's totals)."""
    import functools
    import importlib
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    from stage_profile import _TARGETS
    T = {}

    def timed(label, f):
        @functools.wraps(f)
        def g(*a, **k):
            t = time.perf_counter()
            try:
                return f(*a, **k)
            finally:
                T[label] = T.get(label, 0.0) + time.perf_counter() - t
        return g

    order = []
    for modname, clsname, name, label in _TARGETS:
        mod = importlib.import_module(modname)
        if clsname is None:
            if hasattr(mod, name):
                setattr(mod, name, timed(label, getattr(mod, name)))
                order.append(label)
            continue
        cls = getattr(mod, clsname, None)
        if cls is not None and name in cls.__dict__:
            setattr(cls, name, timed(label, cls.__dict__[name]))
            order.append(label)
    return T, order


def _stage_summary(all_T, order, nsteps):
    """Per-step sub-stage times: rank 0, max and mean over ranks."""
    if not all_T:
        return None
    out = {}
    for label in order:
        vals = [t.get(label, 0.0) / nsteps for t in all_T]
        if any(vals):
            out[label.strip()] = {"rank0": vals[0], "max": max(vals),
                                  "mean": sum(vals) / len(vals)}
    return out


def _parse_scalar(text):
    """A YAML scalar ('true', '1e-3', 'picard', ...) as Python."""
    from ruamel.yaml import YAML
    import io
    return YAML(typ="safe").load(io.StringIO(text))


def _merge(dst, src):
    """Merge mapping ``src`` into ``dst`` (mappings recursively, the rest replaced)."""
    for k, v in src.items():
        if isinstance(v, dict) and isinstance(dst.get(k), dict):
            _merge(dst[k], v)
        else:
            dst[k] = v


def _subst(node, mesh_dir):
    if isinstance(node, dict):
        return {k: _subst(v, mesh_dir) for k, v in node.items()}
    if isinstance(node, list):
        return [_subst(v, mesh_dir) for v in node]
    if isinstance(node, str):
        return node.replace("@MESH@", mesh_dir)
    return node


def _write_job_yaml(src, dst, sets, outdir, overlays=()):
    """Copy the input YAML to ``dst`` with the overlays and ``--yaml`` edits
    applied and the output folder set to ``outdir`` (deleted and recreated by
    the model)."""
    from ruamel.yaml import YAML
    yml = YAML()
    with open(src) as fh:
        cfg = yml.load(fh)
    mesh_dir = os.path.dirname(str(cfg["domain"]["npdata"][0])) or "."
    for path in overlays:
        with open(path) as fh:
            extra = YAML(typ="safe").load(fh) or {}
        _merge(cfg, _subst(extra, mesh_dir))
    for item in sets:
        key, sep, value = item.partition("=")
        if not sep or "." not in key:
            raise SystemExit("--yaml expects SECTION.KEY=VALUE, got %r" % item)
        path = key.strip().split(".")
        node = cfg
        for k in path[:-1]:
            if node.get(k) is None:
                node[k] = {}
            node = node[k]
        node[path[-1]] = _parse_scalar(value)
    if cfg.get("output") is None:
        cfg["output"] = {}
    cfg["output"]["dir"] = outdir
    cfg["output"]["makedir"] = False
    with open(dst, "w") as fh:
        yml.dump(cfg, fh)


def _gospl_version():
    try:
        import gospl
        return str(getattr(gospl, "__version__", "unknown"))
    except Exception:  # noqa: BLE001
        return "unknown"


def _gospl_path():
    """Directory of the goSPL package in use (which environment the job ran)."""
    try:
        import gospl
        return os.path.dirname(os.path.abspath(gospl.__file__))
    except Exception:  # noqa: BLE001
        return "unknown"


def _driver_commit():
    """Commit of the source tree this driver comes from (the checkout a
    non-editable install was built from, if it is still at that commit)."""
    import subprocess
    try:
        here = os.path.dirname(os.path.abspath(__file__))
        out = subprocess.run(["git", "-C", here, "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True, timeout=10)
        if out.returncode == 0:
            return out.stdout.strip()
    except Exception:  # noqa: BLE001
        pass
    return "unknown"


def _git_commit():
    """Commit of the goSPL source tree in use (an editable install), if any."""
    import subprocess
    try:
        import gospl
        here = os.path.dirname(os.path.abspath(gospl.__file__))
        out = subprocess.run(["git", "-C", here, "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True, timeout=10)
        if out.returncode == 0:
            br = subprocess.run(["git", "-C", here, "rev-parse", "--abbrev-ref", "HEAD"],
                                capture_output=True, text=True, timeout=10)
            return "%s (%s)" % (out.stdout.strip(), br.stdout.strip())
    except Exception:  # noqa: BLE001
        pass
    return "unknown"


def main(argv=None):
    parser = argparse.ArgumentParser(description="goSPL scaling driver")
    parser.add_argument("-i", "--input", required=True, help="goSPL input YAML")
    parser.add_argument(
        "--steps",
        type=int,
        default=20,
        help="number of timesteps to run (caps tEnd); <=0 runs to the YAML end",
    )
    parser.add_argument(
        "--io",
        choices=("on", "off"),
        default="off",
        help="'off' suppresses per-step HDF5 output to isolate compute",
    )
    parser.add_argument(
        "--outdir",
        default="scaling_results",
        help="directory for the scaling_p<N>.json record (rank 0)",
    )
    parser.add_argument(
        "--tag",
        default="",
        help="optional label stored in the record (e.g. 'native' / 'container')",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="run the model verbose (per-phase prints + solver monitors, e.g. "
        "the soil SNES iteration count) — for diagnostics, not timing runs",
    )
    parser.add_argument(
        "--set",
        action="append",
        default=[],
        metavar="ATTR=VALUE",
        help="override a model attribute after construction (repeatable), e.g. "
        "--set soil_solver=qn --set soil_rtol=1e-4. Values are coerced to "
        "int/float/bool when possible, else kept as a string. Handy for tuning "
        "sweeps without editing the YAML.",
    )
    parser.add_argument(
        "--yaml",
        action="append",
        default=[],
        metavar="SECTION.KEY=VALUE",
        help="set a key of the input YAML before the model is built (repeatable), "
        "e.g. --yaml domain.reuseflow=true --yaml diffusion.marineSolver=linear. "
        "Values are parsed as YAML scalars.",
    )
    parser.add_argument(
        "--overlay",
        action="append",
        default=[],
        metavar="FILE.yml",
        help="merge a YAML file into the input before the model is built "
        "(repeatable, applied in order, before --yaml): mappings are merged, "
        "other values (lists included) replaced. '@MESH@' in a string is "
        "replaced by the folder of the input mesh (domain: npdata). "
        "The feature variants are in variants/.",
    )
    parser.add_argument(
        "--stages",
        action="store_true",
        help="also time the sub-stages of scripts/stage_profile.py (marine "
        "routing, cascade, diffusion, sediment and flow solves, SPL, ...) and "
        "store them in the record (rank 0, max and mean over ranks, s/step)",
    )
    args = parser.parse_args(argv)

    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()
    size = comm.Get_size()

    tag = "p%04d" % size
    outdir = os.path.abspath(args.outdir)
    job_yaml = os.path.join(outdir, "scaling_%s.yml" % tag)
    steps_file = os.path.join(outdir, "scaling_%s.steps.jsonl" % tag)
    if rank == 0:
        os.makedirs(outdir, exist_ok=True)
        _write_job_yaml(args.input, job_yaml, args.yaml,
                        os.path.join(outdir, "out_%s" % tag), args.overlay)
        if os.path.exists(steps_file):
            os.remove(steps_file)
    comm.Barrier()

    # ---- optional sub-stage timers (scripts/stage_profile.py targets) --------
    stage_T, stage_order = None, []
    if args.stages:
        stage_T, stage_order = _install_stage_timers()

    # ---- model construction (counts as "init", measured separately) ----------
    t0 = MPI.Wtime()
    model = Model(job_yaml, verbose=args.verbose, profile=True, summary=steps_file)
    init_wall = MPI.Wtime() - t0

    # ---- attribute overrides (applied before runProcesses; lazily-built
    #      solvers such as the soil SNES read these on first use) --------------
    def _coerce(text):
        low = text.strip().lower()
        if low in ("true", "false"):
            return low == "true"
        for cast in (int, float):
            try:
                return cast(text)
            except ValueError:
                pass
        return text

    for item in args.set:
        attr, sep, value = item.partition("=")
        if not sep:
            raise SystemExit("--set expects ATTR=VALUE, got %r" % item)
        val = _coerce(value)
        setattr(model, attr.strip(), val)
        if rank == 0:
            print("[scaling] override %s = %r" % (attr.strip(), val), flush=True)

    # ---- bound the run -------------------------------------------------------
    if args.steps and args.steps > 0:
        # Cap the run at `steps` timesteps, but never extend past the input's
        # own end time: the forcing interpolants (sea level, tectonics, rain)
        # are only defined over the YAML's time range, so running beyond it
        # raises a scipy "above the interpolation range" ValueError.
        capped = model.tStart + args.steps * model.dt
        model.tEnd = min(model.tEnd, capped)
        if rank == 0 and capped > model.tEnd:
            print(
                "[scaling] --steps %d (%.0f) exceeds the input end time; "
                "capping at tEnd=%.0f" % (args.steps, capped, model.tEnd),
                flush=True,
            )
    if args.io == "off":
        # Push every output trigger past the (shortened) end time so visModel
        # and the stratal writer never fire. The single step-0 write that
        # `saveTime == tStart` would normally force is also suppressed.
        big = model.tEnd + abs(model.tEnd) + 1.0e12
        model.saveTime = big
        model.saveStrat = big

    # ---- timed run -----------------------------------------------------------
    comm.Barrier()
    if stage_T is not None:
        stage_T.clear()
    t0 = MPI.Wtime()
    model.runProcesses()
    run_wall = MPI.Wtime() - t0
    all_stages = comm.gather(stage_T, root=0) if stage_T is not None else None

    # Phase breakdown (collective: every rank calls reduce()). Tolerate gospl
    # builds that predate the wall-clock profiler (no `model.profiler`): the
    # sweep still reports wall time / speedup / RSS, just without the per-phase
    # split. All ranks run the same build, so this branch is consistent across
    # the communicator and the collective reduce stays balanced.
    profiler = getattr(model, "profiler", None)
    if profiler is not None:
        stats = profiler.reduce(total_wall=run_wall)
    else:
        if rank == 0:
            print(
                "[scaling] this gospl build has no wall-clock profiler; "
                "recording totals only (no per-phase breakdown).",
                flush=True,
            )
        stats = {}

    # Peak memory across ranks.
    rss = _peak_rss_mb()
    rss_arr = comm.gather(rss, root=0)

    # Reduce the two wall times to their max (slowest rank governs).
    run_wall = comm.allreduce(run_wall, op=MPI.MAX)
    init_wall = comm.allreduce(init_wall, op=MPI.MAX)

    mpoints = int(getattr(model, "mpoints", 0) or 0)
    model.destroy()

    if rank == 0:
        steps = []
        if os.path.exists(steps_file):
            for line in open(steps_file):
                rec = json.loads(line)
                if "end" not in rec and "wall_s" in rec and "step" in rec:
                    steps.append(rec)
        step_wall = [r["wall_s"] for r in steps]
        later = sorted(step_wall[1:])
        record = {
            "nranks": size,
            "input": os.path.abspath(args.input),
            "yaml_set": args.yaml,
            "overlays": [os.path.basename(o) for o in args.overlay],
            "gospl_version": _gospl_version(),
            "git_commit": _git_commit(),
            "gospl_path": _gospl_path(),
            "driver_commit": _driver_commit(),
            "mpoints": mpoints,
            "steps": args.steps,
            "io": args.io,
            "tag": args.tag,
            "host": platform.node(),
            "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "init_wall_s": init_wall,
            "run_wall_s": run_wall,
            "rss_max_mb_per_rank": max(rss_arr),
            "rss_rank0_mb": rss_arr[0],
            "rss_other_max_mb": max(rss_arr[1:]) if size > 1 else rss_arr[0],
            "rss_other_mean_mb": (sum(rss_arr[1:]) / (size - 1)) if size > 1 else rss_arr[0],
            "rss_sum_mb": sum(rss_arr),
            "step_wall_s": step_wall,
            "step_median_s": later[len(later) // 2] if later else None,
            "steady_wall_s": sum(step_wall[1:]) if len(step_wall) > 1 else None,
            "step_phases": [r.get("phases", {}) for r in steps],
            "stages": _stage_summary(all_stages, stage_order, max(len(step_wall), 1)),
            "phases": {k: v for k, v in stats.items() if k != "__meta__"},
        }
        path = os.path.join(outdir, "scaling_%s.json" % tag)
        with open(path, "w") as fh:
            json.dump(record, fh, indent=2)
        print(
            "[scaling] P=%d  run=%.2fs  init=%.2fs  step median=%ss  "
            "rss rank0/others=%.0f/%.0fMB  -> %s"
            % (size, run_wall, init_wall,
               "%.2f" % record["step_median_s"] if record["step_median_s"] else "-",
               record["rss_rank0_mb"], record["rss_other_max_mb"], path),
            flush=True,
        )

    return 0


if __name__ == "__main__":
    sys.exit(main())
