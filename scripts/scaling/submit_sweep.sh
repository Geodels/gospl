#!/bin/bash
###############################################################################
# Submit a goSPL strong-scaling sweep on NCI Gadi (PBS).
#
# qsub's gadi.pbs once per rank count, overriding ncpus/mem and passing
# the run parameters via -v. Each job writes scaling_p<N>.json into OUTDIR; once
# all jobs finish, run analyze_scaling.py on OUTDIR.
#
# Usage:
#   ./submit_sweep.sh /path/to/input.yml [ranks...]
#
# Examples:
#   ./submit_sweep.sh /scratch/PRJ/me/run/input_30km.yml                 # 1 2 4 8 16 24 48
#   ./submit_sweep.sh /scratch/PRJ/me/run/input_15km.yml 2 4 8 16 96     # custom set, multi-node ok
#   RES=10km ./submit_sweep.sh /scratch/PRJ/me/run/input.yml 48 96 192   # explicit resolution tag
#
#
# WALLTIME=02:00:00 \
# WALLTIME_MAP="4=03:00:00,8=02:30:00,96=01:30:00,144=01:00:00,192=00:45:00" \
# SCALING_PROJECT=PRJ GOSPL_VENV=$HOME/gospl-smoke/bin/activate RES=10km \
#     ./submit_sweep.sh input_10km.yml 4 8 16 24 48 96 144 192
#
#
# Environment overrides:
#   RES     resolution tag used to label OUTDIR/job names (default: parsed
#           from the input filename, e.g. input_30km.yml -> 30km; falls back
#           to "run" if nothing matches \d+km)
#   STEPS   timesteps per run (default 10; the first step, solver set-up,
#           is left out of the median step time)
#   IO      on|off (default off — compute-only)
#   MODE    native|container (default native)
#   OUTDIR  results dir (default $PWD/scaling_<RES>)
#   VARIANT label of a variant of the input (default "default"), added to
#           OUTDIR and the job names, e.g. VARIANT=reuseflow
#   YAMLSET ';'-separated SECTION.KEY=VALUE edits of the input for this
#           variant, e.g. YAMLSET="domain.reuseflow=true"
#   STAGES   1 to also time the sub-stages (marine routing, diffusion, ...)
#   OVERLAYS ';'-separated YAML files merged into the input (absolute
#           paths), e.g. OVERLAYS="$PWD/variants/gravity.yml"
#   GOSPL_ENV ';'-separated NAME=VALUE environment settings, e.g.
#           GOSPL_ENV="GOSPL_FLOW_DAG=0"
#   MEM_MODE fullnode|percpu (default fullnode): fullnode requests the whole
#           memory of every node used (MEM_PER_NODE_GB x nodes, so a job
#           below 48 ranks has its node to itself: no other job shares its
#           memory bandwidth, and rank 0, which builds the serial mesh, has
#           room); percpu requests ranks x MEM_PER_CPU_GB
#   MEM_PER_NODE_GB  (default 190, Gadi normal queue)
#   MEM_PER_CPU_GB  memory request per rank with MEM_MODE=percpu (default 4)
#   WALLTIME  per-job walltime (default 01:00:00), applied to any rank count
#             not covered by WALLTIME_MAP
#   WALLTIME_MAP  optional per-rank-count walltime overrides, as a comma-
#             separated list of N=hh:mm:ss, e.g.:
#               WALLTIME_MAP="4=02:00:00,8=01:30:00,96=00:20:00,192=00:15:00"
#             Rank counts not listed fall back to WALLTIME.
#   CONTAINER  .sif path (MODE=container)
#   SCALING_PROJECT  NCI project code for -P and -l storage=gdata/P+scratch/P
#            (not PROJECT: Gadi sets PROJECT to your default project at login)
#            (default do20)
#   QUEUE    PBS queue (default normal)
#   DEPEND   if set to 1, chain jobs so only one runs at a time (cleaner timing)
#   DRYRUN   if set to 1, print the qsub commands without submitting
#   AFTER    job id the first job of this sweep waits for (to chain sweeps)
###############################################################################
set -euo pipefail

INPUT="${1:?usage: submit_sweep.sh <input.yml> [ranks...]}"
shift || true
RANKS=("${@:-1 2 4 8 16 24 48}")
# When no ranks were passed, the default above is a single word; re-split it.
if [ "${#RANKS[@]}" -eq 1 ]; then
    read -r -a RANKS <<< "${RANKS[0]}"
fi

# Resolution tag: explicit RES wins; otherwise sniff it out of the input
# filename (input_30km.yml, mesh-15km.yml, ... -> 30km / 15km); else "run".
if [ -n "${RES:-}" ]; then
    RES_TAG="$RES"
else
    base="$(basename "$INPUT")"
    if [[ "$base" =~ ([0-9]+km) ]]; then
        RES_TAG="${BASH_REMATCH[1]}"
    else
        RES_TAG="run"
    fi
fi

STEPS="${STEPS:-10}"
IO="${IO:-off}"
MODE="${MODE:-native}"
VARIANT="${VARIANT:-default}"
OUTDIR="${OUTDIR:-$PWD/scaling_${RES_TAG}_${VARIANT}}"
MEM_MODE="${MEM_MODE:-fullnode}"
MEM_PER_NODE_GB="${MEM_PER_NODE_GB:-190}"
MEM_PER_CPU_GB="${MEM_PER_CPU_GB:-4}"
PROJECT="${SCALING_PROJECT:-do20}"
YAMLSET="${YAMLSET:-}"
OVERLAYS="${OVERLAYS:-}"
GOSPL_ENV="${GOSPL_ENV:-}"
WALLTIME="${WALLTIME:-01:00:00}"
QUEUE="${QUEUE:-normal}"
HERE="$(cd "$(dirname "$0")" && pwd)"
PBS="${PBS:-$HERE/gadi.pbs}"

# Optional per-rank-count walltime overrides: WALLTIME_MAP="4=02:00:00,96=00:20:00"
# (plain lists, no associative array: runs with bash 3 too)
if [ -n "${WALLTIME_MAP:-}" ]; then
    IFS=',' read -r -a _wt_pairs <<< "$WALLTIME_MAP"
    for pair in "${_wt_pairs[@]}"; do
        key="${pair%%=*}"
        val="${pair#*=}"
        if [ -z "$key" ] || [ -z "$val" ] || [ "$key" = "$pair" ]; then
            echo "ERROR: malformed WALLTIME_MAP entry '$pair' (expected N=hh:mm:ss)" >&2
            exit 1
        fi
    done
fi

walltime_for() {
    local pair
    if [ -n "${WALLTIME_MAP:-}" ]; then
        IFS=',' read -r -a _wt_pairs <<< "$WALLTIME_MAP"
        for pair in "${_wt_pairs[@]}"; do
            if [ "${pair%%=*}" = "$1" ]; then
                echo "${pair#*=}"
                return
            fi
        done
    fi
    echo "$WALLTIME"
}

mkdir -p "$OUTDIR"
INPUT_ABS="$(cd "$(dirname "$INPUT")" && pwd)/$(basename "$INPUT")"

# Python environment of the jobs: GOSPL_VENV, else the virtual environment the
# sweep is submitted from (gadi.pbs falls back to ~/gospl-smoke otherwise: a
# campaign submitted from a fresh login without GOSPL_VENV ran an old install,
# 2026-11-30). Printed so a dry run shows it.
if [ -z "${GOSPL_VENV:-}" ] && [ -n "${VIRTUAL_ENV:-}" ]; then
    GOSPL_VENV="$VIRTUAL_ENV/bin/activate"
fi
if [ "${MODE:-native}" = "native" ] && [ -z "${GOSPL_VENV:-}" ]; then
    echo "WARNING: no GOSPL_VENV and no active virtual environment: the jobs will use" \
         "the gadi.pbs default (~/gospl-smoke). Activate the goSPL venv or export GOSPL_VENV." >&2
fi

echo "Sweep: project=$PROJECT res=$RES_TAG variant=$VARIANT ranks=[${RANKS[*]}] steps=$STEPS io=$IO mem=$MEM_MODE -> $OUTDIR"
[ -n "${GOSPL_VENV:-}" ] && echo "  python environment: $GOSPL_VENV"
[ -n "$YAMLSET" ] && echo "  input edits: $YAMLSET"
[ -n "$OVERLAYS" ] && echo "  overlays: $OVERLAYS"
[ -n "$GOSPL_ENV" ] && echo "  environment: $GOSPL_ENV"
case "$YAMLSET$OVERLAYS$GOSPL_ENV" in
    *,*) echo "ERROR: YAMLSET/OVERLAYS/GOSPL_ENV cannot contain commas (qsub -v separator); use ';'" >&2
         exit 1 ;;
esac

CORES_PER_NODE="${CORES_PER_NODE:-48}"

prev_job="${AFTER:-}"
for n in "${RANKS[@]}"; do
    nodes=$(( (n + CORES_PER_NODE - 1) / CORES_PER_NODE ))
    if [ "$MEM_MODE" = "fullnode" ]; then
        mem=$(( nodes * MEM_PER_NODE_GB ))
    else
        mem=$(( n * MEM_PER_CPU_GB ))
    fi
    # NOTE: passed as RANKS, not NCPUS — NCI/Gadi auto-exports a reserved
    # NCPUS env var into every job equal to the node's physical core count
    # (e.g. 48), which silently shadows any qsub -v NCPUS=<n> override for
    # n > that. gadi.pbs reads RANKS to avoid the collision.
    vargs="RANKS=$n,INPUT=$INPUT_ABS,STEPS=$STEPS,IO=$IO,MODE=$MODE,OUTDIR=$OUTDIR,DRIVER=$HERE/run_scaling.py"
    [ -n "$YAMLSET" ] && vargs="$vargs,YAMLSET=$YAMLSET"
    [ -n "$OVERLAYS" ] && vargs="$vargs,OVERLAYS=$OVERLAYS"
    [ "${STAGES:-0}" = "1" ] && vargs="$vargs,STAGES=1"
    [ -n "$GOSPL_ENV" ] && vargs="$vargs,GOSPL_ENV=$GOSPL_ENV"
    [ -n "${CONTAINER:-}" ] && vargs="$vargs,CONTAINER=$CONTAINER"
    [ -n "${GOSPL_VENV:-}" ] && vargs="$vargs,GOSPL_VENV=$GOSPL_VENV"

    # Gadi's qsub does NOT support PBS Pro's "-l select=..." syntax
    # ("Illegal attribute or resource value" / "doesn't support -l select").
    # Multi-node jobs here just use a larger flat ncpus=/mem= request — Gadi's
    # scheduler spans nodes for you, but only in whole-node multiples above
    # CORES_PER_NODE (it rejects e.g. ncpus=80 outright; 96 = 2 whole nodes
    # is fine). Mem is requested as total (not per-node).
    if [ "$n" -gt "$CORES_PER_NODE" ] && [ $(( n % CORES_PER_NODE )) -ne 0 ]; then
        echo "ERROR: ranks=$n is not a whole multiple of CORES_PER_NODE=$CORES_PER_NODE" >&2
        echo "       Gadi rejects multi-node requests that don't use whole nodes." >&2
        exit 1
    fi
    l_args=(-l "ncpus=$n" -l "mem=${mem}GB")

    job_walltime="$(walltime_for "$n")"

    qsub_args=(-q "$QUEUE" "${l_args[@]}"
               -l "walltime=$job_walltime" -v "$vargs" -N "sc_${RES_TAG}_${VARIANT:0:6}_p${n}"
               -P "$PROJECT" -l "storage=gdata/$PROJECT+scratch/$PROJECT")
    if { [ "${DEPEND:-0}" = "1" ] || [ "$prev_job" = "${AFTER:-}" ]; } && [ -n "$prev_job" ]; then
        qsub_args+=(-W "depend=afterany:$prev_job")
    fi

    if [ "${DRYRUN:-0}" = "1" ]; then
        echo "  qsub ${qsub_args[*]} $PBS"
        jobid="dry_p$n"
    else
        jobid=$(qsub "${qsub_args[@]}" "$PBS")
    fi
    echo "  ranks=$n  mem=${mem}GB  walltime=$job_walltime  job=$jobid"
    prev_job="$jobid"
done

# last job id, for chaining the next sweep (campaign.sh reads it)
[ -n "${LAST_JOB_FILE:-}" ] && echo "$prev_job" > "$LAST_JOB_FILE"

echo
echo "When all jobs finish:"
echo "  python $HERE/analyze_scaling.py $OUTDIR -o $OUTDIR/summary"