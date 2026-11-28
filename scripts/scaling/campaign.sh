#!/bin/bash
###############################################################################
# Strong-scaling campaign on NCI Gadi: the three global meshes of the user
# guide (docs/user_guide/hpc_scaling.rst), same rank counts as the sweeps
# published before November 2026, so the new code can be compared with them.
#
# Run it on a Gadi login node from the folder that holds the inputs of the
# published sweeps (input_10km.yml, input_8km.yml, input_5km.yml and their
# vars_10/, vars_8/, vars_5/ mesh folders): they are picked up by default.
# INPUT_10KM, INPUT_8KM, INPUT_5KM select other files; a resolution without an
# input is skipped.
#
#   ./campaign.sh
#
#   DRYRUN=1 ./campaign.sh       # print the qsub commands only
#
# Environment overrides (also those of submit_sweep.sh: PROJECT, QUEUE,
# MEM_MODE, ...):
#   STEPS      steps per run (default 6: the first sets up the solvers and is
#              left out of the median step time, the analysis default)
#   RESOLUTIONS meshes to run (default "10km 8km 5km")
#   VARIANTS   space-separated variants to run on every mesh (default
#              "default"); known: default, reuseflow, fast (reuseflow +
#              marineSolver linear), nodag (GOSPL_FLOW_DAG=0, the routing
#              solves of the code before November 2026)
#   RANKS_10KM, RANKS_8KM, RANKS_5KM  rank lists (defaults below)
#   WALLTIME_MAP_<res>  per-rank walltimes (defaults below, generous: the
#              sweeps published before November 2026 took 9 min at 16 ranks
#              on 10 km and 13 min at 96 ranks on 5 km for 3 steps)
#
# Results: scaling_<res>_<variant>/scaling_p<N>.json; then
#   python analyze_scaling.py scaling_10km_default -o scaling_10km_default/summary
#   python compare_published.py scaling_10km_default --res 10
###############################################################################
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
export PROJECT="${PROJECT:-do20}"
export STEPS="${STEPS:-6}"
export IO="${IO:-off}"
VARIANTS="${VARIANTS:-default}"

RANKS_10KM="${RANKS_10KM:-16 24 48 96 144 192 240 288}"
RANKS_8KM="${RANKS_8KM:-24 48 96 144 192 240 288 336 384}"
RANKS_5KM="${RANKS_5KM:-96 144 192 240 288 336 384 432 480 528}"

WALLTIME_MAP_10KM="${WALLTIME_MAP_10KM:-16=01:30:00,24=01:00:00,48=00:40:00,96=00:30:00,144=00:30:00,192=00:30:00,240=00:30:00,288=00:30:00}"
WALLTIME_MAP_8KM="${WALLTIME_MAP_8KM:-24=02:00:00,48=01:15:00,96=00:45:00,144=00:40:00,192=00:40:00,240=00:40:00,288=00:40:00,336=00:40:00,384=00:40:00}"
WALLTIME_MAP_5KM="${WALLTIME_MAP_5KM:-96=02:30:00,144=02:00:00,192=01:30:00,240=01:15:00,288=01:15:00,336=01:00:00,384=01:00:00,432=01:00:00,480=01:00:00,528=01:00:00}"

variant_settings() {
    # prints "YAMLSET|GOSPL_ENV" for a variant
    case "$1" in
        default)   echo "|" ;;
        reuseflow) echo "domain.reuseflow=true|" ;;
        fast)      echo "domain.reuseflow=true;diffusion.marineSolver=linear|" ;;
        nodag)     echo "|GOSPL_FLOW_DAG=0" ;;
        *) echo "ERROR: unknown variant '$1'" >&2; exit 1 ;;
    esac
}

submitted=0
for res in ${RESOLUTIONS:-10km 8km 5km}; do
    key="$(echo "$res" | tr '[:lower:]' '[:upper:]')"
    inp_var="INPUT_${key}"
    inp="${!inp_var:-}"
    if [ -z "$inp" ] && [ -f "input_${res}.yml" ]; then
        inp="input_${res}.yml"
    fi
    if [ -z "$inp" ]; then
        echo "[campaign] $res: no input_${res}.yml here and INPUT_${key} not set, skipped"
        continue
    fi
    if [ ! -f "$inp" ]; then
        echo "[campaign] $res: input $inp not found" >&2
        exit 1
    fi
    ranks_var="RANKS_${key}"
    wt_var="WALLTIME_MAP_${key}"
    for v in $VARIANTS; do
        settings="$(variant_settings "$v")"
        echo
        echo "[campaign] $res, variant $v"
        RES="$res" VARIANT="$v" \
        YAMLSET="${settings%%|*}" GOSPL_ENV="${settings#*|}" \
        WALLTIME_MAP="${!wt_var}" \
            "$HERE/submit_sweep.sh" "$inp" ${!ranks_var}
        submitted=$((submitted + 1))
    done
done

if [ "$submitted" -eq 0 ]; then
    echo "[campaign] nothing submitted: no input_<res>.yml here; set INPUT_10KM, INPUT_8KM and/or INPUT_5KM" >&2
    exit 1
fi
