#!/bin/bash
###############################################################################
# Performance campaign on NCI Gadi, in two parts:
#
#   scaling   strong scaling of the three global meshes of the user guide
#             (docs/user_guide/hpc_scaling.rst) at the rank counts of the
#             sweeps published before November 2026, so the new code can be
#             compared with them;
#   features  the cost of the processes and options added since (dual
#             lithology, provenance, gravity currents, carbonates, waves,
#             groundwater, soil, reuseflow ...) on one mesh at a few rank
#             counts, against the same model without them.
#
# Run it on a Gadi login node from the data folder (/scratch/do20/$USER/new_scaling)
# that holds input_10km.yml, input_8km.yml, input_5km.yml (scripts/scaling/
# inputs/), the mesh folders vars_10/, vars_8/, vars_5/ and, for the feature
# variants, their features.npz (make_feature_maps.py):
#
#   DRYRUN=1 ./campaign.sh       # print the qsub commands only
#   ./campaign.sh                # both parts
#   PARTS=features ./campaign.sh
#
# Environment overrides (also those of submit_sweep.sh: SCALING_PROJECT, QUEUE,
# MEM_MODE, ...):
#   PARTS        "scaling features" (default both)
#   STEPS        steps per run (default 6: the first sets up the solvers and
#                is left out of the median step time, the analysis default)
#   INPUT_10KM, INPUT_8KM, INPUT_5KM  inputs (default input_<res>.yml here)
#   -- scaling --
#   RESOLUTIONS  meshes (default "10km 8km 5km")
#   VARIANTS     variants run at every rank count (default "default")
#   RANKS_10KM, RANKS_8KM, RANKS_5KM, WALLTIME_MAP_<res>  (defaults below,
#                generous: the published sweeps took 9 min at 16 ranks on
#                10 km and 13 min at 96 ranks on 5 km for 3 steps, set-up
#                not included)
#   -- features --
#   FEATURE_RES      mesh (default 10km)
#   FEATURE_RANKS    rank counts (default "48 96 192"; the default variant at
#                    these counts comes from the scaling part, or add
#                    "default" to FEATURES when PARTS=features)
#   FEATURES         variants (default: all feature variants below)
#   FEATURE_WALLTIME (default 01:00:00)
#
# Variants (scripts/scaling/variants/ for the overlays):
#   default      the input as it is
#   reuseflow    domain: reuseflow (one flow accumulation a step)
#   fast         reuseflow + marineSolver: linear
#   nodag        GOSPL_FLOW_DAG=0 (iterative routing solves, as before
#                November 2026)
#   dual         dual lithology and stratigraphy
#   provenance   dual + 4 provenance classes
#   gravity      dual + gravity currents (flood trigger)
#   carbonate    carbonate factories, pelagic carbonate and clay (lithology
#                columns through the marine routing and diffusion)
#   waves        carbonate + waves + coastal erosion
#   groundwater  water table + duricrust
#   soil         soil production and transport (Newton solve since
#                2026-11-29; with the former SNES a step took ~150x the default
#                on a 370k-node global mesh)
#
# Results: scaling_<res>_<variant>/scaling_p<N>.json; then
#   python analyze_scaling.py scaling_10km_default -o scaling_10km_default/summary
#   python compare_published.py scaling_10km_default --res 10
#   python feature_cost.py . --res 10km
###############################################################################
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
VDIR="$HERE/variants"
# NCI project of the jobs. Not PROJECT: Gadi sets PROJECT to your default
# project at login, which would silently replace do20.
export SCALING_PROJECT="${SCALING_PROJECT:-do20}"
export STEPS="${STEPS:-6}"
export IO="${IO:-off}"
PARTS="${PARTS:-scaling features}"
VARIANTS="${VARIANTS:-default}"

RANKS_10KM="${RANKS_10KM:-16 24 48 96 144 192 240 288}"
RANKS_8KM="${RANKS_8KM:-24 48 96 144 192 240 288 336 384}"
RANKS_5KM="${RANKS_5KM:-96 144 192 240 288 336 384 432 480 528}"

WALLTIME_MAP_10KM="${WALLTIME_MAP_10KM:-16=01:30:00,24=01:00:00,48=00:40:00,96=00:30:00,144=00:30:00,192=00:30:00,240=00:30:00,288=00:30:00}"
WALLTIME_MAP_8KM="${WALLTIME_MAP_8KM:-24=02:00:00,48=01:15:00,96=00:45:00,144=00:40:00,192=00:40:00,240=00:40:00,288=00:40:00,336=00:40:00,384=00:40:00}"
WALLTIME_MAP_5KM="${WALLTIME_MAP_5KM:-96=02:30:00,144=02:00:00,192=01:30:00,240=01:15:00,288=01:15:00,336=01:00:00,384=01:00:00,432=01:00:00,480=01:00:00,528=01:00:00}"

FEATURE_RES="${FEATURE_RES:-10km}"
FEATURE_RANKS="${FEATURE_RANKS:-48 96 192}"
FEATURES="${FEATURES:-dual provenance gravity carbonate waves groundwater soil reuseflow fast}"
FEATURE_WALLTIME="${FEATURE_WALLTIME:-01:00:00}"

variant_settings() {
    # prints "YAMLSET|OVERLAYS|GOSPL_ENV" for a variant
    case "$1" in
        default)     echo "||" ;;
        reuseflow)   echo "domain.reuseflow=true||" ;;
        fast)        echo "domain.reuseflow=true;diffusion.marineSolver=linear||" ;;
        nodag)       echo "||GOSPL_FLOW_DAG=0" ;;
        dual|provenance|gravity|carbonate|groundwater|soil)
                     echo "|$VDIR/$1.yml|" ;;
        waves)       echo "|$VDIR/carbonate.yml;$VDIR/waves.yml|" ;;
        *) echo "ERROR: unknown variant '$1'" >&2; return 1 ;;
    esac
}

input_for() {
    local key inp_var inp
    key="$(echo "$1" | tr '[:lower:]' '[:upper:]')"
    inp_var="INPUT_${key}"
    inp="${!inp_var:-}"
    if [ -z "$inp" ] && [ -f "input_$1.yml" ]; then
        inp="input_$1.yml"
    fi
    echo "$inp"
}

submit() {   # res variant walltime_map walltime ranks...
    local res="$1" v="$2" wmap="$3" wt="$4"
    shift 4
    local settings rest inp
    settings="$(variant_settings "$v")"
    inp="$(input_for "$res")"
    rest="${settings#*|}"
    echo
    echo "[campaign] $res, variant $v, ranks $*"
    RES="$res" VARIANT="$v" \
    YAMLSET="${settings%%|*}" OVERLAYS="${rest%%|*}" GOSPL_ENV="${rest#*|}" \
    WALLTIME_MAP="$wmap" WALLTIME="$wt" \
        "$HERE/submit_sweep.sh" "$inp" "$@"
}

submitted=0
for part in $PARTS; do
    case "$part" in
    scaling)
        for res in ${RESOLUTIONS:-10km 8km 5km}; do
            inp="$(input_for "$res")"
            if [ -z "$inp" ]; then
                echo "[campaign] $res: no input_${res}.yml here, skipped"
                continue
            fi
            [ -f "$inp" ] || { echo "[campaign] $res: $inp not found" >&2; exit 1; }
            key="$(echo "$res" | tr '[:lower:]' '[:upper:]')"
            ranks_var="RANKS_${key}"
            wt_var="WALLTIME_MAP_${key}"
            for v in $VARIANTS; do
                submit "$res" "$v" "${!wt_var}" "01:00:00" ${!ranks_var}
                submitted=$((submitted + 1))
            done
        done
        ;;
    features)
        inp="$(input_for "$FEATURE_RES")"
        if [ -z "$inp" ] || [ ! -f "$inp" ]; then
            echo "[campaign] features: no input for $FEATURE_RES" >&2
            exit 1
        fi
        meshdir="$(python3 -c "import sys,yaml;print(__import__('os').path.dirname(yaml.safe_load(open(sys.argv[1]))['domain']['npdata'][0]))" "$inp" 2>/dev/null || true)"
        if [ -n "$meshdir" ] && [ ! -f "$meshdir/features.npz" ]; then
            echo "[campaign] WARNING: $meshdir/features.npz missing: run" \
                 "python $HERE/make_feature_maps.py $meshdir/mesh.npz first" >&2
        fi
        for v in $FEATURES; do
            submit "$FEATURE_RES" "$v" "" "$FEATURE_WALLTIME" $FEATURE_RANKS
            submitted=$((submitted + 1))
        done
        ;;
    *) echo "[campaign] unknown part '$part'" >&2; exit 1 ;;
    esac
done

if [ "$submitted" -eq 0 ]; then
    echo "[campaign] nothing submitted" >&2
    exit 1
fi
