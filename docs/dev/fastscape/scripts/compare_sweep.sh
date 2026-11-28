#!/bin/bash
# goSPL (frozen snapshot of the one-pass continental cascade commit) at 1/4/8
# ranks, every scenario; reuseflow and linear marine + reuseflow on the
# depositional ones. FastScape timings: compare_final.log (unchanged code).
# Results: compare_sweep.log, one line per run.
cd "$(dirname "$0")"
export GOSPL_SNAPSHOT=$PWD/snapshot_sweep
run() {  # mesh np scenario tag envs...
  local mesh=$1 np=$2 sc=$3 tag=$4; shift 4
  g=$(env TAG=_cs$tag "$@" python run_bench.py $mesh -n $np --scenario $sc 2>&1 | tail -1 | python3 -c "
import sys,re; l=sys.stdin.read(); g=re.search(r'median step ([0-9.]+)',l); r=re.search(r'rank0 ([0-9]+) MB, other ranks max ([0-9]+)',l)
print(g.group(1) if g else 'FAILED', '%s/%s' % (r.group(1), r.group(2)) if r else '?')")
  echo "$mesh $sc np$np ${tag:-default} $g" | tee -a compare_sweep.log
}
for NP in 4 8 1; do
for size in 100k 500k; do
  for sc in base mfd ed flex marine all dual; do
    case $sc in marine|all|dual) mesh=mesh_${size}_margin;; *) mesh=mesh_${size}_dev;; esac
    run $mesh $NP $sc ""
    case $sc in ed|marine|all|dual)
      run $mesh $NP $sc reuse REUSE_FLOW=1
      case $sc in marine|all|dual) run $mesh $NP $sc linreuse REUSE_FLOW=1 MARINE_SOLVER=linear;; esac;;
    esac
  done
done
done
echo DONE >> compare_sweep.log
