#!/bin/bash
# goSPL marine scenarios with marineSolver: linear, 1/4/8 ranks (frozen snapshot)
cd "$(dirname "$0")"
export GOSPL_SNAPSHOT=$PWD/snapshot_lin MARINE_SOLVER=linear
for NP in 1 4 8; do for size in 100k 500k; do for sc in marine all dual; do
  g=$(python run_bench.py mesh_${size}_margin -n $NP --scenario $sc 2>&1 | tail -1 | python3 -c "
import sys,re; l=sys.stdin.read(); g=re.search(r'median step ([0-9.]+)',l); print(g.group(1) if g else 'FAILED')")
  echo "$size $sc linear_np$NP $g" | tee -a compare_linear.log
done; done; done
echo DONE >> compare_linear.log
