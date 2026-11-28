#!/bin/bash
# goSPL (frozen snapshot of cfaa9f9, 4 ranks) vs FastScape (serial), every scenario,
# 100k and 500k nodes. Results: compare_final.log (one line per run).
cd "$(dirname "$0")"
export GOSPL_SNAPSHOT=$PWD/snapshot_c8e5840
FS=~/.local/share/mamba/envs/fastscape/bin/python
for NP in 4 1; do
for size in 100k 500k; do
  for sc in base mfd ed flex marine all dual; do
    case $sc in marine|all|dual) mesh=mesh_${size}_margin;; *) mesh=mesh_${size}_dev;; esac
    g=$(python run_bench.py $mesh -n $NP --scenario $sc 2>&1 | tail -1 | python3 -c "
import sys,re; l=sys.stdin.read(); g=re.search(r'median step ([0-9.]+)',l); r=re.search(r'rank0 ([0-9]+) MB, other ranks max ([0-9]+)',l)
print(g.group(1) if g else 'FAILED', '%s/%s' % (r.group(1), r.group(2)) if r else '?')")
    f=$($FS fastscape_bench.py $mesh --scenario $sc 2>&1 | python3 -c "
import sys,re; l=sys.stdin.read(); g=re.search(r'median step ([0-9.]+)',l); r=re.search(r'peak RSS ([0-9]+) MB',l)
print(g.group(1) if g else 'FAILED', r.group(1) if r else '?')")
    echo "$size $sc goSPL_np$NP $g FastScape $f" | tee -a compare_final.log
  done
done
done
echo DONE >> compare_final.log
