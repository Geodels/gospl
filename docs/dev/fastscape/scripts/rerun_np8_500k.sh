#!/bin/bash
# Re-time the 500k-margin 8-rank runs of compare_sweep.sh (the first pass
# overlapped other jobs). Appends to compare_sweep_np8.log; the figure and
# table scripts prefer these lines.
cd "$(dirname "$0")"
export GOSPL_SNAPSHOT=$PWD/snapshot_sweep
for sc in marine all dual; do
  for v in "default:" "reuse:REUSE_FLOW=1" "linreuse:REUSE_FLOW=1 MARINE_SOLVER=linear"; do
    tag=${v%%:*}; e=${v#*:}
    g=$(env TAG=_cs8$tag $e python run_bench.py mesh_500k_margin -n 8 --scenario $sc 2>&1 | tail -1 | python3 -c "
import sys,re; l=sys.stdin.read(); g=re.search(r'median step ([0-9.]+)',l); r=re.search(r'rank0 ([0-9]+) MB, other ranks max ([0-9]+)',l)
print(g.group(1) if g else 'FAILED', '%s/%s' % (r.group(1), r.group(2)) if r else '?')")
    echo "mesh_500k_margin $sc np8 $tag $g" | tee -a compare_sweep_np8.log
  done
done
