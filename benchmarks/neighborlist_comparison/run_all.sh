#!/bin/bash
# Usage: ./run_all.sh <python> <julia_project>
# All runs pinned to the same 8 physical (P-)cores. Each package is timed in a fresh
# process, so that the memory and GC state left by one package does not affect the next.
PY=$1; JLPROJ=$2
CORES=0,2,4,6,8,10,12,14
cd "$(dirname "$0")"
mkdir -p results
for t in 1 8; do
    for pkg in scipy vesin freud matscipy; do
        OMP_NUM_THREADS=$t taskset -c $CORES $PY bench_python.py $t results/python_${t}t.json $pkg
    done
    for pkg in CellListMap NearestNeighbors PointNeighbors; do
        taskset -c $CORES julia --project=$JLPROJ -t $t bench_julia.jl results/julia_${t}t.json $pkg
    done
done
