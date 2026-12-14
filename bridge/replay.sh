#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH=thin
for f in bridge/check_windows.py bridge/check_branch.py bridge/check_marked.py thin/apartment_trace_counts.py
do
   echo "===$f"
   python3 "$f"
done
sh signed/replay.sh
