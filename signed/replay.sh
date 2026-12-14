#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH=thin
for f in signed/check_signed.py signed/check_pencil.py signed/check_spaces.py signed/check_signed_model.py signed/check_large_balls.py signed/check_tight.py signed/check_classical.py signed/check_rank26.py signed/three_lines.py signed/rank_tests.py signed/model_check.py signed/fork_bound.py thin/trace_gap.py thin/trace_upper_bound.py thin/grid_path_closure.py
do
   echo "===$f"
   case "$f" in
   *_model.py|*/model_check.py|*/check_classical.py|*/rank_tests.py) python3 "$f" data/generators.npy ;;
   *) python3 "$f" ;;
   esac
done
