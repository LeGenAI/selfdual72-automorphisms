#!/bin/bash
# Condition checker against the definition: 4 random forms in each of 11 classes.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
out=logs/condition_tests.log
: > "$out"
seed=100
for spec in cls_ord:c01_k2 cls_ord:c23_k0 cls_ord:c36_k0 cls_ord:c04_k4 cls_ord:c16_k2 cls_ord:c21_k8 \
            cls_ord:c22_k2 cls_ord:c34_k4 cls:c01_k3 cls:c24_k4 cls:c09_k0; do
  d=${spec%%:*}; t=${spec##*:}
  seed=$((seed+1))
  nice python3 -I verify_conditions.py data/$d $t 4 $seed --all14 >> "$out" 2>&1 || echo "FAILED $t" >> "$out"
done
