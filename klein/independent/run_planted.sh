#!/bin/bash
# Planted-solution tests of the search engine (see planted_test.py), part 1:
# random x0 (first-stage words may be dropped too), r = 9 classes.
# (The original list continued with r = 10 and 11 classes; with a random x0 the
# reduced first stage of an r = 10 class is so large that the run was stopped
# during c21_k8 after 11 minutes; those classes are tested by run_planted2.sh.)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
out=logs/planted_tests_part1.log
: > "$out"
for spec in c01_k2:2 c36_k0:3 c23_k0:4; do
  t=${spec%%:*}; s=${spec##*:}
  nice python3 -I planted_test.py $t $s --timeout 1200 >> "$out" 2>&1 || echo "ERROR $t" >> "$out"
done
echo DONE >> "$out"
