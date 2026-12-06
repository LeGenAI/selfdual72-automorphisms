#!/bin/bash
# Planted-solution tests, part 2: r = 10 and r = 11.  With --fs K the planted
# x0 is one of the K smallest real first-stage values (so only second-stage
# words are dropped) and the naive engine is compared on those K values.
# c24_k4 (r = 11, empty first stage) uses a random x0.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
out=logs/planted_tests_part2.log
: > "$out"
for spec in "c21_k8 5 --fs 4" "c04_k4 6 --fs 4" "c34_k4 7 --fs 4" "c22_k2 8 --fs 2" "c24_k4 10"; do
  set -- $spec
  nice python3 -I planted_test.py "$@" --timeout 900 >> "$out" 2>&1 || echo "ERROR $1" >> "$out"
done
echo DONE >> "$out"
