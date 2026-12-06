#!/bin/bash
# Stage 1 (first-stage conditions, words of wD) for every class; single-threaded, niced.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
out=logs/stage1_all.log
: > "$out"
for f in data/cls/c*_k*.cls; do
  nice ./klein_search "$f" -stage1only | tail -1 | sed "s|^|$(basename "$f" .cls) |" >> "$out"
done
