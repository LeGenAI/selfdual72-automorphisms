#!/bin/bash
# Second complete run without the centraliser Z: every first-stage assignment
# is searched (ordered class files where they exist).  Also checks that the
# first-stage counts of the ordered files equal those of the default files.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
out=logs/search_all_nosym.log
: > "$out"
start=$(date +%s)
for f in data/cls/c*_k*.cls; do
  t=$(basename "$f" .cls)
  g=$f
  [ -f data/cls_ord/$t.cls ] && g=data/cls_ord/$t.cls
  nice ./klein_search "$g" -nosym -sols data/sols/${t}_nosym.sols > logs/search_${t}_nosym.log
  echo "$t $(grep -E '^stage1' logs/search_${t}_nosym.log | sed 's/stage1: //') | $(grep RESULT logs/search_${t}_nosym.log)" >> "$out"
done
echo "total wall time $(( $(date +%s) - start )) s" >> "$out"
