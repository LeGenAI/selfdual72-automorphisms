#!/bin/bash
# Complete length-72 run: stage 1 for all 119 classes (default t'-basis),
# order choice for the classes with first-stage assignments, rewrite of those
# class files with the chosen t'-basis, and the full search on every class.
# Single-threaded, niced, one process at a time.
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
mkdir -p logs data/orders data/cls_ord data/sols
start=$(date +%s)
# 1. order choice (classes with a nonempty first stage)
for f in data/cls/c*_k*.cls; do
  t=$(basename "$f" .cls)
  nice ./klein_search "$f" -choose 4 data/orders/$t.ord > logs/choose_$t.log
done
nice python3 -I make_orders.py data/cls data/orders data/orders/orders.json
tags=$(ls data/orders/*.ord | xargs -n1 basename | sed 's/\.ord$//' | sed -E 's/^c0?([0-9]+)_k([0-9]+)$/\1:\2/')
nice python3 -I write_classes.py data/classes36.json data/cls_ord $tags --order data/orders/orders.json > logs/write_classes_ordered.log
# 2. full search: ordered files where they exist, default files otherwise
out=logs/search_all.log
: > "$out"
for f in data/cls/c*_k*.cls; do
  t=$(basename "$f" .cls)
  g=$f
  [ -f data/cls_ord/$t.cls ] && g=data/cls_ord/$t.cls
  nice ./klein_search "$g" -sols data/sols/$t.sols > logs/search_$t.log
  echo "$t $(grep -E '^stage1' logs/search_$t.log | sed 's/stage1: //') | $(grep RESULT logs/search_$t.log)" >> "$out"
done
echo "total wall time $(( $(date +%s) - start )) s" >> "$out"
