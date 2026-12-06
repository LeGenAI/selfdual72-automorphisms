#!/bin/bash
# usage: run_shards.sh ENGINE MODE IN OUTDIR NSHARDS "i j k ..." [extra args...]
#   launches ENGINE MODE IN OUTDIR/MODE_i.{bin|jsonl} i/NSHARDS extra...  for each listed shard i (nohup, logs in OUTDIR)
set -u
ENGINE=$1; MODE=$2; IN=$3; OUTDIR=$4; N=$5; SHARDS=$6; shift 6
mkdir -p "$OUTDIR"
for i in $SHARDS; do
  if [ "$MODE" = final ]; then out="$OUTDIR/final_$i.jsonl"; else out="$OUTDIR/${MODE}_$i.bin"; fi
  nohup "$ENGINE" "$MODE" "$IN" "$out" "$i/$N" "$@" > "$OUTDIR/${MODE}_$i.log" 2>&1 &
  echo "launched shard $i/$N -> $out (pid $!)"
done
