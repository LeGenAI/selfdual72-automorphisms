#!/bin/bash
# usage: gates_loop.sh ENGINE OUTDIR FIRST LAST PARALLEL
#   repeatedly looks for finished final shards (final_i.log with a summary line) in OUTDIR whose hits have not been
#   gate-processed yet, runs `ENGINE gates final_i.jsonl gates_i.jsonl` for them (PARALLEL at a time), and exits
#   when all shards FIRST..LAST are processed.
set -u
ENGINE=$1; OUTDIR=$2; FIRST=$3; LAST=$4; P=$5
export ENGINE OUTDIR
gate_one() {
  i=$1
  rm -f "$OUTDIR/gates_$i.jsonl"
  if [ -s "$OUTDIR/final_$i.jsonl" ]; then
    "$ENGINE" gates "$OUTDIR/final_$i.jsonl" "$OUTDIR/gates_$i.jsonl" > "$OUTDIR/gates_$i.log" 2>&1
  else
    echo "gates: 0 hits processed (empty shard)" > "$OUTDIR/gates_$i.log"
  fi
  touch "$OUTDIR/gates_$i.done"
  echo "gates shard $i: $(grep '^gates' "$OUTDIR/gates_$i.log" | cut -c1-120)"
}
export -f gate_one
while true; do
  todo=""
  alldone=1
  for i in $(seq "$FIRST" "$LAST"); do
    if [ -f "$OUTDIR/gates_$i.done" ]; then continue; fi
    alldone=0
    if [ -f "$OUTDIR/final_$i.log" ] && grep -q "^final " "$OUTDIR/final_$i.log"; then todo="$todo $i"; fi
  done
  if [ "$alldone" = 1 ]; then echo "GATES_LOOP_DONE $FIRST-$LAST"; exit 0; fi
  if [ -n "$todo" ]; then echo $todo | tr ' ' '\n' | xargs -P "$P" -I{} bash -c 'gate_one {}'; fi
  sleep 120
done
