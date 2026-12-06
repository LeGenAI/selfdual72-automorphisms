#!/bin/bash
# usage: run_queue.sh ENGINE MODE IN OUTDIR NSHARDS FIRST LAST PARALLEL [extra args...]
#   runs shards FIRST..LAST of NSHARDS through a queue with PARALLEL concurrent processes (xargs -P);
#   a shard whose output file already exists (and whose log has a summary line) is skipped (restartable).
set -u
ENGINE=$1; MODE=$2; IN=$3; OUTDIR=$4; N=$5; FIRST=$6; LAST=$7; P=$8; shift 8
mkdir -p "$OUTDIR"
export ENGINE MODE IN OUTDIR N
export EXTRA="$*"
run_one() {
  i=$1
  if [ "$MODE" = final ]; then out="$OUTDIR/final_$i.jsonl"; else out="$OUTDIR/${MODE}_$i.bin"; fi
  log="$OUTDIR/${MODE}_$i.log"
  if [ -f "$log" ] && grep -q "^$MODE " "$log"; then echo "shard $i already done"; return 0; fi
  rm -f "$out"
  "$ENGINE" "$MODE" "$IN" "$out" "$i/$N" $EXTRA > "$log" 2>&1
  echo "shard $i finished: $(grep "^$MODE " "$log" | cut -c1-160)"
}
export -f run_one
seq "$FIRST" "$LAST" | xargs -P "$P" -I{} bash -c 'run_one {}'
echo "QUEUE_DONE $FIRST-$LAST"
