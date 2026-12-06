#!/bin/sh
# Second (independent) complete order-3 search over reps_other.u32.
# usage: master.sh PROCESSES [FIRST_BLOCK LAST_BLOCK [down]]
# Blocks FIRST..LAST (inclusive; default all) are run, in descending order with "down".
# Restart after an interruption with the same command: finished blocks are skipped.
P=${1:-10}; BS=${BS:-2000}; export BS
mkdir -p out tmp logs
NREP=$(( $(stat -f %z reps_other.u32) / 4 )); NB=$(( (NREP + BS - 1) / BS ))
F=${2:-0}; L=${3:-$((NB-1))}
echo "$(date +%F_%T) START processes=$P entries=$NREP blocks=$NB block_size=$BS range=$F..$L order=${4:-up} host=$(hostname -s)" >> logs/master.log
if [ "$4" = down ]; then seq "$L" -1 "$F"; else seq "$F" "$L"; fi | xargs -P "$P" -n 1 ./run_block.sh
echo "$(date +%F_%T) RANGE_FINISHED range=$F..$L host=$(hostname -s)" >> logs/master.log
