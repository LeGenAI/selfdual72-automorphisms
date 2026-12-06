#!/bin/sh
# Complete order-3 search over the representatives in reps.u32.  usage: master.sh [processes]
# Restart after an interruption with the same command: finished blocks are skipped.
P=${1:-10}; BS=${BS:-2000}; export BS
mkdir -p out tmp logs
NREP=$(( $(stat -f %z reps.u32) / 4 )); NB=$(( (NREP + BS - 1) / BS ))
echo "$(date +%F_%T) START processes=$P representatives=$NREP blocks=$NB block_size=$BS" >> logs/master.log
seq 0 $((NB-1)) | xargs -P "$P" -n 1 ./run_block.sh
echo "$(date +%F_%T) ALL_FINISHED" >> logs/master.log
