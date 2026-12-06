#!/bin/bash
# One shard of the full re-run of the last level of the order-5 enumeration (2026-11-10).  Usage: c5v_shard.sh SHARD
i=$1; N=4000; cd "$(dirname "$0")"; export PATH=/opt/homebrew/bin:$PATH
b=out/$(printf %04d $i)
[ -s $b.summary.json ] && exit 0
rm -f $b.jsonl $b.gens $b.keys $b.log
err() { echo "$(date '+%F %T') shard $i: $1 failed" >> logs/errors.log; exit 0; }
./c5eng final level3.bin $b.jsonl $i/$N --no-orderly --no-rot > $b.log 2>&1 || err final
if [ -s $b.jsonl ]; then
  ./c5eng dgens $b.jsonl $b.gens >> $b.log 2>&1 || err dgens
  ./dcanon $b.gens $b.keys >> $b.log 2>&1 || err dcanon
fi
python3 src/c5v_check.py $i $N >> logs/check.log 2>> $b.log || err check
gzip -f $b.jsonl; rm -f $b.gens $b.keys
