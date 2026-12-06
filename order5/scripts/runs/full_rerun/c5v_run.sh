#!/bin/bash
# Full re-run, all shards.  Usage: c5v_run.sh NPROC
cd "$(dirname "$0")"; mkdir -p out logs
echo "$(date '+%F %T') start, $1 processes" >> logs/master.log
seq 0 3999 | xargs -P "$1" -n 1 ./c5v_shard.sh
echo "$(date '+%F %T') ALL_FINISHED summaries $(ls out/*.summary.json 2>/dev/null | wc -l | tr -d ' ')/4000" >> logs/master.log
