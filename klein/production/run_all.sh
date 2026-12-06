#!/bin/bash
# Full row-engine runs for C2 x C2 instances (2026-11-10).  Usage: run_all.sh NPROC NAME...
# Per instance: row order (if missing), table, point check, level check (kp <= 10), then all first-stage assignments in 64 chunks.
cd "$(dirname "$0")"; export PATH=/opt/homebrew/bin:$PATH
NP=$1; shift
mkdir -p out/runs
run_chunk() { N=$1; LO=$2; HI=$3; K=$4; o=out/runs/${N}_c${K}.out
  if [ -s $o ] && grep -q '^DONE' $o; then return; fi
  ./c22_row out/$N.tab range $LO $HI > $o.tmp 2> out/runs/${N}_c${K}.err && mv $o.tmp $o; }
export -f run_chunk
for N in "$@"; do
  echo "$(date '+%F %T') $N: order/export/check" >> out/master.log
  [ -s out/order_$N.json ] || python3 src/row_order.py preps_w0/$N.txt out/order_$N.json 4 1 > out/order_$N.log 2>&1
  python3 src/row_export.py preps_w0/$N.txt out/order_$N.json out/$N.tab > out/export_$N.log 2>&1 || { echo "$N export failed" >> out/master.log; continue; }
  python3 src/row_check.py points preps_w0/$N.txt out/order_$N.json 100 3 > out/check_$N.log 2>&1 || { echo "$N points check failed" >> out/master.log; continue; }
  KP=$(awk '$1=="ROW"{print $2}' out/$N.tab); R1=$(awk '$1=="ROW"{print $3}' out/$N.tab)
  if [ "$KP" -le 10 ]; then
    ROW_TRACE=1 ./c22_row out/$N.tab range 777 793 > out/trace_$N.out 2> /dev/null
    python3 src/row_check.py levels preps_w0/$N.txt out/order_$N.json out/trace_$N.out >> out/check_$N.log 2>&1
    grep -q ' 0 disagree' out/check_$N.log || { echo "$N level check failed" >> out/master.log; continue; }
  fi
  TOT=$((1 << R1)); CH=64; STEP=$((TOT / CH))
  echo "$(date '+%F %T') $N: checks passed ($(tr '\n' ' ' < out/check_$N.log)); start 2^$R1 assignments" >> out/master.log
  for K in $(seq 0 $((CH-1))); do echo "$N $((K*STEP)) $(((K+1)*STEP)) $K"; done | xargs -P $NP -n 4 bash -c 'run_chunk "$0" "$1" "$2" "$3"'
  DONE=$(grep -l '^DONE' out/runs/${N}_c*.out 2>/dev/null | wc -l | tr -d ' '); SOL=$(cat out/runs/${N}_c*.out | grep -c '^SOLUTION')
  echo "$(date '+%F %T') $N: finished chunks $DONE/$CH solutions $SOL" >> out/master.log
done
echo "$(date '+%F %T') ALL_FINISHED" >> out/master.log
