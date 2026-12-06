#!/bin/bash
# Code 22, class 2 without the freeness constraints: all first-stage assignments, no symmetry (2026-11-10).
cd "$(dirname "$0")"; export PATH=/opt/homebrew/bin:$PATH
N=F22_c2; O=out5; mkdir -p $O/runs
python3 src2/row_order.py preps_h0/$N.txt $O/order_$N.json 4 1 > $O/order.log 2>&1 || { echo ORDER_FAILED >> $O/master.log; exit 1; }
python3 src2/row_export.py preps_h0/$N.txt $O/order_$N.json $O/$N.tab > $O/export.log 2>&1 || { echo EXPORT_FAILED >> $O/master.log; exit 1; }
python3 src3/row_check.py points preps_h0/$N.txt $O/order_$N.json 60 3 > $O/check.log 2>&1 || { echo CHECK_FAILED >> $O/master.log; exit 1; }
R1=$(awk '$1=="ROW"{print $3}' $O/$N.tab); TOT=$((1 << R1)); CH=64; STEP=$((TOT / CH))
echo "$(date '+%F %T') $N plain: $(cat $O/check.log); start 2^$R1 assignments" >> $O/master.log
run_chunk() { LO=$1; HI=$2; K=$3; ./c22_row_g out5/F22_c2.tab range $LO $HI > out5/runs/c$K.out.tmp 2> out5/runs/c$K.err && mv out5/runs/c$K.out.tmp out5/runs/c$K.out; }
export -f run_chunk
for K in $(seq 0 $((CH-1))); do echo "$((K*STEP)) $(((K+1)*STEP)) $K"; done | xargs -P 8 -n 3 bash -c 'run_chunk "$0" "$1" "$2"'
echo "$(date '+%F %T') $N plain: finished chunks $(grep -l '^DONE' $O/runs/c*.out | wc -l | tr -d ' ')/$CH solutions $(cat $O/runs/c*.out | grep -c '^SOLUTION')" >> $O/master.log
echo PLAIN22_FINISHED >> $O/master.log
