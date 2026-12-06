#!/bin/bash
# All first-stage assignments of the listed C2 x C2 instances with the row engine and the symmetry reduction (2026-11-10).
# Usage: run_stratum.sh NPROC LIST     LIST lines: NAME PREPDIR
# Env: OUT (default out2) output directory, SRC (default src2) scripts, BIN (default ./c22_row_g) engine.
cd "$(dirname "$0")"; export PATH=/opt/homebrew/bin:$PATH
export OUT=${OUT:-out2} SRC=${SRC:-src2} BIN=${BIN:-./c22_row_g}
mkdir -p $OUT/runs $OUT/logs
one() { N=$1; P=$2; L=$OUT/logs/$N.log; : > $L
  if [ -s $OUT/runs/$N.out ] && grep -q '^DONE' $OUT/runs/$N.out; then return; fi
  fail() { echo "$(date '+%F %T') $N FAILED at $1: $(tail -1 $L)" >> $OUT/stratum.log; }
  python3 $SRC/row_order.py $P/$N.txt $OUT/order_$N.json 4 1 >> $L 2>&1 || {
    if tail -1 $L | grep -qE 'equations inconsistent|first stage infeasible'; then
      echo "$(date '+%F %T') $N INFEASIBLE at the first stage ($(tail -1 $L | sed 's/AssertionError: //'))" >> $OUT/stratum.log
    else fail order; fi; return; }
  python3 $SRC/row_export.py $P/$N.txt $OUT/order_$N.json $OUT/$N.tab >> $L 2>&1 || { fail export; return; }
  python3 $SRC/row_group.py $P/$N.txt $OUT/$N.grp >> $L 2>&1 || { fail group; return; }
  python3 $SRC/row_check.py points $P/$N.txt $OUT/order_$N.json 60 3 >> $L 2>&1 || { fail points; return; }
  Q=$(awk '$1=="NAT"{print $2}' $OUT/$N.tab); KP=$(awk '$1=="ROW"{print $2}' $OUT/$N.tab)
  [ -z "$Q" ] && { fail "natural part"; return; }
  ROW_TRACE=12 ROW_GROUP=$OUT/$N.grp $BIN $OUT/$N.tab nat 0 $((1 << Q)) > $OUT/runs/$N.out.tmp 2> $OUT/runs/$N.err || { fail engine; return; }
  mv $OUT/runs/$N.out.tmp $OUT/runs/$N.out
  if [ "$KP" -le 10 ]; then python3 $SRC/row_check.py levels $P/$N.txt $OUT/order_$N.json $OUT/runs/$N.out >> $L 2>&1 || { fail levels; return; }; fi
  echo "$(date '+%F %T') $N natural 2^$Q | $(grep '^DONE' $OUT/runs/$N.out) | $(grep -h 'centraliser order' $L | cut -d';' -f1) | $(grep -h 'level sizes' $L)" >> $OUT/stratum.log
}
export -f one
cat "$2" | xargs -P "$1" -n 2 bash -c 'one "$0" "$1"'
echo "$(date '+%F %T') LIST_FINISHED $2" >> $OUT/stratum.log
