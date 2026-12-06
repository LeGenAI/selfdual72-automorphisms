#!/bin/bash
# Reruns the search of one class (C_36, tau-bar) exactly as run_stratum.sh did in the recorded symmetric pass, in a work
# directory, with the scripts of src/ and the engine ./c22_row (build it with "make" in the parent directory).
#
# Usage: rerun_class.sh NAME PREPFILE OUTDIR [YLIST]
#   NAME      F<code>_c<class>, e.g. F1_c2
#   PREPFILE  its condition file (from make_conditions.sh): preps_h0/NAME.txt for r = 9 and for the pass without the
#             freeness conditions, preps_nb/NAME.txt for the classes with r >= 10
#   YLIST     optional: a file of lines "Y <hex>" (first-stage assignments). The engine then searches only these
#             assignments (c22_row ... list YLIST 0 1, without the group) instead of the whole class; used by the quick
#             checks to repeat the first 12 searched assignments of a large class (their "JC" trace lines).
# Steps (as in run_stratum.sh): row order (greedy, 4 sample first-stage assignments, seed 1); export of the engine table;
# the symmetry group (centraliser Z and the translation by kappa_{Y_1}) on the natural first-stage coordinates; the check
# of the table against the conditions at 60 random points; the engine over all natural parts with ROW_TRACE=12 and the
# group; the check of the level sizes of the first 12 searched assignments against the Python reference (if r <= 10).
# Output: OUTDIR/NAME.log (all messages), OUTDIR/NAME.out (engine output), and one summary line on stdout in the format
# of results/stratum_symmetric.log (without the time stamp).
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PATH="$PATH:${NAUTY_PREFIX:-/opt/homebrew}/bin"   # dreadnaut; appended so that python3 stays the one on PATH
N=$1; P=$2; O=$3; YL=$4
[ -n "$O" ] || { echo "usage: rerun_class.sh NAME PREPFILE OUTDIR [YLIST]" >&2; exit 2; }
mkdir -p "$O"; L=$O/$N.log; : > "$L"
PY="nice -n 10 python3 -I -B"
fail() { echo "$N FAILED at $1: $(tail -1 "$L")"; exit 1; }
$PY src/row_order.py "$P" "$O/order_$N.json" 4 1 >> "$L" 2>&1 || {
  if tail -1 "$L" | grep -qE 'equations inconsistent|first stage infeasible'; then
    echo "$N INFEASIBLE at the first stage ($(tail -1 "$L" | sed 's/AssertionError: //'))"; exit 0
  fi; fail order; }
$PY src/row_export.py "$P" "$O/order_$N.json" "$O/$N.tab" >> "$L" 2>&1 || fail export
$PY src/row_group.py "$P" "$O/$N.grp" >> "$L" 2>&1 || fail group
$PY src/row_check.py points "$P" "$O/order_$N.json" 60 3 >> "$L" 2>&1 || fail points
Q=$(awk '$1=="NAT"{print $2}' "$O/$N.tab"); KP=$(awk '$1=="ROW"{print $2}' "$O/$N.tab")
[ -z "$Q" ] && fail "natural part"
if [ -n "$YL" ]; then
  ROW_TRACE=12 nice -n 10 ./c22_row "$O/$N.tab" list "$YL" 0 1 > "$O/$N.out" 2> "$O/$N.err" || fail engine
else
  ROW_TRACE=12 ROW_GROUP=$O/$N.grp nice -n 10 ./c22_row "$O/$N.tab" nat 0 $((1 << Q)) > "$O/$N.out" 2> "$O/$N.err" || fail engine
fi
if [ "$KP" -le 10 ]; then $PY src/row_check.py levels "$P" "$O/order_$N.json" "$O/$N.out" >> "$L" 2>&1 || fail levels; fi
echo "$N natural 2^$Q | $(grep '^DONE' "$O/$N.out") | $(grep -h 'centraliser order' "$L" | cut -d';' -f1) | $(grep -h 'level sizes' "$L")"
