#!/bin/bash
# Length-48 control of the row engine (paper, Section 4.4, second item), in a work directory.
# Usage: rerun_q48.sh WORKDIR
# q48 = extended quadratic residue code of length 48; sigma: x -> -1/x and a second involution of PSL(2,47) generate a
# Klein four group; src/control_q48.py writes the condition file for this class with minimum weight 12 in place of 16
# and the form of q48 itself. The engine is run over every first-stage assignment without symmetry (expected: 192
# forms) and with the orbit reduction (expected: 96 forms); q48_check.py compares the two sets, looks for the form of
# q48 and rebuilds every code. About 2 minutes.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PATH="$PATH:${NAUTY_PREFIX:-/opt/homebrew}/bin"   # dreadnaut; appended so that python3 stays the one on PATH
W=$1; [ -n "$W" ] || { echo "usage: rerun_q48.sh WORKDIR" >&2; exit 2; }
mkdir -p "$W"; HERE=$(pwd)
PY="nice -n 10 python3 -I -B"
set -e
(cd "$W" && mkdir -p preps && $PY "$HERE/src/control_q48.py" > control_q48.log 2>&1)
P=$W/preps/control_q48.txt
$PY src/row_order.py "$P" "$W/order_q48.json" 4 1 > "$W/q48.log" 2>&1
$PY src/row_export.py "$P" "$W/order_q48.json" "$W/q48.tab" >> "$W/q48.log" 2>&1
$PY src/row_group.py "$P" "$W/q48.grp" >> "$W/q48.log" 2>&1
R1=$(awk '$1=="ROW"{print $3}' "$W/q48.tab"); Q=$(awk '$1=="NAT"{print $2}' "$W/q48.tab")
nice -n 10 ./c22_row "$W/q48.tab" range 0 $((1 << R1)) > "$W/range.out" 2> "$W/range.err"
ROW_GROUP=$W/q48.grp nice -n 10 ./c22_row "$W/q48.tab" nat 0 $((1 << Q)) > "$W/nat.out" 2> "$W/nat.err"
grep '^DONE' "$W/range.out"; grep '^DONE' "$W/nat.out"
$PY src/row_check.py xsol "$P" "$W/q48.tab.json" "$W/range.out"
$PY q48_check.py "$P" "$W/q48.tab.json" "$W/q48.grp.json" "$W/range.out" "$W/nat.out" "$W/preps/control_q48_truth.json"
