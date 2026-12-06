#!/bin/bash
# Regenerates the condition files of the Klein four group search (the inputs of the row engine) in a work directory.
#
# Usage: make_conditions.sh WORKDIR NAME...      NAME = F<code>_c<class>, e.g. F21_c7, or "all" for the 119 classes
#
# For each class (code index as in codes/F36_all41.json, class index as in data/aut41.json):
#   WORKDIR/preps/NAME.txt     c22_prep.py: equations (de) ("L" lines) and the condition of every word of weight 8, 10, 12
#                              of C_36, one word per orbit of tau-bar ("C" lines)
#   WORKDIR/preps_h0/NAME.txt  the same conditions plus decision hints ("D"/"S1" lines, written for an older solver and
#                              not read by the current row engine); input of the classes with r = 9 and of the pass
#                              without the freeness conditions
#   WORKDIR/preps_nb/NAME.txt  preps_h0 plus the freeness conditions (add_nebe.py); only for the 35 classes with r >= 10
#   WORKDIR/preps_w0/NAME.txt  preps_nb with other decision hints; only for the six classes of the pass without symmetry
# Every .txt file has a .json sidecar (code, tau-bar, basis), identical for the four directories.
# The files are byte-identical to the recorded ones; data/conditions_sha256.txt lists their sha256.
# About 25 s per class with r = 9 and 30 s per class with r >= 10 (Apple M-series, one process).
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
W=$1; shift
[ -n "$W" ] || { echo "usage: make_conditions.sh WORKDIR NAME..." >&2; exit 2; }
mkdir -p "$W/preps" "$W/preps_h0" "$W/preps_nb" "$W/preps_w0"
names="$*"
[ "$names" = "all" ] && names=$(awk '{print $1}' data/instances_all.txt)
PY="nice -n 10 python3 -I -B"
for N in $names; do
  code=${N#F}; code=${code%%_c*}; cls=${N##*_c}
  $PY src/c22_prep.py --index "$code" --cls "$cls" --out "$W/preps/$N.txt" \
      --codes ../codes/F36_all41.json --aut data/aut41.json
  $PY src/add_flag_h0.py "$W/preps/$N.txt" "$W/preps_h0/$N.txt"
  cp "$W/preps/$N.txt.json" "$W/preps_h0/$N.txt.json"
  if grep -q "^$N preps_nb" data/instances_all.txt; then
    $PY src/add_nebe.py "$W/preps_h0/$N.txt" "$W/preps_nb/$N.txt"
    cp "$W/preps/$N.txt.json" "$W/preps_nb/$N.txt.json"
    case " F4_c7 F16_c0 F21_c7 F22_c2 F24_c0 F26_c2 " in
      *" $N "*) $PY src/add_flag_w0.py "$W/preps_nb/$N.txt" "$W/preps_w0/$N.txt"
                cp "$W/preps/$N.txt.json" "$W/preps_w0/$N.txt.json" ;;
    esac
  fi
done
