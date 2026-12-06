#!/bin/bash
# Quick checks for the Klein four group part (Section 4 of the paper). Run from any directory:
#     ./run_quick_checks.sh            (about 8 minutes wall on an Apple M-series machine; 2 processes at a time)
#     ./run_quick_checks.sh --more     (also all 376 class files and the complete search of the second program; about 10 minutes in all)
# Builds the programs, reruns small parts of both computations in work/quick/ (deleted and recreated on every run) and
# compares the results with the recorded outputs and data in this directory. Prints PASS or FAIL per check and exits
# with status 1 if any check fails. Requirements: see README.md (clang, python3 with numpy and sympy, dreadnaut).
cd "$(dirname "$0")" || exit 2
K=$(pwd)
MORE=0; [ "$1" = "--more" ] && MORE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NAUTY_PREFIX=${NAUTY_PREFIX:-/opt/homebrew}
export PATH="$PATH:$NAUTY_PREFIX/bin"          # dreadnaut; appended so that python3 stays the one on PATH
PY="nice -n 10 python3 -I -B"
W=$K/work/quick
rm -rf "$W"; mkdir -p "$W"
T0=$(date +%s)

res() {  # res RESULTFILE STATUS TEXT
  if [ "$2" -eq 0 ]; then echo "PASS  $3"; else echo "FAIL  $3"; fi >> "$1"
}
nosecs() { sed -E 's/ seconds [0-9.]+//; s/ time=[0-9.]+//; s/ +\([0-9.]+s\)//g'; }
samesha() {  # samesha RECORDED_LIST NEW_LIST N: the N files of NEW_LIST all appear in RECORDED_LIST with the same sha256
  awk -v want="$3" 'NR == FNR { h[$2] = $1; next } { n++; if (h[$2] != $1) bad = 1 } END { exit (bad || n != want) }' "$1" "$2"
}

# ---------------------------------------------------------------------------------------------------------- build
R0=$W/results_build.txt; : > "$R0"
nice -n 10 make -s -C "$K" all NAUTY_PREFIX="$NAUTY_PREFIX" > "$W/build.log" 2>&1
[ -x production/c22_row ] && [ -x independent/klein_search ] && [ -x independent/codecheck ]; res "$R0" $? \
  "build: production/c22_row, independent/klein_search, independent/codecheck"
command -v dreadnaut > /dev/null; res "$R0" $? "dreadnaut (nauty) found on PATH or in \$NAUTY_PREFIX/bin"
python3 -I -c "import numpy, sympy" 2> /dev/null; res "$R0" $? "python3 with numpy and sympy"
if [ -s codes/external/36-d8.magma ]; then
  sh codes/fetch_36-d8.sh > "$W/fetch.log" 2>&1; res "$R0" $? \
    "conversion of codes/external/36-d8.magma reproduces codes/F36_all41.json and independent/data/codes36.json"
else
  echo "SKIP  conversion of 36-d8.magma (run codes/fetch_36-d8.sh first to fetch the file; not redistributed here)" >> "$R0"
fi

# ---------------------------------------------------------------------------------------------------------- lane A
# The program that produced the results of the paper (production/).
laneA() {
  local R=$W/results_A.txt WA=$W/production; : > "$R"; mkdir -p "$WA"
  # A1 automorphism groups and classes, recomputed (nauty); representatives may differ, invariants must not
  $PY production/src/aut41.py codes/F36_all41.json "$WA/aut41.json" > "$WA/aut41.log" 2>&1
  $PY - "$WA/aut41.json" production/data/aut41.json <<'EOF'
import json, sys
def inv(p):
    return [(a["index"], a["A8"], a["aut_order"], a["nauty_grpsize"], a["span_wmax"],
             sorted((c["class_size"], c["fixed_dim"], c["proj_min_dist"]) for c in a["fpf_involution_classes"]))
            for a in json.load(open(p))]
sys.exit(0 if inv(sys.argv[1]) == inv(sys.argv[2]) else 1)
EOF
  res "$R" $? "first program: automorphism groups of the 41 codes recomputed; orders and classes (size, r) as recorded in production/data/aut41.json (~30 s)"
  $PY production/src/aut41_check.py codes/F36_all41.json production/data/aut41.json > "$WA/aut41_check.log" 2>&1
  grep -q "mismatches: 0" "$WA/aut41_check.log" && grep -q "total 119 free 84" "$WA/aut41_check.log"; res "$R" $? \
    "first program: group orders and numbers of fixed-point-free involutions recounted with sympy; 119 classes, 84 with r = 9 (~40 s)"
  # A2 condition files, byte-identical to the recorded ones
  production/make_conditions.sh "$WA/cond" F1_c2 F9_c0 F4_c1 F21_c7 > "$WA/make_conditions.log" 2>&1
  (cd "$WA/cond" && shasum -a 256 preps_h0/* preps_nb/* preps_w0/*) > "$WA/cond.sha"
  samesha production/data/conditions_sha256.txt "$WA/cond.sha" 14
  res "$R" $? "first program: condition files of F1_c2, F9_c0, F4_c1, F21_c7 regenerated, 14 files byte-identical to the recorded ones (~2 min)"
  # A3 symmetric pass, class F1_c2 (r = 9), complete
  production/rerun_class.sh F1_c2 "$WA/cond/preps_h0/F1_c2.txt" "$WA/runs" > "$WA/F1_c2.summary" 2>&1
  diff <(sed 's/^.* F1_c2 natural/F1_c2 natural/' <(grep " F1_c2 natural" production/results/stratum_symmetric.log) | nosecs) \
       <(nosecs < "$WA/F1_c2.summary") > /dev/null
  res "$R" $? "first program: complete search of F1_c2 with symmetry; DONE line (assignments, valid 64512, searched 4032, orbit sum, tests, 0 solutions) as recorded (~20 s)"
  # A4 a class whose derived equations are inconsistent
  production/rerun_class.sh F4_c1 "$WA/cond/preps_nb/F4_c1.txt" "$WA/runs" > "$WA/F4_c1.summary" 2>&1
  grep -q "F4_c1 INFEASIBLE at the first stage (equations inconsistent)" "$WA/F4_c1.summary"; res "$R" $? \
    "first program: F4_c1 (r = 10) is empty by linear consequences alone, as recorded"
  # A5 the largest class F21_c7 (r = 10): the first 12 searched assignments of the recorded run
  grep '^JC' production/results/symmetric_runs/F21_c7.out | awk '{print "Y", $2}' > "$WA/F21_c7.ylist"
  production/rerun_class.sh F21_c7 "$WA/cond/preps_nb/F21_c7.txt" "$WA/runs21" "$WA/F21_c7.ylist" > "$WA/F21_c7.summary" 2>&1
  ok=0
  diff <(grep '^JC' production/results/symmetric_runs/F21_c7.out) <(grep '^JC' "$WA/runs21/F21_c7.out") > /dev/null || ok=1
  grep -q "level sizes: 12 assignments agree, 0 disagree" "$WA/F21_c7.summary" || ok=1
  for pat in "first stage 25 (natural part 8), below 29" "centraliser order 48; 96 affine maps" \
             "new unknowns per row of T': [3, 4, 4, 5, 5, 4, 3, 0, 1, 0]"; do
    grep -qF "$pat" production/results/logs_symmetric/F21_c7.log && grep -qF "$pat" "$WA/runs21/F21_c7.log" || ok=1
  done
  res "$R" $ok "first program: F21_c7, table, symmetry group (order 96) and row order as recorded; partial matrices per level of the first 12 searched assignments equal the recorded trace and the Python reference (~20 s)"
  # A6 conditions against the definition (one random form; the seed of the recorded run is not known)
  $PY production/src/direct_check.py "$WA/cond/preps_h0/F9_c0.txt" 1 1 > "$WA/direct_F9_c0.log" 2>&1
  diff <(head -1 production/results/direct_check/direct_F9_c0.log | sed 's/^[^:]*: //') <(head -1 "$WA/direct_F9_c0.log" | sed 's/^[^:]*: //') > /dev/null \
    && grep -q "all 1 points agree" "$WA/direct_F9_c0.log"
  res "$R" $? "first program: F9_c0, one random form, length-72 code built from C_36 and the form alone; all 20332 condition verdicts agree with the minimum weights computed directly (~70 s)"
  # A7 the q48 control
  production/rerun_q48.sh "$WA/q48" > "$WA/q48.log" 2>&1
  grep -q "q48 control: PASS" "$WA/q48.log" \
    && diff <(grep -v '^D \|^S1' production/data/q48/control_q48.txt) <(grep -v '^D \|^S1' "$WA/q48/preps/control_q48.txt") > /dev/null \
    && cmp -s production/data/q48/control_q48.txt.json "$WA/q48/preps/control_q48.txt.json" \
    && cmp -s production/data/q48/control_q48_truth.json "$WA/q48/preps/control_q48_truth.json"
  res "$R" $? "first program, q48 control: 192 forms without symmetry, 96 with it, images under the group = the 192, q48's form among them, all 192 codes doubly-even self-dual [48,24,12] (~2.5 min)"
}

# ---------------------------------------------------------------------------------------------------------- lane B
# The second, separately written program (independent/), run in a copy so that the recorded data stay untouched.
laneB() {
  local R=$W/results_B.txt WB=$W/independent; : > "$R"; mkdir -p "$WB/data"
  cp independent/*.py independent/klein_search independent/klein_search_v2 independent/codecheck "$WB/"
  cp independent/data/codes36.json "$WB/data/"; cp -R independent/data/orders "$WB/data/"
  cd "$WB" || exit 2
  local L=$K/independent/logs
  # B1 automorphism groups and the 119 classes
  $PY aut_classes.py data/codes36.json data/classes36.json > aut_classes.log 2>&1
  cmp -s data/classes36.json "$K/independent/data/classes36.json" && diff -q aut_classes.log "$L/aut_classes.log" > /dev/null
  res "$R" $? "second program: automorphism groups and the 119 classes recomputed from the 41 codes; data/classes36.json byte-identical (~15 s)"
  $PY dim_check.py data/classes36.json 36 > dim_check.log 2>&1
  diff -q dim_check.log "$L/dim_check.log" > /dev/null
  res "$R" $? "second program: dimensions 90/91/94, rank of (de) r or r-1 (9 classes), dim N = 17, affine dimension 64/65/66"
  # B2 q48 control
  $PY q48_control.py data/q48 > q48_control.log 2>&1
  ok=0
  for f in q48_V4_0.cls q48_V4_1.cls q48_classes.json; do cmp -s "data/q48/$f" "$K/independent/data/q48/$f" || ok=1; done
  : > q48_search.log
  for c in q48_V4_0 q48_V4_1; do
    for m in nosym sym; do
      a=; [ $m = nosym ] && a=-nosym
      echo "=== $c $m" >> q48_search.log
      nice -n 10 ./klein_search data/q48/$c.cls $a -sols data/q48/${c}_$m.sols >> q48_search.log 2>&1
      cmp -s data/q48/${c}_$m.sols "$K/independent/data/q48/${c}_$m.sols" || ok=1
    done
  done
  diff <(nosecs < q48_search.log) <(nosecs < "$L/q48_search.log") > /dev/null || ok=1
  $PY verify_q48.py data/q48 > verify_q48.log 2>&1; diff -q verify_q48.log "$L/verify_q48.log" > /dev/null || ok=1
  res "$R" $ok "second program, q48 control: class files as recorded; 192 forms without the orbits of Z and 96 with them (other class: 128 and 8); images under Z = the 192; q48's form among them; all codes [48,24,12] (~30 s)"
  # B3 class files and searches (r = 9, 10, 11 and two empty classes)
  $PY write_classes.py data/classes36.json data/cls 1:2 26:2 22:2 34:4 40:0 4:7 > write_default.log 2>&1
  $PY write_classes.py data/classes36.json data/cls_ord 1:2 26:2 22:2 34:4 --order data/orders/orders.json > write_ordered.log 2>&1
  (cd data && shasum -a 256 cls/* cls_ord/*) > cls.sha
  samesha "$K/independent/data/class_files_sha256.txt" cls.sha 20
  res "$R" $? "second program: class files of c01_k2, c26_k2, c22_k2, c34_k4, c40_k0, c04_k7 regenerated, 20 files byte-identical to the recorded ones"
  ok=0
  for t in c01_k2 c26_k2 c22_k2 c34_k4 c40_k0 c04_k7; do
    g=data/cls/$t.cls; [ -f data/cls_ord/$t.cls ] && g=data/cls_ord/$t.cls
    nice -n 10 ./klein_search $g > search_$t.log 2>&1
    diff <(nosecs < search_$t.log) <(nosecs < "$L/search_$t.log") > /dev/null || ok=1
  done
  for t in c01_k2 c22_k2 c34_k4; do
    nice -n 10 ./klein_search data/cls_ord/$t.cls -nosym > search_${t}_nosym.log 2>&1
    diff <(nosecs < search_${t}_nosym.log) <(nosecs < "$L/search_${t}_nosym.log") > /dev/null || ok=1
  done
  res "$R" $ok "second program: searches of these 6 classes with the orbits of Z (and of 3 without), output identical to the recorded logs: no solution, first-stage counts, nodes per level, tests (~20 s)"
  # B4 conditions against the minimum weights (first form of three of the recorded tests)
  ok=0
  for spec in cls_ord:c01_k2:101 cls_ord:c22_k2:107 cls_ord:c34_k4:108; do
    IFS=: read -r d t s <<< "$spec"
    $PY verify_conditions.py data/$d $t 1 $s --all14 > cond_$t.log 2>&1
    diff <(grep "^$t form 0" cond_$t.log) <(grep "^$t form 0" "$L/condition_tests.log") > /dev/null || ok=1
    grep -q "all agree with the direct minimum weight" cond_$t.log || ok=1
  done
  res "$R" $ok "second program: condition verdicts agree with the minimum weights computed from the codes (3 classes, 1 form each, same forms as recorded) (~15 s)"
  # B5 planted form, r = 11
  $PY planted_test.py c22_k2 8 --fs 2 --noalt --timeout 600 > planted_c22_k2.log 2>&1
  diff <(grep -v "default file" planted_c22_k2.log) <(sed -n '/^c22_k2 seed 8/,/PLANTED c22_k2/p' "$L/planted_tests_part2.log" | grep -v "default file") > /dev/null \
    && grep -q "PLANTED c22_k2 seed 8: PASS" planted_c22_k2.log
  res "$R" $? "second program: planted form in c22_k2 found (fast and naive search agree level by level; solutions checked directly), as recorded (~3 min)"
  if [ $MORE = 1 ]; then
    # B6 (optional) the complete search over all 119 classes with the orbits of Z
    $PY write_classes.py data/classes36.json data/cls > write_all.log 2>&1
    tags=$(ls data/orders/*.ord | xargs -n1 basename | sed 's/\.ord$//' | sed -E 's/^c0?([0-9]+)_k([0-9]+)$/\1:\2/')
    $PY write_classes.py data/classes36.json data/cls_ord $tags --order data/orders/orders.json > write_all_ord.log 2>&1
    (cd data && shasum -a 256 cls/* cls_ord/*) > cls_all.sha
    samesha "$K/independent/data/class_files_sha256.txt" cls_all.sha 376
    res "$R" $? "second program (--more): all 376 class files regenerated byte-identically"
    : > search_all.log
    for f in data/cls/c*_k*.cls; do
      t=$(basename "$f" .cls); g=$f; [ -f data/cls_ord/$t.cls ] && g=data/cls_ord/$t.cls
      nice -n 10 ./klein_search "$g" > s_$t.log 2>&1
      echo "$t $(grep -E '^stage1' s_$t.log | sed 's/stage1: //') | $(grep RESULT s_$t.log)" >> search_all.log
    done
    diff <(nosecs < search_all.log) <(grep -v '^total' "$L/search_all.log" | nosecs) > /dev/null
    res "$R" $? "second program (--more): complete search of the 119 classes with the orbits of Z, identical to logs/search_all.log (no solution)"
  fi
}

echo "run_quick_checks: running (about 8 minutes); the PASS and FAIL lines are printed together at the end" >&2
laneA > "$W/laneA.log" 2>&1 &
PA=$!
laneB > "$W/laneB.log" 2>&1 &
PB=$!
wait $PA $PB

cat "$R0" "$W/results_A.txt" "$W/results_B.txt"
NF=$(cat "$R0" "$W/results_A.txt" "$W/results_B.txt" | grep -c '^FAIL')
NP=$(cat "$R0" "$W/results_A.txt" "$W/results_B.txt" | grep -c '^PASS')
echo "run_quick_checks: $NP passed, $NF failed, wall time $(( $(date +%s) - T0 )) s (work files in work/quick/)"
[ "$NF" -eq 0 ]
