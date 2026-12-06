#!/usr/bin/env bash
# Quick checks for Section 3 of the paper (automorphisms of order 5).
# Builds the three programs and reruns small parts of the computation; every result is compared automatically with
# the expected value or with the recorded output in data/.  Prints PASS or FAIL per check and exits nonzero on any
# FAIL.  Uses at most two processes at a time, all under `nice -n 10`.  About 5 minutes on an Apple M5 Pro.
# Temporary files go to $WORK (default: _quick_work in this directory), which is removed at the end unless KEEP=1.
set -u
cd "$(dirname "$0")"
ROOT=$(pwd)
WORK=${WORK:-_quick_work}
rm -rf "$WORK" && mkdir -p "$WORK"
PY="nice -n 10 env OMP_NUM_THREADS=1 python3 -I -B"
ENG="nice -n 10 bin/c5_chain_engine"
IND="nice -n 10 bin/c5_independent_check"
DCANON="nice -n 10 bin/dcanon"
CMP="$PY scripts/tools/quick_compare.py"
fails=0
pass() { echo "PASS  $1"; }
fail() { echo "FAIL  $1"; fails=$((fails + 1)); }
check() { if "$@"; then :; else fails=$((fails + 1)); fi; }   # for quick_compare.py, which prints its own line
t_start=$(date +%s)

echo "== build"
if nice -n 10 make -s >"$WORK/build.log" 2>&1 && [ -x bin/c5_chain_engine ] && [ -x bin/c5_independent_check ] \
   && [ -x bin/dcanon ]; then pass "build (make)"; else fail "build (make), see $WORK/build.log"; cat "$WORK/build.log"; exit 1; fi

# the longest check runs in the background as the second process
$ENG extend data/levels/level1.bin "$WORK/level2.bin" >"$WORK/level2.log" 2>&1 &
bg_pid=$!

echo "== finite checks (Proposition 3.1, Lemma 3.7, Lemmas 3.9 and 3.11)"
$PY scripts/finite_checks/forced_enum.py >"$WORK/forced_enum.out" 2>&1
check $CMP forced-enum "$WORK/forced_enum.out"
$PY scripts/finite_checks/de12.py >"$WORK/de12.out" 2>&1
check $CMP de12 "$WORK/de12.out"
if $PY scripts/finite_checks/field_and_dual_checks.py >"$WORK/field.out" 2>&1 \
   && grep -q "field and dual-word checks: all passed" "$WORK/field.out"; then
  pass "Lemmas 3.9 and 3.11: exhaustive checks over F16 (weights of lifts, trace form, rotation, norms, dual words)"
else fail "Lemmas 3.9 and 3.11: field_and_dual_checks.py"; fi

echo "== enumeration program: self test and levels 1-3"
if $ENG selftest >"$WORK/selftest.out" 2>&1 && grep -q "canonical form: 150/150 invariance tests passed" "$WORK/selftest.out" \
   && grep -q "inequalities vs enumerator: 300 pairs, 0 mismatches" "$WORK/selftest.out"; then
  pass "engine selftest: canonical form invariant under 150 random equivalences; (N4) agrees with full enumerators on 300 pairs"
else fail "engine selftest"; fi
$ENG level1 "$WORK/level1.bin" >"$WORK/level1.log" 2>&1
if cmp -s "$WORK/level1.bin" data/levels/level1.bin; then pass "level 1: 7 classes, byte-identical to data/levels/level1.bin"
else fail "level 1 differs from data/levels/level1.bin"; fi
$ENG mass data/levels/level1.bin "$WORK/mass_level1.txt" >/dev/null 2>&1
$ENG mass data/levels/level2_ord.bin "$WORK/mass_level2.txt" >/dev/null 2>&1
if cmp -s "$WORK/mass_level1.txt" data/mass/mass_level1.txt && cmp -s "$WORK/mass_level2.txt" data/mass/mass_level2.txt; then
  pass "stabiliser orders of the 7 + 934 classes of levels 1-2: identical to data/mass/mass_level{1,2}.txt"
else fail "stabiliser orders of levels 1-2 differ from the recorded files"; fi
xz -dc data/levels/level3.bin.xz >"$WORK/level3.bin"
$ENG mass "$WORK/level3.bin" "$WORK/mass_level3_slice.txt" 7/100 >/dev/null 2>&1
check $CMP lines-in "$WORK/mass_level3_slice.txt" data/mass/mass_level3.txt.xz

echo "== separate program: labelled border counts (second count of Table 1)"
$PY scripts/tools/select_classes.py data/levels/level1.bin "$WORK/l1" --all >/dev/null
$IND children 8 99 0 "$WORK/l1.txt" >"$WORK/children_l1.txt" 2>&1
check $CMP same-lines "$WORK/children_l1.txt" data/mass/children_l1.txt
$PY scripts/tools/select_classes.py data/levels/level2_ord.bin "$WORK/l2" 0 1 2 500 >/dev/null
$IND children 9 99 1 "$WORK/l2.txt" >"$WORK/children_l2_part.txt" 2>&1
check $CMP lines-in "$WORK/children_l2_part.txt" data/mass/children_l2.txt

echo "== enumeration program: level 2 -> 3 on two classes"
for c in 0 500; do
  $PY scripts/tools/select_classes.py data/levels/level2_ord.bin "$WORK/l2c$c" $c >/dev/null
  $ENG extend "$WORK/l2c$c.bin" "$WORK/l3c$c.bin" >"$WORK/l3c$c.log" 2>/dev/null
  check $CMP extend-check "$WORK/l3c$c.log" "$WORK/l3c$c.bin" "$WORK/level3.bin" data/mass/children_l2.txt $c
done

echo "== last level on the four classes of Table 2"
$PY scripts/tools/select_classes.py "$WORK/level3.bin" "$WORK/t2" 252426 993860 1357193 601817 >/dev/null
for k in 0 1 2 3; do
  $ENG final "$WORK/t2.bin" "$WORK/t2_red_$k.jsonl" $k/4 >"$WORK/t2_red_$k.log" 2>/dev/null
  $ENG final "$WORK/t2.bin" "$WORK/t2_nored_$k.jsonl" $k/4 --no-orderly --no-rot >"$WORK/t2_nored_$k.log" 2>/dev/null
done
$IND level4 "$WORK/t2.txt" "$WORK/t2_ind_pairs.txt" >"$WORK/t2_ind.log" 2>&1
awk '{printf "%s", $1; for (i = NF - 20; i <= NF; i++) printf " %s", $i; printf "\n"}' "$WORK/t2_ind_pairs.txt" >"$WORK/t2_ind.gens"
$DCANON "$WORK/t2_ind.gens" "$WORK/t2_ind.keys" >/dev/null 2>&1
check $CMP last-level "$WORK" data
$PY scripts/tools/select_classes.py "$WORK/level3.bin" "$WORK/old" 1043838 83843 >/dev/null
$ENG final "$WORK/old.bin" "$WORK/old_norot.jsonl" --no-rot >"$WORK/old_norot.log" 2>/dev/null
check $CMP old-shards "$WORK" data

echo "== Table 2: graph invariants and automorphism groups"
$PY -c 'import json,sys
for l in open(sys.argv[1]):
    g = json.loads(l)
    print(json.dumps({"class": g["class"], "forced": True, "L": g["L"], "F": g["F"], "plane": g["plane"], "Q": g["Q"]}, separators=(",", ":")))' \
  data/graph_checks/table2_pairs.jsonl >"$WORK/t2_pairs.jsonl"
$ENG gates "$WORK/t2_pairs.jsonl" "$WORK/t2_gates.jsonl" >/dev/null 2>&1
$ENG dgens "$WORK/t2_pairs.jsonl" "$WORK/t2_dcanon.gens" >/dev/null 2>&1
$DCANON "$WORK/t2_dcanon.gens" "$WORK/t2_dcanon.keys" >/dev/null 2>&1
check $CMP table2 "$WORK" data
if command -v dreadnaut >/dev/null && $PY -c "import numpy" 2>/dev/null; then
  $PY scripts/python_recheck/c5_hits_analyse.py data/graph_checks/table2_pairs.jsonl "$WORK/t2_python.json" >"$WORK/t2_python.log" 2>&1
  check $CMP json-equal "$WORK/t2_python.json" data/graph_checks/python_recheck_table2.json
else fail "Python recheck of Table 2 needs dreadnaut (nauty) on PATH and numpy"; fi

echo "== level 1 -> 2 (background job)"
wait $bg_pid
if cmp -s "$WORK/level2.bin" data/levels/level2_ord.bin; then
  pass "level 2: 934 classes, byte-identical to data/levels/level2_ord.bin"
else fail "level 2 differs from data/levels/level2_ord.bin"; fi

echo "== Table 1 from the recorded files (original script mass_check.py)"
mkdir -p "$WORK/mass" && cp data/mass/mass_level1.txt data/mass/mass_level2.txt data/mass/children_l1.txt \
  data/mass/children_l2.txt "$WORK/mass/" && xz -dc data/mass/mass_level3.txt.xz >"$WORK/mass/mass_level3.txt"
(cd "$WORK/mass" && nice -n 10 python3 -I -B "$ROOT/scripts/analysis/mass_check.py" children_l2.txt) >"$WORK/mass_check.out" 2>&1
if [ "$(grep -c ' OK' "$WORK/mass_check.out")" = 3 ] \
   && grep -q "level 1: classes 7  mass 68109375" "$WORK/mass_check.out" \
   && grep -q "level 2: classes 934  mass(last column nonzero) 259372968750000 " "$WORK/mass_check.out" \
   && grep -q "level 3: classes 2003738  mass 55166577037031250000 " "$WORK/mass_check.out"; then
  pass "Table 1: 7 / 934 / 2,003,738 classes; 68,109,375 / 259,372,968,750,000 / 55,166,577,037,031,250,000 labelled codes, both counts equal"
else fail "Table 1 (mass_check.py)"; cat "$WORK/mass_check.out"; fi

echo "== done in $(( $(date +%s) - t_start )) s"
[ "${KEEP:-0}" = 1 ] || rm -rf "$WORK"
if [ $fails -eq 0 ]; then echo "ALL QUICK CHECKS PASSED"; else echo "$fails QUICK CHECK(S) FAILED"; fi
[ $fails -eq 0 ]
