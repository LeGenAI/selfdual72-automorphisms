# Order 5: programs and data for Section 3

This directory supports the computations of Section 3 of the paper ("Automorphisms of order 5"), which proves
Theorem 3.18: no doubly-even self-dual [72,36,16] code has an automorphism of order 5. Statement numbers below are
those of the arXiv version (main.tex).

The proof reduces the question to a finite list. For an automorphism σ of order 5, the residual code at a fixed
codeword of weight 16 (a binary [56,21,16] code) is a sum of a fixed part, given by an *arrangement* (J,Π), and the
binary image of a 4-dimensional Hermitian self-orthogonal *code over F16* of length 11 (Theorem 3.12). The
enumeration lists all pairs (code over F16, arrangement) that satisfy (N1)–(N5) up to equivalence, maps them to the
607,604 inequivalent residual codes, and shows that none of their graphs Γ contains the triangular graph T(16)
required by (N6).

Contents:

```
Makefile                     builds bin/c5_chain_engine, bin/c5_independent_check, bin/dcanon
run_quick_checks.sh          quick checks (about 5 minutes)
verify_outputs.py            recomputes every total of Section 3 from data/ and checks all sha256 (about 20 seconds)
SHA256SUMS                   sha256 of every file in data/
LARGE_DATA.md                two census files above the size limit of this repository
src/                         the three C++ programs (sources only)
scripts/finite_checks/       Proposition 3.1, Lemma 3.7, Lemmas 3.9 and 3.11
scripts/python_recheck/      independent Python computation of the graph invariants
scripts/analysis/            the scripts that combined and compared the outputs
scripts/runs/                the run scripts of the first run and of the full second run of the last level
scripts/tools/               helpers of the quick checks (select classes from a class file, compare outputs)
data/levels/                 the class lists of levels 1-3
data/mass/                   stabiliser orders and border counts (Table 1)
data/first_run/              the last level: hit list, graph invariants, logs, shard table
data/census/                 the 607,604 residual codes
data/full_rerun/             the second run of the last level without reductions
data/samples/                the separate program on the two samples (144 and 2000 classes)
data/graph_checks/           Table 2 pairs, Python recheck results
```

## 1. Statements, programs and data

All program names are relative to this directory. "Quick check" refers to `run_quick_checks.sh`, "verify" to
`verify_outputs.py`.

| Statement (main.tex) | Program | Input | Recorded output | Checked by |
|---|---|---|---|---|
| Proposition 3.1: weight enumerator of the residual code; B2 = B4 = B6 = 0, B8, B10, B12, B14 of its dual; determinant 2^36. Also the number 249849 ≡ 4 (mod 5) of codewords of weight 16 of the [72,36,16] code, used in Lemma 3.6 | `scripts/finite_checks/forced_enum.py` | none | printed (expected values in §3) | quick check |
| Lemma 3.7: the two doubly-even self-orthogonal [12,5] codes containing the all-one word, 25245 = 14850 + 10395, no [12,6] code | `scripts/finite_checks/de12.py` | none | printed | quick check |
| Lemma 3.9 (weights, trace form, rotation) and the finite facts behind Lemma 3.11 (dual words of ν ≤ 3) | `scripts/finite_checks/field_and_dual_checks.py` | none | printed ("all passed") | quick check |
| Section 3.5, levels 1–3: 7, 934 and 2,003,738 classes (orderly test, nauty canonical forms) | `src/c5_chain_engine.cpp`, modes `level1`, `extend`, `merge` | — | `data/levels/level1.bin`, `level2_ord.bin`, `level3.bin.xz` | quick check (levels 1, 2 rebuilt byte for byte; two level-2 classes extended into level 3); verify |
| Section 3.5, last-level table (6,540,200,832 / 4,313,290,671 / 382,290,654 / 298,179,393 / 1,487,145 / 610,782) | `c5_chain_engine final` in 400 shards | `level3.bin` | `data/first_run/logs.tar.xz` (one summary per shard), `hits.jsonl.xz` (the forced pairs) | verify; quick check reruns the 4 classes of Table 2 |
| Section 3.5, (N6) of Theorem 3.12 and Proposition 3.3: the set G, the number of edges and the clique number of the graph Γ for every forced pair; B10 = 34496 as a check | `c5_chain_engine gates` | the hit lists | `data/first_run/gates.jsonl.xz`, gate logs in `logs.tar.xz` | verify |
| Section 3.6, Table 1 and the certification paragraph: stabiliser orders, labelled counts in two ways | `c5_chain_engine mass`; separate program `src/c5_independent_check.cpp children`; `scripts/analysis/mass_check.py` | the level files | `data/mass/` | quick check (levels 1–2 recomputed, a 1% slice of level 3, the separate program on all of level 1 and four level-2 classes, mass_check.py on the recorded files); verify |
| Section 3.6, second run of the last level without orderly test and rotation reduction: 32,701,004,160 vectors, admissible = 5 × first run, 33,528,085 forced pairs, same codes, every first-run pair found | `c5_chain_engine final --no-orderly --no-rot`, `dgens`, `src/dcanon.cpp`, `scripts/runs/full_rerun/` | `level3.bin`, the census keys, the first-run hits | `data/full_rerun/` (4000 shard summaries, aggregate, start/end log) | verify |
| Section 3.6, the separate program on two samples (144 classes, then 2000 classes) | `c5_independent_check level4`; `c5_chain_engine final --no-orderly --no-rot`; `dcanon` | `data/samples/sample*_classes.json` | `data/samples/` | verify; quick check reruns both programs on the 4 classes of Table 2 |
| Section 3.6, canonical forms of the residual codes (graph on the 56 coordinates and the 5082 words of weight 16) | `c5_chain_engine dgens` + `dcanon`; `scripts/analysis/census.py` | `hits.jsonl.xz` | `data/census/codes.tsv.xz`, `hit_code_index.txt.xz`, `census_extremes.json`; full key lists in LARGE_DATA.md | verify; quick check (the 4 codes of Table 2) |
| Section 3.6, last paragraph: \|G\|, edges and clique number recomputed independently for 428 forced pairs, with the weight enumerator, double evenness and σ-invariance | `scripts/python_recheck/c5_hits_analyse.py` (+ `frame_bfs.py`, dreadnaut) | the 428 pairs | `data/graph_checks/python_recheck_{0,1,2}.json` | verify; quick check reruns it on Table 2 |
| Section 3.7: 607,604 inequivalent codes; \|Aut\| = 5 except one code with \|Aut\| = 55 | `dcanon` | as above | `data/census/codes.tsv.xz` | verify |
| Section 3.7: \|G\| ≤ 120 for every forced pair; at most 90 edges except one graph with 495 edges and clique number 10; no 15-clique | `gates` (first run, and again on 6 December 2026 for the pairs of the 12 shards whose first-run records have no clique number); Python recheck for three 60-edge codes | as above | `gates.jsonl.xz`, `gates_old_shards_recomputed.jsonl.xz`, `codes.tsv.xz`, `data/graph_checks/clique_recheck_*` | verify |
| Table 2 | `gates`, `dgens`, `dcanon`, Python recheck | `data/graph_checks/table2_pairs.jsonl` | `codes.tsv.xz`, `python_recheck_table2.json` | quick check; verify |
| Section 3.7: the exceptional code with \|Aut\| = 55 is unique | `dcanon` | as above | the `aut` column of `codes.tsv.xz` | verify. That this group is the Frobenius group (not cyclic) is proved in the text, not computed. |

## 2. Requirements and build

- A C++17 compiler (tested with Apple clang 21, `clang++ -O3`).
- nauty (tested with 2.9.3): headers in `$NAUTY_PREFIX/include/nauty`, static library `$NAUTY_PREFIX/lib/libnauty.a`.
  `NAUTY_PREFIX` defaults to `/opt/homebrew` (Homebrew on Apple silicon); override it with `make NAUTY_PREFIX=...`.
- Python 3 (tested with 3.12). `verify_outputs.py` and the helper scripts use only the standard library.
  `forced_enum.py` needs sympy (tested 1.14); the Python recheck needs numpy (tested 1.26) and the program
  `dreadnaut` of nauty on the PATH.
- `xz`.

```sh
make            # builds bin/c5_chain_engine, bin/c5_independent_check, bin/dcanon
```

## 3. Quick checks

```sh
./run_quick_checks.sh
```

The script builds the programs, runs the checks below with at most two processes at a time under `nice -n 10`, and
compares every result automatically with the expected value or with the recorded file. It prints PASS or FAIL per
check and exits with a nonzero status if any check fails. Temporary files go to `_quick_work/` (removed at the end;
`KEEP=1` keeps them). Total time on an Apple M5 Pro: about 5 minutes (308 s in the recorded run below).

| Check | What is compared | Time |
|---|---|---|
| Proposition 3.1 | 249849 codewords of weight 16 in the [72,36,16] code; the four numbers 5082, 91168, 507045, 890560; determinant 68719476736 = 2^36; B8..B14 and B2 = B4 = B6 = 0 | 1 s |
| Lemma 3.7 | 25245 labelled codes, 14850 of type e8 ⊕ d4 (point counts 7 and 1) and 10395 of type d12 (count 5); no dimension 6 | 70 s |
| Lemmas 3.9, 3.11 | exhaustive checks over F16 pass | 1 s |
| engine self test | canonical form invariant under 150 random equivalences; inequalities (N4) agree with full enumerators on 300 pairs | 1 s |
| level 1 | rebuilt list is byte-identical to `level1.bin` | 1 s |
| level 2 | `extend` of level 1 is byte-identical to `level2_ord.bin` (runs in the background) | 170 s |
| stabilisers, levels 1–2 | `mass` output identical to `mass_level1.txt`, `mass_level2.txt` | 1 s |
| stabilisers, level 3 | `mass` on 20,038 classes (shard 7/100) equals the recorded lines of `mass_level3.txt.xz` | 20 s |
| separate program, level 1 | border counts of the 7 classes identical to `children_l1.txt` | 25 s |
| separate program, level 2 | border counts of level-2 classes 0, 1, 2, 500 equal `children_l2.txt` | 12 s |
| level 2 → 3 | `extend` on level-2 classes 0 and 500: the engine's admissible count equals the separate program's; all 927 classes that pass the orderly test are in `level3.bin` | 20 s |
| last level, Table 2 classes | for the classes 252426, 993860, 1357193, 601817: with both reductions the engine finds exactly the 10 forced pairs stored by the first run; without the rotation reduction the admissible count is 5 times larger, class by class; without reductions the counts equal the recorded sample run; the separate program gives the same counts and the same 100 forced pairs as recorded, they contain the 10 first-run pairs, and their canonical forms equal the recorded ones and give 20 codes, all in the census | 110 s |
| old shards | on classes 1043838 and 83843 (from two of the 22 shards run without the rotation reduction), `final --no-rot` gives exactly the 160 stored hit lines | 5 s |
| Table 2 | `gates` reproduces the recorded \|G\|, edges and clique numbers; `dcanon` maps the four pairs to census codes with the rows of Table 2 | 1 s |
| Table 2, Python | the independent Python recheck reproduces `python_recheck_table2.json` | 11 s |
| Table 1 | `mass_check.py` on the recorded files: 68,109,375 / 259,372,968,750,000 / 55,166,577,037,031,250,000 labelled codes, both ways | 30 s |

Recorded output (Apple M5 Pro):

```
== build
PASS  build (make)
== finite checks (Proposition 3.1, Lemma 3.7, Lemmas 3.9 and 3.11)
PASS  Proposition 3.1: A16(C)=249849 (= 4 mod 5); W of the residual code 5082/91168/507045/890560; determinant 2^36; dual B8..B14 = 1155/34496/539280/5480640, B2=B4=B6=0
PASS  Lemma 3.7: 25245 labelled codes = 14850 (e8+d4: counts 7 and 1) + 10395 (d12: count 5); no doubly-even self-orthogonal [12,6] code
PASS  Lemmas 3.9 and 3.11: exhaustive checks over F16 (weights of lifts, trace form, rotation, norms, dual words)
== enumeration program: self test and levels 1-3
PASS  engine selftest: canonical form invariant under 150 random equivalences; (N4) agrees with full enumerators on 300 pairs
PASS  level 1: 7 classes, byte-identical to data/levels/level1.bin
PASS  stabiliser orders of the 7 + 934 classes of levels 1-2: identical to data/mass/mass_level{1,2}.txt
PASS  mass_level3_slice.txt: 20038 lines, all equal to the recorded lines of mass_level3.txt.xz (0 differ)
== separate program: labelled border counts (second count of Table 1)
PASS  children_l1.txt: 7 lines, identical to children_l1.txt
PASS  children_l2_part.txt: 4 lines, all equal to the recorded lines of children_l2.txt (0 differ)
== enumeration program: level 2 -> 3 on two classes
PASS  level-2 class 0: engine finds 213990 admissible zero-column-free borders (separate program: 213990); 0 classes pass the orderly test, 0 of them are in the level-3 list
PASS  level-2 class 500: engine finds 212880 admissible zero-column-free borders (separate program: 212880); 927 classes pass the orderly test, 927 of them are in the level-3 list
== last level on the four classes of Table 2
PASS  last level on the 4 classes of Table 2: with both reductions the engine finds the 10 forced pairs that the first run stored for the four classes of Table 2 (identical); admissible vectors without the rotation reduction = 5 x with it, class by class; counts without reductions equal the recorded sample run of the engine; the separate program gives the same counts, equal to its recorded run; its 100 forced pairs equal its recorded pairs; every first-run pair of these classes is among them (10 of 10); their canonical forms equal the recorded ones and give 20 codes, all in the census of 607,604 codes
PASS  old shards: `final --no-rot` on classes [1043838, 83843] gives exactly the 160 stored hit lines (all 5 rotations of each forced pair)
== Table 2: graph invariants and automorphism groups
PASS  Table 2: gates on the 4 pairs reproduce the recorded (|G|, edges, clique number); dcanon maps them to 4 census codes with |Aut| 5, 5, 5, 55; rows (120,30,3,5) (120,45,3,5) (120,15,3,5) (115,495,10,55)
PASS  t2_python.json equals the recorded python_recheck_table2.json
== level 1 -> 2 (background job)
PASS  level 2: 934 classes, byte-identical to data/levels/level2_ord.bin
== Table 1 from the recorded files (original script mass_check.py)
PASS  Table 1: 7 / 934 / 2,003,738 classes; 68,109,375 / 259,372,968,750,000 / 55,166,577,037,031,250,000 labelled codes, both counts equal
== done in 308 s
ALL QUICK CHECKS PASSED
```

## 4. The full runs

All runs used the programs in `src/` built with `clang++ -O3` and nauty 2.9.3.

**Levels 1–3.**
```sh
bin/c5_chain_engine level1 level1.bin
bin/c5_chain_engine extend level1.bin level2_ord.bin                    # about 3 minutes
scripts/runs/run_queue.sh bin/c5_chain_engine extend level2_ord.bin ext N 0 N-1 P    # level 3 in N shards
bin/c5_chain_engine merge level3.bin ext/extend_*.bin
bin/c5_chain_engine mass levelJ.bin mass_levelJ.txt [i/N]               # stabiliser orders (level 3 in 4 shards)
bin/c5_independent_check children 8 99 0 level1.txt > children_l1.txt  # separate program, level 1 -> 2
bin/c5_independent_check children 9 99 1 level2.txt > children_l2.txt  # level 2 -> 3, zero-column-free borders
python3 scripts/analysis/mass_check.py children_l2.txt                  # Table 1
```
The text files `levelJ.txt` ("index row0 row1 ...") are written by `scripts/analysis/export_levels.py` or
`scripts/tools/select_classes.py --all`. The logs of the level-3 extension were not kept (see §7).

**First run of the last level (2026-10-27).** The 2,003,738 level-3 classes were split into 400 shards by class index
modulo 400, and each shard was run as
```sh
bin/c5_chain_engine final level3.bin final_i.jsonl i/400
bin/c5_chain_engine gates final_i.jsonl gates_i.jsonl [--mu5]
```
through `scripts/runs/run_queue.sh` (or `run_shards.sh`) and `scripts/runs/gates_loop.sh`. Hardware
(`data/first_run/shard_machines.tsv` gives the machine, the engine version and the time of every shard):

| label | hardware | processes | shards | process-hours |
|---|---|---:|---:|---:|
| mac_a | Apple M5 Pro (15 cores) | 13 | 166 | 72.7 |
| mac_b | Apple M4 Max | 9 | 146 | 44.3 |
| vm_1, vm_2, vm_3 | cloud Linux virtual machines, 8 vCPUs each | 8 each | 32, 24, 32 | 73.0 |

In total about 190 process-hours and about 7 hours of wall time. The 22 shards 0–12 and 236–244 were run by an
earlier build of the engine without the rotation reduction (it keeps all 5 rotations of each vector, so their
counts are 5 times larger and are divided by 5 in the totals; the source in `src/` reproduces this behaviour with
`--no-rot`, checked on two classes in the quick checks). Twelve of these shards (0, 1, 4, 236–244) were processed by an earlier build of `gates` that did not
report the clique number and did not skip rotation duplicates; the other ten used `--mu5`, which processes one
pair per rotation orbit. On 6 December 2026 the hit lines of these twelve shards were run again with the `gates` of
`src/` (`bin/c5_chain_engine gates HITS OUT --mu5`, 24 minutes on one core of an Apple M5 Pro): 18,120 pairs, 72,480
rotation duplicates skipped. The source used for the first run differs from `src/c5_chain_engine.cpp` only by additions
(the modes `mass` and `dgens`, and an optional argument of the canonical-form routine); the difference is in
`src/c5_chain_engine.campaign_snapshot.diff`.

The shard outputs were combined with `scripts/analysis/aggregate_c5.py` (which checks that every shard has exactly
one summary and one gate run) and are stored here concatenated in shard order: `hits.jsonl.xz` (all hit lines,
742,914 = 610,782 forced pairs plus 4 × 33,033 extra rotations from the 22 old shards) and `gates.jsonl.xz`
(683,262 gate records). Where a shard had been run twice, the run whose summary the aggregation used is the one
stored.

**Canonical forms of the residual codes.** `c5_chain_engine dgens` writes the 21 generators of each residual code,
`dcanon` its canonical form and |Aut|; the hit list was processed in four parts (see LARGE_DATA.md for the exact
commands), and `scripts/analysis/census.py` collected the 607,604 keys and checked the graph invariants per code.

**Second run of the last level (2026-11-10 to 2026-11-16).** On the Apple M4 Max with 9 processes,
`scripts/runs/full_rerun/c5v_run.sh 9`, which runs `c5v_shard.sh i` for i = 0, ..., 3999:
```sh
c5eng final level3.bin out/i.jsonl i/4000 --no-orderly --no-rot
c5eng dgens out/i.jsonl out/i.gens
dcanon out/i.gens out/i.keys
python3 c5v_check.py i 4000      # compares with the census keys and with the first-run hits of the shard
```
(`c5eng` is `bin/c5_chain_engine`; `c5v_prep.py` splits the first-run hits by class modulo 4000 first.) Start
2026-11-10 23:51, end 2026-11-16 14:45 (`data/full_rerun/master.log`), about 5 days 15 hours of wall time, about 1200
core-hours. `c5v_aggregate.py` combined the 4000 summaries into `data/full_rerun/aggregate.txt`.

**The separate program on the samples.** The sample classes were extracted from `level3.bin` in the order of
`data/samples/sample*_classes.json` (as `scripts/tools/select_classes.py` does), and run as
```sh
bin/c5_chain_engine final sample.bin out_i.jsonl i/144 --no-orderly --no-rot    # i = 0..143 (2000 for the second sample)
bin/c5_independent_check level4 sample.txt pairs.txt > log.txt
bin/dcanon gens.txt dcanon.txt     # gens.txt: the class index and the last 21 columns of each line of pairs.txt
```
and compared with `scripts/analysis/compare_stages.py` (counts per class) and `scripts/analysis/compare_l4.py`
(pairs and codes).

**The Python recheck.** `scripts/python_recheck/c5_hits_analyse.py PAIRS.jsonl OUT.json` on the 428 pairs (three
files of about 143 pairs), and on the 15 hit lines of the three codes with 60 edges and no recorded clique number
(`clique_recheck_*`). It needs about 4 seconds per pair.

## 5. Outputs, and how the totals are recomputed

| File | Contents |
|---|---|
| `data/levels/level1.bin`, `level2_ord.bin`, `level3.bin.xz` | Class files: 16-byte header (`C5CHAIN1`, record count), then 56-byte records: length n, dimension j, 6 bytes padding, 4 rows of 64 bits (coordinate i of F16 in bits 4i..4i+3, F16 = F2[x]/(x^4+x^3+x^2+x+1)), 128-bit canonical key |
| `data/mass/mass_levelJ.txt` | per class: index, n, j, order of the nauty group, Frobenius factor, number of nonzero columns, key check (1 = ok) |
| `data/mass/children_lJ.txt` | per class of level J: number of admissible borders, counted by the separate program |
| `data/first_run/hits.jsonl.xz` | one line per forced pair: level-3 class, the 4 rows of the code over F16 (11 coordinates, hex), arrangement (`F` = the 7 cycles of e8 as a bit mask, `plane` = index of the Fano plane, `Q` = the 4 cycles of d4) |
| `data/first_run/gates.jsonl.xz` | the same pair with `G14` = \|G\|, `edges`, `omega` = clique number, `B10_ok` |
| `data/first_run/gates_old_shards_recomputed.jsonl.xz`, `.log` | the pairs of the shards 0, 1, 4, 236–244, one per rotation class, run again with the `gates` of `src/` (with `omega`); last line of its log |
| `data/first_run/logs.tar.xz` | the logs `final_i.log`, `gates_i.log` of the 400 shards |
| `data/first_run/shard_machines.tsv` | shard, machine label, rotation reduction yes/no, classes, seconds |
| `data/census/codes.tsv.xz` | one line per residual code, in the sorted order of the canonical keys: index, first 16 hex digits of the sha256 of the key, \|Aut\|, number of hit lines, a representative pair, \|G\|, edges, clique number (`-` if not recorded) |
| `data/census/hit_code_index.txt.xz` | for each line of `hits.jsonl.xz`: code index and \|Aut\| |
| `data/census/census_extremes.json` | (\|G\|, edges, clique number) of the codes with at least 90 edges or \|G\| ≥ 115, by canonical key |
| `data/full_rerun/summaries.tar.xz`, `aggregate.txt`, `master.log` | per-shard summaries of the second run, their totals, start and end |
| `data/samples/` | the class lists, the engine logs without reductions, the separate program's logs, its forced pairs (first sample) and their canonical forms |
| `data/graph_checks/` | the 4 pairs of Table 2 with their gate records, the Python rechecks |

`python3 -I -B verify_outputs.py` (standard library only, about 20 seconds, about 1.3 GB of memory) checks the sha256 of
every data file and recomputes from these files:

- the three levels (counts, no zero column at level 3) and Table 1, both counts;
- the last-level table of Section 3.5 from the 400 shard summaries (dividing the 22 old shards by 5), and that the
  hit list matches the summaries and extends the level-3 classes;
- the census: 607,604 codes, |Aut| distribution, consistency of every code index;
- the graph invariants: per code, coverage of every forced pair up to rotation, |G| ≤ 120, edges ≤ 90 except the
  495-edge code, clique number ≤ 10, Table 2, `census_extremes.json`;
- the Python recheck: selection of the 428 pairs and agreement with the C++ values;
- the second run: totals, 5 × admissible, no new code, no first-run pair missing;
- the two samples: class-by-class agreement of the two programs, the totals of the second sample, inclusion of the
  first-run pairs (pair level for the first sample, code level for the second), and that every code of the separate
  program is in the census.

Its output is in §8.

## 6. The second program and the other independent checks

`src/c5_independent_check.cpp` was written separately from the engine and shares no code with it. It has no
isomorph rejection, no orderly test, no rotation reduction and no precomputed inequality masks. For each class of the
previous level it runs through all classes v of the Hermitian dual modulo the code with ⟨v,v⟩ = 1 and tests the
conditions directly: the bounds on ν for all nonzero codewords, the condition on dependent columns (N3), the minimum
distance over all 9900 arrangements (N4), and the full weight enumerator of the binary residual code (N5). It is used
twice:

1. `children`: the number of admissible borders over each class of the previous level, the second count of Table 1.
   Recorded: `data/mass/children_l1.txt`, `children_l2.txt`; both counts agree (verify, quick check).
2. `level4`: the last level on two samples of level-3 classes. On both samples the engine with both reductions
   switched off reproduces all its counts class by class. Second sample: 32,640,000 vectors, 21,523,550 admissible,
   16,389,660 satisfying (N3), 80,425 pairs passing (N4), 32,525 forced pairs. First sample: every one of the 1,422
   first-run hit lines of these classes is among the separate program's 3,975 forced pairs. Every code found by the
   separate program (751 codes on the first sample, 6,466 on the second) is in the census of the first run.

Other independent checks: the second run of the last level with both reductions off (same engine); the Python
recheck of the graph invariants (`scripts/python_recheck/`, which computes G, Γ and the clique number by its own
breadth-first search and uses dreadnaut directly); the engine self test.

## 7. Known limitations

- **Second sample, code level.** For the 2000-class sample the separate program's list of forced pairs was not
  kept, only its canonical forms. Section 3.6 therefore compares codes on this sample: the codes of the 687 first-run
  hit lines of these classes (578 codes) are among the separate program's 6,466 codes. The class-by-class counts agree
  exactly. For the first sample the comparison is at the level of pairs.
- **Second run, codes met.** The per-shard lists of census codes met in the second run were not kept. The
  statement that all 607,604 codes occur in it rests on the recorded `aggregate.txt` ("census classes met: 607604 of
  607604"). What can be recomputed here: every shard reports 0 codes outside the census and 0 first-run pairs
  missing, and the totals.
- **Clique numbers.** In the first run, the gate records of 12 old shards (90,600 records, 18,000 codes) carry no
  clique number, because an earlier build of `gates` wrote them. All of these codes have at most 60 edges, below the
  105 edges of a 15-clique. On 6 December 2026 the 18,120 pairs of these shards (one per rotation class) were run
  again with the `gates` of `src/`: `data/first_run/gates_old_shards_recomputed.jsonl.xz`. The recomputed |G| and
  numbers of edges equal the first-run values, and the clique numbers are at most 5. So every one of the 607,604
  codes has a clique number computed by exhaustive search. The three codes with 60 edges were also rechecked with
  the Python implementation (clique numbers 5, 3, 3).
- **Python recheck.** Of the 428 rechecked pairs, 421 have their invariants recomputed; the other 7 have the same
  canonical form (and are the same census code) as a recomputed pair in the same file, and the script reuses the
  result. They are 415 distinct codes, which is what Section 3.6 states ("the 415 codes of 428 forced pairs").
- **Sample composition.** Section 3.6 says that the first sample contains "20 classes with at least 12 forced pairs
  each". These 20 classes were chosen as the classes with the most *stored hit lines* (11 with more than 60 lines
  and 9 of the 16 with 60). All of them lie in the 22 old shards, which store every forced pair together with its 5
  rotations; counted up to rotation, as in the last-level table, they have 12–18 forced pairs each. The largest
  number for one level-3 class is 32 (class 1567932, not in the sample). That 100 classes are uniformly random
  and 20 are random classes with forced pairs cannot be checked from the data. `verify_outputs.py` checks that the
  sample contains the 4 classes of Table 2 and these 20 classes, each with at least 12 forced pairs.
- **Level 3 and the first run.** The logs of the level-3 extension were not kept; the list is certified by Table 1
  instead. The first run used an earlier build of the engine (additive differences only, see §4), and 22 shards an
  older build without the rotation reduction; these binaries are not in this repository.
- **Large files.** The canonical keys themselves are in two files listed in LARGE_DATA.md; here every code is
  identified by a 64-bit prefix of the sha256 of its key.

## 8. Recorded output of verify_outputs.py

Without the two files of LARGE_DATA.md (with them in `data/large/`, four more PASS lines appear). Apple M5 Pro,
18 seconds.

```
== checksums
PASS  sha256 of the 36 data files listed in SHA256SUMS (0 mismatches; unlisted: []; missing: [])
      LARGE_DATA file data/large/census_keys.txt.gz not present locally: not checked
      LARGE_DATA file data/large/census_dcanon_all_hits.txt.gz not present locally: not checked
== levels 1-3 and Table 1 (Sections 3.5, 3.6)
PASS  level3.bin (decompressed): sha256
PASS  levels 1-3: 7 [8,1], 934 [9,2] and 2,003,738 [10,3] classes; level 3 has no zero column; keys distinct within each level
      level 1: 7 classes, 68,109,375 labelled codes; direct count 68,109,375
      level 2: 934 classes, 259,372,968,750,000 labelled codes (last column nonzero); from level 1 259,372,968,750,000
      level 3: 2,003,738 classes, 55,166,577,037,031,250,000 labelled codes; from level 2 55,166,577,037,031,250,000
PASS  Table 1: both counts agree at levels 1-3 (68,109,375; 259,372,968,750,000; 55,166,577,037,031,250,000); stabiliser files match the class files (n, j, nonzero columns)
== last level (Section 3.5)
      shards without the rotation reduction (first engine version, counts divided by 5): [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 236, 237, 238, 239, 240, 241, 242, 243, 244]
      level 3 classes                         2,003,738
      vectors v, one per orbit            6,540,200,832
      admissible                          4,313,290,671
      passing the orderly test              382,290,654
      satisfying (N3)                       298,179,393
      pairs satisfying (N1)-(N4)              1,487,145
      forced pairs                              610,782
PASS  last-level table of Section 3.5 recomputed from the 400 shard logs: 2,003,738 / 6,540,200,832 / 4,313,290,671 / 382,290,654 / 298,179,393 / 1,487,145 / 610,782
PASS  first-run hit list: 742,914 lines (610,782 forced pairs; the 22 shards without the rotation reduction store all 5 rotations), per-shard counts equal the logs, every pair extends its level-3 class
== codes, graphs and Table 2 (Sections 3.6, 3.7)
PASS  census: the 742,914 hit lines give 607,604 inequivalent codes; |Aut| = 5 for 607,603 codes and 55 for 1 code; representatives and pair counts consistent
PASS  gate records: 683,262 pairs, all with B10 = 34496 (126 pairs per vector of weight 10); equivalent codes have equal |G|, edges and clique number
PASS  every forced pair has a gate record up to rotation of the last cycle (610,782 representatives); the clique number is missing only in the 12 shards run by an earlier build of `gates` [0, 1, 4, 236, 237, 238, 239, 240, 241, 242, 243, 244]
PASS  codes.tsv graph columns equal the gate records; every code has a record (607,604)
PASS  clique numbers of the old shards recomputed with the gates of src/: 18,120 pairs (one per rotation class), same |G| and edges as the first-run records; they cover all 18,000 codes without a first-run clique number (largest clique number 5) and agree with the first-run and Python values where these exist
      18,000 codes have no clique number in the first-run records; they have at most 60 edges (a 15-clique needs 105); the 3 with 60 edges were also rechecked in Python: clique numbers [5, 3, 3]
PASS  Section 3.7: |G| <= 120 for every forced pair; at most 90 edges except one code with 495 edges, clique number 10, |G| = 115 and |Aut| = 55; largest clique number 10, so no 15-clique and never the 1680 edges of T(16)
PASS  Table 2: exactly 4 codes have |G| = 120 or more than 90 edges: (120,30,3,5) (120,45,3,5) (120,15,3,5) (115,495,10,55); data/graph_checks/table2_pairs.jsonl holds their gate records
PASS  census_extremes.json: the 14 codes with at least 90 edges or |G| >= 115, values agree
      428 pairs = 228 with at least 60 edges or |G| >= 110 + 200 others; 415 distinct codes; |G|, edges and clique number recomputed for 421 pairs, the other 7 have the canonical form of a recomputed pair in the same run
PASS  independent Python recheck (Section 3.6): weight enumerator, double evenness, sigma-invariance, |Aut|, |G|, edges and clique number agree with the C++ results
PASS  independent Python recheck of the 4 pairs of Table 2
== second run of the last level and the separate program (Section 3.6)
      vectors v 32,701,004,160; admissible 21,566,453,355 (first run x 5 = 21,566,453,355); (N3) 16,372,609,705; (N1)-(N4) 81,644,040; forced pairs 33,528,085; |Aut| {'5': 33528030, '55': 55}
PASS  full re-run without orderly test and rotation reduction (Section 3.6): 4000 shard summaries; 32,701,004,160 vectors; admissible = 5 x first run; 33,528,085 forced pairs, no code outside the census, no first-run pair missing
      the statement that all 607,604 codes occur in the re-run rests on the recorded aggregate.txt; the per-shard lists of codes met were not kept (see README, limitations)
      the 20 classes with the most stored hit lines (11 with more than 60, 9 of the 16 with 60) are in the first sample; 20 of them lie in the 22 old shards, and counted up to rotation they have 12-18 forced pairs each, while the largest number for one class is 32 (class 1567932)
PASS  samples: 144 and 2000 distinct level-3 classes, disjoint; the first contains the 4 classes of Table 2 and 20 classes with at least 12 forced pairs each (the 20 with the most stored hit lines); 58 of its classes have forced pairs in the first run
PASS  sample144: engine without reductions and separate program agree class by class on all 144 classes; totals: vectors 2,350,080, admissible 1,537,370, (N3) 1,267,670, (N4) 8,795, forced 3,975; the separate program's 3,975 forced pairs give 751 codes, all in the census; the 1,422 first-run hit lines of these classes give 332 codes, all among them; pair level: all 1,422 first-run hit lines of these classes are among its 3,975 pairs
PASS  sample2000: engine without reductions and separate program agree class by class on all 2000 classes; totals: vectors 32,640,000, admissible 21,523,550, (N3) 16,389,660, (N4) 80,425, forced 32,525; the separate program's 32,525 forced pairs give 6,466 codes, all in the census; the 687 first-run hit lines of these classes give 578 codes, all among them

ALL CHECKS PASSED
```
