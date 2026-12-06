# Section 5: automorphisms of order 3

This folder holds the programs, the recorded outputs and the checks for Section 5 of the paper
("The automorphism group of a self-dual [72, 36, 16] code has order at most 2"): the classification of the
Hermitian self-dual [24,12,8] codes over F4 (Proposition 5.2), the pairing of these codes under conjugation
(Section 5.2), the search for Golay codes on their coordinates (Sections 5.3 and 5.4, Theorem 5.4), and the checks of
that search, including a second program written separately.

Quick start (macOS, Apple silicon, nauty from Homebrew):

```sh
sh run_quick_checks.sh          # build + quick checks, about 3 minutes, prints PASS/FAIL per check
python3 -I verify_outputs.py    # recompute the totals of the paper from the recorded outputs, about 30 seconds
```

`verify_outputs.py` needs numpy and about 2.6 GB of memory. With the large data present it takes about 90 seconds
and about 6 GB.

Notation: in this folder "the list" is the list of the 26,924,931 Hermitian self-dual [24,12,8] codes of
Proposition 5.2 (one code per class under monomial equivalence), stored as `classes.bin` (2.5 GB, see
[LARGE_DATA.md](LARGE_DATA.md)), and a code of the list is named by its index (position) in that file. The code
g24 (x) F4 has index 26,923,788. "One code per conjugate pair" is the list `reps.u32` of the 13,485,816 indices i with
i <= partner(i), where partner(i) is the index of the Frobenius conjugate of code i; `reps_other.u32` holds the
indices i with i >= partner(i).

## 1. Computational statements of Section 5 and where they come from

| Statement of the paper | Program | Input | Recorded output |
|---|---|---|---|
| Prop. 5.2, Step 1: 578,446 Hermitian self-dual codes of length 22 with pairwise different canonical forms; mass = prod (2^(2i+1)+1); 377,014 with d = 6, 723 with d = 8 | The program that produced the list is **not included** (see Limitations). The list is, and Step 1 is rechecked from the list alone: `hermitian_universal_census.cpp` mode `canon` (canonical form, \|Mon\| and minimum weight; all codes but one, see section 4) and `verify_outputs.py` (Hermitian self-duality of every code, pairwise different keys, the mass) | `data/classification/h22_codes.txt.xz` (the list) | `data/classification/h22_canon.tsv.xz` (first 16 hex digits of the key, \|Mon\| and d of 578,445 codes, run of 6 December 2026); `h22_certificate.json` (certificate of the original classification) |
| Prop. 5.2, Steps 2-3: the list has 26,924,931 codes with pairwise different canonical forms, each Hermitian self-dual with d = 8; the sum of 3^24 24!/\|Mon\| over the list equals the right-hand side of the mass formula | `scripts/classification/run_h24_fastlane.py` (driver), `src/hermitian_universal_census.cpp` modes `h24` and `h24exh` (extension of the length-22 codes by the functionals counted in N, canonical forms with Traces), `src/random_collector.cpp` (removes repeated keys, sums the mass) | the 377,737 codes of `h22_codes.txt.xz` with d >= 6, with N (`recomputed_parent_census.txt.xz`) and \|Mon\|; `verify_outputs.py` recomputes the right-hand side of the mass formula from them | `classes.bin` (large data); `data/classification/h24_summary.json`, `h24_run_parameters.json`, `run_logs/` |
| Prop. 5.2, Conclusion: A8 ranges from 513 to 2277, only g24 (x) F4 attains 2277 | `hermitian_universal_census.cpp` mode `h24stats` (rank, Hermitian self-orthogonality, d = 8 and A8 of every code) | `classes.bin` | `data/classification/h24_stats_summary.json`, `h24_golay_check.json` |
| After Prop. 5.2: N computed a second time for all 377,737 length-22 codes, by a program other than the one that computed it first (words of weight 6 and syndromes of error patterns of weight <= 5) | The second computation: `hermitian_universal_census.cpp` mode `h24` (the mode that extends the codes; it recomputes N before drawing functionals). The first computation: another program, which is not in this folder; its values are in `census.sqlite` (large data) | length-22 codes | `data/classification/recomputed_parent_census.txt.xz` (one line `N id N words6` per code; words6 is the number of words of weight 6 up to scalars); comparison result (`recomputed_N_mismatches: 0`) in `h24_verify.json`, made by `verify_h24_classes.py` |
| After Prop. 5.2: canonical forms computed with Traces | `hermitian_universal_census.cpp` (nauty/Traces; this folder was built and checked with nauty 2.9.3, the version used for the run was not recorded) | | keys in `classes.bin` |
| After Prop. 5.2: 2000 random codes rechecked (self-duality, d = 8) by a program sharing no code with the search | `scripts/classification/verify_h24_classes.py` (pure Python GF(4) arithmetic) | `classes.bin` | `data/classification/h24_verify.json` |
| After Prop. 5.2: the counts 377,014, 723 and 26,924,931 agree with [M], [HM] and [T] (comparison with the literature, no program); same distributions as [M, Tables 2 and 3] for A8, the orders of the groups of monomial and semilinear maps, and self-conjugacy | `scripts/mcguire/compare_mcguire_tables.py` (our table); `verify_outputs.py` (comparison with the preprint) | `partner.u32`, first-run outputs | `data/mcguire/compare_list_vs_mcguire_tables.txt` |
| Sec. 5.2: conjugation has 46,701 fixed points; 13,485,816 codes up to equivalence and conjugation | `src/h24conj_mode.patch` (mode `h24conj`: canonical key of the conjugate code), `scripts/pairing/pair_frobenius.py` | `classes.bin` | `data/pairing/` (`summary.json`, `conj_*.log`, bitmaps of `reps.u32` and `reps_other.u32`) |
| Sec. 5.4 / Thm. 5.4: the search over the 13,485,816 codes in 6,742 blocks of 2000 and one of 1816; ten processes on an Apple M4 Max, 19-28 November 2026, 2,246 core-hours; 5.91e13 nodes with four tetrads, 3.56e13 complete sextets, 2.28e10 passing; 40,320 Golay codes satisfying (a) and (b), all for g24 (x) F4, none satisfying (c); nothing aborted; every code exactly once | `src/golay_extend.cpp` (SHA-256 `7645c03c...`), `scripts/first_run/` | `classes.bin`, `reps.u32` | `data/first_run/` (per-code table, per-block totals with the SHA-256 of every raw block file, raw blocks 0 and 6742, `master.log`, aggregate); raw block files: large data |
| Sec. 5.3: a node with every 5-set inside a word of weight 8 "did not occur" | `golay_extend.cpp` stops with exit status 2 and the message `choose5: no free 5-set` in that case | | `data/first_run/logs/master.log`: one pass (a single `START`), and all 6,743 blocks are marked `done`, which `run_block.sh` writes only on exit status 0; a failed block would have been logged in `errors.log` and never rerun, and the log directory of the run has no `errors.log` |
| Sec. 5.4, first check: 16 x 5760 + 3 x 34,560 = 195,840 leaves of the earlier search; 5760 codes of the first kind | earlier search `src/cubic72_fc.cpp`; `golay_extend --five` | g24 (x) F4 (`classes.bin` index 26,923,788; `data/controls/golay_f4.txt`) | `data/controls/cubic72_fc_golay_f4/` (8 parts, 195,840 leaves); `data/controls/golay_extend_golay_f4/golay_f4_8parts.jsonl` (40,320 codes, 5760 with the sixth point in the octad) |
| Sec. 5.4, second check: 500 codes with four planted Golay codes each | `golay_extend --plant SEED --nplant k` (k = 1, ..., 4), `scripts/controls/record_planted.py` | 500 codes of `data/extract` | no output of the original control was kept (see Limitations); repeated on 6 December 2026: `data/controls/planted/golay_extend_planted.jsonl.xz`; the quick checks rerun 8 codes |
| Sec. 5.4, third check: the second program finds 40,320 / 0 for g24 (x) F4 | `src/order3_check.cpp` (SHA-256 `286a7acd...`) | `golay_f4.txt` | `data/controls/order3_check_golay_f4/` |
| Sec. 5.4, third check: planted codes found in 300 instances, with one to six planted codes each | `order3_check --plant K --seed S`, `scripts/controls/record_planted.py` | 50 codes of `data/extract` | no output of the original control was kept (see Limitations); repeated on 6 December 2026 with the recorded positions and seeds: `data/controls/planted/order3_check_planted.tsv`; the quick checks rerun 12 instances |
| Sec. 5.4, third check: run on the other code of the conjugate pair for 3,459,816 codes (about a quarter); same numbers as the first program; 9,367 of them self-conjugate | `order3_check`, `scripts/pairing/other_reps.py` (writes `reps_other.u32`), `scripts/second_run/` | `classes.bin`, `reps_other.u32` | `data/second_run/` (1,730 block files, per-block table, logs, `COMPARE_FINAL_20261129.txt`) |
| Before the long runs: the two programs agree on 300 codes | `golay_extend`, `order3_check` | positions 100,000+i, 3,000,000+i, 8,000,000+i, 13,000,000+i (i < 75) of `reps.u32` | `data/controls/cmp300/` |

`verify_outputs.py` recomputes the numbers of this table from the recorded outputs wherever there are recorded outputs
(section 5 below); `run_quick_checks.sh` reruns the programs on small inputs and compares with the recorded outputs
and with the paper (section 3).

## 2. Requirements and build

- macOS on Apple silicon (the runs used Apple M4 Max and Apple M5 Pro machines, Apple clang 21.0.0
  (clang-2100.4.1.1)). `hermitian_universal_census.cpp` uses CommonCrypto (macOS) for its keys; the other programs
  are plain C++17 but were built and run on macOS only.
- nauty/Traces 2.9.3 (`brew install nauty`; the Makefile expects `$(NAUTY_PREFIX)/include/nauty/traces.h` and
  `$(NAUTY_PREFIX)/lib/libnauty.a`, default `NAUTY_PREFIX=/opt/homebrew`).
- `make`, `patch`, Python 3 with numpy (tested with Python 3.12, numpy 1.26). For the comparison with McGuire's
  preprint only: `curl` and `pdftotext` (poppler).

```sh
make                          # all programs into bin/ (golay_extend, order3_check, cubic72_fc, hucensus,
                              # hucensus_conj = hermitian_universal_census.cpp + src/h24conj_mode.patch, random_collector)
make NAUTY_PREFIX=/usr/local  # nauty elsewhere
```

The build lines of golay_extend (`clang++ -O3 -mcpu=native -std=c++17`) and order3_check
(`clang++ -O3 -DNDEBUG -std=c++17 -Wall -Wextra -Wpedantic -mcpu=native`) are those recorded for the runs; for
cubic72_fc, hucensus and random_collector no build line was recorded, and the Makefile uses `-O3`. On the
Apple M5 Pro used to assemble this folder, `make` produces a `golay_extend` byte-identical to the binary kept with
the runs, and an `order3_check` that differs from the binary of the second run only in the identifier and code
signature written by the linker.

## 3. Quick checks

`sh run_quick_checks.sh` builds the programs and runs `quick_checks.py`. Each check runs one program at a time
under `nice -n 10` on data of this folder and compares with recorded outputs or with numbers of the paper. The
inputs are 6,136 codes of the list in `data/extract/classes_extract.bin` (records copied from `classes.bin`; which
ones is in `data/extract/segments.tsv`, made by `tools/make_extract.py`) and 40 codes of length 22 in
`data/extract/parents_extract.txt` (every 780th line of the work file `round_002/shard_00.txt` of the
classification run). Output of a run from a clean folder (`make clean` first) on an Apple M5 Pro; the times vary,
the rest should be the same:

```
PASS build: golay_extend order3_check cubic72_fc hucensus hucensus_conj random_collector (12 s)
PASS Prop 5.2: the code with A8 = 2277 has a binary generator matrix spanning a [24,12,8] doubly-even code, so it is g24 (x) F4 (0 s)
PASS Prop 5.2: pure-Python GF(4) check (scripts/classification/verify_h24_classes.py) of 21 codes: Hermitian self-dual with d = 8 (4 s)
PASS Prop 5.2: for all 6,136 codes of the extract mode h24stats confirms rank 12, Hermitian self-orthogonality and d = 8, and gives the recorded A8 and |Mon| (0 s)
PASS Prop 5.2 Step 1: for 300 codes of the list of length 22, mode canon gives the recorded canonical key (first 16 hex digits), |Mon| and minimum weight (4 s)
PASS Prop 5.2: mode h24 on 40 codes of length 22 recomputes the recorded N and extends them to codes of the list (1 s)  [80 codes of length 24, all Hermitian self-dual with d = 8]
PASS Sec 5.2: canonical keys of the conjugate codes (mode h24conj) give the recorded self-conjugacy of all 6,136 codes and the recorded partners of 20 codes; 24 stored keys recomputed (4 s)  [h24conj shard 0 records 6136 self-conjugate 1145 stored keys rechecked 24]
PASS Sec 5.4 first program: golay_extend reproduces the recorded lines of 60 codes of blocks 0 and 6742 (all fields except the time) (46 s)
PASS Sec 5.4 first program: golay_extend reproduces 40 of the recorded lines of the 300-code comparison (25 s)
PASS Sec 5.4 control: golay_extend on g24 (x) F4, 8 parts stopped at the complete sextets, reproduces the recorded node counts of the first four levels (6 s)
PASS Sec 5.4 control: for 8 codes with four planted Golay codes, golay_extend finds exactly four codes satisfying (a)-(c), namely the planted ones (19 s)  [planted code j is found in the run with j planted codes, and planting more codes only enlarges the set of admissible codes]
PASS Sec 5.4 second program: order3_check reproduces 20 recorded results and search statistics of the 300-code comparison (22 s)
PASS Sec 5.4 second program: order3_check reproduces the first 20 lines of block 0 of the second run (23 s)
PASS Sec 5.4 second program: finds the planted codes in 12 instances (1 to 6 planted codes) (14 s)
all quick checks passed
total time: 179 s
```

Notes on the checks.
- Planted codes, first program: `golay_extend --plant S --nplant k` clears the octads and dodecads of k random Golay
  codes from its tables and reports `planted_found` for the last of them only. The check therefore runs k = 1, 2, 3, 4
  with the same seed (the first k planted codes are the same in each run): code j is found when j codes are planted,
  planting more codes only enlarges the set of admissible Golay codes, and with four planted codes exactly four codes
  satisfy (a)-(c). The seed depends on the position of the code in the input file, so the planted codes differ from
  those of a run on `classes.bin`.
- Step 1: the check takes every 1928th code of `data/classification/h22_codes.txt.xz` (300 codes) and compares the
  output of mode `canon` with `data/classification/h22_canon.tsv.xz`. The recomputation for the whole list is
  described in section 4.
- If `large_data/classes.bin` is present, the check with mode `h24` also looks up the keys of the 80 new codes in
  the list.
  When this folder was assembled, all 80 were found.

`sh run_quick_checks.sh --extended` adds the long controls, two processes at a time (about 8 core-hours, so about 4
to 5 hours on an Apple M5 Pro): golay_extend on g24 (x) F4, all 8 parts, against every recorded field (about 25
minutes per part); order3_check on g24 (x) F4 (about 1 hour); the earlier search cubic72_fc on g24 (x) F4, 8 parts,
against the recorded nodes and leaves (about 17 minutes per part); 500 codes with four planted Golay codes each
(100 runs of five codes for each of 1, 2, 3, 4 planted codes; 11 minutes); order3_check on 300 planted instances
(4 minutes); and golay_extend on all 2000 codes of block 0 of the first run (about 25 minutes).

The extended mode was not run as a whole when this folder was assembled. Its parts were run separately with the
programs built from `src/`: part 0 of golay_extend on g24 (x) F4 (every field of the recorded line except the time,
25 minutes); part 0 of cubic72_fc (the recorded nodes and leaves, 17 minutes); and the two planted controls, whose
outputs are recorded in `data/controls/planted/` (section 4).

## 4. The full runs

### Classification (Proposition 5.2), 10 October 2026

`run_h24_fastlane.py --engine bin/hucensus --collector bin/random_collector --input INPUT --work RUN --round-samples
2.5e8 --seed-base 24000`, rounds 0 and 1 with 10 workers (`driver_r0r1.log`) and round 2 with 12 (`driver.log`), on
one Mac, about 2 h 45 min in total. The exact command lines were not kept; the parameters are in
`data/classification/h24_run_parameters.json` and `run_logs/round_00k.json` (seeds 24000, 24001, 24002). Each round
draws, for every code of length 22, a Poisson number of random admissible functionals with weight N/|Mon|, so that a
code of the list is reached with probability proportional to 1/|Mon|; the workers (`hucensus h24`, one per shard of
the input) write the new codes with their canonical keys to the collector, which keeps one record per key in
`classes.bin` and stops when the sum of 3^24 24!/|Mon| over the records reaches the right-hand side of the mass
formula (`progress.jsonl`). For the length-22 codes with |Mon| = 9 or |Mon| >= 12, every orbit of admissible
functionals was processed exhaustively (mode `h24exh`; inputs and outputs are listed in LARGE_DATA.md). Mode
`h24stats` then computed A8 and checked every code, and `verify_h24_classes.py` made the independent checks of
`h24_verify.json`.

### Recheck of the list of length 22 (Proposition 5.2, Step 1), 6 December 2026

```sh
xz -dc data/classification/h22_codes.txt.xz | awk '$2 != 574140 { printf "22 11"; for (i = 8; i <= NF; i++) printf " %s", $i; printf "\n" }' > canon_in.txt
bin/hucensus canon --q 2 --in canon_in.txt --out canon_out.txt      # about 70 minutes on one core of an Apple M5 Pro
```

A line of `h22_codes.txt.xz` is `P id 22 11 |Mon| d 0` followed by the 11 x 22 generator matrix, row by row (0, 1, 2,
3 stand for 0, 1, w, w^2). The identifiers are those of the original classification (1 to 578,442 with one gap, and
600,001 to 600,005 for the five codes added last). Mode `canon` computes the canonical form of each code (its key is
a hash of the canonical generator matrix), the order of its group of monomial maps and its minimum weight, and
checks every generator of the group it returns. It stops at a group order above 10^15. This happens for one code of
the list, the code with identifier 574140: it is the direct sum of 11 codes of length 2, and its group has order
6^11 11! = 14,481,697,524,940,800. The command above leaves this code out. The recorded run was done in two parts,
the codes before this code and the codes after it.

`data/classification/h22_canon.tsv.xz` holds the identifier, the first 16 hex digits of the key, |Mon| and d of the
other 578,445 codes, in the order of the list. `verify_outputs.py` checks that these 578,445 keys are pairwise
different and that |Mon| and d agree with the list. For the remaining code it checks that the generator matrix
consists of 11 rows of weight 2 with pairwise disjoint supports and that every other code has a smaller group. It
also checks that every code of the list is Hermitian self-dual and that the sum of 3^22 22!/|Mon| is
prod_{i=0}^{10} (2^(2i+1)+1). This is Step 1 of the proof, without the program that produced the list. Finally it
recomputes the right-hand side of the mass formula of Step 3 from |Mon| and the recomputed N: the numbering of
`recomputed_parent_census.txt.xz` (1 to 377,737) is the order of the codes with d >= 6 in the list.

### The planted-code controls (Section 5.4), repeated on 6 December 2026

```sh
python3 -I scripts/controls/record_planted.py OUTDIR      # about 25 minutes on one core of an Apple M5 Pro
```

The docstring of the script describes the two controls. `data/controls/planted/golay_extend_planted.jsonl.xz` has
2000 lines (500 codes, k = 1, ..., 4 planted codes): in every run the number of Golay codes satisfying (a)-(c) is k,
and the code planted last is among them. `data/controls/planted/order3_check_planted.tsv` has the 300 instances of
the second program (50 codes, K = 1, ..., 6): every result is `K K`, and every planted code is found.

### Pairing (Section 5.2), 19 November 2026

`hucensus_conj h24conj --q 2 --fastkey --in classes.bin --out conj_S.bin --shard S --nshards 8` for S = 0..7
(`data/pairing/conj_S.log`), then `pair_frobenius.py classes.bin CONJDIR OUTDIR` (writes `partner.u32`, `reps.u32`,
`summary.json`) and `other_reps.py partner.u32 reps.u32 reps_other.u32`.

### First run: golay_extend (Section 5.4), 19-28 November 2026

Apple M4 Max, ten processes, from 2026-11-19 01:15:49 to 2026-11-28 12:46:29 (one pause of 14 minutes on
24 November); 2,245.7 core-hours of search time. In a directory holding `classes.bin`, `reps.u32`, the binary
`golay_extend` and the scripts of `scripts/first_run/`:

```sh
./master.sh 10      # seq 0 6742 | xargs -P 10 -n 1 ./run_block.sh ; block B runs
                    # ./golay_extend --classes classes.bin --list reps.u32 --from $((B*2000)) --to $((B*2000+2000)) --order --brief > out/BBBBB.txt
python3 aggregate.py .   # totals and completeness (output: data/first_run/AGGREGATE_20261129.txt)
```

Each output line is `index |Mon| A8 four_tetrad_nodes quadruple_tests sextets sextets_kept codes_ab codes_abc aborted
seconds`, followed by a line `HIT ...` with the codes when codes_ab > 0. The 6,743 files (739 MB) are large data;
`tools/make_first_run_tables.py` turns them into the three files of `data/first_run/`.

### Second run: order3_check (Section 5.4), 19-29 November 2026

Run over `reps_other.u32` with `scripts/second_run/master.sh` (block B is
`./order3_check --classes classes.bin --list reps_other.u32 --from $((B*2000)) --to MIN((B+1)*2000, 13485816)`):

- Apple M5 Pro, eight processes, from the top block downwards (`./master.sh 8 0 6742 down`), from 2026-11-19 11:39;
  the machine stopped on 21 November and the run was restarted on 22 November (unfinished blocks were redone from
  the start); paused on 24 November (14 minutes) and from 27 to 29 November; blocks 6742 down to 5023 (1,720 blocks).
- Apple M4 Max, ten processes, from block 0 upwards (`./master.sh 10 0 5029`), 29 November 21:21-22:31: blocks 0-9.
  Before starting, the M4 Max build reproduced 50 lines of each of 8 blocks of the M5 Pro run
  (`data/second_run/cross_machine_check/`).
- Both were stopped on 29 November at about 22:32, since a complete repetition was not needed: 1,730 blocks,
  1,729 x 2000 + 1816 = 3,459,816 codes. The block files are kept unchanged in `second_run_out.tar.xz`.

The two machines split the blocks with the files `SKIP_BELOW` (M5 Pro) and `SKIP_ABOVE` (M4 Max) read by
`run_block.sh`. The copy of `run_block.sh` used on the M5 Pro predates the two `SKIP_ABOVE` lines; otherwise it is the
same as `scripts/second_run/run_block.sh`. The logs (`data/second_run/logs/`) are copies in which host and machine
names are replaced by the hardware and one path is removed; the per-block times in `second_run_blocks.tsv` include
the pauses. `compare_runs.py FIRST_RUN_DIR PAIRING_DIR SECOND_RUN_DIRS...` compared
every code of the second run with its partner in the first run (`COMPARE_FINAL_20261129.txt`).

### Earlier search and Golay controls

- `cubic72_fc run --classes classes.bin --index 26923788 --split 9 P 8` for P = 0..7 (10 October 2026; about 45
  minutes per part).
- `golay_extend --matrix golay_f4.txt --five 0,2,4,5,6 --levels --part I --of 8` for I = 0..7 (19 November 2026;
  23 to 26 minutes per part). Row 1 of `golay_f4.txt` is a word with support {0,2,4,5,6,10,11,23}. The field
  `octad_through_five_contains` counts, for each point, the codes whose octad through {0,2,4,5,6} contains it: 5760 for
  each of the points 10, 11, 23 and 6480 for each of the 16 points outside that support. The earlier search uses five
  points of a weight-8 support and, as sixth coordinate, a further point of the same support. The weight-8 supports of
  g24 (x) F4 are the octads of g24, the coordinate permutations in M24 are automorphisms of the code, and the
  stabiliser of an octad acts on it as A8, which is 6-transitive. So the number of codes of the first kind is 5760 for
  every such choice, as in the paper.
- `order3_check --matrix golay_f4.txt` (19 November 2026, 3,647 s).

## 5. Recorded outputs and how the totals are recomputed

```
data/classification/   Proposition 5.2: certificates, histograms, the list of the 578,446 codes of length 22
                       (h22_codes.txt.xz) with their recomputed canonical keys (h22_canon.tsv.xz), recomputed N of
                       the 377,737 codes, run logs
data/pairing/          Section 5.2: summary, logs of mode h24conj, xz bitmaps of reps.u32 and reps_other.u32
                       (bit i of byte i/8, least significant bit first)
data/first_run/        first_run_reduced.tsv.xz (block, index, |Mon|, A8, codes_ab, codes_abc, aborted for every code,
                       in the order of the raw files), first_run_block_totals.tsv (per block: sums of all fields and
                       SHA-256 of the raw file), first_run_hits.txt, raw/00000.txt and raw/06742.txt, logs/, aggregate
data/second_run/       second_run_out.tar.xz (the 1,730 block files, unchanged), second_run_blocks.tsv, logs/,
                       cross_machine_check/, COMPARE_FINAL_20261129.txt
data/controls/         golay_f4.txt; the 8 recorded parts of golay_extend and of cubic72_fc on g24 (x) F4;
                       order3_check on g24 (x) F4; cmp300/ (the 300-code comparison); planted/ (the two planted
                       controls, repeated on 6 December 2026)
data/mcguire/          our table in the format of McGuire's Tables 2 and 3
data/extract/          inputs of the quick checks
```

`python3 -I verify_outputs.py` prints one PASS, FAIL or SKIP line per check and ends with `all checks passed`.
Without the large data and without the text of McGuire's preprint it prints 58 PASS lines and these five SKIP lines:

```
SKIP large data checksums  [none of the 112 files of large_data.sha256 is present in large_data/]
SKIP pairwise check of partner.u32  [large_data/pairing/partner.u32 not present]
SKIP checks on the full list classes.bin  [large_data/classes.bin not present]
SKIP comparison with the text of McGuire's preprint  [external/mcguire_2612.00471v1.txt not present; see scripts/mcguire/fetch_mcguire_preprint.sh]
SKIP recomputation from the raw first-run outputs  [large_data/first_run_out/ not present]
```

`SHA256SUMS` lists the files of `data/`, `scripts/`, `src/` and `tools/` and the files at the top of this folder
that belong to the repository, this README included. After a change to a listed file,
`python3 -I scripts/make_sha256sums.py` writes the list again. Other files at the top of the folder, for example the
outputs of the commands of section 4, are not checked.

It checks the SHA-256 of every listed file and recomputes: the length-22 counts
and mass; from the list of length 22, Hermitian self-duality of every code, the pairwise different canonical keys
of 578,445 codes, the structure of the remaining code, the mass, and the right-hand side of the mass formula of
Step 3; the mass of the list from the |Mon| distribution; A8 range and the unique code with A8 = 2277; 46,701 and
13,485,816 from the bitmaps (and `reps.u32`, `reps_other.u32` with their recorded SHA-256); the A8 and |Mon|
distributions of the whole list from the first run and self-conjugacy; our version of McGuire's Tables 2 and 3,
exactly as recorded, and its mass; for the first run the block structure, the node totals, the core-hours, 40,320 / 0
/ 0, that the output lists `reps.u32` exactly once in order, the hash of the 6,743 raw files recorded at the end of
the run, and `master.log`; for the second run the 1,730 files and their checksums, that each block is the slice of
`reps_other.u32`, 3,459,816 codes, 9,367 self-conjugate, the comparison with the first run, and the cross-machine
check; and the controls (40,320, 5760, 195,840, the 300-code comparison, the recorded outputs of the two planted
controls).

Without `partner.u32` the comparison of the two runs uses this argument: the first run gives `0 0` for every code
except g24 (x) F4, which is self-conjugate, so for a code of the second run that is not self-conjugate its partner (a
code of `reps.u32` other than 26,923,788) has `0 0`, and agreement means that the second run gives `0 0`. With the
large data in `large_data/` (layout in LARGE_DATA.md), `verify_outputs.py` also compares pair by pair, rebuilds the
three tables of `data/first_run/` from the raw files, and checks `classes.bin` (checksum, the extract records, |Mon|
distribution and mass, distinct keys).

McGuire's preprint is not redistributed. `sh scripts/mcguire/fetch_mcguire_preprint.sh` downloads version 1
(https://hexagonmath.org/pdf/2612.00471v1, SHA-256 `c1c6bba9...`) and converts it with `pdftotext -layout` to
`external/mcguire_2612.00471v1.txt`; `verify_outputs.py` then compares the digits of the 27 rows of its Table 2 and
the 45 entries of its Table 3 with ours (this comparison passed on our copy).

## 6. The second program

`src/order3_check.cpp` is the second program of Section 5.4; as stated there, it was written from the statement of
the problem only, without access to `golay_extend.cpp`. It chooses a 5-set by a fail-first rule, tries every allowed
8-set through it as an octad, enumerates the 30 octads disjoint from it as the affine hyperplanes of a structure of
AG(4,2) on the remaining 16 points, and completes the code by a search on the eight points of the octad. Output per
code: `index N_ab N_abc` (codes satisfying (a) and (b), and (a)-(c)); search statistics on standard error.
`--plant K --seed S` (K = 1..6) plants K random Golay codes and stops with an error unless exactly K codes satisfying
(a)-(c) are found and every planted code is among them.

Recorded results: 0 40320 0 for g24 (x) F4 (`data/controls/order3_check_golay_f4/`); agreement with golay_extend on
300 codes (`data/controls/cmp300/`); the second run over the other code of each conjugate pair for 3,459,816 codes,
compared with the first run in `data/second_run/COMPARE_FINAL_20261129.txt`:

```
first run: 13485816 classes with results (expected 13485816)
second run: 3459816 lines, 3459816 distinct classes
pairs compared: 3459816, partner without first-run result: 0
self-conjugate classes compared directly: 9367
mismatches: 0
nonzero lines in second run: [(26923788, 40320, 0)]
agree = True
```

## 7. Known limitations

- **Length-22 classification (Proposition 5.2, Step 1).** The program that produced the list of length 22 is not in
  this folder: it ran on another machine, and its database (`length22/union.sqlite`, large data) was not available
  when this folder was assembled. The list itself is here (`h22_codes.txt.xz`), and Step 1 of the proof needs only
  the list: on 6 December 2026 the canonical forms, the orders |Mon| and the minimum weights of 578,445 codes were
  recomputed with mode `canon` of the program in `src/`, and the remaining code, a direct sum of 11 codes of length
  2, was checked from its generator matrix (section 4). `h22_certificate.json` is the certificate written by the
  original classification.
- **Right-hand side of the mass formula (Step 3).** `verify_outputs.py` recomputes it from the |Mon| of the list and
  the N of `recomputed_parent_census.txt.xz`, which mode `h24` of the program in `src/` computed. The program that
  computed N first is not in this folder. Its values are in the input database of the extension run
  (`classification_input/`, large data). The comparison of the two sets of values (`recomputed_N_mismatches: 0` in
  `h24_verify.json`) is recorded, not repeated.
- **Source versions of the classification programs.** `hermitian_universal_census.cpp` is the last version of
  10 October (the one that added mode `h24stats`); the extension workers were built earlier that day from a previous
  state of the same file, which was not kept. The quick check shows that this version recomputes the recorded N of
  40 length-22 codes and that the codes it produces have keys in the list. This source with `src/h24conj_mode.patch`
  is identical to the source kept with the pairing run of Section 5.2. `random_collector.cpp` and
  `run_h24_fastlane.py` predate the run.
- **cubic72_fc.cpp** (the earlier search of the first check) is the version of 10 October 2026 kept in the source
  tree. Its file date (20:35) is later than the end of the recorded runs (20:00), and several binaries were built from
  it that day, so the exact source of the recorded runs is not certain. Part 0 rebuilt from this source and rerun on
  the same record (`--index 3590` of `data/extract/classes_extract.bin`) gave the recorded line
  `nodes 759003460 leaves 24467 solutions 0 aborted 0` (17 minutes on an Apple M5 Pro); parts 1 to 7 were not rerun.
- **Planted codes.** No output of the original controls was kept, and the codes and seeds of the 500-code control of
  golay_extend were not recorded. Both controls were repeated on 6 December 2026 with the programs built from `src/`,
  on codes of `data/extract`, and their outputs are in `data/controls/planted/` (section 4). The random planted codes
  of the first program differ from those of the original run. For the second program the positions and seeds are
  those of its test log: 50 codes with K = 1, ..., 6 planted codes, seeds 900000 + K. That log also lists 20 of these
  instances (K = 3) a second time, as a comparison of three variants of the program.
- **Distributions of McGuire's Tables 2 and 3.** Our table is recomputed exactly; the comparison with the preprint
  needs the downloaded preprint and its text conversion.
- **Hardware of the classification run.** The logs record the number of workers but not the machine.
- `random_collector` is built but not exercised by the checks, and the driver `run_h24_fastlane.py` is not rerun;
  the full runs of Section 4 were not repeated.
