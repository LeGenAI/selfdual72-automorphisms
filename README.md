# The automorphism group of a self-dual [72, 36, 16] code has order at most 2: programs and recorded outputs

Companion repository of the paper

> J.-H. Baek and J.-L. Kim, *The automorphism group of a self-dual [72, 36, 16] code has order at most 2*, preprint,
> 2026.

Let C be a binary self-dual [72,36,16] code. The paper proves that C has no automorphism of order 3 or 5 and that its
automorphism group contains no Klein four group. Together with known results, the automorphism group of C is trivial
or of order 2. Each of the three exclusions ends in a finite computation. This repository contains the programs of
these computations, the outputs recorded when they were run, and scripts that recheck the numbers stated in the paper
against these outputs.

| folder | content | paper |
|---|---|---|
| [`order5/`](order5/) | enumeration of the residual codes at a fixed codeword of weight 16: the codes over F16 of length 11, the 607,604 inequivalent residual codes, their graphs; second run without reductions; separate program | Section 3 (Proposition 3.1 to Theorem 3.18, Tables 1 and 2) |
| [`klein/`](klein/) | the 119 classes of pairs (C_36, τ̄) on the 41 self-dual [36,18,8] codes; two-stage search for the symmetric form β; second program | Section 4 (Lemma 4.1 to Theorem 4.5, Table 3) |
| [`order3/`](order3/) | classification of the 26,924,931 Hermitian self-dual [24,12,8] codes over F4; search for Golay codes on their coordinates; second program | Section 5 (Lemma 5.1 to Theorem 5.4) |

Statement numbers are those of the arXiv version. The README of each folder has a table that maps every computational
statement of its section to a program, its input and its recorded output. The notation of the paper is used in the
READMEs (C_S for the residual code, C_36 for the self-dual code of length 36, and so on). The programs keep their own,
older names, and each README has a table of the two sets of names where they differ.

## What each folder provides

Every folder has the same four entry points.

| file | what it does |
|---|---|
| `README.md` | statements, programs, inputs, recorded outputs, how the full runs were done, known limitations |
| `run_quick_checks.sh` | builds the programs, reruns small parts of the computations and compares them with the recorded outputs; prints one PASS or FAIL line per check |
| `verify_outputs.py` | checks the SHA-256 of every recorded file and recomputes the numbers of the paper from the recorded outputs |
| `LARGE_DATA.md` | the files that are too large for this repository, with sizes, SHA-256 and the commands that regenerate them |

```sh
(cd order5 && ./run_quick_checks.sh && python3 -I verify_outputs.py)    # about 5 minutes + 20 seconds
(cd klein  && ./run_quick_checks.sh && python3 -I verify_outputs.py)    # about 8 minutes + 1 second
(cd order3 && sh run_quick_checks.sh && python3 -I verify_outputs.py)   # about 3 minutes + 30 seconds
```

The times are for an Apple M5 Pro. The quick checks run at most two processes at a time. Those of `klein/` print
their PASS and FAIL lines together at the end. `verify_outputs.py` needs about 1.3 GB of memory in `order5/` and
about 2.6 GB in `order3/`.

The quick checks do not repeat the full computations. For Section 3 the last level of the enumeration took about
190 core-hours and its second run without reductions about 1,200. The search of Section 4 took about 5 core-hours
(Table 3); with the runs without the freeness conditions and without the symmetries, the first program of Section 4
ran for about 31 core-hours. The search of Section 5 took about 2,250 core-hours, not counting the run of the second
program on 3,459,816 of the codes. The README of each folder gives the commands, the machines and the times of the
full runs, and says which parts a reader can rerun in minutes or hours.

## Requirements

- macOS on Apple silicon (the machines of the runs). The programs of `order5/` and `klein/` are plain C and C++17;
  one program of `order3/` uses CommonCrypto.
- A C++17 compiler and `make` (tested with Apple clang 21).
- nauty and Traces 2.9.3 (`brew install nauty`): headers, the static library and the program `dreadnaut`. The
  Makefiles take `NAUTY_PREFIX` (default `/opt/homebrew`).
- Python 3.12 with numpy 1.26 and sympy 1.14. The scripts `verify_outputs.py` of `order5/` and `klein/` use only the
  standard library; the one of `order3/` needs numpy. The scripts are run with `python3 -I`, which ignores
  `PYTHONPATH` and the packages of the user site directory (`pip install --user`). So numpy and sympy must be
  installed for the interpreter itself, for example in a conda or virtual environment.
- `bash`, `xz`, `shasum` and `patch`. For the two optional comparisons with files that are not redistributed: `curl`
  and, in `order3/`, `pdftotext` (poppler).

## Large data

Some files are too large for this repository. Among them are the list of the 26,924,931 codes of Proposition 5.2
(2.5 GB), the raw outputs of the search of Section 5, and the full lists of canonical forms of Section 3. They are
deposited at Zenodo, https://doi.org/10.5281/zenodo.24892291, in six archives. The deposit also holds a copy of this
repository.

| archive | unpacks to | content |
|---|---|---|
| `order5-census.tar.xz` | `order5/data/large/` | canonical forms of the 607,604 residual codes and of the 742,914 hit lines of the first run |
| `klein-conditions.tar.xz` | `klein/large_data/` | condition files of the two search programs for the 119 classes |
| `order3-classes.tar.xz` | `order3/large_data/classes.bin` | the list of the 26,924,931 codes of Proposition 5.2 |
| `order3-pairing.tar.xz` | `order3/large_data/pairing/` | the pairing of each code with its conjugate |
| `order3-first-run-out.tar.xz` | `order3/large_data/first_run_out/` | raw output of the search of Section 5 (6,743 files) |
| `order3-classification-run.tar.xz` | `order3/large_data/classification_run/` | work files of the extension run of Proposition 5.2 |

Extract them in the root of the repository:

```sh
for f in order5-census klein-conditions order3-classes order3-pairing order3-first-run-out order3-classification-run; do
  tar -xJf "$f.tar.xz"
done
```

The scripts `verify_outputs.py` then check these files as well. Each `LARGE_DATA.md` lists the files with sizes and
SHA-256, and gives the commands that regenerate them where this is possible. Three sets of work files of the
classification behind Proposition 5.2 (about 25 GB) are not deposited; `order3/LARGE_DATA.md` describes them.
Everything that `verify_outputs.py` checks without the large files is in the repository.

The list of the 41 self-dual [36,18,8] codes (`36-d8.magma`, from the database of binary self-dual codes of
M. Harada and A. Munemasa; the codes were classified by C. Aguilar Melchor and P. Gaborit) is not redistributed.
The generator matrices used by the programs (`klein/codes/F36_all41.json`, `klein/independent/data/codes36.json`)
were converted from that file. `klein/codes/fetch_36-d8.sh` fetches the file and repeats the conversion.

## Known limitations

Section 7 of each folder's README lists what the recorded outputs do not cover: versions of programs that were not
kept, checks whose original outputs were not kept and were repeated when this repository was assembled, and numbers
that rest on a recorded summary. None of them affects a statement of the paper.

## Licence

Copyright 2026 Jae-Hyun Baek and Jon-Lark Kim.

The programs and data of this repository are released under the Apache License 2.0 (see [`LICENSE`](LICENSE) and
[`NOTICE`](NOTICE)). nauty and Traces are by B. D. McKay and A. Piperno and are not included.
