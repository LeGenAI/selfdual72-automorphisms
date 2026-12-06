# Large data for Section 5 (not in the repository)

These files are too large for the repository. The first seven rows of the table below are deposited at Zenodo,
https://doi.org/10.5281/zenodo.24892291, in four archives:

| Archive | Paths under `large_data/` |
|---|---|
| `order3-classes.tar.xz` | `classes.bin` |
| `order3-pairing.tar.xz` | `pairing/` |
| `order3-first-run-out.tar.xz` | `first_run_out/` |
| `order3-classification-run.tar.xz` | `classification_run/` |

Extracted in the root of the repository (`tar -xJf ARCHIVE`), each archive puts its files under `order3/large_data/`
with the paths of the table below. The last three rows of the table are not deposited (see the paragraph after the
table).

The SHA-256 and sizes of the files are listed in [`large_data.sha256`](large_data.sha256) (format
`sha256  size  path`, paths relative to `large_data/`). `verify_outputs.py` checks the checksum of every file it
finds under `large_data/` and runs the checks that need the file. `quick_checks.py` uses only
`large_data/classes.bin`. Everything else in this folder works without large data.

| Path under `large_data/` | Size | SHA-256 | Content |
|---|---|---|---|
| `classes.bin` | 2,504,018,583 bytes | `65bcdda00810d212b4960f9973d78429a983428b407a963cb6a613230f1ddbee` | The list of Proposition 5.2: 26,924,931 records of 93 bytes, one per class of Hermitian self-dual [24,12,8] codes. A code is named by its position in this file |
| `pairing/partner.u32` | 107,699,724 bytes | `cc3c8d75...` | Section 5.2: for each code of the list the index of its conjugate (little-endian uint32) |
| `pairing/reps.u32` | 53,943,264 bytes | `179d84b7...` | The 13,485,816 indices i with i <= partner(i), ascending: the input of the first run |
| `pairing/reps_other.u32` | 53,943,264 bytes | `f534c01f...` | The indices i with i >= partner(i), ascending: the input of the second run |
| `pairing/conj_0.bin` ... `conj_7.bin` | 8 files, about 67 MB each | see `large_data.sha256` | Output of mode `h24conj`: canonical keys of the conjugate codes, 8 shards |
| `first_run_out/00000.txt` ... `06742.txt` | 6,743 files, 738,755,255 bytes in total | per file: columns `bytes` and `sha256` of `data/first_run/first_run_block_totals.tsv` | Raw output of the first run (golay_extend), one file per block |
| `classification_run/round_00k/` (k = 0, 1, 2) | 67 files, 581,745,506 bytes in total | see `large_data.sha256` | Work files of the extension run of Proposition 5.2: `round.json`, the sampling plans `shard_NN.txt` (one line `H id |Mon| quota N matrix` per code of length 22) and the worker logs |
| `classification_input/` | 5 files, sizes not recorded (the WAL file is empty) | see `large_data.sha256` | Input of the extension run: the length-22 codes with minimum weight at least 6, their N and |Mon| (`census.sqlite`, `parents.sqlite`) and the length-22 certificate |
| `classification_tail/` | 27 files, sizes not recorded | see `large_data.sha256` | Exhaustive part of the extension run, for the length-22 codes with |Mon| = 9 and |Mon| >= 12 (inputs, outputs of mode `h24exh`, canonical keys, logs) |
| `length22/union.sqlite` | 25,372,905,472 bytes | `2438ac9937b34171b9935ebd6cd17bd7e8531ac395a44a2b58eb80f9a9083754` | Database of the classification of length 22 (Step 1 of Proposition 5.2), without the five codes added at the end; its certificate is `data/classification/h22_certificate.json` |

The combined hash of the 6,743 raw first-run files, recorded at the end of the run, is
`aa98b6fa8da5d682843b675b7372dbf8d496ecbaaa0b8289cb7c44be11e808e9`: the SHA-256 of the output of
`shasum -a 256 ./*.txt` in the directory of the files. `verify_outputs.py` recomputes it from the table
`first_run_block_totals.tsv`.

The files under `classification_input/`, `classification_tail/` and `length22/` were not on the machine where this
folder was assembled (they had been moved to an external disk), so their checksums are the recorded ones and could not
be checked again. They are not deposited. The list of the 578,446 codes of length 22 itself is in this folder
(`data/classification/h22_codes.txt.xz`). The length-22 program is not in this folder (see README, Known limitations).

## Record format of `classes.bin`

Each record has 93 bytes: the canonical key (16 bytes), |Mon| (uint32, little-endian), the minimum distance (1 byte),
and a 12 x 24 generator matrix with 2 bits per entry (entry e = 24 r + c at byte 21 + e/4, bits 2 (e mod 4) and
2 (e mod 4) + 1; values 0, 1, 2, 3 stand for 0, 1, w, w^2). `data/extract/classes_extract.bin` holds 6,136 of these
records unchanged; `data/extract/segments.tsv` says which.

## Regenerating the files

- `reps.u32` and `reps_other.u32` can be rebuilt from the bitmaps in this folder (the result has the SHA-256 above):

  ```sh
  mkdir -p large_data/pairing
  python3 -I -c "
  import lzma, numpy as np
  for name in ('reps', 'reps_other'):
      b = np.frombuffer(lzma.open('data/pairing/%s_bitmap.bin.xz' % name).read(), np.uint8)
      np.flatnonzero(np.unpackbits(b, bitorder='little')[:26924931]).astype('<u4').tofile('large_data/pairing/%s.u32' % name)
  "
  ```

- `conj_S.bin`, `partner.u32`: from `classes.bin` with `bin/hucensus_conj h24conj --q 2 --fastkey --in
  large_data/classes.bin --out conj_S.bin --shard S --nshards 8` (S = 0..7) and
  `python3 -I scripts/pairing/pair_frobenius.py large_data/classes.bin CONJDIR OUTDIR` (README, section 4). The
  output depends only on `classes.bin`.
- `first_run_out/`: the first run of README section 4 (`scripts/first_run/master.sh`, 2,246 core-hours). The output
  depends only on `classes.bin` and `reps.u32`, except the last field (seconds) of each line. Single blocks can be
  rerun and compared with the columns of `first_run_block_totals.tsv` other than the time and checksum.
- `classes.bin` and `classification_run/`: the extension run of README section 4, from the length-22 codes of
  `classification_input/`. The run samples at random (the sampling plans are fixed by `--seed-base`), and the order
  of the records in `classes.bin` depends on the order in which the workers report. A complete run gives the same
  26,924,931 canonical keys with the same |Mon|, but possibly in another order and with other generator matrices, so the
  indices used in this folder refer to the file listed above.
- `classification_input/`, `classification_tail/`, `length22/`: from the classification of length 22, whose program
  is not part of this folder.
