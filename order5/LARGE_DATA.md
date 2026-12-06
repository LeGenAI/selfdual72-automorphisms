# Large data files (order 5)

Two files of the census of the residual codes are larger than the 45 MB limit of this repository. They are deposited
at Zenodo, https://doi.org/10.5281/zenodo.24892291, in the archive `order5-census.tar.xz`. Extracted in the root of
the repository (`tar -xJf order5-census.tar.xz`), the archive puts the two files in `order5/data/large/`.
`verify_outputs.py` then checks their size and sha256 and their agreement with the two files named below.

Everything the paper states about the census can be checked without them from `data/census/codes.tsv.xz` and
`data/census/hit_code_index.txt.xz`, which carry the first 16 hex digits of the sha256 of every canonical form.

| File | Size (bytes) | sha256 | Description |
|---|---:|---|---|
| `census_keys.txt.gz` | 87,670,448 | `194d6a07fc9eff5e7f6e673245ceff7fbac9f7d59e4778e28a4d87ed3f90d76a` | The canonical forms of the 607,604 inequivalent residual codes, one per line, sorted (line k is code k of `codes.tsv.xz`). |
| `census_dcanon_all_hits.txt.gz` | 105,544,883 | `1e600c0965d6f30e07a341e210f30ea9c9977e255af1d594149a0604f435410b` | Output of `dcanon` (tag, canonical form, \|Aut\|, number of words of weight 16) for all 742,914 hit lines of the first run, in the order hits[0::4], hits[1::4], hits[2::4], hits[3::4]. |

A canonical form is the reduced echelon form of the relabelled residual code: 21 rows of 56 bits, written as
14-digit hex numbers joined by `.` (see `src/dcanon.cpp`).

Decompressed: `census_keys.txt` has 191,395,260 bytes and sha256
`f0093ba67b11a0d224c1fe5b2a86e3158d8c934d53745caa46db9aa096a824be`; `census_dcanon_all_hits.txt` has 244,801,290 bytes
and sha256 `e556b90908f107226bea6f1765007a5dae8ec48bf3c75abdc189494deaea3aa6`.

## How to regenerate them

The gzip containers will differ byte for byte (gzip stores a time stamp), but the decompressed text is the same;
`verify_outputs.py` accepts a regenerated file if its decompressed text has the sha256 above.

```sh
make
xz -dc data/first_run/hits.jsonl.xz > hits.jsonl
# the four parts used in the original computation: lines 0, 4, 8, ... / 1, 5, 9, ... / ...
for k in 0 1 2 3; do
  awk -v k=$k '(NR - 1) % 4 == k' hits.jsonl > hits_part$k.jsonl
  bin/c5_chain_engine dgens hits_part$k.jsonl gens_part$k.txt     # the 21 generators of each residual code
  bin/dcanon gens_part$k.txt dcanon_part$k.txt                      # canonical form and |Aut|
done
cat dcanon_part0.txt dcanon_part1.txt dcanon_part2.txt dcanon_part3.txt | gzip > census_dcanon_all_hits.txt.gz
cat dcanon_part*.txt | cut -d' ' -f2 | LC_ALL=C sort -u | gzip > census_keys.txt.gz
```

`dcanon` takes about 7 ms per code on an Apple M4 Max, so the four parts take about 90 minutes in total on one
core (they can run in parallel). `scripts/analysis/census.py` is the script that produced `census_keys.txt` and
`census_extremes.json` from the four `dcanon_part*.txt` files and the gate records.
