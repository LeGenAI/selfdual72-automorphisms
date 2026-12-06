#!/bin/sh
# Fetches the list of the 41 self-dual [36,18,8] codes and converts it to the two formats read by the programs.
#
# Source: the database of self-dual codes of M. Harada and A. Munemasa (index of the binary self-dual codes:
# https://www.math.is.tohoku.ac.jp/~mharada/research/codes/sd2.htm), file 36-d8.magma (Magma format). The file is not
# redistributed here. The sha256 below is that of the copy used for the computations of the paper.
#
# Usage (from any directory): sh codes/fetch_36-d8.sh
# Writes codes/external/36-d8.magma and checks that the conversions reproduce
#   codes/F36_all41.json              (read by the first program, production/; written by codes/parse36.py)
#   independent/data/codes36.json     (read by the second program, independent/; written by independent/parse_codes.py)
# If the file is already in codes/external/, it is not downloaded again.
set -e
cd "$(dirname "$0")"
URL="https://www.math.is.tohoku.ac.jp/~munemasa/research/codes/data/2/36-d8.magma"
SHA="99bbea0888876c6347bdd957c001c96d7ce9967b60a1ecafb79661320ac35c6b"
sha() { if command -v shasum >/dev/null; then shasum -a 256 "$1"; else sha256sum "$1"; fi | awk '{print $1}'; }
mkdir -p external
[ -s external/36-d8.magma ] || curl -fsSL -o external/36-d8.magma "$URL"
got=$(sha external/36-d8.magma)
if [ "$got" != "$SHA" ]; then
  echo "36-d8.magma: sha256 $got differs from the expected $SHA" >&2
  echo "(the file may have been reformatted; the conversions below still check the codes themselves)" >&2
fi
python3 -I -B parse36.py external/36-d8.magma external/F36_all41.json
python3 -I -B ../independent/parse_codes.py external/36-d8.magma external/codes36.json > external/parse_codes.log
ok=1
[ "$(sha external/F36_all41.json)" = "$(sha F36_all41.json)" ] && echo "F36_all41.json: identical" || { echo "F36_all41.json: DIFFERENT"; ok=0; }
[ "$(sha external/codes36.json)" = "$(sha ../independent/data/codes36.json)" ] && echo "codes36.json: identical" || { echo "codes36.json: DIFFERENT"; ok=0; }
[ $ok = 1 ]
