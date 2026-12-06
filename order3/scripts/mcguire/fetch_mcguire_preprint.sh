#!/bin/sh
# Fetch version 1 of McGuire's preprint (reference [M] of the paper) and convert it to text, for the comparison of
# its Tables 2 and 3 with our list (verify_outputs.py).  The preprint is not redistributed here.
#
#   sh scripts/mcguire/fetch_mcguire_preprint.sh      (from the folder order3/; needs curl, shasum, pdftotext)
#
# Writes external/mcguire_2612.00471v1.pdf and external/mcguire_2612.00471v1.txt.  The SHA-256 below is that of
# the copy used for the paper (downloaded 5 December 2026).  The text was made with pdftotext -layout (poppler
# 26.04.0); other versions may space the columns differently, which does not matter for the comparison.
set -e
cd "$(dirname "$0")/../.."
URL=https://hexagonmath.org/pdf/2612.00471v1
SHA=c1c6bba92f5532465d3bef07b941edf75a340faf9f7fbf90f4ec1c1cc671db5c
mkdir -p external
curl -fL -o external/mcguire_2612.00471v1.pdf "$URL"
echo "$SHA  external/mcguire_2612.00471v1.pdf" | shasum -a 256 -c -
pdftotext -layout external/mcguire_2612.00471v1.pdf external/mcguire_2612.00471v1.txt
echo "now run: python3 -I verify_outputs.py"
