#!/bin/sh
# Build the order-3 programs and run the quick checks (Section 5 of the paper).
#
#   sh run_quick_checks.sh              build, quick checks (about 3 minutes including the build)
#   sh run_quick_checks.sh --extended   build, quick checks, then the long controls (several core-hours)
#
# Prints PASS/FAIL per check and exits nonzero if any check fails.  Set NAUTY_PREFIX if nauty is not installed
# under /opt/homebrew (see Makefile).  Needs clang++, make, patch, python3 with numpy.
cd "$(dirname "$0")" || exit 2
export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
start=$(date +%s)
if nice -n 10 make -s ${NAUTY_PREFIX:+NAUTY_PREFIX="$NAUTY_PREFIX"} all >/dev/null; then
  echo "PASS build: golay_extend order3_check cubic72_fc hucensus hucensus_conj random_collector ($(( $(date +%s) - start )) s)"
else
  echo "FAIL build (run make to see the error)"
  exit 1
fi
python3 -I quick_checks.py "$@"
rc=$?
echo "total time: $(( $(date +%s) - start )) s"
exit $rc
