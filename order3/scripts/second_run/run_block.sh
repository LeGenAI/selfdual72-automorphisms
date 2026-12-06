#!/bin/sh
# One block of the second (independent) complete order-3 search:
# entries B*BS .. (B+1)*BS-1 of reps_other.u32, program order3_check (default path).
# A finished block is out/BBBBB.txt, one line "index N_ab N_abc" per class; it is never redone.
# The per-class diagnostics on standard error are reduced to one line per block in logs/blocks.log.
B=$1; BS=${BS:-2000}
out=out/$(printf %05d "$B").txt
[ -s "$out" ] && exit 0
# Optional file SKIP_BELOW (one number): blocks below it are left to another machine.
[ -s SKIP_BELOW ] && [ "$B" -lt "$(cat SKIP_BELOW)" ] && exit 0
# Optional file SKIP_ABOVE (one number): blocks above it are left to another machine.
[ -s SKIP_ABOVE ] && [ "$B" -gt "$(cat SKIP_ABOVE)" ] && exit 0
# The last block is shorter: the program rejects a range that runs past the end of the list.
N=$(( $(stat -f %z reps_other.u32) / 4 )); to=$((B*BS+BS)); [ "$to" -gt "$N" ] && to=$N
./order3_check --classes classes.bin --list reps_other.u32 --from $((B*BS)) --to "$to" > tmp/$B.part 2> tmp/$B.err
rc=$?
if [ $rc -eq 0 ]; then
  sec=$(sed -n 's/.* seconds=\([0-9.]*\) .*/\1/p' tmp/$B.err | awk '{s+=$1} END {printf "%.1f", s}')
  n=$(wc -l < tmp/$B.part | tr -d ' ')
  mv tmp/$B.part "$out"; rm -f tmp/$B.err
  echo "$(date +%F_%T) block $B done classes=$n seconds=$sec host=$(hostname -s)" >> logs/blocks.log
  if awk '$2 != 0 || $3 != 0 {f=1} END {exit !f}' "$out"; then echo "$(date +%F_%T) block $B HIT" >> logs/hits.log; fi
else
  echo "$(date +%F_%T) block $B failed rc=$rc" >> logs/errors.log
fi
