#!/bin/sh
# One block of the complete order-3 search: representatives B*BS .. (B+1)*BS-1 of reps.u32.
# A finished block is out/BBBBB.txt (one line per class, see --brief in golay_extend.cpp); it is never redone.
B=$1; BS=${BS:-2000}
out=out/$(printf %05d "$B").txt
[ -s "$out" ] && exit 0
./golay_extend --classes classes.bin --list reps.u32 --from $((B*BS)) --to $((B*BS+BS)) --order --brief > tmp/$B.part 2> tmp/$B.err
rc=$?
if [ $rc -eq 0 ]; then mv tmp/$B.part "$out"; rm -f tmp/$B.err; echo "$(date +%F_%T) block $B done" >> logs/master.log
else echo "$(date +%F_%T) block $B failed rc=$rc" >> logs/errors.log; fi
if grep -q '^HIT' "$out" 2>/dev/null; then echo "$(date +%F_%T) block $B HIT" >> logs/hits.log; fi
