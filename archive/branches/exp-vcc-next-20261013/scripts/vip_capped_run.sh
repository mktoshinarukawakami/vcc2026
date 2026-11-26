#!/bin/bash
# Used as: systemd-run --user --scope -p MemoryMax=20G -p MemorySwapMax=0 -p OOMPolicy=continue -- scripts/vip_capped_run.sh Rscript ...
# runs "$@" under /usr/bin/time -v inside the current (capped) scope, then dumps the scope's cgroup counters.
# A 1 s sampler records the peak of memory.stat anon (process memory) and file (page cache, e.g. the RDS read),
# because memory.peak counts both.
cg=/sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup)
smp=$(mktemp)
( amax=0; fmax=0; while :; do
    read a f < <(awk '$1=="anon"{a=$2} $1=="file"{f=$2} END{print a, f}' $cg/memory.stat)
    [ "$a" -gt "$amax" ] && amax=$a; [ "$f" -gt "$fmax" ] && fmax=$f
    echo "$amax $fmax" > $smp; sleep 1
  done ) &
spid=$!
/usr/bin/time -v "$@"; ec=$?
kill $spid 2>/dev/null; wait $spid 2>/dev/null
echo "CGROUP=$cg"
echo "memory.max=$(cat $cg/memory.max) memory.swap.max=$(cat $cg/memory.swap.max)"
echo "memory.peak=$(cat $cg/memory.peak) memory.swap.peak=$(cat $cg/memory.swap.peak) memory.current=$(cat $cg/memory.current)"
echo "sampled_1s_peak anon=$(cut -d' ' -f1 $smp) file=$(cut -d' ' -f2 $smp)"
echo "memory.events: $(tr '\n' ' ' < $cg/memory.events)"
rm -f $smp
echo "EXIT=$ec"
exit $ec
