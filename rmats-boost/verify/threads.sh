#!/bin/bash
# threads.sh BAM_DATA WORK : the chunked BAM reader under stress. Damaged copies must stop with an error and never hang; many thread counts must give identical bytes.
set -uo pipefail
D=$(realpath "$1") W=$(realpath -m "$2"); [ ! -e "$W" ] || exit 3; mkdir -p "$W"; cd "$W"; F=0; IFS=, read -ra X <"$D/b1.txt"; f=${X[0]}
run() { timeout 60 "$RMX" --b1 $1 --gtf "$D/annotation.gtf" --readLength 101 --nthread $2 --statoff --od $3 --tmp $3.tmp >$3.log 2>&1; }
echo "$f" >one.txt; run one.txt 1 ref || F=1; for t in 2 3 4 7 16; do for r in 1 2 3; do run one.txt $t t && diff -rq ref t >/dev/null && diff -q ref.tmp/read_outcomes_by_bam.txt t.tmp/read_outcomes_by_bam.txt >/dev/null || { echo "FAIL threads $t"; F=1; }; rm -rf t t.tmp; done; done
[ $F = 0 ] && echo "PASS 15 runs with 2 to 16 threads equal the 1-thread run"
echo "$W/bad.bam" >bad.txt; n=0; python3 - "$f" <<'P'
import random, sys
random.seed(5); b = open(sys.argv[1], 'rb').read()
for i in range(40):
    c = bytearray(b); p = random.randrange(len(c) - 28)
    if i % 2: c = c[:p]
    else: c[p] ^= 1 << random.randrange(8)
    open('bad%d.bam' % i, 'wb').write(c)
P
for i in $(seq 0 39); do mv bad$i.bam bad.bam; run bad.txt 4 b; r=$?; [ $r = 1 ] && grep -q ERROR b.log || { cmp -l "$f" bad.bam | head -1 | sed "s/^/   case $i rc $r byte /"; n=$((n+1)); }; done
echo "damaged copies: $((40-n)) of 40 stopped with an error"; [ $n = 0 ] || F=1; [ $F = 0 ] && echo "threads: PASS" || echo "threads: FAIL"; exit $F
