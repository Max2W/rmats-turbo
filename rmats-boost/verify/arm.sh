#!/bin/bash
# arm.sh MATRIX WORK : builds the prototype for 64-bit ARM Linux, runs it under qemu emulation and compares with the baseline results that
# matrix.sh left in MATRIX. Needs qemu-user-static, the aarch64-linux-gnu g++, gcc and gfortran, and the arm64 libdeflate, GSL and LAPACK packages.
# On Ubuntu libgsl-dev:arm64 replaces the amd64 one, so build the x86 programs first or reinstall libgsl-dev afterwards.
set -uo pipefail
M=$(realpath "$1") W=$(realpath -m "$2"); here=$(cd "$(dirname "$0")" && pwd); [ ! -e "$W" ] || exit 3; mkdir -p "$W"; cp -r "$here/../prototype" "$W/src"; cd "$W"; F=0
make -C src clean >/dev/null; X=aarch64-linux-gnu; make -C src RMATS="$RMATS" CXX=$X-g++ CC=$X-gcc FC=$X-gfortran FLAGS=-O3 SSE= >build.log 2>&1 || { tail build.log; exit 1; }; file src/rmx | cut -d, -f1-2
while read -r n d rt a; do g="--b1 $M/d/$d/b1.txt --b2 $M/d/$d/b2.txt"; qemu-aarch64-static -E LD_LIBRARY_PATH=/usr/$X/lib:/usr/lib/$X-gnu src/rmx $g --gtf $M/d/$d/annotation.gtf --readLength 101 -t $rt --nthread 2 $a --od $n --tmp $n.tmp >$n.log 2>&1 || { echo "FAIL $n $(tail -1 $n.log)"; F=1; continue; }
  o=$(python3 "$here/../compare/compare_outputs.py" "$M/r/$n.b/od" $n) && echo "PASS $n | $(echo "$o" | head -2 | tr '\n' ' ')" || { echo "FAIL $n"; echo "$o" | sed -n 1,5p; F=1; }
done <<'L'
paired paired paired
single_2v4 single single
firststrand first paired --libType fr-firststrand
varlen_clip varlen paired --variable-read-length --allow-clipping
novelSS novel paired --novelSS
individual paired paired --individual-counts
dense_novelSS dense paired --novelSS --allow-clipping --individual-counts
L
[ $F = 0 ] && echo "arm: PASS" || echo "arm: FAIL"; exit $F
