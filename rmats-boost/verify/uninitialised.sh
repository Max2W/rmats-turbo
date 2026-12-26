#!/bin/bash
# uninitialised.sh WORK RAW_INPUT_FILE : fills the optimiser's work array of the baseline statistics program with known values and
# counts how many p-values move. env RMATS = built baseline. RAW_INPUT_FILE = any <JC|JCEC>.raw.input.<class>.txt with tested rows.
set -euo pipefail
W=$(realpath -m "$1") in=$(realpath "$2") S=$RMATS/rMATS_C; [ ! -e "$W" ] || exit 3; mkdir -p "$W"; cd "$W"
for f in lbfgsb linpack timer; do gfortran -c -O2 -o $f.o "$S/lbfgs_scipy/$f.f"; done
for v in none 0 1 1e5; do
  if [ $v = none ]; then cp "$S/src/util.c" util.c; else sed "s/strcpy(task,\"START\");/for (int q=0;q<2*m*n+5*n+11*m*m+8*m;q++) wa[q]=$v; strcpy(task,\"START\");/" "$S/src/util.c" >util.c; fi
  gcc -O2 -msse2 -funroll-loops -fopenmp -w -I"$S/include" -I"$S" -o exe_$v "$S/src/main.c" "$S/src/myfunc.c" util.c ./*.o -lgsl -lgslcblas -llapack -lblas -lgfortran -lm
  ./exe_$v -i "$in" -t 4 -o out_$v -c 0.0001 >/dev/null
done
python3 - <<'P'
r = [l.split('\t')[-1].strip() for l in open('out_none')][1:]
for v in ('0', '1', '1e5'):
    q = [l.split('\t')[-1].strip() for l in open('out_' + v)][1:]; d = [abs(float(a) - float(b)) / max(float(a), float(b)) for a, b in zip(r, q) if a != b and max(float(a), float(b)) > 0]
    print('work array filled with %s: %d of %d p-values differ, largest relative difference %.2g' % (v, len(d), len(r), max(d, default=0)))
P
