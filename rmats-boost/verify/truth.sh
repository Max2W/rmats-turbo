#!/bin/bash
# truth.sh WORK : hand-derived truth set through both programs, plus the exhaustive evidence-key check
set -euo pipefail
W=$(realpath -m "$1"); here=$(cd "$(dirname "$0")" && pwd); [ ! -e "$W" ] || { echo "$W exists"; exit 3; }; mkdir -p "$W"/{b,p}; cd "$W"
python3 "$here/../truth/make_truth.py" d; A="--b1 d/b1.txt --b2 d/b2.txt --gtf d/truth.gtf --readLength 20 -t single --statoff"
python3 "$RMATS/rmats.py" $A --od b/od --tmp b/tmp >b/log 2>&1; "$RMX" $A --od p/od --tmp p/tmp >p/log 2>&1
echo -n "baseline  "; python3 "$here/../truth/check_truth.py" d b/od; echo -n "prototype "; python3 "$here/../truth/check_truth.py" d p/od
awk -F'\t' -v OFS='\t' 'NR==2{$2="99,99"}1' p/od/JC.raw.input.SE.txt >x && mv x p/od/JC.raw.input.SE.txt; if python3 "$here/../truth/check_truth.py" d p/od >/dev/null; then echo "FAIL corrupted truth output accepted"; exit 1; else echo "corrupted output rejected: PASS"; fi
g++ -std=c++17 -O2 -fopenmp -w -o lc "$here/../prototype/tests/locate_check.cpp"; ./lc
