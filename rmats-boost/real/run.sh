#!/bin/bash
# run.sh DATA WORK REPEATS OUT.jsonl [extra rmats options] : alternates both programs on one set and compares every table each time.
# env RMATS, RMX, NT (threads, 4). The ENCODE libraries are 2 x 100 reverse-stranded.
set -euo pipefail
D=$(realpath "$1") W=$(realpath -m "$2") N=$3 J=$(realpath -m "$4"); shift 4; here=$(cd "$(dirname "$0")" && pwd); [ ! -e "$W" ] || { echo "$W exists"; exit 3; }; mkdir -p "$W"; L=$(basename "$W")
A="--b1 $D/b1.txt --b2 $D/b2.txt --gtf $D/annotation.gtf --readLength 100 -t paired --libType fr-firststrand --nthread ${NT:-4} $*"
for i in $(seq "$N"); do for p in baseline prototype; do r=$W/$p.$i; mkdir -p "$r/tmp"; export TMPDIR=$r/tmp
  [ $p = baseline ] && c="python3 $RMATS/rmats.py" || c=$RMX; python3 "$here/../bench/measure.py" --json "$J" --label "$L.$p" --log "$r/log" --scratch "$r" -- $c $A --od "$r/od" --tmp "$r/tmp"; rm -rf "$r/od/tmp"; done
  python3 "$here/../compare/compare_outputs.py" "$W/baseline.$i/od" "$W/prototype.$i/od" --outcomes "$W/baseline.$i"/tmp/*outcomes*.txt "$W/prototype.$i/tmp/read_outcomes_by_bam.txt"; [ "$i" = "$N" ] || rm -rf "$W/baseline.$i/tmp"; done
