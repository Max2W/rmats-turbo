#!/bin/bash
# fastq.sh S1.txt S2.txt GTF STAR_INDEX READLEN WORK : FASTQ input through STAR with both programs, one-pass comparison of every table. env RMATS, RMX, NT.
set -euo pipefail
S1=$(realpath "$1") S2=$(realpath "$2") G=$(realpath "$3") I=$(realpath "$4") L=$5 W=$(realpath -m "$6"); here=$(cd "$(dirname "$0")" && pwd); [ ! -e "$W" ] || exit 3; mkdir -p "$W"
A="--s1 $S1 --s2 $S2 --gtf $G --bi $I --readLength $L -t paired --nthread ${NT:-4}"
python3 "$here/../bench/measure.py" --json "$W/fastq.jsonl" --label fastq.baseline --log "$W/b.log" -- python3 "$RMATS/rmats.py" $A --od "$W/b" --tmp "$W/bt"; rm -rf "$W/b/tmp"
python3 "$here/../bench/measure.py" --json "$W/fastq.jsonl" --label fastq.prototype --log "$W/p.log" -- "$RMX" $A --od "$W/p" --tmp "$W/pt"; grep align "$W/p.log"
python3 "$here/../compare/compare_outputs.py" "$W/b" "$W/p"; diff <(grep -v / "$W"/bt/*outcomes*.txt) <(grep -v / "$W/pt/read_outcomes_by_bam.txt") && echo "read outcomes equal"
