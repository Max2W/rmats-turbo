#!/bin/bash
# split.sh DATA WORK : one prep job per BAM, then post, with both programs; compares the tables with each other. env RMATS, RMX, NT.
set -euo pipefail
D=$(realpath "$1") W=$(realpath -m "$2"); here=$(cd "$(dirname "$0")" && pwd); [ ! -e "$W" ] || exit 3; mkdir -p "$W/bt" "$W/pt"; J=$W/split.jsonl
A="--gtf $D/annotation.gtf --readLength 100 -t paired --libType fr-firststrand --nthread ${NT:-4}"; i=0
m() { python3 "$here/../bench/measure.py" --json "$J" --label "$1" --log "$W/$1.log" -- "${@:2}"; }
for x in $(tr ',' ' ' <"$D/b1.txt") $(tr ',' ' ' <"$D/b2.txt"); do i=$((i+1)); echo "$x" >"$W/one.$i"; m prep$i.baseline python3 "$RMATS/rmats.py" --b1 "$W/one.$i" $A --task prep --od "$W/bo" --tmp "$W/bt"; m prep$i.prototype "$RMX" --b1 "$W/one.$i" $A --task prep --od "$W/po" --tmp "$W/pt"; done
G="--b1 $D/b1.txt --b2 $D/b2.txt"; m post.baseline python3 "$RMATS/rmats.py" $G $A --task post --od "$W/bo" --tmp "$W/bt"; m post.prototype "$RMX" $G $A --task post --od "$W/po" --tmp "$W/pt"
du -cb "$W"/bt/*.rmats | tail -1; du -cb "$W"/pt/*.rmx | tail -1; rm -rf "$W/bo/tmp"; python3 "$here/../compare/compare_outputs.py" "$W/bo" "$W/po"
