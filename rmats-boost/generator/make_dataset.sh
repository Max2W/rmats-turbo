#!/bin/bash
# make_dataset.sh OUT GENES FRAGMENTS N1 N2 SEED [extra gen_annotation args ...] ; env: READ_ARGS, JOBS
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); out=$1 genes=$2 frags=$3 n1=$4 n2=$5 seed=$6; shift 6
mkdir -p "$out"; python3 "$here/gen_annotation.py" --out "$out" --genes "$genes" --n1 "$n1" --n2 "$n2" --seed "$seed" "$@"
n=$((n1+n2)); seq 0 $((n-1)) | xargs -P "${JOBS:-4}" -I{} "${GEN_READS:-$here/gen_reads}" --tx "$out/transcripts.tsv" --weights "$out/weights_{}.f64" --chroms "$out/chroms.tsv" --fragments "$frags" --seed "$seed"0{} --out "$out/s{}.bam" ${READ_ARGS:-}
j() { local s=""; for i in "$@"; do s+="$out/s$i.bam,"; done; echo "${s%,}"; }
j $(seq 0 $((n1-1))) > "$out/b1.txt"; j $(seq $n1 $((n-1))) > "$out/b2.txt"
