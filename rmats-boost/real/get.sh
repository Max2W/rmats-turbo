#!/bin/bash
# get.sh SET DIR : downloads one set of public ENCODE BAM files (18 to 25 GB) and GENCODE v29, checks MD5 sums, and writes b1.txt, b2.txt and annotation.gtf.
set -euo pipefail
T=$(cd "$(dirname "$0")" && pwd)/data.tsv; mkdir -p "$2"; cd "$2"
awk -F'\t' -v s="$1" 'NR>1 && ($1==s || $1=="annotation"){print $3, $5, $8}' "$T" | xargs -P 4 -L 1 bash -c 'f=$0.${2##*.}; curl -sS --fail --retry 8 -C - -o "$f" "$2"; echo "$1  $f" | md5sum -c'
gunzip -c ENCFF159KBI.gz >annotation.gtf
for g in 1 2; do awk -F'\t' -v s="$1" -v g=$g -v d="$PWD" '$1==s && $2==g{printf "%s%s/%s.bam", n++?",":"", d, $3}' "$T" >b$g.txt; done
