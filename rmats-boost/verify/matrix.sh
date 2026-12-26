#!/bin/bash
# matrix.sh WORK : baseline vs prototype over options and data shapes, held-out seeds (900+), 4 cases at a time.
# env RMATS (built baseline), RMX (prototype binary). Prints one PASS/FAIL line per case; exit 1 on any FAIL.
set -uo pipefail
W=$(realpath -m "$1"); here=$(cd "$(dirname "$0")" && pwd); export W here; [ ! -e "$W" ] || { echo "$W exists"; exit 3; }; mkdir -p "$W"/{d,r}
mk() { local n=$1; shift; JOBS=1 READ_ARGS="$R" "$here/../generator/make_dataset.sh" "$W/d/$n" "$@" >"$W/d/$n.log" 2>&1 || echo "generator failed: $n"; }
R="" mk paired 300 20000 3 3 901 &  R="--paired 0" mk single 300 30000 2 4 902 &  R="--lib 1" mk first 300 20000 2 2 903 &  R="--lib 2" mk second 300 20000 2 2 904 & wait
R="--varlen 0.5" mk varlen 300 20000 2 2 905 &  R="--novel_junction 0.03 --novel_site 0.03" mk novel 300 20000 2 2 906 &  R="" mk dense 120 40000 2 2 907 --density 3 --overlap 0.6 &  R="" mk onegroup 200 15000 3 0 908 & wait
R="--len 50 --paired 0" mk short 300 20000 5 2 909 &  R="" mk sparse 1500 1500 2 3 910 &  R="" mk n1 300 20000 1 1 911 & wait
one() { local n=$1 d=$2 rl=$3 rt=$4; shift 4; local D=$W/d/$d B=$W/r/$n.b P=$W/r/$n.p g="--b1 $W/d/$d/b1.txt"; [ -s "$D/b2.txt" ] && [ "$(tr -d '\n' <"$D/b2.txt")" ] && g+=" --b2 $D/b2.txt"
  mkdir -p "$B" "$P"; local c="$g --gtf $D/annotation.gtf --readLength $rl -t $rt --nthread 2 $*"
  python3 "$RMATS/rmats.py" $c --od "$B/od" --tmp "$B/tmp" >"$B/log" 2>&1 || { echo "FAIL $n baseline exit"; return; }
  "$RMX" $c --od "$P/od" --tmp "$P/tmp" >"$P/log" 2>&1 || { echo "FAIL $n prototype: $(tail -1 "$P/log")"; return; }
  rm -rf "$B/od/tmp"; if o=$(python3 "$here/../compare/compare_outputs.py" "$B/od" "$P/od" --outcomes "$B"/tmp/*outcomes*.txt "$P/tmp/read_outcomes_by_bam.txt"); then s=PASS; else s=FAIL; fi
  echo "$s $n | $(echo "$o" | head -2 | tr '\n' ' ')"; [ $s = PASS ] || echo "$o" | sed -n 3,6p; }
export -f one
xargs -P 2 -I{} bash -c 'one {}' <<'L' | tee "$W/matrix.txt"
paired paired 101 paired
single_2v4 single 101 single
firststrand first 101 paired --libType fr-firststrand
secondstrand second 101 paired --libType fr-secondstrand
wrong_strand first 101 paired --libType fr-secondstrand
clipping paired 101 paired --allow-clipping
varlen varlen 101 paired --variable-read-length
varlen_clip varlen 101 paired --variable-read-length --allow-clipping
varlen_off varlen 101 paired
anchor8 paired 101 paired --anchorLength 8
anchor3_single single 101 single --anchorLength 3
novelSS novel 101 paired --novelSS
novelSS_limits novel 101 paired --novelSS --mil 20 --mel 300
novel_off novel 101 paired
individual paired 101 paired --individual-counts
statoff paired 101 paired --statoff
cstat05 paired 101 paired --cstat 0.05
dense dense 101 paired
dense_novelSS dense 101 paired --novelSS --allow-clipping --individual-counts
one_group onegroup 101 paired
short50_5v2 short 50 single
sparse_zero sparse 101 paired
one_vs_one n1 101 paired
pairs_as_single paired 101 single
L
n=$(grep -c ^PASS "$W/matrix.txt"); f=$(grep -c ^FAIL "$W/matrix.txt"); echo "matrix: $n passed, $f failed"; [ "$f" = 0 ]
