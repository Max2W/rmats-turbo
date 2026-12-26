#!/bin/bash
# models.sh DATA WORK [DATA_1v1] : options that hand work to other programs or filter events. Results must be byte-identical.
# env RMATS, RMX; needs Rscript with PAIRADISE and Darts (see install_r_deps.R in rMATS-turbo). DATA has equal group sizes.
set -uo pipefail
D=$(realpath "$1") W=$(realpath -m "$2") N1=${3:+$(realpath "$3")}; here=$(cd "$(dirname "$0")" && pwd); [ ! -e "$W" ] || exit 3; mkdir -p "$W"; cd "$W"; F=0
one() { local n=$1 d=$2; shift 2; local c="--b1 $d/b1.txt --b2 $d/b2.txt --gtf $d/annotation.gtf --readLength 101 -t paired --nthread 2 $*"; mkdir -p $n.b $n.p
  python3 "$RMATS/rmats.py" $c --od $n.b/od --tmp $n.b/tmp >$n.b/log 2>&1 || { echo "FAIL $n baseline"; F=1; return; }; rm -rf $n.b/od/tmp
  "$RMX" $c --od $n.p/od --tmp $n.p/tmp >$n.p/log 2>&1 || { echo "FAIL $n prototype $(tail -1 $n.p/log)"; F=1; return; }; chk $n; }
chk() { local o; if o=$(python3 "$here/../compare/compare_outputs.py" $1.b/od $1.p/od $REQ); then echo "PASS $1 | $(echo "$o" | head -1)"; else echo "FAIL $1"; echo "$o" | sed -n 1,6p; F=1; fi; }
REQ=--require-bytes; one paired_model "$D" --paired-stats; one darts "$D" --darts-model; one darts_cutoff "$D" --darts-model --darts-cutoff 0.1
[ -n "$N1" ] && one darts_no_replicates "$N1" --darts-model && one paired_one_pair "$N1" --paired-stats
one imbalance_statoff "$D" --imbalance-ratio 2 --individual-counts --statoff; REQ=; one imbalance "$D" --imbalance-ratio 2 --individual-counts; one imbalance_1_3 "$D" --imbalance-ratio 1.3 --individual-counts --novelSS
one parts "$D" --individual-counts --statoff; for m in "--imbalance-ratio 2 --individual-counts" "--paired-stats" "--darts-model" "--statoff --imbalance-ratio 1.5 --individual-counts"; do n=stat_$(echo $m | tr -dc 'a-z0-9'); mkdir $n.b $n.p; cp -r parts.b/od $n.b/od; cp -r parts.b/od $n.p/od
  python3 "$RMATS/rmats.py" --task stat --od $n.b/od --tmp $n.b/tmp --nthread 2 $m >$n.b/log 2>&1; rm -rf $n.b/od/tmp; "$RMX" --task stat --od $n.p/od --tmp $n.p/tmp --nthread 2 $m >$n.p/log 2>&1; chk $n; done
[ $F = 0 ] && echo "models: PASS" || echo "models: FAIL"; exit $F
