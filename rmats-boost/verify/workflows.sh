#!/bin/bash
# workflows.sh DATA WORK : prep/inte/post, stat rerun, fixed event set, comparator corruption tests, damaged inputs (both programs).
set -uo pipefail
D=$(realpath "$1") W=$(realpath -m "$2"); here=$(cd "$(dirname "$0")" && pwd); [ ! -e "$W" ] || { echo "$W exists"; exit 3; }; mkdir -p "$W"; cd "$W"; F=0
A="--gtf $D/annotation.gtf --readLength 101 -t paired --nthread 2"; G="--b1 $D/b1.txt --b2 $D/b2.txt"; CMP="python3 $here/../compare/compare_outputs.py"
base() { timeout ${LIMIT:-600} python3 "$RMATS/rmats.py" "$@"; }
say() { printf '%-9s %-44s %s\n' "$1" "$2" "${3:-}"; [ "$1" = FAIL ] && F=1; :; }
eq() { local o; if o=$($CMP "$2" "$3"); then say PASS "$1"; else say FAIL "$1" "$(echo "$o" | sed -n 3p)"; fi; }
mkdir b p; base $G $A --od b/od --tmp b/tmp >b/log 2>&1; $RMX $G $A --od p/od --tmp p/tmp >p/log 2>&1; rm -rf b/od/tmp; eq "both" b/od p/od
# --- independent prep jobs, integrity check, post
IFS=, read -ra X <<<"$(cat "$D/b1.txt"),$(cat "$D/b2.txt")"; mkdir bs ps; i=0
for x in "${X[@]}"; do echo "$x" >one$i.txt; mkdir bt$i; base --b1 one$i.txt $A --task prep --od bo$i --tmp bt$i >bs/prep$i 2>&1; $RMX --b1 one$i.txt $A --task prep --od po$i --tmp ps/st >ps/prep$i 2>&1 & i=$((i+1)); done; wait
mkdir bs/tmp; for t in bt*; do for f in $t/*.rmats; do cp "$f" bs/tmp/${t}_$(basename "$f"); done; done
base $G $A --task inte --od bs/oi --tmp bs/tmp >bs/inte 2>&1 && say PASS "baseline inte accepts complete prep" "$(tail -1 bs/inte)" || say FAIL "baseline inte"
base $G $A --task post --od bs/od --tmp bs/tmp >bs/post 2>&1; rm -rf bs/od/tmp; $RMX $G $A --task post --od ps/od --tmp ps/st >ps/post 2>&1
eq "baseline split == baseline both" b/od bs/od; eq "prototype split == baseline both" b/od ps/od
# --- statistics only, twice (idempotent), and fixed event set
mkdir bst pst; cp b/od/*raw.input* b/od/fromGTF.??.txt b/od/fromGTF.???.txt b/od/fromGTF.????.txt bst/ 2>/dev/null; cp bst/* pst/
base --od bst --tmp bstt --task stat --nthread 2 >bst.log 2>&1; $RMX --od pst --tmp pstt --task stat --nthread 2 >pst.log 2>&1; rm -rf bst/tmp; eq "stat rerun" bst pst
base $G $A --statoff --individual-counts --od bu --tmp but >bu.log 2>&1; rm -rf bu/tmp; cp -r bu pu
base --od bu --tmp but2 --task stat --nthread 2 >>bu.log 2>&1; $RMX --od pu --tmp put2 --task stat --nthread 2 >pu.log 2>&1; rm -rf bu/tmp; eq "stat on unfiltered counts, with parts" bu pu
mkdir fes; for c in SE MXE A3SS A5SS RI; do awk 'NR==1||NR%3==0' b/od/fromGTF.$c.txt >fes/fromGTF.$c.txt; done
mkdir bf pf; base $G $A --fixed-event-set fes --od bf/od --tmp bf/tmp >bf/log 2>&1; $RMX $G $A --fixed-event-set "$W/fes" --od pf/od --tmp pf/tmp >pf/log 2>&1; rm -rf bf/od/tmp; eq "fixed event set" bf/od pf/od
$RMX $G $A --count-mode index --od pi/od --tmp pi/tmp >/dev/null 2>&1 || { mkdir pi; $RMX $G $A --count-mode index --od pi/od --tmp pi/tmp >/dev/null; }; $CMP p/od pi/od --require-bytes --quiet && say PASS "indexed counting gives identical bytes" || say FAIL "indexed counting"
mkdir t1; $RMX $G ${A/--nthread 2/--nthread 1} --od t1/od --tmp t1/tmp >/dev/null; mkdir t4; $RMX $G ${A/--nthread 2/--nthread 4} --od t4/od --tmp t4/tmp >/dev/null; $CMP t1/od t4/od --require-bytes --quiet && say PASS "1 vs 4 threads give identical bytes" || say FAIL "threads"
# --- the comparator must reject deliberately corrupted results
cor() { rm -rf c; cp -r p/od c; python3 - "$2" <<<"$3"; if $CMP b/od c >c.log; then say FAIL "corruption not caught: $1"; else say PASS "corruption caught: $1" "$(sed -n 3p c.log | cut -c1-110)"; fi; }
H='import sys;p="c/"+sys.argv[1];L=open(p).read().split("\n");f=L[5].split("\t");'; T='L[5]="\t".join(f);open(p,"w").write("\n".join(L))'
cor "one count +1" JC.raw.input.SE.txt "$H"'v=f[1].split(",");v[0]=str(int(v[0])+1);f[1]=",".join(v);'"$T"
cor "one coordinate +1" fromGTF.SE.txt "$H"'f[5]=str(int(f[5])+1);'"$T"
cor "one PSI changed" SE.MATS.JC.txt "$H"'i=L[0].split("\t").index("IncLevel1");f[i]="0.123,"+f[i].split(",",1)[1];'"$T"
cor "one p-value x1.01" SE.MATS.JC.txt "$H"'i=L[0].split("\t").index("PValue");k=[n for n,l in enumerate(L[1:-1],1) if .001<float(l.split("\t")[i])<.9][0];f=L[k].split("\t");f[i]=str(float(f[i])*1.01);L[k]="\t".join(f);open(p,"w").write("\n".join(L))'
cor "one row dropped" SE.MATS.JCEC.txt "$H"'del L[5];open(p,"w").write("\n".join(L))'
cor "one row duplicated" SE.MATS.JCEC.txt "$H"'L.insert(5,L[5]);open(p,"w").write("\n".join(L))'
cor "two IDs swapped" fromGTF.SE.txt "$H"'g=L[6].split("\t");f[0],g[0]=g[0],f[0];L[6]="\t".join(g);'"$T"
cor "file truncated mid row" SE.MATS.JC.txt "$H"'s="\n".join(L);open(p,"w").write(s[:len(s)//2])'
cor "groups swapped" SE.MATS.JC.txt "$H"'h=L[0].split("\t");a=h.index("IncLevel1");f[a],f[a+1]=f[a+1],f[a];'"$T"
cor "file missing" SE.MATS.JC.txt 'import os;os.remove("c/SE.MATS.JC.txt")'
# --- damaged or inconsistent inputs. A program is safe if it exits non-zero; SILENT means exit 0.
dam() { local n=$1 cmdb=$2 cmdp=$3 rb rp; eval "$cmdb" >db.log 2>&1; rb=$?; eval "$cmdp" >dp.log 2>&1; rp=$?; local sb="stops($rb)" sp="stops($rp)"; [ $rb = 0 ] && sb="SILENT(0)"; [ $rb = 124 ] && sb="HANGS"; [ $rp = 0 ] && sp="SILENT(0)"; [ $rp = 0 ] && F=1; printf 'INPUT     %-44s baseline=%-11s prototype=%-11s\n   baseline says: %s\n   prototype says: %s\n' "$n" "$sb" "$sp" "$(grep -vi '^$\|done\|^gtf:\|count' db.log | tail -1 | cut -c1-130)" "$(grep ERROR dp.log | tail -1 | sed "s#$W/##g;s#$D/##g" | cut -c1-130)"; rm -rf zb zp; mkdir zb zp; }
rm -rf zb zp; mkdir zb zp; f=${X[0]}
both() { echo "base $1 $2 --od zb/od --tmp zb/tmp"; }
echo "$W/nothere.bam,${X[1]}" >m1.txt; dam "BAM does not exist" "base --b1 m1.txt --b2 $D/b2.txt $A --od zb/od --tmp zb/tmp" "$RMX --b1 m1.txt --b2 $D/b2.txt $A --od zp/od --tmp zp/tmp"
head -c $(( $(stat -c %s "$f") / 2 )) "$f" >trunc.bam; echo "$W/trunc.bam,${X[1]}" >m2.txt; dam "BAM truncated to half" "base --b1 m2.txt --b2 $D/b2.txt $A --od zb/od --tmp zb/tmp" "$RMX --b1 m2.txt --b2 $D/b2.txt $A --od zp/od --tmp zp/tmp"
head -c $(( $(stat -c %s "$f") - 28 )) "$f" >noeof.bam; echo "$W/noeof.bam,${X[1]}" >m3.txt; dam "BAM without its end marker" "base --b1 m3.txt --b2 $D/b2.txt $A --od zb/od --tmp zb/tmp" "$RMX --b1 m3.txt --b2 $D/b2.txt $A --od zp/od --tmp zp/tmp"
P="--task post"
cp -r bs/tmp zbt; cp -r ps/st zpt; r=$(ls zbt/*.rmats | head -1); s=$(ls zpt/*.rmx | head -1); rm "$r" "$s"; dam "one prep file missing" "base $G $A $P --od zb/od --tmp zbt" "$RMX $G $A $P --od zp/od --tmp zpt"
dam "one prep file missing, --task inte" "base $G $A --task inte --od zb/od --tmp zbt" "$RMX $G $A $P --od zp/od --tmp zpt"; rm -rf zbt zpt
cp -r bs/tmp zbt; cp -r ps/st zpt; r=$(ls zbt/*.rmats | head -1); s=$(ls zpt/*.rmx | head -1); truncate -s $(( $(stat -c %s "$r") / 2 )) "$r"; truncate -s $(( $(stat -c %s "$s") / 2 )) "$s"; dam "one prep file cut in half" "base $G $A $P --od zb/od --tmp zbt" "$RMX $G $A $P --od zp/od --tmp zpt"; rm -rf zbt zpt
cp -r bs/tmp zbt; cp -r ps/st zpt; r=$(ls zbt/*.rmats | head -1); s=$(ls zpt/*.rmx | head -1); cp "$r" zbt/copy.rmats; cp "$s" zpt/copy.rmx; dam "one prep file duplicated" "base $G $A $P --od zb/od --tmp zbt" "$RMX $G $A $P --od zp/od --tmp zpt"; rm -rf zbt zpt
grep -v 'transcript_id "ENST0000000000[1-9]"' "$D/annotation.gtf" >other.gtf; AO=${A/$D\/annotation.gtf/other.gtf}; cp -r bs/tmp zbt; cp -r ps/st zpt; dam "post uses a different GTF than prep" "base $G $AO $P --od zb/od --tmp zbt" "$RMX $G $AO $P --od zp/od --tmp zpt"
awk '{match($0,/ENST0*[0-9]+/); n=substr($0,RSTART+RLENGTH-2,2)+0; if(n%5!=0)print}' "$D/annotation.gtf" >fewer.gtf; AF=${A/$D\/annotation.gtf/fewer.gtf}; LIMIT=20 dam "post uses a GTF with fewer transcripts" "base $G $AF $P --od zb/od --tmp zbt" "$RMX $G $AF $P --od zp/od --tmp zpt"
dam "post uses another --anchorLength than prep" "base $G $A $P --anchorLength 10 --od zb/od --tmp zbt" "$RMX $G $A $P --anchorLength 10 --od zp/od --tmp zpt"; 
dam "post uses another --readLength than prep" "base $G ${A/101/90} $P --od zb/od --tmp zbt" "$RMX $G ${A/101/90} $P --od zp/od --tmp zpt"; rm -rf zbt zpt
cp "$f" chg.bam; echo "$W/chg.bam,${X[1]}" >m4.txt; H4="--b1 m4.txt --b2 $D/b2.txt"; mkdir q; base $H4 $A --task prep --od q/bo --tmp q/bt >/dev/null 2>&1; $RMX $H4 $A --task prep --od q/po --tmp q/pt >/dev/null; cp "${X[3]}" chg.bam; dam "BAM replaced after prep" "base $H4 $A $P --od zb/od --tmp q/bt" "$RMX $H4 $A $P --od zp/od --tmp q/pt"
mkdir st2; cp bst/*raw.input* bst/fromGTF* st2/; sed -i '3s/\t[0-9,]*$//' st2/JC.raw.input.SE.txt; cp -r st2 st3; dam "count table row cut short, --task stat" "base --od st2 --tmp zb/t --task stat" "$RMX --od st3 --tmp zp/t --task stat"
[ $F = 0 ] && echo "workflows: PASS" || echo "workflows: FAIL"; exit $F
