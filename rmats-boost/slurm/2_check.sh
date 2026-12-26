#!/bin/bash
# bash 2_check.sh RUN_ROOT : pass/fail decision. Writes compare.private.txt (may name genes; keep local) and summary.share.json (aggregates only).
set -uo pipefail
R=$(realpath "$1"); source "$R/config.private.sh"; export PATH="$ENV_PREFIX/bin:$PATH"; P="$R/compare.private.txt"; : >"$P"; F=0; no() { echo "FAIL $*"; F=1; }
[ -e "$R/summary.share.json" ] && { echo "FAIL this run was already checked; remove summary.share.json to repeat"; exit 1; }
[ "$(sha256sum "$KIT/prototype/rmx" "$RMATS_SRC"/rMATS_C/rMATSexe | awk '{print $1}')" = "$(cat "$R/binaries.sha256")" ] || no "programs changed since submission"
J=(post); for r in $(seq 0 $((REPEATS - 1))); do J+=(baseline.$r prototype.$r); done; n=$(cat "$R/b1.txt" "$R/b2.txt" | tr , '\n' | grep -c .); for i in $(seq 1 "$n"); do J+=(prep.$i); done
for j in "${J[@]}"; do [ -f "$R/jobs/$j/DONE" ] || no "job $j is missing or incomplete"; done
while read -r _ s m p; do [ "$(stat -Lc '%s %Y' "$p")" = "$s $m" ] || no "an input file changed since submission"; done <"$R/inputs.private.txt"
[ $F = 0 ] || { echo "OVERALL FAIL (nothing was compared; run this again once every job has completed)"; exit 1; }
find "$R"/jobs/*/od "$R"/jobs/post/[bp]o -name '*.txt' ! -newer "$R/started" | grep -q . && no "stale output files"
  cmp() { echo "== $1" >>"$P"; python3 "$KIT/compare/compare_outputs.py" "$2" "$3" ${4:-} >>"$P" 2>&1 && echo "PASS $1" || no "$1"; }
  for r in $(seq 1 $((REPEATS - 1))); do cmp "baseline repeat $r equals repeat 0 (bytes)" "$R/jobs/baseline.0/od" "$R/jobs/baseline.$r/od" --require-bytes; cmp "prototype repeat $r equals repeat 0 (bytes)" "$R/jobs/prototype.0/od" "$R/jobs/prototype.$r/od" --require-bytes; done
  cmp "prototype equals baseline" "$R/jobs/baseline.0/od" "$R/jobs/prototype.0/od"; cmp "baseline split equals baseline combined" "$R/jobs/baseline.0/od" "$R/jobs/post/bo"; cmp "prototype split equals baseline combined" "$R/jobs/baseline.0/od" "$R/jobs/post/po"
python3 "$KIT/slurm/summary.py" "$R" $F && echo "aggregate summary: $R/summary.share.json (read it before you share it)" || F=1
[ $F = 0 ] && echo "OVERALL PASS" || echo "OVERALL FAIL"; exit $F
