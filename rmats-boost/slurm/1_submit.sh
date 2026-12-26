#!/bin/bash
# bash 1_submit.sh config.sh : checks the inputs, creates RUN_ROOT and submits the jobs. LOCAL=1 runs them here without Slurm.
set -euo pipefail
export KIT=$(cd "$(dirname "$0")/.." && pwd); cfg=$(realpath "$1"); source "$cfg"; bad() { echo "FAIL $*" >&2; exit 1; }
[ ! -e "$RUN_ROOT" ] || bad "RUN_ROOT exists; choose a fresh directory: $RUN_ROOT"
[ -x "$KIT/prototype/rmx" ] && [ -f "$RMATS_SRC/rMATS_C/rMATSexe" ] || bad "run 0_setup.sh first"
[ -s "$GTF" ] || bad "GTF missing or empty"; [ "$(head -1 "$MANIFEST")" = $'sample\tgroup\tbam' ] || bad "manifest header must be sample<TAB>group<TAB>bam"
export PATH="$ENV_PREFIX/bin:$PATH"; [ ! -d "$ENV_PREFIX/lib" ] || export LD_LIBRARY_PATH="$ENV_PREFIX/lib"
rows=$(tail -n +2 "$MANIFEST" | grep -c .); [ "$(tail -n +2 "$MANIFEST" | grep . | awk -F'\t' 'NF==3&&$1!=""&&($2==1||$2==2)&&$3~/^\//&&$3!~/[, ]/' | wc -l)" = "$rows" ] || bad "every manifest row needs a sample name, group 1 or 2, and an absolute BAM path without commas or spaces"
for col in 1 3; do [ -z "$(tail -n +2 "$MANIFEST" | grep . | cut -f$col | sort | uniq -d)" ] || bad "duplicate entry in manifest column $col"; done
for g in 1 2; do tail -n +2 "$MANIFEST" | awk -F'\t' -v g=$g '$2==g' | grep -q . || bad "group $g is empty"; done
tail -n +2 "$MANIFEST" | grep . | cut -f3 | while read -r b; do [ -r "$b" ] || bad "cannot read a BAM listed in the manifest"; samtools quickcheck "$b" || bad "a BAM failed samtools quickcheck"; done
mkdir -p "$RUN_ROOT"/{logs,jobs}; cp "$cfg" "$RUN_ROOT/config.private.sh"; echo "export KIT='$KIT'" >>"$RUN_ROOT/config.private.sh"; date +%s >"$RUN_ROOT/started"
for g in 1 2; do tail -n +2 "$MANIFEST" | awk -F'\t' -v g=$g '$2==g{print $3}' | paste -sd, >"$RUN_ROOT/b$g.txt"; done
{ tail -n +2 "$MANIFEST" | grep . | cut -f3; echo "$GTF"; } | nl -w1 -s' ' | while read -r n p; do echo "$n $(stat -Lc '%s %Y' "$p") $p"; done >"$RUN_ROOT/inputs.private.txt"
sha256sum "$KIT/prototype/rmx" "$RMATS_SRC"/rMATS_C/rMATSexe | awk '{print $1}' >"$RUN_ROOT/binaries.sha256"
gb=$(tail -n +2 "$MANIFEST" | grep . | cut -f3 | xargs -d'\n' stat -Lc %s | awk '{s+=$1}END{printf "%d",s/1e9+1}'); nb=$rows
hours=${HOURS:-$(( (gb * 3 * 60 / 3600) * REPEATS / 1 + 2 ))}; mem=${MEM_GB:-$(( 8 + nb / 4 ))}   # deliberately generous: see README, resource estimates
echo "inputs: $nb BAMs, $gb GB. Requesting ${CPUS} CPUs, ${mem} GB, ${hours} h per job, and up to $((gb / 5 + 5)) GB below RUN_ROOT."
C="$RUN_ROOT/config.private.sh"; J="$KIT/slurm"; N=$((2 * REPEATS - 1))
if [ "${LOCAL:-0}" = 1 ]; then
  for i in $(seq 0 $N); do SLURM_ARRAY_TASK_ID=$i bash "$J/run.sbatch" "$C" >"$RUN_ROOT/logs/run_$i.log" 2>&1 || echo "task run $i failed"; done
  for i in $(seq 1 "$nb"); do SLURM_ARRAY_TASK_ID=$i bash "$J/prep.sbatch" "$C" >"$RUN_ROOT/logs/prep_$i.log" 2>&1 || echo "task prep $i failed"; done
  bash "$J/post.sbatch" "$C" >"$RUN_ROOT/logs/post.log" 2>&1 || echo "post failed"; bash "$J/2_check.sh" "$RUN_ROOT"; exit
fi
S="sbatch --parsable --mem=${mem}G --time=${hours}:00:00 $SBATCH_ARGS"
a=$($S --exclusive -c "$CPUS" --array=0-$N%1 -o "$RUN_ROOT/logs/run_%a.log" "$J/run.sbatch" "$C"); a=${a%%;*}
p=$($S -c 1 --array=1-"$nb"%${MAX_PREP:-20} -o "$RUN_ROOT/logs/prep_%a.log" "$J/prep.sbatch" "$C"); p=${p%%;*}
q=$($S -c "$CPUS" --dependency=afterok:$p --kill-on-invalid-dep=yes -o "$RUN_ROOT/logs/post.log" "$J/post.sbatch" "$C")
echo "submitted: timing runs $a, prep $p, post ${q%%;*}. When all have ended: bash $J/2_check.sh $RUN_ROOT"
