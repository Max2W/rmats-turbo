#!/bin/bash
# run_baseline.sh DATA RUNDIR NTHREAD [extra rmats args]   (fresh run dir required)
set -euo pipefail
d=$1 r=$2 t=$3; shift 3; [ ! -e "$r" ] || { echo "run dir exists: $r" >&2; exit 3; }
mkdir -p "$r/tmp" "$r/od"
export TMPDIR="$r/tmp"
exec python3 "$(dirname "$0")/measure.py" --json "${JSON:-$r/measure.json}" --label "${LABEL:-baseline}" --log "$r/log" --scratch "$r" -- python3 "$RMATS/rmats.py" --b1 "$d/b1.txt" --b2 "$d/b2.txt" --gtf "$d/annotation.gtf" --readLength ${RL:-101} -t ${RT:-paired} --od "$r/od" --tmp "$r/tmp" --nthread "$t" "$@"
