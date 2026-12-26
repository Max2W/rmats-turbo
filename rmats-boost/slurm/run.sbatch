#!/bin/bash
#SBATCH --job-name=rmats_run
# One full run (BAM + GTF -> tables). Even array indices: baseline, odd: prototype, so the two alternate.
source "$1"; source "$KIT/slurm/common.sh"; i=$SLURM_ARRAY_TASK_ID; [ $((i % 2)) = 0 ] && prog=baseline || prog=prototype; r=$((i / 2))
D="$RUN_ROOT/jobs/$prog.$r"; mkdir "$D"; isolate "$D"
A=(--b1 "$RUN_ROOT/b1.txt" --b2 "$RUN_ROOT/b2.txt" --gtf "$GTF" --readLength "$READ_LENGTH" -t "$READ_TYPE" --nthread "$CPUS" --od "$D/od" --tmp "$D/work" $EXTRA)
[ $prog = baseline ] && cmd=(python3 "$RMATS/rmats.py" "${A[@]}") || cmd=("$RMX" "${A[@]}")
python3 "$KIT/bench/measure.py" --json "$D/measure.json" --label $prog --log "$D/log.private" --scratch "$D" --interval 0.5 -- "${cmd[@]}"
rm -rf "$D/od/tmp"; unchanged; ls "$D/od" | grep -c 'txt$' >"$D/files"; touch "$D/DONE"
