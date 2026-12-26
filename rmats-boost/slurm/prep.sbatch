#!/bin/bash
#SBATCH --job-name=rmats_prep
# Independent prep of one BAM with both programs
source "$1"; source "$KIT/slurm/common.sh"; i=$SLURM_ARRAY_TASK_ID; D="$RUN_ROOT/jobs/prep.$i"; mkdir "$D"; isolate "$D"
b=$(cat "$RUN_ROOT/b1.txt" "$RUN_ROOT/b2.txt" | tr , '\n' | sed -n "${i}p"); echo "$b" >one.txt
A=(--b1 one.txt --gtf "$GTF" --readLength "$READ_LENGTH" -t "$READ_TYPE" --nthread 1 --task prep $EXTRA)
python3 "$KIT/bench/measure.py" --json base.json --label prep_baseline --log base.private --scratch "$D" --interval 0.5 -- python3 "$RMATS/rmats.py" "${A[@]}" --od bo --tmp bt
OMP_NUM_THREADS=1 python3 "$KIT/bench/measure.py" --json proto.json --label prep_prototype --log proto.private --scratch "$D" --interval 0.5 -- "$RMX" "${A[@]}" --od po --tmp pt
[ "$(ls bt/*.rmats | wc -l)" = 1 ] && [ "$(ls pt/*.rmx | wc -l)" = 1 ]; unchanged; touch DONE
