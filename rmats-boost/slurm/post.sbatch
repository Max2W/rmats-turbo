#!/bin/bash
#SBATCH --job-name=rmats_post
# Merge the independent prep results with both programs
source "$1"; source "$KIT/slurm/common.sh"; D="$RUN_ROOT/jobs/post"; mkdir "$D"; isolate "$D"; mkdir bt pt; n=$(cat "$RUN_ROOT/b1.txt" "$RUN_ROOT/b2.txt" | tr , '\n' | grep -c .)
for i in $(seq 1 "$n"); do P="$RUN_ROOT/jobs/prep.$i"; [ -f "$P/DONE" ] || { echo "FAIL prep $i incomplete" >&2; exit 1; }; for f in "$P"/bt/*.rmats; do cp "$f" "bt/${i}_$(basename "$f")"; done; cp "$P"/pt/*.rmx pt/; done
A=(--b1 "$RUN_ROOT/b1.txt" --b2 "$RUN_ROOT/b2.txt" --gtf "$GTF" --readLength "$READ_LENGTH" -t "$READ_TYPE" --nthread "$CPUS" $EXTRA)
python3 "$RMATS/rmats.py" "${A[@]}" --task inte --od bi --tmp bt >inte.private 2>&1
python3 "$KIT/bench/measure.py" --json base.json --label post_baseline --log base.private --scratch "$D" --interval 0.5 -- python3 "$RMATS/rmats.py" "${A[@]}" --task post --od bo --tmp bt
python3 "$KIT/bench/measure.py" --json proto.json --label post_prototype --log proto.private --scratch "$D" --interval 0.5 -- "$RMX" "${A[@]}" --task post --od po --tmp pt
rm -rf bo/tmp; unchanged; touch DONE
