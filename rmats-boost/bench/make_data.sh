#!/bin/bash
# make_data.sh OUT : every benchmark dataset of the report (about 11 GB). Seeds are fixed; holdout uses a seed, read layout and depth not used in development.
set -euo pipefail
o=$(realpath -m "$1"); g="$(cd "$(dirname "$0")" && pwd)/../generator/make_dataset.sh"; export JOBS=${JOBS:-4}
"$g" "$o/base" 20000 1000000 3 3 21; "$g" "$o/dp025" 20000 250000 3 3 21; "$g" "$o/dp4" 20000 4000000 3 3 21
"$g" "$o/denslo" 20000 1000000 3 3 41 --density 0.4; "$g" "$o/denshi" 20000 1000000 3 3 42 --density 2.5; "$g" "$o/rep12" 20000 1000000 6 6 31
READ_ARGS="--paired 0 --len 75" "$g" "$o/holdout" 15000 2000000 4 4 977 --density 1.4
for n in 1 3; do d="$o/rep$((2 * n))"; mkdir -p "$d"; ln -sf ../rep12/annotation.gtf "$d/annotation.gtf"
  for x in "b1 0" "b2 6"; do set -- $x; for i in $(seq 0 $((n - 1))); do echo "$o/rep12/s$(($2 + i)).bam"; done | paste -sd, >"$d/$1.txt"; done; done
