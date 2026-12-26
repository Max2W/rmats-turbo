#!/bin/bash
# reproduce.sh WORK [quick|full] : one command, synthetic data only. Needs a new WORK directory, internet access (or
# UPSTREAM=/path/to/clone) and the packages in environment.txt. quick (about 5 minutes on 4 cores): build, truth set, option
# matrix, workflow, damage and thread tests, small benchmark. MODELS=1 adds the R-based options (15 minutes; needs PAIRADISE and Darts). full: also the benchmark suite of the report (about 1 hour, 12 GB of disk).
set -euo pipefail
W=$(realpath -m "$1"); mode=${2:-quick}; kit=$(cd "$(dirname "$0")" && pwd); PIN=015c0305f87cdeec0edd56a99d5ab1689832fa40
[ ! -e "$W" ] || { echo "FAIL $W exists; give a new directory" >&2; exit 3; }; mkdir -p "$W/tmp"; export TMPDIR="$W/tmp"
step() { echo "== $* ($(date +%T))"; }
step "baseline at $PIN"
git clone -q "${UPSTREAM:-https://github.com/Xinglab/rmats-turbo.git}" "$W/baseline"; git -C "$W/baseline" checkout -q $PIN
t0=$(date +%s); make -C "$W/baseline" >"$W/build_baseline.log" 2>&1 || { tail -20 "$W/build_baseline.log"; exit 1; }; echo "baseline build: $(( $(date +%s) - t0 )) s"; export RMATS="$W/baseline"
step "prototype"; cp -r "$kit" "$W/kit"; k="$W/kit"; t0=$(date +%s); make -C "$k/prototype" clean >/dev/null; make -C "$k/prototype" RMATS="$RMATS" >"$W/build_prototype.log" 2>&1 || { tail -20 "$W/build_prototype.log"; exit 1; }
echo "prototype build: $(( $(date +%s) - t0 )) s"; export RMX="$k/prototype/rmx"; g++ -std=c++17 -O2 -o "$k/generator/gen_reads" "$k/generator/gen_reads.cpp" -lhts
step "hand-derived truth set and evidence-key check"; "$k/verify/truth.sh" "$W/truth"
step "option and data-shape matrix"; "$k/verify/matrix.sh" "$W/matrix"
step "split workflows, corrupted results, damaged inputs"; "$k/verify/workflows.sh" "$W/matrix/d/paired" "$W/workflows"
step "chunked reader under stress"; "$k/verify/threads.sh" "$W/matrix/d/paired" "$W/threads"
if [ "${MODELS:-0}" = 1 ]; then step "paired, DARTS and imbalance options (slow)"; "$k/verify/models.sh" "$W/matrix/d/paired" "$W/models" "$W/matrix/d/n1"; fi
mkdir -p "$W/data" "$W/suite"
if [ "$mode" = full ]; then
  step "benchmark data"; "$k/bench/make_data.sh" "$W/data"; step "benchmark suite"; python3 "$k/bench/suite.py" "$W/data" "$W/suite" "$W/raw.jsonl" . 3
else
  step "small benchmark"; "$k/generator/make_dataset.sh" "$W/data/base" 5000 200000 3 3 21 >/dev/null; python3 "$k/bench/suite.py" "$W/data" "$W/suite" "$W/raw.jsonl" '^base_t4$' 3
fi
python3 "$k/bench/summarise.py" "$W/raw.jsonl"; echo "ALL CHECKS PASSED"
