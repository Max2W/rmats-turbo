#!/bin/bash
# Run once on a node with internet access. Builds the pinned baseline and the prototype. bash 0_setup.sh config.sh
set -euo pipefail
kit=$(cd "$(dirname "$0")/.." && pwd); source "$1"; PIN=015c0305f87cdeec0edd56a99d5ab1689832fa40
if [ "${USE_CONDA:-1}" = 1 ]; then
  [ -d "$ENV_PREFIX" ] || ${CONDA:-conda} env create -y -p "$ENV_PREFIX" -f "$kit/slurm/env.yml"
  export PATH="$ENV_PREFIX/bin:$PATH" CPATH="$ENV_PREFIX/include" LIBRARY_PATH="$ENV_PREFIX/lib" LD_LIBRARY_PATH="$ENV_PREFIX/lib"
fi
if [ ! -d "$RMATS_SRC" ]; then
  git clone -q ${UPSTREAM:-https://github.com/Xinglab/rmats-turbo.git} "$RMATS_SRC"; git -C "$RMATS_SRC" checkout -q $PIN; git -C "$RMATS_SRC" submodule update --init -q
fi
[ "$(git -C "$RMATS_SRC" rev-parse HEAD)" = $PIN ] || { echo "FAIL baseline is not at $PIN" >&2; exit 1; }
[ -z "$(git -C "$RMATS_SRC" status --porcelain --untracked-files=no --ignore-submodules=dirty)" ] || { echo "FAIL baseline has local changes" >&2; exit 1; }
[ -f "$RMATS_SRC/rMATS_C/rMATSexe" ] || make -C "$RMATS_SRC" >"$RMATS_SRC/build.log" 2>&1 || { tail -20 "$RMATS_SRC/build.log" >&2; exit 1; }
make -C "$kit/prototype" RMATS="$RMATS_SRC" FLAGS="-O3 -march=${MARCH:-x86-64-v2}"
g++ -std=c++17 -O2 -o "$kit/generator/gen_reads" "$kit/generator/gen_reads.cpp" -lhts
echo "self-test on synthetic data"; t=$(mktemp -d); RMATS="$RMATS_SRC" RMX="$kit/prototype/rmx" "$kit/verify/truth.sh" "$t/truth"; rm -rf "$t"; echo "setup: PASS"
