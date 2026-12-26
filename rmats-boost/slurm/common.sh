# sourced by the job scripts: environment and write isolation
set -euo pipefail
export PATH="$ENV_PREFIX/bin:$PATH"; [ -d "$ENV_PREFIX/lib" ] && export LD_LIBRARY_PATH="$ENV_PREFIX/lib"
export RMATS=$RMATS_SRC RMX=$KIT/prototype/rmx PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=$CPUS LC_ALL=C
isolate() { mkdir -p "$1"/{tmp,cache,home}; export TMPDIR="$1/tmp" XDG_CACHE_HOME="$1/cache" HOME="$1/home"; cd "$1"; }
ident() { stat -Lc '%s %Y' "$1"; }
unchanged() { while read -r n s m p; do [ "$(ident "$p")" = "$s $m" ] || { echo "FAIL input $n changed during the test" >&2; exit 1; }; done <"$RUN_ROOT/inputs.private.txt"; }
