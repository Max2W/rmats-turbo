#!/bin/bash
# Design 1 stand-in: unmodified upstream prep, detection and counting (--statoff), then the in-process statistics/table stage.
set -euo pipefail
python3 "$RMATS/rmats.py" "$@" --statoff
od= tmp= t=1; while [ $# -gt 0 ]; do case $1 in --od) od=$2;; --tmp) tmp=$2;; --nthread) t=$2;; esac; shift; done
exec "$RMX" --task stat --od "$od" --tmp "$tmp" --nthread "$t"
