#!/bin/sh
set -eu
cd "$(dirname "$0")"
for lc in C.UTF-8 C.utf8 en_US.UTF-8 UTF-8; do
 if [ "$(LC_ALL=$lc locale charmap 2>/dev/null)" = UTF-8 ]; then export LANG=$lc LC_ALL=$lc; break; fi
done
[ "$(locale charmap)" = UTF-8 ] || { echo "UTF-8 locale required" >&2; exit 1; }
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
sh run9_5.sh "$@"
if [ "${1:-}" = "--check" ]; then
 for n in 7 8 9; do Rscript --vanilla verify$n.R; done
else
 python3 frequency96.py
 python3 revision96.py
fi
Rscript --vanilla verify96.R
