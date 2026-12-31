#!/bin/sh
set -eu
cd "$(dirname "$0")"
for lc in C.UTF-8 C.utf8 en_US.UTF-8 UTF-8; do
 if [ "$(LC_ALL=$lc locale charmap 2>/dev/null)" = UTF-8 ]; then export LANG=$lc LC_ALL=$lc; break; fi
done
[ "$(locale charmap)" = UTF-8 ] || { echo "UTF-8 locale required" >&2; exit 1; }
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
if [ "${1:-}" = "--check" ]; then
 sh run9_2.sh --check
else
 sh run9_2.sh
 python3 revision93.py
fi
Rscript --vanilla verify93.R
