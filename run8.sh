#!/bin/sh
set -eu
cd "$(dirname "$0")"
sh run7.sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 frequency8.py
python3 source8.py
Rscript --vanilla verify8.R
python3 audit8.py
